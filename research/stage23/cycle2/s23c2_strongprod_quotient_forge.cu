/*
 * Stage 23 Cycle 2 — Wedge A Engine S23C2-2:
 * Zero-CSR On-the-Fly Strong-Product Quotient Superfluid Forge: (G_1/H_1) [box] (G_2/H_2)!
 *
 * Designed specifically for d = 8 >= 12,144 (and >= 12,721 Wave27!) on massive factor quotients
 * without building 400 MB CSR edge arrays:
 *   - c7_8_WLxW66666_Z3xZ5 (43 x 1,520 = 65,360 orbs, exact 12,111 seed, 103 deg1 / 2,499 deg2 cavities!)
 *   - c7_8_WLxC75_Z6xZ5    (19 x 3,269 = 62,111 orbs, exact 12,111 seed, full C_7^5/Z_5 factor!)
 *   - c7_8_WLxC75_Z3xZ5    (43 x 3,269 = 140,567 orbs, exact 12,111 seed, NO -I on W_L & full C_7^5/Z_5!)
 *
 * Neighborhood of u = a*nB + b is exact closed Cartesian product C_A[a] x C_B[b] \ {(a,b)} —
 * 100% L1/L2-resident (< 2 MB read-only adjacency!), zero dedup needed, zero warp races,
 * 128-step zero-aliasing circular uint8_t tabu, deg==2 pocket cavity melt, & XOR+POPCOUNT crossover!
 */

#include <cuda_runtime.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>
#include <string>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <chrono>

#define CHECK_CUDA(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

#define THREADS 256
#define MAX_SLIST 5120

struct SPGraph {
    int nA, nB, N, w_max;
    std::vector<int> wA, wB, w;
    std::vector<int> ca_ptr, ca_idx; // closed neighborhoods (includes self!)
    std::vector<int> cb_ptr, cb_idx;
    std::vector<uint64_t> adjA_mask; // nA <= 64 -> single uint64_t bitmask per vertex in A!
    std::vector<uint8_t>  adjB_mat;  // nB x nB bit-packed or byte matrix for O(1) device adj check!
};

static SPGraph load_spgraph(const std::string& path) {
    SPGraph g;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open %s\n", path.c_str()); exit(1); }
    fin >> g.nA >> g.nB;
    g.N = g.nA * g.nB;
    g.wA.resize(g.nA); g.wB.resize(g.nB); g.w.resize(g.N);
    for (int i = 0; i < g.nA; ++i) fin >> g.wA[i];
    for (int j = 0; j < g.nB; ++j) fin >> g.wB[j];
    g.w_max = 1;
    for (int a = 0; a < g.nA; ++a)
        for (int b = 0; b < g.nB; ++b) {
            int wt = g.wA[a] * g.wB[b];
            g.w[a * g.nB + b] = wt;
            if (wt > g.w_max) g.w_max = wt;
        }

    g.ca_ptr.resize(g.nA + 1, 0);
    g.adjA_mask.assign(g.nA, 0ULL);
    for (int a = 0; a < g.nA; ++a) {
        int d; fin >> d;
        std::vector<int> nbrs(d);
        for (int k = 0; k < d; ++k) fin >> nbrs[k];
        nbrs.push_back(a);
        std::sort(nbrs.begin(), nbrs.end());
        nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
        for (int nb : nbrs) {
            g.ca_idx.push_back(nb);
            g.adjA_mask[a] |= (1ULL << nb);
        }
        g.ca_ptr[a + 1] = (int)g.ca_idx.size();
    }

    int b_words = (g.nB + 7) / 8;
    g.adjB_mat.assign((size_t)g.nB * b_words, 0);
    g.cb_ptr.resize(g.nB + 1, 0);
    for (int b = 0; b < g.nB; ++b) {
        int d; fin >> d;
        std::vector<int> nbrs(d);
        for (int k = 0; k < d; ++k) fin >> nbrs[k];
        nbrs.push_back(b);
        std::sort(nbrs.begin(), nbrs.end());
        nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
        for (int nb : nbrs) {
            g.cb_idx.push_back(nb);
            g.adjB_mat[(size_t)b * b_words + (nb >> 3)] |= (uint8_t)(1u << (nb & 7));
        }
        g.cb_ptr[b + 1] = (int)g.cb_idx.size();
    }
    return g;
}

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; s = x; return x;
}

__device__ __forceinline__ void update_nbrs_sp(
    int u, int delta, int nB,
    const int* __restrict__ d_ca_ptr, const int* __restrict__ d_ca_idx,
    const int* __restrict__ d_cb_ptr, const int* __restrict__ d_cb_idx,
    uint16_t* __restrict__ st
) {
    int a = u / nB;
    int b = u - a * nB;
    int a0 = __ldg(&d_ca_ptr[a]), da = __ldg(&d_ca_ptr[a + 1]) - a0;
    int b0 = __ldg(&d_cb_ptr[b]), db = __ldg(&d_cb_ptr[b + 1]) - b0;
    int tot = da * db;
    for (int k = threadIdx.x; k < tot; k += THREADS) {
        int ia = k / db;
        int ib = k - ia * db;
        int v = __ldg(&d_ca_idx[a0 + ia]) * nB + __ldg(&d_cb_idx[b0 + ib]);
        if (v != u) st[v] = (uint16_t)((int)st[v] + delta);
    }
    __syncthreads();
}

__device__ __forceinline__ bool sp_adj(
    int u, int v, int nB, int b_words,
    const uint64_t* __restrict__ d_adjA_mask,
    const uint8_t*  __restrict__ d_adjB_mat
) {
    if (u == v) return false;
    int au = u / nB, bu = u - au * nB;
    int av = v / nB, bv = v - av * nB;
    if (!((__ldg(&d_adjA_mask[au]) >> av) & 1ULL)) return false;
    return ((__ldg(&d_adjB_mat[(size_t)bu * b_words + (bv >> 3)]) >> (bv & 7)) & 1u) != 0;
}

__global__ void s23c2_sp_superfluid_kernel(
    int B, int N, int nB, int b_words, int w_max,
    const int* __restrict__ d_ca_ptr, const int* __restrict__ d_ca_idx,
    const int* __restrict__ d_cb_ptr, const int* __restrict__ d_cb_idx,
    const uint64_t* __restrict__ d_adjA_mask,
    const uint8_t*  __restrict__ d_adjB_mat,
    const int* __restrict__ d_w,
    uint16_t* __restrict__ g_st,
    uint8_t*  __restrict__ g_tb,
    int*      __restrict__ g_slist,
    int*      __restrict__ g_sz,
    int*      __restrict__ g_cur_W,
    int*      __restrict__ g_best_W,
    int*      __restrict__ g_best_sz,
    int*      __restrict__ g_best_verts,
    uint64_t* __restrict__ g_rng,
    int steps, int scan_div, int target_W
) {
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    uint16_t* st = g_st + (size_t)b * N;
    uint8_t*  tb = g_tb + (size_t)b * N;
    int*   slist = g_slist + (size_t)b * MAX_SLIST;

    __shared__ int s_sz, s_cur_W, s_best_W, s_best_sz;
    __shared__ uint64_t s_rng;
    __shared__ int s_action, s_cand_v, s_cand_u_pos;
    __shared__ int s_drop_list[32], s_drop_cnt;
    __shared__ int s_bscore[THREADS], s_bvert[THREADS];

    if (tid == 0) {
        s_sz = g_sz[b];
        s_cur_W = g_cur_W[b];
        s_best_W = g_best_W[b];
        s_best_sz = g_best_sz[b];
        s_rng = g_rng[b];
    }
    __syncthreads();

    for (int i = tid; i < N; i += THREADS) tb[i] = 192;
    __syncthreads();

    int mode = b & 3; // 0,1: 1-drop razor; 2: deg==2 pocket melt; 3: multi-drop (2-4)
    int tabu_len = 10 + (b % 29);

    for (int step = 0; step < steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0xFF);
        if ((step & 127) == 0 && step > 0) {
            uint8_t park = (uint8_t)((cur_t + 192) & 0xFF);
            for (int i = tid; i < N; i += THREADS) {
                uint8_t dt = (uint8_t)(tb[i] - cur_t);
                if (dt >= 128 || dt == 0) tb[i] = park;
            }
            __syncthreads();
        }

        int slice_start = (scan_div > 1) ? ((step * 17 + b * 7) % scan_div) : 0;
        int stride = THREADS * scan_div;
        int start_idx = tid * scan_div + slice_start;

        int my_best_sc = -1, my_best_v = -1;
        uint32_t h_seed = (uint32_t)(s_rng ^ ((uint64_t)step * 0x9E3779B97F4A7C15ULL) ^ ((uint64_t)tid * 0xBF58476D1CE4E5B9ULL));

        for (int v = start_idx; v < N; v += stride) {
            uint16_t sv = st[v];
            if (sv & 0x8000u) continue;
            int deg = (int)(sv & 0x7FFFu);
            if (deg > 2) continue;
            h_seed = h_seed * 1664525u + 1013904223u;
            int rnd = (int)((h_seed >> 16) & 0x3FFF);
            int wv = __ldg(&d_w[v]);
            if (deg == 0) {
                int sc = 4000000 + wv * 16384 + rnd;
                if (sc > my_best_sc) { my_best_sc = sc; my_best_v = v; }
            } else {
                uint8_t dt = (uint8_t)(tb[v] - cur_t);
                bool is_tabu = (dt > 0 && dt < 128);
                if (!is_tabu) {
                    if (deg == 1) {
                        int sc = 1000000 + wv * 16384 + rnd;
                        if (sc > my_best_sc) { my_best_sc = sc; my_best_v = v; }
                    } else if (deg == 2 && wv >= w_max && my_best_sc < 500000) {
                        int sc = 100000 + rnd;
                        if (sc > my_best_sc) { my_best_sc = sc; my_best_v = v; }
                    }
                }
            }
        }
        s_bscore[tid] = my_best_sc;
        s_bvert[tid] = my_best_v;
        __syncthreads();

        for (int off = THREADS / 2; off > 0; off >>= 1) {
            if (tid < off && s_bscore[tid + off] > s_bscore[tid]) {
                s_bscore[tid] = s_bscore[tid + off];
                s_bvert[tid] = s_bvert[tid + off];
            }
            __syncthreads();
        }

        if (tid == 0) {
            int top_sc = s_bscore[0], top_v = s_bvert[0];
            if (top_sc >= 4000000 && s_sz < MAX_SLIST) { s_action = 1; s_cand_v = top_v; }
            else if (top_sc >= 1000000) { s_action = 2; s_cand_v = top_v; }
            else { s_action = 3; s_cand_v = (top_sc >= 100000) ? top_v : -1; s_drop_cnt = 0; }
        }
        __syncthreads();

        if (s_action == 1) {
            int v = s_cand_v;
            if (tid == 0) {
                st[v] |= 0x8000u;
                slist[s_sz++] = v;
                s_cur_W += d_w[v];
            }
            __syncthreads();
            update_nbrs_sp(v, +1, nB, d_ca_ptr, d_ca_idx, d_cb_ptr, d_cb_idx, st);
            bool imp = (s_cur_W > s_best_W);
            __syncthreads();
            if (imp) {
                if (tid == 0) { s_best_W = s_cur_W; s_best_sz = s_sz; }
                __syncthreads();
                for (int i = tid; i < s_sz; i += THREADS) g_best_verts[(size_t)b * MAX_SLIST + i] = slist[i];
                __syncthreads();
                if (s_best_W >= target_W) break;
            }
        } else if (s_action == 2) {
            int v = s_cand_v;
            int sz = s_sz;
            int my_pos = -1;
            for (int i = tid; i < sz; i += THREADS) {
                if (sp_adj(slist[i], v, nB, b_words, d_adjA_mask, d_adjB_mat)) { my_pos = i; break; }
            }
            s_bvert[tid] = my_pos;
            __syncthreads();
            for (int off = THREADS / 2; off > 0; off >>= 1) {
                if (tid < off && s_bvert[tid] < 0) s_bvert[tid] = s_bvert[tid + off];
                __syncthreads();
            }
            int upos = s_bvert[0];
            if (upos >= 0) {
                int u = slist[upos];
                int wu = __ldg(&d_w[u]), wv = __ldg(&d_w[v]);
                __syncthreads();
                if (wv >= wu) {
                    if (tid == 0) {
                        st[u] &= 0x7FFFu;
                        slist[upos] = v;
                        st[v] |= 0x8000u;
                        tb[u] = (uint8_t)((cur_t + tabu_len) & 0xFF);
                        s_cur_W += (wv - wu);
                    }
                    __syncthreads();
                    update_nbrs_sp(u, -1, nB, d_ca_ptr, d_ca_idx, d_cb_ptr, d_cb_idx, st);
                    update_nbrs_sp(v, +1, nB, d_ca_ptr, d_ca_idx, d_cb_ptr, d_cb_idx, st);
                    bool imp = (s_cur_W > s_best_W);
                    __syncthreads();
                    if (imp) {
                        if (tid == 0) { s_best_W = s_cur_W; s_best_sz = s_sz; }
                        __syncthreads();
                        for (int i = tid; i < s_sz; i += THREADS) g_best_verts[(size_t)b * MAX_SLIST + i] = slist[i];
                        __syncthreads();
                        if (s_best_W >= target_W) break;
                    }
                } else {
                    if (tid == 0) tb[v] = (uint8_t)((cur_t + 8) & 0xFF);
                }
            }
        } else if (s_sz > 16) {
            if (tid == 0) {
                uint64_t r = xorshift64(s_rng);
                if (mode == 2 && s_cand_v >= 0) s_action = 4;
                else if (mode == 3 && (r & 3) != 0) s_action = 5;
                else { s_action = 6; s_cand_u_pos = (int)(r % (uint64_t)s_sz); }
                s_drop_cnt = 0;
            }
            __syncthreads();
            if (s_action == 4) {
                int v = s_cand_v, sz = s_sz;
                for (int i = tid; i < sz; i += THREADS) {
                    int u = slist[i];
                    if (sp_adj(u, v, nB, b_words, d_adjA_mask, d_adjB_mat)) {
                        int pos = atomicAdd(&s_drop_cnt, 1);
                        if (pos < 32) s_drop_list[pos] = u;
                    }
                }
                __syncthreads();
                int cnt = min(s_drop_cnt, 32);
                for (int k = 0; k < cnt; ++k) {
                    int u = s_drop_list[k];
                    __syncthreads();
                    if (tid == 0) {
                        for (int i = 0; i < s_sz; ++i) if (slist[i] == u) { slist[i] = slist[--s_sz]; break; }
                        st[u] &= 0x7FFFu;
                        tb[u] = (uint8_t)((cur_t + tabu_len) & 0xFF);
                        s_cur_W -= d_w[u];
                    }
                    __syncthreads();
                    update_nbrs_sp(u, -1, nB, d_ca_ptr, d_ca_idx, d_cb_ptr, d_cb_idx, st);
                }
                if (tid == 0 && (st[v] & 0xFFFFu) == 0 && s_sz < MAX_SLIST) {
                    st[v] |= 0x8000u; slist[s_sz++] = v; s_cur_W += d_w[v]; s_action = 99;
                }
                __syncthreads();
                if (s_action == 99) {
                    update_nbrs_sp(v, +1, nB, d_ca_ptr, d_ca_idx, d_cb_ptr, d_cb_idx, st);
                    bool imp = (s_cur_W > s_best_W);
                    __syncthreads();
                    if (imp) {
                        if (tid == 0) { s_best_W = s_cur_W; s_best_sz = s_sz; }
                        __syncthreads();
                        for (int i = tid; i < s_sz; i += THREADS) g_best_verts[(size_t)b * MAX_SLIST + i] = slist[i];
                        __syncthreads();
                        if (s_best_W >= target_W) break;
                    }
                }
            } else if (s_action == 5) {
                // Localized A-fiber slab drop: pick random anchor in S and drop 2..5 elements sharing A-fiber neighborhood!
                if (tid == 0) {
                    int anchor = slist[xorshift64(s_rng) % (uint64_t)s_sz];
                    int a_anc = anchor / nB;
                    uint64_t amask = d_adjA_mask[a_anc];
                    int want = 2 + (int)(xorshift64(s_rng) % 4);
                    s_drop_list[0] = anchor; s_drop_cnt = 1;
                    for (int t = 0; t < 32 && s_drop_cnt < want; ++t) {
                        int cand = slist[xorshift64(s_rng) % (uint64_t)s_sz];
                        if ((amask >> (cand / nB)) & 1ULL) {
                            bool dup = false;
                            for (int j = 0; j < s_drop_cnt; ++j) if (s_drop_list[j] == cand) dup = true;
                            if (!dup) s_drop_list[s_drop_cnt++] = cand;
                        }
                    }
                }
                __syncthreads();
                int cnt = s_drop_cnt;
                for (int k = 0; k < cnt; ++k) {
                    int u = s_drop_list[k];
                    __syncthreads();
                    if (tid == 0) {
                        for (int i = 0; i < s_sz; ++i) if (slist[i] == u) { slist[i] = slist[--s_sz]; break; }
                        st[u] &= 0x7FFFu;
                        tb[u] = (uint8_t)((cur_t + tabu_len) & 0xFF);
                        s_cur_W -= d_w[u];
                    }
                    __syncthreads();
                    update_nbrs_sp(u, -1, nB, d_ca_ptr, d_ca_idx, d_cb_ptr, d_cb_idx, st);
                }
            } else {
                int u = slist[s_cand_u_pos];
                __syncthreads();
                if (tid == 0) {
                    slist[s_cand_u_pos] = slist[--s_sz];
                    st[u] &= 0x7FFFu;
                    tb[u] = (uint8_t)((cur_t + tabu_len) & 0xFF);
                    s_cur_W -= d_w[u];
                }
                __syncthreads();
                update_nbrs_sp(u, -1, nB, d_ca_ptr, d_ca_idx, d_cb_ptr, d_cb_idx, st);
            }
        }
        __syncthreads();
    }

    if (tid == 0) {
        g_sz[b] = s_sz; g_cur_W[b] = s_cur_W; g_best_W[b] = s_best_W; g_best_sz[b] = s_best_sz; g_rng[b] = s_rng;
    }
}

static uint64_t hrng_next(uint64_t &s) { uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; s = x; return x; }

static int host_verify_sp(const SPGraph& g, const std::vector<int>& S, int& W_out) {
    W_out = 0;
    int b_words = (g.nB + 7) / 8;
    std::vector<uint8_t> seen(g.N, 0);
    for (int u : S) {
        if (u < 0 || u >= g.N || seen[u]) return 999999;
        seen[u] = 1; W_out += g.w[u];
    }
    int conf = 0;
    for (size_t i = 0; i < S.size(); ++i) {
        int u = S[i], au = u / g.nB, bu = u - au * g.nB;
        uint64_t am = g.adjA_mask[au];
        for (size_t j = i + 1; j < S.size(); ++j) {
            int v = S[j], av = v / g.nB, bv = v - av * g.nB;
            if (((am >> av) & 1ULL) && ((g.adjB_mat[(size_t)bu * b_words + (bv >> 3)] >> (bv & 7)) & 1u)) conf++;
        }
    }
    return conf;
}

static void host_build_sp(
    const SPGraph& g, const std::vector<int>& S,
    uint16_t* st, uint8_t* tb, int* slist, int& sz, int& cur_W
) {
    memset(st, 0, sizeof(uint16_t) * g.N);
    memset(tb, 192, sizeof(uint8_t) * g.N);
    sz = (int)S.size(); cur_W = 0;
    for (int i = 0; i < sz; ++i) {
        int u = S[i];
        slist[i] = u; st[u] |= 0x8000u; cur_W += g.w[u];
        int a = u / g.nB, b = u - a * g.nB;
        for (int ia = g.ca_ptr[a]; ia < g.ca_ptr[a + 1]; ++ia) {
            int base = g.ca_idx[ia] * g.nB;
            for (int ib = g.cb_ptr[b]; ib < g.cb_ptr[b + 1]; ++ib) {
                int v = base + g.cb_idx[ib];
                if (v != u) st[v]++;
            }
        }
    }
}

int main(int argc, char** argv) {
    std::string sp_path = "", seed_path = "", out_path = "";
    int B = 192, rounds = 40, steps = 15000, scan_div = 2, target_W = 12721, cold_pct = 25;
    uint64_t seed_val = 23901ULL;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--spgraph" && i + 1 < argc) sp_path = argv[++i];
        else if (a == "--seed-ids" && i + 1 < argc) seed_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--scan-div" && i + 1 < argc) scan_div = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_W = atoi(argv[++i]);
        else if (a == "--cold-pct" && i + 1 < argc) cold_pct = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
    }
    if (sp_path.empty()) { fprintf(stderr, "Need --spgraph\n"); return 1; }
    SPGraph g = load_spgraph(sp_path);
    int N = g.N, b_words = (g.nB + 7) / 8;
    printf("[s23c2_strongprod_quotient_forge] %s nA=%d nB=%d N=%d w_max=%d B=%d rounds=%d steps=%d scan_div=%d cold_pct=%d\n",
           sp_path.c_str(), g.nA, g.nB, N, g.w_max, B, rounds, steps, scan_div, cold_pct);
    fflush(stdout);

    std::vector<int> init_seed;
    if (!seed_path.empty()) {
        std::ifstream fs(seed_path);
        int x; while (fs >> x) init_seed.push_back(x);
        int sw = 0, sc = host_verify_sp(g, init_seed, sw);
        printf("  Loaded seed %s: orbs=%zu W=%d conflicts=%d\n", seed_path.c_str(), init_seed.size(), sw, sc);
        fflush(stdout);
        if (sc != 0) return 1;
    }

    std::vector<uint16_t> h_st((size_t)B * N, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N, 192);
    std::vector<int>      h_slist((size_t)B * MAX_SLIST, 0);
    std::vector<int>      h_sz(B, 0), h_cur_W(B, 0), h_best_W(B, 0), h_best_sz(B, 0);
    std::vector<int>      h_best_verts((size_t)B * MAX_SLIST, 0);
    std::vector<uint64_t> h_rng(B, 0);

    uint64_t hrng = seed_val ^ 0x5555AAAA12345678ULL;
    int n_cold = init_seed.empty() ? B : (B * cold_pct) / 100;
    std::vector<int> mark(N, 0); int epoch = 0;

    auto mark_closed_nbrs = [&](int u) {
        int a = u / g.nB, b = u - a * g.nB;
        for (int ia = g.ca_ptr[a]; ia < g.ca_ptr[a + 1]; ++ia) {
            int base = g.ca_idx[ia] * g.nB;
            for (int ib = g.cb_ptr[b]; ib < g.cb_ptr[b + 1]; ++ib) mark[base + g.cb_idx[ib]] = epoch;
        }
    };

    for (int b = 0; b < B; ++b) {
        h_rng[b] = hrng_next(hrng) ^ ((uint64_t)(b + 1) * 0x9E3779B97F4A7C15ULL);
        std::vector<int> S;
        if (!init_seed.empty() && b < B - n_cold) {
            S = init_seed;
            if (b > 0) {
                int dk = (int)(hrng_next(hrng) % ((b % 3 == 0) ? 16 : ((b % 3 == 1) ? 48 : 120)));
                for (int k = 0; k < dk && S.size() > 32; ++k) { size_t p = hrng_next(hrng) % S.size(); S[p] = S.back(); S.pop_back(); }
            }
        } else {
            epoch++;
            for (int pass = 0; pass < 2; ++pass) {
                for (int t = 0; t < 40000 && (int)S.size() < MAX_SLIST - 4; ++t) {
                    int u = (int)(hrng_next(hrng) % (uint64_t)N);
                    if (mark[u] == epoch) continue;
                    if (pass == 0 && g.w[u] < g.w_max) continue;
                    S.push_back(u); mark_closed_nbrs(u);
                }
            }
        }
        host_build_sp(g, S, &h_st[(size_t)b * N], &h_tb[(size_t)b * N], &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_cur_W[b]);
        h_best_W[b] = h_cur_W[b]; h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    int *d_ca_ptr, *d_ca_idx, *d_cb_ptr, *d_cb_idx, *d_w, *d_slist, *d_sz, *d_cur_W, *d_best_W, *d_best_sz, *d_best_verts;
    uint64_t *d_adjA_mask, *d_rng;
    uint8_t *d_adjB_mat, *d_tb;
    uint16_t *d_st;

    size_t vram = (size_t)B * N * 3 + (size_t)B * MAX_SLIST * 8 + g.adjB_mat.size() + g.cb_idx.size() * 4 + N * 4;
    printf("  Allocating %.2f MiB VRAM...\n", vram / (1024.0 * 1024.0));
    fflush(stdout);

    CHECK_CUDA(cudaMalloc(&d_ca_ptr, g.ca_ptr.size() * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_ca_idx, g.ca_idx.size() * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_cb_ptr, g.cb_ptr.size() * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_cb_idx, g.cb_idx.size() * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_adjA_mask, g.adjA_mask.size() * sizeof(uint64_t)));
    CHECK_CUDA(cudaMalloc(&d_adjB_mat, g.adjB_mat.size()));
    CHECK_CUDA(cudaMalloc(&d_w, N * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * N * sizeof(uint16_t)));
    CHECK_CUDA(cudaMalloc(&d_tb, (size_t)B * N * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_cur_W, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_W, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_verts, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));

    CHECK_CUDA(cudaMemcpy(d_ca_ptr, g.ca_ptr.data(), g.ca_ptr.size() * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_ca_idx, g.ca_idx.data(), g.ca_idx.size() * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_cb_ptr, g.cb_ptr.data(), g.cb_ptr.size() * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_cb_idx, g.cb_idx.data(), g.cb_idx.size() * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_adjA_mask, g.adjA_mask.data(), g.adjA_mask.size() * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_adjB_mat, g.adjB_mat.data(), g.adjB_mat.size(), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_w, g.w.data(), N * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N * sizeof(uint16_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N * sizeof(uint8_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_slist, h_slist.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_sz, h_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_cur_W, h_cur_W.data(), B * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_best_W, h_best_W.data(), B * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_best_sz, h_best_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_best_verts, h_best_verts.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), B * sizeof(uint64_t), cudaMemcpyHostToDevice));

    int W64 = (N + 63) / 64;
    std::vector<std::vector<int>> elite_pool;
    std::vector<std::vector<uint64_t>> elite_bits;
    std::vector<int> elite_W;
    int global_best_W = -1;
    std::vector<int> global_best_S;
    auto t0 = std::chrono::steady_clock::now();

    for (int rd = 0; rd < rounds; ++rd) {
        s23c2_sp_superfluid_kernel<<<B, THREADS>>>(
            B, N, g.nB, b_words, g.w_max,
            d_ca_ptr, d_ca_idx, d_cb_ptr, d_cb_idx, d_adjA_mask, d_adjB_mat, d_w,
            d_st, d_tb, d_slist, d_sz, d_cur_W, d_best_W, d_best_sz, d_best_verts, d_rng,
            steps, scan_div, target_W
        );
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_W.data(), d_best_W, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_verts.data(), d_best_verts, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));

        std::vector<int> order(B); for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int c){ return h_best_W[a] > h_best_W[c]; });
        int rd_best = h_best_W[order[0]];
        int hits = 0; for (int b = 0; b < B; ++b) if (h_best_W[b] == rd_best) hits++;

        for (int idx = 0; idx < std::min(B, 32); ++idx) {
            int b = order[idx], bw = h_best_W[b], bsz = h_best_sz[b];
            if (bw < rd_best - 45) break;
            std::vector<int> cand(&h_best_verts[(size_t)b * MAX_SLIST], &h_best_verts[(size_t)b * MAX_SLIST + bsz]);
            std::vector<uint64_t> bits(W64, 0ULL);
            for (int u : cand) bits[u >> 6] |= (1ULL << (u & 63));
            bool dup = false;
            for (size_t e = 0; e < elite_bits.size(); ++e) {
                int diff = 0;
                for (int w = 0; w < W64; ++w) diff += __builtin_popcountll(bits[w] ^ elite_bits[e][w]);
                if (diff < 12) { dup = true; break; }
            }
            if (!dup) { elite_pool.push_back(cand); elite_bits.push_back(std::move(bits)); elite_W.push_back(bw); }
            if (bw > global_best_W) { global_best_W = bw; global_best_S = cand; }
        }
        if (elite_pool.size() > 40) {
            std::vector<int> eo(elite_pool.size()); for (size_t i = 0; i < eo.size(); ++i) eo[i] = (int)i;
            std::sort(eo.begin(), eo.end(), [&](int a, int c){ return elite_W[a] > elite_W[c]; });
            eo.resize(40);
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int> nw;
            for (int i : eo) { np.push_back(std::move(elite_pool[i])); nb.push_back(std::move(elite_bits[i])); nw.push_back(elite_W[i]); }
            elite_pool = std::move(np); elite_bits = std::move(nb); elite_W = std::move(nw);
        }
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("[rd %2d/%d | %6.2fs] best_W=%d (orbs=%zu) hits=%d elites=%zu\n",
               rd + 1, rounds, dt, global_best_W, global_best_S.size(), hits, elite_pool.size());
        fflush(stdout);
        if (global_best_W >= target_W) { printf("TARGET REACHED W=%d >= %d!\n", global_best_W, target_W); break; }
        if (rd + 1 == rounds) break;

        int keep_n = (B * 35) / 100;
        for (int rank = keep_n; rank < B; ++rank) {
            int b = order[rank];
            std::vector<int> child;
            if (elite_pool.size() >= 2 && rank < B - (B / 10)) {
                int ia = (int)(hrng_next(hrng) % elite_pool.size());
                int ib = (int)(hrng_next(hrng) % elite_pool.size());
                if (ib == ia) ib = (ia + 1) % (int)elite_pool.size();
                const auto& A = elite_pool[ia];
                const auto& B_el = elite_pool[ib];
                epoch++;
                for (int u : B_el) mark[u] = epoch;
                std::vector<int> common, symdiff;
                for (int u : A) { if (mark[u] == epoch) common.push_back(u); else symdiff.push_back(u); }
                epoch++;
                for (int u : A) mark[u] = epoch;
                for (int u : B_el) if (mark[u] != epoch) symdiff.push_back(u);
                for (size_t i = symdiff.size(); i > 1; --i) std::swap(symdiff[i - 1], symdiff[hrng_next(hrng) % i]);
                int dk = 6 + (int)(hrng_next(hrng) % 24);
                for (int k = 0; k < dk && common.size() > 32; ++k) { size_t p = hrng_next(hrng) % common.size(); common[p] = common.back(); common.pop_back(); }
                epoch++;
                for (int u : common) { child.push_back(u); mark_closed_nbrs(u); }
                for (int u : symdiff) { if (mark[u] != epoch) { child.push_back(u); mark_closed_nbrs(u); } }
            } else {
                child = elite_pool.empty() ? init_seed : elite_pool[hrng_next(hrng) % elite_pool.size()];
                int dk = 20 + (int)(hrng_next(hrng) % 80);
                for (int k = 0; k < dk && child.size() > 32; ++k) { size_t p = hrng_next(hrng) % child.size(); child[p] = child.back(); child.pop_back(); }
            }
            host_build_sp(g, child, &h_st[(size_t)b * N], &h_tb[(size_t)b * N], &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_cur_W[b]);
            h_best_W[b] = h_cur_W[b]; h_best_sz[b] = h_sz[b];
            for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
            CHECK_CUDA(cudaMemcpy(d_st + (size_t)b * N, &h_st[(size_t)b * N], (size_t)N * sizeof(uint16_t), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_tb + (size_t)b * N, &h_tb[(size_t)b * N], (size_t)N * sizeof(uint8_t), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_slist + (size_t)b * MAX_SLIST, &h_slist[(size_t)b * MAX_SLIST], MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_sz + b, &h_sz[b], sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_cur_W + b, &h_cur_W[b], sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_best_W + b, &h_best_W[b], sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_best_sz + b, &h_best_sz[b], sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_best_verts + (size_t)b * MAX_SLIST, &h_best_verts[(size_t)b * MAX_SLIST], MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        }
    }

    int W_ver = 0;
    int conf = host_verify_sp(g, global_best_S, W_ver);
    printf("[DONE] %s FINAL best_W=%d orbs=%zu (%d conflicts verified)\n", sp_path.c_str(), W_ver, global_best_S.size(), conf);
    fflush(stdout);
    if (!out_path.empty() && conf == 0) {
        std::ofstream fj(out_path);
        fj << "{\n  \"spgraph\": \"" << sp_path << "\",\n  \"N\": " << N
           << ",\n  \"total_weight\": " << W_ver << ",\n  \"n_selected\": " << global_best_S.size()
           << ",\n  \"verified_conflicts\": " << conf << ",\n  \"vertex_ids\": [";
        for (size_t i = 0; i < global_best_S.size(); ++i) fj << (i ? "," : "") << global_best_S[i];
        fj << "]\n}\n";
    }
    return (conf == 0) ? 0 : 2;
}
