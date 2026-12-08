/*
 * Stage 23 Cycle 1 — Wedge A Engine S23-1:
 * Unrestricted d=5 (16,807v) & W_{66666} (7,776v) 100%-SMEM Canonical Superfluid Tabu
 * + Spatial-Cavity / Hyperplane-Slab Melt Breakout + Exact B_5-Aligned XOR+POPCOUNT Basin Transport!
 *
 * Target: alpha(C_7^5) >= 368 (instant Theta(C_7) >= 368^(1/5) = 3.259643 > Wave26Lower = 3.258840!).
 *
 * Architecture:
 *   - 100% Dynamic Shared Memory (st[16807] uint16_t + tb[16807] uint8_t = 50.4 KB/block on sm_89!)
 *   - On-the-fly base-7 3^5 = 243 neighbor update (<256 threads => SINGLE loop iteration per thread!)
 *   - Zero-aliasing 128-step circular uint8_t tabu hygiene
 *   - Diversified breakout across B=512 blocks:
 *       * 50%: classic 1-drop superfluid razor edge
 *       * 25%: spatial L_inf<=2 cavity melt around conflicting vertex u_conf (heals multi-vertex defects!)
 *       * 25%: random coordinate-hyperplane slab melt (drops 4-12 co-localized vertices!)
 *   - Multi-seed loading + Exact B_5-aligned (random B_5 signed-perm + exact Z_7^5 translation histogram)
 *     Bit-Sliced uint64_t XOR+POPCOUNT crossover!
 *   - Modes (--mask): "none" (full 16,807v C_7^5), "W66666" (7,776v), "W66666_alt" (7,776v), "W55555" (3,125v)
 */

#include <cuda_runtime.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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

#define N5 16807
#define THREADS 256
#define MAX_SLIST 512

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

__device__ __host__ __forceinline__ void dec5(int v, int c[5]) {
    int t = v;
    #pragma unroll
    for (int i = 4; i >= 0; --i) { int q = t / 7; c[i] = t - q * 7; t = q; }
}

__device__ __host__ __forceinline__ int enc5(const int c[5]) {
    return (((c[0] * 7 + c[1]) * 7 + c[2]) * 7 + c[3]) * 7 + c[4];
}

__device__ __forceinline__ void update_nbrs5(int u, int delta, uint16_t* st) {
    int tid = threadIdx.x;
    if (tid < 243) {
        int c[5]; dec5(u, c);
        int tmp = tid, y = 0;
        #pragma unroll
        for (int i = 0; i < 5; ++i) {
            int q = tmp / 3;
            int d = (tmp - q * 3) - 1;
            tmp = q;
            int nc = c[i] + d;
            if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
            y = y * 7 + nc;
        }
        if (y != u) st[y] = (uint16_t)((int)st[y] + delta);
    }
}

__global__ void d5_smem_cavity_superfluid_kernel(
    int B,
    uint16_t* __restrict__ g_st,         // [B * 16807] bit15=inS, bit14=masked, bits0..13=deg
    uint8_t*  __restrict__ g_tb,         // [B * 16807]
    int*      __restrict__ g_slist,      // [B * MAX_SLIST]
    int*      __restrict__ g_sz,         // [B]
    int*      __restrict__ g_edges,      // [B]
    int*      __restrict__ g_best_sz,    // [B]
    int*      __restrict__ g_best_verts, // [B * MAX_SLIST]
    uint64_t* __restrict__ g_rng,        // [B]
    int num_steps, int target_sz
) {
    extern __shared__ uint8_t dyn_smem[];
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    uint16_t* st = reinterpret_cast<uint16_t*>(dyn_smem);
    uint8_t*  tb = dyn_smem + ((N5 * 2 + 15) & ~15);

    uint16_t* st_g  = g_st + (size_t)b * N5;
    uint8_t*  tb_g  = g_tb + (size_t)b * N5;
    int*      sl_g  = g_slist + (size_t)b * MAX_SLIST;
    int*      bv_g  = g_best_verts + (size_t)b * MAX_SLIST;

    for (int u = tid; u < N5; u += THREADS) {
        st[u] = st_g[u];
        tb[u] = tb_g[u];
    }

    __shared__ int sh_slist[MAX_SLIST];
    __shared__ int sh_conf_idx[MAX_SLIST];
    __shared__ int sh_melt_list[32];
    __shared__ int sh_best_u[THREADS];
    __shared__ int sh_best_sc[THREADS];
    __shared__ int s_sz, s_edges, s_best_sz, s_nconf, s_action, s_v_idx, s_u_out, s_v_in, s_stag, s_min_e, s_nmelt;
    __shared__ uint64_t s_rng;

    if (tid == 0) {
        s_sz = g_sz[b];
        s_edges = g_edges[b];
        s_best_sz = g_best_sz[b];
        s_rng = g_rng[b];
        s_stag = 0;
        s_min_e = (s_edges > 0) ? s_edges : 999999;
    }
    __syncthreads();
    for (int i = tid; i < s_sz; i += THREADS) sh_slist[i] = sl_g[i];
    __syncthreads();

    int base_tenure = 5 + (b % 37);
    int noise_pct   = 3 + ((b / 37) % 24);
    int stag_limit  = 4000 + (b % 8) * 6000;
    int melt_mode   = b & 3; // 0,1: 1-drop razor; 2: spatial L_inf<=2 ball melt; 3: hyperplane slab melt

    for (int step = 0; step < num_steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0xFF);
        if (step == 0) {
            for (int u = tid; u < N5; u += THREADS) tb[u] = 192;
            __syncthreads();
        } else if ((step & 127) == 0) {
            uint8_t park = (uint8_t)((cur_t + 192) & 0xFF);
            for (int u = tid; u < N5; u += THREADS) {
                uint8_t d = (uint8_t)(tb[u] - cur_t);
                if (d == 0 || d >= 64) tb[u] = park;
            }
            __syncthreads();
        }

        // Snapshot whenever feasible & strictly improved (100% sync-safe!)
        int do_snap = (s_edges == 0 && s_sz > s_best_sz);
        int do_stop = (s_edges == 0 && s_sz >= target_sz);
        __syncthreads();
        if (do_snap) {
            if (tid == 0) s_best_sz = s_sz;
            for (int i = tid; i < s_sz; i += THREADS) bv_g[i] = sh_slist[i];
            __syncthreads();
        }
        if (do_stop) break;

        if (tid == 0) {
            if (s_edges == 0 && s_sz < MAX_SLIST - 2) {
                s_action = 0; // ADD!
                s_stag = 0;
                s_min_e = 999999;
            } else {
                if (s_edges < s_min_e) { s_min_e = s_edges; s_stag = 0; }
                else s_stag++;
                if (s_stag >= stag_limit && s_sz > 20) {
                    s_action = 2; // Breakout (1-drop or spatial cavity melt!)
                    s_stag = 0;
                    s_min_e = 999999;
                } else {
                    s_action = 1; // Canonical swap!
                }
            }
            s_nconf = 0;
        }
        __syncthreads();

        if (s_action == 0) {
            // ADD: exact full-graph scan in SMEM
            int loc_sc = 0x7FFFFFFF, loc_u = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)step << 11);
            for (int u = tid; u < N5; u += THREADS) {
                uint16_t sv = st[u];
                if (sv & 0xC000u) continue;
                int deg = (int)(sv & 0x3FFFu);
                int sc = (deg << 12) + (int)(xorshift64(lr) & 0xFF);
                if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
            }
            sh_best_sc[tid] = loc_sc; sh_best_u[tid] = loc_u;
            __syncthreads();
            for (int off = 128; off > 0; off >>= 1) {
                if (tid < off && sh_best_sc[tid + off] < sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + off];
                    sh_best_u[tid] = sh_best_u[tid + off];
                }
                __syncthreads();
            }
            int u_add = sh_best_u[0];
            if (u_add >= 0) {
                if (tid == 0) {
                    int d_add = (int)(st[u_add] & 0x3FFFu);
                    st[u_add] |= 0x8000u;
                    sh_slist[s_sz++] = u_add;
                    s_edges += d_add;
                    s_min_e = s_edges;
                    xorshift64(s_rng);
                }
                __syncthreads();
                update_nbrs5(u_add, +1, st);
                __syncthreads();
            }
            continue;
        }

        if (s_action == 2) {
            // Diversified Breakout: 1-drop OR Spatial L_inf<=2 Ball Melt OR Hyperplane Slab Melt!
            if (tid == 0) {
                // Find highest-conflict anchor vertex
                int anchor_i = 0, maxd = -1;
                for (int i = 0; i < s_sz; ++i) {
                    int d = (int)(st[sh_slist[i]] & 0x3FFFu);
                    if (d > maxd) { maxd = d; anchor_i = i; }
                }
                int anchor_u = sh_slist[anchor_i];
                int ca[5]; dec5(anchor_u, ca);
                int nm = 0;
                int max_melt = (melt_mode <= 1) ? 1 : (4 + (int)(xorshift64(s_rng) % 9)); // 1 or 4..12 drops
                sh_melt_list[nm++] = anchor_u;

                if (max_melt > 1) {
                    int ax_slab = (int)(xorshift64(s_rng) % 5);
                    for (int i = 0; i < s_sz && nm < max_melt; ++i) {
                        int u = sh_slist[i];
                        if (u == anchor_u) continue;
                        int cu[5]; dec5(u, cu);
                        bool hit = false;
                        if (melt_mode == 2) {
                            // L_inf <= 2 ball on C_7^5 around anchor_u!
                            hit = true;
                            for (int j = 0; j < 5; ++j) {
                                int d = cu[j] - ca[j]; if (d < 0) d += 7;
                                if (d > 2 && d < 5) { hit = false; break; }
                            }
                        } else {
                            // Localized hyperplane slab: same ax_slab coord & close in 2 other coords
                            if (cu[ax_slab] == ca[ax_slab]) {
                                int close_cnt = 0;
                                for (int j = 0; j < 5; ++j) {
                                    int d = cu[j] - ca[j]; if (d < 0) d += 7;
                                    if (d <= 2 || d >= 5) close_cnt++;
                                }
                                if (close_cnt >= 3) hit = true;
                            }
                        }
                        if (hit) sh_melt_list[nm++] = u;
                    }
                }
                s_nmelt = nm;
            }
            __syncthreads();
            int nm = s_nmelt;
            for (int m = 0; m < nm; ++m) {
                int u_rm = sh_melt_list[m];
                if (tid == 0) {
                    // Locate u_rm in sh_slist and remove cleanly
                    for (int i = 0; i < s_sz; ++i) {
                        if (sh_slist[i] == u_rm) {
                            s_edges -= (int)(st[u_rm] & 0x3FFFu);
                            st[u_rm] &= 0x7FFFu;
                            sh_slist[i] = sh_slist[--s_sz];
                            break;
                        }
                    }
                }
                __syncthreads();
                update_nbrs5(u_rm, -1, st);
                __syncthreads();
            }
            continue;
        }

        // Action 1: Canonical Fixed-Cardinality Superfluid Min-Conflict Tabu Swap
        int loc_max_i = -1, loc_max_sc = -1;
        uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
        for (int i = tid; i < s_sz; i += THREADS) {
            int v = sh_slist[i];
            int d = (int)(st[v] & 0x3FFFu);
            if (d > 0) {
                int ci = atomicAdd(&s_nconf, 1);
                if (ci < MAX_SLIST) sh_conf_idx[ci] = i;
                int sc = (d << 8) + (int)(xorshift64(lr) & 0xFF);
                if (sc > loc_max_sc) { loc_max_sc = sc; loc_max_i = i; }
            }
        }
        sh_best_u[tid] = loc_max_i; sh_best_sc[tid] = loc_max_sc;
        __syncthreads();
        for (int off = 128; off > 0; off >>= 1) {
            if (tid < off && sh_best_sc[tid + off] > sh_best_sc[tid]) {
                sh_best_sc[tid] = sh_best_sc[tid + off];
                sh_best_u[tid] = sh_best_u[tid + off];
            }
            __syncthreads();
        }
        int nc = (s_nconf < MAX_SLIST) ? s_nconf : MAX_SLIST;
        if (nc <= 0) continue;

        if (tid == 0) {
            uint64_t r = xorshift64(s_rng);
            if ((int)(r % 100ULL) < noise_pct || sh_best_u[0] < 0) {
                s_v_idx = sh_conf_idx[(r >> 16) % (uint64_t)nc];
            } else {
                s_v_idx = sh_best_u[0];
            }
            int v = sh_slist[s_v_idx];
            s_u_out = v;
            s_edges -= (int)(st[v] & 0x3FFFu);
            st[v] &= 0x7FFFu;
            int ten = base_tenure + (int)((r >> 32) % 11ULL);
            tb[v] = (uint8_t)((cur_t + ten) & 0xFF);
        }
        __syncthreads();

        int v_rm = s_u_out;
        update_nbrs5(v_rm, -1, st);
        __syncthreads();

        int cur_edges = s_edges;
        int cur_min_e = s_min_e;
        int loc_sc = 0x7FFFFFFF, loc_v = -1;
        uint64_t lr2 = s_rng ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)step << 13);
        for (int u = tid; u < N5; u += THREADS) {
            if (u == v_rm) continue;
            uint16_t sv = st[u];
            if (sv & 0xC000u) continue;
            int deg = (int)(sv & 0x3FFFu);
            uint8_t diff = (uint8_t)(tb[u] - cur_t);
            bool is_tabu = (diff > 0 && diff < 64);
            bool aspire = (cur_edges + deg == 0) || (cur_edges + deg < cur_min_e);
            if (is_tabu && !aspire) continue;
            int sc = (deg << 12) + (int)(xorshift64(lr2) & 0xFF);
            if (sc < loc_sc) { loc_sc = sc; loc_v = u; }
        }
        sh_best_sc[tid] = loc_sc; sh_best_u[tid] = loc_v;
        __syncthreads();
        for (int off = 128; off > 0; off >>= 1) {
            if (tid < off && sh_best_sc[tid + off] < sh_best_sc[tid]) {
                sh_best_sc[tid] = sh_best_sc[tid + off];
                sh_best_u[tid] = sh_best_u[tid + off];
            }
            __syncthreads();
        }
        int v_in = sh_best_u[0];
        if (v_in < 0) v_in = v_rm;

        if (tid == 0) {
            int d_in = (int)(st[v_in] & 0x3FFFu);
            st[v_in] |= 0x8000u;
            sh_slist[s_v_idx] = v_in;
            s_edges += d_in;
            s_v_in = v_in;
        }
        __syncthreads();
        update_nbrs5(s_v_in, +1, st);
        __syncthreads();
    }

    for (int u = tid; u < N5; u += THREADS) { st_g[u] = st[u]; tb_g[u] = tb[u]; }
    for (int i = tid; i < s_sz; i += THREADS) sl_g[i] = sh_slist[i];
    if (tid == 0) {
        g_sz[b] = s_sz;
        g_edges[b] = s_edges;
        g_best_sz[b] = s_best_sz;
        g_rng[b] = s_rng;
    }
}

// =========================================================================
// HOST UTILITIES
// =========================================================================
static uint64_t hrng_next(uint64_t &s) {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s;
}

static bool h_is_masked5(int u, const std::string& mask) {
    if (mask == "none") return false;
    // Exact W55555 matrix norms from Stage 22 Cycle 1:
    static const int A[5][5] = {
        {1,1,0,1,4}, {1,3,6,6,0}, {3,6,6,0,1}, {0,1,3,6,1}, {1,0,1,3,1}
    };
    int c[5]; dec5(u, c);
    int r[5];
    for (int i = 0; i < 5; ++i) {
        int s = 0; for (int j = 0; j < 5; ++j) s += A[i][j] * c[j];
        r[i] = s % 7;
    }
    if (mask == "W55555") {
        // omits {3,4}, {2,3}, {0,6}, {2,3}, {0,6}
        if (r[0] == 3 || r[0] == 4) return true;
        if (r[1] == 2 || r[1] == 3) return true;
        if (r[2] == 0 || r[2] == 6) return true;
        if (r[3] == 2 || r[3] == 3) return true;
        if (r[4] == 0 || r[4] == 6) return true;
        return false;
    }
    if (mask == "W66666") {
        // Relax every wall by +1 plane: omits ONLY {3}, {2}, {0}, {2}, {0} -> 6^5 = 7,776v!
        if (r[0] == 3 || r[1] == 2 || r[2] == 0 || r[3] == 2 || r[4] == 0) return true;
        return false;
    }
    if (mask == "W66666_alt") {
        // Alternating relaxation: omits {4}, {2}, {6}, {3}, {0} -> 6^5 = 7,776v!
        if (r[0] == 4 || r[1] == 2 || r[2] == 6 || r[3] == 3 || r[4] == 0) return true;
        return false;
    }
    return false;
}

static int h_verify5(const std::vector<int>& S, const std::string& mask) {
    std::vector<uint8_t> occ(N5, 0);
    for (int u : S) {
        if (u < 0 || u >= N5 || occ[u]) return 999999;
        if (h_is_masked5(u, mask)) return 888888;
        occ[u] = 1;
    }
    int conf = 0;
    for (int u : S) {
        int c[5]; dec5(u, c);
        for (int k = 0; k < 243; ++k) {
            int tmp = k, y = 0;
            for (int i = 0; i < 5; ++i) { int nc = (c[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; y = y * 7 + nc; }
            if (y != u && occ[y]) conf++;
        }
    }
    return conf / 2;
}

static void h_build5(
    const std::vector<int>& S, const std::string& mask,
    uint16_t* st, uint8_t* tb, int* slist, int& sz, int& edges
) {
    memset(st, 0, sizeof(uint16_t) * N5);
    memset(tb, 192, sizeof(uint8_t) * N5);
    if (mask != "none") for (int u = 0; u < N5; ++u) if (h_is_masked5(u, mask)) st[u] = 0x4000u;
    sz = (int)S.size();
    for (int idx = 0; idx < sz; ++idx) {
        int u = S[idx];
        slist[idx] = u;
        st[u] |= 0x8000u;
        int c[5]; dec5(u, c);
        for (int k = 0; k < 243; ++k) {
            int tmp = k, y = 0;
            for (int i = 0; i < 5; ++i) { int nc = (c[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; y = y * 7 + nc; }
            if (y != u) st[y]++;
        }
    }
    int e2 = 0;
    for (int i = 0; i < sz; ++i) e2 += (int)(st[slist[i]] & 0x3FFFu);
    edges = e2 / 2;
}

static std::vector<int> load_txt5(const std::string& path, const std::string& mask) {
    std::vector<int> res;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open %s\n", path.c_str()); exit(1); }
    std::string line;
    while (std::getline(fin, line)) {
        std::istringstream iss(line);
        int c[5], k = 0;
        while (k < 5 && (iss >> c[k])) k++;
        if (k == 5) {
            int u = enc5(c);
            if (!h_is_masked5(u, mask)) res.push_back(u);
        }
    }
    return res;
}

int main(int argc, char** argv) {
    std::string mask = "none";
    std::string seeds_csv = "";
    std::string out_path = "";
    int B = 512, rounds = 40, steps = 60000, target_sz = 368;
    int cold_pct = 50;
    uint64_t seed_val = 23101ULL;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mask" && i + 1 < argc) mask = argv[++i];
        else if (a == "--seed-files" && i + 1 < argc) seeds_csv = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_sz = atoi(argv[++i]);
        else if (a == "--cold-pct" && i + 1 < argc) cold_pct = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
    }

    int active_n = 0;
    for (int u = 0; u < N5; ++u) if (!h_is_masked5(u, mask)) active_n++;
    size_t smem_bytes = ((size_t)N5 * 2 + 15) & ~15;
    smem_bytes += N5;

    printf("[c7_d5_unrestricted_smem_forge] mask=%s active=%d B=%d rounds=%d steps=%d cold_pct=%d smem=%zuB seed=%llu\n",
           mask.c_str(), active_n, B, rounds, steps, cold_pct, smem_bytes, (unsigned long long)seed_val);
    fflush(stdout);

    std::vector<std::vector<int>> init_seeds;
    if (!seeds_csv.empty()) {
        std::stringstream ss(seeds_csv);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (tok.empty()) continue;
            auto s = load_txt5(tok, mask);
            int c = h_verify5(s, mask);
            printf("  Loaded seed %s: size=%zu conflicts=%d\n", tok.c_str(), s.size(), c);
            if (c != 0) return 1;
            if (!s.empty()) init_seeds.push_back(s);
        }
    }

    std::vector<uint16_t> h_st((size_t)B * N5, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N5, 192);
    std::vector<int>      h_slist((size_t)B * MAX_SLIST, 0);
    std::vector<int>      h_sz(B, 0), h_edges(B, 0), h_best_sz(B, 0);
    std::vector<int>      h_best_verts((size_t)B * MAX_SLIST, 0);
    std::vector<uint64_t> h_rng(B, 0);

    uint64_t hrng = seed_val * 6364136223846793005ULL + 1442695040888963407ULL;
    int n_seeded = init_seeds.empty() ? 0 : (B * (100 - cold_pct)) / 100;
    for (int b = 0; b < B; ++b) {
        h_rng[b] = hrng_next(hrng) ^ ((uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL);
        std::vector<int> S;
        if (b < n_seeded) {
            S = init_seeds[b % init_seeds.size()];
            // Diversify: apply random B_5 + Z_7^5 automorphism if mask=="none", plus drop 0..25 verts!
            if (mask == "none" && b >= (int)init_seeds.size()) {
                int perm[5] = {0,1,2,3,4}, sgn[5], sh[5];
                for (int i = 4; i > 0; --i) std::swap(perm[i], perm[hrng_next(hrng) % (i + 1)]);
                for (int i = 0; i < 5; ++i) { sgn[i] = (hrng_next(hrng) & 1) ? 1 : -1; sh[i] = hrng_next(hrng) % 7; }
                for (int& u : S) {
                    int c[5], nc[5]; dec5(u, c);
                    for (int i = 0; i < 5; ++i) nc[i] = ((sgn[i] * c[perm[i]] + sh[i]) % 7 + 7) % 7;
                    u = enc5(nc);
                }
            }
            if (b >= (int)init_seeds.size()) {
                int dk = (int)(hrng_next(hrng) % 24);
                for (int k = 0; k < dk && S.size() > 16; ++k) {
                    size_t p = hrng_next(hrng) % S.size(); S[p] = S.back(); S.pop_back();
                }
            }
        } else {
            std::vector<uint8_t> blocked(N5, 0);
            for (int t = 0; t < 16000 && (int)S.size() < MAX_SLIST - 2; ++t) {
                int u = (int)(hrng_next(hrng) % (uint64_t)N5);
                if (blocked[u] || h_is_masked5(u, mask)) continue;
                S.push_back(u);
                int c[5]; dec5(u, c);
                for (int k = 0; k < 243; ++k) {
                    int tmp = k, y = 0;
                    for (int i = 0; i < 5; ++i) { int nc = (c[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; y = y * 7 + nc; }
                    blocked[y] = 1;
                }
            }
        }
        h_build5(S, mask, &h_st[(size_t)b * N5], &h_tb[(size_t)b * N5],
                 &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b]);
        h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    uint16_t *d_st; uint8_t *d_tb; int *d_slist, *d_sz, *d_edges, *d_best_sz, *d_best_verts; uint64_t *d_rng;
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * N5 * sizeof(uint16_t)));
    CHECK_CUDA(cudaMalloc(&d_tb, (size_t)B * N5 * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_edges, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_verts, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));

    CHECK_CUDA(cudaFuncSetAttribute(d5_smem_cavity_superfluid_kernel,
        cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes));

    auto upload_all = [&]() {
        CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N5 * sizeof(uint16_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N5 * sizeof(uint8_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_slist, h_slist.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_sz, h_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_edges, h_edges.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_sz, h_best_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_verts, h_best_verts.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), B * sizeof(uint64_t), cudaMemcpyHostToDevice));
    };
    upload_all();

    const int W64 = (N5 + 63) / 64;
    std::vector<std::vector<int>> elite_pool;
    std::vector<std::vector<uint64_t>> elite_bits;
    std::vector<int> elite_sz;
    int global_best_sz = -1;
    std::vector<int> global_best_S;
    auto t0 = std::chrono::steady_clock::now();

    std::vector<uint16_t> trans_hist(N5, 0);
    std::vector<int> touched; touched.reserve(N5);

    for (int rd = 0; rd < rounds; ++rd) {
        d5_smem_cavity_superfluid_kernel<<<B, THREADS, smem_bytes>>>(
            B, d_st, d_tb, d_slist, d_sz, d_edges, d_best_sz, d_best_verts, d_rng, steps, target_sz);
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_verts.data(), d_best_verts, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_rng.data(), d_rng, B * sizeof(uint64_t), cudaMemcpyDeviceToHost));

        std::vector<int> order(B); for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int c){ return h_best_sz[a] > h_best_sz[c]; });
        int rd_best = h_best_sz[order[0]];
        int hits = 0; for (int b = 0; b < B; ++b) if (h_best_sz[b] == rd_best) hits++;

        for (int k = 0; k < std::min(B, 24); ++k) {
            int b = order[k]; int sz = h_best_sz[b];
            if (sz <= 0) continue;
            std::vector<int> S(h_best_verts.begin() + (size_t)b * MAX_SLIST,
                               h_best_verts.begin() + (size_t)b * MAX_SLIST + sz);
            std::vector<uint64_t> bits(W64, 0ULL);
            for (int u : S) bits[u >> 6] |= (1ULL << (u & 63));
            bool dup = false;
            for (const auto& eb : elite_bits) {
                int diff = 0;
                for (int w = 0; w < W64; ++w) diff += __builtin_popcountll(bits[w] ^ eb[w]);
                if (diff < 6) { dup = true; break; }
            }
            if (!dup) { elite_pool.push_back(S); elite_bits.push_back(bits); elite_sz.push_back(sz); }
        }
        if (elite_pool.size() > 64) {
            std::vector<size_t> eo(elite_pool.size()); for (size_t i = 0; i < eo.size(); ++i) eo[i] = i;
            std::sort(eo.begin(), eo.end(), [&](size_t a, size_t c){ return elite_sz[a] > elite_sz[c]; });
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int> ns;
            for (size_t i = 0; i < 64; ++i) { np.push_back(elite_pool[eo[i]]); nb.push_back(elite_bits[eo[i]]); ns.push_back(elite_sz[eo[i]]); }
            elite_pool.swap(np); elite_bits.swap(nb); elite_sz.swap(ns);
        }

        if (rd_best > global_best_sz) {
            int b0 = order[0];
            std::vector<int> cand(h_best_verts.begin() + (size_t)b0 * MAX_SLIST,
                                  h_best_verts.begin() + (size_t)b0 * MAX_SLIST + rd_best);
            int conf = h_verify5(cand, mask);
            if (conf != 0) { fprintf(stderr, "CRITICAL: conf=%d!\n", conf); return 2; }
            global_best_sz = rd_best; global_best_S = cand;
            if (!out_path.empty()) {
                FILE* f = fopen(out_path.c_str(), "w");
                for (int u : cand) {
                    int c[5]; dec5(u, c);
                    fprintf(f, "%d %d %d %d %d\n", c[0], c[1], c[2], c[3], c[4]);
                }
                fclose(f);
            }
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("[rd %2d/%2d | %6.2fs] best=|S|=%d hits=%d elites=%zu\n",
               rd + 1, rounds, dt, global_best_sz, hits, elite_pool.size());
        fflush(stdout);
        if (global_best_sz >= target_sz) { printf("TARGET REACHED (%d >= %d)!\n", global_best_sz, target_sz); break; }

        // Between-round Exact B_5 + Z_7^5 Aligned XOR+POPCOUNT Crossover on bottom 45% of blocks!
        if (rd + 1 < rounds && elite_pool.size() >= 2) {
            CHECK_CUDA(cudaMemcpy(h_st.data(), d_st, (size_t)B * N5 * sizeof(uint16_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_tb.data(), d_tb, (size_t)B * N5 * sizeof(uint8_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_slist.data(), d_slist, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_sz.data(), d_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_edges.data(), d_edges, B * sizeof(int), cudaMemcpyDeviceToHost));

            std::vector<uint8_t> occ(N5, 0);
            int cut = (B * 55) / 100;
            for (int k = cut; k < B; ++k) {
                int b = order[k];
                size_t p1 = hrng_next(hrng) % std::min<size_t>(elite_pool.size(), 16);
                size_t p2 = hrng_next(hrng) % elite_pool.size();
                if (p2 == p1) p2 = (p1 + 1) % elite_pool.size();

                const auto& A = elite_pool[p1];
                std::vector<int> Bset = elite_pool[p2];

                if (mask == "none") {
                    // Try 4 random B_5 signed permutations + exact Z_7^5 translation histogram alignment!
                    int best_ov = -1;
                    std::vector<int> best_B = Bset;
                    int max_allowed = std::max(1, (int)(A.size() * 92 / 100));
                    for (int tr = 0; tr < 4; ++tr) {
                        int perm[5] = {0,1,2,3,4}, sgn[5] = {1,1,1,1,1};
                        if (tr > 0) {
                            for (int i = 4; i > 0; --i) std::swap(perm[i], perm[hrng_next(hrng) % (i + 1)]);
                            for (int i = 0; i < 5; ++i) sgn[i] = (hrng_next(hrng) & 1) ? 1 : -1;
                        }
                        std::vector<int> Bperm(Bset.size());
                        for (size_t j = 0; j < Bset.size(); ++j) {
                            int c[5], nc[5]; dec5(Bset[j], c);
                            for (int i = 0; i < 5; ++i) nc[i] = ((sgn[i] * c[perm[i]]) % 7 + 7) % 7;
                            Bperm[j] = enc5(nc);
                        }
                        touched.clear();
                        for (int ua : A) {
                            int ca[5]; dec5(ua, ca);
                            for (int ub : Bperm) {
                                int cb[5], dt5[5]; dec5(ub, cb);
                                for (int i = 0; i < 5; ++i) dt5[i] = (ca[i] - cb[i] + 7) % 7;
                                int te = enc5(dt5);
                                if (trans_hist[te] == 0) touched.push_back(te);
                                trans_hist[te]++;
                            }
                        }
                        int bt = 0, bov = -1;
                        for (int te : touched) {
                            int ov = (int)trans_hist[te];
                            if (ov <= max_allowed && ov > bov) { bov = ov; bt = te; }
                            trans_hist[te] = 0;
                        }
                        if (bov > best_ov) {
                            best_ov = bov;
                            int sh[5]; dec5(bt, sh);
                            best_B.resize(Bperm.size());
                            for (size_t j = 0; j < Bperm.size(); ++j) {
                                int c[5], nc[5]; dec5(Bperm[j], c);
                                for (int i = 0; i < 5; ++i) nc[i] = (c[i] + sh[i]) % 7;
                                best_B[j] = enc5(nc);
                            }
                        }
                    }
                    Bset.swap(best_B);
                }

                std::vector<uint64_t> bits2(W64, 0ULL);
                for (int u : Bset) bits2[u >> 6] |= (1ULL << (u & 63));
                std::vector<int> child, symdiff;
                for (int u : A) {
                    if ((bits2[u >> 6] >> (u & 63)) & 1ULL) child.push_back(u);
                    else symdiff.push_back(u);
                }
                for (int u : Bset) {
                    if (!((elite_bits[p1][u >> 6] >> (u & 63)) & 1ULL)) symdiff.push_back(u);
                }
                for (size_t i = symdiff.size(); i > 1; --i) {
                    size_t j = hrng_next(hrng) % i; std::swap(symdiff[i - 1], symdiff[j]);
                }
                for (int u : child) occ[u] = 1;
                for (int u : symdiff) {
                    int c[5]; dec5(u, c);
                    bool adj = false;
                    for (int kk = 0; kk < 243; ++kk) {
                        int tmp = kk, y = 0;
                        for (int i = 0; i < 5; ++i) { int nc = (c[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; y = y * 7 + nc; }
                        if (occ[y]) { adj = true; break; }
                    }
                    if (!adj) { child.push_back(u); occ[u] = 1; }
                }
                for (int u : child) occ[u] = 0;
                int kick = 1 + (int)(hrng_next(hrng) & 7);
                for (int dk = 0; dk < kick && child.size() > 16; ++dk) {
                    size_t p = hrng_next(hrng) % child.size(); child[p] = child.back(); child.pop_back();
                }
                h_build5(child, mask, &h_st[(size_t)b * N5], &h_tb[(size_t)b * N5],
                         &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b]);
            }
            upload_all();
        }
    }

    printf("[DONE] d=5 mask=%s FINAL best=|S|=%d (0 conflicts verified)\n", mask.c_str(), global_best_sz);
    cudaFree(d_st); cudaFree(d_tb); cudaFree(d_slist); cudaFree(d_sz);
    cudaFree(d_edges); cudaFree(d_best_sz); cudaFree(d_best_verts); cudaFree(d_rng);
    return 0;
}
