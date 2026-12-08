/*
 * Stage 22 Cycle 2 — Wedge A Engine 2:
 * High-N General CSR Canonical Superfluid Min-Conflict Tabu + Bit-Sliced XOR+POPCOUNT Crossover
 * (100% Dynamic SMEM up to N=20,000 -> covers C_5 x W_55555 (15,625v), C_5 x W_5566 (4,500v),
 *  sheared 5^6 (15,625v), sheared 5^5*6 (18,750v); L2-resident global path for N up to 100,000 -> 5^7 (78,125v)!)
 *
 * Features:
 *   - Reads Wedge B's exact .qgraph format directly (no .gbin temp files needed!).
 *   - Optional --seed-ids file (plain whitespace-separated vertex IDs) for seeded starts.
 *   - Optional --c5-base <n_base> to track exact C_5 slice counts, self-complementary quadratic lift Q,
 *     baseR5 lift, and s15 lift on C_5 x W_55555 / C_5 x W_5566!
 *   - Zero-aliasing 128-step circular uint8_t tabu hygiene, exact host 0-conflict audit before saving JSON.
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

#define THREADS 256
#define MAX_SLIST 4096
#define SMEM_MAX_N 20000

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

template <bool USE_SMEM>
__global__ void general_csr_superfluid_kernel(
    int N, int B, int max_slist,
    const int* __restrict__ d_row_ptr,
    const int* __restrict__ d_col_idx,
    uint16_t* __restrict__ g_st,         // [B * N] bit15=inS, bits0..14=deg
    uint8_t*  __restrict__ g_tb,         // [B * N]
    int*      __restrict__ g_slist,      // [B * max_slist]
    int*      __restrict__ g_sz,         // [B]
    int*      __restrict__ g_edges,      // [B]
    int*      __restrict__ g_best_sz,    // [B]
    int*      __restrict__ g_best_verts, // [B * max_slist]
    uint64_t* __restrict__ g_rng,        // [B]
    int num_steps, int target_sz
) {
    extern __shared__ uint8_t dyn_smem[];
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    uint16_t* st_g = g_st + (size_t)b * N;
    uint8_t*  tb_g = g_tb + (size_t)b * N;
    int* slist_g   = g_slist + (size_t)b * max_slist;
    int* bestv_g   = g_best_verts + (size_t)b * max_slist;

    uint16_t* st = USE_SMEM ? reinterpret_cast<uint16_t*>(dyn_smem) : st_g;
    uint8_t*  tb = USE_SMEM ? (dyn_smem + ((N * 2 + 15) & ~15)) : tb_g;

    if constexpr (USE_SMEM) {
        for (int u = tid; u < N; u += THREADS) {
            st[u] = st_g[u];
            tb[u] = tb_g[u];
        }
    }

    __shared__ int sh_best_u[THREADS];
    __shared__ int sh_best_sc[THREADS];
    __shared__ int sh_conf_idx[MAX_SLIST];
    __shared__ int s_sz, s_edges, s_best_sz, s_nconf, s_action, s_v_idx, s_u_out, s_v_in, s_stag, s_min_e;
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

    int base_tenure = 5 + (b % 37);
    int noise_pct   = 3 + ((b / 37) % 24);
    int stag_limit  = 5000 + (b % 8) * 7000;

    for (int step = 0; step < num_steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0xFF);
        if (step == 0) {
            for (int u = tid; u < N; u += THREADS) tb[u] = 192;
            __syncthreads();
        } else if ((step & 127) == 0) {
            uint8_t park = (uint8_t)((cur_t + 192) & 0xFF);
            for (int u = tid; u < N; u += THREADS) {
                uint8_t d = (uint8_t)(tb[u] - cur_t);
                if (d == 0 || d >= 64) tb[u] = park;
            }
            __syncthreads();
        }

        // Snapshot whenever feasible and strictly improved (100% sync-safe!)
        int do_snap = (s_edges == 0 && s_sz > s_best_sz);
        int do_stop = (s_edges == 0 && s_sz >= target_sz);
        __syncthreads();
        if (do_snap) {
            if (tid == 0) s_best_sz = s_sz;
            for (int i = tid; i < s_sz; i += THREADS) bestv_g[i] = slist_g[i];
            __syncthreads();
        }
        if (do_stop) break;

        if (tid == 0) {
            if (s_edges == 0 && s_sz < max_slist - 2) {
                s_action = 0; // ADD!
                s_stag = 0;
                s_min_e = 999999;
            } else {
                if (s_edges < s_min_e) { s_min_e = s_edges; s_stag = 0; }
                else s_stag++;
                if (s_stag >= stag_limit && s_sz > 8) {
                    s_action = 2; // Breakout drop 1!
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
            int loc_sc = 0x7FFFFFFF, loc_u = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)step << 11);
            for (int u = tid; u < N; u += THREADS) {
                uint16_t sv = st[u];
                if (!(sv & 0x8000u)) {
                    int deg = (int)(sv & 0x7FFFu);
                    int sc = (deg << 12) + (int)(xorshift64(lr) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                }
            }
            sh_best_sc[tid] = loc_sc; sh_best_u[tid] = loc_u;
            __syncthreads();
            for (int off = THREADS >> 1; off > 0; off >>= 1) {
                if (tid < off && sh_best_sc[tid + off] < sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + off];
                    sh_best_u[tid] = sh_best_u[tid + off];
                }
                __syncthreads();
            }
            int u_add = sh_best_u[0];
            if (u_add >= 0) {
                if (tid == 0) {
                    int d_add = (int)(st[u_add] & 0x7FFFu);
                    st[u_add] |= 0x8000u;
                    slist_g[s_sz++] = u_add;
                    s_edges += d_add;
                    s_min_e = s_edges;
                    xorshift64(s_rng);
                }
                __syncthreads();
                int p0 = d_row_ptr[u_add], p1 = d_row_ptr[u_add + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) st[d_col_idx[e]]++;
                __syncthreads();
            }
            continue;
        }

        if (s_action == 2) {
            int loc_i = -1, loc_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 7);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = slist_g[i];
                int d = (int)(st[v] & 0x7FFFu);
                int sc = (d << 12) + (int)(xorshift64(lr) & 0xFF);
                if (sc > loc_sc) { loc_sc = sc; loc_i = i; }
            }
            sh_best_sc[tid] = loc_sc; sh_best_u[tid] = loc_i;
            __syncthreads();
            for (int off = THREADS >> 1; off > 0; off >>= 1) {
                if (tid < off && sh_best_sc[tid + off] > sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + off];
                    sh_best_u[tid] = sh_best_u[tid + off];
                }
                __syncthreads();
            }
            int idx = sh_best_u[0];
            if (idx >= 0) {
                if (tid == 0) {
                    int v = slist_g[idx];
                    s_u_out = v;
                    s_edges -= (int)(st[v] & 0x7FFFu);
                    st[v] &= 0x7FFFu;
                    slist_g[idx] = slist_g[--s_sz];
                }
                __syncthreads();
                int v = s_u_out;
                int p0 = d_row_ptr[v], p1 = d_row_ptr[v + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) st[d_col_idx[e]]--;
                __syncthreads();
            }
            continue;
        }

        // Action 1: Canonical Superfluid Swap (u_out -> v_in)
        int loc_max_i = -1, loc_max_sc = -1;
        uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
        for (int i = tid; i < s_sz; i += THREADS) {
            int v = slist_g[i];
            int d = (int)(st[v] & 0x7FFFu);
            if (d > 0) {
                int ci = atomicAdd(&s_nconf, 1);
                if (ci < MAX_SLIST) sh_conf_idx[ci] = i;
                int sc = (d << 8) + (int)(xorshift64(lr) & 0xFF);
                if (sc > loc_max_sc) { loc_max_sc = sc; loc_max_i = i; }
            }
        }
        sh_best_u[tid] = loc_max_i; sh_best_sc[tid] = loc_max_sc;
        __syncthreads();
        for (int off = THREADS >> 1; off > 0; off >>= 1) {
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
            int v = slist_g[s_v_idx];
            s_u_out = v;
            s_edges -= (int)(st[v] & 0x7FFFu);
            st[v] &= 0x7FFFu;
            int ten = base_tenure + (int)((r >> 32) % 11ULL);
            tb[v] = (uint8_t)((cur_t + ten) & 0xFF);
        }
        __syncthreads();

        int v_rm = s_u_out;
        int p0 = d_row_ptr[v_rm], p1 = d_row_ptr[v_rm + 1];
        for (int e = p0 + tid; e < p1; e += THREADS) st[d_col_idx[e]]--;
        __syncthreads();

        int cur_edges = s_edges;
        int cur_min_e = s_min_e;
        int loc_sc = 0x7FFFFFFF, loc_v = -1;
        uint64_t lr2 = s_rng ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)step << 13);
        for (int u = tid; u < N; u += THREADS) {
            if (u == v_rm) continue;
            uint16_t sv = st[u];
            if (sv & 0x8000u) continue;
            int deg = (int)(sv & 0x7FFFu);
            uint8_t diff = (uint8_t)(tb[u] - cur_t);
            bool is_tabu = (diff > 0 && diff < 64);
            bool aspire = (cur_edges + deg == 0) || (cur_edges + deg < cur_min_e);
            if (is_tabu && !aspire) continue;
            int sc = (deg << 12) + (int)(xorshift64(lr2) & 0xFF);
            if (sc < loc_sc) { loc_sc = sc; loc_v = u; }
        }
        sh_best_sc[tid] = loc_sc; sh_best_u[tid] = loc_v;
        __syncthreads();
        for (int off = THREADS >> 1; off > 0; off >>= 1) {
            if (tid < off && sh_best_sc[tid + off] < sh_best_sc[tid]) {
                sh_best_sc[tid] = sh_best_sc[tid + off];
                sh_best_u[tid] = sh_best_u[tid + off];
            }
            __syncthreads();
        }
        int v_in = sh_best_u[0];
        if (v_in < 0) v_in = v_rm;

        if (tid == 0) {
            int d_in = (int)(st[v_in] & 0x7FFFu);
            st[v_in] |= 0x8000u;
            slist_g[s_v_idx] = v_in;
            s_edges += d_in;
            s_v_in = v_in;
        }
        __syncthreads();
        int q0 = d_row_ptr[s_v_in], q1 = d_row_ptr[s_v_in + 1];
        for (int e = q0 + tid; e < q1; e += THREADS) st[d_col_idx[e]]++;
        __syncthreads();
    }

    if constexpr (USE_SMEM) {
        for (int u = tid; u < N; u += THREADS) {
            st_g[u] = st[u];
            tb_g[u] = tb[u];
        }
    }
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

static int64_t eval_c5_quad_h(const int c[5]) {
    int64_t best = 0;
    for (int k = 0; k < 5; ++k) {
        int64_t q = (int64_t)c[k] * c[k]
                  + (int64_t)(c[(k + 1) % 5] + c[(k + 4) % 5])
                  * (int64_t)(c[(k + 2) % 5] + c[(k + 3) % 5]);
        if (q > best) best = q;
    }
    return best;
}

static int64_t eval_c5_bilin_h(const int c[5], const int64_t b[5]) {
    int64_t best = 0;
    for (int ri = 0; ri < 2; ++ri) {
        int r = (ri == 0) ? 2 : 3;
        for (int s = 0; s < 5; ++s) {
            int64_t q = 0;
            for (int h = 0; h < 5; ++h) q += (int64_t)c[h] * b[(r * h + s) % 5];
            if (q > best) best = q;
        }
    }
    return best;
}

struct CSRGraph {
    int N = 0;
    int M = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
};

static CSRGraph load_qgraph(const std::string& path) {
    FILE* f = fopen(path.c_str(), "r");
    if (!f) { fprintf(stderr, "ERROR: cannot open %s\n", path.c_str()); exit(1); }
    int N, M, is_w, max_w;
    if (fscanf(f, "%d %d %d %d", &N, &M, &is_w, &max_w) != 4) {
        fprintf(stderr, "Bad qgraph header in %s\n", path.c_str()); exit(1);
    }
    // Skip N weights
    int dummy;
    for (int i = 0; i < N; ++i) {
        if (fscanf(f, "%d", &dummy) != 1) { fprintf(stderr, "Bad weights in %s\n", path.c_str()); exit(1); }
    }
    std::vector<std::vector<int>> adj(N);
    for (int i = 0; i < M; ++i) {
        int u, v;
        if (fscanf(f, "%d %d", &u, &v) != 2) { fprintf(stderr, "Bad edge %d in %s\n", i, path.c_str()); exit(1); }
        if (u != v) {
            adj[u].push_back(v);
            adj[v].push_back(u);
        }
    }
    fclose(f);
    CSRGraph g;
    g.N = N;
    g.row_ptr.assign(N + 1, 0);
    for (int u = 0; u < N; ++u) {
        auto& a = adj[u];
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
        g.row_ptr[u + 1] = g.row_ptr[u] + (int)a.size();
    }
    g.M = g.row_ptr[N] / 2;
    g.col_idx.resize(g.row_ptr[N]);
    for (int u = 0; u < N; ++u) {
        std::copy(adj[u].begin(), adj[u].end(), g.col_idx.begin() + g.row_ptr[u]);
    }
    return g;
}

static int host_verify_csr(const CSRGraph& g, const std::vector<int>& S) {
    std::vector<uint8_t> inS(g.N, 0);
    for (int u : S) {
        if (u < 0 || u >= g.N || inS[u]) return 999999;
        inS[u] = 1;
    }
    int conf = 0;
    for (int u : S) {
        for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) {
            if (inS[g.col_idx[e]]) conf++;
        }
    }
    return conf / 2;
}

static void host_build_csr_state(
    const CSRGraph& g, const std::vector<int>& S,
    uint16_t* st, uint8_t* tb, int* slist, int& sz, int& edges
) {
    memset(st, 0, sizeof(uint16_t) * g.N);
    memset(tb, 192, sizeof(uint8_t) * g.N);
    sz = (int)S.size();
    for (int i = 0; i < sz; ++i) {
        int u = S[i];
        slist[i] = u;
        st[u] |= 0x8000u;
        for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) st[g.col_idx[e]]++;
    }
    int e2 = 0;
    for (int i = 0; i < sz; ++i) e2 += (int)(st[slist[i]] & 0x7FFFu);
    edges = e2 / 2;
}

static std::vector<int> load_seed_ids(const std::string& path) {
    std::vector<int> ids;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open seed ids %s\n", path.c_str()); exit(1); }
    int x;
    while (fin >> x) ids.push_back(x);
    return ids;
}

int main(int argc, char** argv) {
    std::string qgraph_path = "";
    std::string seed_path = "";
    std::string out_path = "";
    int B = 256;
    int rounds = 24;
    int steps = 40000;
    int target_sz = 999999;
    int c5_base = 0;
    uint64_t seed_val = 22101ULL;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--qgraph" && i + 1 < argc) qgraph_path = argv[++i];
        else if (a == "--seed-ids" && i + 1 < argc) seed_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_sz = atoi(argv[++i]);
        else if (a == "--c5-base" && i + 1 < argc) c5_base = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
    }

    if (qgraph_path.empty()) { fprintf(stderr, "Need --qgraph\n"); return 1; }
    CSRGraph g = load_qgraph(qgraph_path);
    int N = g.N;
    bool use_smem = (N <= SMEM_MAX_N);
    size_t smem_bytes = use_smem ? (((size_t)N * 2 + 15) & ~15) + N : 0;

    printf("[general_csr_superfluid_forge] qgraph=%s N=%d M=%d avg_deg=%.2f B=%d rounds=%d steps=%d smem=%s(%zuB) c5_base=%d\n",
           qgraph_path.c_str(), N, g.M, 2.0 * g.M / N, B, rounds, steps,
           use_smem ? "YES" : "NO(L2)", smem_bytes, c5_base);
    fflush(stdout);

    std::vector<int> init_seed;
    if (!seed_path.empty()) {
        init_seed = load_seed_ids(seed_path);
        int sc = host_verify_csr(g, init_seed);
        printf("  Loaded seed %s: size=%zu conflicts=%d\n", seed_path.c_str(), init_seed.size(), sc);
        if (sc != 0) { fprintf(stderr, "Seed has conflicts!\n"); return 1; }
    }

    std::vector<uint16_t> h_st((size_t)B * N, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N, 192);
    std::vector<int>      h_slist((size_t)B * MAX_SLIST, 0);
    std::vector<int>      h_sz(B, 0), h_edges(B, 0), h_best_sz(B, 0);
    std::vector<int>      h_best_verts((size_t)B * MAX_SLIST, 0);
    std::vector<uint64_t> h_rng(B, 0);

    uint64_t hrng = seed_val * 6364136223846793005ULL + 1442695040888963407ULL;
    for (int b = 0; b < B; ++b) {
        h_rng[b] = hrng_next(hrng) ^ ((uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL);
        std::vector<int> S;
        if (!init_seed.empty() && b < (B * 3) / 4) {
            S = init_seed;
            if (b > 0) {
                int dk = (int)(hrng_next(hrng) % std::max<size_t>(1, S.size() / 10 + 1));
                for (int k = 0; k < dk && S.size() > 2; ++k) {
                    size_t p = hrng_next(hrng) % S.size();
                    S[p] = S.back(); S.pop_back();
                }
            }
        } else {
            std::vector<uint8_t> blocked(N, 0);
            int trials = std::min(N, 15000);
            for (int t = 0; t < trials && (int)S.size() < MAX_SLIST - 2; ++t) {
                int u = (int)(hrng_next(hrng) % (uint64_t)N);
                if (blocked[u]) continue;
                S.push_back(u);
                blocked[u] = 1;
                for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 1;
            }
        }
        host_build_csr_state(g, S, &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                             &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b]);
        h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    int *d_row_ptr, *d_col_idx, *d_slist, *d_sz, *d_edges, *d_best_sz, *d_best_verts;
    uint16_t *d_st; uint8_t *d_tb; uint64_t *d_rng;
    size_t vram = (size_t)B * N * 3 + (size_t)B * MAX_SLIST * 8 + g.col_idx.size() * 4 + (N + 1) * 4;
    printf("  Allocating %.2f MiB VRAM (limit <= 4096 MiB)...\n", vram / (1024.0 * 1024.0));
    CHECK_CUDA(cudaMalloc(&d_row_ptr, (N + 1) * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_col_idx, g.col_idx.size() * sizeof(int)));
    CHECK_CUDA(cudaMemcpy(d_row_ptr, g.row_ptr.data(), (N + 1) * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_col_idx, g.col_idx.data(), g.col_idx.size() * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * N * sizeof(uint16_t)));
    CHECK_CUDA(cudaMalloc(&d_tb, (size_t)B * N * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_edges, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_verts, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));

    if (use_smem && smem_bytes > 24576) {
        CHECK_CUDA(cudaFuncSetAttribute(general_csr_superfluid_kernel<true>,
            cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes));
    }

    auto upload_all = [&]() {
        CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N * sizeof(uint16_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N * sizeof(uint8_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_slist, h_slist.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_sz, h_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_edges, h_edges.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_sz, h_best_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_verts, h_best_verts.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), B * sizeof(uint64_t), cudaMemcpyHostToDevice));
    };
    upload_all();

    int W64 = (N + 63) / 64;
    std::vector<std::vector<int>> elite_pool;
    std::vector<std::vector<uint64_t>> elite_bits;
    std::vector<int> elite_sz;
    int global_best_sz = -1;
    int64_t global_best_Q = -1;
    std::vector<int> global_best_S;
    auto t0 = std::chrono::steady_clock::now();

    for (int rd = 0; rd < rounds; ++rd) {
        if (use_smem) {
            general_csr_superfluid_kernel<true><<<B, THREADS, smem_bytes>>>(
                N, B, MAX_SLIST, d_row_ptr, d_col_idx, d_st, d_tb, d_slist,
                d_sz, d_edges, d_best_sz, d_best_verts, d_rng, steps, target_sz);
        } else {
            general_csr_superfluid_kernel<false><<<B, THREADS>>>(
                N, B, MAX_SLIST, d_row_ptr, d_col_idx, d_st, d_tb, d_slist,
                d_sz, d_edges, d_best_sz, d_best_verts, d_rng, steps, target_sz);
        }
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_verts.data(), d_best_verts, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_rng.data(), d_rng, B * sizeof(uint64_t), cudaMemcpyDeviceToHost));

        std::vector<int> order(B);
        for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int c){ return h_best_sz[a] > h_best_sz[c]; });
        int rd_best = h_best_sz[order[0]];
        int hits = 0; for (int b = 0; b < B; ++b) if (h_best_sz[b] == rd_best) hits++;

        // Harvest elites
        for (int k = 0; k < std::min(B, 24); ++k) {
            int b = order[k];
            int sz = h_best_sz[b];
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
            if (!dup) {
                elite_pool.push_back(S);
                elite_bits.push_back(bits);
                elite_sz.push_back(sz);
            }
        }
        if (elite_pool.size() > 48) {
            std::vector<size_t> eo(elite_pool.size());
            for (size_t i = 0; i < eo.size(); ++i) eo[i] = i;
            std::sort(eo.begin(), eo.end(), [&](size_t a, size_t c){ return elite_sz[a] > elite_sz[c]; });
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int> ns;
            for (size_t i = 0; i < 48; ++i) {
                np.push_back(elite_pool[eo[i]]); nb.push_back(elite_bits[eo[i]]); ns.push_back(elite_sz[eo[i]]);
            }
            elite_pool.swap(np); elite_bits.swap(nb); elite_sz.swap(ns);
        }

        if (rd_best > global_best_sz) {
            int b0 = order[0];
            std::vector<int> cand(h_best_verts.begin() + (size_t)b0 * MAX_SLIST,
                                  h_best_verts.begin() + (size_t)b0 * MAX_SLIST + rd_best);
            int conf = host_verify_csr(g, cand);
            if (conf != 0) { fprintf(stderr, "CRITICAL: %d conflicts!\n", conf); return 2; }
            global_best_sz = rd_best;
            global_best_S = cand;
            int hc[5] = {0,0,0,0,0};
            int64_t qv = 0, b5v = 0, s15v = 0;
            if (c5_base > 0) {
                for (int u : cand) hc[u / c5_base]++;
                qv = eval_c5_quad_h(hc);
                const int64_t b5[5] = {359, 8, 341, 26, 8};
                const int64_t s15[5] = {46990439LL, 2504616LL, 41253285LL, 8180458LL, 2504616LL};
                b5v = eval_c5_bilin_h(hc, b5);
                s15v = eval_c5_bilin_h(hc, s15);
                global_best_Q = qv;
            }
            if (!out_path.empty()) {
                FILE* f = fopen(out_path.c_str(), "w");
                fprintf(f, "{\n  \"qgraph\": \"%s\",\n  \"N\": %d,\n  \"size\": %d,\n  \"verified_conflicts\": 0,\n",
                        qgraph_path.c_str(), N, global_best_sz);
                if (c5_base > 0) {
                    fprintf(f, "  \"c5_base\": %d,\n  \"h_counts\": [%d,%d,%d,%d,%d],\n  \"quad_lift\": %lld,\n  \"baseR5_lift\": %lld,\n  \"s15_lift\": %lld,\n",
                            c5_base, hc[0], hc[1], hc[2], hc[3], hc[4], (long long)qv, (long long)b5v, (long long)s15v);
                }
                fprintf(f, "  \"vertex_ids\": [");
                for (size_t i = 0; i < cand.size(); ++i) fprintf(f, "%d%s", cand[i], (i + 1 < cand.size()) ? "," : "");
                fprintf(f, "]\n}\n");
                fclose(f);
            }
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (c5_base > 0) {
            int hc[5] = {0,0,0,0,0};
            for (int u : global_best_S) hc[u / c5_base]++;
            printf("[rd %2d/%2d | %6.2fs] best=|S|=%d h=[%d,%d,%d,%d,%d] Q=%lld hits=%d elites=%zu\n",
                   rd + 1, rounds, dt, global_best_sz, hc[0], hc[1], hc[2], hc[3], hc[4],
                   (long long)global_best_Q, hits, elite_pool.size());
        } else {
            printf("[rd %2d/%2d | %6.2fs] best=|S|=%d hits=%d elites=%zu\n",
                   rd + 1, rounds, dt, global_best_sz, hits, elite_pool.size());
        }
        fflush(stdout);
        if (global_best_sz >= target_sz) break;

        // Bit-Sliced XOR+POPCOUNT Distant-Elite Crossover on bottom 50% of blocks
        if (rd + 1 < rounds && elite_pool.size() >= 2) {
            CHECK_CUDA(cudaMemcpy(h_st.data(), d_st, (size_t)B * N * sizeof(uint16_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_tb.data(), d_tb, (size_t)B * N * sizeof(uint8_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_slist.data(), d_slist, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_sz.data(), d_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_edges.data(), d_edges, B * sizeof(int), cudaMemcpyDeviceToHost));

            std::vector<uint8_t> blocked(N, 0);
            int half = B / 2;
            for (int k = half; k < B; ++k) {
                int b = order[k];
                size_t p1 = hrng_next(hrng) % std::min<size_t>(elite_pool.size(), 12);
                size_t p2 = p1; int best_d = -1;
                for (size_t j = 0; j < elite_pool.size(); ++j) {
                    if (j == p1) continue;
                    int d = 0;
                    for (int w = 0; w < W64; ++w) d += __builtin_popcountll(elite_bits[p1][w] ^ elite_bits[j][w]);
                    d += (int)(hrng_next(hrng) & 31);
                    if (d > best_d) { best_d = d; p2 = j; }
                }
                std::vector<int> child, symdiff;
                for (int u : elite_pool[p1]) {
                    if ((elite_bits[p2][u >> 6] >> (u & 63)) & 1ULL) child.push_back(u);
                    else symdiff.push_back(u);
                }
                for (int u : elite_pool[p2]) {
                    if (!((elite_bits[p1][u >> 6] >> (u & 63)) & 1ULL)) symdiff.push_back(u);
                }
                for (size_t i = symdiff.size(); i > 1; --i) {
                    size_t j = hrng_next(hrng) % i;
                    std::swap(symdiff[i - 1], symdiff[j]);
                }
                // Fast O(deg) blocking!
                for (int u : child) {
                    blocked[u] = 1;
                    for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 1;
                }
                for (int u : symdiff) {
                    if (!blocked[u]) {
                        child.push_back(u);
                        blocked[u] = 1;
                        for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 1;
                    }
                }
                // Clear blocked cleanly
                for (int u : child) {
                    blocked[u] = 0;
                    for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 0;
                }
                int kick = 1 + (int)(hrng_next(hrng) & 3);
                for (int dk = 0; dk < kick && child.size() > 4; ++dk) {
                    size_t p = hrng_next(hrng) % child.size();
                    child[p] = child.back(); child.pop_back();
                }
                host_build_csr_state(g, child, &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                                     &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b]);
            }
            upload_all();
        }
    }

    printf("[DONE] %s FINAL best=|S|=%d (0 conflicts verified)\n", qgraph_path.c_str(), global_best_sz);
    cudaFree(d_row_ptr); cudaFree(d_col_idx); cudaFree(d_st); cudaFree(d_tb);
    cudaFree(d_slist); cudaFree(d_sz); cudaFree(d_edges); cudaFree(d_best_sz);
    cudaFree(d_best_verts); cudaFree(d_rng);
    return 0;
}
