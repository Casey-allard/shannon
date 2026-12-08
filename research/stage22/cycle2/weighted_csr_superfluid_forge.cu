/*
 * Stage 22 Cycle 2 — Wedge A Engine 2B (Weighted CSR SMEM Superfluid Min-Conflict Tabu + XOR+POPCOUNT):
 * Handles arbitrary mixed-weight .qgraph quotient graphs up to N <= 8,192 (100% SMEM!),
 * built specifically for Wedge B's Cycle 2 WL x WL Z_3-diagonal (5,193v, w in {1,3}) and
 * Z_3 x Z_3 (1,849v, w in {1,3,9}) d=6 world-record strikes (>= 1,110)!
 *
 * Upgrades over Cycle 1 orbit_superfluid_tabu.cu:
 *   - Reads .qgraph directly (zero .gbin temp files!).
 *   - Zero-aliasing 128-step circular uint8_t tabu hygiene.
 *   - Dynamic SMEM supporting up to N = 8,192 with mixed integer weights (e.g. {1,3} or {1,3,9}).
 *   - Independent host 0-conflict & exact total-weight audit before saving witness JSON.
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
#include <chrono>

#define CHECK_CUDA(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

#define THREADS 256
#define MAX_SLIST 1024

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

__global__ void weighted_csr_superfluid_kernel(
    int n, int w_max, int has_small, int B,
    const int* __restrict__ d_row_ptr,
    const int* __restrict__ d_col_idx,
    const int* __restrict__ d_w,
    uint16_t* __restrict__ g_st,         // [B * n] bit15=inS, bits0..14=deg
    uint8_t*  __restrict__ g_tb,         // [B * n]
    int*      __restrict__ g_slist,      // [B * MAX_SLIST]
    int*      __restrict__ g_sz,         // [B]
    int*      __restrict__ g_W,          // [B]
    int*      __restrict__ g_edges,      // [B]
    int*      __restrict__ g_best_W,     // [B]
    int*      __restrict__ g_best_sz,    // [B]
    int*      __restrict__ g_best_verts, // [B * MAX_SLIST]
    uint64_t* __restrict__ g_rng,        // [B]
    int num_steps, int target_W
) {
    extern __shared__ uint8_t dyn_smem[];
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    size_t off_w  = ((size_t)n * 2 + 15) & ~15;
    size_t off_tb = off_w + (((size_t)n * 2 + 15) & ~15);
    uint16_t* sh_st = reinterpret_cast<uint16_t*>(dyn_smem);
    uint16_t* sh_w  = reinterpret_cast<uint16_t*>(dyn_smem + off_w);
    uint8_t*  sh_tb = dyn_smem + off_tb;

    uint16_t* st_g = g_st + (size_t)b * n;
    uint8_t*  tb_g = g_tb + (size_t)b * n;
    int* slist_g   = g_slist + (size_t)b * MAX_SLIST;
    int* bestv_g   = g_best_verts + (size_t)b * MAX_SLIST;

    for (int u = tid; u < n; u += THREADS) {
        sh_st[u] = st_g[u];
        sh_w[u]  = (uint16_t)d_w[u];
        sh_tb[u] = tb_g[u];
    }

    __shared__ int sh_slist[MAX_SLIST];
    __shared__ int s_conf_idx[MAX_SLIST];
    __shared__ int sh_best_u[THREADS];
    __shared__ int sh_best_sc[THREADS];
    __shared__ int s_sz, s_W, s_edges, s_best_W, s_best_sz, s_action, s_v_idx, s_v, s_nconf;
    __shared__ int s_stag, s_min_edges_at_W;
    __shared__ uint64_t s_rng;

    if (tid == 0) {
        s_sz = g_sz[b];
        s_W = g_W[b];
        s_edges = g_edges[b];
        s_best_W = g_best_W[b];
        s_best_sz = g_best_sz[b];
        s_rng = g_rng[b];
        s_stag = 0;
        s_min_edges_at_W = (s_edges > 0) ? s_edges : 999999;
    }
    __syncthreads();
    for (int i = tid; i < s_sz; i += THREADS) sh_slist[i] = slist_g[i];
    __syncthreads();

    int base_tenure = 5 + (b % 37);
    int noise_pct   = 3 + ((b / 37) % 24);
    int stag_limit  = 8000 + (b % 8) * 10000;
    // Diversify small-orbit preference across blocks: some chase w_max hard, some welcome w=1 top-ups!
    int small_pen = (has_small) ? ((b % 3 == 0) ? 0 : ((b % 3 == 1) ? 1 : 3)) : 0;

    for (int step = 0; step < num_steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0xFF);
        if (step == 0) {
            for (int u = tid; u < n; u += THREADS) sh_tb[u] = 192;
            __syncthreads();
        } else if ((step & 127) == 0) {
            uint8_t park = (uint8_t)((cur_t + 192) & 0xFF);
            for (int u = tid; u < n; u += THREADS) {
                uint8_t d = (uint8_t)(sh_tb[u] - cur_t);
                if (d == 0 || d >= 64) sh_tb[u] = park;
            }
            __syncthreads();
        }

        // Snapshot whenever feasible and strictly improved (100% sync-safe!)
        int do_snap = (s_edges == 0 && s_W > s_best_W);
        int do_stop = (s_edges == 0 && s_W >= target_W);
        __syncthreads();
        if (do_snap) {
            if (tid == 0) { s_best_W = s_W; s_best_sz = s_sz; }
            for (int i = tid; i < s_sz; i += THREADS) bestv_g[i] = sh_slist[i];
            __syncthreads();
        }
        if (do_stop) break;

        if (tid == 0) {
            if (s_edges == 0 && s_sz < MAX_SLIST - 2) {
                s_action = 1; // Force insertion to push W upward!
                s_stag = 0;
                s_min_edges_at_W = 999999;
            } else if (s_edges > 0 && s_W > s_best_W + w_max + 2) {
                s_action = 2; // Trim excess weight
            } else if (s_edges > 0 && s_stag > stag_limit && (s_W > s_best_W)) {
                s_action = 2;
                s_stag = 0;
            } else {
                s_action = 0; // Canonical fixed-weight superfluid swap!
            }
            s_nconf = 0;
            s_v_idx = -1;
        }
        __syncthreads();

        if (s_action == 1) {
            int loc_u = -1, loc_sc = 0x7fffffff;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)step << 11);
            for (int u = tid; u < n; u += THREADS) {
                uint16_t val = sh_st[u];
                if (!(val & 0x8000u)) {
                    int deg = (int)(val & 0x7FFFu);
                    int wu = (int)sh_w[u];
                    int wpen = (wu < w_max) ? ((deg == 0) ? 0 : (small_pen * 3)) : 0;
                    int sc = ((deg + wpen) << 16) + ((w_max - wu) << 8) + (int)(xorshift64(lr) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                }
            }
            sh_best_u[tid] = loc_u; sh_best_sc[tid] = loc_sc;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] < sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s];
                    sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            int u = sh_best_u[0];
            if (u >= 0) {
                if (tid == 0) {
                    s_edges += (int)(sh_st[u] & 0x7FFFu);
                    sh_st[u] |= 0x8000u;
                    sh_slist[s_sz++] = u;
                    s_W += (int)sh_w[u];
                    s_min_edges_at_W = s_edges;
                    s_stag = 0;
                }
                __syncthreads();
                int p0 = d_row_ptr[u], p1 = d_row_ptr[u + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) sh_st[d_col_idx[e]]++;
                __syncthreads();
            }
        } else if (s_action == 2) {
            int loc_i = -1, loc_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 7);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = sh_slist[i];
                int d = (int)(sh_st[v] & 0x7FFFu);
                int sc = (d << 16) + ((w_max - (int)sh_w[v]) << 8) + (int)(xorshift64(lr) & 0xFF);
                if (sc > loc_sc) { loc_sc = sc; loc_i = i; }
            }
            sh_best_u[tid] = loc_i; sh_best_sc[tid] = loc_sc;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] > sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s];
                    sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            int idx = sh_best_u[0];
            if (idx >= 0) {
                if (tid == 0) {
                    int v = sh_slist[idx];
                    s_v = v;
                    s_edges -= (int)(sh_st[v] & 0x7FFFu);
                    sh_st[v] &= 0x7FFFu;
                    sh_slist[idx] = sh_slist[--s_sz];
                    s_W -= (int)sh_w[v];
                }
                __syncthreads();
                int v = s_v;
                int p0 = d_row_ptr[v], p1 = d_row_ptr[v + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) sh_st[d_col_idx[e]]--;
                __syncthreads();
            }
        } else {
            int loc_max_i = -1, loc_max_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = sh_slist[i];
                int d = (int)(sh_st[v] & 0x7FFFu);
                if (d > 0) {
                    int ci = atomicAdd(&s_nconf, 1);
                    if (ci < MAX_SLIST) s_conf_idx[ci] = i;
                    int sc = (d << 8) + (int)(xorshift64(lr) & 0xFF);
                    if (sc > loc_max_sc) { loc_max_sc = sc; loc_max_i = i; }
                }
            }
            sh_best_u[tid] = loc_max_i; sh_best_sc[tid] = loc_max_sc;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] > sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s];
                    sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            int nc = (s_nconf < MAX_SLIST) ? s_nconf : MAX_SLIST;
            if (nc > 0) {
                if (tid == 0) {
                    uint64_t r = xorshift64(s_rng);
                    if ((int)(r % 100ULL) < noise_pct || sh_best_u[0] < 0) {
                        s_v_idx = s_conf_idx[(r >> 16) % (uint64_t)nc];
                    } else {
                        s_v_idx = sh_best_u[0];
                    }
                    int v = sh_slist[s_v_idx];
                    s_v = v;
                    s_edges -= (int)(sh_st[v] & 0x7FFFu);
                    sh_st[v] &= 0x7FFFu;
                    s_W -= (int)sh_w[v];
                    int ten = base_tenure + (int)((r >> 32) % 11ULL);
                    sh_tb[v] = (uint8_t)((cur_t + ten) & 0xFF);
                }
                __syncthreads();
                int v = s_v;
                int wv = (int)sh_w[v];
                int p0 = d_row_ptr[v], p1 = d_row_ptr[v + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) sh_st[d_col_idx[e]]--;
                __syncthreads();

                int e_after = s_edges;
                int cur_min_e = s_min_edges_at_W;
                int loc_u = -1, loc_sc = 0x7fffffff;
                uint64_t lr2 = s_rng ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)step << 13);
                for (int u = tid; u < n; u += THREADS) {
                    if (u == v) continue;
                    uint16_t val = sh_st[u];
                    if (val & 0x8000u) continue;
                    int wu = (int)sh_w[u];
                    int deg = (int)(val & 0x7FFFu);
                    // Preserve weight floor: allow downgrade only if it reaches strictly better feasible W!
                    if (wu < wv) {
                        if (!(e_after == 0 && deg == 0 && (s_W + wu) > s_best_W)) continue;
                    }
                    uint8_t diff = (uint8_t)(sh_tb[u] - cur_t);
                    bool is_tabu = (diff > 0 && diff < 64);
                    bool aspire = (e_after + deg == 0) || (e_after + deg < cur_min_e);
                    if (is_tabu && !aspire) continue;
                    int sc = (deg << 16) + ((w_max - wu) << 8) + (int)(xorshift64(lr2) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                }
                sh_best_u[tid] = loc_u; sh_best_sc[tid] = loc_sc;
                __syncthreads();
                for (int s = 128; s > 0; s >>= 1) {
                    if (tid < s && sh_best_sc[tid + s] < sh_best_sc[tid]) {
                        sh_best_sc[tid] = sh_best_sc[tid + s];
                        sh_best_u[tid] = sh_best_u[tid + s];
                    }
                    __syncthreads();
                }
                int u = sh_best_u[0];
                if (u < 0) u = v;
                if (tid == 0) {
                    int du = (int)(sh_st[u] & 0x7FFFu);
                    sh_st[u] |= 0x8000u;
                    sh_slist[s_v_idx] = u;
                    s_W += (int)sh_w[u];
                    s_edges += du;
                    s_v = u;
                    if (s_edges < s_min_edges_at_W) { s_min_edges_at_W = s_edges; s_stag = 0; }
                    else s_stag++;
                }
                __syncthreads();
                int q0 = d_row_ptr[s_v], q1 = d_row_ptr[s_v + 1];
                for (int e = q0 + tid; e < q1; e += THREADS) sh_st[d_col_idx[e]]++;
                __syncthreads();
            }
        }
    }

    for (int u = tid; u < n; u += THREADS) {
        st_g[u] = sh_st[u];
        tb_g[u] = sh_tb[u];
    }
    for (int i = tid; i < s_sz; i += THREADS) slist_g[i] = sh_slist[i];
    if (tid == 0) {
        g_sz[b] = s_sz;
        g_W[b] = s_W;
        g_edges[b] = s_edges;
        g_best_W[b] = s_best_W;
        g_best_sz[b] = s_best_sz;
        g_rng[b] = s_rng;
    }
}

static uint64_t hrng_next(uint64_t &s) {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s;
}

struct WCSRGraph {
    int N = 0, M = 0, w_max = 1, has_small = 0;
    std::vector<int> w;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
};

static WCSRGraph load_wqgraph(const std::string& path) {
    FILE* f = fopen(path.c_str(), "r");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path.c_str()); exit(1); }
    int N, M, is_w, max_w;
    if (fscanf(f, "%d %d %d %d", &N, &M, &is_w, &max_w) != 4) exit(1);
    WCSRGraph g;
    g.N = N; g.w.resize(N); g.w_max = 0;
    for (int i = 0; i < N; ++i) {
        if (fscanf(f, "%d", &g.w[i]) != 1) exit(1);
        if (g.w[i] > g.w_max) g.w_max = g.w[i];
    }
    for (int i = 0; i < N; ++i) if (g.w[i] < g.w_max) { g.has_small = 1; break; }
    std::vector<std::vector<int>> adj(N);
    for (int i = 0; i < M; ++i) {
        int u, v;
        if (fscanf(f, "%d %d", &u, &v) != 2) exit(1);
        if (u != v) { adj[u].push_back(v); adj[v].push_back(u); }
    }
    fclose(f);
    g.row_ptr.assign(N + 1, 0);
    for (int u = 0; u < N; ++u) {
        auto& a = adj[u];
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
        g.row_ptr[u + 1] = g.row_ptr[u] + (int)a.size();
    }
    g.M = g.row_ptr[N] / 2;
    g.col_idx.resize(g.row_ptr[N]);
    for (int u = 0; u < N; ++u) std::copy(adj[u].begin(), adj[u].end(), g.col_idx.begin() + g.row_ptr[u]);
    return g;
}

static int host_verify_wcsr(const WCSRGraph& g, const std::vector<int>& S, int& out_W) {
    std::vector<uint8_t> inS(g.N, 0);
    out_W = 0;
    for (int u : S) {
        if (u < 0 || u >= g.N || inS[u]) return 999999;
        inS[u] = 1; out_W += g.w[u];
    }
    int conf = 0;
    for (int u : S) {
        for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) if (inS[g.col_idx[e]]) conf++;
    }
    return conf / 2;
}

static void host_build_wstate(
    const WCSRGraph& g, const std::vector<int>& S,
    uint16_t* st, uint8_t* tb, int* slist, int& sz, int& W, int& edges
) {
    memset(st, 0, sizeof(uint16_t) * g.N);
    memset(tb, 192, sizeof(uint8_t) * g.N);
    sz = (int)S.size(); W = 0;
    for (int i = 0; i < sz; ++i) {
        int u = S[i];
        slist[i] = u; W += g.w[u];
        st[u] |= 0x8000u;
        for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) st[g.col_idx[e]]++;
    }
    int e2 = 0;
    for (int i = 0; i < sz; ++i) e2 += (int)(st[slist[i]] & 0x7FFFu);
    edges = e2 / 2;
}

int main(int argc, char** argv) {
    std::string qpath = "", out_path = "";
    int B = 512, rounds = 32, steps = 50000, target_W = 999999;
    uint64_t seed_val = 22301ULL;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--qgraph" && i + 1 < argc) qpath = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_W = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
    }
    if (qpath.empty()) { fprintf(stderr, "Need --qgraph\n"); return 1; }
    WCSRGraph g = load_wqgraph(qpath);
    int N = g.N;
    size_t smem_bytes = 2 * (((size_t)N * 2 + 15) & ~15) + N;
    printf("[weighted_csr_superfluid_forge] qgraph=%s N=%d M=%d avg_deg=%.2f w_max=%d has_small=%d B=%d rounds=%d steps=%d smem=%zuB\n",
           qpath.c_str(), N, g.M, 2.0 * g.M / N, g.w_max, g.has_small, B, rounds, steps, smem_bytes);
    fflush(stdout);

    std::vector<uint16_t> h_st((size_t)B * N, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N, 192);
    std::vector<int>      h_slist((size_t)B * MAX_SLIST, 0);
    std::vector<int>      h_sz(B, 0), h_W(B, 0), h_edges(B, 0), h_best_W(B, 0), h_best_sz(B, 0);
    std::vector<int>      h_best_verts((size_t)B * MAX_SLIST, 0);
    std::vector<uint64_t> h_rng(B, 0);

    uint64_t hrng = seed_val * 6364136223846793005ULL + 1442695040888963407ULL;
    for (int b = 0; b < B; ++b) {
        h_rng[b] = hrng_next(hrng) ^ ((uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL);
        std::vector<uint8_t> blocked(N, 0);
        std::vector<int> S;
        // Greedy preferring w_max first
        for (int pass = 0; pass < 2; ++pass) {
            for (int t = 0; t < N * 2 && (int)S.size() < MAX_SLIST - 2; ++t) {
                int u = (int)(hrng_next(hrng) % (uint64_t)N);
                if (blocked[u]) continue;
                if (pass == 0 && g.w[u] < g.w_max) continue;
                S.push_back(u);
                blocked[u] = 1;
                for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 1;
            }
        }
        host_build_wstate(g, S, &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                          &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_W[b], h_edges[b]);
        h_best_W[b] = h_W[b]; h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    int *d_row_ptr, *d_col_idx, *d_w, *d_slist, *d_sz, *d_W, *d_edges, *d_best_W, *d_best_sz, *d_best_verts;
    uint16_t *d_st; uint8_t *d_tb; uint64_t *d_rng;
    CHECK_CUDA(cudaMalloc(&d_row_ptr, (N + 1) * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_col_idx, g.col_idx.size() * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_w, N * sizeof(int)));
    CHECK_CUDA(cudaMemcpy(d_row_ptr, g.row_ptr.data(), (N + 1) * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_col_idx, g.col_idx.data(), g.col_idx.size() * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_w, g.w.data(), N * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * N * sizeof(uint16_t)));
    CHECK_CUDA(cudaMalloc(&d_tb, (size_t)B * N * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_W, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_edges, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_W, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_verts, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));

    if (smem_bytes > 24576) {
        CHECK_CUDA(cudaFuncSetAttribute(weighted_csr_superfluid_kernel,
            cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes));
    }

    auto upload_all = [&]() {
        CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N * sizeof(uint16_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N * sizeof(uint8_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_slist, h_slist.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_sz, h_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_W, h_W.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_edges, h_edges.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_W, h_best_W.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_sz, h_best_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_verts, h_best_verts.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), B * sizeof(uint64_t), cudaMemcpyHostToDevice));
    };
    upload_all();

    int W64 = (N + 63) / 64;
    std::vector<std::vector<int>> elite_pool;
    std::vector<std::vector<uint64_t>> elite_bits;
    std::vector<int> elite_W;
    int global_best_W = -1;
    std::vector<int> global_best_S;
    auto t0 = std::chrono::steady_clock::now();

    for (int rd = 0; rd < rounds; ++rd) {
        weighted_csr_superfluid_kernel<<<B, THREADS, smem_bytes>>>(
            N, g.w_max, g.has_small, B, d_row_ptr, d_col_idx, d_w,
            d_st, d_tb, d_slist, d_sz, d_W, d_edges, d_best_W, d_best_sz, d_best_verts, d_rng,
            steps, target_W);
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_W.data(), d_best_W, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_verts.data(), d_best_verts, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_rng.data(), d_rng, B * sizeof(uint64_t), cudaMemcpyDeviceToHost));

        std::vector<int> order(B);
        for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int c){ return h_best_W[a] > h_best_W[c]; });
        int rd_best = h_best_W[order[0]];
        int hits = 0; for (int b = 0; b < B; ++b) if (h_best_W[b] == rd_best) hits++;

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
            if (!dup) { elite_pool.push_back(S); elite_bits.push_back(bits); elite_W.push_back(h_best_W[b]); }
        }
        if (elite_pool.size() > 48) {
            std::vector<size_t> eo(elite_pool.size());
            for (size_t i = 0; i < eo.size(); ++i) eo[i] = i;
            std::sort(eo.begin(), eo.end(), [&](size_t a, size_t c){ return elite_W[a] > elite_W[c]; });
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int> nw;
            for (size_t i = 0; i < 48; ++i) { np.push_back(elite_pool[eo[i]]); nb.push_back(elite_bits[eo[i]]); nw.push_back(elite_W[eo[i]]); }
            elite_pool.swap(np); elite_bits.swap(nb); elite_W.swap(nw);
        }

        if (rd_best > global_best_W) {
            int b0 = order[0]; int sz = h_best_sz[b0];
            std::vector<int> cand(h_best_verts.begin() + (size_t)b0 * MAX_SLIST,
                                  h_best_verts.begin() + (size_t)b0 * MAX_SLIST + sz);
            int ver_W = 0;
            int conf = host_verify_wcsr(g, cand, ver_W);
            if (conf != 0 || ver_W != rd_best) {
                fprintf(stderr, "CRITICAL: conf=%d ver_W=%d vs %d!\n", conf, ver_W, rd_best); return 2;
            }
            global_best_W = rd_best; global_best_S = cand;
            if (!out_path.empty()) {
                FILE* f = fopen(out_path.c_str(), "w");
                fprintf(f, "{\n  \"qgraph\": \"%s\",\n  \"N\": %d,\n  \"total_weight\": %d,\n  \"n_orbits\": %zu,\n  \"verified_conflicts\": 0,\n  \"orbit_ids\": [",
                        qpath.c_str(), N, global_best_W, cand.size());
                for (size_t i = 0; i < cand.size(); ++i) fprintf(f, "%d%s", cand[i], (i + 1 < cand.size()) ? "," : "");
                fprintf(f, "]\n}\n");
                fclose(f);
            }
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("[rd %2d/%2d | %6.2fs] best_W=%d (orbs=%zu) hits=%d elites=%zu\n",
               rd + 1, rounds, dt, global_best_W, global_best_S.size(), hits, elite_pool.size());
        fflush(stdout);
        if (global_best_W >= target_W) { printf("TARGET REACHED (%d >= %d)!\n", global_best_W, target_W); break; }

        if (rd + 1 < rounds && elite_pool.size() >= 2) {
            CHECK_CUDA(cudaMemcpy(h_st.data(), d_st, (size_t)B * N * sizeof(uint16_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_tb.data(), d_tb, (size_t)B * N * sizeof(uint8_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_slist.data(), d_slist, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_sz.data(), d_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_W.data(), d_W, B * sizeof(int), cudaMemcpyDeviceToHost));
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
                // Prefer max-weight first during crossover union
                std::stable_partition(symdiff.begin(), symdiff.end(), [&](int u){ return g.w[u] == g.w_max; });
                for (int u : child) {
                    blocked[u] = 1;
                    for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 1;
                }
                for (int u : symdiff) {
                    if (!blocked[u]) {
                        child.push_back(u); blocked[u] = 1;
                        for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 1;
                    }
                }
                for (int u : child) {
                    blocked[u] = 0;
                    for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 0;
                }
                int kick = 1 + (int)(hrng_next(hrng) & 3);
                for (int dk = 0; dk < kick && child.size() > 4; ++dk) {
                    size_t p = hrng_next(hrng) % child.size();
                    child[p] = child.back(); child.pop_back();
                }
                host_build_wstate(g, child, &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                                  &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_W[b], h_edges[b]);
            }
            upload_all();
        }
    }

    printf("[DONE] %s FINAL best_W=%d (0 conflicts verified)\n", qpath.c_str(), global_best_W);
    cudaFree(d_row_ptr); cudaFree(d_col_idx); cudaFree(d_w); cudaFree(d_st); cudaFree(d_tb);
    cudaFree(d_slist); cudaFree(d_sz); cudaFree(d_W); cudaFree(d_edges);
    cudaFree(d_best_W); cudaFree(d_best_sz); cudaFree(d_best_verts); cudaFree(d_rng);
    return 0;
}
