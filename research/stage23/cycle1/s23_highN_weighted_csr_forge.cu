/*
 * Stage 23 Cycle 1 — Wedge A Engine S23-3:
 * Unified High-N (N <= 160,000, MAX_SLIST = 4,608) Weighted & Unweighted CSR Superfluid Tabu
 * + 2-Hop Spatial Cavity Melt Breakout + Bit-Sliced uint64_t XOR+POPCOUNT Basin Crossover!
 *
 * Covers ALL Stage 23 Cycle 1 Wedge B feeds in ONE blazing zero-spill CUDA engine:
 *   - Border-relaxed d=6 sheared squares (ALL 100% SMEM for N <= 25,000!):
 *       W_L x W_556 (18,750v), W_556 x W_556 (22,500v), W_L x W_566 (22,500v), W_L x W_666 (27,000v L2)
 *   - d=7 quotients (ALL 100% SMEM for weighted N <= 16,384!):
 *       W_circ(5^7)/Z_7 (~11,165v), W_circ(5^7)/(Z_7 x Z_2) (~5,580v), C_7^7/(D_7 x Z_2)
 *   - d=7 sheared boxes (L2-resident hybrid scan): W_L x W_5555 (78,125v), W_L x W_5566 (112,500v)
 *   - d=5 Z_5-circulant 5^5/6^5 boxes & W_55555^2 diagonal quotients!
 *
 * Strictly zero-aliasing 128-step circular uint8_t tabu, lock-free sync-safe, independent host 0-conflict audit!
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
#define MAX_SLIST 4608
#define MAX_CONF_SMEM 2048
#define SMEM_MAX_UNW 25000
#define SMEM_MAX_W   16384

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

template <bool USE_SMEM, bool IS_WEIGHTED>
__global__ void s23_csr_cavity_superfluid_kernel(
    int n, int w_max, int has_small, int B, int scan_div,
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

    uint16_t* st_g = g_st + (size_t)b * n;
    uint8_t*  tb_g = g_tb + (size_t)b * n;
    int* slist_g   = g_slist + (size_t)b * MAX_SLIST;
    int* bestv_g   = g_best_verts + (size_t)b * MAX_SLIST;

    size_t sz_st = ((size_t)n * 2 + 15) & ~15;
    size_t sz_w  = IS_WEIGHTED ? (((size_t)n * 2 + 15) & ~15) : 0;
    uint16_t* st = USE_SMEM ? reinterpret_cast<uint16_t*>(dyn_smem) : st_g;
    uint16_t* sh_w = (USE_SMEM && IS_WEIGHTED) ? reinterpret_cast<uint16_t*>(dyn_smem + sz_st) : nullptr;
    uint8_t*  tb = USE_SMEM ? (dyn_smem + sz_st + sz_w) : tb_g;

    if constexpr (USE_SMEM) {
        for (int u = tid; u < n; u += THREADS) {
            st[u] = st_g[u];
            tb[u] = tb_g[u];
            if constexpr (IS_WEIGHTED) sh_w[u] = (uint16_t)d_w[u];
        }
    }

    __shared__ int sh_conf_idx[MAX_CONF_SMEM];
    __shared__ int sh_best_u[THREADS];
    __shared__ int sh_best_sc[THREADS];
    __shared__ int sh_melt[16];
    __shared__ int s_sz, s_W, s_edges, s_best_W, s_best_sz, s_action, s_v_idx, s_v, s_nconf;
    __shared__ int s_stag, s_min_e, s_nmelt;
    __shared__ uint64_t s_rng;

    if (tid == 0) {
        s_sz = g_sz[b];
        s_W = g_W[b];
        s_edges = g_edges[b];
        s_best_W = g_best_W[b];
        s_best_sz = g_best_sz[b];
        s_rng = g_rng[b];
        s_stag = 0;
        s_min_e = (s_edges > 0) ? s_edges : 999999;
    }
    __syncthreads();

    auto get_w = [&](int u) -> int {
        if constexpr (!IS_WEIGHTED) return 1;
        else if constexpr (USE_SMEM) return (int)sh_w[u];
        else return d_w[u];
    };

    int base_tenure = 5 + (b % 37);
    int noise_pct   = 3 + ((b / 37) % 24);
    int stag_limit  = (n > 30000) ? (2500 + (b % 8) * 2500) : (5000 + (b % 8) * 7000);
    int small_pen   = (IS_WEIGHTED && has_small) ? ((b % 3 == 0) ? 0 : ((b % 3 == 1) ? 1 : 3)) : 0;
    int do_cavity   = ((b & 3) == 3) ? 1 : 0; // 25% of blocks do localized 2-hop cavity melt on stagnation!

    for (int step = 0; step < num_steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0xFF);
        if (step == 0) {
            for (int u = tid; u < n; u += THREADS) tb[u] = 192;
            __syncthreads();
        } else if ((step & 127) == 0) {
            uint8_t park = (uint8_t)((cur_t + 192) & 0xFF);
            for (int u = tid; u < n; u += THREADS) {
                uint8_t d = (uint8_t)(tb[u] - cur_t);
                if (d == 0 || d >= 64) tb[u] = park;
            }
            __syncthreads();
        }

        // Snapshot whenever feasible & strictly improved (100% sync-safe!)
        int do_snap = (s_edges == 0 && s_W > s_best_W);
        int do_stop = (s_edges == 0 && s_W >= target_W);
        __syncthreads();
        if (do_snap) {
            if (tid == 0) { s_best_W = s_W; s_best_sz = s_sz; }
            for (int i = tid; i < s_sz; i += THREADS) bestv_g[i] = slist_g[i];
            __syncthreads();
        }
        if (do_stop) break;

        if (tid == 0) {
            if (s_edges == 0 && s_sz < MAX_SLIST - 2) {
                s_action = 1; // ADD!
                s_stag = 0;
                s_min_e = 999999;
            } else if (IS_WEIGHTED && s_edges > 0 && s_W > s_best_W + w_max + 2) {
                s_action = 2; // Trim excess weight
            } else if (s_edges > 0 && s_stag >= stag_limit && s_sz > 16) {
                s_action = 2; // Stagnation breakout (1-drop or 2-hop cavity melt!)
                s_stag = 0;
                s_min_e = 999999;
            } else {
                s_action = 0; // Canonical Superfluid Swap!
            }
            s_nconf = 0;
        }
        __syncthreads();

        if (s_action == 1) {
            // ADD: exact full scan across all n vertices
            int loc_u = -1, loc_sc = 0x7fffffff;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)step << 11);
            for (int u = tid; u < n; u += THREADS) {
                uint16_t val = st[u];
                if (!(val & 0x8000u)) {
                    int deg = (int)(val & 0x7FFFu);
                    int wu = get_w(u);
                    int wpen = (IS_WEIGHTED && wu < w_max) ? ((deg == 0) ? 0 : (small_pen * 3)) : 0;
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
                    s_edges += (int)(st[u] & 0x7FFFu);
                    st[u] |= 0x8000u;
                    slist_g[s_sz++] = u;
                    s_W += get_w(u);
                    s_min_e = s_edges;
                    xorshift64(s_rng);
                }
                __syncthreads();
                int p0 = d_row_ptr[u], p1 = d_row_ptr[u + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) st[d_col_idx[e]]++;
                __syncthreads();
            }
            continue;
        }

        if (s_action == 2) {
            // Stagnation breakout: 1-drop (75% blocks) or 2-hop localized spatial cavity melt (25% blocks)!
            int loc_i = -1, loc_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 7);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = slist_g[i];
                int d = (int)(st[v] & 0x7FFFu);
                int sc = (d << 16) + ((w_max - get_w(v)) << 8) + (int)(xorshift64(lr) & 0xFF);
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
            int idx0 = sh_best_u[0];
            if (idx0 >= 0) {
                if (tid == 0) {
                    int anchor = slist_g[idx0];
                    sh_melt[0] = anchor;
                    int nm = 1;
                    if (do_cavity && !IS_WEIGHTED) {
                        // Collect up to 5 additional members within 2 hops of anchor!
                        int max_m = 4 + (int)(xorshift64(s_rng) % 5); // 4..8 drops
                        int p0 = d_row_ptr[anchor], p1 = d_row_ptr[anchor + 1];
                        int deg_a = p1 - p0;
                        // Sample up to 24 neighbors of anchor and grab their neighbors in S!
                        for (int t = 0; t < 24 && nm < max_m && deg_a > 0; ++t) {
                            int mid = d_col_idx[p0 + (int)(xorshift64(s_rng) % (uint64_t)deg_a)];
                            if (st[mid] & 0x8000u) {
                                bool dup = false;
                                for (int k = 0; k < nm; ++k) if (sh_melt[k] == mid) { dup = true; break; }
                                if (!dup) sh_melt[nm++] = mid;
                            } else {
                                int q0 = d_row_ptr[mid], q1 = d_row_ptr[mid + 1];
                                for (int e = q0; e < q1 && nm < max_m; ++e) {
                                    int w2 = d_col_idx[e];
                                    if (st[w2] & 0x8000u) {
                                        bool dup = false;
                                        for (int k = 0; k < nm; ++k) if (sh_melt[k] == w2) { dup = true; break; }
                                        if (!dup) sh_melt[nm++] = w2;
                                    }
                                }
                            }
                        }
                    }
                    s_nmelt = nm;
                }
                __syncthreads();
                int nm = s_nmelt;
                for (int m = 0; m < nm; ++m) {
                    int v_rm = sh_melt[m];
                    if (tid == 0) {
                        for (int i = 0; i < s_sz; ++i) {
                            if (slist_g[i] == v_rm) {
                                s_edges -= (int)(st[v_rm] & 0x7FFFu);
                                st[v_rm] &= 0x7FFFu;
                                slist_g[i] = slist_g[--s_sz];
                                s_W -= get_w(v_rm);
                                break;
                            }
                        }
                    }
                    __syncthreads();
                    int p0 = d_row_ptr[v_rm], p1 = d_row_ptr[v_rm + 1];
                    for (int e = p0 + tid; e < p1; e += THREADS) st[d_col_idx[e]]--;
                    __syncthreads();
                }
            }
            continue;
        }

        // Action 0: Canonical Superfluid Swap (u_out -> v_in)
        int loc_max_i = -1, loc_max_sc = -1;
        uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
        for (int i = tid; i < s_sz; i += THREADS) {
            int v = slist_g[i];
            int d = (int)(st[v] & 0x7FFFu);
            if (d > 0) {
                int ci = atomicAdd(&s_nconf, 1);
                if (ci < MAX_CONF_SMEM) sh_conf_idx[ci] = i;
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
        int nc = (s_nconf < MAX_CONF_SMEM) ? s_nconf : MAX_CONF_SMEM;
        if (nc <= 0) continue;

        if (tid == 0) {
            uint64_t r = xorshift64(s_rng);
            if ((int)(r % 100ULL) < noise_pct || sh_best_u[0] < 0) {
                s_v_idx = sh_conf_idx[(r >> 16) % (uint64_t)nc];
            } else {
                s_v_idx = sh_best_u[0];
            }
            int v = slist_g[s_v_idx];
            s_v = v;
            s_edges -= (int)(st[v] & 0x7FFFu);
            st[v] &= 0x7FFFu;
            s_W -= get_w(v);
            int ten = base_tenure + (int)((r >> 32) % 11ULL);
            tb[v] = (uint8_t)((cur_t + ten) & 0xFF);
        }
        __syncthreads();

        int v = s_v;
        int wv = get_w(v);
        int p0 = d_row_ptr[v], p1 = d_row_ptr[v + 1];
        for (int e = p0 + tid; e < p1; e += THREADS) st[d_col_idx[e]]--;
        __syncthreads();

        int e_after = s_edges;
        int cur_min_e = s_min_e;
        int loc_u = -1, loc_sc = 0x7fffffff;
        uint64_t lr2 = s_rng ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)step << 13);

        // Phase A (for large graphs with scan_div > 1): ALWAYS scan N(v) first!
        if (scan_div > 1) {
            for (int e = p0 + tid; e < p1; e += THREADS) {
                int u = d_col_idx[e];
                uint16_t val = st[u];
                if (val & 0x8000u) continue;
                int wu = get_w(u);
                int deg = (int)(val & 0x7FFFu);
                if (IS_WEIGHTED && wu < wv && !(e_after == 0 && deg == 0 && (s_W + wu) > s_best_W)) continue;
                uint8_t diff = (uint8_t)(tb[u] - cur_t);
                bool is_tabu = (diff > 0 && diff < 64);
                bool aspire = (e_after + deg == 0) || (e_after + deg < cur_min_e);
                if (is_tabu && !aspire) continue;
                int sc = (deg << 16) + ((w_max - wu) << 8) + (int)(xorshift64(lr2) & 0xFF);
                if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
            }
        }

        // Phase B: Exact full scan when USE_SMEM || scan_div<=1 || e_after<=3 || (step&3)==0; else rotating slice!
        int eff_div = (USE_SMEM || scan_div <= 1 || e_after <= 3 || ((step & 3) == 0)) ? 1 : scan_div;
        int phase = step % eff_div;
        int u_start = (int)((int64_t)n * phase / eff_div);
        int u_end   = (int)((int64_t)n * (phase + 1) / eff_div);
        for (int u = u_start + tid; u < u_end; u += THREADS) {
            if (u == v) continue;
            uint16_t val = st[u];
            if (val & 0x8000u) continue;
            int deg = (int)(val & 0x7FFFu);
            if (!IS_WEIGHTED && deg > 1 && loc_sc < (2 << 16)) continue;
            int wu = get_w(u);
            if (IS_WEIGHTED && wu < wv && !(e_after == 0 && deg == 0 && (s_W + wu) > s_best_W)) continue;
            uint8_t diff = (uint8_t)(tb[u] - cur_t);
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
            int du = (int)(st[u] & 0x7FFFu);
            st[u] |= 0x8000u;
            slist_g[s_v_idx] = u;
            s_W += get_w(u);
            s_edges += du;
            s_v = u;
            if (s_edges < s_min_e) { s_min_e = s_edges; s_stag = 0; }
            else s_stag++;
        }
        __syncthreads();
        int q0 = d_row_ptr[s_v], q1 = d_row_ptr[s_v + 1];
        for (int e = q0 + tid; e < q1; e += THREADS) st[d_col_idx[e]]++;
        __syncthreads();
    }

    if constexpr (USE_SMEM) {
        for (int u = tid; u < n; u += THREADS) { st_g[u] = st[u]; tb_g[u] = tb[u]; }
    }
    if (tid == 0) {
        g_sz[b] = s_sz;
        g_W[b] = s_W;
        g_edges[b] = s_edges;
        g_best_W[b] = s_best_W;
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

struct CSRGraph {
    int N = 0, M = 0, w_max = 1, has_small = 0;
    std::vector<int> w, row_ptr, col_idx;
};

static CSRGraph load_qgraph(const std::string& path) {
    FILE* f = fopen(path.c_str(), "r");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path.c_str()); exit(1); }
    int N, M, is_w, max_w;
    if (fscanf(f, "%d %d %d %d", &N, &M, &is_w, &max_w) != 4) exit(1);
    CSRGraph g;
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

static int host_verify(const CSRGraph& g, const std::vector<int>& S, int& out_W) {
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

static void host_build(
    const CSRGraph& g, const std::vector<int>& S,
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
    std::string qpath = "", seed_path = "", out_path = "";
    int B = 256, rounds = 40, steps = 50000, target_W = 999999, scan_div = 1, cold_pct = 25;
    uint64_t seed_val = 23201ULL;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--qgraph" && i + 1 < argc) qpath = argv[++i];
        else if (a == "--seed-ids" && i + 1 < argc) seed_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_W = atoi(argv[++i]);
        else if (a == "--scan-div" && i + 1 < argc) scan_div = atoi(argv[++i]);
        else if (a == "--cold-pct" && i + 1 < argc) cold_pct = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
    }
    if (qpath.empty()) { fprintf(stderr, "Need --qgraph\n"); return 1; }
    CSRGraph g = load_qgraph(qpath);
    int N = g.N;
    bool is_weighted = (g.w_max > 1);
    bool use_smem = is_weighted ? (N <= SMEM_MAX_W) : (N <= SMEM_MAX_UNW);
    size_t smem_bytes = 0;
    if (use_smem) {
        smem_bytes = (((size_t)N * 2 + 15) & ~15) + (is_weighted ? (((size_t)N * 2 + 15) & ~15) : 0) + N;
    }
    if (!use_smem && N > 50000 && scan_div == 1) scan_div = 3;

    printf("[s23_highN_weighted_csr_forge] qgraph=%s N=%d M=%d avg_deg=%.2f w_max=%d has_small=%d B=%d rounds=%d steps=%d smem=%s(%zuB) scan_div=%d\n",
           qpath.c_str(), N, g.M, 2.0 * g.M / N, g.w_max, g.has_small, B, rounds, steps,
           use_smem ? "YES" : "NO(L2)", smem_bytes, scan_div);
    fflush(stdout);

    std::vector<int> init_seed;
    if (!seed_path.empty()) {
        std::ifstream fin(seed_path);
        int x; while (fin >> x) init_seed.push_back(x);
        int sw = 0; int sc = host_verify(g, init_seed, sw);
        printf("  Loaded seed %s: orbs=%zu W=%d conflicts=%d\n", seed_path.c_str(), init_seed.size(), sw, sc);
        if (sc != 0) return 1;
    }

    std::vector<uint16_t> h_st((size_t)B * N, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N, 192);
    std::vector<int>      h_slist((size_t)B * MAX_SLIST, 0);
    std::vector<int>      h_sz(B, 0), h_W(B, 0), h_edges(B, 0), h_best_W(B, 0), h_best_sz(B, 0);
    std::vector<int>      h_best_verts((size_t)B * MAX_SLIST, 0);
    std::vector<uint64_t> h_rng(B, 0);

    uint64_t hrng = seed_val * 6364136223846793005ULL + 1442695040888963407ULL;
    int n_seeded = init_seed.empty() ? 0 : (B * (100 - cold_pct)) / 100;
    for (int b = 0; b < B; ++b) {
        h_rng[b] = hrng_next(hrng) ^ ((uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL);
        std::vector<int> S;
        if (b < n_seeded) {
            S = init_seed;
            if (b > 0) {
                int max_dk = (b % 4 == 0) ? 4 : ((b % 4 == 1) ? 16 : ((b % 4 == 2) ? 48 : 100));
                int dk = (int)(hrng_next(hrng) % (uint64_t)std::max(1, max_dk));
                for (int k = 0; k < dk && S.size() > 8; ++k) {
                    size_t p = hrng_next(hrng) % S.size(); S[p] = S.back(); S.pop_back();
                }
            }
        } else {
            std::vector<uint8_t> blocked(N, 0);
            int passes = is_weighted ? 2 : 1;
            int trials = std::min(N * 2, 40000);
            for (int pass = 0; pass < passes; ++pass) {
                for (int t = 0; t < trials && (int)S.size() < MAX_SLIST - 2; ++t) {
                    int u = (int)(hrng_next(hrng) % (uint64_t)N);
                    if (blocked[u]) continue;
                    if (is_weighted && pass == 0 && g.w[u] < g.w_max) continue;
                    S.push_back(u); blocked[u] = 1;
                    for (int e = g.row_ptr[u]; e < g.row_ptr[u + 1]; ++e) blocked[g.col_idx[e]] = 1;
                }
            }
        }
        host_build(g, S, &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                   &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_W[b], h_edges[b]);
        h_best_W[b] = h_W[b]; h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    int *d_row_ptr, *d_col_idx, *d_w, *d_slist, *d_sz, *d_W, *d_edges, *d_best_W, *d_best_sz, *d_best_verts;
    uint16_t *d_st; uint8_t *d_tb; uint64_t *d_rng;
    size_t vram = (size_t)B * N * 3 + (size_t)B * MAX_SLIST * 8 + g.col_idx.size() * 4 + N * 8;
    printf("  Allocating %.2f MiB VRAM...\n", vram / (1024.0 * 1024.0));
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

    if (use_smem && smem_bytes > 24576) {
        if (is_weighted) CHECK_CUDA(cudaFuncSetAttribute(s23_csr_cavity_superfluid_kernel<true, true>, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes));
        else CHECK_CUDA(cudaFuncSetAttribute(s23_csr_cavity_superfluid_kernel<true, false>, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes));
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
        if (use_smem && is_weighted)
            s23_csr_cavity_superfluid_kernel<true, true><<<B, THREADS, smem_bytes>>>(N, g.w_max, g.has_small, B, scan_div, d_row_ptr, d_col_idx, d_w, d_st, d_tb, d_slist, d_sz, d_W, d_edges, d_best_W, d_best_sz, d_best_verts, d_rng, steps, target_W);
        else if (use_smem && !is_weighted)
            s23_csr_cavity_superfluid_kernel<true, false><<<B, THREADS, smem_bytes>>>(N, g.w_max, g.has_small, B, scan_div, d_row_ptr, d_col_idx, d_w, d_st, d_tb, d_slist, d_sz, d_W, d_edges, d_best_W, d_best_sz, d_best_verts, d_rng, steps, target_W);
        else if (!use_smem && is_weighted)
            s23_csr_cavity_superfluid_kernel<false, true><<<B, THREADS>>>(N, g.w_max, g.has_small, B, scan_div, d_row_ptr, d_col_idx, d_w, d_st, d_tb, d_slist, d_sz, d_W, d_edges, d_best_W, d_best_sz, d_best_verts, d_rng, steps, target_W);
        else
            s23_csr_cavity_superfluid_kernel<false, false><<<B, THREADS>>>(N, g.w_max, g.has_small, B, scan_div, d_row_ptr, d_col_idx, d_w, d_st, d_tb, d_slist, d_sz, d_W, d_edges, d_best_W, d_best_sz, d_best_verts, d_rng, steps, target_W);
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_W.data(), d_best_W, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_verts.data(), d_best_verts, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_rng.data(), d_rng, B * sizeof(uint64_t), cudaMemcpyDeviceToHost));

        std::vector<int> order(B); for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int c){ return h_best_W[a] > h_best_W[c]; });
        int rd_best = h_best_W[order[0]];
        int hits = 0; for (int b = 0; b < B; ++b) if (h_best_W[b] == rd_best) hits++;

        for (int k = 0; k < std::min(B, 20); ++k) {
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
            std::vector<size_t> eo(elite_pool.size()); for (size_t i = 0; i < eo.size(); ++i) eo[i] = i;
            std::sort(eo.begin(), eo.end(), [&](size_t a, size_t c){ return elite_W[a] > elite_W[c]; });
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int> nw;
            for (size_t i = 0; i < 48; ++i) { np.push_back(elite_pool[eo[i]]); nb.push_back(elite_bits[eo[i]]); nw.push_back(elite_W[eo[i]]); }
            elite_pool.swap(np); elite_bits.swap(nb); elite_W.swap(nw);
        }

        if (rd_best > global_best_W) {
            int b0 = order[0]; int sz = h_best_sz[b0];
            std::vector<int> cand(h_best_verts.begin() + (size_t)b0 * MAX_SLIST,
                                  h_best_verts.begin() + (size_t)b0 * MAX_SLIST + sz);
            int ver_W = 0; int conf = host_verify(g, cand, ver_W);
            if (conf != 0 || ver_W != rd_best) { fprintf(stderr, "CRITICAL: conf=%d ver_W=%d vs %d!\n", conf, ver_W, rd_best); return 2; }
            global_best_W = rd_best; global_best_S = cand;
            if (!out_path.empty()) {
                FILE* f = fopen(out_path.c_str(), "w");
                fprintf(f, "{\n  \"qgraph\": \"%s\",\n  \"N\": %d,\n  \"total_weight\": %d,\n  \"n_selected\": %zu,\n  \"verified_conflicts\": 0,\n  \"vertex_ids\": [",
                        qpath.c_str(), N, global_best_W, cand.size());
                for (size_t i = 0; i < cand.size(); ++i) fprintf(f, "%d%s", cand[i], (i + 1 < cand.size()) ? "," : "");
                fprintf(f, "]\n}\n");
                fclose(f);
            }
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("[rd %2d/%2d | %6.2fs] best_W=%d (sel=%zu) hits=%d elites=%zu\n",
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
                    size_t j = hrng_next(hrng) % i; std::swap(symdiff[i - 1], symdiff[j]);
                }
                if (is_weighted) std::stable_partition(symdiff.begin(), symdiff.end(), [&](int u){ return g.w[u] == g.w_max; });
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
                int kick = 1 + (int)(hrng_next(hrng) & 7);
                for (int dk = 0; dk < kick && child.size() > 8; ++dk) {
                    size_t p = hrng_next(hrng) % child.size(); child[p] = child.back(); child.pop_back();
                }
                host_build(g, child, &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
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
