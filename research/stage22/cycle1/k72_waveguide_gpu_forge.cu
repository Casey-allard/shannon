/*
 * Stage 22 Cycle 1 — Wedge A Engine 2:
 * Cross-Pollinated K_{7/2} Function-Graph / Bounded-Doubleton & 5/7 Waveguide W_a(5)
 * Canonical Superfluid Min-Conflict Tabu + Nonlocal Kempe-Shift + XOR+POPCOUNT GPU Forge (d = 5, 6).
 *
 * Unifies three primal non-product escapes into ONE blazing CUDA engine:
 *   1. Pure K_{7/2} Function-Graph Mode (fiber_cap = 1 on axis d-1): every base point u in C_7^{d-1}
 *      gets at most 1 color in Z_7, with 1-step Color-Shift moves + Superfluid Tabu!
 *   2. Bounded-Doubleton Mode (fiber_cap = 2 on axis d-1, or ALL d axes simultaneously!):
 *      geometrically BANS 1,109's 32-triple product trap along axis 5 (or all 6 axes)!
 *   3. Exact-Theta 5/7 Waveguide Mode W_a(5): static mask keeping <a, x> mod 7 in {0, 2, 3, 4, 5}
 *      (theta(W_a(5)) = theta(C_7)^d identically!), geometrically banning 1,109's (0,0,0,0,0,3) trap!
 *
 * Architecture:
 *   - On-the-fly base-7 3^d neighborhoods (zero CSR!).
 *   - For d=5 (N=16,807): state + tabu fit 100% in Shared Memory (33.6 KB)!
 *   - For d=6 (N=117,649): L2-resident uint8_t state + tabu + 6-axis fiber_cnt, 256 concurrent basins (<120 MiB VRAM!).
 *   - Supports both COLD start and SEEDED start (e.g. non-product d6_1092, d6_1078, or Wedge B func-graph seeds!).
 *   - Bit-sliced uint64_t XOR+POPCOUNT distant-elite basin crossover (Rule #7) between rounds!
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

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

template <int D>
__device__ __forceinline__ void decode_c7(int v, int c[D]) {
    int tmp = v;
    #pragma unroll
    for (int i = D - 1; i >= 0; --i) {
        int q = tmp / 7;
        c[i] = tmp - q * 7;
        tmp = q;
    }
}

template <int D>
__device__ __forceinline__ int nth_nbr(const int c[D], int k) {
    int res = 0, tmp = k;
    #pragma unroll
    for (int i = 0; i < D; ++i) {
        int q = tmp / 3;
        int d = (tmp - q * 3) - 1;
        tmp = q;
        int nc = c[i] + d;
        if (nc < 0) nc += 7;
        else if (nc >= 7) nc -= 7;
        res = res * 7 + nc;
    }
    return res;
}

// Compute base index when dropping coordinate ax (0..D-1) -> index in [0..7^{D-1})
template <int D>
__device__ __forceinline__ int base_drop_ax(const int c[D], int ax) {
    int idx = 0;
    #pragma unroll
    for (int i = 0; i < D; ++i) {
        if (i != ax) idx = idx * 7 + c[i];
    }
    return idx;
}

// Check if vertex u is allowed by fiber capacity constraint (fc_mode: 0=none, 1=cap1 on last ax, 2=cap2 on last ax, 3=cap2 on ALL axes)
template <int D, int N_BASE>
__device__ __forceinline__ bool fiber_ok(
    int u, int fc_mode, const uint8_t* __restrict__ fcnt
) {
    if (fc_mode == 0) return true;
    if (fc_mode == 1) return fcnt[u / 7] < 1;
    if (fc_mode == 2) return fcnt[u / 7] < 2;
    // fc_mode == 3: cap 2 on ALL D axes!
    int c[D];
    decode_c7<D>(u, c);
    #pragma unroll
    for (int ax = 0; ax < D; ++ax) {
        if (fcnt[ax * N_BASE + base_drop_ax<D>(c, ax)] >= 2) return false;
    }
    return true;
}

template <int D, int N_BASE>
__device__ __forceinline__ void fiber_update(
    int u, int delta, int fc_mode, uint8_t* __restrict__ fcnt
) {
    if (fc_mode == 0) return;
    if (fc_mode == 1 || fc_mode == 2) {
        fcnt[u / 7] = (uint8_t)((int)fcnt[u / 7] + delta);
        return;
    }
    int c[D];
    decode_c7<D>(u, c);
    #pragma unroll
    for (int ax = 0; ax < D; ++ax) {
        int bi = ax * N_BASE + base_drop_ax<D>(c, ax);
        fcnt[bi] = (uint8_t)((int)fcnt[bi] + delta);
    }
}

template <int D, int N_VAL, int N_BASE, int K3_VAL, int MAX_S, int W64>
__global__ void k72_superfluid_kernel(
    int B, int fc_mode, int num_steps, int target_sz,
    const uint8_t* __restrict__ d_allowed, // [N_VAL] static waveguide mask (1=allowed, 0=banned)
    uint8_t* __restrict__ g_st,            // [B * N_VAL] bit7=inS, bits0..6=deg
    uint8_t* __restrict__ g_tb,            // [B * N_VAL] circular mod-256 tabu
    uint8_t* __restrict__ g_fcnt,          // [B * FCNT_SZ] fiber counts
    int*     __restrict__ g_slist,         // [B * MAX_S]
    int*     __restrict__ g_sz,
    int*     __restrict__ g_edges,
    int*     __restrict__ g_best_sz,
    uint64_t* __restrict__ g_best_bits,    // [B * W64]
    uint64_t* __restrict__ g_rng
) {
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    uint8_t* st_g = g_st + (size_t)b * N_VAL;
    uint8_t* tb_g = g_tb + (size_t)b * N_VAL;
    size_t fcnt_stride = (fc_mode == 3) ? ((size_t)D * N_BASE) : ((fc_mode > 0) ? (size_t)N_BASE : 1ULL);
    uint8_t* fcnt = g_fcnt + (size_t)b * fcnt_stride;
    int* slist    = g_slist + (size_t)b * MAX_S;

    // For d=5 (16,807), hold st & tb directly in Shared Memory!
    __shared__ uint8_t sh_st[(D == 5) ? N_VAL : 1];
    __shared__ uint8_t sh_tb[(D == 5) ? N_VAL : 1];
    uint8_t* cur_st = (D == 5) ? sh_st : st_g;
    uint8_t* cur_tb = (D == 5) ? sh_tb : tb_g;
    if constexpr (D == 5) {
        for (int u = tid; u < N_VAL; u += THREADS) { sh_st[u] = st_g[u]; sh_tb[u] = tb_g[u]; }
        __syncthreads();
    }

    __shared__ int s_sz, s_edges, s_best_sz, s_action, s_v_idx, s_v, s_nconf;
    __shared__ int s_stag, s_min_e, s_win_start;
    __shared__ int s_cv[D], s_cu[D];
    __shared__ uint64_t s_rng;
    __shared__ int s_conf_idx[512];
    __shared__ int sh_best_u[THREADS];
    __shared__ int sh_best_sc[THREADS];

    if (tid == 0) {
        s_sz = g_sz[b];
        s_edges = g_edges[b];
        s_best_sz = g_best_sz[b];
        s_rng = g_rng[b];
        s_stag = 0;
        s_min_e = (s_edges > 0) ? s_edges : 999999;
    }
    __syncthreads();

    const int CENTER_K = (K3_VAL - 1) / 2;
    const int SCAN_WIN = (D == 5) ? N_VAL : 4096;
    const int INS_WIN  = (D == 5) ? N_VAL : 16384;
    int base_tenure = (D == 5) ? (8 + (b % 31)) : (10 + (b % 41));
    int noise_pct   = 4 + ((b / 31) % 22);
    int stag_limit  = (D == 5) ? (18000 + (b % 6) * 15000) : (25000 + (b % 6) * 20000);

    for (int step = 0; step < num_steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0xFF);

        // Lock-free & sync-safe feasible snapshot!
        int do_snap = (s_edges == 0 && s_sz > s_best_sz);
        int do_stop = (s_edges == 0 && s_sz >= target_sz);
        __syncthreads();
        if (do_snap) {
            if (tid == 0) s_best_sz = s_sz;
            __syncthreads();
            uint64_t* bb = g_best_bits + (size_t)b * W64;
            for (int w = tid; w < W64; w += THREADS) {
                uint64_t word = 0ULL;
                int base = w << 6;
                if (base < N_VAL) {
                    int lim = (base + 64 <= N_VAL) ? 64 : (N_VAL - base);
                    for (int k = 0; k < lim; ++k) if (cur_st[base + k] & 0x80) word |= (1ULL << k);
                }
                bb[w] = word;
            }
            __syncthreads();
        }
        if (do_stop) break;

        if (tid == 0) {
            if (s_edges == 0 && s_sz < MAX_S - 1) {
                s_action = 1;
                s_stag = 0;
                s_min_e = 999999;
            } else if (s_edges > 0 && (s_sz > s_best_sz + 2 || (s_stag > stag_limit && s_sz > s_best_sz))) {
                s_action = 2;
                s_stag = 0;
            } else {
                s_action = 0;
            }
            s_nconf = 0;
            s_v_idx = -1;
        }
        __syncthreads();

        if (s_action == 1) {
            // Force-insert minimum-conflict ALLOWED & FIBER-OK vertex!
            int win_start = 0;
            if constexpr (D >= 6) {
                if (tid == 0) s_win_start = (int)(xorshift64(s_rng) % (uint64_t)N_VAL);
                __syncthreads();
                win_start = s_win_start;
            }
            int loc_u = -1, loc_sc = 0x7fffffff;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)step << 11);
            for (int j = tid; j < INS_WIN; j += THREADS) {
                int u = win_start + j; if (u >= N_VAL) u -= N_VAL;
                if (!d_allowed[u]) continue;
                uint8_t val = cur_st[u];
                if (val & 0x80) continue;
                if (!fiber_ok<D, N_BASE>(u, fc_mode, fcnt)) continue;
                int deg = (int)(val & 0x7F);
                int sc = (deg << 8) + (int)(xorshift64(lr) & 0xFF);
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
            if (u >= 0) {
                if (tid == 0) {
                    s_edges += (int)(cur_st[u] & 0x7F);
                    cur_st[u] |= 0x80;
                    slist[s_sz++] = u;
                    fiber_update<D, N_BASE>(u, +1, fc_mode, fcnt);
                    decode_c7<D>(u, s_cu);
                    s_min_e = s_edges;
                    s_stag = 0;
                }
                __syncthreads();
                for (int k = tid; k < K3_VAL; k += THREADS) {
                    if (k != CENTER_K) cur_st[nth_nbr<D>(s_cu, k)]++;
                }
                __syncthreads();
            }
        } else if (s_action == 2) {
            int loc_i = -1, loc_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 7);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = slist[i];
                int d = (int)(cur_st[v] & 0x7F);
                int sc = (d << 8) + (int)(xorshift64(lr) & 0xFF);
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
                    int v = slist[idx];
                    s_v = v;
                    s_edges -= (int)(cur_st[v] & 0x7F);
                    cur_st[v] &= 0x7F;
                    slist[idx] = slist[--s_sz];
                    fiber_update<D, N_BASE>(v, -1, fc_mode, fcnt);
                    decode_c7<D>(v, s_cv);
                }
                __syncthreads();
                for (int k = tid; k < K3_VAL; k += THREADS) {
                    if (k != CENTER_K) cur_st[nth_nbr<D>(s_cv, k)]--;
                }
                __syncthreads();
            }
        } else {
            // Canonical Superfluid Min-Conflict Tabu Swap + Direct Neighbor + Same-Base Color-Shift!
            int loc_max_i = -1, loc_max_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = slist[i];
                int d = (int)(cur_st[v] & 0x7F);
                if (d > 0) {
                    int ci = atomicAdd(&s_nconf, 1);
                    if (ci < 512) s_conf_idx[ci] = i;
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
            int nc = (s_nconf < 512) ? s_nconf : 512;
            if (nc > 0) {
                if (tid == 0) {
                    uint64_t r = xorshift64(s_rng);
                    if ((int)(r % 100ULL) < noise_pct || sh_best_u[0] < 0) {
                        s_v_idx = s_conf_idx[(r >> 16) % (uint64_t)nc];
                    } else {
                        s_v_idx = sh_best_u[0];
                    }
                    int v = slist[s_v_idx];
                    s_v = v;
                    s_edges -= (int)(cur_st[v] & 0x7F);
                    cur_st[v] &= 0x7F;
                    fiber_update<D, N_BASE>(v, -1, fc_mode, fcnt);
                    int ten = base_tenure + (int)((r >> 32) % 13ULL);
                    cur_tb[v] = (uint8_t)((cur_t + ten) & 0xFF);
                    decode_c7<D>(v, s_cv);
                    s_win_start = (int)((r >> 40) % (uint64_t)N_VAL);
                }
                __syncthreads();
                int v = s_v;
                for (int k = tid; k < K3_VAL; k += THREADS) {
                    if (k != CENTER_K) cur_st[nth_nbr<D>(s_cv, k)]--;
                }
                __syncthreads();

                int e_after = s_edges;
                int win_start = s_win_start;
                int loc_u = -1, loc_sc = 0x7fffffff;
                uint64_t lr2 = s_rng ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)step << 13);

                auto eval_cand = [&](int u) {
                    if (u == v || !d_allowed[u]) return;
                    uint8_t val = cur_st[u];
                    if (val & 0x80) return;
                    if (!fiber_ok<D, N_BASE>(u, fc_mode, fcnt)) return;
                    int deg = (int)(val & 0x7F);
                    uint8_t diff = (uint8_t)(cur_tb[u] - cur_t);
                    bool is_tabu = (diff > 0 && diff < 128);
                    bool aspire = (e_after + deg == 0) || (e_after + deg < s_min_e);
                    if (is_tabu && !aspire) return;
                    int sc = (deg << 8) + (int)(xorshift64(lr2) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                };

                // Scan 1: ALL 6 alternative colors on SAME base point u_base = v / 7 (exact K_{7/2} Color-Shift!)
                if (tid < 7) {
                    int u_same = (v / 7) * 7 + tid;
                    eval_cand(u_same);
                }
                // Scan 2: ALL 3^D-1 direct neighbors of v (newly freed vertices!)
                for (int k = tid; k < K3_VAL; k += THREADS) {
                    if (k != CENTER_K) eval_cand(nth_nbr<D>(s_cv, k));
                }
                // Scan 3: Global window scan (100% of N for d=5; 4096-8192 for d=6)
                int sw = (D == 5) ? N_VAL : ((e_after == 0) ? 8192 : SCAN_WIN);
                for (int j = tid; j < sw; j += THREADS) {
                    int u = win_start + j; if (u >= N_VAL) u -= N_VAL;
                    eval_cand(u);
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
                    s_edges += (int)(cur_st[u] & 0x7F);
                    cur_st[u] |= 0x80;
                    slist[s_v_idx] = u;
                    fiber_update<D, N_BASE>(u, +1, fc_mode, fcnt);
                    decode_c7<D>(u, s_cu);
                    if (s_edges < s_min_e) { s_min_e = s_edges; s_stag = 0; }
                    else s_stag++;
                }
                __syncthreads();
                for (int k = tid; k < K3_VAL; k += THREADS) {
                    if (k != CENTER_K) cur_st[nth_nbr<D>(s_cu, k)]++;
                }
                __syncthreads();
            }
        }
    }

    if constexpr (D == 5) {
        for (int u = tid; u < N_VAL; u += THREADS) { st_g[u] = sh_st[u]; tb_g[u] = sh_tb[u]; }
    }
    if (tid == 0) {
        g_sz[b] = s_sz;
        g_edges[b] = s_edges;
        g_best_sz[b] = s_best_sz;
        g_rng[b] = s_rng;
    }
}

// Host helper: rebuild exact state/deg/edges/fcnt for a basin from a list of vertices (enforcing allowed & fiber cap!)
template <int D, int N_VAL, int N_BASE, int K3_VAL>
void init_basin_host(
    const std::vector<int>& verts, int fc_mode, const std::vector<uint8_t>& allowed,
    uint8_t* st, uint8_t* tb, uint8_t* fcnt, int* slist, int& sz, int& edges
) {
    memset(st, 0, N_VAL);
    memset(tb, 0, N_VAL);
    size_t fcnt_stride = (fc_mode == 3) ? ((size_t)D * N_BASE) : ((fc_mode > 0) ? (size_t)N_BASE : 1ULL);
    memset(fcnt, 0, fcnt_stride);
    sz = 0; edges = 0;

    auto dec = [](int v, int c[D]) {
        int t = v;
        for (int i = D - 1; i >= 0; --i) { c[i] = t % 7; t /= 7; }
    };
    auto bdrop = [](const int c[D], int ax) {
        int idx = 0;
        for (int i = 0; i < D; ++i) if (i != ax) idx = idx * 7 + c[i];
        return idx;
    };
    const int CENTER_K = (K3_VAL - 1) / 2;

    for (int u : verts) {
        if (u < 0 || u >= N_VAL || !allowed[u] || (st[u] & 0x80)) continue;
        int c[D]; dec(u, c);
        bool ok = true;
        if (fc_mode == 1 && fcnt[u / 7] >= 1) ok = false;
        else if (fc_mode == 2 && fcnt[u / 7] >= 2) ok = false;
        else if (fc_mode == 3) {
            for (int ax = 0; ax < D; ++ax) if (fcnt[ax * N_BASE + bdrop(c, ax)] >= 2) ok = false;
        }
        if (!ok) continue;
        edges += (st[u] & 0x7F);
        st[u] |= 0x80;
        slist[sz++] = u;
        if (fc_mode == 1 || fc_mode == 2) fcnt[u / 7]++;
        else if (fc_mode == 3) {
            for (int ax = 0; ax < D; ++ax) fcnt[ax * N_BASE + bdrop(c, ax)]++;
        }
        for (int k = 0; k < K3_VAL; ++k) {
            if (k == CENTER_K) continue;
            int res = 0, tmp = k;
            for (int i = 0; i < D; ++i) {
                int sh = (tmp % 3) - 1; tmp /= 3;
                int nc = (c[i] + sh + 7) % 7;
                res = res * 7 + nc;
            }
            st[res]++;
        }
    }
}

template <int D, int N_VAL, int N_BASE, int K3_VAL, int MAX_S>
int run_dim(
    int B, int rounds, int steps, int fc_mode, int wg_mode, const int wg_a[D],
    int target_sz, uint64_t seed, const std::string& seed_file, const std::string& out_path
) {
    constexpr int W64 = (N_VAL + 63) / 64;
    size_t fcnt_stride = (fc_mode == 3) ? ((size_t)D * N_BASE) : ((fc_mode > 0) ? (size_t)N_BASE : 1ULL);

    // Build static waveguide mask d_allowed
    std::vector<uint8_t> h_allowed(N_VAL, 1);
    int n_allowed = 0;
    for (int v = 0; v < N_VAL; ++v) {
        if (wg_mode == 1) {
            // 5/7 raised-cosine waveguide W_a(5): <a, x> mod 7 in {0, 2, 3, 4, 5}
            int t = v, dot = 0;
            for (int i = D - 1; i >= 0; --i) { dot += wg_a[i] * (t % 7); t /= 7; }
            int r = ((dot % 7) + 7) % 7;
            h_allowed[v] = (r == 1 || r == 6) ? 0 : 1;
        }
        n_allowed += h_allowed[v];
    }

    // Optional seed coordinates (lines of D integers in 0..6, or single integer index)
    std::vector<int> seed_verts;
    if (!seed_file.empty()) {
        std::ifstream fin(seed_file);
        if (!fin) { fprintf(stderr, "Cannot open seed file %s\n", seed_file.c_str()); return 1; }
        std::string line;
        while (std::getline(fin, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            std::vector<int> nums;
            int val;
            while (iss >> val) nums.push_back(val);
            if ((int)nums.size() == D) {
                int idx = 0;
                for (int i = 0; i < D; ++i) idx = idx * 7 + ((nums[i] % 7 + 7) % 7);
                seed_verts.push_back(idx);
            }
        }
        printf("[K72-FORGE] Loaded %zu seed vertices from %s\n", seed_verts.size(), seed_file.c_str());
    }

    printf("[K72-FORGE] d=%d N=%d allowed=%d fc_mode=%d wg_mode=%d B=%d rounds=%d steps=%d target=%d seed=%llu\n",
           D, N_VAL, n_allowed, fc_mode, wg_mode, B, rounds, steps, target_sz, (unsigned long long)seed);
    fflush(stdout);

    std::vector<uint8_t> h_st((size_t)B * N_VAL, 0), h_tb((size_t)B * N_VAL, 0);
    std::vector<uint8_t> h_fcnt((size_t)B * fcnt_stride, 0);
    std::vector<int> h_slist((size_t)B * MAX_S, 0), h_sz(B, 0), h_edges(B, 0), h_best_sz(B, 0);
    std::vector<uint64_t> h_best_bits((size_t)B * W64, 0ULL), h_rng(B, 0ULL);

    for (int b = 0; b < B; ++b) {
        h_rng[b] = (seed * 6364136223846793005ULL + 1442695040888963407ULL)
                   ^ ((uint64_t)(b + 1) * 0x517cc1b727220a95ULL);
        if (h_rng[b] == 0) h_rng[b] = 1234567ULL + b;
        // Seed half the basins (if seed_verts provided) with slight random dropouts (0%..25%) + half pure cold!
        if (!seed_verts.empty() && b < (3 * B) / 4) {
            std::vector<int> sub;
            uint64_t r = h_rng[b];
            int drop_pct = (b < B / 4) ? 0 : (5 + (b % 20));
            for (int v : seed_verts) {
                r ^= r << 13; r ^= r >> 7; r ^= r << 17;
                if ((int)(r % 100ULL) >= drop_pct) sub.push_back(v);
            }
            init_basin_host<D, N_VAL, N_BASE, K3_VAL>(
                sub, fc_mode, h_allowed,
                &h_st[(size_t)b * N_VAL], &h_tb[(size_t)b * N_VAL],
                &h_fcnt[(size_t)b * fcnt_stride], &h_slist[(size_t)b * MAX_S],
                h_sz[b], h_edges[b]
            );
            if (h_edges[b] == 0) {
                h_best_sz[b] = h_sz[b];
                for (int i = 0; i < h_sz[b]; ++i) {
                    int v = h_slist[(size_t)b * MAX_S + i];
                    h_best_bits[(size_t)b * W64 + (v >> 6)] |= (1ULL << (v & 63));
                }
            }
        }
    }

    uint8_t *d_allowed, *d_st, *d_tb, *d_fcnt;
    int *d_slist, *d_sz, *d_edges, *d_best_sz;
    uint64_t *d_best_bits, *d_rng;
    CHECK_CUDA(cudaMalloc(&d_allowed, N_VAL));
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * N_VAL));
    CHECK_CUDA(cudaMalloc(&d_tb, (size_t)B * N_VAL));
    CHECK_CUDA(cudaMalloc(&d_fcnt, (size_t)B * fcnt_stride));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_S * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_edges, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_bits, (size_t)B * W64 * sizeof(uint64_t)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));

    CHECK_CUDA(cudaMemcpy(d_allowed, h_allowed.data(), N_VAL, cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N_VAL, cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N_VAL, cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_fcnt, h_fcnt.data(), (size_t)B * fcnt_stride, cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_slist, h_slist.data(), (size_t)B * MAX_S * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_sz, h_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_edges, h_edges.data(), B * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_best_sz, h_best_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_best_bits, h_best_bits.data(), (size_t)B * W64 * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), B * sizeof(uint64_t), cudaMemcpyHostToDevice));

    std::vector<uint64_t> global_best_bits(W64, 0ULL);
    int gbest = 0, last_best = 0;
    for (int b = 0; b < B; ++b) {
        if (h_best_sz[b] > gbest) {
            gbest = h_best_sz[b];
            memcpy(global_best_bits.data(), &h_best_bits[(size_t)b * W64], W64 * sizeof(uint64_t));
        }
    }
    last_best = gbest;

    auto t0 = std::chrono::steady_clock::now();
    uint64_t host_rng = seed ^ 0x123456789abcdef0ULL;
    auto hrand = [&]() -> uint64_t {
        host_rng ^= host_rng << 13; host_rng ^= host_rng >> 7; host_rng ^= host_rng << 17;
        return host_rng;
    };

    for (int rd = 1; rd <= rounds; ++rd) {
        k72_superfluid_kernel<D, N_VAL, N_BASE, K3_VAL, MAX_S, W64><<<B, THREADS>>>(
            B, fc_mode, steps, target_sz, d_allowed,
            d_st, d_tb, d_fcnt, d_slist, d_sz, d_edges, d_best_sz, d_best_bits, d_rng
        );
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        std::vector<int> order(B);
        for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int b) { return h_best_sz[a] > h_best_sz[b]; });

        if (h_best_sz[order[0]] > gbest) {
            gbest = h_best_sz[order[0]];
            CHECK_CUDA(cudaMemcpy(global_best_bits.data(), d_best_bits + (size_t)order[0] * W64,
                                  W64 * sizeof(uint64_t), cudaMemcpyDeviceToHost));
        }
        int n_elites = std::min(48, B);
        int top_cnt = 0;
        double sum_top = 0.0;
        for (int i = 0; i < n_elites; ++i) {
            if (h_best_sz[order[i]] == gbest) top_cnt++;
            sum_top += h_best_sz[order[i]];
        }
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        double tot_ops = (double)rd * (double)B * (double)steps;
        printf("  [rd=%3d/%d  %6.2fs  %.2fB ops] best_sz=%d (x%d elites, top%d_mean=%.1f)%s\n",
               rd, rounds, sec, tot_ops * 1e-9, gbest, top_cnt, n_elites, sum_top / n_elites,
               (gbest > last_best ? "  *NEW BEST*" : ""));
        fflush(stdout);
        last_best = gbest;
        if (gbest >= target_sz) {
            printf("  *** TARGET %d REACHED (best_sz=%d) at rd=%d (%.2fs)! ***\n", target_sz, gbest, rd, sec);
            fflush(stdout);
            break;
        }

        // Between rounds: bit-sliced XOR+POPCOUNT distant-elite crossover on host for bottom 50% basins!
        if (rd < rounds && rd % 2 == 0) {
            CHECK_CUDA(cudaMemcpy(h_best_bits.data(), d_best_bits, (size_t)B * W64 * sizeof(uint64_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_st.data(), d_st, (size_t)B * N_VAL, cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_tb.data(), d_tb, (size_t)B * N_VAL, cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_fcnt.data(), d_fcnt, (size_t)B * fcnt_stride, cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_slist.data(), d_slist, (size_t)B * MAX_S * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_sz.data(), d_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_edges.data(), d_edges, B * sizeof(int), cudaMemcpyDeviceToHost));

            for (int idx = B / 2; idx < B; ++idx) {
                int b = order[idx]; // replace weaker half with distant-elite crossovers!
                int a_id = order[idx % n_elites];
                const uint64_t* pa = &h_best_bits[(size_t)a_id * W64];
                // Pick distant partner among elites via XOR+POPCOUNT
                int best_p = order[hrand() % n_elites], max_d = -1;
                for (int tries = 0; tries < 8; ++tries) {
                    int cand = order[hrand() % n_elites];
                    if (cand == a_id) continue;
                    const uint64_t* pc = &h_best_bits[(size_t)cand * W64];
                    int dH = 0;
                    for (int w = 0; w < W64; ++w) dH += __builtin_popcountll(pa[w] ^ pc[w]);
                    if (dH > max_d) { max_d = dH; best_p = cand; }
                }
                const uint64_t* pp = &h_best_bits[(size_t)best_p * W64];
                std::vector<int> fused;
                fused.reserve(MAX_S);
                int mode = (idx + rd) % 3;
                for (int w = 0; w < W64; ++w) {
                    uint64_t rm = hrand();
                    uint64_t bits = (mode == 2) ? (pa[w] & (rm | (hrand() & hrand())))
                                                : ((pa[w] & pp[w]) | ((pa[w] & ~pp[w]) & rm) | ((pp[w] & ~pa[w]) & ~rm));
                    while (bits) {
                        int k = __builtin_ctzll(bits);
                        bits &= bits - 1;
                        int v = (w << 6) + k;
                        if (v < N_VAL) fused.push_back(v);
                    }
                }
                init_basin_host<D, N_VAL, N_BASE, K3_VAL>(
                    fused, fc_mode, h_allowed,
                    &h_st[(size_t)b * N_VAL], &h_tb[(size_t)b * N_VAL],
                    &h_fcnt[(size_t)b * fcnt_stride], &h_slist[(size_t)b * MAX_S],
                    h_sz[b], h_edges[b]
                );
            }
            CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N_VAL, cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N_VAL, cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_fcnt, h_fcnt.data(), (size_t)B * fcnt_stride, cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_slist, h_slist.data(), (size_t)B * MAX_S * sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_sz, h_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_edges, h_edges.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        }
    }

    // Independent exact host verification!
    std::vector<int> sol;
    for (int v = 0; v < N_VAL; ++v) {
        if ((global_best_bits[v >> 6] >> (v & 63)) & 1ULL) sol.push_back(v);
    }
    int conflicts = 0, banned_viol = 0;
    std::vector<std::vector<int>> coords(sol.size(), std::vector<int>(D));
    std::vector<int> fiber_hist(4, 0);
    std::vector<int> base_cnt(N_BASE, 0);
    for (size_t i = 0; i < sol.size(); ++i) {
        int t = sol[i];
        if (!h_allowed[t]) banned_viol++;
        base_cnt[t / 7]++;
        for (int k = D - 1; k >= 0; --k) { coords[i][k] = t % 7; t /= 7; }
    }
    for (int b = 0; b < N_BASE; ++b) if (base_cnt[b] > 0 && base_cnt[b] < 4) fiber_hist[base_cnt[b]]++;
    for (size_t i = 0; i < sol.size(); ++i) {
        for (size_t j = i + 1; j < sol.size(); ++j) {
            bool adj = true;
            for (int k = 0; k < D; ++k) {
                int df = (coords[i][k] - coords[j][k] + 7) % 7;
                if (df != 0 && df != 1 && df != 6) { adj = false; break; }
            }
            if (adj) conflicts++;
        }
    }
    printf("[FINAL VERIFY] d=%d best_sz=%zu (gbest=%d), conflicts=%d, banned_viol=%d, ax_last_fibers={1:%d, 2:%d, 3:%d}\n",
           D, sol.size(), gbest, conflicts, banned_viol, fiber_hist[1], fiber_hist[2], fiber_hist[3]);
    fflush(stdout);
    if (conflicts != 0 || banned_viol != 0 || (int)sol.size() != gbest) {
        fprintf(stderr, "ERROR: Verification failed!\n");
        return 2;
    }

    if (!out_path.empty()) {
        FILE* fo = fopen(out_path.c_str(), "w");
        if (fo) {
            for (size_t i = 0; i < sol.size(); ++i) {
                for (int k = 0; k < D; ++k) fprintf(fo, "%d%c", coords[i][k], (k + 1 == D) ? '\n' : ' ');
            }
            fclose(fo);
        }
    }

    cudaFree(d_allowed); cudaFree(d_st); cudaFree(d_tb); cudaFree(d_fcnt);
    cudaFree(d_slist); cudaFree(d_sz); cudaFree(d_edges); cudaFree(d_best_sz);
    cudaFree(d_best_bits); cudaFree(d_rng);
    return 0;
}

int main(int argc, char** argv) {
    int d = 6;
    int B = 256;
    int rounds = 30;
    int steps = 50000;
    int fc_mode = 2;   // 0=none, 1=func-graph(cap1), 2=doubleton(cap2 ax d-1), 3=all-axes cap2
    int wg_mode = 0;   // 0=full, 1=W_a(5)
    int wg_a[6] = {1, 1, 1, 3, 3, 1};
    int target = 1110;
    uint64_t seed = 42;
    std::string seed_file = "";
    std::string out_path = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--d" && i + 1 < argc) d = atoi(argv[++i]);
        else if (a == "--basins" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--fc_mode" && i + 1 < argc) fc_mode = atoi(argv[++i]);
        else if (a == "--wg_mode" && i + 1 < argc) wg_mode = atoi(argv[++i]);
        else if (a == "--wg_a" && i + 1 < argc) {
            std::istringstream iss(argv[++i]);
            int k = 0; char comma;
            while (k < 6 && (iss >> wg_a[k])) { k++; iss >> comma; }
        }
        else if (a == "--target" && i + 1 < argc) target = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seed_file" && i + 1 < argc) seed_file = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    if (d == 5) {
        return run_dim<5, 16807, 2401, 243, 512>(B, rounds, steps, fc_mode, wg_mode, wg_a, target, seed, seed_file, out_path);
    } else if (d == 6) {
        return run_dim<6, 117649, 16807, 729, 1536>(B, rounds, steps, fc_mode, wg_mode, wg_a, target, seed, seed_file, out_path);
    } else {
        fprintf(stderr, "Unsupported d=%d (use 5 or 6)\n", d);
        return 1;
    }
}
