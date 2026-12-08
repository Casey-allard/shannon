/*
 * Stage 23 Cycle 1 — Wedge A Engine S23-2:
 * Multi-Basin Aut/Translation-Aligned XOR+POPCOUNT + Spatial-Cavity Melt Superfluid Forge
 * for d = 6 (117,649v, B=256) and d = 7 (823,543v, B=192-256 on idle 24 GiB RTX 4090!).
 *
 * Breakthrough Upgrades over Stage 22 Cycle 2:
 *   1. Multi-seed basin loading (--seed-files a.txt,b.txt,...) to simultaneously mix ALL melted
 *      d=6 basins (func_1109, WLxWL_1108, full_1108, notriples_1106, func_np_1100) and ALL melted
 *      d=7 basins (d7_func_3684, d7_17dbl_3686, seed_d7_3686, d7_wg7_3673).
 *   2. Exact Z_7^d Translation + Random B_d Signed-Permutation Aligned XOR+POPCOUNT Crossover!
 *   3. Spatial-Cavity Melt Breakout (L_inf<=2 ball melt & hyperplane-slab melt around conflicts)
 *      alongside classic 1-drop superfluid razor-edge basins.
 *   4. General --mask-file support (e.g. W_L x C_7^3 42,875v, W_L x W_5555 78,125v, W_L x W_5566 112,500v)
 *      with ZERO CSR memory (on-the-fly 3^{D-1} x 3 base-7 neighbor updates!).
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
#define MAX_SLIST_6 1280
#define MAX_SLIST_7 4224
#define MAX_CONF_SMEM 2048

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

template <int D>
__device__ __host__ __forceinline__ void decode_c7(int v, int c[D]) {
    int tmp = v;
    #pragma unroll
    for (int i = D - 1; i >= 0; --i) {
        int q = tmp / 7;
        c[i] = tmp - q * 7;
        tmp = q;
    }
}

template <int D>
__device__ __host__ __forceinline__ int encode_c7(const int c[D]) {
    int r = 0;
    #pragma unroll
    for (int i = 0; i < D; ++i) r = r * 7 + c[i];
    return r;
}

template <int D>
__device__ __forceinline__ bool fiber_ok(int u, int fc_mode, const uint8_t* __restrict__ fcnt) {
    if (fc_mode == 0) return true;
    return fcnt[u / 7] < (uint8_t)fc_mode;
}

template <int D>
__device__ __forceinline__ void fiber_update(int u, int delta, int fc_mode, uint8_t* __restrict__ fcnt) {
    if (fc_mode == 0) return;
    fcnt[u / 7] = (uint8_t)((int)fcnt[u / 7] + delta);
}

template <int D>
__device__ __forceinline__ void update_nbrs_c7(int u, int delta, uint16_t* __restrict__ st) {
    int tid = threadIdx.x;
    int u_base = u / 7;
    int u_col  = u - u_base * 7;
    int c_prev = (u_col == 0) ? 6 : (u_col - 1);
    int c_next = (u_col == 6) ? 0 : (u_col + 1);
    int cb[D - 1];
    decode_c7<D - 1>(u_base, cb);
    constexpr int P3B = (D == 6) ? 243 : 729;

    for (int k = tid; k < P3B; k += THREADS) {
        int tmp = k, vb = 0;
        #pragma unroll
        for (int i = 0; i < D - 1; ++i) {
            int q = tmp / 3;
            int d = (tmp - q * 3) - 1;
            tmp = q;
            int nc = cb[i] + d;
            if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
            vb = vb * 7 + nc;
        }
        int base7 = vb * 7;
        st[base7 + c_prev] = (uint16_t)((int)st[base7 + c_prev] + delta);
        if (vb != u_base) st[base7 + u_col] = (uint16_t)((int)st[base7 + u_col] + delta);
        st[base7 + c_next] = (uint16_t)((int)st[base7 + c_next] + delta);
    }
}

template <int D, int N, int N_BASE, int MAX_SLIST>
__global__ void c7_cavity_superfluid_kernel(
    int B, int fc_mode, int fcnt_stride, int scan_stride_div,
    uint16_t* __restrict__ g_st,         // [B * N] bit15=inS, bit14=masked_out, bits0..13=deg
    uint8_t*  __restrict__ g_tb,         // [B * N]
    uint8_t*  __restrict__ g_fcnt,       // [B * fcnt_stride]
    int*      __restrict__ g_slist,      // [B * MAX_SLIST]
    int*      __restrict__ g_sz,         // [B]
    int*      __restrict__ g_edges,      // [B]
    int*      __restrict__ g_best_sz,    // [B]
    int*      __restrict__ g_best_verts, // [B * MAX_SLIST]
    uint64_t* __restrict__ g_rng,        // [B]
    int num_steps, int target_sz
) {
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    uint16_t* st     = g_st + (size_t)b * N;
    uint8_t*  tb     = g_tb + (size_t)b * N;
    uint8_t*  fcnt   = (fcnt_stride > 0) ? (g_fcnt + (size_t)b * fcnt_stride) : nullptr;
    int*      slist  = g_slist + (size_t)b * MAX_SLIST;
    int*      bestv  = g_best_verts + (size_t)b * MAX_SLIST;

    __shared__ int sh_best_u[THREADS];
    __shared__ int sh_best_sc[THREADS];
    __shared__ int sh_conf_idx[MAX_CONF_SMEM];
    __shared__ int sh_melt[24];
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

    int base_tenure = 5 + (b % 37);
    int noise_pct   = 3 + ((b / 37) % 24);
    int stag_limit  = (D == 7) ? (1200 + (b % 8) * 1200) : (3000 + (b % 8) * 4000);
    int melt_mode   = b & 3; // 0,1: 1-drop razor; 2: spatial L_inf<=2 ball melt; 3: hyperplane slab melt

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

        int do_snap = (s_edges == 0 && s_sz > s_best_sz);
        int do_stop = (s_edges == 0 && s_sz >= target_sz);
        __syncthreads();
        if (do_snap) {
            if (tid == 0) s_best_sz = s_sz;
            for (int i = tid; i < s_sz; i += THREADS) bestv[i] = slist[i];
            __syncthreads();
        }
        if (do_stop) break;

        if (tid == 0) {
            if (s_edges == 0 && s_sz < MAX_SLIST - 2) {
                s_action = 0;
                s_stag = 0;
                s_min_e = 999999;
            } else {
                if (s_edges < s_min_e) { s_min_e = s_edges; s_stag = 0; }
                else s_stag++;
                if (s_stag >= stag_limit && s_sz > 32) {
                    s_action = 2;
                    s_stag = 0;
                    s_min_e = 999999;
                } else {
                    s_action = 1;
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
                if (sv & 0xC000u) continue;
                int deg = (int)(sv & 0x3FFFu);
                if (deg > 2 && loc_sc < (3 << 12)) continue;
                if (!fiber_ok<D>(u, fc_mode, fcnt)) continue;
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
                    slist[s_sz++] = u_add;
                    s_edges += d_add;
                    s_min_e = s_edges;
                    fiber_update<D>(u_add, +1, fc_mode, fcnt);
                    xorshift64(s_rng);
                }
                __syncthreads();
                update_nbrs_c7<D>(u_add, +1, st);
                __syncthreads();
            }
            continue;
        }

        if (s_action == 2) {
            // Diversified Breakout: 1-drop OR Spatial L_inf<=2 Ball Melt OR Localized Slab Melt!
            if (tid == 0) {
                int anchor_i = 0, maxd = -1;
                for (int i = 0; i < s_sz; ++i) {
                    int d = (int)(st[slist[i]] & 0x3FFFu);
                    if (d > maxd) { maxd = d; anchor_i = i; }
                }
                int anchor_u = slist[anchor_i];
                int ca[D]; decode_c7<D>(anchor_u, ca);
                int nm = 0;
                int max_melt = (melt_mode <= 1) ? 1 : (5 + (int)(xorshift64(s_rng) % 12)); // 1 or 5..16 drops
                sh_melt[nm++] = anchor_u;
                if (max_melt > 1) {
                    int ax_slab = (int)(xorshift64(s_rng) % (uint64_t)D);
                    for (int i = 0; i < s_sz && nm < max_melt; ++i) {
                        int u = slist[i];
                        if (u == anchor_u) continue;
                        int cu[D]; decode_c7<D>(u, cu);
                        bool hit = false;
                        if (melt_mode == 2) {
                            hit = true;
                            for (int j = 0; j < D; ++j) {
                                int d = cu[j] - ca[j]; if (d < 0) d += 7;
                                if (d > 2 && d < 5) { hit = false; break; }
                            }
                        } else {
                            if (cu[ax_slab] == ca[ax_slab]) {
                                int cc = 0;
                                for (int j = 0; j < D; ++j) {
                                    int d = cu[j] - ca[j]; if (d < 0) d += 7;
                                    if (d <= 2 || d >= 5) cc++;
                                }
                                if (cc >= D - 2) hit = true;
                            }
                        }
                        if (hit) sh_melt[nm++] = u;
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
                        if (slist[i] == v_rm) {
                            s_edges -= (int)(st[v_rm] & 0x3FFFu);
                            st[v_rm] &= 0x7FFFu;
                            slist[i] = slist[--s_sz];
                            fiber_update<D>(v_rm, -1, fc_mode, fcnt);
                            break;
                        }
                    }
                }
                __syncthreads();
                update_nbrs_c7<D>(v_rm, -1, st);
                __syncthreads();
            }
            continue;
        }

        // Action 1: Canonical Superfluid Swap
        int loc_max_i = -1, loc_max_sc = -1;
        uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
        for (int i = tid; i < s_sz; i += THREADS) {
            int v = slist[i];
            int d = (int)(st[v] & 0x3FFFu);
            if (d > 0) {
                int ci = atomicAdd(&s_nconf, 1);
                if (ci < MAX_CONF_SMEM) sh_conf_idx[ci] = i;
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
        int nc = (s_nconf < MAX_CONF_SMEM) ? s_nconf : MAX_CONF_SMEM;
        if (nc <= 0) continue;

        if (tid == 0) {
            uint64_t r = xorshift64(s_rng);
            if ((int)(r % 100ULL) < noise_pct || sh_best_u[0] < 0) {
                s_v_idx = sh_conf_idx[(r >> 16) % (uint64_t)nc];
            } else {
                s_v_idx = sh_best_u[0];
            }
            int v = slist[s_v_idx];
            s_u_out = v;
            s_edges -= (int)(st[v] & 0x3FFFu);
            st[v] &= 0x7FFFu;
            fiber_update<D>(v, -1, fc_mode, fcnt);
            int ten = base_tenure + (int)((r >> 32) % 11ULL);
            tb[v] = (uint8_t)((cur_t + ten) & 0xFF);
        }
        __syncthreads();

        int v_rm = s_u_out;
        update_nbrs_c7<D>(v_rm, -1, st);
        __syncthreads();

        int cur_edges = s_edges;
        int cur_min_e = s_min_e;
        int loc_sc = 0x7FFFFFFF, loc_v = -1;
        uint64_t lr2 = s_rng ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)step << 13);

        // Phase A: Check all 6 same-base K_{7/2} shifts + all 3^D neighbors of v_rm!
        {
            int vb_rm = v_rm / 7;
            int cb_rm[D - 1]; decode_c7<D - 1>(vb_rm, cb_rm);
            constexpr int P3B = (D == 6) ? 243 : 729;
            if (tid < 7) {
                int u = vb_rm * 7 + tid;
                if (u != v_rm) {
                    uint16_t sv = st[u];
                    if (!(sv & 0xC000u)) {
                        int deg = (int)(sv & 0x3FFFu);
                        uint8_t diff = (uint8_t)(tb[u] - cur_t);
                        bool is_tabu = (diff > 0 && diff < 64);
                        bool aspire = (cur_edges + deg == 0) || (cur_edges + deg < cur_min_e);
                        if ((!is_tabu || aspire) && fiber_ok<D>(u, fc_mode, fcnt)) {
                            int sc = (deg << 12) + (int)(xorshift64(lr2) & 0x7F);
                            if (sc < loc_sc) { loc_sc = sc; loc_v = u; }
                        }
                    }
                }
            }
            int col_rm = v_rm - vb_rm * 7;
            int cs[3] = {(col_rm == 0) ? 6 : (col_rm - 1), col_rm, (col_rm == 6) ? 0 : (col_rm + 1)};
            for (int k = tid; k < P3B; k += THREADS) {
                int tmp = k, vb = 0;
                #pragma unroll
                for (int i = 0; i < D - 1; ++i) {
                    int q = tmp / 3;
                    int d = (tmp - q * 3) - 1;
                    tmp = q;
                    int nc = cb_rm[i] + d;
                    if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
                    vb = vb * 7 + nc;
                }
                int base7 = vb * 7;
                #pragma unroll
                for (int j = 0; j < 3; ++j) {
                    int u = base7 + cs[j];
                    if (u == v_rm) continue;
                    uint16_t sv = st[u];
                    if (sv & 0xC000u) continue;
                    int deg = (int)(sv & 0x3FFFu);
                    if (deg > 2 && loc_sc < (3 << 12)) continue;
                    uint8_t diff = (uint8_t)(tb[u] - cur_t);
                    bool is_tabu = (diff > 0 && diff < 64);
                    bool aspire = (cur_edges + deg == 0) || (cur_edges + deg < cur_min_e);
                    if (is_tabu && !aspire) continue;
                    if (!fiber_ok<D>(u, fc_mode, fcnt)) continue;
                    int sc = (deg << 12) + (int)(xorshift64(lr2) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_v = u; }
                }
            }
        }

        // Phase B: Global scan (full on d=6, or rotating slice on d=7 w/ exact full scan when cur_edges<=3!)
        int eff_div = (scan_stride_div <= 1 || cur_edges <= 3 || ((step & 3) == 0)) ? 1 : scan_stride_div;
        int phase = step % eff_div;
        int start_u = (int)((int64_t)N * phase / eff_div);
        int end_u   = (int)((int64_t)N * (phase + 1) / eff_div);
        for (int u = start_u + tid; u < end_u; u += THREADS) {
            if (u == v_rm) continue;
            uint16_t sv = st[u];
            if (sv & 0xC000u) continue;
            int deg = (int)(sv & 0x3FFFu);
            if (deg > 1 && loc_sc < (2 << 12)) continue;
            uint8_t diff = (uint8_t)(tb[u] - cur_t);
            bool is_tabu = (diff > 0 && diff < 64);
            bool aspire = (cur_edges + deg == 0) || (cur_edges + deg < cur_min_e);
            if (is_tabu && !aspire) continue;
            if (!fiber_ok<D>(u, fc_mode, fcnt)) continue;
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
            slist[s_v_idx] = v_in;
            s_edges += d_in;
            fiber_update<D>(v_in, +1, fc_mode, fcnt);
            s_v_in = v_in;
        }
        __syncthreads();
        update_nbrs_c7<D>(s_v_in, +1, st);
        __syncthreads();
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
static void h_dec(int v, int D, int c[7]) { for (int i = D - 1; i >= 0; --i) { c[i] = v % 7; v /= 7; } }
static int  h_enc(const int c[7], int D) { int r = 0; for (int i = 0; i < D; ++i) r = r * 7 + c[i]; return r; }

static int h_verify(const std::vector<int>& S, int D, int N, int fc_mode, const std::vector<uint8_t>& allowed) {
    std::vector<uint8_t> occ(N, 0);
    for (int u : S) {
        if (u < 0 || u >= N || occ[u] || !allowed[u]) return 999999;
        occ[u] = 1;
    }
    if (fc_mode > 0) {
        std::vector<uint8_t> fc(N / 7, 0);
        for (int u : S) if (++fc[u / 7] > fc_mode) return 777777;
    }
    int P3B = (D == 6) ? 243 : 729;
    int conf = 0;
    for (int u : S) {
        int ub = u / 7, uc = u % 7, cb[7]; h_dec(ub, D - 1, cb);
        int cs[3] = {(uc + 6) % 7, uc, (uc + 1) % 7};
        for (int k = 0; k < P3B; ++k) {
            int tmp = k, vb = 0;
            for (int i = 0; i < D - 1; ++i) { int nc = (cb[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; vb = vb * 7 + nc; }
            for (int j = 0; j < 3; ++j) { int v = vb * 7 + cs[j]; if (v != u && occ[v]) conf++; }
        }
    }
    return conf / 2;
}

static void h_build(
    const std::vector<int>& S, int D, int N, int fc_mode, int fcnt_stride,
    const std::vector<uint8_t>& allowed,
    uint16_t* st, uint8_t* tb, uint8_t* fcnt, int* slist, int& sz, int& edges
) {
    memset(st, 0, sizeof(uint16_t) * N);
    memset(tb, 192, sizeof(uint8_t) * N);
    if (fcnt_stride > 0) memset(fcnt, 0, sizeof(uint8_t) * fcnt_stride);
    for (int u = 0; u < N; ++u) if (!allowed[u]) st[u] = 0x4000u;
    int P3B = (D == 6) ? 243 : 729;
    sz = (int)S.size();
    for (int idx = 0; idx < sz; ++idx) {
        int u = S[idx];
        slist[idx] = u;
        st[u] |= 0x8000u;
        if (fc_mode > 0) fcnt[u / 7]++;
        int ub = u / 7, uc = u % 7, cb[7]; h_dec(ub, D - 1, cb);
        int cs[3] = {(uc + 6) % 7, uc, (uc + 1) % 7};
        for (int k = 0; k < P3B; ++k) {
            int tmp = k, vb = 0;
            for (int i = 0; i < D - 1; ++i) { int nc = (cb[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; vb = vb * 7 + nc; }
            for (int j = 0; j < 3; ++j) { int v = vb * 7 + cs[j]; if (v != u) st[v]++; }
        }
    }
    int e2 = 0;
    for (int i = 0; i < sz; ++i) e2 += (int)(st[slist[i]] & 0x3FFFu);
    edges = e2 / 2;
}

static std::vector<int> load_txt_d(const std::string& path, int D, const std::vector<uint8_t>& allowed) {
    std::vector<int> res;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open %s\n", path.c_str()); exit(1); }
    std::string line;
    while (std::getline(fin, line)) {
        std::istringstream iss(line);
        int c[7], cnt = 0;
        while (cnt < D && (iss >> c[cnt])) cnt++;
        if (cnt == D) {
            int u = h_enc(c, D);
            if (allowed[u]) res.push_back(u);
        }
    }
    return res;
}

static void save_txt_d(const std::string& path, const std::vector<int>& S, int D) {
    FILE* f = fopen(path.c_str(), "w");
    for (int u : S) {
        int c[7]; h_dec(u, D, c);
        for (int i = 0; i < D; ++i) fprintf(f, "%d%s", c[i], (i + 1 < D) ? " " : "\n");
    }
    fclose(f);
}

int main(int argc, char** argv) {
    int D = 6, fc_mode = 0, B = 256, rounds = 32, steps = 30000, target_sz = 999999, scan_div = 1, cold_pct = 0;
    uint64_t seed_val = 23301ULL;
    std::string mask_file = "", seeds_csv = "", out_path = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--d" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--fc" && i + 1 < argc) fc_mode = atoi(argv[++i]);
        else if (a == "--mask-file" && i + 1 < argc) mask_file = argv[++i];
        else if (a == "--seed-files" && i + 1 < argc) seeds_csv = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_sz = atoi(argv[++i]);
        else if (a == "--scan-div" && i + 1 < argc) scan_div = atoi(argv[++i]);
        else if (a == "--cold-pct" && i + 1 < argc) cold_pct = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
    }

    int N = (D == 6) ? 117649 : 823543;
    int N_BASE = N / 7;
    int MAX_SLIST = (D == 6) ? MAX_SLIST_6 : MAX_SLIST_7;
    int fcnt_stride = (fc_mode == 0) ? 0 : N_BASE;
    bool has_mask = !mask_file.empty();
    std::vector<uint8_t> allowed(N, has_mask ? 0 : 1);
    int active_cnt = N;
    if (has_mask) {
        active_cnt = 0;
        std::ifstream fin(mask_file);
        if (!fin) { fprintf(stderr, "Cannot open mask-file %s\n", mask_file.c_str()); return 1; }
        std::string line;
        while (std::getline(fin, line)) {
            std::istringstream iss(line);
            int c[7], cnt = 0;
            while (cnt < D && (iss >> c[cnt])) cnt++;
            if (cnt == D) {
                int u = h_enc(c, D);
                if (!allowed[u]) { allowed[u] = 1; active_cnt++; }
            }
        }
    }

    printf("[c7_d6_d7_cavity_superfluid_forge] D=%d N=%d active=%d fc=%d B=%d rounds=%d steps=%d scan_div=%d seed=%llu\n",
           D, N, active_cnt, fc_mode, B, rounds, steps, scan_div, (unsigned long long)seed_val);
    fflush(stdout);

    std::vector<std::vector<int>> init_seeds;
    if (!seeds_csv.empty()) {
        std::stringstream ss(seeds_csv);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (tok.empty()) continue;
            auto s = load_txt_d(tok, D, allowed);
            int sc = h_verify(s, D, N, fc_mode, allowed);
            printf("  Loaded seed %s (active): size=%zu conflicts=%d\n", tok.c_str(), s.size(), sc);
            if (sc != 0) return 1;
            if (!s.empty()) init_seeds.push_back(s);
        }
    }

    std::vector<uint16_t> h_st((size_t)B * N, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N, 192);
    std::vector<uint8_t>  h_fcnt((size_t)B * std::max(1, fcnt_stride), 0);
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
            if (b >= (int)init_seeds.size()) {
                int max_dk = (b % 4 == 0) ? 4 : ((b % 4 == 1) ? 16 : ((b % 4 == 2) ? 48 : 110));
                int dk = (int)(hrng_next(hrng) % (uint64_t)std::max(1, max_dk));
                for (int k = 0; k < dk && S.size() > 32; ++k) {
                    size_t p = hrng_next(hrng) % S.size(); S[p] = S.back(); S.pop_back();
                }
            }
        } else {
            std::vector<uint8_t> blocked(N, 0);
            int P3B = (D == 6) ? 243 : 729;
            for (int t = 0; t < 80000 && (int)S.size() < MAX_SLIST - 2; ++t) {
                int u = (int)(hrng_next(hrng) % (uint64_t)N);
                if (blocked[u] || !allowed[u]) continue;
                S.push_back(u);
                int ub = u / 7, uc = u % 7, cb[7]; h_dec(ub, D - 1, cb);
                int cs[3] = {(uc + 6) % 7, uc, (uc + 1) % 7};
                for (int k = 0; k < P3B; ++k) {
                    int tmp = k, vb = 0;
                    for (int i = 0; i < D - 1; ++i) { int nc = (cb[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; vb = vb * 7 + nc; }
                    for (int j = 0; j < 3; ++j) blocked[vb * 7 + cs[j]] = 1;
                }
                if (fc_mode == 1) for (int c = 0; c < 7; ++c) blocked[ub * 7 + c] = 1;
            }
        }
        h_build(S, D, N, fc_mode, fcnt_stride, allowed,
                &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                (fcnt_stride > 0) ? &h_fcnt[(size_t)b * fcnt_stride] : nullptr,
                &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b]);
        h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    uint16_t *d_st; uint8_t *d_tb, *d_fcnt; int *d_slist, *d_sz, *d_edges, *d_best_sz, *d_best_verts; uint64_t *d_rng;
    size_t vram = (size_t)B * (N * 3 + fcnt_stride + MAX_SLIST * 8 + 64);
    printf("  Allocating %.2f MiB VRAM...\n", vram / (1024.0 * 1024.0));
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * N * sizeof(uint16_t)));
    CHECK_CUDA(cudaMalloc(&d_tb, (size_t)B * N * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_fcnt, (size_t)B * std::max(1, fcnt_stride) * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_edges, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_verts, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));

    auto upload_all = [&]() {
        CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N * sizeof(uint16_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N * sizeof(uint8_t), cudaMemcpyHostToDevice));
        if (fcnt_stride > 0) CHECK_CUDA(cudaMemcpy(d_fcnt, h_fcnt.data(), (size_t)B * fcnt_stride * sizeof(uint8_t), cudaMemcpyHostToDevice));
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
    std::vector<int> global_best_S;
    auto t0 = std::chrono::steady_clock::now();

    std::vector<uint16_t> trans_hist(N, 0);
    std::vector<int> touched; touched.reserve(65536);

    for (int rd = 0; rd < rounds; ++rd) {
        if (D == 6) {
            c7_cavity_superfluid_kernel<6, 117649, 16807, MAX_SLIST_6><<<B, THREADS>>>(
                B, fc_mode, fcnt_stride, scan_div, d_st, d_tb, d_fcnt, d_slist,
                d_sz, d_edges, d_best_sz, d_best_verts, d_rng, steps, target_sz);
        } else {
            c7_cavity_superfluid_kernel<7, 823543, 117649, MAX_SLIST_7><<<B, THREADS>>>(
                B, fc_mode, fcnt_stride, scan_div, d_st, d_tb, d_fcnt, d_slist,
                d_sz, d_edges, d_best_sz, d_best_verts, d_rng, steps, target_sz);
        }
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_verts.data(), d_best_verts, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_rng.data(), d_rng, B * sizeof(uint64_t), cudaMemcpyDeviceToHost));

        std::vector<int> order(B); for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int c){ return h_best_sz[a] > h_best_sz[c]; });
        int rd_best = h_best_sz[order[0]];
        int hits = 0; for (int b = 0; b < B; ++b) if (h_best_sz[b] == rd_best) hits++;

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
                if (diff < 10) { dup = true; break; }
            }
            if (!dup) { elite_pool.push_back(S); elite_bits.push_back(bits); elite_sz.push_back(sz); }
        }
        if (elite_pool.size() > 40) {
            std::vector<size_t> eo(elite_pool.size()); for (size_t i = 0; i < eo.size(); ++i) eo[i] = i;
            std::sort(eo.begin(), eo.end(), [&](size_t a, size_t c){ return elite_sz[a] > elite_sz[c]; });
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int> ns;
            for (size_t i = 0; i < 40; ++i) { np.push_back(elite_pool[eo[i]]); nb.push_back(elite_bits[eo[i]]); ns.push_back(elite_sz[eo[i]]); }
            elite_pool.swap(np); elite_bits.swap(nb); elite_sz.swap(ns);
        }

        if (rd_best > global_best_sz) {
            int b0 = order[0];
            std::vector<int> cand(h_best_verts.begin() + (size_t)b0 * MAX_SLIST,
                                  h_best_verts.begin() + (size_t)b0 * MAX_SLIST + rd_best);
            int conf = h_verify(cand, D, N, fc_mode, allowed);
            if (conf != 0) { fprintf(stderr, "CRITICAL: verify code=%d!\n", conf); return 2; }
            global_best_sz = rd_best; global_best_S = cand;
            if (!out_path.empty()) save_txt_d(out_path, cand, D);
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("[rd %2d/%2d | %6.2fs] best=|S|=%d hits=%d elites=%zu\n",
               rd + 1, rounds, dt, global_best_sz, hits, elite_pool.size());
        fflush(stdout);
        if (global_best_sz >= target_sz) { printf("TARGET REACHED (%d >= %d)!\n", global_best_sz, target_sz); break; }

        // Between-round Aut/Translation-Aligned XOR+POPCOUNT Crossover on bottom 40% of blocks!
        if (rd + 1 < rounds && elite_pool.size() >= 2) {
            CHECK_CUDA(cudaMemcpy(h_st.data(), d_st, (size_t)B * N * sizeof(uint16_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_tb.data(), d_tb, (size_t)B * N * sizeof(uint8_t), cudaMemcpyDeviceToHost));
            if (fcnt_stride > 0) CHECK_CUDA(cudaMemcpy(h_fcnt.data(), d_fcnt, (size_t)B * fcnt_stride * sizeof(uint8_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_slist.data(), d_slist, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_sz.data(), d_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_edges.data(), d_edges, B * sizeof(int), cudaMemcpyDeviceToHost));

            std::vector<uint8_t> occ(N, 0);
            std::vector<uint8_t> fc_tmp(std::max(1, fcnt_stride), 0);
            int P3B = (D == 6) ? 243 : 729;
            int cut = (B * 3) / 5;
            for (int k = cut; k < B; ++k) {
                int b = order[k];
                size_t p1 = hrng_next(hrng) % std::min<size_t>(elite_pool.size(), 10);
                size_t p2 = hrng_next(hrng) % elite_pool.size();
                if (p2 == p1) p2 = (p1 + 1) % elite_pool.size();

                const auto& A = elite_pool[p1];
                std::vector<int> Bset = elite_pool[p2];

                // When unconstrained (no static mask), align Bset to A under exact Z_7^D translation
                // (+ optional random B_D signed coord perm on half of crosses when fc_mode == 0)!
                if (!has_mask) {
                    if (fc_mode == 0 && (hrng_next(hrng) & 1)) {
                        int perm[7], sgn[7];
                        for (int i = 0; i < D; ++i) { perm[i] = i; sgn[i] = (hrng_next(hrng) & 1) ? 1 : -1; }
                        for (int i = D - 1; i > 0; --i) std::swap(perm[i], perm[hrng_next(hrng) % (i + 1)]);
                        for (int& u : Bset) {
                            int c[7], nc[7]; h_dec(u, D, c);
                            for (int i = 0; i < D; ++i) nc[i] = ((sgn[i] * c[perm[i]]) % 7 + 7) % 7;
                            u = h_enc(nc, D);
                        }
                    }
                    // Fast Z_7^D translation alignment histogram (subsample 180 anchors at d=7, 360 at d=6 -> <0.5ms!)
                    touched.clear();
                    int stepA = std::max(1, (int)A.size() / ((D == 6) ? 360 : 180));
                    int stepB = std::max(1, (int)Bset.size() / ((D == 6) ? 360 : 180));
                    for (size_t ia = 0; ia < A.size(); ia += stepA) {
                        int ca[7]; h_dec(A[ia], D, ca);
                        for (size_t ib = 0; ib < Bset.size(); ib += stepB) {
                            int cb[7], dt[7]; h_dec(Bset[ib], D, cb);
                            for (int i = 0; i < D; ++i) dt[i] = (ca[i] - cb[i] + 7) % 7;
                            int te = h_enc(dt, D);
                            if (trans_hist[te] == 0) touched.push_back(te);
                            if (trans_hist[te] < 65000) trans_hist[te]++;
                        }
                    }
                    int bt = 0, bov = -1;
                    for (int te : touched) {
                        int ov = (int)trans_hist[te];
                        if (ov > bov) { bov = ov; bt = te; }
                        trans_hist[te] = 0;
                    }
                    if (bt != 0) {
                        int sh[7]; h_dec(bt, D, sh);
                        for (int& u : Bset) {
                            int c[7], nc[7]; h_dec(u, D, c);
                            for (int i = 0; i < D; ++i) nc[i] = (c[i] + sh[i]) % 7;
                            u = h_enc(nc, D);
                        }
                    }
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
                for (int u : child) {
                    occ[u] = 1;
                    if (fc_mode > 0) fc_tmp[u / 7]++;
                }
                for (int u : symdiff) {
                    if (fc_mode > 0 && fc_tmp[u / 7] >= fc_mode) continue;
                    int ub = u / 7, uc = u % 7, cb[7]; h_dec(ub, D - 1, cb);
                    int cs[3] = {(uc + 6) % 7, uc, (uc + 1) % 7};
                    bool adj = false;
                    for (int kk = 0; kk < P3B && !adj; ++kk) {
                        int tmp = kk, vb = 0;
                        for (int i = 0; i < D - 1; ++i) { int nc = (cb[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; vb = vb * 7 + nc; }
                        for (int j = 0; j < 3; ++j) if (occ[vb * 7 + cs[j]]) { adj = true; break; }
                    }
                    if (!adj) {
                        child.push_back(u); occ[u] = 1;
                        if (fc_mode > 0) fc_tmp[u / 7]++;
                    }
                }
                for (int u : child) { occ[u] = 0; if (fc_mode > 0) fc_tmp[u / 7] = 0; }
                int kick = 2 + (int)(hrng_next(hrng) & 15);
                for (int dk = 0; dk < kick && child.size() > 32; ++dk) {
                    size_t p = hrng_next(hrng) % child.size(); child[p] = child.back(); child.pop_back();
                }
                h_build(child, D, N, fc_mode, fcnt_stride, allowed,
                        &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                        (fcnt_stride > 0) ? &h_fcnt[(size_t)b * fcnt_stride] : nullptr,
                        &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b]);
            }
            upload_all();
        }
    }

    printf("[DONE] D=%d fc=%d active=%d FINAL best=|S|=%d (0 conflicts verified)\n",
           D, fc_mode, active_cnt, global_best_sz);
    cudaFree(d_st); cudaFree(d_tb); cudaFree(d_fcnt); cudaFree(d_slist);
    cudaFree(d_sz); cudaFree(d_edges); cudaFree(d_best_sz); cudaFree(d_best_verts); cudaFree(d_rng);
    return 0;
}
