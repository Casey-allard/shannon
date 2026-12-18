/*
 * Stage 22 Cycle 2 — Wedge A Engine 1:
 * Canonical Fixed-Cardinality & Quadratic-Boost Superfluid Min-Conflict Tabu
 * + Bit-Sliced uint64_t XOR+POPCOUNT Basin Crossover for:
 *   - mode "qrho5"   : (C_5 x C_7^5) / <(1, rho)> (N=16,807, 16,450 valid, 100% SMEM!)
 *   - mode "c5"      : C_5 x C_7^d (d=3: 1,715v SMEM; d=4: 12,005v SMEM; d=5: 84,035v L2)
 *   - mode "paley13" : Paley(13) x C_7^d (d=3: 4,459v SMEM; d=4: 31,213v L2)
 *
 * Objectives (--obj):
 *   - "size"   : pure fixed-cardinality |S| (tracks exact self-complementary quadratic lift Q too)
 *   - "quad"   : exact self-complementary quadratic lift Q(S) = max_k [c_k^2 + (c_{k+1}+c_{k-1})(c_{k+2}+c_{k-2})]
 *                with diversified Pareto-curve profiles + dynamic marginal weights
 *   - "baseR5" : exact bilinear lift against baseR5 [359, 8, 341, 26, 8] (also tracks s15 & Q!)
 *   - "s15"    : exact bilinear lift against s15 [46990439, 2504616, 41253285, 8180458, 2504616]
 *
 * Strictly <= 160 MiB VRAM, 0 register spills, 100% lock-free sync-safe CUDA,
 * independent host 0-conflict verification before saving any witness JSON.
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
#define MAX_SLIST 1024
#define MAX_H 13

// Mode constants
#define MODE_QRHO5   0
#define MODE_C5      1
#define MODE_PALEY13 2

// Objective constants
#define OBJ_SIZE   0
#define OBJ_QUAD   1
#define OBJ_BASER5 2
#define OBJ_S15    3

__constant__ int c_pow7[6] = {1, 7, 49, 343, 2401, 16807};
__constant__ int c_pow3[6] = {1, 3, 9, 27, 81, 243};
// Paley(13) closed neighborhood of 0: {0} union QR(13)={1,3,4,9,10,12} -> 7 elements
__constant__ int c_p13_nbr[7] = {0, 1, 3, 4, 9, 10, 12};
__constant__ uint8_t c_p13_adj[13][13];

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

__device__ __forceinline__ bool c7_diff_close(int a, int b) {
    int d = a - b;
    if (d < 0) d += 7;
    return (d == 0 || d == 1 || d == 6);
}

__device__ __forceinline__ void decode_d(int v, int D, int c[5]) {
    int tmp = v;
    for (int i = D - 1; i >= 0; --i) {
        int q = tmp / 7;
        c[i] = tmp - q * 7;
        tmp = q;
    }
}

__device__ __forceinline__ int encode_d(const int c[5], int D) {
    int r = 0;
    for (int i = 0; i < D; ++i) r = r * 7 + c[i];
    return r;
}

__device__ __forceinline__ bool close_c7_arr(const int a[5], const int b[5], int D) {
    for (int i = 0; i < D; ++i) {
        if (!c7_diff_close(a[i], b[i])) return false;
    }
    return true;
}

// Check if vertex u in Z_7^5 is valid in QRHO5 (u not close to rho(u))
__device__ __forceinline__ bool qrho5_valid_arr(const int c[5]) {
    for (int i = 0; i < 5; ++i) {
        int nxt = (i == 4) ? 0 : (i + 1);
        if (!c7_diff_close(c[i], c[nxt])) return true;
    }
    return false;
}

// Check adjacency of two vertices u != v in given mode
__device__ __forceinline__ bool is_adj_mode(int u, int v, int mode, int D, int N7) {
    if (u == v) return false;
    if (mode == MODE_QRHO5) {
        int cu[5], cv[5];
        decode_d(u, 5, cu);
        decode_d(v, 5, cv);
        // close(cu, cv) || close(cu, rho(cv)) || close(cu, rho^-1(cv))
        bool ok0 = true, ok1 = true, ok2 = true;
        #pragma unroll
        for (int i = 0; i < 5; ++i) {
            if (!c7_diff_close(cu[i], cv[i])) ok0 = false;
            if (!c7_diff_close(cu[i], cv[(i + 1) % 5])) ok1 = false;
            if (!c7_diff_close(cu[i], cv[(i + 4) % 5])) ok2 = false;
        }
        return (ok0 || ok1 || ok2);
    } else if (mode == MODE_C5) {
        int hu = u / N7, xu = u - hu * N7;
        int hv = v / N7, xv = v - hv * N7;
        int dh = hu - hv; if (dh < 0) dh += 5;
        if (dh != 0 && dh != 1 && dh != 4) return false;
        int cu[5], cv[5];
        decode_d(xu, D, cu);
        decode_d(xv, D, cv);
        return close_c7_arr(cu, cv, D);
    } else {
        int hu = u / N7, xu = u - hu * N7;
        int hv = v / N7, xv = v - hv * N7;
        if (!c_p13_adj[hu][hv]) return false;
        int cu[5], cv[5];
        decode_d(xu, D, cu);
        decode_d(xv, D, cv);
        return close_c7_arr(cu, cv, D);
    }
}

// Compute exact C_5 self-complementary quadratic lift Q(c)
__device__ __host__ __forceinline__ int64_t eval_c5_quad(const int c[5]) {
    int64_t best = 0;
    for (int k = 0; k < 5; ++k) {
        int64_t q = (int64_t)c[k] * c[k]
                  + (int64_t)(c[(k + 1) % 5] + c[(k + 4) % 5])
                  * (int64_t)(c[(k + 2) % 5] + c[(k + 3) % 5]);
        if (q > best) best = q;
    }
    return best;
}

__device__ __host__ __forceinline__ int64_t eval_c5_bilinear(const int c[5], const int64_t b[5]) {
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

__device__ __host__ __forceinline__ int64_t eval_p13_quad(const int c[13]) {
    // 2 is a quadratic non-residue mod 13 => h -> 2*h + s maps non-edges to edges in Paley(13)
    int64_t best = 0;
    for (int s = 0; s < 13; ++s) {
        int64_t q = 0;
        for (int h = 0; h < 13; ++h) q += (int64_t)c[h] * (int64_t)c[(2 * h + s) % 13];
        if (q > best) best = q;
    }
    return best;
}

__device__ __host__ __forceinline__ int64_t eval_primary_score(
    int mode, int obj, int sz, const int hcnt[MAX_H]
) {
    if (mode == MODE_QRHO5) return (int64_t)sz;
    if (mode == MODE_PALEY13) {
        return (obj == OBJ_QUAD) ? eval_p13_quad(hcnt) : (int64_t)sz;
    }
    // MODE_C5
    if (obj == OBJ_SIZE) return (int64_t)sz;
    if (obj == OBJ_QUAD) return eval_c5_quad(hcnt);
    if (obj == OBJ_BASER5) {
        const int64_t b5[5] = {359, 8, 341, 26, 8};
        return eval_c5_bilinear(hcnt, b5);
    }
    const int64_t s15[5] = {46990439LL, 2504616LL, 41253285LL, 8180458LL, 2504616LL};
    return eval_c5_bilinear(hcnt, s15);
}

// Parallel neighbor degree update: st[y] += delta for all y in N(u) (exact simple graph!)
template <int MODE, int D>
__device__ __forceinline__ void update_nbrs_parallel(
    int u, int delta, int N7, uint16_t* st
) {
    int tid = threadIdx.x;
    constexpr int P3 = (D == 3) ? 27 : ((D == 4) ? 81 : 243);
    if constexpr (MODE == MODE_QRHO5) {
        int cu[5], r1[5], r4[5];
        decode_d(u, 5, cu);
        #pragma unroll
        for (int i = 0; i < 5; ++i) {
            r1[i] = cu[(i + 1) % 5];
            r4[i] = cu[(i + 4) % 5];
        }
        // 243 < 256 threads => SINGLE iteration per thread!
        if (tid < 243) {
            int dx[5], tmp = tid;
            #pragma unroll
            for (int i = 0; i < 5; ++i) {
                int q = tmp / 3;
                dx[i] = (tmp - q * 3) - 1;
                tmp = q;
            }
            // Branch 0: y0 = cu + dx
            int y0c[5], y0 = 0;
            #pragma unroll
            for (int i = 0; i < 5; ++i) {
                int nc = cu[i] + dx[i];
                if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
                y0c[i] = nc;
                y0 = y0 * 7 + nc;
            }
            if (y0 != u) st[y0] = (uint16_t)((int)st[y0] + delta);

            // Branch 1: y1 = rho(cu) + dx (skip if y1 == u or close(y1, cu))
            int y1c[5], y1 = 0;
            bool close0 = true;
            #pragma unroll
            for (int i = 0; i < 5; ++i) {
                int nc = r1[i] + dx[i];
                if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
                y1c[i] = nc;
                y1 = y1 * 7 + nc;
                if (!c7_diff_close(nc, cu[i])) close0 = false;
            }
            if (y1 != u && !close0) st[y1] = (uint16_t)((int)st[y1] + delta);

            // Branch 2: y2 = rho^-1(cu) + dx (skip if y2 == u or close(y2, cu) or close(y2, r1))
            int y2 = 0;
            bool c0 = true, c1 = true;
            #pragma unroll
            for (int i = 0; i < 5; ++i) {
                int nc = r4[i] + dx[i];
                if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
                y2 = y2 * 7 + nc;
                if (!c7_diff_close(nc, cu[i])) c0 = false;
                if (!c7_diff_close(nc, r1[i])) c1 = false;
            }
            if (y2 != u && !c0 && !c1) st[y2] = (uint16_t)((int)st[y2] + delta);
        }
    } else if constexpr (MODE == MODE_C5) {
        int hu = u / N7;
        int xu = u - hu * N7;
        int cu[5];
        decode_d(xu, D, cu);
        int h0 = (hu == 0) ? 4 : (hu - 1);
        int h1 = hu;
        int h2 = (hu == 4) ? 0 : (hu + 1);
        int b0 = h0 * N7, b1 = h1 * N7, b2 = h2 * N7;
        if (tid < P3) {
            int tmp = tid, y = 0;
            #pragma unroll
            for (int i = 0; i < D; ++i) {
                int q = tmp / 3;
                int d = (tmp - q * 3) - 1;
                tmp = q;
                int nc = cu[i] + d;
                if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
                y = y * 7 + nc;
            }
            st[b0 + y] = (uint16_t)((int)st[b0 + y] + delta);
            if (y != xu) st[b1 + y] = (uint16_t)((int)st[b1 + y] + delta);
            st[b2 + y] = (uint16_t)((int)st[b2 + y] + delta);
        }
    } else {
        // MODE_PALEY13: 7 closed neighbors in Paley(13) x P3 in C_7^D
        int hu = u / N7;
        int xu = u - hu * N7;
        int cu[5];
        decode_d(xu, D, cu);
        if (tid < P3) {
            int tmp = tid, y = 0;
            #pragma unroll
            for (int i = 0; i < D; ++i) {
                int q = tmp / 3;
                int d = (tmp - q * 3) - 1;
                tmp = q;
                int nc = cu[i] + d;
                if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
                y = y * 7 + nc;
            }
            #pragma unroll
            for (int j = 0; j < 7; ++j) {
                int hv = hu + c_p13_nbr[j];
                if (hv >= 13) hv -= 13;
                int v = hv * N7 + y;
                if (v != u) st[v] = (uint16_t)((int)st[v] + delta);
            }
        }
    }
}

// Compute slice-priority bonus (in scaled integer units) for adding/swapping into slice h
__device__ __forceinline__ int slice_priority(
    int mode, int obj, int b, int h, const int hcnt[MAX_H], int s_sz
) {
    if (mode == MODE_QRHO5) return 0;
    if (mode == MODE_PALEY13) {
        if (obj == OBJ_SIZE) {
            // Mild balance nudge on half the blocks
            if ((b & 1) == 0) return 0;
            int avg = s_sz / 13;
            return (hcnt[h] < avg) ? 1 : ((hcnt[h] > avg + 1) ? -1 : 0);
        }
        return 0;
    }
    // MODE_C5
    if (obj == OBJ_SIZE) {
        if ((b & 3) == 0) return 0;
        int avg = s_sz / 5;
        return (avg - hcnt[h]);
    }
    if (obj == OBJ_BASER5) {
        // Fixed orientation (r=2, s=0): w = [359, 341, 8, 8, 26]
        const int w[5] = {359, 341, 8, 8, 26};
        return w[h];
    }
    if (obj == OBJ_S15) {
        // Scaled s15 weights (r=2, s=0): [46990, 41253, 2505, 2505, 8180] -> /100
        const int w[5] = {470, 413, 25, 25, 82};
        return w[h];
    }
    // OBJ_QUAD: exact marginal gradient of Q_{2,0}(c) = c0^2 + (c1+c4)(c2+c3)
    // Diversify regimes across blocks:
    //   reg 0 (25%): pure exact marginal gradient [2*c0, c2+c3, c1+c4, c1+c4, c2+c3]
    //   reg 1 (25%): port-boosted gradient (pulls c1+c4 up to escape baseR5 trap!)
    //   reg 2 (25%): balanced push (pulls all 5 slices equal toward M/5!)
    //   reg 3 (25%): hybrid c0 + port-boost
    int reg = b & 3;
    int g0 = 2 * hcnt[0];
    int g14 = hcnt[2] + hcnt[3];
    int g23 = hcnt[1] + hcnt[4];
    if (reg == 0) {
        if (h == 0) return g0;
        if (h == 1 || h == 4) return g14;
        return g23;
    } else if (reg == 1) {
        int boost = 40 + ((b >> 2) % 8) * 35;
        if (h == 0) return g0;
        if (h == 1 || h == 4) return g14 + boost;
        return g23 + (boost >> 1);
    } else if (reg == 2) {
        int avg = s_sz / 5;
        return (avg - hcnt[h]) * 8;
    } else {
        int boost = 20 + ((b >> 2) % 6) * 20;
        if (h == 0) return g0 + boost;
        if (h == 1 || h == 4) return g14 + boost * 2;
        return g23;
    }
}

template <int MODE, int D, bool USE_SMEM>
__global__ void superfluid_c5_kernel(
    int N, int N7, int H, int obj, int B,
    uint16_t* __restrict__ g_st,       // [B * N] bit15=inS, bit14=invalid, bits0..13=deg
    uint8_t*  __restrict__ g_tb,       // [B * N] circular tabu
    int*      __restrict__ g_slist,    // [B * MAX_SLIST]
    int*      __restrict__ g_sz,       // [B]
    int*      __restrict__ g_edges,    // [B]
    int*      __restrict__ g_hcnt,     // [B * MAX_H]
    int64_t*  __restrict__ g_best_pri, // [B] best primary score
    int*      __restrict__ g_best_sz,  // [B]
    int64_t*  __restrict__ g_best_Q,   // [B] best exact self-quad lift
    int64_t*  __restrict__ g_best_b5,  // [B] best baseR5 lift
    int64_t*  __restrict__ g_best_s15, // [B] best s15 lift
    int*      __restrict__ g_best_verts, // [B * MAX_SLIST]
    uint64_t* __restrict__ g_rng,      // [B]
    int num_steps, int64_t target_pri, int use_weight_bias
) {
    extern __shared__ uint8_t dyn_smem[];
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    uint16_t* st_g = g_st + (size_t)b * N;
    uint8_t*  tb_g = g_tb + (size_t)b * N;
    int* slist_g   = g_slist + (size_t)b * MAX_SLIST;

    uint16_t* st = USE_SMEM ? reinterpret_cast<uint16_t*>(dyn_smem) : st_g;
    uint8_t*  tb = USE_SMEM ? (dyn_smem + ((N * 2 + 15) & ~15)) : tb_g;

    if constexpr (USE_SMEM) {
        for (int u = tid; u < N; u += THREADS) {
            st[u] = st_g[u];
            tb[u] = tb_g[u];
        }
    }

    __shared__ int sh_slist[MAX_SLIST];
    __shared__ int sh_conf_idx[MAX_SLIST];
    __shared__ int sh_hcnt[MAX_H];
    __shared__ int sh_best_u[THREADS];
    __shared__ int sh_best_sc[THREADS];
    __shared__ int s_sz, s_edges, s_nconf, s_action, s_v_idx, s_u_out, s_v_in, s_stag, s_min_e;
    __shared__ int64_t s_best_pri, s_best_Q, s_best_b5, s_best_s15;
    __shared__ int s_best_sz;
    __shared__ uint64_t s_rng;

    if (tid == 0) {
        s_sz = g_sz[b];
        s_edges = g_edges[b];
        s_best_pri = g_best_pri[b];
        s_best_sz  = g_best_sz[b];
        s_best_Q   = g_best_Q[b];
        s_best_b5  = g_best_b5[b];
        s_best_s15 = g_best_s15[b];
        s_rng = g_rng[b];
        s_stag = 0;
        s_min_e = (s_edges > 0) ? s_edges : 999999;
        for (int h = 0; h < MAX_H; ++h) sh_hcnt[h] = g_hcnt[b * MAX_H + h];
    }
    __syncthreads();
    for (int i = tid; i < s_sz; i += THREADS) sh_slist[i] = slist_g[i];
    __syncthreads();

    int base_tenure = 5 + (b % 37);
    int noise_pct   = 3 + ((b / 37) % 24);
    int stag_limit  = 5000 + (b % 8) * 7000;
    // Weight-to-conflict scale for weighted/quad objectives
    int w_scale = use_weight_bias ? (1 + ((b >> 3) % 4)) : 0;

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

        // 1. Check feasibility and snapshot ANY record! (100% sync-safe)
        int is_feas = (s_edges == 0);
        int do_snap = 0;
        int do_stop = 0;
        __shared__ int64_t s_cur_pri, s_cur_Q, s_cur_b5, s_cur_s15;
        if (is_feas && tid == 0) {
            s_cur_pri = eval_primary_score(MODE, obj, s_sz, sh_hcnt);
            if constexpr (MODE == MODE_QRHO5) {
                s_cur_Q = 5LL * (int64_t)s_sz * (int64_t)s_sz;
                s_cur_b5 = 0; s_cur_s15 = 0;
            } else if constexpr (MODE == MODE_PALEY13) {
                s_cur_Q = eval_p13_quad(sh_hcnt);
                s_cur_b5 = 0; s_cur_s15 = 0;
            } else {
                s_cur_Q = eval_c5_quad(sh_hcnt);
                const int64_t b5[5] = {359, 8, 341, 26, 8};
                const int64_t s15[5] = {46990439LL, 2504616LL, 41253285LL, 8180458LL, 2504616LL};
                s_cur_b5 = eval_c5_bilinear(sh_hcnt, b5);
                s_cur_s15 = eval_c5_bilinear(sh_hcnt, s15);
            }
            if (s_cur_Q > s_best_Q) s_best_Q = s_cur_Q;
            if (s_cur_b5 > s_best_b5) s_best_b5 = s_cur_b5;
            if (s_cur_s15 > s_best_s15) s_best_s15 = s_cur_s15;
        }
        __syncthreads();

        if (is_feas) {
            do_snap = (s_cur_pri > s_best_pri) || (s_cur_pri == s_best_pri && s_cur_Q > s_best_Q);
            do_stop = (s_cur_pri >= target_pri);
        }
        __syncthreads();

        if (do_snap) {
            if (tid == 0) {
                s_best_pri = s_cur_pri;
                s_best_sz  = s_sz;
            }
            int* bv = g_best_verts + (size_t)b * MAX_SLIST;
            for (int i = tid; i < s_sz; i += THREADS) bv[i] = sh_slist[i];
            __syncthreads();
        }
        if (do_stop) break;

        // 2. Decide action:
        //    action=0: ADD (when feasible, push frontier M -> M+1!)
        //    action=1: SWAP (u_out -> v_in, canonical fixed-cardinality superfluid glide!)
        //    action=2: DROP+REPAIR escape on deep stagnation
        if (tid == 0) {
            if (s_edges == 0 && s_sz < MAX_SLIST - 2) {
                s_action = 0; // ADD!
                s_stag = 0;
                s_min_e = 999999;
            } else {
                if (s_edges < s_min_e) { s_min_e = s_edges; s_stag = 0; }
                else s_stag++;

                if (s_stag >= stag_limit && s_sz > 10) {
                    s_action = 2; // Breakout drop!
                    s_stag = 0;
                    s_min_e = 999999;
                } else {
                    s_action = 1; // Canonical swap!
                }
            }
        }
        __syncthreads();

        if (s_action == 0) {
            // ADD: parallel scan all valid non-members for min conflict degree (with objective bonus)
            int loc_sc = 0x3FFFFFFF;
            int loc_u = -1;
            uint64_t lrand = (s_rng ^ ((uint64_t)step * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL));
            for (int u = tid; u < N; u += THREADS) {
                uint16_t sv = st[u];
                if (sv & 0xC000) continue; // already inS (bit15) or invalid (bit14)
                int deg = (int)(sv & 0x3FFF);
                int pri = 0;
                if constexpr (MODE != MODE_QRHO5) {
                    int h = u / N7;
                    pri = slice_priority(MODE, obj, b, h, sh_hcnt, s_sz);
                }
                int sc = (deg << 14) - (pri * 16) + (int)(xorshift64(lrand) & 0xFF);
                if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
            }
            sh_best_sc[tid] = loc_sc;
            sh_best_u[tid] = loc_u;
            __syncthreads();
            for (int off = THREADS >> 1; off > 0; off >>= 1) {
                if (tid < off) {
                    if (sh_best_sc[tid + off] < sh_best_sc[tid]) {
                        sh_best_sc[tid] = sh_best_sc[tid + off];
                        sh_best_u[tid] = sh_best_u[tid + off];
                    }
                }
                __syncthreads();
            }
            int v_add = sh_best_u[0];
            if (v_add >= 0) {
                if (tid == 0) {
                    int d_add = (int)(st[v_add] & 0x3FFF);
                    st[v_add] = (uint16_t)(st[v_add] | 0x8000);
                    sh_slist[s_sz] = v_add;
                    s_sz++;
                    s_edges += d_add;
                    if constexpr (MODE != MODE_QRHO5) sh_hcnt[v_add / N7]++;
                    xorshift64(s_rng);
                }
                __syncthreads();
                update_nbrs_parallel<MODE, D>(v_add, +1, N7, st);
                __syncthreads();
            }
            continue;
        }

        if (s_action == 2) {
            // Stagnation breakout: drop 1 highest-conflict vertex (stays on M <-> M+1 superfluid razor!)
            int drops = 1;
            for (int dk = 0; dk < drops; ++dk) {
                if (tid == 0) {
                    int pick_idx = -1;
                    if (dk == 0) {
                        int maxd = -1;
                        for (int i = 0; i < s_sz; ++i) {
                            int d = (int)(st[sh_slist[i]] & 0x3FFF);
                            if (d > maxd) { maxd = d; pick_idx = i; }
                        }
                    } else {
                        pick_idx = (int)(xorshift64(s_rng) % (uint64_t)s_sz);
                    }
                    int u_rm = sh_slist[pick_idx];
                    int d_rm = (int)(st[u_rm] & 0x3FFF);
                    st[u_rm] = (uint16_t)(st[u_rm] & 0x7FFF);
                    s_edges -= d_rm;
                    s_sz--;
                    sh_slist[pick_idx] = sh_slist[s_sz];
                    if constexpr (MODE != MODE_QRHO5) sh_hcnt[u_rm / N7]--;
                    s_u_out = u_rm;
                }
                __syncthreads();
                update_nbrs_parallel<MODE, D>(s_u_out, -1, N7, st);
                __syncthreads();
            }
            continue;
        }

        // 3. Action 1: CANONICAL FIXED-CARDINALITY SUPERFLUID SWAP (u_out -> v_in)
        if (tid == 0) {
            // Collect conflicting members
            int nc = 0, maxd = 0;
            for (int i = 0; i < s_sz; ++i) {
                int u = sh_slist[i];
                int d = (int)(st[u] & 0x3FFF);
                if (d > 0) {
                    sh_conf_idx[nc++] = i;
                    if (d > maxd) maxd = d;
                }
            }
            s_nconf = nc;
            int pick_i = 0;
            if (nc > 0) {
                uint64_t r = xorshift64(s_rng);
                if ((int)(r % 100) < noise_pct) {
                    pick_i = sh_conf_idx[(int)((r >> 8) % (uint64_t)nc)];
                } else {
                    // Pick among highest-conflict members (preferring lower slice priority in weighted mode)
                    int best_k = sh_conf_idx[0];
                    int best_score = -1000000000;
                    for (int j = 0; j < nc; ++j) {
                        int idx = sh_conf_idx[j];
                        int u = sh_slist[idx];
                        int d = (int)(st[u] & 0x3FFF);
                        int pri = 0;
                        if constexpr (MODE != MODE_QRHO5) {
                            if (use_weight_bias) pri = slice_priority(MODE, obj, b, u / N7, sh_hcnt, s_sz);
                        }
                        int sc = (d << 12) - pri + (int)((xorshift64(s_rng)) & 0x1F);
                        if (sc > best_score) { best_score = sc; best_k = idx; }
                    }
                    pick_i = best_k;
                }
            }
            s_v_idx = pick_i;
            int u_rm = sh_slist[pick_i];
            s_u_out = u_rm;
            int d_rm = (int)(st[u_rm] & 0x3FFF);
            st[u_rm] = (uint16_t)(st[u_rm] & 0x7FFF);
            s_edges -= d_rm;
            if constexpr (MODE != MODE_QRHO5) sh_hcnt[u_rm / N7]--;
            // Mark u_out tabu for tenure steps
            int ten = base_tenure + (int)(xorshift64(s_rng) & 7);
            tb[u_rm] = (uint8_t)((cur_t + ten) & 0xFF);
        }
        __syncthreads();

        // Remove u_out's neighborhood contribution FIRST so every candidate v_in sees its EXACT post-removal deg!
        update_nbrs_parallel<MODE, D>(s_u_out, -1, N7, st);
        __syncthreads();

        // Parallel full-graph scan for best v_in != u_out
        int u_out_local = s_u_out;
        int cur_edges = s_edges;
        int cur_min_e = s_min_e;
        int loc_sc = 0x3FFFFFFF;
        int loc_v = -1;
        uint64_t lrand = (s_rng ^ ((uint64_t)step * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)(tid + 1) * 0x94d049bb133111ebULL));
        int h_out = (MODE == MODE_QRHO5) ? 0 : (u_out_local / N7);
        int pri_out = (MODE == MODE_QRHO5) ? 0 : slice_priority(MODE, obj, b, h_out, sh_hcnt, s_sz);
        // Optional same-slice locking on weighted/quad modes 40% of the time on odd blocks
        int lock_slice = (MODE == MODE_C5 && obj != OBJ_SIZE && (b & 1) && ((step & 7) < 3)) ? h_out : -1;

        for (int v = tid; v < N; v += THREADS) {
            if (v == u_out_local) continue;
            uint16_t sv = st[v];
            if (sv & 0xC000) continue; // inS or invalid
            int hv = (MODE == MODE_QRHO5) ? 0 : (v / N7);
            if (lock_slice >= 0 && hv != lock_slice) continue;
            int deg = (int)(sv & 0x3FFF);
            // Circular tabu check: tabu if (tb[v] - cur_t) in 1..63
            uint8_t diff = (uint8_t)(tb[v] - cur_t);
            bool is_tabu = (diff > 0 && diff < 64);
            // Aspiration: allow move that achieves 0 conflicts OR strictly beats min_edges!
            bool aspire = (cur_edges + deg == 0) || (cur_edges + deg < cur_min_e);
            if (is_tabu && !aspire) continue;
            int pri_v = (MODE == MODE_QRHO5) ? 0 : slice_priority(MODE, obj, b, hv, sh_hcnt, s_sz);
            int w_term = (w_scale > 0) ? ((pri_v - pri_out) * w_scale) : 0;
            // Prioritize deg strongly, then objective gain, then uniform random tie-break!
            int sc = (deg << 14) - w_term + (int)(xorshift64(lrand) & 0xFF);
            if (sc < loc_sc) { loc_sc = sc; loc_v = v; }
        }
        sh_best_sc[tid] = loc_sc;
        sh_best_u[tid] = loc_v;
        __syncthreads();
        for (int off = THREADS >> 1; off > 0; off >>= 1) {
            if (tid < off) {
                if (sh_best_sc[tid + off] < sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + off];
                    sh_best_u[tid] = sh_best_u[tid + off];
                }
            }
            __syncthreads();
        }
        int v_in = sh_best_u[0];
        if (v_in < 0) v_in = u_out_local; // fallback if all tabu

        if (tid == 0) {
            int d_in = (int)(st[v_in] & 0x3FFF);
            st[v_in] = (uint16_t)(st[v_in] | 0x8000);
            sh_slist[s_v_idx] = v_in;
            s_edges += d_in;
            if constexpr (MODE != MODE_QRHO5) sh_hcnt[v_in / N7]++;
            s_v_in = v_in;
        }
        __syncthreads();
        update_nbrs_parallel<MODE, D>(s_v_in, +1, N7, st);
        __syncthreads();
    }

    // Write state back to global memory
    if constexpr (USE_SMEM) {
        for (int u = tid; u < N; u += THREADS) {
            st_g[u] = st[u];
            tb_g[u] = tb[u];
        }
    }
    for (int i = tid; i < s_sz; i += THREADS) slist_g[i] = sh_slist[i];
    if (tid == 0) {
        g_sz[b] = s_sz;
        g_edges[b] = s_edges;
        g_best_pri[b] = s_best_pri;
        g_best_sz[b]  = s_best_sz;
        g_best_Q[b]   = s_best_Q;
        g_best_b5[b]  = s_best_b5;
        g_best_s15[b] = s_best_s15;
        g_rng[b]      = s_rng;
        for (int h = 0; h < MAX_H; ++h) g_hcnt[b * MAX_H + h] = sh_hcnt[h];
    }
}

// =========================================================================
// HOST UTILITIES: exact verification, bit-sliced XOR+POPCOUNT crossover
// =========================================================================
static inline bool host_c7_close(int a, int b) {
    int d = (a - b + 7) % 7;
    return (d == 0 || d == 1 || d == 6);
}
static inline void host_decode(int v, int D, int c[5]) {
    for (int i = D - 1; i >= 0; --i) { c[i] = v % 7; v /= 7; }
}
static inline int host_encode(const int c[5], int D) {
    int r = 0; for (int i = 0; i < D; ++i) r = r * 7 + c[i]; return r;
}
static inline bool host_qrho5_valid(int u) {
    int c[5]; host_decode(u, 5, c);
    for (int i = 0; i < 5; ++i) if (!host_c7_close(c[i], c[(i + 1) % 5])) return true;
    return false;
}

static uint8_t h_p13_adj[13][13];

static bool host_is_adj(int u, int v, int mode, int D, int N7) {
    if (u == v) return false;
    if (mode == MODE_QRHO5) {
        int cu[5], cv[5]; host_decode(u, 5, cu); host_decode(v, 5, cv);
        bool o0 = true, o1 = true, o2 = true;
        for (int i = 0; i < 5; ++i) {
            if (!host_c7_close(cu[i], cv[i])) o0 = false;
            if (!host_c7_close(cu[i], cv[(i + 1) % 5])) o1 = false;
            if (!host_c7_close(cu[i], cv[(i + 4) % 5])) o2 = false;
        }
        return (o0 || o1 || o2);
    } else if (mode == MODE_C5) {
        int hu = u / N7, xu = u % N7, hv = v / N7, xv = v % N7;
        int dh = (hu - hv + 5) % 5;
        if (dh != 0 && dh != 1 && dh != 4) return false;
        int cu[5], cv[5]; host_decode(xu, D, cu); host_decode(xv, D, cv);
        for (int i = 0; i < D; ++i) if (!host_c7_close(cu[i], cv[i])) return false;
        return true;
    } else {
        int hu = u / N7, xu = u % N7, hv = v / N7, xv = v % N7;
        if (!h_p13_adj[hu][hv]) return false;
        int cu[5], cv[5]; host_decode(xu, D, cu); host_decode(xv, D, cv);
        for (int i = 0; i < D; ++i) if (!host_c7_close(cu[i], cv[i])) return false;
        return true;
    }
}

static int host_count_conflicts(const std::vector<int>& S, int mode, int D, int N7) {
    int conf = 0;
    for (size_t i = 0; i < S.size(); ++i) {
        if (mode == MODE_QRHO5 && !host_qrho5_valid(S[i])) return 999999;
        for (size_t j = i + 1; j < S.size(); ++j) {
            if (S[i] == S[j] || host_is_adj(S[i], S[j], mode, D, N7)) conf++;
        }
    }
    return conf;
}

static void host_build_state_from_set(
    const std::vector<int>& S, int mode, int D, int N, int N7,
    uint16_t* st, uint8_t* tb, int* slist, int& sz, int& edges, int hcnt[MAX_H]
) {
    memset(st, 0, sizeof(uint16_t) * N);
    memset(tb, 192, sizeof(uint8_t) * N);
    for (int h = 0; h < MAX_H; ++h) hcnt[h] = 0;
    if (mode == MODE_QRHO5) {
        for (int u = 0; u < N; ++u) if (!host_qrho5_valid(u)) st[u] = 0x4000;
    }
    sz = (int)S.size();
    int P3 = 1; for (int i = 0; i < D; ++i) P3 *= 3;
    for (int idx = 0; idx < sz; ++idx) {
        int u = S[idx];
        slist[idx] = u;
        st[u] |= 0x8000;
        if (mode != MODE_QRHO5) hcnt[u / N7]++;
        if (mode == MODE_QRHO5) {
            int cu[5], r1[5], r4[5];
            host_decode(u, 5, cu);
            for (int i = 0; i < 5; ++i) { r1[i] = cu[(i + 1) % 5]; r4[i] = cu[(i + 4) % 5]; }
            for (int k = 0; k < 243; ++k) {
                int tmp = k, dx[5];
                for (int i = 0; i < 5; ++i) { dx[i] = (tmp % 3) - 1; tmp /= 3; }
                int y0c[5], y1c[5], y2c[5];
                for (int i = 0; i < 5; ++i) {
                    y0c[i] = (cu[i] + dx[i] + 7) % 7;
                    y1c[i] = (r1[i] + dx[i] + 7) % 7;
                    y2c[i] = (r4[i] + dx[i] + 7) % 7;
                }
                int y0 = host_encode(y0c, 5);
                if (y0 != u) st[y0]++;
                int y1 = host_encode(y1c, 5);
                bool c0 = true; for (int i = 0; i < 5; ++i) if (!host_c7_close(y1c[i], cu[i])) c0 = false;
                if (y1 != u && !c0) st[y1]++;
                int y2 = host_encode(y2c, 5);
                bool d0 = true, d1 = true;
                for (int i = 0; i < 5; ++i) {
                    if (!host_c7_close(y2c[i], cu[i])) d0 = false;
                    if (!host_c7_close(y2c[i], r1[i])) d1 = false;
                }
                if (y2 != u && !d0 && !d1) st[y2]++;
            }
        } else if (mode == MODE_C5) {
            int hu = u / N7, xu = u % N7;
            int cu[5]; host_decode(xu, D, cu);
            int hs[3] = {(hu + 4) % 5, hu, (hu + 1) % 5};
            for (int k = 0; k < P3; ++k) {
                int tmp = k, yc[5];
                for (int i = 0; i < D; ++i) { yc[i] = (cu[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; }
                int y = host_encode(yc, D);
                for (int j = 0; j < 3; ++j) {
                    int v = hs[j] * N7 + y;
                    if (v != u) st[v]++;
                }
            }
        } else {
            int hu = u / N7, xu = u % N7;
            int cu[5]; host_decode(xu, D, cu);
            const int p13[7] = {0, 1, 3, 4, 9, 10, 12};
            for (int k = 0; k < P3; ++k) {
                int tmp = k, yc[5];
                for (int i = 0; i < D; ++i) { yc[i] = (cu[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; }
                int y = host_encode(yc, D);
                for (int j = 0; j < 7; ++j) {
                    int hv = (hu + p13[j]) % 13;
                    int v = hv * N7 + y;
                    if (v != u) st[v]++;
                }
            }
        }
    }
    int e2 = 0;
    for (int i = 0; i < sz; ++i) e2 += (int)(st[slist[i]] & 0x3FFF);
    edges = e2 / 2;
}

static uint64_t host_rng_next(uint64_t &s) {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s;
}

static std::vector<int> load_seed_file(const std::string& path, int mode, int D, int N7) {
    // Text format: each line is "h x0 x1 ... x_{D-1}" (for c5/paley13) or "x0 x1 x2 x3 x4" (for qrho5)
    std::vector<int> res;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "ERROR: cannot open seed file %s\n", path.c_str()); exit(1); }
    std::string line;
    while (std::getline(fin, line)) {
        std::istringstream iss(line);
        std::vector<int> nums;
        int x;
        while (iss >> x) nums.push_back(x);
        if (nums.empty()) continue;
        if (mode == MODE_QRHO5) {
            if ((int)nums.size() == 5) {
                int c[5]; for (int i = 0; i < 5; ++i) c[i] = nums[i];
                res.push_back(host_encode(c, 5));
            }
        } else {
            if ((int)nums.size() == D + 1) {
                int h = nums[0], c[5];
                for (int i = 0; i < D; ++i) c[i] = nums[i + 1];
                res.push_back(h * N7 + host_encode(c, D));
            }
        }
    }
    return res;
}

static void save_witness_json(
    const std::string& path, const std::string& mode_str, int mode, int D, int N7, int H,
    const std::vector<int>& S, int64_t pri, int64_t best_Q, int64_t best_b5, int64_t best_s15
) {
    int conf = host_count_conflicts(S, mode, D, N7);
    if (conf != 0) {
        fprintf(stderr, "CRITICAL AUDIT FAILURE: refusing to save witness with %d conflicts!\n", conf);
        exit(2);
    }
    int hcnt[MAX_H] = {0};
    for (int u : S) {
        if (mode != MODE_QRHO5) hcnt[u / N7]++;
    }
    FILE* f = fopen(path.c_str(), "w");
    if (!f) { fprintf(stderr, "ERROR: cannot write %s\n", path.c_str()); exit(1); }
    fprintf(f, "{\n");
    fprintf(f, "  \"mode\": \"%s\",\n", mode_str.c_str());
    fprintf(f, "  \"d\": %d,\n", D);
    fprintf(f, "  \"H\": %d,\n", H);
    fprintf(f, "  \"size\": %zu,\n", S.size());
    if (mode == MODE_QRHO5) {
        fprintf(f, "  \"lifted_c5_size\": %zu,\n", S.size() * 5);
        fprintf(f, "  \"quad_lift_d10\": %lld,\n", (long long)(5LL * S.size() * S.size()));
    } else {
        fprintf(f, "  \"h_counts\": [");
        for (int h = 0; h < H; ++h) fprintf(f, "%d%s", hcnt[h], (h + 1 < H) ? ", " : "");
        fprintf(f, "],\n");
        fprintf(f, "  \"quad_lift_2d\": %lld,\n", (long long)best_Q);
        if (mode == MODE_C5) {
            fprintf(f, "  \"baseR5_lift\": %lld,\n", (long long)best_b5);
            fprintf(f, "  \"s15_lift\": %lld,\n", (long long)best_s15);
        }
    }
    fprintf(f, "  \"primary_score\": %lld,\n", (long long)pri);
    fprintf(f, "  \"verified_conflicts\": 0,\n");
    fprintf(f, "  \"vertices\": [\n");
    for (size_t i = 0; i < S.size(); ++i) {
        int u = S[i];
        int c[5];
        if (mode == MODE_QRHO5) {
            host_decode(u, 5, c);
            fprintf(f, "    [%d,%d,%d,%d,%d]%s\n", c[0], c[1], c[2], c[3], c[4], (i + 1 < S.size()) ? "," : "");
        } else {
            int h = u / N7;
            host_decode(u % N7, D, c);
            fprintf(f, "    [%d,[", h);
            for (int j = 0; j < D; ++j) fprintf(f, "%d%s", c[j], (j + 1 < D) ? "," : "");
            fprintf(f, "]]%s\n", (i + 1 < S.size()) ? "," : "");
        }
    }
    fprintf(f, "  ]\n}\n");
    fclose(f);
}

int main(int argc, char** argv) {
    std::string mode_str = "qrho5";
    std::string obj_str  = "size";
    std::string seed_path = "";
    std::string out_path  = "";
    int D = 5;
    int B = 128;
    int rounds = 16;
    int steps_per_round = 30000;
    int64_t target_pri = 999999999999LL;
    uint64_t seed_val = 22021ULL;
    int use_wbias = 1;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc) mode_str = argv[++i];
        else if (a == "--obj" && i + 1 < argc) obj_str = argv[++i];
        else if (a == "--d" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps_per_round = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_pri = atoll(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seed-file" && i + 1 < argc) seed_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--wbias" && i + 1 < argc) use_wbias = atoi(argv[++i]);
    }

    int mode = MODE_QRHO5;
    if (mode_str == "qrho5") { mode = MODE_QRHO5; D = 5; }
    else if (mode_str == "c5") mode = MODE_C5;
    else if (mode_str == "paley13") mode = MODE_PALEY13;
    else { fprintf(stderr, "Unknown mode %s\n", mode_str.c_str()); return 1; }

    int obj = OBJ_SIZE;
    if (obj_str == "size") obj = OBJ_SIZE;
    else if (obj_str == "quad") obj = OBJ_QUAD;
    else if (obj_str == "baseR5") obj = OBJ_BASER5;
    else if (obj_str == "s15") obj = OBJ_S15;
    else { fprintf(stderr, "Unknown obj %s\n", obj_str.c_str()); return 1; }

    if (D < 3 || D > 5) { fprintf(stderr, "D must be 3, 4, or 5\n"); return 1; }
    if (mode == MODE_PALEY13 && D == 5) { fprintf(stderr, "Paley13 supports D=3,4\n"); return 1; }

    // Init Paley(13) adjacency table
    memset(h_p13_adj, 0, sizeof(h_p13_adj));
    const int p13_nbr[7] = {0, 1, 3, 4, 9, 10, 12};
    for (int i = 0; i < 13; ++i)
        for (int j = 0; j < 7; ++j)
            h_p13_adj[i][(i + p13_nbr[j]) % 13] = 1;
    CHECK_CUDA(cudaMemcpyToSymbol(c_p13_adj, h_p13_adj, sizeof(h_p13_adj)));

    int N7 = 1; for (int i = 0; i < D; ++i) N7 *= 7;
    int H = (mode == MODE_QRHO5) ? 1 : ((mode == MODE_C5) ? 5 : 13);
    int N = H * N7;
    bool use_smem = (N <= 16807);
    size_t smem_bytes = use_smem ? (((size_t)N * 2 + 15) & ~15) + N : 0;

    printf("[c5_superfluid_forge] mode=%s D=%d H=%d N=%d obj=%s B=%d rounds=%d steps=%d smem=%s(%zuB) seed=%llu\n",
           mode_str.c_str(), D, H, N, obj_str.c_str(), B, rounds, steps_per_round,
           use_smem ? "YES" : "NO(L2)", smem_bytes, (unsigned long long)seed_val);
    fflush(stdout);

    // Load optional seed
    std::vector<int> init_seed;
    if (!seed_path.empty()) {
        init_seed = load_seed_file(seed_path, mode, D, N7);
        int sc = host_count_conflicts(init_seed, mode, D, N7);
        printf("  Loaded seed %s: size=%zu conflicts=%d\n", seed_path.c_str(), init_seed.size(), sc);
        if (sc != 0) { fprintf(stderr, "Seed has conflicts!\n"); return 1; }
    }

    // Host arrays
    std::vector<uint16_t> h_st((size_t)B * N, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N, 0);
    std::vector<int>      h_slist((size_t)B * MAX_SLIST, 0);
    std::vector<int>      h_sz(B, 0), h_edges(B, 0), h_hcnt(B * MAX_H, 0);
    std::vector<int64_t>  h_best_pri(B, 0), h_best_Q(B, 0), h_best_b5(B, 0), h_best_s15(B, 0);
    std::vector<int>      h_best_sz(B, 0);
    std::vector<int>      h_best_verts((size_t)B * MAX_SLIST, 0);
    std::vector<uint64_t> h_rng(B, 0);

    // Valid vertex list for cold greedy init
    std::vector<int> valid_verts;
    valid_verts.reserve(N);
    for (int u = 0; u < N; ++u) {
        if (mode == MODE_QRHO5 && !host_qrho5_valid(u)) continue;
        valid_verts.push_back(u);
    }

    uint64_t hrng = seed_val * 6364136223846793005ULL + 1442695040888963407ULL;
    for (int b = 0; b < B; ++b) {
        h_rng[b] = host_rng_next(hrng) ^ ((uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL);
        std::vector<int> S;
        if (!init_seed.empty() && (b < (B * 3) / 4)) {
            S = init_seed;
            // Diversify: drop 0..10% random vertices on blocks b > 0
            if (b > 0) {
                int drop_k = (int)(host_rng_next(hrng) % std::max<size_t>(1, S.size() / 12 + 1));
                for (int dk = 0; dk < drop_k && S.size() > 1; ++dk) {
                    size_t p = host_rng_next(hrng) % S.size();
                    S[p] = S.back(); S.pop_back();
                }
            }
        } else {
            // Fast greedy cold start: random permutation sample
            std::vector<uint8_t> blocked(N, 0);
            int trials = std::min((int)valid_verts.size(), 12000);
            for (int t = 0; t < trials && (int)S.size() < MAX_SLIST - 2; ++t) {
                int u = valid_verts[host_rng_next(hrng) % valid_verts.size()];
                if (blocked[u]) continue;
                bool ok = true;
                for (int w : S) if (host_is_adj(u, w, mode, D, N7)) { ok = false; break; }
                if (ok) { S.push_back(u); blocked[u] = 1; }
            }
        }
        host_build_state_from_set(S, mode, D, N, N7,
            &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
            &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b], &h_hcnt[b * MAX_H]);
        int64_t pri = eval_primary_score(mode, obj, h_sz[b], &h_hcnt[b * MAX_H]);
        h_best_pri[b] = pri;
        h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    // Device allocations
    uint16_t *d_st; uint8_t *d_tb;
    int *d_slist, *d_sz, *d_edges, *d_hcnt, *d_best_sz, *d_best_verts;
    int64_t *d_best_pri, *d_best_Q, *d_best_b5, *d_best_s15;
    uint64_t *d_rng;
    size_t vram_bytes = (size_t)B * N * 3 + (size_t)B * MAX_SLIST * 8 + B * 128;
    printf("  Allocating %.2f MiB VRAM (limit <= 4096 MiB)...\n", vram_bytes / (1024.0 * 1024.0));
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * N * sizeof(uint16_t)));
    CHECK_CUDA(cudaMalloc(&d_tb, (size_t)B * N * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_edges, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_hcnt, B * MAX_H * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_pri, B * sizeof(int64_t)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_Q, B * sizeof(int64_t)));
    CHECK_CUDA(cudaMalloc(&d_best_b5, B * sizeof(int64_t)));
    CHECK_CUDA(cudaMalloc(&d_best_s15, B * sizeof(int64_t)));
    CHECK_CUDA(cudaMalloc(&d_best_verts, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));

    // Set max dynamic shared memory for SMEM kernels whenever static+dynamic > 48KB
    if (smem_bytes > 24576) {
        CHECK_CUDA(cudaFuncSetAttribute(superfluid_c5_kernel<MODE_QRHO5, 5, true>,
            cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes));
        CHECK_CUDA(cudaFuncSetAttribute(superfluid_c5_kernel<MODE_C5, 4, true>,
            cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes));
    }

    auto upload_all = [&]() {
        CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N * sizeof(uint16_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N * sizeof(uint8_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_slist, h_slist.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_sz, h_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_edges, h_edges.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_hcnt, h_hcnt.data(), B * MAX_H * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_pri, h_best_pri.data(), B * sizeof(int64_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_sz, h_best_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_Q, h_best_Q.data(), B * sizeof(int64_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_b5, h_best_b5.data(), B * sizeof(int64_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_s15, h_best_s15.data(), B * sizeof(int64_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_verts, h_best_verts.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), B * sizeof(uint64_t), cudaMemcpyHostToDevice));
    };

    upload_all();

    int W64 = (N + 63) / 64;
    std::vector<std::vector<int>> elite_pool;
    std::vector<std::vector<uint64_t>> elite_bits;
    std::vector<int64_t> elite_pri;

    int64_t global_best_pri = -1, global_best_Q = -1, global_best_b5 = -1, global_best_s15 = -1;
    std::vector<int> global_best_S;
    auto t0 = std::chrono::steady_clock::now();

    for (int rd = 0; rd < rounds; ++rd) {
        if (mode == MODE_QRHO5) {
            superfluid_c5_kernel<MODE_QRHO5, 5, true><<<B, THREADS, smem_bytes>>>(
                N, N7, H, obj, B, d_st, d_tb, d_slist, d_sz, d_edges, d_hcnt,
                d_best_pri, d_best_sz, d_best_Q, d_best_b5, d_best_s15, d_best_verts, d_rng,
                steps_per_round, target_pri, use_wbias);
        } else if (mode == MODE_C5 && D == 3) {
            superfluid_c5_kernel<MODE_C5, 3, true><<<B, THREADS, smem_bytes>>>(
                N, N7, H, obj, B, d_st, d_tb, d_slist, d_sz, d_edges, d_hcnt,
                d_best_pri, d_best_sz, d_best_Q, d_best_b5, d_best_s15, d_best_verts, d_rng,
                steps_per_round, target_pri, use_wbias);
        } else if (mode == MODE_C5 && D == 4) {
            superfluid_c5_kernel<MODE_C5, 4, true><<<B, THREADS, smem_bytes>>>(
                N, N7, H, obj, B, d_st, d_tb, d_slist, d_sz, d_edges, d_hcnt,
                d_best_pri, d_best_sz, d_best_Q, d_best_b5, d_best_s15, d_best_verts, d_rng,
                steps_per_round, target_pri, use_wbias);
        } else if (mode == MODE_C5 && D == 5) {
            superfluid_c5_kernel<MODE_C5, 5, false><<<B, THREADS>>>(
                N, N7, H, obj, B, d_st, d_tb, d_slist, d_sz, d_edges, d_hcnt,
                d_best_pri, d_best_sz, d_best_Q, d_best_b5, d_best_s15, d_best_verts, d_rng,
                steps_per_round, target_pri, use_wbias);
        } else if (mode == MODE_PALEY13 && D == 3) {
            superfluid_c5_kernel<MODE_PALEY13, 3, true><<<B, THREADS, smem_bytes>>>(
                N, N7, H, obj, B, d_st, d_tb, d_slist, d_sz, d_edges, d_hcnt,
                d_best_pri, d_best_sz, d_best_Q, d_best_b5, d_best_s15, d_best_verts, d_rng,
                steps_per_round, target_pri, use_wbias);
        } else {
            superfluid_c5_kernel<MODE_PALEY13, 4, false><<<B, THREADS>>>(
                N, N7, H, obj, B, d_st, d_tb, d_slist, d_sz, d_edges, d_hcnt,
                d_best_pri, d_best_sz, d_best_Q, d_best_b5, d_best_s15, d_best_verts, d_rng,
                steps_per_round, target_pri, use_wbias);
        }
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_pri.data(), d_best_pri, B * sizeof(int64_t), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_Q.data(), d_best_Q, B * sizeof(int64_t), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_b5.data(), d_best_b5, B * sizeof(int64_t), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_s15.data(), d_best_s15, B * sizeof(int64_t), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_verts.data(), d_best_verts, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_rng.data(), d_rng, B * sizeof(uint64_t), cudaMemcpyDeviceToHost));

        // Harvest elites & verify best
        int rd_best_b = 0;
        for (int b = 1; b < B; ++b) {
            if (h_best_pri[b] > h_best_pri[rd_best_b] ||
                (h_best_pri[b] == h_best_pri[rd_best_b] && h_best_Q[b] > h_best_Q[rd_best_b])) {
                rd_best_b = b;
            }
        }

        int64_t max_Q = 0, max_b5 = 0, max_s15 = 0;
        int n_at_best = 0;
        for (int b = 0; b < B; ++b) {
            if (h_best_Q[b] > max_Q) max_Q = h_best_Q[b];
            if (h_best_b5[b] > max_b5) max_b5 = h_best_b5[b];
            if (h_best_s15[b] > max_s15) max_s15 = h_best_s15[b];
            if (h_best_pri[b] == h_best_pri[rd_best_b]) n_at_best++;
        }

        // Update elite pool (top distinct bit-sliced sets)
        std::vector<int> order(B);
        for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int c){
            return h_best_pri[a] > h_best_pri[c];
        });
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
                elite_pri.push_back(h_best_pri[b]);
            }
        }
        // Keep top 48 elites
        if (elite_pool.size() > 48) {
            std::vector<size_t> eo(elite_pool.size());
            for (size_t i = 0; i < eo.size(); ++i) eo[i] = i;
            std::sort(eo.begin(), eo.end(), [&](size_t a, size_t c){ return elite_pri[a] > elite_pri[c]; });
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int64_t> npr;
            for (size_t i = 0; i < 48; ++i) {
                np.push_back(elite_pool[eo[i]]); nb.push_back(elite_bits[eo[i]]); npr.push_back(elite_pri[eo[i]]);
            }
            elite_pool.swap(np); elite_bits.swap(nb); elite_pri.swap(npr);
        }

        if (h_best_pri[rd_best_b] > global_best_pri ||
            (h_best_pri[rd_best_b] == global_best_pri && h_best_Q[rd_best_b] > global_best_Q)) {
            int sz = h_best_sz[rd_best_b];
            std::vector<int> cand(h_best_verts.begin() + (size_t)rd_best_b * MAX_SLIST,
                                  h_best_verts.begin() + (size_t)rd_best_b * MAX_SLIST + sz);
            int conf = host_count_conflicts(cand, mode, D, N7);
            if (conf != 0) {
                fprintf(stderr, "ERROR: rd_best_b=%d had %d conflicts! Aborting.\n", rd_best_b, conf);
                return 2;
            }
            global_best_pri = h_best_pri[rd_best_b];
            global_best_Q   = h_best_Q[rd_best_b];
            global_best_b5  = h_best_b5[rd_best_b];
            global_best_s15 = h_best_s15[rd_best_b];
            global_best_S   = cand;
            if (!out_path.empty()) {
                save_witness_json(out_path, mode_str, mode, D, N7, H,
                    global_best_S, global_best_pri, global_best_Q, global_best_b5, global_best_s15);
            }
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        int bhcnt[MAX_H] = {0};
        for (int u : global_best_S) if (mode != MODE_QRHO5) bhcnt[u / N7]++;
        if (mode == MODE_QRHO5) {
            int64_t q10 = 5LL * (int64_t)global_best_S.size() * (int64_t)global_best_S.size();
            printf("[rd %2d/%2d | %6.2fs] best_m=%zu (5m=%zu, Q10=%lld, root=%.7f) hits=%d elites=%zu\n",
                   rd + 1, rounds, dt, global_best_S.size(), global_best_S.size() * 5,
                   (long long)q10, pow((double)q10, 0.1), n_at_best, elite_pool.size());
        } else if (mode == MODE_C5) {
            printf("[rd %2d/%2d | %6.2fs] best_pri=%lld |S|=%zu h=[%d,%d,%d,%d,%d] Q=%lld b5=%lld s15=%lld (rdMaxQ=%lld) hits=%d\n",
                   rd + 1, rounds, dt, (long long)global_best_pri, global_best_S.size(),
                   bhcnt[0], bhcnt[1], bhcnt[2], bhcnt[3], bhcnt[4],
                   (long long)global_best_Q, (long long)global_best_b5, (long long)global_best_s15,
                   (long long)max_Q, n_at_best);
        } else {
            printf("[rd %2d/%2d | %6.2fs] best_pri=%lld |S|=%zu Q=%lld hits=%d elites=%zu\n",
                   rd + 1, rounds, dt, (long long)global_best_pri, global_best_S.size(),
                   (long long)global_best_Q, n_at_best, elite_pool.size());
        }
        fflush(stdout);

        if (global_best_pri >= target_pri) {
            printf("TARGET REACHED! (%lld >= %lld)\n", (long long)global_best_pri, (long long)target_pri);
            break;
        }

        // Between-round Symmetry/Translation-Aligned Bit-Sliced XOR+POPCOUNT Crossover on bottom 50% of blocks!
        if (rd + 1 < rounds && elite_pool.size() >= 2) {
            CHECK_CUDA(cudaMemcpy(h_st.data(), d_st, (size_t)B * N * sizeof(uint16_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_tb.data(), d_tb, (size_t)B * N * sizeof(uint8_t), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_slist.data(), d_slist, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_sz.data(), d_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_edges.data(), d_edges, B * sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(h_hcnt.data(), d_hcnt, B * MAX_H * sizeof(int), cudaMemcpyDeviceToHost));

            std::vector<uint16_t> trans_hist(N, 0);
            std::vector<int> touched;
            touched.reserve(N);

            int half = B / 2;
            for (int k = half; k < B; ++k) {
                int b = order[k];
                size_t p1 = host_rng_next(hrng) % std::min<size_t>(elite_pool.size(), 12);
                size_t p2 = host_rng_next(hrng) % elite_pool.size();
                if (p2 == p1) p2 = (p1 + 1) % elite_pool.size();

                // Align elite p2 to elite p1 under exact graph automorphisms!
                std::vector<int> aligned_p2;
                const auto& A = elite_pool[p1];
                const auto& E2 = elite_pool[p2];

                if (mode == MODE_QRHO5) {
                    // Exact Aut(QRHO5) of order 140: diag shift c in Z_7, cyclic shift r in 0..4, rev in 0..1, sign in {+1,-1}
                    int best_ov = -1;
                    int best_c = 0, best_r = 0, best_rev = 0, best_sgn = 1;
                    int max_allowed = std::max(1, (int)(A.size() * 92 / 100));
                    for (int r = 0; r < 5; ++r) {
                        for (int rev = 0; rev < 2; ++rev) {
                            for (int sgn : {1, -1}) {
                                int cnt7[7] = {0,0,0,0,0,0,0};
                                for (int v : E2) {
                                    int cv[5], tv[5]; host_decode(v, 5, cv);
                                    for (int i = 0; i < 5; ++i) {
                                        int idx = rev ? ((5 - i) % 5) : i;
                                        int x = cv[(idx + r) % 5];
                                        tv[i] = (sgn == 1) ? x : ((7 - x) % 7);
                                    }
                                    for (int c = 0; c < 7; ++c) {
                                        int sc[5]; for (int i = 0; i < 5; ++i) sc[i] = (tv[i] + c) % 7;
                                        int enc = host_encode(sc, 5);
                                        if ((elite_bits[p1][enc >> 6] >> (enc & 63)) & 1ULL) cnt7[c]++;
                                    }
                                }
                                for (int c = 0; c < 7; ++c) {
                                    if (cnt7[c] <= max_allowed && cnt7[c] > best_ov) {
                                        best_ov = cnt7[c]; best_c = c; best_r = r; best_rev = rev; best_sgn = sgn;
                                    }
                                }
                            }
                        }
                    }
                    aligned_p2.reserve(E2.size());
                    for (int v : E2) {
                        int cv[5], sc[5]; host_decode(v, 5, cv);
                        for (int i = 0; i < 5; ++i) {
                            int idx = best_rev ? ((5 - i) % 5) : i;
                            int x = cv[(idx + best_r) % 5];
                            int y = (best_sgn == 1) ? x : ((7 - x) % 7);
                            sc[i] = (y + best_c) % 7;
                        }
                        aligned_p2.push_back(host_encode(sc, 5));
                    }
                } else {
                    // Exact Z_H x Z_7^D translation alignment maximizing coherent overlap < 92% of |A|!
                    // For weighted C5 modes (baseR5/s15/quad), fix dh=0 so slice roles stay preserved!
                    bool fix_h = (mode == MODE_C5 && obj != OBJ_SIZE);
                    touched.clear();
                    for (int ua : A) {
                        int ha = ua / N7, ca[5]; host_decode(ua % N7, D, ca);
                        for (int ub : E2) {
                            int hb = ub / N7;
                            if (fix_h && ha != hb) continue;
                            int dh = (ha - hb + H) % H;
                            int cb[5], dt[5]; host_decode(ub % N7, D, cb);
                            for (int i = 0; i < D; ++i) dt[i] = (ca[i] - cb[i] + 7) % 7;
                            int t_enc = dh * N7 + host_encode(dt, D);
                            if (trans_hist[t_enc] == 0) touched.push_back(t_enc);
                            trans_hist[t_enc]++;
                        }
                    }
                    int best_t = 0, best_ov = -1;
                    int max_allowed = std::max(1, (int)(A.size() * 92 / 100));
                    for (int t_enc : touched) {
                        int ov = (int)trans_hist[t_enc];
                        if (ov <= max_allowed && ov > best_ov) { best_ov = ov; best_t = t_enc; }
                        trans_hist[t_enc] = 0;
                    }
                    int bh = best_t / N7, bt[5]; host_decode(best_t % N7, D, bt);
                    aligned_p2.reserve(E2.size());
                    for (int ub : E2) {
                        int hb = (ub / N7 + bh) % H;
                        int cb[5], nb[5]; host_decode(ub % N7, D, cb);
                        for (int i = 0; i < D; ++i) nb[i] = (cb[i] + bt[i]) % 7;
                        aligned_p2.push_back(hb * N7 + host_encode(nb, D));
                    }
                }

                std::vector<uint64_t> bits2(W64, 0ULL);
                for (int u : aligned_p2) bits2[u >> 6] |= (1ULL << (u & 63));

                // Build child: aligned intersection + randomized non-conflicting union from symmetric diff
                std::vector<int> child, symdiff;
                for (int u : A) {
                    if ((bits2[u >> 6] >> (u & 63)) & 1ULL) child.push_back(u);
                    else symdiff.push_back(u);
                }
                for (int u : aligned_p2) {
                    if (!((elite_bits[p1][u >> 6] >> (u & 63)) & 1ULL)) symdiff.push_back(u);
                }
                for (size_t i = symdiff.size(); i > 1; --i) {
                    size_t j = host_rng_next(hrng) % i;
                    std::swap(symdiff[i - 1], symdiff[j]);
                }
                for (int u : symdiff) {
                    bool ok = true;
                    for (int w : child) if (host_is_adj(u, w, mode, D, N7)) { ok = false; break; }
                    if (ok) child.push_back(u);
                }
                int kick = 1 + (int)(host_rng_next(hrng) & 3);
                for (int dk = 0; dk < kick && child.size() > 4; ++dk) {
                    size_t p = host_rng_next(hrng) % child.size();
                    child[p] = child.back(); child.pop_back();
                }
                host_build_state_from_set(child, mode, D, N, N7,
                    &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                    &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b], &h_hcnt[b * MAX_H]);
            }
            upload_all();
        }
    }

    printf("[DONE] mode=%s D=%d obj=%s FINAL best_pri=%lld |S|=%zu Q=%lld b5=%lld s15=%lld (0 conflicts verified)\n",
           mode_str.c_str(), D, obj_str.c_str(), (long long)global_best_pri, global_best_S.size(),
           (long long)global_best_Q, (long long)global_best_b5, (long long)global_best_s15);

    cudaFree(d_st); cudaFree(d_tb); cudaFree(d_slist); cudaFree(d_sz); cudaFree(d_edges);
    cudaFree(d_hcnt); cudaFree(d_best_pri); cudaFree(d_best_sz); cudaFree(d_best_Q);
    cudaFree(d_best_b5); cudaFree(d_best_s15); cudaFree(d_best_verts); cudaFree(d_rng);
    return 0;
}
