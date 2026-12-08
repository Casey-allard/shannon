/*
 * Stage 22 Cycle 2 — Wedge A Engine 3:
 * Unified d=6 & d=7 On-The-Fly Base-7 Canonical Superfluid Min-Conflict Tabu
 * + K_{7/2} Color-Shift + Exact Active-Waveguide Mask + Bit-Sliced XOR+POPCOUNT Crossover.
 *
 * Targets:
 *   - d = 7 (N = 823,543, N_BASE = 117,649): DIRECT WORLD-RECORD STRIKE alpha(C_7^7) >= 3,687!
 *       * fc=0 (unconstrained full C_7^7, seeded from 3,686)
 *       * fc=1 (pure K_{7/2} function-graph on ax=6, seeded from Wedge B's 3,646 or 3,670!)
 *       * fc=2 (bounded-doubleton on ax=6)
 *       * masks: "none", "wg7_0000013" (5/7 waveguide <x,(0,0,0,0,0,1,3)> in {1,2,3,4,5}, 99.35% of 3,686!)
 *   - d = 6 (N = 117,649, N_BASE = 16,807): DIRECT WORLD-RECORD STRIKE alpha(C_7^6) >= 1,110!
 *       * masks: "none", "bilayer33" (W_{(0,0,0,1,1,4)}(5), 84,035v),
 *                "twoplane_1107" (Wedge B #489 2-plane 51% base cut: 1,095/1,107!),
 *                "twoplane_1098" (Wedge B #489 2-plane 51% base cut: 1,084/1,098!)
 *       * fc=0, 1 (pure K_{7/2}), 2 (doubleton ax=5), 3 (zero-triple ALL 6 axes)
 *
 * Memory: <= 190 MiB VRAM (B=64 at d=7, B=192 at d=6), 0 register spills, 100% host 0-conflict audit!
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
#define MAX_SLIST_7 4096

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
__device__ __forceinline__ int base_drop_ax(const int c[D], int ax) {
    int idx = 0;
    #pragma unroll
    for (int i = 0; i < D; ++i) if (i != ax) idx = idx * 7 + c[i];
    return idx;
}

template <int D, int N_BASE>
__device__ __forceinline__ bool fiber_ok(int u, int fc_mode, const uint8_t* __restrict__ fcnt) {
    if (fc_mode == 0) return true;
    if (fc_mode == 1) return fcnt[u / 7] < 1;
    if (fc_mode == 2) return fcnt[u / 7] < 2;
    int c[D]; decode_c7<D>(u, c);
    #pragma unroll
    for (int ax = 0; ax < D; ++ax) {
        if (fcnt[ax * N_BASE + base_drop_ax<D>(c, ax)] >= 2) return false;
    }
    return true;
}

template <int D, int N_BASE>
__device__ __forceinline__ void fiber_update(int u, int delta, int fc_mode, uint8_t* __restrict__ fcnt) {
    if (fc_mode == 0) return;
    if (fc_mode == 1 || fc_mode == 2) {
        fcnt[u / 7] = (uint8_t)((int)fcnt[u / 7] + delta);
        return;
    }
    int c[D]; decode_c7<D>(u, c);
    #pragma unroll
    for (int ax = 0; ax < D; ++ax) {
        int idx = ax * N_BASE + base_drop_ax<D>(c, ax);
        fcnt[idx] = (uint8_t)((int)fcnt[idx] + delta);
    }
}

// Fast parallel neighbor update in C_7^D using (D-1)-dim base 3^{D-1} loop x 3 colors on last axis!
// For D=6: 3^5=243 (<256 threads => 1 iter/thread!); For D=7: 3^6=729 (<3 iters/thread!).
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
__global__ void c7_superfluid_kernel(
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
    int stag_limit  = (D == 7) ? (1500 + (b % 8) * 1500) : (4000 + (b % 8) * 5000);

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
            for (int i = tid; i < s_sz; i += THREADS) bestv[i] = slist[i];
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
                if (s_stag >= stag_limit && s_sz > 16) {
                    s_action = 2; // Breakout drop 1!
                    s_stag = 0;
                    s_min_e = 999999;
                } else {
                    s_action = 1; // Canonical superfluid swap!
                }
            }
            s_nconf = 0;
        }
        __syncthreads();

        if (s_action == 0) {
            // ADD: exact full scan across all N vertices!
            int loc_sc = 0x7FFFFFFF, loc_u = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)step << 11);
            for (int u = tid; u < N; u += THREADS) {
                uint16_t sv = st[u];
                if (sv & 0xC000u) continue; // inS or masked
                int deg = (int)(sv & 0x3FFFu);
                if (deg > 2 && loc_sc < (3 << 12)) continue; // fast skip high-deg once deg<=2 found
                if (!fiber_ok<D, N_BASE>(u, fc_mode, fcnt)) continue;
                int sc = (deg << 12) + (int)(xorshift64(lr) & 0xFF);
                if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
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
                    int d_add = (int)(st[u_add] & 0x3FFFu);
                    st[u_add] |= 0x8000u;
                    slist[s_sz++] = u_add;
                    s_edges += d_add;
                    s_min_e = s_edges;
                    fiber_update<D, N_BASE>(u_add, +1, fc_mode, fcnt);
                    xorshift64(s_rng);
                }
                __syncthreads();
                update_nbrs_c7<D>(u_add, +1, st);
                __syncthreads();
            }
            continue;
        }

        if (s_action == 2) {
            // Stagnation breakout: drop 1 highest-conflict vertex
            int loc_i = -1, loc_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 7);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = slist[i];
                int d = (int)(st[v] & 0x3FFFu);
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
                    int v = slist[idx];
                    s_u_out = v;
                    s_edges -= (int)(st[v] & 0x3FFFu);
                    st[v] &= 0x7FFFu;
                    slist[idx] = slist[--s_sz];
                    fiber_update<D, N_BASE>(v, -1, fc_mode, fcnt);
                }
                __syncthreads();
                update_nbrs_c7<D>(s_u_out, -1, st);
                __syncthreads();
            }
            continue;
        }

        // Action 1: Canonical Superfluid Swap (u_out -> v_in)
        int loc_max_i = -1, loc_max_sc = -1;
        uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
        for (int i = tid; i < s_sz; i += THREADS) {
            int v = slist[i];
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
            int v = slist[s_v_idx];
            s_u_out = v;
            s_edges -= (int)(st[v] & 0x3FFFu);
            st[v] &= 0x7FFFu;
            fiber_update<D, N_BASE>(v, -1, fc_mode, fcnt);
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

        // Phase A: ALWAYS check all 6 same-base K_{7/2} color shifts + ALL 3^D neighbors of v_rm!
        // (Neighbors of v_rm are the ONLY vertices whose deg just dropped -> catches 100% of newly-freed deg==0!)
        {
            int vb_rm = v_rm / 7;
            int cb_rm[D - 1];
            decode_c7<D - 1>(vb_rm, cb_rm);
            constexpr int P3B = (D == 6) ? 243 : 729;
            // Check 6 same-base color shifts on tid < 7
            if (tid < 7) {
                int u = vb_rm * 7 + tid;
                if (u != v_rm) {
                    uint16_t sv = st[u];
                    if (!(sv & 0xC000u)) {
                        int deg = (int)(sv & 0x3FFFu);
                        uint8_t diff = (uint8_t)(tb[u] - cur_t);
                        bool is_tabu = (diff > 0 && diff < 64);
                        bool aspire = (cur_edges + deg == 0) || (cur_edges + deg < cur_min_e);
                        if ((!is_tabu || aspire) && fiber_ok<D, N_BASE>(u, fc_mode, fcnt)) {
                            // Slight priority (-64) for clean same-base K_{7/2} color shifts on equal deg!
                            int sc = (deg << 12) + (int)(xorshift64(lr2) & 0x7F);
                            if (sc < loc_sc) { loc_sc = sc; loc_v = u; }
                        }
                    }
                }
            }
            // Check 3^{D-1} x 3 neighbors of v_rm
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
                    if (!fiber_ok<D, N_BASE>(u, fc_mode, fcnt)) continue;
                    int sc = (deg << 12) + (int)(xorshift64(lr2) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_v = u; }
                }
            }
        }

        // Phase B: Global scan (full scan whenever scan_stride_div==1 OR cur_edges<=3 OR (step&3)==0;
        //          else rotating 1/scan_stride_div slice for blazing d=7 throughput!)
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
            if (!fiber_ok<D, N_BASE>(u, fc_mode, fcnt)) continue;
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
            int d_in = (int)(st[v_in] & 0x3FFFu);
            st[v_in] |= 0x8000u;
            slist[s_v_idx] = v_in;
            s_edges += d_in;
            fiber_update<D, N_BASE>(v_in, +1, fc_mode, fcnt);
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

static void h_decode(int v, int D, int c[7]) {
    for (int i = D - 1; i >= 0; --i) { c[i] = v % 7; v /= 7; }
}
static int h_encode(const int c[7], int D) {
    int r = 0; for (int i = 0; i < D; ++i) r = r * 7 + c[i]; return r;
}

static bool h_is_masked(int u, int D, const std::string& mask_name) {
    if (mask_name == "none") return false;
    int c[7]; h_decode(u, D, c);
    if (D == 6 && mask_name == "bilayer33") {
        // W_{(0,0,0,1,1,4)}(5): keep5={0,3,4,5,6} (forbids 1,2; captures 1,089/1,098 = 99.18% of func_np_1098!)
        int r = (c[3] + c[4] + 4 * c[5]) % 7;
        return (r == 1 || r == 2);
    }
    if (D == 6 && mask_name == "twoplane_1107") {
        // Wedge B #489: n0=(1,4,0,6,0,0) keep {0,1,2,5,6} AND n1=(1,1,0,4,0,0) keep {0,1,2,3,4}
        int r0 = (c[0] + 4 * c[1] + 6 * c[3]) % 7;
        int r1 = (c[0] + c[1] + 4 * c[3]) % 7;
        bool ok0 = (r0 != 3 && r0 != 4);
        bool ok1 = (r1 != 5 && r1 != 6);
        return !(ok0 && ok1);
    }
    if (D == 6 && mask_name == "twoplane_1098") {
        // Wedge B #489: n0=(0,0,0,1,4,6) keep {0,1,2,5,6} AND n1=(0,0,0,1,1,4) keep {0,3,4,5,6}
        int r0 = (c[3] + 4 * c[4] + 6 * c[5]) % 7;
        int r1 = (c[3] + c[4] + 4 * c[5]) % 7;
        bool ok0 = (r0 != 3 && r0 != 4);
        bool ok1 = (r1 != 1 && r1 != 2);
        return !(ok0 && ok1);
    }
    if (D == 7 && mask_name == "wg7_0000013") {
        // Wedge B #489: n0=(0,0,0,0,0,1,3) keep {1,2,3,4,5} (forbids 0 and 6) -> 99.35% of 3,686!
        int r = (c[5] + 3 * c[6]) % 7;
        return (r == 0 || r == 6);
    }
    if (D == 7 && mask_name == "wg7_0000013_rot") {
        // When seed_d7_func_k72_M3646.txt has ax=0 moved to ax=6, original (ax5, ax6) are now (ax4, ax5)!
        int r = (c[4] + 3 * c[5]) % 7;
        return (r == 0 || r == 6);
    }
    return false;
}

static int h_verify_is(const std::vector<int>& S, int D, int N, int fc_mode, const std::string& mask_name) {
    std::vector<uint8_t> seen(N, 0);
    for (int u : S) {
        if (u < 0 || u >= N || seen[u]) return 999999;
        if (h_is_masked(u, D, mask_name)) return 888888;
        seen[u] = 1;
    }
    int N_BASE = N / 7;
    if (fc_mode == 1 || fc_mode == 2) {
        std::vector<uint8_t> fc(N_BASE, 0);
        for (int u : S) {
            fc[u / 7]++;
            if (fc[u / 7] > fc_mode) return 777777;
        }
    } else if (fc_mode == 3) {
        std::vector<uint8_t> fc(D * N_BASE, 0);
        for (int u : S) {
            int c[7]; h_decode(u, D, c);
            for (int ax = 0; ax < D; ++ax) {
                int idx = 0; for (int i = 0; i < D; ++i) if (i != ax) idx = idx * 7 + c[i];
                fc[ax * N_BASE + idx]++;
                if (fc[ax * N_BASE + idx] > 2) return 777777;
            }
        }
    }
    // Fast exact O(|S| * 3^D) verification via occupancy table!
    int P3B = (D == 6) ? 243 : 729;
    int conf = 0;
    for (int u : S) {
        int ub = u / 7, uc = u % 7;
        int cb[7]; h_decode(ub, D - 1, cb);
        int cs[3] = {(uc + 6) % 7, uc, (uc + 1) % 7};
        for (int k = 0; k < P3B; ++k) {
            int tmp = k, vb = 0;
            for (int i = 0; i < D - 1; ++i) {
                int nc = (cb[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3;
                vb = vb * 7 + nc;
            }
            for (int j = 0; j < 3; ++j) {
                int v = vb * 7 + cs[j];
                if (v != u && seen[v]) conf++;
            }
        }
    }
    return conf / 2;
}

static void h_build_state(
    const std::vector<int>& S, int D, int N, int N_BASE, int fc_mode, int fcnt_stride,
    const std::string& mask_name,
    uint16_t* st, uint8_t* tb, uint8_t* fcnt, int* slist, int& sz, int& edges
) {
    memset(st, 0, sizeof(uint16_t) * N);
    memset(tb, 192, sizeof(uint8_t) * N);
    if (fcnt_stride > 0) memset(fcnt, 0, sizeof(uint8_t) * fcnt_stride);
    if (mask_name != "none") {
        for (int u = 0; u < N; ++u) if (h_is_masked(u, D, mask_name)) st[u] = 0x4000u;
    }
    int P3B = (D == 6) ? 243 : 729;
    sz = (int)S.size();
    for (int idx = 0; idx < sz; ++idx) {
        int u = S[idx];
        slist[idx] = u;
        st[u] |= 0x8000u;
        if (fc_mode == 1 || fc_mode == 2) fcnt[u / 7]++;
        else if (fc_mode == 3) {
            int c[7]; h_decode(u, D, c);
            for (int ax = 0; ax < D; ++ax) {
                int bi = 0; for (int i = 0; i < D; ++i) if (i != ax) bi = bi * 7 + c[i];
                fcnt[ax * N_BASE + bi]++;
            }
        }
        int ub = u / 7, uc = u % 7;
        int cb[7]; h_decode(ub, D - 1, cb);
        int cs[3] = {(uc + 6) % 7, uc, (uc + 1) % 7};
        for (int k = 0; k < P3B; ++k) {
            int tmp = k, vb = 0;
            for (int i = 0; i < D - 1; ++i) {
                int nc = (cb[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3;
                vb = vb * 7 + nc;
            }
            for (int j = 0; j < 3; ++j) {
                int v = vb * 7 + cs[j];
                if (v != u) st[v]++;
            }
        }
    }
    int e2 = 0;
    for (int i = 0; i < sz; ++i) e2 += (int)(st[slist[i]] & 0x3FFFu);
    edges = e2 / 2;
}

static std::vector<int> load_txt_seed(const std::string& path, int D, const std::string& mask_name) {
    std::vector<int> res;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open seed %s\n", path.c_str()); exit(1); }
    std::string line;
    while (std::getline(fin, line)) {
        std::istringstream iss(line);
        int c[7], cnt = 0;
        while (cnt < D && (iss >> c[cnt])) cnt++;
        if (cnt == D) {
            int u = h_encode(c, D);
            if (!h_is_masked(u, D, mask_name)) res.push_back(u);
        }
    }
    return res;
}

static void save_txt_witness(const std::string& path, const std::vector<int>& S, int D) {
    FILE* f = fopen(path.c_str(), "w");
    if (!f) { fprintf(stderr, "Cannot write %s\n", path.c_str()); exit(1); }
    for (int u : S) {
        int c[7]; h_decode(u, D, c);
        for (int i = 0; i < D; ++i) fprintf(f, "%d%s", c[i], (i + 1 < D) ? " " : "\n");
    }
    fclose(f);
}

int main(int argc, char** argv) {
    int D = 7;
    int fc_mode = 0;
    int B = 64;
    int rounds = 20;
    int steps = 12000;
    int target_sz = 999999;
    int scan_div = 4;
    uint64_t seed_val = 22701ULL;
    std::string mask_name = "none";
    std::string seed_path = "";
    std::string out_path  = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--d" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--fc" && i + 1 < argc) fc_mode = atoi(argv[++i]);
        else if (a == "--mask" && i + 1 < argc) mask_name = argv[++i];
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_sz = atoi(argv[++i]);
        else if (a == "--scan-div" && i + 1 < argc) scan_div = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seed-file" && i + 1 < argc) seed_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    if (D != 6 && D != 7) { fprintf(stderr, "D must be 6 or 7\n"); return 1; }
    int N = (D == 6) ? 117649 : 823543;
    int N_BASE = N / 7;
    int MAX_SLIST = (D == 6) ? MAX_SLIST_6 : MAX_SLIST_7;
    int fcnt_stride = (fc_mode == 0) ? 0 : ((fc_mode == 3) ? (D * N_BASE) : N_BASE);
    if (D == 6) scan_div = 1; // Always exact full scan for d=6!

    int active_cnt = 0;
    for (int u = 0; u < N; ++u) if (!h_is_masked(u, D, mask_name)) active_cnt++;

    printf("[c7_d7_d6_superfluid_forge] D=%d N=%d active=%d fc=%d mask=%s B=%d rounds=%d steps=%d scan_div=%d seed=%llu\n",
           D, N, active_cnt, fc_mode, mask_name.c_str(), B, rounds, steps, scan_div, (unsigned long long)seed_val);
    fflush(stdout);

    std::vector<int> init_seed;
    if (!seed_path.empty()) {
        init_seed = load_txt_seed(seed_path, D, mask_name);
        int sc = h_verify_is(init_seed, D, N, fc_mode, mask_name);
        printf("  Loaded seed %s (after mask): size=%zu conflicts=%d\n", seed_path.c_str(), init_seed.size(), sc);
        if (sc != 0) { fprintf(stderr, "Seed failed verification (code=%d)!\n", sc); return 1; }
    }

    std::vector<uint16_t> h_st((size_t)B * N, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N, 192);
    std::vector<uint8_t>  h_fcnt((size_t)B * std::max(1, fcnt_stride), 0);
    std::vector<int>      h_slist((size_t)B * MAX_SLIST, 0);
    std::vector<int>      h_sz(B, 0), h_edges(B, 0), h_best_sz(B, 0);
    std::vector<int>      h_best_verts((size_t)B * MAX_SLIST, 0);
    std::vector<uint64_t> h_rng(B, 0);

    uint64_t hrng = seed_val * 6364136223846793005ULL + 1442695040888963407ULL;
    for (int b = 0; b < B; ++b) {
        h_rng[b] = hrng_next(hrng) ^ ((uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL);
        std::vector<int> S;
        if (!init_seed.empty()) {
            S = init_seed;
            if (b > 0) {
                // Diversified kicks: some tiny (0..10 drops), some medium (10..80 drops)
                int max_dk = (b % 4 == 0) ? 4 : ((b % 4 == 1) ? 16 : ((b % 4 == 2) ? 48 : 120));
                int dk = (int)(hrng_next(hrng) % (uint64_t)std::max(1, max_dk));
                for (int k = 0; k < dk && S.size() > 16; ++k) {
                    size_t p = hrng_next(hrng) % S.size();
                    S[p] = S.back(); S.pop_back();
                }
            }
        } else {
            // Fast greedy cold start
            std::vector<uint8_t> blocked(N, 0);
            int P3B = (D == 6) ? 243 : 729;
            for (int t = 0; t < 40000 && (int)S.size() < MAX_SLIST - 2; ++t) {
                int u = (int)(hrng_next(hrng) % (uint64_t)N);
                if (blocked[u] || h_is_masked(u, D, mask_name)) continue;
                S.push_back(u);
                int ub = u / 7, uc = u % 7;
                int cb[7]; h_decode(ub, D - 1, cb);
                int cs[3] = {(uc + 6) % 7, uc, (uc + 1) % 7};
                for (int k = 0; k < P3B; ++k) {
                    int tmp = k, vb = 0;
                    for (int i = 0; i < D - 1; ++i) {
                        int nc = (cb[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3;
                        vb = vb * 7 + nc;
                    }
                    for (int j = 0; j < 3; ++j) blocked[vb * 7 + cs[j]] = 1;
                }
                if (fc_mode == 1) { for (int c = 0; c < 7; ++c) blocked[ub * 7 + c] = 1; }
            }
        }
        h_build_state(S, D, N, N_BASE, fc_mode, fcnt_stride, mask_name,
            &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
            (fcnt_stride > 0) ? &h_fcnt[(size_t)b * fcnt_stride] : nullptr,
            &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b]);
        h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    uint16_t *d_st; uint8_t *d_tb, *d_fcnt;
    int *d_slist, *d_sz, *d_edges, *d_best_sz, *d_best_verts;
    uint64_t *d_rng;
    size_t vram = (size_t)B * (N * 3 + fcnt_stride + MAX_SLIST * 8 + 64);
    printf("  Allocating %.2f MiB VRAM (limit <= 4096 MiB)...\n", vram / (1024.0 * 1024.0));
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

    for (int rd = 0; rd < rounds; ++rd) {
        if (D == 6) {
            c7_superfluid_kernel<6, 117649, 16807, MAX_SLIST_6><<<B, THREADS>>>(
                B, fc_mode, fcnt_stride, scan_div, d_st, d_tb, d_fcnt, d_slist,
                d_sz, d_edges, d_best_sz, d_best_verts, d_rng, steps, target_sz);
        } else {
            c7_superfluid_kernel<7, 823543, 117649, MAX_SLIST_7><<<B, THREADS>>>(
                B, fc_mode, fcnt_stride, scan_div, d_st, d_tb, d_fcnt, d_slist,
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

        // Harvest distinct elites
        for (int k = 0; k < std::min(B, 16); ++k) {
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
                if (diff < 8) { dup = true; break; }
            }
            if (!dup) {
                elite_pool.push_back(S);
                elite_bits.push_back(bits);
                elite_sz.push_back(sz);
            }
        }
        if (elite_pool.size() > 32) {
            std::vector<size_t> eo(elite_pool.size());
            for (size_t i = 0; i < eo.size(); ++i) eo[i] = i;
            std::sort(eo.begin(), eo.end(), [&](size_t a, size_t c){ return elite_sz[a] > elite_sz[c]; });
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int> ns;
            for (size_t i = 0; i < 32; ++i) {
                np.push_back(elite_pool[eo[i]]); nb.push_back(elite_bits[eo[i]]); ns.push_back(elite_sz[eo[i]]);
            }
            elite_pool.swap(np); elite_bits.swap(nb); elite_sz.swap(ns);
        }

        if (rd_best > global_best_sz) {
            int b0 = order[0];
            std::vector<int> cand(h_best_verts.begin() + (size_t)b0 * MAX_SLIST,
                                  h_best_verts.begin() + (size_t)b0 * MAX_SLIST + rd_best);
            int conf = h_verify_is(cand, D, N, fc_mode, mask_name);
            if (conf != 0) { fprintf(stderr, "CRITICAL: witness failed verification code=%d!\n", conf); return 2; }
            global_best_sz = rd_best;
            global_best_S = cand;
            if (!out_path.empty()) save_txt_witness(out_path, cand, D);
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("[rd %2d/%2d | %6.2fs] best=|S|=%d hits=%d elites=%zu\n",
               rd + 1, rounds, dt, global_best_sz, hits, elite_pool.size());
        fflush(stdout);
        if (global_best_sz >= target_sz) {
            printf("TARGET REACHED! (%d >= %d)\n", global_best_sz, target_sz);
            break;
        }

        // Between-round Bit-Sliced XOR+POPCOUNT Distant-Elite Crossover on bottom 40% of blocks!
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
                size_t p1 = hrng_next(hrng) % std::min<size_t>(elite_pool.size(), 8);
                size_t p2 = p1; int best_d = -1;
                for (size_t j = 0; j < elite_pool.size(); ++j) {
                    if (j == p1) continue;
                    int d = 0;
                    for (int w = 0; w < W64; ++w) d += __builtin_popcountll(elite_bits[p1][w] ^ elite_bits[j][w]);
                    d += (int)(hrng_next(hrng) & 63);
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
                // Fast O(|S|*3^D) conflict-free union respecting fiber caps
                for (int u : child) {
                    occ[u] = 1;
                    if (fc_mode == 1 || fc_mode == 2) fc_tmp[u / 7]++;
                    else if (fc_mode == 3) {
                        int c[7]; h_decode(u, D, c);
                        for (int ax = 0; ax < D; ++ax) {
                            int bi = 0; for (int i = 0; i < D; ++i) if (i != ax) bi = bi * 7 + c[i];
                            fc_tmp[ax * N_BASE + bi]++;
                        }
                    }
                }
                for (int u : symdiff) {
                    if (fc_mode == 1 || fc_mode == 2) { if (fc_tmp[u / 7] >= fc_mode) continue; }
                    else if (fc_mode == 3) {
                        int c[7]; h_decode(u, D, c);
                        bool fok = true;
                        for (int ax = 0; ax < D; ++ax) {
                            int bi = 0; for (int i = 0; i < D; ++i) if (i != ax) bi = bi * 7 + c[i];
                            if (fc_tmp[ax * N_BASE + bi] >= 2) { fok = false; break; }
                        }
                        if (!fok) continue;
                    }
                    int ub = u / 7, uc = u % 7;
                    int cb[7]; h_decode(ub, D - 1, cb);
                    int cs[3] = {(uc + 6) % 7, uc, (uc + 1) % 7};
                    bool adj = false;
                    for (int kk = 0; kk < P3B && !adj; ++kk) {
                        int tmp = kk, vb = 0;
                        for (int i = 0; i < D - 1; ++i) {
                            int nc = (cb[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3;
                            vb = vb * 7 + nc;
                        }
                        for (int j = 0; j < 3; ++j) if (occ[vb * 7 + cs[j]]) { adj = true; break; }
                    }
                    if (!adj) {
                        child.push_back(u);
                        occ[u] = 1;
                        if (fc_mode == 1 || fc_mode == 2) fc_tmp[u / 7]++;
                        else if (fc_mode == 3) {
                            int c[7]; h_decode(u, D, c);
                            for (int ax = 0; ax < D; ++ax) {
                                int bi = 0; for (int i = 0; i < D; ++i) if (i != ax) bi = bi * 7 + c[i];
                                fc_tmp[ax * N_BASE + bi]++;
                            }
                        }
                    }
                }
                // Clean occ & fc_tmp
                for (int u : child) {
                    occ[u] = 0;
                    if (fc_mode == 1 || fc_mode == 2) fc_tmp[u / 7] = 0;
                    else if (fc_mode == 3) {
                        int c[7]; h_decode(u, D, c);
                        for (int ax = 0; ax < D; ++ax) {
                            int bi = 0; for (int i = 0; i < D; ++i) if (i != ax) bi = bi * 7 + c[i];
                            fc_tmp[ax * N_BASE + bi] = 0;
                        }
                    }
                }
                int kick = 1 + (int)(hrng_next(hrng) & 7);
                for (int dk = 0; dk < kick && child.size() > 16; ++dk) {
                    size_t p = hrng_next(hrng) % child.size();
                    child[p] = child.back(); child.pop_back();
                }
                h_build_state(child, D, N, N_BASE, fc_mode, fcnt_stride, mask_name,
                    &h_st[(size_t)b * N], &h_tb[(size_t)b * N],
                    (fcnt_stride > 0) ? &h_fcnt[(size_t)b * fcnt_stride] : nullptr,
                    &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_edges[b]);
            }
            upload_all();
        }
    }

    printf("[DONE] D=%d fc=%d mask=%s FINAL best=|S|=%d (0 conflicts verified)\n",
           D, fc_mode, mask_name.c_str(), global_best_sz);

    cudaFree(d_st); cudaFree(d_tb); cudaFree(d_fcnt); cudaFree(d_slist);
    cudaFree(d_sz); cudaFree(d_edges); cudaFree(d_best_sz); cudaFree(d_best_verts); cudaFree(d_rng);
    return 0;
}
