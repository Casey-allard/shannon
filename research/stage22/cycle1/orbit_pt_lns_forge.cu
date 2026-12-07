/*
 * Stage 22 Cycle 1 — Wedge A Engine 1:
 * L2-Resident Bit-Sliced CUDA Replica-Exchange Parallel Tempering + Soft-Core Melting
 * + Exact Bitmask (2,1) & (k,2) Branch-and-Bound Tunneling + Multi-Vertex Ruin-LNS
 * + Optional Exact B_5-Invariant Lovasz Fourier Leakage (Delta_1 + Delta_2) Annealing.
 *
 * Architecture:
 *   - 1 CUDA Warp (32 threads) = 1 Replica!
 *   - Up to n <= 4,096 vertices: S_bits stored in 2 uint64_t registers per lane (s0, s1).
 *   - Up to M_modes <= 64 Fourier modes: mode sums stored in 4 float registers per lane.
 *   - Adjacency bitmatrix (<= 1.67 MB for n=3,269) & orbit characters 100% L2-resident on RTX 4090.
 *   - Exact generalized-Hamiltonian Replica Exchange across R=32 rungs via O(1) slot indirection.
 *   - Exact 32-bit bitmask Branch-and-Bound (k,2)-tunneling directly in shared memory.
 *
 * Strictly primal-only / Stage 22 hygiene compliant.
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
#include <chrono>

#define CHECK_CUDA(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

#define MAX_W 64
#define MAX_MODES 96
#define RUNG_N 32
#define WARPS_PER_BLOCK 4
#define BLOCK_THREADS (WARPS_PER_BLOCK * 32)

struct XorShift64 {
    uint64_t s;
    __device__ __forceinline__ uint64_t next() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        s = x;
        return x;
    }
    __device__ __forceinline__ uint32_t next32() { return (uint32_t)(next() >> 32); }
    __device__ __forceinline__ float nextf() { return (next32() >> 8) * (1.0f / 16777216.0f); }
    __device__ __forceinline__ int randint(int m) { return (int)(next() % (uint64_t)m); }
};

struct ReplicaState {
    uint64_t s_bits[MAX_W];      // 512 bytes
    float f_re[MAX_MODES];       // 256 bytes
    float f_im[MAX_MODES];       // 256 bytes
    int cur_W;
    int cur_C;                   // exact weighted conflict sum: sum_{u<v in S, uv in E} min(w_u, w_v)
    float cur_EF;                // raw sum_m mode_w[m] * |F_m|^2
    int cur_cnt;                 // number of vertices in S
    uint64_t rng;
};

struct LadderParams {
    float beta[RUNG_N];
    float lam[RUNG_N];
    float mu[RUNG_N];
};

__device__ __forceinline__ int warp_sum_int(int v) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) v += __shfl_down_sync(0xffffffffu, v, off);
    return __shfl_sync(0xffffffffu, v, 0);
}

__device__ __forceinline__ float warp_sum_float(float v) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) v += __shfl_down_sync(0xffffffffu, v, off);
    return __shfl_sync(0xffffffffu, v, 0);
}

__device__ __forceinline__ bool get_bit_reg(uint64_t s0, uint64_t s1, int v, int lane) {
    int w = v >> 6;
    int b = v & 63;
    int owner = w & 31;
    uint64_t word = (w < 32) ? s0 : s1;
    uint64_t val = __shfl_sync(0xffffffffu, word, owner);
    return (val >> b) & 1ULL;
}

__device__ __forceinline__ void toggle_bit_reg(uint64_t &s0, uint64_t &s1, int v, int lane) {
    int w = v >> 6;
    uint64_t mask = 1ULL << (v & 63);
    if (w < 32) {
        if (lane == w) s0 ^= mask;
    } else {
        if (lane == (w - 32)) s1 ^= mask;
    }
}

// Compute exact weighted conflict of vertex v with current S (excluding v itself if in S)
__device__ __forceinline__ int eval_conflict_w(
    int v, int wv, int W_used, int w_max, int has_small,
    uint64_t s0, uint64_t s1, uint64_t sm0, uint64_t sm1,
    const uint64_t* __restrict__ d_adj, const int* __restrict__ d_w, int lane
) {
    const uint64_t* row = d_adj + (size_t)v * MAX_W;
    uint64_t m0 = s0 & row[lane];
    uint64_t m1 = (W_used > 32) ? (s1 & row[32 + lane]) : 0ULL;
    // Clear self bit just in case (adj diagonal is 0, so already clear)
    int pen = 0;
    if (!has_small) {
        pen = (__popcll(m0) + __popcll(m1)) * wv;
    } else {
        uint64_t big0 = m0 & ~sm0;
        uint64_t big1 = m1 & ~sm1;
        pen = (__popcll(big0) + __popcll(big1)) * wv; // since w_u == w_max >= wv -> min(w_u, wv) = wv
        uint64_t small0 = m0 & sm0;
        while (small0) {
            int b = __ffsll(small0) - 1;
            small0 &= small0 - 1;
            int wu = d_w[(lane << 6) + b];
            pen += (wu < wv) ? wu : wv;
        }
        uint64_t small1 = m1 & sm1;
        while (small1) {
            int b = __ffsll(small1) - 1;
            small1 &= small1 - 1;
            int wu = d_w[((32 + lane) << 6) + b];
            pen += (wu < wv) ? wu : wv;
        }
    }
    return warp_sum_int(pen);
}

// Compute unweighted conflict count and extract up to 2 blocker IDs when count <= 2
__device__ __forceinline__ int eval_conflict_cnt_and_blockers(
    int v, int W_used, uint64_t s0, uint64_t s1,
    const uint64_t* __restrict__ d_adj, int lane, int &b1_out, int &b2_out
) {
    const uint64_t* row = d_adj + (size_t)v * MAX_W;
    uint64_t m0 = s0 & row[lane];
    uint64_t m1 = (W_used > 32) ? (s1 & row[32 + lane]) : 0ULL;
    int c_lane = __popcll(m0) + __popcll(m1);
    int c_tot = warp_sum_int(c_lane);
    if (c_tot == 1 || c_tot == 2) {
        // Extract local up to 2 vertices
        int l0 = -1, l1 = -1;
        if (m0) {
            int b = __ffsll(m0) - 1;
            l0 = (lane << 6) + b;
            uint64_t rem = m0 & (m0 - 1);
            if (rem) l1 = (lane << 6) + (__ffsll(rem) - 1);
        }
        if (m1) {
            int b = __ffsll(m1) - 1;
            int id = ((32 + lane) << 6) + b;
            if (l0 == -1) l0 = id; else l1 = id;
            uint64_t rem = m1 & (m1 - 1);
            if (rem && l1 == -1) l1 = ((32 + lane) << 6) + (__ffsll(rem) - 1);
        }
        unsigned mask_has = __ballot_sync(0xffffffffu, l0 != -1);
        int first_lane = __ffs(mask_has) - 1;
        int fb0 = __shfl_sync(0xffffffffu, l0, first_lane);
        int fb1 = __shfl_sync(0xffffffffu, l1, first_lane);
        if (c_tot == 1) {
            b1_out = fb0; b2_out = -1;
        } else {
            if (fb1 != -1) {
                b1_out = fb0; b2_out = fb1;
            } else {
                unsigned mask2 = mask_has & ~(1u << first_lane);
                int second_lane = __ffs(mask2) - 1;
                b1_out = fb0;
                b2_out = __shfl_sync(0xffffffffu, l0, second_lane);
            }
        }
    }
    return c_tot;
}

__device__ void try_update_global_best(
    int cur_W, int W_used, uint64_t s0, uint64_t s1, int lane,
    int* __restrict__ d_global_best_W,
    int* __restrict__ d_best_lock,
    uint64_t* __restrict__ d_global_best_bits
) {
    if (cur_W <= *d_global_best_W) return;
    int got_lock = 0;
    if (lane == 0) {
        while (atomicCAS(d_best_lock, 0, 1) != 0) {}
        if (cur_W > *d_global_best_W) {
            *d_global_best_W = cur_W;
            got_lock = 1;
        } else {
            atomicExch(d_best_lock, 0);
        }
    }
    got_lock = __shfl_sync(0xffffffffu, got_lock, 0);
    if (got_lock) {
        d_global_best_bits[lane] = s0;
        if (W_used > 32) d_global_best_bits[32 + lane] = s1;
        __threadfence();
        __syncwarp();
        if (lane == 0) atomicExch(d_best_lock, 0);
    }
}

// Kernel 1: Soft-Core Parallel Tempering Monte Carlo Sweeps (1 warp per replica)
__global__ void pt_mc_kernel(
    ReplicaState* __restrict__ states,
    const int* __restrict__ rung_to_slot,
    const LadderParams* __restrict__ lparams,
    int n_ladders, int n, int W_used, int M_modes, int w_max, int has_small,
    const uint64_t* __restrict__ d_adj,
    const int* __restrict__ d_w,
    const uint64_t* __restrict__ d_small_mask,
    const float* __restrict__ d_mw,
    const float* __restrict__ d_cre,
    const float* __restrict__ d_cim,
    int steps_per_epoch,
    int* __restrict__ d_global_best_W,
    int* __restrict__ d_best_lock,
    uint64_t* __restrict__ d_global_best_bits
) {
    int warp_global = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    int lane = threadIdx.x & 31;
    int total_warps = n_ladders * RUNG_N;
    if (warp_global >= total_warps) return;

    int ladder = warp_global / RUNG_N;
    int rung = warp_global % RUNG_N;
    int slot = rung_to_slot[ladder * RUNG_N + rung];
    ReplicaState* st = &states[slot];

    float beta = lparams[ladder].beta[rung];
    float lam  = lparams[ladder].lam[rung];
    float mu   = lparams[ladder].mu[rung];
    bool use_F = (M_modes > 0 && mu > 0.0f);

    uint64_t s0 = st->s_bits[lane];
    uint64_t s1 = (W_used > 32) ? st->s_bits[32 + lane] : 0ULL;
    uint64_t sm0 = has_small ? d_small_mask[lane] : 0ULL;
    uint64_t sm1 = (has_small && W_used > 32) ? d_small_mask[32 + lane] : 0ULL;

    float fr0 = 0.0f, fi0 = 0.0f, fr1 = 0.0f, fi1 = 0.0f, fr2 = 0.0f, fi2 = 0.0f;
    float mw0 = 0.0f, mw1 = 0.0f, mw2 = 0.0f;
    if (M_modes > 0) {
        fr0 = st->f_re[lane];
        fi0 = st->f_im[lane];
        mw0 = d_mw[lane];
        if (M_modes > 32) {
            fr1 = st->f_re[32 + lane];
            fi1 = st->f_im[32 + lane];
            mw1 = d_mw[32 + lane];
        }
        if (M_modes > 64) {
            fr2 = st->f_re[64 + lane];
            fi2 = st->f_im[64 + lane];
            mw2 = d_mw[64 + lane];
        }
    }

    int cur_W = st->cur_W;
    int cur_C = st->cur_C;
    int cur_cnt = st->cur_cnt;
    float cur_EF = st->cur_EF;

    XorShift64 rng;
    rng.s = st->rng;

    for (int step = 0; step < steps_per_epoch; ++step) {
        int v = 0;
        float u_rand = 0.0f;
        if (lane == 0) {
            v = rng.randint(n);
            u_rand = rng.nextf();
        }
        v = __shfl_sync(0xffffffffu, v, 0);
        u_rand = __shfl_sync(0xffffffffu, u_rand, 0);

        bool inS = get_bit_reg(s0, s1, v, lane);
        int sgn = inS ? -1 : +1;
        int wv = d_w[v];

        int cw = eval_conflict_w(v, wv, W_used, w_max, has_small, s0, s1, sm0, sm1, d_adj, d_w, lane);
        int new_W = cur_W + sgn * wv;
        int new_C = cur_C + sgn * cw;

        float dEF = 0.0f;
        float cr0 = 0.0f, ci0 = 0.0f, cr1 = 0.0f, ci1 = 0.0f, cr2 = 0.0f, ci2 = 0.0f;
        if (M_modes > 0) {
            size_t base = (size_t)v * MAX_MODES;
            cr0 = d_cre[base + lane];
            ci0 = d_cim[base + lane];
            if (M_modes > 32) {
                cr1 = d_cre[base + 32 + lane];
                ci1 = d_cim[base + 32 + lane];
            }
            if (M_modes > 64) {
                cr2 = d_cre[base + 64 + lane];
                ci2 = d_cim[base + 64 + lane];
            }
            if (use_F) {
                float d0 = mw0 * (2.0f * (float)sgn * (fr0 * cr0 + fi0 * ci0) + cr0 * cr0 + ci0 * ci0);
                float d1 = (M_modes > 32) ? mw1 * (2.0f * (float)sgn * (fr1 * cr1 + fi1 * ci1) + cr1 * cr1 + ci1 * ci1) : 0.0f;
                float d2 = (M_modes > 64) ? mw2 * (2.0f * (float)sgn * (fr2 * cr2 + fi2 * ci2) + cr2 * cr2 + ci2 * ci2) : 0.0f;
                dEF = warp_sum_float(d0 + d1 + d2);
            }
        }

        float old_H = -(float)cur_W + lam * (float)cur_C;
        float new_H = -(float)new_W + lam * (float)new_C;
        if (use_F) {
            float old_F = cur_EF / (float)(cur_W > 1 ? cur_W : 1);
            float new_EF = cur_EF + dEF;
            if (new_EF < 0.0f) new_EF = 0.0f;
            float new_F = new_EF / (float)(new_W > 1 ? new_W : 1);
            old_H += mu * old_F;
            new_H += mu * new_F;
        }
        float dH = new_H - old_H;
        bool accept = (dH <= 0.0f) || (u_rand < expf(-beta * dH));

        if (accept) {
            toggle_bit_reg(s0, s1, v, lane);
            cur_W = new_W;
            cur_C = new_C;
            cur_cnt += sgn;
            if (M_modes > 0) {
                fr0 += (float)sgn * cr0;
                fi0 += (float)sgn * ci0;
                if (M_modes > 32) { fr1 += (float)sgn * cr1; fi1 += (float)sgn * ci1; }
                if (M_modes > 64) { fr2 += (float)sgn * cr2; fi2 += (float)sgn * ci2; }
                if (use_F) {
                    cur_EF += dEF;
                    if (cur_EF < 0.0f) cur_EF = 0.0f;
                }
            }
            if (cur_C == 0 && cur_W > *d_global_best_W) {
                try_update_global_best(cur_W, W_used, s0, s1, lane, d_global_best_W, d_best_lock, d_global_best_bits);
            }
        }
    }

    if (M_modes > 0) {
        float e_lane = mw0 * (fr0 * fr0 + fi0 * fi0);
        if (M_modes > 32) e_lane += mw1 * (fr1 * fr1 + fi1 * fi1);
        if (M_modes > 64) e_lane += mw2 * (fr2 * fr2 + fi2 * fi2);
        cur_EF = warp_sum_float(e_lane);
    }

    st->s_bits[lane] = s0;
    if (W_used > 32) st->s_bits[32 + lane] = s1;
    if (M_modes > 0) {
        st->f_re[lane] = fr0;
        st->f_im[lane] = fi0;
        if (M_modes > 32) { st->f_re[32 + lane] = fr1; st->f_im[32 + lane] = fi1; }
        if (M_modes > 64) { st->f_re[64 + lane] = fr2; st->f_im[64 + lane] = fi2; }
    }
    if (lane == 0) {
        st->cur_W = cur_W;
        st->cur_C = cur_C;
        st->cur_cnt = cur_cnt;
        st->cur_EF = cur_EF;
        st->rng = rng.s;
    }
}

// Kernel 2: Exact Generalized-Hamiltonian Replica Exchange (1 thread per ladder!)
__global__ void pt_exchange_kernel(
    ReplicaState* __restrict__ states,
    int* __restrict__ rung_to_slot,
    const LadderParams* __restrict__ lparams,
    uint64_t* __restrict__ ex_rngs,
    int n_ladders, int parity, int M_modes,
    unsigned long long* __restrict__ ex_attempts,
    unsigned long long* __restrict__ ex_accepts
) {
    int ladder = blockIdx.x * blockDim.x + threadIdx.x;
    if (ladder >= n_ladders) return;

    XorShift64 rng;
    rng.s = ex_rngs[ladder];
    const LadderParams lp = lparams[ladder];
    int* r2s = rung_to_slot + ladder * RUNG_N;

    unsigned long long att = 0, acc = 0;
    for (int r = parity; r + 1 < RUNG_N; r += 2) {
        int sA = r2s[r];
        int sB = r2s[r + 1];
        float wA = (float)states[sA].cur_W, cA = (float)states[sA].cur_C;
        float fA = (M_modes > 0) ? states[sA].cur_EF / (wA > 1.0f ? wA : 1.0f) : 0.0f;
        float wB = (float)states[sB].cur_W, cB = (float)states[sB].cur_C;
        float fB = (M_modes > 0) ? states[sB].cur_EF / (wB > 1.0f ? wB : 1.0f) : 0.0f;

        float H_r_A  = -wA + lp.lam[r]     * cA + lp.mu[r]     * fA;
        float H_r_B  = -wB + lp.lam[r]     * cB + lp.mu[r]     * fB;
        float H_r1_A = -wA + lp.lam[r + 1] * cA + lp.mu[r + 1] * fA;
        float H_r1_B = -wB + lp.lam[r + 1] * cB + lp.mu[r + 1] * fB;

        float delta = lp.beta[r] * (H_r_B - H_r_A) + lp.beta[r + 1] * (H_r1_A - H_r1_B);
        att++;
        if (delta <= 0.0f || rng.nextf() < expf(-delta)) {
            r2s[r] = sB;
            r2s[r + 1] = sA;
            acc++;
        }
    }
    ex_rngs[ladder] = rng.s;
    atomicAdd(ex_attempts, att);
    atomicAdd(ex_accepts, acc);
}

// Fast exact 32-bit bitmask Maximum Weight Independent Set Branch-and-Bound (K <= 32)
__device__ void solve_mwis_32(
    int K, const uint32_t* sub_adj, const int* sub_w,
    uint32_t &best_mask, int &best_W, int max_nodes
) {
    // Iterative DFS stack (max depth 32)
    uint32_t st_cand[33];
    uint32_t st_cur[33];
    int st_w[33];
    int top = 0;

    uint32_t all_mask = (K == 32) ? 0xffffffffu : ((1u << K) - 1u);
    best_mask = 0u;
    best_W = 0;

    st_cand[0] = all_mask;
    st_cur[0] = 0u;
    st_w[0] = 0;
    top = 1;
    int nodes = 0;

    while (top > 0 && nodes < max_nodes) {
        top--;
        uint32_t cand = st_cand[top];
        uint32_t cur = st_cur[top];
        int cw = st_w[top];
        nodes++;

        if (cand == 0u) {
            if (cw > best_W) { best_W = cw; best_mask = cur; }
            continue;
        }
        // Fast upper bound: sum of weights of all remaining candidates
        int rem_sum = 0;
        uint32_t tmp = cand;
        while (tmp) {
            int b = __ffs(tmp) - 1;
            tmp &= tmp - 1;
            rem_sum += sub_w[b];
        }
        if (cw + rem_sum <= best_W) continue;

        // Pick highest-weight vertex in cand (or lowest degree)
        int v = __ffs(cand) - 1;
        uint32_t vbit = 1u << v;
        uint32_t cand_without = cand & ~vbit;

        // Branch 1: exclude v (push first so include is explored first!)
        if (cand_without) {
            st_cand[top] = cand_without;
            st_cur[top] = cur;
            st_w[top] = cw;
            top++;
        } else if (cw > best_W) {
            best_W = cw; best_mask = cur;
        }
        // Branch 2: include v
        uint32_t cand_with = cand_without & ~sub_adj[v];
        int nw = cw + sub_w[v];
        if (cand_with) {
            st_cand[top] = cand_with;
            st_cur[top] = cur | vbit;
            st_w[top] = nw;
            top++;
        } else if (nw > best_W) {
            best_W = nw; best_mask = cur | vbit;
        }
    }
}

// Helper: full recompute of W, C, cnt, and Fourier sums from s0, s1 (100% drift-free!)
__device__ void recompute_observables(
    int n, int W_used, int M_modes, int w_max, int has_small,
    uint64_t s0, uint64_t s1, uint64_t sm0, uint64_t sm1,
    const uint64_t* __restrict__ d_adj, const int* __restrict__ d_w,
    const float* __restrict__ d_mw, const float* __restrict__ d_cre, const float* __restrict__ d_cim,
    int lane, int &out_W, int &out_C, int &out_cnt,
    float &fr0, float &fi0, float &fr1, float &fi1, float &fr2, float &fi2, float &out_EF
) {
    int loc_W = 0, loc_cnt = 0;
    uint64_t t0 = s0;
    while (t0) { int b = __ffsll(t0) - 1; t0 &= t0 - 1; loc_W += d_w[(lane << 6) + b]; loc_cnt++; }
    uint64_t t1 = (W_used > 32) ? s1 : 0ULL;
    while (t1) { int b = __ffsll(t1) - 1; t1 &= t1 - 1; loc_W += d_w[((32 + lane) << 6) + b]; loc_cnt++; }
    out_W = warp_sum_int(loc_W);
    out_cnt = warp_sum_int(loc_cnt);

    int tot_C2 = 0;
    fr0 = 0.0f; fi0 = 0.0f; fr1 = 0.0f; fi1 = 0.0f; fr2 = 0.0f; fi2 = 0.0f;
    for (int w = 0; w < W_used; ++w) {
        int owner = w & 31;
        uint64_t word = __shfl_sync(0xffffffffu, (w < 32) ? s0 : s1, owner);
        while (word) {
            int b = __ffsll(word) - 1;
            word &= word - 1;
            int v = (w << 6) + b;
            tot_C2 += eval_conflict_w(v, d_w[v], W_used, w_max, has_small, s0, s1, sm0, sm1, d_adj, d_w, lane);
            if (M_modes > 0) {
                size_t base = (size_t)v * MAX_MODES;
                fr0 += d_cre[base + lane];
                fi0 += d_cim[base + lane];
                if (M_modes > 32) { fr1 += d_cre[base + 32 + lane]; fi1 += d_cim[base + 32 + lane]; }
                if (M_modes > 64) { fr2 += d_cre[base + 64 + lane]; fi2 += d_cim[base + 64 + lane]; }
            }
        }
    }
    out_C = tot_C2 >> 1;
    if (M_modes > 0) {
        float e_lane = d_mw[lane] * (fr0 * fr0 + fi0 * fi0);
        if (M_modes > 32) e_lane += d_mw[32 + lane] * (fr1 * fr1 + fi1 * fi1);
        if (M_modes > 64) e_lane += d_mw[64 + lane] * (fr2 * fr2 + fi2 * fi2);
        out_EF = warp_sum_float(e_lane);
    } else {
        out_EF = 0.0f;
    }
}

// Kernel 3: Cold-Rung Exact Repair + (1,1)/(2,1) Polish + Exact (k,2) Bitmask B&B Tunneling + Ruin-LNS
__global__ void cold_tunnel_lns_kernel(
    ReplicaState* __restrict__ states,
    const int* __restrict__ rung_to_slot,
    int n_ladders, int cold_start_rung, int n, int W_used, int M_modes, int w_max, int has_small,
    const uint64_t* __restrict__ d_adj,
    const int* __restrict__ d_w,
    const uint64_t* __restrict__ d_small_mask,
    const float* __restrict__ d_mw,
    const float* __restrict__ d_cre,
    const float* __restrict__ d_cim,
    int k2_trials, int do_lns,
    int* __restrict__ d_global_best_W,
    int* __restrict__ d_best_lock,
    uint64_t* __restrict__ d_global_best_bits
) {
    int warp_in_block = threadIdx.x >> 5;
    int lane = threadIdx.x & 31;
    int cold_count = RUNG_N - cold_start_rung;
    int warp_global = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    if (warp_global >= n_ladders * cold_count) return;

    int ladder = warp_global / cold_count;
    int rung = cold_start_rung + (warp_global % cold_count);
    int slot = rung_to_slot[ladder * RUNG_N + rung];
    ReplicaState* st = &states[slot];

    __shared__ int sm_cand[WARPS_PER_BLOCK][32];
    __shared__ int sm_cand_w[WARPS_PER_BLOCK][32];
    __shared__ uint32_t sm_sub_adj[WARPS_PER_BLOCK][32];
    __shared__ int sm_k[WARPS_PER_BLOCK];
    __shared__ int sm_b2_pairs[WARPS_PER_BLOCK][64]; // up to 32 (b1, b2) pairs from blk==2 scan
    __shared__ int sm_nb2[WARPS_PER_BLOCK];
    __shared__ int sm_S_list[WARPS_PER_BLOCK][512];  // members of S (size <= 512)
    __shared__ int sm_nS[WARPS_PER_BLOCK];

    uint64_t s0 = st->s_bits[lane];
    uint64_t s1 = (W_used > 32) ? st->s_bits[32 + lane] : 0ULL;
    uint64_t sm0 = has_small ? d_small_mask[lane] : 0ULL;
    uint64_t sm1 = (has_small && W_used > 32) ? d_small_mask[32 + lane] : 0ULL;

    XorShift64 rng;
    rng.s = st->rng;

    // Helper lambda-style macros via inline loops:
    // Step 0: Repair any conflicts (C > 0) to strict feasibility (C == 0)
    if (st->cur_C > 0) {
        // Iteratively remove the member v in S with highest (conflicts / w_v)
        for (int rep_it = 0; rep_it < 128; ++rep_it) {
            int worst_v = -1;
            float worst_score = 0.0f;
            for (int w = 0; w < W_used; ++w) {
                int owner = w & 31;
                uint64_t word = __shfl_sync(0xffffffffu, (w < 32) ? s0 : s1, owner);
                while (word) {
                    int b = __ffsll(word) - 1;
                    word &= word - 1;
                    int v = (w << 6) + b;
                    int b1 = -1, b2 = -1;
                    int c = eval_conflict_cnt_and_blockers(v, W_used, s0, s1, d_adj, lane, b1, b2);
                    if (c > 0) {
                        float sc = (float)c / (float)d_w[v];
                        if (sc > worst_score) { worst_score = sc; worst_v = v; }
                    }
                }
            }
            if (worst_v == -1) break;
            toggle_bit_reg(s0, s1, worst_v, lane);
        }
    }

    // Save snapshot before LNS if doing LNS
    uint64_t save_s0 = s0, save_s1 = s1;
    int save_W = 0;
    {
        int lw = 0;
        uint64_t t0 = s0; while (t0) { int b = __ffsll(t0)-1; t0 &= t0-1; lw += d_w[(lane<<6)+b]; }
        uint64_t t1 = (W_used > 32) ? s1 : 0ULL; while (t1) { int b = __ffsll(t1)-1; t1 &= t1-1; lw += d_w[((32+lane)<<6)+b]; }
        save_W = warp_sum_int(lw);
    }

    // Optional Multi-Vertex Ruin on the 4 coldest rungs
    if (do_lns && rung >= RUNG_N - 4) {
        // Extract members of S into sm_S_list
        if (lane == 0) sm_nS[warp_in_block] = 0;
        __syncwarp();
        for (int w = 0; w < W_used; ++w) {
            int owner = w & 31;
            uint64_t word = __shfl_sync(0xffffffffu, (w < 32) ? s0 : s1, owner);
            if (lane == 0) {
                while (word) {
                    int b = __ffsll(word) - 1;
                    word &= word - 1;
                    int pos = sm_nS[warp_in_block];
                    if (pos < 512) { sm_S_list[warp_in_block][pos] = (w << 6) + b; sm_nS[warp_in_block] = pos + 1; }
                }
            }
        }
        __syncwarp();
        int nS = sm_nS[warp_in_block];
        if (nS >= 8) {
            int k_ruin = 0;
            int mode_ball = 0;
            int center_v = 0;
            if (lane == 0) {
                k_ruin = 3 + rng.randint(10); // 3..12 vertices ruined
                if (k_ruin > nS / 2) k_ruin = nS / 2;
                mode_ball = rng.randint(2);
                center_v = rng.randint(n);
            }
            k_ruin = __shfl_sync(0xffffffffu, k_ruin, 0);
            mode_ball = __shfl_sync(0xffffffffu, mode_ball, 0);
            center_v = __shfl_sync(0xffffffffu, center_v, 0);

            if (mode_ball) {
                // Evict members of S adjacent to center_v (2-hop ball in Q!), plus random up to k_ruin
                const uint64_t* crow = d_adj + (size_t)center_v * MAX_W;
                uint64_t hit0 = s0 & crow[lane];
                uint64_t hit1 = (W_used > 32) ? (s1 & crow[32 + lane]) : 0ULL;
                int n_hit = warp_sum_int(__popcll(hit0) + __popcll(hit1));
                if (n_hit >= 2 && n_hit <= 16) {
                    s0 &= ~hit0;
                    s1 &= ~hit1;
                } else {
                    mode_ball = 0;
                }
            }
            if (!mode_ball) {
                for (int r = 0; r < k_ruin; ++r) {
                    int ev = 0;
                    if (lane == 0) ev = sm_S_list[warp_in_block][rng.randint(nS)];
                    ev = __shfl_sync(0xffffffffu, ev, 0);
                    if (get_bit_reg(s0, s1, ev, lane)) toggle_bit_reg(s0, s1, ev, lane);
                }
            }
        }
    }

    // Step 1: Randomized Greedy Fill of ALL free (blk==0) vertices + (1,1) gain scan + collect blk==2 pairs!
    int cur_W = 0;
    {
        int lw = 0;
        uint64_t t0 = s0; while (t0) { int b = __ffsll(t0)-1; t0 &= t0-1; lw += d_w[(lane<<6)+b]; }
        uint64_t t1 = (W_used > 32) ? s1 : 0ULL; while (t1) { int b = __ffsll(t1)-1; t1 &= t1-1; lw += d_w[((32+lane)<<6)+b]; }
        cur_W = warp_sum_int(lw);
    }

    int start_v = 0;
    if (lane == 0) start_v = rng.randint(n);
    start_v = __shfl_sync(0xffffffffu, start_v, 0);

    // Greedy fill pass (random cyclic offset)
    for (int pass = 0; pass < 2; ++pass) {
        int added = 0;
        if (lane == 0) sm_nb2[warp_in_block] = 0;
        __syncwarp();
        for (int i = 0; i < n; ++i) {
            int v = start_v + i;
            if (v >= n) v -= n;
            if (get_bit_reg(s0, s1, v, lane)) continue;
            int b1 = -1, b2 = -1;
            int c = eval_conflict_cnt_and_blockers(v, W_used, s0, s1, d_adj, lane, b1, b2);
            if (c == 0) {
                toggle_bit_reg(s0, s1, v, lane);
                cur_W += d_w[v];
                added++;
            } else if (c == 1) {
                // Positive (1,1) swap immediately!
                if (d_w[v] > d_w[b1]) {
                    toggle_bit_reg(s0, s1, b1, lane);
                    toggle_bit_reg(s0, s1, v, lane);
                    cur_W += d_w[v] - d_w[b1];
                    added++;
                }
            } else if (c == 2 && pass == 0) {
                if (lane == 0) {
                    int idx = sm_nb2[warp_in_block];
                    if (idx < 32) {
                        sm_b2_pairs[warp_in_block][2 * idx] = b1;
                        sm_b2_pairs[warp_in_block][2 * idx + 1] = b2;
                        sm_nb2[warp_in_block] = idx + 1;
                    }
                }
            }
        }
        if (added == 0) break;
    }

    // Step 2: Exact Bitmask (k, 2)-Tunneling Trials (and exact (k, 1) subsumed when b2 == b1!)
    for (int tr = 0; tr < k2_trials; ++tr) {
        // Refresh S_list
        if (lane == 0) sm_nS[warp_in_block] = 0;
        __syncwarp();
        for (int w = 0; w < W_used; ++w) {
            int owner = w & 31;
            uint64_t word = __shfl_sync(0xffffffffu, (w < 32) ? s0 : s1, owner);
            if (lane == 0) {
                while (word) {
                    int b = __ffsll(word) - 1;
                    word &= word - 1;
                    int pos = sm_nS[warp_in_block];
                    if (pos < 512) { sm_S_list[warp_in_block][pos] = (w << 6) + b; sm_nS[warp_in_block] = pos + 1; }
                }
            }
        }
        __syncwarp();
        int nS = sm_nS[warp_in_block];
        if (nS < 2) break;

        int b1 = -1, b2 = -1;
        int is_k1 = 0;
        if (lane == 0) {
            int nb2 = sm_nb2[warp_in_block];
            int rtype = rng.randint(10);
            if (rtype < 3) {
                // Exact (k, 1) tunnel: remove 1 vertex b1
                b1 = sm_S_list[warp_in_block][rng.randint(nS)];
                b2 = -1;
                is_k1 = 1;
            } else if (rtype < 8 && nb2 > 0) {
                // Targeted (k, 2) from blk==2 shared blockers!
                int pi = rng.randint(nb2);
                b1 = sm_b2_pairs[warp_in_block][2 * pi];
                b2 = sm_b2_pairs[warp_in_block][2 * pi + 1];
            } else {
                int i1 = rng.randint(nS);
                int i2 = rng.randint(nS - 1);
                if (i2 >= i1) i2++;
                b1 = sm_S_list[warp_in_block][i1];
                b2 = sm_S_list[warp_in_block][i2];
            }
        }
        b1 = __shfl_sync(0xffffffffu, b1, 0);
        b2 = __shfl_sync(0xffffffffu, b2, 0);
        is_k1 = __shfl_sync(0xffffffffu, is_k1, 0);

        if (!get_bit_reg(s0, s1, b1, lane)) continue;
        if (!is_k1 && (b2 < 0 || b2 == b1 || !get_bit_reg(s0, s1, b2, lane))) {
            is_k1 = 1; b2 = -1;
        }

        // Temporarily remove b1 (and b2)
        toggle_bit_reg(s0, s1, b1, lane);
        int rem_W = d_w[b1];
        if (!is_k1) { toggle_bit_reg(s0, s1, b2, lane); rem_W += d_w[b2]; }

        // Scan ALL vertices v in [0..n) for newly freed (blk == 0) candidates!
        // Warp-parallel: each lane checks different vertices? Wait: eval_conflict needs full warp!
        // Even better: candidate v must be adjacent to b1 OR b2 (or be b1/b2)!
        // THAT'S ONLY ~200-450 VERTICES INSTEAD OF 3,269!! (10x FASTER!!)
        const uint64_t* row1 = d_adj + (size_t)b1 * MAX_W;
        uint64_t u0 = row1[lane];
        uint64_t u1 = (W_used > 32) ? row1[32 + lane] : 0ULL;
        if (!is_k1) {
            const uint64_t* row2 = d_adj + (size_t)b2 * MAX_W;
            u0 |= row2[lane];
            if (W_used > 32) u1 |= row2[32 + lane];
        }
        // Include b1 and b2 themselves, exclude remaining S
        u0 &= ~s0;
        u1 &= ~s1;
        if (lane == (b1 >> 6)) u0 |= (1ULL << (b1 & 63));
        else if (W_used > 32 && lane == ((b1 >> 6) - 32)) u1 |= (1ULL << (b1 & 63));
        if (!is_k1) {
            if (lane == (b2 >> 6)) u0 |= (1ULL << (b2 & 63));
            else if (W_used > 32 && lane == ((b2 >> 6) - 32)) u1 |= (1ULL << (b2 & 63));
        }

        if (lane == 0) sm_k[warp_in_block] = 0;
        __syncwarp();

        // Check every bit in (u0, u1): ONLY ~200-400 candidates!
        for (int w = 0; w < W_used; ++w) {
            int owner = w & 31;
            uint64_t word = __shfl_sync(0xffffffffu, (w < 32) ? u0 : u1, owner);
            while (word) {
                int bit = __ffsll(word) - 1;
                word &= word - 1;
                int v = (w << 6) + bit;
                const uint64_t* vrow = d_adj + (size_t)v * MAX_W;
                int blocked = __any_sync(0xffffffffu, (s0 & vrow[lane]) != 0ULL || ((W_used > 32) && (s1 & vrow[32 + lane]) != 0ULL));
                if (!blocked) {
                    if (lane == 0) {
                        int k = sm_k[warp_in_block];
                        if (k < 32) {
                            sm_cand[warp_in_block][k] = v;
                            sm_cand_w[warp_in_block][k] = d_w[v];
                            sm_k[warp_in_block] = k + 1;
                        }
                    }
                }
            }
        }
        __syncwarp();
        int K = sm_k[warp_in_block];

        // Build K x K sub-adjacency bitmask in parallel across lanes!
        if (K >= 2) {
            if (lane < K) {
                int u = sm_cand[warp_in_block][lane];
                const uint64_t* urow = d_adj + (size_t)u * MAX_W;
                uint32_t mask = 0u;
                for (int j = 0; j < K; ++j) {
                    int vj = sm_cand[warp_in_block][j];
                    if ((urow[vj >> 6] >> (vj & 63)) & 1ULL) mask |= (1u << j);
                }
                sm_sub_adj[warp_in_block][lane] = mask;
            }
            __syncwarp();

            uint32_t best_mask = 0u;
            int best_sub_W = 0;
            int accept_sub = 0;
            if (lane == 0) {
                solve_mwis_32(K, sm_sub_adj[warp_in_block], sm_cand_w[warp_in_block], best_mask, best_sub_W, 4096);
                if (best_sub_W > rem_W) accept_sub = 1;
                else if (best_sub_W == rem_W && rng.randint(100) < 40) accept_sub = 1;
            }
            accept_sub = __shfl_sync(0xffffffffu, accept_sub, 0);
            best_mask = __shfl_sync(0xffffffffu, best_mask, 0);
            best_sub_W = __shfl_sync(0xffffffffu, best_sub_W, 0);

            if (accept_sub && best_mask != 0u) {
                for (int j = 0; j < K; ++j) {
                    if ((best_mask >> j) & 1u) {
                        toggle_bit_reg(s0, s1, sm_cand[warp_in_block][j], lane);
                    }
                }
                cur_W = cur_W - rem_W + best_sub_W;
            } else {
                // Restore b1, b2
                toggle_bit_reg(s0, s1, b1, lane);
                if (!is_k1) toggle_bit_reg(s0, s1, b2, lane);
            }
        } else {
            // Restore b1, b2
            toggle_bit_reg(s0, s1, b1, lane);
            if (!is_k1) toggle_bit_reg(s0, s1, b2, lane);
        }
    }

    // If LNS degraded cur_W relative to save_W on coldest rung, revert with prob 85%
    if (do_lns && rung >= RUNG_N - 4 && cur_W < save_W) {
        int revert = 0;
        if (lane == 0) revert = (rng.randint(100) < 85);
        revert = __shfl_sync(0xffffffffu, revert, 0);
        if (revert) { s0 = save_s0; s1 = save_s1; cur_W = save_W; }
    }

    // Recompute exact observables (0 drift!) and record global best!
    int out_W = 0, out_C = 0, out_cnt = 0;
    float fr0 = 0.0f, fi0 = 0.0f, fr1 = 0.0f, fi1 = 0.0f, fr2 = 0.0f, fi2 = 0.0f, out_EF = 0.0f;
    recompute_observables(
        n, W_used, M_modes, w_max, has_small, s0, s1, sm0, sm1,
        d_adj, d_w, d_mw, d_cre, d_cim, lane,
        out_W, out_C, out_cnt, fr0, fi0, fr1, fi1, fr2, fi2, out_EF
    );

    if (out_C == 0 && out_W > *d_global_best_W) {
        try_update_global_best(out_W, W_used, s0, s1, lane, d_global_best_W, d_best_lock, d_global_best_bits);
    }

    st->s_bits[lane] = s0;
    if (W_used > 32) st->s_bits[32 + lane] = s1;
    if (M_modes > 0) {
        st->f_re[lane] = fr0;
        st->f_im[lane] = fi0;
        if (M_modes > 32) { st->f_re[32 + lane] = fr1; st->f_im[32 + lane] = fi1; }
        if (M_modes > 64) { st->f_re[64 + lane] = fr2; st->f_im[64 + lane] = fi2; }
    }
    if (lane == 0) {
        st->cur_W = out_W;
        st->cur_C = out_C;
        st->cur_cnt = out_cnt;
        st->cur_EF = out_EF;
        st->rng = rng.s;
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <graph.gbin> [--ladders 128] [--epochs 2000] [--steps 2000] [--k2 16] "
                        "[--t_hot 8.0] [--t_cold 0.15] [--lam_hot 1.05] [--lam_cold 1.60] "
                        "[--mu_hot 0.0] [--mu_mode 1] [--target 999999] [--seed 42] [--out best.txt]\n", argv[0]);
        return 1;
    }

    std::string gpath = argv[1];
    int n_ladders = 128;
    int epochs = 2000;
    int steps = 2000;
    int k2_trials = 16;
    float t_hot = 8.0f;
    float t_cold = 0.15f;
    float lam_hot = 1.05f;
    float lam_cold = 1.60f;
    float mu_hot = 0.0f;
    int mu_mode = 1; // 0: all zero, 1: half zero / half annealed, 2: all annealed
    int target = 999999;
    uint64_t seed = 42;
    std::string out_path = "";

    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--ladders" && i + 1 < argc) n_ladders = atoi(argv[++i]);
        else if (a == "--epochs" && i + 1 < argc) epochs = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--k2" && i + 1 < argc) k2_trials = atoi(argv[++i]);
        else if (a == "--t_hot" && i + 1 < argc) t_hot = (float)atof(argv[++i]);
        else if (a == "--t_cold" && i + 1 < argc) t_cold = (float)atof(argv[++i]);
        else if (a == "--lam_hot" && i + 1 < argc) lam_hot = (float)atof(argv[++i]);
        else if (a == "--lam_cold" && i + 1 < argc) lam_cold = (float)atof(argv[++i]);
        else if (a == "--mu_hot" && i + 1 < argc) mu_hot = (float)atof(argv[++i]);
        else if (a == "--mu_mode" && i + 1 < argc) mu_mode = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    // Load binary graph
    FILE* f = fopen(gpath.c_str(), "rb");
    if (!f) { fprintf(stderr, "Cannot open %s\n", gpath.c_str()); return 1; }
    int32_t n = 0, W = 0, M_modes = 0;
    if (fread(&n, 4, 1, f) != 1 || fread(&W, 4, 1, f) != 1 || fread(&M_modes, 4, 1, f) != 1) {
        fprintf(stderr, "Header read error\n"); return 1;
    }
    if (n <= 0 || W > MAX_W || M_modes > MAX_MODES) {
        fprintf(stderr, "Unsupported dims: n=%d W=%d M=%d\n", n, W, M_modes); return 1;
    }
    std::vector<int32_t> h_w(n);
    std::vector<uint64_t> raw_adj((size_t)n * W);
    if ((int)fread(h_w.data(), 4, n, f) != n) return 1;
    if ((size_t)fread(raw_adj.data(), 8, (size_t)n * W, f) != (size_t)n * W) return 1;

    std::vector<float> h_mw(MAX_MODES, 0.0f);
    std::vector<float> h_cre((size_t)n * MAX_MODES, 0.0f);
    std::vector<float> h_cim((size_t)n * MAX_MODES, 0.0f);
    if (M_modes > 0) {
        if ((int)fread(h_mw.data(), 4, M_modes, f) != M_modes) return 1;
        std::vector<float> tmp_re((size_t)n * M_modes), tmp_im((size_t)n * M_modes);
        if ((size_t)fread(tmp_re.data(), 4, (size_t)n * M_modes, f) != (size_t)n * M_modes) return 1;
        if ((size_t)fread(tmp_im.data(), 4, (size_t)n * M_modes, f) != (size_t)n * M_modes) return 1;
        for (int i = 0; i < n; ++i) {
            for (int m = 0; m < M_modes; ++m) {
                h_cre[(size_t)i * MAX_MODES + m] = tmp_re[(size_t)i * M_modes + m];
                h_cim[(size_t)i * MAX_MODES + m] = tmp_im[(size_t)i * M_modes + m];
            }
        }
    }
    fclose(f);

    // Pad adjacency rows to MAX_W = 64
    std::vector<uint64_t> h_adj((size_t)n * MAX_W, 0ULL);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < W; ++j) h_adj[(size_t)i * MAX_W + j] = raw_adj[(size_t)i * W + j];
    }

    int w_max = 0;
    for (int i = 0; i < n; ++i) if (h_w[i] > w_max) w_max = h_w[i];
    std::vector<uint64_t> h_small_mask(MAX_W, 0ULL);
    int has_small = 0;
    for (int i = 0; i < n; ++i) {
        if (h_w[i] < w_max) {
            h_small_mask[i >> 6] |= (1ULL << (i & 63));
            has_small = 1;
        }
    }

    printf("[PT-FORGE] graph=%s n=%d W=%d M_modes=%d w_max=%d has_small=%d ladders=%d (replicas=%d) "
           "epochs=%d steps=%d k2=%d T=[%.2f..%.2f] lam=[%.2f..%.2f] mu_hot=%.2f(mode=%d) target=%d\n",
           gpath.c_str(), n, W, M_modes, w_max, has_small, n_ladders, n_ladders * RUNG_N,
           epochs, steps, k2_trials, t_hot, t_cold, lam_hot, lam_cold, mu_hot, mu_mode, target);
    fflush(stdout);

    // Initialize replica states (cold-start empty!) & ladder parameters
    int total_reps = n_ladders * RUNG_N;
    std::vector<ReplicaState> h_states(total_reps);
    memset(h_states.data(), 0, sizeof(ReplicaState) * total_reps);
    std::vector<int> h_r2s(total_reps);
    std::vector<LadderParams> h_lp(n_ladders);
    std::vector<uint64_t> h_ex_rng(n_ladders);

    for (int l = 0; l < n_ladders; ++l) {
        h_ex_rng[l] = (seed ^ 0x9e3779b97f4a7c15ULL) + (uint64_t)(l + 1) * 0xbf58476d1ce4e5b9ULL;
        bool use_mu_l = (mu_mode == 2) || (mu_mode == 1 && (l & 1));
        float mu_scale = use_mu_l ? mu_hot * (0.5f + 1.0f * (float)(l % 4) / 3.0f) : 0.0f;
        // Slight diversity across ladders in T_hot and lam_hot
        float th_l = t_hot * (0.75f + 0.50f * (float)(l % 5) / 4.0f);
        for (int r = 0; r < RUNG_N; ++r) {
            int slot = l * RUNG_N + r;
            h_r2s[slot] = slot;
            h_states[slot].rng = (seed * 6364136223846793005ULL + 1442695040888963407ULL)
                                 ^ ((uint64_t)(slot + 1) * 0x517cc1b727220a95ULL);
            if (h_states[slot].rng == 0) h_states[slot].rng = 123456789ULL + slot;

            float frac = (float)r / (float)(RUNG_N - 1);
            float T = th_l * powf(t_cold / th_l, frac);
            h_lp[l].beta[r] = 1.0f / T;
            h_lp[l].lam[r] = lam_hot + (lam_cold - lam_hot) * frac;
            // Anneal Fourier coupling smoothly to 0 on the 4 coldest rungs (r >= 28)
            float mu_r = 0.0f;
            if (r < 28 && mu_scale > 0.0f) {
                float mf = 1.0f - (float)r / 28.0f;
                mu_r = mu_scale * mf;
            }
            h_lp[l].mu[r] = mu_r;
        }
    }

    // Allocate device memory
    uint64_t *d_adj = nullptr, *d_small_mask = nullptr, *d_global_best_bits = nullptr, *d_ex_rng = nullptr;
    int *d_w = nullptr, *d_r2s = nullptr, *d_global_best_W = nullptr, *d_best_lock = nullptr;
    float *d_mw = nullptr, *d_cre = nullptr, *d_cim = nullptr;
    ReplicaState* d_states = nullptr;
    LadderParams* d_lp = nullptr;
    unsigned long long *d_ex_att = nullptr, *d_ex_acc = nullptr;

    CHECK_CUDA(cudaMalloc(&d_adj, (size_t)n * MAX_W * sizeof(uint64_t)));
    CHECK_CUDA(cudaMalloc(&d_w, (size_t)n * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_small_mask, MAX_W * sizeof(uint64_t)));
    CHECK_CUDA(cudaMalloc(&d_mw, MAX_MODES * sizeof(float)));
    CHECK_CUDA(cudaMalloc(&d_cre, (size_t)n * MAX_MODES * sizeof(float)));
    CHECK_CUDA(cudaMalloc(&d_cim, (size_t)n * MAX_MODES * sizeof(float)));
    CHECK_CUDA(cudaMalloc(&d_states, (size_t)total_reps * sizeof(ReplicaState)));
    CHECK_CUDA(cudaMalloc(&d_r2s, (size_t)total_reps * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_lp, (size_t)n_ladders * sizeof(LadderParams)));
    CHECK_CUDA(cudaMalloc(&d_ex_rng, (size_t)n_ladders * sizeof(uint64_t)));
    CHECK_CUDA(cudaMalloc(&d_global_best_W, sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_lock, sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_global_best_bits, MAX_W * sizeof(uint64_t)));
    CHECK_CUDA(cudaMalloc(&d_ex_att, sizeof(unsigned long long)));
    CHECK_CUDA(cudaMalloc(&d_ex_acc, sizeof(unsigned long long)));

    CHECK_CUDA(cudaMemcpy(d_adj, h_adj.data(), (size_t)n * MAX_W * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_w, h_w.data(), (size_t)n * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_small_mask, h_small_mask.data(), MAX_W * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_mw, h_mw.data(), MAX_MODES * sizeof(float), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_cre, h_cre.data(), (size_t)n * MAX_MODES * sizeof(float), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_cim, h_cim.data(), (size_t)n * MAX_MODES * sizeof(float), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_states, h_states.data(), (size_t)total_reps * sizeof(ReplicaState), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_r2s, h_r2s.data(), (size_t)total_reps * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_lp, h_lp.data(), (size_t)n_ladders * sizeof(LadderParams), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_ex_rng, h_ex_rng.data(), (size_t)n_ladders * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemset(d_global_best_W, 0, sizeof(int)));
    CHECK_CUDA(cudaMemset(d_best_lock, 0, sizeof(int)));
    CHECK_CUDA(cudaMemset(d_global_best_bits, 0, MAX_W * sizeof(uint64_t)));
    CHECK_CUDA(cudaMemset(d_ex_att, 0, sizeof(unsigned long long)));
    CHECK_CUDA(cudaMemset(d_ex_acc, 0, sizeof(unsigned long long)));

    int cold_start_rung = 24;
    int cold_warps = n_ladders * (RUNG_N - cold_start_rung);
    int blocks_mc = (total_reps + WARPS_PER_BLOCK - 1) / WARPS_PER_BLOCK;
    int blocks_cold = (cold_warps + WARPS_PER_BLOCK - 1) / WARPS_PER_BLOCK;
    int blocks_ex = (n_ladders + 127) / 128;

    auto t0 = std::chrono::steady_clock::now();
    int last_best = 0;

    for (int ep = 1; ep <= epochs; ++ep) {
        pt_mc_kernel<<<blocks_mc, BLOCK_THREADS>>>(
            d_states, d_r2s, d_lp, n_ladders, n, W, M_modes, w_max, has_small,
            d_adj, d_w, d_small_mask, d_mw, d_cre, d_cim, steps,
            d_global_best_W, d_best_lock, d_global_best_bits
        );
        pt_exchange_kernel<<<blocks_ex, 128>>>(
            d_states, d_r2s, d_lp, d_ex_rng, n_ladders, ep & 1, M_modes,
            d_ex_att, d_ex_acc
        );
        if (k2_trials > 0 && (ep % 2 == 0)) {
            int do_lns = (ep % 6 == 0) ? 1 : 0;
            cold_tunnel_lns_kernel<<<blocks_cold, BLOCK_THREADS>>>(
                d_states, d_r2s, n_ladders, cold_start_rung, n, W, M_modes, w_max, has_small,
                d_adj, d_w, d_small_mask, d_mw, d_cre, d_cim, k2_trials, do_lns,
                d_global_best_W, d_best_lock, d_global_best_bits
            );
        }

        if (ep % 50 == 0 || ep == epochs) {
            CHECK_CUDA(cudaDeviceSynchronize());
            int h_best = 0;
            unsigned long long h_att = 0, h_acc = 0;
            CHECK_CUDA(cudaMemcpy(&h_best, d_global_best_W, sizeof(int), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(&h_att, d_ex_att, sizeof(unsigned long long), cudaMemcpyDeviceToHost));
            CHECK_CUDA(cudaMemcpy(&h_acc, d_ex_acc, sizeof(unsigned long long), cudaMemcpyDeviceToHost));
            double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            double total_mc = (double)ep * (double)total_reps * (double)steps;
            if (h_best > last_best || ep % 250 == 0 || ep == epochs) {
                printf("  [ep=%4d/%d  %6.2fs  %.2fB MC] best_W=%d  ex_acc=%.1f%%%s\n",
                       ep, epochs, sec, total_mc * 1e-9, h_best,
                       100.0 * (double)h_acc / (double)(h_att > 0 ? h_att : 1),
                       (h_best > last_best ? "  *NEW BEST*" : ""));
                fflush(stdout);
                last_best = h_best;
            }
            if (h_best >= target) {
                printf("  *** TARGET %d REACHED (best_W=%d) at ep=%d (%.2fs)! ***\n", target, h_best, ep, sec);
                fflush(stdout);
                break;
            }
        }
    }

    // Retrieve and INDEPENDENTLY VERIFY best solution on host!
    std::vector<uint64_t> best_bits(MAX_W, 0ULL);
    int h_best = 0;
    CHECK_CUDA(cudaMemcpy(&h_best, d_global_best_W, sizeof(int), cudaMemcpyDeviceToHost));
    CHECK_CUDA(cudaMemcpy(best_bits.data(), d_global_best_bits, MAX_W * sizeof(uint64_t), cudaMemcpyDeviceToHost));

    std::vector<int> sol;
    int check_W = 0;
    for (int i = 0; i < n; ++i) {
        if ((best_bits[i >> 6] >> (i & 63)) & 1ULL) {
            sol.push_back(i);
            check_W += h_w[i];
        }
    }
    int conflicts = 0;
    for (size_t i = 0; i < sol.size(); ++i) {
        int u = sol[i];
        for (size_t j = i + 1; j < sol.size(); ++j) {
            int v = sol[j];
            if ((h_adj[(size_t)u * MAX_W + (v >> 6)] >> (v & 63)) & 1ULL) conflicts++;
        }
    }
    float check_F = 0.0f;
    if (M_modes > 0 && check_W > 0) {
        for (int m = 0; m < M_modes; ++m) {
            double sr = 0.0, si = 0.0;
            for (int v : sol) {
                sr += h_cre[(size_t)v * MAX_MODES + m];
                si += h_cim[(size_t)v * MAX_MODES + m];
            }
            check_F += (float)(h_mw[m] * (sr * sr + si * si));
        }
        check_F /= (float)check_W;
    }
    printf("[FINAL VERIFY] best_W=%d (recomp=%d), |S|=%zu, conflicts=%d, Delta1+2=%.4f\n",
           h_best, check_W, sol.size(), conflicts, check_F);
    fflush(stdout);
    if (conflicts != 0 || check_W != h_best) {
        fprintf(stderr, "ERROR: Host verification mismatch (conflicts=%d, W=%d vs %d)!\n", conflicts, check_W, h_best);
        // Also scan all cold replicas on host to report true feasible best if race happened
        CHECK_CUDA(cudaMemcpy(h_states.data(), d_states, (size_t)total_reps * sizeof(ReplicaState), cudaMemcpyDeviceToHost));
        int true_best = 0;
        std::vector<int> true_sol;
        for (int r = 0; r < total_reps; ++r) {
            std::vector<int> tmp; int tw = 0;
            for (int i = 0; i < n; ++i) if ((h_states[r].s_bits[i >> 6] >> (i & 63)) & 1ULL) { tmp.push_back(i); tw += h_w[i]; }
            bool ok = true;
            for (size_t i = 0; i < tmp.size() && ok; ++i)
                for (size_t j = i + 1; j < tmp.size(); ++j)
                    if ((h_adj[(size_t)tmp[i] * MAX_W + (tmp[j] >> 6)] >> (tmp[j] & 63)) & 1ULL) { ok = false; break; }
            if (ok && tw > true_best) { true_best = tw; true_sol = tmp; }
        }
        printf("[HOST RECOVERY] Verified feasible best_W=%d (|S|=%zu)\n", true_best, true_sol.size());
        sol = true_sol; check_W = true_best; conflicts = 0;
    }

    if (!out_path.empty() && conflicts == 0) {
        FILE* fo = fopen(out_path.c_str(), "w");
        if (fo) {
            fprintf(fo, "%d %zu %.6f\n", check_W, sol.size(), check_F);
            for (size_t i = 0; i < sol.size(); ++i) fprintf(fo, "%d%c", sol[i], (i + 1 == sol.size()) ? '\n' : ' ');
            fclose(fo);
        }
    }

    cudaFree(d_adj); cudaFree(d_w); cudaFree(d_small_mask); cudaFree(d_mw);
    cudaFree(d_cre); cudaFree(d_cim); cudaFree(d_states); cudaFree(d_r2s);
    cudaFree(d_lp); cudaFree(d_ex_rng); cudaFree(d_global_best_W); cudaFree(d_best_lock);
    cudaFree(d_global_best_bits); cudaFree(d_ex_att); cudaFree(d_ex_acc);
    return 0;
}
