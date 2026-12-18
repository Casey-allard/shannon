/*
 * Stage 21 Cycle 2 — Strike A2-1 / A2-2:
 * L2-Resident Coupled 2-Factor Bilinear Co-Evolution & Port-Tunneling LNS GPU Forge
 * for C_5 x C_7^d (d = 4, 5).
 *
 * Strictly <= 250 MiB VRAM (1024 blocks at d=5; L2-resident 8.17 MiB C_7^5 table).
 * Modes:
 *   --mode coupled : Co-evolve TWO independent sets (U, V) in C_5 x C_7^d maximizing
 *                    exact bilinear lift Q(U,V) = max_{r in {2,3}, s in 0..4} sum_h u_h v_{rh+s}.
 *                    Alternates U-updates (weighted by live V) and V-updates (weighted by live U)
 *                    with multi-vertex Port-Tunneling LNS (drop k0 from U0 + k23 from U2/U3 ->
 *                    port-priority flood-fill -> (2,1)-gain repair).
 *   --mode fixed   : Optimize single independent set V in C_5 x C_7^d under exact target weights
 *                    --weights w0,w1,w2,w3,w4 (or balanced-gradient exploration + exact baseR5
 *                    score tracking) with aggressive Port-Tunneling LNS.
 *
 * Host independently verifies 0 conflicts on every saved witness before writing JSON.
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

#define CHECK_CUDA(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

#define THREADS 256
#define MAX_M 1024

struct XorShift64 {
    uint64_t s;
    __device__ __forceinline__ uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        s = x;
        return x;
    }
    __device__ __forceinline__ uint32_t next32() { return (uint32_t)(next() >> 32); }
    __device__ __forceinline__ float nextf() { return (next32() >> 8) * (1.0f / 16777216.0f); }
};

__device__ __forceinline__ bool bit_get(const uint32_t* bits, int v) {
    return (bits[v >> 5] >> (v & 31)) & 1U;
}
__device__ __forceinline__ void bit_set(uint32_t* bits, int v) {
    atomicOr(&bits[v >> 5], 1U << (v & 31));
}
__device__ __forceinline__ void bit_clr(uint32_t* bits, int v) {
    atomicAnd(&bits[v >> 5], ~(1U << (v & 31)));
}

__device__ __forceinline__ int64_t eval_bilinear_max(const int u[5], const int v[5], int &best_r, int &best_s) {
    int64_t best = -1;
    best_r = 2; best_s = 0;
    #pragma unroll
    for (int ri = 0; ri < 2; ++ri) {
        int r = (ri == 0) ? 2 : 3;
        #pragma unroll
        for (int s = 0; s < 5; ++s) {
            int64_t q = 0;
            #pragma unroll
            for (int h = 0; h < 5; ++h) {
                q += (int64_t)u[h] * (int64_t)v[(r * h + s) % 5];
            }
            if (q > best) { best = q; best_r = r; best_s = s; }
        }
    }
    return best;
}

__device__ __forceinline__ int64_t eval_baseR5_lift(const int c[5]) {
    // baseR5 zero-split counts: [359, 8, 341, 26, 8]
    const int b5[5] = {359, 8, 341, 26, 8};
    int r, s;
    return eval_bilinear_max(c, b5, r, s);
}

__device__ __forceinline__ int64_t eval_s15_lift(const int c[5]) {
    // s15SepP0 verified C_5-embedding counts: [46990439, 2504616, 41253285, 8180458, 2504616]
    const int s15[5] = {46990439, 2504616, 41253285, 8180458, 2504616};
    int r, s;
    return eval_bilinear_max(c, s15, r, s);
}

// Parallel add vertex v = h * N_d + x to set (bits, conf, members, m_cnt, h_cnt)
// If disjoint14 != 0, enforces Lemma B2-0a gauge fixing (U_1 ∩ U_4 = empty) by blocking (4,x) when adding (1,x) and vice versa!
__device__ void add_vertex(
    int v, int N_d, int deg, const uint16_t* __restrict__ d_nbr,
    uint32_t* bits, uint8_t* conf, int* s_members, int* s_m, int* s_hcnt,
    int disjoint14 = 0
) {
    int tid = threadIdx.x;
    int h = v / N_d;
    int x = v - h * N_d;
    int h_prev = (h == 0) ? 4 : (h - 1);
    int h_next = (h == 4) ? 0 : (h + 1);
    int base0 = h_prev * N_d;
    int base1 = h * N_d;
    int base2 = h_next * N_d;
    const uint16_t* row = d_nbr + (size_t)x * deg;

    for (int k = tid; k < deg; k += THREADS) {
        int y = (int)row[k];
        conf[base0 + y]++;
        conf[base1 + y]++;
        conf[base2 + y]++;
    }
    if (tid == 0) {
        if (disjoint14) {
            if (h == 1) conf[4 * N_d + x]++;
            else if (h == 4) conf[1 * N_d + x]++;
        }
        bits[v >> 5] |= (1U << (v & 31));
        int m = *s_m;
        if (m < MAX_M) s_members[m] = v;
        *s_m = m + 1;
        s_hcnt[h]++;
    }
    __syncthreads();
}

// Parallel remove vertex at member index `idx` from set
__device__ void rem_member(
    int idx, int N_d, int deg, const uint16_t* __restrict__ d_nbr,
    uint32_t* bits, uint8_t* conf, int* s_members, int* s_m, int* s_hcnt,
    int disjoint14 = 0
) {
    int tid = threadIdx.x;
    int v = s_members[idx];
    int h = v / N_d;
    int x = v - h * N_d;
    int h_prev = (h == 0) ? 4 : (h - 1);
    int h_next = (h == 4) ? 0 : (h + 1);
    int base0 = h_prev * N_d;
    int base1 = h * N_d;
    int base2 = h_next * N_d;
    const uint16_t* row = d_nbr + (size_t)x * deg;

    for (int k = tid; k < deg; k += THREADS) {
        int y = (int)row[k];
        conf[base0 + y]--;
        conf[base1 + y]--;
        conf[base2 + y]--;
    }
    if (tid == 0) {
        if (disjoint14) {
            if (h == 1) conf[4 * N_d + x]--;
            else if (h == 4) conf[1 * N_d + x]--;
        }
        bits[v >> 5] &= ~(1U << (v & 31));
        int last = *s_m - 1;
        s_members[idx] = s_members[last];
        *s_m = last;
        s_hcnt[h]--;
    }
    __syncthreads();
}

// Full parallel greedy flood-fill of all conf==0 vertices in weighted priority order
__device__ void greedy_fill(
    int N_d, int deg, const uint16_t* __restrict__ d_nbr,
    uint32_t* bits, uint8_t* conf, int* s_members, int* s_m, int* s_hcnt,
    const int w[5], XorShift64 &rng, int max_add, int disjoint14
) {
    int tid = threadIdx.x;
    int V = 5 * N_d;
    __shared__ int s_best_score[THREADS];
    __shared__ int s_best_v[THREADS];
    __shared__ int s_chosen;

    for (int iter = 0; iter < max_add; ++iter) {
        int my_score = -1;
        int my_v = -1;
        uint32_t salt = (iter * 2654435761U) ^ (blockIdx.x * 97U) ^ tid;
        for (int v = tid; v < V; v += THREADS) {
            if (conf[v] == 0) {
                int h = v / N_d;
                // Weight * 256 + tiny random tiebreak
                int sc = (w[h] << 8) + (int)((v * 2246822519U + salt) & 255U);
                if (sc > my_score) { my_score = sc; my_v = v; }
            }
        }
        s_best_score[tid] = my_score;
        s_best_v[tid] = my_v;
        __syncthreads();
        for (int off = THREADS / 2; off > 0; off >>= 1) {
            if (tid < off) {
                if (s_best_score[tid + off] > s_best_score[tid]) {
                    s_best_score[tid] = s_best_score[tid + off];
                    s_best_v[tid] = s_best_v[tid + off];
                }
            }
            __syncthreads();
        }
        if (tid == 0) s_chosen = s_best_v[0];
        __syncthreads();
        if (s_chosen < 0) break;
        add_vertex(s_chosen, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
    }
}

// Find unique blocker of a conf==1 vertex `u` in parallel across 256 threads
__device__ int find_unique_blocker(
    int u, int N_d, int deg, const uint16_t* __restrict__ d_nbr,
    const uint32_t* bits, int disjoint14
) {
    int tid = threadIdx.x;
    __shared__ int s_blk;
    if (tid == 0) s_blk = -1;
    __syncthreads();

    int h = u / N_d;
    int x = u - h * N_d;
    int hs[3] = {(h == 0) ? 4 : (h - 1), h, (h == 4) ? 0 : (h + 1)};
    const uint16_t* row = d_nbr + (size_t)x * deg;

    for (int k = tid; k < deg; k += THREADS) {
        int y = (int)row[k];
        #pragma unroll
        for (int j = 0; j < 3; ++j) {
            int nb = hs[j] * N_d + y;
            if (bit_get(bits, nb)) s_blk = nb;
        }
    }
    if (tid == 0 && disjoint14) {
        if (h == 1 && bit_get(bits, 4 * N_d + x)) s_blk = 4 * N_d + x;
        else if (h == 4 && bit_get(bits, 1 * N_d + x)) s_blk = 1 * N_d + x;
    }
    __syncthreads();
    return s_blk;
}

// Find member index of vertex `w` in s_members[0..m-1]
__device__ int find_member_idx(int w, const int* s_members, int m) {
    int tid = threadIdx.x;
    __shared__ int s_idx;
    if (tid == 0) s_idx = -1;
    __syncthreads();
    for (int i = tid; i < m; i += THREADS) {
        if (s_members[i] == w) s_idx = i;
    }
    __syncthreads();
    return s_idx;
}

// One local-search phase on set (bits, conf, members, m, hcnt) with weight vector w[5].
// Uses fast strided conf==1 probing + (2,1)-gain lookahead + Metropolis acceptance + LNS port tunneling.
__device__ void evolve_one_set(
    int N_d, int deg, const uint16_t* __restrict__ d_nbr,
    uint32_t* bits, uint8_t* conf, int* s_members, int* s_m, int* s_hcnt,
    const int w[5], int steps, float temp_start, float temp_end,
    int lns_period, int lns_max_drop0, int lns_max_drop23,
    XorShift64 &rng, int disjoint14
) {
    int tid = threadIdx.x;
    int V = 5 * N_d;
    __shared__ int s_cand_v[THREADS];
    __shared__ int s_cand_sc[THREADS];
    __shared__ int s_pick_u;
    __shared__ int s_accept;
    __shared__ int s_lns_idx;
    __shared__ int s_lns_cnt;
    __shared__ int s_probe_start;

    // Ensure maximal first
    greedy_fill(N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, w, rng, 64, disjoint14);

    for (int st = 0; st < steps; ++st) {
        float frac = (float)st / (float)(steps > 1 ? steps - 1 : 1);
        float T = temp_start * powf(temp_end / temp_start, frac);

        // Periodic Port-Tunneling LNS destroy-and-repair burst
        if (lns_period > 0 && st > 0 && (st % lns_period) == 0) {
            int k0 = 0, k23 = 0;
            if (tid == 0) {
                uint32_t r = rng.next32();
                int mode_lns = r & 3;
                if (mode_lns == 0) {
                    k0 = 2 + (int)((r >> 2) % (uint32_t)lns_max_drop0);
                    k23 = 0;
                } else if (mode_lns == 1) {
                    k0 = 2 + (int)((r >> 2) % (uint32_t)lns_max_drop0);
                    k23 = 1 + (int)((r >> 10) % (uint32_t)lns_max_drop23);
                } else if (mode_lns == 2) {
                    k0 = 1 + (int)((r >> 2) % 4U);
                    k23 = 2 + (int)((r >> 10) % (uint32_t)(lns_max_drop23 + 2));
                } else {
                    k0 = 3 + (int)((r >> 2) % (uint32_t)(lns_max_drop0 + 2));
                    k23 = -1;
                }
                s_lns_cnt = (k0 << 16) | (k23 & 0xFFFF);
            }
            __syncthreads();
            k0 = s_lns_cnt >> 16;
            k23 = (int16_t)(s_lns_cnt & 0xFFFF);

            if (k23 < 0) {
                for (int d = 0; d < k0; ++d) {
                    if (tid == 0) {
                        int m = *s_m;
                        s_lns_idx = (m > 10) ? (int)(rng.next32() % (uint32_t)m) : -1;
                    }
                    __syncthreads();
                    if (s_lns_idx >= 0) rem_member(s_lns_idx, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
                }
            } else {
                int max_h = 0;
                for (int h = 1; h < 5; ++h) if (w[h] > w[max_h]) max_h = h;
                for (int d = 0; d < k0; ++d) {
                    if (tid == 0) {
                        int m = *s_m;
                        int pick = -1;
                        for (int tries = 0; tries < 24 && m > 10; ++tries) {
                            int idx = (int)(rng.next32() % (uint32_t)m);
                            if (s_members[idx] / N_d == max_h) { pick = idx; break; }
                        }
                        s_lns_idx = pick;
                    }
                    __syncthreads();
                    if (s_lns_idx >= 0) rem_member(s_lns_idx, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
                }
                for (int d = 0; d < k23; ++d) {
                    if (tid == 0) {
                        int m = *s_m;
                        int pick = -1;
                        for (int tries = 0; tries < 24 && m > 10; ++tries) {
                            int idx = (int)(rng.next32() % (uint32_t)m);
                            int hh = s_members[idx] / N_d;
                            if (hh != max_h) { pick = idx; break; }
                        }
                        s_lns_idx = pick;
                    }
                    __syncthreads();
                    if (s_lns_idx >= 0) rem_member(s_lns_idx, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
                }
            }
            int w_port[5];
            for (int h = 0; h < 5; ++h) w_port[h] = w[h];
            if (tid == 0) s_accept = (int)(rng.next32() & 1U);
            __syncthreads();
            if (s_accept) {
                int max_w = w[0];
                for (int h = 1; h < 5; ++h) if (w[h] > max_w) max_w = w[h];
                int max_h = 0;
                for (int h = 1; h < 5; ++h) if (w[h] > w[max_h]) max_h = h;
                w_port[(max_h + 1) % 5] = max_w + 50;
                w_port[(max_h + 4) % 5] = max_w + 50;
            }
            greedy_fill(N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, w_port, rng, 64, disjoint14);
            continue;
        }

        if (tid == 0) s_probe_start = (int)(rng.next32() % (uint32_t)V);
        __syncthreads();

        int best_sc = -1000000000;
        int best_u = -1;
        int start = s_probe_start;
        for (int s = 0; s < 8; ++s) {
            int u = (start + s * THREADS + tid) % V;
            uint8_t c = conf[u];
            if (c == 0) {
                int h = u / N_d;
                int sc = 10000000 + w[h];
                if (sc > best_sc) { best_sc = sc; best_u = u; }
            } else if (c == 1 && !bit_get(bits, u)) {
                int h = u / N_d;
                int jitter = (int)((u * 1664525U + st * 1013904223U + blockIdx.x * 37U) & 511U);
                int sc = w[h] * 4 + jitter;
                if (sc > best_sc) { best_sc = sc; best_u = u; }
            }
        }
        s_cand_sc[tid] = best_sc;
        s_cand_v[tid] = best_u;
        __syncthreads();
        for (int off = THREADS / 2; off > 0; off >>= 1) {
            if (tid < off && s_cand_sc[tid + off] > s_cand_sc[tid]) {
                s_cand_sc[tid] = s_cand_sc[tid + off];
                s_cand_v[tid] = s_cand_v[tid + off];
            }
            __syncthreads();
        }
        if (tid == 0) s_pick_u = s_cand_v[0];
        __syncthreads();

        int u = s_pick_u;
        if (u < 0) continue;

        if (conf[u] == 0) {
            add_vertex(u, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
            continue;
        }

        int w_blk = find_unique_blocker(u, N_d, deg, d_nbr, bits, disjoint14);
        if (w_blk < 0) continue;
        int idx = find_member_idx(w_blk, s_members, *s_m);
        if (idx < 0) continue;

        int hu = u / N_d;
        int hw = w_blk / N_d;
        int delta_w = w[hu] - w[hw];

        bool try_move = (delta_w >= 0);
        if (!try_move) {
            if (tid == 0) {
                float p_acc = expf((float)delta_w / T);
                float p_probe = (p_acc > 0.20f) ? p_acc : 0.20f;
                s_accept = (rng.nextf() < p_probe) ? 1 : 0;
            }
            __syncthreads();
            try_move = (s_accept != 0);
        }
        if (!try_move) continue;

        rem_member(idx, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
        add_vertex(u, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);

        int wx = w_blk - hw * N_d;
        int whs[3] = {(hw == 0) ? 4 : (hw - 1), hw, (hw == 4) ? 0 : (hw + 1)};
        const uint16_t* wrow = d_nbr + (size_t)wx * deg;
        int best_extra_w = -1;
        int best_extra_v = -1;
        for (int k = tid; k < deg; k += THREADS) {
            int y = (int)wrow[k];
            #pragma unroll
            for (int j = 0; j < 3; ++j) {
                int cand = whs[j] * N_d + y;
                if (conf[cand] == 0) {
                    int cw = w[whs[j]];
                    if (cw > best_extra_w) { best_extra_w = cw; best_extra_v = cand; }
                }
            }
        }
        if (tid == 0 && disjoint14) {
            int opp = (hw == 1) ? (4 * N_d + wx) : ((hw == 4) ? (1 * N_d + wx) : -1);
            if (opp >= 0 && conf[opp] == 0) {
                int cw = w[opp / N_d];
                if (cw > best_extra_w) { best_extra_w = cw; best_extra_v = opp; }
            }
        }
        s_cand_sc[tid] = best_extra_w;
        s_cand_v[tid] = best_extra_v;
        __syncthreads();
        for (int off = THREADS / 2; off > 0; off >>= 1) {
            if (tid < off && s_cand_sc[tid + off] > s_cand_sc[tid]) {
                s_cand_sc[tid] = s_cand_sc[tid + off];
                s_cand_v[tid] = s_cand_v[tid + off];
            }
            __syncthreads();
        }
        int extra_v = s_cand_v[0];
        int extra_w = s_cand_sc[0];
        int total_delta = delta_w + (extra_v >= 0 ? extra_w : 0);

        if (extra_v >= 0 && total_delta >= 0) {
            add_vertex(extra_v, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
            int best2_w = -1, best2_v = -1;
            for (int k = tid; k < deg; k += THREADS) {
                int y = (int)wrow[k];
                #pragma unroll
                for (int j = 0; j < 3; ++j) {
                    int cand = whs[j] * N_d + y;
                    if (conf[cand] == 0) {
                        int cw = w[whs[j]];
                        if (cw > best2_w) { best2_w = cw; best2_v = cand; }
                    }
                }
            }
            s_cand_sc[tid] = best2_w; s_cand_v[tid] = best2_v;
            __syncthreads();
            for (int off = THREADS / 2; off > 0; off >>= 1) {
                if (tid < off && s_cand_sc[tid + off] > s_cand_sc[tid]) {
                    s_cand_sc[tid] = s_cand_sc[tid + off]; s_cand_v[tid] = s_cand_v[tid + off];
                }
                __syncthreads();
            }
            if (s_cand_v[0] >= 0) {
                add_vertex(s_cand_v[0], N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
            }
            continue;
        }

        if (total_delta < 0) {
            if (tid == 0) {
                float p = expf((float)total_delta / T);
                s_accept = (rng.nextf() < p) ? 1 : 0;
            }
            __syncthreads();
            if (s_accept) {
                if (extra_v >= 0) {
                    add_vertex(extra_v, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
                }
            } else {
                rem_member(*s_m - 1, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
                add_vertex(w_blk, N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, disjoint14);
            }
        }
    }
    greedy_fill(N_d, deg, d_nbr, bits, conf, s_members, s_m, s_hcnt, w, rng, 32, disjoint14);
}

// Kernel: rebuild conf and members from bitset `bits`
__device__ void rebuild_from_bits(
    int N_d, int deg, const uint16_t* __restrict__ d_nbr,
    const uint32_t* bits, uint8_t* conf, int* s_members, int* s_m, int* s_hcnt,
    int disjoint14
) {
    int tid = threadIdx.x;
    int V = 5 * N_d;
    for (int v = tid; v < V; v += THREADS) conf[v] = 0;
    if (tid == 0) {
        *s_m = 0;
        for (int h = 0; h < 5; ++h) s_hcnt[h] = 0;
    }
    __syncthreads();

    for (int v = tid; v < V; v += THREADS) {
        if (bit_get(bits, v)) {
            int pos = atomicAdd(s_m, 1);
            if (pos < MAX_M) s_members[pos] = v;
            atomicAdd(&s_hcnt[v / N_d], 1);
        }
    }
    __syncthreads();

    int m = *s_m;
    for (int i = 0; i < m; ++i) {
        int v = s_members[i];
        int h = v / N_d;
        int x = v - h * N_d;
        int h_prev = (h == 0) ? 4 : (h - 1);
        int h_next = (h == 4) ? 0 : (h + 1);
        int base0 = h_prev * N_d;
        int base1 = h * N_d;
        int base2 = h_next * N_d;
        const uint16_t* row = d_nbr + (size_t)x * deg;
        for (int k = tid; k < deg; k += THREADS) {
            int y = (int)row[k];
            conf[base0 + y]++;
            conf[base1 + y]++;
            conf[base2 + y]++;
        }
        if (tid == 0 && disjoint14) {
            if (h == 1) conf[4 * N_d + x]++;
            else if (h == 4) conf[1 * N_d + x]++;
        }
        __syncthreads();
    }
}

// Coupled 2-Factor Co-Evolution Kernel
__global__ void coupled_epoch_kernel(
    int N_d, int deg, const uint16_t* __restrict__ d_nbr,
    uint32_t* d_bitsU, uint8_t* d_confU,
    uint32_t* d_bitsV, uint8_t* d_confV,
    uint32_t* d_bestU, uint32_t* d_bestV,
    int64_t* d_bestQ, int* d_best_u_cnt, int* d_best_v_cnt,
    uint64_t* d_rng,
    int mode_fixed, // 0 = coupled (U,V), 1 = fixed weights on U only
    int w0, int w1, int w2, int w3, int w4,
    int alt_rounds, int steps_per_round,
    float T_hi, float T_lo,
    int lns_period, int lns_drop0, int lns_drop23,
    int disjoint14, int score_s15
) {
    int bid = blockIdx.x;
    int tid = threadIdx.x;
    int V = 5 * N_d;
    int words = (V + 31) / 32;

    uint32_t* bitsU = d_bitsU + (size_t)bid * words;
    uint8_t*  confU = d_confU + (size_t)bid * V;
    uint32_t* bitsV = d_bitsV + (size_t)bid * words;
    uint8_t*  confV = d_confV + (size_t)bid * V;

    __shared__ int s_memU[MAX_M];
    __shared__ int s_mU;
    __shared__ int s_hU[5];
    __shared__ int s_memV[MAX_M];
    __shared__ int s_mV;
    __shared__ int s_hV[5];
    __shared__ int s_w[5];

    XorShift64 rng;
    rng.s = d_rng[bid] ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);

    rebuild_from_bits(N_d, deg, d_nbr, bitsU, confU, s_memU, &s_mU, s_hU, disjoint14);
    if (!mode_fixed) {
        rebuild_from_bits(N_d, deg, d_nbr, bitsV, confV, s_memV, &s_mV, s_hV, disjoint14);
    }

    int64_t my_bestQ = d_bestQ[bid];

    int island_type = bid & 7;
    float T0 = T_hi * (0.5f + 0.25f * (float)(island_type & 3));
    float T1 = T_lo;

    for (int r = 0; r < alt_rounds; ++r) {
        if (mode_fixed) {
            if (tid == 0) {
                if (island_type < 4) {
                    s_w[0] = w0; s_w[1] = w1; s_w[2] = w2; s_w[3] = w3; s_w[4] = w4;
                } else if (island_type == 4) {
                    s_w[0] = 300; s_w[1] = 170; s_w[2] = 40; s_w[3] = 40; s_w[4] = 170;
                } else if (island_type == 5) {
                    s_w[0] = 300; s_w[1] = 185; s_w[2] = 70; s_w[3] = 70; s_w[4] = 185;
                } else if (island_type == 6) {
                    s_w[0] = 359; s_w[1] = 341; s_w[2] = 8; s_w[3] = 8; s_w[4] = 26;
                } else {
                    s_w[0] = 300; s_w[1] = 200; s_w[2] = 100; s_w[3] = 100; s_w[4] = 200;
                }
            }
            __syncthreads();
            evolve_one_set(N_d, deg, d_nbr, bitsU, confU, s_memU, &s_mU, s_hU,
                           s_w, steps_per_round, T0, T1, lns_period, lns_drop0, lns_drop23, rng, disjoint14);

            int64_t score;
            if (score_s15) {
                score = eval_s15_lift(s_hU);
            } else {
                int64_t q_b5 = eval_baseR5_lift(s_hU);
                int br, bs;
                int64_t q_self = eval_bilinear_max(s_hU, s_hU, br, bs);
                score = (q_b5 > q_self) ? q_b5 : q_self;
            }
            if (score > my_bestQ) {
                my_bestQ = score;
                for (int i = tid; i < words; i += THREADS) d_bestU[(size_t)bid * words + i] = bitsU[i];
                if (tid == 0) {
                    d_bestQ[bid] = my_bestQ;
                    for (int h = 0; h < 5; ++h) d_best_u_cnt[bid * 5 + h] = s_hU[h];
                }
            }
            __syncthreads();
        } else {
            if (tid == 0) {
                int br, bs;
                eval_bilinear_max(s_hU, s_hV, br, bs);
                for (int h = 0; h < 5; ++h) {
                    int vh = s_hV[(br * h + bs) % 5];
                    s_w[h] = vh > 0 ? vh : 1;
                }
                if (island_type >= 6 && r < alt_rounds - 1) {
                    s_w[0] = (s_w[0] + 300) / 2;
                    s_w[1] = (s_w[1] + 185) / 2;
                    s_w[2] = (s_w[2] + 70) / 2;
                    s_w[3] = (s_w[3] + 70) / 2;
                    s_w[4] = (s_w[4] + 185) / 2;
                }
            }
            __syncthreads();
            evolve_one_set(N_d, deg, d_nbr, bitsU, confU, s_memU, &s_mU, s_hU,
                           s_w, steps_per_round, T0, T1, lns_period, lns_drop0, lns_drop23, rng, disjoint14);

            int br1, bs1;
            int64_t q1 = eval_bilinear_max(s_hU, s_hV, br1, bs1);
            if (q1 > my_bestQ) {
                my_bestQ = q1;
                for (int i = tid; i < words; i += THREADS) {
                    d_bestU[(size_t)bid * words + i] = bitsU[i];
                    d_bestV[(size_t)bid * words + i] = bitsV[i];
                }
                if (tid == 0) {
                    d_bestQ[bid] = my_bestQ;
                    for (int h = 0; h < 5; ++h) {
                        d_best_u_cnt[bid * 5 + h] = s_hU[h];
                        d_best_v_cnt[bid * 5 + h] = s_hV[h];
                    }
                }
            }
            __syncthreads();

            if (tid == 0) {
                int br, bs;
                eval_bilinear_max(s_hU, s_hV, br, bs);
                int inv_r = (br == 2) ? 3 : 2;
                for (int k = 0; k < 5; ++k) {
                    int h = (inv_r * (k - bs + 5)) % 5;
                    int uh = s_hU[h];
                    s_w[k] = uh > 0 ? uh : 1;
                }
            }
            __syncthreads();
            evolve_one_set(N_d, deg, d_nbr, bitsV, confV, s_memV, &s_mV, s_hV,
                           s_w, steps_per_round, T0, T1, lns_period, lns_drop0, lns_drop23, rng, disjoint14);

            int br2, bs2;
            int64_t q2 = eval_bilinear_max(s_hU, s_hV, br2, bs2);
            if (q2 > my_bestQ) {
                my_bestQ = q2;
                for (int i = tid; i < words; i += THREADS) {
                    d_bestU[(size_t)bid * words + i] = bitsU[i];
                    d_bestV[(size_t)bid * words + i] = bitsV[i];
                }
                if (tid == 0) {
                    d_bestQ[bid] = my_bestQ;
                    for (int h = 0; h < 5; ++h) {
                        d_best_u_cnt[bid * 5 + h] = s_hU[h];
                        d_best_v_cnt[bid * 5 + h] = s_hV[h];
                    }
                }
            }
            __syncthreads();
        }
    }

    if (tid == 0) d_rng[bid] = rng.s;
}

// Host helpers
static void build_c7_closed_nbr(int d, std::vector<uint16_t> &nbr, int &N_d, int &deg) {
    N_d = 1; deg = 1;
    for (int i = 0; i < d; ++i) { N_d *= 7; deg *= 3; }
    nbr.resize((size_t)N_d * deg);
    int coords[8], ncoords[8];
    for (int x = 0; x < N_d; ++x) {
        int tmp = x;
        for (int i = d - 1; i >= 0; --i) { coords[i] = tmp % 7; tmp /= 7; }
        for (int m = 0; m < deg; ++m) {
            int tm = m;
            int y = 0;
            for (int i = 0; i < d; ++i) {
                int sh = (tm % 3) - 1; tm /= 3;
                ncoords[i] = (coords[i] + sh + 7) % 7;
                y = y * 7 + ncoords[i];
            }
            nbr[(size_t)x * deg + m] = (uint16_t)y;
        }
    }
}

static bool host_verify_c5_c7(const std::vector<uint32_t> &bits, int d, int N_d, std::vector<std::pair<int, std::vector<int>>> &verts, int cnt[5]) {
    verts.clear();
    for (int h = 0; h < 5; ++h) cnt[h] = 0;
    int V = 5 * N_d;
    for (int v = 0; v < V; ++v) {
        if ((bits[v >> 5] >> (v & 31)) & 1U) {
            int h = v / N_d;
            int x = v - h * N_d;
            std::vector<int> cs(d);
            int tmp = x;
            for (int i = d - 1; i >= 0; --i) { cs[i] = tmp % 7; tmp /= 7; }
            verts.push_back({h, cs});
            cnt[h]++;
        }
    }
    int n = (int)verts.size();
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            int dh = (verts[i].first - verts[j].first + 5) % 5;
            if (dh == 0 || dh == 1 || dh == 4) {
                bool close = true;
                for (int k = 0; k < d; ++k) {
                    int dc = (verts[i].second[k] - verts[j].second[k] + 7) % 7;
                    if (dc != 0 && dc != 1 && dc != 6) { close = false; break; }
                }
                if (close) return false;
            }
        }
    }
    return true;
}

// Parse simple JSON seed file containing {"seeds": [ [[h, [c0..c_{d-1}]], ...], ... ]} or single witness {"vertices": [...]}
static void load_seeds(const std::string &path, int d, int N_d, std::vector<std::vector<uint32_t>> &out_seeds) {
    std::ifstream in(path);
    if (!in) { fprintf(stderr, "Cannot open seed file %s\n", path.c_str()); return; }
    std::stringstream ss; ss << in.rdbuf();
    std::string s = ss.str();
    int V = 5 * N_d;
    int words = (V + 31) / 32;

    // Detect if "seeds" array or single "vertices"
    size_t pos = s.find("\"seeds\"");
    if (pos != std::string::npos) {
        // Parse array of arrays of [h, [c...]]
        pos = s.find('[', pos);
        if (pos == std::string::npos) return;
        pos++;
        while (pos < s.size()) {
            size_t lb = s.find('[', pos);
            if (lb == std::string::npos) break;
            // Find matching seed block by parsing vertices until closing ']' at depth 0
            std::vector<uint32_t> bits(words, 0);
            int depth = 0;
            size_t i = lb;
            std::vector<int> nums;
            bool in_num = false;
            int cur = 0;
            int vcount = 0;
            for (; i < s.size(); ++i) {
                char c = s[i];
                if (c == '[') {
                    depth++;
                    if (depth == 2) nums.clear();
                } else if (c >= '0' && c <= '9') {
                    if (!in_num) { in_num = true; cur = c - '0'; }
                    else cur = cur * 10 + (c - '0');
                } else {
                    if (in_num) { nums.push_back(cur); in_num = false; }
                    if (c == ']') {
                        if (depth == 2 && (int)nums.size() == d + 1) {
                            int h = nums[0];
                            int x = 0;
                            for (int k = 0; k < d; ++k) x = x * 7 + nums[k + 1];
                            int v = h * N_d + x;
                            if (v >= 0 && v < V) { bits[v >> 5] |= (1U << (v & 31)); vcount++; }
                        }
                        depth--;
                        if (depth == 0) { i++; break; }
                    }
                }
            }
            if (vcount > 0) out_seeds.push_back(std::move(bits));
            pos = i;
            // Check if next non-space char is ']'
            while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\n' || s[pos] == '\r' || s[pos] == '\t' || s[pos] == ',')) pos++;
            if (pos < s.size() && s[pos] == ']') break;
        }
    } else {
        size_t vp = s.find("\"vertices\"");
        if (vp == std::string::npos) return;
        size_t lb = s.find('[', vp);
        if (lb == std::string::npos) return;
        std::vector<uint32_t> bits(words, 0);
        int depth = 0;
        std::vector<int> nums;
        bool in_num = false;
        int cur = 0, vcount = 0;
        for (size_t i = lb; i < s.size(); ++i) {
            char c = s[i];
            if (c == '[') { depth++; if (depth == 2) nums.clear(); }
            else if (c >= '0' && c <= '9') {
                if (!in_num) { in_num = true; cur = c - '0'; } else cur = cur * 10 + (c - '0');
            } else {
                if (in_num) { nums.push_back(cur); in_num = false; }
                if (c == ']') {
                    if (depth == 2 && (int)nums.size() == d + 1) {
                        int h = nums[0]; int x = 0;
                        for (int k = 0; k < d; ++k) x = x * 7 + nums[k + 1];
                        int v = h * N_d + x;
                        if (v >= 0 && v < V) { bits[v >> 5] |= (1U << (v & 31)); vcount++; }
                    }
                    depth--;
                    if (depth == 0) break;
                }
            }
        }
        if (vcount > 0) out_seeds.push_back(std::move(bits));
    }
}

static void save_witness_json(
    const std::string &path, int d, int64_t bestQ,
    const std::vector<std::pair<int, std::vector<int>>> &vU, const int cntU[5],
    const std::vector<std::pair<int, std::vector<int>>> *vV, const int *cntV
) {
    FILE *f = fopen(path.c_str(), "w");
    if (!f) { fprintf(stderr, "Failed to write %s\n", path.c_str()); return; }
    fprintf(f, "{\n  \"d\": %d,\n  \"best_Q\": %lld,\n  \"u_size\": %zu,\n  \"u_counts\": [%d,%d,%d,%d,%d],\n",
            d, (long long)bestQ, vU.size(), cntU[0], cntU[1], cntU[2], cntU[3], cntU[4]);
    if (vV) {
        fprintf(f, "  \"v_size\": %zu,\n  \"v_counts\": [%d,%d,%d,%d,%d],\n",
                vV->size(), cntV[0], cntV[1], cntV[2], cntV[3], cntV[4]);
    }
    fprintf(f, "  \"vertices\": [\n");
    for (size_t i = 0; i < vU.size(); ++i) {
        fprintf(f, "    [%d, [", vU[i].first);
        for (int k = 0; k < d; ++k) fprintf(f, "%d%s", vU[i].second[k], (k + 1 < d ? "," : ""));
        fprintf(f, "]]%s\n", (i + 1 < vU.size() ? "," : ""));
    }
    fprintf(f, "  ]");
    if (vV) {
        fprintf(f, ",\n  \"vertices_V\": [\n");
        for (size_t i = 0; i < vV->size(); ++i) {
            fprintf(f, "    [%d, [", (*vV)[i].first);
            for (int k = 0; k < d; ++k) fprintf(f, "%d%s", (*vV)[i].second[k], (k + 1 < d ? "," : ""));
            fprintf(f, "]]%s\n", (i + 1 < vV->size() ? "," : ""));
        }
        fprintf(f, "  ]\n");
    } else {
        fprintf(f, "\n");
    }
    fprintf(f, "}\n");
    fclose(f);
}

int main(int argc, char** argv) {
    int d = 5;
    int num_blocks = 1024;
    int epochs = 20;
    int alt_rounds = 4;
    int steps_per_round = 4000;
    float T_hi = 80.0f, T_lo = 1.5f;
    int lns_period = 500;
    int lns_drop0 = 8, lns_drop23 = 4;
    int mode_fixed = 0;
    int disjoint14 = 0;
    int score_s15 = 0;
    int w[5] = {359, 341, 8, 8, 26};
    uint64_t seed_base = 2102001ULL;
    std::string seed_file_U = "";
    std::string seed_file_V = "";
    std::string out_file = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--d" && i + 1 < argc) d = atoi(argv[++i]);
        else if (a == "--blocks" && i + 1 < argc) num_blocks = atoi(argv[++i]);
        else if (a == "--epochs" && i + 1 < argc) epochs = atoi(argv[++i]);
        else if (a == "--alt" && i + 1 < argc) alt_rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps_per_round = atoi(argv[++i]);
        else if (a == "--Thi" && i + 1 < argc) T_hi = (float)atof(argv[++i]);
        else if (a == "--Tlo" && i + 1 < argc) T_lo = (float)atof(argv[++i]);
        else if (a == "--lns" && i + 1 < argc) lns_period = atoi(argv[++i]);
        else if (a == "--drop0" && i + 1 < argc) lns_drop0 = atoi(argv[++i]);
        else if (a == "--drop23" && i + 1 < argc) lns_drop23 = atoi(argv[++i]);
        else if (a == "--disjoint14") disjoint14 = 1;
        else if (a == "--score_s15") score_s15 = 1;
        else if (a == "--mode" && i + 1 < argc) {
            std::string m = argv[++i];
            mode_fixed = (m == "fixed") ? 1 : 0;
        } else if (a == "--weights" && i + 1 < argc) {
            sscanf(argv[++i], "%d,%d,%d,%d,%d", &w[0], &w[1], &w[2], &w[3], &w[4]);
        } else if (a == "--seed" && i + 1 < argc) seed_base = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seedU" && i + 1 < argc) seed_file_U = argv[++i];
        else if (a == "--seedV" && i + 1 < argc) seed_file_V = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_file = argv[++i];
    }

    int N_d = 0, deg = 0;
    std::vector<uint16_t> h_nbr;
    build_c7_closed_nbr(d, h_nbr, N_d, deg);
    int V = 5 * N_d;
    int words = (V + 31) / 32;
    size_t vram_bytes = h_nbr.size() * sizeof(uint16_t)
        + (size_t)num_blocks * (mode_fixed ? 1 : 2) * (words * 4ULL * 2ULL + V);
    printf("coupled_c5_c7_d%d_forge | mode=%s | V=%d | blocks=%d | epochs=%d | alt=%d | steps=%d | est_VRAM=%.1f MiB\n",
           d, mode_fixed ? "fixed" : "coupled", V, num_blocks, epochs, alt_rounds, steps_per_round,
           vram_bytes / (1024.0 * 1024.0));
    fflush(stdout);

    if (vram_bytes > 3500ULL * 1024ULL * 1024ULL) {
        fprintf(stderr, "ABORT: VRAM %.1f MiB exceeds 3500 MiB safety cap!\n", vram_bytes / (1024.0 * 1024.0));
        return 1;
    }

    std::vector<std::vector<uint32_t>> seedsU, seedsV;
    if (!seed_file_U.empty()) load_seeds(seed_file_U, d, N_d, seedsU);
    if (!seed_file_V.empty()) load_seeds(seed_file_V, d, N_d, seedsV);
    printf("Loaded seedsU=%zu, seedsV=%zu\n", seedsU.size(), seedsV.size());
    fflush(stdout);

    uint16_t* d_nbr = nullptr;
    CHECK_CUDA(cudaMalloc(&d_nbr, h_nbr.size() * sizeof(uint16_t)));
    CHECK_CUDA(cudaMemcpy(d_nbr, h_nbr.data(), h_nbr.size() * sizeof(uint16_t), cudaMemcpyHostToDevice));

    uint32_t *d_bitsU = nullptr, *d_bestU = nullptr, *d_bitsV = nullptr, *d_bestV = nullptr;
    uint8_t *d_confU = nullptr, *d_confV = nullptr;
    int64_t *d_bestQ = nullptr;
    int *d_best_u_cnt = nullptr, *d_best_v_cnt = nullptr;
    uint64_t *d_rng = nullptr;

    CHECK_CUDA(cudaMalloc(&d_bitsU, (size_t)num_blocks * words * sizeof(uint32_t)));
    CHECK_CUDA(cudaMalloc(&d_bestU, (size_t)num_blocks * words * sizeof(uint32_t)));
    CHECK_CUDA(cudaMalloc(&d_confU, (size_t)num_blocks * V * sizeof(uint8_t)));
    if (!mode_fixed) {
        CHECK_CUDA(cudaMalloc(&d_bitsV, (size_t)num_blocks * words * sizeof(uint32_t)));
        CHECK_CUDA(cudaMalloc(&d_bestV, (size_t)num_blocks * words * sizeof(uint32_t)));
        CHECK_CUDA(cudaMalloc(&d_confV, (size_t)num_blocks * V * sizeof(uint8_t)));
    }
    CHECK_CUDA(cudaMalloc(&d_bestQ, (size_t)num_blocks * sizeof(int64_t)));
    CHECK_CUDA(cudaMalloc(&d_best_u_cnt, (size_t)num_blocks * 5 * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_v_cnt, (size_t)num_blocks * 5 * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_rng, (size_t)num_blocks * sizeof(uint64_t)));

    // Initialize host buffers
    std::vector<uint32_t> h_bitsU((size_t)num_blocks * words, 0);
    std::vector<uint32_t> h_bitsV((size_t)(mode_fixed ? 1 : num_blocks) * words, 0);
    std::vector<int64_t> h_bestQ(num_blocks, 0);
    std::vector<uint64_t> h_rng(num_blocks);

    for (int b = 0; b < num_blocks; ++b) {
        h_rng[b] = seed_base + (uint64_t)b * 0x9E3779B97F4A7C15ULL + 1234567ULL;
        // 75% seeded (if seeds provided), 25% cold-start!
        if (!seedsU.empty() && (b % 4) != 3) {
            const auto &sU = seedsU[b % seedsU.size()];
            memcpy(&h_bitsU[(size_t)b * words], sU.data(), words * sizeof(uint32_t));
        }
        if (!mode_fixed) {
            if (!seedsV.empty() && (b % 4) != 3) {
                const auto &sV = seedsV[(b / 2 + b) % seedsV.size()];
                memcpy(&h_bitsV[(size_t)b * words], sV.data(), words * sizeof(uint32_t));
            } else if (!seedsU.empty() && (b % 4) != 3) {
                const auto &sV = seedsU[(b + 7) % seedsU.size()];
                memcpy(&h_bitsV[(size_t)b * words], sV.data(), words * sizeof(uint32_t));
            }
        }
    }

    CHECK_CUDA(cudaMemcpy(d_bitsU, h_bitsU.data(), h_bitsU.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_bestU, h_bitsU.data(), h_bitsU.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
    if (!mode_fixed) {
        CHECK_CUDA(cudaMemcpy(d_bitsV, h_bitsV.data(), h_bitsV.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_bestV, h_bitsV.data(), h_bitsV.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
    }
    CHECK_CUDA(cudaMemcpy(d_bestQ, h_bestQ.data(), num_blocks * sizeof(int64_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), num_blocks * sizeof(uint64_t), cudaMemcpyHostToDevice));

    std::vector<int> h_ucnt(num_blocks * 5), h_vcnt(num_blocks * 5);
    int64_t global_bestQ = -1;
    std::vector<uint32_t> global_bestU(words, 0), global_bestV(words, 0);

    for (int ep = 0; ep < epochs; ++ep) {
        coupled_epoch_kernel<<<num_blocks, THREADS>>>(
            N_d, deg, d_nbr,
            d_bitsU, d_confU, d_bitsV, d_confV,
            d_bestU, d_bestV, d_bestQ, d_best_u_cnt, d_best_v_cnt, d_rng,
            mode_fixed, w[0], w[1], w[2], w[3], w[4],
            alt_rounds, steps_per_round, T_hi, T_lo,
            lns_period, lns_drop0, lns_drop23, disjoint14, score_s15
        );
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_bestQ.data(), d_bestQ, num_blocks * sizeof(int64_t), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_ucnt.data(), d_best_u_cnt, num_blocks * 5 * sizeof(int), cudaMemcpyDeviceToHost));
        if (!mode_fixed) CHECK_CUDA(cudaMemcpy(h_vcnt.data(), d_best_v_cnt, num_blocks * 5 * sizeof(int), cudaMemcpyDeviceToHost));

        int best_b = 0;
        for (int b = 1; b < num_blocks; ++b) {
            if (h_bestQ[b] > h_bestQ[best_b]) best_b = b;
        }
        int64_t ep_best = h_bestQ[best_b];
        int *uc = &h_ucnt[best_b * 5];
        if (mode_fixed) {
            printf("ep %02d/%02d | bestQ=%lld | U=[%d,%d,%d,%d,%d] (sz=%d)\n",
                   ep + 1, epochs, (long long)ep_best, uc[0], uc[1], uc[2], uc[3], uc[4],
                   uc[0] + uc[1] + uc[2] + uc[3] + uc[4]);
        } else {
            int *vc = &h_vcnt[best_b * 5];
            printf("ep %02d/%02d | bestQ=%lld | U=[%d,%d,%d,%d,%d] | V=[%d,%d,%d,%d,%d]\n",
                   ep + 1, epochs, (long long)ep_best,
                   uc[0], uc[1], uc[2], uc[3], uc[4],
                   vc[0], vc[1], vc[2], vc[3], vc[4]);
        }
        fflush(stdout);

        if (ep_best > global_bestQ) {
            std::vector<uint32_t> candU(words), candV(words);
            CHECK_CUDA(cudaMemcpy(candU.data(), d_bestU + (size_t)best_b * words, words * sizeof(uint32_t), cudaMemcpyDeviceToHost));
            std::vector<std::pair<int, std::vector<int>>> vertsU, vertsV;
            int cntU[5], cntV[5];
            bool ok = host_verify_c5_c7(candU, d, N_d, vertsU, cntU);
            if (!mode_fixed && ok) {
                CHECK_CUDA(cudaMemcpy(candV.data(), d_bestV + (size_t)best_b * words, words * sizeof(uint32_t), cudaMemcpyDeviceToHost));
                ok = host_verify_c5_c7(candV, d, N_d, vertsV, cntV);
            }
            if (!ok) {
                fprintf(stderr, "ERROR: Host verification failed on block %d!\n", best_b);
            } else {
                global_bestQ = ep_best;
                global_bestU = candU;
                global_bestV = candV;
                if (!out_file.empty()) {
                    save_witness_json(out_file, d, global_bestQ, vertsU, cntU,
                                      mode_fixed ? nullptr : &vertsV, mode_fixed ? nullptr : cntV);
                }
            }
        }

        // Island migration: copy top 16 elites into worst 25% of blocks (leaving 75% exploring freely!)
        if (ep + 1 < epochs) {
            std::vector<int> order(num_blocks);
            for (int b = 0; b < num_blocks; ++b) order[b] = b;
            std::sort(order.begin(), order.end(), [&](int a, int b) { return h_bestQ[a] > h_bestQ[b]; });
            int n_mig = num_blocks / 4;
            for (int k = 0; k < n_mig; ++k) {
                int dst = order[num_blocks - 1 - k];
                int src = order[k % 16];
                CHECK_CUDA(cudaMemcpy(d_bitsU + (size_t)dst * words, d_bestU + (size_t)src * words,
                                      words * sizeof(uint32_t), cudaMemcpyDeviceToDevice));
                if (!mode_fixed) {
                    CHECK_CUDA(cudaMemcpy(d_bitsV + (size_t)dst * words, d_bestV + (size_t)src * words,
                                          words * sizeof(uint32_t), cudaMemcpyDeviceToDevice));
                }
            }
        }
    }

    printf("DONE | global_bestQ=%lld\n", (long long)global_bestQ);
    cudaFree(d_nbr); cudaFree(d_bitsU); cudaFree(d_bestU); cudaFree(d_confU);
    if (!mode_fixed) { cudaFree(d_bitsV); cudaFree(d_bestV); cudaFree(d_confV); }
    cudaFree(d_bestQ); cudaFree(d_best_u_cnt); cudaFree(d_best_v_cnt); cudaFree(d_rng);
    return 0;
}
