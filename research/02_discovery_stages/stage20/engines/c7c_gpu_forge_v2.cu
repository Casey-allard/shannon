// Stage 20 Cycle 2 — Wedge C Strike 2C: RTX 4090 Turbo Bit-Sliced Coordinate-Plane POPCOUNT Forge v2
// Upgrades over Cycle 1:
//   1. Exact parallel (2, 1) gain-move detector: finds ANY pair (u, v) of non-conflicting 1-tight
//      vertices sharing the same blocker b -> deterministic |S| -> |S| + 1 jump!
//   2. Smart 2-tight kick prioritizing (b0, b1) with highest combined 1-tight degree (catches (3,2)!).
//   3. Island-model multi-epoch elite broadcast across 1024..2048 RTX 4090 blocks.
//   4. Standard C_5 adjacency ("c5_adj": "std_014"), full host 0-conflict audit before JSON dump.
// Compile: TMPDIR=.../_nvcc_tmp nvcc -O3 -arch=sm_89 c7c_gpu_forge_v2.cu -o c7c_gpu_forge_v2

#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

constexpr int MAX_D = 8;
constexpr int MAX_W = 8;        // up to 512 active slots
constexpr int MAX_S = 512;
constexpr int MAX_H = 12;
constexpr int THREADS = 256;
constexpr int MAX_T1 = 2048;
constexpr int MAX_T2 = 1024;
constexpr int MAX_T0 = 512;

__constant__ uint8_t c_dec3[343][3];
__constant__ uint8_t c_plus1[7] = {1, 2, 3, 4, 5, 6, 0};
__constant__ uint8_t c_minus1[7] = {6, 0, 1, 2, 3, 4, 5};
__constant__ uint16_t c_Hclose_mask[MAX_H];
__constant__ int c_Hweight[MAX_H];
__constant__ int c_Hsize;
__constant__ int c_D;
__constant__ int c_NV7;
__constant__ int c_W;

struct ReplicaState {
    int best_score;
    int best_size;
    int h_counts[MAX_H];
    int verts[MAX_S]; // enc = a * NV7 + v7
};

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__device__ __forceinline__ void decode_v7_dev(int v7, int D, uint8_t c[MAX_D]) {
    int rem = v7;
    int lo = rem % 343; rem /= 343;
    c[D - 3] = c_dec3[lo][0];
    c[D - 2] = c_dec3[lo][1];
    c[D - 1] = c_dec3[lo][2];
    if (D <= 6) {
        if (D >= 4) { c[D - 4] = rem % 7; rem /= 7; }
        if (D >= 5) { c[D - 5] = rem % 7; rem /= 7; }
        if (D >= 6) { c[D - 6] = rem % 7; }
    } else {
        int mid = rem % 343; rem /= 343;
        c[D - 6] = c_dec3[mid][0];
        c[D - 5] = c_dec3[mid][1];
        c[D - 4] = c_dec3[mid][2];
        c[D - 7] = rem % 7; rem /= 7;
        if (D == 8) c[0] = rem % 7;
    }
}

__device__ __forceinline__ bool dev_conflict(int enc1, int enc2, int D, int NV7) {
    int a1 = enc1 / NV7, v1 = enc1 % NV7;
    int a2 = enc2 / NV7, v2 = enc2 % NV7;
    if (!((c_Hclose_mask[a1] >> a2) & 1)) return false;
    uint8_t c1[MAX_D], c2[MAX_D];
    decode_v7_dev(v1, D, c1);
    decode_v7_dev(v2, D, c2);
    #pragma unroll
    for (int i = 0; i < MAX_D; ++i) {
        if (i >= D) break;
        int d = (int)c1[i] - (int)c2[i];
        if (d < 0) d += 7;
        if (d == 1 || d == 6) return false;
    }
    return true;
}

__device__ __forceinline__ void add_slot_t0(
    int slot, int a, int v7, const uint8_t c[MAX_D], int D, int Hsize,
    uint64_t sh_B[MAX_D][7][MAX_W], uint64_t sh_Hclose[MAX_H][MAX_W],
    uint64_t sh_active[MAX_W], int sh_slot_v[MAX_S], uint8_t sh_slot_h[MAX_S],
    uint8_t sh_slot_c[MAX_S][MAX_D])
{
    int w = slot >> 6;
    uint64_t bit = 1ULL << (slot & 63);
    sh_active[w] |= bit;
    sh_slot_v[slot] = v7;
    sh_slot_h[slot] = (uint8_t)a;
    for (int i = 0; i < D; ++i) {
        sh_slot_c[slot][i] = c[i];
        sh_B[i][c[i]][w] |= bit;
    }
    uint16_t hm = c_Hclose_mask[a];
    for (int b = 0; b < Hsize; ++b) {
        if ((hm >> b) & 1) sh_Hclose[b][w] |= bit;
    }
}

__device__ __forceinline__ void rem_slot_t0(
    int slot, int D, int Hsize,
    uint64_t sh_B[MAX_D][7][MAX_W], uint64_t sh_Hclose[MAX_H][MAX_W],
    uint64_t sh_active[MAX_W], uint8_t sh_slot_h[MAX_S],
    uint8_t sh_slot_c[MAX_S][MAX_D])
{
    int w = slot >> 6;
    uint64_t nbit = ~(1ULL << (slot & 63));
    sh_active[w] &= nbit;
    for (int i = 0; i < D; ++i) {
        sh_B[i][sh_slot_c[slot][i]][w] &= nbit;
    }
    uint16_t hm = c_Hclose_mask[sh_slot_h[slot]];
    for (int b = 0; b < Hsize; ++b) {
        if ((hm >> b) & 1) sh_Hclose[b][w] &= nbit;
    }
}

__device__ __forceinline__ int find_free_slot_t0(const uint64_t sh_active[MAX_W], int W) {
    for (int w = 0; w < W; ++w) {
        uint64_t inv = ~sh_active[w];
        if (inv) return (w << 6) + __ffsll((long long)inv) - 1;
    }
    return -1;
}

__global__ void c7c_forge_v2_kernel(
    ReplicaState *d_states,
    const ReplicaState *d_elites,
    int n_elites,
    int steps_per_epoch,
    uint64_t seed_base,
    int epoch)
{
    const int bid = blockIdx.x;
    const int tid = threadIdx.x;
    const int D = c_D;
    const int Hsize = c_Hsize;
    const int NV7 = c_NV7;
    const int W = c_W;
    const int N_TOTAL = Hsize * NV7;

    __shared__ uint64_t sh_B[MAX_D][7][MAX_W];
    __shared__ uint64_t sh_Hclose[MAX_H][MAX_W];
    __shared__ uint64_t sh_active[MAX_W];
    __shared__ int sh_slot_v[MAX_S];
    __shared__ uint8_t sh_slot_h[MAX_S];
    __shared__ uint8_t sh_slot_c[MAX_S][MAX_D];

    __shared__ int sh_t0_v[MAX_T0];
    __shared__ int sh_t1_v[MAX_T1];
    __shared__ uint16_t sh_t1_b[MAX_T1];
    __shared__ int sh_t1_cnt[MAX_S];
    __shared__ int sh_t2_v[MAX_T2];
    __shared__ uint16_t sh_t2_b0[MAX_T2];
    __shared__ uint16_t sh_t2_b1[MAX_T2];

    __shared__ int sh_n0, sh_n1, sh_n2;
    __shared__ int sh_pair_found, sh_pair_u, sh_pair_v, sh_pair_b;

    __shared__ int sh_cur_size, sh_cur_score;
    __shared__ int sh_best_size, sh_best_score;
    __shared__ int sh_best_verts[MAX_S];
    __shared__ int sh_no_imp;
    __shared__ int sh_kick_str;
    __shared__ uint64_t sh_rng;
    __shared__ int sh_rot;
    __shared__ int sh_tabu[64];
    __shared__ int sh_tabu_pos;

    // Zero shared structures
    for (int idx = tid; idx < MAX_D * 7 * MAX_W; idx += THREADS) {
        int i = idx / (7 * MAX_W);
        int r = idx % (7 * MAX_W);
        sh_B[i][r / MAX_W][r % MAX_W] = 0ULL;
    }
    for (int idx = tid; idx < MAX_H * MAX_W; idx += THREADS) {
        sh_Hclose[idx / MAX_W][idx % MAX_W] = 0ULL;
    }
    if (tid < MAX_W) sh_active[tid] = 0ULL;
    if (tid < 64) sh_tabu[tid] = -1;
    __syncthreads();

    // Thread 0 initializes state from elite pool (half blocks) or previous block state or fresh
    if (tid == 0) {
        sh_rng = seed_base ^ (uint64_t)(bid + 1) * 0x9E3779B97F4A7C15ULL ^ (uint64_t)(epoch + 1) * 0xBF58476D1CE4E5B9ULL;
        xorshift64(sh_rng);
        sh_cur_size = 0; sh_cur_score = 0;
        sh_best_size = d_states[bid].best_size;
        sh_best_score = d_states[bid].best_score;
        for (int k = 0; k < sh_best_size; ++k) sh_best_verts[k] = d_states[bid].verts[k];
        sh_no_imp = 0;
        sh_tabu_pos = 0;
        // Diverse kick strengths across blocks (2..10)
        sh_kick_str = 2 + (bid % 9);

        const ReplicaState *src = nullptr;
        if (n_elites > 0 && ((epoch > 0 && (bid & 1) == 0) || (epoch == 0 && (bid % 4) != 3))) {
            src = &d_elites[bid % n_elites];
        } else if (epoch > 0 && sh_best_size > 0 && (bid % 4) != 3) {
            src = &d_states[bid];
        }

        if (src != nullptr && src->best_size > 0) {
            int sz = src->best_size;
            // On epoch > 0, apply light perturbation to elite copies so blocks diverge immediately!
            int drop_init = (epoch > 0 || bid >= n_elites) ? (1 + (int)(xorshift64(sh_rng) % (sh_kick_str + 2))) : 0;
            for (int k = 0; k < sz; ++k) {
                int enc = src->verts[k];
                int a = enc / NV7, v7 = enc % NV7;
                uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                add_slot_t0(k, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                sh_cur_size++;
                sh_cur_score += c_Hweight[a];
            }
            if (sh_cur_score > sh_best_score) {
                sh_best_score = sh_cur_score;
                sh_best_size = sh_cur_size;
                for (int k = 0; k < sz; ++k) sh_best_verts[k] = src->verts[k];
            }
            for (int d = 0; d < drop_init && sh_cur_size > 2; ++d) {
                int target = (int)(xorshift64(sh_rng) % sh_cur_size);
                int seen = 0;
                for (int s = 0; s < W * 64; ++s) {
                    if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                        if (seen == target) {
                            sh_cur_score -= c_Hweight[sh_slot_h[s]];
                            rem_slot_t0(s, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                            sh_cur_size--;
                            break;
                        }
                        seen++;
                    }
                }
            }
        } else {
            // Fresh random seed vertex
            int enc = (int)(xorshift64(sh_rng) % N_TOTAL);
            int a = enc / NV7, v7 = enc % NV7;
            uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
            add_slot_t0(0, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
            sh_cur_size = 1;
            sh_cur_score = c_Hweight[a];
        }
        sh_rot = (int)(xorshift64(sh_rng) % N_TOTAL);
    }
    __syncthreads();

    const int max_stall = 18 + (bid % 24);

    for (int step = 0; step < steps_per_epoch; ++step) {
        if (tid == 0) {
            sh_n0 = 0; sh_n1 = 0; sh_n2 = 0;
            sh_pair_found = 0;
            sh_rot = (int)(xorshift64(sh_rng) % N_TOTAL);
        }
        for (int s = tid; s < W * 64; s += THREADS) sh_t1_cnt[s] = 0;
        __syncthreads();

        int rot = sh_rot;
        // Parallel scan over ALL N_TOTAL vertices using coordinate-plane bitmask POPCOUNT!
        for (int idx = tid; idx < N_TOTAL; idx += THREADS) {
            int enc = idx + rot;
            if (enc >= N_TOTAL) enc -= N_TOTAL;
            int a = enc / NV7;
            int v7 = enc % NV7;
            uint8_t c[MAX_D];
            decode_v7_dev(v7, D, c);

            int cnt = 0;
            int b0 = -1, b1 = -1;
            if (W == 1) {
                uint64_t m = sh_Hclose[a][0];
                #pragma unroll
                for (int i = 0; i < MAX_D; ++i) {
                    if (i >= D) break;
                    uint8_t ci = c[i];
                    m &= ~(sh_B[i][c_plus1[ci]][0] | sh_B[i][c_minus1[ci]][0]);
                }
                cnt = __popcll(m);
                if (cnt == 1) {
                    b0 = __ffsll((long long)m) - 1;
                } else if (cnt == 2) {
                    b0 = __ffsll((long long)m) - 1;
                    m &= m - 1ULL;
                    b1 = __ffsll((long long)m) - 1;
                }
            } else {
                #pragma unroll
                for (int w = 0; w < MAX_W; ++w) {
                    if (w >= W) break;
                    uint64_t m = sh_Hclose[a][w];
                    if (!m) continue;
                    #pragma unroll
                    for (int i = 0; i < MAX_D; ++i) {
                        if (i >= D) break;
                        uint8_t ci = c[i];
                        m &= ~(sh_B[i][c_plus1[ci]][w] | sh_B[i][c_minus1[ci]][w]);
                    }
                    if (m) {
                        int pc = __popcll(m);
                        cnt += pc;
                        if (cnt <= 2) {
                            while (m) {
                                int bit = __ffsll((long long)m) - 1;
                                int slot = (w << 6) + bit;
                                if (b0 < 0) b0 = slot;
                                else b1 = slot;
                                m &= m - 1ULL;
                            }
                        } else {
                            break;
                        }
                    }
                }
            }

            if (cnt == 0) {
                int p = atomicAdd(&sh_n0, 1);
                if (p < MAX_T0) sh_t0_v[p] = enc;
            } else if (cnt == 1) {
                // Exclude vertex already in active set!
                if (!(sh_slot_h[b0] == (uint8_t)a && sh_slot_v[b0] == v7)) {
                    atomicAdd(&sh_t1_cnt[b0], 1);
                    int p = atomicAdd(&sh_n1, 1);
                    if (p < MAX_T1) {
                        sh_t1_v[p] = enc;
                        sh_t1_b[p] = (uint16_t)b0;
                    }
                }
            } else if (cnt == 2) {
                int p = atomicAdd(&sh_n2, 1);
                if (p < MAX_T2) {
                    sh_t2_v[p] = enc;
                    sh_t2_b0[p] = (uint16_t)b0;
                    sh_t2_b1[p] = (uint16_t)b1;
                }
            }
        }
        __syncthreads();

        int n0 = min(sh_n0, MAX_T0);
        int n1 = min(sh_n1, MAX_T1);
        int n2 = min(sh_n2, MAX_T2);

        // If n0 == 0 and n1 >= 2: EXACT PARALLEL (2, 1) GAIN-MOVE DETECTOR!!
        // Check all pairs (i, j) in sh_t1 with sh_t1_b[i] == sh_t1_b[j] and non-conflicting!
        if (n0 == 0 && n1 >= 2) {
            // First count accurately per blocker (avoiding 16-bit atomic subtlety)
            for (int i = tid; i < n1; i += THREADS) {
                int bi = sh_t1_b[i];
                if (sh_pair_found) break;
                int ui = sh_t1_v[i];
                int wu = c_Hweight[ui / NV7];
                int wb = c_Hweight[sh_slot_h[bi]];
                for (int j = i + 1; j < n1; ++j) {
                    if ((int)sh_t1_b[j] == bi) {
                        int vj = sh_t1_v[j];
                        if (wu + c_Hweight[vj / NV7] > wb && !dev_conflict(ui, vj, D, NV7)) {
                            if (atomicCAS(&sh_pair_found, 0, 1) == 0) {
                                sh_pair_u = ui;
                                sh_pair_v = vj;
                                sh_pair_b = bi;
                            }
                            break;
                        }
                    }
                }
            }
            __syncthreads();
        }

        if (tid == 0) {
            if (n0 > 0) {
                // Insert highest-weight (random tie-break) 0-tight vertex
                int r0 = (int)(xorshift64(sh_rng) % n0);
                int best_i = r0;
                int best_w = c_Hweight[sh_t0_v[r0] / NV7];
                int lim = min(n0, 32);
                for (int k = 1; k < lim; ++k) {
                    int i = (r0 + k) % n0;
                    int wv = c_Hweight[sh_t0_v[i] / NV7];
                    if (wv > best_w) { best_w = wv; best_i = i; }
                }
                int enc = sh_t0_v[best_i];
                int slot = find_free_slot_t0(sh_active, W);
                if (slot >= 0) {
                    int a = enc / NV7, v7 = enc % NV7;
                    uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                    add_slot_t0(slot, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                    sh_cur_size++;
                    sh_cur_score += c_Hweight[a];
                    sh_no_imp = 0;
                }
            } else if (sh_pair_found) {
                // DETERMINISTIC (2, 1) GAIN MOVE!! Evict sh_pair_b, insert sh_pair_u & sh_pair_v!
                int b = sh_pair_b;
                sh_cur_score -= c_Hweight[sh_slot_h[b]];
                rem_slot_t0(b, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                sh_cur_size--;
                int u = sh_pair_u, v = sh_pair_v;
                uint8_t c1[MAX_D], c2[MAX_D];
                int au = u / NV7, vu = u % NV7;
                decode_v7_dev(vu, D, c1);
                add_slot_t0(b, au, vu, c1, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                sh_cur_size++; sh_cur_score += c_Hweight[au];
                int s2 = find_free_slot_t0(sh_active, W);
                if (s2 >= 0) {
                    int av = v / NV7, vv = v % NV7;
                    decode_v7_dev(vv, D, c2);
                    add_slot_t0(s2, av, vv, c2, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                    sh_cur_size++; sh_cur_score += c_Hweight[av];
                }
                sh_no_imp = 0;
            } else {
                sh_no_imp++;
                bool do_kick = (sh_no_imp >= max_stall) || (n1 == 0);
                if (!do_kick) {
                    // Non-tabu (1, 1) plateau swap!
                    int r0 = (int)(xorshift64(sh_rng) % n1);
                    int chosen = -1;
                    int lim = min(n1, 128);
                    for (int k = 0; k < lim; ++k) {
                        int i = (r0 + k) % n1;
                        int enc = sh_t1_v[i];
                        int b = sh_t1_b[i];
                        if (c_Hweight[enc / NV7] < c_Hweight[sh_slot_h[b]]) continue;
                        bool is_tabu = false;
                        for (int t = 0; t < 64; ++t) if (sh_tabu[t] == enc) { is_tabu = true; break; }
                        if (!is_tabu) { chosen = i; break; }
                    }
                    if (chosen >= 0) {
                        int b = sh_t1_b[chosen];
                        int enc = sh_t1_v[chosen];
                        int old_enc = sh_slot_h[b] * NV7 + sh_slot_v[b];
                        sh_tabu[sh_tabu_pos & 63] = old_enc;
                        sh_tabu_pos++;
                        sh_cur_score -= c_Hweight[sh_slot_h[b]];
                        rem_slot_t0(b, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                        int a = enc / NV7, v7 = enc % NV7;
                        uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                        add_slot_t0(b, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                        sh_cur_score += c_Hweight[a];
                    } else {
                        do_kick = true;
                    }
                }
                if (do_kick) {
                    sh_no_imp = 0;
                    uint64_t r = xorshift64(sh_rng);
                    if (n2 > 0 && (r % 3ULL) != 2ULL) {
                        // Smart 2-tight kick: sample 8 candidates and pick one whose blockers have max T1 coverage!
                        int best_idx = (int)((r >> 8) % n2);
                        int best_deg = -1;
                        int tries = min(n2, 8);
                        for (int t = 0; t < tries; ++t) {
                            int idx2 = (int)((xorshift64(sh_rng)) % n2);
                            int b0 = sh_t2_b0[idx2], b1 = sh_t2_b1[idx2];
                            int deg = (int)sh_t1_cnt[b0] + (int)sh_t1_cnt[b1];
                            if (deg > best_deg) { best_deg = deg; best_idx = idx2; }
                        }
                        int enc = sh_t2_v[best_idx];
                        int b0 = sh_t2_b0[best_idx], b1 = sh_t2_b1[best_idx];
                        if ((sh_active[b0 >> 6] >> (b0 & 63)) & 1ULL) {
                            sh_cur_score -= c_Hweight[sh_slot_h[b0]];
                            rem_slot_t0(b0, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                            sh_cur_size--;
                        }
                        if (b1 != b0 && ((sh_active[b1 >> 6] >> (b1 & 63)) & 1ULL)) {
                            sh_cur_score -= c_Hweight[sh_slot_h[b1]];
                            rem_slot_t0(b1, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                            sh_cur_size--;
                        }
                        int a = enc / NV7, v7 = enc % NV7;
                        uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                        add_slot_t0(b0, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                        sh_cur_size++; sh_cur_score += c_Hweight[a];
                    } else {
                        // Ruin-and-recreate kick (2..sh_kick_str drops + optional 2-tight force-insert)
                        int drop = 2 + (int)((r >> 12) % sh_kick_str);
                        for (int k = 0; k < drop && sh_cur_size > 2; ++k) {
                            int target = (int)(xorshift64(sh_rng) % sh_cur_size);
                            int seen = 0;
                            for (int s = 0; s < W * 64; ++s) {
                                if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                                    if (seen == target) {
                                        sh_cur_score -= c_Hweight[sh_slot_h[s]];
                                        rem_slot_t0(s, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                                        sh_cur_size--;
                                        break;
                                    }
                                    seen++;
                                }
                            }
                        }
                    }
                }
            }

            if (sh_cur_score > sh_best_score) {
                sh_best_score = sh_cur_score;
                sh_best_size = sh_cur_size;
                int p = 0;
                for (int s = 0; s < W * 64; ++s) {
                    if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                        sh_best_verts[p++] = sh_slot_h[s] * NV7 + sh_slot_v[s];
                    }
                }
            }
        }
        __syncthreads();
    }

    // Write back best state
    if (tid == 0) {
        d_states[bid].best_score = sh_best_score;
        d_states[bid].best_size = sh_best_size;
        for (int a = 0; a < Hsize; ++a) d_states[bid].h_counts[a] = 0;
        for (int k = 0; k < sh_best_size; ++k) {
            int enc = sh_best_verts[k];
            d_states[bid].verts[k] = enc;
            d_states[bid].h_counts[enc / NV7]++;
        }
    }
}

// Host utilities
static void decode_host(int v7, int D, int c[MAX_D]) {
    int rem = v7;
    for (int i = D - 1; i >= 0; --i) { c[i] = rem % 7; rem /= 7; }
}

static bool host_conflict(int enc1, int enc2, int D, int nv7, const std::vector<uint16_t> &hclose) {
    int a1 = enc1 / nv7, v1 = enc1 % nv7;
    int a2 = enc2 / nv7, v2 = enc2 % nv7;
    if (!((hclose[a1] >> a2) & 1)) return false;
    int c1[MAX_D], c2[MAX_D];
    decode_host(v1, D, c1);
    decode_host(v2, D, c2);
    for (int i = 0; i < D; ++i) {
        int d = (c1[i] - c2[i] + 7) % 7;
        if (d == 1 || d == 6) return false;
    }
    return true;
}

static bool verify_indep_host(const std::vector<int> &verts, int D, int nv7, const std::vector<uint16_t> &hclose) {
    for (size_t i = 0; i < verts.size(); ++i)
        for (size_t j = i + 1; j < verts.size(); ++j)
            if (verts[i] == verts[j] || host_conflict(verts[i], verts[j], D, nv7, hclose)) {
                fprintf(stderr, "FATAL HOST VERIFY FAIL at %zu (%d) vs %zu (%d)\n", i, verts[i], j, verts[j]);
                return false;
            }
    return true;
}

static void build_H(const std::string &hname, std::vector<uint16_t> &hclose, std::vector<int> &hw) {
    if (hname == "K1") {
        hclose = {1}; hw = {1};
    } else if (hname == "C5") {
        hclose.assign(5, 0); hw.assign(5, 1);
        for (int a = 0; a < 5; ++a)
            hclose[a] = (1 << a) | (1 << ((a + 1) % 5)) | (1 << ((a + 4) % 5));
    } else if (hname == "C7") {
        hclose.assign(7, 0); hw.assign(7, 1);
        for (int a = 0; a < 7; ++a)
            hclose[a] = (1 << a) | (1 << ((a + 1) % 7)) | (1 << ((a + 6) % 7));
    } else {
        fprintf(stderr, "Unknown H: %s\n", hname.c_str()); exit(1);
    }
}

static std::vector<int> load_seed_file(const std::string &path, int D, int nv7) {
    std::vector<int> out;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open seed file: %s\n", path.c_str()); exit(1); }
    std::string line;
    while (std::getline(fin, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::stringstream ss(line);
        int a; if (!(ss >> a)) continue;
        int v7 = 0;
        for (int i = 0; i < D; ++i) { int x; ss >> x; v7 = v7 * 7 + ((x % 7 + 7) % 7); }
        out.push_back(a * nv7 + v7);
    }
    return out;
}

int main(int argc, char **argv) {
    std::string hname = "C5", out_json = "", seed_path = "";
    int D = 4, blocks = 1024, epochs = 8, steps = 4000, max_slots = 64;
    uint64_t seed = 20260720ULL;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--H" && i + 1 < argc) hname = argv[++i];
        else if (a == "--D" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--blocks" && i + 1 < argc) blocks = atoi(argv[++i]);
        else if (a == "--epochs" && i + 1 < argc) epochs = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--max-slots" && i + 1 < argc) max_slots = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seed-file" && i + 1 < argc) seed_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_json = argv[++i];
    }

    int nv7 = 1;
    for (int i = 0; i < D; ++i) nv7 *= 7;
    int W = (max_slots + 63) / 64;
    if (W > MAX_W) { fprintf(stderr, "W=%d > MAX_W=%d\n", W, MAX_W); exit(1); }

    std::vector<uint16_t> hclose; std::vector<int> hw;
    build_H(hname, hclose, hw);
    int Hsize = (int)hclose.size();

    uint8_t h_dec3[343][3];
    for (int i = 0; i < 343; ++i) { h_dec3[i][0] = i / 49; h_dec3[i][1] = (i / 7) % 7; h_dec3[i][2] = i % 7; }
    CUDA_CHECK(cudaMemcpyToSymbol(c_dec3, h_dec3, sizeof(h_dec3)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hclose_mask, hclose.data(), Hsize * sizeof(uint16_t)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hweight, hw.data(), Hsize * sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hsize, &Hsize, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_D, &D, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV7, &nv7, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_W, &W, sizeof(int)));

    std::vector<ReplicaState> h_states(blocks);
    memset(h_states.data(), 0, blocks * sizeof(ReplicaState));
    std::vector<ReplicaState> h_elites;
    if (!seed_path.empty()) {
        auto sv = load_seed_file(seed_path, D, nv7);
        if (!verify_indep_host(sv, D, nv7, hclose)) {
            fprintf(stderr, "Seed file invalid!\n"); exit(1);
        }
        ReplicaState st{};
        st.best_size = (int)sv.size();
        st.best_score = (int)sv.size();
        for (size_t i = 0; i < sv.size(); ++i) {
            st.verts[i] = sv[i];
            st.h_counts[sv[i] / nv7]++;
        }
        h_elites.push_back(st);
        printf("[SEED] Loaded %zu verified vertices from %s\n", sv.size(), seed_path.c_str());
    }

    ReplicaState *d_states = nullptr, *d_elites = nullptr;
    CUDA_CHECK(cudaMalloc(&d_states, blocks * sizeof(ReplicaState)));
    CUDA_CHECK(cudaMalloc(&d_elites, 16 * sizeof(ReplicaState)));
    CUDA_CHECK(cudaMemcpy(d_states, h_states.data(), blocks * sizeof(ReplicaState), cudaMemcpyHostToDevice));

    ReplicaState global_best{};
    if (!h_elites.empty()) global_best = h_elites[0];

    printf("[C7C-V2] H=%s D=%d NV=%d W=%d blocks=%d epochs=%d steps=%d\n",
           hname.c_str(), D, Hsize * nv7, W, blocks, epochs, steps);
    fflush(stdout);

    for (int ep = 0; ep < epochs; ++ep) {
        int ne = (int)h_elites.size();
        if (ne > 0) CUDA_CHECK(cudaMemcpy(d_elites, h_elites.data(), ne * sizeof(ReplicaState), cudaMemcpyHostToDevice));
        c7c_forge_v2_kernel<<<blocks, THREADS>>>(d_states, d_elites, ne, steps, seed, ep);
        CUDA_CHECK(cudaDeviceSynchronize());
        CUDA_CHECK(cudaMemcpy(h_states.data(), d_states, blocks * sizeof(ReplicaState), cudaMemcpyDeviceToHost));

        // Sort blocks by score and collect top-16 diverse elites
        std::vector<int> ord(blocks);
        for (int i = 0; i < blocks; ++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_states[a].best_score > h_states[b].best_score; });

        if (h_states[ord[0]].best_score > global_best.best_score) {
            global_best = h_states[ord[0]];
        }
        // Build elite pool of up to 16 distinct best states
        std::vector<ReplicaState> next_elites;
        next_elites.push_back(global_best);
        for (int idx : ord) {
            if ((int)next_elites.size() >= 16) break;
            if (h_states[idx].best_score < global_best.best_score - 2) break;
            bool dup = false;
            for (auto &e : next_elites) {
                if (e.best_size == h_states[idx].best_size && e.verts[0] == h_states[idx].verts[0] &&
                    e.verts[e.best_size - 1] == h_states[idx].verts[h_states[idx].best_size - 1]) {
                    dup = true; break;
                }
            }
            if (!dup) next_elites.push_back(h_states[idx]);
        }
        h_elites = std::move(next_elites);

        int cnt_best = 0;
        for (int i = 0; i < blocks; ++i) if (h_states[i].best_score == global_best.best_score) cnt_best++;
        int c5_lift = 0;
        if (hname == "C5") {
            for (int a = 0; a < 5; ++a) c5_lift += global_best.h_counts[a] * global_best.h_counts[(2 * a) % 5];
        }
        printf("  [ep %d/%d] best=%d (hits=%d/%d) counts=[", ep + 1, epochs, global_best.best_score, cnt_best, blocks);
        for (int a = 0; a < Hsize; ++a) printf("%s%d", a ? "," : "", global_best.h_counts[a]);
        if (hname == "C5") {
            printf("] C5^2_lift(d=%d)=%d (root=%.9f)\n", 2 * D, c5_lift, pow((double)c5_lift, 1.0 / (2 * D)));
        } else {
            printf("] root_%d=%.9f\n", D, pow((double)global_best.best_size, 1.0 / D));
        }
        fflush(stdout);
    }

    std::vector<int> best_v(global_best.verts, global_best.verts + global_best.best_size);
    if (!verify_indep_host(best_v, D, nv7, hclose)) {
        fprintf(stderr, "VERIFICATION FAILED!\n"); exit(1);
    }
    printf("[HOST VERIFIED 0 CONFLICTS] H=%s D=%d M=%zu\n", hname.c_str(), D, best_v.size());

    if (!out_json.empty()) {
        std::ofstream fout(out_json);
        fout << "{\n";
        fout << "  \"graph\": \"" << hname << " x (C_7^c)^" << D << "\",\n";
        fout << "  \"H\": \"" << hname << "\",\n";
        if (hname == "C5") fout << "  \"c5_adj\": \"std_014\",\n";
        fout << "  \"d\": " << D << ",\n";
        fout << "  \"size\": " << best_v.size() << ",\n";
        fout << "  \"h_counts\": [";
        for (int a = 0; a < Hsize; ++a) fout << (a ? "," : "") << global_best.h_counts[a];
        fout << "],\n";
        if (hname == "C5") {
            int lift = 0;
            for (int a = 0; a < 5; ++a) lift += global_best.h_counts[a] * global_best.h_counts[(2 * a) % 5];
            fout << "  \"c5_sq_lift_dim\": " << (2 * D) << ",\n";
            fout << "  \"c5_sq_lift_size\": " << lift << ",\n";
            fout << "  \"c7c_lb_root\": " << pow((double)lift, 1.0 / (2 * D)) << ",\n";
        } else {
            fout << "  \"c7c_lb_root\": " << pow((double)best_v.size(), 1.0 / D) << ",\n";
        }
        fout << "  \"vertices\": [\n";
        for (size_t i = 0; i < best_v.size(); ++i) {
            int a = best_v[i] / nv7, v7 = best_v[i] % nv7;
            int c[MAX_D]; decode_host(v7, D, c);
            fout << "    [" << a << ", [";
            for (int k = 0; k < D; ++k) fout << (k ? "," : "") << c[k];
            fout << "]]" << (i + 1 < best_v.size() ? "," : "") << "\n";
        }
        fout << "  ]\n}\n";
    }
    cudaFree(d_states); cudaFree(d_elites);
    return 0;
}
