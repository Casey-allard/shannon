// Stage 21 Cycle 1 — Wedge A Strike 1A: Unified RTX 4090 Bit-Sliced Paley/VT x (C_7^c)^d Forge
// Features:
//   1. Arbitrary vertex-transitive/Paley catalyst H up to 32 vertices (C5, P13, P17, P29, K1, QRHO5).
//   2. Dual exact objectives:
//        --obj size : maximize |U| (tie-break by exact quadratic lift Q_{r,c})
//        --obj quad : DIRECTLY maximize exact quadratic lift Q_{r,0}(u) = sum_x u_x * u_{r*x mod p}
//                     using exact (1,1) Q-improving swaps AND exact parallel (2,1) Q-improving moves!
//        --obj hybrid : half blocks run --obj quad, half run --obj size (Island-Model broadcast by Q_max!)
//   3. Diagonal coordinate-cycle quotient mode (H = QRHO5, D = 5):
//        (C_5 x (C_7^c)^5) / <(1, rho)> on 16,807v in a SINGLE uint64_t register (W=1)!
//   4. Multi-seed JSON loader (supports Stage 20 witness JSON or seed-bank JSON),
//      exact host 0-conflict audit + exact max_{r,c} Q_{r,c} lift evaluation.
// Compile:
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 \
//     paley_c7c_gpu_forge.cu -o paley_c7c_gpu_forge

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

constexpr int MAX_D = 6;
constexpr int MAX_W = 4;        // up to 256 active slots
constexpr int MAX_S = 256;
constexpr int MAX_H = 32;
constexpr int THREADS = 256;
constexpr int MAX_T0 = 512;
constexpr int MAX_T1 = 2048;
constexpr int MAX_T2 = 1024;

__constant__ uint8_t c_dec3[343][3];
__constant__ uint8_t c_plus1[7] = {1, 2, 3, 4, 5, 6, 0};
__constant__ uint8_t c_minus1[7] = {6, 0, 1, 2, 3, 4, 5};
__constant__ uint32_t c_Hclose_mask[MAX_H];
__constant__ uint8_t c_tau[MAX_H];
__constant__ uint8_t c_tau_inv[MAX_H];
__constant__ int c_Hsize;
__constant__ int c_D;
__constant__ int c_NV7;
__constant__ int c_W;
__constant__ int c_is_self_compl; // 1 for C5, P13, P17, P29
__constant__ int c_obj_mode;      // 0 = size, 1 = quad, 2 = hybrid, 3 = sizeq (lexicographic |U| then Q)
__constant__ int c_qrho_mode;     // 1 = QRHO5 on (C_7^c)^5

struct ReplicaState {
    int best_primary; // Q_max (in quad/hybrid) or size (in size/qrho)
    int best_size;
    int best_q;
    int h_counts[MAX_H];
    int verts[MAX_S]; // enc = a * NV7 + v7 (or v7 in qrho)
};

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__device__ __forceinline__ void decode_v7_dev(int v7, int D, uint8_t c[MAX_D]) {
    int rem = v7;
    if (D == 2) {
        c[1] = rem % 7; c[0] = rem / 7;
        return;
    }
    int lo = rem % 343; rem /= 343;
    c[D - 3] = c_dec3[lo][0];
    c[D - 2] = c_dec3[lo][1];
    c[D - 1] = c_dec3[lo][2];
    if (D >= 4) { c[D - 4] = rem % 7; rem /= 7; }
    if (D >= 5) { c[D - 5] = rem % 7; rem /= 7; }
    if (D >= 6) { c[D - 6] = rem % 7; }
}

__device__ __forceinline__ bool dev_conflict_c7c_pair(const uint8_t c1[MAX_D], const uint8_t c2[MAX_D], int D) {
    #pragma unroll
    for (int i = 0; i < MAX_D; ++i) {
        if (i >= D) break;
        int d = (int)c1[i] - (int)c2[i];
        if (d < 0) d += 7;
        if (d == 1 || d == 6) return false;
    }
    return true;
}

__device__ __forceinline__ bool dev_conflict(int enc1, int enc2, int D, int NV7) {
    if (c_qrho_mode) {
        uint8_t c1[MAX_D], c2[MAX_D];
        decode_v7_dev(enc1, 5, c1);
        decode_v7_dev(enc2, 5, c2);
        // Check 0, +1, -1 cyclic coordinate shifts
        bool k0 = true, k1 = true, k2 = true;
        #pragma unroll
        for (int i = 0; i < 5; ++i) {
            int d0 = (int)c1[i] - (int)c2[i]; if (d0 < 0) d0 += 7;
            if (d0 == 1 || d0 == 6) k0 = false;
            int d1 = (int)c1[i] - (int)c2[(i + 1) % 5]; if (d1 < 0) d1 += 7;
            if (d1 == 1 || d1 == 6) k1 = false;
            int d2 = (int)c1[i] - (int)c2[(i + 4) % 5]; if (d2 < 0) d2 += 7;
            if (d2 == 1 || d2 == 6) k2 = false;
        }
        return k0 || k1 || k2;
    }
    int a1 = enc1 / NV7, v1 = enc1 % NV7;
    int a2 = enc2 / NV7, v2 = enc2 % NV7;
    if (!((c_Hclose_mask[a1] >> a2) & 1U)) return false;
    uint8_t c1[MAX_D], c2[MAX_D];
    decode_v7_dev(v1, D, c1);
    decode_v7_dev(v2, D, c2);
    return dev_conflict_c7c_pair(c1, c2, D);
}

__device__ __forceinline__ bool dev_qrho_valid(const uint8_t c[MAX_D]) {
    // Valid iff x is NOT close to rho(x) in (C_7^c)^5, i.e. exists i with |c[i] - c[(i+1)%5]|_7 == 1
    #pragma unroll
    for (int i = 0; i < 5; ++i) {
        int d = (int)c[i] - (int)c[(i + 1) % 5];
        if (d < 0) d += 7;
        if (d == 1 || d == 6) return true;
    }
    return false;
}

__device__ __forceinline__ int eval_Q_canonical(const int h_cnt[MAX_H], int Hsize) {
    int q = 0;
    for (int x = 0; x < Hsize; ++x) {
        q += h_cnt[x] * h_cnt[c_tau[x]];
    }
    return q;
}

__device__ __forceinline__ int delta_Q_add(const int h_cnt[MAX_H], int a) {
    int ta = c_tau[a];
    int tia = c_tau_inv[a];
    return h_cnt[ta] + h_cnt[tia] + (ta == a ? 1 : 0);
}

__device__ __forceinline__ int delta_Q_rem(const int h_cnt[MAX_H], int b) {
    int tb = c_tau[b];
    int tib = c_tau_inv[b];
    return -(h_cnt[tb] + h_cnt[tib] - (tb == b ? 1 : 0));
}

__device__ __forceinline__ int delta_Q_swap11(const int h_cnt[MAX_H], int b, int a) {
    if (a == b) return 0;
    int d1 = delta_Q_rem(h_cnt, b);
    int ta = c_tau[a], tia = c_tau_inv[a];
    int ha_t = h_cnt[ta] - (ta == b ? 1 : 0);
    int ha_ti = h_cnt[tia] - (tia == b ? 1 : 0);
    int d2 = ha_t + ha_ti + (ta == a ? 1 : 0);
    return d1 + d2;
}

__device__ __forceinline__ int delta_Q_swap21(const int h_cnt[MAX_H], int b, int a1, int a2) {
    // Exact sequential delta: -e_b, +e_a1, +e_a2
    int d = delta_Q_rem(h_cnt, b);
    int t1 = c_tau[a1], ti1 = c_tau_inv[a1];
    int c_t1 = h_cnt[t1] - (t1 == b ? 1 : 0);
    int c_ti1 = h_cnt[ti1] - (ti1 == b ? 1 : 0);
    d += c_t1 + c_ti1 + (t1 == a1 ? 1 : 0);
    int t2 = c_tau[a2], ti2 = c_tau_inv[a2];
    int c_t2 = h_cnt[t2] - (t2 == b ? 1 : 0) + (t2 == a1 ? 1 : 0);
    int c_ti2 = h_cnt[ti2] - (ti2 == b ? 1 : 0) + (ti2 == a1 ? 1 : 0);
    d += c_t2 + c_ti2 + (t2 == a2 ? 1 : 0);
    return d;
}

__device__ __forceinline__ void add_slot_t0(
    int slot, int a, int v7, const uint8_t c[MAX_D], int D, int Hsize,
    uint64_t sh_B[MAX_D][7][MAX_W], uint64_t sh_Hclose[MAX_H][MAX_W],
    uint64_t sh_active[MAX_W], int sh_slot_v[MAX_S], uint8_t sh_slot_h[MAX_S],
    uint8_t sh_slot_c[MAX_S][MAX_D], int sh_h_cnt[MAX_H])
{
    int w = slot >> 6;
    uint64_t bit = 1ULL << (slot & 63);
    sh_active[w] |= bit;
    sh_slot_v[slot] = v7;
    sh_slot_h[slot] = (uint8_t)a;
    sh_h_cnt[a]++;
    for (int i = 0; i < D; ++i) {
        sh_slot_c[slot][i] = c[i];
        sh_B[i][c[i]][w] |= bit;
    }
    if (!c_qrho_mode) {
        uint32_t hm = c_Hclose_mask[a];
        for (int b = 0; b < Hsize; ++b) {
            if ((hm >> b) & 1U) sh_Hclose[b][w] |= bit;
        }
    }
}

__device__ __forceinline__ void rem_slot_t0(
    int slot, int D, int Hsize,
    uint64_t sh_B[MAX_D][7][MAX_W], uint64_t sh_Hclose[MAX_H][MAX_W],
    uint64_t sh_active[MAX_W], uint8_t sh_slot_h[MAX_S],
    uint8_t sh_slot_c[MAX_S][MAX_D], int sh_h_cnt[MAX_H])
{
    int w = slot >> 6;
    uint64_t nbit = ~(1ULL << (slot & 63));
    int a = sh_slot_h[slot];
    sh_active[w] &= nbit;
    sh_h_cnt[a]--;
    for (int i = 0; i < D; ++i) {
        sh_B[i][sh_slot_c[slot][i]][w] &= nbit;
    }
    if (!c_qrho_mode) {
        uint32_t hm = c_Hclose_mask[a];
        for (int b = 0; b < Hsize; ++b) {
            if ((hm >> b) & 1U) sh_Hclose[b][w] &= nbit;
        }
    }
}

__device__ __forceinline__ int find_free_slot_t0(const uint64_t sh_active[MAX_W], int W) {
    for (int w = 0; w < W; ++w) {
        uint64_t inv = ~sh_active[w];
        if (inv) return (w << 6) + __ffsll((long long)inv) - 1;
    }
    return -1;
}

__global__ void paley_c7c_kernel(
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
    const int N_TOTAL = c_qrho_mode ? NV7 : (Hsize * NV7);
    const bool use_quad = (c_is_self_compl != 0) && ((c_obj_mode == 1) || (c_obj_mode == 2 && (bid & 1) == 0));
    const bool use_sizeq = (c_is_self_compl != 0) && (c_obj_mode == 3);

    __shared__ uint64_t sh_B[MAX_D][7][MAX_W];
    __shared__ uint64_t sh_Hclose[MAX_H][MAX_W];
    __shared__ uint64_t sh_active[MAX_W];
    __shared__ int sh_slot_v[MAX_S];
    __shared__ uint8_t sh_slot_h[MAX_S];
    __shared__ uint8_t sh_slot_c[MAX_S][MAX_D];
    __shared__ int sh_h_cnt[MAX_H];

    __shared__ int sh_t0_v[MAX_T0];
    __shared__ int sh_t1_v[MAX_T1];
    __shared__ uint16_t sh_t1_b[MAX_T1];
    __shared__ int sh_t1_cnt[MAX_S];
    __shared__ int sh_t2_v[MAX_T2];
    __shared__ uint16_t sh_t2_b0[MAX_T2];
    __shared__ uint16_t sh_t2_b1[MAX_T2];

    __shared__ int sh_n0, sh_n1, sh_n2;
    __shared__ int sh_pair_found, sh_pair_u, sh_pair_v, sh_pair_b, sh_pair_dq;

    __shared__ int sh_cur_size, sh_cur_q;
    __shared__ int sh_best_primary, sh_best_size, sh_best_q;
    __shared__ int sh_best_verts[MAX_S];
    __shared__ int sh_no_imp;
    __shared__ int sh_kick_str;
    __shared__ uint64_t sh_rng;
    __shared__ int sh_rot;
    __shared__ int sh_tabu[64];
    __shared__ int sh_tabu_pos;

    for (int idx = tid; idx < MAX_D * 7 * MAX_W; idx += THREADS) {
        int i = idx / (7 * MAX_W);
        int r = idx % (7 * MAX_W);
        sh_B[i][r / MAX_W][r % MAX_W] = 0ULL;
    }
    for (int idx = tid; idx < MAX_H * MAX_W; idx += THREADS) {
        sh_Hclose[idx / MAX_W][idx % MAX_W] = 0ULL;
    }
    if (tid < MAX_W) sh_active[tid] = 0ULL;
    if (tid < MAX_H) sh_h_cnt[tid] = 0;
    if (tid < 64) sh_tabu[tid] = -1;
    __syncthreads();

    if (tid == 0) {
        sh_rng = seed_base ^ (uint64_t)(bid + 1) * 0x9E3779B97F4A7C15ULL ^ (uint64_t)(epoch + 1) * 0xBF58476D1CE4E5B9ULL;
        xorshift64(sh_rng);
        sh_cur_size = 0; sh_cur_q = 0;
        sh_best_primary = d_states[bid].best_primary;
        sh_best_size = d_states[bid].best_size;
        sh_best_q = d_states[bid].best_q;
        for (int k = 0; k < sh_best_size; ++k) sh_best_verts[k] = d_states[bid].verts[k];
        sh_no_imp = 0;
        sh_tabu_pos = 0;
        sh_kick_str = 2 + (bid % 9);

        const ReplicaState *src = nullptr;
        if (n_elites > 0 && ((epoch > 0 && (bid % 4) < 2) || (epoch == 0 && (bid % 4) != 3))) {
            src = &d_elites[bid % n_elites];
        } else if (epoch > 0 && sh_best_size > 0 && (bid % 4) != 3) {
            src = &d_states[bid];
        }

        if (src != nullptr && src->best_size > 0) {
            int sz = src->best_size;
            int drop_init = (epoch > 0 || bid >= n_elites) ? (1 + (int)(xorshift64(sh_rng) % (sh_kick_str + 2))) : 0;
            // On epoch 0 with seeds, keep first quarter of blocks unperturbed so immediate (1,1)/(2,1) gains fire!
            if (epoch == 0 && bid < 64) drop_init = 0;
            for (int k = 0; k < sz; ++k) {
                int enc = src->verts[k];
                int a = c_qrho_mode ? 0 : (enc / NV7);
                int v7 = c_qrho_mode ? enc : (enc % NV7);
                uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                add_slot_t0(k, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c, sh_h_cnt);
                sh_cur_size++;
            }
            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
            int prim = use_quad ? sh_cur_q : sh_cur_size;
            if (prim > sh_best_primary || (prim == sh_best_primary && sh_cur_q > sh_best_q)) {
                sh_best_primary = prim;
                sh_best_size = sh_cur_size;
                sh_best_q = sh_cur_q;
                for (int k = 0; k < sz; ++k) sh_best_verts[k] = src->verts[k];
            }
            for (int d = 0; d < drop_init && sh_cur_size > 2; ++d) {
                int target = (int)(xorshift64(sh_rng) % sh_cur_size);
                int seen = 0;
                for (int s = 0; s < W * 64; ++s) {
                    if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                        if (seen == target) {
                            rem_slot_t0(s, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c, sh_h_cnt);
                            sh_cur_size--;
                            break;
                        }
                        seen++;
                    }
                }
            }
            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
        } else {
            // Fresh random valid seed vertex
            for (int tries = 0; tries < 64; ++tries) {
                int enc = (int)(xorshift64(sh_rng) % N_TOTAL);
                int a = c_qrho_mode ? 0 : (enc / NV7);
                int v7 = c_qrho_mode ? enc : (enc % NV7);
                uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                if (c_qrho_mode && !dev_qrho_valid(c)) continue;
                add_slot_t0(0, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c, sh_h_cnt);
                sh_cur_size = 1;
                sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : 1;
                break;
            }
        }
        sh_rot = (int)(xorshift64(sh_rng) % N_TOTAL);
    }
    __syncthreads();

    const int max_stall = 18 + (bid % 24);

    for (int step = 0; step < steps_per_epoch; ++step) {
        if (tid == 0) {
            sh_n0 = 0; sh_n1 = 0; sh_n2 = 0;
            sh_pair_found = 0;
            sh_pair_dq = 0;
            sh_rot = (int)(xorshift64(sh_rng) % N_TOTAL);
        }
        for (int s = tid; s < W * 64; s += THREADS) sh_t1_cnt[s] = 0;
        __syncthreads();

        int rot = sh_rot;
        for (int idx = tid; idx < N_TOTAL; idx += THREADS) {
            int enc = idx + rot;
            if (enc >= N_TOTAL) enc -= N_TOTAL;
            int a = c_qrho_mode ? 0 : (enc / NV7);
            int v7 = c_qrho_mode ? enc : (enc % NV7);
            uint8_t c[MAX_D];
            decode_v7_dev(v7, D, c);
            if (c_qrho_mode && !dev_qrho_valid(c)) continue;

            int cnt = 0;
            int b0 = -1, b1 = -1;
            if (c_qrho_mode) {
                uint64_t m0 = sh_active[0];
                uint64_t m1 = sh_active[0];
                uint64_t m2 = sh_active[0];
                #pragma unroll
                for (int i = 0; i < 5; ++i) {
                    uint8_t ci = c[i];
                    uint8_t p1 = c_plus1[ci], m1c = c_minus1[ci];
                    m0 &= ~(sh_B[i][p1][0] | sh_B[i][m1c][0]);
                    int ip = (i + 1) % 5;
                    m1 &= ~(sh_B[ip][p1][0] | sh_B[ip][m1c][0]);
                    int im = (i + 4) % 5;
                    m2 &= ~(sh_B[im][p1][0] | sh_B[im][m1c][0]);
                }
                uint64_t m = m0 | m1 | m2;
                cnt = __popcll(m);
                if (cnt == 1) {
                    b0 = __ffsll((long long)m) - 1;
                } else if (cnt == 2) {
                    b0 = __ffsll((long long)m) - 1;
                    m &= m - 1ULL;
                    b1 = __ffsll((long long)m) - 1;
                }
            } else if (W == 1) {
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

        // Exact parallel (2,1) gain-move detector!
        if (n0 == 0 && n1 >= 2) {
            for (int i = tid; i < n1; i += THREADS) {
                if (sh_pair_found) break;
                int bi = sh_t1_b[i];
                int ui = sh_t1_v[i];
                int au = c_qrho_mode ? 0 : (ui / NV7);
                int bh = sh_slot_h[bi];
                for (int j = i + 1; j < n1; ++j) {
                    if ((int)sh_t1_b[j] == bi) {
                        int vj = sh_t1_v[j];
                        int av = c_qrho_mode ? 0 : (vj / NV7);
                        int dq = use_quad ? delta_Q_swap21(sh_h_cnt, bh, au, av) : 1;
                        if (dq > 0 && !dev_conflict(ui, vj, D, NV7)) {
                            if (atomicCAS(&sh_pair_found, 0, 1) == 0) {
                                sh_pair_u = ui;
                                sh_pair_v = vj;
                                sh_pair_b = bi;
                                sh_pair_dq = dq;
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
                // Insert highest-gain 0-tight vertex
                int r0 = (int)(xorshift64(sh_rng) % n0);
                int best_i = r0;
                int best_g = use_quad ? delta_Q_add(sh_h_cnt, sh_t0_v[r0] / NV7) : 1;
                if (use_quad) {
                    int lim = min(n0, 64);
                    for (int k = 1; k < lim; ++k) {
                        int i = (r0 + k) % n0;
                        int g = delta_Q_add(sh_h_cnt, sh_t0_v[i] / NV7);
                        if (g > best_g) { best_g = g; best_i = i; }
                    }
                }
                int enc = sh_t0_v[best_i];
                int slot = find_free_slot_t0(sh_active, W);
                if (slot >= 0) {
                    int a = c_qrho_mode ? 0 : (enc / NV7);
                    int v7 = c_qrho_mode ? enc : (enc % NV7);
                    uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                    add_slot_t0(slot, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c, sh_h_cnt);
                    sh_cur_size++;
                    sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
                    sh_no_imp = 0;
                }
            } else if (sh_pair_found) {
                int b = sh_pair_b;
                rem_slot_t0(b, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c, sh_h_cnt);
                sh_cur_size--;
                int u = sh_pair_u, v = sh_pair_v;
                uint8_t c1[MAX_D], c2[MAX_D];
                int au = c_qrho_mode ? 0 : (u / NV7), vu = c_qrho_mode ? u : (u % NV7);
                decode_v7_dev(vu, D, c1);
                add_slot_t0(b, au, vu, c1, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c, sh_h_cnt);
                sh_cur_size++;
                int s2 = find_free_slot_t0(sh_active, W);
                if (s2 >= 0) {
                    int av = c_qrho_mode ? 0 : (v / NV7), vv = c_qrho_mode ? v : (v % NV7);
                    decode_v7_dev(vv, D, c2);
                    add_slot_t0(s2, av, vv, c2, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c, sh_h_cnt);
                    sh_cur_size++;
                }
                sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
                sh_no_imp = 0;
            } else {
                // First check for strict Q-improving (1,1) swap in quad or sizeq mode!
                int best_swap = -1;
                int best_dq = 0;
                if ((use_quad || use_sizeq) && n1 > 0) {
                    int r0 = (int)(xorshift64(sh_rng) % n1);
                    int lim = min(n1, 256);
                    for (int k = 0; k < lim; ++k) {
                        int i = (r0 + k) % n1;
                        int enc = sh_t1_v[i];
                        int b = sh_t1_b[i];
                        int dq = delta_Q_swap11(sh_h_cnt, sh_slot_h[b], enc / NV7);
                        if (dq > best_dq) {
                            best_dq = dq;
                            best_swap = i;
                        }
                    }
                }
                if (best_swap >= 0 && best_dq > 0) {
                    int enc = sh_t1_v[best_swap];
                    int b = sh_t1_b[best_swap];
                    int old_enc = (int)sh_slot_h[b] * NV7 + sh_slot_v[b];
                    sh_tabu[sh_tabu_pos & 63] = old_enc;
                    sh_tabu_pos++;
                    rem_slot_t0(b, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c, sh_h_cnt);
                    int a = enc / NV7, v7 = enc % NV7;
                    uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                    add_slot_t0(b, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c, sh_h_cnt);
                    sh_cur_q = eval_Q_canonical(sh_h_cnt, Hsize);
                    sh_no_imp = 0;
                } else {
                    sh_no_imp++;
                    bool do_kick = (sh_no_imp >= max_stall) || (n1 == 0);
                    if (!do_kick) {
                        // Non-tabu (1,1) plateau swap (accept dq >= 0 in quad mode, or slight -1 noise 1/16 of time)
                        int r0 = (int)(xorshift64(sh_rng) % n1);
                        int chosen = -1;
                        int lim = min(n1, 128);
                        bool allow_down = ((xorshift64(sh_rng) & 7ULL) == 0ULL);
                        for (int k = 0; k < lim; ++k) {
                            int i = (r0 + k) % n1;
                            int enc = sh_t1_v[i];
                            int b = sh_t1_b[i];
                            if (use_quad && !allow_down) {
                                int dq = delta_Q_swap11(sh_h_cnt, sh_slot_h[b], enc / NV7);
                                if (dq < 0) continue;
                            }
                            bool is_tabu = false;
                            for (int t = 0; t < 64; ++t) if (sh_tabu[t] == enc) { is_tabu = true; break; }
                            if (!is_tabu) { chosen = i; break; }
                        }
                        if (chosen < 0) do_kick = true;
                        else {
                            int enc = sh_t1_v[chosen];
                            int b = sh_t1_b[chosen];
                            int old_enc = c_qrho_mode ? sh_slot_v[b] : ((int)sh_slot_h[b] * NV7 + sh_slot_v[b]);
                            sh_tabu[sh_tabu_pos & 63] = old_enc;
                            sh_tabu_pos++;
                            rem_slot_t0(b, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c, sh_h_cnt);
                            int a = c_qrho_mode ? 0 : (enc / NV7);
                            int v7 = c_qrho_mode ? enc : (enc % NV7);
                            uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                            add_slot_t0(b, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c, sh_h_cnt);
                            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
                        }
                    }
                    if (do_kick) {
                        sh_no_imp = 0;
                        // Smart 2-tight kick (catches (3,2)!) or multi-vertex kick
                        if (n2 > 0 && (xorshift64(sh_rng) % 100ULL) < 65ULL) {
                            int r0 = (int)(xorshift64(sh_rng) % n2);
                            int best_i = r0;
                            int best_sc = sh_t1_cnt[sh_t2_b0[r0]] + sh_t1_cnt[sh_t2_b1[r0]];
                            int lim = min(n2, 48);
                            for (int k = 1; k < lim; ++k) {
                                int i = (r0 + k) % n2;
                                int sc = sh_t1_cnt[sh_t2_b0[i]] + sh_t1_cnt[sh_t2_b1[i]];
                                if (use_quad) sc = sc * 4 + delta_Q_add(sh_h_cnt, sh_t2_v[i] / NV7);
                                if (sc > best_sc) { best_sc = sc; best_i = i; }
                            }
                            int enc = sh_t2_v[best_i];
                            int b0 = sh_t2_b0[best_i], b1 = sh_t2_b1[best_i];
                            rem_slot_t0(b0, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c, sh_h_cnt);
                            rem_slot_t0(b1, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c, sh_h_cnt);
                            sh_cur_size -= 2;
                            int a = c_qrho_mode ? 0 : (enc / NV7);
                            int v7 = c_qrho_mode ? enc : (enc % NV7);
                            uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                            add_slot_t0(b0, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c, sh_h_cnt);
                            sh_cur_size++;
                            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
                        } else {
                            int kdrop = 2 + (int)(xorshift64(sh_rng) % sh_kick_str);
                            for (int d = 0; d < kdrop && sh_cur_size > 2; ++d) {
                                int target = (int)(xorshift64(sh_rng) % sh_cur_size);
                                int seen = 0;
                                for (int s = 0; s < W * 64; ++s) {
                                    if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                                        if (seen == target) {
                                            rem_slot_t0(s, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c, sh_h_cnt);
                                            sh_cur_size--;
                                            break;
                                        }
                                        seen++;
                                    }
                                }
                            }
                            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
                        }
                    }
                }
            }

            // Record best!
            int prim = use_quad ? sh_cur_q : sh_cur_size;
            if (prim > sh_best_primary || (prim == sh_best_primary && sh_cur_q > sh_best_q)) {
                sh_best_primary = prim;
                sh_best_size = sh_cur_size;
                sh_best_q = sh_cur_q;
                int k = 0;
                for (int s = 0; s < W * 64; ++s) {
                    if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                        sh_best_verts[k++] = c_qrho_mode ? sh_slot_v[s] : ((int)sh_slot_h[s] * NV7 + sh_slot_v[s]);
                    }
                }
            }
        }
        __syncthreads();
    }

    if (tid == 0) {
        d_states[bid].best_primary = sh_best_primary;
        d_states[bid].best_size = sh_best_size;
        d_states[bid].best_q = sh_best_q;
        for (int a = 0; a < MAX_H; ++a) d_states[bid].h_counts[a] = 0;
        for (int k = 0; k < sh_best_size; ++k) {
            int enc = sh_best_verts[k];
            d_states[bid].verts[k] = enc;
            int a = c_qrho_mode ? 0 : (enc / NV7);
            d_states[bid].h_counts[a]++;
        }
    }
}

// =========================================================================
// Host helpers: exact graph definitions, lift evaluator, JSON I/O, auditing
// =========================================================================
struct GraphSpec {
    std::string name;
    int Hsize = 5;
    int D = 4;
    int NV7 = 2401;
    bool is_self_compl = true;
    bool qrho_mode = false;
    uint32_t Hclose[MAX_H] = {};
    uint8_t tau[MAX_H] = {};
    uint8_t tau_inv[MAX_H] = {};
    std::vector<int> qnr_list;
};

static bool is_qr(int x, int p) {
    x = ((x % p) + p) % p;
    if (x == 0) return false;
    for (int t = 1; t < p; ++t) if ((t * t) % p == x) return true;
    return false;
}

static GraphSpec build_spec(const std::string &Hname, int D) {
    GraphSpec g;
    g.name = Hname;
    g.D = D;
    g.NV7 = 1;
    for (int i = 0; i < D; ++i) g.NV7 *= 7;

    if (Hname == "QRHO5") {
        g.Hsize = 1;
        g.D = 5;
        g.NV7 = 16807;
        g.is_self_compl = false;
        g.qrho_mode = true;
        g.Hclose[0] = 1U;
        g.tau[0] = 0; g.tau_inv[0] = 0;
        return g;
    }
    if (Hname == "K1") {
        g.Hsize = 1;
        g.is_self_compl = false;
        g.Hclose[0] = 1U;
        g.tau[0] = 0; g.tau_inv[0] = 0;
        return g;
    }
    int p = 0;
    if (Hname == "C5" || Hname == "P5") p = 5;
    else if (Hname == "P13") p = 13;
    else if (Hname == "P17") p = 17;
    else if (Hname == "P29") p = 29;
    else {
        fprintf(stderr, "Unknown H: %s (supported: K1, C5, P13, P17, P29, QRHO5)\n", Hname.c_str());
        exit(1);
    }
    g.Hsize = p;
    g.is_self_compl = true;
    for (int a = 0; a < p; ++a) {
        uint32_t m = 0;
        for (int b = 0; b < p; ++b) {
            if (a == b || is_qr(b - a, p)) m |= (1U << b);
        }
        g.Hclose[a] = m;
    }
    for (int r = 1; r < p; ++r) {
        if (!is_qr(r, p)) g.qnr_list.push_back(r);
    }
    int r0 = g.qnr_list[0];
    int r0_inv = 1;
    while ((r0 * r0_inv) % p != 1) r0_inv++;
    for (int x = 0; x < p; ++x) {
        g.tau[x] = (uint8_t)((r0 * x) % p);
        g.tau_inv[x] = (uint8_t)((r0_inv * x) % p);
    }
    return g;
}

static void decode_v7_host(int v7, int D, int c[MAX_D]) {
    for (int i = D - 1; i >= 0; --i) { c[i] = v7 % 7; v7 /= 7; }
}

static bool host_conflict(const GraphSpec &g, int enc1, int enc2) {
    if (g.qrho_mode) {
        int c1[MAX_D], c2[MAX_D];
        decode_v7_host(enc1, 5, c1);
        decode_v7_host(enc2, 5, c2);
        for (int sh : {0, 1, 4}) {
            bool close = true;
            for (int i = 0; i < 5; ++i) {
                int d = (c1[i] - c2[(i + sh) % 5] + 7) % 7;
                if (d == 1 || d == 6) { close = false; break; }
            }
            if (close) return true;
        }
        return false;
    }
    int a1 = enc1 / g.NV7, v1 = enc1 % g.NV7;
    int a2 = enc2 / g.NV7, v2 = enc2 % g.NV7;
    if (!((g.Hclose[a1] >> a2) & 1U)) return false;
    int c1[MAX_D], c2[MAX_D];
    decode_v7_host(v1, g.D, c1);
    decode_v7_host(v2, g.D, c2);
    for (int i = 0; i < g.D; ++i) {
        int d = (c1[i] - c2[i] + 7) % 7;
        if (d == 1 || d == 6) return false;
    }
    return true;
}

static bool host_verify_state(const GraphSpec &g, const std::vector<int> &verts) {
    int n = (int)verts.size();
    for (int i = 0; i < n; ++i) {
        if (g.qrho_mode) {
            int c[MAX_D]; decode_v7_host(verts[i], 5, c);
            bool ok = false;
            for (int t = 0; t < 5; ++t) {
                int d = (c[t] - c[(t + 1) % 5] + 7) % 7;
                if (d == 1 || d == 6) { ok = true; break; }
            }
            if (!ok) return false;
        }
        for (int j = i + 1; j < n; ++j) {
            if (verts[i] == verts[j]) return false;
            if (host_conflict(g, verts[i], verts[j])) return false;
        }
    }
    return true;
}

struct LiftInfo {
    int q_max = 0;
    int best_r = 0;
    int best_c = 0;
};

static LiftInfo eval_best_lift(const GraphSpec &g, const int h_cnt[MAX_H]) {
    LiftInfo info;
    if (!g.is_self_compl) return info;
    int p = g.Hsize;
    for (int r : g.qnr_list) {
        for (int c = 0; c < p; ++c) {
            int q = 0;
            for (int x = 0; x < p; ++x) q += h_cnt[x] * h_cnt[(r * x + c) % p];
            if (q > info.q_max) {
                info.q_max = q;
                info.best_r = r;
                info.best_c = c;
            }
        }
    }
    return info;
}

// Parse simple JSON witness containing "vertices": [[a, [c0,...,c_{d-1}]], ...]
// or multi-seed bank "seeds": [ [[a, [c0,...]], ...], ... ]
static std::vector<std::vector<int>> load_seeds_json(const std::string &path, const GraphSpec &g) {
    std::ifstream in(path);
    if (!in) {
        fprintf(stderr, "Cannot open seed file %s\n", path.c_str());
        exit(1);
    }
    std::stringstream ss; ss << in.rdbuf();
    std::string s = ss.str();

    std::vector<std::vector<int>> bank;
    auto parse_vertex_list = [&](size_t start_pos, size_t end_pos) -> std::vector<int> {
        std::vector<int> out;
        std::vector<int> nums;
        int cur = 0; bool in_num = false;
        for (size_t i = start_pos; i < end_pos; ++i) {
            char ch = s[i];
            if (ch >= '0' && ch <= '9') {
                cur = cur * 10 + (ch - '0');
                in_num = true;
            } else {
                if (in_num) { nums.push_back(cur); cur = 0; in_num = false; }
            }
        }
        if (in_num) nums.push_back(cur);
        int stride = g.qrho_mode ? g.D : (1 + g.D);
        for (size_t k = 0; k + stride <= nums.size(); k += stride) {
            int a = g.qrho_mode ? 0 : nums[k];
            int v7 = 0;
            int off = g.qrho_mode ? 0 : 1;
            for (int i = 0; i < g.D; ++i) v7 = v7 * 7 + nums[k + off + i];
            int enc = g.qrho_mode ? v7 : (a * g.NV7 + v7);
            out.push_back(enc);
        }
        return out;
    };

    size_t pos_seeds = s.find("\"seeds\"");
    if (pos_seeds != std::string::npos) {
        size_t pos = s.find('[', pos_seeds);
        int depth = 0;
        size_t item_start = 0;
        for (size_t i = pos; i < s.size(); ++i) {
            if (s[i] == '[') {
                depth++;
                if (depth == 2) item_start = i;
            } else if (s[i] == ']') {
                if (depth == 2) {
                    auto v = parse_vertex_list(item_start, i + 1);
                    if (!v.empty() && host_verify_state(g, v)) bank.push_back(v);
                }
                depth--;
                if (depth == 0) break;
            }
        }
    } else {
        size_t pos_v = s.find("\"vertices\"");
        if (pos_v != std::string::npos) {
            size_t pos = s.find('[', pos_v);
            int depth = 0;
            size_t end_pos = pos;
            for (size_t i = pos; i < s.size(); ++i) {
                if (s[i] == '[') depth++;
                else if (s[i] == ']') {
                    depth--;
                    if (depth == 0) { end_pos = i + 1; break; }
                }
            }
            auto v = parse_vertex_list(pos, end_pos);
            if (!v.empty() && host_verify_state(g, v)) bank.push_back(v);
        }
    }
    printf("Loaded %zu valid seeds from %s\n", bank.size(), path.c_str());
    return bank;
}

static void save_witness_json(const std::string &out_path, const GraphSpec &g, const std::vector<int> &verts) {
    if (!host_verify_state(g, verts)) {
        fprintf(stderr, "FATAL: Host verification FAILED before writing %s!\n", out_path.c_str());
        exit(2);
    }
    int h_cnt[MAX_H] = {};
    for (int enc : verts) {
        int a = g.qrho_mode ? 0 : (enc / g.NV7);
        h_cnt[a]++;
    }
    LiftInfo li = eval_best_lift(g, h_cnt);

    std::ofstream f(out_path);
    f << "{\n";
    if (g.qrho_mode) {
        int full_sz = 5 * (int)verts.size();
        int lifted_sz = 5 * (int)verts.size() * (int)verts.size();
        double root10 = std::pow((double)lifted_sz, 1.0 / 10.0);
        f << "  \"graph\": \"C5 x (C_7^c)^5 (QRHO5 quotient)\",\n";
        f << "  \"H\": \"C5\",\n";
        f << "  \"c5_adj\": \"std_014\",\n";
        f << "  \"qrho5\": true,\n";
        f << "  \"d\": 5,\n";
        f << "  \"quotient_size\": " << verts.size() << ",\n";
        f << "  \"size\": " << full_sz << ",\n";
        f << "  \"lifted_dim\": 10,\n";
        f << "  \"lifted_size\": " << lifted_sz << ",\n";
        f << "  \"c7c_lb_root\": " << std::fixed << root10 << ",\n";
        f << "  \"quotient_vertices\": [\n";
        for (size_t i = 0; i < verts.size(); ++i) {
            int c[MAX_D]; decode_v7_host(verts[i], 5, c);
            f << "    [" << c[0] << "," << c[1] << "," << c[2] << "," << c[3] << "," << c[4] << "]" << (i + 1 < verts.size() ? "," : "") << "\n";
        }
        f << "  ],\n";
        f << "  \"vertices\": [\n";
        std::vector<std::pair<int, std::vector<int>>> full_v;
        for (int k = 0; k < 5; ++k) {
            for (int v7 : verts) {
                int c[MAX_D]; decode_v7_host(v7, 5, c);
                std::vector<int> rot(5);
                for (int t = 0; t < 5; ++t) rot[t] = c[(t + k) % 5];
                full_v.push_back({k, rot});
            }
        }
        // Verify expanded C5 x (C7c)^5 too!
        GraphSpec g5 = build_spec("C5", 5);
        std::vector<int> enc5;
        for (auto &pr : full_v) {
            int v7 = 0; for (int x : pr.second) v7 = v7 * 7 + x;
            enc5.push_back(pr.first * g5.NV7 + v7);
        }
        if (!host_verify_state(g5, enc5)) {
            fprintf(stderr, "FATAL: Expanded QRHO5 failed full C5 x (C7c)^5 audit!\n");
            exit(2);
        }
        for (size_t i = 0; i < full_v.size(); ++i) {
            auto &pr = full_v[i];
            f << "    [" << pr.first << ", [" << pr.second[0] << "," << pr.second[1] << "," << pr.second[2] << "," << pr.second[3] << "," << pr.second[4] << "]]" << (i + 1 < full_v.size() ? "," : "") << "\n";
        }
        f << "  ]\n";
    } else {
        int lift_dim = 2 * g.D;
        double root = (li.q_max > 0) ? std::pow((double)li.q_max, 1.0 / (double)lift_dim) : 0.0;
        f << "  \"graph\": \"" << g.name << " x (C_7^c)^" << g.D << "\",\n";
        f << "  \"H\": \"" << g.name << "\",\n";
        f << "  \"H_size\": " << g.Hsize << ",\n";
        if (g.name == "C5") f << "  \"c5_adj\": \"std_014\",\n";
        f << "  \"d\": " << g.D << ",\n";
        f << "  \"size\": " << verts.size() << ",\n";
        f << "  \"h_counts\": [";
        for (int a = 0; a < g.Hsize; ++a) f << h_cnt[a] << (a + 1 < g.Hsize ? "," : "");
        f << "],\n";
        if (g.is_self_compl) {
            f << "  \"lifted_dim\": " << lift_dim << ",\n";
            f << "  \"lifted_size\": " << li.q_max << ",\n";
            f << "  \"best_r\": " << li.best_r << ",\n";
            f << "  \"best_c\": " << li.best_c << ",\n";
            char buf[64]; snprintf(buf, sizeof(buf), "%.12f", root);
            f << "  \"c7c_lb_root\": " << buf << ",\n";
        }
        f << "  \"vertices\": [\n";
        for (size_t i = 0; i < verts.size(); ++i) {
            int a = verts[i] / g.NV7, v7 = verts[i] % g.NV7;
            int c[MAX_D]; decode_v7_host(v7, g.D, c);
            f << "    [" << a << ", [";
            for (int t = 0; t < g.D; ++t) f << c[t] << (t + 1 < g.D ? "," : "");
            f << "]]" << (i + 1 < verts.size() ? "," : "") << "\n";
        }
        f << "  ]\n";
    }
    f << "}\n";
    f.close();
}

int main(int argc, char **argv) {
    std::string Hname = "C5";
    int D = 4;
    std::string obj_str = "hybrid";
    int blocks = 1024;
    int epochs = 12;
    int steps = 4000;
    uint64_t seed = 21001ULL;
    std::string seed_file = "";
    std::string out_file = "";
    int W_override = 0;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--H" && i + 1 < argc) Hname = argv[++i];
        else if (a == "--d" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--obj" && i + 1 < argc) obj_str = argv[++i];
        else if (a == "--blocks" && i + 1 < argc) blocks = atoi(argv[++i]);
        else if (a == "--epochs" && i + 1 < argc) epochs = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seed-file" && i + 1 < argc) seed_file = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_file = argv[++i];
        else if (a == "--W" && i + 1 < argc) W_override = atoi(argv[++i]);
    }

    GraphSpec g = build_spec(Hname, D);
    int obj_mode = (obj_str == "size") ? 0 : ((obj_str == "quad") ? 1 : ((obj_str == "sizeq") ? 3 : 2));
    if (!g.is_self_compl) obj_mode = 0;

    // Choose minimal W (64-bit words) cleanly covering upper bound
    int W = W_override;
    if (W <= 0) {
        if (g.qrho_mode) W = 1;
        else if (g.Hsize == 5 && g.D <= 4) W = 1;
        else if (g.Hsize <= 29 && g.D <= 3) W = 1;
        else if (g.Hsize <= 17 && g.D == 4) W = 2;
        else W = 3;
    }
    if (W > MAX_W) W = MAX_W;

    // Upload constants
    uint8_t h_dec3[343][3];
    for (int x = 0; x < 343; ++x) {
        h_dec3[x][0] = (uint8_t)(x / 49);
        h_dec3[x][1] = (uint8_t)((x / 7) % 7);
        h_dec3[x][2] = (uint8_t)(x % 7);
    }
    CUDA_CHECK(cudaMemcpyToSymbol(c_dec3, h_dec3, sizeof(h_dec3)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hclose_mask, g.Hclose, sizeof(g.Hclose)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_tau, g.tau, sizeof(g.tau)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_tau_inv, g.tau_inv, sizeof(g.tau_inv)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hsize, &g.Hsize, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_D, &g.D, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV7, &g.NV7, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_W, &W, sizeof(int)));
    int is_sc = g.is_self_compl ? 1 : 0;
    int qrm = g.qrho_mode ? 1 : 0;
    CUDA_CHECK(cudaMemcpyToSymbol(c_is_self_compl, &is_sc, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_obj_mode, &obj_mode, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_qrho_mode, &qrm, sizeof(int)));

    std::vector<ReplicaState> h_states(blocks);
    std::memset(h_states.data(), 0, sizeof(ReplicaState) * blocks);

    std::vector<ReplicaState> elites;
    if (!seed_file.empty()) {
        auto bank = load_seeds_json(seed_file, g);
        for (auto &v : bank) {
            if ((int)v.size() >= W * 64) continue;
            ReplicaState st; std::memset(&st, 0, sizeof(st));
            st.best_size = (int)v.size();
            for (int k = 0; k < st.best_size; ++k) {
                st.verts[k] = v[k];
                int a = g.qrho_mode ? 0 : (v[k] / g.NV7);
                st.h_counts[a]++;
            }
            LiftInfo li = eval_best_lift(g, st.h_counts);
            st.best_q = g.is_self_compl ? li.q_max : st.best_size;
            st.best_primary = (obj_mode == 1 || obj_mode == 2) ? st.best_q : st.best_size;
            elites.push_back(st);
        }
    }

    ReplicaState *d_states = nullptr, *d_elites = nullptr;
    CUDA_CHECK(cudaMalloc(&d_states, sizeof(ReplicaState) * blocks));
    CUDA_CHECK(cudaMalloc(&d_elites, sizeof(ReplicaState) * 256));
    CUDA_CHECK(cudaMemcpy(d_states, h_states.data(), sizeof(ReplicaState) * blocks, cudaMemcpyHostToDevice));

    printf("[paley_c7c_gpu_forge] H=%s (|H|=%d) d=%d N=%d W=%d obj=%s blocks=%d epochs=%d steps=%d seeds=%zu\n",
           g.name.c_str(), g.Hsize, g.D, g.qrho_mode ? g.NV7 : g.Hsize * g.NV7,
           W, obj_str.c_str(), blocks, epochs, steps, elites.size());
    fflush(stdout);

    int global_best_size = 0;
    int global_best_q = 0;
    std::vector<int> global_best_verts;
    int global_best_hcnt[MAX_H] = {};

    for (int ep = 0; ep < epochs; ++ep) {
        int n_el = std::min((int)elites.size(), 256);
        if (n_el > 0) {
            CUDA_CHECK(cudaMemcpy(d_elites, elites.data(), sizeof(ReplicaState) * n_el, cudaMemcpyHostToDevice));
        }
        paley_c7c_kernel<<<blocks, THREADS>>>(d_states, d_elites, n_el, steps, seed, ep);
        CUDA_CHECK(cudaDeviceSynchronize());
        CUDA_CHECK(cudaMemcpy(h_states.data(), d_states, sizeof(ReplicaState) * blocks, cudaMemcpyDeviceToHost));

        // Evaluate true Q_max across all (r, c) on host and rank candidates
        struct Cand { int idx; int size; int qmax; int best_r; int best_c; };
        std::vector<Cand> cands;
        cands.reserve(blocks);
        int ep_max_size = 0, ep_max_q = 0, hits_max_size = 0, hits_max_q = 0;

        for (int b = 0; b < blocks; ++b) {
            int sz = h_states[b].best_size;
            if (sz <= 0) continue;
            LiftInfo li = eval_best_lift(g, h_states[b].h_counts);
            int qm = g.is_self_compl ? li.q_max : sz;
            cands.push_back({b, sz, qm, li.best_r, li.best_c});
            if (sz > ep_max_size) ep_max_size = sz;
            if (qm > ep_max_q) ep_max_q = qm;
        }
        for (auto &cd : cands) {
            if (cd.size == ep_max_size) hits_max_size++;
            if (cd.qmax == ep_max_q) hits_max_q++;
        }

        std::sort(cands.begin(), cands.end(), [&](const Cand &x, const Cand &y) {
            if (obj_mode == 1 || obj_mode == 2) {
                if (x.qmax != y.qmax) return x.qmax > y.qmax;
                return x.size > y.size;
            } else {
                if (x.size != y.size) return x.size > y.size;
                return x.qmax > y.qmax;
            }
        });

        bool improved = false;
        if (!cands.empty()) {
            // Check both top by Q_max and top by size
            auto try_update = [&](const Cand &cd) {
                bool better = false;
                if (obj_mode == 1 || obj_mode == 2) {
                    better = (cd.qmax > global_best_q) || (cd.qmax == global_best_q && cd.size > global_best_size);
                } else {
                    better = (cd.size > global_best_size) || (cd.size == global_best_size && cd.qmax > global_best_q);
                }
                if (better) {
                    std::vector<int> v(h_states[cd.idx].verts, h_states[cd.idx].verts + cd.size);
                    if (!host_verify_state(g, v)) {
                        fprintf(stderr, "WARNING: Candidate b=%d failed host audit!\n", cd.idx);
                        return;
                    }
                    global_best_size = cd.size;
                    global_best_q = cd.qmax;
                    global_best_verts = v;
                    for (int a = 0; a < MAX_H; ++a) global_best_hcnt[a] = h_states[cd.idx].h_counts[a];
                    improved = true;
                }
            };
            try_update(cands[0]);
            // Also check best by size if different
            auto best_sz_it = std::max_element(cands.begin(), cands.end(),
                [](const Cand &x, const Cand &y) {
                    return (x.size < y.size) || (x.size == y.size && x.qmax < y.qmax);
                });
            if (best_sz_it != cands.end()) try_update(*best_sz_it);
        }

        // Rebuild diverse elite pool (top 64 by Q + top 64 by size, recentering c->0 for canonical r0!)
        elites.clear();
        auto push_elite = [&](const Cand &cd) {
            ReplicaState st = h_states[cd.idx];
            if (g.is_self_compl && cd.best_c != 0) {
                // Shift H-labels by +s where (r - 1)*s === -c (mod p)?
                // Check: u'_y = u_{y - s}. Then sum_y u'_y u'_{r y} = sum_x u_x u_{r(x+s) - s} = sum_x u_x u_{r x + (r-1)s}.
                // So choosing (r - 1)*s === best_c (mod p) shifts Q_{r, best_c} to Q_{r, 0}!
                int p = g.Hsize;
                int s = 0;
                int rm1 = (cd.best_r - 1 + p) % p;
                for (int t = 0; t < p; ++t) if ((rm1 * t) % p == cd.best_c) { s = t; break; }
                if (s != 0) {
                    for (int a = 0; a < p; ++a) st.h_counts[a] = 0;
                    for (int k = 0; k < st.best_size; ++k) {
                        int a = st.verts[k] / g.NV7;
                        int v7 = st.verts[k] % g.NV7;
                        int na = (a + s) % p;
                        st.verts[k] = na * g.NV7 + v7;
                        st.h_counts[na]++;
                    }
                }
            }
            elites.push_back(st);
        };
        for (size_t i = 0; i < cands.size() && i < 64; ++i) push_elite(cands[i]);
        // Also mix in diverse top-size candidates
        std::vector<Cand> by_sz = cands;
        std::sort(by_sz.begin(), by_sz.end(), [](const Cand &x, const Cand &y) {
            return (x.size != y.size) ? (x.size > y.size) : (x.qmax > y.qmax);
        });
        for (size_t i = 0; i < by_sz.size() && i < 32; ++i) push_elite(by_sz[i]);

        if (g.qrho_mode) {
            int full_sz = 5 * global_best_size;
            int lifted_sz = 5 * global_best_size * global_best_size;
            double rt = std::pow((double)lifted_sz, 0.1);
            printf("  ep %2d/%d | ep_max_qsz=%d (hits=%d) | GLOBAL qsz=%d -> full=%d -> lift=%d (root10=%.6f)%s\n",
                   ep + 1, epochs, ep_max_size, hits_max_size, global_best_size, full_sz, lifted_sz, rt,
                   improved ? " *NEW BEST*" : "");
        } else if (g.is_self_compl) {
            double rt = std::pow((double)global_best_q, 1.0 / (2.0 * g.D));
            printf("  ep %2d/%d | ep_sz=%d(%d) ep_Q=%d(%d) | GLOBAL sz=%d Q=%d (root%d=%.6f) cnt=[",
                   ep + 1, epochs, ep_max_size, hits_max_size, ep_max_q, hits_max_q,
                   global_best_size, global_best_q, 2 * g.D, rt);
            for (int a = 0; a < g.Hsize; ++a) printf("%d%s", global_best_hcnt[a], a + 1 < g.Hsize ? "," : "");
            printf("]%s\n", improved ? " *NEW BEST*" : "");
        } else {
            printf("  ep %2d/%d | ep_sz=%d (hits=%d) | GLOBAL sz=%d%s\n",
                   ep + 1, epochs, ep_max_size, hits_max_size, global_best_size,
                   improved ? " *NEW BEST*" : "");
        }
        fflush(stdout);

        if (improved && !out_file.empty()) {
            save_witness_json(out_file, g, global_best_verts);
        }
    }

    if (!out_file.empty() && !global_best_verts.empty()) {
        save_witness_json(out_file, g, global_best_verts);
        printf("Saved verified witness (%zu verts, Q=%d) -> %s\n",
               global_best_verts.size(), global_best_q, out_file.c_str());
    }

    CUDA_CHECK(cudaFree(d_states));
    CUDA_CHECK(cudaFree(d_elites));
    return 0;
}
