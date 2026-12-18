// Stage 21 Cycle 1 — Wedge A Strike 1B: Unified RTX 4090 Paley/VT x C_7^d Primal + Q_rho Forge
// Features:
//   1. Arbitrary vertex-transitive/Paley catalyst H up to 32 vertices (K1, C5, P13, P17, P29, C7c, QRHO5).
//   2. MAX_S = 1024 (supports C_5 x C_7^5 up to 899+, Paley(29) x C_7^3, C_7^c x C_7^4, etc.!).
//   3. Dual exact objectives:
//        --obj size   : maximize |U| (tie-break by Q_max)
//        --obj quad   : DIRECTLY maximize exact quadratic lift Q_{r,0}(u) = sum_x u_x * u_{r*x mod p}
//                       (starts baseR5 in C_5 x C_7^5 at Q_0 = 134,753 on step 0, and targets
//                        unbalanced C_5 x C_7^3 Q_0 > 1,109!)
//        --obj hybrid : half blocks optimize Q_{r,0}, half optimize |U|
//   4. Exact deduplicated QRHO5 diagonal quotient (C_5 x C_7^5)/<(1,rho)> on 16,807v!
//   5. Exact parallel (2,1) Q-gain detector + (1,1) Q-gain swaps + smart 2-tight kicks + Island Model.
// Compile:
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 \
//     paley_c7_gpu_forge.cu -o paley_c7_gpu_forge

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

constexpr int MAX_D = 5;
constexpr int MAX_S = 1024;
constexpr int MAX_H = 32;
constexpr int THREADS = 256;
constexpr int MAX_T0 = 512;
constexpr int MAX_T1 = 2048;
constexpr int MAX_T2 = 1024;

__constant__ int c_D;
__constant__ int c_Hsize;
__constant__ int c_NV7;
__constant__ int c_NV;
__constant__ int c_n3;
__constant__ int c_Hdeg; // closed neighborhood size in H (uniform for VT H)
__constant__ uint32_t c_Hclose_mask[MAX_H];
__constant__ uint8_t c_Hnb[MAX_H][MAX_H];
__constant__ uint8_t c_tau[MAX_H];
__constant__ uint8_t c_tau_inv[MAX_H];
__constant__ int c_Hweight[MAX_H];
__constant__ int c_is_self_compl;
__constant__ int c_obj_mode; // 0=size, 1=quad, 2=hybrid, 3=sizeq, 4=weighted
__constant__ int c_qrho_mode;
__constant__ int8_t c_offs[243][5];

struct ReplicaState {
    int best_primary;
    int best_size;
    int best_q;
    int h_counts[MAX_H];
    int verts[MAX_S];
};

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__device__ __forceinline__ void decode_c7_dev(int v7, int D, int c[MAX_D]) {
    int rem = v7;
    for (int i = D - 1; i >= 0; --i) { c[i] = rem % 7; rem /= 7; }
}

__device__ __forceinline__ bool close_c7_coords(const int a[MAX_D], const int b[MAX_D], int D) {
    #pragma unroll
    for (int i = 0; i < MAX_D; ++i) {
        if (i >= D) break;
        int d = a[i] - b[i];
        if (d < 0) d += 7;
        if (d >= 2 && d <= 5) return false;
    }
    return true;
}

__device__ __forceinline__ bool dev_conflict_c7(int e1, int e2, int D, int NV7) {
    if (c_qrho_mode) {
        int c1[MAX_D], c2[MAX_D];
        decode_c7_dev(e1, 5, c1);
        decode_c7_dev(e2, 5, c2);
        bool k0 = true, k1 = true, k2 = true;
        #pragma unroll
        for (int i = 0; i < 5; ++i) {
            int d0 = c1[i] - c2[i]; if (d0 < 0) d0 += 7;
            if (d0 >= 2 && d0 <= 5) k0 = false;
            int d1 = c1[i] - c2[(i + 1) % 5]; if (d1 < 0) d1 += 7;
            if (d1 >= 2 && d1 <= 5) k1 = false;
            int d2 = c1[i] - c2[(i + 4) % 5]; if (d2 < 0) d2 += 7;
            if (d2 >= 2 && d2 <= 5) k2 = false;
        }
        return k0 || k1 || k2;
    }
    int a1 = e1 / NV7, a2 = e2 / NV7;
    if (!((c_Hclose_mask[a1] >> a2) & 1U)) return false;
    int c1[MAX_D], c2[MAX_D];
    decode_c7_dev(e1 % NV7, D, c1);
    decode_c7_dev(e2 % NV7, D, c2);
    return close_c7_coords(c1, c2, D);
}

__device__ __forceinline__ int eval_W_score(const int h_cnt[MAX_H], int Hsize) {
    int s = 0;
    for (int x = 0; x < Hsize; ++x) s += h_cnt[x] * c_Hweight[x];
    return s;
}

__device__ __forceinline__ int eval_Q_canonical(const int h_cnt[MAX_H], int Hsize) {
    int q = 0;
    for (int x = 0; x < Hsize; ++x) q += h_cnt[x] * h_cnt[c_tau[x]];
    return q;
}

__device__ __forceinline__ int delta_Q_add(const int h_cnt[MAX_H], int a) {
    int ta = c_tau[a], tia = c_tau_inv[a];
    return h_cnt[ta] + h_cnt[tia] + (ta == a ? 1 : 0);
}

__device__ __forceinline__ int delta_Q_rem(const int h_cnt[MAX_H], int b) {
    int tb = c_tau[b], tib = c_tau_inv[b];
    return -(h_cnt[tb] + h_cnt[tib] - (tb == b ? 1 : 0));
}

__device__ __forceinline__ int delta_Q_swap11(const int h_cnt[MAX_H], int b, int a) {
    if (a == b) return 0;
    int d1 = delta_Q_rem(h_cnt, b);
    int ta = c_tau[a], tia = c_tau_inv[a];
    int ha_t = h_cnt[ta] - (ta == b ? 1 : 0);
    int ha_ti = h_cnt[tia] - (tia == b ? 1 : 0);
    return d1 + ha_t + ha_ti + (ta == a ? 1 : 0);
}

__device__ __forceinline__ int delta_Q_swap21(const int h_cnt[MAX_H], int b, int a1, int a2) {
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

__device__ __forceinline__ void update_W_parallel(
    uint64_t *W, int enc, int delta_cnt, int64_t delta_sum, int tid,
    int D, int NV7, int n3, int Hdeg)
{
    if (c_qrho_mode) {
        int c0[5], c1[5], c4[5];
        decode_c7_dev(enc, 5, c0);
        for (int i = 0; i < 5; ++i) {
            c1[i] = c0[(i + 1) % 5];
            c4[i] = c0[(i + 4) % 5];
        }
        int total_nb = 3 * n3; // 3 * 243 = 729
        for (int k = tid; k < total_nb; k += THREADS) {
            int sh = k / n3;
            int oi = k % n3;
            const int *base = (sh == 0) ? c0 : ((sh == 1) ? c1 : c4);
            int u[5];
            int nv = 0;
            for (int i = 0; i < 5; ++i) {
                int x = base[i] + c_offs[oi][i];
                if (x < 0) x += 7; else if (x >= 7) x -= 7;
                u[i] = x;
                nv = nv * 7 + x;
            }
            // Exact deduplication across {c0, c1, c4}!
            if (sh >= 1 && close_c7_coords(u, c0, 5)) continue;
            if (sh == 2 && close_c7_coords(u, c1, 5)) continue;
            uint64_t old = W[nv];
            int64_t cnt = (int64_t)(old >> 40) + delta_cnt;
            int64_t sum = (int64_t)(old & 0xFFFFFFFFFFULL) + delta_sum;
            W[nv] = ((uint64_t)cnt << 40) | (uint64_t)sum;
        }
        return;
    }

    int a0 = enc / NV7;
    int v0 = enc % NV7;
    int c0[MAX_D];
    decode_c7_dev(v0, D, c0);
    int total_nb = Hdeg * n3;
    for (int k = tid; k < total_nb; k += THREADS) {
        int ai_off = k / n3;
        int oi = k % n3;
        int a = c_Hnb[a0][ai_off];
        int nv = 0;
        for (int i = 0; i < D; ++i) {
            int x = c0[i] + c_offs[oi][i];
            if (x < 0) x += 7; else if (x >= 7) x -= 7;
            nv = nv * 7 + x;
        }
        int nb = a * NV7 + nv;
        uint64_t old = W[nb];
        int64_t cnt = (int64_t)(old >> 40) + delta_cnt;
        int64_t sum = (int64_t)(old & 0xFFFFFFFFFFULL) + delta_sum;
        W[nb] = ((uint64_t)cnt << 40) | (uint64_t)sum;
    }
}

__global__ void paley_c7_kernel(
    uint64_t *d_W_all,
    uint8_t *d_in_all,
    const uint8_t *d_forbid,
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
    const int NV = c_NV;
    const int n3 = c_n3;
    const int Hdeg = c_Hdeg;
    const bool use_quad = (c_is_self_compl != 0) && ((c_obj_mode == 1) || (c_obj_mode == 2 && (bid & 1) == 0));
    const bool use_sizeq = (c_is_self_compl != 0) && (c_obj_mode == 3);
    const bool use_wt = (c_obj_mode == 4);

    uint64_t *W = d_W_all + (size_t)bid * NV;
    uint8_t *in_S = d_in_all + (size_t)bid * NV;

    __shared__ int sh_t0[MAX_T0];
    __shared__ int sh_t1_v[MAX_T1];
    __shared__ int sh_t1_b[MAX_T1];
    __shared__ int sh_t2_v[MAX_T2];
    __shared__ int sh_n0, sh_n1, sh_n2;
    __shared__ int sh_pair_found, sh_pair_u, sh_pair_v, sh_pair_b;

    __shared__ int sh_S[MAX_S];
    __shared__ int sh_h_cnt[MAX_H];
    __shared__ int sh_cur_size, sh_cur_q;
    __shared__ int sh_best_primary, sh_best_size, sh_best_q;
    __shared__ int sh_best_verts[MAX_S];
    __shared__ int sh_no_imp;
    __shared__ int sh_kick_str;
    __shared__ int sh_rot;
    __shared__ uint64_t sh_rng;
    __shared__ int sh_tabu[64];
    __shared__ int sh_tabu_pos;

    __shared__ int sh_op_nrem, sh_op_nadd;
    __shared__ int sh_op_rem[16];
    __shared__ int sh_op_add[4];

    for (int i = tid; i < NV; i += THREADS) {
        W[i] = (d_forbid && d_forbid[i]) ? (1000ULL << 40) : 0ULL;
        in_S[i] = 0;
    }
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
        sh_kick_str = 2 + (bid % 11);

        const ReplicaState *src = nullptr;
        if (n_elites > 0 && ((epoch > 0 && (bid % 4) < 2) || (epoch == 0 && (bid % 5) != 4))) {
            src = &d_elites[bid % n_elites];
        } else if (epoch > 0 && sh_best_size > 0 && (bid % 4) != 3) {
            src = &d_states[bid];
        }

        if (src != nullptr && src->best_size > 0) {
            sh_cur_size = src->best_size;
            for (int k = 0; k < sh_cur_size; ++k) {
                int v = src->verts[k];
                sh_S[k] = v;
                sh_h_cnt[c_qrho_mode ? 0 : (v / NV7)]++;
            }
            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
            int prim = use_wt ? eval_W_score(sh_h_cnt, Hsize) : (use_quad ? sh_cur_q : sh_cur_size);
            if (prim > sh_best_primary || (prim == sh_best_primary && sh_cur_q > sh_best_q)) {
                sh_best_primary = prim;
                sh_best_size = sh_cur_size;
                sh_best_q = sh_cur_q;
                for (int k = 0; k < sh_cur_size; ++k) sh_best_verts[k] = sh_S[k];
            }
            int drop = (epoch > 0 || bid >= n_elites) ? (1 + (int)(xorshift64(sh_rng) % (sh_kick_str + 2))) : 0;
            if (epoch == 0 && bid < 64) drop = 0;
            for (int d = 0; d < drop && sh_cur_size > 2; ++d) {
                int idx = (int)(xorshift64(sh_rng) % sh_cur_size);
                int rv = sh_S[idx];
                sh_h_cnt[c_qrho_mode ? 0 : (rv / NV7)]--;
                sh_S[idx] = sh_S[sh_cur_size - 1];
                sh_cur_size--;
            }
            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
        } else {
            int v0 = (int)(xorshift64(sh_rng) % NV);
            while (d_forbid && d_forbid[v0]) v0 = (v0 + 1) % NV;
            sh_S[0] = v0;
            sh_cur_size = 1;
            sh_h_cnt[c_qrho_mode ? 0 : (v0 / NV7)]++;
            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : 1;
        }
    }
    __syncthreads();

    int init_sz = sh_cur_size;
    for (int k = 0; k < init_sz; ++k) {
        int v = sh_S[k];
        if (tid == 0) in_S[v] = 1;
        update_W_parallel(W, v, +1, (int64_t)v, tid, D, NV7, n3, Hdeg);
        __syncthreads();
    }

    const int max_stall = 20 + (bid % 28);

    for (int step = 0; step < steps_per_epoch; ++step) {
        if (tid == 0) {
            sh_n0 = 0; sh_n1 = 0; sh_n2 = 0;
            sh_pair_found = 0;
            sh_rot = (int)(xorshift64(sh_rng) % NV);
        }
        __syncthreads();

        int rot = sh_rot;
        for (int idx = tid; idx < NV; idx += THREADS) {
            int v = idx + rot; if (v >= NV) v -= NV;
            uint64_t wv = W[v];
            int cnt = (int)(wv >> 40);
            if (cnt == 0) {
                int p = atomicAdd(&sh_n0, 1);
                if (p < MAX_T0) sh_t0[p] = v;
            } else if (cnt == 1) {
                if (!in_S[v]) {
                    int b = (int)(wv & 0xFFFFFFFFFFULL);
                    int p = atomicAdd(&sh_n1, 1);
                    if (p < MAX_T1) { sh_t1_v[p] = v; sh_t1_b[p] = b; }
                }
            } else if (cnt == 2) {
                int p = atomicAdd(&sh_n2, 1);
                if (p < MAX_T2) sh_t2_v[p] = v;
            }
        }
        __syncthreads();

        int n0 = min(sh_n0, MAX_T0);
        int n1 = min(sh_n1, MAX_T1);
        int n2 = min(sh_n2, MAX_T2);

        if (tid == 0) {
            int prim = use_wt ? eval_W_score(sh_h_cnt, Hsize) : (use_quad ? sh_cur_q : sh_cur_size);
            if (prim > sh_best_primary || (prim == sh_best_primary && sh_cur_q > sh_best_q)) {
                sh_best_primary = prim;
                sh_best_size = sh_cur_size;
                sh_best_q = sh_cur_q;
                for (int k = 0; k < sh_cur_size; ++k) sh_best_verts[k] = sh_S[k];
            }
        }

        // Parallel exact (2,1) gain detector!
        if (n0 == 0 && n1 >= 2) {
            for (int i = tid; i < n1; i += THREADS) {
                if (sh_pair_found) break;
                int bi = sh_t1_b[i];
                int ui = sh_t1_v[i];
                int au = c_qrho_mode ? 0 : (ui / NV7);
                int bh = c_qrho_mode ? 0 : (bi / NV7);
                for (int j = i + 1; j < n1; ++j) {
                    if (sh_t1_b[j] == bi) {
                        int vj = sh_t1_v[j];
                        int av = c_qrho_mode ? 0 : (vj / NV7);
                        int dq = use_wt ? (c_Hweight[au] + c_Hweight[av] - c_Hweight[bh])
                                        : (use_quad ? delta_Q_swap21(sh_h_cnt, bh, au, av) : 1);
                        if (dq > 0 && !dev_conflict_c7(ui, vj, D, NV7)) {
                            if (atomicCAS(&sh_pair_found, 0, 1) == 0) {
                                sh_pair_u = ui; sh_pair_v = vj; sh_pair_b = bi;
                            }
                            break;
                        }
                    }
                }
            }
            __syncthreads();
        }

        if (tid == 0) {
            sh_op_nrem = 0; sh_op_nadd = 0;
            if (n0 > 0 && sh_cur_size < MAX_S - 2) {
                int r0 = (int)(xorshift64(sh_rng) % n0);
                int best_i = r0;
                if (use_quad || use_wt) {
                    int best_g = use_wt ? c_Hweight[sh_t0[r0] / NV7] : delta_Q_add(sh_h_cnt, sh_t0[r0] / NV7);
                    int lim = min(n0, 64);
                    for (int k = 1; k < lim; ++k) {
                        int i = (r0 + k) % n0;
                        int g = use_wt ? c_Hweight[sh_t0[i] / NV7] : delta_Q_add(sh_h_cnt, sh_t0[i] / NV7);
                        if (g > best_g) { best_g = g; best_i = i; }
                    }
                }
                sh_op_add[sh_op_nadd++] = sh_t0[best_i];
                sh_no_imp = 0;
            } else if (sh_pair_found && sh_cur_size < MAX_S - 2) {
                sh_op_rem[sh_op_nrem++] = sh_pair_b;
                sh_op_add[sh_op_nadd++] = sh_pair_u;
                sh_op_add[sh_op_nadd++] = sh_pair_v;
                sh_no_imp = 0;
            } else {
                // Check strict improving (1,1) swap in quad, sizeq, or weighted mode
                int best_swap = -1, best_dq = 0;
                if ((use_quad || use_sizeq || use_wt) && n1 > 0) {
                    int r0 = (int)(xorshift64(sh_rng) % n1);
                    int lim = min(n1, 256);
                    for (int k = 0; k < lim; ++k) {
                        int i = (r0 + k) % n1;
                        int dq = use_wt ? (c_Hweight[sh_t1_v[i] / NV7] - c_Hweight[sh_t1_b[i] / NV7])
                                        : delta_Q_swap11(sh_h_cnt, sh_t1_b[i] / NV7, sh_t1_v[i] / NV7);
                        if (dq > best_dq) { best_dq = dq; best_swap = i; }
                    }
                }
                if (best_swap >= 0 && best_dq > 0) {
                    int b = sh_t1_b[best_swap], v = sh_t1_v[best_swap];
                    sh_tabu[sh_tabu_pos & 63] = b; sh_tabu_pos++;
                    sh_op_rem[sh_op_nrem++] = b;
                    sh_op_add[sh_op_nadd++] = v;
                    sh_no_imp = 0;
                } else {
                    sh_no_imp++;
                    bool do_kick = (sh_no_imp >= max_stall) || (n1 == 0);
                    if (!do_kick) {
                        int r0 = (int)(xorshift64(sh_rng) % n1);
                        int chosen = -1;
                        int lim = min(n1, 128);
                        bool allow_down = ((xorshift64(sh_rng) & 7ULL) == 0ULL);
                        for (int k = 0; k < lim; ++k) {
                            int i = (r0 + k) % n1;
                            int v = sh_t1_v[i], b = sh_t1_b[i];
                            if ((use_quad || use_wt) && !allow_down) {
                                int dq = use_wt ? (c_Hweight[v / NV7] - c_Hweight[b / NV7])
                                                : delta_Q_swap11(sh_h_cnt, b / NV7, v / NV7);
                                if (dq < 0) continue;
                            }
                            bool tab = false;
                            for (int t = 0; t < 64; ++t) if (sh_tabu[t] == v) { tab = true; break; }
                            if (!tab) { chosen = i; break; }
                        }
                        if (chosen >= 0) {
                            int b = sh_t1_b[chosen], v = sh_t1_v[chosen];
                            sh_tabu[sh_tabu_pos & 63] = b; sh_tabu_pos++;
                            sh_op_rem[sh_op_nrem++] = b;
                            sh_op_add[sh_op_nadd++] = v;
                        } else {
                            do_kick = true;
                        }
                    }
                    if (do_kick) {
                        sh_no_imp = 0;
                        uint64_t r = xorshift64(sh_rng);
                        if (n2 > 0 && (r % 3ULL) != 2ULL) {
                            int v2 = sh_t2_v[r % n2];
                            int fcnt = 0;
                            for (int k = 0; k < sh_cur_size; ++k) {
                                if (dev_conflict_c7(sh_S[k], v2, D, NV7)) {
                                    sh_op_rem[sh_op_nrem++] = sh_S[k];
                                    fcnt++;
                                    if (fcnt == 2) break;
                                }
                            }
                            sh_op_add[sh_op_nadd++] = v2;
                        } else {
                            int drop = 2 + (int)((r >> 10) % sh_kick_str);
                            if (drop > 12) drop = 12;
                            for (int d = 0; d < drop && sh_cur_size - sh_op_nrem > 2; ++d) {
                                int idx = (int)(xorshift64(sh_rng) % sh_cur_size);
                                int cand = sh_S[idx];
                                bool dup = false;
                                for (int j = 0; j < sh_op_nrem; ++j) if (sh_op_rem[j] == cand) dup = true;
                                if (!dup) sh_op_rem[sh_op_nrem++] = cand;
                            }
                        }
                    }
                }
            }
            for (int r = 0; r < sh_op_nrem; ++r) {
                int rv = sh_op_rem[r];
                in_S[rv] = 0;
                sh_h_cnt[c_qrho_mode ? 0 : (rv / NV7)]--;
                for (int k = 0; k < sh_cur_size; ++k) {
                    if (sh_S[k] == rv) { sh_S[k] = sh_S[sh_cur_size - 1]; sh_cur_size--; break; }
                }
            }
            for (int a = 0; a < sh_op_nadd; ++a) {
                int av = sh_op_add[a];
                in_S[av] = 1;
                sh_S[sh_cur_size++] = av;
                sh_h_cnt[c_qrho_mode ? 0 : (av / NV7)]++;
            }
            sh_cur_q = c_is_self_compl ? eval_Q_canonical(sh_h_cnt, Hsize) : sh_cur_size;
        }
        __syncthreads();

        for (int r = 0; r < sh_op_nrem; ++r) {
            update_W_parallel(W, sh_op_rem[r], -1, -(int64_t)sh_op_rem[r], tid, D, NV7, n3, Hdeg);
            __syncthreads();
        }
        for (int a = 0; a < sh_op_nadd; ++a) {
            update_W_parallel(W, sh_op_add[a], +1, +(int64_t)sh_op_add[a], tid, D, NV7, n3, Hdeg);
            __syncthreads();
        }
    }

    if (tid == 0) {
        int prim = use_wt ? eval_W_score(sh_h_cnt, Hsize) : (use_quad ? sh_cur_q : sh_cur_size);
        if (prim > sh_best_primary || (prim == sh_best_primary && sh_cur_q > sh_best_q)) {
            sh_best_primary = prim;
            sh_best_size = sh_cur_size;
            sh_best_q = sh_cur_q;
            for (int k = 0; k < sh_cur_size; ++k) sh_best_verts[k] = sh_S[k];
        }
        d_states[bid].best_primary = sh_best_primary;
        d_states[bid].best_size = sh_best_size;
        d_states[bid].best_q = sh_best_q;
        for (int a = 0; a < MAX_H; ++a) d_states[bid].h_counts[a] = 0;
        for (int k = 0; k < sh_best_size; ++k) {
            int v = sh_best_verts[k];
            d_states[bid].verts[k] = v;
            d_states[bid].h_counts[c_qrho_mode ? 0 : (v / NV7)]++;
        }
    }
}

// =========================================================================
// Host helpers
// =========================================================================
struct GraphSpec {
    std::string name;
    int Hsize = 5;
    int D = 3;
    int NV7 = 343;
    int NV = 1715;
    int Hdeg = 3;
    bool is_self_compl = true;
    bool qrho_mode = false;
    uint32_t Hclose[MAX_H] = {};
    uint8_t Hnb[MAX_H][MAX_H] = {};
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
        g.Hsize = 1; g.D = 5; g.NV7 = 16807; g.NV = 16807; g.Hdeg = 3;
        g.is_self_compl = false; g.qrho_mode = true;
        g.Hclose[0] = 1U; g.Hnb[0][0] = 0;
        return g;
    }
    if (Hname == "K1") {
        g.Hsize = 1; g.NV = g.NV7; g.Hdeg = 1; g.is_self_compl = false;
        g.Hclose[0] = 1U; g.Hnb[0][0] = 0;
        return g;
    }
    if (Hname == "C7c") {
        g.Hsize = 7; g.NV = 7 * g.NV7; g.Hdeg = 5; g.is_self_compl = false;
        for (int a = 0; a < 7; ++a) {
            int cnt = 0;
            for (int b = 0; b < 7; ++b) {
                int d = (b - a + 7) % 7;
                if (d != 1 && d != 6) {
                    g.Hclose[a] |= (1U << b);
                    g.Hnb[a][cnt++] = (uint8_t)b;
                }
            }
        }
        return g;
    }
    if (Hname.rfind("CIRC:", 0) == 0) {
        // Format: CIRC:N:s1,s2,... (symmetric connection set S on Z_N; complements supported by passing S^c!)
        size_t c1 = Hname.find(':', 5);
        int N = atoi(Hname.substr(5, c1 - 5).c_str());
        std::string sstr = Hname.substr(c1 + 1);
        std::vector<int> S;
        std::stringstream ss(sstr);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) S.push_back((atoi(tok.c_str()) % N + N) % N);
        }
        g.Hsize = N; g.NV = N * g.NV7; g.is_self_compl = false;
        for (int a = 0; a < N; ++a) {
            int cnt = 0;
            for (int b = 0; b < N; ++b) {
                int d = (b - a + N) % N;
                bool edge = (d == 0);
                for (int s : S) if (s == d) edge = true;
                if (edge) { g.Hclose[a] |= (1U << b); g.Hnb[a][cnt++] = (uint8_t)b; }
            }
            g.Hdeg = cnt;
        }
        return g;
    }
    int p = 0;
    if (Hname == "C5" || Hname == "P5") p = 5;
    else if (Hname == "P13") p = 13;
    else if (Hname == "P17") p = 17;
    else if (Hname == "P29") p = 29;
    else {
        fprintf(stderr, "Unknown H: %s (K1, C5, C7c, P13, P17, P29, QRHO5)\n", Hname.c_str());
        exit(1);
    }
    g.Hsize = p;
    g.NV = p * g.NV7;
    g.Hdeg = (p + 1) / 2;
    g.is_self_compl = true;
    for (int a = 0; a < p; ++a) {
        int cnt = 0;
        for (int b = 0; b < p; ++b) {
            if (a == b || is_qr(b - a, p)) {
                g.Hclose[a] |= (1U << b);
                g.Hnb[a][cnt++] = (uint8_t)b;
            }
        }
    }
    for (int r = 1; r < p; ++r) if (!is_qr(r, p)) g.qnr_list.push_back(r);
    int r0 = g.qnr_list[0], r0_inv = 1;
    while ((r0 * r0_inv) % p != 1) r0_inv++;
    for (int x = 0; x < p; ++x) {
        g.tau[x] = (uint8_t)((r0 * x) % p);
        g.tau_inv[x] = (uint8_t)((r0_inv * x) % p);
    }
    return g;
}

static void decode_host(int v7, int D, int c[MAX_D]) {
    for (int i = D - 1; i >= 0; --i) { c[i] = v7 % 7; v7 /= 7; }
}

static bool host_conflict(const GraphSpec &g, int e1, int e2) {
    if (g.qrho_mode) {
        int c1[5], c2[5];
        decode_host(e1, 5, c1); decode_host(e2, 5, c2);
        for (int sh : {0, 1, 4}) {
            bool close = true;
            for (int i = 0; i < 5; ++i) {
                int d = (c1[i] - c2[(i + sh) % 5] + 7) % 7;
                if (d >= 2 && d <= 5) { close = false; break; }
            }
            if (close) return true;
        }
        return false;
    }
    int a1 = e1 / g.NV7, a2 = e2 / g.NV7;
    if (!((g.Hclose[a1] >> a2) & 1U)) return false;
    int c1[MAX_D], c2[MAX_D];
    decode_host(e1 % g.NV7, g.D, c1); decode_host(e2 % g.NV7, g.D, c2);
    for (int i = 0; i < g.D; ++i) {
        int d = (c1[i] - c2[i] + 7) % 7;
        if (d >= 2 && d <= 5) return false;
    }
    return true;
}

static bool host_qrho_valid(int v7) {
    int c[5]; decode_host(v7, 5, c);
    for (int i = 0; i < 5; ++i) {
        int d = (c[i] - c[(i + 1) % 5] + 7) % 7;
        if (d >= 2 && d <= 5) return true;
    }
    return false;
}

static bool host_verify_state(const GraphSpec &g, const std::vector<int> &verts) {
    for (size_t i = 0; i < verts.size(); ++i) {
        if (g.qrho_mode && !host_qrho_valid(verts[i])) return false;
        for (size_t j = i + 1; j < verts.size(); ++j) {
            if (verts[i] == verts[j] || host_conflict(g, verts[i], verts[j])) return false;
        }
    }
    return true;
}

struct LiftInfo { int q_max = 0; int best_r = 0; int best_c = 0; };
static LiftInfo eval_best_lift(const GraphSpec &g, const int h_cnt[MAX_H]) {
    LiftInfo info;
    if (!g.is_self_compl) return info;
    int p = g.Hsize;
    for (int r : g.qnr_list) {
        for (int c = 0; c < p; ++c) {
            int q = 0;
            for (int x = 0; x < p; ++x) q += h_cnt[x] * h_cnt[(r * x + c) % p];
            if (q > info.q_max) { info.q_max = q; info.best_r = r; info.best_c = c; }
        }
    }
    return info;
}

static std::vector<std::vector<int>> load_seeds_json(const std::string &path, const GraphSpec &g) {
    std::ifstream in(path);
    if (!in) { fprintf(stderr, "Cannot open seed file %s\n", path.c_str()); exit(1); }
    std::stringstream ss; ss << in.rdbuf();
    std::string s = ss.str();
    std::vector<std::vector<int>> bank;

    auto parse_list = [&](size_t st, size_t en) -> std::vector<int> {
        std::vector<int> nums;
        int cur = 0; bool in_num = false;
        for (size_t i = st; i < en; ++i) {
            char ch = s[i];
            if (ch >= '0' && ch <= '9') { cur = cur * 10 + (ch - '0'); in_num = true; }
            else if (in_num) { nums.push_back(cur); cur = 0; in_num = false; }
        }
        if (in_num) nums.push_back(cur);
        std::vector<int> out;
        int stride = g.qrho_mode ? g.D : (1 + g.D);
        for (size_t k = 0; k + stride <= nums.size(); k += stride) {
            int a = g.qrho_mode ? 0 : nums[k];
            int v7 = 0, off = g.qrho_mode ? 0 : 1;
            for (int i = 0; i < g.D; ++i) v7 = v7 * 7 + nums[k + off + i];
            out.push_back(g.qrho_mode ? v7 : (a * g.NV7 + v7));
        }
        return out;
    };

    size_t pos_seeds = s.find("\"seeds\"");
    if (pos_seeds != std::string::npos) {
        size_t pos = s.find('[', pos_seeds);
        int depth = 0; size_t item_start = 0;
        for (size_t i = pos; i < s.size(); ++i) {
            if (s[i] == '[') { depth++; if (depth == 2) item_start = i; }
            else if (s[i] == ']') {
                if (depth == 2) {
                    auto v = parse_list(item_start, i + 1);
                    if (!v.empty() && host_verify_state(g, v)) bank.push_back(v);
                }
                depth--; if (depth == 0) break;
            }
        }
    } else {
        size_t pos_v = s.find("\"vertices\"");
        if (pos_v != std::string::npos) {
            size_t pos = s.find('[', pos_v);
            int depth = 0; size_t end_pos = pos;
            for (size_t i = pos; i < s.size(); ++i) {
                if (s[i] == '[') depth++;
                else if (s[i] == ']') { depth--; if (depth == 0) { end_pos = i + 1; break; } }
            }
            auto v = parse_list(pos, end_pos);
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
    for (int enc : verts) h_cnt[g.qrho_mode ? 0 : (enc / g.NV7)]++;
    LiftInfo li = eval_best_lift(g, h_cnt);

    std::ofstream f(out_path);
    f << "{\n";
    if (g.qrho_mode) {
        int full_sz = 5 * (int)verts.size();
        int lifted_sz = 5 * (int)verts.size() * (int)verts.size();
        double rt = std::pow((double)lifted_sz, 0.1);
        f << "  \"graph\": \"C5 x C_7^5 (QRHO5 quotient)\",\n";
        f << "  \"H\": \"C5\",\n";
        f << "  \"c5_adj\": \"std_014\",\n";
        f << "  \"qrho5\": true,\n";
        f << "  \"d\": 5,\n";
        f << "  \"quotient_size\": " << verts.size() << ",\n";
        f << "  \"size\": " << full_sz << ",\n";
        f << "  \"lifted_dim\": 10,\n";
        f << "  \"lifted_size\": " << lifted_sz << ",\n";
        char buf[64]; snprintf(buf, sizeof(buf), "%.12f", rt);
        f << "  \"c7_lb_root\": " << buf << ",\n";
        f << "  \"quotient_vertices\": [\n";
        for (size_t i = 0; i < verts.size(); ++i) {
            int c[5]; decode_host(verts[i], 5, c);
            f << "    [" << c[0] << "," << c[1] << "," << c[2] << "," << c[3] << "," << c[4] << "]" << (i + 1 < verts.size() ? "," : "") << "\n";
        }
        f << "  ],\n";
        // Verify full C5 x C_7^5 expansion too!
        GraphSpec g5 = build_spec("C5", 5);
        std::vector<int> enc5;
        std::vector<std::pair<int, std::vector<int>>> full_v;
        for (int k = 0; k < 5; ++k) {
            for (int v7 : verts) {
                int c[5]; decode_host(v7, 5, c);
                std::vector<int> rot(5);
                int rv7 = 0;
                for (int t = 0; t < 5; ++t) { rot[t] = c[(t + k) % 5]; rv7 = rv7 * 7 + rot[t]; }
                full_v.push_back({k, rot});
                enc5.push_back(k * g5.NV7 + rv7);
            }
        }
        if (!host_verify_state(g5, enc5)) {
            fprintf(stderr, "FATAL: Expanded QRHO5 failed full C5 x C_7^5 audit!\n");
            exit(2);
        }
        f << "  \"vertices\": [\n";
        for (size_t i = 0; i < full_v.size(); ++i) {
            auto &pr = full_v[i];
            f << "    [" << pr.first << ", [" << pr.second[0] << "," << pr.second[1] << "," << pr.second[2] << "," << pr.second[3] << "," << pr.second[4] << "]]" << (i + 1 < full_v.size() ? "," : "") << "\n";
        }
        f << "  ]\n";
    } else {
        int lift_dim = 2 * g.D;
        double root = (li.q_max > 0) ? std::pow((double)li.q_max, 1.0 / (double)lift_dim) : 0.0;
        f << "  \"graph\": \"" << g.name << " x C_7^" << g.D << "\",\n";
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
            f << "  \"c7_lb_root\": " << buf << ",\n";
        }
        f << "  \"vertices\": [\n";
        for (size_t i = 0; i < verts.size(); ++i) {
            int a = verts[i] / g.NV7, v7 = verts[i] % g.NV7;
            int c[MAX_D]; decode_host(v7, g.D, c);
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
    std::string Hname = "C5", obj_str = "hybrid", seed_file = "", out_file = "", wt_str = "";
    int D = 3, blocks = 1024, epochs = 12, steps = 4000;
    uint64_t seed = 21101ULL;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--H" && i + 1 < argc) Hname = argv[++i];
        else if (a == "--d" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--obj" && i + 1 < argc) obj_str = argv[++i];
        else if (a == "--weights" && i + 1 < argc) wt_str = argv[++i];
        else if (a == "--blocks" && i + 1 < argc) blocks = atoi(argv[++i]);
        else if (a == "--epochs" && i + 1 < argc) epochs = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seed-file" && i + 1 < argc) seed_file = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_file = argv[++i];
    }

    GraphSpec g = build_spec(Hname, D);
    int h_weight[MAX_H];
    for (int i = 0; i < MAX_H; ++i) h_weight[i] = 1;
    if (!wt_str.empty()) {
        std::stringstream ss(wt_str);
        std::string tok; int idx = 0;
        while (std::getline(ss, tok, ',') && idx < MAX_H) {
            if (!tok.empty()) h_weight[idx++] = atoi(tok.c_str());
        }
        obj_str = "weighted";
    }
    int obj_mode = (obj_str == "size") ? 0 : ((obj_str == "quad") ? 1 : ((obj_str == "sizeq") ? 3 : ((obj_str == "weighted") ? 4 : 2)));
    if (!g.is_self_compl && obj_mode != 4) obj_mode = 0;

    int n3 = 1; for (int i = 0; i < g.D; ++i) n3 *= 3;
    int8_t h_offs[243][5] = {};
    for (int oi = 0; oi < n3; ++oi) {
        int tmp = oi;
        for (int i = g.D - 1; i >= 0; --i) { h_offs[oi][i] = (int8_t)((tmp % 3) - 1); tmp /= 3; }
    }

    CUDA_CHECK(cudaMemcpyToSymbol(c_D, &g.D, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hsize, &g.Hsize, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV7, &g.NV7, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV, &g.NV, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_n3, &n3, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hdeg, &g.Hdeg, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hclose_mask, g.Hclose, sizeof(g.Hclose)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hnb, g.Hnb, sizeof(g.Hnb)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_tau, g.tau, sizeof(g.tau)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_tau_inv, g.tau_inv, sizeof(g.tau_inv)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hweight, h_weight, sizeof(h_weight)));
    int is_sc = g.is_self_compl ? 1 : 0;
    int qrm = g.qrho_mode ? 1 : 0;
    CUDA_CHECK(cudaMemcpyToSymbol(c_is_self_compl, &is_sc, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_obj_mode, &obj_mode, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_qrho_mode, &qrm, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_offs, h_offs, sizeof(h_offs)));

    std::vector<uint8_t> h_forbid(g.NV, 0);
    if (g.qrho_mode) {
        int n_inv = 0;
        for (int v7 = 0; v7 < g.NV7; ++v7) {
            if (!host_qrho_valid(v7)) { h_forbid[v7] = 1; n_inv++; }
        }
        printf("[QRHO5] Pruned %d/%d self-conflicting vertices.\n", n_inv, g.NV7);
    }

    std::vector<ReplicaState> h_states(blocks);
    std::memset(h_states.data(), 0, sizeof(ReplicaState) * blocks);
    std::vector<ReplicaState> elites;
    if (!seed_file.empty()) {
        auto bank = load_seeds_json(seed_file, g);
        for (auto &v : bank) {
            if ((int)v.size() >= MAX_S) continue;
            ReplicaState st; std::memset(&st, 0, sizeof(st));
            st.best_size = (int)v.size();
            for (int k = 0; k < st.best_size; ++k) {
                st.verts[k] = v[k];
                st.h_counts[g.qrho_mode ? 0 : (v[k] / g.NV7)]++;
            }
            LiftInfo li = eval_best_lift(g, st.h_counts);
            st.best_q = g.is_self_compl ? li.q_max : st.best_size;
            int ws = 0; for (int a = 0; a < g.Hsize; ++a) ws += st.h_counts[a] * h_weight[a];
            st.best_primary = (obj_mode == 4) ? ws : ((obj_mode == 1 || obj_mode == 2) ? st.best_q : st.best_size);
            elites.push_back(st);
        }
    }

    uint64_t *d_W_all = nullptr;
    uint8_t *d_in_all = nullptr, *d_forbid = nullptr;
    ReplicaState *d_states = nullptr, *d_elites = nullptr;
    CUDA_CHECK(cudaMalloc(&d_W_all, (size_t)blocks * g.NV * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_in_all, (size_t)blocks * g.NV * sizeof(uint8_t)));
    CUDA_CHECK(cudaMalloc(&d_forbid, g.NV * sizeof(uint8_t)));
    CUDA_CHECK(cudaMalloc(&d_states, sizeof(ReplicaState) * blocks));
    CUDA_CHECK(cudaMalloc(&d_elites, sizeof(ReplicaState) * 256));
    CUDA_CHECK(cudaMemcpy(d_forbid, h_forbid.data(), g.NV * sizeof(uint8_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_states, h_states.data(), sizeof(ReplicaState) * blocks, cudaMemcpyHostToDevice));

    printf("[paley_c7_gpu_forge] H=%s (|H|=%d) d=%d NV=%d obj=%s blocks=%d epochs=%d steps=%d seeds=%zu\n",
           g.name.c_str(), g.Hsize, g.D, g.NV, obj_str.c_str(), blocks, epochs, steps, elites.size());
    fflush(stdout);

    int global_best_size = 0, global_best_q = 0, global_best_w = 0;
    std::vector<int> global_best_verts;
    int global_best_hcnt[MAX_H] = {};

    for (int ep = 0; ep < epochs; ++ep) {
        int n_el = std::min((int)elites.size(), 256);
        if (n_el > 0) {
            CUDA_CHECK(cudaMemcpy(d_elites, elites.data(), sizeof(ReplicaState) * n_el, cudaMemcpyHostToDevice));
        }
        paley_c7_kernel<<<blocks, THREADS>>>(d_W_all, d_in_all, d_forbid, d_states, d_elites, n_el, steps, seed, ep);
        CUDA_CHECK(cudaDeviceSynchronize());
        CUDA_CHECK(cudaMemcpy(h_states.data(), d_states, sizeof(ReplicaState) * blocks, cudaMemcpyDeviceToHost));

        struct Cand { int idx; int size; int qmax; int wscore; int best_r; int best_c; };
        std::vector<Cand> cands;
        cands.reserve(blocks);
        int ep_max_size = 0, ep_max_q = 0, ep_max_w = 0, hits_sz = 0, hits_q = 0, hits_w = 0;
        for (int b = 0; b < blocks; ++b) {
            int sz = h_states[b].best_size;
            if (sz <= 0) continue;
            LiftInfo li = eval_best_lift(g, h_states[b].h_counts);
            int qm = g.is_self_compl ? li.q_max : sz;
            int ws = 0; for (int a = 0; a < g.Hsize; ++a) ws += h_states[b].h_counts[a] * h_weight[a];
            cands.push_back({b, sz, qm, ws, li.best_r, li.best_c});
            if (sz > ep_max_size) ep_max_size = sz;
            if (qm > ep_max_q) ep_max_q = qm;
            if (ws > ep_max_w) ep_max_w = ws;
        }
        for (auto &cd : cands) {
            if (cd.size == ep_max_size) hits_sz++;
            if (cd.qmax == ep_max_q) hits_q++;
            if (cd.wscore == ep_max_w) hits_w++;
        }
        std::sort(cands.begin(), cands.end(), [&](const Cand &x, const Cand &y) {
            if (obj_mode == 4) return (x.wscore != y.wscore) ? (x.wscore > y.wscore) : (x.qmax > y.qmax);
            if (obj_mode == 1 || obj_mode == 2) return (x.qmax != y.qmax) ? (x.qmax > y.qmax) : (x.size > y.size);
            return (x.size != y.size) ? (x.size > y.size) : (x.qmax > y.qmax);
        });

        bool improved = false;
        if (!cands.empty()) {
            auto try_update = [&](const Cand &cd) {
                bool better = false;
                if (obj_mode == 4) {
                    better = (cd.wscore > global_best_w) || (cd.wscore == global_best_w && cd.qmax > global_best_q);
                } else if (obj_mode == 1 || obj_mode == 2) {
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
                    global_best_w = cd.wscore;
                    global_best_verts = v;
                    for (int a = 0; a < MAX_H; ++a) global_best_hcnt[a] = h_states[cd.idx].h_counts[a];
                    improved = true;
                }
            };
            try_update(cands[0]);
            if (obj_mode != 4) {
                auto best_q_it = std::max_element(cands.begin(), cands.end(),
                    [](const Cand &x, const Cand &y) { return (x.qmax < y.qmax) || (x.qmax == y.qmax && x.size < y.size); });
                if (best_q_it != cands.end()) try_update(*best_q_it);
                auto best_sz_it = std::max_element(cands.begin(), cands.end(),
                    [](const Cand &x, const Cand &y) {
                        return (x.size < y.size) || (x.size == y.size && x.qmax < y.qmax);
                    });
                if (best_sz_it != cands.end()) try_update(*best_sz_it);
            }
        }

        elites.clear();
        auto push_elite = [&](const Cand &cd) {
            ReplicaState st = h_states[cd.idx];
            if (g.is_self_compl && obj_mode != 4 && cd.best_c != 0) {
                int p = g.Hsize, s = 0, rm1 = (cd.best_r - 1 + p) % p;
                for (int t = 0; t < p; ++t) if ((rm1 * t) % p == cd.best_c) { s = t; break; }
                if (s != 0) {
                    for (int a = 0; a < p; ++a) st.h_counts[a] = 0;
                    for (int k = 0; k < st.best_size; ++k) {
                        int a = st.verts[k] / g.NV7, v7 = st.verts[k] % g.NV7;
                        int na = (a + s) % p;
                        st.verts[k] = na * g.NV7 + v7;
                        st.h_counts[na]++;
                    }
                }
            }
            elites.push_back(st);
        };
        for (size_t i = 0; i < cands.size() && i < 64; ++i) push_elite(cands[i]);
        std::vector<Cand> by_sz = cands;
        std::sort(by_sz.begin(), by_sz.end(), [](const Cand &x, const Cand &y) {
            return (x.size != y.size) ? (x.size > y.size) : (x.qmax > y.qmax);
        });
        for (size_t i = 0; i < by_sz.size() && i < 32; ++i) push_elite(by_sz[i]);

        if (g.qrho_mode) {
            int full_sz = 5 * global_best_size;
            int lifted_sz = 5 * global_best_size * global_best_size;
            double rt = std::pow((double)lifted_sz, 0.1);
            printf("  ep %2d/%d | ep_qsz=%d(%d) | GLOBAL qsz=%d -> full=%d -> lift=%d (root10=%.6f)%s\n",
                   ep + 1, epochs, ep_max_size, hits_sz, global_best_size, full_sz, lifted_sz, rt,
                   improved ? " *NEW BEST*" : "");
        } else if (obj_mode == 4) {
            printf("  ep %2d/%d | ep_W=%d(%d) ep_sz=%d | GLOBAL W=%d sz=%d Q=%d cnt=[",
                   ep + 1, epochs, ep_max_w, hits_w, ep_max_size, global_best_w, global_best_size, global_best_q);
            for (int a = 0; a < g.Hsize; ++a) printf("%d%s", global_best_hcnt[a], a + 1 < g.Hsize ? "," : "");
            printf("]%s\n", improved ? " *NEW BEST*" : "");
        } else if (g.is_self_compl) {
            double rt = std::pow((double)global_best_q, 1.0 / (2.0 * g.D));
            printf("  ep %2d/%d | ep_sz=%d(%d) ep_Q=%d(%d) | GLOBAL sz=%d Q=%d (root%d=%.6f) cnt=[",
                   ep + 1, epochs, ep_max_size, hits_sz, ep_max_q, hits_q,
                   global_best_size, global_best_q, 2 * g.D, rt);
            for (int a = 0; a < g.Hsize; ++a) printf("%d%s", global_best_hcnt[a], a + 1 < g.Hsize ? "," : "");
            printf("]%s\n", improved ? " *NEW BEST*" : "");
        } else {
            printf("  ep %2d/%d | ep_sz=%d(%d) | GLOBAL sz=%d%s\n",
                   ep + 1, epochs, ep_max_size, hits_sz, global_best_size, improved ? " *NEW BEST*" : "");
        }
        fflush(stdout);

        if (improved && !out_file.empty()) save_witness_json(out_file, g, global_best_verts);
    }

    if (!out_file.empty() && !global_best_verts.empty()) {
        save_witness_json(out_file, g, global_best_verts);
        printf("Saved verified witness (%zu verts, Q=%d) -> %s\n",
               global_best_verts.size(), global_best_q, out_file.c_str());
    }

    CUDA_CHECK(cudaFree(d_W_all));
    CUDA_CHECK(cudaFree(d_in_all));
    CUDA_CHECK(cudaFree(d_forbid));
    CUDA_CHECK(cudaFree(d_states));
    CUDA_CHECK(cudaFree(d_elites));
    return 0;
}
