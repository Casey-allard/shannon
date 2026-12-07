/*
 * Stage 21 Cycle 2 — Strike A2-3:
 * Zero-CSR, Shared-Memory Exact Fourier-Leakage-Penalized Non-Product GPU Forge
 * for primal C_7^d (d = 5, 6, 7).
 *
 * Implements Wedge D's exact dimension-free lost-vertex law (Thm D2-2.1, #451):
 *   gamma_1 = 2*cos(pi/7) - 1 = 0.8019377358048383
 *   gamma_2 = 1 / (2*cos(pi/7) + 1) = 0.3568958678922095
 *   Delta_1(S) = (2 / |S|) * sum_j [ gamma_1 |F(e_j)|^2 + gamma_2 |F(2e_j)|^2 ]
 *   Delta_2(S) = (2 / |S|) * sum_{i<j} [ gamma_1^2 |F(e_i +- e_j)|^2
 *                                      + gamma_1*gamma_2 (|F(e_i +- 2e_j)|^2 + |F(2e_i +- e_j)|^2)
 *                                      + gamma_2^2 |F(2e_i +- 2e_j)|^2 ]
 *   H_lambda(S) = |S| - lam1 * Delta_1(S) - lam2 * Delta_2(S)
 *
 * Calibrated regimes (#451):
 *   d=5: mild lam1 in [0.2, 1.0], lam2 in [0.1, 0.5] -> target >= 368 (instant Wave 27!)
 *   d=6: lam1 >> lam2 (lam1 in [0.5, 2.0], lam2 in [0.0, 0.15]) -> escapes 1,109 Delta_1=70.8 trap!
 *   d=7: both lam1 in [0.5, 2.0], lam2 in [0.3, 1.0] -> escapes 3,686 Delta_1+Delta_2=332.4 trap!
 *
 * VRAM footprint (zero CSR, on-the-fly base-7 3^d neighbors):
 *   d=5 (1024 blocks): ~22 MiB
 *   d=6 (1024 blocks): ~136 MiB
 *   d=7 (512 blocks):  ~475 MiB  (strictly << 4 GiB coexistence cap!)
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
#define MAX_D 7
#define MAX_MODES1 14    // 2 * 7
#define MAX_MODES2 168   // 8 * 21
#define MAX_TOTAL_MODES 182
#define MAX_MEMBERS 4096

__constant__ float c_cos7[7];
__constant__ float c_sin7[7];
__constant__ int c_pow7[8];
__constant__ int c_pow3[8];
// Precomputed mode descriptors for exact 1-thread-per-mode shared-memory updates:
// mode m in [0, num_modes): type (0=Delta1, 1=Delta2), idx i, j, ki, kj, weight
__constant__ int c_m_is2[MAX_TOTAL_MODES];
__constant__ int c_m_i[MAX_TOTAL_MODES];
__constant__ int c_m_j[MAX_TOTAL_MODES];
__constant__ int c_m_ki[MAX_TOTAL_MODES];
__constant__ int c_m_kj[MAX_TOTAL_MODES];
__constant__ float c_m_wt[MAX_TOTAL_MODES];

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
};

__device__ __forceinline__ bool bit_get(const uint32_t* bits, int v) {
    return (bits[v >> 5] >> (v & 31)) & 1U;
}

__device__ __forceinline__ void decode_c7(int v, int d, int coords[MAX_D]) {
    int tmp = v;
    #pragma unroll
    for (int i = MAX_D - 1; i >= 0; --i) {
        if (i < d) {
            int q = tmp / 7;
            coords[i] = tmp - q * 7;
            tmp = q;
        }
    }
}

// Compute k-th neighbor of vertex v (k in [0, 3^d)) on the fly
__device__ __forceinline__ int nth_neighbor(const int coords[MAX_D], int d, int k) {
    int y = 0;
    int tk = k;
    for (int i = 0; i < d; ++i) {
        int q = tk / 3;
        int sh = tk - q * 3 - 1; // -1, 0, +1
        tk = q;
        int nc = coords[i] + sh;
        if (nc < 0) nc += 7;
        else if (nc >= 7) nc -= 7;
        y = y * 7 + nc;
    }
    return y;
}

// Parallel update of Fourier modes & exact E1/E2 when adding (sgn=+1) or removing (sgn=-1) vertex v
__device__ void update_fourier_and_E(
    const int coords[MAX_D], int sgn, int num_modes,
    float* s_re, float* s_im, float* s_E1, float* s_E2
) {
    int tid = threadIdx.x;
    __shared__ float s_buf1[THREADS];
    __shared__ float s_buf2[THREADS];

    float my_e1 = 0.0f;
    float my_e2 = 0.0f;
    if (tid < num_modes) {
        int a = c_m_ki[tid] * coords[c_m_i[tid]];
        if (c_m_is2[tid]) a += c_m_kj[tid] * coords[c_m_j[tid]];
        a %= 7;
        if (a < 0) a += 7;
        float nr = s_re[tid] + (float)sgn * c_cos7[a];
        float ni = s_im[tid] + (float)sgn * c_sin7[a];
        s_re[tid] = nr;
        s_im[tid] = ni;
        float mag2 = (nr * nr + ni * ni) * c_m_wt[tid];
        if (c_m_is2[tid]) my_e2 = mag2;
        else my_e1 = mag2;
    }
    s_buf1[tid] = my_e1;
    s_buf2[tid] = my_e2;
    __syncthreads();
    for (int off = THREADS / 2; off > 0; off >>= 1) {
        if (tid < off) {
            s_buf1[tid] += s_buf1[tid + off];
            s_buf2[tid] += s_buf2[tid + off];
        }
        __syncthreads();
    }
    if (tid == 0) {
        *s_E1 = s_buf1[0];
        *s_E2 = s_buf2[0];
    }
    __syncthreads();
}

// Evaluate exact delta(E1), delta(E2) for adding (sgn=+1) or removing (sgn=-1) vertex v WITHOUT modifying state
__device__ void eval_delta_E(
    const int coords[MAX_D], int sgn, int num_modes,
    const float* s_re, const float* s_im, float &out_dE1, float &out_dE2
) {
    int tid = threadIdx.x;
    __shared__ float s_buf1[THREADS];
    __shared__ float s_buf2[THREADS];

    float d1 = 0.0f, d2 = 0.0f;
    if (tid < num_modes) {
        int a = c_m_ki[tid] * coords[c_m_i[tid]];
        if (c_m_is2[tid]) a += c_m_kj[tid] * coords[c_m_j[tid]];
        a %= 7;
        if (a < 0) a += 7;
        float cr = c_cos7[a], ci = c_sin7[a];
        float dmag2 = (2.0f * (float)sgn * (s_re[tid] * cr + s_im[tid] * ci) + 1.0f) * c_m_wt[tid];
        if (c_m_is2[tid]) d2 = dmag2;
        else d1 = dmag2;
    }
    s_buf1[tid] = d1;
    s_buf2[tid] = d2;
    __syncthreads();
    for (int off = THREADS / 2; off > 0; off >>= 1) {
        if (tid < off) {
            s_buf1[tid] += s_buf1[tid + off];
            s_buf2[tid] += s_buf2[tid + off];
        }
        __syncthreads();
    }
    out_dE1 = s_buf1[0];
    out_dE2 = s_buf2[0];
    __syncthreads();
}

__device__ void add_v(
    int v, int d, int deg, int num_modes,
    uint32_t* bits, uint8_t* conf, int* s_members, int* s_m,
    float* s_re, float* s_im, float* s_E1, float* s_E2
) {
    int tid = threadIdx.x;
    int coords[MAX_D];
    decode_c7(v, d, coords);
    for (int k = tid; k < deg; k += THREADS) {
        int y = nth_neighbor(coords, d, k);
        conf[y]++;
    }
    if (tid == 0) {
        bits[v >> 5] |= (1U << (v & 31));
        int m = *s_m;
        if (m < MAX_MEMBERS) s_members[m] = v;
        *s_m = m + 1;
    }
    update_fourier_and_E(coords, +1, num_modes, s_re, s_im, s_E1, s_E2);
}

__device__ void rem_idx(
    int idx, int d, int deg, int num_modes,
    uint32_t* bits, uint8_t* conf, int* s_members, int* s_m,
    float* s_re, float* s_im, float* s_E1, float* s_E2
) {
    int tid = threadIdx.x;
    int v = s_members[idx];
    int coords[MAX_D];
    decode_c7(v, d, coords);
    for (int k = tid; k < deg; k += THREADS) {
        int y = nth_neighbor(coords, d, k);
        conf[y]--;
    }
    if (tid == 0) {
        bits[v >> 5] &= ~(1U << (v & 31));
        int last = *s_m - 1;
        s_members[idx] = s_members[last];
        *s_m = last;
    }
    update_fourier_and_E(coords, -1, num_modes, s_re, s_im, s_E1, s_E2);
}

// Find unique blocker of conf==1 vertex u in parallel
__device__ int find_blocker(int u, int d, int deg, const uint32_t* bits) {
    int tid = threadIdx.x;
    __shared__ int s_blk;
    if (tid == 0) s_blk = -1;
    __syncthreads();
    int coords[MAX_D];
    decode_c7(u, d, coords);
    for (int k = tid; k < deg; k += THREADS) {
        int y = nth_neighbor(coords, d, k);
        if (bit_get(bits, y)) s_blk = y;
    }
    __syncthreads();
    return s_blk;
}

// Find BOTH blockers of a conf==2 vertex u in parallel
__device__ int find_two_blockers(int u, int d, int deg, const uint32_t* bits, int &out_w1, int &out_w2) {
    int tid = threadIdx.x;
    __shared__ int s_b[4];
    __shared__ int s_cnt;
    if (tid == 0) s_cnt = 0;
    __syncthreads();
    int coords[MAX_D];
    decode_c7(u, d, coords);
    for (int k = tid; k < deg; k += THREADS) {
        int y = nth_neighbor(coords, d, k);
        if (bit_get(bits, y)) {
            int p = atomicAdd(&s_cnt, 1);
            if (p < 4) s_b[p] = y;
        }
    }
    __syncthreads();
    if (s_cnt == 2) { out_w1 = s_b[0]; out_w2 = s_b[1]; return 2; }
    out_w1 = -1; out_w2 = -1;
    return s_cnt;
}

__device__ int find_mem_idx(int w, const int* s_members, int m) {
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

// Fast greedy fill choosing among conf==0 candidates the one with highest H_lambda score
__device__ void fourier_greedy_fill(
    int d, int N_d, int deg, int num_modes,
    uint32_t* bits, uint8_t* conf, int* s_members, int* s_m,
    float* s_re, float* s_im, float* s_E1, float* s_E2,
    float lam1, float lam2, XorShift64 &rng, int max_add
) {
    int tid = threadIdx.x;
    __shared__ int s_zero_cands[32];
    __shared__ int s_zc;
    __shared__ int s_pick;
    __shared__ int s_start;

    for (int iter = 0; iter < max_add; ++iter) {
        if (tid == 0) {
            s_zc = 0;
            s_start = (int)(rng.next32() % (uint32_t)N_d);
        }
        __syncthreads();

        // Collect up to 32 conf==0 candidates (randomized scan start for diversity)
        int stride_cap = (N_d < 65536) ? N_d : N_d;
        for (int off = tid; off < stride_cap; off += THREADS) {
            int v = s_start + off;
            if (v >= N_d) v -= N_d;
            if (conf[v] == 0) {
                int p = atomicAdd(&s_zc, 1);
                if (p < 32) s_zero_cands[p] = v;
                else break;
            }
            if (s_zc >= 32) break;
        }
        __syncthreads();
        int nc = s_zc;
        if (nc == 0) break;
        if (nc > 32) nc = 32;

        // If lambda == 0, pick first immediately! Otherwise evaluate exact H_lambda on up to 8 candidates!
        if (lam1 <= 1e-6f && lam2 <= 1e-6f) {
            if (tid == 0) s_pick = s_zero_cands[0];
            __syncthreads();
        } else {
            int eval_k = (nc < 8) ? nc : 8;
            float best_pen = 1e30f;
            int best_v = s_zero_cands[0];
            for (int c = 0; c < eval_k; ++c) {
                int cv = s_zero_cands[c];
                int cs[MAX_D];
                decode_c7(cv, d, cs);
                float dE1, dE2;
                eval_delta_E(cs, +1, num_modes, s_re, s_im, dE1, dE2);
                float pen = lam1 * dE1 + lam2 * dE2;
                if (pen < best_pen) { best_pen = pen; best_v = cv; }
            }
            if (tid == 0) s_pick = best_v;
            __syncthreads();
        }
        add_v(s_pick, d, deg, num_modes, bits, conf, s_members, s_m, s_re, s_im, s_E1, s_E2);
    }
}

__device__ void rebuild_state(
    int d, int N_d, int deg, int num_modes,
    const uint32_t* bits, uint8_t* conf, int* s_members, int* s_m,
    float* s_re, float* s_im, float* s_E1, float* s_E2
) {
    int tid = threadIdx.x;
    for (int v = tid; v < N_d; v += THREADS) conf[v] = 0;
    if (tid < num_modes) { s_re[tid] = 0.0f; s_im[tid] = 0.0f; }
    if (tid == 0) { *s_m = 0; *s_E1 = 0.0f; *s_E2 = 0.0f; }
    __syncthreads();

    for (int v = tid; v < N_d; v += THREADS) {
        if (bit_get(bits, v)) {
            int p = atomicAdd(s_m, 1);
            if (p < MAX_MEMBERS) s_members[p] = v;
        }
    }
    __syncthreads();
    int m = *s_m;
    for (int i = 0; i < m; ++i) {
        int v = s_members[i];
        int coords[MAX_D];
        decode_c7(v, d, coords);
        for (int k = tid; k < deg; k += THREADS) {
            conf[nth_neighbor(coords, d, k)]++;
        }
        if (tid < num_modes) {
            int a = c_m_ki[tid] * coords[c_m_i[tid]];
            if (c_m_is2[tid]) a += c_m_kj[tid] * coords[c_m_j[tid]];
            a %= 7;
            if (a < 0) a += 7;
            s_re[tid] += c_cos7[a];
            s_im[tid] += c_sin7[a];
        }
        __syncthreads();
    }
    // Compute exact E1, E2
    __shared__ float b1[THREADS], b2[THREADS];
    float e1 = 0.0f, e2 = 0.0f;
    if (tid < num_modes) {
        float mag2 = (s_re[tid] * s_re[tid] + s_im[tid] * s_im[tid]) * c_m_wt[tid];
        if (c_m_is2[tid]) e2 = mag2; else e1 = mag2;
    }
    b1[tid] = e1; b2[tid] = e2;
    __syncthreads();
    for (int off = THREADS / 2; off > 0; off >>= 1) {
        if (tid < off) { b1[tid] += b1[tid + off]; b2[tid] += b2[tid + off]; }
        __syncthreads();
    }
    if (tid == 0) { *s_E1 = b1[0]; *s_E2 = b2[0]; }
    __syncthreads();
}

__global__ void fourier_epoch_kernel(
    int d, int N_d, int deg, int num_modes,
    uint32_t* d_bits, uint8_t* d_conf, uint32_t* d_best_bits,
    int* d_best_sz, float* d_best_d1, float* d_best_d2,
    int* d_cur_sz, float* d_cur_d1, float* d_cur_d2,
    uint64_t* d_rng,
    int steps, float lam1_base, float lam2_base,
    float T_hi, float T_lo, int lns_period, int lns_drop,
    float polish_frac
) {
    int bid = blockIdx.x;
    int tid = threadIdx.x;
    int words = (N_d + 31) / 32;

    uint32_t* bits = d_bits + (size_t)bid * words;
    uint8_t*  conf = d_conf + (size_t)bid * N_d;

    __shared__ int s_members[MAX_MEMBERS];
    __shared__ int s_m;
    __shared__ float s_re[MAX_TOTAL_MODES];
    __shared__ float s_im[MAX_TOTAL_MODES];
    __shared__ float s_E1;
    __shared__ float s_E2;
    __shared__ int s_cand_v[THREADS];
    __shared__ int s_cand_sc[THREADS];
    __shared__ int s_pick;
    __shared__ int s_acc;
    __shared__ int s_probe_start;
    __shared__ int s_lns_idx;

    XorShift64 rng;
    rng.s = d_rng[bid] ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);

    rebuild_state(d, N_d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);

    // Multi-island diversity in (lam1, lam2) around calibrated regime:
    int isl = bid & 7;
    float mult1 = (isl == 0) ? 0.0f : (0.5f + 0.35f * (float)(isl & 3));
    float mult2 = (isl == 0 || isl == 1) ? 0.0f : (0.4f + 0.35f * (float)((isl >> 1) & 3));
    float L1_0 = lam1_base * mult1;
    float L2_0 = lam2_base * mult2;

    int best_sz = d_best_sz[bid];

    // Cold-start / fill to maximal
    fourier_greedy_fill(d, N_d, deg, num_modes, bits, conf, s_members, &s_m,
                        s_re, s_im, &s_E1, &s_E2, L1_0, L2_0, rng, 1500);

    int anneal_steps = (int)((1.0f - polish_frac) * (float)steps);
    if (anneal_steps < 1) anneal_steps = 1;

    for (int st = 0; st < steps; ++st) {
        float frac = (float)st / (float)(steps > 1 ? steps - 1 : 1);
        float T = T_hi * powf(T_lo / T_hi, frac);
        float lam_scale = (st < anneal_steps) ? (1.0f - (float)st / (float)anneal_steps) : 0.0f;
        // Keep a subset of blocks (isl == 7) at nonzero lambda all the way through to map diffuse frontier!
        if (isl == 7 && lam_scale < 0.25f) lam_scale = 0.25f;
        float lam1 = L1_0 * lam_scale;
        float lam2 = L2_0 * lam_scale;

        // Periodic LNS destroy-and-repair burst
        if (lns_period > 0 && st > 0 && (st % lns_period) == 0 && st < steps - 400) {
            int ndrop = lns_drop;
            for (int k = 0; k < ndrop; ++k) {
                if (tid == 0) {
                    int m = s_m;
                    s_lns_idx = (m > 20) ? (int)(rng.next32() % (uint32_t)m) : -1;
                }
                __syncthreads();
                if (s_lns_idx >= 0) {
                    rem_idx(s_lns_idx, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                }
            }
            fourier_greedy_fill(d, N_d, deg, num_modes, bits, conf, s_members, &s_m,
                                s_re, s_im, &s_E1, &s_E2, lam1, lam2, rng, ndrop * 3);
            if (s_m > best_sz) {
                best_sz = s_m;
                for (int i = tid; i < words; i += THREADS) d_best_bits[(size_t)bid * words + i] = bits[i];
                if (tid == 0) {
                    d_best_sz[bid] = best_sz;
                    d_best_d1[bid] = s_E1 / (float)best_sz;
                    d_best_d2[bid] = s_E2 / (float)best_sz;
                }
            }
            __syncthreads();
            continue;
        }

        // Fast strided probe over 2048 candidates (8 per thread) for conf==0, conf==1, or conf==2 (25% steps!)
        if (tid == 0) s_probe_start = (int)(rng.next32() % (uint32_t)N_d);
        __syncthreads();

        bool want_k2 = ((st & 3) == 3);
        int best_sc = -1;
        int best_u = -1;
        int start = s_probe_start;
        for (int s = 0; s < 8; ++s) {
            int u = start + s * THREADS + tid;
            if (u >= N_d) u -= N_d;
            uint8_t c = conf[u];
            if (c == 0) {
                int sc = 2000000 + (int)((u * 1664525U + st) & 65535U);
                if (sc > best_sc) { best_sc = sc; best_u = u; }
            } else if (want_k2 && c == 2 && !bit_get(bits, u)) {
                int sc = 500000 + (int)((u * 2246822519U + st * 2654435761U + bid * 97U) & 65535U);
                if (sc > best_sc) { best_sc = sc; best_u = u; }
            } else if (!want_k2 && c == 1 && !bit_get(bits, u)) {
                int sc = (int)((u * 2246822519U + st * 2654435761U + bid * 97U) & 65535U);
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
        if (tid == 0) s_pick = s_cand_v[0];
        __syncthreads();
        int u = s_pick;
        if (u < 0) continue;

        if (conf[u] == 0) {
            add_v(u, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
            if (s_m > best_sz) {
                best_sz = s_m;
                for (int i = tid; i < words; i += THREADS) d_best_bits[(size_t)bid * words + i] = bits[i];
                if (tid == 0) {
                    d_best_sz[bid] = best_sz;
                    d_best_d1[bid] = s_E1 / (float)best_sz;
                    d_best_d2[bid] = s_E2 / (float)best_sz;
                }
            }
            __syncthreads();
            continue;
        }

        // 2-blocker (k, 2) tunneling move: breaks through conf==1 m-OGP jamming!
        if (conf[u] == 2) {
            int w1, w2;
            if (find_two_blockers(u, d, deg, bits, w1, w2) != 2) continue;
            int idx1 = find_mem_idx(w1, s_members, s_m);
            if (idx1 < 0) continue;
            float H_old = (float)s_m - lam1 * (s_E1 / (float)s_m) - lam2 * (s_E2 / (float)s_m);
            rem_idx(idx1, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
            int idx2 = find_mem_idx(w2, s_members, s_m);
            if (idx2 < 0) { add_v(w1, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2); continue; }
            rem_idx(idx2, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
            add_v(u, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);

            // Scan neighbors of w1 and w2 for up to 3 freed conf==0 additions!
            int wc1[MAX_D], wc2[MAX_D];
            decode_c7(w1, d, wc1);
            decode_c7(w2, d, wc2);
            int added_extra = 0;
            for (int add_i = 0; add_i < 3; ++add_i) {
                int ev = -1;
                for (int k = tid; k < deg; k += THREADS) {
                    int y1 = nth_neighbor(wc1, d, k);
                    if (conf[y1] == 0) ev = y1;
                    int y2 = nth_neighbor(wc2, d, k);
                    if (conf[y2] == 0) ev = y2;
                }
                s_cand_v[tid] = ev;
                __syncthreads();
                for (int off = THREADS / 2; off > 0; off >>= 1) {
                    if (tid < off && s_cand_v[tid + off] > s_cand_v[tid]) s_cand_v[tid] = s_cand_v[tid + off];
                    __syncthreads();
                }
                if (s_cand_v[0] < 0) break;
                add_v(s_cand_v[0], d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                added_extra++;
            }
            float H_new = (float)s_m - lam1 * (s_E1 / (float)s_m) - lam2 * (s_E2 / (float)s_m);
            float dH = H_new - H_old;
            bool keep = (dH >= 0.0f);
            if (!keep) {
                if (tid == 0) s_acc = (rng.nextf() < expf(dH / T)) ? 1 : 0;
                __syncthreads();
                keep = (s_acc != 0);
            }
            if (keep) {
                if (s_m > best_sz) {
                    best_sz = s_m;
                    for (int i = tid; i < words; i += THREADS) d_best_bits[(size_t)bid * words + i] = bits[i];
                    if (tid == 0) {
                        d_best_sz[bid] = best_sz;
                        d_best_d1[bid] = s_E1 / (float)best_sz;
                        d_best_d2[bid] = s_E2 / (float)best_sz;
                    }
                }
                __syncthreads();
            } else {
                // Revert all added_extra + u (all at tail of s_members!), re-add w1, w2
                for (int r = 0; r < added_extra + 1; ++r) {
                    rem_idx(s_m - 1, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                }
                add_v(w1, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                add_v(w2, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
            }
            continue;
        }

        // conf[u] == 1: find unique blocker w
        int w = find_blocker(u, d, deg, bits);
        if (w < 0) continue;
        int idx = find_mem_idx(w, s_members, s_m);
        if (idx < 0) continue;

        float H_old = (float)s_m - lam1 * (s_E1 / (float)s_m) - lam2 * (s_E2 / (float)s_m);

        // Execute tentative (1,1) swap: remove w, add u
        rem_idx(idx, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
        add_v(u, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);

        // Exact (2,1)-gain lookahead across all deg neighbors of w!
        int wcoords[MAX_D];
        decode_c7(w, d, wcoords);
        int extra_v = -1;
        for (int k = tid; k < deg; k += THREADS) {
            int y = nth_neighbor(wcoords, d, k);
            if (conf[y] == 0) extra_v = y;
        }
        s_cand_v[tid] = extra_v;
        __syncthreads();
        for (int off = THREADS / 2; off > 0; off >>= 1) {
            if (tid < off && s_cand_v[tid + off] > s_cand_v[tid]) s_cand_v[tid] = s_cand_v[tid + off];
            __syncthreads();
        }
        extra_v = s_cand_v[0];

        if (extra_v >= 0) {
            // (2,1)-gain found!! Add extra_v!
            add_v(extra_v, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
            // Check H_new vs H_old (almost always strongly positive; Metropolis if strong lambda rejects)
            float H_new = (float)s_m - lam1 * (s_E1 / (float)s_m) - lam2 * (s_E2 / (float)s_m);
            float dH = H_new - H_old;
            if (dH < 0.0f) {
                if (tid == 0) s_acc = (rng.nextf() < expf(dH / T)) ? 1 : 0;
                __syncthreads();
                if (!s_acc) {
                    // Revert: remove extra_v (last), remove u (now last), re-add w
                    rem_idx(s_m - 1, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                    rem_idx(s_m - 1, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                    add_v(w, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                    continue;
                }
            }
            if (s_m > best_sz) {
                best_sz = s_m;
                for (int i = tid; i < words; i += THREADS) d_best_bits[(size_t)bid * words + i] = bits[i];
                if (tid == 0) {
                    d_best_sz[bid] = best_sz;
                    d_best_d1[bid] = s_E1 / (float)best_sz;
                    d_best_d2[bid] = s_E2 / (float)best_sz;
                }
            }
            __syncthreads();
        } else {
            // Pure (1,1) plateau move: accept via Fourier-guided Metropolis H_new - H_old!
            float H_new = (float)s_m - lam1 * (s_E1 / (float)s_m) - lam2 * (s_E2 / (float)s_m);
            float dH = H_new - H_old;
            if (dH < 0.0f) {
                if (tid == 0) s_acc = (rng.nextf() < expf(dH / T)) ? 1 : 0;
                __syncthreads();
                if (!s_acc) {
                    rem_idx(s_m - 1, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                    add_v(w, d, deg, num_modes, bits, conf, s_members, &s_m, s_re, s_im, &s_E1, &s_E2);
                }
            }
        }
    }

    // Final exact greedy polish (lam=0)
    fourier_greedy_fill(d, N_d, deg, num_modes, bits, conf, s_members, &s_m,
                        s_re, s_im, &s_E1, &s_E2, 0.0f, 0.0f, rng, 64);
    if (s_m > best_sz) {
        best_sz = s_m;
        for (int i = tid; i < words; i += THREADS) d_best_bits[(size_t)bid * words + i] = bits[i];
        if (tid == 0) {
            d_best_sz[bid] = best_sz;
            d_best_d1[bid] = s_E1 / (float)best_sz;
            d_best_d2[bid] = s_E2 / (float)best_sz;
        }
    }
    if (tid == 0) {
        d_cur_sz[bid] = s_m;
        d_cur_d1[bid] = s_E1 / (float)s_m;
        d_cur_d2[bid] = s_E2 / (float)s_m;
        d_rng[bid] = rng.s;
    }
}

static bool host_verify_c7(const std::vector<uint32_t> &bits, int d, int N_d, std::vector<std::vector<int>> &verts) {
    verts.clear();
    for (int v = 0; v < N_d; ++v) {
        if ((bits[v >> 5] >> (v & 31)) & 1U) {
            std::vector<int> cs(d);
            int tmp = v;
            for (int i = d - 1; i >= 0; --i) { cs[i] = tmp % 7; tmp /= 7; }
            verts.push_back(std::move(cs));
        }
    }
    int n = (int)verts.size();
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            bool close = true;
            for (int k = 0; k < d; ++k) {
                int dc = (verts[i][k] - verts[j][k] + 7) % 7;
                if (dc != 0 && dc != 1 && dc != 6) { close = false; break; }
            }
            if (close) return false;
        }
    }
    return true;
}

static void save_c7_json(const std::string &path, int d, int sz, float d1, float d2, const std::vector<std::vector<int>> &verts) {
    FILE *f = fopen(path.c_str(), "w");
    if (!f) return;
    fprintf(f, "{\n  \"d\": %d,\n  \"size\": %d,\n  \"Delta1\": %.6f,\n  \"Delta2\": %.6f,\n  \"vertices\": [\n",
            d, sz, d1, d2);
    for (size_t i = 0; i < verts.size(); ++i) {
        fprintf(f, "    [");
        for (int k = 0; k < d; ++k) fprintf(f, "%d%s", verts[i][k], (k + 1 < d ? "," : ""));
        fprintf(f, "]%s\n", (i + 1 < verts.size() ? "," : ""));
    }
    fprintf(f, "  ]\n}\n");
    fclose(f);
}

static void load_txt_seeds(const std::string &csv_paths, int d, int N_d, std::vector<std::vector<uint32_t>> &out) {
    if (csv_paths.empty()) return;
    int words = (N_d + 31) / 32;
    std::stringstream ss(csv_paths);
    std::string path;
    while (std::getline(ss, path, ',')) {
        if (path.empty()) continue;
        std::ifstream in(path);
        if (!in) { fprintf(stderr, "Warning: cannot open seed %s\n", path.c_str()); continue; }
        std::vector<uint32_t> bits(words, 0);
        int cnt = 0;
        std::string line;
        while (std::getline(in, line)) {
            std::istringstream ls(line);
            int c, idx = 0, got = 0;
            while (ls >> c && got < d) {
                idx = idx * 7 + ((c % 7 + 7) % 7);
                got++;
            }
            if (got == d && idx >= 0 && idx < N_d) {
                bits[idx >> 5] |= (1U << (idx & 31));
                cnt++;
            }
        }
        if (cnt > 0) {
            printf("Loaded txt seed %s (%d vertices)\n", path.c_str(), cnt);
            out.push_back(std::move(bits));
        }
    }
}

int main(int argc, char** argv) {
    int d = 6;
    int num_blocks = 1024;
    int epochs = 25;
    int steps = 12000;
    float lam1 = 1.0f, lam2 = 0.05f;
    float T_hi = 1.5f, T_lo = 0.08f;
    int lns_period = 1500, lns_drop = 18;
    float polish_frac = 0.35f;
    uint64_t seed_base = 2102301ULL;
    std::string out_file = "";
    std::string seed_paths = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--d" && i + 1 < argc) d = atoi(argv[++i]);
        else if (a == "--blocks" && i + 1 < argc) num_blocks = atoi(argv[++i]);
        else if (a == "--epochs" && i + 1 < argc) epochs = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--lam1" && i + 1 < argc) lam1 = (float)atof(argv[++i]);
        else if (a == "--lam2" && i + 1 < argc) lam2 = (float)atof(argv[++i]);
        else if (a == "--Thi" && i + 1 < argc) T_hi = (float)atof(argv[++i]);
        else if (a == "--Tlo" && i + 1 < argc) T_lo = (float)atof(argv[++i]);
        else if (a == "--lns" && i + 1 < argc) lns_period = atoi(argv[++i]);
        else if (a == "--drop" && i + 1 < argc) lns_drop = atoi(argv[++i]);
        else if (a == "--polish" && i + 1 < argc) polish_frac = (float)atof(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_base = strtoull(argv[++i], nullptr, 10);
        else if (a == "--seeds" && i + 1 < argc) seed_paths = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_file = argv[++i];
    }

    int N_d = 1, deg = 1;
    int h_pow7[8], h_pow3[8];
    h_pow7[0] = 1; h_pow3[0] = 1;
    for (int i = 0; i < d; ++i) { N_d *= 7; deg *= 3; h_pow7[i+1] = N_d; h_pow3[i+1] = deg; }
    int words = (N_d + 31) / 32;
    size_t vram_bytes = (size_t)num_blocks * (words * 8ULL + (size_t)N_d);
    printf("fourier_c7_d%d_forge | N=%d | deg=%d | blocks=%d | epochs=%d | steps=%d | lam=(%.3f,%.3f) | est_VRAM=%.1f MiB\n",
           d, N_d, deg, num_blocks, epochs, steps, lam1, lam2, vram_bytes / (1024.0 * 1024.0));
    fflush(stdout);
    if (vram_bytes > 3500ULL * 1024ULL * 1024ULL) {
        fprintf(stderr, "ABORT: VRAM exceeds 3500 MiB safety cap!\n");
        return 1;
    }

    // Build exact Wedge D Thm D2-2.1 constant tables
    float h_cos7[7], h_sin7[7];
    for (int a = 0; a < 7; ++a) {
        double ang = 2.0 * M_PI * a / 7.0;
        h_cos7[a] = (float)cos(ang);
        h_sin7[a] = (float)sin(ang);
    }
    double c = cos(M_PI / 7.0);
    double g1 = 2.0 * c - 1.0;
    double g2 = 1.0 / (2.0 * c + 1.0);

    int h_is2[MAX_TOTAL_MODES], h_mi[MAX_TOTAL_MODES], h_mj[MAX_TOTAL_MODES], h_ki[MAX_TOTAL_MODES], h_kj[MAX_TOTAL_MODES];
    float h_wt[MAX_TOTAL_MODES];
    int nm = 0;
    // Weight-1 modes: e_j, 2 e_j
    for (int j = 0; j < d; ++j) {
        h_is2[nm] = 0; h_mi[nm] = j; h_mj[nm] = 0; h_ki[nm] = 1; h_kj[nm] = 0; h_wt[nm] = (float)(2.0 * g1); nm++;
        h_is2[nm] = 0; h_mi[nm] = j; h_mj[nm] = 0; h_ki[nm] = 2; h_kj[nm] = 0; h_wt[nm] = (float)(2.0 * g2); nm++;
    }
    // Weight-2 modes: (1,+-1), (1,+-2), (2,+-1), (2,+-2)
    const int kpairs[8][2] = {{1,1},{1,6},{1,2},{1,5},{2,1},{2,6},{2,2},{2,5}};
    const double kwt[8] = {
        2.0*g1*g1, 2.0*g1*g1,
        2.0*g1*g2, 2.0*g1*g2, 2.0*g1*g2, 2.0*g1*g2,
        2.0*g2*g2, 2.0*g2*g2
    };
    for (int i = 0; i < d; ++i) {
        for (int j = i + 1; j < d; ++j) {
            for (int q = 0; q < 8; ++q) {
                h_is2[nm] = 1; h_mi[nm] = i; h_mj[nm] = j;
                h_ki[nm] = kpairs[q][0]; h_kj[nm] = kpairs[q][1];
                h_wt[nm] = (float)kwt[q];
                nm++;
            }
        }
    }
    printf("Loaded %d exact Fourier modes (g1=%.6f, g2=%.6f)\n", nm, g1, g2);

    CHECK_CUDA(cudaMemcpyToSymbol(c_cos7, h_cos7, sizeof(h_cos7)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_sin7, h_sin7, sizeof(h_sin7)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_pow7, h_pow7, sizeof(h_pow7)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_pow3, h_pow3, sizeof(h_pow3)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_m_is2, h_is2, nm * sizeof(int)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_m_i, h_mi, nm * sizeof(int)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_m_j, h_mj, nm * sizeof(int)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_m_ki, h_ki, nm * sizeof(int)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_m_kj, h_kj, nm * sizeof(int)));
    CHECK_CUDA(cudaMemcpyToSymbol(c_m_wt, h_wt, nm * sizeof(float)));

    uint32_t *d_bits = nullptr, *d_best_bits = nullptr;
    uint8_t *d_conf = nullptr;
    int *d_best_sz = nullptr, *d_cur_sz = nullptr;
    float *d_best_d1 = nullptr, *d_best_d2 = nullptr, *d_cur_d1 = nullptr, *d_cur_d2 = nullptr;
    uint64_t *d_rng = nullptr;

    CHECK_CUDA(cudaMalloc(&d_bits, (size_t)num_blocks * words * sizeof(uint32_t)));
    CHECK_CUDA(cudaMalloc(&d_best_bits, (size_t)num_blocks * words * sizeof(uint32_t)));
    CHECK_CUDA(cudaMalloc(&d_conf, (size_t)num_blocks * N_d * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, (size_t)num_blocks * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_cur_sz, (size_t)num_blocks * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_d1, (size_t)num_blocks * sizeof(float)));
    CHECK_CUDA(cudaMalloc(&d_best_d2, (size_t)num_blocks * sizeof(float)));
    CHECK_CUDA(cudaMalloc(&d_cur_d1, (size_t)num_blocks * sizeof(float)));
    CHECK_CUDA(cudaMalloc(&d_cur_d2, (size_t)num_blocks * sizeof(float)));
    CHECK_CUDA(cudaMalloc(&d_rng, (size_t)num_blocks * sizeof(uint64_t)));

    std::vector<std::vector<uint32_t>> seeds;
    load_txt_seeds(seed_paths, d, N_d, seeds);
    std::vector<uint32_t> h_bits((size_t)num_blocks * words, 0);
    if (!seeds.empty()) {
        for (int b = 0; b < num_blocks; ++b) {
            if ((b & 3) != 3) { // 75% seeded from diffuse champions, 25% cold-start!
                const auto &sd = seeds[b % seeds.size()];
                memcpy(&h_bits[(size_t)b * words], sd.data(), words * sizeof(uint32_t));
            }
        }
    }
    CHECK_CUDA(cudaMemcpy(d_bits, h_bits.data(), h_bits.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_best_bits, h_bits.data(), h_bits.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemset(d_best_sz, 0, (size_t)num_blocks * sizeof(int)));

    std::vector<uint64_t> h_rng(num_blocks);
    for (int b = 0; b < num_blocks; ++b) h_rng[b] = seed_base + (uint64_t)b * 0x9E3779B97F4A7C15ULL + 777777ULL;
    CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), num_blocks * sizeof(uint64_t), cudaMemcpyHostToDevice));

    std::vector<int> h_best_sz(num_blocks), h_cur_sz(num_blocks);
    std::vector<float> h_best_d1(num_blocks), h_best_d2(num_blocks), h_cur_d1(num_blocks), h_cur_d2(num_blocks);
    int global_best = 0;

    for (int ep = 0; ep < epochs; ++ep) {
        fourier_epoch_kernel<<<num_blocks, THREADS>>>(
            d, N_d, deg, nm,
            d_bits, d_conf, d_best_bits,
            d_best_sz, d_best_d1, d_best_d2,
            d_cur_sz, d_cur_d1, d_cur_d2,
            d_rng, steps, lam1, lam2, T_hi, T_lo, lns_period, lns_drop, polish_frac
        );
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, num_blocks * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_d1.data(), d_best_d1, num_blocks * sizeof(float), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_d2.data(), d_best_d2, num_blocks * sizeof(float), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_cur_sz.data(), d_cur_sz, num_blocks * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_cur_d1.data(), d_cur_d1, num_blocks * sizeof(float), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_cur_d2.data(), d_cur_d2, num_blocks * sizeof(float), cudaMemcpyDeviceToHost));

        int best_b = 0, best_diffuse_b = -1;
        float sum_d1 = 0, sum_d2 = 0;
        for (int b = 0; b < num_blocks; ++b) {
            if (h_best_sz[b] > h_best_sz[best_b]) best_b = b;
            // Track best genuinely non-product diffuse crystal (Delta1 < 5.0)
            if (h_best_d1[b] < 5.0f && (best_diffuse_b < 0 || h_best_sz[b] > h_best_sz[best_diffuse_b])) {
                best_diffuse_b = b;
            }
            sum_d1 += h_cur_d1[b]; sum_d2 += h_cur_d2[b];
        }
        printf("ep %02d/%02d | best=%d (D1=%.2f, D2=%.2f) | best_diffuse(D1<5)=%d (D1=%.2f, D2=%.2f) | mean_D=(%.2f, %.2f)\n",
               ep + 1, epochs, h_best_sz[best_b], h_best_d1[best_b], h_best_d2[best_b],
               best_diffuse_b >= 0 ? h_best_sz[best_diffuse_b] : 0,
               best_diffuse_b >= 0 ? h_best_d1[best_diffuse_b] : -1.0f,
               best_diffuse_b >= 0 ? h_best_d2[best_diffuse_b] : -1.0f,
               sum_d1 / num_blocks, sum_d2 / num_blocks);
        fflush(stdout);

        if (h_best_sz[best_b] > global_best) {
            std::vector<uint32_t> cand(words);
            CHECK_CUDA(cudaMemcpy(cand.data(), d_best_bits + (size_t)best_b * words, words * sizeof(uint32_t), cudaMemcpyDeviceToHost));
            std::vector<std::vector<int>> verts;
            if (!host_verify_c7(cand, d, N_d, verts)) {
                fprintf(stderr, "ERROR: Host verification failed on block %d!\n", best_b);
            } else {
                global_best = h_best_sz[best_b];
                if (!out_file.empty()) {
                    save_c7_json(out_file, d, global_best, h_best_d1[best_b], h_best_d2[best_b], verts);
                }
            }
        }

        // Island migration: refresh bottom 20% from top 16 diffuse + overall elites
        if (ep + 1 < epochs) {
            std::vector<int> order(num_blocks);
            for (int b = 0; b < num_blocks; ++b) order[b] = b;
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                float sa = (float)h_best_sz[a] - 0.15f * h_best_d1[a];
                float sb = (float)h_best_sz[b] - 0.15f * h_best_d1[b];
                return sa > sb;
            });
            int n_mig = num_blocks / 5;
            for (int k = 0; k < n_mig; ++k) {
                int dst = order[num_blocks - 1 - k];
                int src = order[k % 16];
                CHECK_CUDA(cudaMemcpy(d_bits + (size_t)dst * words, d_best_bits + (size_t)src * words,
                                      words * sizeof(uint32_t), cudaMemcpyDeviceToDevice));
            }
        }
    }

    printf("DONE | global_best=%d\n", global_best);
    cudaFree(d_bits); cudaFree(d_best_bits); cudaFree(d_conf);
    cudaFree(d_best_sz); cudaFree(d_cur_sz); cudaFree(d_best_d1); cudaFree(d_best_d2);
    cudaFree(d_cur_d1); cudaFree(d_cur_d2); cudaFree(d_rng);
    return 0;
}
