// Stage 16 Cycle 1 — Wedge 3: RTX 4090 Bit-Sliced XOR+POPCOUNT (mod Z/256Z) Brick Forge
//
// Unified CUDA engine supporting:
//   1. --self-check : Exact GPU == CPU verification for bit-sliced XOR+POPCOUNT (exact & mod Z/256Z),
//                     closed-neighborhood cnt/bxor/free_bits, slice counts, and 0-edge guarantees across d=5,6,7.
//   2. --mode polish --dim 6|7 : Multi-neighborhood polisher for C_7^6 (117,649) and C_7^7 (823,543):
//                     - O(1) bxor[v] unique-blocker (1,2)-swap & (1,k)-cascade,
//                     - k<=6 multi-blocker ruin-and-refill,
//                     - Periodic twisted torus-coset / 2D-slab ruin-and-recreate,
//                     - Objective |I| + lam * non_periodic_score + mu * shared_port_score.
//   3. --mode forge5 : Joint (I0, I1, X) non-baseR5 5D brick forge (16,807 verts) with H_705 repulsion,
//                     simultaneous shared-B co-moves, O(1) bxor (1,2)-swaps, and Wave 26/27 tower scoring.
//
// Build strictly with local scratch TMPDIR (zero /tmp!):
//   mkdir -p /home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/_nvcc_tmp
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/_nvcc_tmp nvcc -O3 -arch=sm_89 -std=c++17 c1_brick_forge.cu -o c1_brick_forge

#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <set>
#include <string>
#include <vector>

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA err %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

__device__ __host__ __forceinline__ uint64_t xorshift64_u(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

// ============================================================================
// Host / Device Offset & Spectral Plane Construction
// ============================================================================
template <int D>
void build_offsets_host(std::vector<uint8_t> &offs, int &deg) {
    deg = 1;
    for (int i = 0; i < D; ++i) deg *= 3;
    offs.resize((size_t)deg * D);
    for (int k = 0; k < deg; ++k) {
        int tmp = k;
        for (int i = D - 1; i >= 0; --i) {
            int d = (tmp % 3) - 1;  // -1, 0, +1
            tmp /= 3;
            offs[(size_t)k * D + i] = (uint8_t)((d + 7) % 7);  // {6, 0, 1}
        }
    }
}

template <int D, int NV, int WORDS>
__global__ void build_64_spectral_planes_kernel(
    uint64_t * __restrict__ h_pos,
    uint64_t * __restrict__ h_neg,
    uint64_t salt
) {
    int m = blockIdx.y;
    int w = blockIdx.x * blockDim.x + threadIdx.x;
    if (m >= 64 || w >= WORDS) return;

    uint64_t rng = salt ^ ((uint64_t)(m + 1) * 0x9e3779b97f4a7c15ULL);
    float sgn[D], ph[D], biv[D][D];
    for (int i = 0; i < D; ++i) {
        sgn[i] = (xorshift64_u(rng) & 1ULL) ? 1.0f : -1.0f;
        ph[i] = (float)(xorshift64_u(rng) & 0xFFFFULL) * (6.28318530718f / 65536.0f);
        for (int j = 0; j < D; ++j) biv[i][j] = 0.0f;
    }
    for (int i = 0; i < D; ++i) {
        for (int j = i + 1; j < D; ++j) {
            float g = ((float)(int32_t)(xorshift64_u(rng) & 0xFFFFULL) / 32768.0f) - 1.0f;
            biv[i][j] = g;
            biv[j][i] = -g;
        }
    }
    int mode = (m < 48) ? (m & 1) : 2;  // 0..1: ±3 Hoffman + Cl(0,6); 2: multi-coset anti-slab waves
    int axA = (int)(xorshift64_u(rng) % D);
    int axB = (axA + 1 + (int)(xorshift64_u(rng) % (D - 1))) % D;
    int axC = (axB + 1 + (int)(xorshift64_u(rng) % (D - 1))) % D;
    float dead = (mode == 2) ? 0.55f : 0.75f;

    int base = w * 64;
    int lim = (base + 64 <= NV) ? 64 : (NV - base);
    uint64_t wp = 0ULL, wn = 0ULL;
    const float k2pi7 = 0.8975979010256552f;
    for (int b = 0; b < lim; ++b) {
        int tmp = base + b;
        int c[D];
        for (int i = D - 1; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
        float val = 0.0f;
        if (mode < 2) {
            float cs[D], sn[D];
            for (int i = 0; i < D; ++i) {
                float ang = k2pi7 * 3.0f * (float)c[i] + (mode ? ph[i] : 0.0f);
                cs[i] = cosf(ang);
                sn[i] = sinf(ang);
                val += sgn[i] * cs[i];
            }
            for (int i = 0; i < D; ++i)
                for (int j = i + 1; j < D; ++j)
                    val += 0.45f * biv[i][j] * (sn[i] * cs[j] - cs[i] * sn[j]);
            val /= sqrtf((float)D);
        } else {
            // Non-periodic multi-coordinate coset wave penalizing 1D/2D slab alignment
            float a1 = k2pi7 * (float)((3 * c[axA] + 3 * c[axB]) % 7) + ph[0];
            float a2 = k2pi7 * (float)((3 * c[axA] - 3 * c[axB] + 21) % 7) + ph[1];
            float a3 = k2pi7 * (float)((3 * c[axA] + 2 * c[axB] + 6 * c[axC]) % 7) + ph[2];
            val = 0.6f * (cosf(a1) + cosf(a2) + cosf(a3));
        }
        if (val > dead) wp |= (1ULL << b);
        else if (val < -dead) wn |= (1ULL << b);
    }
    h_pos[(size_t)m * WORDS + w] = wp;
    h_neg[(size_t)m * WORDS + w] = wn;
}

__global__ void ternary_xpop_mod256_kernel(
    const uint64_t * __restrict__ bits,
    const uint64_t * __restrict__ base0,
    const uint64_t * __restrict__ h_pos,
    const uint64_t * __restrict__ h_neg,
    int32_t * __restrict__ out_exact,
    uint8_t * __restrict__ out_mod256,
    int WORDS,
    int R
) {
    int r = blockIdx.x;
    if (r >= R) return;
    int tid = threadIdx.x;
    int wid = tid >> 5;
    int lane = tid & 31;
    const uint64_t *rb = bits + (size_t)r * WORDS;

    for (int m = wid; m < 64; m += 4) {
        const uint64_t *hp = h_pos + (size_t)m * WORDS;
        const uint64_t *hn = h_neg + (size_t)m * WORDS;
        int acc = 0;
        for (int w = lane; w < WORDS; w += 32) {
            uint64_t a = rb[w];
            uint64_t bv = base0 ? base0[w] : 0ULL;
            uint64_t tp = a & ~bv;
            uint64_t tn = bv & ~a;
            acc += __popcll((tp & hp[w]) | (tn & hn[w])) - __popcll((tp & hn[w]) | (tn & hp[w]));
        }
        for (int off = 16; off > 0; off >>= 1) acc += __shfl_down_sync(0xffffffffu, acc, off);
        if (lane == 0) {
            out_exact[(size_t)r * 64 + m] = acc;
            out_mod256[(size_t)r * 64 + m] = (uint8_t)(acc & 0xFF);
        }
    }
}

// ============================================================================
// Engine A: Polisher Kernel for C_7^6 (NV=117649) and C_7^7 (NV=823543)
// Features: O(1) bxor (1,2)-swap, k<=6 ruin-and-refill, twisted coset kick,
//           exact slice variance + bit-sliced XOR+POPCOUNT + port score.
// ============================================================================
template <int D, int NV, int WORDS, int DEG>
__global__ void polish_kernel(
    const uint8_t * __restrict__ d_offs,
    const uint64_t * __restrict__ d_base0,
    const uint64_t * __restrict__ d_hpos,
    const uint64_t * __restrict__ d_hneg,
    uint64_t *g_bits,
    uint64_t *g_free,
    uint8_t *g_cnt,
    int *g_card,
    int *g_cnt1,
    uint64_t *g_rng,
    const double * __restrict__ d_temp,
    const double * __restrict__ d_lam,
    const double * __restrict__ d_mu,
    int *g_best_card,
    double *g_best_iso_score,
    int *g_best_iso_card,
    uint64_t *g_best_bits,
    uint64_t *g_best_iso_bits,
    int iters,
    int R,
    int allow_kicks
) {
    int r = blockIdx.x;
    if (r >= R) return;
    int tid = threadIdx.x;
    int nthr = blockDim.x;
    int lane = tid & 31;
    int wid = tid >> 5;
    int nwarps = nthr >> 5;

    uint64_t *bits = g_bits + (size_t)r * WORDS;
    uint64_t *freeb = g_free + (size_t)r * WORDS;
    uint8_t *cnt = g_cnt + (size_t)r * NV;

    __shared__ uint64_t s_rng;
    __shared__ double s_temp, s_lam, s_mu, s_cur_obj, s_best_iso_sc, s_old_obj;
    __shared__ int s_card, s_best_c, s_best_iso_c, s_cnt1, s_old_card;
    __shared__ int s_slice[D][7];
    __shared__ int s_best_tmpl, s_spec_res;
    __shared__ int s_move_type, s_sv, s_blk_v, s_nblk, s_blk[16], s_in_sv;
    __shared__ int s_freed_n, s_freed[512];
    __shared__ int s_undo_n, s_undo_v[128], s_undo_op[128];
    __shared__ int s_accept, s_save_card, s_save_iso, s_abort, s_rot;
    __shared__ int s_warp_acc[4];
    __shared__ uint8_t s_c0[D];
    __shared__ int s_kick_ax1, s_kick_ax2, s_kick_a, s_kick_b, s_kick_c0;
    __shared__ int s_kick_shift, s_kick_drift, s_drift_mode;
    __shared__ int s_ruin_n, s_ruin_list[2048];

    if (tid == 0) {
        s_rng = g_rng[r];
        s_temp = d_temp[r];
        s_lam = d_lam[r];
        s_mu = d_mu[r];
        s_card = g_card[r];
        s_cnt1 = g_cnt1[r];
        s_best_c = g_best_card[r];
        s_best_iso_c = g_best_iso_card[r];
        s_best_iso_sc = g_best_iso_score[r];
        s_best_tmpl = (int)(xorshift64_u(s_rng) & 63ULL);
        s_spec_res = 0;
        for (int i = 0; i < D; ++i)
            for (int c = 0; c < 7; ++c) s_slice[i][c] = 0;
    }
    __syncthreads();

    // Initialize exact slice counts from bits
    for (int w = tid; w < WORDS; w += nthr) {
        uint64_t m = bits[w];
        int base = w * 64;
        while (m) {
            int b = __ffsll(m) - 1;
            int v = base + b;
            int tmp = v;
            for (int i = D - 1; i >= 0; --i) {
                atomicAdd(&s_slice[i][tmp % 7], 1);
                tmp /= 7;
            }
            m &= (m - 1);
        }
    }
    __syncthreads();

    int pow7[D];
    pow7[D - 1] = 1;
    for (int i = D - 2; i >= 0; --i) pow7[i] = pow7[i + 1] * 7;

    auto compute_obj = [&](double &non_per_out, double &port_out) -> double {
        double mean = (double)s_card / 7.0;
        double var = 0.0;
        for (int i = 0; i < D; ++i) {
            for (int c = 0; c < 7; ++c) {
                double df = (double)s_slice[i][c] - mean;
                var += df * df;
            }
        }
        non_per_out = -var / (double)(D * (s_card + 1));
        int boundary1 = s_cnt1 - s_card;
        if (boundary1 < 0) boundary1 = 0;
        port_out = (double)boundary1 / (double)(NV - s_card + 1) * 100.0;
        return (double)s_card + s_lam * non_per_out + s_mu * port_out + 0.015 * s_lam * (double)s_spec_res;
    };

    if (tid == 0) {
        double np0, pt0;
        s_cur_obj = compute_obj(np0, pt0);
    }
    __syncthreads();

    auto toggle_v = [&](int v, int delta, bool record, bool collect_freed, bool quiet_check) {
        __syncthreads();
        if (tid == 0) {
            s_abort = 0;
            bool was = ((bits[v >> 6] >> (v & 63)) & 1ULL) != 0ULL;
            bool bad = (delta > 0 && (was || cnt[v] != 0)) || (delta < 0 && !was);
            if (bad) {
                if (!quiet_check) {
                    printf("GUARD toggle_v r=%d v=%d delta=%d was=%d cnt=%d card=%d\n", r, v, delta, (int)was, (int)cnt[v], s_card);
                }
                s_abort = 1;
            } else {
                if (delta > 0) {
                    bits[v >> 6] |= (1ULL << (v & 63));
                    freeb[v >> 6] &= ~(1ULL << (v & 63));
                    s_card++;
                } else {
                    bits[v >> 6] &= ~(1ULL << (v & 63));
                    if (cnt[v] == 0) freeb[v >> 6] |= (1ULL << (v & 63));
                    s_card--;
                }
                if (record && s_undo_n < 128) {
                    s_undo_v[s_undo_n] = v;
                    s_undo_op[s_undo_n] = (delta > 0) ? 1 : 0;
                    s_undo_n++;
                }
                int tmp = v;
                for (int i = D - 1; i >= 0; --i) {
                    int dig = tmp % 7;
                    s_c0[i] = (uint8_t)dig;
                    s_slice[i][dig] += delta;
                    tmp /= 7;
                }
            }
        }
        __syncthreads();
        if (!s_abort) {
            int local_dc1 = 0;
            for (int k = tid; k < DEG; k += nthr) {
                int nid = 0;
                const uint8_t *ok = d_offs + (size_t)k * D;
                #pragma unroll
                for (int i = 0; i < D; ++i) {
                    int s = (int)s_c0[i] + (int)ok[i];
                    if (s >= 7) s -= 7;
                    nid += s * pow7[i];
                }
                uint8_t ov = cnt[nid];
                uint8_t nv = (uint8_t)((int)ov + delta);
                cnt[nid] = nv;
                local_dc1 += ((nv == 1) ? 1 : 0) - ((ov == 1) ? 1 : 0);
                if (ov == 0 && nv > 0) {
                    atomicAnd((unsigned long long *)&freeb[nid >> 6], ~(1ULL << (nid & 63)));
                } else if (ov > 0 && nv == 0) {
                    atomicOr((unsigned long long *)&freeb[nid >> 6], (1ULL << (nid & 63)));
                    if (collect_freed) {
                        int fi = atomicAdd(&s_freed_n, 1);
                        if (fi < 512) s_freed[fi] = nid;
                    }
                }
            }
            for (int off = 16; off > 0; off >>= 1) local_dc1 += __shfl_down_sync(0xffffffffu, local_dc1, off);
            if (lane == 0 && local_dc1 != 0) atomicAdd(&s_cnt1, local_dc1);
        }
        __syncthreads();
    };

    for (int it = 0; it < iters; ++it) {
        // Periodic Bit-Sliced Ternary XOR+POPCOUNT mod Z/256Z Evaluation (every 120 steps)
        if ((it % 120) == 0) {
            int best_f = -1, best_m = 0;
            for (int m = 0; m < 64; ++m) {
                const uint64_t *hp = d_hpos + (size_t)m * WORDS;
                const uint64_t *hn = d_hneg + (size_t)m * WORDS;
                int acc = 0;
                for (int w = tid; w < WORDS; w += nthr) {
                    uint64_t a = bits[w], bv = d_base0[w];
                    uint64_t tp = a & ~bv, tn = bv & ~a;
                    acc += __popcll((tp & hp[w]) | (tn & hn[w])) - __popcll((tp & hn[w]) | (tn & hp[w]));
                }
                for (int off = 16; off > 0; off >>= 1) acc += __shfl_down_sync(0xffffffffu, acc, off);
                if (lane == 0) s_warp_acc[wid] = acc;
                __syncthreads();
                if (tid == 0) {
                    int tot = 0;
                    for (int w = 0; w < nwarps; ++w) tot += s_warp_acc[w];
                    uint8_t z = (uint8_t)(tot & 0xFF);
                    int f = (int)((z > 128) ? (256 - z) : z);
                    if (f > best_f) { best_f = f; best_m = m; }
                }
                __syncthreads();
            }
            if (tid == 0) {
                s_best_tmpl = best_m;
                s_spec_res = best_f;
                double np0, pt0;
                s_cur_obj = compute_obj(np0, pt0);
            }
            __syncthreads();
        }

        // Mod-7 Drifting Slice-Rotation & Twisted 2D-Coset Ruin-and-Recreate Kick
        if (allow_kicks && (it > 0) && (it % 400 == 0) && (allow_kicks == 2 || (r & 7) >= 2)) {
            if (tid == 0) {
                uint64_t z = xorshift64_u(s_rng);
                s_drift_mode = ((it / 400) & 1);
                s_kick_ax1 = (int)(z % D);
                s_kick_ax2 = (s_kick_ax1 + 1 + (int)((z >> 8) % (D - 1))) % D;
                if (s_drift_mode == 0) {
                    s_kick_a = 1;
                    s_kick_b = 0;  // Mod-7 1D slab ruin -> drifted non-Period-2 copy!
                    s_kick_shift = 2 + (int)((z >> 16) % 4);  // +2,+3,+4,+5 mod 7 (avoids ov2)
                    s_kick_drift = 1 + (int)((z >> 24) % 6);  // nonzero drift along ax2
                } else {
                    s_kick_a = 1 + (int)((z >> 16) % 6);
                    s_kick_b = 1 + (int)((z >> 24) % 6);  // twisted 2D coset
                    s_kick_shift = 0;
                    s_kick_drift = 0;
                }
                s_kick_c0 = (int)((z >> 32) % 7);
                s_ruin_n = 0;
            }
            __syncthreads();

            for (int w = tid; w < WORDS; w += nthr) {
                uint64_t m = bits[w];
                int base = w * 64;
                while (m) {
                    int b = __ffsll(m) - 1;
                    int v = base + b;
                    int tmp = v, c1 = 0, c2 = 0;
                    for (int i = D - 1; i >= 0; --i) {
                        int dig = tmp % 7;
                        if (i == s_kick_ax1) c1 = dig;
                        if (i == s_kick_ax2) c2 = dig;
                        tmp /= 7;
                    }
                    int val = (s_kick_a * c1 + s_kick_b * c2) % 7;
                    int diff = (val - s_kick_c0 + 7) % 7;
                    if (diff < 2) {  // ~2/7 band ruin
                        int idx = atomicAdd(&s_ruin_n, 1);
                        if (idx < 2048) s_ruin_list[idx] = v;
                    }
                    m &= (m - 1);
                }
            }
            __syncthreads();

            int rn = (s_ruin_n < 2048) ? s_ruin_n : 2048;
            for (int i = 0; i < rn; ++i) {
                toggle_v(s_ruin_list[i], -1, false, false, true);
            }

            // Guided c == 0 greedy refill: Pass 0 (drifted mod-7 slice copy), Pass 1 (spectral crest), Pass 2 (freeb)
            __shared__ int s_sw;
            if (tid == 0) s_sw = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS);
            __syncthreads();
            const uint64_t *hp = d_hpos + (size_t)s_best_tmpl * WORDS;
            int p_start = (s_drift_mode == 0) ? 0 : 1;
            for (int pass = p_start; pass < 3; ++pass) {
                for (int off_w = 0; off_w < WORDS; ++off_w) {
                    int wi = s_sw + off_w;
                    if (wi >= WORDS) wi -= WORDS;
                    while (true) {
                        if (tid == 0) {
                            uint64_t cur_fw = freeb[wi] & ~bits[wi];
                            if (pass == 1) cur_fw &= hp[wi];
                            if (wi == WORDS - 1) {
                                int rem_b = NV - 64 * (WORDS - 1);
                                if (rem_b < 64) cur_fw &= ((1ULL << rem_b) - 1ULL);
                            }
                            if (pass == 0) {
                                uint64_t matched = 0ULL;
                                uint64_t tm = cur_fw;
                                int base = wi * 64;
                                while (tm) {
                                    int b = __ffsll(tm) - 1;
                                    int u = base + b;
                                    int c[D], tmp = u;
                                    for (int i = D - 1; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
                                    if (((c[s_kick_ax1] - s_kick_c0 + 7) % 7) < 2) {
                                        c[s_kick_ax1] = (c[s_kick_ax1] + s_kick_shift) % 7;
                                        c[s_kick_ax2] = (c[s_kick_ax2] + s_kick_drift) % 7;
                                        int v_src = 0;
                                        for (int i = 0; i < D; ++i) v_src += c[i] * pow7[i];
                                        if ((bits[v_src >> 6] >> (v_src & 63)) & 1ULL) matched |= (1ULL << b);
                                    }
                                    tm &= (tm - 1);
                                }
                                cur_fw = matched;
                            }
                            s_sv = cur_fw ? (wi * 64 + __ffsll(cur_fw) - 1) : -1;
                        }
                        __syncthreads();
                        if (s_sv < 0) break;
                        toggle_v(s_sv, +1, false, false, false);
                    }
                    __syncthreads();
                }
            }
            if (tid == 0) {
                double np0, pt0;
                s_cur_obj = compute_obj(np0, pt0);
                s_save_card = 0;
                s_save_iso = 0;
                if (s_card > s_best_c) {
                    s_best_c = s_card;
                    s_save_card = 1;
                }
                double np_norm = np0 * (1000.0 / (double)(s_card + 1));
                double iso_sc = (double)s_card + 2.5 * np_norm + 0.25 * pt0;
                if (np_norm > -2.5 && iso_sc > s_best_iso_sc) {
                    s_best_iso_sc = iso_sc;
                    s_best_iso_c = s_card;
                    s_save_iso = 1;
                }
            }
            __syncthreads();
            if (s_save_card) {
                uint64_t *bdest = g_best_bits + (size_t)r * WORDS;
                for (int w = tid; w < WORDS; w += nthr) bdest[w] = bits[w];
            }
            if (s_save_iso) {
                uint64_t *idest = g_best_iso_bits + (size_t)r * WORDS;
                for (int w = tid; w < WORDS; w += nthr) idest[w] = bits[w];
            }
            __syncthreads();
        }

        // Choose move: 50% fast O(1) bxor (1,2)-swap/cascade, 50% multi-blocker k<=6 ruin-and-refill
        if (tid == 0) {
            s_freed_n = 0;
            s_undo_n = 0;
            s_nblk = 0;
            s_accept = 0;
            s_save_card = 0;
            s_save_iso = 0;
            uint64_t rv = xorshift64_u(s_rng);
            int mv = ((rv & 1ULL) == 0ULL) ? 0 : 1;
            int found_u = -1;
            if (mv == 0) {
                // Probe up to 32 random candidates for cnt[u] == 1 (1-blocker!)
                for (int tr = 0; tr < 32; ++tr) {
                    int cu = (int)(xorshift64_u(s_rng) % (uint64_t)NV);
                    if (cnt[cu] == 1 && !((bits[cu >> 6] >> (cu & 63)) & 1ULL)) {
                        found_u = cu;
                        break;
                    }
                }
                if (found_u >= 0) {
                    s_move_type = 0;
                    s_sv = found_u;
                    int tmp = found_u;
                    for (int i = D - 1; i >= 0; --i) { s_c0[i] = (uint8_t)(tmp % 7); tmp /= 7; }
                } else {
                    mv = 1;
                }
            }
            if (mv == 1) {
                s_move_type = 1;
                int sv = (int)(xorshift64_u(s_rng) % (uint64_t)NV);
                if ((xorshift64_u(s_rng) & 3ULL) == 0ULL) {
                    const uint64_t *hp = d_hpos + (size_t)s_best_tmpl * WORDS;
                    for (int tr = 0; tr < 6; ++tr) {
                        int wi = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS);
                        uint64_t cand = hp[wi] & ~bits[wi];
                        if (wi == WORDS - 1) cand &= ((1ULL << (NV - 64 * (WORDS - 1))) - 1ULL);
                        if (cand) { sv = wi * 64 + __ffsll(cand) - 1; break; }
                    }
                }
                s_sv = sv;
                s_in_sv = ((bits[sv >> 6] >> (sv & 63)) & 1ULL) ? 1 : 0;
                int tmp = sv;
                for (int i = D - 1; i >= 0; --i) { s_c0[i] = (uint8_t)(tmp % 7); tmp /= 7; }
            }
            s_old_obj = s_cur_obj;
            s_old_card = s_card;
        }
        __syncthreads();

        if (s_move_type == 0) {
            // Exact parallel 1-blocker finder + (1,2)-swap / cascade
            if (tid == 0) s_blk_v = -1;
            __syncthreads();
            for (int k = tid; k < DEG; k += nthr) {
                int nid = 0;
                const uint8_t *ok = d_offs + (size_t)k * D;
                #pragma unroll
                for (int i = 0; i < D; ++i) {
                    int s = (int)s_c0[i] + (int)ok[i];
                    if (s >= 7) s -= 7;
                    nid += s * pow7[i];
                }
                if ((bits[nid >> 6] >> (nid & 63)) & 1ULL) {
                    atomicExch(&s_blk_v, nid);
                }
            }
            __syncthreads();
            if (s_blk_v >= 0) {
                toggle_v(s_blk_v, -1, true, true, false);
                toggle_v(s_sv, +1, true, false, true);
                int fn = (s_freed_n < 512) ? s_freed_n : 512;
                if (fn > 1) {
                    if (tid == 0) s_rot = (int)(xorshift64_u(s_rng) % (uint64_t)fn);
                    __syncthreads();
                    int rot = s_rot;
                    for (int j = 0; j < fn && s_undo_n < 120; ++j) {
                        int idx = j + rot;
                        if (idx >= fn) idx -= fn;
                        toggle_v(s_freed[idx], +1, true, false, true);
                    }
                }
            }
        } else {
            int sv = s_sv;
            if (s_in_sv) {
                // Remove sv and optionally 1..2 nearby vertices in I to melt locally
                toggle_v(sv, -1, true, true, false);
            } else {
                // Scan neighborhood for up to 6 blockers
                for (int k = tid; k < DEG; k += nthr) {
                    int nid = 0;
                    const uint8_t *ok = d_offs + (size_t)k * D;
                    #pragma unroll
                    for (int i = 0; i < D; ++i) {
                        int s = (int)s_c0[i] + (int)ok[i];
                        if (s >= 7) s -= 7;
                        nid += s * pow7[i];
                    }
                    if ((bits[nid >> 6] >> (nid & 63)) & 1ULL) {
                        int bi = atomicAdd(&s_nblk, 1);
                        if (bi < 16) s_blk[bi] = nid;
                    }
                }
                __syncthreads();
                if (s_nblk <= 6) {
                    if (s_nblk == 0) {
                        toggle_v(sv, +1, true, false, true);
                    } else {
                        for (int b = 0; b < s_nblk; ++b) toggle_v(s_blk[b], -1, true, true, false);
                        toggle_v(sv, +1, true, false, true);
                    }
                }
            }
            if (s_undo_n > 0) {
                // Refill from s_freed
                int fn = (s_freed_n < 512) ? s_freed_n : 512;
                for (int j = 0; j < fn && s_undo_n < 120; ++j) {
                    toggle_v(s_freed[j], +1, true, false, true);
                }
                // Also probe 2 random freeb words
                for (int wp = 0; wp < 2 && s_undo_n < 120; ++wp) {
                    if (tid == 0) s_blk[0] = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS);
                    __syncthreads();
                    int wi = s_blk[0];
                    for (int tr = 0; tr < 8 && s_undo_n < 120; ++tr) {
                        if (tid == 0) {
                            uint64_t fw = freeb[wi] & ~bits[wi];
                            if (wi == WORDS - 1) fw &= ((1ULL << (NV - 64 * (WORDS - 1))) - 1ULL);
                            s_blk[1] = fw ? (wi * 64 + __ffsll(fw) - 1) : -1;
                        }
                        __syncthreads();
                        if (s_blk[1] < 0) break;
                        toggle_v(s_blk[1], +1, true, false, false);
                    }
                    __syncthreads();
                }
            }
        }

        if (s_undo_n > 0) {
            if (tid == 0) {
                double np_new, pt_new;
                double new_obj = compute_obj(np_new, pt_new);
                double delta = new_obj - s_old_obj;
                bool ok = (delta >= 0.0) || (s_card > s_old_card && s_lam == 0.0);
                if (!ok) {
                    double u01 = (double)(xorshift64_u(s_rng) >> 11) * (1.0 / 9007199254740992.0);
                    double ex = delta / s_temp;
                    if (ex > -30.0 && u01 < exp(ex)) ok = true;
                }
                s_accept = ok ? 1 : 0;
                if (ok) {
                    s_cur_obj = new_obj;
                    if (s_card > s_best_c) {
                        s_best_c = s_card;
                        s_save_card = 1;
                    }
                    // Save isotropic high-cardinality non-periodic candidate (D/M-scaled slice variance)
                    double np_norm = np_new * (1000.0 / (double)(s_card + 1));
                    double iso_sc = (double)s_card + 2.5 * np_norm + 0.25 * pt_new;
                    if (np_norm > -2.5 && iso_sc > s_best_iso_sc) {
                        s_best_iso_sc = iso_sc;
                        s_best_iso_c = s_card;
                        s_save_iso = 1;
                    }
                }
            }
            __syncthreads();

            if (!s_accept) {
                for (int k = s_undo_n - 1; k >= 0; --k) {
                    int v = s_undo_v[k];
                    int rev = (s_undo_op[k] == 1) ? -1 : +1;
                    toggle_v(v, rev, false, false, false);
                }
            } else {
                if (s_save_card) {
                    uint64_t *bdest = g_best_bits + (size_t)r * WORDS;
                    for (int w = tid; w < WORDS; w += nthr) bdest[w] = bits[w];
                }
                if (s_save_iso) {
                    uint64_t *idest = g_best_iso_bits + (size_t)r * WORDS;
                    for (int w = tid; w < WORDS; w += nthr) idest[w] = bits[w];
                }
            }
        }
        __syncthreads();
    }

    if (tid == 0) {
        g_card[r] = s_card;
        g_cnt1[r] = s_cnt1;
        g_rng[r] = s_rng;
        g_best_card[r] = s_best_c;
        g_best_iso_card[r] = s_best_iso_c;
        g_best_iso_score[r] = s_best_iso_sc;
    }
}

// ============================================================================
// Engine B: Non-baseR5 5D Joint (I0, I1, X) High-Port Brick Forge (NV=16807)
// Enforces H_705 repulsion + joint shared-B co-moves + Wave 26/27 rate scoring
// ============================================================================
#define NV5 16807
#define DEG5 243
#define WORDS5 263

__device__ __host__ __forceinline__ void apply_s2a_dh(const double a[6], const double b[6], double out[6]) {
    out[0] = a[0]*b[0] + a[4]*b[3] + a[5]*b[2] + a[3]*b[5] + a[2]*b[4];
    out[1] = a[1]*b[1] + (a[2] + a[3]) * (b[2] + b[3]);
    out[2] = a[2]*b[1] + a[1]*b[3];
    out[3] = a[3]*b[1] + a[1]*b[2];
    out[4] = a[4]*b[1] + a[1]*b[5];
    out[5] = a[5]*b[1] + a[1]*b[4];
}

__device__ __host__ __forceinline__ void apply_hetgao_ofself_dh(const double a[6], const double b[6], double out[6]) {
    out[0] = a[0]*b[0] + a[4]*b[3] + a[5]*b[2] + a[3]*b[5] + a[2]*b[4];
    out[1] = a[1]*b[1] + a[3]*b[3] + a[2]*b[2];
    out[2] = a[2]*b[1] + (a[2] + a[1])*b[3];
    out[3] = a[3]*b[1] + (a[3] + a[1])*b[2];
    out[4] = a[4]*b[1] + a[1]*b[5];
    out[5] = a[5]*b[1] + a[1]*b[4];
}

__device__ __host__ __forceinline__ void apply_s3b_dh(const double x[6], const double y[6], const double z[6], double out[6]) {
    out[0] = x[0]*y[0]*z[0] + x[0]*y[4]*z[2] + x[1]*y[2]*z[5] + x[1]*y[3]*z[4] + x[1]*y[5]*z[3]
           + x[2]*y[0]*z[4] + x[2]*y[4]*z[1] + x[2]*y[4]*z[3] + x[3]*y[0]*z[5] + x[3]*y[5]*z[1]
           + x[3]*y[5]*z[3] + x[4]*y[1]*z[3] + x[4]*y[3]*z[1] + x[4]*y[3]*z[3] + x[5]*y[1]*z[2]
           + x[5]*y[2]*z[0] + x[5]*y[3]*z[2];
    out[1] = x[0]*y[5]*z[3] + x[1]*y[1]*z[1] + x[1]*y[5]*z[2] + x[2]*y[1]*z[4] + x[2]*y[3]*z[4]
           + x[2]*y[4]*z[1] + x[3]*y[1]*z[5] + x[3]*y[3]*z[4] + x[3]*y[4]*z[1] + x[4]*y[5]*z[3];
    out[2] = x[1]*y[0]*z[2] + x[1]*y[2]*z[1] + x[2]*y[0]*z[0] + x[2]*y[2]*z[5] + x[2]*y[4]*z[2];
    out[3] = x[1]*y[0]*z[3] + x[1]*y[3]*z[1] + x[3]*y[0]*z[0] + x[3]*y[2]*z[5] + x[3]*y[4]*z[2];
    out[4] = x[1]*y[1]*z[4] + x[1]*y[4]*z[1] + x[4]*y[1]*z[1] + x[4]*y[5]*z[5];
    out[5] = x[1]*y[1]*z[5] + x[1]*y[5]*z[1] + x[5]*y[1]*z[1] + x[5]*y[5]*z[5];
}

__device__ __host__ __forceinline__ double eval_c2_dh(const double a[6], const double b[6]) {
    const int c2[7][2] = {{0,0},{1,5},{2,4},{3,5},{4,3},{5,1},{5,2}};
    double s = 0.0;
    for (int i = 0; i < 7; ++i) s += a[c2[i][0]] * b[c2[i][1]];
    return s;
}

__device__ __host__ double eval_bpz_rate5(const double w5[6]) {
    double best = 0.0;
    for (int ori = 0; ori < 2; ++ori) {
        double r5[6], sr5[6], r10[6], r15[6], sr15[6], r20[6], r30[6], r35[6], r45[6];
        double r30h[6], r40h[6], r55h[6], r75h[6], tmp[6], sr75[6];
        if (ori == 0) for (int i = 0; i < 6; ++i) r5[i] = w5[i];
        else { r5[0]=w5[0]; r5[1]=w5[1]; r5[2]=w5[3]; r5[3]=w5[2]; r5[4]=w5[5]; r5[5]=w5[4]; }
        sr5[0]=r5[0]; sr5[1]=r5[1]; sr5[2]=r5[3]; sr5[3]=r5[2]; sr5[4]=r5[5]; sr5[5]=r5[4];
        apply_s2a_dh(sr5, r5, r10);
        apply_s2a_dh(r10, r5, r15);
        sr15[0]=r15[0]; sr15[1]=r15[1]; sr15[2]=r15[3]; sr15[3]=r15[2]; sr15[4]=r15[5]; sr15[5]=r15[4];
        apply_s2a_dh(r15, sr5, r20);
        apply_s2a_dh(r10, r20, r30);
        apply_s2a_dh(r20, r15, r35);
        apply_s2a_dh(r30, sr15, r45);

        apply_hetgao_ofself_dh(r20, r10, r30h);
        apply_hetgao_ofself_dh(r30h, r10, r40h);
        apply_hetgao_ofself_dh(r45, r10, r55h);
        apply_hetgao_ofself_dh(r45, r30, r75h);
        apply_s3b_dh(r40h, r75h, r55h, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 340.0));
        sr75[0]=r75h[0]; sr75[1]=r75h[1]; sr75[2]=r75h[3]; sr75[3]=r75h[2]; sr75[4]=r75h[5]; sr75[5]=r75h[4];
        apply_s3b_dh(r40h, sr75, r55h, tmp);
        best = fmax(best, pow(fmax(eval_c2_dh(tmp, tmp), 1.0), 1.0 / 340.0));
    }
    return best;
}

__global__ void forge5_kernel(
    const uint8_t * __restrict__ d_offs,
    const uint64_t * __restrict__ d_h705,
    uint64_t *g_b0, uint64_t *g_b1, uint64_t *g_bX,
    uint8_t *g_c0, uint8_t *g_c1, uint8_t *g_cX,
    uint8_t *g_cH, uint8_t *g_cV,
    uint32_t *g_bx0, uint32_t *g_bx1, uint32_t *g_bxX,
    uint64_t *g_rng,
    const double * __restrict__ d_temp,
    const int * __restrict__ d_h705_cap,
    double *g_best_rate,
    double *g_best_obj,
    int *g_best_counts,  // [R * 8]: B, N, A, D, H, V, F, h705_ov
    uint64_t *g_best_bits, // [R * 3 * WORDS5]
    int iters,
    int R
) {
    int r = blockIdx.x;
    if (r >= R) return;
    int lane = threadIdx.x;

    uint64_t *b0 = g_b0 + (size_t)r * WORDS5;
    uint64_t *b1 = g_b1 + (size_t)r * WORDS5;
    uint64_t *bX = g_bX + (size_t)r * WORDS5;
    uint8_t *c0 = g_c0 + (size_t)r * NV5;
    uint8_t *c1 = g_c1 + (size_t)r * NV5;
    uint8_t *cX = g_cX + (size_t)r * NV5;
    uint8_t *cH = g_cH + (size_t)r * NV5;
    uint8_t *cV = g_cV + (size_t)r * NV5;
    uint32_t *bx0 = g_bx0 + (size_t)r * NV5;
    uint32_t *bx1 = g_bx1 + (size_t)r * NV5;
    uint32_t *bxX = g_bxX + (size_t)r * NV5;

    __shared__ uint64_t s_b0[WORDS5], s_b1[WORDS5], s_bX[WORDS5];
    __shared__ uint64_t s_f0[WORDS5], s_f1[WORDS5], s_fX[WORDS5];
    __shared__ uint64_t s_rng;
    __shared__ double s_temp, s_cur_obj, s_best_r, s_best_obj;
    __shared__ int s_cap, s_best_c[8];
    __shared__ int s_undo_n, s_undo_tp[64], s_undo_v[64];
    __shared__ int s_mv, s_sv, s_blk_v, s_nblk, s_blk[12], s_accept, s_save;
    __shared__ uint8_t s_c0[5];

    const int pow7[5] = {2401, 343, 49, 7, 1};

    for (int w = lane; w < WORDS5; w += 32) {
        s_b0[w] = b0[w]; s_b1[w] = b1[w]; s_bX[w] = bX[w];
        uint64_t f0 = 0, f1 = 0, fX = 0;
        int base = w * 64;
        for (int b = 0; b < 64 && base + b < NV5; ++b) {
            int idx = base + b;
            if (c0[idx] == 0) f0 |= (1ULL << b);
            if (c1[idx] == 0) f1 |= (1ULL << b);
            if (cX[idx] == 0) fX |= (1ULL << b);
        }
        s_f0[w] = f0 & ~b0[w];
        s_f1[w] = f1 & ~b1[w];
        s_fX[w] = fX & ~bX[w];
    }
    if (lane == 0) {
        s_rng = g_rng[r];
        s_temp = d_temp[r];
        s_cap = d_h705_cap[r];
        s_best_r = g_best_rate[r];
        s_best_obj = g_best_obj[r];
        for (int k = 0; k < 8; ++k) s_best_c[k] = g_best_counts[r * 8 + k];
    }
    __syncwarp();

    auto upd_cnt = [&](uint8_t *arr, uint32_t *bx, uint64_t *sf, int v, int delta) {
        if (lane == 0) {
            int t = v;
            for (int i = 4; i >= 0; --i) { s_c0[i] = (uint8_t)(t % 7); t /= 7; }
        }
        __syncwarp();
        uint32_t xv = (uint32_t)(v + 1);
        for (int k = lane; k < DEG5; k += 32) {
            int u = 0;
            const uint8_t *ok = d_offs + k * 5;
            #pragma unroll
            for (int i = 0; i < 5; ++i) {
                int s = (int)s_c0[i] + (int)ok[i];
                if (s >= 7) s -= 7;
                u += s * pow7[i];
            }
            uint8_t ov = arr[u];
            uint8_t nv = (uint8_t)((int)ov + delta);
            arr[u] = nv;
            if (bx) bx[u] ^= xv;
            if (sf) {
                if (ov == 0 && nv > 0) atomicAnd((unsigned long long *)&sf[u >> 6], ~(1ULL << (u & 63)));
                else if (ov > 0 && nv == 0) atomicOr((unsigned long long *)&sf[u >> 6], (1ULL << (u & 63)));
            }
        }
        __syncwarp();
    };

    auto apply_tp = [&](int tp, int v, bool rec) {
        // tp: 0=+I0, 1=-I0, 2=+I1, 3=-I1, 4=+X, 5=-X
        if (lane == 0 && rec && s_undo_n < 64) {
            s_undo_tp[s_undo_n] = tp;
            s_undo_v[s_undo_n] = v;
            s_undo_n++;
        }
        int w = v >> 6;
        uint64_t m = 1ULL << (v & 63);
        bool in0 = (s_b0[w] & m) != 0ULL;
        bool in1 = (s_b1[w] & m) != 0ULL;
        __syncwarp();
        if (tp == 0) {
            if (lane == 0) { s_b0[w] |= m; s_f0[w] &= ~m; } __syncwarp();
            upd_cnt(c0, bx0, s_f0, v, +1);
            if (!in1) upd_cnt(cH, nullptr, nullptr, v, +1); else upd_cnt(cV, nullptr, nullptr, v, -1);
        } else if (tp == 1) {
            if (lane == 0) { s_b0[w] &= ~m; if (c0[v] == 0) s_f0[w] |= m; } __syncwarp();
            upd_cnt(c0, bx0, s_f0, v, -1);
            if (!in1) upd_cnt(cH, nullptr, nullptr, v, -1); else upd_cnt(cV, nullptr, nullptr, v, +1);
        } else if (tp == 2) {
            if (lane == 0) { s_b1[w] |= m; s_f1[w] &= ~m; } __syncwarp();
            upd_cnt(c1, bx1, s_f1, v, +1);
            if (!in0) upd_cnt(cV, nullptr, nullptr, v, +1); else upd_cnt(cH, nullptr, nullptr, v, -1);
        } else if (tp == 3) {
            if (lane == 0) { s_b1[w] &= ~m; if (c1[v] == 0) s_f1[w] |= m; } __syncwarp();
            upd_cnt(c1, bx1, s_f1, v, -1);
            if (!in0) upd_cnt(cV, nullptr, nullptr, v, -1); else upd_cnt(cH, nullptr, nullptr, v, +1);
        } else if (tp == 4) {
            if (lane == 0) { s_bX[w] |= m; s_fX[w] &= ~m; } __syncwarp();
            upd_cnt(cX, bxX, s_fX, v, +1);
        } else {
            if (lane == 0) { s_bX[w] &= ~m; if (cX[v] == 0) s_fX[w] |= m; } __syncwarp();
            upd_cnt(cX, bxX, s_fX, v, -1);
        }
    };

    auto eval_state = [&](double &rate_out, double &obj_out, int cnts[8]) {
        int lB=0, lH=0, lV=0, lN=0, lA=0, lD=0, lF=0, lHov=0;
        for (int w = lane; w < WORDS5; w += 32) {
            uint64_t v0 = s_b0[w], v1 = s_b1[w], vX = s_bX[w], hv_m = d_h705[w];
            lB += __popcll(v0 & v1);
            lH += __popcll(v0 & ~v1);
            lV += __popcll(v1 & ~v0);
            lHov += __popcll((v0 | v1) & hv_m);
            uint64_t rem = vX;
            int base = w * 64;
            while (rem) {
                int b = __ffsll(rem) - 1;
                int idx = base + b;
                bool hh = (cH[idx] > 0), hv = (cV[idx] > 0);
                if (hh && hv) lF++;
                else if (hv) lA++;
                else if (hh) lD++;
                else lN++;
                rem &= (rem - 1);
            }
        }
        for (int off = 16; off > 0; off >>= 1) {
            lB += __shfl_down_sync(0xffffffffu, lB, off);
            lH += __shfl_down_sync(0xffffffffu, lH, off);
            lV += __shfl_down_sync(0xffffffffu, lV, off);
            lN += __shfl_down_sync(0xffffffffu, lN, off);
            lA += __shfl_down_sync(0xffffffffu, lA, off);
            lD += __shfl_down_sync(0xffffffffu, lD, off);
            lF += __shfl_down_sync(0xffffffffu, lF, off);
            lHov += __shfl_down_sync(0xffffffffu, lHov, off);
        }
        if (lane == 0) {
            cnts[0]=lB; cnts[1]=lN; cnts[2]=lA; cnts[3]=lD;
            cnts[4]=lH; cnts[5]=lV; cnts[6]=lF; cnts[7]=lHov;
            double w5[6] = {(double)lB, (double)lN, (double)lA, (double)lD, (double)lH, (double)lV};
            rate_out = eval_bpz_rate5(w5);
            double pen_h705 = (lHov > s_cap) ? 0.05 * (double)(lHov - s_cap) : 0.0;
            double pen_hv = (lH < 4 || lV < 4) ? 200.0 * (double)(5 - min(lH, lV)) : 0.0;
            // Objective: push Tower rate + port mass (A+D) + N, strictly enforcing H>=4, V>=4, F==0, outside H_705!
            obj_out = rate_out * 1000.0
                    + 0.16 * (double)(lA + lD)
                    + 0.08 * (double)min(lA, lD)
                    + 0.03 * (double)lN
                    - 10.0 * (double)lF
                    - pen_h705 - pen_hv;
        }
        __syncwarp();
    };

    double init_r, init_o; int init_c[8];
    eval_state(init_r, init_o, init_c);
    if (lane == 0) {
        s_cur_obj = init_o;
        if (init_r > s_best_r && init_c[6] == 0 && init_c[7] <= s_cap && init_c[4] >= 4 && init_c[5] >= 4 && init_c[2] > 0 && init_c[3] > 0) {
            s_best_r = init_r;
            s_best_obj = init_o;
            for (int k = 0; k < 8; ++k) s_best_c[k] = init_c[k];
            s_save = 1;
        } else {
            s_save = 0;
        }
    }
    __syncwarp();
    if (s_save) {
        uint64_t *bd = g_best_bits + (size_t)r * 3 * WORDS5;
        for (int w = lane; w < WORDS5; w += 32) {
            bd[w] = s_b0[w];
            bd[WORDS5 + w] = s_b1[w];
            bd[2 * WORDS5 + w] = s_bX[w];
        }
    }
    __syncwarp();

    for (int it = 0; it < iters; ++it) {
        if (lane == 0) {
            s_undo_n = 0; s_nblk = 0; s_accept = 0; s_save = 0;
            uint64_t rv = xorshift64_u(s_rng);
            int rmod = (int)(rv % 10ULL);
            // 0..2: O(1) (1,2)-swap on I0/I1/X; 3..4: direct U_X sweep (prune F + port-priority refill X); 5..9: k<=4 ruin
            if (rmod < 3) {
                int ph = rmod; // 0=I0, 1=I1, 2=X
                uint8_t *carr = (ph == 0) ? c0 : ((ph == 1) ? c1 : cX);
                uint32_t *bx = (ph == 0) ? bx0 : ((ph == 1) ? bx1 : bxX);
                uint64_t *sb = (ph == 0) ? s_b0 : ((ph == 1) ? s_b1 : s_bX);
                int fu = -1;
                for (int tr = 0; tr < 24; ++tr) {
                    int cu = (int)(xorshift64_u(s_rng) % (uint64_t)NV5);
                    if (carr[cu] == 1 && !((sb[cu >> 6] >> (cu & 63)) & 1ULL) && (ph != 2 || cH[cu] == 0 || cV[cu] == 0)) {
                        fu = cu; break;
                    }
                }
                if (fu >= 0) {
                    s_mv = ph; s_sv = fu; s_blk_v = (int)(bx[fu] - 1U);
                } else {
                    s_mv = 10 + ph; s_sv = (int)(xorshift64_u(s_rng) % (uint64_t)NV5);
                }
            } else if (rmod < 5) {
                s_mv = 4; // Directed U_X sweep!
                s_sv = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS5);
            } else {
                int ph = rmod % 3;
                s_mv = 10 + ph;
                s_sv = (int)(xorshift64_u(s_rng) % (uint64_t)NV5);
            }
        }
        __syncwarp();

        double old_o = s_cur_obj;
        if (s_mv < 3) {
            int ph = s_mv;
            int tp_rem = (ph == 0) ? 1 : ((ph == 1) ? 3 : 5);
            int tp_add = (ph == 0) ? 0 : ((ph == 1) ? 2 : 4);
            uint8_t *carr = (ph == 0) ? c0 : ((ph == 1) ? c1 : cX);
            uint64_t *sb = (ph == 0) ? s_b0 : ((ph == 1) ? s_b1 : s_bX);
            uint64_t *sf = (ph == 0) ? s_f0 : ((ph == 1) ? s_f1 : s_fX);
            apply_tp(tp_rem, s_blk_v, true);
            if (carr[s_sv] == 0 && !((sb[s_sv >> 6] >> (s_sv & 63)) & 1ULL)) apply_tp(tp_add, s_sv, true);
            for (int wp = 0; wp < 6 && s_undo_n < 56; ++wp) {
                int wi = 0;
                if (lane == 0) wi = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS5);
                wi = __shfl_sync(0xffffffffu, wi, 0);
                for (int tr = 0; tr < 4 && s_undo_n < 56; ++tr) {
                    int fv = -1;
                    if (lane == 0) {
                        uint64_t fw = sf[wi] & ~sb[wi];
                        if (wi == WORDS5 - 1) fw &= ((1ULL << (NV5 - 64 * (WORDS5 - 1))) - 1ULL);
                        if (fw) fv = wi * 64 + __ffsll(fw) - 1;
                    }
                    fv = __shfl_sync(0xffffffffu, fv, 0);
                    if (fv < 0) break;
                    if (ph != 2 || cH[fv] == 0 || cV[fv] == 0) apply_tp(tp_add, fv, true);
                    else break;
                }
            }
        } else if (s_mv == 4) {
            // Directed U_X sweep: prune any X in F (cH>0 && cV>0), then fill A/D ports first, then N in U_X!
            for (int off_w = 0; off_w < WORDS5 && s_undo_n < 56; ++off_w) {
                int wi = s_sv + off_w;
                if (wi >= WORDS5) wi -= WORDS5;
                while (s_undo_n < 56) {
                    int rv_f = -1;
                    if (lane == 0) {
                        uint64_t bx = s_bX[wi];
                        while (bx) {
                            int b = __ffsll(bx) - 1;
                            int u = wi * 64 + b;
                            if (cH[u] > 0 && cV[u] > 0) { rv_f = u; break; }
                            bx &= (bx - 1);
                        }
                    }
                    rv_f = __shfl_sync(0xffffffffu, rv_f, 0);
                    if (rv_f < 0) break;
                    apply_tp(5, rv_f, true);
                }
            }
            for (int pass = 0; pass < 2 && s_undo_n < 56; ++pass) {
                for (int off_w = 0; off_w < WORDS5 && s_undo_n < 56; ++off_w) {
                    int wi = s_sv + off_w;
                    if (wi >= WORDS5) wi -= WORDS5;
                    while (s_undo_n < 56) {
                        int av = -1;
                        if (lane == 0) {
                            uint64_t fw = s_fX[wi] & ~s_bX[wi];
                            if (wi == WORDS5 - 1) fw &= ((1ULL << (NV5 - 64 * (WORDS5 - 1))) - 1ULL);
                            while (fw) {
                                int b = __ffsll(fw) - 1;
                                int u = wi * 64 + b;
                                bool hh = (cH[u] > 0), hv = (cV[u] > 0);
                                if (pass == 0 ? (hh != hv) : (!hh && !hv)) { av = u; break; }
                                fw &= (fw - 1);
                            }
                        }
                        av = __shfl_sync(0xffffffffu, av, 0);
                        if (av < 0) break;
                        apply_tp(4, av, true);
                    }
                }
            }
        } else {
            int ph = s_mv - 10;
            int tp_rem = (ph == 0) ? 1 : ((ph == 1) ? 3 : 5);
            int tp_add = (ph == 0) ? 0 : ((ph == 1) ? 2 : 4);
            uint8_t *carr = (ph == 0) ? c0 : ((ph == 1) ? c1 : cX);
            uint64_t *sb = (ph == 0) ? s_b0 : ((ph == 1) ? s_b1 : s_bX);
            uint64_t *sf = (ph == 0) ? s_f0 : ((ph == 1) ? s_f1 : s_fX);
            int sv = s_sv;
            bool in_sv = ((sb[sv >> 6] >> (sv & 63)) & 1ULL) != 0ULL;
            if (in_sv) {
                apply_tp(tp_rem, sv, true);
            } else {
                if (lane == 0) {
                    int t = sv;
                    for (int i = 4; i >= 0; --i) { s_c0[i] = (uint8_t)(t % 7); t /= 7; }
                }
                __syncwarp();
                for (int k = lane; k < DEG5; k += 32) {
                    int u = 0;
                    const uint8_t *ok = d_offs + k * 5;
                    #pragma unroll
                    for (int i = 0; i < 5; ++i) {
                        int s = (int)s_c0[i] + (int)ok[i];
                        if (s >= 7) s -= 7;
                        u += s * pow7[i];
                    }
                    if ((sb[u >> 6] >> (u & 63)) & 1ULL) {
                        int bi = atomicAdd(&s_nblk, 1);
                        if (bi < 12) s_blk[bi] = u;
                    }
                }
                __syncwarp();
                if (s_nblk <= 4) {
                    for (int b = 0; b < s_nblk; ++b) apply_tp(tp_rem, s_blk[b], true);
                    if (carr[sv] == 0 && !((sb[sv >> 6] >> (sv & 63)) & 1ULL) && (ph != 2 || cH[sv] == 0 || cV[sv] == 0)) {
                        apply_tp(tp_add, sv, true);
                    }
                }
            }
            if (s_undo_n > 0) {
                for (int wp = 0; wp < 6 && s_undo_n < 56; ++wp) {
                    int wi = 0;
                    if (lane == 0) wi = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS5);
                    wi = __shfl_sync(0xffffffffu, wi, 0);
                    for (int tr = 0; tr < 4 && s_undo_n < 56; ++tr) {
                        int fv = -1;
                        if (lane == 0) {
                            uint64_t fw = sf[wi] & ~sb[wi];
                            if (wi == WORDS5 - 1) fw &= ((1ULL << (NV5 - 64 * (WORDS5 - 1))) - 1ULL);
                            if (fw) fv = wi * 64 + __ffsll(fw) - 1;
                        }
                        fv = __shfl_sync(0xffffffffu, fv, 0);
                        if (fv < 0) break;
                        if (ph != 2 || cH[fv] == 0 || cV[fv] == 0) apply_tp(tp_add, fv, true);
                        else break;
                    }
                }
            }
        }

        if (s_undo_n > 0) {
            double new_r, new_o; int cnts[8];
            eval_state(new_r, new_o, cnts);
            if (lane == 0) {
                double delta = new_o - old_o;
                bool ok = (delta >= 0.0);
                if (!ok) {
                    double u01 = (double)(xorshift64_u(s_rng) >> 11) * (1.0 / 9007199254740992.0);
                    double ex = delta / s_temp;
                    if (ex > -30.0 && u01 < exp(ex)) ok = true;
                }
                s_accept = ok ? 1 : 0;
                if (ok) {
                    s_cur_obj = new_o;
                    bool feas = (cnts[6] == 0 && cnts[7] <= s_cap && cnts[4] >= 4 && cnts[5] >= 4 && cnts[2] > 0 && cnts[3] > 0);
                    if (feas && (new_r > s_best_r || (new_o > s_best_obj && s_best_r < 1.0))) {
                        s_best_r = new_r;
                        s_best_obj = new_o;
                        for (int k = 0; k < 8; ++k) s_best_c[k] = cnts[k];
                        s_save = 1;
                    }
                }
            }
            __syncwarp();
            if (!s_accept) {
                for (int k = s_undo_n - 1; k >= 0; --k) {
                    int tp = s_undo_tp[k];
                    int rev = (tp & 1) ? (tp - 1) : (tp + 1);
                    apply_tp(rev, s_undo_v[k], false);
                }
            } else if (s_save) {
                uint64_t *bd = g_best_bits + (size_t)r * 3 * WORDS5;
                for (int w = lane; w < WORDS5; w += 32) {
                    bd[w] = s_b0[w];
                    bd[WORDS5 + w] = s_b1[w];
                    bd[2 * WORDS5 + w] = s_bX[w];
                }
            }
        }
        __syncwarp();
    }

    for (int w = lane; w < WORDS5; w += 32) {
        b0[w] = s_b0[w]; b1[w] = s_b1[w]; bX[w] = s_bX[w];
    }
    if (lane == 0) {
        g_rng[r] = s_rng;
        g_best_rate[r] = s_best_r;
        g_best_obj[r] = s_best_obj;
        for (int k = 0; k < 8; ++k) g_best_counts[r * 8 + k] = s_best_c[k];
    }
}

// ============================================================================
// Host Utilities, Seed IO, Self-Check, and Runners
// ============================================================================
static std::vector<std::vector<int>> read_seed_pack(const std::string &path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { fprintf(stderr, "Cannot open seed file %s\n", path.c_str()); exit(1); }
    int n = 0;
    f.read((char *)&n, 4);
    std::vector<std::vector<int>> res(n);
    for (int i = 0; i < n; ++i) {
        int len = 0;
        f.read((char *)&len, 4);
        res[i].resize(len);
        f.read((char *)res[i].data(), (size_t)len * 4);
    }
    return res;
}

template <int D>
static bool cpu_verify_indep(const std::vector<int> &verts, int nv) {
    std::vector<uint8_t> in_s(nv, 0);
    for (int v : verts) {
        if (v < 0 || v >= nv || in_s[v]) return false;
        in_s[v] = 1;
    }
    std::vector<uint8_t> offs; int deg = 0;
    build_offsets_host<D>(offs, deg);
    int pow7[D]; pow7[D - 1] = 1;
    for (int i = D - 2; i >= 0; --i) pow7[i] = pow7[i + 1] * 7;
    for (int v : verts) {
        int c[D], t = v;
        for (int i = D - 1; i >= 0; --i) { c[i] = t % 7; t /= 7; }
        for (int k = 0; k < deg; ++k) {
            int nid = 0;
            for (int i = 0; i < D; ++i) {
                int s = c[i] + (int)offs[k * D + i];
                if (s >= 7) s -= 7;
                nid += s * pow7[i];
            }
            if (nid != v && in_s[nid]) return false;
        }
    }
    return true;
}

template <int D, int NV, int WORDS, int DEG>
static void run_self_check_dim(const std::vector<int> &seed) {
    std::vector<uint8_t> offs; int deg_chk = 0;
    build_offsets_host<D>(offs, deg_chk);
    uint8_t *d_offs; uint64_t *d_hp, *d_hn, *d_bits, *d_base0, *d_free, *d_best_b, *d_iso_b;
    uint8_t *d_cnt;
    int32_t *d_exact; uint8_t *d_mod256;
    CUDA_CHECK(cudaMalloc(&d_offs, offs.size()));
    CUDA_CHECK(cudaMemcpy(d_offs, offs.data(), offs.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_hp, (size_t)64 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_hn, (size_t)64 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_base0, (size_t)WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_free, (size_t)WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_b, (size_t)WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_iso_b, (size_t)WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_cnt, NV));
    
    CUDA_CHECK(cudaMalloc(&d_exact, 64 * 4));
    CUDA_CHECK(cudaMalloc(&d_mod256, 64));

    dim3 grid_p((WORDS + 255) / 256, 64);
    build_64_spectral_planes_kernel<D, NV, WORDS><<<grid_p, 256>>>(d_hp, d_hn, 0x12345678ULL + D);
    CUDA_CHECK(cudaDeviceSynchronize());

    std::vector<uint64_t> h_bits(WORDS, 0ULL), h_base0(WORDS, 0ULL);
    for (int v : seed) h_bits[v >> 6] |= (1ULL << (v & 63));
    for (int i = 0; i < (int)seed.size(); i += 2) h_base0[seed[i] >> 6] |= (1ULL << (seed[i] & 63));
    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_base0, h_base0.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));

    ternary_xpop_mod256_kernel<<<1, 128>>>(d_bits, d_base0, d_hp, d_hn, d_exact, d_mod256, WORDS, 1);
    CUDA_CHECK(cudaDeviceSynchronize());

    std::vector<uint64_t> h_hp((size_t)64 * WORDS), h_hn((size_t)64 * WORDS);
    std::vector<int32_t> g_ex(64); std::vector<uint8_t> g_m256(64);
    CUDA_CHECK(cudaMemcpy(h_hp.data(), d_hp, h_hp.size() * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_hn.data(), d_hn, h_hn.size() * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(g_ex.data(), d_exact, 64 * 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(g_m256.data(), d_mod256, 64, cudaMemcpyDeviceToHost));

    int mismatch = 0;
    for (int m = 0; m < 64; ++m) {
        int cpu_acc = 0;
        for (int v = 0; v < NV; ++v) {
            int a = (int)((h_bits[v >> 6] >> (v & 63)) & 1ULL);
            int b = (int)((h_base0[v >> 6] >> (v & 63)) & 1ULL);
            int t = a - b;
            int p = (int)((h_hp[(size_t)m * WORDS + (v >> 6)] >> (v & 63)) & 1ULL);
            int n = (int)((h_hn[(size_t)m * WORDS + (v >> 6)] >> (v & 63)) & 1ULL);
            cpu_acc += t * (p - n);
        }
        if (cpu_acc != g_ex[m] || (uint8_t)(cpu_acc & 0xFF) != g_m256[m]) mismatch++;
    }
    if (mismatch != 0) { fprintf(stderr, "SELF-CHECK FAIL d=%d: %d XOR+POPCOUNT mismatches!\n", D, mismatch); exit(1); }

    // Also run 300 polish_kernel steps and verify cnt, bxor, free, card, 0 edges vs CPU!
    std::vector<uint8_t> h_cnt(NV, 0);
    
    std::vector<uint64_t> h_free(WORDS, 0ULL);
    for (int v = 0; v < NV; ++v) h_free[v >> 6] |= (1ULL << (v & 63));
    int pow7[D]; pow7[D - 1] = 1;
    for (int i = D - 2; i >= 0; --i) pow7[i] = pow7[i + 1] * 7;
    for (int v : seed) {
        h_free[v >> 6] &= ~(1ULL << (v & 63));
        int c[D], t = v;
        for (int i = D - 1; i >= 0; --i) { c[i] = t % 7; t /= 7; }
        for (int k = 0; k < DEG; ++k) {
            int nid = 0;
            for (int i = 0; i < D; ++i) {
                int s = c[i] + (int)offs[k * D + i]; if (s >= 7) s -= 7;
                nid += s * pow7[i];
            }
            h_cnt[nid]++;
            
            h_free[nid >> 6] &= ~(1ULL << (nid & 63));
        }
    }
    int cnt1_init = 0;
    for (int v = 0; v < NV; ++v) if (h_cnt[v] == 1) cnt1_init++;
    int card_init = (int)seed.size();

    CUDA_CHECK(cudaMemcpy(d_cnt, h_cnt.data(), NV, cudaMemcpyHostToDevice));
    
    CUDA_CHECK(cudaMemcpy(d_free, h_free.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_b, h_bits.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_iso_b, h_bits.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));

    int *d_card, *d_cnt1, *d_bc, *d_bic; double *d_temp, *d_lam, *d_mu, *d_bis; uint64_t *d_rng;
    CUDA_CHECK(cudaMalloc(&d_card, 4)); CUDA_CHECK(cudaMalloc(&d_cnt1, 4));
    CUDA_CHECK(cudaMalloc(&d_bc, 4)); CUDA_CHECK(cudaMalloc(&d_bic, 4));
    CUDA_CHECK(cudaMalloc(&d_temp, 8)); CUDA_CHECK(cudaMalloc(&d_lam, 8));
    CUDA_CHECK(cudaMalloc(&d_mu, 8)); CUDA_CHECK(cudaMalloc(&d_bis, 8));
    CUDA_CHECK(cudaMalloc(&d_rng, 8));
    double h_t = 0.5, h_l = 0.5, h_m = 0.2, h_bis = -1e9; uint64_t h_r = 9999991ULL; int h_bic = 0;
    CUDA_CHECK(cudaMemcpy(d_card, &card_init, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt1, &cnt1_init, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bc, &card_init, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bic, &h_bic, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_temp, &h_t, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_lam, &h_l, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_mu, &h_m, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bis, &h_bis, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, &h_r, 8, cudaMemcpyHostToDevice));

    polish_kernel<D, NV, WORDS, DEG><<<1, 128>>>(
        d_offs, d_base0, d_hp, d_hn, d_bits, d_free, d_cnt,
        d_card, d_cnt1, d_rng, d_temp, d_lam, d_mu, d_bc, d_bis, d_bic, d_best_b, d_iso_b, 900, 1, 2);
    CUDA_CHECK(cudaDeviceSynchronize());

    CUDA_CHECK(cudaMemcpy(h_bits.data(), d_bits, (size_t)WORDS * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_cnt.data(), d_cnt, NV, cudaMemcpyDeviceToHost));
    
    CUDA_CHECK(cudaMemcpy(h_free.data(), d_free, (size_t)WORDS * 8, cudaMemcpyDeviceToHost));
    int g_c = 0, g_c1 = 0;
    CUDA_CHECK(cudaMemcpy(&g_c, d_card, 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&g_c1, d_cnt1, 4, cudaMemcpyDeviceToHost));

    std::vector<int> final_v;
    for (int v = 0; v < NV; ++v) if ((h_bits[v >> 6] >> (v & 63)) & 1ULL) final_v.push_back(v);
    if ((int)final_v.size() != g_c || !cpu_verify_indep<D>(final_v, NV)) {
        fprintf(stderr, "SELF-CHECK FAIL d=%d: edge or card mismatch! (%zu vs %d)\n", D, final_v.size(), g_c);
        exit(1);
    }
    std::vector<uint8_t> cpu_cnt(NV, 0);
    
    for (int v : final_v) {
        int c[D], t = v;
        for (int i = D - 1; i >= 0; --i) { c[i] = t % 7; t /= 7; }
        for (int k = 0; k < DEG; ++k) {
            int nid = 0;
            for (int i = 0; i < D; ++i) {
                int s = c[i] + (int)offs[k * D + i]; if (s >= 7) s -= 7;
                nid += s * pow7[i];
            }
            cpu_cnt[nid]++;
            
        }
    }
    int cpu_c1 = 0, bad_inv = 0;
    for (int v = 0; v < NV; ++v) {
        if (cpu_cnt[v] == 1) cpu_c1++;
        int fbit = (int)((h_free[v >> 6] >> (v & 63)) & 1ULL);
        bool in_set = ((h_bits[v >> 6] >> (v & 63)) & 1ULL) != 0ULL;
        if (cpu_cnt[v] != h_cnt[v] || fbit != ((cpu_cnt[v] == 0 && !in_set) ? 1 : 0)) bad_inv++;
    }
    if (bad_inv != 0 || cpu_c1 != g_c1) {
        fprintf(stderr, "SELF-CHECK FAIL d=%d: bad_inv=%d cpu_c1=%d g_c1=%d\n", D, bad_inv, cpu_c1, g_c1);
        exit(1);
    }
    printf("[SELF-CHECK PASS d=%d] 64/64 XOR+POPCOUNT (exact & mod Z/256Z) == CPU; 900 moves+2kicks cnt/free/cnt1/0-edges exact (%d -> %d)\n",
           D, card_init, g_c);

    cudaFree(d_offs); cudaFree(d_hp); cudaFree(d_hn); cudaFree(d_bits); cudaFree(d_base0);
    cudaFree(d_free); cudaFree(d_best_b); cudaFree(d_iso_b); cudaFree(d_cnt);
    cudaFree(d_exact); cudaFree(d_mod256); cudaFree(d_card); cudaFree(d_cnt1);
    cudaFree(d_bc); cudaFree(d_bic); cudaFree(d_temp); cudaFree(d_lam); cudaFree(d_mu); cudaFree(d_bis); cudaFree(d_rng);
}

template <int D, int NV, int WORDS, int DEG>
static void run_polish_mode(const std::string &seed_path, const std::string &out_prefix, double secs, int R) {
    auto t_start = std::chrono::steady_clock::now();
    auto seeds = read_seed_pack(seed_path);
    std::vector<uint8_t> offs; int deg_chk = 0;
    build_offsets_host<D>(offs, deg_chk);
    int pow7[D]; pow7[D - 1] = 1;
    for (int i = D - 2; i >= 0; --i) pow7[i] = pow7[i + 1] * 7;

    std::vector<uint64_t> h_bits((size_t)R * WORDS, 0ULL), h_free((size_t)R * WORDS, 0ULL);
    for (int r = 0; r < R; ++r)
        for (int v = 0; v < NV; ++v) h_free[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
    std::vector<uint64_t> h_base0(WORDS, 0ULL);
    for (int v : seeds[0]) h_base0[v >> 6] |= (1ULL << (v & 63));
    std::vector<uint8_t> h_cnt((size_t)R * NV, 0);
    
    std::vector<int> h_card(R), h_cnt1(R, 0), h_bc(R), h_bic(R, 0);
    std::vector<double> h_temp(R), h_lam(R), h_mu(R), h_bis(R, -1e9);
    std::vector<uint64_t> h_rng(R);

    for (int r = 0; r < R; ++r) {
        const auto &s = seeds[r % seeds.size()];
        h_card[r] = (int)s.size();
        h_bc[r] = (int)s.size();
        for (int v : s) {
            h_bits[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            h_free[(size_t)r * WORDS + (v >> 6)] &= ~(1ULL << (v & 63));
            int c[D], t = v;
            for (int i = D - 1; i >= 0; --i) { c[i] = t % 7; t /= 7; }
            for (int k = 0; k < DEG; ++k) {
                int nid = 0;
                for (int i = 0; i < D; ++i) {
                    int sm = c[i] + (int)offs[k * D + i]; if (sm >= 7) sm -= 7;
                    nid += sm * pow7[i];
                }
                h_cnt[(size_t)r * NV + nid]++;
                
                h_free[(size_t)r * WORDS + (nid >> 6)] &= ~(1ULL << (nid & 63));
            }
        }
        int c1 = 0;
        for (int v = 0; v < NV; ++v) if (h_cnt[(size_t)r * NV + v] == 1) c1++;
        h_cnt1[r] = c1;
        h_rng[r] = 0x9e3779b97f4a7c15ULL ^ ((uint64_t)(r + 1) * 0xbf58476d1ce4e5b9ULL);
        // Multi-regime replicas: half focus on pure |I| + port, half focus on isotropic non-periodic |I|
        int reg = r & 7;
        h_temp[r] = (reg < 2) ? 0.25 : ((reg < 5) ? 0.60 : 1.15);
        h_lam[r]  = (r < R / 2) ? 0.0 : (0.3 + 0.35 * (double)(r & 3));
        h_mu[r]   = 0.10 + 0.05 * (double)((r >> 2) & 3);
    }

    uint8_t *d_offs, *d_cnt;
    uint64_t *d_base0, *d_hp, *d_hn, *d_bits, *d_free, *d_best_b, *d_iso_b, *d_rng;
    int *d_card, *d_cnt1, *d_bc, *d_bic;
    double *d_temp, *d_lam, *d_mu, *d_bis;

    CUDA_CHECK(cudaMalloc(&d_offs, offs.size()));
    CUDA_CHECK(cudaMemcpy(d_offs, offs.data(), offs.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_base0, (size_t)WORDS * 8));
    CUDA_CHECK(cudaMemcpy(d_base0, h_base0.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_hp, (size_t)64 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_hn, (size_t)64 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_free, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_b, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_iso_b, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_cnt, (size_t)R * NV));
    
    CUDA_CHECK(cudaMalloc(&d_card, R * 4)); CUDA_CHECK(cudaMalloc(&d_cnt1, R * 4));
    CUDA_CHECK(cudaMalloc(&d_bc, R * 4)); CUDA_CHECK(cudaMalloc(&d_bic, R * 4));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_temp, R * 8)); CUDA_CHECK(cudaMalloc(&d_lam, R * 8));
    CUDA_CHECK(cudaMalloc(&d_mu, R * 8)); CUDA_CHECK(cudaMalloc(&d_bis, R * 8));

    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_free, h_free.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_b, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_iso_b, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt, h_cnt.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    
    CUDA_CHECK(cudaMemcpy(d_card, h_card.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt1, h_cnt1.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bc, h_bc.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bic, h_bic.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_lam, h_lam.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_mu, h_mu.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bis, h_bis.data(), R * 8, cudaMemcpyHostToDevice));

    dim3 grid_p((WORDS + 255) / 256, 64);
    build_64_spectral_planes_kernel<D, NV, WORDS><<<grid_p, 256>>>(d_hp, d_hn, 0xC716C716ULL + D);
    CUDA_CHECK(cudaDeviceSynchronize());

    int iters_ep = (D == 6) ? 1500 : 800;
    uint64_t total_moves = 0;
    int ep = 0;
    double next_log = 10.0;
    printf("=== POLISH D=%d STARTED: NV=%d DEG=%d WORDS=%d R=%d secs=%.1f ===\n", D, NV, DEG, WORDS, R, secs);
    fflush(stdout);

    while (true) {
        polish_kernel<D, NV, WORDS, DEG><<<R, 128>>>(
            d_offs, d_base0, d_hp, d_hn, d_bits, d_free, d_cnt,
            d_card, d_cnt1, d_rng, d_temp, d_lam, d_mu, d_bc, d_bis, d_bic, d_best_b, d_iso_b, iters_ep, R, 1);
        CUDA_CHECK(cudaDeviceSynchronize());
        ep++;
        total_moves += (uint64_t)R * iters_ep;
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (el >= next_log || el >= secs) {
            CUDA_CHECK(cudaMemcpy(h_bc.data(), d_bc, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_bic.data(), d_bic, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_card.data(), d_card, R * 4, cudaMemcpyDeviceToHost));
            int mx_c = *std::max_element(h_bc.begin(), h_bc.end());
            int mx_iso = *std::max_element(h_bic.begin(), h_bic.end());
            int mn_cur = *std::min_element(h_card.begin(), h_card.end());
            printf("[D=%d t=%.1fs ep=%d moves=%.3e m/s=%.2e] best_card=%d best_iso_card=%d min_cur=%d\n",
                   D, el, ep, (double)total_moves, (double)total_moves / el, mx_c, mx_iso, mn_cur);
            fflush(stdout);
            next_log += 15.0;
        }
        if (el >= secs) break;
    }

    std::vector<uint64_t> best_b((size_t)R * WORDS), iso_b((size_t)R * WORDS);
    CUDA_CHECK(cudaMemcpy(best_b.data(), d_best_b, best_b.size() * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(iso_b.data(), d_iso_b, iso_b.size() * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_bc.data(), d_bc, R * 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_bic.data(), d_bic, R * 4, cudaMemcpyDeviceToHost));

    // Export top 16 distinct best_b and top 16 distinct iso_b (verified 0-edge on CPU!)
    auto export_pack = [&](const std::string &fname, const std::vector<uint64_t> &buf, const std::vector<int> &cards) {
        std::vector<int> ord(R);
        std::iota(ord.begin(), ord.end(), 0);
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return cards[a] > cards[b]; });
        std::vector<std::vector<int>> kept;
        for (int idx : ord) {
            if (cards[idx] <= 0) continue;
            std::vector<int> pts;
            for (int v = 0; v < NV; ++v) if ((buf[(size_t)idx * WORDS + (v >> 6)] >> (v & 63)) & 1ULL) pts.push_back(v);
            if ((int)pts.size() != cards[idx] || !cpu_verify_indep<D>(pts, NV)) {
                fprintf(stderr, "VERIFY FAIL rep %d!\n", idx); exit(1);
            }
            bool dup = false;
            for (const auto &k : kept) if (k == pts) { dup = true; break; }
            if (!dup) kept.push_back(pts);
            if ((int)kept.size() >= 16) break;
        }
        std::ofstream f(fname, std::ios::binary);
        int n = (int)kept.size();
        f.write((char *)&n, 4);
        for (const auto &k : kept) {
            int l = (int)k.size();
            f.write((char *)&l, 4);
            f.write((char *)k.data(), (size_t)l * 4);
        }
        printf("Exported %d verified 0-edge d=%d sets (top=%d) -> %s\n", n, D, n ? (int)kept[0].size() : 0, fname.c_str());
    };
    export_pack(out_prefix + "_best.bin", best_b, h_bc);
    export_pack(out_prefix + "_iso.bin", iso_b, h_bic);

    cudaFree(d_offs); cudaFree(d_base0); cudaFree(d_hp); cudaFree(d_hn);
    cudaFree(d_bits); cudaFree(d_free); cudaFree(d_best_b); cudaFree(d_iso_b);
    cudaFree(d_cnt); cudaFree(d_card); cudaFree(d_cnt1);
    cudaFree(d_bc); cudaFree(d_bic); cudaFree(d_rng);
    cudaFree(d_temp); cudaFree(d_lam); cudaFree(d_mu); cudaFree(d_bis);
}

static void run_forge5_mode(const std::string &seed_path, const std::string &h705_path, const std::string &out_bin, double secs, int R) {
    auto t_start = std::chrono::steady_clock::now();
    auto raw_seeds = read_seed_pack(seed_path);
    int n_triples = (int)raw_seeds.size() / 3;
    std::vector<uint8_t> offs; int deg = 0;
    build_offsets_host<5>(offs, deg);
    const int pow7[5] = {2401, 343, 49, 7, 1};

    auto h705_vec = read_seed_pack(h705_path);
    std::vector<uint64_t> h_h705(WORDS5, 0ULL);
    for (int v : h705_vec[0]) h_h705[v >> 6] |= (1ULL << (v & 63));

    std::vector<uint64_t> h_b0((size_t)R * WORDS5, 0ULL), h_b1((size_t)R * WORDS5, 0ULL), h_bX((size_t)R * WORDS5, 0ULL);
    std::vector<uint8_t> h_c0((size_t)R * NV5, 0), h_c1((size_t)R * NV5, 0), h_cX((size_t)R * NV5, 0), h_cH((size_t)R * NV5, 0), h_cV((size_t)R * NV5, 0);
    std::vector<uint32_t> h_bx0((size_t)R * NV5, 0), h_bx1((size_t)R * NV5, 0), h_bxX((size_t)R * NV5, 0);
    std::vector<uint64_t> h_rng(R);
    std::vector<double> h_temp(R), h_br(R, 0.0), h_bo(R, -1e9);
    std::vector<int> h_cap(R), h_bc(R * 8, 0);

    auto fill_nbr = [&](int r, const std::vector<int> &verts, uint8_t *cnt, uint32_t *bx, uint64_t *bits) {
        for (int v : verts) {
            bits[(size_t)r * WORDS5 + (v >> 6)] |= (1ULL << (v & 63));
            int c[5], t = v;
            for (int i = 4; i >= 0; --i) { c[i] = t % 7; t /= 7; }
            for (int k = 0; k < DEG5; ++k) {
                int nid = 0;
                for (int i = 0; i < 5; ++i) {
                    int s = c[i] + (int)offs[k * 5 + i]; if (s >= 7) s -= 7;
                    nid += s * pow7[i];
                }
                cnt[(size_t)r * NV5 + nid]++;
                if (bx) bx[(size_t)r * NV5 + nid] ^= (uint32_t)(v + 1);
            }
        }
    };

    for (int r = 0; r < R; ++r) {
        int ti = r % n_triples;
        const auto &i0 = raw_seeds[3 * ti];
        const auto &i1 = raw_seeds[3 * ti + 1];
        const auto &xx = raw_seeds[3 * ti + 2];
        fill_nbr(r, i0, h_c0.data(), h_bx0.data(), h_b0.data());
        fill_nbr(r, i1, h_c1.data(), h_bx1.data(), h_b1.data());
        fill_nbr(r, xx, h_cX.data(), h_bxX.data(), h_bX.data());
        std::vector<int> H, V;
        std::vector<uint8_t> in0(NV5, 0), in1(NV5, 0);
        for (int v : i0) in0[v] = 1;
        for (int v : i1) in1[v] = 1;
        for (int v = 0; v < NV5; ++v) {
            if (in0[v] && !in1[v]) H.push_back(v);
            if (in1[v] && !in0[v]) V.push_back(v);
        }
        std::vector<uint64_t> dummy((size_t)R * WORDS5, 0);
        fill_nbr(r, H, h_cH.data(), nullptr, dummy.data());
        fill_nbr(r, V, h_cV.data(), nullptr, dummy.data());
        h_rng[r] = 0x517cc1b727220a95ULL ^ ((uint64_t)(r + 1) * 0x9e3779b97f4a7c15ULL);
        h_temp[r] = 0.08 + 0.12 * (double)(r & 7);
        h_cap[r] = (r < R / 2) ? 160 : 300; // strictly outside H_705 (710 verts)!
    }

    uint8_t *d_offs, *d_c0, *d_c1, *d_cX, *d_cH, *d_cV;
    uint32_t *d_bx0, *d_bx1, *d_bxX;
    uint64_t *d_h705, *d_b0, *d_b1, *d_bX, *d_rng, *d_best_b;
    double *d_temp, *d_br, *d_bo;
    int *d_cap, *d_bc;

    CUDA_CHECK(cudaMalloc(&d_offs, offs.size())); CUDA_CHECK(cudaMemcpy(d_offs, offs.data(), offs.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_h705, WORDS5 * 8)); CUDA_CHECK(cudaMemcpy(d_h705, h_h705.data(), WORDS5 * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_b0, h_b0.size()*8)); CUDA_CHECK(cudaMalloc(&d_b1, h_b1.size()*8)); CUDA_CHECK(cudaMalloc(&d_bX, h_bX.size()*8));
    CUDA_CHECK(cudaMalloc(&d_c0, h_c0.size())); CUDA_CHECK(cudaMalloc(&d_c1, h_c1.size())); CUDA_CHECK(cudaMalloc(&d_cX, h_cX.size()));
    CUDA_CHECK(cudaMalloc(&d_cH, h_cH.size())); CUDA_CHECK(cudaMalloc(&d_cV, h_cV.size()));
    CUDA_CHECK(cudaMalloc(&d_bx0, h_bx0.size()*4)); CUDA_CHECK(cudaMalloc(&d_bx1, h_bx1.size()*4)); CUDA_CHECK(cudaMalloc(&d_bxX, h_bxX.size()*4));
    CUDA_CHECK(cudaMalloc(&d_rng, R*8)); CUDA_CHECK(cudaMalloc(&d_temp, R*8)); CUDA_CHECK(cudaMalloc(&d_cap, R*4));
    CUDA_CHECK(cudaMalloc(&d_br, R*8)); CUDA_CHECK(cudaMalloc(&d_bo, R*8)); CUDA_CHECK(cudaMalloc(&d_bc, R*8*4));
    CUDA_CHECK(cudaMalloc(&d_best_b, (size_t)R * 3 * WORDS5 * 8));

    CUDA_CHECK(cudaMemcpy(d_b0, h_b0.data(), h_b0.size()*8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_b1, h_b1.data(), h_b1.size()*8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bX, h_bX.data(), h_bX.size()*8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_c0, h_c0.data(), h_c0.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_c1, h_c1.data(), h_c1.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cX, h_cX.data(), h_cX.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cH, h_cH.data(), h_cH.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cV, h_cV.data(), h_cV.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bx0, h_bx0.data(), h_bx0.size()*4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bx1, h_bx1.data(), h_bx1.size()*4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bxX, h_bxX.data(), h_bxX.size()*4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R*8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R*8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cap, h_cap.data(), R*4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_br, h_br.data(), R*8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bo, h_bo.data(), R*8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bc, h_bc.data(), R*8*4, cudaMemcpyHostToDevice));

    printf("=== FORGE5 NON-BASER5 STARTED: R=%d secs=%.1f ===\n", R, secs);
    fflush(stdout);
    uint64_t total_moves = 0;
    int iters_ep = 3000;
    double next_log = 10.0;
    while (true) {
        forge5_kernel<<<R, 32>>>(
            d_offs, d_h705, d_b0, d_b1, d_bX, d_c0, d_c1, d_cX, d_cH, d_cV, d_bx0, d_bx1, d_bxX,
            d_rng, d_temp, d_cap, d_br, d_bo, d_bc, d_best_b, iters_ep, R);
        CUDA_CHECK(cudaDeviceSynchronize());
        total_moves += (uint64_t)R * iters_ep;
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (el >= next_log || el >= secs) {
            CUDA_CHECK(cudaMemcpy(h_br.data(), d_br, R * 8, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_bc.data(), d_bc, R * 8 * 4, cudaMemcpyDeviceToHost));
            int best_i = (int)(std::max_element(h_br.begin(), h_br.end()) - h_br.begin());
            printf("[FORGE5 t=%.1fs moves=%.3e] best_rate=%.10f (B=%d N=%d A=%d D=%d H=%d V=%d F=%d h705_ov=%d)\n",
                   el, (double)total_moves, h_br[best_i],
                   h_bc[best_i*8+0], h_bc[best_i*8+1], h_bc[best_i*8+2], h_bc[best_i*8+3],
                   h_bc[best_i*8+4], h_bc[best_i*8+5], h_bc[best_i*8+6], h_bc[best_i*8+7]);
            fflush(stdout);
            next_log += 10.0;
        }
        if (el >= secs) break;
    }

    std::vector<uint64_t> best_b((size_t)R * 3 * WORDS5);
    CUDA_CHECK(cudaMemcpy(best_b.data(), d_best_b, best_b.size() * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_br.data(), d_br, R * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_bc.data(), d_bc, R * 8 * 4, cudaMemcpyDeviceToHost));

    std::vector<int> ord(R);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_br[a] > h_br[b]; });

    std::vector<std::vector<int>> exported;
    std::set<std::vector<int>> seen_b;
    for (int r : ord) {
        if (h_br[r] <= 3.0 || h_bc[r * 8 + 6] != 0 || h_bc[r * 8 + 4] < 4 || h_bc[r * 8 + 5] < 4 || h_bc[r * 8 + 2] == 0 || h_bc[r * 8 + 3] == 0) continue;
        std::vector<int> v0, v1, vX;
        const uint64_t *bd = best_b.data() + (size_t)r * 3 * WORDS5;
        for (int v = 0; v < NV5; ++v) {
            if ((bd[v >> 6] >> (v & 63)) & 1ULL) v0.push_back(v);
            if ((bd[WORDS5 + (v >> 6)] >> (v & 63)) & 1ULL) v1.push_back(v);
            if ((bd[2 * WORDS5 + (v >> 6)] >> (v & 63)) & 1ULL) vX.push_back(v);
        }
        if (!cpu_verify_indep<5>(v0, NV5) || !cpu_verify_indep<5>(v1, NV5) || !cpu_verify_indep<5>(vX, NV5)) {
            fprintf(stderr, "FORGE5 CPU VERIFY FAIL rep %d!\n", r); exit(1);
        }
        std::vector<int> key = v0; key.push_back(-1); key.insert(key.end(), v1.begin(), v1.end());
        if (seen_b.count(key)) continue;
        seen_b.insert(key);
        exported.push_back(v0); exported.push_back(v1); exported.push_back(vX);
        if ((int)exported.size() >= 96) break;
    }
    std::ofstream f(out_bin, std::ios::binary);
    int n_out = (int)exported.size();
    f.write((char *)&n_out, 4);
    for (const auto &v : exported) {
        int l = (int)v.size();
        f.write((char *)&l, 4);
        f.write((char *)v.data(), (size_t)l * 4);
    }
    printf("Exported %d non-baseR5 5D triples -> %s\n", n_out / 3, out_bin.c_str());

    cudaFree(d_offs); cudaFree(d_h705); cudaFree(d_b0); cudaFree(d_b1); cudaFree(d_bX);
    cudaFree(d_c0); cudaFree(d_c1); cudaFree(d_cX); cudaFree(d_cH); cudaFree(d_cV);
    cudaFree(d_bx0); cudaFree(d_bx1); cudaFree(d_bxX); cudaFree(d_rng);
    cudaFree(d_temp); cudaFree(d_cap); cudaFree(d_br); cudaFree(d_bo); cudaFree(d_bc); cudaFree(d_best_b);
}

int main(int argc, char **argv) {
    if (argc >= 2 && std::string(argv[1]) == "--self-check") {
        // Test d=5, 6, 7 self-checks using seeds
        auto s5 = read_seed_pack("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d5.bin");
        auto s6 = read_seed_pack("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d6.bin");
        auto s7 = read_seed_pack("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d7.bin");
        run_self_check_dim<5, 16807, 263, 243>(s5[0]);
        run_self_check_dim<6, 117649, 1839, 729>(s6[0]);
        run_self_check_dim<7, 823543, 12868, 2187>(s7[0]);
        return 0;
    }
    if (argc >= 6 && std::string(argv[1]) == "--polish") {
        int dim = std::atoi(argv[2]);
        std::string seed_path = argv[3];
        std::string out_prefix = argv[4];
        double secs = std::atof(argv[5]);
        int R = (argc >= 7) ? std::atoi(argv[6]) : (dim == 6 ? 128 : 64);
        if (dim == 6) run_polish_mode<6, 117649, 1839, 729>(seed_path, out_prefix, secs, R);
        else if (dim == 7) run_polish_mode<7, 823543, 12868, 2187>(seed_path, out_prefix, secs, R);
        else { fprintf(stderr, "Unsupported dim %d\n", dim); return 1; }
        return 0;
    }
    if (argc >= 6 && std::string(argv[1]) == "--forge5") {
        std::string seed_path = argv[2];
        std::string h705_path = argv[3];
        std::string out_bin = argv[4];
        double secs = std::atof(argv[5]);
        int R = (argc >= 7) ? std::atoi(argv[6]) : 256;
        run_forge5_mode(seed_path, h705_path, out_bin, secs, R);
        return 0;
    }
    fprintf(stderr, "Usage:\n  %s --self-check\n  %s --polish <6|7> <seeds.bin> <out_prefix> <secs> [R]\n  %s --forge5 <seeds5.bin> <h705.bin> <out.bin> <secs> [R]\n", argv[0], argv[0], argv[0]);
    return 1;
}
