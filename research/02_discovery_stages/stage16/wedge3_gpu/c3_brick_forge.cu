// Stage 16 Cycle 3 — Wedge 3: RTX 4090 Bit-Sliced XOR+POPCOUNT (mod Z/256Z) Brick Forge
//
// Cycle 3 Peak Mutations:
//   - Full d=5, 6, 7, 8 support (up to NV=5,764,801, WORDS=90,076, DEG=6,561), 256-thread blocks.
//   - Conflict-tolerant differential tracking (s_twice_E == 2*|E(I)|) enabling direct near-IS repair
//     (e.g., d=6 14-edge 1,115 / 17-edge 1,118; d=7 raw 3,700; d=8 raw 12,140) & cyclic penalty tunneling.
//   - Parallel 512-probe multi-swap engine: (1,2)-swaps (cnt==1), (2,2)/(2,3)-swaps (cnt==2 with order
//     permutation & coprime s_freed strides), and (3,6)-swaps (cnt in 3..6) + targeted conflict removal.
//   - Parallel __syncthreads_or 256-word kick refill (256x speedup at d=8) with drifting mod-7 rotations.
//   - Strict s_twice_E == 0 gating on best/iso export + CPU 0-edge verification.
//
// Build strictly with local scratch TMPDIR (zero /tmp!):
//   mkdir -p /home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/_nvcc_tmp
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/_nvcc_tmp nvcc -O3 -arch=sm_89 -std=c++17 c3_brick_forge.cu -o c3_brick_forge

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

template <int D>
void build_offsets_host(std::vector<uint8_t> &offs, int &deg) {
    deg = 1;
    for (int i = 0; i < D; ++i) deg *= 3;
    offs.resize((size_t)deg * D);
    for (int k = 0; k < deg; ++k) {
        int tmp = k;
        for (int i = D - 1; i >= 0; --i) {
            int d = (tmp % 3) - 1;
            tmp /= 3;
            offs[(size_t)k * D + i] = (uint8_t)((d + 7) % 7);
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
    int mode = (m < 48) ? (m & 1) : 2;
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
// Mutated Cycle 3 Polisher Kernel (d=5..8, 256 threads/block)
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
    int *g_twice_E,
    uint64_t *g_rng,
    const double * __restrict__ d_temp,
    const double * __restrict__ d_lam,
    const double * __restrict__ d_mu,
    const double * __restrict__ d_wE,
    const int * __restrict__ d_allow_conf,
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
    int nthr = blockDim.x;  // 256
    int lane = tid & 31;
    int wid = tid >> 5;
    int nwarps = nthr >> 5; // 8

    uint64_t *bits = g_bits + (size_t)r * WORDS;
    uint64_t *freeb = g_free + (size_t)r * WORDS;
    uint8_t *cnt = g_cnt + (size_t)r * NV;

    __shared__ uint64_t s_rng;
    __shared__ double s_temp, s_lam, s_mu, s_wE, s_cur_obj, s_best_iso_sc, s_old_obj;
    __shared__ int s_card, s_best_c, s_best_iso_c, s_cnt1, s_twice_E, s_old_card, s_old_twice_E;
    __shared__ int s_allow_conf, s_slice[D][7];
    __shared__ int s_best_tmpl, s_spec_res;
    __shared__ int s_move_type, s_sv, s_nblk, s_blk[32], s_sv_first;
    __shared__ int s_freed_n, s_freed[512];
    __shared__ int s_undo_n, s_undo_v[128], s_undo_op[128];
    __shared__ int s_accept, s_save_card, s_save_iso, s_abort, s_rot, s_step;
    __shared__ int s_warp_acc[8];
    __shared__ uint8_t s_c0[D];
    __shared__ int s_kick_ax1, s_kick_ax2, s_kick_a, s_kick_b, s_kick_c0;
    __shared__ int s_kick_shift, s_kick_drift, s_drift_mode;
    __shared__ int s_ruin_n, s_ruin_list[4096];
    __shared__ int s_sw, s_min_pos, s_conf_mode;
    __shared__ unsigned long long s_probe_pack;

    if (tid == 0) {
        s_rng = g_rng[r];
        s_temp = d_temp[r];
        s_lam = d_lam[r];
        s_mu = d_mu[r];
        s_wE = d_wE[r];
        s_allow_conf = d_allow_conf[r];
        s_card = g_card[r];
        s_cnt1 = g_cnt1[r];
        s_twice_E = g_twice_E[r];
        s_best_c = g_best_card[r];
        s_best_iso_c = g_best_iso_card[r];
        s_best_iso_sc = g_best_iso_score[r];
        s_best_tmpl = (int)(xorshift64_u(s_rng) & 63ULL);
        s_spec_res = 0;
        for (int i = 0; i < D; ++i)
            for (int c = 0; c < 7; ++c) s_slice[i][c] = 0;
    }
    __syncthreads();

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
        double eff_card = (double)s_card - s_wE * 0.5 * (double)s_twice_E;
        return eff_card + s_lam * non_per_out + s_mu * port_out + 0.015 * s_lam * (double)s_spec_res;
    };

    if (tid == 0) {
        double np0, pt0;
        s_cur_obj = compute_obj(np0, pt0);
    }
    __syncthreads();

    auto toggle_v = [&](int v, int delta, bool record, bool collect_freed, bool quiet_check, bool strict_free = true) {
        __syncthreads();
        if (tid == 0) {
            s_abort = 0;
            bool was = ((bits[v >> 6] >> (v & 63)) & 1ULL) != 0ULL;
            bool bad = (delta > 0 && (was || (strict_free && cnt[v] != 0))) || (delta < 0 && !was);
            if (bad) {
                if (!quiet_check) {
                    printf("GUARD toggle_v r=%d v=%d delta=%d was=%d cnt=%d card=%d E=%d\n",
                           r, v, delta, (int)was, (int)cnt[v], s_card, s_twice_E / 2);
                }
                s_abort = 1;
            } else {
                if (delta > 0) {
                    s_twice_E += 2 * (int)cnt[v];
                    bits[v >> 6] |= (1ULL << (v & 63));
                    freeb[v >> 6] &= ~(1ULL << (v & 63));
                    s_card++;
                } else {
                    s_twice_E -= 2 * ((int)cnt[v] - 1);
                    bits[v >> 6] &= ~(1ULL << (v & 63));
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

    auto try_save_best = [&](double np_v, double pt_v) {
        if (s_twice_E != 0) return;
        if (s_card > s_best_c) {
            s_best_c = s_card;
            s_save_card = 1;
        }
        double np_norm = np_v * (1000.0 / (double)(s_card + 1));
        double iso_sc = (double)s_card + 2.5 * np_norm + 0.25 * pt_v;
        if (np_norm > -2.5 && iso_sc > s_best_iso_sc) {
            s_best_iso_sc = iso_sc;
            s_best_iso_c = s_card;
            s_save_iso = 1;
        }
    };

    auto refill_freed_shuffled = [&](int limit_undo) {
        int fn = (s_freed_n < 512) ? s_freed_n : 512;
        if (fn <= 0) return;
        if (tid == 0) {
            s_rot = (int)(xorshift64_u(s_rng) % (uint64_t)fn);
            static const int primes[6] = {1, 3, 5, 7, 11, 13};
            int st = primes[(int)(xorshift64_u(s_rng) % 6ULL)];
            while (st > 1) {
                int a = st, b = fn;
                while (b) { int t = a % b; a = b; b = t; }
                if (a == 1) break;
                st -= 2;
                if (st <= 1) { st = 1; break; }
            }
            s_step = st;
        }
        __syncthreads();
        int idx = s_rot;
        int st = s_step;
        for (int j = 0; j < fn && s_undo_n < limit_undo; ++j) {
            toggle_v(s_freed[idx], +1, true, false, true);
            idx += st;
            if (idx >= fn) idx %= fn;
        }
    };

    for (int it = 0; it < iters; ++it) {
        // Periodic Bit-Sliced Ternary XOR+POPCOUNT mod Z/256Z Evaluation (every 150 steps)
        if ((it % 150) == 0) {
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

        // Mod-7 Drifting Slice-Rotation & Twisted 2D-Coset Ruin-and-Recreate Kick (only when E == 0!)
        int kick_period = (D >= 8) ? 600 : 400;
        if (allow_kicks && (s_twice_E == 0) && (it > 0) && (it % kick_period == 0) && (allow_kicks == 2 || (r & 7) >= 2)) {
            if (tid == 0) {
                uint64_t z = xorshift64_u(s_rng);
                s_drift_mode = ((it / kick_period) & 1);
                s_kick_ax1 = (int)(z % D);
                s_kick_ax2 = (s_kick_ax1 + 1 + (int)((z >> 8) % (D - 1))) % D;
                if (s_drift_mode == 0) {
                    s_kick_a = 1;
                    s_kick_b = 0;
                    s_kick_shift = 2 + (int)((z >> 16) % 4);
                    s_kick_drift = 1 + (int)((z >> 24) % 6);
                } else {
                    s_kick_a = 1 + (int)((z >> 16) % 6);
                    s_kick_b = 1 + (int)((z >> 24) % 6);
                    s_kick_shift = 0;
                    s_kick_drift = 0;
                }
                s_kick_c0 = (int)((z >> 32) % 7);
                s_ruin_n = 0;
                s_sw = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS);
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
                    if (diff < 2) {
                        int idx = atomicAdd(&s_ruin_n, 1);
                        if (idx < 4096) s_ruin_list[idx] = v;
                    }
                    m &= (m - 1);
                }
            }
            __syncthreads();

            int rn = (s_ruin_n < 4096) ? s_ruin_n : 4096;
            for (int i = 0; i < rn; ++i) {
                toggle_v(s_ruin_list[i], -1, false, false, true);
            }

            // Fast parallel 256-word chunk refill: Pass 0 (drifted copy), Pass 1 (spectral crest), Pass 2 (freeb)
            const uint64_t *hp = d_hpos + (size_t)s_best_tmpl * WORDS;
            int p_start = (s_drift_mode == 0) ? 0 : 1;
            for (int pass = p_start; pass < 3; ++pass) {
                for (int base_w = 0; base_w < WORDS; base_w += nthr) {
                    while (true) {
                        int wi = (s_sw + base_w + tid) % WORDS;
                        uint64_t cur_fw = 0ULL;
                        if (base_w + tid < WORDS) {
                            cur_fw = freeb[wi] & ~bits[wi];
                            if (pass == 1) cur_fw &= hp[wi];
                            if (wi == WORDS - 1) {
                                int rem_b = NV - 64 * (WORDS - 1);
                                if (rem_b < 64) cur_fw &= ((1ULL << rem_b) - 1ULL);
                            }
                            if (pass == 0 && cur_fw) {
                                uint64_t matched = 0ULL, tm = cur_fw;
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
                        }
                        if (__syncthreads_or(cur_fw != 0ULL) == 0) break;
                        if (tid == 0) s_min_pos = 0x7fffffff;
                        __syncthreads();
                        if (cur_fw) atomicMin(&s_min_pos, tid);
                        __syncthreads();
                        if (tid == s_min_pos) {
                            s_sv = wi * 64 + __ffsll(cur_fw) - 1;
                        }
                        __syncthreads();
                        toggle_v(s_sv, +1, false, false, false);
                    }
                }
            }
            if (tid == 0) {
                double np0, pt0;
                s_cur_obj = compute_obj(np0, pt0);
                s_save_card = 0;
                s_save_iso = 0;
                try_save_best(np0, pt0);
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

        // Choose Cycle 3 Multi-Swap / Conflict-Repair Move
        if (tid == 0) {
            s_freed_n = 0;
            s_undo_n = 0;
            s_nblk = 0;
            s_accept = 0;
            s_save_card = 0;
            s_save_iso = 0;
            s_sv = -1;
            s_probe_pack = 0xFFFFFFFFFFFFFFFFULL;
            s_old_obj = s_cur_obj;
            s_old_card = s_card;
            s_old_twice_E = s_twice_E;

            uint64_t rv = xorshift64_u(s_rng);
            uint32_t m10 = (uint32_t)(rv % 10ULL);
            if (s_twice_E > 0 && m10 < 6) {
                s_move_type = 3;  // Targeted conflict vertex repair
                s_conf_mode = (int)((rv >> 8) & 3ULL);
                s_sw = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS);
            } else if (s_allow_conf && s_twice_E == 0 && s_wE < 1.05 && m10 == 9) {
                s_move_type = 4;  // Tunneling: absorb cnt==1 vertex creating 1 edge
            } else if (m10 < 3) {
                s_move_type = 0;  // (1,2)-swap (cnt == 1)
            } else if (m10 < 7) {
                s_move_type = 1;  // (2,2)/(2,3)-swap (cnt == 2)
                s_sv_first = (int)((rv >> 12) & 1ULL);
            } else {
                s_move_type = 2;  // (3..6)-blocker cluster swap
                s_sv_first = (int)((rv >> 12) & 1ULL);
            }
        }
        __syncthreads();

        if (s_move_type == 3) {
            // Parallel scan for conflicting vertex u in I with cnt[u] > 1
            for (int base_w = 0; base_w < WORDS; base_w += nthr) {
                int found_local = 0;
                if (base_w + tid < WORDS) {
                    int wi = (s_sw + base_w + tid) % WORDS;
                    uint64_t mb = bits[wi];
                    uint64_t lrng = s_rng ^ ((uint64_t)(wi + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)tid * 0xbf58476d1ce4e5b9ULL);
                    int base = wi * 64;
                    while (mb) {
                        int b = __ffsll(mb) - 1;
                        int u = base + b;
                        if (cnt[u] > 1) {
                            found_local = 1;
                            int dsc = (s_conf_mode == 0) ? (255 - min(250, (int)cnt[u])) : 0;
                            uint32_t r16 = (uint32_t)(xorshift64_u(lrng) & 0xFFFFULL);
                            uint64_t pack = ((((uint64_t)dsc << 16) | (uint64_t)r16) << 24) | (uint64_t)u;
                            atomicMin(&s_probe_pack, pack);
                        }
                        mb &= (mb - 1);
                    }
                }
                if (__syncthreads_or(found_local) != 0) break;
            }
            if (tid == 0 && s_probe_pack != 0xFFFFFFFFFFFFFFFFULL) {
                s_sv = (int)(s_probe_pack & 0xFFFFFFULL);
            }
            __syncthreads();

            if (s_sv >= 0) {
                int sv = s_sv;
                if (s_conf_mode >= 2) {
                    // Find an adjacent conflicting neighbor w in N(sv) \cap I to test double-drop/swap
                    if (tid == 0) {
                        int t = sv;
                        for (int i = D - 1; i >= 0; --i) { s_c0[i] = (uint8_t)(t % 7); t /= 7; }
                        s_nblk = 0;
                    }
                    __syncthreads();
                    for (int k = tid; k < DEG; k += nthr) {
                        int nid = 0;
                        const uint8_t *ok = d_offs + (size_t)k * D;
                        #pragma unroll
                        for (int i = 0; i < D; ++i) {
                            int s = (int)s_c0[i] + (int)ok[i]; if (s >= 7) s -= 7;
                            nid += s * pow7[i];
                        }
                        if (nid != sv && ((bits[nid >> 6] >> (nid & 63)) & 1ULL)) {
                            int bi = atomicAdd(&s_nblk, 1);
                            if (bi < 16) s_blk[bi] = nid;
                        }
                    }
                    __syncthreads();
                    toggle_v(sv, -1, true, true, false);
                    if (s_conf_mode == 3 && s_nblk > 0) {
                        int nb = (s_nblk < 1) ? s_nblk : 1;
                        for (int i = 0; i < nb; ++i) toggle_v(s_blk[i], -1, true, true, true);
                    }
                } else {
                    toggle_v(sv, -1, true, true, false);
                }
                refill_freed_shuffled(120);
            }
        } else {
            // Parallel 512-probe (2 probes per thread across 256 threads!) for mv = 0, 1, 2, 4
            uint64_t lrng = s_rng ^ ((uint64_t)(it + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)(tid + 1) * 0x94d049bb133111ebULL);
            for (int pr = 0; pr < 2; ++pr) {
                int cu = (int)(xorshift64_u(lrng) % (uint64_t)NV);
                if (((bits[cu >> 6] >> (cu & 63)) & 1ULL) == 0ULL) {
                    int c = (int)cnt[cu];
                    if (c >= 1 && c <= 6) {
                        int prio = -1;
                        if (s_move_type == 0 || s_move_type == 4) {
                            prio = (c == 1) ? 0 : c;
                        } else if (s_move_type == 1) {
                            prio = (c == 2) ? 0 : ((c == 1) ? 1 : c + 1);
                        } else {
                            prio = (c >= 3) ? (c - 3) : (4 + c);
                        }
                        if (s_move_type != 4 || c == 1) {
                            uint32_t r24 = (uint32_t)(xorshift64_u(lrng) & 0xFFFFFFULL);
                            uint64_t pack = (((uint64_t)prio << 24) | (uint64_t)r24) << 24 | (uint64_t)cu;
                            atomicMin(&s_probe_pack, pack);
                        }
                    }
                }
            }
            __syncthreads();
            if (tid == 0 && s_probe_pack != 0xFFFFFFFFFFFFFFFFULL) {
                int cu = (int)(s_probe_pack & 0xFFFFFFULL);
                s_sv = cu;
                int t = cu;
                for (int i = D - 1; i >= 0; --i) { s_c0[i] = (uint8_t)(t % 7); t /= 7; }
                s_nblk = 0;
            }
            __syncthreads();

            if (s_sv >= 0) {
                int sv = s_sv;
                if (s_move_type == 4) {
                    // Tunneling: directly insert cnt==1 vertex creating 1 edge!
                    toggle_v(sv, +1, true, false, true, false);
                } else {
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
                            if (bi < 32) s_blk[bi] = nid;
                        }
                    }
                    __syncthreads();
                    if (s_nblk > 0 && s_nblk <= 6) {
                        for (int b = 0; b < s_nblk; ++b) {
                            toggle_v(s_blk[b], -1, true, true, false);
                        }
                        if (s_move_type == 0 || s_sv_first) {
                            toggle_v(sv, +1, true, false, true);
                            refill_freed_shuffled(120);
                        } else {
                            // Try packing s_freed in shuffled order BEFORE sv (allows true (2,3) excluding sv!)
                            refill_freed_shuffled(118);
                            toggle_v(sv, +1, true, false, true);
                        }
                        // Also probe 1 random freeb word to catch adjacent freed pockets
                        if (s_undo_n < 118) {
                            if (tid == 0) s_blk[0] = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS);
                            __syncthreads();
                            int wi = s_blk[0];
                            for (int tr = 0; tr < 4 && s_undo_n < 120; ++tr) {
                                if (tid == 0) {
                                    uint64_t fw = freeb[wi] & ~bits[wi];
                                    if (wi == WORDS - 1) {
                                        int rem_b = NV - 64 * (WORDS - 1);
                                        if (rem_b < 64) fw &= ((1ULL << rem_b) - 1ULL);
                                    }
                                    s_blk[1] = fw ? (wi * 64 + __ffsll(fw) - 1) : -1;
                                }
                                __syncthreads();
                                if (s_blk[1] < 0) break;
                                toggle_v(s_blk[1], +1, true, false, true);
                            }
                            __syncthreads();
                        }
                    }
                }
            }
        }

        if (s_undo_n > 0) {
            if (tid == 0) {
                double np_new, pt_new;
                double new_obj = compute_obj(np_new, pt_new);
                double delta = new_obj - s_old_obj;
                bool strictly_better_is = (s_twice_E == 0 && s_old_twice_E > 0) ||
                                          (s_twice_E == 0 && s_old_twice_E == 0 && s_card > s_old_card && s_lam <= 0.06);
                bool ok = (delta >= 0.0) || strictly_better_is;
                if (!ok) {
                    double u01 = (double)(xorshift64_u(s_rng) >> 11) * (1.0 / 9007199254740992.0);
                    double ex = delta / s_temp;
                    if (ex > -30.0 && u01 < exp(ex)) ok = true;
                }
                s_accept = ok ? 1 : 0;
                if (ok) {
                    s_cur_obj = new_obj;
                    try_save_best(np_new, pt_new);
                }
            }
            __syncthreads();

            if (!s_accept) {
                for (int k = s_undo_n - 1; k >= 0; --k) {
                    int v = s_undo_v[k];
                    int rev = (s_undo_op[k] == 1) ? -1 : +1;
                    toggle_v(v, rev, false, false, false, (s_allow_conf == 0));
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
            __syncthreads();
        }
    }

    if (tid == 0) {
        g_card[r] = s_card;
        g_cnt1[r] = s_cnt1;
        g_twice_E[r] = s_twice_E;
        g_rng[r] = s_rng;
        g_best_card[r] = s_best_c;
        g_best_iso_card[r] = s_best_iso_c;
        g_best_iso_score[r] = s_best_iso_sc;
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
static void run_self_check_dim(const std::vector<int> &seed, int allow_conf_test, const std::string &tag) {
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
    if (mismatch != 0) { fprintf(stderr, "SELF-CHECK FAIL %s: %d XOR+POPCOUNT mismatches!\n", tag.c_str(), mismatch); exit(1); }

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
    int cnt1_init = 0, te_init = 0;
    for (int v = 0; v < NV; ++v) if (h_cnt[v] == 1) cnt1_init++;
    for (int v : seed) te_init += ((int)h_cnt[v] - 1);
    int card_init = (int)seed.size();

    CUDA_CHECK(cudaMemcpy(d_cnt, h_cnt.data(), NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_free, h_free.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_b, h_bits.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_iso_b, h_bits.data(), (size_t)WORDS * 8, cudaMemcpyHostToDevice));

    int *d_card, *d_cnt1, *d_te, *d_ac, *d_bc, *d_bic;
    double *d_temp, *d_lam, *d_mu, *d_wE, *d_bis; uint64_t *d_rng;
    CUDA_CHECK(cudaMalloc(&d_card, 4)); CUDA_CHECK(cudaMalloc(&d_cnt1, 4));
    CUDA_CHECK(cudaMalloc(&d_te, 4)); CUDA_CHECK(cudaMalloc(&d_ac, 4));
    CUDA_CHECK(cudaMalloc(&d_bc, 4)); CUDA_CHECK(cudaMalloc(&d_bic, 4));
    CUDA_CHECK(cudaMalloc(&d_temp, 8)); CUDA_CHECK(cudaMalloc(&d_lam, 8));
    CUDA_CHECK(cudaMalloc(&d_mu, 8)); CUDA_CHECK(cudaMalloc(&d_wE, 8));
    CUDA_CHECK(cudaMalloc(&d_bis, 8)); CUDA_CHECK(cudaMalloc(&d_rng, 8));
    double h_t = 0.5, h_l = 0.5, h_m = 0.2, h_we = 1.4, h_bis = -1e9;
    uint64_t h_r = 9999991ULL + (uint64_t)allow_conf_test * 7777ULL;
    int h_bic = 0, h_bc0 = (te_init == 0) ? card_init : 0;
    CUDA_CHECK(cudaMemcpy(d_card, &card_init, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt1, &cnt1_init, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_te, &te_init, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_ac, &allow_conf_test, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bc, &h_bc0, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bic, &h_bic, 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_temp, &h_t, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_lam, &h_l, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_mu, &h_m, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_wE, &h_we, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bis, &h_bis, 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, &h_r, 8, cudaMemcpyHostToDevice));

    polish_kernel<D, NV, WORDS, DEG><<<1, 256>>>(
        d_offs, d_base0, d_hp, d_hn, d_bits, d_free, d_cnt,
        d_card, d_cnt1, d_te, d_rng, d_temp, d_lam, d_mu, d_wE, d_ac,
        d_bc, d_bis, d_bic, d_best_b, d_iso_b, 900, 1, 2);
    CUDA_CHECK(cudaDeviceSynchronize());

    CUDA_CHECK(cudaMemcpy(h_bits.data(), d_bits, (size_t)WORDS * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_cnt.data(), d_cnt, NV, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_free.data(), d_free, (size_t)WORDS * 8, cudaMemcpyDeviceToHost));
    int g_c = 0, g_c1 = 0, g_te = 0;
    CUDA_CHECK(cudaMemcpy(&g_c, d_card, 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&g_c1, d_cnt1, 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&g_te, d_te, 4, cudaMemcpyDeviceToHost));

    std::vector<int> final_v;
    for (int v = 0; v < NV; ++v) if ((h_bits[v >> 6] >> (v & 63)) & 1ULL) final_v.push_back(v);
    if ((int)final_v.size() != g_c) {
        fprintf(stderr, "SELF-CHECK FAIL %s: card mismatch (%zu vs %d)\n", tag.c_str(), final_v.size(), g_c); exit(1);
    }
    if (!allow_conf_test && !cpu_verify_indep<D>(final_v, NV)) {
        fprintf(stderr, "SELF-CHECK FAIL %s: edge found in strict mode!\n", tag.c_str()); exit(1);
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
    int cpu_c1 = 0, cpu_te = 0, bad_inv = 0;
    for (int v : final_v) cpu_te += ((int)cpu_cnt[v] - 1);
    for (int v = 0; v < NV; ++v) {
        if (cpu_cnt[v] == 1) cpu_c1++;
        int fbit = (int)((h_free[v >> 6] >> (v & 63)) & 1ULL);
        bool in_set = ((h_bits[v >> 6] >> (v & 63)) & 1ULL) != 0ULL;
        if (cpu_cnt[v] != h_cnt[v] || fbit != ((cpu_cnt[v] == 0 && !in_set) ? 1 : 0)) bad_inv++;
    }
    if (bad_inv != 0 || cpu_c1 != g_c1 || cpu_te != g_te) {
        fprintf(stderr, "SELF-CHECK FAIL %s: bad_inv=%d cpu_c1=%d/%d cpu_te=%d/%d\n",
                tag.c_str(), bad_inv, cpu_c1, g_c1, cpu_te, g_te);
        exit(1);
    }
    printf("[SELF-CHECK PASS %s] 64/64 XPOP == CPU; 900 moves cnt/free/cnt1/twice_E exact (%d E=%d -> %d E=%d)\n",
           tag.c_str(), card_init, te_init / 2, g_c, g_te / 2);

    cudaFree(d_offs); cudaFree(d_hp); cudaFree(d_hn); cudaFree(d_bits); cudaFree(d_base0);
    cudaFree(d_free); cudaFree(d_best_b); cudaFree(d_iso_b); cudaFree(d_cnt);
    cudaFree(d_exact); cudaFree(d_mod256); cudaFree(d_card); cudaFree(d_cnt1);
    cudaFree(d_te); cudaFree(d_ac); cudaFree(d_bc); cudaFree(d_bic);
    cudaFree(d_temp); cudaFree(d_lam); cudaFree(d_mu); cudaFree(d_wE); cudaFree(d_bis); cudaFree(d_rng);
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

    std::vector<int> h_card(R), h_cnt1(R, 0), h_te(R, 0), h_ac(R, 0), h_bc(R, 0), h_bic(R, 0);
    std::vector<double> h_temp(R), h_lam(R), h_mu(R), h_wE(R), h_bis(R, -1e9);
    std::vector<uint64_t> h_rng(R);
    std::vector<uint64_t> h_best_init((size_t)R * WORDS, 0ULL);

    // Find a valid 0-edge seed index as fallback best buffer for E>0 seeds
    int zero_seed_idx = 0;
    for (size_t si = 0; si < seeds.size(); ++si) {
        if (seeds[si].size() <= 1110 && cpu_verify_indep<D>(seeds[si], NV)) { zero_seed_idx = (int)si; break; }
    }

    for (int r = 0; r < R; ++r) {
        const auto &s = seeds[r % seeds.size()];
        h_card[r] = (int)s.size();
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
        int c1 = 0, te = 0;
        for (int v = 0; v < NV; ++v) if (h_cnt[(size_t)r * NV + v] == 1) c1++;
        for (int v : s) te += ((int)h_cnt[(size_t)r * NV + v] - 1);
        h_cnt1[r] = c1;
        h_te[r] = te;
        if (te == 0) {
            h_bc[r] = (int)s.size();
            for (int w = 0; w < WORDS; ++w) h_best_init[(size_t)r * WORDS + w] = h_bits[(size_t)r * WORDS + w];
        } else {
            h_bc[r] = 0;  // Strictly gated on s_twice_E == 0!
        }

        h_rng[r] = 0xC3C379b97f4a7c15ULL ^ ((uint64_t)(r + 1) * 0xbf58476d1ce4e5b9ULL);
        int reg = r & 7;
        h_temp[r] = (reg < 2) ? 0.25 : ((reg < 5) ? 0.65 : 1.25);
        // Half replicas pure |I| + port, a quarter iso-regularized, rest penalty/repair!
        if (te > 0 || (r >= R / 2)) {
            h_ac[r] = 1;
            // Slow-anneal schedule: let low-wE replicas reorganize matching edges at high |I| before crystallizing E=0!
            static const double raw_wE[4] = {0.72, 0.94, 1.18, 1.65};
            h_wE[r] = (te > 0) ? raw_wE[r & 3] : ((r & 1) ? 0.90 : 1.45);
        } else {
            h_ac[r] = 0;
            h_wE[r] = 3.0;
        }
        h_lam[r] = (r < R / 4) ? 0.0 : ((r < R / 2) ? (0.35 + 0.35 * (double)(r & 3)) : 0.05);
        h_mu[r]  = 0.10 + 0.05 * (double)((r >> 2) & 3);
    }

    uint8_t *d_offs, *d_cnt;
    uint64_t *d_base0, *d_hp, *d_hn, *d_bits, *d_free, *d_best_b, *d_iso_b, *d_rng;
    int *d_card, *d_cnt1, *d_te, *d_ac, *d_bc, *d_bic;
    double *d_temp, *d_lam, *d_mu, *d_wE, *d_bis;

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
    CUDA_CHECK(cudaMalloc(&d_te, R * 4)); CUDA_CHECK(cudaMalloc(&d_ac, R * 4));
    CUDA_CHECK(cudaMalloc(&d_bc, R * 4)); CUDA_CHECK(cudaMalloc(&d_bic, R * 4));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_temp, R * 8)); CUDA_CHECK(cudaMalloc(&d_lam, R * 8));
    CUDA_CHECK(cudaMalloc(&d_mu, R * 8)); CUDA_CHECK(cudaMalloc(&d_wE, R * 8));
    CUDA_CHECK(cudaMalloc(&d_bis, R * 8));

    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_free, h_free.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_b, h_best_init.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_iso_b, h_best_init.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt, h_cnt.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_card, h_card.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt1, h_cnt1.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_te, h_te.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_ac, h_ac.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bc, h_bc.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bic, h_bic.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_lam, h_lam.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_mu, h_mu.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_wE, h_wE.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bis, h_bis.data(), R * 8, cudaMemcpyHostToDevice));

    dim3 grid_p((WORDS + 255) / 256, 64);
    build_64_spectral_planes_kernel<D, NV, WORDS><<<grid_p, 256>>>(d_hp, d_hn, 0xC716C716ULL + D);
    CUDA_CHECK(cudaDeviceSynchronize());

    int iters_ep = (D == 6) ? 1400 : ((D == 7) ? 750 : 350);
    uint64_t total_moves = 0;
    int ep = 0;
    double next_log = 10.0;
    printf("=== C3 POLISH D=%d STARTED: NV=%d DEG=%d WORDS=%d R=%d secs=%.1f seeds=%zu ===\n",
           D, NV, DEG, WORDS, R, secs, seeds.size());
    fflush(stdout);

    while (true) {
        polish_kernel<D, NV, WORDS, DEG><<<R, 256>>>(
            d_offs, d_base0, d_hp, d_hn, d_bits, d_free, d_cnt,
            d_card, d_cnt1, d_te, d_rng, d_temp, d_lam, d_mu, d_wE, d_ac,
            d_bc, d_bis, d_bic, d_best_b, d_iso_b, iters_ep, R, 1);
        CUDA_CHECK(cudaDeviceSynchronize());
        ep++;
        total_moves += (uint64_t)R * iters_ep;

        // Anneal wE upward every 2 epochs on penalty replicas so tunneling/repair sets crystallize at E=0!
        if ((ep & 1) == 0) {
            for (int r = 0; r < R; ++r) {
                if (h_ac[r]) {
                    if (h_wE[r] < 2.8) h_wE[r] += 0.12;
                    else h_wE[r] = ((r & 1) ? 0.88 : 1.35);
                }
            }
            CUDA_CHECK(cudaMemcpy(d_wE, h_wE.data(), R * 8, cudaMemcpyHostToDevice));
        }

        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (el >= next_log || el >= secs) {
            CUDA_CHECK(cudaMemcpy(h_bc.data(), d_bc, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_bic.data(), d_bic, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_te.data(), d_te, R * 4, cudaMemcpyDeviceToHost));
            int mx_c = *std::max_element(h_bc.begin(), h_bc.end());
            int mx_iso = *std::max_element(h_bic.begin(), h_bic.end());
            int n_zeroE = 0;
            for (int r = 0; r < R; ++r) if (h_te[r] == 0) n_zeroE++;
            printf("[D=%d t=%.1fs ep=%d moves=%.3e m/s=%.2e] best_0edge=%d best_iso=%d zeroE_reps=%d/%d\n",
                   D, el, ep, (double)total_moves, (double)total_moves / el, mx_c, mx_iso, n_zeroE, R);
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
    cudaFree(d_cnt); cudaFree(d_card); cudaFree(d_cnt1); cudaFree(d_te); cudaFree(d_ac);
    cudaFree(d_bc); cudaFree(d_bic); cudaFree(d_rng);
    cudaFree(d_temp); cudaFree(d_lam); cudaFree(d_mu); cudaFree(d_wE); cudaFree(d_bis);
}

int main(int argc, char **argv) {
    if (argc >= 2 && std::string(argv[1]) == "--self-check") {
        auto s5 = read_seed_pack("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d5.bin");
        auto s6 = read_seed_pack("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d6.bin");
        auto s7 = read_seed_pack("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d7.bin");
        // Test strict 0-edge (d=5,6,7) + conflict-tolerant (d=6 raw conflict) + d=8!
        run_self_check_dim<5, 16807, 263, 243>(s5[0], 0, "d=5_strict");
        run_self_check_dim<6, 117649, 1839, 729>(s6[0], 0, "d=6_strict");
        // Inject a synthetic edge into s6[0] to certify exact differential twice_E & repair!
        auto s6_conf = s6[0];
        s6_conf.push_back((s6_conf[0] + 1) % 117649);
        run_self_check_dim<6, 117649, 1839, 729>(s6_conf, 1, "d=6_conflict_repair");
        run_self_check_dim<7, 823543, 12868, 2187>(s7[0], 0, "d=7_strict");
        // Lift s7[0] into 3 non-adjacent slices of d=8 for d=8 self-check
        std::vector<int> s8_test;
        for (int sl : {0, 2, 4}) for (int v : s7[0]) s8_test.push_back(sl * 823543 + v);
        run_self_check_dim<8, 5764801, 90076, 6561>(s8_test, 0, "d=8_strict");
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
        else if (dim == 8) run_polish_mode<8, 5764801, 90076, 6561>(seed_path, out_prefix, secs, R);
        else { fprintf(stderr, "Unsupported dim %d\n", dim); return 1; }
        return 0;
    }
    fprintf(stderr, "Usage:\n  %s --self-check\n  %s --polish <6|7|8> <seeds.bin> <out_prefix> <secs> [R]\n", argv[0], argv[0]);
    return 1;
}
