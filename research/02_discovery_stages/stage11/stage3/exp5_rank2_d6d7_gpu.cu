// Stage 11 Tier 2 Rank #5 (LB Rank #2): Uncropped d=6 & d=7 RTX 4090 Engine
// Bit-Sliced Ternary XOR + POPCOUNT (mod Z/256Z) over 64 (±3 Hoffman + Cl(0,6) Bivector) Bitplanes
// Paired with Unconstrained k<=8 Superfluid Ruin-and-Refill (zero slice-balance / maxb<=3 locks).
// Usage: ./exp5_rank2_d6d7_gpu <dim 6|7> <seeds.bin> <out_prefix> <secs> <R> <target_moves>

#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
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

template <int D, int NV, int WORDS, int DEG>
__global__ void exp5_superfluid_kernel(
    const uint8_t* __restrict__ d_offs,    // [DEG * D], entries in {6, 0, 1} representing {-1, 0, +1} mod 7
    const uint64_t* __restrict__ d_base0,  // [WORDS] reference warm state for ternary Hamming XOR
    const uint64_t* __restrict__ d_hpos,   // [64 * WORDS]
    const uint64_t* __restrict__ d_hneg,   // [64 * WORDS]
    uint64_t* g_bits,                      // [R * WORDS]
    uint64_t* g_free,                      // [R * WORDS] (bit=1 iff cnt[v]==0)
    uint8_t* g_cnt,                        // [R * NV] (bounded by 2^D <= 128 < 255)
    int* g_card,
    uint64_t* g_rng,
    const double* __restrict__ d_temp,
    int* g_best_card,
    uint64_t* g_best_bits,                 // [R * WORDS]
    int iters,
    int R
) {
    int r = blockIdx.x;
    if (r >= R) return;
    int tid = threadIdx.x;
    int nthr = blockDim.x;
    int lane = tid & 31;
    int wid = tid >> 5;
    int nwarps = nthr >> 5;

    uint64_t* bits = g_bits + (size_t)r * WORDS;
    uint64_t* freeb = g_free + (size_t)r * WORDS;
    uint8_t* cnt = g_cnt + (size_t)r * NV;

    __shared__ uint64_t s_rng;
    __shared__ double s_temp;
    __shared__ int s_card, s_best, s_best_tmpl;
    __shared__ int s_sv, s_already, s_nblk, s_blk[24];
    __shared__ int s_freed_n, s_freed[256];
    __shared__ int s_undo_n, s_undo_v[64], s_undo_op[64]; // op: 0=rem, 1=add
    __shared__ int s_accept, s_new_best;
    __shared__ int s_warp_acc[8];
    __shared__ uint8_t s_c0[D];

    if (tid == 0) {
        s_rng = g_rng[r];
        s_temp = d_temp[r];
        s_card = g_card[r];
        s_best = g_best_card[r];
        s_best_tmpl = (int)(xorshift64_u(s_rng) & 63ULL);
    }
    __syncthreads();

    int pow7[D];
    pow7[D - 1] = 1;
    for (int i = D - 2; i >= 0; --i) pow7[i] = pow7[i + 1] * 7;

    auto toggle_v = [&](int v, int delta, bool record, bool collect_freed) {
        if (tid == 0) {
            if (delta > 0) {
                bits[v >> 6] |= (1ULL << (v & 63));
                s_card++;
            } else {
                bits[v >> 6] &= ~(1ULL << (v & 63));
                s_card--;
            }
            if (record && s_undo_n < 64) {
                s_undo_v[s_undo_n] = v;
                s_undo_op[s_undo_n] = (delta > 0) ? 1 : 0;
                s_undo_n++;
            }
            int tmp = v;
            for (int i = D - 1; i >= 0; --i) {
                s_c0[i] = (uint8_t)(tmp % 7);
                tmp /= 7;
            }
        }
        __syncthreads();

        for (int k = tid; k < DEG; k += nthr) {
            int nid = 0;
            const uint8_t* ok = d_offs + k * D;
            #pragma unroll
            for (int i = 0; i < D; ++i) {
                int s = (int)s_c0[i] + (int)ok[i];
                if (s >= 7) s -= 7;
                nid += s * pow7[i];
            }
            uint8_t ov = cnt[nid];
            uint8_t nv = (uint8_t)((int)ov + delta);
            cnt[nid] = nv;
            if (ov == 0 && nv > 0) {
                atomicAnd((unsigned long long*)&freeb[nid >> 6], ~(1ULL << (nid & 63)));
            } else if (ov > 0 && nv == 0) {
                atomicOr((unsigned long long*)&freeb[nid >> 6], (1ULL << (nid & 63)));
                if (collect_freed) {
                    int fi = atomicAdd(&s_freed_n, 1);
                    if (fi < 256) s_freed[fi] = nid;
                }
            }
        }
        __syncthreads();
    };

    for (int it = 0; it < iters; ++it) {
        // Every 150 steps: score current ternary (bits XOR base0) against 64 (±3 Hoffman + Cl(0,6)) bitplanes mod Z/256Z
        if ((it % 150) == 0) {
            uint8_t best_res = 0;
            int best_m = 0;
            for (int m = 0; m < 64; ++m) {
                const uint64_t* hp = d_hpos + (size_t)m * WORDS;
                const uint64_t* hn = d_hneg + (size_t)m * WORDS;
                int acc = 0;
                for (int w = tid; w < WORDS; w += nthr) {
                    uint64_t a = bits[w], bv = d_base0[w];
                    uint64_t tp = a & ~bv, tn = bv & ~a;
                    acc += __popcll((tp & hp[w]) | (tn & hn[w])) - __popcll((tp & hn[w]) | (tn & hp[w]));
                }
                for (int off = 16; off > 0; off >>= 1) acc += __shfl_down_sync(0xffffffff, acc, off);
                if (lane == 0) s_warp_acc[wid] = acc;
                __syncthreads();
                if (tid == 0) {
                    int tot = 0;
                    for (int w = 0; w < nwarps; ++w) tot += s_warp_acc[w];
                    uint8_t z = (uint8_t)(tot & 0xFF);
                    uint8_t f = (z > 128) ? (256 - z) : z;
                    if (f >= best_res) { best_res = f; best_m = m; }
                }
                __syncthreads();
            }
            if (tid == 0) s_best_tmpl = best_m;
            __syncthreads();
        }

        if (tid == 0) {
            uint64_t rv = xorshift64_u(s_rng);
            int sv = (int)(rv % (uint64_t)NV);
            // 30% of proposals target positive ±3 Cl(0,6) Hoffman crests outside bits
            if (((xorshift64_u(s_rng) & 3ULL) == 0)) {
                const uint64_t* hp = d_hpos + (size_t)s_best_tmpl * WORDS;
                for (int tr = 0; tr < 6; ++tr) {
                    int wi = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS);
                    uint64_t cand = hp[wi] & ~bits[wi];
                    if (wi == WORDS - 1) cand &= ((1ULL << (NV - 64 * (WORDS - 1))) - 1ULL);
                    if (cand) { sv = wi * 64 + __ffsll(cand) - 1; break; }
                }
            }
            s_sv = sv;
            s_already = ((bits[sv >> 6] >> (sv & 63)) & 1ULL) ? 1 : 0;
            int tmp = sv;
            for (int i = D - 1; i >= 0; --i) { s_c0[i] = (uint8_t)(tmp % 7); tmp /= 7; }
            s_nblk = 0;
            s_freed_n = 0;
            s_undo_n = 0;
        }
        __syncthreads();

        int orig_card = s_card;
        if (s_already) {
            if (tid == 0) { s_blk[0] = s_sv; s_nblk = 1; }
            __syncthreads();
        } else {
            for (int k = tid; k < DEG; k += nthr) {
                int nid = 0;
                const uint8_t* ok = d_offs + k * D;
                #pragma unroll
                for (int i = 0; i < D; ++i) {
                    int s = (int)s_c0[i] + (int)ok[i];
                    if (s >= 7) s -= 7;
                    nid += s * pow7[i];
                }
                if ((bits[nid >> 6] >> (nid & 63)) & 1ULL) {
                    int bi = atomicAdd(&s_nblk, 1);
                    if (bi < 24) s_blk[bi] = nid;
                }
            }
            __syncthreads();
        }

        // Unconstrained k <= 8 superfluid ruin-and-refill!
        if (!s_already && s_nblk > 8) continue;

        int nb = s_nblk;
        for (int bi = 0; bi < nb; ++bi) {
            toggle_v(s_blk[bi], -1, true, true);
        }
        if (!s_already) {
            toggle_v(s_sv, +1, true, false);
        }

        // Phase A Refill: Consume newly freed neighborhood slots first! (prefer positive hpos bits on pass 0)
        int fn = s_freed_n;
        if (fn > 256) fn = 256;
        int start_f = 0;
        if (tid == 0 && fn > 0) start_f = (int)(xorshift64_u(s_rng) % (uint64_t)fn);
        __syncthreads();
        if (tid == 0) s_warp_acc[0] = start_f;
        __syncthreads();
        start_f = s_warp_acc[0];

        const uint64_t* hp_act = d_hpos + (size_t)s_best_tmpl * WORDS;
        for (int pass = 0; pass < 2 && s_undo_n < 60; ++pass) {
            for (int fi = 0; fi < fn && s_undo_n < 60; ++fi) {
                int fv = s_freed[(start_f + fi) % fn];
                if (pass == 0 && !((hp_act[fv >> 6] >> (fv & 63)) & 1ULL)) continue;
                if ((freeb[fv >> 6] >> (fv & 63)) & 1ULL) {
                    toggle_v(fv, +1, true, false);
                }
            }
        }

        // Phase B Refill: Fast cyclic block scan across g_free words to fill any global slacks
        if (s_undo_n < 60 && (it % 4 == 0 || s_card >= orig_card - 1)) {
            int w0 = 0;
            if (tid == 0) w0 = (int)(xorshift64_u(s_rng) % (uint64_t)WORDS);
            __syncthreads();
            if (tid == 0) s_warp_acc[0] = w0;
            __syncthreads();
            w0 = s_warp_acc[0];

            int stride_blocks = (WORDS + nthr - 1) / nthr;
            int chunk_step = (stride_blocks > 32) ? 32 : stride_blocks;
            for (int sb = 0; sb < chunk_step && s_undo_n < 60; ++sb) {
                int wi = (w0 + sb * nthr + tid) % WORDS;
                uint64_t fw = freeb[wi];
                if (wi == WORDS - 1) fw &= ((1ULL << (NV - 64 * (WORDS - 1))) - 1ULL);
                int cand_v = fw ? (wi * 64 + __ffsll(fw) - 1) : -1;

                // Gather across warp via ballot
                unsigned msk = __ballot_sync(0xffffffff, cand_v >= 0);
                if (lane == 0) s_warp_acc[wid] = (int)msk;
                __syncthreads();

                for (int w_idx = 0; w_idx < nwarps && s_undo_n < 60; ++w_idx) {
                    unsigned wmsk = (unsigned)s_warp_acc[w_idx];
                    while (wmsk && s_undo_n < 60) {
                        int ln = __ffs(wmsk) - 1;
                        wmsk &= ~(1u << ln);
                        int src_t = w_idx * 32 + ln;
                        // Write chosen candidate to shared slot via tid == src_t
                        if (tid == src_t) s_freed[0] = cand_v;
                        __syncthreads();
                        int cv = s_freed[0];
                        __syncthreads();
                        if (cv >= 0 && ((freeb[cv >> 6] >> (cv & 63)) & 1ULL)) {
                            toggle_v(cv, +1, true, false);
                        }
                    }
                }
            }
        }

        if (tid == 0) {
            int dC = s_card - orig_card;
            bool acc = (dC >= 0);
            if (!acc && s_temp > 1e-6) {
                double u01 = (double)((xorshift64_u(s_rng) >> 11) + 1ULL) / 9007199254740992.0;
                double p = exp((double)dC / s_temp);
                if (u01 < p) acc = true;
            }
            s_accept = acc ? 1 : 0;
            s_new_best = (acc && s_card > s_best) ? 1 : 0;
            if (s_new_best) s_best = s_card;
        }
        __syncthreads();

        if (s_new_best) {
            uint64_t* dst = g_best_bits + (size_t)r * WORDS;
            for (int w = tid; w < WORDS; w += nthr) dst[w] = bits[w];
            if (tid == 0) g_best_card[r] = s_best;
            __syncthreads();
        }
        if (!s_accept) {
            int nu = s_undo_n;
            for (int ui = nu - 1; ui >= 0; --ui) {
                toggle_v(s_undo_v[ui], (s_undo_op[ui] == 1) ? -1 : +1, false, false);
            }
        }
        __syncthreads();
    }

    if (tid == 0) {
        g_rng[r] = s_rng;
        g_card[r] = s_card;
        g_best_card[r] = s_best;
    }
}

template <int D, int NV, int WORDS, int DEG>
int run_dim(const char* seeds_path, const char* out_prefix, double max_secs, int R, double target_moves) {
    // Build offset array in {6, 0, 1}
    std::vector<uint8_t> h_offs(DEG * D);
    for (int k = 0; k < DEG; ++k) {
        int tmp = k;
        for (int i = D - 1; i >= 0; --i) {
            int d = (tmp % 3) - 1;
            h_offs[k * D + i] = (uint8_t)((d + 7) % 7);
            tmp /= 3;
        }
    }

    // Build 64 (±3 Hoffman + Cl(0,6) bivector) bitplanes on host
    std::vector<uint64_t> h_hpos(64 * WORDS, 0ULL), h_hneg(64 * WORDS, 0ULL);
    uint64_t hs = 0x9E3779B97F4A7C15ULL + (uint64_t)D * 997ULL;
    const double ang3 = 6.2831853071795864769 * 3.0 / 7.0;
    for (int m = 0; m < 64; ++m) {
        int mode = m % 3;
        int w_l[D];
        for (int i = 0; i < D; ++i) w_l[i] = ((int)(xorshift64_u(hs) & 1ULL)) ? 1 : -1;
        double skew[D][D] = {{0}};
        for (int i = 0; i < D; ++i) for (int j = i + 1; j < D; ++j) {
            double v = ((double)(int64_t)(xorshift64_u(hs) & 0xFFFFULL) / 32768.0) - 1.0;
            skew[i][j] = v;
        }
        double ph = (double)(xorshift64_u(hs) & 0xFFFFULL) * (6.2831853 / 65536.0);
        double c3[7], s3[7], c3ph[7];
        for (int x = 0; x < 7; ++x) {
            c3[x] = cos(ang3 * x);
            s3[x] = sin(ang3 * x);
            c3ph[x] = cos(ang3 * x + ph);
        }
        for (int v = 0; v < NV; ++v) {
            int c[D], tmp = v;
            for (int i = D - 1; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
            double val = 0.0;
            if (mode == 0 || mode == 2) {
                for (int i = 0; i < D; ++i) val += w_l[i] * c3ph[c[i]];
            }
            if (mode == 1 || mode == 2) {
                for (int i = 0; i < D; ++i) for (int j = i + 1; j < D; ++j) {
                    val += 0.65 * skew[i][j] * (s3[c[i]] * c3[c[j]] - c3[c[i]] * s3[c[j]]);
                }
            }
            double dead = (mode == 1) ? 1.1 : 1.4;
            if (val > dead) h_hpos[(size_t)m * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            else if (val < -dead) h_hneg[(size_t)m * WORDS + (v >> 6)] |= (1ULL << (v & 63));
        }
    }

    FILE* fs = fopen(seeds_path, "rb");
    if (!fs) { fprintf(stderr, "Cannot open %s\n", seeds_path); return 1; }
    int n_seeds = 0;
    if (fread(&n_seeds, 4, 1, fs) != 1) return 1;
    std::vector<std::vector<int>> seeds(n_seeds);
    for (int i = 0; i < n_seeds; ++i) {
        int l = 0;
        if (fread(&l, 4, 1, fs) != 1) return 1;
        seeds[i].resize(l);
        if (l > 0 && fread(seeds[i].data(), 4, l, fs) != (size_t)l) return 1;
    }
    fclose(fs);

    int pow7[D];
    pow7[D - 1] = 1;
    for (int i = D - 2; i >= 0; --i) pow7[i] = pow7[i + 1] * 7;

    std::vector<uint64_t> h_bits((size_t)R * WORDS, 0ULL), h_free((size_t)R * WORDS, 0ULL), h_best_bits((size_t)R * WORDS, 0ULL);
    std::vector<uint8_t> h_cnt((size_t)R * NV, 0);
    std::vector<int> h_card(R, 0), h_best_card(R, 0);
    std::vector<uint64_t> h_rng(R);
    std::vector<double> h_temp(R, 0.35);

    for (int r = 0; r < R; ++r) {
        const auto& sd = seeds[r % n_seeds];
        h_rng[r] = 0x9e3779b97f4a7c15ULL * (uint64_t)(r + 71) ^ 0xD1B54A32D192ED03ULL;
        h_card[r] = (int)sd.size();
        h_best_card[r] = h_card[r];
        for (int v : sd) {
            h_bits[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
            int c[D], tmp = v;
            for (int i = D - 1; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
            for (int k = 0; k < DEG; ++k) {
                int nid = 0;
                for (int i = 0; i < D; ++i) {
                    int s = c[i] + h_offs[k * D + i];
                    if (s >= 7) s -= 7;
                    nid += s * pow7[i];
                }
                h_cnt[(size_t)r * NV + nid]++;
            }
        }
        for (int v = 0; v < NV; ++v) {
            if (h_cnt[(size_t)r * NV + v] == 0) h_free[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
        }
        memcpy(h_best_bits.data() + (size_t)r * WORDS, h_bits.data() + (size_t)r * WORDS, WORDS * 8);
    }

    uint8_t *d_offs, *d_cnt;
    uint64_t *d_base0, *d_hpos, *d_hneg, *d_bits, *d_free, *d_best_bits, *d_rng;
    int *d_card, *d_best_card;
    double *d_temp;

    CUDA_CHECK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    CUDA_CHECK(cudaMalloc(&d_offs, DEG * D));
    CUDA_CHECK(cudaMalloc(&d_base0, WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_hpos, 64 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_hneg, 64 * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_free, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_cnt, (size_t)R * NV));
    CUDA_CHECK(cudaMalloc(&d_card, R * 4));
    CUDA_CHECK(cudaMalloc(&d_best_card, R * 4));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_temp, R * 8));

    CUDA_CHECK(cudaMemcpy(d_offs, h_offs.data(), DEG * D, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_base0, h_bits.data(), WORDS * 8, cudaMemcpyHostToDevice)); // seed #0
    CUDA_CHECK(cudaMemcpy(d_hpos, h_hpos.data(), 64 * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_hneg, h_hneg.data(), 64 * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_free, h_free.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_best_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt, h_cnt.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_card, h_card.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_card, h_best_card.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));

    int block_threads = (D == 6) ? 64 : 128;
    int iters_per_launch = (D == 6) ? 1500 : 1200;
    printf("=== EXP5 GPU D=%d STARTED: NV=%d DEG=%d WORDS=%d R=%d thr=%d secs=%.1f target_moves=%.2e ===\n",
           D, NV, DEG, WORDS, R, block_threads, max_secs, target_moves);
    fflush(stdout);

    auto t_start = std::chrono::steady_clock::now();
    auto t_last = t_start;
    int epoch = 0, g_best = 0, g_best_r = 0;

    while (true) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        double moves = (double)epoch * (double)iters_per_launch * (double)R;
        if (elapsed >= max_secs || (target_moves > 0 && moves >= target_moves)) break;
        double cyc = fmod(elapsed, 45.0) / 45.0;
        for (int r = 0; r < R; ++r) {
            double ladder = 0.08 * pow(28.0, (r % 16) / 15.0);
            h_temp[r] = ladder * (0.08 + 0.92 * (1.0 - cyc));
        }
        CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));
        exp5_superfluid_kernel<D, NV, WORDS, DEG><<<R, block_threads>>>(
            d_offs, d_base0, d_hpos, d_hneg, d_bits, d_free, d_cnt, d_card, d_rng, d_temp,
            d_best_card, d_best_bits, iters_per_launch, R
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        epoch++;

        double since = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_last).count();
        if (since >= 15.0 || epoch == 1) {
            t_last = std::chrono::steady_clock::now();
            CUDA_CHECK(cudaMemcpy(h_best_card.data(), d_best_card, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_card.data(), d_card, R * 4, cudaMemcpyDeviceToHost));
            for (int r = 0; r < R; ++r) {
                if (h_best_card[r] > g_best) { g_best = h_best_card[r]; g_best_r = r; }
            }
            int mn = *std::min_element(h_card.begin(), h_card.end());
            double mv = (double)epoch * (double)iters_per_launch * (double)R;
            printf("[D=%d t=%.1fs ep=%d moves=%.3e m/s=%.2e] best=%d (r=%d) min_cur=%d\n",
                   D, elapsed, epoch, mv, mv / std::max(0.01, elapsed), g_best, g_best_r, mn);
            fflush(stdout);
        }
    }

    double tot_elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    double tot_moves = (double)epoch * (double)iters_per_launch * (double)R;
    CUDA_CHECK(cudaMemcpy(h_best_card.data(), d_best_card, R * 4, cudaMemcpyDeviceToHost));
    for (int r = 0; r < R; ++r) {
        if (h_best_card[r] > g_best) { g_best = h_best_card[r]; g_best_r = r; }
    }
    std::vector<uint64_t> win(WORDS);
    CUDA_CHECK(cudaMemcpy(win.data(), d_best_bits + (size_t)g_best_r * WORDS, WORDS * 8, cudaMemcpyDeviceToHost));

    std::vector<int> out_ids;
    for (int v = 0; v < NV; ++v) {
        if ((win[v >> 6] >> (v & 63)) & 1ULL) out_ids.push_back(v);
    }

    // Host zero-float pairwise edge verification
    std::vector<int> coords((size_t)out_ids.size() * D);
    for (size_t i = 0; i < out_ids.size(); ++i) {
        int tmp = out_ids[i];
        for (int k = D - 1; k >= 0; --k) { coords[i * D + k] = tmp % 7; tmp /= 7; }
    }
    for (size_t i = 0; i < out_ids.size(); ++i) {
        for (size_t j = i + 1; j < out_ids.size(); ++j) {
            bool adj = true;
            for (int k = 0; k < D; ++k) {
                int diff = abs(coords[i * D + k] - coords[j * D + k]);
                if (diff > 3) diff = 7 - diff;
                if (diff >= 2) { adj = false; break; }
            }
            if (adj) {
                fprintf(stderr, "FATAL D=%d pairwise check failed at %zu vs %zu\n", D, i, j);
                return 1;
            }
        }
    }

    std::string out_json = std::string(out_prefix) + ".json";
    FILE* fj = fopen(out_json.c_str(), "w");
    fprintf(fj, "{\"dim\": %d, \"elapsed_s\": %.3f, \"total_moves\": %.0f, \"moves_per_sec\": %.1f, \"best_card\": %d, \"verified_edges\": 0, \"best_rep\": %d}\n",
            D, tot_elapsed, tot_moves, tot_moves / std::max(0.01, tot_elapsed), (int)out_ids.size(), g_best_r);
    fclose(fj);

    printf("=== EXP5 D=%d DONE [t=%.2fs moves=%.3e m/s=%.2e] VERIFIED card=%d (0 edges, rep=%d) ===\n",
           D, tot_elapsed, tot_moves, tot_moves / std::max(0.01, tot_elapsed), (int)out_ids.size(), g_best_r);
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s <6|7> <seeds.bin> <out_prefix> <secs> <R> <target_moves>\n", argv[0]);
        return 1;
    }
    int dim = atoi(argv[1]);
    if (dim == 6) return run_dim<6, 117649, 1839, 729>(argv[2], argv[3], atof(argv[4]), atoi(argv[5]), atof(argv[6]));
    if (dim == 7) return run_dim<7, 823543, 12868, 2187>(argv[2], argv[3], atof(argv[4]), atoi(argv[5]), atof(argv[6]));
    fprintf(stderr, "Invalid dim %d\n", dim);
    return 1;
}
