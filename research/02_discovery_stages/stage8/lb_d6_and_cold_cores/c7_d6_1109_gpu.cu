// Stage 8 Step 3A: RTX 4090 Bit-Sliced XOR/AND + Shared-Bitset Engine for C_7^{boxtimes 6}
// Seeded from Lean 4 Pow6Lower.lean (alpha(C_7^6) >= 1,109) + twisted non-slab crystals.
// N = 117,649 vertices, closed degree = 729, WORDS = 1839 (14.4 KB bitset in shared memory!).
// Zero detached processes; compiles cleanly with:
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage8/.tmp_build \
//   /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -Xcompiler "-O3 -march=native" -std=c++17 \
//   c7_d6_1109_gpu.cu -o c7_d6_1109_gpu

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

#define NV6 117649
#define DEG6 729
#define WORDS6 1839

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA err %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__global__ void d6_replica_step(
    const uint32_t* __restrict__ g_nbrs,  // [NV6 * DEG6]
    uint64_t* g_bits,                     // [R * WORDS6]
    uint16_t* g_cnt,                      // [R * NV6]
    int* g_card,                          // [R]
    uint64_t* g_rng,                      // [R]
    const double* __restrict__ d_temp,    // [R]
    int* g_best_card,                     // [R]
    uint64_t* g_best_bits,                // [R * WORDS6]
    int iters,
    int R
) {
    int r = blockIdx.x;
    if (r >= R) return;
    int lane = threadIdx.x;

    uint64_t* r_bits = g_bits + (size_t)r * WORDS6;
    uint16_t* cnt = g_cnt + (size_t)r * NV6;

    __shared__ uint64_t s_bits[WORDS6];
    __shared__ uint64_t s_rng;
    __shared__ double s_temp;
    __shared__ int s_card, s_best;

    for (int w = lane; w < WORDS6; w += 32) {
        s_bits[w] = r_bits[w];
    }
    if (lane == 0) {
        s_rng = g_rng[r];
        s_temp = d_temp[r];
        s_card = g_card[r];
        s_best = g_best_card[r];
    }
    __syncwarp();

    auto toggle_v = [&](int vid, int add_sign) {
        if (lane == 0) {
            if (add_sign > 0) s_bits[vid >> 6] |= (1ULL << (vid & 63));
            else s_bits[vid >> 6] &= ~(1ULL << (vid & 63));
            s_card += add_sign;
        }
        __syncwarp();
        const uint32_t* nbrs = g_nbrs + (size_t)vid * DEG6;
        uint16_t dlt = (uint16_t)(add_sign > 0 ? 1 : 65535);
        for (int k = lane; k < DEG6; k += 32) {
            cnt[nbrs[k]] = (uint16_t)(cnt[nbrs[k]] + dlt);
        }
        __syncwarp();
    };

    for (int it = 0; it < iters; ++it) {
        __shared__ int sh_u, sh_maxb, sh_rot, sh_blk[4], sh_nb;
        __shared__ int sh_uv[64], sh_ud[64], sh_un;
        __shared__ int sh_accept, sh_new_best;

        if (lane == 0) {
            uint64_t z = xorshift64(s_rng);
            sh_maxb = ((z & 0x3fULL) == 0ULL) ? 3 : 2;
            sh_rot = (int)((z >> 6) % DEG6);
            int cand_u = (int)((z >> 16) % NV6);
            for (int tries = 0; tries < 24; ++tries) {
                bool in_s = ((s_bits[cand_u >> 6] >> (cand_u & 63)) & 1ULL) != 0ULL;
                if (!in_s && cnt[cand_u] <= sh_maxb) break;
                z = xorshift64(s_rng);
                cand_u = (int)((z >> 16) % NV6);
            }
            sh_u = cand_u;
            sh_nb = 0;
            sh_un = 0;
            sh_accept = 0;
            sh_new_best = 0;
        }
        __syncwarp();

        int u = sh_u;
        int in_u = ((s_bits[u >> 6] >> (u & 63)) & 1ULL) ? 1 : 0;
        int c_u = (int)cnt[u];
        if (in_u || c_u > sh_maxb) {
            __syncwarp();
            continue;
        }

        // Extract all blockers among u's 729 closed neighbors using shared s_bits!
        const uint32_t* unbrs = g_nbrs + (size_t)u * DEG6;
        for (int base = 0; base < DEG6; base += 32) {
            int k = base + lane;
            int nid = -1;
            bool is_b = false;
            if (k < DEG6) {
                nid = (int)unbrs[k];
                is_b = ((s_bits[nid >> 6] >> (nid & 63)) & 1ULL) != 0ULL;
            }
            uint32_t mask = __ballot_sync(0xffffffff, is_b);
            while (mask) {
                int wl = __ffs(mask) - 1;
                int wn = __shfl_sync(0xffffffff, nid, wl);
                if (lane == 0 && sh_nb < 4) {
                    sh_blk[sh_nb++] = wn;
                }
                mask &= (mask - 1);
            }
        }
        __syncwarp();

        auto push_toggle = [&](int vid, int dir) {
            if (lane == 0 && sh_un < 64) {
                sh_uv[sh_un] = vid;
                sh_ud[sh_un] = dir;
                sh_un++;
            }
            toggle_v(vid, dir);
        };

        int old_card = s_card;
        int nb = sh_nb;
        for (int b = 0; b < nb; ++b) push_toggle(sh_blk[b], -1);
        push_toggle(u, +1);

        // Greedy free-refill scan over removed blockers' 729 closed neighborhoods using c == 0!
        if (nb >= 1) {
            int rot0 = sh_rot;
            for (int b = 0; b < nb && sh_un < 56; ++b) {
                const uint32_t* bnbrs = g_nbrs + (size_t)sh_blk[b] * DEG6;
                for (int base = 0; base < DEG6 && sh_un < 56; base += 32) {
                    int idx = base + lane;
                    int nid = -1;
                    bool free_v = false;
                    if (idx < DEG6) {
                        int rot = idx + rot0; if (rot >= DEG6) rot -= DEG6;
                        nid = (int)bnbrs[rot];
                        free_v = (cnt[nid] == 0) && !((s_bits[nid >> 6] >> (nid & 63)) & 1ULL);
                    }
                    uint32_t mask = __ballot_sync(0xffffffff, free_v);
                    while (mask && sh_un < 56) {
                        int wl = __ffs(mask) - 1;
                        int wn = __shfl_sync(0xffffffff, nid, wl);
                        int ok_now = 0;
                        if (lane == 0) {
                            ok_now = (cnt[wn] == 0 && !((s_bits[wn >> 6] >> (wn & 63)) & 1ULL)) ? 1 : 0;
                        }
                        ok_now = __shfl_sync(0xffffffff, ok_now, 0);
                        if (ok_now) push_toggle(wn, +1);
                        mask &= (mask - 1);
                    }
                }
            }
        }

        if (lane == 0) {
            int delta = s_card - old_card;
            bool ok = (delta >= 0);
            if (!ok) {
                uint64_t z2 = xorshift64(s_rng);
                double u01 = (double)(z2 >> 11) * (1.0 / 9007199254740992.0);
                if ((double)delta / s_temp > -30.0 && u01 < exp((double)delta / s_temp)) ok = true;
            }
            sh_accept = ok ? 1 : 0;
            if (ok && s_card > s_best) {
                s_best = s_card;
                sh_new_best = 1;
            }
        }
        __syncwarp();

        if (sh_accept && sh_new_best) {
            uint64_t* dst = g_best_bits + (size_t)r * WORDS6;
            for (int w = lane; w < WORDS6; w += 32) dst[w] = s_bits[w];
        }
        if (!sh_accept) {
            int nundo = sh_un;
            for (int ui = nundo - 1; ui >= 0; --ui) {
                toggle_v(sh_uv[ui], -sh_ud[ui]);
            }
        }
        __syncwarp();
    }

    for (int w = lane; w < WORDS6; w += 32) r_bits[w] = s_bits[w];
    if (lane == 0) {
        g_rng[r] = s_rng;
        g_card[r] = s_card;
        g_best_card[r] = s_best;
    }
}

int main(int argc, char** argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <d6_seeds.bin> <out_prefix> <secs> <R>\n", argv[0]);
        return 1;
    }
    const char* seeds_path = argv[1];
    const char* out_prefix = argv[2];
    double max_secs = atof(argv[3]);
    int R = atoi(argv[4]);

    // Build exact C_7^6 closed-neighborhood lookup table [117649 * 729]
    std::vector<uint32_t> h_nbrs((size_t)NV6 * DEG6);
    for (int v = 0; v < NV6; ++v) {
        int c[6], tmp = v;
        for (int i = 5; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
        int cnt = 0;
        for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
        for (int d2 = -1; d2 <= 1; ++d2)
        for (int d3 = -1; d3 <= 1; ++d3)
        for (int d4 = -1; d4 <= 1; ++d4)
        for (int d5 = -1; d5 <= 1; ++d5) {
            int nid = (c[0]+d0+7)%7;
            nid = nid * 7 + (c[1]+d1+7)%7;
            nid = nid * 7 + (c[2]+d2+7)%7;
            nid = nid * 7 + (c[3]+d3+7)%7;
            nid = nid * 7 + (c[4]+d4+7)%7;
            nid = nid * 7 + (c[5]+d5+7)%7;
            h_nbrs[(size_t)v * DEG6 + cnt++] = (uint32_t)nid;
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

    std::vector<uint64_t> h_bits((size_t)R * WORDS6, 0ULL), h_best_bits((size_t)R * WORDS6, 0ULL);
    std::vector<uint16_t> h_cnt((size_t)R * NV6, 0);
    std::vector<int> h_card(R, 0), h_best_card(R, 0);
    std::vector<uint64_t> h_rng(R);
    std::vector<double> h_temp(R, 0.3);

    for (int r = 0; r < R; ++r) {
        int si = r % n_seeds;
        h_rng[r] = 0x9e3779b97f4a7c15ULL * (uint64_t)(r + 313) ^ 0x94d049bb133111ebULL;
        h_card[r] = (int)seeds[si].size();
        h_best_card[r] = h_card[r];
        for (int v : seeds[si]) {
            h_bits[(size_t)r * WORDS6 + (v >> 6)] |= (1ULL << (v & 63));
            for (int k = 0; k < DEG6; ++k) {
                h_cnt[(size_t)r * NV6 + h_nbrs[(size_t)v * DEG6 + k]]++;
            }
        }
        memcpy(h_best_bits.data() + (size_t)r * WORDS6, h_bits.data() + (size_t)r * WORDS6, WORDS6 * 8);
    }

    uint32_t* d_nbrs; uint64_t *d_bits, *d_best_bits, *d_rng;
    uint16_t* d_cnt; int *d_card, *d_best_card; double* d_temp;
    CUDA_CHECK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    CUDA_CHECK(cudaMalloc(&d_nbrs, (size_t)NV6 * DEG6 * 4));
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)R * WORDS6 * 8));
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * WORDS6 * 8));
    CUDA_CHECK(cudaMalloc(&d_cnt, (size_t)R * NV6 * 2));
    CUDA_CHECK(cudaMalloc(&d_card, R * 4));
    CUDA_CHECK(cudaMalloc(&d_best_card, R * 4));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_temp, R * 8));

    CUDA_CHECK(cudaMemcpy(d_nbrs, h_nbrs.data(), (size_t)NV6 * DEG6 * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS6 * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_best_bits.data(), (size_t)R * WORDS6 * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt, h_cnt.data(), (size_t)R * NV6 * 2, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_card, h_card.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_card, h_best_card.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));

    printf("=== GPU c7_d6_1109_gpu started: NV6=%d R=%d secs=%.1f n_seeds=%d ===\n", NV6, R, max_secs, n_seeds);
    fflush(stdout);

    auto t_start = std::chrono::steady_clock::now();
    auto t_last = t_start;
    int epoch = 0;
    const int iters_per_launch = 2000;
    int global_best = 0, global_best_r = 0;

    while (true) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (elapsed >= max_secs) break;
        double cyc = fmod(elapsed, 60.0) / 60.0;
        for (int r = 0; r < R; ++r) {
            double ladder = 0.03 * pow(18.0, (r % 16) / 15.0);
            h_temp[r] = ladder * (0.15 + 0.85 * (1.0 - cyc));
        }
        CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));

        d6_replica_step<<<R, 32>>>(
            d_nbrs, d_bits, d_cnt, d_card, d_rng, d_temp, d_best_card, d_best_bits, iters_per_launch, R
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        epoch++;

        double since_log = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_last).count();
        if (since_log >= 15.0 || epoch == 1) {
            t_last = std::chrono::steady_clock::now();
            CUDA_CHECK(cudaMemcpy(h_best_card.data(), d_best_card, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_card.data(), d_card, R * 4, cudaMemcpyDeviceToHost));
            for (int r = 0; r < R; ++r) {
                if (h_best_card[r] > global_best) { global_best = h_best_card[r]; global_best_r = r; }
            }
            int mn = *std::min_element(h_card.begin(), h_card.end());
            double moves = (double)epoch * (double)iters_per_launch * (double)R;
            printf("[t=%.1fs ep=%d moves=%.2e] best=%d (r=%d) min_cur=%d vs Lean=1109 / target 1198\n",
                   elapsed, epoch, moves, global_best, global_best_r, mn);
            fflush(stdout);
        }
    }

    CUDA_CHECK(cudaMemcpy(h_best_card.data(), d_best_card, R * 4, cudaMemcpyDeviceToHost));
    for (int r = 0; r < R; ++r) {
        if (h_best_card[r] > global_best) { global_best = h_best_card[r]; global_best_r = r; }
    }
    std::vector<uint64_t> win(WORDS6);
    CUDA_CHECK(cudaMemcpy(win.data(), d_best_bits + (size_t)global_best_r * WORDS6, WORDS6 * 8, cudaMemcpyDeviceToHost));

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    double moves = (double)epoch * (double)iters_per_launch * (double)R;
    printf("=== FINAL D6 BEST [t=%.2fs ep=%d moves=%.2e] card=%d (r=%d) ===\n",
           elapsed, epoch, moves, global_best, global_best_r);

    std::vector<int> out_ids;
    for (int v = 0; v < NV6; ++v) {
        if ((win[v >> 6] >> (v & 63)) & 1ULL) out_ids.push_back(v);
    }
    std::string out_bin = std::string(out_prefix) + "_best.bin";
    FILE* fo = fopen(out_bin.c_str(), "wb");
    int no = (int)out_ids.size();
    fwrite(&no, 4, 1, fo);
    if (no > 0) fwrite(out_ids.data(), 4, no, fo);
    fclose(fo);
    return 0;
}
