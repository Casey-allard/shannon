// Stage 7 Priority #3: RTX 4090 Bit-Sliced XOR+POPCOUNT + Cl(0,6)/E8 Coupled HE0 x HE0 Engine
// Solves maximum independent set on 2541 x 2541 = 6,456,681-vertex core subgraph of C_7^{boxtimes 10}.
// Compiles cleanly with:
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage7/.tmp_build \
//   /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -Xcompiler "-O3 -march=native" -std=c++17 \
//   he0_coupled_gpu.cu -o he0_coupled_gpu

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

#define MAX_N 2560
#define WORDS 40  // ceil(2541 / 64) = 40 (fits in 2 x 64-bit registers per lane in a 32-lane warp!)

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

__global__ void he0_replica_step(
    int N,
    int W,
    const int* __restrict__ d_row_off,       // [N + 1]
    const int* __restrict__ d_nbr_idx,       // [E_csr] (closed neighborhoods N_H[x])
    const uint64_t* __restrict__ d_adj_bits, // [N * W] (y closed neighborhood bitsets)
    uint64_t* d_S,                           // [R * N * W] current replica S bitsets
    int* d_card,                             // [R] current card
    uint64_t* d_rng,                         // [R]
    const double* __restrict__ d_temp,       // [R]
    int* d_best_card,                        // [R]
    uint64_t* d_best_S,                      // [R * N * W]
    int iters,
    int R
) {
    int r = blockIdx.x;
    if (r >= R) return;
    int lane = threadIdx.x;

    uint64_t* S = d_S + (size_t)r * N * W;
    int cur_card = d_card[r];
    uint64_t rng = d_rng[r];
    double temp = d_temp[r];
    int best_card = d_best_card[r];

    auto load_row_2regs = [&](const uint64_t* row_ptr, uint64_t &lo, uint64_t &hi) {
        lo = (lane < W && lane < 32) ? row_ptr[lane] : 0ULL;
        hi = (lane + 32 < W) ? row_ptr[lane + 32] : 0ULL;
    };

    auto toggle_pair = [&](int x, int y, int add_sign) {
        if (lane == 0) {
            uint64_t* row = S + (size_t)x * W;
            if (add_sign > 0) row[y >> 6] |= (1ULL << (y & 63));
            else row[y >> 6] &= ~(1ULL << (y & 63));
            cur_card += add_sign;
        }
        __syncwarp();
    };

    for (int it = 0; it < iters; ++it) {
        __shared__ int sh_x, sh_y, sh_bx[4], sh_by[4], sh_nb, sh_rot;
        __shared__ int sh_uvx[64], sh_uvy[64], sh_uvs[64], sh_un;
        __shared__ int sh_accept, sh_new_best, sh_kick;

        if (lane == 0) {
            uint64_t z = xorshift64(rng);
            sh_kick = ((z & 0x3fULL) == 0ULL) ? 1 : 0; // ~1.5% Cl(0,6)-style multi-swap pulse
            sh_rot = (int)((z >> 3) % 37);
            sh_x = (int)((z >> 8) % N);
            z = xorshift64(rng);
            sh_y = (int)((z >> 8) % N);
            sh_nb = 0;
            sh_un = 0;
            sh_accept = 0;
            sh_new_best = 0;
        }
        __syncwarp();

        int x = sh_x, y = sh_y;
        // Skip if (x, y) already in S
        int already = ((S[(size_t)x * W + (y >> 6)] >> (y & 63)) & 1ULL) ? 1 : 0;
        if (already) {
            __syncwarp();
            continue;
        }

        // Exact blocker count + collection using 2-register warp bit-slicing!
        uint64_t adj_lo, adj_hi;
        load_row_2regs(d_adj_bits + (size_t)y * W, adj_lo, adj_hi);

        int x_s = d_row_off[x], x_e = d_row_off[x + 1];
        int total_blk = 0;
        for (int xi = x_s; xi < x_e; ++xi) {
            int xp = d_nbr_idx[xi];
            uint64_t s_lo, s_hi;
            load_row_2regs(S + (size_t)xp * W, s_lo, s_hi);
            uint64_t h_lo = s_lo & adj_lo;
            uint64_t h_hi = s_hi & adj_hi;
            int cnt = __popcll(h_lo) + __popcll(h_hi);
            for (int off = 16; off > 0; off >>= 1)
                cnt += __shfl_down_sync(0xffffffff, cnt, off);
            cnt = __shfl_sync(0xffffffff, cnt, 0);
            if (cnt > 0) {
                total_blk += cnt;
                if (total_blk <= 3) {
                    // Collect set bits from h_lo, h_hi cleanly across warp!
                    uint32_t mlo = __ballot_sync(0xffffffff, h_lo != 0ULL);
                    while (mlo) {
                        int wl = __ffs(mlo) - 1;
                        uint64_t wbits = __shfl_sync(0xffffffff, h_lo, wl);
                        while (wbits) {
                            int b = __ffsll(wbits) - 1;
                            if (lane == 0 && sh_nb < 4) {
                                sh_bx[sh_nb] = xp;
                                sh_by[sh_nb] = wl * 64 + b;
                                sh_nb++;
                            }
                            wbits &= (wbits - 1);
                        }
                        mlo &= (mlo - 1);
                    }
                    uint32_t mhi = __ballot_sync(0xffffffff, h_hi != 0ULL);
                    while (mhi) {
                        int wl = __ffs(mhi) - 1;
                        uint64_t wbits = __shfl_sync(0xffffffff, h_hi, wl);
                        while (wbits) {
                            int b = __ffsll(wbits) - 1;
                            if (lane == 0 && sh_nb < 4) {
                                sh_bx[sh_nb] = xp;
                                sh_by[sh_nb] = (wl + 32) * 64 + b;
                                sh_nb++;
                            }
                            wbits &= (wbits - 1);
                        }
                        mhi &= (mhi - 1);
                    }
                    __syncwarp();
                } else {
                    break;
                }
            }
        }

        int max_blk = sh_kick ? 3 : 2;
        if (total_blk > max_blk) {
            __syncwarp();
            continue;
        }

        auto push_toggle = [&](int px, int py, int dir) {
            if (lane == 0 && sh_un < 64) {
                sh_uvx[sh_un] = px;
                sh_uvy[sh_un] = py;
                sh_uvs[sh_un] = dir;
                sh_un++;
            }
            toggle_pair(px, py, dir);
        };

        int old_card = cur_card;
        // Remove all blockers and insert (x, y)
        for (int b = 0; b < total_blk; ++b) {
            push_toggle(sh_bx[b], sh_by[b], -1);
        }
        push_toggle(x, y, +1);

        // Immediate exact greedy free-refill over newly freed neighborhoods N_H[bx] x N_H[by]!
        if (total_blk >= 1) {
            int rot_r = sh_rot;
            for (int b = 0; b < total_blk && sh_un < 58; ++b) {
                int bx = sh_bx[b], by = sh_by[b];
                int rxs = d_row_off[bx], rxe = d_row_off[bx + 1];
                int rys = d_row_off[by], rye = d_row_off[by + 1];
                int rlen = rxe - rxs;
                int ylen = rye - rys;
                for (int ri = 0; ri < rlen && sh_un < 58; ++ri) {
                    int rx = d_nbr_idx[rxs + ((ri + rot_r) % rlen)];
                    // Compute U_lo, U_hi = OR_{x2 in N_H[rx]} S[x2] in 2 registers!
                    uint64_t u_lo = 0ULL, u_hi = 0ULL;
                    int x2s = d_row_off[rx], x2e = d_row_off[rx + 1];
                    for (int x2i = x2s; x2i < x2e; ++x2i) {
                        uint64_t sl, sh;
                        load_row_2regs(S + (size_t)d_nbr_idx[x2i] * W, sl, sh);
                        u_lo |= sl;
                        u_hi |= sh;
                    }
                    for (int yi = 0; yi < ylen && sh_un < 58; ++yi) {
                        int ry = d_nbr_idx[rys + ((yi + rot_r) % ylen)];
                        // Skip if (rx, ry) already in S or blocked: wait u_lo includes S[rx], so ANY neighbor or self in S sets hits != 0!
                        uint64_t r_lo, r_hi;
                        load_row_2regs(d_adj_bits + (size_t)ry * W, r_lo, r_hi);
                        int conflict = __any_sync(0xffffffff, ((u_lo & r_lo) | (u_hi & r_hi)) != 0ULL);
                        if (!conflict) {
                            push_toggle(rx, ry, +1);
                            // Update u_lo/u_hi because (rx, ry) is now in S[rx]!
                            if (ry < 2048) {
                                if (lane == (ry >> 6)) u_lo |= (1ULL << (ry & 63));
                            } else {
                                if (lane + 32 == (ry >> 6)) u_hi |= (1ULL << (ry & 63));
                            }
                        }
                    }
                }
            }
        }

        if (lane == 0) {
            int delta = cur_card - old_card;
            bool ok = (delta >= 0);
            if (!ok) {
                uint64_t z2 = xorshift64(rng);
                double u01 = (double)(z2 >> 11) * (1.0 / 9007199254740992.0);
                if ((double)delta / temp > -30.0 && u01 < exp((double)delta / temp)) ok = true;
            }
            sh_accept = ok ? 1 : 0;
            if (ok && cur_card > best_card) {
                best_card = cur_card;
                sh_new_best = 1;
            }
        }
        __syncwarp();

        if (sh_accept && sh_new_best) {
            uint64_t* dst = d_best_S + (size_t)r * N * W;
            for (int xrow = 0; xrow < N; ++xrow) {
                for (int w = lane; w < W; w += 32) {
                    dst[(size_t)xrow * W + w] = S[(size_t)xrow * W + w];
                }
            }
        }
        if (!sh_accept) {
            for (int ui = sh_un - 1; ui >= 0; --ui) {
                toggle_pair(sh_uvx[ui], sh_uvy[ui], -sh_uvs[ui]);
            }
        }
        __syncwarp();
    }

    if (lane == 0) {
        d_card[r] = cur_card;
        d_rng[r] = rng;
        d_best_card[r] = best_card;
    }
}

int main(int argc, char** argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <he0_problem.bin> <out_prefix> <secs> <R>\n", argv[0]);
        return 1;
    }
    const char* prob_path = argv[1];
    const char* out_prefix = argv[2];
    double max_secs = atof(argv[3]);
    int R = atoi(argv[4]);

    FILE* fp = fopen(prob_path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", prob_path); return 1; }
    int N = 0, W = 0, n_seeds = 0;
    if (fread(&N, 4, 1, fp) != 1) return 1;
    if (fread(&W, 4, 1, fp) != 1) return 1;
    if (fread(&n_seeds, 4, 1, fp) != 1) return 1;
    if (N > MAX_N || W != WORDS) {
        fprintf(stderr, "Mismatch N=%d W=%d (expected W=%d)\n", N, W, WORDS);
        return 1;
    }

    std::vector<int> h_row_off(N + 1, 0), h_nbr_idx;
    for (int i = 0; i < N; ++i) {
        int deg = 0;
        if (fread(&deg, 4, 1, fp) != 1) return 1;
        h_nbr_idx.resize(h_nbr_idx.size() + deg);
        if (deg > 0 && fread(h_nbr_idx.data() + h_row_off[i], 4, deg, fp) != (size_t)deg) return 1;
        h_row_off[i + 1] = h_row_off[i] + deg;
    }
    std::vector<uint64_t> h_adj_bits((size_t)N * W);
    if (fread(h_adj_bits.data(), 8, (size_t)N * W, fp) != (size_t)N * W) return 1;

    std::vector<std::vector<int>> seed_pairs(n_seeds);
    for (int s = 0; s < n_seeds; ++s) {
        int len = 0;
        if (fread(&len, 4, 1, fp) != 1) return 1;
        seed_pairs[s].resize(len * 2);
        if (len > 0 && fread(seed_pairs[s].data(), 4, len * 2, fp) != (size_t)(len * 2)) return 1;
    }
    fclose(fp);

    std::vector<uint64_t> h_S((size_t)R * N * W, 0ULL);
    std::vector<int> h_card(R, 0), h_best_card(R, 0);
    std::vector<uint64_t> h_rng(R);
    std::vector<double> h_temp(R);

    for (int r = 0; r < R; ++r) {
        int si = r % n_seeds;
        h_rng[r] = 0x9e3779b97f4a7c15ULL * (uint64_t)(r + 101) ^ 0x517cc1b727220a95ULL;
        h_temp[r] = 0.5;
        int c = (int)seed_pairs[si].size() / 2;
        h_card[r] = c;
        h_best_card[r] = c;
        for (int k = 0; k < c; ++k) {
            int x = seed_pairs[si][2 * k];
            int y = seed_pairs[si][2 * k + 1];
            h_S[(size_t)r * N * W + (size_t)x * W + (y >> 6)] |= (1ULL << (y & 63));
        }
    }

    int *d_row_off, *d_nbr_idx, *d_card, *d_best_card;
    uint64_t *d_adj_bits, *d_S, *d_rng, *d_best_S;
    double *d_temp;
    CUDA_CHECK(cudaMalloc(&d_row_off, (N + 1) * 4));
    CUDA_CHECK(cudaMalloc(&d_nbr_idx, h_nbr_idx.size() * 4));
    CUDA_CHECK(cudaMalloc(&d_adj_bits, (size_t)N * W * 8));
    CUDA_CHECK(cudaMalloc(&d_S, (size_t)R * N * W * 8));
    CUDA_CHECK(cudaMalloc(&d_best_S, (size_t)R * N * W * 8));
    CUDA_CHECK(cudaMalloc(&d_card, R * 4));
    CUDA_CHECK(cudaMalloc(&d_best_card, R * 4));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_temp, R * 8));

    CUDA_CHECK(cudaMemcpy(d_row_off, h_row_off.data(), (N + 1) * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_nbr_idx, h_nbr_idx.data(), h_nbr_idx.size() * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_adj_bits, h_adj_bits.data(), (size_t)N * W * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_S, h_S.data(), (size_t)R * N * W * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_S, h_S.data(), (size_t)R * N * W * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_card, h_card.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_card, h_best_card.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));

    printf("=== GPU he0_coupled_gpu started: N=%d R=%d secs=%.1f n_seeds=%d ===\n", N, R, max_secs, n_seeds);
    fflush(stdout);

    auto t_start = std::chrono::steady_clock::now();
    auto t_last_log = t_start;
    int epoch = 0;
    const int iters_per_launch = 2000;
    int global_best = 0, global_best_r = 0;

    while (true) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (elapsed >= max_secs) break;
        double cyc = fmod(elapsed, 60.0) / 60.0;
        for (int r = 0; r < R; ++r) {
            double ladder = 0.08 + 1.8 * ((r % 16) / 15.0);
            h_temp[r] = ladder * (0.15 + 0.85 * (1.0 - cyc));
        }
        CUDA_CHECK(cudaMemcpy(d_temp, h_temp.data(), R * 8, cudaMemcpyHostToDevice));

        he0_replica_step<<<R, 32>>>(
            N, W, d_row_off, d_nbr_idx, d_adj_bits,
            d_S, d_card, d_rng, d_temp, d_best_card, d_best_S, iters_per_launch, R
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        epoch++;

        double since_log = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_last_log).count();
        if (since_log >= 15.0 || epoch == 1) {
            t_last_log = std::chrono::steady_clock::now();
            CUDA_CHECK(cudaMemcpy(h_best_card.data(), d_best_card, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_card.data(), d_card, R * 4, cudaMemcpyDeviceToHost));
            for (int r = 0; r < R; ++r) {
                if (h_best_card[r] > global_best) { global_best = h_best_card[r]; global_best_r = r; }
            }
            int mn_c = *std::min_element(h_card.begin(), h_card.end());
            double moves = (double)epoch * (double)iters_per_launch * (double)R;
            printf("[t=%.1fs ep=%d moves=%.2e] best=%d (r=%d) min_cur=%d vs 134753 / target 135092\n",
                   elapsed, epoch, moves, global_best, global_best_r, mn_c);
            fflush(stdout);
        }
    }

    CUDA_CHECK(cudaMemcpy(h_best_card.data(), d_best_card, R * 4, cudaMemcpyDeviceToHost));
    for (int r = 0; r < R; ++r) {
        if (h_best_card[r] > global_best) { global_best = h_best_card[r]; global_best_r = r; }
    }
    std::vector<uint64_t> win((size_t)N * W);
    CUDA_CHECK(cudaMemcpy(win.data(), d_best_S + (size_t)global_best_r * N * W, (size_t)N * W * 8, cudaMemcpyDeviceToHost));

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    double moves = (double)epoch * (double)iters_per_launch * (double)R;
    printf("=== FINAL HE0 BEST [t=%.2fs ep=%d moves=%.2e] card=%d (r=%d) ===\n",
           elapsed, epoch, moves, global_best, global_best_r);

    std::string out_bin = std::string(out_prefix) + "_best.bin";
    FILE* fo = fopen(out_bin.c_str(), "wb");
    std::vector<int> pairs;
    for (int x = 0; x < N; ++x) {
        for (int w = 0; w < W; ++w) {
            uint64_t b = win[(size_t)x * W + w];
            while (b) {
                int bit = __builtin_ctzll(b);
                pairs.push_back(x);
                pairs.push_back(w * 64 + bit);
                b &= (b - 1);
            }
        }
    }
    int n_out = (int)pairs.size() / 2;
    fwrite(&n_out, 4, 1, fo);
    if (n_out > 0) fwrite(pairs.data(), 4, pairs.size(), fo);
    fclose(fo);
    return 0;
}
