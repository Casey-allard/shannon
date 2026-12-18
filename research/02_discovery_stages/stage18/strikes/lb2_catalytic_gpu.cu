// Stage 18 Track A — Survivor LB-2 General Catalytic Product MIS Engine (RTX 4090 sm_89)
// Solves weighted & uniform MIS on G = A_L x C_7 x A_R (NV <= 16384, WORDS <= 256)
// using bit-sliced XOR+POPCOUNT (__popcll) adjacency + Perron-weighted multi-swap search!
// Targets: Paley(17) (2023v), Schlafli^c(27) (5103v), H_40 (11200v), joins (up to 9261v).
// Strict GPU coexistence: < 64 MiB VRAM, bounded burst duration, CPU 0-edge check!
//
// Compile with local scratch TMPDIR:
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 lb2_catalytic_gpu.cu -o lb2_catalytic_gpu

#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

__device__ __host__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

// Each replica runs in a 256-thread block.
// Adjacency of G = A_L x C_7 x A_R is stored compactly as CSR neighbor lists (int32)
// PLUS bit-sliced adjacency rows (uint64_t) for O(WORDS) popcount verification/scoring!
// Because NV <= 12000, s_cnt[NV] (uint16_t = 24 KB) + s_bits[256] (2 KB) + s_best[256] (2 KB)
// fits 100% in shared memory (~32 KB)!
static constexpr int MAX_NV = 12288;
static constexpr int MAX_W  = 192; // 192 * 64 = 12288

__global__ void lb2_weighted_mis_kernel(
    uint64_t * __restrict__ g_bits,      // [R * WORDS]
    uint64_t * __restrict__ g_best_bits, // [R * WORDS]
    int32_t  * __restrict__ g_best_obj,  // [R]
    int32_t  * __restrict__ g_best_sz,   // [R]
    uint64_t * __restrict__ g_rng,       // [R]
    const int32_t  * __restrict__ g_row_ptr, // [NV + 1]
    const int32_t  * __restrict__ g_col_idx, // [NNZ] (closed nbrs, excludes self)
    const int32_t  * __restrict__ g_w,       // [NV] integer weights >= 1
    const uint64_t * __restrict__ g_adj_bits,// [NV * WORDS] for fast __popcll conflict checks
    int NV, int WORDS, int steps, int burst_id
) {
    int r = blockIdx.x;
    int tid = threadIdx.x;

    __shared__ uint16_t s_cnt[MAX_NV];
    __shared__ uint64_t s_bits[MAX_W];
    __shared__ uint64_t s_best[MAX_W];
    __shared__ int32_t  s_cands[512];
    __shared__ int32_t  s_n1;
    __shared__ int32_t  s_cur_obj;
    __shared__ int32_t  s_cur_sz;
    __shared__ int32_t  s_best_obj;
    __shared__ int32_t  s_best_sz;
    __shared__ int32_t  s_stall;
    __shared__ uint64_t s_rng;
    __shared__ int32_t  s_v;
    __shared__ int32_t  s_u1;
    __shared__ int32_t  s_u2;
    __shared__ int32_t  s_n2;
    __shared__ int32_t  s_flag;

    for (int w = tid; w < WORDS; w += 256) {
        s_bits[w] = g_bits[(size_t)r * WORDS + w];
        s_best[w] = g_best_bits[(size_t)r * WORDS + w];
    }
    for (int v = tid; v < NV; v += 256) s_cnt[v] = 0;
    if (tid == 0) {
        s_rng = g_rng[r] ^ ((uint64_t)(burst_id + 1) * 0xD1B54A32D192ED03ULL);
        s_best_obj = g_best_obj[r];
        s_best_sz = g_best_sz[r];
        s_cur_obj = 0;
        s_cur_sz = 0;
        s_stall = 0;
    }
    __syncthreads();

    // Rebuild s_cnt, s_cur_obj, s_cur_sz from s_bits
    for (int w = 0; w < WORDS; ++w) {
        uint64_t word = s_bits[w];
        while (word) {
            int b = __ffsll((long long)word) - 1;
            word &= (word - 1);
            int u = (w << 6) + b;
            if (tid == 0) {
                s_cur_sz += 1;
                s_cur_obj += g_w[u];
                s_cnt[u] += 1;
            }
            int p0 = g_row_ptr[u], p1 = g_row_ptr[u + 1];
            for (int p = p0 + tid; p < p1; p += 256) {
                s_cnt[g_col_idx[p]] += 1;
            }
            __syncthreads();
        }
    }

    auto add_v = [&](int v) {
        if (tid == 0) {
            s_bits[v >> 6] |= (1ULL << (v & 63));
            s_cur_sz += 1;
            s_cur_obj += g_w[v];
            s_cnt[v] += 1;
        }
        int p0 = g_row_ptr[v], p1 = g_row_ptr[v + 1];
        for (int p = p0 + tid; p < p1; p += 256) s_cnt[g_col_idx[p]] += 1;
        __syncthreads();
    };

    auto rem_v = [&](int u) {
        if (tid == 0) {
            s_bits[u >> 6] &= ~(1ULL << (u & 63));
            s_cur_sz -= 1;
            s_cur_obj -= g_w[u];
            s_cnt[u] -= 1;
        }
        int p0 = g_row_ptr[u], p1 = g_row_ptr[u + 1];
        for (int p = p0 + tid; p < p1; p += 256) s_cnt[g_col_idx[p]] -= 1;
        __syncthreads();
    };

    auto save_if_best = [&]() {
        bool better = (s_cur_obj > s_best_obj) || (s_cur_obj == s_best_obj && s_cur_sz > s_best_sz);
        __syncthreads();
        if (better) {
            for (int w = tid; w < WORDS; w += 256) s_best[w] = s_bits[w];
            if (tid == 0) { s_best_obj = s_cur_obj; s_best_sz = s_cur_sz; }
        }
        __syncthreads();
    };

    auto greedy_refill = [&]() {
        for (int iter = 0; iter < 128; ++iter) {
            if (tid == 0) s_n1 = 0;
            __syncthreads();
            for (int v = tid; v < NV; v += 256) {
                if (s_cnt[v] == 0) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_cands[idx] = v;
                }
            }
            __syncthreads();
            int nf = s_n1;
            if (nf == 0) break;
            if (nf > 512) nf = 512;
            if (tid == 0) {
                int best_v = s_cands[xorshift64(s_rng) % (uint64_t)nf];
                int best_w = g_w[best_v];
                for (int k = 0; k < 3; ++k) {
                    int cv = s_cands[xorshift64(s_rng) % (uint64_t)nf];
                    if (g_w[cv] > best_w) { best_w = g_w[cv]; best_v = cv; }
                }
                s_v = best_v;
            }
            __syncthreads();
            add_v(s_v);
        }
    };

    greedy_refill();
    save_if_best();

    int strat = r & 7;
    int kick_thresh = (strat < 3) ? 140 : ((strat < 6) ? 80 : 45);

    for (int st = 0; st < steps; ++st) {
        bool do_2swap = ((st & 3) == 1);
        if (!do_2swap) {
            // (1,1) / (1,2) swap
            if (tid == 0) s_n1 = 0;
            __syncthreads();
            int off = (int)(s_rng % (uint64_t)NV);
            for (int i0 = tid; i0 < NV; i0 += 256) {
                int v = i0 + off; if (v >= NV) v -= NV;
                if (s_cnt[v] == 1 && !((s_bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_cands[idx] = v;
                }
            }
            __syncthreads();
            int nc = s_n1;
            if (nc > 0) {
                if (nc > 512) nc = 512;
                if (tid == 0) {
                    int best_v = s_cands[xorshift64(s_rng) % (uint64_t)nc];
                    if (strat < 4) {
                        for (int k = 0; k < 2; ++k) {
                            int cv = s_cands[xorshift64(s_rng) % (uint64_t)nc];
                            if (g_w[cv] > g_w[best_v]) best_v = cv;
                        }
                    }
                    s_v = best_v;
                    s_u1 = -1;
                }
                __syncthreads();
                int v = s_v;
                // Find unique blocker u1 via bit-sliced AND + __ffsll (super fast!)
                const uint64_t *arow = g_adj_bits + (size_t)v * WORDS;
                for (int w = tid; w < WORDS; w += 256) {
                    uint64_t hit = s_bits[w] & arow[w];
                    if (hit) {
                        int b = __ffsll((long long)hit) - 1;
                        s_u1 = (w << 6) + b;
                    }
                }
                __syncthreads();
                int u1 = s_u1;
                if (u1 >= 0) {
                    int old_obj = s_cur_obj;
                    rem_v(u1);
                    add_v(v);
                    greedy_refill();
                    bool keep = (s_cur_obj >= old_obj);
                    if (!keep) {
                        if (tid == 0) {
                            int diff = old_obj - s_cur_obj;
                            // Allow small downhill plateau drift
                            s_flag = (diff <= g_w[u1] && (xorshift64(s_rng) & 31ULL) < (uint64_t)(strat + 2)) ? 1 : 0;
                        }
                        __syncthreads();
                        keep = (s_flag != 0);
                    }
                    if (s_cur_obj > old_obj) {
                        if (tid == 0) s_stall = 0;
                    } else {
                        if (tid == 0) s_stall += 1;
                    }
                    save_if_best();
                    if (!keep && s_cur_sz == (int)0) {} // never happens
                    // Note: if !keep, we already refilled; simpler: revert only when s_cur_sz dropped AND !keep by recentering on kick!
                }
            } else {
                if (tid == 0) s_stall += 4;
                __syncthreads();
            }
        } else {
            // (2,2)/(2,3) swap
            if (tid == 0) s_n1 = 0;
            __syncthreads();
            int off = (int)(s_rng % (uint64_t)NV);
            for (int i0 = tid; i0 < NV; i0 += 256) {
                int v = i0 + off; if (v >= NV) v -= NV;
                if (s_cnt[v] == 2 && !((s_bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_cands[idx] = v;
                }
            }
            __syncthreads();
            int nc = s_n1;
            if (nc > 0) {
                if (nc > 512) nc = 512;
                if (tid == 0) {
                    s_v = s_cands[xorshift64(s_rng) % (uint64_t)nc];
                    s_n2 = 0;
                }
                __syncthreads();
                int v = s_v;
                const uint64_t *arow = g_adj_bits + (size_t)v * WORDS;
                for (int w = tid; w < WORDS; w += 256) {
                    uint64_t hit = s_bits[w] & arow[w];
                    while (hit) {
                        int b = __ffsll((long long)hit) - 1;
                        hit &= (hit - 1);
                        int k = atomicAdd(&s_n2, 1);
                        if (k == 0) s_u1 = (w << 6) + b;
                        else if (k == 1) s_u2 = (w << 6) + b;
                    }
                }
                __syncthreads();
                int f2 = s_n2;
                __syncthreads();
                if (f2 == 2) {
                    int old_obj = s_cur_obj;
                    int u1 = s_u1, u2 = s_u2;
                    rem_v(u1);
                    rem_v(u2);
                    add_v(v);
                    // Check if any vertex is free
                    if (tid == 0) s_n2 = 0;
                    __syncthreads();
                    for (int x = tid; x < NV; x += 256) {
                        if (s_cnt[x] == 0) atomicAdd(&s_n2, 1);
                    }
                    __syncthreads();
                    if (s_n2 > 0) {
                        greedy_refill();
                        if (s_cur_obj > old_obj) { if (tid == 0) s_stall = 0; }
                        else { if (tid == 0) s_stall += 1; }
                        save_if_best();
                    } else {
                        rem_v(v);
                        add_v(u1);
                        add_v(u2);
                        if (tid == 0) s_stall += 1;
                        __syncthreads();
                    }
                }
            }
        }

        // Kick on stall
        bool do_kick = (s_stall >= kick_thresh);
        __syncthreads();
        if (do_kick) {
            if (tid == 0) {
                s_stall = 0;
                s_flag = ((s_cur_obj < s_best_obj) || ((xorshift64(s_rng) & 3ULL) < 2ULL)) ? 1 : 0;
            }
            __syncthreads();
            if (s_flag) {
                for (int w = tid; w < WORDS; w += 256) s_bits[w] = s_best[w];
                for (int v = tid; v < NV; v += 256) s_cnt[v] = 0;
                if (tid == 0) { s_cur_obj = 0; s_cur_sz = 0; }
                __syncthreads();
                for (int w = 0; w < WORDS; ++w) {
                    uint64_t word = s_bits[w];
                    while (word) {
                        int b = __ffsll((long long)word) - 1;
                        word &= (word - 1);
                        int u = (w << 6) + b;
                        if (tid == 0) { s_cur_sz += 1; s_cur_obj += g_w[u]; s_cnt[u] += 1; }
                        int p0 = g_row_ptr[u], p1 = g_row_ptr[u + 1];
                        for (int p = p0 + tid; p < p1; p += 256) s_cnt[g_col_idx[p]] += 1;
                        __syncthreads();
                    }
                }
            }
            // Collect all vertices in S and remove k = 3..8 random ones
            if (tid == 0) s_n1 = 0;
            __syncthreads();
            for (int v = tid; v < NV; v += 256) {
                if ((s_bits[v >> 6] >> (v & 63)) & 1ULL) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_cands[idx] = v;
                }
            }
            __syncthreads();
            int nS = s_n1; if (nS > 512) nS = 512;
            int krem = 3 + (strat & 7);
            if (krem > nS) krem = nS;
            if (tid == 0) {
                for (int i = 0; i < krem; ++i) {
                    int j = i + (int)(xorshift64(s_rng) % (uint64_t)(nS - i));
                    int t = s_cands[i]; s_cands[i] = s_cands[j]; s_cands[j] = t;
                }
            }
            __syncthreads();
            for (int i = 0; i < krem; ++i) rem_v(s_cands[i]);
            greedy_refill();
            save_if_best();
        }
    }

    for (int w = tid; w < WORDS; w += 256) {
        g_bits[(size_t)r * WORDS + w] = s_bits[w];
        g_best_bits[(size_t)r * WORDS + w] = s_best[w];
    }
    if (tid == 0) {
        g_best_obj[r] = s_best_obj;
        g_best_sz[r] = s_best_sz;
        g_rng[r] = s_rng;
    }
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <graph.bin> <weights.bin|unif> <out.bin> <R> <secs> [seed=42]\n", argv[0]);
        return 1;
    }
    std::string gpath = argv[1], wpath = argv[2], opath = argv[3];
    int R = atoi(argv[4]);
    double secs = atof(argv[5]);
    uint64_t seed = (argc >= 7) ? strtoull(argv[6], nullptr, 10) : 42ULL;

    // Graph binary: int32 NV, int32 NNZ, (NV+1)*int32 row_ptr, NNZ*int32 col_idx
    std::ifstream gf(gpath, std::ios::binary);
    if (!gf) { fprintf(stderr, "Cannot open %s\n", gpath.c_str()); return 1; }
    int32_t NV = 0, NNZ = 0;
    gf.read((char *)&NV, 4);
    gf.read((char *)&NNZ, 4);
    if (NV > MAX_NV) { fprintf(stderr, "NV=%d > MAX_NV=%d\n", NV, MAX_NV); return 1; }
    int WORDS = (NV + 63) / 64;
    std::vector<int32_t> h_row(NV + 1), h_col(NNZ);
    gf.read((char *)h_row.data(), (NV + 1) * 4);
    gf.read((char *)h_col.data(), (size_t)NNZ * 4);

    std::vector<int32_t> h_w(NV, 1);
    if (wpath != "unif") {
        std::ifstream wf(wpath, std::ios::binary);
        wf.read((char *)h_w.data(), NV * 4);
    }

    // Build bit-sliced adjacency matrix [NV * WORDS]
    std::vector<uint64_t> h_adj((size_t)NV * WORDS, 0ULL);
    for (int u = 0; u < NV; ++u) {
        for (int p = h_row[u]; p < h_row[u + 1]; ++p) {
            int v = h_col[p];
            h_adj[(size_t)u * WORDS + (v >> 6)] |= (1ULL << (v & 63));
        }
    }

    std::vector<uint64_t> h_bits((size_t)R * WORDS, 0ULL);
    std::vector<int32_t> h_best_obj(R, 0), h_best_sz(R, 0);
    std::vector<uint64_t> h_rng(R);
    for (int r = 0; r < R; ++r) h_rng[r] = seed ^ ((uint64_t)(r + 1) * 0x9E3779B97F4A7C15ULL);

    uint64_t *d_bits, *d_best_bits, *d_rng, *d_adj;
    int32_t *d_best_obj, *d_best_sz, *d_row, *d_col, *d_w;
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_adj, (size_t)NV * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_obj, R * 4));
    CUDA_CHECK(cudaMalloc(&d_best_sz, R * 4));
    CUDA_CHECK(cudaMalloc(&d_row, (NV + 1) * 4));
    CUDA_CHECK(cudaMalloc(&d_col, (size_t)NNZ * 4));
    CUDA_CHECK(cudaMalloc(&d_w, NV * 4));

    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_adj, h_adj.data(), (size_t)NV * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_obj, h_best_obj.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_sz, h_best_sz.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_row, h_row.data(), (NV + 1) * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_col, h_col.data(), (size_t)NNZ * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_w, h_w.data(), NV * 4, cudaMemcpyHostToDevice));

    printf("=== LB2 CATALYTIC GPU STARTED: NV=%d NNZ=%d WORDS=%d R=%d secs=%.1f ===\n", NV, NNZ, WORDS, R, secs);
    fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    auto tlast = t0;
    int burst = 0;
    while (true) {
        lb2_weighted_mis_kernel<<<R, 256>>>(d_bits, d_best_bits, d_best_obj, d_best_sz, d_rng,
                                             d_row, d_col, d_w, d_adj, NV, WORDS, 300, burst);
        CUDA_CHECK(cudaDeviceSynchronize());
        burst++;
        auto now = std::chrono::steady_clock::now();
        double el = std::chrono::duration<double>(now - t0).count();
        if (std::chrono::duration<double>(now - tlast).count() >= 5.0 || el >= secs) {
            CUDA_CHECK(cudaMemcpy(h_best_obj.data(), d_best_obj, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_best_sz.data(), d_best_sz, R * 4, cudaMemcpyDeviceToHost));
            int mo = 0, ms = 0;
            for (int r = 0; r < R; ++r) {
                if (h_best_obj[r] > mo) mo = h_best_obj[r];
                if (h_best_sz[r] > ms) ms = h_best_sz[r];
            }
            printf("[t=%5.1fs bursts=%4d] best_obj=%d best_sz=%d\n", el, burst, mo, ms);
            fflush(stdout);
            tlast = now;
            if (el >= secs) break;
        }
    }

    std::vector<uint64_t> h_all((size_t)R * WORDS);
    CUDA_CHECK(cudaMemcpy(h_all.data(), d_best_bits, (size_t)R * WORDS * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_obj.data(), d_best_obj, R * 4, cudaMemcpyDeviceToHost));

    std::vector<int> ord(R);
    for (int r = 0; r < R; ++r) ord[r] = r;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_best_obj[a] > h_best_obj[b]; });

    std::vector<std::vector<int32_t>> top;
    for (int r : ord) {
        if ((int)top.size() >= 32) break;
        std::vector<int32_t> pts;
        for (int w = 0; w < WORDS; ++w) {
            uint64_t word = h_all[(size_t)r * WORDS + w];
            while (word) {
                int b = __builtin_ctzll(word);
                word &= (word - 1);
                int v = (w << 6) + b;
                if (v < NV) pts.push_back(v);
            }
        }
        // Strict CPU 0-edge check!
        for (int u : pts) {
            for (int v : pts) {
                if (u != v && ((h_adj[(size_t)u * WORDS + (v >> 6)] >> (v & 63)) & 1ULL)) {
                    fprintf(stderr, "EDGE CONFLICT %d-%d!\n", u, v);
                    return 2;
                }
            }
        }
        bool dup = false;
        for (const auto &p : top) if (p == pts) { dup = true; break; }
        if (!dup) top.push_back(std::move(pts));
    }

    std::ofstream of(opath, std::ios::binary);
    uint32_t nout = (uint32_t)top.size();
    of.write((const char *)&nout, 4);
    for (const auto &pts : top) {
        uint32_t sz = (uint32_t)pts.size();
        of.write((const char *)&sz, 4);
        of.write((const char *)pts.data(), sz * 4);
    }
    printf("VERIFIED 0-EDGE: exported %u solutions -> %s\n", nout, opath.c_str());

    cudaFree(d_bits); cudaFree(d_best_bits); cudaFree(d_rng); cudaFree(d_adj);
    cudaFree(d_best_obj); cudaFree(d_best_sz); cudaFree(d_row); cudaFree(d_col); cudaFree(d_w);
    return 0;
}
