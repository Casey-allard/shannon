// Stage 18 Round 3 — General-Graph Fixed-Cardinality Gibbs/Gumbel-Max Crystal Forge (RTX 4090 sm_89)
// Targets:
//   - k=2 Paley(13): Paley(13)^c x C_7^2 x Paley(13) (NV=8,281, target |E|>=139, rho>10.620!)
//   - Non-VT Soliton-Strip S_41 (NV=11,767, A=1.1049) & H_40 (NV=11,200, resolve |E|>=126 + Perron!)
//   - VL-CAT-JOIN unequal-length legs (up to NV=12,288)
// Uses 100% shared-memory conflict counter s_cnt[NV] + exact 256-candidate Gumbel-Max Gibbs sampling
// + auto-climb M -> M+1 on E==0 + strict CPU 0-edge verification!
//
// Compile with local scratch TMPDIR:
//   mkdir -p /home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 r3_lb2_gibbs_gpu.cu -o r3_lb2_gibbs_gpu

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

__device__ __forceinline__ float rand_u01(uint64_t &s) {
    return ((float)(xorshift64(s) >> 40) + 0.5f) * (1.0f / 16777216.0f);
}

__device__ __forceinline__ float rand_gumbel(uint64_t &s) {
    return -logf(-logf(rand_u01(s)));
}

static constexpr int MAX_NV = 12288;
static constexpr int MAX_W  = 192;
static constexpr int MAX_M  = 256;

__global__ void lb2_gibbs_kernel(
    uint64_t * __restrict__ g_bits,
    uint64_t * __restrict__ g_best_bits,
    int32_t  * __restrict__ g_best_M,
    int32_t  * __restrict__ g_cur_M,
    int32_t  * __restrict__ g_cur_E,
    int32_t  * __restrict__ g_min_E,
    uint64_t * __restrict__ g_rng,
    const int32_t * __restrict__ g_row_ptr,
    const int32_t * __restrict__ g_col_idx, // open neighbors (excludes self)
    const float   * __restrict__ g_bias,    // optional Perron vertex bias >= 0 (0 for uniform)
    int NV, int WORDS, int steps, float inv_T, float bias_scale, int cap_M, int burst_id
) {
    int r = blockIdx.x;
    int tid = threadIdx.x;

    __shared__ uint16_t s_cnt[MAX_NV];
    __shared__ uint64_t s_bits[MAX_W];
    __shared__ uint64_t s_best[MAX_W];
    __shared__ int32_t  s_members[MAX_M];
    __shared__ int32_t  s_conf_idx[MAX_M];
    __shared__ int32_t  s_M;
    __shared__ int32_t  s_best_M;
    __shared__ int32_t  s_twice_E;
    __shared__ int32_t  s_min_E;
    __shared__ int32_t  s_nconf;
    __shared__ int32_t  s_slot;
    __shared__ int32_t  s_u;
    __shared__ int32_t  s_win_v;
    __shared__ float    s_warp_sc[8];
    __shared__ int32_t  s_warp_v[8];
    __shared__ uint64_t s_rng0;

    uint64_t trng = g_rng[r] ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL)
                             ^ ((uint64_t)(burst_id + 1) * 0xBF58476D1CE4E5B9ULL);
    xorshift64(trng);

    for (int w = tid; w < WORDS; w += 256) {
        s_bits[w] = g_bits[(size_t)r * WORDS + w];
        s_best[w] = g_best_bits[(size_t)r * WORDS + w];
    }
    for (int v = tid; v < NV; v += 256) s_cnt[v] = 0;
    if (tid == 0) {
        s_rng0 = g_rng[r] ^ ((uint64_t)(burst_id + 1) * 0xD1B54A32D192ED03ULL);
        s_best_M = g_best_M[r];
        s_M = 0;
        s_twice_E = 0;
        s_min_E = g_min_E[r];
    }
    __syncthreads();

    // Populate s_members and s_cnt (open neighbors + self!)
    for (int w = 0; w < WORDS; ++w) {
        uint64_t word = s_bits[w];
        while (word) {
            int b = __ffsll((long long)word) - 1;
            word &= (word - 1);
            int u = (w << 6) + b;
            if (tid == 0 && s_M < MAX_M) {
                s_members[s_M++] = u;
                s_cnt[u] += 1;
            }
            int p0 = g_row_ptr[u], p1 = g_row_ptr[u + 1];
            for (int p = p0 + tid; p < p1; p += 256) s_cnt[g_col_idx[p]] += 1;
            __syncthreads();
        }
    }

    int loc_e = 0;
    for (int i = tid; i < s_M; i += 256) loc_e += ((int)s_cnt[s_members[i]] - 1);
    for (int off = 16; off > 0; off >>= 1) loc_e += __shfl_down_sync(0xffffffffu, loc_e, off);
    if ((tid & 31) == 0) atomicAdd(&s_twice_E, loc_e);
    __syncthreads();

    int init_target = g_cur_M[r];
    if (init_target > MAX_M - 2) init_target = MAX_M - 2;
    while (s_M < init_target) {
        if (tid == 0) {
            int cand = -1;
            for (int t = 0; t < 64; ++t) {
                int v = (int)(xorshift64(s_rng0) % (uint64_t)NV);
                if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) { cand = v; break; }
            }
            if (cand < 0) {
                for (int v = 0; v < NV; ++v)
                    if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) { cand = v; break; }
            }
            s_win_v = cand;
            int cadd = (int)s_cnt[cand];
            s_bits[cand >> 6] |= (1ULL << (cand & 63));
            s_members[s_M++] = cand;
            s_cnt[cand] += 1;
            s_twice_E += 2 * cadd;
        }
        __syncthreads();
        int v = s_win_v;
        int p0 = g_row_ptr[v], p1 = g_row_ptr[v + 1];
        for (int p = p0 + tid; p < p1; p += 256) s_cnt[g_col_idx[p]] += 1;
        __syncthreads();
    }

    auto check_and_climb = [&]() {
        bool hit0 = (s_twice_E == 0);
        __syncthreads();
        if (!hit0) return;
        bool is_better = (s_M > s_best_M);
        __syncthreads();
        if (is_better) {
            for (int w = tid; w < WORDS; w += 256) s_best[w] = s_bits[w];
            if (tid == 0) s_best_M = s_M;
            __syncthreads();
        }
        if (s_M < cap_M && s_M < MAX_M - 2) {
            int bv = -1, bc = 9999;
            float bsc = -1e9f;
            for (int t = 0; t < 4; ++t) {
                int v = (int)(xorshift64(trng) % (uint64_t)NV);
                if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    float sc = -(float)s_cnt[v] + bias_scale * g_bias[v] + 0.01f * rand_u01(trng);
                    if (sc > bsc) { bsc = sc; bv = v; bc = (int)s_cnt[v]; }
                }
            }
            for (int off = 16; off > 0; off >>= 1) {
                float osc = __shfl_down_sync(0xffffffffu, bsc, off);
                int ov = __shfl_down_sync(0xffffffffu, bv, off);
                if (osc > bsc) { bsc = osc; bv = ov; }
            }
            int wid = tid >> 5, lane = tid & 31;
            if (lane == 0) { s_warp_sc[wid] = bsc; s_warp_v[wid] = bv; }
            __syncthreads();
            if (tid == 0) {
                float bs = s_warp_sc[0]; int win = s_warp_v[0];
                for (int w = 1; w < 8; ++w) if (s_warp_sc[w] > bs) { bs = s_warp_sc[w]; win = s_warp_v[w]; }
                s_win_v = win;
                int cadd = (int)s_cnt[win];
                s_bits[win >> 6] |= (1ULL << (win & 63));
                s_members[s_M++] = win;
                s_cnt[win] += 1;
                s_twice_E += 2 * cadd;
                s_min_E = s_twice_E >> 1;
            }
            __syncthreads();
            int v = s_win_v;
            int p0 = g_row_ptr[v], p1 = g_row_ptr[v + 1];
            for (int p = p0 + tid; p < p1; p += 256) s_cnt[g_col_idx[p]] += 1;
            __syncthreads();
        }
    };

    check_and_climb();

    float r_frac = (float)(r & 31) / 31.0f;
    float my_beta = inv_T * expf((r_frac - 0.5f) * 1.4f);

    for (int st = 0; st < steps; ++st) {
        if (tid == 0) s_nconf = 0;
        __syncthreads();
        int curM = s_M;
        for (int i = tid; i < curM; i += 256) {
            if (s_cnt[s_members[i]] > 1) {
                int idx = atomicAdd(&s_nconf, 1);
                if (idx < MAX_M) s_conf_idx[idx] = i;
            }
        }
        __syncthreads();
        if (tid == 0) {
            int ncf = s_nconf;
            int slot = (ncf > 0 && ((xorshift64(s_rng0) & 15ULL) < 11ULL))
                       ? s_conf_idx[xorshift64(s_rng0) % (uint64_t)ncf]
                       : (int)(xorshift64(s_rng0) % (uint64_t)curM);
            s_slot = slot;
            int u = s_members[slot];
            s_u = u;
            int crem = (int)s_cnt[u] - 1;
            s_bits[u >> 6] &= ~(1ULL << (u & 63));
            s_cnt[u] -= 1;
            s_twice_E -= 2 * crem;
        }
        __syncthreads();
        int u = s_u;
        int p0 = g_row_ptr[u], p1 = g_row_ptr[u + 1];
        for (int p = p0 + tid; p < p1; p += 256) s_cnt[g_col_idx[p]] -= 1;
        __syncthreads();

        int best_v = -1;
        float best_sc = -1e30f;
        if (tid == 0) {
            best_v = u;
            best_sc = -my_beta * ((float)s_cnt[u] - bias_scale * g_bias[u]) + rand_gumbel(trng);
        } else {
            int nc_th = (s_twice_E <= 16) ? 4 : 2;
            for (int k = 0; k < nc_th; ++k) {
                int v = (int)(xorshift64(trng) % (uint64_t)NV);
                if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    float sc = -my_beta * ((float)s_cnt[v] - bias_scale * g_bias[v]) + rand_gumbel(trng);
                    if (sc > best_sc) { best_sc = sc; best_v = v; }
                }
            }
        }
        for (int off = 16; off > 0; off >>= 1) {
            float osc = __shfl_down_sync(0xffffffffu, best_sc, off);
            int ov = __shfl_down_sync(0xffffffffu, best_v, off);
            if (osc > best_sc) { best_sc = osc; best_v = ov; }
        }
        int wid = tid >> 5, lane = tid & 31;
        if (lane == 0) { s_warp_sc[wid] = best_sc; s_warp_v[wid] = best_v; }
        __syncthreads();
        if (tid == 0) {
            float bs = s_warp_sc[0]; int win = s_warp_v[0];
            for (int w = 1; w < 8; ++w) if (s_warp_sc[w] > bs) { bs = s_warp_sc[w]; win = s_warp_v[w]; }
            s_win_v = win;
            int cadd = (int)s_cnt[win];
            s_bits[win >> 6] |= (1ULL << (win & 63));
            s_members[s_slot] = win;
            s_cnt[win] += 1;
            s_twice_E += 2 * cadd;
            int curE = s_twice_E >> 1;
            if (curE < s_min_E) s_min_E = curE;
        }
        __syncthreads();
        int win_v = s_win_v;
        int q0 = g_row_ptr[win_v], q1 = g_row_ptr[win_v + 1];
        for (int p = q0 + tid; p < q1; p += 256) s_cnt[g_col_idx[p]] += 1;
        __syncthreads();

        if (s_twice_E == 0) check_and_climb();
    }

    for (int w = tid; w < WORDS; w += 256) {
        g_bits[(size_t)r * WORDS + w] = s_bits[w];
        g_best_bits[(size_t)r * WORDS + w] = s_best[w];
    }
    if (tid == 0) {
        g_best_M[r] = s_best_M;
        g_cur_M[r] = s_M;
        g_cur_E[r] = s_twice_E >> 1;
        g_min_E[r] = s_min_E;
        g_rng[r] = s_rng0;
    }
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s <csr.bin> <bias.bin|none> <out.bin> <R> <secs> <start_M> <cap_M> <T0> <T1> <bias_scale> [seed=777]\n", argv[0]);
        return 1;
    }
    std::string gpath = argv[1], bpath = argv[2], opath = argv[3];
    int R = atoi(argv[4]);
    double secs = atof(argv[5]);
    int start_M = atoi(argv[6]), cap_M = atoi(argv[7]);
    double T0 = atof(argv[8]), T1 = atof(argv[9]);
    float bias_scale = (float)atof(argv[10]);
    uint64_t seed = (argc >= 12) ? strtoull(argv[11], nullptr, 10) : 777ULL;

    std::ifstream gf(gpath, std::ios::binary);
    int32_t NV = 0, NNZ = 0;
    gf.read((char *)&NV, 4); gf.read((char *)&NNZ, 4);
    if (NV > MAX_NV) { fprintf(stderr, "NV=%d > MAX_NV=%d\n", NV, MAX_NV); return 1; }
    int WORDS = (NV + 63) / 64;
    std::vector<int32_t> h_row(NV + 1), h_col(NNZ);
    gf.read((char *)h_row.data(), (NV + 1) * 4);
    gf.read((char *)h_col.data(), (size_t)NNZ * 4);

    std::vector<float> h_bias(NV, 0.0f);
    if (bpath != "none") {
        std::ifstream bf(bpath, std::ios::binary);
        bf.read((char *)h_bias.data(), NV * 4);
    }

    // Build bit-sliced adjacency for O(1) CPU verification
    std::vector<uint64_t> h_adj((size_t)NV * WORDS, 0ULL);
    for (int u = 0; u < NV; ++u)
        for (int p = h_row[u]; p < h_row[u + 1]; ++p) {
            int v = h_col[p];
            h_adj[(size_t)u * WORDS + (v >> 6)] |= (1ULL << (v & 63));
        }

    std::vector<uint64_t> h_bits((size_t)R * WORDS, 0ULL);
    std::vector<int32_t> h_best_M(R, 0), h_cur_M(R, start_M), h_cur_E(R, 9999), h_min_E(R, 9999);
    for (int r = 0; r < R; ++r) {
        if (r >= R / 2 && cap_M > start_M)
            h_cur_M[r] = start_M + ((r - R / 2) % (cap_M - start_M + 1));
    }
    std::vector<uint64_t> h_rng(R);
    for (int r = 0; r < R; ++r) h_rng[r] = seed ^ ((uint64_t)(r + 1) * 0x9E3779B97F4A7C15ULL);

    uint64_t *d_bits, *d_best_bits, *d_rng;
    int32_t *d_best_M, *d_cur_M, *d_cur_E, *d_min_E, *d_row, *d_col;
    float *d_bias;
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_best_M, R * 4));
    CUDA_CHECK(cudaMalloc(&d_cur_M, R * 4));
    CUDA_CHECK(cudaMalloc(&d_cur_E, R * 4));
    CUDA_CHECK(cudaMalloc(&d_min_E, R * 4));
    CUDA_CHECK(cudaMalloc(&d_row, (NV + 1) * 4));
    CUDA_CHECK(cudaMalloc(&d_col, (size_t)NNZ * 4));
    CUDA_CHECK(cudaMalloc(&d_bias, NV * 4));

    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_M, h_best_M.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_M, h_cur_M.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_E, h_cur_E.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_min_E, h_min_E.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_row, h_row.data(), (NV + 1) * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_col, h_col.data(), (size_t)NNZ * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_bias, h_bias.data(), NV * 4, cudaMemcpyHostToDevice));

    printf("=== LB2 GIBBS FORGE: NV=%d NNZ=%d R=%d start=%d cap=%d T=%.2f->%.3f bias=%.3f secs=%.1f ===\n",
           NV, NNZ, R, start_M, cap_M, T0, T1, bias_scale, secs);
    fflush(stdout);

    auto t_start = std::chrono::steady_clock::now();
    auto t_last = t_start;
    int burst = 0;
    int spb = 500;
    while (true) {
        auto now = std::chrono::steady_clock::now();
        double el = std::chrono::duration<double>(now - t_start).count();
        double cyc = secs / 3.0;
        double ph = fmod(el, cyc) / cyc;
        double T = T0 * pow(T1 / T0, ph);
        lb2_gibbs_kernel<<<R, 256>>>(d_bits, d_best_bits, d_best_M, d_cur_M, d_cur_E, d_min_E, d_rng,
                                     d_row, d_col, d_bias, NV, WORDS, spb, (float)(1.0 / T), bias_scale, cap_M, burst);
        CUDA_CHECK(cudaDeviceSynchronize());
        burst++;
        now = std::chrono::steady_clock::now();
        el = std::chrono::duration<double>(now - t_start).count();
        if (std::chrono::duration<double>(now - t_last).count() >= 5.0 || el >= secs) {
            CUDA_CHECK(cudaMemcpy(h_best_M.data(), d_best_M, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_cur_M.data(), d_cur_M, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_min_E.data(), d_min_E, R * 4, cudaMemcpyDeviceToHost));
            int bm = 0, hits = 0, minE_n = 9999, minE_cap = 9999;
            for (int r = 0; r < R; ++r) if (h_best_M[r] > bm) bm = h_best_M[r];
            for (int r = 0; r < R; ++r) {
                if (h_best_M[r] == bm) hits++;
                if (h_cur_M[r] == bm + 1 && h_min_E[r] < minE_n) minE_n = h_min_E[r];
                if (h_cur_M[r] == cap_M && h_min_E[r] < minE_cap) minE_cap = h_min_E[r];
            }
            printf("[t=%5.1fs T=%.3f moves=%.2e] best_0edge=|E|=%d (hits=%d) | minE(%d)=%d | minE(cap=%d)=%d\n",
                   el, T, (double)burst * spb * R, bm, hits, bm + 1, minE_n, cap_M, minE_cap);
            fflush(stdout);
            t_last = now;
            if (el >= secs) break;
        }
    }

    std::vector<uint64_t> h_all((size_t)R * WORDS);
    CUDA_CHECK(cudaMemcpy(h_all.data(), d_best_bits, (size_t)R * WORDS * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_M.data(), d_best_M, R * 4, cudaMemcpyDeviceToHost));
    std::vector<int> ord(R);
    for (int r = 0; r < R; ++r) ord[r] = r;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_best_M[a] > h_best_M[b]; });

    std::vector<std::vector<int32_t>> top;
    for (int r : ord) {
        if ((int)top.size() >= 64 || h_best_M[r] == 0) break;
        std::vector<int32_t> pts;
        for (int w = 0; w < WORDS; ++w) {
            uint64_t word = h_all[(size_t)r * WORDS + w];
            while (word) {
                int b = __builtin_ctzll(word); word &= (word - 1);
                int v = (w << 6) + b;
                if (v < NV) pts.push_back(v);
            }
        }
        for (int u : pts)
            for (int v : pts)
                if (u != v && ((h_adj[(size_t)u * WORDS + (v >> 6)] >> (v & 63)) & 1ULL)) {
                    fprintf(stderr, "EDGE CONFLICT %d-%d!\n", u, v);
                    return 2;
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
    printf("VERIFIED 0-EDGE: exported %u unique top solutions (max |E|=%d) -> %s\n",
           nout, top.empty() ? 0 : (int)top[0].size(), opath.c_str());

    cudaFree(d_bits); cudaFree(d_best_bits); cudaFree(d_rng);
    cudaFree(d_best_M); cudaFree(d_cur_M); cudaFree(d_cur_E); cudaFree(d_min_E);
    cudaFree(d_row); cudaFree(d_col); cudaFree(d_bias);
    return 0;
}
