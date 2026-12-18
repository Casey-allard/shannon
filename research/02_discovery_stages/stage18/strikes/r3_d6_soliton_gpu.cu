// Stage 18 Round 3 Task 1C — d=6 Goldilocks Soliton-Foam + Keller-Mackey Dislocation Gibbs Crystal Forge
// Target: C_7^6 (NV = 117,649, WORDS = 1,839, DEG = 729), benchmark 1,109 (target >= 1,110)!
// Incorporates Mind 4's Goldilocks Soliton-Foam Hamiltonian:
//   H(S) = |E(S)| + gamma_slit * (# +-3 e_j slit twins) + gamma_3line * (# 3-occ 1D lines)
// with per-replica ablation (gamma=0 controls vs Soliton-Foam guided replicas, annealing gamma -> 0 near freeze).
// Strict GPU coexistence: R=64 replicas -> ~24 MiB VRAM total (100% L2-cache resident on RTX 4090!).
//
// Compile with local scratch TMPDIR:
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 r3_d6_soliton_gpu.cu -o r3_d6_soliton_gpu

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

static constexpr int D = 6;
static constexpr int NV = 117649; // 7^6
static constexpr int WORDS = 1839; // ceil(117649/64)
static constexpr int DEG = 729; // 3^6
static constexpr int NLINES = 16807; // 7^5 per axis
static constexpr int MAX_M = 1280;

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

__device__ __host__ __forceinline__ int shift_d6(int v, const uint8_t *off) {
    int c5 = v % 7; v /= 7;
    int c4 = v % 7; v /= 7;
    int c3 = v % 7; v /= 7;
    int c2 = v % 7; v /= 7;
    int c1 = v % 7; int c0 = v / 7;
    int r0 = c0 + off[0]; if (r0 >= 7) r0 -= 7;
    int r1 = c1 + off[1]; if (r1 >= 7) r1 -= 7;
    int r2 = c2 + off[2]; if (r2 >= 7) r2 -= 7;
    int r3 = c3 + off[3]; if (r3 >= 7) r3 -= 7;
    int r4 = c4 + off[4]; if (r4 >= 7) r4 -= 7;
    int r5 = c5 + off[5]; if (r5 >= 7) r5 -= 7;
    return (((((r0 * 7 + r1) * 7 + r2) * 7 + r3) * 7 + r4) * 7 + r5);
}

__device__ __host__ __forceinline__ int line_id_d6(int v, int ax) {
    // Drop coordinate ax from 6-tuple (c0..c5) -> integer in 0..16806
    int c[6];
    int tmp = v;
    #pragma unroll
    for (int i = 5; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
    int lid = 0;
    #pragma unroll
    for (int i = 0; i < 6; ++i) if (i != ax) lid = lid * 7 + c[i];
    return lid;
}

__device__ __host__ __forceinline__ int slit_nbr_d6(int v, int idx12) {
    // idx12 in 0..11: ax = idx12 >> 1, delta = (idx12 & 1) ? 4 : 3 (+3 or -3 mod 7)
    int ax = idx12 >> 1;
    int delta = (idx12 & 1) ? 4 : 3;
    int c[6];
    int tmp = v;
    #pragma unroll
    for (int i = 5; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
    c[ax] += delta; if (c[ax] >= 7) c[ax] -= 7;
    return (((((c[0] * 7 + c[1]) * 7 + c[2]) * 7 + c[3]) * 7 + c[4]) * 7 + c[5]);
}

__device__ __host__ __forceinline__ bool is_adj_d6(int u, int v) {
    if (u == v) return false;
    #pragma unroll
    for (int i = 0; i < 6; ++i) {
        int a = u % 7, b = v % 7; u /= 7; v /= 7;
        int df = a - b; if (df < 0) df = -df;
        if (df > 1 && df < 6) return false;
    }
    return true;
}

// One 256-thread block per replica! State lives in L2-cached global memory (~350 KB/replica).
__global__ void d6_soliton_gibbs_kernel(
    uint64_t * __restrict__ g_bits,       // [R * WORDS]
    uint64_t * __restrict__ g_best_bits,  // [R * WORDS]
    uint8_t  * __restrict__ g_cnt,        // [R * NV]
    uint8_t  * __restrict__ g_slit,       // [R * NV]
    uint8_t  * __restrict__ g_line,       // [R * 6 * NLINES]
    int32_t  * __restrict__ g_members,    // [R * MAX_M]
    int32_t  * __restrict__ g_best_M,     // [R]
    int32_t  * __restrict__ g_cur_M,      // [R]
    int32_t  * __restrict__ g_cur_E,      // [R]
    int32_t  * __restrict__ g_min_E,      // [R]
    uint64_t * __restrict__ g_rng,        // [R]
    const uint8_t * __restrict__ g_offs,  // [DEG * 6]
    int steps, float inv_T, float gamma_scale, int cap_M, int burst_id
) {
    int r = blockIdx.x;
    int tid = threadIdx.x;

    uint64_t *bits = g_bits + (size_t)r * WORDS;
    uint64_t *best = g_best_bits + (size_t)r * WORDS;
    uint8_t  *cnt  = g_cnt + (size_t)r * NV;
    uint8_t  *slit = g_slit + (size_t)r * NV;
    uint8_t  *line = g_line + (size_t)r * (6 * NLINES);
    int32_t  *mem  = g_members + (size_t)r * MAX_M;

    __shared__ uint8_t  s_offs[DEG * 6];
    __shared__ int32_t  s_conf[MAX_M];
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

    for (int i = tid; i < DEG * 6; i += 256) s_offs[i] = g_offs[i];
    if (tid == 0) {
        s_rng0 = g_rng[r] ^ ((uint64_t)(burst_id + 1) * 0xD1B54A32D192ED03ULL);
        s_M = g_cur_M[r];
        s_best_M = g_best_M[r];
        s_twice_E = g_cur_E[r] * 2;
        s_min_E = g_min_E[r];
    }
    __syncthreads();

    // Per-replica ablation:
    //   r % 4 == 0: pure control (gamma_slit = 0, gamma_3line = 0)
    //   r % 4 == 1: mild Goldilocks Soliton-Foam (slit=0.10, 3line=0.12)
    //   r % 4 == 2: medium Goldilocks Soliton-Foam (slit=0.22, 3line=0.25)
    //   r % 4 == 3: strong Goldilocks Soliton-Foam (slit=0.35, 3line=0.40)
    int mode = r & 3;
    float g_sl = gamma_scale * ((mode == 0) ? 0.0f : ((mode == 1) ? 0.10f : ((mode == 2) ? 0.22f : 0.35f)));
    float g_3l = gamma_scale * ((mode == 0) ? 0.0f : ((mode == 1) ? 0.12f : ((mode == 2) ? 0.25f : 0.40f)));
    float r_frac = (float)((r >> 2) & 15) / 15.0f;
    float my_beta = inv_T * expf((r_frac - 0.5f) * 1.2f);

    auto eval_cost = [&](int v) -> float {
        float c = (float)cnt[v];
        if (g_sl > 0.0f) c += g_sl * (float)slit[v];
        if (g_3l > 0.0f) {
            int pen3 = 0;
            #pragma unroll
            for (int ax = 0; ax < 6; ++ax) {
                if (line[ax * NLINES + line_id_d6(v, ax)] >= 2) pen3++;
            }
            c += g_3l * (float)pen3;
        }
        return c;
    };

    auto apply_delta = [&](int v, int delta) {
        for (int k = tid; k < DEG; k += 256) {
            int nb = shift_d6(v, s_offs + k * 6);
            cnt[nb] = (uint8_t)((int)cnt[nb] + delta);
        }
        if (tid < 12) {
            int sn = slit_nbr_d6(v, tid);
            slit[sn] = (uint8_t)((int)slit[sn] + delta);
        }
        if (tid < 6) {
            int lid = line_id_d6(v, tid);
            line[tid * NLINES + lid] = (uint8_t)((int)line[tid * NLINES + lid] + delta);
        }
        __syncthreads();
    };

    auto check_and_climb = [&]() {
        bool hit0 = (s_twice_E == 0);
        __syncthreads();
        if (!hit0) return;
        bool better = (s_M > s_best_M);
        __syncthreads();
        if (better) {
            for (int w = tid; w < WORDS; w += 256) best[w] = bits[w];
            if (tid == 0) s_best_M = s_M;
            __syncthreads();
        }
        if (s_M < cap_M && s_M < MAX_M - 2) {
            int bv = -1; float bsc = -1e9f;
            for (int k = 0; k < 4; ++k) {
                int v = (int)(xorshift64(trng) % (uint64_t)NV);
                if (!((bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    float sc = -(float)cnt[v] + 0.01f * rand_u01(trng);
                    if (sc > bsc) { bsc = sc; bv = v; }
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
                int cadd = (int)cnt[win];
                bits[win >> 6] |= (1ULL << (win & 63));
                mem[s_M++] = win;
                s_twice_E += 2 * cadd;
                s_min_E = s_twice_E >> 1;
            }
            __syncthreads();
            apply_delta(s_win_v, +1);
        }
    };

    check_and_climb();

    for (int st = 0; st < steps; ++st) {
        if (tid == 0) s_nconf = 0;
        __syncthreads();
        int curM = s_M;
        for (int i = tid; i < curM; i += 256) {
            if (cnt[mem[i]] > 1) {
                int idx = atomicAdd(&s_nconf, 1);
                if (idx < MAX_M) s_conf[idx] = i;
            }
        }
        __syncthreads();
        if (tid == 0) {
            int ncf = s_nconf;
            int slot = (ncf > 0 && ((xorshift64(s_rng0) & 15ULL) < 12ULL))
                       ? s_conf[xorshift64(s_rng0) % (uint64_t)ncf]
                       : (int)(xorshift64(s_rng0) % (uint64_t)curM);
            s_slot = slot;
            int u = mem[slot];
            s_u = u;
            int crem = (int)cnt[u] - 1;
            bits[u >> 6] &= ~(1ULL << (u & 63));
            s_twice_E -= 2 * crem;
        }
        __syncthreads();
        apply_delta(s_u, -1);

        int best_v = -1;
        float best_sc = -1e30f;
        if (tid == 0) {
            best_v = s_u;
            best_sc = -my_beta * eval_cost(s_u) + rand_gumbel(trng);
        } else {
            int nc = (s_twice_E <= 16) ? 6 : 3; // 765 to 1,530 random candidates per move!
            for (int k = 0; k < nc; ++k) {
                int v = (int)(xorshift64(trng) % (uint64_t)NV);
                if (!((bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    float sc = -my_beta * eval_cost(v) + rand_gumbel(trng);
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
            int cadd = (int)cnt[win];
            bits[win >> 6] |= (1ULL << (win & 63));
            mem[s_slot] = win;
            s_twice_E += 2 * cadd;
            int curE = s_twice_E >> 1;
            if (curE < s_min_E) s_min_E = curE;
        }
        __syncthreads();
        apply_delta(s_win_v, +1);

        if (s_twice_E == 0) check_and_climb();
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
    if (argc < 9) {
        fprintf(stderr, "Usage: %s <seeds.bin> <out.bin> <R> <secs> <target_M> <cap_M> <T0> <T1> [seed=6001]\n", argv[0]);
        return 1;
    }
    std::string spath = argv[1], opath = argv[2];
    int R = atoi(argv[3]);
    double secs = atof(argv[4]);
    int target_M = atoi(argv[5]), cap_M = atoi(argv[6]);
    double T0 = atof(argv[7]), T1 = atof(argv[8]);
    uint64_t seed = (argc >= 10) ? strtoull(argv[9], nullptr, 10) : 6001ULL;

    // Build offsets
    std::vector<uint8_t> h_offs(DEG * 6);
    for (int k = 0; k < DEG; ++k) {
        int tmp = k;
        for (int i = 5; i >= 0; --i) {
            int d = (tmp % 3) - 1; tmp /= 3;
            h_offs[k * 6 + i] = (uint8_t)((d + 7) % 7);
        }
    }

    // Load seeds (may have E >= 0!)
    std::vector<std::vector<int32_t>> seeds;
    {
        std::ifstream sf(spath, std::ios::binary);
        if (sf) {
            uint32_t ns = 0; sf.read((char *)&ns, 4);
            seeds.resize(ns);
            for (uint32_t i = 0; i < ns; ++i) {
                uint32_t sz = 0; sf.read((char *)&sz, 4);
                seeds[i].resize(sz);
                sf.read((char *)seeds[i].data(), sz * 4);
            }
        }
    }

    // Host-side initialization of bits, cnt, slit, line, members, cur_E (exact!)
    std::vector<uint64_t> h_bits((size_t)R * WORDS, 0ULL);
    std::vector<uint64_t> h_best_bits((size_t)R * WORDS, 0ULL);
    std::vector<uint8_t>  h_cnt((size_t)R * NV, 0);
    std::vector<uint8_t>  h_slit((size_t)R * NV, 0);
    std::vector<uint8_t>  h_line((size_t)R * 6 * NLINES, 0);
    std::vector<int32_t>  h_mem((size_t)R * MAX_M, 0);
    std::vector<int32_t>  h_best_M(R, 0), h_cur_M(R, 0), h_cur_E(R, 0), h_min_E(R, 99999);
    std::vector<uint64_t> h_rng(R);

    for (int r = 0; r < R; ++r) {
        uint64_t rng = seed ^ ((uint64_t)(r + 1) * 0x9E3779B97F4A7C15ULL);
        h_rng[r] = rng;
        std::vector<int32_t> pts;
        if (!seeds.empty() && r < (R * 7) / 8) {
            pts = seeds[r % seeds.size()];
        }
        // Deduplicate & adjust size to target_M
        std::vector<uint8_t> used(NV, 0);
        std::vector<int32_t> clean;
        for (int v : pts) if (v >= 0 && v < NV && !used[v]) { used[v] = 1; clean.push_back(v); }
        while ((int)clean.size() > target_M) clean.pop_back();
        while ((int)clean.size() < target_M) {
            int v = (int)(xorshift64(rng) % (uint64_t)NV);
            if (!used[v]) { used[v] = 1; clean.push_back(v); }
        }
        uint64_t *rb = h_bits.data() + (size_t)r * WORDS;
        uint8_t  *rc = h_cnt.data() + (size_t)r * NV;
        uint8_t  *rs = h_slit.data() + (size_t)r * NV;
        uint8_t  *rl = h_line.data() + (size_t)r * 6 * NLINES;
        int32_t  *rm = h_mem.data() + (size_t)r * MAX_M;
        for (size_t i = 0; i < clean.size(); ++i) {
            int v = clean[i];
            rm[i] = v;
            rb[v >> 6] |= (1ULL << (v & 63));
            for (int k = 0; k < DEG; ++k) rc[shift_d6(v, h_offs.data() + k * 6)]++;
            for (int j = 0; j < 12; ++j) rs[slit_nbr_d6(v, j)]++;
            for (int ax = 0; ax < 6; ++ax) rl[ax * NLINES + line_id_d6(v, ax)]++;
        }
        int twiceE = 0;
        for (int v : clean) twiceE += ((int)rc[v] - 1);
        h_cur_M[r] = (int)clean.size();
        h_cur_E[r] = twiceE / 2;
        h_min_E[r] = twiceE / 2;
        if (twiceE == 0) {
            h_best_M[r] = (int)clean.size();
            memcpy(h_best_bits.data() + (size_t)r * WORDS, rb, WORDS * 8);
        }
    }

    // Allocate VRAM (~26 MiB for R=64!)
    uint64_t *d_bits, *d_best_bits, *d_rng;
    uint8_t *d_cnt, *d_slit, *d_line, *d_offs;
    int32_t *d_mem, *d_best_M, *d_cur_M, *d_cur_E, *d_min_E;
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_cnt, (size_t)R * NV));
    CUDA_CHECK(cudaMalloc(&d_slit, (size_t)R * NV));
    CUDA_CHECK(cudaMalloc(&d_line, (size_t)R * 6 * NLINES));
    CUDA_CHECK(cudaMalloc(&d_mem, (size_t)R * MAX_M * 4));
    CUDA_CHECK(cudaMalloc(&d_best_M, R * 4));
    CUDA_CHECK(cudaMalloc(&d_cur_M, R * 4));
    CUDA_CHECK(cudaMalloc(&d_cur_E, R * 4));
    CUDA_CHECK(cudaMalloc(&d_min_E, R * 4));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_offs, DEG * 6));

    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_best_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cnt, h_cnt.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_slit, h_slit.data(), (size_t)R * NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_line, h_line.data(), (size_t)R * 6 * NLINES, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_mem, h_mem.data(), (size_t)R * MAX_M * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_M, h_best_M.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_M, h_cur_M.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_E, h_cur_E.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_min_E, h_min_E.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_offs, h_offs.data(), DEG * 6, cudaMemcpyHostToDevice));

    printf("=== D=6 SOLITON-FOAM GIBBS FORGE: R=%d seeds=%zu target_M=%d cap_M=%d T=%.2f->%.3f secs=%.1f ===\n",
           R, seeds.size(), target_M, cap_M, T0, T1, secs);
    fflush(stdout);

    auto t_start = std::chrono::steady_clock::now();
    auto t_last = t_start;
    int burst = 0;
    int spb = 400;
    while (true) {
        auto now = std::chrono::steady_clock::now();
        double el = std::chrono::duration<double>(now - t_start).count();
        double cyc = secs / 2.0; // 2 full slow annealing cycles
        double ph = fmod(el, cyc) / cyc;
        double T = T0 * pow(T1 / T0, ph);
        // Smoothly taper soliton-foam penalty gamma from 1.0 -> 0.0 during last 30% of each cooling cycle!
        float gscale = (ph < 0.70) ? 1.0f : (float)((1.0 - ph) / 0.30);

        d6_soliton_gibbs_kernel<<<R, 256>>>(d_bits, d_best_bits, d_cnt, d_slit, d_line, d_mem,
                                            d_best_M, d_cur_M, d_cur_E, d_min_E, d_rng, d_offs,
                                            spb, (float)(1.0 / T), gscale, cap_M, burst);
        CUDA_CHECK(cudaDeviceSynchronize());
        burst++;
        now = std::chrono::steady_clock::now();
        el = std::chrono::duration<double>(now - t_start).count();
        if (std::chrono::duration<double>(now - t_last).count() >= 5.0 || el >= secs) {
            CUDA_CHECK(cudaMemcpy(h_best_M.data(), d_best_M, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_cur_M.data(), d_cur_M, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_cur_E.data(), d_cur_E, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_min_E.data(), d_min_E, R * 4, cudaMemcpyDeviceToHost));
            int bm = 0, minE_by_mode[4] = {99999, 99999, 99999, 99999};
            for (int r = 0; r < R; ++r) {
                if (h_best_M[r] > bm) bm = h_best_M[r];
                int m = r & 3;
                if (h_min_E[r] < minE_by_mode[m]) minE_by_mode[m] = h_min_E[r];
            }
            printf("[t=%5.1fs T=%.3f g=%.2f moves=%.2e] best_0edge=%d | minE(ctrl,mild,med,strong)=(%d,%d,%d,%d)\n",
                   el, T, gscale, (double)burst * spb * R, bm,
                   minE_by_mode[0], minE_by_mode[1], minE_by_mode[2], minE_by_mode[3]);
            fflush(stdout);
            t_last = now;
            if (el >= secs) break;
        }
    }

    // Export BOTH best 0-edge crystals AND lowest-E states (greedily pruned to 0-edge on CPU!)
    CUDA_CHECK(cudaMemcpy(h_bits.data(), d_bits, (size_t)R * WORDS * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_bits.data(), d_best_bits, (size_t)R * WORDS * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_M.data(), d_best_M, R * 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_cur_E.data(), d_cur_E, R * 4, cudaMemcpyDeviceToHost));

    std::vector<std::vector<int32_t>> exported;
    int best_verified = 0;
    for (int r = 0; r < R; ++r) {
        if (h_best_M[r] > 0) {
            std::vector<int32_t> pts;
            for (int w = 0; w < WORDS; ++w) {
                uint64_t wd = h_best_bits[(size_t)r * WORDS + w];
                while (wd) { int b = __builtin_ctzll(wd); wd &= (wd - 1); int v = (w << 6) + b; if (v < NV) pts.push_back(v); }
            }
            for (size_t i = 0; i < pts.size(); ++i)
                for (size_t j = i + 1; j < pts.size(); ++j)
                    if (is_adj_d6(pts[i], pts[j])) { fprintf(stderr, "CONFLICT!\n"); return 2; }
            if ((int)pts.size() > best_verified) best_verified = (int)pts.size();
            exported.push_back(std::move(pts));
        }
    }
    // Also export lowest-E current states (pruned greedily to exact 0-edge!)
    std::vector<int> ord(R);
    for (int r = 0; r < R; ++r) ord[r] = r;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_cur_E[a] < h_cur_E[b]; });
    for (int k = 0; k < std::min(8, R); ++k) {
        int r = ord[k];
        std::vector<int32_t> pts;
        for (int w = 0; w < WORDS; ++w) {
            uint64_t wd = h_bits[(size_t)r * WORDS + w];
            while (wd) { int b = __builtin_ctzll(wd); wd &= (wd - 1); int v = (w << 6) + b; if (v < NV) pts.push_back(v); }
        }
        // Greedy highest-degree edge pruning -> 100% exact 0-edge!
        while (true) {
            int worst = -1, wdeg = 0;
            for (size_t i = 0; i < pts.size(); ++i) {
                int dg = 0;
                for (size_t j = 0; j < pts.size(); ++j) if (i != j && is_adj_d6(pts[i], pts[j])) dg++;
                if (dg > wdeg) { wdeg = dg; worst = (int)i; }
            }
            if (wdeg == 0) break;
            pts.erase(pts.begin() + worst);
        }
        if ((int)pts.size() > best_verified) best_verified = (int)pts.size();
        exported.push_back(std::move(pts));
    }

    std::sort(exported.begin(), exported.end(), [](const auto &a, const auto &b) { return a.size() > b.size(); });
    if (exported.size() > 16) exported.resize(16);
    std::ofstream of(opath, std::ios::binary);
    uint32_t nout = (uint32_t)exported.size();
    of.write((const char *)&nout, 4);
    for (const auto &pts : exported) {
        uint32_t sz = (uint32_t)pts.size();
        of.write((const char *)&sz, 4);
        of.write((const char *)pts.data(), sz * 4);
    }
    printf("VERIFIED 0-EDGE D=6: best_N=%d (exported %u) -> %s\n", best_verified, nout, opath.c_str());

    cudaFree(d_bits); cudaFree(d_best_bits); cudaFree(d_cnt); cudaFree(d_slit);
    cudaFree(d_line); cudaFree(d_mem); cudaFree(d_best_M); cudaFree(d_cur_M);
    cudaFree(d_cur_E); cudaFree(d_min_E); cudaFree(d_rng); cudaFree(d_offs);
    return 0;
}
