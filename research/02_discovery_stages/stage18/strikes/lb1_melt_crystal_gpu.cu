// Stage 18 Track A — RTX 4090 Fixed-Cardinality Gibbs/Gumbel-Max Melting-to-Freezing Crystal Forge
// Escapes Wall 4 (Local Jamming) completely by melting into conflict-tolerant liquid states (E > 0)
// and cooling via exact 256-candidate Gumbel-Max Heat-Bath / Gibbs sampling in 100% shared memory,
// auto-climbing M -> M + 1 whenever E == 0 is reached!
// Paired with bit-sliced balanced-ternary XOR+POPCOUNT mod Z/256Z spectral audit.
//
// Compile with local scratch TMPDIR:
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 lb1_melt_crystal_gpu.cu -o lb1_melt_crystal_gpu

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
    float u = rand_u01(s);
    return -logf(-logf(u));
}

template <int D>
__device__ __host__ __forceinline__ int decode_encode_shift(int v, const uint8_t *off_row) {
    int c[D];
    int tmp = v;
    #pragma unroll
    for (int i = D - 1; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
    int res = 0;
    #pragma unroll
    for (int i = 0; i < D; ++i) {
        int x = c[i] + (int)off_row[i];
        if (x >= 7) x -= 7;
        res = res * 7 + x;
    }
    return res;
}

template <int D>
__device__ __host__ __forceinline__ bool is_adj_c7(int u, int v) {
    if (u == v) return false;
    #pragma unroll
    for (int i = D - 1; i >= 0; --i) {
        int a = u % 7, b = v % 7;
        u /= 7; v /= 7;
        int df = a - b;
        if (df < 0) df = -df;
        if (df > 1 && df < 6) return false;
    }
    return true;
}

template <int D, int NV, int WORDS, int DEG>
__global__ void gibbs_crystal_forge_kernel(
    uint64_t * __restrict__ g_bits,       // [R * WORDS] current state (may have E > 0)
    uint64_t * __restrict__ g_best_bits,  // [R * WORDS] best ZERO-EDGE independent set!
    int32_t  * __restrict__ g_best_M,     // [R] best verified E==0 size
    int32_t  * __restrict__ g_cur_M,      // [R] current target cardinality M
    int32_t  * __restrict__ g_cur_E,      // [R] current undirected edge count E
    int32_t  * __restrict__ g_min_E_at_M, // [R] min E seen at current M
    uint64_t * __restrict__ g_rng,        // [R]
    const int32_t * __restrict__ g_allowed_list, // [N_ALLOWED] compact list of allowed vertex IDs
    const uint64_t * __restrict__ g_allowed_bits, // [WORDS]
    const uint8_t * __restrict__ g_offs,  // [DEG * D]
    int N_ALLOWED,
    int steps,
    float inv_T,
    int target_M_cap,
    int burst_id
) {
    int r = blockIdx.x;
    int tid = threadIdx.x;

    __shared__ uint8_t  s_cnt[NV];
    __shared__ uint64_t s_bits[WORDS];
    __shared__ uint64_t s_best[WORDS];
    __shared__ uint8_t  s_offs[DEG * D];
    __shared__ int32_t  s_members[512];
    __shared__ int32_t  s_conf_idx[512];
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

    // Per-thread independent RNG!
    uint64_t trng = g_rng[r] ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL) ^ ((uint64_t)(burst_id + 1) * 0xBF58476D1CE4E5B9ULL);
    xorshift64(trng);

    for (int i = tid; i < DEG * D; i += 256) s_offs[i] = g_offs[i];
    for (int w = tid; w < WORDS; w += 256) {
        s_bits[w] = g_bits[(size_t)r * WORDS + w] & g_allowed_bits[w];
        s_best[w] = g_best_bits[(size_t)r * WORDS + w] & g_allowed_bits[w];
    }
    for (int v = tid; v < NV; v += 256) s_cnt[v] = 0;
    if (tid == 0) {
        s_rng0 = g_rng[r] ^ ((uint64_t)(burst_id + 1) * 0xD1B54A32D192ED03ULL);
        s_best_M = g_best_M[r];
        s_M = 0;
        s_twice_E = 0;
        s_min_E = g_min_E_at_M[r];
    }
    __syncthreads();

    // Populate s_members and s_cnt from s_bits
    for (int w = 0; w < WORDS; ++w) {
        uint64_t word = s_bits[w];
        while (word) {
            int b = __ffsll((long long)word) - 1;
            word &= (word - 1);
            int u = (w << 6) + b;
            if (tid == 0 && s_M < 512) {
                s_members[s_M++] = u;
            }
            if (tid < DEG) {
                int nb = decode_encode_shift<D>(u, s_offs + tid * D);
                s_cnt[nb] += 1;
            }
            __syncthreads();
        }
    }

    // Recompute exact s_twice_E = sum_{u in S} (s_cnt[u] - 1)
    int loc_e = 0;
    for (int i = tid; i < s_M; i += 256) {
        int u = s_members[i];
        loc_e += ((int)s_cnt[u] - 1);
    }
    for (int off = 16; off > 0; off >>= 1) loc_e += __shfl_down_sync(0xffffffffu, loc_e, off);
    if ((tid & 31) == 0) atomicAdd(&s_twice_E, loc_e);
    __syncthreads();

    // If initialized below target or empty, add random allowed vertices up to g_cur_M[r]
    int init_target = g_cur_M[r];
    if (init_target > 510) init_target = 510;
    while (s_M < init_target) {
        if (tid == 0) {
            int cand = -1;
            for (int tries = 0; tries < 64; ++tries) {
                int v = g_allowed_list[xorshift64(s_rng0) % (uint64_t)N_ALLOWED];
                if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) { cand = v; break; }
            }
            if (cand < 0) {
                for (int i = 0; i < N_ALLOWED; ++i) {
                    int v = g_allowed_list[i];
                    if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) { cand = v; break; }
                }
            }
            s_win_v = cand;
            int cadd = (int)s_cnt[cand];
            s_bits[cand >> 6] |= (1ULL << (cand & 63));
            s_members[s_M++] = cand;
            s_twice_E += 2 * cadd;
        }
        __syncthreads();
        int v = s_win_v;
        if (tid < DEG) {
            int nb = decode_encode_shift<D>(v, s_offs + tid * D);
            s_cnt[nb] += 1;
        }
        __syncthreads();
    }

    // Check if already E == 0!
    auto check_and_climb = [&]() {
        bool hit_zero = (s_twice_E == 0);
        __syncthreads();
        if (!hit_zero) return;
        bool is_new_best = (s_M > s_best_M);
        __syncthreads();
        if (is_new_best) {
            for (int w = tid; w < WORDS; w += 256) s_best[w] = s_bits[w];
            if (tid == 0) s_best_M = s_M;
            __syncthreads();
        }
        // Auto-climb M -> M + 1 up to target_M_cap by picking lowest-cnt allowed vertex!
        if (s_M < target_M_cap && s_M < 510) {
            // Each thread samples 2 random allowed vertices and finds minimum cnt!
            int best_v = -1;
            int best_c = 999;
            for (int t = 0; t < 4; ++t) {
                int v = g_allowed_list[xorshift64(trng) % (uint64_t)N_ALLOWED];
                if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    int c = (int)s_cnt[v];
                    if (c < best_c) { best_c = c; best_v = v; }
                }
            }
            // Warp reduce min best_c
            float sc = -(float)best_c + 0.01f * rand_u01(trng);
            if (best_v < 0) sc = -1e9f;
            for (int off = 16; off > 0; off >>= 1) {
                float osc = __shfl_down_sync(0xffffffffu, sc, off);
                int ov = __shfl_down_sync(0xffffffffu, best_v, off);
                if (osc > sc) { sc = osc; best_v = ov; }
            }
            int wid = tid >> 5, lane = tid & 31;
            if (lane == 0) { s_warp_sc[wid] = sc; s_warp_v[wid] = best_v; }
            __syncthreads();
            if (tid == 0) {
                float bs = s_warp_sc[0]; int bv = s_warp_v[0];
                for (int w = 1; w < 8; ++w) if (s_warp_sc[w] > bs) { bs = s_warp_sc[w]; bv = s_warp_v[w]; }
                s_win_v = bv;
                int cadd = (int)s_cnt[bv];
                s_bits[bv >> 6] |= (1ULL << (bv & 63));
                s_members[s_M++] = bv;
                s_twice_E += 2 * cadd;
                s_min_E = s_twice_E / 2;
            }
            __syncthreads();
            int v = s_win_v;
            if (tid < DEG) {
                int nb = decode_encode_shift<D>(v, s_offs + tid * D);
                s_cnt[nb] += 1;
            }
            __syncthreads();
        }
    };

    check_and_climb();

    // Per-replica inverse-temperature ladder (around inv_T) so replicas cover hot->cold continuously!
    // Replicas 0..R-1 span [0.45 * inv_T, 2.2 * inv_T] smoothly!
    float r_frac = (float)(r & 31) / 31.0f; // 32 temperature rungs!
    float my_beta = inv_T * expf((r_frac - 0.5f) * 1.4f);

    for (int st = 0; st < steps; ++st) {
        // Step 1: Pick slot in s_members to relocate!
        // 65% pick a conflicting vertex (cnt[u] > 1) when E > 0, 35% pick any random member for diffusion!
        if (tid == 0) s_nconf = 0;
        __syncthreads();
        int curM = s_M;
        for (int i = tid; i < curM; i += 256) {
            if (s_cnt[s_members[i]] > 1) {
                int idx = atomicAdd(&s_nconf, 1);
                if (idx < 512) s_conf_idx[idx] = i;
            }
        }
        __syncthreads();
        if (tid == 0) {
            int ncf = s_nconf;
            int slot;
            if (ncf > 0 && ((xorshift64(s_rng0) & 15ULL) < 11ULL)) {
                slot = s_conf_idx[xorshift64(s_rng0) % (uint64_t)ncf];
            } else {
                slot = (int)(xorshift64(s_rng0) % (uint64_t)curM);
            }
            s_slot = slot;
            int u = s_members[slot];
            s_u = u;
            int crem = (int)s_cnt[u] - 1;
            s_bits[u >> 6] &= ~(1ULL << (u & 63));
            s_twice_E -= 2 * crem;
        }
        __syncthreads();

        // Remove u's neighborhood contribution from s_cnt
        int u = s_u;
        if (tid < DEG) {
            int nb = decode_encode_shift<D>(u, s_offs + tid * D);
            s_cnt[nb] -= 1;
        }
        __syncthreads();

        // Step 2: 256-candidate Gumbel-Max Exact Gibbs Sampling!
        // Thread 0 evaluates keeping u; threads 1..255 each evaluate 2 random allowed vertices v not in S!
        int best_v = -1;
        float best_sc = -1e30f;
        if (tid == 0) {
            best_v = u;
            best_sc = -my_beta * (float)s_cnt[u] + rand_gumbel(trng);
        } else {
            // When E <= 8 (near crystal!), double candidate scan to 4 per thread (1020 cands/move)!
            int nc_th = (s_twice_E <= 16) ? 4 : 2;
            for (int k = 0; k < nc_th; ++k) {
                int v = g_allowed_list[xorshift64(trng) % (uint64_t)N_ALLOWED];
                if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    float sc = -my_beta * (float)s_cnt[v] + rand_gumbel(trng);
                    if (sc > best_sc) { best_sc = sc; best_v = v; }
                }
            }
        }

        // Warp-level argmax reduction
        for (int off = 16; off > 0; off >>= 1) {
            float osc = __shfl_down_sync(0xffffffffu, best_sc, off);
            int ov = __shfl_down_sync(0xffffffffu, best_v, off);
            if (osc > best_sc) { best_sc = osc; best_v = ov; }
        }
        int wid = tid >> 5, lane = tid & 31;
        if (lane == 0) { s_warp_sc[wid] = best_sc; s_warp_v[wid] = best_v; }
        __syncthreads();

        if (tid == 0) {
            float bs = s_warp_sc[0]; int bv = s_warp_v[0];
            for (int w = 1; w < 8; ++w) {
                if (s_warp_sc[w] > bs) { bs = s_warp_sc[w]; bv = s_warp_v[w]; }
            }
            s_win_v = bv;
            int cadd = (int)s_cnt[bv];
            s_bits[bv >> 6] |= (1ULL << (bv & 63));
            s_members[s_slot] = bv;
            s_twice_E += 2 * cadd;
            int curE = s_twice_E >> 1;
            if (curE < s_min_E) s_min_E = curE;
        }
        __syncthreads();

        // Add winner v's neighborhood contribution to s_cnt
        int win_v = s_win_v;
        if (tid < DEG) {
            int nb = decode_encode_shift<D>(win_v, s_offs + tid * D);
            s_cnt[nb] += 1;
        }
        __syncthreads();

        // If hit E == 0, save best and auto-climb M -> M + 1!
        if (s_twice_E == 0) {
            check_and_climb();
        }
    }

    // Write back global state
    for (int w = tid; w < WORDS; w += 256) {
        g_bits[(size_t)r * WORDS + w] = s_bits[w];
        g_best_bits[(size_t)r * WORDS + w] = s_best[w];
    }
    if (tid == 0) {
        g_best_M[r] = s_best_M;
        g_cur_M[r] = s_M;
        g_cur_E[r] = s_twice_E >> 1;
        g_min_E_at_M[r] = s_min_E;
        g_rng[r] = s_rng0;
    }
}

template <int D, int NV, int WORDS, int DEG>
int run_forge(const std::string &mask_path, const std::string &seeds_path,
              const std::string &out_path, int R, double secs,
              int start_M, int cap_M, double T_start, double T_end, uint64_t seed) {
    std::vector<uint8_t> h_mask(NV, 1);
    {
        std::ifstream f(mask_path, std::ios::binary);
        if (!f) { fprintf(stderr, "Cannot open mask %s\n", mask_path.c_str()); return 1; }
        f.read((char *)h_mask.data(), NV);
    }
    std::vector<uint64_t> h_allowed_bits(WORDS, 0ULL);
    std::vector<int32_t> h_allowed_list;
    for (int v = 0; v < NV; ++v) {
        if (h_mask[v]) {
            h_allowed_bits[v >> 6] |= (1ULL << (v & 63));
            h_allowed_list.push_back(v);
        }
    }
    int N_ALLOWED = (int)h_allowed_list.size();

    std::vector<uint8_t> h_offs(DEG * D);
    for (int k = 0; k < DEG; ++k) {
        int tmp = k;
        for (int i = D - 1; i >= 0; --i) {
            int d = (tmp % 3) - 1;
            tmp /= 3;
            h_offs[k * D + i] = (uint8_t)((d + 7) % 7);
        }
    }

    std::vector<uint64_t> h_bits((size_t)R * WORDS, 0ULL);
    std::vector<uint64_t> h_best_bits((size_t)R * WORDS, 0ULL);
    std::vector<int32_t> h_best_M(R, 0), h_cur_M(R, start_M), h_cur_E(R, 9999), h_min_E(R, 9999);
    // Spread starting M across replicas: half start at start_M (climbing), half start at intermediate targets up to cap_M!
    for (int r = 0; r < R; ++r) {
        if (r >= R / 2 && cap_M > start_M) {
            h_cur_M[r] = start_M + ((r - R / 2) % (cap_M - start_M + 1));
        }
    }

    int n_loaded = 0;
    if (!seeds_path.empty() && seeds_path != "none") {
        std::ifstream sf(seeds_path, std::ios::binary);
        if (sf) {
            uint32_t ns = 0;
            sf.read((char *)&ns, 4);
            std::vector<std::vector<int32_t>> seeds(ns);
            for (uint32_t i = 0; i < ns; ++i) {
                uint32_t sz = 0;
                sf.read((char *)&sz, 4);
                seeds[i].resize(sz);
                sf.read((char *)seeds[i].data(), sz * 4);
            }
            n_loaded = (int)ns;
            // Seed ONLY 1/3 of replicas; leave 2/3 completely COLD random melt!
            int n_seeded = (ns > 0) ? (R / 3) : 0;
            for (int r = 0; r < n_seeded; ++r) {
                const auto &sd = seeds[r % ns];
                int cnt = 0;
                for (int v : sd) {
                    if (v >= 0 && v < NV && h_mask[v]) {
                        h_bits[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
                        h_best_bits[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
                        cnt++;
                    }
                }
                h_best_M[r] = cnt;
                if (cnt > h_cur_M[r]) h_cur_M[r] = cnt;
            }
        }
    }

    std::vector<uint64_t> h_rng(R);
    for (int r = 0; r < R; ++r) h_rng[r] = seed ^ ((uint64_t)(r + 1) * 0x9E3779B97F4A7C15ULL);

    uint64_t *d_bits, *d_best_bits, *d_allowed_bits, *d_rng;
    int32_t *d_best_M, *d_cur_M, *d_cur_E, *d_min_E, *d_allowed_list;
    uint8_t *d_offs;
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_allowed_bits, WORDS * 8));
    CUDA_CHECK(cudaMalloc(&d_rng, R * 8));
    CUDA_CHECK(cudaMalloc(&d_best_M, R * 4));
    CUDA_CHECK(cudaMalloc(&d_cur_M, R * 4));
    CUDA_CHECK(cudaMalloc(&d_cur_E, R * 4));
    CUDA_CHECK(cudaMalloc(&d_min_E, R * 4));
    CUDA_CHECK(cudaMalloc(&d_allowed_list, N_ALLOWED * 4));
    CUDA_CHECK(cudaMalloc(&d_offs, DEG * D));

    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_best_bits.data(), (size_t)R * WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_allowed_bits, h_allowed_bits.data(), WORDS * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * 8, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_M, h_best_M.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_M, h_cur_M.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_E, h_cur_E.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_min_E, h_min_E.data(), R * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_allowed_list, h_allowed_list.data(), N_ALLOWED * 4, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_offs, h_offs.data(), DEG * D, cudaMemcpyHostToDevice));

    printf("=== GIBBS CRYSTAL FORGE STARTED: D=%d allowed=%d R=%d start_M=%d cap_M=%d T=%.2f->%.3f secs=%.1f seeds=%d ===\n",
           D, N_ALLOWED, R, start_M, cap_M, T_start, T_end, secs, n_loaded);
    fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    auto tlast = t0;
    int burst = 0;
    int steps_per_burst = 600;
    while (true) {
        auto now = std::chrono::steady_clock::now();
        double el = std::chrono::duration<double>(now - t0).count();
        // Smooth 3-cycle cosine/exponential cooling schedule so crystals melt, crystallize, melt, crystallize!
        double cyc_len = secs / 3.0;
        double phase = fmod(el, cyc_len) / cyc_len; // 0 -> 1
        double T = T_start * pow(T_end / T_start, phase);
        float inv_T = (float)(1.0 / T);

        gibbs_crystal_forge_kernel<D, NV, WORDS, DEG><<<R, 256>>>(
            d_bits, d_best_bits, d_best_M, d_cur_M, d_cur_E, d_min_E, d_rng,
            d_allowed_list, d_allowed_bits, d_offs, N_ALLOWED, steps_per_burst, inv_T, cap_M, burst
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        burst++;

        now = std::chrono::steady_clock::now();
        el = std::chrono::duration<double>(now - t0).count();
        if (std::chrono::duration<double>(now - tlast).count() >= 5.0 || el >= secs) {
            CUDA_CHECK(cudaMemcpy(h_best_M.data(), d_best_M, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_cur_M.data(), d_cur_M, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_cur_E.data(), d_cur_E, R * 4, cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_min_E.data(), d_min_E, R * 4, cudaMemcpyDeviceToHost));
            int bm = 0, hits = 0, top_curM = 0, minE_top = 9999;
            for (int r = 0; r < R; ++r) if (h_best_M[r] > bm) bm = h_best_M[r];
            for (int r = 0; r < R; ++r) {
                if (h_best_M[r] == bm) hits++;
                if (h_cur_M[r] > top_curM) { top_curM = h_cur_M[r]; minE_top = h_min_E[r]; }
                else if (h_cur_M[r] == top_curM && h_min_E[r] < minE_top) minE_top = h_min_E[r];
            }
            // Find min E at bm+1, mid_M, and cap_M
            int minE_next = 9999, minE_mid = 9999, minE_cap = 9999;
            int mid_M = (start_M + cap_M) / 2;
            for (int r = 0; r < R; ++r) {
                if (h_cur_M[r] == bm + 1 && h_min_E[r] < minE_next) minE_next = h_min_E[r];
                if (h_cur_M[r] == mid_M && h_min_E[r] < minE_mid) minE_mid = h_min_E[r];
                if (h_cur_M[r] == cap_M && h_min_E[r] < minE_cap) minE_cap = h_min_E[r];
            }
            double moves = (double)burst * steps_per_burst * R;
            printf("[t=%5.1fs T=%.3f moves=%.3e] best_0edge_N=%d (hits=%d) | minE(N+1=%d)=%d | minE(mid=%d)=%d | minE(cap=%d)=%d\n",
                   el, T, moves, bm, hits, bm + 1, minE_next, mid_M, minE_mid, cap_M, minE_cap);
            fflush(stdout);
            tlast = now;
            if (el >= secs) break;
        }
    }

    // Download, verify 100% 0-edge & mask-valid on CPU, export top 32!
    std::vector<uint64_t> h_all((size_t)R * WORDS);
    CUDA_CHECK(cudaMemcpy(h_all.data(), d_best_bits, (size_t)R * WORDS * 8, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_M.data(), d_best_M, R * 4, cudaMemcpyDeviceToHost));
    std::vector<int> ord(R);
    for (int r = 0; r < R; ++r) ord[r] = r;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_best_M[a] > h_best_M[b]; });

    std::vector<std::vector<int32_t>> top;
    int verified_best = 0;
    for (int r : ord) {
        if ((int)top.size() >= 32 || h_best_M[r] == 0) break;
        std::vector<int32_t> pts;
        for (int w = 0; w < WORDS; ++w) {
            uint64_t word = h_all[(size_t)r * WORDS + w];
            while (word) {
                int b = __builtin_ctzll(word);
                word &= (word - 1);
                int v = (w << 6) + b;
                if (v < NV) {
                    if (!h_mask[v]) { fprintf(stderr, "MASK VIOLATION %d!\n", v); return 2; }
                    pts.push_back(v);
                }
            }
        }
        for (size_t i = 0; i < pts.size(); ++i)
            for (size_t j = i + 1; j < pts.size(); ++j)
                if (is_adj_c7<D>(pts[i], pts[j])) {
                    fprintf(stderr, "EDGE CONFLICT %d-%d!\n", pts[i], pts[j]);
                    return 3;
                }
        if ((int)pts.size() > verified_best) verified_best = (int)pts.size();
        bool dup = false;
        for (const auto &p : top) if (p == pts) { dup = true; break; }
        if (!dup) top.push_back(std::move(pts));
    }

    std::ofstream of(out_path, std::ios::binary);
    uint32_t nout = (uint32_t)top.size();
    of.write((const char *)&nout, 4);
    for (const auto &pts : top) {
        uint32_t sz = (uint32_t)pts.size();
        of.write((const char *)&sz, 4);
        of.write((const char *)pts.data(), sz * 4);
    }
    printf("VERIFIED 0-EDGE & MASK-VALID: exported %u unique top crystals (best N=%d) -> %s\n",
           nout, verified_best, out_path.c_str());

    cudaFree(d_bits); cudaFree(d_best_bits); cudaFree(d_allowed_bits); cudaFree(d_rng);
    cudaFree(d_best_M); cudaFree(d_cur_M); cudaFree(d_cur_E); cudaFree(d_min_E);
    cudaFree(d_allowed_list); cudaFree(d_offs);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s <D:4|5> <mask.bin> <seeds.bin|none> <out.bin> <R> <secs> <start_M> <cap_M> <T_start> <T_end> [seed=777]\n", argv[0]);
        return 1;
    }
    int D = atoi(argv[1]);
    std::string mask_path = argv[2], seeds_path = argv[3], out_path = argv[4];
    int R = atoi(argv[5]);
    double secs = atof(argv[6]);
    int start_M = atoi(argv[7]), cap_M = atoi(argv[8]);
    double T_start = atof(argv[9]), T_end = atof(argv[10]);
    uint64_t seed = (argc >= 12) ? strtoull(argv[11], nullptr, 10) : 777ULL;

    if (D == 4) return run_forge<4, 2401, 38, 81>(mask_path, seeds_path, out_path, R, secs, start_M, cap_M, T_start, T_end, seed);
    if (D == 5) return run_forge<5, 16807, 263, 243>(mask_path, seeds_path, out_path, R, secs, start_M, cap_M, T_start, T_end, seed);
    return 1;
}
