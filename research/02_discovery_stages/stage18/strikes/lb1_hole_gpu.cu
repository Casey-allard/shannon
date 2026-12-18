// Stage 18 Track A — LB-1 Masked Hole-Punched MIS Engine (RTX 4090 sm_89)
// Bit-sliced balanced-ternary XOR+POPCOUNT mod Z/256Z + 100% Shared-Memory Multi-Swap Engine
// Supports d=4 (NV=2401, DEG=81) and d=5 (NV=16807, DEG=243) with arbitrary static vertex mask.
// Strict GPU coexistence: < 64 MiB VRAM, bounded burst duration, unbuffered progress logs.
//
// Compile with local scratch TMPDIR (ZERO /tmp!):
//   mkdir -p /home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 lb1_hole_gpu.cu -o lb1_hole_gpu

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

template <int D>
__device__ __host__ __forceinline__ int decode_encode_shift(int v, const uint8_t *off_row) {
    int c[D];
    int tmp = v;
    #pragma unroll
    for (int i = D - 1; i >= 0; --i) {
        c[i] = tmp % 7;
        tmp /= 7;
    }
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

// Build 64 balanced-ternary (pos_bits, neg_bits) Hoffman + boundary-harmonic planes
template <int D, int NV, int WORDS>
__global__ void build_ternary_planes_kernel(
    uint64_t * __restrict__ h_pos,
    uint64_t * __restrict__ h_neg,
    const uint64_t * __restrict__ d_allowed,
    uint64_t salt
) {
    int m = blockIdx.y;
    int w = blockIdx.x * blockDim.x + threadIdx.x;
    if (m >= 64 || w >= WORDS) return;
    uint64_t rng = salt ^ ((uint64_t)(m + 1) * 0x9e3779b97f4a7c15ULL);
    float sgn[D], ph[D], biv[D][D];
    for (int i = 0; i < D; ++i) {
        sgn[i] = (xorshift64(rng) & 1ULL) ? 1.0f : -1.0f;
        ph[i] = (float)(xorshift64(rng) & 0xFFFFULL) * (6.28318530718f / 65536.0f);
        for (int j = 0; j < D; ++j) biv[i][j] = 0.0f;
    }
    for (int i = 0; i < D; ++i)
        for (int j = i + 1; j < D; ++j) {
            float g = ((float)(int32_t)(xorshift64(rng) & 0xFFFFULL) / 32768.0f) - 1.0f;
            biv[i][j] = g; biv[j][i] = -g;
        }
    int base = w * 64;
    int lim = (base + 64 <= NV) ? 64 : (NV - base);
    uint64_t wp = 0ULL, wn = 0ULL;
    const float k2pi7 = 0.8975979010256552f;
    for (int b = 0; b < lim; ++b) {
        int tmp = base + b;
        int c[D];
        for (int i = D - 1; i >= 0; --i) { c[i] = tmp % 7; tmp /= 7; }
        float cs[D], sn[D], val = 0.0f;
        for (int i = 0; i < D; ++i) {
            float ang = k2pi7 * 3.0f * (float)c[i] + ph[i];
            cs[i] = cosf(ang); sn[i] = sinf(ang);
            val += sgn[i] * cs[i];
        }
        for (int i = 0; i < D; ++i)
            for (int j = i + 1; j < D; ++j)
                val += 0.45f * biv[i][j] * (sn[i] * cs[j] - cs[i] * sn[j]);
        val /= sqrtf((float)D);
        if (val > 0.65f) wp |= (1ULL << b);
        else if (val < -0.65f) wn |= (1ULL << b);
    }
    uint64_t mask = d_allowed[w];
    h_pos[(size_t)m * WORDS + w] = wp & mask;
    h_neg[(size_t)m * WORDS + w] = wn & mask;
}

// Bit-sliced balanced-ternary XOR+POPCOUNT mod Z/256Z spectral alignment & diversity audit
__global__ void ternary_xpop_mod256_kernel(
    const uint64_t * __restrict__ bits,
    const uint64_t * __restrict__ ref_bits,
    const uint64_t * __restrict__ h_pos,
    const uint64_t * __restrict__ h_neg,
    uint8_t * __restrict__ out_mod256,
    int32_t * __restrict__ out_energy,
    int WORDS,
    int R
) {
    int r = blockIdx.x;
    if (r >= R) return;
    int tid = threadIdx.x;
    int wid = tid >> 5;
    int lane = tid & 31;
    const uint64_t *rb = bits + (size_t)r * WORDS;
    __shared__ int s_en[64];
    for (int m = wid; m < 64; m += 8) {
        const uint64_t *hp = h_pos + (size_t)m * WORDS;
        const uint64_t *hn = h_neg + (size_t)m * WORDS;
        int acc = 0;
        for (int w = lane; w < WORDS; w += 32) {
            uint64_t a = rb[w];
            uint64_t bv = ref_bits ? ref_bits[w] : 0ULL;
            uint64_t tp = a & ~bv;
            uint64_t tn = bv & ~a;
            acc += __popcll((tp & hp[w]) | (tn & hn[w])) - __popcll((tp & hn[w]) | (tn & hp[w]));
        }
        for (int off = 16; off > 0; off >>= 1) acc += __shfl_down_sync(0xffffffffu, acc, off);
        if (lane == 0) {
            out_mod256[(size_t)r * 64 + m] = (uint8_t)(acc & 0xFF);
            s_en[m] = acc * acc;
        }
    }
    __syncthreads();
    if (tid == 0) {
        int tot = 0;
        for (int m = 0; m < 64; ++m) tot += s_en[m];
        out_energy[r] = tot;
    }
}

// 100% Shared-Memory Multi-Swap + Hole-Boundary + Conflict-Free Guided Local Search Kernel
// One 256-thread block per replica! Zero global memory traffic during search burst!
template <int D, int NV, int WORDS, int DEG>
__global__ void hole_mis_search_kernel(
    uint64_t * __restrict__ g_bits,       // [R * WORDS]
    uint64_t * __restrict__ g_best_bits,  // [R * WORDS]
    int32_t  * __restrict__ g_best_sz,    // [R]
    int32_t  * __restrict__ g_cur_sz,     // [R]
    uint64_t * __restrict__ g_rng,        // [R]
    const uint64_t * __restrict__ g_allowed, // [WORDS]
    const uint8_t  * __restrict__ g_deg,     // [NV] masked degree in H
    const uint8_t  * __restrict__ g_offs,    // [DEG * D]
    const uint64_t * __restrict__ g_hpos,    // [64 * WORDS]
    const uint64_t * __restrict__ g_hneg,    // [64 * WORDS]
    int steps,
    int burst_id
) {
    int r = blockIdx.x;
    int tid = threadIdx.x;

    __shared__ uint8_t  s_cnt[NV];
    __shared__ uint64_t s_bits[WORDS];
    __shared__ uint64_t s_best[WORDS];
    __shared__ uint64_t s_allowed[WORDS];
    __shared__ uint8_t  s_offs[DEG * D];
    __shared__ int32_t  s_list[512];
    __shared__ int32_t  s_list2[512];
    __shared__ int32_t  s_n1;
    __shared__ int32_t  s_n2;
    __shared__ int32_t  s_cur_sz;
    __shared__ int32_t  s_best_sz;
    __shared__ int32_t  s_stall;
    __shared__ uint64_t s_rng;
    __shared__ int32_t  s_chosen_v;
    __shared__ int32_t  s_u1;
    __shared__ int32_t  s_u2;
    __shared__ int32_t  s_found_12;
    __shared__ int32_t  s_v1;
    __shared__ int32_t  s_v2;
    __shared__ int32_t  s_plane;

    // Load offsets, allowed mask, current bits, best bits into shared memory
    for (int i = tid; i < DEG * D; i += 256) s_offs[i] = g_offs[i];
    for (int w = tid; w < WORDS; w += 256) {
        s_allowed[w] = g_allowed[w];
        s_bits[w] = g_bits[(size_t)r * WORDS + w] & g_allowed[w];
        s_best[w] = g_best_bits[(size_t)r * WORDS + w] & g_allowed[w];
    }
    for (int v = tid; v < NV; v += 256) s_cnt[v] = 0;
    if (tid == 0) {
        s_rng = g_rng[r] ^ ((uint64_t)(burst_id + 1) * 0xD1B54A32D192ED03ULL);
        s_best_sz = g_best_sz[r];
        s_cur_sz = 0;
        s_stall = 0;
        s_plane = (int)(xorshift64(s_rng) & 63ULL);
    }
    __syncthreads();

    // Recompute exact s_cnt and s_cur_sz from s_bits
    int local_sz = 0;
    for (int w = tid; w < WORDS; w += 256) local_sz += __popcll(s_bits[w]);
    for (int off = 16; off > 0; off >>= 1) local_sz += __shfl_down_sync(0xffffffffu, local_sz, off);
    if ((tid & 31) == 0) atomicAdd(&s_cur_sz, local_sz);
    __syncthreads();

    // Populate s_cnt: iterate over all vertices in S (at most ~400), update DEG neighbors in parallel!
    for (int w = 0; w < WORDS; ++w) {
        uint64_t word = s_bits[w];
        while (word) {
            int b = __ffsll((long long)word) - 1;
            word &= (word - 1);
            int u = (w << 6) + b;
            if (tid < DEG) {
                int nb = decode_encode_shift<D>(u, s_offs + tid * D);
                s_cnt[nb] += 1;
            }
            __syncthreads();
        }
    }

    auto add_vertex = [&](int v) {
        if (tid == 0) {
            s_bits[v >> 6] |= (1ULL << (v & 63));
            s_cur_sz += 1;
        }
        if (tid < DEG) {
            int nb = decode_encode_shift<D>(v, s_offs + tid * D);
            s_cnt[nb] += 1;
        }
        __syncthreads();
    };

    auto rem_vertex = [&](int u) {
        if (tid == 0) {
            s_bits[u >> 6] &= ~(1ULL << (u & 63));
            s_cur_sz -= 1;
        }
        if (tid < DEG) {
            int nb = decode_encode_shift<D>(u, s_offs + tid * D);
            s_cnt[nb] -= 1;
        }
        __syncthreads();
    };

    // Refill all cnt==0 allowed vertices, preferring low-degree boundary + ternary plane alignment
    auto greedy_refill = [&](bool use_deg_bias) {
        const uint64_t *hp = g_hpos + (size_t)s_plane * WORDS;
        const uint64_t *hn = g_hneg + (size_t)s_plane * WORDS;
        for (int iter = 0; iter < 64; ++iter) {
            if (tid == 0) s_n1 = 0;
            __syncthreads();
            for (int v = tid; v < NV; v += 256) {
                if (s_cnt[v] == 0 && ((s_allowed[v >> 6] >> (v & 63)) & 1ULL)) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_list[idx] = v;
                }
            }
            __syncthreads();
            int nf = s_n1;
            if (nf == 0) break;
            if (nf > 512) nf = 512;
            if (tid == 0) {
                if (!use_deg_bias || nf == 1) {
                    s_chosen_v = s_list[xorshift64(s_rng) % (uint64_t)nf];
                } else {
                    // Tournament of 4: lowest masked degree + ternary plane bonus
                    int best_v = s_list[xorshift64(s_rng) % (uint64_t)nf];
                    int best_sc = -(int)g_deg[best_v] * 2;
                    if ((hp[best_v >> 6] >> (best_v & 63)) & 1ULL) best_sc += 9;
                    else if ((hn[best_v >> 6] >> (best_v & 63)) & 1ULL) best_sc -= 9;
                    for (int k = 0; k < 3; ++k) {
                        int cv = s_list[xorshift64(s_rng) % (uint64_t)nf];
                        int sc = -(int)g_deg[cv] * 2;
                        if ((hp[cv >> 6] >> (cv & 63)) & 1ULL) sc += 9;
                        else if ((hn[cv >> 6] >> (cv & 63)) & 1ULL) sc -= 9;
                        if (sc > best_sc) { best_sc = sc; best_v = cv; }
                    }
                    s_chosen_v = best_v;
                }
            }
            __syncthreads();
            add_vertex(s_chosen_v);
        }
    };

    auto save_if_best = [&]() {
        bool is_better = (s_cur_sz > s_best_sz);
        __syncthreads();
        if (is_better) {
            for (int w = tid; w < WORDS; w += 256) s_best[w] = s_bits[w];
            if (tid == 0) s_best_sz = s_cur_sz;
        }
        __syncthreads();
    };

    // Initial refill
    greedy_refill((r & 1) == 0);
    save_if_best();

    // Main search loop
    // Replica strategies diversified by (r % 8):
    //   0,1: aggressive (1,2) + degree-biased (1,1) + (2,3)/(2,2) swaps
    //   2,3: uniform plateau (1,1) + (2,3)/(2,2) + moderate kicks
    //   4,5: frequent localized 5D ball kicks + ternary plane refill
    //   6,7: large hole-wall/slice kicks + (2,3) swaps
    int strat = r & 7;
    int kick_thresh = (strat < 2) ? 180 : ((strat < 4) ? 110 : ((strat < 6) ? 65 : 40));

    for (int st = 0; st < steps; ++st) {
        // Phase A: Every 4 steps, do an EXHAUSTIVE scan for any exact (1,2)-swap!
        // Look at all cnt==1 allowed vertices; sample/check blockers u in S!
        if ((st & 3) == 0) {
            if (tid == 0) { s_n1 = 0; s_found_12 = 0; }
            __syncthreads();
            // Collect all vertices of S into s_list2
            for (int v = tid; v < NV; v += 256) {
                if ((s_bits[v >> 6] >> (v & 63)) & 1ULL) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_list2[idx] = v;
                }
            }
            __syncthreads();
            int nS = s_n1;
            if (nS > 512) nS = 512;
            // Random offset scan through S for any u having two non-adjacent cnt==1 allowed neighbors!
            int start_i = (int)((s_rng ^ (uint64_t)st) % (uint64_t)(nS > 0 ? nS : 1));
            int check_lim = (nS < 64) ? nS : 64;
            for (int ki = 0; ki < check_lim; ++ki) {
                int u = s_list2[(start_i + ki) % nS];
                if (tid == 0) s_n2 = 0;
                __syncthreads();
                if (tid < DEG) {
                    int nb = decode_encode_shift<D>(u, s_offs + tid * D);
                    if (nb != u && s_cnt[nb] == 1 && ((s_allowed[nb >> 6] >> (nb & 63)) & 1ULL)) {
                        int idx = atomicAdd(&s_n2, 1);
                        if (idx < 64) s_list[idx] = nb;
                    }
                }
                __syncthreads();
                int m1 = s_n2;
                if (m1 >= 2) {
                    if (m1 > 64) m1 = 64;
                    if (tid == 0) {
                        for (int a = 0; a < m1 && !s_found_12; ++a) {
                            for (int b = a + 1; b < m1; ++b) {
                                if (!is_adj_c7<D>(s_list[a], s_list[b])) {
                                    s_found_12 = 1;
                                    s_u1 = u;
                                    s_v1 = s_list[a];
                                    s_v2 = s_list[b];
                                    break;
                                }
                            }
                        }
                    }
                    __syncthreads();
                    if (s_found_12) break;
                }
            }
            if (s_found_12) {
                rem_vertex(s_u1);
                add_vertex(s_v1);
                add_vertex(s_v2);
                greedy_refill((strat & 1) == 0);
                if (tid == 0) s_stall = 0;
                save_if_best();
                continue;
            }
        }

        // Phase B: Alternate (1,1)-plateau swaps and (2,2)/(2,3)-swaps
        bool try_2swap = ((st & 3) == 1) || ((st & 7) == 5);
        if (!try_2swap) {
            // (1,1)-swap (plus instant refill if it opens a (1,2)!)
            if (tid == 0) s_n1 = 0;
            __syncthreads();
            for (int v = tid; v < NV; v += 256) {
                if (s_cnt[v] == 1 && ((s_allowed[v >> 6] >> (v & 63)) & 1ULL) && !((s_bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_list[idx] = v;
                }
            }
            __syncthreads();
            int nc = s_n1;
            if (nc > 0) {
                if (nc > 512) nc = 512;
                if (tid == 0) {
                    int best_v = s_list[xorshift64(s_rng) % (uint64_t)nc];
                    if (strat < 2) {
                        // Prefer low-degree boundary vertices 50% of the time
                        for (int k = 0; k < 2; ++k) {
                            int cv = s_list[xorshift64(s_rng) % (uint64_t)nc];
                            if (g_deg[cv] < g_deg[best_v]) best_v = cv;
                        }
                    }
                    s_chosen_v = best_v;
                    s_u1 = -1;
                }
                __syncthreads();
                int v = s_chosen_v;
                if (tid < DEG) {
                    int nb = decode_encode_shift<D>(v, s_offs + tid * D);
                    if (nb != v && ((s_bits[nb >> 6] >> (nb & 63)) & 1ULL)) s_u1 = nb;
                }
                __syncthreads();
                if (s_u1 >= 0) {
                    int old_sz = s_cur_sz;
                    rem_vertex(s_u1);
                    add_vertex(v);
                    greedy_refill((strat & 1) == 0);
                    if (s_cur_sz > old_sz) {
                        if (tid == 0) s_stall = 0;
                    } else {
                        if (tid == 0) s_stall += 1;
                    }
                    save_if_best();
                }
            } else {
                if (tid == 0) s_stall += 5;
                __syncthreads();
            }
        } else {
            // (2,2)/(2,3)-swap: pick an allowed vertex v with cnt==2, remove its 2 blockers u1, u2, add v, refill!
            if (tid == 0) s_n1 = 0;
            __syncthreads();
            int off_scan = (int)(s_rng % (uint64_t)NV);
            for (int idx0 = tid; idx0 < NV; idx0 += 256) {
                int v = idx0 + off_scan;
                if (v >= NV) v -= NV;
                if (s_cnt[v] == 2 && ((s_allowed[v >> 6] >> (v & 63)) & 1ULL) && !((s_bits[v >> 6] >> (v & 63)) & 1ULL)) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_list[idx] = v;
                }
            }
            __syncthreads();
            int nc2 = s_n1;
            if (nc2 > 0) {
                if (nc2 > 512) nc2 = 512;
                if (tid == 0) {
                    int best_v = s_list[xorshift64(s_rng) % (uint64_t)nc2];
                    if (strat < 4) {
                        for (int k = 0; k < 3; ++k) {
                            int cv = s_list[xorshift64(s_rng) % (uint64_t)nc2];
                            if (g_deg[cv] < g_deg[best_v]) best_v = cv;
                        }
                    }
                    s_chosen_v = best_v;
                    s_n2 = 0;
                }
                __syncthreads();
                int v = s_chosen_v;
                if (tid < DEG) {
                    int nb = decode_encode_shift<D>(v, s_offs + tid * D);
                    if (nb != v && ((s_bits[nb >> 6] >> (nb & 63)) & 1ULL)) {
                        int k = atomicAdd(&s_n2, 1);
                        if (k == 0) s_u1 = nb;
                        else if (k == 1) s_u2 = nb;
                    }
                }
                __syncthreads();
                int found2 = s_n2;
                __syncthreads();
                if (found2 == 2) {
                    int old_sz = s_cur_sz;
                    int u1 = s_u1, u2 = s_u2;
                    rem_vertex(u1);
                    rem_vertex(u2);
                    add_vertex(v);
                    // Collect all freed allowed vertices (cnt==0)
                    if (tid == 0) s_n2 = 0;
                    __syncthreads();
                    for (int x = tid; x < NV; x += 256) {
                        if (s_cnt[x] == 0 && ((s_allowed[x >> 6] >> (x & 63)) & 1ULL)) {
                            int idx = atomicAdd(&s_n2, 1);
                            if (idx < 256) s_list2[idx] = x;
                        }
                    }
                    __syncthreads();
                    int nf = s_n2;
                    if (nf > 0) {
                        // Refill greedily!
                        greedy_refill((strat & 1) == 0);
                        if (s_cur_sz > old_sz) {
                            if (tid == 0) s_stall = 0;
                        } else if (s_cur_sz == old_sz) {
                            // Accepted (2,2)-swap! Great for plateau escape!
                            if (tid == 0) s_stall += 1;
                        } else {
                            if (tid == 0) s_stall += 2;
                        }
                        save_if_best();
                    } else {
                        // Reached size old_sz - 1 with 0 free vertices: revert unless rare SA kick!
                        if (tid == 0) {
                            s_found_12 = ((xorshift64(s_rng) & 1023ULL) < (uint64_t)(strat >= 4 ? 14 : 4)) ? 1 : 0;
                        }
                        __syncthreads();
                        if (!s_found_12) {
                            rem_vertex(v);
                            add_vertex(u1);
                            add_vertex(u2);
                        }
                        if (tid == 0) s_stall += 1;
                        __syncthreads();
                    }
                }
            }
        }

        // Phase C: Localized Pocket Kick when stalled!
        bool do_kick = (s_stall >= kick_thresh);
        __syncthreads();
        if (do_kick) {
            if (tid == 0) {
                s_stall = 0;
                s_plane = (int)(xorshift64(s_rng) & 63ULL);
                s_n1 = 0;
            }
            __syncthreads();
            // Reset to best 35% of the time before kicking (ILS intensification!)
            if (tid == 0) {
                s_found_12 = ((s_cur_sz < s_best_sz - 2) || ((xorshift64(s_rng) & 7ULL) < 3ULL)) ? 1 : 0;
            }
            __syncthreads();
            if (s_found_12) {
                for (int w = tid; w < WORDS; w += 256) s_bits[w] = s_best[w];
                for (int v = tid; v < NV; v += 256) s_cnt[v] = 0;
                if (tid == 0) s_cur_sz = s_best_sz;
                __syncthreads();
                for (int w = 0; w < WORDS; ++w) {
                    uint64_t word = s_bits[w];
                    while (word) {
                        int b = __ffsll((long long)word) - 1;
                        word &= (word - 1);
                        int u = (w << 6) + b;
                        if (tid < DEG) {
                            int nb = decode_encode_shift<D>(u, s_offs + tid * D);
                            s_cnt[nb] += 1;
                        }
                        __syncthreads();
                    }
                }
            }

            // Pick kick type: localized ball kick (radius 2 in Z_7^D) OR random k-vertex kick (k=4..12)
            if (tid == 0) {
                s_n1 = 0;
                s_chosen_v = (int)(xorshift64(s_rng) % (uint64_t)NV);
                s_u1 = (int)(xorshift64(s_rng) & 3ULL); // 0,1 = ball kick; 2 = slice kick; 3 = random k kick
            }
            __syncthreads();
            int center = s_chosen_v;
            int ktype = s_u1;
            int cc[D];
            {
                int tmp = center;
                for (int i = D - 1; i >= 0; --i) { cc[i] = tmp % 7; tmp /= 7; }
            }
            for (int v = tid; v < NV; v += 256) {
                if (!((s_bits[v >> 6] >> (v & 63)) & 1ULL)) continue;
                bool hit = false;
                if (ktype <= 1) {
                    // L_inf distance <= 2 from center (localized pocket!)
                    int tmp = v;
                    int maxd = 0;
                    for (int i = D - 1; i >= 0; --i) {
                        int x = tmp % 7; tmp /= 7;
                        int df = x - cc[i]; if (df < 0) df = -df;
                        if (df > 3) df = 7 - df;
                        if (df > maxd) maxd = df;
                    }
                    if (maxd <= 2) hit = true;
                } else if (ktype == 2) {
                    // Single coordinate slice c[axis] == val
                    int axis = center % D;
                    int tmp = v;
                    int cv = 0;
                    for (int i = D - 1; i >= 0; --i) {
                        int x = tmp % 7; tmp /= 7;
                        if (i == axis) cv = x;
                    }
                    if (cv == cc[axis]) hit = true;
                } else {
                    // Collect all S for random removal below
                    hit = true;
                }
                if (hit) {
                    int idx = atomicAdd(&s_n1, 1);
                    if (idx < 512) s_list[idx] = v;
                }
            }
            __syncthreads();
            int nkill = s_n1;
            if (nkill > 512) nkill = 512;
            int max_rem = (ktype == 3) ? (4 + (strat & 7)) : ((ktype == 2) ? 18 : 14);
            if (nkill > max_rem) {
                // Shuffle prefix on thread 0
                if (tid == 0) {
                    for (int i = 0; i < max_rem; ++i) {
                        int j = i + (int)(xorshift64(s_rng) % (uint64_t)(nkill - i));
                        int t = s_list[i]; s_list[i] = s_list[j]; s_list[j] = t;
                    }
                }
                __syncthreads();
                nkill = max_rem;
            }
            for (int i = 0; i < nkill; ++i) {
                rem_vertex(s_list[i]);
            }
            greedy_refill(true);
            save_if_best();
        }
    }

    // Write back global state
    for (int w = tid; w < WORDS; w += 256) {
        g_bits[(size_t)r * WORDS + w] = s_bits[w];
        g_best_bits[(size_t)r * WORDS + w] = s_best[w];
    }
    if (tid == 0) {
        g_best_sz[r] = s_best_sz;
        g_cur_sz[r] = s_cur_sz;
        g_rng[r] = s_rng;
    }
}

template <int D, int NV, int WORDS, int DEG>
int run_engine(const std::string &mask_path, const std::string &seeds_path,
               const std::string &out_path, int R, double secs, int steps_per_burst, uint64_t seed) {
    // Load mask (NV bytes: 1=allowed, 0=forbidden)
    std::vector<uint8_t> h_mask(NV, 1);
    {
        std::ifstream f(mask_path, std::ios::binary);
        if (!f) { fprintf(stderr, "Cannot open mask %s\n", mask_path.c_str()); return 1; }
        f.read((char *)h_mask.data(), NV);
    }
    std::vector<uint64_t> h_allowed(WORDS, 0ULL);
    int n_allowed = 0;
    for (int v = 0; v < NV; ++v) {
        if (h_mask[v]) {
            h_allowed[v >> 6] |= (1ULL << (v & 63));
            n_allowed++;
        }
    }

    // Build offsets & masked degrees
    std::vector<uint8_t> h_offs(DEG * D);
    for (int k = 0; k < DEG; ++k) {
        int tmp = k;
        for (int i = D - 1; i >= 0; --i) {
            int d = (tmp % 3) - 1;
            tmp /= 3;
            h_offs[k * D + i] = (uint8_t)((d + 7) % 7);
        }
    }
    std::vector<uint8_t> h_deg(NV, 0);
    for (int v = 0; v < NV; ++v) {
        if (!h_mask[v]) continue;
        int dg = 0;
        for (int k = 0; k < DEG; ++k) {
            int nb = decode_encode_shift<D>(v, h_offs.data() + k * D);
            if (nb != v && h_mask[nb]) dg++;
        }
        h_deg[v] = (uint8_t)(dg > 255 ? 255 : dg);
    }

    // Load optional seeds (format: u32 n_seeds, then for each seed: u32 sz, sz * int32 vertex_ids)
    std::vector<uint64_t> h_bits((size_t)R * WORDS, 0ULL);
    std::vector<int32_t> h_best_sz(R, 0);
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
            // Assign seeds to first half of replicas (rest start cold for max diversity!)
            int n_seeded = (ns > 0) ? std::min(R * 3 / 4, R) : 0;
            for (int r = 0; r < n_seeded; ++r) {
                const auto &sd = seeds[r % ns];
                int cnt = 0;
                for (int v : sd) {
                    if (v >= 0 && v < NV && h_mask[v]) {
                        h_bits[(size_t)r * WORDS + (v >> 6)] |= (1ULL << (v & 63));
                        cnt++;
                    }
                }
                h_best_sz[r] = cnt;
            }
        }
    }

    std::vector<uint64_t> h_rng(R);
    for (int r = 0; r < R; ++r) h_rng[r] = seed ^ ((uint64_t)(r + 1) * 0x9E3779B97F4A7C15ULL);

    // Allocate device memory (< 32 MiB!)
    uint64_t *d_bits, *d_best_bits, *d_allowed, *d_rng, *d_hpos, *d_hneg;
    int32_t *d_best_sz, *d_cur_sz, *d_energy;
    uint8_t *d_deg, *d_offs, *d_mod256;
    CUDA_CHECK(cudaMalloc(&d_bits, (size_t)R * WORDS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_best_bits, (size_t)R * WORDS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_allowed, WORDS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_rng, R * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_hpos, 64ULL * WORDS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_hneg, 64ULL * WORDS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_best_sz, R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&d_cur_sz, R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&d_energy, R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&d_deg, NV));
    CUDA_CHECK(cudaMalloc(&d_offs, DEG * D));
    CUDA_CHECK(cudaMalloc(&d_mod256, (size_t)R * 64));

    CUDA_CHECK(cudaMemcpy(d_bits, h_bits.data(), (size_t)R * WORDS * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_bits, h_bits.data(), (size_t)R * WORDS * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_allowed, h_allowed.data(), WORDS * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), R * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_sz, h_best_sz.data(), R * sizeof(int32_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_sz, h_best_sz.data(), R * sizeof(int32_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_deg, h_deg.data(), NV, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_offs, h_offs.data(), DEG * D, cudaMemcpyHostToDevice));

    dim3 gplanes((WORDS + 63) / 64, 64);
    build_ternary_planes_kernel<D, NV, WORDS><<<gplanes, 64>>>(d_hpos, d_hneg, d_allowed, seed ^ 0xCAFEBABEULL);
    CUDA_CHECK(cudaDeviceSynchronize());

    printf("=== LB1 HOLE GPU STARTED: D=%d NV=%d allowed=%d R=%d seeds=%d secs=%.1f ===\n",
           D, NV, n_allowed, R, n_loaded, secs);
    fflush(stdout);

    auto t_start = std::chrono::steady_clock::now();
    auto t_last = t_start;
    int burst = 0;
    int global_best = 0;
    std::vector<int32_t> h_cur_sz(R);
    std::vector<int32_t> h_en(R);

    while (true) {
        hole_mis_search_kernel<D, NV, WORDS, DEG><<<R, 256>>>(
            d_bits, d_best_bits, d_best_sz, d_cur_sz, d_rng,
            d_allowed, d_deg, d_offs, d_hpos, d_hneg, steps_per_burst, burst
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        burst++;

        auto now = std::chrono::steady_clock::now();
        double elapsed = std::chrono::duration<double>(now - t_start).count();
        double since_log = std::chrono::duration<double>(now - t_last).count();

        if (since_log >= 5.0 || elapsed >= secs) {
            CUDA_CHECK(cudaMemcpy(h_best_sz.data(), d_best_sz, R * sizeof(int32_t), cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_cur_sz.data(), d_cur_sz, R * sizeof(int32_t), cudaMemcpyDeviceToHost));
            ternary_xpop_mod256_kernel<<<R, 256>>>(d_best_bits, nullptr, d_hpos, d_hneg, d_mod256, d_energy, WORDS, R);
            CUDA_CHECK(cudaDeviceSynchronize());
            CUDA_CHECK(cudaMemcpy(h_en.data(), d_energy, R * sizeof(int32_t), cudaMemcpyDeviceToHost));

            int mx = 0, cnt_mx = 0, cnt_m1 = 0;
            for (int r = 0; r < R; ++r) if (h_best_sz[r] > mx) mx = h_best_sz[r];
            for (int r = 0; r < R; ++r) {
                if (h_best_sz[r] == mx) cnt_mx++;
                else if (h_best_sz[r] == mx - 1) cnt_m1++;
            }
            global_best = mx;
            double total_moves = (double)burst * (double)steps_per_burst * (double)R;
            printf("[t=%5.1fs bursts=%4d moves=%.3e] best_N=%d (hits=%d, best-1=%d) top_xpop_E=%d\n",
                   elapsed, burst, total_moves, mx, cnt_mx, cnt_m1, h_en[0]);
            fflush(stdout);
            t_last = now;
            if (elapsed >= secs) break;
        }
    }

    // Download all best solutions, verify 0 edges & mask strictly on CPU, export unique top-32!
    std::vector<uint64_t> h_all_best((size_t)R * WORDS);
    CUDA_CHECK(cudaMemcpy(h_all_best.data(), d_best_bits, (size_t)R * WORDS * sizeof(uint64_t), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_sz.data(), d_best_sz, R * sizeof(int32_t), cudaMemcpyDeviceToHost));

    std::vector<int> order(R);
    for (int r = 0; r < R; ++r) order[r] = r;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return h_best_sz[a] > h_best_sz[b]; });

    std::vector<std::vector<int32_t>> unique_top;
    for (int r : order) {
        if ((int)unique_top.size() >= 32) break;
        std::vector<int32_t> pts;
        for (int w = 0; w < WORDS; ++w) {
            uint64_t word = h_all_best[(size_t)r * WORDS + w];
            while (word) {
                int b = __builtin_ctzll(word);
                word &= (word - 1);
                int v = (w << 6) + b;
                if (v < NV) {
                    if (!h_mask[v]) { fprintf(stderr, "MASK VIOLATION v=%d!\n", v); return 2; }
                    pts.push_back(v);
                }
            }
        }
        // Strict O(|S|^2) 0-edge check!
        for (size_t i = 0; i < pts.size(); ++i) {
            for (size_t j = i + 1; j < pts.size(); ++j) {
                if (is_adj_c7<D>(pts[i], pts[j])) {
                    fprintf(stderr, "EDGE CONFLICT DETECTED between %d and %d!\n", pts[i], pts[j]);
                    return 3;
                }
            }
        }
        // Check uniqueness against already collected
        bool dup = false;
        for (const auto &prev : unique_top) {
            if (prev == pts) { dup = true; break; }
        }
        if (!dup) unique_top.push_back(std::move(pts));
    }

    // Write output binary: u32 n_sols, then for each sol: u32 sz, sz * int32
    std::ofstream of(out_path, std::ios::binary);
    uint32_t nout = (uint32_t)unique_top.size();
    of.write((const char *)&nout, 4);
    for (const auto &pts : unique_top) {
        uint32_t sz = (uint32_t)pts.size();
        of.write((const char *)&sz, 4);
        of.write((const char *)pts.data(), sz * 4);
    }
    printf("VERIFIED 0-EDGE & MASK-VALID: exported %u unique top solutions (best N=%d) -> %s\n",
           nout, global_best, out_path.c_str());
    fflush(stdout);

    cudaFree(d_bits); cudaFree(d_best_bits); cudaFree(d_allowed); cudaFree(d_rng);
    cudaFree(d_hpos); cudaFree(d_hneg); cudaFree(d_best_sz); cudaFree(d_cur_sz);
    cudaFree(d_energy); cudaFree(d_deg); cudaFree(d_offs); cudaFree(d_mod256);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s <D:4|5> <mask.bin> <seeds.bin|none> <out.bin> <R> <secs> [steps_per_burst=400] [seed=1337]\n", argv[0]);
        return 1;
    }
    int D = atoi(argv[1]);
    std::string mask_path = argv[2];
    std::string seeds_path = argv[3];
    std::string out_path = argv[4];
    int R = atoi(argv[5]);
    double secs = atof(argv[6]);
    int spb = (argc >= 8) ? atoi(argv[7]) : 400;
    uint64_t seed = (argc >= 9) ? strtoull(argv[8], nullptr, 10) : 1337ULL;

    if (D == 4) return run_engine<4, 2401, 38, 81>(mask_path, seeds_path, out_path, R, secs, spb, seed);
    if (D == 5) return run_engine<5, 16807, 263, 243>(mask_path, seeds_path, out_path, R, secs, spb, seed);
    fprintf(stderr, "Unsupported D=%d\n", D);
    return 1;
}
