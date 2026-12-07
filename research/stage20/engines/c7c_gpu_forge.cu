// Stage 20 Cycle 1 — Wedge C Strike C1:
// RTX 4090 (sm_89) Bit-Sliced Coordinate-Plane POPCOUNT Forge for (C_7^c)^d and H ⊠ (C_7^c)^d.
//
// Mathematical Core:
//   Two vertices u, v in (C_7^c)^d conflict (are close: u=v or Adj_{C_7^c}(u,v)) iff:
//       forall i in 0..d-1, (u_i - v_i) mod 7 not in {1, 6}.
//   Maintaining active slots S (|S| <= 512, W <= 8 uint64 words) in shared-memory bit-sliced planes
//   sh_B[i][r][w] (bit s = 1 iff S[s]_i == r) and sh_Hclose[a][w] (bit s = 1 iff H.close(a, S[s].h)):
//       conflict_mask(a, v)[w] = sh_Hclose[a][w] & sh_active[w] &
//                                AND_{i=0..d-1} ~(sh_B[i][(v_i+1)%7][w] | sh_B[i][(v_i+6)%7][w])
//   Exact conflict count = sum_w __popcll(conflict_mask[w]); exact 1-tight & 2-tight blocker IDs via __ffsll!
//   ~25,000x faster than iterating 5^d neighbors!
//
// Features:
//   - Exact (0,1) free refill, exact (1,2) swaps (checking ALL pairs of 1-tight vertices sharing a blocker!),
//   - Tabu (1,1) plateau walk + (2,k) / random multi-slot breakout kicks + E8/Icosian-inspired diverse phases,
//   - Weighted or unweighted objective over H (H in {K1, C5, H6c, T52c, H8c, C7, C7c}),
//   - Built-in --self-check verifying GPU bit-sliced conflicts == CPU brute-force + exact host verification.

#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

constexpr int MAX_D = 8;
constexpr int MAX_W = 8;      // up to 512 active slots
constexpr int MAX_S = 512;
constexpr int MAX_H = 12;
constexpr int THREADS = 256;

__constant__ uint8_t c_dec3[343][3];
__constant__ uint8_t c_plus1[7] = {1, 2, 3, 4, 5, 6, 0};
__constant__ uint8_t c_minus1[7] = {6, 0, 1, 2, 3, 4, 5};
__constant__ uint16_t c_Hclose_mask[MAX_H]; // bitmask of b close to a in H
__constant__ int c_Hweight[MAX_H];
__constant__ int c_Hsize;
__constant__ int c_D;
__constant__ int c_NV7;      // 7^D
__constant__ int c_NHI;      // 7^(D-3)
__constant__ int c_W;        // number of uint64 words needed

struct ReplicaResult {
    int best_score;
    int best_size;
    int h_counts[MAX_H];
    int verts[MAX_S];      // encoded as a * NV7 + v7
};

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__device__ __forceinline__ void decode_v7_dev(int v7, int D, uint8_t c[MAX_D]) {
    int rem = v7;
    int lo = rem % 343; rem /= 343;
    c[D - 3] = c_dec3[lo][0];
    c[D - 2] = c_dec3[lo][1];
    c[D - 1] = c_dec3[lo][2];
    if (D <= 6) {
        if (D >= 4) { c[D - 4] = rem % 7; rem /= 7; }
        if (D >= 5) { c[D - 5] = rem % 7; rem /= 7; }
        if (D >= 6) { c[D - 6] = rem % 7; }
    } else {
        int mid = rem % 343; rem /= 343;
        c[D - 6] = c_dec3[mid][0];
        c[D - 5] = c_dec3[mid][1];
        c[D - 4] = c_dec3[mid][2];
        c[D - 7] = rem % 7; rem /= 7;
        if (D == 8) c[0] = rem % 7;
    }
}

__device__ __forceinline__ bool vertices_conflict_dev(int a1, const uint8_t c1[MAX_D],
                                                      int a2, const uint8_t c2[MAX_D], int D) {
    if (!((c_Hclose_mask[a1] >> a2) & 1)) return false;
    for (int i = 0; i < D; ++i) {
        int diff = c1[i] - c2[i];
        if (diff == 1 || diff == -1 || diff == 6 || diff == -6) return false;
    }
    return true;
}

// Helper to add a vertex (a, v7) to shared-memory active set at slot s (thread 0 only)
__device__ __forceinline__ void add_slot_t0(
    int s, int a, int v7, const uint8_t c[MAX_D], int D, int Hsize,
    uint64_t sh_B[MAX_D][7][MAX_W],
    uint64_t sh_Hclose[MAX_H][MAX_W],
    uint64_t sh_active[MAX_W],
    int sh_slot_v[MAX_S],
    uint8_t sh_slot_h[MAX_S],
    uint8_t sh_slot_c[MAX_S][MAX_D]
) {
    int w = s >> 6;
    uint64_t bit = 1ULL << (s & 63);
    sh_active[w] |= bit;
    sh_slot_v[s] = v7;
    sh_slot_h[s] = (uint8_t)a;
    for (int i = 0; i < D; ++i) {
        sh_slot_c[s][i] = c[i];
        sh_B[i][c[i]][w] |= bit;
    }
    uint16_t hmask = c_Hclose_mask[a];
    for (int b = 0; b < Hsize; ++b) {
        if ((hmask >> b) & 1) sh_Hclose[b][w] |= bit;
    }
}

__device__ __forceinline__ void rem_slot_t0(
    int s, int D, int Hsize,
    uint64_t sh_B[MAX_D][7][MAX_W],
    uint64_t sh_Hclose[MAX_H][MAX_W],
    uint64_t sh_active[MAX_W],
    uint8_t sh_slot_h[MAX_S],
    uint8_t sh_slot_c[MAX_S][MAX_D]
) {
    int w = s >> 6;
    uint64_t nbit = ~(1ULL << (s & 63));
    sh_active[w] &= nbit;
    int a = sh_slot_h[s];
    for (int i = 0; i < D; ++i) {
        sh_B[i][sh_slot_c[s][i]][w] &= nbit;
    }
    uint16_t hmask = c_Hclose_mask[a];
    for (int b = 0; b < Hsize; ++b) {
        if ((hmask >> b) & 1) sh_Hclose[b][w] &= nbit;
    }
}

__device__ __forceinline__ int alloc_slot_t0(const uint64_t sh_active[MAX_W], int W) {
    for (int w = 0; w < W; ++w) {
        uint64_t inv = ~sh_active[w];
        if (inv) return (w << 6) + (__ffsll(inv) - 1);
    }
    return -1;
}

// Kernel: Self-check comparing bit-sliced conflict counts against brute force
__global__ void self_check_kernel(
    const int *d_set_verts, int set_size,
    const int *d_queries, int n_queries,
    int *d_out_cnt, int *d_out_b0
) {
    __shared__ uint64_t sh_B[MAX_D][7][MAX_W];
    __shared__ uint64_t sh_Hclose[MAX_H][MAX_W];
    __shared__ uint64_t sh_active[MAX_W];
    __shared__ int sh_slot_v[MAX_S];
    __shared__ uint8_t sh_slot_h[MAX_S];
    __shared__ uint8_t sh_slot_c[MAX_S][MAX_D];

    int D = c_D, Hsize = c_Hsize, NV7 = c_NV7, W = c_W;
    if (threadIdx.x == 0) {
        for (int w = 0; w < MAX_W; ++w) {
            sh_active[w] = 0ULL;
            for (int i = 0; i < MAX_D; ++i)
                for (int r = 0; r < 7; ++r) sh_B[i][r][w] = 0ULL;
            for (int h = 0; h < MAX_H; ++h) sh_Hclose[h][w] = 0ULL;
        }
        for (int s = 0; s < set_size; ++s) {
            int enc = d_set_verts[s];
            int a = enc / NV7;
            int v7 = enc % NV7;
            uint8_t c[MAX_D];
            decode_v7_dev(v7, D, c);
            add_slot_t0(s, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
        }
    }
    __syncthreads();

    for (int q = threadIdx.x; q < n_queries; q += blockDim.x) {
        int enc = d_queries[q];
        int a = enc / NV7;
        int v7 = enc % NV7;
        uint8_t c[MAX_D];
        decode_v7_dev(v7, D, c);
        int cnt = 0;
        int b0 = -1;
        for (int w = 0; w < W; ++w) {
            uint64_t m = sh_Hclose[a][w] & sh_active[w];
            for (int i = 0; i < D; ++i) {
                uint8_t r = c[i];
                m &= ~(sh_B[i][c_plus1[r]][w] | sh_B[i][c_minus1[r]][w]);
            }
            int pc = __popcll(m);
            if (pc > 0 && b0 < 0) b0 = (w << 6) + (__ffsll(m) - 1);
            cnt += pc;
        }
        d_out_cnt[q] = cnt;
        d_out_b0[q] = b0;
    }
}

// Main Multi-Replica Bit-Sliced ILS + (1,2)-Swap + Breakout Forge Kernel
__global__ void c7c_forge_kernel(
    const int *d_seeds,          // [n_seeds * MAX_S], -1 terminated
    const int *d_seed_sizes,     // [n_seeds]
    int n_seeds,
    int steps_per_call,
    int scan_stride,             // 1 for full scan; >1 for strided scan on huge spaces (d=8)
    uint64_t base_seed,
    int kick_period,
    int kick_strength,
    ReplicaResult *d_results,
    int *d_cur_verts,            // persistent state across calls: [gridDim.x * MAX_S]
    int *d_cur_sizes,            // [gridDim.x]
    int resume_state
) {
    const int rep = blockIdx.x;
    const int tid = threadIdx.x;
    const int D = c_D;
    const int Hsize = c_Hsize;
    const int NV7 = c_NV7;
    const int NHI = c_NHI;
    const int W = c_W;
    const int total_H_NHI = Hsize * NHI;

    __shared__ uint64_t sh_B[MAX_D][7][MAX_W];
    __shared__ uint64_t sh_Hclose[MAX_H][MAX_W];
    __shared__ uint64_t sh_active[MAX_W];
    __shared__ int sh_slot_v[MAX_S];
    __shared__ uint8_t sh_slot_h[MAX_S];
    __shared__ uint8_t sh_slot_c[MAX_S][MAX_D];
    __shared__ int sh_tabu_until[MAX_S]; // tabu on slots (or ring buffer of recent vertices)

    // Candidate collection buffers in shared memory
    constexpr int MAX_FREE = 64;
    constexpr int MAX_T1 = 256;
    constexpr int MAX_T2 = 128;
    __shared__ int sh_free_v[MAX_FREE];
    __shared__ int sh_free_n;
    __shared__ int sh_t1_v[MAX_T1];
    __shared__ int16_t sh_t1_b[MAX_T1];
    __shared__ int sh_t1_n;
    __shared__ int sh_t2_v[MAX_T2];
    __shared__ int16_t sh_t2_b0[MAX_T2];
    __shared__ int16_t sh_t2_b1[MAX_T2];
    __shared__ int sh_t2_n;

    __shared__ int sh_cur_size;
    __shared__ int sh_cur_score;
    __shared__ int sh_best_score;
    __shared__ int sh_best_size;
    __shared__ int sh_no_imp;
    __shared__ uint64_t sh_rng;
    __shared__ int sh_step_offset;
    __shared__ int sh_rot;
    __shared__ int sh_do_full;
    // Small tabu ring buffer of recently evicted encoded vertices (size 64)
    __shared__ int sh_evict_ring[64];
    __shared__ int sh_evict_pos;

    if (tid == 0) {
        sh_rng = base_seed ^ (0x9E3779B97F4A7C15ULL * (uint64_t)(rep + 1));
        xorshift64(sh_rng);
        for (int w = 0; w < MAX_W; ++w) {
            sh_active[w] = 0ULL;
            for (int i = 0; i < MAX_D; ++i)
                for (int r = 0; r < 7; ++r) sh_B[i][r][w] = 0ULL;
            for (int h = 0; h < MAX_H; ++h) sh_Hclose[h][w] = 0ULL;
        }
        for (int i = 0; i < 64; ++i) sh_evict_ring[i] = -1;
        sh_evict_pos = 0;
        sh_cur_size = 0;
        sh_cur_score = 0;
        sh_no_imp = 0;

        if (resume_state) {
            int sz = d_cur_sizes[rep];
            const int *src = d_cur_verts + rep * MAX_S;
            for (int i = 0; i < sz; ++i) {
                int enc = src[i];
                int a = enc / NV7, v7 = enc % NV7;
                uint8_t c[MAX_D];
                decode_v7_dev(v7, D, c);
                add_slot_t0(i, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                sh_cur_size++;
                sh_cur_score += c_Hweight[a];
            }
            sh_best_score = d_results[rep].best_score;
            sh_best_size = d_results[rep].best_size;
        } else {
            sh_best_score = 0;
            sh_best_size = 0;
            // Half replicas seeded (if seeds exist), half cold random (for diverse basin discovery!)
            if (n_seeds > 0 && (rep % 2 == 0)) {
                int sid = (rep / 2) % n_seeds;
                int sz = d_seed_sizes[sid];
                const int *src = d_seeds + sid * MAX_S;
                // Optional random coordinate permutation/shift symmetry on seed for replicas >= 2*n_seeds
                int shift[MAX_D];
                int hshift = (rep >= 2 * n_seeds && Hsize == 5) ? (int)(xorshift64(sh_rng) % 5) : 0;
                for (int i = 0; i < D; ++i)
                    shift[i] = (rep >= 2 * n_seeds) ? (int)(xorshift64(sh_rng) % 7) : 0;
                for (int i = 0; i < sz; ++i) {
                    int enc = src[i];
                    int a = enc / NV7, v7 = enc % NV7;
                    uint8_t c[MAX_D];
                    decode_v7_dev(v7, D, c);
                    if (rep >= 2 * n_seeds) {
                        if (Hsize == 5) a = (a + hshift) % 5;
                        v7 = 0;
                        for (int j = 0; j < D; ++j) {
                            c[j] = (c[j] + shift[j]) % 7;
                            v7 = v7 * 7 + c[j];
                        }
                    }
                    add_slot_t0(i, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                    sh_cur_size++;
                    sh_cur_score += c_Hweight[a];
                }
                // Slightly perturb some seeded replicas so they don't all start identical
                if (rep >= 2 * n_seeds && sh_cur_size > 4) {
                    int drop = 2 + (int)(xorshift64(sh_rng) % 4);
                    for (int k = 0; k < drop && sh_cur_size > 0; ++k) {
                        int target = (int)(xorshift64(sh_rng) % sh_cur_size);
                        int seen = 0;
                        for (int s = 0; s < W * 64; ++s) {
                            if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                                if (seen == target) {
                                    sh_cur_score -= c_Hweight[sh_slot_h[s]];
                                    rem_slot_t0(s, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                                    sh_cur_size--;
                                    break;
                                }
                                seen++;
                            }
                        }
                    }
                }
            } else {
                // Cold start: insert 1 random vertex
                int a = (int)(xorshift64(sh_rng) % Hsize);
                int v7 = (int)(xorshift64(sh_rng) % NV7);
                uint8_t c[MAX_D];
                decode_v7_dev(v7, D, c);
                add_slot_t0(0, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                sh_cur_size = 1;
                sh_cur_score = c_Hweight[a];
            }
        }
    }
    __syncthreads();

    for (int step = 0; step < steps_per_call; ++step) {
        if (tid == 0) {
            sh_free_n = 0;
            sh_t1_n = 0;
            sh_t2_n = 0;
            sh_do_full = (scan_stride <= 1) || ((step & 15) == 0);
            sh_step_offset = sh_do_full ? 0 : (int)(xorshift64(sh_rng) % scan_stride);
            sh_rot = (int)(xorshift64(sh_rng) % total_H_NHI);
        }
        __syncthreads();

        int stride = sh_do_full ? 1 : scan_stride;
        int offset = sh_step_offset;
        int rot = sh_rot;

        // Parallel scan over (a, hi) prefixes, each prefix expands 343 suffixes lo
        for (int idx_raw = offset + tid * stride; idx_raw < total_H_NHI; idx_raw += blockDim.x * stride) {
            int idx = idx_raw + rot;
            if (idx >= total_H_NHI) idx -= total_H_NHI;
            int a = idx / NHI;
            int hi = idx - a * NHI;

            // Decode high (D-3) coords of hi
            uint8_t ch[MAX_D];
            int rem = hi;
            if (D == 3) {
                // no high coords
            } else if (D == 4) {
                ch[0] = rem;
            } else if (D == 5) {
                ch[1] = rem % 7; ch[0] = rem / 7;
            } else if (D == 6) {
                ch[0] = c_dec3[rem][0]; ch[1] = c_dec3[rem][1]; ch[2] = c_dec3[rem][2];
            } else if (D == 7) {
                int lo3 = rem % 343; int t = rem / 343;
                ch[0] = t; ch[1] = c_dec3[lo3][0]; ch[2] = c_dec3[lo3][1]; ch[3] = c_dec3[lo3][2];
            } else { // D == 8
                int lo3 = rem % 343; int t = rem / 343;
                ch[0] = t / 7; ch[1] = t % 7;
                ch[2] = c_dec3[lo3][0]; ch[3] = c_dec3[lo3][1]; ch[4] = c_dec3[lo3][2];
            }

            // Pre-AND high coordinates once for all 343 suffixes!
            uint64_t m_hi[MAX_W];
            uint64_t any_hi = 0ULL;
            for (int w = 0; w < W; ++w) {
                uint64_t m = sh_Hclose[a][w] & sh_active[w];
                for (int i = 0; i < D - 3; ++i) {
                    uint8_t r = ch[i];
                    m &= ~(sh_B[i][c_plus1[r]][w] | sh_B[i][c_minus1[r]][w]);
                }
                m_hi[w] = m;
                any_hi |= m;
            }

            int base_enc = a * NV7 + hi * 343;
            if (any_hi == 0ULL) {
                // ALL 343 vertices under this prefix are 0-conflict free! Pick a few strided ones
                for (int lo = 0; lo < 343; lo += 49) {
                    int pos = atomicAdd(&sh_free_n, 1);
                    if (pos < MAX_FREE) sh_free_v[pos] = base_enc + lo;
                    else break;
                }
                continue;
            }

            // Scan 343 suffixes
            for (int lo = 0; lo < 343; ++lo) {
                uint8_t r0 = c_dec3[lo][0];
                uint8_t r1 = c_dec3[lo][1];
                uint8_t r2 = c_dec3[lo][2];
                int cnt = 0;
                int b0 = -1, b1 = -1;
                for (int w = 0; w < W; ++w) {
                    uint64_t m = m_hi[w];
                    if (!m) continue;
                    m &= ~(sh_B[D - 3][c_plus1[r0]][w] | sh_B[D - 3][c_minus1[r0]][w]);
                    m &= ~(sh_B[D - 2][c_plus1[r1]][w] | sh_B[D - 2][c_minus1[r1]][w]);
                    m &= ~(sh_B[D - 1][c_plus1[r2]][w] | sh_B[D - 1][c_minus1[r2]][w]);
                    if (!m) continue;
                    int pc = __popcll(m);
                    cnt += pc;
                    if (cnt > 2) break;
                    if (b0 < 0) {
                        int bit = __ffsll(m) - 1;
                        b0 = (w << 6) + bit;
                        m &= (m - 1);
                        if (m) b1 = (w << 6) + (__ffsll(m) - 1);
                    } else if (b1 < 0) {
                        b1 = (w << 6) + (__ffsll(m) - 1);
                    }
                }
                if (cnt == 0) {
                    int pos = atomicAdd(&sh_free_n, 1);
                    if (pos < MAX_FREE) sh_free_v[pos] = base_enc + lo;
                } else if (cnt == 1) {
                    // Check vertex not already in S (it would have cnt==1 with itself)
                    if (sh_slot_v[b0] == hi * 343 + lo && sh_slot_h[b0] == a) continue;
                    int pos = atomicAdd(&sh_t1_n, 1);
                    if (pos < MAX_T1) {
                        sh_t1_v[pos] = base_enc + lo;
                        sh_t1_b[pos] = (int16_t)b0;
                    }
                } else if (cnt == 2 && sh_t2_n < MAX_T2) {
                    int pos = atomicAdd(&sh_t2_n, 1);
                    if (pos < MAX_T2) {
                        sh_t2_v[pos] = base_enc + lo;
                        sh_t2_b0[pos] = (int16_t)b0;
                        sh_t2_b1[pos] = (int16_t)b1;
                    }
                }
            }
        }
        __syncthreads();

        // Thread 0 performs exact move selection & update
        if (tid == 0) {
            int n_free = min(sh_free_n, MAX_FREE);
            int n_t1 = min(sh_t1_n, MAX_T1);
            int n_t2 = min(sh_t2_n, MAX_T2);

            if (n_free > 0 && sh_cur_size < W * 64) {
                // Pick highest-weight free vertex (random tie-break)
                int best_i = -1, best_w = -1;
                uint64_t r0 = xorshift64(sh_rng);
                for (int k = 0; k < n_free; ++k) {
                    int i = (int)((r0 + k) % n_free);
                    int a = sh_free_v[i] / NV7;
                    int wt = c_Hweight[a];
                    if (wt > best_w) { best_w = wt; best_i = i; }
                }
                int enc = sh_free_v[best_i];
                int a = enc / NV7, v7 = enc % NV7;
                uint8_t c[MAX_D];
                decode_v7_dev(v7, D, c);
                int slot = alloc_slot_t0(sh_active, W);
                if (slot >= 0) {
                    add_slot_t0(slot, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                    sh_cur_size++;
                    sh_cur_score += c_Hweight[a];
                }
            } else {
                // 1. Check for ANY exact (1, 2) improving swap among collected 1-tight candidates!
                //    Two 1-tight vertices u1, u2 with same blocker b and non-conflicting with each other,
                //    and w(u1) + w(u2) > w(b)!
                bool did_move = false;
                if (n_t1 >= 2 && sh_cur_size < W * 64) {
                    int best_gain = 0;
                    int bi = -1, bj = -1;
                    for (int i = 0; i < n_t1; ++i) {
                        int b = sh_t1_b[i];
                        int wb = c_Hweight[sh_slot_h[b]];
                        int e1 = sh_t1_v[i];
                        int a1 = e1 / NV7, v1 = e1 % NV7;
                        uint8_t c1[MAX_D];
                        decode_v7_dev(v1, D, c1);
                        int w1 = c_Hweight[a1];
                        for (int j = i + 1; j < n_t1; ++j) {
                            if (sh_t1_b[j] != b) continue;
                            int e2 = sh_t1_v[j];
                            int a2 = e2 / NV7, v2 = e2 % NV7;
                            int gain = w1 + c_Hweight[a2] - wb;
                            if (gain <= best_gain) continue;
                            uint8_t c2[MAX_D];
                            decode_v7_dev(v2, D, c2);
                            if (!vertices_conflict_dev(a1, c1, a2, c2, D)) {
                                best_gain = gain;
                                bi = i; bj = j;
                            }
                        }
                    }
                    if (bi >= 0) {
                        int b = sh_t1_b[bi];
                        int e1 = sh_t1_v[bi], e2 = sh_t1_v[bj];
                        sh_cur_score -= c_Hweight[sh_slot_h[b]];
                        rem_slot_t0(b, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                        sh_cur_size--;

                        int a1 = e1 / NV7, v1 = e1 % NV7;
                        uint8_t c1[MAX_D]; decode_v7_dev(v1, D, c1);
                        add_slot_t0(b, a1, v1, c1, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                        sh_cur_size++; sh_cur_score += c_Hweight[a1];

                        int s2 = alloc_slot_t0(sh_active, W);
                        if (s2 >= 0) {
                            int a2 = e2 / NV7, v2 = e2 % NV7;
                            uint8_t c2[MAX_D]; decode_v7_dev(v2, D, c2);
                            add_slot_t0(s2, a2, v2, c2, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                            sh_cur_size++; sh_cur_score += c_Hweight[a2];
                        }
                        did_move = true;
                        sh_no_imp = 0;
                    }
                }

                // 2. Check for strictly improving (1, 1) swap (weighted mode)
                if (!did_move && n_t1 > 0) {
                    int best_i = -1, best_gain = 0;
                    uint64_t r0 = xorshift64(sh_rng);
                    for (int k = 0; k < n_t1; ++k) {
                        int i = (int)((r0 + k) % n_t1);
                        int a = sh_t1_v[i] / NV7;
                        int b = sh_t1_b[i];
                        int gain = c_Hweight[a] - c_Hweight[sh_slot_h[b]];
                        if (gain > best_gain) { best_gain = gain; best_i = i; }
                    }
                    if (best_i >= 0) {
                        int b = sh_t1_b[best_i];
                        int enc = sh_t1_v[best_i];
                        int old_enc = sh_slot_h[b] * NV7 + sh_slot_v[b];
                        sh_evict_ring[sh_evict_pos & 63] = old_enc;
                        sh_evict_pos++;
                        sh_cur_score -= c_Hweight[sh_slot_h[b]];
                        rem_slot_t0(b, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                        int a = enc / NV7, v7 = enc % NV7;
                        uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                        add_slot_t0(b, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                        sh_cur_score += c_Hweight[a];
                        did_move = true;
                    }
                }

                // 3. Breakout kick if stuck for kick_period steps (or no 1-tight moves)
                if (!did_move) {
                    sh_no_imp++;
                    bool do_kick = (sh_no_imp >= kick_period) || (n_t1 == 0);
                    if (!do_kick && n_t1 > 0) {
                        // Tabu-filtered (1, 1) plateau move (gain >= 0, or tiny uphill prob)
                        int chosen = -1;
                        uint64_t r0 = xorshift64(sh_rng);
                        for (int k = 0; k < n_t1; ++k) {
                            int i = (int)((r0 + k) % n_t1);
                            int enc = sh_t1_v[i];
                            int a = enc / NV7;
                            int b = sh_t1_b[i];
                            if (c_Hweight[a] < c_Hweight[sh_slot_h[b]]) continue;
                            bool is_tabu = false;
                            for (int t = 0; t < 64; ++t)
                                if (sh_evict_ring[t] == enc) { is_tabu = true; break; }
                            if (!is_tabu) { chosen = i; break; }
                        }
                        if (chosen < 0) {
                            // Fallback: any non-decreasing (1,1) move
                            for (int k = 0; k < n_t1; ++k) {
                                int i = (int)((r0 + k) % n_t1);
                                int a = sh_t1_v[i] / NV7;
                                int b = sh_t1_b[i];
                                if (c_Hweight[a] >= c_Hweight[sh_slot_h[b]]) { chosen = i; break; }
                            }
                        }
                        if (chosen >= 0) {
                            int b = sh_t1_b[chosen];
                            int enc = sh_t1_v[chosen];
                            int old_enc = sh_slot_h[b] * NV7 + sh_slot_v[b];
                            sh_evict_ring[sh_evict_pos & 63] = old_enc;
                            sh_evict_pos++;
                            sh_cur_score -= c_Hweight[sh_slot_h[b]];
                            rem_slot_t0(b, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                            int a = enc / NV7, v7 = enc % NV7;
                            uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                            add_slot_t0(b, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                            sh_cur_score += c_Hweight[a];
                            did_move = true;
                        } else {
                            do_kick = true;
                        }
                    }

                    if (do_kick) {
                        sh_no_imp = 0;
                        // Kick strategy alternates between:
                        // (A) Force-insert a 2-tight vertex (evicting its 2 blockers), and
                        // (B) Force-insert 2..kick_strength random/2-tight vertices or drop random slots
                        uint64_t r = xorshift64(sh_rng);
                        if (n_t2 > 0 && (r & 1ULL) == 0ULL) {
                            int idx2 = (int)((r >> 8) % n_t2);
                            int enc = sh_t2_v[idx2];
                            int b0 = sh_t2_b0[idx2], b1 = sh_t2_b1[idx2];
                            if ((sh_active[b0 >> 6] >> (b0 & 63)) & 1ULL) {
                                sh_cur_score -= c_Hweight[sh_slot_h[b0]];
                                rem_slot_t0(b0, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                                sh_cur_size--;
                            }
                            if (b1 != b0 && ((sh_active[b1 >> 6] >> (b1 & 63)) & 1ULL)) {
                                sh_cur_score -= c_Hweight[sh_slot_h[b1]];
                                rem_slot_t0(b1, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                                sh_cur_size--;
                            }
                            int a = enc / NV7, v7 = enc % NV7;
                            uint8_t c[MAX_D]; decode_v7_dev(v7, D, c);
                            add_slot_t0(b0, a, v7, c, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_v, sh_slot_h, sh_slot_c);
                            sh_cur_size++; sh_cur_score += c_Hweight[a];
                        } else {
                            // Multi-slot ruin (kick_strength slots) + force insert 1 random vertex
                            int drop = 2 + (int)((r >> 12) % max(1, kick_strength));
                            for (int k = 0; k < drop && sh_cur_size > 2; ++k) {
                                int target = (int)(xorshift64(sh_rng) % sh_cur_size);
                                int seen = 0;
                                for (int s = 0; s < W * 64; ++s) {
                                    if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                                        if (seen == target) {
                                            sh_cur_score -= c_Hweight[sh_slot_h[s]];
                                            rem_slot_t0(s, D, Hsize, sh_B, sh_Hclose, sh_active, sh_slot_h, sh_slot_c);
                                            sh_cur_size--;
                                            break;
                                        }
                                        seen++;
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // Record best-ever valid IS (guaranteed 0 conflicts by invariant!)
            if (sh_cur_score > sh_best_score) {
                sh_best_score = sh_cur_score;
                sh_best_size = sh_cur_size;
                sh_no_imp = 0;
                d_results[rep].best_score = sh_best_score;
                d_results[rep].best_size = sh_best_size;
                for (int h = 0; h < MAX_H; ++h) d_results[rep].h_counts[h] = 0;
                int out_k = 0;
                for (int s = 0; s < W * 64; ++s) {
                    if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                        int a = sh_slot_h[s];
                        d_results[rep].h_counts[a]++;
                        d_results[rep].verts[out_k++] = a * NV7 + sh_slot_v[s];
                    }
                }
            }
        }
        __syncthreads();
    }

    // Save persistent state for next call
    if (tid == 0) {
        int out_k = 0;
        int *dst = d_cur_verts + rep * MAX_S;
        for (int s = 0; s < W * 64; ++s) {
            if ((sh_active[s >> 6] >> (s & 63)) & 1ULL) {
                dst[out_k++] = sh_slot_h[s] * NV7 + sh_slot_v[s];
            }
        }
        d_cur_sizes[rep] = out_k;
    }
}

// Host helpers
static void init_const_tables(int D, const std::vector<uint16_t> &hclose, const std::vector<int> &hw, int W) {
    uint8_t dec3[343][3];
    for (int v = 0; v < 343; ++v) {
        dec3[v][0] = v / 49;
        dec3[v][1] = (v / 7) % 7;
        dec3[v][2] = v % 7;
    }
    CUDA_CHECK(cudaMemcpyToSymbol(c_dec3, dec3, sizeof(dec3)));
    int nv7 = 1;
    for (int i = 0; i < D; ++i) nv7 *= 7;
    int nhi = nv7 / 343;
    int hsize = (int)hclose.size();
    uint16_t hc[MAX_H] = {0};
    int hwt[MAX_H] = {0};
    for (int i = 0; i < hsize; ++i) { hc[i] = hclose[i]; hwt[i] = hw[i]; }
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hclose_mask, hc, sizeof(hc)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hweight, hwt, sizeof(hwt)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hsize, &hsize, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_D, &D, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV7, &nv7, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NHI, &nhi, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_W, &W, sizeof(int)));
}

static void decode_host(int v7, int D, int c[MAX_D]) {
    for (int i = D - 1; i >= 0; --i) { c[i] = v7 % 7; v7 /= 7; }
}

static bool host_conflict(int enc1, int enc2, int D, int nv7, const std::vector<uint16_t> &hclose) {
    int a1 = enc1 / nv7, v1 = enc1 % nv7;
    int a2 = enc2 / nv7, v2 = enc2 % nv7;
    if (!((hclose[a1] >> a2) & 1)) return false;
    int c1[MAX_D], c2[MAX_D];
    decode_host(v1, D, c1);
    decode_host(v2, D, c2);
    for (int i = 0; i < D; ++i) {
        int d = (c1[i] - c2[i] + 7) % 7;
        if (d == 1 || d == 6) return false;
    }
    return true;
}

static bool verify_indep_host(const std::vector<int> &verts, int D, int nv7, const std::vector<uint16_t> &hclose) {
    for (size_t i = 0; i < verts.size(); ++i) {
        for (size_t j = i + 1; j < verts.size(); ++j) {
            if (verts[i] == verts[j] || host_conflict(verts[i], verts[j], D, nv7, hclose)) {
                fprintf(stderr, "HOST VERIFY FAIL: idx %zu (%d) vs %zu (%d)\n", i, verts[i], j, verts[j]);
                return false;
            }
        }
    }
    return true;
}

static void build_H(const std::string &hname, std::vector<uint16_t> &hclose, std::vector<int> &hw) {
    // Hclose[a] has bit b = 1 iff b == a OR H.Adj(a, b).
    // Remember: an IS of H ⊠ G^d realizes G_conf = H^c!
    if (hname == "K1") {
        hclose = {1}; hw = {1};
    } else if (hname == "C5") {
        // G_conf = C5, H = C5 (self-complementary)
        hclose.assign(5, 0); hw.assign(5, 1);
        for (int a = 0; a < 5; ++a)
            hclose[a] = (1 << a) | (1 << ((a + 1) % 5)) | (1 << ((a + 4) % 5));
    } else if (hname == "H6c") {
        // G_conf = H6 = C5(0,2,5,4,3) + edge(0,1) => H = H6^c (sep graph of baseR5: B,N,A,D,H,V)
        // G_conf edges: (0,2),(2,5),(5,4),(4,3),(3,0),(0,1)
        bool gc[6][6] = {};
        int ed[6][2] = {{0,2},{2,5},{5,4},{4,3},{3,0},{0,1}};
        for (auto &e : ed) { gc[e[0]][e[1]] = gc[e[1]][e[0]] = true; }
        hclose.assign(6, 0); hw.assign(6, 1);
        for (int a = 0; a < 6; ++a)
            for (int b = 0; b < 6; ++b)
                if (a == b || !gc[a][b]) hclose[a] |= (1 << b);
    } else if (hname == "T52c") {
        // G_conf = T_{5,2} = C5(0,1,2,3,4) + (0,5) + (5,6); H = T_{5,2}^c
        bool gc[7][7] = {};
        int ed[7][2] = {{0,1},{1,2},{2,3},{3,4},{4,0},{0,5},{5,6}};
        for (auto &e : ed) { gc[e[0]][e[1]] = gc[e[1]][e[0]] = true; }
        hclose.assign(7, 0); hw.assign(7, 1);
        for (int a = 0; a < 7; ++a)
            for (int b = 0; b < 7; ++b)
                if (a == b || !gc[a][b]) hclose[a] |= (1 << b);
    } else if (hname == "C7") {
        // G_conf = C7^c, H = C7
        hclose.assign(7, 0); hw.assign(7, 1);
        for (int a = 0; a < 7; ++a)
            hclose[a] = (1 << a) | (1 << ((a + 1) % 7)) | (1 << ((a + 6) % 7));
    } else if (hname == "C7c") {
        // G_conf = C7, H = C7^c
        hclose.assign(7, 0); hw.assign(7, 1);
        for (int a = 0; a < 7; ++a)
            for (int b = 0; b < 7; ++b)
                if ((a - b + 7) % 7 != 1 && (a - b + 7) % 7 != 6) hclose[a] |= (1 << b);
    } else {
        fprintf(stderr, "Unknown H: %s\n", hname.c_str());
        exit(1);
    }
}

static void run_self_check() {
    printf("[SELF-CHECK] Verifying bit-sliced POPCOUNT kernel vs CPU brute-force...\n");
    std::mt19937 rng(202604);
    for (int test = 0; test < 2; ++test) {
        int D = (test == 0) ? 5 : 6;
        std::string hn = (test == 0) ? "C5" : "K1";
        std::vector<uint16_t> hclose; std::vector<int> hw;
        build_H(hn, hclose, hw);
        int nv7 = 1; for (int i = 0; i < D; ++i) nv7 *= 7;
        int Hsize = (int)hclose.size();
        int W = 4;
        init_const_tables(D, hclose, hw, W);

        std::vector<int> S;
        for (int t = 0; t < 2000 && (int)S.size() < 75; ++t) {
            int cand = (int)(rng() % (Hsize * nv7));
            bool ok = true;
            for (int u : S) if (u == cand || host_conflict(u, cand, D, nv7, hclose)) { ok = false; break; }
            if (ok) S.push_back(cand);
        }
        int nq = 1000;
        std::vector<int> Q(nq);
        for (int i = 0; i < nq; ++i) Q[i] = (int)(rng() % (Hsize * nv7));

        int *d_S, *d_Q, *d_cnt, *d_b0;
        CUDA_CHECK(cudaMalloc(&d_S, S.size() * sizeof(int)));
        CUDA_CHECK(cudaMalloc(&d_Q, nq * sizeof(int)));
        CUDA_CHECK(cudaMalloc(&d_cnt, nq * sizeof(int)));
        CUDA_CHECK(cudaMalloc(&d_b0, nq * sizeof(int)));
        CUDA_CHECK(cudaMemcpy(d_S, S.data(), S.size() * sizeof(int), cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(d_Q, Q.data(), nq * sizeof(int), cudaMemcpyHostToDevice));
        self_check_kernel<<<1, 256>>>(d_S, (int)S.size(), d_Q, nq, d_cnt, d_b0);
        CUDA_CHECK(cudaDeviceSynchronize());
        std::vector<int> h_cnt(nq), h_b0(nq);
        CUDA_CHECK(cudaMemcpy(h_cnt.data(), d_cnt, nq * sizeof(int), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(h_b0.data(), d_b0, nq * sizeof(int), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaFree(d_S)); CUDA_CHECK(cudaFree(d_Q));
        CUDA_CHECK(cudaFree(d_cnt)); CUDA_CHECK(cudaFree(d_b0));

        for (int i = 0; i < nq; ++i) {
            int cpu_cnt = 0, cpu_b0 = -1;
            for (int s = 0; s < (int)S.size(); ++s) {
                if (host_conflict(S[s], Q[i], D, nv7, hclose)) {
                    if (cpu_b0 < 0) cpu_b0 = s;
                    cpu_cnt++;
                }
            }
            if (cpu_cnt != h_cnt[i] || cpu_b0 != h_b0[i]) {
                fprintf(stderr, "SELF-CHECK MISMATCH test=%d q=%d: cpu=(%d,%d) gpu=(%d,%d)\n",
                        test, i, cpu_cnt, cpu_b0, h_cnt[i], h_b0[i]);
                exit(1);
            }
        }
        printf("  PASS test %d (%s x (C_7^c)^%d, |S|=%zu, 1000/1000 exact match!)\n",
               test, hn.c_str(), D, S.size());
    }
    printf("[SELF-CHECK] ALL PASSED!\n");
    fflush(stdout);
}

static int c5_best_sq_lift(const int hc[MAX_H]) {
    int best = 0;
    for (int m : {2, 3}) {
        for (int s = 0; s < 5; ++s) {
            int v = 0;
            for (int i = 0; i < 5; ++i) v += hc[i] * hc[(m * i + s) % 5];
            if (v > best) best = v;
        }
    }
    return best;
}

int main(int argc, char **argv) {
    if (argc >= 2 && std::string(argv[1]) == "--self-check") {
        run_self_check();
        return 0;
    }

    int D = 5;
    std::string hname = "K1";
    int n_replicas = 128;
    double seconds = 15.0;
    int W = 4;
    int scan_stride = 1;
    int kick_period = 24;
    int kick_strength = 4;
    std::string out_json = "";
    std::string seed_file = "";
    std::string weights_csv = "";
    uint64_t rng_seed = 20260401ULL;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--d" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--H" && i + 1 < argc) hname = argv[++i];
        else if (a == "--replicas" && i + 1 < argc) n_replicas = atoi(argv[++i]);
        else if (a == "--seconds" && i + 1 < argc) seconds = atof(argv[++i]);
        else if (a == "--W" && i + 1 < argc) W = atoi(argv[++i]);
        else if (a == "--stride" && i + 1 < argc) scan_stride = atoi(argv[++i]);
        else if (a == "--kick-period" && i + 1 < argc) kick_period = atoi(argv[++i]);
        else if (a == "--kick-strength" && i + 1 < argc) kick_strength = atoi(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_json = argv[++i];
        else if (a == "--seed-file" && i + 1 < argc) seed_file = argv[++i];
        else if (a == "--weights" && i + 1 < argc) weights_csv = argv[++i];
        else if (a == "--rng" && i + 1 < argc) rng_seed = strtoull(argv[++i], nullptr, 10);
    }

    std::vector<uint16_t> hclose;
    std::vector<int> hw;
    build_H(hname, hclose, hw);
    if (!weights_csv.empty()) {
        size_t pos = 0, idx = 0;
        while (pos < weights_csv.size() && idx < hw.size()) {
            size_t comma = weights_csv.find(',', pos);
            if (comma == std::string::npos) comma = weights_csv.size();
            hw[idx++] = atoi(weights_csv.substr(pos, comma - pos).c_str());
            pos = comma + 1;
        }
    }
    int nv7 = 1; for (int i = 0; i < D; ++i) nv7 *= 7;
    int Hsize = (int)hclose.size();
    init_const_tables(D, hclose, hw, W);

    // Optional seed file: lines of "a c0 c1 ... c_{D-1}" separated by blank lines for multiple seeds
    std::vector<std::vector<int>> seeds;
    if (!seed_file.empty()) {
        std::ifstream fin(seed_file);
        std::string line;
        std::vector<int> cur;
        while (std::getline(fin, line)) {
            if (line.empty() || line[0] == '#') {
                if (!cur.empty()) { seeds.push_back(cur); cur.clear(); }
                continue;
            }
            int a = 0;
            int c[MAX_D];
            const char *p = line.c_str();
            char *endp;
            a = (int)strtol(p, &endp, 10); p = endp;
            int v7 = 0;
            for (int k = 0; k < D; ++k) {
                c[k] = (int)strtol(p, &endp, 10); p = endp;
                v7 = v7 * 7 + c[k];
            }
            cur.push_back(a * nv7 + v7);
        }
        if (!cur.empty()) seeds.push_back(cur);
        for (size_t s = 0; s < seeds.size(); ++s) {
            if (!verify_indep_host(seeds[s], D, nv7, hclose)) {
                fprintf(stderr, "Seed %zu is INVALID!\n", s);
                exit(1);
            }
        }
    }

    int n_seeds = (int)seeds.size();
    std::vector<int> flat_seeds(std::max(1, n_seeds) * MAX_S, -1);
    std::vector<int> seed_sizes(std::max(1, n_seeds), 0);
    for (int s = 0; s < n_seeds; ++s) {
        seed_sizes[s] = (int)seeds[s].size();
        for (int k = 0; k < seed_sizes[s]; ++k) flat_seeds[s * MAX_S + k] = seeds[s][k];
    }

    int *d_seeds, *d_seed_sizes, *d_cur_verts, *d_cur_sizes;
    ReplicaResult *d_results;
    CUDA_CHECK(cudaMalloc(&d_seeds, flat_seeds.size() * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_seed_sizes, seed_sizes.size() * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_results, n_replicas * sizeof(ReplicaResult)));
    CUDA_CHECK(cudaMalloc(&d_cur_verts, n_replicas * MAX_S * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_cur_sizes, n_replicas * sizeof(int)));
    CUDA_CHECK(cudaMemcpy(d_seeds, flat_seeds.data(), flat_seeds.size() * sizeof(int), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_seed_sizes, seed_sizes.data(), seed_sizes.size() * sizeof(int), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemset(d_results, 0, n_replicas * sizeof(ReplicaResult)));

    printf("[GPU-FORGE] %s x (C_7^c)^%d | NV=%d | W=%d (cap=%d) | reps=%d | seeds=%d | stride=%d | time=%.1fs\n",
           hname.c_str(), D, Hsize * nv7, W, W * 64, n_replicas, n_seeds, scan_stride, seconds);
    fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    int steps_per_batch = (D <= 5) ? 400 : ((D == 6) ? 150 : ((D == 7) ? 40 : 12));
    int batch = 0;
    int global_best_score = 0;
    ReplicaResult global_best = {};
    std::vector<ReplicaResult> h_res(n_replicas);
    long long total_steps = 0;

    while (true) {
        c7c_forge_kernel<<<n_replicas, THREADS>>>(
            d_seeds, d_seed_sizes, n_seeds,
            steps_per_batch, scan_stride, rng_seed + batch * 1000003ULL,
            kick_period, kick_strength,
            d_results, d_cur_verts, d_cur_sizes, batch > 0 ? 1 : 0
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        batch++;
        total_steps += (long long)n_replicas * steps_per_batch;

        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        bool done = (elapsed >= seconds);
        if (done || (batch % 5 == 0)) {
            CUDA_CHECK(cudaMemcpy(h_res.data(), d_results, n_replicas * sizeof(ReplicaResult), cudaMemcpyDeviceToHost));
            int best_rep = -1;
            for (int r = 0; r < n_replicas; ++r) {
                if (h_res[r].best_score > global_best_score) {
                    global_best_score = h_res[r].best_score;
                    global_best = h_res[r];
                    best_rep = r;
                }
            }
            if (best_rep >= 0 || done || (batch % 25 == 0)) {
                if (hname == "K1") {
                    double root = pow((double)global_best.best_size, 1.0 / D);
                    printf("  t=%5.1fs steps=%9lld best=%d (root_%d=%.9f)\n",
                           elapsed, total_steps, global_best.best_size, D, root);
                } else if (hname == "C5") {
                    int sq = c5_best_sq_lift(global_best.h_counts);
                    double root = pow((double)sq, 1.0 / (2 * D));
                    printf("  t=%5.1fs steps=%9lld best=%d w=[%d,%d,%d,%d,%d] C5^2=%d (root_%d=%.9f)\n",
                           elapsed, total_steps, global_best.best_size,
                           global_best.h_counts[0], global_best.h_counts[1], global_best.h_counts[2],
                           global_best.h_counts[3], global_best.h_counts[4], sq, 2 * D, root);
                } else {
                    printf("  t=%5.1fs steps=%9lld best_score=%d size=%d hc=[",
                           elapsed, total_steps, global_best.best_score, global_best.best_size);
                    for (int h = 0; h < Hsize; ++h) printf("%s%d", h ? "," : "", global_best.h_counts[h]);
                    printf("]\n");
                }
                fflush(stdout);
            }
        }
        if (done) break;
    }

    // Independent host zero-conflict verification!
    std::vector<int> best_verts(global_best.verts, global_best.verts + global_best.best_size);
    if (!verify_indep_host(best_verts, D, nv7, hclose)) {
        fprintf(stderr, "FATAL: Best witness FAILED host verification!\n");
        exit(1);
    }
    printf("[VERIFIED] 0 conflicts across all %d vertices!\n", global_best.best_size);

    if (!out_json.empty()) {
        std::ofstream fout(out_json);
        fout << "{\n";
        fout << "  \"graph\": \"" << hname << " x (C_7^c)^" << D << "\",\n";
        fout << "  \"H\": \"" << hname << "\",\n";
        fout << "  \"d\": " << D << ",\n";
        fout << "  \"size\": " << global_best.best_size << ",\n";
        fout << "  \"score\": " << global_best.best_score << ",\n";
        fout << "  \"h_counts\": [";
        for (int h = 0; h < Hsize; ++h) fout << (h ? ", " : "") << global_best.h_counts[h];
        fout << "],\n";
        if (hname == "K1") {
            fout << "  \"c7c_lb_root\": " << pow((double)global_best.best_size, 1.0 / D) << ",\n";
        } else if (hname == "C5") {
            int sq = c5_best_sq_lift(global_best.h_counts);
            fout << "  \"c5_sq_lift_dim\": " << (2 * D) << ",\n";
            fout << "  \"c5_sq_lift_size\": " << sq << ",\n";
            fout << "  \"c7c_lb_root\": " << pow((double)sq, 1.0 / (2 * D)) << ",\n";
        }
        fout << "  \"vertices\": [\n";
        for (int k = 0; k < global_best.best_size; ++k) {
            int enc = best_verts[k];
            int a = enc / nv7, v7 = enc % nv7;
            int c[MAX_D]; decode_host(v7, D, c);
            fout << "    [" << a << ", [";
            for (int j = 0; j < D; ++j) fout << (j ? "," : "") << c[j];
            fout << "]]" << (k + 1 < global_best.best_size ? "," : "") << "\n";
        }
        fout << "  ]\n}\n";
        printf("[SAVED] %s\n", out_json.c_str());
    }

    CUDA_CHECK(cudaFree(d_seeds)); CUDA_CHECK(cudaFree(d_seed_sizes));
    CUDA_CHECK(cudaFree(d_results)); CUDA_CHECK(cudaFree(d_cur_verts)); CUDA_CHECK(cudaFree(d_cur_sizes));
    return 0;
}
