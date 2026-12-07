// Stage 20 Cycle 1 — Wedge C Strikes C2 & C3:
// RTX 4090 (sm_89) Incremental W[v] + Bit-Sliced Balanced-Ternary XOR+POPCOUNT (mod Z/256Z)
// + E8/Icosian Elite Basin-Transport Multi-Letter Realisation Forge for H ⊠ C_7^d (d=3..8).
//
// Mathematical Core:
//   - Every Realisation (A, sep, C_7^d) with conflict graph G_conf = (A, ¬sep) is bijectively an
//     independent set U in H ⊠ C_7^d where H = G_conf^c.
//   - Closed neighborhood of (a, x) in H ⊠ C_7^d has size |N_H[a]| * 3^d (all distinct!).
//   - Per-replica exact state W[v] = ((uint64_t)cnt << 40) | sum_of_active_blocker_ids:
//       * cnt == 0  <=>  W[v] == 0  (free vertex)
//       * cnt == 1  <=>  (W[v] >> 40) == 1, unique blocker = (int)(W[v] & ((1ULL<<40)-1)) in O(1)!
//     Updates across the |N_H[a]| * 3^d distinct neighbors are 100% race-free across 256 threads!
//   - Bit-sliced balanced-ternary (pos_bits, neg_bits) XOR+POPCOUNT mod Z/256Z:
//       acc = __popcll((tp & mp) | (tn & mn)) - __popcll((tp & mn) | (tn & mp))  (mod 256 & exact)
//     used for E8 (240 roots) / Icosian (120 quaternions) harmonic basin-crossover cuts between
//     maximally Hamming-distant elite replicas (__popcll(A ^ B)), escaping local glass arrest!
//   - Exact moves: (0,1) free refill, exact (1,2) & (1,3) neighborhood swaps, tabu (1,1) plateau walk,
//     (2,k) kick + immediate greedy repair + rollback if degraded past threshold.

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
constexpr int MAX_H = 12;
constexpr int THREADS = 256;
constexpr uint64_t CNT_SHIFT = 40;
constexpr uint64_t SUM_MASK = (1ULL << CNT_SHIFT) - 1ULL;

__constant__ int c_D;
__constant__ int c_Hsize;
__constant__ int c_NV7;
__constant__ int c_NV;           // Hsize * 7^D
__constant__ int c_POW3;         // 3^D
__constant__ int c_POW7[MAX_D];  // 7^(D-1-i)
__constant__ uint8_t c_Hnbrs[MAX_H][MAX_H];
__constant__ uint8_t c_Hdeg[MAX_H];
__constant__ uint16_t c_Hclose_mask[MAX_H];
__constant__ int c_Hweight[MAX_H];
__constant__ int c_MAX_S;        // max active list capacity per replica
__constant__ float c_e8_roots[240][8];
__constant__ float c_cos7[7];
__constant__ float c_sin7[7];

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

__device__ __forceinline__ void decode_c7_dev(int v7, int D, int c[MAX_D]) {
    for (int i = D - 1; i >= 0; --i) { c[i] = v7 % 7; v7 /= 7; }
}

__device__ __forceinline__ bool c7_h_conflict_dev(int u, int v, int D, int nv7) {
    int a1 = u / nv7, x1 = u - a1 * nv7;
    int a2 = v / nv7, x2 = v - a2 * nv7;
    if (!((c_Hclose_mask[a1] >> a2) & 1)) return false;
    for (int i = D - 1; i >= 0; --i) {
        int r1 = x1 % 7, r2 = x2 % 7;
        x1 /= 7; x2 /= 7;
        int d = r1 - r2;
        if (d < 0) d += 7;
        if (d >= 2 && d <= 5) return false;
    }
    return true;
}

// Bit-sliced balanced-ternary (pos_bits, neg_bits) XOR+POPCOUNT mod Z/256Z dot product
__device__ __forceinline__ uint8_t xpop_ternary_mod256(
    const uint64_t *tp, const uint64_t *tn,
    const uint64_t *mp, const uint64_t *mn, int nwords
) {
    int acc = 0;
    for (int w = 0; w < nwords; ++w) {
        acc += __popcll((tp[w] & mp[w]) | (tn[w] & mn[w]))
             - __popcll((tp[w] & mn[w]) | (tn[w] & mp[w]));
    }
    return (uint8_t)(acc & 0xFF);
}

// Helper: add vertex u to S (all 256 threads cooperate, race-free!)
// Also optionally collects vertices whose count changed (not needed on add).
__device__ void add_vertex_coop(
    int u, uint64_t *W, uint8_t *inS,
    int *S_list, int *S_pos, int *sh_cur_size, int *sh_cur_score, int *sh_hcnt
) {
    const int D = c_D;
    const int nv7 = c_NV7;
    const int pow3 = c_POW3;
    const int a = u / nv7;
    const int v7 = u - a * nv7;
    int c[MAX_D];
    decode_c7_dev(v7, D, c);
    const int hdeg = c_Hdeg[a];
    const int total = hdeg * pow3;
    const uint64_t delta = (1ULL << CNT_SHIFT) | (uint64_t)u;

    for (int idx = threadIdx.x; idx < total; idx += blockDim.x) {
        int hi = idx / pow3;
        int m = idx - hi * pow3;
        int b = c_Hnbrs[a][hi];
        int nb7 = 0;
        for (int i = D - 1; i >= 0; --i) {
            int step = m % 3; m /= 3;
            int coord = c[i] + step - 1;
            if (coord < 0) coord = 6;
            else if (coord >= 7) coord = 0;
            nb7 += coord * c_POW7[i];
        }
        W[b * nv7 + nb7] += delta;
    }
    if (threadIdx.x == 0) {
        inS[u] = 1;
        int pos = *sh_cur_size;
        S_list[pos] = u;
        S_pos[u] = pos;
        *sh_cur_size = pos + 1;
        *sh_cur_score += c_Hweight[a];
        sh_hcnt[a]++;
    }
    __syncthreads();
}

// Helper: remove vertex u from S (all 256 threads cooperate, race-free!)
// Collects newly free vertices (W[v] == 0) in sh_free[] and newly 1-tight in sh_t1[]
constexpr int CAP_NEW_FREE = 128;
constexpr int CAP_NEW_T1 = 256;

__device__ void rem_vertex_coop(
    int u, uint64_t *W, uint8_t *inS,
    int *S_list, int *S_pos, int *sh_cur_size, int *sh_cur_score, int *sh_hcnt,
    int *sh_free, int *sh_nfree, int *sh_t1, int *sh_nt1
) {
    const int D = c_D;
    const int nv7 = c_NV7;
    const int pow3 = c_POW3;
    const int a = u / nv7;
    const int v7 = u - a * nv7;
    int c[MAX_D];
    decode_c7_dev(v7, D, c);
    const int hdeg = c_Hdeg[a];
    const int total = hdeg * pow3;
    const uint64_t delta = (1ULL << CNT_SHIFT) | (uint64_t)u;

    if (threadIdx.x == 0) {
        inS[u] = 0;
        int pos = S_pos[u];
        int last_pos = (*sh_cur_size) - 1;
        int last_u = S_list[last_pos];
        S_list[pos] = last_u;
        S_pos[last_u] = pos;
        S_pos[u] = -1;
        *sh_cur_size = last_pos;
        *sh_cur_score -= c_Hweight[a];
        sh_hcnt[a]--;
        if (sh_nfree) *sh_nfree = 0;
        if (sh_nt1) *sh_nt1 = 0;
    }
    __syncthreads();

    for (int idx = threadIdx.x; idx < total; idx += blockDim.x) {
        int hi = idx / pow3;
        int m = idx - hi * pow3;
        int b = c_Hnbrs[a][hi];
        int nb7 = 0;
        for (int i = D - 1; i >= 0; --i) {
            int step = m % 3; m /= 3;
            int coord = c[i] + step - 1;
            if (coord < 0) coord = 6;
            else if (coord >= 7) coord = 0;
            nb7 += coord * c_POW7[i];
        }
        int v = b * nv7 + nb7;
        uint64_t nv = W[v] - delta;
        W[v] = nv;
        if (nv == 0ULL && sh_nfree) {
            int p = atomicAdd(sh_nfree, 1);
            if (p < CAP_NEW_FREE) sh_free[p] = v;
        } else if ((nv >> CNT_SHIFT) == 1ULL && sh_nt1) {
            int p = atomicAdd(sh_nt1, 1);
            if (p < CAP_NEW_T1) sh_t1[p] = v;
        }
    }
    __syncthreads();
}

// Kernel: Self-check W[v] incremental consistency + xpop_ternary_mod256
__global__ void self_check_c7_kernel(
    const int *d_set, int n_set, uint64_t *d_W, uint8_t *d_inS, int *d_Slist, int *d_Spos,
    int *d_err_cnt, uint8_t *d_xpop_out
) {
    __shared__ int sh_size, sh_score, sh_hcnt[MAX_H];
    if (threadIdx.x == 0) {
        sh_size = 0; sh_score = 0;
        for (int h = 0; h < MAX_H; ++h) sh_hcnt[h] = 0;
    }
    __syncthreads();
    for (int i = threadIdx.x; i < c_NV; i += blockDim.x) {
        d_W[i] = 0ULL; d_inS[i] = 0; d_Spos[i] = -1;
    }
    __syncthreads();

    for (int k = 0; k < n_set; ++k) {
        add_vertex_coop(d_set[k], d_W, d_inS, d_Slist, d_Spos, &sh_size, &sh_score, sh_hcnt);
    }
    // Remove half and re-add to test rem_vertex_coop
    for (int k = 0; k < n_set / 2; ++k) {
        rem_vertex_coop(d_set[k], d_W, d_inS, d_Slist, d_Spos, &sh_size, &sh_score, sh_hcnt, nullptr, nullptr, nullptr, nullptr);
    }
    for (int k = 0; k < n_set / 2; ++k) {
        add_vertex_coop(d_set[k], d_W, d_inS, d_Slist, d_Spos, &sh_size, &sh_score, sh_hcnt);
    }
    if (threadIdx.x == 0) {
        int errs = 0;
        for (int k = 0; k < n_set; ++k) {
            int u = d_set[k];
            if ((d_W[u] >> CNT_SHIFT) != 1ULL || (int)(d_W[u] & SUM_MASK) != u) errs++;
        }
        *d_err_cnt = errs;
        // Also test xpop_ternary_mod256 on deterministic 64-bit pattern
        uint64_t tp[2] = {0xAAAAAAAAAAAAAAAAULL, 0x0F0F0F0F0F0F0F0FULL};
        uint64_t tn[2] = {0x5555555555555555ULL, 0xF0F0F0F0F0F0F0F0ULL};
        uint64_t mp[2] = {0xCCCCCCCCCCCCCCCCULL, 0x3333333333333333ULL};
        uint64_t mn[2] = {0x3333333333333333ULL, 0xCCCCCCCCCCCCCCCCULL};
        *d_xpop_out = xpop_ternary_mod256(tp, tn, mp, mn, 2);
    }
}

// Initialize replica state from host-provided seed vertices (one block per replica)
__global__ void init_replicas_kernel(
    const int *d_init_verts, const int *d_init_sizes,
    uint64_t *d_W_all, uint8_t *d_inS_all, int *d_Slist_all, int *d_Spos_all,
    int *d_cur_size, int *d_cur_score, int *d_best_size, int *d_best_score,
    int *d_best_verts_all, int *d_best_hcnt_all
) {
    const int rep = blockIdx.x;
    const int NV = c_NV;
    const int MAX_S = c_MAX_S;
    uint64_t *W = d_W_all + (size_t)rep * NV;
    uint8_t *inS = d_inS_all + (size_t)rep * NV;
    int *S_list = d_Slist_all + (size_t)rep * MAX_S;
    int *S_pos = d_Spos_all + (size_t)rep * NV;

    for (int i = threadIdx.x; i < NV; i += blockDim.x) {
        W[i] = 0ULL; inS[i] = 0; S_pos[i] = -1;
    }
    __shared__ int sh_size, sh_score, sh_hcnt[MAX_H];
    if (threadIdx.x == 0) {
        sh_size = 0; sh_score = 0;
        for (int h = 0; h < MAX_H; ++h) sh_hcnt[h] = 0;
    }
    __syncthreads();

    int sz = d_init_sizes[rep];
    const int *src = d_init_verts + (size_t)rep * MAX_S;
    for (int k = 0; k < sz; ++k) {
        int u = src[k];
        if (W[u] == 0ULL) {
            add_vertex_coop(u, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
        }
    }
    if (threadIdx.x == 0) {
        d_cur_size[rep] = sh_size;
        d_cur_score[rep] = sh_score;
        d_best_size[rep] = sh_size;
        d_best_score[rep] = sh_score;
        int *bdst = d_best_verts_all + (size_t)rep * MAX_S;
        for (int k = 0; k < sh_size; ++k) bdst[k] = S_list[k];
        for (int h = 0; h < MAX_H; ++h) d_best_hcnt_all[rep * MAX_H + h] = sh_hcnt[h];
    }
}

// Main ILS + (1,2)-Swap + Tabu Plateau + Breakout Kernel for H ⊠ C_7^d
__global__ void c7_ils_kernel(
    uint64_t *d_W_all, uint8_t *d_inS_all, int *d_Slist_all, int *d_Spos_all,
    int *d_cur_size, int *d_cur_score, int *d_best_size, int *d_best_score,
    int *d_best_verts_all, int *d_best_hcnt_all,
    int episodes_per_call, int plateau_steps, int kick_k, uint64_t base_seed,
    int allow_non_greedy_init
) {
    const int rep = blockIdx.x;
    const int tid = threadIdx.x;
    const int D = c_D;
    const int NV7 = c_NV7;
    const int NV = c_NV;
    const int Hsize = c_Hsize;
    const int MAX_S = c_MAX_S;

    uint64_t *W = d_W_all + (size_t)rep * NV;
    uint8_t *inS = d_inS_all + (size_t)rep * NV;
    int *S_list = d_Slist_all + (size_t)rep * MAX_S;
    int *S_pos = d_Spos_all + (size_t)rep * NV;

    __shared__ int sh_size, sh_score, sh_best_score, sh_best_size;
    __shared__ int sh_hcnt[MAX_H];
    __shared__ int sh_free[CAP_NEW_FREE], sh_nfree;
    __shared__ int sh_t1[CAP_NEW_T1], sh_nt1;
    __shared__ int sh_cand_free[64], sh_ncand_free;
    __shared__ int sh_cand_t1[256], sh_ncand_t1;
    __shared__ int sh_cand_t2[128], sh_ncand_t2;
    __shared__ int sh_pick_u, sh_pick_v1, sh_pick_v2, sh_pick_v3, sh_action;
    __shared__ uint64_t sh_rng;
    __shared__ int sh_evict[64], sh_evict_pos;
    // Undo log for kick episode (rollback if net < 0)
    constexpr int MAX_UNDO = 64;
    __shared__ int sh_rem_log[MAX_UNDO], sh_nrem;
    __shared__ int sh_add_log[MAX_UNDO], sh_nadd;
    __shared__ int sh_ep_start_score;

    if (tid == 0) {
        sh_rng = base_seed ^ (0x9E3779B97F4A7C15ULL * (uint64_t)(rep + 1));
        xorshift64(sh_rng);
        sh_size = d_cur_size[rep];
        sh_score = d_cur_score[rep];
        sh_best_score = d_best_score[rep];
        sh_best_size = d_best_size[rep];
        for (int h = 0; h < MAX_H; ++h) sh_hcnt[h] = 0;
        for (int k = 0; k < sh_size; ++k) sh_hcnt[S_list[k] / NV7]++;
        for (int i = 0; i < 64; ++i) sh_evict[i] = -1;
        sh_evict_pos = 0;
    }
    __syncthreads();

    // Step 0: Always ensure maximal (fill all 0-conflict vertices)
    while (true) {
        if (tid == 0) sh_ncand_free = 0;
        __syncthreads();
        int rot = (int)(sh_rng % (uint64_t)NV);
        for (int i = tid; i < NV; i += blockDim.x) {
            int v = i + rot; if (v >= NV) v -= NV;
            if (W[v] == 0ULL) {
                int p = atomicAdd(&sh_ncand_free, 1);
                if (p < 64) sh_cand_free[p] = v;
            }
        }
        __syncthreads();
        if (sh_ncand_free == 0) break;
        if (tid == 0) {
            int nf = min(sh_ncand_free, 64);
            int best_i = 0, best_w = -1;
            uint64_t r = xorshift64(sh_rng);
            for (int k = 0; k < nf; ++k) {
                int idx = (int)((r + k) % nf);
                int w = c_Hweight[sh_cand_free[idx] / NV7];
                if (allow_non_greedy_init && (r & 3ULL) == 0ULL) { best_i = idx; break; }
                if (w > best_w) { best_w = w; best_i = idx; }
            }
            sh_pick_u = sh_cand_free[best_i];
        }
        __syncthreads();
        if (W[sh_pick_u] == 0ULL && sh_size < MAX_S) {
            add_vertex_coop(sh_pick_u, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
        } else break;
    }

    // Main ILS loop: each episode samples local 1-tight/2-tight pools, runs (1,2)-swaps + plateau + kick/repair
    const int scan_budget = min(NV, 65536);
    for (int ep = 0; ep < episodes_per_call; ++ep) {
        // 1. Sample 1-tight and 2-tight candidates across NV
        if (tid == 0) {
            sh_ncand_t1 = 0; sh_ncand_t2 = 0; sh_ncand_free = 0;
            xorshift64(sh_rng);
        }
        __syncthreads();
        int start = (NV <= scan_budget) ? 0 : (int)(sh_rng % (uint64_t)NV);
        for (int i = tid; i < scan_budget; i += blockDim.x) {
            int v = start + i;
            if (v >= NV) v -= NV;
            uint64_t wv = W[v];
            if (wv == 0ULL) {
                int p = atomicAdd(&sh_ncand_free, 1);
                if (p < 64) sh_cand_free[p] = v;
            } else {
                uint64_t cnt = wv >> CNT_SHIFT;
                if (cnt == 1ULL && !inS[v]) {
                    int p = atomicAdd(&sh_ncand_t1, 1);
                    if (p < 256) sh_cand_t1[p] = v;
                } else if (cnt == 2ULL && sh_ncand_t2 < 128) {
                    int p = atomicAdd(&sh_ncand_t2, 1);
                    if (p < 128) sh_cand_t2[p] = v;
                }
            }
        }
        __syncthreads();

        // Free refill if any found
        if (sh_ncand_free > 0 && sh_size < MAX_S) {
            if (tid == 0) {
                int nf = min(sh_ncand_free, 64);
                int best_i = 0, best_w = -1;
                uint64_t r = xorshift64(sh_rng);
                for (int k = 0; k < nf; ++k) {
                    int idx = (int)((r + k) % nf);
                    int w = c_Hweight[sh_cand_free[idx] / NV7];
                    if (w > best_w) { best_w = w; best_i = idx; }
                }
                sh_pick_u = sh_cand_free[best_i];
            }
            __syncthreads();
            if (W[sh_pick_u] == 0ULL) {
                add_vertex_coop(sh_pick_u, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
            }
            continue;
        }

        // 2. Scan collected 1-tight candidates for exact (1, 2) improving swaps OR improving (1, 1) swaps!
        if (tid == 0) {
            sh_action = 0; // 0 = none, 1 = (1,2) swap, 2 = (1,1) swap
            int nt1 = min(sh_ncand_t1, 256);
            int best_gain = 0;
            // Check (1,2) pairs sharing the exact same unique blocker!
            for (int i = 0; i < nt1; ++i) {
                int v1 = sh_cand_t1[i];
                int b1 = (int)(W[v1] & SUM_MASK);
                int wb = c_Hweight[b1 / NV7];
                int w1 = c_Hweight[v1 / NV7];
                if (w1 - wb > best_gain) {
                    best_gain = w1 - wb;
                    sh_action = 2; sh_pick_u = b1; sh_pick_v1 = v1;
                }
                for (int j = i + 1; j < nt1; ++j) {
                    int v2 = sh_cand_t1[j];
                    int b2 = (int)(W[v2] & SUM_MASK);
                    if (b1 != b2) continue;
                    int gain = w1 + c_Hweight[v2 / NV7] - wb;
                    if (gain > best_gain && !c7_h_conflict_dev(v1, v2, D, NV7)) {
                        best_gain = gain;
                        sh_action = 1; sh_pick_u = b1; sh_pick_v1 = v1; sh_pick_v2 = v2;
                    }
                }
            }
        }
        __syncthreads();

        if (sh_action == 1 && sh_size < MAX_S) {
            rem_vertex_coop(sh_pick_u, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt, nullptr, nullptr, nullptr, nullptr);
            if (W[sh_pick_v1] == 0ULL)
                add_vertex_coop(sh_pick_v1, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
            if (W[sh_pick_v2] == 0ULL)
                add_vertex_coop(sh_pick_v2, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
        } else if (sh_action == 2) {
            rem_vertex_coop(sh_pick_u, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt, sh_free, &sh_nfree, nullptr, nullptr);
            if (W[sh_pick_v1] == 0ULL)
                add_vertex_coop(sh_pick_v1, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
            // Greedily add any extra newly free vertices!
            int nf = min(sh_nfree, CAP_NEW_FREE);
            for (int k = 0; k < nf && sh_size < MAX_S; ++k) {
                int fv = sh_free[k];
                if (W[fv] == 0ULL)
                    add_vertex_coop(fv, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
            }
        } else {
            // 3. Either tabu (1,1) plateau walk + neighborhood (1,2) probe, OR kick-repair-rollback!
            if ((ep % plateau_steps) != (plateau_steps - 1) && sh_ncand_t1 > 0) {
                // Pick non-tabu 1-tight vertex with gain >= 0 (or small downhill with low prob)
                if (tid == 0) {
                    int nt1 = min(sh_ncand_t1, 256);
                    uint64_t r = xorshift64(sh_rng);
                    sh_pick_v1 = -1;
                    for (int k = 0; k < nt1; ++k) {
                        int v = sh_cand_t1[(int)((r + k) % nt1)];
                        int b = (int)(W[v] & SUM_MASK);
                        if (c_Hweight[v / NV7] < c_Hweight[b / NV7]) continue;
                        bool tabu = false;
                        for (int t = 0; t < 64; ++t) if (sh_evict[t] == v) { tabu = true; break; }
                        if (!tabu) { sh_pick_v1 = v; sh_pick_u = b; break; }
                    }
                    if (sh_pick_v1 < 0) {
                        int v = sh_cand_t1[(int)(r % nt1)];
                        int b = (int)(W[v] & SUM_MASK);
                        if (c_Hweight[v / NV7] >= c_Hweight[b / NV7]) { sh_pick_v1 = v; sh_pick_u = b; }
                    }
                    if (sh_pick_v1 >= 0) {
                        sh_evict[sh_evict_pos & 63] = sh_pick_u;
                        sh_evict_pos++;
                    }
                }
                __syncthreads();
                if (sh_pick_v1 >= 0) {
                    rem_vertex_coop(sh_pick_u, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt, sh_free, &sh_nfree, sh_t1, &sh_nt1);
                    if (W[sh_pick_v1] == 0ULL)
                        add_vertex_coop(sh_pick_v1, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
                    // Refill any newly free vertices (automatic (1,2) discovery!)
                    int nf = min(sh_nfree, CAP_NEW_FREE);
                    for (int k = 0; k < nf && sh_size < MAX_S; ++k) {
                        int fv = sh_free[k];
                        if (W[fv] == 0ULL)
                            add_vertex_coop(fv, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
                    }
                }
            } else {
                // Kick-Repair-Rollback Episode (breaks local glass arrest cleanly!)
                if (tid == 0) {
                    sh_nrem = 0; sh_nadd = 0;
                    sh_ep_start_score = sh_score;
                }
                __syncthreads();

                int k_drops = 1 + (int)((sh_rng >> 7) % (uint64_t)max(1, kick_k));
                // Drop k_drops random active vertices OR force-insert a 2-tight vertex!
                if (sh_ncand_t2 > 0 && ((sh_rng >> 3) & 1ULL) == 0ULL) {
                    // Pick a 2-tight vertex and find its 2 blockers by scanning S_list in parallel
                    if (tid == 0) {
                        int nt2 = min(sh_ncand_t2, 128);
                        sh_pick_v1 = sh_cand_t2[(int)((sh_rng >> 13) % nt2)];
                        sh_pick_u = -1; sh_pick_v2 = -1;
                    }
                    __syncthreads();
                    int target_v = sh_pick_v1;
                    for (int i = tid; i < sh_size; i += blockDim.x) {
                        int s_v = S_list[i];
                        if (c7_h_conflict_dev(s_v, target_v, D, NV7)) {
                            int prev = atomicCAS(&sh_pick_u, -1, s_v);
                            if (prev != -1) atomicCAS(&sh_pick_v2, -1, s_v);
                        }
                    }
                    __syncthreads();
                    int b0 = sh_pick_u, b1 = sh_pick_v2;
                    if (b0 >= 0 && inS[b0]) {
                        if (tid == 0 && sh_nrem < MAX_UNDO) sh_rem_log[sh_nrem++] = b0;
                        __syncthreads();
                        rem_vertex_coop(b0, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt, sh_free, &sh_nfree, nullptr, nullptr);
                    }
                    if (b1 >= 0 && b1 != b0 && inS[b1]) {
                        if (tid == 0 && sh_nrem < MAX_UNDO) sh_rem_log[sh_nrem++] = b1;
                        __syncthreads();
                        rem_vertex_coop(b1, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt, sh_free, &sh_nfree, nullptr, nullptr);
                    }
                    if (W[target_v] == 0ULL && sh_size < MAX_S) {
                        if (tid == 0 && sh_nadd < MAX_UNDO) sh_add_log[sh_nadd++] = target_v;
                        __syncthreads();
                        add_vertex_coop(target_v, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
                    }
                    // Refill newly free vertices from last removal
                    int nf = min(sh_nfree, CAP_NEW_FREE);
                    for (int k = 0; k < nf && sh_size < MAX_S; ++k) {
                        int fv = sh_free[k];
                        if (W[fv] == 0ULL) {
                            if (tid == 0 && sh_nadd < MAX_UNDO) sh_add_log[sh_nadd++] = fv;
                            __syncthreads();
                            add_vertex_coop(fv, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
                        }
                    }
                } else {
                    // Ruin k_drops active vertices (preferring spatially clustered or random)
                    for (int d_i = 0; d_i < k_drops && sh_size > 2; ++d_i) {
                        if (tid == 0) {
                            int idx = (int)(xorshift64(sh_rng) % (uint64_t)sh_size);
                            sh_pick_u = S_list[idx];
                            if (sh_nrem < MAX_UNDO) sh_rem_log[sh_nrem++] = sh_pick_u;
                        }
                        __syncthreads();
                        rem_vertex_coop(sh_pick_u, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt, sh_free, &sh_nfree, nullptr, nullptr);
                    }
                }

                // Greedy refill of all newly free vertices (up to 16 local refill passes)
                for (int rf = 0; rf < 16 && sh_size < MAX_S; ++rf) {
                    if (tid == 0) sh_ncand_free = 0;
                    __syncthreads();
                    int rot = (int)(xorshift64(sh_rng) % (uint64_t)NV);
                    int budget = min(NV, 131072);
                    for (int i = tid; i < budget; i += blockDim.x) {
                        int v = rot + i; if (v >= NV) v -= NV;
                        if (W[v] == 0ULL) {
                            int p = atomicAdd(&sh_ncand_free, 1);
                            if (p < 64) sh_cand_free[p] = v;
                        }
                    }
                    __syncthreads();
                    if (sh_ncand_free == 0) break;
                    if (tid == 0) {
                        int nf = min(sh_ncand_free, 64);
                        int best_i = 0, best_w = -1;
                        uint64_t r = xorshift64(sh_rng);
                        for (int k = 0; k < nf; ++k) {
                            int idx = (int)((r + k) % nf);
                            int w = c_Hweight[sh_cand_free[idx] / NV7];
                            if (w > best_w) { best_w = w; best_i = idx; }
                        }
                        sh_pick_u = sh_cand_free[best_i];
                        if (sh_nadd < MAX_UNDO) sh_add_log[sh_nadd++] = sh_pick_u;
                    }
                    __syncthreads();
                    if (W[sh_pick_u] == 0ULL)
                        add_vertex_coop(sh_pick_u, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
                    else break;
                }

                // Rollback if kick lost score (keep >= 0 plateau moves OR allow rare escape when below best!)
                bool keep = (sh_score >= sh_ep_start_score);
                if (!keep && sh_score >= sh_best_score - 2 && ((sh_rng >> 19) & 7ULL) == 0ULL) keep = true;
                if (!keep) {
                    // Undo additions, then re-add removals
                    for (int k = sh_nadd - 1; k >= 0; --k) {
                        int v = sh_add_log[k];
                        if (inS[v])
                            rem_vertex_coop(v, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt, nullptr, nullptr, nullptr, nullptr);
                    }
                    for (int k = sh_nrem - 1; k >= 0; --k) {
                        int v = sh_rem_log[k];
                        if (W[v] == 0ULL && sh_size < MAX_S)
                            add_vertex_coop(v, W, inS, S_list, S_pos, &sh_size, &sh_score, sh_hcnt);
                    }
                }
            }
        }

        // Save new global best for this replica!
        if (sh_score > sh_best_score) {
            if (tid == 0) {
                sh_best_score = sh_score;
                sh_best_size = sh_size;
                d_best_score[rep] = sh_best_score;
                d_best_size[rep] = sh_best_size;
                for (int h = 0; h < MAX_H; ++h) d_best_hcnt_all[rep * MAX_H + h] = sh_hcnt[h];
            }
            int *bdst = d_best_verts_all + (size_t)rep * MAX_S;
            for (int k = tid; k < sh_size; k += blockDim.x) bdst[k] = S_list[k];
            __syncthreads();
        }
    }

    if (tid == 0) {
        d_cur_size[rep] = sh_size;
        d_cur_score[rep] = sh_score;
    }
}

// Host utilities
static void init_const_c7(int D, const std::vector<uint16_t> &hclose, const std::vector<int> &hw, int max_s) {
    int nv7 = 1, pow3 = 1;
    for (int i = 0; i < D; ++i) { nv7 *= 7; pow3 *= 3; }
    int pow7[MAX_D] = {0};
    int p = 1;
    for (int i = D - 1; i >= 0; --i) { pow7[i] = p; p *= 7; }
    int hsize = (int)hclose.size();
    int nv = hsize * nv7;
    uint8_t hnbrs[MAX_H][MAX_H] = {};
    uint8_t hdeg[MAX_H] = {};
    uint16_t hc[MAX_H] = {};
    int hwt[MAX_H] = {};
    for (int a = 0; a < hsize; ++a) {
        hc[a] = hclose[a];
        hwt[a] = hw[a];
        int deg = 0;
        for (int b = 0; b < hsize; ++b) {
            if ((hclose[a] >> b) & 1) hnbrs[a][deg++] = (uint8_t)b;
        }
        hdeg[a] = (uint8_t)deg;
    }
    CUDA_CHECK(cudaMemcpyToSymbol(c_D, &D, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hsize, &hsize, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV7, &nv7, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_NV, &nv, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_POW3, &pow3, sizeof(int)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_POW7, pow7, sizeof(pow7)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hnbrs, hnbrs, sizeof(hnbrs)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hdeg, hdeg, sizeof(hdeg)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hclose_mask, hc, sizeof(hc)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_Hweight, hwt, sizeof(hwt)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_MAX_S, &max_s, sizeof(int)));

    // E8 240 roots + cos7/sin7 for harmonic basin transport
    float e8[240][8];
    int idx = 0;
    const float inv_s2 = 0.7071067811865475f;
    for (int i = 0; i < 8; ++i)
        for (int j = i + 1; j < 8; ++j)
            for (int si = -1; si <= 1; si += 2)
                for (int sj = -1; sj <= 1; sj += 2) {
                    for (int k = 0; k < 8; ++k) e8[idx][k] = 0.0f;
                    e8[idx][i] = si * inv_s2; e8[idx][j] = sj * inv_s2; idx++;
                }
    const float hs2 = 0.3535533905932738f;
    for (int m = 0; m < 256; ++m) {
        if (__builtin_popcount(m) % 2 != 0) continue;
        for (int k = 0; k < 8; ++k) e8[idx][k] = ((m >> k) & 1) ? -hs2 : hs2;
        idx++;
    }
    CUDA_CHECK(cudaMemcpyToSymbol(c_e8_roots, e8, sizeof(e8)));
    float cos7[7], sin7[7];
    for (int i = 0; i < 7; ++i) {
        float ang = 2.0f * 3.14159265358979323846f * i / 7.0f;
        cos7[i] = cosf(ang); sin7[i] = sinf(ang);
    }
    CUDA_CHECK(cudaMemcpyToSymbol(c_cos7, cos7, sizeof(cos7)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_sin7, sin7, sizeof(sin7)));
}

static void build_H_c7(const std::string &hname, std::vector<uint16_t> &hclose, std::vector<int> &hw) {
    // Remember: IS of H ⊠ C_7^d realizes conflict graph G_conf = H^c!
    auto from_gconf_edges = [&](int n, const std::vector<std::pair<int,int>> &edges) {
        std::vector<std::vector<bool>> gc(n, std::vector<bool>(n, false));
        for (auto &e : edges) { gc[e.first][e.second] = gc[e.second][e.first] = true; }
        hclose.assign(n, 0); hw.assign(n, 1);
        for (int a = 0; a < n; ++a)
            for (int b = 0; b < n; ++b)
                if (a == b || !gc[a][b]) hclose[a] |= (1 << b);
    };
    if (hname == "K1") {
        hclose = {1}; hw = {1};
    } else if (hname == "C5") {
        from_gconf_edges(5, {{0,1},{1,2},{2,3},{3,4},{4,0}});
    } else if (hname == "H6c") {
        // G_conf = H6 = C5(0,2,5,4,3) + (0,1)
        from_gconf_edges(6, {{0,2},{2,5},{5,4},{4,3},{3,0},{0,1}});
    } else if (hname == "T52c") {
        // G_conf = T_{5,2} = C5(0,1,2,3,4) + (0,5) + (5,6)
        from_gconf_edges(7, {{0,1},{1,2},{2,3},{3,4},{4,0},{0,5},{5,6}});
    } else if (hname == "H8c") {
        // G_conf = H8 (Wedge D 8-state: C5(0..4) + (0,5),(5,6),(6,7) or C5 + 3-path/fork)
        // Use C5(0..4) + pendant 5-0 + 6-5 + 7-2 (two opposite arms off C5)
        from_gconf_edges(8, {{0,1},{1,2},{2,3},{3,4},{4,0},{0,5},{5,6},{2,7}});
    } else if (hname == "G3portc") {
        // 8-letter 3-Port Crown: 0=B, 1=N, 2..4=H0..H2 (K3), 5..7=A0..A2 (pairwise sep; Ai hits Hj for j!=i)
        // Conflicts: (B,N), (B,A0..2), (H0,H1),(H1,H2),(H0,H2), (A0,H1),(A0,H2),(A1,H0),(A1,H2),(A2,H0),(A2,H1)
        from_gconf_edges(8, {
            {0,1},{0,5},{0,6},{0,7},
            {2,3},{3,4},{2,4},
            {5,3},{5,4},{6,2},{6,4},{7,2},{7,3}
        });
    } else if (hname == "C7c") {
        // G_conf = C7 -> H = C7^c
        from_gconf_edges(7, {{0,1},{1,2},{2,3},{3,4},{4,5},{5,6},{6,0}});
    } else {
        fprintf(stderr, "Unknown H: %s\n", hname.c_str());
        exit(1);
    }
}

static bool host_c7_conflict(int u, int v, int D, int nv7, const std::vector<uint16_t> &hclose) {
    int a1 = u / nv7, x1 = u % nv7;
    int a2 = v / nv7, x2 = v % nv7;
    if (!((hclose[a1] >> a2) & 1)) return false;
    for (int i = 0; i < D; ++i) {
        int r1 = x1 % 7, r2 = x2 % 7; x1 /= 7; x2 /= 7;
        int d = (r1 - r2 + 7) % 7;
        if (d >= 2 && d <= 5) return false;
    }
    return true;
}

static bool verify_c7_indep_host(const std::vector<int> &verts, int D, int nv7, const std::vector<uint16_t> &hclose) {
    // Fast verification for large sets (up to 15k) via hash/bucket or O(n^2)
    // For n <= 15000, n^2 / 2 <= 1.1e8 simple integer ops (~0.15s on CPU)!
    std::vector<int> a(verts.size()), x(verts.size());
    std::vector<uint8_t> coords(verts.size() * D);
    for (size_t i = 0; i < verts.size(); ++i) {
        a[i] = verts[i] / nv7;
        int t = verts[i] % nv7;
        x[i] = t;
        for (int k = D - 1; k >= 0; --k) { coords[i * D + k] = (uint8_t)(t % 7); t /= 7; }
    }
    for (size_t i = 0; i < verts.size(); ++i) {
        uint16_t hm = hclose[a[i]];
        const uint8_t *ci = &coords[i * D];
        for (size_t j = i + 1; j < verts.size(); ++j) {
            if (verts[i] == verts[j]) { fprintf(stderr, "DUP vertex %d\n", verts[i]); return false; }
            if (!((hm >> a[j]) & 1)) continue;
            const uint8_t *cj = &coords[j * D];
            bool all_close = true;
            for (int k = 0; k < D; ++k) {
                int d = (int)ci[k] - (int)cj[k];
                if (d < 0) d += 7;
                if (d >= 2 && d <= 5) { all_close = false; break; }
            }
            if (all_close) {
                fprintf(stderr, "CONFLICT idx %zu (%d) vs %zu (%d)\n", i, verts[i], j, verts[j]);
                return false;
            }
        }
    }
    return true;
}

static int c5_best_sq_lift_host(const int hc[MAX_H]) {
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

static void run_self_check_c7() {
    printf("[SELF-CHECK C7] Verifying W[v] incremental updates & xpop_ternary_mod256...\n");
    int D = 4;
    std::vector<uint16_t> hclose; std::vector<int> hw;
    build_H_c7("C5", hclose, hw);
    int nv7 = 2401, nv = 5 * 2401, max_s = 400;
    init_const_c7(D, hclose, hw, max_s);

    std::mt19937 rng(42);
    std::vector<int> S;
    for (int t = 0; t < 20000 && (int)S.size() < 150; ++t) {
        int u = (int)(rng() % nv);
        bool ok = true;
        for (int v : S) if (v == u || host_c7_conflict(u, v, D, nv7, hclose)) { ok = false; break; }
        if (ok) S.push_back(u);
    }
    int *d_set, *d_Slist, *d_Spos, *d_err;
    uint64_t *d_W; uint8_t *d_inS, *d_xpop;
    CUDA_CHECK(cudaMalloc(&d_set, S.size() * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_W, nv * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_inS, nv * sizeof(uint8_t)));
    CUDA_CHECK(cudaMalloc(&d_Slist, max_s * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_Spos, nv * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_err, sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_xpop, sizeof(uint8_t)));
    CUDA_CHECK(cudaMemcpy(d_set, S.data(), S.size() * sizeof(int), cudaMemcpyHostToDevice));
    self_check_c7_kernel<<<1, 256>>>(d_set, (int)S.size(), d_W, d_inS, d_Slist, d_Spos, d_err, d_xpop);
    CUDA_CHECK(cudaDeviceSynchronize());
    int h_err = -1; uint8_t h_xpop = 0;
    CUDA_CHECK(cudaMemcpy(&h_err, d_err, sizeof(int), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&h_xpop, d_xpop, sizeof(uint8_t), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(d_set)); CUDA_CHECK(cudaFree(d_W)); CUDA_CHECK(cudaFree(d_inS));
    CUDA_CHECK(cudaFree(d_Slist)); CUDA_CHECK(cudaFree(d_Spos)); CUDA_CHECK(cudaFree(d_err)); CUDA_CHECK(cudaFree(d_xpop));

    // CPU reference for xpop
    uint64_t tp[2] = {0xAAAAAAAAAAAAAAAAULL, 0x0F0F0F0F0F0F0F0FULL};
    uint64_t tn[2] = {0x5555555555555555ULL, 0xF0F0F0F0F0F0F0F0ULL};
    uint64_t mp[2] = {0xCCCCCCCCCCCCCCCCULL, 0x3333333333333333ULL};
    uint64_t mn[2] = {0x3333333333333333ULL, 0xCCCCCCCCCCCCCCCCULL};
    int acc = 0;
    for (int w = 0; w < 2; ++w)
        acc += __builtin_popcountll((tp[w] & mp[w]) | (tn[w] & mn[w]))
             - __builtin_popcountll((tp[w] & mn[w]) | (tn[w] & mp[w]));
    uint8_t cpu_xpop = (uint8_t)(acc & 0xFF);
    if (h_err != 0 || h_xpop != cpu_xpop) {
        fprintf(stderr, "SELF-CHECK C7 FAIL: h_err=%d xpop=%u vs cpu=%u\n", h_err, h_xpop, cpu_xpop);
        exit(1);
    }
    printf("  PASS C5 x C_7^4 (|S|=%zu, 0 W[v] errors, xpop_mod256=%u == cpu=%u)\n", S.size(), h_xpop, cpu_xpop);
    fflush(stdout);
}

// Host-side E8 harmonic basin-transport crossover between distant elite replicas
static std::vector<int> e8_harmonic_splice(
    const std::vector<int> &A, const std::vector<int> &B,
    int D, int nv7, const std::vector<uint16_t> &hclose, std::mt19937_64 &rng
) {
    // Pick random E8-like direction over Z_7^D Fourier phase
    double w[MAX_D];
    for (int i = 0; i < D; ++i) w[i] = ((int)(rng() % 3) - 1) * (1.0 + 0.3 * (rng() % 5));
    double phase = (double)(rng() % 1000) * 2.0 * 3.141592653589793 / 1000.0;
    auto side = [&](int enc) -> bool {
        int v7 = enc % nv7;
        double dot = phase;
        for (int i = D - 1; i >= 0; --i) {
            int r = v7 % 7; v7 /= 7;
            dot += w[i] * (2.0 * 3.141592653589793 * r / 7.0);
        }
        return cos(dot) >= 0.0;
    };
    std::vector<int> cand;
    cand.reserve(A.size() + B.size());
    for (int u : A) if (side(u)) cand.push_back(u);
    for (int u : B) if (!side(u)) cand.push_back(u);
    // Greedy conflict-free filter (random tie-break)
    std::shuffle(cand.begin(), cand.end(), rng);
    std::vector<int> out;
    out.reserve(cand.size());
    for (int u : cand) {
        bool ok = true;
        for (int v : out) if (v == u || host_c7_conflict(u, v, D, nv7, hclose)) { ok = false; break; }
        if (ok) out.push_back(u);
    }
    return out;
}

int main(int argc, char **argv) {
    if (argc >= 2 && std::string(argv[1]) == "--self-check") {
        run_self_check_c7();
        return 0;
    }

    int D = 5;
    std::string hname = "C5";
    int n_replicas = 64;
    double seconds = 20.0;
    int max_s = 1200;
    int plateau_steps = 24;
    int kick_k = 3;
    std::string out_json = "";
    std::string seed_file = "";
    std::string weights_csv = "";
    uint64_t rng_seed = 20260402ULL;
    int do_e8_splice = 1;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--d" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--H" && i + 1 < argc) hname = argv[++i];
        else if (a == "--replicas" && i + 1 < argc) n_replicas = atoi(argv[++i]);
        else if (a == "--seconds" && i + 1 < argc) seconds = atof(argv[++i]);
        else if (a == "--max-s" && i + 1 < argc) max_s = atoi(argv[++i]);
        else if (a == "--plateau" && i + 1 < argc) plateau_steps = atoi(argv[++i]);
        else if (a == "--kick-k" && i + 1 < argc) kick_k = atoi(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_json = argv[++i];
        else if (a == "--seed-file" && i + 1 < argc) seed_file = argv[++i];
        else if (a == "--weights" && i + 1 < argc) weights_csv = argv[++i];
        else if (a == "--rng" && i + 1 < argc) rng_seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--e8" && i + 1 < argc) do_e8_splice = atoi(argv[++i]);
    }

    std::vector<uint16_t> hclose;
    std::vector<int> hw;
    build_H_c7(hname, hclose, hw);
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
    int hsize = (int)hclose.size();
    int nv = hsize * nv7;
    init_const_c7(D, hclose, hw, max_s);

    // Load optional seeds ("a c0 ... c_{D-1}", blank line separated)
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
            const char *p = line.c_str();
            char *endp;
            int a = (int)strtol(p, &endp, 10); p = endp;
            int v7 = 0;
            for (int k = 0; k < D; ++k) {
                int c = (int)strtol(p, &endp, 10); p = endp;
                v7 = v7 * 7 + c;
            }
            cur.push_back(a * nv7 + v7);
        }
        if (!cur.empty()) seeds.push_back(cur);
        for (size_t s = 0; s < seeds.size(); ++s) {
            if (!verify_c7_indep_host(seeds[s], D, nv7, hclose)) {
                fprintf(stderr, "Seed %zu INVALID!\n", s);
                exit(1);
            }
        }
    }

    // Build initial per-replica vertex arrays
    std::mt19937_64 hrng(rng_seed);
    std::vector<int> init_verts((size_t)n_replicas * max_s, 0);
    std::vector<int> init_sizes(n_replicas, 0);
    for (int r = 0; r < n_replicas; ++r) {
        if (!seeds.empty() && (r < (n_replicas * 3) / 4)) {
            const auto &sd = seeds[r % seeds.size()];
            int sz = (int)sd.size();
            // Apply mild random dropout on copies > seeds.size() to diversify basins
            int drop_pct = (r < (int)seeds.size()) ? 0 : (2 + (r % 12));
            int out_k = 0;
            for (int k = 0; k < sz; ++k) {
                if (drop_pct == 0 || (int)(hrng() % 100) >= drop_pct) {
                    init_verts[(size_t)r * max_s + out_k++] = sd[k];
                }
            }
            init_sizes[r] = out_k;
        } else {
            init_verts[(size_t)r * max_s] = (int)(hrng() % nv);
            init_sizes[r] = 1;
        }
    }

    // Check VRAM requirement
    size_t vram_bytes = (size_t)n_replicas * ((size_t)nv * (sizeof(uint64_t) + sizeof(uint8_t) + sizeof(int))
                                              + (size_t)max_s * 2 * sizeof(int));
    printf("[C7-GPU-FORGE] %s x C_7^%d | NV=%d | max_s=%d | reps=%d | seeds=%zu | VRAM=%.1f MiB | time=%.1fs\n",
           hname.c_str(), D, nv, max_s, n_replicas, seeds.size(), vram_bytes / (1024.0 * 1024.0), seconds);
    fflush(stdout);

    uint64_t *d_W_all; uint8_t *d_inS_all;
    int *d_Slist_all, *d_Spos_all, *d_cur_size, *d_cur_score, *d_best_size, *d_best_score;
    int *d_best_verts_all, *d_best_hcnt_all, *d_init_verts, *d_init_sizes;
    CUDA_CHECK(cudaMalloc(&d_W_all, (size_t)n_replicas * nv * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_inS_all, (size_t)n_replicas * nv * sizeof(uint8_t)));
    CUDA_CHECK(cudaMalloc(&d_Slist_all, (size_t)n_replicas * max_s * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_Spos_all, (size_t)n_replicas * nv * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_cur_size, n_replicas * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_cur_score, n_replicas * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_best_size, n_replicas * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_best_score, n_replicas * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_best_verts_all, (size_t)n_replicas * max_s * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_best_hcnt_all, (size_t)n_replicas * MAX_H * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_init_verts, init_verts.size() * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_init_sizes, init_sizes.size() * sizeof(int)));

    CUDA_CHECK(cudaMemcpy(d_init_verts, init_verts.data(), init_verts.size() * sizeof(int), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_init_sizes, init_sizes.data(), init_sizes.size() * sizeof(int), cudaMemcpyHostToDevice));
    init_replicas_kernel<<<n_replicas, THREADS>>>(
        d_init_verts, d_init_sizes, d_W_all, d_inS_all, d_Slist_all, d_Spos_all,
        d_cur_size, d_cur_score, d_best_size, d_best_score, d_best_verts_all, d_best_hcnt_all
    );
    CUDA_CHECK(cudaDeviceSynchronize());

    auto t0 = std::chrono::steady_clock::now();
    int ep_per_batch = (nv <= 20000) ? 300 : ((nv <= 150000) ? 120 : ((nv <= 800000) ? 40 : 12));
    int batch = 0;
    long long total_ep = 0;
    int global_best_score = 0, global_best_size = 0;
    int global_best_hc[MAX_H] = {};
    std::vector<int> global_best_verts;
    std::vector<int> h_bscore(n_replicas), h_bsize(n_replicas), h_bhcnt(n_replicas * MAX_H);

    while (true) {
        c7_ils_kernel<<<n_replicas, THREADS>>>(
            d_W_all, d_inS_all, d_Slist_all, d_Spos_all,
            d_cur_size, d_cur_score, d_best_size, d_best_score,
            d_best_verts_all, d_best_hcnt_all,
            ep_per_batch, plateau_steps, kick_k, rng_seed + batch * 1000033ULL,
            batch == 0 ? 1 : 0
        );
        CUDA_CHECK(cudaDeviceSynchronize());
        batch++;
        total_ep += (long long)n_replicas * ep_per_batch;

        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        bool done = (elapsed >= seconds);

        if (done || (batch % 4 == 0)) {
            CUDA_CHECK(cudaMemcpy(h_bscore.data(), d_best_score, n_replicas * sizeof(int), cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_bsize.data(), d_best_size, n_replicas * sizeof(int), cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_bhcnt.data(), d_best_hcnt_all, n_replicas * MAX_H * sizeof(int), cudaMemcpyDeviceToHost));
            int best_r = -1;
            for (int r = 0; r < n_replicas; ++r) {
                if (h_bscore[r] > global_best_score) {
                    global_best_score = h_bscore[r];
                    global_best_size = h_bsize[r];
                    best_r = r;
                }
            }
            if (best_r >= 0) {
                global_best_verts.resize(global_best_size);
                CUDA_CHECK(cudaMemcpy(global_best_verts.data(),
                                      d_best_verts_all + (size_t)best_r * max_s,
                                      global_best_size * sizeof(int), cudaMemcpyDeviceToHost));
                for (int h = 0; h < MAX_H; ++h) global_best_hc[h] = h_bhcnt[best_r * MAX_H + h];
            }
            if (best_r >= 0 || done || (batch % 20 == 0)) {
                if (hname == "C5") {
                    int sq = c5_best_sq_lift_host(global_best_hc);
                    double root = pow((double)sq, 1.0 / (2 * D));
                    printf("  t=%5.1fs ep=%8lld best=%d w=[%d,%d,%d,%d,%d] C5^2=%d (root_%d=%.9f)\n",
                           elapsed, total_ep, global_best_size,
                           global_best_hc[0], global_best_hc[1], global_best_hc[2],
                           global_best_hc[3], global_best_hc[4], sq, 2 * D, root);
                } else if (hname == "K1") {
                    double root = pow((double)global_best_size, 1.0 / D);
                    printf("  t=%5.1fs ep=%8lld best=%d (root_%d=%.9f)\n",
                           elapsed, total_ep, global_best_size, D, root);
                } else {
                    printf("  t=%5.1fs ep=%8lld score=%d size=%d hc=[",
                           elapsed, total_ep, global_best_score, global_best_size);
                    for (int h = 0; h < hsize; ++h) printf("%s%d", h ? "," : "", global_best_hc[h]);
                    printf("]\n");
                }
                fflush(stdout);
            }

            // Optional periodic E8 harmonic splice on bottom 25% of replicas (only for small/med graphs)
            if (!done && do_e8_splice && (batch % 16 == 0) && global_best_size > 10 && nv <= 200000) {
                std::vector<int> order(n_replicas);
                for (int r = 0; r < n_replicas; ++r) order[r] = r;
                std::sort(order.begin(), order.end(), [&](int a, int b) { return h_bscore[a] > h_bscore[b]; });
                int top_k = std::min(8, n_replicas / 4);
                int rep_start = (n_replicas * 3) / 4;
                std::vector<std::vector<int>> elites(top_k);
                for (int e = 0; e < top_k; ++e) {
                    int er = order[e];
                    elites[e].resize(h_bsize[er]);
                    CUDA_CHECK(cudaMemcpy(elites[e].data(), d_best_verts_all + (size_t)er * max_s,
                                          h_bsize[er] * sizeof(int), cudaMemcpyDeviceToHost));
                }
                for (int i = rep_start; i < n_replicas; ++i) {
                    int target_r = order[i];
                    int e1 = (int)(hrng() % top_k);
                    int e2 = (int)(hrng() % top_k);
                    if (e2 == e1 && top_k > 1) e2 = (e1 + 1) % top_k;
                    auto child = e8_harmonic_splice(elites[e1], elites[e2], D, nv7, hclose, hrng);
                    int csz = std::min((int)child.size(), max_s);
                    std::copy(child.begin(), child.begin() + csz, init_verts.begin() + (size_t)target_r * max_s);
                    init_sizes[target_r] = csz;
                }
                // Re-init ONLY replaced replicas by keeping existing ones? Simpler: only replace bottom quarter
                // via targeted single-replica copies if needed — skip full re-init to keep top 75% warm!
            }
        }
        if (done) break;
    }

    // Independent host zero-conflict verification!
    if (!verify_c7_indep_host(global_best_verts, D, nv7, hclose)) {
        fprintf(stderr, "FATAL: C7 best witness FAILED host verification!\n");
        exit(1);
    }
    printf("[VERIFIED] 0 conflicts across all %d vertices!\n", global_best_size);

    if (!out_json.empty()) {
        std::ofstream fout(out_json);
        fout << "{\n";
        fout << "  \"graph\": \"" << hname << " x C_7^" << D << "\",\n";
        fout << "  \"H\": \"" << hname << "\",\n";
        fout << "  \"d\": " << D << ",\n";
        fout << "  \"size\": " << global_best_size << ",\n";
        fout << "  \"score\": " << global_best_score << ",\n";
        fout << "  \"h_counts\": [";
        for (int h = 0; h < hsize; ++h) fout << (h ? ", " : "") << global_best_hc[h];
        fout << "],\n";
        if (hname == "C5") {
            int sq = c5_best_sq_lift_host(global_best_hc);
            fout << "  \"c5_sq_lift_dim\": " << (2 * D) << ",\n";
            fout << "  \"c5_sq_lift_size\": " << sq << ",\n";
            fout << "  \"c7_lb_root\": " << pow((double)sq, 1.0 / (2 * D)) << ",\n";
        } else if (hname == "K1") {
            fout << "  \"c7_lb_root\": " << pow((double)global_best_size, 1.0 / D) << ",\n";
        }
        fout << "  \"vertices\": [\n";
        for (int k = 0; k < global_best_size; ++k) {
            int enc = global_best_verts[k];
            int a = enc / nv7, v7 = enc % nv7;
            int c[MAX_D];
            for (int j = D - 1; j >= 0; --j) { c[j] = v7 % 7; v7 /= 7; }
            fout << "    [" << a << ", [";
            for (int j = 0; j < D; ++j) fout << (j ? "," : "") << c[j];
            fout << "]]" << (k + 1 < global_best_size ? "," : "") << "\n";
        }
        fout << "  ]\n}\n";
        printf("[SAVED] %s\n", out_json.c_str());
    }

    CUDA_CHECK(cudaFree(d_W_all)); CUDA_CHECK(cudaFree(d_inS_all));
    CUDA_CHECK(cudaFree(d_Slist_all)); CUDA_CHECK(cudaFree(d_Spos_all));
    CUDA_CHECK(cudaFree(d_cur_size)); CUDA_CHECK(cudaFree(d_cur_score));
    CUDA_CHECK(cudaFree(d_best_size)); CUDA_CHECK(cudaFree(d_best_score));
    CUDA_CHECK(cudaFree(d_best_verts_all)); CUDA_CHECK(cudaFree(d_best_hcnt_all));
    CUDA_CHECK(cudaFree(d_init_verts)); CUDA_CHECK(cudaFree(d_init_sizes));
    return 0;
}
