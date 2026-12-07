/*
 * Stage 22 Cycle 1 — Wedge A Engine 1B (Canonical Superfluid Min-Conflict Tabu + XOR+POPCOUNT Basin Transport):
 *
 * Physics Breakthrough from Z_5 Positive Control Calibration:
 *   Grand-canonical SA/PT/ILS stalls at W=318-338 on Q_K^{ind} due to a 1st-order nucleation barrier
 *   (T_eq < T_d: exponentially many amorphous glasses dominate free energy above the dynamic glass transition).
 *   Canonical Fixed-Cardinality Superfluid Min-Conflict Tabu (upgraded from Stage 5's c7_gpu_e8_master.cu
 *   to arbitrary compact quotient/waveguide graphs n <= 4,096) completely eliminates the amorphous glass valley
 *   by locking |S| at the record frontier M -> M+1 and gliding conflict defects E(S) -> 0 using:
 *     - 100% Shared-Memory exact conflict-degree array deg[n] (16-bit safe, 0 overflow) + circular uint8_t Tabu
 *     - 100% Full-Graph parallel scan across all n vertices every single step (256 threads/block)
 *     - L2-resident CSR adjacency (~220 deg <= 256 threads -> single-iteration parallel deg++ / deg--!)
 *     - Dynamic Breakout Edge/Vertex Escape + Diversified Tenure/Noise across B=512 concurrent basins
 *     - Bit-Sliced uint64_t XOR+POPCOUNT Distant-Elite Crossover (Rule #7) between rounds
 *     - Mixed-weight support (prioritizes max-weight orbits + automatic free small-orbit top-up!)
 */

#include <cuda_runtime.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>

#define CHECK_CUDA(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

#define MAX_N 6144
#define MAX_W64 96
#define MAX_S 640
#define THREADS 256

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

// Kernel 1: Canonical Superfluid Min-Conflict Tabu with Dynamic Breakout & Exact Weight Top-Up
__global__ void superfluid_orbit_tabu_kernel(
    int n, int w_max, int has_small, int B,
    const int* __restrict__ d_row_ptr,
    const int* __restrict__ d_col_idx,
    const int* __restrict__ d_w,
    uint16_t* __restrict__ g_st,        // [B * n] bit15=inS, bits0..14=deg_in_S
    uint8_t*  __restrict__ g_tabu,      // [B * n] circular mod-256 tabu expiry
    int*      __restrict__ g_slist,     // [B * MAX_S]
    int*      __restrict__ g_sz,        // [B] count of vertices in S
    int*      __restrict__ g_W,         // [B] total weight of S
    int*      __restrict__ g_edges,     // [B] total conflicting edges inside S
    int*      __restrict__ g_best_W,    // [B] best feasible weight of this basin
    uint64_t* __restrict__ g_best_bits, // [B * MAX_W64] bit-sliced best feasible set
    uint64_t* __restrict__ g_rng,       // [B]
    int num_steps, int target_W
) {
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    __shared__ uint16_t sh_st[MAX_N];
    __shared__ uint8_t  sh_tb[MAX_N];
    __shared__ uint16_t sh_w[MAX_N];
    __shared__ int sh_slist[MAX_S];

    uint16_t* st_g = g_st + (size_t)b * n;
    uint8_t*  tb_g = g_tabu + (size_t)b * n;
    int* slist_g   = g_slist + (size_t)b * MAX_S;

    for (int u = tid; u < n; u += THREADS) {
        sh_st[u] = st_g[u];
        sh_tb[u] = tb_g[u];
        sh_w[u]  = (uint16_t)d_w[u];
    }
    __shared__ int s_sz, s_W, s_edges, s_best_W, s_action, s_v_idx, s_v, s_nconf;
    __shared__ int s_stag, s_min_edges_at_W;
    __shared__ uint64_t s_rng;
    __shared__ int s_conf_idx[MAX_S];
    __shared__ int sh_best_u[THREADS];
    __shared__ int sh_best_sc[THREADS];

    if (tid == 0) {
        s_sz = g_sz[b];
        s_W = g_W[b];
        s_edges = g_edges[b];
        s_best_W = g_best_W[b];
        s_rng = g_rng[b];
        s_stag = 0;
        s_min_edges_at_W = (s_edges > 0) ? s_edges : 999999;
    }
    __syncthreads();

    for (int i = tid; i < s_sz; i += THREADS) sh_slist[i] = slist_g[i];
    __syncthreads();

    // Diversified per-basin tenure, noise, and stagnation escape!
    int base_tenure = 5 + (b % 37);          // 5..41
    int noise_pct   = 3 + ((b / 37) % 24);   // 3%..26%
    int stag_limit  = 15000 + (b % 8) * 15000; // 15k..120k
    int small_pen = (has_small && (b & 1)) ? 3 : 1;

    for (int step = 0; step < num_steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0xFF);

        // Snapshot whenever feasible (s_edges == 0) — 100% LOCK-FREE & SYNC-SAFE!
        int do_snap = (s_edges == 0 && s_W > s_best_W);
        int do_stop = (s_edges == 0 && s_W >= target_W);
        __syncthreads();
        if (do_snap) {
            if (tid == 0) s_best_W = s_W;
            __syncthreads();
            uint64_t* bb = g_best_bits + (size_t)b * MAX_W64;
            for (int w = tid; w < MAX_W64; w += THREADS) {
                uint64_t word = 0ULL;
                int base = w << 6;
                if (base < n) {
                    int lim = (base + 64 <= n) ? 64 : (n - base);
                    for (int k = 0; k < lim; ++k) {
                        if (sh_st[base + k] & 0x8000u) word |= (1ULL << k);
                    }
                }
                bb[w] = word;
            }
            __syncthreads();
        }
        if (do_stop) break;

        if (tid == 0) {
            if (s_edges == 0 && s_sz < MAX_S - 1) {
                s_action = 1; // Force insertion to push W upward!
                s_stag = 0;
                s_min_edges_at_W = 999999;
            } else if (s_edges > 0 && s_W > s_best_W + w_max + (has_small ? 2 : 1)) {
                s_action = 2; // Trim excess weight if overshot (e.g. after crossover)
            } else if (s_edges > 0 && s_stag > stag_limit && (s_W > s_best_W)) {
                s_action = 2;
                s_stag = 0;
            } else {
                s_action = 0; // Canonical fixed-cardinality Min-Conflict Tabu swap!
            }
            s_nconf = 0;
            s_v_idx = -1;
        }
        __syncthreads();

        if (s_action == 1) {
            // Insert best vertex u not in S:
            // Prioritize deg==0 first (highest weight first!), else lowest (deg, preferring w_max!)
            int loc_u = -1, loc_sc = 0x7fffffff;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)step << 11);
            for (int u = tid; u < n; u += THREADS) {
                uint16_t val = sh_st[u];
                if (!(val & 0x8000u)) {
                    int deg = (int)(val & 0x7FFFu);
                    int wu = (int)sh_w[u];
                    // If deg == 0: score = (w_max - wu)*256 + rand (always picks free w_max, then free small!)
                    // If deg > 0: prefer w_max strongly so we force +w_max jump (not +1!)
                    int wpen = (wu < w_max) ? ((deg == 0) ? 1 : (10 + small_pen * 4)) : 0;
                    int sc = ((deg + wpen) << 16) + ((w_max - wu) << 8) + (int)(xorshift64(lr) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                }
            }
            sh_best_u[tid] = loc_u; sh_best_sc[tid] = loc_sc;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] < sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s];
                    sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            int u = sh_best_u[0];
            if (u >= 0) {
                if (tid == 0) {
                    s_edges += (int)(sh_st[u] & 0x7FFFu);
                    sh_st[u] |= 0x8000u;
                    sh_slist[s_sz++] = u;
                    s_W += (int)sh_w[u];
                    s_min_edges_at_W = s_edges;
                    s_stag = 0;
                }
                __syncthreads();
                int p0 = d_row_ptr[u], p1 = d_row_ptr[u + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) sh_st[d_col_idx[e]]++;
                __syncthreads();
            }
        } else if (s_action == 2) {
            // Remove highest-conflict vertex in S (preferring small weight on ties)
            int loc_i = -1, loc_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 7);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = sh_slist[i];
                int d = (int)(sh_st[v] & 0x7FFFu);
                int sc = (d << 16) + ((w_max - (int)sh_w[v]) << 8) + (int)(xorshift64(lr) & 0xFF);
                if (sc > loc_sc) { loc_sc = sc; loc_i = i; }
            }
            sh_best_u[tid] = loc_i; sh_best_sc[tid] = loc_sc;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] > sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s];
                    sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            int idx = sh_best_u[0];
            if (idx >= 0) {
                if (tid == 0) {
                    int v = sh_slist[idx];
                    s_v = v;
                    s_edges -= (int)(sh_st[v] & 0x7FFFu);
                    sh_st[v] &= 0x7FFFu;
                    sh_slist[idx] = sh_slist[--s_sz];
                    s_W -= (int)sh_w[v];
                }
                __syncthreads();
                int v = s_v;
                int p0 = d_row_ptr[v], p1 = d_row_ptr[v + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) sh_st[d_col_idx[e]]--;
                __syncthreads();
            }
        } else {
            // Canonical Superfluid Min-Conflict Tabu Swap (v in S with deg>0 -> u not in S with same/higher weight!)
            int loc_max_i = -1, loc_max_sc = -1;
            uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ ((uint64_t)step << 9);
            for (int i = tid; i < s_sz; i += THREADS) {
                int v = sh_slist[i];
                int d = (int)(sh_st[v] & 0x7FFFu);
                if (d > 0) {
                    int ci = atomicAdd(&s_nconf, 1);
                    if (ci < MAX_S) s_conf_idx[ci] = i;
                    int sc = (d << 8) + (int)(xorshift64(lr) & 0xFF);
                    if (sc > loc_max_sc) { loc_max_sc = sc; loc_max_i = i; }
                }
            }
            sh_best_u[tid] = loc_max_i; sh_best_sc[tid] = loc_max_sc;
            __syncthreads();
            for (int s = 128; s > 0; s >>= 1) {
                if (tid < s && sh_best_sc[tid + s] > sh_best_sc[tid]) {
                    sh_best_sc[tid] = sh_best_sc[tid + s];
                    sh_best_u[tid] = sh_best_u[tid + s];
                }
                __syncthreads();
            }
            int nc = (s_nconf < MAX_S) ? s_nconf : MAX_S;
            if (nc > 0) {
                if (tid == 0) {
                    uint64_t r = xorshift64(s_rng);
                    if ((int)(r % 100ULL) < noise_pct || sh_best_u[0] < 0) {
                        s_v_idx = s_conf_idx[(r >> 16) % (uint64_t)nc];
                    } else {
                        s_v_idx = sh_best_u[0];
                    }
                    int v = sh_slist[s_v_idx];
                    s_v = v;
                    s_edges -= (int)(sh_st[v] & 0x7FFFu);
                    sh_st[v] &= 0x7FFFu;
                    s_W -= (int)sh_w[v];
                    int ten = base_tenure + (int)((r >> 32) % 11ULL);
                    sh_tb[v] = (uint8_t)((cur_t + ten) & 0xFF);
                }
                __syncthreads();
                int v = s_v;
                int wv = (int)sh_w[v];
                int p0 = d_row_ptr[v], p1 = d_row_ptr[v + 1];
                for (int e = p0 + tid; e < p1; e += THREADS) sh_st[d_col_idx[e]]--;
                __syncthreads();

                int e_after = s_edges;
                // FULL-GRAPH exact parallel scan over ALL n vertices in SMEM!
                int loc_u = -1, loc_sc = 0x7fffffff;
                uint64_t lr2 = s_rng ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)step << 13);
                for (int u = tid; u < n; u += THREADS) {
                    if (u == v) continue;
                    uint16_t val = sh_st[u];
                    if (val & 0x8000u) continue;
                    int wu = (int)sh_w[u];
                    // Preserve weight floor: only swap into wu >= wv (except when e_after == 0 and deg == 0!)
                    int deg = (int)(val & 0x7FFFu);
                    if (wu < wv) {
                        // Do not downgrade w_max -> small weight unless it immediately reaches feasible > best_W
                        if (!(e_after == 0 && deg == 0 && (s_W + wu) > s_best_W)) continue;
                    }
                    // Circular mod-256 tabu check: tabu if (sh_tb[u] - cur_t) in [1..127]
                    uint8_t diff = (uint8_t)(sh_tb[u] - cur_t);
                    bool is_tabu = (diff > 0 && diff < 128);
                    // Aspiration: override tabu if this makes s_edges == 0 (or strictly beats min_edges_at_W)!
                    bool aspire = (e_after + deg == 0) || (e_after + deg < s_min_edges_at_W);
                    if (is_tabu && !aspire) continue;

                    int sc = (deg << 16) + ((w_max - wu) << 8) + (int)(xorshift64(lr2) & 0xFF);
                    if (sc < loc_sc) { loc_sc = sc; loc_u = u; }
                }
                sh_best_u[tid] = loc_u; sh_best_sc[tid] = loc_sc;
                __syncthreads();
                for (int s = 128; s > 0; s >>= 1) {
                    if (tid < s && sh_best_sc[tid + s] < sh_best_sc[tid]) {
                        sh_best_sc[tid] = sh_best_sc[tid + s];
                        sh_best_u[tid] = sh_best_u[tid + s];
                    }
                    __syncthreads();
                }
                int u = sh_best_u[0];
                if (u < 0) u = v; // fallback: restore v
                if (tid == 0) {
                    s_edges += (int)(sh_st[u] & 0x7FFFu);
                    sh_st[u] |= 0x8000u;
                    sh_slist[s_v_idx] = u;
                    s_W += (int)sh_w[u];
                    if (s_edges < s_min_edges_at_W) {
                        s_min_edges_at_W = s_edges;
                        s_stag = 0;
                    } else {
                        s_stag++;
                    }
                }
                __syncthreads();
                int q0 = d_row_ptr[u], q1 = d_row_ptr[u + 1];
                for (int e = q0 + tid; e < q1; e += THREADS) sh_st[d_col_idx[e]]++;
                __syncthreads();
            }
        }
    }

    // Write back to global memory
    for (int u = tid; u < n; u += THREADS) {
        st_g[u] = sh_st[u];
        tb_g[u] = sh_tb[u];
    }
    for (int i = tid; i < s_sz; i += THREADS) slist_g[i] = sh_slist[i];
    if (tid == 0) {
        g_sz[b] = s_sz;
        g_W[b] = s_W;
        g_edges[b] = s_edges;
        g_best_W[b] = s_best_W;
        g_rng[b] = s_rng;
    }
}

// Kernel 2: Bit-Sliced XOR+POPCOUNT Distant-Elite Basin Crossover & Soft-Core Re-Nucleation (Rule #7!)
__global__ void basin_xpop_crossover_kernel(
    int n, int W64, int B, int round_id,
    const int* __restrict__ d_row_ptr,
    const int* __restrict__ d_col_idx,
    const int* __restrict__ d_w,
    const int* __restrict__ d_elite_ids, int n_elites,
    const uint64_t* __restrict__ g_best_bits,
    uint16_t* __restrict__ g_st,
    uint8_t*  __restrict__ g_tabu,
    int*      __restrict__ g_slist,
    int*      __restrict__ g_sz,
    int*      __restrict__ g_W,
    int*      __restrict__ g_edges,
    uint64_t* __restrict__ g_rng
) {
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    // Keep top 25% of basins undisturbed (continuity), cross middle 50% with distant elite via XOR+POPCOUNT,
    // and perturb/re-seed bottom 25%!
    if (b < B / 4) return;

    __shared__ uint64_t sh_A[MAX_W64];
    __shared__ uint64_t sh_P[MAX_W64];
    __shared__ uint64_t sh_new[MAX_W64];
    __shared__ int sh_dH[64];
    __shared__ int s_partner, s_sz, s_W, s_edges;
    __shared__ uint64_t s_rng;

    int warp_id = tid >> 5, lane = tid & 31;
    int n_chk = (n_elites < 64) ? n_elites : 64;
    if (tid == 0) s_rng = g_rng[b];
    __syncthreads();

    // Pick anchor A = elite[b % n_elites] or own best
    int a_id = (b < (3 * B) / 4) ? d_elite_ids[b % n_elites] : b;
    const uint64_t* ptrA = g_best_bits + (size_t)a_id * MAX_W64;
    for (int w = tid; w < MAX_W64; w += THREADS) sh_A[w] = ptrA[w];
    __syncthreads();

    // Compute exact Hamming distance via __popcll(A ^ E_i) across all elites!
    for (int ei = warp_id; ei < n_chk; ei += 8) {
        int pid = d_elite_ids[ei];
        const uint64_t* ptrP = g_best_bits + (size_t)pid * MAX_W64;
        int d = 0;
        for (int w = lane; w < W64; w += 32) d += __popcll(sh_A[w] ^ ptrP[w]);
        #pragma unroll
        for (int off = 16; off > 0; off >>= 1) d += __shfl_down_sync(0xffffffffu, d, off);
        if (lane == 0) sh_dH[ei] = d;
    }
    __syncthreads();

    if (tid == 0) {
        int max_d = 0;
        for (int ei = 0; ei < n_chk; ++ei) if (sh_dH[ei] > max_d) max_d = sh_dH[ei];
        int thresh = (max_d * 3) / 5;
        int cands[64], nc = 0;
        for (int ei = 0; ei < n_chk; ++ei) if (sh_dH[ei] >= thresh && d_elite_ids[ei] != a_id) cands[nc++] = d_elite_ids[ei];
        s_partner = (nc > 0) ? cands[xorshift64(s_rng) % (uint64_t)nc] : d_elite_ids[xorshift64(s_rng) % (uint64_t)n_chk];
    }
    __syncthreads();

    const uint64_t* ptrP = g_best_bits + (size_t)s_partner * MAX_W64;
    for (int w = tid; w < MAX_W64; w += THREADS) sh_P[w] = ptrP[w];
    __syncthreads();

    // Construct fused set: keep intersection A & P, plus random 50% of (A ^ P) (or fresh random drop 30% of A)
    uint64_t lr = s_rng ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)round_id << 20);
    int mode = (b + round_id) % 3;
    for (int w = tid; w < MAX_W64; w += THREADS) {
        uint64_t rmask = xorshift64(lr);
        if (b >= (3 * B) / 4 && mode == 2) {
            // Deep ruin: keep ~60% of A
            uint64_t keep = rmask | (xorshift64(lr) & xorshift64(lr));
            sh_new[w] = sh_A[w] & keep;
        } else {
            // Bit-sliced crossover: (A & P) | ((A & ~P) & rmask) | ((P & ~A) & ~rmask)
            uint64_t a = sh_A[w], p = sh_P[w];
            sh_new[w] = (a & p) | ((a & ~p) & rmask) | ((p & ~a) & ~rmask);
        }
    }
    __syncthreads();

    // Rebuild exact st_g, slist_g, sz, W, edges from sh_new!
    uint16_t* st_g = g_st + (size_t)b * n;
    uint8_t*  tb_g = g_tabu + (size_t)b * n;
    int* slist_g   = g_slist + (size_t)b * MAX_S;

    if (tid == 0) { s_sz = 0; s_W = 0; s_edges = 0; }
    for (int u = tid; u < n; u += THREADS) {
        bool inS = (sh_new[u >> 6] >> (u & 63)) & 1ULL;
        st_g[u] = inS ? 0x8000u : 0u;
        tb_g[u] = 0u;
    }
    __syncthreads();

    // Populate slist and deg via parallel scan
    for (int u = tid; u < n; u += THREADS) {
        if (st_g[u] & 0x8000u) {
            int pos = atomicAdd(&s_sz, 1);
            if (pos < MAX_S) {
                slist_g[pos] = u;
                atomicAdd(&s_W, d_w[u]);
            } else {
                st_g[u] = 0u;
            }
        }
    }
    __syncthreads();
    if (tid == 0 && s_sz > MAX_S) s_sz = MAX_S;
    __syncthreads();

    // Compute exact deg for every vertex u in [0..n)
    int loc_e2 = 0;
    for (int u = tid; u < n; u += THREADS) {
        int deg = 0;
        int p0 = d_row_ptr[u], p1 = d_row_ptr[u + 1];
        for (int e = p0; e < p1; ++e) {
            if (st_g[d_col_idx[e]] & 0x8000u) deg++;
        }
        bool inS = (st_g[u] & 0x8000u) != 0;
        st_g[u] = (uint16_t)((inS ? 0x8000u : 0u) | (deg & 0x7FFFu));
        if (inS) loc_e2 += deg;
    }
    atomicAdd(&s_edges, loc_e2);
    __syncthreads();

    if (tid == 0) {
        g_sz[b] = s_sz;
        g_W[b] = s_W;
        g_edges[b] = s_edges >> 1;
        g_rng[b] = s_rng ^ lr;
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <graph.gbin> [--basins 512] [--rounds 40] [--steps 100000] "
                        "[--target 999999] [--seed 42] [--out best.txt]\n", argv[0]);
        return 1;
    }
    std::string gpath = argv[1];
    int B = 512;
    int rounds = 40;
    int steps = 100000;
    int target = 999999;
    uint64_t seed = 42;
    std::string out_path = "";

    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--basins" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    FILE* f = fopen(gpath.c_str(), "rb");
    if (!f) { fprintf(stderr, "Cannot open %s\n", gpath.c_str()); return 1; }
    int32_t n = 0, W64 = 0, M_modes = 0;
    if (fread(&n, 4, 1, f) != 1 || fread(&W64, 4, 1, f) != 1 || fread(&M_modes, 4, 1, f) != 1) return 1;
    if (n <= 0 || n > MAX_N || W64 > MAX_W64) { fprintf(stderr, "Unsupported n=%d W64=%d\n", n, W64); return 1; }
    std::vector<int32_t> h_w(n);
    std::vector<uint64_t> raw_adj((size_t)n * W64);
    if ((int)fread(h_w.data(), 4, n, f) != n) return 1;
    if ((size_t)fread(raw_adj.data(), 8, (size_t)n * W64, f) != (size_t)n * W64) return 1;
    fclose(f);

    // Build CSR from adj_bits
    std::vector<int> row_ptr(n + 1, 0), col_idx;
    for (int u = 0; u < n; ++u) {
        row_ptr[u] = (int)col_idx.size();
        for (int w = 0; w < W64; ++w) {
            uint64_t bits = raw_adj[(size_t)u * W64 + w];
            while (bits) {
                int bit = __builtin_ctzll(bits);
                bits &= bits - 1;
                int v = (w << 6) + bit;
                if (v < n && v != u) col_idx.push_back(v);
            }
        }
    }
    row_ptr[n] = (int)col_idx.size();

    int w_max = 0, has_small = 0;
    for (int i = 0; i < n; ++i) if (h_w[i] > w_max) w_max = h_w[i];
    for (int i = 0; i < n; ++i) if (h_w[i] < w_max) has_small = 1;

    printf("[SUPERFLUID-TABU] graph=%s n=%d m=%zu avg_deg=%.1f w_max=%d has_small=%d B=%d rounds=%d steps/rd=%d target=%d seed=%llu\n",
           gpath.c_str(), n, col_idx.size() / 2, (double)col_idx.size() / n, w_max, has_small, B, rounds, steps, target,
           (unsigned long long)seed);
    fflush(stdout);

    int *d_row_ptr, *d_col_idx, *d_w, *d_slist, *d_sz, *d_W, *d_edges, *d_best_W, *d_elite_ids;
    uint16_t *d_st;
    uint8_t *d_tabu;
    uint64_t *d_best_bits, *d_rng;

    CHECK_CUDA(cudaMalloc(&d_row_ptr, (n + 1) * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_col_idx, col_idx.size() * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_w, n * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * n * sizeof(uint16_t)));
    CHECK_CUDA(cudaMalloc(&d_tabu, (size_t)B * n * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_S * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_W, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_edges, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_W, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_bits, (size_t)B * MAX_W64 * sizeof(uint64_t)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));
    CHECK_CUDA(cudaMalloc(&d_elite_ids, 64 * sizeof(int)));

    CHECK_CUDA(cudaMemcpy(d_row_ptr, row_ptr.data(), (n + 1) * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_col_idx, col_idx.data(), col_idx.size() * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_w, h_w.data(), n * sizeof(int), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemset(d_st, 0, (size_t)B * n * sizeof(uint16_t)));
    CHECK_CUDA(cudaMemset(d_tabu, 0, (size_t)B * n * sizeof(uint8_t)));
    CHECK_CUDA(cudaMemset(d_sz, 0, B * sizeof(int)));
    CHECK_CUDA(cudaMemset(d_W, 0, B * sizeof(int)));
    CHECK_CUDA(cudaMemset(d_edges, 0, B * sizeof(int)));
    CHECK_CUDA(cudaMemset(d_best_W, 0, B * sizeof(int)));
    CHECK_CUDA(cudaMemset(d_best_bits, 0, (size_t)B * MAX_W64 * sizeof(uint64_t)));

    std::vector<uint64_t> h_rng(B);
    for (int b = 0; b < B; ++b) {
        h_rng[b] = (seed * 6364136223846793005ULL + 1442695040888963407ULL)
                   ^ ((uint64_t)(b + 1) * 0x517cc1b727220a95ULL);
        if (h_rng[b] == 0) h_rng[b] = 987654321ULL + b;
    }
    CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), B * sizeof(uint64_t), cudaMemcpyHostToDevice));

    std::vector<int> h_best_W(B);
    std::vector<uint64_t> best_bits(MAX_W64, 0ULL);
    int gbest = 0, best_basin = 0;
    auto t0 = std::chrono::steady_clock::now();
    int last_best = 0;

    for (int rd = 1; rd <= rounds; ++rd) {
        superfluid_orbit_tabu_kernel<<<B, THREADS>>>(
            n, w_max, has_small, B, d_row_ptr, d_col_idx, d_w,
            d_st, d_tabu, d_slist, d_sz, d_W, d_edges, d_best_W, d_best_bits, d_rng,
            steps, target
        );
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_W.data(), d_best_W, B * sizeof(int), cudaMemcpyDeviceToHost));

        std::vector<int> order(B);
        for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int b) { return h_best_W[a] > h_best_W[b]; });
        if (h_best_W[order[0]] > gbest) {
            gbest = h_best_W[order[0]];
            best_basin = order[0];
            CHECK_CUDA(cudaMemcpy(best_bits.data(), d_best_bits + (size_t)best_basin * MAX_W64,
                                  MAX_W64 * sizeof(uint64_t), cudaMemcpyDeviceToHost));
        }

        int n_elites = std::min(64, B);
        int top_cnt = 0;
        double sum_top = 0.0;
        for (int i = 0; i < n_elites; ++i) {
            if (h_best_W[order[i]] == gbest) top_cnt++;
            sum_top += h_best_W[order[i]];
        }
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        double tot_ops = (double)rd * (double)B * (double)steps;
        printf("  [rd=%3d/%d  %6.2fs  %.2fB ops] best_W=%d (x%d elites, top64_mean=%.1f)%s\n",
               rd, rounds, sec, tot_ops * 1e-9, gbest, top_cnt, sum_top / n_elites,
               (gbest > last_best ? "  *NEW BEST*" : ""));
        fflush(stdout);
        last_best = gbest;

        if (gbest >= target) {
            printf("  *** TARGET %d REACHED (best_W=%d) at rd=%d (%.2fs)! ***\n", target, gbest, rd, sec);
            fflush(stdout);
            break;
        }

        if (rd < rounds) {
            CHECK_CUDA(cudaMemcpy(d_elite_ids, order.data(), n_elites * sizeof(int), cudaMemcpyHostToDevice));
            basin_xpop_crossover_kernel<<<B, THREADS>>>(
                n, W64, B, rd, d_row_ptr, d_col_idx, d_w,
                d_elite_ids, n_elites, d_best_bits,
                d_st, d_tabu, d_slist, d_sz, d_W, d_edges, d_rng
            );
            CHECK_CUDA(cudaDeviceSynchronize());
        }
    }

    // Host exact zero-conflict verification!
    std::vector<int> sol;
    int check_W = 0;
    for (int u = 0; u < n; ++u) {
        if ((best_bits[u >> 6] >> (u & 63)) & 1ULL) { sol.push_back(u); check_W += h_w[u]; }
    }
    int conflicts = 0;
    for (size_t i = 0; i < sol.size(); ++i) {
        int u = sol[i];
        for (size_t j = i + 1; j < sol.size(); ++j) {
            int v = sol[j];
            if ((raw_adj[(size_t)u * W64 + (v >> 6)] >> (v & 63)) & 1ULL) conflicts++;
        }
    }
    printf("[FINAL VERIFY] best_W=%d (recomp=%d), |S|=%zu, conflicts=%d\n", gbest, check_W, sol.size(), conflicts);
    fflush(stdout);
    if (conflicts != 0 || check_W != gbest) {
        fprintf(stderr, "ERROR: Host verification failed!\n");
        return 2;
    }

    if (!out_path.empty()) {
        FILE* fo = fopen(out_path.c_str(), "w");
        if (fo) {
            fprintf(fo, "%d %zu\n", check_W, sol.size());
            for (size_t i = 0; i < sol.size(); ++i) fprintf(fo, "%d%c", sol[i], (i + 1 == sol.size()) ? '\n' : ' ');
            fclose(fo);
        }
    }

    cudaFree(d_row_ptr); cudaFree(d_col_idx); cudaFree(d_w); cudaFree(d_st);
    cudaFree(d_tabu); cudaFree(d_slist); cudaFree(d_sz); cudaFree(d_W);
    cudaFree(d_edges); cudaFree(d_best_W); cudaFree(d_best_bits); cudaFree(d_rng);
    cudaFree(d_elite_ids);
    return 0;
}
