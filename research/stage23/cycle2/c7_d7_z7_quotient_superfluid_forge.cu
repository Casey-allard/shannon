/*
 * Stage 23 Cycle 2 — Wedge A Engine S23C2-1:
 * Full C_7^7 / Z_7 (116,809 Independent Orbits — NO -I, NO D_7 Reversal!)
 * Zero-CSR On-the-Fly SMEM-Deduplicated Superfluid Tabu + Cavity Melt + 84-Way Aut-Aligned XOR+POPCOUNT!
 *
 * Exact d=7 twin of C_7^5 / Z_5 -> 367:
 *   - 7 fixed points (w = 1) + 116,802 independent weight-7 orbits = 116,809 exact vertices
 *   - Zero CSR edge memory: 3.3 MB L2-resident canon_orb[823543] + 16 KB SMEM lock-free atomicCAS
 *     dedup hash table guarantees 100% exact simple-graph quotient degrees with zero multiplicity drift!
 *   - Exact 84-way N_{Aut(C_7^7)}(Z_7) = (Z_7 diag shift) x (Z_2 negation) x (Z_7^* stride) bit-sliced
 *     uint64_t XOR+POPCOUNT crossover!
 *   - Supports arbitrary Z_7-invariant --mask-file (e.g. W_{6^7}(1,3,6,6,0,0,0)/Z_7, 5^7/Z_7)
 *     and multi-seed loading (--seed-files).
 *   - Targets: >= 3,689 (alpha(C_7^7) world record!) and >= 3,906 (Theta(C_7) > Wave26Lower!).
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
#include <fstream>
#include <sstream>
#include <chrono>

#define CHECK_CUDA(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

#define N7_FULL 823543
#define THREADS 256
#define MAX_SLIST 768
#define HT_SIZE 4096
#define HT_MASK 4095u

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    uint64_t x = s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    s = x;
    return x;
}

__device__ __host__ __forceinline__ void dec7(int v, int c[7]) {
    int t = v;
    #pragma unroll
    for (int i = 6; i >= 0; --i) { int q = t / 7; c[i] = t - q * 7; t = q; }
}

__device__ __host__ __forceinline__ int enc7(const int c[7]) {
    int v = c[0];
    #pragma unroll
    for (int i = 1; i < 7; ++i) v = v * 7 + c[i];
    return v;
}

// Exact zero-CSR simple-graph neighbor update for orbit `o` in C_7^7 / Z_7 using 16 KB SMEM dedup HT!
__device__ __forceinline__ void update_nbrs_z7(
    int o, int delta,
    const int32_t* __restrict__ d_canon_orb,
    const int32_t* __restrict__ d_rep_x,
    uint16_t* __restrict__ st,
    uint32_t* s_ht
) {
    int tid = threadIdx.x;
    for (int i = tid; i < HT_SIZE; i += THREADS) s_ht[i] = 0xFFFFFFFFu;
    __syncthreads();

    int c[7];
    dec7(d_rep_x[o], c);
    volatile uint32_t* vht = (volatile uint32_t*)s_ht;

    for (int k = tid; k < 2187; k += THREADS) {
        int tmp = k, y = 0;
        #pragma unroll
        for (int i = 0; i < 7; ++i) {
            int q = tmp / 3;
            int d = (tmp - q * 3) - 1;
            tmp = q;
            int nc = c[i] + d;
            if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
            y = y * 7 + nc;
        }
        int nb = d_canon_orb[y];
        if (nb >= 0 && nb != o) {
            uint32_t key = (uint32_t)nb;
            uint32_t slot = (key * 2654435761u) >> 20;
            bool inserted = false;
            while (true) {
                uint32_t cur = vht[slot];
                if (cur == key) break;
                if (cur == 0xFFFFFFFFu) {
                    uint32_t old = atomicCAS(&s_ht[slot], 0xFFFFFFFFu, key);
                    if (old == 0xFFFFFFFFu) { inserted = true; break; }
                    if (old == key) break;
                }
                slot = (slot + 1u) & HT_MASK;
            }
            if (inserted) {
                st[nb] = (uint16_t)((int)st[nb] + delta);
            }
        }
    }
    __syncthreads();
}

// Check if two orbits o1 and o2 are adjacent in C_7^7 / Z_7 (exact 7-shift check!)
__device__ __host__ __forceinline__ bool orb_adj_z7(int rep1, int rep2) {
    int a[7], b[7];
    dec7(rep1, a);
    dec7(rep2, b);
    for (int s = 0; s < 7; ++s) {
        bool ok = true;
        #pragma unroll
        for (int i = 0; i < 7; ++i) {
            int idx = i + s;
            if (idx >= 7) idx -= 7;
            int diff = a[i] - b[idx];
            if (diff < 0) diff += 7;
            if (diff > 1 && diff < 6) { ok = false; break; }
        }
        if (ok) return true;
    }
    return false;
}

__device__ __forceinline__ int orb_linf_z7(int rep1, int rep2) {
    int a[7], b[7];
    dec7(rep1, a);
    dec7(rep2, b);
    int best = 7;
    for (int s = 0; s < 7; ++s) {
        int mx = 0;
        #pragma unroll
        for (int i = 0; i < 7; ++i) {
            int idx = i + s;
            if (idx >= 7) idx -= 7;
            int diff = a[i] - b[idx];
            if (diff < 0) diff += 7;
            if (diff > 3) diff = 7 - diff;
            if (diff > mx) mx = diff;
        }
        if (mx < best) best = mx;
    }
    return best;
}

__global__ void c7_d7_z7_superfluid_kernel(
    int B, int N_orb,
    const int32_t* __restrict__ d_canon_orb,
    const int32_t* __restrict__ d_rep_x,
    const uint8_t* __restrict__ d_wt,
    uint16_t* __restrict__ g_st,        // [B * N_orb] bit15=inS, bit14=masked, bits0..13=deg
    uint8_t*  __restrict__ g_tb,        // [B * N_orb]
    int*      __restrict__ g_slist,     // [B * MAX_SLIST]
    int*      __restrict__ g_sz,        // [B]
    int*      __restrict__ g_cur_W,     // [B]
    int*      __restrict__ g_best_W,    // [B]
    int*      __restrict__ g_best_sz,   // [B]
    int*      __restrict__ g_best_verts,// [B * MAX_SLIST]
    uint64_t* __restrict__ g_rng,       // [B]
    int steps, int scan_div, int target_W
) {
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;

    uint16_t* st   = g_st + (size_t)b * N_orb;
    uint8_t*  tb   = g_tb + (size_t)b * N_orb;
    int*      slist = g_slist + (size_t)b * MAX_SLIST;

    __shared__ uint32_t s_ht[HT_SIZE]; // 16 KB dedup HT
    __shared__ int s_sz, s_cur_W, s_best_W, s_best_sz;
    __shared__ uint64_t s_rng;
    __shared__ int s_action, s_cand_v, s_cand_u_pos;
    __shared__ int s_drop_list[32], s_drop_cnt;

    // Warp/block reduction buffers (256 threads)
    __shared__ int s_bscore[THREADS];
    __shared__ int s_bvert[THREADS];

    if (tid == 0) {
        s_sz = g_sz[b];
        s_cur_W = g_cur_W[b];
        s_best_W = g_best_W[b];
        s_best_sz = g_best_sz[b];
        s_rng = g_rng[b];
    }
    __syncthreads();

    // Reset tabu cleanly at start of every kernel launch (zero-aliasing 128-step hygiene)
    for (int i = tid; i < N_orb; i += THREADS) tb[i] = 192;
    __syncthreads();

    int mode = b & 3; // 0,1: 1-drop razor; 2: deg2/3 pocket cavity melt; 3: spatial L_inf<=2 cavity melt
    int tabu_len = 12 + (b % 25); // 12..36 steps (always << 128!)

    for (int step = 0; step < steps; ++step) {
        uint8_t cur_t = (uint8_t)(step & 0xFF);
        // Zero-aliasing periodic hygiene: every 128 steps park expired entries at (cur_t + 192) & 0xFF
        if ((step & 127) == 0 && step > 0) {
            uint8_t park = (uint8_t)((cur_t + 192) & 0xFF);
            for (int i = tid; i < N_orb; i += THREADS) {
                uint8_t dt = (uint8_t)(tb[i] - cur_t);
                if (dt >= 128 || dt == 0) tb[i] = park;
            }
            __syncthreads();
        }

        // Strided scan window across N_orb
        int slice_start = (scan_div > 1) ? ((step * 17 + b * 7) % scan_div) : 0;
        int stride = THREADS * scan_div;
        int start_idx = tid * scan_div + slice_start;

        // Pass 1: Look for best free add (deg==0, prefer wt==7) OR best non-tabu deg==1 swap (prefer wt==7)
        // Score encoding:
        //   deg==0, wt==7: 3000000 + rnd
        //   deg==0, wt==1: 2000000 + rnd
        //   deg==1, non-tabu, wt==7: 1000000 + rnd
        //   deg==1, non-tabu, wt==1:  500000 + rnd
        //   deg==2, non-tabu, wt==7:  100000 + rnd (pocket center for cavity melt!)
        int my_best_sc = -1;
        int my_best_v = -1;
        uint32_t h_seed = (uint32_t)(s_rng ^ ((uint64_t)step * 0x9E3779B97F4A7C15ULL) ^ ((uint64_t)tid * 0xBF58476D1CE4E5B9ULL));

        for (int v = start_idx; v < N_orb; v += stride) {
            uint16_t sv = st[v];
            if (sv & 0xC000u) continue; // inS or masked
            int deg = (int)(sv & 0x3FFFu);
            if (deg > 2) continue;
            h_seed = h_seed * 1664525u + 1013904223u;
            int rnd = (int)((h_seed >> 16) & 0x7FFF);
            int wv = (int)d_wt[v];
            if (deg == 0) {
                int sc = (wv == 7 ? 3000000 : 2000000) + rnd;
                if (sc > my_best_sc) { my_best_sc = sc; my_best_v = v; }
            } else {
                uint8_t dt = (uint8_t)(tb[v] - cur_t);
                bool is_tabu = (dt > 0 && dt < 128);
                if (!is_tabu) {
                    if (deg == 1) {
                        int sc = (wv == 7 ? 1000000 : 500000) + rnd;
                        if (sc > my_best_sc) { my_best_sc = sc; my_best_v = v; }
                    } else if (deg == 2 && wv == 7 && my_best_sc < 200000) {
                        int sc = 100000 + rnd;
                        if (sc > my_best_sc) { my_best_sc = sc; my_best_v = v; }
                    }
                }
            }
        }
        s_bscore[tid] = my_best_sc;
        s_bvert[tid] = my_best_v;
        __syncthreads();

        for (int off = THREADS / 2; off > 0; off >>= 1) {
            if (tid < off) {
                if (s_bscore[tid + off] > s_bscore[tid]) {
                    s_bscore[tid] = s_bscore[tid + off];
                    s_bvert[tid] = s_bvert[tid + off];
                }
            }
            __syncthreads();
        }

        if (tid == 0) {
            int top_sc = s_bscore[0];
            int top_v  = s_bvert[0];
            if (top_sc >= 2000000 && s_sz < MAX_SLIST) {
                s_action = 1; // FREE ADD
                s_cand_v = top_v;
            } else if (top_sc >= 500000) {
                s_action = 2; // 1-SWAP (find its unique blocker in slist!)
                s_cand_v = top_v;
                s_cand_u_pos = -1;
            } else {
                s_action = 3; // BREAKOUT / CAVITY MELT
                s_cand_v = (top_sc >= 100000) ? top_v : -1;
                s_drop_cnt = 0;
            }
        }
        __syncthreads();

        if (s_action == 1) {
            // FREE ADD s_cand_v
            int v = s_cand_v;
            if (tid == 0) {
                st[v] |= 0x8000u;
                slist[s_sz++] = v;
                s_cur_W += (int)d_wt[v];
            }
            __syncthreads();
            update_nbrs_z7(v, +1, d_canon_orb, d_rep_x, st, s_ht);
            bool imp = (s_cur_W > s_best_W);
            __syncthreads();
            if (imp) {
                if (tid == 0) { s_best_W = s_cur_W; s_best_sz = s_sz; }
                __syncthreads();
                for (int i = tid; i < s_sz; i += THREADS) {
                    g_best_verts[(size_t)b * MAX_SLIST + i] = slist[i];
                }
                __syncthreads();
                if (s_best_W >= target_W) break;
            }
        } else if (s_action == 2) {
            // 1-SWAP: locate unique u in slist adjacent to s_cand_v
            int v = s_cand_v;
            int rep_v = d_rep_x[v];
            int sz = s_sz;
            int my_pos = -1;
            for (int i = tid; i < sz; i += THREADS) {
                int u = slist[i];
                if (orb_adj_z7(d_rep_x[u], rep_v)) {
                    my_pos = i;
                    break;
                }
            }
            s_bvert[tid] = my_pos;
            __syncthreads();
            for (int off = THREADS / 2; off > 0; off >>= 1) {
                if (tid < off && s_bvert[tid] < 0) s_bvert[tid] = s_bvert[tid + off];
                __syncthreads();
            }
            int upos = s_bvert[0];
            if (upos >= 0) {
                int u = slist[upos];
                int wu = (int)d_wt[u], wv = (int)d_wt[v];
                __syncthreads();
                // Accept if wv >= wu (never regress -6 on plateau swap!)
                if (wv >= wu) {
                    if (tid == 0) {
                        st[u] &= 0x7FFFu;
                        slist[upos] = v;
                        st[v] |= 0x8000u;
                        tb[u] = (uint8_t)((cur_t + tabu_len) & 0xFF);
                        s_cur_W += (wv - wu);
                    }
                    __syncthreads();
                    update_nbrs_z7(u, -1, d_canon_orb, d_rep_x, st, s_ht);
                    update_nbrs_z7(v, +1, d_canon_orb, d_rep_x, st, s_ht);
                    bool imp = (s_cur_W > s_best_W);
                    __syncthreads();
                    if (imp) {
                        if (tid == 0) { s_best_W = s_cur_W; s_best_sz = s_sz; }
                        __syncthreads();
                        for (int i = tid; i < s_sz; i += THREADS) {
                            g_best_verts[(size_t)b * MAX_SLIST + i] = slist[i];
                        }
                        __syncthreads();
                        if (s_best_W >= target_W) break;
                    }
                } else {
                    // Reject w=7 -> w=1 downgrade; mark v briefly tabu
                    if (tid == 0) tb[v] = (uint8_t)((cur_t + 8) & 0xFF);
                }
            }
        } else {
            // BREAKOUT / CAVITY MELT
            if (s_sz > 16) {
                if (tid == 0) {
                    uint64_t r = xorshift64(s_rng);
                    if (mode == 2 && s_cand_v >= 0) {
                        s_action = 4; // deg==2 pocket cavity melt: drop blockers of s_cand_v & insert s_cand_v!
                    } else if (mode == 3 && (r & 3) != 0) {
                        s_action = 5; // spatial L_inf<=2 cavity melt around random orbit!
                        s_cand_v = (int)(xorshift64(s_rng) % (uint64_t)N_orb);
                    } else {
                        s_action = 6; // 1-drop superfluid razor
                        s_cand_u_pos = (int)(r % (uint64_t)s_sz);
                    }
                    s_drop_cnt = 0;
                }
                __syncthreads();

                if (s_action == 4) {
                    // Drop all neighbors of s_cand_v in slist (exact 2-for-1 / k-for-1 pocket melt!)
                    int v = s_cand_v;
                    int rep_v = d_rep_x[v];
                    int sz = s_sz;
                    for (int i = tid; i < sz; i += THREADS) {
                        int u = slist[i];
                        if (orb_adj_z7(d_rep_x[u], rep_v)) {
                            int pos = atomicAdd(&s_drop_cnt, 1);
                            if (pos < 32) s_drop_list[pos] = u;
                        }
                    }
                    __syncthreads();
                    int cnt = min(s_drop_cnt, 32);
                    for (int k = 0; k < cnt; ++k) {
                        int u = s_drop_list[k];
                        __syncthreads();
                        if (tid == 0) {
                            for (int i = 0; i < s_sz; ++i) {
                                if (slist[i] == u) { slist[i] = slist[--s_sz]; break; }
                            }
                            st[u] &= 0x7FFFu;
                            tb[u] = (uint8_t)((cur_t + tabu_len) & 0xFF);
                            s_cur_W -= (int)d_wt[u];
                        }
                        __syncthreads();
                        update_nbrs_z7(u, -1, d_canon_orb, d_rep_x, st, s_ht);
                    }
                    // If v now has deg==0 and not masked, immediately add v!
                    if (tid == 0 && (st[v] & 0xFFFFu) == 0 && s_sz < MAX_SLIST) {
                        st[v] |= 0x8000u;
                        slist[s_sz++] = v;
                        s_cur_W += (int)d_wt[v];
                        s_action = 99;
                    }
                    __syncthreads();
                    if (s_action == 99) {
                        update_nbrs_z7(v, +1, d_canon_orb, d_rep_x, st, s_ht);
                        bool imp = (s_cur_W > s_best_W);
                        __syncthreads();
                        if (imp) {
                            if (tid == 0) { s_best_W = s_cur_W; s_best_sz = s_sz; }
                            __syncthreads();
                            for (int i = tid; i < s_sz; i += THREADS) {
                                g_best_verts[(size_t)b * MAX_SLIST + i] = slist[i];
                            }
                            __syncthreads();
                            if (s_best_W >= target_W) break;
                        }
                    }
                } else if (s_action == 5) {
                    // Spatial L_inf <= 2 cavity melt (drop up to 8 orbits near s_cand_v!)
                    int rep_c = d_rep_x[s_cand_v];
                    int sz = s_sz;
                    for (int i = tid; i < sz; i += THREADS) {
                        int u = slist[i];
                        if (orb_linf_z7(d_rep_x[u], rep_c) <= 2) {
                            int pos = atomicAdd(&s_drop_cnt, 1);
                            if (pos < 8) s_drop_list[pos] = u;
                        }
                    }
                    __syncthreads();
                    int cnt = min(s_drop_cnt, 8);
                    if (cnt == 0 && tid == 0) {
                        int upos = (int)(xorshift64(s_rng) % (uint64_t)s_sz);
                        s_drop_list[0] = slist[upos];
                        s_drop_cnt = 1;
                    }
                    __syncthreads();
                    cnt = min(s_drop_cnt, 8);
                    for (int k = 0; k < cnt; ++k) {
                        int u = s_drop_list[k];
                        __syncthreads();
                        if (tid == 0) {
                            for (int i = 0; i < s_sz; ++i) {
                                if (slist[i] == u) { slist[i] = slist[--s_sz]; break; }
                            }
                            st[u] &= 0x7FFFu;
                            tb[u] = (uint8_t)((cur_t + tabu_len) & 0xFF);
                            s_cur_W -= (int)d_wt[u];
                        }
                        __syncthreads();
                        update_nbrs_z7(u, -1, d_canon_orb, d_rep_x, st, s_ht);
                    }
                } else {
                    // 1-drop superfluid razor
                    int u = slist[s_cand_u_pos];
                    __syncthreads();
                    if (tid == 0) {
                        slist[s_cand_u_pos] = slist[--s_sz];
                        st[u] &= 0x7FFFu;
                        tb[u] = (uint8_t)((cur_t + tabu_len) & 0xFF);
                        s_cur_W -= (int)d_wt[u];
                    }
                    __syncthreads();
                    update_nbrs_z7(u, -1, d_canon_orb, d_rep_x, st, s_ht);
                }
            }
        }
        __syncthreads();
    }

    if (tid == 0) {
        g_sz[b] = s_sz;
        g_cur_W[b] = s_cur_W;
        g_best_W[b] = s_best_W;
        g_best_sz[b] = s_best_sz;
        g_rng[b] = s_rng;
    }
}

// ======================= HOST LOGIC =======================

static uint64_t hrng_next(uint64_t &s) {
    uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; s = x; return x;
}

static int canon_code_z7(int code) {
    int c[7]; dec7(code, c);
    int best = code;
    for (int s = 1; s < 7; ++s) {
        int r[7];
        for (int i = 0; i < 7; ++i) r[i] = c[(i + s) % 7];
        int rc = enc7(r);
        if (rc < best) best = rc;
    }
    return best;
}

static bool is_indep_orb_z7(int rep_code, int &wt_out) {
    int c[7]; dec7(rep_code, c);
    bool fixed = true;
    for (int i = 1; i < 7; ++i) if (c[i] != c[0]) { fixed = false; break; }
    if (fixed) { wt_out = 1; return true; }
    wt_out = 7;
    for (int s = 1; s <= 3; ++s) {
        bool adj = true;
        for (int i = 0; i < 7; ++i) {
            int diff = (c[i] - c[(i + s) % 7] + 7) % 7;
            if (diff > 1 && diff < 6) { adj = false; break; }
        }
        if (adj) return false;
    }
    return true;
}

// Apply automorphism g in {0..83} of N_{Aut(C_7^7)}(Z_7) to a base-7 vector:
// g = (t in 0..6, neg in 0..1, mul_idx in 0..5 -> a in 1..6): x'_i = ((neg ? -x_{a*i} : x_{a*i}) + t) mod 7
static int apply_aut84(int rep_code, int g) {
    int t = g % 7;
    int neg = (g / 7) % 2;
    int a = (g / 14) + 1;
    int c[7], r[7];
    dec7(rep_code, c);
    for (int i = 0; i < 7; ++i) {
        int v = c[(a * i) % 7];
        if (neg) v = (7 - v) % 7;
        r[i] = (v + t) % 7;
    }
    return enc7(r);
}

static int h_verify_full_torus(
    const std::vector<int>& S_orbs,
    const std::vector<int32_t>& rep_x,
    const std::vector<uint8_t>& wt,
    const std::vector<uint8_t>& masked,
    int &lifted_n_out
) {
    std::vector<int> pts;
    pts.reserve(S_orbs.size() * 7);
    std::vector<uint8_t> seen_o(rep_x.size(), 0);
    int sum_w = 0;
    for (int o : S_orbs) {
        if (o < 0 || o >= (int)rep_x.size() || seen_o[o] || masked[o]) return 999999;
        seen_o[o] = 1;
        sum_w += (int)wt[o];
        int c[7]; dec7(rep_x[o], c);
        int lim = (wt[o] == 1) ? 1 : 7;
        for (int s = 0; s < lim; ++s) {
            int r[7]; for (int i = 0; i < 7; ++i) r[i] = c[(i + s) % 7];
            pts.push_back(enc7(r));
        }
    }
    std::sort(pts.begin(), pts.end());
    for (size_t i = 1; i < pts.size(); ++i) if (pts[i] == pts[i - 1]) return 888888;
    lifted_n_out = (int)pts.size();
    if (lifted_n_out != sum_w) return 777777;

    // Exact all-pairs conflict check in C_7^7!
    int n = (int)pts.size();
    std::vector<int> coords(n * 7);
    for (int i = 0; i < n; ++i) dec7(pts[i], &coords[i * 7]);
    int conf = 0;
    for (int i = 0; i < n; ++i) {
        const int* a = &coords[i * 7];
        for (int j = i + 1; j < n; ++j) {
            const int* b = &coords[j * 7];
            bool adj = true;
            for (int k = 0; k < 7; ++k) {
                int diff = a[k] - b[k];
                if (diff < 0) diff += 7;
                if (diff > 1 && diff < 6) { adj = false; break; }
            }
            if (adj) conf++;
        }
    }
    return conf;
}

static void h_build_state(
    const std::vector<int>& S,
    int N_orb,
    const std::vector<int32_t>& canon_orb,
    const std::vector<int32_t>& rep_x,
    const std::vector<uint8_t>& wt,
    const std::vector<uint8_t>& masked,
    uint16_t* st, uint8_t* tb, int* slist, int& sz, int& cur_W,
    std::vector<int>& seen_mark, int& mark_epoch
) {
    memset(st, 0, sizeof(uint16_t) * N_orb);
    memset(tb, 192, sizeof(uint8_t) * N_orb);
    for (int o = 0; o < N_orb; ++o) if (masked[o]) st[o] = 0x4000u;
    sz = (int)S.size();
    cur_W = 0;
    for (int idx = 0; idx < sz; ++idx) {
        int o = S[idx];
        slist[idx] = o;
        st[o] |= 0x8000u;
        cur_W += (int)wt[o];
        mark_epoch++;
        int c[7]; dec7(rep_x[o], c);
        for (int k = 0; k < 2187; ++k) {
            int tmp = k, y = 0;
            for (int i = 0; i < 7; ++i) {
                int nc = (c[i] + (tmp % 3) - 1 + 7) % 7;
                tmp /= 3;
                y = y * 7 + nc;
            }
            int nb = canon_orb[y];
            if (nb >= 0 && nb != o && seen_mark[nb] != mark_epoch) {
                seen_mark[nb] = mark_epoch;
                st[nb]++;
            }
        }
    }
}

static std::vector<int> load_seed_orbs(const std::string& path, const std::vector<int32_t>& canon_orb, const std::vector<uint8_t>& masked) {
    std::vector<int> orbs;
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open seed %s\n", path.c_str()); exit(1); }
    std::string line;
    std::vector<uint8_t> seen(masked.size(), 0);
    while (std::getline(fin, line)) {
        std::istringstream iss(line);
        int c[7], k = 0;
        while (k < 7 && (iss >> c[k])) k++;
        if (k == 7) {
            int o = canon_orb[enc7(c)];
            if (o >= 0 && !masked[o] && !seen[o]) { seen[o] = 1; orbs.push_back(o); }
        }
    }
    return orbs;
}

int main(int argc, char** argv) {
    int B = 256, rounds = 40, steps = 12000, scan_div = 2, target_W = 3906, cold_pct = 50;
    uint64_t seed_val = 23201ULL;
    std::string mask_file = "";
    std::string seeds_csv = "";
    std::string out_prefix = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--rounds" && i + 1 < argc) rounds = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--scan-div" && i + 1 < argc) scan_div = atoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_W = atoi(argv[++i]);
        else if (a == "--cold-pct" && i + 1 < argc) cold_pct = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed_val = strtoull(argv[++i], nullptr, 10);
        else if (a == "--mask-file" && i + 1 < argc) mask_file = argv[++i];
        else if (a == "--seed-files" && i + 1 < argc) seeds_csv = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_prefix = argv[++i];
    }

    auto t_init0 = std::chrono::steady_clock::now();
    // 1. Build exact C_7^7 / Z_7 independent orbit LUTs!
    std::vector<int32_t> canon_orb(N7_FULL, -1);
    std::vector<int32_t> rep_x; rep_x.reserve(117660);
    std::vector<uint8_t> wt;    wt.reserve(117660);
    std::vector<int32_t> code_to_oid(N7_FULL, -1);

    for (int v = 0; v < N7_FULL; ++v) {
        int c = canon_code_z7(v);
        if (c == v) {
            int wv = 0;
            if (is_indep_orb_z7(v, wv)) {
                int oid = (int)rep_x.size();
                code_to_oid[v] = oid;
                rep_x.push_back(v);
                wt.push_back((uint8_t)wv);
            }
        }
    }
    for (int v = 0; v < N7_FULL; ++v) {
        canon_orb[v] = code_to_oid[canon_code_z7(v)];
    }
    int N_orb = (int)rep_x.size();

    // Optional Z_7-invariant mask file (allowed orbit reps)
    std::vector<uint8_t> masked(N_orb, 0);
    int active_orbs = N_orb;
    bool allow_aut84 = true;
    if (!mask_file.empty()) {
        masked.assign(N_orb, 1);
        std::ifstream fm(mask_file);
        if (!fm) { fprintf(stderr, "Cannot open mask %s\n", mask_file.c_str()); exit(1); }
        std::string line;
        while (std::getline(fm, line)) {
            std::istringstream iss(line);
            int c[7], k = 0;
            while (k < 7 && (iss >> c[k])) k++;
            if (k == 7) {
                int o = canon_orb[enc7(c)];
                if (o >= 0) masked[o] = 0;
            }
        }
        active_orbs = 0;
        for (int o = 0; o < N_orb; ++o) if (!masked[o]) active_orbs++;
        allow_aut84 = false; // arbitrary subbox may not be invariant under all 84 auts
    }

    double dt_init = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_init0).count();
    printf("[c7_d7_z7_quotient_superfluid_forge] N_orb=%d active=%d B=%d rounds=%d steps=%d scan_div=%d cold_pct=%d target=%d init=%.2fs\n",
           N_orb, active_orbs, B, rounds, steps, scan_div, cold_pct, target_W, dt_init);
    fflush(stdout);

    // Precompute active_list for fast cold greedy init
    std::vector<int> active_list; active_list.reserve(active_orbs);
    for (int o = 0; o < N_orb; ++o) if (!masked[o]) active_list.push_back(o);

    // Load seeds
    std::vector<std::vector<int>> init_seeds;
    if (!seeds_csv.empty()) {
        std::stringstream ss(seeds_csv);
        std::string item;
        while (std::getline(ss, item, ',')) {
            if (!item.empty()) {
                auto sv = load_seed_orbs(item, canon_orb, masked);
                int ln = 0;
                int cf = h_verify_full_torus(sv, rep_x, wt, masked, ln);
                printf("  Loaded seed %s: orbs=%zu lifted_W=%d conflicts=%d\n", item.c_str(), sv.size(), ln, cf);
                if (cf == 0 && !sv.empty()) init_seeds.push_back(sv);
            }
        }
        fflush(stdout);
    }

    // Host arrays
    std::vector<uint16_t> h_st((size_t)B * N_orb, 0);
    std::vector<uint8_t>  h_tb((size_t)B * N_orb, 192);
    std::vector<int>      h_slist((size_t)B * MAX_SLIST, 0);
    std::vector<int>      h_sz(B, 0), h_cur_W(B, 0), h_best_W(B, 0), h_best_sz(B, 0);
    std::vector<int>      h_best_verts((size_t)B * MAX_SLIST, 0);
    std::vector<uint64_t> h_rng(B, 0);

    std::vector<int> seen_mark(N_orb, 0);
    int mark_epoch = 0;
    uint64_t hrng = seed_val ^ 0xA5A5F0F012345678ULL;

    int n_cold_blocks = init_seeds.empty() ? B : (B * cold_pct) / 100;
    for (int b = 0; b < B; ++b) {
        h_rng[b] = hrng_next(hrng) ^ ((uint64_t)(b + 1) * 0x9E3779B97F4A7C15ULL);
        std::vector<int> S;
        if (!init_seeds.empty() && b < B - n_cold_blocks) {
            S = init_seeds[b % init_seeds.size()];
            // Optional random aut84 twist on full torus
            if (allow_aut84 && b >= (int)init_seeds.size()) {
                int g = (int)(hrng_next(hrng) % 84);
                for (int &o : S) o = canon_orb[apply_aut84(rep_x[o], g)];
            }
            if (b >= (int)init_seeds.size()) {
                int dk = (int)(hrng_next(hrng) % 45);
                for (int k = 0; k < dk && S.size() > 32; ++k) {
                    size_t p = hrng_next(hrng) % S.size();
                    S[p] = S.back(); S.pop_back();
                }
            }
        } else {
            // Fast randomized greedy cold init in C_7^7 / Z_7!
            mark_epoch++;
            for (int t = 0; t < 24000 && (int)S.size() < MAX_SLIST - 4; ++t) {
                int o = active_list[hrng_next(hrng) % active_list.size()];
                if (seen_mark[o] == mark_epoch) continue;
                S.push_back(o);
                seen_mark[o] = mark_epoch;
                int c[7]; dec7(rep_x[o], c);
                for (int k = 0; k < 2187; ++k) {
                    int tmp = k, y = 0;
                    for (int i = 0; i < 7; ++i) { int nc = (c[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; y = y * 7 + nc; }
                    int nb = canon_orb[y];
                    if (nb >= 0) seen_mark[nb] = mark_epoch;
                }
            }
        }
        h_build_state(S, N_orb, canon_orb, rep_x, wt, masked,
                      &h_st[(size_t)b * N_orb], &h_tb[(size_t)b * N_orb],
                      &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_cur_W[b], seen_mark, mark_epoch);
        h_best_W[b] = h_cur_W[b];
        h_best_sz[b] = h_sz[b];
        for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
    }

    // Allocate VRAM
    int32_t *d_canon_orb, *d_rep_x;
    uint8_t *d_wt;
    uint16_t *d_st;
    uint8_t *d_tb;
    int *d_slist, *d_sz, *d_cur_W, *d_best_W, *d_best_sz, *d_best_verts;
    uint64_t *d_rng;

    size_t vram_bytes =
        (size_t)N7_FULL * 4 + (size_t)N_orb * 5 +
        (size_t)B * N_orb * 3 + (size_t)B * MAX_SLIST * 8 + (size_t)B * 32;
    printf("  Allocating %.2f MiB VRAM...\n", (double)vram_bytes / (1024.0 * 1024.0));
    fflush(stdout);

    CHECK_CUDA(cudaMalloc(&d_canon_orb, (size_t)N7_FULL * sizeof(int32_t)));
    CHECK_CUDA(cudaMalloc(&d_rep_x, (size_t)N_orb * sizeof(int32_t)));
    CHECK_CUDA(cudaMalloc(&d_wt, (size_t)N_orb * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_st, (size_t)B * N_orb * sizeof(uint16_t)));
    CHECK_CUDA(cudaMalloc(&d_tb, (size_t)B * N_orb * sizeof(uint8_t)));
    CHECK_CUDA(cudaMalloc(&d_slist, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_cur_W, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_W, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_sz, B * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_best_verts, (size_t)B * MAX_SLIST * sizeof(int)));
    CHECK_CUDA(cudaMalloc(&d_rng, B * sizeof(uint64_t)));

    CHECK_CUDA(cudaMemcpy(d_canon_orb, canon_orb.data(), (size_t)N7_FULL * sizeof(int32_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_rep_x, rep_x.data(), (size_t)N_orb * sizeof(int32_t), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(d_wt, wt.data(), (size_t)N_orb * sizeof(uint8_t), cudaMemcpyHostToDevice));

    auto upload_blocks = [&]() {
        CHECK_CUDA(cudaMemcpy(d_st, h_st.data(), (size_t)B * N_orb * sizeof(uint16_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_tb, h_tb.data(), (size_t)B * N_orb * sizeof(uint8_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_slist, h_slist.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_sz, h_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_cur_W, h_cur_W.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_W, h_best_W.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_sz, h_best_sz.data(), B * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_best_verts, h_best_verts.data(), (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_rng, h_rng.data(), B * sizeof(uint64_t), cudaMemcpyHostToDevice));
    };
    upload_blocks();

    const int W64 = (N_orb + 63) / 64;
    std::vector<std::vector<int>> elite_pool;
    std::vector<std::vector<uint64_t>> elite_bits;
    std::vector<int> elite_W;
    int global_best_W = -1;
    std::vector<int> global_best_S;

    auto t0 = std::chrono::steady_clock::now();
    for (int rd = 0; rd < rounds; ++rd) {
        c7_d7_z7_superfluid_kernel<<<B, THREADS>>>(
            B, N_orb, d_canon_orb, d_rep_x, d_wt,
            d_st, d_tb, d_slist, d_sz, d_cur_W, d_best_W, d_best_sz, d_best_verts, d_rng,
            steps, scan_div, target_W
        );
        CHECK_CUDA(cudaDeviceSynchronize());

        CHECK_CUDA(cudaMemcpy(h_best_W.data(), d_best_W, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_sz.data(), d_best_sz, B * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_best_verts.data(), d_best_verts, (size_t)B * MAX_SLIST * sizeof(int), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(h_rng.data(), d_rng, B * sizeof(uint64_t), cudaMemcpyDeviceToHost));

        std::vector<int> order(B);
        for (int b = 0; b < B; ++b) order[b] = b;
        std::sort(order.begin(), order.end(), [&](int a, int c){ return h_best_W[a] > h_best_W[c]; });
        int rd_best = h_best_W[order[0]];
        int hits = 0; for (int b = 0; b < B; ++b) if (h_best_W[b] == rd_best) hits++;

        // Update elite pool (max 40 diverse elites via bit-sliced XOR+POPCOUNT)
        for (int idx = 0; idx < std::min(B, 32); ++idx) {
            int b = order[idx];
            int bw = h_best_W[b];
            int bsz = h_best_sz[b];
            if (bw < rd_best - 14) break;
            std::vector<int> cand(&h_best_verts[(size_t)b * MAX_SLIST], &h_best_verts[(size_t)b * MAX_SLIST + bsz]);
            std::vector<uint64_t> bits(W64, 0ULL);
            for (int o : cand) bits[o >> 6] |= (1ULL << (o & 63));
            bool dup = false;
            for (size_t e = 0; e < elite_bits.size(); ++e) {
                int diff = 0;
                for (int w = 0; w < W64; ++w) diff += __builtin_popcountll(bits[w] ^ elite_bits[e][w]);
                if (diff < 12) { dup = true; break; }
            }
            if (!dup) {
                elite_pool.push_back(cand);
                elite_bits.push_back(std::move(bits));
                elite_W.push_back(bw);
            }
            if (bw > global_best_W) {
                global_best_W = bw;
                global_best_S = cand;
            }
        }
        // Keep top 40 elites sorted by weight
        if (elite_pool.size() > 40) {
            std::vector<int> eo(elite_pool.size());
            for (size_t i = 0; i < eo.size(); ++i) eo[i] = (int)i;
            std::sort(eo.begin(), eo.end(), [&](int a, int c){ return elite_W[a] > elite_W[c]; });
            eo.resize(40);
            std::vector<std::vector<int>> np; std::vector<std::vector<uint64_t>> nb; std::vector<int> nw;
            for (int i : eo) { np.push_back(std::move(elite_pool[i])); nb.push_back(std::move(elite_bits[i])); nw.push_back(elite_W[i]); }
            elite_pool = std::move(np); elite_bits = std::move(nb); elite_W = std::move(nw);
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("[rd %2d/%d | %6.2fs] best_W=%d (orbs=%d) hits=%d elites=%zu\n",
               rd + 1, rounds, dt, global_best_W, (int)global_best_S.size(), hits, elite_pool.size());
        fflush(stdout);
        if (global_best_W >= target_W) {
            printf("TARGET REACHED W=%d >= %d!\n", global_best_W, target_W);
            break;
        }
        if (rd + 1 == rounds) break;

        // Reseed bottom 65% of blocks via 84-way Aut-aligned bit-sliced XOR+POPCOUNT crossover + spatial punch!
        int keep_n = (B * 35) / 100;
        // Pull current states of kept blocks only if needed? Easier: rebuild bottom 65% and upload those blocks!
        for (int rank = keep_n; rank < B; ++rank) {
            int b = order[rank];
            std::vector<int> child;
            if (elite_pool.size() >= 2 && (rank < B - (B / 12))) {
                int ia = (int)(hrng_next(hrng) % elite_pool.size());
                int ib = (int)(hrng_next(hrng) % elite_pool.size());
                if (ib == ia) ib = (ia + 1) % (int)elite_pool.size();
                const auto& A = elite_pool[ia];
                const auto& A_bits = elite_bits[ia];
                const auto& B_raw = elite_pool[ib];

                // Exact 84-way Aut alignment on full torus (or identity on masked subbox)
                std::vector<int> B_al(B_raw.size());
                if (allow_aut84) {
                    int best_g = 0, best_ov = -1;
                    // Test 12 random + identity auts (or all 84 every few blocks) for speed!
                    int n_try = ((rank & 3) == 0) ? 84 : 16;
                    for (int ti = 0; ti < n_try; ++ti) {
                        int g = (n_try == 84) ? ti : (int)(hrng_next(hrng) % 84);
                        int ov = 0;
                        for (int o : B_raw) {
                            int og = canon_orb[apply_aut84(rep_x[o], g)];
                            if (og >= 0 && ((A_bits[og >> 6] >> (og & 63)) & 1ULL)) ov++;
                        }
                        if (ov > best_ov) { best_ov = ov; best_g = g; }
                    }
                    for (size_t i = 0; i < B_raw.size(); ++i) B_al[i] = canon_orb[apply_aut84(rep_x[B_raw[i]], best_g)];
                } else {
                    B_al = B_raw;
                }

                // Crossover: take all common orbits + randomized weighted greedy from symmetric difference (A XOR B_al)!
                mark_epoch++;
                std::vector<int> symdiff; symdiff.reserve(A.size() + B_al.size());
                for (int o : B_al) seen_mark[o] = mark_epoch;
                std::vector<int> common; common.reserve(A.size());
                for (int o : A) {
                    if (seen_mark[o] == mark_epoch) common.push_back(o);
                    else symdiff.push_back(o);
                }
                mark_epoch++;
                for (int o : A) seen_mark[o] = mark_epoch;
                for (int o : B_al) if (seen_mark[o] != mark_epoch) symdiff.push_back(o);

                // Shuffle symdiff, prefer wt==7
                for (size_t i = symdiff.size(); i > 1; --i) {
                    size_t j = hrng_next(hrng) % i;
                    std::swap(symdiff[i - 1], symdiff[j]);
                }
                // Drop 4..18 random common orbits to open fresh cavity
                int dk = 4 + (int)(hrng_next(hrng) % 15);
                for (int k = 0; k < dk && common.size() > 32; ++k) {
                    size_t p = hrng_next(hrng) % common.size();
                    common[p] = common.back(); common.pop_back();
                }

                mark_epoch++;
                for (int o : common) {
                    child.push_back(o);
                    seen_mark[o] = mark_epoch;
                    int c[7]; dec7(rep_x[o], c);
                    for (int k = 0; k < 2187; ++k) {
                        int tmp = k, y = 0;
                        for (int i = 0; i < 7; ++i) { int nc = (c[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; y = y * 7 + nc; }
                        int nb = canon_orb[y];
                        if (nb >= 0) seen_mark[nb] = mark_epoch;
                    }
                }
                for (int o : symdiff) {
                    if (seen_mark[o] == mark_epoch) continue;
                    child.push_back(o);
                    seen_mark[o] = mark_epoch;
                    int c[7]; dec7(rep_x[o], c);
                    for (int k = 0; k < 2187; ++k) {
                        int tmp = k, y = 0;
                        for (int i = 0; i < 7; ++i) { int nc = (c[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; y = y * 7 + nc; }
                        int nb = canon_orb[y];
                        if (nb >= 0) seen_mark[nb] = mark_epoch;
                    }
                }
            } else {
                // Perturbed elite or cold restart
                if (!elite_pool.empty() && (hrng_next(hrng) & 1)) {
                    child = elite_pool[hrng_next(hrng) % elite_pool.size()];
                    int dk = 15 + (int)(hrng_next(hrng) % 45);
                    for (int k = 0; k < dk && child.size() > 32; ++k) {
                        size_t p = hrng_next(hrng) % child.size();
                        child[p] = child.back(); child.pop_back();
                    }
                } else {
                    mark_epoch++;
                    for (int t = 0; t < 20000 && (int)child.size() < MAX_SLIST - 4; ++t) {
                        int o = active_list[hrng_next(hrng) % active_list.size()];
                        if (seen_mark[o] == mark_epoch) continue;
                        child.push_back(o);
                        seen_mark[o] = mark_epoch;
                        int c[7]; dec7(rep_x[o], c);
                        for (int k = 0; k < 2187; ++k) {
                            int tmp = k, y = 0;
                            for (int i = 0; i < 7; ++i) { int nc = (c[i] + (tmp % 3) - 1 + 7) % 7; tmp /= 3; y = y * 7 + nc; }
                            int nb = canon_orb[y];
                            if (nb >= 0) seen_mark[nb] = mark_epoch;
                        }
                    }
                }
            }
            h_build_state(child, N_orb, canon_orb, rep_x, wt, masked,
                          &h_st[(size_t)b * N_orb], &h_tb[(size_t)b * N_orb],
                          &h_slist[(size_t)b * MAX_SLIST], h_sz[b], h_cur_W[b], seen_mark, mark_epoch);
            h_best_W[b] = h_cur_W[b];
            h_best_sz[b] = h_sz[b];
            for (int i = 0; i < h_sz[b]; ++i) h_best_verts[(size_t)b * MAX_SLIST + i] = h_slist[(size_t)b * MAX_SLIST + i];
            CHECK_CUDA(cudaMemcpy(d_st + (size_t)b * N_orb, &h_st[(size_t)b * N_orb], (size_t)N_orb * sizeof(uint16_t), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_tb + (size_t)b * N_orb, &h_tb[(size_t)b * N_orb], (size_t)N_orb * sizeof(uint8_t), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_slist + (size_t)b * MAX_SLIST, &h_slist[(size_t)b * MAX_SLIST], MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_sz + b, &h_sz[b], sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_cur_W + b, &h_cur_W[b], sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_best_W + b, &h_best_W[b], sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_best_sz + b, &h_best_sz[b], sizeof(int), cudaMemcpyHostToDevice));
            CHECK_CUDA(cudaMemcpy(d_best_verts + (size_t)b * MAX_SLIST, &h_best_verts[(size_t)b * MAX_SLIST], MAX_SLIST * sizeof(int), cudaMemcpyHostToDevice));
        }
    }

    int lifted_n = 0;
    int conf = h_verify_full_torus(global_best_S, rep_x, wt, masked, lifted_n);
    printf("[DONE] C_7^7/Z_7 active=%d FINAL best_W=%d orbs=%zu lifted=%d (%d conflicts verified)\n",
           active_orbs, global_best_W, global_best_S.size(), lifted_n, conf);
    fflush(stdout);

    if (!out_prefix.empty() && conf == 0) {
        // 1. Save compact .json with orbit reps & weights
        std::ofstream fj(out_prefix + ".json");
        fj << "{\n  \"N_orb\": " << N_orb << ",\n  \"active_orbs\": " << active_orbs
           << ",\n  \"total_weight\": " << global_best_W
           << ",\n  \"n_orbs\": " << global_best_S.size()
           << ",\n  \"lifted_size\": " << lifted_n
           << ",\n  \"verified_conflicts\": " << conf << ",\n  \"orb_ids\": [";
        for (size_t i = 0; i < global_best_S.size(); ++i) fj << (i ? "," : "") << global_best_S[i];
        fj << "],\n  \"weights\": [";
        for (size_t i = 0; i < global_best_S.size(); ++i) fj << (i ? "," : "") << (int)wt[global_best_S[i]];
        fj << "],\n  \"rep_x\": [";
        for (size_t i = 0; i < global_best_S.size(); ++i) {
            int c[7]; dec7(rep_x[global_best_S[i]], c);
            fj << (i ? "," : "") << "[" << c[0] << "," << c[1] << "," << c[2] << "," << c[3] << "," << c[4] << "," << c[5] << "," << c[6] << "]";
        }
        fj << "]\n}\n";

        // 2. Save lifted full-torus .txt witness directly in Z_7^7!
        std::ofstream ft(out_prefix + ".txt");
        for (int o : global_best_S) {
            int c[7]; dec7(rep_x[o], c);
            int lim = (wt[o] == 1) ? 1 : 7;
            for (int s = 0; s < lim; ++s) {
                for (int i = 0; i < 7; ++i) ft << (i ? " " : "") << c[(i + s) % 7];
                ft << "\n";
            }
        }
    }

    cudaFree(d_canon_orb); cudaFree(d_rep_x); cudaFree(d_wt);
    cudaFree(d_st); cudaFree(d_tb); cudaFree(d_slist);
    cudaFree(d_sz); cudaFree(d_cur_W); cudaFree(d_best_W); cudaFree(d_best_sz); cudaFree(d_best_verts); cudaFree(d_rng);
    return (conf == 0) ? 0 : 2;
}
