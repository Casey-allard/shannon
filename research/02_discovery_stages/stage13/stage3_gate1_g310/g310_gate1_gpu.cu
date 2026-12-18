#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cuda_runtime.h>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr int N_COSETS = 823543; // 7^7
static constexpr int W_WORDS  = 12868;  // ceil(823543 / 64)
static constexpr int MAX_SOL  = 512;
static constexpr int SLOT_W   = 8;      // 512 / 64
static constexpr int BLOCK_TH = 256;
static constexpr int MAX_BUF  = 512;
static constexpr int ONE_BUF  = 1536;

struct CayleyGPU {
    const uint64_t* s_bad_bits;    // [W_WORDS] (includes 0)
    const uint32_t* sbad_packed;   // [n_sbad] nibbles d0..d6
    const int*      res_off;       // [8] bucket offsets in sbad_packed by k_sl.d
    const uint32_t* coord_packed;  // [N_COSETS] nibbles c0..c6 | (res << 28)
    const uint64_t* domA_mask;     // [W_WORDS]
    int n_sbad;
};

struct ReplicaMem {
    uint32_t* state;      // [R * N_COSETS]: (tight << 16) | bxor
    uint64_t* free_mask;  // [R * W_WORDS]
    uint64_t* one_mask;   // [R * W_WORDS]
    uint64_t* sol_mask;   // [R * W_WORDS]
    uint64_t* slot_used;  // [R * SLOT_W]
    int32_t*  slot_v;     // [R * MAX_SOL]
    int32_t*  best_sol;   // [R * MAX_SOL]
    int32_t*  best_len;   // [R]
    int32_t*  cur_len;    // [R]
    int32_t*  cur_edges;  // [R]
    uint64_t* rng_state;  // [R]
    uint64_t* moves_cnt;  // [R]
};

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

__device__ __forceinline__ uint64_t xorshift64(uint64_t& x) {
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    return x * 0x2545F4914F6CDD1DULL;
}

__device__ __forceinline__ int sub_pack_to_id(uint32_t cu, uint32_t cd) {
    int v0 = (int)(cu & 7u)        - (int)(cd & 7u);        if (v0 < 0) v0 += 7;
    int v1 = (int)((cu >> 4) & 7u) - (int)((cd >> 4) & 7u); if (v1 < 0) v1 += 7;
    int v2 = (int)((cu >> 8) & 7u) - (int)((cd >> 8) & 7u); if (v2 < 0) v2 += 7;
    int v3 = (int)((cu >> 12)& 7u) - (int)((cd >> 12)& 7u); if (v3 < 0) v3 += 7;
    int v4 = (int)((cu >> 16)& 7u) - (int)((cd >> 16)& 7u); if (v4 < 0) v4 += 7;
    int v5 = (int)((cu >> 20)& 7u) - (int)((cd >> 20)& 7u); if (v5 < 0) v5 += 7;
    int v6 = (int)((cu >> 24)& 7u) - (int)((cd >> 24)& 7u); if (v6 < 0) v6 += 7;
    return (((((v0 * 7 + v1) * 7 + v2) * 7 + v3) * 7 + v4) * 7 + v5) * 7 + v6;
}

__device__ __forceinline__ bool is_adj_packed(uint32_t cu, uint32_t cv, const uint64_t* __restrict__ s_bad_bits) {
    int id = sub_pack_to_id(cu, cv);
    return (s_bad_bits[id >> 6] >> (id & 63)) & 1ULL;
}

__device__ void dev_add_v(
    int u, int& sol_len, int& cur_edges,
    uint32_t* __restrict__ state,
    uint64_t* __restrict__ free_mask,
    uint64_t* __restrict__ one_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_v,
    const CayleyGPU& cg,
    bool domainA_only
) {
    __shared__ int s_sid;
    __shared__ uint32_t s_cu;
    __shared__ int s_buckets[3][2];
    __shared__ int s_nb;

    __syncthreads();
    if (threadIdx.x == 0) {
        int sid = -1;
        for (int w = 0; w < SLOT_W; ++w) {
            uint64_t inv = ~slot_used[w];
            if (inv) {
                sid = (w << 6) + __ffsll((long long)inv) - 1;
                slot_used[w] |= (1ULL << (sid & 63));
                break;
            }
        }
        s_sid = sid;
        if (sid >= 0) {
            slot_v[sid] = u;
            sol_len++;
            uint32_t su = state[u];
            uint32_t tu = su >> 16;
            cur_edges += (int)tu;
            sol_mask[u >> 6] |= (1ULL << (u & 63));
            if (tu == 0) free_mask[u >> 6] &= ~(1ULL << (u & 63));
            else if (tu == 1) one_mask[u >> 6] &= ~(1ULL << (u & 63));
            uint32_t cu = cg.coord_packed[u];
            s_cu = cu;
            if (domainA_only) {
                int ru = (int)(cu >> 28);
                int r1 = (ru + 6) % 7;
                int r2 = (ru + 5) % 7;
                int r3 = (ru + 4) % 7;
                s_buckets[0][0] = cg.res_off[r1]; s_buckets[0][1] = cg.res_off[r1 + 1];
                s_buckets[1][0] = cg.res_off[r2]; s_buckets[1][1] = cg.res_off[r2 + 1];
                s_buckets[2][0] = cg.res_off[r3]; s_buckets[2][1] = cg.res_off[r3 + 1];
                s_nb = 3;
            } else {
                s_buckets[0][0] = 0; s_buckets[0][1] = cg.n_sbad;
                s_nb = 1;
            }
        }
    }
    __syncthreads();
    int sid = s_sid;
    if (sid < 0) return;

    uint32_t cu = s_cu;
    int nb = s_nb;
    for (int b = 0; b < nb; ++b) {
        int beg = s_buckets[b][0];
        int end = s_buckets[b][1];
        for (int idx = beg + (int)threadIdx.x; idx < end; idx += BLOCK_TH) {
            uint32_t cd = cg.sbad_packed[idx];
            int v = sub_pack_to_id(cu, cd);
            uint32_t sv = state[v];
            uint32_t old_t = sv >> 16;
            state[v] = (sv + 0x00010000u) ^ (uint32_t)sid;
            if (!((sol_mask[v >> 6] >> (v & 63)) & 1ULL)) {
                uint64_t bit = 1ULL << (v & 63);
                int w = v >> 6;
                if (old_t == 0) {
                    atomicAnd((unsigned long long*)&free_mask[w], ~bit);
                    atomicOr((unsigned long long*)&one_mask[w], bit);
                } else if (old_t == 1) {
                    atomicAnd((unsigned long long*)&one_mask[w], ~bit);
                }
            }
        }
    }
    __syncthreads();
}

__device__ void dev_rem_sid(
    int sid, int& sol_len, int& cur_edges,
    uint32_t* __restrict__ state,
    uint64_t* __restrict__ free_mask,
    uint64_t* __restrict__ one_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_v,
    const CayleyGPU& cg,
    bool domainA_only
) {
    __shared__ int s_u;
    __shared__ uint32_t s_cu;
    __shared__ int s_buckets[3][2];
    __shared__ int s_nb;

    __syncthreads();
    if (threadIdx.x == 0) {
        int u = slot_v[sid];
        s_u = u;
        if (u >= 0) {
            slot_used[sid >> 6] &= ~(1ULL << (sid & 63));
            slot_v[sid] = -1;
            sol_len--;
            uint32_t su = state[u];
            uint32_t tu = su >> 16;
            cur_edges -= (int)tu;
            sol_mask[u >> 6] &= ~(1ULL << (u & 63));
            if (tu == 0) free_mask[u >> 6] |= (1ULL << (u & 63));
            else if (tu == 1) one_mask[u >> 6] |= (1ULL << (u & 63));
            uint32_t cu = cg.coord_packed[u];
            s_cu = cu;
            if (domainA_only) {
                int ru = (int)(cu >> 28);
                int r1 = (ru + 6) % 7;
                int r2 = (ru + 5) % 7;
                int r3 = (ru + 4) % 7;
                s_buckets[0][0] = cg.res_off[r1]; s_buckets[0][1] = cg.res_off[r1 + 1];
                s_buckets[1][0] = cg.res_off[r2]; s_buckets[1][1] = cg.res_off[r2 + 1];
                s_buckets[2][0] = cg.res_off[r3]; s_buckets[2][1] = cg.res_off[r3 + 1];
                s_nb = 3;
            } else {
                s_buckets[0][0] = 0; s_buckets[0][1] = cg.n_sbad;
                s_nb = 1;
            }
        }
    }
    __syncthreads();
    if (s_u < 0) return;

    uint32_t cu = s_cu;
    int nb = s_nb;
    for (int b = 0; b < nb; ++b) {
        int beg = s_buckets[b][0];
        int end = s_buckets[b][1];
        for (int idx = beg + (int)threadIdx.x; idx < end; idx += BLOCK_TH) {
            uint32_t cd = cg.sbad_packed[idx];
            int v = sub_pack_to_id(cu, cd);
            uint32_t sv = state[v];
            uint32_t new_t = (sv >> 16) - 1u;
            state[v] = (sv - 0x00010000u) ^ (uint32_t)sid;
            if (!((sol_mask[v >> 6] >> (v & 63)) & 1ULL)) {
                uint64_t bit = 1ULL << (v & 63);
                int w = v >> 6;
                if (new_t == 0) {
                    atomicAnd((unsigned long long*)&one_mask[w], ~bit);
                    atomicOr((unsigned long long*)&free_mask[w], bit);
                } else if (new_t == 1) {
                    atomicOr((unsigned long long*)&one_mask[w], bit);
                }
            }
        }
    }
    __syncthreads();
}

// Fast 1-barrier collect from bitmask!
__device__ int collect_from_mask(
    const uint64_t* __restrict__ mask, int start_w,
    int* __restrict__ out_v, int max_out
) {
    __shared__ int s_cnt;
    if (threadIdx.x == 0) s_cnt = 0;
    __syncthreads();

    for (int i = (int)threadIdx.x; i < W_WORDS; i += BLOCK_TH) {
        if (s_cnt >= max_out) break;
        int w = start_w + i;
        if (w >= W_WORDS) w -= W_WORDS;
        uint64_t m = mask[w];
        while (m) {
            int b = __ffsll((long long)m) - 1;
            m &= m - 1;
            int pos = atomicAdd(&s_cnt, 1);
            if (pos < max_out) out_v[pos] = (w << 6) + b;
            else break;
        }
    }
    __syncthreads();
    return min(s_cnt, max_out);
}

// Fill maximal IS using min-external-degree greedy
__device__ void dev_fill_maximal(
    int& sol_len, int& cur_edges, uint64_t& rng, uint64_t& moves,
    uint32_t* __restrict__ state,
    uint64_t* __restrict__ free_mask,
    uint64_t* __restrict__ one_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_v,
    const CayleyGPU& cg,
    bool domainA_only,
    bool min_deg_bias
) {
    __shared__ int s_buf[MAX_BUF];
    __shared__ uint32_t s_cp[MAX_BUF];
    __shared__ int s_deg[64];
    __shared__ int s_pick;

    while (sol_len < MAX_SOL - 2) {
        int start_w = (int)(xorshift64(rng) % (uint64_t)W_WORDS);
        int cnt = collect_from_mask(free_mask, start_w, s_buf, MAX_BUF);
        if (cnt == 0) break;

        if (cnt == 1 || !min_deg_bias) {
            if (threadIdx.x == 0) {
                int idx = (cnt == 1) ? 0 : (int)(xorshift64(rng) % (uint64_t)cnt);
                s_pick = s_buf[idx];
            }
            __syncthreads();
        } else {
            for (int i = threadIdx.x; i < cnt; i += BLOCK_TH) s_cp[i] = cg.coord_packed[s_buf[i]];
            __syncthreads();
            int nc = min(cnt, 48);
            int nr = min(cnt, 256);
            if (threadIdx.x < nc) {
                uint32_t ci = s_cp[threadIdx.x];
                int d = 0;
                for (int j = 0; j < nr; ++j) {
                    if (is_adj_packed(ci, s_cp[j], cg.s_bad_bits)) d++;
                }
                s_deg[threadIdx.x] = d;
            }
            __syncthreads();
            if (threadIdx.x == 0) {
                int best_i = 0;
                int best_d = s_deg[0];
                for (int k = 1; k < nc; ++k) {
                    int dk = s_deg[k];
                    if (dk < best_d || (dk == best_d && (xorshift64(rng) & 3ULL) == 0)) {
                        best_d = dk; best_i = k;
                    }
                }
                s_pick = s_buf[best_i];
            }
            __syncthreads();
        }
        dev_add_v(s_pick, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
        if (threadIdx.x == 0) moves++;
    }
}

__device__ bool dev_try_one_two_swap(
    int& sol_len, int& cur_edges, uint64_t& rng, uint64_t& moves,
    uint32_t* __restrict__ state,
    uint64_t* __restrict__ free_mask,
    uint64_t* __restrict__ one_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_v,
    const CayleyGPU& cg,
    bool domainA_only
) {
    __shared__ int s_one_v[ONE_BUF];
    __shared__ uint32_t s_one_cp[ONE_BUF];
    __shared__ uint16_t s_one_sid[ONE_BUF];
    __shared__ int s_found;
    __shared__ int s_best_sid, s_best_va, s_best_vb;

    int start_w = (int)(xorshift64(rng) % (uint64_t)W_WORDS);
    int n1 = collect_from_mask(one_mask, start_w, s_one_v, ONE_BUF);
    if (n1 < 2) return false;

    for (int i = threadIdx.x; i < n1; i += BLOCK_TH) {
        int v = s_one_v[i];
        s_one_cp[i] = cg.coord_packed[v];
        s_one_sid[i] = (uint16_t)(state[v] & 0xFFFFu);
    }
    if (threadIdx.x == 0) s_found = 0;
    __syncthreads();

    for (int i = threadIdx.x; i < n1 && !s_found; i += BLOCK_TH) {
        uint16_t sid_i = s_one_sid[i];
        uint32_t ci = s_one_cp[i];
        for (int j = i + 1; j < n1; ++j) {
            if (s_one_sid[j] == sid_i) {
                if (!is_adj_packed(ci, s_one_cp[j], cg.s_bad_bits)) {
                    if (atomicCAS(&s_found, 0, 1) == 0) {
                        s_best_sid = (int)sid_i;
                        s_best_va = s_one_v[i];
                        s_best_vb = s_one_v[j];
                    }
                    break;
                }
            }
        }
    }
    __syncthreads();

    if (s_found) {
        dev_rem_sid(s_best_sid, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
        dev_add_v(s_best_va, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
        dev_add_v(s_best_vb, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
        if (threadIdx.x == 0) moves += 3;
        dev_fill_maximal(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only, true);
        return true;
    }
    return false;
}

__device__ void dev_save_best(
    int sol_len, int cur_edges,
    int& best_len, int32_t* __restrict__ best_sol,
    const uint64_t* __restrict__ slot_used, const int32_t* __restrict__ slot_v
) {
    if (cur_edges == 0 && sol_len > best_len) {
        if (threadIdx.x == 0) {
            int k = 0;
            for (int w = 0; w < SLOT_W; ++w) {
                uint64_t m = slot_used[w];
                while (m) {
                    int b = __ffsll((long long)m) - 1;
                    m &= m - 1;
                    best_sol[k++] = slot_v[(w << 6) + b];
                }
            }
            best_len = k;
        }
        __syncthreads();
    }
}

__device__ void dev_reset_to_sol(
    const int32_t* __restrict__ src_sol, int src_len,
    int& sol_len, int& cur_edges,
    uint32_t* __restrict__ state,
    uint64_t* __restrict__ free_mask,
    uint64_t* __restrict__ one_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_v,
    const CayleyGPU& cg,
    bool domainA_only
) {
    for (int i = threadIdx.x; i < N_COSETS; i += BLOCK_TH) state[i] = 0;
    for (int i = threadIdx.x; i < W_WORDS; i += BLOCK_TH) {
        free_mask[i] = domainA_only ? cg.domA_mask[i] : ((i < W_WORDS - 1) ? ~0ULL : ((1ULL << (N_COSETS & 63)) - 1ULL));
        one_mask[i] = 0ULL;
        sol_mask[i] = 0ULL;
    }
    for (int i = threadIdx.x; i < SLOT_W; i += BLOCK_TH) slot_used[i] = 0ULL;
    for (int i = threadIdx.x; i < MAX_SOL; i += BLOCK_TH) slot_v[i] = -1;
    if (threadIdx.x == 0) { sol_len = 0; cur_edges = 0; }
    __syncthreads();
    for (int i = 0; i < src_len; ++i) {
        dev_add_v(src_sol[i], sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
    }
}

__global__ void g310_search_kernel(
    ReplicaMem rm, CayleyGPU cg, bool domainA_only, int rounds_per_launch, int R
) {
    int rid = (int)blockIdx.x;
    if (rid >= R) return;

    uint32_t* state     = rm.state     + (size_t)rid * N_COSETS;
    uint64_t* free_mask = rm.free_mask + (size_t)rid * W_WORDS;
    uint64_t* one_mask  = rm.one_mask  + (size_t)rid * W_WORDS;
    uint64_t* sol_mask  = rm.sol_mask  + (size_t)rid * W_WORDS;
    uint64_t* slot_used = rm.slot_used + (size_t)rid * SLOT_W;
    int32_t*  slot_v    = rm.slot_v    + (size_t)rid * MAX_SOL;
    int32_t*  best_sol  = rm.best_sol  + (size_t)rid * MAX_SOL;

    __shared__ int sol_len, cur_edges, best_len;
    __shared__ uint64_t rng, moves;
    __shared__ int active_sids[MAX_SOL];
    __shared__ int s_one_v[256];
    __shared__ int s_cand_v, s_cand_sid;
    __shared__ int s_drop_sids[32];
    __shared__ int s_n_drop;
    __shared__ uint32_t s_probe_best[BLOCK_TH];
    __shared__ int s_probe_z[BLOCK_TH];

    if (threadIdx.x == 0) {
        sol_len = rm.cur_len[rid];
        cur_edges = rm.cur_edges[rid];
        best_len = rm.best_len[rid];
        rng = rm.rng_state[rid];
        moves = rm.moves_cnt[rid];
    }
    __syncthreads();

    if (cur_edges == 0) {
        dev_fill_maximal(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only, true);
        dev_save_best(sol_len, cur_edges, best_len, best_sol, slot_used, slot_v);
    }

    int mode = rid & 3;
    uint64_t trng = rng ^ (0x9e3779b97f4a7c15ULL * (uint64_t)(threadIdx.x + 1));

    for (int rnd = 0; rnd < rounds_per_launch; ++rnd) {
        // 1. Exhaustive (1, >=2) improving swaps
        bool hit12 = false;
        for (int s = 0; s < 12; ++s) {
            if (!dev_try_one_two_swap(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only))
                break;
            hit12 = true;
            dev_save_best(sol_len, cur_edges, best_len, best_sol, slot_used, slot_v);
        }

        // 1b. Exact (2, >=2) / (2, >=3) lookahead when (1,2) stalled!
        if (!hit12 && sol_len >= 4) {
            for (int t2 = 0; t2 < 2; ++t2) {
                if (threadIdx.x == 0) {
                    int n_act = 0;
                    for (int w = 0; w < SLOT_W; ++w) {
                        uint64_t m = slot_used[w];
                        while (m) {
                            int b = __ffsll((long long)m) - 1; m &= m - 1;
                            active_sids[n_act++] = (w << 6) + b;
                        }
                    }
                    s_cand_sid = active_sids[xorshift64(rng) % (uint64_t)n_act];
                }
                __syncthreads();
                int rem_u = slot_v[s_cand_sid];
                int before_len = sol_len;
                dev_rem_sid(s_cand_sid, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
                if (threadIdx.x == 0) moves++;
                if (dev_try_one_two_swap(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only)) {
                    dev_save_best(sol_len, cur_edges, best_len, best_sol, slot_used, slot_v);
                    if (sol_len >= before_len) break;
                } else {
                    dev_fill_maximal(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only, true);
                    if (sol_len < before_len && (state[rem_u] >> 16) == 0 && !((sol_mask[rem_u >> 6] >> (rem_u & 63)) & 1ULL)) {
                        dev_add_v(rem_u, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
                    }
                    dev_save_best(sol_len, cur_edges, best_len, best_sol, slot_used, slot_v);
                }
            }
        }

        // 2. (1, 1) plateau walk
        for (int p = 0; p < 12; ++p) {
            int start_w = (int)(xorshift64(rng) % (uint64_t)W_WORDS);
            int n1 = collect_from_mask(one_mask, start_w, s_one_v, 256);
            if (n1 == 0) break;
            if (threadIdx.x == 0) {
                int v = s_one_v[xorshift64(rng) % (uint64_t)n1];
                s_cand_v = v;
                s_cand_sid = (int)(state[v] & 0xFFFFu);
            }
            __syncthreads();
            dev_rem_sid(s_cand_sid, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
            dev_add_v(s_cand_v, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
            if (threadIdx.x == 0) moves += 2;
            dev_fill_maximal(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only, true);
            dev_save_best(sol_len, cur_edges, best_len, best_sol, slot_used, slot_v);
        }

        // 3. Parallel 2048-probe Push-and-Evict (find min-tightness non-sol z) OR Random/Clustered LNS!
        {
            uint32_t my_bt = 999999u;
            int my_bz = -1;
            for (int pr = 0; pr < 8; ++pr) {
                int z = (int)(xorshift64(trng) % (uint64_t)N_COSETS);
                if (domainA_only && !((cg.domA_mask[z >> 6] >> (z & 63)) & 1ULL)) continue;
                if ((sol_mask[z >> 6] >> (z & 63)) & 1ULL) continue;
                uint32_t tz = state[z] >> 16;
                if (tz > 0 && tz < my_bt) { my_bt = tz; my_bz = z; }
            }
            s_probe_best[threadIdx.x] = my_bt;
            s_probe_z[threadIdx.x] = my_bz;
            __syncthreads();
        }

        if (threadIdx.x == 0) {
            int best_z = -1;
            uint32_t best_tz = 999999u;
            for (int t = 0; t < BLOCK_TH; ++t) {
                if (s_probe_best[t] < best_tz || (s_probe_best[t] == best_tz && (xorshift64(rng) & 3ULL) == 0)) {
                    best_tz = s_probe_best[t];
                    best_z = s_probe_z[t];
                }
            }
            int n_act = 0;
            for (int w = 0; w < SLOT_W; ++w) {
                uint64_t m = slot_used[w];
                while (m) {
                    int b = __ffsll((long long)m) - 1;
                    m &= m - 1;
                    active_sids[n_act++] = (w << 6) + b;
                }
            }
            s_n_drop = 0;
            s_cand_v = -1;
            if (n_act > 4) {
                if (mode == 0 && (rnd & 1) == 0) {
                    // Small random 2..5 drop
                    int kd = min(n_act, 2 + (int)(xorshift64(rng) % 4ULL));
                    for (int i = 0; i < kd; ++i) {
                        int pick = (int)(xorshift64(rng) % (uint64_t)(n_act - i));
                        s_drop_sids[i] = active_sids[pick];
                        active_sids[pick] = active_sids[n_act - 1 - i];
                    }
                    s_n_drop = kd;
                } else if (best_z >= 0 && best_tz <= 24) {
                    // Push best_z (tight <= 24, often 2..6!) & evict all blockers
                    uint32_t cz = cg.coord_packed[best_z];
                    int kd = 0;
                    for (int i = 0; i < n_act && kd < 26; ++i) {
                        int sid = active_sids[i];
                        if (is_adj_packed(cz, cg.coord_packed[slot_v[sid]], cg.s_bad_bits)) {
                            s_drop_sids[kd++] = sid;
                        }
                    }
                    s_n_drop = kd;
                    s_cand_v = best_z;
                } else {
                    int kd = min(n_act, 4 + (int)(xorshift64(rng) % 9ULL));
                    for (int i = 0; i < kd; ++i) {
                        int pick = (int)(xorshift64(rng) % (uint64_t)(n_act - i));
                        s_drop_sids[i] = active_sids[pick];
                        active_sids[pick] = active_sids[n_act - 1 - i];
                    }
                    s_n_drop = kd;
                }
            }
        }
        __syncthreads();

        int prev_len = sol_len;
        int n_drop = s_n_drop;
        for (int i = 0; i < n_drop; ++i) {
            dev_rem_sid(s_drop_sids[i], sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
            if (threadIdx.x == 0) moves++;
        }
        if (s_cand_v >= 0 && (state[s_cand_v] >> 16) == 0 && !((sol_mask[s_cand_v >> 6] >> (s_cand_v & 63)) & 1ULL)) {
            dev_add_v(s_cand_v, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
            if (threadIdx.x == 0) moves++;
        }
        dev_fill_maximal(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only, true);
        dev_save_best(sol_len, cur_edges, best_len, best_sol, slot_used, slot_v);

        int slack = (mode == 3) ? 16 : ((mode == 2) ? 10 : ((mode == 1) ? 6 : 4));
        if (sol_len < best_len - slack || (rnd & 127) == 127) {
            if (sol_len < prev_len - 2 || (rnd & 127) == 127) {
                dev_reset_to_sol(best_sol, best_len, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
            }
        }
    }

    if (threadIdx.x == 0) {
        rm.cur_len[rid] = sol_len;
        rm.cur_edges[rid] = cur_edges;
        rm.best_len[rid] = best_len;
        rm.rng_state[rid] = rng;
        rm.moves_cnt[rid] = moves;
    }
}

__global__ void g310_init_kernel(
    ReplicaMem rm, CayleyGPU cg, bool domainA_only,
    const int32_t* seed_sols, const int32_t* seed_lens, int R, int seed_offset
) {
    int rid = (int)blockIdx.x;
    if (rid >= R) return;
    uint32_t* state     = rm.state     + (size_t)rid * N_COSETS;
    uint64_t* free_mask = rm.free_mask + (size_t)rid * W_WORDS;
    uint64_t* one_mask  = rm.one_mask  + (size_t)rid * W_WORDS;
    uint64_t* sol_mask  = rm.sol_mask  + (size_t)rid * W_WORDS;
    uint64_t* slot_used = rm.slot_used + (size_t)rid * SLOT_W;
    int32_t*  slot_v    = rm.slot_v    + (size_t)rid * MAX_SOL;
    int32_t*  best_sol  = rm.best_sol  + (size_t)rid * MAX_SOL;

    __shared__ int sol_len, cur_edges;
    __shared__ uint64_t rng, moves;
    if (threadIdx.x == 0) {
        rng = 0x9e3779b97f4a7c15ULL * (uint64_t)(rid + seed_offset) ^ 0xBF58476D1CE4E5B9ULL;
        moves = 0;
    }
    int slen = seed_lens ? seed_lens[rid] : 0;
    const int32_t* sptr = seed_sols ? (seed_sols + (size_t)rid * MAX_SOL) : nullptr;
    dev_reset_to_sol(sptr, slen, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
    dev_fill_maximal(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only, true);
    if (threadIdx.x == 0) {
        for (int w = 0, k = 0; w < SLOT_W; ++w) {
            uint64_t m = slot_used[w];
            while (m) {
                int b = __ffsll((long long)m) - 1;
                m &= m - 1;
                best_sol[k++] = slot_v[(w << 6) + b];
            }
        }
        rm.cur_len[rid] = sol_len;
        rm.cur_edges[rid] = cur_edges;
        rm.best_len[rid] = sol_len;
        rm.rng_state[rid] = rng;
        rm.moves_cnt[rid] = moves;
    }
}

// Reset selected lagging replicas to perturbed elite solution
__global__ void g310_migrate_kernel(
    ReplicaMem rm, CayleyGPU cg, bool domainA_only,
    const int32_t* mig_flag, const int32_t* seed_sols, const int32_t* seed_lens, int R
) {
    int rid = (int)blockIdx.x;
    if (rid >= R || !mig_flag[rid]) return;
    uint32_t* state     = rm.state     + (size_t)rid * N_COSETS;
    uint64_t* free_mask = rm.free_mask + (size_t)rid * W_WORDS;
    uint64_t* one_mask  = rm.one_mask  + (size_t)rid * W_WORDS;
    uint64_t* sol_mask  = rm.sol_mask  + (size_t)rid * W_WORDS;
    uint64_t* slot_used = rm.slot_used + (size_t)rid * SLOT_W;
    int32_t*  slot_v    = rm.slot_v    + (size_t)rid * MAX_SOL;
    int32_t*  best_sol  = rm.best_sol  + (size_t)rid * MAX_SOL;

    __shared__ int sol_len, cur_edges;
    __shared__ uint64_t rng, moves;
    __shared__ int s_drop[16];
    if (threadIdx.x == 0) {
        rng = rm.rng_state[rid];
        moves = rm.moves_cnt[rid];
    }
    int slen = seed_lens[rid];
    dev_reset_to_sol(seed_sols + (size_t)rid * MAX_SOL, slen, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
    // Drop 6..12 random vertices to diversify immediately
    int kd = 0;
    if (threadIdx.x == 0 && sol_len > 20) {
        kd = 6 + (int)(xorshift64(rng) % 7ULL);
        for (int i = 0; i < kd; ++i) s_drop[i] = (int)(xorshift64(rng) % (uint64_t)sol_len);
    }
    __shared__ int s_kd;
    if (threadIdx.x == 0) s_kd = kd;
    __syncthreads();
    for (int i = 0; i < s_kd; ++i) {
        int sid = s_drop[i];
        if ((slot_used[sid >> 6] >> (sid & 63)) & 1ULL)
            dev_rem_sid(sid, sol_len, cur_edges, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only);
    }
    dev_fill_maximal(sol_len, cur_edges, rng, moves, state, free_mask, one_mask, sol_mask, slot_used, slot_v, cg, domainA_only, true);
    if (threadIdx.x == 0) {
        if (sol_len > rm.best_len[rid]) {
            for (int w = 0, k = 0; w < SLOT_W; ++w) {
                uint64_t m = slot_used[w];
                while (m) {
                    int b = __ffsll((long long)m) - 1;
                    m &= m - 1;
                    best_sol[k++] = slot_v[(w << 6) + b];
                }
            }
            rm.best_len[rid] = sol_len;
        }
        rm.cur_len[rid] = sol_len;
        rm.cur_edges[rid] = cur_edges;
        rm.rng_state[rid] = rng;
        rm.moves_cnt[rid] = moves;
    }
}

static void build_host_tables(
    std::vector<uint64_t>& h_s_bad_bits,
    std::vector<uint32_t>& h_sbad_packed,
    std::vector<int>&      h_res_off,
    std::vector<uint32_t>& h_coord_packed,
    std::vector<uint64_t>& h_domA_mask
) {
    const int R[3][10] = {
        {1,0,0, 6,1,4,0,2,4,5},
        {0,1,0, 1,2,6,3,2,3,4},
        {0,0,1, 0,4,5,6,2,2,0}
    };
    const int k_sl[7] = {0, 0, 5, 4, 0, 0, 0};

    std::vector<uint8_t> is_sbad(N_COSETS, 0);
    int e[10];
    for (int m = 0; m < 59049; ++m) {
        int t = m;
        for (int j = 0; j < 10; ++j) {
            int r = t % 3; t /= 3;
            e[j] = (r == 0) ? 0 : (r == 1 ? 1 : 6);
        }
        int u0 = (7 - e[0]) % 7, u1 = (7 - e[1]) % 7, u2 = (7 - e[2]) % 7;
        int id = 0;
        for (int j = 0; j < 7; ++j) {
            int cj = (u0 * R[0][3 + j] + u1 * R[1][3 + j] + u2 * R[2][3 + j] + e[3 + j]) % 7;
            id = id * 7 + cj;
        }
        is_sbad[id] = 1;
    }

    h_s_bad_bits.assign(W_WORDS, 0ULL);
    std::vector<uint32_t> buckets[7];
    for (int id = 0; id < N_COSETS; ++id) {
        if (is_sbad[id]) {
            h_s_bad_bits[id >> 6] |= (1ULL << (id & 63));
            if (id != 0) {
                int tmp = id;
                int c[7];
                for (int j = 6; j >= 0; --j) { c[j] = tmp % 7; tmp /= 7; }
                uint32_t pk = 0;
                int res = 0;
                for (int j = 0; j < 7; ++j) {
                    pk |= ((uint32_t)c[j] << (4 * j));
                    res += c[j] * k_sl[j];
                }
                res %= 7;
                buckets[res].push_back(pk);
            }
        }
    }

    h_res_off.assign(8, 0);
    h_sbad_packed.clear();
    for (int r = 0; r < 7; ++r) {
        h_res_off[r] = (int)h_sbad_packed.size();
        h_sbad_packed.insert(h_sbad_packed.end(), buckets[r].begin(), buckets[r].end());
    }
    h_res_off[7] = (int)h_sbad_packed.size();

    h_coord_packed.assign(N_COSETS, 0u);
    h_domA_mask.assign(W_WORDS, 0ULL);
    for (int id = 0; id < N_COSETS; ++id) {
        int tmp = id;
        int c[7];
        for (int j = 6; j >= 0; --j) { c[j] = tmp % 7; tmp /= 7; }
        uint32_t pk = 0;
        int res = 0;
        for (int j = 0; j < 7; ++j) {
            pk |= ((uint32_t)c[j] << (4 * j));
            res += c[j] * k_sl[j];
        }
        res %= 7;
        pk |= ((uint32_t)res << 28);
        h_coord_packed[id] = pk;
        if (res == 1 || res == 2 || res == 3) {
            h_domA_mask[id >> 6] |= (1ULL << (id & 63));
        }
    }
}

static bool verify_indep(const std::vector<int>& sol, const std::vector<uint64_t>& s_bad_bits, const std::vector<uint32_t>& coord_packed) {
    for (size_t i = 0; i < sol.size(); ++i) {
        uint32_t ci = coord_packed[sol[i]];
        for (size_t j = i + 1; j < sol.size(); ++j) {
            uint32_t cj = coord_packed[sol[j]];
            int id = 0;
            for (int k = 0; k < 7; ++k) {
                int dk = (int)((ci >> (4 * k)) & 7u) - (int)((cj >> (4 * k)) & 7u);
                if (dk < 0) dk += 7;
                id = id * 7 + dk;
            }
            if ((s_bad_bits[id >> 6] >> (id & 63)) & 1ULL) return false;
        }
    }
    return true;
}

static void save_sol_txt(const std::string& path, const std::vector<int>& sol) {
    std::ofstream out(path);
    for (int id : sol) out << id << "\n";
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    double secA = (argc > 1) ? std::atof(argv[1]) : 105.0;
    double secB = (argc > 2) ? std::atof(argv[2]) : 105.0;
    int R       = (argc > 3) ? std::atoi(argv[3]) : 128;
    std::string out_dir = (argc > 4) ? argv[4] : "/home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310";

    auto t_start = std::chrono::steady_clock::now();
    std::vector<uint64_t> h_s_bad_bits, h_domA_mask;
    std::vector<uint32_t> h_sbad_packed, h_coord_packed;
    std::vector<int> h_res_off;
    build_host_tables(h_s_bad_bits, h_sbad_packed, h_res_off, h_coord_packed, h_domA_mask);
    int n_sbad = (int)h_sbad_packed.size();
    printf("[HOST] Built Cayley tables: N=%d, |S_bad_nz|=%d\n", N_COSETS, n_sbad);

    uint64_t *d_s_bad_bits, *d_domA_mask;
    uint32_t *d_sbad_packed, *d_coord_packed;
    int *d_res_off;
    CUDA_CHECK(cudaMalloc(&d_s_bad_bits,   W_WORDS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_domA_mask,    W_WORDS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&d_sbad_packed,  n_sbad  * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&d_coord_packed, N_COSETS * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&d_res_off,      8 * sizeof(int)));
    CUDA_CHECK(cudaMemcpy(d_s_bad_bits,   h_s_bad_bits.data(),   W_WORDS * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_domA_mask,    h_domA_mask.data(),    W_WORDS * sizeof(uint64_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_sbad_packed,  h_sbad_packed.data(),  n_sbad  * sizeof(uint32_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_coord_packed, h_coord_packed.data(), N_COSETS * sizeof(uint32_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_res_off,      h_res_off.data(),      8 * sizeof(int), cudaMemcpyHostToDevice));

    CayleyGPU cg{d_s_bad_bits, d_sbad_packed, d_res_off, d_coord_packed, d_domA_mask, n_sbad};

    ReplicaMem rm{};
    CUDA_CHECK(cudaMalloc(&rm.state,     (size_t)R * N_COSETS * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&rm.free_mask, (size_t)R * W_WORDS  * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.one_mask,  (size_t)R * W_WORDS  * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.sol_mask,  (size_t)R * W_WORDS  * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.slot_used, (size_t)R * SLOT_W   * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.slot_v,    (size_t)R * MAX_SOL  * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.best_sol,  (size_t)R * MAX_SOL  * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.best_len,  (size_t)R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.cur_len,   (size_t)R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.cur_edges, (size_t)R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.rng_state, (size_t)R * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.moves_cnt, (size_t)R * sizeof(uint64_t)));

    int32_t *d_seed_sols, *d_seed_lens, *d_mig_flag;
    CUDA_CHECK(cudaMalloc(&d_seed_sols, (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&d_seed_lens, (size_t)R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&d_mig_flag,  (size_t)R * sizeof(int32_t)));

    std::vector<int32_t> h_best_len(R), h_best_sol(R * MAX_SOL), h_seed_sols(R * MAX_SOL, 0), h_seed_lens(R, 0), h_mig_flag(R, 0);
    std::vector<uint64_t> h_moves(R);

    auto run_domain = [&](bool domainA_only, double sec_lim, int& global_best, std::vector<int>& global_best_sol, uint64_t& out_moves, const char* tag) {
        auto t0 = std::chrono::steady_clock::now();
        int chunk = 20;
        int iter = 0;
        double last_log = 0.0, last_mig = 0.0;
        while (true) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el >= sec_lim) break;
            g310_search_kernel<<<R, BLOCK_TH>>>(rm, cg, domainA_only, chunk, R);
            CUDA_CHECK(cudaDeviceSynchronize());
            iter += chunk;
            CUDA_CHECK(cudaMemcpy(h_best_len.data(), rm.best_len, R * sizeof(int32_t), cudaMemcpyDeviceToHost));
            int cur_top = 0, top_rid = 0;
            for (int r = 0; r < R; ++r) if (h_best_len[r] > cur_top) { cur_top = h_best_len[r]; top_rid = r; }
            el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            bool do_mig = (el - last_mig >= 15.0 && el + 8.0 < sec_lim);
            if (cur_top > global_best || el - last_log >= 15.0 || do_mig) {
                CUDA_CHECK(cudaMemcpy(h_best_sol.data(), rm.best_sol, (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyDeviceToHost));
                if (cur_top > global_best) {
                    global_best = cur_top;
                    global_best_sol.assign(h_best_sol.begin() + top_rid * MAX_SOL, h_best_sol.begin() + top_rid * MAX_SOL + global_best);
                    if (!verify_indep(global_best_sol, h_s_bad_bits, h_coord_packed)) {
                        fprintf(stderr, "FATAL: %s verification failed!\n", tag); exit(2);
                    }
                }
                if (do_mig) {
                    std::vector<int> ord(R); std::iota(ord.begin(), ord.end(), 0);
                    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_best_len[a] > h_best_len[b]; });
                    std::fill(h_mig_flag.begin(), h_mig_flag.end(), 0);
                    int n_mig = R / 4; // migrate bottom 25% replicas to top 8 elite solutions
                    for (int k = 0; k < n_mig; ++k) {
                        int dst = ord[R - 1 - k];
                        int src = ord[k % 8];
                        h_mig_flag[dst] = 1;
                        int sl = h_best_len[src];
                        h_seed_lens[dst] = sl;
                        std::copy_n(h_best_sol.begin() + src * MAX_SOL, sl, h_seed_sols.begin() + dst * MAX_SOL);
                    }
                    CUDA_CHECK(cudaMemcpy(d_mig_flag, h_mig_flag.data(), R * sizeof(int32_t), cudaMemcpyHostToDevice));
                    CUDA_CHECK(cudaMemcpy(d_seed_lens, h_seed_lens.data(), R * sizeof(int32_t), cudaMemcpyHostToDevice));
                    CUDA_CHECK(cudaMemcpy(d_seed_sols, h_seed_sols.data(), (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyHostToDevice));
                    g310_migrate_kernel<<<R, BLOCK_TH>>>(rm, cg, domainA_only, d_mig_flag, d_seed_sols, d_seed_lens, R);
                    CUDA_CHECK(cudaDeviceSynchronize());
                    last_mig = el;
                }
                CUDA_CHECK(cudaMemcpy(h_moves.data(), rm.moves_cnt, R * sizeof(uint64_t), cudaMemcpyDeviceToHost));
                uint64_t tot_m = std::accumulate(h_moves.begin(), h_moves.end(), 0ULL);
                if (el - last_log >= 15.0 || cur_top == global_best) {
                    printf("[%s t=%.1fs] rounds=%d best_K=%d (M=%d) tot_moves=%llu\n",
                           tag, el, iter, global_best, global_best * 343, (unsigned long long)tot_m);
                    last_log = el;
                }
            }
        }
        CUDA_CHECK(cudaMemcpy(h_moves.data(), rm.moves_cnt, R * sizeof(uint64_t), cudaMemcpyDeviceToHost));
        out_moves = std::accumulate(h_moves.begin(), h_moves.end(), 0ULL);
    };

    // ================= PHASE 1: DOMAIN A =================
    printf("[GPU-DOMA] Launching R=%d replicas for %.1fs on Domain A (352,947 cosets)...\n", R, secA);
    g310_init_kernel<<<R, BLOCK_TH>>>(rm, cg, true, nullptr, nullptr, R, 17);
    CUDA_CHECK(cudaDeviceSynchronize());
    int best_A = 0; std::vector<int> best_A_sol; uint64_t movesA = 0;
    run_domain(true, secA, best_A, best_A_sol, movesA, "GPU-DOMA");
    save_sol_txt(out_dir + "/domA_best_cosets.txt", best_A_sol);

    // Seed top 50% of Domain B from Domain A elite, 50% cold!
    CUDA_CHECK(cudaMemcpy(h_best_sol.data(), rm.best_sol, (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_len.data(), rm.best_len, R * sizeof(int32_t), cudaMemcpyDeviceToHost));
    std::vector<int> ordA(R); std::iota(ordA.begin(), ordA.end(), 0);
    std::sort(ordA.begin(), ordA.end(), [&](int a, int b) { return h_best_len[a] > h_best_len[b]; });
    std::fill(h_seed_lens.begin(), h_seed_lens.end(), 0);
    int n_seeded = R / 2;
    for (int r = 0; r < n_seeded; ++r) {
        int src = ordA[r % std::min(R, 16)];
        int sl = h_best_len[src];
        h_seed_lens[r] = sl;
        std::copy_n(h_best_sol.begin() + src * MAX_SOL, sl, h_seed_sols.begin() + r * MAX_SOL);
    }
    CUDA_CHECK(cudaMemcpy(d_seed_sols, h_seed_sols.data(), (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_seed_lens, h_seed_lens.data(), (size_t)R * sizeof(int32_t), cudaMemcpyHostToDevice));

    // ================= PHASE 2: DOMAIN B =================
    printf("[GPU-DOMB] Launching R=%d replicas (%d seeded from DomA, %d cold) for %.1fs on Domain B (823,543 cosets)...\n",
           R, n_seeded, R - n_seeded, secB);
    g310_init_kernel<<<R, BLOCK_TH>>>(rm, cg, false, d_seed_sols, d_seed_lens, R, 1009);
    CUDA_CHECK(cudaDeviceSynchronize());
    int best_B = best_A; std::vector<int> best_B_sol = best_A_sol; uint64_t movesB = 0;
    run_domain(false, secB, best_B, best_B_sol, movesB, "GPU-DOMB");

    CUDA_CHECK(cudaMemcpy(h_best_len.data(), rm.best_len, R * sizeof(int32_t), cudaMemcpyDeviceToHost));
    int best_seeded = 0, best_cold = 0;
    for (int r = 0; r < n_seeded; ++r) best_seeded = std::max(best_seeded, h_best_len[r]);
    for (int r = n_seeded; r < R; ++r) best_cold = std::max(best_cold, h_best_len[r]);
    save_sol_txt(out_dir + "/gpu_best_cosets.txt", best_B_sol);
    double tot_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    printf("[GPU-DONE] total_el=%.2fs | best_A=%d (M=%d, moves=%llu) | best_B=%d (seeded=%d, cold=%d, M=%d, moves=%llu)\n",
           tot_el, best_A, best_A * 343, (unsigned long long)movesA,
           best_B, best_seeded, best_cold, best_B * 343, (unsigned long long)movesB);
    return 0;
}
