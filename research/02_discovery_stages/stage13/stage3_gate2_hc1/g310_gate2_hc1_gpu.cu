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
#include <queue>
#include <random>
#include <string>
#include <thread>
#include <vector>

static constexpr int MAX_SOL  = 576;
static constexpr int SLOT_W   = 9;     // 576 / 64
static constexpr int BLOCK_TH = 256;
static constexpr int MAX_BUF  = 512;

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

template<int DIM_Q>
__device__ __forceinline__ int sub_pack_to_id(uint32_t cu, uint32_t cd) {
    int v0 = (int)(cu & 7u)         - (int)(cd & 7u);         if (v0 < 0) v0 += 7;
    int v1 = (int)((cu >> 4)  & 7u) - (int)((cd >> 4)  & 7u);  if (v1 < 0) v1 += 7;
    int v2 = (int)((cu >> 8)  & 7u) - (int)((cd >> 8)  & 7u);  if (v2 < 0) v2 += 7;
    int v3 = (int)((cu >> 12) & 7u) - (int)((cd >> 12) & 7u);  if (v3 < 0) v3 += 7;
    int v4 = (int)((cu >> 16) & 7u) - (int)((cd >> 16) & 7u);  if (v4 < 0) v4 += 7;
    int v5 = (int)((cu >> 20) & 7u) - (int)((cd >> 20) & 7u);  if (v5 < 0) v5 += 7;
    int id = ((((v0 * 7 + v1) * 7 + v2) * 7 + v3) * 7 + v4) * 7 + v5;
    if constexpr (DIM_Q == 7) {
        int v6 = (int)((cu >> 24) & 7u) - (int)((cd >> 24) & 7u);
        if (v6 < 0) v6 += 7;
        id = id * 7 + v6;
    }
    return id;
}

struct GPUCtx {
    const uint4*    vc_by_fu;      // [5 * N] (uint16_t[8]: vc[0..4] packed in uint4)
    const uint32_t* coord_packed;  // [N]
    int N;
    int W_words;
    int L_sz;
};

struct ReplicaHC1 {
    uint4*    pen;          // [R * N] (uint16_t p[0..4] packed in uint4)
    uint64_t* good_mask;    // [R * W_words]
    uint64_t* near_mask;    // [R * W_words]
    uint64_t* sol_mask;     // [R * W_words]
    uint64_t* slot_used;    // [R * SLOT_W]
    int32_t*  slot_c;       // [R * MAX_SOL]
    int32_t*  slot_f;       // [R * MAX_SOL]
    int32_t*  best_c;       // [R * MAX_SOL] (highest Score)
    int32_t*  best_f;       // [R * MAX_SOL]
    int32_t*  best_len;     // [R]
    int64_t*  best_score;   // [R]
    int32_t*  corr_c;       // [R * MAX_SOL] (highest Score with K >= K_corr_min)
    int32_t*  corr_f;       // [R * MAX_SOL]
    int32_t*  corr_len;     // [R]
    int64_t*  corr_score;   // [R]
    int32_t*  cur_len;      // [R]
    int64_t*  cur_vc_sum;   // [R]
    uint64_t* rng_state;    // [R]
    uint64_t* moves_cnt;    // [R]
};

__device__ __forceinline__ uint16_t get_p(const uint4& u, int f) {
    switch (f) {
        case 0: return (uint16_t)(u.x & 0xFFFFu);
        case 1: return (uint16_t)(u.x >> 16);
        case 2: return (uint16_t)(u.y & 0xFFFFu);
        case 3: return (uint16_t)(u.y >> 16);
        default: return (uint16_t)(u.z & 0xFFFFu);
    }
}

__device__ __forceinline__ uint4 add_u4(uint4 a, uint4 b, int sign) {
    uint32_t a0 = a.x & 0xFFFFu, a1 = a.x >> 16, a2 = a.y & 0xFFFFu, a3 = a.y >> 16, a4 = a.z & 0xFFFFu;
    uint32_t b0 = b.x & 0xFFFFu, b1 = b.x >> 16, b2 = b.y & 0xFFFFu, b3 = b.y >> 16, b4 = b.z & 0xFFFFu;
    if (sign > 0) {
        a0 += b0; a1 += b1; a2 += b2; a3 += b3; a4 += b4;
    } else {
        a0 -= b0; a1 -= b1; a2 -= b2; a3 -= b3; a4 -= b4;
    }
    return make_uint4(a0 | (a1 << 16), a2 | (a3 << 16), a4, 0u);
}

template<int DIM_Q>
__device__ void dev_add_cf(
    int u, int fu, int thresh_good, int thresh_near,
    int& sol_len, int64_t& cur_vc_sum,
    uint4*    __restrict__ pen,
    uint64_t* __restrict__ good_mask,
    uint64_t* __restrict__ near_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_c,
    int32_t*  __restrict__ slot_f,
    const GPUCtx& ctx
) {
    __shared__ int s_sid;
    __shared__ uint32_t s_cu;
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
            slot_c[sid] = u;
            slot_f[sid] = fu;
            sol_len++;
            cur_vc_sum += (int64_t)get_p(pen[u], fu);
            sol_mask[u >> 6] |= (1ULL << (u & 63));
            s_cu = ctx.coord_packed[u];
        }
    }
    __syncthreads();
    if (s_sid < 0) return;

    uint32_t cu = s_cu;
    const uint4* __restrict__ vcrow = ctx.vc_by_fu + (size_t)fu * ctx.N;
    int N = ctx.N;
    int W_lim = ((N + 255) / 256) * 256;
    for (int base = 0; base < W_lim; base += BLOCK_TH) {
        int v = base + (int)threadIdx.x;
        bool ig = false, in = false;
        if (v < N) {
            uint4 pv = pen[v];
            if (v != u) {
                int d = sub_pack_to_id<DIM_Q>(ctx.coord_packed[v], cu);
                pv = add_u4(pv, vcrow[d], +1);
                pen[v] = pv;
            }
            if (!((sol_mask[v >> 6] >> (v & 63)) & 1ULL)) {
                uint32_t mp = min(min(pv.x & 0xFFFFu, pv.x >> 16), min(pv.y & 0xFFFFu, pv.y >> 16));
                mp = min(mp, pv.z & 0xFFFFu);
                ig = ((int)mp < thresh_good);
                in = ((int)mp < thresh_near);
            }
        }
        uint32_t gm = __ballot_sync(0xFFFFFFFFu, ig);
        uint32_t nm = __ballot_sync(0xFFFFFFFFu, in);
        if ((threadIdx.x & 31) == 0 && (v >> 5) < ctx.W_words * 2) {
            ((uint32_t*)good_mask)[v >> 5] = gm;
            ((uint32_t*)near_mask)[v >> 5] = nm;
        }
    }
    __syncthreads();
}

template<int DIM_Q>
__device__ void dev_rem_sid_hc1(
    int sid, int thresh_good, int thresh_near,
    int& sol_len, int64_t& cur_vc_sum,
    uint4*    __restrict__ pen,
    uint64_t* __restrict__ good_mask,
    uint64_t* __restrict__ near_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_c,
    int32_t*  __restrict__ slot_f,
    const GPUCtx& ctx
) {
    __shared__ int s_u, s_fu;
    __shared__ uint32_t s_cu;
    __syncthreads();
    if (threadIdx.x == 0) {
        int u = slot_c[sid];
        int fu = slot_f[sid];
        s_u = u;
        s_fu = fu;
        if (u >= 0) {
            slot_used[sid >> 6] &= ~(1ULL << (sid & 63));
            slot_c[sid] = -1;
            slot_f[sid] = -1;
            sol_len--;
            cur_vc_sum -= (int64_t)get_p(pen[u], fu);
            sol_mask[u >> 6] &= ~(1ULL << (u & 63));
            s_cu = ctx.coord_packed[u];
        }
    }
    __syncthreads();
    int u = s_u;
    if (u < 0) return;

    uint32_t cu = s_cu;
    const uint4* __restrict__ vcrow = ctx.vc_by_fu + (size_t)s_fu * ctx.N;
    int N = ctx.N;
    int W_lim = ((N + 255) / 256) * 256;
    for (int base = 0; base < W_lim; base += BLOCK_TH) {
        int v = base + (int)threadIdx.x;
        bool ig = false, in = false;
        if (v < N) {
            uint4 pv = pen[v];
            if (v != u) {
                int d = sub_pack_to_id<DIM_Q>(ctx.coord_packed[v], cu);
                pv = add_u4(pv, vcrow[d], -1);
                pen[v] = pv;
            }
            if (!((sol_mask[v >> 6] >> (v & 63)) & 1ULL)) {
                uint32_t mp = min(min(pv.x & 0xFFFFu, pv.x >> 16), min(pv.y & 0xFFFFu, pv.y >> 16));
                mp = min(mp, pv.z & 0xFFFFu);
                ig = ((int)mp < thresh_good);
                in = ((int)mp < thresh_near);
            }
        }
        uint32_t gm = __ballot_sync(0xFFFFFFFFu, ig);
        uint32_t nm = __ballot_sync(0xFFFFFFFFu, in);
        if ((threadIdx.x & 31) == 0 && (v >> 5) < ctx.W_words * 2) {
            ((uint32_t*)good_mask)[v >> 5] = gm;
            ((uint32_t*)near_mask)[v >> 5] = nm;
        }
    }
    __syncthreads();
}

// Fast 1-pass flavor flip (updates old_f -> new_f in ONE coalesced sweep!)
template<int DIM_Q>
__device__ void dev_flip_sid_hc1(
    int sid, int new_f, int thresh_good, int thresh_near,
    int64_t& cur_vc_sum,
    uint4*    __restrict__ pen,
    uint64_t* __restrict__ good_mask,
    uint64_t* __restrict__ near_mask,
    uint64_t* __restrict__ sol_mask,
    int32_t*  __restrict__ slot_c,
    int32_t*  __restrict__ slot_f,
    const GPUCtx& ctx
) {
    __shared__ int s_u, s_old_f;
    __shared__ uint32_t s_cu;
    __syncthreads();
    if (threadIdx.x == 0) {
        int u = slot_c[sid];
        int old_f = slot_f[sid];
        s_u = u;
        s_old_f = old_f;
        if (u >= 0 && old_f != new_f) {
            uint4 pu = pen[u];
            cur_vc_sum += (int64_t)get_p(pu, new_f) - (int64_t)get_p(pu, old_f);
            slot_f[sid] = new_f;
            s_cu = ctx.coord_packed[u];
        }
    }
    __syncthreads();
    int u = s_u, old_f = s_old_f;
    if (u < 0 || old_f == new_f) return;

    uint32_t cu = s_cu;
    const uint4* __restrict__ vc_old = ctx.vc_by_fu + (size_t)old_f * ctx.N;
    const uint4* __restrict__ vc_new = ctx.vc_by_fu + (size_t)new_f * ctx.N;
    int N = ctx.N;
    int W_lim = ((N + 255) / 256) * 256;
    for (int base = 0; base < W_lim; base += BLOCK_TH) {
        int v = base + (int)threadIdx.x;
        bool ig = false, in = false;
        if (v < N) {
            uint4 pv = pen[v];
            if (v != u) {
                int d = sub_pack_to_id<DIM_Q>(ctx.coord_packed[v], cu);
                pv = add_u4(pv, vc_old[d], -1);
                pv = add_u4(pv, vc_new[d], +1);
                pen[v] = pv;
            }
            if (!((sol_mask[v >> 6] >> (v & 63)) & 1ULL)) {
                uint32_t mp = min(min(pv.x & 0xFFFFu, pv.x >> 16), min(pv.y & 0xFFFFu, pv.y >> 16));
                mp = min(mp, pv.z & 0xFFFFu);
                ig = ((int)mp < thresh_good);
                in = ((int)mp < thresh_near);
            }
        }
        uint32_t gm = __ballot_sync(0xFFFFFFFFu, ig);
        uint32_t nm = __ballot_sync(0xFFFFFFFFu, in);
        if ((threadIdx.x & 31) == 0 && (v >> 5) < ctx.W_words * 2) {
            ((uint32_t*)good_mask)[v >> 5] = gm;
            ((uint32_t*)near_mask)[v >> 5] = nm;
        }
    }
    __syncthreads();
}

__device__ int collect_mask(
    const uint64_t* __restrict__ mask, int W_words, int start_w,
    int* __restrict__ out_v, int max_out
) {
    __shared__ int s_cnt;
    if (threadIdx.x == 0) s_cnt = 0;
    __syncthreads();
    for (int i = (int)threadIdx.x; i < W_words; i += BLOCK_TH) {
        if (s_cnt >= max_out) break;
        int w = start_w + i;
        if (w >= W_words) w -= W_words;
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

__device__ void dev_save_best_hc1(
    int sol_len, int64_t cur_vc_sum, int L_sz, int K_corr_min,
    int& best_len, int64_t& best_score, int32_t* __restrict__ best_c, int32_t* __restrict__ best_f,
    int& corr_len, int64_t& corr_score, int32_t* __restrict__ corr_c, int32_t* __restrict__ corr_f,
    const uint64_t* __restrict__ slot_used, const int32_t* __restrict__ slot_c, const int32_t* __restrict__ slot_f
) {
    int64_t sc = (int64_t)L_sz * (int64_t)sol_len - cur_vc_sum;
    bool upd_b = (sc > best_score);
    bool upd_c = (sol_len >= K_corr_min && sc > corr_score);
    if (upd_b || upd_c) {
        if (threadIdx.x == 0) {
            int k = 0;
            for (int w = 0; w < SLOT_W; ++w) {
                uint64_t m = slot_used[w];
                while (m) {
                    int b = __ffsll((long long)m) - 1;
                    m &= m - 1;
                    int sid = (w << 6) + b;
                    if (upd_b) { best_c[k] = slot_c[sid]; best_f[k] = slot_f[sid]; }
                    if (upd_c) { corr_c[k] = slot_c[sid]; corr_f[k] = slot_f[sid]; }
                    k++;
                }
            }
            if (upd_b) { best_len = k; best_score = sc; }
            if (upd_c) { corr_len = k; corr_score = sc; }
        }
        __syncthreads();
    }
}

template<int DIM_Q>
__device__ void dev_reset_hc1(
    const int32_t* __restrict__ src_c, const int32_t* __restrict__ src_f, int src_len,
    int thresh_good, int thresh_near,
    int& sol_len, int64_t& cur_vc_sum,
    uint4*    __restrict__ pen,
    uint64_t* __restrict__ good_mask,
    uint64_t* __restrict__ near_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_c,
    int32_t*  __restrict__ slot_f,
    const GPUCtx& ctx
) {
    for (int i = threadIdx.x; i < ctx.N; i += BLOCK_TH) pen[i] = make_uint4(0u, 0u, 0u, 0u);
    for (int i = threadIdx.x; i < ctx.W_words; i += BLOCK_TH) {
        uint64_t full = (i < ctx.W_words - 1) ? ~0ULL : ((ctx.N & 63) ? ((1ULL << (ctx.N & 63)) - 1ULL) : ~0ULL);
        good_mask[i] = full;
        near_mask[i] = full;
        sol_mask[i] = 0ULL;
    }
    for (int i = threadIdx.x; i < SLOT_W; i += BLOCK_TH) slot_used[i] = 0ULL;
    for (int i = threadIdx.x; i < MAX_SOL; i += BLOCK_TH) { slot_c[i] = -1; slot_f[i] = -1; }
    if (threadIdx.x == 0) { sol_len = 0; cur_vc_sum = 0; }
    __syncthreads();
    for (int i = 0; i < src_len; ++i) {
        dev_add_cf<DIM_Q>(src_c[i], src_f[i], thresh_good, thresh_near, sol_len, cur_vc_sum,
                          pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
    }
}

template<int DIM_Q>
__device__ void dev_fill_hc1(
    int thresh_good, int thresh_near, int max_k, bool diverse_bias,
    int& sol_len, int64_t& cur_vc_sum, uint64_t& rng, uint64_t& moves,
    uint4*    __restrict__ pen,
    uint64_t* __restrict__ good_mask,
    uint64_t* __restrict__ near_mask,
    uint64_t* __restrict__ sol_mask,
    uint64_t* __restrict__ slot_used,
    int32_t*  __restrict__ slot_c,
    int32_t*  __restrict__ slot_f,
    const GPUCtx& ctx
) {
    __shared__ int s_buf[MAX_BUF];
    __shared__ int s_best_p[BLOCK_TH];
    __shared__ int s_best_v[BLOCK_TH];
    __shared__ int s_best_f[BLOCK_TH];
    __shared__ int s_pick_v, s_pick_f;

    while (sol_len < max_k) {
        int start_w = (int)(xorshift64(rng) % (uint64_t)ctx.W_words);
        int cnt = collect_mask(good_mask, ctx.W_words, start_w, s_buf, MAX_BUF);
        if (cnt == 0) break;

        int my_bp = 999999999;
        int my_bv = -1, my_bf = 0;
        for (int i = (int)threadIdx.x; i < cnt; i += BLOCK_TH) {
            int v = s_buf[i];
            uint4 pv = pen[v];
            for (int f = 0; f < 5; ++f) {
                int p = (int)get_p(pv, f);
                if (diverse_bias && f == 0) p += 35; // gentle diversity nudge in group 3
                if (p < my_bp) { my_bp = p; my_bv = v; my_bf = f; }
            }
        }
        s_best_p[threadIdx.x] = my_bp;
        s_best_v[threadIdx.x] = my_bv;
        s_best_f[threadIdx.x] = my_bf;
        __syncthreads();

        if (threadIdx.x == 0) {
            int gp = 999999999, gv = s_buf[0], gf = 0;
            for (int t = 0; t < BLOCK_TH; ++t) {
                int pt = s_best_p[t];
                if (s_best_v[t] >= 0 && (pt < gp || (pt == gp && (xorshift64(rng) & 3ULL) == 0))) {
                    gp = pt; gv = s_best_v[t]; gf = s_best_f[t];
                }
            }
            s_pick_v = gv;
            s_pick_f = gf;
        }
        __syncthreads();
        if (s_pick_v < 0) break;
        dev_add_cf<DIM_Q>(s_pick_v, s_pick_f, thresh_good, thresh_near, sol_len, cur_vc_sum,
                          pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
        if (threadIdx.x == 0) moves++;
    }
}

template<int DIM_Q>
__global__ void hc1_init_kernel(
    ReplicaHC1 rm, GPUCtx ctx,
    const int32_t* seed_c, const int32_t* seed_f, const int32_t* seed_len,
    int R, int K_corr_min, int seed_offset
) {
    int rid = (int)blockIdx.x;
    if (rid >= R) return;
    uint4*    pen       = rm.pen       + (size_t)rid * ctx.N;
    uint64_t* good_mask = rm.good_mask + (size_t)rid * ctx.W_words;
    uint64_t* near_mask = rm.near_mask + (size_t)rid * ctx.W_words;
    uint64_t* sol_mask  = rm.sol_mask  + (size_t)rid * ctx.W_words;
    uint64_t* slot_used = rm.slot_used + (size_t)rid * SLOT_W;
    int32_t*  slot_c    = rm.slot_c    + (size_t)rid * MAX_SOL;
    int32_t*  slot_f    = rm.slot_f    + (size_t)rid * MAX_SOL;
    int32_t*  best_c    = rm.best_c    + (size_t)rid * MAX_SOL;
    int32_t*  best_f    = rm.best_f    + (size_t)rid * MAX_SOL;
    int32_t*  corr_c    = rm.corr_c    + (size_t)rid * MAX_SOL;
    int32_t*  corr_f    = rm.corr_f    + (size_t)rid * MAX_SOL;

    __shared__ int sol_len, best_len, corr_len;
    __shared__ int64_t cur_vc_sum, best_score, corr_score;
    __shared__ uint64_t rng, moves;
    if (threadIdx.x == 0) {
        rng = 0x9e3779b97f4a7c15ULL * (uint64_t)(rid + seed_offset) ^ 0xBF58476D1CE4E5B9ULL;
        moves = 0;
        best_len = 0; best_score = -1000000000LL;
        corr_len = 0; corr_score = -1000000000LL;
    }
    int group = rid / max(1, R / 4); // 0=seeded, 1=cold exact, 2=annealed K>=K_corr_min, 3=diverse
    float lam = (group == 2) ? 0.35f : ((group == 3) ? 0.80f : 1.00f);
    int thresh_good = max(1, (int)floorf((float)ctx.L_sz / lam));
    int thresh_near = 2 * thresh_good;

    int sl = seed_len ? seed_len[rid] : 0;
    const int32_t* sc = seed_c ? (seed_c + (size_t)rid * MAX_SOL) : nullptr;
    const int32_t* sf = seed_f ? (seed_f + (size_t)rid * MAX_SOL) : nullptr;
    dev_reset_hc1<DIM_Q>(sc, sf, sl, thresh_good, thresh_near, sol_len, cur_vc_sum,
                         pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);

    // Cold random warm-up for group 1..3 so replicas diversify!
    int max_k = (group == 2) ? min(510, K_corr_min + 20) : 510;
    if (sl == 0 && (rid & 1) == 1) {
        // Add 60 initial cosets: half of group 1 biases to w_3 {1,2,3} slice!
        bool slice_bias = (group == 1 && (rid & 2) == 2 && DIM_Q == 7);
        __shared__ int s_rc;
        for (int k = 0; k < 60; ++k) {
            if (threadIdx.x == 0) {
                int cand = -1;
                for (int tr = 0; tr < 64; ++tr) {
                    int z = (int)(xorshift64(rng) % (uint64_t)ctx.N);
                    if (slice_bias) {
                        uint32_t cz = ctx.coord_packed[z];
                        int r_sl = (5 * ((int)(cz >> 8) & 7) + 4 * ((int)(cz >> 12) & 7)) % 7;
                        if (r_sl < 1 || r_sl > 3) continue;
                    }
                    if (!((sol_mask[z >> 6] >> (z & 63)) & 1ULL) && (int)get_p(pen[z], 0) < thresh_good) {
                        cand = z; break;
                    }
                }
                s_rc = cand;
            }
            __syncthreads();
            if (s_rc >= 0) {
                int f0 = slice_bias ? (1 + (k & 1)) : (int)(xorshift64(rng) % 5ULL);
                dev_add_cf<DIM_Q>(s_rc, f0, thresh_good, thresh_near,
                                  sol_len, cur_vc_sum, pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
                if (threadIdx.x == 0) moves++;
            }
        }
    }
    dev_fill_hc1<DIM_Q>(thresh_good, thresh_near, max_k, (group == 3), sol_len, cur_vc_sum, rng, moves,
                        pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
    // Ensure Group 2 actually enters the K >= K_corr_min corridor right at init!
    if (group == 2) {
        __shared__ int s_g2_v, s_g2_f, s_g2_p[BLOCK_TH], s_g2_bv[BLOCK_TH], s_g2_bf[BLOCK_TH];
        int tgt_k = min(MAX_SOL - 16, K_corr_min + 12);
        while (sol_len < tgt_k) {
            int my_p = 999999999, my_v = -1, my_f = 0;
            for (int pr = 0; pr < 16; ++pr) {
                int v = (int)(xorshift64(rng) % (uint64_t)ctx.N);
                // offset per thread using threadIdx.x!
                v = (v + (int)threadIdx.x * 131) % ctx.N;
                if ((sol_mask[v >> 6] >> (v & 63)) & 1ULL) continue;
                uint4 pv = pen[v];
                for (int f = 0; f < 5; ++f) {
                    int p = (int)get_p(pv, f);
                    if (p < my_p) { my_p = p; my_v = v; my_f = f; }
                }
            }
            s_g2_p[threadIdx.x] = my_p; s_g2_bv[threadIdx.x] = my_v; s_g2_bf[threadIdx.x] = my_f;
            __syncthreads();
            if (threadIdx.x == 0) {
                int gp = 999999999, gv = -1, gf = 0;
                for (int t = 0; t < BLOCK_TH; ++t) {
                    if (s_g2_bv[t] >= 0 && s_g2_p[t] < gp) { gp = s_g2_p[t]; gv = s_g2_bv[t]; gf = s_g2_bf[t]; }
                }
                s_g2_v = gv; s_g2_f = gf;
            }
            __syncthreads();
            if (s_g2_v < 0) break;
            dev_add_cf<DIM_Q>(s_g2_v, s_g2_f, thresh_good, thresh_near, sol_len, cur_vc_sum,
                              pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
            if (threadIdx.x == 0) moves++;
        }
    }
    dev_save_best_hc1(sol_len, cur_vc_sum, ctx.L_sz, K_corr_min, best_len, best_score, best_c, best_f,
                      corr_len, corr_score, corr_c, corr_f, slot_used, slot_c, slot_f);

    if (threadIdx.x == 0) {
        rm.cur_len[rid] = sol_len;
        rm.cur_vc_sum[rid] = cur_vc_sum;
        rm.best_len[rid] = best_len;
        rm.best_score[rid] = best_score;
        rm.corr_len[rid] = corr_len;
        rm.corr_score[rid] = corr_score;
        rm.rng_state[rid] = rng;
        rm.moves_cnt[rid] = moves;
    }
}

template<int DIM_Q>
__global__ void hc1_search_kernel(
    ReplicaHC1 rm, GPUCtx ctx, int rounds_per_launch, int R, int K_corr_min, float anneal_prog
) {
    int rid = (int)blockIdx.x;
    if (rid >= R) return;
    uint4*    pen       = rm.pen       + (size_t)rid * ctx.N;
    uint64_t* good_mask = rm.good_mask + (size_t)rid * ctx.W_words;
    uint64_t* near_mask = rm.near_mask + (size_t)rid * ctx.W_words;
    uint64_t* sol_mask  = rm.sol_mask  + (size_t)rid * ctx.W_words;
    uint64_t* slot_used = rm.slot_used + (size_t)rid * SLOT_W;
    int32_t*  slot_c    = rm.slot_c    + (size_t)rid * MAX_SOL;
    int32_t*  slot_f    = rm.slot_f    + (size_t)rid * MAX_SOL;
    int32_t*  best_c    = rm.best_c    + (size_t)rid * MAX_SOL;
    int32_t*  best_f    = rm.best_f    + (size_t)rid * MAX_SOL;
    int32_t*  corr_c    = rm.corr_c    + (size_t)rid * MAX_SOL;
    int32_t*  corr_f    = rm.corr_f    + (size_t)rid * MAX_SOL;

    __shared__ int sol_len, best_len, corr_len;
    __shared__ int64_t cur_vc_sum, best_score, corr_score;
    __shared__ uint64_t rng, moves;
    __shared__ int active_sids[MAX_SOL];
    __shared__ int s_flip_sid, s_flip_nf;
    __shared__ int s_drop[16];
    __shared__ int s_ndrop;
    __shared__ int s_near_buf[256];
    __shared__ int s_add_v, s_add_f;

    if (threadIdx.x == 0) {
        sol_len = rm.cur_len[rid];
        cur_vc_sum = rm.cur_vc_sum[rid];
        best_len = rm.best_len[rid];
        best_score = rm.best_score[rid];
        corr_len = rm.corr_len[rid];
        corr_score = rm.corr_score[rid];
        rng = rm.rng_state[rid];
        moves = rm.moves_cnt[rid];
    }
    __syncthreads();

    int group = rid / max(1, R / 4);
    float lam = 1.0f;
    if (group == 2) lam = 0.45f + 0.55f * anneal_prog; // anneal from 0.45 -> 1.0
    else if (group == 3) lam = 0.80f + 0.20f * anneal_prog;
    int thresh_good = max(1, (int)floorf((float)ctx.L_sz / lam));
    int thresh_near = 2 * thresh_good;
    int max_k = (group == 2) ? min(510, K_corr_min + 60) : 510;

    for (int rnd = 0; rnd < rounds_per_launch; ++rnd) {
        // 1. Greedy flavor-flip pass (flip any coset whose alternative flavor lowers pen!)
        for (int fp = 0; fp < 6; ++fp) {
            if (threadIdx.x == 0) {
                s_flip_sid = -1; s_flip_nf = -1;
                int best_gain = 0;
                for (int w = 0; w < SLOT_W; ++w) {
                    uint64_t m = slot_used[w];
                    while (m) {
                        int b = __ffsll((long long)m) - 1; m &= m - 1;
                        int sid = (w << 6) + b;
                        int u = slot_c[sid], of = slot_f[sid];
                        uint4 pu = pen[u];
                        int p_cur = (int)get_p(pu, of);
                        for (int nf = 0; nf < 5; ++nf) {
                            if (nf == of) continue;
                            int g = p_cur - (int)get_p(pu, nf);
                            if (g > best_gain) { best_gain = g; s_flip_sid = sid; s_flip_nf = nf; }
                        }
                    }
                }
            }
            __syncthreads();
            if (s_flip_sid < 0) break;
            dev_flip_sid_hc1<DIM_Q>(s_flip_sid, s_flip_nf, thresh_good, thresh_near, cur_vc_sum,
                                    pen, good_mask, near_mask, sol_mask, slot_c, slot_f, ctx);
            if (threadIdx.x == 0) moves++;
            dev_save_best_hc1(sol_len, cur_vc_sum, ctx.L_sz, K_corr_min, best_len, best_score, best_c, best_f,
                              corr_len, corr_score, corr_c, corr_f, slot_used, slot_c, slot_f);
        }

        // 2. Greedy fill any good_mask cosets
        dev_fill_hc1<DIM_Q>(thresh_good, thresh_near, max_k, (group == 3), sol_len, cur_vc_sum, rng, moves,
                            pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
        dev_save_best_hc1(sol_len, cur_vc_sum, ctx.L_sz, K_corr_min, best_len, best_score, best_c, best_f,
                          corr_len, corr_score, corr_c, corr_f, slot_used, slot_c, slot_f);

        // 3. Drop-and-Swap / Targeted High-Penalty Replacement + LNS Perturb
        if (threadIdx.x == 0) {
            int n_act = 0;
            for (int w = 0; w < SLOT_W; ++w) {
                uint64_t m = slot_used[w];
                while (m) {
                    int b = __ffsll((long long)m) - 1; m &= m - 1;
                    active_sids[n_act++] = (w << 6) + b;
                }
            }
            s_ndrop = 0;
            if (n_act > 4) {
                if ((rnd & 3) == 0 && group != 2) {
                    // Clustered/LNS 3..7 drop
                    int kd = min(n_act - 1, 3 + (int)(xorshift64(rng) % 5ULL));
                    for (int i = 0; i < kd; ++i) {
                        int pick = (int)(xorshift64(rng) % (uint64_t)(n_act - i));
                        s_drop[i] = active_sids[pick];
                        active_sids[pick] = active_sids[n_act - 1 - i];
                    }
                    s_ndrop = kd;
                } else {
                    // Pick worst-penalty element (with noise) or random conflicting coset to drop/swap!
                    int best_sid = active_sids[xorshift64(rng) % (uint64_t)n_act];
                    int best_p = -1;
                    for (int t = 0; t < min(n_act, 32); ++t) {
                        int sid = active_sids[xorshift64(rng) % (uint64_t)n_act];
                        int p = (int)get_p(pen[slot_c[sid]], slot_f[sid]);
                        if (p > best_p) { best_p = p; best_sid = sid; }
                    }
                    s_drop[0] = best_sid;
                    s_ndrop = 1;
                    if (group != 2 && (rnd & 1) == 1 && n_act > 10) {
                        s_drop[1] = active_sids[xorshift64(rng) % (uint64_t)n_act];
                        if (s_drop[1] != s_drop[0]) s_ndrop = 2;
                    }
                }
            }
        }
        __syncthreads();

        int64_t prev_sc = (int64_t)ctx.L_sz * (int64_t)sol_len - cur_vc_sum;
        for (int i = 0; i < s_ndrop; ++i) {
            dev_rem_sid_hc1<DIM_Q>(s_drop[i], thresh_good, thresh_near, sol_len, cur_vc_sum,
                                   pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
            if (threadIdx.x == 0) moves++;
        }

        // Fill good_mask, OR in Group 2 (corridor K>=K_corr_min) pick lowest-pen across 4096 parallel probes!
        dev_fill_hc1<DIM_Q>(thresh_good, thresh_near, max_k, (group == 3), sol_len, cur_vc_sum, rng, moves,
                            pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
        if (group == 2 && sol_len < K_corr_min) {
            __shared__ int s_fp[BLOCK_TH], s_fv[BLOCK_TH], s_ff[BLOCK_TH];
            while (sol_len < K_corr_min) {
                int my_p = 999999999, my_v = -1, my_f = 0;
                for (int pr = 0; pr < 16; ++pr) {
                    int v = (int)((xorshift64(rng) + (uint64_t)threadIdx.x * 1999ULL + (uint64_t)pr * 7919ULL) % (uint64_t)ctx.N);
                    if ((sol_mask[v >> 6] >> (v & 63)) & 1ULL) continue;
                    uint4 pv = pen[v];
                    for (int f = 0; f < 5; ++f) {
                        int p = (int)get_p(pv, f);
                        if (p < my_p) { my_p = p; my_v = v; my_f = f; }
                    }
                }
                s_fp[threadIdx.x] = my_p; s_fv[threadIdx.x] = my_v; s_ff[threadIdx.x] = my_f;
                __syncthreads();
                if (threadIdx.x == 0) {
                    int bp = 999999999, bv = -1, bf = 0;
                    for (int t = 0; t < BLOCK_TH; ++t) {
                        if (s_fv[t] >= 0 && s_fp[t] < bp) { bp = s_fp[t]; bv = s_fv[t]; bf = s_ff[t]; }
                    }
                    s_add_v = bv; s_add_f = bf;
                }
                __syncthreads();
                if (s_add_v < 0) break;
                dev_add_cf<DIM_Q>(s_add_v, s_add_f, thresh_good, thresh_near, sol_len, cur_vc_sum,
                                  pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
                if (threadIdx.x == 0) moves++;
            }
        }
        dev_save_best_hc1(sol_len, cur_vc_sum, ctx.L_sz, K_corr_min, best_len, best_score, best_c, best_f,
                          corr_len, corr_score, corr_c, corr_f, slot_used, slot_c, slot_f);

        int64_t new_sc = (int64_t)ctx.L_sz * (int64_t)sol_len - cur_vc_sum;
        int64_t target_best = (group == 2 && corr_len >= K_corr_min) ? corr_score : best_score;
        if (new_sc < prev_sc - (int64_t)ctx.L_sz * 2 && (xorshift64(rng) & 3ULL) != 0) {
            if (new_sc < target_best - (int64_t)ctx.L_sz * 4) {
                const int32_t* rc = (group == 2 && corr_len >= K_corr_min) ? corr_c : best_c;
                const int32_t* rf = (group == 2 && corr_len >= K_corr_min) ? corr_f : best_f;
                int rl = (group == 2 && corr_len >= K_corr_min) ? corr_len : best_len;
                dev_reset_hc1<DIM_Q>(rc, rf, rl, thresh_good, thresh_near, sol_len, cur_vc_sum,
                                     pen, good_mask, near_mask, sol_mask, slot_used, slot_c, slot_f, ctx);
            }
        }
    }

    if (threadIdx.x == 0) {
        rm.cur_len[rid] = sol_len;
        rm.cur_vc_sum[rid] = cur_vc_sum;
        rm.best_len[rid] = best_len;
        rm.best_score[rid] = best_score;
        rm.corr_len[rid] = corr_len;
        rm.corr_score[rid] = corr_score;
        rm.rng_state[rid] = rng;
        rm.moves_cnt[rid] = moves;
    }
}

// =========================================================================
// Host exact bipartite min-vertex-cover (Hopcroft-Karp / greedy + augment)
// =========================================================================
static int exact_bipartite_matching(int L_sz, const std::vector<uint32_t>& edge_list, int beg, int end) {
    int cnt = end - beg;
    if (cnt == 0) return 0;
    if (cnt == 1) return 1;
    // Fast check if maxDeg == 1
    static thread_local std::vector<int> seenX, seenY, matchR, dist, cur_it;
    static thread_local int epoch = 0;
    static thread_local std::vector<std::vector<int>> adjL;
    if ((int)seenX.size() != L_sz) {
        seenX.assign(L_sz, 0); seenY.assign(L_sz, 0);
        matchR.assign(L_sz, -1); dist.assign(L_sz, 0); cur_it.assign(L_sz, 0);
        adjL.assign(L_sz, {});
    }
    epoch++;
    bool deg1 = true;
    for (int i = beg; i < end; ++i) {
        uint32_t e = edge_list[i];
        int x = (int)(e >> 9), y = (int)(e & 511u);
        if (seenX[x] == epoch || seenY[y] == epoch) { deg1 = false; break; }
        seenX[x] = epoch; seenY[y] = epoch;
    }
    if (deg1) return cnt;

    for (int i = 0; i < L_sz; ++i) adjL[i].clear();
    std::vector<int> matchL(L_sz, -1);
    std::fill(matchR.begin(), matchR.end(), -1);
    for (int i = beg; i < end; ++i) {
        uint32_t e = edge_list[i];
        int x = (int)(e >> 9), y = (int)(e & 511u);
        adjL[x].push_back(y);
    }
    // Greedy initial matching
    int matching = 0;
    for (int x = 0; x < L_sz; ++x) {
        for (int y : adjL[x]) {
            if (matchR[y] == -1) { matchL[x] = y; matchR[y] = x; matching++; break; }
        }
    }
    // Hopcroft-Karp BFS + DFS
    auto bfs = [&]() -> bool {
        std::queue<int> q;
        bool found_aug = false;
        for (int x = 0; x < L_sz; ++x) {
            if (matchL[x] == -1) { dist[x] = 0; q.push(x); }
            else dist[x] = -1;
        }
        while (!q.empty()) {
            int x = q.front(); q.pop();
            for (int y : adjL[x]) {
                int x2 = matchR[y];
                if (x2 == -1) found_aug = true;
                else if (dist[x2] == -1) { dist[x2] = dist[x] + 1; q.push(x2); }
            }
        }
        return found_aug;
    };
    auto dfs = [&](auto& self, int x) -> bool {
        for (int& idx = cur_it[x]; idx < (int)adjL[x].size(); ++idx) {
            int y = adjL[x][idx];
            int x2 = matchR[y];
            if (x2 == -1 || (dist[x2] == dist[x] + 1 && self(self, x2))) {
                matchL[x] = y; matchR[y] = x; return true;
            }
        }
        dist[x] = -1;
        return false;
    };
    while (bfs()) {
        std::fill(cur_it.begin(), cur_it.end(), 0);
        for (int x = 0; x < L_sz; ++x) {
            if (matchL[x] == -1 && dfs(dfs, x)) matching++;
        }
    }
    return matching;
}

static void build_and_verify_tables(
    int d, int k, int L_sz, int N,
    const std::vector<std::vector<int>>& flavors, // [5][L_sz * d]
    std::vector<uint4>& h_vc_by_fu,              // [5 * N]
    std::vector<uint32_t>& h_coord_packed
) {
    int dim_q = d - k;
    int pow_d[12]; pow_d[dim_q - 1] = 1;
    for (int j = dim_q - 2; j >= 0; --j) pow_d[j] = pow_d[j + 1] * 7;

    // 1. Verify upfront: 0 intra-coset edges + max1D=max2D=0 for G310 (max1D=0 for G28)
    for (int f = 0; f < 5; ++f) {
        const auto& C = flavors[f];
        for (int i = 0; i < L_sz; ++i) {
            for (int j = i + 1; j < L_sz; ++j) {
                bool adj = true;
                for (int ax = 0; ax < d; ++ax) {
                    int df = std::abs(C[i * d + ax] - C[j * d + ax]);
                    if (df > 1 && df < 6) { adj = false; break; }
                }
                if (adj) { fprintf(stderr, "FATAL: flavor %d has intra-coset edge!\n", f); exit(2); }
            }
        }
        // Check 1D & 2D marginal counts
        double max1d = 0.0, max2d = 0.0;
        for (int ax = 0; ax < d; ++ax) {
            int cnt[7] = {0};
            for (int i = 0; i < L_sz; ++i) cnt[C[i * d + ax]]++;
            for (int r = 0; r < 7; ++r) max1d = std::max(max1d, std::abs(cnt[r] - L_sz / 7.0) / L_sz);
        }
        for (int a1 = 0; a1 < d; ++a1) for (int a2 = a1 + 1; a2 < d; ++a2) {
            int cnt2[49] = {0};
            for (int i = 0; i < L_sz; ++i) cnt2[C[i * d + a1] * 7 + C[i * d + a2]]++;
            for (int r = 0; r < 49; ++r) max2d = std::max(max2d, std::abs(cnt2[r] - L_sz / 49.0) / L_sz);
        }
        printf("[VERIFY-FLAV d=%d f=%d] intra_edges=0 max1D_dev=%.6f max2D_dev=%.6f\n", d, f, max1d, max2d);
        if (d == 10 && (max1d > 1e-9 || max2d > 1e-9)) {
            fprintf(stderr, "FATAL: G310 flavor %d leaked 1D/2D!\n", f); exit(2);
        }
    }

    // 2. Build 3^{dim_q} non-piv offset table
    int p3q = 1;
    for (int j = 0; j < dim_q; ++j) p3q *= 3;
    std::vector<int> e_q_off(p3q * dim_q);
    for (int m = 0; m < p3q; ++m) {
        int t = m;
        for (int j = 0; j < dim_q; ++j) {
            int r = t % 3; t /= 3;
            e_q_off[m * dim_q + j] = (r == 0) ? 0 : (r == 1 ? 1 : 6);
        }
    }

    // Precompute vc[fa][fb][d] for all 15 unordered pairs fa <= fb
    std::vector<std::vector<uint16_t>> vc_mat(25, std::vector<uint16_t>(N, 0));
    std::vector<int> deg_cnt(N), offs(N + 1), cur_pos(N);

    for (int fa = 0; fa < 5; ++fa) {
        for (int fb = fa; fb < 5; ++fb) {
            const auto& A = flavors[fa];
            const auto& B = flavors[fb];
            std::vector<std::pair<int,int>> piv_pass;
            for (int x = 0; x < L_sz; ++x) {
                for (int y = 0; y < L_sz; ++y) {
                    bool ok = true;
                    for (int j = 0; j < k; ++j) {
                        int df = (A[x * d + j] - B[y * d + j] + 7) % 7;
                        if (df != 0 && df != 1 && df != 6) { ok = false; break; }
                    }
                    if (ok) piv_pass.emplace_back(x, y);
                }
            }
            std::fill(deg_cnt.begin(), deg_cnt.end(), 0);
            for (auto [x, y] : piv_pass) {
                int base_df[8];
                for (int j = 0; j < dim_q; ++j) base_df[j] = (B[y * d + k + j] - A[x * d + k + j] + 7) % 7;
                for (int m = 0; m < p3q; ++m) {
                    int id = 0;
                    for (int j = 0; j < dim_q; ++j) {
                        int dj = (base_df[j] + e_q_off[m * dim_q + j]) % 7;
                        id = id * 7 + dj;
                    }
                    deg_cnt[id]++;
                }
            }
            offs[0] = 0;
            for (int i = 0; i < N; ++i) offs[i + 1] = offs[i] + deg_cnt[i];
            std::vector<uint32_t> edges_pool(offs[N]);
            std::copy_n(offs.begin(), N, cur_pos.begin());
            for (auto [x, y] : piv_pass) {
                int base_df[8];
                for (int j = 0; j < dim_q; ++j) base_df[j] = (B[y * d + k + j] - A[x * d + k + j] + 7) % 7;
                uint32_t pk = ((uint32_t)x << 9) | (uint32_t)y;
                for (int m = 0; m < p3q; ++m) {
                    int id = 0;
                    for (int j = 0; j < dim_q; ++j) {
                        int dj = (base_df[j] + e_q_off[m * dim_q + j]) % 7;
                        id = id * 7 + dj;
                    }
                    edges_pool[cur_pos[id]++] = pk;
                }
            }

            {
                int n_th = 10;
                std::vector<std::thread> ths;
                for (int t = 0; t < n_th; ++t) {
                    ths.emplace_back([&, t]() {
                        int beg = (int)((int64_t)N * t / n_th);
                        int end = (int)((int64_t)N * (t + 1) / n_th);
                        for (int off_id = beg; off_id < end; ++off_id) {
                            int m = exact_bipartite_matching(L_sz, edges_pool, offs[off_id], offs[off_id + 1]);
                            vc_mat[fa * 5 + fb][off_id] = (uint16_t)m;
                        }
                    });
                }
                for (auto& th : ths) th.join();
            }
            if (fa != fb) {
                for (int off_id = 0; off_id < N; ++off_id) {
                    int tmp = off_id, nid = 0;
                    int c[8];
                    for (int j = dim_q - 1; j >= 0; --j) { c[j] = tmp % 7; tmp /= 7; }
                    for (int j = 0; j < dim_q; ++j) nid = nid * 7 + ((7 - c[j]) % 7);
                    vc_mat[fb * 5 + fa][nid] = vc_mat[fa * 5 + fb][off_id];
                }
            }
        }
    }

    // Verify 150 random (fa, fb, off_id) triples directly against 343x343 / 49x49 check!
    std::mt19937_64 vrng(12345);
    for (int t = 0; t < 150; ++t) {
        int fa = vrng() % 5, fb = vrng() % 5;
        int off_id = vrng() % N;
        int c[8], tmp = off_id;
        for (int j = dim_q - 1; j >= 0; --j) { c[j] = tmp % 7; tmp /= 7; }
        std::vector<uint32_t> bf_edges;
        const auto& A = flavors[fa];
        const auto& B = flavors[fb];
        for (int x = 0; x < L_sz; ++x) for (int y = 0; y < L_sz; ++y) {
            bool adj = true;
            for (int j = 0; j < d; ++j) {
                int shift = (j >= k) ? c[j - k] : 0;
                int df = std::abs(((A[x * d + j] + shift) % 7) - B[y * d + j]);
                if (df > 1 && df < 6) { adj = false; break; }
            }
            if (adj) bf_edges.push_back(((uint32_t)x << 9) | (uint32_t)y);
        }
        int bf_vc = exact_bipartite_matching(L_sz, bf_edges, 0, (int)bf_edges.size());
        if (bf_vc != (int)vc_mat[fa * 5 + fb][off_id]) {
            fprintf(stderr, "FATAL vc mismatch fa=%d fb=%d off=%d: got %d vs bf %d\n",
                    fa, fb, off_id, (int)vc_mat[fa * 5 + fb][off_id], bf_vc);
            exit(3);
        }
    }
    printf("[VERIFY-VC d=%d] All 15 ordered-table / 150 brute-force vc checks PASSED!\n", d);

    // Pack into uint4 vc_by_fu[fu * N + d] where entry holds vc[0..4][fu][d]
    h_vc_by_fu.assign(5 * N, make_uint4(0u, 0u, 0u, 0u));
    for (int fu = 0; fu < 5; ++fu) {
        for (int id = 0; id < N; ++id) {
            uint32_t v0 = vc_mat[0 * 5 + fu][id];
            uint32_t v1 = vc_mat[1 * 5 + fu][id];
            uint32_t v2 = vc_mat[2 * 5 + fu][id];
            uint32_t v3 = vc_mat[3 * 5 + fu][id];
            uint32_t v4 = vc_mat[4 * 5 + fu][id];
            h_vc_by_fu[fu * N + id] = make_uint4(v0 | (v1 << 16), v2 | (v3 << 16), v4, 0u);
        }
    }

    h_coord_packed.assign(N, 0u);
    for (int id = 0; id < N; ++id) {
        int tmp = id;
        int c[8] = {0};
        for (int j = dim_q - 1; j >= 0; --j) { c[j] = tmp % 7; tmp /= 7; }
        uint32_t pk = 0;
        for (int j = 0; j < dim_q; ++j) pk |= ((uint32_t)c[j] << (4 * j));
        h_coord_packed[id] = pk;
    }
}

static std::vector<std::vector<int>> build_g310_flavors() {
    const int G[3][10] = {
        {2,0,0,5,2,1,0,4,1,3},
        {4,2,3,5,6,1,3,4,0,0},
        {0,4,2,4,2,6,3,5,2,2}
    };
    const int pi[7] = {0, 3, 6, 1, 5, 4, 2};
    // RREF [I_3 | R_np] -> canonical zero-piv coset coords [0,0,0, c0..c6]!
    // Actually note: base coset = rowspace(G) = rowspace(RREF(G))!
    // IMPORTANT: shifting by alpha.u uses U on RREF(G) or G? Wait: any basis of L_3 works, let's check both give 0 intra-edges & max1D=max2D=0!
    const int R[3][10] = {
        {1,0,0, 6,1,4,0,2,4,5},
        {0,1,0, 1,2,6,3,2,3,4},
        {0,0,1, 0,4,5,6,2,2,0}
    };
    (void)G;
    std::vector<std::vector<int>> flavs(5, std::vector<int>(343 * 10));
    int idx = 0;
    for (int u0 = 0; u0 < 7; ++u0) for (int u1 = 0; u1 < 7; ++u1) for (int u2 = 0; u2 < 7; ++u2) {
        int base[10];
        for (int j = 0; j < 10; ++j) base[j] = (u0 * R[0][j] + u1 * R[1][j] + u2 * R[2][j]) % 7;
        // In R-basis, al05 = [0,1,5] -> t05 = (u1 + 5*u2)%7; al18 = [1,0,2] -> t18 = (u0 + 2*u2)%7
        int t05 = (u1 + 5 * u2) % 7;
        int t18 = (u0 + 2 * u2) % 7;
        int b05 = (t05 == 0) ? 1 : 0;
        int b18 = (t18 == 0) ? 1 : 0;
        int p05 = pi[t05];
        int p18 = pi[t18];
        for (int j = 0; j < 10; ++j) {
            flavs[0][idx * 10 + j] = base[j];
            flavs[1][idx * 10 + j] = base[j];
            flavs[2][idx * 10 + j] = base[j];
            flavs[3][idx * 10 + j] = base[j];
            flavs[4][idx * 10 + j] = base[j];
        }
        // f1=bin05 (1,2), f2=bin18 (1,1), f3=pi05 (1,2), f4=pi18 (1,1)
        flavs[1][idx * 10 + 0] = (base[0] + b05) % 7;
        flavs[1][idx * 10 + 5] = (base[5] + 2 * b05) % 7;
        flavs[2][idx * 10 + 1] = (base[1] + b18) % 7;
        flavs[2][idx * 10 + 8] = (base[8] + b18) % 7;
        flavs[3][idx * 10 + 0] = (base[0] + p05) % 7;
        flavs[3][idx * 10 + 5] = (base[5] + 2 * p05) % 7;
        flavs[4][idx * 10 + 1] = (base[1] + p18) % 7;
        flavs[4][idx * 10 + 8] = (base[8] + p18) % 7;
        idx++;
    }
    return flavs;
}

static std::vector<std::vector<int>> build_g28_flavors() {
    // G28 = [[0,3,1,2,3,1,2,3],[2,0,1,4,2,4,3,4]]
    // RREF of G28: pivs [0, 1] -> row0 = 4*[2,0,1,4,2,4,3,4] = [1,0,4,2,1,2,5,2]
    //                               row1 = 5*[0,3,1,2,3,1,2,3] = [0,1,5,3,1,5,3,1]
    const int R[2][8] = {
        {1,0,4,2,1,2,5,2},
        {0,1,5,3,1,5,3,1}
    };
    const int pi[7] = {0, 3, 6, 1, 5, 4, 2};
    std::vector<std::vector<int>> flavs(5, std::vector<int>(49 * 8));
    int idx = 0;
    for (int u0 = 0; u0 < 7; ++u0) for (int u1 = 0; u1 < 7; ++u1) {
        int base[8];
        for (int j = 0; j < 8; ++j) base[j] = (u0 * R[0][j] + u1 * R[1][j]) % 7;
        int t = (u0 + u1) % 7; // al = (1, 1) keeps max1D = 0 on both c0 and c1!
        int b = (t == 0) ? 1 : 0;
        int p = pi[t];
        for (int j = 0; j < 8; ++j) for (int f = 0; f < 5; ++f) flavs[f][idx * 8 + j] = base[j];
        flavs[1][idx * 8 + 0] = (base[0] + b) % 7;
        flavs[2][idx * 8 + 1] = (base[1] + b) % 7;
        flavs[3][idx * 8 + 0] = (base[0] + p) % 7;
        flavs[4][idx * 8 + 1] = (base[1] + p) % 7;
        idx++;
    }
    return flavs;
}

template<int DIM_Q>
static void run_hc1_phase(
    const char* tag, int d, int k, int L_sz, int N, int K_corr_min,
    double sec_lim, int R,
    const std::vector<std::vector<int>>& flavors,
    const std::vector<int>& init_seed_c,
    const std::string& out_dir, const char* prefix
) {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<uint4> h_vc_by_fu;
    std::vector<uint32_t> h_coord_packed;
    build_and_verify_tables(d, k, L_sz, N, flavors, h_vc_by_fu, h_coord_packed);
    int W_words = (N + 63) / 64;

    uint4 *d_vc_by_fu;
    uint32_t *d_coord_packed;
    CUDA_CHECK(cudaMalloc(&d_vc_by_fu, h_vc_by_fu.size() * sizeof(uint4)));
    CUDA_CHECK(cudaMalloc(&d_coord_packed, h_coord_packed.size() * sizeof(uint32_t)));
    CUDA_CHECK(cudaMemcpy(d_vc_by_fu, h_vc_by_fu.data(), h_vc_by_fu.size() * sizeof(uint4), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_coord_packed, h_coord_packed.data(), h_coord_packed.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
    GPUCtx ctx{d_vc_by_fu, d_coord_packed, N, W_words, L_sz};

    ReplicaHC1 rm{};
    CUDA_CHECK(cudaMalloc(&rm.pen,       (size_t)R * N       * sizeof(uint4)));
    CUDA_CHECK(cudaMalloc(&rm.good_mask, (size_t)R * W_words * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.near_mask, (size_t)R * W_words * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.sol_mask,  (size_t)R * W_words * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.slot_used, (size_t)R * SLOT_W  * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.slot_c,    (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.slot_f,    (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.best_c,    (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.best_f,    (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.best_len,  (size_t)R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.best_score,(size_t)R * sizeof(int64_t)));
    CUDA_CHECK(cudaMalloc(&rm.corr_c,    (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.corr_f,    (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.corr_len,  (size_t)R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.corr_score,(size_t)R * sizeof(int64_t)));
    CUDA_CHECK(cudaMalloc(&rm.cur_len,   (size_t)R * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&rm.cur_vc_sum,(size_t)R * sizeof(int64_t)));
    CUDA_CHECK(cudaMalloc(&rm.rng_state, (size_t)R * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&rm.moves_cnt, (size_t)R * sizeof(uint64_t)));

    // Seed group 0 (0..R/4-1) with Gate 1 seed if provided
    std::vector<int32_t> h_sc(R * MAX_SOL, 0), h_sf(R * MAX_SOL, 0), h_sl(R, 0);
    if (!init_seed_c.empty()) {
        int sl = std::min((int)init_seed_c.size(), MAX_SOL);
        for (int r = 0; r < R / 4; ++r) {
            h_sl[r] = sl;
            std::copy_n(init_seed_c.begin(), sl, h_sc.begin() + r * MAX_SOL);
        }
    }
    int32_t *d_sc, *d_sf, *d_sl;
    CUDA_CHECK(cudaMalloc(&d_sc, (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&d_sf, (size_t)R * MAX_SOL * sizeof(int32_t)));
    CUDA_CHECK(cudaMalloc(&d_sl, (size_t)R * sizeof(int32_t)));
    CUDA_CHECK(cudaMemcpy(d_sc, h_sc.data(), (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_sf, h_sf.data(), (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_sl, h_sl.data(), (size_t)R * sizeof(int32_t), cudaMemcpyHostToDevice));

    printf("[%s] Launching R=%d replicas for %.1fs (N=%d, L_sz=%d, K_corr_min=%d)...\n",
           tag, R, sec_lim, N, L_sz, K_corr_min);
    hc1_init_kernel<DIM_Q><<<R, BLOCK_TH>>>(rm, ctx, d_sc, d_sf, d_sl, R, K_corr_min, 101);
    CUDA_CHECK(cudaDeviceSynchronize());

    std::vector<int32_t> h_bl(R), h_cl(R), h_bc(R * MAX_SOL), h_bf(R * MAX_SOL), h_cc(R * MAX_SOL), h_cf(R * MAX_SOL);
    std::vector<int64_t> h_bs(R), h_cs(R);
    std::vector<uint64_t> h_mv(R);

    int64_t g_best_sc = -1000000000LL, g_corr_sc = -1000000000LL;
    int g_best_len = 0, g_corr_len = 0;
    std::vector<int> g_best_c, g_best_f, g_corr_c, g_corr_f;

    auto ts = std::chrono::steady_clock::now();
    double last_log = -99.0;
    int iters = 0, chunk = 4;
    while (true) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
        if (el >= sec_lim) break;
        float prog = std::min(1.0f, (float)(el / std::max(1.0, sec_lim)));
        hc1_search_kernel<DIM_Q><<<R, BLOCK_TH>>>(rm, ctx, chunk, R, K_corr_min, prog);
        CUDA_CHECK(cudaDeviceSynchronize());
        iters += chunk;
        CUDA_CHECK(cudaMemcpy(h_bs.data(), rm.best_score, R * sizeof(int64_t), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(h_cs.data(), rm.corr_score, R * sizeof(int64_t), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(h_bl.data(), rm.best_len, R * sizeof(int32_t), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(h_cl.data(), rm.corr_len, R * sizeof(int32_t), cudaMemcpyDeviceToHost));
        int bi = (int)(std::max_element(h_bs.begin(), h_bs.end()) - h_bs.begin());
        int ci = (int)(std::max_element(h_cs.begin(), h_cs.end()) - h_cs.begin());
        el = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
        bool imp = (h_bs[bi] > g_best_sc) || (h_cs[ci] > g_corr_sc);
        if (imp || el - last_log >= 20.0) {
            if (h_bs[bi] > g_best_sc) {
                CUDA_CHECK(cudaMemcpy(h_bc.data(), rm.best_c, (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyDeviceToHost));
                CUDA_CHECK(cudaMemcpy(h_bf.data(), rm.best_f, (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyDeviceToHost));
                g_best_sc = h_bs[bi]; g_best_len = h_bl[bi];
                g_best_c.assign(h_bc.begin() + bi * MAX_SOL, h_bc.begin() + bi * MAX_SOL + g_best_len);
                g_best_f.assign(h_bf.begin() + bi * MAX_SOL, h_bf.begin() + bi * MAX_SOL + g_best_len);
            }
            if (h_cs[ci] > g_corr_sc) {
                CUDA_CHECK(cudaMemcpy(h_cc.data(), rm.corr_c, (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyDeviceToHost));
                CUDA_CHECK(cudaMemcpy(h_cf.data(), rm.corr_f, (size_t)R * MAX_SOL * sizeof(int32_t), cudaMemcpyDeviceToHost));
                g_corr_sc = h_cs[ci]; g_corr_len = h_cl[ci];
                g_corr_c.assign(h_cc.begin() + ci * MAX_SOL, h_cc.begin() + ci * MAX_SOL + g_corr_len);
                g_corr_f.assign(h_cf.begin() + ci * MAX_SOL, h_cf.begin() + ci * MAX_SOL + g_corr_len);
            }
            CUDA_CHECK(cudaMemcpy(h_mv.data(), rm.moves_cnt, R * sizeof(uint64_t), cudaMemcpyDeviceToHost));
            uint64_t tot_m = std::accumulate(h_mv.begin(), h_mv.end(), 0ULL);
            printf("[%s t=%.1fs] it=%d | best_Score=%lld (K=%d, sum_vc=%lld) | corr_Score=%lld (K=%d, sum_vc=%lld) | moves=%llu\n",
                   tag, el, iters,
                   (long long)g_best_sc, g_best_len, (long long)(L_sz * g_best_len - g_best_sc),
                   (long long)g_corr_sc, g_corr_len, (long long)(g_corr_len > 0 ? L_sz * g_corr_len - g_corr_sc : 0),
                   (unsigned long long)tot_m);
            last_log = el;
        }
    }

    auto save_cf = [&](const std::string& fn, const std::vector<int>& cc, const std::vector<int>& cf) {
        std::ofstream out(out_dir + "/" + fn);
        for (size_t i = 0; i < cc.size(); ++i) out << cc[i] << " " << cf[i] << "\n";
    };
    save_cf(std::string(prefix) + "_best_cf.txt", g_best_c, g_best_f);
    if (!g_corr_c.empty()) save_cf(std::string(prefix) + "_corr_cf.txt", g_corr_c, g_corr_f);

    CUDA_CHECK(cudaFree(d_vc_by_fu)); CUDA_CHECK(cudaFree(d_coord_packed));
    CUDA_CHECK(cudaFree(d_sc)); CUDA_CHECK(cudaFree(d_sf)); CUDA_CHECK(cudaFree(d_sl));
    CUDA_CHECK(cudaFree(rm.pen)); CUDA_CHECK(cudaFree(rm.good_mask)); CUDA_CHECK(cudaFree(rm.near_mask));
    CUDA_CHECK(cudaFree(rm.sol_mask)); CUDA_CHECK(cudaFree(rm.slot_used));
    CUDA_CHECK(cudaFree(rm.slot_c)); CUDA_CHECK(cudaFree(rm.slot_f));
    CUDA_CHECK(cudaFree(rm.best_c)); CUDA_CHECK(cudaFree(rm.best_f));
    CUDA_CHECK(cudaFree(rm.best_len)); CUDA_CHECK(cudaFree(rm.best_score));
    CUDA_CHECK(cudaFree(rm.corr_c)); CUDA_CHECK(cudaFree(rm.corr_f));
    CUDA_CHECK(cudaFree(rm.corr_len)); CUDA_CHECK(cudaFree(rm.corr_score));
    CUDA_CHECK(cudaFree(rm.cur_len)); CUDA_CHECK(cudaFree(rm.cur_vc_sum));
    CUDA_CHECK(cudaFree(rm.rng_state)); CUDA_CHECK(cudaFree(rm.moves_cnt));
    printf("[%s-DONE] elapsed=%.2fs\n", tag, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    double sec10 = (argc > 1) ? std::atof(argv[1]) : 270.0;
    double sec8  = (argc > 2) ? std::atof(argv[2]) : 55.0;
    int R        = (argc > 3) ? std::atoi(argv[3]) : 64;
    std::string out_dir = (argc > 4) ? argv[4] : "/home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1";

    std::vector<int> gate1_seed;
    {
        std::ifstream in("/home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310/best_g310_cosets.txt");
        int x;
        while (in >> x) gate1_seed.push_back(x);
    }
    printf("[HOST] Loaded Gate 1 seed (%zu cosets). Running G310=%.1fs, G28=%.1fs, R=%d.\n",
           gate1_seed.size(), sec10, sec8, R);

    auto flav10 = build_g310_flavors();
    run_hc1_phase<7>("G310-HC1", 10, 3, 343, 823543, 398, sec10, R, flav10, gate1_seed, out_dir, "g310");

    auto flav8 = build_g28_flavors();
    std::vector<int> empty_seed;
    run_hc1_phase<6>("G28-HC1", 8, 2, 49, 117649, 263, sec8, R, flav8, empty_seed, out_dir, "g28");
    return 0;
}
