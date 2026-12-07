// Stage 19 Cycle 1 (Wedge A - @cat-ladder-forge)
// Factorized (u, m, v) AVX-512 Live-Perron Catalytic Engine v2
// ZERO dense CSR! Handles arbitrary catalyst H (nH <= 32, P = nH^2) and C_7^k (k = 1..5, nM = 7^k).
//
// Modes:
//   mode = 0: True randomized-tie max-cardinality MIS (alpha(H^c x C_7^k x H))
//   mode = 1: Ultra-fast Live-Perron Gradient Ascent (high-throughput symmetry breaking!)
//   mode = 2: Warm-start Diagonal-Melt + Direct-rho Polish (evaluates exact rho(M) on swaps)
//   mode = 3: Spatial-Cavity Fluid Melt + Direct-rho Metropolis (melts rigid k=4,5 crystals!)
//
// Compile (delete binary after run per Stage 19 hygiene!):
//   g++ -O3 -march=native -pthread -std=c++17 factorized_cat_avx512.cpp -o factorized_cat_avx512

#include <immintrin.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

static inline uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

static inline double rand_u01(uint64_t &s) {
    return (double)(xorshift64(s) >> 11) * (1.0 / 9007199254740992.0);
}

struct FactorizedGraph {
    int nH = 0, k = 0, nM = 0, P = 0, W = 0, NV = 0, deg_c7 = 0;
    std::vector<uint8_t> adj_H, closed_H, closed_Hc;
    std::vector<int32_t> c7_nbr;
    std::vector<uint8_t> c7_coords; // [nM * 8]
    std::vector<uint32_t> blk_mask; // [P * W]
    __m512i *add_vecs = nullptr;    // [P * W]
    std::vector<uint32_t> valid_mask;

    ~FactorizedGraph() { if (add_vecs) free(add_vecs); }

    void build(const std::vector<uint8_t> &H_adj, int nH_, int k_) {
        nH = nH_; k = k_;
        P = nH * nH;
        W = (P + 31) / 32;
        nM = 1; deg_c7 = 1;
        for (int i = 0; i < k; ++i) { nM *= 7; deg_c7 *= 3; }
        NV = nM * P;

        adj_H = H_adj;
        closed_H.assign(P, 0);
        closed_Hc.assign(P, 0);
        for (int i = 0; i < nH; ++i) {
            for (int j = 0; j < nH; ++j) {
                if (i == j) { closed_H[i * nH + j] = 1; closed_Hc[i * nH + j] = 1; }
                else if (adj_H[i * nH + j]) closed_H[i * nH + j] = 1;
                else closed_Hc[i * nH + j] = 1;
            }
        }

        c7_coords.assign((size_t)nM * 8, 0);
        for (int m = 0; m < nM; ++m) {
            int tmp = m;
            for (int j = k - 1; j >= 0; --j) {
                c7_coords[(size_t)m * 8 + j] = (uint8_t)(tmp % 7);
                tmp /= 7;
            }
        }
        c7_nbr.resize((size_t)nM * deg_c7);
        std::vector<int> deltas(deg_c7 * k);
        for (int d = 0; d < deg_c7; ++d) {
            int tmp = d;
            for (int j = k - 1; j >= 0; --j) {
                int r = tmp % 3;
                deltas[d * k + j] = (r == 0 ? 0 : (r == 1 ? 1 : 6));
                tmp /= 3;
            }
        }
        for (int m = 0; m < nM; ++m) {
            const uint8_t *mc = &c7_coords[(size_t)m * 8];
            int32_t *row = &c7_nbr[(size_t)m * deg_c7];
            for (int d = 0; d < deg_c7; ++d) {
                int m2 = 0;
                for (int j = 0; j < k; ++j) {
                    int c = mc[j] + deltas[d * k + j];
                    if (c >= 7) c -= 7;
                    m2 = m2 * 7 + c;
                }
                row[d] = m2;
            }
        }

        valid_mask.assign(W, 0u);
        for (int uv = 0; uv < P; ++uv) valid_mask[uv >> 5] |= (1u << (uv & 31));

        blk_mask.assign((size_t)P * W, 0u);
        if (posix_memalign((void**)&add_vecs, 64, (size_t)P * W * sizeof(__m512i)) != 0) exit(1);
        memset(add_vecs, 0, (size_t)P * W * sizeof(__m512i));
        uint16_t *av16 = reinterpret_cast<uint16_t*>(add_vecs);

        for (int u1 = 0; u1 < nH; ++u1) {
            for (int v1 = 0; v1 < nH; ++v1) {
                int uv1 = u1 * nH + v1;
                for (int u2 = 0; u2 < nH; ++u2) {
                    if (!closed_Hc[u1 * nH + u2]) continue;
                    for (int v2 = 0; v2 < nH; ++v2) {
                        if (!closed_H[v1 * nH + v2]) continue;
                        int uv2 = u2 * nH + v2;
                        blk_mask[(size_t)uv1 * W + (uv2 >> 5)] |= (1u << (uv2 & 31));
                        av16[((size_t)uv1 * W + (uv2 >> 5)) * 32 + (uv2 & 31)] = 1;
                    }
                }
            }
        }
    }

    inline bool c7_closed_adj(int m1, int m2) const {
        const uint8_t *a = &c7_coords[(size_t)m1 * 8];
        const uint8_t *b = &c7_coords[(size_t)m2 * 8];
        for (int j = 0; j < k; ++j) {
            int d = (int)a[j] - (int)b[j];
            if (d < 0) d = -d;
            if (d >= 2 && d <= 5) return false;
        }
        return true;
    }

    inline bool is_adj(int vid1, int vid2) const {
        if (vid1 == vid2) return false;
        int m1 = vid1 / P, uv1 = vid1 % P;
        int m2 = vid2 / P, uv2 = vid2 % P;
        if (!((blk_mask[(size_t)uv1 * W + (uv2 >> 5)] >> (uv2 & 31)) & 1u)) return false;
        return c7_closed_adj(m1, m2);
    }
};

static double fast_perron(const int32_t *M, int n, double *l, double *r, int iters = 35) {
    int tot = 0;
    for (int i = 0; i < n * n; ++i) tot += M[i];
    if (tot == 0) {
        for (int i = 0; i < n; ++i) l[i] = r[i] = 1.0 / n;
        return 0.0;
    }
    double tmp[32];
    double norm = 0.0;
    for (int i = 0; i < n; ++i) { r[i] = 1.0 + 0.013 * (i + 1); norm += r[i]; }
    double inv_n = 1.0 / norm;
    for (int i = 0; i < n; ++i) r[i] *= inv_n;

    for (int it = 0; it < iters; ++it) {
        double s = 0.0;
        for (int i = 0; i < n; ++i) {
            double acc = 0.5 * r[i];
            const int32_t *row = M + i * n;
            for (int j = 0; j < n; ++j) acc += row[j] * r[j];
            tmp[i] = acc; s += acc;
        }
        if (s < 1e-15) break;
        double inv = 1.0 / s;
        for (int i = 0; i < n; ++i) r[i] = tmp[i] * inv;
    }
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; ++i) {
        double acc = 0.0;
        const int32_t *row = M + i * n;
        for (int j = 0; j < n; ++j) acc += row[j] * r[j];
        num += r[i] * acc; den += r[i] * r[i];
    }
    double rho = (den > 1e-18) ? (num / den) : 0.0;

    norm = 0.0;
    for (int i = 0; i < n; ++i) { l[i] = 1.0 + 0.017 * (n - i); norm += l[i]; }
    inv_n = 1.0 / norm;
    for (int i = 0; i < n; ++i) l[i] *= inv_n;
    for (int it = 0; it < iters; ++it) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) {
            double acc = 0.5 * l[j];
            for (int i = 0; i < n; ++i) acc += M[i * n + j] * l[i];
            tmp[j] = acc; s += acc;
        }
        if (s < 1e-15) break;
        double inv = 1.0 / s;
        for (int j = 0; j < n; ++j) l[j] = tmp[j] * inv;
    }
    double lMr = 0.0, lr = 0.0;
    for (int i = 0; i < n; ++i) {
        lr += l[i] * r[i];
        double acc = 0.0;
        const int32_t *row = M + i * n;
        for (int j = 0; j < n; ++j) acc += row[j] * r[j];
        lMr += l[i] * acc;
    }
    if (lr > 1e-8) rho = lMr / lr;
    return rho;
}

static inline double fast_rho_only(const int32_t *M, int n, const double *r_warm) {
    double r[32], tmp[32];
    double s = 0.0;
    for (int i = 0; i < n; ++i) { r[i] = r_warm[i] + 1e-4; s += r[i]; }
    double inv = 1.0 / s;
    for (int i = 0; i < n; ++i) r[i] *= inv;
    for (int it = 0; it < 16; ++it) {
        s = 0.0;
        for (int i = 0; i < n; ++i) {
            double acc = 0.5 * r[i];
            const int32_t *row = M + i * n;
            for (int j = 0; j < n; ++j) acc += row[j] * r[j];
            tmp[i] = acc; s += acc;
        }
        if (s < 1e-15) return 0.0;
        inv = 1.0 / s;
        for (int i = 0; i < n; ++i) r[i] = tmp[i] * inv;
    }
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; ++i) {
        double acc = 0.0;
        const int32_t *row = M + i * n;
        for (int j = 0; j < n; ++j) acc += row[j] * r[j];
        num += r[i] * acc; den += r[i] * r[i];
    }
    return (den > 1e-18) ? (num / den) : 0.0;
}

static bool verify_indep(const FactorizedGraph &g, const std::vector<int32_t> &sol) {
    int sz = (int)sol.size();
    for (int i = 0; i < sz; ++i) {
        if (sol[i] < 0 || sol[i] >= g.NV) return false;
        for (int j = i + 1; j < sz; ++j) {
            if (sol[i] == sol[j] || g.is_adj(sol[i], sol[j])) return false;
        }
    }
    return true;
}

struct WorkerState {
    const FactorizedGraph &g;
    __m512i *cnt = nullptr;
    std::vector<uint32_t> in_S_bits;
    std::vector<int32_t> members, pos_in_S, free_list, pos_free;
    int32_t M[1024];

    WorkerState(const FactorizedGraph &g_)
        : g(g_), in_S_bits((size_t)g_.nM * g_.W, 0u),
          pos_in_S(g_.NV, -1), pos_free(g_.NV, -1) {
        if (posix_memalign((void**)&cnt, 64, (size_t)g.nM * g.W * sizeof(__m512i)) != 0) exit(1);
        members.reserve(4096);
        free_list.reserve(g.NV);
        reset();
    }
    ~WorkerState() { if (cnt) free(cnt); }

    inline uint16_t get_cnt(int m, int uv) const {
        return reinterpret_cast<const uint16_t*>(&cnt[(size_t)m * g.W + (uv >> 5)])[uv & 31];
    }
    inline bool is_in_S(int m, int uv) const {
        return (in_S_bits[(size_t)m * g.W + (uv >> 5)] >> (uv & 31)) & 1u;
    }
    inline void free_add(int vid) {
        if (pos_free[vid] == -1) { pos_free[vid] = (int)free_list.size(); free_list.push_back(vid); }
    }
    inline void free_rem(int vid) {
        int p = pos_free[vid];
        if (p != -1) {
            int last = free_list.back();
            free_list[p] = last; pos_free[last] = p;
            free_list.pop_back(); pos_free[vid] = -1;
        }
    }
    void reset() {
        memset(cnt, 0, (size_t)g.nM * g.W * sizeof(__m512i));
        std::fill(in_S_bits.begin(), in_S_bits.end(), 0u);
        std::fill(pos_in_S.begin(), pos_in_S.end(), -1);
        memset(M, 0, sizeof(M));
        members.clear(); free_list.clear();
        for (int v = 0; v < g.NV; ++v) { pos_free[v] = v; free_list.push_back(v); }
    }

    inline void add_v(int vid) {
        int m = vid / g.P, uv = vid % g.P;
        int uv_w = uv >> 5, uv_b = uv & 31;
        in_S_bits[(size_t)m * g.W + uv_w] |= (1u << uv_b);
        free_rem(vid);
        pos_in_S[vid] = (int)members.size();
        members.push_back(vid);
        M[uv] += 1;

        const __m512i zero_v = _mm512_setzero_si512();
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        const __m512i *av = &g.add_vecs[(size_t)uv * g.W];
        const uint32_t *bm = &g.blk_mask[(size_t)uv * g.W];

        if (g.W == 1) {
            const __m512i av0 = av[0];
            const uint32_t bm0 = bm[0];
            for (int i = 0; i < g.deg_c7; ++i) {
                int m2 = nbrs[i];
                __m512i cur = _mm512_load_si512(&cnt[m2]);
                uint32_t wz = (uint32_t)_mm512_cmpeq_epi16_mask(cur, zero_v);
                _mm512_store_si512(&cnt[m2], _mm512_add_epi16(cur, av0));
                uint32_t lost = wz & bm0;
                if (__builtin_expect(lost != 0u, 0)) {
                    if (m2 == m) lost &= ~(1u << uv_b);
                    int base = m2 * g.P;
                    while (lost) { int b = __builtin_ctz(lost); lost &= lost - 1; free_rem(base + b); }
                }
            }
        } else {
            for (int i = 0; i < g.deg_c7; ++i) {
                int m2 = nbrs[i];
                int base = m2 * g.P;
                __m512i *cptr = &cnt[(size_t)m2 * g.W];
                for (int w = 0; w < g.W; ++w) {
                    __m512i cur = _mm512_load_si512(&cptr[w]);
                    uint32_t wz = (uint32_t)_mm512_cmpeq_epi16_mask(cur, zero_v);
                    _mm512_store_si512(&cptr[w], _mm512_add_epi16(cur, av[w]));
                    uint32_t lost = wz & bm[w];
                    if (__builtin_expect(lost != 0u, 0)) {
                        if (m2 == m && w == uv_w) lost &= ~(1u << uv_b);
                        int wbase = base + (w << 5);
                        while (lost) { int b = __builtin_ctz(lost); lost &= lost - 1; free_rem(wbase + b); }
                    }
                }
            }
        }
        reinterpret_cast<uint16_t*>(&cnt[(size_t)m * g.W + uv_w])[uv_b] -= 1;
    }

    inline void rem_v(int vid) {
        int m = vid / g.P, uv = vid % g.P;
        int uv_w = uv >> 5, uv_b = uv & 31;
        in_S_bits[(size_t)m * g.W + uv_w] &= ~(1u << uv_b);
        int p = pos_in_S[vid]; int last = members.back();
        members[p] = last; pos_in_S[last] = p; members.pop_back(); pos_in_S[vid] = -1;
        M[uv] -= 1;
        reinterpret_cast<uint16_t*>(&cnt[(size_t)m * g.W + uv_w])[uv_b] += 1;

        const __m512i zero_v = _mm512_setzero_si512();
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        const __m512i *av = &g.add_vecs[(size_t)uv * g.W];
        const uint32_t *bm = &g.blk_mask[(size_t)uv * g.W];

        if (g.W == 1) {
            const __m512i av0 = av[0];
            const uint32_t bm0 = bm[0];
            for (int i = 0; i < g.deg_c7; ++i) {
                int m2 = nbrs[i];
                __m512i nxt = _mm512_sub_epi16(_mm512_load_si512(&cnt[m2]), av0);
                _mm512_store_si512(&cnt[m2], nxt);
                uint32_t freed = (uint32_t)_mm512_cmpeq_epi16_mask(nxt, zero_v) & bm0 & ~in_S_bits[m2];
                if (__builtin_expect(freed != 0u, 0)) {
                    int base = m2 * g.P;
                    while (freed) { int b = __builtin_ctz(freed); freed &= freed - 1; free_add(base + b); }
                }
            }
        } else {
            for (int i = 0; i < g.deg_c7; ++i) {
                int m2 = nbrs[i];
                int base = m2 * g.P;
                __m512i *cptr = &cnt[(size_t)m2 * g.W];
                for (int w = 0; w < g.W; ++w) {
                    __m512i nxt = _mm512_sub_epi16(_mm512_load_si512(&cptr[w]), av[w]);
                    _mm512_store_si512(&cptr[w], nxt);
                    uint32_t freed = (uint32_t)_mm512_cmpeq_epi16_mask(nxt, zero_v) & bm[w] & ~in_S_bits[(size_t)m2 * g.W + w];
                    if (__builtin_expect(freed != 0u, 0)) {
                        int wbase = base + (w << 5);
                        while (freed) { int b = __builtin_ctz(freed); freed &= freed - 1; free_add(wbase + b); }
                    }
                }
            }
        }
        if (get_cnt(m, uv) == 0) free_add(vid);
    }

    inline void gather_one_cands(int vid, std::vector<int32_t> &out) const {
        out.clear();
        int m = vid / g.P, uv = vid % g.P;
        const __m512i one_v = _mm512_set1_epi16(1);
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        const uint32_t *bm = &g.blk_mask[(size_t)uv * g.W];

        if (g.W == 1) {
            const uint32_t bm0 = bm[0];
            for (int i = 0; i < g.deg_c7; ++i) {
                int m2 = nbrs[i];
                uint32_t ones = (uint32_t)_mm512_cmpeq_epi16_mask(_mm512_load_si512(&cnt[m2]), one_v) & bm0 & ~in_S_bits[m2];
                if (__builtin_expect(ones != 0u, 0)) {
                    int base = m2 * g.P;
                    while (ones) { int b = __builtin_ctz(ones); ones &= ones - 1; out.push_back(base + b); }
                }
            }
        } else {
            for (int i = 0; i < g.deg_c7; ++i) {
                int m2 = nbrs[i];
                int base = m2 * g.P;
                const __m512i *cptr = &cnt[(size_t)m2 * g.W];
                for (int w = 0; w < g.W; ++w) {
                    uint32_t ones = (uint32_t)_mm512_cmpeq_epi16_mask(_mm512_load_si512(&cptr[w]), one_v) & bm[w] & ~in_S_bits[(size_t)m2 * g.W + w];
                    if (__builtin_expect(ones != 0u, 0)) {
                        int wbase = base + (w << 5);
                        while (ones) { int b = __builtin_ctz(ones); ones &= ones - 1; out.push_back(wbase + b); }
                    }
                }
            }
        }
    }

    inline void gather_blockers(int vid, std::vector<int32_t> &out) const {
        out.clear();
        int m = vid / g.P, uv = vid % g.P;
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        const uint32_t *bm = &g.blk_mask[(size_t)uv * g.W];
        if (g.W == 1) {
            const uint32_t bm0 = bm[0];
            for (int i = 0; i < g.deg_c7; ++i) {
                int m2 = nbrs[i];
                uint32_t hits = in_S_bits[m2] & bm0;
                if (__builtin_expect(hits != 0u, 0)) {
                    int base = m2 * g.P;
                    while (hits) { int b = __builtin_ctz(hits); hits &= hits - 1; out.push_back(base + b); }
                }
            }
        } else {
            for (int i = 0; i < g.deg_c7; ++i) {
                int m2 = nbrs[i];
                int base = m2 * g.P;
                for (int w = 0; w < g.W; ++w) {
                    uint32_t hits = in_S_bits[(size_t)m2 * g.W + w] & bm[w];
                    if (__builtin_expect(hits != 0u, 0)) {
                        int wbase = base + (w << 5);
                        while (hits) { int b = __builtin_ctz(hits); hits &= hits - 1; out.push_back(wbase + b); }
                    }
                }
            }
        }
    }
};

struct ThreadResult {
    std::vector<int32_t> best_card_sol;
    std::vector<int32_t> best_rho_sol;
    double best_rho = 0.0;
    uint64_t moves = 0;
};

static void run_worker(
    int tid, const FactorizedGraph &g,
    const std::vector<double> &init_W_uv,
    const std::vector<std::vector<int32_t>> &init_seeds,
    int mode, // 0=card, 1=fast-live-perron, 2=direct-rho-melt, 3=spatial-cavity-melt
    double secs, uint64_t seed,
    ThreadResult &res
) {
    WorkerState st(g);
    uint64_t rng = seed ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);
    xorshift64(rng);

    const int nH = g.nH, P = g.P;
    std::vector<double> W_uv = init_W_uv;
    double l_vec[32], r_vec[32];
    for (int i = 0; i < nH; ++i) l_vec[i] = r_vec[i] = 1.0 / nH;

    std::vector<int32_t> one_cands, blk_buf, backup_sol, cav_rm;
    one_cands.reserve(512); blk_buf.reserve(64); backup_sol.reserve(4096); cav_rm.reserve(256);

    auto t_start = std::chrono::steady_clock::now();
    uint64_t total_moves = 0;

    auto greedy_fill = [&](double noise_scale) {
        while (!st.free_list.empty()) {
            int nfree = (int)st.free_list.size();
            int best_v;
            if (mode == 0) {
                best_v = st.free_list[xorshift64(rng) % nfree];
            } else {
                int k_samp = std::min(nfree, (nfree > 64) ? 28 : nfree);
                best_v = st.free_list[xorshift64(rng) % nfree];
                double best_sc = -1e18;
                for (int i = 0; i < k_samp; ++i) {
                    int v = (nfree <= 28) ? st.free_list[i] : st.free_list[xorshift64(rng) % nfree];
                    double sc = W_uv[v % P] * (1.0 + noise_scale * rand_u01(rng));
                    if (sc > best_sc) { best_sc = sc; best_v = v; }
                }
            }
            st.add_v(best_v);
            total_moves++;
        }
    };

    auto record = [&]() {
        if (st.members.size() > res.best_card_sol.size()) {
            res.best_card_sol = st.members;
        }
        double rho = fast_perron(st.M, nH, l_vec, r_vec, 35);
        if (rho > res.best_rho + 1e-9 ||
            (std::abs(rho - res.best_rho) <= 1e-9 && st.members.size() > res.best_rho_sol.size())) {
            res.best_rho = rho;
            res.best_rho_sol = st.members;
        }
        return rho;
    };

    auto load_seed_with_melt = [&](const std::vector<int32_t> &s, double melt_frac) {
        st.reset();
        for (int v : s) {
            int uv = v % P;
            int u = uv / nH, vv = uv % nH;
            double p_drop = melt_frac * ((u == vv) ? 1.45 : 0.65);
            if (melt_frac <= 0.0 || rand_u01(rng) >= p_drop) {
                int m = v / P;
                if (!st.is_in_S(m, uv) && st.get_cnt(m, uv) == 0) st.add_v(v);
            }
        }
        greedy_fill(0.20);
    };

    // Thread-diverse initialization
    if (!init_seeds.empty() && (mode >= 2 || tid < (int)init_seeds.size() || (tid % 2 == 0))) {
        const auto &sd = init_seeds[tid % init_seeds.size()];
        const double mf[8] = {0.0, 0.04, 0.10, 0.18, 0.30, 0.45, 0.65, 0.85};
        double melt = (mode >= 2) ? mf[tid & 7] : ((tid == 0) ? 0.0 : 0.12 * (tid % 4));
        load_seed_with_melt(sd, melt);
    } else {
        if (tid > 0 && mode != 0) {
            for (int i = 0; i < P; ++i) W_uv[i] = init_W_uv[i] * (0.45 + 1.1 * rand_u01(rng));
        }
        greedy_fill(0.35);
    }

    double cur_rho = record();
    int stall = 0, iter = 0;

    while (true) {
        if ((iter & 255) == 0) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (el >= secs) break;
        }
        iter++;

        // Refresh Live-Perron weights periodically
        if (mode != 0 && (iter & 127) == 0) {
            cur_rho = record();
            double alpha_blend = (tid % 2 == 0) ? 0.85 : 0.65;
            double eps = (tid % 4 == 0) ? 0.006 : 0.03;
            double mx = 1e-12;
            for (int u = 0; u < nH; ++u)
                for (int v = 0; v < nH; ++v) {
                    double val = (l_vec[u] + eps) * (r_vec[v] + eps);
                    if (val > mx) mx = val;
                }
            for (int i = 0; i < P; ++i) {
                int u = i / nH, v = i % nH;
                double pw = (l_vec[u] + eps) * (r_vec[v] + eps) / mx;
                W_uv[i] = alpha_blend * pw + (1.0 - alpha_blend) * init_W_uv[i];
            }
        }

        if (!st.free_list.empty()) {
            greedy_fill(0.12);
            if (mode == 0) {
                if (st.members.size() >= res.best_card_sol.size()) cur_rho = record();
            } else {
                cur_rho = record();
            }
            continue;
        }

        int sz = (int)st.members.size();
        if (sz == 0) { greedy_fill(0.2); continue; }

        int u = st.members[xorshift64(rng) % sz];
        if (mode != 0 && (iter & 3) == 0) {
            double wu = W_uv[u % P];
            for (int t = 0; t < 3; ++t) {
                int u2 = st.members[xorshift64(rng) % sz];
                double w2 = W_uv[u2 % P];
                if (w2 < wu) { u = u2; wu = w2; }
            }
        }
        int uv_u = u % P;
        double wu = W_uv[uv_u];

        st.gather_one_cands(u, one_cands);
        int nc = (int)one_cands.size();
        bool moved = false;

        if (nc >= 2) {
            int best_a = -1, best_b = -1;
            double best_score = (mode == 0) ? 0.0 : -1e-9;
            int ties = 0;
            if (nc <= 32) {
                for (int i = 0; i < nc; ++i) {
                    int a = one_cands[i];
                    double wa = W_uv[a % P];
                    for (int j = i + 1; j < nc; ++j) {
                        int b = one_cands[j];
                        if (!g.is_adj(a, b)) {
                            double gain = wa + W_uv[b % P] - wu;
                            if (gain > best_score + 1e-12) {
                                best_score = gain; best_a = a; best_b = b; ties = 1;
                            } else if (std::abs(gain - best_score) <= 1e-12 && best_a != -1) {
                                ties++;
                                if ((xorshift64(rng) % (uint64_t)ties) == 0) { best_a = a; best_b = b; }
                            }
                        }
                    }
                }
            } else {
                for (int t = 0; t < 180; ++t) {
                    int a = one_cands[xorshift64(rng) % nc];
                    int b = one_cands[xorshift64(rng) % nc];
                    if (a != b && !g.is_adj(a, b)) {
                        double gain = W_uv[a % P] + W_uv[b % P] - wu;
                        if (gain > best_score + 1e-12) {
                            best_score = gain; best_a = a; best_b = b; ties = 1;
                        } else if (std::abs(gain - best_score) <= 1e-12 && best_a != -1) {
                            ties++;
                            if ((xorshift64(rng) % (uint64_t)ties) == 0) { best_a = a; best_b = b; }
                        }
                    }
                }
            }
            if (best_a != -1) {
                st.rem_v(u); st.add_v(best_a); st.add_v(best_b);
                greedy_fill(0.05);
                total_moves += 3; moved = true; stall = 0;
                if (mode == 0) {
                    if (st.members.size() >= res.best_card_sol.size()) cur_rho = record();
                } else {
                    cur_rho = record();
                }
            }
        }

        if (!moved && nc >= 1) {
            if (mode == 0) {
                // Pure random plateau walk!
                int a = one_cands[xorshift64(rng) % nc];
                st.rem_v(u); st.add_v(a);
                total_moves += 2; stall++;
            } else if (mode == 2 && nH <= 17 && (iter & 1) == 0) {
                // Direct-rho polish on (1,1)-swaps
                int tries = std::min(nc, 16);
                int best_a = one_cands[xorshift64(rng) % nc];
                double best_val = -1e18;
                int ties = 0;
                st.M[uv_u] -= 1;
                for (int t = 0; t < tries; ++t) {
                    int a = one_cands[(nc <= 16) ? t : (xorshift64(rng) % nc)];
                    int uv_a = a % P;
                    st.M[uv_a] += 1;
                    double nr = fast_rho_only(st.M, nH, r_vec);
                    st.M[uv_a] -= 1;
                    double sc = nr + 1e-4 * W_uv[uv_a];
                    if (sc > best_val + 1e-9) { best_val = sc; best_a = a; ties = 1; }
                    else if (std::abs(sc - best_val) <= 1e-9) {
                        ties++;
                        if ((xorshift64(rng) % (uint64_t)ties) == 0) best_a = a;
                    }
                }
                st.M[uv_u] += 1;
                double dr = (best_val - 1e-4 * W_uv[best_a % P]) - cur_rho;
                double temp = 0.004 * std::max(cur_rho, 1.0);
                if (dr >= -1e-7 || rand_u01(rng) < std::exp(dr / temp)) {
                    st.rem_v(u); st.add_v(best_a); total_moves += 2;
                    if (dr > 1e-6) { stall = 0; cur_rho = record(); }
                    else stall++;
                } else stall++;
            } else {
                // Fast Perron-gradient (1,1)-swap with randomized tie-breaking!
                int tries = std::min(nc, 16);
                int best_a = one_cands[xorshift64(rng) % nc];
                double best_wa = -1e18;
                int ties = 0;
                for (int t = 0; t < tries; ++t) {
                    int a = one_cands[(nc <= 16) ? t : (xorshift64(rng) % nc)];
                    double wa = W_uv[a % P];
                    if (wa > best_wa + 1e-12) { best_wa = wa; best_a = a; ties = 1; }
                    else if (std::abs(wa - best_wa) <= 1e-12) {
                        ties++;
                        if ((xorshift64(rng) % (uint64_t)ties) == 0) best_a = a;
                    }
                }
                double temp = 0.04;
                if (best_wa >= wu - 1e-9 || rand_u01(rng) < std::exp((best_wa - wu) / temp)) {
                    st.rem_v(u); st.add_v(best_a); total_moves += 2;
                    if (best_wa > wu + 1e-9) {
                        stall = 0;
                        if ((iter & 7) == 0) cur_rho = record();
                    } else stall++;
                } else stall++;
            }
        } else if (!moved) {
            stall++;
        }

        // Kick / Ruin-and-Recreate / Spatial-Cavity Fluid Melt
        int stall_th = (mode == 3) ? 40 : 64;
        if (stall >= stall_th) {
            stall = 0;
            if (mode == 3) {
                // SPATIAL-CAVITY FLUID MELT (for k=4, 5 rigid crystals!)
                double prev_rho = cur_rho;
                size_t prev_sz = st.members.size();
                backup_sol = st.members;

                // Pick a localized spatial pocket in Z_7^k:
                // Strategy A (50%): 2-slice slab along 1 or 2 coordinates (radius 1..2 around center m0)
                // Strategy B (50%): Remove 8..28 members spatially close to a random member u0 in Z_7^k!
                int m0 = (int)(xorshift64(rng) % g.nM);
                const uint8_t *c0 = &g.c7_coords[(size_t)m0 * 8];
                int max_rm = 10 + (int)(xorshift64(rng) % (g.k >= 5 ? 30 : 20));
                cav_rm.clear();
                int rad = (g.k >= 5) ? 2 : 1;
                int n_axes = (g.k >= 5) ? 3 : 2;
                int ax0 = (int)(xorshift64(rng) % g.k);
                for (int v : st.members) {
                    int mv = v / P;
                    const uint8_t *cv = &g.c7_coords[(size_t)mv * 8];
                    bool inside = true;
                    for (int t = 0; t < n_axes; ++t) {
                        int ax = (ax0 + t) % g.k;
                        int d = (int)cv[ax] - (int)c0[ax];
                        if (d < 0) d = -d;
                        if (d > 3) d = 7 - d;
                        if (d > rad) { inside = false; break; }
                    }
                    if (inside) cav_rm.push_back(v);
                }
                if ((int)cav_rm.size() > max_rm) {
                    // Shuffle prefix and keep max_rm
                    for (int i = 0; i < max_rm; ++i) {
                        int j = i + (int)(xorshift64(rng) % (cav_rm.size() - i));
                        std::swap(cav_rm[i], cav_rm[j]);
                    }
                    cav_rm.resize(max_rm);
                }
                for (int v : cav_rm) { st.rem_v(v); total_moves++; }

                // Seed 1..3 high-W off-diagonal vertices inside the melted cavity!
                if (!st.free_list.empty()) {
                    for (int inj = 0; inj < 2 && !st.free_list.empty(); ++inj) {
                        int best_v = -1; double best_sc = -1e18;
                        int nf = (int)st.free_list.size();
                        int ns = std::min(nf, 40);
                        for (int t = 0; t < ns; ++t) {
                            int v = st.free_list[xorshift64(rng) % nf];
                            int uv = v % P;
                            double sc = W_uv[uv] * ((uv / nH != uv % nH) ? 1.25 : 0.85);
                            if (sc > best_sc) { best_sc = sc; best_v = v; }
                        }
                        if (best_v != -1) { st.add_v(best_v); total_moves++; }
                    }
                }
                greedy_fill(0.18);
                // Quick local polish (24 steps) inside the newly recrystallized state
                for (int pl = 0; pl < 24 && !st.members.empty(); ++pl) {
                    int pu = st.members[xorshift64(rng) % st.members.size()];
                    st.gather_one_cands(pu, one_cands);
                    int pnc = (int)one_cands.size();
                    if (pnc >= 2) {
                        int ba = -1, bb = -1; double bg = -1e-9;
                        for (int t = 0; t < std::min(pnc * pnc, 64); ++t) {
                            int a = one_cands[xorshift64(rng) % pnc];
                            int b = one_cands[xorshift64(rng) % pnc];
                            if (a != b && !g.is_adj(a, b)) {
                                double gn = W_uv[a % P] + W_uv[b % P] - W_uv[pu % P];
                                if (gn > bg) { bg = gn; ba = a; bb = b; }
                            }
                        }
                        if (ba != -1) { st.rem_v(pu); st.add_v(ba); st.add_v(bb); greedy_fill(0.05); total_moves += 3; }
                    }
                }
                double new_rho = record();
                // Metropolis acceptance on TRUE rho(M)!
                double T_cav = (tid < 4) ? (0.0015 * prev_rho) : (0.006 * prev_rho);
                bool accept = (new_rho >= prev_rho - 1e-7) ||
                              (new_rho >= prev_rho - 0.002 * prev_rho && st.members.size() > prev_sz) ||
                              (rand_u01(rng) < std::exp((new_rho - prev_rho) / std::max(T_cav, 1e-4)));
                if (accept) {
                    cur_rho = new_rho;
                } else {
                    st.reset();
                    for (int v : backup_sol) st.add_v(v);
                    cur_rho = prev_rho;
                }
            } else {
                // Standard multi-vertex blocker kick (matches & speeds up Stage 18!)
                int kicks = 1 + (int)(xorshift64(rng) % 3);
                for (int kk = 0; kk < kicks; ++kk) {
                    int best_v = -1; double best_sc = -1e18;
                    for (int t = 0; t < 32; ++t) {
                        int v = (int)(xorshift64(rng) % g.NV);
                        int m = v / P, uv = v % P;
                        if (st.is_in_S(m, uv)) continue;
                        double sc = W_uv[uv] / (0.6 + (double)st.get_cnt(m, uv));
                        if (sc > best_sc) { best_sc = sc; best_v = v; }
                    }
                    if (best_v != -1) {
                        st.gather_blockers(best_v, blk_buf);
                        for (int w : blk_buf) { st.rem_v(w); total_moves++; }
                        st.add_v(best_v); total_moves++;
                    }
                }
                greedy_fill(0.25);
                cur_rho = record();

                if ((iter % 4096 == 0) && (tid >= 4)) {
                    if (mode == 2 && !res.best_rho_sol.empty()) {
                        load_seed_with_melt(res.best_rho_sol, 0.12 + 0.20 * rand_u01(rng));
                    } else {
                        st.reset();
                        if (mode != 0) {
                            for (int i = 0; i < P; ++i)
                                W_uv[i] = init_W_uv[i] * (0.4 + 1.2 * rand_u01(rng));
                        }
                        greedy_fill(0.50);
                    }
                    cur_rho = record();
                }
            }
        }
    }
    res.moves = total_moves;
}

int main(int argc, char **argv) {
    if (argc < 10) {
        fprintf(stderr, "Usage: %s <H_adj.bin> <k> <w_uv.bin|unif> <seed.bin|none> <out.bin> <nH> <mode:0..3> <threads<=8> <secs> [rng]\n", argv[0]);
        return 1;
    }
    std::string h_path = argv[1];
    int k = std::atoi(argv[2]);
    std::string w_path = argv[3];
    std::string s_path = argv[4];
    std::string out_path = argv[5];
    int nH = std::atoi(argv[6]);
    int mode = std::atoi(argv[7]);
    int nthreads = std::min(8, std::max(1, std::atoi(argv[8])));
    double secs = std::atof(argv[9]);
    uint64_t seed = (argc >= 11) ? std::strtoull(argv[10], nullptr, 10) : 1901ULL;

    std::vector<uint8_t> H_adj((size_t)nH * nH);
    { std::ifstream hf(h_path, std::ios::binary); hf.read((char*)H_adj.data(), (size_t)nH * nH); }

    FactorizedGraph g;
    g.build(H_adj, nH, k);

    std::vector<double> init_W((size_t)g.P, 1.0);
    if (w_path != "unif") {
        std::ifstream wf(w_path, std::ios::binary);
        wf.read((char*)init_W.data(), (size_t)g.P * sizeof(double));
    }

    std::vector<std::vector<int32_t>> init_seeds;
    if (s_path != "none") {
        std::ifstream sf(s_path, std::ios::binary);
        uint32_t ns = 0; sf.read((char*)&ns, 4);
        init_seeds.resize(ns);
        for (uint32_t i = 0; i < ns; ++i) {
            uint32_t l = 0; sf.read((char*)&l, 4);
            init_seeds[i].resize(l);
            sf.read((char*)init_seeds[i].data(), (size_t)l * 4);
        }
    }

    std::vector<ThreadResult> results(nthreads);
    std::vector<std::thread> threads;
    for (int t = 0; t < nthreads; ++t)
        threads.emplace_back(run_worker, t, std::cref(g), std::cref(init_W), std::cref(init_seeds),
                             mode, secs, seed + (uint64_t)t * 10007ULL, std::ref(results[t]));
    for (auto &th : threads) th.join();

    uint64_t tot_moves = 0;
    std::vector<std::vector<int32_t>> pack;
    for (int t = 0; t < nthreads; ++t) {
        tot_moves += results[t].moves;
        if (!results[t].best_card_sol.empty()) {
            if (!verify_indep(g, results[t].best_card_sol)) { fprintf(stderr, "FATAL CONFLICT card t=%d!\n", t); return 2; }
            pack.push_back(results[t].best_card_sol);
        }
        if (!results[t].best_rho_sol.empty()) {
            if (!verify_indep(g, results[t].best_rho_sol)) { fprintf(stderr, "FATAL CONFLICT rho t=%d!\n", t); return 2; }
            pack.push_back(results[t].best_rho_sol);
        }
    }

    std::ofstream of(out_path, std::ios::binary);
    uint32_t np = (uint32_t)pack.size();
    of.write((char*)&np, 4);
    for (const auto &s : pack) {
        uint32_t l = (uint32_t)s.size();
        of.write((char*)&l, 4);
        of.write((char*)s.data(), (size_t)l * 4);
    }
    fprintf(stderr, "[AVX512-v2 nH=%d k=%d NV=%d W=%d mode=%d] moves=%.2fM exported=%u\n",
            nH, k, g.NV, g.W, mode, tot_moves / 1e6, np);
    return 0;
}
