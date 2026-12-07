// Stage 19 Cycle 1 (Wedge A - @cat-ladder-forge)
// Exact Bipartite VL-CAT-JOIN AVX-512 Engine: maximizes rho(M_1 * M_2) directly!
// Searches E_1 in I(H_L^c x C_7^k x H_R) for arbitrary H_L, H_R (nL, nR <= 16) and fixed companion matrix M_2!
// Specifically engineered for:
//   (1) C_7 -> C_7^c -> C_7 at (k1, k2) = (2, 3) [k=5, NV=2,401, starts at J_7 => rho=367.000, W26^5=367.549!]
//   (2) C_7 -> C_7^c -> C_7 at (k1, k2) = (3, 3) [k=6, NV=16,807, starts at 147+, W26^6=1,197.784!]
//   (3) Alternating M_2 optimization in C_7^5 (NV=16,807, H_L=C_7^c, H_R=C_7 => C_7 x C_7^3 x C_7 = C_7^5!)
//
// Compile (delete binary after run):
//   g++ -O3 -march=native -pthread -std=c++17 vlcat_bipartite_avx512.cpp -o vlcat_bipartite_avx512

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

struct BipGraph {
    int nL = 0, nR = 0, k = 0, nM = 0, P = 0, W = 0, NV = 0, deg_c7 = 0;
    std::vector<int32_t> c7_nbr;
    std::vector<uint8_t> c7_coords;
    std::vector<uint32_t> blk_mask; // [P * W]
    __m512i *add_vecs = nullptr;    // [P * W]

    ~BipGraph() { if (add_vecs) free(add_vecs); }

    // Left factor graph is GL (closed adj = GL + I), right factor graph is GR (closed adj = GR + I)
    // For VL-CAT-JOIN step H_A -> H_B: pass GL = H_A^c, GR = H_B!
    void build(const std::vector<uint8_t> &GL, int nL_, const std::vector<uint8_t> &GR, int nR_, int k_) {
        nL = nL_; nR = nR_; k = k_;
        P = nL * nR;
        W = (P + 31) / 32;
        nM = 1; deg_c7 = 1;
        for (int i = 0; i < k; ++i) { nM *= 7; deg_c7 *= 3; }
        NV = nM * P;

        c7_coords.assign((size_t)nM * 8, 0);
        for (int m = 0; m < nM; ++m) {
            int tmp = m;
            for (int j = k - 1; j >= 0; --j) { c7_coords[(size_t)m * 8 + j] = (uint8_t)(tmp % 7); tmp /= 7; }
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

        blk_mask.assign((size_t)P * W, 0u);
        if (posix_memalign((void**)&add_vecs, 64, (size_t)P * W * sizeof(__m512i)) != 0) exit(1);
        memset(add_vecs, 0, (size_t)P * W * sizeof(__m512i));
        uint16_t *av16 = reinterpret_cast<uint16_t*>(add_vecs);
        for (int u1 = 0; u1 < nL; ++u1)
            for (int v1 = 0; v1 < nR; ++v1) {
                int uv1 = u1 * nR + v1;
                for (int u2 = 0; u2 < nL; ++u2) {
                    if (u1 != u2 && !GL[u1 * nL + u2]) continue;
                    for (int v2 = 0; v2 < nR; ++v2) {
                        if (v1 != v2 && !GR[v1 * nR + v2]) continue;
                        int uv2 = u2 * nR + v2;
                        blk_mask[(size_t)uv1 * W + (uv2 >> 5)] |= (1u << (uv2 & 31));
                        av16[((size_t)uv1 * W + (uv2 >> 5)) * 32 + (uv2 & 31)] = 1;
                    }
                }
            }
    }

    inline bool is_adj(int a, int b) const {
        if (a == b) return false;
        int m1 = a / P, uv1 = a % P, m2 = b / P, uv2 = b % P;
        if (!((blk_mask[(size_t)uv1 * W + (uv2 >> 5)] >> (uv2 & 31)) & 1u)) return false;
        const uint8_t *c1 = &c7_coords[(size_t)m1 * 8];
        const uint8_t *c2 = &c7_coords[(size_t)m2 * 8];
        for (int j = 0; j < k; ++j) {
            int d = (int)c1[j] - (int)c2[j];
            if (d < 0) d = -d;
            if (d >= 2 && d <= 5) return false;
        }
        return true;
    }
};

// Compute spectral radius rho(M1 * M2) and gradient W_uv = d(rho)/d(M1[u,v]) = l_u * (M2 r)_v!
static double perron_product(const int32_t *M1, const double *M2, int nL, int nR,
                             double *l_out, double *r_out, double *W_grad) {
    // A = M1 * M2 is nL x nL!
    double A[256];
    double tot = 0.0;
    for (int i = 0; i < nL; ++i) {
        for (int j = 0; j < nL; ++j) {
            double s = 0.0;
            for (int t = 0; t < nR; ++t) s += M1[i * nR + t] * M2[t * nL + j];
            A[i * nL + j] = s;
            tot += s;
        }
    }
    if (tot < 1e-12) {
        for (int i = 0; i < nL * nR; ++i) W_grad[i] = 1.0;
        return 0.0;
    }
    double r[16], l[16], tmp[16];
    double sn = 0.0;
    for (int i = 0; i < nL; ++i) { r[i] = 1.0 + 0.013 * (i + 1); sn += r[i]; }
    for (int i = 0; i < nL; ++i) r[i] /= sn;
    for (int it = 0; it < 35; ++it) {
        double s = 0.0;
        for (int i = 0; i < nL; ++i) {
            double acc = 0.5 * r[i];
            for (int j = 0; j < nL; ++j) acc += A[i * nL + j] * r[j];
            tmp[i] = acc; s += acc;
        }
        if (s < 1e-15) break;
        for (int i = 0; i < nL; ++i) r[i] = tmp[i] / s;
    }
    double num = 0.0, den = 0.0;
    for (int i = 0; i < nL; ++i) {
        double acc = 0.0;
        for (int j = 0; j < nL; ++j) acc += A[i * nL + j] * r[j];
        num += r[i] * acc; den += r[i] * r[i];
    }
    double rho = (den > 1e-18) ? (num / den) : 0.0;

    sn = 0.0;
    for (int i = 0; i < nL; ++i) { l[i] = 1.0 + 0.017 * (nL - i); sn += l[i]; }
    for (int i = 0; i < nL; ++i) l[i] /= sn;
    for (int it = 0; it < 35; ++it) {
        double s = 0.0;
        for (int j = 0; j < nL; ++j) {
            double acc = 0.5 * l[j];
            for (int i = 0; i < nL; ++i) acc += A[i * nL + j] * l[i];
            tmp[j] = acc; s += acc;
        }
        if (s < 1e-15) break;
        for (int j = 0; j < nL; ++j) l[j] = tmp[j] / s;
    }
    double lAr = 0.0, lr = 0.0;
    for (int i = 0; i < nL; ++i) {
        lr += l[i] * r[i];
        double acc = 0.0;
        for (int j = 0; j < nL; ++j) acc += A[i * nL + j] * r[j];
        lAr += l[i] * acc;
    }
    if (lr > 1e-8) rho = lAr / lr;

    for (int i = 0; i < nL; ++i) { l_out[i] = l[i]; r_out[i] = r[i]; }
    if (W_grad) {
        double M2r[16];
        for (int t = 0; t < nR; ++t) {
            double s = 0.0;
            for (int j = 0; j < nL; ++j) s += M2[t * nL + j] * r[j];
            M2r[t] = s;
        }
        double mx = 1e-12;
        for (int u = 0; u < nL; ++u)
            for (int v = 0; v < nR; ++v) {
                double val = (l[u] + 0.01) * (M2r[v] + 0.01);
                W_grad[u * nR + v] = val;
                if (val > mx) mx = val;
            }
        for (int i = 0; i < nL * nR; ++i) W_grad[i] /= mx;
    }
    return rho;
}

struct BipState {
    const BipGraph &g;
    __m512i *cnt = nullptr;
    std::vector<uint32_t> in_S;
    std::vector<int32_t> members, pos_S, free_list, pos_F;
    int32_t M[256];

    BipState(const BipGraph &g_) : g(g_), in_S((size_t)g_.nM * g_.W, 0u), pos_S(g_.NV, -1), pos_F(g_.NV, -1) {
        if (posix_memalign((void**)&cnt, 64, (size_t)g.nM * g.W * sizeof(__m512i)) != 0) exit(1);
        members.reserve(1024); free_list.reserve(g.NV); reset();
    }
    ~BipState() { if (cnt) free(cnt); }

    inline uint16_t get_cnt(int m, int uv) const {
        return reinterpret_cast<const uint16_t*>(&cnt[(size_t)m * g.W + (uv >> 5)])[uv & 31];
    }
    inline bool is_in(int m, int uv) const {
        return (in_S[(size_t)m * g.W + (uv >> 5)] >> (uv & 31)) & 1u;
    }
    inline void free_add(int v) { if (pos_F[v] == -1) { pos_F[v] = (int)free_list.size(); free_list.push_back(v); } }
    inline void free_rem(int v) {
        int p = pos_F[v];
        if (p != -1) { int l = free_list.back(); free_list[p] = l; pos_F[l] = p; free_list.pop_back(); pos_F[v] = -1; }
    }
    void reset() {
        memset(cnt, 0, (size_t)g.nM * g.W * sizeof(__m512i));
        std::fill(in_S.begin(), in_S.end(), 0u);
        std::fill(pos_S.begin(), pos_S.end(), -1);
        memset(M, 0, sizeof(M));
        members.clear(); free_list.clear();
        for (int v = 0; v < g.NV; ++v) { pos_F[v] = v; free_list.push_back(v); }
    }
    inline void add_v(int vid) {
        int m = vid / g.P, uv = vid % g.P, uw = uv >> 5, ub = uv & 31;
        in_S[(size_t)m * g.W + uw] |= (1u << ub);
        free_rem(vid); pos_S[vid] = (int)members.size(); members.push_back(vid); M[uv]++;
        const __m512i zv = _mm512_setzero_si512();
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        const __m512i *av = &g.add_vecs[(size_t)uv * g.W];
        const uint32_t *bm = &g.blk_mask[(size_t)uv * g.W];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i], base = m2 * g.P;
            __m512i *cp = &cnt[(size_t)m2 * g.W];
            for (int w = 0; w < g.W; ++w) {
                __m512i cur = _mm512_load_si512(&cp[w]);
                uint32_t wz = (uint32_t)_mm512_cmpeq_epi16_mask(cur, zv);
                _mm512_store_si512(&cp[w], _mm512_add_epi16(cur, av[w]));
                uint32_t lost = wz & bm[w];
                if (__builtin_expect(lost != 0u, 0)) {
                    if (m2 == m && w == uw) lost &= ~(1u << ub);
                    int wb = base + (w << 5);
                    while (lost) { int b = __builtin_ctz(lost); lost &= lost - 1; free_rem(wb + b); }
                }
            }
        }
        reinterpret_cast<uint16_t*>(&cnt[(size_t)m * g.W + uw])[ub] -= 1;
    }
    inline void rem_v(int vid) {
        int m = vid / g.P, uv = vid % g.P, uw = uv >> 5, ub = uv & 31;
        in_S[(size_t)m * g.W + uw] &= ~(1u << ub);
        int p = pos_S[vid], last = members.back();
        members[p] = last; pos_S[last] = p; members.pop_back(); pos_S[vid] = -1; M[uv]--;
        reinterpret_cast<uint16_t*>(&cnt[(size_t)m * g.W + uw])[ub] += 1;
        const __m512i zv = _mm512_setzero_si512();
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        const __m512i *av = &g.add_vecs[(size_t)uv * g.W];
        const uint32_t *bm = &g.blk_mask[(size_t)uv * g.W];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i], base = m2 * g.P;
            __m512i *cp = &cnt[(size_t)m2 * g.W];
            for (int w = 0; w < g.W; ++w) {
                __m512i nxt = _mm512_sub_epi16(_mm512_load_si512(&cp[w]), av[w]);
                _mm512_store_si512(&cp[w], nxt);
                uint32_t fr = (uint32_t)_mm512_cmpeq_epi16_mask(nxt, zv) & bm[w] & ~in_S[(size_t)m2 * g.W + w];
                if (__builtin_expect(fr != 0u, 0)) {
                    int wb = base + (w << 5);
                    while (fr) { int b = __builtin_ctz(fr); fr &= fr - 1; free_add(wb + b); }
                }
            }
        }
        if (get_cnt(m, uv) == 0) free_add(vid);
    }
    inline void gather_ones(int vid, std::vector<int32_t> &out) const {
        out.clear();
        int m = vid / g.P, uv = vid % g.P;
        const __m512i ov = _mm512_set1_epi16(1);
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        const uint32_t *bm = &g.blk_mask[(size_t)uv * g.W];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i], base = m2 * g.P;
            const __m512i *cp = &cnt[(size_t)m2 * g.W];
            for (int w = 0; w < g.W; ++w) {
                uint32_t ones = (uint32_t)_mm512_cmpeq_epi16_mask(_mm512_load_si512(&cp[w]), ov) & bm[w] & ~in_S[(size_t)m2 * g.W + w];
                if (__builtin_expect(ones != 0u, 0)) {
                    int wb = base + (w << 5);
                    while (ones) { int b = __builtin_ctz(ones); ones &= ones - 1; out.push_back(wb + b); }
                }
            }
        }
    }
    inline void gather_blockers(int vid, std::vector<int32_t> &out) const {
        out.clear();
        int m = vid / g.P, uv = vid % g.P;
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        const uint32_t *bm = &g.blk_mask[(size_t)uv * g.W];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i], base = m2 * g.P;
            for (int w = 0; w < g.W; ++w) {
                uint32_t hits = in_S[(size_t)m2 * g.W + w] & bm[w];
                if (__builtin_expect(hits != 0u, 0)) {
                    int wb = base + (w << 5);
                    while (hits) { int b = __builtin_ctz(hits); hits &= hits - 1; out.push_back(wb + b); }
                }
            }
        }
    }
};

struct Res { std::vector<int32_t> best_rho_sol, best_card_sol; double best_rho = 0.0; uint64_t moves = 0; };

static void worker_fn(int tid, const BipGraph &g, const std::vector<double> &M2,
                      const std::vector<int32_t> &seed_sol, double secs, uint64_t seed, Res &res) {
    BipState st(g);
    uint64_t rng = seed ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);
    xorshift64(rng);
    double W_uv[256], l_v[16], r_v[16];
    for (int i = 0; i < g.P; ++i) W_uv[i] = 1.0;

    std::vector<int32_t> ones, blks, snap;
    ones.reserve(512); blks.reserve(64);
    auto t0 = std::chrono::steady_clock::now();
    uint64_t moves = 0;

    auto fill = [&](double ns) {
        while (!st.free_list.empty()) {
            int nf = (int)st.free_list.size(), ks = std::min(nf, 28);
            int bv = st.free_list[xorshift64(rng) % nf]; double bs = -1e18;
            for (int i = 0; i < ks; ++i) {
                int v = (nf <= 28) ? st.free_list[i] : st.free_list[xorshift64(rng) % nf];
                double sc = W_uv[v % g.P] * (1.0 + ns * rand_u01(rng));
                if (sc > bs) { bs = sc; bv = v; }
            }
            st.add_v(bv); moves++;
        }
    };
    auto rec = [&]() {
        if (st.members.size() > res.best_card_sol.size()) res.best_card_sol = st.members;
        double rho = perron_product(st.M, M2.data(), g.nL, g.nR, l_v, r_v, W_uv);
        if (rho > res.best_rho + 1e-9 || (std::abs(rho - res.best_rho) <= 1e-9 && st.members.size() > res.best_rho_sol.size())) {
            res.best_rho = rho; res.best_rho_sol = st.members;
        }
        return rho;
    };

    if (!seed_sol.empty() && tid < 6) {
        const double mf[6] = {0.0, 0.05, 0.12, 0.25, 0.45, 0.70};
        for (int v : seed_sol) {
            if (rand_u01(rng) >= mf[tid]) {
                int m = v / g.P, uv = v % g.P;
                if (!st.is_in(m, uv) && st.get_cnt(m, uv) == 0) st.add_v(v);
            }
        }
    }
    fill(0.25);
    double cur_rho = rec();

    int stall = 0, iter = 0;
    while (true) {
        if ((iter & 255) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= secs) break;
        iter++;
        if ((iter & 63) == 0) cur_rho = rec();
        if (!st.free_list.empty()) { fill(0.12); cur_rho = rec(); continue; }
        int sz = (int)st.members.size(); if (sz == 0) { fill(0.2); continue; }
        int u = st.members[xorshift64(rng) % sz];
        if ((iter & 3) == 0) {
            double wu = W_uv[u % g.P];
            for (int t = 0; t < 3; ++t) {
                int u2 = st.members[xorshift64(rng) % sz];
                if (W_uv[u2 % g.P] < wu) { u = u2; wu = W_uv[u2 % g.P]; }
            }
        }
        double wu = W_uv[u % g.P];
        st.gather_ones(u, ones);
        int nc = (int)ones.size();
        bool moved = false;
        if (nc >= 2) {
            int ba = -1, bb = -1; double bg = -1e-9;
            if (nc <= 32) {
                for (int i = 0; i < nc; ++i)
                    for (int j = i + 1; j < nc; ++j)
                        if (!g.is_adj(ones[i], ones[j])) {
                            double gn = W_uv[ones[i] % g.P] + W_uv[ones[j] % g.P] - wu;
                            if (gn > bg) { bg = gn; ba = ones[i]; bb = ones[j]; }
                        }
            } else {
                for (int t = 0; t < 160; ++t) {
                    int a = ones[xorshift64(rng) % nc], b = ones[xorshift64(rng) % nc];
                    if (a != b && !g.is_adj(a, b)) {
                        double gn = W_uv[a % g.P] + W_uv[b % g.P] - wu;
                        if (gn > bg) { bg = gn; ba = a; bb = b; }
                    }
                }
            }
            if (ba != -1) {
                st.rem_v(u); st.add_v(ba); st.add_v(bb); fill(0.05);
                moves += 3; moved = true; stall = 0; cur_rho = rec();
            }
        }
        if (!moved && nc >= 1) {
            int tries = std::min(nc, 16);
            int ba = ones[xorshift64(rng) % nc]; double bwa = -1e18; int ties = 0;
            for (int t = 0; t < tries; ++t) {
                int a = ones[(nc <= 16) ? t : (xorshift64(rng) % nc)];
                double wa = W_uv[a % g.P];
                if (wa > bwa + 1e-12) { bwa = wa; ba = a; ties = 1; }
                else if (std::abs(wa - bwa) <= 1e-12) { ties++; if (xorshift64(rng) % (uint64_t)ties == 0) ba = a; }
            }
            if (bwa >= wu - 1e-9 || rand_u01(rng) < std::exp((bwa - wu) / 0.03)) {
                st.rem_v(u); st.add_v(ba); moves += 2;
                if (bwa > wu + 1e-9) { stall = 0; if ((iter & 7) == 0) cur_rho = rec(); }
                else stall++;
            } else stall++;
        } else if (!moved) stall++;

        if (stall >= 56) {
            stall = 0;
            double pr = cur_rho;
            bool guard = (cur_rho > 0.98 * res.best_rho && (xorshift64(rng) % 3 != 0));
            if (guard) snap = st.members;
            int kicks = 1 + (int)(xorshift64(rng) % 3);
            for (int kk = 0; kk < kicks; ++kk) {
                int bv = -1; double bs = -1e18;
                for (int t = 0; t < 32; ++t) {
                    int v = (int)(xorshift64(rng) % g.NV);
                    int m = v / g.P, uv = v % g.P;
                    if (st.is_in(m, uv)) continue;
                    double sc = W_uv[uv] / (0.5 + (double)st.get_cnt(m, uv));
                    if (sc > bs) { bs = sc; bv = v; }
                }
                if (bv != -1) {
                    st.gather_blockers(bv, blks);
                    for (int w : blks) { st.rem_v(w); moves++; }
                    st.add_v(bv); moves++;
                }
            }
            fill(0.20);
            cur_rho = rec();
            if (guard && cur_rho < pr - 0.015 * pr) {
                st.reset();
                for (int v : snap) st.add_v(v);
                cur_rho = pr;
            }
        }
    }
    res.moves = moves;
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s <GL.bin> <nL> <GR.bin> <nR> <k> <M2.bin> <seed.bin|none> <out.bin> <threads<=8> <secs> [rng]\n", argv[0]);
        return 1;
    }
    std::string gl_p = argv[1]; int nL = std::atoi(argv[2]);
    std::string gr_p = argv[3]; int nR = std::atoi(argv[4]);
    int k = std::atoi(argv[5]);
    std::string m2_p = argv[6], s_p = argv[7], o_p = argv[8];
    int nt = std::min(8, std::max(1, std::atoi(argv[9])));
    double secs = std::atof(argv[10]);
    uint64_t seed = (argc >= 12) ? std::strtoull(argv[11], nullptr, 10) : 7777ULL;

    std::vector<uint8_t> GL(nL * nL), GR(nR * nR);
    { std::ifstream f(gl_p, std::ios::binary); f.read((char*)GL.data(), nL * nL); }
    { std::ifstream f(gr_p, std::ios::binary); f.read((char*)GR.data(), nR * nR); }
    std::vector<double> M2(nR * nL);
    { std::ifstream f(m2_p, std::ios::binary); f.read((char*)M2.data(), nR * nL * sizeof(double)); }

    BipGraph g; g.build(GL, nL, GR, nR, k);
    std::vector<int32_t> seed_sol;
    if (s_p != "none") {
        std::ifstream f(s_p, std::ios::binary);
        uint32_t l = 0; f.read((char*)&l, 4);
        seed_sol.resize(l); f.read((char*)seed_sol.data(), l * 4);
    }

    std::vector<Res> results(nt);
    std::vector<std::thread> ths;
    for (int t = 0; t < nt; ++t)
        ths.emplace_back(worker_fn, t, std::cref(g), std::cref(M2), std::cref(seed_sol), secs, seed + t * 10007ULL, std::ref(results[t]));
    for (auto &th : ths) th.join();

    uint64_t tot = 0;
    std::vector<std::vector<int32_t>> pack;
    for (int t = 0; t < nt; ++t) {
        tot += results[t].moves;
        for (const auto &s : {results[t].best_rho_sol, results[t].best_card_sol}) {
            if (s.empty()) continue;
            for (size_t i = 0; i < s.size(); ++i)
                for (size_t j = i + 1; j < s.size(); ++j)
                    if (s[i] == s[j] || g.is_adj(s[i], s[j])) { fprintf(stderr, "FATAL BIP CONFLICT!\n"); return 2; }
            pack.push_back(s);
        }
    }
    std::ofstream of(o_p, std::ios::binary);
    uint32_t np = (uint32_t)pack.size();
    of.write((char*)&np, 4);
    for (const auto &s : pack) {
        uint32_t l = (uint32_t)s.size();
        of.write((char*)&l, 4); of.write((char*)s.data(), l * 4);
    }
    fprintf(stderr, "[VL-CAT-Bip nL=%d nR=%d k=%d NV=%d] moves=%.2fM exported=%u\n", nL, nR, k, g.NV, tot / 1e6, np);
    return 0;
}
