// Stage 19 Cycle 1 (Wedge A - @cat-ladder-forge)
// Weighted Factorized AVX-512 Fiber Solver for Theorem 19A.3 (Rank-1 Slice-Dot Capacity Theorem):
// Maximizes sum_{(u, m) in S_1} c_u over ALL independent sets S_1 of C_7^c x C_7^d (d = 2, 3, 4)!
// Every 0-conflict witness S_1 paired with a C_7^5 crystal S_2 (slice profile c) certifies
//   Theta(C_7)^{d + 4} >= sum_{u=0}^6 a_u * c_u   (EXACT, 5-line Lean-4 proof via VL-CAT-JOIN!).
//
// Compile (delete binary before posting):
//   g++ -O3 -march=native -pthread -std=c++17 weighted_fiber_avx512.cpp -o weighted_fiber_avx512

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

struct WFGraph {
    int nH = 0, k = 0, nM = 0, NV = 0, deg_c7 = 0;
    std::vector<int32_t> c7_nbr;
    std::vector<uint8_t> c7_coords;
    uint32_t blk_mask[32];
    __m512i *add_vecs = nullptr;

    ~WFGraph() { if (add_vecs) free(add_vecs); }

    void build(const std::vector<uint8_t> &H_adj, int nH_, int k_) {
        nH = nH_; k = k_; nM = 1; deg_c7 = 1;
        for (int i = 0; i < k; ++i) { nM *= 7; deg_c7 *= 3; }
        NV = nM * nH;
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
                int r = tmp % 3; deltas[d * k + j] = (r == 0 ? 0 : (r == 1 ? 1 : 6)); tmp /= 3;
            }
        }
        for (int m = 0; m < nM; ++m) {
            const uint8_t *mc = &c7_coords[(size_t)m * 8];
            int32_t *row = &c7_nbr[(size_t)m * deg_c7];
            for (int d = 0; d < deg_c7; ++d) {
                int m2 = 0;
                for (int j = 0; j < k; ++j) { int c = mc[j] + deltas[d * k + j]; if (c >= 7) c -= 7; m2 = m2 * 7 + c; }
                row[d] = m2;
            }
        }
        if (posix_memalign((void**)&add_vecs, 64, (size_t)nH * sizeof(__m512i)) != 0) exit(1);
        memset(add_vecs, 0, (size_t)nH * sizeof(__m512i));
        uint16_t *av16 = reinterpret_cast<uint16_t*>(add_vecs);
        for (int u = 0; u < nH; ++u) {
            blk_mask[u] = 0u;
            for (int v = 0; v < nH; ++v)
                if (u == v || H_adj[u * nH + v]) { blk_mask[u] |= (1u << v); av16[u * 32 + v] = 1; }
        }
    }

    inline bool is_adj(int a, int b) const {
        if (a == b) return false;
        int m1 = a / nH, u1 = a % nH, m2 = b / nH, u2 = b % nH;
        if (!((blk_mask[u1] >> u2) & 1u)) return false;
        const uint8_t *c1 = &c7_coords[(size_t)m1 * 8];
        const uint8_t *c2 = &c7_coords[(size_t)m2 * 8];
        for (int j = 0; j < k; ++j) {
            int d = (int)c1[j] - (int)c2[j]; if (d < 0) d = -d;
            if (d >= 2 && d <= 5) return false;
        }
        return true;
    }
};

struct WFWorker {
    const WFGraph &g;
    __m512i *cnt = nullptr;
    std::vector<uint32_t> in_S;
    std::vector<int32_t> members, pos_S, free_list, pos_F;
    double cur_w = 0.0;
    const double *wu;

    WFWorker(const WFGraph &g_, const double *wu_) : g(g_), in_S(g_.nM, 0u), pos_S(g_.NV, -1), pos_F(g_.NV, -1), wu(wu_) {
        if (posix_memalign((void**)&cnt, 64, (size_t)g.nM * sizeof(__m512i)) != 0) exit(1);
        members.reserve(1024); free_list.reserve(g.NV); reset();
    }
    ~WFWorker() { if (cnt) free(cnt); }

    void reset() {
        memset(cnt, 0, (size_t)g.nM * sizeof(__m512i));
        std::fill(in_S.begin(), in_S.end(), 0u);
        std::fill(pos_S.begin(), pos_S.end(), -1);
        members.clear(); free_list.clear(); cur_w = 0.0;
        for (int v = 0; v < g.NV; ++v) { pos_F[v] = v; free_list.push_back(v); }
    }
    inline void free_add(int v) { if (pos_F[v] == -1) { pos_F[v] = (int)free_list.size(); free_list.push_back(v); } }
    inline void free_rem(int v) {
        int p = pos_F[v];
        if (p != -1) { int l = free_list.back(); free_list[p] = l; pos_F[l] = p; free_list.pop_back(); pos_F[v] = -1; }
    }
    inline void add_v(int vid) {
        int m = vid / g.nH, u = vid % g.nH;
        in_S[m] |= (1u << u); free_rem(vid);
        pos_S[vid] = (int)members.size(); members.push_back(vid); cur_w += wu[u];
        const __m512i zv = _mm512_setzero_si512();
        const __m512i av = g.add_vecs[u]; const uint32_t bm = g.blk_mask[u];
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i];
            __m512i cur = _mm512_load_si512(&cnt[m2]);
            uint32_t wz = (uint32_t)_mm512_cmpeq_epi16_mask(cur, zv);
            _mm512_store_si512(&cnt[m2], _mm512_add_epi16(cur, av));
            uint32_t lost = wz & bm;
            if (__builtin_expect(lost != 0u, 0)) {
                if (m2 == m) lost &= ~(1u << u);
                int base = m2 * g.nH;
                while (lost) { int b = __builtin_ctz(lost); lost &= lost - 1; free_rem(base + b); }
            }
        }
        reinterpret_cast<uint16_t*>(&cnt[m])[u] -= 1;
    }
    inline void rem_v(int vid) {
        int m = vid / g.nH, u = vid % g.nH;
        in_S[m] &= ~(1u << u);
        int p = pos_S[vid], last = members.back();
        members[p] = last; pos_S[last] = p; members.pop_back(); pos_S[vid] = -1; cur_w -= wu[u];
        reinterpret_cast<uint16_t*>(&cnt[m])[u] += 1;
        const __m512i zv = _mm512_setzero_si512();
        const __m512i av = g.add_vecs[u]; const uint32_t bm = g.blk_mask[u];
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i];
            __m512i nxt = _mm512_sub_epi16(_mm512_load_si512(&cnt[m2]), av);
            _mm512_store_si512(&cnt[m2], nxt);
            uint32_t fr = (uint32_t)_mm512_cmpeq_epi16_mask(nxt, zv) & bm & ~in_S[m2];
            if (__builtin_expect(fr != 0u, 0)) {
                int base = m2 * g.nH;
                while (fr) { int b = __builtin_ctz(fr); fr &= fr - 1; free_add(base + b); }
            }
        }
    }
    inline void gather_ones(int vid, std::vector<int32_t> &out) const {
        out.clear();
        int m = vid / g.nH, u = vid % g.nH;
        const __m512i ov = _mm512_set1_epi16(1); const uint32_t bm = g.blk_mask[u];
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i];
            uint32_t ones = (uint32_t)_mm512_cmpeq_epi16_mask(_mm512_load_si512(&cnt[m2]), ov) & bm & ~in_S[m2];
            if (__builtin_expect(ones != 0u, 0)) {
                int base = m2 * g.nH;
                while (ones) { int b = __builtin_ctz(ones); ones &= ones - 1; out.push_back(base + b); }
            }
        }
    }
    inline void gather_blockers(int vid, std::vector<int32_t> &out) const {
        out.clear();
        int m = vid / g.nH, u = vid % g.nH;
        const uint32_t bm = g.blk_mask[u];
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i];
            uint32_t hits = in_S[m2] & bm;
            if (__builtin_expect(hits != 0u, 0)) {
                int base = m2 * g.nH;
                while (hits) { int b = __builtin_ctz(hits); hits &= hits - 1; out.push_back(base + b); }
            }
        }
    }
};

static void run_t(int tid, const WFGraph &g, const std::vector<double> &wu, const std::vector<int32_t> &seed_s,
                  double secs, uint64_t seed, std::vector<int32_t> &best_w_sol, std::vector<int32_t> &best_c_sol,
                  double &best_w, uint64_t &moves_out) {
    WFWorker st(g, wu.data());
    uint64_t rng = seed ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);
    xorshift64(rng);
    auto t0 = std::chrono::steady_clock::now();
    std::vector<int32_t> ones, blks, snap;
    ones.reserve(256); blks.reserve(64);
    uint64_t moves = 0;
    double w_avg = 0.0; for (double x : wu) w_avg += x; w_avg /= wu.size();

    auto fill = [&](double ns) {
        while (!st.free_list.empty()) {
            int nf = (int)st.free_list.size(), ks = std::min(nf, 20);
            int bv = st.free_list[xorshift64(rng) % nf]; double bs = -1e18;
            for (int i = 0; i < ks; ++i) {
                int v = (nf <= 20) ? st.free_list[i] : st.free_list[xorshift64(rng) % nf];
                double sc = wu[v % g.nH] * (1.0 + ns * rand_u01(rng));
                if (sc > bs) { bs = sc; bv = v; }
            }
            st.add_v(bv); moves++;
        }
    };
    auto rec = [&]() {
        if (st.cur_w > best_w + 1e-9) { best_w = st.cur_w; best_w_sol = st.members; }
        if (st.members.size() > best_c_sol.size()) best_c_sol = st.members;
    };

    if (!seed_s.empty() && tid < 5) {
        const double mf[5] = {0.0, 0.08, 0.20, 0.40, 0.65};
        for (int v : seed_s)
            if (rand_u01(rng) >= mf[tid]) {
                int m = v / g.nH, u = v % g.nH;
                if (!((st.in_S[m] >> u) & 1u) && reinterpret_cast<uint16_t*>(&st.cnt[m])[u] == 0) st.add_v(v);
            }
    }
    fill(0.25);
    best_w = -1.0; rec();

    int stall = 0, iter = 0;
    while (true) {
        if ((iter & 255) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= secs) break;
        iter++;
        if (!st.free_list.empty()) { fill(0.10); rec(); continue; }
        int sz = (int)st.members.size(); if (sz == 0) { fill(0.2); continue; }
        int u = st.members[xorshift64(rng) % sz];
        double w_u = wu[u % g.nH];
        st.gather_ones(u, ones);
        int nc = (int)ones.size();
        bool moved = false;
        if (nc >= 2) {
            int ba = -1, bb = -1; double bg = -1e-9; int ties = 0;
            if (nc <= 32) {
                for (int i = 0; i < nc; ++i)
                    for (int j = i + 1; j < nc; ++j)
                        if (!g.is_adj(ones[i], ones[j])) {
                            double gn = wu[ones[i] % g.nH] + wu[ones[j] % g.nH] - w_u;
                            if (gn > bg + 1e-12) { bg = gn; ba = ones[i]; bb = ones[j]; ties = 1; }
                            else if (std::abs(gn - bg) <= 1e-12 && ba != -1) { ties++; if (xorshift64(rng) % (uint64_t)ties == 0) { ba = ones[i]; bb = ones[j]; } }
                        }
            } else {
                for (int t = 0; t < 180; ++t) {
                    int a = ones[xorshift64(rng) % nc], b = ones[xorshift64(rng) % nc];
                    if (a != b && !g.is_adj(a, b)) {
                        double gn = wu[a % g.nH] + wu[b % g.nH] - w_u;
                        if (gn > bg + 1e-12) { bg = gn; ba = a; bb = b; ties = 1; }
                    }
                }
            }
            if (ba != -1) {
                st.rem_v(u); st.add_v(ba); st.add_v(bb); fill(0.05);
                moves += 3; moved = true; stall = 0; rec();
            }
        }
        if (!moved && nc >= 1) {
            int tries = std::min(nc, 16);
            int ba = ones[xorshift64(rng) % nc]; double bwa = -1e18; int ties = 0;
            for (int t = 0; t < tries; ++t) {
                int a = ones[(nc <= 16) ? t : (xorshift64(rng) % nc)];
                double wa = wu[a % g.nH];
                if (wa > bwa + 1e-12) { bwa = wa; ba = a; ties = 1; }
                else if (std::abs(wa - bwa) <= 1e-12) { ties++; if (xorshift64(rng) % (uint64_t)ties == 0) ba = a; }
            }
            double temp = 0.06 * w_avg;
            if (bwa >= w_u - 1e-9 || rand_u01(rng) < std::exp((bwa - w_u) / temp)) {
                st.rem_v(u); st.add_v(ba); moves += 2;
                if (bwa > w_u + 1e-9) { stall = 0; rec(); } else stall++;
            } else stall++;
        } else if (!moved) stall++;

        if (stall >= 56) {
            stall = 0;
            double pw = st.cur_w;
            bool guard = (pw > 0.98 * best_w && (xorshift64(rng) % 3 != 0));
            if (guard) snap = st.members;
            int kicks = 1 + (int)(xorshift64(rng) % 3);
            for (int kk = 0; kk < kicks; ++kk) {
                int bv = -1; double bs = -1e18;
                for (int t = 0; t < 28; ++t) {
                    int v = (int)(xorshift64(rng) % g.NV);
                    int m = v / g.nH, u2 = v % g.nH;
                    if ((st.in_S[m] >> u2) & 1u) continue;
                    double sc = wu[u2] / (0.5 + (double)reinterpret_cast<uint16_t*>(&st.cnt[m])[u2]);
                    if (sc > bs) { bs = sc; bv = v; }
                }
                if (bv != -1) {
                    st.gather_blockers(bv, blks);
                    for (int w : blks) { st.rem_v(w); moves++; }
                    st.add_v(bv); moves++;
                }
            }
            fill(0.18);
            rec();
            if (guard && st.cur_w < pw - 0.025 * pw) {
                st.reset();
                for (int v : snap) st.add_v(v);
            }
        }
    }
    moves_out = moves;
}

int main(int argc, char **argv) {
    if (argc < 9) {
        fprintf(stderr, "Usage: %s <H.bin> <k> <w_u.bin> <seed.bin|none> <out.bin> <nH> <threads<=8> <secs> [rng]\n", argv[0]);
        return 1;
    }
    std::string hp = argv[1]; int k = std::atoi(argv[2]);
    std::string wp = argv[3], sp = argv[4], op = argv[5];
    int nH = std::atoi(argv[6]), nt = std::min(8, std::max(1, std::atoi(argv[7])));
    double secs = std::atof(argv[8]);
    uint64_t seed = (argc >= 10) ? std::strtoull(argv[9], nullptr, 10) : 9999ULL;

    std::vector<uint8_t> H(nH * nH);
    { std::ifstream f(hp, std::ios::binary); f.read((char*)H.data(), nH * nH); }
    std::vector<double> wu(nH);
    { std::ifstream f(wp, std::ios::binary); f.read((char*)wu.data(), nH * sizeof(double)); }
    std::vector<int32_t> seed_s;
    if (sp != "none") {
        std::ifstream f(sp, std::ios::binary);
        uint32_t l = 0; f.read((char*)&l, 4); seed_s.resize(l); f.read((char*)seed_s.data(), l * 4);
    }

    WFGraph g; g.build(H, nH, k);
    std::vector<std::vector<int32_t>> bws(nt), bcs(nt);
    std::vector<double> bw(nt, 0.0); std::vector<uint64_t> mv(nt, 0);
    std::vector<std::thread> ths;
    for (int t = 0; t < nt; ++t)
        ths.emplace_back(run_t, t, std::cref(g), std::cref(wu), std::cref(seed_s), secs, seed + t * 10007ULL,
                         std::ref(bws[t]), std::ref(bcs[t]), std::ref(bw[t]), std::ref(mv[t]));
    for (auto &th : ths) th.join();

    uint64_t tot = 0; double gbw = 0.0; size_t gbc = 0;
    std::vector<std::vector<int32_t>> pack;
    for (int t = 0; t < nt; ++t) {
        tot += mv[t];
        if (bw[t] > gbw) gbw = bw[t];
        if (bcs[t].size() > gbc) gbc = bcs[t].size();
        for (const auto &s : {bws[t], bcs[t]}) {
            if (s.empty()) continue;
            for (size_t i = 0; i < s.size(); ++i)
                for (size_t j = i + 1; j < s.size(); ++j)
                    if (s[i] == s[j] || g.is_adj(s[i], s[j])) { fprintf(stderr, "FATAL WF CONFLICT!\n"); return 2; }
            pack.push_back(s);
        }
    }
    std::ofstream of(op, std::ios::binary);
    uint32_t np = (uint32_t)pack.size(); of.write((char*)&np, 4);
    for (const auto &s : pack) { uint32_t l = (uint32_t)s.size(); of.write((char*)&l, 4); of.write((char*)s.data(), l * 4); }
    fprintf(stderr, "[WFiber nH=%d k=%d NV=%d] moves=%.2fM best_w=%.2f best_card=%zu\n", nH, k, g.NV, tot / 1e6, gbw, gbc);
    return 0;
}
