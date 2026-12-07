// Stage 19 Cycle 1 (Wedge A - @cat-ladder-forge)
// Ultra-fast Factorized AVX-512 MIS Solver for H x C_7^k (k = 1..5, nH <= 32)
// Finds high-density fibers alpha(H x C_7^k) AND exports exact 0-conflict fiber sets
// for Col03-Fiber-Feedback warm-starting of k=3, 4, 5 catalytic strikes!
//
// Compile (delete binary before posting):
//   g++ -O3 -march=native -pthread -std=c++17 fiber_mis_avx512.cpp -o fiber_mis_avx512

#include <immintrin.h>
#include <algorithm>
#include <chrono>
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

struct FiberGraph {
    int nH = 0, k = 0, nM = 0, NV = 0, deg_c7 = 0;
    std::vector<int32_t> c7_nbr;
    std::vector<uint8_t> c7_coords;
    uint32_t blk_mask[32];
    __m512i *add_vecs = nullptr; // [nH], each 32 x uint16_t

    ~FiberGraph() { if (add_vecs) free(add_vecs); }

    void build(const std::vector<uint8_t> &H_adj, int nH_, int k_) {
        nH = nH_; k = k_;
        nM = 1; deg_c7 = 1;
        for (int i = 0; i < k; ++i) { nM *= 7; deg_c7 *= 3; }
        NV = nM * nH;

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
        if (posix_memalign((void**)&add_vecs, 64, (size_t)nH * sizeof(__m512i)) != 0) exit(1);
        memset(add_vecs, 0, (size_t)nH * sizeof(__m512i));
        uint16_t *av16 = reinterpret_cast<uint16_t*>(add_vecs);
        for (int u = 0; u < nH; ++u) {
            blk_mask[u] = 0u;
            for (int v = 0; v < nH; ++v) {
                if (u == v || H_adj[u * nH + v]) {
                    blk_mask[u] |= (1u << v);
                    av16[u * 32 + v] = 1;
                }
            }
        }
    }

    inline bool is_adj(int a, int b) const {
        if (a == b) return false;
        int m1 = a / nH, u1 = a % nH;
        int m2 = b / nH, u2 = b % nH;
        if (!((blk_mask[u1] >> u2) & 1u)) return false;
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

struct FiberWorker {
    const FiberGraph &g;
    __m512i *cnt = nullptr;
    std::vector<uint32_t> in_S;
    std::vector<int32_t> members, pos_S, free_list, pos_F;

    FiberWorker(const FiberGraph &g_)
        : g(g_), in_S(g_.nM, 0u), pos_S(g_.NV, -1), pos_F(g_.NV, -1) {
        if (posix_memalign((void**)&cnt, 64, (size_t)g.nM * sizeof(__m512i)) != 0) exit(1);
        members.reserve(2048);
        free_list.reserve(g.NV);
        reset();
    }
    ~FiberWorker() { if (cnt) free(cnt); }

    void reset() {
        memset(cnt, 0, (size_t)g.nM * sizeof(__m512i));
        std::fill(in_S.begin(), in_S.end(), 0u);
        std::fill(pos_S.begin(), pos_S.end(), -1);
        members.clear(); free_list.clear();
        for (int v = 0; v < g.NV; ++v) { pos_F[v] = v; free_list.push_back(v); }
    }

    inline void free_add(int v) {
        if (pos_F[v] == -1) { pos_F[v] = (int)free_list.size(); free_list.push_back(v); }
    }
    inline void free_rem(int v) {
        int p = pos_F[v];
        if (p != -1) {
            int last = free_list.back();
            free_list[p] = last; pos_F[last] = p;
            free_list.pop_back(); pos_F[v] = -1;
        }
    }

    inline void add_v(int vid) {
        int m = vid / g.nH, u = vid % g.nH;
        in_S[m] |= (1u << u);
        free_rem(vid);
        pos_S[vid] = (int)members.size();
        members.push_back(vid);
        const __m512i zv = _mm512_setzero_si512();
        const __m512i av = g.add_vecs[u];
        const uint32_t bm = g.blk_mask[u];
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
        int p = pos_S[vid]; int last = members.back();
        members[p] = last; pos_S[last] = p; members.pop_back(); pos_S[vid] = -1;
        reinterpret_cast<uint16_t*>(&cnt[m])[u] += 1;
        const __m512i zv = _mm512_setzero_si512();
        const __m512i av = g.add_vecs[u];
        const uint32_t bm = g.blk_mask[u];
        const int32_t *nbrs = &g.c7_nbr[(size_t)m * g.deg_c7];
        for (int i = 0; i < g.deg_c7; ++i) {
            int m2 = nbrs[i];
            __m512i nxt = _mm512_sub_epi16(_mm512_load_si512(&cnt[m2]), av);
            _mm512_store_si512(&cnt[m2], nxt);
            uint32_t freed = (uint32_t)_mm512_cmpeq_epi16_mask(nxt, zv) & bm & ~in_S[m2];
            if (__builtin_expect(freed != 0u, 0)) {
                int base = m2 * g.nH;
                while (freed) { int b = __builtin_ctz(freed); freed &= freed - 1; free_add(base + b); }
            }
        }
    }

    inline void gather_ones(int vid, std::vector<int32_t> &out) const {
        out.clear();
        int m = vid / g.nH, u = vid % g.nH;
        const __m512i ov = _mm512_set1_epi16(1);
        const uint32_t bm = g.blk_mask[u];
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

static void worker_fn(int tid, const FiberGraph &g, const std::vector<int32_t> &seed_sol,
                      double secs, uint64_t seed, std::vector<int32_t> &best_sol, uint64_t &moves_out) {
    FiberWorker st(g);
    uint64_t rng = seed ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);
    xorshift64(rng);
    auto t0 = std::chrono::steady_clock::now();
    std::vector<int32_t> ones, blks, snap;
    ones.reserve(256); blks.reserve(64);
    uint64_t moves = 0;

    auto fill = [&]() {
        while (!st.free_list.empty()) {
            int v = st.free_list[xorshift64(rng) % st.free_list.size()];
            st.add_v(v); moves++;
        }
    };

    if (!seed_sol.empty() && (tid < 4)) {
        for (int v : seed_sol) {
            if (tid == 0 || (xorshift64(rng) % 10 >= (uint64_t)tid)) {
                if (!((st.in_S[v / g.nH] >> (v % g.nH)) & 1u) && reinterpret_cast<uint16_t*>(&st.cnt[v / g.nH])[v % g.nH] == 0)
                    st.add_v(v);
            }
        }
    }
    fill();
    best_sol = st.members;

    int stall = 0, iter = 0;
    while (true) {
        if ((iter & 255) == 0) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= secs) break;
        }
        iter++;
        if (!st.free_list.empty()) { fill(); if (st.members.size() > best_sol.size()) best_sol = st.members; continue; }
        int u = st.members[xorshift64(rng) % st.members.size()];
        st.gather_ones(u, ones);
        int nc = (int)ones.size();
        bool moved = false;
        if (nc >= 2) {
            int ba = -1, bb = -1;
            if (nc <= 32) {
                for (int i = 0; i < nc && ba == -1; ++i)
                    for (int j = i + 1; j < nc; ++j)
                        if (!g.is_adj(ones[i], ones[j])) { ba = ones[i]; bb = ones[j]; break; }
            } else {
                for (int t = 0; t < 180; ++t) {
                    int a = ones[xorshift64(rng) % nc], b = ones[xorshift64(rng) % nc];
                    if (a != b && !g.is_adj(a, b)) { ba = a; bb = b; break; }
                }
            }
            if (ba != -1) {
                st.rem_v(u); st.add_v(ba); st.add_v(bb); fill();
                moves += 3; moved = true; stall = 0;
                if (st.members.size() > best_sol.size()) best_sol = st.members;
            }
        }
        if (!moved && nc >= 1) {
            int a = ones[xorshift64(rng) % nc];
            st.rem_v(u); st.add_v(a); moves += 2; stall++;
        } else if (!moved) {
            stall++;
        }
        if (stall >= 64) {
            stall = 0;
            size_t prev_sz = st.members.size();
            bool guard = (prev_sz + 2 >= best_sol.size() && (xorshift64(rng) % 3 != 0));
            if (guard) snap = st.members;
            int kicks = 1 + (int)(xorshift64(rng) % 3);
            for (int kk = 0; kk < kicks; ++kk) {
                int best_v = -1, best_c = 100000;
                for (int t = 0; t < 24; ++t) {
                    int v = (int)(xorshift64(rng) % g.NV);
                    if ((st.in_S[v / g.nH] >> (v % g.nH)) & 1u) continue;
                    int c = reinterpret_cast<uint16_t*>(&st.cnt[v / g.nH])[v % g.nH];
                    if (c < best_c) { best_c = c; best_v = v; }
                }
                if (best_v != -1) {
                    st.gather_blockers(best_v, blks);
                    for (int w : blks) { st.rem_v(w); moves++; }
                    st.add_v(best_v); moves++;
                }
            }
            fill();
            if (st.members.size() > best_sol.size()) best_sol = st.members;
            else if (guard && st.members.size() + 3 < prev_sz) {
                st.reset();
                for (int v : snap) st.add_v(v);
            }
        }
    }
    moves_out = moves;
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s <H_adj.bin> <k> <seed.bin|none> <out.bin> <nH> <threads<=8> <secs> [rng]\n", argv[0]);
        return 1;
    }
    std::string h_path = argv[1];
    int k = std::atoi(argv[2]);
    std::string s_path = argv[3];
    std::string out_path = argv[4];
    int nH = std::atoi(argv[5]);
    int nthreads = std::min(8, std::max(1, std::atoi(argv[6])));
    double secs = std::atof(argv[7]);
    uint64_t seed = (argc >= 9) ? std::strtoull(argv[8], nullptr, 10) : 777ULL;

    std::vector<uint8_t> H_adj((size_t)nH * nH);
    { std::ifstream f(h_path, std::ios::binary); f.read((char*)H_adj.data(), (size_t)nH * nH); }
    FiberGraph g;
    g.build(H_adj, nH, k);

    std::vector<int32_t> seed_sol;
    if (s_path != "none") {
        std::ifstream sf(s_path, std::ios::binary);
        uint32_t l = 0; sf.read((char*)&l, 4);
        seed_sol.resize(l); sf.read((char*)seed_sol.data(), (size_t)l * 4);
    }

    std::vector<std::vector<int32_t>> sols(nthreads);
    std::vector<uint64_t> mvs(nthreads, 0);
    std::vector<std::thread> ths;
    for (int t = 0; t < nthreads; ++t)
        ths.emplace_back(worker_fn, t, std::cref(g), std::cref(seed_sol), secs, seed + t * 9973ULL, std::ref(sols[t]), std::ref(mvs[t]));
    for (auto &th : ths) th.join();

    uint64_t tot = 0;
    for (auto m : mvs) tot += m;
    // Verify ALL and write pack
    std::ofstream of(out_path, std::ios::binary);
    uint32_t np = (uint32_t)nthreads;
    of.write((char*)&np, 4);
    size_t best_sz = 0;
    for (int t = 0; t < nthreads; ++t) {
        const auto &s = sols[t];
        for (size_t i = 0; i < s.size(); ++i)
            for (size_t j = i + 1; j < s.size(); ++j)
                if (s[i] == s[j] || g.is_adj(s[i], s[j])) { fprintf(stderr, "FATAL FIBER CONFLICT!\n"); return 2; }
        if (s.size() > best_sz) best_sz = s.size();
        uint32_t l = (uint32_t)s.size();
        of.write((char*)&l, 4);
        of.write((char*)s.data(), (size_t)l * 4);
    }
    fprintf(stderr, "[FiberMIS nH=%d k=%d NV=%d] moves=%.2fM best=%zu\n", nH, k, g.NV, tot / 1e6, best_sz);
    return 0;
}
