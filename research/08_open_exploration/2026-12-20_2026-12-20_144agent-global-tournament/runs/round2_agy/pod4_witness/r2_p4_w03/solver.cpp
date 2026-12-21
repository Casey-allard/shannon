// Bit-sliced independent-set LNS / K-warmstarted Subgraph-ILS / Exact-BnB solver for C_7^{\boxtimes 7}
// CPU-only, self-contained C++20, zero external dependencies.
// Compiles cleanly with: clang++ -O3 -std=c++20 -pthread solver.cpp -o solver

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

static constexpr int N = 823543;            // 7^7
static constexpr int NWORDS = (N + 63) / 64; // 12868
static constexpr int P7[7] = {117649, 16807, 2401, 343, 49, 7, 1};
static constexpr int MAX_BNB = 256;
static constexpr int MAX_H = 2048;          // up to 2048-vertex bit-sliced induced hole!
static constexpr int HWORDS = MAX_H / 64;   // 32

static uint8_t COORD[N][7];
static int32_t DNEG[7][7];
static int32_t DPOS[7][7];
static uint8_t LEE_DIST[7][7];

static void init_tables() {
    for (int v = 0; v < N; ++v) {
        int x = v;
        for (int j = 6; j >= 0; --j) {
            COORD[v][j] = static_cast<uint8_t>(x % 7);
            x /= 7;
        }
    }
    for (int j = 0; j < 7; ++j) {
        for (int c = 0; c < 7; ++c) {
            DNEG[j][c] = (c == 0) ? (6 * P7[j]) : (-P7[j]);
            DPOS[j][c] = (c == 6) ? (-6 * P7[j]) : (P7[j]);
        }
    }
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            int d = std::abs(a - b);
            LEE_DIST[a][b] = static_cast<uint8_t>(std::min(d, 7 - d));
        }
    }
}

static inline int encode(const int c[7]) {
    return c[0]*P7[0] + c[1]*P7[1] + c[2]*P7[2] + c[3]*P7[3]
         + c[4]*P7[4] + c[5]*P7[5] + c[6]*P7[6];
}

static inline int lee_l1(int u, int v) {
    const uint8_t* a = COORD[u];
    const uint8_t* b = COORD[v];
    return LEE_DIST[a[0]][b[0]] + LEE_DIST[a[1]][b[1]] + LEE_DIST[a[2]][b[2]] +
           LEE_DIST[a[3]][b[3]] + LEE_DIST[a[4]][b[4]] + LEE_DIST[a[5]][b[5]] +
           LEE_DIST[a[6]][b[6]];
}

static inline int lee_l1_5d(int u, int v) {
    const uint8_t* a = COORD[u];
    const uint8_t* b = COORD[v];
    return LEE_DIST[a[0]][b[0]] + LEE_DIST[a[1]][b[1]] + LEE_DIST[a[2]][b[2]] +
           LEE_DIST[a[3]][b[3]] + LEE_DIST[a[4]][b[4]];
}

static inline int lee_inf(int u, int v) {
    const uint8_t* a = COORD[u];
    const uint8_t* b = COORD[v];
    int m = LEE_DIST[a[0]][b[0]];
    for (int j = 1; j < 7; ++j) {
        int d = LEE_DIST[a[j]][b[j]];
        if (d > m) m = d;
    }
    return m;
}

static bool verify_exact(const std::vector<int>& I, int& out_conflicts, bool& out_dups) {
    std::vector<uint8_t> deg(N, 0);
    std::vector<uint8_t> inI(N, 0);
    out_dups = false;
    for (int u : I) {
        if (u < 0 || u >= N) return false;
        if (inI[u]) out_dups = true;
        inI[u] = 1;
        const uint8_t* c = COORD[u];
        int d0[3] = {DNEG[0][c[0]], 0, DPOS[0][c[0]]};
        int d1[3] = {DNEG[1][c[1]], 0, DPOS[1][c[1]]};
        int d2[3] = {DNEG[2][c[2]], 0, DPOS[2][c[2]]};
        int d3[3] = {DNEG[3][c[3]], 0, DPOS[3][c[3]]};
        int d4[3] = {DNEG[4][c[4]], 0, DPOS[4][c[4]]};
        int d5[3] = {DNEG[5][c[5]], 0, DPOS[5][c[5]]};
        int d6[3] = {DNEG[6][c[6]], 0, DPOS[6][c[6]]};
        for (int a0 = 0; a0 < 3; ++a0) { int v0 = u + d0[a0];
        for (int a1 = 0; a1 < 3; ++a1) { int v1 = v0 + d1[a1];
        for (int a2 = 0; a2 < 3; ++a2) { int v2 = v1 + d2[a2];
        for (int a3 = 0; a3 < 3; ++a3) { int v3 = v2 + d3[a3];
        for (int a4 = 0; a4 < 3; ++a4) { int v4 = v3 + d4[a4];
        for (int a5 = 0; a5 < 3; ++a5) { int v5 = v4 + d5[a5];
            deg[v5 + d6[0]]++;
            deg[v5 + d6[1]]++;
            deg[v5 + d6[2]]++;
        }}}}}}
    }
    out_conflicts = 0;
    for (int u : I) {
        if (deg[u] > 1) out_conflicts += (deg[u] - 1);
    }
    out_conflicts /= 2;
    return (!out_dups && out_conflicts == 0);
}

static std::vector<int> load_witness(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Failed to open witness: " << path << "\n";
        std::exit(1);
    }
    std::vector<int> res;
    int c[7];
    while (in >> c[0] >> c[1] >> c[2] >> c[3] >> c[4] >> c[5] >> c[6]) {
        res.push_back(encode(c));
    }
    return res;
}

static void save_witness(const std::string& path, std::vector<int> I) {
    std::sort(I.begin(), I.end());
    std::ofstream out(path);
    for (int u : I) {
        const uint8_t* c = COORD[u];
        out << int(c[0]) << ' ' << int(c[1]) << ' ' << int(c[2]) << ' '
            << int(c[3]) << ' ' << int(c[4]) << ' ' << int(c[5]) << ' '
            << int(c[6]) << '\n';
    }
}

struct Bits256 {
    uint64_t w[4];
    inline void clear() { w[0] = w[1] = w[2] = w[3] = 0; }
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void reset(int i) { w[i >> 6] &= ~(1ULL << (i & 63)); }
    inline bool empty() const { return (w[0] | w[1] | w[2] | w[3]) == 0; }
    inline int pop_first() {
        for (int k = 0; k < 4; ++k) {
            if (w[k]) {
                int b = __builtin_ctzll(w[k]);
                w[k] &= (w[k] - 1);
                return (k << 6) + b;
            }
        }
        return -1;
    }
    inline Bits256 operator&(const Bits256& o) const {
        return Bits256{{w[0] & o.w[0], w[1] & o.w[1], w[2] & o.w[2], w[3] & o.w[3]}};
    }
};

// Heap-allocated per-worker 2048-bit induced subgraph MIS solver (~512 KB per thread)
// Key upgrade in v3: K-WARMSTARTED ILS! Indices [0..K-1] are the removed IS vertices,
// so ILS starts RIGHT AT sol_sz = K and searches immediately for sol_sz >= K + 1!
struct SubgraphMIS {
    int m = 0;
    int mw = 0;
    std::vector<uint64_t> adj; // MAX_H * HWORDS
    uint64_t non_adj_256[MAX_BNB][4];
    uint64_t adj_256[MAX_BNB][4];
    int sol_deg[MAX_H];
    int xor_owner[MAX_H];
    uint8_t in_sol[MAX_H];
    int sol_list[MAX_H];
    int sol_pos[MAX_H];
    int sol_sz = 0;
    int best_sol[MAX_H];
    int best_sz = 0;
    int cur_sol[MAX_BNB];
    int bnb_nodes = 0;
    int bnb_cap = 0;
    bool bnb_hit_cap = false;
    int bnb_target = 0;
    int tabu[MAX_H];

    // Buffers
    int free_list[MAX_H];
    int t1_cnt[MAX_H];
    int t1_flat[MAX_H];
    int t1_off[MAX_H + 1];

    SubgraphMIS() : adj(MAX_H * HWORDS, 0) {}

    inline uint64_t* row_ptr(int i) { return &adj[i * HWORDS]; }
    inline const uint64_t* row_ptr(int i) const { return &adj[i * HWORDS]; }
    inline bool edge(int i, int j) const {
        return (adj[i * HWORDS + (j >> 6)] >> (j & 63)) & 1ULL;
    }

    void build(const std::vector<int>& verts) {
        m = static_cast<int>(verts.size());
        mw = (m + 63) / 64;
        for (int i = 0; i < m; ++i) {
            uint64_t* r = row_ptr(i);
            for (int w = 0; w < mw; ++w) r[w] = 0;
        }
        // Pack coords in L1/L2 buffer
        uint8_t c[MAX_H][7];
        for (int i = 0; i < m; ++i) {
            const uint8_t* s = COORD[verts[i]];
            c[i][0] = s[0]; c[i][1] = s[1]; c[i][2] = s[2]; c[i][3] = s[3];
            c[i][4] = s[4]; c[i][5] = s[5]; c[i][6] = s[6];
        }
        for (int i = 0; i < m; ++i) {
            const uint8_t* a = c[i];
            uint64_t* ri = row_ptr(i);
            for (int j = i + 1; j < m; ++j) {
                const uint8_t* b = c[j];
                if ((LEE_DIST[a[0]][b[0]] <= 1) & (LEE_DIST[a[1]][b[1]] <= 1) &
                    (LEE_DIST[a[2]][b[2]] <= 1) & (LEE_DIST[a[3]][b[3]] <= 1) &
                    (LEE_DIST[a[4]][b[4]] <= 1) & (LEE_DIST[a[5]][b[5]] <= 1) &
                    (LEE_DIST[a[6]][b[6]] <= 1)) {
                    ri[j >> 6] |= (1ULL << (j & 63));
                    adj[j * HWORDS + (i >> 6)] |= (1ULL << (i & 63));
                }
            }
        }
    }

    inline void add_s(int v) {
        sol_pos[v] = sol_sz;
        sol_list[sol_sz++] = v;
        in_sol[v] = 1;
        ++sol_deg[v];
        xor_owner[v] ^= v;
        const uint64_t* row = row_ptr(v);
        for (int w = 0; w < mw; ++w) {
            uint64_t bits = row[w];
            while (bits) {
                int b = __builtin_ctzll(bits);
                bits &= (bits - 1);
                int u = (w << 6) + b;
                ++sol_deg[u];
                xor_owner[u] ^= v;
            }
        }
    }

    inline void rem_s(int v) {
        int idx = sol_pos[v];
        int last = sol_list[--sol_sz];
        sol_list[idx] = last;
        sol_pos[last] = idx;
        sol_pos[v] = -1;
        in_sol[v] = 0;
        --sol_deg[v];
        xor_owner[v] ^= v;
        const uint64_t* row = row_ptr(v);
        for (int w = 0; w < mw; ++w) {
            uint64_t bits = row[w];
            while (bits) {
                int b = __builtin_ctzll(bits);
                bits &= (bits - 1);
                int u = (w << 6) + b;
                --sol_deg[u];
                xor_owner[u] ^= v;
            }
        }
    }

    inline void clear_sol() {
        sol_sz = 0;
        for (int i = 0; i < m; ++i) {
            in_sol[i] = 0;
            sol_pos[i] = -1;
            sol_deg[i] = 0;
            xor_owner[i] = 0;
        }
    }

    inline void load_K_warmstart(int K) {
        clear_sol();
        for (int i = 0; i < K; ++i) add_s(i);
    }

    inline void save_if_best() {
        if (sol_sz > best_sz) {
            best_sz = sol_sz;
            for (int i = 0; i < sol_sz; ++i) best_sol[i] = sol_list[i];
        }
    }

    inline void greedy_fill_h(std::mt19937_64& rng) {
        while (true) {
            int nf = 0;
            for (int i = 0; i < m; ++i) {
                if (sol_deg[i] == 0) free_list[nf++] = i;
            }
            if (nf == 0) break;
            if (nf == 1) { add_s(free_list[0]); break; }
            int best_v = free_list[0];
            int best_d = 1000000;
            int nb = 0;
            for (int idx = 0; idx < nf; ++idx) {
                int v = free_list[idx];
                int d = 0;
                for (int j = 0; j < nf; ++j) {
                    if (edge(v, free_list[j])) ++d;
                }
                if (d < best_d) { best_d = d; best_v = v; nb = 1; }
                else if (d == best_d) {
                    ++nb;
                    if (std::uniform_int_distribution<int>(0, nb - 1)(rng) == 0) best_v = v;
                }
            }
            add_s(best_v);
        }
    }

    // Fast exact (1,2)-swap improvement check
    bool try_1_for_2() {
        for (int i = 0; i < m; ++i) t1_cnt[i] = 0;
        for (int i = 0; i < m; ++i) {
            if (!in_sol[i] && sol_deg[i] == 1) ++t1_cnt[xor_owner[i]];
        }
        int total = 0;
        for (int i = 0; i < m; ++i) {
            t1_off[i] = total;
            total += t1_cnt[i];
            t1_cnt[i] = 0;
        }
        t1_off[m] = total;
        for (int i = 0; i < m; ++i) {
            if (!in_sol[i] && sol_deg[i] == 1) {
                int ow = xor_owner[i];
                t1_flat[t1_off[ow] + t1_cnt[ow]++] = i;
            }
        }
        for (int s = 0; s < sol_sz; ++s) {
            int ow = sol_list[s];
            int c = t1_cnt[ow];
            if (c < 2) continue;
            int st = t1_off[ow];
            for (int a = 0; a < c; ++a) {
                int va = t1_flat[st + a];
                for (int b = a + 1; b < c; ++b) {
                    int vb = t1_flat[st + b];
                    if (!edge(va, vb)) {
                        rem_s(ow);
                        add_s(va);
                        add_s(vb);
                        return true;
                    }
                }
            }
        }
        return false;
    }

    void local_12(std::mt19937_64& rng) {
        greedy_fill_h(rng);
        while (try_1_for_2()) greedy_fill_h(rng);
        save_if_best();
    }

    void bnb_color_sort(Bits256 cand, int* order, int* colors, int& out_n) {
        out_n = 0;
        int col = 0;
        while (!cand.empty()) {
            ++col;
            Bits256 pool = cand;
            while (!pool.empty()) {
                int v = pool.pop_first();
                cand.reset(v);
                Bits256 av{{adj_256[v][0], adj_256[v][1], adj_256[v][2], adj_256[v][3]}};
                pool = pool & av;
                order[out_n] = v;
                colors[out_n] = col;
                ++out_n;
            }
        }
    }

    void bnb_expand(Bits256 cand, int depth) {
        if (cand.empty()) {
            if (depth > best_sz) {
                best_sz = depth;
                for (int i = 0; i < depth; ++i) best_sol[i] = cur_sol[i];
            }
            return;
        }
        if (best_sz >= bnb_target) return;
        if (++bnb_nodes > bnb_cap) { bnb_hit_cap = true; return; }
        int order[MAX_BNB], colors[MAX_BNB], n = 0;
        bnb_color_sort(cand, order, colors, n);
        for (int i = n - 1; i >= 0; --i) {
            if (depth + colors[i] <= best_sz) return;
            if (depth + colors[i] < bnb_target) return;
            int v = order[i];
            cur_sol[depth] = v;
            Bits256 nav{{non_adj_256[v][0], non_adj_256[v][1], non_adj_256[v][2], non_adj_256[v][3]}};
            bnb_expand(cand & nav, depth + 1);
            if (bnb_hit_cap || best_sz >= bnb_target) return;
            cand.reset(v);
        }
    }

    // Assumes verts[0..K-1] is an independent set (the removed vertices from I)!
    int solve(int K, int ils_iters, int cap_bnb, std::mt19937_64& rng) {
        int win_sz = K + 1;

        // 1. K-WARMSTART directly at sol_sz == K + immediate (1,2) check!
        load_K_warmstart(K);
        best_sz = K;
        for (int i = 0; i < K; ++i) best_sol[i] = i;
        local_12(rng);
        if (best_sz >= win_sz) return best_sz;

        // 2. Exact bitset BnB if m <= MAX_BNB
        if (m <= MAX_BNB && cap_bnb > 0) {
            Bits256 all;
            all.clear();
            for (int i = 0; i < m; ++i) {
                all.set(i);
                const uint64_t* r = row_ptr(i);
                for (int w = 0; w < 4; ++w) {
                    adj_256[i][w] = (w < mw) ? r[w] : 0;
                    non_adj_256[i][w] = ~adj_256[i][w];
                }
                non_adj_256[i][i >> 6] &= ~(1ULL << (i & 63));
            }
            for (int i = m; i < MAX_BNB; ++i) {
                int wi = i >> 6;
                uint64_t bm = ~(1ULL << (i & 63));
                for (int j = 0; j < m; ++j) non_adj_256[j][wi] &= bm;
            }
            bnb_nodes = 0; bnb_cap = cap_bnb; bnb_hit_cap = false; bnb_target = win_sz;
            bnb_expand(all, 0);
            if (best_sz >= win_sz) return best_sz;
            if (!bnb_hit_cap) return best_sz; // PROVED exact!
        }

        // 3. Blazing-fast K-warmstarted Tabu ILS (plateau (1,1) swaps + (2,1)/(3,1) force-kicks + (1,2) upgrades!)
        if (ils_iters > 0) {
            for (int i = 0; i < m; ++i) tabu[i] = 0;
            clear_sol();
            for (int i = 0; i < best_sz; ++i) add_s(best_sol[i]);
            int no_imp = 0;
            for (int it = 1; it <= ils_iters; ++it) {
                // Collect tight-1 vertices outside sol
                int nt1 = 0, nt1_nt = 0;
                int non_tabu[MAX_H];
                for (int i = 0; i < m; ++i) {
                    if (!in_sol[i] && sol_deg[i] == 1) {
                        free_list[nt1++] = i;
                        if (tabu[i] <= it) non_tabu[nt1_nt++] = i;
                    }
                }
                if (nt1 > 0 && (it % 5 != 0)) {
                    int v = (nt1_nt > 0)
                        ? non_tabu[std::uniform_int_distribution<int>(0, nt1_nt - 1)(rng)]
                        : free_list[std::uniform_int_distribution<int>(0, nt1 - 1)(rng)];
                    int ow = xor_owner[v];
                    rem_s(ow);
                    add_s(v);
                    tabu[ow] = it + 4 + (rng() & 7);
                    local_12(rng);
                    if (best_sz >= win_sz) return best_sz;
                    ++no_imp;
                } else {
                    // Force-kick: add a vertex with sol_deg == 2 (or 3), eject blockers, refill + (1,2)!
                    int nc = 0;
                    int want = (it % 15 == 0) ? 3 : 2;
                    for (int i = 0; i < m; ++i) {
                        if (!in_sol[i] && sol_deg[i] == want && tabu[i] <= it) free_list[nc++] = i;
                    }
                    if (nc == 0) {
                        for (int i = 0; i < m; ++i) {
                            if (!in_sol[i] && sol_deg[i] <= 3) free_list[nc++] = i;
                        }
                    }
                    if (nc > 0) {
                        int v = free_list[std::uniform_int_distribution<int>(0, nc - 1)(rng)];
                        int ejected[16], ne = 0;
                        const uint64_t* row = row_ptr(v);
                        for (int w = 0; w < mw; ++w) {
                            uint64_t bits = row[w];
                            while (bits) {
                                int b = __builtin_ctzll(bits);
                                bits &= (bits - 1);
                                int u = (w << 6) + b;
                                if (in_sol[u] && ne < 16) ejected[ne++] = u;
                            }
                        }
                        for (int e = 0; e < ne; ++e) { rem_s(ejected[e]); tabu[ejected[e]] = it + 5 + (rng() & 7); }
                        add_s(v);
                        local_12(rng);
                        if (best_sz >= win_sz) return best_sz;
                        ++no_imp;
                    }
                }
                if (sol_sz < best_sz - 3 || no_imp > 140) {
                    clear_sol();
                    for (int i = 0; i < best_sz; ++i) add_s(best_sol[i]);
                    no_imp = 0;
                    // Multi-vertex shake: drop 2..6 random vertices, refill + (1,2)
                    int drop_k = std::min(sol_sz, 2 + int(rng() % 5));
                    for (int d = 0; d < drop_k; ++d) {
                        int idx = std::uniform_int_distribution<int>(0, sol_sz - 1)(rng);
                        int u = sol_list[idx];
                        rem_s(u);
                        tabu[u] = it + 6;
                    }
                    local_12(rng);
                    if (best_sz >= win_sz) return best_sz;
                }
            }
        }
        return best_sz;
    }
};

struct Solver {
    std::vector<int> I;
    std::vector<int> pos_in_I;
    std::vector<uint8_t> deg;
    std::vector<uint64_t> free_mask;
    std::vector<uint64_t> low_mask;
    std::vector<int32_t> xor_nb;
    std::vector<uint8_t> is_rem;
    std::vector<uint8_t> is_defect;
    std::vector<int> freed_buf;
    std::vector<int> defect_I;
    std::vector<int> frontier_I;
    SubgraphMIS sub;
    std::mt19937_64 rng;
    int tid = 0;

    Solver(int thread_id, uint64_t seed)
        : pos_in_I(N, -1), deg(N, 0), free_mask(NWORDS, ~0ULL), low_mask(NWORDS, ~0ULL),
          xor_nb(N, 0), is_rem(N, 0), is_defect(N, 0), rng(seed), tid(thread_id) {
        int rem = N & 63;
        if (rem) {
            uint64_t mask = (1ULL << rem) - 1;
            free_mask[NWORDS - 1] = mask;
            low_mask[NWORDS - 1] = mask;
        }
        freed_buf.reserve(16384);
    }

    inline void set_masks(int v, uint8_t d) {
        int wi = v >> 6;
        uint64_t bm = 1ULL << (v & 63);
        if (d == 0) { free_mask[wi] |= bm; low_mask[wi] |= bm; }
        else if (d == 1) { free_mask[wi] &= ~bm; low_mask[wi] |= bm; }
        else { free_mask[wi] &= ~bm; low_mask[wi] &= ~bm; }
    }

    inline void add_v(int u) {
        int idx = static_cast<int>(I.size());
        I.push_back(u);
        pos_in_I[u] = idx;
        const uint8_t* c = COORD[u];
        int d0[3] = {DNEG[0][c[0]], 0, DPOS[0][c[0]]};
        int d1[3] = {DNEG[1][c[1]], 0, DPOS[1][c[1]]};
        int d2[3] = {DNEG[2][c[2]], 0, DPOS[2][c[2]]};
        int d3[3] = {DNEG[3][c[3]], 0, DPOS[3][c[3]]};
        int d4[3] = {DNEG[4][c[4]], 0, DPOS[4][c[4]]};
        int d5[3] = {DNEG[5][c[5]], 0, DPOS[5][c[5]]};
        int d6[3] = {DNEG[6][c[6]], 0, DPOS[6][c[6]]};
        for (int a0 = 0; a0 < 3; ++a0) { int v0 = u + d0[a0];
        for (int a1 = 0; a1 < 3; ++a1) { int v1 = v0 + d1[a1];
        for (int a2 = 0; a2 < 3; ++a2) { int v2 = v1 + d2[a2];
        for (int a3 = 0; a3 < 3; ++a3) { int v3 = v2 + d3[a3];
        for (int a4 = 0; a4 < 3; ++a4) { int v4 = v3 + d4[a4];
        for (int a5 = 0; a5 < 3; ++a5) { int v5 = v4 + d5[a5];
            int w0 = v5 + d6[0]; int w1 = v5 + d6[1]; int w2 = v5 + d6[2];
            uint8_t nd0 = ++deg[w0]; xor_nb[w0] ^= u; if (nd0 <= 2) set_masks(w0, nd0);
            uint8_t nd1 = ++deg[w1]; xor_nb[w1] ^= u; if (nd1 <= 2) set_masks(w1, nd1);
            uint8_t nd2 = ++deg[w2]; xor_nb[w2] ^= u; if (nd2 <= 2) set_masks(w2, nd2);
        }}}}}}
    }

    template<bool RECORD_FREED>
    inline void remove_v(int u) {
        int idx = pos_in_I[u];
        int last = I.back();
        I[idx] = last;
        pos_in_I[last] = idx;
        I.pop_back();
        pos_in_I[u] = -1;

        const uint8_t* c = COORD[u];
        int d0[3] = {DNEG[0][c[0]], 0, DPOS[0][c[0]]};
        int d1[3] = {DNEG[1][c[1]], 0, DPOS[1][c[1]]};
        int d2[3] = {DNEG[2][c[2]], 0, DPOS[2][c[2]]};
        int d3[3] = {DNEG[3][c[3]], 0, DPOS[3][c[3]]};
        int d4[3] = {DNEG[4][c[4]], 0, DPOS[4][c[4]]};
        int d5[3] = {DNEG[5][c[5]], 0, DPOS[5][c[5]]};
        int d6[3] = {DNEG[6][c[6]], 0, DPOS[6][c[6]]};
        for (int a0 = 0; a0 < 3; ++a0) { int v0 = u + d0[a0];
        for (int a1 = 0; a1 < 3; ++a1) { int v1 = v0 + d1[a1];
        for (int a2 = 0; a2 < 3; ++a2) { int v2 = v1 + d2[a2];
        for (int a3 = 0; a3 < 3; ++a3) { int v3 = v2 + d3[a3];
        for (int a4 = 0; a4 < 3; ++a4) { int v4 = v3 + d4[a4];
        for (int a5 = 0; a5 < 3; ++a5) { int v5 = v4 + d5[a5];
            int w0 = v5 + d6[0]; int w1 = v5 + d6[1]; int w2 = v5 + d6[2];
            uint8_t nd0 = --deg[w0]; xor_nb[w0] ^= u;
            if (nd0 <= 1) { set_masks(w0, nd0); if constexpr (RECORD_FREED) { if (nd0 == 0) freed_buf.push_back(w0); } }
            uint8_t nd1 = --deg[w1]; xor_nb[w1] ^= u;
            if (nd1 <= 1) { set_masks(w1, nd1); if constexpr (RECORD_FREED) { if (nd1 == 0) freed_buf.push_back(w1); } }
            uint8_t nd2 = --deg[w2]; xor_nb[w2] ^= u;
            if (nd2 <= 1) { set_masks(w2, nd2); if constexpr (RECORD_FREED) { if (nd2 == 0) freed_buf.push_back(w2); } }
        }}}}}}
    }

    void reset_to(const std::vector<int>& seed) {
        I.clear();
        std::fill(pos_in_I.begin(), pos_in_I.end(), -1);
        std::fill(deg.begin(), deg.end(), 0);
        std::fill(free_mask.begin(), free_mask.end(), ~0ULL);
        std::fill(low_mask.begin(), low_mask.end(), ~0ULL);
        int rem = N & 63;
        if (rem) {
            uint64_t mask = (1ULL << rem) - 1;
            free_mask[NWORDS - 1] = mask;
            low_mask[NWORDS - 1] = mask;
        }
        std::fill(xor_nb.begin(), xor_nb.end(), 0);
        for (int u : seed) add_v(u);
    }

    void build_defect_lists() {
        static const uint16_t S10[] = {4, 8, 13, 17, 26, 28, 30, 39, 43, 48};
        auto in_S10 = [&](int s) {
            for (auto x : S10) if (x == s) return true;
            return false;
        };
        std::fill(is_defect.begin(), is_defect.end(), 0);
        defect_I.clear();
        frontier_I.clear();
        std::unordered_set<int> def_pfx;
        for (int u : I) {
            if (!in_S10(u % 49)) def_pfx.insert(u / 49);
        }
        for (int pfx : def_pfx) {
            int base = pfx * 49;
            for (int k = 0; k < 49; ++k) is_defect[base + k] = 1;
        }
        for (int u : I) {
            if (is_defect[u]) defect_I.push_back(u);
        }
        for (int u : I) {
            if (!is_defect[u]) {
                for (int d : defect_I) {
                    const uint8_t* a = COORD[u];
                    const uint8_t* b = COORD[d];
                    if ((LEE_DIST[a[0]][b[0]] <= 1) & (LEE_DIST[a[1]][b[1]] <= 1) &
                        (LEE_DIST[a[2]][b[2]] <= 1) & (LEE_DIST[a[3]][b[3]] <= 1) &
                        (LEE_DIST[a[4]][b[4]] <= 1)) {
                        frontier_I.push_back(u);
                        break;
                    }
                }
            }
        }
    }

    int greedy_fill() {
        int added = 0;
        for (int wi = 0; wi < NWORDS; ++wi) {
            while (free_mask[wi]) {
                int b = __builtin_ctzll(free_mask[wi]);
                int v = (wi << 6) + b;
                if (deg[v] == 0) { add_v(v); ++added; }
                else free_mask[wi] &= ~(1ULL << b);
            }
        }
        return added;
    }

    // modes:
    //  0: Unrestricted 7D Lee L1 ball (NO distance cutoff -> hits ANY K!)
    //  1: Unrestricted 7D Lee Linf+L1 ball
    //  2: Unrestricted 5D-prefix fiber cluster (groups full (5,6) fibers!)
    //  3: 1D-coordinate slice ruin (removes entire slice x_coord == val or subslice!)
    //  4: Defect-core cluster (ALL defect vertices + nearest pure fibers!)
    //  5: Bubble-frontier cluster (boundary between T10 and S8/S2!)
    int hole_step(int mode, int target_k, int ils_iters, int bnb_cap,
                  double tie_prob,
                  std::vector<int>& removed_buf, std::vector<int>& cand_buf,
                  std::vector<std::pair<int,int>>& dist_buf,
                  int& out_K, int& out_fsz, int& out_best_h, bool& out_bnb_proved) {
        out_K = 0; out_fsz = 0; out_best_h = 0; out_bnb_proved = false;
        int nI = static_cast<int>(I.size());
        if (nI == 0) return -1;

        int center = I[std::uniform_int_distribution<int>(0, nI - 1)(rng)];
        if (mode == 4 && !defect_I.empty()) {
            center = defect_I[std::uniform_int_distribution<int>(0, static_cast<int>(defect_I.size()) - 1)(rng)];
        } else if (mode == 5 && !frontier_I.empty()) {
            center = frontier_I[std::uniform_int_distribution<int>(0, static_cast<int>(frontier_I.size()) - 1)(rng)];
        }

        dist_buf.clear();
        if (mode == 3) {
            // 1D slice ruin! Prefer coord 5 or 6 (smaller slices: 375 vertices!) or random coord
            int ax = (rng() & 1) ? (5 + int(rng() & 1)) : int(rng() % 7);
            int val = int(rng() % 7);
            for (int u : I) {
                if (COORD[u][ax] == val) {
                    int jitter = std::uniform_int_distribution<int>(0, 2)(rng);
                    dist_buf.emplace_back(lee_l1(center, u) + jitter, u);
                }
            }
            if (dist_buf.empty()) return -1;
        } else if (mode == 2) {
            for (int u : I) {
                int j = std::uniform_int_distribution<int>(0, 1)(rng);
                dist_buf.emplace_back(lee_l1_5d(center, u) * 2 + j, u);
            }
        } else if (mode == 4) {
            for (int u : I) {
                int bonus = is_defect[u] ? -4 : 0;
                int j = std::uniform_int_distribution<int>(0, 2)(rng);
                dist_buf.emplace_back(lee_l1_5d(center, u) * 2 + bonus + j, u);
            }
        } else if (mode == 5) {
            for (int u : I) {
                int j = std::uniform_int_distribution<int>(0, 2)(rng);
                dist_buf.emplace_back(lee_l1_5d(center, u) * 2 + j, u);
            }
        } else if (mode == 1) {
            for (int u : I) {
                int j = std::uniform_int_distribution<int>(0, 3)(rng);
                dist_buf.emplace_back(lee_inf(center, u) * 6 + lee_l1(center, u) + j, u);
            }
        } else {
            for (int u : I) {
                int j = std::uniform_int_distribution<int>(0, 3)(rng);
                dist_buf.emplace_back(lee_l1(center, u) * 2 + j, u);
            }
        }

        int K = std::min<int>(target_k, static_cast<int>(dist_buf.size()));
        if (K == 0) return -1;
        std::nth_element(dist_buf.begin(), dist_buf.begin() + K - 1, dist_buf.end());
        out_K = K;

        removed_buf.clear();
        for (int i = 0; i < K; ++i) {
            int u = dist_buf[i].second;
            removed_buf.push_back(u);
            is_rem[u] = 1;
        }
        freed_buf.clear();
        for (int u : removed_buf) remove_v<true>(u);

        int fsz = static_cast<int>(freed_buf.size());
        out_fsz = fsz;
        if (fsz <= K) {
            for (int u : removed_buf) { is_rem[u] = 0; add_v(u); }
            return -1;
        }

        // CRITICAL: Put ALL removed_buf vertices at indices [0..K-1] for K-warmstarted ILS!
        cand_buf.clear();
        for (int u : removed_buf) cand_buf.push_back(u);

        if (fsz <= MAX_H) {
            for (int v : freed_buf) {
                if (!is_rem[v]) cand_buf.push_back(v);
            }
        } else {
            // Keep closest non-removed freed vertices up to MAX_H
            std::vector<int> extras;
            extras.reserve(fsz);
            for (int v : freed_buf) {
                if (!is_rem[v]) extras.push_back(v);
            }
            std::shuffle(extras.begin(), extras.end(), rng);
            int need = MAX_H - K;
            if (need > 0) {
                int take = std::min<int>(need, static_cast<int>(extras.size()));
                for (int i = 0; i < take; ++i) cand_buf.push_back(extras[i]);
            }
        }

        sub.build(cand_buf);
        int bsz = sub.solve(K, ils_iters, bnb_cap, rng);
        out_best_h = bsz;
        out_bnb_proved = (sub.m <= MAX_BNB && !sub.bnb_hit_cap);

        if (bsz > K) {
            for (int u : removed_buf) is_rem[u] = 0;
            for (int i = 0; i < bsz; ++i) add_v(cand_buf[sub.best_sol[i]]);
            int extra = greedy_fill();
            return (bsz - K) + extra;
        }

        if (bsz == K && tie_prob > 0.0) {
            int diff = 0;
            for (int i = 0; i < bsz; ++i) {
                if (!is_rem[cand_buf[sub.best_sol[i]]]) ++diff;
            }
            if (diff > 0 && std::uniform_real_distribution<double>(0.0, 1.0)(rng) < tie_prob) {
                for (int u : removed_buf) is_rem[u] = 0;
                for (int i = 0; i < bsz; ++i) add_v(cand_buf[sub.best_sol[i]]);
                int extra = greedy_fill();
                return extra;
            }
        }

        for (int u : removed_buf) { is_rem[u] = 0; add_v(u); }
        return -999;
    }
};

struct SharedState {
    std::mutex mtx;
    int best_size = 0;
    std::vector<int> best_I;
    std::string out_path;
    std::atomic<uint64_t> total_holes{0};
    std::atomic<uint64_t> total_ties{0};
    std::atomic<uint64_t> total_bnb_proved{0};
    std::atomic<uint64_t> total_oversized{0};
    std::atomic<uint64_t> total_fsz_sum{0};
    std::atomic<uint64_t> total_k_sum{0};
    std::atomic<uint64_t> max_k_tried{0};
    std::atomic<uint64_t> total_improvements{0};
    std::chrono::steady_clock::time_point start_time;

    void try_submit(const std::vector<int>& cand, int tid, const char* tag) {
        if (static_cast<int>(cand.size()) <= best_size) return;
        int conf = 0; bool dups = false;
        if (!verify_exact(cand, conf, dups)) {
            std::lock_guard<std::mutex> lk(mtx);
            std::cerr << "[ERROR] invalid candidate t" << tid << " (" << tag << ") sz="
                      << cand.size() << " conf=" << conf << " dups=" << dups << "\n";
            return;
        }
        std::lock_guard<std::mutex> lk(mtx);
        if (static_cast<int>(cand.size()) > best_size) {
            best_size = static_cast<int>(cand.size());
            best_I = cand;
            total_improvements++;
            save_witness(out_path, best_I);
            double elapsed = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start_time).count();
            std::cout << "[NEW RECORD] M=" << best_size << " (t" << tid << ", " << tag
                      << ", t=" << std::fixed << std::setprecision(2) << elapsed << "s) -> "
                      << out_path << std::endl;
        }
    }
};

static void worker_fn(int tid, const std::vector<int>& seed_I,
                      SharedState& shared, std::chrono::steady_clock::time_point deadline,
                      uint64_t base_seed) {
    Solver S(tid, base_seed ^ (uint64_t(tid + 1) * 0x9e3779b97f4a7c15ULL));
    S.reset_to(seed_I);
    S.build_defect_lists();

    std::vector<int> removed_buf, cand_buf;
    std::vector<std::pair<int,int>> dist_buf;
    removed_buf.reserve(1024);
    cand_buf.reserve(MAX_H + 16);
    dist_buf.reserve(4096);

    int local_best = static_cast<int>(S.I.size());
    uint64_t iter = 0;

    while (std::chrono::steady_clock::now() < deadline) {
        if ((iter & 63) == 0) {
            std::vector<int> gI;
            int gbest = 0;
            {
                std::lock_guard<std::mutex> lk(shared.mtx);
                gbest = shared.best_size;
                if (gbest > local_best) gI = shared.best_I;
            }
            if (!gI.empty()) {
                local_best = gbest;
                S.reset_to(gI);
                S.build_defect_lists();
            }
        }

        int mode = 0, k = 60, ils_iters = 300, bnb_cap = 0;
        double tie_prob = 0.50;

        switch (tid % 8) {
            case 0: // Full defect bubble + 1-ring (K = 100..220!)
                mode = 4;
                k = std::uniform_int_distribution<int>(100, 220)(S.rng);
                ils_iters = 600; bnb_cap = 0; tie_prob = 0.40;
                break;
            case 1: // Bubble frontier expansion (K = 60..160!)
                mode = 5;
                k = std::uniform_int_distribution<int>(60, 160)(S.rng);
                ils_iters = 500; bnb_cap = 0; tie_prob = 0.45;
                break;
            case 2: // 1D-coordinate slice ruin (K = 120..380!)
                mode = 3;
                k = std::uniform_int_distribution<int>(120, 380)(S.rng);
                ils_iters = 700; bnb_cap = 0; tie_prob = 0.35;
                break;
            case 3: // Global 5D-prefix multi-fiber ruin (K = 50..180!)
                mode = 2;
                k = std::uniform_int_distribution<int>(50, 180)(S.rng);
                ils_iters = 500; bnb_cap = 0; tie_prob = 0.45;
                break;
            case 4: // Global 7D L1 ball (K = 35..140!)
                mode = 0;
                k = std::uniform_int_distribution<int>(35, 140)(S.rng);
                ils_iters = 450; bnb_cap = 0; tie_prob = 0.50;
                break;
            case 5: // Global 7D Linf ball (K = 50..180!)
                mode = 1;
                k = std::uniform_int_distribution<int>(50, 180)(S.rng);
                ils_iters = 500; bnb_cap = 0; tie_prob = 0.45;
                break;
            case 6: // Deep defect+bubble K-warmstart (K = 180..360!)
                mode = (iter & 1) ? 4 : 5;
                k = std::uniform_int_distribution<int>(180, 360)(S.rng);
                ils_iters = 900; bnb_cap = 0; tie_prob = 0.30;
                break;
            case 7: // Medium exact-BnB + ILS sweep (K = 15..55!)
                mode = (iter % 3 == 0) ? 4 : ((iter % 3 == 1) ? 2 : 0);
                k = std::uniform_int_distribution<int>(15, 55)(S.rng);
                ils_iters = 350; bnb_cap = 15000; tie_prob = 0.55;
                break;
        }

        int actual_k = 0, fsz = 0, best_h = 0;
        bool proved = false;
        int delta = S.hole_step(mode, k, ils_iters, bnb_cap, tie_prob,
                                removed_buf, cand_buf, dist_buf, actual_k, fsz, best_h, proved);
        shared.total_holes++;
        shared.total_fsz_sum += fsz;
        shared.total_k_sum += actual_k;
        uint64_t prev_mk = shared.max_k_tried.load();
        while (uint64_t(actual_k) > prev_mk && !shared.max_k_tried.compare_exchange_weak(prev_mk, uint64_t(actual_k))) {}
        if (fsz > MAX_H) shared.total_oversized++;
        if (proved) shared.total_bnb_proved++;

        if (delta != -999 && static_cast<int>(S.I.size()) > local_best) {
            local_best = static_cast<int>(S.I.size());
            shared.try_submit(S.I, tid, "HOLE-V3");
            S.build_defect_lists();
        } else if (delta == 0) {
            shared.total_ties++;
        }

        if (iter % 500 == 499) {
            std::lock_guard<std::mutex> lk(shared.mtx);
            S.reset_to(shared.best_I);
            local_best = shared.best_size;
            S.build_defect_lists();
        }
        ++iter;
    }
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <seed_witness.txt> <out_witness.txt> [seconds=55] [threads=8] [rng_seed=2026]\n";
        return 1;
    }
    std::string seed_path = argv[1];
    std::string out_path = argv[2];
    double max_sec = (argc >= 4) ? std::stod(argv[3]) : 55.0;
    int num_threads = (argc >= 5) ? std::stoi(argv[4]) : 8;
    uint64_t base_seed = (argc >= 6) ? std::stoull(argv[5]) : 2026ULL;

    init_tables();
    auto seed_I = load_witness(seed_path);
    int conf = 0; bool dups = false;
    bool ok = verify_exact(seed_I, conf, dups);
    std::cout << "Loaded seed: M=" << seed_I.size() << " verified=" << (ok ? "YES" : "NO")
              << " conf=" << conf << " dups=" << dups << "\n";
    if (!ok) return 2;

    SharedState shared;
    shared.best_size = static_cast<int>(seed_I.size());
    shared.best_I = seed_I;
    shared.out_path = out_path;
    shared.start_time = std::chrono::steady_clock::now();
    auto deadline = shared.start_time + std::chrono::milliseconds(static_cast<int64_t>(max_sec * 1000.0));
    save_witness(out_path, seed_I);

    std::cout << "Starting " << num_threads << " threads for " << max_sec
              << "s (MAX_H=" << MAX_H << ", seed=" << base_seed << ")...\n" << std::flush;

    std::vector<std::thread> threads;
    for (int t = 0; t < num_threads; ++t) {
        threads.emplace_back(worker_fn, t, std::cref(seed_I),
                             std::ref(shared), deadline, base_seed);
    }
    for (auto& th : threads) th.join();

    double elapsed = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - shared.start_time).count();
    int fconf = 0; bool fdups = false;
    bool fok = verify_exact(shared.best_I, fconf, fdups);
    uint64_t nh = shared.total_holes.load();
    double avg_fsz = nh ? double(shared.total_fsz_sum.load()) / double(nh) : 0.0;
    double avg_k = nh ? double(shared.total_k_sum.load()) / double(nh) : 0.0;
    std::cout << "DONE in " << std::fixed << std::setprecision(2) << elapsed << "s"
              << " | final_M=" << shared.best_size
              << " | verified=" << (fok ? "YES" : "NO")
              << " | improvements=" << shared.total_improvements.load()
              << " | holes=" << nh
              << " | holes_per_s=" << std::setprecision(1) << (nh / elapsed)
              << " | avg_K=" << avg_k
              << " | max_K=" << shared.max_k_tried.load()
              << " | avg_freed=" << avg_fsz
              << " | oversized=" << shared.total_oversized.load()
              << " | bnb_proved=" << shared.total_bnb_proved.load()
              << " | ties=" << shared.total_ties.load()
              << "\n";
    return fok ? 0 : 3;
}
