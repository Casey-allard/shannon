// d8_solver.cpp — Fast CPU-only C++ local-release / tabu / exact-MIS optimizer on Z_7^8
// Targets M >= 12,144 in C_7^{\boxtimes 8} (5,764,801 vertices).
// Delete compiled binary before finishing.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

static constexpr int D = 8;
static constexpr int Q = 7;
static constexpr int32_t N = 5764801; // 7^8
static constexpr int32_t POW7[D] = {823543, 117649, 16807, 2401, 343, 49, 7, 1};
static constexpr uint16_t IN_BIT = 0x8000u;
static constexpr uint16_t CNT_MASK = 0x7FFFu;

static uint8_t PREV7[Q], NEXT7[Q];
static uint8_t LEE7[Q][Q];
static bool ADJ7[Q][Q];

static void init_tables() {
    for (int a = 0; a < Q; ++a) {
        PREV7[a] = (a + Q - 1) % Q;
        NEXT7[a] = (a + 1) % Q;
        for (int b = 0; b < Q; ++b) {
            int d = std::abs(a - b);
            LEE7[a][b] = (uint8_t)std::min(d, Q - d);
            ADJ7[a][b] = (LEE7[a][b] <= 1);
        }
    }
}

struct Vec8 {
    std::array<uint8_t, D> c;
    int32_t idx;
};

static inline int32_t encode(const std::array<uint8_t, D>& c) {
    int32_t x = 0;
    for (int j = 0; j < D; ++j) x = x * Q + c[j];
    return x;
}

static inline std::array<uint8_t, D> decode(int32_t idx) {
    std::array<uint8_t, D> c{};
    for (int j = D - 1; j >= 0; --j) {
        c[j] = (uint8_t)(idx % Q);
        idx /= Q;
    }
    return c;
}

static inline bool adj8(const std::array<uint8_t, D>& a, const std::array<uint8_t, D>& b) {
    for (int j = 0; j < D; ++j) {
        if (!ADJ7[a[j]][b[j]]) return false;
    }
    return true;
}

static inline int linf8(const std::array<uint8_t, D>& a, const std::array<uint8_t, D>& b) {
    int m = 0;
    for (int j = 0; j < D; ++j) {
        int d = LEE7[a[j]][b[j]];
        if (d > m) m = d;
    }
    return m;
}

static inline void fill_opts(const std::array<uint8_t, D>& c, int32_t opts[D][3]) {
    for (int j = 0; j < D; ++j) {
        opts[j][0] = (int32_t)PREV7[c[j]] * POW7[j];
        opts[j][1] = (int32_t)c[j] * POW7[j];
        opts[j][2] = (int32_t)NEXT7[c[j]] * POW7[j];
    }
}

static std::vector<std::vector<uint8_t>> load_coords(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "ERROR: cannot open " << path << "\n";
        std::exit(1);
    }
    std::vector<std::vector<uint8_t>> pts;
    std::string line;
    while (std::getline(in, line)) {
        auto pos = line.find_first_not_of(" \t\r\n");
        if (pos == std::string::npos || line[pos] == '#') continue;
        std::istringstream iss(line);
        std::vector<uint8_t> v;
        int x;
        while (iss >> x) v.push_back((uint8_t)x);
        if (!v.empty()) pts.push_back(std::move(v));
    }
    return pts;
}

static void save_coords(const std::string& path, const std::vector<Vec8>& pts, const std::string& header) {
    std::ofstream out(path);
    if (!out) {
        std::cerr << "ERROR: cannot write " << path << "\n";
        return;
    }
    if (!header.empty()) out << "# " << header << "\n";
    for (const auto& v : pts) {
        for (int j = 0; j < D; ++j) {
            if (j) out << ' ';
            out << (int)v.c[j];
        }
        out << '\n';
    }
}

static int64_t verify_exact(const std::vector<Vec8>& pts, std::vector<uint16_t>& tmp_cov) {
    std::fill(tmp_cov.begin(), tmp_cov.end(), 0);
    int64_t bad = 0;
    for (const auto& v : pts) {
        int32_t idx = encode(v.c);
        if (idx != v.idx) ++bad;
        if (tmp_cov[idx] & IN_BIT) ++bad; // duplicate
        if (tmp_cov[idx] & CNT_MASK) ++bad; // conflict
        int32_t opts[D][3];
        fill_opts(v.c, opts);
        for (int i0 = 0; i0 < 3; ++i0) { int32_t b0 = opts[0][i0];
        for (int i1 = 0; i1 < 3; ++i1) { int32_t b1 = b0 + opts[1][i1];
        for (int i2 = 0; i2 < 3; ++i2) { int32_t b2 = b1 + opts[2][i2];
        for (int i3 = 0; i3 < 3; ++i3) { int32_t b3 = b2 + opts[3][i3];
        for (int i4 = 0; i4 < 3; ++i4) { int32_t b4 = b3 + opts[4][i4];
        for (int i5 = 0; i5 < 3; ++i5) { int32_t b5 = b4 + opts[5][i5];
        for (int i6 = 0; i6 < 3; ++i6) { int32_t b6 = b5 + opts[6][i6];
            tmp_cov[b6 + opts[7][0]] += 1;
            tmp_cov[b6 + opts[7][1]] += 1;
            tmp_cov[b6 + opts[7][2]] += 1;
        }}}}}}}
        tmp_cov[idx] |= IN_BIT;
    }
    return bad;
}

// Fast exact MIS solver on small candidate sets (up to 64 vertices exact via bitsets,
// or >64 vertices via randomized multi-start greedy + local 1-2 improvement).
struct SmallMIS {
    int n = 0;
    std::array<uint64_t, 64> non_adj{};
    std::array<uint64_t, 64> adj{};
    int best_sz = 0;
    uint64_t best_mask = 0;
    int nodes = 0;
    int node_limit = 50000;
    int target_beat = 0; // if > 0 and best_sz >= target_beat, return early

    void dfs(uint64_t cand, uint64_t cur, int cur_sz) {
        if (cur_sz + __builtin_popcountll(cand) <= best_sz) return;
        if (cand == 0) {
            if (cur_sz > best_sz) {
                best_sz = cur_sz;
                best_mask = cur;
            }
            return;
        }
        if (best_sz >= target_beat && target_beat > 0) return;
        if (++nodes > node_limit) return;

        // Simple greedy coloring upper bound (very fast in 64-bit)
        uint64_t rem = cand;
        int colors = 0;
        while (rem) {
            ++colors;
            if (cur_sz + colors > best_sz) break;
            uint64_t avail = rem;
            while (avail) {
                int v = __builtin_ctzll(avail);
                rem &= ~(1ULL << v);
                avail &= adj[v]; // wait: independent set in complement = clique, so same color = CLIQUE of conflict graph!
                // Wait: two vertices in same color class are mutually conflicting (adjacent in conflict graph),
                // so at most ONE from each color class can enter an independent set.
            }
        }
        if (rem == 0 && cur_sz + colors <= best_sz) return;

        // Pick vertex in cand with MINIMUM degree in cand (isolated vertices forced immediately!)
        int best_v = -1;
        int best_deg = 999;
        uint64_t tmp = cand;
        while (tmp) {
            int v = __builtin_ctzll(tmp);
            tmp &= tmp - 1;
            int deg = __builtin_popcountll(cand & adj[v]);
            if (deg == 0) {
                // Force isolated vertex immediately (no branching!)
                dfs(cand & ~(1ULL << v), cur | (1ULL << v), cur_sz + 1);
                return;
            }
            if (deg < best_deg) {
                best_deg = deg;
                best_v = v;
                if (deg == 1) break;
            }
        }
        // If deg == 1, forcing best_v is ALWAYS optimal (dominates its unique neighbor)!
        if (best_deg == 1) {
            dfs(cand & non_adj[best_v], cur | (1ULL << best_v), cur_sz + 1);
            return;
        }
        // Branch: pick max-degree vertex to split faster
        int branch_v = best_v;
        int max_deg = -1;
        tmp = cand;
        while (tmp) {
            int v = __builtin_ctzll(tmp);
            tmp &= tmp - 1;
            int deg = __builtin_popcountll(cand & adj[v]);
            if (deg > max_deg) {
                max_deg = deg;
                branch_v = v;
            }
        }
        uint64_t bit = 1ULL << branch_v;
        // Branch 1: exclude branch_v first? Or include branch_v first.
        dfs(cand & non_adj[branch_v], cur | bit, cur_sz + 1);
        if (best_sz >= target_beat && target_beat > 0) return;
        dfs(cand & ~bit, cur, cur_sz);
    }

    // Returns indices in [0..n-1]
    std::vector<int> solve(const std::vector<Vec8>& F, int k_removed, std::mt19937_64& rng, int limit = 60000) {
        int m = (int)F.size();
        if (m == 0) return {};
        if (m <= 64) {
            n = m;
            for (int i = 0; i < m; ++i) {
                adj[i] = 0;
                non_adj[i] = 0;
            }
            for (int i = 0; i < m; ++i) {
                for (int j = i + 1; j < m; ++j) {
                    if (adj8(F[i].c, F[j].c)) {
                        adj[i] |= (1ULL << j);
                        adj[j] |= (1ULL << i);
                    }
                }
            }
            uint64_t all = (m == 64) ? ~0ULL : ((1ULL << m) - 1ULL);
            for (int i = 0; i < m; ++i) {
                non_adj[i] = all & ~adj[i] & ~(1ULL << i);
            }
            best_sz = 0;
            best_mask = 0;
            nodes = 0;
            node_limit = limit;
            target_beat = k_removed + 1;
            dfs(all, 0, 0);
            std::vector<int> res;
            uint64_t mask = best_mask;
            while (mask) {
                int v = __builtin_ctzll(mask);
                mask &= mask - 1;
                res.push_back(v);
            }
            return res;
        }
        // Larger than 64: fast multi-start greedy (min-degree + randomized) + 1-to-2 local polish
        std::vector<std::vector<int>> nadj(m);
        for (int i = 0; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                if (adj8(F[i].c, F[j].c)) {
                    nadj[i].push_back(j);
                    nadj[j].push_back(i);
                }
            }
        }
        std::vector<int> best_sol;
        std::vector<uint8_t> alive(m);
        std::vector<int> deg(m);
        std::vector<int> order(m);
        std::iota(order.begin(), order.end(), 0);
        int trials = (m <= 160) ? 24 : 12;
        for (int t = 0; t < trials; ++t) {
            std::fill(alive.begin(), alive.end(), 1);
            for (int i = 0; i < m; ++i) deg[i] = (int)nadj[i].size();
            std::vector<int> sol;
            int rem = m;
            while (rem > 0) {
                int pick = -1;
                if (t == 0) {
                    // Pure min-degree
                    int bd = 1e9;
                    for (int i = 0; i < m; ++i) {
                        if (alive[i] && deg[i] < bd) { bd = deg[i]; pick = i; }
                    }
                } else {
                    // Pick randomly among top-few min-degree
                    int bd = 1e9;
                    std::vector<int> cands;
                    for (int i = 0; i < m; ++i) {
                        if (!alive[i]) continue;
                        if (deg[i] < bd) {
                            bd = deg[i];
                            cands.clear();
                            cands.push_back(i);
                        } else if (deg[i] <= bd + 1) {
                            cands.push_back(i);
                        }
                    }
                    pick = cands[rng() % cands.size()];
                }
                sol.push_back(pick);
                alive[pick] = 0;
                --rem;
                for (int w : nadj[pick]) {
                    if (alive[w]) {
                        alive[w] = 0;
                        --rem;
                        for (int z : nadj[w]) {
                            if (alive[z]) --deg[z];
                        }
                    }
                }
            }
            if (sol.size() > best_sol.size()) {
                best_sol = std::move(sol);
                if ((int)best_sol.size() > k_removed) break;
            }
        }
        return best_sol;
    }
};

struct SolverState {
    std::vector<uint16_t> cov;
    std::vector<Vec8> verts;
    std::vector<int32_t> pos_of; // maps idx -> position in verts (or -1)
    std::vector<uint32_t> tabu_until; // small flat array indexed by idx? 23 MB if uint32_t, or unordered_map
    std::unordered_map<int32_t, uint64_t> tabu;
    std::vector<Vec8> free_buf;
    SmallMIS mis;
    std::mt19937_64 rng;

    SolverState(uint64_t seed) : cov(N, 0), pos_of(N, -1), rng(seed) {
        verts.reserve(13000);
        free_buf.reserve(4096);
    }

    void clear() {
        std::fill(cov.begin(), cov.end(), 0);
        std::fill(pos_of.begin(), pos_of.end(), -1);
        verts.clear();
        tabu.clear();
    }

    inline bool can_add(int32_t idx) const {
        return cov[idx] == 0;
    }

    void add_vertex(const Vec8& v) {
        int32_t opts[D][3];
        fill_opts(v.c, opts);
        for (int i0 = 0; i0 < 3; ++i0) { int32_t b0 = opts[0][i0];
        for (int i1 = 0; i1 < 3; ++i1) { int32_t b1 = b0 + opts[1][i1];
        for (int i2 = 0; i2 < 3; ++i2) { int32_t b2 = b1 + opts[2][i2];
        for (int i3 = 0; i3 < 3; ++i3) { int32_t b3 = b2 + opts[3][i3];
        for (int i4 = 0; i4 < 3; ++i4) { int32_t b4 = b3 + opts[4][i4];
        for (int i5 = 0; i5 < 3; ++i5) { int32_t b5 = b4 + opts[5][i5];
        for (int i6 = 0; i6 < 3; ++i6) { int32_t b6 = b5 + opts[6][i6];
            cov[b6 + opts[7][0]] += 1;
            cov[b6 + opts[7][1]] += 1;
            cov[b6 + opts[7][2]] += 1;
        }}}}}}}
        cov[v.idx] |= IN_BIT;
        pos_of[v.idx] = (int32_t)verts.size();
        verts.push_back(v);
    }

    void rem_vertex_at(int pos, std::vector<Vec8>* newly_free = nullptr) {
        Vec8 v = verts[pos];
        int32_t opts[D][3];
        fill_opts(v.c, opts);
        cov[v.idx] &= CNT_MASK;
        for (int i0 = 0; i0 < 3; ++i0) { int32_t b0 = opts[0][i0];
        for (int i1 = 0; i1 < 3; ++i1) { int32_t b1 = b0 + opts[1][i1];
        for (int i2 = 0; i2 < 3; ++i2) { int32_t b2 = b1 + opts[2][i2];
        for (int i3 = 0; i3 < 3; ++i3) { int32_t b3 = b2 + opts[3][i3];
        for (int i4 = 0; i4 < 3; ++i4) { int32_t b4 = b3 + opts[4][i4];
        for (int i5 = 0; i5 < 3; ++i5) { int32_t b5 = b4 + opts[5][i5];
        for (int i6 = 0; i6 < 3; ++i6) { int32_t b6 = b5 + opts[6][i6];
            int32_t p0 = b6 + opts[7][0];
            if (--cov[p0] == 0 && newly_free) newly_free->push_back({decode(p0), p0});
            int32_t p1 = b6 + opts[7][1];
            if (--cov[p1] == 0 && newly_free) newly_free->push_back({decode(p1), p1});
            int32_t p2 = b6 + opts[7][2];
            if (--cov[p2] == 0 && newly_free) newly_free->push_back({decode(p2), p2});
        }}}}}}}
        pos_of[v.idx] = -1;
        int last = (int)verts.size() - 1;
        if (pos != last) {
            verts[pos] = verts[last];
            pos_of[verts[pos].idx] = pos;
        }
        verts.pop_back();
    }

    // Collect unique cov==1 vertices in N[v] WITHOUT modifying cov
    void collect_f1(const Vec8& v, std::vector<Vec8>& out) const {
        out.clear();
        int32_t opts[D][3];
        fill_opts(v.c, opts);
        for (int i0 = 0; i0 < 3; ++i0) { int32_t b0 = opts[0][i0];
        for (int i1 = 0; i1 < 3; ++i1) { int32_t b1 = b0 + opts[1][i1];
        for (int i2 = 0; i2 < 3; ++i2) { int32_t b2 = b1 + opts[2][i2];
        for (int i3 = 0; i3 < 3; ++i3) { int32_t b3 = b2 + opts[3][i3];
        for (int i4 = 0; i4 < 3; ++i4) { int32_t b4 = b3 + opts[4][i4];
        for (int i5 = 0; i5 < 3; ++i5) { int32_t b5 = b4 + opts[5][i5];
        for (int i6 = 0; i6 < 3; ++i6) { int32_t b6 = b5 + opts[6][i6];
            int32_t p0 = b6 + opts[7][0];
            if ((cov[p0] & CNT_MASK) == 1) out.push_back({decode(p0), p0});
            int32_t p1 = b6 + opts[7][1];
            if ((cov[p1] & CNT_MASK) == 1) out.push_back({decode(p1), p1});
            int32_t p2 = b6 + opts[7][2];
            if ((cov[p2] & CNT_MASK) == 1) out.push_back({decode(p2), p2});
        }}}}}}}
    }

    // Collect cov==2 vertices in N[u] ∩ N[w] WITHOUT modifying cov
    void collect_overlap_f2(const Vec8& u, const Vec8& w, std::vector<Vec8>& out) const {
        int32_t opts[D][3];
        int cnt[D];
        for (int j = 0; j < D; ++j) {
            int a = u.c[j], b = w.c[j];
            int d = LEE7[a][b];
            if (d >= 3) return;
            cnt[j] = 0;
            // values in {a-1,a,a+1} ∩ {b-1,b,b+1}
            uint8_t cand[3] = {PREV7[a], static_cast<uint8_t>(a), NEXT7[a]};
            for (int t = 0; t < 3; ++t) {
                if (ADJ7[cand[t]][b]) opts[j][cnt[j]++] = (int32_t)cand[t] * POW7[j];
            }
        }
        for (int i0 = 0; i0 < cnt[0]; ++i0) { int32_t b0 = opts[0][i0];
        for (int i1 = 0; i1 < cnt[1]; ++i1) { int32_t b1 = b0 + opts[1][i1];
        for (int i2 = 0; i2 < cnt[2]; ++i2) { int32_t b2 = b1 + opts[2][i2];
        for (int i3 = 0; i3 < cnt[3]; ++i3) { int32_t b3 = b2 + opts[3][i3];
        for (int i4 = 0; i4 < cnt[4]; ++i4) { int32_t b4 = b3 + opts[4][i4];
        for (int i5 = 0; i5 < cnt[5]; ++i5) { int32_t b5 = b4 + opts[5][i5];
        for (int i6 = 0; i6 < cnt[6]; ++i6) { int32_t b6 = b5 + opts[6][i6];
        for (int i7 = 0; i7 < cnt[7]; ++i7) {
            int32_t p = b6 + opts[7][i7];
            if ((cov[p] & CNT_MASK) == 2) out.push_back({decode(p), p});
        }}}}}}}}
    }

    int global_greedy_backfill(int start_idx = 0) {
        int added = 0;
        for (int32_t p = 0; p < N; ++p) {
            int32_t idx = (start_idx + p);
            if (idx >= N) idx -= N;
            if (cov[idx] == 0) {
                add_vertex({decode(idx), idx});
                ++added;
            }
        }
        return added;
    }

    int scan_free_count() const {
        int c = 0;
        for (int32_t p = 0; p < N; ++p) if (cov[p] == 0) ++c;
        return c;
    }

    // Load exact independent set from Vec8 list (deduping and skipping conflicts if soft)
    int load_set(const std::vector<Vec8>& pts, bool check_strict = true) {
        clear();
        int skipped = 0;
        for (const auto& v : pts) {
            if (cov[v.idx] == 0) {
                add_vertex(v);
            } else {
                if (check_strict) {
                    std::cerr << "ERROR: seed has conflict or duplicate at idx=" << v.idx << "\n";
                    std::exit(1);
                }
                ++skipped;
            }
        }
        return skipped;
    }

    // Exhaustive 1-to-2 and 2-to-3 diagnostic scan!
    struct ScanReport {
        int M = 0;
        int free0 = 0;
        int sum_f1 = 0;
        int max_f1 = 0;
        int improve_1_2 = 0;
        int close_pairs_d2 = 0;
        int improve_2_3 = 0;
    };

    ScanReport exact_scan(bool apply_improve = false) {
        ScanReport rep;
        rep.M = (int)verts.size();
        rep.free0 = scan_free_count();

        std::vector<std::vector<Vec8>> f1s(rep.M);
        for (int i = 0; i < rep.M; ++i) {
            collect_f1(verts[i], f1s[i]);
            int sz = (int)f1s[i].size();
            rep.sum_f1 += sz;
            if (sz > rep.max_f1) rep.max_f1 = sz;
            // Check 1-to-2
            for (int a = 0; a < sz; ++a) {
                for (int b = a + 1; b < sz; ++b) {
                    if (!adj8(f1s[i][a].c, f1s[i][b].c)) {
                        ++rep.improve_1_2;
                        if (apply_improve) {
                            Vec8 va = f1s[i][a], vb = f1s[i][b];
                            rem_vertex_at(i);
                            add_vertex(va);
                            add_vertex(vb);
                            return rep;
                        }
                        break;
                    }
                }
            }
        }

        // Spatial buckets by first 2 coordinates for fast d_inf <= 2 pair enumeration
        std::array<std::vector<int>, 49> bkt;
        for (int i = 0; i < rep.M; ++i) {
            bkt[verts[i].c[0] * 7 + verts[i].c[1]].push_back(i);
        }
        std::vector<Vec8> merged;
        merged.reserve(128);
        for (int i = 0; i < rep.M; ++i) {
            const auto& u = verts[i];
            // iterate (c0', c1') within lee7 <= 2
            for (int d0 = -2; d0 <= 2; ++d0) {
                int c0 = (u.c[0] + d0 + Q) % Q;
                for (int d1 = -2; d1 <= 2; ++d1) {
                    int c1 = (u.c[1] + d1 + Q) % Q;
                    for (int j : bkt[c0 * 7 + c1]) {
                        if (j <= i) continue;
                        if (linf8(u.c, verts[j].c) <= 2) {
                            ++rep.close_pairs_d2;
                            merged.clear();
                            for (const auto& x : f1s[i]) merged.push_back(x);
                            for (const auto& x : f1s[j]) merged.push_back(x);
                            collect_overlap_f2(u, verts[j], merged);
                            if ((int)merged.size() < 3) continue;
                            auto sol = mis.solve(merged, 2, rng, 10000);
                            if ((int)sol.size() >= 3) {
                                ++rep.improve_2_3;
                                if (apply_improve) {
                                    std::vector<Vec8> add_list;
                                    for (int id : sol) add_list.push_back(merged[id]);
                                    int hi = std::max(i, j), lo = std::min(i, j);
                                    rem_vertex_at(hi);
                                    rem_vertex_at(lo);
                                    for (const auto& x : add_list) if (cov[x.idx] == 0) add_vertex(x);
                                    return rep;
                                }
                            }
                        }
                    }
                }
            }
        }
        return rep;
    }

    // Build spatial adjacency index? For cluster release we just use cov[v]==2 probing or random scan!
    // Actually super fast: pick random u0 in verts, collect vertices w in verts within linf <= 2 of current cluster!
    // Because M = 12,143, scanning a random stride or spatial bucket takes microseconds.
};

struct SharedBest {
    std::mutex mtx;
    int best_M = 0;
    std::string best_path;
    std::string best_tag;
    std::vector<Vec8> best_verts;
    std::atomic<int> global_best_M{0};
    std::atomic<uint64_t> total_moves{0};
    std::atomic<uint64_t> total_improves{0};
    std::atomic<uint64_t> total_kicks{0};
};

// Spatial neighbor index (by coords 0,1,2 -> 343 buckets) for instant cluster selection
struct Bucket3 {
    std::array<std::vector<int32_t>, 343> b; // stores vertex idx
    void rebuild(const std::vector<Vec8>& verts) {
        for (auto& x : b) x.clear();
        for (const auto& v : verts) {
            int k = (v.c[0] * 7 + v.c[1]) * 7 + v.c[2];
            b[k].push_back(v.idx);
        }
    }
    void find_near(const std::array<uint8_t, D>& c, int max_dist, const std::vector<int32_t>& pos_of,
                   const std::vector<Vec8>& verts, std::vector<int>& out) const {
        out.clear();
        for (int d0 = -max_dist; d0 <= max_dist; ++d0) {
            int a0 = (c[0] + d0 + Q) % Q;
            for (int d1 = -max_dist; d1 <= max_dist; ++d1) {
                int a1 = (c[1] + d1 + Q) % Q;
                for (int d2 = -max_dist; d2 <= max_dist; ++d2) {
                    int a2 = (c[2] + d2 + Q) % Q;
                    for (int32_t idx : b[(a0 * 7 + a1) * 7 + a2]) {
                        int p = pos_of[idx];
                        if (p >= 0 && linf8(c, verts[p].c) <= max_dist) {
                            out.push_back(p);
                        }
                    }
                }
            }
        }
    }
};

static std::vector<Vec8> build_3x3686_seed(const std::vector<std::vector<uint8_t>>& d7,
                                           int perm_axis,
                                           const std::array<int, 3>& slices,
                                           const std::array<int, 3>& shift_dim,
                                           const std::array<int, 3>& shift_val,
                                           std::mt19937_64& rng,
                                           int drop_pct = 0) {
    std::vector<Vec8> seed;
    seed.reserve(3 * d7.size());
    for (int t = 0; t < 3; ++t) {
        int s = slices[t];
        for (const auto& p : d7) {
            if (drop_pct > 0 && (int)(rng() % 100) < drop_pct) continue;
            std::array<uint8_t, D> c{};
            int src = 0;
            for (int j = 0; j < D; ++j) {
                if (j == perm_axis) c[j] = (uint8_t)s;
                else c[j] = p[src++];
            }
            if (shift_dim[t] >= 0 && shift_dim[t] != perm_axis) {
                c[shift_dim[t]] = (uint8_t)((c[shift_dim[t]] + shift_val[t]) % Q);
            }
            seed.push_back({c, encode(c)});
        }
    }
    return seed;
}

static std::vector<Vec8> load_d8_vec(const std::string& path) {
    auto raw = load_coords(path);
    std::vector<Vec8> v;
    v.reserve(raw.size());
    for (const auto& r : raw) {
        if (r.size() != D) {
            std::cerr << "ERROR: expected dim 8 in " << path << "\n";
            std::exit(1);
        }
        std::array<uint8_t, D> c{};
        for (int j = 0; j < D; ++j) c[j] = r[j];
        v.push_back({c, encode(c)});
    }
    return v;
}

static void run_worker(int tid,
                       const std::string& tag,
                       const std::vector<Vec8>& init_seed,
                       bool soft_backfill,
                       int seconds,
                       int max_slack,
                       int mode, // 0=cluster_tabu, 1=heavy_lns, 2=plateau_11_plus_cluster, 3=slice_guided
                       SharedBest& shared) {
    auto t0 = std::chrono::steady_clock::now();
    auto deadline = t0 + std::chrono::seconds(seconds);

    uint64_t rng_seed = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)(tid + 1) * 0xBF58476D1CE4E5B9ULL)
                        ^ ((uint64_t)std::chrono::high_resolution_clock::now().time_since_epoch().count());
    SolverState st(rng_seed);

    int skipped = st.load_set(init_seed, !soft_backfill);
    if (soft_backfill) {
        int added = st.global_greedy_backfill((int)(st.rng() % N));
        std::lock_guard<std::mutex> lk(shared.mtx);
        std::cout << "[T" << tid << " " << tag << "] soft seed skipped=" << skipped
                  << " backfill_added=" << added << " start_M=" << st.verts.size() << std::endl;
    }

    int local_best_M = (int)st.verts.size();
    std::vector<Vec8> local_best = st.verts;
    {
        std::lock_guard<std::mutex> lk(shared.mtx);
        if (local_best_M > shared.best_M) {
            shared.best_M = local_best_M;
            shared.best_tag = tag;
            shared.best_verts = local_best;
            shared.global_best_M.store(local_best_M);
            save_coords(shared.best_path, local_best,
                        "d=8 M=" + std::to_string(local_best_M) + " seed=" + tag);
            std::cout << "*** NEW GLOBAL BEST M=" << local_best_M << " from " << tag << " ***" << std::endl;
        }
    }

    Bucket3 bkt;
    bkt.rebuild(st.verts);
    std::vector<int> near;
    std::vector<Vec8> removed;
    std::vector<Vec8> newly_free;
    std::vector<Vec8> added;
    near.reserve(256);
    removed.reserve(64);
    newly_free.reserve(512);
    added.reserve(64);

    uint64_t step = 0;
    uint64_t local_moves = 0;
    uint64_t local_improves = 0;
    uint64_t local_kicks = 0;
    uint64_t last_improve_step = 0;
    int rebuild_cnt = 0;

    // For fast plateau 1-1 swap
    std::vector<Vec8> f1_buf;
    f1_buf.reserve(64);

    while (std::chrono::steady_clock::now() < deadline) {
        ++step;
        if ((++rebuild_cnt & 63) == 0) {
            bkt.rebuild(st.verts);
        }

        // Occasional plateau 1-to-1 sweep in mode 2
        if (mode == 2 && (step & 1) == 0) {
            int p = (int)(st.rng() % st.verts.size());
            Vec8 u = st.verts[p];
            st.collect_f1(u, f1_buf);
            if (f1_buf.size() >= 2) {
                // Check immediate 1-to-2!
                bool imp = false;
                for (size_t a = 0; a < f1_buf.size() && !imp; ++a) {
                    for (size_t b = a + 1; b < f1_buf.size(); ++b) {
                        if (!adj8(f1_buf[a].c, f1_buf[b].c)) {
                            Vec8 va = f1_buf[a], vb = f1_buf[b];
                            st.rem_vertex_at(p);
                            st.add_vertex(va);
                            st.add_vertex(vb);
                            imp = true;
                            ++local_moves;
                            ++local_improves;
                            break;
                        }
                    }
                }
                if (!imp) {
                    // Random non-tabu plateau 1-to-1 move (pick v != u)
                    for (int tr = 0; tr < 4; ++tr) {
                        const auto& cand = f1_buf[st.rng() % f1_buf.size()];
                        if (cand.idx == u.idx) continue;
                        auto it = st.tabu.find(cand.idx);
                        if (it != st.tabu.end() && it->second > step) continue;
                        st.rem_vertex_at(p);
                        st.add_vertex(cand);
                        st.tabu[u.idx] = step + 25 + (st.rng() % 35);
                        ++local_moves;
                        break;
                    }
                }
            }
            if ((int)st.verts.size() > local_best_M) {
                local_best_M = (int)st.verts.size();
                local_best = st.verts;
                last_improve_step = step;
                std::lock_guard<std::mutex> lk(shared.mtx);
                if (local_best_M > shared.best_M) {
                    shared.best_M = local_best_M;
                    shared.best_tag = tag;
                    shared.best_verts = local_best;
                    shared.global_best_M.store(local_best_M);
                    save_coords(shared.best_path, local_best,
                                "d=8 M=" + std::to_string(local_best_M) + " seed=" + tag);
                    std::cout << "*** NEW GLOBAL BEST M=" << local_best_M
                              << " [T" << tid << " " << tag << " step=" << step << "] ***" << std::endl;
                }
            }
            continue;
        }

        // Choose cluster size k
        int k;
        int r = (int)(st.rng() % 100);
        if (mode == 1) {
            if (r < 40) k = 2 + (int)(st.rng() % 4);
            else if (r < 75) k = 6 + (int)(st.rng() % 8);
            else k = 14 + (int)(st.rng() % 16);
        } else if (mode == 3) {
            // Focus on dense/local clusters of k=2..6
            if (r < 55) k = 2 + (int)(st.rng() % 2);
            else if (r < 85) k = 4 + (int)(st.rng() % 3);
            else k = 7 + (int)(st.rng() % 6);
        } else {
            if (r < 45) k = 2;
            else if (r < 75) k = 3 + (int)(st.rng() % 2);
            else if (r < 93) k = 5 + (int)(st.rng() % 4);
            else k = 9 + (int)(st.rng() % 10);
        }

        // Pick anchor vertex in verts
        int anchor_pos = (int)(st.rng() % st.verts.size());
        Vec8 anchor = st.verts[anchor_pos];

        // Collect nearby vertices in verts
        int dist = (k <= 4) ? 2 : 3;
        bkt.find_near(anchor.c, dist, st.pos_of, st.verts, near);
        if (near.empty()) near.push_back(anchor_pos);

        // Select k unique vertex indices from near (preferring anchor + closest / random)
        std::vector<int32_t> chosen_idx;
        chosen_idx.reserve(k);
        chosen_idx.push_back(anchor.idx);
        if ((int)near.size() > 1) {
            // Sort by distance to anchor or shuffle with distance bias
            std::shuffle(near.begin(), near.end(), st.rng);
            for (int p : near) {
                if ((int)chosen_idx.size() >= k) break;
                int32_t id = st.verts[p].idx;
                if (id == anchor.idx) continue;
                chosen_idx.push_back(id);
            }
        }
        int k_rem = (int)chosen_idx.size();
        if (k_rem == 0) continue;

        // Remove chosen vertices, collecting exact newly freed set
        removed.clear();
        newly_free.clear();
        for (int32_t id : chosen_idx) {
            int p = st.pos_of[id];
            if (p < 0) continue;
            removed.push_back(st.verts[p]);
            st.rem_vertex_at(p, &newly_free);
        }
        k_rem = (int)removed.size();
        if (k_rem == 0) continue;

        // Deduplicate newly_free by idx (actually cov==0 can only happen ONCE per vertex during removals!)
        // Wait: because we only push when --cov[p] drops FROM 1 TO 0, every vertex in newly_free is STRICTLY UNIQUE!

        // Check if we have too many free vertices -> run fast MIS
        std::vector<int> sol;
        if ((int)newly_free.size() > 0) {
            int lim = (newly_free.size() <= 40) ? 50000 : ((newly_free.size() <= 64) ? 25000 : 10000);
            sol = st.mis.solve(newly_free, k_rem, st.rng, lim);
        }
        int gained = (int)sol.size();
        int delta = gained - k_rem;
        int cur_M = (int)st.verts.size();
        int new_M = cur_M + gained;

        bool accept = false;
        if (delta > 0) {
            accept = true;
            ++local_improves;
        } else if (delta == 0) {
            // Check if different from removed (avoid trivial no-op)
            int same = 0;
            for (int id : sol) {
                int32_t vidx = newly_free[id].idx;
                for (const auto& rv : removed) if (rv.idx == vidx) { ++same; break; }
            }
            if (same < k_rem) {
                // Accept plateau move unless heavily tabu
                int tabu_hits = 0;
                for (int id : sol) {
                    auto it = st.tabu.find(newly_free[id].idx);
                    if (it != st.tabu.end() && it->second > step) ++tabu_hits;
                }
                if (tabu_hits == 0 || (st.rng() % 8) == 0) {
                    accept = true;
                }
            }
        } else if (new_M >= local_best_M - max_slack) {
            // Controlled downhill accept to escape plateaus (only when delta == -1 or -2 and within slack!)
            int prob_denom = (delta == -1) ? 450 : 2500;
            if (mode == 1) prob_denom /= 3;
            if ((int)(st.rng() % prob_denom) == 0) {
                accept = true;
            }
        }

        if (accept) {
            for (int id : sol) {
                if (st.cov[newly_free[id].idx] == 0) {
                    st.add_vertex(newly_free[id]);
                }
            }
            // Note: add any remaining free vertices if greedy missed one (safety)
            if (gained == 0 || (int)newly_free.size() > 64) {
                for (const auto& fv : newly_free) {
                    if (st.cov[fv.idx] == 0) st.add_vertex(fv);
                }
            }
            for (const auto& rv : removed) {
                st.tabu[rv.idx] = step + 20 + (st.rng() % 40);
            }
            ++local_moves;
            // Prune tabu map occasionally
            if (st.tabu.size() > 40000) {
                for (auto it = st.tabu.begin(); it != st.tabu.end(); ) {
                    if (it->second <= step) it = st.tabu.erase(it);
                    else ++it;
                }
            }
            if ((int)st.verts.size() > local_best_M) {
                local_best_M = (int)st.verts.size();
                local_best = st.verts;
                last_improve_step = step;
                std::lock_guard<std::mutex> lk(shared.mtx);
                if (local_best_M > shared.best_M) {
                    shared.best_M = local_best_M;
                    shared.best_tag = tag;
                    shared.best_verts = local_best;
                    shared.global_best_M.store(local_best_M);
                    save_coords(shared.best_path, local_best,
                                "d=8 M=" + std::to_string(local_best_M) + " seed=" + tag);
                    std::cout << "*** NEW GLOBAL BEST M=" << local_best_M
                              << " [T" << tid << " " << tag << " step=" << step << "] ***" << std::endl;
                }
            }
        } else {
            // Revert: re-add removed vertices
            for (const auto& rv : removed) {
                st.add_vertex(rv);
            }
        }

        // If stuck far below local_best_M for too long, occasionally restart from local_best with a small kick
        if (st.verts.size() < (size_t)local_best_M && (step - last_improve_step) % 2500 == 0) {
            if ((int)st.verts.size() < local_best_M - 1 && (st.rng() % 2) == 0) {
                st.load_set(local_best, true);
                bkt.rebuild(st.verts);
                st.tabu.clear();
                // Do a random 3-vertex kick if desired
                ++local_kicks;
            }
        }
        // Periodic big kick if plateau-stalled for 8000 steps in non-strict modes
        if (max_slack >= 6 && step - last_improve_step > 15000 && (step % 15000) == 0) {
            st.load_set(local_best, true);
            int kick_k = 12 + (int)(st.rng() % 18);
            int ap = (int)(st.rng() % st.verts.size());
            bkt.rebuild(st.verts);
            bkt.find_near(st.verts[ap].c, 3, st.pos_of, st.verts, near);
            std::shuffle(near.begin(), near.end(), st.rng);
            std::vector<int32_t> kidx;
            for (int i = 0; i < (int)near.size() && (int)kidx.size() < kick_k; ++i) {
                kidx.push_back(st.verts[near[i]].idx);
            }
            for (int32_t id : kidx) {
                int p = st.pos_of[id];
                if (p >= 0) st.rem_vertex_at(p);
            }
            st.global_greedy_backfill((int)(st.rng() % N));
            bkt.rebuild(st.verts);
            ++local_kicks;
        }
    }

    shared.total_moves.fetch_add(local_moves);
    shared.total_improves.fetch_add(local_improves);
    shared.total_kicks.fetch_add(local_kicks);
    std::lock_guard<std::mutex> lk(shared.mtx);
    std::cout << "[T" << tid << " " << tag << "] done: steps=" << step
              << " accepted=" << local_moves << " improves=" << local_improves
              << " kicks=" << local_kicks << " final_M=" << st.verts.size()
              << " best_M=" << local_best_M << std::endl;
}

int main(int argc, char** argv) {
    init_tables();

    std::string cmd = (argc >= 2) ? argv[1] : "scan";
    std::string data_dir = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data";
    std::string out_dir = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w07";

    if (cmd == "scan") {
        std::vector<std::string> files = {
            "d8_WIT_STRIKE3_12111_coords.txt",
            "d8_venn_12119.txt",
            "d8_stage21_12143.txt"
        };
        SolverState st(42);
        std::vector<uint16_t> tmp(N, 0);
        for (const auto& f : files) {
            auto pts = load_d8_vec(data_dir + "/" + f);
            st.load_set(pts, true);
            auto t0 = std::chrono::steady_clock::now();
            auto rep = st.exact_scan(false);
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            int64_t bad = verify_exact(pts, tmp);
            std::cout << "SCAN " << f << ": M=" << rep.M
                      << " exact_bad=" << bad
                      << " free0=" << rep.free0
                      << " sum_f1=" << rep.sum_f1
                      << " avg_f1=" << std::fixed << std::setprecision(2) << (double)rep.sum_f1 / rep.M
                      << " max_f1=" << rep.max_f1
                      << " improve_1_2=" << rep.improve_1_2
                      << " close_pairs_d2=" << rep.close_pairs_d2
                      << " improve_2_3=" << rep.improve_2_3
                      << " time=" << sec << "s" << std::endl;
        }
        // Also test 3*3686 + backfill variants!
        auto d7 = load_coords(data_dir + "/seed_d7_3686.txt");
        std::mt19937_64 rng(20261220ULL);
        for (int cfg = 0; cfg < 4; ++cfg) {
            std::array<int, 3> slices = (cfg < 3) ? std::array<int,3>{0, 2, 4} : std::array<int,3>{0, 2, 5};
            std::array<int, 3> sdim = { -1, -1, -1 };
            std::array<int, 3> sval = { 0, 0, 0 };
            if (cfg == 1) { sdim = { -1, 1, 2 }; sval = { 0, 1, 1 }; }
            if (cfg == 2) { sdim = { -1, 1, 2 }; sval = { 0, 2, 4 }; }
            if (cfg == 3) { sdim = { -1, 6, 7 }; sval = { 0, 1, 2 }; }
            auto seed = build_3x3686_seed(d7, 0, slices, sdim, sval, rng, 0);
            int skipped = st.load_set(seed, false);
            int before = (int)st.verts.size();
            int added = st.global_greedy_backfill(0);
            std::cout << "SEED 3x3686 cfg=" << cfg << ": raw=" << seed.size()
                      << " skipped=" << skipped << " before_bf=" << before
                      << " bf_added=" << added << " total_M=" << st.verts.size() << std::endl;
        }
        return 0;
    }

    if (cmd == "run") {
        int seconds = (argc >= 3) ? std::stoi(argv[2]) : 60;
        std::string suite = (argc >= 4) ? argv[3] : "mixed";

        auto s12111 = load_d8_vec(data_dir + "/d8_WIT_STRIKE3_12111_coords.txt");
        auto s12119 = load_d8_vec(data_dir + "/d8_venn_12119.txt");
        auto s12143 = load_d8_vec(data_dir + "/d8_stage21_12143.txt");
        auto d7 = load_coords(data_dir + "/seed_d7_3686.txt");

        std::mt19937_64 mrng(123456789ULL);
        auto s3x3686_a = build_3x3686_seed(d7, 0, {0, 2, 4}, {-1, -1, -1}, {0, 0, 0}, mrng, 0);
        auto s3x3686_b = build_3x3686_seed(d7, 0, {0, 2, 4}, {-1, 1, 2}, {0, 1, 1}, mrng, 0);

        SharedBest shared;
        shared.best_path = out_dir + "/best_d8_live.txt";
        shared.best_M = 0;

        std::vector<std::thread> threads;
        if (suite == "from_seeds") {
            // Explicitly run from 33*367=12,111 and 3*3686+backfill!
            threads.emplace_back(run_worker, 0, "33x367_plateau", s12111, false, seconds, 2, 2, std::ref(shared));
            threads.emplace_back(run_worker, 1, "33x367_cluster", s12111, false, seconds, 3, 0, std::ref(shared));
            threads.emplace_back(run_worker, 2, "33x367_lns",     s12111, false, seconds, 10, 1, std::ref(shared));
            threads.emplace_back(run_worker, 3, "33x367_tight",   s12111, false, seconds, 1, 3, std::ref(shared));
            threads.emplace_back(run_worker, 4, "3x3686_unsh_bf", s3x3686_a, true, seconds, 40, 1, std::ref(shared));
            threads.emplace_back(run_worker, 5, "3x3686_shft_bf", s3x3686_b, true, seconds, 40, 1, std::ref(shared));
            threads.emplace_back(run_worker, 6, "12119_plateau",  s12119, false, seconds, 2, 2, std::ref(shared));
            threads.emplace_back(run_worker, 7, "12119_cluster",  s12119, false, seconds, 4, 0, std::ref(shared));
        } else if (suite == "push_12143") {
            // Push directly from 12,143 targeting >= 12,144!
            threads.emplace_back(run_worker, 0, "12143_plateau_s1", s12143, false, seconds, 1, 2, std::ref(shared));
            threads.emplace_back(run_worker, 1, "12143_plateau_s2", s12143, false, seconds, 2, 2, std::ref(shared));
            threads.emplace_back(run_worker, 2, "12143_tight_k26",  s12143, false, seconds, 1, 3, std::ref(shared));
            threads.emplace_back(run_worker, 3, "12143_tight_s2",   s12143, false, seconds, 2, 3, std::ref(shared));
            threads.emplace_back(run_worker, 4, "12143_cluster_s2", s12143, false, seconds, 2, 0, std::ref(shared));
            threads.emplace_back(run_worker, 5, "12143_cluster_s4", s12143, false, seconds, 4, 0, std::ref(shared));
            threads.emplace_back(run_worker, 6, "12143_lns_s8",     s12143, false, seconds, 8, 1, std::ref(shared));
            threads.emplace_back(run_worker, 7, "12143_lns_s16",    s12143, false, seconds, 16, 1, std::ref(shared));
        } else {
            // Mixed portfolio
            threads.emplace_back(run_worker, 0, "33x367_cluster",   s12111, false, seconds, 4, 0, std::ref(shared));
            threads.emplace_back(run_worker, 1, "33x367_lns",       s12111, false, seconds, 12, 1, std::ref(shared));
            threads.emplace_back(run_worker, 2, "3x3686_unsh_bf",   s3x3686_a, true, seconds, 60, 1, std::ref(shared));
            threads.emplace_back(run_worker, 3, "12119_plateau",    s12119, false, seconds, 2, 2, std::ref(shared));
            threads.emplace_back(run_worker, 4, "12143_plateau_s1", s12143, false, seconds, 1, 2, std::ref(shared));
            threads.emplace_back(run_worker, 5, "12143_tight_s2",   s12143, false, seconds, 2, 3, std::ref(shared));
            threads.emplace_back(run_worker, 6, "12143_cluster_s3", s12143, false, seconds, 3, 0, std::ref(shared));
            threads.emplace_back(run_worker, 7, "12143_lns_s10",    s12143, false, seconds, 10, 1, std::ref(shared));
        }

        for (auto& th : threads) th.join();

        std::vector<uint16_t> tmp(N, 0);
        int64_t bad = verify_exact(shared.best_verts, tmp);
        std::cout << "SUMMARY suite=" << suite << " best_M=" << shared.best_M
                  << " best_tag=" << shared.best_tag
                  << " exact_bad=" << bad
                  << " total_moves=" << shared.total_moves.load()
                  << " total_improves=" << shared.total_improves.load()
                  << " total_kicks=" << shared.total_kicks.load() << std::endl;
        return 0;
    }

    std::cerr << "Usage: d8_solver [scan|run seconds suite]\n";
    return 1;
}
