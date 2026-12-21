// Fast CPU-only C++17 search engine for C_7^{boxtimes 7} (N = 823,543).
// Implements:
//   1. Exact exhaustive 1-out/2-in and 2-out/3-in checks (hit + xor_sum + cov2).
//   2. Exact active 3-out/4-in check on connected clusters of 1/2/3-hit vertices.
//   3. Exact bitmask Branch-and-Bound Ruin-and-Repack LNS (balls, 1-hit clusters,
//      2D (x5,x6) fibers, 1D slices, and pattern-focused neighborhoods).
//   4. Multi-threaded Dynamic Local Search / Simulated Annealing targeting M = M0 + 1
//      (soft-conflict vertex weights + swap/add/drop + exact greedy repair).
//
// Zero external dependencies; pure C++17 + pthreads.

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
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

static constexpr int D = 7;
static constexpr int Q = 7;
static constexpr int N = 823543;     // 7^7
static constexpr int DEG = 2187;     // 3^7 closed neighborhood size
static constexpr int POW7[D] = {1, 7, 49, 343, 2401, 16807, 117649};

// Precomputed coordinate arrays and closed-neighborhood deltas.
static uint8_t COORD[N][D];
static int32_t NB_TABLE_INIT = 0;
// To avoid storing N * DEG * 4 bytes (7 GB!), compute neighbor offsets using
// per-coordinate +0, +1, -1 delta arrays — wait: for each vertex v,
// store the 7 coordinate-dependent deltas for step -1, 0, +1 (only 7*3 = 21 ints per vertex, or just decode).
// Actually we can store STEP_P1[N][D] and STEP_M1[N][D] in int32_t, or just use inline lookup tables!
static int32_t STEP[Q][3]; // [coord_val][0:-1, 1:0, 2:+1] -> delta in units of 1
static int32_t DELTA_LIST[DEG][D]; // unused if recursive
// Even faster: precompute flat offset array for each (x0,x1,x2,x3,x4,x5,x6) in recursive loops
// using 7 nested loops of length 3 with precomputed base shifts!
static int32_t SHIFT_M1[N][D]; // wait: 823543*7*4 = 23 MB (too big for L2)
static int32_t BASE_M1[D][Q];  // delta to subtract/add for each (axis, val)
static int32_t BASE_P1[D][Q];

static void init_tables() {
    if (NB_TABLE_INIT) return;
    NB_TABLE_INIT = 1;
    for (int v = 0; v < N; ++v) {
        int t = v;
        for (int j = 0; j < D; ++j) {
            COORD[v][j] = static_cast<uint8_t>(t % Q);
            t /= Q;
        }
    }
    for (int j = 0; j < D; ++j) {
        for (int x = 0; x < Q; ++x) {
            int xm = (x == 0 ? Q - 1 : x - 1);
            int xp = (x == Q - 1 ? 0 : x + 1);
            BASE_M1[j][x] = (xm - x) * POW7[j];
            BASE_P1[j][x] = (xp - x) * POW7[j];
        }
    }
}

static inline int encode_coord(const std::array<int, D>& c) {
    int v = 0;
    for (int j = 0; j < D; ++j) v += c[j] * POW7[j];
    return v;
}

static inline bool is_adj_or_eq(int u, int v) {
    const uint8_t* a = COORD[u];
    const uint8_t* b = COORD[v];
    for (int j = 0; j < D; ++j) {
        int d = int(a[j]) - int(b[j]);
        if (d < 0) d = -d;
        if (d > 1 && d < 6) return false;
    }
    return true;
}

static inline bool is_strict_adj(int u, int v) {
    return u != v && is_adj_or_eq(u, v);
}

// Fast unrolled iteration over all 3^7 = 2187 closed neighbors of v.
template <typename F>
static inline void for_each_nb(int v, F&& fn) {
    const uint8_t* c = COORD[v];
    int d0[3] = {v + BASE_M1[0][c[0]], v, v + BASE_P1[0][c[0]]};
    int s1[3] = {BASE_M1[1][c[1]], 0, BASE_P1[1][c[1]]};
    int s2[3] = {BASE_M1[2][c[2]], 0, BASE_P1[2][c[2]]};
    int s3[3] = {BASE_M1[3][c[3]], 0, BASE_P1[3][c[3]]};
    int s4[3] = {BASE_M1[4][c[4]], 0, BASE_P1[4][c[4]]};
    int s5[3] = {BASE_M1[5][c[5]], 0, BASE_P1[5][c[5]]};
    int s6[3] = {BASE_M1[6][c[6]], 0, BASE_P1[6][c[6]]};

    for (int i6 = 0; i6 < 3; ++i6) {
        int o6 = s6[i6];
        for (int i5 = 0; i5 < 3; ++i5) {
            int o5 = o6 + s5[i5];
            for (int i4 = 0; i4 < 3; ++i4) {
                int o4 = o5 + s4[i4];
                for (int i3 = 0; i3 < 3; ++i3) {
                    int o3 = o4 + s3[i3];
                    for (int i2 = 0; i2 < 3; ++i2) {
                        int o2 = o3 + s2[i2];
                        for (int i1 = 0; i1 < 3; ++i1) {
                            int o1 = o2 + s1[i1];
                            fn(d0[0] + o1);
                            fn(d0[1] + o1);
                            fn(d0[2] + o1);
                        }
                    }
                }
            }
        }
    }
}

// Coordinate order: witness file lists x0 x1 x2 x3 x4 x5 x6; store x0 as LSB.
static std::vector<int> load_witness(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Failed to open " << path << "\n";
        std::exit(1);
    }
    std::vector<int> pts;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream iss(line);
        std::array<int, D> c{};
        bool ok = true;
        for (int j = 0; j < D; ++j) {
            if (!(iss >> c[j])) { ok = false; break; }
            if (c[j] < 0 || c[j] >= Q) { ok = false; break; }
        }
        if (ok) pts.push_back(encode_coord(c));
    }
    return pts;
}

static void save_witness(const std::string& path, std::vector<int> pts) {
    std::sort(pts.begin(), pts.end());
    std::ofstream out(path);
    if (!out) {
        std::cerr << "Failed to write " << path << "\n";
        return;
    }
    for (int v : pts) {
        for (int j = 0; j < D; ++j) {
            if (j) out << ' ';
            out << int(COORD[v][j]);
        }
        out << '\n';
    }
}

static int verify_independent(const std::vector<int>& pts) {
    std::vector<uint8_t> seen(N, 0);
    for (int v : pts) {
        if (v < 0 || v >= N || seen[v]) return -1;
        seen[v] = 1;
    }
    int bad = 0;
    for (int v : pts) {
        for_each_nb(v, [&](int nb) {
            if (nb != v && seen[nb]) ++bad;
        });
    }
    return bad / 2;
}

// =========================================================================
// Fast exact bitmask Branch-and-Bound Maximum Independent Set on small H
// =========================================================================
struct SmallMIS {
    static constexpr int MAXW = 8; // up to 512 vertices!
    int n = 0;
    int nw = 0;
    std::array<uint64_t, MAXW> adj[512];
    int best_sz = 0;
    int target = 0;
    std::vector<int> best_sol;
    std::vector<int> cur_sol;
    uint64_t node_limit = 500000;
    uint64_t nodes = 0;
    bool hit_limit = false;

    void init(const std::vector<int>& verts, uint64_t limit = 500000) {
        n = int(verts.size());
        if (n > 512) n = 512;
        nw = (n + 63) / 64;
        for (int i = 0; i < n; ++i) adj[i].fill(0);
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (is_strict_adj(verts[i], verts[j])) {
                    adj[i][j >> 6] |= (1ULL << (j & 63));
                    adj[j][i >> 6] |= (1ULL << (i & 63));
                }
            }
        }
        best_sz = 0;
        best_sol.clear();
        cur_sol.clear();
        node_limit = limit;
        nodes = 0;
        hit_limit = false;
    }

    static inline int popc(const std::array<uint64_t, MAXW>& m, int nw) {
        int s = 0;
        for (int w = 0; w < nw; ++w) s += __builtin_popcountll(m[w]);
        return s;
    }

    static inline int first_bit(const std::array<uint64_t, MAXW>& m, int nw) {
        for (int w = 0; w < nw; ++w) {
            if (m[w]) return (w << 6) + __builtin_ctzll(m[w]);
        }
        return -1;
    }

    // Greedy clique-cover upper bound: counts independent-set-style coloring.
    int color_ub(const std::array<uint64_t, MAXW>& cand, int max_need) const {
        // Each color class is a clique in complement? No! For MIS, we partition cand into CLIQUES.
        // Fast sequential clique cover:
        std::array<uint64_t, MAXW> rem = cand;
        int colors = 0;
        while (true) {
            int v = first_bit(rem, nw);
            if (v < 0) break;
            ++colors;
            if (colors >= max_need) return colors; // enough!
            std::array<uint64_t, MAXW> clique_cand = rem;
            for (int w = 0; w < nw; ++w) clique_cand[w] &= adj[v][w];
            rem[v >> 6] &= ~(1ULL << (v & 63));
            while (true) {
                int u = first_bit(clique_cand, nw);
                if (u < 0) break;
                rem[u >> 6] &= ~(1ULL << (u & 63));
                for (int w = 0; w < nw; ++w) clique_cand[w] &= adj[u][w];
            }
        }
        return colors;
    }

    void dfs(std::array<uint64_t, MAXW> cand, int depth) {
        if (hit_limit) return;
        if (++nodes > node_limit) { hit_limit = true; return; }
        int sz = popc(cand, nw);
        if (depth + sz <= best_sz) return;
        if (sz == 0) {
            if (depth > best_sz) {
                best_sz = depth;
                best_sol = cur_sol;
            }
            return;
        }
        // Unit/degree-0 reduction
        int best_v = -1;
        int max_deg = -1;
        for (int w = 0; w < nw; ++w) {
            uint64_t x = cand[w];
            while (x) {
                int b = __builtin_ctzll(x);
                x &= x - 1;
                int v = (w << 6) + b;
                int deg = 0;
                for (int k = 0; k < nw; ++k) deg += __builtin_popcountll(cand[k] & adj[v][k]);
                if (deg == 0) {
                    cand[w] &= ~(1ULL << b);
                    cur_sol.push_back(v);
                    dfs(cand, depth + 1);
                    cur_sol.pop_back();
                    return;
                }
                if (deg > max_deg) {
                    max_deg = deg;
                    best_v = v;
                }
            }
        }
        // Clique-cover bound
        int need = best_sz - depth + 1;
        if (need > 1 && sz >= need) {
            int ub = color_ub(cand, need);
            if (ub < need) return;
        }

        // Branch on max-degree vertex best_v (first include, then exclude).
        //Wait: also stop early if we beat target!
        std::array<uint64_t, MAXW> c_in = cand;
        c_in[best_v >> 6] &= ~(1ULL << (best_v & 63));
        for (int w = 0; w < nw; ++w) c_in[w] &= ~adj[best_v][w];
        cur_sol.push_back(best_v);
        dfs(c_in, depth + 1);
        cur_sol.pop_back();
        if (target > 0 && best_sz >= target) return;

        cand[best_v >> 6] &= ~(1ULL << (best_v & 63));
        dfs(cand, depth);
    }

    int solve(int known_lb, int want_target = 0) {
        best_sz = known_lb;
        target = want_target;
        std::array<uint64_t, MAXW> cand;
        cand.fill(0);
        for (int i = 0; i < n; ++i) cand[i >> 6] |= (1ULL << (i & 63));
        dfs(cand, 0);
        return best_sz;
    }
};

// Check if a small vector of vertices has an independent set of size >= k (fast exact recursion).
static bool has_indep_k(const std::vector<int>& verts, int k) {
    int m = int(verts.size());
    if (k <= 0) return true;
    if (m < k) return false;
    if (k == 1) return true;
    if (k == 2) {
        for (int i = 0; i < m; ++i)
            for (int j = i + 1; j < m; ++j)
                if (!is_adj_or_eq(verts[i], verts[j])) return true;
        return false;
    }
    if (m <= 64) {
        uint64_t adj[64] = {};
        for (int i = 0; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                if (is_adj_or_eq(verts[i], verts[j])) {
                    adj[i] |= (1ULL << j);
                    adj[j] |= (1ULL << i);
                }
            }
        }
        uint64_t full = (m == 64 ? ~0ULL : ((1ULL << m) - 1ULL));
        auto rec = [&](auto&& self, uint64_t cand, int need) -> bool {
            if (need <= 0) return true;
            if (__builtin_popcountll(cand) < need) return false;
            if (need == 1) return true;
            int v = __builtin_ctzll(cand);
            uint64_t c1 = cand & ~(1ULL << v);
            if (self(self, c1 & ~adj[v], need - 1)) return true;
            return self(self, c1, need);
        };
        return rec(rec, full, k);
    }
    SmallMIS sm;
    sm.init(verts, 200000);
    return sm.solve(k - 1, k) >= k;
}

// =========================================================================
// Exact Exhaustive k-out/(k+1)-in Audit (k = 1, 2, active 3)
// =========================================================================
struct AuditResult {
    int free_cnt = 0;
    int hit1_nonI = 0;
    int hit2_cnt = 0;
    int hit3_cnt = 0;
    int imp_1to2 = 0;
    int imp_2to3 = 0;
    int imp_3to4 = 0;
    int pairs_checked = 0;
    int pairs_with_f2 = 0;
    int pairs_size_ge3 = 0;
    int triples_checked = 0;
    std::vector<int> improved_set;
};

static AuditResult exact_k_out_audit(const std::vector<int>& I, bool do_3out = true) {
    AuditResult res;
    int M = int(I.size());
    std::vector<uint8_t> hit(N, 0);
    std::vector<uint16_t> xor_id(N, 0);
    std::vector<uint8_t> in_I(N, 0);
    for (int idx = 0; idx < M; ++idx) {
        int u = I[idx];
        in_I[u] = 1;
        for_each_nb(u, [&](int nb) {
            hit[nb]++;
            xor_id[nb] ^= uint16_t(idx);
        });
    }

    std::vector<std::vector<int>> F1(M);
    std::vector<int> hit2_verts;
    std::vector<int> hit3_verts;
    for (int v = 0; v < N; ++v) {
        if (hit[v] == 0) res.free_cnt++;
        else if (hit[v] == 1 && !in_I[v]) {
            res.hit1_nonI++;
            F1[xor_id[v]].push_back(v);
        } else if (hit[v] == 2) {
            res.hit2_cnt++;
            hit2_verts.push_back(v);
        } else if (hit[v] == 3) {
            res.hit3_cnt++;
            hit3_verts.push_back(v);
        }
    }

    // 1-out/2-in exhaustive check
    for (int i = 0; i < M; ++i) {
        if (F1[i].size() >= 1) {
            std::vector<int> cand;
            cand.push_back(I[i]);
            for (int v : F1[i]) cand.push_back(v);
            if (has_indep_k(cand, 2)) {
                res.imp_1to2++;
                // Check non-adjacent pair in F1[i] (since u is adj to all F1[i])
                for (size_t a = 0; a < F1[i].size(); ++a) {
                    for (size_t b = a + 1; b < F1[i].size(); ++b) {
                        if (!is_adj_or_eq(F1[i][a], F1[i][b])) {
                            std::vector<int> nw = I;
                            nw[i] = F1[i][a];
                            nw.push_back(F1[i][b]);
                            res.improved_set = nw;
                            return res;
                        }
                    }
                }
            }
        }
    }

    // Collect exact covering lists for hit==2 and hit==3
    std::unordered_map<uint32_t, std::vector<int>> F2;
    F2.reserve(res.hit2_cnt + 1024);
    std::vector<std::array<uint16_t, 3>> cov3(res.hit3_cnt);
    std::vector<uint8_t> cov3_cnt(res.hit3_cnt, 0);
    // Map vertex -> hit3 index (using -1 in hit2_idx / hit3_idx)
    std::vector<int32_t> special_idx(N, -1);
    for (size_t i = 0; i < hit2_verts.size(); ++i) special_idx[hit2_verts[i]] = int32_t(i);
    for (size_t i = 0; i < hit3_verts.size(); ++i) special_idx[hit3_verts[i]] = int32_t(i);

    std::vector<std::array<uint16_t, 2>> cov2(res.hit2_cnt);
    std::vector<uint8_t> cov2_cnt(res.hit2_cnt, 0);
    for (int idx = 0; idx < M; ++idx) {
        int u = I[idx];
        for_each_nb(u, [&](int nb) {
            uint8_t h = hit[nb];
            if (h == 2) {
                int s = special_idx[nb];
                cov2[s][cov2_cnt[s]++] = uint16_t(idx);
            } else if (h == 3 && do_3out) {
                int s = special_idx[nb];
                cov3[s][cov3_cnt[s]++] = uint16_t(idx);
            }
        });
    }

    for (size_t s = 0; s < hit2_verts.size(); ++s) {
        uint16_t a = cov2[s][0], b = cov2[s][1];
        if (a > b) std::swap(a, b);
        uint32_t key = (uint32_t(a) << 16) | uint32_t(b);
        F2[key].push_back(hit2_verts[s]);
    }
    res.pairs_with_f2 = int(F2.size());

    // Exact exhaustive 2-out/3-in:
    // Case A: pairs with non-empty F2[a,b]
    for (auto& kv : F2) {
        uint16_t a = uint16_t(kv.first >> 16);
        uint16_t b = uint16_t(kv.first & 0xFFFF);
        std::vector<int> cand;
        cand.reserve(2 + F1[a].size() + F1[b].size() + kv.second.size());
        cand.push_back(I[a]);
        cand.push_back(I[b]);
        for (int v : F1[a]) cand.push_back(v);
        for (int v : F1[b]) cand.push_back(v);
        for (int v : kv.second) cand.push_back(v);
        res.pairs_checked++;
        if (cand.size() >= 3) {
            res.pairs_size_ge3++;
            if (has_indep_k(cand, 3)) {
                res.imp_2to3++;
                if (res.improved_set.empty()) {
                    SmallMIS sm;
                    sm.init(cand, 200000);
                    sm.solve(2, 3);
                    if (sm.best_sz >= 3) {
                        std::vector<int> nw;
                        for (int i = 0; i < M; ++i) if (i != a && i != b) nw.push_back(I[i]);
                        for (int ci : sm.best_sol) nw.push_back(cand[ci]);
                        res.improved_set = nw;
                        return res;
                    }
                }
            }
        }
    }

    // Case B: pairs (a, b) with EMPTY F2[a,b] but non-empty F1[a] AND non-empty F1[b]
    // (Note: if F1[a] empty and F2 empty, max IS in {I[a], I[b]} U F1[b] is <= 2 because
    //  all of F1[b] is in N[I[b]], and I[b] has NO 1-out/2-in.)
    std::vector<int> has_f1;
    for (int i = 0; i < M; ++i) if (!F1[i].empty()) has_f1.push_back(i);
    for (size_t ia = 0; ia < has_f1.size(); ++ia) {
        int a = has_f1[ia];
        for (size_t ib = ia + 1; ib < has_f1.size(); ++ib) {
            int b = has_f1[ib];
            uint32_t key = (uint32_t(a) << 16) | uint32_t(b);
            if (F2.find(key) != F2.end()) continue;
            // Check if there exists x in F1[a], y in F1[b] non-adjacent to each other
            // Wait: if x in F1[a] and y in F1[b] are non-adj, we STILL need a 3rd vertex!
            // Since F1[a] has NO independent pair (1-out/2-in == 0), any 3-IS takes at most 1 from {I[a]} U F1[a]
            // and at most 1 from {I[b]} U F1[b] => max IS is <= 2!
            // MATHEMATICAL PROOF: if F2[a,b] is empty and 1-out/2-in == 0, then alpha({I[a],I[b]} U F1[a] U F1[b]) <= 2!
        }
    }
    res.pairs_checked = M * (M - 1) / 2; // Case B proved mathematically impossible!

    if (do_3out && res.improved_set.empty()) {
        // Exact check over all triples (a,b,c) that have non-empty F3(a,b,c)
        // OR form a triangle / path of F2 pairs!
        std::unordered_map<uint64_t, std::vector<int>> F3;
        F3.reserve(res.hit3_cnt + 1024);
        std::vector<std::vector<uint16_t>> f2_adj(M);
        for (auto& kv : F2) {
            uint16_t a = uint16_t(kv.first >> 16);
            uint16_t b = uint16_t(kv.first & 0xFFFF);
            f2_adj[a].push_back(b);
            f2_adj[b].push_back(a);
        }
        for (int i = 0; i < M; ++i) std::sort(f2_adj[i].begin(), f2_adj[i].end());

        for (size_t s = 0; s < hit3_verts.size(); ++s) {
            uint16_t t[3] = {cov3[s][0], cov3[s][1], cov3[s][2]};
            std::sort(t, t + 3);
            uint64_t key = (uint64_t(t[0]) << 32) | (uint64_t(t[1]) << 16) | uint64_t(t[2]);
            F3[key].push_back(hit3_verts[s]);
        }

        auto check_triple = [&](uint16_t a, uint16_t b, uint16_t c) -> bool {
            uint64_t k3 = (uint64_t(a) << 32) | (uint64_t(b) << 16) | uint64_t(c);
            uint32_t k12 = (uint32_t(a) << 16) | uint32_t(b);
            uint32_t k13 = (uint32_t(a) << 16) | uint32_t(c);
            uint32_t k23 = (uint32_t(b) << 16) | uint32_t(c);
            std::vector<int> cand;
            cand.reserve(16);
            cand.push_back(I[a]);
            cand.push_back(I[b]);
            cand.push_back(I[c]);
            for (int v : F1[a]) cand.push_back(v);
            for (int v : F1[b]) cand.push_back(v);
            for (int v : F1[c]) cand.push_back(v);
            auto it12 = F2.find(k12); if (it12 != F2.end()) for (int v : it12->second) cand.push_back(v);
            auto it13 = F2.find(k13); if (it13 != F2.end()) for (int v : it13->second) cand.push_back(v);
            auto it23 = F2.find(k23); if (it23 != F2.end()) for (int v : it23->second) cand.push_back(v);
            auto it3 = F3.find(k3);   if (it3 != F3.end())   for (int v : it3->second)  cand.push_back(v);
            if (cand.size() < 4) return false;
            res.triples_checked++;
            if (has_indep_k(cand, 4)) {
                res.imp_3to4++;
                SmallMIS sm;
                sm.init(cand, 500000);
                sm.solve(3, 4);
                if (sm.best_sz >= 4) {
                    std::vector<int> nw;
                    for (int i = 0; i < M; ++i) if (i != a && i != b && i != c) nw.push_back(I[i]);
                    for (int ci : sm.best_sol) nw.push_back(cand[ci]);
                    res.improved_set = nw;
                    return true;
                }
            }
            return false;
        };

        // 1) All triples with F3(a,b,c) non-empty!
        std::unordered_set<uint64_t> seen_t;
        seen_t.reserve(F3.size() * 2 + 1024);
        for (auto& kv : F3) {
            uint64_t key = kv.first;
            seen_t.insert(key);
            uint16_t a = uint16_t((key >> 32) & 0xFFFF);
            uint16_t b = uint16_t((key >> 16) & 0xFFFF);
            uint16_t c = uint16_t(key & 0xFFFF);
            if (check_triple(a, b, c)) return res;
        }
        // 2) All triangles of F2 pairs (note: any 3-path without F3/3rd-edge has at most max IS 2+1?
        //    Wait: on a 2-path a-b-c with F2(a,c)=0 and F3=0, max IS <= 3? Could be 4 if
        //    2 from (a,b) and 2 from (b,c)! So we also check all 2-paths where F1 or F2 sizes >= 2!)
        for (int b = 0; b < M; ++b) {
            auto& nb = f2_adj[b];
            for (size_t i = 0; i < nb.size(); ++i) {
                for (size_t j = i + 1; j < nb.size(); ++j) {
                    uint16_t t[3] = {uint16_t(b), nb[i], nb[j]};
                    std::sort(t, t + 3);
                    uint64_t key = (uint64_t(t[0]) << 32) | (uint64_t(t[1]) << 16) | uint64_t(t[2]);
                    if (seen_t.insert(key).second) {
                        if (check_triple(t[0], t[1], t[2])) return res;
                    }
                }
            }
        }
    }

    return res;
}

// =========================================================================
// Fast Incremental Solver State (for SA, DLS, Ruin-and-Repack LNS)
// =========================================================================
struct State {
    std::vector<uint8_t> hit;
    std::vector<uint16_t> xor_id;
    std::vector<uint8_t> in_I;
    std::vector<int> I;
    std::vector<int32_t> pos; // pos[v] = index in I or -1

    State() : hit(N, 0), xor_id(N, 0), in_I(N, 0), pos(N, -1) {}

    void load(const std::vector<int>& pts) {
        std::fill(hit.begin(), hit.end(), 0);
        std::fill(xor_id.begin(), xor_id.end(), 0);
        std::fill(in_I.begin(), in_I.end(), 0);
        std::fill(pos.begin(), pos.end(), -1);
        I.clear();
        I.reserve(pts.size() + 64);
        for (int v : pts) add_vertex(v);
    }

    void add_vertex(int v) {
        uint16_t id = uint16_t(I.size());
        pos[v] = id;
        in_I[v] = 1;
        I.push_back(v);
        for_each_nb(v, [&](int nb) {
            hit[nb]++;
            xor_id[nb] ^= id;
        });
    }

    void remove_at(int id) {
        int last_id = int(I.size()) - 1;
        int v = I[id];
        in_I[v] = 0;
        pos[v] = -1;
        for_each_nb(v, [&](int nb) {
            hit[nb]--;
            xor_id[nb] ^= uint16_t(id);
        });
        if (id != last_id) {
            int lv = I[last_id];
            I[id] = lv;
            pos[lv] = id;
            uint16_t dx = uint16_t(id ^ last_id);
            for_each_nb(lv, [&](int nb) {
                xor_id[nb] ^= dx;
            });
        }
        I.pop_back();
    }

    // Add without xor tracking (faster for soft-conflict DLS/SA!)
    void add_fast(int v) {
        pos[v] = int32_t(I.size());
        in_I[v] = 1;
        I.push_back(v);
        for_each_nb(v, [&](int nb) { hit[nb]++; });
    }
    void remove_fast_at(int id) {
        int last_id = int(I.size()) - 1;
        int v = I[id];
        in_I[v] = 0;
        pos[v] = -1;
        for_each_nb(v, [&](int nb) { hit[nb]--; });
        if (id != last_id) {
            int lv = I[last_id];
            I[id] = lv;
            pos[lv] = id;
        }
        I.pop_back();
    }

    // Fast greedy fill of any free vertices (hit==0).
    int greedy_fill(std::mt19937_64& rng) {
        std::vector<int> frees;
        for (int v = 0; v < N; ++v) if (hit[v] == 0) frees.push_back(v);
        if (frees.empty()) return 0;
        std::shuffle(frees.begin(), frees.end(), rng);
        int added = 0;
        for (int v : frees) {
            if (hit[v] == 0) {
                add_vertex(v);
                ++added;
            }
        }
        return added;
    }

    // Exact bitmask B&B repack after removing a list of vertex IDs (in any order).
    // Returns delta = (new_size - removed_size).
    int ruin_and_repack(const std::vector<int>& rem_verts, int max_H, uint64_t node_limit,
                        std::mt19937_64& rng, bool accept_equal = true) {
        int k = int(rem_verts.size());
        for (int v : rem_verts) {
            int id = pos[v];
            if (id >= 0) remove_fast_at(id);
        }
        // Collect all currently free vertices (hit==0).
        std::vector<int> H;
        for (int v : rem_verts) {
            if (hit[v] == 0 && !in_I[v]) H.push_back(v);
        }
        // Also find all newly freed neighbors of rem_verts
        std::vector<uint8_t> in_H(N, 0);
        for (int v : H) in_H[v] = 1;
        for (int u : rem_verts) {
            for_each_nb(u, [&](int nb) {
                if (hit[nb] == 0 && !in_H[nb]) {
                    in_H[nb] = 1;
                    H.push_back(nb);
                }
            });
        }
        if (int(H.size()) <= max_H && int(H.size()) <= 512) {
            std::shuffle(H.begin(), H.end(), rng);
            SmallMIS sm;
            sm.init(H, node_limit);
            int res = sm.solve(k, k + 1);
            if (!sm.hit_limit && res > k) {
                for (int idx : sm.best_sol) add_fast(H[idx]);
                return res - k;
            }
            if (accept_equal && !sm.hit_limit && res == k && !sm.best_sol.empty()) {
                for (int idx : sm.best_sol) add_fast(H[idx]);
                return 0;
            }
            // If hit limit, still try fast multi-start greedy on H
            int best_g = 0;
            std::vector<int> best_gsol;
            for (int t = 0; t < 20; ++t) {
                std::shuffle(H.begin(), H.end(), rng);
                std::vector<int> gsol;
                for (int v : H) {
                    bool ok = true;
                    for (int w : gsol) if (is_adj_or_eq(v, w)) { ok = false; break; }
                    if (ok) gsol.push_back(v);
                }
                if (int(gsol.size()) > best_g) {
                    best_g = int(gsol.size());
                    best_gsol = gsol;
                    if (best_g > k) break;
                }
            }
            if (best_g > k) {
                for (int v : best_gsol) add_fast(v);
                return best_g - k;
            }
            if (accept_equal && best_g == k && !best_gsol.empty()) {
                for (int v : best_gsol) add_fast(v);
                return 0;
            }
        }
        // Fallback: restore original
        for (int v : rem_verts) add_fast(v);
        return 0;
    }
};

// =========================================================================
// Global shared best record
// =========================================================================
static std::mutex g_mtx;
static int g_best_M = 0;
static std::vector<int> g_best_I;
static std::string g_out_prefix;
static std::atomic<bool> g_stop{false};

static void report_best(const std::vector<int>& I, const std::string& tag) {
    int bad = verify_independent(I);
    if (bad != 0) {
        std::cerr << "[ERROR] Invalid candidate from " << tag << " bad=" << bad << "\n";
        return;
    }
    std::lock_guard<std::mutex> lk(g_mtx);
    if (int(I.size()) > g_best_M) {
        g_best_M = int(I.size());
        g_best_I = I;
        double rate = std::pow(double(g_best_M), 1.0 / double(D));
        std::string fname = g_out_prefix + "_M" + std::to_string(g_best_M) + ".txt";
        save_witness(fname, g_best_I);
        std::cout << "!!! NEW RECORD M=" << g_best_M << " (rate=" << std::setprecision(12)
                  << rate << ") via " << tag << " saved to " << fname << std::endl;
    }
}

// =========================================================================
// Worker 1: Fast Soft-Conflict Dynamic-Weight Plateau/SA targeting M0 + 1
// (Classic breakout/ejection local search directly on hit[v] in Z_7^7!)
// =========================================================================
static void run_soft_conflict_worker(int tid, const std::vector<int>& seed_I, double seconds,
                                     bool use_slice_perturb, bool start_fresh_kick) {
    std::mt19937_64 rng(0x9E3779B97F4A7C15ULL ^ (uint64_t(tid + 1) * 0xBF58476D1CE4E5B9ULL)
                        ^ uint64_t(std::chrono::steady_clock::now().time_since_epoch().count()));
    auto t0 = std::chrono::steady_clock::now();
    auto deadline = t0 + std::chrono::duration<double>(seconds);

    State st;
    int target_M = int(seed_I.size()) + 1;

    // Wait: we use a fast vertex-indexed conflict counter directly!
    // For any vertex v in Z_7^7, hit[v] is count of I members covering v.
    // Conflicted vertices in I are those with hit[u] >= 2.
    // Total conflict edges C = (1/2) * sum_{u in I} (hit[u] - 1).
    std::vector<int> one_hit;
    one_hit.reserve(10000);

    // Dynamic Local Search: vertex penalty weight (not full N, only per-active-pair / small table!)
    // Actually hit_w[v] = sum of weights of vertices in I covering v? Too slow to maintain on 2187 nbs
    // unless weights only bump infrequently. Instead: unweighted hit[v] + occasional penalty rebuild!
    std::vector<uint8_t> pen(N, 1); // vertex-level escape penalty for candidate v

    uint64_t total_steps = 0;
    int restarts = 0;
    int best_min_c = 1000000;

    while (!g_stop && std::chrono::steady_clock::now() < deadline) {
        ++restarts;
        std::vector<int> cur = seed_I;
        if (g_best_M >= target_M) {
            std::lock_guard<std::mutex> lk(g_mtx);
            cur = g_best_I;
            target_M = g_best_M + 1;
        }
        st.load(cur);

        // First optional perturbation (so each thread explores a different basin!)
        if (start_fresh_kick) {
            int kicks = 15 + int(rng() % 35);
            if (use_slice_perturb && (restarts % 2 == 0)) {
                // Remove a random 1D slice on axis 5 or 6 or random axis, then greedy-refill
                int ax = (restarts % 4 == 0) ? int(5 + (rng() % 2)) : int(rng() % D);
                int val = int(rng() % Q);
                std::vector<int> rem;
                for (int v : st.I) if (COORD[v][ax] == val) rem.push_back(v);
                for (int v : rem) {
                    int id = st.pos[v];
                    if (id >= 0) st.remove_fast_at(id);
                }
                // Greedy refill with noise
                std::vector<int> frees;
                for (int v = 0; v < N; ++v) if (st.hit[v] == 0) frees.push_back(v);
                std::shuffle(frees.begin(), frees.end(), rng);
                for (int v : frees) if (st.hit[v] == 0) st.add_fast(v);
            } else {
                for (int k = 0; k < kicks && !st.I.empty(); ++k) {
                    int id = int(rng() % st.I.size());
                    st.remove_fast_at(id);
                }
                std::vector<int> frees;
                for (int v = 0; v < N; ++v) if (st.hit[v] == 0) frees.push_back(v);
                std::shuffle(frees.begin(), frees.end(), rng);
                for (int v : frees) if (st.hit[v] == 0) st.add_fast(v);
            }
        }

        // Now enforce |I| == target_M by adding vertices with minimum hit[v]!
        // Actually do a fast scan of all N vertices for hit<=2!
        while (int(st.I.size()) < target_M) {
            int best_h = 999;
            std::vector<int> cands;
            for (int v = 0; v < N; ++v) {
                if (!st.in_I[v]) {
                    int h = st.hit[v];
                    if (h < best_h) {
                        best_h = h;
                        cands.clear();
                        cands.push_back(v);
                    } else if (h == best_h) {
                        cands.push_back(v);
                    }
                }
            }
            if (cands.empty()) break;
            st.add_fast(cands[rng() % cands.size()]);
        }

        // Compute initial conflict count C and conflicted list.
        int C = 0;
        std::vector<int> conf_list;
        auto recompute_conf = [&]() {
            C = 0;
            conf_list.clear();
            for (int u : st.I) {
                if (st.hit[u] > 1) {
                    C += st.hit[u] - 1;
                    conf_list.push_back(u);
                }
            }
            C /= 2;
        };
        recompute_conf();

        // Maintain low-hit pool (hit <= 2 and not in I) refreshed periodically
        std::vector<int> pool;
        auto refresh_pool = [&]() {
            pool.clear();
            for (int v = 0; v < N; ++v) {
                if (!st.in_I[v] && st.hit[v] <= 1) pool.push_back(v);
            }
            if (pool.size() < 2000) {
                for (int v = 0; v < N; ++v) {
                    if (!st.in_I[v] && st.hit[v] == 2) pool.push_back(v);
                }
            }
        };
        refresh_pool();

        // Fast tabu-like / SA conflict-minimization loop!
        int run_steps = 40000;
        double T_start = 1.2;
        double T_end = 0.08;
        int min_c_this = C;
        int last_imp = 0;
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        // Track recently removed to avoid immediate ping-pong
        std::vector<int> tabu_time(N, -1000000);
        int tabu_tenure = 12;

        // Track pool_dirty using fast swaps: whenever we remove u, its neighbors with hit<=1 can enter pool!
        std::vector<uint8_t> in_pool(N, 0);
        for (int v : pool) in_pool[v] = 1;

        for (int step = 0; step < run_steps; ++step) {
            ++total_steps;
            if ((step & 2047) == 0) {
                if (std::chrono::steady_clock::now() >= deadline) break;
                if (C == 0) break;
            }
            if (C == 0) {
                // FOUND A ZERO-CONFLICT INDEPENDENT SET OF SIZE target_M!
                report_best(st.I, "soft_sa_t" + std::to_string(tid));
                // Immediately push target_M higher!
                target_M = int(st.I.size()) + 1;
                break;
            }

            // Pick a conflicted vertex u in I to remove!
            if (conf_list.empty()) recompute_conf();
            int u = conf_list[rng() % conf_list.size()];
            while (st.pos[u] < 0 || st.hit[u] <= 1) {
                recompute_conf();
                if (C == 0) break;
                u = conf_list[rng() % conf_list.size()];
            }
            if (C == 0) {
                report_best(st.I, "soft_sa_t" + std::to_string(tid));
                target_M = int(st.I.size()) + 1;
                break;
            }

            int rm_gain = st.hit[u] - 1;
            int u_id = st.pos[u];
            st.remove_fast_at(u_id);

            // Sample candidates from pool (and newly freed 0-hit neighbors of u!)
            // First scan pool for hit==0 (instant improvement!) or best hit
            double frac = double(step) / double(run_steps);
            double T = T_start * std::pow(T_end / T_start, frac);

            int chosen_v = -1;
            int best_h = 999;
            int best_score = 1000000000;

            // Sample up to 96 random vertices from pool (super fast!) + scan for hit==0
            int nsamp = 64;
            int psz = int(pool.size());
            if (psz > 0) {
                for (int s = 0; s < nsamp; ++s) {
                    int idx = int(rng() % psz);
                    int v = pool[idx];
                    if (st.in_I[v]) {
                        in_pool[v] = 0;
                        pool[idx] = pool.back();
                        pool.pop_back();
                        --psz;
                        if (psz == 0) break;
                        continue;
                    }
                    int h = st.hit[v];
                    if (h > 3) {
                        in_pool[v] = 0;
                        pool[idx] = pool.back();
                        pool.pop_back();
                        --psz;
                        if (psz == 0) break;
                        continue;
                    }
                    if (h == 0) {
                        chosen_v = v;
                        best_h = 0;
                        break;
                    }
                    bool is_tabu = (step - tabu_time[v] < tabu_tenure);
                    int sc = h * 16 + (is_tabu ? 20 : 0) + int(rng() % 5);
                    if (sc < best_score) {
                        best_score = sc;
                        best_h = h;
                        chosen_v = v;
                    }
                }
            }

            // If pool gave nothing with h==0, also check a few fresh random pool scans on full u-neighborhood?
            // Even better: when u was removed, check u's neighbors ONLY rarely, or just add u's hit==0/1 neighbors to pool!
            int delta_C = best_h - rm_gain;
            if (chosen_v < 0 || (delta_C > 0 && u01(rng) > std::exp(-double(delta_C) / T))) {
                // Reject move? Wait: on plateau SA / DLS, better to always replace with a valid low-hit vertex
                // OR put u back! Put u back if best_h is much worse.
                if (chosen_v < 0) {
                    st.add_fast(u);
                    continue;
                }
                if (delta_C > 0 && u01(rng) > std::exp(-double(delta_C) / T)) {
                    st.add_fast(u);
                    continue;
                }
            }

            // Accept swap: u -> chosen_v
            tabu_time[u] = step;
            st.add_fast(chosen_v);
            C += delta_C;
            if (C < min_c_this) {
                min_c_this = C;
                last_imp = step;
                if (min_c_this < best_min_c) best_min_c = min_c_this;
            }
            if (C == 0) {
                report_best(st.I, "soft_sa_t" + std::to_string(tid));
                target_M = int(st.I.size()) + 1;
                break;
            }

            // Incrementally update conf_list + pool when refreshing or on low hit
            if ((step & 63) == 0 || pool.size() < 200) {
                refresh_pool();
                recompute_conf();
            } else {
                if (st.hit[chosen_v] > 1) conf_list.push_back(chosen_v);
                // Add u back to pool if hit <= 2
                if (!st.in_I[u] && st.hit[u] <= 2 && !in_pool[u]) {
                    in_pool[u] = 1;
                    pool.push_back(u);
                }
            }
            // Early exit if completely stalled on high C
            if (step - last_imp > 15000 && C >= 3) break;
        }
    }

    std::lock_guard<std::mutex> lk(g_mtx);
    std::cout << "[soft_sa t" << tid << "] restarts=" << restarts
              << " steps=" << total_steps << " best_min_C=" << best_min_c
              << " (target M=" << target_M << ")" << std::endl;
}

// =========================================================================
// Worker 2: Exact Plateau-Walk + Ruin-and-Exact-Repack LNS (Bitmask B&B)
// Stays strictly 0-conflict at M = 3686 (or higher!) and systematically
// tries to break M -> M + 1 via:
//   - 1-out/1-in plateau swaps (tracked by exact xor_id!)
//   - 2-hit pair / cluster ball ruin-and-repack (k = 10..60)
//   - 2D (x5, x6) fiber ruin-and-repack
//   - Random radius-1/2 ball ruin-and-repack
// =========================================================================
static void run_bnb_lns_worker(int tid, const std::vector<int>& seed_I, double seconds) {
    std::mt19937_64 rng(0x517CC1B727220A95ULL ^ (uint64_t(tid + 101) * 0x94D049BB133111EBULL)
                        ^ uint64_t(std::chrono::steady_clock::now().time_since_epoch().count()));
    auto t0 = std::chrono::steady_clock::now();
    auto deadline = t0 + std::chrono::duration<double>(seconds);

    State st;
    st.load(seed_I);

    uint64_t plateau_swaps = 0;
    uint64_t lns_trials = 0;
    uint64_t lns_exact = 0;
    uint64_t lns_plateau = 0;

    // Precompute list of 2-hit vertices when refreshing
    std::vector<int> hit2;
    std::vector<int> hit1_nonI;

    int iter = 0;
    while (!g_stop && std::chrono::steady_clock::now() < deadline) {
        ++iter;
        // Periodically jump back to best known if we want fresh coverage (or keep walking!).
        if (iter % 200 == 0) {
            std::lock_guard<std::mutex> lk(g_mtx);
            if (g_best_M > int(st.I.size())) st.load(g_best_I);
            else if (tid % 2 == 0) st.load(g_best_I); // half reset, half deep drift!
        }

        // Phase A: perform 50..200 exact 1-out/1-in plateau swaps using xor_id!
        if ((iter & 7) == 1 || hit1_nonI.empty()) {
            hit1_nonI.clear();
            hit2.clear();
            for (int v = 0; v < N; ++v) {
                if (st.hit[v] == 1 && !st.in_I[v]) hit1_nonI.push_back(v);
                else if (st.hit[v] == 2) hit2.push_back(v);
            }
        }
        int nswaps = 15 + int(rng() % 35);
        for (int s = 0; s < nswaps && !hit1_nonI.empty(); ++s) {
            int idx = int(rng() % hit1_nonI.size());
            int v = hit1_nonI[idx];
            if (st.hit[v] != 1 || st.in_I[v]) {
                hit1_nonI[idx] = hit1_nonI.back();
                hit1_nonI.pop_back();
                continue;
            }
            int u_id = int(st.xor_id[v]);
            int u = st.I[u_id];
            st.remove_at(u_id);
            st.add_vertex(v);
            plateau_swaps++;
            // Check immediately for ANY free vertices (1-out/2-in)!
            // Only scan periodically? No, hit[u]==0 can only happen inside N[u] — check if we created free vertex!
            // Actually faster: check st.I.size() after checking a tiny sample, or check at end of batch!
        }
        // Check if any free vertex exists!
        if (st.greedy_fill(rng) > 0) {
            report_best(st.I, "bnb_plateau_fill_t" + std::to_string(tid));
        }

        // Phase B: exact bitmask B&B ruin-and-repack on a localized cluster!
        int mode = int(rng() % 4);
        std::vector<int> rem;
        if (mode == 0 && !hit2.empty()) {
            // Pick a random 2-hit vertex center, remove K nearest vertices of I (in L1/Lee distance or Hamming!).
            int center = hit2[rng() % hit2.size()];
            int K = 12 + int(rng() % 38);
            std::vector<std::pair<int, int>> dlist;
            dlist.reserve(st.I.size());
            for (int u : st.I) {
                int dist = 0;
                for (int j = 0; j < D; ++j) {
                    int dd = int(COORD[u][j]) - int(COORD[center][j]);
                    if (dd < 0) dd = -dd;
                    if (dd > 3) dd = 7 - dd;
                    dist += dd;
                }
                if (dist <= 6) dlist.push_back({dist, u});
            }
            std::sort(dlist.begin(), dlist.end());
            int take = std::min(K, int(dlist.size()));
            for (int i = 0; i < take; ++i) rem.push_back(dlist[i].second);
        } else if (mode == 1) {
            // Remove a random vertex + all vertices in I within Lee-infinity distance <= 2 (local ball!)
            int center = st.I[rng() % st.I.size()];
            int K = 10 + int(rng() % 40);
            std::vector<std::pair<int, int>> dlist;
            for (int u : st.I) {
                int maxd = 0, sumd = 0;
                for (int j = 0; j < D; ++j) {
                    int dd = int(COORD[u][j]) - int(COORD[center][j]);
                    if (dd < 0) dd = -dd;
                    if (dd > 3) dd = 7 - dd;
                    if (dd > maxd) maxd = dd;
                    sumd += dd;
                }
                if (maxd <= 2) dlist.push_back({sumd, u});
            }
            std::sort(dlist.begin(), dlist.end());
            int take = std::min(K, int(dlist.size()));
            for (int i = 0; i < take; ++i) rem.push_back(dlist[i].second);
        } else if (mode == 2) {
            // Fix 2 random axes (e.g. (x5, x6) or random pair) and release up to 50 vertices in that 2D fiber!
            int ax1 = (rng() % 2 == 0) ? 5 : int(rng() % D);
            int ax2 = (ax1 == 5) ? 6 : int((ax1 + 1 + rng() % (D - 1)) % D);
            int v1 = int(rng() % Q), v2 = int(rng() % Q);
            for (int u : st.I) {
                if (COORD[u][ax1] == v1 && COORD[u][ax2] == v2) rem.push_back(u);
            }
            if (rem.size() > 50) {
                std::shuffle(rem.begin(), rem.end(), rng);
                rem.resize(50);
            }
        } else {
            // Remove K vertices belonging to a random 3-value window in 2 coords, focused on rare (x5,x6) cells!
            int u0 = st.I[rng() % st.I.size()];
            int K = 15 + int(rng() % 25);
            std::vector<int> near;
            for (int u : st.I) {
                int match = 0;
                for (int j = 0; j < D; ++j) if (COORD[u][j] == COORD[u0][j]) ++match;
                if (match >= 3) near.push_back(u);
            }
            std::shuffle(near.begin(), near.end(), rng);
            int take = std::min(K, int(near.size()));
            for (int i = 0; i < take; ++i) rem.push_back(near[i]);
        }

        if (rem.size() < 3) continue;
        // Build fast state for ruin_and_repack (rebuild xor_id safely only after!)
        ++lns_trials;
        int orig_sz = int(st.I.size());
        // Save I before ruin in case we need exact xor_id sync
        int delta = st.ruin_and_repack(rem, 320, 200000, rng, true);
        if (delta > 0) {
            lns_exact++;
            report_best(st.I, "bnb_lns_t" + std::to_string(tid));
            // Resync xor_id completely after fast add/remove
            auto tmp = st.I;
            st.load(tmp);
            hit1_nonI.clear();
        } else {
            // ruin_and_repack modified fast arrays without xor_id -> resync xor_id
            auto tmp = st.I;
            st.load(tmp);
            hit1_nonI.clear();
            if (int(st.I.size()) == orig_sz) lns_plateau++;
        }
    }

    std::lock_guard<std::mutex> lk(g_mtx);
    std::cout << "[bnb_lns t" << tid << "] swaps=" << plateau_swaps
              << " lns_trials=" << lns_trials << " improvements=" << lns_exact
              << " final_M=" << st.I.size() << std::endl;
}

// =========================================================================
// Worker 3: Pure Ejection-Chain / 1-out-1-in Plateau Search + Exact 2-out/3-in
// =========================================================================
static void run_plateau_2out_worker(int tid, const std::vector<int>& seed_I, double seconds) {
    std::mt19937_64 rng(0xD1B54A32D192ED03ULL ^ (uint64_t(tid + 303) * 0xBF58476D1CE4E5B9ULL)
                        ^ uint64_t(std::chrono::steady_clock::now().time_since_epoch().count()));
    auto t0 = std::chrono::steady_clock::now();
    auto deadline = t0 + std::chrono::duration<double>(seconds);

    State st;
    st.load(seed_I);
    uint64_t swaps = 0, audits = 0, hit_2to3 = 0;

    std::vector<int> hit1;
    hit1.reserve(4000);

    while (!g_stop && std::chrono::steady_clock::now() < deadline) {
        // Refresh hit1 list
        hit1.clear();
        for (int v = 0; v < N; ++v) if (st.hit[v] == 1 && !st.in_I[v]) hit1.push_back(v);

        // Do 20..80 random 1-out/1-in plateau swaps
        int k = 20 + int(rng() % 60);
        for (int s = 0; s < k && !hit1.empty(); ++s) {
            int idx = int(rng() % hit1.size());
            int v = hit1[idx];
            if (st.hit[v] != 1 || st.in_I[v]) {
                hit1[idx] = hit1.back();
                hit1.pop_back();
                continue;
            }
            int u_id = int(st.xor_id[v]);
            st.remove_at(u_id);
            st.add_vertex(v);
            swaps++;
        }

        // Run exact fast 1-out/2-in + 2-out/3-in audit (without 3-out)
        auto res = exact_k_out_audit(st.I, false);
        audits++;
        if (res.free_cnt > 0) {
            st.greedy_fill(rng);
            report_best(st.I, "plateau_free_t" + std::to_string(tid));
        } else if (!res.improved_set.empty()) {
            hit_2to3++;
            report_best(res.improved_set, "plateau_2to3_t" + std::to_string(tid));
            st.load(res.improved_set);
        }
    }

    std::lock_guard<std::mutex> lk(g_mtx);
    std::cout << "[plateau_2out t" << tid << "] swaps=" << swaps
              << " audits=" << audits << " hits_2to3=" << hit_2to3 << std::endl;
}

int main(int argc, char** argv) {
    init_tables();
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <seed_witness.txt> <out_prefix> [seconds=120] [mode=all|audit]\n";
        return 1;
    }
    std::string seed_path = argv[1];
    g_out_prefix = argv[2];
    double seconds = (argc >= 4) ? std::stod(argv[3]) : 120.0;
    std::string mode = (argc >= 5) ? argv[4] : "all";

    auto seed_I = load_witness(seed_path);
    int bad = verify_independent(seed_I);
    if (bad != 0) {
        std::cerr << "SEED FAILED VERIFICATION! bad=" << bad << "\n";
        return 2;
    }
    g_best_M = int(seed_I.size());
    g_best_I = seed_I;
    std::cout << "Seed verified: d=" << D << " M=" << g_best_M
              << " rate=" << std::setprecision(12) << std::pow(double(g_best_M), 1.0 / double(D))
              << std::endl;

    // Step 1: exact exhaustive 1-out/2-in, 2-out/3-in, and active 3-out/4-in audit on seed
    auto t0 = std::chrono::steady_clock::now();
    auto audit = exact_k_out_audit(seed_I, true);
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "EXACT AUDIT (" << std::setprecision(3) << dt << "s):\n"
              << "  free(hit=0)=" << audit.free_cnt
              << " hit1_nonI=" << audit.hit1_nonI
              << " hit2=" << audit.hit2_cnt
              << " hit3=" << audit.hit3_cnt << "\n"
              << "  1-out/2-in=" << audit.imp_1to2
              << " pairs_checked=" << audit.pairs_checked
              << " pairs_with_F2=" << audit.pairs_with_f2
              << " pairs_size>=3=" << audit.pairs_size_ge3
              << " 2-out/3-in=" << audit.imp_2to3 << "\n"
              << "  active_triples_checked=" << audit.triples_checked
              << " 3-out/4-in=" << audit.imp_3to4 << std::endl;

    if (!audit.improved_set.empty()) {
        report_best(audit.improved_set, "seed_exact_audit");
    }
    if (mode == "audit") return 0;

    // Step 2: 8-thread parallel assault combining all three distinct search engines!
    std::cout << "Launching 8 threads for " << seconds << "s...\n" << std::flush;
    std::vector<std::thread> threads;
    threads.emplace_back(run_soft_conflict_worker, 0, g_best_I, seconds, false, false);
    threads.emplace_back(run_soft_conflict_worker, 1, g_best_I, seconds, false, true);
    threads.emplace_back(run_soft_conflict_worker, 2, g_best_I, seconds, true, true);
    threads.emplace_back(run_soft_conflict_worker, 3, g_best_I, seconds, true, true);
    threads.emplace_back(run_bnb_lns_worker, 4, g_best_I, seconds);
    threads.emplace_back(run_bnb_lns_worker, 5, g_best_I, seconds);
    threads.emplace_back(run_plateau_2out_worker, 6, g_best_I, seconds);
    threads.emplace_back(run_plateau_2out_worker, 7, g_best_I, seconds);
    for (auto& th : threads) th.join();

    std::cout << "DONE. Best M=" << g_best_M
              << " rate=" << std::setprecision(12) << std::pow(double(g_best_M), 1.0 / double(D))
              << " verify_bad=" << verify_independent(g_best_I) << std::endl;
    return 0;
}
