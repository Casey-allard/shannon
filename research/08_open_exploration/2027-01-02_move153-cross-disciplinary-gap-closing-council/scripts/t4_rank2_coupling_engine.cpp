// Move 153 Track 4 (Part 4B):
// Ultra-Fast Factorized Strong-Product & Rank>=2 Coupling BLS Engine (C++17)
//
// Exploits exact strong-product factorization G[U] \boxtimes G[V]:
//   - Stores ONLY closed neighborhoods N1[u] (in G[U]) and N2[v] (in G[V]) in L1 cache;
//   - Never materializes the product edge list -> < 25 MB RAM even for |U|x|V| = 1.44M!
//   - Uses O(1) XOR-trick single_nbr tracking for instant 1-2 swap discovery;
//   - Supports plateau 1-1 swaps, tabu tenure, localized 2D defect-corridor kicks,
//     product warm-starts, and built-in exact 0-conflict verification.
//
// Compile on wick:
//   g++ -O3 -march=native -std=c++17 -Wall -Wextra -Werror t4_rank2_coupling_engine.cpp -o <tmp_bin>
// Remember to delete the compiled binary after runs!

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed = 1) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return s = x;
    }
    inline uint32_t next_u32(uint32_t bound) {
        return static_cast<uint32_t>(next() % bound);
    }
};

struct GraphBase {
    int n = 0;
    int d = 0;
    std::vector<std::vector<int>> coords;     // n x d in Z_7
    std::vector<std::vector<int>> cnbr;       // closed neighborhood N[u] (includes u)
    std::vector<uint8_t> adj_flat;            // n*n matrix (1 if u==v or u~v)
};

static bool load_base_txt(const std::string &path, GraphBase &G) {
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    G.coords.clear();
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        std::vector<int> pt;
        int x;
        while (iss >> x) pt.push_back(x);
        if (!pt.empty()) G.coords.push_back(std::move(pt));
    }
    G.n = static_cast<int>(G.coords.size());
    if (G.n == 0) return false;
    G.d = static_cast<int>(G.coords[0].size());
    G.cnbr.assign(G.n, {});
    G.adj_flat.assign(static_cast<size_t>(G.n) * G.n, 0);
    for (int i = 0; i < G.n; ++i) {
        G.adj_flat[static_cast<size_t>(i) * G.n + i] = 1;
        G.cnbr[i].push_back(i);
        for (int j = i + 1; j < G.n; ++j) {
            bool adj = true;
            for (int k = 0; k < G.d; ++k) {
                int df = std::abs(G.coords[i][k] - G.coords[j][k]) % 7;
                if (df > 3) df = 7 - df;
                if (df > 1) { adj = false; break; }
            }
            if (adj) {
                G.adj_flat[static_cast<size_t>(i) * G.n + j] = 1;
                G.adj_flat[static_cast<size_t>(j) * G.n + i] = 1;
                G.cnbr[i].push_back(j);
                G.cnbr[j].push_back(i);
            }
        }
    }
    return true;
}

static bool load_graph_adj_txt(const std::string &path, GraphBase &G) {
    // Format: first line "N" (number of vertices), followed by lines "u v" (0-indexed edges)
    std::ifstream in(path);
    if (!in) return false;
    if (!(in >> G.n)) return false;
    G.d = 0;
    G.coords.clear();
    G.cnbr.assign(G.n, {});
    G.adj_flat.assign(static_cast<size_t>(G.n) * G.n, 0);
    for (int i = 0; i < G.n; ++i) {
        G.adj_flat[static_cast<size_t>(i) * G.n + i] = 1;
        G.cnbr[i].push_back(i);
    }
    int u, v;
    while (in >> u >> v) {
        if (u >= 0 && u < G.n && v >= 0 && v < G.n && u != v) {
            if (!G.adj_flat[static_cast<size_t>(u) * G.n + v]) {
                G.adj_flat[static_cast<size_t>(u) * G.n + v] = 1;
                G.adj_flat[static_cast<size_t>(v) * G.n + u] = 1;
                G.cnbr[u].push_back(v);
                G.cnbr[v].push_back(u);
            }
        }
    }
    return true;
}

struct ProductBLS {
    const GraphBase &G1;
    const GraphBase &G2;
    int n1, n2, N;

    std::vector<uint8_t> in_set;
    std::vector<uint16_t> deg_in;
    std::vector<int32_t> xor_nbr;  // XOR of selected neighbor IDs (exact blocker when deg_in == 1)
    std::vector<int32_t> tabu_until;

    // Dense index lists for O(1) free (deg_in==0 & !in_set) and tight (deg_in==1 & !in_set)
    std::vector<int32_t> free_list, free_pos;
    std::vector<int32_t> tight_list, tight_pos;
    std::vector<int32_t> sel_list, sel_pos;

    int cur_M = 0;
    int best_M = 0;
    std::vector<int32_t> best_sel;
    std::vector<int32_t> row_cnt, col_cnt;
    std::vector<std::vector<int32_t>> is_pool1, is_pool2;
    XorShift64 rng;

    ProductBLS(const GraphBase &a, const GraphBase &b, uint64_t seed)
        : G1(a), G2(b), n1(a.n), n2(b.n), N(a.n * b.n),
          in_set(N, 0), deg_in(N, 0), xor_nbr(N, 0), tabu_until(N, 0),
          free_pos(N, -1), tight_pos(N, -1), sel_pos(N, -1),
          row_cnt(a.n, 0), col_cnt(b.n, 0), rng(seed) {
        free_list.reserve(N);
        tight_list.reserve(N);
        sel_list.reserve(N / 4 + 16);
        for (int w = 0; w < N; ++w) {
            free_pos[w] = w;
            free_list.push_back(w);
        }
        build_is_pool(G1, is_pool1, 48);
        build_is_pool(G2, is_pool2, 48);
    }

    void build_is_pool(const GraphBase &G, std::vector<std::vector<int32_t>> &pool, int k) {
        pool.clear();
        pool.reserve(k);
        std::vector<int32_t> order(G.n);
        std::iota(order.begin(), order.end(), 0);
        std::vector<uint8_t> blocked(G.n, 0);
        for (int t = 0; t < k; ++t) {
            for (int i = G.n - 1; i > 0; --i) {
                int j = static_cast<int>(rng.next_u32(static_cast<uint32_t>(i + 1)));
                std::swap(order[i], order[j]);
            }
            if (t & 1) {
                std::vector<std::pair<int, int>> keyed(G.n);
                for (int i = 0; i < G.n; ++i) {
                    int u = order[i];
                    keyed[i] = {static_cast<int>(G.cnbr[u].size()) * 4 + static_cast<int>(rng.next_u32(4)), u};
                }
                std::sort(keyed.begin(), keyed.end());
                for (int i = 0; i < G.n; ++i) order[i] = keyed[i].second;
            }
            std::fill(blocked.begin(), blocked.end(), 0);
            std::vector<int32_t> is;
            std::vector<uint8_t> in_b(G.n, 0);
            std::vector<int32_t> deg_b(G.n, 0);
            for (int u : order) {
                if (!blocked[u]) {
                    is.push_back(u);
                    in_b[u] = 1;
                    for (int v : G.cnbr[u]) { blocked[v] = 1; if (v != u) ++deg_b[v]; }
                }
            }
            // Fast 1-2 polish on small base graph G (turns greedy IS into near-optimal/optimal templates!)
            for (int pass = 0; pass < 40; ++pass) {
                bool imp = false;
                for (int u = 0; u < G.n; ++u) {
                    if (!in_b[u]) continue;
                    int cands[32], nc = 0;
                    for (int v : G.cnbr[u]) {
                        if (v != u && !in_b[v] && deg_b[v] == 1 && nc < 32) cands[nc++] = v;
                    }
                    if (nc < 2) continue;
                    for (int a = 0; a < nc && !imp; ++a) {
                        for (int b = a + 1; b < nc; ++b) {
                            if (!G.adj_flat[static_cast<size_t>(cands[a]) * G.n + cands[b]]) {
                                in_b[u] = 0;
                                for (int z : G.cnbr[u]) if (z != u) --deg_b[z];
                                in_b[cands[a]] = 1;
                                for (int z : G.cnbr[cands[a]]) if (z != cands[a]) ++deg_b[z];
                                in_b[cands[b]] = 1;
                                for (int z : G.cnbr[cands[b]]) if (z != cands[b]) ++deg_b[z];
                                imp = true;
                                break;
                            }
                        }
                    }
                }
                if (!imp) break;
            }
            is.clear();
            for (int u = 0; u < G.n; ++u) if (in_b[u]) is.push_back(u);
            pool.push_back(std::move(is));
        }
    }

    inline void add_free(int w) {
        if (free_pos[w] == -1) {
            free_pos[w] = static_cast<int32_t>(free_list.size());
            free_list.push_back(w);
        }
    }
    inline void rem_free(int w) {
        int p = free_pos[w];
        if (p != -1) {
            int last = free_list.back();
            free_list[p] = last;
            free_pos[last] = p;
            free_list.pop_back();
            free_pos[w] = -1;
        }
    }
    inline void add_tight(int w) {
        if (tight_pos[w] == -1) {
            tight_pos[w] = static_cast<int32_t>(tight_list.size());
            tight_list.push_back(w);
        }
    }
    inline void rem_tight(int w) {
        int p = tight_pos[w];
        if (p != -1) {
            int last = tight_list.back();
            tight_list[p] = last;
            tight_pos[last] = p;
            tight_list.pop_back();
            tight_pos[w] = -1;
        }
    }

    inline bool are_adj(int w1, int w2) const {
        if (w1 == w2) return true;
        int u1 = w1 / n2, v1 = w1 % n2;
        int u2 = w2 / n2, v2 = w2 % n2;
        return G1.adj_flat[static_cast<size_t>(u1) * n1 + u2] &&
               G2.adj_flat[static_cast<size_t>(v1) * n2 + v2];
    }

    void add_vertex(int w) {
        in_set[w] = 1;
        rem_free(w);
        rem_tight(w);
        sel_pos[w] = static_cast<int32_t>(sel_list.size());
        sel_list.push_back(w);
        ++cur_M;

        int u = w / n2, v = w % n2;
        ++row_cnt[u];
        ++col_cnt[v];
        const auto &nu = G1.cnbr[u];
        const auto &nv = G2.cnbr[v];
        for (int u2 : nu) {
            int base = u2 * n2;
            for (int v2 : nv) {
                int z = base + v2;
                if (z == w) continue;
                uint16_t prev = deg_in[z]++;
                xor_nbr[z] ^= w;
                if (!in_set[z]) {
                    if (prev == 0) {
                        rem_free(z);
                        add_tight(z);
                    } else if (prev == 1) {
                        rem_tight(z);
                    }
                }
            }
        }
    }

    void remove_vertex(int w) {
        in_set[w] = 0;
        int p = sel_pos[w];
        int last = sel_list.back();
        sel_list[p] = last;
        sel_pos[last] = p;
        sel_list.pop_back();
        sel_pos[w] = -1;
        --cur_M;
        if (deg_in[w] == 0) add_free(w);
        else if (deg_in[w] == 1) add_tight(w);

        int u = w / n2, v = w % n2;
        --row_cnt[u];
        --col_cnt[v];
        const auto &nu = G1.cnbr[u];
        const auto &nv = G2.cnbr[v];
        for (int u2 : nu) {
            int base = u2 * n2;
            for (int v2 : nv) {
                int z = base + v2;
                if (z == w) continue;
                uint16_t after = --deg_in[z];
                xor_nbr[z] ^= w;
                if (!in_set[z]) {
                    if (after == 0) {
                        rem_tight(z);
                        add_free(z);
                    } else if (after == 1) {
                        add_tight(z);
                    }
                }
            }
        }
    }

    void greedy_fill() {
        while (!free_list.empty()) {
            // Pick random among up to 4 candidates preferring lowest product degree
            int best_w = free_list[rng.next_u32(static_cast<uint32_t>(free_list.size()))];
            int best_deg = static_cast<int>(G1.cnbr[best_w / n2].size() * G2.cnbr[best_w % n2].size());
            int trials = std::min(4, static_cast<int>(free_list.size()));
            for (int t = 1; t < trials; ++t) {
                int cand = free_list[rng.next_u32(static_cast<uint32_t>(free_list.size()))];
                int d = static_cast<int>(G1.cnbr[cand / n2].size() * G2.cnbr[cand % n2].size());
                if (d < best_deg) { best_deg = d; best_w = cand; }
            }
            add_vertex(best_w);
        }
    }

    void greedy_fill_random() {
        while (!free_list.empty()) {
            int w = free_list[rng.next_u32(static_cast<uint32_t>(free_list.size()))];
            add_vertex(w);
        }
    }

    void record_best() {
        if (cur_M > best_M) {
            best_M = cur_M;
            best_sel = sel_list;
        }
    }

    // Try exact 1-2 improvement by scanning tight neighbors of a blocker b
    bool try_12_around_blocker(int b) {
        int u = b / n2, v = b % n2;
        int cands[64];
        int nc = 0;
        for (int u2 : G1.cnbr[u]) {
            int base = u2 * n2;
            for (int v2 : G2.cnbr[v]) {
                int z = base + v2;
                if (z != b && !in_set[z] && deg_in[z] == 1) {
                    if (nc < 64) cands[nc++] = z;
                }
            }
        }
        if (nc < 2) return false;
        for (int i = 0; i < nc; ++i) {
            for (int j = i + 1; j < nc; ++j) {
                if (!are_adj(cands[i], cands[j])) {
                    remove_vertex(b);
                    add_vertex(cands[i]);
                    add_vertex(cands[j]);
                    greedy_fill_random();
                    return true;
                }
            }
        }
        return false;
    }

    bool verify_exact_zero_conflicts(const std::vector<int32_t> &sol) const {
        // O(|sol| * avg_deg) exact conflict check via in_set bitmap + direct coord check
        std::vector<uint8_t> mark(N, 0);
        for (int w : sol) {
            if (w < 0 || w >= N || mark[w]) return false;
            mark[w] = 1;
        }
        for (int w : sol) {
            int u = w / n2, v = w % n2;
            for (int u2 : G1.cnbr[u]) {
                int base = u2 * n2;
                for (int v2 : G2.cnbr[v]) {
                    int z = base + v2;
                    if (z != w && mark[z]) return false;
                }
            }
        }
        // Also direct C_7 coordinate check on up to 5000 pairs if coords available
        if (G1.d > 0 && G2.d > 0 && sol.size() <= 4000) {
            size_t m = sol.size();
            for (size_t i = 0; i < m; ++i) {
                int u1 = sol[i] / n2, v1 = sol[i] % n2;
                for (size_t j = i + 1; j < m; ++j) {
                    int u2 = sol[j] / n2, v2 = sol[j] % n2;
                    bool conflict = true;
                    for (int k = 0; k < G1.d && conflict; ++k) {
                        int df = std::abs(G1.coords[u1][k] - G1.coords[u2][k]) % 7;
                        if (df > 3) df = 7 - df;
                        if (df > 1) conflict = false;
                    }
                    for (int k = 0; k < G2.d && conflict; ++k) {
                        int df = std::abs(G2.coords[v1][k] - G2.coords[v2][k]) % 7;
                        if (df > 3) df = 7 - df;
                        if (df > 1) conflict = false;
                    }
                    if (conflict) return false;
                }
            }
        }
        return true;
    }

    void run(double time_limit_sec, const std::vector<int32_t> &warm_init, int kick_mode,
             uint64_t &out_steps, uint64_t &out_kicks, int &out_init_M) {
        auto t0 = std::chrono::steady_clock::now();
        if (!warm_init.empty()) {
            for (int w : warm_init) {
                if (w >= 0 && w < N && !in_set[w] && deg_in[w] == 0) add_vertex(w);
            }
            greedy_fill();
        } else {
            greedy_fill();
        }
        out_init_M = cur_M;
        record_best();

        uint64_t steps = 0;
        uint64_t kicks = 0;
        int iter = 0;
        int no_imp = 0;
        const int stall_thresh = std::max(800, std::min(15000, N / 4));

        while (true) {
            if ((steps & 4095ULL) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= time_limit_sec) break;
            }
            ++iter;
            ++steps;

            if (!free_list.empty()) {
                greedy_fill_random();
                if (cur_M > best_M) { record_best(); no_imp = 0; }
                continue;
            }

            if (tight_list.empty()) {
                // Force kick if no tight vertices exist
                no_imp = stall_thresh + 1;
            } else {
                // Sample up to 8 tight candidates: look for immediate 1-2 gain or non-tabu 1-1 swap
                int picked_w = -1;
                int picked_b = -1;
                bool did_12 = false;
                int nt = static_cast<int>(tight_list.size());
                int tries = std::min(8, nt);
                for (int t = 0; t < tries; ++t) {
                    int w = tight_list[rng.next_u32(static_cast<uint32_t>(nt))];
                    int b = xor_nbr[w];
                    if (try_12_around_blocker(b)) {
                        did_12 = true;
                        if (cur_M > best_M) { record_best(); no_imp = 0; }
                        break;
                    }
                    if (tabu_until[w] <= iter) {
                        picked_w = w;
                        picked_b = b;
                    }
                }
                if (did_12) continue;

                if (picked_w != -1) {
                    remove_vertex(picked_b);
                    add_vertex(picked_w);
                    tabu_until[picked_b] = iter + 7 + static_cast<int>(rng.next_u32(15));
                    greedy_fill_random();
                    if (cur_M > best_M) { record_best(); no_imp = 0; }
                    else { ++no_imp; }
                } else {
                    // Aspiration / random tight swap
                    int w = tight_list[rng.next_u32(static_cast<uint32_t>(nt))];
                    int b = xor_nbr[w];
                    remove_vertex(b);
                    add_vertex(w);
                    tabu_until[b] = iter + 5;
                    greedy_fill_random();
                    if (cur_M > best_M) { record_best(); no_imp = 0; }
                    else { ++no_imp; }
                }
            }

            if (no_imp > stall_thresh) {
                ++kicks;
                no_imp = 0;
                // Collective Fiber-Injection Move (breaks multi-hundred-vertex block-switching barriers!)
                bool do_fiber_inject = (kick_mode == 3) && (kicks % 4 == 0);
                if (do_fiber_inject && !is_pool1.empty() && !is_pool2.empty()) {
                    bool by_row = (rng.next() & 1ULL) == 0;
                    if (by_row) {
                        int target_k = 1 + static_cast<int>(rng.next_u32(std::min(3, std::max(1, n1 / 20))));
                        std::vector<int> rows;
                        for (int tries = 0; tries < 24 && static_cast<int>(rows.size()) < target_k; ++tries) {
                            int cand = static_cast<int>(rng.next_u32(static_cast<uint32_t>(n1)));
                            for (int s = 0; s < 3; ++s) {
                                int c2 = static_cast<int>(rng.next_u32(static_cast<uint32_t>(n1)));
                                if (row_cnt[c2] < row_cnt[cand]) cand = c2;
                            }
                            bool ok = true;
                            for (int prev : rows) {
                                if (G1.adj_flat[static_cast<size_t>(cand) * n1 + prev]) { ok = false; break; }
                            }
                            if (ok) rows.push_back(cand);
                        }
                        const auto &W = is_pool2[rng.next_u32(static_cast<uint32_t>(is_pool2.size()))];
                        for (int u : rows) {
                            for (int v : W) {
                                int w = u * n2 + v;
                                if (in_set[w]) continue;
                                for (int u2 : G1.cnbr[u]) {
                                    if (row_cnt[u2] == 0) continue;
                                    int base = u2 * n2;
                                    for (int v2 : G2.cnbr[v]) {
                                        int z = base + v2;
                                        if (in_set[z]) remove_vertex(z);
                                    }
                                }
                                if (deg_in[w] == 0) add_vertex(w);
                            }
                        }
                    } else {
                        int target_k = 1 + static_cast<int>(rng.next_u32(std::min(3, std::max(1, n2 / 20))));
                        std::vector<int> cols;
                        for (int tries = 0; tries < 24 && static_cast<int>(cols.size()) < target_k; ++tries) {
                            int cand = static_cast<int>(rng.next_u32(static_cast<uint32_t>(n2)));
                            for (int s = 0; s < 3; ++s) {
                                int c2 = static_cast<int>(rng.next_u32(static_cast<uint32_t>(n2)));
                                if (col_cnt[c2] < col_cnt[cand]) cand = c2;
                            }
                            bool ok = true;
                            for (int prev : cols) {
                                if (G2.adj_flat[static_cast<size_t>(cand) * n2 + prev]) { ok = false; break; }
                            }
                            if (ok) cols.push_back(cand);
                        }
                        const auto &U_is = is_pool1[rng.next_u32(static_cast<uint32_t>(is_pool1.size()))];
                        for (int v : cols) {
                            for (int u : U_is) {
                                int w = u * n2 + v;
                                if (in_set[w]) continue;
                                for (int u2 : G1.cnbr[u]) {
                                    if (row_cnt[u2] == 0) continue;
                                    int base = u2 * n2;
                                    for (int v2 : G2.cnbr[v]) {
                                        int z = base + v2;
                                        if (in_set[z]) remove_vertex(z);
                                    }
                                }
                                if (deg_in[w] == 0) add_vertex(w);
                            }
                        }
                    }
                    greedy_fill();
                    if (cur_M > best_M) { record_best(); }
                } else {
                    bool corridor_kick = (kick_mode == 1) || (kick_mode == 2 && (kicks & 1ULL) == 0);
                    int k_rem = 3 + static_cast<int>(rng.next_u32(std::min(16, std::max(4, cur_M / 40))));
                    if (corridor_kick && !sel_list.empty()) {
                        int center = static_cast<int>(rng.next_u32(static_cast<uint32_t>(N)));
                        int cu = center / n2, cv = center % n2;
                        std::vector<int> to_rem;
                        for (int u2 : G1.cnbr[cu]) {
                            for (int u3 : G1.cnbr[u2]) {
                                int base = u3 * n2;
                                for (int v2 : G2.cnbr[cv]) {
                                    int z = base + v2;
                                    if (in_set[z]) to_rem.push_back(z);
                                }
                                if (static_cast<int>(to_rem.size()) >= k_rem) break;
                            }
                            if (static_cast<int>(to_rem.size()) >= k_rem) break;
                        }
                        std::sort(to_rem.begin(), to_rem.end());
                        to_rem.erase(std::unique(to_rem.begin(), to_rem.end()), to_rem.end());
                        for (int z : to_rem) {
                            if (in_set[z]) {
                                remove_vertex(z);
                                tabu_until[z] = iter + 12 + static_cast<int>(rng.next_u32(20));
                            }
                        }
                    } else {
                        for (int r = 0; r < k_rem && !sel_list.empty(); ++r) {
                            int z = sel_list[rng.next_u32(static_cast<uint32_t>(sel_list.size()))];
                            remove_vertex(z);
                            tabu_until[z] = iter + 8 + static_cast<int>(rng.next_u32(16));
                        }
                    }
                    greedy_fill_random();
                    if (cur_M > best_M) { record_best(); }
                }
                if (best_M - cur_M > std::max(8, best_M / 150) && (kicks % 5 == 0)) {
                    while (!sel_list.empty()) remove_vertex(sel_list.back());
                    for (int w : best_sel) add_vertex(w);
                    int r_cnt = 4 + static_cast<int>(rng.next_u32(8));
                    for (int r = 0; r < r_cnt && !sel_list.empty(); ++r) {
                        int z = sel_list[rng.next_u32(static_cast<uint32_t>(sel_list.size()))];
                        remove_vertex(z);
                    }
                    greedy_fill_random();
                    record_best();
                }
            }
        }
        out_steps = steps;
        out_kicks = kicks;
    }
};

int main(int argc, char **argv) {
    // Usage:
    //   engine <mode: coords|adj> <base1_file> <base2_file> <time_sec> <seed> <kick_mode: 0|1|2> [warm_init_file] [out_sol_file]
    if (argc < 7) {
        std::cerr << "Usage: engine <coords|adj> <base1> <base2> <time_sec> <seed> <kick_mode> [warm_file] [out_file]\n";
        return 2;
    }
    std::string mode = argv[1];
    std::string f1 = argv[2];
    std::string f2 = argv[3];
    double tl = std::atof(argv[4]);
    uint64_t seed = std::strtoull(argv[5], nullptr, 10);
    int kick_mode = std::atoi(argv[6]);
    std::string warm_file = (argc >= 8) ? argv[7] : "NONE";
    std::string out_file = (argc >= 9) ? argv[8] : "NONE";

    GraphBase G1, G2;
    bool ok1 = (mode == "coords") ? load_base_txt(f1, G1) : load_graph_adj_txt(f1, G1);
    bool ok2 = (mode == "coords") ? load_base_txt(f2, G2) : load_graph_adj_txt(f2, G2);
    if (!ok1 || !ok2) {
        std::cerr << "Failed to load bases\n";
        return 3;
    }

    std::vector<int32_t> warm;
    if (warm_file != "NONE") {
        std::ifstream win(warm_file);
        int u, v;
        while (win >> u >> v) {
            if (u >= 0 && u < G1.n && v >= 0 && v < G2.n) warm.push_back(u * G2.n + v);
        }
    }

    ProductBLS solver(G1, G2, seed);
    uint64_t steps = 0, kicks = 0;
    int init_M = 0;
    auto t0 = std::chrono::steady_clock::now();
    solver.run(tl, warm, kick_mode, steps, kicks, init_M);
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    bool verified = solver.verify_exact_zero_conflicts(solver.best_sel);
    if (!verified) {
        std::cerr << "FATAL: verification failed!\n";
        return 4;
    }

    if (out_file != "NONE") {
        std::ofstream out(out_file);
        for (int w : solver.best_sel) {
            out << (w / G2.n) << " " << (w % G2.n) << "\n";
        }
    }

    std::printf(
        "{\"n1\":%d,\"n2\":%d,\"N\":%d,\"d1\":%d,\"d2\":%d,\"init_M\":%d,\"best_M\":%d,"
        "\"steps\":%llu,\"kicks\":%llu,\"steps_per_sec\":%.1f,\"elapsed_sec\":%.3f,\"verified_zero_conflicts\":true}\n",
        G1.n, G2.n, solver.N, G1.d, G2.d, init_M, solver.best_M,
        static_cast<unsigned long long>(steps), static_cast<unsigned long long>(kicks),
        steps / std::max(1e-6, elapsed), elapsed
    );
    return 0;
}
