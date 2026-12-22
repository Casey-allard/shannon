// Fast multi-threaded C++20 bitset ILS/SA/Tabu engine for k=4 Kronecker products
// of Shannon C_7 F1c audit:
//   - c7_3_cb7     : C_7^3 ⊠ Cbar_7       (2401 verts)
//   - c7_3_hb8     : C_7^3 ⊠ Hbar_8       (2744 verts)
//   - c7_3_c5      : C_7^3 ⊠ C_5          (1715 verts)
//   - c7_2_cb7_2   : C_7^2 ⊠ Cbar_7^2     (2401 verts)
//   - c7_2_c5_2    : C_7^2 ⊠ C_5^2        (1225 verts)
//   - q_c7_3_cb7   : Z_7 shift quotient   (343 verts)
//   - q_c7_2_cb7_2 : Z_7 shift quotient   (343 verts)
//
// Modes:
//   --mode mis   : ARW (1,2)-swap ILS + perturbation for maximum cardinality IS
//   --mode mwis  : Weighted SA + 1-for-k swaps + greedy completion with --weights w0,w1,...
//   --mode skew  : SA maximizing max_j (c_j . m) over multiple linear proxies in D(G)
//
// Delete compiled binary after running!

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr int MAX_WORDS = 44;  // up to 2816 vertices (H_8 * C_7^3 = 2744)

struct Graph {
    int n = 0;
    int W = 0;
    int last_dim = 1;
    std::vector<int> last_coord;
    std::vector<std::array<uint64_t, MAX_WORDS>> adj;
    std::vector<std::vector<int>> adj_list;

    void init(int nv, int ldim) {
        n = nv;
        W = (n + 63) / 64;
        last_dim = ldim;
        last_coord.assign(n, 0);
        adj.assign(n, {});
        adj_list.assign(n, {});
    }
    void add_edge(int u, int v) {
        if (u == v) return;
        uint64_t bm = uint64_t(1) << (v & 63);
        if (adj[u][v >> 6] & bm) return;
        adj[u][v >> 6] |= bm;
        adj[v][u >> 6] |= (uint64_t(1) << (u & 63));
        adj_list[u].push_back(v);
        adj_list[v].push_back(u);
    }
    inline bool is_adj(int u, int v) const {
        return (adj[u][v >> 6] >> (v & 63)) & 1ULL;
    }
};

static inline bool c7_cl(int a, int b) { int d = (a - b + 7) % 7; return d == 0 || d == 1 || d == 6; }
static inline bool cb7_cl(int a, int b) { int d = (a - b + 7) % 7; return d == 0 || (d >= 2 && d <= 5); }
static inline bool c5_cl(int a, int b) { int d = (a - b + 5) % 5; return d == 0 || d == 1 || d == 4; }

static std::array<std::array<int, 8>, 8> make_hb8_closed() {
    // S8 = {0,1,3,4,5,8,13,16}, H8 = comp(Paley(17))[S8], Hbar8 = Paley(17)[S8]
    const int S8[8] = {0, 1, 3, 4, 5, 8, 13, 16};
    bool qr[17] = {};
    for (int x = 1; x < 17; ++x) qr[(x * x) % 17] = true;
    std::array<std::array<int, 8>, 8> M{};
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            if (i == j) M[i][j] = 1;
            else {
                int d = (S8[i] - S8[j] + 17) % 17;
                M[i][j] = qr[d] ? 1 : 0;  // Paley(17) = comp(comp(Paley(17))) = Hbar8!
            }
        }
    }
    return M;
}

static Graph build_graph(const std::string& name, int sa, int sb, int sc) {
    Graph g;
    if (name == "c7_3_cb7") {
        g.init(2401, 7);
        for (int i = 0; i < 2401; ++i) g.last_coord[i] = i % 7;
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c)
        for (int w = 0; w < 7; ++w) {
            int u = ((a * 7 + b) * 7 + c) * 7 + w;
            for (int da = -1; da <= 1; ++da)
            for (int db = -1; db <= 1; ++db)
            for (int dc = -1; dc <= 1; ++dc) {
                int na = (a + da + 7) % 7, nb = (b + db + 7) % 7, nc = (c + dc + 7) % 7;
                for (int dw : {0, 2, 3, 4, 5}) {
                    int nw = (w + dw) % 7;
                    int v = ((na * 7 + nb) * 7 + nc) * 7 + nw;
                    if (v > u) g.add_edge(u, v);
                }
            }
        }
    } else if (name == "c7_3_hb8") {
        auto hb = make_hb8_closed();
        g.init(2744, 8);
        for (int i = 0; i < 2744; ++i) g.last_coord[i] = i % 8;
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c)
        for (int w = 0; w < 8; ++w) {
            int u = ((a * 7 + b) * 7 + c) * 8 + w;
            for (int da = -1; da <= 1; ++da)
            for (int db = -1; db <= 1; ++db)
            for (int dc = -1; dc <= 1; ++dc) {
                int na = (a + da + 7) % 7, nb = (b + db + 7) % 7, nc = (c + dc + 7) % 7;
                for (int nw = 0; nw < 8; ++nw) if (hb[w][nw]) {
                    int v = ((na * 7 + nb) * 7 + nc) * 8 + nw;
                    if (v > u) g.add_edge(u, v);
                }
            }
        }
    } else if (name == "c7_3_c5") {
        g.init(1715, 5);
        for (int i = 0; i < 1715; ++i) g.last_coord[i] = i % 5;
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c)
        for (int w = 0; w < 5; ++w) {
            int u = ((a * 7 + b) * 7 + c) * 5 + w;
            for (int da = -1; da <= 1; ++da)
            for (int db = -1; db <= 1; ++db)
            for (int dc = -1; dc <= 1; ++dc)
            for (int dw = -1; dw <= 1; ++dw) {
                int na = (a + da + 7) % 7, nb = (b + db + 7) % 7, nc = (c + dc + 7) % 7;
                int nw = (w + dw + 5) % 5;
                int v = ((na * 7 + nb) * 7 + nc) * 5 + nw;
                if (v > u) g.add_edge(u, v);
            }
        }
    } else if (name == "c7_2_cb7_2") {
        g.init(2401, 49);
        for (int i = 0; i < 2401; ++i) g.last_coord[i] = i % 49;
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c)
        for (int w = 0; w < 7; ++w) {
            int u = ((a * 7 + b) * 7 + c) * 7 + w;
            for (int da = -1; da <= 1; ++da)
            for (int db = -1; db <= 1; ++db)
            for (int dc : {0, 2, 3, 4, 5})
            for (int dw : {0, 2, 3, 4, 5}) {
                int na = (a + da + 7) % 7, nb = (b + db + 7) % 7;
                int nc = (c + dc) % 7, nw = (w + dw) % 7;
                int v = ((na * 7 + nb) * 7 + nc) * 7 + nw;
                if (v > u) g.add_edge(u, v);
            }
        }
    } else if (name == "c7_2_c5_2") {
        g.init(1225, 25);
        for (int i = 0; i < 1225; ++i) g.last_coord[i] = i % 25;
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 5; ++c)
        for (int w = 0; w < 5; ++w) {
            int u = ((a * 7 + b) * 5 + c) * 5 + w;
            for (int da = -1; da <= 1; ++da)
            for (int db = -1; db <= 1; ++db)
            for (int dc = -1; dc <= 1; ++dc)
            for (int dw = -1; dw <= 1; ++dw) {
                int na = (a + da + 7) % 7, nb = (b + db + 7) % 7;
                int nc = (c + dc + 5) % 5, nw = (w + dw + 5) % 5;
                int v = ((na * 7 + nb) * 5 + nc) * 5 + nw;
                if (v > u) g.add_edge(u, v);
            }
        }
    } else if (name == "q_c7_3_cb7" || name == "q_c7_2_cb7_2") {
        bool c_cb7 = (name == "q_c7_2_cb7_2");
        g.init(343, 1);
        std::vector<int> ts;
        for (int t = 0; t < 7; ++t) if (cb7_cl(0, t)) ts.push_back(t);
        for (int i = 0; i < 343; ++i) {
            int a = i / 49, b = (i / 7) % 7, c = i % 7;
            for (int j = i + 1; j < 343; ++j) {
                int a2 = j / 49, b2 = (j / 7) % 7, c2 = j % 7;
                bool hit = false;
                for (int t : ts) {
                    int na = (a2 + t * sa) % 7, nb = (b2 + t * sb) % 7, nc = (c2 + t * sc) % 7;
                    if (c7_cl(a, na) && c7_cl(b, nb) && (c_cb7 ? cb7_cl(c, nc) : c7_cl(c, nc))) {
                        hit = true;
                        break;
                    }
                }
                if (hit) g.add_edge(i, j);
            }
        }
    } else {
        std::cerr << "Unknown graph: " << name << "\n";
        std::exit(1);
    }
    return g;
}

static bool verify_is(const Graph& g, const std::vector<int>& sol) {
    for (size_t i = 0; i < sol.size(); ++i) {
        if (sol[i] < 0 || sol[i] >= g.n) return false;
        for (size_t j = i + 1; j < sol.size(); ++j) {
            if (sol[i] == sol[j] || g.is_adj(sol[i], sol[j])) return false;
        }
    }
    return true;
}

static std::vector<int> compute_m(const Graph& g, const std::vector<int>& sol) {
    std::vector<int> m(g.last_dim, 0);
    for (int v : sol) m[g.last_coord[v]]++;
    return m;
}

static void print_sol(const std::string& tag, double score, const Graph& g, const std::vector<int>& sol) {
    auto m = compute_m(g, sol);
    std::cout << "BEST " << tag << " size=" << sol.size() << " score=" << score << " m=[";
    for (size_t i = 0; i < m.size(); ++i) std::cout << (i ? "," : "") << m[i];
    std::cout << "] verts=[";
    for (size_t i = 0; i < sol.size(); ++i) std::cout << (i ? "," : "") << sol[i];
    std::cout << "]" << std::endl;
}

// Fast ARW-style (1,2)-swap ILS for max-cardinality independent set!
struct ARWSolver {
    const Graph& g;
    int n;
    std::vector<uint8_t> in_sol;
    std::vector<int> tight;       // # neighbors in solution
    std::vector<int> sol;         // current IS vertices
    std::vector<int> pos_in_sol;
    std::vector<int> free_v;      // vertices not in sol with tight==0
    std::vector<int> pos_free;
    std::vector<int> one_v;       // vertices not in sol with tight==1
    std::vector<int> pos_one;
    std::vector<int> one_blocker; // unique neighbor in sol if tight==1
    std::vector<int> last_swap;   // simple recency tie-breaker
    std::mt19937_64 rng;

    ARWSolver(const Graph& g_, uint64_t seed)
        : g(g_), n(g_.n), in_sol(n, 0), tight(n, 0), pos_in_sol(n, -1),
          pos_free(n, -1), pos_one(n, -1), one_blocker(n, -1), last_swap(n, 0), rng(seed) {
        free_v.reserve(n);
        one_v.reserve(n);
        sol.reserve(256);
        for (int v = 0; v < n; ++v) {
            pos_free[v] = (int)free_v.size();
            free_v.push_back(v);
        }
    }

    void free_add(int v) {
        if (pos_free[v] != -1) return;
        pos_free[v] = (int)free_v.size();
        free_v.push_back(v);
    }
    void free_rm(int v) {
        int p = pos_free[v];
        if (p == -1) return;
        int b = free_v.back();
        free_v[p] = b;
        pos_free[b] = p;
        free_v.pop_back();
        pos_free[v] = -1;
    }
    void one_add(int v) {
        if (pos_one[v] != -1) return;
        pos_one[v] = (int)one_v.size();
        one_v.push_back(v);
    }
    void one_rm(int v) {
        int p = pos_one[v];
        if (p == -1) return;
        int b = one_v.back();
        one_v[p] = b;
        pos_one[b] = p;
        one_v.pop_back();
        pos_one[v] = -1;
    }

    void add_v(int v) {
        in_sol[v] = 1;
        free_rm(v);
        one_rm(v);
        pos_in_sol[v] = (int)sol.size();
        sol.push_back(v);
        for (int u : g.adj_list[v]) {
            int t = tight[u]++;
            if (!in_sol[u]) {
                if (t == 0) {
                    free_rm(u);
                    one_add(u);
                    one_blocker[u] = v;
                } else if (t == 1) {
                    one_rm(u);
                    one_blocker[u] = -1;
                }
            }
        }
    }

    void rm_v(int v) {
        in_sol[v] = 0;
        int p = pos_in_sol[v];
        int b = sol.back();
        sol[p] = b;
        pos_in_sol[b] = p;
        sol.pop_back();
        pos_in_sol[v] = -1;
        if (tight[v] == 0) free_add(v);
        else if (tight[v] == 1) {
            one_add(v);
            for (int u : g.adj_list[v]) if (in_sol[u]) { one_blocker[v] = u; break; }
        }
        for (int u : g.adj_list[v]) {
            int t = --tight[u];
            if (!in_sol[u]) {
                if (t == 0) {
                    one_rm(u);
                    one_blocker[u] = -1;
                    free_add(u);
                } else if (t == 1) {
                    one_add(u);
                    for (int w : g.adj_list[u]) if (in_sol[w]) { one_blocker[u] = w; break; }
                }
            }
        }
    }

    void make_maximal() {
        while (!free_v.empty()) {
            int idx = rng() % free_v.size();
            add_v(free_v[idx]);
        }
    }

    // Try (1,2)-improvements grouped by blocker in sol!
    bool try_1_2_swap() {
        if (one_v.size() < 2) return false;
        // Group one_v by blocker
        std::vector<int> by_b;
        by_b.reserve(one_v.size());
        std::vector<int> head(n, -1), next(n, -1);
        for (int v : one_v) {
            int b = one_blocker[v];
            next[v] = head[b];
            head[b] = v;
        }
        // Shuffle solution order
        std::vector<int> ord = sol;
        std::shuffle(ord.begin(), ord.end(), rng);
        for (int b : ord) {
            std::vector<int> cands;
            for (int v = head[b]; v != -1; v = next[v]) cands.push_back(v);
            if (cands.size() < 2) continue;
            // Find any non-adjacent pair in cands
            for (size_t i = 0; i < cands.size(); ++i) {
                int u = cands[i];
                for (size_t j = i + 1; j < cands.size(); ++j) {
                    int v = cands[j];
                    if (!g.is_adj(u, v)) {
                        rm_v(b);
                        add_v(u);
                        add_v(v);
                        make_maximal();
                        return true;
                    }
                }
            }
        }
        return false;
    }

    // Try (2,3)-improvement: pick a vertex v with tight==2, remove its 2 blockers, add v, make maximal!
    bool try_2_x_swap(int attempts) {
        std::vector<int> t2;
        for (int v = 0; v < n; ++v) if (!in_sol[v] && tight[v] == 2) t2.push_back(v);
        if (t2.empty()) return false;
        int cur_sz = (int)sol.size();
        for (int a = 0; a < attempts; ++a) {
            int v = t2[rng() % t2.size()];
            int b1 = -1, b2 = -1;
            for (int u : g.adj_list[v]) if (in_sol[u]) {
                if (b1 == -1) b1 = u; else { b2 = u; break; }
            }
            if (b1 == -1 || b2 == -1) continue;
            rm_v(b1); rm_v(b2);
            add_v(v);
            std::vector<int> added = {v};
            while (!free_v.empty()) {
                int z = free_v[rng() % free_v.size()];
                add_v(z);
                added.push_back(z);
            }
            if ((int)sol.size() > cur_sz) return true;
            if ((int)sol.size() == cur_sz && (rng() & 3) == 0) return false;  // occasionally accept plateau
            for (int z : added) rm_v(z);
            add_v(b1); add_v(b2);
        }
        return false;
    }

    void reset_random() {
        while (!sol.empty()) rm_v(sol.back());
        make_maximal();
    }

    void perturb(int k) {
        // Force k random vertices outside sol into sol, evicting their neighbors, then make maximal
        for (int i = 0; i < k; ++i) {
            int v = rng() % n;
            if (in_sol[v]) continue;
            std::vector<int> ev;
            for (int u : g.adj_list[v]) if (in_sol[u]) ev.push_back(u);
            for (int u : ev) rm_v(u);
            add_v(v);
        }
        make_maximal();
    }
};

// Fast SA for weighted MWIS with arbitrary float weights on last_coord!
struct MWISSolver {
    const Graph& g;
    int n;
    std::vector<double> w;
    std::vector<uint8_t> in_sol;
    std::vector<int> tight;
    std::mt19937_64 rng;

    MWISSolver(const Graph& g_, const std::vector<double>& lw, uint64_t seed)
        : g(g_), n(g_.n), w(n, 0.0), in_sol(n, 0), tight(n, 0), rng(seed) {
        for (int v = 0; v < n; ++v) w[v] = lw[g.last_coord[v]];
    }

    std::pair<double, std::vector<int>> run(int restarts, int steps) {
        std::uniform_real_distribution<double> U(0.0, 1.0);
        double best_w = -1.0;
        std::vector<int> best_sol;
        double mw = *std::max_element(w.begin(), w.end());
        if (mw <= 0) mw = 1.0;
        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::vector<int> rm_l;
        rm_l.reserve(32);

        for (int r = 0; r < restarts; ++r) {
            std::fill(in_sol.begin(), in_sol.end(), 0);
            std::fill(tight.begin(), tight.end(), 0);
            std::vector<double> key(n);
            for (int v = 0; v < n; ++v) key[v] = -w[v] * (0.4 + 1.2 * U(rng));
            std::sort(order.begin(), order.end(), [&](int a, int b) { return key[a] < key[b]; });
            double cw = 0.0;
            for (int v : order) {
                if (w[v] > 0.0 && tight[v] == 0) {
                    in_sol[v] = 1;
                    cw += w[v];
                    for (int u : g.adj_list[v]) tight[u]++;
                }
            }
            if (cw > best_w) {
                best_w = cw;
                best_sol.clear();
                for (int v = 0; v < n; ++v) if (in_sol[v]) best_sol.push_back(v);
            }
            double T0 = 0.35 * mw, T1 = 0.005 * mw;
            double log_ratio = std::log(T1 / T0);
            for (int st = 0; st < steps; ++st) {
                int v = rng() % n;
                if (in_sol[v] || w[v] <= 0.0) continue;
                if (tight[v] == 0) {
                    in_sol[v] = 1;
                    cw += w[v];
                    for (int u : g.adj_list[v]) tight[u]++;
                    if (cw > best_w) {
                        best_w = cw;
                        best_sol.clear();
                        for (int z = 0; z < n; ++z) if (in_sol[z]) best_sol.push_back(z);
                    }
                    continue;
                }
                rm_l.clear();
                double rm_w = 0.0;
                for (int u : g.adj_list[v]) if (in_sol[u]) { rm_l.push_back(u); rm_w += w[u]; }
                double delta = w[v] - rm_w;
                bool accept = (delta > 0.0);
                if (!accept && rm_l.size() <= 3) {
                    double T = T0 * std::exp(log_ratio * (double(st) / steps));
                    if (U(rng) < std::exp(delta / T)) accept = true;
                }
                if (accept) {
                    for (int u : rm_l) {
                        in_sol[u] = 0;
                        for (int z : g.adj_list[u]) tight[z]--;
                    }
                    in_sol[v] = 1;
                    cw += delta;
                    for (int z : g.adj_list[v]) tight[z]++;
                    // Greedy refill from neighbors of evicted vertices
                    for (int u : rm_l) {
                        for (int z : g.adj_list[u]) {
                            if (!in_sol[z] && tight[z] == 0 && w[z] > 0.0) {
                                in_sol[z] = 1;
                                cw += w[z];
                                for (int q : g.adj_list[z]) tight[q]++;
                            }
                        }
                    }
                    if (cw > best_w + 1e-12) {
                        best_w = cw;
                        best_sol.clear();
                        for (int z = 0; z < n; ++z) if (in_sol[z]) best_sol.push_back(z);
                    }
                }
            }
        }
        return {best_w, best_sol};
    }
};

// Multi-proxy SA: directly maximizes max_j (c_j . m(I)) where c_j are dual vectors in D(G)!
static std::pair<double, std::vector<int>> run_skew_sa(
    const Graph& g,
    const std::vector<std::vector<double>>& proxies,
    int restarts,
    int steps,
    uint64_t seed
) {
    int n = g.n, d = g.last_dim, np = (int)proxies.size();
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<uint8_t> in_sol(n, 0);
    std::vector<int> tight(n, 0), m(d, 0);
    std::vector<double> pval(np, 0.0);
    auto eval_max = [&]() {
        double mx = -1e18;
        for (double x : pval) if (x > mx) mx = x;
        return mx;
    };
    double best_v = -1.0;
    std::vector<int> best_sol;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::vector<int> rm_l;
    rm_l.reserve(32);

    auto toggle_on = [&](int v) {
        in_sol[v] = 1;
        int c = g.last_coord[v];
        m[c]++;
        for (int j = 0; j < np; ++j) pval[j] += proxies[j][c];
        for (int u : g.adj_list[v]) tight[u]++;
    };
    auto toggle_off = [&](int v) {
        in_sol[v] = 0;
        int c = g.last_coord[v];
        m[c]--;
        for (int j = 0; j < np; ++j) pval[j] -= proxies[j][c];
        for (int u : g.adj_list[v]) tight[u]--;
    };

    for (int r = 0; r < restarts; ++r) {
        std::fill(in_sol.begin(), in_sol.end(), 0);
        std::fill(tight.begin(), tight.end(), 0);
        std::fill(m.begin(), m.end(), 0);
        std::fill(pval.begin(), pval.end(), 0.0);
        int pj = r % np;
        std::vector<double> key(n);
        for (int v = 0; v < n; ++v) key[v] = -proxies[pj][g.last_coord[v]] * (0.4 + 1.2 * U(rng));
        std::sort(order.begin(), order.end(), [&](int a, int b) { return key[a] < key[b]; });
        for (int v : order) if (tight[v] == 0) toggle_on(v);
        double cv = eval_max();
        if (cv > best_v) {
            best_v = cv;
            best_sol.clear();
            for (int v = 0; v < n; ++v) if (in_sol[v]) best_sol.push_back(v);
        }
        double T0 = 0.25, T1 = 0.005;
        double log_ratio = std::log(T1 / T0);
        for (int st = 0; st < steps; ++st) {
            int v = rng() % n;
            if (in_sol[v]) continue;
            if (tight[v] == 0) {
                toggle_on(v);
                cv = eval_max();
                if (cv > best_v + 1e-12) {
                    best_v = cv;
                    best_sol.clear();
                    for (int z = 0; z < n; ++z) if (in_sol[z]) best_sol.push_back(z);
                }
                continue;
            }
            rm_l.clear();
            for (int u : g.adj_list[v]) if (in_sol[u]) rm_l.push_back(u);
            if (rm_l.size() > 3) continue;
            int vc = g.last_coord[v];
            double nv = -1e18;
            for (int j = 0; j < np; ++j) {
                double x = pval[j] + proxies[j][vc];
                for (int u : rm_l) x -= proxies[j][g.last_coord[u]];
                if (x > nv) nv = x;
            }
            double delta = nv - cv;
            double T = T0 * std::exp(log_ratio * (double(st) / steps));
            if (delta > 0.0 || U(rng) < std::exp(delta / T)) {
                for (int u : rm_l) toggle_off(u);
                toggle_on(v);
                for (int u : rm_l) {
                    for (int z : g.adj_list[u]) {
                        if (!in_sol[z] && tight[z] == 0) toggle_on(z);
                    }
                }
                cv = eval_max();
                if (cv > best_v + 1e-12) {
                    best_v = cv;
                    best_sol.clear();
                    for (int z = 0; z < n; ++z) if (in_sol[z]) best_sol.push_back(z);
                }
            }
        }
    }
    return {best_v, best_sol};
}

static std::vector<double> parse_doubles(const std::string& s) {
    std::vector<double> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) if (!tok.empty()) out.push_back(std::stod(tok));
    return out;
}

int main(int argc, char** argv) {
    std::string graph_name = "c7_3_cb7";
    std::string mode = "mis";
    int threads = 8;
    double seconds = 10.0;
    int sa = 0, sb = 1, sc = 3;
    int restarts = 8;
    int steps = 200000;
    std::string weights_str;
    std::string proxies_str;  // semicolon-separated comma lists

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--graph" && i + 1 < argc) graph_name = argv[++i];
        else if (a == "--mode" && i + 1 < argc) mode = argv[++i];
        else if (a == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--seconds" && i + 1 < argc) seconds = std::stod(argv[++i]);
        else if (a == "--shift" && i + 3 < argc) { sa = std::stoi(argv[++i]); sb = std::stoi(argv[++i]); sc = std::stoi(argv[++i]); }
        else if (a == "--restarts" && i + 1 < argc) restarts = std::stoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = std::stoi(argv[++i]);
        else if (a == "--weights" && i + 1 < argc) weights_str = argv[++i];
        else if (a == "--proxies" && i + 1 < argc) proxies_str = argv[++i];
    }

    Graph g = build_graph(graph_name, sa, sb, sc);
    std::mutex mtx;
    double gbest_score = -1.0;
    std::vector<int> gbest_sol;

    auto t0 = std::chrono::steady_clock::now();
    auto deadline = t0 + std::chrono::duration<double>(seconds);

    if (mode == "mis") {
        std::vector<std::thread> pool;
        std::atomic<int> gbest_sz{0};
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t]() {
                ARWSolver sv(g, 0x9e3779b97f4a7c15ULL ^ (uint64_t(t + 1) * 1315423911ULL) ^
                                     uint64_t(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
                sv.reset_random();
                int stall = 0;
                int round = 0;
                while (std::chrono::steady_clock::now() < deadline) {
                    while (sv.try_1_2_swap()) {}
                    if ((int)sv.sol.size() > gbest_sz.load(std::memory_order_relaxed)) {
                        std::lock_guard<std::mutex> lk(mtx);
                        if ((int)sv.sol.size() > (int)gbest_sol.size()) {
                            if (!verify_is(g, sv.sol)) { std::cerr << "BUG: invalid IS!\n"; std::exit(2); }
                            gbest_sol = sv.sol;
                            gbest_sz.store((int)gbest_sol.size(), std::memory_order_relaxed);
                            gbest_score = (double)gbest_sol.size();
                            print_sol(graph_name + ":mis", gbest_score, g, gbest_sol);
                            stall = 0;
                        }
                    }
                    // Try occasional (2,x) swap
                    if (round % 3 == 0 && sv.try_2_x_swap(16)) {
                        stall = 0;
                        continue;
                    }
                    stall++;
                    if (stall > 120) {
                        sv.reset_random();
                        stall = 0;
                    } else {
                        int k = 1 + (sv.rng() % (stall > 40 ? 6 : 3));
                        sv.perturb(k);
                    }
                    round++;
                }
            });
        }
        for (auto& th : pool) th.join();
    } else if (mode == "mwis") {
        auto lw = parse_doubles(weights_str);
        if ((int)lw.size() != g.last_dim) {
            std::cerr << "Weight dim mismatch: got " << lw.size() << " expected " << g.last_dim << "\n";
            return 1;
        }
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t]() {
                uint64_t seed = 0x517cc1b727220a95ULL ^ (uint64_t(t + 1) * 2654435761ULL) ^
                                uint64_t(std::chrono::high_resolution_clock::now().time_since_epoch().count());
                MWISSolver sv(g, lw, seed);
                while (std::chrono::steady_clock::now() < deadline) {
                    auto [scv, sol] = sv.run(restarts, steps);
                    if (scv > gbest_score + 1e-12) {
                        std::lock_guard<std::mutex> lk(mtx);
                        if (scv > gbest_score + 1e-12) {
                            if (!verify_is(g, sol)) { std::cerr << "BUG: invalid IS!\n"; std::exit(2); }
                            gbest_score = scv;
                            gbest_sol = sol;
                            print_sol(graph_name + ":mwis", gbest_score, g, gbest_sol);
                        }
                    }
                }
            });
        }
        for (auto& th : pool) th.join();
    } else if (mode == "skew") {
        std::vector<std::vector<double>> proxies;
        std::stringstream ss(proxies_str);
        std::string item;
        while (std::getline(ss, item, ';')) {
            if (!item.empty()) {
                auto v = parse_doubles(item);
                if ((int)v.size() != g.last_dim) {
                    std::cerr << "Proxy dim mismatch\n";
                    return 1;
                }
                proxies.push_back(v);
            }
        }
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t]() {
                uint64_t seed = 0xd6e8feb86659fd93ULL ^ (uint64_t(t + 1) * 11400714819323198485ULL) ^
                                uint64_t(std::chrono::high_resolution_clock::now().time_since_epoch().count());
                while (std::chrono::steady_clock::now() < deadline) {
                    auto [scv, sol] = run_skew_sa(g, proxies, restarts, steps, seed++);
                    if (scv > gbest_score + 1e-12) {
                        std::lock_guard<std::mutex> lk(mtx);
                        if (scv > gbest_score + 1e-12) {
                            if (!verify_is(g, sol)) { std::cerr << "BUG: invalid IS!\n"; std::exit(2); }
                            gbest_score = scv;
                            gbest_sol = sol;
                            print_sol(graph_name + ":skew", gbest_score, g, gbest_sol);
                        }
                    }
                }
            });
        }
        for (auto& th : pool) th.join();
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }

    auto dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "DONE " << graph_name << " mode=" << mode << " elapsed=" << dt
              << "s best_size=" << gbest_sol.size() << " best_score=" << gbest_score << std::endl;
    return 0;
}
