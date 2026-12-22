// Multithreaded C++20 SA / ILS / Tabu / Ejection solver on:
//   1. FULL unconstrained 2,401-vertex C_7^3 ⊠ C̄_7 (ZERO Z_2 restriction!)
//   2. Remaining 4 Z_2 quotients of C_7^3 ⊠ C̄_7:
//      (1,1,1) sw=1 (n=882), (1,-1,-1) (n=1050), (1,1,-1) sw=1 (n=1050), (-1,-1,-1) (n=1134)
//
// Saves ALL best witnesses (with full vertex IDs = ((a*7+b)*7+c)*7+w) as JSON Lines to output path.
// Compile: clang++ -O3 -march=native -std=c++20 -pthread unconstrained_cb7_sa.cpp -o unconstrained_cb7_sa
// DELETE compiled binary before finishing!

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static inline bool c7_cl(int a, int b) {
    int d = (a - b + 7) % 7;
    return d == 0 || d == 1 || d == 6;
}
static inline bool cb7_cl(int a, int b) {
    int d = (a - b + 7) % 7;
    return d == 0 || d == 2 || d == 3 || d == 4 || d == 5;
}
static inline int vid(int a, int b, int c, int w) {
    return ((a * 7 + b) * 7 + c) * 7 + w;
}

struct Pt {
    int a, b, c, w;
};

static inline bool adj_pt(const Pt& p, const Pt& q) {
    return c7_cl(p.a, q.a) && c7_cl(p.b, q.b) && c7_cl(p.c, q.c) && cb7_cl(p.w, q.w);
}

struct Graph {
    std::string name;
    int n = 0;
    std::vector<std::vector<int>> orbs;       // original vertex IDs per node
    std::vector<int> w_of_pt;                 // 0..6 for full graph
    std::vector<std::array<int, 7>> mw;       // multiplicity in fiber w
    std::vector<int> sz;
    std::vector<std::vector<uint16_t>> adj;
    // Flat adjacency for cache speed
    std::vector<int> adj_off;
    std::vector<uint16_t> adj_flat;
    std::vector<std::vector<int>> by_w;       // nodes touching fiber w
};

static Graph build_full_cb7() {
    Graph g;
    g.name = "full_cb7";
    g.n = 2401;
    g.orbs.resize(g.n);
    g.mw.resize(g.n);
    g.sz.assign(g.n, 1);
    g.adj.resize(g.n);
    g.by_w.resize(7);
    std::vector<Pt> pts(g.n);
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c)
                for (int w = 0; w < 7; ++w) {
                    int id = vid(a, b, c, w);
                    pts[id] = {a, b, c, w};
                    g.orbs[id] = {id};
                    g.mw[id].fill(0);
                    g.mw[id][w] = 1;
                    g.by_w[w].push_back(id);
                }
    for (int i = 0; i < g.n; ++i) {
        for (int da = -1; da <= 1; ++da)
            for (int db = -1; db <= 1; ++db)
                for (int dc = -1; dc <= 1; ++dc)
                    for (int dw : {0, 2, 3, 4, 5}) {
                        if (da == 0 && db == 0 && dc == 0 && dw == 0) continue;
                        int j = vid((pts[i].a + da + 7) % 7,
                                    (pts[i].b + db + 7) % 7,
                                    (pts[i].c + dc + 7) % 7,
                                    (pts[i].w + dw) % 7);
                        g.adj[i].push_back((uint16_t)j);
                    }
    }
    g.adj_off.resize(g.n + 1, 0);
    for (int i = 0; i < g.n; ++i) {
        g.adj_off[i + 1] = g.adj_off[i] + (int)g.adj[i].size();
        for (uint16_t j : g.adj[i]) g.adj_flat.push_back(j);
    }
    return g;
}

static Graph build_z2_cb7(int sa, int sb, int sc, int sw, const std::string& label) {
    Graph g;
    g.name = label;
    auto sig = [&](const Pt& p) -> Pt {
        int a = p.a, b = p.b;
        if (sw) std::swap(a, b);
        return {sa > 0 ? a : (7 - a) % 7,
                sb > 0 ? b : (7 - b) % 7,
                sc > 0 ? p.c : (7 - p.c) % 7,
                (11 - p.w) % 7}; // (4 - w) mod 7
    };
    std::vector<int> seen(2401, 0);
    std::vector<std::vector<Pt>> porbs;
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c)
                for (int w = 0; w < 7; ++w) {
                    Pt p{a, b, c, w};
                    int ip = vid(a, b, c, w);
                    if (seen[ip]) continue;
                    Pt q = sig(p);
                    int iq = vid(q.a, q.b, q.c, q.w);
                    seen[ip] = seen[iq] = 1;
                    if (ip == iq) {
                        porbs.push_back({p});
                    } else if (!adj_pt(p, q)) {
                        porbs.push_back({p, q});
                    }
                }
    g.n = (int)porbs.size();
    g.orbs.resize(g.n);
    g.mw.resize(g.n);
    g.sz.resize(g.n);
    g.adj.resize(g.n);
    g.by_w.resize(7);
    for (int i = 0; i < g.n; ++i) {
        g.sz[i] = (int)porbs[i].size();
        g.mw[i].fill(0);
        for (const auto& p : porbs[i]) {
            g.orbs[i].push_back(vid(p.a, p.b, p.c, p.w));
            g.mw[i][p.w]++;
        }
        for (int w = 0; w < 7; ++w)
            if (g.mw[i][w] > 0) g.by_w[w].push_back(i);
    }
    for (int i = 0; i < g.n; ++i) {
        for (int j = i + 1; j < g.n; ++j) {
            bool e = false;
            for (const auto& p : porbs[i]) {
                for (const auto& q : porbs[j]) {
                    if (adj_pt(p, q)) { e = true; break; }
                }
                if (e) break;
            }
            if (e) {
                g.adj[i].push_back((uint16_t)j);
                g.adj[j].push_back((uint16_t)i);
            }
        }
    }
    g.adj_off.resize(g.n + 1, 0);
    for (int i = 0; i < g.n; ++i) {
        g.adj_off[i + 1] = g.adj_off[i] + (int)g.adj[i].size();
        for (uint16_t j : g.adj[i]) g.adj_flat.push_back(j);
    }
    return g;
}

// Compute D_7-max dot product against a bank of extreme points y* in D(Cbar_7)
static constexpr double R0 = 0.30685758380295836;
static constexpr double R0_3 = R0 * R0 * R0;

struct YVec {
    const char* name;
    std::array<double, 7> y;
};

static const std::vector<YVec> Y_BANK = {
    {"flat",        {0.465549, 0.465549, 0.465549, 0.465549, 0.465549, 0.465549, 0.465549}},
    {"skew_1100000",{0.212311, 0.273256, 0.245150, 0.273256, 0.212311, 0.500000, 0.500000}},
    {"skew_1110000",{0.000000, 0.335065, 0.335065, 0.000000, 1.000000, 0.000000, 1.000000}},
    {"skew_1200000",{0.000000, 0.401539, 0.341867, 0.349703, 0.399872, 0.000000, 1.000000}},
    {"m_777771919", {0.408095, 0.522689, 0.397273, 0.522689, 0.408095, 0.500000, 0.500000}},
    {"m_887881717", {0.374091, 0.615905, 0.279059, 0.615905, 0.374091, 0.499895, 0.499895}},
    {"m_888881717", {0.410547, 0.518259, 0.401228, 0.518259, 0.410547, 0.500000, 0.500000}},
    {"m_999991515", {0.413715, 0.515128, 0.401155, 0.515128, 0.413715, 0.500000, 0.500000}},
    {"m_322232828", {0.481750, 0.399206, 0.497010, 0.399206, 0.481750, 0.499958, 0.499958}},
    {"m_666662121", {0.404556, 0.528267, 0.393195, 0.528267, 0.404556, 0.500000, 0.500000}},
    {"m_777771820", {0.295809, 0.573882, 0.408022, 0.439227, 0.543252, 0.318453, 0.680196}},
    {"m_666662022", {0.296975, 0.573593, 0.407525, 0.440665, 0.541072, 0.321045, 0.677965}},
    {"m_555552323", {0.405776, 0.525957, 0.395374, 0.525957, 0.405776, 0.500000, 0.500000}},
    // Extra sharp synthetic extreme points of TH(C_7) with sum <= 3.25884075:
    // Any cyclic shift of a 3-IS indicator (1,0,1,0,1,0,0) has sum 3 <= 3.25884!
    {"ind_1010100", {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0}},
    // Even sharper: (1, 0, 1, 0, 0, 0, 1) -> adjacent pair 6,0 is NOT allowed in TH(C_7)! Wait: 0,2,5 is a 3-IS.
    // Valid pair (0, 2, 4):
    {"ind_1010010", {1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0}},
};

static double d7_max_lhs(const std::array<int, 7>& m, const char** best_y = nullptr) {
    double best = 0.0;
    const char* bn = "";
    for (const auto& yv : Y_BANK) {
        for (int dir = 0; dir < 2; ++dir) {
            for (int sh = 0; sh < 7; ++sh) {
                double s = 0.0;
                if (dir == 0) {
                    for (int w = 0; w < 7; ++w) s += yv.y[w] * m[(w + sh) % 7];
                } else {
                    for (int w = 0; w < 7; ++w) s += yv.y[w] * m[(sh - w + 7) % 7];
                }
                double lhs = R0_3 * s;
                if (lhs > best) { best = lhs; bn = yv.name; }
            }
        }
    }
    if (best_y) *best_y = bn;
    return best;
}

// Fast state helper
struct State {
    const Graph& g;
    std::vector<uint8_t> x;
    std::vector<uint16_t> conf;
    std::array<int, 7> m{};
    int total_sz = 0;
    int total_conf = 0; // sum of conflicting pairs (each counted once)

    explicit State(const Graph& g_) : g(g_), x(g_.n, 0), conf(g_.n, 0) {}

    void reset() {
        std::fill(x.begin(), x.end(), 0);
        std::fill(conf.begin(), conf.end(), 0);
        m.fill(0);
        total_sz = 0;
        total_conf = 0;
    }

    inline void add(int v) {
        if (x[v]) return;
        x[v] = 1;
        total_conf += conf[v];
        total_sz += g.sz[v];
        for (int w = 0; w < 7; ++w) m[w] += g.mw[v][w];
        const int b = g.adj_off[v], e = g.adj_off[v + 1];
        for (int p = b; p < e; ++p) conf[g.adj_flat[p]]++;
    }

    inline void rem(int v) {
        if (!x[v]) return;
        x[v] = 0;
        total_conf -= conf[v];
        total_sz -= g.sz[v];
        for (int w = 0; w < 7; ++w) m[w] -= g.mw[v][w];
        const int b = g.adj_off[v], e = g.adj_off[v + 1];
        for (int p = b; p < e; ++p) conf[g.adj_flat[p]]--;
    }

    inline void flip(int v) {
        if (x[v]) rem(v); else add(v);
    }

    bool verify_exact() const {
        int c = 0;
        for (int i = 0; i < g.n; ++i) {
            if (!x[i]) continue;
            const int b = g.adj_off[i], e = g.adj_off[i + 1];
            for (int p = b; p < e; ++p) {
                if (x[g.adj_flat[p]]) c++;
            }
        }
        return c == 0;
    }

    std::vector<int> extract_verts() const {
        std::vector<int> vs;
        vs.reserve(total_sz);
        for (int i = 0; i < g.n; ++i)
            if (x[i])
                for (int id : g.orbs[i]) vs.push_back(id);
        std::sort(vs.begin(), vs.end());
        return vs;
    }
};

struct Record {
    std::string graph;
    std::string task;
    int size = 0;
    int l1_err = -1;
    double score = 0.0;
    double d7_lhs = 0.0;
    std::string best_y;
    std::array<int, 7> m{};
    std::vector<int> verts;
};

static std::mutex g_mu;
static std::vector<Record> g_records;

static void maybe_record(const std::string& graph_name, const std::string& task,
                         const State& s, double score, int l1_err,
                         std::atomic<int>& best_sz_global,
                         std::atomic<int64_t>& best_lhs_global,
                         std::atomic<int>& best_l1_local,
                         bool force_if_sz_ge_72 = true) {
    if (s.total_conf != 0) return;
    const char* by = "";
    double lhs = d7_max_lhs(s.m, &by);
    int64_t lhs_i = (int64_t)std::llround(lhs * 1e9);

    bool save = false;
    int prev_sz = best_sz_global.load();
    while (s.total_sz > prev_sz && !best_sz_global.compare_exchange_weak(prev_sz, s.total_sz)) {}
    if (s.total_sz > prev_sz || (force_if_sz_ge_72 && s.total_sz >= 72)) save = true;

    int64_t prev_lhs = best_lhs_global.load();
    while (lhs_i > prev_lhs && !best_lhs_global.compare_exchange_weak(prev_lhs, lhs_i)) {}
    if (lhs_i > prev_lhs) save = true;

    if (l1_err >= 0) {
        int prev_l1 = best_l1_local.load();
        while (l1_err < prev_l1 && !best_l1_local.compare_exchange_weak(prev_l1, l1_err)) {}
        if (l1_err < prev_l1) save = true;
    }

    if (save && s.verify_exact()) {
        Record r;
        r.graph = graph_name;
        r.task = task;
        r.size = s.total_sz;
        r.l1_err = l1_err;
        r.score = score;
        r.d7_lhs = lhs;
        r.best_y = by;
        r.m = s.m;
        r.verts = s.extract_verts();
        std::lock_guard<std::mutex> lk(g_mu);
        g_records.push_back(std::move(r));
        std::cout << "[NEW] " << graph_name << " | " << task
                  << " | |I|=" << s.total_sz
                  << " m=[" << s.m[0];
        for (int w = 1; w < 7; ++w) std::cout << "," << s.m[w];
        std::cout << "] d7_lhs=" << std::fixed << std::setprecision(6) << lhs
                  << " (" << by << ")";
        if (l1_err >= 0) std::cout << " L1=" << l1_err;
        if (lhs >= 1.0 - 1e-6) std::cout << " *** F1C KILL CANDIDATE ***";
        std::cout << std::endl;
    }
}

// Weighted greedy fill (noise optional)
static void greedy_fill(State& s, const std::vector<double>& wt, std::mt19937_64& rng, double noise = 0.0) {
    std::vector<int> cands;
    cands.reserve(s.g.n);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    for (int i = 0; i < s.g.n; ++i)
        if (!s.x[i] && s.conf[i] == 0) cands.push_back(i);
    if (cands.empty()) return;
    std::vector<double> key(cands.size());
    for (size_t k = 0; k < cands.size(); ++k) key[k] = wt[cands[k]] + noise * U(rng);
    std::vector<size_t> order(cands.size());
    for (size_t k = 0; k < order.size(); ++k) order[k] = k;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return key[a] > key[b]; });
    for (size_t idx : order) {
        int v = cands[idx];
        if (!s.x[v] && s.conf[v] == 0) s.add(v);
    }
}

// ILS + (1,1)/(1,2)-swap + plateau walk + SA hybrid maximizing weighted sum w^T m(I)
static void run_weighted_ils(const Graph& g, const std::string& task,
                             const std::array<double, 7>& wy,
                             double secs, uint64_t seed,
                             std::atomic<int>& best_sz_global,
                             std::atomic<int64_t>& best_lhs_global,
                             std::atomic<int64_t>& total_restarts,
                             std::atomic<int64_t>& total_iters) {
    std::vector<double> wt(g.n, 0.0);
    double max_wt = 0.0;
    for (int i = 0; i < g.n; ++i) {
        double v = 0.0;
        for (int w = 0; w < 7; ++w) v += wy[w] * g.mw[i][w];
        wt[i] = v;
        if (v > max_wt) max_wt = v;
    }
    double norm = (max_wt > 0) ? max_wt : 1.0;

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> Rv(0, g.n - 1);
    std::atomic<int> dummy_l1(-1);

    State s(g);
    double best_score = 0.0;
    std::vector<uint8_t> best_x(g.n, 0);
    std::vector<int> tabu(g.n, 0);
    std::vector<int> in_list, one_list, two_list;
    in_list.reserve(100);
    one_list.reserve(500);
    two_list.reserve(1000);

    auto t0 = std::chrono::steady_clock::now();
    int iter = 0;
    int restarts = 0;
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < secs) {
        restarts++;
        // Choose mode per restart: alternate ILS-ejection and SA!
        if ((restarts % 3) != 0) {
            // ILS + (1,1)/(1,2) ejection + plateau walk
            s.reset();
            // Optionally seed a random fiber pair or random vertices
            if (restarts % 2 == 0) {
                int w0 = rng() % 7;
                // Add a few random non-conflicting nodes in w0 and (w0+1)%7
                const auto& b0 = g.by_w[w0];
                const auto& b1 = g.by_w[(w0 + 1) % 7];
                for (int k = 0; k < 40; ++k) {
                    int v = (k & 1) ? b0[rng() % b0.size()] : b1[rng() % b1.size()];
                    if (!s.x[v] && s.conf[v] == 0) s.add(v);
                }
            }
            greedy_fill(s, wt, rng, 0.35 * norm);
            double cur_score = 0.0;
            for (int w = 0; w < 7; ++w) cur_score += wy[w] * s.m[w];
            double loc_best = cur_score;
            std::vector<uint8_t> loc_x = s.x;

            int no_imp = 0;
            int max_steps = 8000;
            for (int st = 0; st < max_steps; ++st) {
                iter++;
                // Check free vertices first
                bool added = false;
                for (int i = 0; i < g.n; ++i) {
                    if (!s.x[i] && s.conf[i] == 0) {
                        s.add(i);
                        added = true;
                    }
                }
                if (added) {
                    cur_score = 0.0;
                    for (int w = 0; w < 7; ++w) cur_score += wy[w] * s.m[w];
                }
                if (cur_score > loc_best + 1e-12) {
                    loc_best = cur_score;
                    loc_x = s.x;
                    no_imp = 0;
                    if (loc_best > best_score + 1e-12) {
                        best_score = loc_best;
                        best_x = loc_x;
                        maybe_record(g.name, task, s, cur_score, -1, best_sz_global, best_lhs_global, dummy_l1);
                    } else if (s.total_sz >= 72) {
                        maybe_record(g.name, task, s, cur_score, -1, best_sz_global, best_lhs_global, dummy_l1);
                    }
                } else {
                    no_imp++;
                }

                if (no_imp > 600) {
                    // Perturb: kick k random active vertices (or a whole random fiber) and refill!
                    in_list.clear();
                    for (int i = 0; i < g.n; ++i) if (s.x[i]) in_list.push_back(i);
                    if (!in_list.empty()) {
                        if (U(rng) < 0.25) {
                            int wk = rng() % 7;
                            for (int i : in_list) if (g.mw[i][wk] > 0) s.rem(i);
                        } else {
                            int k = 2 + (rng() % 7);
                            for (int j = 0; j < k && !in_list.empty(); ++j) {
                                int idx = rng() % in_list.size();
                                s.rem(in_list[idx]);
                                in_list[idx] = in_list.back();
                                in_list.pop_back();
                            }
                        }
                    }
                    greedy_fill(s, wt, rng, 0.25 * norm);
                    cur_score = 0.0;
                    for (int w = 0; w < 7; ++w) cur_score += wy[w] * s.m[w];
                    no_imp = 0;
                    continue;
                }

                // Collect (1,1) candidates (conf==1) and (1,2) candidates (conf==2)
                one_list.clear();
                for (int i = 0; i < g.n; ++i) {
                    if (!s.x[i] && s.conf[i] == 1 && tabu[i] <= iter) one_list.push_back(i);
                }
                if (!one_list.empty() && U(rng) < 0.85) {
                    int v = one_list[rng() % one_list.size()];
                    // Find unique active neighbor u
                    int u = -1;
                    const int b = g.adj_off[v], e = g.adj_off[v + 1];
                    for (int p = b; p < e; ++p) {
                        int j = g.adj_flat[p];
                        if (s.x[j]) { u = j; break; }
                    }
                    if (u >= 0) {
                        double delta = wt[v] - wt[u];
                        if (delta >= -1e-9 || U(rng) < 0.25) {
                            s.rem(u);
                            s.add(v);
                            tabu[u] = iter + 7 + (rng() % 12);
                            // Greedily fill any freed vertices!
                            greedy_fill(s, wt, rng, 0.05 * norm);
                            cur_score = 0.0;
                            for (int w = 0; w < 7; ++w) cur_score += wy[w] * s.m[w];
                            continue;
                        }
                    }
                }
                // Try (1,2) ejection (add v with conf==2, remove its 2 conflicts, refill!)
                two_list.clear();
                for (int i = 0; i < g.n; ++i) {
                    if (!s.x[i] && s.conf[i] == 2 && tabu[i] <= iter) two_list.push_back(i);
                }
                if (!two_list.empty()) {
                    int v = two_list[rng() % two_list.size()];
                    int u1 = -1, u2 = -1;
                    const int b = g.adj_off[v], e = g.adj_off[v + 1];
                    for (int p = b; p < e; ++p) {
                        int j = g.adj_flat[p];
                        if (s.x[j]) { if (u1 < 0) u1 = j; else { u2 = j; break; } }
                    }
                    if (u1 >= 0 && u2 >= 0) {
                        s.rem(u1);
                        s.rem(u2);
                        s.add(v);
                        tabu[u1] = iter + 5 + (rng() % 10);
                        tabu[u2] = iter + 5 + (rng() % 10);
                        greedy_fill(s, wt, rng, 0.08 * norm);
                        cur_score = 0.0;
                        for (int w = 0; w < 7; ++w) cur_score += wy[w] * s.m[w];
                    }
                } else {
                    // Remove random vertex and refill
                    in_list.clear();
                    for (int i = 0; i < g.n; ++i) if (s.x[i]) in_list.push_back(i);
                    if (!in_list.empty()) {
                        int u = in_list[rng() % in_list.size()];
                        s.rem(u);
                        tabu[u] = iter + 6;
                        greedy_fill(s, wt, rng, 0.1 * norm);
                        cur_score = 0.0;
                        for (int w = 0; w < 7; ++w) cur_score += wy[w] * s.m[w];
                    }
                }
            }
        } else {
            // Classic Conflict-Penalized SA
            s.reset();
            double cur_score = 0.0;
            int steps = 250000;
            for (int st = 0; st < steps; ++st) {
                iter++;
                double frac = (double)st / steps;
                double T = norm * (1.2 * std::pow(0.025, frac));
                double w_conf = norm * (1.3 + 9.0 * frac);
                int v = Rv(rng);
                int d = s.x[v] ? -1 : 1;
                int d_conf = (d > 0) ? (int)s.conf[v] : -(int)s.conf[v];
                double d_sc = d * wt[v];
                double energy_delta = -d_sc + w_conf * d_conf; // minimize
                if (energy_delta <= 0.0 || U(rng) < std::exp(-energy_delta / T)) {
                    s.flip(v);
                    cur_score += d_sc;
                    if (s.total_conf == 0) {
                        if (cur_score > best_score + 1e-12 || s.total_sz >= 72) {
                            if (cur_score > best_score + 1e-12) best_score = cur_score;
                            maybe_record(g.name, task, s, cur_score, -1, best_sz_global, best_lhs_global, dummy_l1);
                        }
                    }
                }
            }
            // Final repair & greedy fill
            for (int i = 0; i < g.n; ++i)
                if (s.x[i] && s.conf[i] > 0) s.rem(i);
            greedy_fill(s, wt, rng, 0.0);
            cur_score = 0.0;
            for (int w = 0; w < 7; ++w) cur_score += wy[w] * s.m[w];
            if (cur_score > best_score + 1e-12 || s.total_sz >= 72) {
                if (cur_score > best_score + 1e-12) best_score = cur_score;
                maybe_record(g.name, task, s, cur_score, -1, best_sz_global, best_lhs_global, dummy_l1);
            }
        }
    }
    total_restarts += restarts;
    total_iters += iter;
}

// Targeted exact L_1 repair SA (with D_7 shift awareness or fixed target)
static void run_target_sa(const Graph& g, const std::string& task,
                          const std::array<int, 7>& tgt,
                          double secs, uint64_t seed,
                          std::atomic<int>& best_sz_global,
                          std::atomic<int64_t>& best_lhs_global,
                          std::atomic<int>& best_l1_local,
                          std::atomic<int64_t>& total_restarts,
                          std::atomic<int64_t>& total_iters) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> Rv(0, g.n - 1);
    State s(g);

    auto calc_err = [&](const std::array<int, 7>& m) {
        int e = 0;
        for (int w = 0; w < 7; ++w) e += std::abs(m[w] - tgt[w]);
        return e;
    };

    auto t0 = std::chrono::steady_clock::now();
    int restarts = 0;
    int iter = 0;
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < secs) {
        restarts++;
        s.reset();
        int cur_e = calc_err(s.m);
        // Occasionally seed fibers 5 and 6 greedily!
        if (restarts % 2 == 0) {
            for (int w : {5, 6}) {
                const auto& bw = g.by_w[w];
                int goal = tgt[w];
                for (int tries = 0; tries < 200 && s.m[w] < goal; ++tries) {
                    int v = bw[rng() % bw.size()];
                    if (!s.x[v] && s.conf[v] == 0) s.add(v);
                }
            }
            cur_e = calc_err(s.m);
        }
        int steps = 250000;
        for (int st = 0; st < steps; ++st) {
            iter++;
            double frac = (double)st / steps;
            double T = 1.6 * std::pow(0.03, frac);
            double w_conf = 1.8 + 18.0 * frac;
            int v = Rv(rng);
            int d = s.x[v] ? -1 : 1;
            int d_conf = (d > 0) ? (int)s.conf[v] : -(int)s.conf[v];
            int new_e = 0;
            for (int w = 0; w < 7; ++w)
                new_e += std::abs(s.m[w] + d * g.mw[v][w] - tgt[w]);
            double delta = (new_e - cur_e) + w_conf * d_conf;
            if (delta <= 0.0 || U(rng) < std::exp(-delta / T)) {
                s.flip(v);
                cur_e = new_e;
                if (s.total_conf == 0) {
                    if (cur_e < best_l1_local.load() || s.total_sz >= 72) {
                        maybe_record(g.name, task, s, (double)(-cur_e), cur_e,
                                     best_sz_global, best_lhs_global, best_l1_local);
                    }
                    if (cur_e == 0) break;
                }
            }
        }
    }
    total_restarts += restarts;
    total_iters += iter;
}

static void save_jsonl(const std::string& path) {
    std::ofstream out(path);
    for (const auto& r : g_records) {
        out << "{\"graph\":\"" << r.graph << "\",\"task\":\"" << r.task
            << "\",\"size\":" << r.size
            << ",\"l1_err\":" << r.l1_err
            << ",\"d7_lhs\":" << std::fixed << std::setprecision(8) << r.d7_lhs
            << ",\"best_y\":\"" << r.best_y
            << "\",\"m\":[";
        for (int w = 0; w < 7; ++w) { if (w) out << ","; out << r.m[w]; }
        out << "],\"verts\":[";
        for (size_t i = 0; i < r.verts.size(); ++i) { if (i) out << ","; out << r.verts[i]; }
        out << "]}\n";
    }
}

int main(int argc, char** argv) {
    std::string mode = (argc > 1) ? argv[1] : "full";
    double secs_per_worker = (argc > 2) ? atof(argv[2]) : 12.0;
    std::string out_jsonl = (argc > 3) ? argv[3] : "cb7_sa_witnesses.jsonl";

    auto t_start = std::chrono::steady_clock::now();

    if (mode == "full") {
        Graph g = build_full_cb7();
        std::cout << "Built full C_7^3 x Cbar_7: n=" << g.n << " deg=" << g.adj[0].size() << std::endl;

        std::atomic<int> best_sz(71);
        std::atomic<int64_t> best_lhs(0);
        std::atomic<int64_t> tot_restarts(0), tot_iters(0);

        struct WJob {
            const char* name;
            std::array<double, 7> wy;
            double frac;
        };
        std::vector<WJob> wjobs = {
            {"max_size",      {1, 1, 1, 1, 1, 1, 1}, 1.0},
            {"max_size_2",    {1, 1, 1, 1, 1, 1, 1}, 1.0},
            {"y_777771919",   {0.408095, 0.522689, 0.397273, 0.522689, 0.408095, 0.500000, 0.500000}, 1.0},
            {"y_777771820",   {0.295809, 0.573882, 0.408022, 0.439227, 0.543252, 0.318453, 0.680196}, 1.0},
            {"y_666662022",   {0.296975, 0.573593, 0.407525, 0.440665, 0.541072, 0.321045, 0.677965}, 1.0},
            {"y_887881717",   {0.374091, 0.615905, 0.279059, 0.615905, 0.374091, 0.499895, 0.499895}, 1.0},
            {"y_322232828",   {0.481750, 0.399206, 0.497010, 0.399206, 0.481750, 0.499958, 0.499958}, 1.0},
            {"y_skew1200000", {0.0, 0.401539, 0.341867, 0.349703, 0.399872, 0.0, 1.0}, 1.0},
        };
        std::vector<std::thread> ths;
        for (size_t i = 0; i < wjobs.size(); ++i) {
            ths.emplace_back([&, i]() {
                run_weighted_ils(g, wjobs[i].name, wjobs[i].wy, secs_per_worker,
                                 0xC0FFEE1234ULL + i * 99991ULL,
                                 best_sz, best_lhs, tot_restarts, tot_iters);
            });
        }
        for (auto& t : ths) t.join();
        std::cout << "Phase 1 (weighted ILS/SA, 8 threads x " << secs_per_worker << "s): "
                  << "restarts=" << tot_restarts.load() << " iters=" << tot_iters.load()
                  << " best_sz=" << best_sz.load()
                  << " best_d7_lhs=" << std::fixed << std::setprecision(6) << (best_lhs.load() / 1e9)
                  << std::endl;

        // Phase 2: Targeted L_1 minimum-conflict repair for sharp symmetric & asymmetric vectors
        struct TJob {
            const char* name;
            std::array<int, 7> tgt;
        };
        std::vector<TJob> tjobs = {
            {"tgt_999991515", {9, 9, 9, 9, 9, 15, 15}},
            {"tgt_888881717", {8, 8, 8, 8, 8, 17, 17}},
            {"tgt_777771919", {7, 7, 7, 7, 7, 19, 19}},
            {"tgt_777771820", {7, 7, 7, 7, 7, 18, 20}},
            {"tgt_666662121", {6, 6, 6, 6, 6, 21, 21}},
            {"tgt_666662222", {6, 6, 6, 6, 6, 22, 22}},
            {"tgt_666662022", {6, 6, 6, 6, 6, 20, 22}},
            {"tgt_887881717", {8, 8, 7, 8, 8, 17, 17}},
        };
        std::vector<std::atomic<int>> best_l1s(tjobs.size());
        for (auto& a : best_l1s) a.store(999);
        int64_t r0 = tot_restarts.load(), it0 = tot_iters.load();
        ths.clear();
        for (size_t i = 0; i < tjobs.size(); ++i) {
            ths.emplace_back([&, i]() {
                run_target_sa(g, tjobs[i].name, tjobs[i].tgt, secs_per_worker,
                              0xBADBEEF5678ULL + i * 77773ULL,
                              best_sz, best_lhs, best_l1s[i], tot_restarts, tot_iters);
            });
        }
        for (auto& t : ths) t.join();
        std::cout << "Phase 2 (target L_1 repair, 8 threads x " << secs_per_worker << "s): "
                  << "restarts=" << (tot_restarts.load() - r0)
                  << " iters=" << (tot_iters.load() - it0) << std::endl;
        for (size_t i = 0; i < tjobs.size(); ++i) {
            std::cout << "  " << tjobs[i].name << " best_L1=" << best_l1s[i].load() << std::endl;
        }
    } else if (mode == "z2") {
        struct QSpec { int sa, sb, sc, sw; const char* lbl; };
        std::vector<QSpec> qs = {
            { 1,  1,  1, 1, "cb7_(1,1,1)_sw1"},
            { 1, -1, -1, 0, "cb7_(1,-1,-1)_sw0"},
            { 1,  1, -1, 1, "cb7_(1,1,-1)_sw1"},
            {-1, -1, -1, 0, "cb7_(-1,-1,-1)_sw0"},
        };
        std::vector<std::thread> ths;
        std::vector<std::atomic<int>> bsz(qs.size());
        std::vector<std::atomic<int64_t>> blhs(qs.size());
        std::atomic<int64_t> tot_r(0), tot_i(0);
        for (size_t qi = 0; qi < qs.size(); ++qi) {
            bsz[qi].store(0);
            blhs[qi].store(0);
        }
        // Launch 2 threads per quotient (1 max_size, 1 y_777771919/y_777771820)
        for (size_t qi = 0; qi < qs.size(); ++qi) {
            Graph* gp = new Graph(build_z2_cb7(qs[qi].sa, qs[qi].sb, qs[qi].sc, qs[qi].sw, qs[qi].lbl));
            std::cout << "Built " << gp->name << ": n=" << gp->n << std::endl;
            ths.emplace_back([&, qi, gp]() {
                run_weighted_ils(*gp, "max_size", {1,1,1,1,1,1,1}, secs_per_worker,
                                 0x1111ULL + qi * 1013ULL, bsz[qi], blhs[qi], tot_r, tot_i);
            });
            ths.emplace_back([&, qi, gp]() {
                run_weighted_ils(*gp, "y_777771919",
                                 {0.408095, 0.522689, 0.397273, 0.522689, 0.408095, 0.5, 0.5},
                                 secs_per_worker, 0x2222ULL + qi * 2027ULL, bsz[qi], blhs[qi], tot_r, tot_i);
                run_weighted_ils(*gp, "y_777771820",
                                 {0.295809, 0.573882, 0.408022, 0.439227, 0.543252, 0.318453, 0.680196},
                                 secs_per_worker * 0.5, 0x3333ULL + qi * 3037ULL, bsz[qi], blhs[qi], tot_r, tot_i);
                delete gp;
            });
        }
        for (auto& t : ths) t.join();
        std::cout << "Z2 sweep done: restarts=" << tot_r.load() << " iters=" << tot_i.load() << std::endl;
        for (size_t qi = 0; qi < qs.size(); ++qi) {
            std::cout << "  " << qs[qi].lbl << " best_sz=" << bsz[qi].load()
                      << " best_d7_lhs=" << std::fixed << std::setprecision(6) << (blhs[qi].load() / 1e9)
                      << std::endl;
        }
    }

    save_jsonl(out_jsonl);
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cout << "Saved " << g_records.size() << " witnesses -> " << out_jsonl
              << " in " << std::fixed << std::setprecision(2) << dt << "s" << std::endl;
    return 0;
}
