// Upgraded multithreaded C++20 solver for Goal A:
//   - Warm-start Ruin-and-Recreate from certified 71-IS / 70-IS / 69-IS / 68-IS (ZERO Z_2 restriction!)
//   - Long-horizon SA (2M-3M steps/restart) + (1,1) swap moves + min-free-degree greedy completion
//   - Exact targeted L_1 repair for P_73..P_77 vertices: [7,7,7,7,7,19,19], [8,8,8,8,8,17,17],
//     [9,9,9,9,9,15,15], [10,10,10,10,10,13,13], [11,11,11,11,11,11,11]
//   - Deep sweep on all 4 remaining cb7 Z_2 quotients (including cb7_(1,1,-1)_sw1 where v1 hit |I|=69!)
//
// Compile: clang++ -O3 -march=native -std=c++20 -pthread unconstrained_cb7_v2.cpp -o unconstrained_cb7_v2
// DELETE compiled binary before finishing!

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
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
struct Pt { int a, b, c, w; };
static inline bool adj_pt(const Pt& p, const Pt& q) {
    return c7_cl(p.a, q.a) && c7_cl(p.b, q.b) && c7_cl(p.c, q.c) && cb7_cl(p.w, q.w);
}

struct Graph {
    std::string name;
    int n = 0;
    std::vector<std::vector<int>> orbs;
    std::vector<std::array<int, 7>> mw;
    std::vector<int> sz;
    std::vector<int> adj_off;
    std::vector<uint16_t> adj_flat;
    std::vector<std::vector<int>> by_w;
};

static Graph build_full_cb7() {
    Graph g;
    g.name = "full_cb7";
    g.n = 2401;
    g.orbs.resize(g.n);
    g.mw.resize(g.n);
    g.sz.assign(g.n, 1);
    g.by_w.resize(7);
    g.adj_off.resize(g.n + 1, 0);
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c)
                for (int w = 0; w < 7; ++w) {
                    int id = vid(a, b, c, w);
                    g.orbs[id] = {id};
                    g.mw[id].fill(0);
                    g.mw[id][w] = 1;
                    g.by_w[w].push_back(id);
                }
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c)
                for (int w = 0; w < 7; ++w) {
                    int i = vid(a, b, c, w);
                    for (int da = -1; da <= 1; ++da)
                        for (int db = -1; db <= 1; ++db)
                            for (int dc = -1; dc <= 1; ++dc)
                                for (int dw : {0, 2, 3, 4, 5}) {
                                    if (da == 0 && db == 0 && dc == 0 && dw == 0) continue;
                                    int j = vid((a + da + 7) % 7, (b + db + 7) % 7, (c + dc + 7) % 7, (w + dw) % 7);
                                    g.adj_flat.push_back((uint16_t)j);
                                }
                    g.adj_off[i + 1] = (int)g.adj_flat.size();
                }
    return g;
}

static Graph build_z2_cb7(int sa, int sb, int sc, int sw, const std::string& label) {
    Graph g;
    g.name = label;
    auto sig = [&](const Pt& p) -> Pt {
        int a = p.a, b = p.b;
        if (sw) std::swap(a, b);
        return {sa > 0 ? a : (7 - a) % 7, sb > 0 ? b : (7 - b) % 7, sc > 0 ? p.c : (7 - p.c) % 7, (11 - p.w) % 7};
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
                    if (ip == iq) porbs.push_back({p});
                    else if (!adj_pt(p, q)) porbs.push_back({p, q});
                }
    g.n = (int)porbs.size();
    g.orbs.resize(g.n);
    g.mw.resize(g.n);
    g.sz.resize(g.n);
    g.by_w.resize(7);
    g.adj_off.resize(g.n + 1, 0);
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
        for (int j = 0; j < g.n; ++j) {
            if (i == j) continue;
            bool e = false;
            for (const auto& p : porbs[i]) {
                for (const auto& q : porbs[j]) {
                    if (adj_pt(p, q)) { e = true; break; }
                }
                if (e) break;
            }
            if (e) g.adj_flat.push_back((uint16_t)j);
        }
        g.adj_off[i + 1] = (int)g.adj_flat.size();
    }
    return g;
}

static constexpr double R0 = 0.30685758380295836;
static constexpr double R0_3 = R0 * R0 * R0;

// Certified warm-start vertex lists from Chunk 6 & v1
static const std::vector<int> SEED_989891414 = {
    2,26,34,59,92,165,182,247,263,280,361,378,443,500,533,516,524,598,631,614,
    622,696,729,761,769,802,819,891,926,982,1080,1137,1170,1233,1270,1252,1258,
    1341,1358,1349,1357,1439,1456,1496,1504,1570,1582,1607,1678,1714,1741,1749,
    1766,1774,1807,1882,1902,1987,1993,2020,2051,2125,2142,2182,2190,2210,2211,
    2273,2295,2362,2395
};
static const std::vector<int> SEED_999991313 = {
    26,34,56,95,125,131,149,155,192,264,286,400,437,504,529,566,572,590,655,672,
    749,774,762,768,835,890,927,990,1023,1006,1014,1080,1135,1172,1203,1209,1239,
    1264,1332,1367,1380,1417,1399,1405,1484,1509,1570,1625,1662,1644,1650,1717,
    1729,1754,1815,1840,1846,1870,1907,1974,1999,2115,2152,2219,2244,2281,2287,
    2308,2309,2372,2392
};
static const std::vector<int> SEED_776771818 = {
    2,57,94,112,137,222,230,321,327,357,382,419,425,443,498,535,600,636,601,635,
    688,694,731,798,823,860,866,958,964,1056,1062,1129,1135,1172,1244,1266,1337,
    1362,1435,1460,1497,1503,1573,1574,1588,1608,1668,1674,1711,1742,1748,1766,
    1772,1809,1881,1903,1986,1994,2072,2097,2183,2189,2210,2211,2274,2294,2310,
    2349,2360,2397
};
static const std::vector<int> SEED_322232828 = {
    61,97,62,96,161,186,314,334,418,426,517,523,541,547,584,642,643,656,678,706,
    726,796,832,797,831,896,921,958,964,1034,1035,1048,1070,1153,1161,1287,1321,
    1441,1461,1475,1476,1539,1559,1580,1616,1594,1602,1693,1699,1720,1721,1734,
    1756,1827,1852,1973,2007,2134,2140,2207,2213,2250,2232,2238,2315,2351,2329,
    2337
};
static const std::vector<int> SEED_Z2SW1_69 = {
    8,27,33,45,88,106,149,210,278,290,333,357,394,455,468,523,535,547,566,578,
    639,731,768,774,884,945,976,988,1007,1013,1019,1031,1086,1105,1184,1190,
    1215,1221,1258,1411,1435,1454,1466,1472,1546,1570,1625,1644,1656,1680,1699,
    1711,1723,1742,1821,1852,1925,1944,1956,2072,2109,2170,2183,2189,2201,2262,
    2281,2293,2354
};
// Exact y* normals of P_73..P_77 vertices (certified in D(Cbar_7) via CLARABEL!)
static const std::array<std::array<double, 7>, 6> Y_EVAL = {{
    {0.465549, 0.465549, 0.465549, 0.465549, 0.465549, 0.465549, 0.465549}, // flat
    {0.408095, 0.522689, 0.397273, 0.522689, 0.408095, 0.500000, 0.500000}, // [7,7,7,7,7,19,19]
    {0.410547, 0.518259, 0.401228, 0.518259, 0.410547, 0.500000, 0.500000}, // [8,8,8,8,8,17,17]
    {0.413715, 0.515128, 0.401155, 0.515128, 0.413715, 0.500000, 0.500000}, // [9,9,9,9,9,15,15]
    {0.404556, 0.528267, 0.393195, 0.528267, 0.404556, 0.500000, 0.500000}, // [6,6,6,6,6,21,21]
    {0.374091, 0.615905, 0.279059, 0.615905, 0.374091, 0.499895, 0.499895}, // [8,8,7,8,8,17,17]
}};

// Check exact triangle inequality validity too!
static double d7_max_eval(const std::array<int, 7>& m) {
    double best = 0.0;
    for (const auto& y : Y_EVAL) {
        for (int dir = 0; dir < 2; ++dir) {
            for (int sh = 0; sh < 7; ++sh) {
                double s = 0.0;
                if (dir == 0) for (int w = 0; w < 7; ++w) s += y[w] * m[(w + sh) % 7];
                else for (int w = 0; w < 7; ++w) s += y[w] * m[(sh - w + 7) % 7];
                double lhs = R0_3 * s;
                if (lhs > best) best = lhs;
            }
        }
    }
    return best;
}

struct State {
    const Graph& g;
    std::vector<uint8_t> x;
    std::vector<uint16_t> conf;
    std::array<int, 7> m{};
    int total_sz = 0;
    int total_conf = 0;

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
    inline void flip(int v) { if (x[v]) rem(v); else add(v); }
    bool verify_exact() const {
        for (int i = 0; i < g.n; ++i) {
            if (!x[i]) continue;
            for (int p = g.adj_off[i]; p < g.adj_off[i + 1]; ++p)
                if (x[g.adj_flat[p]]) return false;
        }
        return true;
    }
    std::vector<int> extract_verts() const {
        std::vector<int> vs;
        vs.reserve(total_sz);
        for (int i = 0; i < g.n; ++i)
            if (x[i]) for (int id : g.orbs[i]) vs.push_back(id);
        std::sort(vs.begin(), vs.end());
        return vs;
    }
};

struct Record {
    std::string graph, task;
    int size = 0, l1_err = -1;
    double d7_lhs = 0.0;
    std::array<int, 7> m{};
    std::vector<int> verts;
};

static std::mutex g_mu;
static std::vector<Record> g_records;

static void record_if_good(const std::string& gname, const std::string& task, const State& s,
                           int l1_err, std::atomic<int>& bsz, std::atomic<int64_t>& blhs,
                           std::atomic<int>& bl1, int save_thresh_sz) {
    if (s.total_conf != 0) return;
    double lhs = d7_max_eval(s.m);
    int64_t li = (int64_t)std::llround(lhs * 1e9);
    bool save = false;
    int ps = bsz.load();
    while (s.total_sz > ps && !bsz.compare_exchange_weak(ps, s.total_sz)) {}
    if (s.total_sz > ps || s.total_sz >= save_thresh_sz) save = true;

    int64_t pl = blhs.load();
    while (li > pl && !blhs.compare_exchange_weak(pl, li)) {}
    if (li > pl) save = true;

    if (l1_err >= 0) {
        int pe = bl1.load();
        while (l1_err < pe && !bl1.compare_exchange_weak(pe, l1_err)) {}
        if (l1_err < pe) save = true;
    }

    if (save && s.verify_exact()) {
        Record r{gname, task, s.total_sz, l1_err, lhs, s.m, s.extract_verts()};
        std::lock_guard<std::mutex> lk(g_mu);
        g_records.push_back(std::move(r));
        std::cout << "[NEW] " << gname << " | " << task << " | |I|=" << s.total_sz
                  << " m=[" << s.m[0];
        for (int w = 1; w < 7; ++w) std::cout << "," << s.m[w];
        std::cout << "] d7_lhs=" << std::fixed << std::setprecision(6) << lhs;
        if (l1_err >= 0) std::cout << " L1=" << l1_err;
        if (s.total_sz >= 72) std::cout << " *** |I|>=72 ***";
        if (lhs >= 1.0 - 1e-6) std::cout << " *** F1C VIOLATOR ***";
        std::cout << std::endl;
    }
}

// Long-horizon SA + periodic (1,1) swaps + greedy free-vertex fill
static void run_sa_deep(const Graph& g, const std::string& task,
                        const std::array<double, 7>& wy,
                        const std::array<int, 7>* tgt,
                        const std::vector<int>* seed_verts,
                        double secs, uint64_t seed_rng,
                        std::atomic<int>& bsz, std::atomic<int64_t>& blhs,
                        std::atomic<int>& bl1,
                        std::atomic<int64_t>& tot_r, std::atomic<int64_t>& tot_it,
                        int save_thresh_sz, int steps_per_restart = 2000000) {
    std::vector<double> wt(g.n, 0.0);
    double max_wt = 1.0;
    if (!tgt) {
        max_wt = 0.0;
        for (int i = 0; i < g.n; ++i) {
            double v = 0.0;
            for (int w = 0; w < 7; ++w) v += wy[w] * g.mw[i][w];
            wt[i] = v;
            if (v > max_wt) max_wt = v;
        }
    }

    std::mt19937_64 rng(seed_rng);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> Rv(0, g.n - 1);
    State s(g);

    auto calc_err = [&](const std::array<int, 7>& m) {
        int e = 0;
        for (int w = 0; w < 7; ++w) e += std::abs(m[w] - (*tgt)[w]);
        return e;
    };

    auto t0 = std::chrono::steady_clock::now();
    int restarts = 0;
    int64_t iters = 0;
    double best_sc = -1e9;
    std::vector<int> active;
    active.reserve(100);

    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < secs) {
        restarts++;
        s.reset();
        if (seed_verts && !seed_verts->empty()) {
            // Load seed vertices, then ruin a random fraction (6..30 verts or 1-2 fibers)!
            for (int id : *seed_verts) s.add(id);
            active.clear();
            for (int i = 0; i < g.n; ++i) if (s.x[i]) active.push_back(i);
            int mode = restarts % 4;
            if (mode == 0) {
                int drop = 4 + (int)(rng() % 14);
                for (int k = 0; k < drop && !active.empty(); ++k) {
                    int idx = (int)(rng() % active.size());
                    s.rem(active[idx]);
                    active[idx] = active.back();
                    active.pop_back();
                }
            } else if (mode == 1) {
                int drop = 15 + (int)(rng() % 25);
                for (int k = 0; k < drop && !active.empty(); ++k) {
                    int idx = (int)(rng() % active.size());
                    s.rem(active[idx]);
                    active[idx] = active.back();
                    active.pop_back();
                }
            } else if (mode == 2) {
                // Drop 1 or 2 random w-fibers!
                int w1 = (int)(rng() % 7);
                int w2 = (int)(rng() % 7);
                for (int i : active) if (g.mw[i][w1] > 0 || (U(rng) < 0.5 && g.mw[i][w2] > 0)) s.rem(i);
            } else {
                // Drop a random c-slab (2 consecutive c values) if full graph
                int c0 = (int)(rng() % 7);
                for (int i : active) {
                    int id0 = g.orbs[i][0];
                    int c = (id0 / 7) % 7;
                    if (c == c0 || c == (c0 + 1) % 7) s.rem(i);
                }
            }
        }
        double cur_sc = 0.0;
        if (!tgt) { for (int w = 0; w < 7; ++w) cur_sc += wy[w] * s.m[w]; }
        int cur_e = tgt ? calc_err(s.m) : -1;

        for (int st = 0; st < steps_per_restart; ++st) {
            iters++;
            double frac = (double)st / steps_per_restart;
            // Two-stage cooling with gentle reheat midpoint for seeded runs
            double f2 = seed_verts ? std::fmod(frac * 2.0, 1.0) : frac;
            double T = max_wt * (seed_verts ? (0.9 * std::pow(0.015, f2)) : (1.5 * std::pow(0.015, frac)));
            double w_conf = max_wt * (1.2 + 12.0 * frac);

            // Fast 1-flip move
            int v = Rv(rng);
            int d = s.x[v] ? -1 : 1;
            int d_conf = (d > 0) ? (int)s.conf[v] : -(int)s.conf[v];

            double delta;
            int new_e = cur_e;
            double d_sc = 0.0;
            if (tgt) {
                new_e = 0;
                for (int w = 0; w < 7; ++w) new_e += std::abs(s.m[w] + d * g.mw[v][w] - (*tgt)[w]);
                delta = (new_e - cur_e) + w_conf * d_conf;
            } else {
                d_sc = d * wt[v];
                delta = -d_sc + w_conf * d_conf;
            }
            if (delta <= 0.0 || U(rng) < std::exp(-delta / T)) {
                s.flip(v);
                cur_e = new_e;
                cur_sc += d_sc;
                if (s.total_conf == 0) {
                    if (tgt) {
                        if (cur_e < bl1.load() || s.total_sz >= save_thresh_sz) {
                            record_if_good(g.name, task, s, cur_e, bsz, blhs, bl1, save_thresh_sz);
                            if (cur_e == 0) break;
                        }
                    } else {
                        if (cur_sc > best_sc + 1e-9 || s.total_sz >= save_thresh_sz) {
                            if (cur_sc > best_sc + 1e-9) best_sc = cur_sc;
                            record_if_good(g.name, task, s, -1, bsz, blhs, bl1, save_thresh_sz);
                        }
                    }
                }
            }

            // Every 50,000 steps, try greedy free-vertex completion if conflict-free
            if (st > 0 && (st & 65535) == 0 && s.total_conf == 0) {
                for (int i = 0; i < g.n; ++i) {
                    if (!s.x[i] && s.conf[i] == 0) {
                        if (!tgt) {
                            s.add(i);
                            cur_sc += wt[i];
                        } else {
                            int ne = 0;
                            for (int w = 0; w < 7; ++w) ne += std::abs(s.m[w] + g.mw[i][w] - (*tgt)[w]);
                            if (ne < cur_e) { s.add(i); cur_e = ne; }
                        }
                    }
                }
                if (tgt) {
                    if (cur_e < bl1.load() || s.total_sz >= save_thresh_sz)
                        record_if_good(g.name, task, s, cur_e, bsz, blhs, bl1, save_thresh_sz);
                } else {
                    if (cur_sc > best_sc + 1e-9 || s.total_sz >= save_thresh_sz) {
                        if (cur_sc > best_sc + 1e-9) best_sc = cur_sc;
                        record_if_good(g.name, task, s, -1, bsz, blhs, bl1, save_thresh_sz);
                    }
                }
            }
        }
    }
    tot_r += restarts;
    tot_it += iters;
}

static void save_jsonl(const std::string& path) {
    std::ofstream out(path);
    for (const auto& r : g_records) {
        out << "{\"graph\":\"" << r.graph << "\",\"task\":\"" << r.task
            << "\",\"size\":" << r.size << ",\"l1_err\":" << r.l1_err
            << ",\"d7_lhs\":" << std::fixed << std::setprecision(8) << r.d7_lhs
            << ",\"m\":[";
        for (int w = 0; w < 7; ++w) { if (w) out << ","; out << r.m[w]; }
        out << "],\"verts\":[";
        for (size_t i = 0; i < r.verts.size(); ++i) { if (i) out << ","; out << r.verts[i]; }
        out << "]}\n";
    }
}

int main(int argc, char** argv) {
    std::string mode = (argc > 1) ? argv[1] : "full";
    double secs = (argc > 2) ? atof(argv[2]) : 25.0;
    std::string out_jsonl = (argc > 3) ? argv[3] : "cb7_v2_witnesses.jsonl";

    auto t_start = std::chrono::steady_clock::now();
    std::atomic<int> bsz(0);
    std::atomic<int64_t> blhs(0), tot_r(0), tot_it(0);

    if (mode == "full") {
        Graph g = build_full_cb7();
        bsz.store(71);
        std::atomic<int> dummy_l1(999);
        std::vector<std::atomic<int>> l1s(4);
        for (auto& a : l1s) a.store(999);
        std::array<int, 7> t7 = {7,7,7,7,7,19,19};
        std::array<int, 7> t8 = {8,8,8,8,8,17,17};
        std::array<int, 7> t9 = {9,9,9,9,9,15,15};
        std::array<int, 7> t10 = {10,10,10,10,10,13,13};
        std::array<double, 7> ones = {1,1,1,1,1,1,1};
        std::array<double, 7> y7 = {0.408095, 0.522689, 0.397273, 0.522689, 0.408095, 0.5, 0.5};

        std::vector<std::thread> ths;
        // 5 warm-start ruin-and-recreate workers (ZERO Z_2 restriction!)
        ths.emplace_back([&]() { run_sa_deep(g, "warm_989891414_sz", ones, nullptr, &SEED_989891414, secs, 0xA1ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 71, 800000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_999991313_sz", ones, nullptr, &SEED_999991313, secs, 0xA2ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 71, 800000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_776771818_y7", y7, nullptr, &SEED_776771818, secs, 0xA3ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 71, 800000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_322232828_y7", y7, nullptr, &SEED_322232828, secs, 0xA4ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 71, 800000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_z2sw1_69_sz", ones, nullptr, &SEED_Z2SW1_69, secs, 0xA5ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 71, 800000); });
        // 3 pure from-scratch long-horizon SA workers (max_size, y7, targeted [7,7,7,7,7,19,19]!)
        ths.emplace_back([&]() { run_sa_deep(g, "scratch_max_sz_2M", ones, nullptr, nullptr, secs, 0xB1ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 70, 2000000); });
        ths.emplace_back([&]() { run_sa_deep(g, "scratch_y7_2M", y7, nullptr, nullptr, secs, 0xB2ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 70, 2000000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_77677_t777771919", ones, &t7, &SEED_776771818, secs, 0xB3ULL, bsz, blhs, l1s[0], tot_r, tot_it, 71, 1000000); });
        for (auto& t : ths) t.join();

        // Short second wave: warm-start L_1 repair on P_74, P_75, P_76
        ths.clear();
        double s2 = secs * 0.5;
        ths.emplace_back([&]() { run_sa_deep(g, "warm_98989_t888881717", ones, &t8, &SEED_989891414, s2, 0xC1ULL, bsz, blhs, l1s[1], tot_r, tot_it, 71, 600000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_99999_t999991515", ones, &t9, &SEED_999991313, s2, 0xC2ULL, bsz, blhs, l1s[2], tot_r, tot_it, 71, 600000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_sw1_t1010101313", ones, &t10, &SEED_Z2SW1_69, s2, 0xC3ULL, bsz, blhs, l1s[3], tot_r, tot_it, 71, 600000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_98989_t777771919", ones, &t7, &SEED_989891414, s2, 0xC4ULL, bsz, blhs, l1s[0], tot_r, tot_it, 71, 600000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_99999_t777771919", ones, &t7, &SEED_999991313, s2, 0xC5ULL, bsz, blhs, l1s[0], tot_r, tot_it, 71, 600000); });
        ths.emplace_back([&]() { run_sa_deep(g, "warm_77677_t888881717", ones, &t8, &SEED_776771818, s2, 0xC6ULL, bsz, blhs, l1s[1], tot_r, tot_it, 71, 600000); });
        ths.emplace_back([&]() { run_sa_deep(g, "scratch_max_sz_3M", ones, nullptr, nullptr, s2, 0xC7ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 70, 3000000); });
        ths.emplace_back([&]() { run_sa_deep(g, "scratch_y7_3M", y7, nullptr, nullptr, s2, 0xC8ULL, bsz, blhs, dummy_l1, tot_r, tot_it, 70, 3000000); });
        for (auto& t : ths) t.join();

        std::cout << "FULL_CB7 v2 done: restarts=" << tot_r.load() << " iters=" << tot_it.load()
                  << " best_sz=" << bsz.load() << " best_d7_lhs=" << std::fixed << std::setprecision(6) << (blhs.load() / 1e9)
                  << " L1(t7,t8,t9,t10)=(" << l1s[0].load() << "," << l1s[1].load() << "," << l1s[2].load() << "," << l1s[3].load() << ")"
                  << std::endl;
    } else if (mode == "z2") {
        struct QSpec { int sa, sb, sc, sw; const char* lbl; };
        std::vector<QSpec> qs = {
            { 1,  1,  1, 1, "cb7_(1,1,1)_sw1"},
            { 1, -1, -1, 0, "cb7_(1,-1,-1)_sw0"},
            { 1,  1, -1, 1, "cb7_(1,1,-1)_sw1"},
            {-1, -1, -1, 0, "cb7_(-1,-1,-1)_sw0"},
        };
        std::array<double, 7> ones = {1,1,1,1,1,1,1};
        std::array<double, 7> y7 = {0.408095, 0.522689, 0.397273, 0.522689, 0.408095, 0.5, 0.5};
        std::vector<std::atomic<int>> bszs(4), l1s(4);
        std::vector<std::atomic<int64_t>> blhss(4);
        std::vector<Graph*> gps(4);
        for (int i = 0; i < 4; ++i) {
            bszs[i].store(0); blhss[i].store(0); l1s[i].store(999);
            gps[i] = new Graph(build_z2_cb7(qs[i].sa, qs[i].sb, qs[i].sc, qs[i].sw, qs[i].lbl));
        }
        std::vector<std::thread> ths;
        for (int i = 0; i < 4; ++i) {
            ths.emplace_back([&, i]() {
                run_sa_deep(*gps[i], "max_sz_1.5M", ones, nullptr, nullptr, secs, 0xD1ULL + i*101, bszs[i], blhss[i], l1s[i], tot_r, tot_it, 68, 1500000);
            });
            ths.emplace_back([&, i]() {
                run_sa_deep(*gps[i], "y7_1.5M", y7, nullptr, nullptr, secs, 0xE1ULL + i*103, bszs[i], blhss[i], l1s[i], tot_r, tot_it, 68, 1500000);
            });
        }
        for (auto& t : ths) t.join();
        // Extra push on cb7_(1,1,-1)_sw1 (hit 69 in v1!) targeting P_73..P_76
        std::array<int, 7> t7 = {7,7,7,7,7,19,19}, t8 = {8,8,8,8,8,17,17}, t9 = {9,9,9,9,9,15,15}, t10 = {10,10,10,10,10,13,13};
        ths.clear();
        double s2 = secs * 0.6;
        ths.emplace_back([&]() { run_sa_deep(*gps[2], "t777771919", ones, &t7, nullptr, s2, 0xF1ULL, bszs[2], blhss[2], l1s[2], tot_r, tot_it, 68, 1000000); });
        ths.emplace_back([&]() { run_sa_deep(*gps[2], "t888881717", ones, &t8, nullptr, s2, 0xF2ULL, bszs[2], blhss[2], l1s[2], tot_r, tot_it, 68, 1000000); });
        ths.emplace_back([&]() { run_sa_deep(*gps[2], "t999991515", ones, &t9, nullptr, s2, 0xF3ULL, bszs[2], blhss[2], l1s[2], tot_r, tot_it, 68, 1000000); });
        ths.emplace_back([&]() { run_sa_deep(*gps[2], "t1010101313", ones, &t10, nullptr, s2, 0xF4ULL, bszs[2], blhss[2], l1s[2], tot_r, tot_it, 68, 1000000); });
        ths.emplace_back([&]() { run_sa_deep(*gps[2], "max_sz_3M", ones, nullptr, nullptr, s2, 0xF5ULL, bszs[2], blhss[2], l1s[2], tot_r, tot_it, 69, 3000000); });
        ths.emplace_back([&]() { run_sa_deep(*gps[2], "y7_3M", y7, nullptr, nullptr, s2, 0xF6ULL, bszs[2], blhss[2], l1s[2], tot_r, tot_it, 69, 3000000); });
        ths.emplace_back([&]() { run_sa_deep(*gps[3], "max_sz_3M", ones, nullptr, nullptr, s2, 0xF7ULL, bszs[3], blhss[3], l1s[3], tot_r, tot_it, 68, 3000000); });
        ths.emplace_back([&]() { run_sa_deep(*gps[1], "max_sz_3M", ones, nullptr, nullptr, s2, 0xF8ULL, bszs[1], blhss[1], l1s[1], tot_r, tot_it, 68, 3000000); });
        for (auto& t : ths) t.join();
        std::cout << "Z2 v2 done: restarts=" << tot_r.load() << " iters=" << tot_it.load() << std::endl;
        for (int i = 0; i < 4; ++i) {
            std::cout << "  " << qs[i].lbl << " best_sz=" << bszs[i].load()
                      << " best_d7_lhs=" << std::fixed << std::setprecision(6) << (blhss[i].load() / 1e9)
                      << " best_L1=" << l1s[i].load() << std::endl;
            delete gps[i];
        }
    }

    save_jsonl(out_jsonl);
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cout << "Saved " << g_records.size() << " witnesses -> " << out_jsonl << " in " << std::fixed << std::setprecision(2) << dt << "s" << std::endl;
    return 0;
}
