// Slice-exact Min-Conflicts + Edge-Weight DLS (NuMVC/PAWS style) solver
// for exact multiplicity vector m_target in k=4 strong products!
// Maintains EXACTLY m_target[w] vertices in slice w, minimizes weighted
// conflict count until E(I) == 0 (valid independent set!).
//
// Delete compiled binary after running!

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

struct Graph {
    int n = 0;
    int last_dim = 1;
    std::vector<int> last_coord;
    std::vector<std::vector<int>> slice_verts;
    std::vector<std::vector<int>> adj_list;

    void init(int nv, int ldim) {
        n = nv;
        last_dim = ldim;
        last_coord.assign(n, 0);
        slice_verts.assign(ldim, {});
        adj_list.assign(n, {});
    }
    void add_edge(int u, int v) {
        if (u == v) return;
        adj_list[u].push_back(v);
        adj_list[v].push_back(u);
    }
};

static std::array<std::array<int, 8>, 8> make_hb8_closed() {
    const int S8[8] = {0, 1, 3, 4, 5, 8, 13, 16};
    bool qr[17] = {};
    for (int x = 1; x < 17; ++x) qr[(x * x) % 17] = true;
    std::array<std::array<int, 8>, 8> M{};
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            M[i][j] = (i == j) ? 1 : (qr[(S8[i] - S8[j] + 17) % 17] ? 1 : 0);
    return M;
}

static Graph build_graph(const std::string& name) {
    Graph g;
    if (name == "c7_3_cb7") {
        g.init(2401, 7);
        for (int i = 0; i < 2401; ++i) { g.last_coord[i] = i % 7; g.slice_verts[i % 7].push_back(i); }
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
                    int v = ((na * 7 + nb) * 7 + nc) * 7 + ((w + dw) % 7);
                    if (v > u) g.add_edge(u, v);
                }
            }
        }
    } else if (name == "c7_3_hb8") {
        auto hb = make_hb8_closed();
        g.init(2744, 8);
        for (int i = 0; i < 2744; ++i) { g.last_coord[i] = i % 8; g.slice_verts[i % 8].push_back(i); }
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
        for (int i = 0; i < 1715; ++i) { g.last_coord[i] = i % 5; g.slice_verts[i % 5].push_back(i); }
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 7; ++c)
        for (int w = 0; w < 5; ++w) {
            int u = ((a * 7 + b) * 7 + c) * 5 + w;
            for (int da = -1; da <= 1; ++da)
            for (int db = -1; db <= 1; ++db)
            for (int dc = -1; dc <= 1; ++dc)
            for (int dw = -1; dw <= 1; ++dw) {
                int v = ((((a + da + 7) % 7) * 7 + ((b + db + 7) % 7)) * 7 + ((c + dc + 7) % 7)) * 5 + ((w + dw + 5) % 5);
                if (v > u) g.add_edge(u, v);
            }
        }
    } else if (name == "c7_2_cb7") {
        // sanity/calibration graph (343 verts)
        g.init(343, 7);
        for (int i = 0; i < 343; ++i) { g.last_coord[i] = i % 7; g.slice_verts[i % 7].push_back(i); }
        for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
        for (int w = 0; w < 7; ++w) {
            int u = (a * 7 + b) * 7 + w;
            for (int da = -1; da <= 1; ++da)
            for (int db = -1; db <= 1; ++db)
            for (int dw : {0, 2, 3, 4, 5}) {
                int v = (((a + da + 7) % 7) * 7 + ((b + db + 7) % 7)) * 7 + ((w + dw) % 7);
                if (v > u) g.add_edge(u, v);
            }
        }
    } else {
        std::cerr << "Unknown graph: " << name << "\n";
        std::exit(1);
    }
    // Deduplicate adj lists
    for (int u = 0; u < g.n; ++u) {
        auto& al = g.adj_list[u];
        std::sort(al.begin(), al.end());
        al.erase(std::unique(al.begin(), al.end()), al.end());
    }
    return g;
}

static bool verify_is_exact(const Graph& g, const std::vector<int>& sol, const std::vector<int>& m_target) {
    std::vector<uint8_t> mark(g.n, 0);
    std::vector<int> m(g.last_dim, 0);
    for (int v : sol) {
        if (v < 0 || v >= g.n || mark[v]) return false;
        mark[v] = 1;
        m[g.last_coord[v]]++;
    }
    if (m != m_target) return false;
    for (int u : sol)
        for (int v : g.adj_list[u])
            if (mark[v]) return false;
    return true;
}

static std::vector<int> parse_ints(const std::string& s) {
    std::vector<int> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) if (!tok.empty()) out.push_back(std::stoi(tok));
    return out;
}

int main(int argc, char** argv) {
    std::string graph_name = "c7_3_cb7";
    std::string m_str;
    int threads = 8;
    double seconds = 15.0;
    int max_flips = 5000000;
    double noise = 0.04;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--graph" && i + 1 < argc) graph_name = argv[++i];
        else if (a == "--m" && i + 1 < argc) m_str = argv[++i];
        else if (a == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--seconds" && i + 1 < argc) seconds = std::stod(argv[++i]);
        else if (a == "--noise" && i + 1 < argc) noise = std::stod(argv[++i]);
    }
    Graph g = build_graph(graph_name);
    auto m_target = parse_ints(m_str);
    if ((int)m_target.size() != g.last_dim) {
        std::cerr << "m dim mismatch\n"; return 1;
    }

    std::atomic<bool> found{false};
    std::atomic<int> gbest_conf{1000000000};
    std::mutex mtx;
    std::vector<int> found_sol;

    auto t0 = std::chrono::steady_clock::now();
    auto deadline = t0 + std::chrono::duration<double>(seconds);

    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            std::mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ (uint64_t(t + 1) * 2654435761ULL) ^
                                uint64_t(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
            std::uniform_real_distribution<double> U(0.0, 1.0);
            int n = g.n;
            std::vector<uint8_t> in_sol(n, 0);
            std::vector<int> conf(n, 0);       // unweighted conflict count with current sol
            std::vector<int> vpen(n, 1);       // vertex penalty (DLS / PAWS style!)
            std::vector<int> wconf(n, 0);      // weighted conflict count = sum_{u in N(v) cap sol} vpen[u]
            std::vector<int> tabu(n, 0);
            std::vector<int> sol;
            std::vector<int> pos_sol(n, -1);
            std::vector<int> active_slices;
            for (int w = 0; w < g.last_dim; ++w) if (m_target[w] > 0) active_slices.push_back(w);

            auto add_v = [&](int v) {
                in_sol[v] = 1;
                pos_sol[v] = (int)sol.size();
                sol.push_back(v);
                int pv = vpen[v];
                for (int u : g.adj_list[v]) {
                    conf[u]++;
                    wconf[u] += pv;
                }
            };
            auto rm_v = [&](int v) {
                in_sol[v] = 0;
                int p = pos_sol[v];
                int b = sol.back();
                sol[p] = b;
                pos_sol[b] = p;
                sol.pop_back();
                pos_sol[v] = -1;
                int pv = vpen[v];
                for (int u : g.adj_list[v]) {
                    conf[u]--;
                    wconf[u] -= pv;
                }
            };
            auto total_conf = [&]() {
                int s = 0;
                for (int v : sol) s += conf[v];
                return s / 2;
            };

            std::vector<int> bad_verts;
            bad_verts.reserve(128);
            int flip = 0;
            int restart = 0;
            while (!found.load(std::memory_order_relaxed) && std::chrono::steady_clock::now() < deadline) {
                // Random initialization respecting exact m_target!
                sol.clear();
                std::fill(in_sol.begin(), in_sol.end(), 0);
                std::fill(conf.begin(), conf.end(), 0);
                std::fill(vpen.begin(), vpen.end(), 1);
                std::fill(wconf.begin(), wconf.end(), 0);
                std::fill(tabu.begin(), tabu.end(), 0);
                std::fill(pos_sol.begin(), pos_sol.end(), -1);
                for (int w : active_slices) {
                    auto sv = g.slice_verts[w];
                    std::shuffle(sv.begin(), sv.end(), rng);
                    for (int k = 0; k < m_target[w]; ++k) add_v(sv[k]);
                }
                int ec = total_conf();
                int best_ec = ec;
                int stall = 0;
                int local_cap = 200000 + 100000 * (restart % 3);

                for (int st = 0; st < local_cap && !found.load(std::memory_order_relaxed); ++st) {
                    if (ec == 0) {
                        std::lock_guard<std::mutex> lk(mtx);
                        if (!found.load(std::memory_order_relaxed)) {
                            if (!verify_is_exact(g, sol, m_target)) {
                                std::cerr << "BUG: invalid IS!\n"; std::exit(2);
                            }
                            found.store(true, std::memory_order_relaxed);
                            found_sol = sol;
                        }
                        break;
                    }
                    if ((st & 4095) == 0 && std::chrono::steady_clock::now() >= deadline) break;

                    // Pick a conflicted vertex in sol
                    bad_verts.clear();
                    for (int v : sol) if (conf[v] > 0) bad_verts.push_back(v);
                    int u = bad_verts[rng() % bad_verts.size()];
                    int w = g.last_coord[u];
                    const auto& sv = g.slice_verts[w];

                    // Temporarily remove u, pick best replacement v in same slice
                    rm_v(u);
                    int best_v = -1;
                    int best_wc = 1000000000;
                    int nties = 0;
                    if (U(rng) < noise) {
                        // Random move (avoid u)
                        int v = sv[rng() % sv.size()];
                        if (v == u || in_sol[v]) { add_v(u); continue; }
                        best_v = v;
                    } else {
                        for (int v : sv) {
                            if (v == u || in_sol[v]) continue;
                            int wc = wconf[v];
                            if (tabu[v] > flip && conf[v] > 0) continue;
                            if (wc < best_wc) {
                                best_wc = wc;
                                best_v = v;
                                nties = 1;
                            } else if (wc == best_wc) {
                                nties++;
                                if ((rng() % nties) == 0) best_v = v;
                            }
                        }
                        if (best_v == -1) { add_v(u); continue; }
                    }
                    add_v(best_v);
                    tabu[u] = flip + 3 + (rng() % 5);
                    flip++;
                    ec = total_conf();
                    if (ec < best_ec) {
                        best_ec = ec;
                        stall = 0;
                        if (ec < gbest_conf.load(std::memory_order_relaxed)) {
                            std::lock_guard<std::mutex> lk(mtx);
                            if (ec < gbest_conf.load(std::memory_order_relaxed)) {
                                gbest_conf.store(ec, std::memory_order_relaxed);
                            }
                        }
                    } else {
                        stall++;
                        // DLS penalty bump on conflicted vertices when stalling!
                        if ((stall & 15) == 0) {
                            for (int x : bad_verts) {
                                if (in_sol[x] && conf[x] > 0) {
                                    vpen[x]++;
                                    for (int z : g.adj_list[x]) wconf[z]++;
                                }
                            }
                        }
                        if (stall > 15000) break;
                    }
                }
                restart++;
            }
        });
    }
    for (auto& th : pool) th.join();
    auto dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (found.load()) {
        std::cout << "FOUND " << graph_name << " m=[" << m_str << "] elapsed=" << dt << "s verts=[";
        for (size_t i = 0; i < found_sol.size(); ++i) std::cout << (i ? "," : "") << found_sol[i];
        std::cout << "]" << std::endl;
    } else {
        std::cout << "MISS " << graph_name << " m=[" << m_str << "] elapsed=" << dt
                  << "s min_conflicts=" << gbest_conf.load() << std::endl;
    }
    return 0;
}
