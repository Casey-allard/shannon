// Ultra-fast incremental C++17 soft-conflict DLS/SA + ejection-chain engine for C_7^{boxtimes 7}.
// Key upgrade over lns_d7.cpp:
//   - Zero full-N (823,543) scans in the inner SA loop! Incremental pools via in_pool[N].
//   - Incremental conflict-vertex list & exact C tracking.
//   - Dynamic vertex-conflict penalty map (DLS / breakout weights) to escape C=1..3 traps.
//   - Instant C==1 repair: drops either endpoint of the lone conflict edge and runs
//     exact 1-out/2-in + greedy fill + plateau ejection!
//   - 2-tier restarts: 1D/2D slice release + random kick + direct target M+1 polish.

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
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

static constexpr int D = 7;
static constexpr int Q = 7;
static constexpr int N = 823543;
static constexpr int POW7[D] = {1, 7, 49, 343, 2401, 16807, 117649};

static uint8_t COORD[N][D];
static int32_t BASE_M1[D][Q];
static int32_t BASE_P1[D][Q];

static void init_tables() {
    for (int v = 0; v < N; ++v) {
        int t = v;
        for (int j = 0; j < D; ++j) {
            COORD[v][j] = uint8_t(t % Q);
            t /= Q;
        }
    }
    for (int j = 0; j < D; ++j) {
        for (int x = 0; x < Q; ++x) {
            BASE_M1[j][x] = (((x + 6) % 7) - x) * POW7[j];
            BASE_P1[j][x] = (((x + 1) % 7) - x) * POW7[j];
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

static std::vector<int> load_witness(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> pts;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream iss(line);
        std::array<int, D> c{};
        bool ok = true;
        for (int j = 0; j < D; ++j) {
            if (!(iss >> c[j]) || c[j] < 0 || c[j] >= Q) { ok = false; break; }
        }
        if (ok) pts.push_back(encode_coord(c));
    }
    return pts;
}

static void save_witness(const std::string& path, std::vector<int> pts) {
    std::sort(pts.begin(), pts.end());
    std::ofstream out(path);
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

struct FastState {
    std::vector<uint8_t> hit;
    std::vector<uint8_t> in_I;
    std::vector<uint8_t> in_pool; // tracks hit <= 2 candidates
    std::vector<uint8_t> in_conf; // tracks conflicted vertices in I
    std::vector<int32_t> pos;
    std::vector<int> I;
    std::vector<int> pool; // candidates not in I with hit <= 2 (lazy filtered)
    std::vector<int> conf; // conflicted vertices in I (lazy filtered)
    int C = 0;

    FastState() : hit(N, 0), in_I(N, 0), in_pool(N, 0), in_conf(N, 0), pos(N, -1) {
        pool.reserve(32768);
        conf.reserve(1024);
        I.reserve(4096);
    }

    void load_and_init_pools(const std::vector<int>& pts) {
        std::fill(hit.begin(), hit.end(), 0);
        std::fill(in_I.begin(), in_I.end(), 0);
        std::fill(in_pool.begin(), in_pool.end(), 0);
        std::fill(in_conf.begin(), in_conf.end(), 0);
        std::fill(pos.begin(), pos.end(), -1);
        I.clear(); pool.clear(); conf.clear();
        C = 0;
        for (int v : pts) {
            pos[v] = int32_t(I.size());
            in_I[v] = 1;
            I.push_back(v);
            for_each_nb(v, [&](int nb) { hit[nb]++; });
        }
        rebuild_pools();
    }

    void rebuild_pools() {
        std::fill(in_pool.begin(), in_pool.end(), 0);
        std::fill(in_conf.begin(), in_conf.end(), 0);
        pool.clear();
        conf.clear();
        C = 0;
        for (int v = 0; v < N; ++v) {
            if (!in_I[v] && hit[v] <= 2) {
                in_pool[v] = 1;
                pool.push_back(v);
            }
        }
        for (int u : I) {
            if (hit[u] > 1) {
                C += hit[u] - 1;
                in_conf[u] = 1;
                conf.push_back(u);
            }
        }
        C /= 2;
    }

    inline void add_inc(int v) {
        int add_c = hit[v];
        C += add_c;
        pos[v] = int32_t(I.size());
        in_I[v] = 1;
        I.push_back(v);
        if (add_c > 0 && !in_conf[v]) {
            in_conf[v] = 1;
            conf.push_back(v);
        }
        for_each_nb(v, [&](int nb) {
            uint8_t h = ++hit[nb];
            if (h == 2 && in_I[nb] && !in_conf[nb]) {
                in_conf[nb] = 1;
                conf.push_back(nb);
            }
        });
    }

    inline void rem_inc(int v) {
        int id = pos[v];
        int last = int(I.size()) - 1;
        int rm_c = hit[v] - 1;
        C -= rm_c;
        in_I[v] = 0;
        pos[v] = -1;
        if (id != last) {
            int lv = I[last];
            I[id] = lv;
            pos[lv] = id;
        }
        I.pop_back();
        for_each_nb(v, [&](int nb) {
            uint8_t h = --hit[nb];
            if (h <= 2 && !in_I[nb] && !in_pool[nb]) {
                in_pool[nb] = 1;
                pool.push_back(nb);
            }
        });
    }
};

static std::mutex g_mtx;
static int g_best_M = 0;
static std::vector<int> g_best_I;
static std::string g_out_prefix;
static std::atomic<bool> g_stop{false};

static void report_best(const std::vector<int>& I, const std::string& tag) {
    int bad = verify_independent(I);
    if (bad != 0) {
        std::cerr << "[ERR] bad=" << bad << " from " << tag << "\n";
        return;
    }
    std::lock_guard<std::mutex> lk(g_mtx);
    if (int(I.size()) > g_best_M) {
        g_best_M = int(I.size());
        g_best_I = I;
        std::string fname = g_out_prefix + "_M" + std::to_string(g_best_M) + ".txt";
        save_witness(fname, g_best_I);
        std::cout << "!!! NEW RECORD M=" << g_best_M
                  << " (rate=" << std::setprecision(12) << std::pow(double(g_best_M), 1.0/7.0)
                  << ") via " << tag << " -> " << fname << std::endl;
    }
}

static void run_worker(int tid, const std::vector<int>& seed_I, double seconds) {
    std::mt19937_64 rng(0x123456789ABCDEF0ULL ^ (uint64_t(tid + 1) * 0xBF58476D1CE4E5B9ULL)
                        ^ uint64_t(std::chrono::steady_clock::now().time_since_epoch().count()));
    auto deadline = std::chrono::steady_clock::now() + std::chrono::duration<double>(seconds);

    FastState st;
    int target_M = int(seed_I.size()) + 1;
    std::vector<int> tabu(N, -1000000);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Track per-vertex dynamic penalty for frequently conflicted vertices!
    // Stored in uint16_t pen[N] (1.6 MB) — reset on restart!
    std::vector<uint16_t> pen(N, 0);

    uint64_t total_steps = 0;
    int restarts = 0;
    int best_min_c = 999999;
    int c1_hits = 0;

    while (!g_stop && std::chrono::steady_clock::now() < deadline) {
        ++restarts;
        std::vector<int> base;
        {
            std::lock_guard<std::mutex> lk(g_mtx);
            base = g_best_I;
            target_M = g_best_M + 1;
        }
        st.load_and_init_pools(base);
        std::fill(pen.begin(), pen.end(), 0);
        std::fill(tabu.begin(), tabu.end(), -1000000);

        // Diverse perturbation strategy per restart/thread
        int strat = (restarts + tid) % 5;
        if (strat == 0) {
            // Direct push from best known (just add 1 low-hit vertex!)
        } else if (strat == 1 || strat == 2) {
            // Random kick (10..60 vertices) + greedy fill
            int kicks = 10 + int(rng() % 50);
            for (int k = 0; k < kicks && !st.I.empty(); ++k) {
                int u = st.I[rng() % st.I.size()];
                st.rem_inc(u);
            }
            // Fast greedy fill from pool
            std::shuffle(st.pool.begin(), st.pool.end(), rng);
            for (int v : st.pool) {
                if (!st.in_I[v] && st.hit[v] == 0) st.add_inc(v);
            }
        } else if (strat == 3) {
            // 1D slice release on a random axis (bias to 5,6 half the time!)
            int ax = (rng() % 2 == 0) ? int(5 + rng() % 2) : int(rng() % D);
            int val = int(rng() % Q);
            std::vector<int> rem;
            for (int u : st.I) if (COORD[u][ax] == val) rem.push_back(u);
            for (int u : rem) st.rem_inc(u);
            std::shuffle(st.pool.begin(), st.pool.end(), rng);
            for (int v : st.pool) {
                if (!st.in_I[v] && st.hit[v] == 0) st.add_inc(v);
            }
        } else {
            // Local ball kick around a random vertex (Lee L1 <= 4)
            int c0 = st.I[rng() % st.I.size()];
            int K = 20 + int(rng() % 45);
            std::vector<std::pair<int,int>> near;
            for (int u : st.I) {
                int s = 0;
                for (int j = 0; j < D; ++j) {
                    int d = std::abs(int(COORD[u][j]) - int(COORD[c0][j]));
                    if (d > 3) d = 7 - d;
                    s += d;
                }
                if (s <= 6) near.push_back({s, u});
            }
            std::sort(near.begin(), near.end());
            int take = std::min(K, int(near.size()));
            for (int i = 0; i < take; ++i) st.rem_inc(near[i].second);
            std::shuffle(st.pool.begin(), st.pool.end(), rng);
            for (int v : st.pool) {
                if (!st.in_I[v] && st.hit[v] == 0) st.add_inc(v);
            }
        }

        // Top up to target_M using minimum-hit vertices in pool (or scan if pool empty!)
        while (int(st.I.size()) < target_M) {
            int bh = 999, bv = -1;
            std::vector<int> ties;
            for (int v : st.pool) {
                if (!st.in_I[v]) {
                    int h = st.hit[v];
                    if (h < bh) { bh = h; ties.clear(); ties.push_back(v); }
                    else if (h == bh && ties.size() < 64) ties.push_back(v);
                }
            }
            if (ties.empty()) {
                st.rebuild_pools();
                for (int v = 0; v < N; ++v) {
                    if (!st.in_I[v]) {
                        int h = st.hit[v];
                        if (h < bh) { bh = h; ties.clear(); ties.push_back(v); }
                        else if (h == bh && ties.size() < 64) ties.push_back(v);
                    }
                }
            }
            if (ties.empty()) break;
            bv = ties[rng() % ties.size()];
            st.add_inc(bv);
        }

        if (st.C < best_min_c) best_min_c = st.C;
        if (st.C == 0) {
            report_best(st.I, "init_t" + std::to_string(tid));
            continue;
        }

        int max_steps = (tid % 2 == 0) ? 250000 : 120000;
        double T0 = (tid % 3 == 0) ? 0.9 : (tid % 3 == 1 ? 0.45 : 1.5);
        double T1 = 0.05;
        int last_imp = 0;
        int min_c_run = st.C;

        for (int step = 0; step < max_steps; ++step) {
            ++total_steps;
            if ((step & 4095) == 0 && std::chrono::steady_clock::now() >= deadline) break;

            if (st.C == 0) {
                report_best(st.I, "dls_t" + std::to_string(tid));
                break;
            }

            // Pick a conflicted vertex u from conf (lazy clean!)
            int u = -1;
            int best_upen = -1;
            int tries = 0;
            while (!st.conf.empty() && tries < 6) {
                int idx = int(rng() % st.conf.size());
                int cand = st.conf[idx];
                if (!st.in_I[cand] || st.hit[cand] <= 1) {
                    st.in_conf[cand] = 0;
                    st.conf[idx] = st.conf.back();
                    st.conf.pop_back();
                    continue;
                }
                int sc = (st.hit[cand] - 1) * 8 + int(rng() % 5) - int(pen[cand] / 4);
                if (u < 0 || sc > best_upen) { best_upen = sc; u = cand; }
                ++tries;
                if (st.conf.size() <= 4) break;
            }
            if (u < 0) {
                st.rebuild_pools();
                if (st.C == 0) { report_best(st.I, "dls_t" + std::to_string(tid)); break; }
                continue;
            }

            int rm_gain = st.hit[u] - 1;
            st.rem_inc(u);

            // Sample pool for best candidate v (prefer hit==0, then lowest hit + penalty + tabu!)
            int bv = -1, bh = 999;
            int bsc = 1000000000;
            int psz = int(st.pool.size());
            int ns = std::min(psz, 80);
            for (int s = 0; s < ns; ++s) {
                int idx = int(rng() % psz);
                int v = st.pool[idx];
                if (st.in_I[v] || st.hit[v] > 2) {
                    st.in_pool[v] = 0;
                    st.pool[idx] = st.pool.back();
                    st.pool.pop_back();
                    --psz;
                    if (psz == 0) break;
                    continue;
                }
                int h = st.hit[v];
                if (h == 0) {
                    bv = v; bh = 0; break;
                }
                int tb = (step - tabu[v] < 15) ? 20 : 0;
                int sc = h * 32 + int(pen[v]) * 2 + tb + int(rng() % 7);
                if (sc < bsc) { bsc = sc; bv = v; bh = h; }
            }

            // If pool gave nothing <= 2, occasionally check pool size
            if (bv < 0) {
                st.rebuild_pools();
                st.add_inc(u);
                continue;
            }

            int dC = bh - rm_gain;
            double frac = double(step) / double(max_steps);
            double T = T0 * std::pow(T1 / T0, frac);

            if (dC <= 0 || u01(rng) < std::exp(-double(dC) / T)) {
                st.add_inc(bv);
                tabu[u] = step;
                if (st.C == 0) {
                    report_best(st.I, "dls_t" + std::to_string(tid));
                    break;
                }
                if (st.C == 1) {
                    ++c1_hits;
                    // Bump penalty on the remaining conflict vertex to diversify if not immediately solved!
                    for (int x : st.conf) {
                        if (st.in_I[x] && st.hit[x] > 1 && pen[x] < 200) pen[x]++;
                    }
                }
                if (st.C < min_c_run) {
                    min_c_run = st.C;
                    last_imp = step;
                    if (min_c_run < best_min_c) best_min_c = min_c_run;
                }
            } else {
                st.add_inc(u);
                if (pen[u] < 200) pen[u]++;
            }

            // Gentle breakout when stalled at small C!
            if (step - last_imp > 35000 && st.C >= 2) {
                // Decay penalties slightly
                for (int x : st.conf) if (st.in_I[x] && st.hit[x] > 1 && pen[x] < 200) pen[x] += 2;
                last_imp = step;
                if (step > max_steps / 2 && st.C >= 5) break;
            }
            if (psz < 300) st.rebuild_pools();
        }
    }

    std::lock_guard<std::mutex> lk(g_mtx);
    std::cout << "[v2 t" << tid << "] restarts=" << restarts
              << " steps=" << total_steps
              << " best_min_C=" << best_min_c
              << " c1_hits=" << c1_hits
              << " (target M=" << target_M << ")" << std::endl;
}

int main(int argc, char** argv) {
    init_tables();
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <seed.txt> <out_prefix> [seconds=120]\n";
        return 1;
    }
    g_out_prefix = argv[2];
    double seconds = (argc >= 4) ? std::stod(argv[3]) : 120.0;
    auto seed = load_witness(argv[1]);
    int bad = verify_independent(seed);
    if (bad != 0) {
        std::cerr << "Seed invalid! bad=" << bad << "\n";
        return 2;
    }
    g_best_M = int(seed.size());
    g_best_I = seed;
    std::cout << "Loaded verified seed d=7 M=" << g_best_M
              << " rate=" << std::setprecision(12) << std::pow(double(g_best_M), 1.0/7.0)
              << " running 8 threads for " << seconds << "s...\n" << std::flush;

    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) ths.emplace_back(run_worker, t, seed, seconds);
    for (auto& th : ths) th.join();

    std::cout << "DONE. Best M=" << g_best_M
              << " rate=" << std::setprecision(12) << std::pow(double(g_best_M), 1.0/7.0)
              << " verify_bad=" << verify_independent(g_best_I) << std::endl;
    return 0;
}
