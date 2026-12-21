// bohr_d8_builder_v2.cpp
// Tests high-|det|, bad1=0 irreducible b1_pure frames + coupled nonlinear Bohr shells
// on C_7^{boxtimes 8} (Z_7^8, N=5,764,801) with exact center tuning, hyperplane layering,
// tabu + 1-for-2/k ejection chains, and ILS ruin-and-recreate.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr int D = 8;
static constexpr int Q = 7;
static constexpr int N4 = 2401;     // 7^4
static constexpr int N8 = 5764801;  // 7^8
static constexpr int DEG4 = 81;     // 3^4
static constexpr double TWO_PI_OVER_7 = 2.0 * 3.14159265358979323846 / 7.0;

static uint16_t adj4[N4][DEG4];
static uint8_t coord4[N4][4];
static uint16_t deg[N8];
static uint8_t in_S[N8];
static int32_t pos_in_S[N8];
static int32_t tabu_until[N8];
static uint8_t in_mask[N8];
static float bohr_score[N8];
static double cos7[7], sin7[7];

static inline int mod7(int x) {
    int r = x % 7;
    return r < 0 ? r + 7 : r;
}

static void init_tables() {
    for (int r = 0; r < 7; ++r) {
        cos7[r] = std::cos(TWO_PI_OVER_7 * r);
        sin7[r] = std::sin(TWO_PI_OVER_7 * r);
    }
    for (int u = 0; u < N4; ++u) {
        int tmp = u;
        for (int k = 3; k >= 0; --k) {
            coord4[u][k] = static_cast<uint8_t>(tmp % Q);
            tmp /= Q;
        }
    }
    int pow4[4] = {343, 49, 7, 1};
    for (int u = 0; u < N4; ++u) {
        int idx = 0;
        adj4[u][idx++] = static_cast<uint16_t>(u);
        for (int d0 = -1; d0 <= 1; ++d0) {
            int c0 = (coord4[u][0] + d0 + Q) % Q;
            for (int d1 = -1; d1 <= 1; ++d1) {
                int c1 = (coord4[u][1] + d1 + Q) % Q;
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int c2 = (coord4[u][2] + d2 + Q) % Q;
                    for (int d3 = -1; d3 <= 1; ++d3) {
                        if (d0 == 0 && d1 == 0 && d2 == 0 && d3 == 0) continue;
                        int c3 = (coord4[u][3] + d3 + Q) % Q;
                        adj4[u][idx++] = static_cast<uint16_t>(
                            c0 * pow4[0] + c1 * pow4[1] + c2 * pow4[2] + c3 * pow4[3]);
                    }
                }
            }
        }
    }
}

static inline bool is_adj(int u, int v) {
    int hu = u / N4, lu = u % N4;
    int hv = v / N4, lv = v % N4;
    for (int k = 0; k < 4; ++k) {
        int diff = std::abs(int(coord4[hu][k]) - int(coord4[hv][k]));
        if (diff > 1 && diff < 6) return false;
    }
    for (int k = 0; k < 4; ++k) {
        int diff = std::abs(int(coord4[lu][k]) - int(coord4[lv][k]));
        if (diff > 1 && diff < 6) return false;
    }
    return true;
}

struct Solver {
    std::vector<int> S;
    std::mt19937_64 rng;
    std::vector<int> Fbuf;
    uint64_t iter = 0;

    explicit Solver(uint64_t seed) : rng(seed) {
        S.reserve(16000);
        Fbuf.reserve(4096);
        clear();
    }

    void clear() {
        std::fill(deg, deg + N8, 0);
        std::fill(in_S, in_S + N8, 0);
        std::fill(pos_in_S, pos_in_S + N8, -1);
        std::fill(tabu_until, tabu_until + N8, 0);
        S.clear();
        iter = 0;
    }

    inline void add_v(int u) {
        in_S[u] = 1;
        pos_in_S[u] = static_cast<int32_t>(S.size());
        S.push_back(u);
        int h = u / N4, l = u % N4;
        const uint16_t* ah = adj4[h];
        const uint16_t* al = adj4[l];
        for (int i = 0; i < DEG4; ++i) {
            int base = int(ah[i]) * N4;
            for (int j = 0; j < DEG4; ++j) deg[base + al[j]]++;
        }
    }

    inline void rem_v(int u) {
        int p = pos_in_S[u];
        int last = S.back();
        S[p] = last;
        pos_in_S[last] = p;
        S.pop_back();
        pos_in_S[u] = -1;
        in_S[u] = 0;
        int h = u / N4, l = u % N4;
        const uint16_t* ah = adj4[h];
        const uint16_t* al = adj4[l];
        for (int i = 0; i < DEG4; ++i) {
            int base = int(ah[i]) * N4;
            for (int j = 0; j < DEG4; ++j) deg[base + al[j]]--;
        }
    }

    inline void collect_F(int u, bool use_mask) {
        Fbuf.clear();
        int h = u / N4, l = u % N4;
        const uint16_t* ah = adj4[h];
        const uint16_t* al = adj4[l];
        for (int i = 0; i < DEG4; ++i) {
            int base = int(ah[i]) * N4;
            for (int j = 0; j < DEG4; ++j) {
                int v = base + al[j];
                if (deg[v] == 1 && v != u) {
                    if (!use_mask || in_mask[v]) Fbuf.push_back(v);
                }
            }
        }
    }

    int greedy_fill(const std::vector<int>& cands, bool use_mask) {
        int added = 0;
        for (int v : cands) {
            if (deg[v] == 0 && (!use_mask || in_mask[v])) {
                add_v(v);
                added++;
            }
        }
        return added;
    }

    int greedy_fill_full() {
        int added = 0;
        int start = int(rng() % N8);
        for (int off = 0; off < N8; ++off) {
            int v = start + off;
            if (v >= N8) v -= N8;
            if (deg[v] == 0) {
                add_v(v);
                added++;
            }
        }
        return added;
    }

    bool find_pair_in_F(int& a, int& b) {
        int m = static_cast<int>(Fbuf.size());
        if (m < 2) return false;
        if (m <= 180) {
            for (int i = 0; i < m; ++i) {
                for (int j = i + 1; j < m; ++j) {
                    if (!is_adj(Fbuf[i], Fbuf[j])) {
                        a = Fbuf[i]; b = Fbuf[j];
                        return true;
                    }
                }
            }
        } else {
            for (int i = 0; i < 160; ++i) {
                int ii = int(rng() % m);
                for (int j = 0; j < 50; ++j) {
                    int jj = int(rng() % m);
                    if (ii != jj && !is_adj(Fbuf[ii], Fbuf[jj])) {
                        a = Fbuf[ii]; b = Fbuf[jj];
                        return true;
                    }
                }
            }
        }
        return false;
    }

    int try_improve_u(int u, bool use_mask) {
        collect_F(u, use_mask);
        int a = -1, b = -1;
        if (!find_pair_in_F(a, b)) return 0;
        rem_v(u);
        add_v(a);
        add_v(b);
        int gain = 1;
        for (int v : Fbuf) {
            if (deg[v] == 0) {
                add_v(v);
                gain++;
            }
        }
        return gain;
    }

    int tabu_optimize(int max_steps, int tabu_tenure, bool use_mask, bool use_bohr_bias,
                      double time_limit_sec, int& best_size_out, std::vector<int>* best_S_out) {
        auto t0 = std::chrono::steady_clock::now();
        int best_size = static_cast<int>(S.size());
        if (best_S_out) *best_S_out = S;
        int improve_count = 0;

        // Up to 5 full 1-for-2 sweeps
        for (int pass = 0; pass < 5; ++pass) {
            int gained = 0;
            for (int k = 0; k < static_cast<int>(S.size()); ++k) {
                int g = try_improve_u(S[k], use_mask);
                if (g > 0) {
                    gained += g;
                    improve_count += g;
                }
                if ((k & 511) == 0) {
                    if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > time_limit_sec)
                        break;
                }
            }
            if (static_cast<int>(S.size()) > best_size) {
                best_size = static_cast<int>(S.size());
                if (best_S_out) *best_S_out = S;
            }
            if (gained == 0) break;
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > time_limit_sec)
                break;
        }

        for (int step = 0; step < max_steps; ++step) {
            if ((step & 255) == 0) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > time_limit_sec)
                    break;
            }
            if (S.empty()) break;
            iter++;
            int chosen_u = -1, chosen_v = -1;
            int best_pair_u = -1, best_pair_a = -1, best_pair_b = -1;
            float best_score = -1e9f;

            const int K = 18;
            for (int t = 0; t < K; ++t) {
                int u = S[rng() % S.size()];
                collect_F(u, use_mask);
                int m = static_cast<int>(Fbuf.size());
                if (m == 0) continue;
                if (m >= 2) {
                    int a = -1, b = -1;
                    if (find_pair_in_F(a, b)) {
                        best_pair_u = u; best_pair_a = a; best_pair_b = b;
                        break;
                    }
                }
                for (int v : Fbuf) {
                    if (tabu_until[v] > static_cast<int32_t>(iter)) continue;
                    float sc = use_bohr_bias ? bohr_score[v] : float(rng() & 0xffff) / 65536.0f;
                    sc += 0.01f * (float(rng() & 0x3ff) / 1024.0f);
                    if (sc > best_score) {
                        best_score = sc;
                        chosen_u = u;
                        chosen_v = v;
                    }
                }
            }
            if (best_pair_u >= 0) {
                rem_v(best_pair_u);
                add_v(best_pair_a);
                add_v(best_pair_b);
                int gain = 1;
                for (int v : Fbuf) {
                    if (deg[v] == 0) { add_v(v); gain++; }
                }
                tabu_until[best_pair_u] = static_cast<int32_t>(iter + tabu_tenure);
                improve_count += gain;
                if (static_cast<int>(S.size()) > best_size) {
                    best_size = static_cast<int>(S.size());
                    if (best_S_out) *best_S_out = S;
                }
            } else if (chosen_u >= 0 && chosen_v >= 0) {
                rem_v(chosen_u);
                add_v(chosen_v);
                tabu_until[chosen_u] = static_cast<int32_t>(iter + tabu_tenure);
            }
        }
        best_size_out = best_size;
        return improve_count;
    }

    std::pair<int, int> verify_state() const {
        int bad = 0;
        for (int u : S) if (deg[u] != 1) bad++;
        int uncov = 0;
        for (int v = 0; v < N8; ++v) if (deg[v] == 0) uncov++;
        return {bad, uncov};
    }

    void save_witness(const std::vector<int>& vec, const std::string& path) const {
        std::ofstream out(path);
        for (int v : vec) {
            int h = v / N4, l = v % N4;
            out << int(coord4[h][0]) << ' ' << int(coord4[h][1]) << ' '
                << int(coord4[h][2]) << ' ' << int(coord4[h][3]) << ' '
                << int(coord4[l][0]) << ' ' << int(coord4[l][1]) << ' '
                << int(coord4[l][2]) << ' ' << int(coord4[l][3]) << '\n';
        }
    }
};

static std::array<std::array<int, D>, D> make_circulant(const std::array<int, D>& g) {
    std::array<std::array<int, D>, D> A{};
    for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j)
            A[i][j] = g[(j - i + D) % D];
    return A;
}

static std::array<std::array<int, D>, D> make_A53(int r1, int c1, int v1, int r2, int c2, int v2) {
    std::array<std::array<int, D>, D> A{{
        { 1,  1,  0,  1, -3,  0,  0,  0},
        { 1,  3, -1, -1,  0,  0,  0,  0},
        { 0,  1,  3, -1,  1,  0,  0,  0},
        { 3, -1, -1,  0,  1,  0,  0,  0},
        { 1,  0,  1,  3,  1,  0,  0,  0},
        { 0,  0,  0,  0,  0,  3,  1, -1},
        { 0,  0,  0,  0,  0, -1,  3,  1},
        { 0,  0,  0,  0,  0,  1, -1,  3}
    }};
    if (r1 >= 0) A[r1][c1] = v1;
    if (r2 >= 0) A[r2][c2] = v2;
    return A;
}

// Compute nonlinear Bohr shell with explicit per-mode centers `centers`
static int build_nl_shell(const std::array<std::array<int, D>, D>& A,
                          const std::array<double, D>& centers,
                          double shell_thresh,
                          double nl_beta,
                          double nl_gamma,
                          std::vector<int>& cands_out) {
    cands_out.clear();
    double cshift[D][7];
    for (int k = 0; k < D; ++k)
        for (int r = 0; r < 7; ++r)
            cshift[k][r] = std::cos(TWO_PI_OVER_7 * (r - centers[k]));

    int cnt = 0;
    for (int h = 0; h < N4; ++h) {
        int p0[D];
        for (int k = 0; k < D; ++k)
            p0[k] = A[k][0]*coord4[h][0] + A[k][1]*coord4[h][1]
                  + A[k][2]*coord4[h][2] + A[k][3]*coord4[h][3];
        int base = h * N4;
        for (int l = 0; l < N4; ++l) {
            int y[D];
            double lin = 0.0;
            for (int k = 0; k < D; ++k) {
                int r = mod7(p0[k] + A[k][4]*coord4[l][0] + A[k][5]*coord4[l][1]
                                   + A[k][6]*coord4[l][2] + A[k][7]*coord4[l][3]);
                y[k] = r;
                lin += cshift[k][r];
            }
            double nl = 0.0;
            if (nl_beta != 0.0 || nl_gamma != 0.0) {
                for (int k = 0; k < D; ++k) {
                    int kn = (k + 1) & 7;
                    nl += nl_beta * cos7[mod7(y[k] - y[kn])];
                    nl += nl_gamma * sin7[(y[k] * y[kn]) % 7];
                }
            }
            float sc = static_cast<float>((lin + nl) / D);
            int idx = base + l;
            bohr_score[idx] = sc;
            bool ok = (sc >= shell_thresh);
            in_mask[idx] = ok ? 1 : 0;
            if (ok) { cands_out.push_back(idx); cnt++; }
        }
    }
    return cnt;
}

static void sort_cands(std::vector<int>& cands, const std::array<std::array<int, D>, D>& A,
                       std::mt19937_64& rng, int order_mode) {
    // order_mode 0: Bohr-score descending + mild nonlinear hyperplane layering
    // order_mode 1: pure random inside shell
    // order_mode 2: strict interleaved hyperplane layering then Bohr-score descending
    if (order_mode == 1) {
        std::shuffle(cands.begin(), cands.end(), rng);
        return;
    }
    static const int inter[7] = {0, 4, 1, 5, 2, 6, 3};
    std::vector<std::pair<double, int>> keyed;
    keyed.reserve(cands.size());
    for (int v : cands) {
        int h = v / N4, l = v % N4;
        int y0 = mod7(A[0][0]*coord4[h][0] + A[0][1]*coord4[h][1] + A[0][2]*coord4[h][2] + A[0][3]*coord4[h][3]
                    + A[0][4]*coord4[l][0] + A[0][5]*coord4[l][1] + A[0][6]*coord4[l][2] + A[0][7]*coord4[l][3]);
        int y1 = mod7(A[1][0]*coord4[h][0] + A[1][1]*coord4[h][1] + A[1][2]*coord4[h][2] + A[1][3]*coord4[h][3]
                    + A[1][4]*coord4[l][0] + A[1][5]*coord4[l][1] + A[1][6]*coord4[l][2] + A[1][7]*coord4[l][3]);
        int layer = mod7(y0 + ((y1 * y1) % 3));
        double jit = double(rng() & 0xffff) / 65536.0;
        double key = (order_mode == 0)
            ? (-double(bohr_score[v]) * 10.0 + 0.08 * inter[layer] + 0.02 * jit)
            : (double(inter[layer]) * 10.0 - double(bohr_score[v]) * 5.0 + 0.05 * jit);
        keyed.emplace_back(key, v);
    }
    std::sort(keyed.begin(), keyed.end());
    cands.clear();
    for (auto& kv : keyed) cands.push_back(kv.second);
}

struct Config {
    std::string name;
    std::array<std::array<int, D>, D> A;
    std::array<double, D> centers;
    double thresh;
    double beta;
    double gamma;
    int order_mode;
    bool is_pure_circ;
    uint64_t seed;
};

struct RunResult {
    std::string name;
    bool is_pure_circ;
    int mask_size;
    int greedy_size;
    int shell_size;
    int fill_size;
    int final_size;
    int bad_edges;
    int uncovered;
    double elapsed;
    std::vector<int> best_S;
};

static RunResult run_cfg(const Config& cfg, double shell_t, double full_t) {
    auto t0 = std::chrono::steady_clock::now();
    RunResult res{};
    res.name = cfg.name;
    res.is_pure_circ = cfg.is_pure_circ;

    std::vector<int> cands;
    res.mask_size = build_nl_shell(cfg.A, cfg.centers, cfg.thresh, cfg.beta, cfg.gamma, cands);
    Solver sol(cfg.seed);
    sort_cands(cands, cfg.A, sol.rng, cfg.order_mode);
    sol.greedy_fill(cands, true);
    res.greedy_size = static_cast<int>(sol.S.size());

    int best_sh = res.greedy_size;
    std::vector<int> best_sh_v;
    sol.tabu_optimize(40000, 30, true, true, shell_t, best_sh, &best_sh_v);
    res.shell_size = best_sh;

    sol.clear();
    for (int v : best_sh_v) sol.add_v(v);
    sol.greedy_fill_full();
    res.fill_size = static_cast<int>(sol.S.size());

    int best_f = res.fill_size;
    std::vector<int> best_f_v;
    sol.tabu_optimize(60000, 45, false, false, full_t, best_f, &best_f_v);

    sol.clear();
    for (int v : best_f_v) sol.add_v(v);
    sol.greedy_fill_full();
    auto vp = sol.verify_state();
    res.final_size = static_cast<int>(sol.S.size());
    res.bad_edges = vp.first;
    res.uncovered = vp.second;
    res.best_S = sol.S;
    res.elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    std::cerr << "[" << res.name << "] mask=" << res.mask_size
              << " greedy=" << res.greedy_size
              << " shell=" << res.shell_size
              << " fill=" << res.fill_size
              << " final=" << res.final_size
              << " root=" << std::fixed << std::setprecision(6) << std::pow(double(res.final_size), 1.0/8.0)
              << " bad=" << res.bad_edges << " uncov=" << res.uncovered
              << " t=" << std::setprecision(2) << res.elapsed << "s\n";
    return res;
}

static RunResult run_ils(const Config& cfg, const std::vector<int>& init_S,
                         int rounds, double total_time, uint64_t seed) {
    auto t0 = std::chrono::steady_clock::now();
    RunResult res{};
    res.name = cfg.name + "_ils";
    res.is_pure_circ = cfg.is_pure_circ;
    std::vector<int> cands;
    res.mask_size = build_nl_shell(cfg.A, cfg.centers, cfg.thresh, cfg.beta, cfg.gamma, cands);
    Solver sol(seed);
    for (int v : init_S) sol.add_v(v);
    sol.greedy_fill_full();
    res.greedy_size = static_cast<int>(init_S.size());
    res.shell_size = res.greedy_size;
    res.fill_size = static_cast<int>(sol.S.size());

    std::vector<int> best_S = sol.S;
    int best_size = static_cast<int>(best_S.size());

    for (int r = 0; r < rounds; ++r) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el > total_time) break;
        sol.clear();
        for (int v : best_S) sol.add_v(v);
        std::vector<int> to_rem;
        int rm = r % 3;
        if (rm == 0) {
            int c = int(sol.rng() % D), val = int(sol.rng() % Q);
            for (int v : sol.S) {
                int h = v / N4, l = v % N4;
                int cv = (c < 4) ? coord4[h][c] : coord4[l][c - 4];
                if (cv == val && (sol.rng() % 3) == 0) to_rem.push_back(v);
            }
        } else if (rm == 1) {
            int k = int(sol.rng() % D), val = int(sol.rng() % Q);
            for (int v : sol.S) {
                int h = v / N4, l = v % N4;
                int y = mod7(cfg.A[k][0]*coord4[h][0] + cfg.A[k][1]*coord4[h][1] + cfg.A[k][2]*coord4[h][2] + cfg.A[k][3]*coord4[h][3]
                           + cfg.A[k][4]*coord4[l][0] + cfg.A[k][5]*coord4[l][1] + cfg.A[k][6]*coord4[l][2] + cfg.A[k][7]*coord4[l][3]);
                if (y == val && (sol.rng() % 3) == 0) to_rem.push_back(v);
            }
        } else {
            for (int k = 0; k < 100 && k < static_cast<int>(sol.S.size()); ++k)
                to_rem.push_back(sol.S[sol.rng() % sol.S.size()]);
        }
        std::sort(to_rem.begin(), to_rem.end());
        to_rem.erase(std::unique(to_rem.begin(), to_rem.end()), to_rem.end());
        for (int u : to_rem) if (in_S[u]) sol.rem_v(u);
        sol.greedy_fill_full();

        int cb = static_cast<int>(sol.S.size());
        std::vector<int> cv;
        double rem_t = std::max(1.0, total_time - std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        sol.tabu_optimize(30000, 35, false, false, std::min(rem_t, 5.0), cb, &cv);
        if (cb > best_size) {
            best_size = cb;
            best_S = cv;
            std::cerr << "  [ILS r=" << r << "] NEW BEST = " << best_size
                      << " (root=" << std::fixed << std::setprecision(6) << std::pow(double(best_size), 1.0/8.0) << ")\n";
        }
    }

    sol.clear();
    for (int v : best_S) sol.add_v(v);
    sol.greedy_fill_full();
    auto vp = sol.verify_state();
    res.final_size = static_cast<int>(sol.S.size());
    res.bad_edges = vp.first;
    res.uncovered = vp.second;
    res.best_S = sol.S;
    res.elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[" << res.name << "] FINAL=" << res.final_size
              << " root=" << std::fixed << std::setprecision(6) << std::pow(double(res.final_size), 1.0/8.0)
              << " bad=" << res.bad_edges << " uncov=" << res.uncovered
              << " t=" << std::setprecision(2) << res.elapsed << "s\n";
    return res;
}

int main(int argc, char** argv) {
    std::string out_dir = ".";
    if (argc >= 2) out_dir = argv[1];
    init_tables();

    std::array<double, D> c_unif{{1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5}};
    // Exact center alignment from d5_367's 5 Bohr modes + 1.5 for A3
    std::array<double, D> c_a53{{0.5, 6.5, 6.5, 2.5, 3.5, 1.5, 1.5, 1.5}};

    std::vector<Config> cfgs = {
        // High-|det| pure circulant b1_pure frames (strictly irreducible, zero block structure)
        {"circ_3m11000m11_d22581", make_circulant({3,-1, 1, 0, 0, 0,-1, 1}), c_unif, 0.36, 0.15, 0.10, 0, true, 11},
        {"circ_3m1m100111_d24480", make_circulant({3,-1,-1, 0, 0, 1, 1, 1}), c_unif, 0.36, 0.15, 0.10, 0, true, 22},
        {"circ_311000m1m1_d22581", make_circulant({3, 1, 1, 0, 0, 0,-1,-1}), c_unif, 0.36, 0.15, 0.10, 0, true, 33},
        {"circ_3m1010011_d22035",  make_circulant({3,-1, 0, 1, 0, 0, 1, 1}), c_unif, 0.36, 0.15, 0.10, 0, true, 44},
        {"circ_3m11000m11_rand",   make_circulant({3,-1, 1, 0, 0, 0,-1, 1}), c_unif, 0.42, 0.10, 0.08, 1, true, 55},
        // Sparse-sheared irreducible A5+A3 frames (bad1=0, high |det|=13752..14842!)
        {"a53_shear_05m1_d13752",  make_A53(0, 5, -1, -1, -1, 0), c_a53, 0.34, 0.10, 0.08, 0, false, 66},
        {"a53_shear_16_61_d14842", make_A53(1, 6,  1,  6,  1,-1), c_a53, 0.34, 0.10, 0.08, 0, false, 77},
        {"a53_nl_exact_center",    make_A53(-1,-1, 0, -1, -1, 0), c_a53, 0.34, 0.12, 0.08, 0, false, 88},
        {"a53_nl_tight_shell",     make_A53(-1,-1, 0, -1, -1, 0), c_a53, 0.44, 0.08, 0.05, 0, false, 99},
        {"a53_nl_pure_cos",        make_A53(-1,-1, 0, -1, -1, 0), c_a53, 0.38, 0.00, 0.00, 0, false, 111},
        {"a53_nl_rand_order",      make_A53(-1,-1, 0, -1, -1, 0), c_a53, 0.38, 0.10, 0.08, 1, false, 122},
        {"a53_nl_layered_strict",  make_A53(-1,-1, 0, -1, -1, 0), c_a53, 0.38, 0.10, 0.08, 2, false, 133},
    };

    std::vector<RunResult> results;
    for (const auto& cfg : cfgs) {
        results.push_back(run_cfg(cfg, 6.0, 6.0));
    }

    int best_all = 0;
    int best_circ = -1;
    for (int i = 0; i < static_cast<int>(results.size()); ++i) {
        if (results[i].final_size > results[best_all].final_size) best_all = i;
        if (results[i].is_pure_circ && (best_circ < 0 || results[i].final_size > results[best_circ].final_size))
            best_circ = i;
    }

    std::cerr << "\n>>> ILS push on overall best '" << results[best_all].name
              << "' (M=" << results[best_all].final_size << ")...\n";
    auto ils_all = run_ils(cfgs[best_all], results[best_all].best_S, 24, 40.0, 7777);
    results.push_back(ils_all);

    int winner = best_all;
    if (ils_all.final_size >= results[best_all].final_size) winner = static_cast<int>(results.size()) - 1;

    Solver saver(0);
    saver.save_witness(results[winner].best_S, out_dir + "/witness_d8_bohr.txt");
    if (best_circ >= 0) {
        saver.save_witness(results[best_circ].best_S, out_dir + "/witness_d8_circ_bohr.txt");
    }

    // Also push best pure-circulant? No, save time; print JSON summary
    std::cout << "{\n  \"winner\": \"" << results[winner].name << "\",\n"
              << "  \"winner_size\": " << results[winner].final_size << ",\n"
              << "  \"winner_root\": " << std::fixed << std::setprecision(10)
              << std::pow(double(results[winner].final_size), 1.0 / 8.0) << ",\n"
              << "  \"best_circulant\": \"" << (best_circ >= 0 ? results[best_circ].name : "") << "\",\n"
              << "  \"best_circulant_size\": " << (best_circ >= 0 ? results[best_circ].final_size : 0) << ",\n"
              << "  \"runs\": [\n";
    for (size_t i = 0; i < results.size(); ++i) {
        const auto& r = results[i];
        std::cout << "    {\"name\": \"" << r.name << "\", "
                  << "\"is_pure_circ\": " << (r.is_pure_circ ? "true" : "false") << ", "
                  << "\"mask_size\": " << r.mask_size << ", "
                  << "\"greedy_size\": " << r.greedy_size << ", "
                  << "\"shell_size\": " << r.shell_size << ", "
                  << "\"fill_size\": " << r.fill_size << ", "
                  << "\"final_size\": " << r.final_size << ", "
                  << "\"root\": " << std::fixed << std::setprecision(10)
                  << std::pow(double(r.final_size), 1.0 / 8.0) << ", "
                  << "\"bad_edges\": " << r.bad_edges << ", "
                  << "\"uncovered\": " << r.uncovered << ", "
                  << "\"elapsed_sec\": " << std::setprecision(3) << r.elapsed
                  << "}" << (i + 1 < results.size() ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
    return 0;
}
