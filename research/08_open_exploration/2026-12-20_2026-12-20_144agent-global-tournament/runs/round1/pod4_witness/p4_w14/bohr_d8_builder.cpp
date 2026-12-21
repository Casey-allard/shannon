// bohr_d8_builder.cpp
// Direct non-product d=8 independent-set construction on C_7^{boxtimes 8} (Z_7^8, N=5,764,801)
// using Bohr-slice / hyperplane-layered greedy + tabu + 1-for-2 ejection + ILS.
// Benchmarks unstructured baseline vs linear Bohr-box vs nonlinear Bohr-shell vs coupled frame.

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
#include <sstream>
#include <string>
#include <vector>

static constexpr int D = 8;
static constexpr int Q = 7;
static constexpr int N4 = 2401;          // 7^4
static constexpr int N8 = 5764801;       // 7^8
static constexpr int DEG4 = 81;          // 3^4
static constexpr int DEG8 = 6561;        // 3^8 (closed neighborhood)

static constexpr double TWO_PI_OVER_7 = 2.0 * 3.14159265358979323846 / 7.0;

static uint16_t adj4[N4][DEG4];
static uint8_t coord8[N8][D];            // Wait: 46 MB, fine? Better compute on the fly from N4!
static uint8_t coord4[N4][4];
static uint16_t deg[N8];
static uint8_t in_S[N8];
static int32_t pos_in_S[N8];
static int32_t tabu_until[N8];
static uint8_t in_mask[N8];              // Optional Bohr-shell mask (1 if allowed)
static float bohr_score[N8];             // Precomputed Bohr-shell potential for current frame

static double cos7[7];

static void init_tables() {
    for (int r = 0; r < 7; ++r) {
        cos7[r] = std::cos(TWO_PI_OVER_7 * r);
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
        // Put u itself at index 0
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

static inline int mod7(int x) {
    int r = x % 7;
    return r < 0 ? r + 7 : r;
}

struct Solver {
    std::vector<int> S;
    std::mt19937_64 rng;
    std::vector<int> Fbuf;
    std::vector<int> order_buf;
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
        // Assumes deg[u] == 0
        in_S[u] = 1;
        pos_in_S[u] = static_cast<int32_t>(S.size());
        S.push_back(u);
        int h = u / N4, l = u % N4;
        const uint16_t* ah = adj4[h];
        const uint16_t* al = adj4[l];
        for (int i = 0; i < DEG4; ++i) {
            int base = int(ah[i]) * N4;
            for (int j = 0; j < DEG4; ++j) {
                deg[base + al[j]]++;
            }
        }
    }

    inline void rem_v(int u) {
        // Assumes in_S[u] == 1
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
            for (int j = 0; j < DEG4; ++j) {
                deg[base + al[j]]--;
            }
        }
    }

    inline void collect_F(int u, bool use_mask) {
        // Vertices in N(u) exclusively blocked by u (deg == 1 and != u)
        Fbuf.clear();
        int h = u / N4, l = u % N4;
        const uint16_t* ah = adj4[h];
        const uint16_t* al = adj4[l];
        for (int i = 0; i < DEG4; ++i) {
            int base = int(ah[i]) * N4;
            for (int j = 0; j < DEG4; ++j) {
                int v = base + al[j];
                if (deg[v] == 1 && v != u) {
                    if (!use_mask || in_mask[v]) {
                        Fbuf.push_back(v);
                    }
                }
            }
        }
    }

    // Greedy fill over a list of candidate vertices
    int greedy_fill(const std::vector<int>& cands, bool use_mask = false) {
        int added = 0;
        for (int v : cands) {
            if (deg[v] == 0 && (!use_mask || in_mask[v])) {
                add_v(v);
                added++;
            }
        }
        return added;
    }

    // Full-torus greedy fill scanning all N8 vertices (optionally random offset)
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

    // Find an independent pair (or larger greedy IS) inside Fbuf.
    // Returns number of vertices selected into `picked`.
    bool find_pair_in_F(int& a, int& b) {
        int m = static_cast<int>(Fbuf.size());
        if (m < 2) return false;
        // Sample/scan pairs; m is usually small (5..150)
        if (m <= 160) {
            for (int i = 0; i < m; ++i) {
                for (int j = i + 1; j < m; ++j) {
                    if (!is_adj(Fbuf[i], Fbuf[j])) {
                        a = Fbuf[i];
                        b = Fbuf[j];
                        return true;
                    }
                }
            }
        } else {
            for (int i = 0; i < 120; ++i) {
                int ii = int(rng() % m);
                for (int j = 0; j < 40; ++j) {
                    int jj = int(rng() % m);
                    if (ii != jj && !is_adj(Fbuf[ii], Fbuf[jj])) {
                        a = Fbuf[ii];
                        b = Fbuf[jj];
                        return true;
                    }
                }
            }
        }
        return false;
    }

    // Try 1-for-2 (or better) greedy ejection around u; returns net gain (>=0).
    int try_improve_u(int u, bool use_mask) {
        collect_F(u, use_mask);
        int m = static_cast<int>(Fbuf.size());
        if (m < 2) return 0;
        int a = -1, b = -1;
        if (!find_pair_in_F(a, b)) return 0;
        // Execute 1-for-2 and greedily add any additional mutually independent vertices from Fbuf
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

    // Run full 1-for-2 improvement sweep + plateau tabu search
    int tabu_optimize(int max_steps, int tabu_tenure, bool use_mask, bool use_bohr_bias,
                      double time_limit_sec, int& best_size_out, std::vector<int>* best_S_out = nullptr) {
        auto t0 = std::chrono::steady_clock::now();
        int best_size = static_cast<int>(S.size());
        if (best_S_out) *best_S_out = S;
        int improve_count = 0;

        // First do a quick 1-for-2 sweep over S
        int nS = static_cast<int>(S.size());
        for (int pass = 0; pass < 3; ++pass) {
            int gained = 0;
            for (int k = 0; k < static_cast<int>(S.size()); ++k) {
                int u = S[k];
                int g = try_improve_u(u, use_mask);
                if (g > 0) {
                    gained += g;
                    improve_count += g;
                }
                if (k % 1024 == 0) {
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    if (el > time_limit_sec) break;
                }
            }
            if (static_cast<int>(S.size()) > best_size) {
                best_size = static_cast<int>(S.size());
                if (best_S_out) *best_S_out = S;
            }
            if (gained == 0) break;
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el > time_limit_sec) break;
        }
        (void)nS;

        // Plateau tabu + immediate 1-for-2 opportunistic improvements
        for (int step = 0; step < max_steps; ++step) {
            if ((step & 255) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el > time_limit_sec) break;
            }
            if (S.empty()) break;
            iter++;
            // Sample K vertices from S to check for 1-for-2 or best plateau move
            int chosen_u = -1;
            int chosen_v = -1;
            int best_pair_u = -1, best_pair_a = -1, best_pair_b = -1;
            float best_score = -1e9f;

            const int K = 16;
            for (int t = 0; t < K; ++t) {
                int u = S[rng() % S.size()];
                collect_F(u, use_mask);
                int m = static_cast<int>(Fbuf.size());
                if (m == 0) continue;
                if (m >= 2) {
                    int a = -1, b = -1;
                    if (find_pair_in_F(a, b)) {
                        best_pair_u = u;
                        best_pair_a = a;
                        best_pair_b = b;
                        break;
                    }
                }
                // Pick best non-tabu v in Fbuf
                for (int v : Fbuf) {
                    if (tabu_until[v] > static_cast<int32_t>(iter)) continue;
                    float sc = use_bohr_bias ? bohr_score[v] : float(rng() & 0xffff) / 65536.0f;
                    // Add tiny tie-breaker
                    sc += 0.001f * (float(rng() & 0x3ff) / 1024.0f);
                    if (sc > best_score) {
                        best_score = sc;
                        chosen_u = u;
                        chosen_v = v;
                    }
                }
            }

            if (best_pair_u >= 0) {
                // Re-collect F(best_pair_u) since Fbuf holds it
                rem_v(best_pair_u);
                add_v(best_pair_a);
                add_v(best_pair_b);
                int gain = 1;
                for (int v : Fbuf) {
                    if (deg[v] == 0) {
                        add_v(v);
                        gain++;
                    }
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
                // Check if anything else in Fbuf is now free (unlikely unless m>=2)
            }
        }
        best_size_out = best_size;
        return improve_count;
    }

    // Verify independence and exact maximality (0 duplicates, 0 edges, 0 uncovered)
    std::pair<int, int> verify_state() const {
        int bad_edges = 0;
        for (int u : S) {
            if (deg[u] != 1) bad_edges++;
        }
        int uncovered = 0;
        for (int v = 0; v < N8; ++v) {
            if (deg[v] == 0) uncovered++;
        }
        return {bad_edges, uncovered};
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

// Build Bohr potential and optional mask from an 8x8 matrix A (in balanced -3..3)
// mode:
//   "box": linear Bohr box y_k in {0,1,2,3}
//   "nonlinear_shell": nonlinear phase-warped Bohr shell:
//       y_k = (A x)_k mod 7
//       tilde_y_k = (y_k + warp * ( (y_{(k+1)%8} * y_{(k+2)%8}) % 7 == 0 ? 1 : 0 ))?
//       Actually smooth nonlinear Bohr potential:
//       P(x) = sum_k cos(2pi*(y_k - 1.5)/7) + beta * sum_k cos(2pi*(y_k - y_{(k+1)%8})/7)
//            + gamma * sum_k sin(2pi*(y_k * y_{(k+1)%8})/7)
//       which strictly breaks linearity and product structure!
static void build_bohr_frame(const std::array<std::array<int, D>, D>& A,
                             const std::string& mode,
                             int box_w,
                             double shell_thresh,
                             double nl_beta,
                             double nl_gamma,
                             std::vector<int>& cands_out,
                             int& mask_count_out) {
    cands_out.clear();
    int mask_cnt = 0;
    const double center = 0.5 * (box_w - 1); // 1.5 for w=4, 2.0 for w=5
    double cshift[7];
    for (int r = 0; r < 7; ++r) {
        cshift[r] = std::cos(TWO_PI_OVER_7 * (r - center));
    }
    double sin7[7];
    for (int r = 0; r < 7; ++r) {
        sin7[r] = std::sin(TWO_PI_OVER_7 * r);
    }

    for (int h = 0; h < N4; ++h) {
        // Precompute partial dot products from first 4 coords
        int p0[D];
        for (int k = 0; k < D; ++k) {
            p0[k] = A[k][0] * coord4[h][0] + A[k][1] * coord4[h][1]
                  + A[k][2] * coord4[h][2] + A[k][3] * coord4[h][3];
        }
        int base = h * N4;
        for (int l = 0; l < N4; ++l) {
            int y[D];
            int in_box = 1;
            double lin = 0.0;
            for (int k = 0; k < D; ++k) {
                int val = p0[k] + A[k][4] * coord4[l][0] + A[k][5] * coord4[l][1]
                                + A[k][6] * coord4[l][2] + A[k][7] * coord4[l][3];
                int r = mod7(val);
                y[k] = r;
                if (r >= box_w) in_box = 0;
                lin += cshift[r];
            }
            double nl = 0.0;
            if (nl_beta != 0.0 || nl_gamma != 0.0) {
                for (int k = 0; k < D; ++k) {
                    int kn = (k + 1) & 7;
                    nl += nl_beta * cos7[mod7(y[k] - y[kn])];
                    // Quadratic mod-7 phase warp (genuinely nonlinear!)
                    nl += nl_gamma * sin7[(y[k] * y[kn]) % 7];
                }
            }
            float sc = static_cast<float>((lin + nl) / D);
            int idx = base + l;
            bohr_score[idx] = sc;
            bool ok = false;
            if (mode == "box") {
                ok = (in_box == 1);
            } else if (mode == "nonlinear_shell") {
                ok = (sc >= shell_thresh);
            } else {
                ok = true;
            }
            in_mask[idx] = ok ? 1 : 0;
            if (ok) {
                cands_out.push_back(idx);
                mask_cnt++;
            }
        }
    }
    mask_count_out = mask_cnt;
}

static std::array<std::array<int, D>, D> make_circulant(const std::array<int, D>& g) {
    std::array<std::array<int, D>, D> A{};
    for (int i = 0; i < D; ++i) {
        for (int j = 0; j < D; ++j) {
            A[i][j] = g[(j - i + D) % D];
        }
    }
    return A;
}

// Non-product coupled 5+3 sheared b1_pure frame (adds off-diagonal coupling entries!)
static std::array<std::array<int, D>, D> make_coupled53(int shear) {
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
    if (shear != 0) {
        // Break product structure symmetrically with mild cross-block shear
        A[0][5] = shear;
        A[1][6] = -shear;
        A[4][7] = shear;
        A[5][0] = -shear;
        A[6][2] = shear;
        A[7][4] = shear;
    }
    return A;
}

// Compute layer index for hyperplane-layered greedy ordering
static void sort_layered(std::vector<int>& cands, const std::array<std::array<int, D>, D>& A,
                         std::mt19937_64& rng, bool use_nonlinear_layer) {
    // Assign each candidate a (layer, -bohr_score + jitter) key
    std::vector<std::pair<double, int>> keyed;
    keyed.reserve(cands.size());
    for (int v : cands) {
        int h = v / N4, l = v % N4;
        int y0 = mod7(A[0][0]*coord4[h][0] + A[0][1]*coord4[h][1] + A[0][2]*coord4[h][2] + A[0][3]*coord4[h][3]
                    + A[0][4]*coord4[l][0] + A[0][5]*coord4[l][1] + A[0][6]*coord4[l][2] + A[0][7]*coord4[l][3]);
        int y1 = mod7(A[1][0]*coord4[h][0] + A[1][1]*coord4[h][1] + A[1][2]*coord4[h][2] + A[1][3]*coord4[h][3]
                    + A[1][4]*coord4[l][0] + A[1][5]*coord4[l][1] + A[1][6]*coord4[l][2] + A[1][7]*coord4[l][3]);
        int layer = y0;
        if (use_nonlinear_layer) {
            // Layer by parity/interleaved hyperplane coset + nonlinear quadratic twist
            layer = mod7(y0 + ((y1 * y1) % 3));
        }
        // Order: high Bohr score first, lightly grouped by hyperplane layer
        double jitter = double(rng() & 0xffff) / 65536.0;
        // Favor interleaved coset order {0, 2, 4, 6, 1, 3, 5}
        static const int inter[7] = {0, 4, 1, 5, 2, 6, 3};
        double key = -double(bohr_score[v]) * 10.0 + 0.08 * inter[layer] + 0.02 * jitter;
        keyed.emplace_back(key, v);
    }
    std::sort(keyed.begin(), keyed.end());
    cands.clear();
    for (auto& kv : keyed) cands.push_back(kv.second);
}

struct RunResult {
    std::string name;
    std::string mode;
    int mask_size = 0;
    int size_in_shell = 0;
    int size_after_fill = 0;
    int size_after_tabu = 0;
    int improves_shell = 0;
    int improves_full = 0;
    int bad_edges = 0;
    int uncovered = 0;
    double elapsed_sec = 0.0;
    std::vector<int> best_S;
};

static RunResult run_experiment(const std::string& name,
                                const std::array<std::array<int, D>, D>& A,
                                const std::string& mode,
                                int box_w,
                                double shell_thresh,
                                double nl_beta,
                                double nl_gamma,
                                int shell_tabu_steps,
                                int full_tabu_steps,
                                double shell_time,
                                double full_time,
                                uint64_t seed) {
    auto t0 = std::chrono::steady_clock::now();
    RunResult res;
    res.name = name;
    res.mode = mode;

    Solver sol(seed);
    std::vector<int> cands;
    if (mode == "unstructured") {
        res.mask_size = N8;
        std::fill(bohr_score, bohr_score + N8, 0.0f);
        std::fill(in_mask, in_mask + N8, 1);
        sol.greedy_fill_full();
        res.size_in_shell = static_cast<int>(sol.S.size());
        res.size_after_fill = res.size_in_shell;
        int best_full = res.size_after_fill;
        std::vector<int> best_vec;
        res.improves_full = sol.tabu_optimize(full_tabu_steps, 40, false, false, full_time, best_full, &best_vec);
        // Load best_vec to verify
        sol.clear();
        for (int v : best_vec) sol.add_v(v);
        sol.greedy_fill_full();
        auto vp = sol.verify_state();
        res.size_after_tabu = static_cast<int>(sol.S.size());
        res.bad_edges = vp.first;
        res.uncovered = vp.second;
        res.best_S = sol.S;
    } else {
        build_bohr_frame(A, mode, box_w, shell_thresh, nl_beta, nl_gamma, cands, res.mask_size);
        bool nl_layer = (mode == "nonlinear_shell");
        sort_layered(cands, A, sol.rng, nl_layer);
        sol.greedy_fill(cands, true);
        res.size_in_shell = static_cast<int>(sol.S.size());

        int best_shell = res.size_in_shell;
        std::vector<int> best_shell_vec;
        res.improves_shell = sol.tabu_optimize(shell_tabu_steps, 30, true, nl_layer, shell_time, best_shell, &best_shell_vec);

        sol.clear();
        for (int v : best_shell_vec) sol.add_v(v);
        // Release to full Z_7^8 torus! First fill high Bohr-score vertices outside shell, then full scan.
        sol.greedy_fill_full();
        res.size_after_fill = static_cast<int>(sol.S.size());

        int best_full = res.size_after_fill;
        std::vector<int> best_full_vec;
        res.improves_full = sol.tabu_optimize(full_tabu_steps, 50, false, false, full_time, best_full, &best_full_vec);

        sol.clear();
        for (int v : best_full_vec) sol.add_v(v);
        sol.greedy_fill_full();
        auto vp = sol.verify_state();
        res.size_after_tabu = static_cast<int>(sol.S.size());
        res.bad_edges = vp.first;
        res.uncovered = vp.second;
        res.best_S = sol.S;
    }
    res.elapsed_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[" << res.name << "] mask=" << res.mask_size
              << " shell=" << res.size_in_shell
              << " (+" << res.improves_shell << ")"
              << " fill=" << res.size_after_fill
              << " final=" << res.size_after_tabu
              << " (+" << res.improves_full << ")"
              << " root=" << std::fixed << std::setprecision(6) << std::pow(double(res.size_after_tabu), 1.0 / 8.0)
              << " bad=" << res.bad_edges << " uncov=" << res.uncovered
              << " t=" << std::setprecision(2) << res.elapsed_sec << "s\n";
    return res;
}

// Focused ILS / ruin-and-recreate push on the winning construction
static RunResult push_best_ils(const std::string& name,
                               const std::array<std::array<int, D>, D>& A,
                               const std::string& mode,
                               int box_w,
                               double shell_thresh,
                               double nl_beta,
                               double nl_gamma,
                               const std::vector<int>& init_S,
                               int ils_rounds,
                               double total_time,
                               uint64_t seed) {
    auto t0 = std::chrono::steady_clock::now();
    RunResult res;
    res.name = name;
    res.mode = mode;

    std::vector<int> cands;
    build_bohr_frame(A, mode, box_w, shell_thresh, nl_beta, nl_gamma, cands, res.mask_size);

    Solver sol(seed);
    for (int v : init_S) sol.add_v(v);
    sol.greedy_fill_full();
    res.size_in_shell = static_cast<int>(init_S.size());
    res.size_after_fill = static_cast<int>(sol.S.size());

    std::vector<int> best_S = sol.S;
    int best_size = static_cast<int>(best_S.size());

    for (int r = 0; r < ils_rounds; ++r) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el > total_time) break;

        // Start from best_S and ruin a random hyperplane slab or random subset of ~60-140 vertices
        sol.clear();
        for (int v : best_S) sol.add_v(v);

        int ruin_mode = r % 3;
        std::vector<int> to_remove;
        if (ruin_mode == 0) {
            // Random coordinate hyperplane ruin (1 slice of coord c)
            int c = int(sol.rng() % D);
            int val = int(sol.rng() % Q);
            for (int v : sol.S) {
                int h = v / N4, l = v % N4;
                int cv = (c < 4) ? coord4[h][c] : coord4[l][c - 4];
                if (cv == val) {
                    if ((sol.rng() % 3) == 0) to_remove.push_back(v);
                }
            }
        } else if (ruin_mode == 1) {
            // Random Bohr-character slice ruin
            int k = int(sol.rng() % D);
            int val = int(sol.rng() % Q);
            for (int v : sol.S) {
                int h = v / N4, l = v % N4;
                int y = mod7(A[k][0]*coord4[h][0] + A[k][1]*coord4[h][1] + A[k][2]*coord4[h][2] + A[k][3]*coord4[h][3]
                           + A[k][4]*coord4[l][0] + A[k][5]*coord4[l][1] + A[k][6]*coord4[l][2] + A[k][7]*coord4[l][3]);
                if (y == val && (sol.rng() % 3) == 0) to_remove.push_back(v);
            }
        } else {
            // Pure random perturbation of ~80 vertices
            for (int k = 0; k < 80 && k < static_cast<int>(sol.S.size()); ++k) {
                to_remove.push_back(sol.S[sol.rng() % sol.S.size()]);
            }
        }
        std::sort(to_remove.begin(), to_remove.end());
        to_remove.erase(std::unique(to_remove.begin(), to_remove.end()), to_remove.end());
        for (int u : to_remove) {
            if (in_S[u]) sol.rem_v(u);
        }
        // Greedy recreate biased slightly toward random + Bohr shell
        sol.greedy_fill_full();

        int cur_best = static_cast<int>(sol.S.size());
        std::vector<int> cur_vec;
        double rem_time = std::max(1.0, total_time - std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        sol.tabu_optimize(25000, 35, false, false, std::min(rem_time, 6.0), cur_best, &cur_vec);

        if (cur_best > best_size) {
            res.improves_full += (cur_best - best_size);
            best_size = cur_best;
            best_S = cur_vec;
            std::cerr << "  [ILS round " << r << "] NEW BEST = " << best_size
                      << " (root=" << std::fixed << std::setprecision(6) << std::pow(double(best_size), 1.0/8.0) << ")\n";
        }
    }

    sol.clear();
    for (int v : best_S) sol.add_v(v);
    sol.greedy_fill_full();
    auto vp = sol.verify_state();
    res.size_after_tabu = static_cast<int>(sol.S.size());
    res.bad_edges = vp.first;
    res.uncovered = vp.second;
    res.best_S = sol.S;
    res.elapsed_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[" << res.name << "] FINAL=" << res.size_after_tabu
              << " (+" << res.improves_full << " over " << res.size_after_fill << ")"
              << " root=" << std::fixed << std::setprecision(6) << std::pow(double(res.size_after_tabu), 1.0/8.0)
              << " bad=" << res.bad_edges << " uncov=" << res.uncovered
              << " t=" << std::setprecision(2) << res.elapsed_sec << "s\n";
    return res;
}

int main(int argc, char** argv) {
    std::string out_dir = ".";
    if (argc >= 2) out_dir = argv[1];

    init_tables();

    std::vector<RunResult> results;
    std::array<std::array<int, D>, D> A_zero{};

    // 1. Unstructured baseline on full Z_7^8
    results.push_back(run_experiment(
        "unstructured_baseline", A_zero, "unstructured", 4, 0.0, 0.0, 0.0,
        0, 60000, 0.0, 8.0, 1001));

    // 2. Linear Bohr box {0,1,2,3}^8, circulant g=(3,1,1,0,0,0,0,0)
    auto A_311 = make_circulant({3, 1, 1, 0, 0, 0, 0, 0});
    results.push_back(run_experiment(
        "bohr_box_circ_311", A_311, "box", 4, 0.0, 0.0, 0.0,
        40000, 60000, 6.0, 8.0, 2002));

    // 3. Linear Bohr box {0,1,2,3}^8, circulant g=(3,-1,1,0,0,0,0,0)
    auto A_3m11 = make_circulant({3, -1, 1, 0, 0, 0, 0, 0});
    results.push_back(run_experiment(
        "bohr_box_circ_3m11", A_3m11, "box", 4, 0.0, 0.0, 0.0,
        40000, 60000, 6.0, 8.0, 3003));

    // 4. Nonlinear Bohr shell, circulant g=(3,1,1,0,0,0,0,0)
    // Cosine shell + quadratic mod-7 phase warp (beta=0.18, gamma=0.12)
    results.push_back(run_experiment(
        "bohr_nl_shell_311", A_311, "nonlinear_shell", 4, 0.36, 0.18, 0.12,
        40000, 60000, 6.0, 8.0, 4004));

    // 5. Nonlinear Bohr shell, circulant g=(3,-1,1,0,0,0,0,0)
    results.push_back(run_experiment(
        "bohr_nl_shell_3m11", A_3m11, "nonlinear_shell", 4, 0.36, 0.18, 0.12,
        40000, 60000, 6.0, 8.0, 5005));

    // 6. Nonlinear Bohr shell, d5_367-extended circulant g=(3,-1,-1,0,1,0,0,0)
    auto A_3m1m101 = make_circulant({3, -1, -1, 0, 1, 0, 0, 0});
    results.push_back(run_experiment(
        "bohr_nl_shell_3m1m101", A_3m1m101, "nonlinear_shell", 4, 0.36, 0.18, 0.12,
        40000, 60000, 6.0, 8.0, 6006));

    // 7. Non-product coupled 5+3 sheared Bohr frame (zero product seed!)
    auto A_c53_0 = make_coupled53(0);
    results.push_back(run_experiment(
        "bohr_nl_shell_53_unsheared", A_c53_0, "nonlinear_shell", 4, 0.36, 0.15, 0.10,
        40000, 60000, 6.0, 8.0, 7007));

    auto A_c53_1 = make_coupled53(1);
    results.push_back(run_experiment(
        "bohr_nl_shell_53_sheared1", A_c53_1, "nonlinear_shell", 4, 0.36, 0.15, 0.10,
        40000, 60000, 6.0, 8.0, 8008));

    // Pick best STRICTLY NON-PRODUCT run (exclude unsheared 5+3 from non-product winner if tied)
    int best_idx = 0;
    for (int i = 1; i < static_cast<int>(results.size()); ++i) {
        if (results[i].name == "bohr_nl_shell_53_unsheared") continue;
        if (results[i].size_after_tabu > results[best_idx].size_after_tabu) {
            best_idx = i;
        }
    }

    // Pick matching frame for ILS push
    auto get_A = [&](const std::string& nm) -> std::array<std::array<int, D>, D> {
        if (nm.find("3m1m101") != std::string::npos) return A_3m1m101;
        if (nm.find("3m11") != std::string::npos) return A_3m11;
        if (nm.find("311") != std::string::npos) return A_311;
        if (nm.find("sheared1") != std::string::npos) return A_c53_1;
        return A_c53_1;
    };

    auto best_A = get_A(results[best_idx].name);
    std::cerr << "\n>>> Pushing winner '" << results[best_idx].name << "' (M="
              << results[best_idx].size_after_tabu << ") with ILS ruin-and-recreate...\n";
    auto ils_res = push_best_ils(
        results[best_idx].name + "_ils",
        best_A, "nonlinear_shell", 4, 0.36, 0.18, 0.12,
        results[best_idx].best_S, 20, 45.0, 9999);
    results.push_back(ils_res);

    // Save overall best non-product witness (also save best pure-circulant witness separately if different)
    int final_best = 0;
    for (int i = 1; i < static_cast<int>(results.size()); ++i) {
        if (results[i].name == "bohr_nl_shell_53_unsheared") continue;
        if (results[i].size_after_tabu > results[final_best].size_after_tabu) {
            final_best = i;
        }
    }
    Solver saver(0);
    std::string wit_path = out_dir + "/witness_d8_bohr.txt";
    saver.save_witness(results[final_best].best_S, wit_path);

    // Also save best pure-circulant non-product witness if different
    int best_circ = -1;
    for (int i = 0; i < static_cast<int>(results.size()); ++i) {
        if (results[i].name.find("circ") != std::string::npos ||
            results[i].name.find("_311") != std::string::npos ||
            results[i].name.find("_3m11") != std::string::npos ||
            results[i].name.find("_3m1m101") != std::string::npos) {
            if (best_circ < 0 || results[i].size_after_tabu > results[best_circ].size_after_tabu) {
                best_circ = i;
            }
        }
    }
    if (best_circ >= 0 && best_circ != final_best) {
        saver.save_witness(results[best_circ].best_S, out_dir + "/witness_d8_circ_bohr.txt");
    }

    // Emit JSON summary to stdout
    std::cout << "{\n  \"winner\": \"" << results[final_best].name << "\",\n"
              << "  \"winner_size\": " << results[final_best].size_after_tabu << ",\n"
              << "  \"winner_root\": " << std::fixed << std::setprecision(10)
              << std::pow(double(results[final_best].size_after_tabu), 1.0 / 8.0) << ",\n"
              << "  \"runs\": [\n";
    for (size_t i = 0; i < results.size(); ++i) {
        const auto& r = results[i];
        std::cout << "    {\"name\": \"" << r.name << "\", "
                  << "\"mode\": \"" << r.mode << "\", "
                  << "\"mask_size\": " << r.mask_size << ", "
                  << "\"size_in_shell\": " << r.size_in_shell << ", "
                  << "\"improves_shell\": " << r.improves_shell << ", "
                  << "\"size_after_fill\": " << r.size_after_fill << ", "
                  << "\"size_after_tabu\": " << r.size_after_tabu << ", "
                  << "\"improves_full\": " << r.improves_full << ", "
                  << "\"root\": " << std::fixed << std::setprecision(10)
                  << std::pow(double(r.size_after_tabu), 1.0 / 8.0) << ", "
                  << "\"bad_edges\": " << r.bad_edges << ", "
                  << "\"uncovered\": " << r.uncovered << ", "
                  << "\"elapsed_sec\": " << std::setprecision(3) << r.elapsed_sec
                  << "}" << (i + 1 < results.size() ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
    return 0;
}
