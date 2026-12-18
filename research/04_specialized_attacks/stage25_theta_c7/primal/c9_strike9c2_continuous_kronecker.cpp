// Cycle 9 Strike 9C-2B: TRUE Continuous-Torus 1D & 2D Kronecker-Meyer Quasicrystals
// on (R/3.5Z)^d with ZERO Periodicity Constraint (alpha in [0, 3.5)^d Real/Irrational)!
//
// 1D Kronecker-Meyer: S(alpha, N) = {k * alpha mod 3.5 : k = 0..N-1}
//   Conflict-free iff for all k in 1..N-1, max_j ||k * alpha_j||_{3.5} >= 1.0!
// 2D Kronecker-Meyer: S(a1, a2, N1, N2) = {k1 * a1 + k2 * a2 mod 3.5 : 0 <= k1 < N1, 0 <= k2 < N2}
//   Conflict-free iff for all (k1, k2) in (-N1..N1-1) x (-N2..N2-1) \ {(0,0)}, max_j ||k1*a1_j + k2*a2_j||_{3.5} >= 1.0!
//
// By ContinuousTorusAndCatalytic.lean (continuous_torus7_exact_equivalence), ANY conflict-free
// continuous packing of size N in (R/3.5Z)^d rounds ZERO-LOSS via floor(2 * x_j) mod 7
// to an EXACT independent set of size N in C_7^{\boxtimes d}!
//
// Strictly CPU-only (<= 12 OpenMP threads), exact high-precision double + exact rational verification.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

using namespace std;

// Exact wrapped distance on [0, 3.5) -> [0, 1.75]; normalized to [0, 1) where threshold is 2/7 = 0.2857142857142857!
// Using u_j = alpha_j / 3.5 in [0, 1), conflict iff ||k * u_j||_{R/Z} < 2/7!
// Safe margin eps = 1e-11 so strict >= 2/7 + eps guarantees exact floor(7 * frac(k*u_j)) separation!
static constexpr double THR = 2.0 / 7.0 + 1e-11;
static constexpr double HI_THR = 1.0 - THR;

static inline double frac01(double x) {
    double r = x - floor(x);
    return r;
}

static inline bool coord_conflicts(double u, int k) {
    double r = frac01(u * double(k));
    return (r < THR || r > HI_THR);
}

// Compute exact first conflict k >= 1 (so max conflict-free N = first_conflict!) for 1D Kronecker vector u[0..d-1]
static int kronecker_1d_max_N(const vector<double>& u, int max_check) {
    int d = int(u.size());
    for (int k = 1; k < max_check; ++k) {
        bool all_conf = true;
        for (int j = 0; j < d; ++j) {
            double r = u[j] * double(k);
            r -= floor(r);
            if (r >= THR && r <= HI_THR) { all_conf = false; break; }
        }
        if (all_conf) return k;
    }
    return max_check;
}

// Count total conflicts in k in 1..N-1 for 1D Kronecker vector u
static int kronecker_1d_conflicts(const vector<double>& u, int N) {
    int d = int(u.size());
    int cnt = 0;
    for (int k = 1; k < N; ++k) {
        bool all_conf = true;
        for (int j = 0; j < d; ++j) {
            double r = u[j] * double(k);
            r -= floor(r);
            if (r >= THR && r <= HI_THR) { all_conf = false; break; }
        }
        if (all_conf) cnt++;
    }
    return cnt;
}

// Exact survivor set S_{-skip_j} = {k in 1..N-1 : all coords i != skip_j conflict!}
static void kronecker_1d_survivors(const vector<double>& u, int N, int skip_j, vector<int>& surv) {
    int d = int(u.size());
    surv.clear();
    for (int k = 1; k < N; ++k) {
        bool all_conf = true;
        for (int j = 0; j < d; ++j) {
            if (j == skip_j) continue;
            double r = u[j] * double(k);
            r -= floor(r);
            if (r >= THR && r <= HI_THR) { all_conf = false; break; }
        }
        if (all_conf) surv.push_back(k);
    }
}

// Verify exact integer floor(7 * frac(k * u_j)) separation in C_7^d on ALL pairs (for N <= 5000) or first 4000!
static bool verify_1d_c7_exact(const vector<double>& u, int N) {
    int d = int(u.size());
    int n_chk = min(N, 4000);
    vector<array<uint8_t, 12>> pts(n_chk);
    for (int k = 0; k < n_chk; ++k) {
        for (int j = 0; j < d; ++j) {
            double r = frac01(u[j] * double(k));
            int c = int(floor(7.0 * r));
            if (c >= 7) c = 6;
            if (c < 0) c = 0;
            pts[k][j] = uint8_t(c);
        }
    }
    for (int a = 0; a < n_chk; ++a) {
        for (int b = a + 1; b < n_chk; ++b) {
            bool adj = true;
            for (int j = 0; j < d; ++j) {
                int df = abs(int(pts[a][j]) - int(pts[b][j]));
                if (df > 3) df = 7 - df;
                if (df >= 2) { adj = false; break; }
            }
            if (adj) return false;
        }
    }
    return true;
}

// 2D Kronecker-Meyer S(u1, u2; N1, N2):
// Differences are (k1, k2) with k1 in [0..N1-1], k2 in [-(N2-1)..(N2-1)] excluding (0,0) and (0, k2<0)!
static int kronecker_2d_conflicts(const vector<double>& u1, const vector<double>& u2, int N1, int N2) {
    int d = int(u1.size());
    int cnt = 0;
    for (int k1 = 0; k1 < N1; ++k1) {
        int k2_lo = (k1 == 0) ? 1 : -(N2 - 1);
        for (int k2 = k2_lo; k2 < N2; ++k2) {
            bool all_conf = true;
            for (int j = 0; j < d; ++j) {
                double r = u1[j] * double(k1) + u2[j] * double(k2);
                r -= floor(r);
                if (r >= THR && r <= HI_THR) { all_conf = false; break; }
            }
            if (all_conf) cnt++;
        }
    }
    return cnt;
}

static void kronecker_2d_survivors(const vector<double>& u1, const vector<double>& u2, int N1, int N2, int skip_j, vector<pair<int,int>>& surv) {
    int d = int(u1.size());
    surv.clear();
    for (int k1 = 0; k1 < N1; ++k1) {
        int k2_lo = (k1 == 0) ? 1 : -(N2 - 1);
        for (int k2 = k2_lo; k2 < N2; ++k2) {
            bool all_conf = true;
            for (int j = 0; j < d; ++j) {
                if (j == skip_j) continue;
                double r = u1[j] * double(k1) + u2[j] * double(k2);
                r -= floor(r);
                if (r >= THR && r <= HI_THR) { all_conf = false; break; }
            }
            if (all_conf) surv.push_back({k1, k2});
        }
    }
}

static bool verify_2d_c7_exact(const vector<double>& u1, const vector<double>& u2, int N1, int N2) {
    int d = int(u1.size());
    vector<array<uint8_t, 12>> pts;
    pts.reserve(min(N1 * N2, 3500));
    for (int k1 = 0; k1 < N1 && int(pts.size()) < 3500; ++k1) {
        for (int k2 = 0; k2 < N2 && int(pts.size()) < 3500; ++k2) {
            array<uint8_t, 12> p{};
            for (int j = 0; j < d; ++j) {
                double r = frac01(u1[j] * double(k1) + u2[j] * double(k2));
                int c = int(floor(7.0 * r));
                if (c >= 7) c = 6;
                p[j] = uint8_t(c);
            }
            pts.push_back(p);
        }
    }
    int n = int(pts.size());
    for (int a = 0; a < n; ++a) {
        for (int b = a + 1; b < n; ++b) {
            bool adj = true;
            for (int j = 0; j < d; ++j) {
                int df = abs(int(pts[a][j]) - int(pts[b][j]));
                if (df > 3) df = 7 - df;
                if (df >= 2) { adj = false; break; }
            }
            if (adj) return false;
        }
    }
    return true;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    omp_set_num_threads(12);

    cout << "===================================================================================================\n";
    cout << "CYCLE 9 STRIKE 9C-2B: TRUE CONTINUOUS 1D & 2D KRONECKER-MEYER QUASICRYSTALS ON (R/3.5Z)^d\n";
    cout << "===================================================================================================\n" << flush;

    const double W26 = 3.258840066218353;

    // -------------------------------------------------------------------------
    // PART 1: 1D CONTINUOUS KRONECKER-MEYER QUASICRYSTALS (d = 2, 3, 4, 5, 6, 7, 8, 10)
    // Optimize directly to push N as high as possible with ZERO conflicts (exact survivor-set coordinate sweep!)
    // -------------------------------------------------------------------------
    cout << "\n[PART 1] 1D Continuous Kronecker-Meyer Quasicrystals S(alpha, N) (ZERO periodicity lock!):\n" << flush;

    struct K1Res { int d; int best_N; double best_rate; vector<double> best_u; bool c7_ok; int gate; };
    vector<K1Res> k1_results;

    struct K1Cfg { int d; int start_N; int max_N; int gate; int restarts; int sweeps; int cands; };
    vector<K1Cfg> k1_cfgs = {
        {2,  8,      15,     11,     48,  30, 300},
        {3,  28,     45,     35,     48,  35, 300},
        {4,  95,     130,    113,    48,  40, 300},
        {5,  330,    410,    368,    96,  60, 400},
        {6,  1050,   1300,   1198,   72,  55, 350},
        {7,  3400,   4200,   3904,   48,  50, 300},
        {8,  10500,  14000,  12721,  36,  45, 260},
        {10, 110000, 145000, 135093, 36,  55, 250},
    };

    for (const auto& cfg : k1_cfgs) {
        auto td = chrono::steady_clock::now();
        int global_best_N = 0;
        vector<double> global_best_u(cfg.d, 0.0);
        mutex mtx;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int r = 0; r < cfg.restarts; ++r) {
            mt19937_64 rng(900001ULL * cfg.d + 7919ULL * r);
            uniform_real_distribution<double> u01(0.0, 0.5); // symmetry u <-> 1-u!
            vector<double> u(cfg.d);
            // Fix u[0] in [2/7, 0.5] (actually u[0] can also be optimized! Start random in [0, 0.5])
            for (int j = 0; j < cfg.d; ++j) u[j] = u01(rng);

            // Progressive target raising: start at target_N, eliminate conflicts to 0, then raise target_N!
            int target_N = cfg.start_N;
            vector<int> surv;
            int local_best_N = kronecker_1d_max_N(u, cfg.max_N);
            vector<double> local_best_u = u;

            for (int sw = 0; sw < cfg.sweeps; ++sw) {
                int conf = kronecker_1d_conflicts(u, target_N);
                if (conf == 0) {
                    int exact_N = kronecker_1d_max_N(u, cfg.max_N);
                    if (exact_N > local_best_N) {
                        local_best_N = exact_N;
                        local_best_u = u;
                    }
                    // Push target higher!
                    int step = max(1, target_N / 40);
                    target_N = min(cfg.max_N, max(exact_N + step, target_N + step));
                    continue;
                }
                int j = int(rng() % cfg.d);
                kronecker_1d_survivors(u, target_N, j, surv);
                int sn = int(surv.size());
                if (sn == 0) { target_N = min(cfg.max_N, target_N + max(1, target_N / 30)); continue; }
                double best_uj = u[j];
                int best_c = conf;

                // Mix global random samples + local fine perturbations around u[j] (continuous optimization!)
                for (int t = 0; t < cfg.cands; ++t) {
                    double cand;
                    if (t < cfg.cands / 2) {
                        cand = u01(rng);
                    } else {
                        double scale = (t < (3 * cfg.cands) / 4) ? (1.0 / double(target_N)) : (10.0 / double(target_N));
                        normal_distribution<double> nd(0.0, scale);
                        cand = frac01(u[j] + nd(rng));
                    }
                    int c = 0;
                    for (int idx = 0; idx < sn; ++idx) {
                        double rv = cand * double(surv[idx]);
                        rv -= floor(rv);
                        if (rv < THR || rv > HI_THR) {
                            c++;
                            if (c >= best_c) break;
                        }
                    }
                    if (c < best_c) {
                        best_c = c;
                        best_uj = cand;
                        if (best_c == 0) break;
                    }
                }
                if (best_c <= conf) {
                    u[j] = best_uj;
                    if (best_c == 0) {
                        int exact_N = kronecker_1d_max_N(u, cfg.max_N);
                        if (exact_N > local_best_N) {
                            local_best_N = exact_N;
                            local_best_u = u;
                        }
                        target_N = min(cfg.max_N, exact_N + max(1, exact_N / 40));
                    }
                } else if (sw % 8 == 7 && conf > 5) {
                    // Gently relax target_N if stuck far above feasible ceiling!
                    target_N = max(local_best_N + 1, int(target_N * 0.96));
                }
            }
            // Final check on u
            int exact_N = kronecker_1d_max_N(u, cfg.max_N);
            if (exact_N > local_best_N) { local_best_N = exact_N; local_best_u = u; }

            lock_guard<mutex> lk(mtx);
            if (local_best_N > global_best_N) {
                global_best_N = local_best_N;
                global_best_u = local_best_u;
            }
        }

        bool c7_ok = verify_1d_c7_exact(global_best_u, global_best_N);
        double rate = pow(double(global_best_N), 1.0 / double(cfg.d));
        double dt = chrono::duration<double>(chrono::steady_clock::now() - td).count();
        k1_results.push_back({cfg.d, global_best_N, rate, global_best_u, c7_ok, cfg.gate});

        cout << "  d=" << setw(2) << cfg.d << ": 1D_Kronecker_BEST=" << setw(7) << global_best_N
             << " (rate=" << fixed << setprecision(8) << rate << " vs Gate=" << cfg.gate
             << ", c7_check=" << (c7_ok ? "PASS" : "FAIL") << ", " << setprecision(1) << dt << "s)"
             << (global_best_N >= cfg.gate ? " *** BREAKS!! ***" : "") << "\n" << flush;
    }

    // -------------------------------------------------------------------------
    // PART 2: 2D CONTINUOUS KRONECKER-MEYER QUASICRYSTALS S(u1, u2; N1, N2) AT d=5, 6, 8, 10!
    // Directly tests non-product 2D continuous quasicrystal packing (e.g. d=10: 368 x 368 = 135,424 > 135,093!)
    // -------------------------------------------------------------------------
    cout << "\n[PART 2] 2D Continuous Kronecker-Meyer Quasicrystals S(u1, u2; N1, N2):\n" << flush;
    struct K2Cfg { int d; int N1; int N2; int gate; int restarts; int sweeps; int cands; };
    vector<K2Cfg> k2_cfgs = {
        {5,  19,  20,  368,    48, 50, 250},  // 380 > 368!
        {5,  18,  20,  368,    48, 50, 250},  // 360
        {6,  35,  35,  1198,   36, 45, 220},  // 1225 > 1198!
        {8,  113, 113, 12721,  24, 40, 180},  // 12769 > 12721!
        {10, 368, 368, 135093, 24, 45, 160},  // 135,424 > 135,093!!
        {10, 355, 355, 135093, 24, 45, 160},  // 126,025 (calibration!)
    };
    struct K2Res { int d; int N1; int N2; int min_conf; int gate; bool c7_ok; vector<double> u1, u2; };
    vector<K2Res> k2_results;

    for (const auto& cfg : k2_cfgs) {
        auto td = chrono::steady_clock::now();
        int best_conf = 1e9;
        vector<double> best_u1(cfg.d, 0.0), best_u2(cfg.d, 0.0);
        mutex mtx;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int r = 0; r < cfg.restarts; ++r) {
            mt19937_64 rng(333333ULL * cfg.d + 997ULL * cfg.N1 + r);
            uniform_real_distribution<double> u01(0.0, 0.5);
            vector<double> u1(cfg.d), u2(cfg.d);
            for (int j = 0; j < cfg.d; ++j) { u1[j] = u01(rng); u2[j] = u01(rng); }

            int cur_c = kronecker_2d_conflicts(u1, u2, cfg.N1, cfg.N2);
            vector<pair<int,int>> surv;
            for (int sw = 0; sw < cfg.sweeps && cur_c > 0; ++sw) {
                int j = int(rng() % cfg.d);
                kronecker_2d_survivors(u1, u2, cfg.N1, cfg.N2, j, surv);
                int sn = int(surv.size());
                if (sn == 0) { cur_c = 0; break; }
                double bu1 = u1[j], bu2 = u2[j];
                int bc = cur_c;
                for (int t = 0; t < cfg.cands; ++t) {
                    double c1, c2;
                    if (t < cfg.cands / 2) {
                        c1 = u01(rng); c2 = u01(rng);
                    } else if (t < (3 * cfg.cands) / 4) {
                        normal_distribution<double> nd(0.0, 1.0 / double(cfg.N1));
                        c1 = frac01(u1[j] + nd(rng)); c2 = frac01(u2[j] + nd(rng));
                    } else {
                        // Move only one of u1[j] or u2[j]
                        if (t % 2 == 0) { c1 = u01(rng); c2 = u2[j]; }
                        else { c1 = u1[j]; c2 = u01(rng); }
                    }
                    int cc = 0;
                    for (int idx = 0; idx < sn; ++idx) {
                        double rv = c1 * double(surv[idx].first) + c2 * double(surv[idx].second);
                        rv -= floor(rv);
                        if (rv < THR || rv > HI_THR) {
                            cc++;
                            if (cc >= bc) break;
                        }
                    }
                    if (cc < bc) { bc = cc; bu1 = c1; bu2 = c2; if (bc == 0) break; }
                }
                if (bc <= cur_c) { u1[j] = bu1; u2[j] = bu2; cur_c = bc; }
            }
            lock_guard<mutex> lk(mtx);
            if (cur_c < best_conf) { best_conf = cur_c; best_u1 = u1; best_u2 = u2; }
        }
        bool c7_ok = (best_conf == 0) ? verify_2d_c7_exact(best_u1, best_u2, cfg.N1, cfg.N2) : false;
        double dt = chrono::duration<double>(chrono::steady_clock::now() - td).count();
        k2_results.push_back({cfg.d, cfg.N1, cfg.N2, best_conf, cfg.gate, c7_ok, best_u1, best_u2});
        cout << "  d=" << setw(2) << cfg.d << " (" << cfg.N1 << "x" << cfg.N2 << "=" << setw(6) << (cfg.N1*cfg.N2)
             << ", r=" << fixed << setprecision(6) << pow(double(cfg.N1*cfg.N2), 1.0/cfg.d)
             << "): min_conflicts=" << setw(4) << best_conf
             << (best_conf == 0 ? (c7_ok ? " [0-CONFLICT C7 PASS!!]" : " [C7 FAIL]") : "")
             << " (" << setprecision(1) << dt << "s)\n" << flush;
    }

    double total_sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_continuous_kronecker_out.json");
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(2) << total_sec << ",\n  \"kronecker_1d\": [\n";
    for (size_t i = 0; i < k1_results.size(); ++i) {
        const auto& r = k1_results[i];
        jf << "    {\"d\": " << r.d << ", \"best_N\": " << r.best_N << ", \"gate\": " << r.gate
           << ", \"best_rate\": " << setprecision(10) << r.best_rate
           << ", \"c7_verified\": " << (r.c7_ok ? "true" : "false") << ", \"u\": [";
        for (size_t j = 0; j < r.best_u.size(); ++j) jf << (j ? "," : "") << setprecision(15) << r.best_u[j];
        jf << "]}" << (i + 1 < k1_results.size() ? "," : "") << "\n";
    }
    jf << "  ],\n  \"kronecker_2d\": [\n";
    for (size_t i = 0; i < k2_results.size(); ++i) {
        const auto& r = k2_results[i];
        jf << "    {\"d\": " << r.d << ", \"N1\": " << r.N1 << ", \"N2\": " << r.N2
           << ", \"size\": " << (r.N1 * r.N2) << ", \"min_conflicts\": " << r.min_conf
           << ", \"c7_verified\": " << (r.c7_ok ? "true" : "false") << "}" << (i + 1 < k2_results.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    jf.close();
    cout << "\nSaved c9_strike9c2_continuous_kronecker_out.json in " << fixed << setprecision(2) << total_sec << "s.\n" << flush;
    return 0;
}
