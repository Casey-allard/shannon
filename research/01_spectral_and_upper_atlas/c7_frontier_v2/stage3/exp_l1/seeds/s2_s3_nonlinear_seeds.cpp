#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double L_TORUS = 3.5;
static constexpr double HALF_L = 1.75;
static constexpr double TWO_PI_OVER_L = 2.0 * 3.14159265358979323846 / L_TORUS;

static inline double wrap_L(double x) {
    x = std::fmod(x, L_TORUS);
    if (x < 0.0) x += L_TORUS;
    return x;
}

static inline double dist_L(double a, double b) {
    double d = std::fabs(a - b);
    return (d <= HALF_L) ? d : (L_TORUS - d);
}

// Fast exact pairwise evaluator with spatial grid bucketing along first 3 coords (width 3.5/3 = 1.1667 > 1.0!)
// Wait: 3 bins per axis of width 1.16667 > 1.0 means ANY two points with L_inf < 1.0 MUST be in same or adjacent bin mod 3
// -> all 3 bins! Instead, use 3 bins of width 1.1667? No, 3 bins wraps to all 3!
// Use 3? No, if width w = L / B, then dist < 1.0 implies bin diff <= ceil(1.0 / w) = ceil(B / 3.5).
// For B = 3: ceil(3/3.5) = 1 -> 3 bins (all!). For B = 4: w = 0.875, ceil(1/0.875) = 2 -> 5 bins (all!).
// For B = 7: w = 0.5, dist < 1.0 implies |bin_a - bin_b|_7 <= 2 -> 5/7 per axis! Wait: (5/7)^5 = 0.186, (5/7)^6 = 0.133!
// Actually, for L_inf distance < 1.0, EVERY coordinate has |x_j - y_j|_3.5 < 1.0!
// On 7 bins of width 0.5: if |a - b|_3.5 < 1.0, then bin difference mod 7 is in {-2, -1, 0, 1, 2}!
// Even better: for N <= 4000, exact O(N^2) with early-exit on first coordinate >= 1.0 is SUPER fast!
// Let's sort points by coord 0 (with circular window +/- 1.05): that ALREADY cuts pairs by (2.1 / 3.5) = 0.6x,
// and checking coord 1..d-1 immediately exits whenever |x_j - y_j| >= thresh (~71% exit on coord 1 alone!).
struct PairStats {
    double r_min;
    int n_coll;      // pairs with r < 1.0
    double deficit;  // sum of (1 - r)^2 for r < 1.0
    int worst_a, worst_b;
};

static PairStats eval_points_exact(const std::vector<double>& X, int N, int d, double cutoff = 1.0) {
    // Sort indices by coordinate 0
    std::vector<int> ord(N);
    for (int i = 0; i < N; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
        return X[(size_t)a * d] < X[(size_t)b * d];
    });
    std::vector<double> Xs((size_t)N * d);
    for (int i = 0; i < N; ++i) {
        int a = ord[i];
        for (int j = 0; j < d; ++j) Xs[(size_t)i * d + j] = X[(size_t)a * d + j];
    }

    double g_rmin = HALF_L;
    int g_ncoll = 0;
    double g_def = 0.0;
    int g_wa = -1, g_wb = -1;

    // For large N, check pairs within circular coord-0 window < max(cutoff, current_rmin) -> safe upper bound 1.05
    double win0 = std::max(cutoff, 1.05);

    #pragma omp parallel
    {
        double l_rmin = HALF_L;
        int l_ncoll = 0;
        double l_def = 0.0;
        int l_wa = -1, l_wb = -1;

        #pragma omp for schedule(dynamic, 32)
        for (int i = 0; i < N; ++i) {
            const double* xi = &Xs[(size_t)i * d];
            double x0 = xi[0];
            // Scan forward until circular gap exceeds win0 (and also wrap around end)
            for (int k = 1; k < N; ++k) {
                int j = i + k;
                double d0;
                if (j < N) {
                    d0 = Xs[(size_t)j * d] - x0;
                    if (d0 >= win0 && (L_TORUS - d0) >= win0) {
                        // Jump to wrap-around region!
                        double target = x0 + (L_TORUS - win0);
                        if (target >= L_TORUS) break;
                        // Binary search for first index with Xs[pos*d] >= target
                        int lo = j, hi = N;
                        while (lo < hi) {
                            int mid = (lo + hi) >> 1;
                            if (Xs[(size_t)mid * d] < target) lo = mid + 1;
                            else hi = mid;
                        }
                        if (lo >= N) break;
                        k = lo - i - 1;
                        continue;
                    }
                    if (d0 > HALF_L) d0 = L_TORUS - d0;
                } else {
                    break;
                }
                const double* xj = &Xs[(size_t)j * d];
                double mx = d0;
                // Early exit if mx already >= cutoff and >= l_rmin
                double lim = std::max(cutoff, l_rmin);
                if (mx >= lim) continue;
                bool skip = false;
                for (int c = 1; c < d; ++c) {
                    double dc = std::fabs(xi[c] - xj[c]);
                    if (dc > HALF_L) dc = L_TORUS - dc;
                    if (dc > mx) {
                        mx = dc;
                        if (mx >= lim) { skip = true; break; }
                    }
                }
                if (skip) continue;
                if (mx < l_rmin) {
                    l_rmin = mx;
                    l_wa = ord[i];
                    l_wb = ord[j];
                }
                if (mx < cutoff) {
                    ++l_ncoll;
                    double gap = cutoff - mx;
                    l_def += gap * gap;
                }
            }
        }
        #pragma omp critical
        {
            if (l_rmin < g_rmin) { g_rmin = l_rmin; g_wa = l_wa; g_wb = l_wb; }
            g_ncoll += l_ncoll;
            g_def += l_def;
        }
    }
    return {g_rmin, g_ncoll, g_def, g_wa, g_wb};
}

// Fast candidate-pair-list evaluator for optimizing small deformations around a high-rmin base lattice!
// Collect all pairs (a < b) with r_base(a, b) < margin (e.g. 1.15). Any deformation with max disp < 0.075
// can ONLY collide on pairs in this candidate list! Then verify EXACTLY at the end!
struct CandPair { int a, b; };

static std::vector<CandPair> build_cand_pairs(const std::vector<double>& X, int N, int d, double margin) {
    std::vector<int> ord(N);
    for (int i = 0; i < N; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
        return X[(size_t)a * d] < X[(size_t)b * d];
    });
    std::vector<double> Xs((size_t)N * d);
    for (int i = 0; i < N; ++i) {
        int a = ord[i];
        for (int j = 0; j < d; ++j) Xs[(size_t)i * d + j] = X[(size_t)a * d + j];
    }

    int nt = omp_get_max_threads();
    std::vector<std::vector<CandPair>> tp(nt);
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        #pragma omp for schedule(dynamic, 32)
        for (int i = 0; i < N; ++i) {
            const double* xi = &Xs[(size_t)i * d];
            double x0 = xi[0];
            for (int j = i + 1; j < N; ++j) {
                double d0 = Xs[(size_t)j * d] - x0;
                if (d0 >= margin && (L_TORUS - d0) >= margin) {
                    double target = x0 + (L_TORUS - margin);
                    if (target >= L_TORUS) break;
                    int lo = j, hi = N;
                    while (lo < hi) {
                        int mid = (lo + hi) >> 1;
                        if (Xs[(size_t)mid * d] < target) lo = mid + 1;
                        else hi = mid;
                    }
                    if (lo >= N) break;
                    j = lo - 1;
                    continue;
                }
                const double* xj = &Xs[(size_t)j * d];
                bool ok = true;
                for (int c = 1; c < d; ++c) {
                    double dc = std::fabs(xi[c] - xj[c]);
                    if (dc > HALF_L) dc = L_TORUS - dc;
                    if (dc >= margin) { ok = false; break; }
                }
                if (ok) {
                    int oa = ord[i], ob = ord[j];
                    if (oa > ob) std::swap(oa, ob);
                    tp[tid].push_back({oa, ob});
                }
            }
        }
    }
    std::vector<CandPair> out;
    for (auto& v : tp) out.insert(out.end(), v.begin(), v.end());
    return out;
}

static PairStats eval_on_pairs(const std::vector<double>& X, int d, const std::vector<CandPair>& pairs) {
    double rmin = HALF_L;
    int ncoll = 0;
    double def = 0.0;
    int wa = -1, wb = -1;
    for (const auto& p : pairs) {
        const double* xa = &X[(size_t)p.a * d];
        const double* xb = &X[(size_t)p.b * d];
        double mx = 0.0;
        for (int c = 0; c < d; ++c) {
            double dc = std::fabs(xa[c] - xb[c]);
            if (dc > HALF_L) dc = L_TORUS - dc;
            if (dc > mx) mx = dc;
        }
        if (mx < rmin) { rmin = mx; wa = p.a; wb = p.b; }
        if (mx < 1.0) {
            ++ncoll;
            double g = 1.0 - mx;
            def += g * g;
        }
    }
    return {rmin, ncoll, def, wa, wb};
}

// Smooth periodic quadratic spline on [0, 3.5): psi(u) = s*(1-|s|) where s in [-1,1]
static inline double periodic_quad(double u) {
    double s = std::fmod(u, L_TORUS);
    if (s < 0.0) s += L_TORUS;
    double t = 2.0 * s / L_TORUS - 1.0; // in [-1, 1)
    return 4.0 * t * (1.0 - std::fabs(t)); // C^1, in [-1, 1], vanishes at 0, L/2
}

static void save_bin(const std::string& path, const std::vector<double>& X) {
    std::ofstream f(path, std::ios::binary);
    f.write(reinterpret_cast<const char*>(X.data()), (std::streamsize)(X.size() * sizeof(double)));
}

static bool load_bin(const std::string& path, std::vector<double>& X, int N, int d) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    X.resize((size_t)N * d);
    f.read(reinterpret_cast<char*>(X.data()), (std::streamsize)(X.size() * sizeof(double)));
    return (bool)f;
}

// Mode 1: Optimize det(J)=1 quadratic-phase nonlinear fibration on top of base X0
// x_j <- x_j + sum_{a!=j} c_{j,a} psi(x_a - phi_{j,a}) + sum_{a<b, a,b!=j} q_{j,a,b} psi(x_a) psi(x_b) (mod 3.5)
// Applied sequentially j = 0..d-1 so exact det(J) === 1!
static void optimize_s2_quad(const std::vector<double>& X0, int N, int d,
                             std::vector<double>& Xbest, PairStats& best_ps,
                             uint64_t seed, double time_sec) {
    auto pairs = build_cand_pairs(X0, N, d, 1.18);
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> n01(0.0, 1.0);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Parameters: per coord j, (d-1) linear-psi weights, (d-1) phases, (d-1)(d-2)/2 cross-quad weights,
    // plus 4 resonant internal-phase quadratic/harmonic terms along index t!
    int n_cross = (d - 1) * (d - 2) / 2;
    int p_per_j = 2 * (d - 1) + n_cross + 3;
    int P = d * p_per_j;
    std::vector<double> theta(P, 0.0), best_theta(P, 0.0);

    auto apply_fibration = [&](const std::vector<double>& th, std::vector<double>& Xout) {
        Xout = X0;
        for (int j = 0; j < d; ++j) {
            int off = j * p_per_j;
            const double* c_lin = &th[off];
            const double* phi_lin = &th[off + (d - 1)];
            const double* q_cross = &th[off + 2 * (d - 1)];
            double a_tquad = th[off + 2 * (d - 1) + n_cross];
            double a_tsin = th[off + 2 * (d - 1) + n_cross + 1];
            double a_tcos = th[off + 2 * (d - 1) + n_cross + 2];

            // Pre-extract other axes for sequential det(J)=1 shear
            std::vector<int> others;
            others.reserve(d - 1);
            for (int a = 0; a < d; ++a) if (a != j) others.push_back(a);

            for (int i = 0; i < N; ++i) {
                double* xi = &Xout[(size_t)i * d];
                double shift = 0.0;
                double pv[16];
                for (int u = 0; u < d - 1; ++u) {
                    pv[u] = periodic_quad(xi[others[u]] - phi_lin[u]);
                    shift += c_lin[u] * pv[u];
                }
                int idx = 0;
                for (int u = 0; u < d - 1; ++u) {
                    for (int v = u + 1; v < d - 1; ++v) {
                        shift += q_cross[idx++] * pv[u] * pv[v];
                    }
                }
                double tn = (double)i / (double)N;
                double qt = 4.0 * tn * (1.0 - tn) - 0.5;
                shift += a_tquad * qt + a_tsin * std::sin(2.0 * 3.14159265358979323846 * tn)
                                      + a_tcos * std::cos(2.0 * 3.14159265358979323846 * tn);
                // Clamp max single-axis shear to keep candidate list 100% valid
                if (shift > 0.08) shift = 0.08;
                if (shift < -0.08) shift = -0.08;
                xi[j] = wrap_L(xi[j] + shift);
            }
        }
    };

    Xbest = X0;
    best_ps = eval_points_exact(X0, N, d, 1.0);
    auto obj = [](const PairStats& ps) -> double {
        double wg = std::max(0.0, 1.0 - ps.r_min);
        return -(25.0 * wg * wg + 3.0 * wg + 2.0 * ps.deficit + 1e-6 * ps.n_coll);
    };
    double best_sc = obj(best_ps);

    std::vector<double> Xcur(X0.size());
    auto t0 = std::chrono::steady_clock::now();
    int restarts = 0;
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < time_sec) {
        ++restarts;
        // Initialize near 0 (or near best_theta)
        if (restarts % 2 == 1) {
            theta = best_theta;
        } else {
            std::fill(theta.begin(), theta.end(), 0.0);
            for (int j = 0; j < d; ++j) {
                int off = j * p_per_j;
                for (int u = 0; u < d - 1; ++u) theta[off + (d - 1) + u] = u01(rng) * L_TORUS;
            }
        }
        apply_fibration(theta, Xcur);
        PairStats cur_ps = eval_on_pairs(Xcur, d, pairs);
        double cur_sc = obj(cur_ps);

        int n_steps = (N <= 1200) ? 700 : (N <= 4000 ? 250 : 90);
        double step_amp = 0.015;
        for (int s = 0; s < n_steps; ++s) {
            double frac = (double)s / (double)n_steps;
            double amp = step_amp * std::pow(0.05, frac);
            double temp = 1e-4 * std::pow(1e-3, frac);
            std::vector<double> cand = theta;
            int n_mut = 1 + (int)(rng() % 4);
            for (int m = 0; m < n_mut; ++m) {
                int idx = (int)(rng() % P);
                int loc = idx % p_per_j;
                if (loc >= (d - 1) && loc < 2 * (d - 1)) {
                    cand[idx] = wrap_L(cand[idx] + n01(rng) * 0.4);
                } else {
                    cand[idx] += n01(rng) * amp;
                }
            }
            apply_fibration(cand, Xcur);
            PairStats ps = eval_on_pairs(Xcur, d, pairs);
            double sc = obj(ps);
            if (sc >= cur_sc || u01(rng) < std::exp((sc - cur_sc) / temp)) {
                theta = std::move(cand);
                cur_ps = ps;
                cur_sc = sc;
                if (sc > best_sc + 1e-12) {
                    // Verify exact!
                    PairStats exact_ps = eval_points_exact(Xcur, N, d, 1.0);
                    double exact_sc = obj(exact_ps);
                    if (exact_sc > best_sc + 1e-12) {
                        best_sc = exact_sc;
                        best_ps = exact_ps;
                        best_theta = theta;
                        Xbest = Xcur;
                    }
                }
            }
        }
    }
}

// Mode 2: Optimize Keller Parity-Fiber Nonlinear Shifts (S3)
// Applies K measure-preserving piecewise-constant Keller hyperplane slips:
//   if x[axis_ctrl] in [theta_r, theta_r + width_r) mod 3.5: x[axis_shift] += delta_r (mod 3.5)
// AND optional 2-bit XOR Keller parity shifts (Mackey style):
//   if (bit(x[a1]) ^ bit(x[a2])) == 1: x[axis_shift] += delta_r (mod 3.5)
struct KellerOp {
    int mode;       // 0 = 1-axis slab, 1 = 2-axis XOR parity (Mackey!)
    int shift_axis;
    int ctrl_a;
    int ctrl_b;
    double theta_a;
    double theta_b;
    double width_a; // e.g. 1.75 (half-torus!)
    double delta;
};

static void apply_keller(const std::vector<double>& X0, int N, int d,
                         const std::vector<KellerOp>& ops, std::vector<double>& Xout) {
    Xout = X0;
    for (const auto& op : ops) {
        if (std::fabs(op.delta) < 1e-12) continue;
        for (int i = 0; i < N; ++i) {
            double* xi = &Xout[(size_t)i * d];
            bool trigger = false;
            if (op.mode == 0) {
                double u = wrap_L(xi[op.ctrl_a] - op.theta_a);
                trigger = (u < op.width_a);
            } else {
                double ua = wrap_L(xi[op.ctrl_a] - op.theta_a);
                double ub = wrap_L(xi[op.ctrl_b] - op.theta_b);
                int ba = (ua < HALF_L) ? 1 : 0;
                int bb = (ub < HALF_L) ? 1 : 0;
                trigger = ((ba ^ bb) == 1);
            }
            if (trigger) {
                xi[op.shift_axis] = wrap_L(xi[op.shift_axis] + op.delta);
            }
        }
    }
}

static void optimize_s3_keller(const std::vector<double>& X0, int N, int d,
                               std::vector<double>& Xbest, PairStats& best_ps,
                               std::vector<KellerOp>& best_ops,
                               uint64_t seed, double time_sec) {
    auto pairs = build_cand_pairs(X0, N, d, 1.22);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> n01(0.0, 1.0);

    int K_ops = d + 2; // mix of 1-axis slab slips and 2-axis XOR Mackey parity slips
    Xbest = X0;
    best_ps = eval_points_exact(X0, N, d, 1.0);
    auto obj = [](const PairStats& ps) -> double {
        double wg = std::max(0.0, 1.0 - ps.r_min);
        return -(25.0 * wg * wg + 3.0 * wg + 2.0 * ps.deficit + 1e-6 * ps.n_coll);
    };
    double best_sc = obj(best_ps);

    auto rand_op = [&]() -> KellerOp {
        KellerOp op;
        op.mode = (rng() % 2 == 0) ? 1 : 0; // favor Mackey 2-bit XOR + slab
        op.shift_axis = (int)(rng() % d);
        do { op.ctrl_a = (int)(rng() % d); } while (op.ctrl_a == op.shift_axis);
        do { op.ctrl_b = (int)(rng() % d); } while (op.ctrl_b == op.shift_axis || op.ctrl_b == op.ctrl_a);
        op.theta_a = u01(rng) * L_TORUS;
        op.theta_b = u01(rng) * L_TORUS;
        op.width_a = 0.75 + u01(rng) * 2.0; // slab width in [0.75, 2.75]
        op.delta = n01(rng) * 0.025;
        return op;
    };

    best_ops.clear();
    std::vector<double> Xcur(X0.size());
    auto t0 = std::chrono::steady_clock::now();
    int restarts = 0;
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < time_sec) {
        ++restarts;
        std::vector<KellerOp> ops(K_ops);
        if (restarts % 2 == 1 && !best_ops.empty()) {
            ops = best_ops;
        } else {
            for (int r = 0; r < K_ops; ++r) {
                ops[r] = rand_op();
                ops[r].delta = n01(rng) * 0.008;
            }
        }
        apply_keller(X0, N, d, ops, Xcur);
        PairStats cur_ps = eval_on_pairs(Xcur, d, pairs);
        double cur_sc = obj(cur_ps);

        int n_steps = (N <= 1200) ? 700 : (N <= 4000 ? 250 : 90);
        for (int s = 0; s < n_steps; ++s) {
            double frac = (double)s / (double)n_steps;
            double temp = 1e-4 * std::pow(1e-3, frac);
            std::vector<KellerOp> cand = ops;
            int r = (int)(rng() % K_ops);
            int mv = (int)(rng() % 4);
            if (mv == 0) {
                cand[r].delta += n01(rng) * 0.015 * (1.0 - 0.8 * frac);
                if (cand[r].delta > 0.09) cand[r].delta = 0.09;
                if (cand[r].delta < -0.09) cand[r].delta = -0.09;
            } else if (mv == 1) {
                cand[r].theta_a = wrap_L(cand[r].theta_a + n01(rng) * 0.35);
                cand[r].theta_b = wrap_L(cand[r].theta_b + n01(rng) * 0.35);
            } else if (mv == 2) {
                cand[r].width_a = std::clamp(cand[r].width_a + n01(rng) * 0.25, 0.5, 3.0);
            } else {
                cand[r] = rand_op();
                cand[r].delta = n01(rng) * 0.015;
            }
            apply_keller(X0, N, d, cand, Xcur);
            PairStats ps = eval_on_pairs(Xcur, d, pairs);
            double sc = obj(ps);
            if (sc >= cur_sc || u01(rng) < std::exp((sc - cur_sc) / temp)) {
                ops = std::move(cand);
                cur_ps = ps;
                cur_sc = sc;
                if (sc > best_sc + 1e-12) {
                    PairStats exact_ps = eval_points_exact(Xcur, N, d, 1.0);
                    double exact_sc = obj(exact_ps);
                    if (exact_sc > best_sc + 1e-12) {
                        best_sc = exact_sc;
                        best_ps = exact_ps;
                        best_ops = ops;
                        Xbest = Xcur;
                    }
                }
            }
        }
    }
}

// Mode 3: Fast C++ OpenMP nonlinear lift from certified discrete set (N0 -> N)
// 1) Keep base points at exact 0.5*I_int (r_min=1.0), insert (N - N0) points at deepest torus holes (25k OpenMP samples + local hill-climb)
// 2) Apply tiny det(J)=1 quadratic shear breaking Z_7 grid symmetry, then fast sparse-pair L_beta elastic opening (beta=20 -> 64)
static void run_lift(const std::vector<double>& X0_base, int N0, int N, int d,
                     std::vector<double>& Xout, PairStats& best_ps, uint64_t seed) {
    Xout.assign((size_t)N * d, 0.0);
    std::copy(X0_base.begin(), X0_base.end(), Xout.begin());
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> n01(0.0, 1.0);

    int cur_N = N0;
    int n_cands = (N <= 500) ? 32000 : 12000;
    for (int add = 0; add < N - N0; ++add) {
        std::vector<double> cands((size_t)n_cands * d);
        for (size_t i = 0; i < cands.size(); ++i) cands[i] = u01(rng) * L_TORUS;

        int best_ci = 0;
        double best_r = -1.0;
        #pragma omp parallel
        {
            int l_ci = 0;
            double l_r = -1.0;
            #pragma omp for schedule(static)
            for (int c = 0; c < n_cands; ++c) {
                const double* xc = &cands[(size_t)c * d];
                double r_c = HALF_L;
                for (int i = 0; i < cur_N; ++i) {
                    const double* xi = &Xout[(size_t)i * d];
                    double mx = 0.0;
                    for (int j = 0; j < d; ++j) {
                        double dj = std::fabs(xc[j] - xi[j]);
                        if (dj > HALF_L) dj = L_TORUS - dj;
                        if (dj > mx) mx = dj;
                    }
                    if (mx < r_c) {
                        r_c = mx;
                        if (r_c <= l_r) break;
                    }
                }
                if (r_c > l_r) { l_r = r_c; l_ci = c; }
            }
            #pragma omp critical
            {
                if (l_r > best_r) { best_r = l_r; best_ci = l_ci; }
            }
        }
        std::vector<double> pt(d);
        for (int j = 0; j < d; ++j) pt[j] = cands[(size_t)best_ci * d + j];
        // Local hill-climb to deepen hole
        double step = 0.20;
        for (int it = 0; it < 200; ++it) {
            std::vector<double> prop(d);
            for (int j = 0; j < d; ++j) prop[j] = wrap_L(pt[j] + n01(rng) * step);
            double r_p = HALF_L;
            for (int i = 0; i < cur_N; ++i) {
                const double* xi = &Xout[(size_t)i * d];
                double mx = 0.0;
                for (int j = 0; j < d; ++j) {
                    double dj = std::fabs(prop[j] - xi[j]);
                    if (dj > HALF_L) dj = L_TORUS - dj;
                    if (dj > mx) mx = dj;
                }
                if (mx < r_p) { r_p = mx; if (r_p <= best_r) break; }
            }
            if (r_p > best_r) { best_r = r_p; pt = prop; }
            step *= 0.985;
        }
        for (int j = 0; j < d; ++j) Xout[(size_t)cur_N * d + j] = pt[j];
        ++cur_N;
    }

    // Apply gentle det(J)=1 quadratic shear (amplitude 0.004) to break Z_7 grid degeneracy cleanly
    for (int j = 0; j < d; ++j) {
        int a = (j + 1) % d, b = (j + 2) % d;
        for (int i = 0; i < N; ++i) {
            double* xi = &Xout[(size_t)i * d];
            double sh = 0.004 * periodic_quad(xi[a]) + 0.003 * periodic_quad(xi[a]) * periodic_quad(xi[b]);
            xi[j] = wrap_L(xi[j] + sh);
        }
    }

    // Fast OpenMP sparse-pair smooth L_beta elastic opening (rebuilding candidate list every 35 steps!)
    std::vector<double> Xbest = Xout;
    best_ps = eval_points_exact(Xout, N, d, 1.0);
    std::vector<double> F((size_t)N * d, 0.0);
    std::vector<CandPair> pairs;
    double lr = 0.025;
    for (int it = 0; it < 280; ++it) {
        if (it % 35 == 0) pairs = build_cand_pairs(Xout, N, d, 1.15);
        double beta = (it < 100) ? 20.0 : ((it < 200) ? 40.0 : 64.0);
        double target = 1.01;
        std::fill(F.begin(), F.end(), 0.0);

        #pragma omp parallel
        {
            std::vector<double> lF((size_t)N * d, 0.0);
            double dv[16], ab[16], rat[16];
            #pragma omp for schedule(static)
            for (size_t pi = 0; pi < pairs.size(); ++pi) {
                int a = pairs[pi].a, b = pairs[pi].b;
                const double* xa = &Xout[(size_t)a * d];
                const double* xb = &Xout[(size_t)b * d];
                double mx = 0.0;
                for (int j = 0; j < d; ++j) {
                    double df = xa[j] - xb[j];
                    if (df > HALF_L) df -= L_TORUS;
                    else if (df < -HALF_L) df += L_TORUS;
                    dv[j] = df;
                    ab[j] = std::fabs(df);
                    if (ab[j] > mx) mx = ab[j];
                }
                if (mx >= target) continue;
                double smx = std::max(mx, 1e-12);
                double srb = 0.0;
                for (int j = 0; j < d; ++j) {
                    rat[j] = ab[j] / smx;
                    srb += std::pow(rat[j], beta);
                }
                double rs = smx * std::pow(srb, 1.0 / beta);
                if (rs >= target) continue;
                double ov = target - rs;
                double denom = std::pow(srb, 1.0 - 1.0 / beta) + 1e-30;
                for (int j = 0; j < d; ++j) {
                    double sgn = (dv[j] >= 0.0) ? 1.0 : -1.0;
                    double g = 2.0 * ov * sgn * std::pow(rat[j], beta - 1.0) / denom;
                    lF[(size_t)a * d + j] += g;
                    lF[(size_t)b * d + j] -= g;
                }
            }
            #pragma omp critical
            {
                for (size_t idx = 0; idx < F.size(); ++idx) F[idx] += lF[idx];
            }
        }
        // Apply capped update
        for (int i = 0; i < N; ++i) {
            double fn2 = 0.0;
            for (int j = 0; j < d; ++j) fn2 += F[(size_t)i * d + j] * F[(size_t)i * d + j];
            double fn = std::sqrt(fn2);
            double sc = (fn > 1e-12) ? (lr / std::max(fn, 1.0)) : 0.0;
            for (int j = 0; j < d; ++j) {
                Xout[(size_t)i * d + j] = wrap_L(Xout[(size_t)i * d + j] + sc * F[(size_t)i * d + j]);
            }
        }
        lr *= 0.993;
        if (it % 20 == 19) {
            PairStats ps = eval_points_exact(Xout, N, d, 1.0);
            if (ps.r_min > best_ps.r_min + 1e-9 ||
                (std::fabs(ps.r_min - best_ps.r_min) < 1e-9 && ps.deficit < best_ps.deficit)) {
                best_ps = ps;
                Xbest = Xout;
            }
        }
    }
    Xout = Xbest;
}

int main(int argc, char** argv) {
    // CLI: ./s2_s3_nonlinear_seeds <mode: s2|s3|lift> <d> <N> <in_bin> <out_bin> <time_sec_or_N0> <seed>
    if (argc < 8) {
        fprintf(stderr, "Usage: %s <s2|s3|lift> <d> <N> <in_bin> <out_bin> <time_sec_or_N0> <seed>\n", argv[0]);
        return 1;
    }
    std::string mode = argv[1];
    int d = std::atoi(argv[2]);
    int N = std::atoi(argv[3]);
    std::string in_bin = argv[4];
    std::string out_bin = argv[5];
    double arg6 = std::atof(argv[6]);
    uint64_t seed = std::strtoull(argv[7], nullptr, 10);

    std::vector<double> X0, Xbest;
    PairStats ps0{0, 0, 0, -1, -1}, ps_best{0, 0, 0, -1, -1};
    if (mode == "lift") {
        int N0 = (int)std::llround(arg6);
        if (!load_bin(in_bin, X0, N0, d)) {
            fprintf(stderr, "Failed to load %s\n", in_bin.c_str());
            return 1;
        }
        ps0 = eval_points_exact(X0, N0, d, 1.0);
        run_lift(X0, N0, N, d, Xbest, ps_best, seed);
    } else {
        if (!load_bin(in_bin, X0, N, d)) {
            fprintf(stderr, "Failed to load %s\n", in_bin.c_str());
            return 1;
        }
        ps0 = eval_points_exact(X0, N, d, 1.0);
        if (mode == "s2") {
            optimize_s2_quad(X0, N, d, Xbest, ps_best, seed, arg6);
        } else if (mode == "s3") {
            std::vector<KellerOp> ops;
            optimize_s3_keller(X0, N, d, Xbest, ps_best, ops, seed, arg6);
        } else {
            fprintf(stderr, "Unknown mode %s\n", mode.c_str());
            return 1;
        }
    }
    save_bin(out_bin, Xbest);
    printf("{\"mode\":\"%s\",\"d\":%d,\"N\":%d,\"r_min_init\":%.8f,\"n_coll_init\":%d,\"r_min\":%.8f,\"n_coll\":%d,\"deficit\":%.8e}\n",
           mode.c_str(), d, N, ps0.r_min, ps0.n_coll, ps_best.r_min, ps_best.n_coll, ps_best.deficit);
    return 0;
}
