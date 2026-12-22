// Fast matrix-free simplex quadratic minimizer for Kronecker products
//   min_{x in Delta_{N-1}}  x^T (M^{(0)} \otimes ... \otimes M^{(d-1)}) x - 1
//
// Features:
//   - Cache-friendly, NEON-vectorizable factorized Kronecker matvec O(N sum n_m)
//   - Alternating BB1/BB2 Spectral Projected Gradient with exact quadratic line search
//   - Active-set KKT polish (partial-pivoting LU on support |S| <= 160) + KKT-violating
//     vertex addition escapes
//   - Structured starts:
//       * caller-supplied x0 vectors
//       * caller-supplied independent-set seeds I, plus high-Hamming shifted-copy
//         blow-ups I U (I + delta), 2^d binary-shift blow-ups, and Hamming-1/2/3 neighbors
//       * uniform, random sparse subsets, Dirichlet across alpha in {0.02..2.5}
//   - Modes:
//       * `min`   : minimize once for the given factor matrices
//       * `sweep` : sweep y values for r copies of M(lam, y) = lam*I_7 + y*A_7
//                   tensored with fixed extra factor matrices
//       * `bisect`: binary search for y_min in [y_lo, y_hi] where min >= -tol
//
// Compile:
//   clang++ -O3 -march=native -std=c++17 shifted_cop_opt.cpp -o shifted_cop_opt
// (Remember to delete the compiled binary before finishing!)

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

struct Factor {
    int n;
    std::vector<double> data; // row-major n x n
};

struct KronOp {
    std::vector<Factor> factors;
    std::vector<int> strides;
    int d = 0;
    int N = 1;
    mutable std::vector<double> bufA, bufB;

    void init(std::vector<Factor> f) {
        factors = std::move(f);
        d = static_cast<int>(factors.size());
        strides.assign(d, 1);
        N = 1;
        for (int m = d - 1; m >= 0; --m) {
            strides[m] = N;
            N *= factors[m].n;
        }
        bufA.assign(N, 0.0);
        bufB.assign(N, 0.0);
    }

    void matvec(const double* x, double* out) const {
        if (d == 0) return;
        const double* src = x;
        double* dst = (d == 1) ? out : bufA.data();
        for (int m = d - 1; m >= 0; --m) {
            if (m == 0) dst = out;
            else if (src == bufA.data()) dst = bufB.data();
            else dst = bufA.data();

            const int nm = factors[m].n;
            const int inner = strides[m];
            const int outer = N / (nm * inner);
            const double* M = factors[m].data.data();

            if (inner == 1) {
                for (int o = 0; o < outer; ++o) {
                    const double* srow = src + o * nm;
                    double* drow = dst + o * nm;
                    for (int r = 0; r < nm; ++r) {
                        const double* Mr = M + r * nm;
                        double acc = 0.0;
                        for (int c = 0; c < nm; ++c) acc += Mr[c] * srow[c];
                        drow[r] = acc;
                    }
                }
            } else {
                std::fill(dst, dst + N, 0.0);
                for (int o = 0; o < outer; ++o) {
                    const int base = o * nm * inner;
                    for (int r = 0; r < nm; ++r) {
                        double* drow = dst + base + r * inner;
                        const double* Mr = M + r * nm;
                        for (int c = 0; c < nm; ++c) {
                            const double coef = Mr[c];
                            if (coef == 0.0) continue;
                            const double* srow = src + base + c * inner;
                            for (int j = 0; j < inner; ++j) drow[j] += coef * srow[j];
                        }
                    }
                }
            }
            src = dst;
        }
    }

    double entry(int u, int v) const {
        double prod = 1.0;
        for (int m = 0; m < d; ++m) {
            int um = (u / strides[m]) % factors[m].n;
            int vm = (v / strides[m]) % factors[m].n;
            prod *= factors[m].data[um * factors[m].n + vm];
            if (prod == 0.0) return 0.0;
        }
        return prod;
    }

    int shift_vertex(int u, const std::vector<int>& delta) const {
        int res = 0;
        for (int m = 0; m < d; ++m) {
            int um = (u / strides[m]) % factors[m].n;
            int vm = (um + delta[m]) % factors[m].n;
            if (vm < 0) vm += factors[m].n;
            res += vm * strides[m];
        }
        return res;
    }
};

static inline void project_simplex(const double* v, double* out, int n, std::vector<double>& tmp) {
    tmp.assign(v, v + n);
    std::sort(tmp.begin(), tmp.end(), std::greater<double>());
    double cssv = 0.0;
    double theta = 0.0;
    for (int i = 0; i < n; ++i) {
        cssv += tmp[i];
        double t = (cssv - 1.0) / static_cast<double>(i + 1);
        if (tmp[i] - t > 0.0) theta = t;
    }
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        double val = v[i] - theta;
        if (val < 0.0) val = 0.0;
        out[i] = val;
        sum += val;
    }
    if (sum > 0.0) {
        double inv = 1.0 / sum;
        for (int i = 0; i < n; ++i) out[i] *= inv;
    }
}

static bool solve_linear_system(std::vector<double>& A, std::vector<double>& b, int k) {
    for (int i = 0; i < k; ++i) {
        int piv = i;
        double maxv = std::abs(A[i * k + i]);
        for (int r = i + 1; r < k; ++r) {
            double v = std::abs(A[r * k + i]);
            if (v > maxv) { maxv = v; piv = r; }
        }
        if (maxv < 1e-13) return false;
        if (piv != i) {
            for (int c = i; c < k; ++c) std::swap(A[i * k + c], A[piv * k + c]);
            std::swap(b[i], b[piv]);
        }
        double inv = 1.0 / A[i * k + i];
        for (int r = i + 1; r < k; ++r) {
            double f = A[r * k + i] * inv;
            A[r * k + i] = 0.0;
            for (int c = i + 1; c < k; ++c) A[r * k + c] -= f * A[i * k + c];
            b[r] -= f * b[i];
        }
    }
    for (int i = k - 1; i >= 0; --i) {
        double s = b[i];
        for (int c = i + 1; c < k; ++c) s -= A[i * k + c] * b[c];
        b[i] = s / A[i * k + i];
    }
    return true;
}

struct OptResult {
    double val = std::numeric_limits<double>::infinity(); // x^T M x - 1
    double kkt_gap = 0.0;                                 // min_i (Mx)_i - x^T M x
    int supp_size = 0;
    std::string tag;
    std::vector<double> x;
};

static double dot(const double* a, const double* b, int n) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

static bool active_set_kkt_polish(const KronOp& op, std::vector<double>& x, double& val_out,
                                  int max_supp = 160) {
    const int N = op.N;
    std::vector<int> supp;
    for (int i = 0; i < N; ++i) if (x[i] > 1e-8) supp.push_back(i);
    if (supp.empty() || static_cast<int>(supp.size()) > max_supp) return false;

    std::vector<double> Mz(N), z(N);
    bool improved = false;
    double best_val = val_out;
    std::vector<double> best_x = x;

    for (int iter = 0; iter < 80; ++iter) {
        int k = static_cast<int>(supp.size());
        if (k == 0 || k > max_supp) break;
        std::vector<double> Ms(k * k), rhs(k, 1.0);
        for (int a = 0; a < k; ++a) {
            for (int b = a; b < k; ++b) {
                double e = op.entry(supp[a], supp[b]);
                Ms[a * k + b] = e;
                Ms[b * k + a] = e;
            }
        }
        if (!solve_linear_system(Ms, rhs, k)) break;
        double denom = 0.0;
        for (int a = 0; a < k; ++a) denom += rhs[a];
        if (denom <= 1e-14) break;
        int min_idx = 0;
        double min_entry = rhs[0] / denom;
        for (int a = 1; a < k; ++a) {
            double v = rhs[a] / denom;
            if (v < min_entry) { min_entry = v; min_idx = a; }
        }
        if (min_entry < -1e-12) {
            supp.erase(supp.begin() + min_idx);
            continue;
        }
        std::fill(z.begin(), z.end(), 0.0);
        double s = 0.0;
        for (int a = 0; a < k; ++a) {
            double v = std::max(0.0, rhs[a] / denom);
            z[supp[a]] = v;
            s += v;
        }
        if (s <= 0.0) break;
        for (int a = 0; a < k; ++a) z[supp[a]] /= s;
        op.matvec(z.data(), Mz.data());
        double q = dot(z.data(), Mz.data(), N);
        double v = q - 1.0;
        if (v < best_val - 1e-15) {
            best_val = v;
            best_x = z;
            improved = true;
        }
        int argmin_g = 0;
        double ming = Mz[0];
        for (int i = 1; i < N; ++i) {
            if (Mz[i] < ming) { ming = Mz[i]; argmin_g = i; }
        }
        if (ming < q - 1e-10) {
            if (std::find(supp.begin(), supp.end(), argmin_g) == supp.end()) {
                supp.push_back(argmin_g);
                continue;
            }
        }
        break;
    }
    if (improved) {
        x = std::move(best_x);
        val_out = best_val;
    }
    return improved;
}

// One BB-PG trajectory with alternating BB1/BB2, exact quadratic line search,
// and KKT-violating vertex kick escapes.
static void run_bbpg(const KronOp& op, const std::vector<double>& x0,
                     int max_iter, OptResult& best, const std::string& tag,
                     std::vector<double>& x, std::vector<double>& Ax,
                     std::vector<double>& g, std::vector<double>& trial,
                     std::vector<double>& xn, std::vector<double>& d,
                     std::vector<double>& Ad, std::vector<double>& tmp,
                     double early_stop = -1e100) {
    const int N = op.N;
    x = x0;
    op.matvec(x.data(), Ax.data());
    double q = dot(x.data(), Ax.data(), N);
    double f = q - 1.0;
    for (int i = 0; i < N; ++i) g[i] = 2.0 * Ax[i];

    double step = 0.05;
    int kick_left = 3;
    for (int it = 0; it < max_iter; ++it) {
        for (int i = 0; i < N; ++i) trial[i] = x[i] - step * g[i];
        project_simplex(trial.data(), xn.data(), N, tmp);
        double dnorm2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double di = xn[i] - x[i];
            d[i] = di;
            dnorm2 += di * di;
        }
        double gd = dot(g.data(), d.data(), N);
        if (dnorm2 < 1e-22 || gd >= -1e-16) {
            // Try a KKT-violating vertex kick before terminating
            if (kick_left > 0) {
                int argmin_g = 0;
                double ming = Ax[0];
                for (int i = 1; i < N; ++i) {
                    if (Ax[i] < ming) { ming = Ax[i]; argmin_g = i; }
                }
                if (ming < q - 1e-10) {
                    // Exact line search along (1 - t) x + t e_{argmin_g}
                    double Mii = op.entry(argmin_g, argmin_g);
                    // f(t) = (1-t)^2 q + 2 t (1-t) ming + t^2 Mii - 1
                    double a = q - 2.0 * ming + Mii;
                    double b = ming - q;
                    double t = (a > 1e-15) ? std::clamp(-b / a, 0.0, 1.0) : 1.0;
                    if (t > 1e-10) {
                        double om = 1.0 - t;
                        for (int i = 0; i < N; ++i) x[i] *= om;
                        x[argmin_g] += t;
                        op.matvec(x.data(), Ax.data());
                        q = dot(x.data(), Ax.data(), N);
                        f = q - 1.0;
                        for (int i = 0; i < N; ++i) g[i] = 2.0 * Ax[i];
                        step = 0.2;
                        --kick_left;
                        continue;
                    }
                }
            }
            break;
        }
        op.matvec(d.data(), Ad.data());
        double dAd = dot(d.data(), Ad.data(), N);
        double t = 1.0;
        if (dAd > 1e-16) {
            t = std::clamp(-gd / (2.0 * dAd), 0.0, 1.0);
        }
        double f_old = f;
        double ss = 0.0, sy = 0.0, yy = 0.0;
        for (int i = 0; i < N; ++i) {
            double s_i = t * d[i];
            double Ax_new = Ax[i] + t * Ad[i];
            double g_new = 2.0 * Ax_new;
            double y_i = g_new - g[i];
            x[i] += s_i;
            Ax[i] = Ax_new;
            g[i] = g_new;
            ss += s_i * s_i;
            sy += s_i * y_i;
            yy += y_i * y_i;
        }
        // Renormalize occasionally to kill drift
        if ((it & 63) == 63) {
            double sum = 0.0;
            for (int i = 0; i < N; ++i) { if (x[i] < 0.0) x[i] = 0.0; sum += x[i]; }
            double inv = 1.0 / sum;
            for (int i = 0; i < N; ++i) x[i] *= inv;
            op.matvec(x.data(), Ax.data());
            for (int i = 0; i < N; ++i) g[i] = 2.0 * Ax[i];
        }
        q = dot(x.data(), Ax.data(), N);
        f = q - 1.0;
        if (f > f_old + 1e-13) {
            step *= 0.25;
            if (step < 1e-12) break;
        } else {
            if (sy > 1e-16) {
                double sbb = ((it & 1) == 0 || yy <= 1e-16) ? (ss / sy) : (sy / yy);
                step = std::clamp(sbb, 1e-8, 1e4);
            } else {
                // Negative curvature! Step boldly!
                step = std::min(1e3, step * 2.0);
            }
        }
        if (f < early_stop) break;
    }
    if (f < best.val) {
        best.val = f;
        best.x = x;
        best.tag = tag;
    }
}

static std::vector<double> indicator_vec(int N, const std::vector<int>& verts) {
    std::vector<double> x(N, 0.0);
    if (verts.empty()) return x;
    double w = 1.0 / static_cast<double>(verts.size());
    for (int v : verts) if (v >= 0 && v < N) x[v] += w;
    double s = 0.0;
    for (double v : x) s += v;
    if (s > 0.0) for (double& v : x) v /= s;
    return x;
}

static OptResult optimize_op(const KronOp& op,
                             const std::vector<std::vector<int>>& seeds,
                             const std::vector<std::vector<double>>& extra_x0,
                             int n_rand, int n_shift_trials, uint64_t rng_seed,
                             int max_iter, double early_stop = -1e100,
                             bool do_polish = true) {
    const int N = op.N;
    std::mt19937_64 rng(rng_seed);
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    std::gamma_distribution<double> G_arr[] = {
        std::gamma_distribution<double>(0.02, 1.0),
        std::gamma_distribution<double>(0.05, 1.0),
        std::gamma_distribution<double>(0.15, 1.0),
        std::gamma_distribution<double>(0.40, 1.0),
        std::gamma_distribution<double>(1.00, 1.0),
        std::gamma_distribution<double>(2.50, 1.0),
    };

    OptResult best;
    std::vector<double> x(N), Ax(N), g(N), trial(N), xn(N), d(N), Ad(N), tmp(N), x0(N);

    // 1. Uniform start
    std::fill(x0.begin(), x0.end(), 1.0 / static_cast<double>(N));
    run_bbpg(op, x0, max_iter, best, "uniform", x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
    if (best.val < early_stop) goto finalize;

    // 2. Caller-provided x0 starts
    for (size_t i = 0; i < extra_x0.size(); ++i) {
        if (static_cast<int>(extra_x0[i].size()) != N) continue;
        double s = 0.0;
        for (int j = 0; j < N; ++j) { x0[j] = std::max(0.0, extra_x0[i][j]); s += x0[j]; }
        if (s <= 1e-15) continue;
        for (int j = 0; j < N; ++j) x0[j] /= s;
        run_bbpg(op, x0, max_iter, best, "extra_" + std::to_string(i),
                 x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
        if (best.val < early_stop) goto finalize;
    }

    // 3. Independent-set seeds + high-Hamming shifted-copy blow-ups
    for (size_t si = 0; si < seeds.size(); ++si) {
        const auto& I = seeds[si];
        if (I.empty()) continue;

        // Pure IS
        x0 = indicator_vec(N, I);
        run_bbpg(op, x0, max_iter, best, "seed" + std::to_string(si) + "_pure",
                 x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
        if (best.val < early_stop) goto finalize;

        // Perturbed pure IS
        for (double noise : {0.02, 0.25}) {
            x0 = indicator_vec(N, I);
            double s = 0.0;
            for (int j = 0; j < N; ++j) { x0[j] += noise * U01(rng) / static_cast<double>(N); s += x0[j]; }
            for (int j = 0; j < N; ++j) x0[j] /= s;
            run_bbpg(op, x0, max_iter, best, "seed" + std::to_string(si) + "_pert",
                     x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
            if (best.val < early_stop) goto finalize;
        }

        // Standard shifted copies: all-ones, all-twos, all-threes, single-axis, pair-axis
        std::vector<std::vector<int>> deltas;
        deltas.push_back(std::vector<int>(op.d, 1));
        deltas.push_back(std::vector<int>(op.d, 2));
        deltas.push_back(std::vector<int>(op.d, 3));
        for (int m = 0; m < op.d; ++m) {
            std::vector<int> e(op.d, 0);
            e[m] = 1;
            deltas.push_back(e);
        }
        for (int m1 = 0; m1 < op.d; ++m1) {
            for (int m2 = m1 + 1; m2 < op.d; ++m2) {
                std::vector<int> e(op.d, 0);
                e[m1] = 1; e[m2] = 1;
                deltas.push_back(e);
            }
        }
        // Random nonzero shifts
        for (int t = 0; t < n_shift_trials; ++t) {
            std::vector<int> e(op.d, 0);
            bool nz = false;
            for (int m = 0; m < op.d; ++m) {
                e[m] = static_cast<int>(rng() % static_cast<uint64_t>(op.factors[m].n));
                if (e[m] != 0) nz = true;
            }
            if (nz) deltas.push_back(e);
        }

        for (size_t di = 0; di < deltas.size(); ++di) {
            const auto& del = deltas[di];
            double eps_list[2] = {0.15, 0.50};
            for (double eps : eps_list) {
                std::fill(x0.begin(), x0.end(), 0.0);
                double w0 = (1.0 - eps) / static_cast<double>(I.size());
                double w1 = eps / static_cast<double>(I.size());
                for (int v : I) {
                    x0[v] += w0;
                    x0[op.shift_vertex(v, del)] += w1;
                }
                std::string tname = "seed" + std::to_string(si) + "_sh" + std::to_string(di)
                                    + "_e" + (eps < 0.3 ? "15" : "50");
                run_bbpg(op, x0, max_iter, best, tname, x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
                if (best.val < early_stop) goto finalize;
            }
        }

        // All 2^d binary shifts {0,1}^d blow-up (uniform & weighted r^hw)
        if (op.d <= 5) {
            int nmask = 1 << op.d;
            for (double r : {0.35, 1.0}) {
                std::fill(x0.begin(), x0.end(), 0.0);
                double s = 0.0;
                for (int mask = 0; mask < nmask; ++mask) {
                    int hw = 0;
                    std::vector<int> del(op.d, 0);
                    for (int m = 0; m < op.d; ++m) {
                        if ((mask >> m) & 1) { del[m] = 1; ++hw; }
                    }
                    double w = std::pow(r, hw);
                    for (int v : I) {
                        x0[op.shift_vertex(v, del)] += w;
                        s += w;
                    }
                }
                for (double& val : x0) val /= s;
                run_bbpg(op, x0, max_iter, best,
                         "seed" + std::to_string(si) + "_all2d_" + (r < 0.5 ? "w" : "u"),
                         x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
                if (best.val < early_stop) goto finalize;
            }
        }
    }

    // 4. Random Dirichlet + sparse subset starts
    for (int s = 0; s < n_rand; ++s) {
        if (s % 7 == 6) {
            // Random sparse subset of size k ~ sqrt(N) to 3*sqrt(N)
            int k = std::max(2, std::min(N, static_cast<int>(std::sqrt(N) * (0.8 + 2.5 * U01(rng)))));
            std::fill(x0.begin(), x0.end(), 0.0);
            double sum = 0.0;
            for (int t = 0; t < k; ++t) {
                int idx = static_cast<int>(rng() % static_cast<uint64_t>(N));
                double w = 0.5 + U01(rng);
                x0[idx] += w;
                sum += w;
            }
            for (double& val : x0) val /= sum;
            run_bbpg(op, x0, max_iter, best, "sparse_" + std::to_string(s),
                     x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
        } else {
            auto& G = G_arr[s % 6];
            double sum = 0.0;
            for (int j = 0; j < N; ++j) { double w = G(rng); x0[j] = w; sum += w; }
            if (sum <= 0.0) continue;
            double inv = 1.0 / sum;
            for (int j = 0; j < N; ++j) x0[j] *= inv;
            run_bbpg(op, x0, max_iter, best, "dir" + std::to_string(s % 6) + "_" + std::to_string(s),
                     x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
        }
        if (best.val < early_stop) goto finalize;
    }

finalize:
    if (do_polish && !best.x.empty()) {
        active_set_kkt_polish(op, best.x, best.val, 160);
        // Re-run short BB-PG from polished point in case adding a vertex opened a descent dir
        run_bbpg(op, best.x, 300, best, best.tag + "+pol", x, Ax, g, trial, xn, d, Ad, tmp, early_stop);
        active_set_kkt_polish(op, best.x, best.val, 160);
    }
    if (!best.x.empty()) {
        op.matvec(best.x.data(), Ax.data());
        double q = dot(best.x.data(), Ax.data(), N);
        best.val = q - 1.0;
        double ming = Ax[0];
        for (int i = 1; i < N; ++i) if (Ax[i] < ming) ming = Ax[i];
        best.kkt_gap = ming - q;
        int supp = 0;
        for (int i = 0; i < N; ++i) if (best.x[i] > 1e-6) ++supp;
        best.supp_size = supp;
    }
    return best;
}

static Factor make_c7_factor(double lam, double y) {
    Factor f;
    f.n = 7;
    f.data.assign(49, 0.0);
    for (int i = 0; i < 7; ++i) {
        f.data[i * 7 + i] = lam;
        f.data[i * 7 + ((i + 1) % 7)] = y;
        f.data[i * 7 + ((i + 6) % 7)] = y;
    }
    return f;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: shifted_cop_opt <input_file> [dump_best_x_file]\n";
        return 1;
    }
    std::ifstream in(argv[1]);
    if (!in) {
        std::cerr << "Failed to open input file: " << argv[1] << "\n";
        return 1;
    }
    std::string mode;
    in >> mode;
    std::cout << std::setprecision(15);

    if (mode == "min") {
        int d;
        in >> d;
        std::vector<Factor> factors(d);
        for (int m = 0; m < d; ++m) {
            in >> factors[m].n;
            factors[m].data.resize(factors[m].n * factors[m].n);
        }
        for (int m = 0; m < d; ++m) {
            for (double& v : factors[m].data) in >> v;
        }
        KronOp op;
        op.init(std::move(factors));

        int n_seeds;
        in >> n_seeds;
        std::vector<std::vector<int>> seeds(n_seeds);
        for (int i = 0; i < n_seeds; ++i) {
            int sz; in >> sz;
            seeds[i].resize(sz);
            for (int& v : seeds[i]) in >> v;
        }
        int n_extra;
        in >> n_extra;
        std::vector<std::vector<double>> extra_x0(n_extra);
        for (int i = 0; i < n_extra; ++i) {
            extra_x0[i].resize(op.N);
            for (double& v : extra_x0[i]) in >> v;
        }
        int n_rand, n_shift, max_iter;
        uint64_t rng_seed;
        in >> n_rand >> n_shift >> max_iter >> rng_seed;

        OptResult res = optimize_op(op, seeds, extra_x0, n_rand, n_shift, rng_seed, max_iter);
        std::cout << "RESULT " << res.val << " " << res.kkt_gap << " " << res.supp_size
                  << " " << res.tag << "\n";
        if (argc >= 3) {
            std::ofstream xo(argv[2]);
            xo << std::setprecision(17);
            for (int i = 0; i < op.N; ++i) {
                if (i) xo << " ";
                xo << res.x[i];
            }
            xo << "\n";
        }
        return 0;
    }

    if (mode == "sweep") {
        // r copies of M(lam, y) on C_7, plus d_extra fixed factors
        int r, d_extra;
        double lam;
        in >> r >> lam >> d_extra;
        std::vector<Factor> extra(d_extra);
        for (int m = 0; m < d_extra; ++m) {
            in >> extra[m].n;
            extra[m].data.resize(extra[m].n * extra[m].n);
        }
        for (int m = 0; m < d_extra; ++m) {
            for (double& v : extra[m].data) in >> v;
        }
        int n_seeds;
        in >> n_seeds;
        std::vector<std::vector<int>> seeds(n_seeds);
        for (int i = 0; i < n_seeds; ++i) {
            int sz; in >> sz;
            seeds[i].resize(sz);
            for (int& v : seeds[i]) in >> v;
        }
        int n_y;
        in >> n_y;
        std::vector<double> ys(n_y);
        for (double& y : ys) in >> y;
        int n_rand, n_shift, max_iter;
        uint64_t rng_seed;
        in >> n_rand >> n_shift >> max_iter >> rng_seed;

        std::vector<std::vector<double>> warm;
        for (int yi = 0; yi < n_y; ++yi) {
            double y = ys[yi];
            std::vector<Factor> fs;
            for (int k = 0; k < r; ++k) fs.push_back(make_c7_factor(lam, y));
            for (const auto& ef : extra) fs.push_back(ef);
            KronOp op;
            op.init(std::move(fs));
            OptResult res = optimize_op(op, seeds, warm, n_rand, n_shift,
                                        rng_seed + static_cast<uint64_t>(yi) * 1009ULL, max_iter);
            std::cout << "SWEEP " << y << " " << res.val << " " << res.kkt_gap
                      << " " << res.supp_size << " " << res.tag << "\n";
            if (!res.x.empty()) {
                if (warm.size() > 2) warm.erase(warm.begin());
                warm.push_back(res.x);
            }
        }
        return 0;
    }

    if (mode == "bisect") {
        int r, d_extra, steps;
        double lam, y_lo, y_hi;
        in >> r >> lam >> d_extra >> y_lo >> y_hi >> steps;
        std::vector<Factor> extra(d_extra);
        for (int m = 0; m < d_extra; ++m) {
            in >> extra[m].n;
            extra[m].data.resize(extra[m].n * extra[m].n);
        }
        for (int m = 0; m < d_extra; ++m) {
            for (double& v : extra[m].data) in >> v;
        }
        int n_seeds;
        in >> n_seeds;
        std::vector<std::vector<int>> seeds(n_seeds);
        for (int i = 0; i < n_seeds; ++i) {
            int sz; in >> sz;
            seeds[i].resize(sz);
            for (int& v : seeds[i]) in >> v;
        }
        int n_rand, n_shift, max_iter;
        uint64_t rng_seed;
        in >> n_rand >> n_shift >> max_iter >> rng_seed;

        std::vector<std::vector<double>> warm;
        double last_neg_val = 0.0;
        double last_pos_val = 0.0;
        int last_neg_supp = 0;
        std::string last_neg_tag;
        for (int s = 0; s < steps; ++s) {
            double mid = 0.5 * (y_lo + y_hi);
            std::vector<Factor> fs;
            for (int k = 0; k < r; ++k) fs.push_back(make_c7_factor(lam, mid));
            for (const auto& ef : extra) fs.push_back(ef);
            KronOp op;
            op.init(std::move(fs));
            OptResult res = optimize_op(op, seeds, warm, n_rand, n_shift,
                                        rng_seed + static_cast<uint64_t>(s) * 997ULL,
                                        max_iter, -1e-6, true);
            if (!res.x.empty()) {
                warm.clear();
                warm.push_back(res.x);
            }
            if (res.val < -1e-11) {
                y_lo = mid;
                last_neg_val = res.val;
                last_neg_supp = res.supp_size;
                last_neg_tag = res.tag;
            } else {
                y_hi = mid;
                last_pos_val = res.val;
            }
        }
        std::cout << "BISECT " << y_lo << " " << y_hi << " " << last_neg_val
                  << " " << last_pos_val << " " << last_neg_supp << " " << last_neg_tag << "\n";
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
