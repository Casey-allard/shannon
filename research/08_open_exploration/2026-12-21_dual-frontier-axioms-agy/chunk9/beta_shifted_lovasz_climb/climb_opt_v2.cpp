// climb_opt_v2.cpp — High-precision Kronecker-factored optimizer for B(H) = { X M_H X^T : X >= 0, 1^T X 1 = 1 }
// Combines:
//   - Fast Kronecker contraction O(N sum n_k)
//   - Alternating BB1/BB2 Spectral Projected Gradient with EXACT quadratic line search
//   - Ultra-sparse Gamma({0.02, 0.05, 0.15, 0.40, 1.0, 2.5}) + subset + warm-start seeds
//   - KKT-violating vertex-kick escapes + exact active-set partial-pivoting LU polish (|S| <= 200)
//   - Modes:
//       min   : minimize <M_7(lam, y), X M_H X^T> - 1
//       hunt  : scan a list of y_7 values (low to high + Dinkelbach refinement) maximizing y_cert
//       dist  : minimize ||X M_H X^T - B*||_F
//
// Compile: clang++ -O3 -march=native -std=c++17 -Wall -Wextra climb_opt_v2.cpp -o climb_opt_v2
// Delete compiled binary before finishing!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using std::vector;
static constexpr int K7 = 7;

struct Mat {
    int n = 0;
    vector<double> a;
};

struct KronM {
    vector<Mat> fac;
    vector<int> stride;
    int nH = 1;
    int N = 7;
    mutable vector<double> b1, b2;

    void init(const vector<Mat>& f) {
        fac = f;
        int r = static_cast<int>(fac.size());
        stride.assign(r, 1);
        nH = 1;
        for (int k = r - 1; k >= 0; --k) {
            stride[k] = nH;
            nH *= fac[k].n;
        }
        N = K7 * nH;
        b1.assign(N, 0.0);
        b2.assign(N, 0.0);
    }

    inline double M_H_entry(int a, int b) const {
        double p = 1.0;
        for (size_t k = 0; k < fac.size(); ++k) {
            int mk = fac[k].n;
            int sk = stride[k];
            int ak = (a / sk) % mk;
            int bk = (b / sk) % mk;
            double v = fac[k].a[ak * mk + bk];
            if (v == 0.0) return 0.0;
            p *= v;
        }
        return p;
    }

    // Y = X * M_H (X is 7 x nH row-major)
    void apply_right(const double* X, double* out) const {
        int r = static_cast<int>(fac.size());
        if (r == 0) {
            std::copy(X, X + N, out);
            return;
        }
        if (r == 1) {
            const Mat& M = fac[0];
            int m = M.n;
            const double* Ma = M.a.data();
            for (int i = 0; i < K7; ++i) {
                const double* xi = X + i * m;
                double* oi = out + i * m;
                for (int c = 0; c < m; ++c) {
                    double s = 0.0;
                    const double* mc = Ma + c * m;
                    for (int t = 0; t < m; ++t) s += xi[t] * mc[t];
                    oi[c] = s;
                }
            }
            return;
        }
        const double* src = X;
        double* dst = (r % 2 == 1) ? out : b1.data();
        for (int k = 0; k < r; ++k) {
            const Mat& M = fac[k];
            int mk = M.n;
            int sk = stride[k];
            int outer_n = nH / (mk * sk);
            const double* Ma = M.a.data();
            for (int i = 0; i < K7; ++i) {
                const double* srow = src + i * nH;
                double* drow = dst + i * nH;
                for (int o = 0; o < outer_n; ++o) {
                    int base = o * mk * sk;
                    for (int c = 0; c < mk; ++c) {
                        std::fill(drow + base + c * sk, drow + base + (c + 1) * sk, 0.0);
                    }
                    for (int c = 0; c < mk; ++c) {
                        double* dp = drow + base + c * sk;
                        const double* mc = Ma + c * mk;
                        for (int t = 0; t < mk; ++t) {
                            double mv = mc[t];
                            if (mv == 0.0) continue;
                            const double* sp = srow + base + t * sk;
                            for (int q = 0; q < sk; ++q) dp[q] += mv * sp[q];
                        }
                    }
                }
            }
            src = dst;
            if (k + 1 == r - 1) dst = out;
            else dst = (src == b1.data()) ? b2.data() : b1.data();
        }
    }

    // Apply full (M7 ⊗ M_H) * x into out
    void apply_full(const double M7[K7][K7], const double* x, double* out) const {
        // First apply M_H to each row -> into b_tmp (use separate local? No, caller passes safe buf!)
        // Wait: apply_right writes into b1/b2 and out, so we apply M_H into out, then left-multiply by M7 in place per column!
        apply_right(x, out);
        double col[K7];
        for (int a = 0; a < nH; ++a) {
            for (int i = 0; i < K7; ++i) col[i] = out[i * nH + a];
            for (int i = 0; i < K7; ++i) {
                double s = 0.0;
                for (int j = 0; j < K7; ++j) s += M7[i][j] * col[j];
                out[i * nH + a] = s;
            }
        }
    }

    inline double full_entry(const double M7[K7][K7], int u, int v) const {
        int i = u / nH, a = u % nH;
        int j = v / nH, b = v % nH;
        double m7 = M7[i][j];
        if (m7 == 0.0) return 0.0;
        return m7 * M_H_entry(a, b);
    }

    void gram_B(const double* X, const double* Y, double B[K7][K7]) const {
        for (int i = 0; i < K7; ++i) {
            const double* yi = Y + i * nH;
            for (int j = i; j < K7; ++j) {
                const double* xj = X + j * nH;
                double s = 0.0;
                for (int c = 0; c < nH; ++c) s += yi[c] * xj[c];
                B[i][j] = B[j][i] = s;
            }
        }
    }
};

static inline double dot(const double* a, const double* b, int n) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

static inline void make_M7(double lam, double y7, double M7[K7][K7]) {
    for (int i = 0; i < K7; ++i)
        for (int j = 0; j < K7; ++j)
            M7[i][j] = 0.0;
    for (int i = 0; i < K7; ++i) {
        M7[i][i] = lam;
        M7[i][(i + 1) % K7] = y7;
        M7[i][(i + 6) % K7] = y7;
    }
}

static inline void compute_tr_A7(const double B[K7][K7], double& trB, double& aB) {
    trB = 0.0;
    aB = 0.0;
    for (int i = 0; i < K7; ++i) {
        trB += B[i][i];
        aB += 2.0 * B[i][(i + 1) % K7];
    }
}

static void project_simplex(const double* v, double* out, int n, vector<double>& tmp) {
    tmp.assign(v, v + n);
    std::sort(tmp.begin(), tmp.end(), std::greater<double>());
    double cssv = 0.0, theta = 0.0;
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

static bool solve_linear_system(vector<double>& A, vector<double>& b, int k) {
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

struct QuadRes {
    double val = std::numeric_limits<double>::infinity();
    double kkt_gap = 0.0;
    double trB = 0.0;
    double aB = 0.0;
    int supp = 0;
    vector<double> x;
};

static bool active_set_polish(const KronM& KM, const double M7[K7][K7], vector<double>& x,
                              double& val_out, int max_supp = 200) {
    const int N = KM.N;
    vector<int> supp;
    for (int i = 0; i < N; ++i) if (x[i] > 1e-8) supp.push_back(i);
    if (supp.empty() || static_cast<int>(supp.size()) > max_supp) return false;

    vector<double> Mz(N), z(N);
    bool improved = false;
    double best_val = val_out;
    vector<double> best_x = x;

    for (int iter = 0; iter < 80; ++iter) {
        int k = static_cast<int>(supp.size());
        if (k == 0 || k > max_supp) break;
        vector<double> Ms(k * k), rhs(k, 1.0);
        for (int a = 0; a < k; ++a) {
            for (int b = a; b < k; ++b) {
                double e = KM.full_entry(M7, supp[a], supp[b]);
                Ms[a * k + b] = Ms[b * k + a] = e;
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
        KM.apply_full(M7, z.data(), Mz.data());
        double q = dot(z.data(), Mz.data(), N);
        double v = q - 1.0;
        if (v < best_val - 1e-15) {
            best_val = v;
            best_x = z;
            improved = true;
        }
        int argmin_g = 0;
        double ming = Mz[0];
        for (int i = 1; i < N; ++i) if (Mz[i] < ming) { ming = Mz[i]; argmin_g = i; }
        if (ming < q - 1e-11) {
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

static QuadRes eval_quad_res(const KronM& KM, const double M7[K7][K7], const vector<double>& x) {
    QuadRes r;
    r.x = x;
    vector<double> Y(KM.N), Ax(KM.N);
    double B[K7][K7];
    KM.apply_right(x.data(), Y.data());
    KM.gram_B(x.data(), Y.data(), B);
    compute_tr_A7(B, r.trB, r.aB);
    // Compute Ax = M7 * Y
    int nH = KM.nH;
    for (int i = 0; i < K7; ++i) {
        double* ai = Ax.data() + i * nH;
        std::fill(ai, ai + nH, 0.0);
        for (int j = 0; j < K7; ++j) {
            double w = M7[i][j];
            if (w == 0.0) continue;
            const double* yj = Y.data() + j * nH;
            for (int c = 0; c < nH; ++c) ai[c] += w * yj[c];
        }
    }
    double q = dot(x.data(), Ax.data(), KM.N);
    double ming = Ax[0];
    int supp = 0;
    for (int i = 0; i < KM.N; ++i) {
        if (Ax[i] < ming) ming = Ax[i];
        if (x[i] > 1e-12) ++supp;
    }
    r.val = q - 1.0;
    r.kkt_gap = ming - q;
    r.supp = supp;
    return r;
}

static void run_bbpg_quad(
    const KronM& KM, const double M7[K7][K7], const vector<double>& x0,
    int max_iter, vector<double>& best_x, double& best_val,
    vector<double>& x, vector<double>& Ax, vector<double>& g,
    vector<double>& trial, vector<double>& xn, vector<double>& d,
    vector<double>& Ad, vector<double>& tmp
) {
    const int N = KM.N;
    x = x0;
    KM.apply_full(M7, x.data(), Ax.data());
    double q = dot(x.data(), Ax.data(), N);
    double f = q - 1.0;
    for (int i = 0; i < N; ++i) g[i] = 2.0 * Ax[i];

    double step = 0.05;
    int kick_left = 4;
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
            if (kick_left > 0) {
                int argmin_g = 0;
                double ming = Ax[0];
                for (int i = 1; i < N; ++i) if (Ax[i] < ming) { ming = Ax[i]; argmin_g = i; }
                if (ming < q - 1e-10) {
                    double Mii = KM.full_entry(M7, argmin_g, argmin_g);
                    double a = q - 2.0 * ming + Mii;
                    double b = ming - q;
                    double t = (a > 1e-15) ? std::clamp(-b / a, 0.0, 1.0) : 1.0;
                    if (t > 1e-10) {
                        double om = 1.0 - t;
                        for (int i = 0; i < N; ++i) x[i] *= om;
                        x[argmin_g] += t;
                        KM.apply_full(M7, x.data(), Ax.data());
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
        KM.apply_full(M7, d.data(), Ad.data());
        double dAd = dot(d.data(), Ad.data(), N);
        double t = 1.0;
        if (dAd > 1e-16) t = std::clamp(-gd / (2.0 * dAd), 0.0, 1.0);
        double f_old = f;
        double ss = 0.0, sy = 0.0, yy = 0.0;
        for (int i = 0; i < N; ++i) {
            double si = t * d[i];
            double Axn = Ax[i] + t * Ad[i];
            double gn = 2.0 * Axn;
            double yi = gn - g[i];
            x[i] += si;
            Ax[i] = Axn;
            g[i] = gn;
            ss += si * si;
            sy += si * yi;
            yy += yi * yi;
        }
        if ((it & 63) == 63) {
            double sum = 0.0;
            for (int i = 0; i < N; ++i) { if (x[i] < 0.0) x[i] = 0.0; sum += x[i]; }
            double inv = 1.0 / sum;
            for (int i = 0; i < N; ++i) x[i] *= inv;
            KM.apply_full(M7, x.data(), Ax.data());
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
                step = std::min(1e3, step * 2.0);
            }
        }
    }
    if (f < best_val) {
        best_val = f;
        best_x = x;
    }
}

static QuadRes solve_quad_min(const KronM& KM, const double M7[K7][K7],
                              const vector<vector<double>>& extra_x0,
                              int n_rand, int max_iter, uint64_t seed) {
    const int N = KM.N;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    std::gamma_distribution<double> G_arr[] = {
        std::gamma_distribution<double>(0.02, 1.0),
        std::gamma_distribution<double>(0.05, 1.0),
        std::gamma_distribution<double>(0.15, 1.0),
        std::gamma_distribution<double>(0.40, 1.0),
        std::gamma_distribution<double>(1.00, 1.0),
        std::gamma_distribution<double>(2.50, 1.0),
    };
    vector<double> x(N), Ax(N), g(N), trial(N), xn(N), d(N), Ad(N), tmp(N), x0(N);
    vector<double> best_x;
    double best_val = std::numeric_limits<double>::infinity();

    // 1. Uniform
    std::fill(x0.begin(), x0.end(), 1.0 / N);
    run_bbpg_quad(KM, M7, x0, max_iter, best_x, best_val, x, Ax, g, trial, xn, d, Ad, tmp);

    // 2. Extra warm-starts
    for (const auto& ex : extra_x0) {
        if (static_cast<int>(ex.size()) != N) continue;
        run_bbpg_quad(KM, M7, ex, max_iter, best_x, best_val, x, Ax, g, trial, xn, d, Ad, tmp);
    }

    // 3. Multi-alpha Gamma + sparse random subsets
    for (int t = 0; t < n_rand; ++t) {
        int m = t % 8;
        if (m < 6) {
            double s = 0.0;
            for (int i = 0; i < N; ++i) { x0[i] = G_arr[m](rng); s += x0[i]; }
            if (s <= 0.0) { x0[t % N] = 1.0; s = 1.0; }
            for (int i = 0; i < N; ++i) x0[i] /= s;
        } else {
            std::fill(x0.begin(), x0.end(), 0.0);
            int k = (m == 6) ? (5 + static_cast<int>(rng() % std::max(1, std::min(N, 25))))
                             : (10 + static_cast<int>(rng() % std::max(1, std::min(N, 60))));
            double s = 0.0;
            for (int j = 0; j < k; ++j) {
                int idx = static_cast<int>(rng() % N);
                double v = 0.2 + U01(rng);
                x0[idx] += v;
                s += v;
            }
            for (int i = 0; i < N; ++i) x0[i] /= s;
        }
        run_bbpg_quad(KM, M7, x0, max_iter, best_x, best_val, x, Ax, g, trial, xn, d, Ad, tmp);
    }

    // 4. Local perturbations around best + active-set LU polish!
    if (!best_x.empty()) {
        for (int p = 0; p < 12; ++p) {
            x0 = best_x;
            double sc = (p < 6) ? 0.02 : 0.15;
            double s = 0.0;
            for (int i = 0; i < N; ++i) {
                if (p < 6 && x0[i] == 0.0) {
                    if (U01(rng) < 0.05) x0[i] = sc * 0.1 * U01(rng);
                } else {
                    x0[i] = std::max(0.0, x0[i] + sc * U01(rng) / std::sqrt(N));
                }
                s += x0[i];
            }
            if (s > 0.0) for (int i = 0; i < N; ++i) x0[i] /= s;
            run_bbpg_quad(KM, M7, x0, max_iter, best_x, best_val, x, Ax, g, trial, xn, d, Ad, tmp);
        }
        for (int rep = 0; rep < 3; ++rep) {
            bool imp = active_set_polish(KM, M7, best_x, best_val, 200);
            if (!imp) break;
            run_bbpg_quad(KM, M7, best_x, max_iter, best_x, best_val, x, Ax, g, trial, xn, d, Ad, tmp);
        }
    }
    return eval_quad_res(KM, M7, best_x);
}

static KronM read_kron(std::istream& in) {
    int r;
    in >> r;
    vector<int> dims(r);
    for (int k = 0; k < r; ++k) in >> dims[k];
    vector<Mat> fac(r);
    for (int k = 0; k < r; ++k) {
        fac[k].n = dims[k];
        fac[k].a.resize(dims[k] * dims[k]);
        for (int t = 0; t < dims[k] * dims[k]; ++t) in >> fac[k].a[t];
    }
    KronM KM;
    KM.init(fac);
    return KM;
}

static vector<vector<double>> read_extra(std::istream& in, int N) {
    int nx;
    in >> nx;
    vector<vector<double>> ex;
    for (int e = 0; e < nx; ++e) {
        int nnz;
        in >> nnz;
        vector<double> x0(N, 0.0);
        double s = 0.0;
        for (int t = 0; t < nnz; ++t) {
            int idx; double v;
            in >> idx >> v;
            if (idx >= 0 && idx < N && v >= 0.0) { x0[idx] = v; s += v; }
        }
        if (s > 0.0) { for (double& v : x0) v /= s; ex.push_back(std::move(x0)); }
    }
    return ex;
}

static void dump_sparse_x(const std::string& path, const vector<double>& x, int nH) {
    std::ofstream fout(path);
    fout << std::setprecision(17);
    int nnz = 0;
    for (double v : x) if (v > 0.0) ++nnz;
    fout << nnz << "\n";
    for (int i = 0; i < K7; ++i)
        for (int a = 0; a < nH; ++a) {
            double v = x[i * nH + a];
            if (v > 0.0) fout << i << " " << a << " " << v << "\n";
        }
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::ifstream fin(argv[1]);
    if (!fin) return 1;
    std::string mode;
    fin >> mode;
    std::cout << std::setprecision(17);

    if (mode == "min") {
        double lam, y7;
        fin >> lam >> y7;
        KronM KM = read_kron(fin);
        auto ex = read_extra(fin, KM.N);
        int n_rand, max_iter; uint64_t seed;
        fin >> n_rand >> max_iter >> seed;
        double M7[K7][K7];
        make_M7(lam, y7, M7);
        auto r = solve_quad_min(KM, M7, ex, n_rand, max_iter, seed);
        double yc = (r.aB > 1e-14) ? (1.0 - lam * r.trB) / r.aB : -1.0;
        std::cout << "MIN " << r.val << " " << r.kkt_gap << " " << r.supp
                  << " " << r.trB << " " << r.aB << " " << yc << "\n";
        if (argc >= 3) dump_sparse_x(argv[2], r.x, KM.nH);
    } else if (mode == "hunt") {
        double lam; int ny;
        fin >> lam >> ny;
        vector<double> ys(ny);
        for (int i = 0; i < ny; ++i) fin >> ys[i];
        KronM KM = read_kron(fin);
        auto ex = read_extra(fin, KM.N);
        int n_rand, max_iter; uint64_t seed;
        fin >> n_rand >> max_iter >> seed;

        double best_y = -1e18;
        int inf_flag = 0;
        double best_ysrc = 0.0;
        QuadRes best_r;
        vector<vector<double>> cur_ex = ex;

        for (int k = 0; k < ny; ++k) {
            double M7[K7][K7];
            make_M7(lam, ys[k], M7);
            auto r = solve_quad_min(KM, M7, cur_ex, n_rand, max_iter, seed + 97ULL * k);
            if (r.aB <= 1e-14 && lam * r.trB < 1.0 - 1e-14) {
                inf_flag = 1;
                best_r = r;
                best_ysrc = ys[k];
                best_y = 1e30;
                break;
            }
            if (r.aB > 1e-14) {
                double yc = (1.0 - lam * r.trB) / r.aB;
                if (yc > best_y) {
                    best_y = yc;
                    best_r = r;
                    best_ysrc = ys[k];
                }
            }
            // Keep both original extras and current best!
            cur_ex = ex;
            if (!best_r.x.empty()) cur_ex.push_back(best_r.x);
            if (!r.x.empty() && k > 0) cur_ex.push_back(r.x);
        }

        // Exact Dinkelbach refinement from best_r!
        if (!inf_flag && best_y > 1.0 && !best_r.x.empty()) {
            for (int di = 0; di < 6; ++di) {
                double prev_y = best_y;
                double M7[K7][K7];
                make_M7(lam, best_y, M7);
                auto r = solve_quad_min(KM, M7, {best_r.x}, std::max(30, n_rand / 3), max_iter, seed + 5000ULL + di);
                if (r.aB <= 1e-14 && lam * r.trB < 1.0 - 1e-14) {
                    inf_flag = 1;
                    best_r = r;
                    best_y = 1e30;
                    break;
                }
                if (r.aB > 1e-14) {
                    double yc = (1.0 - lam * r.trB) / r.aB;
                    if (yc > best_y + 1e-13) { best_y = yc; best_r = r; }
                }
                if (std::abs(best_y - prev_y) < 1e-11) break;
            }
            // Final exact polish strictly below threshold so q < 0!
            double y_pol = best_y - 1e-7;
            double M7[K7][K7];
            make_M7(lam, y_pol, M7);
            auto rp = solve_quad_min(KM, M7, {best_r.x}, std::max(20, n_rand / 4), max_iter * 2, seed + 9999ULL);
            if (rp.aB > 1e-14) {
                double yc = (1.0 - lam * rp.trB) / rp.aB;
                if (yc >= best_y - 1e-12) { best_y = std::max(best_y, yc); best_r = rp; }
            }
        }
        std::cout << "HUNT " << best_y << " " << best_r.val << " " << best_r.kkt_gap
                  << " " << best_r.supp << " " << best_r.trB << " " << best_r.aB
                  << " " << best_ysrc << " " << inf_flag << "\n";
        if (argc >= 3) dump_sparse_x(argv[2], best_r.x, KM.nH);
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
