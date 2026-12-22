// climb_opt.cpp — Fast Kronecker-factored optimizer for B(H) = { X M_H X^T : X >= 0, 1^T X 1 = 1 }
// Supports:
//   min        : min_{X in Delta} <M_7(lam, y), X M_H X^T> - 1
//   dist       : min_{X in Delta} ||X M_H X^T - B*||_F
//   ratio      : Dinkelbach + multi-start search for sup_{X in Delta} (1 - lam tr(B)) / <A_7, B>
//   zero_edge  : min_{X in Delta} tr(B) + mu * <A_7, B>
//
// Compile: clang++ -O3 -march=native -std=c++17 -Wall -Wextra climb_opt.cpp -o climb_opt
// Delete compiled binary after finishing!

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
    vector<double> a; // row-major n x n
    inline double operator()(int r, int c) const { return a[r * n + c]; }
};

struct KronM {
    vector<Mat> fac;
    vector<int> stride; // stride for each factor within [0..n-1]
    int n = 1;
    // Scratch buffers of size 7 * n
    mutable vector<double> b1, b2;

    void init(const vector<Mat>& f) {
        fac = f;
        int r = static_cast<int>(fac.size());
        stride.assign(r, 1);
        n = 1;
        for (int k = r - 1; k >= 0; --k) {
            stride[k] = n;
            n *= fac[k].n;
        }
        b1.assign(K7 * n, 0.0);
        b2.assign(K7 * n, 0.0);
    }

    // Compute Y = X * (M_0 ⊗ M_1 ⊗ ... ⊗ M_{r-1}) where X is 7 x n row-major.
    // Result is returned in out (size 7 * n).
    void apply_right(const double* X, double* out) const {
        int r = static_cast<int>(fac.size());
        if (r == 0) {
            std::copy(X, X + K7 * n, out);
            return;
        }
        if (r == 1) {
            const Mat& M = fac[0];
            int m = M.n;
            for (int i = 0; i < K7; ++i) {
                const double* xi = X + i * m;
                double* oi = out + i * m;
                for (int c = 0; c < m; ++c) {
                    double s = 0.0;
                    const double* mc = M.a.data() + c * m; // M symmetric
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
            int outer_n = n / (mk * sk);
            const double* Ma = M.a.data();
            // For each row i in 0..6, each outer block, each inner offset
            for (int i = 0; i < K7; ++i) {
                const double* srow = src + i * n;
                double* drow = dst + i * n;
                for (int o = 0; o < outer_n; ++o) {
                    int base = o * mk * sk;
                    for (int c = 0; c < mk; ++c) {
                        double* dp = drow + base + c * sk;
                        std::fill(dp, dp + sk, 0.0);
                    }
                    for (int c = 0; c < mk; ++c) {
                        double* dp = drow + base + c * sk;
                        const double* mc = Ma + c * mk; // M symmetric
                        for (int t = 0; t < mk; ++t) {
                            double mv = mc[t];
                            if (mv == 0.0) continue;
                            const double* sp = srow + base + t * sk;
                            for (int q = 0; q < sk; ++q) {
                                dp[q] += mv * sp[q];
                            }
                        }
                    }
                }
            }
            src = dst;
            if (k + 1 == r - 1) {
                dst = out;
            } else {
                dst = (src == b1.data()) ? b2.data() : b1.data();
            }
        }
    }

    // Compute B = Y * X^T (7 x 7 symmetric)
    void gram_B(const double* X, const double* Y, double B[K7][K7]) const {
        for (int i = 0; i < K7; ++i) {
            const double* yi = Y + i * n;
            for (int j = i; j < K7; ++j) {
                const double* xj = X + j * n;
                double s = 0.0;
                for (int c = 0; c < n; ++c) s += yi[c] * xj[c];
                B[i][j] = B[j][i] = s;
            }
        }
    }
};

// Exact Euclidean projection onto the probability simplex {x >= 0, sum x = 1}
static void project_simplex(const vector<double>& v, vector<double>& x, vector<double>& tmp) {
    int N = static_cast<int>(v.size());
    tmp = v;
    std::sort(tmp.begin(), tmp.end(), std::greater<double>());
    double csum = 0.0;
    double theta = 0.0;
    for (int i = 0; i < N; ++i) {
        csum += tmp[i];
        double t = (csum - 1.0) / (i + 1);
        if (i == N - 1 || t >= tmp[i + 1]) {
            theta = t;
            break;
        }
    }
    x.resize(N);
    double s = 0.0;
    for (int i = 0; i < N; ++i) {
        double val = v[i] - theta;
        if (val < 0.0) val = 0.0;
        x[i] = val;
        s += val;
    }
    if (s > 0.0) {
        double inv = 1.0 / s;
        for (int i = 0; i < N; ++i) x[i] *= inv;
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

static inline double kkt_gap_simplex(const vector<double>& x, const vector<double>& g) {
    double gmin = std::numeric_limits<double>::infinity();
    double dot = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        if (g[i] < gmin) gmin = g[i];
        dot += x[i] * g[i];
    }
    return dot - gmin;
}

static void make_M7(double lam, double y7, double M7[K7][K7]) {
    for (int i = 0; i < K7; ++i)
        for (int j = 0; j < K7; ++j)
            M7[i][j] = 0.0;
    for (int i = 0; i < K7; ++i) {
        M7[i][i] = lam;
        M7[i][(i + 1) % K7] = y7;
        M7[i][(i + 6) % K7] = y7;
    }
}

struct OptResult {
    double obj = 1e30;
    double kkt = 1e30;
    double trB = 0.0;
    double aB = 0.0;
    double B[K7][K7];
    vector<double> x;
};

// Optimize f(X) = <W, X M_H X^T> + c_off (general symmetric 7x7 W, constant c_off)
static OptResult bb_pgd_quad(
    const KronM& KM,
    const double W[K7][K7],
    double c_off,
    const vector<double>& x0,
    int max_iter
) {
    int N = K7 * KM.n;
    vector<double> x = x0, x_new(N), y_buf(N), g(N), g_new(N), tmp_v(N), sort_buf(N);
    KM.apply_right(x.data(), y_buf.data());
    double B[K7][K7];
    KM.gram_B(x.data(), y_buf.data(), B);

    auto eval_fg = [&](const vector<double>& xv, vector<double>& yv, double Bm[K7][K7], vector<double>& gv) -> double {
        KM.apply_right(xv.data(), yv.data());
        KM.gram_B(xv.data(), yv.data(), Bm);
        double f = c_off;
        for (int i = 0; i < K7; ++i)
            for (int j = 0; j < K7; ++j)
                f += W[i][j] * Bm[i][j];
        int nn = KM.n;
        for (int i = 0; i < K7; ++i) {
            double* gi = gv.data() + i * nn;
            std::fill(gi, gi + nn, 0.0);
            for (int j = 0; j < K7; ++j) {
                double w = 2.0 * W[i][j];
                if (w == 0.0) continue;
                const double* yj = yv.data() + j * nn;
                for (int c = 0; c < nn; ++c) gi[c] += w * yj[c];
            }
        }
        return f;
    };

    double f = eval_fg(x, y_buf, B, g);
    double alpha = 0.05;
    vector<double> hist(6, f);
    double best_f = f;
    vector<double> best_x = x;
    double best_B[K7][K7];
    std::copy(&B[0][0], &B[0][0] + K7 * K7, &best_B[0][0]);

    double B_new[K7][K7];
    vector<double> y_new(N);
    for (int it = 0; it < max_iter; ++it) {
        double gap = kkt_gap_simplex(x, g);
        if (gap < 1e-13) break;
        double f_ref = *std::max_element(hist.begin(), hist.end());
        double step = alpha;
        bool ok = false;
        double f_new = f;
        for (int ls = 0; ls < 18; ++ls) {
            for (int k = 0; k < N; ++k) tmp_v[k] = x[k] - step * g[k];
            project_simplex(tmp_v, x_new, sort_buf);
            double dg = 0.0;
            for (int k = 0; k < N; ++k) dg += g[k] * (x_new[k] - x[k]);
            if (dg > -1e-18) break;
            KM.apply_right(x_new.data(), y_new.data());
            KM.gram_B(x_new.data(), y_new.data(), B_new);
            f_new = c_off;
            for (int i = 0; i < K7; ++i)
                for (int j = 0; j < K7; ++j)
                    f_new += W[i][j] * B_new[i][j];
            if (f_new <= f_ref + 1e-4 * dg || f_new <= f + 1e-14) {
                ok = true;
                break;
            }
            step *= 0.4;
        }
        if (!ok) {
            // One tiny exact-FW fallback step to escape flat stalls
            int imin = 0;
            double gmin = g[0];
            for (int k = 1; k < N; ++k) if (g[k] < gmin) { gmin = g[k]; imin = k; }
            double t = 0.02;
            for (int ls = 0; ls < 14; ++ls) {
                for (int k = 0; k < N; ++k) x_new[k] = (1.0 - t) * x[k];
                x_new[imin] += t;
                KM.apply_right(x_new.data(), y_new.data());
                KM.gram_B(x_new.data(), y_new.data(), B_new);
                f_new = c_off;
                for (int i = 0; i < K7; ++i)
                    for (int j = 0; j < K7; ++j)
                        f_new += W[i][j] * B_new[i][j];
                if (f_new < f - 1e-14) { ok = true; break; }
                t *= 0.35;
            }
            if (!ok) break;
        }
        // Compute new gradient
        int nn = KM.n;
        for (int i = 0; i < K7; ++i) {
            double* gi = g_new.data() + i * nn;
            std::fill(gi, gi + nn, 0.0);
            for (int j = 0; j < K7; ++j) {
                double w = 2.0 * W[i][j];
                if (w == 0.0) continue;
                const double* yj = y_new.data() + j * nn;
                for (int c = 0; c < nn; ++c) gi[c] += w * yj[c];
            }
        }
        double ss = 0.0, sy = 0.0, yy = 0.0;
        for (int k = 0; k < N; ++k) {
            double sk = x_new[k] - x[k];
            double yk = g_new[k] - g[k];
            ss += sk * sk;
            sy += sk * yk;
            yy += yk * yk;
        }
        if (it % 2 == 0 && sy > 1e-24) {
            alpha = ss / sy;
        } else if (yy > 1e-24 && sy > 0.0) {
            alpha = sy / yy;
        } else {
            alpha = 0.05;
        }
        alpha = std::max(1e-7, std::min(1e3, alpha));

        x.swap(x_new);
        y_buf.swap(y_new);
        g.swap(g_new);
        std::copy(&B_new[0][0], &B_new[0][0] + K7 * K7, &B[0][0]);
        f = f_new;
        hist[it % hist.size()] = f;
        if (f < best_f) {
            best_f = f;
            best_x = x;
            std::copy(&B[0][0], &B[0][0] + K7 * K7, &best_B[0][0]);
        }
    }

    // Recompute exact KKT at best_x
    double b_f = eval_fg(best_x, y_buf, best_B, g);
    OptResult res;
    res.obj = b_f;
    res.kkt = kkt_gap_simplex(best_x, g);
    std::copy(&best_B[0][0], &best_B[0][0] + K7 * K7, &res.B[0][0]);
    compute_tr_A7(res.B, res.trB, res.aB);
    res.x = std::move(best_x);
    return res;
}

// Optimize f(X) = 0.5 * ||X M_H X^T - B*||_F^2 over Delta
static OptResult bb_pgd_dist(
    const KronM& KM,
    const double Bstar[K7][K7],
    const vector<double>& x0,
    int max_iter
) {
    int N = K7 * KM.n;
    vector<double> x = x0, x_new(N), y_buf(N), y_new(N), g(N), g_new(N), tmp_v(N), sort_buf(N);
    double B[K7][K7], B_new[K7][K7];

    auto eval_fg = [&](const vector<double>& xv, vector<double>& yv, double Bm[K7][K7], vector<double>& gv) -> double {
        KM.apply_right(xv.data(), yv.data());
        KM.gram_B(xv.data(), yv.data(), Bm);
        double D[K7][K7];
        double f = 0.0;
        for (int i = 0; i < K7; ++i)
            for (int j = 0; j < K7; ++j) {
                D[i][j] = Bm[i][j] - Bstar[i][j];
                f += 0.5 * D[i][j] * D[i][j];
            }
        int nn = KM.n;
        for (int i = 0; i < K7; ++i) {
            double* gi = gv.data() + i * nn;
            std::fill(gi, gi + nn, 0.0);
            for (int j = 0; j < K7; ++j) {
                double w = 2.0 * D[i][j];
                const double* yj = yv.data() + j * nn;
                for (int c = 0; c < nn; ++c) gi[c] += w * yj[c];
            }
        }
        return f;
    };

    double f = eval_fg(x, y_buf, B, g);
    double alpha = 1.0;
    vector<double> hist(6, f);
    double best_f = f;
    vector<double> best_x = x;
    double best_B[K7][K7];
    std::copy(&B[0][0], &B[0][0] + K7 * K7, &best_B[0][0]);

    for (int it = 0; it < max_iter; ++it) {
        double gap = kkt_gap_simplex(x, g);
        if (gap < 1e-13) break;
        double f_ref = *std::max_element(hist.begin(), hist.end());
        double step = alpha;
        bool ok = false;
        double f_new = f;
        for (int ls = 0; ls < 18; ++ls) {
            for (int k = 0; k < N; ++k) tmp_v[k] = x[k] - step * g[k];
            project_simplex(tmp_v, x_new, sort_buf);
            double dg = 0.0;
            for (int k = 0; k < N; ++k) dg += g[k] * (x_new[k] - x[k]);
            if (dg > -1e-20) break;
            KM.apply_right(x_new.data(), y_new.data());
            KM.gram_B(x_new.data(), y_new.data(), B_new);
            f_new = 0.0;
            for (int i = 0; i < K7; ++i)
                for (int j = 0; j < K7; ++j) {
                    double d = B_new[i][j] - Bstar[i][j];
                    f_new += 0.5 * d * d;
                }
            if (f_new <= f_ref + 1e-4 * dg || f_new <= f + 1e-16) {
                ok = true;
                break;
            }
            step *= 0.4;
        }
        if (!ok) break;
        double D[K7][K7];
        for (int i = 0; i < K7; ++i)
            for (int j = 0; j < K7; ++j)
                D[i][j] = B_new[i][j] - Bstar[i][j];
        int nn = KM.n;
        for (int i = 0; i < K7; ++i) {
            double* gi = g_new.data() + i * nn;
            std::fill(gi, gi + nn, 0.0);
            for (int j = 0; j < K7; ++j) {
                double w = 2.0 * D[i][j];
                const double* yj = y_new.data() + j * nn;
                for (int c = 0; c < nn; ++c) gi[c] += w * yj[c];
            }
        }
        double ss = 0.0, sy = 0.0, yy = 0.0;
        for (int k = 0; k < N; ++k) {
            double sk = x_new[k] - x[k];
            double yk = g_new[k] - g[k];
            ss += sk * sk;
            sy += sk * yk;
            yy += yk * yk;
        }
        if (it % 2 == 0 && sy > 1e-26) alpha = ss / sy;
        else if (yy > 1e-26 && sy > 0.0) alpha = sy / yy;
        else alpha = 1.0;
        alpha = std::max(1e-7, std::min(1e4, alpha));

        x.swap(x_new);
        y_buf.swap(y_new);
        g.swap(g_new);
        std::copy(&B_new[0][0], &B_new[0][0] + K7 * K7, &B[0][0]);
        f = f_new;
        hist[it % hist.size()] = f;
        if (f < best_f) {
            best_f = f;
            best_x = x;
            std::copy(&B[0][0], &B[0][0] + K7 * K7, &best_B[0][0]);
        }
    }

    double bf = eval_fg(best_x, y_buf, best_B, g);
    OptResult res;
    res.obj = std::sqrt(std::max(0.0, 2.0 * bf)); // exact Frobenius norm!
    res.kkt = kkt_gap_simplex(best_x, g);
    std::copy(&best_B[0][0], &best_B[0][0] + K7 * K7, &res.B[0][0]);
    compute_tr_A7(res.B, res.trB, res.aB);
    res.x = std::move(best_x);
    return res;
}

static vector<double> make_rand_x0(int N, std::mt19937_64& rng, int mode) {
    vector<double> x(N, 0.0);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    if (mode == 0) {
        // Dense Dirichlet(1)
        std::exponential_distribution<double> exp1(1.0);
        double s = 0.0;
        for (int k = 0; k < N; ++k) { x[k] = exp1(rng); s += x[k]; }
        for (int k = 0; k < N; ++k) x[k] /= s;
    } else if (mode == 1) {
        // Sparse random support (size ~ 10..60)
        int supp = std::min(N, 8 + static_cast<int>(rng() % std::max(1, std::min(N, 64))));
        double s = 0.0;
        for (int t = 0; t < supp; ++t) {
            int idx = static_cast<int>(rng() % N);
            double v = u01(rng);
            x[idx] += v;
            s += v;
        }
        for (int k = 0; k < N; ++k) x[k] /= s;
    } else if (mode == 2) {
        // Very sparse (size 2..15)
        int supp = std::min(N, 2 + static_cast<int>(rng() % 14));
        double s = 0.0;
        for (int t = 0; t < supp; ++t) {
            int idx = static_cast<int>(rng() % N);
            double v = 0.5 + u01(rng);
            x[idx] += v;
            s += v;
        }
        for (int k = 0; k < N; ++k) x[k] /= s;
    } else {
        // Nearly uniform + noise
        double s = 0.0;
        for (int k = 0; k < N; ++k) { x[k] = 1.0 + 0.5 * u01(rng); s += x[k]; }
        for (int k = 0; k < N; ++k) x[k] /= s;
    }
    return x;
}

static void dump_sparse_x(const std::string& path, const vector<double>& x, int nH) {
    std::ofstream fout(path);
    fout << std::setprecision(17);
    int nnz = 0;
    for (double v : x) if (v > 0.0) ++nnz;
    fout << nnz << "\n";
    for (int i = 0; i < K7; ++i) {
        for (int a = 0; a < nH; ++a) {
            double v = x[i * nH + a];
            if (v > 0.0) fout << i << " " << a << " " << v << "\n";
        }
    }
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

static vector<vector<double>> read_extra_x0(std::istream& in, int N) {
    int nx;
    in >> nx;
    vector<vector<double>> extra;
    for (int e = 0; e < nx; ++e) {
        int nnz;
        in >> nnz;
        vector<double> x0(N, 0.0);
        double s = 0.0;
        for (int t = 0; t < nnz; ++t) {
            int idx;
            double v;
            in >> idx >> v;
            if (idx >= 0 && idx < N && v >= 0.0) {
                x0[idx] = v;
                s += v;
            }
        }
        if (s > 0.0) {
            for (double& v : x0) v /= s;
            extra.push_back(std::move(x0));
        }
    }
    return extra;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: climb_opt <input.txt> [dump_x.txt]\n";
        return 1;
    }
    std::ifstream fin(argv[1]);
    if (!fin) {
        std::cerr << "Cannot open " << argv[1] << "\n";
        return 1;
    }
    std::string mode;
    fin >> mode;
    std::cout << std::setprecision(17);

    if (mode == "min") {
        double lam, y7;
        fin >> lam >> y7;
        KronM KM = read_kron(fin);
        int N = K7 * KM.n;
        auto extra = read_extra_x0(fin, N);
        int n_rand, max_iter;
        uint64_t seed;
        fin >> n_rand >> max_iter >> seed;

        double M7[K7][K7];
        make_M7(lam, y7, M7);
        std::mt19937_64 rng(seed);
        OptResult best;
        best.obj = 1e30;
        for (const auto& x0 : extra) {
            auto r = bb_pgd_quad(KM, M7, -1.0, x0, max_iter);
            if (r.obj < best.obj) best = std::move(r);
        }
        for (int t = 0; t < n_rand; ++t) {
            auto x0 = make_rand_x0(N, rng, t % 4);
            auto r = bb_pgd_quad(KM, M7, -1.0, x0, max_iter);
            if (r.obj < best.obj) best = std::move(r);
        }
        int supp = 0;
        for (double v : best.x) if (v > 1e-12) ++supp;
        std::cout << "MIN " << best.obj << " " << best.kkt << " " << supp
                  << " " << best.trB << " " << best.aB << "\n";
        if (argc >= 3) dump_sparse_x(argv[2], best.x, KM.n);
    } else if (mode == "ratio") {
        // Multi-start Dinkelbach maximization of y_cert = (1 - lam * tr(B)) / <A7, B>
        double lam, y_init;
        fin >> lam >> y_init;
        KronM KM = read_kron(fin);
        int N = K7 * KM.n;
        auto extra = read_extra_x0(fin, N);
        int n_rand, max_iter, dink_iters;
        uint64_t seed;
        fin >> n_rand >> max_iter >> dink_iters >> seed;

        double y_best = y_init;
        OptResult best;
        best.obj = 1e30;
        bool found_pos = false;
        double best_zero_tr = 1e30;
        std::mt19937_64 rng(seed);

        // Phase 1: broad multi-start at y_init
        double M7[K7][K7];
        make_M7(lam, y_best, M7);
        vector<OptResult> top;
        auto consider = [&](OptResult r) {
            if (r.aB <= 1e-14 && lam * r.trB < 1.0) {
                if (r.trB < best_zero_tr) {
                    best_zero_tr = r.trB;
                    best = r;
                    found_pos = true;
                }
            } else if (r.aB > 1e-14) {
                double yc = (1.0 - lam * r.trB) / r.aB;
                if (yc > y_best || !found_pos) {
                    if (yc > y_best) y_best = yc;
                    if (!found_pos && r.obj < best.obj) best = r;
                }
            }
            top.push_back(std::move(r));
        };

        for (const auto& x0 : extra) {
            consider(bb_pgd_quad(KM, M7, -1.0, x0, max_iter));
        }
        for (int t = 0; t < n_rand; ++t) {
            auto x0 = make_rand_x0(N, rng, t % 4);
            consider(bb_pgd_quad(KM, M7, -1.0, x0, max_iter));
        }

        // Keep top 12 by ratio / obj for Dinkelbach refinement!
        std::sort(top.begin(), top.end(), [&](const OptResult& a, const OptResult& b) {
            double ya = (a.aB > 1e-14) ? (1.0 - lam * a.trB) / a.aB : -1e9;
            double yb = (b.aB > 1e-14) ? (1.0 - lam * b.trB) / b.aB : -1e9;
            return ya > yb;
        });
        int n_keep = std::min(12, static_cast<int>(top.size()));

        // Phase 2: Dinkelbach iterations!
        for (int di = 0; di < dink_iters; ++di) {
            double y_eval = std::max(y_init, y_best);
            make_M7(lam, y_eval, M7);
            double prev_y = y_best;
            bool improved = false;
            for (int k = 0; k < n_keep; ++k) {
                auto r = bb_pgd_quad(KM, M7, -1.0, top[k].x, max_iter);
                top[k] = r;
                if (r.aB <= 1e-14 && lam * r.trB < 1.0 - 1e-14) {
                    best_zero_tr = std::min(best_zero_tr, r.trB);
                    best = r;
                    found_pos = true;
                } else if (r.aB > 1e-14) {
                    double yc = (1.0 - lam * r.trB) / r.aB;
                    if (yc > y_best + 1e-13) {
                        y_best = yc;
                        best = r;
                        improved = true;
                    } else if (best.obj > 1e20 || (std::abs(yc - y_best) <= 1e-13 && r.obj < best.obj)) {
                        best = r;
                    }
                }
            }
            // Also inject fresh random starts at the sharpened y_eval!
            int extra_r = std::max(16, n_rand / 3);
            for (int t = 0; t < extra_r; ++t) {
                auto x0 = make_rand_x0(N, rng, t % 4);
                auto r = bb_pgd_quad(KM, M7, -1.0, x0, max_iter);
                if (r.aB > 1e-14) {
                    double yc = (1.0 - lam * r.trB) / r.aB;
                    if (yc > y_best + 1e-13) {
                        y_best = yc;
                        best = r;
                        top[n_keep - 1] = r;
                        std::sort(top.begin(), top.begin() + n_keep, [&](const OptResult& a, const OptResult& b) {
                            double ya = (a.aB > 1e-14) ? (1.0 - lam * a.trB) / a.aB : -1e9;
                            double yb = (b.aB > 1e-14) ? (1.0 - lam * b.trB) / b.aB : -1e9;
                            return ya > yb;
                        });
                        improved = true;
                    }
                }
            }
            // Perturbations around best.x
            if (!best.x.empty()) {
                std::uniform_real_distribution<double> u01(0.0, 1.0);
                for (int p = 0; p < 12; ++p) {
                    vector<double> xp = best.x;
                    double scale = (p < 6) ? 0.02 : 0.12;
                    for (int k = 0; k < N; ++k) {
                        if (xp[k] > 0.0) xp[k] = std::max(0.0, xp[k] + scale * (u01(rng) - 0.5) * xp[k]);
                        else if (u01(rng) < 0.05) xp[k] = scale * 0.1 * u01(rng);
                    }
                    double s = 0.0;
                    for (double v : xp) s += v;
                    if (s > 0.0) for (double& v : xp) v /= s;
                    auto r = bb_pgd_quad(KM, M7, -1.0, xp, max_iter);
                    if (r.aB > 1e-14) {
                        double yc = (1.0 - lam * r.trB) / r.aB;
                        if (yc > y_best + 1e-13) {
                            y_best = yc;
                            best = r;
                            improved = true;
                        }
                    }
                }
            }
            if (!improved && std::abs(y_best - prev_y) < 1e-12 && di >= 3) break;
        }

        // Final polish at y_best - 1e-8 (so it is strictly negative when possible!)
        double y_pol = std::max(y_init, y_best - 1e-8);
        make_M7(lam, y_pol, M7);
        if (!best.x.empty()) {
            auto r = bb_pgd_quad(KM, M7, -1.0, best.x, max_iter * 2);
            if (r.aB > 1e-14) {
                double yc = (1.0 - lam * r.trB) / r.aB;
                if (yc >= y_best) { y_best = yc; best = r; }
            } else if (lam * r.trB < 1.0 - 1e-14) {
                found_pos = true;
                best_zero_tr = std::min(best_zero_tr, r.trB);
                best = r;
            }
        }
        int supp = 0;
        for (double v : best.x) if (v > 1e-12) ++supp;
        double y_cert = (best.aB > 1e-14) ? (1.0 - lam * best.trB) / best.aB : -1.0;
        std::cout << "RATIO " << y_best << " " << y_cert << " " << best.obj << " "
                  << best.kkt << " " << supp << " " << best.trB << " " << best.aB
                  << " " << (found_pos ? 1 : 0) << "\n";
        if (argc >= 3) dump_sparse_x(argv[2], best.x, KM.n);
    } else if (mode == "dist") {
        double Bstar[K7][K7];
        for (int i = 0; i < K7; ++i)
            for (int j = 0; j < K7; ++j)
                fin >> Bstar[i][j];
        KronM KM = read_kron(fin);
        int N = K7 * KM.n;
        auto extra = read_extra_x0(fin, N);
        int n_rand, max_iter;
        uint64_t seed;
        fin >> n_rand >> max_iter >> seed;

        std::mt19937_64 rng(seed);
        OptResult best;
        best.obj = 1e30;
        for (const auto& x0 : extra) {
            auto r = bb_pgd_dist(KM, Bstar, x0, max_iter);
            if (r.obj < best.obj) best = std::move(r);
        }
        for (int t = 0; t < n_rand; ++t) {
            auto x0 = make_rand_x0(N, rng, t % 4);
            auto r = bb_pgd_dist(KM, Bstar, x0, max_iter);
            if (r.obj < best.obj) best = std::move(r);
        }
        // Local polish perturbations around best
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        for (int p = 0; p < 16; ++p) {
            vector<double> xp = best.x;
            double sc = (p < 8) ? 0.03 : 0.15;
            for (int k = 0; k < N; ++k) xp[k] = std::max(0.0, xp[k] + sc * (u01(rng) - 0.5) / std::sqrt(N));
            double s = 0.0;
            for (double v : xp) s += v;
            if (s > 0.0) for (double& v : xp) v /= s;
            auto r = bb_pgd_dist(KM, Bstar, xp, max_iter * 2);
            if (r.obj < best.obj) best = std::move(r);
        }
        int supp = 0;
        for (double v : best.x) if (v > 1e-12) ++supp;
        std::cout << "DIST " << best.obj << " " << best.kkt << " " << supp
                  << " " << best.trB << " " << best.aB << "\n";
        if (argc >= 3) dump_sparse_x(argv[2], best.x, KM.n);
    } else if (mode == "zero_edge") {
        double mu;
        fin >> mu;
        KronM KM = read_kron(fin);
        int N = K7 * KM.n;
        auto extra = read_extra_x0(fin, N);
        int n_rand, max_iter;
        uint64_t seed;
        fin >> n_rand >> max_iter >> seed;

        double W[K7][K7];
        make_M7(1.0, mu, W);
        std::mt19937_64 rng(seed);
        OptResult best;
        best.obj = 1e30;
        for (const auto& x0 : extra) {
            auto r = bb_pgd_quad(KM, W, 0.0, x0, max_iter);
            if (r.obj < best.obj) best = std::move(r);
        }
        for (int t = 0; t < n_rand; ++t) {
            auto x0 = make_rand_x0(N, rng, t % 4);
            auto r = bb_pgd_quad(KM, W, 0.0, x0, max_iter);
            if (r.obj < best.obj) best = std::move(r);
        }
        int supp = 0;
        for (double v : best.x) if (v > 1e-12) ++supp;
        std::cout << "ZEROEDGE " << best.obj << " " << best.kkt << " " << supp
                  << " " << best.trB << " " << best.aB << "\n";
        if (argc >= 3) dump_sparse_x(argv[2], best.x, KM.n);
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
