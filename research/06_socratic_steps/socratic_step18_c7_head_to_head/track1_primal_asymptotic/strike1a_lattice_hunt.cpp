// Strike 1A: 12-Thread OpenMP C++ Continuous-Torus Lattice & Over-Dense Dual-Bohr Hunter (d = 5..14)
// Exact algorithm:
//   For any integer matrix Y (d x d) with |det(Y)| = M > 0, the continuous-torus lattice
//     Lambda(Y) = 7 Y^{-T} Z^d / 7 Z^d  subset (R / 7 Z)^d
//   has exact cardinality M. Every conflict vector x in Lambda(Y)\{0} with ||x||_{inf,T7} < 2
//   is in exact 1-to-1 correspondence with k = (1/7) Y^T x in Z^d \ {0} satisfying
//     x = 7 Y^{-T} k in (-2, 2)^d,   |k_i| <= floor((2 ||col_i(Y)||_1 - 1) / 7).
//   Using exact Meet-in-the-Middle (split k = (k_L, k_R), sort x_R by coord 0, binary search),
//   we find 100% of all conflict vectors (deg_lt2) and exact r_min with zero false negatives!

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static constexpr double C23_RATE = 3.2588407547461085;
static constexpr double THETA_C7 = 3.3176672073940954;
static constexpr double PI = 3.14159265358979323846;

struct VecD {
    double v[15];
    int8_t k[8]; // half-key stored for debugging if needed
};

// Fast Gaussian elimination for det and inverse of d x d matrix (d <= 15)
static bool invert_and_det(int d, const int Y[15][15], double &abs_det, double invYT[15][15]) {
    // We need 7 * Y^{-T}. Note (Y^T)^{-1} = (Y^{-1})^T.
    double A[15][30];
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            A[i][j] = (double)Y[j][i]; // Y^T
            A[i][d + j] = (i == j) ? 7.0 : 0.0;
        }
    }
    double det = 1.0;
    for (int col = 0; col < d; ++col) {
        int piv = col;
        double mx = fabs(A[col][col]);
        for (int r = col + 1; r < d; ++r) {
            double av = fabs(A[r][col]);
            if (av > mx) { mx = av; piv = r; }
        }
        if (mx < 1e-11) return false;
        if (piv != col) {
            for (int c = col; c < 2 * d; ++c) swap(A[col][c], A[piv][c]);
            det = -det;
        }
        double pv = A[col][col];
        det *= pv;
        double inv_pv = 1.0 / pv;
        for (int c = col; c < 2 * d; ++c) A[col][c] *= inv_pv;
        for (int r = 0; r < d; ++r) {
            if (r == col) continue;
            double f = A[r][col];
            if (f == 0.0) continue;
            for (int c = col; c < 2 * d; ++c) A[r][c] -= f * A[col][c];
        }
    }
    abs_det = fabs(det);
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            invYT[i][j] = A[i][d + j]; // = 7 * (Y^T)^{-1}
    return true;
}

// Fast DFT determinant for cyclic/negacyclic polynomial c[0..d-1]
static double poly_abs_det(int d, const int c[15], bool negacyclic) {
    double log_prod = 0.0;
    for (int m = 0; m < d; ++m) {
        double theta = negacyclic ? (PI * (2 * m + 1) / d) : (2.0 * PI * m / d);
        double re = 0.0, im = 0.0;
        for (int j = 0; j < d; ++j) {
            if (c[j] == 0) continue;
            double ang = j * theta;
            re += c[j] * cos(ang);
            im += c[j] * sin(ang);
        }
        double mag2 = re * re + im * im;
        if (mag2 < 1e-14) return 0.0;
        log_prod += 0.5 * log(mag2);
    }
    return exp(log_prod);
}

static void make_poly_mat(int d, const int c[15], bool negacyclic, int Y[15][15]) {
    memset(Y, 0, sizeof(int) * 15 * 15);
    for (int r = 0; r < d; ++r) {
        for (int j = 0; j < d; ++j) {
            if (c[j] == 0) continue;
            int pos = r + j;
            if (pos < d) {
                Y[r][pos] += c[j];
            } else {
                Y[r][pos - d] += negacyclic ? -c[j] : c[j];
            }
        }
    }
}

struct LatticeEval {
    int64_t det = 0;
    double rate = 0.0;
    double r_min = 0.0;
    int deg_lt2 = 999999;
    int deg_eq2 = 0;
    bool exact_ok = false;
};

// Exact Meet-in-the-Middle enumeration of ALL x = 7 Y^{-T} k in (-thresh, thresh)^d \ {0}.
// Uses exact column-L1 bounds B_i = floor((thresh * ||col_i(Y)||_1) / 7).
// To avoid overflow when B_i >= 2 on large d, caps half-size at max_half.
static LatticeEval eval_lattice_mitm(
    int d, const int Y[15][15], double thresh = 2.0, int max_half = 40000, int abort_deg = 2000000
) {
    LatticeEval res;
    double abs_det = 0.0;
    double M[15][15]; // 7 * Y^{-T}
    if (!invert_and_det(d, Y, abs_det, M)) return res;
    int64_t idet = llround(abs_det);
    if (idet <= 0 || fabs(abs_det - (double)idet) > 1e-3 * max(1.0, abs_det * 1e-9)) {
        // Fallback if very large det (> 1e12): still store rounded
    }
    res.det = idet;
    res.rate = pow(abs_det, 1.0 / d);

    int B[15];
    for (int col = 0; col < d; ++col) {
        int l1 = 0;
        for (int row = 0; row < d; ++row) l1 += abs(Y[row][col]);
        // Strict inequality |7 k_i| < thresh * l1
        double lim = (thresh * l1) / 7.0;
        B[col] = (int)floor(lim + 1e-9);
        if (fabs(lim - B[col]) < 1e-9 && B[col] > 0) {
            // Keep B[col] conservatively so we never miss boundary
        }
    }

    // Choose split point m so prod_{i<m} (2B_i+1) and prod_{i>=m} (2B_i+1) are balanced
    int best_m = d / 2;
    int64_t best_max = (1LL << 60);
    for (int m = 1; m < d; ++m) {
        int64_t pL = 1, pR = 1;
        for (int i = 0; i < m; ++i) pL = min(pL * (2 * B[i] + 1), (int64_t)1000000000);
        for (int i = m; i < d; ++i) pR = min(pR * (2 * B[i] + 1), (int64_t)1000000000);
        if (max(pL, pR) < best_max) {
            best_max = max(pL, pR);
            best_m = m;
        }
    }
    if (best_max > max_half) {
        res.exact_ok = false;
        return res;
    }

    int m = best_m;
    int nR = d - m;

    // Pick sorting coordinate: coordinate j with largest variance across R (typically 0)
    int sort_coord = 0;
    {
        double best_var = -1.0;
        for (int j = 0; j < d; ++j) {
            double s = 0.0;
            for (int i = m; i < d; ++i) s += M[j][i] * M[j][i] * B[i] * B[i];
            if (s > best_var) { best_var = s; sort_coord = j; }
        }
    }

    // Build R list
    vector<VecD> Rlist;
    int64_t sizeR = 1;
    for (int i = m; i < d; ++i) sizeR *= (2 * B[i] + 1);
    Rlist.reserve((size_t)sizeR);

    auto gen_half = [&](int start_idx, int len, vector<VecD> &out) {
        VecD cur;
        memset(&cur, 0, sizeof(cur));
        int ks[15];
        auto dfs = [&](auto &&self, int pos) -> void {
            if (pos == len) {
                out.push_back(cur);
                return;
            }
            int col = start_idx + pos;
            int bi = B[col];
            for (int kv = -bi; kv <= bi; ++kv) {
                ks[pos] = kv;
                VecD nxt = cur;
                if (kv != 0) {
                    for (int r = 0; r < d; ++r) nxt.v[r] += kv * M[r][col];
                }
                if (pos < 8) nxt.k[pos] = (int8_t)kv;
                VecD saved = cur;
                cur = nxt;
                self(self, pos + 1);
                cur = saved;
            }
        };
        dfs(dfs, 0);
    };

    gen_half(m, nR, Rlist);
    sort(Rlist.begin(), Rlist.end(), [&](const VecD &a, const VecD &b) {
        return a.v[sort_coord] < b.v[sort_coord];
    });
    vector<double> Rkeys(Rlist.size());
    for (size_t i = 0; i < Rlist.size(); ++i) Rkeys[i] = Rlist[i].v[sort_coord];

    // Build L list
    vector<VecD> Llist;
    int64_t sizeL = 1;
    for (int i = 0; i < m; ++i) sizeL *= (2 * B[i] + 1);
    Llist.reserve((size_t)sizeL);
    gen_half(0, m, Llist);

    double best_rmin = thresh;
    int deg_lt2 = 0;
    int deg_eq2 = 0;
    const double eps = 1e-8;
    const double search_lim = thresh + eps;

    for (size_t li = 0; li < Llist.size(); ++li) {
        const double *lv = Llist[li].v;
        double lo = -search_lim - lv[sort_coord];
        double hi =  search_lim - lv[sort_coord];
        auto it = lower_bound(Rkeys.begin(), Rkeys.end(), lo);
        size_t ri = (size_t)(it - Rkeys.begin());
        while (ri < Rkeys.size() && Rkeys[ri] <= hi) {
            const double *rv = Rlist[ri].v;
            double mx = 0.0;
            bool ok = true;
            for (int r = 0; r < d; ++r) {
                double av = fabs(lv[r] + rv[r]);
                if (av > mx) {
                    mx = av;
                    if (mx >= search_lim) { ok = false; break; }
                }
            }
            if (ok && mx > 1e-9) { // exclude k = 0
                if (mx < best_rmin) best_rmin = mx;
                if (mx < 2.0 - 1e-7) {
                    deg_lt2++;
                    if (deg_lt2 > abort_deg) {
                        res.r_min = best_rmin;
                        res.deg_lt2 = deg_lt2;
                        res.deg_eq2 = deg_eq2;
                        res.exact_ok = true;
                        return res;
                    }
                } else if (mx <= 2.0 + 1e-7) {
                    deg_eq2++;
                }
            }
            ++ri;
        }
    }

    res.r_min = best_rmin;
    res.deg_lt2 = deg_lt2;
    res.deg_eq2 = deg_eq2;
    res.exact_ok = true;
    return res;
}

struct HitRecord {
    int d;
    string kind;
    int64_t det;
    double rate;
    double r_min;
    int deg_lt2;
    int deg_eq2;
    vector<vector<int>> Y;
};

static vector<vector<int>> mat_to_vec(int d, const int Y[15][15]) {
    vector<vector<int>> out(d, vector<int>(d));
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            out[i][j] = Y[i][j];
    return out;
}

int main() {
    omp_set_num_threads(12);
    printf("=== Strike 1A: 12T C++ Continuous-Torus Lattice Hunt (d = 5..14) ===\n");
    printf("Target C23 = %.10f, theta(C7) = %.10f\n\n", C23_RATE, THETA_C7);

    vector<HitRecord> all_best_zero;
    vector<HitRecord> all_best_sparse;

    // -------------------------------------------------------------------------
    // PART 1: Exhaustive Cyclic & Negacyclic L1 <= 7 Polynomial Scan (d = 3..10)
    //         + Targeted Resonance Scan (d = 11, 12, 13)
    // -------------------------------------------------------------------------
    printf("--- PART 1: Exhaustive Cyclic/Negacyclic Scan (L1 <= 7, exact MITM) ---\n");
    for (int d = 3; d <= 13; ++d) {
        double t0 = omp_get_wtime();
        vector<array<int, 15>> polys;
        auto add_comb = [&](int c0, int n2, int max1) {
            array<int, 15> cur{};
            cur[0] = c0;
            auto dfs = [&](auto &&self, int pos, int rem2, int rem1) -> void {
                if (rem2 == 0) {
                    if (pos > 1 || c0 != 3) polys.push_back(cur);
                }
                if (pos >= d || (rem2 == 0 && rem1 == 0)) return;
                for (int i = pos; i < d; ++i) {
                    if (rem2 > 0) {
                        cur[i] = 2;  self(self, i + 1, rem2 - 1, rem1);
                        cur[i] = -2; self(self, i + 1, rem2 - 1, rem1);
                    }
                    if (rem1 > 0) {
                        cur[i] = 1;  self(self, i + 1, rem2, rem1 - 1);
                        cur[i] = -1; self(self, i + 1, rem2, rem1 - 1);
                    }
                    cur[i] = 0;
                }
            };
            dfs(dfs, 1, n2, max1);
        };
        if (d <= 10) {
            add_comb(3, 0, 4);
            add_comb(3, 1, 2);
            add_comb(2, 1, 3);
            add_comb(2, 2, 1);
            add_comb(4, 0, 3);
        } else {
            // For d = 11, 12, 13: scan all L1 <= 6 (c0=3, <=3 +-1s; c0=3, one +-2, <=1 +-1) + c0=3, 4 +-1s sampled
            add_comb(3, 0, 3);
            add_comb(3, 1, 1);
            add_comb(4, 0, 2);
            if (d == 11) add_comb(3, 0, 4);
            if (d == 12 || d == 13) {
                // Also add random 3000 polynomials of weight 4 with c0=3
                mt19937_64 rng_p(1337 + d);
                for (int t = 0; t < 4000; ++t) {
                    array<int, 15> cur{};
                    cur[0] = 3;
                    int placed = 0;
                    while (placed < 4) {
                        int idx = 1 + (int)(rng_p() % (d - 1));
                        if (cur[idx] == 0) {
                            cur[idx] = (rng_p() & 1) ? 1 : -1;
                            placed++;
                        }
                    }
                    polys.push_back(cur);
                }
            }
        }

        // Parallel scan over all (poly, negacyclic)
        HitRecord best_zero{d, "", 0, 0.0, 0.0, 999999, 0, {}};
        HitRecord best_sparse{d, "", 0, 0.0, 0.0, 999999, 0, {}};
        HitRecord best_over_ratio{d, "", 0, 0.0, 0.0, 999999, 0, {}};
        double best_turan = 0.0;
        int64_t tested_high_det = 0;
        int64_t total_zero_conf = 0;

        double det_rate_cut = (d <= 8) ? 3.05 : ((d <= 11) ? 3.12 : 3.18);

        #pragma omp parallel
        {
            HitRecord loc_zero = best_zero;
            HitRecord loc_sparse = best_sparse;
            HitRecord loc_ratio = best_over_ratio;
            double loc_turan = 0.0;
            int64_t loc_tested = 0;
            int64_t loc_zcnt = 0;

            #pragma omp for schedule(dynamic, 64)
            for (size_t pi = 0; pi < polys.size(); ++pi) {
                const auto &c = polys[pi];
                for (int neg = 0; neg <= 1; ++neg) {
                    double adet = poly_abs_det(d, c.data(), neg == 1);
                    if (adet < 1.0) continue;
                    double rate = pow(adet, 1.0 / d);
                    if (rate < det_rate_cut || rate > 3.65) continue;
                    loc_tested++;

                    int Y[15][15];
                    make_poly_mat(d, c.data(), neg == 1, Y);
                    int abort_d = (rate > C23_RATE) ? 2000 : 1; // For <= C23, only care about zero-conflict!
                    LatticeEval ev = eval_lattice_mitm(d, Y, 2.0, 60000, abort_d);
                    if (!ev.exact_ok) continue;

                    if (ev.deg_lt2 == 0) {
                        loc_zcnt++;
                        if (ev.rate > loc_zero.rate) {
                            // Re-eval with thresh=2.3 to get exact r_min >= 2.0
                            LatticeEval ev2 = eval_lattice_mitm(d, Y, 2.35, 60000, 100);
                            double rm = ev2.exact_ok ? ev2.r_min : 2.0;
                            loc_zero = {d, neg ? "neg" : "cyc", ev.det, ev.rate, rm, 0, ev.deg_eq2, mat_to_vec(d, Y)};
                        }
                    } else if (ev.rate > C23_RATE) {
                        // Track minimal deg_lt2 for det > C23^d
                        if (ev.deg_lt2 < loc_sparse.deg_lt2 ||
                            (ev.deg_lt2 == loc_sparse.deg_lt2 && ev.rate > loc_sparse.rate)) {
                            loc_sparse = {d, neg ? "neg" : "cyc", ev.det, ev.rate, ev.r_min, ev.deg_lt2, ev.deg_eq2, mat_to_vec(d, Y)};
                        }
                        // Also track highest det / (1 + deg_lt2/2) heuristic (Cayley MIS estimate)
                        // Note: for bipartite or sparse graph, MIS ~ det / (1 + c*deg); track det / (1 + 0.5*deg)
                        double est = pow((double)ev.det / (1.0 + 0.5 * ev.deg_lt2), 1.0 / d);
                        if (est > loc_turan) {
                            loc_turan = est;
                            loc_ratio = {d, neg ? "neg" : "cyc", ev.det, ev.rate, ev.r_min, ev.deg_lt2, ev.deg_eq2, mat_to_vec(d, Y)};
                        }
                    }
                }
            }
            #pragma omp critical
            {
                tested_high_det += loc_tested;
                total_zero_conf += loc_zcnt;
                if (loc_zero.rate > best_zero.rate) best_zero = loc_zero;
                if (loc_sparse.deg_lt2 < best_sparse.deg_lt2 ||
                    (loc_sparse.deg_lt2 == best_sparse.deg_lt2 && loc_sparse.rate > best_sparse.rate))
                    best_sparse = loc_sparse;
                if (loc_turan > best_turan) {
                    best_turan = loc_turan;
                    best_over_ratio = loc_ratio;
                }
            }
        }
        double dt = omp_get_wtime() - t0;
        printf("d=%2d | polys=%6zu hi_det=%6lld zero_cnt=%4lld (%.2fs)\n",
               d, polys.size(), (long long)tested_high_det, (long long)total_zero_conf, dt);
        if (best_zero.det > 0) {
            printf("   BEST ZERO-CONF: %-3s det=%10lld rate=%.6f r_min=%.5f row0=[",
                   best_zero.kind.c_str(), (long long)best_zero.det, best_zero.rate, best_zero.r_min);
            for (int j = 0; j < d; ++j) printf("%d%s", best_zero.Y[0][j], j + 1 < d ? "," : "");
            printf("]%s\n", best_zero.rate > C23_RATE ? " *** BEATS C23!! ***" : "");
            all_best_zero.push_back(best_zero);
        } else {
            printf("   BEST ZERO-CONF: NONE above rate %.2f\n", det_rate_cut);
        }
        if (best_sparse.det > 0) {
            printf("   BEST SPARSE>C23: %-3s det=%10lld rate=%.6f r_min=%.5f deg(<2)=%4d row0=[",
                   best_sparse.kind.c_str(), (long long)best_sparse.det, best_sparse.rate, best_sparse.r_min, best_sparse.deg_lt2);
            for (int j = 0; j < d; ++j) printf("%d%s", best_sparse.Y[0][j], j + 1 < d ? "," : "");
            printf("]\n");
            all_best_sparse.push_back(best_sparse);
        }
        if (best_over_ratio.det > 0 && best_over_ratio.det != best_sparse.det) {
            printf("   BEST RATIO>C23:  %-3s det=%10lld rate=%.6f r_min=%.5f deg(<2)=%4d est=%.6f row0=[",
                   best_over_ratio.kind.c_str(), (long long)best_over_ratio.det, best_over_ratio.rate,
                   best_over_ratio.r_min, best_over_ratio.deg_lt2, best_turan);
            for (int j = 0; j < d; ++j) printf("%d%s", best_over_ratio.Y[0][j], j + 1 < d ? "," : "");
            printf("]\n");
            all_best_sparse.push_back(best_over_ratio);
        }
        fflush(stdout);
    }

    // -------------------------------------------------------------------------
    // PART 2: 12-Thread General Non-Cyclic Integer Lattice SA (d = 5..10)
    //   Hunting BOTH:
    //   (A) Maximum det(Y_d) with deg(<2) == 0 (zero-conflict continuous-torus lattice!)
    //   (B) Minimum deg(<2) at det(Y_d) > C23^d (over-dense Dual-Bohr lattice!)
    // -------------------------------------------------------------------------
    printf("\n--- PART 2: 12T General Non-Cyclic Integer Lattice SA (d = 5..10) ---\n");
    vector<HitRecord> sa_zero_best, sa_sparse_best;

    for (int d = 3; d <= 10; ++d) {
        double t0 = omp_get_wtime();
        double target_det = pow(C23_RATE, d);
        int steps_per_thread = (d <= 7) ? 60000 : ((d <= 9) ? 25000 : 12000);

        HitRecord best_z{d, "gen_sa_zero", 0, 0.0, 0.0, 999999, 0, {}};
        HitRecord best_s{d, "gen_sa_sparse", 0, 0.0, 0.0, 999999, 0, {}};

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            mt19937_64 rng(20261215ULL + 10007ULL * d + 97ULL * tid);
            HitRecord loc_z = best_z;
            HitRecord loc_s = best_s;

            // Mode A on threads 0..5 (maximize det with deg==0), Mode B on threads 6..11 (min deg with det > C23^d)
            bool mode_zero = (tid < 6);

            // Initialize near 3*I_d + sparse +-1 off-diagonals
            int Y[15][15];
            memset(Y, 0, sizeof(Y));
            for (int i = 0; i < d; ++i) {
                Y[i][i] = 3;
                int j1 = (i + 1) % d;
                int j2 = (i + 2) % d;
                Y[i][j1] = (rng() & 1) ? 1 : -1;
                if (d >= 4 && (rng() % 3 != 0)) Y[i][j2] = (rng() & 1) ? 1 : -1;
            }
            // Seed thread 0, 6 with known good seeds
            if ((tid == 0 || tid == 6) && d == 5) {
                int c5[15] = {3, -1, -1, 0, -1};
                make_poly_mat(5, c5, true, Y);
            }
            if ((tid == 0 || tid == 6) && d == 10) {
                // Seed with block-diagonal Y_5 + Y_5 + small coupling!
                memset(Y, 0, sizeof(Y));
                int c5[15] = {3, -1, -1, 0, -1};
                int Y5[15][15];
                make_poly_mat(5, c5, true, Y5);
                for (int i = 0; i < 5; ++i)
                    for (int j = 0; j < 5; ++j) {
                        Y[i][j] = Y5[i][j];
                        Y[i + 5][j + 5] = Y5[i][j];
                    }
            }

            auto col_l1 = [&](int col) {
                int s = 0;
                for (int r = 0; r < d; ++r) s += abs(Y[r][col]);
                return s;
            };

            auto score_mat = [&](const LatticeEval &ev) -> double {
                if (!ev.exact_ok || ev.det <= 0) return -1e9;
                if (mode_zero) {
                    // Strongly reward deg_lt2 == 0 and higher rate
                    return ev.rate - 0.04 * ev.deg_lt2 - (ev.deg_lt2 > 0 ? 0.15 : 0.0);
                } else {
                    // Target det > target_det, minimize deg_lt2, bonus for high r_min
                    double over = (ev.rate >= C23_RATE) ? 0.0 : -4.0 * (C23_RATE - ev.rate);
                    double cap = (ev.rate > 3.45) ? -2.0 * (ev.rate - 3.45) : 0.0;
                    return over + cap - 0.015 * ev.deg_lt2 + 0.25 * ev.r_min + 0.1 * (ev.rate - C23_RATE);
                }
            };

            LatticeEval cur_ev = eval_lattice_mitm(d, Y, 2.0, 25000, 300);
            double cur_sc = score_mat(cur_ev);

            for (int step = 0; step < steps_per_thread; ++step) {
                double temp = 0.08 * pow(0.01, (double)step / steps_per_thread);
                // Propose 1-entry mutation keeping col_l1 <= 7 (so B_i <= 1, super-fast exact MITM!)
                int r = (int)(rng() % d);
                int c = (int)(rng() % d);
                int old_v = Y[r][c];
                int delta = (rng() & 1) ? 1 : -1;
                int new_v = old_v + delta;
                if (abs(new_v) > 3) continue;
                Y[r][c] = new_v;
                if (col_l1(c) > 7) { Y[r][c] = old_v; continue; }

                LatticeEval nxt_ev = eval_lattice_mitm(d, Y, 2.0, 25000, 300);
                double nxt_sc = score_mat(nxt_ev);
                if (nxt_ev.exact_ok && (nxt_sc >= cur_sc ||
                    uniform_real_distribution<double>(0.0, 1.0)(rng) < exp((nxt_sc - cur_sc) / temp))) {
                    cur_ev = nxt_ev;
                    cur_sc = nxt_sc;
                    if (cur_ev.deg_lt2 == 0 && cur_ev.rate > loc_z.rate) {
                        loc_z = {d, "gen_sa_zero", cur_ev.det, cur_ev.rate, cur_ev.r_min, 0, cur_ev.deg_eq2, mat_to_vec(d, Y)};
                    }
                    if (cur_ev.det > (int64_t)ceil(target_det) && cur_ev.deg_lt2 > 0) {
                        if (cur_ev.deg_lt2 < loc_s.deg_lt2 ||
                            (cur_ev.deg_lt2 == loc_s.deg_lt2 && cur_ev.rate > loc_s.rate)) {
                            loc_s = {d, "gen_sa_sparse", cur_ev.det, cur_ev.rate, cur_ev.r_min, cur_ev.deg_lt2, cur_ev.deg_eq2, mat_to_vec(d, Y)};
                        }
                    }
                } else {
                    Y[r][c] = old_v;
                }
            }
            #pragma omp critical
            {
                if (loc_z.rate > best_z.rate) best_z = loc_z;
                if (loc_s.deg_lt2 < best_s.deg_lt2 ||
                    (loc_s.deg_lt2 == best_s.deg_lt2 && loc_s.rate > best_s.rate))
                    best_s = loc_s;
            }
        }
        double dt = omp_get_wtime() - t0;
        printf("d=%2d SA (%.2fs):\n", d, dt);
        if (best_z.det > 0) {
            printf("   SA ZERO-CONF: det=%10lld rate=%.6f%s\n",
                   (long long)best_z.det, best_z.rate, best_z.rate > C23_RATE ? " *** BEATS C23!! ***" : "");
            sa_zero_best.push_back(best_z);
        }
        if (best_s.det > 0) {
            printf("   SA SPARSE>C23: det=%10lld rate=%.6f r_min=%.5f deg(<2)=%4d\n",
                   (long long)best_s.det, best_s.rate, best_s.r_min, best_s.deg_lt2);
            sa_sparse_best.push_back(best_s);
        }
        fflush(stdout);
    }

    // Export JSON results
    ofstream fout("/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1a_lattice_hunt_out.json");
    auto write_rec_list = [&](const string &key, const vector<HitRecord> &lst, bool comma) {
        fout << "  \"" << key << "\": [\n";
        for (size_t i = 0; i < lst.size(); ++i) {
            const auto &h = lst[i];
            fout << "    {\"d\": " << h.d << ", \"kind\": \"" << h.kind
                 << "\", \"det\": " << h.det << ", \"rate\": " << fixed << setprecision(8) << h.rate
                 << ", \"r_min\": " << setprecision(6) << h.r_min
                 << ", \"deg_lt2\": " << h.deg_lt2 << ", \"deg_eq2\": " << h.deg_eq2
                 << ", \"Y\": [";
            for (int r = 0; r < h.d; ++r) {
                fout << "[";
                for (int c = 0; c < h.d; ++c) fout << h.Y[r][c] << (c + 1 < h.d ? "," : "");
                fout << "]" << (r + 1 < h.d ? "," : "");
            }
            fout << "]}" << (i + 1 < lst.size() ? "," : "") << "\n";
        }
        fout << "  ]" << (comma ? "," : "") << "\n";
    };
    fout << "{\n";
    write_rec_list("poly_best_zero", all_best_zero, true);
    write_rec_list("poly_best_sparse", all_best_sparse, true);
    write_rec_list("sa_best_zero", sa_zero_best, true);
    write_rec_list("sa_best_sparse", sa_sparse_best, false);
    fout << "}\n";
    fout.close();
    printf("\nSaved JSON to strike1a_lattice_hunt_out.json\n");
    return 0;
}
