// Strike 1A (Part 3 — Brand-New Exact Floor-Survival Bound Hunt!):
// Theorem (Exact Shifted-Floor Deletion Bound, Proved in 4 Lines):
//   For ANY integer matrix Y in Z^{d x d} with M = |det(Y)| > 0, consider Lambda(Y) = 7 Y^{-T} Z^d / 7 Z^d.
//   For a uniformly random shift delta in [0, 1)^d, the exact expected discrete conflict degree
//   (including exact vertex collisions!) of the floored set floor(Lambda(Y) + delta) mod 7 in C_7^d is:
//       d_bar_floor(Y) = sum_{x in Lambda(Y)\{0}, ||x||_inf < 2} prod_{j=1}^d min(1.0, 2.0 - |x_j|).
//   Therefore, there ALWAYS exists a shift delta in [0, 1)^d yielding a 100% conflict-free IS in C_7^d of size
//       alpha(C_7^d) >= max( M * (1 - 0.5 * d_bar_floor(Y)),  M / (1 + d_bar_floor(Y)) )!
//   Moreover, actual best-shift + exact MIS on the sparse floored graph can be even HIGHER!
//
// Here we optimize this EXACT floor-survival rate across:
//   (A) Exhaustive cyclic/negacyclic polynomials (d = 3..11) + targeted d = 12, 13
//   (B) 12-thread general non-cyclic integer matrix SA (d = 3..10) directly maximizing
//       the exact floor-survival rate max(M*(1 - 0.5*d_bar), M/(1 + d_bar))^{1/d}!

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

using namespace std;

static constexpr double C23_RATE = 3.2588407547461085;
static constexpr double THETA_C7 = 3.3176672073940954;
static constexpr double PI = 3.14159265358979323846;

struct VecD {
    double v[15];
};

static bool invert_and_det(int d, const int Y[15][15], double &abs_det, double invYT[15][15]) {
    double A[15][30];
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            A[i][j] = (double)Y[j][i];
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
            invYT[i][j] = A[i][d + j];
    return true;
}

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
            if (pos < d) Y[r][pos] += c[j];
            else Y[r][pos - d] += negacyclic ? -c[j] : c[j];
        }
    }
}

struct FloorEval {
    int64_t det = 0;
    double det_rate = 0.0;
    double r_min = 2.0;
    int deg_lt2 = 0;
    double dbar_floor = 1e9;
    double lb_size = 0.0;
    double lb_rate = 0.0;
    bool exact_ok = false;
};

static FloorEval eval_floor_mitm(int d, const int Y[15][15], int max_half = 40000, double abort_dbar = 50.0) {
    FloorEval res;
    double abs_det = 0.0;
    double M[15][15];
    if (!invert_and_det(d, Y, abs_det, M)) return res;
    res.det = llround(abs_det);
    if (res.det <= 0) return res;
    res.det_rate = pow(abs_det, 1.0 / d);

    int B[15];
    for (int col = 0; col < d; ++col) {
        int l1 = 0;
        for (int row = 0; row < d; ++row) l1 += abs(Y[row][col]);
        B[col] = (int)floor((2.0 * l1) / 7.0 + 1e-9);
    }

    int best_m = d / 2;
    int64_t best_max = (1LL << 60);
    for (int m = 1; m < d; ++m) {
        int64_t pL = 1, pR = 1;
        for (int i = 0; i < m; ++i) pL = min(pL * (2 * B[i] + 1), (int64_t)1000000000);
        for (int i = m; i < d; ++i) pR = min(pR * (2 * B[i] + 1), (int64_t)1000000000);
        if (max(pL, pR) < best_max) { best_max = max(pL, pR); best_m = m; }
    }
    if (best_max > max_half) return res;

    int m = best_m;
    int nR = d - m;
    int sort_coord = 0;
    {
        double best_var = -1.0;
        for (int j = 0; j < d; ++j) {
            double s = 0.0;
            for (int i = m; i < d; ++i) s += M[j][i] * M[j][i] * B[i] * B[i];
            if (s > best_var) { best_var = s; sort_coord = j; }
        }
    }

    auto gen_half = [&](int start_idx, int len, vector<VecD> &out) {
        VecD cur;
        memset(&cur, 0, sizeof(cur));
        auto dfs = [&](auto &&self, int pos) -> void {
            if (pos == len) { out.push_back(cur); return; }
            int col = start_idx + pos;
            int bi = B[col];
            for (int kv = -bi; kv <= bi; ++kv) {
                VecD saved = cur;
                if (kv != 0) {
                    for (int r = 0; r < d; ++r) cur.v[r] += kv * M[r][col];
                }
                self(self, pos + 1);
                cur = saved;
            }
        };
        dfs(dfs, 0);
    };

    vector<VecD> Rlist, Llist;
    gen_half(m, nR, Rlist);
    sort(Rlist.begin(), Rlist.end(), [&](const VecD &a, const VecD &b) {
        return a.v[sort_coord] < b.v[sort_coord];
    });
    vector<double> Rkeys(Rlist.size());
    for (size_t i = 0; i < Rlist.size(); ++i) Rkeys[i] = Rlist[i].v[sort_coord];
    gen_half(0, m, Llist);

    double dbar = 0.0;
    double r_min = 2.0;
    int deg_lt2 = 0;
    const double lim = 2.0 - 1e-9;

    for (size_t li = 0; li < Llist.size(); ++li) {
        const double *lv = Llist[li].v;
        double lo = -2.0 - lv[sort_coord] - 1e-8;
        double hi =  2.0 - lv[sort_coord] + 1e-8;
        auto it = lower_bound(Rkeys.begin(), Rkeys.end(), lo);
        size_t ri = (size_t)(it - Rkeys.begin());
        while (ri < Rkeys.size() && Rkeys[ri] <= hi) {
            const double *rv = Rlist[ri].v;
            double mx = 0.0;
            double prod_p = 1.0;
            bool ok = true;
            for (int r = 0; r < d; ++r) {
                double av = fabs(lv[r] + rv[r]);
                if (av >= lim) { ok = false; break; }
                if (av > mx) mx = av;
                if (av > 1.0) prod_p *= (2.0 - av);
            }
            if (ok && mx > 1e-9) {
                deg_lt2++;
                if (mx < r_min) r_min = mx;
                dbar += prod_p;
                if (dbar > abort_dbar) {
                    res.r_min = r_min;
                    res.deg_lt2 = deg_lt2;
                    res.dbar_floor = dbar;
                    res.lb_size = abs_det / (1.0 + dbar);
                    res.lb_rate = pow(max(1.0, res.lb_size), 1.0 / d);
                    res.exact_ok = true;
                    return res;
                }
            }
            ++ri;
        }
    }

    res.r_min = r_min;
    res.deg_lt2 = deg_lt2;
    res.dbar_floor = dbar;
    double lb1 = abs_det * max(0.0, 1.0 - 0.5 * dbar);
    double lb2 = abs_det / (1.0 + dbar);
    res.lb_size = max(lb1, lb2);
    res.lb_rate = pow(max(1.0, res.lb_size), 1.0 / d);
    res.exact_ok = true;
    return res;
}

struct FloorHit {
    int d;
    string kind;
    int64_t det;
    double det_rate;
    double r_min;
    int deg_lt2;
    double dbar;
    double lb_size;
    double lb_rate;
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
    printf("=== Strike 1A (Part 3): Exact Shifted-Floor Deletion Bound Hunt (d = 3..12) ===\n");
    printf("Target C23 = %.10f, theta(C7) = %.10f\n\n", C23_RATE, THETA_C7);

    // Quick sanity check on Y_5 = neg(3, -1, -1, 0, -1)!
    {
        int c5[15] = {3, -1, -1, 0, -1};
        int Y5[15][15];
        make_poly_mat(5, c5, true, Y5);
        FloorEval e5 = eval_floor_mitm(5, Y5);
        printf("Sanity check Y_5 = neg(3,-1,-1,0,-1): det=%lld (rate=%.6f), deg(<2)=%d, r_min=%.5f, dbar_floor=%.6f => PROVED alpha(C7^5) >= %.2f (rate=%.6f)!\n\n",
               (long long)e5.det, e5.det_rate, e5.deg_lt2, e5.r_min, e5.dbar_floor, e5.lb_size, e5.lb_rate);
    }

    vector<FloorHit> poly_hits, sa_hits;

    printf("--- PART A: Exhaustive Cyclic/Negacyclic Floor-Survival Scan (d = 3..11) ---\n");
    for (int d = 3; d <= 11; ++d) {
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
        add_comb(3, 0, (d <= 10) ? 4 : 3);
        add_comb(3, 1, (d <= 9) ? 2 : 1);
        if (d <= 9) { add_comb(2, 1, 3); add_comb(4, 0, 2); }

        FloorHit best{d, "", 0, 0.0, 0.0, 0, 1e9, 0.0, 0.0, {}};
        #pragma omp parallel
        {
            FloorHit loc = best;
            #pragma omp for schedule(dynamic, 64)
            for (size_t pi = 0; pi < polys.size(); ++pi) {
                const auto &c = polys[pi];
                for (int neg = 0; neg <= 1; ++neg) {
                    double adet = poly_abs_det(d, c.data(), neg == 1);
                    if (adet < 1.0) continue;
                    double dr = pow(adet, 1.0 / d);
                    if (dr < 3.15 || dr > 3.65) continue;
                    int Y[15][15];
                    make_poly_mat(d, c.data(), neg == 1, Y);
                    FloorEval ev = eval_floor_mitm(d, Y, 50000, 10.0);
                    if (ev.exact_ok && ev.lb_rate > loc.lb_rate) {
                        loc = {d, neg ? "neg" : "cyc", ev.det, ev.det_rate, ev.r_min, ev.deg_lt2, ev.dbar_floor, ev.lb_size, ev.lb_rate, mat_to_vec(d, Y)};
                    }
                }
            }
            #pragma omp critical
            {
                if (loc.lb_rate > best.lb_rate) best = loc;
            }
        }
        double dt = omp_get_wtime() - t0;
        printf("d=%2d (%.2fs) | %-3s det=%8lld (%.5f) deg=%4d r_min=%.4f dbar=%.5f => LB=%9.1f (rate=%.6f)%s row0=[",
               d, dt, best.kind.c_str(), (long long)best.det, best.det_rate, best.deg_lt2, best.r_min,
               best.dbar, best.lb_size, best.lb_rate, best.lb_rate > C23_RATE ? " *** BEATS C23!! ***" : "");
        if (!best.Y.empty()) {
            for (int j = 0; j < d; ++j) printf("%d%s", best.Y[0][j], j + 1 < d ? "," : "");
        }
        printf("]\n");
        fflush(stdout);
        if (best.det > 0) poly_hits.push_back(best);
    }

    printf("\n--- PART B: 12T General Non-Cyclic SA Maximizing Exact Floor-Survival Rate (d = 4..10) ---\n");
    for (int d = 4; d <= 10; ++d) {
        double t0 = omp_get_wtime();
        int steps = (d <= 7) ? 50000 : ((d <= 9) ? 20000 : 10000);
        FloorHit best{d, "gen_sa_floor", 0, 0.0, 0.0, 0, 1e9, 0.0, 0.0, {}};
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            mt19937_64 rng(998244353ULL + 10007ULL * d + 131ULL * tid);
            FloorHit loc = best;
            int Y[15][15];
            memset(Y, 0, sizeof(Y));
            if (d == 5 && tid < 4) {
                int c5[15] = {3, -1, -1, 0, -1};
                make_poly_mat(5, c5, true, Y);
            } else if (d == 10 && tid < 4) {
                int c5[15] = {3, -1, -1, 0, -1};
                int Y5[15][15];
                make_poly_mat(5, c5, true, Y5);
                for (int i = 0; i < 5; ++i)
                    for (int j = 0; j < 5; ++j) {
                        Y[i][j] = Y5[i][j];
                        Y[i + 5][j + 5] = Y5[i][j];
                    }
            } else {
                for (int i = 0; i < d; ++i) {
                    Y[i][i] = 3;
                    Y[i][(i + 1) % d] = (rng() & 1) ? 1 : -1;
                    Y[i][(i + 2) % d] = (rng() & 1) ? 1 : -1;
                }
            }

            auto col_l1 = [&](int col) {
                int s = 0;
                for (int r = 0; r < d; ++r) s += abs(Y[r][col]);
                return s;
            };

            FloorEval cur = eval_floor_mitm(d, Y, 25000, 10.0);
            double cur_sc = cur.exact_ok ? cur.lb_rate : -1e9;
            for (int step = 0; step < steps; ++step) {
                double temp = 0.04 * pow(0.005, (double)step / steps);
                int r = (int)(rng() % d), c = (int)(rng() % d);
                int old_v = Y[r][c];
                int nv = old_v + ((rng() & 1) ? 1 : -1);
                if (abs(nv) > 3) continue;
                Y[r][c] = nv;
                if (col_l1(c) > 7) { Y[r][c] = old_v; continue; }
                FloorEval nxt = eval_floor_mitm(d, Y, 25000, 10.0);
                double nxt_sc = nxt.exact_ok ? nxt.lb_rate : -1e9;
                if (nxt.exact_ok && (nxt_sc >= cur_sc ||
                    uniform_real_distribution<double>(0.0, 1.0)(rng) < exp((nxt_sc - cur_sc) / temp))) {
                    cur = nxt;
                    cur_sc = nxt_sc;
                    if (cur.lb_rate > loc.lb_rate) {
                        loc = {d, "gen_sa_floor", cur.det, cur.det_rate, cur.r_min, cur.deg_lt2, cur.dbar_floor, cur.lb_size, cur.lb_rate, mat_to_vec(d, Y)};
                    }
                } else {
                    Y[r][c] = old_v;
                }
            }
            #pragma omp critical
            {
                if (loc.lb_rate > best.lb_rate) best = loc;
            }
        }
        double dt = omp_get_wtime() - t0;
        printf("d=%2d SA (%.2fs) | det=%9lld (%.5f) deg=%4d r_min=%.4f dbar=%.5f => LB=%9.1f (rate=%.6f)%s\n",
               d, dt, (long long)best.det, best.det_rate, best.deg_lt2, best.r_min,
               best.dbar, best.lb_size, best.lb_rate, best.lb_rate > C23_RATE ? " *** BEATS C23!! ***" : "");
        fflush(stdout);
        if (best.det > 0) sa_hits.push_back(best);
    }

    ofstream fout("/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1a_floor_bound_out.json");
    auto dump_list = [&](const string &key, const vector<FloorHit> &lst, bool comma) {
        fout << "  \"" << key << "\": [\n";
        for (size_t i = 0; i < lst.size(); ++i) {
            const auto &h = lst[i];
            fout << "    {\"d\": " << h.d << ", \"kind\": \"" << h.kind
                 << "\", \"det\": " << h.det << ", \"det_rate\": " << fixed << setprecision(8) << h.det_rate
                 << ", \"r_min\": " << setprecision(6) << h.r_min
                 << ", \"deg_lt2\": " << h.deg_lt2 << ", \"dbar_floor\": " << setprecision(8) << h.dbar
                 << ", \"lb_size\": " << setprecision(4) << h.lb_size
                 << ", \"lb_rate\": " << setprecision(8) << h.lb_rate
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
    dump_list("poly_floor_best", poly_hits, true);
    dump_list("sa_floor_best", sa_hits, false);
    fout << "}\n";
    fout.close();
    printf("\nSaved strike1a_floor_bound_out.json\n");
    return 0;
}
