// Phase 2 Step 2: C++17 + OpenMP Exact Sliver-Lattice Search (d = 5..10).
// Optimizes J_gamma(B) = |det(B)| - gamma * E_sliver(B) over full-rank integer
// matrices B in Z^{d x d}, using LLL + exact fixed-radius Schnorr-Euchner DFS
// to evaluate exact E_sliver(B) = det(B) * sum_{v in Lambda\0} prod_r clip(2 - 7*|v_r|, 0, 1).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

static constexpr int MAXD = 12;
static constexpr double THRESH_DUP = 1.0 / 7.0;
static constexpr double THRESH_EDGE = 2.0 / 7.0;

struct MatI {
    int d;
    int64_t a[MAXD][MAXD];
};

static __int128 bareiss_det(const MatI &M) {
    int d = M.d;
    __int128 b[MAXD][MAXD];
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            b[i][j] = M.a[i][j];
    int sign = 1;
    __int128 prev_piv = 1;
    for (int k = 0; k < d - 1; ++k) {
        if (b[k][k] == 0) {
            int sw = -1;
            for (int r = k + 1; r < d; ++r) {
                if (b[r][k] != 0) { sw = r; break; }
            }
            if (sw == -1) return 0;
            for (int j = k; j < d; ++j) std::swap(b[k][j], b[sw][j]);
            sign = -sign;
        }
        __int128 piv = b[k][k];
        for (int i = k + 1; i < d; ++i) {
            for (int j = k + 1; j < d; ++j) {
                b[i][j] = (b[i][j] * piv - b[i][k] * b[k][j]) / prev_piv;
            }
        }
        prev_piv = piv;
    }
    return sign * b[d - 1][d - 1];
}

static bool invert_mat(const MatI &B, double A[MAXD][MAXD]) {
    int d = B.d;
    long double aug[MAXD][2 * MAXD];
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            aug[i][j] = (long double)B.a[i][j];
            aug[i][d + j] = (i == j) ? 1.0L : 0.0L;
        }
    }
    for (int k = 0; k < d; ++k) {
        int piv = k;
        long double best = std::fabsl(aug[k][k]);
        for (int r = k + 1; r < d; ++r) {
            long double v = std::fabsl(aug[r][k]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-12L) return false;
        if (piv != k) {
            for (int j = 0; j < 2 * d; ++j) std::swap(aug[k][j], aug[piv][j]);
        }
        long double inv = 1.0L / aug[k][k];
        for (int j = k; j < 2 * d; ++j) aug[k][j] *= inv;
        for (int i = 0; i < d; ++i) {
            if (i == k) continue;
            long double f = aug[i][k];
            if (f == 0.0L) continue;
            for (int j = k; j < 2 * d; ++j) aug[i][j] -= f * aug[k][j];
        }
    }
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            A[i][j] = (double)aug[i][d + j];
    return true;
}

static void lll_reduce_cols(int d, double A[MAXD][MAXD], double B_rows[MAXD][MAXD], double delta = 0.99) {
    double gs[MAXD][MAXD];
    double mu[MAXD][MAXD];
    double norm2[MAXD];

    auto update_gs = [&](int up_to) {
        for (int j = 0; j <= up_to; ++j) {
            for (int r = 0; r < d; ++r) gs[r][j] = A[r][j];
            for (int i = 0; i < j; ++i) {
                double dot = 0.0;
                for (int r = 0; r < d; ++r) dot += A[r][j] * gs[r][i];
                double denom = norm2[i];
                mu[j][i] = (denom > 1e-18) ? (dot / denom) : 0.0;
                for (int r = 0; r < d; ++r) gs[r][j] -= mu[j][i] * gs[r][i];
            }
            double n2 = 0.0;
            for (int r = 0; r < d; ++r) n2 += gs[r][j] * gs[r][j];
            norm2[j] = n2;
        }
    };

    update_gs(d - 1);
    int k = 1;
    int guards = 0;
    while (k < d && guards++ < 2000) {
        for (int j = k - 1; j >= 0; --j) {
            double dot = 0.0;
            for (int r = 0; r < d; ++r) dot += A[r][k] * gs[r][j];
            double m = (norm2[j] > 1e-18) ? (dot / norm2[j]) : 0.0;
            long long q = std::llround(m);
            if (q != 0) {
                double dq = (double)q;
                for (int r = 0; r < d; ++r) A[r][k] -= dq * A[r][j];
                for (int c = 0; c < d; ++c) B_rows[j][c] += dq * B_rows[k][c];
            }
        }
        update_gs(k);
        if (norm2[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * norm2[k - 1]) {
            k++;
        } else {
            for (int r = 0; r < d; ++r) std::swap(A[r][k], A[r][k - 1]);
            for (int c = 0; c < d; ++c) std::swap(B_rows[k][c], B_rows[k - 1][c]);
            update_gs(k);
            k = std::max(k - 1, 1);
        }
    }
}

struct SliverResult {
    long long det;
    double E_sliver;
    double min_linf;
    int n_bad_pairs;
    bool has_dup;
    bool hit_limit;
    bool ok;
};

static SliverResult sliver_eval(const MatI &B_in, double max_sum_p, long long max_nodes) {
    int d = B_in.d;
    __int128 det128 = bareiss_det(B_in);
    if (det128 < 0) det128 = -det128;
    if (det128 == 0 || det128 > (__int128)10000000LL) {
        return {0, 1e18, 0.0, 0, true, false, false};
    }
    long long det = (long long)det128;

    double A[MAXD][MAXD];
    if (!invert_mat(B_in, A)) return {det, 1e18, 0.0, 0, true, false, false};

    double B_rows[MAXD][MAXD];
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            B_rows[i][j] = (double)B_in.a[i][j];

    lll_reduce_cols(d, A, B_rows, 0.99);

    // Quick torus pre-check on columns & pairwise +/- sums of A (reject < 1/7 immediately)
    for (int j = 0; j < d; ++j) {
        double mx = 0.0;
        for (int r = 0; r < d; ++r) {
            double v = A[r][j] - std::llround(A[r][j]);
            mx = std::max(mx, std::fabs(v));
        }
        if (mx > 1e-11 && mx < THRESH_DUP - 1e-11) {
            return {det, 1e18, mx, 0, true, false, true};
        }
    }
    for (int j1 = 0; j1 < d; ++j1) {
        for (int j2 = j1 + 1; j2 < d; ++j2) {
            for (int sgn : {-1, 1}) {
                double mx = 0.0;
                for (int r = 0; r < d; ++r) {
                    double v = (A[r][j1] + sgn * A[r][j2]);
                    v -= std::llround(v);
                    mx = std::max(mx, std::fabs(v));
                }
                if (mx > 1e-11 && mx < THRESH_DUP - 1e-11) {
                    return {det, 1e18, mx, 0, true, false, true};
                }
            }
        }
    }

    // Gram-Schmidt orthogonalization of A
    double gs[MAXD][MAXD], mu[MAXD][MAXD], norm2[MAXD];
    for (int j = 0; j < d; ++j) {
        for (int r = 0; r < d; ++r) gs[r][j] = A[r][j];
        for (int i = 0; i < j; ++i) {
            double dot = 0.0;
            for (int r = 0; r < d; ++r) dot += A[r][j] * gs[r][i];
            mu[j][i] = (norm2[i] > 1e-18) ? (dot / norm2[i]) : 0.0;
            for (int r = 0; r < d; ++r) gs[r][j] -= mu[j][i] * gs[r][i];
        }
        double n2 = 0.0;
        for (int r = 0; r < d; ++r) n2 += gs[r][j] * gs[r][j];
        norm2[j] = n2;
    }

    // Dual bounds for fixed radius target_inf = 2/7
    const double target_inf = THRESH_EDGE;
    const double R2 = (double)d * target_inf * target_inf;
    int64_t c_abs_max[MAXD];
    for (int i = 0; i < d; ++i) {
        double l1 = 0.0;
        for (int j = 0; j < d; ++j) l1 += std::fabs(B_rows[i][j]);
        c_abs_max[i] = (int64_t)std::floor(target_inf * l1 + 1e-6);
    }

    long long nodes = 0;
    bool hit_limit = false;
    bool has_dup = false;
    bool sum_abort = false;
    double sum_p = 0.0;
    double min_linf = 1.0;
    int n_bad_pairs = 0;

    int64_t c[MAXD] = {0};
    double acc_x[MAXD + 1][MAXD];
    for (int r = 0; r < d; ++r) acc_x[d][r] = 0.0;

    auto dfs = [&](auto &self, int k, double part_l2, bool nonzero) -> void {
        if (hit_limit || has_dup || sum_abort) return;
        if (++nodes > max_nodes) {
            hit_limit = true;
            return;
        }
        if (k < 0) {
            if (!nonzero) return;
            double mx = 0.0;
            for (int r = 0; r < d; ++r) mx = std::max(mx, std::fabs(acc_x[0][r]));
            if (mx < THRESH_DUP - 1e-11) {
                min_linf = std::min(min_linf, mx);
                has_dup = true;
                return;
            }
            if (mx < THRESH_EDGE - 1e-12) {
                double p = 1.0;
                for (int r = 0; r < d; ++r) {
                    double w = 2.0 - 7.0 * std::fabs(acc_x[0][r]);
                    if (w < 0.0) w = 0.0;
                    if (w > 1.0) w = 1.0;
                    p *= w;
                }
                sum_p += p;
                n_bad_pairs++;
                if (mx < min_linf) min_linf = mx;
                if (sum_p > max_sum_p) {
                    sum_abort = true;
                    return;
                }
            }
            return;
        }
        if (norm2[k] < 1e-18) return;
        double shift = 0.0;
        for (int j = k + 1; j < d; ++j) shift += mu[j][k] * (double)c[j];
        double rem = R2 - part_l2;
        if (rem < -1e-12) return;
        if (rem < 0.0) rem = 0.0;
        double rad = std::sqrt(rem / norm2[k]);
        int64_t lo = (int64_t)std::ceil(-shift - rad - 1e-9);
        int64_t hi = (int64_t)std::floor(-shift + rad + 1e-9);
        lo = std::max(lo, -c_abs_max[k]);
        hi = std::min(hi, c_abs_max[k]);

        int64_t center = (int64_t)std::llround(-shift);
        center = std::max(lo, std::min(hi, center));

        auto try_val = [&](int64_t ck) {
            if (hit_limit || has_dup || sum_abort) return;
            if (!nonzero && ck < 0) return;
            double diff = (double)ck + shift;
            double new_l2 = part_l2 + diff * diff * norm2[k];
            if (new_l2 > R2 + 1e-11) return;
            c[k] = ck;
            for (int r = 0; r < d; ++r) acc_x[k][r] = acc_x[k + 1][r] + (double)ck * A[r][k];
            self(self, k - 1, new_l2, nonzero || (ck != 0));
        };

        try_val(center);
        for (int64_t step = 1; center - step >= lo || center + step <= hi; ++step) {
            if (center + step <= hi) try_val(center + step);
            if (center - step >= lo) try_val(center - step);
        }
    };

    dfs(dfs, d - 1, 0.0, false);

    if (has_dup) {
        return {det, 1e18, min_linf, n_bad_pairs, true, false, true};
    }
    if (hit_limit || sum_abort) {
        return {det, (double)det * sum_p, min_linf, n_bad_pairs, false, true, false};
    }
    if (n_bad_pairs == 0) {
        min_linf = THRESH_EDGE;
    }
    return {det, (double)det * sum_p, min_linf, n_bad_pairs, false, false, true};
}

static MatI make_neg_circ(const std::vector<int> &row, int sign) {
    MatI B{};
    int d = (int)row.size();
    B.d = d;
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            B.a[i][j] = (j >= i) ? row[j - i] : sign * row[d + j - i];
        }
    }
    return B;
}

static void place_block(MatI &dst, int &off, const MatI &blk) {
    for (int i = 0; i < blk.d; ++i)
        for (int j = 0; j < blk.d; ++j)
            dst.a[off + i][off + j] = blk.a[i][j];
    off += blk.d;
}

static std::vector<MatI> build_seeds(int d) {
    MatI M1{}; M1.d = 1; M1.a[0][0] = 3;
    MatI M2 = make_neg_circ({3, 1}, -1);              // det = 10
    MatI M3 = make_neg_circ({3, 1, -1}, 1);           // det = 36
    MatI M4 = make_neg_circ({3, -1, -1, 0}, -1);      // det = 113
    MatI M5 = make_neg_circ({3, 1, 0, 1, 1}, -1);     // det = 382

    auto make_combo = [&](std::initializer_list<MatI> blks) {
        MatI B{}; B.d = d;
        int off = 0;
        for (const auto &b : blks) place_block(B, off, b);
        return B;
    };

    std::vector<MatI> seeds;
    auto push_mat = [&](std::initializer_list<std::initializer_list<int>> rows) {
        MatI M{}; M.d = (int)rows.size();
        int r = 0;
        for (const auto &row : rows) {
            int c = 0;
            for (int v : row) M.a[r][c++] = v;
            r++;
        }
        seeds.push_back(M);
    };
    if (d == 5) {
        seeds.push_back(M5);
        seeds.push_back(make_combo({M3, M2}));
        seeds.push_back(make_combo({M4, M1}));
        push_mat({{-3,0,-7,1,2},{-1,0,-5,3,5},{8,3,8,7,4},{2,0,3,-7,-1},{-1,0,-3,4,1}});
    } else if (d == 6) {
        seeds.push_back(make_combo({M5, M1}));
        seeds.push_back(make_combo({M3, M3}));
        seeds.push_back(make_combo({M4, M2}));
        seeds.push_back(make_neg_circ({3, 0, -1, 0, 1, 0}, 1));
        push_mat({{1,0,0,3,0,0},{0,1,-1,-1,3,0},{3,0,1,-1,0,3},{-3,1,0,1,0,0},{-3,-3,0,1,1,-3},{0,0,-3,0,0,1}});
    } else if (d == 7) {
        seeds.push_back(make_combo({M5, M2}));
        seeds.push_back(make_combo({M4, M3}));
        seeds.push_back(make_combo({M3, M2, M2}));
        push_mat({{-2,4,-1,-7,8,-4,2},{-1,1,-3,-6,-5,-3,0},{-6,-5,-5,-7,-5,8,1},{-1,3,-1,0,-5,-6,4},{2,-5,3,3,7,8,-2},{1,-4,0,-3,7,5,2},{-2,-4,0,1,-1,7,-2}});
    } else if (d == 8) {
        seeds.push_back(make_combo({M5, M3}));
        seeds.push_back(make_combo({M4, M4}));
        seeds.push_back(make_combo({M5, M2, M1}));
        push_mat({{3,1,0,0,0,0,0,0},{-4,2,0,0,0,0,0,1},{0,-1,3,1,2,4,0,-1},{2,-1,2,4,-3,-4,0,-2},{-1,1,0,0,2,4,1,2},{-1,-1,4,1,1,7,1,4},{-3,0,3,1,2,4,3,1},{0,0,0,0,0,0,-1,3}});
    } else if (d == 9) {
        seeds.push_back(make_combo({M5, M4}));
        seeds.push_back(make_combo({M3, M3, M3}));
        seeds.push_back(make_combo({M5, M2, M2}));
    } else if (d == 10) {
        seeds.push_back(make_combo({M5, M5}));
        seeds.push_back(make_combo({M5, M3, M2}));
    }

    MatI B3I{}; B3I.d = d;
    for (int i = 0; i < d; ++i) {
        B3I.a[i][i] = 3;
        B3I.a[i][(i + 1) % d] = 1;
        B3I.a[(i + 1) % d][i] = -1;
    }
    seeds.push_back(B3I);
    return seeds;
}

struct CandidateHit {
    long long det;
    double E_sliver;
    double strict_del;
    double nudge_est;
    double min_linf;
    int n_bad_pairs;
    MatI B;
};

static std::string mat_to_json(const MatI &M) {
    std::ostringstream oss;
    oss << "[";
    for (int i = 0; i < M.d; ++i) {
        if (i) oss << ",";
        oss << "[";
        for (int j = 0; j < M.d; ++j) {
            if (j) oss << ",";
            oss << M.a[i][j];
        }
        oss << "]";
    }
    oss << "]";
    return oss.str();
}

int main() {
    auto t_start = std::chrono::steady_clock::now();

    // Mandatory Startup Self-Test on M5 = neg(3,1,0,1,1)
    MatI M5 = make_neg_circ({3, 1, 0, 1, 1}, -1);
    SliverResult st = sliver_eval(M5, 1e9, 5000000);
    std::cout << std::fixed << std::setprecision(6)
              << "[Self-Test M5] det=" << st.det
              << " ok=" << st.ok << " hit_limit=" << st.hit_limit << " has_dup=" << st.has_dup
              << " n_bad_pairs=" << st.n_bad_pairs
              << " min_linf=" << st.min_linf
              << " E_sliver=" << st.E_sliver << std::endl;

    if (!st.ok || st.det != 382 || st.hit_limit || st.has_dup || st.n_bad_pairs != 10 ||
        std::fabs(st.min_linf - 108.0 / 382.0) >= 1e-6 ||
        std::fabs(st.E_sliver - 32.9400) >= 1e-3) {
        std::cerr << "FATAL: Self-test on M5 failed!" << std::endl;
        return 1;
    }

    const double gammas[4] = {0.45, 0.55, 0.75, 1.00};
    std::vector<int> dims = {5, 6, 7, 8, 9, 10};

    std::ostringstream json_out;
    json_out << "{\n  \"self_test_m5\": {\"det\": " << st.det
             << ", \"E_sliver\": " << std::setprecision(8) << st.E_sliver
             << ", \"min_linf\": " << st.min_linf
             << ", \"n_bad_pairs\": " << st.n_bad_pairs << "},\n  \"by_d\": [\n";

    bool first_d = true;
    for (int d : dims) {
        auto td0 = std::chrono::steady_clock::now();
        std::vector<MatI> seeds = build_seeds(d);
        int iters_per_worker = (d <= 6) ? 20000 : (d == 7 ? 12000 : (d == 8 ? 8000 : 4000));
        long long sa_nodes = (d <= 7) ? 120000 : 40000;
        double min_det = std::pow(2.90, d);
        double max_det = std::pow(3.60, d);

        std::vector<CandidateHit> pool;
        std::mutex mtx;

        #pragma omp parallel num_threads(32)
        {
            int tid = omp_get_thread_num();
            double gamma = gammas[tid % 4];
            std::mt19937_64 rng(20260800ULL + (uint64_t)d * 131071ULL + (uint64_t)tid * 997ULL);
            MatI B = seeds[tid % seeds.size()];

            // Half of workers start with small unimodular shear + small perturbation
            if (tid >= (int)seeds.size()) {
                for (int s = 0; s < d; ++s) {
                    int r1 = rng() % d, r2 = rng() % d;
                    if (r1 != r2) {
                        int c = (rng() & 1) ? 1 : -1;
                        bool ok_bound = true;
                        for (int j = 0; j < d; ++j)
                            if (std::abs(B.a[r1][j] + c * B.a[r2][j]) > 10) ok_bound = false;
                        if (ok_bound) {
                            for (int j = 0; j < d; ++j) B.a[r1][j] += c * B.a[r2][j];
                        }
                    }
                }
            }

            auto score_mat = [&](const MatI &M, SliverResult &res_out) -> double {
                __int128 det128 = bareiss_det(M);
                if (det128 < 0) det128 = -det128;
                double d_f = (double)det128;
                if (det128 == 0 || d_f < min_det || d_f > max_det) return -1e18;
                res_out = sliver_eval(M, 0.60, sa_nodes);
                if (!res_out.ok || res_out.has_dup || res_out.hit_limit) return -1e18;
                double obj = (double)res_out.det - gamma * res_out.E_sliver;
                if (obj < 1.0) obj = 1.0;
                return std::log(obj);
            };

            SliverResult cur_res{};
            double cur_sc = score_mat(B, cur_res);
            if (cur_sc < -1e17) {
                B = seeds[0];
                cur_sc = score_mat(B, cur_res);
            }

            std::vector<CandidateHit> local_hits;
            auto dedup_trim = [&](std::vector<CandidateHit> &vec, size_t keep_each) {
                std::vector<CandidateHit> out;
                std::vector<std::tuple<long long, long long, int>> keys;
                auto add_from = [&](auto cmp) {
                    std::sort(vec.begin(), vec.end(), cmp);
                    size_t cnt = 0;
                    for (const auto &item : vec) {
                        auto k = std::make_tuple(item.det, (long long)std::llround(item.E_sliver * 1000.0), item.n_bad_pairs);
                        bool ex = false;
                        for (const auto &kk : keys) if (kk == k) { ex = true; break; }
                        if (!ex) {
                            keys.push_back(k);
                            out.push_back(item);
                            if (++cnt >= keep_each) break;
                        }
                    }
                };
                add_from([](const CandidateHit &a, const CandidateHit &b) { return a.strict_del > b.strict_del; });
                add_from([](const CandidateHit &a, const CandidateHit &b) { return a.nudge_est > b.nudge_est; });
                vec.swap(out);
            };
            auto record_hit = [&](const MatI &M, const SliverResult &r) {
                if (!r.ok || r.has_dup || r.hit_limit) return;
                CandidateHit h;
                h.det = r.det;
                h.E_sliver = r.E_sliver;
                h.strict_del = (double)r.det - r.E_sliver;
                h.nudge_est = (double)r.det - 0.50 * r.E_sliver;
                h.min_linf = r.min_linf;
                h.n_bad_pairs = r.n_bad_pairs;
                h.B = M;
                local_hits.push_back(h);
                if (local_hits.size() > 80) {
                    dedup_trim(local_hits, 20);
                }
            };
            record_hit(B, cur_res);

            for (int it = 0; it < iters_per_worker; ++it) {
                double frac = (double)it / iters_per_worker;
                double temp = 0.14 * std::pow(0.002 / 0.14, frac);

                MatI Bn = B;
                int mv = rng() % 100;
                if (mv < 60) {
                    int r = rng() % d, c = rng() % d;
                    int delta = ((rng() & 1) ? 1 : -1) * ((rng() % 5 == 0) ? 2 : 1);
                    if (std::abs(Bn.a[r][c] + delta) <= 12) Bn.a[r][c] += delta;
                    else continue;
                } else if (mv < 85) {
                    int r1 = rng() % d, r2 = rng() % d;
                    if (r1 != r2) {
                        int s = (rng() & 1) ? 1 : -1;
                        bool row_op = (rng() & 1);
                        bool ok_b = true;
                        if (row_op) {
                            for (int j = 0; j < d; ++j)
                                if (std::abs(Bn.a[r1][j] + s * Bn.a[r2][j]) > 12) ok_b = false;
                            if (ok_b) for (int j = 0; j < d; ++j) Bn.a[r1][j] += s * Bn.a[r2][j];
                        } else {
                            for (int i = 0; i < d; ++i)
                                if (std::abs(Bn.a[i][r1] + s * Bn.a[i][r2]) > 12) ok_b = false;
                            if (ok_b) for (int i = 0; i < d; ++i) Bn.a[i][r1] += s * Bn.a[i][r2];
                        }
                    }
                    int r = rng() % d, c = rng() % d;
                    int delta = (rng() & 1) ? 1 : -1;
                    if (std::abs(Bn.a[r][c] + delta) <= 12) Bn.a[r][c] += delta;
                } else {
                    for (int k = 0; k < 2; ++k) {
                        int r = rng() % d, c = rng() % d;
                        int delta = (rng() & 1) ? 1 : -1;
                        if (std::abs(Bn.a[r][c] + delta) <= 12) Bn.a[r][c] += delta;
                    }
                }

                SliverResult nr{};
                double nsc = score_mat(Bn, nr);
                if (nsc <= -1e17) continue;
                if (nsc >= cur_sc || std::generate_canonical<double, 53>(rng) < std::exp((nsc - cur_sc) / temp)) {
                    B = Bn;
                    cur_sc = nsc;
                    cur_res = nr;
                    record_hit(B, cur_res);
                }
            }

            // Also include unperturbed seeds in pool
            if (tid == 0) {
                for (const auto &sd : seeds) {
                    SliverResult sr = sliver_eval(sd, 1e9, 1000000);
                    record_hit(sd, sr);
                }
            }
            dedup_trim(local_hits, 25);

            std::lock_guard<std::mutex> lk(mtx);
            pool.insert(pool.end(), local_hits.begin(), local_hits.end());
        }

        // Deduplicate BEFORE merging top-40 strict and top-40 nudge, then re-verify strictly with max_nodes=5M, max_sum_p=1e9
        auto dedup_sort = [&](std::vector<CandidateHit> &src) {
            std::vector<CandidateHit> out;
            std::vector<std::tuple<long long, long long, int>> keys;
            for (const auto &h : src) {
                auto k = std::make_tuple(h.det, (long long)std::llround(h.E_sliver * 1000.0), h.n_bad_pairs);
                bool ex = false;
                for (const auto &kk : keys) if (kk == k) { ex = true; break; }
                if (!ex) {
                    keys.push_back(k);
                    out.push_back(h);
                    if (out.size() >= 40) break;
                }
            }
            return out;
        };
        std::vector<CandidateHit> strict_ranked = pool;
        std::vector<CandidateHit> nudge_ranked = pool;
        std::sort(strict_ranked.begin(), strict_ranked.end(), [](const CandidateHit &a, const CandidateHit &b) {
            return a.strict_del > b.strict_del;
        });
        std::sort(nudge_ranked.begin(), nudge_ranked.end(), [](const CandidateHit &a, const CandidateHit &b) {
            return a.nudge_est > b.nudge_est;
        });

        std::vector<CandidateHit> merged_cands = dedup_sort(strict_ranked);
        for (const auto &h : dedup_sort(nudge_ranked)) merged_cands.push_back(h);

        std::vector<CandidateHit> verified;
        std::vector<std::tuple<long long, long long, int>> seen_keys;
        for (auto &cand : merged_cands) {
            SliverResult vr = sliver_eval(cand.B, 1e9, 5000000);
            if (!vr.ok || vr.has_dup || vr.hit_limit) continue;
            auto key = std::make_tuple(vr.det, (long long)std::llround(vr.E_sliver * 1000.0), vr.n_bad_pairs);
            bool dup_key = false;
            for (const auto &sk : seen_keys) if (sk == key) { dup_key = true; break; }
            if (dup_key) continue;
            seen_keys.push_back(key);
            cand.det = vr.det;
            cand.E_sliver = vr.E_sliver;
            cand.strict_del = (double)vr.det - vr.E_sliver;
            cand.nudge_est = (double)vr.det - 0.50 * vr.E_sliver;
            cand.min_linf = vr.min_linf;
            cand.n_bad_pairs = vr.n_bad_pairs;
            verified.push_back(cand);
        }

        auto by_strict = verified;
        auto by_nudge = verified;
        std::sort(by_strict.begin(), by_strict.end(), [](const CandidateHit &a, const CandidateHit &b) {
            return a.strict_del > b.strict_del;
        });
        std::sort(by_nudge.begin(), by_nudge.end(), [](const CandidateHit &a, const CandidateHit &b) {
            return a.nudge_est > b.nudge_est;
        });

        std::vector<CandidateHit> final_top;
        std::vector<std::tuple<long long, long long>> final_keys;
        auto add_top = [&](const std::vector<CandidateHit> &src) {
            int added = 0;
            for (const auto &h : src) {
                auto k = std::make_tuple(h.det, (long long)std::llround(h.E_sliver * 1000.0));
                bool ex = false;
                for (const auto &fk : final_keys) if (fk == k) { ex = true; break; }
                if (!ex) {
                    final_keys.push_back(k);
                    final_top.push_back(h);
                }
                if (++added >= 5) break;
            }
        };
        add_top(by_strict);
        add_top(by_nudge);

        double elapsed_d = std::chrono::duration<double>(std::chrono::steady_clock::now() - td0).count();
        std::cout << "\n=== d=" << d << " Top Verified Sliver Lattices (" << std::setprecision(2) << elapsed_d << "s) ===" << std::endl;
        for (const auto &h : final_top) {
            double del_rate = (h.strict_del > 1.0) ? std::pow(h.strict_del, 1.0 / d) : 0.0;
            double nudge_rate = (h.nudge_est > 1.0) ? std::pow(h.nudge_est, 1.0 / d) : 0.0;
            std::cout << "  d=" << d
                      << " det=" << std::setw(6) << h.det
                      << " E_sliv=" << std::setw(9) << std::setprecision(2) << h.E_sliver
                      << " strict=" << std::setw(8) << std::setprecision(1) << h.strict_del
                      << " del_rate=" << std::setprecision(5) << del_rate
                      << " nudge=" << std::setw(8) << std::setprecision(1) << h.nudge_est
                      << " nudge_rate=" << std::setprecision(5) << nudge_rate
                      << " min_linf=" << std::setprecision(6) << h.min_linf
                      << " bad=" << h.n_bad_pairs << std::endl;
        }

        if (!first_d) json_out << ",\n";
        first_d = false;
        json_out << "    {\"d\": " << d << ", \"elapsed_sec\": " << std::setprecision(3) << elapsed_d << ", \"hits\": [\n";
        for (size_t i = 0; i < final_top.size(); ++i) {
            const auto &h = final_top[i];
            double del_rate = (h.strict_del > 1.0) ? std::pow(h.strict_del, 1.0 / d) : 0.0;
            double nudge_rate = (h.nudge_est > 1.0) ? std::pow(h.nudge_est, 1.0 / d) : 0.0;
            json_out << "      {\"d\": " << d << ", \"det\": " << h.det
                     << ", \"E_sliver\": " << std::setprecision(4) << h.E_sliver
                     << ", \"strict_del\": " << std::setprecision(3) << h.strict_del
                     << ", \"del_rate\": " << std::setprecision(7) << del_rate
                     << ", \"nudge_est\": " << std::setprecision(3) << h.nudge_est
                     << ", \"nudge_rate\": " << std::setprecision(7) << nudge_rate
                     << ", \"min_linf\": " << std::setprecision(7) << h.min_linf
                     << ", \"n_bad_pairs\": " << h.n_bad_pairs
                     << ", \"B\": " << mat_to_json(h.B) << "}";
            if (i + 1 < final_top.size()) json_out << ",";
            json_out << "\n";
        }
        json_out << "    ]}";
    }

    double tot_elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    json_out << "\n  ],\n  \"total_elapsed_sec\": " << std::setprecision(3) << tot_elapsed << "\n}\n";

    std::string out_path = "/home/callard/shannon/research/03_charter_probes/charter_p2/sliver_lattices_out.json";
    std::ofstream ofs(out_path);
    ofs << json_out.str();
    ofs.close();
    std::cout << "\nSaved -> " << out_path << " (total " << std::setprecision(2) << tot_elapsed << "s)" << std::endl;
    return 0;
}
