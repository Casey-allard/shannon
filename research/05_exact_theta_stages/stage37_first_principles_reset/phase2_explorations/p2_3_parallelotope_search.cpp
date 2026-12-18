// Stage 37 Phase 2 — Track 37-P3 (3A-2) — Engine 2 (v2 with Soft-Tunneling Barrier Crossing!):
// High-Speed C++17 OpenMP Exact LLL + Fincke-Pohst Integer Parallelotope & Growing-Rank
// Cyclotomic Module Search for C_7^{boxtimes d} (d = 3..10) & Catalytic Mixed-Period Products!
//
// Key Upgrade (v2): Soft-Feasibility Tunneling SA!
//   Because tight optimal lattices (e.g. B_343, B_1050, M_2(Z[zeta_8])) sit on sharp min_linf = 1.0
//   peaks separated by infeasible integer steps, strict feasible-only random walks cannot cross
//   between distinct basins. Soft-tunneling SA scores E(B) = log|det B| - pen * max(0, 1 - lam_fast)^2
//   using fast LLL + pair/triple L_inf estimates to tunnel smoothly across infeasible bridges,
//   and certifies EVERY candidate with lam_fast >= 1.0 via 100% EXACT Fincke-Pohst sphere enumeration!
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror
// Run: CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=4 ./p2_3_par_bin <out_json_path>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int MAXN = 12;

struct MatD {
    int n = 0;
    double a[MAXN][MAXN]{};
};

struct MatI {
    int n = 0;
    int64_t a[MAXN][MAXN]{};
};

static bool inv_and_det(const MatD& M, MatD& Inv, double& det_out) {
    int n = M.n;
    double aug[MAXN][2 * MAXN]{};
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            aug[i][j] = M.a[i][j];
            aug[i][n + j] = (i == j) ? 1.0 : 0.0;
        }
    double det = 1.0;
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::fabs(aug[col][col]);
        for (int r = col + 1; r < n; ++r) {
            double v = std::fabs(aug[r][col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-11) return false;
        if (piv != col) {
            for (int j = 0; j < 2 * n; ++j) std::swap(aug[col][j], aug[piv][j]);
            det = -det;
        }
        double pv = aug[col][col];
        det *= pv;
        double inv_pv = 1.0 / pv;
        for (int j = col; j < 2 * n; ++j) aug[col][j] *= inv_pv;
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            double fac = aug[r][col];
            if (std::fabs(fac) < 1e-15) continue;
            for (int j = col; j < 2 * n; ++j) aug[r][j] -= fac * aug[col][j];
        }
    }
    Inv.n = n;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) Inv.a[i][j] = aug[i][n + j];
    det_out = det;
    return true;
}

static void lll_reduce_cols(MatD& B, MatI* U_out = nullptr, double delta = 0.99) {
    int n = B.n;
    if (U_out) {
        U_out->n = n;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) U_out->a[i][j] = (i == j) ? 1 : 0;
    }
    double Q[MAXN][MAXN]{};
    double mu[MAXN][MAXN]{};
    double norms2[MAXN]{};

    auto recompute_gs = [&]() {
        for (int i = 0; i < n; ++i) {
            double v[MAXN];
            for (int r = 0; r < n; ++r) v[r] = B.a[r][i];
            for (int j = 0; j < i; ++j) {
                double dot = 0.0;
                for (int r = 0; r < n; ++r) dot += B.a[r][i] * Q[r][j];
                double m = (norms2[j] > 1e-18) ? (dot / norms2[j]) : 0.0;
                mu[i][j] = m;
                for (int r = 0; r < n; ++r) v[r] -= m * Q[r][j];
            }
            double n2 = 0.0;
            for (int r = 0; r < n; ++r) { Q[r][i] = v[r]; n2 += v[r] * v[r]; }
            norms2[i] = n2;
        }
    };

    recompute_gs();
    int k = 1, it = 0;
    while (k < n && it < 1000) {
        ++it;
        bool changed = false;
        for (int j = k - 1; j >= 0; --j) {
            if (std::fabs(mu[k][j]) > 0.5) {
                int64_t q = static_cast<int64_t>(std::llround(mu[k][j]));
                if (q != 0) {
                    for (int r = 0; r < n; ++r) B.a[r][k] -= static_cast<double>(q) * B.a[r][j];
                    if (U_out)
                        for (int r = 0; r < n; ++r) U_out->a[r][k] -= q * U_out->a[r][j];
                    changed = true;
                }
            }
        }
        if (changed) recompute_gs();
        if (norms2[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * norms2[k - 1]) {
            ++k;
        } else {
            for (int r = 0; r < n; ++r) std::swap(B.a[r][k], B.a[r][k - 1]);
            if (U_out)
                for (int r = 0; r < n; ++r) std::swap(U_out->a[r][k], U_out->a[r][k - 1]);
            recompute_gs();
            k = std::max(k - 1, 1);
        }
    }
}

static bool compute_R(const MatD& A, double R[MAXN][MAXN]) {
    int n = A.n;
    double Q[MAXN][MAXN]{};
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) R[i][j] = 0.0;
    for (int j = 0; j < n; ++j) {
        double v[MAXN];
        for (int r = 0; r < n; ++r) v[r] = A.a[r][j];
        for (int i = 0; i < j; ++i) {
            double dot = 0.0;
            for (int r = 0; r < n; ++r) dot += Q[r][i] * v[r];
            R[i][j] = dot;
            for (int r = 0; r < n; ++r) v[r] -= dot * Q[r][i];
        }
        double nrm = 0.0;
        for (int r = 0; r < n; ++r) nrm += v[r] * v[r];
        nrm = std::sqrt(nrm);
        if (nrm < 1e-11) return false;
        R[j][j] = nrm;
        double inv = 1.0 / nrm;
        for (int r = 0; r < n; ++r) Q[r][j] = v[r] * inv;
    }
    return true;
}

// Fast soft L_inf estimate on LLL-reduced basis (columns, pairs, triples)
struct FastEval {
    bool invertible = false;
    int64_t det_abs = 0;
    double lam_fast = 0.0;
    MatD A_red;
};

static FastEval eval_B_fast(const MatI& B_int, const double L_vec[MAXN]) {
    FastEval out;
    int n = B_int.n;
    MatD Bf, Binv;
    Bf.n = n;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) Bf.a[i][j] = static_cast<double>(B_int.a[i][j]);
    double det = 0.0;
    if (!inv_and_det(Bf, Binv, det)) return out;
    double det_abs_d = std::fabs(det);
    if (det_abs_d < 0.5) return out;
    out.invertible = true;
    out.det_abs = static_cast<int64_t>(std::llround(det_abs_d));

    MatD A;
    A.n = n;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) A.a[i][j] = L_vec[i] * Binv.a[i][j];
    lll_reduce_cols(A, nullptr, 0.99);
    out.A_red = A;

    double best = 1e9;
    for (int j = 0; j < n; ++j) {
        double m = 0.0;
        for (int i = 0; i < n; ++i) m = std::max(m, std::fabs(A.a[i][j]));
        if (m < best) best = m;
    }
    for (int j1 = 0; j1 < n; ++j1) {
        for (int j2 = j1 + 1; j2 < n; ++j2) {
            double mp = 0.0, mm = 0.0;
            for (int i = 0; i < n; ++i) {
                mp = std::max(mp, std::fabs(A.a[i][j1] + A.a[i][j2]));
                mm = std::max(mm, std::fabs(A.a[i][j1] - A.a[i][j2]));
            }
            best = std::min(best, std::min(mp, mm));
        }
    }
    if (n <= 8) {
        for (int j1 = 0; j1 < n; ++j1)
            for (int j2 = j1 + 1; j2 < n; ++j2)
                for (int j3 = j2 + 1; j3 < n; ++j3)
                    for (int s2 : {-1, 1})
                        for (int s3 : {-1, 1}) {
                            double m = 0.0;
                            for (int i = 0; i < n; ++i)
                                m = std::max(m, std::fabs(A.a[i][j1] + s2 * A.a[i][j2] + s3 * A.a[i][j3]));
                            if (m < best) best = m;
                        }
    }
    out.lam_fast = best;
    return out;
}

struct CheckResult {
    bool valid = false;
    int64_t det_abs = 0;
    double min_linf = 0.0;
    bool aborted = false;
};

static CheckResult certify_exact_fp(const FastEval& fe, const double L_vec[MAXN], int node_cap = 300000) {
    CheckResult res;
    if (!fe.invertible) return res;
    int n = fe.A_red.n;
    double vol_cap = 1.0;
    for (int i = 0; i < n; ++i) vol_cap *= L_vec[i];
    if (static_cast<double>(fe.det_abs) > vol_cap + 0.5) return res;
    res.det_abs = fe.det_abs;
    const double tol = 1e-7;
    if (fe.lam_fast < 1.0 - tol) {
        res.min_linf = fe.lam_fast;
        return res;
    }

    double R[MAXN][MAXN];
    if (!compute_R(fe.A_red, R)) return res;
    double R_bound_sq = static_cast<double>(n) * (1.0 + 1e-5);
    int w[MAXN]{};
    bool found_viol = false, aborted = false;
    double best_linf = fe.lam_fast;
    int nodes = 0;

    auto dfs = [&](auto&& self, int lvl, double rem_sq, bool all_zero_above) -> void {
        if (found_viol || aborted) return;
        if (++nodes > node_cap) { aborted = true; return; }
        if (lvl < 0) {
            if (all_zero_above) return;
            double m = 0.0;
            for (int i = 0; i < n; ++i) {
                double s = 0.0;
                for (int j = 0; j < n; ++j) if (w[j]) s += fe.A_red.a[i][j] * w[j];
                double av = std::fabs(s);
                if (av > m) m = av;
                if (m >= 1.0 - tol && m >= best_linf) break;
            }
            if (m < best_linf) best_linf = m;
            if (m < 1.0 - tol) found_viol = true;
            return;
        }
        double off = 0.0;
        for (int j = lvl + 1; j < n; ++j) off += R[lvl][j] * w[j];
        double rii = R[lvl][lvl];
        double rad = std::sqrt(std::max(0.0, rem_sq)) / rii;
        double ctr = -off / rii;
        int lo = static_cast<int>(std::ceil(ctr - rad - 1e-9));
        int hi = static_cast<int>(std::floor(ctr + rad + 1e-9));
        if (all_zero_above && lo < 0) lo = 0;
        int c0 = std::max(lo, std::min(hi, static_cast<int>(std::llround(ctr))));
        for (int step = 0; step <= (hi - lo) + 1; ++step) {
            int cands[2], nc = 0;
            if (step == 0) cands[nc++] = c0;
            else {
                if (c0 + step <= hi) cands[nc++] = c0 + step;
                if (c0 - step >= lo) cands[nc++] = c0 - step;
            }
            if (nc == 0) break;
            for (int ci = 0; ci < nc; ++ci) {
                int val = cands[ci];
                double diff = rii * val + off;
                double nrem = rem_sq - diff * diff;
                if (nrem >= -1e-9) {
                    w[lvl] = val;
                    self(self, lvl - 1, std::max(0.0, nrem), all_zero_above && (val == 0));
                    if (found_viol || aborted) return;
                }
            }
        }
        w[lvl] = 0;
    };

    dfs(dfs, n - 1, R_bound_sq, true);
    res.aborted = aborted;
    res.min_linf = best_linf;
    res.valid = (!found_viol && !aborted);
    return res;
}

static MatI lll_reduce_rows_int(const MatI& B) {
    MatD Bt;
    Bt.n = B.n;
    for (int i = 0; i < B.n; ++i)
        for (int j = 0; j < B.n; ++j) Bt.a[i][j] = static_cast<double>(B.a[j][i]);
    MatI U;
    lll_reduce_cols(Bt, &U, 0.99);
    MatI out;
    out.n = B.n;
    for (int i = 0; i < B.n; ++i)
        for (int j = 0; j < B.n; ++j) {
            int64_t s = 0;
            for (int k = 0; k < B.n; ++k) s += U.a[k][i] * B.a[k][j];
            out.a[i][j] = s;
        }
    return out;
}

static std::string mat_to_json(const MatI& B) {
    std::ostringstream oss;
    oss << "[";
    for (int i = 0; i < B.n; ++i) {
        if (i) oss << ",";
        oss << "[";
        for (int j = 0; j < B.n; ++j) {
            if (j) oss << ",";
            oss << B.a[i][j];
        }
        oss << "]";
    }
    oss << "]";
    return oss.str();
}

struct SearchOutcome {
    std::string label;
    int dim = 0;
    int64_t best_D = 0;
    double best_rate = 0.0;
    double min_linf = 0.0;
    MatI best_B;
    double elapsed = 0.0;
};

// =============================================================================
// CAMPAIGN A: SOFT-TUNNELING GROWING-RANK CYCLOTOMIC MODULES M_r(O_K)
// =============================================================================

struct RingSpec {
    std::string name;
    std::vector<int> poly;
    int rank_r;
    int restarts;
    int steps;
};

static MatI build_ring_mat(const std::vector<std::vector<std::vector<int>>>& blocks,
                           const std::vector<MatI>& pows, int r, int dK) {
    MatI B;
    B.n = r * dK;
    for (int a = 0; a < r; ++a)
        for (int b = 0; b < r; ++b)
            for (int i = 0; i < dK; ++i)
                for (int j = 0; j < dK; ++j) {
                    int64_t val = 0;
                    for (int k = 0; k < dK; ++k)
                        if (blocks[a][b][k] != 0) val += blocks[a][b][k] * pows[k].a[i][j];
                    B.a[a * dK + i][b * dK + j] = val;
                }
    return B;
}

static SearchOutcome run_cyclotomic_tunnel(const RingSpec& spec, uint64_t seed_base) {
    double t0 = omp_get_wtime();
    int dK = static_cast<int>(spec.poly.size());
    int r = spec.rank_r;
    int N = r * dK;
    double L_vec[MAXN];
    for (int i = 0; i < N; ++i) L_vec[i] = 3.5;

    MatI C; C.n = dK;
    for (int i = 0; i < dK - 1; ++i) C.a[i + 1][i] = 1;
    for (int i = 0; i < dK; ++i) C.a[i][dK - 1] = -spec.poly[i];
    std::vector<MatI> pows(dK);
    pows[0].n = dK;
    for (int i = 0; i < dK; ++i) pows[0].a[i][i] = 1;
    for (int k = 1; k < dK; ++k) {
        pows[k].n = dK;
        for (int i = 0; i < dK; ++i)
            for (int j = 0; j < dK; ++j) {
                int64_t s = 0;
                for (int m = 0; m < dK; ++m) s += pows[k - 1].a[i][m] * C.a[m][j];
                pows[k].a[i][j] = s;
            }
    }

    std::vector<std::vector<std::vector<int>>> init_b(r, std::vector<std::vector<int>>(r, std::vector<int>(dK, 0)));
    for (int a = 0; a < r; ++a) {
        init_b[a][a][0] = 3;
        if (spec.name == "Z[i]") init_b[a][a][1] = 1;
    }
    std::vector<std::vector<std::vector<std::vector<int>>>> seed_pool;
    seed_pool.push_back(init_b);
    if (spec.name == "Z[i]" && r >= 3) {
        // Seed with our verified M_3(Z[i]) D=1,082 champion in the top-left 3x3 block!
        auto bi3 = init_b;
        bi3[0][0] = {-1, 0}; bi3[0][1] = {-3, 0}; bi3[0][2] = {0, 0};
        bi3[1][0] = {2, -1}; bi3[1][1] = {-4, -3}; bi3[1][2] = {0, -1};
        bi3[2][0] = {2, 1};  bi3[2][1] = {5, 4};   bi3[2][2] = {3, 1};
        seed_pool.push_back(bi3);
    }
    if (spec.name == "Z[zeta_8]" && r >= 2) {
        auto bz8 = init_b;
        bz8[0][0] = {4, -1, -1, -1}; bz8[0][1] = {-2, 0, 0, 0};
        bz8[1][0] = {3, 0, 0, 0};    bz8[1][1] = {1, 0, 0, 0};
        seed_pool.push_back(bz8);
    }

    MatI global_best_B = build_ring_mat(seed_pool.back(), pows, r, dK);
    auto init_fe = eval_B_fast(global_best_B, L_vec);
    auto init_chk = certify_exact_fp(init_fe, L_vec, 600000);
    int64_t global_best_D = init_chk.valid ? init_chk.det_abs : 1;
    double global_best_linf = init_chk.min_linf;

    int node_cap = (N <= 8) ? 250000 : 120000;
    double log_vol_cap = N * std::log(3.5);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed_base + 1000003ULL * static_cast<uint64_t>(tid + 1));
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        int64_t local_best_D = global_best_D;
        MatI local_best_B = global_best_B;
        double local_best_linf = global_best_linf;
        auto local_best_blocks = seed_pool.back();

        auto score_of = [&](const FastEval& fe, double pen) -> double {
            if (!fe.invertible || fe.det_abs < 1) return -1e9;
            double ld = std::log(static_cast<double>(fe.det_abs));
            if (ld > log_vol_cap + 0.15) return -1e9;
            double def = std::max(0.0, 1.0 - fe.lam_fast);
            return ld - pen * (def * def + 0.12 * def);
        };

        #pragma omp for schedule(dynamic, 1)
        for (int rst = 0; rst < spec.restarts; ++rst) {
            auto cur = (rst % 3 == 0) ? local_best_blocks : seed_pool[rst % seed_pool.size()];
            // Random initial kick for diversity
            if (rst % 3 == 2) {
                for (int k = 0; k < 4; ++k) {
                    int a = rng() % r, b = rng() % r, c = rng() % dK;
                    cur[a][b][c] += (rng() & 1) ? 1 : -1;
                }
            }
            MatI cur_B = build_ring_mat(cur, pows, r, dK);
            auto cur_fe = eval_B_fast(cur_B, L_vec);
            double cur_sc = score_of(cur_fe, 40.0);

            for (int st = 0; st < spec.steps; ++st) {
                double frac = static_cast<double>(st) / spec.steps;
                double pen = 6.0 + 300.0 * frac * frac;   // Deep soft-tunneling -> stiff feasible landing!
                double T = 0.28 * std::pow(0.004, frac);

                auto cand = cur;
                double mv = u01(rng);
                if (mv < 0.55) {
                    int a = rng() % r, b = rng() % r, k = rng() % dK;
                    cand[a][b][k] += (rng() & 1) ? 1 : -1;
                } else if (mv < 0.85) {
                    for (int t = 0; t < 2; ++t) {
                        int a = rng() % r, b = rng() % r, k = rng() % dK;
                        cand[a][b][k] += (rng() & 1) ? 1 : -1;
                    }
                } else if (r >= 2) {
                    int a = rng() % r, b = (a + 1 + (rng() % (r - 1))) % r;
                    int sgn = (rng() & 1) ? 1 : -1;
                    for (int c = 0; c < r; ++c)
                        for (int k = 0; k < dK; ++k) cand[a][c][k] += sgn * cand[b][c][k];
                    int a2 = rng() % r, b2 = rng() % r, k2 = rng() % dK;
                    cand[a2][b2][k2] += (rng() & 1) ? 1 : -1;
                } else {
                    int k1 = rng() % dK;
                    cand[0][0][k1] += (rng() & 1) ? 2 : -2;
                }

                bool ok_bnd = true;
                for (int a = 0; a < r && ok_bnd; ++a)
                    for (int b = 0; b < r && ok_bnd; ++b)
                        for (int k = 0; k < dK; ++k)
                            if (std::abs(cand[a][b][k]) > 7) { ok_bnd = false; break; }
                if (!ok_bnd) continue;

                MatI cand_B = build_ring_mat(cand, pows, r, dK);
                auto fe = eval_B_fast(cand_B, L_vec);
                if (!fe.invertible || fe.lam_fast < 0.72) continue;

                double sc_cur_now = score_of(cur_fe, pen);
                double sc_cand = score_of(fe, pen);
                if (sc_cand >= sc_cur_now || u01(rng) < std::exp((sc_cand - sc_cur_now) / T)) {
                    cur = cand;
                    cur_fe = fe;
                    cur_sc = sc_cand;
                    (void)cur_sc;
                    // Whenever fast check is feasible AND strictly improves best_D, certify with EXACT FP!
                    if (fe.lam_fast >= 1.0 - 1e-7 && fe.det_abs > local_best_D) {
                        auto chk = certify_exact_fp(fe, L_vec, node_cap);
                        if (chk.valid && chk.det_abs > local_best_D) {
                            auto hi = certify_exact_fp(fe, L_vec, 1500000);
                            if (hi.valid) {
                                local_best_D = hi.det_abs;
                                local_best_B = cand_B;
                                local_best_linf = hi.min_linf;
                                local_best_blocks = cand;
                            }
                        }
                    }
                }
            }
        }

        #pragma omp critical
        {
            if (local_best_D > global_best_D) {
                global_best_D = local_best_D;
                global_best_B = local_best_B;
                global_best_linf = local_best_linf;
            }
        }
    }

    SearchOutcome out;
    out.label = "M_" + std::to_string(r) + "(" + spec.name + ")_N" + std::to_string(N);
    out.dim = N;
    out.best_D = global_best_D;
    out.best_rate = std::pow(static_cast<double>(global_best_D), 1.0 / static_cast<double>(N));
    out.min_linf = global_best_linf;
    out.best_B = global_best_B;
    out.elapsed = omp_get_wtime() - t0;
    return out;
}

// =============================================================================
// CAMPAIGN B & C: SOFT-TUNNELING GENERAL INTEGER PARALLELOTOPES
// =============================================================================

static SearchOutcome run_general_tunnel(const std::string& label, int n,
                                        const double L_vec[MAXN],
                                        const std::vector<MatI>& seeds,
                                        int restarts, int steps, uint64_t seed_base) {
    double t0 = omp_get_wtime();
    int64_t global_best_D = 0;
    MatI global_best_B = seeds[0];
    double global_best_linf = 0.0;
    for (const auto& sB : seeds) {
        auto fe = eval_B_fast(sB, L_vec);
        auto chk = certify_exact_fp(fe, L_vec, 1000000);
        if (chk.valid && chk.det_abs > global_best_D) {
            global_best_D = chk.det_abs;
            global_best_B = sB;
            global_best_linf = chk.min_linf;
        }
    }

    int node_cap = (n <= 6) ? 300000 : ((n <= 8) ? 180000 : 100000);
    double log_vol_cap = 0.0;
    for (int i = 0; i < n; ++i) log_vol_cap += std::log(L_vec[i]);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed_base + 2000003ULL * static_cast<uint64_t>(tid + 1));
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        int64_t local_best_D = global_best_D;
        MatI local_best_B = global_best_B;
        double local_best_linf = global_best_linf;

        auto score_of = [&](const FastEval& fe, double pen) -> double {
            if (!fe.invertible || fe.det_abs < 1) return -1e9;
            double ld = std::log(static_cast<double>(fe.det_abs));
            if (ld > log_vol_cap + 0.12) return -1e9;
            double def = std::max(0.0, 1.0 - fe.lam_fast);
            return ld - pen * (def * def + 0.12 * def);
        };

        #pragma omp for schedule(dynamic, 1)
        for (int rst = 0; rst < restarts; ++rst) {
            MatI cur = (rst % 3 == 0) ? local_best_B : seeds[rst % seeds.size()];
            // Diversity: either random left unimodular row shears OR skew-perturbed 3*I_n!
            if (rst % 4 == 3) {
                cur.n = n;
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j)
                        cur.a[i][j] = (i == j) ? 3 : ((rng() % 3 == 0) ? ((rng() & 1) ? 1 : -1) : 0);
            } else {
                int n_sh = rng() % 6;
                for (int s = 0; s < n_sh; ++s) {
                    int i = rng() % n, j = (i + 1 + (rng() % (n - 1))) % n;
                    int sgn = (rng() & 1) ? 1 : -1;
                    MatI tmp = cur;
                    int64_t mx = 0;
                    for (int c = 0; c < n; ++c) {
                        tmp.a[i][c] += sgn * tmp.a[j][c];
                        mx = std::max(mx, std::abs(tmp.a[i][c]));
                    }
                    if (mx <= 8) cur = tmp;
                }
            }
            auto cur_fe = eval_B_fast(cur, L_vec);

            for (int st = 0; st < steps; ++st) {
                double frac = static_cast<double>(st) / steps;
                double pen = 6.0 + 320.0 * frac * frac;
                double T = 0.28 * std::pow(0.004, frac);

                MatI cand = cur;
                double mv = u01(rng);
                if (mv < 0.55) {
                    int i = rng() % n, j = rng() % n;
                    cand.a[i][j] += (rng() & 1) ? 1 : -1;
                } else if (mv < 0.82) {
                    for (int t = 0; t < 2; ++t) {
                        int i = rng() % n, j = rng() % n;
                        cand.a[i][j] += (rng() & 1) ? 1 : -1;
                    }
                } else if (mv < 0.92) {
                    int i = rng() % n, j = (i + 1 + (rng() % (n - 1))) % n;
                    int sgn = (rng() & 1) ? 1 : -1;
                    for (int c = 0; c < n; ++c) cand.a[i][c] += sgn * cand.a[j][c];
                    int r1 = rng() % n, c1 = rng() % n;
                    cand.a[r1][c1] += (rng() & 1) ? 1 : -1;
                } else {
                    cand = lll_reduce_rows_int(cur);
                    int r1 = rng() % n, c1 = rng() % n;
                    cand.a[r1][c1] += (rng() & 1) ? 1 : -1;
                }

                int64_t mx = 0;
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j) mx = std::max(mx, std::abs(cand.a[i][j]));
                if (mx > 9) continue;

                auto fe = eval_B_fast(cand, L_vec);
                if (!fe.invertible || fe.lam_fast < 0.72) continue;

                double sc_cur = score_of(cur_fe, pen);
                double sc_cand = score_of(fe, pen);
                if (sc_cand >= sc_cur || u01(rng) < std::exp((sc_cand - sc_cur) / T)) {
                    cur = cand;
                    cur_fe = fe;
                    if (fe.lam_fast >= 1.0 - 1e-7 && fe.det_abs > local_best_D) {
                        auto chk = certify_exact_fp(fe, L_vec, node_cap);
                        if (chk.valid && chk.det_abs > local_best_D) {
                            auto hi = certify_exact_fp(fe, L_vec, 1500000);
                            if (hi.valid) {
                                local_best_D = hi.det_abs;
                                local_best_B = lll_reduce_rows_int(cand);
                                local_best_linf = hi.min_linf;
                            }
                        }
                    }
                }
            }
        }

        #pragma omp critical
        {
            if (local_best_D > global_best_D) {
                global_best_D = local_best_D;
                global_best_B = local_best_B;
                global_best_linf = local_best_linf;
            }
        }
    }

    SearchOutcome out;
    out.label = label;
    out.dim = n;
    out.best_D = global_best_D;
    out.best_rate = std::pow(static_cast<double>(global_best_D), 1.0 / static_cast<double>(n));
    out.min_linf = global_best_linf;
    out.best_B = global_best_B;
    out.elapsed = omp_get_wtime() - t0;
    return out;
}

static MatI block_diag(const MatI& A, const MatI& B) {
    MatI M; M.n = A.n + B.n;
    for (int i = 0; i < A.n; ++i)
        for (int j = 0; j < A.n; ++j) M.a[i][j] = A.a[i][j];
    for (int i = 0; i < B.n; ++i)
        for (int j = 0; j < B.n; ++j) M.a[A.n + i][A.n + j] = B.a[i][j];
    return M;
}

static MatI make_mat(int n, const std::vector<std::vector<int64_t>>& rows) {
    MatI M; M.n = n;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) M.a[i][j] = rows[i][j];
    return M;
}

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1]
        : "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_3_parallelotope_cpp_out.json";

    std::vector<SearchOutcome> all_outcomes;

    MatI B3 = make_mat(1, {{3}});
    MatI B2 = make_mat(1, {{2}});
    MatI B10 = make_mat(2, {{3, -1}, {1, 3}});
    MatI B31 = make_mat(3, {{3, 0, -1}, {-1, 3, 0}, {0, 4, 3}});
    MatI B105 = make_mat(4, {{3, 0, 1, 0}, {0, 3, 0, 1}, {-1, -1, 3, -2}, {-1, -1, 0, 3}});
    MatI B343;
    {
        bool found = false;
        double L5[MAXN] = {3.5, 3.5, 3.5, 3.5, 3.5};
        for (int p00 = 1; p00 <= 3 && !found; ++p00)
            for (int p01 = 1; p01 <= 3 && !found; ++p01)
                for (int p02 = 1; p02 <= 3 && !found; ++p02)
                    for (int p10 = 0; p10 < 7 && !found; ++p10)
                        for (int p11 = 0; p11 < 7 && !found; ++p11)
                            for (int p12 = 0; p12 < 7 && !found; ++p12) {
                                MatI B = make_mat(5, {
                                    {1, 0, p00, p01, p02}, {0, 1, p10, p11, p12},
                                    {0, 0, 7, 0, 0}, {0, 0, 0, 7, 0}, {0, 0, 0, 0, 7},
                                });
                                B = lll_reduce_rows_int(B);
                                auto chk = certify_exact_fp(eval_B_fast(B, L5), L5, 50000);
                                if (chk.valid && chk.det_abs == 343) { B343 = B; found = true; }
                            }
    }
    MatI B1050 = make_mat(6, {
        {3, 1, 0, 0, 0, 0}, {-1, 3, -1, -2, 1, 0}, {0, 0, 3, 1, 0, 0},
        {0, 0, -1, 3, 0, 0}, {4, 1, 0, 2, 3, 1}, {-2, 0, -2, 2, -1, 3},
    });

    MatI B1082 = make_mat(6, {
        {-1, 0, -3, 0, 0, 0}, {0, -1, 0, -3, 0, 0}, {2, 1, -4, 3, 0, 1},
        {-1, 2, -3, -4, -1, 0}, {2, -1, 5, -4, 3, -1}, {1, 2, 4, 5, 1, 3},
    });

    std::cout << "=== [Campaign A] Deep Soft-Tunneling Growing-Rank Cyclotomic Modules M_r(O_K) ===\n" << std::flush;
    std::vector<RingSpec> ring_specs = {
        {"Z[i]",       {1, 0},                   3, 96, 25000},  // N=6 (4-for-1, target >1082 -> 1109+!)
        {"Z[i]",       {1, 0},                   4, 80, 18000},  // N=8 (4-for-1, target >11025!)
        {"Z[i]",       {1, 0},                   5, 48, 10000},  // N=10 (4-for-1, target >117649!)
        {"Z[zeta_8]",  {1, 0, 0, 0},             2, 96, 25000},  // N=8 (8-for-1, target >10601!)
        {"Z[zeta_12]", {1, 0, -1, 0},            2, 64, 15000},  // N=8
        {"Z[zeta_7]+", {-1, -2, 1},              2, 64, 15000},  // N=6
        {"Z[zeta_7]+", {-1, -2, 1},              3, 36,  8000},  // N=9
        {"Z[zeta_16]", {1, 0, 0, 0, 0, 0, 0, 0}, 1, 64, 12000},  // N=8 (16-for-1)
    };
    uint64_t sb = 57000;
    for (const auto& sp : ring_specs) {
        auto r = run_cyclotomic_tunnel(sp, sb += 997);
        all_outcomes.push_back(r);
        std::cout << "  " << std::left << std::setw(26) << r.label
                  << " D=" << std::right << std::setw(8) << r.best_D
                  << " rate=" << std::fixed << std::setprecision(6) << r.best_rate
                  << " linf=" << r.min_linf << " [" << std::setprecision(1) << r.elapsed << "s]\n" << std::flush;
    }

    std::cout << "\n=== [Campaign B] Deep Soft-Tunneling General Non-P0 Integer Parallelotopes (d = 3..10) ===\n" << std::flush;
    double L35[MAXN];
    for (int i = 0; i < MAXN; ++i) L35[i] = 3.5;

    struct GenTask { std::string label; int d; std::vector<MatI> seeds; int rst; int steps; };
    std::vector<GenTask> gen_tasks = {
        {"General_C7_d3",  3, {B31, block_diag(B10, B3)}, 64, 15000},
        {"General_C7_d4",  4, {B105, block_diag(B10, B10)}, 64, 15000},
        {"General_C7_d5",  5, {B343, block_diag(B105, B3), block_diag(B10, B31)}, 96, 25000},
        {"General_C7_d6",  6, {B1082, B1050, block_diag(B343, B3)}, 96, 22000},
        {"General_C7_d7",  7, {block_diag(B343, B10), block_diag(B1082, B3), block_diag(B105, B31)}, 64, 15000},
        {"General_C7_d8",  8, {block_diag(B105, B105), block_diag(B1082, B10), block_diag(B343, B31)}, 48, 10000},
        {"General_C7_d9",  9, {block_diag(B343, B105), block_diag(B1082, B31)}, 32, 7000},
        {"General_C7_d10", 10, {block_diag(B343, B343)}, 24, 5000},
    };
    for (const auto& t : gen_tasks) {
        auto r = run_general_tunnel(t.label, t.d, L35, t.seeds, t.rst, t.steps, sb += 997);
        all_outcomes.push_back(r);
        std::cout << "  " << std::left << std::setw(26) << r.label
                  << " D=" << std::right << std::setw(8) << r.best_D
                  << " rate=" << std::fixed << std::setprecision(6) << r.best_rate
                  << " linf=" << r.min_linf << " [" << std::setprecision(1) << r.elapsed << "s]\n" << std::flush;
    }

    std::cout << "\n=== [Campaign C] Deep Soft-Tunneling Catalytic Mixed-Period Parallelotopes ===\n" << std::flush;
    struct CatTask { std::string label; int d; std::vector<double> L; std::vector<MatI> seeds; int rst; int steps; };
    std::vector<CatTask> cat_tasks = {
        {"Cat_C7^2_x_C5",  3, {3.5, 3.5, 2.5},               {block_diag(B10, B2)}, 64, 12000},
        {"Cat_C7^3_x_C5",  4, {3.5, 3.5, 3.5, 2.5},          {block_diag(B31, B2)}, 64, 15000},
        {"Cat_C7^4_x_C5",  5, {3.5, 3.5, 3.5, 3.5, 2.5},     {block_diag(B105, B2)}, 64, 15000},
        {"Cat_C7^5_x_C5",  6, {3.5, 3.5, 3.5, 3.5, 3.5, 2.5},{block_diag(B343, B2)}, 48, 12000},
        {"Cat_C7^2_x_C7c", 3, {3.5, 3.5, 7.0 / 3.0},         {block_diag(B10, B2)}, 64, 12000},
        {"Cat_C7^3_x_C7c", 4, {3.5, 3.5, 3.5, 7.0 / 3.0},    {block_diag(B31, B2)}, 64, 15000},
    };
    for (const auto& t : cat_tasks) {
        double Lv[MAXN]{};
        for (int i = 0; i < t.d; ++i) Lv[i] = t.L[i];
        auto r = run_general_tunnel(t.label, t.d, Lv, t.seeds, t.rst, t.steps, sb += 997);
        all_outcomes.push_back(r);
        std::cout << "  " << std::left << std::setw(26) << r.label
                  << " D=" << std::right << std::setw(8) << r.best_D
                  << " linf=" << std::fixed << std::setprecision(6) << r.min_linf
                  << " [" << std::setprecision(1) << r.elapsed << "s]\n" << std::flush;
    }

    std::ofstream ofs(out_path);
    ofs << "{\n  \"outcomes\": [\n";
    for (size_t idx = 0; idx < all_outcomes.size(); ++idx) {
        const auto& o = all_outcomes[idx];
        ofs << "    {\n"
            << "      \"label\": \"" << o.label << "\",\n"
            << "      \"dim\": " << o.dim << ",\n"
            << "      \"best_D\": " << o.best_D << ",\n"
            << "      \"best_rate\": " << std::fixed << std::setprecision(10) << o.best_rate << ",\n"
            << "      \"min_linf_cpp\": " << std::setprecision(10) << o.min_linf << ",\n"
            << "      \"elapsed_sec\": " << std::setprecision(3) << o.elapsed << ",\n"
            << "      \"best_B\": " << mat_to_json(o.best_B) << "\n"
            << "    }" << (idx + 1 < all_outcomes.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    ofs.close();
    std::cout << "\nSaved v2 soft-tunneling output to " << out_path << "\n";
    return 0;
}
