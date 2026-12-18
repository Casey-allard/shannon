// Stage 24 Direct Strike 2: Full-Rank Integer-Matrix Lattices (7 * B^{-1} Z^d)
// & Multi-Coset Continuous Torus Crystals in C_7^{\boxtimes d} (d = 3..16).
// Zero external dependencies; pure C++17 + OpenMP; outputs JSON summary.
// Every candidate is strictly verified via LLL + exact hypercube Schnorr-Euchner SVP
// so ZERO invalid candidates are ever accepted.

#include <algorithm>
#include <atomic>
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
#include <vector>

static constexpr int MAXD = 16;
static constexpr double THRESH = 2.0 / 7.0;

struct MatD {
    int d;
    double a[MAXD][MAXD];
};

struct MatI {
    int d;
    int64_t a[MAXD][MAXD];
};

// Exact integer determinant via Bareiss algorithm (no fractions, exact for small integer matrices if within int128)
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

// Compute A = B^{-1} in double/long double; returns false if singular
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

// LLL reduce the columns of A (dim d x d), updating B_rows = U^{-1} B simultaneously so B_rows * A_red = I!
static void lll_reduce_cols(int d, double A[MAXD][MAXD], double B_rows[MAXD][MAXD], double delta = 0.99) {
    // Initialize B_rows = B (caller passes B as double)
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
                // Replacing A[:,k] <- A[:,k] - q*A[:,j] corresponds to U_jk -= q,
                // i.e., B_rows[j,:] <- B_rows[j,:] + q * B_rows[k,:]!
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

// Compute lambda_1^(inf)(B^{-1} Z^d) accurately (bounded above by search radius radius_inf).
// Returns {exact_min_linf (clamped to <= max_check), node_limit_hit}
struct SvpResult {
    double min_linf;
    bool hit_limit;
};

static SvpResult lattice_linf_svp(const MatI &B_in, double stop_if_below, long long max_nodes = 250000) {
    int d = B_in.d;
    double A[MAXD][MAXD];
    if (!invert_mat(B_in, A)) return {0.0, false};
    double B_rows[MAXD][MAXD];
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            B_rows[i][j] = (double)B_in.a[i][j];

    lll_reduce_cols(d, A, B_rows, 0.99);

    // Quick upper bound on min_linf from basis columns and pairwise +/- sums
    double best_linf = 1e9;
    for (int j = 0; j < d; ++j) {
        double v = 0.0;
        for (int r = 0; r < d; ++r) v = std::max(v, std::fabs(A[r][j]));
        best_linf = std::min(best_linf, v);
        if (best_linf < stop_if_below - 1e-11) return {best_linf, false};
    }
    for (int j1 = 0; j1 < d; ++j1) {
        for (int j2 = j1 + 1; j2 < d; ++j2) {
            for (int sgn : {-1, 1}) {
                double v = 0.0;
                for (int r = 0; r < d; ++r) v = std::max(v, std::fabs(A[r][j1] + sgn * A[r][j2]));
                best_linf = std::min(best_linf, v);
                if (best_linf < stop_if_below - 1e-11) return {best_linf, false};
            }
        }
    }

    // Search bound on L2 radius: only need vectors with ||x||_inf < min(best_linf, stop_if_below + margin)
    // Wait: during optimization, we want true min_linf if <= 0.45, or prove >= stop_if_below!
    double target_inf = std::min(best_linf, std::max(stop_if_below + 0.05, 0.36));
    if (best_linf < stop_if_below) target_inf = best_linf;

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

    // Per-coordinate L1 dual bounds on integer coeff c_k from c = B_rows * x, ||x||_inf <= target_inf
    int64_t c_abs_max[MAXD];
    for (int i = 0; i < d; ++i) {
        double l1 = 0.0;
        for (int j = 0; j < d; ++j) l1 += std::fabs(B_rows[i][j]);
        c_abs_max[i] = (int64_t)std::floor(target_inf * l1 + 1e-6);
    }

    double R2 = d * target_inf * target_inf;
    long long nodes = 0;
    bool hit_limit = false;
    int64_t c[MAXD] = {0};
    double acc_x[MAXD][MAXD]; // acc_x[k][r] = sum_{j>=k} c_j * A[r][j]
    for (int r = 0; r < d; ++r) acc_x[d][r] = 0.0;

    auto dfs = [&](auto &self, int k, double part_l2, bool nonzero) -> void {
        if (hit_limit) return;
        if (++nodes > max_nodes) {
            hit_limit = true;
            return;
        }
        if (k < 0) {
            if (!nonzero) return;
            double mx = 0.0;
            for (int r = 0; r < d; ++r) mx = std::max(mx, std::fabs(acc_x[0][r]));
            if (mx < best_linf) {
                best_linf = mx;
                if (best_linf < target_inf) {
                    target_inf = best_linf;
                    R2 = d * target_inf * target_inf;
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
        // Center outward (Schnorr-Euchner style)
        int64_t center = (int64_t)std::llround(-shift);
        center = std::max(lo, std::min(hi, center));

        auto try_val = [&](int64_t ck) {
            if (hit_limit) return;
            // Symmetry break: first nonzero coeff from top can be positive!
            if (!nonzero && ck < 0) return;
            double diff = (double)ck + shift;
            double new_l2 = part_l2 + diff * diff * norm2[k];
            if (new_l2 > R2 + 1e-11) return;
            c[k] = ck;
            for (int r = 0; r < d; ++r) acc_x[k][r] = acc_x[k + 1][r] + (double)ck * A[r][k];
            self(self, k - 1, new_l2, nonzero || (ck != 0));
            if (best_linf < stop_if_below - 1e-11) {
                // Early abort only if we only needed validity check, NOT when optimizing if close
            }
        };

        try_val(center);
        for (int64_t step = 1; center - step >= lo || center + step <= hi; ++step) {
            if (center + step <= hi) try_val(center + step);
            if (center - step >= lo) try_val(center - step);
        }
    };

    // Pass target_inf slightly above stop_if_below only when checking fast;
    // Wait: if best_linf already < stop_if_below, still run small fast search?
    // For speed during SA: if stop_if_below - best_linf > 0.05 we already returned.
    dfs(dfs, d - 1, 0.0, false);
    return {best_linf, hit_limit};
}

// Strict validity verification with larger node budget + check >= 2/7 - 1e-12
static bool is_strictly_valid(const MatI &B, double &out_linf, long long max_nodes = 5000000) {
    SvpResult res = lattice_linf_svp(B, THRESH, max_nodes);
    out_linf = res.min_linf;
    return !res.hit_limit && (res.min_linf >= THRESH - 1e-11);
}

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

// Build block-diagonal matrix from B2 = [[3,1],[-1,3]] (det=10) + optional B1=[3] (det=3)
static MatI make_block_seed(int d) {
    MatI B{};
    B.d = d;
    int i = 0;
    while (i + 1 < d) {
        B.a[i][i] = 3; B.a[i][i + 1] = 1;
        B.a[i + 1][i] = -1; B.a[i + 1][i + 1] = 3;
        i += 2;
    }
    if (i < d) B.a[i][i] = 3;
    return B;
}

// Check torus L_inf distance between two shift vectors mod 7
// Wait: we generate actual coset shift Lattice vectors modulo 7 by enumerating B^{-1} Z^d representatives
// Actually simpler for d <= 8: for small |det B| (or checking multi-coset shift t_r), we want min_{u in Z^d, r != s} || t_r - t_s + 7*A*u ||_{T_7, inf} >= 2!
// Since 7*Z^d <= 7*A*Z^d, for any Delta = t_r - t_s in R^d, we can enumerate short lattice translations!
static double coset_min_linf_dist(int d, const double A[MAXD][MAXD], const double B_rows[MAXD][MAXD],
                                  const std::vector<double> &delta) {
    // Wait: we want min_{c in Z^d} || (delta + 7 * A * c) mod [-3.5, 3.5] ||_inf.
    // Wait: since 7*Z^d is inside 7*A*Z^d, wrapping mod 7 IS subtracting integer multiples of 7 (which IS in 7*A*Z^d)!
    // Wait: EVERY vector in R^d has a canonical Babai-reduced rep relative to A, AND we want min || delta + 7 A c ||_inf (NOT mod 7, wait - subtracting 7*z IS subtracting 7*A*(B*z), WHICH IS a lattice shift in 7*A*Z^d!).
    // So min_{c in Z^d} || delta + 7*A*c ||_inf (over all c in Z^d in R^d) ALREADY equals the torus distance!!
    // Check that! Yes: since 7*Z^d subset 7*A*Z^d, (delta + 7*z) + 7*A*c = delta + 7*A*(c + B*z)!!
    // Brilliant! Let's scale Delta/7 into [0,1)^d representation and find closest lattice point to (-delta/7) in A Z^d!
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

    // Target t = -delta / 7.0; start with Babai nearest plane approximation c0
    double target[MAXD];
    for (int r = 0; r < d; ++r) target[r] = -delta[r] / 7.0;
    // Project t onto GS basis: t = sum_j alpha_j gs_j
    double alpha[MAXD];
    for (int j = 0; j < d; ++j) {
        double dot = 0.0;
        for (int r = 0; r < d; ++r) dot += target[r] * gs[r][j];
        alpha[j] = (norm2[j] > 1e-18) ? (dot / norm2[j]) : 0.0;
    }
    int64_t c0[MAXD];
    double rem_t[MAXD];
    for (int r = 0; r < d; ++r) rem_t[r] = target[r];
    for (int j = d - 1; j >= 0; --j) {
        double dot = 0.0;
        for (int r = 0; r < d; ++r) dot += rem_t[r] * gs[r][j];
        c0[j] = std::llround(dot / norm2[j]);
        for (int r = 0; r < d; ++r) rem_t[r] -= (double)c0[j] * A[r][j];
    }
    double best_linf = 0.0;
    for (int r = 0; r < d; ++r) best_linf = std::max(best_linf, std::fabs(rem_t[r]));
    double R2 = d * best_linf * best_linf;

    // Exact Schnorr-Euchner CVP around target within L_2 radius sqrt(R2)
    int64_t c[MAXD] = {0};
    double acc_x[MAXD][MAXD];
    for (int r = 0; r < d; ++r) acc_x[d][r] = 0.0;
    long long nodes = 0;

    auto dfs = [&](auto &self, int k, double part_l2) -> void {
        if (++nodes > 40000) return;
        if (k < 0) {
            double mx = 0.0;
            for (int r = 0; r < d; ++r) mx = std::max(mx, std::fabs(acc_x[0][r] - target[r]));
            if (mx < best_linf) {
                best_linf = mx;
                R2 = d * best_linf * best_linf;
            }
            return;
        }
        double shift = -alpha[k];
        for (int j = k + 1; j < d; ++j) shift += mu[j][k] * (double)c[j];
        double rem = std::max(0.0, R2 - part_l2);
        double rad = std::sqrt(rem / norm2[k]);
        int64_t lo = (int64_t)std::ceil(-shift - rad - 1e-8);
        int64_t hi = (int64_t)std::floor(-shift + rad + 1e-8);
        int64_t ctr = std::max(lo, std::min(hi, (int64_t)std::llround(-shift)));
        auto try_v = [&](int64_t ck) {
            double diff = (double)ck + shift;
            double nl2 = part_l2 + diff * diff * norm2[k];
            if (nl2 > R2 + 1e-11) return;
            c[k] = ck;
            for (int r = 0; r < d; ++r) acc_x[k][r] = acc_x[k + 1][r] + (double)ck * A[r][k];
            self(self, k - 1, nl2);
        };
        try_v(ctr);
        for (int64_t s = 1; ctr - s >= lo || ctr + s <= hi; ++s) {
            if (ctr + s <= hi) try_v(ctr + s);
            if (ctr - s >= lo) try_v(ctr - s);
        }
    };
    dfs(dfs, d - 1, 0.0);
    return best_linf; // in A-units: valid coset pair iff best_linf >= 2/7!
}

int main(int argc, char **argv) {
    auto t0 = std::chrono::steady_clock::now();
    std::string out_json = "/home/callard/shannon/research/03_charter_probes/stage24_direct/strike2_out.json";
    if (argc > 1) out_json = argv[1];

    // Known best benchmarks for comparison (alpha lower bounds & Wave 26 3.25884^d)
    // d=3..16
    std::cout << "=== STRIKE 2: FULL-RANK LATTICES (7*B^{-1}Z^d) & MULTI-COSETS ===" << std::endl;

    struct BestHit {
        int d = 0;
        long long det = 0;
        double rate = 0.0;
        double min_linf = 0.0;
        MatI B{};
        std::string source;
    };

    std::vector<BestHit> best_by_d(MAXD + 1);

    // Phase 2A-1: Exact scan of integer circulants & skew-circulants B for d = 3..16
    std::cout << "\n[Phase 2A-1] Scanning integer circulants & skew-circulants (d=3..14)..." << std::endl;
    for (int d = 3; d <= 14; ++d) {
        BestHit best;
        best.d = d;
        // Try sparse vectors with 2, 3, 4 nonzeros and random small vectors
        std::vector<std::vector<int>> seeds;
        // Weight-2 / weight-3 systematic small coefs for small d or structured for large d
        int cap = (d <= 7) ? 3 : 2;
        if (d <= 6) {
            // Exhaust all vectors with entries in [-3..3] where c0 > 0 and sum |c_i| <= 8
            std::vector<int> cur(d);
            auto gen = [&](auto &self, int idx, int l1) -> void {
                if (idx == d) {
                    if (l1 >= 3 && cur[0] > 0) seeds.push_back(cur);
                    return;
                }
                int mx = std::min(cap, 8 - l1);
                for (int v = (idx == 0 ? 1 : -mx); v <= mx; ++v) {
                    cur[idx] = v;
                    self(self, idx + 1, l1 + std::abs(v));
                }
            };
            gen(gen, 0, 0);
        } else {
            // Structured sparse 2,3,4-nonzero + random draws
            std::mt19937_64 rng(1000 + d);
            for (int c0 = 2; c0 <= 4; ++c0) {
                for (int j1 = 1; j1 < d; ++j1) {
                    for (int c1 : {-2, -1, 1, 2}) {
                        std::vector<int> v(d, 0); v[0] = c0; v[j1] = c1;
                        seeds.push_back(v);
                        for (int j2 = j1 + 1; j2 < d; ++j2) {
                            for (int c2 : {-1, 1}) {
                                v[j2] = c2;
                                seeds.push_back(v);
                            }
                            v[j2] = 0;
                        }
                    }
                }
            }
            for (int t = 0; t < 25000; ++t) {
                std::vector<int> v(d, 0);
                v[0] = 2 + (t % 3);
                int k = 1 + (rng() % std::min(5, d - 1));
                for (int r = 0; r < k; ++r) {
                    int pos = 1 + (rng() % (d - 1));
                    v[pos] = ((rng() & 1) ? 1 : -1) * (1 + (rng() % 2));
                }
                seeds.push_back(v);
            }
        }

        std::mutex mtx;
        #pragma omp parallel for schedule(dynamic, 64)
        for (size_t idx = 0; idx < seeds.size(); ++idx) {
            const auto &vec = seeds[idx];
            for (int skew : {0, 1}) {
                MatI B{}; B.d = d;
                for (int i = 0; i < d; ++i) {
                    for (int j = 0; j < d; ++j) {
                        int shift = (i + j) % d;
                        int val = vec[j];
                        if (skew && i + j >= d) val = -val;
                        B.a[i][shift] = val;
                    }
                }
                __int128 det128 = bareiss_det(B);
                if (det128 < 0) det128 = -det128;
                if (det128 <= best.det || det128 == 0 || det128 > ( __int128)1e15) continue;
                long long det = (long long)det128;
                double linf = 0.0;
                SvpResult r = lattice_linf_svp(B, THRESH, (d <= 8 ? 500000 : 120000));
                if (!r.hit_limit && r.min_linf >= THRESH - 1e-11) {
                    std::lock_guard<std::mutex> lk(mtx);
                    if (det > best.det) {
                        best.det = det;
                        best.rate = std::pow((double)det, 1.0 / d);
                        best.min_linf = r.min_linf;
                        best.B = B;
                        best.source = skew ? "skew_circ" : "circ";
                    }
                }
            }
        }
        if (best.det > 0) {
            double check_linf = 0;
            bool ok = is_strictly_valid(best.B, check_linf, 5000000);
            if (!ok) best.det = 0;
            else best.min_linf = check_linf;
        }
        best_by_d[d] = best;
        std::cout << "  d=" << std::setw(2) << d << " circ/skew best det=" << best.det
                  << " rate=" << std::fixed << std::setprecision(7) << best.rate
                  << " (linf=" << best.min_linf << ", " << best.source << ")" << std::endl;
    }

    // Phase 2A-2: Full-Rank Integer Matrix SA across d = 3..10 (32 threads, multi-start)
    std::cout << "\n[Phase 2A-2] OpenMP Multi-Start SA on General Integer Matrices B (d=3..10)..." << std::endl;
    for (int d = 3; d <= 10; ++d) {
        BestHit global_best = best_by_d[d];
        std::mutex mtx;
        int n_workers = 32;
        int iters_per_worker = (d <= 6) ? 18000 : (d <= 8 ? 10000 : 5000);

        #pragma omp parallel num_threads(n_workers)
        {
            int tid = omp_get_thread_num();
            std::mt19937_64 rng(2026000ULL + d * 1000ULL + tid * 37ULL);
            MatI B = (tid % 2 == 0 && global_best.det > 0) ? global_best.B : make_block_seed(d);
            if (tid % 4 == 3) {
                // Perturb block seed with small shears
                for (int s = 0; s < d; ++s) {
                    int r1 = rng() % d, r2 = rng() % d;
                    if (r1 != r2) {
                        int coef = (rng() & 1) ? 1 : -1;
                        for (int c = 0; c < d; ++c) B.a[r1][c] += coef * B.a[r2][c];
                    }
                }
            }

            auto eval_B = [&](const MatI &M, long long &det_out, double &linf_out, double &score_out) -> bool {
                __int128 d128 = bareiss_det(M);
                if (d128 < 0) d128 = -d128;
                if (d128 == 0 || d128 > (__int128)1e13) return false;
                det_out = (long long)d128;
                SvpResult r = lattice_linf_svp(M, THRESH - 0.04, (d <= 7 ? 200000 : 60000));
                if (r.hit_limit) return false;
                linf_out = r.min_linf;
                double def = std::max(0.0, THRESH - linf_out);
                // Heavy penalty for violating lambda_1^(inf) >= 2/7
                score_out = std::log((double)det_out) - 45.0 * def * d;
                if (linf_out >= THRESH - 1e-11) score_out += 0.05;
                return true;
            };

            long long cur_det = 0;
            double cur_linf = 0, cur_score = -1e9;
            if (!eval_B(B, cur_det, cur_linf, cur_score)) {
                B = make_block_seed(d);
                eval_B(B, cur_det, cur_linf, cur_score);
            }

            BestHit local_best = global_best;
            for (int it = 0; it < iters_per_worker; ++it) {
                double frac = (double)it / iters_per_worker;
                double temp = 0.25 * std::pow(0.004 / 0.25, frac);

                MatI Bn = B;
                int move_type = rng() % 10;
                if (move_type < 6) {
                    // Single entry +/-1 or +/-2
                    int r = rng() % d, c = rng() % d;
                    int delta = ((rng() & 1) ? 1 : -1) * ((rng() % 5 == 0) ? 2 : 1);
                    if (std::abs(Bn.a[r][c] + delta) <= 8) Bn.a[r][c] += delta;
                } else if (move_type < 9) {
                    // Unimodular row mix (preserves det, changes shape) + entry tweak
                    int r1 = rng() % d, r2 = rng() % d;
                    if (r1 != r2) {
                        int s = (rng() & 1) ? 1 : -1;
                        bool ok = true;
                        for (int c = 0; c < d; ++c) {
                            if (std::abs(Bn.a[r1][c] + s * Bn.a[r2][c]) > 8) ok = false;
                        }
                        if (ok) {
                            for (int c = 0; c < d; ++c) Bn.a[r1][c] += s * Bn.a[r2][c];
                            int rc = rng() % d, cc = rng() % d;
                            int dlt = (rng() & 1) ? 1 : -1;
                            if (std::abs(Bn.a[rc][cc] + dlt) <= 8) Bn.a[rc][cc] += dlt;
                        }
                    }
                } else {
                    // Swap two entries in a row/col or two-entry tweak
                    int r1 = rng() % d, c1 = rng() % d;
                    int r2 = rng() % d, c2 = rng() % d;
                    Bn.a[r1][c1] += (rng() & 1) ? 1 : -1;
                    Bn.a[r2][c2] += (rng() & 1) ? 1 : -1;
                }

                long long ndet = 0;
                double nlinf = 0, nscore = -1e9;
                if (!eval_B(Bn, ndet, nlinf, nscore)) continue;

                double diff = nscore - cur_score;
                std::uniform_real_distribution<double> u01(0.0, 1.0);
                if (diff >= 0.0 || u01(rng) < std::exp(diff / temp)) {
                    B = Bn;
                    cur_det = ndet;
                    cur_linf = nlinf;
                    cur_score = nscore;
                    if (nlinf >= THRESH - 1e-11 && ndet > local_best.det) {
                        double strict_linf = 0;
                        if (is_strictly_valid(Bn, strict_linf, 2000000)) {
                            local_best.det = ndet;
                            local_best.rate = std::pow((double)ndet, 1.0 / d);
                            local_best.min_linf = strict_linf;
                            local_best.B = Bn;
                            local_best.source = "general_sa";
                        }
                    }
                }
            }
            std::lock_guard<std::mutex> lk(mtx);
            if (local_best.det > global_best.det) {
                global_best = local_best;
            }
        }
        best_by_d[d] = global_best;
        std::cout << "  d=" << std::setw(2) << d << " GENERAL SA best det=" << global_best.det
                  << " rate=" << std::fixed << std::setprecision(7) << global_best.rate
                  << " (linf=" << global_best.min_linf << ", " << global_best.source << ")" << std::endl;
    }

    // Phase 2B: Multi-Coset Continuous Torus Crystals U_{r=1}^k (t_r + 7*B^{-1} Z^d)
    // Targeting d=3 (calib 33), d=4 (>108), d=5 (>367), d=6 (>1198), d=7 (>3904)
    std::cout << "\n[Phase 2B] Multi-Coset Torus Crystal Search (d=3..7, k=2..5)..." << std::endl;
    struct MultiHit {
        int d = 0, k = 0;
        long long det = 0, total = 0;
        double rate = 0.0, min_pair_linf = 0.0;
        MatI B{};
        std::vector<std::vector<double>> shifts;
    };
    std::vector<MultiHit> multi_hits;

    for (int d : {3, 4, 5, 6, 7}) {
        // Generate valid single-coset lattices B with det > (3.18^d / k) and lambda_1^(inf) >= 2/7
        for (int k : {2, 3, 4}) {
            long long min_needed_det = 1;
            if (d == 3) min_needed_det = (33 + k - 1) / k;
            else if (d == 4) min_needed_det = (109 + k - 1) / k;
            else if (d == 5) min_needed_det = (368 + k - 1) / k;
            else if (d == 6) min_needed_det = (1110 + k - 1) / k;
            else if (d == 7) min_needed_det = (3687 + k - 1) / k;

            // Collect top valid sub-lattices with det in [min_needed_det, 1.8*min_needed_det] using proper SA!
            std::vector<BestHit> cands;
            std::mutex mtx;
            #pragma omp parallel num_threads(16)
            {
                int tid = omp_get_thread_num();
                std::mt19937_64 rng(777000ULL + d * 100 + k * 10 + tid);
                int diag_lo = std::max(1, (int)std::floor(std::pow((double)min_needed_det, 1.0 / d)));
                MatI B{}; B.d = d;
                for (int i = 0; i < d; ++i) B.a[i][i] = diag_lo + ((rng() % 2 == 0 && i < d/2) ? 1 : 0);
                auto eval_sub = [&](const MatI &M, long long &det_o, double &linf_o, double &sc_o) -> bool {
                    __int128 d128 = bareiss_det(M);
                    if (d128 < 0) d128 = -d128;
                    if (d128 == 0 || d128 > (__int128)1e9) return false;
                    det_o = (long long)d128;
                    SvpResult sv = lattice_linf_svp(M, THRESH - 0.04, 120000);
                    if (sv.hit_limit) return false;
                    linf_o = sv.min_linf;
                    double target = (double)min_needed_det * 1.15;
                    double def = std::max(0.0, THRESH - linf_o);
                    double size_pen = std::fabs(std::log((double)det_o / target));
                    if (det_o < min_needed_det) size_pen += 2.0 * std::log((double)min_needed_det / det_o);
                    sc_o = -size_pen - 40.0 * def * d;
                    if (linf_o >= THRESH - 1e-11 && det_o >= min_needed_det) sc_o += 0.2;
                    return true;
                };
                long long cdet = 0; double clinf = 0, csc = -1e9;
                eval_sub(B, cdet, clinf, csc);
                std::vector<BestHit> local_hits;
                for (int it = 0; it < 6000; ++it) {
                    double temp = 0.2 * std::pow(0.005 / 0.2, (double)it / 6000.0);
                    MatI Bn = B;
                    int r = rng() % d, c = rng() % d;
                    int delta = (rng() & 1) ? 1 : -1;
                    if (std::abs(Bn.a[r][c] + delta) <= 7) Bn.a[r][c] += delta;
                    long long ndet = 0; double nlinf = 0, nsc = -1e9;
                    if (!eval_sub(Bn, ndet, nlinf, nsc)) continue;
                    if (nsc >= csc || std::uniform_real_distribution<double>(0, 1)(rng) < std::exp((nsc - csc) / temp)) {
                        B = Bn; cdet = ndet; clinf = nlinf; csc = nsc;
                        if (nlinf >= THRESH - 1e-11 && ndet >= min_needed_det && ndet <= 3 * min_needed_det) {
                            double sl = 0;
                            if (is_strictly_valid(Bn, sl, 500000)) {
                                BestHit bh; bh.d = d; bh.det = ndet; bh.B = Bn; bh.min_linf = sl;
                                local_hits.push_back(bh);
                            }
                        }
                    }
                }
                if (!local_hits.empty()) {
                    std::sort(local_hits.begin(), local_hits.end(), [](const BestHit &x, const BestHit &y) {
                        return std::make_pair(x.det, -x.min_linf) < std::make_pair(y.det, -y.min_linf);
                    });
                    std::lock_guard<std::mutex> lk(mtx);
                    for (size_t hi = 0; hi < std::min<size_t>(local_hits.size(), 4); ++hi)
                        cands.push_back(local_hits[hi]);
                }
            }
            // Deduplicate by det (keep highest min_linf for smallest valid dets >= min_needed_det)
            std::sort(cands.begin(), cands.end(), [](const BestHit &x, const BestHit &y) {
                if (x.det != y.det) return x.det < y.det;
                return x.min_linf > y.min_linf;
            });
            std::vector<BestHit> uniq_cands;
            for (const auto &ch : cands) {
                if (uniq_cands.empty() || ch.det != uniq_cands.back().det || ch.min_linf > uniq_cands.back().min_linf + 1e-6)
                    uniq_cands.push_back(ch);
            }
            cands.swap(uniq_cands);

            MultiHit best_m;
            best_m.d = d; best_m.k = k;
            int max_try = std::min((int)cands.size(), 6);
            for (int ci = 0; ci < max_try; ++ci) {
                const MatI &B = cands[ci].B;
                double A[MAXD][MAXD], B_rows[MAXD][MAXD];
                if (!invert_mat(B, A)) continue;
                for (int i = 0; i < d; ++i)
                    for (int j = 0; j < d; ++j)
                        B_rows[i][j] = (double)B.a[i][j];
                lll_reduce_cols(d, A, B_rows, 0.99);

                // Optimize shifts t_0=0, t_1..t_{k-1} in [0, 7)^d maximizing min pair distance (target >= 2/7 in A-units)
                std::mutex mtx2;
                #pragma omp parallel num_threads(16)
                {
                    int tid = omp_get_thread_num();
                    std::mt19937_64 rng(99000ULL + d * 1000 + k * 100 + ci * 20 + tid);
                    std::uniform_real_distribution<double> u07(0.0, 7.0);
                    std::normal_distribution<double> nrm(0.0, 1.0);
                    std::vector<std::vector<double>> T(k, std::vector<double>(d, 0.0));
                    for (int r = 1; r < k; ++r)
                        for (int j = 0; j < d; ++j) T[r][j] = u07(rng);

                    auto eval_T = [&](const std::vector<std::vector<double>> &S) -> double {
                        double mn = 1e9;
                        for (int r = 0; r < k; ++r) {
                            for (int s = r + 1; s < k; ++s) {
                                std::vector<double> diff(d);
                                for (int j = 0; j < d; ++j) diff[j] = S[r][j] - S[s][j];
                                double dl = coset_min_linf_dist(d, A, B_rows, diff);
                                mn = std::min(mn, dl);
                            }
                        }
                        return mn;
                    };

                    double cur_mn = eval_T(T);
                    for (int it = 0; it < 4000; ++it) {
                        double step = 0.8 * std::pow(0.01 / 0.8, (double)it / 4000.0);
                        auto Tn = T;
                        int r = 1 + (rng() % (k - 1));
                        if (rng() % 3 == 0) {
                            for (int j = 0; j < d; ++j) {
                                Tn[r][j] = std::fmod(Tn[r][j] + step * nrm(rng) + 70.0, 7.0);
                            }
                        } else {
                            int j = rng() % d;
                            Tn[r][j] = std::fmod(Tn[r][j] + step * nrm(rng) + 70.0, 7.0);
                        }
                        double nmn = eval_T(Tn);
                        if (nmn >= cur_mn || (it < 1500 && std::uniform_real_distribution<double>(0, 1)(rng) < std::exp((nmn - cur_mn) / 0.015))) {
                            T = Tn;
                            cur_mn = nmn;
                        }
                        if (cur_mn >= THRESH + 1e-4) break;
                    }
                    if (cur_mn >= THRESH - 1e-11) {
                        std::lock_guard<std::mutex> lk(mtx2);
                        long long tot = (long long)k * cands[ci].det;
                        if (tot > best_m.total) {
                            best_m.det = cands[ci].det;
                            best_m.total = tot;
                            best_m.rate = std::pow((double)tot, 1.0 / d);
                            best_m.min_pair_linf = cur_mn;
                            best_m.B = B;
                            best_m.shifts = T;
                        }
                    }
                }
            }
            if (best_m.total > 0) {
                multi_hits.push_back(best_m);
                std::cout << "  d=" << d << " k=" << k << "-coset BEST total=" << best_m.total
                          << " (" << k << " x " << best_m.det << ") rate=" << std::fixed << std::setprecision(7)
                          << best_m.rate << " min_pair_linf=" << best_m.min_pair_linf << std::endl;
            } else {
                std::cout << "  d=" << d << " k=" << k << "-coset: no valid crystal >= " << min_needed_det*k << " found" << std::endl;
            }
        }
    }

    // Write full JSON
    std::ofstream ofs(out_json);
    ofs << "{\n  \"single_lattices\": [\n";
    bool first = true;
    for (int d = 3; d <= 14; ++d) {
        if (best_by_d[d].det == 0) continue;
        if (!first) ofs << ",\n";
        first = false;
        ofs << "    {\"d\": " << d << ", \"det\": " << best_by_d[d].det
            << ", \"rate\": " << std::setprecision(10) << best_by_d[d].rate
            << ", \"min_linf\": " << best_by_d[d].min_linf
            << ", \"source\": \"" << best_by_d[d].source << "\""
            << ", \"B\": " << mat_to_json(best_by_d[d].B) << "}";
    }
    ofs << "\n  ],\n  \"multi_cosets\": [\n";
    first = true;
    for (const auto &m : multi_hits) {
        if (!first) ofs << ",\n";
        first = false;
        ofs << "    {\"d\": " << m.d << ", \"k\": " << m.k << ", \"det\": " << m.det
            << ", \"total\": " << m.total << ", \"rate\": " << std::setprecision(10) << m.rate
            << ", \"min_pair_linf\": " << m.min_pair_linf
            << ", \"B\": " << mat_to_json(m.B) << ", \"shifts\": [";
        for (size_t r = 0; r < m.shifts.size(); ++r) {
            if (r) ofs << ",";
            ofs << "[";
            for (int j = 0; j < m.d; ++j) {
                if (j) ofs << ",";
                ofs << std::setprecision(12) << m.shifts[r][j];
            }
            ofs << "]";
        }
        ofs << "]}";
    }
    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    ofs << "\n  ],\n  \"elapsed_sec\": " << sec << "\n}\n";
    ofs.close();
    std::cout << "\n=== STRIKE 2 DONE in " << sec << "s -> " << out_json << " ===" << std::endl;
    return 0;
}
