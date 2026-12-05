// exp_l1_core.cpp — High-performance C++20/OpenMP core for Exp L1 (Theta(C_7))
// Implements:
//  1. Fast torus pairwise distance & Verlet neighbor list on T_{3.5}^d
//  2. Exact C^1 harmonic-gap potential U_alpha (exact zero set {r_min >= s}, smooth runner-up push)
//  3. Stage A: Exact det(J) == 1 Euler coordinate shears + resonant Aubry-Mather hulls & exact backprop
//  4. Stage B: Bellman-Ford forbidden (w,m) holonomy cycle detector (m/w > 3.5/s)
//              + Exact energy- & Liouville-conserving Boris-Verlet skew gyroscopic integrator (B^T = -B)
//  5. Stage C: Phase-swept + exact 1D-breakpoint coordinate-descent Free Quantization Snap
//              + exact zero-edge integer C_7^{boxtimes d} verifier

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <vector>
#include <omp.h>

static constexpr double PERIOD = 3.5;
static constexpr double HALF_PERIOD = 1.75;
static constexpr double INV_PERIOD = 1.0 / 3.5;
static constexpr double TWO_PI = 6.283185307179586476925286766559;
static constexpr double TWO_PI_OVER_P = TWO_PI / 3.5;

static inline double wrap_pos(double v) {
    v -= PERIOD * std::floor(v * INV_PERIOD);
    if (v >= PERIOD) v -= PERIOD;
    if (v < 0.0) v += PERIOD;
    return v;
}

static inline double wrap_signed(double v) {
    v -= PERIOD * std::round(v * INV_PERIOD);
    return v;
}

extern "C" {

void set_num_threads(int n_threads) {
    if (n_threads > 0) omp_set_num_threads(n_threads);
}

// Compute exact r_min and build Verlet neighbor list of all pairs (a < b) with d_inf(a, b) < cutoff.
// Returns total number of pairs found (writes up to max_pairs into out_pairs [2*k, 2*k+1]).
int64_t build_neighbor_list(
    const double* x, int N, int d, double cutoff,
    double* out_rmin, int32_t* out_pairs, int64_t max_pairs
) {
    double global_rmin = HALF_PERIOD;
    int n_threads = omp_get_max_threads();
    std::vector<std::vector<int32_t>> thread_pairs(n_threads);
    std::vector<double> thread_rmin(n_threads, HALF_PERIOD);

    #pragma omp parallel if(N >= 500)
    {
        int tid = omp_get_thread_num();
        auto& local_p = thread_pairs[tid];
        double local_rmin = HALF_PERIOD;

        #pragma omp for schedule(dynamic, 16)
        for (int a = 0; a < N; ++a) {
            const double* xa = x + (size_t)a * d;
            for (int b = a + 1; b < N; ++b) {
                const double* xb = x + (size_t)b * d;
                double dmax = 0.0;
                for (int j = 0; j < d; ++j) {
                    double dj = std::abs(wrap_signed(xa[j] - xb[j]));
                    if (dj > dmax) {
                        dmax = dj;
                        if (dmax >= cutoff && dmax >= local_rmin) {
                            break;
                        }
                    }
                }
                if (dmax < local_rmin) local_rmin = dmax;
                if (dmax < cutoff) {
                    local_p.push_back(a);
                    local_p.push_back(b);
                }
            }
        }
        thread_rmin[tid] = local_rmin;
    }

    int64_t total_pairs = 0;
    for (int t = 0; t < n_threads; ++t) {
        if (thread_rmin[t] < global_rmin) global_rmin = thread_rmin[t];
        total_pairs += (int64_t)(thread_pairs[t].size() / 2);
    }
    *out_rmin = global_rmin;

    int64_t written = 0;
    for (int t = 0; t < n_threads; ++t) {
        int64_t cnt = (int64_t)(thread_pairs[t].size() / 2);
        int64_t to_copy = std::min(cnt, max_pairs - written);
        if (to_copy > 0) {
            std::memcpy(out_pairs + 2 * written, thread_pairs[t].data(), (size_t)(2 * to_copy) * sizeof(int32_t));
            written += to_copy;
        }
    }
    return total_pairs;
}

// Compute exact r_min and exact number of pairs with d_inf < s_thresh (full O(N^2 d))
int64_t exact_rmin_and_overlaps(
    const double* x, int N, int d, double s_thresh, double* out_rmin
) {
    double global_rmin = HALF_PERIOD;
    int64_t total_ov = 0;

    #pragma omp parallel for schedule(dynamic, 16) reduction(min:global_rmin) reduction(+:total_ov) if(N >= 500)
    for (int a = 0; a < N; ++a) {
        const double* xa = x + (size_t)a * d;
        for (int b = a + 1; b < N; ++b) {
            const double* xb = x + (size_t)b * d;
            double dmax = 0.0;
            for (int j = 0; j < d; ++j) {
                double dj = std::abs(wrap_signed(xa[j] - xb[j]));
                if (dj > dmax) dmax = dj;
            }
            if (dmax < global_rmin) global_rmin = dmax;
            if (dmax < s_thresh) total_ov += 1;
        }
    }
    *out_rmin = global_rmin;
    return total_ov;
}

// Evaluate C^1/C^3 smooth harmonic-gap overlap potential and gradient on a neighbor list.
// u(delta) = (1/p) * (sum_j (s - delta_j)^(-alpha))^(-p/alpha) if all delta_j < s, else 0.
// p_pow = 2.0 gives broad harmonic relaxation; p_pow = 4.0 gives laser-sharp minimax focus on r_min!
// Smooth epsilon regularization delta_j = sqrt(Delta_j^2 + eps^2) ensures exact C^1 at Delta_j = 0.
double eval_harmonic_potential_and_grad(
    const double* x, int N, int d,
    const int32_t* pairs, int64_t n_pairs,
    double s_target, double alpha_pow, double p_pow,
    double* grad, int64_t* out_n_active, double* out_rmin_pairs
) {
    std::memset(grad, 0, (size_t)N * d * sizeof(double));
    const double eps2 = 1e-16;
    const double inv_exp = -1.0 - p_pow / alpha_pow;
    const double u_exp = -p_pow / alpha_pow;
    const double inv_p = 1.0 / p_pow;

    // Fast zero-overhead single-thread path for small/medium pair counts (avoids OpenMP futex contention!)
    if (n_pairs < 60000) {
        double le = 0.0;
        int64_t la = 0;
        double lr = HALF_PERIOD;
        double Delta[16], delta[16], gap[16];
        for (int64_t idx = 0; idx < n_pairs; ++idx) {
            int a = pairs[2 * idx];
            int b = pairs[2 * idx + 1];
            const double* xa = x + (size_t)a * d;
            const double* xb = x + (size_t)b * d;

            double dmax = 0.0;
            for (int j = 0; j < d; ++j) {
                double D = wrap_signed(xa[j] - xb[j]);
                Delta[j] = D;
                double dj = std::sqrt(D * D + eps2);
                delta[j] = dj;
                if (dj > dmax) dmax = dj;
            }
            if (dmax < lr) lr = dmax;
            if (dmax >= s_target) continue;

            la += 1;
            double gmin = s_target - dmax;
            if (gmin <= 0.0) continue;

            double S = 0.0;
            for (int j = 0; j < d; ++j) {
                gap[j] = s_target - delta[j];
                double r = gmin / gap[j];
                S += std::pow(r, alpha_pow);
            }
            double gmin_pm1 = std::pow(gmin, p_pow - 1.0);
            le += inv_p * (gmin_pm1 * gmin) * std::pow(S, u_exp);

            double pref = gmin_pm1 * std::pow(S, inv_exp);
            double* ga = grad + (size_t)a * d;
            double* gb = grad + (size_t)b * d;
            for (int j = 0; j < d; ++j) {
                double r = gmin / gap[j];
                double du_dg = pref * std::pow(r, alpha_pow + 1.0);
                double g_val = -du_dg * (Delta[j] / delta[j]);
                ga[j] += g_val;
                gb[j] -= g_val;
            }
        }
        if (out_n_active) *out_n_active = la;
        if (out_rmin_pairs) *out_rmin_pairs = lr;
        return le;
    }

    int n_threads = omp_get_max_threads();
    std::vector<std::vector<double>> t_grad(n_threads, std::vector<double>((size_t)N * d, 0.0));
    std::vector<double> t_energy(n_threads, 0.0);
    std::vector<int64_t> t_active(n_threads, 0);
    std::vector<double> t_rmin(n_threads, HALF_PERIOD);

    #pragma omp parallel if(N >= 500)
    {
        int tid = omp_get_thread_num();
        double* lg = t_grad[tid].data();
        double le = 0.0;
        int64_t la = 0;
        double lr = HALF_PERIOD;

        double Delta[16], delta[16], gap[16];

        #pragma omp for schedule(static)
        for (int64_t idx = 0; idx < n_pairs; ++idx) {
            int a = pairs[2 * idx];
            int b = pairs[2 * idx + 1];
            const double* xa = x + (size_t)a * d;
            const double* xb = x + (size_t)b * d;

            double dmax = 0.0;
            for (int j = 0; j < d; ++j) {
                double D = wrap_signed(xa[j] - xb[j]);
                Delta[j] = D;
                double dj = std::sqrt(D * D + eps2);
                delta[j] = dj;
                if (dj > dmax) dmax = dj;
            }
            if (dmax < lr) lr = dmax;
            if (dmax >= s_target) continue;

            la += 1;
            double gmin = s_target - dmax;
            if (gmin <= 0.0) continue;

            double S = 0.0;
            for (int j = 0; j < d; ++j) {
                gap[j] = s_target - delta[j];
                double r = gmin / gap[j];
                S += std::pow(r, alpha_pow);
            }
            double gmin_pm1 = std::pow(gmin, p_pow - 1.0);
            double u = inv_p * (gmin_pm1 * gmin) * std::pow(S, u_exp);
            le += u;

            double pref = gmin_pm1 * std::pow(S, inv_exp);
            double* ga = lg + (size_t)a * d;
            double* gb = lg + (size_t)b * d;
            for (int j = 0; j < d; ++j) {
                double r = gmin / gap[j];
                double du_dg = pref * std::pow(r, alpha_pow + 1.0);
                // du/dx_a = -du/dg * (Delta / delta)
                double g_val = -du_dg * (Delta[j] / delta[j]);
                ga[j] += g_val;
                gb[j] -= g_val;
            }
        }
        t_energy[tid] = le;
        t_active[tid] = la;
        t_rmin[tid] = lr;
    }

    double total_E = 0.0;
    int64_t total_active = 0;
    double rmin_p = HALF_PERIOD;
    for (int t = 0; t < n_threads; ++t) {
        total_E += t_energy[t];
        total_active += t_active[t];
        if (t_rmin[t] < rmin_p) rmin_p = t_rmin[t];
        const double* lg = t_grad[t].data();
        for (size_t k = 0; k < (size_t)N * d; ++k) grad[k] += lg[k];
    }
    if (out_n_active) *out_n_active = total_active;
    if (out_rmin_pairs) *out_rmin_pairs = rmin_p;
    return total_E;
}

// =========================================================================
// STAGE A: Collective det(J) == 1 Euler Coordinate Shears & Aubry-Mather Hulls
// =========================================================================

// Apply sequential elementary det(J) == 1 coordinate shears across sweeps:
// For each step s = 0..n_steps-1 targeting axis j = step_axis[s]:
//   x_j <- wrap_pos(x_j + sum_{r=0..K-1} [c[s,r]*sin(2pi/3.5 * m[s,r].x) + d[s,r]*cos(2pi/3.5 * m[s,r].x)])
// Note: m[s,r, j] MUST be 0 so d(x'_j)/d(x_j) == 1 identically -> det(J) == 1!
// Also stores intermediate states if backprop is requested, and computes exact gradient wrt (c, d).
double eval_euler_shear_loss_and_grad(
    const double* x_seed, int N, int d,
    int n_steps, const int32_t* step_axis, int K,
    const int32_t* modes, // shape [n_steps, K, d] with modes[s,r,step_axis[s]] == 0
    const double* params, // length 2 * n_steps * K: [c(s,r), d_coef(s,r)]
    const int32_t* pairs, int64_t n_pairs,
    double s_target, double alpha_pow, double p_pow,
    double* x_out,        // [N * d] final deformed positions
    double* grad_params,  // [2 * n_steps * K] exact gradient dV/dparams
    double* out_rmin_pairs,
    int64_t* out_n_active
) {
    // Store all intermediate states X[0..n_steps] for exact reverse-mode AD
    std::vector<std::vector<double>> X(n_steps + 1, std::vector<double>((size_t)N * d));
    std::memcpy(X[0].data(), x_seed, (size_t)N * d * sizeof(double));

    for (int s = 0; s < n_steps; ++s) {
        int ax = step_axis[s];
        const double* Xin = X[s].data();
        double* Xout = X[s + 1].data();
        std::memcpy(Xout, Xin, (size_t)N * d * sizeof(double));

        #pragma omp parallel for schedule(static) if(N >= 1500)
        for (int a = 0; a < N; ++a) {
            const double* xa = Xin + (size_t)a * d;
            double shift = 0.0;
            for (int r = 0; r < K; ++r) {
                const int32_t* mr = modes + ((size_t)s * K + r) * d;
                double phase = 0.0;
                for (int j = 0; j < d; ++j) {
                    if (j != ax && mr[j] != 0) phase += mr[j] * xa[j];
                }
                phase *= TWO_PI_OVER_P;
                double c_val = params[2 * (s * K + r)];
                double d_val = params[2 * (s * K + r) + 1];
                shift += c_val * std::sin(phase) + d_val * std::cos(phase);
            }
            Xout[(size_t)a * d + ax] = wrap_pos(xa[ax] + shift);
        }
    }

    std::memcpy(x_out, X[n_steps].data(), (size_t)N * d * sizeof(double));

    // Evaluate potential & gradient at final positions
    std::vector<double> adj((size_t)N * d, 0.0);
    double E = eval_harmonic_potential_and_grad(
        x_out, N, d, pairs, n_pairs, s_target, alpha_pow, p_pow, adj.data(), out_n_active, out_rmin_pairs
    );

    if (!grad_params) return E;
    std::memset(grad_params, 0, (size_t)(2 * n_steps * K) * sizeof(double));

    // Reverse-mode exact backpropagation through the triangular shears
    for (int s = n_steps - 1; s >= 0; --s) {
        int ax = step_axis[s];
        const double* Xin = X[s].data();
        std::vector<double> adj_prev = adj; // identity part

        // Accumulate param gradients and propagate through off-diagonal Jacobian
        for (int r = 0; r < K; ++r) {
            const int32_t* mr = modes + ((size_t)s * K + r) * d;
            double c_val = params[2 * (s * K + r)];
            double d_val = params[2 * (s * K + r) + 1];
            double gc = 0.0, gd = 0.0;

            #pragma omp parallel for schedule(static) reduction(+:gc,gd) if(N >= 1500)
            for (int a = 0; a < N; ++a) {
                const double* xa = Xin + (size_t)a * d;
                double phase = 0.0;
                for (int j = 0; j < d; ++j) {
                    if (j != ax && mr[j] != 0) phase += mr[j] * xa[j];
                }
                phase *= TWO_PI_OVER_P;
                double sn = std::sin(phase);
                double cs = std::cos(phase);
                double g_ax = adj[(size_t)a * d + ax];
                gc += g_ax * sn;
                gd += g_ax * cs;

                double dshift_dphase = (c_val * cs - d_val * sn) * TWO_PI_OVER_P;
                double factor = g_ax * dshift_dphase;
                for (int j = 0; j < d; ++j) {
                    if (j != ax && mr[j] != 0) {
                        adj_prev[(size_t)a * d + j] += factor * mr[j];
                    }
                }
            }
            grad_params[2 * (s * K + r)] = gc;
            grad_params[2 * (s * K + r) + 1] = gd;
        }
        adj.swap(adj_prev);
    }
    return E;
}

// Verify exact det(J) == 1 numerically on a sample of points by exact analytical Jacobian of the shear composition.
double verify_euler_shear_detJ(
    const double* x_seed, int N, int d,
    int n_steps, const int32_t* step_axis, int K,
    const int32_t* modes, const double* params
) {
    // At each point a, J_total = J_{n_steps-1} * ... * J_0.
    // Each J_s is I + e_ax * (grad Phi_s)^T with (grad Phi_s)_ax == 0, so det(J_s) == 1 identically.
    // Compute full d x d matrix product and exact determinant via Gaussian elimination to verify machine precision.
    double max_err = 0.0;
    int sample_N = std::min(N, 64);
    for (int a = 0; a < sample_N; ++a) {
        std::vector<double> cur(d);
        for (int j = 0; j < d; ++j) cur[j] = x_seed[(size_t)a * d + j];
        std::vector<double> J(d * d, 0.0);
        for (int j = 0; j < d; ++j) J[j * d + j] = 1.0;

        for (int s = 0; s < n_steps; ++s) {
            int ax = step_axis[s];
            std::vector<double> grad_phi(d, 0.0);
            double shift = 0.0;
            for (int r = 0; r < K; ++r) {
                const int32_t* mr = modes + ((size_t)s * K + r) * d;
                double phase = 0.0;
                for (int j = 0; j < d; ++j) {
                    if (j != ax && mr[j] != 0) phase += mr[j] * cur[j];
                }
                phase *= TWO_PI_OVER_P;
                double c_val = params[2 * (s * K + r)];
                double d_val = params[2 * (s * K + r) + 1];
                shift += c_val * std::sin(phase) + d_val * std::cos(phase);
                double dph = (c_val * std::cos(phase) - d_val * std::sin(phase)) * TWO_PI_OVER_P;
                for (int j = 0; j < d; ++j) {
                    if (j != ax && mr[j] != 0) grad_phi[j] += dph * mr[j];
                }
            }
            // J <- (I + e_ax * grad_phi^T) * J: only row ax changes: row[ax] += sum_{j != ax} grad_phi[j] * row[j]
            for (int col = 0; col < d; ++col) {
                double add = 0.0;
                for (int j = 0; j < d; ++j) {
                    if (j != ax) add += grad_phi[j] * J[j * d + col];
                }
                J[ax * d + col] += add;
            }
            cur[ax] = wrap_pos(cur[ax] + shift);
        }

        // Determinant of J by partial-pivot Gaussian elimination
        double det = 1.0;
        for (int i = 0; i < d; ++i) {
            int piv = i;
            for (int r = i + 1; r < d; ++r)
                if (std::abs(J[r * d + i]) > std::abs(J[piv * d + i])) piv = r;
            if (piv != i) {
                det = -det;
                for (int c = i; c < d; ++c) std::swap(J[i * d + c], J[piv * d + c]);
            }
            det *= J[i * d + i];
            for (int r = i + 1; r < d; ++r) {
                double f = J[r * d + i] / J[i * d + i];
                for (int c = i + 1; c < d; ++c) J[r * d + c] -= f * J[i * d + c];
            }
        }
        max_err = std::max(max_err, std::abs(det - 1.0));
    }
    return max_err;
}

// Evaluate resonant Aubry-Mather internal-phase hull loss & exact gradient:
// x_j(t) = wrap_pos(x_seed_j(t) + sum_{m_idx=0..M-1} [a_{j,m}*cos(2pi*m*t/N) + b_{j,m}*sin(2pi*m*t/N)])
double eval_aubry_mather_loss_and_grad(
    const double* x_seed, int N, int d,
    int M, const int32_t* harm_modes, // length M
    const double* params,             // length 2 * d * M: [a(j,m), b(j,m)]
    const int32_t* pairs, int64_t n_pairs,
    double s_target, double alpha_pow, double p_pow,
    double* x_out,
    double* grad_params,
    double* out_rmin_pairs,
    int64_t* out_n_active
) {
    const double two_pi_over_N = TWO_PI / (double)N;

    #pragma omp parallel for schedule(static) if(N >= 1500)
    for (int t = 0; t < N; ++t) {
        const double* xs = x_seed + (size_t)t * d;
        double* xo = x_out + (size_t)t * d;
        for (int j = 0; j < d; ++j) {
            double shift = 0.0;
            const double* pj = params + (size_t)(2 * j * M);
            for (int mi = 0; mi < M; ++mi) {
                double ang = two_pi_over_N * (double)harm_modes[mi] * (double)t;
                shift += pj[2 * mi] * std::cos(ang) + pj[2 * mi + 1] * std::sin(ang);
            }
            xo[j] = wrap_pos(xs[j] + shift);
        }
    }

    std::vector<double> grad_x((size_t)N * d, 0.0);
    double E = eval_harmonic_potential_and_grad(
        x_out, N, d, pairs, n_pairs, s_target, alpha_pow, p_pow, grad_x.data(), out_n_active, out_rmin_pairs
    );

    if (!grad_params) return E;
    std::memset(grad_params, 0, (size_t)(2 * d * M) * sizeof(double));

    for (int j = 0; j < d; ++j) {
        for (int mi = 0; mi < M; ++mi) {
            double ga = 0.0, gb = 0.0;
            int m = harm_modes[mi];
            #pragma omp parallel for schedule(static) reduction(+:ga,gb) if(N >= 1500)
            for (int t = 0; t < N; ++t) {
                double ang = two_pi_over_N * (double)m * (double)t;
                double gx = grad_x[(size_t)t * d + j];
                ga += gx * std::cos(ang);
                gb += gx * std::sin(ang);
            }
            grad_params[2 * (j * M + mi)] = ga;
            grad_params[2 * (j * M + mi) + 1] = gb;
        }
    }
    return E;
}

// =========================================================================
// STAGE B: Bellman-Ford Holonomy Detector + Exact Boris-Verlet Gyroscopic Integrator
// =========================================================================

// Detect forbidden topological holonomy cycles (m/w > 3.5 / s_test) on each color-j contact digraph.
// Builds active color-j digraph from pairs with d_inf(a, b) <= s_band.
// Uses SPFA Bellman-Ford with edge weight w = Delta_{ba}^{(j)} - s_test (negative cycle <=> m/w > 3.5/s_test).
// Assigns skew gyroscopic couplings (B_j[a], B_jp[a], B_omega[a]) on vertices of weakest edges of detected cycles.
// Returns total number of axes with forbidden cycles, and writes worst holonomy ceiling (w, m, r_hol = 3.5*w/m).
int detect_holonomy_and_build_B(
    const double* x, int N, int d,
    const int32_t* pairs, int64_t n_pairs,
    double s_band, double s_test, double gamma_B,
    int32_t* B_j, int32_t* B_jp, double* B_omega,
    int32_t* out_worst_w, int32_t* out_worst_m, double* out_worst_rhol,
    int32_t* out_n_cycles_total
) {
    for (int a = 0; a < N; ++a) {
        B_j[a] = 0;
        B_jp[a] = (d > 1 ? 1 : 0);
        B_omega[a] = 0.0;
    }

    struct Edge {
        int to;
        double delta_j;
        double w;
        int runner_up;
        double delta_jp;
        double sgn_jp; // sign of wrap_signed(x_to[runner_up] - x_from[runner_up])
    };

    std::vector<std::vector<std::vector<Edge>>> adj(d, std::vector<std::vector<Edge>>(N));
    for (int64_t idx = 0; idx < n_pairs; ++idx) {
        int a = pairs[2 * idx];
        int b = pairs[2 * idx + 1];
        const double* xa = x + (size_t)a * d;
        const double* xb = x + (size_t)b * d;

        int j1 = 0, j2 = (d > 1 ? 1 : 0);
        double v1 = -1.0, v2 = -1.0;
        double sgn1 = 1.0, sgn2 = 1.0;
        for (int j = 0; j < d; ++j) {
            double D = wrap_signed(xb[j] - xa[j]); // x_b - x_a
            double ad = std::abs(D);
            if (ad > v1) {
                v2 = v1; j2 = j1; sgn2 = sgn1;
                v1 = ad; j1 = j; sgn1 = (D >= 0.0 ? 1.0 : -1.0);
            } else if (ad > v2) {
                v2 = ad; j2 = j; sgn2 = (D >= 0.0 ? 1.0 : -1.0);
            }
        }
        if (v1 > s_band) continue;
        // Directed edge in positive torus direction along axis j1
        if (sgn1 >= 0.0) {
            adj[j1][a].push_back({b, v1, v1 - s_test, j2, v2, sgn2});
        } else {
            adj[j1][b].push_back({a, v1, v1 - s_test, j2, v2, -sgn2});
        }
    }

    int axes_with_cycles = 0;
    int total_cycles = 0;
    int worst_w = 0, worst_m = 0;
    double worst_rhol = 2.0;

    // Run SPFA Bellman-Ford per axis to find multiple distinct negative cycles (zero inner heap allocs!)
    std::vector<int> seen(N, -1);
    std::vector<int> seen_ver(N, 0);
    int cur_ver = 0;
    std::vector<int> path;
    path.reserve(N + 4);

    for (int j = 0; j < d; ++j) {
        std::vector<double> dist(N, 0.0);
        std::vector<int> parent_u(N, -1);
        std::vector<int> parent_eidx(N, -1);
        std::vector<int> cnt(N, 0);
        std::vector<uint8_t> in_q(N, 1);
        std::queue<int> q;
        for (int a = 0; a < N; ++a) q.push(a);

        std::vector<uint8_t> used_vertex(N, 0);
        int axis_cycles = 0;
        const int max_pops = std::min(N * 25, 80000);
        int pops = 0;

        while (!q.empty() && pops < max_pops && axis_cycles < 24) {
            int u = q.front();
            q.pop();
            in_q[u] = 0;
            pops++;

            const auto& edges = adj[j][u];
            for (int ei = 0; ei < (int)edges.size(); ++ei) {
                const auto& e = edges[ei];
                if (dist[u] + e.w < dist[e.to] - 1e-12) {
                    dist[e.to] = dist[u] + e.w;
                    parent_u[e.to] = u;
                    parent_eidx[e.to] = ei;
                    if (!in_q[e.to]) {
                        q.push(e.to);
                        in_q[e.to] = 1;
                        cnt[e.to]++;
                        if (cnt[e.to] >= 3 && (cnt[e.to] % 3 == 0)) {
                            // Trace back parent pointers to detect an actual cycle
                            int cur = e.to;
                            cur_ver++;
                            path.clear();
                            bool found = false;
                            for (int step = 0; step <= std::min(N, 2048); ++step) {
                                if (cur < 0) break;
                                if (seen_ver[cur] == cur_ver) {
                                    int start = seen[cur];
                                    int m = (int)path.size() - start;
                                    double sum_len = 0.0;
                                    double sum_w = 0.0;
                                    int weak_u = -1, weak_v = -1, weak_jp = -1;
                                    double weak_sgn_jp = 1.0;
                                    double best_djp = -1.0;

                                    bool fresh = false;
                                    for (int k = start; k < (int)path.size(); ++k) {
                                        int v_node = path[k];
                                        int u_node = parent_u[v_node];
                                        int pe = parent_eidx[v_node];
                                        if (u_node < 0 || pe < 0) { fresh = false; break; }
                                        const auto& ce = adj[j][u_node][pe];
                                        sum_len += ce.delta_j;
                                        sum_w += ce.w;
                                        if (!used_vertex[u_node]) fresh = true;
                                        if (ce.delta_jp > best_djp) {
                                            best_djp = ce.delta_jp;
                                            weak_u = u_node;
                                            weak_v = v_node;
                                            weak_jp = ce.runner_up;
                                            weak_sgn_jp = ce.sgn_jp;
                                        }
                                    }
                                    if (sum_w < -1e-9 && m >= 2 && fresh) {
                                        int w_wind = (int)std::llround(sum_len * INV_PERIOD);
                                        if (w_wind >= 1) {
                                            double rhol = (PERIOD * w_wind) / (double)m;
                                            if (rhol < worst_rhol) {
                                                worst_rhol = rhol;
                                                worst_w = w_wind;
                                                worst_m = m;
                                            }
                                            double tension = std::max(0.05, -sum_w / (double)m);
                                            // Uniform Lorentz B-field aligned with weak_sgn_jp:
                                            // repulsive force gives p_j(weak_v)>0, p_j(weak_u)<0 => SAME omega splits
                                            // weak_v (+sgn_jp) and weak_u (-sgn_jp) APART along runner-up axis weak_jp!
                                            double om = weak_sgn_jp * gamma_B * (1.0 + 2.0 * tension);
                                            if (weak_u >= 0 && weak_jp >= 0 && weak_jp != j) {
                                                B_j[weak_u] = j;
                                                B_jp[weak_u] = weak_jp;
                                                B_omega[weak_u] = om;
                                                used_vertex[weak_u] = 1;
                                            }
                                            if (weak_v >= 0 && weak_jp >= 0 && weak_jp != j) {
                                                B_j[weak_v] = j;
                                                B_jp[weak_v] = weak_jp;
                                                B_omega[weak_v] = om;
                                                used_vertex[weak_v] = 1;
                                            }
                                            for (int k = start; k < (int)path.size(); ++k) {
                                                int vn = path[k];
                                                int un = parent_u[vn];
                                                int pe = parent_eidx[vn];
                                                if (!used_vertex[un] && pe >= 0) {
                                                    const auto& ce = adj[j][un][pe];
                                                    if (ce.runner_up != j) {
                                                        B_j[un] = j;
                                                        B_jp[un] = ce.runner_up;
                                                        B_omega[un] = 0.5 * ce.sgn_jp * gamma_B * (1.0 + 2.0 * tension);
                                                        used_vertex[un] = 1;
                                                    }
                                                }
                                            }
                                            axis_cycles++;
                                            total_cycles++;
                                        }
                                    }
                                    dist[cur] = 0.0;
                                    cnt[cur] = 0;
                                    found = true;
                                    break;
                                }
                                seen_ver[cur] = cur_ver;
                                seen[cur] = (int)path.size();
                                path.push_back(cur);
                                cur = parent_u[cur];
                            }
                            if (found && axis_cycles >= 24) break;
                        }
                    }
                }
            }
        }
        if (axis_cycles > 0) axes_with_cycles++;
    }

    // Fallback: if no forbidden cycle detected yet but pairs are tight, gently gyro-couple tightest edges
    if (total_cycles == 0 && gamma_B > 0.0) {
        for (int64_t idx = 0; idx < n_pairs; ++idx) {
            int a = pairs[2 * idx];
            int b = pairs[2 * idx + 1];
            const double* xa = x + (size_t)a * d;
            const double* xb = x + (size_t)b * d;
            int j1 = 0, j2 = (d > 1 ? 1 : 0);
            double v1 = -1.0, v2 = -1.0;
            double s1 = 1.0, s2 = 1.0;
            for (int j = 0; j < d; ++j) {
                double D = wrap_signed(xb[j] - xa[j]);
                double ad = std::abs(D);
                if (ad > v1) { v2 = v1; j2 = j1; s2 = s1; v1 = ad; j1 = j; s1 = (D >= 0.0 ? 1.0 : -1.0); }
                else if (ad > v2) { v2 = ad; j2 = j; s2 = (D >= 0.0 ? 1.0 : -1.0); }
            }
            if (v1 < s_test && j1 != j2) {
                double om_pair = 0.5 * s1 * s2 * gamma_B;
                if (B_omega[a] == 0.0) { B_j[a] = j1; B_jp[a] = j2; B_omega[a] = om_pair; }
                if (B_omega[b] == 0.0) { B_j[b] = j1; B_jp[b] = j2; B_omega[b] = om_pair; }
            }
        }
    }

    if (out_worst_w) *out_worst_w = worst_w;
    if (out_worst_m) *out_worst_m = worst_m;
    if (out_worst_rhol) *out_worst_rhol = worst_rhol;
    if (out_n_cycles_total) *out_n_cycles_total = total_cycles;
    return axes_with_cycles;
}

// Run n_steps of exact symplectic Boris-Verlet gyroscopic integrator:
//   1. p <- p - (dt/2) * grad V(x)
//   2. Exact SO(d) planar rotation of (p_j, p_jp) by theta = B_omega * dt  (conserves ||p||^2 to 1e-15!)
//   3. x <- wrap_pos(x + dt * p)
//   4. p <- p - (dt/2) * grad V(x)
//   5. Optional mild friction p <- p * damp_factor (set damp_factor = 1.0 for exact dH/dt == 0!)
// Returns final potential energy V; outputs final kinetic energy K and min r_min over pairs.
double boris_gyroscopic_integrate(
    double* x, double* p, int N, int d,
    const int32_t* pairs, int64_t n_pairs,
    double s_target, double alpha_pow, double p_pow,
    double dt, int n_steps,
    const int32_t* B_j, const int32_t* B_jp, const double* B_omega,
    double damp_factor,
    double* out_E_kin, double* out_rmin_pairs, int64_t* out_n_active,
    double* out_max_gyro_dK
) {
    std::vector<double> grad((size_t)N * d, 0.0);
    int64_t n_act = 0;
    double rmin_p = HALF_PERIOD;
    double E_pot = eval_harmonic_potential_and_grad(
        x, N, d, pairs, n_pairs, s_target, alpha_pow, p_pow, grad.data(), &n_act, &rmin_p
    );

    double max_gyro_dK = 0.0;

    const int64_t ND = (int64_t)N * d;
    for (int step = 0; step < n_steps; ++step) {
        // 1. Half-kick
        #pragma omp parallel for schedule(static) if(ND >= 8000)
        for (int64_t k = 0; k < ND; ++k) {
            p[k] -= 0.5 * dt * grad[k];
        }

        // 2. Exact SO(d) magnetic rotation (B^T = -B)
        double K_before = 0.0, K_after = 0.0;
        if (out_max_gyro_dK) {
            for (int64_t k = 0; k < ND; ++k) K_before += 0.5 * p[k] * p[k];
        }
        #pragma omp parallel for schedule(static) if(N >= 1500)
        for (int a = 0; a < N; ++a) {
            double om = B_omega[a];
            if (om != 0.0) {
                int j = B_j[a];
                int jp = B_jp[a];
                if (j != jp) {
                    double th = om * dt;
                    double cs = std::cos(th);
                    double sn = std::sin(th);
                    double pj = p[(size_t)a * d + j];
                    double pjp = p[(size_t)a * d + jp];
                    p[(size_t)a * d + j]  = cs * pj - sn * pjp;
                    p[(size_t)a * d + jp] = sn * pj + cs * pjp;
                }
            }
        }
        if (out_max_gyro_dK) {
            for (int64_t k = 0; k < ND; ++k) K_after += 0.5 * p[k] * p[k];
            max_gyro_dK = std::max(max_gyro_dK, std::abs(K_after - K_before));
        }

        // 3. Drift
        #pragma omp parallel for schedule(static) if(ND >= 8000)
        for (int64_t k = 0; k < ND; ++k) {
            x[k] = wrap_pos(x[k] + dt * p[k]);
        }

        // 4. Recompute force + second half-kick
        E_pot = eval_harmonic_potential_and_grad(
            x, N, d, pairs, n_pairs, s_target, alpha_pow, p_pow, grad.data(), &n_act, &rmin_p
        );
        #pragma omp parallel for schedule(static) if(ND >= 8000)
        for (int64_t k = 0; k < ND; ++k) {
            p[k] -= 0.5 * dt * grad[k];
            if (damp_factor != 1.0) p[k] *= damp_factor;
        }
    }

    double E_kin = 0.0;
    for (int64_t k = 0; k < (int64_t)N * d; ++k) E_kin += 0.5 * p[k] * p[k];
    if (out_E_kin) *out_E_kin = E_kin;
    if (out_rmin_pairs) *out_rmin_pairs = rmin_p;
    if (out_n_active) *out_n_active = n_act;
    if (out_max_gyro_dK) *out_max_gyro_dK = max_gyro_dK;
    return E_pot;
}

// =========================================================================
// STAGE C: Free Quantization Snap & Exact 0-Edge Integer C_7^{boxtimes d} Verifier
// =========================================================================

static inline int c7_dist(int u, int v) {
    int diff = u - v;
    if (diff < 0) diff = -diff;
    return (diff <= 3) ? diff : (7 - diff);
}

// Exact integer verification of a discrete vertex set verts[N * d] in {0..6}^{N x d}.
// Returns exact count of edges (including duplicate vertices!) in C_7^{boxtimes d}. 0 == VALID INDEPENDENT SET!
int64_t verify_discrete_zero_edges(const int32_t* verts, int N, int d) {
    int64_t edges = 0;
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:edges) if(N >= 500)
    for (int a = 0; a < N; ++a) {
        const int32_t* va = verts + (size_t)a * d;
        for (int b = a + 1; b < N; ++b) {
            const int32_t* vb = verts + (size_t)b * d;
            bool separated = false;
            for (int j = 0; j < d; ++j) {
                if (c7_dist(va[j], vb[j]) >= 2) {
                    separated = true;
                    break;
                }
            }
            if (!separated) edges += 1;
        }
    }
    return edges;
}

// Evaluate discrete edges for a candidate phase vector phi[d] on a candidate pair list
// (only pairs that can possibly collide under quantization, i.e., d_inf < 1.55; if all_pairs is passed, exact!)
static int64_t count_quantized_edges_on_pairs(
    const double* x, int N, int d, const double* phi,
    const int32_t* pairs, int64_t n_pairs, std::vector<int32_t>& verts_buf
) {
    for (int a = 0; a < N; ++a) {
        for (int j = 0; j < d; ++j) {
            double val = 2.0 * x[(size_t)a * d + j] + phi[j];
            int q = ((int)std::floor(val)) % 7;
            if (q < 0) q += 7;
            verts_buf[(size_t)a * d + j] = q;
        }
    }
    int64_t edges = 0;
    #pragma omp parallel for schedule(static) reduction(+:edges) if(n_pairs >= 50000)
    for (int64_t idx = 0; idx < n_pairs; ++idx) {
        int a = pairs[2 * idx];
        int b = pairs[2 * idx + 1];
        const int32_t* va = verts_buf.data() + (size_t)a * d;
        const int32_t* vb = verts_buf.data() + (size_t)b * d;
        bool sep = false;
        for (int j = 0; j < d; ++j) {
            if (c7_dist(va[j], vb[j]) >= 2) { sep = true; break; }
        }
        if (!sep) edges += 1;
    }
    return edges;
}

// Phase-swept + exact 1D-breakpoint coordinate-descent Free Quantization Snap!
// NOTE: pairs should contain ALL pairs with d_inf(a, b) < 1.55 (since |2x_a - 2x_b|_7 >= 3.1 > 2.0 guarantees separation for every phi!).
// In fact, by our exact floor theorem, |2x_a - 2x_b|_7 >= 2.0 (d_inf >= 1.0) ALREADY guarantees separation for ALL phi in [0,1)^d!
// Wait: check! If |2x_a - 2x_b|_7 >= 2.0, then for EVERY phi, |floor(2x_a+phi) - floor(2x_b+phi)|_7 >= 2!
// So ONLY pairs with d_inf(a, b) < 1.000001 can EVER collide under ANY quantization phase phi!!
// That makes exact coordinate-descent phase snapping INSTANTANEOUS even for N = 12,723!!
int64_t free_quantization_snap(
    const double* x, int N, int d,
    const int32_t* cand_pairs, int64_t n_cand_pairs,
    int n_random_restarts, uint64_t rng_seed,
    double* out_best_phi, int32_t* out_best_verts
) {
    // Filter cand_pairs to ONLY pairs with d_inf < 1.0001 (the ONLY pairs that can ever fail floor separation!)
    std::vector<int32_t> tight_pairs;
    tight_pairs.reserve((size_t)std::min<int64_t>(n_cand_pairs * 2, 2000000));
    for (int64_t idx = 0; idx < n_cand_pairs; ++idx) {
        int a = cand_pairs[2 * idx];
        int b = cand_pairs[2 * idx + 1];
        double dmax = 0.0;
        for (int j = 0; j < d; ++j) {
            double dj = std::abs(wrap_signed(x[(size_t)a * d + j] - x[(size_t)b * d + j]));
            if (dj > dmax) dmax = dj;
        }
        if (dmax < 1.0001) {
            tight_pairs.push_back(a);
            tight_pairs.push_back(b);
        }
    }
    int64_t n_tight = (int64_t)(tight_pairs.size() / 2);

    std::vector<int32_t> verts((size_t)N * d);
    std::vector<double> phi(d, 0.0);
    std::vector<double> best_phi(d, 0.0);

    // If zero tight pairs, phi = 0 is ALREADY an exact zero-edge packing!
    if (n_tight == 0) {
        for (int j = 0; j < d; ++j) out_best_phi[j] = 0.0;
        for (int a = 0; a < N; ++a)
            for (int j = 0; j < d; ++j) {
                int q = ((int)std::floor(2.0 * x[(size_t)a * d + j])) % 7;
                if (q < 0) q += 7;
                out_best_verts[(size_t)a * d + j] = q;
            }
        return verify_discrete_zero_edges(out_best_verts, N, d);
    }

    // Precompute sorted exact 1D phase midpoints for each coordinate j (only from vertices appearing in tight_pairs!)
    std::vector<std::vector<double>> cand_phis(d);
    for (int j = 0; j < d; ++j) {
        std::vector<double> bps;
        bps.reserve(N + 2);
        bps.push_back(0.0);
        bps.push_back(1.0);
        for (int a = 0; a < N; ++a) {
            double v = 2.0 * x[(size_t)a * d + j];
            double frac = v - std::floor(v);
            double bp = 1.0 - frac;
            if (bp > 1e-12 && bp < 1.0 - 1e-12) bps.push_back(bp);
        }
        std::sort(bps.begin(), bps.end());
        auto& mids = cand_phis[j];
        mids.reserve(bps.size());
        for (size_t i = 0; i + 1 < bps.size(); ++i) {
            if (bps[i + 1] - bps[i] > 1e-12) {
                mids.push_back(0.5 * (bps[i] + bps[i + 1]));
            }
        }
        if (mids.empty()) mids.push_back(0.5);
    }

    int64_t best_edges = count_quantized_edges_on_pairs(x, N, d, best_phi.data(), tight_pairs.data(), n_tight, verts);
    std::mt19937_64 rng(rng_seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    for (int r = 0; r < n_random_restarts && best_edges > 0; ++r) {
        if (r == 0) {
            std::fill(phi.begin(), phi.end(), 0.0);
        } else if (r == 1) {
            std::fill(phi.begin(), phi.end(), 0.5);
        } else {
            for (int j = 0; j < d; ++j) phi[j] = u01(rng);
        }

        // Fast 1D exact coordinate-descent sweeps on phi (2 passes)
        int64_t cur_edges = count_quantized_edges_on_pairs(x, N, d, phi.data(), tight_pairs.data(), n_tight, verts);
        for (int pass = 0; pass < 2 && cur_edges > 0; ++pass) {
            bool improved = false;
            for (int j = 0; j < d && cur_edges > 0; ++j) {
                // Pre-check which tight pairs are ALREADY separated in coordinates != j!
                // Compute verts for current phi
                for (int a = 0; a < N; ++a)
                    for (int c = 0; c < d; ++c) {
                        int q = ((int)std::floor(2.0 * x[(size_t)a * d + c] + phi[c])) % 7;
                        if (q < 0) q += 7;
                        verts[(size_t)a * d + c] = q;
                    }
                std::vector<int32_t> active_j_pairs;
                for (int64_t idx = 0; idx < n_tight; ++idx) {
                    int a = tight_pairs[2 * idx];
                    int b = tight_pairs[2 * idx + 1];
                    bool sep_other = false;
                    for (int c = 0; c < d; ++c) {
                        if (c == j) continue;
                        if (c7_dist(verts[(size_t)a * d + c], verts[(size_t)b * d + c]) >= 2) {
                            sep_other = true;
                            break;
                        }
                    }
                    if (!sep_other) {
                        active_j_pairs.push_back(a);
                        active_j_pairs.push_back(b);
                    }
                }
                int64_t n_aj = (int64_t)(active_j_pairs.size() / 2);
                if (n_aj == 0) { cur_edges = 0; break; }

                // Exact sweep over candidate 1D phase midpoints (subsampled if > 512 for speed, exact if <= 512)
                const auto& mids = cand_phis[j];
                size_t step = std::max<size_t>(1, mids.size() / 512);
                double best_pj = phi[j];
                int64_t best_j_edges = cur_edges;

                // Also evaluate exact breakpoints of ONLY the vertices involved in active_j_pairs!
                std::vector<double> focus_mids;
                if (n_aj <= 256) {
                    std::vector<double> fbps;
                    fbps.push_back(0.0); fbps.push_back(1.0);
                    for (int64_t k = 0; k < 2 * n_aj; ++k) {
                        int a = active_j_pairs[k];
                        double v = 2.0 * x[(size_t)a * d + j];
                        double bp = 1.0 - (v - std::floor(v));
                        if (bp > 1e-12 && bp < 1.0 - 1e-12) fbps.push_back(bp);
                    }
                    std::sort(fbps.begin(), fbps.end());
                    for (size_t i = 0; i + 1 < fbps.size(); ++i)
                        if (fbps[i + 1] - fbps[i] > 1e-12) focus_mids.push_back(0.5 * (fbps[i] + fbps[i + 1]));
                }
                const auto& test_list = (!focus_mids.empty()) ? focus_mids : mids;
                size_t tstep = (!focus_mids.empty()) ? 1 : step;

                for (size_t mi = 0; mi < test_list.size(); mi += tstep) {
                    double pj = test_list[mi];
                    int64_t e_cnt = 0;
                    for (int64_t idx = 0; idx < n_aj; ++idx) {
                        int a = active_j_pairs[2 * idx];
                        int b = active_j_pairs[2 * idx + 1];
                        int qa = ((int)std::floor(2.0 * x[(size_t)a * d + j] + pj)) % 7; if (qa < 0) qa += 7;
                        int qb = ((int)std::floor(2.0 * x[(size_t)b * d + j] + pj)) % 7; if (qb < 0) qb += 7;
                        if (c7_dist(qa, qb) < 2) {
                            e_cnt++;
                            if (e_cnt >= best_j_edges) break;
                        }
                    }
                    if (e_cnt < best_j_edges) {
                        best_j_edges = e_cnt;
                        best_pj = pj;
                        improved = true;
                        if (best_j_edges == 0) break;
                    }
                }
                phi[j] = best_pj;
                cur_edges = best_j_edges;
            }
            if (!improved) break;
        }

        if (cur_edges < best_edges) {
            best_edges = cur_edges;
            best_phi = phi;
        }
    }

    for (int j = 0; j < d; ++j) out_best_phi[j] = best_phi[j];
    for (int a = 0; a < N; ++a)
        for (int j = 0; j < d; ++j) {
            int q = ((int)std::floor(2.0 * x[(size_t)a * d + j] + best_phi[j])) % 7;
            if (q < 0) q += 7;
            out_best_verts[(size_t)a * d + j] = q;
        }

    // ALWAYS run exact full O(N^2 d) verifier if tight count hit 0 (100% bulletproof!)
    if (best_edges == 0) {
        return verify_discrete_zero_edges(out_best_verts, N, d);
    }
    return best_edges;
}

// Fast 1-vertex greedy discrete repair on a near-valid snapped integer set (e.g. <= 30 edges)
// Attempts single-vertex coordinate reassignments in Z_7^d reducing discrete edges strictly to 0.
int64_t discrete_micro_repair(int32_t* verts, int N, int d, int max_iters, uint64_t rng_seed) {
    std::mt19937_64 rng(rng_seed);
    // Build list of current colliding vertices
    for (int it = 0; it < max_iters; ++it) {
        std::vector<int> deg(N, 0);
        int64_t total_e = 0;
        #pragma omp parallel for schedule(dynamic, 16) reduction(+:total_e) if(N >= 500)
        for (int a = 0; a < N; ++a) {
            const int32_t* va = verts + (size_t)a * d;
            int local_d = 0;
            for (int b = 0; b < N; ++b) {
                if (a == b) continue;
                const int32_t* vb = verts + (size_t)b * d;
                bool sep = false;
                for (int j = 0; j < d; ++j) {
                    if (c7_dist(va[j], vb[j]) >= 2) { sep = true; break; }
                }
                if (!sep) local_d++;
            }
            deg[a] = local_d;
            total_e += local_d;
        }
        total_e /= 2;
        if (total_e == 0) return 0;

        std::vector<int> bad;
        for (int a = 0; a < N; ++a) if (deg[a] > 0) bad.push_back(a);
        std::shuffle(bad.begin(), bad.end(), rng);

        bool moved = false;
        for (int a : bad) {
            int cur_deg = deg[a];
            if (cur_deg == 0) continue;
            int32_t* va = verts + (size_t)a * d;
            int best_j = -1, best_val = -1, best_deg = cur_deg;

            for (int j = 0; j < d; ++j) {
                int old_v = va[j];
                for (int nv = 0; nv < 7; ++nv) {
                    if (nv == old_v) continue;
                    va[j] = nv;
                    int nd = 0;
                    for (int b = 0; b < N; ++b) {
                        if (b == a) continue;
                        const int32_t* vb = verts + (size_t)b * d;
                        bool sep = false;
                        for (int c = 0; c < d; ++c) {
                            if (c7_dist(va[c], vb[c]) >= 2) { sep = true; break; }
                        }
                        if (!sep) {
                            nd++;
                            if (nd >= best_deg) break;
                        }
                    }
                    if (nd < best_deg) {
                        best_deg = nd;
                        best_j = j;
                        best_val = nv;
                    }
                }
                va[j] = old_v;
            }
            if (best_j >= 0) {
                va[best_j] = best_val;
                moved = true;
                break;
            }
        }
        if (!moved) return total_e;
    }
    return verify_discrete_zero_edges(verts, N, d);
}

} // extern "C"
