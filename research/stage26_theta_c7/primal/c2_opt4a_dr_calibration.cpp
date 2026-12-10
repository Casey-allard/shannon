/*
 * Stage 26 Cycle 2 — Option 4A Calibration & Exact Global Z_d Phase-Field Engine:
 *   Exact Feasibility Equivalence:
 *     A binary indicator f in B_M = {f in {0,1}^{7^d} : sum f = M} is an EXACT independent set
 *     of C_7^d IF AND ONLY IF f lies inside the convex Lovasz active-spectrum ellipsoid:
 *         C_Lov(M) = { f : hat(f)(0) = M,  sum_{xi in A_d \ {0}} phi_7(xi) |hat(f)(xi)|^2 <= M*(theta^d - M) },
 *     because for ANY f in B_M:
 *         sum_{xi in A_d \ {0}} phi_7(xi) |hat(f)(xi)|^2 = M*(theta^d - M) + 2*theta^d * sum_{e in E(f)} u_1^{wt(e)}!
 *
 *   We solve B_M cap C_Lov(M) via Elser's RRR (Reflect-Reflect-Relax) / Douglas-Rachford
 *   using exact O(d * 7^d) radix-7 complex FFTs + exact 1D bisection projection onto C_Lov(M),
 *   plus exact A_{C_7^d} edge-zeroing variant, calibrated from PURE RANDOM NOISE on d=3 (33),
 *   d=4 (108), d=5 (367 -> 368!).
 *
 * Asymptotic Litmus Test:
 *   If this succeeds, it moves 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward by
 *   finding global non-local independent sets directly in C_7^d (d=5: 368, d=6: 1198, d=7: 3904)
 *   via exact global radix-7 Fourier ellipsoid projection (bypassing Cycle 1's >=32% local
 *   critical-nucleus barrier and hyperstatic jamming).
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double THETA_C7 = 7.0 * 0.90096886790241912624 / (1.0 + 0.90096886790241912624);
// Exact 1D Lovasz normalized eigenvalues phi_7(k) = (1 + cos(2pi k / 7)/cos(pi/7)) / (1 + sec(pi/7)):
// k=0: 1.0, k=1,6: 0.80193773580483825, k=2,5: 0.35689586789220945, k=3,4: 0.0
static double PHI1[7];
static double U1;
static double COS7[7][7], SIN7[7][7];

void init_tables() {
    double c1 = std::cos(PI / 7.0);
    U1 = 1.0 / (2.0 * c1);
    double denom = 1.0 + 1.0 / c1;
    for (int k = 0; k < 7; ++k) {
        double val = (1.0 + std::cos(2.0 * PI * k / 7.0) / c1) / denom;
        if (k == 3 || k == 4) val = 0.0;
        PHI1[k] = val;
        for (int n = 0; n < 7; ++n) {
            double ang = 2.0 * PI * (k * n % 7) / 7.0;
            COS7[k][n] = std::cos(ang);
            SIN7[k][n] = std::sin(ang);
        }
    }
}

// Fast d-dimensional in-place radix-7 DFT (sign = -1 for forward, +1 for inverse with 1/N scaling)
void fft_radix7(int d, int N, std::vector<double>& re, std::vector<double>& im, bool inverse) {
    int stride = 1;
    double sgn = inverse ? 1.0 : -1.0;
    for (int ax = 0; ax < d; ++ax) {
        int block = stride * 7;
        int nblocks = N / block;
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int b = 0; b < nblocks; ++b) {
            int base = b * block;
            for (int off = 0; off < stride; ++off) {
                double xr[7], xi[7];
                int idx = base + off;
                for (int n = 0; n < 7; ++n) {
                    xr[n] = re[idx + n * stride];
                    xi[n] = im[idx + n * stride];
                }
                for (int k = 0; k < 7; ++k) {
                    double sr = xr[0], si = xi[0];
                    for (int n = 1; n < 7; ++n) {
                        double c = COS7[k][n];
                        double s = sgn * SIN7[k][n];
                        sr += xr[n] * c - xi[n] * s;
                        si += xr[n] * s + xi[n] * c;
                    }
                    re[idx + k * stride] = sr;
                    im[idx + k * stride] = si;
                }
            }
        }
        stride = block;
    }
    if (inverse) {
        double invN = 1.0 / (double)N;
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int i = 0; i < N; ++i) {
            re[i] *= invN;
            im[i] *= invN;
        }
    }
}

// Separable 1D box convolution: computes closed-neighborhood sum (N[f])(x) = sum_{y in N[x]} f(y) in O(d * 7^d)!
void box_convolve(int d, int N, const std::vector<double>& f, std::vector<double>& out) {
    out = f;
    std::vector<double> tmp(N);
    int stride = 1;
    for (int ax = 0; ax < d; ++ax) {
        int block = stride * 7;
        int nblocks = N / block;
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int b = 0; b < nblocks; ++b) {
            int base = b * block;
            for (int off = 0; off < stride; ++off) {
                int idx = base + off;
                for (int n = 0; n < 7; ++n) {
                    int nm = (n == 0) ? 6 : (n - 1);
                    int np = (n == 6) ? 0 : (n + 1);
                    tmp[idx + n * stride] = out[idx + nm * stride] + out[idx + n * stride] + out[idx + np * stride];
                }
            }
        }
        out.swap(tmp);
        stride = block;
    }
}

// Exact edge count of binary indicator xA (in {0,1}^N) using separable box convolution!
// sum_x xA[x] * (box(xA)[x] - 1) = 2 * |E(xA)|
int count_edges_binary(int d, int N, const std::vector<double>& xA, std::vector<double>& cov) {
    box_convolve(d, N, xA, cov);
    long long s = 0;
    for (int i = 0; i < N; ++i) {
        if (xA[i] > 0.5) s += (long long)std::llround(cov[i]) - 1;
    }
    return (int)(s / 2);
}

// Fast greedy peeling of binary candidate xA to get an exact 0-conflict independent set!
int peel_binary(int d, int N, const std::vector<double>& xA) {
    std::vector<int> pts;
    pts.reserve(2000);
    for (int i = 0; i < N; ++i) if (xA[i] > 0.5) pts.push_back(i);
    int m = (int)pts.size();
    std::vector<std::array<uint8_t, 8>> dig(m);
    for (int i = 0; i < m; ++i) {
        int tmp = pts[i];
        for (int c = 0; c < d; ++c) { dig[i][c] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    std::vector<std::vector<int>> adj(m);
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            bool cl = true;
            for (int c = 0; c < d; ++c) {
                int df = (int)dig[i][c] - (int)dig[j][c];
                if (df < 0) df += 7;
                if (df >= 2 && df <= 5) { cl = false; break; }
            }
            if (cl) { adj[i].push_back(j); adj[j].push_back(i); }
        }
    }
    std::vector<int> deg(m);
    for (int i = 0; i < m; ++i) deg[i] = (int)adj[i].size();
    std::vector<uint8_t> alive(m, 1);
    int cnt = 0;
    while (true) {
        int bi = -1, bd = 1e9;
        for (int i = 0; i < m; ++i) if (alive[i] && deg[i] < bd) { bd = deg[i]; bi = i; }
        if (bi < 0) break;
        cnt++;
        alive[bi] = 0;
        for (int nb : adj[bi]) {
            if (alive[nb]) {
                alive[nb] = 0;
                for (int w : adj[nb]) if (alive[w]) deg[w]--;
            }
        }
    }
    return cnt;
}

// Exact Euclidean projection onto B_M = {f in {0,1}^N : sum f = M} (keep top-M entries!)
void proj_BM(int N, int M, const std::vector<double>& z, std::vector<double>& xA, std::vector<int>& idx_buf) {
    std::iota(idx_buf.begin(), idx_buf.end(), 0);
    std::nth_element(idx_buf.begin(), idx_buf.begin() + M, idx_buf.end(),
                     [&](int a, int b) { return z[a] > z[b]; });
    std::fill(xA.begin(), xA.end(), 0.0);
    for (int i = 0; i < M; ++i) xA[idx_buf[i]] = 1.0;
}

// Exact Euclidean projection onto convex Lovasz active-spectrum ellipsoid C_Lov(M):
//   hat(f)(0) = M,  sum_{xi in A_d \ {0}} phi_7(xi) |hat(f)(xi)|^2 <= R_target!
// Note: by Parseval, ||f - z||_2^2 = (1/N) sum_xi |hat(f)(xi) - hat(z)(xi)|^2,
// so the exact Euclidean projection in physical space IS the exact weighted projection in Fourier space!
void proj_CLov(int d, int N, int M, double R_target,
               const std::vector<double>& phi, const std::vector<int>& active_idx,
               const std::vector<double>& z, std::vector<double>& xB,
               std::vector<double>& re, std::vector<double>& im) {
    re = z;
    std::fill(im.begin(), im.end(), 0.0);
    fft_radix7(d, N, re, im, false);

    // Pin DC mode hat(f)(0) = M!
    re[0] = (double)M;
    im[0] = 0.0;

    // Compute current active energy S(0) = sum_{xi in A_d \ {0}} phi[xi] * |hat(z)[xi]|^2
    double cur_E = 0.0;
    for (int xi : active_idx) {
        cur_E += phi[xi] * (re[xi] * re[xi] + im[xi] * im[xi]);
    }
    if (cur_E > R_target) {
        // Bisection on mu > 0 so sum_{xi} phi[xi] * |z_xi|^2 / (1 + mu * phi[xi])^2 = R_target!
        double lo = 0.0, hi = 1.0;
        auto eval_mu = [&](double mu) -> double {
            double s = 0.0;
            for (int xi : active_idx) {
                double p = phi[xi];
                double denom = 1.0 + mu * p;
                s += p * (re[xi] * re[xi] + im[xi] * im[xi]) / (denom * denom);
            }
            return s;
        };
        while (eval_mu(hi) > R_target && hi < 1e14) hi *= 4.0;
        for (int it = 0; it < 36; ++it) {
            double mid = 0.5 * (lo + hi);
            if (eval_mu(mid) > R_target) lo = mid; else hi = mid;
        }
        double mu = hi;
        for (int xi : active_idx) {
            double scale = 1.0 / (1.0 + mu * phi[xi]);
            re[xi] *= scale;
            im[xi] *= scale;
        }
    }
    fft_radix7(d, N, re, im, true);
    xB = re;
}

// Run Elser RRR on B_M cap C_Lov(M) from pure random noise!
// mode 0: standard RRR (xA = P_BM(z), xB = P_CLov(2*xA - z), z += beta*(xB - xA))
// mode 1: reversed RRR (xB = P_CLov(z), xA = P_BM(2*xB - z), z += beta*(xA - xB))
// mode 2: RRR with tight R_target = r_scale * M*(theta^d - M) + mild edge-gradient kick!
struct DRResult {
    int d, M;
    int min_edges;
    int best_peeled;
    int solve_iter;
    double best_act_ratio;
};

DRResult run_rrr(int d, int M, int max_iters, double beta, double r_scale, int mode, uint64_t seed) {
    int N = 1;
    for (int i = 0; i < d; ++i) N *= 7;
    std::vector<double> phi(N, 1.0);
    std::vector<int> active_idx;
    for (int xi = 0; xi < N; ++xi) {
        int tmp = xi;
        double p = 1.0;
        for (int ax = 0; ax < d; ++ax) {
            p *= PHI1[tmp % 7];
            tmp /= 7;
        }
        phi[xi] = p;
        if (xi > 0 && p > 0.0) active_idx.push_back(xi);
    }

    double th_d = std::pow(THETA_C7, d);
    double R_exact = (double)M * (th_d - (double)M);
    double R_target = r_scale * R_exact;

    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss(0.0, 1.0);
    std::vector<double> z(N), xA(N), xB(N), refl(N), re(N), im(N), cov(N);
    std::vector<int> idx_buf(N);

    // Pure random white-noise initialization around mean M/N (ZERO seeds!)
    double mean = (double)M / (double)N;
    for (int i = 0; i < N; ++i) z[i] = mean + 0.15 * gauss(rng);

    int min_edges = 1e9;
    int best_peeled = 0;
    int solve_iter = -1;
    double best_act_ratio = 1e9;

    for (int it = 0; it < max_iters; ++it) {
        if (mode == 0) {
            proj_BM(N, M, z, xA, idx_buf);
            for (int i = 0; i < N; ++i) refl[i] = 2.0 * xA[i] - z[i];
            proj_CLov(d, N, M, R_target, phi, active_idx, refl, xB, re, im);
            for (int i = 0; i < N; ++i) z[i] += beta * (xB[i] - xA[i]);
        } else {
            proj_CLov(d, N, M, R_target, phi, active_idx, z, xB, re, im);
            for (int i = 0; i < N; ++i) refl[i] = 2.0 * xB[i] - z[i];
            proj_BM(N, M, refl, xA, idx_buf);
            for (int i = 0; i < N; ++i) z[i] += beta * (xA[i] - xB[i]);
        }

        // Check exact edges of xA every iteration (fast separable O(d * N)!)
        int e = count_edges_binary(d, N, xA, cov);
        if (e < min_edges) {
            min_edges = e;
            if (e == 0) {
                best_peeled = M;
                solve_iter = it;
                break;
            }
            if (e <= M * 3) {
                int pl = peel_binary(d, N, xA);
                if (pl > best_peeled) best_peeled = pl;
            }
        }
    }
    return {d, M, min_edges, best_peeled, solve_iter, best_act_ratio};
}

int main() {
    omp_set_num_threads(12);
    init_tables();
    std::printf("=== Stage 26 Cycle 2 — Option 4A Calibration: Exact B_M cap C_Lov(M) Elser RRR ===\n");
    std::printf("  theta(C_7) = %.10f, u_1 = %.10f\n", THETA_C7, U1);
    std::fflush(stdout);

    struct TestCase { int d; int M; int iters; int trials; };
    std::vector<TestCase> cases = {
        {3, 33, 600, 6},
        {4, 105, 800, 4},
        {4, 108, 1200, 6},
        {5, 355, 800, 3},
        {5, 367, 1500, 4},
        {5, 368, 1500, 4}
    };

    for (const auto& tc : cases) {
        std::printf("\n--- Calibrating d=%d, M=%d (theta^d = %.2f, R_exact = %.1f) ---\n",
                    tc.d, tc.M, std::pow(THETA_C7, tc.d), tc.M * (std::pow(THETA_C7, tc.d) - tc.M));
        std::fflush(stdout);
        for (int mode : {0, 1}) {
            for (double beta : {0.5, 0.8}) {
                int best_e = 1e9, best_p = 0, solved = 0, first_it = -1;
                for (int tr = 0; tr < tc.trials; ++tr) {
                    auto r = run_rrr(tc.d, tc.M, tc.iters, beta, 1.0, mode, 260200ULL + tc.d * 1000 + tc.M * 7 + mode * 100 + tr * 13);
                    if (r.min_edges < best_e) best_e = r.min_edges;
                    if (r.best_peeled > best_p) best_p = r.best_peeled;
                    if (r.min_edges == 0) {
                        solved++;
                        if (first_it < 0 || r.solve_iter < first_it) first_it = r.solve_iter;
                    }
                }
                std::printf("  mode=%d beta=%.1f (%d tr x %d it): solved=%d/%d (iter=%d), min_edges=%5d, best_peeled=%3d (rate=%.5f)\n",
                            mode, beta, tc.trials, tc.iters, solved, tc.trials, first_it, best_e, best_p,
                            best_p > 0 ? std::pow((double)best_p, 1.0 / tc.d) : 0.0);
                std::fflush(stdout);
            }
        }
    }
    return 0;
}
