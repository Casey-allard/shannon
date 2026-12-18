/*
 * Stage 26 Cycle 2 — Option 4A Upgraded Engine:
 *   Dual-Channel Motzkin-Straus + Annealed Lovasz Z_d Global Phase-Field ADMM / Spectral-Proximal Solver.
 *
 * Motivation (from c2_opt4a_dr_calibration):
 *   Pure B_M cap C_Lov(M) solved d=3 (33) from white noise in 316 iters, but stalled at
 *   min_edges=25 (d=4) and min_edges=310 (d=5) because K_1^{otimes d} weights weight-d edges
 *   by u_1^d = 0.555^d -> 0, hiding ~303 weight-5 edges inside R_exact!
 *
 * Fix:
 *   Optimize the EXACT Motzkin-Straus + Annealed Lovasz phase-field functional on [0, 1]^{7^d}:
 *       L(f) = -sum_x f(x) + (rho/2) <f, A_{C_7^d} f> + (alpha(t)/2) <f, (K_1^{otimes d} - I) f>
 *              + (gamma(t)/2) sum_x f(x)(1 - f(x))
 *   using TWO global non-local update modes:
 *     (A) Spectral-Proximal ADMM (exact global radix-7 Fourier inversion of (I + tau*Q)^{-1} + [0,1] box prox!)
 *     (B) Separable O(d * 7^d) Accelerated Momentum Projected Gradient (Nesterov / Frank-Wolfe)
 *   initialized from CHIRAL Z_d-BANDLIMITED Lovasz-spectrum wave fields (preserving exact
 *   chiral complex phases on Z_d!), followed by exact conflict-free peeling + (1,2)-swap polish!
 *
 * Asymptotic Litmus Test:
 *   If this succeeds, it moves 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward by
 *   condensing global chiral Z_d-coherent wave fields directly into exact 0-conflict independent
 *   sets beating 368 (d=5), 1,198 (d=6), or 3,904 (d=7), bypassing Cycle 1's >=32% local nucleus wall.
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double CERT_LB = 3.258840066218353;
static double U1, COS7[7][7], SIN7[7][7], EIG_A1[7], EIG_K1[7], PHI1[7];

void init_tables() {
    double c1 = std::cos(PI / 7.0);
    U1 = 1.0 / (2.0 * c1);
    double denom = 1.0 + 1.0 / c1;
    for (int k = 0; k < 7; ++k) {
        EIG_A1[k] = 1.0 + 2.0 * std::cos(2.0 * PI * k / 7.0); // 1D closed-neighborhood eig (I + A_{C_7})
        EIG_K1[k] = 1.0 + 2.0 * U1 * std::cos(2.0 * PI * k / 7.0);
        if (k == 3 || k == 4) EIG_K1[k] = 0.0;
        PHI1[k] = EIG_K1[k] / denom;
        for (int n = 0; n < 7; ++n) {
            double ang = 2.0 * PI * (k * n % 7) / 7.0;
            COS7[k][n] = std::cos(ang);
            SIN7[k][n] = std::sin(ang);
        }
    }
}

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

// Separable 1D symmetric 3-tap convolution: kernel [w, 1, w] along each axis mod 7
void conv3_sep(int d, int N, double w, const std::vector<double>& f, std::vector<double>& out, std::vector<double>& tmp) {
    out = f;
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
                    tmp[idx + n * stride] = out[idx + n * stride] + w * (out[idx + nm * stride] + out[idx + np * stride]);
                }
            }
        }
        out.swap(tmp);
        stride = block;
    }
}

// Fast exact rounding + conflict-free maximal extraction + (1,2)-swap polish directly on Z_7^d!
// Uses exact O(3^d) neighbor iteration per accepted vertex on the 7^d grid!
struct PolishResult {
    int raw_indep;
    int polished_indep;
    int verified;
};

PolishResult extract_and_polish(int d, int N, const std::vector<double>& field, bool do_swap) {
    // Sort vertices with field[x] > 0.05 descending (or top min(N, 8*expected) vertices!)
    std::vector<int> cands;
    cands.reserve(N);
    for (int i = 0; i < N; ++i) if (field[i] > 0.02) cands.push_back(i);
    if ((int)cands.size() < std::min(N, 5000)) {
        cands.resize(N);
        std::iota(cands.begin(), cands.end(), 0);
    }
    std::sort(cands.begin(), cands.end(), [&](int a, int b) { return field[a] > field[b]; });

    // Precompute 3^d shift offsets as digit tuples
    int n_nbr = 1;
    for (int i = 0; i < d; ++i) n_nbr *= 3;
    std::vector<std::array<uint8_t, 8>> shifts(n_nbr);
    int dvals[3] = {0, 1, 6};
    for (int m = 0; m < n_nbr; ++m) {
        int tmp = m;
        for (int ax = 0; ax < d; ++ax) { shifts[m][ax] = (uint8_t)dvals[tmp % 3]; tmp /= 3; }
    }
    auto for_neighbors = [&](int x, auto&& fn) {
        uint8_t dig[8];
        int tmp = x;
        for (int ax = 0; ax < d; ++ax) { dig[ax] = (uint8_t)(tmp % 7); tmp /= 7; }
        for (int m = 1; m < n_nbr; ++m) {
            int y = 0;
            for (int ax = d - 1; ax >= 0; --ax) {
                int s = dig[ax] + shifts[m][ax];
                if (s >= 7) s -= 7;
                y = y * 7 + s;
            }
            fn(y);
        }
    };

    std::vector<uint8_t> inS(N, 0);
    std::vector<int> ccnt(N, 0);
    std::vector<int> S_list;
    for (int x : cands) {
        if (ccnt[x] == 0) {
            inS[x] = 1;
            S_list.push_back(x);
            for_neighbors(x, [&](int y) { ccnt[y]++; });
        }
    }
    // Check if any remaining vertices in Z_7^d are uncovered (deg=0)
    for (int x = 0; x < N; ++x) {
        if (!inS[x] && ccnt[x] == 0) {
            inS[x] = 1;
            S_list.push_back(x);
            for_neighbors(x, [&](int y) { ccnt[y]++; });
        }
    }
    int raw_sz = (int)S_list.size();

    // Quick exact (1,2)-swap polish (optional, fast for d <= 6!)
    if (do_swap && d <= 6) {
        for (int pass = 0; pass < 40; ++pass) {
            bool imp = false;
            for (int x = 0; x < N; ++x) {
                if (!inS[x]) continue;
                std::vector<int> free1;
                for_neighbors(x, [&](int y) { if (ccnt[y] == 1) free1.push_back(y); });
                if (free1.size() < 2) continue;
                int a1 = -1, a2 = -1;
                for (size_t i = 0; i < free1.size() && a1 < 0; ++i) {
                    uint8_t di[8]; int ti = free1[i];
                    for (int ax = 0; ax < d; ++ax) { di[ax] = (uint8_t)(ti % 7); ti /= 7; }
                    for (size_t j = i + 1; j < free1.size(); ++j) {
                        int tj = free1[j];
                        bool adj = true;
                        for (int ax = 0; ax < d; ++ax) {
                            int df = (int)di[ax] - (tj % 7); tj /= 7;
                            if (df < 0) df += 7;
                            if (df >= 2 && df <= 5) { adj = false; break; }
                        }
                        if (!adj) { a1 = free1[i]; a2 = free1[j]; break; }
                    }
                }
                if (a1 >= 0) {
                    inS[x] = 0;
                    for_neighbors(x, [&](int y) { ccnt[y]--; });
                    for (int add : {a1, a2}) {
                        inS[add] = 1;
                        for_neighbors(add, [&](int y) { ccnt[y]++; });
                    }
                    // Also greedily add any other free vertex created!
                    for_neighbors(x, [&](int y) {
                        if (!inS[y] && ccnt[y] == 0) {
                            inS[y] = 1;
                            for_neighbors(y, [&](int z) { ccnt[z]++; });
                        }
                    });
                    imp = true;
                }
            }
            if (!imp) break;
        }
    }

    // Exact zero-conflict verification!
    int final_sz = 0;
    int bad = 0;
    for (int x = 0; x < N; ++x) {
        if (inS[x]) {
            final_sz++;
            if (ccnt[x] != 0) bad++;
        }
    }
    return {raw_sz, final_sz, (bad == 0 ? final_sz : -1)};
}

// Initialize chiral Z_d-bandlimited Lovasz-spectrum wave field (exact random complex phases on {0,+-3}^d + odd-n3 modes!)
void init_chiral_zd_wave(int d, int N, std::vector<double>& f, int init_type, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss(0.0, 1.0);
    if (init_type == 0) {
        // Pure white noise around Lovasz density (3.3177/7)^d
        double p0 = std::pow(3.3176672 / 7.0, d);
        for (int i = 0; i < N; ++i) f[i] = std::clamp(p0 + 0.08 * gauss(rng), 0.0, 1.0);
        return;
    }
    // Chiral Z_d-bandlimited wave: exact conjugate symmetry hat(f)(-xi) = conj(hat(f)(xi))!
    std::vector<double> re(N, 0.0), im(N, 0.0);
    double M_est = std::pow(3.3176672, d);
    re[0] = M_est;
    double a_star = 0.554958132; // Lovasz optimal 1D power parameter on {+-3}!
    for (int xi = 1; xi < N; ++xi) {
        // Compute -xi mod 7
        int neg_xi = 0, tmp = xi, p7 = 1;
        int n3 = 0, n12 = 0;
        for (int ax = 0; ax < d; ++ax) {
            int g = tmp % 7; tmp /= 7;
            if (g == 3 || g == 4) n3++;
            else if (g != 0) n12++;
            int ng = (g == 0) ? 0 : (7 - g);
            neg_xi += ng * p7;
            p7 *= 7;
        }
        if (xi > neg_xi) continue; // enforce Hermitian conjugate symmetry!
        if (n3 == 0) continue;     // ZERO active spectrum A_d \ {0}!
        double amp = 0.0;
        if (init_type == 1) {
            // Pure {0, +-3}^d Lovasz-profile chiral wave!
            if (n12 == 0) amp = M_est * std::sqrt(std::pow(a_star, n3)) * 0.35;
        } else {
            // Odd-n3 carrier wave (Thm S26-C1!) biased toward negative eigenvalues of A_{C_7^d}!
            if (n3 % 2 == 1) {
                double w_n12 = std::pow(0.25, n12);
                amp = M_est * std::sqrt(std::pow(a_star, n3) * w_n12) * 0.15;
            }
        }
        if (amp > 0.0) {
            double phi = 2.0 * PI * ((double)(rng() & 0xFFFFFF) / (double)0x1000000);
            double r = amp * (0.5 + 0.5 * std::fabs(gauss(rng)));
            re[xi] = r * std::cos(phi);
            im[xi] = r * std::sin(phi);
            re[neg_xi] = re[xi];
            im[neg_xi] = -im[xi];
        }
    }
    fft_radix7(d, N, re, im, true);
    // Normalize into [0, 1] centered around p0
    double mn = *std::min_element(re.begin(), re.end());
    double mx = *std::max_element(re.begin(), re.end());
    double span = (mx - mn > 1e-12) ? (mx - mn) : 1.0;
    for (int i = 0; i < N; ++i) f[i] = 0.25 * (re[i] - mn) / span;
}

// Solver 1: Annealed Dual-Channel Motzkin-Straus + Lovasz Spectral-Proximal ADMM on [0, 1]^{7^d}!
// Uses EXACT global radix-7 Fourier inversion of (I + tau*Q)^{-1} coupled with [0, 1] box + binary double-well!
PolishResult run_spectral_admm(int d, int N, int n_iters, int init_type, double alpha0, double rho_max, uint64_t seed) {
    // Precompute exact diagonal Fourier eigenvalues of A_{C_7^d} and (K_1^{otimes d} - I)
    std::vector<double> lamA(N), lamK(N);
    double min_lamA = 1e18;
    for (int xi = 0; xi < N; ++xi) {
        int tmp = xi;
        double eA = 1.0, eK = 1.0;
        for (int ax = 0; ax < d; ++ax) {
            int g = tmp % 7; tmp /= 7;
            eA *= EIG_A1[g];
            eK *= EIG_K1[g];
        }
        lamA[xi] = eA - 1.0;
        lamK[xi] = eK - 1.0;
        if (lamA[xi] < min_lamA) min_lamA = lamA[xi];
    }

    std::vector<double> f(N), g_vec(N), u_dual(N, 0.0), re(N), im(N);
    init_chiral_zd_wave(d, N, f, init_type, seed);
    g_vec = f;

    // ADMM splitting:
    //   min_{f, g}  -sum f + (rho/2)<f, A f> + (alpha/2)<f, (K-I) f>  + I_{[0,1]^N}(g) - (gamma/2)||g||^2
    //   s.t. f = g
    // f-update (EXACT GLOBAL FOURIER INVERSE!):
    //   (rho*A + alpha*(K-I) + sigma*I) f = 1 + sigma*(g - u)
    // Choose ADMM penalty sigma > rho * |min_lamA| + alpha + 1.0 so the matrix is STRICTLY SPD!
    for (int it = 0; it < n_iters; ++it) {
        double frac = (double)it / (double)n_iters;
        double rho = 0.25 + (rho_max - 0.25) * frac * frac;
        double alpha = alpha0 * (1.0 - frac) * (1.0 - frac); // anneal Lovasz guidance high -> 0!
        double gamma = 0.15 * frac;                          // gentle binary sharpening
        double sigma = rho * std::fabs(min_lamA) + alpha + 2.5;

        // RHS for f-update: 1.0 + sigma*(g - u)
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int i = 0; i < N; ++i) {
            re[i] = 1.0 + sigma * (g_vec[i] - u_dual[i]);
            im[i] = 0.0;
        }
        fft_radix7(d, N, re, im, false);
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int xi = 0; xi < N; ++xi) {
            double denom = rho * lamA[xi] + alpha * lamK[xi] + sigma;
            double inv = 1.0 / denom;
            re[xi] *= inv;
            im[xi] *= inv;
        }
        fft_radix7(d, N, re, im, true);
        f = re;

        // g-update: min_{g in [0,1]} (sigma/2)(g - (f+u))^2 - (gamma/2) g^2
        // => g = clamp( sigma*(f+u) / (sigma - gamma), 0, 1 )
        double gscale = sigma / (sigma - gamma);
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int i = 0; i < N; ++i) {
            double v = gscale * (f[i] + u_dual[i]);
            if (v < 0.0) v = 0.0;
            else if (v > 1.0) v = 1.0;
            g_vec[i] = v;
            u_dual[i] += f[i] - v;
        }
    }
    return extract_and_polish(d, N, g_vec, true);
}

// Solver 2: Fast Separable O(d * 7^d) Accelerated Mirror/Projected Gradient on Motzkin-Straus + Annealed Lovasz!
// (10x faster per iteration than FFT -> allows 1,500+ global phase-field steps even in d=6, 7!)
PolishResult run_fast_phase_field(int d, int N, int n_iters, int init_type, double alpha0, double rho_max, uint64_t seed) {
    std::vector<double> f(N), v(N, 0.0), convA(N), convK(N), tmp(N);
    init_chiral_zd_wave(d, N, f, init_type, seed);

    // Step size tuned to 1 / L_eff where max eigenvalue of A is 3^d - 1!
    double L_A = std::pow(3.0, d);
    double L_K = std::pow(1.0 + 2.0 * U1, d);
    for (int it = 0; it < n_iters; ++it) {
        double frac = (double)it / (double)n_iters;
        double rho = 0.35 + (rho_max - 0.35) * frac;
        double alpha = alpha0 * (1.0 - frac) * (1.0 - frac);
        conv3_sep(d, N, 1.0, f, convA, tmp);
        if (alpha > 1e-6) conv3_sep(d, N, U1, f, convK, tmp);

        // Adaptive step size using local/spectral Lipschitz bound (normalize by max_grad so early phase moves fast!)
        double max_g = 1e-12;
        #pragma omp parallel for reduction(max:max_g) schedule(static) if(N >= 16807)
        for (int i = 0; i < N; ++i) {
            double grad = -1.0 + rho * (convA[i] - f[i]);
            if (alpha > 1e-6) grad += alpha * (convK[i] - f[i]);
            double ag = std::fabs(grad);
            if (ag > max_g) max_g = ag;
        }
        double lr = std::min(0.18 / (0.1 + max_g * 0.25), 2.5 / (rho * L_A * 0.08 + alpha * L_K * 0.08 + 1.0));
        double mom = 0.80;
        #pragma omp parallel for schedule(static) if(N >= 16807)
        for (int i = 0; i < N; ++i) {
            double grad = -1.0 + rho * (convA[i] - f[i]);
            if (alpha > 1e-6) grad += alpha * (convK[i] - f[i]);
            v[i] = mom * v[i] - lr * grad;
            double nf = f[i] + v[i];
            if (nf <= 0.0) { nf = 0.0; v[i] = 0.0; }
            else if (nf >= 1.0) { nf = 1.0; v[i] = 0.0; }
            f[i] = nf;
        }
    }
    return extract_and_polish(d, N, f, true);
}

int main() {
    omp_set_num_threads(12);
    init_tables();
    std::printf("=== Stage 26 Cycle 2 — Option 4A: Motzkin-Straus + Annealed Lovasz Global Phase-Field ===\n");
    std::fflush(stdout);

    // Calibrate on d=3 (alpha=33), d=4 (alpha=108), d=5 (Gate=368), and test d=6 (Gate=1,198)!
    struct Cfg { int d; int admm_it; int pf_it; int trials; };
    std::vector<Cfg> cfgs = {
        {3, 250, 400, 6},
        {4, 300, 500, 6},
        {5, 300, 600, 6},
        {6, 200, 500, 4}
    };

    for (const auto& c : cfgs) {
        int N = 1;
        for (int i = 0; i < c.d; ++i) N *= 7;
        int gate = (int)std::ceil(std::pow(CERT_LB, c.d));
        std::printf("\n--- d=%d (N=%d, Asymptotic Gate=%d, 3.25884^%d=%.2f) ---\n",
                    c.d, N, gate, c.d, std::pow(CERT_LB, c.d));
        std::fflush(stdout);

        for (int init_t : {0, 1, 2}) {
            const char* iname = (init_t == 0) ? "white_noise" : ((init_t == 1) ? "chiral_Z3" : "odd_n3_S26C1");
            int best_admm_raw = 0, best_admm_pol = 0;
            int best_pf_raw = 0, best_pf_pol = 0;
            for (int tr = 0; tr < c.trials; ++tr) {
                double a0 = (tr % 2 == 0) ? 1.5 : 0.0; // compare WITH Lovasz vs pure Motzkin-Straus!
                auto ra = run_spectral_admm(c.d, N, c.admm_it, init_t, a0, 1.35, 300000ULL + c.d * 1000 + init_t * 100 + tr);
                if (ra.raw_indep > best_admm_raw) best_admm_raw = ra.raw_indep;
                if (ra.verified > best_admm_pol) best_admm_pol = ra.verified;

                auto rp = run_fast_phase_field(c.d, N, c.pf_it, init_t, a0, 1.35, 400000ULL + c.d * 1000 + init_t * 100 + tr);
                if (rp.raw_indep > best_pf_raw) best_pf_raw = rp.raw_indep;
                if (rp.verified > best_pf_pol) best_pf_pol = rp.verified;
            }
            std::printf("  init=%-13s | ADMM: raw=%4d, pol=%4d (%.5f) | FastPF: raw=%4d, pol=%4d (%.5f) %s\n",
                        iname, best_admm_raw, best_admm_pol, std::pow((double)best_admm_pol, 1.0 / c.d),
                        best_pf_raw, best_pf_pol, std::pow((double)best_pf_pol, 1.0 / c.d),
                        (std::max(best_admm_pol, best_pf_pol) >= gate ? "*** ASYMPTOTIC BREAK ***" : ""));
            std::fflush(stdout);
        }
    }
    return 0;
}
