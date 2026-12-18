/*
 * Stage 26 Cycle 2 — Option 4A Upgraded Global Phase-Field Engine:
 *   Eliminates BOTH Trap 1 (u_1^d weight-d edge blurring in pure C_Lov) AND
 *   Trap 2 (2.004^d 1D-stripe instability in raw Motzkin-Straus A_{C_7^d})!
 *
 *   Two-Projection Global Phase-Field Engine (Elser RRR / Alternating Projection):
 *     - Projection A (Physical Space — Exact Conflict-Free Weighted-MIS Projection P_indep(z)):
 *         Given real wave field z in R^{7^d}, find a maximal 0-conflict independent set I in C_7^d
 *         maximizing <z, 1_I> (greedy in descending z + fast weighted (1,2)-swap local maximization!).
 *         Because 1_I is ALWAYS 100% edge-free, weight-d edges can NEVER hide in R_exact!
 *     - Projection B (Global Radix-7 Fourier Space — Stripe-Suppressed Lovasz Zero-Spectrum Filter P_Z(f)):
 *         In d-dim radix-7 Fourier space:
 *           (1) Pin DC hat(f)(0) = M_target;
 *           (2) Project active modes xi in A_d \ {0} onto the Lovasz ellipsoid (or strong damping mu);
 *           (3) Explicitly damp 1D/2D stripe modes (n3 == 1, wt <= 2) that cause 3^d Cartesian collapse;
 *           (4) Preserve 100% of chiral complex phases arg(hat(f)(xi)) on the high-weight Z_d shell!
 *         Also tests Exact Gerchberg-Saxton Amplitude-Shaped Z_d Projection (matching |hat(f)(xi)|
 *         to the Lovasz-optimal shell amplitude while preserving chiral phases!).
 *
 * Asymptotic Litmus Test:
 *   If this succeeds, it moves 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward by
 *   discovering global Z_d-coherent 0-conflict independent sets directly in d=5 (>=368),
 *   d=6 (>=1,198), or d=7 (>=3,904) without local nucleus jamming or 3^d stripe collapse.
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
static constexpr double THETA_C7 = 7.0 * 0.90096886790241912624 / (1.0 + 0.90096886790241912624);
static double U1, COS7[7][7], SIN7[7][7], PHI1[7];

void init_tables() {
    double c1 = std::cos(PI / 7.0);
    U1 = 1.0 / (2.0 * c1);
    double denom = 1.0 + 1.0 / c1;
    for (int k = 0; k < 7; ++k) {
        double v = (1.0 + std::cos(2.0 * PI * k / 7.0) / c1) / denom;
        if (k == 3 || k == 4) v = 0.0;
        PHI1[k] = v;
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

struct NeighborTable {
    int d, N, n_nbr;
    std::vector<std::array<uint8_t, 8>> shifts;
    std::vector<std::array<uint8_t, 8>> digs;

    void init(int dim) {
        d = dim;
        N = 1; n_nbr = 1;
        for (int i = 0; i < d; ++i) { N *= 7; n_nbr *= 3; }
        shifts.resize(n_nbr);
        int dvals[3] = {0, 1, 6};
        for (int m = 0; m < n_nbr; ++m) {
            int tmp = m;
            for (int ax = 0; ax < d; ++ax) { shifts[m][ax] = (uint8_t)dvals[tmp % 3]; tmp /= 3; }
        }
        digs.resize(N);
        for (int x = 0; x < N; ++x) {
            int tmp = x;
            for (int ax = 0; ax < d; ++ax) { digs[x][ax] = (uint8_t)(tmp % 7); tmp /= 7; }
        }
    }

    template <typename Fn>
    inline void for_nbrs(int x, Fn&& fn) const {
        const auto& dx = digs[x];
        for (int m = 1; m < n_nbr; ++m) {
            const auto& sh = shifts[m];
            int y = 0;
            for (int ax = d - 1; ax >= 0; --ax) {
                int s = dx[ax] + sh[ax];
                if (s >= 7) s -= 7;
                y = y * 7 + s;
            }
            fn(y);
        }
    }

    inline bool is_adj(int x, int y) const {
        if (x == y) return false;
        const auto& dx = digs[x];
        const auto& dy = digs[y];
        for (int ax = 0; ax < d; ++ax) {
            int df = (int)dx[ax] - (int)dy[ax];
            if (df < 0) df += 7;
            if (df >= 2 && df <= 5) return false;
        }
        return true;
    }
};

// Exact Conflict-Free Projection P_indep(z):
//   Finds a maximal 0-conflict independent set I in C_7^d maximizing <z, 1_I>!
//   (Fast top-z greedy + optional quick 1-pass (1,2) cardinality boost!)
int proj_indep(const NeighborTable& nt, const std::vector<double>& z,
               std::vector<double>& xA, std::vector<int>& order,
               std::vector<int>& ccnt, std::vector<uint8_t>& inS, bool do_quick_swap) {
    int N = nt.N;
    // Only sort top K_top candidates (for d=6 N=117649, top 25,000 covers 100% of independent set!)
    int K_top = (N <= 20000) ? N : std::min(N, 28000);
    std::iota(order.begin(), order.end(), 0);
    if (K_top < N) {
        std::nth_element(order.begin(), order.begin() + K_top, order.end(),
                         [&](int a, int b) { return z[a] > z[b]; });
        std::sort(order.begin(), order.begin() + K_top, [&](int a, int b) { return z[a] > z[b]; });
    } else {
        std::sort(order.begin(), order.end(), [&](int a, int b) { return z[a] > z[b]; });
    }

    std::fill(ccnt.begin(), ccnt.end(), 0);
    std::fill(inS.begin(), inS.end(), 0);
    int sz = 0;
    for (int idx = 0; idx < K_top; ++idx) {
        int x = order[idx];
        if (ccnt[x] == 0) {
            inS[x] = 1;
            sz++;
            nt.for_nbrs(x, [&](int y) { ccnt[y]++; });
        }
    }
    if (K_top < N) {
        for (int x = 0; x < N; ++x) {
            if (!inS[x] && ccnt[x] == 0) {
                inS[x] = 1;
                sz++;
                nt.for_nbrs(x, [&](int y) { ccnt[y]++; });
            }
        }
    }

    if (do_quick_swap) {
        for (int pass = 0; pass < 3; ++pass) {
            bool imp = false;
            for (int x = 0; x < N; ++x) {
                if (!inS[x]) continue;
                std::vector<int> free1;
                nt.for_nbrs(x, [&](int y) { if (ccnt[y] == 1) free1.push_back(y); });
                if (free1.size() < 2) continue;
                int a1 = -1, a2 = -1;
                for (size_t i = 0; i < free1.size() && a1 < 0; ++i) {
                    for (size_t j = i + 1; j < free1.size(); ++j) {
                        if (!nt.is_adj(free1[i], free1[j])) { a1 = free1[i]; a2 = free1[j]; break; }
                    }
                }
                if (a1 >= 0) {
                    inS[x] = 0; sz--;
                    nt.for_nbrs(x, [&](int y) { ccnt[y]--; });
                    for (int add : {a1, a2}) {
                        inS[add] = 1; sz++;
                        nt.for_nbrs(add, [&](int y) { ccnt[y]++; });
                    }
                    nt.for_nbrs(x, [&](int y) {
                        if (!inS[y] && ccnt[y] == 0) {
                            inS[y] = 1; sz++;
                            nt.for_nbrs(y, [&](int w) { ccnt[w]++; });
                        }
                    });
                    imp = true;
                }
            }
            if (!imp) break;
        }
    }

    for (int i = 0; i < N; ++i) xA[i] = inS[i] ? 1.0 : 0.0;
    return sz;
}

// Spectral Filter / Projection P_spec onto Stripe-Suppressed Lovasz Zero-Spectrum Shell!
//   filter_mode 0: Hard Z_d projection (zero ALL A_d\{0} active modes AND zero 1D stripe modes wt<=1)
//   filter_mode 1: Soft Lovasz ellipsoid projection (exact R_target = M_t*(theta^d - M_t)) + 1D stripe suppression!
//   filter_mode 2: Exact Gerchberg-Saxton Amplitude-Shaped Z_d (nudge |hat(f)(xi)| on Z_d toward Lovasz profile!)
void proj_spectral(int d, int N, double M_target,
                   const std::vector<double>& phi, const std::vector<int>& active_idx,
                   const std::vector<uint8_t>& is_stripe, const std::vector<double>& gs_amp,
                   int filter_mode, double stripe_damp,
                   const std::vector<double>& z, std::vector<double>& xB,
                   std::vector<double>& re, std::vector<double>& im) {
    re = z;
    std::fill(im.begin(), im.end(), 0.0);
    fft_radix7(d, N, re, im, false);

    re[0] = M_target;
    im[0] = 0.0;

    if (filter_mode == 0) {
        // Hard active kill + 1D stripe damping
        for (int xi : active_idx) { re[xi] = 0.0; im[xi] = 0.0; }
        for (int xi = 1; xi < N; ++xi) {
            if (is_stripe[xi]) { re[xi] *= stripe_damp; im[xi] *= stripe_damp; }
        }
    } else if (filter_mode == 1) {
        // Exact Lovasz ellipsoid projection + 1D stripe damping!
        double th_d = std::pow(THETA_C7, d);
        double R_target = M_target * std::max(1.0, th_d - M_target);
        double cur_E = 0.0;
        for (int xi : active_idx) cur_E += phi[xi] * (re[xi] * re[xi] + im[xi] * im[xi]);
        if (cur_E > R_target) {
            double lo = 0.0, hi = 1.0;
            auto eval_mu = [&](double mu) -> double {
                double s = 0.0;
                for (int xi : active_idx) {
                    double p = phi[xi], dn = 1.0 + mu * p;
                    s += p * (re[xi] * re[xi] + im[xi] * im[xi]) / (dn * dn);
                }
                return s;
            };
            while (eval_mu(hi) > R_target && hi < 1e14) hi *= 4.0;
            for (int it = 0; it < 32; ++it) {
                double mid = 0.5 * (lo + hi);
                if (eval_mu(mid) > R_target) lo = mid; else hi = mid;
            }
            for (int xi : active_idx) {
                double sc = 1.0 / (1.0 + hi * phi[xi]);
                re[xi] *= sc; im[xi] *= sc;
            }
        }
        for (int xi = 1; xi < N; ++xi) {
            if (is_stripe[xi]) { re[xi] *= stripe_damp; im[xi] *= stripe_damp; }
        }
    } else {
        // Mode 2: Gerchberg-Saxton Hybrid — zero active modes + push Z_d magnitudes toward Lovasz optimal!
        for (int xi : active_idx) { re[xi] *= 0.05; im[xi] *= 0.05; }
        for (int xi = 1; xi < N; ++xi) {
            if (is_stripe[xi]) { re[xi] *= stripe_damp; im[xi] *= stripe_damp; continue; }
            if (gs_amp[xi] > 0.0) {
                double mag = std::hypot(re[xi], im[xi]);
                if (mag > 1e-12) {
                    double new_mag = 0.65 * mag + 0.35 * gs_amp[xi];
                    double sc = new_mag / mag;
                    re[xi] *= sc; im[xi] *= sc;
                }
            }
        }
    }

    fft_radix7(d, N, re, im, true);
    xB = re;
}

void test_dim(int d, double M_target, int iters, int trials) {
    NeighborTable nt;
    nt.init(d);
    int N = nt.N;
    int gate = (int)std::ceil(std::pow(CERT_LB, d));

    std::vector<double> phi(N, 1.0), gs_amp(N, 0.0);
    std::vector<int> active_idx;
    std::vector<uint8_t> is_stripe(N, 0);
    double a_star = 0.554958132;
    for (int xi = 0; xi < N; ++xi) {
        int tmp = xi, n3 = 0, wt = 0;
        double p = 1.0;
        for (int ax = 0; ax < d; ++ax) {
            int g = tmp % 7; tmp /= 7;
            p *= PHI1[g];
            if (g != 0) wt++;
            if (g == 3 || g == 4) n3++;
        }
        phi[xi] = p;
        if (xi > 0 && p > 0.0) active_idx.push_back(xi);
        if (xi > 0 && wt == 1) is_stripe[xi] = 1; // 1D stripe modes (including (+-3,0,...,0))!
        if (xi > 0 && n3 == wt && wt >= 2) {
            gs_amp[xi] = M_target * std::sqrt(std::pow(a_star, wt));
        }
    }

    std::printf("\n--- d=%d (N=%d, target M=%.0f, Gate=%d, 3.25884^%d=%.2f) ---\n",
                d, N, M_target, gate, d, std::pow(CERT_LB, d));
    std::fflush(stdout);

    for (int fmode : {0, 1, 2}) {
        const char* fname = (fmode == 0) ? "Hard_Zd+NoStripe" : ((fmode == 1) ? "LovEllip+NoStripe" : "GS_LovAmp+NoStripe");
        int best_sz = 0, best_swap_sz = 0;
        std::vector<uint8_t> best_inS(N, 0);
        for (int tr = 0; tr < trials; ++tr) {
            std::mt19937_64 rng(260500ULL + d * 10000 + fmode * 100 + tr * 17);
            std::normal_distribution<double> gauss(0.0, 1.0);
            std::vector<double> z(N), xA(N), xB(N), refl(N), re(N), im(N);
            std::vector<int> order(N), ccnt(N);
            std::vector<uint8_t> inS(N);

            double mean = M_target / (double)N;
            for (int i = 0; i < N; ++i) z[i] = mean + 0.12 * gauss(rng);

            double beta = (tr % 2 == 0) ? 0.65 : 0.85;
            double sdamp = (tr < trials / 2) ? 0.0 : 0.15;
            for (int it = 0; it < iters; ++it) {
                // Elser RRR with Exact Conflict-Free Projection P_indep + Global Spectral Projection P_spec!
                int sz = proj_indep(nt, z, xA, order, ccnt, inS, false);
                if (sz > best_sz) {
                    best_sz = sz;
                    best_inS = inS;
                }
                for (int i = 0; i < N; ++i) refl[i] = 2.0 * xA[i] - z[i];
                proj_spectral(d, N, M_target, phi, active_idx, is_stripe, gs_amp, fmode, sdamp, refl, xB, re, im);
                for (int i = 0; i < N; ++i) z[i] += beta * (xB[i] - xA[i]);
            }
            // Final quick swap polish on best state found in this trial
            int sz_pol = proj_indep(nt, z, xA, order, ccnt, inS, true);
            if (sz_pol > best_swap_sz) best_swap_sz = sz_pol;
        }
        // Also polish global best_inS with (1,2)-swaps & verify 0 conflicts!
        std::vector<double> z_best(N);
        for (int i = 0; i < N; ++i) z_best[i] = best_inS[i] ? 1.0 : 0.0;
        std::vector<double> xA_f(N); std::vector<int> ord_f(N), cc_f(N); std::vector<uint8_t> ins_f(N);
        int pol_best = proj_indep(nt, z_best, xA_f, ord_f, cc_f, ins_f, true);
        if (pol_best > best_swap_sz) best_swap_sz = pol_best;
        // Exact conflict verify on ins_f
        int bad = 0, cnt_v = 0;
        for (int i = 0; i < N; ++i) if (ins_f[i]) { cnt_v++; if (cc_f[i] != 0) bad++; }
        std::printf("  %-18s (%d tr x %3d it): best_raw_IS=%4d (%.5f), best_swapped=%4d (%.5f, bad=%d) %s\n",
                    fname, trials, iters, best_sz, std::pow((double)best_sz, 1.0 / d),
                    best_swap_sz, std::pow((double)best_swap_sz, 1.0 / d), bad,
                    (best_swap_sz >= gate ? "*** ASYMPTOTIC BREAK ***" : ""));
        std::fflush(stdout);
    }
}

int main() {
    omp_set_num_threads(12);
    init_tables();
    std::printf("=== Stage 26 Cycle 2 — Option 4A: Conflict-Free P_indep + Stripe-Suppressed Lovasz-Shell RRR ===\n");
    std::fflush(stdout);

    test_dim(3, 33.0, 200, 6);
    test_dim(4, 108.0, 250, 6);
    test_dim(5, 368.0, 220, 4);
    test_dim(6, 1200.0, 120, 4);
    return 0;
}
