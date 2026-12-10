/*
 * Stage 26 Cycle 2 — Option 4A Phase 2:
 *   Sparse-Bragg L^4-Nucleated Z_d Phase-Field Crystallization (Breaking the 3.08^d Amorphous Glass!).
 *
 * Diagnosis from Phase 1:
 *   (1) Pure B_M cap C_Lov(M) failed at d>=4 due to u_1^d edge blurring (310 edges in d=5).
 *   (2) Raw Motzkin-Straus A failed due to 2.004^d 1D-stripe instability (3^d Cartesian grid).
 *   (3) P_indep + LovEllip+NoStripe broke 3^d (d=4: 96, d=5: 284, d=6: 854) but stalled in an
 *       amorphous glass (~3.08^d) with flat Z_d spectrum (max_mode ~ 0.01), whereas real dense
 *       crystals (d3_33, d4_108, d6_1118) concentrate 92-95% of energy in MIXED Z_d modes with
 *       massive coherent Bragg peaks (max_mode = 0.41 - 0.52)!
 *
 * Fix:
 *   Add nonlinear Bragg-peak sharpening inside Z_d (either power-law |hat(f)|^alpha enhancement
 *   or top-K sparse Z_d thresholding with exact Parseval L^2 conservation, strictly suppressing
 *   active modes A_d\{0} and 1D stripes wt==1) inside Elser RRR / alternating P_indep!
 *
 * Asymptotic Litmus Test:
 *   If this succeeds, it moves 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward by
 *   crystallizing global sparse-Bragg Z_d wave fields into 0-conflict independent sets in
 *   C_7^d (d=5: >=368, d=6: >=1,198, d=7: >=3,904).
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
static double COS7[7][7], SIN7[7][7];

void init_tables() {
    for (int k = 0; k < 7; ++k) {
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
    std::vector<std::array<uint8_t, 8>> shifts, digs;
    void init(int dim) {
        d = dim; N = 1; n_nbr = 1;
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
        const auto& dx = digs[x]; const auto& dy = digs[y];
        for (int ax = 0; ax < d; ++ax) {
            int df = (int)dx[ax] - (int)dy[ax];
            if (df < 0) df += 7;
            if (df >= 2 && df <= 5) return false;
        }
        return true;
    }
};

int proj_indep(const NeighborTable& nt, const std::vector<double>& z,
               std::vector<double>& xA, std::vector<int>& order,
               std::vector<int>& ccnt, std::vector<uint8_t>& inS, bool do_swap) {
    int N = nt.N;
    int K_top = (N <= 20000) ? N : std::min(N, 25000);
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
            inS[x] = 1; sz++;
            nt.for_nbrs(x, [&](int y) { ccnt[y]++; });
        }
    }
    if (K_top < N) {
        for (int x = 0; x < N; ++x) {
            if (!inS[x] && ccnt[x] == 0) {
                inS[x] = 1; sz++;
                nt.for_nbrs(x, [&](int y) { ccnt[y]++; });
            }
        }
    }
    if (do_swap) {
        for (int pass = 0; pass < 10; ++pass) {
            bool imp = false;
            for (int x = 0; x < N; ++x) {
                if (!inS[x]) continue;
                std::vector<int> free1;
                nt.for_nbrs(x, [&](int y) { if (ccnt[y] == 1) free1.push_back(y); });
                if (free1.size() < 2) continue;
                int a1 = -1, a2 = -1;
                for (size_t i = 0; i < free1.size() && a1 < 0; ++i)
                    for (size_t j = i + 1; j < free1.size(); ++j)
                        if (!nt.is_adj(free1[i], free1[j])) { a1 = free1[i]; a2 = free1[j]; break; }
                if (a1 >= 0) {
                    inS[x] = 0; sz--;
                    nt.for_nbrs(x, [&](int y) { ccnt[y]--; });
                    for (int add : {a1, a2}) { inS[add] = 1; sz++; nt.for_nbrs(add, [&](int y) { ccnt[y]++; }); }
                    nt.for_nbrs(x, [&](int y) {
                        if (!inS[y] && ccnt[y] == 0) { inS[y] = 1; sz++; nt.for_nbrs(y, [&](int w) { ccnt[w]++; }); }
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

void run_bragg_dim(int d, double M_target, int iters, int trials) {
    NeighborTable nt;
    nt.init(d);
    int N = nt.N;
    int gate = (int)std::ceil(std::pow(CERT_LB, d));

    // Classify every frequency xi in Z_7^d:
    //   allow[xi] = 1 iff xi in Z_d (at least one +-3 coord) AND wt(xi) >= 2 (kills 1D stripes!)
    std::vector<uint8_t> allow(N, 0);
    std::vector<int> zd_idx;
    for (int xi = 1; xi < N; ++xi) {
        int tmp = xi, n3 = 0, wt = 0;
        for (int ax = 0; ax < d; ++ax) {
            int g = tmp % 7; tmp /= 7;
            if (g != 0) wt++;
            if (g == 3 || g == 4) n3++;
        }
        if (n3 > 0 && wt >= 2) {
            allow[xi] = 1;
            zd_idx.push_back(xi);
        }
    }

    std::printf("\n--- d=%d (N=%d, |Z_d, wt>=2|=%zu, Gate=%d, 3.25884^%d=%.2f) ---\n",
                d, N, zd_idx.size(), gate, d, std::pow(CERT_LB, d));
    std::fflush(stdout);

    // Test 3 Bragg-crystallization filters inside alternating/RRR loop:
    //   0: L4 Power-Sharpening (|F|^1.4 on Z_d, exact Parseval norm!)
    //   1: Hard Top-K Sparse Z_d (keep top K_sp modes in Z_d, where K_sp = 2*d^2 or ~60..250!)
    //   2: Direct Top-K Bragg Wave + Pure Alternating Projection (xA = P_indep(xB) without RRR oscillation!)
    int K_sp = (d == 3) ? 24 : ((d == 4) ? 60 : ((d == 5) ? 140 : 320));

    for (int mode : {0, 1, 2}) {
        const char* mname = (mode == 0) ? "RRR_L4_Sharp_Zd" : ((mode == 1) ? "RRR_TopK_SparseZd" : "AltProj_TopK_Zd");
        int best_raw = 0, best_pol = 0;
        double best_max_mode = 0.0;
        std::vector<uint8_t> best_inS(N, 0);
        std::vector<double> mags(zd_idx.size());
        std::vector<int> m_ord(zd_idx.size());

        for (int tr = 0; tr < trials; ++tr) {
            std::mt19937_64 rng(260900ULL + d * 10000 + mode * 100 + tr * 29);
            std::normal_distribution<double> gauss(0.0, 1.0);
            std::vector<double> z(N), xA(N), xB(N), refl(N), re(N), im(N);
            std::vector<int> order(N), ccnt(N);
            std::vector<uint8_t> inS(N);

            // Seed from sparse random Bragg wave (12..30 random modes in Z_d with wt >= 2!)
            std::fill(re.begin(), re.end(), 0.0);
            std::fill(im.begin(), im.end(), 0.0);
            re[0] = M_target;
            int n_seed = std::min((int)zd_idx.size(), 10 + 4 * d);
            for (int s = 0; s < n_seed; ++s) {
                int xi = zd_idx[rng() % zd_idx.size()];
                // compute -xi
                int nxi = 0, tmp = xi, p7 = 1;
                for (int ax = 0; ax < d; ++ax) { int g = tmp % 7; tmp /= 7; nxi += ((g == 0) ? 0 : (7 - g)) * p7; p7 *= 7; }
                double phi = 2.0 * PI * ((double)(rng() & 65535) / 65536.0);
                double amp = M_target * 0.4;
                re[xi] = amp * std::cos(phi); im[xi] = amp * std::sin(phi);
                re[nxi] = re[xi]; im[nxi] = -im[xi];
            }
            fft_radix7(d, N, re, im, true);
            z = re;

            double target_L2 = M_target * ((double)N - M_target); // exact Parseval sum_{xi != 0} |hat(f)(xi)|^2!
            double beta = 0.70;

            for (int it = 0; it < iters; ++it) {
                int sz = proj_indep(nt, z, xA, order, ccnt, inS, false);
                if (sz > best_raw) {
                    best_raw = sz;
                    best_inS = inS;
                }
                if (mode == 2) {
                    re = xA;
                } else {
                    for (int i = 0; i < N; ++i) re[i] = 2.0 * xA[i] - z[i];
                }
                std::fill(im.begin(), im.end(), 0.0);
                fft_radix7(d, N, re, im, false);

                // Zero everything outside allow (kills A_d\{0} and 1D stripes!)
                re[0] = M_target; im[0] = 0.0;
                for (int xi = 1; xi < N; ++xi) {
                    if (!allow[xi]) { re[xi] = 0.0; im[xi] = 0.0; }
                }

                if (mode == 0) {
                    // L4 power sharpening: |F| -> |F|^1.35 on Z_d, preserving exact Parseval L2 norm!
                    double sum2 = 0.0;
                    for (int xi : zd_idx) {
                        double mag = std::hypot(re[xi], im[xi]);
                        if (mag > 1e-12) {
                            double sc = std::pow(mag, 0.35);
                            re[xi] *= sc; im[xi] *= sc;
                            sum2 += re[xi] * re[xi] + im[xi] * im[xi];
                        }
                    }
                    if (sum2 > 1e-12) {
                        double norm = std::sqrt(target_L2 / sum2);
                        for (int xi : zd_idx) { re[xi] *= norm; im[xi] *= norm; }
                    }
                } else {
                    // Top-K sparse Z_d thresholding (keep K_sp strongest conjugate pairs, exact Parseval L2!)
                    int nz = (int)zd_idx.size();
                    for (int k = 0; k < nz; ++k) {
                        int xi = zd_idx[k];
                        mags[k] = re[xi] * re[xi] + im[xi] * im[xi];
                        m_ord[k] = k;
                    }
                    int kk = std::min(K_sp, nz);
                    std::nth_element(m_ord.begin(), m_ord.begin() + kk, m_ord.end(),
                                     [&](int a, int b) { return mags[a] > mags[b]; });
                    double thr = mags[m_ord[kk - 1]];
                    double sum2 = 0.0;
                    for (int k = 0; k < nz; ++k) {
                        int xi = zd_idx[k];
                        if (mags[k] < thr) { re[xi] = 0.0; im[xi] = 0.0; }
                        else sum2 += mags[k];
                    }
                    if (sum2 > 1e-12) {
                        double norm = std::sqrt(target_L2 / sum2);
                        for (int xi : zd_idx) { re[xi] *= norm; im[xi] *= norm; }
                    }
                }

                fft_radix7(d, N, re, im, true);
                xB = re;
                if (mode == 2) {
                    // Add tiny annealed jitter to escape fixed points
                    double jit = 0.02 * (1.0 - (double)it / (double)iters);
                    for (int i = 0; i < N; ++i) z[i] = xB[i] + jit * gauss(rng);
                } else {
                    for (int i = 0; i < N; ++i) z[i] += beta * (xB[i] - xA[i]);
                }
            }
        }
        // Polish global best_inS & measure its max Bragg mode!
        std::vector<double> zb(N), xAf(N), re(N), im(N, 0.0);
        for (int i = 0; i < N; ++i) zb[i] = best_inS[i] ? 1.0 : 0.0;
        std::vector<int> ordf(N), ccf(N); std::vector<uint8_t> insf(N);
        best_pol = proj_indep(nt, zb, xAf, ordf, ccf, insf, true);
        re = xAf;
        fft_radix7(d, N, re, im, false);
        double mm = 0.0;
        for (int xi = 1; xi < N; ++xi) {
            double p = (re[xi] * re[xi] + im[xi] * im[xi]) / ((double)best_pol * (double)best_pol);
            if (p > mm) mm = p;
        }
        best_max_mode = mm;
        std::printf("  %-18s (%d tr x %3d it): best_raw=%4d (%.5f), pol=%4d (%.5f), max_Bragg=%.4f %s\n",
                    mname, trials, iters, best_raw, std::pow((double)best_raw, 1.0 / d),
                    best_pol, std::pow((double)best_pol, 1.0 / d), best_max_mode,
                    (best_pol >= gate ? "*** ASYMPTOTIC BREAK ***" : ""));
        std::fflush(stdout);
    }
}

int main() {
    omp_set_num_threads(12);
    init_tables();
    std::printf("=== Stage 26 Cycle 2 — Option 4A Phase 2: Sparse-Bragg L4-Nucleated Z_d Crystallization ===\n");
    std::fflush(stdout);
    run_bragg_dim(3, 33.0, 200, 6);
    run_bragg_dim(4, 108.0, 220, 6);
    run_bragg_dim(5, 368.0, 180, 6);
    run_bragg_dim(6, 1200.0, 100, 4);
    return 0;
}
