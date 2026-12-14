// Track C - Attack 2 (Deep 6D Non-Negacyclic Bragg Crystal Hunt):
// Tests the d=4 Y_4(109) analogy in 6D: runs ~1,000,000 exact 6D HNF lattice evaluations
// over general non-negacyclic, strongly-coupled Y_6 in {-3..3}^{6x6} with |det_Z(Y_6)| in [1195, 1480],
// searching for r_min > 1.9444 or deg(<2) < 32 (and checking Y_5+Y_1, Y_4+Y_2, F6, cold seeds!).
// Delete binary from scratch/ immediately after running.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <vector>

using namespace std;

static int64_t det6_int(const int a[6][6]) {
    int64_t m[6][6];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) m[i][j] = a[i][j];
    int sign = 1;
    int64_t prev_piv = 1;
    for (int k = 0; k < 6; ++k) {
        if (m[k][k] == 0) {
            int sw = -1;
            for (int r = k + 1; r < 6; ++r)
                if (m[r][k] != 0) { sw = r; break; }
            if (sw < 0) return 0;
            for (int c = 0; c < 6; ++c) swap(m[k][c], m[sw][c]);
            sign = -sign;
        }
        int64_t piv = m[k][k];
        for (int i = k + 1; i < 6; ++i) {
            for (int j = k + 1; j < 6; ++j) {
                m[i][j] = (m[i][j] * piv - m[i][k] * m[k][j]) / prev_piv;
            }
            m[i][k] = 0;
        }
        prev_piv = piv;
    }
    return sign * m[5][5];
}

static bool inv6_double(const int a[6][6], double inv[6][6]) {
    double aug[6][12];
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            aug[i][j] = (double)a[i][j];
            aug[i][6 + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int col = 0; col < 6; ++col) {
        int piv = col;
        double mx = fabs(aug[col][col]);
        for (int r = col + 1; r < 6; ++r)
            if (fabs(aug[r][col]) > mx) { mx = fabs(aug[r][col]); piv = r; }
        if (mx < 1e-12) return false;
        if (piv != col)
            for (int j = 0; j < 12; ++j) swap(aug[col][j], aug[piv][j]);
        double d = aug[col][col];
        for (int j = 0; j < 12; ++j) aug[col][j] /= d;
        for (int r = 0; r < 6; ++r) {
            if (r == col) continue;
            double f = aug[r][col];
            if (fabs(f) < 1e-15) continue;
            for (int j = 0; j < 12; ++j) aug[r][j] -= f * aug[col][j];
        }
    }
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) inv[i][j] = aug[i][6 + j];
    return true;
}

static bool eval_lattice_6d(const int Y[6][6], int64_t &adet_out, double &rmin_out, int &deg_out, double &rmin_2nd_out) {
    int64_t det = det6_int(Y);
    adet_out = llabs(det);
    if (adet_out < 1180 || adet_out > 1550) return false;

    __int128 H[6][6];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) H[i][j] = Y[j][i];

    for (int col = 0; col < 6; ++col) {
        while (true) {
            int piv = -1;
            __int128 best = 0;
            for (int r = col; r < 6; ++r) {
                __int128 av = H[r][col] < 0 ? -H[r][col] : H[r][col];
                if (av > 0 && (piv < 0 || av < best)) { best = av; piv = r; }
            }
            if (piv < 0) return false;
            if (piv != col)
                for (int c = 0; c < 6; ++c) swap(H[col][c], H[piv][c]);
            if (H[col][col] < 0)
                for (int c = 0; c < 6; ++c) H[col][c] = -H[col][c];
            bool changed = false;
            for (int r = col + 1; r < 6; ++r) {
                if (H[r][col] != 0) {
                    __int128 q = H[r][col] / H[col][col];
                    if (H[r][col] < 0 && H[r][col] % H[col][col] != 0) q -= 1;
                    for (int c = 0; c < 6; ++c) H[r][c] -= q * H[col][c];
                    changed = true;
                }
            }
            if (!changed) break;
        }
        for (int r = 0; r < col; ++r) {
            __int128 q = H[r][col] / H[col][col];
            if (H[r][col] < 0 && H[r][col] % H[col][col] != 0) q -= 1;
            for (int c = 0; c < 6; ++c) H[r][c] -= q * H[col][c];
        }
    }
    int diag[6];
    int64_t p = 1;
    for (int i = 0; i < 6; ++i) {
        if (H[i][i] <= 0 || H[i][i] > 2000) return false;
        diag[i] = (int)H[i][i];
        p *= diag[i];
    }
    if (p != adet_out) return false;

    double Yinv[6][6];
    if (!inv6_double(Y, Yinv)) return false;
    double B[6][6];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) B[i][j] = 7.0 * Yinv[i][j];

    double rmin = 7.0;
    double rmin2 = 7.0;
    int deg = 0;
    for (int k0 = 0; k0 < diag[0]; ++k0)
    for (int k1 = 0; k1 < diag[1]; ++k1)
    for (int k2 = 0; k2 < diag[2]; ++k2)
    for (int k3 = 0; k3 < diag[3]; ++k3)
    for (int k4 = 0; k4 < diag[4]; ++k4)
    for (int k5 = 0; k5 < diag[5]; ++k5) {
        if (k0 == 0 && k1 == 0 && k2 == 0 && k3 == 0 && k4 == 0 && k5 == 0) continue;
        double mx = 0.0;
        for (int i = 0; i < 6; ++i) {
            double x = B[i][0]*k0 + B[i][1]*k1 + B[i][2]*k2 + B[i][3]*k3 + B[i][4]*k4 + B[i][5]*k5;
            x = fmod(x, 7.0);
            if (x < 0.0) x += 7.0;
            double d = (x <= 3.5) ? x : (7.0 - x);
            if (d > mx) mx = d;
        }
        if (mx < rmin) { rmin2 = rmin; rmin = mx; }
        else if (mx < rmin2) { rmin2 = mx; }
        if (mx < 2.0 - 1e-8) ++deg;
    }
    rmin_out = rmin;
    rmin_2nd_out = rmin2;
    deg_out = deg;
    return true;
}

static bool is_strongly_coupled(const int Y[6][6]) {
    for (int src = 0; src < 6; ++src) {
        bool vis[6] = {};
        int st[6], top = 0;
        vis[src] = true; st[top++] = src;
        while (top > 0) {
            int u = st[--top];
            for (int v = 0; v < 6; ++v)
                if (Y[u][v] != 0 && !vis[v]) { vis[v] = true; st[top++] = v; }
        }
        for (int v = 0; v < 6; ++v) if (!vis[v]) return false;
    }
    return true;
}

struct BestHit {
    int64_t det;
    double rmin;
    int deg;
    int Y[6][6];
};

int main() {
    auto t0 = chrono::steady_clock::now();
    BestHit best_non1296 = {0, 0.0, 9999, {}};
    BestHit best_lowdeg = {0, 0.0, 9999, {}};
    BestHit best_overall = {0, 0.0, 9999, {}};
    long long total_evals = 0;

    #pragma omp parallel num_threads(4) reduction(+:total_evals)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(999111ULL + 7919ULL * tid);
        uniform_real_distribution<double> U01(0.0, 1.0);

        for (int traj = 0; traj < 300; ++traj) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() > 10.0) break;
            int Y[6][6] = {};
            int stype = traj % 4;
            if (stype == 0) {
                // Y5(382) + Y1(3) strongly coupled
                int v5[5] = {3, -1, -1, 0, -1};
                for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) {
                    int idx = j - i;
                    Y[i][j] = (idx >= 0) ? v5[idx] : -v5[idx + 5];
                }
                Y[5][5] = 3;
                Y[rng() % 5][5] = (rng() % 2) ? 1 : -1;
                Y[5][rng() % 5] = (rng() % 2) ? 1 : -1;
            } else if (stype == 1) {
                // Cold random diagonally-dominant +-3 + 3x(+-1) per row!
                for (int i = 0; i < 6; ++i) {
                    Y[i][i] = 3;
                    for (int k = 0; k < 3; ++k) {
                        int j = rng() % 6;
                        if (j != i) Y[i][j] = (rng() % 2) ? 1 : -1;
                    }
                }
            } else if (stype == 2) {
                // Perturbed negacyc(3,-1,-1,0,-1,0)
                int v6[6] = {3, -1, -1, 0, -1, 0};
                for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) {
                    int idx = j - i;
                    Y[i][j] = (idx >= 0) ? v6[idx] : -v6[idx + 6];
                }
            } else {
                // General random +-2, +-3 + +-1
                for (int i = 0; i < 6; ++i) {
                    Y[i][i] = (rng() % 2) ? 3 : -3;
                    for (int j = 0; j < 6; ++j) if (j != i && (rng() % 2 == 0)) Y[i][j] = (int)(rng() % 3) - 1;
                }
            }

            int64_t det = 0; double rmin = 0.0, rmin2 = 0.0; int deg = 9999;
            bool ok = eval_lattice_6d(Y, det, rmin, deg, rmin2);
            ++total_evals;
            // Objective: push r_min -> 2.0 and deg -> 0 while avoiding 1296=36^2 degenerate traps!
            auto score_fn = [&](int64_t d, double rm, int dg, bool sc) -> double {
                double pen1296 = (d == 1296 && rm <= 1.945 && dg >= 32) ? -4.0 : 0.0;
                double pen_det = (d < 1195) ? -0.05 * (1195 - d) : ((d > 1420) ? -0.02 * (d - 1420) : 0.0);
                return rm * 14.0 - 0.06 * dg + (sc ? 1.0 : -3.0) + pen1296 + pen_det;
            };
            double cur_sc = ok ? score_fn(det, rmin, deg, is_strongly_coupled(Y)) : -50.0;

            for (int step = 0; step < 600; ++step) {
                double temp = 1.2 * pow(0.01 / 1.2, (double)step / 600.0);
                int r1 = rng() % 6, c1 = rng() % 6;
                int old1 = Y[r1][c1];
                int new1 = (int)(rng() % 7) - 3;
                if (new1 == old1) continue;
                Y[r1][c1] = new1;
                // 25% of moves do a paired 2-entry change
                int r2 = -1, c2 = -1, old2 = 0;
                if ((step & 3) == 0) {
                    r2 = rng() % 6; c2 = rng() % 6;
                    old2 = Y[r2][c2];
                    Y[r2][c2] = (int)(rng() % 7) - 3;
                }
                int64_t det2 = 0; double rm2 = 0.0, rm2b = 0.0; int dg2 = 9999;
                bool ok2 = eval_lattice_6d(Y, det2, rm2, dg2, rm2b);
                ++total_evals;
                if (!ok2) {
                    Y[r1][c1] = old1;
                    if (r2 >= 0) Y[r2][c2] = old2;
                    continue;
                }
                bool sc2 = is_strongly_coupled(Y);
                double s2 = score_fn(det2, rm2, dg2, sc2);
                if (s2 > cur_sc || U01(rng) < exp((s2 - cur_sc) / temp)) {
                    cur_sc = s2;
                    if (sc2 && det2 >= 1195 && det2 <= 1480) {
                        #pragma omp critical
                        {
                            if (rm2 > best_overall.rmin + 1e-6 || (fabs(rm2 - best_overall.rmin) < 1e-6 && dg2 < best_overall.deg)) {
                                best_overall.det = det2; best_overall.rmin = rm2; best_overall.deg = dg2;
                                memcpy(best_overall.Y, Y, sizeof(Y));
                            }
                            if (det2 != 1296 && (rm2 > best_non1296.rmin + 1e-6 || (fabs(rm2 - best_non1296.rmin) < 1e-6 && dg2 < best_non1296.deg))) {
                                best_non1296.det = det2; best_non1296.rmin = rm2; best_non1296.deg = dg2;
                                memcpy(best_non1296.Y, Y, sizeof(Y));
                            }
                            if (dg2 < best_lowdeg.deg || (dg2 == best_lowdeg.deg && rm2 > best_lowdeg.rmin)) {
                                best_lowdeg.det = det2; best_lowdeg.rmin = rm2; best_lowdeg.deg = dg2;
                                memcpy(best_lowdeg.Y, Y, sizeof(Y));
                            }
                        }
                    }
                } else {
                    Y[r1][c1] = old1;
                    if (r2 >= 0) Y[r2][c2] = old2;
                }
            }
        }
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("Deep 6D Non-Negacyclic Bragg Hunt: %lld exact HNF lattice evals in %.2fs!\n", total_evals, el);
    auto pr = [](const char *lbl, const BestHit &h) {
        printf("  [%s] |detZ|=%lld, r_min=%.6f, deg(<2)=%d\n", lbl, (long long)h.det, h.rmin, h.deg);
        for (int i = 0; i < 6; ++i)
            printf("    [%2d, %2d, %2d, %2d, %2d, %2d]\n", h.Y[i][0], h.Y[i][1], h.Y[i][2], h.Y[i][3], h.Y[i][4], h.Y[i][5]);
    };
    pr("BEST OVERALL STRONGLY-COUPLED (det in [1195,1480])", best_overall);
    pr("BEST NON-1296 STRONGLY-COUPLED (det in [1195,1480])", best_non1296);
    pr("LOWEST DEG(<2) STRONGLY-COUPLED (det in [1195,1480])", best_lowdeg);
    return 0;
}
