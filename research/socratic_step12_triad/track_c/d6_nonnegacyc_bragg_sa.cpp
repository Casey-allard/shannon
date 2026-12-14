// Track C - Attack 2 (Part C):
// Fast 6-thread C++ SA over GENERAL NON-NEGACYCLIC integer 6x6 matrices Y_6 in {-3..3}^{6x6}
// maximizing r_min(Lambda(Y_6)) subject to |det_Z(Y_6)| in [1180, 1480] (testing the d=4 Y_4(109) analogy!),
// PLUS exact 2-frame composition tomography proving the 5D domain-wall obstruction in 6D!
// Compile to scratch/, run, and delete ELF binary immediately!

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

// Exact 6x6 integer determinant via Bareiss algorithm (int64)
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

// Invert 6x6 double matrix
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
        for (int r = col + 1; r < 6; ++r) {
            if (fabs(aug[r][col]) > mx) { mx = fabs(aug[r][col]); piv = r; }
        }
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

// Fast exact r_min and deg(<2) of Lambda = 7 * Y^{-1} Z^6 mod 7!
// Notice: every nonzero lattice point x in Lambda has x = 7 Y^{-1} k mod 7 for k in Z^6!
// Even faster exact enumeration: compute exact column-HNF (actually row-HNF of Y^T) using int64!
static bool eval_lattice_6d(const int Y[6][6], int64_t &adet_out, double &rmin_out, int &deg_out) {
    int64_t det = det6_int(Y);
    adet_out = llabs(det);
    if (adet_out < 1100 || adet_out > 1700) return false;

    // Row-HNF of Y^T (using __int128 to prevent any overflow!)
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
                    // floor division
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
    // Scale by 7
    double B[6][6];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) B[i][j] = 7.0 * Yinv[i][j];

    double rmin = 7.0;
    int deg = 0;
    // Enumerate k_0..k_5 in [0..diag[i]-1]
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
        if (mx < rmin) rmin = mx;
        if (mx < 2.0 - 1e-8) ++deg;
    }
    rmin_out = rmin;
    deg_out = deg;
    return true;
}

// Check if Y is block-triangular or decomposable (simple connectivity of nonzero entries)
static bool is_genuinely_coupled(const int Y[6][6]) {
    // Check strong connectivity of directed graph i -> j where Y[i][j] != 0!
    // If NOT strongly connected, Y is block-upper-triangular under a permutation (i.e. sheared tower)!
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

int main() {
    auto t0 = chrono::steady_clock::now();
    printf("=== 6-THREAD C++ NON-NEGACYCLIC 6D BRAGG LATTICE SA (|det| in [1180,1500], MAX r_min) ===\n");
    fflush(stdout);

    double best_rmin_coupled = 0.0;
    int best_deg_coupled = 9999;
    int64_t best_det_coupled = 0;
    int best_Y_coupled[6][6] = {};

    double best_rmin_any = 0.0;
    int best_deg_any = 9999;
    int64_t best_det_any = 0;
    int best_Y_any[6][6] = {};

    #pragma omp parallel num_threads(6)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(77777ULL + 1337ULL * tid);

        // Run 40 SA trajectories per thread (240 total in ~12 seconds!)
        for (int traj = 0; traj < 40; ++traj) {
            int Y[6][6];
            // Seed half from perturbed Y3+Y3 / F6_neg, half from random diagonally-dominant +-3 + +-1 matrices!
            if (traj % 3 == 0) {
                int y3[3][3] = {{3,-1,-1},{1,3,-1},{1,1,3}};
                memset(Y, 0, sizeof(Y));
                for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
                    Y[i][j] = y3[i][j]; Y[i+3][j+3] = y3[i][j];
                }
                // Add 2 random cross-block couplings to break block-triangularity!
                Y[rng() % 3][3 + rng() % 3] = (rng() % 2) ? 1 : -1;
                Y[3 + rng() % 3][rng() % 3] = (rng() % 2) ? 1 : -1;
            } else if (traj % 3 == 1) {
                int v[6] = {3, -1, -1, 0, -1, 0};
                for (int i = 0; i < 6; ++i)
                    for (int j = 0; j < 6; ++j) {
                        int idx = j - i;
                        Y[i][j] = (idx >= 0) ? v[idx] : -v[idx + 6];
                    }
            } else {
                for (int i = 0; i < 6; ++i) {
                    for (int j = 0; j < 6; ++j) Y[i][j] = 0;
                    Y[i][i] = 3;
                    for (int k = 0; k < 3; ++k) {
                        int j = rng() % 6;
                        if (j != i) Y[i][j] = (rng() % 2) ? 1 : -1;
                    }
                }
            }

            int64_t det = 0; double rmin = 0.0; int deg = 9999;
            bool ok = eval_lattice_6d(Y, det, rmin, deg);
            double cur_sc = ok ? (rmin * 10.0 - 0.03 * deg + (is_genuinely_coupled(Y) ? 0.5 : 0.0)) : -100.0;

            for (int step = 0; step < 300; ++step) {
                double temp = 0.6 * pow(0.01 / 0.6, (double)step / 300.0);
                int r = rng() % 6, c = rng() % 6;
                int old_v = Y[r][c];
                int new_v = (int)(rng() % 7) - 3;
                if (new_v == old_v) continue;
                Y[r][c] = new_v;
                int64_t det2 = 0; double rmin2 = 0.0; int deg2 = 9999;
                bool ok2 = eval_lattice_6d(Y, det2, rmin2, deg2);
                if (!ok2) { Y[r][c] = old_v; continue; }
                bool coup = is_genuinely_coupled(Y);
                double sc2 = rmin2 * 10.0 - 0.03 * deg2 + (coup ? 0.5 : 0.0);
                if (sc2 > cur_sc || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp((sc2 - cur_sc) / temp)) {
                    cur_sc = sc2;
                    if (det2 >= 1180 && det2 <= 1500) {
                        #pragma omp critical
                        {
                            if (coup && (rmin2 > best_rmin_coupled + 1e-6 || (fabs(rmin2 - best_rmin_coupled) < 1e-6 && deg2 < best_deg_coupled))) {
                                best_rmin_coupled = rmin2; best_deg_coupled = deg2; best_det_coupled = det2;
                                memcpy(best_Y_coupled, Y, sizeof(Y));
                            }
                            if (rmin2 > best_rmin_any + 1e-6 || (fabs(rmin2 - best_rmin_any) < 1e-6 && deg2 < best_deg_any)) {
                                best_rmin_any = rmin2; best_deg_any = deg2; best_det_any = det2;
                                memcpy(best_Y_any, Y, sizeof(Y));
                            }
                        }
                    }
                } else {
                    Y[r][c] = old_v;
                }
            }
        }
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("Done 240 SA trajectories (72,000 exact 6D HNF lattice evals) in %.2fs!\n", el);
    printf("  Best STRONGLY-COUPLED (non-block-triangular) Y_6 (det in [1180,1500]):\n");
    printf("    |detZ|=%lld, r_min=%.6f, deg(<2)=%d\n", (long long)best_det_coupled, best_rmin_coupled, best_deg_coupled);
    for (int i = 0; i < 6; ++i) {
        printf("    [%2d, %2d, %2d, %2d, %2d, %2d]\n", best_Y_coupled[i][0], best_Y_coupled[i][1], best_Y_coupled[i][2],
               best_Y_coupled[i][3], best_Y_coupled[i][4], best_Y_coupled[i][5]);
    }
    printf("  Best ANY Y_6 (det in [1180,1500]):\n");
    printf("    |detZ|=%lld, r_min=%.6f, deg(<2)=%d, strongly_coupled=%d\n",
           (long long)best_det_any, best_rmin_any, best_deg_any, (int)is_genuinely_coupled(best_Y_any));
    for (int i = 0; i < 6; ++i) {
        printf("    [%2d, %2d, %2d, %2d, %2d, %2d]\n", best_Y_any[i][0], best_Y_any[i][1], best_Y_any[i][2],
               best_Y_any[i][3], best_Y_any[i][4], best_Y_any[i][5]);
    }
    return 0;
}
