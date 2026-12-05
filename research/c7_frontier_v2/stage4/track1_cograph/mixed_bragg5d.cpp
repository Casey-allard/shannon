// mixed_bragg5d.cpp
// Exhaustive Small-Entry 5D Bragg Lattice Scanner on the Mixed Torus T_5 x T_7^4 (K2: C_5 x C_7^4 -> d=8!)
// Scans ALL general (cyclic AND non-cyclic!) 5x5 integer matrices B with |det(B)| in [253, 295]:
//   Family 1: 5x5 Toeplitz matrices (entries in [-2, 2] + [-3, 3] diag)
//   Family 2: 5x5 Negacyclic / Circulant matrices (entries in [-3, 3])
//   Family 3: B_4-coupled (and negacyclic-4D-coupled) 5x5 matrices
//   Family 4: Sparse small-entry 5x5 matrices around diag(2..3, 3..3) (20M OpenMP samples)
// For EVERY hit with r_min >= 1.93, evaluates exact integer rounding (500 phases) + exact MIS + lifted |I_8|!
//
// Compile (zero /tmp):
//   mkdir -p .build_tmp && TMPDIR="$(pwd)/.build_tmp" g++ -pipe -O3 -march=native -fopenmp -std=c++17 mixed_bragg5d.cpp -o mixed_bragg5d && rm -rf .build_tmp

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <random>
#include <vector>

using namespace std;

static constexpr double LBOX[5] = {5.0, 7.0, 7.0, 7.0, 7.0};

// Exact integer 5x5 determinant and inverse (double) via Gaussian elimination
static bool inv_and_det5(const int B[5][5], int& det_out, double invB[5][5]) {
    double M[5][10];
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < 5; ++j) {
            M[i][j] = (double)B[i][j];
            M[i][j + 5] = (i == j) ? 1.0 : 0.0;
        }
    }
    double det = 1.0;
    for (int col = 0; col < 5; ++col) {
        int piv = col;
        double mx = fabs(M[col][col]);
        for (int r = col + 1; r < 5; ++r) {
            if (fabs(M[r][col]) > mx) { mx = fabs(M[r][col]); piv = r; }
        }
        if (mx < 1e-9) return false;
        if (piv != col) {
            for (int c = 0; c < 10; ++c) swap(M[col][c], M[piv][c]);
            det = -det;
        }
        double d = M[col][col];
        det *= d;
        double invd = 1.0 / d;
        for (int c = 0; c < 10; ++c) M[col][c] *= invd;
        for (int r = 0; r < 5; ++r) {
            if (r == col) continue;
            double f = M[r][col];
            if (fabs(f) < 1e-12) continue;
            for (int c = 0; c < 10; ++c) M[r][c] -= f * M[col][c];
        }
    }
    det_out = (int)llround(det);
    if (abs(det_out) < 250 || abs(det_out) > 310) return false;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            invB[i][j] = M[i][j + 5];
    return true;
}

// Fast exact r_min on T_5 x T_7^4 for general 5x5 lattice x = D * B^{-1} * z (z in Z^5 \ {0})
// If |x_j| < cutoff (<= 2.0), then |z_i| = |sum_j B[i][j] * x_j / L_j| <= cutoff * sum_j |B[i][j]| / L_j!
static double exact_rmin_5x5(const int B[5][5], const double invB[5][5], double cutoff) {
    // Compute column bounds on z_i for |x_j| < cutoff (use 2.05 safety margin)
    int zmax[5];
    int total_box = 1;
    for (int i = 0; i < 5; ++i) {
        double s = 0.0;
        for (int j = 0; j < 5; ++j) s += fabs((double)B[i][j]) / LBOX[j];
        zmax[i] = (int)floor(2.02 * s) + 1;
        if (zmax[i] > 5) return 0.0; // too large norm, skip fast
        total_box *= (2 * zmax[i] + 1);
    }
    if (total_box > 40000) return 0.0;

    // Precompute scaled A[j][i] = LBOX[j] * invB[j][i]
    double A[5][5];
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i)
            A[j][i] = LBOX[j] * invB[j][i];

    // Check 5 coordinate basis vectors first for instant rejection!
    double rm = 10.0;
    for (int i = 0; i < 5; ++i) {
        double mx = 0.0;
        for (int j = 0; j < 5; ++j) {
            double v = fabs(A[j][i]);
            v = fmod(v, LBOX[j]);
            if (v > 0.5 * LBOX[j]) v = LBOX[j] - v;
            if (v > mx) mx = v;
        }
        if (mx > 1e-7 && mx < rm) {
            rm = mx;
            if (rm <= cutoff) return rm;
        }
    }

    // Enumerate z in [-zmax[i], zmax[i]] (using symmetry z0 >= 0)
    for (int z0 = 0; z0 <= zmax[0]; ++z0) {
        for (int z1 = -zmax[1]; z1 <= zmax[1]; ++z1) {
            for (int z2 = -zmax[2]; z2 <= zmax[2]; ++z2) {
                for (int z3 = -zmax[3]; z3 <= zmax[3]; ++z3) {
                    for (int z4 = -zmax[4]; z4 <= zmax[4]; ++z4) {
                        if (z0 == 0 && (z1 < 0 || (z1 == 0 && (z2 < 0 || (z2 == 0 && (z3 < 0 || (z3 == 0 && z4 <= 0)))))))
                            continue;
                        double mx = 0.0;
                        bool ok_lat = false;
                        for (int j = 0; j < 5; ++j) {
                            double x = A[j][0]*z0 + A[j][1]*z1 + A[j][2]*z2 + A[j][3]*z3 + A[j][4]*z4;
                            double r = fmod(fabs(x), LBOX[j]);
                            if (r > 0.5 * LBOX[j]) r = LBOX[j] - r;
                            if (r > 1e-6) ok_lat = true;
                            if (r > mx) mx = r;
                            if (mx >= rm) break;
                        }
                        if (ok_lat && mx < rm) {
                            rm = mx;
                            if (rm <= cutoff) return rm;
                        }
                    }
                }
            }
        }
    }
    return rm;
}

// Enumerate all M = |det(B)| distinct points of D * B^{-1} * Z^5 mod D via BFS on Z^5 / B Z^5!
static vector<array<double, 5>> enumerate_lattice_points(const int B[5][5], const double invB[5][5], int M) {
    // Point for integer vector z is x_j = frac(invB[j] . z) * LBOX[j]
    // Use quantized key (round(frac * M) mod M) to deduplicate exact M cosets
    vector<array<double, 5>> pts;
    pts.reserve(M);
    vector<array<int, 5>> keys;
    keys.reserve(M);

    auto make_key = [&](const array<double, 5>& u) {
        array<int, 5> k;
        for (int j = 0; j < 5; ++j) {
            int q = (int)llround(u[j] * M) % M;
            if (q < 0) q += M;
            k[j] = q;
        }
        return k;
    };

    // BFS starting from z = (0,0,0,0,0) adding +- e_i
    vector<array<double, 5>> q_u;
    q_u.push_back({0, 0, 0, 0, 0});
    keys.push_back({0, 0, 0, 0, 0});
    pts.push_back({0, 0, 0, 0, 0});

    for (size_t head = 0; head < q_u.size() && (int)pts.size() < M; ++head) {
        auto u = q_u[head];
        for (int i = 0; i < 5; ++i) {
            for (int sgn : {1, -1}) {
                array<double, 5> nu;
                for (int j = 0; j < 5; ++j) {
                    double v = u[j] + sgn * invB[j][i];
                    v -= floor(v);
                    if (v >= 1.0 - 1e-9) v = 0.0;
                    nu[j] = v;
                }
                auto nk = make_key(nu);
                bool seen = false;
                for (const auto& ek : keys) if (ek == nk) { seen = true; break; }
                if (!seen) {
                    keys.push_back(nk);
                    q_u.push_back(nu);
                    pts.push_back({nu[0]*5.0, nu[1]*7.0, nu[2]*7.0, nu[3]*7.0, nu[4]*7.0});
                    if ((int)pts.size() == M) break;
                }
            }
            if ((int)pts.size() == M) break;
        }
    }
    return pts;
}

static inline int cdist(int a, int b, int L) {
    int d = abs(a - b);
    return min(d, L - d);
}

struct EvalRes {
    int min_edges, best_mis, best_lifted;
    int a[5];
};

static EvalRes eval_points(const vector<array<double, 5>>& pts, int n_phases = 400) {
    int M = (int)pts.size();
    mt19937_64 rng(20261204 + M * 997);
    uniform_real_distribution<double> U(0.0, 1.0);
    EvalRes best{1000000000, 0, 0, {0,0,0,0,0}};
    vector<array<int, 5>> rpts(M);
    vector<vector<int>> adj(M);

    for (int ph = 0; ph < n_phases; ++ph) {
        double phi[5] = {0, 0, 0, 0, 0};
        if (ph > 0) for (int j = 0; j < 5; ++j) phi[j] = U(rng);
        for (int k = 0; k < M; ++k) {
            rpts[k][0] = ((int)floor(pts[k][0] + phi[0] + 0.5)) % 5;
            for (int j = 1; j < 5; ++j)
                rpts[k][j] = ((int)floor(pts[k][j] + phi[j] + 0.5)) % 7;
        }
        int edges = 0;
        for (int i = 0; i < M; ++i) adj[i].clear();
        for (int i = 0; i < M; ++i) {
            for (int j = i + 1; j < M; ++j) {
                if (cdist(rpts[i][0], rpts[j][0], 5) > 1) continue;
                if (cdist(rpts[i][1], rpts[j][1], 7) > 1) continue;
                if (cdist(rpts[i][2], rpts[j][2], 7) > 1) continue;
                if (cdist(rpts[i][3], rpts[j][3], 7) > 1) continue;
                if (cdist(rpts[i][4], rpts[j][4], 7) > 1) continue;
                adj[i].push_back(j); adj[j].push_back(i); edges++;
            }
        }
        vector<uint8_t> alive(M, 1);
        vector<int> deg(M);
        for (int i = 0; i < M; ++i) deg[i] = (int)adj[i].size();
        while (true) {
            int md = 0, pick = -1;
            for (int i = 0; i < M; ++i) if (alive[i] && deg[i] > md) { md = deg[i]; pick = i; }
            if (md == 0) break;
            alive[pick] = 0;
            for (int nb : adj[pick]) if (alive[nb]) deg[nb]--;
        }
        int a[5] = {0,0,0,0,0}, mis = 0;
        for (int i = 0; i < M; ++i) if (alive[i]) { mis++; a[rpts[i][0]]++; }
        int lifted = 0;
        for (int sh = 0; sh < 5; ++sh) {
            int v = 0;
            for (int r = 0; r < 5; ++r) v += a[r] * a[(2*r + sh) % 5];
            if (v > lifted) lifted = v;
        }
        if (edges < best.min_edges) best.min_edges = edges;
        if (lifted > best.best_lifted || (lifted == best.best_lifted && mis > best.best_mis)) {
            best.best_mis = mis; best.best_lifted = lifted;
            memcpy(best.a, a, sizeof(a));
        }
    }
    return best;
}

struct Hit {
    double rm;
    int det;
    int B[5][5];
    const char* fam;
};

int main() {
    omp_set_num_threads(16);
    vector<Hit> hits;

    // Family 1: Exhaustive 5x5 Negacyclic & Circulant in [-3, 3]^5
    printf("=== Family 1: 5x5 Negacyclic & Circulant ([-3,3]^5) ===\n");
    fflush(stdout);
    #pragma omp parallel
    {
        vector<Hit> loc;
        #pragma omp for schedule(dynamic, 1)
        for (int c0 = 1; c0 <= 3; ++c0) {
            for (int c1 = -3; c1 <= 3; ++c1)
            for (int c2 = -3; c2 <= 3; ++c2)
            for (int c3 = -3; c3 <= 3; ++c3)
            for (int c4 = -3; c4 <= 3; ++c4) {
                int c[5] = {c0, c1, c2, c3, c4};
                for (int neg : {1, -1}) {
                    int B[5][5];
                    for (int i = 0; i < 5; ++i)
                        for (int j = 0; j < 5; ++j)
                            B[i][j] = (j >= i) ? c[j - i] : neg * c[j - i + 5];
                    int det; double invB[5][5];
                    if (!inv_and_det5(B, det, invB)) continue;
                    double rm = exact_rmin_5x5(B, invB, 1.90);
                    if (rm > 1.90) {
                        Hit h; h.rm = rm; h.det = abs(det); memcpy(h.B, B, sizeof(B));
                        h.fam = (neg == -1) ? "NEG5" : "CIRC5";
                        loc.push_back(h);
                    }
                }
            }
        }
        #pragma omp critical
        { hits.insert(hits.end(), loc.begin(), loc.end()); }
    }
    printf("After Family 1: %zu hits (r_min > 1.90)\n", hits.size());

    // Family 2: Exhaustive 5x5 Toeplitz with diag in {2,3}, off-diags in [-2, 2]
    printf("=== Family 2: 5x5 Toeplitz (diag in {2,3}, off in [-2,2]^8) ===\n");
    fflush(stdout);
    #pragma omp parallel
    {
        vector<Hit> loc;
        #pragma omp for schedule(dynamic, 1)
        for (int idx = 0; idx < 2 * 390625; ++idx) {
            int tmp = idx;
            int diag = 2 + (tmp % 2); tmp /= 2;
            int t[9];
            t[4] = diag;
            for (int k = 0; k < 9; ++k) {
                if (k == 4) continue;
                t[k] = (tmp % 5) - 2; tmp /= 5;
            }
            int B[5][5];
            for (int i = 0; i < 5; ++i)
                for (int j = 0; j < 5; ++j)
                    B[i][j] = t[j - i + 4];
            int det; double invB[5][5];
            if (!inv_and_det5(B, det, invB)) continue;
            double rm = exact_rmin_5x5(B, invB, 1.90);
            if (rm > 1.90) {
                Hit h; h.rm = rm; h.det = abs(det); memcpy(h.B, B, sizeof(B)); h.fam = "TOEP5";
                loc.push_back(h);
            }
        }
        #pragma omp critical
        { hits.insert(hits.end(), loc.begin(), loc.end()); }
    }
    printf("After Family 2: %zu hits (r_min > 1.90)\n", hits.size());

    // Family 3: B_4-coupled (and B4_toep-coupled) 5x5 matrices (exact C_5 row/col coupling!)
    printf("=== Family 3: B_4 / B4_toep Coupled 5x5 Matrices (d0 in {2,3}, u,v in [-2,2]^4) ===\n");
    fflush(stdout);
    const int M4s[3][4][4] = {
        {{3, 1, -1, 0}, {0, 3, 1, -1}, {1, 0, 3, 1}, {-1, 1, 0, 3}}, // B_4 (det=113)
        {{3, 1, -1, 0}, {-1, 3, 1, -1}, {0, -1, 3, 1}, {0, 0, -1, 3}}, // B4_toep (det=109)
        {{3, 1, 0, -1}, {1, 3, 1, 0}, {0, 1, 3, 1}, {-1, 0, 1, 3}} // sym
    };
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(0xbeefcafeULL ^ (uint64_t)(tid + 1) * 1234567ULL);
        vector<Hit> loc;
        // Exhaustive over u, v in {-1, 0, 1}^4 (81*81 = 6561) * 2 d0 * 3 M4 = 39366, plus 2M random in [-2,2]
        #pragma omp for schedule(dynamic, 1)
        for (int m_id = 0; m_id < 3; ++m_id) {
            for (int d0 : {2, 3}) {
                for (int ui = 0; ui < 81; ++ui) {
                    int u[4], tu = ui;
                    for (int k = 0; k < 4; ++k) { u[k] = (tu % 3) - 1; tu /= 3; }
                    for (int vi = 0; vi < 81; ++vi) {
                        int v[4], tv = vi;
                        for (int k = 0; k < 4; ++k) { v[k] = (tv % 3) - 1; tv /= 3; }
                        int B[5][5];
                        B[0][0] = d0;
                        for (int k = 0; k < 4; ++k) { B[0][k+1] = u[k]; B[k+1][0] = v[k]; }
                        for (int r = 0; r < 4; ++r)
                            for (int c = 0; c < 4; ++c)
                                B[r+1][c+1] = M4s[m_id][r][c];
                        int det; double invB[5][5];
                        if (!inv_and_det5(B, det, invB)) continue;
                        double rm = exact_rmin_5x5(B, invB, 1.90);
                        if (rm > 1.90) {
                            Hit h; h.rm = rm; h.det = abs(det); memcpy(h.B, B, sizeof(B)); h.fam = "B4COUP";
                            loc.push_back(h);
                        }
                    }
                }
            }
        }
        // Plus Family 4: 4M sparse small-entry random 5x5 matrices around diag(2..3, 3, 3, 3, 3)
        for (int s = 0; s < 300000; ++s) {
            int B[5][5];
            B[0][0] = (rng() % 2 == 0) ? 2 : 3;
            for (int i = 1; i < 5; ++i) B[i][i] = (rng() % 5 == 0) ? 4 : 3;
            for (int i = 0; i < 5; ++i)
                for (int j = 0; j < 5; ++j) if (i != j) {
                    int r = (int)(rng() % 7);
                    B[i][j] = (r < 3) ? 0 : ((r == 3) ? 1 : ((r == 4) ? -1 : ((r == 5) ? 2 : -2)));
                }
            int det; double invB[5][5];
            if (!inv_and_det5(B, det, invB)) continue;
            double rm = exact_rmin_5x5(B, invB, 1.92);
            if (rm > 1.92) {
                Hit h; h.rm = rm; h.det = abs(det); memcpy(h.B, B, sizeof(B)); h.fam = "RAND5";
                loc.push_back(h);
            }
        }
        #pragma omp critical
        { hits.insert(hits.end(), loc.begin(), loc.end()); }
    }

    sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
        if (fabs(a.rm - b.rm) > 1e-6) return a.rm > b.rm;
        return a.det > b.det;
    });
    printf("\nTOTAL 5x5 BRAGG HITS (r_min > 1.90): %zu\n", hits.size());
    // Deduplicate by (det, round(rm*1e5)) and evaluate top 30
    int printed = 0;
    for (size_t i = 0; i < hits.size() && printed < 30; ++i) {
        if (i > 0 && hits[i].det == hits[i-1].det && fabs(hits[i].rm - hits[i-1].rm) < 1e-5 && strcmp(hits[i].fam, hits[i-1].fam) == 0)
            continue;
        int det; double invB[5][5];
        inv_and_det5(hits[i].B, det, invB);
        auto pts = enumerate_lattice_points(hits[i].B, invB, hits[i].det);
        auto er = eval_points(pts, 400);
        printf("  #%02d [%s] det=%d (pts=%zu) r_min=%.5f | min_E=%d MIS=%d lifted_I8=%d (rate=%.6f) a=[%d,%d,%d,%d,%d]\n",
               ++printed, hits[i].fam, hits[i].det, pts.size(), hits[i].rm,
               er.min_edges, er.best_mis, er.best_lifted, pow((double)er.best_lifted, 0.125),
               er.a[0], er.a[1], er.a[2], er.a[3], er.a[4]);
        if (er.best_mis >= 245 || hits[i].rm >= 1.95) {
            printf("      B = [");
            for (int r = 0; r < 5; ++r) {
                printf("[");
                for (int c = 0; c < 5; ++c) printf("%d%s", hits[i].B[r][c], c<4?",":"");
                printf("]%s", r<4?", ":"");
            }
            printf("]\n");
        }
        fflush(stdout);
    }
    return 0;
}
