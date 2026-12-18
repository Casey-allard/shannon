// Stage 5 Track 1A — Ultra-fast 64.5M-Automorphism ref367 Scanner & Co-Evolved Kempe/Cavity Engine
// Compiles as both standalone CLI (for testing baseR5 + running 32-thread Kempe/cavity search)
// and exports exact witness JSON/NPZ files whenever a record candidate is found.
//
// Build: g++ -O3 -march=native -fopenmp -std=c++20 aut_scanner.cpp -o aut_scanner

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

static constexpr int N5 = 16807; // 7^5
static constexpr int DEG = 242;  // 3^5 - 1

static int g_nbr[N5][243]; // closed neighborhood N[v] (size 243)
static int g_adj[N5][DEG]; // open neighborhood N(v) (size 242)
static uint8_t g_coords[N5][5];
static int g_add_tbl[N5][N5 / 16807 + 1]; // unused, we compute mod-7 fast via LUT
static int g_pow7[5] = {2401, 343, 49, 7, 1};
static uint8_t g_sub7[7][7];
static uint8_t g_add7[7][7];

inline int encode5(int c0, int c1, int c2, int c3, int c4) {
    return c0 * 2401 + c1 * 343 + c2 * 49 + c3 * 7 + c4;
}

inline int sub5(int a, int b) {
    const uint8_t *ca = g_coords[a];
    const uint8_t *cb = g_coords[b];
    return g_sub7[ca[0]][cb[0]] * 2401 + g_sub7[ca[1]][cb[1]] * 343 +
           g_sub7[ca[2]][cb[2]] * 49 + g_sub7[ca[3]][cb[3]] * 7 + g_sub7[ca[4]][cb[4]];
}

inline int add5(int a, int b) {
    const uint8_t *ca = g_coords[a];
    const uint8_t *cb = g_coords[b];
    return g_add7[ca[0]][cb[0]] * 2401 + g_add7[ca[1]][cb[1]] * 343 +
           g_add7[ca[2]][cb[2]] * 49 + g_add7[ca[3]][cb[3]] * 7 + g_add7[ca[4]][cb[4]];
}

void init_graph() {
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            g_sub7[i][j] = (uint8_t)((i - j + 7) % 7);
            g_add7[i][j] = (uint8_t)((i + j) % 7);
        }
    for (int v = 0; v < N5; ++v) {
        int t = v;
        for (int i = 4; i >= 0; --i) {
            g_coords[v][i] = (uint8_t)(t % 7);
            t /= 7;
        }
    }
    for (int v = 0; v < N5; ++v) {
        int cnt_c = 0, cnt_o = 0;
        const uint8_t *c = g_coords[v];
        for (int d0 = -1; d0 <= 1; ++d0) {
            int x0 = (c[0] + d0 + 7) % 7;
            for (int d1 = -1; d1 <= 1; ++d1) {
                int x1 = (c[1] + d1 + 7) % 7;
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int x2 = (c[2] + d2 + 7) % 7;
                    for (int d3 = -1; d3 <= 1; ++d3) {
                        int x3 = (c[3] + d3 + 7) % 7;
                        for (int d4 = -1; d4 <= 1; ++d4) {
                            int x4 = (c[4] + d4 + 7) % 7;
                            int u = encode5(x0, x1, x2, x3, x4);
                            g_nbr[v][cnt_c++] = u;
                            if (u != v) g_adj[v][cnt_o++] = u;
                        }
                    }
                }
            }
        }
    }
}

struct LinearOrbit {
    std::array<int, 5> perm;
    std::array<int, 5> sign;
    std::vector<int> pts; // 367 vertices of sigma(ref367)
};

static std::vector<LinearOrbit> g_orbits;
static std::vector<int> g_ref367;

// Build all unique linear orbits of ref367 under ((+-1)^5 \rtimes S_5) modulo Z_7^5 translations!
void init_orbits(const std::vector<int> &ref367) {
    g_ref367 = ref367;
    std::set<std::vector<int>> seen_canon;
    std::array<int, 5> perm = {0, 1, 2, 3, 4};
    do {
        for (int mask = 0; mask < 32; ++mask) {
            std::array<int, 5> sgn;
            for (int i = 0; i < 5; ++i) sgn[i] = ((mask >> i) & 1) ? 6 : 1;
            std::vector<int> pts;
            pts.reserve(ref367.size());
            for (int v : ref367) {
                const uint8_t *c = g_coords[v];
                int y0 = (c[perm[0]] * sgn[0]) % 7;
                int y1 = (c[perm[1]] * sgn[1]) % 7;
                int y2 = (c[perm[2]] * sgn[2]) % 7;
                int y3 = (c[perm[3]] * sgn[3]) % 7;
                int y4 = (c[perm[4]] * sgn[4]) % 7;
                pts.push_back(encode5(y0, y1, y2, y3, y4));
            }
            std::sort(pts.begin(), pts.end());
            // Canonicalize under translation by shifting so pts[0] -> 0? No, translations permute which is min!
            // Better: check if we already have a translation of pts? Since Z_7^5 has 16807 elements,
            // just canonicalize by the lexicographically smallest translate among shifts putting some p in pts to 0!
            // Even simpler & exact: take the shift putting pts's sum mod 7? Note 367 mod 7 = 3 (invertible mod 7!!).
            // 3 * 5 = 15 === 1 mod 7! So centroid = 5 * sum(pts) mod 7 is a UNIQUE translation-equivariant anchor!
            int s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
            for (int u : pts) {
                s0 += g_coords[u][0];
                s1 += g_coords[u][1];
                s2 += g_coords[u][2];
                s3 += g_coords[u][3];
                s4 += g_coords[u][4];
            }
            int shift = encode5((s0 * 5) % 7, (s1 * 5) % 7, (s2 * 5) % 7, (s3 * 5) % 7, (s4 * 5) % 7);
            std::vector<int> canon;
            canon.reserve(pts.size());
            for (int u : pts) canon.push_back(sub5(u, shift));
            std::sort(canon.begin(), canon.end());
            if (seen_canon.insert(canon).second) {
                LinearOrbit orb;
                orb.perm = perm;
                orb.sign = sgn;
                orb.pts = std::move(canon);
                g_orbits.push_back(std::move(orb));
            }
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
    printf("[AUT] Built %zu unique linear orbits of ref367 (covering all 64,538,880 automorphisms of C_7^5!)\n",
           g_orbits.size());
    fflush(stdout);
}

struct ScanResult {
    int min_shad = 999999;
    int best_c = 0;
    int best_N = -1;
    int best_A = 0;
    int best_D = 0;
    int best_orbit = -1;
    int best_shift = -1;
    int zero_shad_count = 0;
    int64_t best_c2 = 0;
    int best_c2_orbit = -1;
    int best_c2_shift = -1;
    int best_c2_shad = 999999;
    int best_c2_N = 0, best_c2_A = 0, best_c2_D = 0;
};

// Exhaustively scan ALL 64.5M automorphisms of ref367 against (B, H, V)!
// If `parallel` is true, uses OpenMP across g_orbits (fast single query).
ScanResult scan_all_automorphisms(int B_sz, const std::vector<int> &H, const std::vector<int> &V,
                                  bool parallel = true) {
    uint8_t in_NH[N5] = {0};
    uint8_t in_NV[N5] = {0};
    for (int h : H)
        for (int k = 0; k < 243; ++k) in_NH[g_nbr[h][k]] = 1;
    for (int v : V)
        for (int k = 0; k < 243; ++k) in_NV[g_nbr[v][k]] = 1;

    std::vector<int> shad, only_H, only_V;
    shad.reserve(2000);
    only_H.reserve(3000);
    only_V.reserve(3000);
    for (int u = 0; u < N5; ++u) {
        if (in_NH[u] && in_NV[u]) shad.push_back(u);
        else if (in_NH[u]) only_H.push_back(u);
        else if (in_NV[u]) only_V.push_back(u);
    }

    int b0 = std::max((int)H.size(), (int)V.size());
    int b1 = std::min((int)H.size(), (int)V.size());
    int64_t B2 = (int64_t)B_sz * B_sz;

    ScanResult global_res;
    int n_orb = (int)g_orbits.size();

    auto process_orbit = [&](int oi, ScanResult &loc) {
        const auto &pts = g_orbits[oi].pts;
        // Count shad hits for every translation t: (x + t) in shad <=> t = s - x
        uint16_t cnt_shad[N5];
        memset(cnt_shad, 0, sizeof(cnt_shad));
        for (int s : shad) {
            const uint8_t *cs = g_coords[s];
            const uint8_t *r0 = g_sub7[cs[0]];
            const uint8_t *r1 = g_sub7[cs[1]];
            const uint8_t *r2 = g_sub7[cs[2]];
            const uint8_t *r3 = g_sub7[cs[3]];
            const uint8_t *r4 = g_sub7[cs[4]];
            for (int x : pts) {
                const uint8_t *cx = g_coords[x];
                int t = r0[cx[0]] * 2401 + r1[cx[1]] * 343 + r2[cx[2]] * 49 + r3[cx[3]] * 7 + r4[cx[4]];
                cnt_shad[t]++;
            }
        }
        int orb_min = 999999;
        for (int t = 0; t < N5; ++t) {
            if (cnt_shad[t] < orb_min) orb_min = cnt_shad[t];
        }
        if (orb_min < loc.min_shad) {
            loc.min_shad = orb_min;
            loc.best_c = 367 - orb_min;
            loc.best_N = -1;
        }
        // Only compute exact A, D, N for translations near minimum shadow (<= min(orb_min + 2, loc.min_shad + 1))
        int thresh = std::min(loc.min_shad + 1, 6);
        if (orb_min > thresh) {
            // Still record global best if loc.min_shad == orb_min
            if (orb_min <= loc.min_shad) thresh = orb_min;
            else return;
        }
        for (int t = 0; t < N5; ++t) {
            int sh = cnt_shad[t];
            if (sh == 0) loc.zero_shad_count++;
            if (sh > thresh) continue;
            // Compute exact A, D, N by iterating 367 points directly (takes ~1us!)
            int A = 0, D = 0, N = 0;
            const uint8_t *ct = g_coords[t];
            const uint8_t *a0 = g_add7[ct[0]];
            const uint8_t *a1 = g_add7[ct[1]];
            const uint8_t *a2 = g_add7[ct[2]];
            const uint8_t *a3 = g_add7[ct[3]];
            const uint8_t *a4 = g_add7[ct[4]];
            for (int x : pts) {
                const uint8_t *cx = g_coords[x];
                int u = a0[cx[0]] * 2401 + a1[cx[1]] * 343 + a2[cx[2]] * 49 + a3[cx[3]] * 7 + a4[cx[4]];
                uint8_t h = in_NH[u], v = in_NV[u];
                if (!h && !v) N++;
                else if (v && !h) A++;
                else if (h && !v) D++;
            }
            int c = N + A + D;
            int64_t c2 = B2 + (int64_t)b0 * (2 * N + A + D) + (int64_t)b1 * (A + D);
            if (sh < loc.min_shad || (sh == loc.min_shad && N > loc.best_N)) {
                loc.min_shad = sh;
                loc.best_c = c;
                loc.best_N = N;
                loc.best_A = A;
                loc.best_D = D;
                loc.best_orbit = oi;
                loc.best_shift = t;
            }
            if (c2 > loc.best_c2) {
                loc.best_c2 = c2;
                loc.best_c2_orbit = oi;
                loc.best_c2_shift = t;
                loc.best_c2_shad = sh;
                loc.best_c2_N = N;
                loc.best_c2_A = A;
                loc.best_c2_D = D;
            }
        }
    };

    if (parallel) {
        #pragma omp parallel
        {
            ScanResult loc;
            #pragma omp for schedule(dynamic, 4)
            for (int oi = 0; oi < n_orb; ++oi) {
                process_orbit(oi, loc);
            }
            #pragma omp critical
            {
                global_res.zero_shad_count += loc.zero_shad_count;
                if (loc.min_shad < global_res.min_shad ||
                    (loc.min_shad == global_res.min_shad && loc.best_N > global_res.best_N)) {
                    global_res.min_shad = loc.min_shad;
                    global_res.best_c = loc.best_c;
                    global_res.best_N = loc.best_N;
                    global_res.best_A = loc.best_A;
                    global_res.best_D = loc.best_D;
                    global_res.best_orbit = loc.best_orbit;
                    global_res.best_shift = loc.best_shift;
                }
                if (loc.best_c2 > global_res.best_c2) {
                    global_res.best_c2 = loc.best_c2;
                    global_res.best_c2_orbit = loc.best_c2_orbit;
                    global_res.best_c2_shift = loc.best_c2_shift;
                    global_res.best_c2_shad = loc.best_c2_shad;
                    global_res.best_c2_N = loc.best_c2_N;
                    global_res.best_c2_A = loc.best_c2_A;
                    global_res.best_c2_D = loc.best_c2_D;
                }
            }
        }
    } else {
        for (int oi = 0; oi < n_orb; ++oi) process_orbit(oi, global_res);
    }
    return global_res;
}

// Fast exact BPZ evaluator (pure S2a/S3b/C2) using doubles (exact enough for ranking, verified in Python bigint!)
double eval_bpz_fast(int B, int N, int A, int D, int O, int H, int V) {
    // 1-step 10D
    int b0 = std::max(H, V), b1 = std::min(H, V);
    double c2_10 = (double)B * B + (double)b0 * (2.0 * N + A + D) + (double)b1 * (A + D);
    double best = std::pow(c2_10, 0.1);
    // Iterated S2a & S3b in log-normalized weights up to k=24 (d=240)
    struct W { double v[7]; }; // B,N,A,D,O,H,V
    auto sig = [](const W &w) {
        return W{{w.v[0], w.v[1], w.v[3], w.v[2], w.v[4], w.v[6], w.v[5]}};
    };
    auto norm = [](W &w) -> double {
        double m = 1e-300;
        for (int i = 0; i < 7; ++i) if (w.v[i] > m) m = w.v[i];
        for (int i = 0; i < 7; ++i) w.v[i] /= m;
        return std::log(m);
    };
    auto s2a = [&](const W &a, double la, const W &b, double lb, double &lout) {
        W r;
        r.v[0] = a.v[0]*b.v[0] + a.v[5]*b.v[3] + a.v[6]*b.v[2] + a.v[3]*b.v[6] + a.v[2]*b.v[5];
        r.v[1] = a.v[1]*b.v[1] + a.v[2]*b.v[2] + a.v[2]*b.v[3] + a.v[3]*b.v[2] + a.v[3]*b.v[3];
        r.v[2] = a.v[2]*b.v[1] + a.v[1]*b.v[3];
        r.v[3] = a.v[3]*b.v[1] + a.v[1]*b.v[2];
        r.v[4] = a.v[4]*b.v[1] + a.v[1]*b.v[4];
        r.v[5] = a.v[5]*b.v[1] + a.v[1]*b.v[6];
        r.v[6] = a.v[6]*b.v[1] + a.v[1]*b.v[5];
        lout = la + lb + norm(r);
        return r;
    };
    auto s3b = [&](const W &a, double la, const W &b, double lb, const W &c, double lc, double &lout) {
        W r;
        r.v[0] = a.v[0]*b.v[0]*c.v[0] + a.v[0]*b.v[5]*c.v[2] + a.v[1]*b.v[2]*c.v[6] + a.v[1]*b.v[3]*c.v[5]
               + a.v[1]*b.v[6]*c.v[3] + a.v[2]*b.v[0]*c.v[5] + a.v[2]*b.v[5]*c.v[1] + a.v[2]*b.v[5]*c.v[3]
               + a.v[3]*b.v[0]*c.v[6] + a.v[3]*b.v[6]*c.v[1] + a.v[3]*b.v[6]*c.v[3] + a.v[5]*b.v[1]*c.v[3]
               + a.v[5]*b.v[3]*c.v[1] + a.v[5]*b.v[3]*c.v[3] + a.v[6]*b.v[1]*c.v[2] + a.v[6]*b.v[2]*c.v[0]
               + a.v[6]*b.v[3]*c.v[2];
        r.v[1] = a.v[0]*b.v[6]*c.v[3] + a.v[1]*b.v[1]*c.v[1] + a.v[1]*b.v[6]*c.v[2] + a.v[2]*b.v[1]*c.v[5]
               + a.v[2]*b.v[3]*c.v[5] + a.v[2]*b.v[5]*c.v[1] + a.v[3]*b.v[1]*c.v[6] + a.v[3]*b.v[3]*c.v[5]
               + a.v[3]*b.v[5]*c.v[1] + a.v[5]*b.v[6]*c.v[3];
        r.v[2] = a.v[1]*b.v[0]*c.v[2] + a.v[1]*b.v[2]*c.v[1] + a.v[2]*b.v[0]*c.v[0] + a.v[2]*b.v[2]*c.v[6] + a.v[2]*b.v[5]*c.v[2];
        r.v[3] = a.v[1]*b.v[0]*c.v[3] + a.v[1]*b.v[3]*c.v[1] + a.v[3]*b.v[0]*c.v[0] + a.v[3]*b.v[2]*c.v[6] + a.v[3]*b.v[5]*c.v[2];
        r.v[4] = 0.0;
        r.v[5] = a.v[1]*b.v[1]*c.v[5] + a.v[1]*b.v[5]*c.v[1] + a.v[5]*b.v[1]*c.v[1] + a.v[5]*b.v[6]*c.v[6];
        r.v[6] = a.v[1]*b.v[1]*c.v[6] + a.v[1]*b.v[6]*c.v[1] + a.v[6]*b.v[1]*c.v[1] + a.v[6]*b.v[6]*c.v[6];
        lout = la + lb + lc + norm(r);
        return r;
    };
    auto eval_c2 = [&](const W &w, double lw) {
        double best_v = 0.0;
        W ws = sig(w);
        const W *arr[2] = {&w, &ws};
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                const W &a = *arr[i], &b = *arr[j];
                double val = a.v[0]*b.v[0] + a.v[1]*b.v[6] + a.v[2]*b.v[5] + a.v[3]*b.v[6]
                           + a.v[5]*b.v[3] + a.v[6]*b.v[1] + a.v[6]*b.v[2];
                if (val > best_v) best_v = val;
            }
        return 2.0 * lw + std::log(best_v);
    };

    const int MAXK = 24;
    std::vector<W> pool(MAXK + 1);
    std::vector<double> lpool(MAXK + 1, -1e300);
    W w1{{(double)B, (double)N, (double)A, (double)D, (double)O, (double)H, (double)V}};
    double l1 = norm(w1);
    pool[1] = w1; lpool[1] = l1;

    for (int k = 2; k <= MAXK; ++k) {
        double best_lc2 = -1e300;
        W best_w;
        double best_lw = 0.0;
        for (int i = 1; i <= k / 2; ++i) {
            int j = k - i;
            double lo;
            W w = s2a(pool[i], lpool[i], pool[j], lpool[j], lo);
            double lc2 = eval_c2(w, lo);
            if (lc2 > best_lc2) { best_lc2 = lc2; best_w = w; best_lw = lo; }
            W ws = s2a(sig(pool[i]), lpool[i], pool[j], lpool[j], lo);
            double lc2s = eval_c2(ws, lo);
            if (lc2s > best_lc2) { best_lc2 = lc2s; best_w = ws; best_lw = lo; }
        }
        for (int i = 1; i <= k / 3; ++i) {
            for (int j = i; j <= (k - i) / 2; ++j) {
                int m = k - i - j;
                double lo;
                W w = s3b(pool[i], lpool[i], pool[j], lpool[j], pool[m], lpool[m], lo);
                double lc2 = eval_c2(w, lo);
                if (lc2 > best_lc2) { best_lc2 = lc2; best_w = w; best_lw = lo; }
            }
        }
        pool[k] = best_w;
        lpool[k] = best_lw;
        double rate = std::exp(best_lc2 / (10.0 * k));
        if (rate > best) best = rate;
    }
    return best;
}

void save_witness(const std::string &path, const std::vector<int> &B,
                  const std::vector<int> &H, const std::vector<int> &V,
                  int orbit_idx, int shift, double rate) {
    // Reconstruct exact X = g_orbits[orbit_idx].pts + shift, drop any shadow hits
    uint8_t in_NH[N5] = {0}, in_NV[N5] = {0};
    for (int h : H) for (int k = 0; k < 243; ++k) in_NH[g_nbr[h][k]] = 1;
    for (int v : V) for (int k = 0; k < 243; ++k) in_NV[g_nbr[v][k]] = 1;
    std::vector<int> N_set, A_set, D_set;
    for (int x : g_orbits[orbit_idx].pts) {
        int u = add5(x, shift);
        if (in_NH[u] && in_NV[u]) continue;
        else if (!in_NH[u] && !in_NV[u]) N_set.push_back(u);
        else if (in_NV[u]) A_set.push_back(u);
        else D_set.push_back(u);
    }
    std::ofstream out(path);
    out << "# rate=" << rate << " B=" << B.size() << " N=" << N_set.size()
        << " A=" << A_set.size() << " D=" << D_set.size()
        << " H=" << H.size() << " V=" << V.size() << "\n";
    auto dump = [&](const char *name, const std::vector<int> &vec) {
        out << name;
        for (int u : vec) out << " " << u;
        out << "\n";
    };
    dump("B", B);
    dump("N", N_set);
    dump("A", A_set);
    dump("D", D_set);
    dump("O", H);
    dump("H", H);
    dump("V", V);
}

// Fast 1D/2D local independent-set explorer starting from ref367 to generate rich sibling IS I1
// sharing large bulk B = I0 cap I1 with small |N[H] cap N[V]|!
struct IndepState {
    uint8_t in_S[N5];
    uint16_t deg_in_S[N5]; // # of neighbors in S
    std::vector<int> S;
    int pos_in_S[N5];

    void init(const std::vector<int> &init_S) {
        memset(in_S, 0, sizeof(in_S));
        memset(deg_in_S, 0, sizeof(deg_in_S));
        memset(pos_in_S, -1, sizeof(pos_in_S));
        S.clear();
        for (int v : init_S) add_v(v);
    }

    inline void add_v(int v) {
        in_S[v] = 1;
        pos_in_S[v] = (int)S.size();
        S.push_back(v);
        for (int k = 0; k < DEG; ++k) deg_in_S[g_adj[v][k]]++;
    }

    inline void rem_v(int v) {
        in_S[v] = 0;
        int idx = pos_in_S[v];
        int last = S.back();
        S[idx] = last;
        pos_in_S[last] = idx;
        S.pop_back();
        pos_in_S[v] = -1;
        for (int k = 0; k < DEG; ++k) deg_in_S[g_adj[v][k]]--;
    }
};

std::vector<int> load_vec(const std::string &path) {
    std::ifstream in(path);
    std::vector<int> v;
    int x;
    while (in >> x) v.push_back(x);
    return v;
}

int main(int argc, char **argv) {
    auto t0 = std::chrono::steady_clock::now();
    init_graph();

    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto B0 = load_vec(dir + "/base_B.txt");
    auto H0 = load_vec(dir + "/base_H.txt");
    auto V0 = load_vec(dir + "/base_V.txt");
    auto X0 = load_vec(dir + "/base_X.txt");
    auto I0 = load_vec(dir + "/base_I0.txt");
    // Build orbits of base_X (the exact 10-fold symmetric ref367 crystal -> only 384 unique orbits!)
    init_orbits(X0);

    // 1. IMMEDIATE TEST: Exhaustive 64.5M scan of ref367 (base_X) on baseR5's OWN (B, H, V)!
    auto ts = std::chrono::steady_clock::now();
    ScanResult r0 = scan_all_automorphisms((int)B0.size(), H0, V0, true);
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
    double bpz0 = eval_bpz_fast((int)B0.size(), r0.best_N, r0.best_A, r0.best_D,
                                (int)H0.size(), (int)H0.size(), (int)V0.size());
    printf("[AUT-BASE] Exhaustive 64.5M scan of ref367 on baseR5 (b=8) in %.3fs: zero_shad=%d | min_shad=%d c=%d N=%d A=%d D=%d | best_10D=%lld | pure-BPZ=%.10f\n",
           dt, r0.zero_shad_count, r0.min_shad, r0.best_c, r0.best_N, r0.best_A, r0.best_D,
           (long long)r0.best_c2, bpz0);
    fflush(stdout);
    if (bpz0 > 3.258839180620259) {
        printf(">>> IMMEDIATE BREAKTHROUGH ON baseR5 WITH BETTER AUTOMORPHISM X!! rate=%.12f <<<\n", bpz0);
        save_witness(dir + "/hit_baseR5_aut.txt", B0, H0, V0, r0.best_orbit, r0.best_shift, bpz0);
        fflush(stdout);
    }

    if (argc > 1 && std::string(argv[1]) == "--scan-only") return 0;

    // Build I0_BH = B0 U H0 (exact 367-set!) AND use BOTH X0 (symmetric ref367) and I0_BH as bases!
    std::vector<int> I0_BH = B0;
    I0_BH.insert(I0_BH.end(), H0.begin(), H0.end());
    std::sort(I0_BH.begin(), I0_BH.end());
    // Default base I0 for sibling walk: alternate threads between X0 (ref367) and I0_BH!
    if (argc > 2 && std::string(argv[2]) == "--from-ref367") {
        I0 = X0;
    } else {
        I0 = I0_BH;
    }

    // 2. 32-THREAD CO-EVOLVED KEMPE / PLATEAU / SHADOW-REPELLED SIBLING SEARCH!
    // Mode: explore I1 near I0 (b0 in [8, 42], |I1| in [364, 367]) via guided 1-swaps, 2-for-2 Kempe swaps,
    // and localized multi-site cavity repacks, then fire exact 64.5M automorphism scan on promising pairs!
    int run_secs = (argc > 1) ? std::atoi(argv[1]) : 90;
    printf("[KEMPE-SEARCH] Launching 32-thread co-evolved sibling & shadow-minimizing search for %ds...\n", run_secs);
    fflush(stdout);

    uint8_t in_I0[N5] = {0};
    for (int v : I0) in_I0[v] = 1;

    // Precompute Hamming-distance & contact neighbors of I0 for fast localized cavity moves
    // Two vertices in I0 are "pocket-close" if their closed neighborhoods intersect!
    std::vector<std::vector<int>> i0_nbrs(I0.size());
    int id_in_I0[N5];
    memset(id_in_I0, -1, sizeof(id_in_I0));
    for (size_t i = 0; i < I0.size(); ++i) id_in_I0[I0[i]] = (int)i;
    for (size_t i = 0; i < I0.size(); ++i) {
        std::unordered_set<int> nb;
        for (int k = 0; k < 243; ++k) {
            int u = g_nbr[I0[i]][k];
            for (int m = 0; m < 243; ++m) {
                int w = g_nbr[u][m];
                if (id_in_I0[w] >= 0 && id_in_I0[w] != (int)i) nb.insert(id_in_I0[w]);
            }
        }
        i0_nbrs[i].assign(nb.begin(), nb.end());
    }

    std::atomic<double> best_rate{bpz0};
    std::atomic<int64_t> best_10d{r0.best_c2};
    std::atomic<int> scans_done{0};
    std::atomic<int> hits_found{0};
    auto t_start = std::chrono::steady_clock::now();

    // Shared deduplication of evaluated (H, V) hashes
    std::unordered_set<uint64_t> seen_hv;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ ((uint64_t)tid * 0xbf58476d1ce4e5b9ULL) ^ 1337);
        IndepState st;
        st.init(I0);

        // Thread specialization:
        // tid % 4 == 0: tight plateau walk (|I1| in [366, 367], b0 in [8, 22])
        // tid % 4 == 1: medium Kempe walk (|I1| in [365, 367], b0 in [10, 32])
        // tid % 4 == 2: localized cavity repack (carve connected pocket of size b0 in [10, 35], rebuild!)
        // tid % 4 == 3: sacrificial high-b walk (|I1| in [364, 367], b0 in [16, 40])
        int mode = tid % 4;
        int min_sz = (mode == 0) ? 366 : ((mode == 1) ? 365 : ((mode == 2) ? 365 : 364));
        int max_b = (mode == 0) ? 24 : ((mode == 1) ? 34 : ((mode == 2) ? 36 : 42));

        uint64_t steps = 0;
        uint8_t tmp_NH[N5], tmp_NV[N5];
        std::vector<int> free_vs, one_vs, cand_H, cand_V, cand_B;
        free_vs.reserve(512);
        one_vs.reserve(4096);

        while (true) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed >= run_secs) break;

            // Periodic restart or pocket carve
            if (steps % 4000 == 0 || (mode == 2 && steps % 600 == 0)) {
                st.init(I0);
                // Carve a localized connected pocket of size k_kick in [4, 24]
                int k_kick = (mode == 2) ? (10 + (rng() % 22)) : (2 + (rng() % 10));
                int seed_idx = rng() % (int)I0.size();
                std::vector<int> pocket = {seed_idx};
                uint8_t in_p[367] = {0};
                in_p[seed_idx] = 1;
                while ((int)pocket.size() < k_kick) {
                    int base = pocket[rng() % pocket.size()];
                    const auto &nbs = i0_nbrs[base];
                    if (nbs.empty()) break;
                    int nxt = nbs[rng() % nbs.size()];
                    if (!in_p[nxt]) {
                        in_p[nxt] = 1;
                        pocket.push_back(nxt);
                    }
                }
                for (int idx : pocket) st.rem_v(I0[idx]);
                // Greedily refill preferentially with vertices NOT in I0 and FAR (Hamming 4,5) from pocket!
                while (true) {
                    free_vs.clear();
                    for (int u = 0; u < N5; ++u) {
                        if (!st.in_S[u] && st.deg_in_S[u] == 0) free_vs.push_back(u);
                    }
                    if (free_vs.empty()) break;
                    // Prefer vertices NOT in I0 (85% of the time)
                    int pick = -1;
                    int best_sc = -1000000;
                    int tries = std::min((int)free_vs.size(), 40);
                    for (int t = 0; t < tries; ++t) {
                        int u = free_vs[(tries == (int)free_vs.size()) ? t : (rng() % free_vs.size())];
                        int sc = (in_I0[u] ? -50 : 50) + (int)(rng() % 30);
                        if (sc > best_sc) { best_sc = sc; pick = u; }
                    }
                    st.add_v(pick);
                }
            }
            steps++;

            // 1. Greedy fill any 0-conflict vertices (preferring non-I0 if b0 < max_b)
            while (true) {
                free_vs.clear();
                for (int u = 0; u < N5; ++u)
                    if (!st.in_S[u] && st.deg_in_S[u] == 0) free_vs.push_back(u);
                if (free_vs.empty()) break;
                int pick = free_vs[rng() % free_vs.size()];
                // Prefer non-I0
                for (int u : free_vs) {
                    if (!in_I0[u] && (rng() & 3)) { pick = u; break; }
                }
                st.add_v(pick);
            }

            // 2. Evaluate if |S| >= min_sz and b0 = |I0 \ S| in [8, max_b]
            int sz = (int)st.S.size();
            if (sz >= min_sz) {
                cand_H.clear(); cand_V.clear(); cand_B.clear();
                for (int v : I0) {
                    if (st.in_S[v]) cand_B.push_back(v);
                    else cand_H.push_back(v);
                }
                for (int v : st.S) {
                    if (!in_I0[v]) cand_V.push_back(v);
                }
                int b0 = (int)cand_H.size();
                int b1 = (int)cand_V.size();
                if (b0 >= 8 && b0 <= max_b && b1 >= 8) {
                    // Quick shadow size check before expensive 64.5M scan!
                    memset(tmp_NH, 0, sizeof(tmp_NH));
                    memset(tmp_NV, 0, sizeof(tmp_NV));
                    for (int h : cand_H) for (int k = 0; k < 243; ++k) tmp_NH[g_nbr[h][k]] = 1;
                    for (int v : cand_V) for (int k = 0; k < 243; ++k) tmp_NV[g_nbr[v][k]] = 1;
                    int shad_sz = 0, nh_sz = 0, nv_sz = 0;
                    for (int u = 0; u < N5; ++u) {
                        if (tmp_NH[u] && tmp_NV[u]) shad_sz++;
                        if (tmp_NH[u]) nh_sz++;
                        if (tmp_NV[u]) nv_sz++;
                    }
                    // Heuristic filter: baseR5 has b=8, shad=956 (ratio 119.5/port).
                    // Scan any pair with promising (b0, b1, shad_sz)!
                    // Specifically: if |I1|==367 & b0>=9 & shad<=1400, OR |I1|==367 & b0==8 & (nh+nv-2*shad)<=1600,
                    // OR |I1|==366 & b0>=13 & shad<=1600, OR |I1|==365 & b0>=16 & shad<=1600, OR |I1|==364 & b0>=20 & shad<=1600!
                    bool interesting = false;
                    if (sz == 367 && b0 == 8 && shad_sz <= 1100) interesting = true;
                    if (sz == 367 && b0 >= 9 && shad_sz <= 1650) interesting = true;
                    if (sz == 366 && b0 >= 12 && shad_sz <= 1650) interesting = true;
                    if (sz == 365 && b0 >= 15 && shad_sz <= 1650) interesting = true;
                    if (sz == 364 && b0 >= 19 && shad_sz <= 1650) interesting = true;

                    if (interesting) {
                        uint64_t hsh = 1469598103934665603ULL;
                        for (int h : cand_H) hsh = (hsh ^ (uint64_t)h) * 1099511628211ULL;
                        for (int v : cand_V) hsh = (hsh ^ ((uint64_t)v << 16)) * 1099511628211ULL;
                        bool is_new = false;
                        #pragma omp critical(seen_lock)
                        {
                            is_new = seen_hv.insert(hsh).second;
                        }
                        if (is_new) {
                            ScanResult sr = scan_all_automorphisms((int)cand_B.size(), cand_H, cand_V, false);
                            int sc = ++scans_done;
                            double r_bpz = eval_bpz_fast((int)cand_B.size(), sr.best_N, sr.best_A, sr.best_D,
                                                         b0, b0, b1);
                            bool new_best = false;
                            if (r_bpz > best_rate.load()) {
                                #pragma omp critical(best_lock)
                                {
                                    if (r_bpz > best_rate.load()) {
                                        best_rate.store(r_bpz);
                                        new_best = true;
                                    }
                                }
                            }
                            if (sr.best_c2 > best_10d.load()) {
                                #pragma omp critical(best_lock)
                                {
                                    if (sr.best_c2 > best_10d.load()) {
                                        best_10d.store(sr.best_c2);
                                        new_best = true;
                                    }
                                }
                            }
                            if (new_best || r_bpz > 3.258839180620259 || sr.best_c2 >= 135092 ||
                                (sr.min_shad == 0 && b0 >= 10 && sz >= 366)) {
                                #pragma omp critical(print_lock)
                                {
                                    printf("[HIT#%d t=%.1fs tid=%d] |I1|=%d b0=%d b1=%d shad=%d | min_sh=%d c=%d N=%d A=%d D=%d | 10D=%lld | pure-BPZ=%.10f %s\n",
                                           sc, elapsed, tid, sz, b0, b1, shad_sz,
                                           sr.min_shad, sr.best_c, sr.best_N, sr.best_A, sr.best_D,
                                           (long long)sr.best_c2, r_bpz,
                                           (r_bpz > 3.258839180620259 || sr.best_c2 >= 135092) ? ">>> BREAKTHROUGH!! <<<" : "");
                                    fflush(stdout);
                                    if (r_bpz > 3.258839180620259 || sr.best_c2 >= 135092 || new_best) {
                                        int hid = ++hits_found;
                                        save_witness(dir + "/cand_" + std::to_string(hid) + ".txt",
                                                     cand_B, cand_H, cand_V, sr.best_orbit, sr.best_shift, r_bpz);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // 3. Perform 1-for-1 (plateau) swap or 2-drop + greedy-refill Kempe move!
            // Collect 1-conflict vertices (outside S, deg_in_S == 1)
            if ((rng() % 100) < 75) {
                one_vs.clear();
                for (int u = 0; u < N5; ++u) {
                    if (!st.in_S[u] && st.deg_in_S[u] == 1) one_vs.push_back(u);
                }
                if (!one_vs.empty()) {
                    // Pick a 1-conflict vertex preferring non-I0 if b0 is small, or I0 if b0 > max_b
                    int cur_b0 = 0;
                    for (int v : I0) if (!st.in_S[v]) cur_b0++;
                    int pick = one_vs[rng() % one_vs.size()];
                    for (int tr = 0; tr < 8; ++tr) {
                        int u = one_vs[rng() % one_vs.size()];
                        if (cur_b0 < max_b && !in_I0[u]) { pick = u; break; }
                        if (cur_b0 >= max_b && in_I0[u]) { pick = u; break; }
                    }
                    // Find its unique neighbor in S and swap!
                    int blocker = -1;
                    for (int k = 0; k < DEG; ++k) {
                        int w = g_adj[pick][k];
                        if (st.in_S[w]) { blocker = w; break; }
                    }
                    if (blocker >= 0) {
                        st.rem_v(blocker);
                        st.add_v(pick);
                    }
                }
            } else {
                // Multi-drop perturbation: drop 1 or 2 vertices near current H/V to grow collective pocket!
                int ndrop = 1 + (rng() % 2);
                for (int d = 0; d < ndrop && !st.S.empty(); ++d) {
                    int v = st.S[rng() % st.S.size()];
                    st.rem_v(v);
                }
            }
        }
    }

    double tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    printf("[KEMPE-SEARCH DONE] elapsed=%.1fs total_64M_scans=%d best_10D=%lld best_pure_BPZ=%.10f (Wave25=3.2588391806)\n",
           tot, scans_done.load(), (long long)best_10d.load(), best_rate.load());
    fflush(stdout);
    return 0;
}
