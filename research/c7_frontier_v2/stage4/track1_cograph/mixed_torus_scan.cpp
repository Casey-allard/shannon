// mixed_torus_scan.cpp
// Blazing-fast OpenMP Mixed-Torus Bragg / Rank-1 Lattice Scanner for:
//   (1) C_5 x C_7^3 on T_5 x T_7^3 (D=4, target |I| >= 78 -> |I_6| >= 1,217, rate >= 3.2675!)
//   (2) C_5 x C_7^4 on T_5 x T_7^4 (D=5, target |I| >= 253 -> |I_8| >= 12,802, rate >= 3.2614!)
//
// Compile (zero /tmp):
//   mkdir -p .build_tmp && TMPDIR="$(pwd)/.build_tmp" g++ -pipe -O3 -march=native -fopenmp -std=c++17 mixed_torus_scan.cpp -o mixed_torus_scan && rm -rf .build_tmp

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <omp.h>
#include <random>
#include <tuple>
#include <vector>

using namespace std;

inline double torus_dist(int k, int g, int M, double L) {
    int r = (int)(((long long)k * g) % M);
    if (r > M - r) r = M - r;
    return (L * (double)r) / (double)M;
}

// Fast r_min check with early abort if <= best_r
inline double rmin_4d(int M, int g0, int g1, int g2, int g3, double cutoff) {
    double rm = 10.0;
    int half = M / 2;
    for (int k = 1; k <= half; ++k) {
        double d0 = torus_dist(k, g0, M, 5.0);
        if (d0 >= rm) continue;
        double d1 = torus_dist(k, g1, M, 7.0);
        double mx = d0 > d1 ? d0 : d1;
        if (mx >= rm) continue;
        double d2 = torus_dist(k, g2, M, 7.0);
        if (d2 > mx) mx = d2;
        if (mx >= rm) continue;
        double d3 = torus_dist(k, g3, M, 7.0);
        if (d3 > mx) mx = d3;
        if (mx < rm) {
            rm = mx;
            if (rm <= cutoff) return rm;
        }
    }
    return rm;
}

inline double rmin_5d(int M, int g0, int g1, int g2, int g3, int g4, double cutoff) {
    double rm = 10.0;
    int half = M / 2;
    for (int k = 1; k <= half; ++k) {
        double d0 = torus_dist(k, g0, M, 5.0);
        if (d0 >= rm) continue;
        double d1 = torus_dist(k, g1, M, 7.0);
        double mx = d0 > d1 ? d0 : d1;
        if (mx >= rm) continue;
        double d2 = torus_dist(k, g2, M, 7.0);
        if (d2 > mx) mx = d2;
        if (mx >= rm) continue;
        double d3 = torus_dist(k, g3, M, 7.0);
        if (d3 > mx) mx = d3;
        if (mx >= rm) continue;
        double d4 = torus_dist(k, g4, M, 7.0);
        if (d4 > mx) mx = d4;
        if (mx < rm) {
            rm = mx;
            if (rm <= cutoff) return rm;
        }
    }
    return rm;
}

// Evaluate integer rounding on Z_5 x Z_7^d with best phase shift phi (200 random shifts)
struct RoundResult {
    int best_mis;
    int min_edges;
    int best_lifted;
    int a[5];
    double phi[5];
};

static inline int cdist(int a, int b, int L) {
    int d = abs(a - b);
    return min(d, L - d);
}

RoundResult eval_rounding(int M, const vector<int>& g, int n_phases = 200) {
    int D = (int)g.size(); // D = 4 or 5; coord 0 is mod 5, coords 1..D-1 are mod 7
    mt19937_64 rng(42 + M * 1337 + g[0] * 17 + g[2] * 31);
    uniform_real_distribution<double> U(0.0, 1.0);

    RoundResult best{};
    best.best_mis = 0;
    best.min_edges = 1e9;
    best.best_lifted = 0;

    vector<int> pts(M * D);
    vector<vector<int>> adj(M);

    for (int ph = 0; ph < n_phases; ++ph) {
        double phi[5] = {0, 0, 0, 0, 0};
        if (ph > 0) for (int j = 0; j < D; ++j) phi[j] = U(rng);
        for (int k = 0; k < M; ++k) {
            double v0 = (5.0 * ((long long)k * g[0] % M)) / M + phi[0];
            pts[k * D + 0] = ((int)floor(v0 + 0.5)) % 5;
            if (pts[k * D + 0] < 0) pts[k * D + 0] += 5;
            for (int j = 1; j < D; ++j) {
                double vj = (7.0 * ((long long)k * g[j] % M)) / M + phi[j];
                int z = ((int)floor(vj + 0.5)) % 7;
                if (z < 0) z += 7;
                pts[k * D + j] = z;
            }
        }
        int edges = 0;
        for (int i = 0; i < M; ++i) adj[i].clear();
        for (int i = 0; i < M; ++i) {
            for (int j = i + 1; j < M; ++j) {
                if (cdist(pts[i * D + 0], pts[j * D + 0], 5) > 1) continue;
                bool conf = true;
                for (int c = 1; c < D; ++c) {
                    if (cdist(pts[i * D + c], pts[j * D + c], 7) > 1) { conf = false; break; }
                }
                if (conf) {
                    adj[i].push_back(j);
                    adj[j].push_back(i);
                    edges++;
                }
            }
        }
        // Greedy min-degree deletion to extract IS
        vector<uint8_t> alive(M, 1);
        vector<int> deg(M);
        for (int i = 0; i < M; ++i) deg[i] = (int)adj[i].size();
        while (true) {
            int max_d = 0, pick = -1;
            for (int i = 0; i < M; ++i) if (alive[i] && deg[i] > max_d) { max_d = deg[i]; pick = i; }
            if (max_d == 0) break;
            alive[pick] = 0;
            for (int nb : adj[pick]) if (alive[nb]) deg[nb]--;
        }
        int a[5] = {0, 0, 0, 0, 0};
        int mis = 0;
        for (int i = 0; i < M; ++i) if (alive[i]) { mis++; a[pts[i * D + 0]]++; }
        int lifted = 0;
        for (int sh = 0; sh < 5; ++sh) {
            int val = 0;
            for (int r = 0; r < 5; ++r) val += a[r] * a[(2 * r + sh) % 5];
            if (val > lifted) lifted = val;
        }
        if (edges < best.min_edges) best.min_edges = edges;
        if (lifted > best.best_lifted || (lifted == best.best_lifted && mis > best.best_mis)) {
            best.best_mis = mis;
            best.best_lifted = lifted;
            for (int r = 0; r < 5; ++r) best.a[r] = a[r];
            for (int j = 0; j < D; ++j) best.phi[j] = phi[j];
        }
    }
    return best;
}

int main() {
    omp_set_num_threads(16);

    // =========================================================================
    // PART 1: EXHAUSTIVE 4D MIXED TORUS T_5 x T_7^3 (M in [75, 92])
    // =========================================================================
    printf("=== PART 1: EXHAUSTIVE 4D MIXED TORUS T_5 x T_7^3 (M=75..92, target >= 78 -> I6 >= 1,198) ===\n");
    fflush(stdout);
    struct Hit4 { double rm; int M, g0, g1, g2, g3; };
    vector<Hit4> top4;
    #pragma omp parallel
    {
        vector<Hit4> loc;
        #pragma omp for schedule(dynamic, 1)
        for (int M = 75; M <= 92; ++M) {
            int h = M / 2;
            for (int g0 = 1; g0 <= h; ++g0) {
                for (int g2 = 1; g2 <= h; ++g2) {
                    for (int g3 = g2; g3 <= h; ++g3) {
                        double rm = rmin_4d(M, g0, 1, g2, g3, 1.88);
                        if (rm > 1.88) {
                            loc.push_back({rm, M, g0, 1, g2, g3});
                        }
                    }
                }
            }
        }
        #pragma omp critical
        { top4.insert(top4.end(), loc.begin(), loc.end()); }
    }
    sort(top4.begin(), top4.end(), [](const Hit4& a, const Hit4& b) { return a.rm > b.rm; });
    printf("4D hits with r_min > 1.88: %zu\n", top4.size());
    for (size_t i = 0; i < min((size_t)15, top4.size()); ++i) {
        auto& h = top4[i];
        auto rr = eval_rounding(h.M, {h.g0, h.g1, h.g2, h.g3}, 300);
        printf("  #%02zu M=%d g=(%d,%d,%d,%d) r_min=%.5f | min_E=%d MIS=%d lifted_I6=%d a=[%d,%d,%d,%d,%d]\n",
               i + 1, h.M, h.g0, h.g1, h.g2, h.g3, h.rm, rr.min_edges, rr.best_mis, rr.best_lifted,
               rr.a[0], rr.a[1], rr.a[2], rr.a[3], rr.a[4]);
    }
    fflush(stdout);

    // =========================================================================
    // PART 2: 5D MIXED TORUS T_5 x T_7^4 (M in [253, 305], target >= 253 -> I8 >= 12,723!)
    //   2a: EXHAUSTIVE Power-Cyclic g = (g0, 1, a, a^2 mod M, a^3 mod M)
    //   2b: EXHAUSTIVE Geometric/Symmetric + 40M fast OpenMP random/guided search!
    // =========================================================================
    printf("\n=== PART 2a: EXHAUSTIVE POWER-CYCLIC 5D MIXED TORUS T_5 x T_7^4 (M=250..310) ===\n");
    fflush(stdout);
    struct Hit5 { double rm; int M, g0, g1, g2, g3, g4; };
    vector<Hit5> top5;
    #pragma omp parallel
    {
        vector<Hit5> loc;
        #pragma omp for schedule(dynamic, 1)
        for (int M = 250; M <= 310; ++M) {
            int h = M / 2;
            for (int a = 2; a < M; ++a) {
                int g2 = a;
                int g3 = (int)(((long long)a * a) % M);
                int g4 = (int)(((long long)g3 * a) % M);
                if (g2 == 0 || g3 == 0 || g4 == 0) continue;
                for (int g0 = 1; g0 <= h; ++g0) {
                    double rm = rmin_5d(M, g0, 1, g2, g3, g4, 1.85);
                    if (rm > 1.85) {
                        loc.push_back({rm, M, g0, 1, g2, g3, g4});
                    }
                }
            }
        }
        #pragma omp critical
        { top5.insert(top5.end(), loc.begin(), loc.end()); }
    }
    sort(top5.begin(), top5.end(), [](const Hit5& a, const Hit5& b) { return a.rm > b.rm; });
    printf("5D Power-Cyclic hits with r_min > 1.85: %zu\n", top5.size());
    for (size_t i = 0; i < min((size_t)20, top5.size()); ++i) {
        auto& h = top5[i];
        auto rr = eval_rounding(h.M, {h.g0, h.g1, h.g2, h.g3, h.g4}, 300);
        printf("  #%02zu M=%d g=(%d,%d,%d,%d,%d) r_min=%.5f | min_E=%d MIS=%d lifted_I8=%d (rate=%.6f) a=[%d,%d,%d,%d,%d]\n",
               i + 1, h.M, h.g0, h.g1, h.g2, h.g3, h.g4, h.rm, rr.min_edges, rr.best_mis, rr.best_lifted,
               pow((double)rr.best_lifted, 0.125), rr.a[0], rr.a[1], rr.a[2], rr.a[3], rr.a[4]);
    }
    fflush(stdout);

    // =========================================================================
    // PART 2b: GENERAL 5D RANK-1 CYCLIC SCAN (160M samples across M=253..295!)
    // =========================================================================
    printf("\n=== PART 2b: GENERAL 5D RANK-1 CYCLIC SCAN (160M samples across M=253..295) ===\n");
    fflush(stdout);
    vector<Hit5> top5_gen;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(0x123456789abcdefULL ^ (uint64_t)(tid + 1) * 987654321ULL);
        vector<Hit5> loc;
        const int SAMPLES_PER_THREAD = 10000000;
        for (int s = 0; s < SAMPLES_PER_THREAD; ++s) {
            int M = 253 + (int)(rng() % 43); // 253..295
            int h = M / 2;
            int g0 = 1 + (int)(rng() % h);
            int g2 = 1 + (int)(rng() % h);
            int g3 = 1 + (int)(rng() % h);
            int g4 = 1 + (int)(rng() % h);
            double rm = rmin_5d(M, g0, 1, g2, g3, g4, 1.88);
            if (rm > 1.88) {
                loc.push_back({rm, M, g0, 1, g2, g3, g4});
            }
        }
        #pragma omp critical
        { top5_gen.insert(top5_gen.end(), loc.begin(), loc.end()); }
    }
    sort(top5_gen.begin(), top5_gen.end(), [](const Hit5& a, const Hit5& b) { return a.rm > b.rm; });
    printf("5D General Rank-1 hits with r_min > 1.88: %zu\n", top5_gen.size());
    for (size_t i = 0; i < min((size_t)25, top5_gen.size()); ++i) {
        auto& h = top5_gen[i];
        auto rr = eval_rounding(h.M, {h.g0, h.g1, h.g2, h.g3, h.g4}, 400);
        printf("  #%02zu M=%d g=(%d,%d,%d,%d,%d) r_min=%.5f | min_E=%d MIS=%d lifted_I8=%d (rate=%.6f) a=[%d,%d,%d,%d,%d]\n",
               i + 1, h.M, h.g0, h.g1, h.g2, h.g3, h.g4, h.rm, rr.min_edges, rr.best_mis, rr.best_lifted,
               pow((double)rr.best_lifted, 0.125), rr.a[0], rr.a[1], rr.a[2], rr.a[3], rr.a[4]);
    }
    fflush(stdout);
    return 0;
}
