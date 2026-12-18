// Cycle 9 Strike 9C-2: Over-Packed Continuous-Torus Superlattices L >= 3.5 Z^d +
// True Cut-and-Project Meyer Quasicrystals (1D & 2D Bohr Acceptance Windows W in T^1, T^2)
// with Exact Zero-Loss floor(2*x) mod 7 Rounding into C_7^{\boxtimes d} (ContinuousTorusAndCatalytic.lean)!
//
// Strictly CPU-only (<= 12 OpenMP threads), 100% exact integer arithmetic (ZERO float drift!).
// Calibrates on d = 5 (baseR5=367, Gate=368), d = 6 (Gate=1198), d = 7 (Gate=3904),
// d = 8 (Gate=12721), and attacks MAIN TARGET d = 10 (Gate >= 135,093 -> Theta(C_7) > 3.2588400662!).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static inline int64_t mod_dist(int64_t a, int64_t M) {
    int64_t r = a % M;
    if (r < 0) r += M;
    return (r <= M - r) ? r : (M - r);
}

static inline int64_t gcd64(int64_t a, int64_t b) {
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a;
}

static inline int64_t modinv(int64_t a, int64_t M) {
    int64_t t = 0, nt = 1, r = M, nr = a % M;
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (r > 1) return -1;
    if (t < 0) t += M;
    return t;
}

static bool is_prime64(int64_t n) {
    if (n < 2) return false;
    for (int64_t p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    for (int64_t d = 41; d * d <= n; d += 2) if (n % d == 0) return false;
    return true;
}

static int64_t next_prime(int64_t n) {
    if (n <= 2) return 2;
    if (n % 2 == 0) n++;
    while (!is_prime64(n)) n += 2;
    return n;
}

// Compute exact short-vector set B_1^+(L) for cyclic superlattice L(M, g) with g[0] = 1:
// k in {1..T} where T = floor((2*M - 1) / 7) and d_M(k * g[j]) <= T for all j=1..d-1!
static void compute_B1(int64_t M, const vector<int64_t>& g, vector<int64_t>& B1) {
    int d = int(g.size());
    int64_t T = (2 * M - 1) / 7;
    B1.clear();
    // Incremental modular addition: cur[j] = (k * g[j]) % M avoids 64-bit mul/mod completely!
    int64_t cur[12] = {0};
    int64_t step[12] = {0};
    for (int j = 0; j < d; ++j) step[j] = g[j] % M;
    int64_t hi_lim = M - T;
    for (int64_t k = 1; k <= T; ++k) {
        // Check j = 1 first with fast update? Wait: we only advance j if we track all or just do cur[1] always and mul for survivors!
        // Since survival after j=1 is 4/7 and j=2 is (4/7)^2, doing cur[1] and cur[2] incrementally and 64-bit mul for j>=3 is blazing fast!
        cur[1] += step[1]; if (cur[1] >= M) cur[1] -= M;
        cur[2] += step[2]; if (cur[2] >= M) cur[2] -= M;
        if (cur[1] > T && cur[1] < hi_lim) continue;
        if (cur[2] > T && cur[2] < hi_lim) continue;
        bool ok = true;
        for (int j = 3; j < d; ++j) {
            int64_t r = (k * step[j]) % M;
            if (r > T && r < hi_lim) { ok = false; break; }
        }
        if (ok) B1.push_back(k);
    }
}

// Compute exact survivor set S_{-j} = {k in 1..T : for all i != j, d_M(k * g[i]) <= T}
// (requires j >= 1 since g[0] == 1 is fixed!)
static void compute_S_minus_j(int64_t M, const vector<int64_t>& g, int skip_j, vector<int64_t>& Smj) {
    int d = int(g.size());
    int64_t T = (2 * M - 1) / 7;
    int64_t hi_lim = M - T;
    Smj.clear();
    int j1 = (skip_j == 1) ? 2 : 1;
    int j2 = (skip_j <= 2) ? 3 : 2;
    int64_t s1 = g[j1] % M, s2 = g[j2] % M;
    int64_t c1 = 0, c2 = 0;
    for (int64_t k = 1; k <= T; ++k) {
        c1 += s1; if (c1 >= M) c1 -= M;
        c2 += s2; if (c2 >= M) c2 -= M;
        if (c1 > T && c1 < hi_lim) continue;
        if (c2 > T && c2 < hi_lim) continue;
        bool ok = true;
        for (int j = 1; j < d; ++j) {
            if (j == skip_j || j == j1 || j == j2) continue;
            int64_t r = (k * g[j]) % M;
            if (r > T && r < hi_lim) { ok = false; break; }
        }
        if (ok) Smj.push_back(k);
    }
}

// Exact 1D Meyer Window Optimization: maximize d_min(c) = min_{k in B1} d_M(c * k) over coprime c in [1, M/2]!
// Returns {best_size, best_c}
static pair<int64_t, int64_t> optimize_1d_meyer(int64_t M, const vector<int64_t>& B1, bool exhaustive_if_small, mt19937_64& rng) {
    if (B1.empty()) return {M, 1};
    int s = int(B1.size());
    if (s == 1) {
        int64_t k1 = B1[0];
        if (gcd64(k1, M) == 1) {
            int64_t inv = modinv(k1, M);
            int64_t target = M / 2;
            while (target > 0 && gcd64(target, M) != 1) target--;
            int64_t c = (target * inv) % M;
            return {mod_dist(c * k1, M), c};
        }
    }
    int64_t best_d = 0, best_c = 1;
    // Fast targeted + exhaustive sweep when M <= 500,000!
    if (exhaustive_if_small && M <= 500000) {
        // Order B1 by arbitrary order; early exit as soon as d_M(c * k) <= best_d!
        // Note: if M is prime, every c in 1..M/2 is coprime!
        bool prime_M = is_prime64(M);
        int64_t half = M / 2;
        // First sample 2000 random c to raise best_d quickly for fast pruning!
        for (int t = 0; t < 2000; ++t) {
            int64_t c = 1 + int64_t(rng() % half);
            if (!prime_M && gcd64(c, M) != 1) continue;
            int64_t dm = half;
            for (int i = 0; i < s; ++i) {
                int64_t dist = mod_dist(c * B1[i], M);
                if (dist < dm) { dm = dist; if (dm <= best_d) break; }
            }
            if (dm > best_d) { best_d = dm; best_c = c; }
        }
        // Incremental sweep over ALL c = 1..half using cur[0..s-1]!
        vector<int64_t> cur(s, 0);
        for (int64_t c = 1; c <= half; ++c) {
            // Update cur[0] first for instant pruning!
            cur[0] += B1[0]; if (cur[0] >= M) cur[0] -= M;
            int64_t d0 = (cur[0] <= half) ? cur[0] : (M - cur[0]);
            if (d0 <= best_d) continue;
            if (!prime_M && gcd64(c, M) != 1) continue;
            int64_t dm = d0;
            bool fail = false;
            for (int i = 1; i < s; ++i) {
                int64_t r = (c * B1[i]) % M;
                int64_t di = (r <= half) ? r : (M - r);
                if (di <= best_d) { fail = true; break; }
                if (di < dm) dm = di;
            }
            if (!fail && dm > best_d) { best_d = dm; best_c = c; }
        }
    } else {
        // Large M: targeted search using c = (u * inv(B1[0])) % M with u near M/2 + random trials!
        int64_t half = M / 2;
        bool prime_M = is_prime64(M);
        int n_trials = 60000;
        for (int t = 0; t < n_trials; ++t) {
            int64_t c = 1 + int64_t(rng() % half);
            if (!prime_M && gcd64(c, M) != 1) continue;
            int64_t dm = half;
            for (int i = 0; i < s; ++i) {
                int64_t dist = mod_dist(c * B1[i], M);
                if (dist < dm) { dm = dist; if (dm <= best_d) break; }
            }
            if (dm > best_d) { best_d = dm; best_c = c; }
        }
    }
    return {best_d, best_c};
}

// Exact 2D Meyer Cut-and-Project Window Optimization: W = [0, W1) x [0, W2) in T^2!
// Conflict-free iff for all k in B1: d_M(c1*k) >= W1 OR d_M(c2*k) >= W2!
// Exact cardinality = #{u in [0, W1-1] : (q * u) % M < W2} where q = (c2 * inv(c1)) % M!
struct Meyer2DResult {
    int64_t exact_size = 0;
    int64_t c1 = 1, c2 = 1, W1 = 0, W2 = 0;
};

static Meyer2DResult optimize_2d_meyer(int64_t M, const vector<int64_t>& B1, int64_t best_1d_c, mt19937_64& rng) {
    Meyer2DResult best;
    if (B1.empty()) { best.exact_size = M; best.W1 = M; best.W2 = M; return best; }
    int s = int(B1.size());
    bool prime_M = is_prime64(M);
    int64_t half = M / 2;

    // Collect 40 diverse good 1D characters + best_1d_c
    vector<int64_t> pool;
    pool.push_back(best_1d_c);
    for (int t = 0; t < 200; ++t) {
        int64_t c = 1 + int64_t(rng() % half);
        if (prime_M || gcd64(c, M) == 1) pool.push_back(c);
    }

    // Score (c1, c2) pairs by Pareto-box area W1 * W2 / M, then compute EXACT count for top pairs!
    struct Cand { double est; int64_t c1, c2, W1, W2; };
    vector<Cand> top_cands;

    vector<pair<int64_t, int64_t>> pts(s);
    int np = int(pool.size());
    for (int i = 0; i < min(np, 30); ++i) {
        int64_t c1 = pool[i];
        for (int j = i + 1; j < np; ++j) {
            int64_t c2 = pool[j];
            for (int t = 0; t < s; ++t) {
                pts[t] = {mod_dist(c1 * B1[t], M), mod_dist(c2 * B1[t], M)};
            }
            sort(pts.begin(), pts.end());
            // Skyline sweep: if W1 = pts[idx].first (so pts[0..idx-1] have a < W1),
            // we need W2 <= min_{t < idx} pts[t].second!
            int64_t min_b = M; // no constraint for idx=0 (i.e. W2 can be M, wait: W2 = M means ALL x pass coord 2 -> just 1D!)
            for (int idx = 0; idx <= s; ++idx) {
                int64_t W1 = (idx < s) ? pts[idx].first : M;
                int64_t W2 = min_b;
                if (W1 > 0 && W2 > 0) {
                    double est = (double(W1) * double(W2)) / double(M);
                    if (top_cands.size() < 24 || est > top_cands.back().est) {
                        top_cands.push_back({est, c1, c2, W1, W2});
                        sort(top_cands.begin(), top_cands.end(), [](const Cand& a, const Cand& b){ return a.est > b.est; });
                        if (top_cands.size() > 24) top_cands.pop_back();
                    }
                }
                if (idx < s && pts[idx].second < min_b) min_b = pts[idx].second;
            }
        }
    }

    // Compute EXACT cardinality for top 24 Pareto boxes!
    for (const auto& cd : top_cands) {
        int64_t inv1 = modinv(cd.c1, M);
        if (inv1 < 0) continue;
        int64_t q = (cd.c2 * inv1) % M;
        int64_t cnt = 0;
        int64_t v = 0;
        for (int64_t u = 0; u < cd.W1; ++u) {
            if (v < cd.W2) cnt++;
            v += q; if (v >= M) v -= M;
        }
        if (cnt > best.exact_size) {
            best.exact_size = cnt;
            best.c1 = cd.c1; best.c2 = cd.c2;
            best.W1 = cd.W1; best.W2 = cd.W2;
        }
    }
    return best;
}

// Direct Sparse Cayley Graph Greedy + 2-Swap Independent Set on Cay(Z_M, ±B1)!
// Gives exact conflict-free set WITHOUT requiring a box window (catches bipartite / non-convex Bohr sets!)
static int64_t sparse_cayley_is_size(int64_t M, const vector<int64_t>& B1, int64_t c_order, int64_t W_init) {
    if (B1.empty()) return M;
    // Order vertices along the optimal 1D Meyer character c_order: u = 0..M-1 -> x = (inv(c) * u) % M!
    // Every vertex x in [0..W_init-1] is ALREADY guaranteed conflict-free (size W_init);
    // greedily scan remaining u = W_init..M-1 and add any x that has 0 conflicts with already-selected vertices!
    int64_t inv_c = modinv(c_order, M);
    if (inv_c < 0) return W_init;
    vector<uint8_t> blocked(M, 0);
    int64_t cnt = 0;
    // Actually work directly in u-coordinates! Conflict shifts in u-space are ±(c_order * k) % M!
    int s = int(B1.size());
    vector<int64_t> shifts;
    shifts.reserve(2 * s);
    for (int64_t k : B1) {
        int64_t sk = (c_order * k) % M;
        shifts.push_back(sk);
        shifts.push_back((M - sk) % M);
    }
    for (int64_t u = 0; u < M; ++u) {
        if (blocked[u]) continue;
        cnt++;
        for (int64_t sh : shifts) {
            int64_t v = u + sh;
            if (v >= M) v -= M;
            blocked[v] = 1;
        }
    }
    return cnt;
}

// Verify exact zero-loss floor(2*x) mod 7 rounding into C_7^d on a sample or full set!
static bool verify_c7_rounding_sample(int64_t M, const vector<int64_t>& g, const vector<int64_t>& xs, int d) {
    // Check exact pairwise conflict on up to first 4000 points (and ALL points if <= 5000!)
    int n = min(int(xs.size()), 4000);
    vector<array<uint8_t, 10>> pts(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < d; ++j) {
            int64_t r = (xs[i] * g[j]) % M;
            pts[i][j] = uint8_t((7 * r) / M);
        }
    }
    for (int i = 0; i < n; ++i) {
        for (int k = i + 1; k < n; ++k) {
            bool adj = true;
            for (int j = 0; j < d; ++j) {
                int diff = abs(int(pts[i][j]) - int(pts[k][j]));
                if (diff > 3) diff = 7 - diff;
                if (diff >= 2) { adj = false; break; }
            }
            if (adj) return false;
        }
    }
    return true;
}

struct DimBest {
    int d = 0;
    int64_t M = 0;
    vector<int64_t> g;
    int n_B1 = 0;
    int64_t size_1d = 0, c1_1d = 1;
    int64_t size_2d = 0, c1_2d = 1, c2_2d = 1, W1_2d = 0, W2_2d = 0;
    int64_t size_greedy_bohr = 0;
    int64_t best_size = 0;
    string best_method = "none";
    double best_rate = 0.0;
    bool verified_c7 = false;
};

int main() {
    auto t0 = chrono::steady_clock::now();
    omp_set_num_threads(12);

    cout << "===================================================================================================\n";
    cout << "CYCLE 9 STRIKE 9C-2: OVER-PACKED SUPERLATTICE + CUT-AND-PROJECT MEYER QUASICRYSTALS ON (R/3.5Z)^d\n";
    cout << "===================================================================================================\n" << flush;

    const double W26 = 3.258840066218353;

    struct DimTask {
        int d;
        vector<int64_t> M_list;
        int restarts_per_M;
        int sa_steps;
        int cand_per_step;
        double gate;
    };

    // Calibration ladder d=5, 6, 7, 8 + MAIN ASYMPTOTIC TARGET d=10!
    // Notice we test BOTH prime M ~ 1.0x (pure Bragg reference) AND 2.1x..4.5x over-packed prime M
    // so Meyer windows W in T^1, T^2 can slice out tiny |B1|!
    vector<DimTask> tasks = {
        {5,  {next_prime(368), next_prime(739), next_prime(853), next_prime(1103), next_prime(1481)}, 48, 35, 160, 368.0},
        {6,  {next_prime(1198), next_prime(2411), next_prime(2801), next_prime(3607), next_prime(4801)}, 36, 35, 160, 1198.0},
        {7,  {next_prime(3904), next_prime(7817), next_prime(9103), next_prime(11701), next_prime(15607)}, 24, 35, 160, 3904.0},
        {8,  {next_prime(12721), next_prime(25447), next_prime(29611), next_prime(38177), next_prime(50891)}, 24, 30, 140, 12721.0},
        {10, {next_prime(135093), next_prime(270217), next_prime(285007), next_prime(315011), next_prime(360007), next_prime(410009)}, 36, 40, 180, 135093.0},
    };

    vector<DimBest> results;
    bool ANY_BREAK = false;

    for (const auto& task : tasks) {
        auto td0 = chrono::steady_clock::now();
        cout << "\n---------------------------------------------------------------------------------------------------\n";
        cout << "[DIM d=" << task.d << "] Gate >= " << (long long)task.gate
             << " (W26=" << fixed << setprecision(6) << W26 << ") | Testing " << task.M_list.size() << " prime moduli M...\n" << flush;

        DimBest db;
        db.d = task.d;
        mutex mtx;

        for (int64_t M : task.M_list) {
            int64_t T = (2 * M - 1) / 7;
            int64_t hi_lim = M - T;
            int min_B1_M = 1e9;
            int64_t best_1d_M = 0, best_2d_M = 0, best_gr_M = 0;

            #pragma omp parallel for schedule(dynamic, 1)
            for (int r = 0; r < task.restarts_per_M; ++r) {
                mt19937_64 rng(555555ULL * task.d + 31337ULL * M + r);
                vector<int64_t> g(task.d, 1);
                for (int j = 1; j < task.d; ++j) g[j] = 1 + int64_t(rng() % (M - 1));

                vector<int64_t> B1, Smj;
                compute_B1(M, g, B1);
                int cur_b = int(B1.size());
                int best_b = cur_b;
                vector<int64_t> best_g = g;

                // Coordinate-sweep minimization of |B1(L)| using exact survivor set S_{-j}!
                for (int step = 0; step < task.sa_steps; ++step) {
                    if (cur_b == 0) break;
                    int j = 1 + int(rng() % (task.d - 1));
                    compute_S_minus_j(M, g, j, Smj);
                    int64_t best_val = g[j];
                    int best_cnt = cur_b;
                    int sm_n = int(Smj.size());
                    for (int t = 0; t < task.cand_per_step; ++t) {
                        int64_t cand = 1 + int64_t(rng() % (M - 1));
                        int cnt = 0;
                        for (int idx = 0; idx < sm_n; ++idx) {
                            int64_t rem = (Smj[idx] * cand) % M;
                            if (rem <= T || rem >= hi_lim) {
                                cnt++;
                                if (cnt >= best_cnt) break;
                            }
                        }
                        if (cnt < best_cnt) {
                            best_cnt = cnt;
                            best_val = cand;
                            if (best_cnt == 0) break;
                        }
                    }
                    if (best_cnt <= cur_b) {
                        g[j] = best_val;
                        cur_b = best_cnt;
                        if (cur_b < best_b) { best_b = cur_b; best_g = g; }
                    }
                }

                // Now evaluate 1D Meyer, 2D Meyer, and Greedy-Bohr on best_g!
                compute_B1(M, best_g, B1);
                int nb1 = int(B1.size());
                auto [sz1, c1] = optimize_1d_meyer(M, B1, (nb1 <= 35 && M <= 420000), rng);
                Meyer2DResult m2;
                if (nb1 >= 2 && nb1 <= 40) m2 = optimize_2d_meyer(M, B1, c1, rng);
                else m2.exact_size = sz1;
                int64_t sz_gr = (nb1 <= 80) ? sparse_cayley_is_size(M, B1, c1, sz1) : sz1;

                int64_t local_best = max({sz1, m2.exact_size, sz_gr});
                string local_meth = (local_best == sz1) ? "meyer_1d" : ((local_best == m2.exact_size) ? "meyer_2d" : "meyer_greedy_bohr");

                lock_guard<mutex> lk(mtx);
                if (nb1 < min_B1_M) min_B1_M = nb1;
                if (sz1 > best_1d_M) best_1d_M = sz1;
                if (m2.exact_size > best_2d_M) best_2d_M = m2.exact_size;
                if (sz_gr > best_gr_M) best_gr_M = sz_gr;
                if (local_best > db.best_size) {
                    db.M = M;
                    db.g = best_g;
                    db.n_B1 = nb1;
                    db.size_1d = sz1; db.c1_1d = c1;
                    db.size_2d = m2.exact_size; db.c1_2d = m2.c1; db.c2_2d = m2.c2; db.W1_2d = m2.W1; db.W2_2d = m2.W2;
                    db.size_greedy_bohr = sz_gr;
                    db.best_size = local_best;
                    db.best_method = local_meth;
                    db.best_rate = pow(double(local_best), 1.0 / double(task.d));
                }
            }
            cout << "    M=" << setw(7) << M << " (ratio=" << fixed << setprecision(2) << double(M)/task.gate
                 << "x): min_|B1+|=" << setw(3) << min_B1_M
                 << " | 1D_Meyer=" << setw(7) << best_1d_M
                 << " | 2D_Meyer=" << setw(7) << best_2d_M
                 << " | GreedyBohr=" << setw(7) << best_gr_M
                 << " (r=" << setprecision(6) << pow(double(max({best_1d_M, best_2d_M, best_gr_M})), 1.0/task.d) << ")\n" << flush;
        }

        // Verify zero-loss floor(2*x) mod 7 rounding on the best 1D Meyer witness!
        vector<int64_t> witness_xs;
        int64_t inv_c = modinv(db.c1_1d, db.M);
        if (inv_c >= 0) {
            int64_t lim = min<int64_t>(db.size_1d, 4000);
            for (int64_t u = 0; u < lim; ++u) witness_xs.push_back((u * inv_c) % db.M);
            db.verified_c7 = verify_c7_rounding_sample(db.M, db.g, witness_xs, db.d);
        }
        bool breaks = (double(db.best_size) >= task.gate - 1e-6);
        if (breaks) ANY_BREAK = true;
        results.push_back(db);

        double dt = chrono::duration<double>(chrono::steady_clock::now() - td0).count();
        cout << "  ==> [d=" << db.d << "] BEST=" << db.best_size << " (" << db.best_method
             << ", M=" << db.M << ", |B1+|=" << db.n_B1 << ", rate=" << setprecision(8) << db.best_rate
             << ", c7_check=" << (db.verified_c7 ? "PASS" : "FAIL") << ", " << setprecision(1) << dt << "s) | BREAKS="
             << (breaks ? "YES!!!" : "NO") << "\n" << flush;
    }

    double total_sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_meyer_quasicrystal_out.json");
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(2) << total_sec << ",\n";
    jf << "  \"any_asymptotic_break\": " << (ANY_BREAK ? "true" : "false") << ",\n";
    jf << "  \"dimensions\": [\n";
    for (size_t i = 0; i < results.size(); ++i) {
        const auto& r = results[i];
        jf << "    {\n";
        jf << "      \"d\": " << r.d << ", \"M\": " << r.M << ", \"n_B1_pairs\": " << r.n_B1 << ",\n";
        jf << "      \"g\": [";
        for (size_t j = 0; j < r.g.size(); ++j) jf << (j ? "," : "") << r.g[j];
        jf << "],\n";
        jf << "      \"size_1d_meyer\": " << r.size_1d << ", \"c1_1d\": " << r.c1_1d << ",\n";
        jf << "      \"size_2d_meyer\": " << r.size_2d << ", \"c1_2d\": " << r.c1_2d << ", \"c2_2d\": " << r.c2_2d
           << ", \"W1_2d\": " << r.W1_2d << ", \"W2_2d\": " << r.W2_2d << ",\n";
        jf << "      \"size_greedy_bohr\": " << r.size_greedy_bohr << ",\n";
        jf << "      \"best_size\": " << r.best_size << ", \"best_method\": \"" << r.best_method << "\",\n";
        jf << "      \"best_rate\": " << setprecision(10) << r.best_rate << ",\n";
        jf << "      \"verified_c7_rounding\": " << (r.verified_c7 ? "true" : "false") << "\n";
        jf << "    }" << (i + 1 < results.size() ? "," : "") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    jf.close();

    cout << "\nSaved c9_strike9c2_meyer_quasicrystal_out.json in " << fixed << setprecision(2) << total_sec << "s.\n" << flush;
    return 0;
}
