#include <algorithm>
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
#include <sstream>
#include <string>
#include <vector>

static inline int sym_mod(int64_t x, int N) {
    int r = (int)(x % N);
    if (r < 0) r += N;
    return (r <= N - r) ? r : (N - r);
}

struct EvalResult {
    int dmin;
    int n_coll;      // number of t in 1..N/2 with max_j |k_j t|_sym < D_valid
    double deficit;  // sum of (1 - r(t))^2 over colliding t
    std::vector<int> k;
    std::vector<int> coll_t;
};

static EvalResult eval_cyclic(int N, const std::vector<int>& k) {
    int d = (int)k.size();
    int half = N / 2;
    int D_valid = (2 * N + 6) / 7; // ceil(2N/7)
    int dmin = half;
    int n_coll = 0;
    double deficit = 0.0;
    std::vector<int> coll_t;
    double scale = 3.5 / (double)N;

    for (int t = 1; t <= half; ++t) {
        int mx = 0;
        for (int j = 0; j < d; ++j) {
            int v = sym_mod((int64_t)k[j] * t, N);
            if (v > mx) mx = v;
        }
        if (mx < dmin) dmin = mx;
        if (mx < D_valid) {
            ++n_coll;
            double r = scale * mx;
            deficit += (1.0 - r) * (1.0 - r);
            if ((int)coll_t.size() < 256) coll_t.push_back(t);
        }
    }
    return {dmin, n_coll, deficit, k, coll_t};
}

// Fast exact exhaustive search for d=5 cyclic lattices with k0=1 (all k_j coprime or general)
// Also checks non-coprime k0 dividing N.
static std::vector<EvalResult> exhaustive_d5(int N, FILE* logf) {
    int half = N / 2;
    int D_valid = (2 * N + 6) / 7;
    // Precompute sym_mod table: T[k][t] for k in 0..half, t in 0..half
    std::vector<int> T((size_t)(half + 1) * (half + 1));
    for (int k = 0; k <= half; ++k) {
        for (int t = 0; t <= half; ++t) {
            T[(size_t)k * (half + 1) + t] = sym_mod((int64_t)k * t, N);
        }
    }
    auto row = [&](int k) -> const int* { return &T[(size_t)k * (half + 1)]; };

    std::atomic<int> global_best_dmin{0};
    // First pass: quickly find max Dmin achievable with k0=1 using branching
    int num_threads = omp_get_max_threads();
    std::vector<std::vector<EvalResult>> thread_top(num_threads);

    // Search k0 = 1 (covers all generators having at least one unit mod N)
    // Plus divisors of N > 1 if any
    std::vector<int> k0_list = {1};
    for (int g = 2; g <= 8; ++g) {
        if (N % g == 0) k0_list.push_back(g);
    }

    for (int k0 : k0_list) {
        int t_max = (k0 == 1) ? (D_valid - 1) : half;
        std::vector<int> base_bad;
        const int* r0 = row(k0);
        // For k0=1 we only need to track t with r0[t] < D_valid (actually < threshold)
        // Use threshold = D_valid - 12 initially to guarantee finding global max Dmin
        int init_floor = std::max(1, D_valid - 15);
        if (k0 == 1) {
            for (int t = 1; t < D_valid; ++t) base_bad.push_back(t);
        } else {
            for (int t = 1; t <= half; ++t)
                if (r0[t] < D_valid) base_bad.push_back(t);
        }

        // Parallelize over k1 in [k0, half]
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::vector<int> bad1, bad2, bad3;
            bad1.reserve(base_bad.size());
            bad2.reserve(base_bad.size());
            bad3.reserve(base_bad.size());
            int local_best = std::max(init_floor, global_best_dmin.load(std::memory_order_relaxed));

            #pragma omp for schedule(dynamic, 1)
            for (int k1 = k0; k1 <= half; ++k1) {
                const int* r1 = row(k1);
                bad1.clear();
                for (int t : base_bad) {
                    if (std::max(r0[t], r1[t]) < D_valid) bad1.push_back(t);
                }
                if (k0 > 1 && (int)bad1.size() > 140) continue; // prune degenerate non-unit k0

                for (int k2 = k1; k2 <= half; ++k2) {
                    const int* r2 = row(k2);
                    bad2.clear();
                    for (int t : bad1) {
                        int m = std::max(r0[t], std::max(r1[t], r2[t]));
                        if (m < D_valid) bad2.push_back(t);
                    }
                    if ((int)bad2.size() > 60) continue;

                    for (int k3 = k2; k3 <= half; ++k3) {
                        const int* r3 = row(k3);
                        bad3.clear();
                        for (int t : bad2) {
                            int m = std::max(std::max(r0[t], r1[t]), std::max(r2[t], r3[t]));
                            if (m < D_valid) bad3.push_back(t);
                        }
                        if ((int)bad3.size() > 28) continue;

                        local_best = std::max(local_best, global_best_dmin.load(std::memory_order_relaxed));

                        for (int k4 = k3; k4 <= half; ++k4) {
                            const int* r4 = row(k4);
                            int dmin = D_valid;
                            int n_coll = 0;
                            double deficit = 0.0;
                            bool ok = true;
                            for (int t : bad3) {
                                int m = std::max(std::max(r0[t], r1[t]), std::max(r2[t], std::max(r3[t], r4[t])));
                                if (m < local_best - 2) { ok = false; break; }
                                if (m < dmin) dmin = m;
                                if (m < D_valid) {
                                    ++n_coll;
                                    double r = 3.5 * m / (double)N;
                                    deficit += (1.0 - r) * (1.0 - r);
                                }
                            }
                            if (!ok) continue;
                            // Check gcd(k0..k4, N) == 1 so points are distinct!
                            int g = std::gcd(k0, std::gcd(k1, std::gcd(k2, std::gcd(k3, std::gcd(k4, N)))));
                            if (g != 1) continue;

                            if (dmin > local_best) {
                                local_best = dmin;
                                int prev = global_best_dmin.load(std::memory_order_relaxed);
                                while (dmin > prev && !global_best_dmin.compare_exchange_weak(prev, dmin)) {}
                            }
                            if (dmin >= local_best - 1) {
                                // Keep top candidates
                                EvalResult er = eval_cyclic(N, {k0, k1, k2, k3, k4});
                                thread_top[tid].push_back(std::move(er));
                                if (thread_top[tid].size() > 200) {
                                    std::sort(thread_top[tid].begin(), thread_top[tid].end(),
                                        [](const EvalResult& a, const EvalResult& b) {
                                            if (a.dmin != b.dmin) return a.dmin > b.dmin;
                                            if (a.n_coll != b.n_coll) return a.n_coll < b.n_coll;
                                            return a.deficit < b.deficit;
                                        });
                                    thread_top[tid].resize(40);
                                }
                            }
                        }
                    }
                }
            }
        }
        fprintf(logf, "[S1 exhaustive d=5 N=%d k0=%d] best_dmin=%d (r_min=%.6f, D_valid=%d)\n",
                N, k0, global_best_dmin.load(), 3.5 * global_best_dmin.load() / (double)N, D_valid);
        fflush(logf);
    }

    std::vector<EvalResult> all;
    for (auto& v : thread_top) {
        for (auto& e : v) all.push_back(std::move(e));
    }
    std::sort(all.begin(), all.end(), [](const EvalResult& a, const EvalResult& b) {
        if (a.dmin != b.dmin) return a.dmin > b.dmin;
        if (a.n_coll != b.n_coll) return a.n_coll < b.n_coll;
        return a.deficit < b.deficit;
    });
    // Deduplicate by (dmin, n_coll, k)
    std::vector<EvalResult> uniq;
    for (auto& e : all) {
        bool dup = false;
        for (auto& u : uniq) {
            if (u.k == e.k) { dup = true; break; }
        }
        if (!dup) uniq.push_back(e);
        if (uniq.size() >= 10) break;
    }
    return uniq;
}

// Fast multi-start Simulated Annealing + greedy coordinate ascent for d=6, 7, 8 cyclic lattices
static std::vector<EvalResult> search_high_d(int d, int N, double time_budget_sec, FILE* logf) {
    int half = N / 2;
    int D_valid = (2 * N + 6) / 7;
    double scale = 3.5 / (double)N;
    int num_threads = omp_get_max_threads();
    std::vector<std::vector<EvalResult>> thread_best(num_threads);

    auto t_start = std::chrono::steady_clock::now();
    std::atomic<int> global_best_dmin{0};
    std::atomic<int64_t> global_evals{0};

    // Candidate pool for k_j: always keep k_0 = 1 so we only scan t = 1 .. D_valid - 1!
    // Wait: what if Dmin > D_valid? If every t in 1..D_valid-1 has max >= D_valid, then Dmin >= D_valid!
    // To also score above D_valid, scan t = 1 .. min(half, D_valid + 10)
    int t_scan = std::min(half, D_valid + 4);

    // Precompute bad-index helper? No, N can be 12723 so table would be 12723*3640*4 = 185MB (actually fits in RAM easily, or compute on the fly with 64-bit mul!).
    // Even faster: keep per-coordinate current max array over t = 1..t_scan!
    // When changing ONE coordinate k[j] -> k_new, recomputing max over d-1 others + new k_j takes O(t_scan)!
    // For N=12723, t_scan=3640, that's 3640 integer ops = ~1.5 microseconds per candidate!!

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ ((uint64_t)tid * 1000003ULL) ^ ((uint64_t)N << 20) ^ (uint64_t)d);
        std::uniform_int_distribution<int> k_dist(2, half);
        std::uniform_int_distribution<int> j_dist(1, d - 1);
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        std::vector<int> k(d);
        std::vector<int> best_k(d);
        std::vector<std::vector<int>> vals(d, std::vector<int>(t_scan + 1));
        std::vector<int> other_max(t_scan + 1);
        std::vector<int> cur_max(t_scan + 1);

        auto score_from_max = [&](const std::vector<int>& mx, int& out_dmin, int& out_ncoll) -> double {
            int dm = half;
            int nc = 0;
            double pen = 0.0;
            // Smooth minimax objective: maximize dmin strongly, then minimize deficit below D_valid
            for (int t = 1; t <= t_scan; ++t) {
                int v = mx[t];
                if (v < dm) dm = v;
                if (v < D_valid) {
                    ++nc;
                    double gap = (double)(D_valid - v) / (double)D_valid;
                    pen += gap * gap + 0.002 * gap + 1e-5;
                }
            }
            out_dmin = dm;
            out_ncoll = nc;
            // Combine worst-case gap and total collision penalty
            double worst_gap = std::max(0.0, (double)(D_valid - dm) / (double)D_valid);
            return -(12.0 * worst_gap * worst_gap + 2.5 * worst_gap + 1.5 * pen);
        };

        auto fill_coord = [&](int j, int kj) {
            int64_t acc = 0;
            for (int t = 1; t <= t_scan; ++t) {
                acc += kj;
                if (acc >= N) acc -= N;
                vals[j][t] = (acc <= N - acc) ? (int)acc : (int)(N - acc);
            }
        };

        auto recompute_all = [&]() {
            for (int t = 1; t <= t_scan; ++t) {
                int m = vals[0][t];
                for (int j = 1; j < d; ++j) if (vals[j][t] > m) m = vals[j][t];
                cur_max[t] = m;
            }
        };

        // Pre-fill coord 0 (k[0] = 1)
        k[0] = 1;
        fill_coord(0, 1);

        int64_t local_evals = 0;
        int restart = 0;
        while (true) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed >= time_budget_sec) break;
            ++restart;

            // Initialize: either random, or algebraic power-residue (1, a, a^2, ..., a^{d-1} mod N)
            k[0] = 1;
            if (restart % 5 == 1) {
                // Algebraic multiplicative progression (torus packet / Reed-Solomon style!)
                int64_t a = k_dist(rng);
                int64_t p = 1;
                for (int j = 1; j < d; ++j) {
                    p = (p * a) % N;
                    int s = (p <= N - p) ? (int)p : (int)(N - p);
                    k[j] = std::max(2, s);
                }
            } else if (restart % 5 == 2) {
                // Greedy sequential construction: pick k_j maximizing min over currently bad t
                for (int j = 1; j < d; ++j) {
                    // Build current max over 0..j-1
                    std::vector<int> bad_t;
                    for (int t = 1; t <= t_scan; ++t) {
                        int m = vals[0][t];
                        for (int i = 1; i < j; ++i) if (vals[i][t] > m) m = vals[i][t];
                        if (m < D_valid) bad_t.push_back(t);
                    }
                    int best_kj = k_dist(rng);
                    int best_dm = -1;
                    int best_nc = 1e9;
                    int trials = (j == d - 1) ? std::min(half, 1200) : 250;
                    for (int tr = 0; tr < trials; ++tr) {
                        int cand = k_dist(rng);
                        int dm = D_valid;
                        int nc = 0;
                        for (int t : bad_t) {
                            int m = vals[0][t];
                            for (int i = 1; i < j; ++i) if (vals[i][t] > m) m = vals[i][t];
                            int v = sym_mod((int64_t)cand * t, N);
                            if (v > m) m = v;
                            if (m < dm) dm = m;
                            if (m < D_valid) ++nc;
                        }
                        if (dm > best_dm || (dm == best_dm && nc < best_nc)) {
                            best_dm = dm;
                            best_nc = nc;
                            best_kj = cand;
                        }
                    }
                    k[j] = best_kj;
                    fill_coord(j, k[j]);
                }
            } else {
                for (int j = 1; j < d; ++j) k[j] = k_dist(rng);
            }
            for (int j = 1; j < d; ++j) fill_coord(j, k[j]);
            recompute_all();

            int cur_dmin = 0, cur_nc = 0;
            double cur_sc = score_from_max(cur_max, cur_dmin, cur_nc);

            int best_run_dmin = cur_dmin;
            int best_run_nc = cur_nc;
            double best_run_sc = cur_sc;
            best_k = k;

            // Simulated annealing + targeted local/global coordinate sweeps
            int steps = (N <= 1200) ? 4500 : (N <= 4000 ? 2200 : 900);
            double T0 = 0.04, T1 = 1e-5;
            for (int step = 0; step < steps; ++step) {
                double frac = (double)step / (double)steps;
                double temp = T0 * std::pow(T1 / T0, frac);

                int j = j_dist(rng);
                // Compute other_max excluding j
                for (int t = 1; t <= t_scan; ++t) {
                    int m = vals[0][t];
                    for (int i = 1; i < d; ++i) {
                        if (i != j && vals[i][t] > m) m = vals[i][t];
                    }
                    other_max[t] = m;
                }
                // Extract only indices where other_max[t] < D_valid!! HUGE SPEEDUP!!
                std::vector<int> act_t;
                act_t.reserve(256);
                for (int t = 1; t <= t_scan; ++t) {
                    if (other_max[t] < D_valid) act_t.push_back(t);
                }

                // Try a small batch of proposals for coordinate j (local + global jumps!)
                int n_prop = (act_t.size() <= 40) ? 24 : 8;
                int prop_best_kj = k[j];
                double prop_best_sc = -1e18;
                int prop_best_dm = 0, prop_best_nc = 1e9;

                for (int p = 0; p < n_prop; ++p) {
                    int cand;
                    if (p < n_prop / 2) {
                        cand = k_dist(rng);
                    } else {
                        int delta = (int)((rng() % 41)) - 20;
                        cand = k[j] + delta;
                        if (cand < 2) cand = 2 + (rng() % (half - 1));
                        if (cand > half) cand = 2 + (rng() % (half - 1));
                    }
                    int dm = D_valid;
                    int nc = 0;
                    double pen = 0.0;
                    for (int t : act_t) {
                        int v = sym_mod((int64_t)cand * t, N);
                        int m = (v > other_max[t]) ? v : other_max[t];
                        if (m < dm) dm = m;
                        if (m < D_valid) {
                            ++nc;
                            double gap = (double)(D_valid - m) / (double)D_valid;
                            pen += gap * gap + 0.002 * gap + 1e-5;
                        }
                    }
                    double wg = std::max(0.0, (double)(D_valid - dm) / (double)D_valid);
                    double sc = -(12.0 * wg * wg + 2.5 * wg + 1.5 * pen);
                    ++local_evals;
                    if (sc > prop_best_sc) {
                        prop_best_sc = sc;
                        prop_best_kj = cand;
                        prop_best_dm = dm;
                        prop_best_nc = nc;
                    }
                }

                if (prop_best_sc >= cur_sc || u01(rng) < std::exp((prop_best_sc - cur_sc) / temp)) {
                    k[j] = prop_best_kj;
                    fill_coord(j, k[j]);
                    for (int t = 1; t <= t_scan; ++t) {
                        cur_max[t] = std::max(other_max[t], vals[j][t]);
                    }
                    cur_sc = prop_best_sc;
                    cur_dmin = prop_best_dm;
                    cur_nc = prop_best_nc;
                    if (cur_dmin > best_run_dmin || (cur_dmin == best_run_dmin && cur_sc > best_run_sc)) {
                        best_run_dmin = cur_dmin;
                        best_run_nc = cur_nc;
                        best_run_sc = cur_sc;
                        best_k = k;
                    }
                }
            }

            // Final exact coordinate polish (sweep ALL k_j in 2..half if act_t is small!)
            k = best_k;
            for (int j = 1; j < d; ++j) fill_coord(j, k[j]);
            bool improved = true;
            int polish_rounds = 0;
            while (improved && polish_rounds < 4) {
                improved = false;
                ++polish_rounds;
                for (int j = 1; j < d; ++j) {
                    std::vector<int> act_t;
                    for (int t = 1; t <= t_scan; ++t) {
                        int m = vals[0][t];
                        for (int i = 1; i < d; ++i) if (i != j && vals[i][t] > m) m = vals[i][t];
                        other_max[t] = m;
                        if (m < D_valid) act_t.push_back(t);
                    }
                    if ((int)act_t.size() > 80) continue;
                    int cur_best_kj = k[j];
                    int cur_dm = best_run_dmin;
                    double cur_best_sc = best_run_sc;
                    for (int cand = 2; cand <= half; ++cand) {
                        int dm = D_valid;
                        int nc = 0;
                        double pen = 0.0;
                        for (int t : act_t) {
                            int v = sym_mod((int64_t)cand * t, N);
                            int m = (v > other_max[t]) ? v : other_max[t];
                            if (m < dm) dm = m;
                            if (m < D_valid) {
                                ++nc;
                                double gap = (double)(D_valid - m) / (double)D_valid;
                                pen += gap * gap + 0.002 * gap + 1e-5;
                            }
                        }
                        double wg = std::max(0.0, (double)(D_valid - dm) / (double)D_valid);
                        double sc = -(12.0 * wg * wg + 2.5 * wg + 1.5 * pen);
                        ++local_evals;
                        if (dm > cur_dm || (dm == cur_dm && sc > cur_best_sc + 1e-12)) {
                            cur_dm = dm;
                            cur_best_sc = sc;
                            cur_best_kj = cand;
                        }
                    }
                    if (cur_best_kj != k[j]) {
                        k[j] = cur_best_kj;
                        fill_coord(j, k[j]);
                        best_run_dmin = cur_dm;
                        best_run_sc = cur_best_sc;
                        best_k = k;
                        improved = true;
                    }
                }
            }

            EvalResult er = eval_cyclic(N, best_k);
            int prev = global_best_dmin.load(std::memory_order_relaxed);
            if (er.dmin > prev) {
                while (er.dmin > prev && !global_best_dmin.compare_exchange_weak(prev, er.dmin)) {}
            }
            thread_best[tid].push_back(std::move(er));
            if (thread_best[tid].size() > 60) {
                std::sort(thread_best[tid].begin(), thread_best[tid].end(),
                    [](const EvalResult& a, const EvalResult& b) {
                        if (a.dmin != b.dmin) return a.dmin > b.dmin;
                        if (a.n_coll != b.n_coll) return a.n_coll < b.n_coll;
                        return a.deficit < b.deficit;
                    });
                thread_best[tid].resize(15);
            }
        }
        global_evals.fetch_add(local_evals, std::memory_order_relaxed);
    }

    std::vector<EvalResult> all;
    for (auto& v : thread_best) for (auto& e : v) all.push_back(std::move(e));
    std::sort(all.begin(), all.end(), [](const EvalResult& a, const EvalResult& b) {
        if (a.dmin != b.dmin) return a.dmin > b.dmin;
        if (a.n_coll != b.n_coll) return a.n_coll < b.n_coll;
        return a.deficit < b.deficit;
    });
    std::vector<EvalResult> uniq;
    for (auto& e : all) {
        bool dup = false;
        for (auto& u : uniq) if (u.k == e.k) { dup = true; break; }
        if (!dup) uniq.push_back(e);
        if (uniq.size() >= 10) break;
    }
    fprintf(logf, "[S1 search d=%d N=%d] evals=%lld best_dmin=%d/%d (r_min=%.6f, n_coll=%d, deficit=%.6e)\n",
            d, N, (long long)global_evals.load(),
            uniq.empty() ? 0 : uniq[0].dmin, D_valid,
            uniq.empty() ? 0.0 : scale * uniq[0].dmin,
            uniq.empty() ? -1 : uniq[0].n_coll,
            uniq.empty() ? -1.0 : uniq[0].deficit);
    fflush(logf);
    return uniq;
}

int main(int argc, char** argv) {
    const char* out_json = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/s1_cyclic_results.json";
    const char* log_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/progress.log";
    FILE* logf = fopen(log_path, "a");
    if (!logf) { perror("fopen log"); return 1; }
    fprintf(logf, "=== S1 Cyclic Lattice Search Start (threads=%d) ===\n", omp_get_max_threads());
    fflush(logf);

    struct Target { int d; int N; bool exhaustive; double secs; };
    std::vector<Target> targets = {
        {5, 367,   true,  0.0},
        {5, 368,   true,  0.0},
        {6, 1109,  false, 8.0},
        {6, 1198,  false, 15.0},
        {7, 3904,  false, 18.0},
        {8, 12723, false, 20.0}
    };

    std::ofstream jf(out_json);
    jf << "{\n";
    for (size_t ti = 0; ti < targets.size(); ++ti) {
        auto& tg = targets[ti];
        auto t0 = std::chrono::steady_clock::now();
        std::vector<EvalResult> res = tg.exhaustive
            ? exhaustive_d5(tg.N, logf)
            : search_high_d(tg.d, tg.N, tg.secs, logf);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        fprintf(logf, "  -> Done d=%d N=%d in %.2fs, top1 r_min=%.6f n_coll=%d k=[",
                tg.d, tg.N, dt, res.empty() ? 0.0 : 3.5 * res[0].dmin / (double)tg.N,
                res.empty() ? -1 : res[0].n_coll);
        if (!res.empty()) {
            for (size_t i = 0; i < res[0].k.size(); ++i)
                fprintf(logf, "%s%d", i ? "," : "", res[0].k[i]);
        }
        fprintf(logf, "]\n");
        fflush(logf);

        jf << "  \"d" << tg.d << "_N" << tg.N << "\": [\n";
        for (size_t ri = 0; ri < res.size(); ++ri) {
            auto& e = res[ri];
            jf << "    {\"d\": " << tg.d << ", \"N\": " << tg.N
               << ", \"dmin\": " << e.dmin
               << ", \"D_valid\": " << ((2 * tg.N + 6) / 7)
               << ", \"r_min\": " << (3.5 * e.dmin / (double)tg.N)
               << ", \"n_coll\": " << e.n_coll
               << ", \"deficit\": " << e.deficit
               << ", \"k\": [";
            for (size_t i = 0; i < e.k.size(); ++i) jf << (i ? ", " : "") << e.k[i];
            jf << "], \"coll_t\": [";
            for (size_t i = 0; i < e.coll_t.size(); ++i) jf << (i ? ", " : "") << e.coll_t[i];
            jf << "]}" << (ri + 1 < res.size() ? "," : "") << "\n";
        }
        jf << "  ]" << (ti + 1 < targets.size() ? "," : "") << "\n";
    }
    jf << "}\n";
    jf.close();
    fprintf(logf, "=== S1 Cyclic Lattice Search Complete ===\n");
    fclose(logf);
    return 0;
}
