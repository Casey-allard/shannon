// c5_c73_opt.cpp — Fast C++ optimizer for weighted independent sets in C_5 \boxtimes C_7^3 (1,715 vertices).
// Note: in our compatibility graph, (c1, p1) and (c2, p2) CONFLICT iff lee5(c1,c2) in {0,2} AND linf7(p1,p2) <= 1.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr int NC = 5;
static constexpr int NP = 343;
static constexpr int NV = NC * NP; // 1715

static std::array<int, 3> dec3(int p) {
    return {p / 49, (p / 7) % 7, p % 7};
}
static int lee(int a, int b, int q) {
    int d = std::abs(a - b);
    return std::min(d, q - d);
}
static bool conflicts(int u, int v) {
    int c1 = u / NP, p1 = u % NP;
    int c2 = v / NP, p2 = v % NP;
    if (lee(c1, c2, 5) == 1) return false; // adjacent in C5 = compatible!
    auto a = dec3(p1), b = dec3(p2);
    return lee(a[0], b[0], 7) <= 1 && lee(a[1], b[1], 7) <= 1 && lee(a[2], b[2], 7) <= 1;
}

static void run_opt(const std::string& label, const std::array<int, 5>& w, int seconds, uint64_t seed) {
    std::vector<std::vector<int>> adj(NV);
    for (int i = 0; i < NV; ++i) {
        for (int j = i + 1; j < NV; ++j) {
            if (conflicts(i, j)) {
                adj[i].push_back(j);
                adj[j].push_back(i);
            }
        }
    }
    std::vector<int> wt(NV);
    for (int i = 0; i < NV; ++i) wt[i] = w[i / NP];

    std::mt19937_64 rng(seed);
    auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(seconds);

    int best_val = -1;
    std::vector<int> best_sol;
    std::array<int, 5> best_cnt{};

    // Multi-start SA + greedy-refill + 1-2 swap!
    std::vector<int> order(NV);
    std::iota(order.begin(), order.end(), 0);
    std::vector<uint8_t> in_sol(NV, 0);
    std::vector<int> cnt(NV, 0); // number of conflicting neighbors in sol
    std::vector<int> sol;
    std::vector<int> free_v;
    int64_t total_iters = 0;

    while (std::chrono::steady_clock::now() < deadline) {
        std::fill(in_sol.begin(), in_sol.end(), 0);
        std::fill(cnt.begin(), cnt.end(), 0);
        sol.clear();
        int cur_val = 0;

        // Randomized greedy start
        std::shuffle(order.begin(), order.end(), rng);
        // Bias toward higher weights
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            return wt[a] + (int)(rng() % 50) > wt[b] + (int)(rng() % 50);
        });
        for (int v : order) {
            if (cnt[v] == 0) {
                in_sol[v] = 1;
                sol.push_back(v);
                cur_val += wt[v];
                for (int u : adj[v]) ++cnt[u];
            }
        }

        // SA / Iterated local search with conflict-penalized or drop-and-refill
        int local_best = cur_val;
        double T0 = (w[3] > 10) ? 40.0 : 1.2;
        double T1 = (w[3] > 10) ? 0.5 : 0.05;
        int steps = 250000;
        for (int st = 0; st < steps; ++st) {
            ++total_iters;
            if ((st & 8191) == 0 && std::chrono::steady_clock::now() >= deadline) break;
            double frac = (double)st / steps;
            double T = T0 * std::pow(T1 / T0, frac);

            // Pick a random vertex v NOT in sol with low conflict count (1 or 2)
            int v = (int)(rng() % NV);
            if (in_sol[v]) continue;
            if (cnt[v] > 3) continue;

            // Compute delta if we force v in and eject its conflicting neighbors in sol, then greedily add free!
            int delta = wt[v];
            int ejected[16];
            int ne = 0;
            for (int u : adj[v]) {
                if (in_sol[u]) {
                    ejected[ne++] = u;
                    delta -= wt[u];
                }
            }
            if (ne > 4) continue;

            // Quick accept test on base move (or always try refill if close)
            bool try_refill = (delta >= 0) || (std::exp((double)delta / T) > (double)(rng() & 0xFFFFF) / 1048576.0);
            if (!try_refill && ne >= 2) continue;

            // Apply move temporarily
            for (int i = 0; i < ne; ++i) {
                int u = ejected[i];
                in_sol[u] = 0;
                for (int z : adj[u]) --cnt[z];
            }
            in_sol[v] = 1;
            for (int z : adj[v]) ++cnt[z];
            int new_val = cur_val + delta;

            // Collect newly free vertices adjacent to ejected
            free_v.clear();
            for (int i = 0; i < ne; ++i) {
                int u = ejected[i];
                for (int z : adj[u]) {
                    if (!in_sol[z] && cnt[z] == 0) free_v.push_back(z);
                }
            }
            // Add in random/weight order
            if (!free_v.empty()) {
                if (free_v.size() > 1) {
                    std::sort(free_v.begin(), free_v.end(), [&](int a, int b) { return wt[a] > wt[b]; });
                }
                for (int z : free_v) {
                    if (!in_sol[z] && cnt[z] == 0) {
                        in_sol[z] = 1;
                        for (int q : adj[z]) ++cnt[q];
                        new_val += wt[z];
                    }
                }
            }

            int full_delta = new_val - cur_val;
            bool accept = (full_delta >= 0) || (std::exp((double)full_delta / T) > (double)(rng() & 0xFFFFF) / 1048576.0);
            if (accept) {
                cur_val = new_val;
                if (cur_val > local_best) {
                    local_best = cur_val;
                    if (cur_val > best_val) {
                        best_val = cur_val;
                        best_sol.clear();
                        best_cnt.fill(0);
                        for (int i = 0; i < NV; ++i) {
                            if (in_sol[i]) {
                                best_sol.push_back(i);
                                best_cnt[i / NP]++;
                            }
                        }
                        std::cout << "  [" << label << "] NEW BEST val=" << best_val
                                  << " |S|=" << best_sol.size()
                                  << " cnt=[" << best_cnt[0] << "," << best_cnt[1] << "," << best_cnt[2]
                                  << "," << best_cnt[3] << "," << best_cnt[4] << "]" << std::endl;
                    }
                }
            } else {
                // Undo everything added in free_v and v, restore ejected
                for (int z : free_v) {
                    if (in_sol[z]) {
                        in_sol[z] = 0;
                        for (int q : adj[z]) --cnt[q];
                    }
                }
                in_sol[v] = 0;
                for (int z : adj[v]) --cnt[z];
                for (int i = 0; i < ne; ++i) {
                    int u = ejected[i];
                    in_sol[u] = 1;
                    for (int z : adj[u]) ++cnt[z];
                }
            }
        }
    }
    // Verify best_sol strictly
    int bad = 0;
    for (size_t i = 0; i < best_sol.size(); ++i)
        for (size_t j = i + 1; j < best_sol.size(); ++j)
            if (conflicts(best_sol[i], best_sol[j])) ++bad;
    std::cout << "RESULT [" << label << "]: best_val=" << best_val
              << " |S|=" << best_sol.size()
              << " cnt=[" << best_cnt[0] << "," << best_cnt[1] << "," << best_cnt[2]
              << "," << best_cnt[3] << "," << best_cnt[4] << "]"
              << " bad=" << bad << " iters=" << total_iters << std::endl;
    // Save best_sol
    if (!best_sol.empty()) {
        std::ofstream out("research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w07/cat_" + label + ".txt");
        out << "# C5_bar x C7^3 val=" << best_val << " |S|=" << best_sol.size() << "\n";
        for (int v : best_sol) {
            auto a = dec3(v % NP);
            out << (v / NP) << " " << a[0] << " " << a[1] << " " << a[2] << "\n";
        }
    }
}

int main() {
    run_opt("uniform", {1, 1, 1, 1, 1}, 6, 101);
    run_opt("w12143", {26, 341, 8, 359, 8}, 8, 202);
    run_opt("w_b10", {26, 341, 10, 357, 10}, 5, 303);
    run_opt("w_sym_b8", {359, 8, 8, 359, 8}, 5, 404);
    run_opt("w_20_347", {20, 347, 8, 359, 8}, 5, 505);
    return 0;
}
