// c5_c73_opt2.cpp — 8-core high-temperature SA + LNS optimizer for C5_bar x C7^3 (1,715 vertices).
// Properly tempered for [26, 341, 8, 359, 8] and other weight profiles, plus uniform |S| push >= 73.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr int NC = 5;
static constexpr int NP = 343;
static constexpr int NV = NC * NP; // 1715

static std::array<int, 3> dec3(int p) { return {p / 49, (p / 7) % 7, p % 7}; }
static int enc3(int a, int b, int c) { return (a * 7 + b) * 7 + c; }
static int lee(int a, int b, int q) { int d = std::abs(a - b); return std::min(d, q - d); }
static bool conflicts(int u, int v) {
    int c1 = u / NP, p1 = u % NP;
    int c2 = v / NP, p2 = v % NP;
    if (lee(c1, c2, 5) == 1) return false;
    auto a = dec3(p1), b = dec3(p2);
    return lee(a[0], b[0], 7) <= 1 && lee(a[1], b[1], 7) <= 1 && lee(a[2], b[2], 7) <= 1;
}

static std::vector<std::vector<int>> ADJ;

static void build_adj() {
    ADJ.assign(NV, {});
    for (int i = 0; i < NV; ++i)
        for (int j = i + 1; j < NV; ++j)
            if (conflicts(i, j)) { ADJ[i].push_back(j); ADJ[j].push_back(i); }
}

static std::vector<int> load_cat(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> s;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int c, x, y, z;
        if (iss >> c >> x >> y >> z) s.push_back(c * NP + enc3(x, y, z));
    }
    return s;
}

static int score_all_sym(const std::array<int, 5>& cnt, const std::array<int, 5>& w) {
    int best = -1;
    for (int dir : {1, 4}) {
        for (int rot = 0; rot < 5; ++rot) {
            int s = 0;
            for (int i = 0; i < 5; ++i) {
                s += cnt[(rot + i * dir) % 5] * w[i];
            }
            if (s > best) best = s;
        }
    }
    return best;
}

struct Shared {
    std::mutex mtx;
    int best_val = -1;
    std::vector<int> best_sol;
    std::array<int, 5> best_cnt{};
    std::string out_path;
};

static void worker(int tid, const std::string& label, const std::array<int, 5>& w,
                   const std::vector<int>& init_sol, bool use_init,
                   double T0, double T1, int seconds, Shared& sh) {
    std::vector<int> wt(NV);
    for (int i = 0; i < NV; ++i) wt[i] = w[i / NP];

    uint64_t seed = 0xDEADBEEF12345678ULL ^ (uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL
                    ^ (uint64_t)std::chrono::high_resolution_clock::now().time_since_epoch().count();
    std::mt19937_64 rng(seed);
    auto t0 = std::chrono::steady_clock::now();
    auto deadline = t0 + std::chrono::seconds(seconds);

    std::vector<int> order(NV);
    std::iota(order.begin(), order.end(), 0);
    std::vector<uint8_t> in_sol(NV, 0);
    std::vector<int> cnt(NV, 0);
    std::array<int, 5> ccnt{};
    std::vector<int> free_v;
    free_v.reserve(64);
    int64_t iters = 0;
    bool first_round = true;

    while (std::chrono::steady_clock::now() < deadline) {
        std::fill(in_sol.begin(), in_sol.end(), 0);
        std::fill(cnt.begin(), cnt.end(), 0);
        ccnt.fill(0);
        int cur_val = 0;

        if (use_init && first_round) {
            first_round = false;
            for (int v : init_sol) {
                if (cnt[v] == 0) {
                    in_sol[v] = 1;
                    ccnt[v / NP]++;
                    cur_val += wt[v];
                    for (int u : ADJ[v]) ++cnt[u];
                }
            }
        } else {
            // Randomized start (either pure random greedy or weight-biased)
            std::shuffle(order.begin(), order.end(), rng);
            int noise = (w[3] > 10) ? (int)(rng() % 500 + 20) : 0;
            if (noise > 0) {
                std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
                    return wt[a] + (int)(rng() % noise) > wt[b] + (int)(rng() % noise);
                });
            }
            for (int v : order) {
                if (cnt[v] == 0) {
                    in_sol[v] = 1;
                    ccnt[v / NP]++;
                    cur_val += wt[v];
                    for (int u : ADJ[v]) ++cnt[u];
                }
            }
        }

        // Occasional 2-phase homotopy if w[3] > 10: first optimize cardinality, then switch to exact w!
        bool use_homotopy = (w[3] > 10 && (tid % 2 == 1) && !use_init);
        int steps = use_init ? 1000000 : 400000;
        for (int st = 0; st < steps; ++st) {
            ++iters;
            if ((st & 8191) == 0 && std::chrono::steady_clock::now() >= deadline) break;
            double frac = (double)st / steps;
            double T = T0 * std::pow(T1 / T0, frac);

            // In homotopy mode, inflate small weights for first 40% of steps
            int eff_bonus = (use_homotopy && frac < 0.40) ? (int)((0.40 - frac) / 0.40 * 350.0) : 0;

            int v = (int)(rng() % NV);
            if (in_sol[v]) continue;
            if (cnt[v] > 4) continue;

            int ejected[16];
            int ne = 0;
            int delta_real = wt[v];
            int delta_eff = wt[v] + (wt[v] < 100 ? eff_bonus : 0);
            for (int u : ADJ[v]) {
                if (in_sol[u]) {
                    ejected[ne++] = u;
                    delta_real -= wt[u];
                    delta_eff -= wt[u] + (wt[u] < 100 ? eff_bonus : 0);
                }
            }
            if (ne > 5) continue;

            // Apply
            for (int i = 0; i < ne; ++i) {
                int u = ejected[i];
                in_sol[u] = 0;
                ccnt[u / NP]--;
                for (int z : ADJ[u]) --cnt[z];
            }
            in_sol[v] = 1;
            ccnt[v / NP]++;
            for (int z : ADJ[v]) ++cnt[z];

            free_v.clear();
            for (int i = 0; i < ne; ++i) {
                int u = ejected[i];
                for (int z : ADJ[u]) {
                    if (!in_sol[z] && cnt[z] == 0) free_v.push_back(z);
                }
            }
            if (free_v.size() > 1) {
                std::shuffle(free_v.begin(), free_v.end(), rng);
                if (eff_bonus == 0) {
                    std::stable_sort(free_v.begin(), free_v.end(), [&](int a, int b) { return wt[a] > wt[b]; });
                }
            }
            int did_cnt = 0;
            int added_list[64];
            for (int z : free_v) {
                if (!in_sol[z] && cnt[z] == 0 && did_cnt < 64) {
                    in_sol[z] = 1;
                    ccnt[z / NP]++;
                    for (int q : ADJ[z]) ++cnt[q];
                    delta_real += wt[z];
                    delta_eff += wt[z] + (wt[z] < 100 ? eff_bonus : 0);
                    added_list[did_cnt++] = z;
                }
            }

            bool accept = (delta_eff >= 0) || (std::exp((double)delta_eff / T) > (double)(rng() & 0xFFFFF) / 1048576.0);
            if (accept) {
                cur_val += delta_real;
                int check_val = cur_val;
                if (check_val > sh.best_val) {
                    std::lock_guard<std::mutex> lk(sh.mtx);
                    if (check_val > sh.best_val) {
                        sh.best_val = check_val;
                        sh.best_cnt = ccnt;
                        sh.best_sol.clear();
                        for (int i = 0; i < NV; ++i) if (in_sol[i]) sh.best_sol.push_back(i);
                        std::cout << "  [" << label << " T" << tid << "] NEW BEST val=" << sh.best_val
                                  << " |S|=" << sh.best_sol.size()
                                  << " cnt=[" << ccnt[0] << "," << ccnt[1] << "," << ccnt[2]
                                  << "," << ccnt[3] << "," << ccnt[4] << "]" << std::endl;
                        std::ofstream out(sh.out_path);
                        out << "# " << label << " val=" << sh.best_val << " |S|=" << sh.best_sol.size()
                            << " cnt=[" << ccnt[0] << "," << ccnt[1] << "," << ccnt[2]
                            << "," << ccnt[3] << "," << ccnt[4] << "]\n";
                        for (int x : sh.best_sol) {
                            auto a = dec3(x % NP);
                            out << (x / NP) << " " << a[0] << " " << a[1] << " " << a[2] << "\n";
                        }
                    }
                }
            } else {
                for (int i = 0; i < did_cnt; ++i) {
                    int z = added_list[i];
                    in_sol[z] = 0;
                    ccnt[z / NP]--;
                    for (int q : ADJ[z]) --cnt[q];
                }
                in_sol[v] = 0;
                ccnt[v / NP]--;
                for (int z : ADJ[v]) --cnt[z];
                for (int i = 0; i < ne; ++i) {
                    int u = ejected[i];
                    in_sol[u] = 1;
                    ccnt[u / NP]++;
                    for (int z : ADJ[u]) ++cnt[z];
                }
            }
        }
    }
}

static void run_suite(const std::string& label, const std::array<int, 5>& w,
                      const std::vector<int>& init_sol, double T0, double T1,
                      int seconds, const std::string& out_path) {
    Shared sh;
    sh.out_path = out_path;
    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) {
        bool use_init = (t < 3 && !init_sol.empty());
        double myT0 = (t < 3) ? T0 * 0.5 : T0;
        ths.emplace_back(worker, t, label, w, std::cref(init_sol), use_init, myT0, T1, seconds, std::ref(sh));
    }
    for (auto& th : ths) th.join();
    int bad = 0;
    for (size_t i = 0; i < sh.best_sol.size(); ++i)
        for (size_t j = i + 1; j < sh.best_sol.size(); ++j)
            if (conflicts(sh.best_sol[i], sh.best_sol[j])) ++bad;
    std::cout << "FINAL [" << label << "]: best_val=" << sh.best_val
              << " |S|=" << sh.best_sol.size()
              << " cnt=[" << sh.best_cnt[0] << "," << sh.best_cnt[1] << "," << sh.best_cnt[2]
              << "," << sh.best_cnt[3] << "," << sh.best_cnt[4] << "] bad=" << bad
              << " sym_best=" << score_all_sym(sh.best_cnt, w) << std::endl;
}

int main(int argc, char** argv) {
    build_adj();
    std::string out_dir = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w07";
    auto init12143 = load_cat(out_dir + "/init_cat_12143.txt");
    std::cout << "Loaded init_cat_12143 |S|=" << init12143.size() << std::endl;
    run_suite("w12143_hot", {26, 341, 8, 359, 8}, init12143, 450.0, 0.4, 20, out_dir + "/cat2_w12143.txt");
    run_suite("uniform_hot", {1, 1, 1, 1, 1}, init12143, 1.5, 0.04, 15, out_dir + "/cat2_uniform.txt");
    run_suite("w_sym_b8_hot", {359, 8, 8, 359, 8}, {}, 450.0, 0.4, 15, out_dir + "/cat2_sym_b8.txt");
    return 0;
}
