// hk_c73_opt.cpp — 8-core SA optimizer on arbitrary H_K_bar \boxtimes C_7^3 fiber-swap graph.
// Every solution lifts directly to an EXACT zero-conflict independent set in C_7^8!
#include <algorithm>
#include <array>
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

static constexpr int NP = 343;
static std::array<int, 3> dec3(int p) { return {p / 49, (p / 7) % 7, p % 7}; }
static int lee(int a, int b, int q) { int d = std::abs(a - b); return std::min(d, q - d); }

struct Fiber {
    std::string name;
    std::vector<std::array<int, 5>> pts;
};

static bool compat5(const Fiber& A, const Fiber& B) {
    for (const auto& u : A.pts)
        for (const auto& v : B.pts) {
            bool adj = true;
            for (int j = 0; j < 5; ++j) if (lee(u[j], v[j], 7) > 1) { adj = false; break; }
            if (adj) return false;
        }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string path = argv[1];
    int seconds = (argc >= 3) ? std::stoi(argv[2]) : 25;
    std::string out_path = (argc >= 4) ? argv[3] : "";

    std::ifstream in(path);
    int K = 0;
    in >> K;
    std::vector<Fiber> F(K);
    for (int i = 0; i < K; ++i) {
        std::string tag; int sz;
        in >> tag >> F[i].name >> sz;
        F[i].pts.resize(sz);
        for (int t = 0; t < sz; ++t)
            for (int j = 0; j < 5; ++j) in >> F[i].pts[t][j];
    }

    std::vector<std::vector<bool>> ok(K, std::vector<bool>(K, false));
    for (int i = 0; i < K; ++i)
        for (int j = 0; j < K; ++j)
            ok[i][j] = (i != j) && compat5(F[i], F[j]);

    // Precompute 3D closed neighborhood
    std::vector<std::vector<int>> adj3(NP);
    for (int p = 0; p < NP; ++p) {
        auto a = dec3(p);
        for (int q = 0; q < NP; ++q) {
            auto b = dec3(q);
            if (lee(a[0], b[0], 7) <= 1 && lee(a[1], b[1], 7) <= 1 && lee(a[2], b[2], 7) <= 1)
                adj3[p].push_back(q);
        }
    }

    int NV = K * NP;
    std::vector<std::vector<int>> ADJ(NV);
    std::vector<int> wt(NV);
    for (int c1 = 0; c1 < K; ++c1) {
        for (int p1 = 0; p1 < NP; ++p1) {
            int u = c1 * NP + p1;
            wt[u] = (int)F[c1].pts.size();
            for (int p2 : adj3[p1]) {
                for (int c2 = 0; c2 < K; ++c2) {
                    if (c1 == c2 && p1 == p2) continue;
                    if (!ok[c1][c2]) {
                        ADJ[u].push_back(c2 * NP + p2);
                    }
                }
            }
        }
    }
    std::cout << "Loaded K=" << K << " NV=" << NV << std::endl;

    std::mutex mtx;
    int best_val = -1;
    std::vector<int> best_sol;

    auto worker = [&](int tid) {
        std::mt19937_64 rng(0xABCDEF0123456789ULL ^ (tid + 1) * 0x9E3779B97F4A7C15ULL);
        auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(seconds);
        std::vector<uint8_t> in_sol(NV, 0);
        std::vector<int> cnt(NV, 0);
        std::vector<int> order(NV);
        std::iota(order.begin(), order.end(), 0);
        std::vector<int> free_v;
        free_v.reserve(128);
        std::vector<int> ejected;
        ejected.reserve(32);

        while (std::chrono::steady_clock::now() < deadline) {
            std::fill(in_sol.begin(), in_sol.end(), 0);
            std::fill(cnt.begin(), cnt.end(), 0);
            int cur_val = 0;

            std::shuffle(order.begin(), order.end(), rng);
            int noise = (int)(rng() % 450 + 30);
            std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
                return wt[a] + (int)(rng() % noise) > wt[b] + (int)(rng() % noise);
            });
            for (int v : order) {
                if (cnt[v] == 0) {
                    in_sol[v] = 1;
                    cur_val += wt[v];
                    for (int u : ADJ[v]) ++cnt[u];
                }
            }

            double T0 = (tid % 2 == 0) ? 400.0 : 80.0;
            double T1 = 0.5;
            int steps = 250000;
            for (int st = 0; st < steps; ++st) {
                if ((st & 8191) == 0 && std::chrono::steady_clock::now() >= deadline) break;
                double T = T0 * std::pow(T1 / T0, (double)st / steps);
                int v = (int)(rng() % NV);
                if (in_sol[v]) continue;
                if (cnt[v] > 8) continue;

                ejected.clear();
                int delta = wt[v];
                for (int u : ADJ[v]) {
                    if (in_sol[u]) {
                        ejected.push_back(u);
                        delta -= wt[u];
                    }
                }
                if (delta < -500) continue;

                for (int u : ejected) {
                    in_sol[u] = 0;
                    for (int z : ADJ[u]) --cnt[z];
                }
                in_sol[v] = 1;
                for (int z : ADJ[v]) ++cnt[z];

                free_v.clear();
                for (int u : ejected) {
                    for (int z : ADJ[u]) {
                        if (!in_sol[z] && cnt[z] == 0) free_v.push_back(z);
                    }
                }
                if (free_v.size() > 1) {
                    std::sort(free_v.begin(), free_v.end(), [&](int a, int b) { return wt[a] > wt[b]; });
                }
                int did[128]; int ndid = 0;
                for (int z : free_v) {
                    if (!in_sol[z] && cnt[z] == 0 && ndid < 128) {
                        in_sol[z] = 1;
                        for (int q : ADJ[z]) ++cnt[q];
                        delta += wt[z];
                        did[ndid++] = z;
                    }
                }

                if (delta >= 0 || std::exp((double)delta / T) > (double)(rng() & 0xFFFFF) / 1048576.0) {
                    cur_val += delta;
                    if (cur_val > best_val) {
                        std::lock_guard<std::mutex> lk(mtx);
                        if (cur_val > best_val) {
                            best_val = cur_val;
                            best_sol.clear();
                            std::vector<int> ccnt(K, 0);
                            for (int i = 0; i < NV; ++i) if (in_sol[i]) { best_sol.push_back(i); ccnt[i / NP]++; }
                            std::cout << "  [T" << tid << "] NEW BEST M=" << best_val << " |S|=" << best_sol.size() << " cnt=[";
                            for (int c = 0; c < K; ++c) std::cout << (c?",":"") << F[c].name << ":" << ccnt[c];
                            std::cout << "]" << std::endl;
                            if (!out_path.empty() && best_val >= 12144) {
                                std::ofstream out(out_path);
                                out << "# d=8 M=" << best_val << " from hk_c73_opt\n";
                                for (int idx : best_sol) {
                                    auto p3 = dec3(idx % NP);
                                    for (const auto& p5 : F[idx / NP].pts) {
                                        out << p3[0] << " " << p3[1] << " " << p3[2] << " "
                                            << p5[0] << " " << p5[1] << " " << p5[2] << " "
                                            << p5[3] << " " << p5[4] << "\n";
                                    }
                                }
                            }
                        }
                    }
                } else {
                    for (int i = 0; i < ndid; ++i) {
                        int z = did[i]; in_sol[z] = 0;
                        for (int q : ADJ[z]) --cnt[q];
                    }
                    in_sol[v] = 0;
                    for (int z : ADJ[v]) --cnt[z];
                    for (int u : ejected) {
                        in_sol[u] = 1;
                        for (int z : ADJ[u]) ++cnt[z];
                    }
                }
            }
        }
    };

    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) ths.emplace_back(worker, t);
    for (auto& th : ths) th.join();
    std::cout << "FINAL hk_c73_opt: best_M=" << best_val << " |S|=" << best_sol.size() << std::endl;
    return 0;
}
