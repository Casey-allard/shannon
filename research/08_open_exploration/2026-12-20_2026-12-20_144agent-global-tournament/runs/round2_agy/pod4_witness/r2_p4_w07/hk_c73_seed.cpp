// hk_c73_seed.cpp — Seeded directly from d8_stage21_12143 on the 15-node decomposed fiber graph
// (F0, F1, F2, G4, G5 + 5 independent swap component pairs a0..a4, b0..b4 of F3 U F4)!
// First checks exact free addable vertices (0.01s), then exact 1-to-k and 8-core SA + cluster release!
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
static int enc3(int a, int b, int c) { return (a * 7 + b) * 7 + c; }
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
    std::string hk_path = argv[1];
    std::string cat_path = argv[2];
    int seconds = (argc >= 4) ? std::stoi(argv[3]) : 35;
    std::string out_path = argv[4];

    std::ifstream in(hk_path);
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
    // Map names: F0=0, F1=1, F2=2, G4=3, G5=4, a0=5, b0=6, ..., a4=13, b4=14
    std::vector<std::vector<bool>> ok(K, std::vector<bool>(K, false));
    for (int i = 0; i < K; ++i)
        for (int j = 0; j < K; ++j)
            ok[i][j] = (i != j) && compat5(F[i], F[j]);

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
                    if (!ok[c1][c2]) ADJ[u].push_back(c2 * NP + p2);
                }
            }
        }
    }

    // Load init_cat_12143.txt: cyc=[0=F0, 1=F1, 2=F4(->b0..b4), 3=F2, 4=F3(->a0..a4)]
    std::vector<int> init_sol;
    {
        std::ifstream cin(cat_path);
        std::string line;
        while (std::getline(cin, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            int c, x, y, z;
            if (!(iss >> c >> x >> y >> z)) continue;
            int p = enc3(x, y, z);
            if (c == 0) init_sol.push_back(0 * NP + p);
            else if (c == 1) init_sol.push_back(1 * NP + p);
            else if (c == 3) init_sol.push_back(2 * NP + p);
            else if (c == 4) { // F3 -> a0..a4 (5,7,9,11,13)
                for (int k = 0; k < 5; ++k) init_sol.push_back((5 + 2 * k) * NP + p);
            } else if (c == 2) { // F4 -> b0..b4 (6,8,10,12,14)
                for (int k = 0; k < 5; ++k) init_sol.push_back((6 + 2 * k) * NP + p);
            }
        }
    }

    // Exact check on init_sol: free addable vertices!
    std::vector<uint8_t> in0(NV, 0);
    std::vector<int> cnt0(NV, 0);
    int val0 = 0;
    for (int v : init_sol) {
        if (cnt0[v] != 0) {
            std::cerr << "ERROR: conflict in init_sol at v=" << v << "\n";
            return 1;
        }
        in0[v] = 1;
        val0 += wt[v];
        for (int u : ADJ[v]) ++cnt0[u];
    }
    int free_cnt = 0;
    std::vector<int> free_list;
    for (int v = 0; v < NV; ++v) if (!in0[v] && cnt0[v] == 0) { ++free_cnt; free_list.push_back(v); }
    std::cout << "INIT 12143 loaded: val=" << val0 << " |S|=" << init_sol.size()
              << " FREE_ADDABLE=" << free_cnt << std::endl;
    if (free_cnt > 0) {
        for (int v : free_list) {
            auto p3 = dec3(v % NP);
            std::cout << "  FREE: " << F[v / NP].name << " (w=" << wt[v] << ") at ("
                      << p3[0] << "," << p3[1] << "," << p3[2] << ")\n";
        }
    }

    // Also check greedy fill!
    std::sort(free_list.begin(), free_list.end(), [&](int a, int b) { return wt[a] > wt[b]; });
    for (int v : free_list) {
        if (!in0[v] && cnt0[v] == 0) {
            in0[v] = 1; val0 += wt[v];
            for (int u : ADJ[v]) ++cnt0[u];
        }
    }
    if (val0 > 12143) {
        std::cout << "*** INSTANT FREE-FILL RECORD M=" << val0 << " ***" << std::endl;
        std::ofstream out(out_path);
        out << "# d=8 M=" << val0 << " instant free-fill on hk_fibers_15\n";
        for (int v = 0; v < NV; ++v) if (in0[v]) {
            auto p3 = dec3(v % NP);
            for (const auto& p5 : F[v / NP].pts) {
                out << p3[0] << " " << p3[1] << " " << p3[2] << " "
                    << p5[0] << " " << p5[1] << " " << p5[2] << " " << p5[3] << " " << p5[4] << "\n";
            }
        }
    }

    // Now run 8-core SA + low-T plateau push + occasional high-T reheat seeded from init_sol!
    std::mutex mtx;
    int best_val = val0;
    std::vector<int> best_sol;
    for (int v = 0; v < NV; ++v) if (in0[v]) best_sol.push_back(v);

    auto worker = [&](int tid) {
        std::mt19937_64 rng(0x13579BDF2468ACE0ULL ^ (tid + 1) * 0x9E3779B97F4A7C15ULL);
        auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(seconds);
        auto t0 = std::chrono::steady_clock::now();

        std::vector<uint8_t> in_sol = in0;
        std::vector<int> cnt = cnt0;
        int cur_val = val0;
        std::vector<int> free_v, ejected, did;
        free_v.reserve(128); ejected.reserve(32); did.reserve(128);

        double T_hi = (tid < 2) ? 2.5 : ((tid < 4) ? 10.0 : ((tid < 6) ? 35.0 : 180.0));
        double T_lo = 0.25;
        int64_t steps = 0;
        // Also collect ONLY vertices in the 10 tiny swap components for fast targeted moves on T0,T1!
        while (std::chrono::steady_clock::now() < deadline) {
            ++steps;
            if ((steps & 8191) == 0 && std::chrono::steady_clock::now() >= deadline) break;
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            double cyc = std::fmod(el * 0.25, 1.0);
            double T = T_hi * std::pow(T_lo / T_hi, cyc);

            int v;
            if (tid < 2 && (steps & 1) == 0) {
                // Target a_k, b_k (indices 5..14)
                int c = 5 + (int)(rng() % 10);
                v = c * NP + (int)(rng() % NP);
            } else {
                v = (int)(rng() % NV);
            }
            if (in_sol[v] || cnt[v] > 10) continue;

            ejected.clear();
            int delta = wt[v];
            for (int u : ADJ[v]) {
                if (in_sol[u]) {
                    ejected.push_back(u);
                    delta -= wt[u];
                }
            }
            if (delta < -400) continue;

            for (int u : ejected) { in_sol[u] = 0; for (int z : ADJ[u]) --cnt[z]; }
            in_sol[v] = 1; for (int z : ADJ[v]) ++cnt[z];

            free_v.clear();
            for (int u : ejected) {
                for (int z : ADJ[u]) if (!in_sol[z] && cnt[z] == 0) free_v.push_back(z);
            }
            if (free_v.size() > 1) {
                std::shuffle(free_v.begin(), free_v.end(), rng);
                std::stable_sort(free_v.begin(), free_v.end(), [&](int a, int b) { return wt[a] > wt[b]; });
            }
            did.clear();
            for (int z : free_v) {
                if (!in_sol[z] && cnt[z] == 0) {
                    in_sol[z] = 1;
                    for (int q : ADJ[z]) ++cnt[q];
                    delta += wt[z];
                    did.push_back(z);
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
                        std::cout << "  *** [T" << tid << "] NEW RECORD M=" << best_val
                                  << " |S|=" << best_sol.size() << " step=" << steps << " cnt=[";
                        for (int c = 0; c < K; ++c) std::cout << (c?",":"") << F[c].name << ":" << ccnt[c];
                        std::cout << "] ***" << std::endl;
                        std::ofstream out(out_path);
                        out << "# d=8 M=" << best_val << " from hk_c73_seed (hk_fibers_15)\n";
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
            } else {
                for (int z : did) { in_sol[z] = 0; for (int q : ADJ[z]) --cnt[q]; }
                in_sol[v] = 0; for (int z : ADJ[v]) --cnt[z];
                for (int u : ejected) { in_sol[u] = 1; for (int z : ADJ[u]) ++cnt[z]; }
            }

            // Periodically snap back to global best if drifted far
            if ((steps % 100000) == 0 && cur_val < best_val - 400 && tid < 6) {
                std::lock_guard<std::mutex> lk(mtx);
                std::fill(in_sol.begin(), in_sol.end(), 0);
                std::fill(cnt.begin(), cnt.end(), 0);
                cur_val = 0;
                for (int x : best_sol) {
                    in_sol[x] = 1; cur_val += wt[x];
                    for (int u : ADJ[x]) ++cnt[u];
                }
            }
        }
    };

    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) ths.emplace_back(worker, t);
    for (auto& th : ths) th.join();
    std::cout << "FINAL hk_c73_seed: best_M=" << best_val << " |S|=" << best_sol.size() << std::endl;
    return 0;
}
