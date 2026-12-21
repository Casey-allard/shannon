// z75_pair_opt.cpp — Given fixed (F_2 = F3_8, F_3 = F2_359, F_4 = F4_8) and catalyst cnt=[16,11,12,17,16],
// optimize (F_0, F_1) in Z_7^5 maximizing 16*|F_0| + 11*|F_1|!
// Fixed contribution: 17*359 + 12*8 + 16*8 = 6327. Target >= 5817 -> M >= 12,144 (up to 12,159+!).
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

static constexpr int N5 = 16807;
static constexpr int POW5[5] = {2401, 343, 49, 7, 1};
static std::vector<std::array<int, 243>> NB;

static void init5() {
    NB.resize(N5);
    for (int idx = 0; idx < N5; ++idx) {
        int c[5]; int t = idx;
        for (int j = 4; j >= 0; --j) { c[j] = t % 7; t /= 7; }
        int opts[5][3];
        for (int j = 0; j < 5; ++j) {
            opts[j][0] = ((c[j] + 6) % 7) * POW5[j];
            opts[j][1] = c[j] * POW5[j];
            opts[j][2] = ((c[j] + 1) % 7) * POW5[j];
        }
        int k = 0;
        for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
        for (int e = 0; e < 3; ++e)
        for (int f = 0; f < 3; ++f) {
            int base = opts[0][a] + opts[1][b] + opts[2][e] + opts[3][f];
            NB[idx][k++] = base + opts[4][0];
            NB[idx][k++] = base + opts[4][1];
            NB[idx][k++] = base + opts[4][2];
        }
    }
}

static int enc5(const std::array<int, 5>& c) {
    int x = 0; for (int j = 0; j < 5; ++j) x = x * 7 + c[j]; return x;
}

int main(int argc, char** argv) {
    init5();
    std::string init_path = argv[1];
    std::string out_path = argv[2];
    int seconds = (argc >= 4) ? std::stoi(argv[3]) : 35;

    std::array<std::vector<int>, 5> fixed_F;
    std::ifstream in(init_path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int c; std::array<int, 5> a;
        if (iss >> c >> a[0] >> a[1] >> a[2] >> a[3] >> a[4]) fixed_F[c].push_back(enc5(a));
    }
    // In init_tuple_12143.txt: 0=F0(26), 1=F1(341), 2=F4(8), 3=F2(359), 4=F3(8).
    // Note: in our target catalyst [16,11,12,17,16], we fix:
    //   pos 2 -> F3(8) (init 4), pos 3 -> F2(359) (init 3), pos 4 -> F4(8) (init 2)
    // Optimize pos 0 (avail_0 = free of F4) and pos 1 (avail_1 = free of F3) with weights (16, 11)!
    std::array<uint8_t, N5> ban0{}, ban1{};
    for (int v : fixed_F[2]) for (int u : NB[v]) ban0[u] = 1; // F4 blocks F0
    for (int v : fixed_F[4]) for (int u : NB[v]) ban1[u] = 1; // F3 blocks F1

    // Notice F0 U F1 is an independent set of Z_7^5!
    // Each vertex v in Z_7^5 can be:
    //   - in F0 (weight 16, only if !ban0[v])
    //   - in F1 (weight 11, only if !ban1[v])
    //   - in NEITHER (weight 0)
    // SO IT IS JUST A *SINGLE* WEIGHTED INDEPENDENT SET IN Z_7^5 WHERE:
    //   best_w[v] = max( !ban0[v]?16:0, !ban1[v]?11:0 )!!
    // WAIT!! CHECK THAT!!
    // If v is in Z_7^5:
    //   - if !ban0[v]: ALWAYS put v in F0 (16 > 11)!
    //   - if ban0[v] && !ban1[v]: put v in F1 (weight 11)!
    //   - if ban0[v] && ban1[v]: cannot use v (weight 0)!
    std::array<int, N5> wt{};
    int n16 = 0, n11 = 0, n0 = 0;
    for (int v = 0; v < N5; ++v) {
        if (!ban0[v]) { wt[v] = 16; ++n16; }
        else if (!ban1[v]) { wt[v] = 11; ++n11; }
        else { wt[v] = 0; ++n0; }
    }
    std::cout << "Z_7^5 MWIS setup for [16,11,12,17,16]: w16=" << n16 << " w11=" << n11
              << " banned=" << n0 << " (target >= 5817 -> M >= 12144; 5832 -> M=12159!)" << std::endl;

    // Also compute exact score of init F1(341)+F0(26) (just flipped order!):
    std::mutex mtx;
    int best_val = 0;
    std::vector<int> best_sol;
    std::vector<int> usable;
    for (int v = 0; v < N5; ++v) if (wt[v] > 0) usable.push_back(v);

    auto worker = [&](int tid) {
        std::mt19937_64 rng(0x55AA112233445566ULL ^ (tid + 1) * 0xBF58476D1CE4E5B9ULL);
        auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(seconds);
        std::array<uint8_t, N5> inS{};
        std::array<int16_t, N5> cov{};
        std::vector<int> order = usable;
        std::vector<int> ejected, free_v, did;
        ejected.reserve(32); free_v.reserve(256); did.reserve(64);

        while (std::chrono::steady_clock::now() < deadline) {
            inS.fill(0);
            cov.fill(0);
            int cur_val = 0;

            if (tid == 0) {
                // First seed from F2(359) (which IS 100% compatible with F4!)
                for (int v : fixed_F[3]) {
                    if (wt[v] > 0 && cov[v] == 0) {
                        inS[v] = 1; cur_val += wt[v];
                        for (int u : NB[v]) ++cov[u];
                    }
                }
            } else {
                std::shuffle(order.begin(), order.end(), rng);
                for (int v : order) {
                    if (cov[v] == 0) {
                        inS[v] = 1; cur_val += wt[v];
                        for (int u : NB[v]) ++cov[u];
                    }
                }
            }

            double T0 = (tid % 2 == 0) ? 25.0 : 8.0;
            double T1 = 0.2;
            int steps = 600000;
            for (int st = 0; st < steps; ++st) {
                if ((st & 8191) == 0 && std::chrono::steady_clock::now() >= deadline) break;
                double T = T0 * std::pow(T1 / T0, (double)st / steps);
                int v = usable[rng() % usable.size()];
                if (inS[v] || cov[v] > 4) continue;

                ejected.clear();
                int delta = wt[v];
                for (int u : NB[v]) if (inS[u]) { ejected.push_back(u); delta -= wt[u]; }
                if (delta < -48) continue;

                for (int u : ejected) { inS[u] = 0; for (int z : NB[u]) --cov[z]; }
                inS[v] = 1; for (int z : NB[v]) ++cov[z];

                free_v.clear();
                for (int u : ejected) for (int z : NB[u]) if (wt[z] > 0 && !inS[z] && cov[z] == 0) free_v.push_back(z);
                if (free_v.size() > 1) {
                    std::sort(free_v.begin(), free_v.end(), [&](int a, int b) { return wt[a] > wt[b]; });
                }
                did.clear();
                for (int z : free_v) {
                    if (!inS[z] && cov[z] == 0) {
                        inS[z] = 1; for (int q : NB[z]) ++cov[q];
                        delta += wt[z]; did.push_back(z);
                    }
                }
                if (delta >= 0 || std::exp((double)delta / T) > (double)(rng() & 0xFFFFF) / 1048576.0) {
                    cur_val += delta;
                    if (cur_val > best_val) {
                        std::lock_guard<std::mutex> lk(mtx);
                        if (cur_val > best_val) {
                            best_val = cur_val;
                            best_sol.clear();
                            int c16 = 0, c11 = 0;
                            for (int i = 0; i < N5; ++i) if (inS[i]) {
                                best_sol.push_back(i);
                                if (wt[i] == 16) ++c16; else ++c11;
                            }
                            std::cout << "  [T" << tid << "] NEW BEST pair=" << best_val
                                      << " (M=" << (6327 + best_val) << ") |F0|=" << c16 << " |F1|=" << c11
                                      << " |F0+F1|=" << (c16 + c11) << std::endl;
                            if (6327 + best_val >= 12144) {
                                std::ofstream out(out_path);
                                out << "# pair=" << best_val << " M=" << (6327 + best_val) << "\n";
                                for (int i : best_sol) {
                                    int c = (wt[i] == 16) ? 0 : 1;
                                    int t = i; int a[5];
                                    for (int j = 4; j >= 0; --j) { a[j] = t % 7; t /= 7; }
                                    out << c << " " << a[0] << " " << a[1] << " " << a[2] << " " << a[3] << " " << a[4] << "\n";
                                }
                            }
                        }
                    }
                } else {
                    for (int z : did) { inS[z] = 0; for (int q : NB[z]) --cov[q]; }
                    inS[v] = 0; for (int z : NB[v]) --cov[z];
                    for (int u : ejected) { inS[u] = 1; for (int z : NB[u]) ++cov[z]; }
                }
            }
        }
    };

    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) ths.emplace_back(worker, t);
    for (auto& th : ths) th.join();
    std::cout << "FINAL z75_pair_opt: best_pair=" << best_val << " -> M=" << (6327 + best_val) << std::endl;
    return 0;
}
