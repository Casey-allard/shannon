#include <iostream>
#include <vector>
#include <array>
#include <cstdint>
#include <algorithm>
#include <random>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <map>

// Fast Z_2-quotient SA targeting exact m = [9,9,24,9,24] on C_7^3 x C_5!
// Maximize sum_i penalty-free weight or minimize conflict + |m - target|_1!
static inline bool c7_cl(int a, int b) { int d = (a - b + 7) % 7; return d == 0 || d == 1 || d == 6; }
static inline bool c5_cl(int a, int b) { int d = (a - b + 5) % 5; return d == 0 || d == 1 || d == 4; }

struct Pt { int a, b, c, w; };
static inline bool adj_pt(Pt p, Pt q) {
    return c7_cl(p.a, q.a) && c7_cl(p.b, q.b) && c7_cl(p.c, q.c) && c5_cl(p.w, q.w);
}

int main(int argc, char** argv) {
    int sa = atoi(argv[1]), sb = atoi(argv[2]), sc = atoi(argv[3]), sw = atoi(argv[4]);
    int secs = (argc > 5) ? atoi(argv[5]) : 10;
    auto sig = [&](Pt p) -> Pt {
        int a = p.a, b = p.b;
        if (sw) std::swap(a, b);
        return { sa > 0 ? a : (7 - a) % 7, sb > 0 ? b : (7 - b) % 7, sc > 0 ? p.c : (7 - p.c) % 7, (6 - p.w) % 5 };
    };
    auto id = [&](Pt p) { return ((p.a*7 + p.b)*7 + p.c)*5 + p.w; };
    std::vector<int> seen(1715, 0);
    std::vector<std::vector<Pt>> orbs;
    for (int a=0;a<7;++a) for (int b=0;b<7;++b) for (int c=0;c<7;++c) for (int w=0;w<5;++w) {
        Pt p{a,b,c,w};
        if (seen[id(p)]) continue;
        Pt q = sig(p);
        seen[id(p)] = seen[id(q)] = 1;
        if (id(p) == id(q)) orbs.push_back({p});
        else if (!adj_pt(p, q)) orbs.push_back({p, q});
    }
    int n = (int)orbs.size();
    std::vector<std::vector<int>> adj(n);
    std::vector<std::array<int,5>> mw(n);
    std::vector<int> sz(n);
    for (int i = 0; i < n; ++i) {
        sz[i] = (int)orbs[i].size();
        mw[i] = {0,0,0,0,0};
        for (auto p : orbs[i]) mw[i][p.w]++;
        for (int j = i+1; j < n; ++j) {
            bool e = false;
            for (auto p : orbs[i]) for (auto q : orbs[j]) if (adj_pt(p, q)) { e = true; break; }
            if (e) { adj[i].push_back(j); adj[j].push_back(i); }
        }
    }
    const int tgt[5] = {9, 9, 24, 9, 24};
    std::mt19937_64 rng(123456789ULL + sa*3 + sb*7 + sc*11 + sw*19);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> Ri(0, n-1);

    auto t0 = std::chrono::steady_clock::now();
    int best_err = 1000000;
    int best_m[5] = {0};
    std::vector<int> best_x(n, 0);
    int restarts = 0;
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < secs) {
        restarts++;
        std::vector<int> x(n, 0), conf(n, 0);
        int cur_m[5] = {0,0,0,0,0};
        int tot_conf = 0;
        auto cur_err = [&]() {
            int e = 0;
            for (int w=0;w<5;++w) e += std::abs(cur_m[w] - tgt[w]);
            return e;
        };
        int steps = 150000;
        for (int st = 0; st < steps; ++st) {
            double frac = (double)st / steps;
            double T = 1.5 * std::pow(0.05, frac);
            double w_conf = 2.0 + 18.0 * frac;
            int i = Ri(rng);
            int d = x[i] ? -1 : 1;
            int old_e = cur_err();
            int old_c = tot_conf;
            int new_c = tot_conf + (d > 0 ? conf[i] : -conf[i]);
            int new_e = 0;
            for (int w=0;w<5;++w) new_e += std::abs(cur_m[w] + d*mw[i][w] - tgt[w]);
            double delta = (new_e - old_e) + w_conf * (new_c - old_c);
            if (delta <= 0 || U(rng) < std::exp(-delta / T)) {
                x[i] ^= 1;
                for (int w=0;w<5;++w) cur_m[w] += d*mw[i][w];
                tot_conf = new_c;
                for (int j : adj[i]) conf[j] += d;
                if (tot_conf == 0 && new_e < best_err) {
                    best_err = new_e;
                    for (int w=0;w<5;++w) best_m[w] = cur_m[w];
                    best_x = x;
                    if (best_err == 0) {
                        std::cout << "FOUND [9,9,24,9,24]!! verts: ";
                        for (int k=0;k<n;++k) if (best_x[k]) for (auto p : orbs[k]) std::cout << id(p) << ",";
                        std::cout << "\n";
                        return 0;
                    }
                }
            }
        }
    }
    std::cout << "c5 (" << sa << "," << sb << "," << sc << ") sw=" << sw << " n=" << n
              << " restarts=" << restarts << " best_l1_err=" << best_err
              << " best_m=[" << best_m[0] << "," << best_m[1] << "," << best_m[2] << "," << best_m[3] << "," << best_m[4] << "]\n";
    return 0;
}
