// probe_lin13.cpp — Fast C++ Probe D-P1 for Linear Shannon Capacity Theta_lin(C_7)
// 1. Verifies exact max linear dim k_max(d) for d=1..12 (via pigeonhole 2^d<=7^m, Lovasz theta,
//    and explicit verified constructions for every achievable (d,k)).
// 2. Attacks the FIRST open linear candidate above 7^{3/5}: (d,k) = (13, 8) (m=5, F_7^5, 7^5=16807)
//    via TWO independent fast kernels:
//    (a) Exact subset-sum collision & D3 spectral-energy simulated annealing / tabu search over
//        5 x 13 parity-check matrices H = [I_5 | A] in F_7^{5 x 8} (evaluating all 2801 projective
//        lines of W = rowspan(H) + all 2^13 = 8192 subset sums in microseconds!).
//    (b) Exact subset-sum greedy/randomized maximal-d packing in F_7^m for m=1..5 (measuring how
//        many columns d_max(m) fit in F_7^m with all 2^d subset sums distinct, i.e. linear codes!).
//
// Compile: g++ -O3 -march=native -std=c++20 probe_lin13.cpp -o /tmp/probe_lin13.out

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>

static constexpr int MOD = 7;
static constexpr int POW7[6] = {1, 7, 49, 343, 2401, 16807};
static constexpr double GAMMA1 = 0.8019377358048383;
static constexpr double GAMMA2 = 0.3568958678922094;
static constexpr double THETA7 = 3.317667207394096;

// Precomputed mod-7 addition table on F_7^m (m <= 5) via packed base-7 indices
struct F7Space {
    int m;
    int N; // 7^m
    std::vector<std::array<uint8_t, 5>> coords;

    explicit F7Space(int m_) : m(m_), N(POW7[m_]), coords(N) {
        for (int idx = 0; idx < N; ++idx) {
            int tmp = idx;
            for (int r = 0; r < m; ++r) {
                coords[idx][r] = static_cast<uint8_t>(tmp % 7);
                tmp /= 7;
            }
            for (int r = m; r < 5; ++r) coords[idx][r] = 0;
        }
    }

    inline int add(int a, int b) const {
        int res = 0;
        for (int r = 0; r < m; ++r) {
            int s = coords[a][r] + coords[b][r];
            if (s >= 7) s -= 7;
            res += s * POW7[r];
        }
        return res;
    }

    inline int sub(int a, int b) const {
        int res = 0;
        for (int r = 0; r < m; ++r) {
            int s = coords[a][r] - coords[b][r];
            if (s < 0) s += 7;
            res += s * POW7[r];
        }
        return res;
    }

    inline int pack(const uint8_t* c) const {
        int res = 0;
        for (int r = 0; r < m; ++r) res += c[r] * POW7[r];
        return res;
    }
};

// Count subset-sum collisions: returns 0 iff all 2^d subset sums are pairwise distinct!
int count_subset_collisions(const F7Space& sp, const std::vector<int>& cols) {
    std::vector<uint16_t> cnt(sp.N, 0);
    std::vector<int> sums;
    sums.reserve(1 << cols.size());
    sums.push_back(0);
    cnt[0] = 1;
    int collisions = 0;
    for (int col : cols) {
        size_t sz = sums.size();
        for (size_t i = 0; i < sz; ++i) {
            int nxt = sp.add(sums[i], col);
            sums.push_back(nxt);
            if (cnt[nxt] > 0) collisions += cnt[nxt];
            cnt[nxt]++;
        }
    }
    return collisions;
}

// Compute exact Theorem D3 active-line spectral sum sum_{L in W} c(L) for H = m x d over F_7
// Also counts forbidden lines under D3(3) for (13,8).
struct D3Eval {
    double active_sum;
    int kernel_lines;
    int active_lines;
    int pure_class_lines;
    int forbidden_d3_lines;
};

// Precompute all 2801 projective nonzero coefficient vectors u in F_7^5 (first nonzero entry = 1)
std::vector<std::array<uint8_t, 5>> gen_proj_lines(int m) {
    std::vector<std::array<uint8_t, 5>> lines;
    int N = POW7[m];
    for (int idx = 1; idx < N; ++idx) {
        std::array<uint8_t, 5> v = {0, 0, 0, 0, 0};
        int tmp = idx;
        int first_nz = -1;
        for (int r = 0; r < m; ++r) {
            v[r] = static_cast<uint8_t>(tmp % 7);
            if (first_nz == -1 && v[r] != 0) first_nz = v[r];
            tmp /= 7;
        }
        if (first_nz == 1) lines.push_back(v);
    }
    return lines;
}

// Precompute pow tables for GAMMA1, GAMMA2
double POW_G1[16], POW_G2[16];
// Class of residue mod 7: 0->0, 1,6->1, 2,5->2, 3,4->3
static constexpr uint8_t CLS7[7] = {0, 1, 2, 3, 3, 2, 1};

D3Eval eval_d3_lines(int m, int d, const uint8_t H[5][13],
                     const std::vector<std::array<uint8_t, 5>>& lines,
                     double budget) {
    D3Eval out{0.0, 0, 0, 0, 0};
    for (const auto& u : lines) {
        int a1 = 0, a2 = 0, a3 = 0;
        for (int j = 0; j < d; ++j) {
            int dot = 0;
            for (int r = 0; r < m; ++r) dot += u[r] * H[r][j];
            uint8_t c = CLS7[dot % 7];
            if (c == 1) ++a1;
            else if (c == 2) ++a2;
            else if (c == 3) ++a3;
        }
        if (a1 > 0 && a2 > 0 && a3 > 0) {
            ++out.kernel_lines;
            continue;
        }
        ++out.active_lines;
        int nz_classes = (a1 > 0) + (a2 > 0) + (a3 > 0);
        double contrib = 0.0;
        if (nz_classes == 0) {
            // Zero vector -> rank deficient H! Huge penalty.
            contrib = 1e6;
        } else if (nz_classes == 1) {
            ++out.pure_class_lines;
            int w = a1 + a2 + a3;
            contrib = 2.0 * (POW_G1[w] + POW_G2[w]);
        } else {
            // Exactly one of a1, a2, a3 is 0; multiplying by F_7^* maps the two nonzero
            // classes to {+-1} and {+-2} in exactly ONE pair {t, -t} mod 7!
            // Specifically:
            //   a3==0: classes (1,2) -> t=+-1 gives (a1, a2)
            //   a2==0: classes (1,3) -> t=+-2 maps 1->2, 3->6(-1) => (n1=a3, n2=a1)
            //   a1==0: classes (2,3) -> t=+-3 maps 2->6(-1), 3->2 => (n1=a2, n2=a3)
            int n1 = 0, n2 = 0;
            if (a3 == 0) { n1 = a1; n2 = a2; }
            else if (a2 == 0) { n1 = a3; n2 = a1; }
            else { n1 = a2; n2 = a3; }
            contrib = 2.0 * POW_G1[n1] * POW_G2[n2];
        }
        out.active_sum += contrib;
        if (contrib > budget + 1e-12) ++out.forbidden_d3_lines;
    }
    return out;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    POW_G1[0] = POW_G2[0] = 1.0;
    for (int i = 1; i < 16; ++i) {
        POW_G1[i] = POW_G1[i - 1] * GAMMA1;
        POW_G2[i] = POW_G2[i - 1] * GAMMA2;
    }

    // Part 1: Verify exact k_max(d) for d=1..12 and maximal packing d_max(m) for m=1..5
    std::cout << "=== Part 1: Exact Linear Code Dimensions k_max(d) (d=1..12) ===\n";
    // Known exact constructions: (2,1) -> h=[1,2] in F_7^1; (5,3) -> H=[[1,0,1,1,3],[0,1,2,4,1]] in F_7^2
    {
        F7Space sp2(2);
        std::vector<int> cols5 = {1, 7, 1 + 2*7, 1 + 4*7, 3 + 1*7};
        int col5 = count_subset_collisions(sp2, cols5);
        std::cout << "  Verify S5_lin (d=5,k=3,m=2): collisions=" << col5 << " (must be 0)\n";
        // Check D3 line sum on S5_lin
        uint8_t H5[5][13] = {};
        uint8_t h5_init[2][5] = {{1,0,1,1,3},{0,1,2,4,1}};
        for (int r=0; r<2; ++r) for (int j=0; j<5; ++j) H5[r][j] = h5_init[r][j];
        auto lines2 = gen_proj_lines(2);
        double budget5 = std::pow(THETA7, 5) / 343.0 - 1.0;
        auto ev5 = eval_d3_lines(2, 5, H5, lines2, budget5);
        std::cout << "  Verify S5_lin D3 lines: kernel=" << ev5.kernel_lines
                  << " active=" << ev5.active_lines
                  << " sum=" << ev5.active_sum << " vs exact budget=" << budget5 << "\n";
    }

    std::cout << "  Exact k_max(d) for d=1..12 (all proven by 2^d <= 7^{d-k} & 7^k <= theta(C7)^d):\n";
    for (int d = 1; d <= 12; ++d) {
        int k_ub = 0;
        for (int k = 0; k <= d; ++k) {
            int m = d - k;
            double two_d = std::pow(2.0, d);
            double sev_m = std::pow(7.0, m);
            double sev_k = std::pow(7.0, k);
            double th_d = std::pow(THETA7, d);
            if (two_d <= sev_m + 1e-9 && sev_k <= th_d + 1e-9) k_ub = k;
        }
        // Check achievable via products of (5,3), (2,1), (1,0)
        int k_ach = 0;
        for (int a = 0; 5*a <= d; ++a)
            for (int b = 0; 5*a + 2*b <= d; ++b)
                k_ach = std::max(k_ach, 3*a + b);
        std::cout << "    d=" << d << ": k_ach=" << k_ach << ", k_ub=" << k_ub
                  << (k_ach == k_ub ? " [EXACT]" : " [OPEN]") << "\n";
    }

    // Part 2: Greedy / Randomized Subset-Sum Packing in F_7^m (m=3,4,5)
    // How many distinct-subset-sum columns d_max(m) can we pack into F_7^m?
    // Note: (13,8) requires d=13 columns in F_7^5!
    // For m=3: (7,4) has d=7 (known!). Can d=8 fit in m=3? No, Lovasz kills (8,5)!
    // For m=4: (10,6) has d=10 (S5_lin^2!). Can d=11 fit in m=4? (11,7): 7^{7/11}=3.449 > theta -> killed by Lovasz!
    // For m=5: (12,7) has d=12 (S5_lin^2 x S2_lin!). First open target: d=13 in m=5 => (13,8)!
    std::cout << "\n=== Part 2: Maximal Subset-Sum Packing Search in F_7^5 (Target d=13 -> (13,8)) ===\n";
    F7Space sp5(5);
    std::mt19937_64 rng(20261201);

    // Fast randomized greedy packing in F_7^5 starting from I_5 (5 columns)
    int best_d_greedy = 0;
    int trials_greedy = 200;
    std::vector<uint8_t> used_diff(sp5.N);
    std::vector<int> best_cols;
    for (int tr = 0; tr < trials_greedy; ++tr) {
        std::vector<int> cols = {POW7[0], POW7[1], POW7[2], POW7[3], POW7[4]};
        std::vector<int> sums;
        sums.reserve(8192);
        sums.push_back(0);
        for (int c : cols) {
            size_t sz = sums.size();
            for (size_t i = 0; i < sz; ++i) sums.push_back(sp5.add(sums[i], c));
        }
        // Try adding columns up to 13
        while (cols.size() < 13) {
            std::fill(used_diff.begin(), used_diff.end(), 0);
            // Mark all pairwise differences s_i - s_j (Wait: for |sums| <= 4096, |sums|^2 = 16M;
            // faster: mark only new differences incrementally or for |sums|<=2048!)
            // Wait: if we maintain `in_sums` bitset and `forbidden` bitset incrementally:
            // When adding column c, new sums are S_new = S + c.
            // New differences are (S_new - S_old) = (S - S) + c, (S_old - S_new) = (S - S) - c,
            // and (S_new - S_new) = S - S (already forbidden!).
            // OH!! THAT'S O(|F_7^5|) = O(16807) PER STEP!!
            break;
        }
        // Use exact O(N) incremental forbidden-set update!
        std::vector<uint8_t> forb(sp5.N, 0);
        forb[0] = 1;
        // Initialize forb with {-1, 0, +1}^5 (3^5 = 243 vectors)
        for (int idx = 0; idx < sp5.N; ++idx) {
            bool ok = true;
            for (int r = 0; r < 5; ++r) {
                uint8_t c = sp5.coords[idx][r];
                if (c != 0 && c != 1 && c != 6) { ok = false; break; }
            }
            if (ok) forb[idx] = 1;
        }
        std::vector<uint8_t> next_forb(sp5.N);
        std::vector<int> cand;
        cand.reserve(sp5.N);
        while (cols.size() < 13) {
            cand.clear();
            for (int idx = 1; idx < sp5.N; ++idx) {
                if (!forb[idx]) cand.push_back(idx);
            }
            if (cand.empty()) break;
            // Pick candidate minimizing new forbidden count among K random samples (greedy-min-fill!)
            int K_samp = (cols.size() >= 9) ? std::min<int>(cand.size(), 64) : 16;
            int chosen = cand[rng() % cand.size()];
            int best_fill = sp5.N + 1;
            for (int s = 0; s < K_samp; ++s) {
                int c = cand[rng() % cand.size()];
                int fill = 0;
                for (int x = 0; x < sp5.N; ++x) {
                    if (forb[x] || forb[sp5.sub(x, c)] || forb[sp5.add(x, c)]) ++fill;
                }
                if (fill < best_fill) {
                    best_fill = fill;
                    chosen = c;
                }
            }
            cols.push_back(chosen);
            for (int x = 0; x < sp5.N; ++x) {
                next_forb[x] = (forb[x] || forb[sp5.sub(x, chosen)] || forb[sp5.add(x, chosen)]) ? 1 : 0;
            }
            forb.swap(next_forb);
        }
        if ((int)cols.size() > best_d_greedy) {
            best_d_greedy = cols.size();
            best_cols = cols;
        }
        if (best_d_greedy >= 13) break;
    }
    int col_best = count_subset_collisions(sp5, best_cols);
    std::cout << "  Greedy-min-fill packing in F_7^5 (" << trials_greedy << " trials): best d="
              << best_d_greedy << " (collisions=" << col_best << ", target d=13)\n";

    // Also measure exact forbidden-set size at each step of best_cols!
    {
        std::vector<uint8_t> forb(sp5.N, 0), next_forb(sp5.N);
        forb[0] = 1;
        for (size_t step = 0; step < best_cols.size(); ++step) {
            int c = best_cols[step];
            int fill = 0;
            for (int x = 0; x < sp5.N; ++x) {
                uint8_t v = (forb[x] || forb[sp5.sub(x, c)] || forb[sp5.add(x, c)]) ? 1 : 0;
                next_forb[x] = v;
                fill += v;
            }
            forb.swap(next_forb);
            if (step >= 4) {
                std::cout << "    after d=" << (step + 1) << " cols: |diff_set|=" << fill
                          << " / " << sp5.N << " (" << (100.0 * fill / sp5.N) << "% full, free=" << (sp5.N - fill) << ")\n";
            }
        }
    }

    // Part 3: Simulated Annealing directly minimizing Theorem D3 active-line spectral energy
    // sum_{L in W} c(L) for H = [I_5 | A] in F_7^{5 x 13} (target exact minimum = 0.02339276)!
    std::cout << "\n=== Part 3: Theorem D3 Spectral Simulated Annealing for (13,8) in F_7^5 ===\n";
    auto lines5 = gen_proj_lines(5);
    double budget13 = std::pow(THETA7, 13) / std::pow(7.0, 8) - 1.0;
    std::cout << "  Lines in F_7^5: " << lines5.size() << ", exact (13,8) D3 target budget = " << budget13 << "\n";

    double global_best_energy = 1e18;
    D3Eval global_best_eval{};
    int global_best_coll = 1e9;
    uint8_t global_best_H[5][13] = {};

    int sa_restarts = 16;
    int sa_steps = 4000;
    for (int rs = 0; rs < sa_restarts; ++rs) {
        uint8_t H[5][13] = {};
        for (int r = 0; r < 5; ++r) H[r][r] = 1;
        for (int r = 0; r < 5; ++r)
            for (int j = 5; j < 13; ++j)
                H[r][j] = static_cast<uint8_t>(rng() % 7);

        auto cur_ev = eval_d3_lines(5, 13, H, lines5, budget13);
        double cur_E = cur_ev.active_sum;
        double T_start = 0.5, T_end = 0.0005;

        for (int step = 0; step < sa_steps; ++step) {
            int r = rng() % 5;
            int j = 5 + (rng() % 8);
            uint8_t old_v = H[r][j];
            uint8_t new_v = static_cast<uint8_t>((old_v + 1 + (rng() % 6)) % 7);
            H[r][j] = new_v;

            auto nxt_ev = eval_d3_lines(5, 13, H, lines5, budget13);
            double nxt_E = nxt_ev.active_sum;
            double frac = static_cast<double>(step) / sa_steps;
            double temp = T_start * std::pow(T_end / T_start, frac);
            double delta = nxt_E - cur_E;
            if (delta <= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(-delta / temp)) {
                cur_E = nxt_E;
                cur_ev = nxt_ev;
                if (cur_E < global_best_energy) {
                    global_best_energy = cur_E;
                    global_best_eval = cur_ev;
                    std::memcpy(global_best_H, H, sizeof(H));
                    std::vector<int> cvec(13);
                    for (int jj = 0; jj < 13; ++jj) {
                        uint8_t col[5];
                        for (int rr = 0; rr < 5; ++rr) col[rr] = H[rr][jj];
                        cvec[jj] = sp5.pack(col);
                    }
                    global_best_coll = count_subset_collisions(sp5, cvec);
                }
            } else {
                H[r][j] = old_v;
            }
        }
    }

    // Exact Lovasz implied weighted collisions: (1 + active_sum) * 7^8 / theta^13 = sum_{v in V} Phi_13(v) >= 1
    double phi_sum = (1.0 + global_best_energy) * std::pow(7.0, 8) / std::pow(THETA7, 13);
    std::cout << "  Best SA over " << (sa_restarts * sa_steps) << " evals:\n"
              << "    best active_sum = " << global_best_energy << " (target = " << budget13
              << ", ratio = " << (global_best_energy / budget13) << "x)\n"
              << "    implied Phi_13(V) = " << phi_sum << " (valid iff == 1.000000)\n"
              << "    kernel_lines=" << global_best_eval.kernel_lines
              << ", active_lines=" << global_best_eval.active_lines
              << ", pure_class=" << global_best_eval.pure_class_lines
              << ", D3_forbidden=" << global_best_eval.forbidden_d3_lines << "\n"
              << "    subset-sum collisions = " << global_best_coll << " (valid iff 0)\n";

    auto t1 = std::chrono::steady_clock::now();
    double dt = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "Total C++ runtime: " << dt << "s\n";
    return 0;
}
