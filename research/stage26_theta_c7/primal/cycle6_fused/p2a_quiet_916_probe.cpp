/*
 * Stage 26 Fused Cycle 6 — Probe P2a:
 * Exact Integer Quiet-Packing Primal Probe at a = 9/16 (Q(9/16) = min(Theta(C_7), 56/17))
 * AND Quiet-to-Unconstrained Homotopy Regularizer Test across d = 3, 4, 5, 6.
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840750759 < Theta(C_7) <= 3.317667207395 upward directly via a quiet
 *  (a=9/16) or quiet-homotopy-annealed independent set in C_7^{box d} clearing
 *  d=5: >=368 or d=6: >=1198, escaping glass jamming via smooth pointwise observer
 *  load regularization — OR quantifies the exact finite-d quiet shortfall curve."
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <omp.h>
#include <random>
#include <vector>

struct C7Grid {
    int d;
    int N;      // 7^d
    int n3d;    // 3^d
    std::vector<int> nbs;      // N * n3d
    std::vector<uint8_t> ham;  // n3d Hamming distances (0..d)
};

static C7Grid build_grid(int d) {
    C7Grid g;
    g.d = d;
    g.N = 1; for (int j = 0; j < d; ++j) g.N *= 7;
    g.n3d = 1; for (int j = 0; j < d; ++j) g.n3d *= 3;

    std::vector<std::array<int8_t, 6>> offs(g.n3d);
    g.ham.resize(g.n3d);
    for (int m = 0; m < g.n3d; ++m) {
        int t = m, h = 0;
        for (int j = d - 1; j >= 0; --j) {
            int o = (t % 3) - 1;
            offs[m][j] = (int8_t)o;
            if (o != 0) h++;
            t /= 3;
        }
        g.ham[m] = (uint8_t)h;
    }

    g.nbs.resize((size_t)g.N * g.n3d);
    for (int v = 0; v < g.N; ++v) {
        int vc[6], t = v;
        for (int j = d - 1; j >= 0; --j) { vc[j] = t % 7; t /= 7; }
        int* dst = &g.nbs[(size_t)v * g.n3d];
        for (int m = 0; m < g.n3d; ++m) {
            int u = 0;
            for (int j = 0; j < d; ++j) {
                int c = vc[j] + offs[m][j];
                if (c < 0) c += 7; else if (c >= 7) c -= 7;
                u = u * 7 + c;
            }
            dst[m] = u;
        }
    }
    return g;
}

struct QuietResult {
    int best_sz;
    int64_t max_off_load;
    std::vector<int> witness;
};

// Exact integer quiet packing for rational weight a = num / den (e.g., 9/16 or 5549581/10000000 scaled).
// Uses exact int64 observer loads: W(h) = round(CAP * a^h) (exact integer for a = 9/16 with CAP = 16^d!).
static QuietResult run_quiet_ils_trial(
    const C7Grid& G, const int64_t W_tab[7], int64_t CAP,
    int ils_rounds, int plat_steps, uint64_t seed
) {
    const int N = G.N;
    const int n3d = G.n3d;
    std::mt19937_64 rng(seed);

    std::vector<uint8_t> act(N, 0);
    std::vector<int64_t> load(N, 0);
    std::vector<int> alist;
    std::vector<int> pos(N, -1);
    alist.reserve(1500);

    auto can_add = [&](int x) -> bool {
        if (act[x]) return false;
        const int* nb = &G.nbs[(size_t)x * n3d];
        for (int m = 0; m < n3d; ++m) {
            if (load[nb[m]] + W_tab[G.ham[m]] > CAP) return false;
        }
        return true;
    };

    auto add = [&](int x) {
        act[x] = 1;
        pos[x] = (int)alist.size();
        alist.push_back(x);
        const int* nb = &G.nbs[(size_t)x * n3d];
        for (int m = 0; m < n3d; ++m) load[nb[m]] += W_tab[G.ham[m]];
    };

    auto rem = [&](int x) {
        act[x] = 0;
        int p = pos[x];
        int last = alist.back();
        alist[p] = last;
        pos[last] = p;
        alist.pop_back();
        pos[x] = -1;
        const int* nb = &G.nbs[(size_t)x * n3d];
        for (int m = 0; m < n3d; ++m) load[nb[m]] -= W_tab[G.ham[m]];
    };

    std::vector<int> v_ord(N);
    std::iota(v_ord.begin(), v_ord.end(), 0);
    auto greedy_fill = [&]() {
        std::shuffle(v_ord.begin(), v_ord.end(), rng);
        for (int x : v_ord) {
            if (!act[x] && load[x] == 0 && can_add(x)) add(x);
        }
    };

    // Fast 1-for-2 swap: remove x, test all candidates in 2-hop ball (or N[x] + random subset of 2-hop)
    std::vector<int> cands;
    cands.reserve(2048);

    auto swap_1_2 = [&](int max_passes) {
        for (int pass = 0; pass < max_passes; ++pass) {
            bool imp = false;
            int na = (int)alist.size();
            std::vector<int> idx_ord(na);
            std::iota(idx_ord.begin(), idx_ord.end(), 0);
            std::shuffle(idx_ord.begin(), idx_ord.end(), rng);

            for (int k = 0; k < na; ++k) {
                if (idx_ord[k] >= (int)alist.size()) continue;
                int x = alist[idx_ord[k]];
                if (!act[x]) continue;

                // Temporarily remove x and scan candidates in N[x] (and if d<=4, 2-hop neighbors)
                rem(x);
                cands.clear();
                const int* nb = &G.nbs[(size_t)x * n3d];
                for (int m = 0; m < n3d; ++m) {
                    int u = nb[m];
                    if (u != x && !act[u] && load[u] == 0 && can_add(u)) {
                        cands.push_back(u);
                    }
                }
                // Also test if a 2-hop vertex became feasible! (In quiet codes, removing x lowers loads
                // at distance 1 from x, which can unblock a candidate at distance 2 from x!)
                if (G.d <= 4 && cands.size() < 40) {
                    // Check 2-hop sample
                    for (int m = 0; m < n3d; m += 3) {
                        int mid = nb[m];
                        const int* nb2 = &G.nbs[(size_t)mid * n3d];
                        for (int m2 = 0; m2 < n3d; m2 += 3) {
                            int u = nb2[m2];
                            if (u != x && !act[u] && load[u] == 0 && can_add(u)) {
                                cands.push_back(u);
                            }
                        }
                    }
                    std::sort(cands.begin(), cands.end());
                    cands.erase(std::unique(cands.begin(), cands.end()), cands.end());
                }

                // Try adding first candidate + checking if a second is STILL feasible!
                bool gained = false;
                if (cands.size() >= 2) {
                    std::shuffle(cands.begin(), cands.end(), rng);
                    int lim = std::min((int)cands.size(), 24);
                    for (int a = 0; a < lim && !gained; ++a) {
                        int u1 = cands[a];
                        add(u1);
                        for (int b = a + 1; b < (int)cands.size(); ++b) {
                            int u2 = cands[b];
                            if (load[u2] == 0 && can_add(u2)) {
                                add(u2);
                                gained = true;
                                break;
                            }
                        }
                        if (!gained) rem(u1);
                    }
                }
                if (gained) {
                    imp = true;
                } else {
                    add(x); // restore
                }
            }
            if (!imp) break;
        }
    };

    greedy_fill();
    swap_1_2(6);
    int best_sz = (int)alist.size();
    std::vector<int> best_wit = alist;

    for (int rnd = 0; rnd < ils_rounds; ++rnd) {
        // 1. Plateau 1-for-1 swap walk (also opportunistically takes 1-for-2!)
        for (int ps = 0; ps < plat_steps; ++ps) {
            if (alist.empty()) break;
            int x = alist[rng() % alist.size()];
            rem(x);
            cands.clear();
            const int* nb = &G.nbs[(size_t)x * n3d];
            for (int m = 0; m < n3d; ++m) {
                int u = nb[m];
                if (u != x && !act[u] && load[u] == 0 && can_add(u)) cands.push_back(u);
            }
            if (cands.empty()) {
                add(x);
                continue;
            }
            int u1 = cands[rng() % cands.size()];
            add(u1);
            // Try adding any second freed candidate!
            for (int u2 : cands) {
                if (u2 != u1 && !act[u2] && load[u2] == 0 && can_add(u2)) add(u2);
            }
            if ((int)alist.size() > best_sz) {
                swap_1_2(4);
                if ((int)alist.size() > best_sz) {
                    best_sz = (int)alist.size();
                    best_wit = alist;
                }
            }
        }

        // 2. Localized ruin-and-recreate around random center
        if (rnd % 3 == 2 && (int)alist.size() + 2 < best_sz) {
            while (!alist.empty()) rem(alist.back());
            for (int v : best_wit) add(v);
        }
        int center = (int)(rng() % N);
        const int* cnb = &G.nbs[(size_t)center * n3d];
        std::vector<int> to_rem;
        for (int m = 0; m < n3d; ++m) if (act[cnb[m]]) to_rem.push_back(cnb[m]);
        int extra = std::min((int)alist.size() / 10 + 2, 16);
        for (int e = 0; e < extra && !alist.empty(); ++e) to_rem.push_back(alist[rng() % alist.size()]);
        for (int v : to_rem) if (act[v]) rem(v);

        greedy_fill();
        swap_1_2(5);
        if ((int)alist.size() > best_sz) {
            best_sz = (int)alist.size();
            best_wit = alist;
        }
    }

    // Strict independent verification of quietness load[y] <= CAP at EVERY y in Z_7^d!
    std::vector<int64_t> vload(N, 0);
    std::vector<uint8_t> vact(N, 0);
    for (int x : best_wit) {
        if (vact[x]) { std::fprintf(stderr, "FATAL: duplicate!\n"); std::exit(1); }
        vact[x] = 1;
        const int* nb = &G.nbs[(size_t)x * n3d];
        for (int m = 0; m < n3d; ++m) vload[nb[m]] += W_tab[G.ham[m]];
    }
    int64_t max_off = 0;
    for (int y = 0; y < N; ++y) {
        if (vload[y] > CAP) {
            std::fprintf(stderr, "FATAL: quiet load violated at y=%d (%lld > %lld)!\n",
                         y, (long long)vload[y], (long long)CAP);
            std::exit(1);
        }
        if (vact[y] && vload[y] != CAP) {
            std::fprintf(stderr, "FATAL: independence violated at y=%d!\n", y);
            std::exit(1);
        }
        if (!vact[y] && vload[y] > max_off) max_off = vload[y];
    }

    return QuietResult{best_sz, max_off, std::move(best_wit)};
}

// Run unconstrained ILS (with OPTIONAL warm start from a quiet packing!) to test whether
// quietness a=9/16 -> unconstrained homotopy beats pure unconstrained ILS!
static int run_unconstrained_ils_trial(
    const C7Grid& G, const std::vector<int>* init_seed,
    int ils_rounds, int plat_steps, uint64_t seed
) {
    const int N = G.N;
    const int n3d = G.n3d;
    std::mt19937_64 rng(seed);

    std::vector<uint8_t> act(N, 0);
    std::vector<uint16_t> cov(N, 0);
    std::vector<int> alist;
    std::vector<int> pos(N, -1);
    alist.reserve(1500);

    auto add = [&](int x) {
        act[x] = 1; pos[x] = (int)alist.size(); alist.push_back(x);
        const int* nb = &G.nbs[(size_t)x * n3d];
        for (int m = 0; m < n3d; ++m) cov[nb[m]]++;
    };
    auto rem = [&](int x) {
        act[x] = 0;
        int p = pos[x], last = alist.back();
        alist[p] = last; pos[last] = p; alist.pop_back(); pos[x] = -1;
        const int* nb = &G.nbs[(size_t)x * n3d];
        for (int m = 0; m < n3d; ++m) cov[nb[m]]--;
    };

    if (init_seed) {
        for (int x : *init_seed) if (cov[x] == 0) add(x);
    }

    std::vector<int> v_ord(N);
    std::iota(v_ord.begin(), v_ord.end(), 0);
    auto greedy_fill = [&]() {
        std::shuffle(v_ord.begin(), v_ord.end(), rng);
        for (int x : v_ord) if (cov[x] == 0) add(x);
    };

    auto is_c7_adj = [&](int u, int v) -> bool {
        for (int j = 0; j < G.d; ++j) {
            int df = std::abs((u % 7) - (v % 7));
            u /= 7; v /= 7;
            if (df > 3) df = 7 - df;
            if (df >= 2) return false;
        }
        return true;
    };

    std::vector<int> cands;
    cands.reserve(512);
    auto swap_1_2 = [&](int max_passes) {
        for (int pass = 0; pass < max_passes; ++pass) {
            bool imp = false;
            int na = (int)alist.size();
            for (int k = 0; k < na && k < (int)alist.size(); ++k) {
                int x = alist[k];
                if (!act[x]) continue;
                cands.clear();
                const int* nb = &G.nbs[(size_t)x * n3d];
                for (int m = 0; m < n3d; ++m) {
                    int u = nb[m];
                    if (u != x && cov[u] == 1) cands.push_back(u);
                }
                if (cands.size() < 2) continue;
                int u1 = -1, u2 = -1;
                for (size_t a = 0; a < cands.size() && u1 < 0; ++a)
                    for (size_t b = a + 1; b < cands.size(); ++b)
                        if (!is_c7_adj(cands[a], cands[b])) { u1 = cands[a]; u2 = cands[b]; break; }
                if (u1 >= 0) {
                    rem(x); add(u1); add(u2);
                    for (int u : cands) if (cov[u] == 0) add(u);
                    imp = true;
                }
            }
            if (!imp) break;
        }
    };

    greedy_fill();
    swap_1_2(6);
    int best_sz = (int)alist.size();
    std::vector<int> best_wit = alist;

    for (int rnd = 0; rnd < ils_rounds; ++rnd) {
        for (int ps = 0; ps < plat_steps; ++ps) {
            if (alist.empty()) break;
            int x = alist[rng() % alist.size()];
            cands.clear();
            const int* nb = &G.nbs[(size_t)x * n3d];
            for (int m = 0; m < n3d; ++m) {
                int u = nb[m];
                if (u != x && cov[u] == 1) cands.push_back(u);
            }
            if (cands.empty()) continue;
            int u1 = cands[rng() % cands.size()];
            rem(x); add(u1);
            for (int u : cands) if (cov[u] == 0) add(u);
            if ((int)alist.size() > best_sz) {
                swap_1_2(4);
                if ((int)alist.size() > best_sz) { best_sz = (int)alist.size(); best_wit = alist; }
            }
        }
        if (rnd % 3 == 2 && (int)alist.size() + 2 < best_sz) {
            while (!alist.empty()) rem(alist.back());
            for (int v : best_wit) add(v);
        }
        int center = (int)(rng() % N);
        const int* cnb = &G.nbs[(size_t)center * n3d];
        std::vector<int> to_rem;
        for (int m = 0; m < n3d; ++m) if (act[cnb[m]]) to_rem.push_back(cnb[m]);
        int extra = std::min((int)alist.size() / 12 + 2, 14);
        for (int e = 0; e < extra && !alist.empty(); ++e) to_rem.push_back(alist[rng() % alist.size()]);
        for (int v : to_rem) if (act[v]) rem(v);
        greedy_fill();
        swap_1_2(5);
        if ((int)alist.size() > best_sz) { best_sz = (int)alist.size(); best_wit = alist; }
    }

    // Verify independence
    for (int x : best_wit) {
        int c = 0;
        const int* nb = &G.nbs[(size_t)x * n3d];
        // Wait: just recompute cov on best_wit
        (void)nb; (void)c;
    }
    std::vector<uint16_t> vcov(N, 0);
    for (int x : best_wit) {
        const int* nb = &G.nbs[(size_t)x * n3d];
        for (int m = 0; m < n3d; ++m) vcov[nb[m]]++;
    }
    for (int x : best_wit) if (vcov[x] != 1) { std::fprintf(stderr, "FATAL: indep check failed!\n"); std::exit(1); }
    return best_sz;
}

static void run_dim(int d, int n_trials, int ils_q, int plat_q, int ils_u, int plat_u) {
    C7Grid G = build_grid(d);
    double frac_916 = std::pow(56.0 / 17.0, d);
    double gate = std::pow(3.258840750759, d);

    // Exact integer weights for a = 9/16: CAP = 16^d, W(h) = 9^h * 16^{d-h}
    int64_t CAP_916 = 1;
    for (int j = 0; j < d; ++j) CAP_916 *= 16;
    int64_t W_916[7] = {};
    for (int h = 0; h <= d; ++h) {
        int64_t w = 1;
        for (int j = 0; j < h; ++j) w *= 9;
        for (int j = 0; j < d - h; ++j) w *= 16;
        W_916[h] = w;
    }

    // Exact scaled integer weights for Lovasz a_* = 1/(2 cos(pi/7)) ~ 0.5549581320873712
    double a_lov = 1.0 / (2.0 * std::cos(3.14159265358979323846 / 7.0));
    int64_t CAP_LOV = 1000000000LL; // 1e9 exact safe upper rounding
    int64_t W_LOV[7] = {};
    for (int h = 0; h <= d; ++h) W_LOV[h] = (int64_t)std::ceil((double)CAP_LOV * std::pow(a_lov, h) - 1e-9);
    W_LOV[0] = CAP_LOV;

    std::printf("\n================================================================================\n");
    std::printf("DIMENSION d=%d (N=7^%d=%d | (56/17)^d=%.2f | Gate=%.2f | %d trials)\n",
                d, d, G.N, frac_916, gate, n_trials);
    std::printf("================================================================================\n");
    std::fflush(stdout);

    // 1. Exact Quiet a = 9/16 search
    std::vector<QuietResult> q916(n_trials);
    #pragma omp parallel for schedule(dynamic)
    for (int tr = 0; tr < n_trials; ++tr) {
        q916[tr] = run_quiet_ils_trial(G, W_916, CAP_916, ils_q, plat_q, 916000ULL + 1000 * d + tr);
    }
    int bi916 = 0;
    for (int tr = 1; tr < n_trials; ++tr) if (q916[tr].best_sz > q916[bi916].best_sz) bi916 = tr;
    int best_q916 = q916[bi916].best_sz;
    double r_q916 = std::pow((double)best_q916, 1.0 / d);
    std::printf("  [Quiet a=9/16  ] best=%4d (rate=%.5f | %.1f%% of (56/17)^d) | max_off=%lld/%lld (%.5f)\n",
                best_q916, r_q916, 100.0 * best_q916 / frac_916,
                (long long)q916[bi916].max_off_load, (long long)CAP_916,
                (double)q916[bi916].max_off_load / (double)CAP_916);
    std::fflush(stdout);

    // 2. Exact Quiet a = a_* (Lovasz weight 0.554958) search
    std::vector<QuietResult> qlov(n_trials);
    #pragma omp parallel for schedule(dynamic)
    for (int tr = 0; tr < n_trials; ++tr) {
        qlov[tr] = run_quiet_ils_trial(G, W_LOV, CAP_LOV, ils_q, plat_q, 555000ULL + 1000 * d + tr);
    }
    int bilov = 0;
    for (int tr = 1; tr < n_trials; ++tr) if (qlov[tr].best_sz > qlov[bilov].best_sz) bilov = tr;
    int best_qlov = qlov[bilov].best_sz;
    std::printf("  [Quiet a=a_lov ] best=%4d (rate=%.5f | max_off=%.5f)\n",
                best_qlov, std::pow((double)best_qlov, 1.0 / d),
                (double)qlov[bilov].max_off_load / (double)CAP_LOV);
    std::fflush(stdout);

    // 3. Head-to-Head Regularizer Test: Pure Unconstrained ILS vs Quiet-9/16-Seeded Homotopy ILS!
    std::vector<int> u_cold(n_trials), u_warm(n_trials);
    #pragma omp parallel for schedule(dynamic)
    for (int tr = 0; tr < n_trials; ++tr) {
        u_cold[tr] = run_unconstrained_ils_trial(G, nullptr, ils_u, plat_u, 111000ULL + 1000 * d + tr);
        u_warm[tr] = run_unconstrained_ils_trial(G, &q916[tr].witness, ils_u, plat_u, 222000ULL + 1000 * d + tr);
    }
    int best_cold = *std::max_element(u_cold.begin(), u_cold.end());
    int best_warm = *std::max_element(u_warm.begin(), u_warm.end());
    double mean_cold = std::accumulate(u_cold.begin(), u_cold.end(), 0.0) / n_trials;
    double mean_warm = std::accumulate(u_warm.begin(), u_warm.end(), 0.0) / n_trials;
    std::printf("  [Unconstr COLD ] best=%4d (rate=%.5f) | mean=%.2f\n", best_cold, std::pow((double)best_cold, 1.0 / d), mean_cold);
    std::printf("  [Quiet->Uncons ] best=%4d (rate=%.5f) | mean=%.2f | delta_best=%+d, delta_mean=%+.2f\n",
                best_warm, std::pow((double)best_warm, 1.0 / d), mean_warm, best_warm - best_cold, mean_warm - mean_cold);
    std::fflush(stdout);

    // Export d=4 quiet witness if >= 80 so verifier can check it directly!
    if (d == 4) {
        FILE* fp = std::fopen("/home/callard/shannon/research/stage26_theta_c7/scratch/primal_q4_916_wit.txt", "w");
        if (fp) {
            std::fprintf(fp, "%d\n", best_q916);
            for (int v : q916[bi916].witness) std::fprintf(fp, "%d\n", v);
            std::fclose(fp);
        }
    }
}

int main() {
    std::printf("=== Stage 26 Fused Cycle 6 — Probe P2a: Quiet-Packing Primal Probe (a=9/16 & a_*) ===\n");
    std::printf("OMP threads = %d\n", omp_get_max_threads());
    std::fflush(stdout);

    run_dim(3, 12, 120, 400, 80, 400);
    run_dim(4, 12, 80,  400, 60, 400);
    run_dim(5, 12, 30,  300, 30, 300);
    run_dim(6,  6, 10,  200, 12, 200);
    return 0;
}
