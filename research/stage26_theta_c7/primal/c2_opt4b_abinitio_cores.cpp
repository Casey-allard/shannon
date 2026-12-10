/*
 * Stage 26 Cycle 2 — Option 4B-1:
 * Ab-Initio Asymmetric Weighted Separation-Core Synthesis via \bar{H} \boxtimes C_7^{\boxtimes d}
 * for five strictly non-baseR5, non-H6/H7, non-Paley high-headroom templates H:
 *   1. C_9            (m=9,  theta=4.3601, alpha(C_9^3)=81 => exact bound (W/9^{1/3})^{1/d}!)
 *   2. Wagner_8       (m=8,  theta=3.4142, gap=1.1381, triangle-free 3-regular)
 *   3. Asym7_tri_free (m=7,  theta=3.1966, asymmetric triangle-free non-H6)
 *   4. C7_ear_9       (m=9,  theta=4.2981, asymmetric non-vertex-transitive)
 *   5. Clebsch_16     (m=16, theta=6.0000, gap=1.2000, triangle-free 5-regular)
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly by
 *  realizing a strictly non-baseR5, non-H6/H7 separation-core template H
 *  ab initio inside C_7^{box d} (d=3,4,5) with exact vartheta_w(H)^{1/d}
 *  > 3.2588400662 and verified blow-up alpha_w(H^{box k})^{1/(kd)} > 3.2588400662."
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
#include <string>
#include <vector>

struct TemplateGraph {
    std::string name;
    int m;
    double theta_H;
    double theta_Hbar;
    std::vector<std::vector<int>> adj_H; // conflict edges of H (= NON-edges of \bar{H})
    bool is_edge_H[16][16];
};

static TemplateGraph make_template(const std::string& name, int m, double th_H, double th_Hb,
                                   const std::vector<std::pair<int, int>>& edges) {
    TemplateGraph g;
    g.name = name;
    g.m = m;
    g.theta_H = th_H;
    g.theta_Hbar = th_Hb;
    g.adj_H.assign(m, {});
    std::memset(g.is_edge_H, 0, sizeof(g.is_edge_H));
    for (auto [u, v] : edges) {
        if (!g.is_edge_H[u][v]) {
            g.is_edge_H[u][v] = g.is_edge_H[v][u] = true;
            g.adj_H[u].push_back(v);
            g.adj_H[v].push_back(u);
        }
    }
    return g;
}

static std::vector<TemplateGraph> build_templates() {
    std::vector<TemplateGraph> T;
    // 1. C_9
    {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < 9; ++i) e.push_back({i, (i + 1) % 9});
        T.push_back(make_template("C_9", 9, 4.360089578, 2.064177772, e));
    }
    // 2. Wagner_8 (Mobius ladder M_8)
    {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < 8; ++i) {
            e.push_back({i, (i + 1) % 8});
            e.push_back({i, (i + 4) % 8});
        }
        T.push_back(make_template("Wagner_8", 8, 3.414213562, 2.343145751, e));
    }
    // 3. Asym7_tri_free (asymmetric triangle-free non-H6)
    {
        std::vector<std::pair<int, int>> e = {
            {0,1},{1,2},{2,3},{3,4},{4,0},{5,0},{5,2},{6,1},{6,3},{5,6}
        };
        T.push_back(make_template("Asym7_tri_free", 7, 3.196574520, 2.236067977, e));
    }
    // 4. C7_ear_9 (asymmetric C7 + ear of length 3)
    {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < 7; ++i) e.push_back({i, (i + 1) % 7});
        e.push_back({0, 7}); e.push_back({7, 8}); e.push_back({8, 3});
        T.push_back(make_template("C7_ear_9", 9, 4.298118550, 2.109916264, e));
    }
    // 5. Clebsch_16 (folded 5-cube, 5-regular triangle-free)
    {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < 16; ++i)
            for (int j = i + 1; j < 16; ++j) {
                int pc = __builtin_popcount(i ^ j);
                if (pc == 1 || pc == 4) e.push_back({i, j});
            }
        T.push_back(make_template("Clebsch_16", 16, 6.000000000, 2.666666667, e));
    }
    return T;
}

struct GraphC7d {
    int d;
    int N;      // 7^d
    int n3d;    // 3^d
    std::vector<int> nbs; // flat N * n3d (including self!)
};

static GraphC7d build_c7d(int d) {
    GraphC7d g;
    g.d = d;
    g.N = 1;
    for (int j = 0; j < d; ++j) g.N *= 7;
    g.n3d = 1;
    for (int j = 0; j < d; ++j) g.n3d *= 3;

    std::vector<std::array<int8_t, 6>> offs(g.n3d);
    for (int m = 0; m < g.n3d; ++m) {
        int t = m;
        for (int j = d - 1; j >= 0; --j) { offs[m][j] = (int8_t)((t % 3) - 1); t /= 3; }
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

static inline bool c7_adj_or_eq(int d, int u, int v) {
    for (int j = 0; j < d; ++j) {
        int df = std::abs((u % 7) - (v % 7));
        u /= 7; v /= 7;
        if (df > 3) df = 7 - df;
        if (df >= 2) return false;
    }
    return true;
}

struct SearchResult {
    int best_W;
    int weights[16];
    std::vector<std::pair<int, int>> witness; // (slice i, vert x)
    double exact_c9_bound;
};

// Fast exact Tabu + 1-for-2 + Ruin-and-Recreate ILS on \bar{H} \boxtimes C_7^{\boxtimes d}
static SearchResult search_template_trial(
    const TemplateGraph& H, const GraphC7d& G, int ils_rounds, int plateau_steps, uint64_t seed
) {
    const int m = H.m;
    const int N = G.N;
    const int n3d = G.n3d;
    std::mt19937_64 rng(seed);

    std::vector<uint8_t> active((size_t)m * N, 0);
    std::vector<uint16_t> tot_cov(N, 0);
    std::vector<uint16_t> slice_cov((size_t)m * N, 0);
    std::vector<std::pair<int, int>> act_list;
    std::vector<int> pos_in_list((size_t)m * N, -1);
    act_list.reserve(N);

    auto conf_count = [&](int i, int x) -> int {
        int c = tot_cov[x];
        for (int j : H.adj_H[i]) c -= slice_cov[(size_t)j * N + x];
        return c;
    };

    auto add_pt = [&](int i, int x) {
        size_t idx = (size_t)i * N + x;
        active[idx] = 1;
        pos_in_list[idx] = (int)act_list.size();
        act_list.push_back({i, x});
        const int* nb = &G.nbs[(size_t)x * n3d];
        uint16_t* sc = &slice_cov[(size_t)i * N];
        for (int t = 0; t < n3d; ++t) {
            int u = nb[t];
            tot_cov[u]++;
            sc[u]++;
        }
    };

    auto rem_pt = [&](int i, int x) {
        size_t idx = (size_t)i * N + x;
        active[idx] = 0;
        int p = pos_in_list[idx];
        auto last = act_list.back();
        act_list[p] = last;
        pos_in_list[(size_t)last.first * N + last.second] = p;
        act_list.pop_back();
        pos_in_list[idx] = -1;
        const int* nb = &G.nbs[(size_t)x * n3d];
        uint16_t* sc = &slice_cov[(size_t)i * N];
        for (int t = 0; t < n3d; ++t) {
            int u = nb[t];
            tot_cov[u]--;
            sc[u]--;
        }
    };

    // Random order greedy fill
    std::vector<int> v_ord(N);
    std::iota(v_ord.begin(), v_ord.end(), 0);
    auto greedy_fill_all = [&]() {
        std::shuffle(v_ord.begin(), v_ord.end(), rng);
        int s_off = (int)(rng() % m);
        for (int x : v_ord) {
            for (int k = 0; k < m; ++k) {
                int i = (s_off + k) % m;
                if (!active[(size_t)i * N + x] && conf_count(i, x) == 0) {
                    add_pt(i, x);
                }
            }
        }
    };

    // Local neighborhood greedy fill around a vertex x
    std::vector<std::pair<int, int>> cand_buf;
    cand_buf.reserve(n3d * m);

    auto local_1_for_2_pass = [&](int max_passes) -> bool {
        bool any_gain = false;
        for (int pass = 0; pass < max_passes; ++pass) {
            bool gained = false;
            // Randomize scan order over active vertices
            int na = (int)act_list.size();
            std::vector<int> idx_ord(na);
            std::iota(idx_ord.begin(), idx_ord.end(), 0);
            std::shuffle(idx_ord.begin(), idx_ord.end(), rng);

            for (int k = 0; k < na; ++k) {
                if (idx_ord[k] >= (int)act_list.size()) continue;
                auto [i, x] = act_list[idx_ord[k]];
                if (!active[(size_t)i * N + x]) continue;

                // Collect all (j, u) with u in N[x] and j NOT in adj_H[i] that have conf_count(j, u) == 1!
                // (Those are the EXACT vertices whose ONLY conflict is (i, x)!)
                cand_buf.clear();
                const int* nb = &G.nbs[(size_t)x * n3d];
                for (int t = 0; t < n3d; ++t) {
                    int u = nb[t];
                    int tc = tot_cov[u];
                    if (tc == 0) continue; // shouldn't happen if maximal
                    for (int j = 0; j < m; ++j) {
                        if (j != i && H.is_edge_H[i][j]) continue; // (i,x) doesn't conflict with (j,u)!
                        if (active[(size_t)j * N + u]) continue;
                        if (conf_count(j, u) == 1) {
                            cand_buf.push_back({j, u});
                        }
                    }
                }
                if (cand_buf.size() < 2) continue;

                // Find a non-conflicting pair in cand_buf!
                int p1 = -1, p2 = -1;
                size_t nc = cand_buf.size();
                for (size_t a = 0; a < nc && p1 < 0; ++a) {
                    auto [j1, u1] = cand_buf[a];
                    for (size_t b = a + 1; b < nc; ++b) {
                        auto [j2, u2] = cand_buf[b];
                        // Non-conflicting iff (j1 != j2 && is_edge_H[j1][j2]) OR !c7_adj_or_eq(u1, u2)
                        bool free_pair = (j1 != j2 && H.is_edge_H[j1][j2]) || (!c7_adj_or_eq(G.d, u1, u2));
                        if (free_pair) { p1 = (int)a; p2 = (int)b; break; }
                    }
                }
                if (p1 >= 0) {
                    auto [j1, u1] = cand_buf[p1];
                    auto [j2, u2] = cand_buf[p2];
                    rem_pt(i, x);
                    add_pt(j1, u1);
                    add_pt(j2, u2);
                    // Also check if any third candidate in cand_buf is still free!
                    for (size_t c = 0; c < nc; ++c) {
                        auto [jc, uc] = cand_buf[c];
                        if (!active[(size_t)jc * N + uc] && conf_count(jc, uc) == 0) {
                            add_pt(jc, uc);
                        }
                    }
                    gained = true;
                    any_gain = true;
                }
            }
            if (!gained) break;
        }
        return any_gain;
    };

    // Initial construction
    greedy_fill_all();
    local_1_for_2_pass(10);

    int best_W = (int)act_list.size();
    std::vector<std::pair<int, int>> best_witness = act_list;

    // Tabu + 1-for-1 Plateau Walk + Localized Ruin-and-Recreate ILS
    std::vector<int> tabu_until((size_t)m * N, 0);
    int step_clk = 0;

    for (int rnd = 0; rnd < ils_rounds; ++rnd) {
        // 1. Plateau 1-for-1 Tabu walk seeking 1-for-2 openings
        for (int ps = 0; ps < plateau_steps; ++ps) {
            step_clk++;
            if (act_list.empty()) break;
            int pick = (int)(rng() % act_list.size());
            auto [i, x] = act_list[pick];

            // Collect 1-conflict neighbors
            cand_buf.clear();
            const int* nb = &G.nbs[(size_t)x * n3d];
            for (int t = 0; t < n3d; ++t) {
                int u = nb[t];
                for (int j = 0; j < m; ++j) {
                    if (j != i && H.is_edge_H[i][j]) continue;
                    size_t id2 = (size_t)j * N + u;
                    if (active[id2] || tabu_until[id2] > step_clk) continue;
                    if (conf_count(j, u) == 1) cand_buf.push_back({j, u});
                }
            }
            if (cand_buf.empty()) continue;

            // Execute random 1-for-1 swap + immediately greedily add any other freed candidates!
            auto [j1, u1] = cand_buf[rng() % cand_buf.size()];
            rem_pt(i, x);
            tabu_until[(size_t)i * N + x] = step_clk + 12 + (int)(rng() % 15);
            add_pt(j1, u1);
            for (auto [jc, uc] : cand_buf) {
                if (!active[(size_t)jc * N + uc] && conf_count(jc, uc) == 0) {
                    add_pt(jc, uc);
                }
            }
            if ((int)act_list.size() > best_W) {
                local_1_for_2_pass(6);
                if ((int)act_list.size() > best_W) {
                    best_W = (int)act_list.size();
                    best_witness = act_list;
                }
            }
        }

        // 2. Ruin-and-recreate perturbation from best_witness (every 3rd round) or current state
        if (rnd % 3 == 2 && (int)act_list.size() < best_W - 2) {
            // Restore best_witness
            while (!act_list.empty()) {
                auto [i, x] = act_list.back();
                rem_pt(i, x);
            }
            for (auto [i, x] : best_witness) add_pt(i, x);
        }

        // Localized ruin: pick a random center vertex c in C_7^d and remove all active points in N[c] (or 2-hop ball)
        int center = (int)(rng() % N);
        const int* cnb = &G.nbs[(size_t)center * n3d];
        std::vector<std::pair<int, int>> to_rem;
        for (int t = 0; t < n3d; ++t) {
            int u = cnb[t];
            for (int j = 0; j < m; ++j) {
                if (active[(size_t)j * N + u]) to_rem.push_back({j, u});
            }
        }
        // Also remove a few random active vertices to kick globally
        int extra_k = std::min((int)act_list.size() / 12 + 2, 12);
        for (int e = 0; e < extra_k && !act_list.empty(); ++e) {
            auto p = act_list[rng() % act_list.size()];
            to_rem.push_back(p);
        }
        for (auto [i, x] : to_rem) {
            if (active[(size_t)i * N + x]) rem_pt(i, x);
        }

        // Refill ruined neighborhood + full greedy sweep + 1-for-2 ascent
        greedy_fill_all();
        local_1_for_2_pass(8);
        if ((int)act_list.size() > best_W) {
            best_W = (int)act_list.size();
            best_witness = act_list;
        }
    }

    // Strict independent-set verification from scratch on best_witness!
    for (size_t a = 0; a < best_witness.size(); ++a) {
        auto [i1, x1] = best_witness[a];
        for (size_t b = a + 1; b < best_witness.size(); ++b) {
            auto [i2, x2] = best_witness[b];
            bool conflict_Hbar = (i1 == i2) || (!H.is_edge_H[i1][i2]);
            if (conflict_Hbar && c7_adj_or_eq(G.d, x1, x2)) {
                std::fprintf(stderr, "FATAL: Verification failed on %s d=%d!\n", H.name.c_str(), G.d);
                std::exit(1);
            }
        }
    }

    SearchResult res{};
    res.best_W = best_W;
    res.witness = std::move(best_witness);
    for (auto [i, x] : res.witness) res.weights[i]++;

    // Exact certified C_9^3 bound for arbitrary asymmetric weights!
    if (H.name == "C_9") {
        uint64_t best_coset = 0;
        for (int s = 0; s < 9; ++s) {
            uint64_t sum = 0;
            for (int a = 0; a < 9; ++a)
                for (int b = 0; b < 9; ++b) {
                    // a + 2b + 4c == s mod 9 => 4c == s - a - 2b => c == 7*(s - a - 2b) mod 9 (since 4*7=28=1 mod 9!)
                    int c = (7 * ((s - a - 2 * b) % 9 + 18)) % 9;
                    sum += (uint64_t)res.weights[a] * res.weights[b] * res.weights[c];
                }
            if (sum > best_coset) best_coset = sum;
        }
        res.exact_c9_bound = std::pow((double)best_coset, 1.0 / (3.0 * G.d));
    } else {
        res.exact_c9_bound = 0.0;
    }
    return res;
}

static void run_dimension(int d, const std::vector<TemplateGraph>& templates,
                          int n_trials, int ils_rounds, int plateau_steps, FILE* out_fp) {
    GraphC7d G = build_c7d(d);
    double theta_c7 = 7.0 * std::cos(3.14159265358979323846 / 7.0) / (1.0 + std::cos(3.14159265358979323846 / 7.0));
    double gate_pow = std::pow(3.258840066218353, d);
    double th_pow = std::pow(theta_c7, d);

    std::printf("\n================================================================================\n");
    std::printf("AB-INITIO SEPARATION CORES IN d=%d (N=7^%d=%d, Gate=%.2f, theta^d=%.2f, %d tr x %d ILS)\n",
                d, d, G.N, gate_pow, th_pow, n_trials, ils_rounds);
    std::printf("================================================================================\n");
    std::fflush(stdout);

    for (const auto& H : templates) {
        if (d == 5 && H.m > 9) continue; // keep Clebsch_16 at d=3,4 first (Minute-5 gate!)

        std::vector<SearchResult> outs(n_trials);
        #pragma omp parallel for schedule(dynamic)
        for (int tr = 0; tr < n_trials; ++tr) {
            uint64_t seed = 20261210ULL + 100000ULL * d + 10000ULL * H.m + 997ULL * tr + (uint64_t)H.name[0] * 31ULL;
            outs[tr] = search_template_trial(H, G, ils_rounds, plateau_steps, seed);
        }

        int best_idx = 0;
        for (int tr = 1; tr < n_trials; ++tr) {
            if (outs[tr].best_W > outs[best_idx].best_W) best_idx = tr;
        }
        const auto& B = outs[best_idx];

        double lov_ceil = H.theta_Hbar * th_pow;
        // Balanced Lovasz approximation: theta_w(H) ~ (theta_H / m) * W
        double bal_theta_w = (H.theta_H / H.m) * B.best_W;
        double bal_rate = std::pow(bal_theta_w, 1.0 / d);
        double W_need_theta = gate_pow * H.m / H.theta_H;

        std::printf("  %-14s (m=%2d) | best_W=%4d / Lov=%.1f (need~%.1f) | bal_theta_w=%.2f (rate=%.5f) | w=[",
                    H.name.c_str(), H.m, B.best_W, lov_ceil, W_need_theta, bal_theta_w, bal_rate);
        for (int i = 0; i < H.m; ++i) std::printf("%d%s", B.weights[i], i + 1 == H.m ? "]" : ",");
        if (H.name == "C_9") {
            std::printf(" | CERT_C9^3=%.5f", B.exact_c9_bound);
        }
        std::printf("\n");
        std::fflush(stdout);

        if (out_fp) {
            std::fprintf(out_fp, "%d %s %d %d", d, H.name.c_str(), H.m, B.best_W);
            for (int i = 0; i < H.m; ++i) std::fprintf(out_fp, " %d", B.weights[i]);
            std::fprintf(out_fp, "\n");
            std::fflush(out_fp);
        }
    }
}

int main() {
    std::printf("=== Stage 26 Cycle 2 — Option 4B-1: Ab-Initio Non-baseR5 Asymmetric Weighted Separation Cores ===\n");
    std::printf("OMP threads = %d\n", omp_get_max_threads());
    std::fflush(stdout);

    auto templates = build_templates();
    FILE* fp = std::fopen("/home/callard/shannon/research/stage26_theta_c7/scratch/primal_opt4b_cores.txt", "w");

    // 1. Calibration d=3 (N=343) — very fast, deep search!
    run_dimension(3, templates, 12, 120, 400, fp);

    // 2. Break-Gate d=4 (N=2401) — deep search across ALL 5 templates!
    run_dimension(4, templates, 12, 80, 500, fp);

    // 3. Break-Gate d=5 (N=16807) — targeted search on m<=9 templates!
    run_dimension(5, templates, 6, 35, 500, fp);

    if (fp) std::fclose(fp);
    return 0;
}
