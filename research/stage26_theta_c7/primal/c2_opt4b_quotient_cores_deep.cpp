/*
 * Stage 26 Cycle 2 — Option 4B-1 (Phase 3: High-Statistics C++ Deep Tabu+ILS on
 * Full-Lovasz [4,1]_7 and [5,2]_7 Quotient Realizations of Non-baseR5 Cores).
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly by finding
 *  an independent set of size >=34 in \bar{C_9} \boxtimes Q([4,1]_7) (3.2706)
 *  or >=16 in \bar{C_9} \boxtimes Q([5,2]_7) (3.2753), or an exact weighted core
 *  on Wagner_8 / Asym7 / C7_ear_9 / Clebsch_16 with vartheta_w(H)^{1/d} > 3.25884."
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

static inline int mod7(int x) { x %= 7; return x < 0 ? x + 7 : x; }

struct TemplateH {
    std::string name;
    int m;
    double theta_H;
    double theta_Hbar;
    std::vector<std::vector<int>> adj;
    bool edge[16][16];
};

static TemplateH make_H(const std::string& name, int m, double th, double thb,
                        const std::vector<std::pair<int, int>>& es) {
    TemplateH h;
    h.name = name; h.m = m; h.theta_H = th; h.theta_Hbar = thb;
    h.adj.assign(m, {});
    std::memset(h.edge, 0, sizeof(h.edge));
    for (auto [u, v] : es) {
        if (!h.edge[u][v]) {
            h.edge[u][v] = h.edge[v][u] = true;
            h.adj[u].push_back(v);
            h.adj[v].push_back(u);
        }
    }
    return h;
}

static std::vector<TemplateH> all_templates() {
    std::vector<TemplateH> T;
    {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < 9; ++i) e.push_back({i, (i + 1) % 9});
        T.push_back(make_H("C_9", 9, 4.360089578, 2.064177772, e));
    }
    {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < 8; ++i) { e.push_back({i, (i + 1) % 8}); e.push_back({i, (i + 4) % 8}); }
        T.push_back(make_H("Wagner_8", 8, 3.414213562, 2.343145751, e));
    }
    {
        T.push_back(make_H("Asym7_tri_free", 7, 3.196574520, 2.236067977,
                           {{0,1},{1,2},{2,3},{3,4},{4,0},{5,0},{5,2},{6,1},{6,3},{5,6}}));
    }
    {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < 7; ++i) e.push_back({i, (i + 1) % 7});
        e.push_back({0,7}); e.push_back({7,8}); e.push_back({8,3});
        T.push_back(make_H("C7_ear_9", 9, 4.298118550, 2.109916264, e));
    }
    {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < 16; ++i)
            for (int j = i + 1; j < 16; ++j) {
                int pc = __builtin_popcount(i ^ j);
                if (pc == 1 || pc == 4) e.push_back({i, j});
            }
        T.push_back(make_H("Clebsch_16", 16, 6.0, 8.0 / 3.0, e));
    }
    return T;
}

struct QGraph {
    int N; // 343
    std::vector<std::vector<int>> closed_nbs; // N[u] including u
    std::vector<std::array<uint64_t, 6>> adj_bits; // bitset of N[u] (343 <= 384 bits!)
    int n0;
};

static bool build_quotient_343(int d, int k, const int G_in[2][5], QGraph& Q) {
    // Verify edge-free and full rank
    int n_pts = (k == 1) ? 7 : 49;
    int zcnt = 0;
    for (int m = 0; m < n_pts; ++m) {
        int c0 = m % 7, c1 = m / 7;
        bool az = true, ib = true;
        for (int j = 0; j < d; ++j) {
            int s = (c0 * G_in[0][j] + (k == 2 ? c1 * G_in[1][j] : 0)) % 7;
            if (s != 0) az = false;
            if (s >= 2 && s <= 5) ib = false;
        }
        if (!az && ib) return false;
        if (az) zcnt++;
    }
    if (zcnt != 1) return false;
    // Check no zero column
    for (int j = 0; j < d; ++j) {
        bool nz = false;
        for (int i = 0; i < k; ++i) if (G_in[i][j] % 7 != 0) nz = true;
        if (!nz) return false;
    }

    // Compute parity check H (3 x d)
    int M[2][5];
    for (int i = 0; i < k; ++i) for (int j = 0; j < d; ++j) M[i][j] = mod7(G_in[i][j]);
    static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    int piv[2], row = 0;
    bool is_p[5] = {};
    for (int col = 0; col < d && row < k; ++col) {
        int sel = -1;
        for (int i = row; i < k; ++i) if (M[i][col] != 0) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j < d; ++j) std::swap(M[row][j], M[sel][j]);
        int iv = inv7[M[row][col]];
        for (int j = 0; j < d; ++j) M[row][j] = (M[row][j] * iv) % 7;
        for (int i = 0; i < k; ++i) if (i != row && M[i][col]) {
            int f = M[i][col];
            for (int j = 0; j < d; ++j) M[i][j] = mod7(M[i][j] - f * M[row][j]);
        }
        piv[row] = col; is_p[col] = true; row++;
    }
    if (row < k) return false;
    int fc[3], nf = 0;
    for (int j = 0; j < d; ++j) if (!is_p[j]) fc[nf++] = j;
    int H[3][5] = {};
    for (int a = 0; a < 3; ++a) {
        H[a][fc[a]] = 1;
        for (int i = 0; i < k; ++i) H[a][piv[i]] = mod7(-M[i][fc[a]]);
    }

    // Syndrome hit table on 343 cosets
    uint8_t hit[343] = {};
    int n3d = (d == 4) ? 81 : 243;
    for (int m = 0; m < n3d; ++m) {
        int t = m, e[5];
        for (int j = 0; j < d; ++j) { e[j] = (t % 3) - 1; t /= 3; }
        int sid = 0;
        for (int a = 0; a < 3; ++a) {
            int s = 0;
            for (int j = 0; j < d; ++j) s += H[a][j] * e[j];
            sid = sid * 7 + mod7(s);
        }
        hit[sid] = 1;
    }
    int n0 = 0;
    for (int s = 0; s < 343; ++s) if (!hit[s]) n0++;

    Q.N = 343;
    Q.n0 = n0;
    Q.closed_nbs.assign(343, {});
    Q.adj_bits.assign(343, {0,0,0,0,0,0});
    int edge_diffs[343], ned = 0;
    for (int s = 0; s < 343; ++s) if (hit[s]) edge_diffs[ned++] = s;

    for (int u = 0; u < 343; ++u) {
        int u0 = u / 49, u1 = (u / 7) % 7, u2 = u % 7;
        for (int idx = 0; idx < ned; ++idx) {
            int s = edge_diffs[idx];
            int v0 = (u0 + s / 49) % 7;
            int v1 = (u1 + (s / 7) % 7) % 7;
            int v2 = (u2 + s % 7) % 7;
            int v = v0 * 49 + v1 * 7 + v2;
            Q.closed_nbs[u].push_back(v);
            Q.adj_bits[u][v >> 6] |= (1ULL << (v & 63));
        }
    }
    return true;
}

struct TrialRes {
    int best_Q;
    int w[16];
    double cert_c9;
};

static TrialRes deep_ils_quotient(const TemplateH& H, const QGraph& Q, int block_w, int d,
                                  int rounds, int plat_steps, uint64_t seed) {
    const int m = H.m;
    const int N = Q.N; // 343
    std::mt19937_64 rng(seed);

    std::vector<uint8_t> act(m * N, 0);
    std::vector<uint16_t> tot(N, 0);
    std::vector<uint16_t> slc(m * N, 0);
    std::vector<std::pair<int, int>> alist;
    std::vector<int> pos(m * N, -1);
    alist.reserve(64);

    auto conf = [&](int i, int u) -> int {
        int c = tot[u];
        for (int j : H.adj[i]) c -= slc[j * N + u];
        return c;
    };
    auto add = [&](int i, int u) {
        int id = i * N + u;
        act[id] = 1; pos[id] = (int)alist.size(); alist.push_back({i, u});
        uint16_t* sc = &slc[i * N];
        for (int v : Q.closed_nbs[u]) { tot[v]++; sc[v]++; }
    };
    auto rem = [&](int i, int u) {
        int id = i * N + u;
        act[id] = 0;
        int p = pos[id];
        auto last = alist.back();
        alist[p] = last; pos[last.first * N + last.second] = p;
        alist.pop_back(); pos[id] = -1;
        uint16_t* sc = &slc[i * N];
        for (int v : Q.closed_nbs[u]) { tot[v]--; sc[v]--; }
    };

    std::vector<int> v_ord(N);
    std::iota(v_ord.begin(), v_ord.end(), 0);
    auto greedy_fill = [&]() {
        std::shuffle(v_ord.begin(), v_ord.end(), rng);
        int so = (int)(rng() % m);
        for (int u : v_ord) {
            for (int k = 0; k < m; ++k) {
                int i = (so + k) % m;
                if (!act[i * N + u] && conf(i, u) == 0) add(i, u);
            }
        }
    };

    std::vector<std::pair<int, int>> cbuf;
    cbuf.reserve(N * m);

    auto swap_1_2 = [&]() {
        for (int pass = 0; pass < 8; ++pass) {
            bool imp = false;
            int na = (int)alist.size();
            for (int k = 0; k < na && k < (int)alist.size(); ++k) {
                auto [i, u] = alist[k];
                if (!act[i * N + u]) continue;
                cbuf.clear();
                for (int v : Q.closed_nbs[u]) {
                    for (int j = 0; j < m; ++j) {
                        if (j != i && H.edge[i][j]) continue;
                        if (!act[j * N + v] && conf(j, v) == 1) cbuf.push_back({j, v});
                    }
                }
                if (cbuf.size() < 2) continue;
                int p1 = -1, p2 = -1;
                for (size_t a = 0; a < cbuf.size() && p1 < 0; ++a) {
                    auto [j1, v1] = cbuf[a];
                    for (size_t b = a + 1; b < cbuf.size(); ++b) {
                        auto [j2, v2] = cbuf[b];
                        bool free_p = (j1 != j2 && H.edge[j1][j2]) ||
                                      ((Q.adj_bits[v1][v2 >> 6] & (1ULL << (v2 & 63))) == 0);
                        if (free_p) { p1 = (int)a; p2 = (int)b; break; }
                    }
                }
                if (p1 >= 0) {
                    auto [j1, v1] = cbuf[p1];
                    auto [j2, v2] = cbuf[p2];
                    rem(i, u); add(j1, v1); add(j2, v2);
                    for (auto [jc, vc] : cbuf) if (!act[jc * N + vc] && conf(jc, vc) == 0) add(jc, vc);
                    imp = true;
                }
            }
            if (!imp) break;
        }
    };

    greedy_fill();
    swap_1_2();
    int best_Q = (int)alist.size();
    auto best_wit = alist;
    std::vector<int> tabu(m * N, 0);
    int clk = 0;

    for (int r = 0; r < rounds; ++r) {
        for (int ps = 0; ps < plat_steps; ++ps) {
            clk++;
            if (alist.empty()) break;
            auto [i, u] = alist[rng() % alist.size()];
            cbuf.clear();
            for (int v : Q.closed_nbs[u]) {
                for (int j = 0; j < m; ++j) {
                    if (j != i && H.edge[i][j]) continue;
                    int id = j * N + v;
                    if (!act[id] && tabu[id] <= clk && conf(j, v) == 1) cbuf.push_back({j, v});
                }
            }
            if (cbuf.empty()) continue;
            auto [j1, v1] = cbuf[rng() % cbuf.size()];
            rem(i, u);
            tabu[i * N + u] = clk + 8 + (int)(rng() % 12);
            add(j1, v1);
            for (auto [jc, vc] : cbuf) if (!act[jc * N + vc] && conf(jc, vc) == 0) add(jc, vc);
            if ((int)alist.size() > best_Q) {
                swap_1_2();
                if ((int)alist.size() > best_Q) { best_Q = (int)alist.size(); best_wit = alist; }
            }
        }
        // Ruin 20% random vertices & recreate
        if (r % 3 == 2) {
            while (!alist.empty()) { auto [i, u] = alist.back(); rem(i, u); }
            for (auto [i, u] : best_wit) add(i, u);
        }
        int k_ruin = std::max(3, (int)alist.size() / 4);
        for (int e = 0; e < k_ruin && !alist.empty(); ++e) {
            auto [i, u] = alist[rng() % alist.size()];
            rem(i, u);
        }
        greedy_fill();
        swap_1_2();
        if ((int)alist.size() > best_Q) { best_Q = (int)alist.size(); best_wit = alist; }
    }

    // Strict independent verification!
    for (size_t a = 0; a < best_wit.size(); ++a) {
        auto [i1, u1] = best_wit[a];
        for (size_t b = a + 1; b < best_wit.size(); ++b) {
            auto [i2, u2] = best_wit[b];
            bool ch = (i1 == i2) || (!H.edge[i1][i2]);
            bool cq = (Q.adj_bits[u1][u2 >> 6] & (1ULL << (u2 & 63))) != 0;
            if (ch && cq) { std::fprintf(stderr, "FATAL: invalid!\n"); std::exit(1); }
        }
    }

    TrialRes res{};
    res.best_Q = best_Q;
    for (auto [i, u] : best_wit) res.w[i] += block_w;
    if (H.name == "C_9") {
        uint64_t best_s = 0;
        for (int s = 0; s < 9; ++s) {
            uint64_t sum = 0;
            for (int a = 0; a < 9; ++a)
                for (int b = 0; b < 9; ++b) {
                    int c = (7 * ((s - a - 2 * b) % 9 + 18)) % 9;
                    sum += (uint64_t)res.w[a] * res.w[b] * res.w[c];
                }
            if (sum > best_s) best_s = sum;
        }
        res.cert_c9 = std::pow((double)best_s, 1.0 / (3.0 * d));
    }
    return res;
}

static void run_quotient_suite(int d, int k, int n_codes, const std::vector<TemplateH>& T) {
    int block_w = (k == 1) ? 7 : 49;
    std::printf("\n================================================================================\n");
    std::printf("DEEP C++ TABU+ILS ON %d RANDOM DENSE [%d,%d]_7 QUOTIENTS (343 cosets, w=%d)\n",
                n_codes, d, k, block_w);
    std::printf("================================================================================\n");
    std::fflush(stdout);

    std::mt19937_64 rng(20261210ULL + d * 100 + k);
    std::vector<QGraph> qs;
    while ((int)qs.size() < n_codes) {
        int G[2][5] = {};
        for (int i = 0; i < k; ++i) for (int j = 0; j < d; ++j) G[i][j] = (int)(rng() % 7);
        QGraph Q;
        if (build_quotient_343(d, k, G, Q)) {
            // Keep dense non-degenerate quotients (N0 in reasonable range)
            if ((d == 4 && Q.n0 >= 255) || (d == 5 && Q.n0 >= 130 && Q.n0 <= 175)) {
                qs.push_back(std::move(Q));
            }
        }
    }

    for (const auto& H : T) {
        int overall_Q = 0;
        TrialRes best_r{};
        int best_ci = 0;
        // Run 4 independent deep trials per code (4 * n_codes trials total in parallel!)
        int n_tot = n_codes * 4;
        std::vector<TrialRes> outs(n_tot);

        #pragma omp parallel for schedule(dynamic)
        for (int idx = 0; idx < n_tot; ++idx) {
            int ci = idx / 4;
            int tr = idx % 4;
            outs[idx] = deep_ils_quotient(H, qs[ci], block_w, d, 250, 400,
                                          777777ULL + 10000 * d + 1000 * H.m + 131 * idx + (uint64_t)H.name[0]);
        }

        for (int idx = 0; idx < n_tot; ++idx) {
            if (outs[idx].best_Q > overall_Q) {
                overall_Q = outs[idx].best_Q;
                best_r = outs[idx];
                best_ci = idx / 4;
            }
        }

        int W = overall_Q * block_w;
        double bal_tw = (H.theta_H / H.m) * W;
        double bal_rate = std::pow(bal_tw, 1.0 / d);
        std::printf("  %-14s (m=%2d) | best_Q=%3d (code #%d, W=%4d) | bal_theta_w=%6.2f (rate=%.5f) | w=[",
                    H.name.c_str(), H.m, overall_Q, best_ci, W, bal_tw, bal_rate);
        for (int i = 0; i < H.m; ++i) std::printf("%d%s", best_r.w[i], i + 1 == H.m ? "]" : ",");
        if (H.name == "C_9") std::printf(" | CERT_C9^3=%.5f", best_r.cert_c9);
        std::printf("\n");
        std::fflush(stdout);
    }
}

int main() {
    std::printf("=== Stage 26 Cycle 2 — Option 4B-1 (Phase 3): Deep C++ Tabu+ILS on 343-Coset Quotients ===\n");
    std::printf("OMP threads = %d\n", omp_get_max_threads());
    auto T = all_templates();
    run_quotient_suite(4, 1, 8, T);
    run_quotient_suite(5, 2, 10, T);
    return 0;
}
