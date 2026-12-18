// Wedge D Cycle 2 — Strike 1: Joint (H, E) Non-Rigid Graph+Automaton Co-Evolution at k = 1
// AND Lifting H_6 (6 states, exact (1+sqrt(29))/2 at k=1) to k = 2 & k = 3!
//
// Directly attacks Cycle 2 Objective 1:
// 1. Breaks the rigid d-partite join lock of H_trie(I_33) (34v, 3.207534) by CO-EVOLVING
//    the host graph H (edge flips + partial unjoining of H_trie(I_33)!) SIMULTANEOUSLY with
//    the transition set E in I(H_bar x C_7 x H) at k = 1 for n = 6, 7, 8, 9, 10, 12, 16, 20, 34!
//    Tests whether non-rigid k=1 automata break past 3.207534 -> 3.22+ -> Wave 26 (3.258840),
//    OR exposes an exact structural ceiling on small-n k=1 catalysis!
// 2. Lifts Wedge D's minimal 6-state H_6 core to k = 2 (6 x 49 x 6 = 1,764v) and k = 3
//    (6 x 343 x 6 = 12,348v) using high-speed OpenMP Live-Perron SA (8 threads) — comparing
//    directly against Wedge A's VT_C5 (10.2885 / 33.2426) and Grotzsch (10.3243 / 33.2477)!
//
// Compile with local TMPDIR, delete binary before finishing!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

inline bool c7_conf(int a, int b) {
    int d = std::abs(a - b);
    return std::min(d, 7 - d) <= 1;
}

// General strong-power C_7^k adjacency table
struct C7Pow {
    int k, V;
    std::vector<std::vector<int>> closed_nb;
    void init(int kk) {
        k = kk;
        V = 1;
        for (int i = 0; i < k; ++i) V *= 7;
        closed_nb.assign(V, {});
        for (int a = 0; a < V; ++a) {
            for (int b = 0; b < V; ++b) {
                int ta = a, tb = b;
                bool ok = true;
                for (int i = 0; i < k; ++i) {
                    if (!c7_conf(ta % 7, tb % 7)) { ok = false; break; }
                    ta /= 7; tb /= 7;
                }
                if (ok) closed_nb[a].push_back(b);
            }
        }
    }
};

double exact_rho(int n, const std::vector<int>& M) {
    std::vector<double> v(n, 1.0 / std::sqrt((double)n)), w(n);
    for (int st = 0; st < 800; ++st) {
        double nr = 0.0;
        for (int i = 0; i < n; ++i) {
            double s = v[i];
            for (int j = 0; j < n; ++j) s += M[i * n + j] * v[j];
            w[i] = s + 1e-15;
            nr += w[i] * w[i];
        }
        nr = std::sqrt(nr);
        if (nr < 1e-15) return 0.0;
        for (int i = 0; i < n; ++i) v[i] = w[i] / nr;
    }
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += M[i * n + j] * v[j];
        num += v[i] * s;
        den += v[i] * v[i];
    }
    return (den > 1e-15) ? (num / den) : 0.0;
}

double fast_rho(int n, const int* M, double* vL, double* vR, int steps) {
    double tR[64], tL[64];
    for (int st = 0; st < steps; ++st) {
        double nr = 0.0, nl = 0.0;
        for (int i = 0; i < n; ++i) {
            double sR = vR[i], sL = vL[i];
            const int* row = M + i * n;
            for (int j = 0; j < n; ++j) {
                sR += row[j] * vR[j];
                sL += M[j * n + i] * vL[j];
            }
            tR[i] = sR + 1e-14;
            tL[i] = sL + 1e-14;
            nr += tR[i] * tR[i];
            nl += tL[i] * tL[i];
        }
        nr = std::sqrt(nr); nl = std::sqrt(nl);
        double inr = 1.0 / nr, inl = 1.0 / nl;
        for (int i = 0; i < n; ++i) { vR[i] = tR[i] * inr; vL[i] = tL[i] * inl; }
    }
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; ++i) {
        double sR = 0.0;
        const int* row = M + i * n;
        for (int j = 0; j < n; ++j) sR += row[j] * vR[j];
        num += vL[i] * sR;
        den += vL[i] * vR[i];
    }
    return (den > 1e-12) ? (num / den) : 0.0;
}

bool verify_axiom_general(int n, const std::vector<uint8_t>& adj, const C7Pow& G, const std::vector<int>& E) {
    int V = G.V;
    std::vector<uint8_t> gconf(V * V, 0);
    for (int a = 0; a < V; ++a)
        for (int b : G.closed_nb[a]) gconf[a * V + b] = 1;
    int m = (int)E.size();
    for (int i = 0; i < m; ++i) {
        int e1 = E[i], u1 = e1 / (V * n), x1 = (e1 / n) % V, v1 = e1 % n;
        for (int j = i + 1; j < m; ++j) {
            int e2 = E[j];
            if (e1 == e2) return false;
            int u2 = e2 / (V * n), x2 = (e2 / n) % V, v2 = e2 % n;
            if ((u1 == u2 || adj[u1 * n + u2] == 0) && gconf[x1 * V + x2]) {
                if (!(v1 != v2 && adj[v1 * n + v2] == 0)) return false;
            }
        }
    }
    return true;
}

struct CoResult {
    double rho;
    int sz;
    std::vector<uint8_t> adj;
    std::vector<int> E;
};

// =========================================================================
// PART 1: JOINT (H, E) CO-EVOLUTION ENGINE AT k = 1!
// Simultaneously optimizes BOTH the graph H (n vertices) AND the sound transition set E!
// =========================================================================
CoResult run_joint_coevolve_k1(int n, const std::vector<uint8_t>& init_adj, const std::vector<int>& init_E,
                               int threads, int restarts, int iters, uint64_t base_seed) {
    static const int c7_nb[7][3] = {
        {6, 0, 1}, {0, 1, 2}, {1, 2, 3}, {2, 3, 4}, {3, 4, 5}, {4, 5, 6}, {5, 6, 0}
    };
    int N = 7 * n * n;
    CoResult gbest{0.0, 0, {}, {}};

    #pragma omp parallel num_threads(threads)
    {
        CoResult lbest{0.0, 0, {}, {}};
        std::vector<uint8_t> adj(n * n);
        std::vector<uint8_t> in_E(N);
        std::vector<int> tcnt(N);
        std::vector<int> M(n * n);
        std::vector<double> vL(n), vR(n), vL2(n), vR2(n);
        std::vector<int> free_list, evict_list, added_list;
        free_list.reserve(N); evict_list.reserve(128); added_list.reserve(128);

        auto rebuild_tcnt = [&]() {
            std::fill(tcnt.begin(), tcnt.end(), 0);
            for (int idx = 0; idx < N; ++idx) {
                if (!in_E[idx]) continue;
                int u = idx / (7 * n), rem = idx % (7 * n), x = rem / n, v = rem % n;
                for (int uu = 0; uu < n; ++uu) {
                    if (uu != u && adj[u * n + uu]) continue;
                    int bu = uu * 7;
                    for (int k = 0; k < 3; ++k) {
                        int bux = (bu + c7_nb[x][k]) * n;
                        for (int vv = 0; vv < n; ++vv) {
                            if (vv != v && !adj[v * n + vv]) continue;
                            tcnt[bux + vv] += 1;
                        }
                    }
                }
                tcnt[idx] -= 1;
            }
        };

        auto add_vtx = [&](int idx) {
            in_E[idx] = 1;
            int u = idx / (7 * n), rem = idx % (7 * n), x = rem / n, v = rem % n;
            M[u * n + v] += 1;
            for (int uu = 0; uu < n; ++uu) {
                if (uu != u && adj[u * n + uu]) continue;
                int bu = uu * 7;
                for (int k = 0; k < 3; ++k) {
                    int bux = (bu + c7_nb[x][k]) * n;
                    for (int vv = 0; vv < n; ++vv) {
                        if (vv != v && !adj[v * n + vv]) continue;
                        tcnt[bux + vv] += 1;
                    }
                }
            }
            tcnt[idx] -= 1;
        };

        auto rem_vtx = [&](int idx) {
            in_E[idx] = 0;
            int u = idx / (7 * n), rem = idx % (7 * n), x = rem / n, v = rem % n;
            M[u * n + v] -= 1;
            for (int uu = 0; uu < n; ++uu) {
                if (uu != u && adj[u * n + uu]) continue;
                int bu = uu * 7;
                for (int k = 0; k < 3; ++k) {
                    int bux = (bu + c7_nb[x][k]) * n;
                    for (int vv = 0; vv < n; ++vv) {
                        if (vv != v && !adj[v * n + vv]) continue;
                        tcnt[bux + vv] -= 1;
                    }
                }
            }
            tcnt[idx] += 1;
        };

        #pragma omp for schedule(dynamic)
        for (int r = 0; r < restarts; ++r) {
            std::mt19937_64 rng(base_seed + 1000003ULL * r + 9173ULL * n);
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::fill(in_E.begin(), in_E.end(), 0);
            std::fill(M.begin(), M.end(), 0);

            if (!init_adj.empty() && r < restarts * 2 / 3) {
                adj = init_adj;
                // Randomly perturb 1..3 edges on half of warm restarts to break rigidity!
                if (r > 0 && (r % 2 == 1)) {
                    int nflips = 1 + (r % 4);
                    for (int f = 0; f < nflips; ++f) {
                        int a = (int)(rng() % n), b = (int)(rng() % n);
                        if (a != b) { adj[a * n + b] ^= 1; adj[b * n + a] ^= 1; }
                    }
                }
            } else {
                // Random Erdos-Renyi graph H with p in [0.25, 0.75]
                double p_edge = 0.25 + 0.5 * U(rng);
                std::fill(adj.begin(), adj.end(), 0);
                for (int i = 0; i < n; ++i)
                    for (int j = i + 1; j < n; ++j)
                        if (U(rng) < p_edge) adj[i * n + j] = adj[j * n + i] = 1;
            }

            std::fill(tcnt.begin(), tcnt.end(), 0);
            int cur_sz = 0;
            if (!init_E.empty() && r < restarts / 2) {
                for (int idx : init_E) {
                    if (tcnt[idx] == 0) { add_vtx(idx); cur_sz++; }
                }
            }
            // Fill greedily
            std::vector<std::pair<double, int>> order(N);
            std::vector<double> pL(n), pR(n);
            for (int i = 0; i < n; ++i) { pL[i] = 0.2 + U(rng); pR[i] = 0.2 + U(rng); }
            for (int u = 0; u < n; ++u)
                for (int x = 0; x < 7; ++x)
                    for (int v = 0; v < n; ++v) {
                        int idx = (u * 7 + x) * n + v;
                        order[idx] = {-pL[u] * pR[v] * (0.5 + U(rng)), idx};
                    }
            std::sort(order.begin(), order.end());
            for (const auto& pr : order) {
                if (!in_E[pr.second] && tcnt[pr.second] == 0) { add_vtx(pr.second); cur_sz++; }
            }

            for (int i = 0; i < n; ++i) vL[i] = vR[i] = 1.0 / std::sqrt((double)n);
            double cur_rho = exact_rho(n, M);
            fast_rho(n, M.data(), vL.data(), vR.data(), 30);
            if (cur_rho > lbest.rho) {
                lbest.rho = cur_rho; lbest.sz = cur_sz; lbest.adj = adj;
                lbest.E.clear();
                for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
            }

            double T0 = (n <= 12) ? 0.08 : 0.04;
            double T1 = 0.0002;
            double log_rat = std::log(T1 / T0);
            int p_steps = (n <= 12) ? 12 : 16;

            for (int it = 0; it < iters; ++it) {
                double frac = (double)it / (double)iters;
                double T = T0 * std::exp(log_rat * frac);
                if ((it & 63) == 0) cur_rho = fast_rho(n, M.data(), vL.data(), vR.data(), 20);

                // Every 20th move (5%): PROPOSE AN EDGE FLIP (a, b) IN THE HOST GRAPH H!
                if ((it % 20) == 0 && frac < 0.92) {
                    int a = (int)(rng() % n), b = (int)(rng() % n);
                    if (a == b) continue;
                    uint8_t old_e = adj[a * n + b];
                    uint8_t new_e = old_e ^ 1;

                    // Flip edge in H and repair any newly created conflicts in E!
                    auto save_inE = in_E;
                    auto save_tcnt = tcnt;
                    auto save_M = M;
                    int save_sz = cur_sz;

                    adj[a * n + b] = adj[b * n + a] = new_e;
                    // Identify all pairs in E that now conflict!
                    // If new_e == 0 (removed edge a-b in H): new conflicts ONLY among pairs with {u1,u2}={a,b}!
                    // If new_e == 1 (added edge a-b in H): new conflicts ONLY among pairs with {v1,v2}={a,b}!
                    std::vector<int> active;
                    active.reserve(cur_sz);
                    for (int i = 0; i < N; ++i) if (in_E[i]) active.push_back(i);

                    // Greedily drop lower-Perron-weight element of any newly conflicting pair
                    bool bad_found = false;
                    for (size_t i = 0; i < active.size(); ++i) {
                        int e1 = active[i];
                        if (!in_E[e1]) continue;
                        int u1 = e1 / (7 * n), x1 = (e1 / n) % 7, v1 = e1 % n;
                        for (size_t j = i + 1; j < active.size(); ++j) {
                            int e2 = active[j];
                            if (!in_E[e2]) continue;
                            int u2 = e2 / (7 * n), x2 = (e2 / n) % 7, v2 = e2 % n;
                            if (!c7_conf(x1, x2)) continue;
                            bool cu = (u1 == u2) || (adj[u1 * n + u2] == 0);
                            if (!cu) continue;
                            bool cv = (v1 == v2) || (adj[v1 * n + v2] == 1);
                            if (cv) {
                                bad_found = true;
                                double w1 = vL[u1] * vR[v1], w2 = vL[u2] * vR[v2];
                                int drop = (w1 < w2) ? e1 : e2;
                                in_E[drop] = 0;
                                M[(drop / (7 * n)) * n + (drop % n)] -= 1;
                                cur_sz--;
                                if (drop == e1) break;
                            }
                        }
                    }
                    rebuild_tcnt();
                    // Greedily fill ALL newly freed vertices in highest Perron-gain order!
                    free_list.clear();
                    for (int i = 0; i < N; ++i) if (!in_E[i] && tcnt[i] == 0) free_list.push_back(i);
                    while (!free_list.empty()) {
                        int best_f = -1, wp = 0;
                        double best_fw = -1.0;
                        for (int idx_f : free_list) {
                            if (!in_E[idx_f] && tcnt[idx_f] == 0) {
                                free_list[wp++] = idx_f;
                                double fw = vL[idx_f / (7 * n)] * vR[idx_f % n];
                                if (fw > best_fw) { best_fw = fw; best_f = idx_f; }
                            }
                        }
                        free_list.resize(wp);
                        if (best_f < 0) break;
                        add_vtx(best_f);
                        cur_sz++;
                    }
                    vL2 = vL; vR2 = vR;
                    double new_rho = fast_rho(n, M.data(), vL2.data(), vR2.data(), p_steps + 6);
                    double delta = new_rho - cur_rho;
                    if (delta >= -1e-12 || U(rng) < std::exp(delta / T)) {
                        cur_rho = new_rho; vL = vL2; vR = vR2;
                        if (cur_rho > lbest.rho + 1e-6) {
                            double ex = exact_rho(n, M);
                            if (ex > lbest.rho) {
                                lbest.rho = ex; lbest.sz = cur_sz; lbest.adj = adj;
                                lbest.E.clear();
                                for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
                            }
                        }
                    } else {
                        adj[a * n + b] = adj[b * n + a] = old_e;
                        in_E = save_inE; tcnt = save_tcnt; M = save_M; cur_sz = save_sz;
                    }
                    continue;
                }

                // Standard transition move in E (95% of steps!)
                int max_tc = (frac < 0.35) ? 3 : 2;
                int pick = -1;
                double best_sc = -1e18;
                for (int s = 0; s < 40; ++s) {
                    int c = (int)(rng() % (uint64_t)N);
                    if (in_E[c]) continue;
                    int tc = tcnt[c];
                    if (tc > max_tc && s < 32) continue;
                    double sc = (vL[c / (7 * n)] * vR[c % n]) / (tc + 0.2) * (0.7 + 0.6 * U(rng));
                    if (sc > best_sc) { best_sc = sc; pick = c; }
                }
                if (pick < 0) continue;

                evict_list.clear();
                {
                    int pu = pick / (7 * n), prem = pick % (7 * n), px = prem / n, pv = prem % n;
                    for (int uu = 0; uu < n; ++uu) {
                        if (uu != pu && adj[pu * n + uu]) continue;
                        int bu = uu * 7;
                        for (int k = 0; k < 3; ++k) {
                            int bux = (bu + c7_nb[px][k]) * n;
                            for (int vv = 0; vv < n; ++vv) {
                                if (vv != pv && !adj[pv * n + vv]) continue;
                                int nb = bux + vv;
                                if (in_E[nb]) evict_list.push_back(nb);
                            }
                        }
                    }
                }
                for (int eidx : evict_list) rem_vtx(eidx);
                add_vtx(pick);
                added_list.clear();
                added_list.push_back(pick);

                free_list.clear();
                for (int eidx : evict_list) {
                    int eu = eidx / (7 * n), erem = eidx % (7 * n), ex = erem / n, ev = erem % n;
                    for (int uu = 0; uu < n; ++uu) {
                        if (uu != eu && adj[eu * n + uu]) continue;
                        int bu = uu * 7;
                        for (int k = 0; k < 3; ++k) {
                            int bux = (bu + c7_nb[ex][k]) * n;
                            for (int vv = 0; vv < n; ++vv) {
                                if (vv != ev && !adj[ev * n + vv]) continue;
                                int nb = bux + vv;
                                if (!in_E[nb] && tcnt[nb] == 0) free_list.push_back(nb);
                            }
                        }
                    }
                }
                while (!free_list.empty()) {
                    int best_f = -1, wp = 0;
                    double best_fw = -1.0;
                    for (int idx_f : free_list) {
                        if (!in_E[idx_f] && tcnt[idx_f] == 0) {
                            free_list[wp++] = idx_f;
                            double fw = vL[idx_f / (7 * n)] * vR[idx_f % n];
                            if (fw > best_fw) { best_fw = fw; best_f = idx_f; }
                        }
                    }
                    free_list.resize(wp);
                    if (best_f < 0) break;
                    add_vtx(best_f);
                    added_list.push_back(best_f);
                }

                int new_sz = cur_sz - (int)evict_list.size() + (int)added_list.size();
                vL2 = vL; vR2 = vR;
                double new_rho = fast_rho(n, M.data(), vL2.data(), vR2.data(), p_steps);
                double delta = new_rho - cur_rho;
                if (delta >= -1e-12 || U(rng) < std::exp(delta / T)) {
                    cur_rho = new_rho; cur_sz = new_sz; vL = vL2; vR = vR2;
                    if (cur_rho > lbest.rho + 1e-6) {
                        double ex = exact_rho(n, M);
                        if (ex > lbest.rho) {
                            lbest.rho = ex; lbest.sz = cur_sz; lbest.adj = adj;
                            lbest.E.clear();
                            for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
                        }
                    }
                } else {
                    for (int aidx : added_list) rem_vtx(aidx);
                    for (int eidx : evict_list) add_vtx(eidx);
                }
            }
        }

        #pragma omp critical
        {
            if (lbest.rho > gbest.rho) gbest = lbest;
        }
    }
    C7Pow G1; G1.init(1);
    if (!verify_axiom_general(n, gbest.adj, G1, gbest.E)) {
        std::cerr << "CO-EVOLVE AXIOM FAILURE n=" << n << "\n";
        std::exit(1);
    }
    return gbest;
}

// =========================================================================
// PART 2: LIFTING H_6 (6 states) TO k = 2 (1,764v) AND k = 3 (12,348v)!
// =========================================================================
CoResult run_fixed_H_general_k(int n, const std::vector<uint8_t>& adj, int k,
                               int threads, int restarts, int iters, uint64_t base_seed) {
    C7Pow G; G.init(k);
    int V = G.V;
    int N = n * V * n;
    std::vector<std::vector<int>> H_cl(n), Hb_cl(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            if (i == j || adj[i * n + j]) H_cl[i].push_back(j);
            if (i == j || !adj[i * n + j]) Hb_cl[i].push_back(j);
        }

    CoResult gbest{0.0, 0, adj, {}};

    #pragma omp parallel num_threads(threads)
    {
        CoResult lbest{0.0, 0, adj, {}};
        std::vector<uint8_t> in_E(N);
        std::vector<int> tcnt(N);
        std::vector<int> M(n * n);
        std::vector<double> vL(n), vR(n), vL2(n), vR2(n);
        std::vector<int> free_list, evict_list, added_list;
        free_list.reserve(N); evict_list.reserve(128); added_list.reserve(128);

        auto add_vtx = [&](int idx) {
            in_E[idx] = 1;
            int u = idx / (V * n), rem = idx % (V * n), x = rem / n, v = rem % n;
            M[u * n + v] += 1;
            for (int uu : Hb_cl[u]) {
                int bu = uu * V;
                for (int xx : G.closed_nb[x]) {
                    int bux = (bu + xx) * n;
                    for (int vv : H_cl[v]) tcnt[bux + vv] += 1;
                }
            }
            tcnt[idx] -= 1;
        };
        auto rem_vtx = [&](int idx) {
            in_E[idx] = 0;
            int u = idx / (V * n), rem = idx % (V * n), x = rem / n, v = rem % n;
            M[u * n + v] -= 1;
            for (int uu : Hb_cl[u]) {
                int bu = uu * V;
                for (int xx : G.closed_nb[x]) {
                    int bux = (bu + xx) * n;
                    for (int vv : H_cl[v]) tcnt[bux + vv] -= 1;
                }
            }
            tcnt[idx] += 1;
        };

        #pragma omp for schedule(dynamic)
        for (int r = 0; r < restarts; ++r) {
            std::mt19937_64 rng(base_seed + 1000003ULL * r + 31337ULL * k);
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::fill(in_E.begin(), in_E.end(), 0);
            std::fill(tcnt.begin(), tcnt.end(), 0);
            std::fill(M.begin(), M.end(), 0);

            std::vector<std::pair<double, int>> order(N);
            std::vector<double> pL(n), pR(n);
            for (int i = 0; i < n; ++i) { pL[i] = 0.2 + U(rng); pR[i] = 0.2 + U(rng); }
            for (int u = 0; u < n; ++u)
                for (int x = 0; x < V; ++x)
                    for (int v = 0; v < n; ++v) {
                        int idx = (u * V + x) * n + v;
                        order[idx] = {-pL[u] * pR[v] * (0.5 + U(rng)), idx};
                    }
            std::sort(order.begin(), order.end());
            int cur_sz = 0;
            for (const auto& pr : order) {
                if (tcnt[pr.second] == 0) { add_vtx(pr.second); cur_sz++; }
            }
            for (int i = 0; i < n; ++i) vL[i] = vR[i] = 1.0 / std::sqrt((double)n);
            double cur_rho = exact_rho(n, M);
            fast_rho(n, M.data(), vL.data(), vR.data(), 25);

            double T0 = (k == 2) ? 0.35 : 0.85;
            double T1 = 0.0008;
            double log_rat = std::log(T1 / T0);

            for (int it = 0; it < iters; ++it) {
                double frac = (double)it / (double)iters;
                double T = T0 * std::exp(log_rat * frac);
                if ((it & 63) == 0) cur_rho = fast_rho(n, M.data(), vL.data(), vR.data(), 18);

                int max_tc = (frac < 0.35) ? 3 : 2;
                int pick = -1;
                double best_sc = -1e18;
                for (int s = 0; s < 40; ++s) {
                    int c = (int)(rng() % (uint64_t)N);
                    if (in_E[c]) continue;
                    int tc = tcnt[c];
                    if (tc > max_tc && s < 32) continue;
                    double sc = (vL[c / (V * n)] * vR[c % n]) / (tc + 0.2) * (0.7 + 0.6 * U(rng));
                    if (sc > best_sc) { best_sc = sc; pick = c; }
                }
                if (pick < 0) continue;

                evict_list.clear();
                {
                    int pu = pick / (V * n), prem = pick % (V * n), px = prem / n, pv = prem % n;
                    for (int uu : Hb_cl[pu]) {
                        int bu = uu * V;
                        for (int xx : G.closed_nb[px]) {
                            int bux = (bu + xx) * n;
                            for (int vv : H_cl[pv]) {
                                int nb = bux + vv;
                                if (in_E[nb]) evict_list.push_back(nb);
                            }
                        }
                    }
                }
                for (int eidx : evict_list) rem_vtx(eidx);
                add_vtx(pick);
                added_list.clear();
                added_list.push_back(pick);

                free_list.clear();
                for (int eidx : evict_list) {
                    int eu = eidx / (V * n), erem = eidx % (V * n), ex = erem / n, ev = erem % n;
                    for (int uu : Hb_cl[eu]) {
                        int bu = uu * V;
                        for (int xx : G.closed_nb[ex]) {
                            int bux = (bu + xx) * n;
                            for (int vv : H_cl[ev]) {
                                int nb = bux + vv;
                                if (!in_E[nb] && tcnt[nb] == 0) free_list.push_back(nb);
                            }
                        }
                    }
                }
                while (!free_list.empty()) {
                    int best_f = -1, wp = 0;
                    double best_fw = -1.0;
                    for (int idx_f : free_list) {
                        if (!in_E[idx_f] && tcnt[idx_f] == 0) {
                            free_list[wp++] = idx_f;
                            double fw = vL[idx_f / (V * n)] * vR[idx_f % n];
                            if (fw > best_fw) { best_fw = fw; best_f = idx_f; }
                        }
                    }
                    free_list.resize(wp);
                    if (best_f < 0) break;
                    add_vtx(best_f);
                    added_list.push_back(best_f);
                }

                int new_sz = cur_sz - (int)evict_list.size() + (int)added_list.size();
                vL2 = vL; vR2 = vR;
                double new_rho = fast_rho(n, M.data(), vL2.data(), vR2.data(), 12);
                double delta = new_rho - cur_rho;
                if (delta >= -1e-12 || U(rng) < std::exp(delta / T)) {
                    cur_rho = new_rho; cur_sz = new_sz; vL = vL2; vR = vR2;
                    if (cur_rho > lbest.rho + 1e-6) {
                        double ex = exact_rho(n, M);
                        if (ex > lbest.rho) {
                            lbest.rho = ex; lbest.sz = cur_sz;
                            lbest.E.clear();
                            for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
                        }
                    }
                } else {
                    for (int aidx : added_list) rem_vtx(aidx);
                    for (int eidx : evict_list) add_vtx(eidx);
                }
            }
        }
        #pragma omp critical
        {
            if (lbest.rho > gbest.rho) gbest = lbest;
        }
    }
    if (!verify_axiom_general(n, adj, G, gbest.E)) {
        std::cerr << "H6 LIFT AXIOM FAILURE k=" << k << "\n";
        std::exit(1);
    }
    return gbest;
}

void save_co_json(const std::string& path, const std::string& name, int n, int k, const CoResult& res) {
    int V = 1; for (int i = 0; i < k; ++i) V *= 7;
    std::ofstream f(path);
    f << "{\n  \"name\": \"" << name << "\",\n  \"n\": " << n << ",\n  \"k\": " << k << ",\n";
    f << "  \"rho\": " << res.rho << ",\n  \"rate\": " << std::pow(res.rho, 1.0 / k) << ",\n";
    f << "  \"size\": " << res.sz << ",\n  \"adj\": [";
    for (int i = 0; i < n; ++i) {
        if (i) f << ",";
        f << "[";
        for (int j = 0; j < n; ++j) { if (j) f << ","; f << (int)res.adj[i * n + j]; }
        f << "]";
    }
    f << "],\n  \"triples\": [";
    for (size_t i = 0; i < res.E.size(); ++i) {
        int e = res.E[i], u = e / (V * n), x = (e / n) % V, v = e % n;
        if (i) f << ",";
        f << "[" << u << "," << x << "," << v << "]";
    }
    f << "]\n}\n";
}

// Parse I_33 for H_trie(I_33) warm-start
std::vector<std::vector<int>> load_i33() {
    std::ifstream f("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json");
    std::string s((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    std::vector<std::vector<int>> pts;
    size_t pos = 0;
    while (pos < s.size()) {
        if (s[pos] == '[') {
            size_t p = pos + 1;
            while (p < s.size() && (s[p] == ' ' || s[p] == '\n' || s[p] == '\t')) p++;
            if (p < s.size() && isdigit(s[p])) {
                int a, b, c;
                size_t endp = s.find(']', p);
                if (endp != std::string::npos && sscanf(s.substr(p, endp - p).c_str(), "%d , %d , %d", &a, &b, &c) == 3) {
                    pts.push_back({a, b, c});
                    pos = endp + 1; continue;
                }
            }
        }
        pos++;
    }
    return pts;
}

int main() {
    int threads = 8;
    std::cout << "================================================================================\n";
    std::cout << "WEDGE D CYCLE 2 — PART 1: JOINT (H, E) CO-EVOLUTION AT k = 1 (8 threads)\n";
    std::cout << "Benchmarks: H_6=3.192582 | H_trie(I_33)=3.207534 | Grotzsch(k=3)=3.21554 | W26=3.25884\n";
    std::cout << "================================================================================\n";

    // H_6 exact adjacency (6 states, 19 triples, (1+sqrt(29))/2)
    std::vector<uint8_t> adj_h6 = {
        0,1,0,1,0,0,
        1,0,0,0,1,0,
        0,0,0,0,0,1,
        1,0,0,0,0,1,
        0,1,0,0,0,1,
        0,0,1,1,1,0
    };

    // Embed H_6 into n = 6, 7, 8, 9, 10, 12, 16 for warm-started joint (H, E) co-evolution!
    for (int n : {6, 7, 8, 9, 10, 12, 16}) {
        std::vector<uint8_t> init_a(n * n, 0);
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) init_a[i * n + j] = adj_h6[i * 6 + j];
        double t0 = omp_get_wtime();
        int rest = (n <= 10) ? 32 : 24;
        int it = (n <= 10) ? 120000 : 80000;
        CoResult res = run_joint_coevolve_k1(n, init_a, {}, threads, rest, it, 20260201ULL + n);
        printf("  Co-evolved k=1 (n=%2d) | |E|=%4d | EXACT rho = %.6f | [%.2fs] [0-conf OK]\n",
               n, res.sz, res.rho, omp_get_wtime() - t0);
        fflush(stdout);
        if (res.rho > 3.1926) {
            save_co_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k1_coev_n" + std::to_string(n) + ".json",
                         "CoEv_k1_n" + std::to_string(n), n, 1, res);
        }
    }

    // Now test PARTIALLY-UNJOINED H_trie(I_33) (n = 34): warm-started at 3.207534 with H-edge flips ON!
    {
        auto pts = load_i33();
        std::vector<std::vector<int>> states = {{}};
        std::map<std::vector<int>, int> sid; sid[{}] = 0;
        for (const auto& p : pts) { std::vector<int> p1 = {p[0]}; if (!sid.count(p1)) { sid[p1] = (int)states.size(); states.push_back(p1); } }
        for (const auto& p : pts) { std::vector<int> p2 = {p[0], p[1]}; if (!sid.count(p2)) { sid[p2] = (int)states.size(); states.push_back(p2); } }
        int n = (int)states.size();
        std::vector<uint8_t> adj34(n * n, 0);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                if (i == j) continue;
                if (states[i].size() != states[j].size()) adj34[i * n + j] = 1;
                else {
                    bool conf = true;
                    for (size_t t = 0; t < states[i].size(); ++t)
                        if (!c7_conf(states[i][t], states[j][t])) { conf = false; break; }
                    if (!conf) adj34[i * n + j] = 1;
                }
            }
        std::vector<int> E34;
        for (const auto& p : pts) {
            int s1 = sid[{p[0]}], s2 = sid[{p[0], p[1]}];
            E34.push_back((0 * 7 + p[0]) * n + s1);
            E34.push_back((s1 * 7 + p[1]) * n + s2);
            E34.push_back((s2 * 7 + p[2]) * n + 0);
        }
        std::sort(E34.begin(), E34.end());
        E34.erase(std::unique(E34.begin(), E34.end()), E34.end());

        double t0 = omp_get_wtime();
        CoResult res = run_joint_coevolve_k1(n, adj34, E34, threads, 24, 60000, 20260234ULL);
        printf("  Unjoined H_trie(I_33) (n=%2d) | |E|=%4d | EXACT rho = %.6f (seed 3.207534) | [%.2fs] [0-conf OK]\n",
               n, res.sz, res.rho, omp_get_wtime() - t0);
        fflush(stdout);
        if (res.rho > 3.20754) {
            save_co_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k1_unjoined_I33.json",
                         "Unjoined_Htrie_I33", n, 1, res);
        }
    }

    std::cout << "\n================================================================================\n";
    std::cout << "WEDGE D CYCLE 2 — PART 2: LIFTING 6-STATE H_6 TO k = 2 & k = 3 (8 threads)\n";
    std::cout << "Benchmarks: VT_C5(k=2)=10.2885 (3.2076) | Grotzsch(k=2)=10.3243 (3.2131) | k=3: 33.2477 (3.2155)\n";
    std::cout << "================================================================================\n";
    {
        double t0 = omp_get_wtime();
        CoResult r2 = run_fixed_H_general_k(6, adj_h6, 2, threads, 32, 120000, 20260222ULL);
        printf("  H_6 lifted to k=2 (n=6, 1,764v)  | |E|=%4d | EXACT rho = %.6f (rate=%.6f) | [%.2fs] [0-conf OK]\n",
               r2.sz, r2.rho, std::sqrt(r2.rho), omp_get_wtime() - t0);
        fflush(stdout);
        save_co_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_H6_k2.json", "H_6_k2", 6, 2, r2);
    }
    {
        double t0 = omp_get_wtime();
        CoResult r3 = run_fixed_H_general_k(6, adj_h6, 3, threads, 24, 60000, 20260233ULL);
        printf("  H_6 lifted to k=3 (n=6, 12,348v) | |E|=%4d | EXACT rho = %.6f (rate=%.6f) | [%.2fs] [0-conf OK]\n",
               r3.sz, r3.rho, std::cbrt(r3.rho), omp_get_wtime() - t0);
        fflush(stdout);
        save_co_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_H6_k3.json", "H_6_k3", 6, 3, r3);
    }
    return 0;
}
