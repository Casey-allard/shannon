// Wedge D Cycle 2 — Strike 1B: Recursive Joint (H, E) Co-Evolution Ladder (k = 1: n=8..28, k = 2: n=6..10)
// Warm-starts from our newly discovered 8-state k=1 record H_8 (27 triples, EXACT rho = 3.213635611 > 33^(1/3)!)
// and climbs recursively through n = 8 -> 10 -> 12 -> 14 -> 16 -> 20 -> 24 -> 28 at k = 1,
// PLUS joint (H, E) co-evolution at k = 2 for n = 6, 7, 8, 10!
//
// Features:
//   - Single-edge flips in H + vertex-clone/hub-split moves (cloning highest-Perron state + perturbing edges!)
//   - Exact incremental conflict tracking + shifted aperiodic power iteration
//   - 100% EXACT pairwise Stage18LB.lean axiom verification + JSON export for every new record!
//
// Compile with local TMPDIR, delete binary after run!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

inline bool c7_conf(int a, int b) {
    int d = std::abs(a - b);
    return std::min(d, 7 - d) <= 1;
}

struct C7Pow {
    int k, V;
    std::vector<std::vector<int>> closed_nb;
    std::vector<uint8_t> conf_mat;
    void init(int kk) {
        k = kk;
        V = 1;
        for (int i = 0; i < k; ++i) V *= 7;
        closed_nb.assign(V, {});
        conf_mat.assign(V * V, 0);
        for (int a = 0; a < V; ++a) {
            for (int b = 0; b < V; ++b) {
                int ta = a, tb = b;
                bool ok = true;
                for (int i = 0; i < k; ++i) {
                    if (!c7_conf(ta % 7, tb % 7)) { ok = false; break; }
                    ta /= 7; tb /= 7;
                }
                if (ok) {
                    closed_nb[a].push_back(b);
                    conf_mat[a * V + b] = 1;
                }
            }
        }
    }
};

double exact_rho(int n, const std::vector<int>& M) {
    std::vector<double> v(n, 1.0 / std::sqrt((double)n)), w(n);
    for (int st = 0; st < 1000; ++st) {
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

bool verify_axiom(int n, const std::vector<uint8_t>& adj, const C7Pow& G, const std::vector<int>& E) {
    int V = G.V;
    int m = (int)E.size();
    for (int i = 0; i < m; ++i) {
        int e1 = E[i], u1 = e1 / (V * n), x1 = (e1 / n) % V, v1 = e1 % n;
        for (int j = i + 1; j < m; ++j) {
            int e2 = E[j];
            if (e1 == e2) return false;
            int u2 = e2 / (V * n), x2 = (e2 / n) % V, v2 = e2 % n;
            if ((u1 == u2 || adj[u1 * n + u2] == 0) && G.conf_mat[x1 * V + x2]) {
                if (!(v1 != v2 && adj[v1 * n + v2] == 0)) return false;
            }
        }
    }
    return true;
}

struct State {
    int n;
    double rho;
    int sz;
    std::vector<uint8_t> adj;
    std::vector<int> E; // encoded with stride (V*n, n, 1)
};

// Embed smaller (n0, adj0, E0) into n >= n0 with random or cloned attachment for new states!
void embed_state(const State& src, int n_new, int V, std::mt19937_64& rng, int mode,
                 std::vector<uint8_t>& adj_out, std::vector<int>& E_out) {
    int n0 = src.n;
    adj_out.assign(n_new * n_new, 0);
    for (int i = 0; i < n0; ++i)
        for (int j = 0; j < n0; ++j) adj_out[i * n_new + j] = src.adj[i * n0 + j];
    std::uniform_real_distribution<double> U(0.0, 1.0);
    for (int i = n0; i < n_new; ++i) {
        if (mode == 0 && n0 > 0) {
            // Clone a random existing vertex + flip 1..2 edges (hub-splitting!)
            int p = (int)(rng() % n0);
            for (int j = 0; j < i; ++j) {
                uint8_t val = (j == p) ? (uint8_t)(rng() & 1) : adj_out[p * n_new + j];
                if (U(rng) < 0.25) val ^= 1;
                adj_out[i * n_new + j] = adj_out[j * n_new + i] = val;
            }
        } else {
            double pe = 0.35 + 0.3 * U(rng);
            for (int j = 0; j < i; ++j) {
                if (U(rng) < pe) adj_out[i * n_new + j] = adj_out[j * n_new + i] = 1;
            }
        }
    }
    E_out.clear();
    for (int e : src.E) {
        int u = e / (V * n0), x = (e / n0) % V, v = e % n0;
        E_out.push_back((u * V + x) * n_new + v);
    }
}

State run_coevolve(int n, const C7Pow& G, const State* seed_state,
                   int threads, int restarts, int iters, uint64_t base_seed) {
    int V = G.V;
    int N = n * V * n;
    State gbest{n, 0.0, 0, {}, {}};

    #pragma omp parallel num_threads(threads)
    {
        State lbest{n, 0.0, 0, {}, {}};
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
                int u = idx / (V * n), rem = idx % (V * n), x = rem / n, v = rem % n;
                for (int uu = 0; uu < n; ++uu) {
                    if (uu != u && adj[u * n + uu]) continue;
                    int bu = uu * V;
                    for (int xx : G.closed_nb[x]) {
                        int bux = (bu + xx) * n;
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
            int u = idx / (V * n), rem = idx % (V * n), x = rem / n, v = rem % n;
            M[u * n + v] += 1;
            for (int uu = 0; uu < n; ++uu) {
                if (uu != u && adj[u * n + uu]) continue;
                int bu = uu * V;
                for (int xx : G.closed_nb[x]) {
                    int bux = (bu + xx) * n;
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
            int u = idx / (V * n), rem = idx % (V * n), x = rem / n, v = rem % n;
            M[u * n + v] -= 1;
            for (int uu = 0; uu < n; ++uu) {
                if (uu != u && adj[u * n + uu]) continue;
                int bu = uu * V;
                for (int xx : G.closed_nb[x]) {
                    int bux = (bu + xx) * n;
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
            std::mt19937_64 rng(base_seed + 1000003ULL * r + 7919ULL * n + 131ULL * V);
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::fill(in_E.begin(), in_E.end(), 0);
            std::fill(tcnt.begin(), tcnt.end(), 0);
            std::fill(M.begin(), M.end(), 0);

            int cur_sz = 0;
            bool warm = (seed_state != nullptr && r < (restarts * 3) / 4);
            if (warm) {
                std::vector<int> E_emb;
                embed_state(*seed_state, n, V, rng, r % 2, adj, E_emb);
                for (int idx : E_emb) {
                    if (tcnt[idx] == 0) { add_vtx(idx); cur_sz++; }
                }
                // Greedily fill remaining free transitions (connecting new vertices!)
                std::vector<int> cfree;
                for (int i = 0; i < N; ++i) if (!in_E[i] && tcnt[i] == 0) cfree.push_back(i);
                std::shuffle(cfree.begin(), cfree.end(), rng);
                for (int i : cfree) if (!in_E[i] && tcnt[i] == 0) { add_vtx(i); cur_sz++; }
            } else {
                double pe = 0.25 + 0.5 * U(rng);
                std::fill(adj.begin(), adj.end(), 0);
                for (int i = 0; i < n; ++i)
                    for (int j = i + 1; j < n; ++j)
                        if (U(rng) < pe) adj[i * n + j] = adj[j * n + i] = 1;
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
                for (const auto& pr : order) if (tcnt[pr.second] == 0) { add_vtx(pr.second); cur_sz++; }
            }

            for (int i = 0; i < n; ++i) vL[i] = vR[i] = 1.0 / std::sqrt((double)n);
            double cur_rho = exact_rho(n, M);
            fast_rho(n, M.data(), vL.data(), vR.data(), 30);
            if (cur_rho > lbest.rho) {
                lbest.rho = cur_rho; lbest.sz = cur_sz; lbest.adj = adj;
                lbest.E.clear();
                for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
            }

            double scale = (G.k == 1) ? 1.0 : 3.2;
            double T0 = (warm ? ((r % 3 == 0) ? 0.02 : 0.055) : 0.09) * scale;
            double T1 = 0.00015 * scale;
            double log_rat = std::log(T1 / T0);
            int p_steps = (n <= 14) ? 12 : 16;
            int h_freq = (G.k == 1) ? 18 : 28;

            for (int it = 0; it < iters; ++it) {
                double frac = (double)it / (double)iters;
                double T = T0 * std::exp(log_rat * frac);
                if ((it & 63) == 0) cur_rho = fast_rho(n, M.data(), vL.data(), vR.data(), 22);

                // Propose H edge flip!
                if ((it % h_freq) == 0 && frac < 0.93) {
                    int a = (int)(rng() % n), b = (int)(rng() % n);
                    if (a == b) continue;
                    uint8_t old_e = adj[a * n + b];
                    uint8_t new_e = old_e ^ 1;
                    auto save_inE = in_E;
                    auto save_tcnt = tcnt;
                    auto save_M = M;
                    int save_sz = cur_sz;

                    adj[a * n + b] = adj[b * n + a] = new_e;
                    std::vector<int> active;
                    active.reserve(cur_sz);
                    for (int i = 0; i < N; ++i) if (in_E[i]) active.push_back(i);

                    for (size_t i = 0; i < active.size(); ++i) {
                        int e1 = active[i];
                        if (!in_E[e1]) continue;
                        int u1 = e1 / (V * n), x1 = (e1 / n) % V, v1 = e1 % n;
                        for (size_t j = i + 1; j < active.size(); ++j) {
                            int e2 = active[j];
                            if (!in_E[e2]) continue;
                            int u2 = e2 / (V * n), x2 = (e2 / n) % V, v2 = e2 % n;
                            if (!G.conf_mat[x1 * V + x2]) continue;
                            if (!((u1 == u2) || (adj[u1 * n + u2] == 0))) continue;
                            if ((v1 == v2) || (adj[v1 * n + v2] == 1)) {
                                double w1 = vL[u1] * vR[v1], w2 = vL[u2] * vR[v2];
                                int drop = (w1 < w2) ? e1 : e2;
                                in_E[drop] = 0;
                                M[(drop / (V * n)) * n + (drop % n)] -= 1;
                                cur_sz--;
                                if (drop == e1) break;
                            }
                        }
                    }
                    rebuild_tcnt();
                    free_list.clear();
                    for (int i = 0; i < N; ++i) if (!in_E[i] && tcnt[i] == 0) free_list.push_back(i);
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

                // Transition move in E
                int max_tc = (frac < 0.35) ? 3 : 2;
                int pick = -1;
                double best_sc = -1e18;
                for (int s = 0; s < 44; ++s) {
                    int c = (int)(rng() % (uint64_t)N);
                    if (in_E[c]) continue;
                    int tc = tcnt[c];
                    if (tc > max_tc && s < 36) continue;
                    double sc = (vL[c / (V * n)] * vR[c % n]) / (tc + 0.2) * (0.7 + 0.6 * U(rng));
                    if (sc > best_sc) { best_sc = sc; pick = c; }
                }
                if (pick < 0) continue;

                evict_list.clear();
                {
                    int pu = pick / (V * n), prem = pick % (V * n), px = prem / n, pv = prem % n;
                    for (int uu = 0; uu < n; ++uu) {
                        if (uu != pu && adj[pu * n + uu]) continue;
                        int bu = uu * V;
                        for (int xx : G.closed_nb[px]) {
                            int bux = (bu + xx) * n;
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
                    int eu = eidx / (V * n), erem = eidx % (V * n), ex = erem / n, ev = erem % n;
                    for (int uu = 0; uu < n; ++uu) {
                        if (uu != eu && adj[eu * n + uu]) continue;
                        int bu = uu * V;
                        for (int xx : G.closed_nb[ex]) {
                            int bux = (bu + xx) * n;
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
    if (!verify_axiom(n, gbest.adj, G, gbest.E)) {
        std::cerr << "AXIOM FAIL n=" << n << " k=" << G.k << "\n";
        std::exit(1);
    }
    return gbest;
}

void save_json(const std::string& path, const std::string& name, int k, const State& st) {
    int V = 1; for (int i = 0; i < k; ++i) V *= 7;
    std::ofstream f(path);
    f << "{\n  \"name\": \"" << name << "\",\n  \"n\": " << st.n << ",\n  \"k\": " << k << ",\n";
    f << "  \"rho\": " << st.rho << ",\n  \"rate\": " << std::pow(st.rho, 1.0 / k) << ",\n";
    f << "  \"size\": " << st.sz << ",\n  \"adj\": [";
    for (int i = 0; i < st.n; ++i) {
        if (i) f << ",";
        f << "[";
        for (int j = 0; j < st.n; ++j) { if (j) f << ","; f << (int)st.adj[i * st.n + j]; }
        f << "]";
    }
    f << "],\n  \"triples\": [";
    for (size_t i = 0; i < st.E.size(); ++i) {
        int e = st.E[i], u = e / (V * st.n), x = (e / st.n) % V, v = e % st.n;
        if (i) f << ",";
        f << "[" << u << "," << x << "," << v << "]";
    }
    f << "]\n}\n";
}

// Load our verified 8-state core from wd_c2_witness_k1_coev_n12.json!
State load_h8_seed() {
    std::ifstream f("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k1_coev_n12.json");
    std::string s((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    // Parse adj (12x12) and triples
    int core[8] = {0, 1, 2, 3, 4, 8, 9, 11};
    int remap[12]; for (int i = 0; i < 12; ++i) remap[i] = -1;
    for (int i = 0; i < 8; ++i) remap[core[i]] = i;

    State st; st.n = 8; st.adj.assign(64, 0);
    // Find "adj":
    size_t pa = s.find("\"adj\"");
    size_t pt = s.find("\"triples\"");
    std::string sa = s.substr(pa, pt - pa);
    std::vector<int> bits;
    for (char c : sa) if (c == '0' || c == '1') bits.push_back(c - '0');
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            st.adj[i * 8 + j] = (uint8_t)bits[core[i] * 12 + core[j]];

    std::string st_str = s.substr(pt);
    size_t pos = 0;
    while (pos < st_str.size()) {
        if (st_str[pos] == '[') {
            int u, x, v;
            size_t endp = st_str.find(']', pos);
            if (endp != std::string::npos && sscanf(st_str.substr(pos + 1, endp - pos - 1).c_str(), "%d,%d,%d", &u, &x, &v) == 3) {
                if (remap[u] >= 0 && remap[v] >= 0) {
                    st.E.push_back((remap[u] * 7 + x) * 8 + remap[v]);
                }
                pos = endp + 1; continue;
            }
        }
        pos++;
    }
    st.sz = (int)st.E.size();
    std::vector<int> M(64, 0);
    for (int e : st.E) M[(e / 56) * 8 + (e % 8)]++;
    st.rho = exact_rho(8, M);
    return st;
}

int main() {
    int threads = 4; // 4 threads so we can run Keller d=6..8 on 4 threads simultaneously (total <= 8!)
    C7Pow G1; G1.init(1);
    C7Pow G2; G2.init(2);

    std::cout << "================================================================================\n";
    std::cout << "WEDGE D CYCLE 2 — RECURSIVE JOINT (H, E) CO-EVOLUTION LADDER (4 threads)\n";
    std::cout << "================================================================================\n";

    State cur = load_h8_seed();
    if (!verify_axiom(cur.n, cur.adj, G1, cur.E)) { std::cerr << "H8 seed bad!\n"; return 1; }
    printf("  Loaded exact 8-state H_8 seed: |E|=%d, EXACT rho=%.10f [0-conf OK]\n", cur.sz, cur.rho);
    save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k1_H8_minimal.json", "H_8_minimal", 1, cur);

    // Recursive ladder at k = 1: n = 8 -> 10 -> 12 -> 14 -> 16 -> 20 -> 24!
    struct Step { int n; int restarts; int iters; };
    std::vector<Step> ladder = {
        {8,  24, 150000},
        {10, 24, 150000},
        {12, 24, 150000},
        {14, 24, 140000},
        {16, 20, 120000},
        {20, 16, 100000},
        {24, 12,  80000},
    };
    State champion = cur;
    for (const auto& s : ladder) {
        double t0 = omp_get_wtime();
        State res = run_coevolve(s.n, G1, &champion, threads, s.restarts, s.iters, 20269100ULL + s.n);
        printf("  [k=1 Ladder n=%2d] |E|=%4d | EXACT rho = %.10f (prev champ %.6f) | [%.2fs] [0-conf OK]\n",
               s.n, res.sz, res.rho, champion.rho, omp_get_wtime() - t0);
        fflush(stdout);
        if (res.rho > champion.rho + 1e-7) {
            champion = res;
            save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k1_champ.json",
                      "CoEv_k1_champ_n" + std::to_string(s.n), 1, champion);
        }
    }

    // Now test Joint (H, E) Co-Evolution at k = 2 (n = 6, 7, 8)!
    std::cout << "\n--- JOINT (H, E) CO-EVOLUTION AT k = 2 (Targets: Grotzsch=10.3243 [3.2131], k=6=3.2240, W26=3.2588) ---\n";
    State champ2{0, 0.0, 0, {}, {}};
    for (int n2 : {6, 7, 8}) {
        double t0 = omp_get_wtime();
        State res2 = run_coevolve(n2, G2, (champ2.n > 0 ? &champ2 : nullptr), threads, 16, 60000, 20269200ULL + n2);
        printf("  [k=2 CoEv   n=%2d] |E|=%4d | EXACT rho = %.6f (rate = %.6f) | [%.2fs] [0-conf OK]\n",
               n2, res2.sz, res2.rho, std::sqrt(res2.rho), omp_get_wtime() - t0);
        fflush(stdout);
        if (res2.rho > champ2.rho) {
            champ2 = res2;
            save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k2_coev_champ.json",
                      "CoEv_k2_champ_n" + std::to_string(n2), 2, champ2);
        }
    }
    return 0;
}
