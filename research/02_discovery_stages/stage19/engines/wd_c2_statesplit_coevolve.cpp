// Wedge D Cycle 2 — Strike 1C: Exact Catalytic State-Splitting (False-Twin Out-Split & True-Twin In-Split)
// + Joint (H, E) Co-Evolution at k = 1 (n = 8..20), k = 2 (warm-started from E^(2) on H_best, n = 8..12),
// AND k = 3 (warm-started from E_k2 o E_k1 on H_best, n = 8..10)!
//
// Exact Theorems Implemented:
//   1. False-Twin Out-Split: split q into q, q' with adj[q,q']=0, partition E_out(q) = A U B, duplicate E_in(q).
//      Preserves soundness & Perron root rho(M) EXACTLY while activating q' with vL(q'), vR(q') > 0!
//   2. True-Twin In-Split: split q into q, q' with adj[q,q']=1, partition E_in(q) = A' U B', duplicate E_out(q).
//      Preserves soundness & Perron root rho(M) EXACTLY AND decouples inputs of q and q'!
//   3. Exact Catalytic Composition: E_1 (on H, C_7^k1) o E_2 (on H, C_7^k2) is 100% sound on H for C_7^(k1+k2)
//      with M(E_1 o E_2) = M(E_1) M(E_2) and NO duplicate triples!
//
// Compile with local TMPDIR, delete ELF binary immediately after run!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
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

struct State {
    int n, k, V;
    double rho;
    std::vector<uint8_t> adj;
    std::vector<int> E; // encoded (u * V + x) * n + v
};

double exact_rho(int n, const std::vector<int>& M) {
    std::vector<double> v(n, 1.0 / std::sqrt((double)n)), w(n);
    for (int st = 0; st < 1200; ++st) {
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

double state_rho(const State& st) {
    std::vector<int> M(st.n * st.n, 0);
    for (int e : st.E) {
        int u = e / (st.V * st.n), v = e % st.n;
        M[u * st.n + v] += 1;
    }
    return exact_rho(st.n, M);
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

bool verify_axiom(const State& st, const C7Pow& G) {
    int n = st.n, V = st.V;
    int m = (int)st.E.size();
    for (int i = 0; i < m; ++i) {
        int e1 = st.E[i], u1 = e1 / (V * n), x1 = (e1 / n) % V, v1 = e1 % n;
        for (int j = i + 1; j < m; ++j) {
            int e2 = st.E[j];
            if (e1 == e2) return false;
            int u2 = e2 / (V * n), x2 = (e2 / n) % V, v2 = e2 % n;
            if ((u1 == u2 || st.adj[u1 * n + u2] == 0) && G.conf_mat[x1 * V + x2]) {
                if (!(v1 != v2 && st.adj[v1 * n + v2] == 0)) return false;
            }
        }
    }
    return true;
}

// Exact False-Twin Out-Split (mode=0) or True-Twin In-Split (mode=1) of state q -> (q, n)
State split_state(const State& src, int q, int mode, std::mt19937_64& rng) {
    int n = src.n, n2 = n + 1, V = src.V;
    State dst;
    dst.n = n2; dst.k = src.k; dst.V = V;
    dst.adj.assign(n2 * n2, 0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            dst.adj[i * n2 + j] = src.adj[i * n + j];
    for (int j = 0; j < n; ++j) {
        if (j == q) continue;
        dst.adj[n * n2 + j] = dst.adj[j * n2 + n] = src.adj[q * n + j];
    }
    dst.adj[q * n2 + n] = dst.adj[n * n2 + q] = (mode == 0) ? 0 : 1;

    if (mode == 0) {
        // False-Twin Out-Split: partition E_out(q) into A (stay at q) and B (move to n), duplicate E_in(q)
        std::vector<int> q_outs;
        for (int e : src.E) if (e / (V * n) == q) q_outs.push_back(e);
        std::shuffle(q_outs.begin(), q_outs.end(), rng);
        int half = std::max(1, (int)q_outs.size() / 2);
        std::vector<uint8_t> to_n(src.E.size(), 0);
        for (size_t i = 0; i < src.E.size(); ++i) {
            int e = src.E[i];
            if (e / (V * n) == q) {
                for (int j = half; j < (int)q_outs.size(); ++j)
                    if (q_outs[j] == e) { to_n[i] = 1; break; }
            }
        }
        for (size_t i = 0; i < src.E.size(); ++i) {
            int e = src.E[i], u = e / (V * n), x = (e / n) % V, v = e % n;
            int u2 = (u == q && to_n[i]) ? n : u;
            if (v != q) {
                dst.E.push_back((u2 * V + x) * n2 + v);
            } else {
                dst.E.push_back((u2 * V + x) * n2 + q);
                dst.E.push_back((u2 * V + x) * n2 + n);
            }
        }
    } else {
        // True-Twin In-Split: partition E_in(q) into A' (enter q) and B' (enter n), duplicate E_out(q)
        std::vector<int> q_ins;
        for (int e : src.E) if (e % n == q) q_ins.push_back(e);
        std::shuffle(q_ins.begin(), q_ins.end(), rng);
        int half = std::max(1, (int)q_ins.size() / 2);
        std::vector<uint8_t> to_n(src.E.size(), 0);
        for (size_t i = 0; i < src.E.size(); ++i) {
            int e = src.E[i];
            if (e % n == q) {
                for (int j = half; j < (int)q_ins.size(); ++j)
                    if (q_ins[j] == e) { to_n[i] = 1; break; }
            }
        }
        for (size_t i = 0; i < src.E.size(); ++i) {
            int e = src.E[i], u = e / (V * n), x = (e / n) % V, v = e % n;
            int v2 = (v == q && to_n[i]) ? n : v;
            if (u != q) {
                dst.E.push_back((u * V + x) * n2 + v2);
            } else {
                dst.E.push_back((q * V + x) * n2 + v2);
                dst.E.push_back((n * V + x) * n2 + v2);
            }
        }
    }
    dst.rho = state_rho(dst);
    return dst;
}

// Multi-step exact splitting from src.n to target_n
State split_to_size(const State& src, int target_n, std::mt19937_64& rng) {
    State cur = src;
    while (cur.n < target_n) {
        // Prefer splitting states with >= 2 out/in transitions
        std::vector<int> deg_out(cur.n, 0), deg_in(cur.n, 0);
        for (int e : cur.E) { deg_out[e / (cur.V * cur.n)]++; deg_in[e % cur.n]++; }
        int mode = (int)(rng() & 1);
        std::vector<int> cands;
        for (int q = 0; q < cur.n; ++q) {
            if ((mode == 0 && deg_out[q] >= 2) || (mode == 1 && deg_in[q] >= 2)) cands.push_back(q);
        }
        if (cands.empty()) {
            mode ^= 1;
            for (int q = 0; q < cur.n; ++q) {
                if ((mode == 0 && deg_out[q] >= 2) || (mode == 1 && deg_in[q] >= 2)) cands.push_back(q);
            }
        }
        int q = cands.empty() ? (int)(rng() % cur.n) : cands[rng() % cands.size()];
        cur = split_state(cur, q, mode, rng);
    }
    return cur;
}

// Exact Catalytic Composition: E_1 (on H, C_7^k1) o E_2 (on H, C_7^k2)
State compose_states(const State& s1, const State& s2) {
    State dst;
    dst.n = s1.n; dst.k = s1.k + s2.k; dst.V = s1.V * s2.V;
    dst.adj = s1.adj;
    int n = s1.n, V1 = s1.V, V2 = s2.V, V12 = dst.V;
    std::vector<std::vector<std::pair<int,int>>> out2(n);
    for (int e : s2.E) {
        int u = e / (V2 * n), x = (e / n) % V2, v = e % n;
        out2[u].push_back({x, v});
    }
    for (int e1 : s1.E) {
        int u = e1 / (V1 * n), x1 = (e1 / n) % V1, mid = e1 % n;
        for (auto [x2, w] : out2[mid]) {
            int x12 = x1 + V1 * x2;
            dst.E.push_back((u * V12 + x12) * n + w);
        }
    }
    dst.rho = state_rho(dst);
    return dst;
}

State run_sa(int n, const C7Pow& G, const State* seed_state, bool allow_h_flips,
             int threads, int restarts, int iters, uint64_t base_seed, double cold_frac = 0.25) {
    int V = G.V;
    int N = n * V * n;
    State gbest{n, G.k, V, 0.0, {}, {}};

    #pragma omp parallel num_threads(threads)
    {
        State lbest{n, G.k, V, 0.0, {}, {}};
        std::vector<uint8_t> adj(n * n);
        std::vector<uint8_t> in_E(N);
        std::vector<int> tcnt(N);
        std::vector<int> M(n * n);
        std::vector<double> vL(n), vR(n), vL2(n), vR2(n);
        std::vector<int> free_list, evict_list, added_list;
        free_list.reserve(std::min(N, 4096));
        evict_list.reserve(256); added_list.reserve(256);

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
            bool warm = (seed_state != nullptr && (double)r >= cold_frac * restarts);
            if (warm) {
                State init = (seed_state->n < n) ? split_to_size(*seed_state, n, rng) : *seed_state;
                adj = init.adj;
                for (int idx : init.E) {
                    if (!in_E[idx] && tcnt[idx] == 0) { add_vtx(idx); cur_sz++; }
                }
                // Perturb 1-2 edges on a newly split state for 50% of warm starts to break symmetry right away!
                if (allow_h_flips && seed_state->n < n && (r & 1)) {
                    int q_new = seed_state->n + (int)(rng() % (n - seed_state->n));
                    int nb = (int)(rng() % n);
                    if (nb != q_new) {
                        adj[q_new * n + nb] ^= 1;
                        adj[nb * n + q_new] ^= 1;
                        // Repair conflicts
                        std::vector<int> act;
                        for (int i = 0; i < N; ++i) if (in_E[i]) act.push_back(i);
                        for (size_t i = 0; i < act.size(); ++i) {
                            int e1 = act[i]; if (!in_E[e1]) continue;
                            int u1 = e1 / (V * n), x1 = (e1 / n) % V, v1 = e1 % n;
                            for (size_t j = i + 1; j < act.size(); ++j) {
                                int e2 = act[j]; if (!in_E[e2]) continue;
                                int u2 = e2 / (V * n), x2 = (e2 / n) % V, v2 = e2 % n;
                                if (!G.conf_mat[x1 * V + x2]) continue;
                                if (!((u1 == u2) || (adj[u1 * n + u2] == 0))) continue;
                                if ((v1 == v2) || (adj[v1 * n + v2] == 1)) {
                                    in_E[e2] = 0; M[u2 * n + v2] -= 1; cur_sz--;
                                }
                            }
                        }
                        rebuild_tcnt();
                    }
                }
                // Fill any free transitions
                std::vector<int> cfree;
                for (int i = 0; i < N; ++i) if (!in_E[i] && tcnt[i] == 0) cfree.push_back(i);
                std::shuffle(cfree.begin(), cfree.end(), rng);
                for (int i : cfree) if (!in_E[i] && tcnt[i] == 0) { add_vtx(i); cur_sz++; }
            } else {
                double pe = 0.30 + 0.40 * U(rng);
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
            fast_rho(n, M.data(), vL.data(), vR.data(), 35);
            if (cur_rho > lbest.rho) {
                lbest.rho = cur_rho; lbest.adj = adj;
                lbest.E.clear();
                for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
            }

            double scale = (G.k == 1) ? 1.0 : ((G.k == 2) ? 3.2 : 10.5);
            double T0 = (warm ? ((r % 3 == 0) ? 0.015 : 0.055) : 0.095) * scale;
            double T1 = 0.00012 * scale;
            double log_rat = std::log(T1 / T0);
            int p_steps = (n <= 12) ? 12 : 16;
            int h_freq = (G.k == 1) ? 15 : 35;

            for (int it = 0; it < iters; ++it) {
                double frac = (double)it / (double)iters;
                double T = T0 * std::exp(log_rat * frac);
                if ((it & 63) == 0) cur_rho = fast_rho(n, M.data(), vL.data(), vR.data(), 24);

                if (allow_h_flips && (it % h_freq) == 0 && frac < 0.94) {
                    bool two_swap = (U(rng) < 0.30);
                    int a1 = (int)(rng() % n), b1 = (int)(rng() % n);
                    if (a1 == b1) continue;
                    int a2 = -1, b2 = -1;
                    if (two_swap) {
                        a2 = a1; b2 = (int)(rng() % n);
                        if (b2 == a1 || b2 == b1 || adj[a2 * n + b2] == adj[a1 * n + b1]) two_swap = false;
                    }
                    auto save_inE = in_E; auto save_tcnt = tcnt; auto save_M = M; int save_sz = cur_sz;
                    adj[a1 * n + b1] ^= 1; adj[b1 * n + a1] ^= 1;
                    if (two_swap) { adj[a2 * n + b2] ^= 1; adj[b2 * n + a2] ^= 1; }

                    std::vector<int> active;
                    active.reserve(cur_sz);
                    for (int i = 0; i < N; ++i) if (in_E[i]) active.push_back(i);

                    for (size_t i = 0; i < active.size(); ++i) {
                        int e1 = active[i]; if (!in_E[e1]) continue;
                        int u1 = e1 / (V * n), x1 = (e1 / n) % V, v1 = e1 % n;
                        for (size_t j = i + 1; j < active.size(); ++j) {
                            int e2 = active[j]; if (!in_E[e2]) continue;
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
                        add_vtx(best_f); cur_sz++;
                    }
                    vL2 = vL; vR2 = vR;
                    double new_rho = fast_rho(n, M.data(), vL2.data(), vR2.data(), p_steps + 6);
                    double delta = new_rho - cur_rho;
                    if (delta >= -1e-12 || U(rng) < std::exp(delta / T)) {
                        cur_rho = new_rho; vL = vL2; vR = vR2;
                        if (cur_rho > lbest.rho + 1e-6) {
                            double ex = exact_rho(n, M);
                            if (ex > lbest.rho) {
                                lbest.rho = ex; lbest.adj = adj;
                                lbest.E.clear();
                                for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
                            }
                        }
                    } else {
                        adj[a1 * n + b1] ^= 1; adj[b1 * n + a1] ^= 1;
                        if (two_swap) { adj[a2 * n + b2] ^= 1; adj[b2 * n + a2] ^= 1; }
                        in_E = save_inE; tcnt = save_tcnt; M = save_M; cur_sz = save_sz;
                    }
                    continue;
                }

                // Transition move in E
                int max_tc = (frac < 0.35) ? 3 : 2;
                int pick = -1;
                double best_sc = -1e18;
                int samples = (G.k == 3) ? 64 : 48;
                for (int s = 0; s < samples; ++s) {
                    int c = (int)(rng() % (uint64_t)N);
                    if (in_E[c]) continue;
                    int tc = tcnt[c];
                    if (tc > max_tc && s < samples - 8) continue;
                    double sc = (vL[c / (V * n)] * vR[c % n] + 1e-4) / (tc + 0.18) * (0.65 + 0.7 * U(rng));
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
                            lbest.rho = ex; lbest.adj = adj;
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
    if (!verify_axiom(gbest, G)) {
        std::cerr << "AXIOM FAIL n=" << n << " k=" << G.k << "\n";
        std::exit(1);
    }
    return gbest;
}

void save_json(const std::string& path, const std::string& name, const State& st) {
    std::ofstream f(path);
    f << std::setprecision(15);
    f << "{\n  \"name\": \"" << name << "\",\n  \"n\": " << st.n << ",\n  \"k\": " << st.k << ",\n";
    f << "  \"rho\": " << st.rho << ",\n  \"rate\": " << std::pow(st.rho, 1.0 / st.k) << ",\n";
    f << "  \"size\": " << st.E.size() << ",\n  \"adj\": [";
    for (int i = 0; i < st.n; ++i) {
        if (i) f << ",";
        f << "[";
        for (int j = 0; j < st.n; ++j) { if (j) f << ","; f << (int)st.adj[i * st.n + j]; }
        f << "]";
    }
    f << "],\n  \"triples\": [";
    for (size_t i = 0; i < st.E.size(); ++i) {
        int e = st.E[i], u = e / (st.V * st.n), x = (e / st.n) % st.V, v = e % st.n;
        if (i) f << ",";
        f << "[" << u << "," << x << "," << v << "]";
    }
    f << "]\n}\n";
}

State load_h8_minimal() {
    State st; st.n = 8; st.k = 1; st.V = 7;
    st.adj = {
        0,1,1,0,0,1,0,0,
        1,0,0,1,1,1,1,0,
        1,0,0,0,0,1,0,1,
        0,1,0,0,1,0,1,1,
        0,1,0,1,0,0,0,1,
        1,1,1,0,0,0,0,0,
        0,1,0,1,0,0,0,0,
        0,0,1,1,1,0,0,0
    };
    const int tr[][3] = {
        {0,0,4},{0,0,6},{0,2,4},{1,0,7},{1,2,7},{1,3,0},{1,4,4},{1,4,6},{1,5,2},{1,6,1},
        {2,1,1},{3,1,2},{3,3,0},{3,3,6},{3,4,7},{3,5,1},{3,6,2},{4,1,2},{4,3,6},{5,0,3},
        {5,2,4},{6,3,5},{6,4,7},{6,5,1},{6,6,2},{7,1,0},{7,2,6}
    };
    for (auto& t : tr) st.E.push_back((t[0] * 7 + t[1]) * 8 + t[2]);
    st.rho = state_rho(st);
    return st;
}

int main() {
    int threads = 4;
    std::cout << "================================================================================\n";
    std::cout << "WEDGE D CYCLE 2 — EXACT STATE-SPLITTING + JOINT (H, E) CO-EVOLUTION (k=1,2,3)\n";
    std::cout << "================================================================================\n";
    std::cout << std::flush;

    C7Pow G1, G2, G3;
    G1.init(1); G2.init(2); G3.init(3);

    State h8 = load_h8_minimal();
    if (!verify_axiom(h8, G1)) { std::cerr << "H8 BAD!\n"; return 1; }
    printf("  [Seed H_8] n=8, |E|=27, EXACT rho = %.12f [0-conf OK]\n", h8.rho);

    // Verify exact State-Splitting Lemma numerically right now!
    {
        std::mt19937_64 trng(42);
        State sf = split_state(h8, 1, 0, trng);
        State st = split_state(h8, 1, 1, trng);
        bool ok_f = verify_axiom(sf, G1) && std::abs(sf.rho - h8.rho) < 1e-10;
        bool ok_t = verify_axiom(st, G1) && std::abs(st.rho - h8.rho) < 1e-10;
        printf("  [Lemma Check] False-Twin Out-Split: n=9, |E|=%zu, rho=%.12f [%s]\n",
               sf.E.size(), sf.rho, ok_f ? "EXACT PASS" : "FAIL");
        printf("  [Lemma Check] True-Twin In-Split:   n=9, |E|=%zu, rho=%.12f [%s]\n",
               st.E.size(), st.rho, ok_t ? "EXACT PASS" : "FAIL");
        if (!ok_f || !ok_t) return 1;
    }

    // -------------------------------------------------------------------------
    // STAGE A: k = 1 STATE-SPLITTING + JOINT CO-EVOLUTION LADDER (n = 9..20)
    // -------------------------------------------------------------------------
    std::cout << "\n--- STAGE A: k = 1 STATE-SPLITTING CO-EVOLUTION LADDER ---\n" << std::flush;
    State champ_k1 = h8;
    const int k1_ns[] = {9, 10, 11, 12, 14, 16, 20};
    const int k1_restarts[] = {48, 48, 48, 48, 40, 36, 32};
    const int k1_iters[] = {45000, 45000, 45000, 45000, 36000, 32000, 26000};
    for (int idx = 0; idx < 7; ++idx) {
        int n = k1_ns[idx];
        double t0 = omp_get_wtime();
        State res = run_sa(n, G1, &champ_k1, true, threads, k1_restarts[idx], k1_iters[idx], 202600 + idx * 97, 0.30);
        double dt = omp_get_wtime() - t0;
        bool beat = (res.rho > champ_k1.rho + 1e-9);
        printf("  [k=1 Split-CoEv n=%2d] |E|=%3zu | EXACT rho = %.12f %s [%.2fs]\n",
               n, res.E.size(), res.rho, beat ? "** NEW k=1 RECORD! **" : "(<= champ)", dt);
        fflush(stdout);
        if (beat) {
            champ_k1 = res;
            save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k1_best.json",
                      "k1_split_champ_n" + std::to_string(n), champ_k1);
        }
    }

    // -------------------------------------------------------------------------
    // STAGE B: k = 2 WARM-STARTED FROM EXACT E^(2) ON H_8 (AND champ_k1!)
    // -------------------------------------------------------------------------
    std::cout << "\n--- STAGE B: k = 2 WARM-STARTED FROM EXACT E^(2) (Beats Grotzsch 10.3243 at t=0!) ---\n" << std::flush;
    State h8_sq = compose_states(h8, h8);
    if (!verify_axiom(h8_sq, G2)) { std::cerr << "H8^2 AXIOM FAIL!\n"; return 1; }
    printf("  [Exact Compose H_8^(2)] n=8, |E|=%zu, rho=%.10f (rate=%.10f) [0-conf OK]\n",
           h8_sq.E.size(), h8_sq.rho, std::sqrt(h8_sq.rho));
    fflush(stdout);

    // 1) Fixed H_8 at k = 2 (unlocking non-factorable C_7^2 codewords on 8 states!)
    double t0 = omp_get_wtime();
    State k2_fixed_h8 = run_sa(8, G2, &h8_sq, false, threads, 40, 50000, 303001, 0.0);
    double dt = omp_get_wtime() - t0;
    printf("  [k=2 Fixed H_8  n= 8] |E|=%4zu | rho = %.10f | rate = %.10f [%.2fs]\n",
           k2_fixed_h8.E.size(), k2_fixed_h8.rho, std::sqrt(k2_fixed_h8.rho), dt);
    fflush(stdout);

    State champ_k2 = k2_fixed_h8;
    save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k2_best.json",
              "k2_H8_unlocked", champ_k2);

    // If champ_k1 improved over H_8, also test champ_k1^(2)!
    if (champ_k1.rho > h8.rho + 1e-9 && champ_k1.n <= 12) {
        State ck_sq = compose_states(champ_k1, champ_k1);
        if (!verify_axiom(ck_sq, G2)) { std::cerr << "champ_k1^2 FAIL!\n"; return 1; }
        double t1 = omp_get_wtime();
        State k2_ck = run_sa(champ_k1.n, G2, &ck_sq, false, threads, 32, 35000, 303099, 0.0);
        printf("  [k=2 Fixed k1*  n=%2d] |E|=%4zu | rho = %.10f | rate = %.10f [%.2fs]\n",
               champ_k1.n, k2_ck.E.size(), k2_ck.rho, std::sqrt(k2_ck.rho), omp_get_wtime() - t1);
        fflush(stdout);
        if (k2_ck.rho > champ_k2.rho) {
            champ_k2 = k2_ck;
            save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k2_best.json",
                      "k2_k1champ_unlocked", champ_k2);
        }
    }

    // 2) Joint (H, E) State-Splitting Co-Evolution at k = 2 for n = 8, 9, 10, 12!
    const int k2_ns[] = {8, 9, 10, 12};
    const int k2_iters[] = {24000, 20000, 18000, 14000};
    for (int idx = 0; idx < 4; ++idx) {
        int n = k2_ns[idx];
        if (n < champ_k2.n) continue;
        double ts = omp_get_wtime();
        State res = run_sa(n, G2, &champ_k2, true, threads, 24, k2_iters[idx], 404000 + idx * 71, 0.0);
        printf("  [k=2 Split-CoEv n=%2d] |E|=%4zu | rho = %.10f | rate = %.10f %s [%.2fs]\n",
               n, res.E.size(), res.rho, std::sqrt(res.rho),
               (res.rho > champ_k2.rho + 1e-8) ? "** NEW k=2 RECORD! **" : "", omp_get_wtime() - ts);
        fflush(stdout);
        if (res.rho > champ_k2.rho + 1e-8) {
            champ_k2 = res;
            save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k2_best.json",
                      "k2_split_coev_n" + std::to_string(n), champ_k2);
        }
    }

    // -------------------------------------------------------------------------
    // STAGE C: k = 3 WARM-STARTED FROM (H_8, E_k2_H8 o E_k1_H8) ON 8 STATES!
    // -------------------------------------------------------------------------
    std::cout << "\n--- STAGE C: k = 3 WARM-STARTED ON H_8 (8 states, 21,952v, Target: Grotzsch=33.2477, k6=33.511) ---\n" << std::flush;
    State h8_k3_seed = compose_states(k2_fixed_h8, h8);
    if (!verify_axiom(h8_k3_seed, G3)) { std::cerr << "H8_k3 seed AXIOM FAIL!\n"; return 1; }
    printf("  [Exact Compose H_8 k2 o k1] n=8, |E|=%zu, rho=%.10f (rate=%.10f) [0-conf OK]\n",
           h8_k3_seed.E.size(), h8_k3_seed.rho, std::cbrt(h8_k3_seed.rho));
    fflush(stdout);

    double tk3 = omp_get_wtime();
    State k3_h8 = run_sa(8, G3, &h8_k3_seed, false, threads, 16, 40000, 505001, 0.0);
    printf("  [k=3 Fixed H_8  n= 8] |E|=%4zu | rho = %.10f | rate = %.10f [%.2fs]\n",
           k3_h8.E.size(), k3_h8.rho, std::cbrt(k3_h8.rho), omp_get_wtime() - tk3);
    fflush(stdout);
    save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k3_best.json",
              "k3_H8_unlocked", k3_h8);

    return 0;
}
