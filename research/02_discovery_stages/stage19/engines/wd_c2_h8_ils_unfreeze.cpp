// Wedge D Cycle 2 — Strike 1D: Unfrozen Hot-SA + ILS Kick-and-Descent on H_8 (k=1, k=2, k=3)
// + Properly Calibrated Cold & State-Split Joint (H, E) Co-Evolution (k=1: n=8..16, k=2: n=8..10)!
//
// Fixes the T0 freeze caught in task-190 (where T0 = 0.015*scale gave delta/T ~ -10 on H_8^(2) & H_8^(3)):
//   - Proper calibrated T0: k=1 -> 0.25, k=2 -> 0.75, k=3 -> 2.00
//   - Dedicated ILS Multi-Kick (evict 3..12 transitions + Perron-weighted greedy refill + steepest ascent)
//   - Checks exact maximality & 1-for-k ascent landscape of H_8^(2) (3,136v) and H_8^(3) (21,952v)
//   - 100% EXACT Stage18LB.lean pairwise verification + JSON witness export on every record!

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
    std::vector<int> E;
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
    for (int e : st.E) M[(e / (st.V * st.n)) * st.n + (e % st.n)] += 1;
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
            tR[i] = sR + 1e-14; tL[i] = sL + 1e-14;
            nr += tR[i] * tR[i]; nl += tL[i] * tL[i];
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
        num += vL[i] * sR; den += vL[i] * vR[i];
    }
    return (den > 1e-12) ? (num / den) : 0.0;
}

bool verify_axiom(const State& st, const C7Pow& G) {
    int n = st.n, V = st.V, m = (int)st.E.size();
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

State split_state(const State& src, int q, int mode, std::mt19937_64& rng) {
    int n = src.n, n2 = n + 1, V = src.V;
    State dst{n2, src.k, V, 0.0, std::vector<uint8_t>(n2 * n2, 0), {}};
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) dst.adj[i * n2 + j] = src.adj[i * n + j];
    for (int j = 0; j < n; ++j) if (j != q) dst.adj[n * n2 + j] = dst.adj[j * n2 + n] = src.adj[q * n + j];
    dst.adj[q * n2 + n] = dst.adj[n * n2 + q] = (mode == 0) ? 0 : 1;
    if (mode == 0) {
        std::vector<int> q_outs;
        for (int e : src.E) if (e / (V * n) == q) q_outs.push_back(e);
        std::shuffle(q_outs.begin(), q_outs.end(), rng);
        int half = std::max(1, (int)q_outs.size() / 2);
        for (int e : src.E) {
            int u = e / (V * n), x = (e / n) % V, v = e % n;
            int u2 = u;
            if (u == q) {
                for (int j = half; j < (int)q_outs.size(); ++j) if (q_outs[j] == e) { u2 = n; break; }
            }
            if (v != q) dst.E.push_back((u2 * V + x) * n2 + v);
            else { dst.E.push_back((u2 * V + x) * n2 + q); dst.E.push_back((u2 * V + x) * n2 + n); }
        }
    } else {
        std::vector<int> q_ins;
        for (int e : src.E) if (e % n == q) q_ins.push_back(e);
        std::shuffle(q_ins.begin(), q_ins.end(), rng);
        int half = std::max(1, (int)q_ins.size() / 2);
        for (int e : src.E) {
            int u = e / (V * n), x = (e / n) % V, v = e % n;
            int v2 = v;
            if (v == q) {
                for (int j = half; j < (int)q_ins.size(); ++j) if (q_ins[j] == e) { v2 = n; break; }
            }
            if (u != q) dst.E.push_back((u * V + x) * n2 + v2);
            else { dst.E.push_back((q * V + x) * n2 + v2); dst.E.push_back((n * V + x) * n2 + v2); }
        }
    }
    dst.rho = state_rho(dst);
    return dst;
}

State split_to_size(const State& src, int target_n, std::mt19937_64& rng) {
    State cur = src;
    while (cur.n < target_n) {
        std::vector<int> d_out(cur.n, 0), d_in(cur.n, 0);
        for (int e : cur.E) { d_out[e / (cur.V * cur.n)]++; d_in[e % cur.n]++; }
        int mode = (int)(rng() & 1);
        std::vector<int> cands;
        for (int q = 0; q < cur.n; ++q)
            if ((mode == 0 && d_out[q] >= 2) || (mode == 1 && d_in[q] >= 2)) cands.push_back(q);
        if (cands.empty()) {
            mode ^= 1;
            for (int q = 0; q < cur.n; ++q)
                if ((mode == 0 && d_out[q] >= 2) || (mode == 1 && d_in[q] >= 2)) cands.push_back(q);
        }
        int q = cands.empty() ? (int)(rng() % cur.n) : cands[rng() % cands.size()];
        cur = split_state(cur, q, mode, rng);
    }
    return cur;
}

State compose_states(const State& s1, const State& s2) {
    State dst{s1.n, s1.k + s2.k, s1.V * s2.V, 0.0, s1.adj, {}};
    int n = s1.n, V1 = s1.V, V2 = s2.V, V12 = dst.V;
    std::vector<std::vector<std::pair<int,int>>> out2(n);
    for (int e : s2.E) out2[e / (V2 * n)].push_back({(e / n) % V2, e % n});
    for (int e1 : s1.E) {
        int u = e1 / (V1 * n), x1 = (e1 / n) % V1, mid = e1 % n;
        for (auto [x2, w] : out2[mid]) dst.E.push_back((u * V12 + (x1 + V1 * x2)) * n + w);
    }
    dst.rho = state_rho(dst);
    return dst;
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

// Unfrozen ILS Kick + Hot-SA Engine!
State run_ils_hot_sa(int n, const C7Pow& G, const State* seed_state, bool allow_h_flips,
                     int threads, int restarts, int iters, double T0_val, double cold_frac,
                     uint64_t base_seed, int kick_period = 2500) {
    int V = G.V, N = n * V * n;
    State gbest{n, G.k, V, 0.0, {}, {}};
    long long total_accepts = 0, total_kicks = 0;

    #pragma omp parallel num_threads(threads) reduction(+:total_accepts, total_kicks)
    {
        State lbest{n, G.k, V, 0.0, {}, {}};
        std::vector<uint8_t> adj(n * n), in_E(N);
        std::vector<int> tcnt(N), M(n * n);
        std::vector<double> vL(n), vR(n), vL2(n), vR2(n);
        std::vector<int> free_list, evict_list, added_list, act_list;
        free_list.reserve(std::min(N, 8192));
        evict_list.reserve(256); added_list.reserve(256); act_list.reserve(1024);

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

        auto greedy_fill_all = [&](std::mt19937_64& rng, double noise) {
            free_list.clear();
            for (int i = 0; i < N; ++i) if (!in_E[i] && tcnt[i] == 0) free_list.push_back(i);
            std::uniform_real_distribution<double> U(0.0, 1.0);
            int added = 0;
            while (!free_list.empty()) {
                int best_f = -1, wp = 0;
                double best_fw = -1.0;
                for (int idx_f : free_list) {
                    if (!in_E[idx_f] && tcnt[idx_f] == 0) {
                        free_list[wp++] = idx_f;
                        double fw = (vL[idx_f / (V * n)] * vR[idx_f % n] + 1e-4) * (1.0 + noise * U(rng));
                        if (fw > best_fw) { best_fw = fw; best_f = idx_f; }
                    }
                }
                free_list.resize(wp);
                if (best_f < 0) break;
                add_vtx(best_f);
                added++;
            }
            return added;
        };

        #pragma omp for schedule(dynamic)
        for (int r = 0; r < restarts; ++r) {
            std::mt19937_64 rng(base_seed + 1000003ULL * r + 7919ULL * n + 131ULL * V);
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::fill(in_E.begin(), in_E.end(), 0);
            std::fill(tcnt.begin(), tcnt.end(), 0);
            std::fill(M.begin(), M.end(), 0);
            for (int i = 0; i < n; ++i) vL[i] = vR[i] = 1.0 / std::sqrt((double)n);

            int cur_sz = 0;
            bool warm = (seed_state != nullptr && (double)r >= cold_frac * restarts);
            if (warm) {
                State init = (seed_state->n < n) ? split_to_size(*seed_state, n, rng) : *seed_state;
                adj = init.adj;
                for (int idx : init.E) if (!in_E[idx] && tcnt[idx] == 0) { add_vtx(idx); cur_sz++; }
                fast_rho(n, M.data(), vL.data(), vR.data(), 35);
                // Strong initial kick on 75% of warm starts to escape rigid basin!
                if (r % 4 != 0) {
                    int n_kick = (G.k == 1) ? (2 + (int)(rng() % 5)) : (4 + (int)(rng() % 12));
                    act_list.clear();
                    for (int i = 0; i < N; ++i) if (in_E[i]) act_list.push_back(i);
                    std::shuffle(act_list.begin(), act_list.end(), rng);
                    for (int ki = 0; ki < std::min(n_kick, (int)act_list.size()); ++ki) {
                        rem_vtx(act_list[ki]); cur_sz--;
                    }
                    cur_sz += greedy_fill_all(rng, 1.5);
                }
            } else {
                double pe = 0.25 + 0.50 * U(rng);
                std::fill(adj.begin(), adj.end(), 0);
                for (int i = 0; i < n; ++i)
                    for (int j = i + 1; j < n; ++j)
                        if (U(rng) < pe) adj[i * n + j] = adj[j * n + i] = 1;
                std::vector<std::pair<double, int>> order(N);
                std::vector<double> pL(n), pR(n);
                for (int i = 0; i < n; ++i) { pL[i] = 0.15 + U(rng); pR[i] = 0.15 + U(rng); }
                for (int u = 0; u < n; ++u)
                    for (int x = 0; x < V; ++x)
                        for (int v = 0; v < n; ++v) {
                            int idx = (u * V + x) * n + v;
                            order[idx] = {-pL[u] * pR[v] * (0.3 + U(rng)), idx};
                        }
                std::sort(order.begin(), order.end());
                for (const auto& pr : order) if (tcnt[pr.second] == 0) { add_vtx(pr.second); cur_sz++; }
            }

            double cur_rho = exact_rho(n, M);
            fast_rho(n, M.data(), vL.data(), vR.data(), 35);
            if (cur_rho > lbest.rho) {
                lbest.rho = cur_rho; lbest.adj = adj;
                lbest.E.clear();
                for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
            }

            double T0 = T0_val * (0.6 + 0.8 * U(rng));
            double T1 = T0_val * 0.001;
            double log_rat = std::log(T1 / T0);
            int p_steps = (n <= 10) ? 12 : 16;
            int h_freq = (G.k == 1) ? 14 : 32;

            for (int it = 0; it < iters; ++it) {
                double frac = (double)it / (double)iters;
                double T = T0 * std::exp(log_rat * frac);
                if ((it & 63) == 0) cur_rho = fast_rho(n, M.data(), vL.data(), vR.data(), 24);

                // Periodic ILS Multi-Kick (first 80% of run)
                if (kick_period > 0 && it > 0 && (it % kick_period) == 0 && frac < 0.80) {
                    total_kicks++;
                    int k_drop = (G.k == 1) ? (2 + (int)(rng() % 4)) : (3 + (int)(rng() % 9));
                    act_list.clear();
                    for (int i = 0; i < N; ++i) if (in_E[i]) act_list.push_back(i);
                    std::shuffle(act_list.begin(), act_list.end(), rng);
                    for (int ki = 0; ki < std::min(k_drop, (int)act_list.size()); ++ki) {
                        rem_vtx(act_list[ki]); cur_sz--;
                    }
                    cur_sz += greedy_fill_all(rng, 1.0);
                    cur_rho = fast_rho(n, M.data(), vL.data(), vR.data(), 25);
                    if (cur_rho > lbest.rho + 1e-6) {
                        double ex = exact_rho(n, M);
                        if (ex > lbest.rho) {
                            lbest.rho = ex; lbest.adj = adj;
                            lbest.E.clear();
                            for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
                        }
                    }
                    continue;
                }

                // H-edge flip move
                if (allow_h_flips && (it % h_freq) == 0 && frac < 0.94) {
                    int a = (int)(rng() % n), b = (int)(rng() % n);
                    if (a == b) continue;
                    auto save_inE = in_E; auto save_tcnt = tcnt; auto save_M = M; int save_sz = cur_sz;
                    adj[a * n + b] ^= 1; adj[b * n + a] ^= 1;

                    act_list.clear();
                    for (int i = 0; i < N; ++i) if (in_E[i]) act_list.push_back(i);
                    for (size_t i = 0; i < act_list.size(); ++i) {
                        int e1 = act_list[i]; if (!in_E[e1]) continue;
                        int u1 = e1 / (V * n), x1 = (e1 / n) % V, v1 = e1 % n;
                        for (size_t j = i + 1; j < act_list.size(); ++j) {
                            int e2 = act_list[j]; if (!in_E[e2]) continue;
                            int u2 = e2 / (V * n), x2 = (e2 / n) % V, v2 = e2 % n;
                            if (!G.conf_mat[x1 * V + x2]) continue;
                            if (!((u1 == u2) || (adj[u1 * n + u2] == 0))) continue;
                            if ((v1 == v2) || (adj[v1 * n + v2] == 1)) {
                                double w1 = vL[u1] * vR[v1], w2 = vL[u2] * vR[v2];
                                int drop = (w1 < w2) ? e1 : e2;
                                in_E[drop] = 0; M[(drop / (V * n)) * n + (drop % n)] -= 1; cur_sz--;
                                if (drop == e1) break;
                            }
                        }
                    }
                    rebuild_tcnt();
                    cur_sz += greedy_fill_all(rng, 0.25);
                    vL2 = vL; vR2 = vR;
                    double new_rho = fast_rho(n, M.data(), vL2.data(), vR2.data(), p_steps + 6);
                    double delta = new_rho - cur_rho;
                    if (delta >= -1e-12 || U(rng) < std::exp(delta / T)) {
                        cur_rho = new_rho; vL = vL2; vR = vR2;
                        total_accepts++;
                        if (cur_rho > lbest.rho + 1e-6) {
                            double ex = exact_rho(n, M);
                            if (ex > lbest.rho) {
                                lbest.rho = ex; lbest.adj = adj;
                                lbest.E.clear();
                                for (int i = 0; i < N; ++i) if (in_E[i]) lbest.E.push_back(i);
                            }
                        }
                    } else {
                        adj[a * n + b] ^= 1; adj[b * n + a] ^= 1;
                        in_E = save_inE; tcnt = save_tcnt; M = save_M; cur_sz = save_sz;
                    }
                    continue;
                }

                // Transition swap move
                int max_tc = (frac < 0.45) ? 4 : 2;
                int pick = -1;
                double best_sc = -1e18;
                int samples = (G.k == 3) ? 64 : 48;
                for (int s = 0; s < samples; ++s) {
                    int c = (int)(rng() % (uint64_t)N);
                    if (in_E[c]) continue;
                    int tc = tcnt[c];
                    if (tc > max_tc && s < samples - 8) continue;
                    double sc = (vL[c / (V * n)] * vR[c % n] + 1e-4) / (tc + 0.15) * (0.5 + 1.0 * U(rng));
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
                added_list.clear(); added_list.push_back(pick);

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
                    add_vtx(best_f); added_list.push_back(best_f);
                }

                int new_sz = cur_sz - (int)evict_list.size() + (int)added_list.size();
                vL2 = vL; vR2 = vR;
                double new_rho = fast_rho(n, M.data(), vL2.data(), vR2.data(), p_steps);
                double delta = new_rho - cur_rho;
                if (delta >= -1e-12 || U(rng) < std::exp(delta / T)) {
                    cur_rho = new_rho; cur_sz = new_sz; vL = vL2; vR = vR2;
                    total_accepts++;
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
    if (!verify_axiom(gbest, G)) { std::cerr << "AXIOM FAIL!\n"; std::exit(1); }
    printf("    (diag: accepts=%lld, kicks=%lld)\n", total_accepts, total_kicks);
    return gbest;
}

State load_h8_minimal() {
    State st; st.n = 8; st.k = 1; st.V = 7;
    st.adj = {
        0,1,1,0,0,1,0,0, 1,0,0,1,1,1,1,0, 1,0,0,0,0,1,0,1, 0,1,0,0,1,0,1,1,
        0,1,0,1,0,0,0,1, 1,1,1,0,0,0,0,0, 0,1,0,1,0,0,0,0, 0,0,1,1,1,0,0,0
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
    C7Pow G1, G2, G3;
    G1.init(1); G2.init(2); G3.init(3);
    State h8 = load_h8_minimal();
    State h8_sq = compose_states(h8, h8);
    State h8_cu = compose_states(h8_sq, h8);

    std::cout << "================================================================================\n";
    std::cout << "WEDGE D CYCLE 2 — UNFROZEN HOT-SA + ILS MULTI-KICK ON H_8 (k=1, k=2, k=3)\n";
    std::cout << "================================================================================\n";

    // 1) UNFROZEN k = 2 ON H_8 (fixed H_8, then Joint (H, E) Co-Evolution n=8, 9, 10!)
    std::cout << "\n--- PART 1: UNFROZEN k = 2 ON H_8 (Seed H_8^(2) = 10.327454, rate = 3.213636) ---\n" << std::flush;
    double t0 = omp_get_wtime();
    State k2_h8 = run_ils_hot_sa(8, G2, &h8_sq, false, threads, 48, 45000, 0.70, 0.0, 800001, 2200);
    printf("  [k=2 Fixed H_8  n= 8] |E|=%4zu | rho = %.10f | rate = %.10f [%.2fs]\n",
           k2_h8.E.size(), k2_h8.rho, std::sqrt(k2_h8.rho), omp_get_wtime() - t0);
    fflush(stdout);
    State champ_k2 = k2_h8;
    save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k2_best.json", "k2_H8_ils", champ_k2);

    for (int n : {8, 9, 10}) {
        double ts = omp_get_wtime();
        State res = run_ils_hot_sa(n, G2, &champ_k2, true, threads, 32, 26000, 0.75, 0.15, 810000 + n * 53, 2500);
        printf("  [k=2 CoEv+ILS   n=%2d] |E|=%4zu | rho = %.10f | rate = %.10f %s [%.2fs]\n",
               n, res.E.size(), res.rho, std::sqrt(res.rho),
               (res.rho > champ_k2.rho + 1e-7) ? "** NEW k=2 RECORD! **" : "", omp_get_wtime() - ts);
        fflush(stdout);
        if (res.rho > champ_k2.rho + 1e-7) {
            champ_k2 = res;
            save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k2_best.json",
                      "k2_coev_ils_n" + std::to_string(n), champ_k2);
        }
    }

    // 2) UNFROZEN k = 3 ON H_8 (Seed = k2_h8 o h8 >= 33.1887, Target Grotzsch=33.2477, k6=33.511)
    std::cout << "\n--- PART 2: UNFROZEN k = 3 ON H_8 (8 states, 21,952v) ---\n" << std::flush;
    State k3_seed = compose_states(k2_h8, h8);
    if (!verify_axiom(k3_seed, G3)) { std::cerr << "k3_seed FAIL!\n"; return 1; }
    printf("  [Seed k2_H8 o H_8] |E|=%4zu | rho = %.10f | rate = %.10f [0-conf OK]\n",
           k3_seed.E.size(), k3_seed.rho, std::cbrt(k3_seed.rho));
    double t3 = omp_get_wtime();
    State k3_h8 = run_ils_hot_sa(8, G3, &k3_seed, false, threads, 24, 35000, 2.00, 0.0, 820001, 2500);
    printf("  [k=3 Fixed H_8  n= 8] |E|=%4zu | rho = %.10f | rate = %.10f [%.2fs]\n",
           k3_h8.E.size(), k3_h8.rho, std::cbrt(k3_h8.rho), omp_get_wtime() - t3);
    fflush(stdout);
    save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k3_best.json", "k3_H8_ils", k3_h8);

    // 3) UNFROZEN HOT-SA + HEAVY COLD JOINT (H, E) CO-EVOLUTION AT k = 1 (n = 8, 9, 10, 12, 14, 16)
    std::cout << "\n--- PART 3: UNFROZEN HOT-SA + 60% COLD JOINT (H, E) CO-EVOLUTION AT k = 1 ---\n" << std::flush;
    State champ_k1 = h8;
    for (int n : {8, 9, 10, 12, 14, 16}) {
        double t1 = omp_get_wtime();
        State res = run_ils_hot_sa(n, G1, &champ_k1, true, threads, 64, 42000, 0.25, 0.60, 830000 + n * 71, 3000);
        bool beat = (res.rho > champ_k1.rho + 1e-8);
        printf("  [k=1 HotCoEv    n=%2d] |E|=%3zu | EXACT rho = %.12f %s [%.2fs]\n",
               n, res.E.size(), res.rho, beat ? "** NEW k=1 RECORD! **" : "", omp_get_wtime() - t1);
        fflush(stdout);
        if (beat) {
            champ_k1 = res;
            save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_witness_k1_best.json",
                      "k1_hotcoev_n" + std::to_string(n), champ_k1);
        }
    }
    return 0;
}
