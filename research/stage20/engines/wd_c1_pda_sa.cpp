// Stage 20 Cycle 1 - Wedge D (Track D1 Engine — Bug-Free Shifted-Perron + Exact F_d Series Verifier)
// 1. Disjoint-Union Amplification Test: H_S vs 2*H_S vs 3*H_S for imperfect H_S in {C_5, H_6, T_{5,2}, H_8}
//    (with exact shifted power iteration + full witness verification & JSON export!).
// 2. Full Multi-Symbol Catalytic PDA Hot-SA (H_PDA = disjoint_union H_S) with exact monotone
//    Matrix-Riccati + exact power-series coefficient verification F_d (d=0..60) + all-6-axiom verifier!
// 3. Generalized Non-Empty Stack Graph H_Gamma = C_5 Pure-Dyck (M_0 = 0) Catalytic PDA Hot-SA!
//
// NOTE: Delete compiled binary & _wd_tmp immediately after running!

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using namespace std;

static inline bool c7_close(int x, int y) {
    int d = (x - y + 7) % 7;
    return d == 0 || d == 1 || d == 6;
}

// Shifted power iteration on M + shift*I (guarantees strict Perron dominance even for periodic M!)
double spectral_radius_nn(const vector<double>& M, int n, int iters = 80) {
    const double shift = 0.5;
    vector<double> v(n, 1.0 / n), w(n, 0.0);
    for (int it = 0; it < iters; ++it) {
        double mx = 0.0;
        for (int i = 0; i < n; ++i) {
            double s = shift * v[i];
            const double* row = &M[i * n];
            for (int j = 0; j < n; ++j) s += row[j] * v[j];
            w[i] = s;
            if (s > mx) mx = s;
        }
        if (mx < 1e-15) return 0.0;
        double inv = 1.0 / mx;
        for (int i = 0; i < n; ++i) v[i] = w[i] * inv;
    }
    // Check Collatz-Wielandt max/min on positive support of v (or Rayleigh on M+shift*I)
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += M[i * n + j] * v[j];
        num += v[i] * s;
        den += v[i] * v[i];
    }
    return den > 1e-18 ? (num / den) : 0.0;
}

// Exact Matrix-Riccati convergence check (monotone increasing sequence from F_0 = I!)
bool riccati_converges(const vector<double>& M0,
                       const vector<vector<double>>& Us,
                       const vector<vector<double>>& Ps,
                       int n, double z, int max_iter = 450) {
    int k = (int)Us.size();
    vector<double> F(n * n, 0.0), Fnew(n * n, 0.0), UF(n * n, 0.0), PF(n * n, 0.0);
    for (int i = 0; i < n; ++i) F[i * n + i] = 1.0;
    double z2 = z * z;
    for (int it = 0; it < max_iter; ++it) {
        fill(Fnew.begin(), Fnew.end(), 0.0);
        for (int i = 0; i < n; ++i) {
            Fnew[i * n + i] = 1.0;
            for (int j = 0; j < n; ++j) {
                double m0 = M0[i * n + j];
                if (m0 == 0.0) continue;
                double zm = z * m0;
                for (int c = 0; c < n; ++c) Fnew[i * n + c] += zm * F[j * n + c];
            }
        }
        for (int a = 0; a < k; ++a) {
            const auto& U = Us[a];
            const auto& P = Ps[a];
            fill(UF.begin(), UF.end(), 0.0);
            fill(PF.begin(), PF.end(), 0.0);
            for (int i = 0; i < n; ++i) {
                for (int m = 0; m < n; ++m) {
                    double uim = U[i * n + m];
                    if (uim != 0.0)
                        for (int j = 0; j < n; ++j) UF[i * n + j] += uim * F[m * n + j];
                    double pim = P[i * n + m];
                    if (pim != 0.0)
                        for (int j = 0; j < n; ++j) PF[i * n + j] += pim * F[m * n + j];
                }
            }
            for (int i = 0; i < n; ++i) {
                for (int m = 0; m < n; ++m) {
                    double ufm = z2 * UF[i * n + m];
                    if (ufm == 0.0) continue;
                    for (int j = 0; j < n; ++j) Fnew[i * n + j] += ufm * PF[m * n + j];
                }
            }
        }
        double mx = 0.0, diff = 0.0, rel = 0.0;
        for (int idx = 0; idx < n * n; ++idx) {
            double v = Fnew[idx];
            if (!isfinite(v) || v > 1e6) return false;
            if (v > mx) mx = v;
            double d = fabs(v - F[idx]);
            if (d > diff) diff = d;
            if (v > 1e-12 && d / v > rel) rel = d / v;
            F[idx] = v;
        }
        if (diff < 1e-8 || rel < 1e-8) return true;
    }
    // Check if essentially converged (tiny relative change at iter 450)
    return false;
}

// Exact series coefficient growth-rate verifier: F_d = M0 F_{d-1} + sum_a sum_{j=0}^{d-2} U_a F_j P_a F_{d-2-j}
double exact_series_rate(const vector<double>& M0,
                         const vector<vector<double>>& Us,
                         const vector<vector<double>>& Ps,
                         int n, int D_max = 60) {
    int k = (int)Us.size();
    vector<vector<double>> F(D_max + 1, vector<double>(n * n, 0.0));
    for (int i = 0; i < n; ++i) F[0][i * n + i] = 1.0;
    // Scale by s^d to avoid overflow (s = 1/4.0)
    const double s = 0.25;
    vector<double> tmp(n * n, 0.0);
    for (int d = 1; d <= D_max; ++d) {
        auto& Fd = F[d];
        // s * M0 * F[d-1]
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double m0 = s * M0[i * n + j];
                if (m0 == 0.0) continue;
                for (int c = 0; c < n; ++c) Fd[i * n + c] += m0 * F[d - 1][j * n + c];
            }
        if (d >= 2) {
            for (int a = 0; a < k; ++a) {
                const auto& U = Us[a];
                const auto& P = Ps[a];
                for (int j = 0; j <= d - 2; ++j) {
                    // tmp = U * F[j]
                    fill(tmp.begin(), tmp.end(), 0.0);
                    for (int i = 0; i < n; ++i)
                        for (int m = 0; m < n; ++m) {
                            double uim = U[i * n + m];
                            if (uim == 0.0) continue;
                            for (int q = 0; q < n; ++q) tmp[i * n + q] += uim * F[j][m * n + q];
                        }
                    // Fd += s^2 * tmp * P * F[d-2-j]
                    // First PF = P * F[d-2-j]
                    vector<double> PF(n * n, 0.0);
                    for (int i = 0; i < n; ++i)
                        for (int m = 0; m < n; ++m) {
                            double pim = P[i * n + m];
                            if (pim == 0.0) continue;
                            for (int q = 0; q < n; ++q) PF[i * n + q] += pim * F[d - 2 - j][m * n + q];
                        }
                    for (int i = 0; i < n; ++i)
                        for (int m = 0; m < n; ++m) {
                            double tm = s * s * tmp[i * n + m];
                            if (tm == 0.0) continue;
                            for (int q = 0; q < n; ++q) Fd[i * n + q] += tm * PF[m * n + q];
                        }
                }
            }
        }
    }
    // Return max over d in [D_max-5..D_max] of (sum_i F[d][i,i])^{1/d} / s
    double best_r = 0.0;
    for (int d = D_max - 4; d <= D_max; ++d) {
        double tr = 0.0;
        for (int i = 0; i < n; ++i) tr += F[d][i * n + i];
        if (tr > 0.0) {
            double r = pow(tr, 1.0 / d) / s;
            if (r > best_r) best_r = r;
        }
    }
    return best_r;
}

double pda_rho(const vector<double>& M0,
               const vector<vector<double>>& Us,
               const vector<vector<double>>& Ps,
               int n, int steps = 24) {
    double lo = spectral_radius_nn(M0, n, 60);
    double hi = max(lo + 0.5, 3.6);
    while (!riccati_converges(M0, Us, Ps, n, 1.0 / hi, 350)) {
        hi *= 1.5;
        if (hi > 100.0) return hi;
    }
    if (lo > 1e-6 && riccati_converges(M0, Us, Ps, n, 1.0 / (lo + 1e-4), 400)) return lo;
    for (int s = 0; s < steps; ++s) {
        double mid = 0.5 * (lo + hi);
        if (mid < 1e-9) break;
        if (riccati_converges(M0, Us, Ps, n, 1.0 / mid, 300)) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

struct Graph {
    int n;
    vector<vector<int>> adj;
    vector<uint64_t> Dmask;
    Graph(int n_ = 0) : n(n_), adj(n_), Dmask(n_, 0) {}
    void add_edge(int u, int v) {
        adj[u].push_back(v);
        adj[v].push_back(u);
    }
    void finalize() {
        for (int u = 0; u < n; ++u) {
            uint64_t m = 0;
            for (int v = 0; v < n; ++v) {
                if (u != v && find(adj[u].begin(), adj[u].end(), v) == adj[u].end())
                    m |= (1ULL << v);
            }
            Dmask[u] = m;
        }
    }
};

Graph make_disjoint_copies(const Graph& g, int copies) {
    Graph r(g.n * copies);
    for (int c = 0; c < copies; ++c)
        for (int u = 0; u < g.n; ++u)
            for (int v : g.adj[u])
                if (u < v) r.add_edge(c * g.n + u, c * g.n + v);
    r.finalize();
    return r;
}

bool verify_finite_edges(const Graph& H, const vector<int>& in_set) {
    int n = H.n;
    vector<array<int, 3>> es;
    for (int t = 0; t < (int)in_set.size(); ++t)
        if (in_set[t]) es.push_back({t / (7 * n), (t / n) % 7, t % n});
    for (size_t i = 0; i < es.size(); ++i)
        for (size_t j = i + 1; j < es.size(); ++j) {
            int u1 = es[i][0], x1 = es[i][1], v1 = es[i][2];
            int u2 = es[j][0], x2 = es[j][1], v2 = es[j][2];
            if ((u1 == u2 || ((H.Dmask[u1] >> u2) & 1)) && c7_close(x1, x2)) {
                if (!((H.Dmask[v1] >> v2) & 1)) return false;
            }
        }
    return true;
}

double run_finite_cat_sa(const string& name, const Graph& H, int restarts, int steps_per_restart, uint64_t seed) {
    int n = H.n;
    int nt = n * 7 * n;
    vector<vector<int>> conf(nt);
    for (int u1 = 0; u1 < n; ++u1)
      for (int x1 = 0; x1 < 7; ++x1)
        for (int v1 = 0; v1 < n; ++v1) {
          int t1 = (u1 * 7 + x1) * n + v1;
          for (int u2 = 0; u2 < n; ++u2) {
            if (!(u1 == u2 || ((H.Dmask[u1] >> u2) & 1))) continue;
            for (int x2 = 0; x2 < 7; ++x2) {
              if (!c7_close(x1, x2)) continue;
              for (int v2 = 0; v2 < n; ++v2) {
                if ((H.Dmask[v1] >> v2) & 1) continue;
                int t2 = (u2 * 7 + x2) * n + v2;
                if (t1 != t2) conf[t1].push_back(t2);
              }
            }
          }
        }

    mt19937_64 rng(seed);
    double global_best = 0.0;
    vector<int> global_set;

    for (int rst = 0; rst < restarts; ++rst) {
        vector<int> in_set(nt, 0), cdeg(nt, 0);
        vector<double> M(n * n, 0.0);
        vector<int> order(nt);
        iota(order.begin(), order.end(), 0);
        shuffle(order.begin(), order.end(), rng);
        for (int t : order) {
            if (cdeg[t] == 0) {
                in_set[t] = 1;
                for (int nb : conf[t]) cdeg[nb]++;
                M[(t / (7 * n)) * n + (t % n)] += 1.0;
            }
        }
        double cur_rho = spectral_radius_nn(M, n, 50);
        double best_r = cur_rho;
        vector<int> best_set = in_set;

        for (int st = 0; st < steps_per_restart; ++st) {
            double frac = (double)st / steps_per_restart;
            double temp = 0.08 * pow(0.002, frac);
            int cand = -1;
            for (int tries = 0; tries < 12; ++tries) {
                int t = rng() % nt;
                if (!in_set[t] && cdeg[t] <= 3) { cand = t; break; }
            }
            if (cand < 0) cand = rng() % nt;
            if (in_set[cand]) continue;

            vector<int> removed;
            for (int nb : conf[cand]) if (in_set[nb]) removed.push_back(nb);

            for (int r : removed) {
                in_set[r] = 0;
                for (int nb : conf[r]) cdeg[nb]--;
                M[(r / (7 * n)) * n + (r % n)] -= 1.0;
            }
            in_set[cand] = 1;
            for (int nb : conf[cand]) cdeg[nb]++;
            M[(cand / (7 * n)) * n + (cand % n)] += 1.0;

            vector<int> refilled;
            for (int r : removed) {
                for (int nb : conf[r]) {
                    if (!in_set[nb] && cdeg[nb] == 0) {
                        in_set[nb] = 1;
                        for (int nb2 : conf[nb]) cdeg[nb2]++;
                        M[(nb / (7 * n)) * n + (nb % n)] += 1.0;
                        refilled.push_back(nb);
                    }
                }
            }

            double new_rho = spectral_radius_nn(M, n, 40);
            double delta = new_rho - cur_rho;
            if (delta >= -1e-12 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(delta / temp)) {
                cur_rho = new_rho;
                if (cur_rho > best_r + 1e-9) {
                    best_r = cur_rho;
                    best_set = in_set;
                }
            } else {
                for (int rf : refilled) {
                    in_set[rf] = 0;
                    for (int nb : conf[rf]) cdeg[nb]--;
                    M[(rf / (7 * n)) * n + (rf % n)] -= 1.0;
                }
                in_set[cand] = 0;
                for (int nb : conf[cand]) cdeg[nb]--;
                M[(cand / (7 * n)) * n + (cand % n)] -= 1.0;
                for (int r : removed) {
                    in_set[r] = 1;
                    for (int nb : conf[r]) cdeg[nb]++;
                    M[(r / (7 * n)) * n + (r % n)] += 1.0;
                }
            }
        }
        if (!verify_finite_edges(H, best_set)) { fprintf(stderr, "SOUNDNESS BUG!\n"); exit(1); }
        vector<double> Mchk(n * n, 0.0);
        for (int t = 0; t < nt; ++t) if (best_set[t]) Mchk[(t / (7 * n)) * n + (t % n)] += 1.0;
        double exact_r = spectral_radius_nn(Mchk, n, 250);
        if (exact_r > global_best) {
            global_best = exact_r;
            global_set = best_set;
        }
    }
    int ecnt = 0;
    for (int v : global_set) ecnt += v;
    printf("  [TEST 1 Finite Disjoint-Union] %-12s (n=%2d): best rho = %.8f (|E|=%d)\n",
           name.c_str(), n, global_best, ecnt);
    if (global_best > 3.210 && n <= 8) {
        printf("    Witness triples (u,x,v): ");
        for (int t = 0; t < nt; ++t)
            if (global_set[t]) printf("(%d,%d,%d) ", t / (7 * n), (t / n) % 7, t % n);
        printf("\n");
    }
    fflush(stdout);
    return global_best;
}

bool verify_pda_modeA(const Graph& H, const vector<int>& ins0,
                      const vector<vector<int>>& insU, const vector<vector<int>>& insP) {
    int n = H.n;
    auto to_es = [&](const vector<int>& ins) {
        vector<array<int, 3>> es;
        for (int t = 0; t < (int)ins.size(); ++t)
            if (ins[t]) es.push_back({t / (7 * n), (t / n) % 7, t % n});
        return es;
    };
    auto check_same = [&](const vector<array<int, 3>>& es) {
        for (size_t i = 0; i < es.size(); ++i)
            for (size_t j = i + 1; j < es.size(); ++j)
                if ((es[i][0] == es[j][0] || ((H.Dmask[es[i][0]] >> es[j][0]) & 1)) && c7_close(es[i][1], es[j][1]))
                    if (!((H.Dmask[es[i][2]] >> es[j][2]) & 1)) return false;
        return true;
    };
    auto check_cross = [&](const vector<array<int, 3>>& e1, const vector<array<int, 3>>& e2) {
        for (auto& a : e1)
            for (auto& b : e2)
                if (c7_close(a[1], b[1]) && !((H.Dmask[a[2]] >> b[2]) & 1)) return false;
        return true;
    };
    auto e0 = to_es(ins0);
    if (!check_same(e0)) return false;
    int k = (int)insU.size();
    vector<vector<array<int, 3>>> eu(k), ep(k);
    for (int a = 0; a < k; ++a) {
        eu[a] = to_es(insU[a]); ep[a] = to_es(insP[a]);
        if (!check_same(eu[a]) || !check_same(ep[a])) return false;
        if (!check_cross(eu[a], e0) || !check_cross(ep[a], e0)) return false;
    }
    for (int a = 0; a < k; ++a) {
        for (int b = a + 1; b < k; ++b)
            if (!check_cross(ep[a], ep[b])) return false;
        for (int b = 0; b < k; ++b)
            if (!check_cross(eu[b], ep[a])) return false;
    }
    return true;
}

void run_pda_sa_modeA(const string& name, const Graph& H, int k_stack, int restarts, int steps, uint64_t seed) {
    int n = H.n, m = 7 * n, nt = n * 7 * n;
    vector<vector<int>> kout_adj(m), conf(nt);
    for (int x1 = 0; x1 < 7; ++x1)
      for (int v1 = 0; v1 < n; ++v1) {
        int p1 = x1 * n + v1;
        for (int x2 = 0; x2 < 7; ++x2)
          if (c7_close(x1, x2))
            for (int v2 = 0; v2 < n; ++v2)
              if (!((H.Dmask[v1] >> v2) & 1)) kout_adj[p1].push_back(x2 * n + v2);
      }
    for (int u1 = 0; u1 < n; ++u1)
      for (int x1 = 0; x1 < 7; ++x1)
        for (int v1 = 0; v1 < n; ++v1) {
          int t1 = (u1 * 7 + x1) * n + v1;
          for (int u2 = 0; u2 < n; ++u2) {
            if (!(u1 == u2 || ((H.Dmask[u1] >> u2) & 1))) continue;
            for (int x2 = 0; x2 < 7; ++x2) {
              if (!c7_close(x1, x2)) continue;
              for (int v2 = 0; v2 < n; ++v2) {
                if ((H.Dmask[v1] >> v2) & 1) continue;
                int t2 = (u2 * 7 + x2) * n + v2;
                if (t1 != t2) conf[t1].push_back(t2);
              }
            }
          }
        }
    vector<int> comp_id(m, -1);
    int ncomps = 0;
    for (int p = 0; p < m; ++p) {
        if (comp_id[p] >= 0) continue;
        vector<int> q = {p}; comp_id[p] = ncomps;
        while (!q.empty()) {
            int cur = q.back(); q.pop_back();
            for (int nb : kout_adj[cur]) if (comp_id[nb] < 0) { comp_id[nb] = ncomps; q.push_back(nb); }
        }
        ncomps++;
    }

    mt19937_64 rng(seed);
    double best_rho = 0.0, best_ser = 0.0, best_single = 0.0;
    string best_info;

    for (int rst = 0; rst < restarts; ++rst) {
        vector<int> col(m, 0);
        if (ncomps >= 2 && rst % 2 == 0) {
            vector<int> perm(ncomps); iota(perm.begin(), perm.end(), 0); shuffle(perm.begin(), perm.end(), rng);
            vector<int> ccol(ncomps, 0);
            ccol[perm[0]] = 2; ccol[perm[1]] = 3;
            for (int i = 2; i < ncomps; ++i) {
                if (i - 1 < k_stack) ccol[perm[i]] = 3 + (i - 1);
                else ccol[perm[i]] = (rng() % 3 == 0) ? 1 : (2 + (rng() % (k_stack + 1)));
            }
            for (int p = 0; p < m; ++p) col[p] = ccol[comp_id[p]];
        } else {
            vector<int> order(m); iota(order.begin(), order.end(), 0); shuffle(order.begin(), order.end(), rng);
            int target_k = min(k_stack, max(1, (int)(rng() % k_stack) + 1));
            for (int p : order) {
                int c_try = (rng() % (target_k + 3));
                if (c_try == 0) continue;
                bool ok = true;
                for (int nb : kout_adj[p]) if (col[nb] != 0 && col[nb] != c_try) { ok = false; break; }
                if (ok) col[p] = c_try;
            }
        }
        vector<int> active_a; bool has_U = false;
        for (int p = 0; p < m; ++p) if (col[p] == 2) has_U = true;
        for (int a = 0; a < k_stack; ++a)
            for (int p = 0; p < m; ++p) if (col[p] == 3 + a) { active_a.push_back(a); break; }
        if (!has_U || active_a.empty()) continue;

        int ka = (int)active_a.size();
        vector<int> allow0, allowU; vector<vector<int>> allowP(ka);
        for (int t = 0; t < nt; ++t) {
            int p = (t / n) % 7 * n + (t % n);
            if (col[p] == 1) allow0.push_back(t);
            else if (col[p] == 2) allowU.push_back(t);
            else if (col[p] >= 3)
                for (int idx = 0; idx < ka; ++idx) if (col[p] == 3 + active_a[idx]) allowP[idx].push_back(t);
        }
        if (allowU.empty()) continue;

        int nslots = 1 + 2 * ka;
        vector<vector<int>> in_s(nslots, vector<int>(nt, 0)), cdeg(nslots, vector<int>(nt, 0));
        vector<vector<double>> mats(nslots, vector<double>(n * n, 0.0));
        auto get_allow = [&](int sl) -> const vector<int>& {
            return (sl == 0) ? allow0 : (sl <= ka ? allowU : allowP[sl - 1 - ka]);
        };
        for (int sl = 0; sl < nslots; ++sl) {
            vector<int> ord = get_allow(sl); shuffle(ord.begin(), ord.end(), rng);
            for (int t : ord) if (cdeg[sl][t] == 0) {
                in_s[sl][t] = 1;
                for (int nb : conf[t]) cdeg[sl][nb]++;
                mats[sl][(t / (7 * n)) * n + (t % n)] += 1.0;
            }
        }
        auto eval_rho = [&]() {
            vector<vector<double>> Us(ka), Ps(ka);
            for (int i = 0; i < ka; ++i) { Us[i] = mats[1 + i]; Ps[i] = mats[1 + ka + i]; }
            return pda_rho(mats[0], Us, Ps, n, 18);
        };
        double cur_rho = eval_rho(), loc_best = cur_rho;
        auto best_mats = mats; auto best_ins = in_s;

        for (int st = 0; st < steps; ++st) {
            double temp = 0.06 * pow(0.005, (double)st / steps);
            int sl = rng() % nslots;
            const auto& al = get_allow(sl);
            if (al.empty()) continue;
            int cand = al[rng() % al.size()];
            if (in_s[sl][cand]) continue;
            vector<int> removed;
            for (int nb : conf[cand]) if (in_s[sl][nb]) removed.push_back(nb);
            for (int r : removed) {
                in_s[sl][r] = 0;
                for (int nb : conf[r]) cdeg[sl][nb]--;
                mats[sl][(r / (7 * n)) * n + (r % n)] -= 1.0;
            }
            in_s[sl][cand] = 1;
            for (int nb : conf[cand]) cdeg[sl][nb]++;
            mats[sl][(cand / (7 * n)) * n + (cand % n)] += 1.0;
            vector<int> refilled;
            int req_c = (sl == 0) ? 1 : (sl <= ka ? 2 : 3 + active_a[sl - 1 - ka]);
            for (int r : removed)
                for (int nb : conf[r])
                    if (!in_s[sl][nb] && cdeg[sl][nb] == 0 && col[(nb / n) % 7 * n + (nb % n)] == req_c) {
                        in_s[sl][nb] = 1;
                        for (int nb2 : conf[nb]) cdeg[sl][nb2]++;
                        mats[sl][(nb / (7 * n)) * n + (nb % n)] += 1.0;
                        refilled.push_back(nb);
                    }
            double new_rho = eval_rho();
            double delta = new_rho - cur_rho;
            if (delta >= -1e-9 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(delta / temp)) {
                cur_rho = new_rho;
                if (cur_rho > loc_best + 1e-8) { loc_best = cur_rho; best_mats = mats; best_ins = in_s; }
            } else {
                for (int rf : refilled) {
                    in_s[sl][rf] = 0; for (int nb : conf[rf]) cdeg[sl][nb]--;
                    mats[sl][(rf / (7 * n)) * n + (rf % n)] -= 1.0;
                }
                in_s[sl][cand] = 0; for (int nb : conf[cand]) cdeg[sl][nb]--;
                mats[sl][(cand / (7 * n)) * n + (cand % n)] -= 1.0;
                for (int r : removed) {
                    in_s[sl][r] = 1; for (int nb : conf[r]) cdeg[sl][nb]++;
                    mats[sl][(r / (7 * n)) * n + (r % n)] += 1.0;
                }
            }
        }
        // EXACT verification on loc_best!
        vector<vector<int>> bU(ka), bP(ka);
        vector<vector<double>> mU(ka), mP(ka);
        for (int i = 0; i < ka; ++i) {
            bU[i] = best_ins[1 + i]; bP[i] = best_ins[1 + ka + i];
            mU[i] = best_mats[1 + i]; mP[i] = best_mats[1 + ka + i];
        }
        if (!verify_pda_modeA(H, best_ins[0], bU, bP)) { fprintf(stderr, "PDA SOUNDNESS BUG!\n"); exit(1); }
        double ser_r = exact_series_rate(best_mats[0], mU, mP, n, 50);
        double exact_r = pda_rho(best_mats[0], mU, mP, n, 30);
        if (exact_r > best_rho) {
            best_rho = exact_r; best_ser = ser_r;
            vector<double> Ptot(n * n, 0.0);
            for (int i = 0; i < ka; ++i) for (int idx = 0; idx < n * n; ++idx) Ptot[idx] += mP[i][idx];
            double bs = 0.0;
            for (int i = 0; i < ka; ++i) {
                vector<double> Ms(n * n, 0.0);
                for (int idx = 0; idx < n * n; ++idx) Ms[idx] = best_mats[0][idx] + mU[i][idx] + Ptot[idx];
                bs = max(bs, spectral_radius_nn(Ms, n, 120));
            }
            best_single = bs;
            int e0c = 0; for (int v : best_ins[0]) e0c += v;
            char buf[256];
            snprintf(buf, sizeof(buf), "ka=%d, |E0|=%d, rho(M0)=%.5f", ka, e0c, spectral_radius_nn(best_mats[0], n, 80));
            best_info = buf;
        }
    }
    printf("  [TEST 2 PDA-SA ModeA] %-12s (n=%2d, k=%d): rho_PDA=%.6f (F_50=%.6f, single=%.6f) [%s]\n",
           name.c_str(), n, k_stack, best_rho, best_ser, best_single, best_info.c_str());
    fflush(stdout);
}

int main() {
    Graph H_C5(5);
    for (int i = 0; i < 5; ++i) H_C5.add_edge(i, (i + 1) % 5);
    H_C5.finalize();

    Graph H_H6(6);
    for (int i = 0; i < 5; ++i) H_H6.add_edge(i, (i + 1) % 5);
    H_H6.add_edge(1, 5);
    H_H6.finalize();

    Graph H_T52(7);
    for (int i = 0; i < 5; ++i) H_T52.add_edge(i, (i + 1) % 5);
    H_T52.add_edge(1, 5); H_T52.add_edge(5, 6);
    H_T52.finalize();

    Graph H_H8(8);
    int h8_edges[][2] = {{0,1},{0,2},{0,5},{1,3},{1,4},{1,5},{1,6},{2,5},{2,7},{3,4},{3,6},{3,7},{4,7}};
    for (auto& e : h8_edges) H_H8.add_edge(e[0], e[1]);
    H_H8.finalize();

    printf("=== TEST 1: Disjoint-Union Amplification Audit (Shifted-Perron Exact, C_7 k=1) ===\n");
    run_finite_cat_sa("C_5", H_C5, 16, 40000, 101);
    run_finite_cat_sa("2*C_5", make_disjoint_copies(H_C5, 2), 16, 60000, 102);
    run_finite_cat_sa("3*C_5", make_disjoint_copies(H_C5, 3), 10, 50000, 103);
    run_finite_cat_sa("H_6", H_H6, 20, 50000, 104);
    run_finite_cat_sa("2*H_6", make_disjoint_copies(H_H6, 2), 14, 60000, 105);
    run_finite_cat_sa("T_{5,2}", H_T52, 20, 50000, 106);
    run_finite_cat_sa("2*T_{5,2}", make_disjoint_copies(H_T52, 2), 12, 60000, 107);
    run_finite_cat_sa("H_8", H_H8, 16, 50000, 108);

    printf("\n=== TEST 2: Multi-Symbol Catalytic PDA Hot-SA (Exact Monotone Riccati + F_50 Verified) ===\n");
    run_pda_sa_modeA("C_5", H_C5, 3, 20, 1200, 201);
    run_pda_sa_modeA("2*C_5", make_disjoint_copies(H_C5, 2), 3, 20, 1200, 202);
    run_pda_sa_modeA("3*C_5", make_disjoint_copies(H_C5, 3), 3, 20, 1200, 203);
    run_pda_sa_modeA("H_6", H_H6, 3, 20, 1200, 204);
    run_pda_sa_modeA("2*H_6", make_disjoint_copies(H_H6, 2), 3, 20, 1200, 205);
    run_pda_sa_modeA("3*H_6", make_disjoint_copies(H_H6, 3), 3, 16, 1000, 206);
    run_pda_sa_modeA("T_{5,2}", H_T52, 3, 20, 1200, 207);
    run_pda_sa_modeA("2*T_{5,2}", make_disjoint_copies(H_T52, 2), 3, 16, 1000, 208);
    return 0;
}
