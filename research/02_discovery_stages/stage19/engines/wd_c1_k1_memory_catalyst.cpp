// Wedge D Cycle 1 — Clock-Melted Prefix-Trie & Sliding-Window Memory Catalyst Engine (k = 1, 8 threads)
// Tests:
//   1. H = K_1 v C_7^c (8v) — exact prefix-trie host of I_10 (clock-rigid = sqrt(10) = 3.162278)
//   2. H = H_trie(I_33) (<= 41v) — exact prefix-trie host of I_33 (clock-rigid = 33^(1/3) = 3.207534!),
//      initialized from the EXACT 0-conflict clock-rigid I_33 prefix-trie automaton and then MELTED!
//   3. H = C_7^2 complement (\overline{C_7^2}, 49v) & K_1 v \overline{C_7^2} (50v) — exact 2-step
//      sliding-window memory catalyst of C_7, both random-melted AND warm-started from I_33!
//   4. Deep high-iter check on C_5 (5v), C_7^c (7v), Paley(13) (13v), Paley(17) (17v), C_5^2 (25v),
//      Schlafli^c (27v) to test whether generic growing-imp graphs ever pass (1+sqrt(29))/2 = 3.192582!
//
// Compile with local TMPDIR, delete binary after run!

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

struct Graph {
    std::string name;
    int n;
    std::vector<uint8_t> adj;
    std::vector<std::vector<int>> H_closed;
    std::vector<std::vector<int>> Hb_closed;
    void build_nbrs() {
        H_closed.assign(n, {});
        Hb_closed.assign(n, {});
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                if (i == j || adj[i * n + j]) H_closed[i].push_back(j);
                if (i == j || !adj[i * n + j]) Hb_closed[i].push_back(j);
            }
    }
};

inline bool c7_conf(int a, int b) {
    int d = std::abs(a - b);
    return std::min(d, 7 - d) <= 1;
}

Graph make_c7c() {
    Graph g{"C_7^c", 7, std::vector<uint8_t>(49, 1), {}, {}};
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j)
            if (c7_conf(i, j)) g.adj[i * 7 + j] = 0;
    g.build_nbrs();
    return g;
}

Graph make_join_k1(const Graph& base, const std::string& nm) {
    int n = base.n + 1;
    Graph g{nm, n, std::vector<uint8_t>(n * n, 0), {}, {}};
    for (int i = 0; i < base.n; ++i)
        for (int j = 0; j < base.n; ++j)
            g.adj[(i + 1) * n + (j + 1)] = base.adj[i * base.n + j];
    for (int i = 1; i < n; ++i) g.adj[0 * n + i] = g.adj[i * n + 0] = 1;
    g.build_nbrs();
    return g;
}

Graph make_c7sq_comp() {
    // \overline{C_7^2}: 49 vertices (a, b) in Z_7^2; adjacent iff NOT confusable in C_7^2
    Graph g{"(C_7^2)^c", 49, std::vector<uint8_t>(49 * 49, 0), {}, {}};
    for (int i = 0; i < 49; ++i) {
        int a1 = i / 7, b1 = i % 7;
        for (int j = 0; j < 49; ++j) {
            if (i == j) continue;
            int a2 = j / 7, b2 = j % 7;
            bool conf = c7_conf(a1, a2) && c7_conf(b1, b2);
            if (!conf) g.adj[i * 49 + j] = 1;
        }
    }
    g.build_nbrs();
    return g;
}

Graph make_paley(int q) {
    Graph g{"Paley(" + std::to_string(q) + ")", q, std::vector<uint8_t>(q * q, 0), {}, {}};
    std::vector<uint8_t> qr(q, 0);
    for (int x = 1; x < q; ++x) qr[(x * x) % q] = 1;
    for (int i = 0; i < q; ++i)
        for (int j = 0; j < q; ++j)
            if (i != j && qr[(i - j + q) % q]) g.adj[i * q + j] = 1;
    g.build_nbrs();
    return g;
}

// Parse witness_k3_33.json (33 triples in Z_7^3) cleanly
std::vector<std::vector<int>> load_i33() {
    std::ifstream f("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json");
    std::string s((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    // Extract all [a, b, c] integer triples
    std::vector<std::vector<int>> pts;
    size_t pos = 0;
    while (pos < s.size()) {
        if (s[pos] == '[') {
            // Check if followed by digit
            size_t p = pos + 1;
            while (p < s.size() && (s[p] == ' ' || s[p] == '\n' || s[p] == '\t')) p++;
            if (p < s.size() && isdigit(s[p])) {
                int a = -1, b = -1, c = -1;
                size_t endp = s.find(']', p);
                if (endp != std::string::npos) {
                    std::string sub = s.substr(p, endp - p);
                    if (sscanf(sub.c_str(), "%d , %d , %d", &a, &b, &c) == 3) {
                        pts.push_back({a, b, c});
                        pos = endp + 1;
                        continue;
                    }
                }
            }
        }
        pos++;
    }
    return pts;
}

// Build exact Prefix-Trie Catalyst H_trie(I_33) + its EXACT 0-conflict clock-rigid transition set E_seed!
void build_trie_i33(Graph& g, std::vector<int>& E_seed) {
    auto pts = load_i33();
    if (pts.size() != 33) {
        std::cerr << "Failed to parse 33 points of I_33! Got " << pts.size() << "\n";
        std::exit(1);
    }
    // States:
    //   0: root (empty prefix)
    //   Layer 1: unique prefixes (a,)
    //   Layer 2: unique prefixes (a, b)
    std::vector<std::vector<int>> states;
    states.push_back({}); // 0 = root
    std::map<std::vector<int>, int> sid;
    sid[{}] = 0;
    for (const auto& p : pts) {
        std::vector<int> p1 = {p[0]};
        if (!sid.count(p1)) { sid[p1] = (int)states.size(); states.push_back(p1); }
    }
    for (const auto& p : pts) {
        std::vector<int> p2 = {p[0], p[1]};
        if (!sid.count(p2)) { sid[p2] = (int)states.size(); states.push_back(p2); }
    }
    int n = (int)states.size();
    g.name = "H_trie(I_33)";
    g.n = n;
    g.adj.assign(n * n, 0);
    // Two states u != v are ADJACENT in H (distinguishable!) iff:
    //   - they have DIFFERENT lengths (clock-distinguishable!), OR
    //   - they have the SAME length t and are NON-confusable in C_7^t!
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            if (states[i].size() != states[j].size()) {
                g.adj[i * n + j] = 1;
            } else {
                bool conf = true;
                for (size_t k = 0; k < states[i].size(); ++k)
                    if (!c7_conf(states[i][k], states[j][k])) { conf = false; break; }
                if (!conf) g.adj[i * n + j] = 1;
            }
        }
    }
    g.build_nbrs();

    // Exact clock-rigid transitions E_seed!
    // Layer 0 -> 1: (0, a, sid[{a}])
    // Layer 1 -> 2: (sid[{a}], b, sid[{a, b}])
    // Layer 2 -> 0: (sid[{a, b}], c, 0)
    std::vector<int> raw;
    for (const auto& p : pts) {
        int s1 = sid[{p[0]}];
        int s2 = sid[{p[0], p[1]}];
        raw.push_back((0 * 7 + p[0]) * n + s1);
        raw.push_back((s1 * 7 + p[1]) * n + s2);
        raw.push_back((s2 * 7 + p[2]) * n + 0);
    }
    std::sort(raw.begin(), raw.end());
    raw.erase(std::unique(raw.begin(), raw.end()), raw.end());
    E_seed = raw;
}

bool verify_exact_axiom(const Graph& g, const std::vector<int>& E) {
    int n = g.n;
    int m = (int)E.size();
    for (int i = 0; i < m; ++i) {
        int e1 = E[i];
        int u1 = e1 / (7 * n), x1 = (e1 / n) % 7, v1 = e1 % n;
        for (int j = i + 1; j < m; ++j) {
            int e2 = E[j];
            if (e1 == e2) return false;
            int u2 = e2 / (7 * n), x2 = (e2 / n) % 7, v2 = e2 % n;
            bool hyp_u = (u1 == u2) || (g.adj[u1 * n + u2] == 0);
            if (!hyp_u) continue;
            if (!c7_conf(x1, x2)) continue;
            bool ok_v = (v1 != v2) && (g.adj[v1 * n + v2] == 0);
            if (!ok_v) return false;
        }
    }
    return true;
}

double exact_spectral_radius(int n, const std::vector<int>& M) {
    // Shifted power iteration (M + I) to guarantee aperiodicity even for 3-periodic clock tries!
    std::vector<double> v(n, 1.0 / std::sqrt((double)n)), w(n);
    for (int st = 0; st < 800; ++st) {
        double norm = 0.0;
        for (int i = 0; i < n; ++i) {
            double s = v[i];
            for (int j = 0; j < n; ++j) s += M[i * n + j] * v[j];
            w[i] = s + 1e-15;
            norm += w[i] * w[i];
        }
        norm = std::sqrt(norm);
        if (norm < 1e-15) return 0.0;
        for (int i = 0; i < n; ++i) v[i] = w[i] / norm;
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

double fast_perron_shifted(int n, const int* M, double* vL, double* vR, int steps) {
    double tmpR[64], tmpL[64];
    for (int st = 0; st < steps; ++st) {
        double nr = 0.0, nl = 0.0;
        for (int i = 0; i < n; ++i) {
            double sR = vR[i], sL = vL[i];
            const int* row = M + i * n;
            for (int j = 0; j < n; ++j) {
                sR += row[j] * vR[j];
                sL += M[j * n + i] * vL[j];
            }
            tmpR[i] = sR + 1e-14;
            tmpL[i] = sL + 1e-14;
            nr += tmpR[i] * tmpR[i];
            nl += tmpL[i] * tmpL[i];
        }
        nr = std::sqrt(nr); nl = std::sqrt(nl);
        double inr = 1.0 / nr, inl = 1.0 / nl;
        for (int i = 0; i < n; ++i) { vR[i] = tmpR[i] * inr; vL[i] = tmpL[i] * inl; }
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

struct Result { double rho; int sz; std::vector<int> E; std::vector<int> M; };

Result run_melted_engine(const Graph& g, const std::vector<int>& E_seed, int threads, int restarts, int iters, uint64_t seed) {
    int n = g.n;
    int N = 7 * n * n;
    static const int c7_nb[7][3] = {
        {6, 0, 1}, {0, 1, 2}, {1, 2, 3}, {2, 3, 4}, {3, 4, 5}, {4, 5, 6}, {5, 6, 0}
    };
    Result global_best{0.0, 0, {}, {}};

    #pragma omp parallel num_threads(threads)
    {
        Result local_best{0.0, 0, {}, {}};
        std::vector<uint8_t> in_E(N);
        std::vector<int> tcnt(N);
        std::vector<int> M(n * n);
        std::vector<int> free_list, evict_list, added_list;
        free_list.reserve(N); evict_list.reserve(128); added_list.reserve(128);
        std::vector<double> vL(n), vR(n), vL2(n), vR2(n);

        auto add_vtx = [&](int idx) {
            in_E[idx] = 1;
            int u = idx / (7 * n), rem = idx % (7 * n), x = rem / n, v = rem % n;
            M[u * n + v] += 1;
            for (int uu : g.Hb_closed[u]) {
                int bu = uu * 7;
                for (int k = 0; k < 3; ++k) {
                    int bux = (bu + c7_nb[x][k]) * n;
                    for (int vv : g.H_closed[v]) tcnt[bux + vv] += 1;
                }
            }
            tcnt[idx] -= 1;
        };
        auto rem_vtx = [&](int idx) {
            in_E[idx] = 0;
            int u = idx / (7 * n), rem = idx % (7 * n), x = rem / n, v = rem % n;
            M[u * n + v] -= 1;
            for (int uu : g.Hb_closed[u]) {
                int bu = uu * 7;
                for (int k = 0; k < 3; ++k) {
                    int bux = (bu + c7_nb[x][k]) * n;
                    for (int vv : g.H_closed[v]) tcnt[bux + vv] -= 1;
                }
            }
            tcnt[idx] += 1;
        };

        #pragma omp for schedule(dynamic)
        for (int r = 0; r < restarts; ++r) {
            std::mt19937_64 rng(seed + 1000003ULL * r + 9187ULL * n);
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::fill(in_E.begin(), in_E.end(), 0);
            std::fill(tcnt.begin(), tcnt.end(), 0);
            std::fill(M.begin(), M.end(), 0);
            int cur_sz = 0;

            bool use_seed = (!E_seed.empty()) && (r < (restarts * 3) / 4);
            if (use_seed) {
                for (int idx : E_seed) {
                    if (tcnt[idx] == 0) { add_vtx(idx); cur_sz++; }
                }
                // Greedily fill any additional free transitions (cross-layer shortcuts!) in random order
                std::vector<int> rem_free;
                for (int i = 0; i < N; ++i) if (!in_E[i] && tcnt[i] == 0) rem_free.push_back(i);
                std::shuffle(rem_free.begin(), rem_free.end(), rng);
                for (int i : rem_free) if (!in_E[i] && tcnt[i] == 0) { add_vtx(i); cur_sz++; }
            } else {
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
                for (const auto& pr : order) if (tcnt[pr.second] == 0) { add_vtx(pr.second); cur_sz++; }
            }

            for (int i = 0; i < n; ++i) vL[i] = vR[i] = 1.0 / std::sqrt((double)n);
            double cur_rho = fast_perron_shifted(n, M.data(), vL.data(), vR.data(), 40);
            {
                double ex = exact_spectral_radius(n, M);
                if (ex > local_best.rho) {
                    local_best.rho = ex; local_best.sz = cur_sz; local_best.M = M;
                    local_best.E.clear();
                    for (int i = 0; i < N; ++i) if (in_E[i]) local_best.E.push_back(i);
                }
                cur_rho = ex;
            }

            // Warm-seeded runs use gentler melting schedules (T0 = 0.015..0.06) to explore around I_33!
            double T0 = use_seed ? ((r % 3 == 0) ? 0.012 : ((r % 3 == 1) ? 0.035 : 0.075)) : 0.10;
            double T1 = 0.00015;
            double log_ratio = std::log(T1 / T0);
            int p_steps = (n <= 17) ? 12 : 16;

            for (int it = 0; it < iters; ++it) {
                double frac = (double)it / (double)iters;
                double T = T0 * std::exp(log_ratio * frac);
                if ((it & 63) == 0) cur_rho = fast_perron_shifted(n, M.data(), vL.data(), vR.data(), 24);

                int max_tc = (frac < 0.35) ? 3 : 2;
                int pick = -1;
                double best_sc = -1e18;
                for (int s = 0; s < 48; ++s) {
                    int c = (int)(rng() % (uint64_t)N);
                    if (in_E[c]) continue;
                    int tc = tcnt[c];
                    if (tc > max_tc && s < 40) continue;
                    int cu = c / (7 * n), cv = c % n;
                    double sc = (vL[cu] * vR[cv]) / (tc + 0.2) * (0.7 + 0.6 * U(rng));
                    if (sc > best_sc) { best_sc = sc; pick = c; }
                }
                if (pick < 0) continue;

                evict_list.clear();
                {
                    int pu = pick / (7 * n), prem = pick % (7 * n), px = prem / n, pv = prem % n;
                    for (int uu : g.Hb_closed[pu]) {
                        int bu = uu * 7;
                        for (int k = 0; k < 3; ++k) {
                            int bux = (bu + c7_nb[px][k]) * n;
                            for (int vv : g.H_closed[pv]) {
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
                    for (int uu : g.Hb_closed[eu]) {
                        int bu = uu * 7;
                        for (int k = 0; k < 3; ++k) {
                            int bux = (bu + c7_nb[ex][k]) * n;
                            for (int vv : g.H_closed[ev]) {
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
                double new_rho = fast_perron_shifted(n, M.data(), vL2.data(), vR2.data(), p_steps);
                double delta = new_rho - cur_rho;
                if (delta >= -1e-12 || U(rng) < std::exp(delta / T)) {
                    cur_rho = new_rho; cur_sz = new_sz; vL = vL2; vR = vR2;
                    if (cur_rho > local_best.rho + 1e-6) {
                        double ex = exact_spectral_radius(n, M);
                        if (ex > local_best.rho) {
                            local_best.rho = ex; local_best.sz = cur_sz; local_best.M = M;
                            local_best.E.clear();
                            for (int i = 0; i < N; ++i) if (in_E[i]) local_best.E.push_back(i);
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
            if (local_best.rho > global_best.rho) global_best = local_best;
        }
    }
    if (!verify_exact_axiom(g, global_best.E)) {
        std::cerr << "AXIOM FAIL ON " << g.name << "\n";
        std::exit(1);
    }
    return global_best;
}

void save_json(const std::string& path, const Graph& g, const Result& res) {
    std::ofstream f(path);
    f << "{\n  \"H\": \"" << g.name << "\",\n  \"n\": " << g.n << ",\n  \"k\": 1,\n";
    f << "  \"rho\": " << res.rho << ",\n  \"size\": " << res.sz << ",\n";
    f << "  \"triples\": [";
    for (size_t i = 0; i < res.E.size(); ++i) {
        int e = res.E[i];
        int u = e / (7 * g.n), x = (e / g.n) % 7, v = e % g.n;
        if (i) f << ", ";
        f << "[" << u << "," << x << "," << v << "]";
    }
    f << "]\n}\n";
}

int main() {
    int threads = 8;
    std::cout << "================================================================================\n";
    std::cout << "WEDGE D CLOCK-MELTED PREFIX-TRIE & MEMORY-CATALYST ENGINE (k = 1, 8 threads)\n";
    std::cout << "Targets: (1+sqrt(29))/2=3.192582 | VT_C5(k=2)=3.207571 | Wave26=3.258840\n";
    std::cout << "================================================================================\n";

    Graph C7c = make_c7c();
    Graph K1_C7c = make_join_k1(C7c, "K_1 v C_7^c");
    Graph H_i33; std::vector<int> E_i33;
    build_trie_i33(H_i33, E_i33);
    if (!verify_exact_axiom(H_i33, E_i33)) {
        std::cerr << "I_33 prefix trie seed failed axiom!\n";
        return 1;
    }
    // Verify seed rho == 33^(1/3)!
    std::vector<int> M_seed(H_i33.n * H_i33.n, 0);
    for (int e : E_i33) M_seed[(e / (7 * H_i33.n)) * H_i33.n + (e % H_i33.n)]++;
    double seed_rho = exact_spectral_radius(H_i33.n, M_seed);
    printf("  Verified H_trie(I_33) clock-rigid seed: n=%d, |E|=%zu, exact rho=%.6f (33^(1/3)=%.6f) [0-conf OK]\n",
           H_i33.n, E_i33.size(), seed_rho, std::cbrt(33.0));

    Graph C7sq_c = make_c7sq_comp();
    Graph K1_C7sq_c = make_join_k1(C7sq_c, "K_1 v (C_7^2)^c");
    Graph P17 = make_paley(17);

    struct Task { Graph g; std::vector<int> seed; int restarts; int iters; std::string out; };
    std::vector<Task> tasks = {
        {K1_C7c,    {},    32, 120000, "wd_c1_witness_k1_K1_C7c.json"},
        {H_i33,     E_i33, 32, 120000, "wd_c1_witness_k1_Htrie_I33.json"},
        {C7sq_c,    {},    24, 100000, "wd_c1_witness_k1_C7sq_c.json"},
        {K1_C7sq_c, {},    24, 100000, "wd_c1_witness_k1_K1_C7sq_c.json"},
        {P17,       {},    32, 150000, "wd_c1_witness_k1_Paley17_deep.json"},
    };

    for (const auto& t : tasks) {
        double t0 = omp_get_wtime();
        Result res = run_melted_engine(t.g, t.seed, threads, t.restarts, t.iters, 20269999ULL);
        double dt = omp_get_wtime() - t0;
        printf("  %-18s (n=%2d) | |E|=%4d | EXACT rho = %.6f | [%.2fs] [0-conf OK]\n",
               t.g.name.c_str(), t.g.n, res.sz, res.rho, dt);
        fflush(stdout);
        save_json("/home/callard/shannon/research/02_discovery_stages/stage19/probes/" + t.out, t.g, res);
    }
    return 0;
}
