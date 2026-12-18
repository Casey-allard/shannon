/*
 * Stage 26 Cycle 1 — Frontier L-B Probe:
 *   Genuinely Nonlinear Degree-2+ Algebraic Varieties, Quadratic-Twist Quotients Q(F),
 *   Degree-2 Matrix-Pencil Fiber Switches (C_7 cousin of J_4/S_8/S_16), & Gold/Bent
 *   Polynomials over F_7^d (plus C_7^c positive calibration!).
 *
 * Asymptotic Litmus Test:
 *   If this succeeds, it moves the certified asymptotic corridor
 *   3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward by constructing a genuinely
 *   nonlinear degree-2+ algebraic variety or weighted nonlinear quotient Q(F) over F_7^d
 *   whose verified direct rate alpha_w(Q(F))^(1/d) or blow-up rate alpha_w(Q(F)^k)^(1/(kd))
 *   strictly exceeds 3.258840066218353 (breaking linear-code LinearPrimeCayley collapse
 *   and linear Quotient-theta collapse via x-dependent quadratic polarization).
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double CERT_LB = 3.258840066218353;

inline int mod7(int x) {
    x %= 7;
    return x < 0 ? x + 7 : x;
}

// Check adjacency in C_7^d (is_compl=false) or (C_7^c)^d (is_compl=true)
// Note: in C_7, closed neighborhood diff is {0, 1, 6}.
// In C_7^c, closed neighborhood diff is {0, 2, 3, 4, 5}.
inline bool is_close_coord(int a, int b, bool is_compl) {
    int d = a - b;
    if (d < 0) d += 7;
    if (!is_compl) return (d == 0 || d == 1 || d == 6);
    else return (d != 1 && d != 6);
}

struct QuotientStats {
    std::string name;
    int d, r, Q_size;
    int n_ef_fibers;        // fibers with 0 internal edges
    int max_ef_weight;      // largest pure EF fiber
    int total_ef_verts;
    int total_peeled_verts; // sum of greedy-MIS weights of all fibers
    int best_direct_ef;     // MIS on pure EF fibers only
    int best_direct_peel;   // MIS on all peeled fibers
    double rate_ef;
    double rate_peel;
    double avg_internal_edges;
    double random_expected_edges;
    // Save top graph for exact Python SDP / CP-SAT
    std::vector<int> node_weights;
    std::vector<std::pair<int, int>> edges;
};

// Enumerate all neighbors of x in C_7^d (3^d - 1 neighbors) or (C_7^c)^d (5^d - 1 neighbors)
// Precompute powers of 7
static int pow7[9] = {1, 7, 49, 343, 2401, 16807, 117649, 823543, 5764801};

// Build exact nonlinear quotient Q(F) given fiber label f_id[x] in [0, 7^r) for x in [0, 7^d)
QuotientStats evaluate_map(const std::string& name, int d, int r,
                           const std::vector<int>& f_id, bool is_compl,
                           bool export_graph = false) {
    int N = pow7[d];
    int Q = pow7[r];
    std::vector<std::vector<int>> fibers(Q);
    for (int x = 0; x < N; ++x) fibers[f_id[x]].push_back(x);

    // Precompute neighbor offsets in base-7 coordinate representation
    int delta_vals_c7[3] = {0, 1, 6};
    int delta_vals_c7c[5] = {0, 2, 3, 4, 5};
    int k_nbr = is_compl ? 5 : 3;
    int* dvals = is_compl ? delta_vals_c7c : delta_vals_c7;
    int n_nbr = 1;
    for (int i = 0; i < d; ++i) n_nbr *= k_nbr;

    // Decode coordinates of all N vertices once? Faster: decode on the fly
    // Wait: for d <= 6, N = 117649, checking neighbors of each x via recursion is super fast!
    // Check internal edges of each fiber & collect peeled independent sets P_s!
    std::vector<uint8_t> fiber_is_ef(Q, 1);
    std::vector<int> internal_edges(Q, 0);
    std::vector<int> selected_id(N, -1); // -1 if peeled out, else fiber index s

    // Fast recursive neighbor check for vertex x
    int x_dig[8];
    auto decode = [&](int x) {
        for (int i = 0; i < d; ++i) { x_dig[i] = x % 7; x /= 7; }
    };

    // Pass 1: count internal conflicts per fiber & greedily peel non-EF fibers
    // First mark each vertex with its fiber; iterate over fibers
    std::vector<int> peel_w(Q, 0);
    int n_ef = 0;
    int max_ef_w = 0;
    int tot_ef_v = 0;
    int tot_peel_v = 0;
    long long sum_int_edges = 0;
    double sum_exp_edges = 0.0;
    double edge_prob = (double)(n_nbr - 1) / (double)N;

    // For d <= 5 (N <= 16807) and C_7 (n_nbr = 243), enumerating all neighbors of x takes 4M ops (< 5 ms)!
    // For d = 6 (N = 117649) and C_7 (n_nbr = 729), 85M ops (~40 ms)!
    // Precompute all n_nbr shift patterns!
    std::vector<std::array<uint8_t, 8>> shifts(n_nbr);
    for (int m = 0; m < n_nbr; ++m) {
        int tmp = m;
        for (int i = 0; i < d; ++i) {
            shifts[m][i] = (uint8_t)dvals[tmp % k_nbr];
            tmp /= k_nbr;
        }
    }

    // Precompute decoded digits for all N
    std::vector<std::array<uint8_t, 8>> digs(N);
    for (int x = 0; x < N; ++x) {
        int tmp = x;
        for (int i = 0; i < d; ++i) {
            digs[x][i] = (uint8_t)(tmp % 7);
            tmp /= 7;
        }
    }

    // Helper: add shift m to x -> y
    auto apply_shift = [&](int x, int m) -> int {
        int y = 0;
        for (int i = d - 1; i >= 0; --i) {
            int s = digs[x][i] + shifts[m][i];
            if (s >= 7) s -= 7;
            y = y * 7 + s;
        }
        return y;
    };

    // Count internal edges per fiber & select greedy MIS inside each fiber
    // First quick pass: count internal edges (skip m=0 which is shift 0)
    for (int s = 0; s < Q; ++s) {
        const auto& fv = fibers[s];
        int sz = (int)fv.size();
        sum_exp_edges += 0.5 * (double)sz * (double)(sz - 1) * edge_prob;
        if (sz == 0) continue;
        int ie = 0;
        if (sz <= 80 && n_nbr > sz * 2) {
            // Pairwise check is faster when fiber is small
            for (int i = 0; i < sz; ++i) {
                int u = fv[i];
                for (int j = i + 1; j < sz; ++j) {
                    int v = fv[j];
                    bool cl = true;
                    for (int c = 0; c < d; ++c) {
                        if (!is_close_coord(digs[u][c], digs[v][c], is_compl)) {
                            cl = false; break;
                        }
                    }
                    if (cl) ie++;
                }
            }
        } else {
            for (int u : fv) {
                for (int m = 1; m < n_nbr; ++m) {
                    int v = apply_shift(u, m);
                    if (v > u && f_id[v] == s) ie++;
                }
            }
        }
        internal_edges[s] = ie;
        sum_int_edges += ie;
        if (ie == 0) {
            fiber_is_ef[s] = 1;
            n_ef++;
            if (sz > max_ef_w) max_ef_w = sz;
            tot_ef_v += sz;
            peel_w[s] = sz;
            tot_peel_v += sz;
            for (int u : fv) selected_id[u] = s;
        } else {
            fiber_is_ef[s] = 0;
            // Greedy MIS inside fiber s (order by lowest internal degree)
            if (sz <= 500) {
                std::vector<std::vector<int>> ladj(sz);
                for (int i = 0; i < sz; ++i) {
                    int u = fv[i];
                    for (int j = i + 1; j < sz; ++j) {
                        int v = fv[j];
                        bool cl = true;
                        for (int c = 0; c < d; ++c) {
                            if (!is_close_coord(digs[u][c], digs[v][c], is_compl)) {
                                cl = false; break;
                            }
                        }
                        if (cl) {
                            ladj[i].push_back(j);
                            ladj[j].push_back(i);
                        }
                    }
                }
                std::vector<int> deg(sz);
                for (int i = 0; i < sz; ++i) deg[i] = (int)ladj[i].size();
                std::vector<uint8_t> alive(sz, 1);
                int cnt = 0;
                while (true) {
                    int best_i = -1, best_d = 1e9;
                    for (int i = 0; i < sz; ++i) {
                        if (alive[i] && deg[i] < best_d) { best_d = deg[i]; best_i = i; }
                    }
                    if (best_i < 0) break;
                    selected_id[fv[best_i]] = s;
                    cnt++;
                    alive[best_i] = 0;
                    for (int nb : ladj[best_i]) {
                        if (alive[nb]) {
                            alive[nb] = 0;
                            for (int w : ladj[nb]) if (alive[w]) deg[w]--;
                        }
                    }
                }
                peel_w[s] = cnt;
                tot_peel_v += cnt;
            } else {
                // Fast sequential greedy for very large fibers
                int cnt = 0;
                std::vector<uint8_t> blocked(N, 0);
                for (int u : fv) {
                    if (!blocked[u]) {
                        selected_id[u] = s;
                        cnt++;
                        blocked[u] = 1;
                        for (int m = 1; m < n_nbr; ++m) blocked[apply_shift(u, m)] = 1;
                    }
                }
                peel_w[s] = cnt;
                tot_peel_v += cnt;
            }
        }
    }

    // Build exact conflict graph Q_peel(F) among selected vertices
    int n_words = (Q + 63) / 64;
    std::vector<std::vector<uint64_t>> adj_bits(Q, std::vector<uint64_t>(n_words, 0ULL));
    for (int x = 0; x < N; ++x) {
        int s1 = selected_id[x];
        if (s1 < 0) continue;
        for (int m = 1; m < n_nbr; ++m) {
            int y = apply_shift(x, m);
            int s2 = selected_id[y];
            if (s2 >= 0 && s2 != s1) {
                adj_bits[s1][s2 >> 6] |= (1ULL << (s2 & 63));
            }
        }
    }

    // Solve weighted MIS on (a) pure EF fibers, (b) all peeled fibers
    // Multi-start randomized greedy by w / (1 + deg_w) + (1,2)-swap!
    auto solve_wmis = [&](bool ef_only) -> int {
        std::vector<int> active;
        for (int s = 0; s < Q; ++s) {
            if (peel_w[s] > 0 && (!ef_only || fiber_is_ef[s])) active.push_back(s);
        }
        if (active.empty()) return 0;
        std::mt19937_64 rng(42 + Q + d * 13);
        int best_val = 0;
        std::vector<int> active_pos(Q, -1);
        for (size_t i = 0; i < active.size(); ++i) active_pos[active[i]] = (int)i;
        int na = (int)active.size();
        std::vector<std::vector<int>> adj(na);
        for (int i = 0; i < na; ++i) {
            int s1 = active[i];
            for (int j = i + 1; j < na; ++j) {
                int s2 = active[j];
                if (adj_bits[s1][s2 >> 6] & (1ULL << (s2 & 63))) {
                    adj[i].push_back(j);
                    adj[j].push_back(i);
                }
            }
        }

        for (int trial = 0; trial < 24; ++trial) {
            std::vector<uint8_t> alive(na, 1), inS(na, 0);
            int cur_w = 0;
            while (true) {
                int pick = -1;
                double best_sc = -1e18;
                for (int i = 0; i < na; ++i) {
                    if (!alive[i]) continue;
                    int s = active[i];
                    int nb_w = 0;
                    for (int nb : adj[i]) if (alive[nb]) nb_w += peel_w[active[nb]];
                    double sc;
                    if (trial == 0) sc = (double)peel_w[s] / (double)(peel_w[s] + nb_w);
                    else if (trial == 1) sc = (double)peel_w[s] - 0.1 * nb_w;
                    else sc = ((double)peel_w[s] / (double)(peel_w[s] + nb_w + 1.0)) * (0.75 + 0.5 * ((double)(rng() & 1023) / 1024.0));
                    if (sc > best_sc) { best_sc = sc; pick = i; }
                }
                if (pick < 0) break;
                inS[pick] = 1;
                cur_w += peel_w[active[pick]];
                alive[pick] = 0;
                for (int nb : adj[pick]) alive[nb] = 0;
            }
            // Weighted (1,k)-swap local search
            std::vector<int> ccnt(na, 0);
            for (int i = 0; i < na; ++i) if (inS[i]) for (int nb : adj[i]) ccnt[nb]++;
            for (int pass = 0; pass < 15; ++pass) {
                bool imp = false;
                for (int i = 0; i < na; ++i) {
                    if (!inS[i]) continue;
                    std::vector<int> cands;
                    for (int nb : adj[i]) if (ccnt[nb] == 1) cands.push_back(nb);
                    if (cands.empty()) continue;
                    // Greedy best indep subset of cands
                    int add_w = 0;
                    std::vector<int> chosen;
                    std::sort(cands.begin(), cands.end(), [&](int a, int b) {
                        return peel_w[active[a]] > peel_w[active[b]];
                    });
                    for (int c : cands) {
                        bool ok = true;
                        for (int ch : chosen) {
                            if (adj_bits[active[c]][active[ch] >> 6] & (1ULL << (active[ch] & 63))) {
                                ok = false; break;
                            }
                        }
                        if (ok) { chosen.push_back(c); add_w += peel_w[active[c]]; }
                    }
                    if (add_w > peel_w[active[i]]) {
                        inS[i] = 0; cur_w -= peel_w[active[i]];
                        for (int nb : adj[i]) ccnt[nb]--;
                        for (int ch : chosen) {
                            inS[ch] = 1; cur_w += peel_w[active[ch]];
                            for (int nb : adj[ch]) ccnt[nb]++;
                        }
                        imp = true;
                    }
                }
                if (!imp) break;
            }
            if (cur_w > best_val) best_val = cur_w;
        }
        return best_val;
    };

    QuotientStats qs;
    qs.name = name;
    qs.d = d; qs.r = r; qs.Q_size = Q;
    qs.n_ef_fibers = n_ef;
    qs.max_ef_weight = max_ef_w;
    qs.total_ef_verts = tot_ef_v;
    qs.total_peeled_verts = tot_peel_v;
    qs.best_direct_ef = solve_wmis(true);
    qs.best_direct_peel = solve_wmis(false);
    qs.rate_ef = qs.best_direct_ef > 0 ? std::pow((double)qs.best_direct_ef, 1.0 / d) : 0.0;
    qs.rate_peel = qs.best_direct_peel > 0 ? std::pow((double)qs.best_direct_peel, 1.0 / d) : 0.0;
    qs.avg_internal_edges = (double)sum_int_edges / (double)Q;
    qs.random_expected_edges = sum_exp_edges / (double)Q;

    if (export_graph) {
        qs.node_weights = peel_w;
        for (int i = 0; i < Q; ++i) {
            if (peel_w[i] == 0) continue;
            for (int j = i + 1; j < Q; ++j) {
                if (peel_w[j] == 0) continue;
                if (adj_bits[i][j >> 6] & (1ULL << (j & 63))) {
                    qs.edges.push_back({i, j});
                }
            }
        }
    }
    return qs;
}

// Check if linear matrix H (r x d) has edge-free kernel in C_7^d (or C_7^c^d)
bool is_linear_ef(int d, int r, const std::vector<int>& H, bool is_compl) {
    int delta_vals_c7[3] = {0, 1, 6};
    int delta_vals_c7c[5] = {0, 2, 3, 4, 5};
    int k_nbr = is_compl ? 5 : 3;
    int* dvals = is_compl ? delta_vals_c7c : delta_vals_c7;
    int n_nbr = 1;
    for (int i = 0; i < d; ++i) n_nbr *= k_nbr;
    int vec[8];
    for (int m = 1; m < n_nbr; ++m) {
        int tmp = m;
        for (int i = 0; i < d; ++i) { vec[i] = dvals[tmp % k_nbr]; tmp /= k_nbr; }
        bool zero = true;
        for (int a = 0; a < r; ++a) {
            int sum = 0;
            for (int i = 0; i < d; ++i) sum += H[a * d + i] * vec[i];
            if (sum % 7 != 0) { zero = false; break; }
        }
        if (zero) return false;
    }
    return true;
}

std::vector<int> eval_quad_map(int d, int r, const std::vector<int>& H,
                               const std::vector<int>& Qmats) {
    // Qmats has r * d * d entries (upper triangular symmetric or arbitrary A_a)
    int N = pow7[d];
    std::vector<int> f_id(N);
    int x[8];
    for (int idx = 0; idx < N; ++idx) {
        int tmp = idx;
        for (int i = 0; i < d; ++i) { x[i] = tmp % 7; tmp /= 7; }
        int val = 0;
        for (int a = 0; a < r; ++a) {
            int s = 0;
            for (int i = 0; i < d; ++i) {
                s += H[a * d + i] * x[i];
                for (int j = i; j < d; ++j) {
                    int q = Qmats[(a * d + i) * d + j];
                    if (q) s += q * x[i] * x[j];
                }
            }
            val = val * 7 + (s % 7);
        }
        f_id[idx] = val;
    }
    return f_id;
}

// Find a random edge-free linear matrix H (r x d)
std::vector<int> find_ef_linear(int d, int r, bool is_compl, std::mt19937_64& rng) {
    std::vector<int> H(r * d);
    for (int tr = 0; tr < 200000; ++tr) {
        for (int i = 0; i < r * d; ++i) H[i] = (int)(rng() % 7);
        // Check full rank quickly? Just check EF (if EF, rank >= ... )
        if (is_linear_ef(d, r, H, is_compl)) return H;
    }
    return {};
}

// Find a 7-member edge-free matrix pencil B(t) = B0 + t * B1 (r2 x d2) where ALL 7 B(t) are EF!
bool find_ef_pencil(int d2, int r2, bool is_compl, std::mt19937_64& rng,
                    std::vector<int>& B0, std::vector<int>& B1) {
    B0 = find_ef_linear(d2, r2, is_compl, rng);
    if (B0.empty()) return false;
    B1.assign(r2 * d2, 0);
    std::vector<int> Bt(r2 * d2);
    for (int tr = 0; tr < 200000; ++tr) {
        bool nz = false;
        for (int i = 0; i < r2 * d2; ++i) {
            // Try sparse and dense B1
            B1[i] = (tr < 50000 && (rng() % 3 != 0)) ? 0 : (int)(rng() % 7);
            if (B1[i]) nz = true;
        }
        if (!nz) continue;
        // Require B1 not a scalar multiple of B0 (check 2 rows or just try)
        bool all_ok = true;
        for (int t = 1; t < 7; ++t) {
            for (int i = 0; i < r2 * d2; ++i) Bt[i] = (B0[i] + t * B1[i]) % 7;
            if (!is_linear_ef(d2, r2, Bt, is_compl)) { all_ok = false; break; }
        }
        if (all_ok) return true;
    }
    return false;
}

void write_graph_json(const std::string& path, const std::vector<QuotientStats>& graphs) {
    std::ofstream out(path);
    out << "[\n";
    for (size_t gi = 0; gi < graphs.size(); ++gi) {
        const auto& g = graphs[gi];
        out << "  {\n";
        out << "    \"name\": \"" << g.name << "\", \"d\": " << g.d << ", \"r\": " << g.r
            << ", \"Q_size\": " << g.Q_size << ", \"n_ef_fibers\": " << g.n_ef_fibers
            << ", \"max_ef_weight\": " << g.max_ef_weight
            << ", \"best_direct_ef\": " << g.best_direct_ef
            << ", \"best_direct_peel\": " << g.best_direct_peel
            << ", \"rate_ef\": " << std::fixed << std::setprecision(6) << g.rate_ef
            << ", \"rate_peel\": " << g.rate_peel
            << ", \"avg_int_edges\": " << g.avg_internal_edges
            << ", \"exp_rand_edges\": " << g.random_expected_edges << ",\n";
        out << "    \"weights\": [";
        for (size_t i = 0; i < g.node_weights.size(); ++i)
            out << g.node_weights[i] << (i + 1 < g.node_weights.size() ? "," : "");
        out << "],\n    \"edges\": [";
        for (size_t i = 0; i < g.edges.size(); ++i)
            out << "[" << g.edges[i].first << "," << g.edges[i].second << "]"
                << (i + 1 < g.edges.size() ? "," : "");
        out << "]\n  }" << (gi + 1 < graphs.size() ? "," : "") << "\n";
    }
    out << "]\n";
}

int main() {
    omp_set_num_threads(12);
    std::printf("=== Stage 26 Cycle 1 — Frontier L-B: Degree-2+ Algebraic Varieties & Nonlinear Quotients Q(F) over F_7^d ===\n");
    std::fflush(stdout);
    std::mt19937_64 rng(20261210ULL);
    std::vector<QuotientStats> exported;

    // =========================================================================
    // CALIBRATION: C_7^c at d = 4 (Linear Theta_lin = 7^(1/3) = 1.9129 => 13.39; True alpha >= 17, rate 2.0305!)
    // =========================================================================
    std::printf("\n--- CALIBRATION: (C_7^c)^4 (Linear ceiling 7^(4/3)=13.39, True alpha >= 17) ---\n");
    {
        int d = 4, r = 3;
        auto H0 = find_ef_linear(d, r, true, rng);
        if (!H0.empty()) {
            std::vector<int> Z(r * d * d, 0);
            auto f0 = eval_quad_map(d, r, H0, Z);
            auto qs0 = evaluate_map("C7c_d4_linear_r3", d, r, f0, true, true);
            std::printf("  Linear [4,1] C7c: ef_fib=%d, direct_ef=%d (%.4f), direct_peel=%d (%.4f), int_e=%.2f (rand=%.2f)\n",
                        qs0.n_ef_fibers, qs0.best_direct_ef, qs0.rate_ef, qs0.best_direct_peel, qs0.rate_peel,
                        qs0.avg_internal_edges, qs0.random_expected_edges);
            exported.push_back(qs0);

            // Quadratic perturbations on C7c^4 (r=3 -> Q=343)
            int best_ef_c7c = qs0.best_direct_ef, best_peel_c7c = qs0.best_direct_peel;
            QuotientStats best_qs = qs0;
            for (int tr = 0; tr < 120; ++tr) {
                std::vector<int> Qm(r * d * d, 0);
                // Mix of rank-1, rank-2, and sparse quadratic perturbations
                int nterms = 1 + (int)(rng() % 6);
                for (int t = 0; t < nterms; ++t) {
                    int a = (int)(rng() % r);
                    int i = (int)(rng() % d);
                    int j = i + (int)(rng() % (d - i));
                    Qm[(a * d + i) * d + j] = 1 + (int)(rng() % 6);
                }
                auto fq = eval_quad_map(d, r, H0, Qm);
                auto qsq = evaluate_map("C7c_d4_quad_pert", d, r, fq, true, false);
                if (qsq.best_direct_peel > best_peel_c7c ||
                    (qsq.best_direct_peel == best_peel_c7c && qsq.best_direct_ef > best_ef_c7c)) {
                    best_peel_c7c = qsq.best_direct_peel;
                    best_ef_c7c = qsq.best_direct_ef;
                    best_qs = evaluate_map("C7c_d4_quad_pert_best", d, r, fq, true, true);
                }
            }
            std::printf("  Quad-Perturb C7c^4 (120 trials): best_ef=%d (%.4f), best_peel=%d (%.4f) [vs Linear 13.39!]\n",
                        best_ef_c7c, std::pow((double)best_ef_c7c, 0.25), best_peel_c7c, std::pow((double)best_peel_c7c, 0.25));
            exported.push_back(best_qs);

            // Also pure quadratic (H=0) on C7c^4 with r=3
            int best_pure_peel = 0, best_pure_ef = 0;
            for (int tr = 0; tr < 60; ++tr) {
                std::vector<int> Hzero(r * d, 0), Qm(r * d * d, 0);
                for (int a = 0; a < r; ++a)
                    for (int i = 0; i < d; ++i)
                        for (int j = i; j < d; ++j)
                            if (rng() % 3 == 0) Qm[(a * d + i) * d + j] = 1 + (int)(rng() % 6);
                auto fq = eval_quad_map(d, r, Hzero, Qm);
                auto qsq = evaluate_map("C7c_d4_pure_quad", d, r, fq, true, false);
                if (qsq.best_direct_peel > best_pure_peel) best_pure_peel = qsq.best_direct_peel;
                if (qsq.best_direct_ef > best_pure_ef) best_pure_ef = qsq.best_direct_ef;
            }
            std::printf("  Pure-Quad C7c^4 (60 trials): best_ef=%d, best_peel=%d (%.4f)\n",
                        best_pure_ef, best_pure_peel, std::pow((double)best_pure_peel, 0.25));
        }
        std::fflush(stdout);
    }

    // =========================================================================
    // MAIN TARGET 1: C_7^5 (Gate = 368; Linear EF(5,2) has theta_w^(1/5) = 3.2702 > 3.25884!)
    // =========================================================================
    std::printf("\n--- TARGET 1: C_7^5 Quadratic Varieties & Nonlinear Quotients Q(F) (Gate = 368) ---\n");
    {
        int d = 5, r = 3; // Q = 343 fibers, avg size 49
        // Exact EF(5,2) linear baseline
        auto H5 = find_ef_linear(5, 3, false, rng);
        std::vector<int> Z(r * d * d, 0);
        auto f_lin = eval_quad_map(5, 3, H5, Z);
        auto qs_lin = evaluate_map("C7_d5_linear_EF52", 5, 3, f_lin, false, true);
        std::printf("  Linear EF(5,2): ef_fib=%d, max_w=%d, direct_ef=%d (%.5f), peel=%d, int_e=%.2f (rand=%.2f)\n",
                    qs_lin.n_ef_fibers, qs_lin.max_ef_weight, qs_lin.best_direct_ef, qs_lin.rate_ef,
                    qs_lin.best_direct_peel, qs_lin.avg_internal_edges, qs_lin.random_expected_edges);
        exported.push_back(qs_lin);

        // 1A. Structured Quadratic Perturbations of EF(5,2):
        //     (i) Rank-1 (c^T x)^2 added to row a
        //     (ii) Rank-2 bilinear (c1^T x)(c2^T x) & anisotropic (c1^T x)^2 + (c2^T x)^2
        //     (iii) Sparse / cyclic x_i x_{i+1}
        //     (iv) Dense random quadratic
        struct FamResult { int best_ef = 0, best_peel = 0, max_ef_fib = 0; double sum_ratio = 0.0; int cnt = 0; std::vector<int> best_fid; std::string best_tag; };
        std::vector<std::string> fam_names = {"rank1_pert", "rank2_aniso_pert", "bilinear_pert", "dense_quad_pert", "pure_quad_H0"};
        for (int fam = 0; fam < 5; ++fam) {
            FamResult fr;
            int ntr = (fam == 4) ? 40 : 80;
            #pragma omp parallel
            {
                int tid = omp_get_thread_num();
                std::mt19937_64 lrng(900000ULL + fam * 10000 + tid * 331);
                FamResult lfr;
                #pragma omp for schedule(dynamic)
                for (int tr = 0; tr < ntr; ++tr) {
                    std::vector<int> Huse = (fam == 4) ? std::vector<int>(r * d, 0) : H5;
                    // For variety, re-sample Huse occasionally for fam < 4
                    if (fam < 4 && tr % 16 == 8) {
                        auto Htmp = find_ef_linear(5, 3, false, lrng);
                        if (!Htmp.empty()) Huse = Htmp;
                    }
                    std::vector<int> Qm(r * d * d, 0);
                    if (fam == 0) {
                        // Rank-1: add v_a * (c^T x)^2
                        int c[5], v[3];
                        for (int i = 0; i < 5; ++i) c[i] = (int)(lrng() % 7);
                        for (int a = 0; a < 3; ++a) v[a] = (int)(lrng() % 7);
                        if (v[0] + v[1] + v[2] == 0) v[0] = 1;
                        for (int a = 0; a < 3; ++a)
                            for (int i = 0; i < 5; ++i)
                                for (int j = i; j < 5; ++j)
                                    Qm[(a * 5 + i) * 5 + j] = (v[a] * (i == j ? 1 : 2) * c[i] * c[j]) % 7;
                    } else if (fam == 1) {
                        // Rank-2 anisotropic: v_a * ((c1^T x)^2 + (c2^T x)^2)
                        int c1[5], c2[5], v[3];
                        for (int i = 0; i < 5; ++i) { c1[i] = (int)(lrng() % 7); c2[i] = (int)(lrng() % 7); }
                        for (int a = 0; a < 3; ++a) v[a] = (int)(lrng() % 7);
                        if (v[0] + v[1] + v[2] == 0) v[0] = 1;
                        for (int a = 0; a < 3; ++a)
                            for (int i = 0; i < 5; ++i)
                                for (int j = i; j < 5; ++j) {
                                    int coef = (i == j ? 1 : 2) * (c1[i] * c1[j] + c2[i] * c2[j]);
                                    Qm[(a * 5 + i) * 5 + j] = (v[a] * coef) % 7;
                                }
                    } else if (fam == 2) {
                        // Sparse bilinear: 1..3 cross terms x_i x_j
                        int nt = 1 + (int)(lrng() % 3);
                        for (int t = 0; t < nt; ++t) {
                            int a = (int)(lrng() % 3);
                            int i = (int)(lrng() % 5);
                            int j = i + (int)(lrng() % (5 - i));
                            Qm[(a * 5 + i) * 5 + j] = 1 + (int)(lrng() % 6);
                        }
                    } else {
                        // Dense quadratic (perturbed or pure)
                        for (int a = 0; a < 3; ++a)
                            for (int i = 0; i < 5; ++i)
                                for (int j = i; j < 5; ++j)
                                    if (lrng() % 2 == 0) Qm[(a * 5 + i) * 5 + j] = 1 + (int)(lrng() % 6);
                    }
                    auto fid = eval_quad_map(5, 3, Huse, Qm);
                    auto qs = evaluate_map(fam_names[fam], 5, 3, fid, false, false);
                    lfr.cnt++;
                    lfr.sum_ratio += (qs.random_expected_edges > 0) ? (qs.avg_internal_edges / qs.random_expected_edges) : 0.0;
                    if (qs.n_ef_fibers > lfr.max_ef_fib) lfr.max_ef_fib = qs.n_ef_fibers;
                    if (qs.best_direct_peel > lfr.best_peel) {
                        lfr.best_peel = qs.best_direct_peel;
                        lfr.best_fid = fid;
                        lfr.best_tag = "C7_d5_" + fam_names[fam];
                    }
                    if (qs.best_direct_ef > lfr.best_ef) lfr.best_ef = qs.best_direct_ef;
                }
                #pragma omp critical
                {
                    fr.cnt += lfr.cnt;
                    fr.sum_ratio += lfr.sum_ratio;
                    if (lfr.max_ef_fib > fr.max_ef_fib) fr.max_ef_fib = lfr.max_ef_fib;
                    if (lfr.best_ef > fr.best_ef) fr.best_ef = lfr.best_ef;
                    if (lfr.best_peel > fr.best_peel) {
                        fr.best_peel = lfr.best_peel;
                        fr.best_fid = lfr.best_fid;
                        fr.best_tag = lfr.best_tag;
                    }
                }
            }
            std::printf("  d=5 %-16s (%2d tr): max_ef_fib=%3d, best_ef=%3d (%.5f), best_peel=%3d (%.5f), E/E_rand=%.3f\n",
                        fam_names[fam].c_str(), fr.cnt, fr.max_ef_fib,
                        fr.best_ef, fr.best_ef > 0 ? std::pow((double)fr.best_ef, 0.2) : 0.0,
                        fr.best_peel, fr.best_peel > 0 ? std::pow((double)fr.best_peel, 0.2) : 0.0,
                        fr.sum_ratio / fr.cnt);
            std::fflush(stdout);
            if (!fr.best_fid.empty()) {
                exported.push_back(evaluate_map(fr.best_tag, 5, 3, fr.best_fid, false, true));
            }
        }

        // 1B. Degree-2 Matrix-Pencil Fiber-Switch Varieties on C_7^5:
        //     Split d = 1 + 4: u in F_7, v in F_7^4; F(u, v) = (u, (B0 + u*B1)*v) in F_7^3!
        //     (Where ALL 7 matrices B0 + t*B1 are EF(4, 2) codes!)
        std::printf("  Searching 7-member EF(4,2) matrix pencils B0 + t*B1 for degree-2 fiber switch in C_7^5...\n");
        std::fflush(stdout);
        int pencils_found = 0;
        int best_pen_ef = 0, best_pen_peel = 0;
        std::vector<int> best_pen_fid;
        for (int tr = 0; tr < 30; ++tr) {
            std::vector<int> B0, B1;
            if (!find_ef_pencil(4, 2, false, rng, B0, B1)) continue;
            pencils_found++;
            // Evaluate F(u, v) = (u, (B0 + u*B1)*v + u*a + u^2*c) -> 343 fibers (ALL 343 ARE AUTOMATICALLY EF!)
            for (int twist = 0; twist < 5; ++twist) {
                int a0 = (int)(rng() % 7), a1 = (int)(rng() % 7);
                int c0 = (int)(rng() % 7), c1 = (int)(rng() % 7);
                std::vector<int> fid(pow7[5]);
                for (int idx = 0; idx < pow7[5]; ++idx) {
                    int tmp = idx;
                    int u = tmp % 7; tmp /= 7;
                    int v[4];
                    for (int i = 0; i < 4; ++i) { v[i] = tmp % 7; tmp /= 7; }
                    int s0 = (a0 * u + c0 * u * u) % 7;
                    int s1 = (a1 * u + c1 * u * u) % 7;
                    for (int i = 0; i < 4; ++i) {
                        s0 += (B0[0 * 4 + i] + u * B1[0 * 4 + i]) * v[i];
                        s1 += (B0[1 * 4 + i] + u * B1[1 * 4 + i]) * v[i];
                    }
                    fid[idx] = (u * 7 + (s0 % 7)) * 7 + (s1 % 7);
                }
                auto qs = evaluate_map("C7_d5_pencil_1_4", 5, 3, fid, false, false);
                if (qs.best_direct_ef > best_pen_ef) {
                    best_pen_ef = qs.best_direct_ef;
                    best_pen_peel = qs.best_direct_peel;
                    best_pen_fid = fid;
                }
            }
        }
        std::printf("  d=5 Matrix-Pencil (1+4, %d pencils): ALL 343 fibers EF! best_ef=%d (%.5f)\n",
                    pencils_found, best_pen_ef, best_pen_ef > 0 ? std::pow((double)best_pen_ef, 0.2) : 0.0);
        if (!best_pen_fid.empty()) {
            exported.push_back(evaluate_map("C7_d5_pencil_1_4_best", 5, 3, best_pen_fid, false, true));
        }

        // 1C. Gold / Planar / Trace-Quadratic Varieties over F_{7^5} -> F_7^3:
        //     Irreducible polynomial over F_7 of deg 5: x^5 + x + 4 (check or x^5 - x - 1? Let's verify irreducibility?
        //     Wait: x^5 + 4x + 1 over F_7? Better: use standard polynomial multiplication mod f(x),
        //     f(x) = x^5 + x + 3: check roots 0..6: 0->3,1->5,2->32+5=2,3->243+6=249=4,4->1024+7=1031=2,5->3125+8=3133=4,6->7776+9=7785=1.
        //     Even better: x^5 - 2 = x^5 + 5 is irreducible over F_7 iff 2 is not a 5th power mod 7 — wait gcd(5,6)=1 so EVERY element is a 5th power!
        //     Use Conway polynomial for F_{7^5}: x^5 + x + 4! Check roots: 0:4,1:6,2:38=3,3:250=5,4:1032=3,5:3134=5,6:7786=2. No roots!
        //     Wait: x^5 + x + 4 might factor as deg 2 * deg 3; let's test F(x) = proj(x^{7^k + 1} + beta*x) mod f(x) using any irreducibility test!)
        auto find_irred_deg5 = [&]() -> std::array<int, 5> {
            // f(x) = x^5 + c4 x^4 + ... + c0 is irred over F_7 iff gcd(x^{7^k}-x, f)=1 for k=1,2
            auto poly_mul = [](const std::vector<int>& a, const std::vector<int>& b, const std::array<int, 5>& c) {
                std::vector<int> res(9, 0);
                for (int i = 0; i < 5; ++i)
                    for (int j = 0; j < 5; ++j)
                        res[i + j] = (res[i + j] + a[i] * b[j]) % 7;
                for (int i = 8; i >= 5; --i) {
                    if (res[i]) {
                        int lead = res[i];
                        res[i] = 0;
                        for (int k = 0; k < 5; ++k)
                            res[i - 5 + k] = (res[i - 5 + k] + 7 - (lead * c[k]) % 7) % 7;
                    }
                }
                res.resize(5);
                return res;
            };
            auto poly_pow = [&](std::vector<int> base, int64_t e, const std::array<int, 5>& c) {
                std::vector<int> r(5, 0); r[0] = 1;
                while (e > 0) {
                    if (e & 1) r = poly_mul(r, base, c);
                    base = poly_mul(base, base, c);
                    e >>= 1;
                }
                return r;
            };
            for (int c1 = 1; c1 < 7; ++c1) {
                for (int c0 = 1; c0 < 7; ++c0) {
                    std::array<int, 5> c = {c0, c1, 0, 0, 0}; // x^5 + c1*x + c0
                    std::vector<int> x = {0, 1, 0, 0, 0};
                    auto x7 = poly_pow(x, 7, c);
                    auto x49 = poly_pow(x, 49, c);
                    auto x75 = poly_pow(x, 16807, c);
                    // Check x^{7^5} == x AND x^7 != x AND x^49 != x (since 5 is prime, x^{7^5}=x & no roots & no deg-2 factor <=> irred!)
                    // Wait: x^7 - x could share a root; check no roots explicitly AND check x^{7^5} == x!
                    bool has_root = false;
                    for (int v = 0; v < 7; ++v) {
                        int val = (v*v*v*v*v + c1*v + c0) % 7;
                        if (val == 0) has_root = true;
                    }
                    if (!has_root && x75 == x) return c;
                }
            }
            return {4, 1, 0, 0, 0};
        };
        auto irred5 = find_irred_deg5();
        auto f75_mul = [&](const std::array<int, 5>& a, const std::array<int, 5>& b) {
            int res[9] = {0};
            for (int i = 0; i < 5; ++i)
                for (int j = 0; j < 5; ++j)
                    res[i + j] = (res[i + j] + a[i] * b[j]) % 7;
            for (int i = 8; i >= 5; --i) {
                if (res[i]) {
                    int lead = res[i];
                    res[i] = 0;
                    for (int k = 0; k < 5; ++k)
                        res[i - 5 + k] = (res[i - 5 + k] + 7 - (lead * irred5[k]) % 7) % 7;
                }
            }
            std::array<int, 5> out;
            for (int i = 0; i < 5; ++i) out[i] = res[i];
            return out;
        };
        auto f75_pow = [&](std::array<int, 5> base, int e) {
            std::array<int, 5> r = {1, 0, 0, 0, 0};
            while (e > 0) {
                if (e & 1) r = f75_mul(r, base);
                base = f75_mul(base, base);
                e >>= 1;
            }
            return r;
        };
        // Precompute x^8 (k=1 Gold) and x^50 (k=2 Gold) and x^2 (square) in F_{7^5}
        int best_gold_peel = 0, best_gold_ef = 0;
        double gold_eratio = 0.0;
        for (int exp_pow : {2, 8, 50}) {
            std::vector<std::array<int, 5>> gx(pow7[5]);
            for (int idx = 0; idx < pow7[5]; ++idx) {
                std::array<int, 5> a;
                int tmp = idx;
                for (int i = 0; i < 5; ++i) { a[i] = tmp % 7; tmp /= 7; }
                gx[idx] = f75_pow(a, exp_pow);
            }
            // Test 15 random F_7-linear projections F_{7^5} -> F_7^3 of (alpha * x^{exp} + beta * x)
            int loc_ef = 0, loc_peel = 0;
            double loc_rat = 0.0;
            for (int tr = 0; tr < 15; ++tr) {
                int P[3][5];
                for (int a = 0; a < 3; ++a)
                    for (int i = 0; i < 5; ++i) P[a][i] = (int)(rng() % 7);
                std::vector<int> fid(pow7[5]);
                for (int idx = 0; idx < pow7[5]; ++idx) {
                    int val = 0;
                    for (int a = 0; a < 3; ++a) {
                        int s = 0;
                        for (int i = 0; i < 5; ++i) s += P[a][i] * gx[idx][i];
                        if (tr >= 5) { // add linear H5*x term!
                            int tmp = idx;
                            for (int i = 0; i < 5; ++i) { s += H5[a * 5 + i] * (tmp % 7); tmp /= 7; }
                        }
                        val = val * 7 + (s % 7);
                    }
                    fid[idx] = val;
                }
                auto qs = evaluate_map("C7_d5_gold", 5, 3, fid, false, false);
                if (qs.best_direct_ef > loc_ef) loc_ef = qs.best_direct_ef;
                if (qs.best_direct_peel > loc_peel) loc_peel = qs.best_direct_peel;
                loc_rat += qs.avg_internal_edges / qs.random_expected_edges;
            }
            std::printf("  d=5 F_{7^5} Gold/Planar x^%d (15 proj): best_ef=%d, best_peel=%d (%.5f), E/E_rand=%.3f\n",
                        exp_pow, loc_ef, loc_peel, loc_peel > 0 ? std::pow((double)loc_peel, 0.2) : 0.0, loc_rat / 15.0);
        }
        std::fflush(stdout);
    }

    // =========================================================================
    // MAIN TARGET 2: C_7^6 (Gate = 1,198; r = 3 => 343 fibers, avg 343 verts each!)
    // =========================================================================
    std::printf("\n--- TARGET 2: C_7^6 Matrix-Pencil Fiber-Switch & Quadratic Perturbations (Gate = 1,198) ---\n");
    {
        int d = 6, r = 3;
        auto H6 = find_ef_linear(6, 3, false, rng);
        if (!H6.empty()) {
            std::vector<int> Z(r * d * d, 0);
            auto f6 = eval_quad_map(6, 3, H6, Z);
            auto qs6 = evaluate_map("C7_d6_linear_EF63", 6, 3, f6, false, true);
            std::printf("  Linear [6,3]: ef_fib=%d, direct_ef=%d (%.5f), int_e=%.2f\n",
                        qs6.n_ef_fibers, qs6.best_direct_ef, qs6.rate_ef, qs6.avg_internal_edges);
            exported.push_back(qs6);

            // Rank-1 & sparse bilinear quadratic perturbations of [6,3]
            int best_ef6 = qs6.best_direct_ef, best_peel6 = qs6.best_direct_peel;
            std::vector<int> best_fid6;
            for (int tr = 0; tr < 30; ++tr) {
                std::vector<int> Qm(r * d * d, 0);
                if (tr < 15) {
                    int c[6], v[3];
                    for (int i = 0; i < 6; ++i) c[i] = (int)(rng() % 7);
                    for (int a = 0; a < 3; ++a) v[a] = (int)(rng() % 7);
                    if (v[0] + v[1] + v[2] == 0) v[0] = 1;
                    for (int a = 0; a < 3; ++a)
                        for (int i = 0; i < 6; ++i)
                            for (int j = i; j < 6; ++j)
                                Qm[(a * 6 + i) * 6 + j] = (v[a] * (i == j ? 1 : 2) * c[i] * c[j]) % 7;
                } else {
                    int a = (int)(rng() % 3), i = (int)(rng() % 6), j = i + (int)(rng() % (6 - i));
                    Qm[(a * 6 + i) * 6 + j] = 1 + (int)(rng() % 6);
                }
                auto fid = eval_quad_map(6, 3, H6, Qm);
                auto qs = evaluate_map("C7_d6_quad_pert", 6, 3, fid, false, false);
                if (qs.best_direct_peel > best_peel6) {
                    best_peel6 = qs.best_direct_peel;
                    best_fid6 = fid;
                }
                if (qs.best_direct_ef > best_ef6) best_ef6 = qs.best_direct_ef;
            }
            std::printf("  d=6 Quad-Pert of [6,3] (30 tr): best_ef=%d (%.5f), best_peel=%d (%.5f)\n",
                        best_ef6, std::pow((double)best_ef6, 1.0/6.0), best_peel6, std::pow((double)best_peel6, 1.0/6.0));
            if (!best_fid6.empty()) {
                exported.push_back(evaluate_map("C7_d6_quad_pert_best", 6, 3, best_fid6, false, true));
            }
        }

        // d=6 Matrix-Pencil (1 + 5): u in F_7, v in F_7^5; B(u) = B0 + u*B1 in EF(5, 3) (size 343 each, r2=2 => Q=7*49=343 fibers!)
        std::printf("  Searching 7-member EF(5,3) (r2=2) matrix pencils B0 + t*B1 for degree-2 fiber switch in C_7^6...\n");
        std::fflush(stdout);
        int pen6_found = 0, best_pen6 = 0;
        std::vector<int> best_pen6_fid;
        for (int tr = 0; tr < 15; ++tr) {
            std::vector<int> B0, B1;
            if (!find_ef_pencil(5, 2, false, rng, B0, B1)) continue;
            pen6_found++;
            for (int twist = 0; twist < 3; ++twist) {
                int a0 = (int)(rng() % 7), a1 = (int)(rng() % 7);
                int c0 = (int)(rng() % 7), c1 = (int)(rng() % 7);
                std::vector<int> fid(pow7[6]);
                for (int idx = 0; idx < pow7[6]; ++idx) {
                    int tmp = idx;
                    int u = tmp % 7; tmp /= 7;
                    int v[5];
                    for (int i = 0; i < 5; ++i) { v[i] = tmp % 7; tmp /= 7; }
                    int s0 = (a0 * u + c0 * u * u) % 7;
                    int s1 = (a1 * u + c1 * u * u) % 7;
                    for (int i = 0; i < 5; ++i) {
                        s0 += (B0[0 * 5 + i] + u * B1[0 * 5 + i]) * v[i];
                        s1 += (B0[1 * 5 + i] + u * B1[1 * 5 + i]) * v[i];
                    }
                    fid[idx] = (u * 7 + (s0 % 7)) * 7 + (s1 % 7);
                }
                auto qs = evaluate_map("C7_d6_pencil_1_5", 6, 3, fid, false, false);
                if (qs.best_direct_ef > best_pen6) {
                    best_pen6 = qs.best_direct_ef;
                    best_pen6_fid = fid;
                }
            }
        }
        std::printf("  d=6 Matrix-Pencil (1+5 EF(5,3), %d pencils): best_ef=%d (%.5f)\n",
                    pen6_found, best_pen6, best_pen6 > 0 ? std::pow((double)best_pen6, 1.0/6.0) : 0.0);
        if (!best_pen6_fid.empty()) {
            exported.push_back(evaluate_map("C7_d6_pencil_1_5_best", 6, 3, best_pen6_fid, false, true));
        }

        // ALSO d=6 Matrix-Pencil (2 + 4): u in F_7^2, v in F_7^4; B(L(u)) in EF(4,2) (fiber size 49, Q=7^4 -> wait, keep Q=343 via (u0+c*u1, B(L(u))v)!)
        // Wait: if we map (u, v) -> (u0, u1, B(u0)v) that's r=4 (2401 fibers of size 49)!
        // Let's also check direct 3-code / 7-code piecewise-affine fiber switches (even non-pencil arbitrary EF(5,3) codes C_0..C_6 across u in C_7)!
        std::vector<std::vector<int>> ef53_pool;
        for (int k = 0; k < 20; ++k) {
            auto H = find_ef_linear(5, 2, false, rng);
            if (!H.empty()) ef53_pool.push_back(H);
        }
        if (ef53_pool.size() >= 7) {
            int best_pw6 = 0;
            std::vector<int> best_pw6_fid;
            for (int tr = 0; tr < 20; ++tr) {
                std::vector<int> choice(7);
                for (int u = 0; u < 7; ++u) choice[u] = (int)(rng() % ef53_pool.size());
                std::vector<int> fid(pow7[6]);
                for (int idx = 0; idx < pow7[6]; ++idx) {
                    int tmp = idx;
                    int u = tmp % 7; tmp /= 7;
                    int v[5];
                    for (int i = 0; i < 5; ++i) { v[i] = tmp % 7; tmp /= 7; }
                    const auto& B = ef53_pool[choice[u]];
                    int s0 = 0, s1 = 0;
                    for (int i = 0; i < 5; ++i) { s0 += B[i] * v[i]; s1 += B[5 + i] * v[i]; }
                    fid[idx] = (u * 7 + (s0 % 7)) * 7 + (s1 % 7);
                }
                auto qs = evaluate_map("C7_d6_pw_7code", 6, 3, fid, false, false);
                if (qs.best_direct_ef > best_pw6) { best_pw6 = qs.best_direct_ef; best_pw6_fid = fid; }
            }
            std::printf("  d=6 Piecewise-Affine 7-Code Switch (u in C_7 -> EF(5,3), 20 tr): best_ef=%d (%.5f)\n",
                        best_pw6, best_pw6 > 0 ? std::pow((double)best_pw6, 1.0/6.0) : 0.0);
            if (!best_pw6_fid.empty()) {
                exported.push_back(evaluate_map("C7_d6_pw_7code_best", 6, 3, best_pw6_fid, false, true));
            }
        }
        std::fflush(stdout);
    }

    write_graph_json("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/probe_lb_quotients.json", exported);
    std::printf("\nExported %zu weighted nonlinear quotient graphs to primal/probe_lb_quotients.json\n", exported.size());
    return 0;
}
