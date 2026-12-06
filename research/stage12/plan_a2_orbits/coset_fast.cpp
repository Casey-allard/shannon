#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr int MAXD = 8;

static void rref_f7_nullspace(const std::vector<uint8_t>& P_in, int r, int d,
                              std::vector<std::vector<uint8_t>>& G_basis) {
    std::vector<std::vector<int>> M(r, std::vector<int>(d));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < d; ++j) M[i][j] = P_in[i * d + j] % 7;

    std::vector<int> pivs;
    int ri = 0;
    for (int c = 0; c < d && ri < r; ++c) {
        int piv = -1;
        for (int i = ri; i < r; ++i) {
            if (M[i][c] != 0) { piv = i; break; }
        }
        if (piv == -1) continue;
        std::swap(M[ri], M[piv]);
        int inv = 1;
        for (int t = 0; t < 5; ++t) inv = (inv * M[ri][c]) % 7; // a^5 mod 7
        for (int j = 0; j < d; ++j) M[ri][j] = (M[ri][j] * inv) % 7;
        for (int i = 0; i < r; ++i) {
            if (i != ri && M[i][c] != 0) {
                int fac = M[i][c];
                for (int j = 0; j < d; ++j)
                    M[i][j] = ((M[i][j] - fac * M[ri][j]) % 7 + 7) % 7;
            }
        }
        pivs.push_back(c);
        ri++;
    }
    G_basis.clear();
    std::vector<bool> is_piv(d, false);
    for (int c : pivs) is_piv[c] = true;
    for (int fc = 0; fc < d; ++fc) {
        if (is_piv[fc]) continue;
        std::vector<uint8_t> vec(d, 0);
        vec[fc] = 1;
        for (size_t i = 0; i < pivs.size(); ++i) {
            int pc = pivs[i];
            vec[pc] = (uint8_t)((7 - M[i][fc]) % 7);
        }
        G_basis.push_back(std::move(vec));
    }
}

static bool check_full_support(const std::vector<std::vector<uint8_t>>& G, int d, int min_dual_dist) {
    // min_dual_dist >= 2: no all-zero column in G
    // min_dual_dist >= 3: no two columns of G are proportional
    int k = (int)G.size();
    for (int j = 0; j < d; ++j) {
        bool nz = false;
        for (int i = 0; i < k; ++i) if (G[i][j] != 0) { nz = true; break; }
        if (!nz) return false;
    }
    if (min_dual_dist >= 3) {
        for (int j1 = 0; j1 < d; ++j1) {
            for (int j2 = j1 + 1; j2 < d; ++j2) {
                // Check if col j1 and col j2 are linearly dependent
                int ratio = -1;
                bool dep = true;
                for (int i = 0; i < k; ++i) {
                    int a = G[i][j1], b = G[i][j2];
                    if (a == 0 && b == 0) continue;
                    if (a == 0 || b == 0) { dep = false; break; }
                    int inv_a = 1;
                    for (int t = 0; t < 5; ++t) inv_a = (inv_a * a) % 7;
                    int cur = (b * inv_a) % 7;
                    if (ratio == -1) ratio = cur;
                    else if (ratio != cur) { dep = false; break; }
                }
                if (dep) return false;
            }
        }
    }
    return true;
}

// Bitset ILS for Maximum Independent Set on a graph of N vertices
// Using bitset adj[u] where bit v = 1 iff u and v CONFLICT
static int ils_mis_bitset(int N, const std::vector<std::vector<uint64_t>>& conflict_bits,
                          const std::vector<int>& weights,
                          int iters, uint64_t seed, std::vector<int>& best_sol) {
    int W = (N + 63) / 64;
    std::mt19937_64 rng(seed);
    std::vector<uint8_t> in_sol(N, 0);
    std::vector<int> tightness(N, 0); // number of selected vertices conflicting with v
    std::vector<int> sol;
    sol.reserve(256);

    auto add_v = [&](int u, int& cur_wt) {
        in_sol[u] = 1;
        sol.push_back(u);
        cur_wt += weights[u];
        const uint64_t* row = conflict_bits[u].data();
        for (int w = 0; w < W; ++w) {
            uint64_t m = row[w];
            while (m) {
                int b = __builtin_ctzll(m);
                tightness[(w << 6) + b]++;
                m &= m - 1;
            }
        }
    };

    auto rem_v = [&](int u, int& cur_wt) {
        in_sol[u] = 0;
        cur_wt -= weights[u];
        for (size_t i = 0; i < sol.size(); ++i) {
            if (sol[i] == u) { sol[i] = sol.back(); sol.pop_back(); break; }
        }
        const uint64_t* row = conflict_bits[u].data();
        for (int w = 0; w < W; ++w) {
            uint64_t m = row[w];
            while (m) {
                int b = __builtin_ctzll(m);
                tightness[(w << 6) + b]--;
                m &= m - 1;
            }
        }
    };

    std::vector<int> free_list;
    free_list.reserve(N);
    auto fill_maximal = [&](int& cur_wt, bool greedy_bias) {
        while (true) {
            free_list.clear();
            for (int v = 0; v < N; ++v) {
                if (!in_sol[v] && tightness[v] == 0) free_list.push_back(v);
            }
            if (free_list.empty()) break;
            int pick;
            if (greedy_bias && free_list.size() > 1) {
                int best_v = free_list[rng() % free_list.size()];
                int trials = std::min((int)free_list.size(), 8);
                for (int t = 1; t < trials; ++t) {
                    int cv = free_list[rng() % free_list.size()];
                    if (weights[cv] > weights[best_v]) best_v = cv;
                }
                pick = best_v;
            } else {
                pick = free_list[rng() % free_list.size()];
            }
            add_v(pick, cur_wt);
        }
    };

    int cur_wt = 0;
    fill_maximal(cur_wt, true);
    int best_wt = cur_wt;
    best_sol = sol;

    std::vector<int> one_tight;
    one_tight.reserve(N);

    for (int it = 0; it < iters; ++it) {
        // Try (1, 2) swaps: pick u not in sol with tightness[u] == 1
        for (int tries = 0; tries < 64; ++tries) {
            one_tight.clear();
            for (int v = 0; v < N; ++v) {
                if (!in_sol[v] && tightness[v] == 1) one_tight.push_back(v);
            }
            if (one_tight.empty()) break;
            int cand = one_tight[rng() % one_tight.size()];
            int blocker = -1;
            const uint64_t* crow = conflict_bits[cand].data();
            for (int s : sol) {
                if ((crow[s >> 6] >> (s & 63)) & 1ULL) { blocker = s; break; }
            }
            if (blocker == -1) break;
            int old_wt = cur_wt;
            std::vector<int> saved_sol = sol;
            rem_v(blocker, cur_wt);
            add_v(cand, cur_wt);
            fill_maximal(cur_wt, true);
            if (cur_wt > best_wt) {
                best_wt = cur_wt;
                best_sol = sol;
            } else if (cur_wt < old_wt && (rng() % 5 != 0)) {
                // Revert non-improving swap most of the time
                std::fill(in_sol.begin(), in_sol.end(), 0);
                std::fill(tightness.begin(), tightness.end(), 0);
                sol.clear();
                cur_wt = 0;
                for (int v : saved_sol) add_v(v, cur_wt);
                break;
            }
        }
        // Perturb: remove 1..3 vertices from sol and greedily refill
        int k_rem = std::min((int)sol.size(), 1 + (int)(rng() % 3));
        for (int t = 0; t < k_rem && !sol.empty(); ++t) {
            int idx = (int)(rng() % sol.size());
            rem_v(sol[idx], cur_wt);
        }
        fill_maximal(cur_wt, (rng() % 2 == 0));
        if (cur_wt > best_wt) {
            best_wt = cur_wt;
            best_sol = sol;
        }
        if ((it & 63) == 63 && !best_sol.empty()) {
            std::fill(in_sol.begin(), in_sol.end(), 0);
            std::fill(tightness.begin(), tightness.end(), 0);
            sol.clear();
            cur_wt = 0;
            for (int v : best_sol) add_v(v, cur_wt);
        }
    }
    return best_wt;
}

static int cmd_scan_full(int argc, char** argv) {
    // scan_full <d> <k> <min_dual_dist> <n_samples> <seed> <ils_iters> <out_file> [threads=10]
    if (argc < 8) {
        std::cerr << "Usage: coset_fast scan_full <d> <k> <min_dual_dist> <n_samples> <seed> <ils_iters> <out_file> [threads=10]\n";
        return 1;
    }
    int d = std::stoi(argv[2]);
    int k = std::stoi(argv[3]);
    int min_dd = std::stoi(argv[4]);
    int n_samples = std::stoi(argv[5]);
    uint64_t seed = std::stoull(argv[6]);
    int ils_iters = std::stoi(argv[7]);
    std::string out_file = argv[8];
    int threads = (argc > 9) ? std::min(10, std::stoi(argv[9])) : 10;
    omp_set_num_threads(threads);

    int r = d - k;
    int N = 1;
    for (int i = 0; i < r; ++i) N *= 7;
    int W = (N + 63) / 64;
    int L_sz = 1;
    for (int i = 0; i < k; ++i) L_sz *= 7;

    uint32_t pow7r[MAXD + 1];
    pow7r[0] = 1;
    for (int i = 1; i <= r; ++i) pow7r[i] = pow7r[i - 1] * 7;

    int p3 = 1;
    for (int i = 0; i < d; ++i) p3 *= 3;
    std::vector<std::vector<int8_t>> half_u;
    for (int m = 0; m < p3; ++m) {
        std::vector<int8_t> u(d);
        int t = m, first_nz = 0;
        for (int i = 0; i < d; ++i) {
            int rem = t % 3; t /= 3;
            u[i] = (int8_t)(rem == 0 ? 0 : (rem == 1 ? 1 : -1));
            if (first_nz == 0 && u[i] != 0) first_nz = u[i];
        }
        if (first_nz == 1) half_u.push_back(std::move(u));
    }
    int Hsz = (int)half_u.size();

    struct Res {
        int cosets;
        int M;
        int deg_sp;
        std::vector<uint8_t> P;
        std::vector<int> sol;
    };

    int best_cosets_global = 0;
    Res global_best{};
    uint64_t tested = 0;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed + 0x9e3779b97f4a7c15ULL * (uint64_t)(tid + 1));
        std::vector<uint8_t> P(r * d);
        std::vector<std::vector<uint8_t>> G_basis;
        std::vector<int> cols(d);
        std::vector<uint8_t> seen_sp(N, 0);
        std::vector<uint32_t> sp_list;
        std::vector<std::vector<uint64_t>> cbits(N, std::vector<uint64_t>(W, 0ULL));
        std::vector<int> weights(N, 1);

        // Predecode r-tuples
        std::vector<std::vector<uint8_t>> dec(N, std::vector<uint8_t>(r));
        for (int a = 0; a < N; ++a) {
            int t = a;
            for (int i = 0; i < r; ++i) { dec[a][i] = (uint8_t)(t % 7); t /= 7; }
        }

        #pragma omp for schedule(dynamic, 4)
        for (int s = 0; s < n_samples; ++s) {
            std::iota(cols.begin(), cols.end(), 0);
            for (int i = d - 1; i > 0; --i) {
                int j = (int)(rng() % (i + 1));
                std::swap(cols[i], cols[j]);
            }
            std::fill(P.begin(), P.end(), 0);
            for (int i = 0; i < r; ++i) P[i * d + cols[i]] = 1;
            for (int j = r; j < d; ++j) {
                int c = cols[j];
                for (int i = 0; i < r; ++i) P[i * d + c] = (uint8_t)(rng() % 7);
            }

            // Check full support first (super fast)
            rref_f7_nullspace(P, r, d, G_basis);
            if ((int)G_basis.size() != k) continue;
            if (!check_full_support(G_basis, d, min_dd)) continue;

            // Check independence
            bool indep = true;
            std::fill(seen_sp.begin(), seen_sp.end(), 0);
            sp_list.clear();
            for (int hi = 0; hi < Hsz; ++hi) {
                const auto& u = half_u[hi];
                uint32_t ip = 0, in = 0;
                for (int i = 0; i < r; ++i) {
                    int acc = 0;
                    for (int j = 0; j < d; ++j) acc += (int)P[i * d + j] * (int)u[j];
                    int mp = ((acc % 7) + 7) % 7;
                    int mn = (7 - mp) % 7;
                    ip += (uint32_t)mp * pow7r[i];
                    in += (uint32_t)mn * pow7r[i];
                }
                if (ip == 0) { indep = false; break; }
                if (!seen_sp[ip]) { seen_sp[ip] = 1; sp_list.push_back(ip); }
                if (!seen_sp[in]) { seen_sp[in] = 1; sp_list.push_back(in); }
            }
            if (!indep) continue;

            #pragma omp atomic
            tested++;

            // Build bitset conflict matrix for Cayley graph on [0, N)
            for (int a = 0; a < N; ++a) std::fill(cbits[a].begin(), cbits[a].end(), 0ULL);
            for (int a = 0; a < N; ++a) {
                const auto& sa = dec[a];
                uint64_t* row = cbits[a].data();
                for (uint32_t sidx : sp_list) {
                    const auto& sb = dec[sidx];
                    uint32_t b = 0;
                    for (int i = 0; i < r; ++i) {
                        uint8_t c = (uint8_t)((sa[i] + sb[i]) % 7);
                        b += (uint32_t)c * pow7r[i];
                    }
                    row[b >> 6] |= (1ULL << (b & 63));
                }
            }

            std::vector<int> sol;
            int cosets = ils_mis_bitset(N, cbits, weights, ils_iters, rng(), sol);

            #pragma omp critical
            {
                if (cosets > best_cosets_global) {
                    best_cosets_global = cosets;
                    global_best.cosets = cosets;
                    global_best.M = cosets * L_sz;
                    global_best.deg_sp = (int)sp_list.size();
                    global_best.P = P;
                    global_best.sol = sol;
                    std::cout << "[NEW BEST d=" << d << " k=" << k << "] cosets=" << cosets
                              << " M=" << (cosets * L_sz) << " deg_sp=" << sp_list.size()
                              << " (tested=" << tested << ")\n" << std::flush;
                }
            }
        }
    }

    std::ofstream out(out_file);
    out << "d=" << d << " k=" << k << " L=" << L_sz << " N=" << N
        << " cosets=" << global_best.cosets << " M=" << global_best.M
        << " deg_sp=" << global_best.deg_sp << " tested=" << tested << "\n";
    out << "P:";
    for (uint8_t v : global_best.P) out << " " << (int)v;
    out << "\nsol:";
    for (int v : global_best.sol) out << " " << v;
    out << "\n";
    std::cout << "DONE scan_full d=" << d << " k=" << k << " best_cosets=" << global_best.cosets
              << " best_M=" << global_best.M << " tested=" << tested << "\n";
    return 0;
}

static int cmd_solve_a2gr(int argc, char** argv) {
    // solve_a2gr <graph.a2gr> <iters> <seed> <out_reps.txt> [threads=10]
    if (argc < 5) {
        std::cerr << "Usage: coset_fast solve_a2gr <graph.a2gr> <iters> <seed> <out_reps.txt> [threads=10]\n";
        return 1;
    }
    std::string gpath = argv[2];
    int iters = std::stoi(argv[3]);
    uint64_t seed = std::stoull(argv[4]);
    std::string out_reps = argv[5];
    int threads = (argc > 6) ? std::min(10, std::stoi(argv[6])) : 10;
    omp_set_num_threads(threads);

    std::ifstream in(gpath, std::ios::binary);
    char magic[4];
    in.read(magic, 4);
    int32_t hdr[6];
    in.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    int M = hdr[5];
    uint64_t edge_cnt, total_surv_wt;
    in.read(reinterpret_cast<char*>(&edge_cnt), sizeof(edge_cnt));
    in.read(reinterpret_cast<char*>(&total_surv_wt), sizeof(total_surv_wt));
    std::vector<int32_t> weights(M);
    std::vector<uint32_t> reps(M);
    in.read(reinterpret_cast<char*>(weights.data()), M * sizeof(int32_t));
    in.read(reinterpret_cast<char*>(reps.data()), M * sizeof(uint32_t));

    int W = (M + 63) / 64;
    std::vector<std::vector<uint64_t>> cbits(M, std::vector<uint64_t>(W, 0ULL));
    for (int a = 0; a < M; ++a) {
        int32_t deg = 0;
        in.read(reinterpret_cast<char*>(&deg), sizeof(deg));
        if (deg > 0) {
            std::vector<int32_t> nbrs(deg);
            in.read(reinterpret_cast<char*>(nbrs.data()), deg * sizeof(int32_t));
            for (int32_t b : nbrs) {
                cbits[a][b >> 6] |= (1ULL << (b & 63));
                cbits[b][a >> 6] |= (1ULL << (a & 63));
            }
        }
    }

    int best_wt = 0;
    std::vector<int> best_sol;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::vector<int> sol;
        int wt = ils_mis_bitset(M, cbits, weights, iters, seed + 1315423911ULL * (uint64_t)(tid + 1), sol);
        #pragma omp critical
        {
            if (wt > best_wt) {
                best_wt = wt;
                best_sol = std::move(sol);
            }
        }
    }

    std::ofstream out(out_reps);
    for (int idx : best_sol) out << reps[idx] << "\n";
    std::cout << "ILS_A2GR M=" << M << " E=" << edge_cnt << " best_wt=" << best_wt << "\n";
    return 0;
}

static int cmd_prep_cpsat(int argc, char** argv) {
    // prep_cpsat <graph.a2gr> <ils_iters> <out_prep.txt> [threads=10]
    if (argc < 4) {
        std::cerr << "Usage: coset_fast prep_cpsat <graph.a2gr> <ils_iters> <out_prep.txt> [threads=10]\n";
        return 1;
    }
    std::string gpath = argv[2];
    int iters = std::stoi(argv[3]);
    std::string out_path = argv[4];
    int threads = (argc > 5) ? std::min(10, std::stoi(argv[5])) : 10;
    omp_set_num_threads(threads);

    std::ifstream in(gpath, std::ios::binary);
    char magic[4];
    in.read(magic, 4);
    int32_t hdr[6];
    in.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    int M = hdr[5];
    uint64_t edge_cnt, total_surv_wt;
    in.read(reinterpret_cast<char*>(&edge_cnt), sizeof(edge_cnt));
    in.read(reinterpret_cast<char*>(&total_surv_wt), sizeof(total_surv_wt));
    std::vector<int32_t> weights(M);
    std::vector<uint32_t> reps(M);
    in.read(reinterpret_cast<char*>(weights.data()), M * sizeof(int32_t));
    in.read(reinterpret_cast<char*>(reps.data()), M * sizeof(uint32_t));

    int W = (M + 63) / 64;
    std::vector<std::vector<uint64_t>> cbits(M, std::vector<uint64_t>(W, 0ULL));
    std::vector<std::vector<uint64_t>> uncov(M, std::vector<uint64_t>(W, 0ULL));
    std::vector<int> deg(M, 0);
    for (int a = 0; a < M; ++a) {
        int32_t d_a = 0;
        in.read(reinterpret_cast<char*>(&d_a), sizeof(d_a));
        if (d_a > 0) {
            std::vector<int32_t> nbrs(d_a);
            in.read(reinterpret_cast<char*>(nbrs.data()), d_a * sizeof(int32_t));
            for (int32_t b : nbrs) {
                cbits[a][b >> 6] |= (1ULL << (b & 63));
                cbits[b][a >> 6] |= (1ULL << (a & 63));
                uncov[a][b >> 6] |= (1ULL << (b & 63));
                deg[a]++;
                deg[b]++;
            }
        }
    }

    // Fast 10-thread ILS warm start
    int best_wt = 0;
    std::vector<int> best_sol;
    if (M > 0 && iters > 0) {
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::vector<int> sol;
            int wt = ils_mis_bitset(M, cbits, weights, iters, 1234567ULL + 1315423911ULL * (uint64_t)(tid + 1), sol);
            #pragma omp critical
            {
                if (wt > best_wt) {
                    best_wt = wt;
                    best_sol = std::move(sol);
                }
            }
        }
    }

    // Fast bitset greedy clique cover
    std::vector<int> order(M);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (deg[a] != deg[b]) return deg[a] > deg[b];
        return weights[a] > weights[b];
    });

    std::vector<std::vector<int>> cliques;
    std::vector<uint64_t> common(W);
    std::vector<int> clique;
    for (int u : order) {
        for (int wu = u >> 6; wu < W; ++wu) {
            while (uncov[u][wu]) {
                int bit = __builtin_ctzll(uncov[u][wu]);
                int v = (wu << 6) + bit;
                if (v <= u) {
                    uncov[u][wu] &= ~(1ULL << bit);
                    continue;
                }
                clique.clear();
                clique.push_back(u);
                clique.push_back(v);
                for (int w = 0; w < W; ++w) common[w] = cbits[u][w] & cbits[v][w];
                // Greedily pick vertices from common
                for (int w = 0; w < W; ++w) {
                    while (common[w]) {
                        int b2 = __builtin_ctzll(common[w]);
                        int z = (w << 6) + b2;
                        clique.push_back(z);
                        for (int k = 0; k < W; ++k) common[k] &= cbits[z][k];
                    }
                }
                for (size_t i = 0; i < clique.size(); ++i) {
                    int a = clique[i];
                    for (size_t j = i + 1; j < clique.size(); ++j) {
                        int b = clique[j];
                        int lo = a < b ? a : b;
                        int hi = a < b ? b : a;
                        uncov[lo][hi >> 6] &= ~(1ULL << (hi & 63));
                    }
                }
                cliques.push_back(clique);
            }
        }
    }

    std::ofstream out(out_path);
    out << "WARM " << best_wt;
    for (int idx : best_sol) out << " " << idx;
    out << "\n";
    for (const auto& c : cliques) {
        for (size_t i = 0; i < c.size(); ++i) {
            if (i) out << ' ';
            out << c[i];
        }
        out << "\n";
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Subcommands: scan_full | solve_a2gr | prep_cpsat\n";
        return 1;
    }
    std::string sub = argv[1];
    if (sub == "scan_full") return cmd_scan_full(argc, argv);
    if (sub == "solve_a2gr") return cmd_solve_a2gr(argc, argv);
    if (sub == "prep_cpsat") return cmd_prep_cpsat(argc, argv);
    return 1;
}
