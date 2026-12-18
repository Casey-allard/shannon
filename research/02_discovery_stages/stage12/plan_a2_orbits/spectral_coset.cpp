#include <algorithm>
#include <cmath>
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
        for (int t = 0; t < 5; ++t) inv = (inv * M[ri][c]) % 7;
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

// Compute exact Lovasz-Parseval 2nd-moment penalty Phi_2(L^perp) via Poisson summation over L!
// Also returns exact independence check (true iff L \cap {-1,0,1}^d = {0})!
static bool eval_L_spectral(const std::vector<std::vector<uint8_t>>& G, int d,
                            const double w2_hat[7], double& phi2_excess) {
    int k = (int)G.size();
    int L_sz = 1;
    for (int i = 0; i < k; ++i) L_sz *= 7;

    // Enumerate all 7^k elements of L incrementally
    std::vector<uint8_t> v(d, 0);
    int coeffs[5] = {0, 0, 0, 0, 0};
    double sum_prod = 0.0;

    for (int idx = 1; idx < L_sz; ++idx) {
        // Increment mixed-radix base-7 coeffs
        int pos = 0;
        while (coeffs[pos] == 6) {
            coeffs[pos] = 0;
            pos++;
        }
        coeffs[pos]++;
        // Recompute v (fast for k <= 4, d <= 8)
        bool all_016 = true;
        double prod = 1.0;
        bool has_pm3 = false;
        for (int j = 0; j < d; ++j) {
            int acc = 0;
            for (int c = 0; c < k; ++c) acc += coeffs[c] * (int)G[c][j];
            int val = acc % 7;
            if (val != 0 && val != 1 && val != 6) all_016 = false;
            if (val == 3 || val == 4) has_pm3 = true;
            else prod *= w2_hat[val];
        }
        if (all_016) return false; // L is NOT independent!
        if (!has_pm3) sum_prod += prod;
    }
    phi2_excess = sum_prod;
    return true;
}

static int ils_mis_bitset(int N, const std::vector<std::vector<uint64_t>>& conflict_bits,
                          int iters, uint64_t seed, std::vector<int>& best_sol) {
    int W = (N + 63) / 64;
    std::mt19937_64 rng(seed);
    std::vector<uint8_t> in_sol(N, 0);
    std::vector<int> tight(N, 0);
    std::vector<int> sol;
    sol.reserve(256);

    auto add_v = [&](int u) {
        in_sol[u] = 1;
        sol.push_back(u);
        const uint64_t* row = conflict_bits[u].data();
        for (int w = 0; w < W; ++w) {
            uint64_t m = row[w];
            while (m) {
                int b = __builtin_ctzll(m);
                tight[(w << 6) + b]++;
                m &= m - 1;
            }
        }
    };

    auto rem_v = [&](int u) {
        in_sol[u] = 0;
        for (size_t i = 0; i < sol.size(); ++i) {
            if (sol[i] == u) { sol[i] = sol.back(); sol.pop_back(); break; }
        }
        const uint64_t* row = conflict_bits[u].data();
        for (int w = 0; w < W; ++w) {
            uint64_t m = row[w];
            while (m) {
                int b = __builtin_ctzll(m);
                tight[(w << 6) + b]--;
                m &= m - 1;
            }
        }
    };

    std::vector<int> free_list;
    free_list.reserve(N);
    auto fill_maximal = [&]() {
        while (true) {
            free_list.clear();
            for (int v = 0; v < N; ++v) {
                if (!in_sol[v] && tight[v] == 0) free_list.push_back(v);
            }
            if (free_list.empty()) break;
            add_v(free_list[rng() % free_list.size()]);
        }
    };

    fill_maximal();
    int best_sz = (int)sol.size();
    best_sol = sol;

    std::vector<int> one_tight;
    one_tight.reserve(N);

    for (int it = 0; it < iters; ++it) {
        for (int tries = 0; tries < 64; ++tries) {
            one_tight.clear();
            for (int v = 0; v < N; ++v) {
                if (!in_sol[v] && tight[v] == 1) one_tight.push_back(v);
            }
            if (one_tight.empty()) break;
            int cand = one_tight[rng() % one_tight.size()];
            int blocker = -1;
            const uint64_t* crow = conflict_bits[cand].data();
            for (int s : sol) {
                if ((crow[s >> 6] >> (s & 63)) & 1ULL) { blocker = s; break; }
            }
            if (blocker == -1) break;
            rem_v(blocker);
            add_v(cand);
            fill_maximal();
            if ((int)sol.size() > best_sz) {
                best_sz = (int)sol.size();
                best_sol = sol;
            }
        }
        int k_rem = std::min((int)sol.size(), 1 + (int)(rng() % 3));
        for (int t = 0; t < k_rem && !sol.empty(); ++t) rem_v(sol[rng() % sol.size()]);
        fill_maximal();
        if ((int)sol.size() > best_sz) {
            best_sz = (int)sol.size();
            best_sol = sol;
        }
        if ((it & 63) == 63 && !best_sol.empty()) {
            std::fill(in_sol.begin(), in_sol.end(), 0);
            std::fill(tight.begin(), tight.end(), 0);
            sol.clear();
            for (int v : best_sol) add_v(v);
        }
    }
    return best_sz;
}

int main(int argc, char** argv) {
    // spectral_coset <d> <k> <n_free_axes> <n_screen> <top_solve> <ils_iters> <seed> <out_file> [threads=10]
    if (argc < 9) {
        std::cerr << "Usage: spectral_coset <d> <k> <n_free_axes> <n_screen> <top_solve> <ils_iters> <seed> <out_file> [threads=10]\n";
        return 1;
    }
    int d = std::stoi(argv[1]);
    int k = std::stoi(argv[2]);
    int n_free = std::stoi(argv[3]); // 0 = full support on all d; 1 = v_0=0 (1 free axis); 2 = v_0=v_1=0 (5+2 free!)
    int n_screen = std::stoi(argv[4]);
    int top_solve = std::stoi(argv[5]);
    int ils_iters = std::stoi(argv[6]);
    uint64_t seed = std::stoull(argv[7]);
    std::string out_file = argv[8];
    int threads = (argc > 9) ? std::min(10, std::stoi(argv[9])) : 10;
    omp_set_num_threads(threads);

    // Exact w2_hat[0..6]
    double c1 = std::cos(M_PI / 7.0);
    double vartheta = 7.0 * c1 / (1.0 + c1);
    double w2[7];
    for (int xi = 0; xi < 7; ++xi) {
        double wi = vartheta * (1.0 + (1.0 / c1) * std::cos(2.0 * M_PI * xi / 7.0));
        w2[xi] = wi * wi;
    }
    double w2_hat[7];
    for (int x = 0; x < 7; ++x) {
        double s = 0.0;
        for (int xi = 0; xi < 7; ++xi) s += w2[xi] * std::cos(2.0 * M_PI * x * xi / 7.0);
        w2_hat[x] = s / 7.0;
    }

    int d_eff = d - n_free;
    int r_eff = d_eff - k;
    int r = d - k;
    if (r_eff <= 0) {
        std::cerr << "Invalid r_eff=" << r_eff << "\n";
        return 1;
    }

    struct SpecCand {
        double score;
        double phi2;
        int deg_sp;
        std::vector<uint8_t> P;
        bool operator<(const SpecCand& o) const {
            if (score != o.score) return score < o.score;
            return phi2 < o.phi2;
        }
    };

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
        int t = m, fnz = 0;
        for (int i = 0; i < d; ++i) {
            int rem = t % 3; t /= 3;
            u[i] = (int8_t)(rem == 0 ? 0 : (rem == 1 ? 1 : -1));
            if (fnz == 0 && u[i] != 0) fnz = u[i];
        }
        if (fnz == 1) half_u.push_back(std::move(u));
    }

    std::vector<std::vector<SpecCand>> t_best(threads);
    uint64_t valid_cnt = 0;

    #pragma omp parallel reduction(+:valid_cnt)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed + 0x9e3779b97f4a7c15ULL * (uint64_t)(tid + 1));
        std::vector<uint8_t> P(r * d);
        std::vector<std::vector<uint8_t>> G_basis;
        std::vector<int> cols(d_eff);
        std::vector<uint8_t> seen_sp(N, 0);
        std::vector<SpecCand> local;

        #pragma omp for schedule(dynamic, 256)
        for (int s = 0; s < n_screen; ++s) {
            std::fill(P.begin(), P.end(), 0);
            for (int f = 0; f < n_free; ++f) P[f * d + f] = 1;
            std::iota(cols.begin(), cols.end(), n_free);
            for (int i = d_eff - 1; i > 0; --i) {
                int j = (int)(rng() % (i + 1));
                std::swap(cols[i], cols[j]);
            }
            for (int i = 0; i < r_eff; ++i) P[(n_free + i) * d + cols[i]] = 1;
            for (int j = r_eff; j < d_eff; ++j) {
                int c = cols[j];
                for (int i = 0; i < r_eff; ++i) P[(n_free + i) * d + c] = (uint8_t)(rng() % 7);
            }

            rref_f7_nullspace(P, r, d, G_basis);
            if ((int)G_basis.size() != k) continue;
            bool ok_supp = true;
            for (int j = n_free; j < d; ++j) {
                bool nz = false;
                for (int i = 0; i < k; ++i) if (G_basis[i][j] != 0) { nz = true; break; }
                if (!nz) { ok_supp = false; break; }
            }
            if (!ok_supp) continue;

            // Enforce ZERO weight-2 {0,1,2,5,6} spikes in L^perp on active coords!
            bool no_wt2 = true;
            for (int a = n_free; a < d && no_wt2; ++a) {
                for (int b = a + 1; b < d && no_wt2; ++b) {
                    static const int vals[4] = {1, 2, 5, 6};
                    for (int ca = 1; ca <= 2 && no_wt2; ++ca) {
                        for (int idx_b = 0; idx_b < 4; ++idx_b) {
                            int cb = vals[idx_b];
                            bool orth = true;
                            for (int row = 0; row < k; ++row) {
                                if ((ca * (int)G_basis[row][a] + cb * (int)G_basis[row][b]) % 7 != 0) {
                                    orth = false; break;
                                }
                            }
                            if (orth) { no_wt2 = false; break; }
                        }
                    }
                }
            }
            if (!no_wt2) continue;

            double phi2 = 0.0;
            if (!eval_L_spectral(G_basis, d, w2_hat, phi2)) continue;
            valid_cnt++;

            // Compute exact deg_sp
            std::fill(seen_sp.begin(), seen_sp.end(), 0);
            int deg_sp = 0;
            for (const auto& u : half_u) {
                uint32_t ip = 0, in = 0;
                for (int i = 0; i < r; ++i) {
                    int acc = 0;
                    for (int j = 0; j < d; ++j) acc += (int)P[i * d + j] * (int)u[j];
                    int mp = ((acc % 7) + 7) % 7;
                    int mn = (7 - mp) % 7;
                    ip += (uint32_t)mp * pow7r[i];
                    in += (uint32_t)mn * pow7r[i];
                }
                if (!seen_sp[ip]) { seen_sp[ip] = 1; deg_sp++; }
                if (!seen_sp[in]) { seen_sp[in] = 1; deg_sp++; }
            }

            // Rank by deg_sp (with small tie-breaker on normalized phi2)
            double score = (double)deg_sp + 1e-12 * phi2;
            local.push_back({score, phi2, deg_sp, P});
            if ((int)local.size() > top_solve * 6) {
                std::sort(local.begin(), local.end());
                local.resize(top_solve * 2);
            }
        }
        std::sort(local.begin(), local.end());
        if ((int)local.size() > top_solve * 2) local.resize(top_solve * 2);
        t_best[tid] = std::move(local);
    }

    std::vector<SpecCand> cands;
    for (auto& v : t_best) cands.insert(cands.end(), v.begin(), v.end());
    std::sort(cands.begin(), cands.end());
    std::vector<SpecCand> uniq;
    for (const auto& c : cands) {
        bool dup = false;
        for (const auto& u : uniq) {
            if (u.deg_sp == c.deg_sp && std::abs(u.phi2 - c.phi2) <= 1e-6 * std::max(1.0, u.phi2)) {
                dup = true; break;
            }
        }
        if (!dup) {
            uniq.push_back(c);
            if ((int)uniq.size() >= top_solve) break;
        }
    }
    cands = std::move(uniq);

    std::cout << "SPECTRAL_SCREEN d=" << d << " k=" << k << " free=" << n_free
              << " valid=" << valid_cnt << "/" << n_screen
              << " best_deg_sp=" << (cands.empty() ? -1 : cands[0].deg_sp) << "\n" << std::flush;

    std::vector<std::vector<uint8_t>> dec(N, std::vector<uint8_t>(r));
    for (int a = 0; a < N; ++a) {
        int t = a;
        for (int i = 0; i < r; ++i) { dec[a][i] = (uint8_t)(t % 7); t /= 7; }
    }

    int best_cosets = 0;
    int best_deg = 0;
    double best_phi2 = 0.0;
    std::vector<uint8_t> best_P;
    std::vector<int> best_sol;

    for (size_t ci = 0; ci < cands.size(); ++ci) {
        const auto& P = cands[ci].P;
        std::vector<uint8_t> seen_sp(N, 0);
        std::vector<uint32_t> sp_list;
        for (const auto& u : half_u) {
            uint32_t ip = 0, in = 0;
            for (int i = 0; i < r; ++i) {
                int acc = 0;
                for (int j = 0; j < d; ++j) acc += (int)P[i * d + j] * (int)u[j];
                int mp = ((acc % 7) + 7) % 7;
                int mn = (7 - mp) % 7;
                ip += (uint32_t)mp * pow7r[i];
                in += (uint32_t)mn * pow7r[i];
            }
            if (!seen_sp[ip]) { seen_sp[ip] = 1; sp_list.push_back(ip); }
            if (!seen_sp[in]) { seen_sp[in] = 1; sp_list.push_back(in); }
        }
        std::vector<std::vector<uint64_t>> cbits(N, std::vector<uint64_t>(W, 0ULL));
        #pragma omp parallel for schedule(static)
        for (int a = 0; a < N; ++a) {
            const auto& sa = dec[a];
            uint64_t* row = cbits[a].data();
            for (uint32_t sidx : sp_list) {
                const auto& sb = dec[sidx];
                uint32_t b = 0;
                for (int i = 0; i < r; ++i) b += (uint32_t)((sa[i] + sb[i]) % 7) * pow7r[i];
                row[b >> 6] |= (1ULL << (b & 63));
            }
        }

        int cand_best = 0;
        std::vector<int> cand_sol;
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::vector<int> sol;
            int sz = ils_mis_bitset(N, cbits, ils_iters, seed + 1000003ULL * (ci + 1) + 7919ULL * tid, sol);
            #pragma omp critical
            {
                if (sz > cand_best) { cand_best = sz; cand_sol = std::move(sol); }
            }
        }
        std::cout << "  [" << ci << "] phi2=" << std::scientific << std::setprecision(3) << cands[ci].phi2
                  << std::defaultfloat << " deg_sp=" << sp_list.size()
                  << " cosets=" << cand_best << " M=" << (cand_best * L_sz) << "\n" << std::flush;
        if (cand_best > best_cosets) {
            best_cosets = cand_best;
            best_deg = (int)sp_list.size();
            best_phi2 = cands[ci].phi2;
            best_P = P;
            best_sol = cand_sol;
        }
    }

    std::ofstream out(out_file);
    out << "d=" << d << " k=" << k << " L=" << L_sz << " N=" << N
        << " cosets=" << best_cosets << " M=" << (best_cosets * L_sz)
        << " deg_sp=" << best_deg << " phi2=" << best_phi2 << "\n";
    out << "P:";
    for (uint8_t v : best_P) out << " " << (int)v;
    out << "\nsol:";
    for (int v : best_sol) out << " " << v;
    out << "\n";
    return 0;
}
