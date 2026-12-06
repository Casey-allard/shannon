#include <algorithm>
#include <array>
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

static void dft_7r(int r, std::vector<double>& re, std::vector<double>& im) {
    static const double cos7[7] = {
        1.0,
        std::cos(2.0 * M_PI * 1.0 / 7.0),
        std::cos(2.0 * M_PI * 2.0 / 7.0),
        std::cos(2.0 * M_PI * 3.0 / 7.0),
        std::cos(2.0 * M_PI * 4.0 / 7.0),
        std::cos(2.0 * M_PI * 5.0 / 7.0),
        std::cos(2.0 * M_PI * 6.0 / 7.0)
    };
    static const double sin7[7] = {
        0.0,
        -std::sin(2.0 * M_PI * 1.0 / 7.0),
        -std::sin(2.0 * M_PI * 2.0 / 7.0),
        -std::sin(2.0 * M_PI * 3.0 / 7.0),
        -std::sin(2.0 * M_PI * 4.0 / 7.0),
        -std::sin(2.0 * M_PI * 5.0 / 7.0),
        -std::sin(2.0 * M_PI * 6.0 / 7.0)
    };
    int N = 1;
    for (int i = 0; i < r; ++i) N *= 7;
    int stride = 1;
    for (int ax = 0; ax < r; ++ax) {
        int block = stride * 7;
        for (int base = 0; base < N; base += block) {
            for (int off = 0; off < stride; ++off) {
                double xr[7], xi[7], yr[7], yi[7];
                for (int a = 0; a < 7; ++a) {
                    xr[a] = re[base + off + a * stride];
                    xi[a] = im[base + off + a * stride];
                }
                for (int k = 0; k < 7; ++k) {
                    double sr = 0.0, si = 0.0;
                    for (int a = 0; a < 7; ++a) {
                        int t = (a * k) % 7;
                        sr += xr[a] * cos7[t] - xi[a] * sin7[t];
                        si += xr[a] * sin7[t] + xi[a] * cos7[t];
                    }
                    yr[k] = sr;
                    yi[k] = si;
                }
                for (int k = 0; k < 7; ++k) {
                    re[base + off + k * stride] = yr[k];
                    im[base + off + k * stride] = yi[k];
                }
            }
        }
        stride = block;
    }
}

static void eval_maxF(int r, int N, const std::vector<int>& sol, double& maxF_ratio, int& worst_mode) {
    std::vector<double> re(N, 0.0), im(N, 0.0);
    for (int u : sol) re[u] = 1.0;
    dft_7r(r, re, im);
    double max_sq = 0.0;
    worst_mode = 1;
    for (int idx = 1; idx < N; ++idx) {
        double sq = re[idx] * re[idx] + im[idx] * im[idx];
        if (sq > max_sq) { max_sq = sq; worst_mode = idx; }
    }
    maxF_ratio = sol.empty() ? 0.0 : std::sqrt(max_sq) / (double)sol.size();
}

static void rref_f7_nullspace(const std::vector<uint8_t>& P_in, int r, int d,
                              std::vector<std::vector<uint8_t>>& G_basis) {
    std::vector<std::vector<int>> M(r, std::vector<int>(d));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < d; ++j) M[i][j] = P_in[i * d + j] % 7;
    std::vector<int> pivs;
    int ri = 0;
    for (int c = 0; c < d && ri < r; ++c) {
        int piv = -1;
        for (int i = ri; i < r; ++i) if (M[i][c] != 0) { piv = i; break; }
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
        for (size_t i = 0; i < pivs.size(); ++i) vec[pivs[i]] = (uint8_t)((7 - M[i][fc]) % 7);
        G_basis.push_back(std::move(vec));
    }
}

static bool check_min_dd3_active(const std::vector<std::vector<uint8_t>>& G, int n_free, int d) {
    int k = (int)G.size();
    for (int j = n_free; j < d; ++j) {
        bool nz = false;
        for (int i = 0; i < k; ++i) if (G[i][j] != 0) { nz = true; break; }
        if (!nz) return false;
    }
    for (int j1 = n_free; j1 < d; ++j1) {
        for (int j2 = j1 + 1; j2 < d; ++j2) {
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
    return true;
}

// Anti-condensation ILS: maintains dynamic hyperplane bank discovered via FFT whenever maxF/M > max_f_cap
static void run_anti_condense(int r, int N, const std::vector<std::vector<uint64_t>>& cbits,
                              const std::vector<std::vector<uint8_t>>& dec,
                              double max_f_cap, int iters, uint64_t seed,
                              int& best_uncond_sz, std::vector<int>& best_uncond_sol, double& best_uncond_maxF,
                              int& best_any_sz, std::vector<int>& best_any_sol, double& best_any_maxF) {
    int W = (N + 63) / 64;
    std::mt19937_64 rng(seed);
    std::vector<uint8_t> in_sol(N, 0);
    std::vector<int> tight(N, 0);
    std::vector<int> sol;
    sol.reserve(256);

    // Dynamic hyperplane bank: start with the r coordinate axes
    std::vector<std::vector<uint8_t>> modes;
    std::vector<std::array<int, 7>> slice_cnt;
    for (int ax = 0; ax < r; ++ax) {
        std::vector<uint8_t> m(r, 0);
        m[ax] = 1;
        modes.push_back(std::move(m));
        slice_cnt.push_back({0,0,0,0,0,0,0});
    }

    auto dot_mode = [&](const std::vector<uint8_t>& m, int u) -> int {
        int acc = 0;
        for (int i = 0; i < r; ++i) acc += (int)m[i] * (int)dec[u][i];
        return acc % 7;
    };

    auto add_v = [&](int u) {
        in_sol[u] = 1;
        sol.push_back(u);
        for (size_t mi = 0; mi < modes.size(); ++mi) slice_cnt[mi][dot_mode(modes[mi], u)]++;
        const uint64_t* row = cbits[u].data();
        for (int w = 0; w < W; ++w) {
            uint64_t m = row[w];
            while (m) { int b = __builtin_ctzll(m); tight[(w << 6) + b]++; m &= m - 1; }
        }
    };

    auto rem_v = [&](int u) {
        in_sol[u] = 0;
        for (size_t mi = 0; mi < modes.size(); ++mi) slice_cnt[mi][dot_mode(modes[mi], u)]--;
        for (size_t i = 0; i < sol.size(); ++i) {
            if (sol[i] == u) { sol[i] = sol.back(); sol.pop_back(); break; }
        }
        const uint64_t* row = cbits[u].data();
        for (int w = 0; w < W; ++w) {
            uint64_t m = row[w];
            while (m) { int b = __builtin_ctzll(m); tight[(w << 6) + b]--; m &= m - 1; }
        }
    };

    // Hyperplane congestion penalty of candidate u: sum of slice_cnt[mi][dot(mi, u)]^2
    auto congestion = [&](int u) -> int {
        int p = 0;
        for (size_t mi = 0; mi < modes.size(); ++mi) {
            int c = slice_cnt[mi][dot_mode(modes[mi], u)];
            p += c * c;
        }
        return p;
    };

    std::vector<int> free_list;
    free_list.reserve(N);
    auto fill_maximal = [&](bool anti_bias) {
        while (true) {
            free_list.clear();
            for (int v = 0; v < N; ++v) if (!in_sol[v] && tight[v] == 0) free_list.push_back(v);
            if (free_list.empty()) break;
            int pick;
            if (anti_bias && free_list.size() > 1) {
                int best = free_list[rng() % free_list.size()];
                int best_p = congestion(best);
                int tries = std::min((int)free_list.size(), 12);
                for (int t = 1; t < tries; ++t) {
                    int cv = free_list[rng() % free_list.size()];
                    int cp = congestion(cv);
                    if (cp < best_p) { best_p = cp; best = cv; }
                }
                pick = best;
            } else {
                pick = free_list[rng() % free_list.size()];
            }
            add_v(pick);
        }
    };

    best_uncond_sz = 0;
    best_any_sz = 0;
    best_uncond_maxF = 1.0;
    best_any_maxF = 1.0;

    fill_maximal(true);
    std::vector<int> one_tight;
    one_tight.reserve(N);

    auto record = [&](bool force_fft) {
        int sz = (int)sol.size();
        if (sz > best_any_sz || sz > best_uncond_sz || (force_fft && sz >= best_uncond_sz)) {
            double mf = 1.0;
            int wm = 1;
            eval_maxF(r, N, sol, mf, wm);
            if (sz > best_any_sz) {
                best_any_sz = sz;
                best_any_sol = sol;
                best_any_maxF = mf;
            }
            if (mf <= max_f_cap && (sz > best_uncond_sz || (sz == best_uncond_sz && mf < best_uncond_maxF))) {
                best_uncond_sz = sz;
                best_uncond_sol = sol;
                best_uncond_maxF = mf;
            }
            if (mf > max_f_cap && modes.size() < 48) {
                std::vector<uint8_t> new_m(r);
                int t = wm;
                for (int i = 0; i < r; ++i) { new_m[i] = (uint8_t)(t % 7); t /= 7; }
                bool exists = false;
                for (const auto& em : modes) if (em == new_m) { exists = true; break; }
                if (!exists) {
                    std::array<int, 7> cnt{0,0,0,0,0,0,0};
                    for (int u : sol) cnt[dot_mode(new_m, u)]++;
                    modes.push_back(std::move(new_m));
                    slice_cnt.push_back(cnt);
                }
            }
        }
    };

    record(true);

    for (int it = 0; it < iters; ++it) {
        for (int tries = 0; tries < 32; ++tries) {
            one_tight.clear();
            for (int v = 0; v < N; ++v) if (!in_sol[v] && tight[v] == 1) one_tight.push_back(v);
            if (one_tight.empty()) break;
            int cand = one_tight[rng() % one_tight.size()];
            int cp = congestion(cand);
            for (int s = 0; s < 6 && one_tight.size() > 1; ++s) {
                int c2 = one_tight[rng() % one_tight.size()];
                int cp2 = congestion(c2);
                if (cp2 < cp) { cp = cp2; cand = c2; }
            }
            int blocker = -1;
            const uint64_t* crow = cbits[cand].data();
            for (int s : sol) {
                if ((crow[s >> 6] >> (s & 63)) & 1ULL) { blocker = s; break; }
            }
            if (blocker == -1) break;
            rem_v(blocker);
            add_v(cand);
            fill_maximal(true);
            record(false);
        }
        int k_rem = std::min((int)sol.size(), 2 + (int)(rng() % 3));
        for (int t = 0; t < k_rem && !sol.empty(); ++t) {
            int pick = sol[rng() % sol.size()];
            if (rng() % 2 == 0) {
                int best_p = congestion(pick);
                for (int s = 0; s < 4; ++s) {
                    int c2 = sol[rng() % sol.size()];
                    int p2 = congestion(c2);
                    if (p2 > best_p) { best_p = p2; pick = c2; }
                }
            }
            rem_v(pick);
        }
        fill_maximal(true);
        record((it & 63) == 63);

        if ((it & 63) == 63 && !best_uncond_sol.empty()) {
            std::fill(in_sol.begin(), in_sol.end(), 0);
            std::fill(tight.begin(), tight.end(), 0);
            for (auto& sc : slice_cnt) sc = {0,0,0,0,0,0,0};
            sol.clear();
            for (int v : best_uncond_sol) add_v(v);
        }
    }
}

int main(int argc, char** argv) {
    // Mode 1: anti_P <d> <k> <P_file> <max_f_cap> <ils_iters> <seed> <out_file> [threads=10]
    // Mode 2: scan_free <d> <k> <n_free> <n_samples> <max_f_cap> <ils_iters> <seed> <out_file> [threads=10]
    if (argc < 2) return 1;
    std::string mode = argv[1];
    if (mode == "anti_P") {
        int d = std::stoi(argv[2]);
        int k = std::stoi(argv[3]);
        std::string pfile = argv[4];
        double cap = std::stod(argv[5]);
        int iters = std::stoi(argv[6]);
        uint64_t seed = std::stoull(argv[7]);
        std::string out_file = argv[8];
        int threads = (argc > 9) ? std::min(10, std::stoi(argv[9])) : 10;
        omp_set_num_threads(threads);

        int r = d - k;
        int N = 1; for (int i = 0; i < r; ++i) N *= 7;
        int W = (N + 63) / 64;
        int L_sz = 1; for (int i = 0; i < k; ++i) L_sz *= 7;
        std::vector<uint8_t> P(r * d);
        std::ifstream pin(pfile);
        for (int i = 0; i < r * d; ++i) { int x; pin >> x; P[i] = (uint8_t)((x % 7 + 7) % 7); }

        uint32_t pow7r[MAXD + 1]; pow7r[0] = 1;
        for (int i = 1; i <= r; ++i) pow7r[i] = pow7r[i - 1] * 7;
        int p3 = 1; for (int i = 0; i < d; ++i) p3 *= 3;
        std::vector<uint8_t> seen_sp(N, 0);
        std::vector<uint32_t> sp_list;
        for (int m = 0; m < p3; ++m) {
            int8_t u[MAXD]; int t = m; bool all0 = true;
            for (int i = 0; i < d; ++i) {
                int rem = t % 3; t /= 3;
                u[i] = (int8_t)(rem == 0 ? 0 : (rem == 1 ? 1 : -1));
                if (u[i] != 0) all0 = false;
            }
            if (all0) continue;
            uint32_t sidx = 0;
            for (int i = 0; i < r; ++i) {
                int acc = 0;
                for (int j = 0; j < d; ++j) acc += (int)P[i * d + j] * (int)u[j];
                sidx += (uint32_t)(((acc % 7) + 7) % 7) * pow7r[i];
            }
            if (sidx == 0) { std::cerr << "NOT INDEP\n"; return 2; }
            if (!seen_sp[sidx]) { seen_sp[sidx] = 1; sp_list.push_back(sidx); }
        }
        std::vector<std::vector<uint8_t>> dec(N, std::vector<uint8_t>(r));
        for (int a = 0; a < N; ++a) { int t = a; for (int i = 0; i < r; ++i) { dec[a][i] = (uint8_t)(t % 7); t /= 7; } }
        std::vector<std::vector<uint64_t>> cbits(N, std::vector<uint64_t>(W, 0ULL));
        #pragma omp parallel for schedule(static)
        for (int a = 0; a < N; ++a) {
            uint64_t* row = cbits[a].data();
            for (uint32_t sidx : sp_list) {
                uint32_t b = 0;
                for (int i = 0; i < r; ++i) b += (uint32_t)((dec[a][i] + dec[sidx][i]) % 7) * pow7r[i];
                row[b >> 6] |= (1ULL << (b & 63));
            }
        }

        int g_uncond = 0, g_any = 0;
        double g_umf = 1.0, g_amf = 1.0;
        std::vector<int> g_usol, g_asol;
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            int usz, asz; double umf, amf; std::vector<int> usol, asol;
            run_anti_condense(r, N, cbits, dec, cap, iters, seed + 1315423911ULL * (tid + 1),
                              usz, usol, umf, asz, asol, amf);
            #pragma omp critical
            {
                if (usz > g_uncond || (usz == g_uncond && umf < g_umf)) {
                    g_uncond = usz; g_umf = umf; g_usol = std::move(usol);
                }
                if (asz > g_any || (asz == g_any && amf < g_amf)) {
                    g_any = asz; g_amf = amf; g_asol = std::move(asol);
                }
            }
        }
        std::cout << "ANTI_P d=" << d << " k=" << k << " deg_sp=" << sp_list.size()
                  << " uncond=" << g_uncond << " (M=" << g_uncond * L_sz << ", maxF/M=" << std::fixed << std::setprecision(3) << g_umf << ")"
                  << " any=" << g_any << " (M=" << g_any * L_sz << ", maxF/M=" << g_amf << ")\n";
        std::ofstream out(out_file);
        const auto& pick_sol = (g_any > g_uncond) ? g_asol : g_usol;
        out << "d=" << d << " k=" << k << " L=" << L_sz << " N=" << N
            << " cosets=" << pick_sol.size() << " M=" << (pick_sol.size() * L_sz) << "\nP:";
        for (uint8_t v : P) out << " " << (int)v;
        out << "\nsol:";
        for (int v : pick_sol) out << " " << v;
        out << "\n";
        return 0;
    } else if (mode == "scan_free") {
        // scan_free <d> <k> <n_free> <n_samples> <max_f_cap> <ils_iters> <seed> <out_file> [threads=10]
        int d = std::stoi(argv[2]);
        int k = std::stoi(argv[3]);
        int n_free = std::stoi(argv[4]);
        int n_samples = std::stoi(argv[5]);
        double cap = std::stod(argv[6]);
        int iters = std::stoi(argv[7]);
        uint64_t seed = std::stoull(argv[8]);
        std::string out_file = argv[9];
        int threads = (argc > 10) ? std::min(10, std::stoi(argv[10])) : 10;
        omp_set_num_threads(threads);

        int d_eff = d - n_free;
        int r_eff = d_eff - k;
        int r = d - k;
        int N = 1; for (int i = 0; i < r; ++i) N *= 7;
        int W = (N + 63) / 64;
        int L_sz = 1; for (int i = 0; i < k; ++i) L_sz *= 7;
        uint32_t pow7r[MAXD + 1]; pow7r[0] = 1;
        for (int i = 1; i <= r; ++i) pow7r[i] = pow7r[i - 1] * 7;

        int p3 = 1; for (int i = 0; i < d; ++i) p3 *= 3;
        std::vector<std::vector<int8_t>> half_u;
        for (int m = 0; m < p3; ++m) {
            std::vector<int8_t> u(d); int t = m, fnz = 0;
            for (int i = 0; i < d; ++i) {
                int rem = t % 3; t /= 3;
                u[i] = (int8_t)(rem == 0 ? 0 : (rem == 1 ? 1 : -1));
                if (fnz == 0 && u[i] != 0) fnz = u[i];
            }
            if (fnz == 1) half_u.push_back(std::move(u));
        }

        std::vector<std::vector<uint8_t>> dec(N, std::vector<uint8_t>(r));
        for (int a = 0; a < N; ++a) { int t = a; for (int i = 0; i < r; ++i) { dec[a][i] = (uint8_t)(t % 7); t /= 7; } }

        int best_sz = 0;
        double best_mf = 1.0;
        std::vector<uint8_t> best_P;
        std::vector<int> best_sol;
        uint64_t valid = 0;

        #pragma omp parallel reduction(+:valid)
        {
            int tid = omp_get_thread_num();
            std::mt19937_64 rng(seed + 0x9e3779b97f4a7c15ULL * (tid + 1));
            std::vector<uint8_t> P(r * d);
            std::vector<std::vector<uint8_t>> G_basis;
            std::vector<int> cols(d_eff);
            std::vector<uint8_t> seen_sp(N, 0);
            std::vector<uint32_t> sp_list;
            std::vector<std::vector<uint64_t>> cbits(N, std::vector<uint64_t>(W, 0ULL));

            #pragma omp for schedule(dynamic, 4)
            for (int s = 0; s < n_samples; ++s) {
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
                if (!check_min_dd3_active(G_basis, n_free, d)) continue;

                bool indep = true;
                std::fill(seen_sp.begin(), seen_sp.end(), 0);
                sp_list.clear();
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
                    if (ip == 0) { indep = false; break; }
                    if (!seen_sp[ip]) { seen_sp[ip] = 1; sp_list.push_back(ip); }
                    if (!seen_sp[in]) { seen_sp[in] = 1; sp_list.push_back(in); }
                }
                if (!indep) continue;
                valid++;

                for (int a = 0; a < N; ++a) std::fill(cbits[a].begin(), cbits[a].end(), 0ULL);
                for (int a = 0; a < N; ++a) {
                    uint64_t* row = cbits[a].data();
                    for (uint32_t sidx : sp_list) {
                        uint32_t b = 0;
                        for (int i = 0; i < r; ++i) b += (uint32_t)((dec[a][i] + dec[sidx][i]) % 7) * pow7r[i];
                        row[b >> 6] |= (1ULL << (b & 63));
                    }
                }
                int usz, asz; double umf, amf; std::vector<int> usol, asol;
                run_anti_condense(r, N, cbits, dec, cap, iters, rng(), usz, usol, umf, asz, asol, amf);
                #pragma omp critical
                {
                    if (asz > best_sz) {
                        best_sz = asz; best_mf = amf; best_P = P; best_sol = asol;
                        std::cout << "[FREE" << n_free << " d=" << d << " k=" << k << "] cosets=" << best_sz
                                  << " M=" << best_sz * L_sz << " deg_sp=" << sp_list.size()
                                  << " maxF/M=" << std::fixed << std::setprecision(3) << best_mf << "\n" << std::flush;
                    }
                }
            }
        }
        std::ofstream out(out_file);
        out << "d=" << d << " k=" << k << " L=" << L_sz << " N=" << N
            << " cosets=" << best_sz << " M=" << (best_sz * L_sz) << " valid=" << valid << "\nP:";
        for (uint8_t v : best_P) out << " " << (int)v;
        out << "\nsol:";
        for (int v : best_sol) out << " " << v;
        out << "\n";
        std::cout << "DONE scan_free d=" << d << " k=" << k << " free=" << n_free
                  << " best_M=" << (best_sz * L_sz) << " valid=" << valid << "\n";
        return 0;
    }
    return 1;
}
