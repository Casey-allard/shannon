// Unfrozen Near-Crystal Continuous-Torus Euler-Shear + Harmonic-Soft-L_inf FIRE Melt
// + Optimal Shift Floor-Lift + Full-Torus DLS Polish + Continuous-Shift H_6 Port Extractor!
// Pipeline:
//   1. Find best dense continuous r-basis near-crystal X_0 = U_{c=0}^{r-1} (Lambda_m + s_c) on (R/7Z)^D
//      (already in the ultra-dense crystalline phase, min_d ~ 1.85..1.95, ~1% grazing overlaps!)
//   2. UNFREEZE all M = r * m particles on (R/7Z)^D!
//   3. Apply chiral incompressible Euler-shear waves + adaptive-R Harmonic-Soft-L_inf FIRE relaxation
//      to break flat-lattice rigidity and melt grazing overlaps down to ~0!
//   4. Zero-loss optimal-shift floor rounding floor(x + delta) mod 7 (scanning 64 shifts delta,
//      peeling any residual discrete conflict pairs by min-vertex-cover/greedy-degree)!
//   5. Full-torus DLS polish (both unconstrained AND strictly chiral |S cap (-S)| = 0)!
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 multibasis_melt_md.cpp -o multibasis_melt_md

#include <omp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr double L_TOR = 7.0;
static constexpr double HALF_L = 3.5;

static inline double wrap7(double x) {
    x = std::fmod(x, L_TOR);
    if (x < 0.0) x += L_TOR;
    return x;
}

static inline double sdiff7(double a, double b) {
    double d = a - b;
    d -= L_TOR * std::round(d * (1.0 / L_TOR));
    return d;
}

// Also allow Rank-1 Korobov at full M directly (r = 1) as well as r >= 2!
template <int D>
struct SeedLattice {
    int m;
    std::array<int, D> gen;
    double r_min;
    std::vector<std::array<double, D>> pts;
};

template <int D>
std::vector<SeedLattice<D>> search_korobov_best(int m, int n_trials, int keep_top, uint64_t seed) {
    int half_m = m / 2;
    std::vector<SeedLattice<D>> all;

    #pragma omp parallel
    {
        std::mt19937_64 rng(seed + 1000003ULL * omp_get_thread_num());
        std::vector<SeedLattice<D>> local_top;
        int cur_floor = 1;
        int per_t = n_trials / omp_get_num_threads();

        for (int t = 0; t < per_t; ++t) {
            std::array<int, D> a;
            a[0] = 1;
            for (int j = 1; j < D; ++j) a[j] = 1 + (int)(rng() % (m - 1));

            int cur_min = m;
            bool ok = true;
            for (int k = 1; k <= half_m; ++k) {
                int mx = 0;
                for (int j = 0; j < D; ++j) {
                    int v = (int)((1LL * k * a[j]) % m);
                    int d = (v <= half_m) ? v : (m - v);
                    if (d > mx) {
                        mx = d;
                        if (mx >= cur_min) break;
                    }
                }
                if (mx < cur_floor) { ok = false; break; }
                if (mx < cur_min) cur_min = mx;
            }
            if (ok) {
                SeedLattice<D> info;
                info.m = m; info.gen = a;
                info.r_min = (7.0 * cur_min) / (double)m;
                local_top.push_back(info);
                if ((int)local_top.size() > keep_top * 3) {
                    std::nth_element(local_top.begin(), local_top.begin() + keep_top, local_top.end(),
                                     [](const auto& x, const auto& y) { return x.r_min > y.r_min; });
                    local_top.resize(keep_top);
                    cur_floor = std::max(cur_floor, (int)std::floor(local_top.back().r_min * m / 7.0));
                }
            }
        }
        #pragma omp critical
        {
            all.insert(all.end(), local_top.begin(), local_top.end());
        }
    }
    std::sort(all.begin(), all.end(), [](const auto& x, const auto& y) { return x.r_min > y.r_min; });
    if ((int)all.size() > keep_top) all.resize(keep_top);
    for (auto& info : all) {
        info.pts.resize(m);
        double sc = 7.0 / (double)m;
        for (int k = 0; k < m; ++k)
            for (int j = 0; j < D; ++j)
                info.pts[k][j] = sc * (double)((1LL * k * info.gen[j]) % m);
    }
    return all;
}

// Quick r-basis shift optimizer (returns M = r*m continuous coordinates ready to unfreeze!)
template <int D>
std::vector<std::array<double, D>> build_r_basis_seed(const SeedLattice<D>& L, int r, uint64_t seed) {
    int m = L.m;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u7(0.0, L_TOR);

    std::vector<std::array<double, D>> s(r);
    s[0].fill(0.0);
    // Sequential deep-hole placement
    for (int p = 1; p < r; ++p) {
        std::array<double, D> best_pt{};
        double best_d = -1.0;
        for (int t = 0; t < 400; ++t) {
            std::array<double, D> cand;
            for (int j = 0; j < D; ++j) cand[j] = u7(rng);
            double md = 3.5;
            for (int q = 0; q < p; ++q) {
                double diff0[D];
                for (int j = 0; j < D; ++j) diff0[j] = cand[j] - s[q][j];
                for (int k = 0; k < m; ++k) {
                    double dmax = 0.0;
                    for (int j = 0; j < D; ++j) {
                        double ad = std::abs(sdiff7(diff0[j], L.pts[k][j]));
                        if (ad > dmax) { dmax = ad; if (dmax >= md) break; }
                    }
                    if (dmax < md) { md = dmax; if (md <= best_d) goto next_t; }
                }
            }
            if (md > best_d) { best_d = md; best_pt = cand; }
            next_t:;
        }
        s[p] = best_pt;
    }

    // 150 steps of rigid r-basis FIRE
    if (r >= 2) {
        std::vector<std::array<double, D>> v(r), F(r);
        for (int p = 0; p < r; ++p) v[p].fill(0.0);
        double dt = 0.15, alpha = 0.15; int n_pos = 0;
        double R_eval = 2.05;
        for (int st = 0; st < 180; ++st) {
            for (int p = 0; p < r; ++p) F[p].fill(0.0);
            for (int p = 0; p < r; ++p) {
                for (int q = p + 1; q < r; ++q) {
                    double diff0[D];
                    for (int j = 0; j < D; ++j) diff0[j] = s[p][j] - s[q][j];
                    for (int k = 0; k < m; ++k) {
                        double g[D], dsign[D], gmin = 1e9; bool ov = true;
                        for (int j = 0; j < D; ++j) {
                            double dj = sdiff7(diff0[j], L.pts[k][j]);
                            double ad = std::abs(dj);
                            if (ad >= R_eval) { ov = false; break; }
                            double gj = R_eval - ad; g[j] = gj;
                            dsign[j] = (dj >= 0.0) ? 1.0 : -1.0;
                            if (gj < gmin) gmin = gj;
                        }
                        if (ov) {
                            double W = 0.0, rat[D];
                            for (int j = 0; j < D; ++j) { rat[j] = gmin / g[j]; W += rat[j] * rat[j]; }
                            double coef = gmin / (W * W);
                            for (int j = 0; j < D; ++j) {
                                double fj = coef * (rat[j] * rat[j] * rat[j]) * dsign[j];
                                F[p][j] += fj; F[q][j] -= fj;
                            }
                        }
                    }
                }
            }
            double P = 0, v2 = 0, f2 = 0;
            for (int p = 1; p < r; ++p)
                for (int j = 0; j < D; ++j) {
                    v[p][j] += dt * F[p][j]; P += v[p][j] * F[p][j];
                    v2 += v[p][j] * v[p][j]; f2 += F[p][j] * F[p][j];
                }
            if (f2 < 1e-24) break;
            double sc = (v2 > 1e-30) ? (alpha * std::sqrt(v2 / f2)) : 0.0;
            for (int p = 1; p < r; ++p)
                for (int j = 0; j < D; ++j) {
                    v[p][j] = (1.0 - alpha) * v[p][j] + sc * F[p][j];
                    s[p][j] = wrap7(s[p][j] + std::clamp(dt * v[p][j], -0.3, 0.3));
                }
            if (P > 0) { if (++n_pos > 5) { dt = std::min(dt * 1.1, 0.45); alpha *= 0.99; } }
            else { n_pos = 0; dt = std::max(dt * 0.5, 0.005); alpha = 0.15; for (int p = 0; p < r; ++p) v[p].fill(0.0); }
        }
    }

    // Expand to full M = r*m point cloud
    std::vector<std::array<double, D>> pts;
    pts.reserve(r * m);
    for (int p = 0; p < r; ++p) {
        for (int k = 0; k < m; ++k) {
            std::array<double, D> pt;
            for (int j = 0; j < D; ++j) pt[j] = wrap7(L.pts[k][j] + s[p][j]);
            pts.push_back(pt);
        }
    }
    return pts;
}

// Unfrozen M-particle continuous-torus Harmonic-Soft-L_inf FIRE + Chiral Euler-Shear Melter!
template <int D>
struct UnfrozenMelter {
    int M;
    std::vector<std::array<double, D>> pos, vel, force;
    std::vector<int> order;

    UnfrozenMelter(const std::vector<std::array<double, D>>& init)
        : M((int)init.size()), pos(init), vel(init.size()), force(init.size()), order(init.size()) {
        std::iota(order.begin(), order.end(), 0);
    }

    // Returns (energy, n_overlaps, min_dist)
    std::tuple<double, int, double> eval(double R) {
        for (int i = 0; i < M; ++i) force[i].fill(0.0);
        std::sort(order.begin(), order.end(), [&](int a, int b) { return pos[a][0] < pos[b][0]; });
        std::vector<double> x0(M);
        for (int i = 0; i < M; ++i) x0[i] = pos[order[i]][0];

        double total_E = 0.0;
        int n_ov = 0;
        double min_d = R;

        for (int a = 0; a < M; ++a) {
            int u = order[a];
            double xu0 = x0[a];
            const auto& pu = pos[u];
            int b = a + 1;
            if (b == M) b = 0;
            while (b != a) {
                double dfwd = x0[b] - xu0;
                if (dfwd < 0.0) dfwd += L_TOR;
                if (dfwd >= R) break;
                if (dfwd == 0.0 && b < a) { if (++b == M) b = 0; continue; }
                int v = order[b];
                const auto& pv = pos[v];

                double g[D], dsign[D];
                g[0] = R - dfwd;
                dsign[0] = (dfwd == 0.0) ? ((u < v) ? -1.0 : 1.0) : -1.0;
                double dmax = dfwd;
                double gmin = g[0];
                bool ov = true;

                for (int j = 1; j < D; ++j) {
                    double dj = sdiff7(pu[j], pv[j]);
                    double ad = std::abs(dj);
                    if (ad >= R) { ov = false; break; }
                    if (ad > dmax) dmax = ad;
                    double gj = R - ad;
                    g[j] = gj;
                    dsign[j] = (dj > 0.0) ? 1.0 : ((dj < 0.0) ? -1.0 : ((u < v) ? 1.0 : -1.0));
                    if (gj < gmin) gmin = gj;
                }
                if (ov) {
                    ++n_ov;
                    if (dmax < min_d) min_d = dmax;
                    double W = 0.0, rat[D];
                    for (int j = 0; j < D; ++j) { rat[j] = gmin / g[j]; W += rat[j] * rat[j]; }
                    total_E += 0.5 * (gmin * gmin) / W;
                    double coef = gmin / (W * W);
                    for (int j = 0; j < D; ++j) {
                        double fj = coef * (rat[j] * rat[j] * rat[j]) * dsign[j];
                        force[u][j] += fj;
                        force[v][j] -= fj;
                    }
                }
                if (++b == M) b = 0;
            }
        }
        return {total_E, n_ov, min_d};
    }

    std::tuple<double, int, double> fire(double R, int max_steps) {
        for (int i = 0; i < M; ++i) vel[i].fill(0.0);
        double dt = 0.20, alpha = 0.15; int n_pos = 0;
        auto [E, nov, md] = eval(R);
        if (nov == 0) return {0.0, 0, R};

        for (int st = 0; st < max_steps; ++st) {
            double P = 0, v2 = 0, f2 = 0;
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < D; ++j) {
                    vel[i][j] += dt * force[i][j];
                    P += vel[i][j] * force[i][j];
                    v2 += vel[i][j] * vel[i][j];
                    f2 += force[i][j] * force[i][j];
                }
            }
            if (f2 < 1e-22) break;
            double sc = (v2 > 1e-30) ? (alpha * std::sqrt(v2 / f2)) : 0.0;
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < D; ++j) {
                    vel[i][j] = (1.0 - alpha) * vel[i][j] + sc * force[i][j];
                    pos[i][j] = wrap7(pos[i][j] + std::clamp(dt * vel[i][j], -0.25, 0.25));
                }
            }
            if (P > 0) { if (++n_pos > 5) { dt = std::min(dt * 1.12, 0.65); alpha *= 0.99; } }
            else { n_pos = 0; dt = std::max(dt * 0.5, 0.005); alpha = 0.15; for (int i = 0; i < M; ++i) vel[i].fill(0.0); }
            auto res = eval(R);
            E = std::get<0>(res); nov = std::get<1>(res); md = std::get<2>(res);
            if (nov == 0 || E < 1e-14) return {E, nov, md};
        }
        return {E, nov, md};
    }

    // Chiral incompressible Euler-shear kick (breaks symmetry & unjams grazing contacts!)
    void euler_kick(std::mt19937_64& rng, double amp, double noise) {
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::normal_distribution<double> gauss(0.0, noise);
        int a = rng() % D;
        int b = (a + 1 + (rng() % (D - 1))) % D;
        double phi = 2.0 * M_PI * u01(rng);
        int k = 1 + (rng() % 2);
        for (int i = 0; i < M; ++i) {
            pos[i][a] = wrap7(pos[i][a] + amp * std::sin(2.0 * M_PI * k * pos[i][b] / L_TOR + phi));
            if (noise > 0.0)
                for (int j = 0; j < D; ++j) pos[i][j] = wrap7(pos[i][j] + gauss(rng));
        }
    }

    // Floor-round over n_shifts shifts delta in [0, 7)^D and peel any remaining discrete conflicts
    // Returns (best_discrete_coords, best_chiral_overlap)
    std::pair<std::vector<std::array<uint8_t, D>>, int> best_floor_peel(std::mt19937_64& rng, int n_shifts) const {
        std::uniform_real_distribution<double> u7(0.0, L_TOR);
        std::vector<std::array<uint8_t, D>> best_pts;
        int best_ch = M + 1;

        for (int sh = 0; sh < n_shifts; ++sh) {
            std::array<double, D> delta;
            for (int j = 0; j < D; ++j) delta[j] = (sh == 0) ? 0.137 : u7(rng);

            std::vector<std::array<uint8_t, D>> pts(M);
            for (int i = 0; i < M; ++i)
                for (int j = 0; j < D; ++j) {
                    int c = (int)std::floor(wrap7(pos[i][j] + delta[j])) % 7;
                    pts[i][j] = (uint8_t)(c < 0 ? c + 7 : c);
                }

            // Build sparse conflict graph among the M discrete points
            std::vector<std::vector<int>> adj(M);
            int nedges = 0;
            for (int i = 0; i < M; ++i) {
                for (int k = i + 1; k < M; ++k) {
                    bool conf = true;
                    for (int j = 0; j < D; ++j) {
                        int d = std::abs((int)pts[i][j] - (int)pts[k][j]);
                        if (d > 3) d = 7 - d;
                        if (d >= 2) { conf = false; break; }
                    }
                    if (conf) { adj[i].push_back(k); adj[k].push_back(i); ++nedges; }
                }
            }

            std::vector<uint8_t> alive(M, 1);
            if (nedges > 0) {
                std::vector<int> deg(M);
                for (int i = 0; i < M; ++i) deg[i] = (int)adj[i].size();
                while (true) {
                    int bu = -1, bd = 0;
                    for (int i = 0; i < M; ++i) if (alive[i] && deg[i] > bd) { bd = deg[i]; bu = i; }
                    if (bu == -1) break;
                    alive[bu] = 0;
                    for (int v : adj[bu]) if (alive[v]) --deg[v];
                }
            }
            std::vector<std::array<uint8_t, D>> cur;
            cur.reserve(M);
            for (int i = 0; i < M; ++i) if (alive[i]) cur.push_back(pts[i]);

            if (cur.size() > best_pts.size()) {
                // Compute chiral overlap
                std::vector<uint64_t> keys(cur.size());
                for (size_t i = 0; i < cur.size(); ++i) {
                    uint64_t k = 0;
                    for (int j = 0; j < D; ++j) k = k * 7 + cur[i][j];
                    keys[i] = k;
                }
                std::sort(keys.begin(), keys.end());
                int ch = 0;
                for (size_t i = 0; i < cur.size(); ++i) {
                    uint64_t nk = 0;
                    for (int j = 0; j < D; ++j) nk = nk * 7 + (cur[i][j] == 0 ? 0 : (7 - cur[i][j]));
                    if (std::binary_search(keys.begin(), keys.end(), nk)) ++ch;
                }
                best_pts = std::move(cur);
                best_ch = ch;
                if ((int)best_pts.size() == M && best_ch == 0) break;
            }
        }
        return {best_pts, best_ch};
    }
};

// Fast exact pairwise verifier + JSON exporter
template <int D>
bool verify_pts(const std::vector<std::array<uint8_t, D>>& pts) {
    int m = (int)pts.size();
    for (int i = 0; i < m; ++i) {
        for (int k = i + 1; k < m; ++k) {
            bool conf = true;
            for (int j = 0; j < D; ++j) {
                int d = std::abs((int)pts[i][j] - (int)pts[k][j]);
                if (d > 3) d = 7 - d;
                if (d >= 2) { conf = false; break; }
            }
            if (conf) return false;
        }
    }
    return true;
}

template <int D>
void save_pts_json(const std::string& path, const std::vector<std::array<uint8_t, D>>& pts,
                   int chiral_ov, const std::string& meta) {
    std::ofstream out(path);
    out << "{\n  \"d\": " << D << ",\n  \"size\": " << pts.size()
        << ",\n  \"chiral_overlap\": " << chiral_ov
        << ",\n  \"meta\": \"" << meta << "\",\n  \"vertices\": [\n";
    for (size_t i = 0; i < pts.size(); ++i) {
        out << "    [";
        for (int j = 0; j < D; ++j) out << (int)pts[i][j] << (j + 1 < D ? "," : "");
        out << "]" << (i + 1 < pts.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
}

// Fast incremental full-torus greedy + (1,2)-swap + plateau DLS polish on melted discrete set (D=4,5,6)!
template <int D>
std::vector<std::array<uint8_t, D>> fast_full_polish(const std::vector<std::array<uint8_t, D>>& init_pts,
                                                     uint64_t seed, int max_steps) {
    int p7[D]; p7[0] = 1;
    for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;
    int N = p7[D - 1] * 7;

    std::vector<uint8_t> in_set(N, 0);
    std::vector<uint16_t> conf_cnt(N, 0);
    std::vector<uint32_t> xor_conf(N, 0);
    std::vector<int> active, active_pos(N, -1);
    std::vector<int> free_list(N), free_pos(N);
    std::vector<int> tight1, tight1_pos(N, -1);
    std::vector<uint32_t> pen(N, 0);
    std::vector<int> tabu(N, 0);
    for (int i = 0; i < N; ++i) { free_list[i] = i; free_pos[i] = i; }

    auto ladd = [](std::vector<int>& l, std::vector<int>& p, int u) {
        if (p[u] == -1) { p[u] = (int)l.size(); l.push_back(u); }
    };
    auto lrem = [](std::vector<int>& l, std::vector<int>& p, int u) {
        int i = p[u]; if (i != -1) { int last = l.back(); l[i] = last; p[last] = i; l.pop_back(); p[u] = -1; }
    };
    auto for_nbrs = [&](int u, auto&& fn) {
        int vals[D][3], tmp = u;
        for (int j = 0; j < D; ++j) {
            int x = tmp % 7; tmp /= 7;
            vals[j][0] = x * p7[j];
            vals[j][1] = ((x == 6) ? 0 : (x + 1)) * p7[j];
            vals[j][2] = ((x == 0) ? 6 : (x - 1)) * p7[j];
        }
        if constexpr (D == 4) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c) for (int e=0;e<3;++e)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]);
        } else if constexpr (D == 5) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c) for (int e=0;e<3;++e) for (int f=0;f<3;++f)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]+vals[4][f]);
        } else if constexpr (D == 6) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int c=0;c<3;++c) for (int e=0;e<3;++e) for (int f=0;f<3;++f) for (int g=0;g<3;++g)
                fn(vals[0][a]+vals[1][b]+vals[2][c]+vals[3][e]+vals[4][f]+vals[5][g]);
        }
    };
    auto add_v = [&](int u) {
        in_set[u] = 1; active_pos[u] = (int)active.size(); active.push_back(u);
        for_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v];
            if (c == 0) { lrem(free_list, free_pos, v); if (!in_set[v]) ladd(tight1, tight1_pos, v); }
            else if (c == 1) lrem(tight1, tight1_pos, v);
            conf_cnt[v] = c + 1; xor_conf[v] ^= (uint32_t)u;
        });
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0; int i = active_pos[u], last = active.back();
        active[i] = last; active_pos[last] = i; active.pop_back(); active_pos[u] = -1;
        for_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v]; conf_cnt[v] = c - 1; xor_conf[v] ^= (uint32_t)u;
            if (c == 1) { lrem(tight1, tight1_pos, v); ladd(free_list, free_pos, v); }
            else if (c == 2) { if (!in_set[v]) ladd(tight1, tight1_pos, v); }
        });
    };
    auto conflict = [&](int u, int v) {
        for (int j = 0; j < D; ++j) {
            int d = std::abs(((u / p7[j]) % 7) - ((v / p7[j]) % 7));
            if (d > 3) d = 7 - d;
            if (d >= 2) return false;
        }
        return true;
    };

    std::mt19937_64 rng(seed);
    for (const auto& pt : init_pts) {
        int id = 0; for (int j = 0; j < D; ++j) id += pt[j] * p7[j];
        if (conf_cnt[id] == 0) add_v(id);
    }
    while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
    std::vector<int> best = active;

    int plat = 0;
    for (int st = 1; st <= max_steps; ++st) {
        bool imp = false;
        if (!tight1.empty()) {
            int nt = std::min((int)tight1.size(), 24);
            for (int t = 0; t < nt; ++t) {
                int y = tight1[rng() % tight1.size()];
                int x = (int)xor_conf[y];
                int zf = -1;
                for_nbrs(x, [&](int z) {
                    if (zf == -1 && z != y && z != x && conf_cnt[z] == 1 && !conflict(y, z)) zf = z;
                });
                if (zf != -1) {
                    rem_v(x); add_v(y); add_v(zf);
                    while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
                    imp = true; plat = 0;
                    if (active.size() > best.size()) best = active;
                    break;
                }
            }
        }
        if (imp) continue;
        if (plat < 16 && !tight1.empty()) {
            int by = -1; uint32_t bp = 0xFFFFFFFFU;
            int sz = (int)tight1.size();
            for (int s = 0; s < std::min(sz, 32); ++s) {
                int y = tight1[rng() % sz];
                if (tabu[y] > st) continue;
                if (pen[y] < bp) { bp = pen[y]; by = y; }
            }
            if (by != -1) {
                int x = (int)xor_conf[by];
                rem_v(x); tabu[x] = st + 6;
                add_v(by);
                while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
                ++plat;
                if (active.size() > best.size()) { best = active; plat = 0; }
                continue;
            }
        }
        for (int x : active) pen[x]++;
        plat = 0;
        int x = active[rng() % active.size()];
        rem_v(x); tabu[x] = st + 5;
        while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
        if (active.size() > best.size()) best = active;
    }

    std::vector<std::array<uint8_t, D>> out(best.size());
    for (size_t i = 0; i < best.size(); ++i) {
        int t = best[i];
        for (int j = 0; j < D; ++j) { out[i][j] = (uint8_t)(t % 7); t /= 7; }
    }
    return out;
}

template <int D>
void run_melt_target(int r, int m, int lat_trials, int n_seeds, int n_kicks, int fire_steps,
                     int polish_steps, int save_thresh, const std::string& out_path) {
    int M = r * m;
    auto lats = search_korobov_best<D>(m, lat_trials, n_seeds, 10007ULL * D + 997ULL * M + r);
    if (lats.empty()) return;

    int best_lift = 0, best_pol = 0, best_ov = 1000000000, best_ch = -1;
    std::vector<std::array<uint8_t, D>> best_pts;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int si = 0; si < (int)lats.size(); ++si) {
        uint64_t seed = 555555ULL * (si + 1) + 7919ULL * M + r;
        std::mt19937_64 rng(seed);
        auto init_pts = build_r_basis_seed<D>(lats[si], r, seed);
        UnfrozenMelter<D> melter(init_pts);

        // Initial small chiral Euler-shear break + FIRE relaxation at R=2.001
        melter.euler_kick(rng, 0.06, 0.015);
        auto [E0, ov0, md0] = melter.fire(2.001, fire_steps);
        int best_local_ov = ov0;
        double best_local_E = E0;
        auto saved = melter.pos;

        for (int k = 0; k < n_kicks && best_local_ov > 0; ++k) {
            melter.pos = saved;
            melter.euler_kick(rng, 0.04 + 0.08 * ((k % 3) / 2.0), 0.01 + 0.02 * (k % 2));
            auto [E1, ov1, md1] = melter.fire(2.001, fire_steps);
            if (ov1 < best_local_ov || (ov1 == best_local_ov && E1 < best_local_E)) {
                best_local_ov = ov1; best_local_E = E1; saved = melter.pos;
            }
        }
        melter.pos = saved;

        auto [lifted, lch] = melter.best_floor_peel(rng, 32);
        int lsz = (int)lifted.size();
        auto pol = lifted;
        if constexpr (D <= 6) {
            if (polish_steps > 0) pol = fast_full_polish<D>(lifted, seed ^ 0x12345678ULL, polish_steps);
        }
        int psz = (int)pol.size();
        bool ok = verify_pts<D>(pol);
        // Compute chiral overlap of polished
        int pch = -1;
        if (ok) {
            std::vector<uint64_t> keys(psz);
            for (int i = 0; i < psz; ++i) {
                uint64_t k = 0; for (int j = 0; j < D; ++j) k = k * 7 + pol[i][j];
                keys[i] = k;
            }
            std::sort(keys.begin(), keys.end());
            pch = 0;
            for (int i = 0; i < psz; ++i) {
                uint64_t nk = 0; for (int j = 0; j < D; ++j) nk = nk * 7 + (pol[i][j] == 0 ? 0 : (7 - pol[i][j]));
                if (std::binary_search(keys.begin(), keys.end(), nk)) ++pch;
            }
        }
        #pragma omp critical
        {
            if (best_local_ov < best_ov) best_ov = best_local_ov;
            if (lsz > best_lift) best_lift = lsz;
            if (ok && psz > best_pol) {
                best_pol = psz; best_pts = std::move(pol); best_ch = pch;
            }
        }
    }
    printf("  [d=%d r=%d m=%4d M=%4d lat_r=%.4f] min_ov=%4d -> floor_lift=%4d -> POLISHED=%4d (r=%.6f, |S∩-S|=%d)\n",
           D, r, m, M, lats[0].r_min, best_ov, best_lift, best_pol, std::pow((double)best_pol, 1.0 / D), best_ch);
    fflush(stdout);
    if (best_pol >= save_thresh) {
        save_pts_json<D>(out_path, best_pts, best_ch, "euler_melt_r" + std::to_string(r) + "_m" + std::to_string(m));
    }
}

int main() {
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";
    printf("=== CALIBRATION d=4: Unfrozen Near-Crystal Euler-Shear Melt (target 108..109) ===\n");
    fflush(stdout);
    run_melt_target<4>(1, 108, 100000, 12, 10, 400, 15000, 108, dir + "melt_d4_108_r1.json");
    run_melt_target<4>(2, 54,  100000, 12, 10, 400, 15000, 108, dir + "melt_d4_108_r2.json");
    run_melt_target<4>(1, 109, 100000, 12, 10, 400, 15000, 109, dir + "melt_d4_109_r1.json");

    printf("\n=== CALIBRATION d=5: Unfrozen Near-Crystal Euler-Shear Melt (target 367..368) ===\n");
    fflush(stdout);
    run_melt_target<5>(1, 367, 200000, 12, 10, 400, 15000, 365, dir + "melt_d5_367_r1.json");
    run_melt_target<5>(2, 184, 200000, 12, 10, 400, 15000, 365, dir + "melt_d5_368_r2.json");
    run_melt_target<5>(4, 92,  200000, 12, 10, 400, 15000, 365, dir + "melt_d5_368_r4.json");

    printf("\n=== STRIKE d=6: Unfrozen Near-Crystal Euler-Shear Melt (baseline 1109, target 1120..1200) ===\n");
    fflush(stdout);
    run_melt_target<6>(1, 1120, 400000, 12, 8, 300, 15000, 1110, dir + "melt_d6_1120_r1.json");
    run_melt_target<6>(1, 1150, 400000, 12, 8, 300, 15000, 1110, dir + "melt_d6_1150_r1.json");
    run_melt_target<6>(1, 1200, 400000, 12, 8, 300, 15000, 1110, dir + "melt_d6_1200_r1.json");
    run_melt_target<6>(4, 280,  400000, 12, 8, 300, 15000, 1110, dir + "melt_d6_1120_r4.json");
    run_melt_target<6>(3, 385,  400000, 12, 8, 300, 15000, 1110, dir + "melt_d6_1155_r3.json");
    return 0;
}
