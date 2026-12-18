// Multi-Basis Continuous-Torus Crystal Forge on (R/7Z)^D (d = 4, 5, 6, 7, 8)
// Packs M = r * m unit L_inf cubes (radius R = 2.0 on [0, 7)^D) as an r-atom chiral crystal:
//   X = \bigcup_{c=0}^{r-1} (\Lambda_m + s_c)
// where \Lambda_m is a continuous rank-1 (or rank-2) sublattice of (R/7Z)^D of order m (arbitrary m!)
// and s_0 = 0, s_1, ..., s_{r-1} \in [0, 7)^D are continuous basis shifts optimized via
// Harmonic-Soft-L_inf FIRE + Deep-Hole Basin-Hopping!
// Zero-loss floor homomorphism x -> floor(x + delta) mod 7 guarantees exact C_7^D independent sets of size M!
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 multibasis_torus_crystal.cpp -o multibasis_torus_crystal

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

template <int D>
struct LatticeInfo {
    int m;
    std::array<int, D> gen;
    double r_min; // exact min L_inf distance on [0, 7)^D
    std::vector<std::array<double, D>> pts; // m lattice points in [0, 7)^D
};

// Ultra-fast integer scan for continuous rank-1 Korobov sublattices of order m in (R/7Z)^D
// Exact min L_inf distance = (7.0 / m) * min_{k=1..m/2} max_j min(k*a_j % m, m - k*a_j % m)
template <int D>
std::vector<LatticeInfo<D>> find_good_lattices(int m, double min_req_r, int n_trials, int keep_top, uint64_t seed) {
    int thresh_int = (int)std::ceil(min_req_r * m / 7.0 - 1e-12);
    int half_m = m / 2;
    std::vector<LatticeInfo<D>> found;

    #pragma omp parallel
    {
        std::mt19937_64 rng(seed + 1000003ULL * omp_get_thread_num());
        std::vector<LatticeInfo<D>> local_found;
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
                        if (mx >= cur_min) break; // early exit on coords
                    }
                }
                if (mx < thresh_int) { ok = false; break; }
                if (mx < cur_min) cur_min = mx;
            }
            if (ok) {
                LatticeInfo<D> info;
                info.m = m;
                info.gen = a;
                info.r_min = (7.0 * cur_min) / (double)m;
                local_found.push_back(info);
            }
        }
        #pragma omp critical
        {
            found.insert(found.end(), local_found.begin(), local_found.end());
        }
    }

    // Sort by r_min descending, deduplicate by r_min + gen[1], keep diverse top lattices
    std::sort(found.begin(), found.end(), [](const auto& x, const auto& y) {
        return x.r_min > y.r_min;
    });

    std::vector<LatticeInfo<D>> selected;
    // Take top half by highest r_min + bottom/mid half diverse valid lattices (for deeper holes!)
    int n_hi = std::min((int)found.size(), (keep_top * 2) / 3);
    for (int i = 0; i < n_hi; ++i) selected.push_back(found[i]);
    if ((int)found.size() > n_hi && (int)selected.size() < keep_top) {
        int rem = keep_top - (int)selected.size();
        int step = std::max(1, ((int)found.size() - n_hi) / rem);
        for (int i = n_hi; i < (int)found.size() && (int)selected.size() < keep_top; i += step) {
            selected.push_back(found[i]);
        }
    }

    // Populate actual coordinates in [0, 7)^D
    for (auto& info : selected) {
        info.pts.resize(m);
        double scale = 7.0 / (double)m;
        for (int k = 0; k < m; ++k) {
            for (int j = 0; j < D; ++j) {
                info.pts[k][j] = scale * (double)((1LL * k * info.gen[j]) % m);
            }
        }
    }
    return selected;
}

// Optimize r continuous basis shifts s[0..r-1] (s[0] = 0 fixed) modulo lattice L!
// Returns (min_pairwise_dist, best_shifts). Goal: min_pairwise_dist >= 2.00001!
template <int D>
struct CrystalSolver {
    const LatticeInfo<D>& L;
    int r; // number of basis atoms
    int m;

    // Evaluate harmonic soft-L_inf energy & forces for shifts s[0..r-1] at radius R_eval
    // Also returns exact min_dist across ALL inter-atom pairs + lattice shifts!
    double eval_energy_forces(const std::vector<std::array<double, D>>& s, double R_eval,
                              std::vector<std::array<double, D>>& F, double& exact_min_dist,
                              int& n_overlaps, std::vector<double>& atom_E) const {
        for (int p = 0; p < r; ++p) { F[p].fill(0.0); atom_E[p] = 0.0; }
        double total_E = 0.0;
        exact_min_dist = L.r_min;
        n_overlaps = 0;

        for (int p = 0; p < r; ++p) {
            for (int q = p + 1; q < r; ++q) {
                double diff0[D];
                for (int j = 0; j < D; ++j) diff0[j] = s[p][j] - s[q][j];

                for (int k = 0; k < m; ++k) {
                    const auto& lk = L.pts[k];
                    double g[D];
                    double dsign[D];
                    double dmax = 0.0;
                    double gmin = 1e9;
                    bool ov = true;

                    for (int j = 0; j < D; ++j) {
                        double dj = sdiff7(diff0[j], lk[j]); // (s_p - s_q) - L_k wrapped to [-3.5, 3.5]
                        double ad = std::abs(dj);
                        if (ad > dmax) dmax = ad;
                        if (ad >= R_eval) {
                            ov = false;
                            // Continue only if we need exact_min_dist? Wait: if dmax >= exact_min_dist, break!
                            if (dmax >= exact_min_dist) break;
                        } else if (ov) {
                            double gj = R_eval - ad;
                            g[j] = gj;
                            dsign[j] = (dj > 0.0) ? 1.0 : ((dj < 0.0) ? -1.0 : 1.0);
                            if (gj < gmin) gmin = gj;
                        }
                    }
                    if (dmax < exact_min_dist) exact_min_dist = dmax;

                    if (ov) {
                        ++n_overlaps;
                        double W = 0.0;
                        double rat[D];
                        for (int j = 0; j < D; ++j) {
                            double rj = gmin / g[j];
                            rat[j] = rj;
                            W += rj * rj;
                        }
                        double Euv = 0.5 * (gmin * gmin) / W;
                        total_E += Euv;
                        atom_E[p] += Euv;
                        atom_E[q] += Euv;
                        double coef = gmin / (W * W);
                        for (int j = 0; j < D; ++j) {
                            double rj = rat[j];
                            double fj = coef * (rj * rj * rj) * dsign[j];
                            F[p][j] += fj;
                            F[q][j] -= fj;
                        }
                    }
                }
            }
        }
        F[0].fill(0.0); // anchor atom 0 at origin
        return total_E;
    }

    // Find a deep hole in (R/7Z)^D far from existing atoms s[0..cur_count-1] + L
    std::array<double, D> sample_deep_hole(const std::vector<std::array<double, D>>& s, int cur_count,
                                           std::mt19937_64& rng, int n_samp) const {
        std::uniform_real_distribution<double> u7(0.0, L_TOR);
        std::array<double, D> best_pt{};
        double best_d = -1.0;

        for (int t = 0; t < n_samp; ++t) {
            std::array<double, D> cand;
            for (int j = 0; j < D; ++j) cand[j] = u7(rng);
            double md = 3.5;
            for (int p = 0; p < cur_count; ++p) {
                double diff0[D];
                for (int j = 0; j < D; ++j) diff0[j] = cand[j] - s[p][j];
                for (int k = 0; k < m; ++k) {
                    const auto& lk = L.pts[k];
                    double dmax = 0.0;
                    for (int j = 0; j < D; ++j) {
                        double ad = std::abs(sdiff7(diff0[j], lk[j]));
                        if (ad > dmax) {
                            dmax = ad;
                            if (dmax >= md) break;
                        }
                    }
                    if (dmax < md) {
                        md = dmax;
                        if (md <= best_d) goto next_sample;
                    }
                }
            }
            if (md > best_d) {
                best_d = md;
                best_pt = cand;
                if (best_d >= 2.02) break; // already strictly feasible!
            }
            next_sample:;
        }
        return best_pt;
    }

    // Solve with Greedy Deep-Hole Initialization + FIRE + Basin-Hopping Teleportation!
    std::pair<double, std::vector<std::array<double, D>>> solve(uint64_t seed, int n_hops, int fire_steps) const {
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> u7(0.0, L_TOR);
        std::normal_distribution<double> gauss(0.0, 0.25);

        std::vector<std::array<double, D>> s(r);
        s[0].fill(0.0);
        // Greedy sequential deep-hole placement!
        for (int p = 1; p < r; ++p) {
            s[p] = sample_deep_hole(s, p, rng, 250);
        }

        std::vector<std::array<double, D>> best_s = s;
        double best_min_d = 0.0;
        double R_target = 2.002;

        std::vector<std::array<double, D>> v(r), F(r);
        std::vector<double> atom_E(r);

        auto run_fire = [&](std::vector<std::array<double, D>>& cur_s, int steps, double R_eval) {
            for (int p = 0; p < r; ++p) v[p].fill(0.0);
            double dt = 0.15, alpha = 0.15;
            int n_pos = 0;
            double md = 0.0; int nov = 0;
            double E = eval_energy_forces(cur_s, R_eval, F, md, nov, atom_E);
            if (md > best_min_d) { best_min_d = md; best_s = cur_s; }
            if (md >= 2.0001) return md;

            for (int st = 0; st < steps; ++st) {
                double P = 0.0, v2 = 0.0, f2 = 0.0;
                for (int p = 1; p < r; ++p) {
                    for (int j = 0; j < D; ++j) {
                        v[p][j] += dt * F[p][j];
                        P += v[p][j] * F[p][j];
                        v2 += v[p][j] * v[p][j];
                        f2 += F[p][j] * F[p][j];
                    }
                }
                if (f2 < 1e-24) break;
                double sc = (v2 > 1e-30 && f2 > 1e-30) ? (alpha * std::sqrt(v2 / f2)) : 0.0;
                for (int p = 1; p < r; ++p) {
                    for (int j = 0; j < D; ++j) {
                        v[p][j] = (1.0 - alpha) * v[p][j] + sc * F[p][j];
                        double dx = std::clamp(dt * v[p][j], -0.4, 0.4);
                        cur_s[p][j] = wrap7(cur_s[p][j] + dx);
                    }
                }
                if (P > 0.0) {
                    if (++n_pos > 5) { dt = std::min(dt * 1.1, 0.5); alpha *= 0.99; }
                } else {
                    n_pos = 0; dt = std::max(dt * 0.5, 0.005); alpha = 0.15;
                    for (int p = 0; p < r; ++p) v[p].fill(0.0);
                }
                E = eval_energy_forces(cur_s, R_eval, F, md, nov, atom_E);
                if (md > best_min_d) { best_min_d = md; best_s = cur_s; }
                if (md >= 2.0001 || nov == 0) return md;
            }
            return md;
        };

        run_fire(s, fire_steps, R_target);
        if (best_min_d >= 2.0001) return {best_min_d, best_s};

        for (int hop = 0; hop < n_hops && best_min_d < 2.0001; ++hop) {
            s = best_s;
            double md = 0.0; int nov = 0;
            eval_energy_forces(s, R_target, F, md, nov, atom_E);
            if (hop % 3 == 0 && r >= 2) {
                // Teleport worst-energy atom (p >= 1) to a fresh deep hole!
                int worst = 1;
                for (int p = 2; p < r; ++p) if (atom_E[p] > atom_E[worst]) worst = p;
                // Temporarily swap worst to end and sample hole against others
                std::vector<std::array<double, D>> others;
                for (int p = 0; p < r; ++p) if (p != worst) others.push_back(s[p]);
                s[worst] = sample_deep_hole(others, r - 1, rng, 180);
            } else {
                // Kick all basis atoms smoothly
                double sig = (hop % 2 == 0) ? 0.18 : 0.45;
                for (int p = 1; p < r; ++p)
                    for (int j = 0; j < D; ++j)
                        s[p][j] = wrap7(s[p][j] + gauss(rng) * (sig / 0.25));
            }
            // Adaptive R_eval slightly above current best_min_d so gradients stay sharp!
            double R_cur = std::max(2.002, best_min_d + 0.06);
            run_fire(s, fire_steps, R_cur);
            if (best_min_d < 2.0001) run_fire(s, fire_steps / 2, 2.002);
        }
        return {best_min_d, best_s};
    }
};

// Zero-loss floor-rounding with chiral-enforcing global shift delta in [0, 7)^D + exact verification!
template <int D>
bool verify_and_export_crystal(const LatticeInfo<D>& L, const std::vector<std::array<double, D>>& shifts,
                               const std::string& path, int& out_chiral_ov, bool save_file) {
    int r = (int)shifts.size();
    int M = r * L.m;
    std::vector<std::array<double, D>> cont_pts;
    cont_pts.reserve(M);
    for (int p = 0; p < r; ++p) {
        for (int k = 0; k < L.m; ++k) {
            std::array<double, D> pt;
            for (int j = 0; j < D; ++j) pt[j] = wrap7(L.pts[k][j] + shifts[p][j]);
            cont_pts.push_back(pt);
        }
    }

    // Try 32 generic shifts delta in [0, 7)^D to find a strictly chiral (|S cap -S| = 0) zero-loss floor rounding!
    std::mt19937_64 rng(987654321ULL + M);
    std::uniform_real_distribution<double> u7(0.0, L_TOR);

    std::vector<std::array<uint8_t, D>> best_disc;
    int best_ch = M + 1;
    bool any_valid = false;

    for (int sh = 0; sh < 32; ++sh) {
        std::array<double, D> delta;
        for (int j = 0; j < D; ++j) delta[j] = (sh == 0) ? 0.137 : u7(rng);

        std::vector<std::array<uint8_t, D>> disc(M);
        std::vector<uint64_t> keys(M);
        for (int i = 0; i < M; ++i) {
            uint64_t key = 0;
            for (int j = 0; j < D; ++j) {
                int c = (int)std::floor(wrap7(cont_pts[i][j] + delta[j])) % 7;
                if (c < 0) c += 7;
                disc[i][j] = (uint8_t)c;
                key = key * 7 + c;
            }
            keys[i] = key;
        }
        std::vector<uint64_t> sk = keys;
        std::sort(sk.begin(), sk.end());
        bool dup = false;
        for (int i = 1; i < M; ++i) if (sk[i] == sk[i - 1]) { dup = true; break; }
        if (dup) continue;

        // Exact pairwise conflict verification!
        bool ok = true;
        #pragma omp parallel for schedule(dynamic, 32) reduction(&&:ok)
        for (int i = 0; i < M; ++i) {
            if (!ok) continue;
            for (int k = i + 1; k < M; ++k) {
                bool conf = true;
                for (int j = 0; j < D; ++j) {
                    int d = std::abs((int)disc[i][j] - (int)disc[k][j]);
                    if (d > 3) d = 7 - d;
                    if (d >= 2) { conf = false; break; }
                }
                if (conf) { ok = false; break; }
            }
        }
        if (!ok) continue;

        any_valid = true;
        int ch = 0;
        for (int i = 0; i < M; ++i) {
            uint64_t nk = 0;
            for (int j = 0; j < D; ++j) {
                int c = disc[i][j];
                nk = nk * 7 + (c == 0 ? 0 : (7 - c));
            }
            if (std::binary_search(sk.begin(), sk.end(), nk)) ++ch;
        }
        if (ch < best_ch) {
            best_ch = ch;
            best_disc = std::move(disc);
            if (best_ch == 0) break;
        }
    }

    if (!any_valid) return false;
    out_chiral_ov = best_ch;
    if (save_file) {
        std::ofstream out(path);
        out << "{\n  \"d\": " << D << ",\n  \"size\": " << M
            << ",\n  \"r_basis\": " << r << ",\n  \"m_lattice\": " << L.m
            << ",\n  \"chiral_overlap\": " << best_ch
            << ",\n  \"gen\": [";
        for (int j = 0; j < D; ++j) out << L.gen[j] << (j + 1 < D ? "," : "");
        out << "],\n  \"vertices\": [\n";
        for (int i = 0; i < M; ++i) {
            out << "    [";
            for (int j = 0; j < D; ++j) out << (int)best_disc[i][j] << (j + 1 < D ? "," : "");
            out << "]" << (i + 1 < M ? "," : "") << "\n";
        }
        out << "  ]\n}\n";
    }
    return true;
}

template <int D>
bool attack_rm(int r, int m, int lat_trials, int n_lats, int n_hops, int fire_steps,
               const std::string& out_path) {
    int M = r * m;
    double req_r = 2.0001;
    auto lats = find_good_lattices<D>(m, req_r, lat_trials, n_lats, 100003ULL * D + 997ULL * m + r);
    if (lats.empty()) {
        printf("  [d=%d r=%d m=%d M=%d] NO valid base lattice found\n", D, r, m, M);
        fflush(stdout);
        return false;
    }

    double global_best_d = 0.0;
    int best_li = -1;
    std::vector<std::array<double, D>> best_shifts;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int li = 0; li < (int)lats.size(); ++li) {
        CrystalSolver<D> solver{lats[li], r, m};
        auto [md, sh] = solver.solve(777777ULL * (li + 1) + 131ULL * M, n_hops, fire_steps);
        #pragma omp critical
        {
            if (md > global_best_d) {
                global_best_d = md;
                best_li = li;
                best_shifts = std::move(sh);
            }
        }
    }

    int ch_ov = -1;
    bool certified = false;
    if (global_best_d >= 1.99999 && best_li >= 0) {
        certified = verify_and_export_crystal<D>(lats[best_li], best_shifts, out_path, ch_ov, true);
    }
    printf("  [d=%d r=%2d m=%4d -> M=%5d (rate=%.6f)] top_lat_r=%.4f -> best_min_d=%.5f | CERTIFIED=%d | |S∩-S|=%d\n",
           D, r, m, M, std::pow((double)M, 1.0 / D), lats[0].r_min, global_best_d, (int)certified, ch_ov);
    fflush(stdout);
    return certified;
}

int main(int argc, char** argv) {
    int mode = (argc > 1) ? std::atoi(argv[1]) : 0;
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";

    if (mode == 4 || mode == 0) {
        printf("\n=== CALIBRATION d=4 (Korobov ceiling=105, target=108..109) ===\n");
        fflush(stdout);
        attack_rm<4>(2, 54, 150000, 36, 40, 250, dir + "crystal_d4_108_r2.json");
        attack_rm<4>(3, 36, 150000, 36, 40, 250, dir + "crystal_d4_108_r3.json");
        attack_rm<4>(4, 27, 150000, 36, 40, 250, dir + "crystal_d4_108_r4.json");
        attack_rm<4>(6, 18, 150000, 36, 40, 250, dir + "crystal_d4_108_r6.json");
    }

    if (mode == 5 || mode == 0) {
        printf("\n=== CALIBRATION d=5 (linear=343, record=367, target=360..370) ===\n");
        fflush(stdout);
        attack_rm<5>(2, 180, 300000, 36, 30, 250, dir + "crystal_d5_360_r2.json");
        attack_rm<5>(3, 120, 300000, 36, 30, 250, dir + "crystal_d5_360_r3.json");
        attack_rm<5>(4, 92,  300000, 36, 30, 250, dir + "crystal_d5_368_r4.json");
        attack_rm<5>(5, 74,  300000, 36, 35, 250, dir + "crystal_d5_370_r5.json");
    }

    if (mode == 6 || mode == 0) {
        printf("\n=== STRIKE d=6 (sliver=1074, record=1109, rate-break=1198) ===\n");
        fflush(stdout);
        attack_rm<6>(2, 556, 600000, 36, 25, 200, dir + "crystal_d6_1112_r2.json");
        attack_rm<6>(3, 372, 600000, 36, 25, 200, dir + "crystal_d6_1116_r3.json");
        attack_rm<6>(4, 280, 600000, 36, 25, 200, dir + "crystal_d6_1120_r4.json");
        attack_rm<6>(5, 224, 600000, 36, 25, 200, dir + "crystal_d6_1120_r5.json");
        attack_rm<6>(7, 160, 600000, 36, 25, 200, dir + "crystal_d6_1120_r7.json");
        attack_rm<6>(3, 385, 600000, 36, 25, 200, dir + "crystal_d6_1155_r3.json");
        attack_rm<6>(4, 300, 600000, 36, 25, 200, dir + "crystal_d6_1200_r4.json");
    }

    if (mode == 7 || mode == 0) {
        printf("\n=== STRIKE d=7 (chiral=3430, general=3686, rate-break=3896) ===\n");
        fflush(stdout);
        attack_rm<7>(2, 1750, 800000, 24, 20, 180, dir + "crystal_d7_3500_r2.json");
        attack_rm<7>(3, 1170, 800000, 24, 20, 180, dir + "crystal_d7_3510_r3.json");
        attack_rm<7>(3, 1235, 800000, 24, 20, 180, dir + "crystal_d7_3705_r3.json");
        attack_rm<7>(4, 925,  800000, 24, 20, 180, dir + "crystal_d7_3700_r4.json");
        attack_rm<7>(5, 740,  800000, 24, 20, 180, dir + "crystal_d7_3700_r5.json");
    }

    if (mode == 8) {
        printf("\n=== STRIKE d=8 (record=12143, rate-break=12695) ===\n");
        fflush(stdout);
        attack_rm<8>(3, 4060, 1000000, 24, 15, 150, dir + "crystal_d8_12180_r3.json");
        attack_rm<8>(4, 3050, 1000000, 24, 15, 150, dir + "crystal_d8_12200_r4.json");
    }
    return 0;
}
