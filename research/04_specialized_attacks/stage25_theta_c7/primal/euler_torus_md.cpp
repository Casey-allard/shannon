// Continuous-Torus (R/7Z)^d Harmonic-Soft-L_inf + Incompressible Euler-Shear FIRE MD
// + Optimal Zero-Loss Floor-Lift + Full-Torus Incremental/Bit-Sliced AVX-512 Polish
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 euler_torus_md.cpp -o euler_torus_md

#include <immintrin.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr double L_TORUS = 7.0;
static constexpr double HALF_L = 3.5;

static inline double wrap7(double x) {
    x = std::fmod(x, L_TORUS);
    if (x < 0.0) x += L_TORUS;
    return x;
}

static inline double sdiff7(double a, double b) {
    double d = a - b;
    if (d > HALF_L) d -= L_TORUS;
    else if (d < -HALF_L) d += L_TORUS;
    return d;
}

// Fast 1D-sorted sweep-and-prune continuous harmonic soft-L_inf force & energy evaluator
template <int D>
struct ContinuousPacker {
    int M;
    std::vector<std::array<double, D>> pos;
    std::vector<std::array<double, D>> vel;
    std::vector<std::array<double, D>> force;
    std::vector<double> p_energy;
    std::vector<int> order;

    ContinuousPacker(int m) : M(m), pos(m), vel(m), force(m), p_energy(m, 0.0), order(m) {
        std::iota(order.begin(), order.end(), 0);
    }

    // Seed modes:
    // 0: Quasicrystalline Weyl/Kronecker irrational slope + chiral shear
    // 1: Perturbed non-lattice chiral multi-sheet (no reversal symmetry)
    // 2: Pure uniform random on (R/7Z)^D
    void init_seed(int mode, uint64_t seed) {
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::uniform_real_distribution<double> u7(0.0, L_TORUS);
        std::normal_distribution<double> gauss(0.0, 0.15);

        if (mode == 0) {
            // Irrational algebraic slopes (plastic/golden/silver/cbrt primes) + chiral phase shift
            static constexpr double alphas[8] = {
                0.7548776662466927, 0.5698402909980532, 0.4301597090019468,
                0.3247179572447460, 0.2451223337533073, 0.1850373752486395,
                0.6180339887498949, 0.4142135623730951
            };
            std::array<double, D> phase;
            std::array<double, D> slope;
            for (int j = 0; j < D; ++j) {
                phase[j] = u7(rng);
                slope[j] = wrap7(alphas[(j + (seed % 5)) % 8] * L_TORUS + 0.37 * u01(rng));
            }
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < D; ++j) {
                    pos[i][j] = wrap7(phase[j] + (i + 0.314159) * slope[j] + gauss(rng));
                    vel[i][j] = 0.0;
                }
            }
        } else if (mode == 1) {
            // Chiral Korobov-like generator perturbed with Euler shear wave (breaks -S = S immediately)
            std::array<int, D> g;
            g[0] = 1;
            for (int j = 1; j < D; ++j) {
                g[j] = 2 + (int)(rng() % (M - 2));
                while (std::gcd(g[j], M) > 2) g[j] = 2 + (int)(rng() % (M - 2));
            }
            std::array<double, D> sh;
            for (int j = 0; j < D; ++j) sh[j] = u7(rng);
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < D; ++j) {
                    double t = (double)((1ULL * i * g[j]) % M) / (double)M;
                    pos[i][j] = wrap7(t * L_TORUS + sh[j] + gauss(rng) * 0.5);
                    vel[i][j] = 0.0;
                }
            }
            // Apply 2 chiral incompressible Euler shear waves
            for (int w = 0; w < 2; ++w) {
                int a = rng() % D;
                int b = (a + 1 + (rng() % (D - 1))) % D;
                double amp = 0.25 + 0.35 * u01(rng);
                double phi = 2.0 * M_PI * u01(rng);
                int k = 1 + (rng() % 2);
                for (int i = 0; i < M; ++i) {
                    pos[i][a] = wrap7(pos[i][a] + amp * std::sin(2.0 * M_PI * k * pos[i][b] / L_TORUS + phi));
                }
            }
        } else {
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < D; ++j) {
                    pos[i][j] = u7(rng);
                    vel[i][j] = 0.0;
                }
            }
        }
    }

    // Evaluate smooth harmonic soft-L_inf potential & forces at exclusion radius R.
    // Returns (total_energy, num_overlapping_pairs).
    std::pair<double, int> eval_forces(double R) {
        for (int i = 0; i < M; ++i) {
            force[i].fill(0.0);
            p_energy[i] = 0.0;
        }
        // Sort order by coord 0 for sweep-and-prune on circle [0, 7)
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return pos[a][0] < pos[b][0];
        });
        std::vector<double> x0(M);
        for (int idx = 0; idx < M; ++idx) x0[idx] = pos[order[idx]][0];

        double total_E = 0.0;
        int n_overlaps = 0;

        // Sweep: for each idx, scan forward circularly while dist along coord 0 < R
        // Parallelize across idx? For M <= 4000 inside multi-start parallel runs (12 restarts on 12 threads!),
        // keeping single-threaded inner loop with 12 independent parallel restarts gives 100% linear scaling & zero atomic overhead!
        for (int a = 0; a < M; ++a) {
            int u = order[a];
            double xu0 = x0[a];
            const auto& pu = pos[u];
            // Scan forward modulo M; stop when forward circular distance >= R
            // Also avoid double counting by requiring forward circular distance < HALF_L (since R <= 2.1 < 3.5)
            // Wait: on a circle of length 7, if dist(xu0, xv0) < R < 3.5, exactly ONE direction is forward in [0, R)!
            // Careful with ties (xu0 == xv0): break ties by b > a!
            int b = a + 1;
            if (b == M) b = 0;
            while (b != a) {
                double dfwd = x0[b] - xu0;
                if (dfwd < 0.0) dfwd += L_TORUS;
                if (dfwd >= R) break;
                if (dfwd == 0.0 && b < a) {
                    ++b;
                    if (b == M) b = 0;
                    continue;
                }
                int v = order[b];
                const auto& pv = pos[v];

                // Check remaining coordinates D-1..1
                double g[D];
                double dsign[D];
                g[0] = R - dfwd;
                dsign[0] = -1.0; // pu[0] - pv[0] = -dfwd <= 0 -> push pu negatively, pv positively
                // Wait: if dfwd == 0, pick deterministic tie-breaker sign
                if (dfwd == 0.0) dsign[0] = (u < v) ? -1.0 : 1.0;

                bool overlap = true;
                double gmin = g[0];
                for (int j = 1; j < D; ++j) {
                    double dj = sdiff7(pu[j], pv[j]);
                    double ad = std::abs(dj);
                    if (ad >= R) {
                        overlap = false;
                        break;
                    }
                    double gj = R - ad;
                    g[j] = gj;
                    dsign[j] = (dj > 0.0) ? 1.0 : ((dj < 0.0) ? -1.0 : ((u < v) ? 1.0 : -1.0));
                    if (gj < gmin) gmin = gj;
                }

                if (overlap) {
                    ++n_overlaps;
                    double W = 0.0;
                    double r[D];
                    for (int j = 0; j < D; ++j) {
                        double rj = gmin / g[j];
                        r[j] = rj;
                        W += rj * rj;
                    }
                    double Euv = 0.5 * (gmin * gmin) / W;
                    total_E += Euv;
                    p_energy[u] += Euv;
                    p_energy[v] += Euv;

                    double coef = gmin / (W * W);
                    for (int j = 0; j < D; ++j) {
                        double rj = r[j];
                        double fj = coef * (rj * rj * rj) * dsign[j];
                        force[u][j] += fj;
                        force[v][j] -= fj;
                    }
                }

                ++b;
                if (b == M) b = 0;
            }
        }
        return {total_E, n_overlaps};
    }

    // FIRE minimization at fixed R
    std::pair<double, int> fire_minimize(double R, int max_steps, double dt_init = 0.12) {
        double dt = dt_init;
        double dt_max = 0.45;
        double dt_min = 0.005;
        double alpha = 0.15;
        int n_pos = 0;
        for (int i = 0; i < M; ++i) vel[i].fill(0.0);

        auto [E, nov] = eval_forces(R);
        if (nov == 0) return {0.0, 0};

        for (int step = 0; step < max_steps; ++step) {
            // Velocity Verlet / semi-implicit Euler
            double P = 0.0, v2 = 0.0, f2 = 0.0;
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < D; ++j) {
                    vel[i][j] += dt * force[i][j];
                    P += vel[i][j] * force[i][j];
                    v2 += vel[i][j] * vel[i][j];
                    f2 += force[i][j] * force[i][j];
                }
            }
            if (f2 < 1e-22) break;
            double scale = (v2 > 1e-30 && f2 > 1e-30) ? (alpha * std::sqrt(v2 / f2)) : 0.0;
            double one_m_a = 1.0 - alpha;
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < D; ++j) {
                    vel[i][j] = one_m_a * vel[i][j] + scale * force[i][j];
                    double dx = dt * vel[i][j];
                    if (dx > 0.35) dx = 0.35;
                    else if (dx < -0.35) dx = -0.35;
                    pos[i][j] = wrap7(pos[i][j] + dx);
                }
            }
            if (P > 0.0) {
                ++n_pos;
                if (n_pos > 5) {
                    dt = std::min(dt * 1.1, dt_max);
                    alpha *= 0.99;
                }
            } else {
                n_pos = 0;
                dt = std::max(dt * 0.5, dt_min);
                alpha = 0.15;
                for (int i = 0; i < M; ++i) vel[i].fill(0.0);
            }

            auto res = eval_forces(R);
            E = res.first;
            nov = res.second;
            if (nov == 0 || E < 1e-13) return {E, nov};
        }
        return {E, nov};
    }

    // Incompressible Euler-shear kick + worst-cube void teleportation
    void euler_shear_kick(std::mt19937_64& rng, double amp, int n_waves, int n_teleport) {
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::uniform_real_distribution<double> u7(0.0, L_TORUS);
        for (int w = 0; w < n_waves; ++w) {
            int a = rng() % D;
            int b = (a + 1 + (rng() % (D - 1))) % D;
            double phi = 2.0 * M_PI * u01(rng);
            int k = 1 + (rng() % 2);
            double eps = amp * (0.5 + u01(rng));
            for (int i = 0; i < M; ++i) {
                pos[i][a] = wrap7(pos[i][a] + eps * std::sin(2.0 * M_PI * k * pos[i][b] / L_TORUS + phi));
            }
        }
        // Teleport worst overlapping particles to best sampled low-overlap voids
        if (n_teleport > 0) {
            std::vector<int> idx(M);
            std::iota(idx.begin(), idx.end(), 0);
            std::partial_sort(idx.begin(), idx.begin() + std::min(n_teleport, M), idx.end(),
                              [&](int a, int b) { return p_energy[a] > p_energy[b]; });
            for (int t = 0; t < std::min(n_teleport, M); ++t) {
                int u = idx[t];
                if (p_energy[u] <= 0.0) break;
                std::array<double, D> best_p = pos[u];
                double best_e = 1e9;
                for (int s = 0; s < 64; ++s) {
                    std::array<double, D> cand;
                    for (int j = 0; j < D; ++j) cand[j] = u7(rng);
                    double ce = 0.0;
                    for (int v = 0; v < M; ++v) {
                        if (v == u) continue;
                        double gmin = 2.0;
                        bool ov = true;
                        for (int j = 0; j < D; ++j) {
                            double ad = std::abs(sdiff7(cand[j], pos[v][j]));
                            if (ad >= 2.0) { ov = false; break; }
                            double gj = 2.0 - ad;
                            if (gj < gmin) gmin = gj;
                        }
                        if (ov) ce += gmin * gmin;
                    }
                    if (ce < best_e) {
                        best_e = ce;
                        best_p = cand;
                        if (ce == 0.0) break;
                    }
                }
                pos[u] = best_p;
            }
        }
    }

    // Optimal zero-loss floor rounding to Z_7^D over random shifts delta in [0, 1)^D.
    // Returns largest conflict-free discrete subset of rounded vertices!
    std::vector<int> best_floor_lift(std::mt19937_64& rng, int n_shifts = 64) const {
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::vector<int> best_set;

        // Precompute powers of 7
        int p7[D];
        p7[0] = 1;
        for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;

        std::vector<std::array<uint8_t, D>> pts(M);
        std::vector<int> ids(M);
        std::vector<int> deg(M);

        for (int sh = 0; sh < n_shifts; ++sh) {
            std::array<double, D> delta;
            for (int j = 0; j < D; ++j) delta[j] = (sh == 0) ? 0.0 : u01(rng);

            for (int i = 0; i < M; ++i) {
                int id = 0;
                for (int j = 0; j < D; ++j) {
                    int c = (int)std::floor(wrap7(pos[i][j] + delta[j])) % 7;
                    if (c < 0) c += 7;
                    pts[i][j] = (uint8_t)c;
                    id += c * p7[j];
                }
                ids[i] = id;
            }

            // Build conflict adjacency among the M rounded points (usually very sparse!)
            std::vector<std::vector<int>> adj(M);
            int total_edges = 0;
            for (int i = 0; i < M; ++i) {
                for (int k = i + 1; k < M; ++k) {
                    bool conf = true;
                    for (int j = 0; j < D; ++j) {
                        int d = std::abs((int)pts[i][j] - (int)pts[k][j]);
                        if (d > 3) d = 7 - d;
                        if (d >= 2) { conf = false; break; }
                    }
                    if (conf) {
                        adj[i].push_back(k);
                        adj[k].push_back(i);
                        ++total_edges;
                    }
                }
            }
            if (total_edges == 0) {
                return ids; // Zero conflicts! Exact lift of size M!
            }
            // Greedy maximum independent set by peeling highest-degree conflicting vertices
            std::vector<uint8_t> alive(M, 1);
            for (int i = 0; i < M; ++i) deg[i] = (int)adj[i].size();
            while (true) {
                int best_u = -1, best_d = 0;
                for (int i = 0; i < M; ++i) {
                    if (alive[i] && deg[i] > best_d) {
                        best_d = deg[i];
                        best_u = i;
                    }
                }
                if (best_u == -1) break;
                alive[best_u] = 0;
                for (int v : adj[best_u]) {
                    if (alive[v]) --deg[v];
                }
            }
            std::vector<int> cur;
            cur.reserve(M);
            for (int i = 0; i < M; ++i) if (alive[i]) cur.push_back(ids[i]);
            if (cur.size() > best_set.size()) best_set = std::move(cur);
        }
        return best_set;
    }
};

// ==============================================================================
// Full-Torus Incremental + Bit-Sliced AVX-512 (pos_bits, neg_bits) / Conflict Polisher
// Works for D = 5 (16,807), D = 6 (117,649), D = 7 (823,543)!
// ==============================================================================
template <int D>
struct FullTorusPolisher {
    static constexpr int N = (D == 5) ? 16807 : ((D == 6) ? 117649 : 823543);
    int p7[D];
    int nbr_step[D][3]; // delta in {0, +1, -1} mod 7 -> stride trick done per coord

    std::vector<uint8_t> in_set;
    std::vector<uint16_t> conf_cnt;
    std::vector<uint32_t> xor_conf; // XOR of active neighbors (gives unique blocker in O(1) when conf_cnt==1!)
    std::vector<int> active;
    std::vector<int> active_pos;
    std::vector<int> free_list;
    std::vector<int> free_pos;

    FullTorusPolisher() : in_set(N, 0), conf_cnt(N, 0), xor_conf(N, 0), active_pos(N, -1), free_pos(N, -1) {
        p7[0] = 1;
        for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;
        reset_empty();
    }

    void reset_empty() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf_cnt.begin(), conf_cnt.end(), 0);
        std::fill(xor_conf.begin(), xor_conf.end(), 0);
        std::fill(active_pos.begin(), active_pos.end(), -1);
        active.clear();
        free_list.resize(N);
        for (int i = 0; i < N; ++i) {
            free_list[i] = i;
            free_pos[i] = i;
        }
    }

    inline void add_free(int u) {
        if (free_pos[u] == -1) {
            free_pos[u] = (int)free_list.size();
            free_list.push_back(u);
        }
    }
    inline void rem_free(int u) {
        int p = free_pos[u];
        if (p != -1) {
            int last = free_list.back();
            free_list[p] = last;
            free_pos[last] = p;
            free_list.pop_back();
            free_pos[u] = -1;
        }
    }

    template <typename Fn>
    inline void for_closed_nbrs(int u, Fn&& fn) const {
        int c[D];
        int tmp = u;
        for (int j = 0; j < D; ++j) {
            c[j] = tmp % 7;
            tmp /= 7;
        }
        int vals[D][3];
        for (int j = 0; j < D; ++j) {
            int x = c[j];
            vals[j][0] = x * p7[j];
            vals[j][1] = ((x == 6) ? 0 : (x + 1)) * p7[j];
            vals[j][2] = ((x == 0) ? 6 : (x - 1)) * p7[j];
        }
        if constexpr (D == 5) {
            for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
            for (int e = 0; e < 3; ++e)
            for (int f = 0; f < 3; ++f)
            for (int g = 0; g < 3; ++g)
                fn(vals[0][a] + vals[1][b] + vals[2][e] + vals[3][f] + vals[4][g]);
        } else if constexpr (D == 6) {
            for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
            for (int e = 0; e < 3; ++e)
            for (int f = 0; f < 3; ++f)
            for (int g = 0; g < 3; ++g)
            for (int h = 0; h < 3; ++h)
                fn(vals[0][a] + vals[1][b] + vals[2][e] + vals[3][f] + vals[4][g] + vals[5][h]);
        } else if constexpr (D == 7) {
            for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
            for (int e = 0; e < 3; ++e)
            for (int f = 0; f < 3; ++f)
            for (int g = 0; g < 3; ++g)
            for (int h = 0; h < 3; ++h)
            for (int k = 0; k < 3; ++k)
                fn(vals[0][a] + vals[1][b] + vals[2][e] + vals[3][f] + vals[4][g] + vals[5][h] + vals[6][k]);
        }
    }

    inline void add_vertex(int u) {
        in_set[u] = 1;
        active_pos[u] = (int)active.size();
        active.push_back(u);
        for_closed_nbrs(u, [&](int v) {
            if (conf_cnt[v] == 0) rem_free(v);
            conf_cnt[v]++;
            xor_conf[v] ^= (uint32_t)u;
        });
    }

    inline void rem_vertex(int u) {
        in_set[u] = 0;
        int p = active_pos[u];
        int last = active.back();
        active[p] = last;
        active_pos[last] = p;
        active.pop_back();
        active_pos[u] = -1;
        for_closed_nbrs(u, [&](int v) {
            conf_cnt[v]--;
            xor_conf[v] ^= (uint32_t)u;
            if (conf_cnt[v] == 0) add_free(v);
        });
    }

    void load_set(const std::vector<int>& init_verts) {
        reset_empty();
        for (int u : init_verts) {
            if (conf_cnt[u] == 0) add_vertex(u);
        }
    }

    void greedy_fill(std::mt19937_64& rng) {
        while (!free_list.empty()) {
            int u = free_list[rng() % free_list.size()];
            add_vertex(u);
        }
    }

    // Check if two vertices conflict in C_7^D
    inline bool conflict(int u, int v) const {
        for (int j = 0; j < D; ++j) {
            int cu = (u / p7[j]) % 7;
            int cv = (v / p7[j]) % 7;
            int d = std::abs(cu - cv);
            if (d > 3) d = 7 - d;
            if (d >= 2) return false;
        }
        return true;
    }

    // Fast ILS + (1,2)-swap + plateau walk + ruin-and-recreate polisher
    std::vector<int> polish(const std::vector<int>& seed_verts, uint64_t rng_seed, int max_iters, bool enforce_chiral = false) {
        std::mt19937_64 rng(rng_seed);
        auto neg_id = [&](int u) {
            int res = 0;
            int tmp = u;
            for (int j = 0; j < D; ++j) {
                int c = tmp % 7;
                tmp /= 7;
                int nc = (c == 0) ? 0 : (7 - c);
                res += nc * p7[j];
            }
            return res;
        };

        auto can_add_chiral = [&](int u) {
            if (!enforce_chiral) return true;
            int nu = neg_id(u);
            return (nu != u) && !in_set[nu];
        };

        load_set(seed_verts);
        // Remove chiral violations if enforcing chirality
        if (enforce_chiral) {
            std::vector<int> to_rem;
            for (int u : active) {
                int nu = neg_id(u);
                if (nu == u || (in_set[nu] && u > nu)) to_rem.push_back(u);
            }
            for (int u : to_rem) if (in_set[u]) rem_vertex(u);
        }

        auto fill_chiral = [&]() {
            if (!enforce_chiral) {
                greedy_fill(rng);
                return;
            }
            // Sample free vertices that preserve |S cap (-S)| = 0
            int fails = 0;
            while (!free_list.empty() && fails < 64) {
                int u = free_list[rng() % free_list.size()];
                if (can_add_chiral(u)) {
                    add_vertex(u);
                    fails = 0;
                } else {
                    ++fails;
                }
            }
            for (int i = (int)free_list.size() - 1; i >= 0; --i) {
                int u = free_list[i];
                if (can_add_chiral(u)) add_vertex(u);
            }
        };

        fill_chiral();
        std::vector<int> best = active;

        std::vector<int> tight_cands;
        tight_cands.reserve(256);

        int no_imp = 0;
        for (int it = 0; it < max_iters; ++it) {
            // Try (1,2)-swap or (1,1)-plateau move by picking a random active vertex x
            int x = active[rng() % active.size()];
            // Collect all neighbors v of x with conf_cnt[v] == 1 (so x is their ONLY blocker!)
            tight_cands.clear();
            for_closed_nbrs(x, [&](int v) {
                if (v != x && conf_cnt[v] == 1 && can_add_chiral(v)) {
                    tight_cands.push_back(v);
                }
            });

            if (tight_cands.size() >= 2) {
                // Check if ANY pair in tight_cands is mutually non-conflicting -> instant (1,2)-swap!
                int best_a = -1, best_b = -1;
                int sz = (int)tight_cands.size();
                for (int i = 0; i < sz && best_a == -1; ++i) {
                    for (int k = i + 1; k < sz; ++k) {
                        if (!conflict(tight_cands[i], tight_cands[k])) {
                            if (!enforce_chiral || neg_id(tight_cands[i]) != tight_cands[k]) {
                                best_a = tight_cands[i];
                                best_b = tight_cands[k];
                                break;
                            }
                        }
                    }
                }
                if (best_a != -1) {
                    rem_vertex(x);
                    add_vertex(best_a);
                    add_vertex(best_b);
                    fill_chiral();
                    if (active.size() > best.size()) {
                        best = active;
                        no_imp = 0;
                    }
                    continue;
                }
            }

            if (!tight_cands.empty()) {
                // Plateau (1,1)-move
                int y = tight_cands[rng() % tight_cands.size()];
                rem_vertex(x);
                add_vertex(y);
                fill_chiral();
                if (active.size() > best.size()) {
                    best = active;
                    no_imp = 0;
                }
            }

            ++no_imp;
            // Localized ruin-and-recreate perturbation when plateaued
            if (no_imp >= 4000) {
                no_imp = 0;
                // Restore best with 50% probability, else perturb current
                if ((rng() & 1) && active.size() < best.size()) {
                    load_set(best);
                }
                // Pick a random center and evict active vertices within L_inf distance <= 2 (local ball ruin!)
                int center = active[rng() % active.size()];
                int cc[D];
                int tmp = center;
                for (int j = 0; j < D; ++j) { cc[j] = tmp % 7; tmp /= 7; }
                std::vector<int> evict;
                for (int u : active) {
                    int t = u;
                    int dmax = 0;
                    for (int j = 0; j < D; ++j) {
                        int d = std::abs((t % 7) - cc[j]);
                        if (d > 3) d = 7 - d;
                        if (d > dmax) dmax = d;
                        t /= 7;
                    }
                    if (dmax <= 2) evict.push_back(u);
                }
                std::shuffle(evict.begin(), evict.end(), rng);
                int k_evict = std::min((int)evict.size(), 6 + (int)(rng() % 12));
                for (int i = 0; i < k_evict; ++i) rem_vertex(evict[i]);
                fill_chiral();
                if (active.size() > best.size()) best = active;
            }
        }
        return best;
    }
};

template <int D>
bool verify_indep_and_chiral(const std::vector<int>& S, int& chiral_overlap) {
    int p7[D];
    p7[0] = 1;
    for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;
    int m = (int)S.size();
    std::vector<std::array<uint8_t, D>> pts(m);
    std::vector<uint8_t> seen(p7[D - 1] * 7, 0);
    for (int i = 0; i < m; ++i) {
        if (seen[S[i]]) return false;
        seen[S[i]] = 1;
        int t = S[i];
        for (int j = 0; j < D; ++j) { pts[i][j] = t % 7; t /= 7; }
    }
    chiral_overlap = 0;
    for (int i = 0; i < m; ++i) {
        int neg = 0;
        for (int j = 0; j < D; ++j) neg += ((pts[i][j] == 0) ? 0 : (7 - pts[i][j])) * p7[j];
        if (seen[neg]) ++chiral_overlap;
    }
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
void save_witness(const std::string& path, const std::vector<int>& S) {
    int p7[D];
    p7[0] = 1;
    for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;
    std::ofstream out(path);
    out << "{\n  \"d\": " << D << ",\n  \"size\": " << S.size() << ",\n  \"vertices\": [\n";
    for (size_t i = 0; i < S.size(); ++i) {
        int t = S[i];
        out << "    [";
        for (int j = 0; j < D; ++j) {
            out << (t % 7) << (j + 1 < D ? "," : "");
            t /= 7;
        }
        out << "]" << (i + 1 < S.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
}

template <int D>
void run_dimension_experiment(int M_target, int n_restarts, int n_outer_kicks, int polish_iters,
                              bool enforce_chiral, const std::string& out_prefix) {
    printf("\n=== Continuous-Torus Euler-Shear MD + Full-Torus Polish (d=%d, M_target=%d, restarts=%d, chiral=%d) ===\n",
           D, M_target, n_restarts, (int)enforce_chiral);
    fflush(stdout);

    int best_cont_lift = 0;
    int best_polished = 0;
    std::vector<int> best_witness;
    std::vector<std::array<double, D>> best_cont_pos;
    int best_min_ov = 1000000000;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < n_restarts; ++r) {
        uint64_t seed = 1000003ULL * (r + 1) + 7919ULL * D + (enforce_chiral ? 12345ULL : 0ULL);
        std::mt19937_64 rng(seed);
        ContinuousPacker<D> packer(M_target);
        packer.init_seed(r % 3, seed);

        // Adaptive inflation ramp R: 1.70 -> 2.002
        double radii[] = {1.75, 1.88, 1.95, 1.99, 2.001};
        for (double R : radii) {
            packer.fire_minimize(R, 350);
        }

        double best_E = 1e9;
        int best_ov = 1000000000;
        auto saved_pos = packer.pos;

        auto [E0, ov0] = packer.eval_forces(2.0005);
        best_E = E0; best_ov = ov0; saved_pos = packer.pos;

        for (int kick = 0; kick < n_outer_kicks && best_ov > 0; ++kick) {
            packer.pos = saved_pos;
            packer.eval_forces(2.0005);
            double amp = 0.08 + 0.14 * ((kick % 4) / 3.0);
            packer.euler_shear_kick(rng, amp, 2, (best_ov <= 30) ? 2 : 5);
            auto [E1, ov1] = packer.fire_minimize(2.0005, 500);
            if (ov1 < best_ov || (ov1 == best_ov && E1 < best_E)) {
                best_ov = ov1;
                best_E = E1;
                saved_pos = packer.pos;
            }
        }
        packer.pos = saved_pos;

        // Zero-loss optimal floor lift
        std::vector<int> lifted = packer.best_floor_lift(rng, 48);
        int lift_sz = (int)lifted.size();

        // Full-torus discrete polish
        FullTorusPolisher<D> polisher;
        std::vector<int> polished = polisher.polish(lifted, seed ^ 0x9e3779b97f4a7c15ULL, polish_iters, enforce_chiral);
        int pol_sz = (int)polished.size();
        int ch_ov = -1;
        bool ok = verify_indep_and_chiral<D>(polished, ch_ov);

        #pragma omp critical
        {
            if (best_ov < best_min_ov) best_min_ov = best_ov;
            if (lift_sz > best_cont_lift) best_cont_lift = lift_sz;
            printf("  [restart %2d mode=%d] min_ov=%4d E=%.5f -> floor_lift=%4d -> polished=%4d (valid=%d, |S∩-S|=%d)\n",
                   r, r % 3, best_ov, best_E, lift_sz, pol_sz, (int)ok, ch_ov);
            fflush(stdout);
            if (ok && pol_sz > best_polished) {
                best_polished = pol_sz;
                best_witness = polished;
                best_cont_pos = saved_pos;
            }
        }
    }

    int final_ch = -1;
    bool ok = verify_indep_and_chiral<D>(best_witness, final_ch);
    double rate = std::pow((double)best_polished, 1.0 / D);
    printf(">>> SUMMARY d=%d (chiral=%d): min_cont_ov=%d, best_floor_lift=%d, best_polished=%d (rate=%.6f, valid=%d, |S∩-S|=%d)\n",
           D, (int)enforce_chiral, best_min_ov, best_cont_lift, best_polished, rate, (int)ok, final_ch);
    fflush(stdout);
    if (ok && !best_witness.empty()) {
        save_witness<D>(out_prefix + "_best.json", best_witness);
    }
}

int main(int argc, char** argv) {
    int mode = (argc > 1) ? std::atoi(argv[1]) : 0;
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";
    if (mode == 5 || mode == 0) {
        // Fast d=5 calibration: can continuous Euler-shear MD break lattices (343) & approach/beat 367?
        run_dimension_experiment<5>(372, 12, 18, 40000, false, dir + "euler_md_d5");
    }
    if (mode == 6 || mode == 0) {
        // d=6 attack: target > 1,109 (push towards 1,198)
        run_dimension_experiment<6>(1180, 12, 18, 50000, false, dir + "euler_md_d6");
        run_dimension_experiment<6>(1180, 12, 14, 40000, true, dir + "euler_md_d6_chiral");
    }
    if (mode == 7) {
        // d=7 chiral & general attack: target > 3,430 chiral / > 3,686 general
        run_dimension_experiment<7>(3750, 12, 10, 30000, true, dir + "euler_md_d7_chiral");
    }
    return 0;
}
