/*
 * Stage 26 Cycle 2 — Option 4A-Mutated (Blueprint O4-A):
 * Continuous-Torus M-Particle Spectral-Guided Flow on (R / 3.5 Z)^{M x d}.
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly via a
 *  zero-overlap continuous L_inf unit-cube packing of size M on (R/3.5Z)^d
 *  (d=5: M>=368, d=6: M>=1198) rounding zero-loss via floor(2x) mod 7
 *  (ContinuousTorusAndCatalytic.lean) to a non-baseR5 independent set in
 *  C_7^{box d}, escaping Stage 16 negative lobes (sigma_- == 0 identically)
 *  and Cycle 1's >=32% discrete local critical-nucleus barrier."
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <omp.h>
#include <random>
#include <vector>

static constexpr double L_TOR = 3.5;
static constexpr double HALF_TOR = 1.75;
static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double OMEGA = 2.0 * PI / L_TOR;

// Exact C_7 Lovasz parameters
static const double COS_PI7 = std::cos(PI / 7.0);
static const double A1_LOV = 1.0 / (2.0 * COS_PI7);
static const double Z1_LOV = 1.0 + 2.0 * A1_LOV;
static const double THETA_C7 = 7.0 / Z1_LOV;
static const double PHI1 = (1.0 + 2.0 * A1_LOV * std::cos(2.0 * PI / 7.0)) / Z1_LOV;
static const double PHI2 = (1.0 + 2.0 * A1_LOV * std::cos(4.0 * PI / 7.0)) / Z1_LOV;

static inline double wrap_torus(double x) {
    x = std::fmod(x, L_TOR);
    if (x < 0.0) x += L_TOR;
    return x;
}

// Signed shortest displacement x_a - x_b in (-1.75, 1.75]
static inline double signed_diff(double a, double b) {
    double r = a - b;
    if (r > HALF_TOR) r -= L_TOR;
    else if (r <= -HALF_TOR) r += L_TOR;
    return r;
}

struct Mode {
    int8_t k[8];
    double w;
    int wt;
};

static std::vector<Mode> build_active_lowwt_modes(int d, int max_wt) {
    std::vector<Mode> modes;
    // Enumerate xi in {-2,-1,0,1,2}^d with 1 <= wt <= max_wt, keeping one per +- pair
    std::vector<int> cur(d, 0);
    auto dfs = [&](auto&& self, int pos, int wt, bool seen_nonzero) -> void {
        if (pos == d) {
            if (wt >= 1 && wt <= max_wt) {
                Mode m{};
                double w = 1.0;
                for (int j = 0; j < d; ++j) {
                    m.k[j] = (int8_t)cur[j];
                    int a = std::abs(cur[j]);
                    if (a == 1) w *= PHI1;
                    else if (a == 2) w *= PHI2;
                }
                m.w = 2.0 * w; // pair +-xi
                m.wt = wt;
                modes.push_back(m);
            }
            return;
        }
        // value 0
        cur[pos] = 0;
        self(self, pos + 1, wt, seen_nonzero);
        if (wt < max_wt) {
            int vals[4] = {1, 2, -1, -2};
            int nv = seen_nonzero ? 4 : 2; // first nonzero coord must be positive (+1, +2)
            for (int t = 0; t < nv; ++t) {
                cur[pos] = vals[t];
                self(self, pos + 1, wt + 1, true);
            }
        }
    };
    dfs(dfs, 0, 0, false);
    return modes;
}

struct EvalResult {
    double r_min_cont;       // minimum pairwise L_inf distance on (R/3.5Z)^d
    int cont_conflicts;      // # pairs with L_inf < 1.0
    int best_disc_conflicts; // best discrete conflict count across torus shifts
    int best_peel_indep;     // largest verified discrete independent set by peeling + greedy add
    int best_polished;       // after fast 1-2 local swap polish
    double E_active_norm;    // normalized active-cone spectral energy (0 = perfect Lovasz)
    double frac_n3[9];       // discrete Fourier energy fraction by n_3 = #{j : xi_j in +-3}
};

// Exact discrete check & greedy peel + 1-2 swap polish
static EvalResult evaluate_cloud(int d, int M, const std::vector<double>& X, uint64_t seed) {
    EvalResult res{};
    res.r_min_cont = HALF_TOR;
    res.cont_conflicts = 0;

    // 1. Exact continuous pairwise L_inf separation + active-cone energy
    double sum_KA = 0.0;
    for (int a = 0; a < M; ++a) {
        const double* xa = &X[a * d];
        for (int b = a + 1; b < M; ++b) {
            const double* xb = &X[b * d];
            double linf = 0.0;
            double prod_K = 1.0;
            for (int j = 0; j < d; ++j) {
                double r = signed_diff(xa[j], xb[j]);
                double ar = std::abs(r);
                if (ar > linf) linf = ar;
                double c1 = std::cos(OMEGA * r);
                double c2 = 2.0 * c1 * c1 - 1.0;
                prod_K *= (1.0 + 2.0 * PHI1 * c1 + 2.0 * PHI2 * c2);
            }
            if (linf < res.r_min_cont) res.r_min_cont = linf;
            if (linf < 1.0 - 1e-12) res.cont_conflicts++;
            sum_KA += 2.0 * prod_K;
        }
    }
    double diag_K = std::pow(THETA_C7, d) * M;
    double total_KA = diag_K + sum_KA; // = sum_{xi in A_d} phi_7(xi) |S(xi)|^2
    // Normalized active residual: (sum_{xi in A_d \ {0}} phi_7 |S|^2) / (M * (theta^d - M))
    double denom = M * (std::pow(THETA_C7, d) - (double)M);
    res.E_active_norm = (denom > 0.0) ? (total_KA - (double)M * M) / denom : 0.0;

    // 2. Round across 32 shifts t in [0, 0.5)^d (first shift = 0)
    std::mt19937_64 rng(seed ^ 0x9e3779b97f4a7c15ULL);
    std::uniform_real_distribution<double> u05(0.0, 0.5);

    res.best_disc_conflicts = M * M;
    res.best_peel_indep = 0;
    res.best_polished = 0;

    int N7 = 1;
    for (int j = 0; j < d; ++j) N7 *= 7;

    std::vector<int> best_indep_verts;
    std::vector<int> coords(M * d);
    std::vector<int> vid(M);

    const int N_SHIFTS = 32;
    for (int sh = 0; sh < N_SHIFTS; ++sh) {
        double shift[8];
        for (int j = 0; j < d; ++j) shift[j] = (sh == 0) ? 0.0 : u05(rng);

        for (int a = 0; a < M; ++a) {
            int id = 0;
            for (int j = 0; j < d; ++j) {
                double y = wrap_torus(X[a * d + j] + shift[j]);
                int c = (int)std::floor(2.0 * y) % 7;
                if (c < 0) c += 7;
                coords[a * d + j] = c;
                id = id * 7 + c;
            }
            vid[a] = id;
        }

        // Build adjacency among the M rounded points (deduplicating identical vertices as conflicts)
        std::vector<std::vector<int>> adj(M);
        int edges = 0;
        for (int a = 0; a < M; ++a) {
            const int* ca = &coords[a * d];
            for (int b = a + 1; b < M; ++b) {
                const int* cb = &coords[b * d];
                bool conf = true;
                for (int j = 0; j < d; ++j) {
                    int df = std::abs(ca[j] - cb[j]);
                    if (df > 3) df = 7 - df;
                    if (df >= 2) { conf = false; break; }
                }
                if (conf) {
                    adj[a].push_back(b);
                    adj[b].push_back(a);
                    edges++;
                }
            }
        }
        if (edges < res.best_disc_conflicts) res.best_disc_conflicts = edges;

        // Exact min-degree / max-degree peeling to obtain certified discrete independent set
        std::vector<int> deg(M);
        std::vector<uint8_t> alive(M, 1);
        for (int a = 0; a < M; ++a) deg[a] = (int)adj[a].size();
        int rem = M;
        while (true) {
            int worst = -1, maxd = 0;
            for (int a = 0; a < M; ++a) {
                if (alive[a] && deg[a] > maxd) { maxd = deg[a]; worst = a; }
            }
            if (maxd == 0) break;
            alive[worst] = 0;
            rem--;
            for (int nb : adj[worst]) {
                if (alive[nb]) deg[nb]--;
            }
        }
        if (rem > res.best_peel_indep) {
            res.best_peel_indep = rem;
            best_indep_verts.clear();
            for (int a = 0; a < M; ++a) if (alive[a]) best_indep_verts.push_back(vid[a]);
        }
        if (edges == 0) break; // Perfect!
    }

    // 3. Fast greedy completion + 1-for-2 local swap on best_indep_verts (for d <= 6)
    if (d <= 6) {
        std::vector<int> pow7(d, 1);
        for (int j = d - 2; j >= 0; --j) pow7[j] = pow7[j + 1] * 7;

        // Precompute neighbor offsets in {-1, 0, 1}^d
        int n3d = 1;
        for (int j = 0; j < d; ++j) n3d *= 3;
        std::vector<std::array<int8_t, 8>> offs(n3d);
        for (int m = 0; m < n3d; ++m) {
            int t = m;
            for (int j = d - 1; j >= 0; --j) {
                offs[m][j] = (int8_t)((t % 3) - 1);
                t /= 3;
            }
        }

        auto get_nbs = [&](int v, std::vector<int>& out) {
            out.clear();
            int vc[8];
            int t = v;
            for (int j = d - 1; j >= 0; --j) { vc[j] = t % 7; t /= 7; }
            for (int m = 0; m < n3d; ++m) {
                int u = 0;
                for (int j = 0; j < d; ++j) {
                    int c = vc[j] + offs[m][j];
                    if (c < 0) c += 7; else if (c >= 7) c -= 7;
                    u = u * 7 + c;
                }
                if (u != v) out.push_back(u);
            }
        };

        std::vector<uint8_t> in_set(N7, 0);
        std::vector<uint16_t> cov(N7, 0);
        std::vector<int> nbs;
        nbs.reserve(n3d);

        auto add_v = [&](int v) {
            in_set[v] = 1;
            cov[v]++;
            get_nbs(v, nbs);
            for (int u : nbs) cov[u]++;
        };
        auto rem_v = [&](int v) {
            in_set[v] = 0;
            cov[v]--;
            get_nbs(v, nbs);
            for (int u : nbs) cov[u]--;
        };

        int sz = 0;
        for (int v : best_indep_verts) {
            if (!in_set[v] && cov[v] == 0) { add_v(v); sz++; }
        }
        // Greedy completion of free vertices
        for (int v = 0; v < N7; ++v) {
            if (cov[v] == 0) { add_v(v); sz++; }
        }
        // Fast 1-for-2 swap passes (up to 6 passes)
        std::vector<int> cur_list;
        std::vector<int> freed;
        for (int pass = 0; pass < 6; ++pass) {
            cur_list.clear();
            for (int v = 0; v < N7; ++v) if (in_set[v]) cur_list.push_back(v);
            bool improved = false;
            for (int v : cur_list) {
                if (!in_set[v]) continue;
                get_nbs(v, nbs);
                freed.clear();
                for (int u : nbs) if (cov[u] == 1) freed.push_back(u);
                if (freed.size() < 2) continue;
                // Find a non-adjacent pair in freed
                int a_best = -1, b_best = -1;
                for (size_t i = 0; i < freed.size() && a_best < 0; ++i) {
                    int ca[8], ta = freed[i];
                    for (int j = d - 1; j >= 0; --j) { ca[j] = ta % 7; ta /= 7; }
                    for (size_t k = i + 1; k < freed.size(); ++k) {
                        int tb = freed[k];
                        bool adj_ab = true;
                        for (int j = d - 1; j >= 0; --j) {
                            int df = std::abs(ca[j] - (tb % 7));
                            tb /= 7;
                            if (df > 3) df = 7 - df;
                            if (df >= 2) { adj_ab = false; break; }
                        }
                        if (!adj_ab) { a_best = freed[i]; b_best = freed[k]; break; }
                    }
                }
                if (a_best >= 0) {
                    rem_v(v);
                    add_v(a_best);
                    add_v(b_best);
                    sz++;
                    improved = true;
                }
            }
            if (!improved) break;
        }
        res.best_polished = sz;

        // Verify independence strictly
        int v_check = 0;
        for (int v = 0; v < N7; ++v) {
            if (in_set[v]) {
                v_check++;
                if (cov[v] != 1) {
                    std::fprintf(stderr, "FATAL: verification failed!\n");
                    std::exit(1);
                }
            }
        }
        if (v_check != sz) {
            std::fprintf(stderr, "FATAL: size mismatch!\n");
            std::exit(1);
        }

        // Compute exact discrete DFT n_3 shell energy distribution on the polished set
        if (d <= 5) {
            std::vector<double> re(N7, 0.0), im(N7, 0.0);
            for (int v = 0; v < N7; ++v) if (in_set[v]) re[v] = 1.0;
            // Radix-7 1D DFT along each axis
            double c7[7][7], s7[7][7];
            for (int k = 0; k < 7; ++k) {
                for (int x = 0; x < 7; ++x) {
                    double ang = -2.0 * PI * (k * x % 7) / 7.0;
                    c7[k][x] = std::cos(ang);
                    s7[k][x] = std::sin(ang);
                }
            }
            std::vector<double> tre(N7), tim(N7);
            int stride = 1;
            for (int ax = d - 1; ax >= 0; --ax) {
                int block = stride * 7;
                for (int base = 0; base < N7; base += block) {
                    for (int off = 0; off < stride; ++off) {
                        double r0[7], i0[7];
                        for (int x = 0; x < 7; ++x) {
                            r0[x] = re[base + x * stride + off];
                            i0[x] = im[base + x * stride + off];
                        }
                        for (int k = 0; k < 7; ++k) {
                            double sr = 0.0, si = 0.0;
                            for (int x = 0; x < 7; ++x) {
                                sr += r0[x] * c7[k][x] - i0[x] * s7[k][x];
                                si += r0[x] * s7[k][x] + i0[x] * c7[k][x];
                            }
                            tre[base + k * stride + off] = sr;
                            tim[base + k * stride + off] = si;
                        }
                    }
                }
                re.swap(tre);
                im.swap(tim);
                stride = block;
            }
            double tot_nz = 0.0;
            double sh_e[9] = {};
            for (int idx = 1; idx < N7; ++idx) {
                int t = idx, n3 = 0;
                for (int j = 0; j < d; ++j) {
                    int c = t % 7; t /= 7;
                    if (c == 3 || c == 4) n3++;
                }
                double p = re[idx] * re[idx] + im[idx] * im[idx];
                sh_e[n3] += p;
                tot_nz += p;
            }
            for (int k = 0; k <= d; ++k) res.frac_n3[k] = (tot_nz > 0.0) ? sh_e[k] / tot_nz : 0.0;
        }
    } else {
        res.best_polished = res.best_peel_indep;
    }

    return res;
}

enum FlowMode {
    MODE_PURE_HARM = 0,       // Pure harmonic-mean L_inf cube flow + radius inflation
    MODE_FULL_LOVASZ = 1,     // Exact full-5^d active-cone Lovasz spectral annealing + cube flow
    MODE_LOWWT_LOVASZ = 2,    // Blueprint O4-A: wt<=3 active-cone modes + prod/harm cube flow
    MODE_PROD_SPECTRAL = 3    // Product tent V_prod (p=2) + full Lovasz spectral annealing
};

static const char* mode_name(FlowMode m) {
    switch (m) {
        case MODE_PURE_HARM: return "PureCube_Harmonic_FIRE";
        case MODE_FULL_LOVASZ: return "FullLovasz_Spectral_FIRE";
        case MODE_LOWWT_LOVASZ: return "LowWt3_Spectral_FIRE";
        case MODE_PROD_SPECTRAL: return "ProdTent_Spectral_FIRE";
    }
    return "?";
}

// Compute energy & gradient into G (zeroed inside)
static double compute_energy_grad(
    int d, int M, const std::vector<double>& X, std::vector<double>& G,
    double R_cube, double lam_spec, FlowMode mode,
    const std::vector<Mode>& lowwt_modes, int& n_overlaps
) {
    std::fill(G.begin(), G.end(), 0.0);
    double E_cube = 0.0;
    double E_spec = 0.0;
    n_overlaps = 0;

    const bool use_prod = (mode == MODE_PROD_SPECTRAL);
    const bool use_full_lov = (mode == MODE_FULL_LOVASZ || mode == MODE_PROD_SPECTRAL) && (lam_spec > 1e-12);
    const double inv_M2 = 1.0 / ((double)M * M);

    // Pairwise loop: exact cube overlap + optional full-5^d active-cone kernel
    for (int a = 0; a < M; ++a) {
        const double* xa = &X[a * d];
        double* ga = &G[a * d];
        for (int b = a + 1; b < M; ++b) {
            const double* xb = &X[b * d];
            double* gb = &G[b * d];

            double r[8], ar[8];
            double max_ar = 0.0;
            for (int j = 0; j < d; ++j) {
                double rj = signed_diff(xa[j], xb[j]);
                r[j] = rj;
                double aj = std::abs(rj);
                ar[j] = aj;
                if (aj > max_ar) max_ar = aj;
            }

            // 1. Exact L_inf cube overlap (active iff max_j |r_j| < R_cube)
            if (max_ar < R_cube) {
                n_overlaps++;
                if (!use_prod) {
                    // C^1 Harmonic-mean cube overlap: V = 0.5 * (sum u_j^{-4})^{-1/2}, u_j = R_cube - |r_j|
                    double u[8], uinv4[8], uinv5[8];
                    double S4 = 0.0;
                    for (int j = 0; j < d; ++j) {
                        double uj = R_cube - ar[j];
                        if (uj < 1e-9) uj = 1e-9;
                        u[j] = uj;
                        double inv = 1.0 / uj;
                        double inv2 = inv * inv;
                        double inv4 = inv2 * inv2;
                        uinv4[j] = inv4;
                        uinv5[j] = inv4 * inv;
                        S4 += inv4;
                    }
                    double inv_sqrt_S4 = 1.0 / std::sqrt(S4); // = h(u)^2
                    double h6 = inv_sqrt_S4 * inv_sqrt_S4 * inv_sqrt_S4; // = h(u)^6 = S4^{-3/2}
                    E_cube += 0.5 * inv_sqrt_S4;
                    // dV/du_j = h(u)^6 * u_j^{-5}; dV/dr_j = -sgn(r_j) * dV/du_j
                    for (int j = 0; j < d; ++j) {
                        double dv_du = h6 * uinv5[j];
                        double sgn = (r[j] >= 0.0) ? 1.0 : -1.0;
                        double fg = -sgn * dv_du; // gradient wrt x_a[j]
                        ga[j] += fg;
                        gb[j] -= fg;
                    }
                } else {
                    // Product tent V_prod = 0.5 * prod_j ((R_cube - |r_j|)/R_cube)^2 * (1/R_cube scale)
                    double u[8], pref[8], suff[8];
                    double invR = 1.0 / R_cube;
                    for (int j = 0; j < d; ++j) {
                        double uj = (R_cube - ar[j]) * invR;
                        u[j] = uj;
                    }
                    pref[0] = 1.0;
                    for (int j = 1; j < d; ++j) pref[j] = pref[j - 1] * u[j - 1] * u[j - 1];
                    suff[d - 1] = 1.0;
                    for (int j = d - 2; j >= 0; --j) suff[j] = suff[j + 1] * u[j + 1] * u[j + 1];
                    double Vp = 0.5 * pref[d - 1] * u[d - 1] * u[d - 1];
                    // Rescale by 4^{d-2} so force stays O(1)
                    double sc = std::pow(2.5, d - 2);
                    E_cube += sc * Vp;
                    for (int j = 0; j < d; ++j) {
                        double dV_du = sc * u[j] * pref[j] * suff[j];
                        double sgn = (r[j] >= 0.0) ? 1.0 : -1.0;
                        double fg = -sgn * dV_du * invR;
                        ga[j] += fg;
                        gb[j] -= fg;
                    }
                }
            }

            // 2. Exact Full-5^d Active-Cone Lovasz Potential: lam * (2/M^2) * prod_j K_A(r_j)
            if (use_full_lov) {
                double K[8], dK[8], pref[8], suff[8];
                for (int j = 0; j < d; ++j) {
                    double ang = OMEGA * r[j];
                    double c1 = std::cos(ang), s1 = std::sin(ang);
                    double c2 = 2.0 * c1 * c1 - 1.0;
                    double s2 = 2.0 * s1 * c1;
                    K[j] = 1.0 + 2.0 * PHI1 * c1 + 2.0 * PHI2 * c2;
                    dK[j] = -2.0 * PHI1 * OMEGA * s1 - 4.0 * PHI2 * OMEGA * s2;
                }
                pref[0] = 1.0;
                for (int j = 1; j < d; ++j) pref[j] = pref[j - 1] * K[j - 1];
                suff[d - 1] = 1.0;
                for (int j = d - 2; j >= 0; --j) suff[j] = suff[j + 1] * K[j + 1];
                double P = pref[d - 1] * K[d - 1];
                double coeff = 2.0 * lam_spec * inv_M2;
                E_spec += coeff * P;
                for (int j = 0; j < d; ++j) {
                    double fg = coeff * dK[j] * pref[j] * suff[j];
                    ga[j] += fg;
                    gb[j] -= fg;
                }
            }
        }
    }

    // 3. Blueprint O4-A Low-weight (wt <= 3) Active-Cone Modes
    if (mode == MODE_LOWWT_LOVASZ && lam_spec > 1e-12) {
        const double scale = lam_spec * inv_M2;
        for (const auto& m : lowwt_modes) {
            double Sr = 0.0, Si = 0.0;
            // Compute S(xi) = sum_a exp(i omega <xi, x_a>)
            for (int a = 0; a < M; ++a) {
                const double* xa = &X[a * d];
                double dot = 0.0;
                for (int j = 0; j < d; ++j) if (m.k[j]) dot += m.k[j] * xa[j];
                double ang = OMEGA * dot;
                Sr += std::cos(ang);
                Si += std::sin(ang);
            }
            E_spec += scale * m.w * (Sr * Sr + Si * Si);
            double c_pref = 2.0 * scale * m.w * OMEGA;
            for (int a = 0; a < M; ++a) {
                const double* xa = &X[a * d];
                double dot = 0.0;
                for (int j = 0; j < d; ++j) if (m.k[j]) dot += m.k[j] * xa[j];
                double ang = OMEGA * dot;
                double ca = std::cos(ang), sa = std::sin(ang);
                // d(|S|^2)/d(ang_a) = 2 * (-Sr * sin(ang_a) + Si * cos(ang_a))
                double d_ang = c_pref * (-Sr * sa + Si * ca);
                double* ga = &G[a * d];
                for (int j = 0; j < d; ++j) if (m.k[j]) ga[j] += d_ang * m.k[j];
            }
        }
    }

    return E_cube + E_spec;
}

struct TrialOutcome {
    EvalResult ev;
    double best_R_min;
    int min_ov_seen;
    int solved_iter;
};

static TrialOutcome run_single_trial(
    int d, int M, FlowMode mode, const std::vector<Mode>& lowwt_modes,
    int n_steps, uint64_t seed
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u_tor(0.0, L_TOR);
    std::normal_distribution<double> n01(0.0, 1.0);

    std::vector<double> X(M * d), V(M * d, 0.0), G(M * d, 0.0);
    for (int i = 0; i < M * d; ++i) X[i] = u_tor(rng);

    // FIRE parameters (Bitzek et al. 2006)
    double dt = 0.04;
    const double dt_max = 0.16;
    const double dt_min = 0.002;
    double alpha = 0.15;
    int n_pos = 0;

    int min_ov_seen = M * M;
    int solved_iter = -1;
    std::vector<double> X_best = X;

    // 3-Stage Spectral-Guided Compression Schedule:
    // Stage 1 (0 .. 25%): Spectral pre-crystallization (R ramps 0.72 -> 0.96, lam strong)
    // Stage 2 (25 .. 65%): Inflation to exact unit cube (R = 1.005, lam annealed -> 0)
    // Stage 3 (65 .. 100%): Exact unit-cube relaxation (R = 1.002, lam = 0) with 2 gentle thermal basin kicks
    int s1 = n_steps / 4;
    int s2 = (n_steps * 65) / 100;
    int kick1 = (n_steps * 72) / 100;
    int kick2 = (n_steps * 86) / 100;

    double lam_base = (mode == MODE_PURE_HARM) ? 0.0 :
                      (mode == MODE_LOWWT_LOVASZ ? 8.0 * M : 12.0 * M);

    int ov = 0;
    for (int it = 0; it < n_steps; ++it) {
        double R_cur = 1.002;
        double lam_cur = 0.0;
        if (it < s1) {
            double frac = (double)it / std::max(1, s1);
            R_cur = 0.72 + 0.24 * frac;
            lam_cur = lam_base;
        } else if (it < s2) {
            double frac = (double)(it - s1) / std::max(1, s2 - s1);
            R_cur = 0.96 + 0.045 * frac;
            lam_cur = lam_base * (1.0 - frac) * (1.0 - frac);
        } else {
            R_cur = 1.001;
            lam_cur = 0.0;
        }

        // Gentle thermal kick if still stuck in overlaps during Stage 3
        if ((it == kick1 || it == kick2) && min_ov_seen > 0) {
            double amp = (it == kick1) ? 0.12 : 0.07;
            for (int i = 0; i < M * d; ++i) {
                X[i] = wrap_torus(X[i] + amp * n01(rng));
                V[i] = 0.0;
            }
            dt = 0.03;
            alpha = 0.15;
            n_pos = 0;
        }

        compute_energy_grad(d, M, X, G, R_cur, lam_cur, mode, lowwt_modes, ov);

        if (R_cur >= 1.0 - 1e-9 && ov < min_ov_seen) {
            min_ov_seen = ov;
            X_best = X;
            if (ov == 0 && solved_iter < 0) {
                solved_iter = it;
                break;
            }
        }

        // FIRE velocity Verlet / semi-implicit Euler update (F = -G)
        double P = 0.0, v2 = 0.0, f2 = 0.0;
        for (int i = 0; i < M * d; ++i) {
            double f = -G[i];
            V[i] += dt * f;
            P += V[i] * f;
            v2 += V[i] * V[i];
            f2 += f * f;
        }
        if (f2 > 1e-24) {
            double ratio = std::sqrt(v2 / f2);
            for (int i = 0; i < M * d; ++i) {
                V[i] = (1.0 - alpha) * V[i] + alpha * (-G[i]) * ratio;
            }
        }
        if (P > 0.0) {
            n_pos++;
            if (n_pos > 5) {
                dt = std::min(dt * 1.1, dt_max);
                alpha *= 0.99;
            }
        } else {
            n_pos = 0;
            dt = std::max(dt * 0.5, dt_min);
            alpha = 0.15;
            std::fill(V.begin(), V.end(), 0.0);
        }

        // Step cap per particle so no particle teleports across torus
        double max_step = 0.20;
        for (int i = 0; i < M * d; ++i) {
            double dx = dt * V[i];
            if (dx > max_step) dx = max_step;
            else if (dx < -max_step) dx = -max_step;
            X[i] = wrap_torus(X[i] + dx);
        }
    }

    // Final exact evaluation on X_best
    EvalResult ev = evaluate_cloud(d, M, X_best, seed + 12345ULL);
    return TrialOutcome{ev, ev.r_min_cont, min_ov_seen, solved_iter};
}

static void run_suite(int d, int M, int n_trials, int n_steps) {
    double target_pow = std::pow(3.258840066218353, d);
    std::printf("\n=== d=%d, M=%d (rate=%.5f, 3.25884^d=%.2f, theta^d=%.2f, trials=%d x %d iters) ===\n",
                d, M, std::pow((double)M, 1.0 / d), target_pow, std::pow(THETA_C7, d), n_trials, n_steps);
    std::fflush(stdout);

    auto lowwt_modes = build_active_lowwt_modes(d, (d <= 5 ? 3 : 2));
    std::printf("  [Low-wt active modes loaded: %zu conjugate pairs]\n", lowwt_modes.size());
    std::fflush(stdout);

    FlowMode modes[4] = {MODE_PURE_HARM, MODE_FULL_LOVASZ, MODE_LOWWT_LOVASZ, MODE_PROD_SPECTRAL};
    for (int mi = 0; mi < 4; ++mi) {
        FlowMode mode = modes[mi];
        std::vector<TrialOutcome> outs(n_trials);

        #pragma omp parallel for schedule(dynamic)
        for (int tr = 0; tr < n_trials; ++tr) {
            uint64_t seed = 20261210ULL + 100000ULL * d + 10000ULL * mi + 137ULL * tr;
            outs[tr] = run_single_trial(d, M, mode, lowwt_modes, n_steps, seed);
        }

        int n_solved = 0;
        int min_cont_ov = M * M;
        int min_disc_ov = M * M;
        int best_peel = 0;
        int best_pol = 0;
        double best_rmin = 0.0;
        double best_eact = 1e9;
        int best_idx = 0;

        for (int tr = 0; tr < n_trials; ++tr) {
            const auto& o = outs[tr];
            if (o.ev.cont_conflicts == 0) n_solved++;
            if (o.ev.cont_conflicts < min_cont_ov) min_cont_ov = o.ev.cont_conflicts;
            if (o.ev.best_disc_conflicts < min_disc_ov) min_disc_ov = o.ev.best_disc_conflicts;
            if (o.ev.best_peel_indep > best_peel) best_peel = o.ev.best_peel_indep;
            if (o.ev.best_polished > best_pol) { best_pol = o.ev.best_polished; best_idx = tr; }
            if (o.ev.r_min_cont > best_rmin) best_rmin = o.ev.r_min_cont;
            if (o.ev.E_active_norm < best_eact) best_eact = o.ev.E_active_norm;
        }

        std::printf("  %-24s | solved=%2d/%2d | min_cont_ov=%4d (r_min=%.4f) | min_disc_ov=%4d | peel=%4d | pol=%4d (%.5f) | min_Eact=%.4f",
                    mode_name(mode), n_solved, n_trials, min_cont_ov, best_rmin, min_disc_ov,
                    best_peel, best_pol, std::pow((double)best_pol, 1.0 / d), best_eact);
        if (d <= 5) {
            const auto& fn3 = outs[best_idx].ev.frac_n3;
            std::printf(" | n3[0,1,2,d]=[%.2f,%.2f,%.2f,%.2f]", fn3[0], fn3[1], fn3[2], fn3[d]);
        }
        std::printf("\n");
        std::fflush(stdout);
    }
}

int main() {
    std::printf("=== Stage 26 Cycle 2 — Option 4A-Mutated: Continuous-Torus M-Particle Spectral-Guided Flow ===\n");
    std::printf("Exact C_7 Lovasz constants: theta=%.9f, phi1=%.6f, phi2=%.6f, OMP threads=%d\n",
                THETA_C7, PHI1, PHI2, omp_get_max_threads());
    std::fflush(stdout);

    // 1. Calibration Gates: d=3 (M=33) and d=4 (M=108)
    run_suite(3, 33, 12, 2000);
    run_suite(4, 108, 12, 2800);

    // 2. Minute-5 Break-Gate: d=5 (M=368, rate=3.2596 > 3.25884!)
    run_suite(5, 368, 12, 2200);

    // 3. Minute-5 Break-Gate: d=6 (M=1198, rate=3.2589 > 3.25884!)
    run_suite(6, 1198, 6, 800);

    return 0;
}
