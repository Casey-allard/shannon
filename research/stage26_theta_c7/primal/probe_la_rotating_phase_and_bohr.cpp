/*
 * Stage 26 Cycle 1 — Frontier L-A Probe:
 *   Part 1: Corner-Critical Over-Packed Torus Lattices + Chiral Rotating-Wave
 *           Nonlinear Phase Modulation on (R/3.5Z)^d (d = 5, 6, 7).
 *   Part 2: Half-Cube-Free Over-Packed Superlattices + Non-Convex Multi-Lobe
 *           Spectral Bohr Windows (breaking Stage 25's 4-clique & 2^m Brunn-Minkowski).
 *
 * Asymptotic Litmus Test:
 *   If this succeeds, it moves the certified asymptotic corridor
 *   3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward by producing either
 *   (a) a nonlinear phase-modulated torus packing x(k) = k*alpha + Psi(k) mod 3.5
 *       whose chiral rotating-wave L_inf expansion pushes 100% of conflict vectors
 *       outside (-1,1)^d at M > 3.25884^d (with efficiency cos(pi/d) -> 1 as d -> inf),
 *   or (b) a half-cube-free superlattice with non-convex multi-lobe Bohr window > 3.25884^d.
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
static constexpr double PI = 3.14159265358979323846;

inline double torus_dist35(double a, double b) {
    double d = std::fabs(a - b);
    if (d >= 3.5) d -= 3.5 * std::floor(d / 3.5);
    return (d > 1.75) ? (3.5 - d) : d;
}

inline double wrap35(double x) {
    x = std::fmod(x, 3.5);
    if (x < 0.0) x += 3.5;
    return x;
}

// Signed shortest displacement on R / 3.5Z in [-1.75, 1.75]
inline double signed_disp35(int k, int gj, int M) {
    int64_t r = (int64_t)k * gj % M;
    if (r < 0) r += M;
    if (2 * r > M) r -= M;
    return (3.5 * (double)r) / (double)M;
}

struct LatticeStats {
    int M;
    int d;
    std::vector<int> g;
    int n_conflicts;        // |B_1^+| (half of degree)
    int n_halfcube;         // |B_{1/2}^+| (vectors with L_inf < 0.5)
    double r_min;           // min L_inf norm over k != 0
    double min_s2_conflict; // min 2nd-largest coord among conflict vectors
    double min_s3_conflict; // min 3rd-largest coord among conflict vectors
    std::vector<int> B_pos;
};

LatticeStats eval_lattice(int d, int M, const std::vector<int>& g) {
    LatticeStats st;
    st.M = M;
    st.d = d;
    st.g = g;
    st.n_conflicts = 0;
    st.n_halfcube = 0;
    st.r_min = 1.75;
    st.min_s2_conflict = 1.75;
    st.min_s3_conflict = 1.75;
    int half = M / 2;
    int thresh1 = 2 * M; // 7 * r < 2 * M <=> 3.5 * r / M < 1.0
    int thresh_half = M; // 7 * r < M <=> 3.5 * r / M < 0.5

    double coords[10];
    for (int k = 1; k <= half; ++k) {
        int max7r = 0;
        for (int j = 0; j < d; ++j) {
            int r = (int)(((int64_t)k * g[j]) % M);
            if (r > M - r) r = M - r;
            int val = 7 * r;
            if (val > max7r) max7r = val;
        }
        double linf = (double)max7r / (2.0 * M);
        if (linf < st.r_min) st.r_min = linf;
        if (max7r < thresh1) {
            st.n_conflicts++;
            if (max7r < thresh_half) st.n_halfcube++;
            if ((int)st.B_pos.size() < 2000) st.B_pos.push_back(k);
            // Compute 2nd and 3rd largest |coord|
            for (int j = 0; j < d; ++j) {
                int r = (int)(((int64_t)k * g[j]) % M);
                if (r > M - r) r = M - r;
                coords[j] = (3.5 * r) / (double)M;
            }
            std::sort(coords, coords + d, std::greater<double>());
            if (coords[1] < st.min_s2_conflict) st.min_s2_conflict = coords[1];
            if (d >= 3 && coords[2] < st.min_s3_conflict) st.min_s3_conflict = coords[2];
        }
    }
    return st;
}

// Fast exact evaluation of a phase-modulated point cloud x[k][j] in [0, 3.5)^d
// Returns exact conflict edge count and greedy-peeled MIS size (and verifies C_7^d rounding!).
struct CloudResult {
    int M;
    int raw_edges;
    int peeled_size;
    int verified_c7_size;
    double min_dist;
};

CloudResult verify_and_peel_cloud(int d, int M, const std::vector<double>& pts) {
    // Use spatial hashing / coordinate sorting on coord 0 to find all pairs with |x0 - y0| < 1
    std::vector<int> order(M);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        return pts[a * d] < pts[b * d];
    });

    std::vector<std::vector<int>> adj(M);
    int raw_edges = 0;
    double min_dist = 1.75;

    // Duplicate wrap-around via circular sweep
    for (int idx = 0; idx < M; ++idx) {
        int u = order[idx];
        double u0 = pts[u * d];
        for (int off = 1; off < M; ++off) {
            int jdx = idx + off;
            double v0;
            int v;
            if (jdx < M) {
                v = order[jdx];
                v0 = pts[v * d];
                if (v0 - u0 >= 1.0) break;
            } else {
                v = order[jdx - M];
                v0 = pts[v * d] + 3.5;
                if (v0 - u0 >= 1.0) break;
            }
            if (u >= v) {
                // Only add each pair once; wait: circular wrap could miss u < v if u0 > 2.5 and v0 < 1.0!
                // Handle carefully: process EVERY pair with (v0 - u0) in [0, 1.0) (with tiebreak u < v when equal).
                if (v0 - u0 == 0.0 && u > v) continue;
                // Wait: if v0 - u0 > 0, then in the reverse direction u0 - v0 < 0 so (u0 + 3.5 - v0) > 2.5 >= 1.0!
                // Therefore EVERY unordered pair with dist_0 < 1 appears EXACTLY ONCE in forward sweep of length < 1.0!
            }
            // Check remaining coordinates
            double maxd = v0 - u0;
            bool conflict = true;
            for (int c = 1; c < d; ++c) {
                double dc = torus_dist35(pts[u * d + c], pts[v * d + c]);
                if (dc >= 1.0) {
                    conflict = false;
                    break;
                }
                if (dc > maxd) maxd = dc;
            }
            if (conflict) {
                if (maxd < min_dist) min_dist = maxd;
                adj[u].push_back(v);
                adj[v].push_back(u);
                raw_edges++;
            }
        }
    }

    // Min-degree peeling for independent set (exact greedy peeling)
    std::vector<int> deg(M);
    for (int i = 0; i < M; ++i) deg[i] = (int)adj[i].size();
    std::vector<uint8_t> alive(M, 1);
    std::vector<int> indep;
    indep.reserve(M);

    // Bucket-based min-degree peeling
    int max_deg = 0;
    for (int i = 0; i < M; ++i) if (deg[i] > max_deg) max_deg = deg[i];
    std::vector<std::vector<int>> buckets(max_deg + 1);
    for (int i = 0; i < M; ++i) buckets[deg[i]].push_back(i);

    int cur_d = 0;
    int remaining = M;
    while (remaining > 0) {
        while (cur_d <= max_deg && buckets[cur_d].empty()) cur_d++;
        if (cur_d > max_deg) break;
        int u = buckets[cur_d].back();
        buckets[cur_d].pop_back();
        if (!alive[u] || deg[u] != cur_d) continue;
        // Accept u into independent set
        indep.push_back(u);
        alive[u] = 0;
        remaining--;
        for (int v : adj[u]) {
            if (alive[v]) {
                alive[v] = 0;
                remaining--;
                for (int w : adj[v]) {
                    if (alive[w]) {
                        deg[w]--;
                        buckets[deg[w]].push_back(w);
                        if (deg[w] < cur_d) cur_d = deg[w];
                    }
                }
            }
        }
    }

    // Exact C_7^d rounding check via floor(2 * x) mod 7 (ContinuousTorusAndCatalytic.lean)
    int n_ind = (int)indep.size();
    std::vector<uint8_t> c7_pts(n_ind * d);
    for (int i = 0; i < n_ind; ++i) {
        int u = indep[i];
        for (int c = 0; c < d; ++c) {
            int z = (int)std::floor(2.0 * pts[u * d + c]) % 7;
            if (z < 0) z += 7;
            c7_pts[i * d + c] = (uint8_t)z;
        }
    }
    int c7_bad = 0;
    for (int i = 0; i < n_ind && c7_bad == 0; ++i) {
        for (int j = i + 1; j < n_ind; ++j) {
            bool adj7 = true;
            for (int c = 0; c < d; ++c) {
                int diff = (int)c7_pts[i * d + c] - (int)c7_pts[j * d + c];
                if (diff < 0) diff += 7;
                if (diff >= 2 && diff <= 5) {
                    adj7 = false;
                    break;
                }
            }
            if (adj7) {
                c7_bad++;
                break;
            }
        }
    }

    return {M, raw_edges, n_ind, (c7_bad == 0 ? n_ind : -1), min_dist};
}

// Optimize multi-harmonic nonlinear phase modulation on top of a base lattice (M, g)
// x_j(k) = 3.5*g_j*k/M + sum_{r=1}^R [a_{j,r} cos(2pi w_r k/M) + b_{j,r} sin(2pi w_r k/M)] mod 3.5
// Uses soft hinge loss sum_{pairs < 1} (1 - L_inf)^2 + SA/Nelder-like coordinate search!
CloudResult optimize_phase_warp(int d, int M, const std::vector<int>& g,
                                const std::vector<int>& B_pos, int seed) {
    // Also include near-conflict shifts (L_inf < 1.35) so warp doesn't push near-misses into conflicts!
    std::vector<int> near_shifts;
    int half = M / 2;
    for (int k = 1; k <= half; ++k) {
        double maxd = 0.0;
        for (int j = 0; j < d; ++j) {
            double dc = std::fabs(signed_disp35(k, g[j], M));
            if (dc > maxd) maxd = dc;
        }
        if (maxd < 1.32) near_shifts.push_back(k);
    }

    // Try BOTH:
    // (A) Single-frequency & 2-frequency rotating waves with chosen w_r
    // (B) Direct periodic Q-coset shift (Q = 2, 3, 4, 5, 6, 7) if M % Q == 0!
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> gauss(0.0, 1.0);

    // Start from flat lattice baseline
    std::vector<double> base_pts(M * d);
    for (int k = 0; k < M; ++k) {
        for (int j = 0; j < d; ++j) {
            base_pts[k * d + j] = wrap35(3.5 * (double)(((int64_t)k * g[j]) % M) / (double)M);
        }
    }

    // Precompute signed displacements for near_shifts
    int n_near = (int)near_shifts.size();
    std::vector<double> disp(n_near * d);
    for (int s = 0; s < n_near; ++s) {
        for (int j = 0; j < d; ++j) {
            disp[s * d + j] = signed_disp35(near_shifts[s], g[j], M);
        }
    }

    // Mode 1: Rotating multi-harmonic Fourier phase warp (R = 3 harmonics)
    const int R = 3;
    std::vector<int> best_w(R, 1);
    std::vector<double> best_a(d * R, 0.0), best_b(d * R, 0.0);
    double best_loss = 1e18;
    int best_edge_cnt = M * n_near;

    // Choose promising frequencies w where sin(pi * w * b / M) is large for b in B_pos!
    std::vector<std::pair<double, int>> freq_scores;
    int max_w = std::min(half, 600);
    for (int w = 1; w <= max_w; ++w) {
        double sc = 0.0;
        for (int b : B_pos) {
            double s = std::fabs(std::sin(PI * (double)w * (double)b / (double)M));
            sc += s;
        }
        freq_scores.push_back({sc, w});
    }
    std::sort(freq_scores.begin(), freq_scores.end(), std::greater<>());

    // Fast evaluator for harmonics (w, a, b) on near_shifts
    std::vector<double> psi(M * d);
    auto eval_harm = [&](const std::vector<int>& ws,
                         const std::vector<double>& a,
                         const std::vector<double>& b,
                         int& out_edges) -> double {
        // Compute psi[k][j]
        for (int k = 0; k < M; ++k) {
            for (int j = 0; j < d; ++j) psi[k * d + j] = 0.0;
        }
        for (int r = 0; r < R; ++r) {
            double fac = 2.0 * PI * (double)ws[r] / (double)M;
            for (int k = 0; k < M; ++k) {
                double cs = std::cos(fac * k);
                double sn = std::sin(fac * k);
                for (int j = 0; j < d; ++j) {
                    psi[k * d + j] += a[j * R + r] * cs + b[j * R + r] * sn;
                }
            }
        }
        double loss = 0.0;
        int edges = 0;
        for (int s = 0; s < n_near; ++s) {
            int sh = near_shifts[s];
            for (int k = 0; k < M; ++k) {
                int k2 = k + sh;
                if (k2 >= M) k2 -= M;
                double maxd = 0.0;
                for (int j = 0; j < d; ++j) {
                    double val = disp[s * d + j] + (psi[k2 * d + j] - psi[k * d + j]);
                    double av = std::fabs(val);
                    if (av > 1.75) av = 3.5 - av;
                    if (av > maxd) maxd = av;
                }
                if (maxd < 1.0) {
                    edges++;
                    double gap = 1.0 - maxd;
                    loss += 1.0 + 25.0 * gap * gap;
                } else if (maxd < 1.015) {
                    double gap = 1.015 - maxd;
                    loss += 0.5 * gap * gap;
                }
            }
        }
        out_edges = edges;
        return loss;
    };

    // Try 8 restarts with top frequencies + chiral phase init + random walk
    for (int restart = 0; restart < 8; ++restart) {
        std::vector<int> ws(R);
        for (int r = 0; r < R; ++r) {
            int idx = (restart == 0) ? r : (int)(rng() % std::min((int)freq_scores.size(), 40));
            ws[r] = freq_scores[idx].second;
        }
        std::vector<double> a(d * R, 0.0), b(d * R, 0.0);
        // Chiral rotating-phase initialization on harmonic 0!
        double amp0 = 0.06 + 0.06 * u01(rng);
        for (int j = 0; j < d; ++j) {
            double phi = 2.0 * PI * j / (double)d + 0.3 * gauss(rng);
            a[j * R + 0] = amp0 * std::cos(phi);
            b[j * R + 0] = amp0 * std::sin(phi);
            for (int r = 1; r < R; ++r) {
                a[j * R + r] = 0.02 * gauss(rng);
                b[j * R + r] = 0.02 * gauss(rng);
            }
        }
        int cur_edges = 0;
        double cur_loss = eval_harm(ws, a, b, cur_edges);
        double step = 0.05;
        for (int iter = 0; iter < 140; ++iter) {
            if (iter == 50) step = 0.025;
            if (iter == 100) step = 0.01;
            int idx = (int)(rng() % (d * R));
            bool is_a = (rng() & 1);
            double delta = step * gauss(rng);
            if (is_a) a[idx] += delta; else b[idx] += delta;
            int new_edges = 0;
            double new_loss = eval_harm(ws, a, b, new_edges);
            if (new_loss < cur_loss) {
                cur_loss = new_loss;
                cur_edges = new_edges;
            } else {
                if (is_a) a[idx] -= delta; else b[idx] -= delta;
            }
            if (cur_edges == 0) break;
        }
        if (cur_edges < best_edge_cnt || (cur_edges == best_edge_cnt && cur_loss < best_loss)) {
            best_edge_cnt = cur_edges;
            best_loss = cur_loss;
            best_w = ws;
            best_a = a;
            best_b = b;
        }
        if (best_edge_cnt == 0) break;
    }

    // Build final warped cloud and run exact full verification + peeling!
    std::vector<double> final_pts = base_pts;
    for (int r = 0; r < R; ++r) {
        double fac = 2.0 * PI * (double)best_w[r] / (double)M;
        for (int k = 0; k < M; ++k) {
            double cs = std::cos(fac * k);
            double sn = std::sin(fac * k);
            for (int j = 0; j < d; ++j) {
                final_pts[k * d + j] += best_a[j * R + r] * cs + best_b[j * R + r] * sn;
            }
        }
    }
    for (int i = 0; i < M * d; ++i) final_pts[i] = wrap35(final_pts[i]);
    CloudResult res = verify_and_peel_cloud(d, M, final_pts);

    // Also try discrete Q-coset nonlinear shift if M divisible by Q in {2,3,4,5,7}
    for (int Q : {2, 3, 4, 5, 7}) {
        if (M % Q != 0) continue;
        std::vector<double> delta(Q * d, 0.0);
        // Initialize shifts
        for (int q = 1; q < Q; ++q) {
            for (int j = 0; j < d; ++j) {
                delta[q * d + j] = 0.08 * std::cos(2.0 * PI * (q * j) / (double)Q);
            }
        }
        auto eval_q = [&](int& out_e) -> double {
            double loss = 0.0;
            int e = 0;
            for (int s = 0; s < n_near; ++s) {
                int sh = near_shifts[s];
                int dsh = sh % Q;
                for (int q = 0; q < Q; ++q) {
                    int q2 = (q + dsh) % Q;
                    double maxd = 0.0;
                    for (int j = 0; j < d; ++j) {
                        double val = disp[s * d + j] + (delta[q2 * d + j] - delta[q * d + j]);
                        double av = std::fabs(val);
                        if (av > 1.75) av = 3.5 - av;
                        if (av > maxd) maxd = av;
                    }
                    if (maxd < 1.0) {
                        e += (M / Q);
                        double gap = 1.0 - maxd;
                        loss += (double)(M / Q) * (1.0 + 30.0 * gap * gap);
                    }
                }
            }
            out_e = e;
            return loss;
        };
        int cur_e = 0;
        double cur_l = eval_q(cur_e);
        for (int it = 0; it < 400; ++it) {
            double st = (it < 150) ? 0.08 : ((it < 300) ? 0.03 : 0.01);
            int idx = (int)(rng() % (Q * d));
            double dv = st * gauss(rng);
            delta[idx] += dv;
            int ne = 0;
            double nl = eval_q(ne);
            if (nl < cur_l) {
                cur_l = nl;
                cur_e = ne;
            } else {
                delta[idx] -= dv;
            }
            if (cur_e == 0) break;
        }
        std::vector<double> q_pts = base_pts;
        for (int k = 0; k < M; ++k) {
            int q = k % Q;
            for (int j = 0; j < d; ++j) {
                q_pts[k * d + j] = wrap35(q_pts[k * d + j] + delta[q * d + j]);
            }
        }
        CloudResult qr = verify_and_peel_cloud(d, M, q_pts);
        if (qr.peeled_size > res.peeled_size ||
            (qr.peeled_size == res.peeled_size && qr.raw_edges < res.raw_edges)) {
            res = qr;
        }
    }
    return res;
}

// Part 2: Search for half-cube-free over-packed superlattices (n_halfcube == 0)
// and compute Hoffman UB + multi-lobe spectral MIS!
struct BohrResult {
    int d, M;
    std::vector<int> g;
    int deg;
    int n_halfcube;
    int triangles;
    double hoffman;
    int spectral_mis;
    int swap_mis;
    int verified_c7;
};

BohrResult eval_multilobe_bohr(int d, int M, const std::vector<int>& g) {
    LatticeStats st = eval_lattice(d, M, g);
    std::vector<int> B;
    B.reserve(2 * st.B_pos.size());
    std::vector<uint8_t> inB(M, 0);
    for (int b : st.B_pos) {
        B.push_back(b);
        inB[b] = 1;
        if (2 * b != M) {
            B.push_back(M - b);
            inB[M - b] = 1;
        }
    }
    int deg = (int)B.size();
    int triangles = 0;
    for (int b1 : B) {
        for (int b2 : B) {
            int s = b1 + b2;
            if (s >= M) s -= M;
            if (inB[s]) triangles++;
        }
    }
    triangles /= 6;

    // Exact circulant eigenvalues via direct cosine sum (fast since deg is small!)
    double lam_min = 1e18;
    int best_w = 1;
    std::vector<std::pair<double, int>> top_neg;
    int half = M / 2;
    for (int w = 1; w <= half; ++w) {
        double ev = 0.0;
        double fac = 2.0 * PI * (double)w / (double)M;
        for (int b : st.B_pos) {
            double c = std::cos(fac * b);
            ev += (2 * b == M) ? c : 2.0 * c;
        }
        if (ev < lam_min) {
            lam_min = ev;
            best_w = w;
        }
        if ((int)top_neg.size() < 5 || ev < top_neg.back().first) {
            top_neg.push_back({ev, w});
            std::sort(top_neg.begin(), top_neg.end());
            if ((int)top_neg.size() > 5) top_neg.pop_back();
        }
    }
    double hoffman = (lam_min < 0.0) ? ((double)M / (1.0 - (double)deg / lam_min)) : (double)M;

    // Multi-lobe spectral MIS + (1,2)-swap local search
    int best_spec = 0;
    std::vector<uint8_t> best_S(M, 0);
    std::vector<double> scores(M);
    std::vector<int> order(M);
    std::iota(order.begin(), order.end(), 0);

    for (size_t t = 0; t < top_neg.size(); ++t) {
        int w = top_neg[t].second;
        double fac = 2.0 * PI * (double)w / (double)M;
        for (int k = 0; k < M; ++k) scores[k] = std::cos(fac * k);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return scores[a] > scores[b];
        });
        std::vector<uint8_t> blocked(M, 0), inS(M, 0);
        int cnt = 0;
        for (int u : order) {
            if (!blocked[u]) {
                inS[u] = 1;
                cnt++;
                blocked[u] = 1;
                for (int b : B) {
                    int v = u + b;
                    if (v >= M) v -= M;
                    blocked[v] = 1;
                }
            }
        }
        if (cnt > best_spec) {
            best_spec = cnt;
            best_S = inS;
        }
    }

    // (1,2)-swap improvement on best_S
    std::vector<int> ccnt(M, 0);
    int cur_size = 0;
    for (int u = 0; u < M; ++u) {
        if (best_S[u]) {
            cur_size++;
            for (int b : B) {
                int v = u + b;
                if (v >= M) v -= M;
                ccnt[v]++;
            }
        }
    }
    for (int pass = 0; pass < 30; ++pass) {
        bool imp = false;
        for (int u = 0; u < M; ++u) {
            if (!best_S[u]) continue;
            std::vector<int> cands;
            for (int b : B) {
                int v = u + b;
                if (v >= M) v -= M;
                if (ccnt[v] == 1) cands.push_back(v);
            }
            if (cands.size() < 2) continue;
            int a1 = -1, a2 = -1;
            for (size_t i = 0; i < cands.size() && a1 < 0; ++i) {
                for (size_t j = i + 1; j < cands.size(); ++j) {
                    int diff = cands[j] - cands[i];
                    if (diff < 0) diff += M;
                    if (!inB[diff]) {
                        a1 = cands[i];
                        a2 = cands[j];
                        break;
                    }
                }
            }
            if (a1 >= 0) {
                best_S[u] = 0;
                cur_size--;
                for (int b : B) {
                    int v = u + b;
                    if (v >= M) v -= M;
                    ccnt[v]--;
                }
                for (int add : {a1, a2}) {
                    best_S[add] = 1;
                    cur_size++;
                    for (int b : B) {
                        int v = add + b;
                        if (v >= M) v -= M;
                        ccnt[v]++;
                    }
                }
                imp = true;
            }
        }
        if (!imp) break;
    }

    // Verify exact C_7^d rounding of best_S
    std::vector<uint8_t> c7_pts;
    c7_pts.reserve(cur_size * d);
    for (int u = 0; u < M; ++u) {
        if (!best_S[u]) continue;
        for (int j = 0; j < d; ++j) {
            double x = wrap35(3.5 * (double)(((int64_t)u * g[j]) % M) / (double)M);
            int z = (int)std::floor(2.0 * x) % 7;
            if (z < 0) z += 7;
            c7_pts.push_back((uint8_t)z);
        }
    }
    int c7_bad = 0;
    for (int i = 0; i < cur_size && c7_bad == 0; ++i) {
        for (int j = i + 1; j < cur_size; ++j) {
            bool adj7 = true;
            for (int c = 0; c < d; ++c) {
                int diff = (int)c7_pts[i * d + c] - (int)c7_pts[j * d + c];
                if (diff < 0) diff += 7;
                if (diff >= 2 && diff <= 5) {
                    adj7 = false;
                    break;
                }
            }
            if (adj7) { c7_bad++; break; }
        }
    }

    return {d, M, g, deg, st.n_halfcube, triangles, hoffman, best_spec, cur_size, (c7_bad == 0 ? cur_size : -1)};
}

int main() {
    omp_set_num_threads(12);
    std::printf("=== Stage 26 Cycle 1 — Frontier L-A: Rotating-Wave Phase Modulation & Half-Cube-Free Multi-Lobe Bohr ===\n");
    std::fflush(stdout);

    // =========================================================================
    // PART 1: Corner-Critical Over-Packed Lattices + Nonlinear Rotating-Phase Warp
    // =========================================================================
    std::printf("\n--- PART 1: Corner-Critical Over-Packed Lattices + Nonlinear Phase Warp ---\n");
    std::fflush(stdout);

    struct Target1 { int d; std::vector<int> Ms; int n_trials; };
    std::vector<Target1> targets1 = {
        {5, {368, 370, 372, 376, 380, 382}, 120000},
        {6, {1198, 1200, 1206, 1212, 1220}, 80000},
        {7, {3904, 3906, 3912, 3920}, 30000}
    };

    for (const auto& t : targets1) {
        int d = t.d;
        int gate = (int)std::ceil(std::pow(CERT_LB, d));
        std::printf("\n[d=%d] Break Gate = %d (3.25884^%d = %.2f)\n", d, gate, d, std::pow(CERT_LB, d));
        std::fflush(stdout);
        for (int M : t.Ms) {
            // Parallel search for corner-critical generator g (fix g[0] = 1)
            LatticeStats best_st;
            best_st.n_conflicts = 1000000000;
            best_st.r_min = 0.0;
            best_st.min_s2_conflict = 0.0;
            double best_score = -1e18;

            #pragma omp parallel
            {
                int tid = omp_get_thread_num();
                std::mt19937_64 rng(260100ULL + d * 10000 + M * 17 + tid * 997);
                LatticeStats loc_st;
                loc_st.n_conflicts = 1000000000;
                double loc_best = -1e18;
                std::vector<int> g(d, 1);

                #pragma omp for schedule(static)
                for (int tr = 0; tr < t.n_trials; ++tr) {
                    g[0] = 1;
                    for (int j = 1; j < d; ++j) g[j] = (int)(rng() % (M - 1)) + 1;
                    // Fast reject if any k has very small L_inf
                    int n_conf = 0;
                    double r_min = 1.75;
                    int half = M / 2;
                    int thresh1 = 2 * M;
                    bool abort_early = false;
                    for (int k = 1; k <= half; ++k) {
                        int max7r = 0;
                        for (int j = 0; j < d; ++j) {
                            int r = (int)(((int64_t)k * g[j]) % M);
                            if (r > M - r) r = M - r;
                            int val = 7 * r;
                            if (val > max7r) max7r = val;
                        }
                        if (max7r < thresh1) {
                            n_conf++;
                            double linf = (double)max7r / (2.0 * M);
                            if (linf < r_min) r_min = linf;
                            if (n_conf > 12 || r_min < 0.72) {
                                abort_early = true;
                                break;
                            }
                        }
                    }
                    if (abort_early) continue;
                    LatticeStats st = eval_lattice(d, M, g);
                    // Score prioritizes: (1) fewest conflicts, (2) highest r_min, (3) highest min_s2_conflict!
                    double sc = -10.0 * st.n_conflicts + 18.0 * st.r_min + 6.0 * st.min_s2_conflict + 3.0 * st.min_s3_conflict;
                    if (sc > loc_best) {
                        loc_best = sc;
                        loc_st = st;
                    }
                }

                #pragma omp critical
                {
                    if (loc_best > best_score) {
                        best_score = loc_best;
                        best_st = loc_st;
                    }
                }
            }

            if (best_st.n_conflicts == 1000000000) {
                std::printf("  M=%d: no candidate with <=12 conflicts & r_min>=0.72 in %d trials\n", M, t.n_trials);
                std::fflush(stdout);
                continue;
            }

            // Local coordinate hill-climb on g to further improve corner-criticality
            for (int step = 0; step < 400; ++step) {
                bool imp = false;
                for (int j = 1; j < d; ++j) {
                    for (int delta : {-1, 1, -2, 2}) {
                        std::vector<int> g2 = best_st.g;
                        g2[j] = (g2[j] + delta + M) % M;
                        if (g2[j] == 0) continue;
                        LatticeStats st2 = eval_lattice(d, M, g2);
                        double sc2 = -10.0 * st2.n_conflicts + 18.0 * st2.r_min + 6.0 * st2.min_s2_conflict + 3.0 * st2.min_s3_conflict;
                        if (sc2 > best_score + 1e-9) {
                            best_score = sc2;
                            best_st = st2;
                            imp = true;
                        }
                    }
                }
                if (!imp) break;
            }

            // Baseline flat lattice peeling
            std::vector<double> flat_pts(M * d);
            for (int k = 0; k < M; ++k) {
                for (int j = 0; j < d; ++j) {
                    flat_pts[k * d + j] = wrap35(3.5 * (double)(((int64_t)k * best_st.g[j]) % M) / (double)M);
                }
            }
            CloudResult flat_res = verify_and_peel_cloud(d, M, flat_pts);

            // Apply nonlinear rotating-phase wave & Q-coset warp!
            CloudResult warp_res = optimize_phase_warp(d, M, best_st.g, best_st.B_pos, 1000 + d * 100 + M);

            std::printf("  M=%d: |B+|=%d, r_min=%.4f, s2=%.4f, s3=%.4f | flat_edges=%d peel=%d | WARP_edges=%d peel=%d (c7_ver=%d, rate=%.6f) %s\n",
                        M, best_st.n_conflicts, best_st.r_min, best_st.min_s2_conflict, best_st.min_s3_conflict,
                        flat_res.raw_edges, flat_res.peeled_size,
                        warp_res.raw_edges, warp_res.peeled_size, warp_res.verified_c7_size,
                        std::pow((double)warp_res.peeled_size, 1.0 / d),
                        (warp_res.verified_c7_size >= gate ? "*** ASYMPTOTIC BREAK ***" : ""));
            std::fflush(stdout);
        }
    }

    // =========================================================================
    // PART 2: Half-Cube-Free Over-Packed Superlattices + Non-Convex Multi-Lobe Bohr
    // =========================================================================
    std::printf("\n--- PART 2: Half-Cube-Free Over-Packed Superlattices + Multi-Lobe Spectral Bohr ---\n");
    std::fflush(stdout);

    struct Target2 { int d; std::vector<int> Ms; int n_trials; };
    std::vector<Target2> targets2 = {
        {5, {751, 881, 1009, 1201}, 80000},
        {6, {2411, 2707, 3203, 3803}, 50000}
    };

    for (const auto& t : targets2) {
        int d = t.d;
        int gate = (int)std::ceil(std::pow(CERT_LB, d));
        std::printf("\n[d=%d] Break Gate = %d\n", d, gate);
        std::fflush(stdout);
        for (int M : t.Ms) {
            // Find half-cube-free (n_halfcube == 0) lattice with MINIMAL conflicts |B+|!
            int best_conf = 1000000000;
            std::vector<int> best_g;
            double best_rmin = 0.0;

            #pragma omp parallel
            {
                int tid = omp_get_thread_num();
                std::mt19937_64 rng(770000ULL + d * 10000 + M * 31 + tid * 1009);
                int loc_conf = 1000000000;
                double loc_rmin = 0.0;
                std::vector<int> loc_g(d, 1), g(d, 1);
                int half = M / 2;
                int thresh1 = 2 * M;
                int thresh_half = M;

                #pragma omp for schedule(static)
                for (int tr = 0; tr < t.n_trials; ++tr) {
                    g[0] = 1;
                    for (int j = 1; j < d; ++j) g[j] = (int)(rng() % (M - 1)) + 1;
                    int n_conf = 0;
                    int min7r = 7 * M;
                    bool bad = false;
                    for (int k = 1; k <= half; ++k) {
                        int max7r = 0;
                        for (int j = 0; j < d; ++j) {
                            int r = (int)(((int64_t)k * g[j]) % M);
                            if (r > M - r) r = M - r;
                            int val = 7 * r;
                            if (val > max7r) max7r = val;
                        }
                        if (max7r < thresh_half) {
                            bad = true; // violates half-cube-free!
                            break;
                        }
                        if (max7r < min7r) min7r = max7r;
                        if (max7r < thresh1) {
                            n_conf++;
                            if (n_conf > loc_conf) { bad = true; break; }
                        }
                    }
                    if (bad) continue;
                    double rmin = (double)min7r / (2.0 * M);
                    if (n_conf < loc_conf || (n_conf == loc_conf && rmin > loc_rmin)) {
                        loc_conf = n_conf;
                        loc_rmin = rmin;
                        loc_g = g;
                    }
                }
                #pragma omp critical
                {
                    if (loc_conf < best_conf || (loc_conf == best_conf && loc_rmin > best_rmin)) {
                        best_conf = loc_conf;
                        best_rmin = loc_rmin;
                        best_g = loc_g;
                    }
                }
            }

            if (best_g.empty()) {
                std::printf("  M=%d: NO half-cube-free lattice found in %d trials!\n", M, t.n_trials);
                std::fflush(stdout);
                continue;
            }
            BohrResult br = eval_multilobe_bohr(d, M, best_g);
            std::printf("  M=%d: halfcube=%d, deg=%d, r_min=%.4f, tri=%d | Hoffman=%.2f (%.5f) | spec_MIS=%d, swap_MIS=%d (c7_ver=%d, rate=%.6f) | g=[",
                        M, br.n_halfcube, br.deg, best_rmin, br.triangles,
                        br.hoffman, std::pow(br.hoffman, 1.0 / d),
                        br.spectral_mis, br.swap_mis, br.verified_c7,
                        std::pow((double)br.swap_mis, 1.0 / d));
            for (int j = 0; j < d; ++j) std::printf("%d%s", br.g[j], (j + 1 < d ? "," : "]\n"));
            std::fflush(stdout);
        }
    }

    return 0;
}
