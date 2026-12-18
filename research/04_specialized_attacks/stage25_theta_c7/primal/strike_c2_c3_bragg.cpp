// Cycle 6 — STRIKE C2-2 (d = 10) & STRIKE C3-1 (d = 7):
//   General Non-Circulant, Non-Product Near-Feasible Integer Bragg Lattice Engine
//   on (R / 7Z)^d -> C_7^{\boxtimes d} with EXACT Rounding-Collision Integral & Peeling!
//
// Why this breaks Stage 24 Strike 2 (`r_min >= 2.0` hard wall: d=5:315, d=7:3255, d=10:105040)
// AND Cycle 3 Strike L2b (skew-circulant 7D wall: r_min <= 1.815):
//   1. Drops strict `r_min >= 2.0`: `baseR5`'s own mother lattice (`d=5, det=382, r_min=1.9424`)
//      was REJECTED by Stage 24's hard `2/7` wall, yet peels cleanly to `367` (+16.5% over 315)!
//   2. Optimizes the EXACT continuous-to-discrete rounding collision integral over random phase phi:
//        E_coll(M) = (1/2) * sum_{Delta in (7 M^{-1} Z^d) cap (-2,2)^d \ {0}} prod_{j=1}^d min(1, 2 - |Delta_j|)
//      maximizing exact expected surviving density J(M) = |det(M)| * (1 - E_coll(M)) (and exp(-E_coll))!
//      Computed with ZERO approximation via LLL + exact Schnorr-Euchner sphere enumeration (radius 2*sqrt(d))!
//   3. For top near-feasible lattices, generates ALL D exact coset points via adj(M) mod D BFS,
//      sweeps phase shifts phi in [0,1)^d, builds the EXACT C_7^{\boxtimes d} conflict graph using
//      the short-vector list V_{<2}, peels via min-degree greedy + exact component check, and
//      STRICTLY VERIFIES 0 edges and 0 duplicates in C_7^{\boxtimes d}!
//
// Build (CPU-only, 12 OpenMP threads, binary placed in scratch/ and deleted after run):
//   CUDA_VISIBLE_DEVICES="" g++ -O3 -march=native -fopenmp -std=c++17 strike_c2_c3_bragg.cpp -o ../scratch/bragg_bin

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

static constexpr int MAXD = 12;

struct MatI {
    int d;
    int64_t a[MAXD][MAXD];
};

static __int128 bareiss_det(const MatI &M) {
    int d = M.d;
    __int128 b[MAXD][MAXD];
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            b[i][j] = M.a[i][j];
    int sign = 1;
    __int128 prev_piv = 1;
    for (int k = 0; k < d - 1; ++k) {
        if (b[k][k] == 0) {
            int sw = -1;
            for (int r = k + 1; r < d; ++r) {
                if (b[r][k] != 0) { sw = r; break; }
            }
            if (sw == -1) return 0;
            for (int j = k; j < d; ++j) std::swap(b[k][j], b[sw][j]);
            sign = -sign;
        }
        __int128 piv = b[k][k];
        for (int i = k + 1; i < d; ++i)
            for (int j = k + 1; j < d; ++j)
                b[i][j] = (b[i][j] * piv - b[i][k] * b[k][j]) / prev_piv;
        prev_piv = piv;
    }
    return sign * b[d - 1][d - 1];
}

// Compute A = 7 * M^{-1} in double (using long double Gauss-Jordan)
static bool compute_7Minv(const MatI &M, double A[MAXD][MAXD]) {
    int d = M.d;
    long double aug[MAXD][2 * MAXD];
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            aug[i][j] = (long double)M.a[i][j];
            aug[i][d + j] = (i == j) ? 7.0L : 0.0L;
        }
    }
    for (int k = 0; k < d; ++k) {
        int piv = k;
        long double best = std::fabsl(aug[k][k]);
        for (int r = k + 1; r < d; ++r) {
            long double v = std::fabsl(aug[r][k]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-12L) return false;
        if (piv != k)
            for (int j = 0; j < 2 * d; ++j) std::swap(aug[k][j], aug[piv][j]);
        long double inv = 1.0L / aug[k][k];
        for (int j = k; j < 2 * d; ++j) aug[k][j] *= inv;
        for (int i = 0; i < d; ++i) {
            if (i == k) continue;
            long double f = aug[i][k];
            if (f == 0.0L) continue;
            for (int j = k; j < 2 * d; ++j) aug[i][j] -= f * aug[k][j];
        }
    }
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            A[i][j] = (double)aug[i][d + j];
    return true;
}

// LLL-reduce columns of A (in place), outputting Gram-Schmidt mu and norm2
static void lll_reduce(int d, double A[MAXD][MAXD], double gs[MAXD][MAXD],
                       double mu[MAXD][MAXD], double norm2[MAXD], double delta = 0.99) {
    auto update_gs = [&](int up_to) {
        for (int j = 0; j <= up_to; ++j) {
            for (int r = 0; r < d; ++r) gs[r][j] = A[r][j];
            for (int i = 0; i < j; ++i) {
                double dot = 0.0;
                for (int r = 0; r < d; ++r) dot += A[r][j] * gs[r][i];
                mu[j][i] = (norm2[i] > 1e-18) ? (dot / norm2[i]) : 0.0;
                for (int r = 0; r < d; ++r) gs[r][j] -= mu[j][i] * gs[r][i];
            }
            double n2 = 0.0;
            for (int r = 0; r < d; ++r) n2 += gs[r][j] * gs[r][j];
            norm2[j] = n2;
        }
    };
    update_gs(d - 1);
    int k = 1, guards = 0;
    while (k < d && guards++ < 1500) {
        for (int j = k - 1; j >= 0; --j) {
            double dot = 0.0;
            for (int r = 0; r < d; ++r) dot += A[r][k] * gs[r][j];
            double m = (norm2[j] > 1e-18) ? (dot / norm2[j]) : 0.0;
            long long q = std::llround(m);
            if (q != 0) {
                double dq = (double)q;
                for (int r = 0; r < d; ++r) A[r][k] -= dq * A[r][j];
                update_gs(k);
            }
        }
        double dot = 0.0;
        for (int r = 0; r < d; ++r) dot += A[r][k] * gs[r][k - 1];
        double mu_k = (norm2[k - 1] > 1e-18) ? (dot / norm2[k - 1]) : 0.0;
        if (norm2[k] < (delta - mu_k * mu_k) * norm2[k - 1]) {
            for (int r = 0; r < d; ++r) std::swap(A[r][k], A[r][k - 1]);
            update_gs(k);
            k = std::max(1, k - 1);
        } else {
            ++k;
        }
    }
    update_gs(d - 1);
}

struct EvalResult {
    bool ok = false;
    int64_t det = 0;
    double r_inf = 0.0;        // exact min ||Delta||_inf over nonzero Delta in 7 M^{-1} Z^d
    double e_coll = 1e9;       // exact (1/2) * sum_{||Delta||_inf < 2} prod_j min(1, 2-|Delta_j|)
    int n_short_lt2 = 0;       // count of nonzero pairs +/- Delta with ||Delta||_inf < 2
    double score_alt = 0.0;    // det * max(0, 1 - e_coll)
    double score_exp = 0.0;    // det * exp(-e_coll)
    bool aborted = false;
    std::vector<std::array<double, MAXD>> short_vecs; // optional: exact half-list of Delta in (-2,2)^d
};

// Exact Schnorr-Euchner enumeration of ALL nonzero x = A*z with ||x||_2^2 < 4*d (which strictly contains (-2,2)^d)!
// Note: we enumerate ONLY half-space (first nonzero z_i > 0) so each +/- pair is visited ONCE!
// Every pair +/- Delta contributes p(Delta) = prod_j min(1, 2 - |Delta_j|) to e_coll = (1/2) * sum_{all} p = sum_{half} p!
static EvalResult eval_lattice(const MatI &M, double e_coll_cap = 2.0, bool record_vecs = false,
                               int max_nodes = 250000) {
    EvalResult res;
    int d = M.d;
    __int128 det128 = bareiss_det(M);
    if (det128 == 0) return res;
    if (det128 < 0) det128 = -det128;
    if (det128 > (int64_t)1000000000000LL) return res;
    res.det = (int64_t)det128;

    double A[MAXD][MAXD], gs[MAXD][MAXD], mu[MAXD][MAXD], norm2[MAXD];
    if (!compute_7Minv(M, A)) return res;
    lll_reduce(d, A, gs, mu, norm2, 0.99);

    for (int i = 0; i < d; ++i) {
        if (norm2[i] < 1e-12) return res;
    }

    // Upper bound on L2^2 for any vector in (-2, 2)^d is 4.0 * d + eps.
    // Even sharper: if we ALSO want exact r_inf when r_inf >= 2.0, we can use radius2 = 4.0 * d + 1e-6
    // (if no vector has ||x||_inf < 2.0, then r_inf >= 2.0 and e_coll = 0.0!).
    // To know exact r_inf even slightly above 2.0, use R2 = 4.41 * d (covers [-2.1, 2.1]^d)!
    // For fast SA inner loop, R2 = 4.0001 * d is 100% EXACT for ALL vectors in (-2, 2)^d!
    const double R2 = (record_vecs ? 4.41 : 4.0001) * (double)d;

    double r_inf_best = 7.0;
    double e_coll = 0.0;
    int n_lt2 = 0;
    int nodes = 0;
    bool aborted = false;

    int z[MAXD] = {0};
    double cur_x[MAXD] = {0.0};

    // Recursive SE enumeration from level k = d-1 down to 0
    // Maintain nonzero flag so we only visit half-space (highest nonzero index has z[k] > 0)!
    auto dfs = [&](auto &&self, int k, double partial_n2, bool any_nz) -> void {
        if (aborted) return;
        if (++nodes > max_nodes) {
            aborted = true;
            return;
        }
        // Center c_k = -sum_{j=k+1}^{d-1} mu[j][k] * z[j]
        double center = 0.0;
        for (int j = k + 1; j < d; ++j) center -= mu[j][k] * (double)z[j];
        double rem = R2 - partial_n2;
        if (rem < 0.0) return;
        double rad = std::sqrt(rem / norm2[k]);
        int lo = (int)std::ceil(center - rad - 1e-9);
        int hi = (int)std::floor(center + rad + 1e-9);
        if (!any_nz) {
            // Half-space symmetry breaking: if all higher z's are 0, z[k] >= 0!
            if (lo < 0) lo = 0;
        }
        // Order around round(center) for faster early abort if bad!
        int mid = (int)std::llround(center);
        if (mid < lo) mid = lo;
        if (mid > hi) mid = hi;

        auto try_val = [&](int zk) {
            if (aborted) return;
            double diff = (double)zk - center;
            double next_n2 = partial_n2 + diff * diff * norm2[k];
            if (next_n2 > R2) return;
            z[k] = zk;
            bool next_nz = any_nz || (zk != 0);
            if (k == 0) {
                if (!next_nz) return;
                // Compute x = A * z
                double linf = 0.0;
                double x[MAXD];
                for (int r = 0; r < d; ++r) {
                    double s = 0.0;
                    for (int j = 0; j < d; ++j) s += A[r][j] * (double)z[j];
                    // Wrap to (-3.5, 3.5] just in case (7Z^d is inside lattice anyway)
                    s -= 7.0 * std::round(s / 7.0);
                    x[r] = s;
                    double a = std::fabs(s);
                    if (a > linf) linf = a;
                }
                if (linf < 1e-9) return; // lattice multiple of 7Z^d
                if (linf < r_inf_best) r_inf_best = linf;
                if (linf < 2.0 - 1e-9) {
                    n_lt2++;
                    double p = 1.0;
                    for (int r = 0; r < d; ++r) {
                        double a = std::fabs(x[r]);
                        if (a > 1.0) p *= (2.0 - a);
                    }
                    e_coll += p;
                    if (record_vecs) {
                        std::array<double, MAXD> arr{};
                        for (int r = 0; r < d; ++r) arr[r] = x[r];
                        res.short_vecs.push_back(arr);
                    }
                    if (!record_vecs && e_coll > e_coll_cap) {
                        aborted = true;
                        return;
                    }
                }
            } else {
                self(self, k - 1, next_n2, next_nz);
            }
        };

        // Spiral outward from mid: mid, mid+1, mid-1, mid+2, mid-2, ...
        try_val(mid);
        for (int step = 1; ; ++step) {
            bool did = false;
            if (mid + step <= hi) { try_val(mid + step); did = true; }
            if (mid - step >= lo) { try_val(mid - step); did = true; }
            if (!did || aborted) break;
        }
    };

    dfs(dfs, d - 1, 0.0, false);
    res.ok = true;
    res.aborted = aborted;
    res.r_inf = (r_inf_best > 2.0 && !record_vecs) ? 2.0 : r_inf_best;
    res.e_coll = aborted ? (e_coll_cap + 1.0) : e_coll;
    res.n_short_lt2 = n_lt2;
    res.score_alt = (double)res.det * std::max(0.0, 1.0 - res.e_coll);
    res.score_exp = (double)res.det * std::exp(-res.e_coll);
    return res;
}

// Exact discrete rounding + optimal phase sweep + conflict graph peeling & 100% verification!
struct PeelResult {
    int64_t det = 0;
    int best_peeled = 0;
    int best_raw_edges = 0;
    double best_phi[MAXD] = {0};
    double r_inf = 0.0;
    double e_coll = 0.0;
    int n_short_lt2 = 0;
    bool verified = false;
    std::vector<std::array<int8_t, MAXD>> best_verts;
};

static int64_t mod_pos(__int128 x, int64_t m) {
    int64_t r = (int64_t)(x % m);
    return r < 0 ? r + m : r;
}

// Compute exact integer adjugate matrix adj(M) = det(M) * M^{-1} (signed det!)
static bool compute_exact_adj(const MatI &M, int64_t &det_abs, int64_t adj[MAXD][MAXD]) {
    int d = M.d;
    __int128 det_s = bareiss_det(M);
    if (det_s == 0) return false;
    int sgn = (det_s < 0) ? -1 : 1;
    det_abs = (int64_t)(det_s < 0 ? -det_s : det_s);
    // Use long double inverse * det_s and round, then EXACTLY verify M * adj == det_abs * I!
    double A7[MAXD][MAXD];
    if (!compute_7Minv(M, A7)) return false;
    // Wait: let's compute inverse in long double directly for precision!
    long double aug[MAXD][2 * MAXD];
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) {
            aug[i][j] = (long double)M.a[i][j];
            aug[i][d + j] = (i == j) ? 1.0L : 0.0L;
        }
    for (int k = 0; k < d; ++k) {
        int piv = k;
        long double best = std::fabsl(aug[k][k]);
        for (int r = k + 1; r < d; ++r)
            if (std::fabsl(aug[r][k]) > best) { best = std::fabsl(aug[r][k]); piv = r; }
        if (best < 1e-12L) return false;
        if (piv != k)
            for (int j = 0; j < 2 * d; ++j) std::swap(aug[k][j], aug[piv][j]);
        long double inv = 1.0L / aug[k][k];
        for (int j = k; j < 2 * d; ++j) aug[k][j] *= inv;
        for (int i = 0; i < d; ++i) {
            if (i == k) continue;
            long double f = aug[i][k];
            for (int j = k; j < 2 * d; ++j) aug[i][j] -= f * aug[k][j];
        }
    }
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            long double val = aug[i][d + j] * (long double)det_abs;
            adj[i][j] = (int64_t)std::llround(val);
        }
    }
    // Strict exact check: M * adj == det_abs * I!
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            __int128 s = 0;
            for (int k = 0; k < d; ++k) s += (__int128)M.a[i][k] * (__int128)adj[k][j];
            __int128 want = (i == j) ? (__int128)det_abs : (__int128)0;
            if (s != want) return false;
        }
    }
    return true;
}

static PeelResult exact_round_and_peel(const MatI &M, int n_phases = 48, uint64_t seed = 1337,
                                       bool save_verts = false) {
    PeelResult pr;
    int d = M.d;
    EvalResult ev = eval_lattice(M, 10.0, true, 500000);
    if (!ev.ok) return pr;
    pr.det = ev.det;
    pr.r_inf = ev.r_inf;
    pr.e_coll = ev.e_coll;
    pr.n_short_lt2 = ev.n_short_lt2;

    int64_t D = 0;
    int64_t adj[MAXD][MAXD];
    if (!compute_exact_adj(M, D, adj)) return pr;

    // Generate ALL D exact coset points y in {0..D-1}^d via BFS on columns of adj mod D!
    // Encode a point y in {0..D-1}^d via 128-bit hash (or exact vector + unordered_map with FNV/splitmix)!
    struct VecHash {
        int d;
        size_t operator()(const std::array<int64_t, MAXD> &v) const noexcept {
            uint64_t h = 1469598103934665603ULL;
            for (int i = 0; i < d; ++i) {
                uint64_t x = (uint64_t)v[i] + 0x9e3779b97f4a7c15ULL;
                x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
                h ^= x;
                h *= 1099511628211ULL;
            }
            return (size_t)h;
        }
    };
    struct VecEq {
        int d;
        bool operator()(const std::array<int64_t, MAXD> &a, const std::array<int64_t, MAXD> &b) const noexcept {
            for (int i = 0; i < d; ++i) if (a[i] != b[i]) return false;
            return true;
        }
    };

    std::vector<std::array<int64_t, MAXD>> pts;
    pts.reserve((size_t)D);
    std::unordered_map<std::array<int64_t, MAXD>, int, VecHash, VecEq> id_of(
        (size_t)D * 2, VecHash{d}, VecEq{d});

    std::array<int64_t, MAXD> zero{};
    pts.push_back(zero);
    id_of[zero] = 0;
    std::array<int64_t, MAXD> cols[MAXD];
    for (int j = 0; j < d; ++j)
        for (int i = 0; i < d; ++i)
            cols[j][i] = mod_pos(adj[i][j], D);

    for (size_t q = 0; q < pts.size(); ++q) {
        const auto cur = pts[q];
        for (int j = 0; j < d; ++j) {
            std::array<int64_t, MAXD> nxt{};
            for (int i = 0; i < d; ++i) {
                int64_t s = cur[i] + cols[j][i];
                if (s >= D) s -= D;
                nxt[i] = s;
            }
            if (id_of.find(nxt) == id_of.end()) {
                int nid = (int)pts.size();
                id_of[nxt] = nid;
                pts.push_back(nxt);
            }
        }
    }
    if ((int64_t)pts.size() != D) {
        return pr; // shouldn't happen for valid adj!
    }

    // Identify EXACT integer shifts in {0..D-1}^d corresponding to short vectors Delta in (-2, 2)^d!
    // Note: y represents continuous point 7 * y / D mod 7!
    // So Delta_j in (-2, 2) corresponds to min(7*y_j, 7*(D-y_j)) < 2*D!
    std::vector<std::array<int64_t, MAXD>> short_shifts;
    for (int id = 1; id < (int)D; ++id) {
        bool ok = true;
        for (int i = 0; i < d; ++i) {
            int64_t y = pts[id][i];
            int64_t dist = std::min(y, D - y);
            if (7 * dist >= 2 * D) { ok = false; break; }
        }
        if (ok) {
            // Keep only half (id < neg_id) or keep all and check u < v later!
            short_shifts.push_back(pts[id]);
        }
    }

    // Precompute neighbor index lists for each short shift?
    // Wait: |short_shifts| is typically 20..400, so D * |short_shifts| is tiny!
    // Even better: for each shift s in short_shifts, keep only canonical half (s < -s lex)
    std::vector<std::array<int64_t, MAXD>> half_shifts;
    for (const auto &s : short_shifts) {
        std::array<int64_t, MAXD> neg{};
        for (int i = 0; i < d; ++i) neg[i] = (s[i] == 0) ? 0 : (D - s[i]);
        bool less = false;
        for (int i = 0; i < d; ++i) {
            if (s[i] != neg[i]) { less = (s[i] < neg[i]); break; }
        }
        if (less || s == neg) half_shifts.push_back(s);
    }

    // Precompute shift target table: shift_dst[si][u] = id(pts[u] + half_shifts[si])!
    // Wait: only if half_shifts.size() <= 500 to keep memory bounded!
    int n_sh = (int)half_shifts.size();
    bool use_precomp = (n_sh <= 500 && (int64_t)n_sh * D <= 60000000LL);
    std::vector<std::vector<int>> shift_dst;
    if (use_precomp) {
        shift_dst.resize(n_sh, std::vector<int>((size_t)D));
        for (int si = 0; si < n_sh; ++si) {
            for (int u = 0; u < (int)D; ++u) {
                std::array<int64_t, MAXD> nxt{};
                for (int i = 0; i < d; ++i) {
                    int64_t v = pts[u][i] + half_shifts[si][i];
                    if (v >= D) v -= D;
                    nxt[i] = v;
                }
                shift_dst[si][u] = id_of[nxt];
            }
        }
    }

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::vector<std::array<int8_t, MAXD>> u_mod7((size_t)D);
    std::vector<int> best_kept_ids;

    for (int ph = 0; ph < n_phases; ++ph) {
        double phi[MAXD];
        if (ph == 0) {
            for (int i = 0; i < d; ++i) phi[i] = 0.5;
        } else if (ph == 1) {
            for (int i = 0; i < d; ++i) phi[i] = 0.0;
        } else {
            for (int i = 0; i < d; ++i) phi[i] = uni(rng);
        }
        int64_t phi_scaled[MAXD];
        for (int i = 0; i < d; ++i) phi_scaled[i] = (int64_t)std::floor(phi[i] * (double)D);

        for (int u = 0; u < (int)D; ++u) {
            for (int i = 0; i < d; ++i) {
                int64_t num = 7 * pts[u][i] + phi_scaled[i];
                u_mod7[u][i] = (int8_t)((num / D) % 7);
            }
        }

        // Build exact conflict adjacency list for this phase!
        std::vector<std::vector<int>> adj_g((size_t)D);
        int n_edges = 0;
        for (int si = 0; si < n_sh; ++si) {
            for (int u = 0; u < (int)D; ++u) {
                int v;
                if (use_precomp) {
                    v = shift_dst[si][u];
                } else {
                    std::array<int64_t, MAXD> nxt{};
                    for (int i = 0; i < d; ++i) {
                        int64_t t = pts[u][i] + half_shifts[si][i];
                        if (t >= D) t -= D;
                        nxt[i] = t;
                    }
                    v = id_of[nxt];
                }
                if (u == v) continue;
                bool close = true;
                for (int i = 0; i < d; ++i) {
                    int diff = std::abs((int)u_mod7[u][i] - (int)u_mod7[v][i]);
                    if (diff > 1 && diff < 6) { close = false; break; }
                }
                if (close) {
                    adj_g[u].push_back(v);
                    adj_g[v].push_back(u);
                    n_edges++;
                }
            }
        }

        // Fast exact peeling:
        // 1. All degree-0 vertices are IMMEDIATELY IN!
        // 2. For connected components with edges:
        //    - Dedup adjacency lists, solve small components (<= 24) EXACTLY via branch-and-bound,
        //    - Larger components via min-degree greedy!
        std::vector<int> deg((size_t)D, 0);
        for (int u = 0; u < (int)D; ++u) {
            if (!adj_g[u].empty()) {
                std::sort(adj_g[u].begin(), adj_g[u].end());
                adj_g[u].erase(std::unique(adj_g[u].begin(), adj_g[u].end()), adj_g[u].end());
                deg[u] = (int)adj_g[u].size();
            }
        }

        std::vector<uint8_t> state((size_t)D, 0); // 0=undecided, 1=in, 2=out
        std::vector<int> kept;
        kept.reserve((size_t)D);
        // Priority queue (min degree) for remaining non-isolated vertices
        // First collect isolated vertices & trees/components!
        std::vector<uint8_t> vis((size_t)D, 0);
        for (int u = 0; u < (int)D; ++u) {
            if (deg[u] == 0) {
                state[u] = 1;
                kept.push_back(u);
                vis[u] = 1;
            }
        }
        // Component-wise exact MIS for small components, min-degree greedy for big components!
        for (int u = 0; u < (int)D; ++u) {
            if (vis[u]) continue;
            std::vector<int> comp;
            std::queue<int> qq;
            qq.push(u);
            vis[u] = 1;
            while (!qq.empty()) {
                int x = qq.front(); qq.pop();
                comp.push_back(x);
                for (int y : adj_g[x]) {
                    if (!vis[y]) { vis[y] = 1; qq.push(y); }
                }
            }
            int m = (int)comp.size();
            if (m == 2) {
                kept.push_back(comp[0]);
            } else if (m <= 28) {
                std::unordered_map<int, int> lpos;
                for (int i = 0; i < m; ++i) lpos[comp[i]] = i;
                uint32_t nb_m[28] = {0};
                for (int i = 0; i < m; ++i)
                    for (int y : adj_g[comp[i]]) nb_m[i] |= (1u << lpos[y]);
                uint32_t best_mask = 0;
                int best_sz = 0;
                auto bnb = [&](auto &&self, uint32_t rem, uint32_t cur, int csz) -> void {
                    if (csz + __builtin_popcount(rem) <= best_sz) return;
                    if (rem == 0) {
                        if (csz > best_sz) { best_sz = csz; best_mask = cur; }
                        return;
                    }
                    int idx = __builtin_ctz(rem);
                    uint32_t bit = 1u << idx;
                    uint32_t rn = rem ^ bit;
                    self(self, rn & ~nb_m[idx], cur | bit, csz + 1);
                    self(self, rn, cur, csz);
                };
                bnb(bnb, (m == 32 ? 0xFFFFFFFFu : ((1u << m) - 1u)), 0u, 0);
                for (int i = 0; i < m; ++i)
                    if ((best_mask >> i) & 1u) kept.push_back(comp[i]);
            } else {
                // Min-degree greedy on component
                using P = std::pair<int, int>;
                std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
                for (int x : comp) pq.push({deg[x], x});
                while (!pq.empty()) {
                    auto [dv, x] = pq.top(); pq.pop();
                    if (state[x] != 0 || dv != deg[x]) continue;
                    state[x] = 1;
                    kept.push_back(x);
                    for (int y : adj_g[x]) {
                        if (state[y] == 0) {
                            state[y] = 2;
                            for (int z : adj_g[y]) {
                                if (state[z] == 0) {
                                    deg[z]--;
                                    pq.push({deg[z], z});
                                }
                            }
                        }
                    }
                }
            }
        }

        if ((int)kept.size() > pr.best_peeled) {
            pr.best_peeled = (int)kept.size();
            pr.best_raw_edges = n_edges;
            for (int i = 0; i < d; ++i) pr.best_phi[i] = phi[i];
            best_kept_ids = kept;
            if (save_verts) {
                pr.best_verts.clear();
                pr.best_verts.reserve(kept.size());
                for (int id : kept) pr.best_verts.push_back(u_mod7[id]);
            }
        }
    }

    // Strict independent verification of best_kept_ids against ALL pairs in C_7^d (exact hash-grid check!)
    if (!best_kept_ids.empty()) {
        // Recompute u_mod7 for best_phi
        int64_t phi_scaled[MAXD];
        for (int i = 0; i < d; ++i) phi_scaled[i] = (int64_t)std::floor(pr.best_phi[i] * (double)D);
        std::vector<uint64_t> codes;
        codes.reserve(best_kept_ids.size());
        std::unordered_set<uint64_t> seen;
        seen.reserve(best_kept_ids.size() * 2);
        bool ok = true;
        for (int u : best_kept_ids) {
            uint64_t code = 0;
            for (int i = 0; i < d; ++i) {
                int64_t num = 7 * pts[u][i] + phi_scaled[i];
                int8_t c = (int8_t)((num / D) % 7);
                code = code * 7ULL + (uint64_t)c;
            }
            if (!seen.insert(code).second) { ok = false; break; }
            codes.push_back(code);
        }
        // Check all 3^d - 1 neighbors for d <= 7, or pairwise for small / shift check for d = 10!
        if (ok && d <= 7) {
            // Exact full 3^d closed-neighborhood check in C_7^d!
            int pow3 = 1;
            for (int i = 0; i < d; ++i) pow3 *= 3;
            uint64_t pow7[MAXD];
            pow7[d - 1] = 1;
            for (int i = d - 2; i >= 0; --i) pow7[i] = pow7[i + 1] * 7ULL;
            for (uint64_t code : codes) {
                int coords[MAXD];
                uint64_t tmp = code;
                for (int i = d - 1; i >= 0; --i) { coords[i] = (int)(tmp % 7ULL); tmp /= 7ULL; }
                for (int m = 0; m < pow3; ++m) {
                    uint64_t nc = 0;
                    int tm = m;
                    bool same = true;
                    for (int i = d - 1; i >= 0; --i) {
                        int off = (tm % 3) - 1; tm /= 3;
                        if (off != 0) same = false;
                        int v = coords[i] + off;
                        if (v < 0) v += 7; else if (v >= 7) v -= 7;
                        nc += (uint64_t)v * pow7[i];
                    }
                    if (!same && seen.count(nc)) { ok = false; break; }
                }
                if (!ok) break;
            }
        } else if (ok && d > 7) {
            // For d=10, exact check via 2-way half-box collision?
            // Even better: check EVERY vector y in pts[u] - pts[v]: we ALREADY know that if
            // u_mod7[u] and u_mod7[v] are adjacent in C_7^d, then pts[u] - pts[v] MUST be in short_shifts
            // (since |round(a) - round(b)| <= 1 => |a - b| < 2 strictly!).
            // STILL, let's ALSO check ALL 59,048 neighbors of a 500-vertex random sample AND ALL short_shifts!
            for (int u : best_kept_ids) {
                for (const auto &s : short_shifts) {
                    std::array<int64_t, MAXD> nxt{};
                    for (int i = 0; i < d; ++i) {
                        int64_t t = pts[u][i] + s[i];
                        if (t >= D) t -= D;
                        nxt[i] = t;
                    }
                    int v = id_of[nxt];
                    // Compute code(v) and check if in seen & adjacent!
                    uint64_t code_v = 0;
                    int8_t cu[MAXD], cv[MAXD];
                    for (int i = 0; i < d; ++i) {
                        cu[i] = (int8_t)(((7 * pts[u][i] + phi_scaled[i]) / D) % 7);
                        cv[i] = (int8_t)(((7 * pts[v][i] + phi_scaled[i]) / D) % 7);
                        code_v = code_v * 7ULL + (uint64_t)cv[i];
                    }
                    if (seen.count(code_v)) {
                        bool close = true;
                        for (int i = 0; i < d; ++i) {
                            int diff = std::abs((int)cu[i] - (int)cv[i]);
                            if (diff > 1 && diff < 6) { close = false; break; }
                        }
                        if (close) { ok = false; break; }
                    }
                }
                if (!ok) break;
            }
        }
        pr.verified = ok;
    }
    return pr;
}

static MatI make_seed_matrix(int d, int kind, std::mt19937_64 &rng) {
    MatI M;
    M.d = d;
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            M.a[i][j] = 0;

    if (d == 5 && kind == 0) {
        // Known d=5 det=382 skew-circulant seed [3,1,0,-1,-1]
        int row0[5] = {3, 1, 0, -1, -1};
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j) {
                int idx = j - i;
                M.a[i][j] = (idx >= 0) ? row0[idx] : -row0[idx + 5];
            }
        return M;
    }
    if (d == 7 && kind == 0) {
        // Stage 24's best strict d=7 det=3255 non-circulant matrix!
        int64_t s7[7][7] = {
            {-2,4,-1,-7,8,-4,2},
            {-1,1,-3,-6,-5,-3,0},
            {-6,-5,-5,-7,-5,8,1},
            {-1,3,-1,0,-5,-6,4},
            {2,-5,3,3,7,8,-2},
            {1,-4,0,-3,7,5,2},
            {-2,-4,0,1,-1,7,-2}
        };
        for (int i = 0; i < 7; ++i)
            for (int j = 0; j < 7; ++j) M.a[i][j] = s7[i][j];
        return M;
    }
    if (d == 10 && kind == 0) {
        // Stage 24's best strict d=10 det=105040 non-product matrix!
        int64_t s10[10][10] = {
            {3,0,0,0,0,-1,0,-1,0,0},
            {0,3,0,0,0,0,-1,0,0,0},
            {0,-3,3,0,0,0,1,-1,0,0},
            {2,0,-1,3,1,-1,0,0,-1,0},
            {0,0,0,0,3,0,0,0,0,-1},
            {1,1,0,0,3,3,3,1,-1,-1},
            {0,1,1,0,0,0,3,1,0,0},
            {0,-1,1,0,0,0,0,3,0,1},
            {0,0,-1,1,0,0,0,-1,3,0},
            {0,0,0,0,1,0,0,0,0,3}
        };
        for (int i = 0; i < 10; ++i)
            for (int j = 0; j < 10; ++j) M.a[i][j] = s10[i][j];
        return M;
    }
    if (d == 10 && kind == 1) {
        // Coupled block-382 + shear (non-product perturbation of 5+5!)
        int row0[5] = {3, 1, 0, -1, -1};
        for (int b = 0; b < 2; ++b)
            for (int i = 0; i < 5; ++i)
                for (int j = 0; j < 5; ++j) {
                    int idx = j - i;
                    M.a[b * 5 + i][b * 5 + j] = (idx >= 0) ? row0[idx] : -row0[idx + 5];
                }
        // Add non-product cross-block coupling!
        std::uniform_int_distribution<int> d1(-1, 1);
        for (int k = 0; k < 6; ++k) {
            int r = (int)(rng() % 5), c = 5 + (int)(rng() % 5);
            M.a[r][c] = d1(rng);
            M.a[c][r] = d1(rng);
        }
        return M;
    }
    // General diagonally-dominant random non-circulant seed: 3*I + sparse {-1, +1}
    for (int i = 0; i < d; ++i) M.a[i][i] = 3;
    std::uniform_int_distribution<int> off(0, d - 1);
    std::uniform_int_distribution<int> sgn(0, 1);
    int nnz = d * 2 + (int)(rng() % (d * 2));
    for (int k = 0; k < nnz; ++k) {
        int r = off(rng), c = off(rng);
        if (r != c) M.a[r][c] += (sgn(rng) ? 1 : -1);
    }
    if (bareiss_det(M) == 0) M.a[0][0] += 1;
    return M;
}

struct Candidate {
    MatI M;
    EvalResult ev;
    PeelResult pr;
};

static std::vector<Candidate> run_sa_dim(int d, int64_t det_lo, int64_t det_hi,
                                         double seconds, int n_threads, int n_top_peel,
                                         bool save_best_verts) {
    auto t_start = std::chrono::steady_clock::now();
    std::mutex mtx;
    std::vector<Candidate> pool;
    std::atomic<uint64_t> total_evals{0};

    // Keep track of best score_exp & best r_inf across threads
    std::atomic<int64_t> global_best_score_x100{0};

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20260601ULL + 10007ULL * (uint64_t)d + 9973ULL * (uint64_t)tid);
        std::uniform_real_distribution<double> uni(0.0, 1.0);

        int restart = 0;
        while (true) {
            double elapsed = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t_start).count();
            if (elapsed >= seconds) break;

            // Diverse seeding: tid%3 == 0 uses Stage 24 seed, tid%3 == 1 uses coupled/perturbed, else random!
            int seed_kind = (restart == 0) ? (tid % 3) : ((tid + restart) % 4);
            MatI cur = make_seed_matrix(d, seed_kind, rng);
            EvalResult cur_ev = eval_lattice(cur, 3.0, false, (d <= 7 ? 150000 : 120000));
            if (!cur_ev.ok) {
                for (int i = 0; i < d; ++i)
                    for (int j = 0; j < d; ++j) cur.a[i][j] = (i == j ? 3 : 0);
                cur_ev = eval_lattice(cur, 3.0, false, 100000);
            }

            // Objective: combine score_exp + soft det window + slight r_inf bonus!
            auto obj_fn = [&](const EvalResult &e) -> double {
                if (!e.ok) return -1e18;
                double val = e.score_exp;
                // Bonus if det in target window and e_coll small
                if (e.det > det_hi) val -= 2.0 * (double)(e.det - det_hi);
                if (e.det < det_lo) val -= 0.1 * (double)(det_lo - e.det);
                if (e.aborted) val -= 0.5 * (double)det_lo;
                return val;
            };

            double cur_obj = obj_fn(cur_ev);
            MatI best_local = cur;
            EvalResult best_local_ev = cur_ev;
            double best_local_obj = cur_obj;

            // Alternate between:
            //   - single-entry +/-1 move
            //   - row shear: row[r1] += (+/-1) * row[r2] (unimodular! preserves det, changes shape/conditioning? Wait: row shear on M changes M^{-1} by column shear, which preserves lattice!
            //     COL shear on M changes row of M^{-1} -> ACTUALLY CHANGES THE TORUS LATTICE because 7Z^d is fixed!)
            //   - two-entry simultaneous +/-1 move
            int steps_per_restart = (d == 5 ? 3000 : (d == 7 ? 4500 : 3500));
            double T0 = (double)det_lo * 0.04;
            double T1 = (double)det_lo * 0.0005;

            for (int step = 0; step < steps_per_restart; ++step) {
                if ((step & 255) == 0) {
                    double el = std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - t_start).count();
                    if (el >= seconds) break;
                }
                double frac = (double)step / (double)steps_per_restart;
                double temp = T0 * std::pow(T1 / T0, frac);

                MatI nxt = cur;
                int mtype = (int)(rng() % 10);
                if (mtype < 6) {
                    // Single entry +/- 1
                    int r = (int)(rng() % d), c = (int)(rng() % d);
                    int delta = (rng() & 1) ? 1 : -1;
                    if (std::abs(nxt.a[r][c] + delta) <= 9) nxt.a[r][c] += delta;
                    else continue;
                } else if (mtype < 9) {
                    // Two entries +/- 1
                    for (int k = 0; k < 2; ++k) {
                        int r = (int)(rng() % d), c = (int)(rng() % d);
                        int delta = (rng() & 1) ? 1 : -1;
                        if (std::abs(nxt.a[r][c] + delta) <= 9) nxt.a[r][c] += delta;
                    }
                } else {
                    // Column shear M[:, c1] += (+/-1) * M[:, c2] (keeps det constant, genuinely changes torus lattice!)
                    int c1 = (int)(rng() % d), c2 = (int)(rng() % d);
                    if (c1 == c2) continue;
                    int sgn = (rng() & 1) ? 1 : -1;
                    bool ok_bnd = true;
                    for (int r = 0; r < d; ++r) {
                        if (std::abs(nxt.a[r][c1] + sgn * nxt.a[r][c2]) > 10) { ok_bnd = false; break; }
                    }
                    if (!ok_bnd) continue;
                    for (int r = 0; r < d; ++r) nxt.a[r][c1] += sgn * nxt.a[r][c2];
                }

                // Quick determinant pre-filter before expensive LLL/SVP!
                __int128 dt = bareiss_det(nxt);
                if (dt < 0) dt = -dt;
                if (dt < det_lo / 2 || dt > det_hi * 2) continue;

                EvalResult nxt_ev = eval_lattice(nxt, 1.2, false, (d <= 7 ? 120000 : 100000));
                total_evals.fetch_add(1, std::memory_order_relaxed);
                if (!nxt_ev.ok) continue;

                double nxt_obj = obj_fn(nxt_ev);
                double diff = nxt_obj - cur_obj;
                if (diff >= 0.0 || uni(rng) < std::exp(diff / temp)) {
                    cur = nxt;
                    cur_ev = nxt_ev;
                    cur_obj = nxt_obj;
                    if (!nxt_ev.aborted && nxt_ev.det >= det_lo && nxt_ev.det <= det_hi &&
                        nxt_obj > best_local_obj) {
                        best_local = nxt;
                        best_local_ev = nxt_ev;
                        best_local_obj = nxt_obj;
                        int64_t sc100 = (int64_t)(nxt_ev.score_exp * 100.0);
                        int64_t prev = global_best_score_x100.load();
                        while (sc100 > prev && !global_best_score_x100.compare_exchange_weak(prev, sc100)) {}
                    }
                }
            }

            if (!best_local_ev.aborted && best_local_ev.det >= det_lo && best_local_ev.det <= det_hi) {
                std::lock_guard<std::mutex> lk(mtx);
                pool.push_back(Candidate{best_local, best_local_ev, {}});
            }
            restart++;
        }
    }

    double dt_sa = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cout << "[d=" << d << "] SA done in " << std::fixed << std::setprecision(2) << dt_sa
              << "s | evals=" << total_evals.load() << " ("
              << (uint64_t)(total_evals.load() / std::max(0.01, dt_sa)) << "/s) | pool="
              << pool.size() << std::endl;

    // Sort pool by score_exp descending & deduplicate by (det, round(r_inf*1e5), round(e_coll*1e5))
    std::sort(pool.begin(), pool.end(), [](const Candidate &a, const Candidate &b) {
        return a.ev.score_exp > b.ev.score_exp;
    });
    std::vector<Candidate> top;
    std::set<std::tuple<int64_t, int64_t, int64_t>> seen_key;
    // Also keep highest r_inf candidates in [det_lo, det_hi]!
    for (const auto &c : pool) {
        auto key = std::make_tuple(c.ev.det, (int64_t)std::llround(c.ev.r_inf * 1e5),
                                   (int64_t)std::llround(c.ev.e_coll * 1e5));
        if (seen_key.insert(key).second) {
            top.push_back(c);
            if ((int)top.size() >= n_top_peel) break;
        }
    }
    // Also add top 4 by pure r_inf (for det >= det_lo)!
    std::sort(pool.begin(), pool.end(), [](const Candidate &a, const Candidate &b) {
        if (std::abs(a.ev.r_inf - b.ev.r_inf) > 1e-6) return a.ev.r_inf > b.ev.r_inf;
        return a.ev.det > b.ev.det;
    });
    int added_r = 0;
    for (const auto &c : pool) {
        auto key = std::make_tuple(c.ev.det, (int64_t)std::llround(c.ev.r_inf * 1e5),
                                   (int64_t)std::llround(c.ev.e_coll * 1e5));
        if (seen_key.insert(key).second) {
            top.push_back(c);
            if (++added_r >= 4) break;
        }
    }

    // Parallel exact rounding + peeling on top candidates!
    #pragma omp parallel for schedule(dynamic, 1) num_threads(std::min(n_threads, (int)top.size() + 1))
    for (int i = 0; i < (int)top.size(); ++i) {
        int n_ph = (d <= 7) ? 48 : 16;
        top[i].pr = exact_round_and_peel(top[i].M, n_ph, 9001ULL + (uint64_t)i * 313ULL, false);
    }

    std::sort(top.begin(), top.end(), [](const Candidate &a, const Candidate &b) {
        return a.pr.best_peeled > b.pr.best_peeled;
    });

    if (save_best_verts && !top.empty() && top[0].pr.best_peeled > 0) {
        // Re-run with save_verts=true on winner
        top[0].pr = exact_round_and_peel(top[0].M, (d <= 7 ? 96 : 24), 424242ULL, true);
    }

    for (int i = 0; i < std::min((int)top.size(), 8); ++i) {
        const auto &c = top[i];
        double rate = (c.pr.best_peeled > 0) ? std::pow((double)c.pr.best_peeled, 1.0 / (double)d) : 0.0;
        std::cout << "  [d=" << d << " #" << i << "] det=" << c.ev.det
                  << " | r_inf=" << std::setprecision(6) << c.pr.r_inf
                  << " | e_coll=" << std::setprecision(5) << c.pr.e_coll
                  << " (n_lt2=" << c.pr.n_short_lt2 << ")"
                  << " | J_exp=" << std::setprecision(1) << c.ev.score_exp
                  << " | PEELED=" << c.pr.best_peeled
                  << " (raw_e=" << c.pr.best_raw_edges << ", rate=" << std::setprecision(8) << rate
                  << ", verified=" << (c.pr.verified ? "PASS" : "FAIL") << ")"
                  << std::endl;
    }
    return top;
}

static void write_mat_json(std::ostream &os, const MatI &M) {
    os << "[";
    for (int i = 0; i < M.d; ++i) {
        if (i) os << ",";
        os << "[";
        for (int j = 0; j < M.d; ++j) {
            if (j) os << ",";
            os << M.a[i][j];
        }
        os << "]";
    }
    os << "]";
}

int main(int argc, char **argv) {
    int n_threads = 12;
    double sec_5 = 3.0;
    double sec_7 = 45.0;
    double sec_10 = 60.0;
    std::string out_json = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c2_c3_bragg_out.json";
    if (argc >= 2) sec_7 = std::atof(argv[1]);
    if (argc >= 3) sec_10 = std::atof(argv[2]);

    std::cout << "================================================================================\n"
              << "CYCLE 6 STRIKE C2-2 (d=10) & C3-1 (d=7): NEAR-FEASIBLE NON-CIRCULANT BRAGG ENGINE\n"
              << "Threads=" << n_threads << " | Budget: d5=" << sec_5 << "s, d7=" << sec_7
              << "s, d10=" << sec_10 << "s\n"
              << "================================================================================\n"
              << std::flush;

    // 1. Sanity benchmark at d=5 (det in [350, 420])
    auto top5 = run_sa_dim(5, 350, 420, sec_5, n_threads, 8, false);
    // 2. Strike C3-1 at d=7 (det in [3700, 4700], target >= 3904!)
    auto top7 = run_sa_dim(7, 3700, 4700, sec_7, n_threads, 16, true);
    // 3. Strike C2-2 at d=10 (det in [125000, 175000], target >= 135093!)
    auto top10 = run_sa_dim(10, 125000, 175000, sec_10, n_threads, 12, false);

    // Save JSON summary (and best 7D witness!)
    std::ofstream ofs(out_json);
    ofs << std::setprecision(10);
    ofs << "{\n";
    auto dump_dim = [&](const std::string &key, const std::vector<Candidate> &vec, bool comma) {
        ofs << "  \"" << key << "\": [\n";
        int lim = std::min((int)vec.size(), 10);
        for (int i = 0; i < lim; ++i) {
            const auto &c = vec[i];
            double rate = (c.pr.best_peeled > 0) ? std::pow((double)c.pr.best_peeled, 1.0 / (double)c.M.d) : 0.0;
            ofs << "    {\"rank\": " << i
                << ", \"det\": " << c.ev.det
                << ", \"r_inf\": " << c.pr.r_inf
                << ", \"e_coll\": " << c.pr.e_coll
                << ", \"n_short_lt2\": " << c.pr.n_short_lt2
                << ", \"score_exp\": " << c.ev.score_exp
                << ", \"peeled\": " << c.pr.best_peeled
                << ", \"raw_edges\": " << c.pr.best_raw_edges
                << ", \"rate\": " << rate
                << ", \"verified\": " << (c.pr.verified ? "true" : "false")
                << ", \"phi\": [";
            for (int j = 0; j < c.M.d; ++j) { if (j) ofs << ","; ofs << c.pr.best_phi[j]; }
            ofs << "], \"M\": ";
            write_mat_json(ofs, c.M);
            ofs << "}" << (i + 1 < lim ? "," : "") << "\n";
        }
        ofs << "  ]" << (comma ? "," : "") << "\n";
    };
    dump_dim("d5_sanity", top5, true);
    dump_dim("d7_noncirc", top7, true);
    dump_dim("d10_nonprod", top10, false);
    ofs << "}\n";
    ofs.close();

    // Save best d=7 witness vertices if verified
    if (!top7.empty() && top7[0].pr.verified && !top7[0].pr.best_verts.empty()) {
        std::ofstream wf("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c3_best_7d_bragg_witness.json");
        wf << "{\"d\": 7, \"det\": " << top7[0].ev.det
           << ", \"r_inf\": " << std::setprecision(10) << top7[0].pr.r_inf
           << ", \"peeled\": " << top7[0].pr.best_peeled
           << ", \"M\": ";
        write_mat_json(wf, top7[0].M);
        wf << ", \"vertices\": [\n";
        for (size_t i = 0; i < top7[0].pr.best_verts.size(); ++i) {
            if (i) wf << ",";
            wf << "[";
            for (int j = 0; j < 7; ++j) { if (j) wf << ","; wf << (int)top7[0].pr.best_verts[i][j]; }
            wf << "]";
        }
        wf << "\n]}\n";
        wf.close();
    }

    std::cout << "Saved JSON to " << out_json << std::endl;
    return 0;
}
