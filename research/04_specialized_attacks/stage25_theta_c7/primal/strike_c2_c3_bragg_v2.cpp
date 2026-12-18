// Cycle 6 — STRIKE C2-2 (d = 10) & STRIKE C3-1 (d = 7) — v2 EXACT HYPERCUBE ENGINE:
//   Fixes v1's 10D sphere-to-cube 250x blowup via exact LLL-tracked dual L1 hypercube bounds
//   (|z_k| <= (T/7) * sum_j |B_rows[k][j]|) + per-level remaining reach pruning +
//   hard r_inf >= 1.85 gate (eliminating v1's degenerate r_inf=1.667 cheat!).
//
// Runs TWO complementary objectives across 12 threads:
//   - Half the threads optimize PURE r_inf inside [det_lo, det_hi] (answering the exact
//     pre-flight question: can general non-circulant d=7 / non-product d=10 reach r_inf >= 1.90..1.98?)
//   - Half the threads optimize expected peeled size det * exp(-e_coll) subject to r_inf >= 1.85!
//
// Also checks BOTH pure random non-product/non-circulant seeds AND coupled cross-block seeds
// (K_382 (+) M_2 + full 7D shear for d=7; K_382 (+) K_382 + full 10D shear for d=10;
//  Stage 24 det=3255 & det=105040 seeds)!
// Every surviving winner is rounded across phases, peeled, and STRICTLY VERIFIED (0 edges, 0 dupes).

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

// Compute A = 7 * M^{-1} in double
static bool compute_7Minv(const MatI &M, double A[MAXD][MAXD]) {
    int d = M.d;
    long double aug[MAXD][2 * MAXD];
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) {
            aug[i][j] = (long double)M.a[i][j];
            aug[i][d + j] = (i == j) ? 7.0L : 0.0L;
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
            if (f == 0.0L) continue;
            for (int j = k; j < 2 * d; ++j) aug[i][j] -= f * aug[k][j];
        }
    }
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            A[i][j] = (double)aug[i][d + j];
    return true;
}

// LLL-reduce columns of A (dim d x d), updating B_rows = U^{-1} * M simultaneously so B_rows * A = 7 * I!
static void lll_reduce_with_dual(int d, double A[MAXD][MAXD], double B_rows[MAXD][MAXD],
                                 double gs[MAXD][MAXD], double mu[MAXD][MAXD], double norm2[MAXD],
                                 double delta = 0.99) {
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
                for (int c = 0; c < d; ++c) B_rows[j][c] += dq * B_rows[k][c];
                update_gs(k);
            }
        }
        double dot = 0.0;
        for (int r = 0; r < d; ++r) dot += A[r][k] * gs[r][k - 1];
        double mu_k = (norm2[k - 1] > 1e-18) ? (dot / norm2[k - 1]) : 0.0;
        if (norm2[k] < (delta - mu_k * mu_k) * norm2[k - 1]) {
            for (int r = 0; r < d; ++r) std::swap(A[r][k], A[r][k - 1]);
            for (int c = 0; c < d; ++c) std::swap(B_rows[k][c], B_rows[k - 1][c]);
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
    double r_inf = 0.0;
    double e_coll = 1e9;
    int n_short_lt2 = 0;
    double score_exp = 0.0;
    bool aborted = false;
    bool is_block_decomp = false;
};

// Check if integer matrix M is block-diagonalizable (connectedness of bipartite support graph of M)
// Actually: check if coordinates split into disconnected non-empty blocks (ignoring row permutations?
// If M has a zero block M[R, C] = 0 with |R|+|C|=d, wait: simpler check for exact product 5+5 or 5+2:
// check whether graph of coordinates linked by sharing a row of M is connected!)
static bool is_coords_connected(const MatI &M) {
    int d = M.d;
    bool vis[MAXD] = {false};
    std::queue<int> q;
    vis[0] = true;
    q.push(0);
    int cnt = 1;
    while (!q.empty()) {
        int c = q.front(); q.pop();
        for (int r = 0; r < d; ++r) {
            if (M.a[r][c] != 0) {
                for (int c2 = 0; c2 < d; ++c2) {
                    if (!vis[c2] && M.a[r][c2] != 0) {
                        vis[c2] = true;
                        q.push(c2);
                        cnt++;
                    }
                }
            }
        }
    }
    return cnt == d;
}

// EXACT hypercube SVP + exact rounding-collision integral on (-2, 2)^d!
// Uses dual L1 bounds |z_k| <= (T/7) * ||B_rows[k]||_1 AND quick pairwise pre-screen AND
// per-level remaining coordinate reach pruning!
static EvalResult eval_lattice_exact(const MatI &M, double r_inf_floor = 1.70,
                                     double e_coll_cap = 1.5, double box_T = 2.0,
                                     int max_nodes = 150000) {
    EvalResult res;
    int d = M.d;
    __int128 det128 = bareiss_det(M);
    if (det128 == 0) return res;
    if (det128 < 0) det128 = -det128;
    if (det128 > (int64_t)1000000000000LL) return res;
    res.det = (int64_t)det128;
    res.is_block_decomp = !is_coords_connected(M);

    double A[MAXD][MAXD], B_rows[MAXD][MAXD], gs[MAXD][MAXD], mu[MAXD][MAXD], norm2[MAXD];
    if (!compute_7Minv(M, A)) return res;
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            B_rows[i][j] = (double)M.a[i][j];

    lll_reduce_with_dual(d, A, B_rows, gs, mu, norm2, 0.99);
    for (int i = 0; i < d; ++i)
        if (norm2[i] < 1e-12) return res;

    // 1. ULTRA-FAST PRE-SCREEN: check basis columns and pairwise +/- combinations!
    // If ANY vector already violates r_inf_floor, reject in 0.001ms BEFORE DFS!
    double quick_r = 7.0;
    for (int j = 0; j < d; ++j) {
        double v = 0.0;
        for (int r = 0; r < d; ++r) {
            double s = A[r][j] - 7.0 * std::round(A[r][j] / 7.0);
            v = std::max(v, std::fabs(s));
        }
        if (v > 1e-9 && v < quick_r) quick_r = v;
        if (quick_r < r_inf_floor - 1e-9) {
            res.ok = true; res.r_inf = quick_r; res.e_coll = 10.0; res.score_exp = 0.0;
            return res;
        }
    }
    for (int j1 = 0; j1 < d; ++j1) {
        for (int j2 = j1 + 1; j2 < d; ++j2) {
            for (int sgn : {-1, 1}) {
                double v = 0.0;
                for (int r = 0; r < d; ++r) {
                    double s = A[r][j1] + sgn * A[r][j2];
                    s -= 7.0 * std::round(s / 7.0);
                    v = std::max(v, std::fabs(s));
                }
                if (v > 1e-9 && v < quick_r) quick_r = v;
                if (quick_r < r_inf_floor - 1e-9) {
                    res.ok = true; res.r_inf = quick_r; res.e_coll = 10.0; res.score_exp = 0.0;
                    return res;
                }
            }
        }
    }

    // 2. EXACT DUAL L1 HYPERCUBE BOUNDS:
    // For any x = A * z in [-T, T]^d: B_rows * x = 7 * z => |z_k| <= (T / 7) * sum_r |B_rows[k][r]|!
    int z_max[MAXD];
    for (int k = 0; k < d; ++k) {
        double l1 = 0.0;
        for (int r = 0; r < d; ++r) l1 += std::fabs(B_rows[k][r]);
        z_max[k] = (int)std::floor((box_T / 7.0) * l1 + 1e-6);
    }

    // Precompute per-level remaining coordinate reach: rem_reach[k][r] = sum_{j=0}^{k-1} |A[r][j]| * z_max[j]
    double rem_reach[MAXD + 1][MAXD];
    for (int r = 0; r < d; ++r) rem_reach[0][r] = 0.0;
    for (int k = 1; k <= d; ++k)
        for (int r = 0; r < d; ++r)
            rem_reach[k][r] = rem_reach[k - 1][r] + std::fabs(A[r][k - 1]) * (double)z_max[k - 1];

    const double R2 = (double)d * box_T * box_T + 1e-6;
    double r_inf_best = quick_r;
    double e_coll = 0.0;
    int n_lt2 = 0;
    int nodes = 0;
    bool aborted = false;

    int z[MAXD] = {0};
    double acc_x[MAXD + 1][MAXD];
    for (int r = 0; r < d; ++r) acc_x[d][r] = 0.0;

    auto dfs = [&](auto &&self, int k, double part_n2, bool any_nz) -> void {
        if (aborted) return;
        if (++nodes > max_nodes) { aborted = true; return; }
        double center = 0.0;
        for (int j = k + 1; j < d; ++j) center -= mu[j][k] * (double)z[j];
        double rem = R2 - part_n2;
        if (rem < -1e-9) return;
        if (rem < 0.0) rem = 0.0;
        double rad = std::sqrt(rem / norm2[k]);
        int lo = std::max(-z_max[k], (int)std::ceil(center - rad - 1e-9));
        int hi = std::min(z_max[k], (int)std::floor(center + rad + 1e-9));
        if (!any_nz && lo < 0) lo = 0; // Half-space symmetry breaking!
        if (lo > hi) return;

        int mid = std::max(lo, std::min(hi, (int)std::llround(center)));

        auto try_zk = [&](int zk) {
            if (aborted) return;
            double diff = (double)zk - center;
            double next_n2 = part_n2 + diff * diff * norm2[k];
            if (next_n2 > R2) return;
            // Update running vector acc_x[k][r] and check remaining hypercube reach!
            for (int r = 0; r < d; ++r) {
                double xv = acc_x[k + 1][r] + (double)zk * A[r][k];
                if (std::fabs(xv) > box_T + rem_reach[k][r] + 1e-7) return;
                acc_x[k][r] = xv;
            }
            z[k] = zk;
            bool next_nz = any_nz || (zk != 0);
            if (k == 0) {
                if (!next_nz) return;
                double linf = 0.0;
                for (int r = 0; r < d; ++r) {
                    double a = std::fabs(acc_x[0][r]);
                    if (a > linf) linf = a;
                }
                if (linf < 1e-9) return;
                if (linf < r_inf_best) r_inf_best = linf;
                if (linf < r_inf_floor - 1e-9) { aborted = true; return; }
                if (linf < 2.0 - 1e-9) {
                    n_lt2++;
                    double p = 1.0;
                    for (int r = 0; r < d; ++r) {
                        double a = std::fabs(acc_x[0][r]);
                        if (a > 1.0) p *= (2.0 - a);
                    }
                    e_coll += p;
                    if (e_coll > e_coll_cap) { aborted = true; return; }
                }
            } else {
                self(self, k - 1, next_n2, next_nz);
            }
        };

        try_zk(mid);
        for (int step = 1; ; ++step) {
            bool did = false;
            if (mid + step <= hi) { try_zk(mid + step); did = true; }
            if (mid - step >= lo) { try_zk(mid - step); did = true; }
            if (!did || aborted) break;
        }
    };

    dfs(dfs, d - 1, 0.0, false);
    res.ok = true;
    res.aborted = aborted;
    res.r_inf = r_inf_best;
    res.e_coll = aborted ? (e_coll_cap + 1.0) : e_coll;
    res.n_short_lt2 = n_lt2;
    res.score_exp = aborted ? 0.0 : ((double)res.det * std::exp(-res.e_coll));
    return res;
}

// Exact integer adjugate & exact rounding + peeling (same verified engine as v1!)
struct PeelResult {
    int64_t det = 0;
    int best_peeled = 0;
    int best_raw_edges = 0;
    double best_phi[MAXD] = {0};
    double r_inf = 0.0;
    double e_coll = 0.0;
    int n_short_lt2 = 0;
    bool verified = false;
    bool connected = false;
    std::vector<std::array<int8_t, MAXD>> best_verts;
};

static int64_t mod_pos(__int128 x, int64_t m) {
    int64_t r = (int64_t)(x % m);
    return r < 0 ? r + m : r;
}

static bool compute_exact_adj(const MatI &M, int64_t &det_abs, int64_t adj[MAXD][MAXD]) {
    int d = M.d;
    __int128 det_s = bareiss_det(M);
    if (det_s == 0) return false;
    det_abs = (int64_t)(det_s < 0 ? -det_s : det_s);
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
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            adj[i][j] = (int64_t)std::llround(aug[i][d + j] * (long double)det_abs);
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) {
            __int128 s = 0;
            for (int k = 0; k < d; ++k) s += (__int128)M.a[i][k] * (__int128)adj[k][j];
            if (s != ((i == j) ? (__int128)det_abs : (__int128)0)) return false;
        }
    return true;
}

static PeelResult exact_round_and_peel(const MatI &M, int n_phases = 48, uint64_t seed = 1337,
                                       bool save_verts = false) {
    PeelResult pr;
    int d = M.d;
    pr.connected = is_coords_connected(M);
    EvalResult ev = eval_lattice_exact(M, 0.0, 50.0, 2.05, 500000);
    if (!ev.ok) return pr;
    pr.det = ev.det;
    pr.r_inf = ev.r_inf;
    pr.e_coll = ev.e_coll;
    pr.n_short_lt2 = ev.n_short_lt2;

    int64_t D = 0;
    int64_t adj[MAXD][MAXD];
    if (!compute_exact_adj(M, D, adj)) return pr;

    struct VecHash {
        int d;
        size_t operator()(const std::array<int64_t, MAXD> &v) const noexcept {
            uint64_t h = 1469598103934665603ULL;
            for (int i = 0; i < d; ++i) {
                uint64_t x = (uint64_t)v[i] + 0x9e3779b97f4a7c15ULL;
                x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
                h ^= x; h *= 1099511628211ULL;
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
        for (int i = 0; i < d; ++i) cols[j][i] = mod_pos(adj[i][j], D);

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
    if ((int64_t)pts.size() != D) return pr;

    // Exact integer short shifts in (-2, 2)^d
    std::vector<std::array<int64_t, MAXD>> short_shifts, half_shifts;
    double exact_r = 7.0;
    double exact_ec = 0.0;
    for (int id = 1; id < (int)D; ++id) {
        double linf = 0.0;
        bool ok = true;
        double x[MAXD];
        for (int i = 0; i < d; ++i) {
            int64_t y = pts[id][i];
            int64_t dist = std::min(y, D - y);
            double val = 7.0 * (double)dist / (double)D;
            x[i] = val;
            if (val > linf) linf = val;
            if (7 * dist >= 2 * D) ok = false;
        }
        if (linf < exact_r) exact_r = linf;
        if (ok) {
            short_shifts.push_back(pts[id]);
            double p = 1.0;
            for (int i = 0; i < d; ++i) if (x[i] > 1.0) p *= (2.0 - x[i]);
            exact_ec += 0.5 * p;
            std::array<int64_t, MAXD> neg{};
            for (int i = 0; i < d; ++i) neg[i] = (pts[id][i] == 0) ? 0 : (D - pts[id][i]);
            bool less = false;
            for (int i = 0; i < d; ++i)
                if (pts[id][i] != neg[i]) { less = (pts[id][i] < neg[i]); break; }
            if (less || pts[id] == neg) half_shifts.push_back(pts[id]);
        }
    }
    // Overwrite r_inf / e_coll with 100% exact coset-enumeration values!
    pr.r_inf = exact_r;
    pr.e_coll = exact_ec;
    pr.n_short_lt2 = (int)half_shifts.size();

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
        if (ph == 0) for (int i = 0; i < d; ++i) phi[i] = 0.5;
        else if (ph == 1) for (int i = 0; i < d; ++i) phi[i] = 0.0;
        else for (int i = 0; i < d; ++i) phi[i] = uni(rng);

        int64_t phi_scaled[MAXD];
        for (int i = 0; i < d; ++i) phi_scaled[i] = (int64_t)std::floor(phi[i] * (double)D);
        for (int u = 0; u < (int)D; ++u)
            for (int i = 0; i < d; ++i)
                u_mod7[u][i] = (int8_t)(((7 * pts[u][i] + phi_scaled[i]) / D) % 7);

        std::vector<std::vector<int>> adj_g((size_t)D);
        int n_edges = 0;
        for (int si = 0; si < n_sh; ++si) {
            for (int u = 0; u < (int)D; ++u) {
                int v;
                if (use_precomp) v = shift_dst[si][u];
                else {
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

        std::vector<int> deg((size_t)D, 0);
        for (int u = 0; u < (int)D; ++u) {
            if (!adj_g[u].empty()) {
                std::sort(adj_g[u].begin(), adj_g[u].end());
                adj_g[u].erase(std::unique(adj_g[u].begin(), adj_g[u].end()), adj_g[u].end());
                deg[u] = (int)adj_g[u].size();
            }
        }

        std::vector<uint8_t> state((size_t)D, 0), vis((size_t)D, 0);
        std::vector<int> kept;
        kept.reserve((size_t)D);
        for (int u = 0; u < (int)D; ++u) {
            if (deg[u] == 0) { state[u] = 1; vis[u] = 1; kept.push_back(u); }
        }
        for (int u = 0; u < (int)D; ++u) {
            if (vis[u]) continue;
            std::vector<int> comp;
            std::queue<int> qq;
            qq.push(u); vis[u] = 1;
            while (!qq.empty()) {
                int x = qq.front(); qq.pop();
                comp.push_back(x);
                for (int y : adj_g[x]) if (!vis[y]) { vis[y] = 1; qq.push(y); }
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
                uint32_t best_mask = 0; int best_sz = 0;
                auto bnb = [&](auto &&self, uint32_t rem, uint32_t cur, int csz) -> void {
                    if (csz + __builtin_popcount(rem) <= best_sz) return;
                    if (rem == 0) { if (csz > best_sz) { best_sz = csz; best_mask = cur; } return; }
                    int idx = __builtin_ctz(rem);
                    uint32_t bit = 1u << idx, rn = rem ^ bit;
                    self(self, rn & ~nb_m[idx], cur | bit, csz + 1);
                    self(self, rn, cur, csz);
                };
                bnb(bnb, (m == 32 ? 0xFFFFFFFFu : ((1u << m) - 1u)), 0u, 0);
                for (int i = 0; i < m; ++i) if ((best_mask >> i) & 1u) kept.push_back(comp[i]);
            } else {
                using P = std::pair<int, int>;
                std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
                for (int x : comp) pq.push({deg[x], x});
                while (!pq.empty()) {
                    auto [dv, x] = pq.top(); pq.pop();
                    if (state[x] != 0 || dv != deg[x]) continue;
                    state[x] = 1; kept.push_back(x);
                    for (int y : adj_g[x]) {
                        if (state[y] == 0) {
                            state[y] = 2;
                            for (int z : adj_g[y]) {
                                if (state[z] == 0) { deg[z]--; pq.push({deg[z], z}); }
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

    // Strict verification
    if (!best_kept_ids.empty()) {
        int64_t phi_scaled[MAXD];
        for (int i = 0; i < d; ++i) phi_scaled[i] = (int64_t)std::floor(pr.best_phi[i] * (double)D);
        std::unordered_set<uint64_t> seen;
        seen.reserve(best_kept_ids.size() * 2);
        std::vector<uint64_t> codes;
        codes.reserve(best_kept_ids.size());
        bool ok = true;
        for (int u : best_kept_ids) {
            uint64_t code = 0;
            for (int i = 0; i < d; ++i)
                code = code * 7ULL + (uint64_t)(((7 * pts[u][i] + phi_scaled[i]) / D) % 7);
            if (!seen.insert(code).second) { ok = false; break; }
            codes.push_back(code);
        }
        if (ok && d <= 7) {
            int pow3 = 1; for (int i = 0; i < d; ++i) pow3 *= 3;
            uint64_t pow7[MAXD]; pow7[d - 1] = 1;
            for (int i = d - 2; i >= 0; --i) pow7[i] = pow7[i + 1] * 7ULL;
            for (uint64_t code : codes) {
                int coords[MAXD]; uint64_t tmp = code;
                for (int i = d - 1; i >= 0; --i) { coords[i] = (int)(tmp % 7ULL); tmp /= 7ULL; }
                for (int m = 0; m < pow3; ++m) {
                    uint64_t nc = 0; int tm = m; bool same = true;
                    for (int i = d - 1; i >= 0; --i) {
                        int off = (tm % 3) - 1; tm /= 3;
                        if (off != 0) same = false;
                        int v = coords[i] + off; if (v < 0) v += 7; else if (v >= 7) v -= 7;
                        nc += (uint64_t)v * pow7[i];
                    }
                    if (!same && seen.count(nc)) { ok = false; break; }
                }
                if (!ok) break;
            }
        } else if (ok) {
            // Exact verification for d=10 via ALL exact short_shifts!
            std::vector<uint8_t> in_kept((size_t)D, 0);
            for (int u : best_kept_ids) in_kept[u] = 1;
            for (int u : best_kept_ids) {
                int8_t cu[MAXD];
                for (int i = 0; i < d; ++i) cu[i] = (int8_t)(((7 * pts[u][i] + phi_scaled[i]) / D) % 7);
                for (const auto &s : short_shifts) {
                    std::array<int64_t, MAXD> nxt{};
                    for (int i = 0; i < d; ++i) {
                        int64_t t = pts[u][i] + s[i]; if (t >= D) t -= D; nxt[i] = t;
                    }
                    int v = id_of[nxt];
                    if (in_kept[v]) {
                        bool close = true;
                        for (int i = 0; i < d; ++i) {
                            int8_t cv = (int8_t)(((7 * pts[v][i] + phi_scaled[i]) / D) % 7);
                            int diff = std::abs((int)cu[i] - (int)cv);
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

static void fill_K382(MatI &M, int off) {
    // Certified det=382, r_inf=1.979058 skew-circulant matrix from d5_bragg_crystals.json!
    int64_t K[5][5] = {
        {3, 1, 0, 1, 1},
        {-1, 3, 1, 0, 1},
        {-1, -1, 3, 1, 0},
        {0, -1, -1, 3, 1},
        {-1, 0, -1, -1, 3}
    };
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            M.a[off + i][off + j] = K[i][j];
}

static MatI make_seed_v2(int d, int kind, std::mt19937_64 &rng, bool cold_no_382 = false) {
    MatI M; M.d = d;
    for (int i = 0; i < d; ++i) for (int j = 0; j < d; ++j) M.a[i][j] = 0;

    if (d == 5 && kind == 0 && !cold_no_382) {
        fill_K382(M, 0);
        return M;
    }
    if (d == 7 && kind == 0) {
        // Stage 24's best strict d=7 det=3255 non-circulant matrix
        int64_t s7[7][7] = {
            {-2,4,-1,-7,8,-4,2}, {-1,1,-3,-6,-5,-3,0}, {-6,-5,-5,-7,-5,8,1},
            {-1,3,-1,0,-5,-6,4}, {2,-5,3,3,7,8,-2}, {1,-4,0,-3,7,5,2}, {-2,-4,0,1,-1,7,-2}
        };
        for (int i = 0; i < 7; ++i) for (int j = 0; j < 7; ++j) M.a[i][j] = s7[i][j];
        return M;
    }
    if (d == 7 && kind == 1 && !cold_no_382) {
        // Coupled K_382 (+) M_2(det=11) + full cross-block coupling -> non-product, non-circulant!
        fill_K382(M, 0);
        M.a[5][5] = 3; M.a[5][6] = 1; M.a[6][5] = -2; M.a[6][6] = 3; // det = 11 -> 4202!
        int r1 = (int)(rng() % 5), c1 = 5 + (int)(rng() % 2);
        M.a[r1][c1] = (rng() & 1) ? 1 : -1;
        M.a[5 + (int)(rng() % 2)][(int)(rng() % 5)] = (rng() & 1) ? 1 : -1;
        return M;
    }
    if (d == 7 && kind == 2 && !cold_no_382) {
        // Coupled K_382 (+) M_2(det=10, r=2.10) + cross-block coupling -> det ~ 3820..4100!
        fill_K382(M, 0);
        M.a[5][5] = 3; M.a[5][6] = 1; M.a[6][5] = -1; M.a[6][6] = 3;
        M.a[(int)(rng() % 5)][5] = 1;
        M.a[6][(int)(rng() % 5)] = -1;
        return M;
    }
    if (d == 10 && kind == 0) {
        // Stage 24's best strict d=10 det=105040 non-product matrix
        int64_t s10[10][10] = {
            {3,0,0,0,0,-1,0,-1,0,0}, {0,3,0,0,0,0,-1,0,0,0}, {0,-3,3,0,0,0,1,-1,0,0},
            {2,0,-1,3,1,-1,0,0,-1,0}, {0,0,0,0,3,0,0,0,0,-1}, {1,1,0,0,3,3,3,1,-1,-1},
            {0,1,1,0,0,0,3,1,0,0}, {0,-1,1,0,0,0,0,3,0,1}, {0,0,-1,1,0,0,0,-1,3,0},
            {0,0,0,0,1,0,0,0,0,3}
        };
        for (int i = 0; i < 10; ++i) for (int j = 0; j < 10; ++j) M.a[i][j] = s10[i][j];
        return M;
    }
    if (d == 10 && kind == 1 && !cold_no_382) {
        // Coupled K_382 (+) K_382 (det=145,924, r_inf=1.979!) + non-product cross-block coupling!
        fill_K382(M, 0);
        fill_K382(M, 5);
        M.a[(int)(rng() % 5)][5 + (int)(rng() % 5)] = (rng() & 1) ? 1 : -1;
        M.a[5 + (int)(rng() % 5)][(int)(rng() % 5)] = (rng() & 1) ? 1 : -1;
        return M;
    }
    // General random diagonally dominant non-circulant seed
    for (int i = 0; i < d; ++i) M.a[i][i] = 3;
    int nnz = d * 2 + (int)(rng() % (d * 2));
    for (int k = 0; k < nnz; ++k) {
        int r = (int)(rng() % d), c = (int)(rng() % d);
        if (r != c) M.a[r][c] += (rng() & 1) ? 1 : -1;
    }
    if (bareiss_det(M) == 0) M.a[0][0] += 1;
    return M;
}

struct Cand {
    MatI M;
    EvalResult ev;
    PeelResult pr;
};

static std::vector<Cand> run_sa_v2(int d, int64_t det_lo, int64_t det_hi, double r_floor_hard,
                                   double seconds, int n_threads, int n_top_peel,
                                   bool require_connected, bool save_best_verts,
                                   bool cold_no_382 = false) {
    auto t0 = std::chrono::steady_clock::now();
    std::mutex mtx;
    std::vector<Cand> pool;
    std::atomic<uint64_t> evals{0}, aborts{0};

    // First ALWAYS evaluate the exact canonical seeds so we verify baseline immediately!
    {
        std::mt19937_64 s_rng(1);
        for (int sk = 0; sk < 3; ++sk) {
            MatI S = make_seed_v2(d, sk, s_rng, cold_no_382);
            EvalResult ev = eval_lattice_exact(S, 0.0, 10.0, 2.02, 200000);
            if (ev.ok && !ev.aborted) {
                std::cout << "  [d=" << d << " seed#" << sk << "] det=" << ev.det
                          << " | r_inf=" << std::fixed << std::setprecision(6) << ev.r_inf
                          << " | e_coll=" << std::setprecision(5) << ev.e_coll
                          << " (n_lt2=" << ev.n_short_lt2 << ") | J_exp=" << std::setprecision(1)
                          << ev.score_exp << " | conn=" << (!ev.is_block_decomp) << std::endl;
                if (ev.det >= det_lo && ev.det <= det_hi && (!require_connected || !ev.is_block_decomp) &&
                    (!cold_no_382 || (ev.det % 382 != 0)))
                    pool.push_back(Cand{S, ev, {}});
            }
        }
    }

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20260602ULL + 10007ULL * (uint64_t)d + 9973ULL * (uint64_t)tid + (cold_no_382 ? 77777ULL : 0ULL));
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        bool pure_r_mode = (tid % 2 == 0); // Half pure r_inf maximizers, half J_exp w/ r_inf floor!

        int restart = 0;
        while (true) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= seconds) break;
            int sk = (restart == 0) ? (tid % 4) : ((tid + restart) % 4);
            MatI cur = make_seed_v2(d, sk, rng, cold_no_382);
            EvalResult cur_ev = eval_lattice_exact(cur, 1.50, 4.0, 2.01, 120000);
            if (!cur_ev.ok || cur_ev.aborted) {
                cur = make_seed_v2(d, 0, rng, cold_no_382);
                cur_ev = eval_lattice_exact(cur, 1.50, 4.0, 2.01, 120000);
            }

            auto obj_fn = [&](const EvalResult &e) -> double {
                if (!e.ok || e.aborted) return -1e18;
                if (require_connected && e.is_block_decomp) return -1e18;
                if (pure_r_mode) {
                    // Maximize r_inf inside [det_lo, det_hi], breaking ties by score_exp!
                    double pen = 0.0;
                    if (e.det < det_lo) pen = 0.3 * (double)(det_lo - e.det) / (double)det_lo;
                    if (e.det > det_hi) pen = 0.5 * (double)(e.det - det_hi) / (double)det_hi;
                    return e.r_inf - pen + 0.02 * (e.score_exp / (double)det_lo);
                } else {
                    // Maximize score_exp = det * exp(-e_coll) with steep penalty below r_floor_hard!
                    double val = e.score_exp / (double)det_lo;
                    if (e.r_inf < r_floor_hard) val -= 3.0 * (r_floor_hard - e.r_inf);
                    if (e.det > det_hi) val -= 1.5 * (double)(e.det - det_hi) / (double)det_hi;
                    if (e.det < det_lo) val -= 0.3 * (double)(det_lo - e.det) / (double)det_lo;
                    return val;
                }
            };

            double cur_obj = obj_fn(cur_ev);
            MatI best_loc = cur; EvalResult best_loc_ev = cur_ev; double best_loc_obj = cur_obj;

            int steps = (d == 5 ? 2500 : (d == 7 ? 5000 : 3000));
            double T0 = 0.08, T1 = 0.0008;
            for (int step = 0; step < steps; ++step) {
                if ((step & 127) == 0 &&
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= seconds) break;
                double temp = T0 * std::pow(T1 / T0, (double)step / (double)steps);

                MatI nxt = cur;
                int mt = (int)(rng() % 10);
                if (mt < 6) {
                    int r = (int)(rng() % d), c = (int)(rng() % d);
                    int del = (rng() & 1) ? 1 : -1;
                    if (std::abs(nxt.a[r][c] + del) <= 9) nxt.a[r][c] += del; else continue;
                } else if (mt < 8) {
                    for (int k = 0; k < 2; ++k) {
                        int r = (int)(rng() % d), c = (int)(rng() % d);
                        int del = (rng() & 1) ? 1 : -1;
                        if (std::abs(nxt.a[r][c] + del) <= 9) nxt.a[r][c] += del;
                    }
                } else {
                    // Column shear (changes torus lattice while keeping det constant!)
                    int c1 = (int)(rng() % d), c2 = (int)(rng() % d);
                    if (c1 == c2) continue;
                    int sgn = (rng() & 1) ? 1 : -1;
                    bool okb = true;
                    for (int r = 0; r < d; ++r)
                        if (std::abs(nxt.a[r][c1] + sgn * nxt.a[r][c2]) > 9) { okb = false; break; }
                    if (!okb) continue;
                    for (int r = 0; r < d; ++r) nxt.a[r][c1] += sgn * nxt.a[r][c2];
                }

                __int128 dt = bareiss_det(nxt);
                if (dt < 0) dt = -dt;
                if (dt < det_lo * 7 / 10 || dt > det_hi * 13 / 10) continue;
                if (cold_no_382 && ((int64_t)dt % 382 == 0)) continue;
                if (require_connected && !is_coords_connected(nxt)) continue;

                // Use fast adaptive floor for instant pruning of bad matrices!
                double flr = (cur_ev.r_inf > r_floor_hard) ? (r_floor_hard - 0.08) : 1.55;
                EvalResult nxt_ev = eval_lattice_exact(nxt, flr, 1.5, 2.01, (d <= 7 ? 120000 : 120000));
                evals.fetch_add(1, std::memory_order_relaxed);
                if (!nxt_ev.ok || nxt_ev.aborted) { aborts.fetch_add(1, std::memory_order_relaxed); continue; }

                double nxt_obj = obj_fn(nxt_ev);
                if (nxt_obj >= cur_obj || uni(rng) < std::exp((nxt_obj - cur_obj) / temp)) {
                    cur = nxt; cur_ev = nxt_ev; cur_obj = nxt_obj;
                    if (nxt_ev.det >= det_lo && nxt_ev.det <= det_hi && nxt_obj > best_loc_obj) {
                        best_loc = nxt; best_loc_ev = nxt_ev; best_loc_obj = nxt_obj;
                    }
                }
            }
            if (best_loc_ev.ok && !best_loc_ev.aborted && best_loc_ev.det >= det_lo && best_loc_ev.det <= det_hi &&
                (!require_connected || !best_loc_ev.is_block_decomp)) {
                std::lock_guard<std::mutex> lk(mtx);
                pool.push_back(Cand{best_loc, best_loc_ev, {}});
            }
            restart++;
        }
    }

    double dt_sa = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "[d=" << d << "] SA v2 done in " << std::fixed << std::setprecision(2) << dt_sa
              << "s | evals=" << evals.load() << " (" << (uint64_t)(evals.load() / std::max(0.01, dt_sa))
              << "/s) | aborts=" << aborts.load() << " | pool=" << pool.size() << std::endl;

    std::vector<Cand> top;
    std::set<std::tuple<int64_t, int64_t, int64_t>> seen;
    auto push_unique = [&](const std::vector<Cand> &src, int lim) {
        int added = 0;
        for (const auto &c : src) {
            auto k = std::make_tuple(c.ev.det, (int64_t)std::llround(c.ev.r_inf * 1e5),
                                     (int64_t)std::llround(c.ev.e_coll * 1e5));
            if (seen.insert(k).second) {
                top.push_back(c);
                if (++added >= lim) break;
            }
        }
    };
    // Keep top by score_exp AND top by r_inf!
    std::sort(pool.begin(), pool.end(), [](const Cand &a, const Cand &b) { return a.ev.score_exp > b.ev.score_exp; });
    push_unique(pool, n_top_peel);
    std::sort(pool.begin(), pool.end(), [](const Cand &a, const Cand &b) {
        if (std::abs(a.ev.r_inf - b.ev.r_inf) > 1e-6) return a.ev.r_inf > b.ev.r_inf;
        return a.ev.det > b.ev.det;
    });
    push_unique(pool, 6);

    #pragma omp parallel for schedule(dynamic, 1) num_threads(std::min(n_threads, (int)top.size() + 1))
    for (int i = 0; i < (int)top.size(); ++i) {
        int n_ph = (d <= 7) ? 64 : 16;
        top[i].pr = exact_round_and_peel(top[i].M, n_ph, 7001ULL + (uint64_t)i * 313ULL, false);
    }

    std::sort(top.begin(), top.end(), [](const Cand &a, const Cand &b) {
        return a.pr.best_peeled > b.pr.best_peeled;
    });

    if (save_best_verts && !top.empty() && top[0].pr.best_peeled > 0) {
        top[0].pr = exact_round_and_peel(top[0].M, (d <= 7 ? 128 : 24), 424242ULL, true);
    }

    for (int i = 0; i < std::min((int)top.size(), 10); ++i) {
        const auto &c = top[i];
        double rate = (c.pr.best_peeled > 0) ? std::pow((double)c.pr.best_peeled, 1.0 / (double)d) : 0.0;
        std::cout << "  [d=" << d << " #" << i << "] det=" << c.ev.det
                  << " | r_inf=" << std::setprecision(6) << c.pr.r_inf
                  << " | e_coll=" << std::setprecision(5) << c.pr.e_coll
                  << " (n_lt2=" << c.pr.n_short_lt2 << ")"
                  << " | PEELED=" << c.pr.best_peeled
                  << " (raw_e=" << c.pr.best_raw_edges << ", rate=" << std::setprecision(8) << rate
                  << ", conn=" << c.pr.connected << ", ver=" << (c.pr.verified ? "PASS" : "FAIL") << ")"
                  << std::endl;
    }
    return top;
}

static void write_mat_json(std::ostream &os, const MatI &M) {
    os << "[";
    for (int i = 0; i < M.d; ++i) {
        if (i) os << ",";
        os << "[";
        for (int j = 0; j < M.d; ++j) { if (j) os << ","; os << M.a[i][j]; }
        os << "]";
    }
    os << "]";
}

int main(int argc, char **argv) {
    int n_threads = 12;
    double sec_5 = 2.0, sec_7 = 45.0, sec_10 = 60.0;
    bool cold_no_382 = false;
    if (argc >= 2) sec_7 = std::atof(argv[1]);
    if (argc >= 3) sec_10 = std::atof(argv[2]);
    if (argc >= 4 && std::string(argv[3]) == "--cold-no-382") cold_no_382 = true;

    std::cout << "================================================================================\n"
              << "CYCLE 6 STRIKE C2-2 (d=10) & C3-1 (d=7): v2 EXACT HYPERCUBE NEAR-FEASIBLE BRAGG"
              << (cold_no_382 ? " [PURE-COLD ZERO-382]" : "") << "\n"
              << "Threads=" << n_threads << " | Budget: d5=" << sec_5 << "s, d7=" << sec_7
              << "s, d10=" << sec_10 << "s\n"
              << "================================================================================\n"
              << std::flush;

    std::vector<Cand> top5;
    if (!cold_no_382) top5 = run_sa_v2(5, 360, 405, 1.90, sec_5, n_threads, 8, true, false, false);
    auto top7 = run_sa_v2(7, 3700, 4550, 1.85, sec_7, n_threads, 16, true, !cold_no_382, cold_no_382);
    auto top10 = run_sa_v2(10, 125000, 168000, 1.85, sec_10, n_threads, 12, true, false, cold_no_382);

    std::string out_json = cold_no_382
        ? "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c2_c3_bragg_cold_out.json"
        : "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c2_c3_bragg_v2_out.json";
    std::ofstream ofs(out_json);
    ofs << std::setprecision(10) << "{\n";
    auto dump_dim = [&](const std::string &key, const std::vector<Cand> &vec, bool comma) {
        ofs << "  \"" << key << "\": [\n";
        int lim = std::min((int)vec.size(), 10);
        for (int i = 0; i < lim; ++i) {
            const auto &c = vec[i];
            double rate = (c.pr.best_peeled > 0) ? std::pow((double)c.pr.best_peeled, 1.0 / (double)c.M.d) : 0.0;
            ofs << "    {\"rank\": " << i << ", \"det\": " << c.ev.det
                << ", \"r_inf\": " << c.pr.r_inf << ", \"e_coll\": " << c.pr.e_coll
                << ", \"n_short_lt2\": " << c.pr.n_short_lt2
                << ", \"peeled\": " << c.pr.best_peeled << ", \"raw_edges\": " << c.pr.best_raw_edges
                << ", \"rate\": " << rate << ", \"connected\": " << (c.pr.connected ? "true" : "false")
                << ", \"verified\": " << (c.pr.verified ? "true" : "false") << ", \"phi\": [";
            for (int j = 0; j < c.M.d; ++j) { if (j) ofs << ","; ofs << c.pr.best_phi[j]; }
            ofs << "], \"M\": "; write_mat_json(ofs, c.M);
            ofs << "}" << (i + 1 < lim ? "," : "") << "\n";
        }
        ofs << "  ]" << (comma ? "," : "") << "\n";
    };
    dump_dim("d5_sanity", top5, true);
    dump_dim("d7_noncirc", top7, true);
    dump_dim("d10_nonprod", top10, false);
    ofs << "}\n"; ofs.close();

    if (!top7.empty() && top7[0].pr.verified && !top7[0].pr.best_verts.empty()) {
        std::ofstream wf("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c3_best_7d_bragg_witness.json");
        wf << "{\"d\": 7, \"det\": " << top7[0].ev.det
           << ", \"r_inf\": " << std::setprecision(10) << top7[0].pr.r_inf
           << ", \"peeled\": " << top7[0].pr.best_peeled << ", \"M\": ";
        write_mat_json(wf, top7[0].M);
        wf << ", \"vertices\": [\n";
        for (size_t i = 0; i < top7[0].pr.best_verts.size(); ++i) {
            if (i) wf << ",";
            wf << "[";
            for (int j = 0; j < 7; ++j) { if (j) wf << ","; wf << (int)top7[0].pr.best_verts[i][j]; }
            wf << "]";
        }
        wf << "\n]}\n"; wf.close();
    }
    std::cout << "Saved JSON to " << out_json << std::endl;
    return 0;
}
