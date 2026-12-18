// Cycle 9 Strike 9C-1: Irreducible Non-Product High-Rate [d, k]_7 Codes,
// Exact Cayley Quotient Alpha(Q(H)) via Bit-Sliced Tomita/MCS BnB, &
// Holonomy-Twisted Abelian Coset-Cycle Liftings (C_21, C_35, sparse m_H <= 1)!
//
// Strictly CPU-only (<= 12 OpenMP threads), AVX-512 bit-sliced uint64_t popcount.
// Targets STRICT ASYMPTOTIC BREAK: Theta(C_7) > 3.258840066218353
//   d=8  [8, 4]_7  (|C|=2,401):  Gate >= 12,721  (5.298 cosets: 6 cosets=14,406, 4+C21=13,034)
//   d=9  [9, 4]_7  (|C|=2,401):  Gate >= 41,455  (17.266 cosets: 18 cosets=43,218, 16+C21=41,846)
//   d=10 [10,5]_7  (|C|=16,807): Gate >= 135,093 (8.038 cosets: 9 cosets=151,263, 7+C21=141,659)
//   d=11 [11,6]_7  (|C|=117,649):Gate >= 440,245 (3.742 cosets: 4 cosets=470,596, 2+C35=521,017)
//   d=12 [12,7]_7  (|C|=823,543):Gate >= 1,434,686 (1.742 cosets: 2 cosets=1,647,086 <=> [13,8]_7!)

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

// Exact F_7^r arithmetic for r <= 5 using split base-49 / base-343 tables (ZERO div/mod in hot loops!)
static uint16_t ADD49[49][49];
static uint16_t SUB49[49][49];
static uint16_t ADD343[343][343];
static uint16_t SUB343[343][343];
static uint16_t NEG_TAB[16807];
static uint8_t DIGITS[16807][5];
static int POW7[7] = {1, 7, 49, 343, 2401, 16807, 117649};

static void init_f7_tables() {
    for (int a = 0; a < 49; ++a) {
        int a0 = a % 7, a1 = a / 7;
        for (int b = 0; b < 49; ++b) {
            int b0 = b % 7, b1 = b / 7;
            ADD49[a][b] = uint16_t(((a0 + b0) % 7) + 7 * ((a1 + b1) % 7));
            SUB49[a][b] = uint16_t(((a0 - b0 + 7) % 7) + 7 * ((a1 - b1 + 7) % 7));
        }
    }
    for (int a = 0; a < 343; ++a) {
        int a0 = a % 7, a1 = (a / 7) % 7, a2 = a / 49;
        for (int b = 0; b < 343; ++b) {
            int b0 = b % 7, b1 = (b / 7) % 7, b2 = b / 49;
            ADD343[a][b] = uint16_t(((a0 + b0) % 7) + 7 * ((a1 + b1) % 7) + 49 * ((a2 + b2) % 7));
            SUB343[a][b] = uint16_t(((a0 - b0 + 7) % 7) + 7 * ((a1 - b1 + 7) % 7) + 49 * ((a2 - b2 + 7) % 7));
        }
    }
    for (int x = 0; x < 16807; ++x) {
        int t = x;
        int neg = 0, p = 1;
        for (int k = 0; k < 5; ++k) {
            int d = t % 7;
            DIGITS[x][k] = uint8_t(d);
            neg += ((7 - d) % 7) * p;
            p *= 7;
            t /= 7;
        }
        NEG_TAB[x] = uint16_t(neg);
    }
}

static inline int add7(int a, int b) {
    return int(ADD343[a / 49][b / 49]) * 49 + int(ADD49[a % 49][b % 49]);
}
static inline int sub7(int a, int b) {
    return int(SUB343[a / 49][b / 49]) * 49 + int(SUB49[a % 49][b % 49]);
}
static inline int mul7_vec(int a, int c, int r) {
    int res = 0, p = 1;
    c = (c % 7 + 7) % 7;
    for (int k = 0; k < r; ++k) {
        res += ((int(DIGITS[a][k]) * c) % 7) * p;
        p *= 7;
    }
    return res;
}

// Compute rank over F_7 of a subset of columns (bitmask) of H (r x d)
static int rank_f7(const vector<int>& cols, int r, uint32_t mask) {
    uint8_t M[5][16];
    int nc = 0;
    int d = int(cols.size());
    for (int j = 0; j < d; ++j) {
        if ((mask >> j) & 1u) {
            for (int i = 0; i < r; ++i) M[i][nc] = DIGITS[cols[j]][i];
            nc++;
        }
    }
    int rk = 0;
    static const uint8_t INV7[7] = {0, 1, 4, 5, 2, 3, 6};
    for (int c = 0; c < nc && rk < r; ++c) {
        int piv = -1;
        for (int i = rk; i < r; ++i) {
            if (M[i][c] != 0) { piv = i; break; }
        }
        if (piv < 0) continue;
        if (piv != rk) {
            for (int k = c; k < nc; ++k) swap(M[rk][k], M[piv][k]);
        }
        uint8_t inv = INV7[M[rk][c]];
        for (int k = c; k < nc; ++k) M[rk][k] = uint8_t((M[rk][k] * inv) % 7);
        for (int i = rk + 1; i < r; ++i) {
            uint8_t f = M[i][c];
            if (f == 0) continue;
            for (int k = c; k < nc; ++k) {
                M[i][k] = uint8_t((M[i][k] + 7 - (f * M[rk][k]) % 7) % 7);
            }
        }
        rk++;
    }
    return rk;
}

// Certify full rank r AND strict non-decomposability (irreducible non-product code!)
static bool is_irreducible_full_rank(const vector<int>& cols, int r) {
    int d = int(cols.size());
    uint32_t full = (1u << d) - 1u;
    if (rank_f7(cols, r, full) != r) return false;
    // Check all proper non-empty bipartitions A u B with 0 in A
    uint32_t half = (1u << (d - 1));
    for (uint32_t sub = 1; sub < half; ++sub) {
        uint32_t A = (sub << 1) | 1u;
        if (A == full) continue;
        uint32_t B = full ^ A;
        if (B == 0) continue;
        int rA = rank_f7(cols, r, A);
        if (rA == r) continue;
        int rB = rank_f7(cols, r, B);
        if (rA + rB == r) return false; // Decomposable as direct sum!
    }
    return true;
}

// Fast exact DP for f_d(s) = #{eps in {-1,0,1}^d : H*eps == s mod 7}
static void compute_mult_dp(const vector<int>& cols, int r, vector<uint32_t>& f) {
    int P = POW7[r];
    f.assign(P, 0);
    f[0] = 1;
    vector<uint32_t> nf(P, 0);
    for (int h : cols) {
        int h_hi = h / 49, h_lo = h % 49;
        for (int hi = 0; hi < P / 49; ++hi) {
            int p_hi = int(ADD343[hi][h_hi]) * 49;
            int m_hi = int(SUB343[hi][h_hi]) * 49;
            int base = hi * 49;
            for (int lo = 0; lo < 49; ++lo) {
                uint32_t v = f[base + lo];
                if (!v) continue;
                nf[base + lo] += v;
                nf[p_hi + ADD49[lo][h_lo]] += v;
                nf[m_hi + SUB49[lo][h_lo]] += v;
            }
        }
        f.swap(nf);
        fill(nf.begin(), nf.end(), 0);
    }
}

// Same DP but keeping all d+1 layers for exact unique edge-vector recovery eps(s) when m_H(s) == 1
static void compute_mult_dp_layers(const vector<int>& cols, int r, vector<vector<uint32_t>>& F) {
    int P = POW7[r];
    int d = int(cols.size());
    F.assign(d + 1, vector<uint32_t>(P, 0));
    F[0][0] = 1;
    for (int j = 0; j < d; ++j) {
        int h = cols[j];
        int h_hi = h / 49, h_lo = h % 49;
        const auto& prev = F[j];
        auto& cur = F[j + 1];
        for (int hi = 0; hi < P / 49; ++hi) {
            int p_hi = int(ADD343[hi][h_hi]) * 49;
            int m_hi = int(SUB343[hi][h_hi]) * 49;
            int base = hi * 49;
            for (int lo = 0; lo < 49; ++lo) {
                uint32_t v = prev[base + lo];
                if (!v) continue;
                cur[base + lo] += v;
                cur[p_hi + ADD49[lo][h_lo]] += v;
                cur[m_hi + SUB49[lo][h_lo]] += v;
            }
        }
    }
}

static bool recover_unique_eps(const vector<int>& cols, const vector<vector<uint32_t>>& F, int s, vector<int8_t>& eps) {
    int d = int(cols.size());
    if (F[d][s] != 1) return false;
    eps.assign(d, 0);
    int cur = s;
    for (int j = d - 1; j >= 0; --j) {
        int h = cols[j];
        if (F[j][cur] == 1) {
            eps[j] = 0;
        } else if (F[j][sub7(cur, h)] == 1) {
            eps[j] = +1;
            cur = sub7(cur, h);
        } else if (F[j][add7(cur, h)] == 1) {
            eps[j] = -1;
            cur = add7(cur, h);
        } else {
            return false;
        }
    }
    return cur == 0;
}

// Bit-sliced Tomita/MCS exact maximum clique on complement graph over U_0 (gives exact alpha(Q(H)) - 1!)
struct BitCliqueSolver {
    int n;
    int W;
    vector<uint64_t> adj; // n * W
    vector<int> best_clq;
    vector<int> cur_clq;
    uint64_t nodes = 0;
    uint64_t node_limit = 500000;
    bool proved_exact = true;

    void init(const vector<int>& U0, const vector<uint32_t>& f) {
        n = int(U0.size());
        W = (n + 63) / 64;
        adj.assign(size_t(n) * W, 0ULL);
        for (int i = 0; i < n; ++i) {
            int ui = U0[i];
            uint64_t* row = &adj[size_t(i) * W];
            for (int j = i + 1; j < n; ++j) {
                int diff = sub7(ui, U0[j]);
                if (f[diff] == 0) {
                    row[j >> 6] |= (1ULL << (j & 63));
                    adj[size_t(j) * W + (i >> 6)] |= (1ULL << (i & 63));
                }
            }
        }
        best_clq.clear();
        cur_clq.clear();
        nodes = 0;
        proved_exact = true;
    }

    void expand(const vector<int>& P) {
        if (nodes >= node_limit) { proved_exact = false; return; }
        nodes++;
        int psz = int(P.size());
        if (psz == 0) {
            if (cur_clq.size() > best_clq.size()) best_clq = cur_clq;
            return;
        }
        if (int(cur_clq.size()) + psz <= int(best_clq.size())) return;

        // Greedy sequential coloring for tight upper bound (Tomita MCS)
        // Store ordered vertices and their color classes
        vector<int> order;
        vector<int> colors;
        order.reserve(psz);
        colors.reserve(psz);
        vector<int> rem = P;
        int color = 0;
        vector<int> next_rem;
        next_rem.reserve(psz);
        while (!rem.empty()) {
            color++;
            next_rem.clear();
            // Build independent set of current color
            vector<int> cls;
            for (int v : rem) {
                bool conflict = false;
                const uint64_t* vrow = &adj[size_t(v) * W];
                for (int u : cls) {
                    if ((vrow[u >> 6] >> (u & 63)) & 1ULL) { conflict = true; break; }
                }
                if (!conflict) {
                    cls.push_back(v);
                    order.push_back(v);
                    colors.push_back(color);
                } else {
                    next_rem.push_back(v);
                }
            }
            rem.swap(next_rem);
        }

        for (int idx = psz - 1; idx >= 0; --idx) {
            if (int(cur_clq.size()) + colors[idx] <= int(best_clq.size())) return;
            if (nodes >= node_limit) { proved_exact = false; return; }
            int v = order[idx];
            cur_clq.push_back(v);
            const uint64_t* vrow = &adj[size_t(v) * W];
            vector<int> newP;
            newP.reserve(idx);
            for (int j = 0; j < idx; ++j) {
                int u = order[j];
                if ((vrow[u >> 6] >> (u & 63)) & 1ULL) newP.push_back(u);
            }
            expand(newP);
            cur_clq.pop_back();
        }
    }

    // Solve with fast multi-start greedy warmup + Tomita MCS BnB with adaptive node limit!
    int solve(const vector<int>& U0, uint64_t lim = 150000) {
        if (n == 0) return 1;
        // Adaptive node limit so huge N0 (>3000) graphs never stall for minutes!
        if (n > 4000) lim = min<uint64_t>(lim, 400);
        else if (n > 2000) lim = min<uint64_t>(lim, 2500);
        else if (n > 900) lim = min<uint64_t>(lim, 20000);
        node_limit = lim;
        nodes = 0;
        proved_exact = true;
        best_clq.clear();
        cur_clq.clear();
        // Order vertices by descending degree in complement graph
        vector<pair<int, int>> degs(n);
        for (int i = 0; i < n; ++i) {
            int d = 0;
            const uint64_t* row = &adj[size_t(i) * W];
            for (int w = 0; w < W; ++w) d += __builtin_popcountll(row[w]);
            degs[i] = {d, i};
        }
        sort(degs.begin(), degs.end(), greater<pair<int, int>>());
        // 32 randomized greedy restarts from top-degree vertices for strong instant lower bound!
        mt19937_64 rng(424242ULL + n);
        vector<int> clq;
        clq.reserve(32);
        vector<int> pool;
        pool.reserve(n);
        for (int r = 0; r < 32; ++r) {
            clq.clear();
            int start = (r == 0) ? degs[0].second : degs[rng() % min(n, max(8, n / 4))].second;
            clq.push_back(start);
            pool.clear();
            const uint64_t* srow = &adj[size_t(start) * W];
            for (auto& pr : degs) {
                int u = pr.second;
                if (u != start && ((srow[u >> 6] >> (u & 63)) & 1ULL)) pool.push_back(u);
            }
            while (!pool.empty()) {
                int pick_idx = (r == 0) ? 0 : int(rng() % min<size_t>(pool.size(), 4));
                int v = pool[pick_idx];
                clq.push_back(v);
                const uint64_t* vrow = &adj[size_t(v) * W];
                vector<int> np;
                np.reserve(pool.size());
                for (int u : pool) {
                    if (u != v && ((vrow[u >> 6] >> (u & 63)) & 1ULL)) np.push_back(u);
                }
                pool.swap(np);
            }
            if (clq.size() > best_clq.size()) best_clq = clq;
        }
        if (n > 4500) {
            // For huge N0 graphs, run 256 randomized greedy restarts (beats truncated BnB on huge N0!)
            for (int r = 0; r < 256; ++r) {
                clq.clear();
                int start = degs[rng() % min(n, max(16, n / 2))].second;
                clq.push_back(start);
                pool.clear();
                const uint64_t* srow = &adj[size_t(start) * W];
                for (auto& pr : degs) {
                    int u = pr.second;
                    if (u != start && ((srow[u >> 6] >> (u & 63)) & 1ULL)) pool.push_back(u);
                }
                while (!pool.empty()) {
                    int pick_idx = int(rng() % min<size_t>(pool.size(), 6));
                    int v = pool[pick_idx];
                    clq.push_back(v);
                    const uint64_t* vrow = &adj[size_t(v) * W];
                    vector<int> np;
                    np.reserve(pool.size());
                    for (int u : pool) {
                        if (u != v && ((vrow[u >> 6] >> (u & 63)) & 1ULL)) np.push_back(u);
                    }
                    pool.swap(np);
                }
                if (clq.size() > best_clq.size()) best_clq = clq;
            }
            proved_exact = false;
            return 1 + int(best_clq.size());
        }
        vector<int> P;
        P.reserve(n);
        for (auto& pr : degs) P.push_back(pr.second);
        expand(P);
        return 1 + int(best_clq.size());
    }
};

// Check for Holonomy-Twisted C_21 (m_H=1 triangle) and C_35 (m_H=1 pentagon) upgrades on top of I!
struct HolonomyResult {
    int base_alpha = 0;
    double best_eff_cosets = 0.0;
    string best_type = "pure_quotient";
    vector<int> base_I;
    vector<int> twisted_cluster;
    vector<int> holonomy_vec;
    int twisted_size = 0;
};

static HolonomyResult check_twisted_holonomy(
    const vector<int>& cols, int r, const vector<int>& best_I_synd,
    const vector<vector<uint32_t>>& F
) {
    int d = int(cols.size());
    int P = POW7[r];
    const auto& f = F[d];
    HolonomyResult res;
    res.base_alpha = int(best_I_synd.size());
    res.best_eff_cosets = double(res.base_alpha);
    res.base_I = best_I_synd;

    // 1. Try replacing EACH vertex s_drop in best_I_synd with a holonomy-twisted K_3 (10/7 = 1.42857 cosets!)
    //    Wait: even better, also check replacing 2 vertices with a twisted C_5 (17/7 = 2.42857 cosets)!
    //    For every subset I_sub = best_I \ {s_drop}, find W = common non-neighbors of I_sub!
    for (int drop = 0; drop < int(best_I_synd.size()); ++drop) {
        vector<int> I_sub;
        for (int k = 0; k < int(best_I_synd.size()); ++k) if (k != drop) I_sub.push_back(best_I_synd[k]);
        vector<int> W;
        for (int s = 0; s < P; ++s) {
            bool ok = true;
            for (int a : I_sub) {
                int df = sub7(s, a);
                if (df == 0 || f[df] != 0) { ok = false; break; }
            }
            if (ok) W.push_back(s);
        }
        if (W.size() < 3) continue;
        // Build m_H == 1 adjacency inside W
        int wn = int(W.size());
        vector<vector<int>> adj1(wn);
        for (int i = 0; i < wn; ++i) {
            for (int j = i + 1; j < wn; ++j) {
                if (f[sub7(W[i], W[j])] == 1) {
                    adj1[i].push_back(j);
                    adj1[j].push_back(i);
                }
            }
        }
        // Check EVERY m_H==1 triangle (u, v, w) inside W!
        for (int i = 0; i < wn; ++i) {
            for (int j : adj1[i]) {
                if (j <= i) continue;
                for (int k : adj1[j]) {
                    if (k <= j) continue;
                    if (f[sub7(W[k], W[i])] == 1) {
                        // Compute exact holonomy delta = eps(W[j]-W[i]) + eps(W[k]-W[j]) + eps(W[i]-W[k]) mod 7!
                        vector<int8_t> e1, e2, e3;
                        bool ok1 = recover_unique_eps(cols, F, sub7(W[j], W[i]), e1);
                        bool ok2 = recover_unique_eps(cols, F, sub7(W[k], W[j]), e2);
                        bool ok3 = recover_unique_eps(cols, F, sub7(W[i], W[k]), e3);
                        if (ok1 && ok2 && ok3) {
                            bool nonzero = false;
                            vector<int> delta(d, 0);
                            for (int t = 0; t < d; ++t) {
                                delta[t] = ((int(e1[t]) + int(e2[t]) + int(e3[t])) % 7 + 7) % 7;
                                if (delta[t] != 0) nonzero = true;
                            }
                            if (nonzero) {
                                double eff = double(I_sub.size()) + 10.0 / 7.0;
                                if (eff > res.best_eff_cosets + 1e-9) {
                                    res.best_eff_cosets = eff;
                                    res.best_type = "twisted_C21_triangle";
                                    res.base_I = I_sub;
                                    res.twisted_cluster = {W[i], W[j], W[k]};
                                    res.holonomy_vec = delta;
                                    res.twisted_size = 3;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. Try dropping 2 vertices (if base_alpha >= 2) and searching W for a twisted induced C_5 (17/7 = 2.42857 cosets!)
    //    OR two disjoint twisted K_3's (20/7 = 2.85714 cosets!)
    int nI = int(best_I_synd.size());
    int max_pairs = min(nI * (nI - 1) / 2, 28);
    int pcnt = 0;
    for (int d1 = 0; d1 < nI && pcnt < max_pairs; ++d1) {
        for (int d2 = d1 + 1; d2 < nI && pcnt < max_pairs; ++d2) {
            pcnt++;
            vector<int> I_sub;
            for (int k = 0; k < nI; ++k) if (k != d1 && k != d2) I_sub.push_back(best_I_synd[k]);
            vector<int> W;
            for (int s = 0; s < P; ++s) {
                bool ok = true;
                for (int a : I_sub) {
                    int df = sub7(s, a);
                    if (df == 0 || f[df] != 0) { ok = false; break; }
                }
                if (ok) W.push_back(s);
            }
            int wn = int(W.size());
            if (wn < 5 || wn > 400) continue;
            // Find induced m_H=1 5-cycles in W (chords must have m_H == 0!)
            vector<vector<int>> adj1(wn);
            for (int i = 0; i < wn; ++i) {
                for (int j = i + 1; j < wn; ++j) {
                    if (f[sub7(W[i], W[j])] == 1) {
                        adj1[i].push_back(j);
                        adj1[j].push_back(i);
                    }
                }
            }
            bool found_c5 = false;
            for (int a = 0; a < wn && !found_c5; ++a) {
                for (int b : adj1[a]) {
                    if (b <= a || found_c5) continue;
                    for (int c : adj1[b]) {
                        if (c <= a || c == b || f[sub7(W[c], W[a])] != 0 || found_c5) continue;
                        for (int e : adj1[a]) {
                            if (e <= b || e == c || f[sub7(W[e], W[b])] != 0 || f[sub7(W[e], W[c])] != 0 || found_c5) continue;
                            for (int d_idx : adj1[c]) {
                                if (d_idx <= a || d_idx == b || d_idx == e) continue;
                                if (f[sub7(W[d_idx], W[e])] != 1) continue;
                                if (f[sub7(W[d_idx], W[a])] != 0 || f[sub7(W[d_idx], W[b])] != 0) continue;
                                // Induced m_H=1 C_5: a - b - c - d_idx - e - a!
                                int cyc[5] = {a, b, c, d_idx, e};
                                vector<int> delta(d, 0);
                                bool all_ok = true;
                                for (int t = 0; t < 5; ++t) {
                                    vector<int8_t> ev;
                                    if (!recover_unique_eps(cols, F, sub7(W[cyc[(t+1)%5]], W[cyc[t]]), ev)) {
                                        all_ok = false; break;
                                    }
                                    for (int q = 0; q < d; ++q) delta[q] = (delta[q] + int(ev[q]) + 7) % 7;
                                }
                                if (all_ok) {
                                    bool nz = false;
                                    for (int q = 0; q < d; ++q) if (delta[q] != 0) nz = true;
                                    if (nz) {
                                        double eff = double(I_sub.size()) + 17.0 / 7.0;
                                        if (eff > res.best_eff_cosets + 1e-9) {
                                            res.best_eff_cosets = eff;
                                            res.best_type = "twisted_C35_pentagon";
                                            res.base_I = I_sub;
                                            res.twisted_cluster = {W[a], W[b], W[c], W[d_idx], W[e]};
                                            res.holonomy_vec = delta;
                                            res.twisted_size = 5;
                                            found_c5 = true;
                                            break;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return res;
}

struct CodeRecord {
    int d = 0, r = 0;
    vector<int> cols;
    int N0 = 0, N1 = 0, N2 = 0;
    int alpha_Q = 0;
    bool alpha_exact = false;
    bool irreducible = false;
    vector<int> best_I;
    HolonomyResult holo;
    double best_eff_size = 0.0;
    double best_rate = 0.0;
    string source;
};

static CodeRecord evaluate_code_full(const vector<int>& cols, int r, const string& src, uint64_t bnb_lim = 400000) {
    CodeRecord rec;
    rec.d = int(cols.size());
    rec.r = r;
    rec.cols = cols;
    rec.source = src;
    int P = POW7[r];
    vector<vector<uint32_t>> F;
    compute_mult_dp_layers(cols, r, F);
    const auto& f = F[rec.d];
    if (f[0] != 1) return rec; // not edge-free
    rec.irreducible = is_irreducible_full_rank(cols, r);

    vector<int> U0;
    for (int s = 1; s < P; ++s) {
        if (f[s] == 0) { rec.N0++; U0.push_back(s); }
        else if (f[s] == 1) rec.N1++;
        else if (f[s] == 2) rec.N2++;
    }
    BitCliqueSolver bcs;
    bcs.init(U0, f);
    rec.alpha_Q = bcs.solve(U0, bnb_lim);
    rec.alpha_exact = bcs.proved_exact;
    rec.best_I.push_back(0);
    for (int idx : bcs.best_clq) rec.best_I.push_back(U0[idx]);

    rec.holo = check_twisted_holonomy(cols, r, rec.best_I, F);
    double C_sz = pow(7.0, double(rec.d - r));
    rec.best_eff_size = rec.holo.best_eff_cosets * C_sz;
    rec.best_rate = pow(rec.best_eff_size, 1.0 / double(rec.d));
    return rec;
}

// Fast random edge-free generator via exact incremental zero-set extension!
static bool sample_random_ef_code(int d, int r, mt19937_64& rng, vector<int>& cols, bool require_irred = true) {
    int P = POW7[r];
    cols.clear();
    vector<uint32_t> f(P, 0), nf(P, 0);
    f[0] = 1;
    // Pick first r columns to span F_7^r? Actually pick canonical basis e_0..e_{r-1} ONLY for speed?
    // NO! Wait: any invertible linear transform A in GL(r, F_7) gives an ISOMORPHIC code ker(A*H) = ker(H)!
    // So WLOG the FIRST r independent columns CAN be fixed to the standard basis e_0, ..., e_{r-1}!!
    // WAIT A SECOND! CHECK THAT!
    // Since rank(H) == r, there exist r linearly independent columns; up to coordinate permutation + GL(r, F_7),
    // the first r columns ARE ALWAYS [e_0, e_1, ..., e_{r-1}] = [1, 7, 49, 343, 2401]!!
    // That removes |GL(r, F_7)| = 1.6 * 10^21 redundant gauge symmetries AT ZERO LOSS OF GENERALITY!!
    for (int k = 0; k < r; ++k) {
        int h = POW7[k];
        cols.push_back(h);
        int h_hi = h / 49, h_lo = h % 49;
        fill(nf.begin(), nf.end(), 0);
        for (int hi = 0; hi < P / 49; ++hi) {
            int p_hi = int(ADD343[hi][h_hi]) * 49;
            int m_hi = int(SUB343[hi][h_hi]) * 49;
            int base = hi * 49;
            for (int lo = 0; lo < 49; ++lo) {
                uint32_t v = f[base + lo];
                if (!v) continue;
                nf[base + lo] += v;
                nf[p_hi + ADD49[lo][h_lo]] += v;
                nf[m_hi + SUB49[lo][h_lo]] += v;
            }
        }
        f.swap(nf);
    }
    vector<int> cands;
    cands.reserve(P);
    for (int step = r; step < d; ++step) {
        cands.clear();
        for (int s = 1; s < P; ++s) {
            if (f[s] == 0) cands.push_back(s);
        }
        if (cands.empty()) return false;
        int h = cands[rng() % cands.size()];
        cols.push_back(h);
        int h_hi = h / 49, h_lo = h % 49;
        fill(nf.begin(), nf.end(), 0);
        for (int hi = 0; hi < P / 49; ++hi) {
            int p_hi = int(ADD343[hi][h_hi]) * 49;
            int m_hi = int(SUB343[hi][h_hi]) * 49;
            int base = hi * 49;
            for (int lo = 0; lo < 49; ++lo) {
                uint32_t v = f[base + lo];
                if (!v) continue;
                nf[base + lo] += v;
                nf[p_hi + ADD49[lo][h_lo]] += v;
                nf[m_hi + SUB49[lo][h_lo]] += v;
            }
        }
        f.swap(nf);
    }
    if (f[0] != 1) return false;
    if (require_irred && !is_irreducible_full_rank(cols, r)) return false;
    return true;
}

// Steepest-ascent + SA column-swap optimizer on N0(H) or N0 + gamma*N1!
// Uses the EXACT bit-sparse zero-set formula: for fixed d-1 columns with DP g(s),
// replacing col_idx with v (where g[v]==0) yields N0 = #{s != 0 : g[s]==0 && g[s-v]==0 && g[s+v]==0}!
static vector<int> optimize_code_columns(
    vector<int> cols, int r, int obj_mode, int n_iters, mt19937_64& rng
) {
    // obj_mode: 0 = max N0, 1 = max N0 + 0.35*N1, 2 = max complement-edge density (proxy for alpha(Q))
    int d = int(cols.size());
    int P = POW7[r];
    vector<uint32_t> f, g;
    compute_mult_dp(cols, r, f);
    auto score_from_f = [&](const vector<uint32_t>& fv) -> double {
        int n0 = 0, n1 = 0;
        for (int s = 1; s < P; ++s) {
            if (fv[s] == 0) n0++;
            else if (fv[s] == 1) n1++;
        }
        if (obj_mode == 0) return double(n0);
        if (obj_mode == 1) return double(n0) + 0.35 * double(n1);
        // Mode 2: fast sampled complement-edge density inside U0 (O(1) time even for huge N0!)
        vector<int> U0;
        U0.reserve(n0);
        for (int s = 1; s < P; ++s) if (fv[s] == 0) U0.push_back(s);
        int m = int(U0.size());
        if (m < 2) return double(n0);
        long long hits = 0;
        int samples = 2000;
        uint64_t st = 123456789ULL + m;
        for (int t = 0; t < samples; ++t) {
            st = st * 6364136223846793005ULL + 1442695040888963407ULL;
            int i = int((st >> 33) % m);
            st = st * 6364136223846793005ULL + 1442695040888963407ULL;
            int j = int((st >> 33) % m);
            if (i != j && fv[sub7(U0[i], U0[j])] == 0) hits++;
        }
        double avg_deg = (double(hits) / double(samples)) * double(m - 1);
        return avg_deg * 2.0 + 0.5 * double(n0);
    };

    double cur_sc = score_from_f(f);
    vector<int> best_cols = cols;
    double best_sc = cur_sc;

    vector<int> Z_idx;
    vector<uint8_t> isZ(P), isOne(P);
    Z_idx.reserve(P);

    for (int it = 0; it < n_iters; ++it) {
        // Pick a column to replace (keep first r cols fixed ONLY if desired; actually ANY col can swap as long as rank=r & irreducible!)
        int cidx = int(rng() % d);
        vector<int> sub_cols;
        sub_cols.reserve(d - 1);
        for (int j = 0; j < d; ++j) if (j != cidx) sub_cols.push_back(cols[j]);
        compute_mult_dp(sub_cols, r, g);

        Z_idx.clear();
        for (int s = 0; s < P; ++s) {
            isZ[s] = (g[s] == 0) ? 1 : 0;
            isOne[s] = (g[s] == 1) ? 1 : 0;
            if (s > 0 && g[s] == 0) Z_idx.push_back(s);
        }
        int nz = int(Z_idx.size());
        if (nz == 0) continue;

        // Evaluate candidate columns v in Z_idx (sample up to 150 for fast convergence!)
        int n_eval = min(nz, (obj_mode == 2) ? 90 : 150);
        double step_best_sc = -1e18;
        int step_best_v = cols[cidx];

        // Also keep a top-5 shortlist to pick with SA temperature
        vector<pair<double, int>> cands_scored;
        cands_scored.reserve(n_eval);

        for (int t = 0; t < n_eval; ++t) {
            int v = (n_eval == nz) ? Z_idx[t] : Z_idx[rng() % nz];
            if (v > NEG_TAB[v]) continue; // symmetry v <-> -v gives identical code!
            if (obj_mode == 0) {
                int n0 = 0;
                for (int s : Z_idx) {
                    if (isZ[sub7(s, v)] & isZ[add7(s, v)]) n0++;
                }
                cands_scored.push_back({double(n0), v});
            } else if (obj_mode == 1) {
                int n0 = 0, n1 = 0;
                for (int s = 1; s < P; ++s) {
                    uint32_t tot = g[s] + g[sub7(s, v)] + g[add7(s, v)];
                    if (tot == 0) n0++;
                    else if (tot == 1) n1++;
                }
                cands_scored.push_back({double(n0) + 0.35 * double(n1), v});
            } else {
                // Mode 2: exact n0 filter first, then complement-edge density on top candidates
                int n0 = 0;
                for (int s : Z_idx) {
                    if (isZ[sub7(s, v)] & isZ[add7(s, v)]) n0++;
                }
                cands_scored.push_back({double(n0), v});
            }
        }
        if (cands_scored.empty()) continue;
        sort(cands_scored.begin(), cands_scored.end(), greater<pair<double, int>>());

        int check_top = min(int(cands_scored.size()), (obj_mode == 2) ? 12 : 8);
        double temp = max(0.2, 8.0 * (1.0 - double(it) / double(n_iters)));

        for (int k = 0; k < check_top; ++k) {
            int v = cands_scored[k].second;
            vector<int> trial = cols;
            trial[cidx] = v;
            if (!is_irreducible_full_rank(trial, r)) continue;
            double sc = cands_scored[k].first;
            if (obj_mode == 2) {
                vector<uint32_t> ft;
                compute_mult_dp(trial, r, ft);
                sc = score_from_f(ft);
            }
            if (sc > step_best_sc) {
                step_best_sc = sc;
                step_best_v = v;
            }
        }
        if (step_best_sc > -1e17) {
            bool accept = (step_best_sc >= cur_sc);
            if (!accept) {
                uniform_real_distribution<double> u01(0.0, 1.0);
                if (u01(rng) < exp((step_best_sc - cur_sc) / temp)) accept = true;
            }
            if (accept) {
                cols[cidx] = step_best_v;
                cur_sc = step_best_sc;
                if (cur_sc > best_sc) {
                    best_sc = cur_sc;
                    best_cols = cols;
                }
            }
        }
    }
    return best_cols;
}

// Also build Algebraic / Cyclotomic / Frobenius-Orbit codes in F_{7^r} (irreducible polynomial x^5 + x + 4 or x^5 + 2x + 3 over F_7!)
static vector<vector<int>> generate_cyclotomic_codes_r5(int d) {
    // Irreducible primitive polynomial over F_7 of degree 5:
    // Verify x^5 + x + 4 mod 7? Let's just find a primitive polynomial dynamically at runtime!
    // Multiply element a(x) by x mod p(x) where p(x) = x^5 + c1*x + c0 (or x^5 + c2*x^2 + c1*x + c0).
    // Even simpler: check period of multiplication by x on F_7^5 \ {0} (order == 16806 means primitive!)
    int c0 = 1, c1 = 1, c2 = 0;
    bool found = false;
    vector<int> pow_x(16807, 0);
    for (int a2 = 0; a2 < 7 && !found; ++a2) {
        for (int a1 = 0; a1 < 7 && !found; ++a1) {
            for (int a0 = 1; a0 < 7 && !found; ++a0) {
                // p(x) = x^5 - (a2 x^2 + a1 x + a0) => x^5 = a2 x^2 + a1 x + a0
                int cur[5] = {1, 0, 0, 0, 0};
                int per = 0;
                for (int step = 1; step <= 16806; ++step) {
                    int top = cur[4];
                    cur[4] = cur[3];
                    cur[3] = cur[2];
                    cur[2] = (cur[1] + top * a2) % 7;
                    cur[1] = (cur[0] + top * a1) % 7;
                    cur[0] = (top * a0) % 7;
                    int id = cur[0] + 7*cur[1] + 49*cur[2] + 343*cur[3] + 2401*cur[4];
                    if (id == 1) { per = step; break; }
                }
                if (per == 16806) {
                    c0 = a0; c1 = a1; c2 = a2; found = true;
                }
            }
        }
    }
    vector<vector<int>> res;
    if (!found) return res;
    int cur[5] = {1, 0, 0, 0, 0};
    pow_x[0] = 1;
    for (int step = 1; step < 16806; ++step) {
        int top = cur[4];
        cur[4] = cur[3];
        cur[3] = cur[2];
        cur[2] = (cur[1] + top * c2) % 7;
        cur[1] = (cur[0] + top * c1) % 7;
        cur[0] = (top * c0) % 7;
        pow_x[step] = cur[0] + 7*cur[1] + 49*cur[2] + 343*cur[3] + 2401*cur[4];
    }
    // 1. Cyclic multiplicative subgroups / arithmetic progressions in F_{7^5}^*:
    //    For d=10: 2 Frobenius orbits of size 5: {a, a^7, a^49, a^343, a^2401} U {b, b^7, ...}!
    //    Also single geometric progressions {1, g, g^2, ..., g^{d-1}} (BCH / Reed-Solomon-like cyclic codes!)
    mt19937_64 rng(999123);
    // Test all geometric strides g = x^k for 1 <= k <= 2800 (since -x = x^{8403})
    for (int k = 1; k <= 2800; ++k) {
        vector<int> cols(d);
        for (int j = 0; j < d; ++j) cols[j] = pow_x[(1LL * j * k) % 16806];
        vector<uint32_t> f;
        compute_mult_dp(cols, 5, f);
        if (f[0] == 1 && is_irreducible_full_rank(cols, 5)) {
            res.push_back(cols);
        }
    }
    // If d == 10, also test 5,000 random pairs of Frobenius orbits {x^a, x^{7a}, ...} U {x^b, x^{7b}, ...}
    if (d == 10) {
        for (int t = 0; t < 4000; ++t) {
            int a = 1 + int(rng() % 16805);
            int b = 1 + int(rng() % 16805);
            vector<int> cols(10);
            int pa = a, pb = b;
            for (int j = 0; j < 5; ++j) {
                cols[j] = pow_x[pa];
                cols[5 + j] = pow_x[pb];
                pa = int((1LL * pa * 7) % 16806);
                pb = int((1LL * pb * 7) % 16806);
            }
            vector<uint32_t> f;
            compute_mult_dp(cols, 5, f);
            if (f[0] == 1 && is_irreducible_full_rank(cols, 5)) {
                res.push_back(cols);
            }
        }
    }
    return res;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss;
    oss << "[";
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) oss << ",";
        oss << v[i];
    }
    oss << "]";
    return oss.str();
}

int main() {
    auto t_start = chrono::steady_clock::now();
    init_f7_tables();
    omp_set_num_threads(12);

    cout << "===================================================================================================\n";
    cout << "CYCLE 9 STRIKE 9C-1: HIGH-RATE [d, k]_7 CODES, EXACT QUOTIENTS & TWISTED-HOLONOMY COSET LIFTINGS\n";
    cout << "===================================================================================================\n" << flush;

    const double W26_RATE = 3.258840066218353;

    // -------------------------------------------------------------------------
    // PART 1: EXACT EXTENSION PROFILE d_max(r) FOR r = 3, 4, 5 (Fast Survey)
    // -------------------------------------------------------------------------
    cout << "\n[PART 1] Random Edge-Free & Maximal Extension Survey (r=3,4,5; 12T)...\n" << flush;
    struct TaskCfg { int d, r; int n_rand; int n_opt; int opt_iters; double gate; };
    vector<TaskCfg> cfgs = {
        {8,  4, 4000, 60, 35, 12721.0},    // [8, 4]_7:  |C|=2,401,  |Q|=2,401,  Gate=5.298 cosets
        {9,  5, 3000, 48, 30, 41455.0},    // [9, 4]_7:  |C|=2,401,  |Q|=16,807, Gate=17.266 cosets
        {10, 5, 6000, 96, 35, 135093.0},   // [10, 5]_7: |C|=16,807, |Q|=16,807, Gate=8.038 cosets (MAIN TARGET!)
        {10, 4, 8000, 36, 30, 135093.0},   // [10, 6]_7: |C|=117,649,|Q|=2,401,  Gate=1.148 cosets (DISCOVERED!)
        {11, 5, 6000, 72, 35, 440245.0},   // [11, 6]_7: |C|=117,649,|Q|=16,807, Gate=3.742 cosets
        {12, 5, 6000, 48, 30, 1434686.0},  // [12, 7]_7: |C|=823,543,|Q|=16,807, Gate=1.742 cosets (2 <=> [13,8]_7!)
    };

    // Quick check of d_max(r=3) and d_max(r=4) and d_max(r=5) via greedy random extension!
    for (int r : {3, 4, 5}) {
        int max_d = r;
        int count_by_d[16] = {0};
        #pragma omp parallel for schedule(dynamic, 64) reduction(max:max_d)
        for (int t = 0; t < 2400; ++t) {
            mt19937_64 rng(100000ULL * r + t);
            int P = POW7[r];
            vector<uint32_t> f(P, 0), nf(P, 0);
            f[0] = 1;
            int cur_d = 0;
            for (int k = 0; k < r; ++k) {
                int h = POW7[k];
                int h_hi = h / 49, h_lo = h % 49;
                fill(nf.begin(), nf.end(), 0);
                for (int hi = 0; hi < P / 49; ++hi) {
                    int p_hi = int(ADD343[hi][h_hi]) * 49;
                    int m_hi = int(SUB343[hi][h_hi]) * 49;
                    int base = hi * 49;
                    for (int lo = 0; lo < 49; ++lo) {
                        uint32_t v = f[base + lo];
                        if (!v) continue;
                        nf[base + lo] += v;
                        nf[p_hi + ADD49[lo][h_lo]] += v;
                        nf[m_hi + SUB49[lo][h_lo]] += v;
                    }
                }
                f.swap(nf);
                cur_d++;
            }
            vector<int> cands;
            while (cur_d < 15) {
                cands.clear();
                for (int s = 1; s < P; ++s) if (f[s] == 0) cands.push_back(s);
                if (cands.empty()) break;
                int h = cands[rng() % cands.size()];
                int h_hi = h / 49, h_lo = h % 49;
                fill(nf.begin(), nf.end(), 0);
                for (int hi = 0; hi < P / 49; ++hi) {
                    int p_hi = int(ADD343[hi][h_hi]) * 49;
                    int m_hi = int(SUB343[hi][h_hi]) * 49;
                    int base = hi * 49;
                    for (int lo = 0; lo < 49; ++lo) {
                        uint32_t v = f[base + lo];
                        if (!v) continue;
                        nf[base + lo] += v;
                        nf[p_hi + ADD49[lo][h_lo]] += v;
                        nf[m_hi + SUB49[lo][h_lo]] += v;
                    }
                }
                f.swap(nf);
                cur_d++;
            }
            if (cur_d > max_d) max_d = cur_d;
            #pragma omp atomic
            count_by_d[cur_d]++;
        }
        cout << "  r=" << r << " (|Q|=" << POW7[r] << "): max_d_greedy=" << max_d << " | hist:";
        for (int k = r; k <= max_d; ++k) if (count_by_d[k]) cout << " d=" << k << ":" << count_by_d[k];
        cout << "\n" << flush;
    }

    // -------------------------------------------------------------------------
    // PART 2: MAIN MULTI-FAMILY OPTIMIZATION + EXACT QUOTIENT & HOLONOMY LIFT
    // -------------------------------------------------------------------------
    vector<CodeRecord> best_per_family;
    bool ANY_BREAK = false;
    CodeRecord global_best_rate_rec;

    for (const auto& cfg : cfgs) {
        auto tf0 = chrono::steady_clock::now();
        cout << "\n---------------------------------------------------------------------------------------------------\n";
        cout << "[FAMILY [" << cfg.d << ", " << (cfg.d - cfg.r) << "]_7] (r=" << cfg.r
             << ", |C|=" << (long long)pow(7.0, cfg.d - cfg.r) << ", |Q|=" << POW7[cfg.r]
             << ", Gate>=" << (long long)cfg.gate << ")\n" << flush;

        // 2a. Random irreducible baseline + top-N0 filter
        vector<pair<int, vector<int>>> top_seeds;
        mutex mtx;
        int n_found = 0, n_irred = 0;
        int max_n0_rand = -1;

        #pragma omp parallel for schedule(dynamic, 32)
        for (int t = 0; t < cfg.n_rand; ++t) {
            mt19937_64 rng(777777ULL * cfg.d + 131ULL * cfg.r + t);
            vector<int> cols;
            if (!sample_random_ef_code(cfg.d, cfg.r, rng, cols, false)) continue;
            #pragma omp atomic
            n_found++;
            if (!is_irreducible_full_rank(cols, cfg.r)) continue;
            #pragma omp atomic
            n_irred++;
            vector<uint32_t> f;
            compute_mult_dp(cols, cfg.r, f);
            int n0 = 0;
            int P = POW7[cfg.r];
            for (int s = 1; s < P; ++s) if (f[s] == 0) n0++;
            lock_guard<mutex> lk(mtx);
            if (n0 > max_n0_rand) max_n0_rand = n0;
            if (int(top_seeds.size()) < cfg.n_opt || n0 > top_seeds.back().first) {
                top_seeds.push_back({n0, cols});
                sort(top_seeds.begin(), top_seeds.end(), [](const auto& a, const auto& b){ return a.first > b.first; });
                if (int(top_seeds.size()) > cfg.n_opt) top_seeds.pop_back();
            }
        }
        cout << "  Random survey: found=" << n_found << "/" << cfg.n_rand
             << ", irreducible=" << n_irred << ", max_N0_rand=" << max_n0_rand << "\n" << flush;

        // 2b. Add Algebraic / Cyclotomic / Frobenius-orbit codes for r==5, d==10,11!
        vector<vector<int>> extra_alg;
        if (cfg.r == 5 && (cfg.d == 10 || cfg.d == 11)) {
            extra_alg = generate_cyclotomic_codes_r5(cfg.d);
            cout << "  Algebraic/Cyclotomic/Frobenius irreducible seeds found: " << extra_alg.size() << "\n" << flush;
        }

        // 2c. Multi-objective SA / Steepest-Ascent column optimization across 12 threads!
        vector<pair<string, vector<int>>> candidates;
        // Include top-24 random seeds directly, top-24 algebraic seeds directly, plus n_opt optimized trajectories!
        for (int i = 0; i < min(24, int(top_seeds.size())); ++i)
            candidates.push_back({"rand_topN0", top_seeds[i].second});

        // Sort algebraic seeds by N0 and take top 48
        if (!extra_alg.empty()) {
            vector<pair<int, vector<int>>> alg_sc;
            for (auto& c : extra_alg) {
                vector<uint32_t> f;
                compute_mult_dp(c, cfg.r, f);
                int n0 = 0;
                for (int s = 1; s < POW7[cfg.r]; ++s) if (f[s] == 0) n0++;
                alg_sc.push_back({n0, c});
            }
            sort(alg_sc.begin(), alg_sc.end(), [](const auto& a, const auto& b){ return a.first > b.first; });
            cout << "    -> Algebraic max_N0=" << alg_sc[0].first << "\n" << flush;
            for (int i = 0; i < min(48, int(alg_sc.size())); ++i)
                candidates.push_back({"algebraic_cyc", alg_sc[i].second});
        }

        vector<pair<string, vector<int>>> opt_results(top_seeds.size());
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < int(top_seeds.size()); ++i) {
            mt19937_64 rng(987654321ULL + 1009ULL * cfg.d + i);
            int mode = i % 3; // 0=max N0, 1=max N0+0.35*N1, 2=max comp-edges
            vector<int> opt_c = optimize_code_columns(top_seeds[i].second, cfg.r, mode, cfg.opt_iters, rng);
            string tag = (mode == 0) ? "opt_N0" : ((mode == 1) ? "opt_N0N1" : "opt_compEdge");
            opt_results[i] = {tag, opt_c};
        }
        for (auto& pr : opt_results) if (!pr.second.empty()) candidates.push_back(pr);

        // Deduplicate by sorted columns
        vector<pair<string, vector<int>>> uniq_cands;
        set<vector<int>> seen;
        for (auto& pr : candidates) {
            vector<int> key = pr.second;
            sort(key.begin(), key.end());
            if (seen.insert(key).second) uniq_cands.push_back(pr);
        }

        // 2d. Exact Bit-Sliced Tomita/MCS alpha(Q(H)) + Twisted-Holonomy C_21 / C_35 evaluation!
        CodeRecord fam_best;
        int max_N0_opt = -1, max_alpha_Q = 0;
        double max_eff_cosets = 0.0;
        int n_twisted_gains = 0;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < int(uniq_cands.size()); ++i) {
            uint64_t bnb_lim = (cfg.d == 10 || cfg.d == 11) ? 400000ULL : 200000ULL;
            CodeRecord rec = evaluate_code_full(uniq_cands[i].second, cfg.r, uniq_cands[i].first, bnb_lim);
            if (!rec.irreducible) continue;
            lock_guard<mutex> lk(mtx);
            if (rec.N0 > max_N0_opt) max_N0_opt = rec.N0;
            if (rec.alpha_Q > max_alpha_Q) max_alpha_Q = rec.alpha_Q;
            if (rec.holo.best_eff_cosets > double(rec.alpha_Q) + 1e-6) n_twisted_gains++;
            if (rec.holo.best_eff_cosets > max_eff_cosets + 1e-9 ||
               (fabs(rec.holo.best_eff_cosets - max_eff_cosets) <= 1e-9 && rec.N0 > fam_best.N0)) {
                max_eff_cosets = rec.holo.best_eff_cosets;
                fam_best = rec;
            }
        }

        double dt = chrono::duration<double>(chrono::steady_clock::now() - tf0).count();
        bool breaks = (fam_best.best_eff_size >= cfg.gate - 1e-6);
        if (breaks) ANY_BREAK = true;
        if (fam_best.best_rate > global_best_rate_rec.best_rate) global_best_rate_rec = fam_best;
        best_per_family.push_back(fam_best);

        cout << "  ==> SUMMARY [" << cfg.d << "," << (cfg.d - cfg.r) << "]_7 (" << uniq_cands.size()
             << " uniq irred codes, " << fixed << setprecision(1) << dt << "s):\n";
        cout << "      max_N0=" << max_N0_opt << ", max_alpha(Q)=" << max_alpha_Q
             << " (exact=" << (fam_best.alpha_exact ? "YES" : "CAP") << "), twisted_gains=" << n_twisted_gains << "\n";
        cout << "      BEST: eff_cosets=" << setprecision(5) << fam_best.holo.best_eff_cosets
             << " [" << fam_best.holo.best_type << "] => |S|=" << setprecision(1) << fam_best.best_eff_size
             << " (rate=" << setprecision(8) << fam_best.best_rate
             << " vs W26=" << W26_RATE << ") | BREAKS=" << (breaks ? "YES!!!" : "NO")
             << " | src=" << fam_best.source << "\n" << flush;
    }

    // Write full JSON report!
    double total_sec = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
    ofstream jf("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_highrate_codes_out.json");
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(2) << total_sec << ",\n";
    jf << "  \"any_asymptotic_break\": " << (ANY_BREAK ? "true" : "false") << ",\n";
    jf << "  \"families\": [\n";
    for (size_t i = 0; i < best_per_family.size(); ++i) {
        const auto& r = best_per_family[i];
        jf << "    {\n";
        jf << "      \"d\": " << r.d << ", \"k\": " << (r.d - r.r) << ", \"r\": " << r.r << ",\n";
        jf << "      \"source\": \"" << r.source << "\",\n";
        jf << "      \"irreducible\": " << (r.irreducible ? "true" : "false") << ",\n";
        jf << "      \"cols\": " << vec_to_json(r.cols) << ",\n";
        jf << "      \"N0\": " << r.N0 << ", \"N1\": " << r.N1 << ", \"N2\": " << r.N2 << ",\n";
        jf << "      \"alpha_Q\": " << r.alpha_Q << ", \"alpha_exact\": " << (r.alpha_exact ? "true" : "false") << ",\n";
        jf << "      \"best_I\": " << vec_to_json(r.best_I) << ",\n";
        jf << "      \"holo_type\": \"" << r.holo.best_type << "\",\n";
        jf << "      \"holo_eff_cosets\": " << setprecision(6) << r.holo.best_eff_cosets << ",\n";
        jf << "      \"holo_base_I\": " << vec_to_json(r.holo.base_I) << ",\n";
        jf << "      \"holo_cluster\": " << vec_to_json(r.holo.twisted_cluster) << ",\n";
        jf << "      \"holo_delta\": " << vec_to_json(r.holo.holonomy_vec) << ",\n";
        jf << "      \"best_eff_size\": " << setprecision(2) << r.best_eff_size << ",\n";
        jf << "      \"best_rate\": " << setprecision(10) << r.best_rate << "\n";
        jf << "    }" << (i + 1 < best_per_family.size() ? "," : "") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    jf.close();

    cout << "\nSaved c9_strike9c1_highrate_codes_out.json in " << fixed << setprecision(2) << total_sec << "s.\n" << flush;
    return 0;
}
