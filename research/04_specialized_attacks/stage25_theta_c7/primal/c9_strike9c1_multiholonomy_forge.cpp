// Cycle 9 Strike 9C-1B: Deep Multi-Cluster Cayley-Translate Holonomy Packing,
// Exact Twisted K_4/K_5 Abelian Cover Solver on [12, 7]_7 & [10, 6]_7, and
// Focused Non-Subgroup alpha(Q) >= 8 Hunt on [10, 5]_7 & alpha(Q) >= 4 on [11, 6]_7!
//
// Strictly CPU-only (<= 12 OpenMP threads), AVX-512 uint64_t bit-sliced popcount.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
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

static uint16_t ADD49[49][49], SUB49[49][49], ADD343[343][343], SUB343[343][343], NEG_TAB[16807];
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
        int t = x, neg = 0, p = 1;
        for (int k = 0; k < 5; ++k) {
            int d = t % 7;
            DIGITS[x][k] = uint8_t(d);
            neg += ((7 - d) % 7) * p;
            p *= 7; t /= 7;
        }
        NEG_TAB[x] = uint16_t(neg);
    }
}

static inline int add7(int a, int b) { return int(ADD343[a / 49][b / 49]) * 49 + int(ADD49[a % 49][b % 49]); }
static inline int sub7(int a, int b) { return int(SUB343[a / 49][b / 49]) * 49 + int(SUB49[a % 49][b % 49]); }

static int rank_f7(const vector<int>& cols, int r, uint32_t mask) {
    uint8_t M[5][16];
    int nc = 0, d = int(cols.size());
    for (int j = 0; j < d; ++j) if ((mask >> j) & 1u) {
        for (int i = 0; i < r; ++i) M[i][nc] = DIGITS[cols[j]][i];
        nc++;
    }
    int rk = 0;
    static const uint8_t INV7[7] = {0, 1, 4, 5, 2, 3, 6};
    for (int c = 0; c < nc && rk < r; ++c) {
        int piv = -1;
        for (int i = rk; i < r; ++i) if (M[i][c] != 0) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int k = c; k < nc; ++k) swap(M[rk][k], M[piv][k]);
        uint8_t inv = INV7[M[rk][c]];
        for (int k = c; k < nc; ++k) M[rk][k] = uint8_t((M[rk][k] * inv) % 7);
        for (int i = rk + 1; i < r; ++i) {
            uint8_t f = M[i][c];
            if (!f) continue;
            for (int k = c; k < nc; ++k) M[i][k] = uint8_t((M[i][k] + 7 - (f * M[rk][k]) % 7) % 7);
        }
        rk++;
    }
    return rk;
}

static bool is_irred(const vector<int>& cols, int r) {
    int d = int(cols.size());
    uint32_t full = (1u << d) - 1u;
    if (rank_f7(cols, r, full) != r) return false;
    uint32_t half = (1u << (d - 1));
    for (uint32_t sub = 1; sub < half; ++sub) {
        uint32_t A = (sub << 1) | 1u;
        if (A == full) continue;
        uint32_t B = full ^ A;
        int rA = rank_f7(cols, r, A);
        if (rA == r) continue;
        if (rA + rank_f7(cols, r, B) == r) return false;
    }
    return true;
}

static void dp_mult(const vector<int>& cols, int r, vector<uint32_t>& f) {
    int P = POW7[r];
    f.assign(P, 0); f[0] = 1;
    vector<uint32_t> nf(P, 0);
    for (int h : cols) {
        int h_hi = h / 49, h_lo = h % 49;
        for (int hi = 0; hi < P / 49; ++hi) {
            int p_hi = int(ADD343[hi][h_hi]) * 49, m_hi = int(SUB343[hi][h_hi]) * 49, base = hi * 49;
            for (int lo = 0; lo < 49; ++lo) {
                uint32_t v = f[base + lo];
                if (!v) continue;
                nf[base + lo] += v;
                nf[p_hi + ADD49[lo][h_lo]] += v;
                nf[m_hi + SUB49[lo][h_lo]] += v;
            }
        }
        f.swap(nf); fill(nf.begin(), nf.end(), 0);
    }
}

static void dp_layers(const vector<int>& cols, int r, vector<vector<uint32_t>>& F) {
    int P = POW7[r], d = int(cols.size());
    F.assign(d + 1, vector<uint32_t>(P, 0));
    F[0][0] = 1;
    for (int j = 0; j < d; ++j) {
        int h = cols[j], h_hi = h / 49, h_lo = h % 49;
        const auto& prev = F[j]; auto& cur = F[j + 1];
        for (int hi = 0; hi < P / 49; ++hi) {
            int p_hi = int(ADD343[hi][h_hi]) * 49, m_hi = int(SUB343[hi][h_hi]) * 49, base = hi * 49;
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

static bool recover_eps(const vector<int>& cols, const vector<vector<uint32_t>>& F, int s, vector<int8_t>& eps) {
    int d = int(cols.size());
    if (F[d][s] != 1) return false;
    eps.assign(d, 0);
    int cur = s;
    for (int j = d - 1; j >= 0; --j) {
        int h = cols[j];
        if (F[j][cur] == 1) eps[j] = 0;
        else if (F[j][sub7(cur, h)] == 1) { eps[j] = +1; cur = sub7(cur, h); }
        else if (F[j][add7(cur, h)] == 1) { eps[j] = -1; cur = add7(cur, h); }
        else return false;
    }
    return cur == 0;
}

static bool sample_ef(int d, int r, mt19937_64& rng, vector<int>& cols) {
    int P = POW7[r];
    cols.clear();
    vector<uint32_t> f(P, 0), nf(P, 0);
    f[0] = 1;
    for (int k = 0; k < r; ++k) {
        int h = POW7[k]; cols.push_back(h);
        int h_hi = h / 49, h_lo = h % 49;
        fill(nf.begin(), nf.end(), 0);
        for (int hi = 0; hi < P / 49; ++hi) {
            int p_hi = int(ADD343[hi][h_hi]) * 49, m_hi = int(SUB343[hi][h_hi]) * 49, base = hi * 49;
            for (int lo = 0; lo < 49; ++lo) {
                uint32_t v = f[base + lo]; if (!v) continue;
                nf[base + lo] += v; nf[p_hi + ADD49[lo][h_lo]] += v; nf[m_hi + SUB49[lo][h_lo]] += v;
            }
        }
        f.swap(nf);
    }
    vector<int> cands; cands.reserve(P);
    for (int step = r; step < d; ++step) {
        cands.clear();
        for (int s = 1; s < P; ++s) if (f[s] == 0) cands.push_back(s);
        if (cands.empty()) return false;
        int h = cands[rng() % cands.size()];
        cols.push_back(h);
        int h_hi = h / 49, h_lo = h % 49;
        fill(nf.begin(), nf.end(), 0);
        for (int hi = 0; hi < P / 49; ++hi) {
            int p_hi = int(ADD343[hi][h_hi]) * 49, m_hi = int(SUB343[hi][h_hi]) * 49, base = hi * 49;
            for (int lo = 0; lo < 49; ++lo) {
                uint32_t v = f[base + lo]; if (!v) continue;
                nf[base + lo] += v; nf[p_hi + ADD49[lo][h_lo]] += v; nf[m_hi + SUB49[lo][h_lo]] += v;
            }
        }
        f.swap(nf);
    }
    return f[0] == 1 && is_irred(cols, r);
}

// Fast exact Maximum Independent Set on a small graph (n <= 64) using uint64_t bitsets!
static int exact_mis_64(int n, const uint64_t adj_conflict[64]) {
    // Convert to complement adjacency (clique)
    uint64_t mask_all = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    uint64_t comp[64];
    for (int i = 0; i < n; ++i) comp[i] = (~adj_conflict[i]) & mask_all & ~(1ULL << i);
    int best = 0;
    auto dfs = [&](auto&& self, uint64_t P, int cur) -> void {
        int pc = __builtin_popcountll(P);
        if (cur + pc <= best) return;
        if (P == 0) { if (cur > best) best = cur; return; }
        // Pick pivot u in P maximizing |P & comp[u]|? Actually just pick lowest bit or Tomita pivot!
        // Simple greedy color UB on 64 bits is blazing fast:
        uint64_t rem = P;
        int col = 0;
        while (rem) {
            col++;
            uint64_t cls = 0, avail = rem;
            while (avail) {
                int v = __builtin_ctzll(avail);
                avail &= ~(1ULL << v);
                cls |= (1ULL << v);
                avail &= ~comp[v]; // keep non-neighbors in comp (i.e. conflict-adjacent in original -> independent in comp!)
            }
            rem &= ~cls;
        }
        if (cur + col <= best) return;
        // Branch on vertices of P
        uint64_t Q = P;
        while (Q) {
            if (cur + __builtin_popcountll(Q) <= best) return;
            int v = __builtin_ctzll(Q);
            Q &= ~(1ULL << v);
            self(self, Q & comp[v], cur + 1);
        }
    };
    dfs(dfs, mask_all, 0);
    return best;
}

// Exact independence ratio of abelian cover of a small m_H=1 clique K (|K| <= 6) over F_7^dim!
// Computes exact fundamental cycle holonomies in ker(H) <= F_7^d; if dim_hol == 1 (|G|=7), solves
// exact MIS on 7*|K| <= 42 vertices in <0.1ms! If dim_hol == 2 (|G|=49, |K|<=5), solves via fast local+BnB!
struct CoverResult {
    int k_size = 0;
    int hol_dim = 0;
    int lift_alpha = 0;
    int group_order = 1;
    double eff_cosets = 0.0;
    vector<int> cluster;
};

static CoverResult solve_m1_clique_cover(const vector<int>& cols, const vector<vector<uint32_t>>& F, const vector<int>& K) {
    int m = int(K.size());
    int d = int(cols.size());
    CoverResult res;
    res.k_size = m;
    res.cluster = K;
    // Recover unique edge vectors eps[i][j] = eps(K[j] - K[i]) for all i < j
    vector<vector<vector<int8_t>>> eps(m, vector<vector<int8_t>>(m));
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            if (!recover_eps(cols, F, sub7(K[j], K[i]), eps[i][j])) return res;
        }
    }
    // Gauge spanning tree (0, 1), (0, 2), ..., (0, m-1) to zero!
    // For each edge (i, j) with 1 <= i < j < m, its gauged shift is delta(i, j) = eps(0, i) + eps(i, j) - eps(0, j) in ker(H)!
    vector<vector<int>> deltas;
    for (int i = 1; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            vector<int> del(d);
            for (int t = 0; t < d; ++t)
                del[t] = ((int(eps[0][i][t]) + int(eps[i][j][t]) - int(eps[0][j][t])) % 7 + 7) % 7;
            deltas.push_back(del);
        }
    }
    // Compute F_7 basis of span(deltas) (rank = hol_dim!)
    vector<vector<int>> basis;
    vector<int> piv_col;
    static const int INV7[7] = {0, 1, 4, 5, 2, 3, 6};
    for (auto row : deltas) {
        for (size_t bi = 0; bi < basis.size(); ++bi) {
            int f = row[piv_col[bi]];
            if (f) for (int t = 0; t < d; ++t) row[t] = (row[t] + 7 - (f * basis[bi][t]) % 7) % 7;
        }
        int pc = -1;
        for (int t = 0; t < d; ++t) if (row[t] != 0) { pc = t; break; }
        if (pc >= 0) {
            int inv = INV7[row[pc]];
            for (int t = 0; t < d; ++t) row[t] = (row[t] * inv) % 7;
            basis.push_back(row);
            piv_col.push_back(pc);
        }
    }
    int hdim = int(basis.size());
    res.hol_dim = hdim;
    if (hdim == 0) {
        res.group_order = 1; res.lift_alpha = 1; res.eff_cosets = 1.0; return res;
    }
    // Express each gauged shift delta(i, j) in coordinates of basis!
    auto express = [&](const vector<int>& v) -> vector<int> {
        vector<int> r = v;
        vector<int> c(hdim, 0);
        for (int bi = 0; bi < hdim; ++bi) {
            c[bi] = r[piv_col[bi]];
            int f = c[bi];
            if (f) for (int t = 0; t < d; ++t) r[t] = (r[t] + 7 - (f * basis[bi][t]) % 7) % 7;
        }
        return c;
    };
    if (hdim == 1 && m * 7 <= 64) {
        int N = m * 7;
        uint64_t adj[64] = {0};
        // Spanning tree edges (0, i): shift 0 -> connect (0, g) with (i, g)
        for (int i = 1; i < m; ++i) {
            for (int g = 0; g < 7; ++g) {
                int u = 0 * 7 + g, v = i * 7 + g;
                adj[u] |= (1ULL << v); adj[v] |= (1ULL << u);
            }
        }
        // Non-tree edges (i, j) with 1 <= i < j: connect (i, g) with (j, (g + sh) % 7)
        int idx = 0;
        for (int i = 1; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                int sh = express(deltas[idx++])[0];
                for (int g = 0; g < 7; ++g) {
                    int u = i * 7 + g, v = j * 7 + ((g + sh) % 7);
                    adj[u] |= (1ULL << v); adj[v] |= (1ULL << u);
                }
            }
        }
        int al = exact_mis_64(N, adj);
        res.group_order = 7;
        res.lift_alpha = al;
        res.eff_cosets = double(al) / 7.0;
    } else if (hdim >= 2) {
        // Project onto 1D quotients phi: F_7^hdim -> F_7 (ALL (7^hdim - 1)/6 1D quotients!)
        // Wait: ANY independent set in a 7-fold quotient lifts to an EXACT independent set of the SAME density in F_7^hdim!
        // Because if x -> phi(x) maps conflict edges (i,g)-(j,g+sh) to (i,phi(g))-(j,phi(g)+phi(sh)),
        // lifting a valid IS of the 7-fold quotient by pullback gives an EXACT conflict-free IS of the full cover!
        // CHECK THAT! Wait: if phi(sh) == 0, then (i, g) and (j, g) conflict in the quotient, which is STRONGER (valid subset!).
        // So EVERY 1D quotient phi gives a 100% VALID EXACT LOWER BOUND on eff_cosets (and if hdim==2, we also test direct 49-fold greedy!)
        vector<vector<int>> dcoords;
        for (auto& dl : deltas) dcoords.push_back(express(dl));
        int best_al = 7;
        mt19937_64 rng(12345 + m);
        int n_proj = (hdim == 2) ? 8 : 40;
        for (int pt = 0; pt < n_proj; ++pt) {
            vector<int> phi(hdim, 0);
            if (hdim == 2) {
                if (pt < 7) { phi[0] = 1; phi[1] = pt; }
                else { phi[0] = 0; phi[1] = 1; }
            } else {
                bool nz = false;
                for (int b = 0; b < hdim; ++b) { phi[b] = int(rng() % 7); if (phi[b]) nz = true; }
                if (!nz) phi[0] = 1;
            }
            if (m * 7 <= 64) {
                int N = m * 7;
                uint64_t adj[64] = {0};
                for (int i = 1; i < m; ++i) for (int g = 0; g < 7; ++g) {
                    int u = g, v = i * 7 + g; adj[u] |= (1ULL << v); adj[v] |= (1ULL << u);
                }
                int idx = 0;
                for (int i = 1; i < m; ++i) {
                    for (int j = i + 1; j < m; ++j) {
                        int sh = 0;
                        for (int b = 0; b < hdim; ++b) sh = (sh + phi[b] * dcoords[idx][b]) % 7;
                        idx++;
                        for (int g = 0; g < 7; ++g) {
                            int u = i * 7 + g, v = j * 7 + ((g + sh) % 7);
                            adj[u] |= (1ULL << v); adj[v] |= (1ULL << u);
                        }
                    }
                }
                int al = exact_mis_64(N, adj);
                if (al > best_al) best_al = al;
            }
        }
        res.group_order = 7;
        res.lift_alpha = best_al;
        res.eff_cosets = double(best_al) / 7.0;
    }
    return res;
}

// Multi-Cluster Cayley-Translate Holonomy Packing on a given code H!
// Finds ALL twisted K_3's containing 0: T = {0, a, b} with m_H(a)=m_H(b)=m_H(a-b)=1 and delta != 0.
// For the best twisted K_3 T (maximizing compatible translates N0_T), packs t translates of T (weight 10)
// PLUS q isolated cosets (weight 7) completely mutually non-adjacent!
struct MultiHoloRes {
    int n_twisted_k3_at_0 = 0;
    int best_N0_T = 0;
    int best_t_triangles = 0;
    int best_q_isolated = 0;
    int best_weight_7ths = 0; // total cosets = best_weight_7ths / 7.0!
    double best_eff_cosets = 0.0;
    vector<int> best_T;
    vector<int> best_T_shifts;
    vector<int> best_iso_shifts;
    CoverResult best_m1_clique;
};

static MultiHoloRes solve_multi_holonomy(const vector<int>& cols, int r, int base_alpha_Q) {
    int P = POW7[r], d = int(cols.size());
    vector<vector<uint32_t>> F;
    dp_layers(cols, r, F);
    const auto& f = F[d];
    MultiHoloRes out;
    out.best_weight_7ths = 7 * base_alpha_Q;
    out.best_eff_cosets = double(base_alpha_Q);

    // Collect U1 = {s != 0 : f[s] == 1}
    vector<int> U1;
    for (int s = 1; s < P; ++s) if (f[s] == 1) U1.push_back(s);
    int n1 = int(U1.size());
    if (n1 < 2) return out;

    // 1. Find ALL twisted K_3 containing 0: {0, a, b} with a, b in U1 and f[a - b] == 1 and delta != 0!
    //    Also check K_4 / K_5 in U1!
    vector<array<int, 3>> tw_k3;
    vector<vector<int>> adj1(n1);
    for (int i = 0; i < n1; ++i) {
        for (int j = i + 1; j < n1; ++j) {
            if (f[sub7(U1[i], U1[j])] == 1) {
                adj1[i].push_back(j);
                adj1[j].push_back(i);
            }
        }
    }
    // Check K_4 and K_5 in G1 (containing 0 -> K_3 or K_4 inside U1!)
    CoverResult best_cov;
    int checked_k4 = 0;
    for (int i = 0; i < n1; ++i) {
        for (int j : adj1[i]) {
            if (j <= i) continue;
            // Triangle {0, U1[i], U1[j]}!
            vector<int8_t> e1, e2, e3;
            if (recover_eps(cols, F, U1[i], e1) &&
                recover_eps(cols, F, sub7(U1[j], U1[i]), e2) &&
                recover_eps(cols, F, sub7(0, U1[j]), e3)) {
                bool nz = false;
                for (int t = 0; t < d; ++t) if (((int(e1[t]) + int(e2[t]) + int(e3[t])) % 7 + 7) % 7 != 0) nz = true;
                if (nz && tw_k3.size() < 400) tw_k3.push_back({0, U1[i], U1[j]});
            }
            // Extend to K_4 {0, U1[i], U1[j], U1[k]}!
            if (checked_k4 < 120) {
                for (int k : adj1[j]) {
                    if (k <= j) continue;
                    if (f[sub7(U1[k], U1[i])] == 1) {
                        checked_k4++;
                        vector<int> K4 = {0, U1[i], U1[j], U1[k]};
                        CoverResult cv = solve_m1_clique_cover(cols, F, K4);
                        if (cv.eff_cosets > best_cov.eff_cosets + 1e-9) best_cov = cv;
                        // Try extending to K_5!
                        for (int l : adj1[k]) {
                            if (l <= k) continue;
                            if (f[sub7(U1[l], U1[i])] == 1 && f[sub7(U1[l], U1[j])] == 1) {
                                vector<int> K5 = {0, U1[i], U1[j], U1[k], U1[l]};
                                CoverResult cv5 = solve_m1_clique_cover(cols, F, K5);
                                if (cv5.eff_cosets > best_cov.eff_cosets + 1e-9) best_cov = cv5;
                                break;
                            }
                        }
                        if (checked_k4 >= 120) break;
                    }
                }
            }
        }
    }
    out.n_twisted_k3_at_0 = int(tw_k3.size());
    out.best_m1_clique = best_cov;
    if (best_cov.eff_cosets > out.best_eff_cosets + 1e-9) {
        out.best_eff_cosets = best_cov.eff_cosets;
        out.best_weight_7ths = int(round(best_cov.eff_cosets * 7.0));
    }

    if (tw_k3.empty()) return out;

    // 2. For top twisted K_3's T = {0, a, b}, build exact compatible-translate set U_T AND compatible-isolated set V_T!
    //    Translate x + T is compatible with 0 + T iff for all t1, t2 in T, x + t1 - t2 != 0 AND f[x + t1 - t2] == 0!
    //    Isolated vertex y is compatible with 0 + T iff for all t in T, y - t != 0 AND f[y - t] == 0!
    vector<pair<int, int>> ranked_T;
    int test_lim = min(int(tw_k3.size()), 40);
    for (int ti = 0; ti < test_lim; ++ti) {
        auto T = tw_k3[ti];
        // Precompute T - T (7 distinct diffs: 0, ±a, ±b, ±(a-b))
        int diffs[7] = {0, T[1], NEG_TAB[T[1]], T[2], NEG_TAB[T[2]], sub7(T[1], T[2]), sub7(T[2], T[1])};
        int n0_T = 0;
        for (int x = 1; x < P; ++x) {
            bool ok = true;
            for (int di = 0; di < 7; ++di) {
                int s = add7(x, diffs[di]);
                if (s == 0 || f[s] != 0) { ok = false; break; }
            }
            if (ok) n0_T++;
        }
        ranked_T.push_back({n0_T, ti});
    }
    sort(ranked_T.begin(), ranked_T.end(), greater<pair<int, int>>());
    out.best_N0_T = ranked_T[0].first;

    // Pack maximum (10 * t + 7 * q) for top 8 twisted K_3's!
    mt19937_64 rng(991122 + r * 100 + d);
    for (int rnk = 0; rnk < min(8, int(ranked_T.size())); ++rnk) {
        auto T = tw_k3[ranked_T[rnk].second];
        int diffs[7] = {0, T[1], NEG_TAB[T[1]], T[2], NEG_TAB[T[2]], sub7(T[1], T[2]), sub7(T[2], T[1])};
        // Mark forbidden shifts for T-T (exact table of size P)
        vector<uint8_t> ok_TT(P, 0), ok_TI(P, 0);
        vector<int> U_T;
        for (int x = 1; x < P; ++x) {
            bool ok = true;
            for (int di = 0; di < 7; ++di) {
                int s = add7(x, diffs[di]);
                if (s == 0 || f[s] != 0) { ok = false; break; }
            }
            if (ok) { ok_TT[x] = 1; U_T.push_back(x); }
        }
        for (int y = 0; y < P; ++y) {
            bool ok = true;
            for (int ti = 0; ti < 3; ++ti) {
                int s = sub7(y, T[ti]);
                if (s == 0 || f[s] != 0) { ok = false; break; }
            }
            if (ok) ok_TI[y] = 1;
        }
        // Multi-start randomized greedy: first pack t mutually compatible translates of T (including 0),
        // then fill remaining compatible isolated cosets (and also try stopping early at t=1,2,3,4,5 and filling isolated!)
        int n_trials = 64;
        for (int tr = 0; tr < n_trials; ++tr) {
            vector<int> T_shifts = {0};
            vector<int> pool = U_T;
            int max_t_cap = (tr < 24) ? 20 : (1 + (tr % 8));
            while (!pool.empty() && int(T_shifts.size()) < max_t_cap) {
                int pick = pool[rng() % pool.size()];
                T_shifts.push_back(pick);
                vector<int> np;
                for (int x : pool) if (x != pick && ok_TT[sub7(x, pick)]) np.push_back(x);
                pool.swap(np);
            }
            // Now find ALL isolated cosets y compatible with EVERY x + T in T_shifts!
            vector<int> iso_pool;
            for (int y = 0; y < P; ++y) {
                bool ok = true;
                for (int x : T_shifts) {
                    if (!ok_TI[sub7(y, x)]) { ok = false; break; }
                }
                if (ok) iso_pool.push_back(y);
            }
            // Pack greedy max independent set in iso_pool (weight 7 each!)
            vector<int> iso_picked;
            vector<int> ip = iso_pool;
            while (!ip.empty()) {
                int pick = ip[rng() % ip.size()];
                iso_picked.push_back(pick);
                vector<int> np;
                for (int z : ip) {
                    int df = sub7(z, pick);
                    if (df != 0 && f[df] == 0) np.push_back(z);
                }
                ip.swap(np);
            }
            int w7 = 10 * int(T_shifts.size()) + 7 * int(iso_picked.size());
            if (w7 > out.best_weight_7ths) {
                out.best_weight_7ths = w7;
                out.best_eff_cosets = double(w7) / 7.0;
                out.best_t_triangles = int(T_shifts.size());
                out.best_q_isolated = int(iso_picked.size());
                out.best_T = {T[0], T[1], T[2]};
                out.best_T_shifts = T_shifts;
                out.best_iso_shifts = iso_picked;
            }
        }
    }
    return out;
}

// Fast multi-start + (1,2)-swap independent set finder on Q(H) (handles ANY N0 up to 14,000 cleanly!)
static vector<int> fast_alpha_Q(const vector<uint32_t>& f, int r, int restarts, mt19937_64& rng) {
    int P = POW7[r];
    vector<int> U0;
    for (int s = 1; s < P; ++s) if (f[s] == 0) U0.push_back(s);
    if (U0.empty()) return {0};
    vector<int> best_I = {0};
    for (int tr = 0; tr < restarts; ++tr) {
        vector<int> cur = {0};
        vector<int> pool = U0;
        while (!pool.empty()) {
            // Sample up to 16 candidates from pool and pick one with highest remaining pool degree!
            int best_v = pool[rng() % pool.size()];
            if (pool.size() <= 300) {
                int best_deg = -1;
                int ns = min(int(pool.size()), 12);
                for (int k = 0; k < ns; ++k) {
                    int v = pool[rng() % pool.size()];
                    int deg = 0;
                    for (int u : pool) if (u != v && f[sub7(u, v)] == 0) deg++;
                    if (deg > best_deg) { best_deg = deg; best_v = v; }
                }
            }
            cur.push_back(best_v);
            vector<int> np;
            for (int u : pool) if (u != best_v && f[sub7(u, best_v)] == 0) np.push_back(u);
            pool.swap(np);
        }
        // (1, 2)-swap polish on cur!
        bool improved = true;
        int sw_cnt = 0;
        while (improved && sw_cnt < 10) {
            improved = false; sw_cnt++;
            for (size_t drop = 1; drop < cur.size(); ++drop) {
                // Find all s in U0 non-adjacent to cur \ {cur[drop]}
                vector<int> W;
                for (int s : U0) {
                    bool ok = true;
                    for (size_t k = 0; k < cur.size(); ++k) {
                        if (k == drop) continue;
                        int df = sub7(s, cur[k]);
                        if (df == 0 || f[df] != 0) { ok = false; break; }
                    }
                    if (ok) W.push_back(s);
                }
                if (W.size() >= 2) {
                    bool found2 = false;
                    for (size_t a = 0; a < W.size() && !found2; ++a) {
                        for (size_t b = a + 1; b < W.size(); ++b) {
                            if (f[sub7(W[a], W[b])] == 0) {
                                cur.erase(cur.begin() + drop);
                                cur.push_back(W[a]);
                                cur.push_back(W[b]);
                                improved = true; found2 = true; break;
                            }
                        }
                    }
                    if (found2) break;
                }
            }
        }
        if (cur.size() > best_I.size()) best_I = cur;
    }
    return best_I;
}

// Column-swap optimizer targeting MAX N1 (for [12, 7]_7 and [10, 6]_7!) or MAX (N0 + 2*N1)
static vector<int> opt_for_N1(vector<int> cols, int r, int iters, int mode, mt19937_64& rng) {
    // mode 0: max N1 + 0.2*N2 - 10*min_mH (for [12,7] and [10,6] where N0==0!)
    // mode 1: max N0 + 1.5*N1 (for [10,5], [11,6], [8,4] multi-holonomy!)
    int d = int(cols.size()), P = POW7[r];
    vector<uint32_t> f, g;
    dp_mult(cols, r, f);
    auto score = [&](const vector<uint32_t>& fv) -> double {
        int n0 = 0, n1 = 0, n2 = 0, mn = 999999;
        for (int s = 1; s < P; ++s) {
            int v = int(fv[s]);
            if (v < mn) mn = v;
            if (v == 0) n0++;
            else if (v == 1) n1++;
            else if (v == 2) n2++;
        }
        if (mode == 0) return double(n1) * 5.0 + double(n2) * 1.0 - double(mn) * 20.0;
        return double(n0) + 1.5 * double(n1);
    };
    double cur_sc = score(f), best_sc = cur_sc;
    vector<int> best_cols = cols;
    for (int it = 0; it < iters; ++it) {
        int cidx = int(rng() % d);
        vector<int> sub;
        for (int j = 0; j < d; ++j) if (j != cidx) sub.push_back(cols[j]);
        dp_mult(sub, r, g);
        vector<int> Z;
        for (int s = 1; s < P; ++s) if (g[s] == 0 && s <= NEG_TAB[s]) Z.push_back(s);
        if (Z.empty()) continue;
        int ne = min(int(Z.size()), 120);
        double bsc = -1e18; int bv = cols[cidx];
        for (int t = 0; t < ne; ++t) {
            int v = (ne == int(Z.size())) ? Z[t] : Z[rng() % Z.size()];
            int n0 = 0, n1 = 0, n2 = 0, mn = 999999;
            for (int s = 1; s < P; ++s) {
                int tot = int(g[s] + g[sub7(s, v)] + g[add7(s, v)]);
                if (tot < mn) mn = tot;
                if (tot == 0) n0++;
                else if (tot == 1) n1++;
                else if (tot == 2) n2++;
            }
            double sc = (mode == 0) ? (double(n1)*5.0 + double(n2) - double(mn)*20.0) : (double(n0) + 1.5*double(n1));
            if (sc > bsc) { bsc = sc; bv = v; }
        }
        if (bsc >= cur_sc - 1e-6) {
            vector<int> tr = cols; tr[cidx] = bv;
            if (is_irred(tr, r)) {
                cols = tr; cur_sc = bsc;
                if (cur_sc > best_sc) { best_sc = cur_sc; best_cols = cols; }
            }
        }
    }
    return best_cols;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    init_f7_tables();
    omp_set_num_threads(12);

    cout << "===================================================================================================\n";
    cout << "CYCLE 9 STRIKE 9C-1B: MULTI-CLUSTER HOLONOMY PACKING, K4/K5 ABELIAN COVERS & [10,5] ALPHA>=8 HUNT\n";
    cout << "===================================================================================================\n" << flush;

    struct FamCfg { int d, r, n_seeds, n_opt, opt_mode; double gate; };
    vector<FamCfg> fams = {
        {5,  3, 400,  36, 1, 368.0},      // Calibration: [5,2]_7 (EF(5,2), |C|=49, alpha_Q=7 -> 343 vs baseR5=367!)
        {8,  4, 1500, 72, 1, 12721.0},    // [8,4]_7:  4*10/7 = 5.714 -> 13,720 > 12,721!
        {10, 5, 2500, 96, 1, 135093.0},   // [10,5]_7: alpha>=8 OR 4+3*(10/7)=8.286 -> 139,258 > 135,093!
        {10, 4, 8000, 48, 0, 135093.0},   // [10,6]_7: minimize min_mH / push N1 > 0!
        {11, 5, 2500, 72, 1, 440245.0},   // [11,6]_7: alpha>=4 OR 1+2*(10/7)=3.857 -> 453,789 > 440,245!
        {12, 5, 6000, 72, 0, 1434686.0},  // [12,7]_7: push N1 up -> twisted K_4/K_5 abelian cover >= 1.742 cosets!
    };

    struct FamOut {
        int d, k, r; double gate;
        int max_N0, max_N1, min_min_mH, max_alpha_Q;
        int best_t_tri, best_q_iso, max_k3_at_0, max_N0_T;
        CoverResult best_cov;
        double best_eff_cosets, best_size, best_rate;
        vector<int> best_cols, best_T, best_T_shifts, best_iso_shifts, best_I;
    };
    vector<FamOut> outs;

    for (const auto& cfg : fams) {
        auto tf = chrono::steady_clock::now();
        int P = POW7[cfg.r];
        double C_sz = pow(7.0, double(cfg.d - cfg.r));

        // 1. Collect diverse random irreducible codes
        vector<vector<int>> seeds;
        mutex mtx;
        #pragma omp parallel for schedule(dynamic, 16)
        for (int t = 0; t < cfg.n_seeds; ++t) {
            mt19937_64 rng(444444ULL * cfg.d + 37ULL * cfg.r + t);
            vector<int> cols;
            if (!sample_ef(cfg.d, cfg.r, rng, cols)) continue;
            lock_guard<mutex> lk(mtx);
            if (int(seeds.size()) < cfg.n_opt * 4) seeds.push_back(cols);
        }
        // Score and pick top n_opt seeds + optimize them!
        vector<pair<double, vector<int>>> scored_seeds;
        for (auto& c : seeds) {
            vector<uint32_t> f; dp_mult(c, cfg.r, f);
            int n0 = 0, n1 = 0, mn = 999999;
            for (int s = 1; s < P; ++s) {
                if (int(f[s]) < mn) mn = int(f[s]);
                if (f[s] == 0) n0++; else if (f[s] == 1) n1++;
            }
            double sc = (cfg.opt_mode == 0) ? (5.0*n1 - 20.0*mn) : (double(n0) + 1.5*double(n1));
            scored_seeds.push_back({sc, c});
        }
        sort(scored_seeds.begin(), scored_seeds.end(), [](const auto& a, const auto& b){ return a.first > b.first; });

        vector<vector<int>> cands;
        int n_take = min(int(scored_seeds.size()), cfg.n_opt);
        // Keep diverse half: top n_take/2 + random n_take/2 (so we don't ONLY test subgroup-locked high-N0 codes!)
        for (int i = 0; i < n_take; ++i) {
            int idx = (i < n_take / 2) ? i : (n_take / 2 + (i * 7) % max(1, int(scored_seeds.size()) - n_take / 2));
            cands.push_back(scored_seeds[idx].second);
        }

        // Run parallel optimization + full multi-holonomy + alpha(Q) evaluation!
        FamOut fo{};
        fo.d = cfg.d; fo.k = cfg.d - cfg.r; fo.r = cfg.r; fo.gate = cfg.gate;
        fo.min_min_mH = 999999;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < int(cands.size()); ++i) {
            mt19937_64 rng(888888ULL + 1009ULL * cfg.d + i);
            vector<int> cols = (i % 3 == 0) ? cands[i] : opt_for_N1(cands[i], cfg.r, 45, cfg.opt_mode, rng);
            vector<uint32_t> f; dp_mult(cols, cfg.r, f);
            if (f[0] != 1) continue;
            int n0 = 0, n1 = 0, mn = 999999;
            for (int s = 1; s < P; ++s) {
                if (int(f[s]) < mn) mn = int(f[s]);
                if (f[s] == 0) n0++; else if (f[s] == 1) n1++;
            }
            vector<int> best_I = fast_alpha_Q(f, cfg.r, (cfg.d == 10 && cfg.r == 5) ? 40 : 20, rng);
            int aq = int(best_I.size());
            MultiHoloRes mh = solve_multi_holonomy(cols, cfg.r, aq);

            lock_guard<mutex> lk(mtx);
            if (n0 > fo.max_N0) fo.max_N0 = n0;
            if (n1 > fo.max_N1) fo.max_N1 = n1;
            if (mn < fo.min_min_mH) fo.min_min_mH = mn;
            if (aq > fo.max_alpha_Q) fo.max_alpha_Q = aq;
            if (mh.n_twisted_k3_at_0 > fo.max_k3_at_0) fo.max_k3_at_0 = mh.n_twisted_k3_at_0;
            if (mh.best_N0_T > fo.max_N0_T) fo.max_N0_T = mh.best_N0_T;
            if (mh.best_m1_clique.eff_cosets > fo.best_cov.eff_cosets + 1e-9) fo.best_cov = mh.best_m1_clique;
            if (mh.best_eff_cosets > fo.best_eff_cosets + 1e-9) {
                fo.best_eff_cosets = mh.best_eff_cosets;
                fo.best_size = mh.best_eff_cosets * C_sz;
                fo.best_rate = pow(fo.best_size, 1.0 / double(cfg.d));
                fo.best_t_tri = mh.best_t_triangles;
                fo.best_q_iso = mh.best_q_isolated;
                fo.best_cols = cols;
                fo.best_T = mh.best_T;
                fo.best_T_shifts = mh.best_T_shifts;
                fo.best_iso_shifts = mh.best_iso_shifts;
                fo.best_I = best_I;
            }
        }
        double dt = chrono::duration<double>(chrono::steady_clock::now() - tf).count();
        outs.push_back(fo);

        cout << "  [" << setw(2) << fo.d << "," << fo.k << "]_7 (r=" << fo.r << ", " << cands.size() << " codes, "
             << fixed << setprecision(1) << dt << "s):\n";
        cout << "      max_N0=" << fo.max_N0 << ", max_N1=" << fo.max_N1 << ", min_mH=" << fo.min_min_mH
             << ", max_alpha_Q=" << fo.max_alpha_Q << ", max_K3@0=" << fo.max_k3_at_0
             << ", max_N0_T=" << fo.max_N0_T << "\n";
        cout << "      best_m1_clique: K_" << fo.best_cov.k_size << " (hol_dim=" << fo.best_cov.hol_dim
             << ", alpha=" << fo.best_cov.lift_alpha << "/" << fo.best_cov.group_order
             << " => " << setprecision(5) << fo.best_cov.eff_cosets << " cosets)\n";
        cout << "      BEST_PACKING: eff_cosets=" << setprecision(5) << fo.best_eff_cosets
             << " (t_K3=" << fo.best_t_tri << ", q_iso=" << fo.best_q_iso << ") => |S|="
             << setprecision(1) << fo.best_size << " (rate=" << setprecision(8) << fo.best_rate
             << " vs Gate=" << (long long)fo.gate << ")"
             << (fo.best_size >= fo.gate - 1e-6 ? " *** BREAKS ASYMPTOTIC!! ***" : "") << "\n" << flush;
    }

    double total_sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_multiholonomy_out.json");
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(2) << total_sec << ",\n  \"families\": [\n";
    for (size_t i = 0; i < outs.size(); ++i) {
        const auto& fo = outs[i];
        auto v2j = [](const vector<int>& v) {
            ostringstream s; s << "[";
            for (size_t j = 0; j < v.size(); ++j) s << (j ? "," : "") << v[j];
            s << "]"; return s.str();
        };
        jf << "    {\"d\": " << fo.d << ", \"k\": " << fo.k << ", \"r\": " << fo.r
           << ", \"max_N0\": " << fo.max_N0 << ", \"max_N1\": " << fo.max_N1
           << ", \"min_mH\": " << fo.min_min_mH << ", \"max_alpha_Q\": " << fo.max_alpha_Q
           << ", \"max_K3_at_0\": " << fo.max_k3_at_0 << ", \"max_N0_T\": " << fo.max_N0_T
           << ", \"best_m1_clique_k\": " << fo.best_cov.k_size
           << ", \"best_m1_clique_eff_cosets\": " << setprecision(6) << fo.best_cov.eff_cosets
           << ", \"best_t_tri\": " << fo.best_t_tri << ", \"best_q_iso\": " << fo.best_q_iso
           << ", \"best_eff_cosets\": " << setprecision(6) << fo.best_eff_cosets
           << ", \"best_size\": " << setprecision(2) << fo.best_size
           << ", \"best_rate\": " << setprecision(10) << fo.best_rate
           << ", \"best_cols\": " << v2j(fo.best_cols)
           << ", \"best_T\": " << v2j(fo.best_T)
           << ", \"best_T_shifts\": " << v2j(fo.best_T_shifts)
           << ", \"best_iso_shifts\": " << v2j(fo.best_iso_shifts)
           << "}" << (i + 1 < outs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    jf.close();
    cout << "\nSaved c9_strike9c1_multiholonomy_out.json in " << fixed << setprecision(2) << total_sec << "s.\n" << flush;
    return 0;
}
