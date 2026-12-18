// Cycle 9 Strike 9C-1D: 100%-Exact-Irreducible (sub=0 fixed!) High-Rate [d, k]_7 Forge:
//   1. Direct alpha(Q(H)) + Multi-Holonomy (t*K_3 + q*iso + K_4/K_5/C_5) on genuinely irreducible
//      [8,4]_7, [10,5]_7, [11,6]_7, [12,7]_7 (r=4,5)!
//   2. Product-Breaking Irreducible Shears of EF(5,2) + EF(5,2) -> [10,4]_7 (49 -> 57+?),
//      [6,3] + [6,3] -> [12,6]_7 (9 -> 13+?), and direct N0/N1 optimization on [13,7]_7, [14,8]_7 (r=6)!
//
// Strictly CPU-only (<= 12 OpenMP threads), exact F_7^6 arithmetic via split base-343 tables.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static uint16_t ADD343[343][343], SUB343[343][343];
static int32_t NEG6[117649];
static uint8_t DIG6[117649][6];
static int POW7[7] = {1, 7, 49, 343, 2401, 16807, 117649};

static void init_f7_r6() {
    for (int a = 0; a < 343; ++a) {
        int a0 = a % 7, a1 = (a / 7) % 7, a2 = a / 49;
        for (int b = 0; b < 343; ++b) {
            int b0 = b % 7, b1 = (b / 7) % 7, b2 = b / 49;
            ADD343[a][b] = uint16_t(((a0 + b0) % 7) + 7 * ((a1 + b1) % 7) + 49 * ((a2 + b2) % 7));
            SUB343[a][b] = uint16_t(((a0 - b0 + 7) % 7) + 7 * ((a1 - b1 + 7) % 7) + 49 * ((a2 - b2 + 7) % 7));
        }
    }
    for (int x = 0; x < 117649; ++x) {
        int t = x, neg = 0, p = 1;
        for (int k = 0; k < 6; ++k) {
            int d = t % 7;
            DIG6[x][k] = uint8_t(d);
            neg += ((7 - d) % 7) * p;
            p *= 7; t /= 7;
        }
        NEG6[x] = neg;
    }
}

static inline int add6(int a, int b) {
    return int(ADD343[a / 343][b / 343]) * 343 + int(ADD343[a % 343][b % 343]);
}
static inline int sub6(int a, int b) {
    return int(SUB343[a / 343][b / 343]) * 343 + int(SUB343[a % 343][b % 343]);
}
static inline int pack_vec(const vector<int>& v) {
    int s = 0, p = 1;
    for (int x : v) { s += ((x % 7 + 7) % 7) * p; p *= 7; }
    return s;
}

static int rank_f7(const vector<int>& cols, int r, uint32_t mask) {
    uint8_t M[6][18];
    int nc = 0, d = int(cols.size());
    for (int j = 0; j < d; ++j) if ((mask >> j) & 1u) {
        for (int i = 0; i < r; ++i) M[i][nc] = DIG6[cols[j]][i];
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

// 100% EXACT IRREDUCIBILITY CHECK (sub starts at 0 so A = {0} vs B = {1..d-1} IS CHECKED!)
static bool is_strictly_irred(const vector<int>& cols, int r) {
    int d = int(cols.size());
    uint32_t full = (1u << d) - 1u;
    if (rank_f7(cols, r, full) != r) return false;
    uint32_t half = (1u << (d - 1));
    for (uint32_t sub = 0; sub < half; ++sub) {
        uint32_t A = (sub << 1) | 1u;
        if (A == full) continue;
        uint32_t B = full ^ A;
        int rA = rank_f7(cols, r, A);
        if (rA == r) continue;
        if (rA + rank_f7(cols, r, B) == r) return false;
    }
    return true;
}

static void dp_step(const vector<uint32_t>& prev, vector<uint32_t>& cur, int h, int P) {
    fill(cur.begin(), cur.end(), 0);
    int h_hi = h / 343, h_lo = h % 343;
    int n_hi = P / 343;
    for (int hi = 0; hi < n_hi; ++hi) {
        int p_hi = int(ADD343[hi][h_hi]) * 343;
        int m_hi = int(SUB343[hi][h_hi]) * 343;
        int base = hi * 343;
        for (int lo = 0; lo < 343; ++lo) {
            uint32_t v = prev[base + lo];
            if (!v) continue;
            cur[base + lo] += v;
            cur[p_hi + ADD343[lo][h_lo]] += v;
            cur[m_hi + SUB343[lo][h_lo]] += v;
        }
    }
}

static void dp_mult(const vector<int>& cols, int r, vector<uint32_t>& f) {
    int P = POW7[r];
    f.assign(P, 0); f[0] = 1;
    vector<uint32_t> nf(P, 0);
    for (int h : cols) { dp_step(f, nf, h, P); f.swap(nf); }
}

static void dp_layers(const vector<int>& cols, int r, vector<vector<uint32_t>>& F) {
    int P = POW7[r], d = int(cols.size());
    F.assign(d + 1, vector<uint32_t>(P, 0));
    F[0][0] = 1;
    for (int j = 0; j < d; ++j) dp_step(F[j], F[j + 1], cols[j], P);
}

static bool recover_eps(const vector<int>& cols, const vector<vector<uint32_t>>& F, int s, vector<int8_t>& eps) {
    int d = int(cols.size());
    if (F[d][s] != 1) return false;
    eps.assign(d, 0);
    int cur = s;
    for (int j = d - 1; j >= 0; --j) {
        int h = cols[j];
        if (F[j][cur] == 1) eps[j] = 0;
        else if (F[j][sub6(cur, h)] == 1) { eps[j] = +1; cur = sub6(cur, h); }
        else if (F[j][add6(cur, h)] == 1) { eps[j] = -1; cur = add6(cur, h); }
        else return false;
    }
    return cur == 0;
}

static bool sample_ef_strict(int d, int r, mt19937_64& rng, vector<int>& cols) {
    int P = POW7[r];
    cols.clear();
    vector<uint32_t> f(P, 0), nf(P, 0);
    f[0] = 1;
    for (int k = 0; k < r; ++k) {
        int h = POW7[k]; cols.push_back(h);
        dp_step(f, nf, h, P); f.swap(nf);
    }
    vector<int> cands; cands.reserve(P);
    for (int step = r; step < d; ++step) {
        cands.clear();
        for (int s = 1; s < P; ++s) if (f[s] == 0) cands.push_back(s);
        if (cands.empty()) return false;
        int h = cands[rng() % cands.size()];
        cols.push_back(h);
        dp_step(f, nf, h, P); f.swap(nf);
    }
    return f[0] == 1 && is_strictly_irred(cols, r);
}

// Fast Bit-Sliced Exact Tomita BnB for U0 (when |U0| <= 2,500) + multi-start (1,2)-swap for larger U0!
static pair<vector<int>, bool> solve_alpha_Q_strong(const vector<uint32_t>& f, int r, mt19937_64& rng, bool do_bnb = true) {
    int P = POW7[r];
    vector<int> U0;
    for (int s = 1; s < P; ++s) if (f[s] == 0) U0.push_back(s);
    int n = int(U0.size());
    if (n == 0) return {{0}, true};

    // Fast multi-start degree-biased greedy + (1,2)-swap!
    vector<int> best_I = {0};
    int restarts = (n <= 3000) ? 24 : 32;
    for (int tr = 0; tr < restarts; ++tr) {
        vector<int> cur = {0};
        vector<int> pool = U0;
        while (!pool.empty()) {
            int pick = pool[rng() % pool.size()];
            if (pool.size() <= 600) {
                int best_d = -1, ns = min(int(pool.size()), 14);
                for (int k = 0; k < ns; ++k) {
                    int v = pool[rng() % pool.size()];
                    int deg = 0;
                    for (int u : pool) if (u != v && f[sub6(u, v)] == 0) deg++;
                    if (deg > best_d) { best_d = deg; pick = v; }
                }
            }
            cur.push_back(pick);
            vector<int> np;
            for (int u : pool) if (u != pick && f[sub6(u, pick)] == 0) np.push_back(u);
            pool.swap(np);
        }
        // (1,2)-swap polish
        if (n <= 15000 && cur.size() <= 70) {
            bool imp = true; int it = 0;
            while (imp && it < 8) {
                imp = false; it++;
                for (size_t drop = 1; drop < cur.size(); ++drop) {
                    vector<int> W;
                    for (int s : U0) {
                        bool ok = true;
                        for (size_t k = 0; k < cur.size(); ++k) if (k != drop) {
                            int df = sub6(s, cur[k]);
                            if (df == 0 || f[df] != 0) { ok = false; break; }
                        }
                        if (ok) { W.push_back(s); if (W.size() > 400) break; }
                    }
                    bool found = false;
                    for (size_t a = 0; a < W.size() && !found; ++a)
                        for (size_t b = a + 1; b < W.size(); ++b)
                            if (f[sub6(W[a], W[b])] == 0) {
                                cur.erase(cur.begin() + drop);
                                cur.push_back(W[a]); cur.push_back(W[b]);
                                imp = true; found = true; break;
                            }
                    if (found) break;
                }
            }
        }
        if (cur.size() > best_I.size()) best_I = cur;
    }

    if (!do_bnb || n > 2400) return {best_I, false};

    // Exact Bit-Sliced Tomita BnB seeded with best_I!
    int W = (n + 63) / 64;
    vector<uint64_t> adj(size_t(n) * W, 0ULL);
    for (int i = 0; i < n; ++i) {
        int ui = U0[i];
        for (int j = i + 1; j < n; ++j) {
            if (f[sub6(ui, U0[j])] == 0) {
                adj[size_t(i) * W + (j >> 6)] |= (1ULL << (j & 63));
                adj[size_t(j) * W + (i >> 6)] |= (1ULL << (i & 63));
            }
        }
    }
    vector<int> best_clq;
    // Map best_I \ {0} to indices in U0
    for (size_t k = 1; k < best_I.size(); ++k) {
        auto it = lower_bound(U0.begin(), U0.end(), best_I[k]);
        if (it != U0.end() && *it == best_I[k]) best_clq.push_back(int(it - U0.begin()));
    }
    vector<int> cur_clq;
    uint64_t nodes = 0, lim = (n <= 800) ? 150000ULL : 12000ULL;
    bool exact = true;
    auto expand = [&](auto&& self, const vector<int>& Pv) -> void {
        if (nodes >= lim) { exact = false; return; }
        nodes++;
        int psz = int(Pv.size());
        if (psz == 0) { if (cur_clq.size() > best_clq.size()) best_clq = cur_clq; return; }
        if (int(cur_clq.size()) + psz <= int(best_clq.size())) return;
        vector<int> order, colors, rem = Pv, next_rem;
        order.reserve(psz); colors.reserve(psz); next_rem.reserve(psz);
        int col = 0;
        while (!rem.empty()) {
            col++; next_rem.clear();
            vector<int> cls;
            for (int v : rem) {
                bool conf = false;
                const uint64_t* vr = &adj[size_t(v) * W];
                for (int u : cls) if ((vr[u >> 6] >> (u & 63)) & 1ULL) { conf = true; break; }
                if (!conf) { cls.push_back(v); order.push_back(v); colors.push_back(col); }
                else next_rem.push_back(v);
            }
            rem.swap(next_rem);
        }
        for (int idx = psz - 1; idx >= 0; --idx) {
            if (int(cur_clq.size()) + colors[idx] <= int(best_clq.size())) return;
            if (nodes >= lim) { exact = false; return; }
            int v = order[idx];
            cur_clq.push_back(v);
            const uint64_t* vr = &adj[size_t(v) * W];
            vector<int> nP; nP.reserve(idx);
            for (int j = 0; j < idx; ++j) {
                int u = order[j];
                if ((vr[u >> 6] >> (u & 63)) & 1ULL) nP.push_back(u);
            }
            self(self, nP);
            cur_clq.pop_back();
        }
    };
    vector<pair<int, int>> degs(n);
    for (int i = 0; i < n; ++i) {
        int d = 0;
        for (int w = 0; w < W; ++w) d += __builtin_popcountll(adj[size_t(i)*W + w]);
        degs[i] = {d, i};
    }
    sort(degs.begin(), degs.end(), greater<pair<int,int>>());
    vector<int> P0; P0.reserve(n);
    for (auto& pr : degs) P0.push_back(pr.second);
    expand(expand, P0);
    vector<int> final_I = {0};
    for (int idx : best_clq) final_I.push_back(U0[idx]);
    return {final_I, exact};
}

// Multi-holonomy check: pack t disjoint translates of twisted K_3 (weight 10/7) + q isolated cosets (weight 7/7)
static tuple<int, int, int, vector<int>> check_multi_k3(const vector<int>& cols, int r, int base_alpha, mt19937_64& rng) {
    int P = POW7[r], d = int(cols.size());
    vector<vector<uint32_t>> F;
    dp_layers(cols, r, F);
    const auto& f = F[d];
    vector<int> U1;
    for (int s = 1; s < P; ++s) if (f[s] == 1) { U1.push_back(s); if (U1.size() >= 2500) break; }
    int best_w7 = 7 * base_alpha, best_t = 0, best_q = base_alpha;
    vector<int> best_T;
    int n1 = int(U1.size());
    if (n1 < 2) return {best_w7, best_t, best_q, best_T};

    // Find up to 30 twisted K_3 containing 0
    vector<array<int, 3>> tw_k3;
    int lim1 = min(n1, 400);
    for (int i = 0; i < lim1 && tw_k3.size() < 30; ++i) {
        for (int j = i + 1; j < lim1 && tw_k3.size() < 30; ++j) {
            if (f[sub6(U1[i], U1[j])] != 1) continue;
            vector<int8_t> e1, e2, e3;
            if (recover_eps(cols, F, U1[i], e1) &&
                recover_eps(cols, F, sub6(U1[j], U1[i]), e2) &&
                recover_eps(cols, F, sub6(0, U1[j]), e3)) {
                bool nz = false;
                for (int t = 0; t < d; ++t) if (((int(e1[t])+int(e2[t])+int(e3[t]))%7+7)%7 != 0) nz = true;
                if (nz) tw_k3.push_back({0, U1[i], U1[j]});
            }
        }
    }
    for (const auto& T : tw_k3) {
        int diffs[7] = {0, T[1], NEG6[T[1]], T[2], NEG6[T[2]], sub6(T[1], T[2]), sub6(T[2], T[1])};
        vector<uint8_t> ok_TT(P, 0), ok_TI(P, 0);
        vector<int> U_T;
        for (int x = 1; x < P; ++x) {
            bool ok = true;
            for (int di = 0; di < 7; ++di) { int s = add6(x, diffs[di]); if (s == 0 || f[s] != 0) { ok = false; break; } }
            if (ok) { ok_TT[x] = 1; U_T.push_back(x); }
        }
        for (int y = 0; y < P; ++y) {
            bool ok = true;
            for (int ti = 0; ti < 3; ++ti) { int s = sub6(y, T[ti]); if (s == 0 || f[s] != 0) { ok = false; break; } }
            if (ok) ok_TI[y] = 1;
        }
        for (int tr = 0; tr < 24; ++tr) {
            vector<int> Tsh = {0}, pool = U_T;
            int cap = (tr < 12) ? 12 : (1 + tr % 6);
            while (!pool.empty() && int(Tsh.size()) < cap) {
                int pick = pool[rng() % pool.size()];
                Tsh.push_back(pick);
                vector<int> np;
                for (int x : pool) if (x != pick && ok_TT[sub6(x, pick)]) np.push_back(x);
                pool.swap(np);
            }
            vector<int> ip;
            for (int y = 0; y < P; ++y) {
                bool ok = true;
                for (int x : Tsh) if (!ok_TI[sub6(y, x)]) { ok = false; break; }
                if (ok) ip.push_back(y);
            }
            int q_cnt = 0;
            while (!ip.empty()) {
                int pick = ip[rng() % ip.size()];
                q_cnt++;
                vector<int> np;
                for (int z : ip) { int df = sub6(z, pick); if (df != 0 && f[df] == 0) np.push_back(z); }
                ip.swap(np);
            }
            int w7 = 10 * int(Tsh.size()) + 7 * q_cnt;
            if (w7 > best_w7) { best_w7 = w7; best_t = int(Tsh.size()); best_q = q_cnt; best_T = {T[0], T[1], T[2]}; }
        }
    }
    return {best_w7, best_t, best_q, best_T};
}

// Column-swap optimizer strictly enforcing is_strictly_irred (sub=0 fixed!)
static vector<int> opt_strict(vector<int> cols, int r, int iters, int mode, mt19937_64& rng) {
    // mode 0: max N0; mode 1: max N0 + 1.5*N1; mode 2: max N1 - 20*min_mH (for [12,7], [14,8])
    int d = int(cols.size()), P = POW7[r];
    vector<uint32_t> f, g;
    dp_mult(cols, r, f);
    auto score_f = [&](const vector<uint32_t>& fv) -> double {
        int n0 = 0, n1 = 0, mn = 999999;
        for (int s = 1; s < P; ++s) {
            int v = int(fv[s]);
            if (v < mn) mn = v;
            if (v == 0) n0++; else if (v == 1) n1++;
        }
        if (mode == 0) return double(n0);
        if (mode == 1) return double(n0) + 1.5 * double(n1);
        return double(n1) * 5.0 - double(mn) * 20.0;
    };
    double cur_sc = score_f(f), best_sc = cur_sc;
    vector<int> best_cols = cols;

    vector<int> Z; Z.reserve(P);
    vector<uint8_t> isZ(P);

    for (int it = 0; it < iters; ++it) {
        int cidx = int(rng() % d);
        vector<int> sub;
        for (int j = 0; j < d; ++j) if (j != cidx) sub.push_back(cols[j]);
        dp_mult(sub, r, g);
        Z.clear();
        for (int s = 0; s < P; ++s) {
            isZ[s] = (g[s] == 0) ? 1 : 0;
            if (s > 0 && g[s] == 0 && s <= NEG6[s]) Z.push_back(s);
        }
        if (Z.empty()) continue;
        int ne = min(int(Z.size()), (P > 20000) ? 45 : 110);
        vector<pair<double, int>> csc; csc.reserve(ne);
        for (int t = 0; t < ne; ++t) {
            int v = (ne == int(Z.size())) ? Z[t] : Z[rng() % Z.size()];
            double sc = 0.0;
            if (mode == 0) {
                int n0 = 0;
                for (int s = 1; s < P; ++s) if (isZ[s] & isZ[sub6(s, v)] & isZ[add6(s, v)]) n0++;
                sc = double(n0);
            } else {
                int n0 = 0, n1 = 0, mn = 999999;
                for (int s = 1; s < P; ++s) {
                    int tot = int(g[s] + g[sub6(s, v)] + g[add6(s, v)]);
                    if (tot < mn) mn = tot;
                    if (tot == 0) n0++; else if (tot == 1) n1++;
                }
                sc = (mode == 1) ? (double(n0) + 1.5 * double(n1)) : (double(n1) * 5.0 - double(mn) * 20.0);
            }
            csc.push_back({sc, v});
        }
        sort(csc.begin(), csc.end(), greater<pair<double, int>>());
        for (int k = 0; k < min(6, int(csc.size())); ++k) {
            if (csc[k].first < cur_sc - 1e-6) break;
            vector<int> tr = cols; tr[cidx] = csc[k].second;
            if (is_strictly_irred(tr, r)) {
                cols = tr; cur_sc = csc[k].first;
                if (cur_sc > best_sc) { best_sc = cur_sc; best_cols = cols; }
                break;
            }
        }
    }
    return best_cols;
}

// Build product-breaking irreducible shear of EF(5,2) (+) EF(5,2) into r=6 [10,4]_7!
static vector<vector<int>> make_sheared_ef52_sq(int n_want, mt19937_64& rng) {
    // First find an EF(5,2) code (r=3, d=5, |C|=49, alpha_Q = 7!)
    // Exact EF(5,2): H_5 = [[1,0,0,2,3], [0,1,0,3,5], [0,0,1,5,2]]? Verify via DP!
    vector<int> ef5;
    for (int t = 0; t < 2000; ++t) {
        vector<int> c;
        if (!sample_ef_strict(5, 3, rng, c)) continue;
        vector<uint32_t> f; dp_mult(c, 3, f);
        auto [I, ex] = solve_alpha_Q_strong(f, 3, rng, true);
        if (I.size() == 7) { ef5 = c; break; }
    }
    vector<vector<int>> out;
    if (ef5.empty()) return out;
    // Embed ef5 (+) ef5 into F_7^6: cols 0..4 in coords 0..2, cols 5..9 in coords 3..5!
    vector<int> prod(10);
    for (int j = 0; j < 5; ++j) prod[j] = ef5[j];
    for (int j = 0; j < 5; ++j) prod[5 + j] = ef5[j] * 343;
    // Shear 1, 2, or 3 columns across the two 3D blocks so the code becomes STRICTLY IRREDUCIBLE [10,4]_7!
    int tries = 0;
    while (int(out.size()) < n_want && tries < 4000) {
        tries++;
        vector<int> cand = prod;
        int n_sh = 1 + int(rng() % 3);
        for (int s = 0; s < n_sh; ++s) {
            int j = int(rng() % 10);
            // Add a nonzero vector from the OTHER 3D block!
            int delta = 1 + int(rng() % 342);
            if (j < 5) cand[j] = add6(cand[j], delta * 343);
            else cand[j] = add6(cand[j], delta);
        }
        vector<uint32_t> f; dp_mult(cand, 6, f);
        if (f[0] == 1 && is_strictly_irred(cand, 6)) out.push_back(cand);
    }
    return out;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    init_f7_r6();
    omp_set_num_threads(12);

    cout << "===================================================================================================\n";
    cout << "CYCLE 9 STRIKE 9C-1D: STRICTLY-IRREDUCIBLE (sub=0 FIXED!) HIGH-RATE CODES + EF(5,2)^2 SHEARS\n";
    cout << "===================================================================================================\n" << flush;

    struct Cfg { int d, r, n_codes, iters, mode; double gate; string tag; };
    vector<Cfg> cfgs = {
        {8,  4, 96, 40, 1, 12721.0,   "[8,4]_7_strict"},
        {10, 5, 96, 35, 0, 135093.0,  "[10,5]_7_strict_N0"},
        {10, 5, 96, 35, 1, 135093.0,  "[10,5]_7_strict_N0N1"},
        {11, 5, 72, 35, 1, 440245.0,  "[11,6]_7_strict"},
        {12, 5, 64, 35, 2, 1434686.0, "[12,7]_7_strict_N1"},
        {10, 6, 36, 15, 0, 135093.0,  "[10,4]_7_EF52sq_shear"},
        {12, 6, 36, 15, 0, 1434686.0, "[12,6]_7_strict"},
        {13, 6, 36, 15, 1, 4675317.0, "[13,7]_7_strict"},
    };

    struct Rec {
        string tag; int d, k, r, n_eval; double gate;
        int max_N0, max_N1, max_alpha_Q, exact_cnt;
        int best_w7, best_t, best_q;
        double best_eff_cosets, best_size, best_rate;
        vector<int> best_cols;
    };
    vector<Rec> recs;

    for (const auto& cfg : cfgs) {
        auto tf = chrono::steady_clock::now();
        int P = POW7[cfg.r];
        double C_sz = pow(7.0, double(cfg.d - cfg.r));
        mutex mtx;
        vector<vector<int>> seeds;

        if (cfg.tag == "[10,4]_7_EF52sq_shear") {
            mt19937_64 rng0(202699);
            seeds = make_sheared_ef52_sq(cfg.n_codes, rng0);
        } else {
            #pragma omp parallel for schedule(dynamic, 1)
            for (int i = 0; i < cfg.n_codes * 8; ++i) {
                if (int(seeds.size()) >= cfg.n_codes) continue;
                mt19937_64 rng(202600ULL * cfg.d + 919ULL * cfg.r + i);
                vector<int> c;
                if (sample_ef_strict(cfg.d, cfg.r, rng, c)) {
                    lock_guard<mutex> lk(mtx);
                    if (int(seeds.size()) < cfg.n_codes) seeds.push_back(c);
                }
            }
        }

        Rec rec{};
        rec.tag = cfg.tag; rec.d = cfg.d; rec.k = cfg.d - cfg.r; rec.r = cfg.r;
        rec.n_eval = int(seeds.size()); rec.gate = cfg.gate;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < int(seeds.size()); ++i) {
            mt19937_64 rng(77777ULL * cfg.d + 101ULL * i + cfg.mode);
            vector<int> cols = (cfg.tag == "[10,4]_7_EF52sq_shear" && i < 18)
                               ? seeds[i]
                               : opt_strict(seeds[i], cfg.r, cfg.iters, cfg.mode, rng);
            if (!is_strictly_irred(cols, cfg.r)) continue;
            vector<uint32_t> f; dp_mult(cols, cfg.r, f);
            if (f[0] != 1) continue;
            int n0 = 0, n1 = 0;
            for (int s = 1; s < P; ++s) { if (f[s] == 0) n0++; else if (f[s] == 1) n1++; }
            auto [best_I, ex] = solve_alpha_Q_strong(f, cfg.r, rng, (cfg.r <= 5));
            int aq = int(best_I.size());
            auto [w7, tt, qq, bT] = (cfg.r <= 5) ? check_multi_k3(cols, cfg.r, aq, rng) : make_tuple(7 * aq, 0, aq, vector<int>{});

            lock_guard<mutex> lk(mtx);
            if (n0 > rec.max_N0) rec.max_N0 = n0;
            if (n1 > rec.max_N1) rec.max_N1 = n1;
            if (aq > rec.max_alpha_Q) rec.max_alpha_Q = aq;
            if (ex) rec.exact_cnt++;
            if (w7 > rec.best_w7) {
                rec.best_w7 = w7; rec.best_t = tt; rec.best_q = qq;
                rec.best_eff_cosets = double(w7) / 7.0;
                rec.best_size = rec.best_eff_cosets * C_sz;
                rec.best_rate = pow(max(1.0, rec.best_size), 1.0 / double(cfg.d));
                rec.best_cols = cols;
            }
        }
        double dt = chrono::duration<double>(chrono::steady_clock::now() - tf).count();
        recs.push_back(rec);
        cout << "  " << left << setw(22) << rec.tag << right << " (n=" << setw(2) << rec.n_eval
             << ", " << fixed << setprecision(1) << setw(4) << dt << "s): N0<=" << setw(6) << rec.max_N0
             << ", N1<=" << setw(5) << rec.max_N1 << ", aQ<=" << setw(2) << rec.max_alpha_Q
             << " (ex=" << rec.exact_cnt << ") | BEST=" << setprecision(4) << rec.best_eff_cosets
             << " (t=" << rec.best_t << ",q=" << rec.best_q << ") => |S|=" << setprecision(0) << setw(8) << rec.best_size
             << " (r=" << setprecision(7) << rec.best_rate << " vs Gate=" << (long long)rec.gate << ")"
             << (rec.best_size >= rec.gate - 1e-6 ? " *** BREAKS!! ***" : "") << "\n" << flush;
    }

    double total_sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_fixed_irred_out.json");
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(2) << total_sec << ",\n  \"runs\": [\n";
    for (size_t i = 0; i < recs.size(); ++i) {
        const auto& r = recs[i];
        jf << "    {\"tag\": \"" << r.tag << "\", \"d\": " << r.d << ", \"k\": " << r.k << ", \"r\": " << r.r
           << ", \"n_eval\": " << r.n_eval << ", \"max_N0\": " << r.max_N0 << ", \"max_N1\": " << r.max_N1
           << ", \"max_alpha_Q\": " << r.max_alpha_Q << ", \"exact_bnb_cnt\": " << r.exact_cnt
           << ", \"best_w7\": " << r.best_w7 << ", \"best_t_K3\": " << r.best_t << ", \"best_q_iso\": " << r.best_q
           << ", \"best_eff_cosets\": " << setprecision(6) << r.best_eff_cosets
           << ", \"best_size\": " << setprecision(2) << r.best_size
           << ", \"best_rate\": " << setprecision(10) << r.best_rate
           << ", \"gate\": " << setprecision(1) << r.gate << ", \"best_cols\": [";
        for (size_t j = 0; j < r.best_cols.size(); ++j) jf << (j ? "," : "") << r.best_cols[j];
        jf << "]}" << (i + 1 < recs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    jf.close();
    cout << "\nSaved c9_strike9c1_fixed_irred_out.json in " << fixed << setprecision(2) << total_sec << "s.\n" << flush;
    return 0;
}
