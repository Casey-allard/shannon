// Cycle 9 Strike 9C-1C: L2-Cache r=6 (|Q|=117,649) Irreducible Non-Product High-Rate Codes
// ([10,4]_7, [11,5]_7, [12,6]_7, [13,7]_7, [14,8]_7, [15,9]_7) + Twisted-Holonomy C_21 / K_5 Packing,
// PLUS r=5 Multi-Translate K_5 Packing on [10,5]_7, [11,6]_7, and [8,4]_7!
//
// Strictly CPU-only (<= 12 OpenMP threads), exact F_7^6 arithmetic via split base-343 tables (ZERO div/mod!).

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

static bool sample_ef(int d, int r, mt19937_64& rng, vector<int>& cols) {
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
    return f[0] == 1 && is_irred(cols, r);
}

static int exact_mis_64(int n, const uint64_t adj_conflict[64]) {
    uint64_t mask_all = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    uint64_t comp[64];
    for (int i = 0; i < n; ++i) comp[i] = (~adj_conflict[i]) & mask_all & ~(1ULL << i);
    int best = 0;
    auto dfs = [&](auto&& self, uint64_t P, int cur) -> void {
        int pc = __builtin_popcountll(P);
        if (cur + pc <= best) return;
        if (P == 0) { if (cur > best) best = cur; return; }
        uint64_t rem = P;
        int col = 0;
        while (rem) {
            col++;
            uint64_t cls = 0, avail = rem;
            while (avail) {
                int v = __builtin_ctzll(avail);
                avail &= ~(1ULL << v);
                cls |= (1ULL << v);
                avail &= ~comp[v];
            }
            rem &= ~cls;
        }
        if (cur + col <= best) return;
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

static int best_7fold_cover_alpha(const vector<int>& cols, const vector<vector<uint32_t>>& F, const vector<int>& K) {
    int m = int(K.size()), d = int(cols.size());
    if (m * 7 > 64) return 7;
    vector<vector<vector<int8_t>>> eps(m, vector<vector<int8_t>>(m));
    for (int i = 0; i < m; ++i) for (int j = i + 1; j < m; ++j)
        if (!recover_eps(cols, F, sub6(K[j], K[i]), eps[i][j])) return 7;
    vector<vector<int>> deltas;
    for (int i = 1; i < m; ++i) for (int j = i + 1; j < m; ++j) {
        vector<int> del(d);
        for (int t = 0; t < d; ++t)
            del[t] = ((int(eps[0][i][t]) + int(eps[i][j][t]) - int(eps[0][j][t])) % 7 + 7) % 7;
        deltas.push_back(del);
    }
    vector<vector<int>> basis; vector<int> piv_col;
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
            basis.push_back(row); piv_col.push_back(pc);
        }
    }
    int hdim = int(basis.size());
    if (hdim == 0) return 7;
    vector<vector<int>> dcoords;
    for (auto v : deltas) {
        vector<int> c(hdim, 0);
        for (int bi = 0; bi < hdim; ++bi) {
            c[bi] = v[piv_col[bi]];
            int f = c[bi];
            if (f) for (int t = 0; t < d; ++t) v[t] = (v[t] + 7 - (f * basis[bi][t]) % 7) % 7;
        }
        dcoords.push_back(c);
    }
    int best_al = 7;
    mt19937_64 rng(777111 + m);
    int n_proj = (hdim == 1) ? 1 : ((hdim == 2) ? 8 : 30);
    for (int pt = 0; pt < n_proj; ++pt) {
        vector<int> phi(hdim, 0);
        if (hdim == 1) phi[0] = 1;
        else if (hdim == 2) { if (pt < 7) { phi[0] = 1; phi[1] = pt; } else { phi[0] = 0; phi[1] = 1; } }
        else {
            bool nz = false;
            for (int b = 0; b < hdim; ++b) { phi[b] = int(rng() % 7); if (phi[b]) nz = true; }
            if (!nz) phi[0] = 1;
        }
        uint64_t adj[64] = {0};
        for (int i = 1; i < m; ++i) for (int g = 0; g < 7; ++g) {
            int u = g, v = i * 7 + g; adj[u] |= (1ULL << v); adj[v] |= (1ULL << u);
        }
        int idx = 0;
        for (int i = 1; i < m; ++i) for (int j = i + 1; j < m; ++j) {
            int sh = 0;
            for (int b = 0; b < hdim; ++b) sh = (sh + phi[b] * dcoords[idx][b]) % 7;
            idx++;
            for (int g = 0; g < 7; ++g) {
                int u = i * 7 + g, v = j * 7 + ((g + sh) % 7);
                adj[u] |= (1ULL << v); adj[v] |= (1ULL << u);
            }
        }
        int al = exact_mis_64(m * 7, adj);
        if (al > best_al) best_al = al;
    }
    return best_al;
}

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
            int best_v = pool[rng() % pool.size()];
            if (pool.size() <= 400) {
                int best_deg = -1, ns = min(int(pool.size()), 12);
                for (int k = 0; k < ns; ++k) {
                    int v = pool[rng() % pool.size()];
                    int deg = 0;
                    for (int u : pool) if (u != v && f[sub6(u, v)] == 0) deg++;
                    if (deg > best_deg) { best_deg = deg; best_v = v; }
                }
            }
            cur.push_back(best_v);
            vector<int> np;
            for (int u : pool) if (u != best_v && f[sub6(u, best_v)] == 0) np.push_back(u);
            pool.swap(np);
        }
        // (1, 2)-swap polish when U0 is modest
        if (U0.size() <= 25000 && cur.size() <= 60) {
            bool imp = true; int it = 0;
            while (imp && it < 5) {
                imp = false; it++;
                for (size_t drop = 1; drop < cur.size(); ++drop) {
                    vector<int> W;
                    for (int s : U0) {
                        bool ok = true;
                        for (size_t k = 0; k < cur.size(); ++k) if (k != drop) {
                            int df = sub6(s, cur[k]);
                            if (df == 0 || f[df] != 0) { ok = false; break; }
                        }
                        if (ok) { W.push_back(s); if (W.size() > 600) break; }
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
    return best_I;
}

// Pack translates of a high-weight twisted cluster K (weight wK in 7ths!) + isolated cosets (weight 7)!
static pair<int, pair<int, int>> pack_cluster_translates(
    const vector<uint32_t>& f, int r, const vector<int>& K, int wK_7ths, mt19937_64& rng
) {
    int P = POW7[r], m = int(K.size());
    // Compute distinct diffs K - K
    vector<int> diffs;
    for (int a : K) for (int b : K) diffs.push_back(sub6(a, b));
    sort(diffs.begin(), diffs.end());
    diffs.erase(unique(diffs.begin(), diffs.end()), diffs.end());

    vector<uint8_t> ok_KK(P, 0), ok_KI(P, 0);
    vector<int> U_K;
    for (int x = 1; x < P; ++x) {
        bool ok = true;
        for (int df : diffs) {
            int s = add6(x, df);
            if (s == 0 || f[s] != 0) { ok = false; break; }
        }
        if (ok) { ok_KK[x] = 1; U_K.push_back(x); }
    }
    for (int y = 0; y < P; ++y) {
        bool ok = true;
        for (int a : K) {
            int s = sub6(y, a);
            if (s == 0 || f[s] != 0) { ok = false; break; }
        }
        if (ok) ok_KI[y] = 1;
    }
    int best_w7 = wK_7ths, best_t = 1, best_q = 0;
    for (int tr = 0; tr < 48; ++tr) {
        vector<int> K_sh = {0};
        vector<int> pool = U_K;
        int cap = (tr < 20) ? 20 : (1 + tr % 6);
        while (!pool.empty() && int(K_sh.size()) < cap) {
            int pick = pool[rng() % pool.size()];
            K_sh.push_back(pick);
            vector<int> np;
            for (int x : pool) if (x != pick && ok_KK[sub6(x, pick)]) np.push_back(x);
            pool.swap(np);
        }
        vector<int> iso;
        for (int y = 0; y < P; ++y) {
            bool ok = true;
            for (int x : K_sh) if (!ok_KI[sub6(y, x)]) { ok = false; break; }
            if (ok) iso.push_back(y);
        }
        vector<int> ip_picked;
        vector<int> ip = iso;
        while (!ip.empty()) {
            int pick = ip[rng() % ip.size()];
            ip_picked.push_back(pick);
            vector<int> np;
            for (int z : ip) { int df = sub6(z, pick); if (df != 0 && f[df] == 0) np.push_back(z); }
            ip.swap(np);
        }
        int w7 = wK_7ths * int(K_sh.size()) + 7 * int(ip_picked.size());
        if (w7 > best_w7) { best_w7 = w7; best_t = int(K_sh.size()); best_q = int(ip_picked.size()); }
    }
    return {best_w7, {best_t, best_q}};
}

int main() {
    auto t0 = chrono::steady_clock::now();
    init_f7_r6();
    omp_set_num_threads(12);

    cout << "===================================================================================================\n";
    cout << "CYCLE 9 STRIKE 9C-1C: r=6 (|Q|=117,649) [10,4]..[15,9]_7 + MULTI-K5 HOLONOMY PACKING (r=4,5,6)\n";
    cout << "===================================================================================================\n" << flush;

    // -------------------------------------------------------------------------
    // PART 1: EXACT d_max(r = 6) GREEDY EXTENSION SURVEY! (Checks [14,8]_7 & [15,9]_7!)
    // -------------------------------------------------------------------------
    cout << "\n[PART 1] Greedy Extension Survey at r = 6 (|Q| = 117,649; 600 random runs, 12T)...\n" << flush;
    int max_d6 = 6;
    int hist6[20] = {0};
    vector<vector<int>> found_14_8, found_15_9;
    mutex mtx;
    #pragma omp parallel for schedule(dynamic, 4) reduction(max:max_d6)
    for (int t = 0; t < 600; ++t) {
        mt19937_64 rng(606060ULL + t);
        int P = POW7[6];
        vector<uint32_t> f(P, 0), nf(P, 0);
        f[0] = 1;
        vector<int> cols;
        for (int k = 0; k < 6; ++k) {
            int h = POW7[k]; cols.push_back(h);
            dp_step(f, nf, h, P); f.swap(nf);
        }
        vector<int> cands; cands.reserve(P);
        while (int(cols.size()) < 16) {
            cands.clear();
            for (int s = 1; s < P; ++s) if (f[s] == 0) cands.push_back(s);
            if (cands.empty()) break;
            int h = cands[rng() % cands.size()];
            cols.push_back(h);
            dp_step(f, nf, h, P); f.swap(nf);
            if (cols.size() == 14) {
                lock_guard<mutex> lk(mtx);
                if (found_14_8.size() < 36) found_14_8.push_back(cols);
            }
            if (cols.size() == 15) {
                lock_guard<mutex> lk(mtx);
                if (found_15_9.size() < 36) found_15_9.push_back(cols);
            }
        }
        int cd = int(cols.size());
        if (cd > max_d6) max_d6 = cd;
        #pragma omp atomic
        hist6[cd]++;
    }
    cout << "  r=6 (|Q|=117,649): max_d_greedy=" << max_d6 << " | hist:";
    for (int k = 6; k <= max_d6; ++k) if (hist6[k]) cout << " d=" << k << ":" << hist6[k];
    cout << "\n" << flush;

    // -------------------------------------------------------------------------
    // PART 2: MULTI-K5 HOLONOMY PACKING ON r=4 ([8,4]_7) & r=5 ([10,5]_7, [11,6]_7)
    // AND FULL QUOTIENT + HOLONOMY SCAN ON r=6 ([10,4]_7, [11,5]_7, [12,6]_7, [13,7]_7, [14,8]_7, [15,9]_7)!
    // -------------------------------------------------------------------------
    struct Task { int d, r, n_codes; double gate; };
    vector<Task> tasks = {
        {8,  4, 48, 12721.0},       // [8,4]_7  multi-K5 packing!
        {10, 5, 64, 135093.0},      // [10,5]_7 multi-K5 packing!
        {11, 5, 64, 440245.0},      // [11,6]_7 multi-K5 packing!
        {10, 6, 36, 135093.0},      // [10,4]_7 (|C|=2,401, Gate >= 57 cosets!)
        {11, 6, 36, 440245.0},      // [11,5]_7 (|C|=16,807, Gate >= 27 cosets!)
        {12, 6, 36, 1434686.0},     // [12,6]_7 (|C|=117,649, Gate >= 13 cosets!)
        {13, 6, 36, 4675317.0},     // [13,7]_7 (|C|=823,543, Gate >= 6 cosets!)
        {14, 6, 36, 15236411.0},    // [14,8]_7 (|C|=5,764,801, Gate >= 2.643 cosets!)
        {15, 6, 36, 49653025.0},    // [15,9]_7 (|C|=40,353,607, Gate >= 1.231 cosets!)
    };

    struct OutRec {
        int d, k, r, n_found; double gate;
        int max_N0, max_N1, max_alpha_Q, best_k_clq, best_w7_clq;
        int best_pack_w7, best_pack_t, best_pack_q;
        double best_eff_cosets, best_size, best_rate;
        vector<int> best_cols;
    };
    vector<OutRec> outs;

    for (const auto& tk : tasks) {
        auto tt = chrono::steady_clock::now();
        int P = POW7[tk.r];
        double C_sz = pow(7.0, double(tk.d - tk.r));
        vector<vector<int>> pool_codes;
        if (tk.r == 6 && tk.d == 14) pool_codes = found_14_8;
        else if (tk.r == 6 && tk.d == 15) pool_codes = found_15_9;
        else {
            #pragma omp parallel for schedule(dynamic, 1)
            for (int i = 0; i < tk.n_codes * 3; ++i) {
                mt19937_64 rng(314159ULL * tk.d + 27182ULL * tk.r + i);
                vector<int> c;
                if (sample_ef(tk.d, tk.r, rng, c)) {
                    lock_guard<mutex> lk(mtx);
                    if (int(pool_codes.size()) < tk.n_codes) pool_codes.push_back(c);
                }
            }
        }
        OutRec rec{};
        rec.d = tk.d; rec.k = tk.d - tk.r; rec.r = tk.r; rec.gate = tk.gate;
        rec.n_found = int(pool_codes.size());

        #pragma omp parallel for schedule(dynamic, 1)
        for (int ci = 0; ci < int(pool_codes.size()); ++ci) {
            mt19937_64 rng(112233ULL * tk.d + ci);
            const auto& cols = pool_codes[ci];
            vector<vector<uint32_t>> F;
            dp_layers(cols, tk.r, F);
            const auto& f = F[tk.d];
            if (f[0] != 1) continue;
            int n0 = 0, n1 = 0;
            vector<int> U1;
            for (int s = 1; s < P; ++s) {
                if (f[s] == 0) n0++;
                else if (f[s] == 1) { n1++; if (U1.size() < 4000) U1.push_back(s); }
            }
            vector<int> best_I = fast_alpha_Q(f, tk.r, (tk.r == 6) ? 12 : 24, rng);
            int aq = int(best_I.size());
            int local_best_w7 = 7 * aq, local_t = 0, local_q = aq;
            int local_best_k = 0, local_best_clq_w7 = 7;

            // Search m_H==1 cliques (K_3, K_4, K_5, K_6) containing 0 and pack their compatible translates + isolated cosets!
            int n1_u = int(U1.size());
            if (n1_u >= 2) {
                int cap_u1 = min(n1_u, 500);
                // Sample/find maximal m_H==1 cliques containing 0 via randomized greedy on U1[0..cap_u1-1]!
                vector<pair<int, vector<int>>> good_clqs;
                for (int tr = 0; tr < 48; ++tr) {
                    vector<int> K = {0};
                    int first = U1[rng() % cap_u1];
                    K.push_back(first);
                    vector<int> cand;
                    for (int j = 0; j < cap_u1; ++j) {
                        int u = U1[j];
                        if (u != first && f[sub6(u, first)] == 1) cand.push_back(u);
                    }
                    while (!cand.empty() && int(K.size()) < 7) {
                        int pick = cand[rng() % cand.size()];
                        K.push_back(pick);
                        vector<int> nc;
                        for (int u : cand) if (u != pick && f[sub6(u, pick)] == 1) nc.push_back(u);
                        cand.swap(nc);
                    }
                    if (K.size() >= 3) {
                        int w7 = best_7fold_cover_alpha(cols, F, K);
                        if (w7 > local_best_clq_w7) { local_best_clq_w7 = w7; local_best_k = int(K.size()); }
                        if (w7 > 7) good_clqs.push_back({w7, K});
                    }
                }
                sort(good_clqs.begin(), good_clqs.end(), [](const auto& a, const auto& b){ return a.first > b.first; });
                for (int gi = 0; gi < min(6, int(good_clqs.size())); ++gi) {
                    auto [pw7, tq] = pack_cluster_translates(f, tk.r, good_clqs[gi].second, good_clqs[gi].first, rng);
                    if (pw7 > local_best_w7) {
                        local_best_w7 = pw7; local_t = tq.first; local_q = tq.second;
                    }
                }
            }

            lock_guard<mutex> lk(mtx);
            if (n0 > rec.max_N0) rec.max_N0 = n0;
            if (n1 > rec.max_N1) rec.max_N1 = n1;
            if (aq > rec.max_alpha_Q) rec.max_alpha_Q = aq;
            if (local_best_clq_w7 > rec.best_w7_clq) { rec.best_w7_clq = local_best_clq_w7; rec.best_k_clq = local_best_k; }
            if (local_best_w7 > rec.best_pack_w7) {
                rec.best_pack_w7 = local_best_w7;
                rec.best_pack_t = local_t;
                rec.best_pack_q = local_q;
                rec.best_eff_cosets = double(local_best_w7) / 7.0;
                rec.best_size = rec.best_eff_cosets * C_sz;
                rec.best_rate = pow(max(1.0, rec.best_size), 1.0 / double(tk.d));
                rec.best_cols = cols;
            }
        }
        double dt = chrono::duration<double>(chrono::steady_clock::now() - tt).count();
        outs.push_back(rec);
        cout << "  [" << setw(2) << rec.d << "," << rec.k << "]_7 (r=" << rec.r << ", n=" << setw(2) << rec.n_found
             << ", " << fixed << setprecision(1) << dt << "s): N0<=" << setw(6) << rec.max_N0
             << ", N1<=" << setw(5) << rec.max_N1 << ", aQ<=" << setw(2) << rec.max_alpha_Q
             << ", bestK=K" << rec.best_k_clq << "(" << rec.best_w7_clq << "/7)"
             << " | PACK=" << setprecision(4) << rec.best_eff_cosets << " (t=" << rec.best_pack_t << ",q=" << rec.best_pack_q
             << ") => |S|=" << setprecision(0) << rec.best_size
             << " (r=" << setprecision(7) << rec.best_rate << " vs Gate=" << (long long)rec.gate << ")"
             << (rec.best_size >= rec.gate - 1e-6 ? " *** BREAKS!! ***" : "") << "\n" << flush;
    }

    double total_sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_r6_and_k5_out.json");
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(2) << total_sec << ",\n  \"max_d_r6_greedy\": " << max_d6
       << ",\n  \"families\": [\n";
    for (size_t i = 0; i < outs.size(); ++i) {
        const auto& r = outs[i];
        jf << "    {\"d\": " << r.d << ", \"k\": " << r.k << ", \"r\": " << r.r << ", \"n_found\": " << r.n_found
           << ", \"max_N0\": " << r.max_N0 << ", \"max_N1\": " << r.max_N1 << ", \"max_alpha_Q\": " << r.max_alpha_Q
           << ", \"best_k_clq\": " << r.best_k_clq << ", \"best_w7_clq\": " << r.best_w7_clq
           << ", \"best_pack_w7\": " << r.best_pack_w7 << ", \"best_pack_t\": " << r.best_pack_t
           << ", \"best_pack_q\": " << r.best_pack_q << ", \"best_eff_cosets\": " << setprecision(6) << r.best_eff_cosets
           << ", \"best_size\": " << setprecision(2) << r.best_size
           << ", \"best_rate\": " << setprecision(10) << r.best_rate
           << ", \"gate\": " << setprecision(1) << r.gate << "}" << (i + 1 < outs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    jf.close();
    cout << "\nSaved c9_strike9c1_r6_and_k5_out.json in " << fixed << setprecision(2) << total_sec << "s.\n" << flush;
    return 0;
}
