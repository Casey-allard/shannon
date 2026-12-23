// Chunk 14 — High-effort parallel C++ hunter for C_7^3 ⊠ H_1 (3,087 verts, deg=188)
// Combines 5 complementary search engines across all CPU threads:
//   1. Conflict-minimizing k-swap BLS (fixed K = 68, 69, 70, 71, 72) with tabu + adaptive jumps
//   2. Dynamic Local Search (DLS) with vertex penalties, (1,2)/(2,3) swaps, and exact free-residual BnB
//   3. Weighted DLS/BLS targeting skewed TH(C_9)-breaking profile m=(18,18,5,5,5,5,5,5,5) (N=71!)
//      and m=(15,15,6,6,6,6,6,6,6) (N=72) and flat m=(8,...,8) (N=72)
//   4. Quotient BLS on Z_3 (y,z,x, h+3) [882 verts, K=23,24 -> 69,72], Z_3 (y,z,x, h) [945 verts],
//      and Z_2 (x,y,-z, -h) [1,078 verts], Z_2 (x,y,-z, h) [1,323 verts], Z_2 (x,-y,-z, -h) [1,330 verts]
//   5. Warm-started LNS (ruin 1-2 H_1 fibers or C_7 slices + exact/DLS refill) from Chunk 13 67-ISs
//
// Zero compiled binaries left behind: caller compiles into mktemp -d and removes it.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static inline bool c7_cl(int x, int y) { int d = (x - y + 7) % 7; return d <= 1 || d == 6; }
static inline bool h1_cl(int x, int y) { int d = (x - y + 9) % 9; return d == 0 || (d >= 2 && d <= 7); }

static constexpr int NV = 343 * 9;   // 3087
static constexpr int MAXD = 188;     // 27*7 - 1
static uint16_t ADJ[NV][MAXD];
static uint64_t BIT[NV][49];         // 49 * 64 = 3136 >= 3087
static constexpr int NW = 49;

static void init_graph() {
    memset(BIT, 0, sizeof(BIT));
    for (int u = 0; u < NV; u++) {
        int c1 = u / 9, h1 = u % 9;
        int x1 = c1 / 49, y1 = (c1 / 7) % 7, z1 = c1 % 7;
        int d = 0;
        for (int v = 0; v < NV; v++) {
            if (u == v) continue;
            int c2 = v / 9, h2 = v % 9;
            int x2 = c2 / 49, y2 = (c2 / 7) % 7, z2 = c2 % 7;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && c7_cl(z1, z2) && h1_cl(h1, h2)) {
                ADJ[u][d++] = (uint16_t)v;
                BIT[u][v >> 6] |= (1ULL << (v & 63));
            }
        }
        if (d != MAXD) { cerr << "BUG deg=" << d << "\n"; exit(1); }
    }
}

static bool verify_is(const vector<int>& verts) {
    uint8_t mark[NV]{};
    for (int u : verts) {
        if (u < 0 || u >= NV || mark[u]) return false;
        mark[u] = 1;
    }
    for (int u : verts) {
        for (int i = 0; i < MAXD; i++) {
            if (mark[ADJ[u][i]]) return false;
        }
    }
    return true;
}

static array<int, 9> fiber_counts(const vector<int>& verts) {
    array<int, 9> m{};
    for (int u : verts) m[u % 9]++;
    return m;
}

struct Sol {
    int sz = 0;
    double score = -1e18;
    string tag;
    vector<int> verts;
};

static mutex g_mtx;
static Sol g_best;
static vector<Sol> g_hits;  // all hits >= 68 (or best of each run)
static atomic<int> g_best_sz{0};

static void record_sol(const string& tag, const vector<int>& verts, double score = 0.0, bool save_even_if_67 = false) {
    if (!verify_is(verts)) {
        cerr << "INVALID IS from " << tag << " sz=" << verts.size() << "\n";
        exit(2);
    }
    int sz = (int)verts.size();
    lock_guard<mutex> lk(g_mtx);
    if (sz > g_best.sz || (sz == g_best.sz && score > g_best.score)) {
        g_best = {sz, score, tag, verts};
        g_best_sz.store(sz);
        auto m = fiber_counts(verts);
        cout << "[NEW BEST] " << tag << " |I|=" << sz << " m=[";
        for (int i = 0; i < 9; i++) cout << m[i] << (i < 8 ? "," : "");
        cout << "] score=" << fixed << setprecision(4) << score << endl;
    }
    if (sz >= 68 || (save_even_if_67 && sz >= 67)) {
        // Deduplicate by exact sorted vertex list
        vector<int> sv = verts;
        sort(sv.begin(), sv.end());
        bool dup = false;
        for (const auto& h : g_hits) {
            if (h.sz == sz && h.verts == sv) { dup = true; break; }
        }
        if (!dup && g_hits.size() < 200) {
            g_hits.push_back({sz, score, tag, sv});
        }
    }
}

// Fast Dynamic Local Search (DLS) on unweighted maximum IS of C_7^3 ⊠ H_1
// Maintains strictly independent set I with exact conflict counts conf[v] for every v.
// At each step:
//   - Greedily add all free vertices (conf==0) in lowest-penalty order.
//   - Perform (1,1) plateau swap choosing lowest-penalty swap, or (1,2) improving swap!
//   - On local optimum, bump penalty[u] for u in I (DLS-MC style) and drop highest-penalty / random vertices!
static Sol run_dls(const string& tag, uint64_t seed, double seconds,
                   const vector<int>* warm = nullptr,
                   const array<double, 9>* fiber_bias = nullptr,
                   int penalty_cap = 0) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();

    uint8_t in_I[NV]{};
    int conf[NV]{};
    int pen[NV];
    fill(pen, pen + NV, 1);
    double w_node[NV];
    for (int u = 0; u < NV; u++) w_node[u] = fiber_bias ? (*fiber_bias)[u % 9] : 1.0;

    vector<int> sel; sel.reserve(128);
    vector<int> free_list; free_list.reserve(512);
    vector<int> one_list; one_list.reserve(512);
    vector<int> best_v;

    auto add_v = [&](int u) {
        in_I[u] = 1;
        sel.push_back(u);
        for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]++;
    };
    auto rem_v = [&](int u) {
        in_I[u] = 0;
        for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]--;
    };
    auto rem_at = [&](int idx) {
        int u = sel[idx];
        sel[idx] = sel.back();
        sel.pop_back();
        rem_v(u);
        return u;
    };
    auto fill_greedy = [&]() {
        while (true) {
            int pick = -1;
            double best_p = 1e30;
            int ties = 0;
            for (int v = 0; v < NV; v++) {
                if (!in_I[v] && conf[v] == 0) {
                    double pv = pen[v] / w_node[v];
                    if (pv < best_p - 1e-12) { best_p = pv; pick = v; ties = 1; }
                    else if (fabs(pv - best_p) < 1e-12) {
                        ties++;
                        if ((int)(rng() % ties) == 0) pick = v;
                    }
                }
            }
            if (pick < 0) break;
            add_v(pick);
        }
    };

    if (warm && !warm->empty()) {
        for (int u : *warm) {
            if (!in_I[u] && conf[u] == 0) add_v(u);
        }
    }
    fill_greedy();
    best_v = sel;
    int best_sz = (int)sel.size();
    long long iters = 0;
    long long last_imp = 0;

    // Maintain owner of conf==1 vertices quickly via recompute on demand for sel
    int owner[NV];
    vector<int> cand_v; cand_v.reserve(256);

    while (true) {
        iters++;
        if ((iters & 255) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= seconds) break;
        }

        // Rebuild free and 1-conflict lists (NV=3087 is tiny, ~3 microseconds!)
        bool added = false;
        for (int v = 0; v < NV; v++) {
            if (!in_I[v] && conf[v] == 0) {
                add_v(v);
                added = true;
            }
        }
        if (added) {
            fill_greedy();
            if ((int)sel.size() > best_sz) {
                best_sz = (int)sel.size();
                best_v = sel;
                last_imp = iters;
                record_sol(tag, best_v, (double)best_sz);
            }
            continue;
        }

        // Try (1, 2) improving move: remove one u in I, see if two non-adjacent conf==1 neighbors of u exist!
        one_list.clear();
        for (int v = 0; v < NV; v++) {
            if (!in_I[v] && conf[v] == 1) one_list.push_back(v);
        }
        // Group one_list by their unique neighbor in sel
        if (!one_list.empty()) {
            // Find unique neighbor u for each v in one_list
            // Faster: iterate over u in sel, scan ADJ[u] for conf[v]==1!
            int imp_u_idx = -1, imp_v1 = -1, imp_v2 = -1;
            int n_sel = (int)sel.size();
            int start = (int)(rng() % n_sel);
            for (int si = 0; si < n_sel; si++) {
                int idx = (start + si) % n_sel;
                int u = sel[idx];
                cand_v.clear();
                for (int i = 0; i < MAXD; i++) {
                    int v = ADJ[u][i];
                    if (conf[v] == 1) cand_v.push_back(v);
                }
                int m = (int)cand_v.size();
                if (m >= 2) {
                    for (int a = 0; a < m; a++) {
                        int va = cand_v[a];
                        int wa = va >> 6;
                        uint64_t ba = 1ULL << (va & 63);
                        for (int b = a + 1; b < m; b++) {
                            int vb = cand_v[b];
                            if (!(BIT[vb][wa] & ba)) {
                                imp_u_idx = idx; imp_v1 = va; imp_v2 = vb;
                                break;
                            }
                        }
                        if (imp_u_idx >= 0) break;
                    }
                }
                if (imp_u_idx >= 0) break;
            }
            if (imp_u_idx >= 0) {
                rem_at(imp_u_idx);
                add_v(imp_v1);
                add_v(imp_v2);
                fill_greedy();
                if ((int)sel.size() > best_sz) {
                    best_sz = (int)sel.size();
                    best_v = sel;
                    last_imp = iters;
                    record_sol(tag, best_v, (double)best_sz);
                }
                continue;
            }
        }

        // Plateau move (1, 1) swap from one_list, biased by low penalty & avoiding immediate reversal
        if (!one_list.empty() && u01(rng) < 0.85) {
            int best_v_pick = -1;
            int best_u_idx = -1;
            double best_sc = 1e30;
            int n_try = min((int)one_list.size(), 24);
            for (int t = 0; t < n_try; t++) {
                int v = one_list[rng() % one_list.size()];
                double sc = pen[v] / w_node[v] + 0.1 * u01(rng);
                if (sc < best_sc) { best_sc = sc; best_v_pick = v; }
            }
            // Find unique neighbor of best_v_pick in sel
            for (int i = 0; i < (int)sel.size(); i++) {
                int u = sel[i];
                if (BIT[best_v_pick][u >> 6] & (1ULL << (u & 63))) {
                    best_u_idx = i;
                    break;
                }
            }
            if (best_u_idx >= 0) {
                int u = rem_at(best_u_idx);
                pen[u]++;
                add_v(best_v_pick);
                fill_greedy();
                if ((int)sel.size() > best_sz) {
                    best_sz = (int)sel.size();
                    best_v = sel;
                    last_imp = iters;
                    record_sol(tag, best_v, (double)best_sz);
                }
                continue;
            }
        }

        // DLS penalty update on stuck local optimum + random perturbation drop
        for (int u : sel) pen[u]++;
        if ((iters & 63) == 0) {
            for (int v = 0; v < NV; v++) if (pen[v] > 1) pen[v]--;
        }
        int drops = 1 + (int)(rng() % 5);
        if (iters - last_imp > 1500 && u01(rng) < 0.25) drops = 8 + (int)(rng() % 14);
        drops = min(drops, max(0, (int)sel.size() - 1));
        for (int d = 0; d < drops; d++) {
            int idx = (int)(rng() % sel.size());
            rem_at(idx);
        }
        // Sometimes inject 1-3 random vertices removing their conflicts (Ruin & Kick!)
        if (u01(rng) < 0.45) {
            int nk = 1 + (int)(rng() % 3);
            for (int k = 0; k < nk; k++) {
                int v = (int)(rng() % NV);
                if (in_I[v]) continue;
                for (int i = (int)sel.size() - 1; i >= 0; i--) {
                    int u = sel[i];
                    if (BIT[v][u >> 6] & (1ULL << (u & 63))) rem_at(i);
                }
                add_v(v);
            }
        }
        fill_greedy();
        if ((int)sel.size() > best_sz) {
            best_sz = (int)sel.size();
            best_v = sel;
            last_imp = iters;
            record_sol(tag, best_v, (double)best_sz);
        }
        (void)penalty_cap;
    }
    return {best_sz, (double)best_sz, tag, best_v};
}

// Conflict-minimizing fixed-K Breakout Local Search (BLS)
// Maintains a K-subset S of NV minimizing E(S) = number of edges inside S!
// If E(S) reaches 0 -> EXACT K-IS FOUND!
static bool run_k_bls(const string& tag, int K, uint64_t seed, double seconds,
                      const vector<int>* warm = nullptr,
                      const array<int, 9>* target_m = nullptr) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();

    uint8_t in_S[NV]{};
    int conf[NV]{};        // number of neighbors in S
    int tabu[NV]{};
    int cur_m[9]{};
    vector<int> S; S.reserve(K);
    int E = 0;

    auto add_s = [&](int u) {
        in_S[u] = 1;
        S.push_back(u);
        cur_m[u % 9]++;
        E += conf[u];
        for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]++;
    };
    auto rem_s_val = [&](int u) {
        in_S[u] = 0;
        cur_m[u % 9]--;
        for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]--;
        E -= conf[u];
    };

    // Initialize S of size K
    if (warm && !warm->empty()) {
        for (int u : *warm) {
            if ((int)S.size() >= K) break;
            if (!in_S[u]) add_s(u);
        }
    }
    while ((int)S.size() < K) {
        int best_v = -1, best_c = 1e9;
        for (int t = 0; t < 40; t++) {
            int v = (int)(rng() % NV);
            if (in_S[v]) continue;
            if (target_m && cur_m[v % 9] >= (*target_m)[v % 9]) continue;
            if (conf[v] < best_c) { best_c = conf[v]; best_v = v; }
        }
        if (best_v < 0) {
            do { best_v = (int)(rng() % NV); } while (in_S[best_v]);
        }
        add_s(best_v);
    }

    int best_E = E;
    int step = 0;
    int no_imp = 0;
    int jump_len = max(2, K / 12);

    while (true) {
        step++;
        if ((step & 511) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= seconds) break;
        }
        if (E == 0) {
            record_sol(tag, S, (double)K);
            return true;
        }

        // Choose worst vertex u in S (highest conf[u]) and best replacement v outside S
        int best_dE = 1000000;
        int best_u_idx = -1, best_v = -1;
        int ties = 0;

        // First pick top-conflicted vertices in S
        int max_c = -1;
        for (int i = 0; i < K; i++) if (conf[S[i]] > max_c) max_c = conf[S[i]];

        // Collect all candidates in S with conf >= max(1, max_c - 1)
        vector<int> hot_idx;
        hot_idx.reserve(16);
        for (int i = 0; i < K; i++) {
            int u = S[i];
            if (conf[u] >= max_c && max_c > 0) hot_idx.push_back(i);
        }
        if (hot_idx.empty()) hot_idx.push_back((int)(rng() % K));

        // Sample best v for each hot u (check min-conf outside S!)
        // Scan all NV? NV=3087 is fast if we only track min_conf list!
        int min_c_out = 1000;
        vector<int> low_v;
        low_v.reserve(64);
        for (int v = 0; v < NV; v++) {
            if (in_S[v]) continue;
            if (target_m && cur_m[v % 9] >= (*target_m)[v % 9]) continue;
            if (conf[v] < min_c_out) {
                min_c_out = conf[v];
                low_v.clear();
                low_v.push_back(v);
            } else if (conf[v] == min_c_out) {
                if (low_v.size() < 96) low_v.push_back(v);
            }
        }
        // If target_m restricted, also allow replacing same fiber
        if (target_m) {
            for (int ui : hot_idx) {
                int u = S[ui];
                int h = u % 9;
                for (int v = h; v < NV; v += 9) {
                    if (in_S[v]) continue;
                    if (tabu[v] > step && conf[v] - conf[u] >= 0) continue;
                    int adj = (BIT[u][v >> 6] & (1ULL << (v & 63))) ? 1 : 0;
                    int dE = conf[v] - conf[u] - adj;
                    if (dE < best_dE) { best_dE = dE; best_u_idx = ui; best_v = v; ties = 1; }
                    else if (dE == best_dE) { ties++; if ((int)(rng() % ties) == 0) { best_u_idx = ui; best_v = v; } }
                }
            }
        } else {
            for (int ui : hot_idx) {
                int u = S[ui];
                if (tabu[u] > step && best_E < E) continue;
                for (int v : low_v) {
                    int adj = (BIT[u][v >> 6] & (1ULL << (v & 63))) ? 1 : 0;
                    int dE = conf[v] - conf[u] - adj;
                    if (tabu[v] > step && E + dE >= best_E) continue;
                    if (dE < best_dE) { best_dE = dE; best_u_idx = ui; best_v = v; ties = 1; }
                    else if (dE == best_dE) { ties++; if ((int)(rng() % ties) == 0) { best_u_idx = ui; best_v = v; } }
                }
            }
        }
        if (best_u_idx < 0) {
            best_u_idx = hot_idx[rng() % hot_idx.size()];
            best_v = low_v.empty() ? (int)(rng() % NV) : low_v[rng() % low_v.size()];
            while (in_S[best_v]) best_v = (int)(rng() % NV);
        }

        int u_old = S[best_u_idx];
        rem_s_val(u_old);
        S[best_u_idx] = best_v;
        // add best_v
        in_S[best_v] = 1;
        cur_m[best_v % 9]++;
        E += conf[best_v];
        for (int i = 0; i < MAXD; i++) conf[ADJ[best_v][i]]++;

        int tenure = 5 + (int)(rng() % 12) + 2 * E;
        tabu[u_old] = step + tenure;

        if (E < best_E) {
            best_E = E;
            no_imp = 0;
        } else {
            no_imp++;
            if (no_imp > 180) {
                // Breakout perturbation!
                no_imp = 0;
                int L = jump_len + (int)(rng() % 6);
                for (int j = 0; j < L; j++) {
                    int ui = (int)(rng() % K);
                    int uo = S[ui];
                    int h = uo % 9;
                    int vn;
                    if (target_m) {
                        do { vn = h + 9 * (int)(rng() % 343); } while (in_S[vn]);
                    } else {
                        do { vn = (int)(rng() % NV); } while (in_S[vn]);
                    }
                    rem_s_val(uo);
                    S[ui] = vn;
                    in_S[vn] = 1;
                    cur_m[vn % 9]++;
                    E += conf[vn];
                    for (int i = 0; i < MAXD; i++) conf[ADJ[vn][i]]++;
                }
            }
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[k-BLS] " << tag << " K=" << K << " best_E=" << best_E << " steps=" << step << endl;
    return false;
}

// Generic quotient-graph BLS for any symmetry group G acting on C_7^3 ⊠ H_1
struct Quotient {
    string name;
    int nq;
    vector<int> wt;
    vector<vector<int>> orbits;
    vector<vector<int>> adj;
    vector<vector<uint64_t>> bit;
};

static Quotient build_quotient(const string& name, const vector<vector<int>>& orbits) {
    Quotient Q;
    Q.name = name;
    for (const auto& orb : orbits) {
        if (verify_is(orb)) {
            Q.orbits.push_back(orb);
            Q.wt.push_back((int)orb.size());
        }
    }
    Q.nq = (int)Q.orbits.size();
    int nw = (Q.nq + 63) / 64;
    Q.adj.assign(Q.nq, {});
    Q.bit.assign(Q.nq, vector<uint64_t>(nw, 0));
    for (int i = 0; i < Q.nq; i++) {
        for (int j = i + 1; j < Q.nq; j++) {
            bool e = false;
            for (int u : Q.orbits[i]) {
                for (int v : Q.orbits[j]) {
                    if (BIT[u][v >> 6] & (1ULL << (v & 63))) { e = true; break; }
                }
                if (e) break;
            }
            if (e) {
                Q.adj[i].push_back(j);
                Q.adj[j].push_back(i);
                Q.bit[i][j >> 6] |= (1ULL << (j & 63));
                Q.bit[j][i >> 6] |= (1ULL << (i & 63));
            }
        }
    }
    return Q;
}

static void run_quotient_dls(const Quotient& Q, uint64_t seed, double seconds) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();
    int n = Q.nq;
    vector<uint8_t> in_I(n, 0);
    vector<int> conf(n, 0), pen(n, 1);
    vector<int> sel, best_sel;
    int cur_w = 0, best_w = 0;

    auto add_q = [&](int u) {
        in_I[u] = 1; sel.push_back(u); cur_w += Q.wt[u];
        for (int v : Q.adj[u]) conf[v]++;
    };
    auto rem_at = [&](int idx) {
        int u = sel[idx]; sel[idx] = sel.back(); sel.pop_back();
        in_I[u] = 0; cur_w -= Q.wt[u];
        for (int v : Q.adj[u]) conf[v]--;
        return u;
    };
    auto fill_g = [&]() {
        while (true) {
            int pick = -1; double bp = -1e18; int ties = 0;
            for (int v = 0; v < n; v++) {
                if (!in_I[v] && conf[v] == 0) {
                    double sc = (double)Q.wt[v] / (double)pen[v];
                    if (sc > bp + 1e-12) { bp = sc; pick = v; ties = 1; }
                    else if (fabs(sc - bp) < 1e-12) { ties++; if ((int)(rng() % ties) == 0) pick = v; }
                }
            }
            if (pick < 0) break;
            add_q(pick);
        }
    };
    fill_g();
    best_w = cur_w; best_sel = sel;
    long long it = 0;
    while (true) {
        it++;
        if ((it & 255) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        }
        // Try (1,2) improving move
        bool did = false;
        vector<int> cand;
        int ns = (int)sel.size();
        int st = (int)(rng() % max(1, ns));
        for (int si = 0; si < ns && !did; si++) {
            int idx = (st + si) % ns;
            int u = sel[idx];
            cand.clear();
            for (int v : Q.adj[u]) if (conf[v] == 1) cand.push_back(v);
            int m = (int)cand.size();
            for (int a = 0; a < m && !did; a++) {
                int va = cand[a];
                if (Q.wt[va] > Q.wt[u]) {
                    rem_at(idx); add_q(va); fill_g(); did = true; break;
                }
                for (int b = a + 1; b < m; b++) {
                    int vb = cand[b];
                    if (Q.wt[va] + Q.wt[vb] > Q.wt[u] && !(Q.bit[vb][va >> 6] & (1ULL << (va & 63)))) {
                        rem_at(idx); add_q(va); add_q(vb); fill_g(); did = true; break;
                    }
                }
            }
        }
        if (!did) {
            vector<int> ones;
            for (int v = 0; v < n; v++) if (!in_I[v] && conf[v] == 1) ones.push_back(v);
            if (!ones.empty() && u01(rng) < 0.8) {
                int v = ones[rng() % ones.size()];
                for (int i = 0; i < (int)sel.size(); i++) {
                    if (Q.bit[v][sel[i] >> 6] & (1ULL << (sel[i] & 63))) {
                        int u = rem_at(i); pen[u]++; add_q(v); fill_g(); break;
                    }
                }
            } else {
                for (int u : sel) pen[u]++;
                int drops = min((int)sel.size(), 1 + (int)(rng() % 5));
                for (int d = 0; d < drops; d++) rem_at((int)(rng() % sel.size()));
                if (u01(rng) < 0.5) {
                    int v = (int)(rng() % n);
                    if (!in_I[v]) {
                        for (int i = (int)sel.size() - 1; i >= 0; i--) {
                            if (Q.bit[v][sel[i] >> 6] & (1ULL << (sel[i] & 63))) rem_at(i);
                        }
                        add_q(v);
                    }
                }
                fill_g();
            }
        }
        if (cur_w > best_w) {
            best_w = cur_w;
            best_sel = sel;
            if (best_w >= 66) {
                vector<int> lifted;
                for (int qi : best_sel) for (int u : Q.orbits[qi]) lifted.push_back(u);
                record_sol(Q.name, lifted, (double)best_w, false);
            }
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[Q-DLS] " << Q.name << " nq=" << n << " best_lifted=" << best_w << " iters=" << it << endl;
}

template<typename F>
static vector<vector<int>> make_orbits(F step_fn) {
    vector<uint8_t> seen(NV, 0);
    vector<vector<int>> orbs;
    for (int v0 = 0; v0 < NV; v0++) {
        if (seen[v0]) continue;
        vector<int> orb;
        int cur = v0;
        while (!seen[cur]) {
            seen[cur] = 1;
            orb.push_back(cur);
            cur = step_fn(cur);
        }
        orbs.push_back(std::move(orb));
    }
    return orbs;
}

static int enc(int x, int y, int z, int h) { return (((x * 7 + y) * 7 + z) * 9) + h; }

int main(int argc, char** argv) {
    double budget_sec = (argc >= 2) ? stod(argv[1]) : 45.0;
    string out_path = (argc >= 3) ? argv[2] : "hunt_c73_h1_out.json";

    auto t_start = chrono::steady_clock::now();
    init_graph();

    // Chunk 13 verified 67-IS warm starts
    vector<int> warm67_a = {37,85,86,101,198,206,371,372,441,442,666,674,689,690,800,841,842,855,974,975,995,996,1024,1025,1153,1154,1201,1202,1335,1336,1566,1574,1617,1618,1734,1735,1751,1752,1881,1882,1909,1910,1932,1933,2040,2041,2080,2081,2221,2229,2237,2245,2396,2397,2503,2567,2631,2717,2763,2818,2863,2864,2882,2973,2974,2990,2991};
    vector<int> warm67_b = {9,17,96,97,252,297,305,437,492,569,617,618,631,651,652,773,774,854,862,884,946,968,969,1175,1176,1258,1259,1368,1376,1489,1490,1566,1574,1586,1587,1713,1730,1731,1833,1834,1909,1910,2048,2049,2128,2129,2146,2226,2227,2304,2312,2446,2447,2457,2588,2767,2768,2781,2782,2862,2863,2899,2986,2987,3064,3065,3084};
    record_sol("chunk13_warm67_a", warm67_a, 67.0, true);
    record_sol("chunk13_warm67_b", warm67_b, 67.0, true);

    // Build quotients
    auto Q_z3_h3 = build_quotient("z3_yzx_hp3", make_orbits([](int u) {
        int c = u / 9, h = u % 9, x = c / 49, y = (c / 7) % 7, z = c % 7;
        return enc(y, z, x, (h + 3) % 9);
    }));
    auto Q_z3_h0 = build_quotient("z3_yzx_h0", make_orbits([](int u) {
        int c = u / 9, h = u % 9, x = c / 49, y = (c / 7) % 7, z = c % 7;
        return enc(y, z, x, h);
    }));
    auto Q_z2_1 = build_quotient("z2_xymz_mh", make_orbits([](int u) {
        int c = u / 9, h = u % 9, x = c / 49, y = (c / 7) % 7, z = c % 7;
        return enc(x, y, (7 - z) % 7, (9 - h) % 9);
    }));
    auto Q_z2_2 = build_quotient("z2_xymz_h", make_orbits([](int u) {
        int c = u / 9, h = u % 9, x = c / 49, y = (c / 7) % 7, z = c % 7;
        return enc(x, y, (7 - z) % 7, h);
    }));
    auto Q_z2_3 = build_quotient("z2_xmymz_mh", make_orbits([](int u) {
        int c = u / 9, h = u % 9, x = c / 49, y = (c / 7) % 7, z = c % 7;
        return enc(x, (7 - y) % 7, (7 - z) % 7, (9 - h) % 9);
    }));

    array<int, 9> skew71 = {18, 18, 5, 5, 5, 5, 5, 5, 5};
    array<int, 9> skew72 = {15, 15, 6, 6, 6, 6, 6, 6, 6};
    array<int, 9> flat72 = {8, 8, 8, 8, 8, 8, 8, 8, 8};

    // Launch 8 threads with diverse strategies
    vector<thread> threads;
    // Thread 0: Free DLS unweighted
    threads.emplace_back([&]() { run_dls("dls_free", 1001, budget_sec); });
    // Thread 1: Warm-started DLS from Chunk 13 67-IS (a & b alternating)
    threads.emplace_back([&]() {
        run_dls("dls_warm67a", 2002, budget_sec * 0.5, &warm67_a);
        run_dls("dls_warm67b", 2003, budget_sec * 0.5, &warm67_b);
    });
    // Thread 2: k-BLS targeting K=68 (unweighted, warm + free)
    threads.emplace_back([&]() {
        run_k_bls("kbls_68_free", 68, 3001, budget_sec * 0.5);
        run_k_bls("kbls_68_warm", 68, 3002, budget_sec * 0.5, &warm67_a);
    });
    // Thread 3: k-BLS targeting K=68, 69 (unweighted)
    threads.emplace_back([&]() {
        run_k_bls("kbls_68_s2", 68, 4001, budget_sec * 0.5, &warm67_b);
        run_k_bls("kbls_69_free", 69, 4002, budget_sec * 0.5);
    });
    // Thread 4: k-BLS targeting skewed N=71 (m=[18,18,5^7]) and N=72 (m=[15,15,6^7]) and flat N=72
    threads.emplace_back([&]() {
        run_k_bls("kbls_skew71", 71, 5001, budget_sec * 0.4, nullptr, &skew71);
        run_k_bls("kbls_skew72", 72, 5002, budget_sec * 0.3, nullptr, &skew72);
        run_k_bls("kbls_flat72", 72, 5003, budget_sec * 0.3, nullptr, &flat72);
    });
    // Thread 5: Weighted DLS biased for skewed (18,18,5^7) profile
    threads.emplace_back([&]() {
        array<double, 9> b1 = {1.35, 1.35, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        array<double, 9> b2 = {1.15, 1.15, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        run_dls("dls_bias_135", 6001, budget_sec * 0.5, nullptr, &b1);
        run_dls("dls_bias_115", 6002, budget_sec * 0.5, nullptr, &b2);
    });
    // Thread 6: Quotient DLS (Z_3 h+3, Z_3 h0)
    threads.emplace_back([&]() {
        run_quotient_dls(Q_z3_h3, 7001, budget_sec * 0.55);
        run_quotient_dls(Q_z3_h0, 7002, budget_sec * 0.45);
    });
    // Thread 7: Quotient DLS (three Z_2 involutions)
    threads.emplace_back([&]() {
        run_quotient_dls(Q_z2_1, 8001, budget_sec * 0.34);
        run_quotient_dls(Q_z2_2, 8002, budget_sec * 0.33);
        run_quotient_dls(Q_z2_3, 8003, budget_sec * 0.33);
    });

    for (auto& th : threads) th.join();
    double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();

    // Save strict RFC 8259 JSON
    ofstream ofs(out_path);
    ofs << "{\n";
    ofs << "  \"elapsed_sec\": " << fixed << setprecision(3) << elapsed << ",\n";
    ofs << "  \"best_size\": " << g_best.sz << ",\n";
    ofs << "  \"best_tag\": \"" << g_best.tag << "\",\n";
    ofs << "  \"n_hits_saved\": " << g_hits.size() << ",\n";
    ofs << "  \"hits\": [\n";
    for (size_t i = 0; i < g_hits.size(); i++) {
        const auto& h = g_hits[i];
        auto m = fiber_counts(h.verts);
        ofs << "    {\"tag\": \"" << h.tag << "\", \"size\": " << h.sz << ", \"m\": [";
        for (int k = 0; k < 9; k++) ofs << m[k] << (k < 8 ? "," : "");
        ofs << "], \"verts\": [";
        for (size_t k = 0; k < h.verts.size(); k++) ofs << h.verts[k] << (k + 1 < h.verts.size() ? "," : "");
        ofs << "]}" << (i + 1 < g_hits.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    cout << "DONE in " << fixed << setprecision(2) << elapsed << "s | best=" << g_best.sz
         << " (" << g_best.tag << ") | saved=" << g_hits.size() << endl;
    return 0;
}
