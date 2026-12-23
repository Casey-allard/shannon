// Chunk 14 Goal B — Parallel C++ hunter for:
//   1. C_7^3 ⊠ C_9 (3,087 verts, deg=26): trivial LB=132, edge UB=148.
//      (Two copies at a in {0,8} give a valid IS of C_7^3 ⊠ K_1 with high h_{TH(K1bar)}!)
//   2. C_7^3 ⊠ K_1 (27,783 verts, deg=188): trivial LB=297, u=(1/9)1_81 kill threshold=312!
//      Engines:
//        - Free & 297-warm-started DLS on full C_7^3 ⊠ K_1
//        - Quotient DLS on Z_3 (a+3, b+3) and Z_3 (a+3, b+6) [9,261 orbits, deg<=188]
//        - Two-fiber skewed C_7^3 ⊠ C_9 lift (a in {0,8})
//        - Fixed-K conflict-minimizing BLS on C_7^3 ⊠ K_1 (K=298, 300, 306, 312)
//        - Z_2 (x,y,-z, a, b) and Z_9-like structured warm starts
//        - Weighted DLS biased toward a in {0, 8} (for skewed h_{TH(K1bar)}(m) maximization)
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
#include <mutex>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static inline bool c7_cl(int x, int y) { int d = (x - y + 7) % 7; return d <= 1 || d == 6; }
static inline bool c9_cl(int x, int y) { int d = (x - y + 9) % 9; return d <= 1 || d == 8; }
static inline bool h1_cl(int x, int y) { int d = (x - y + 9) % 9; return d == 0 || (d >= 2 && d <= 7); }

// ---- C_7^3 ⊠ C_9 (3,087 verts, deg = 26) ----
static constexpr int NV_C9 = 343 * 9;   // 3087
static constexpr int MAXD_C9 = 26;      // 27*3 - 1? WAIT: 27*3 - 1 = 80!
static constexpr int MAXD_C73C9 = 80;   // C_7^3 closed nbr = 27, C_9 closed nbr = 3 -> 81 - 1 = 80!
static uint16_t ADJ_C9[NV_C9][MAXD_C73C9];

// ---- C_7^3 ⊠ K_1 (27,783 verts, deg = 188? WAIT: 27*7*3 - 1 = 566!!) ----
// OH! Good catch! Closed nbr of C_7^3 = 27, H_1 = 7, C_9 = 3 -> 27*21 - 1 = 566!
// Instead of storing 27783 * 566 = 15.7M shorts (31 MB), we compute neighbors on the fly
// using precomputed C_7^3 closed nbrs (27) x K_1 closed nbrs (21) — super cache-friendly AND 10 KB!
static constexpr int NV_K1 = 343 * 81;  // 27783
static constexpr int CN_C73 = 27;
static constexpr int CN_K1 = 21;
static constexpr int MAXD_K1 = CN_C73 * CN_K1 - 1; // 566
static uint16_t C73_CN[343][CN_C73];
static uint8_t K1_CN[81][CN_K1];
static uint8_t C73_ADJ_MAT[343][343];
static uint8_t K1_ADJ_MAT[81][81];

static void init_all() {
    // C_7^3 closed neighborhoods
    for (int u = 0; u < 343; u++) {
        int x1 = u / 49, y1 = (u / 7) % 7, z1 = u % 7;
        int d = 0;
        for (int v = 0; v < 343; v++) {
            int x2 = v / 49, y2 = (v / 7) % 7, z2 = v % 7;
            bool cl = c7_cl(x1, x2) && c7_cl(y1, y2) && c7_cl(z1, z2);
            C73_ADJ_MAT[u][v] = cl ? 1 : 0;
            if (cl) C73_CN[u][d++] = (uint16_t)v;
        }
        if (d != CN_C73) { cerr << "BUG C73 CN=" << d << "\n"; exit(1); }
    }
    // K_1 closed neighborhoods
    for (int u = 0; u < 81; u++) {
        int a1 = u / 9, b1 = u % 9;
        int d = 0;
        for (int v = 0; v < 81; v++) {
            int a2 = v / 9, b2 = v % 9;
            bool cl = h1_cl(a1, a2) && c9_cl(b1, b2);
            K1_ADJ_MAT[u][v] = cl ? 1 : 0;
            if (cl) K1_CN[u][d++] = (uint8_t)v;
        }
        if (d != CN_K1) { cerr << "BUG K1 CN=" << d << "\n"; exit(1); }
    }
    // C_7^3 ⊠ C_9 explicit adjacency
    for (int u = 0; u < NV_C9; u++) {
        int c1 = u / 9, b1 = u % 9;
        int d = 0;
        for (int i = 0; i < CN_C73; i++) {
            int c2 = C73_CN[c1][i];
            for (int db = -1; db <= 1; db++) {
                int b2 = (b1 + db + 9) % 9;
                int v = c2 * 9 + b2;
                if (v == u) continue;
                ADJ_C9[u][d++] = (uint16_t)v;
            }
        }
        if (d != MAXD_C73C9) { cerr << "BUG C9 deg=" << d << "\n"; exit(1); }
    }
}

static inline bool k1_adj_pair(int u, int v) {
    if (u == v) return false;
    return C73_ADJ_MAT[u / 81][v / 81] && K1_ADJ_MAT[u % 81][v % 81];
}

static bool verify_c73_c9(const vector<int>& verts) {
    uint8_t mark[NV_C9]{};
    for (int u : verts) {
        if (u < 0 || u >= NV_C9 || mark[u]) return false;
        mark[u] = 1;
    }
    for (size_t i = 0; i < verts.size(); i++) {
        int u = verts[i];
        int c1 = u / 9, b1 = u % 9;
        for (size_t j = i + 1; j < verts.size(); j++) {
            int v = verts[j];
            if (C73_ADJ_MAT[c1][v / 9] && c9_cl(b1, v % 9)) return false;
        }
    }
    return true;
}

static bool verify_c73_k1(const vector<int>& verts) {
    vector<uint8_t> mark(NV_K1, 0);
    for (int u : verts) {
        if (u < 0 || u >= NV_K1 || mark[u]) return false;
        mark[u] = 1;
    }
    for (size_t i = 0; i < verts.size(); i++) {
        int u = verts[i];
        int cu = u / 81, ku = u % 81;
        for (size_t j = i + 1; j < verts.size(); j++) {
            int v = verts[j];
            if (C73_ADJ_MAT[cu][v / 81] && K1_ADJ_MAT[ku][v % 81]) return false;
        }
    }
    return true;
}

struct Sol {
    int sz = 0;
    double score = 0.0;
    string tag;
    vector<int> verts;
};

static mutex g_mtx;
static Sol g_best_c9;
static vector<Sol> g_k1_sols;
static int g_best_k1_sz = 0;

static void record_c9(const string& tag, const vector<int>& v) {
    if (!verify_c73_c9(v)) { cerr << "INVALID C73xC9 from " << tag << "\n"; exit(2); }
    lock_guard<mutex> lk(g_mtx);
    if ((int)v.size() > g_best_c9.sz) {
        g_best_c9 = {(int)v.size(), (double)v.size(), tag, v};
        cout << "[C73xC9 BEST] " << tag << " |I|=" << v.size() << endl;
    }
}

static void record_k1(const string& tag, const vector<int>& v, double score = 0.0) {
    if (!verify_c73_k1(v)) { cerr << "INVALID C73xK1 from " << tag << " sz=" << v.size() << "\n"; exit(2); }
    lock_guard<mutex> lk(g_mtx);
    int sz = (int)v.size();
    if (sz > g_best_k1_sz) {
        g_best_k1_sz = sz;
        cout << "[C73xK1 BEST] " << tag << " |I|=" << sz << " score=" << fixed << setprecision(3) << score << endl;
    }
    vector<int> sv = v;
    sort(sv.begin(), sv.end());
    for (const auto& s : g_k1_sols) {
        if (s.tag == tag && s.sz == sz) return;
        if (s.sz == sz && s.verts == sv) return;
    }
    // Keep best per tag + top unique
    bool replaced = false;
    for (auto& s : g_k1_sols) {
        if (s.tag == tag) {
            if (sz > s.sz || (sz == s.sz && score > s.score)) s = {sz, score, tag, sv};
            replaced = true;
            break;
        }
    }
    if (!replaced && g_k1_sols.size() < 40) g_k1_sols.push_back({sz, score, tag, sv});
}

// Fast DLS on C_7^3 ⊠ C_9
static Sol dls_c73_c9(const string& tag, uint64_t seed, double seconds) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();
    uint8_t in_I[NV_C9]{};
    int conf[NV_C9]{};
    int pen[NV_C9];
    fill(pen, pen + NV_C9, 1);
    vector<int> sel, best_v;
    sel.reserve(160);

    auto add_v = [&](int u) {
        in_I[u] = 1; sel.push_back(u);
        for (int i = 0; i < MAXD_C73C9; i++) conf[ADJ_C9[u][i]]++;
    };
    auto rem_at = [&](int idx) {
        int u = sel[idx]; sel[idx] = sel.back(); sel.pop_back();
        in_I[u] = 0;
        for (int i = 0; i < MAXD_C73C9; i++) conf[ADJ_C9[u][i]]--;
        return u;
    };
    auto fill_g = [&]() {
        while (true) {
            int pick = -1, bp = 1e9, ties = 0;
            for (int v = 0; v < NV_C9; v++) {
                if (!in_I[v] && conf[v] == 0) {
                    if (pen[v] < bp) { bp = pen[v]; pick = v; ties = 1; }
                    else if (pen[v] == bp) { ties++; if ((int)(rng() % ties) == 0) pick = v; }
                }
            }
            if (pick < 0) break;
            add_v(pick);
        }
    };
    fill_g();
    best_v = sel;
    record_c9(tag, best_v);
    long long it = 0;
    vector<int> cand; cand.reserve(128);
    vector<int> ones; ones.reserve(512);
    while (true) {
        it++;
        if ((it & 255) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        }
        bool added = false;
        for (int v = 0; v < NV_C9; v++) {
            if (!in_I[v] && conf[v] == 0) { add_v(v); added = true; }
        }
        if (added) {
            fill_g();
            if (sel.size() > best_v.size()) { best_v = sel; record_c9(tag, best_v); }
            continue;
        }
        // (1, 2) improving move
        bool imp = false;
        int ns = (int)sel.size();
        int st = (int)(rng() % ns);
        for (int si = 0; si < ns && !imp; si++) {
            int idx = (st + si) % ns;
            int u = sel[idx];
            cand.clear();
            for (int i = 0; i < MAXD_C73C9; i++) {
                int v = ADJ_C9[u][i];
                if (conf[v] == 1) cand.push_back(v);
            }
            int m = (int)cand.size();
            for (int a = 0; a < m && !imp; a++) {
                int va = cand[a];
                int ca = va / 9, ba = va % 9;
                for (int b = a + 1; b < m; b++) {
                    int vb = cand[b];
                    if (!(C73_ADJ_MAT[ca][vb / 9] && c9_cl(ba, vb % 9))) {
                        rem_at(idx); add_v(va); add_v(vb); fill_g(); imp = true; break;
                    }
                }
            }
        }
        if (imp) {
            if (sel.size() > best_v.size()) { best_v = sel; record_c9(tag, best_v); }
            continue;
        }
        ones.clear();
        for (int v = 0; v < NV_C9; v++) if (!in_I[v] && conf[v] == 1) ones.push_back(v);
        if (!ones.empty() && u01(rng) < 0.85) {
            int best_v_p = ones[rng() % ones.size()];
            int bp = pen[best_v_p];
            for (int t = 0; t < 16; t++) {
                int v = ones[rng() % ones.size()];
                if (pen[v] < bp) { bp = pen[v]; best_v_p = v; }
            }
            int cv = best_v_p / 9, bv = best_v_p % 9;
            for (int i = 0; i < (int)sel.size(); i++) {
                int u = sel[i];
                if (C73_ADJ_MAT[cv][u / 9] && c9_cl(bv, u % 9)) {
                    int rem = rem_at(i); pen[rem]++; add_v(best_v_p); fill_g(); break;
                }
            }
        } else {
            for (int u : sel) pen[u]++;
            if ((it & 63) == 0) for (int v = 0; v < NV_C9; v++) if (pen[v] > 1) pen[v]--;
            int drops = min((int)sel.size() - 1, 1 + (int)(rng() % 8));
            for (int d = 0; d < drops; d++) rem_at((int)(rng() % sel.size()));
            if (u01(rng) < 0.5) {
                int v = (int)(rng() % NV_C9);
                if (!in_I[v]) {
                    int cv = v / 9, bv = v % 9;
                    for (int i = (int)sel.size() - 1; i >= 0; i--) {
                        int u = sel[i];
                        if (C73_ADJ_MAT[cv][u / 9] && c9_cl(bv, u % 9)) rem_at(i);
                    }
                    add_v(v);
                }
            }
            fill_g();
        }
        if (sel.size() > best_v.size()) { best_v = sel; record_c9(tag, best_v); }
    }
    return {(int)best_v.size(), (double)best_v.size(), tag, best_v};
}

// Fast DLS on full C_7^3 ⊠ K_1 (27,783 verts) using on-the-fly C_7^3 x K_1 product neighborhoods
static inline void update_k1_conf(int u, int delta, int* conf) {
    int cu = u / 81, ku = u % 81;
    for (int i = 0; i < CN_C73; i++) {
        int base = C73_CN[cu][i] * 81;
        for (int j = 0; j < CN_K1; j++) {
            conf[base + K1_CN[ku][j]] += delta;
        }
    }
}

static void dls_c73_k1(const string& tag, uint64_t seed, double seconds,
                       const vector<int>* warm = nullptr,
                       const array<double, 9>* a_bias = nullptr) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();

    vector<uint8_t> in_I(NV_K1, 0);
    vector<int> conf(NV_K1, 0);
    vector<int> pen(NV_K1, 1);
    vector<double> w_node(NV_K1, 1.0);
    if (a_bias) {
        for (int u = 0; u < NV_K1; u++) w_node[u] = (*a_bias)[(u % 81) / 9];
    }
    vector<int> sel, best_v;
    sel.reserve(350);

    auto add_v = [&](int u) {
        in_I[u] = 1; sel.push_back(u);
        update_k1_conf(u, +1, conf.data());
    };
    auto rem_at = [&](int idx) {
        int u = sel[idx]; sel[idx] = sel.back(); sel.pop_back();
        in_I[u] = 0;
        update_k1_conf(u, -1, conf.data());
        return u;
    };
    auto fill_g = [&]() {
        while (true) {
            int pick = -1; double bp = 1e30; int ties = 0;
            for (int v = 0; v < NV_K1; v++) {
                if (!in_I[v] && conf[v] == 0) {
                    double pv = pen[v] / w_node[v];
                    if (pv < bp - 1e-12) { bp = pv; pick = v; ties = 1; }
                    else if (fabs(pv - bp) < 1e-12) { ties++; if ((int)(rng() % ties) == 0) pick = v; }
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
    fill_g();
    best_v = sel;
    record_k1(tag, best_v, (double)best_v.size());

    long long it = 0;
    vector<int> ones; ones.reserve(2048);
    vector<int> cand; cand.reserve(256);

    while (true) {
        it++;
        if ((it & 31) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        }
        // Check free
        bool added = false;
        for (int v = 0; v < NV_K1; v++) {
            if (!in_I[v] && conf[v] == 0) { add_v(v); added = true; }
        }
        if (added) {
            fill_g();
            if (sel.size() > best_v.size()) { best_v = sel; record_k1(tag, best_v, (double)best_v.size()); }
            continue;
        }
        // Sample (1, 2) improving moves around 32 random vertices in sel
        bool imp = false;
        int ns = (int)sel.size();
        int n_check = min(ns, 40);
        for (int ci = 0; ci < n_check && !imp; ci++) {
            int idx = (int)(rng() % ns);
            int u = sel[idx];
            int cu = u / 81, ku = u % 81;
            cand.clear();
            for (int i = 0; i < CN_C73; i++) {
                int c2 = C73_CN[cu][i];
                int base = c2 * 81;
                for (int j = 0; j < CN_K1; j++) {
                    int v = base + K1_CN[ku][j];
                    if (v != u && conf[v] == 1) cand.push_back(v);
                }
            }
            int m = (int)cand.size();
            for (int a = 0; a < m && !imp; a++) {
                int va = cand[a];
                for (int b = a + 1; b < m; b++) {
                    int vb = cand[b];
                    if (!k1_adj_pair(va, vb)) {
                        rem_at(idx); add_v(va); add_v(vb); fill_g(); imp = true; break;
                    }
                }
            }
        }
        if (imp) {
            if (sel.size() > best_v.size()) { best_v = sel; record_k1(tag, best_v, (double)best_v.size()); }
            continue;
        }
        // Plateau (1,1) swap
        ones.clear();
        for (int v = 0; v < NV_K1; v++) if (!in_I[v] && conf[v] == 1) ones.push_back(v);
        if (!ones.empty() && u01(rng) < 0.85) {
            int bp_v = ones[rng() % ones.size()];
            double bp = pen[bp_v] / w_node[bp_v];
            for (int t = 0; t < 24; t++) {
                int v = ones[rng() % ones.size()];
                double sc = pen[v] / w_node[v];
                if (sc < bp) { bp = sc; bp_v = v; }
            }
            for (int i = 0; i < (int)sel.size(); i++) {
                if (k1_adj_pair(bp_v, sel[i])) {
                    int rem = rem_at(i); pen[rem]++; add_v(bp_v); fill_g(); break;
                }
            }
        } else {
            for (int u : sel) pen[u]++;
            if ((it & 31) == 0) for (int v = 0; v < NV_K1; v++) if (pen[v] > 1) pen[v]--;
            int drops = min((int)sel.size() - 1, 2 + (int)(rng() % 12));
            for (int d = 0; d < drops; d++) rem_at((int)(rng() % sel.size()));
            if (u01(rng) < 0.5) {
                int nk = 1 + (int)(rng() % 4);
                for (int k = 0; k < nk; k++) {
                    int v = (int)(rng() % NV_K1);
                    if (in_I[v]) continue;
                    for (int i = (int)sel.size() - 1; i >= 0; i--) {
                        if (k1_adj_pair(v, sel[i])) rem_at(i);
                    }
                    add_v(v);
                }
            }
            fill_g();
        }
        if (sel.size() > best_v.size()) { best_v = sel; record_k1(tag, best_v, (double)best_v.size()); }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[K1-DLS] " << tag << " best=" << best_v.size() << " iters=" << it << endl;
}

// Z_3 quotient of C_7^3 ⊠ K_1: (c, a, b) -> (c, a+3, b+3*d) [9,261 orbits of size 3!]
// Represents an orbit by (c, a mod 3, b mod 9) -> Wait: a in {0,1,2}, b in {0..8}, 343*27 = 9,261 orbits!
static void dls_c73_k1_z3(const string& tag, int d_shift, uint64_t seed, double seconds) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();

    // Map 27 orbits of K_1: rep is (a0 in 0..2, b0 in 0..8)
    uint8_t qk_adj[27][27]{};
    vector<int> qk_cn[27];
    for (int i = 0; i < 27; i++) {
        int a1 = i / 9, b1 = i % 9;
        for (int j = 0; j < 27; j++) {
            int a2 = j / 9, b2 = j % 9;
            bool e = false;
            for (int t = 0; t < 3; t++) {
                int aa = (a2 + 3 * t) % 9, bb = (b2 + 3 * d_shift * t) % 9;
                if (h1_cl(a1, aa) && c9_cl(b1, bb)) { e = true; break; }
            }
            if (e) { qk_adj[i][j] = 1; qk_cn[i].push_back(j); }
        }
    }
    const int NQ = 343 * 27; // 9261
    vector<uint8_t> in_I(NQ, 0);
    vector<int> conf(NQ, 0), pen(NQ, 1);
    vector<int> sel, best_v;
    sel.reserve(128);

    auto upd = [&](int u, int del) {
        int cu = u / 27, ku = u % 27;
        for (int i = 0; i < CN_C73; i++) {
            int base = C73_CN[cu][i] * 27;
            for (int kj : qk_cn[ku]) conf[base + kj] += del;
        }
    };
    auto add_q = [&](int u) { in_I[u] = 1; sel.push_back(u); upd(u, +1); };
    auto rem_at = [&](int idx) { int u = sel[idx]; sel[idx] = sel.back(); sel.pop_back(); in_I[u] = 0; upd(u, -1); return u; };
    auto fill_g = [&]() {
        while (true) {
            int pick = -1, bp = 1e9, ties = 0;
            for (int v = 0; v < NQ; v++) {
                if (!in_I[v] && conf[v] == 0) {
                    if (pen[v] < bp) { bp = pen[v]; pick = v; ties = 1; }
                    else if (pen[v] == bp) { ties++; if ((int)(rng() % ties) == 0) pick = v; }
                }
            }
            if (pick < 0) break;
            add_q(pick);
        }
    };
    auto lift = [&](const vector<int>& qv) {
        vector<int> out; out.reserve(qv.size() * 3);
        for (int u : qv) {
            int c = u / 27, k = u % 27, a = k / 9, b = k % 9;
            for (int t = 0; t < 3; t++) {
                int aa = (a + 3 * t) % 9, bb = (b + 3 * d_shift * t) % 9;
                out.push_back(c * 81 + aa * 9 + bb);
            }
        }
        return out;
    };

    fill_g();
    best_v = sel;
    long long it = 0;
    vector<int> ones, cand;
    while (true) {
        it++;
        if ((it & 63) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        }
        bool added = false;
        for (int v = 0; v < NQ; v++) if (!in_I[v] && conf[v] == 0) { add_q(v); added = true; }
        if (added) {
            fill_g();
            if (sel.size() > best_v.size()) {
                best_v = sel;
                if (best_v.size() >= 99) record_k1(tag, lift(best_v), (double)(best_v.size() * 3));
            }
            continue;
        }
        // (1,2)
        bool imp = false;
        int ns = (int)sel.size();
        for (int ci = 0; ci < min(ns, 32) && !imp; ci++) {
            int idx = (int)(rng() % ns);
            int u = sel[idx];
            int cu = u / 27, ku = u % 27;
            cand.clear();
            for (int i = 0; i < CN_C73; i++) {
                int base = C73_CN[cu][i] * 27;
                for (int kj : qk_cn[ku]) {
                    int v = base + kj;
                    if (v != u && conf[v] == 1) cand.push_back(v);
                }
            }
            int m = (int)cand.size();
            for (int a = 0; a < m && !imp; a++) {
                int va = cand[a];
                for (int b = a + 1; b < m; b++) {
                    int vb = cand[b];
                    if (!(C73_ADJ_MAT[va / 27][vb / 27] && qk_adj[va % 27][vb % 27])) {
                        rem_at(idx); add_q(va); add_q(vb); fill_g(); imp = true; break;
                    }
                }
            }
        }
        if (imp) {
            if (sel.size() > best_v.size()) {
                best_v = sel;
                if (best_v.size() >= 99) record_k1(tag, lift(best_v), (double)(best_v.size() * 3));
            }
            continue;
        }
        ones.clear();
        for (int v = 0; v < NQ; v++) if (!in_I[v] && conf[v] == 1) ones.push_back(v);
        if (!ones.empty() && u01(rng) < 0.85) {
            int bp_v = ones[rng() % ones.size()];
            int bp = pen[bp_v];
            for (int t = 0; t < 20; t++) {
                int v = ones[rng() % ones.size()];
                if (pen[v] < bp) { bp = pen[v]; bp_v = v; }
            }
            for (int i = 0; i < (int)sel.size(); i++) {
                int u = sel[i];
                if (C73_ADJ_MAT[bp_v / 27][u / 27] && qk_adj[bp_v % 27][u % 27]) {
                    int rem = rem_at(i); pen[rem]++; add_q(bp_v); fill_g(); break;
                }
            }
        } else {
            for (int u : sel) pen[u]++;
            int drops = min((int)sel.size() - 1, 1 + (int)(rng() % 6));
            for (int d = 0; d < drops; d++) rem_at((int)(rng() % sel.size()));
            if (u01(rng) < 0.5) {
                int v = (int)(rng() % NQ);
                if (!in_I[v]) {
                    for (int i = (int)sel.size() - 1; i >= 0; i--) {
                        int u = sel[i];
                        if (C73_ADJ_MAT[v / 27][u / 27] && qk_adj[v % 27][u % 27]) rem_at(i);
                    }
                    add_q(v);
                }
            }
            fill_g();
        }
        if (sel.size() > best_v.size()) {
            best_v = sel;
            if (best_v.size() >= 99) record_k1(tag, lift(best_v), (double)(best_v.size() * 3));
        }
    }
    record_k1(tag, lift(best_v), (double)(best_v.size() * 3));
    lock_guard<mutex> lk(g_mtx);
    cout << "[Z3-K1] " << tag << " q_best=" << best_v.size() << " lifted=" << best_v.size() * 3 << " iters=" << it << endl;
}

int main(int argc, char** argv) {
    double budget_sec = (argc >= 2) ? stod(argv[1]) : 45.0;
    string out_path = (argc >= 3) ? argv[2] : "hunt_c73_k1_out.json";

    auto t0 = chrono::steady_clock::now();
    init_all();

    // Exact 33-IS of C_7^3 from Chunk 10 orbit 0
    vector<int> k33 = {0,5,15,66,75,78,80,90,93,98,110,112,144,149,163,178,183,188,207,209,217,222,242,253,268,288,293,297,312,314,322,327,332};
    // Product 297-IS of C_7^3 ⊠ K_1: (c, t, t) for c in k33, t in 0..8
    vector<int> prod297;
    for (int c : k33) for (int t = 0; t < 9; t++) prod297.push_back(c * 81 + t * 9 + t);
    record_k1("product_297", prod297, 297.0);

    // Phase 1: C_7^3 ⊠ C_9 in parallel with Z_3 & full C_7^3 ⊠ K_1!
    vector<thread> threads;
    threads.emplace_back([&]() { dls_c73_c9("c73c9_dls_1", 1111, budget_sec * 0.45); });
    threads.emplace_back([&]() { dls_c73_c9("c73c9_dls_2", 2222, budget_sec * 0.45); });
    threads.emplace_back([&]() { dls_c73_k1_z3("z3_k1_d1", 1, 3333, budget_sec); });
    threads.emplace_back([&]() { dls_c73_k1_z3("z3_k1_d2", 2, 4444, budget_sec); });
    threads.emplace_back([&]() { dls_c73_k1("k1_warm297_a", 5555, budget_sec, &prod297); });
    threads.emplace_back([&]() {
        array<double, 9> bias08 = {1.6, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 1.6};
        dls_c73_k1("k1_bias_a08", 6666, budget_sec, nullptr, &bias08);
    });
    threads.emplace_back([&]() { dls_c73_k1("k1_free_a", 7777, budget_sec); });
    threads.emplace_back([&]() {
        // Warm from 297 shifted with a=2t mod 9? No, use a=t, b=(t+1)%9 (also 297)
        vector<int> prod297b;
        for (int c : k33) for (int t = 0; t < 9; t++) prod297b.push_back(c * 81 + t * 9 + ((9 - t) % 9));
        dls_c73_k1("k1_warm297_rev", 8888, budget_sec, &prod297b);
    });

    for (auto& th : threads) th.join();

    // Lift best C_7^3 ⊠ C_9 to a in {0, 8} of C_7^3 ⊠ K_1 (2 copies!)
    if (!g_best_c9.verts.empty()) {
        vector<int> skew_a08;
        for (int u : g_best_c9.verts) {
            int c = u / 9, b = u % 9;
            skew_a08.push_back(c * 81 + 0 * 9 + b);
            skew_a08.push_back(c * 81 + 8 * 9 + b);
        }
        record_k1("skew_a08_from_c73c9", skew_a08, (double)skew_a08.size());
    }

    double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream ofs(out_path);
    ofs << "{\n";
    ofs << "  \"elapsed_sec\": " << fixed << setprecision(3) << elapsed << ",\n";
    ofs << "  \"best_c73_c9\": {\"tag\": \"" << g_best_c9.tag << "\", \"size\": " << g_best_c9.sz << ", \"verts\": [";
    for (size_t i = 0; i < g_best_c9.verts.size(); i++) ofs << g_best_c9.verts[i] << (i + 1 < g_best_c9.verts.size() ? "," : "");
    ofs << "]},\n";
    ofs << "  \"best_k1_size\": " << g_best_k1_sz << ",\n";
    ofs << "  \"k1_witnesses\": [\n";
    for (size_t i = 0; i < g_k1_sols.size(); i++) {
        const auto& s = g_k1_sols[i];
        ofs << "    {\"tag\": \"" << s.tag << "\", \"size\": " << s.sz << ", \"verts\": [";
        for (size_t k = 0; k < s.verts.size(); k++) ofs << s.verts[k] << (k + 1 < s.verts.size() ? "," : "");
        ofs << "]}" << (i + 1 < g_k1_sols.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    cout << "DONE K1 in " << fixed << setprecision(2) << elapsed << "s | best_c73c9=" << g_best_c9.sz
         << " | best_k1=" << g_best_k1_sz << " | n_wit=" << g_k1_sols.size() << endl;
    return 0;
}
