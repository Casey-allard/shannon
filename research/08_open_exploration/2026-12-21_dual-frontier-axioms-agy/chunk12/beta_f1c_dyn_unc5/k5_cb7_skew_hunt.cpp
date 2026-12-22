// Chunk 12 Goal B: Targeted skewed hunt on C_7^4 ⊠ Cbar_7 (16,807 vertices).
// Targets [20,20,20,20,20,68,68] (|I|=236, h_D=113.176815 > 112.785315) and
// neighboring [a,a,a,a,a,b,b] profiles using the TRUE maximin dual objective
//   score(m) = max_{j} (y_j . m)  (wait: h_D(m) = max_{y in D} y.m; to PREVENT
//   collapsing to [0,0,0,0,0,108,108], we optimize BOTH:
//     (a) capped fiber score sum_w y*_w * min(m_w, cap_w) + bonus*|I|
//     (b) exact K_3-aware fiber-balanced |I| with soft cap m_5, m_6 <= b_cap
//     (c) multi-objective: alpha*|I| + beta*min(m_0..m_4) + gamma*h_est(m)!)
//
// Strategies:
//   1. d4_M108-seeded [a,a,a,a,0,b,b] -> plateau LS (1/2/3-drop) trying to open F_4!
//   2. d4_M108-seeded F_5=F_6=A (size b) + residual R(A) stats & weighted LS on R(A) ⊠ Cbar_7[{0..4}]!
//   3. Full 16,807-vert pure-IS plateau LS with TRUE capped-y* / balanced-skew objectives!
//   4. Partial-overlap (F_5, F_6) seeded from d4_M108 (C + D5, C + D6) + plateau LS!
//   5. All 6 canonical Z_2 quotients (w -> 4-w, pairing 5<->6, 0<->4, 1<->3, fixing 2)
//      with capped-y* and size objectives!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra k5_cb7_skew_hunt.cpp -o k5_cb7_skew_hunt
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
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static constexpr int N4 = 2401;
static constexpr int NW = 7;
static constexpr int NV = N4 * NW; // 16807

// Note: C_7^4 has degree 3^4 - 1 = 80; Cbar_7 has degree 4 (diffs 2,3,4,5).
// In C_7^4 ⊠ Cbar_7, each vertex has 5*81 - 1 = 404 neighbors!
static uint16_t ADJ[NV][404];
static uint8_t N4_CLOS[N4][81]; // closed neighborhood of u in C_7^4 (size 81)
static int N4_OFF[81][4];

static void init_graphs() {
    int k = 0;
    for (int da = -1; da <= 1; da++)
        for (int db = -1; db <= 1; db++)
            for (int dc = -1; dc <= 1; dc++)
                for (int dd = -1; dd <= 1; dd++) {
                    N4_OFF[k][0] = da; N4_OFF[k][1] = db; N4_OFF[k][2] = dc; N4_OFF[k][3] = dd;
                    k++;
                }
    static constexpr int DWS[5] = {0, 2, 3, 4, 5};
    for (int u = 0; u < NV; u++) {
        int w1 = u % 7;
        int t = u / 7;
        int d1 = t % 7, c1 = (t / 7) % 7, b1 = (t / 49) % 7, a1 = t / 343;
        int idx = 0;
        for (int dw : DWS) {
            int w2 = (w1 + dw) % 7;
            for (int i = 0; i < 81; i++) {
                if (dw == 0 && N4_OFF[i][0] == 0 && N4_OFF[i][1] == 0 && N4_OFF[i][2] == 0 && N4_OFF[i][3] == 0)
                    continue;
                int a2 = (a1 + N4_OFF[i][0] + 7) % 7;
                int b2 = (b1 + N4_OFF[i][1] + 7) % 7;
                int c2 = (c1 + N4_OFF[i][2] + 7) % 7;
                int d2 = (d1 + N4_OFF[i][3] + 7) % 7;
                int id4 = ((a2 * 7 + b2) * 7 + c2) * 7 + d2;
                ADJ[u][idx++] = uint16_t(id4 * 7 + w2);
            }
        }
        (void)N4_CLOS;
    }
}

static vector<int> load_d4_m108(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    vector<int> out;
    int a, b, c, d;
    while (f >> a >> b >> c >> d) {
        out.push_back(((a * 7 + b) * 7 + c) * 7 + d);
    }
    return out;
}

static vector<int> n4_closed_nbrs(int id4) {
    int d1 = id4 % 7, c1 = (id4 / 7) % 7, b1 = (id4 / 49) % 7, a1 = id4 / 343;
    vector<int> res; res.reserve(81);
    for (int i = 0; i < 81; i++) {
        int a2 = (a1 + N4_OFF[i][0] + 7) % 7;
        int b2 = (b1 + N4_OFF[i][1] + 7) % 7;
        int c2 = (c1 + N4_OFF[i][2] + 7) % 7;
        int d2 = (d1 + N4_OFF[i][3] + 7) % 7;
        res.push_back(((a2 * 7 + b2) * 7 + c2) * 7 + d2);
    }
    return res;
}

// Compute fast Cbar_7 F1c lower-bound surrogate (piecewise exact supporting hyperplanes)
// and also true |I|. Actually for a profile m, we can keep a bank of K extreme y in D(Cbar_7)
// (all 7 cyclic shifts of y*(20,68) + uniform + skewed) and evaluate h_lb(m) = max_j (y_j . m)!
// Wait: h_D(m) is MAX over y in D, NOT min!
//   For y = [0.4034, 0.5323, 0.3875, 0.5323, 0.4034, 0.5, 0.5]:
//     [0,0,0,0,0,108,108] gives y.m = 108.00!
//     [20,20,20,20,20,68,68] gives y.m = 113.17!
//   For u = (1/r_0)/7 * [1,1,1,1,1,1,1] = 0.465549 * 1_7:
//     [0,0,0,0,0,108,108] gives u.m = 100.56!
//     [20,20,20,20,20,68,68] gives u.m = 109.87!
//   For v_1 = [0.5,0.5,0.5,0.5,0.5,0.379,0.379]: rewards F_0..F_4!
static constexpr double YSTAR_2068[7] = {0.4034, 0.5323, 0.3875, 0.5323, 0.4034, 0.5000, 0.5000};
static constexpr double YSTAR_2460[7] = {0.4250, 0.5150, 0.4150, 0.5150, 0.4250, 0.4820, 0.4820};

struct ScoreObj {
    // mode 0: capped y* (prevents m_5, m_6 > cap56 from getting rewarded, forcing F_0..F_4 up!)
    // mode 1: pure |I|
    // mode 2: y* with F_4 bonus + F_5,F_6 cap
    // mode 3: pure skewed |I| with m_5, m_6 <= cap56 and min(m_0..m_4) bonus
    int mode = 0;
    int cap56 = 72;
    double w_size = 1.0;
    double w_f56_pen = 0.8;
    double w_min04 = 0.0;
    array<double, 7> yw{0.4034, 0.5323, 0.3875, 0.5323, 0.4034, 0.5000, 0.5000};

    inline double eval(const array<int, 7>& m) const {
        if (mode == 1) {
            return double(m[0]+m[1]+m[2]+m[3]+m[4]+m[5]+m[6]);
        }
        double s = 0.0;
        for (int w = 0; w < 5; w++) s += yw[w] * m[w];
        for (int w = 5; w < 7; w++) {
            int eff = min(m[w], cap56);
            int over = max(0, m[w] - cap56);
            s += yw[w] * eff - w_f56_pen * over;
        }
        if (w_min04 > 0.0) {
            int mn = min({m[0], m[1], m[2], m[3], m[4]});
            s += w_min04 * mn;
        }
        return s;
    }

    // Also compute fast approximate h_D lower bound using cyclic shifts of YSTAR_2068 & uniform!
    static inline double h_lb(const array<int, 7>& m) {
        double best = 0.0;
        int sm = 0;
        for (int w = 0; w < 7; w++) sm += m[w];
        best = max(best, (3.2588407547 / 7.0) * sm);
        for (int sh = 0; sh < 7; sh++) {
            double v1 = 0.0, v2 = 0.0;
            for (int w = 0; w < 7; w++) {
                v1 += YSTAR_2068[w] * m[(w + sh) % 7];
                v2 += YSTAR_2460[w] * m[(w + sh) % 7];
            }
            best = max(best, max(v1, v2));
        }
        // Also exact K_3 cliques in Cbar_7!
        static constexpr int K3[7][3] = {
            {0,2,4},{1,3,5},{2,4,6},{3,5,0},{4,6,1},{5,0,2},{6,1,3}
        };
        for (int i = 0; i < 7; i++) {
            best = max(best, double(m[K3[i][0]] + m[K3[i][1]] + m[K3[i][2]]));
        }
        return best;
    }
};

struct LSRes {
    int best_sz = 0;
    double best_score = -1e9;
    double best_h_lb = -1e9;
    array<int, 7> best_m{};
    vector<int> best_verts;
    // Track best h_lb separately too!
    int best_h_sz = 0;
    array<int, 7> best_h_m{};
    vector<int> best_h_verts;
};

static LSRes full_plateau_ls(const ScoreObj& obj, const vector<int>& init_verts,
                             int n_steps, uint64_t seed, bool freeze_f56 = false) {
    mt19937_64 rng(seed);
    static thread_local uint8_t in_I[NV];
    static thread_local int conf[NV];
    memset(in_I, 0, sizeof(in_I));
    memset(conf, 0, sizeof(conf));
    array<int, 7> m{};
    vector<int> sel; sel.reserve(300);
    int cur_sz = 0;

    for (int u : init_verts) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u); m[u % 7]++; cur_sz++;
            for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
        }
    }
    // Greedy fill on allowed fibers (or all fibers)
    vector<int> perm; perm.reserve(NV);
    for (int u = 0; u < NV; u++) {
        if (freeze_f56 && (u % 7 == 5 || u % 7 == 6)) continue;
        perm.push_back(u);
    }
    shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u); m[u % 7]++; cur_sz++;
            for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
        }
    }

    double cur_sc = obj.eval(m);
    double cur_hlb = ScoreObj::h_lb(m);
    LSRes res;
    res.best_score = cur_sc; res.best_sz = cur_sz; res.best_m = m;
    res.best_h_lb = cur_hlb; res.best_h_sz = cur_sz; res.best_h_m = m;
    vector<uint8_t> best_in(in_I, in_I + NV);
    vector<uint8_t> best_h_in(in_I, in_I + NV);

    // Track movable indices (if freeze_f56, don't drop F_5/F_6 vertices!)
    vector<int> mov; mov.reserve(300);
    for (int u : sel) if (!(freeze_f56 && (u % 7 >= 5))) mov.push_back(u);

    vector<int> fc, dr, ad; fc.reserve(1024);
    for (int step = 0; step < n_steps; step++) {
        if (mov.empty()) break;
        double frac = double(step) / double(n_steps);
        double T = 1.6 * pow(0.03 / 1.6, frac);
        int rm = rng() % 10;
        int kd = (rm < 5) ? 1 : (rm < 9 ? 2 : 3);
        if (kd > (int)mov.size()) kd = (int)mov.size();

        dr.clear();
        array<int, 7> old_m = m;
        for (int i = 0; i < kd; i++) {
            int p = rng() % mov.size();
            int u = mov[p]; mov[p] = mov.back(); mov.pop_back();
            in_I[u] = 0; m[u % 7]--; cur_sz--;
            for (int k = 0; k < 404; k++) conf[ADJ[u][k]]--;
            dr.push_back(u);
        }
        fc.clear();
        for (int u : dr) {
            for (int k = 0; k < 404; k++) {
                int v = ADJ[u][k];
                if (freeze_f56 && (v % 7 >= 5)) continue;
                if (!in_I[v] && conf[v] == 0) fc.push_back(v);
            }
            if (!in_I[u] && conf[u] == 0) fc.push_back(u);
        }
        shuffle(fc.begin(), fc.end(), rng);
        // Prefer fibers under target/cap!
        if (rng() % 3 != 0) {
            stable_sort(fc.begin(), fc.end(), [&](int a, int b) {
                int wa = a % 7, wb = b % 7;
                double ga = (wa >= 5 && m[wa] >= obj.cap56) ? -1.0 : obj.yw[wa];
                double gb = (wb >= 5 && m[wb] >= obj.cap56) ? -1.0 : obj.yw[wb];
                return ga > gb;
            });
        }
        ad.clear();
        for (int v : fc) {
            if (!in_I[v] && conf[v] == 0) {
                // Skip adding to F_5/F_6 if strongly over cap in mode 0
                if (!freeze_f56 && obj.mode == 0 && (v % 7 >= 5) && m[v % 7] >= obj.cap56 + 2) continue;
                in_I[v] = 1; mov.push_back(v); ad.push_back(v); m[v % 7]++; cur_sz++;
                for (int k = 0; k < 404; k++) conf[ADJ[v][k]]++;
            }
        }
        double new_sc = obj.eval(m);
        double delta = new_sc - cur_sc;
        if (new_sc > res.best_score + 1e-9) {
            res.best_score = new_sc; res.best_sz = cur_sz; res.best_m = m;
            memcpy(best_in.data(), in_I, NV);
        }
        double new_hlb = ScoreObj::h_lb(m);
        if (new_hlb > res.best_h_lb + 1e-9 || (abs(new_hlb - res.best_h_lb) < 1e-9 && cur_sz > res.best_h_sz)) {
            res.best_h_lb = new_hlb; res.best_h_sz = cur_sz; res.best_h_m = m;
            memcpy(best_h_in.data(), in_I, NV);
        }
        if (delta >= -1e-9 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(delta / T)) {
            cur_sc = new_sc;
        } else {
            for (int v : ad) {
                in_I[v] = 0; m[v % 7]--; cur_sz--;
                for (int k = 0; k < 404; k++) conf[ADJ[v][k]]--;
            }
            mov.resize(mov.size() - ad.size());
            for (int u : dr) {
                in_I[u] = 1; mov.push_back(u); m[u % 7]++; cur_sz++;
                for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
            }
            m = old_m;
        }
    }
    for (int u = 0; u < NV; u++) {
        if (best_in[u]) res.best_verts.push_back(u);
        if (best_h_in[u]) res.best_h_verts.push_back(u);
    }
    return res;
}

// Build a canonical Z_2 quotient under g(a,b,c,d,w) = (s0*a, s1*b, s2*c, s3*d, 4-w) mod 7
// where s_i in {1, -1} (1 = identity, -1 = negation).
struct Z2Quot {
    array<int, 4> s;
    int n_orb = 0;
    vector<int> orb_fib;
    vector<vector<int>> orb_verts;
    vector<uint8_t> valid;
    vector<vector<int>> adj;
};

static Z2Quot build_z2_quot(const array<int, 4>& s) {
    Z2Quot q; q.s = s;
    vector<int> vid2orb(NV, -1);
    for (int u = 0; u < NV; u++) {
        if (vid2orb[u] >= 0) continue;
        int w = u % 7, t = u / 7;
        int d = t % 7, c = (t / 7) % 7, b = (t / 49) % 7, a = t / 343;
        int a2 = (s[0] == 1) ? a : (7 - a) % 7;
        int b2 = (s[1] == 1) ? b : (7 - b) % 7;
        int c2 = (s[2] == 1) ? c : (7 - c) % 7;
        int d2 = (s[3] == 1) ? d : (7 - d) % 7;
        int w2 = (4 - w + 7) % 7;
        int v = ((((a2 * 7 + b2) * 7 + c2) * 7 + d2) * 7) + w2;
        int oid = q.n_orb++;
        vid2orb[u] = oid;
        vid2orb[v] = oid;
        q.orb_fib.push_back(w);
        if (u == v) q.orb_verts.push_back({u});
        else q.orb_verts.push_back({u, v});
    }
    q.valid.assign(q.n_orb, 1);
    q.adj.assign(q.n_orb, {});
    for (int oi = 0; oi < q.n_orb; oi++) {
        const auto& vs = q.orb_verts[oi];
        int u0 = vs[0];
        bool ok = true;
        if (vs.size() == 2) {
            int u1 = vs[1];
            for (int k = 0; k < 404; k++) if (ADJ[u0][k] == u1) { ok = false; break; }
        }
        if (!ok) { q.valid[oi] = 0; continue; }
        for (int u : vs) {
            for (int k = 0; k < 404; k++) {
                int oj = vid2orb[ADJ[u][k]];
                if (oj != oi) q.adj[oi].push_back(oj);
            }
        }
        sort(q.adj[oi].begin(), q.adj[oi].end());
        q.adj[oi].erase(unique(q.adj[oi].begin(), q.adj[oi].end()), q.adj[oi].end());
    }
    // Filter out invalid neighbors
    for (int oi = 0; oi < q.n_orb; oi++) {
        if (!q.valid[oi]) { q.adj[oi].clear(); continue; }
        vector<int> f;
        for (int oj : q.adj[oi]) if (q.valid[oj]) f.push_back(oj);
        q.adj[oi].swap(f);
    }
    return q;
}

static LSRes z2_plateau_ls(const Z2Quot& q, const ScoreObj& obj, int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    int no = q.n_orb;
    vector<uint8_t> in_I(no, 0);
    vector<int> conf(no, 0);
    vector<int> sel; sel.reserve(200);
    array<int, 7> m{};
    int cur_sz = 0;

    vector<int> perm; perm.reserve(no);
    for (int oi = 0; oi < no; oi++) if (q.valid[oi]) perm.push_back(oi);
    shuffle(perm.begin(), perm.end(), rng);
    for (int oi : perm) {
        if (!in_I[oi] && conf[oi] == 0) {
            in_I[oi] = 1; sel.push_back(oi);
            for (int v : q.orb_verts[oi]) m[v % 7]++;
            cur_sz += (int)q.orb_verts[oi].size();
            for (int oj : q.adj[oi]) conf[oj]++;
        }
    }
    double cur_sc = obj.eval(m);
    double cur_hlb = ScoreObj::h_lb(m);
    LSRes res;
    res.best_score = cur_sc; res.best_sz = cur_sz; res.best_m = m;
    res.best_h_lb = cur_hlb; res.best_h_sz = cur_sz; res.best_h_m = m;
    vector<uint8_t> best_in = in_I, best_h_in = in_I;

    vector<int> fc, dr, ad; fc.reserve(1024);
    for (int step = 0; step < n_steps; step++) {
        if (sel.empty()) break;
        double frac = double(step) / double(n_steps);
        double T = 2.0 * pow(0.05 / 2.0, frac);
        int kd = (rng() % 3 == 0) ? 2 : 1;
        if (kd > (int)sel.size()) kd = (int)sel.size();
        dr.clear();
        array<int, 7> old_m = m;
        for (int i = 0; i < kd; i++) {
            int p = rng() % sel.size();
            int oi = sel[p]; sel[p] = sel.back(); sel.pop_back();
            in_I[oi] = 0;
            for (int v : q.orb_verts[oi]) m[v % 7]--;
            cur_sz -= (int)q.orb_verts[oi].size();
            for (int oj : q.adj[oi]) conf[oj]--;
            dr.push_back(oi);
        }
        fc.clear();
        for (int oi : dr) {
            for (int oj : q.adj[oi]) if (!in_I[oj] && conf[oj] == 0) fc.push_back(oj);
            if (!in_I[oi] && conf[oi] == 0) fc.push_back(oi);
        }
        shuffle(fc.begin(), fc.end(), rng);
        ad.clear();
        for (int oj : fc) {
            if (!in_I[oj] && conf[oj] == 0) {
                in_I[oj] = 1; sel.push_back(oj); ad.push_back(oj);
                for (int v : q.orb_verts[oj]) m[v % 7]++;
                cur_sz += (int)q.orb_verts[oj].size();
                for (int ok : q.adj[oj]) conf[ok]++;
            }
        }
        double new_sc = obj.eval(m);
        double delta = new_sc - cur_sc;
        if (new_sc > res.best_score + 1e-9) {
            res.best_score = new_sc; res.best_sz = cur_sz; res.best_m = m; best_in = in_I;
        }
        double new_hlb = ScoreObj::h_lb(m);
        if (new_hlb > res.best_h_lb + 1e-9 || (abs(new_hlb - res.best_h_lb) < 1e-9 && cur_sz > res.best_h_sz)) {
            res.best_h_lb = new_hlb; res.best_h_sz = cur_sz; res.best_h_m = m; best_h_in = in_I;
        }
        if (delta >= -1e-9 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(delta / T)) {
            cur_sc = new_sc;
        } else {
            for (int oj : ad) {
                in_I[oj] = 0;
                for (int v : q.orb_verts[oj]) m[v % 7]--;
                cur_sz -= (int)q.orb_verts[oj].size();
                for (int ok : q.adj[oj]) conf[ok]--;
            }
            sel.resize(sel.size() - ad.size());
            for (int oi : dr) {
                in_I[oi] = 1; sel.push_back(oi);
                for (int v : q.orb_verts[oi]) m[v % 7]++;
                cur_sz += (int)q.orb_verts[oi].size();
                for (int oj : q.adj[oi]) conf[oj]++;
            }
            m = old_m;
        }
    }
    for (int oi = 0; oi < no; oi++) {
        if (best_in[oi]) for (int v : q.orb_verts[oi]) res.best_verts.push_back(v);
        if (best_h_in[oi]) for (int v : q.orb_verts[oi]) res.best_h_verts.push_back(v);
    }
    return res;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) oss << ","; oss << v[i]; }
    oss << "]"; return oss.str();
}

static string arr7_to_json(const array<int, 7>& a) {
    ostringstream oss; oss << "[";
    for (int i = 0; i < 7; i++) { if (i) oss << ","; oss << a[i]; }
    oss << "]"; return oss.str();
}

int main(int argc, char** argv) {
    init_graphs();
    string m108_path = "../../../2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt";
    string out_json = "k5_cb7_skew_results.json";
    if (argc > 1) m108_path = argv[1];
    if (argc > 2) out_json = argv[2];
    auto t0 = chrono::steady_clock::now();
    auto m108 = load_d4_m108(m108_path);
    cout << "Loaded d4_M108: " << m108.size() << " verts" << endl;

    int n_threads = 8;
    struct Rec {
        string tag;
        int sz;
        double h_lb;
        array<int, 7> m;
        vector<int> verts;
    };
    vector<Rec> recs;

    // 1. Check residual size |R(A)| for subsets A subset d4_M108 of size b in {48, 56, 60, 64, 68, 72}!
    cout << "\n=== STRATEGY 1: d4_M108-SEEDED F_5=F_6=A & RESIDUAL R(A) ⊠ Pbar_5 ===" << endl;
    mt19937_64 rg0(0xC747BEEFULL);
    for (int b_sz : {48, 56, 60, 64, 68, 72}) {
        int best_r = 0;
        vector<int> best_A;
        for (int tr = 0; tr < 200; tr++) {
            vector<int> p = m108;
            shuffle(p.begin(), p.end(), rg0);
            uint8_t kill[N4]{};
            for (int i = 0; i < b_sz; i++) {
                for (int nb : n4_closed_nbrs(p[i])) kill[nb] = 1;
            }
            int r = 0;
            for (int u = 0; u < N4; u++) if (!kill[u]) r++;
            if (r > best_r) {
                best_r = r;
                best_A.assign(p.begin(), p.begin() + b_sz);
            }
        }
        // Build initial vertices with F_5 = F_6 = best_A and run frozen + unfrozen LS!
        vector<int> init;
        for (int id4 : best_A) { init.push_back(id4 * 7 + 5); init.push_back(id4 * 7 + 6); }
        ScoreObj obj; obj.mode = 0; obj.cap56 = b_sz; obj.w_f56_pen = 1.0;
        mutex mtx; LSRes gf, gu;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < 16; tr += n_threads) {
                    auto r1 = full_plateau_ls(obj, init, 120000, 0x10000 + b_sz * 1009 + tr * 37, true);
                    auto r2 = full_plateau_ls(obj, init, 120000, 0x20000 + b_sz * 1009 + tr * 37, false);
                    lock_guard<mutex> lk(mtx);
                    if (r1.best_h_lb > gf.best_h_lb) gf = std::move(r1);
                    if (r2.best_h_lb > gu.best_h_lb) gu = std::move(r2);
                }
            });
        }
        for (auto& th : ths) th.join();
        cout << "  b=" << b_sz << " max|R(A)|=" << best_r
             << " | frozen: |I|=" << gf.best_h_sz << " h_lb=" << fixed << setprecision(3) << gf.best_h_lb << " m=" << arr7_to_json(gf.best_h_m)
             << " | unfrz: |I|=" << gu.best_h_sz << " h_lb=" << gu.best_h_lb << " m=" << arr7_to_json(gu.best_h_m) << endl;
        recs.push_back({"m108_frozen_b" + to_string(b_sz), gf.best_h_sz, gf.best_h_lb, gf.best_h_m, gf.best_h_verts});
        recs.push_back({"m108_unfrz_b" + to_string(b_sz), gu.best_h_sz, gu.best_h_lb, gu.best_h_m, gu.best_h_verts});
    }

    // 2. d4_M108-seeded [a,a,a,a,0,b,b] (|I|=216, exact!) -> unfrozen LS opening F_4!
    cout << "\n=== STRATEGY 2: d4_M108 [a,a,a,a,0,b,b] -> OPEN F_4 ===" << endl;
    for (auto [a, b] : vector<pair<int,int>>{{20, 68}, {24, 60}, {30, 48}, {36, 36}}) {
        mutex mtx; LSRes gbest;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < 32; tr += n_threads) {
                    mt19937_64 rg(0xF4000 + a * 997 + tr * 131);
                    vector<int> p = m108;
                    shuffle(p.begin(), p.end(), rg);
                    vector<int> init;
                    for (int i = 0; i < b; i++) { init.push_back(p[i]*7+5); init.push_back(p[i]*7+6); }
                    for (int i = b; i < b+a; i++) { init.push_back(p[i]*7+0); init.push_back(p[i]*7+1); }
                    for (int i = b+a; i < 108; i++) { init.push_back(p[i]*7+2); init.push_back(p[i]*7+3); }
                    ScoreObj obj;
                    obj.mode = 0;
                    obj.cap56 = b + 2;
                    obj.w_f56_pen = 1.0;
                    obj.w_min04 = (tr % 2 == 0) ? 0.5 : 0.0;
                    auto r = full_plateau_ls(obj, init, 180000, 0xF5000 + a * 997 + tr * 131, false);
                    lock_guard<mutex> lk(mtx);
                    if (r.best_h_lb > gbest.best_h_lb || (abs(r.best_h_lb - gbest.best_h_lb) < 1e-9 && r.best_h_sz > gbest.best_h_sz)) {
                        gbest = std::move(r);
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
        cout << "  seed=[" << a << "," << a << "," << a << "," << a << ",0," << b << "," << b << "]"
             << " -> |I|=" << gbest.best_h_sz << " h_lb=" << fixed << setprecision(3) << gbest.best_h_lb
             << " m=" << arr7_to_json(gbest.best_h_m) << endl;
        recs.push_back({"open_f4_a" + to_string(a) + "_b" + to_string(b), gbest.best_h_sz, gbest.best_h_lb, gbest.best_h_m, gbest.best_h_verts});
    }

    // 3. Full 16,807-vert pure-IS plateau LS with diverse capped-y* / balanced-skew objectives!
    cout << "\n=== STRATEGY 3: FULL 16,807-VERT CAPPED-y* / SKEW PLATEAU LS ===" << endl;
    vector<pair<string, ScoreObj>> objs;
    {
        ScoreObj o; o.mode = 0; o.cap56 = 68; o.w_f56_pen = 1.2; o.w_min04 = 0.25;
        objs.push_back({"cap68_min04", o});
    }
    {
        ScoreObj o; o.mode = 0; o.cap56 = 60; o.w_f56_pen = 1.2; o.w_min04 = 0.3;
        objs.push_back({"cap60_min04", o});
    }
    {
        ScoreObj o; o.mode = 0; o.cap56 = 48; o.w_f56_pen = 1.2; o.w_min04 = 0.3;
        objs.push_back({"cap48_min04", o});
    }
    {
        ScoreObj o; o.mode = 0; o.cap56 = 38; o.w_f56_pen = 1.5; o.w_min04 = 0.4;
        objs.push_back({"cap38_bal", o});
    }
    {
        ScoreObj o; o.mode = 1;
        objs.push_back({"pure_size", o});
    }
    for (const auto& [name, obj] : objs) {
        mutex mtx; LSRes gbest;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < 32; tr += n_threads) {
                    auto r = full_plateau_ls(obj, {}, 200000, 0x300000 + uint64_t(name[3]) * 10007 + tr * 991, false);
                    lock_guard<mutex> lk(mtx);
                    if (r.best_h_lb > gbest.best_h_lb || (abs(r.best_h_lb - gbest.best_h_lb) < 1e-9 && r.best_h_sz > gbest.best_h_sz)) {
                        gbest = std::move(r);
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
        cout << "  " << setw(14) << name << " |I|=" << gbest.best_h_sz
             << " h_lb=" << fixed << setprecision(3) << gbest.best_h_lb
             << " m=" << arr7_to_json(gbest.best_h_m) << endl;
        recs.push_back({"full_" + name, gbest.best_h_sz, gbest.best_h_lb, gbest.best_h_m, gbest.best_h_verts});
    }

    // 4. All 5 canonical Z_2 quotients (w -> 4-w pairing 5<->6, 0<->4, 1<->3, fixing 2)
    cout << "\n=== STRATEGY 4: ALL 5 CANONICAL Z_2 QUOTIENTS (w->4-w) WITH CAPPED-y* ===" << endl;
    vector<array<int, 4>> z2_sigs = {{1,1,1,1},{1,1,1,-1},{1,1,-1,-1},{1,-1,-1,-1},{-1,-1,-1,-1}};
    for (const auto& s : z2_sigs) {
        auto q = build_z2_quot(s);
        string sname = "z2_" + to_string(s[0]) + to_string(s[1]) + to_string(s[2]) + to_string(s[3]);
        mutex mtx; LSRes gbest;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < 32; tr += n_threads) {
                    ScoreObj obj;
                    if (tr % 4 == 0) { obj.mode = 1; }
                    else if (tr % 4 == 1) { obj.mode = 0; obj.cap56 = 68; obj.w_f56_pen = 1.2; obj.w_min04 = 0.25; }
                    else if (tr % 4 == 2) { obj.mode = 0; obj.cap56 = 50; obj.w_f56_pen = 1.2; obj.w_min04 = 0.3; }
                    else { obj.mode = 0; obj.cap56 = 38; obj.w_f56_pen = 1.5; obj.w_min04 = 0.4; }
                    auto r = z2_plateau_ls(q, obj, 150000, 0x500000 + uint64_t(tr) * 7919 + uint64_t(s[0]+2)*31 + uint64_t(s[1]+2)*97 + uint64_t(s[2]+2)*257 + uint64_t(s[3]+2)*613);
                    lock_guard<mutex> lk(mtx);
                    if (r.best_h_lb > gbest.best_h_lb || (abs(r.best_h_lb - gbest.best_h_lb) < 1e-9 && r.best_h_sz > gbest.best_h_sz)) {
                        gbest = std::move(r);
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
        cout << "  " << setw(14) << sname << " n_orb=" << q.n_orb
             << " |I|=" << gbest.best_h_sz
             << " h_lb=" << fixed << setprecision(3) << gbest.best_h_lb
             << " m=" << arr7_to_json(gbest.best_h_m) << endl;
        recs.push_back({sname, gbest.best_h_sz, gbest.best_h_lb, gbest.best_h_m, gbest.best_h_verts});
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf(out_json);
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n  \"runs\": [\n";
    for (size_t i = 0; i < recs.size(); i++) {
        const auto& r = recs[i];
        jf << "    {\"tag\": \"" << r.tag << "\", \"size\": " << r.sz
           << ", \"h_lb\": " << fixed << setprecision(6) << r.h_lb
           << ", \"m\": " << arr7_to_json(r.m)
           << ", \"witness\": " << vec_to_json(r.verts) << "}"
           << (i + 1 < recs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    cout << "Saved " << out_json << " in " << el << " s" << endl;
    return 0;
}
