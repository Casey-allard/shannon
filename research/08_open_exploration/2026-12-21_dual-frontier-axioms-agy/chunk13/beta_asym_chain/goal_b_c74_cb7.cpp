// Chunk 13 Goal B — Targeted Skewed C_7^4 ⊠ Cbar_7 Hunter
// Targets:
//   - [19x5, 70x2] (|I| = 235, h_D = 112.917976 > 112.785315 = 1/r_0^4)
//   - [20x5, 68x2] (|I| = 236, h_D = 113.176817)
//   - ANY |I| >= 233 or h_D > 108.988701!
//
// Strategy:
//   1. Load d4_M108 (108-IS of C_7^4) and generate diverse DISTINCT large C_7^4 ISs
//      (size 100..108) via independent C++ SA runs + shifts/reflections/coord-perms.
//   2. Screen pairs (K_5, K_6) of distinct large C_7^4 ISs for:
//        - controlled overlap c = |K_5 ∩ K_6| (recall [19x5,70x2] needs c <= 51 if alpha=108,
//          [20x5,68x2] needs c <= 48 if alpha=108)
//        - maximum free pool |R(K_5 ∪ K_6)| = |V \ (N[K_5] ∪ N[K_6])|
//      Then optimize b-subsets F_5 ⊂ K_5, F_6 ⊂ K_6 (b in {56, 62, 68, 70}) maximizing
//      |R(F_5 ∪ F_6)| subject to |F_5 ∩ F_6| <= c_cap.
//   3. Run frozen-then-unfrozen Plateau SA + Tabu + 2/3-drop ejection chains on top pairs.
//   4. Run deep multi-thread Plateau SA + Tabu seeded from Chunk 12 records:
//        - climb_w1_hlb_h:  |I|=231, m=[48,27,27,27,27,27,48], h_D=108.988700
//        - climb_w1_hlb_I:  |I|=232, m=[41,30,30,30,30,30,41], h_D=108.765223
//        - fresh_pure_hlb_h:|I|=230, m=[50,50,26,26,26,26,26], h_D=108.729860
//      Explicitly using exact CLARABEL polar normals of D(Cbar_7) + |I|-climb!
//
// Compile & run inside a temp dir (NO binary saved in repo!):
//   g++ -O3 -std=c++20 -pthread -Wall -Wextra goal_b_c74_cb7.cpp -o /tmp/goal_b_bin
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
static constexpr int NV = N4 * 7;

static uint16_t ADJ[NV][404];
static uint16_t ADJ4[N4][80];
static int N4_OFF[81][4];

// Exact CLARABEL polar normals y* in D(Cbar_7) = TH(C_7) cap {sum y <= 1/r_0}
static constexpr double YSTAR_1970[7] = {0.40624, 0.52657, 0.39321, 0.52657, 0.40624, 0.50000, 0.50000};
static constexpr double YSTAR_2068[7] = {0.40702, 0.52542, 0.39395, 0.52542, 0.40702, 0.50000, 0.50000};
static constexpr double YSTAR_2460[7] = {0.41002, 0.51899, 0.40083, 0.51899, 0.41002, 0.50000, 0.50000};
static constexpr double YSTAR_2748[7] = {0.41120, 0.51903, 0.39838, 0.51903, 0.41120, 0.50000, 0.50000};
static constexpr double YSTAR_3041[7] = {0.41041, 0.51455, 0.40892, 0.51455, 0.41041, 0.50000, 0.50000};
static constexpr double ONE_OVER_R0   = 3.2588407547461085;
static constexpr double F1C_THR       = 112.7853151065; // r_0^-4

static inline int coord_id(int a, int b, int c, int d) {
    return ((a * 7 + b) * 7 + c) * 7 + d;
}

static void init_graphs() {
    int k = 0;
    for (int da = -1; da <= 1; da++)
        for (int db = -1; db <= 1; db++)
            for (int dc = -1; dc <= 1; dc++)
                for (int dd = -1; dd <= 1; dd++) {
                    N4_OFF[k][0] = da; N4_OFF[k][1] = db;
                    N4_OFF[k][2] = dc; N4_OFF[k][3] = dd;
                    k++;
                }
    for (int u4 = 0; u4 < N4; u4++) {
        int d1 = u4 % 7, c1 = (u4 / 7) % 7, b1 = (u4 / 49) % 7, a1 = u4 / 343;
        int idx = 0;
        for (int i = 0; i < 81; i++) {
            if (!N4_OFF[i][0] && !N4_OFF[i][1] && !N4_OFF[i][2] && !N4_OFF[i][3]) continue;
            ADJ4[u4][idx++] = uint16_t(coord_id(
                (a1 + N4_OFF[i][0] + 7) % 7,
                (b1 + N4_OFF[i][1] + 7) % 7,
                (c1 + N4_OFF[i][2] + 7) % 7,
                (d1 + N4_OFF[i][3] + 7) % 7));
        }
    }
    static constexpr int DWS[5] = {0, 2, 3, 4, 5};
    for (int u = 0; u < NV; u++) {
        int w1 = u % 7, t = u / 7;
        int idx = 0;
        for (int dw : DWS) {
            int w2 = (w1 + dw) % 7;
            if (dw == 0) {
                for (int i = 0; i < 80; i++) ADJ[u][idx++] = uint16_t(ADJ4[t][i] * 7 + w2);
            } else {
                ADJ[u][idx++] = uint16_t(t * 7 + w2);
                for (int i = 0; i < 80; i++) ADJ[u][idx++] = uint16_t(ADJ4[t][i] * 7 + w2);
            }
        }
    }
}

static inline double h_lb(const array<int, 7>& m) {
    int sm = 0;
    for (int w = 0; w < 7; w++) sm += m[w];
    double best = (ONE_OVER_R0 / 7.0) * sm;
    for (int sh = 0; sh < 7; sh++) {
        double v1 = 0, v2 = 0, v3 = 0, v4 = 0, v5 = 0;
        for (int w = 0; w < 7; w++) {
            int mw = m[(w + sh) % 7];
            v1 += YSTAR_1970[w] * mw;
            v2 += YSTAR_2068[w] * mw;
            v3 += YSTAR_2460[w] * mw;
            v4 += YSTAR_2748[w] * mw;
            v5 += YSTAR_3041[w] * mw;
        }
        best = max({best, v1, v2, v3, v4, v5});
    }
    static constexpr int K3[7][3] = {{0,2,4},{1,3,5},{2,4,6},{3,5,0},{4,6,1},{5,0,2},{6,1,3}};
    for (int i = 0; i < 7; i++) best = max(best, double(m[K3[i][0]] + m[K3[i][1]] + m[K3[i][2]]));
    return best;
}

static int best_adj_ov(const vector<int>& verts, int& out_best_pair) {
    array<array<uint8_t, N4>, 7> in_f{};
    for (int u : verts) in_f[u % 7][u / 7] = 1;
    int best_s = -1, best_c = 0;
    out_best_pair = 0;
    for (int w = 0; w < 7; w++) {
        int w2 = (w + 1) % 7;
        int c = 0, s = 0;
        for (int x = 0; x < N4; x++) {
            if (in_f[w][x] && in_f[w2][x]) c++;
            s += in_f[w][x] + in_f[w2][x];
        }
        if (s > best_s) { best_s = s; best_c = c; out_best_pair = w; }
    }
    return best_c;
}

static vector<int> load_m108(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    vector<int> out;
    int a, b, c, d;
    while (f >> a >> b >> c >> d) out.push_back(coord_id(a, b, c, d));
    return out;
}

static vector<int> load_witness_by_tag(const string& path, const string& tag) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    string key = "\"tag\": \"" + tag + "\"";
    auto p = s.find(key);
    if (p == string::npos) { cerr << "Tag not found: " << tag << endl; exit(1); }
    auto wp = s.find("\"witness\": [", p);
    if (wp == string::npos) exit(1);
    auto ep = s.find(']', wp);
    string sub = s.substr(wp + 12, ep - (wp + 12));
    vector<int> out;
    int val = 0; bool in_n = false;
    for (char c : sub) {
        if (c >= '0' && c <= '9') { val = val * 10 + (c - '0'); in_n = true; }
        else if (in_n) { out.push_back(val); val = 0; in_n = false; }
    }
    if (in_n) out.push_back(val);
    return out;
}

static vector<int> transform_c74(const vector<int>& base, const array<int, 4>& perm,
                                 const array<int, 4>& sgn, const array<int, 4>& sh) {
    vector<int> out;
    out.reserve(base.size());
    for (int id : base) {
        int c[4] = {id / 343, (id / 49) % 7, (id / 7) % 7, id % 7};
        int nc[4];
        for (int i = 0; i < 4; i++) nc[i] = (sgn[i] * c[perm[i]] + sh[i] + 70) % 7;
        out.push_back(coord_id(nc[0], nc[1], nc[2], nc[3]));
    }
    sort(out.begin(), out.end());
    return out;
}

// Fast C_7^4 plateau SA generator to produce diverse non-shift-equivalent large ISs
static vector<int> gen_c74_is(uint64_t seed, int steps) {
    mt19937_64 rng(seed);
    array<uint8_t, N4> in_set{};
    array<uint8_t, N4> deg{};
    vector<int> verts;
    auto add_v = [&](int u) {
        in_set[u] = 1;
        verts.push_back(u);
        for (int i = 0; i < 80; i++) deg[ADJ4[u][i]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0;
        for (int i = 0; i < 80; i++) deg[ADJ4[u][i]]--;
        for (size_t i = 0; i < verts.size(); i++) {
            if (verts[i] == u) { verts[i] = verts.back(); verts.pop_back(); break; }
        }
    };
    vector<int> order(N4);
    iota(order.begin(), order.end(), 0);
    shuffle(order.begin(), order.end(), rng);
    for (int u : order) if (!deg[u]) add_v(u);
    vector<int> best_v = verts;
    vector<int> free_list, onedeg;
    for (int st = 0; st < steps; st++) {
        // Greedy fill
        free_list.clear();
        for (int u = 0; u < N4; u++) if (!in_set[u] && !deg[u]) free_list.push_back(u);
        if (!free_list.empty()) {
            add_v(free_list[rng() % free_list.size()]);
            if (verts.size() > best_v.size()) best_v = verts;
            continue;
        }
        // 1-1 swap
        onedeg.clear();
        for (int u = 0; u < N4; u++) if (!in_set[u] && deg[u] == 1) onedeg.push_back(u);
        if (!onedeg.empty() && (rng() % 10 < 8)) {
            int u = onedeg[rng() % onedeg.size()];
            int killer = -1;
            for (int i = 0; i < 80; i++) {
                int w = ADJ4[u][i];
                if (in_set[w]) { killer = w; break; }
            }
            if (killer >= 0) { rem_v(killer); add_v(u); }
        } else {
            int kdrop = (rng() % 3 == 0) ? 2 : 1;
            for (int d = 0; d < kdrop && !verts.empty(); d++) {
                rem_v(verts[rng() % verts.size()]);
            }
            free_list.clear();
            for (int u = 0; u < N4; u++) if (!in_set[u] && !deg[u]) free_list.push_back(u);
            shuffle(free_list.begin(), free_list.end(), rng);
            for (int u : free_list) if (!deg[u]) add_v(u);
            if (verts.size() > best_v.size()) best_v = verts;
        }
    }
    sort(best_v.begin(), best_v.end());
    return best_v;
}

static int pair_overlap_and_free(const vector<int>& A, const vector<int>& B, int& out_free) {
    static thread_local array<uint8_t, N4> mark, forb;
    mark.fill(0); forb.fill(0);
    for (int u : A) {
        mark[u] = 1;
        forb[u] = 1;
        for (int i = 0; i < 80; i++) forb[ADJ4[u][i]] = 1;
    }
    int c = 0;
    for (int u : B) {
        if (mark[u]) c++;
        forb[u] = 1;
        for (int i = 0; i < 80; i++) forb[ADJ4[u][i]] = 1;
    }
    int fr = 0;
    for (int u = 0; u < N4; u++) if (!forb[u]) fr++;
    out_free = fr;
    return c;
}

// Optimize b-subsets (F_5 ⊂ K_5, F_6 ⊂ K_6) maximizing |R(F_5 ∪ F_6)| with |F_5 ∩ F_6| <= c_cap
static void pick_best_b_subsets(const vector<int>& K5, const vector<int>& K6, int b, int c_cap,
                                uint64_t seed, vector<int>& out_F5, vector<int>& out_F6,
                                int& out_c, int& out_free) {
    mt19937_64 rng(seed);
    int n5 = (int)K5.size(), n6 = (int)K6.size();
    array<uint8_t, N4> in5{}, in6{};
    for (int u : K5) in5[u] = 1;
    for (int u : K6) in6[u] = 1;
    // Track shared vertices
    vector<int> shared, only5, only6;
    for (int u : K5) { if (in6[u]) shared.push_back(u); else only5.push_back(u); }
    for (int u : K6) { if (!in5[u]) only6.push_back(u); }
    // Ensure feasibility: need at least b - only5.size() shared in F5 and b - only6.size() in F6
    int min_s = max(0, max(b - (int)only5.size(), b - (int)only6.size()));
    int target_c = min(c_cap, min((int)shared.size(), min_s + 6));
    shuffle(shared.begin(), shared.end(), rng);
    shuffle(only5.begin(), only5.end(), rng);
    shuffle(only6.begin(), only6.end(), rng);

    array<uint8_t, N4> sel5{}, sel6{};
    array<uint16_t, N4> fcnt{}; // number of vertices in F5 ∪ F6 whose closed nbr covers u
    auto add_u = [&](int u, bool is5) {
        bool was = sel5[u] || sel6[u];
        if (is5) sel5[u] = 1; else sel6[u] = 1;
        if (!was) {
            fcnt[u]++;
            for (int i = 0; i < 80; i++) fcnt[ADJ4[u][i]]++;
        }
    };
    auto rem_u = [&](int u, bool is5) {
        if (is5) sel5[u] = 0; else sel6[u] = 0;
        if (!sel5[u] && !sel6[u]) {
            fcnt[u]--;
            for (int i = 0; i < 80; i++) fcnt[ADJ4[u][i]]--;
        }
    };
    int cur_c = 0;
    vector<int> F5, F6;
    for (int i = 0; i < target_c && i < (int)shared.size(); i++) {
        add_u(shared[i], true); add_u(shared[i], false);
        F5.push_back(shared[i]); F6.push_back(shared[i]); cur_c++;
    }
    for (int u : only5) { if ((int)F5.size() >= b) break; add_u(u, true); F5.push_back(u); }
    for (int u : only6) { if ((int)F6.size() >= b) break; add_u(u, false); F6.push_back(u); }
    // If still short, add more shared
    for (int i = target_c; i < (int)shared.size() && ((int)F5.size() < b || (int)F6.size() < b); i++) {
        int u = shared[i];
        if ((int)F5.size() < b) { add_u(u, true); F5.push_back(u); }
        if ((int)F6.size() < b) { add_u(u, false); F6.push_back(u); }
        if (sel5[u] && sel6[u]) cur_c++;
    }
    // Now swap within K5 and K6 to maximize free vertices |{u : fcnt[u] == 0}|
    auto count_free = [&]() {
        int fr = 0;
        for (int u = 0; u < N4; u++) if (fcnt[u] == 0) fr++;
        return fr;
    };
    int cur_fr = count_free();
    for (int it = 0; it < 2000; it++) {
        bool do5 = (rng() & 1);
        const auto& pool = do5 ? K5 : K6;
        auto& F = do5 ? F5 : F6;
        auto& sel = do5 ? sel5 : sel6;
        auto& osel = do5 ? sel6 : sel5;
        int idx = (int)(rng() % F.size());
        int u_out = F[idx];
        int u_in = pool[rng() % pool.size()];
        if (sel[u_in]) continue;
        int new_c = cur_c - (osel[u_out] ? 1 : 0) + (osel[u_in] ? 1 : 0);
        if (new_c > c_cap) continue;
        rem_u(u_out, do5);
        add_u(u_in, do5);
        int nfr = count_free();
        if (nfr >= cur_fr) {
            F[idx] = u_in;
            cur_fr = nfr;
            cur_c = new_c;
        } else {
            rem_u(u_in, do5);
            add_u(u_out, do5);
        }
    }
    out_F5 = F5; out_F6 = F6; out_c = cur_c; out_free = cur_fr;
    (void)n5; (void)n6;
}

struct Witness {
    string tag;
    int size = 0;
    double hlb = -1.0;
    array<int, 7> m{};
    int best_adj_ov = 0;
    vector<int> verts;
};

static Witness run_ils_tabu(const string& tag, const vector<int>& init_verts,
                            int freeze_56_steps, int total_steps,
                            int obj_mode, // 0: max h_D, 1: max |I|, 2: target [19x5,70x2], 3: target [20x5,68x2]
                            uint64_t seed) {
    mt19937_64 rng(seed);
    array<uint8_t, NV> in_set{}, frozen{};
    array<uint16_t, NV> deg{};
    array<int, 7> m{};
    vector<int> verts;
    array<int, NV> tabu_until{};
    tabu_until.fill(0);

    auto add_v = [&](int u) {
        in_set[u] = 1;
        verts.push_back(u);
        m[u % 7]++;
        for (int i = 0; i < 404; i++) deg[ADJ[u][i]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0;
        m[u % 7]--;
        for (int i = 0; i < 404; i++) deg[ADJ[u][i]]--;
        for (size_t i = 0; i < verts.size(); i++) {
            if (verts[i] == u) { verts[i] = verts.back(); verts.pop_back(); break; }
        }
    };

    for (int u : init_verts) {
        if (!deg[u]) {
            add_v(u);
            if (freeze_56_steps > 0 && (u % 7 == 5 || u % 7 == 6)) frozen[u] = 1;
        }
    }
    // Greedy fill
    vector<int> cand;
    cand.reserve(1024);
    for (int u = 0; u < NV; u++) {
        if (freeze_56_steps > 0 && (u % 7 == 5 || u % 7 == 6)) continue;
        if (!in_set[u] && !deg[u]) cand.push_back(u);
    }
    shuffle(cand.begin(), cand.end(), rng);
    for (int u : cand) if (!deg[u]) add_v(u);

    auto score_fn = [&](const array<int, 7>& mm, int sz) -> double {
        if (obj_mode == 0) {
            return h_lb(mm) + 0.15 * sz;
        } else if (obj_mode == 1) {
            return sz * 1.0 + 0.004 * h_lb(mm);
        } else if (obj_mode == 2) {
            // Pull toward [19,19,19,19,19,70,70]
            static constexpr int TGT[7] = {19,19,19,19,19,70,70};
            double pen = 0.0;
            for (int w = 0; w < 5; w++) pen += (mm[w] < TGT[w]) ? 1.8 * (TGT[w] - mm[w]) : 0.0;
            for (int w = 5; w < 7; w++) pen += (mm[w] < TGT[w]) ? 1.5 * (TGT[w] - mm[w]) : 0.0;
            return sz * 1.0 + 0.03 * h_lb(mm) - 0.18 * pen;
        } else {
            static constexpr int TGT[7] = {20,20,20,20,20,68,68};
            double pen = 0.0;
            for (int w = 0; w < 5; w++) pen += (mm[w] < TGT[w]) ? 1.8 * (TGT[w] - mm[w]) : 0.0;
            for (int w = 5; w < 7; w++) pen += (mm[w] < TGT[w]) ? 1.5 * (TGT[w] - mm[w]) : 0.0;
            return sz * 1.0 + 0.03 * h_lb(mm) - 0.18 * pen;
        }
    };

    Witness best_h, best_sz;
    best_h.tag = tag + "_h";
    best_sz.tag = tag + "_I";
    auto record = [&]() {
        int sz = (int)verts.size();
        double hl = h_lb(m);
        if (hl > best_h.hlb + 1e-9 || (fabs(hl - best_h.hlb) <= 1e-9 && sz > best_h.size)) {
            best_h.size = sz; best_h.hlb = hl; best_h.m = m; best_h.verts = verts;
        }
        if (sz > best_sz.size || (sz == best_sz.size && hl > best_sz.hlb + 1e-9)) {
            best_sz.size = sz; best_sz.hlb = hl; best_sz.m = m; best_sz.verts = verts;
        }
    };
    record();

    // Maintain tight-list (deg <= 1) refreshed periodically for speed
    vector<int> onedeg;
    onedeg.reserve(4096);
    int last_best_step = 0;
    double cur_sc = score_fn(m, (int)verts.size());
    double best_sc = cur_sc;

    auto unfreeze_all = [&]() { frozen.fill(0); };

    auto rebuild_pool = [&](bool allow_56) {
        cand.clear();
        onedeg.clear();
        for (int u = 0; u < NV; u++) {
            if (in_set[u]) continue;
            if (!allow_56 && (u % 7 == 5 || u % 7 == 6)) continue;
            if (deg[u] == 0) cand.push_back(u);
            else if (deg[u] == 1) onedeg.push_back(u);
        }
    };

    for (int st = 0; st < total_steps; st++) {
        if (freeze_56_steps > 0 && st == freeze_56_steps) {
            unfreeze_all();
        }
        bool is_frozen = (freeze_56_steps > 0 && st < freeze_56_steps);
        if (st % 250 == 0 || (cand.empty() && onedeg.empty())) {
            rebuild_pool(!is_frozen);
        }
        // Greedy fill from free
        while (!cand.empty()) {
            int idx_c = (int)(rng() % cand.size());
            int u = cand[idx_c];
            cand[idx_c] = cand.back();
            cand.pop_back();
            if (in_set[u] || deg[u] != 0) continue;
            if (is_frozen && (u % 7 == 5 || u % 7 == 6)) continue;
            add_v(u);
            cur_sc = score_fn(m, (int)verts.size());
            if (cur_sc > best_sc) { best_sc = cur_sc; last_best_step = st; }
            record();
            break;
        }

        // Annealing schedule: cyclical cooling so plateau mixes freely!
        int cyc = st % 40000;
        double frac = double(cyc) / 40000.0;
        double temp = 0.05 + 0.55 * (1.0 - frac) * (1.0 - frac);

        int r = (int)(rng() % 100);
        if (r < 78 && !onedeg.empty()) {
            // Fast 1-1 plateau SA step (true random mixing, NOT greedy trap!)
            bool did_swap = false;
            for (int t = 0; t < 4; t++) {
                int u = onedeg[rng() % onedeg.size()];
                if (in_set[u] || deg[u] != 1) continue;
                if (is_frozen && (u % 7 == 5 || u % 7 == 6)) continue;
                int killer = -1;
                for (int i = 0; i < 404; i++) {
                    int w = ADJ[u][i];
                    if (in_set[w]) { killer = w; break; }
                }
                if (killer < 0 || frozen[killer]) continue;
                array<int, 7> mm = m; mm[killer % 7]--; mm[u % 7]++;
                double ns = score_fn(mm, (int)verts.size());
                bool is_tabu = (tabu_until[u] > st || tabu_until[killer] > st);
                if (is_tabu && ns <= best_sc + 1e-9) continue;
                double delta = ns - cur_sc;
                if (delta >= -1e-9 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(delta / temp)) {
                    rem_v(killer);
                    add_v(u);
                    tabu_until[killer] = st + 6 + (int)(rng() % 14);
                    // Add newly freed / 1-deg neighbors of killer
                    for (int i = 0; i < 404; i++) {
                        int v = ADJ[killer][i];
                        if (!in_set[v] && !(is_frozen && (v % 7 == 5 || v % 7 == 6))) {
                            if (deg[v] == 0) cand.push_back(v);
                            else if (deg[v] == 1) onedeg.push_back(v);
                        }
                    }
                    cur_sc = ns;
                    if (cur_sc > best_sc) { best_sc = cur_sc; last_best_step = st; }
                    record();
                    did_swap = true;
                    break;
                }
            }
            if (did_swap) continue;
        }
        // Multi-drop ejection (1, 2, or 3 drops + greedy refill with score bias!)
        int kdrop = (r < 90) ? 1 : ((r < 97) ? 2 : 3);
        vector<int> dropped;
        array<int, 7> old_m = m;
        int old_sz = (int)verts.size();
        for (int d = 0; d < kdrop; d++) {
            for (int tries = 0; tries < 25; tries++) {
                int v = verts[rng() % verts.size()];
                if (frozen[v]) continue;
                if (obj_mode == 2 && (v % 7 == 5 || v % 7 == 6) && m[v % 7] <= 70 && tries < 12) continue;
                if (obj_mode == 3 && (v % 7 == 5 || v % 7 == 6) && m[v % 7] <= 68 && tries < 12) continue;
                rem_v(v);
                dropped.push_back(v);
                break;
            }
        }
        if (dropped.empty()) continue;
        vector<int> pool;
        pool.reserve(512);
        array<uint8_t, NV> seen_local{};
        for (int v : dropped) {
            for (int i = 0; i < 404; i++) {
                int u = ADJ[v][i];
                if (!in_set[u] && !deg[u] && !seen_local[u]) {
                    if (is_frozen && (u % 7 == 5 || u % 7 == 6)) continue;
                    seen_local[u] = 1;
                    pool.push_back(u);
                }
            }
        }
        // Also check global free if pool small
        vector<int> added;
        shuffle(pool.begin(), pool.end(), rng);
        while (!pool.empty()) {
            int bi = -1;
            double bs = -1e18;
            int lim = min((int)pool.size(), 24);
            for (int i = 0; i < lim; i++) {
                int u = pool[i];
                if (in_set[u] || deg[u]) continue;
                array<int, 7> mm = m; mm[u % 7]++;
                double s = score_fn(mm, (int)verts.size() + 1);
                if (s > bs) { bs = s; bi = i; }
            }
            if (bi < 0) {
                // compact remaining valid
                vector<int> np;
                for (int u : pool) if (!in_set[u] && !deg[u]) np.push_back(u);
                pool.swap(np);
                continue;
            }
            int u = pool[bi];
            add_v(u);
            added.push_back(u);
            pool[bi] = pool.back();
            pool.pop_back();
        }
        double ns = score_fn(m, (int)verts.size());
        double delta = ns - cur_sc;
        if (delta >= -1e-9 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(delta / (temp + 0.15))) {
            cur_sc = ns;
            if (cur_sc > best_sc) { best_sc = cur_sc; last_best_step = st; }
            record();
            for (int v : dropped) tabu_until[v] = st + 6 + (int)(rng() % 12);
        } else {
            // Revert!
            for (int u : added) rem_v(u);
            for (int v : dropped) add_v(v);
            (void)old_m; (void)old_sz;
        }

        // Only mild ILS perturbation after long stagnation
        if (!is_frozen && (st - last_best_step) > 250000) {
            const auto& src = (obj_mode == 0) ? best_h.verts : best_sz.verts;
            while (!verts.empty()) rem_v(verts.back());
            for (int u : src) add_v(u);
            for (int d = 0; d < 8 && !verts.empty(); d++) rem_v(verts[rng() % verts.size()]);
            rebuild_pool(true);
            shuffle(cand.begin(), cand.end(), rng);
            for (int u : cand) if (!deg[u]) add_v(u);
            cur_sc = score_fn(m, (int)verts.size());
            last_best_step = st;
            record();
        }
    }

    int bp = 0;
    best_h.best_adj_ov = best_adj_ov(best_h.verts, bp);
    best_sz.best_adj_ov = best_adj_ov(best_sz.verts, bp);
    // Return whichever is stronger for the objective
    if (obj_mode == 0) return best_h;
    return best_sz;
}

static bool verify_is(const vector<int>& verts) {
    array<uint8_t, NV> in_set{};
    for (int u : verts) {
        if (u < 0 || u >= NV || in_set[u]) return false;
        in_set[u] = 1;
    }
    for (int u : verts) {
        for (int i = 0; i < 404; i++) {
            if (in_set[ADJ[u][i]]) return false;
        }
    }
    return true;
}

int main(int argc, char** argv) {
    string root = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration";
    string m108_path = root + "/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt";
    string climb_path = root + "/2026-12-21_dual-frontier-axioms-agy/chunk12/beta_f1c_dyn_unc5/k5_cb7_climb_230_results.json";
    string out_path = root + "/2026-12-21_dual-frontier-axioms-agy/chunk13/beta_asym_chain/goal_b_cpp_results.json";
    if (argc > 1) out_path = argv[1];

    auto t0 = chrono::steady_clock::now();
    init_graphs();
    auto M108 = load_m108(m108_path);
    auto seed_h = load_witness_by_tag(climb_path, "climb_w1_hlb_h");
    auto seed_I = load_witness_by_tag(climb_path, "climb_w1_hlb_I");
    auto seed_50 = load_witness_by_tag(climb_path, "fresh_pure_hlb_h");
    cerr << "Loaded M108=" << M108.size() << " seed_h=" << seed_h.size()
         << " seed_I=" << seed_I.size() << " seed_50=" << seed_50.size() << endl;

    // 1. Generate 8 distinct SA-discovered large C_7^4 ISs
    vector<vector<int>> lib_is;
    lib_is.push_back(M108);
    {
        vector<vector<int>> sa_is(8);
        vector<thread> ths;
        for (int t = 0; t < 8; t++) {
            ths.emplace_back([&, t]() {
                sa_is[t] = gen_c74_is(0xC74BEEFULL + t * 1337ULL, 120000);
            });
        }
        for (auto& th : ths) th.join();
        cerr << "SA C_7^4 library sizes:";
        for (int t = 0; t < 8; t++) {
            cerr << " " << sa_is[t].size();
            if ((int)sa_is[t].size() >= 100) lib_is.push_back(sa_is[t]);
        }
        cerr << endl;
    }

    // 2. Screen pairs (M108, T(M108)) over all 2,401 shifts + reflections + coord perms,
    //    AND (lib_is[i], lib_is[j]) with random shifts, tracking max free_pool per overlap bin!
    struct PairInfo {
        int c = 0;
        int free_pool = -1;
        vector<int> K5, K6;
        string desc;
    };
    vector<PairInfo> best_bins(4); // c in [0..20], [21..35], [36..48], [49..58]
    auto consider_pair = [&](const vector<int>& A, const vector<int>& B, const string& desc) {
        int fr = 0;
        int c = pair_overlap_and_free(A, B, fr);
        int bin = (c <= 20) ? 0 : (c <= 35) ? 1 : (c <= 48) ? 2 : (c <= 58) ? 3 : -1;
        if (bin >= 0 && (fr > best_bins[bin].free_pool || (fr == best_bins[bin].free_pool && (best_bins[bin].K5.empty() || A.size() + B.size() > best_bins[bin].K5.size() + best_bins[bin].K6.size())))) {
            best_bins[bin] = {c, fr, A, B, desc};
        }
    };
    // Screen all 2,401 shifts of M108 (identity perm, sgn +1,+1,+1,+1)
    for (int id = 1; id < N4; id++) {
        int d = id % 7, c = (id / 7) % 7, b = (id / 49) % 7, a = id / 343;
        auto B = transform_c74(M108, {0,1,2,3}, {1,1,1,1}, {a,b,c,d});
        ostringstream os; os << "M108_sh_" << a << b << c << d;
        consider_pair(M108, B, os.str());
    }
    // Screen 600 random (perm, sgn, shift) transforms of M108
    {
        mt19937_64 rng(0x517cc1b727220a95ULL);
        for (int k = 0; k < 600; k++) {
            array<int, 4> perm = {0,1,2,3};
            shuffle(perm.begin(), perm.end(), rng);
            array<int, 4> sgn = {(rng()&1)?1:-1, (rng()&1)?1:-1, (rng()&1)?1:-1, (rng()&1)?1:-1};
            array<int, 4> sh = {(int)(rng()%7),(int)(rng()%7),(int)(rng()%7),(int)(rng()%7)};
            auto B = transform_c74(M108, perm, sgn, sh);
            consider_pair(M108, B, "M108_aut_" + to_string(k));
        }
    }
    // Screen pairs across distinct SA ISs
    for (size_t i = 0; i < lib_is.size(); i++) {
        for (size_t j = i + 1; j < lib_is.size(); j++) {
            consider_pair(lib_is[i], lib_is[j], "sa_" + to_string(i) + "_" + to_string(j));
            mt19937_64 rng(0xABCD0001ULL + i * 97 + j * 13);
            for (int t = 0; t < 20; t++) {
                array<int, 4> sh = {(int)(rng()%7),(int)(rng()%7),(int)(rng()%7),(int)(rng()%7)};
                auto B = transform_c74(lib_is[j], {0,1,2,3}, {1,1,1,1}, sh);
                consider_pair(lib_is[i], B, "sa_" + to_string(i) + "_" + to_string(j) + "_sh" + to_string(t));
            }
        }
    }
    cerr << "Top distinct (K5, K6) pair bins:" << endl;
    for (int b = 0; b < 4; b++) {
        cerr << "  bin " << b << ": " << best_bins[b].desc
             << " |K5|=" << best_bins[b].K5.size() << " |K6|=" << best_bins[b].K6.size()
             << " c=" << best_bins[b].c << " free_pool=" << best_bins[b].free_pool << endl;
    }

    // 3. Build job list covering BOTH distinct (F5, F6) skewed targets AND Chunk 12 record climbs
    struct Job {
        string tag;
        vector<int> init;
        int freeze_steps;
        int total_steps;
        int obj_mode;
        uint64_t seed;
    };
    vector<Job> jobs;
    auto push_pair_job = [&](int bin, int target_b, int c_cap, int obj_mode, const string& label, int seed_off) {
        if (best_bins[bin].K5.empty()) return;
        vector<int> F5, F6;
        int c = 0, fr = 0;
        pick_best_b_subsets(best_bins[bin].K5, best_bins[bin].K6, target_b, c_cap, 0x10001ULL + seed_off, F5, F6, c, fr);
        vector<int> init;
        for (int u : F5) init.push_back(u * 7 + 5);
        for (int u : F6) init.push_back(u * 7 + 6);
        cerr << "  init " << label << ": b=" << target_b << " |F5|=" << F5.size()
             << " |F6|=" << F6.size() << " c=" << c << " free=" << fr << endl;
        jobs.push_back({label, init, 150000, 600000, obj_mode, 0x9E3779B97F4A7C15ULL + seed_off * 1009ULL});
    };
    // Target [19x5, 70x2] (needs c <= 51 if alpha=108)
    push_pair_job(3, 70, 51, 2, "pair_b3_b70_1970", 1);
    push_pair_job(2, 70, 48, 2, "pair_b2_b70_1970", 2);
    push_pair_job(1, 70, 35, 2, "pair_b1_b70_1970", 3);
    push_pair_job(0, 70, 20, 2, "pair_b0_b70_1970", 4);
    // Target [20x5, 68x2] (needs c <= 48 if alpha=108)
    push_pair_job(2, 68, 48, 3, "pair_b2_b68_2068", 5);
    push_pair_job(1, 68, 35, 3, "pair_b1_b68_2068", 6);
    push_pair_job(0, 68, 20, 3, "pair_b0_b68_2068", 7);
    // Also b=60 and b=56 free h_D climbs from distinct pairs
    push_pair_job(2, 60, 48, 0, "pair_b2_b60_hd", 8);
    push_pair_job(2, 56, 48, 0, "pair_b2_b56_hd", 9);
    // Also b=52 and b=48 (right above Chunk 12 record!)
    push_pair_job(1, 52, 35, 0, "pair_b1_b52_hd", 10);
    push_pair_job(0, 48, 20, 0, "pair_b0_b48_hd", 11);
    // Aggressive climbs from Chunk 12 records!
    jobs.push_back({"tabu_from_h108_hd", seed_h, 0, 1200000, 0, 0xA11CE001ULL});
    jobs.push_back({"tabu_from_h108_hd_2", seed_h, 0, 1200000, 0, 0xA11CE002ULL});
    jobs.push_back({"tabu_from_h108_I", seed_h, 0, 1200000, 1, 0xA11CE003ULL});
    jobs.push_back({"tabu_from_I232_I", seed_I, 0, 1200000, 1, 0xB0B00001ULL});
    jobs.push_back({"tabu_from_I232_I_2", seed_I, 0, 1200000, 1, 0xB0B00002ULL});
    jobs.push_back({"tabu_from_I232_hd", seed_I, 0, 1200000, 0, 0xB0B00003ULL});
    jobs.push_back({"tabu_from_b50_hd", seed_50, 0, 1200000, 0, 0xC0C00001ULL});
    // Fresh unconstrained starts targeting |I| >= 233 and h_D > 109
    jobs.push_back({"fresh_tabu_I_1", {}, 0, 1000000, 1, 0xD0D00001ULL});
    jobs.push_back({"fresh_tabu_I_2", {}, 0, 1000000, 1, 0xD0D00002ULL});
    jobs.push_back({"fresh_tabu_hd_1", {}, 0, 1000000, 0, 0xD0D00003ULL});
    jobs.push_back({"fresh_tabu_1970", {}, 0, 1000000, 2, 0xD0D00004ULL});
    jobs.push_back({"fresh_tabu_2068", {}, 0, 1000000, 3, 0xD0D00005ULL});

    // Execute across 8 threads
    vector<Witness> results(jobs.size());
    atomic<size_t> next_job{0};
    mutex log_mtx;
    vector<thread> workers;
    int n_threads = 8;
    for (int t = 0; t < n_threads; t++) {
        workers.emplace_back([&]() {
            while (true) {
                size_t idx = next_job.fetch_add(1);
                if (idx >= jobs.size()) break;
                const auto& j = jobs[idx];
                auto w = run_ils_tabu(j.tag, j.init, j.freeze_steps, j.total_steps, j.obj_mode, j.seed);
                bool ok = verify_is(w.verts);
                if (!ok) {
                    cerr << "ERROR: invalid IS in " << j.tag << endl;
                    exit(2);
                }
                results[idx] = std::move(w);
                lock_guard<mutex> lk(log_mtx);
                cerr << "  done " << j.tag << ": |I|=" << results[idx].size
                     << " h_lb=" << fixed << setprecision(6) << results[idx].hlb
                     << " adj_ov=" << results[idx].best_adj_ov
                     << " m=[";
                for (int k = 0; k < 7; k++) cerr << results[idx].m[k] << (k < 6 ? "," : "");
                cerr << "]" << endl;
            }
        });
    }
    for (auto& th : workers) th.join();

    double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    int global_max_sz = 0;
    double global_max_hlb = -1.0;
    bool hit_f1c = false;
    for (const auto& w : results) {
        global_max_sz = max(global_max_sz, w.size);
        global_max_hlb = max(global_max_hlb, w.hlb);
        if (w.hlb > F1C_THR) hit_f1c = true;
    }

    // Write strict RFC 8259 JSON
    ofstream out(out_path);
    out << fixed << setprecision(8);
    out << "{\n";
    out << "  \"elapsed_sec\": " << elapsed << ",\n";
    out << "  \"global_max_size\": " << global_max_sz << ",\n";
    out << "  \"global_max_hlb\": " << global_max_hlb << ",\n";
    out << "  \"f1c_threshold\": " << F1C_THR << ",\n";
    out << "  \"hit_f1c\": " << (hit_f1c ? "true" : "false") << ",\n";
    out << "  \"sa_c74_lib_count\": " << lib_is.size() << ",\n";
    out << "  \"pair_bins\": [\n";
    for (int b = 0; b < 4; b++) {
        out << "    {\"bin\": " << b << ", \"desc\": \"" << best_bins[b].desc
            << "\", \"size_k5\": " << best_bins[b].K5.size()
            << ", \"size_k6\": " << best_bins[b].K6.size()
            << ", \"overlap_c\": " << best_bins[b].c
            << ", \"free_pool\": " << best_bins[b].free_pool << "}"
            << (b < 3 ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"runs\": [\n";
    for (size_t i = 0; i < results.size(); i++) {
        const auto& w = results[i];
        out << "    {\"tag\": \"" << w.tag << "\", \"size\": " << w.size
            << ", \"h_lb\": " << w.hlb << ", \"best_adj_ov\": " << w.best_adj_ov
            << ", \"m\": [";
        for (int k = 0; k < 7; k++) out << w.m[k] << (k < 6 ? "," : "");
        out << "], \"witness\": [";
        vector<int> vs = w.verts;
        sort(vs.begin(), vs.end());
        for (size_t k = 0; k < vs.size(); k++) out << vs[k] << (k + 1 < vs.size() ? "," : "");
        out << "]}" << (i + 1 < results.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    out.close();

    cerr << "Finished in " << fixed << setprecision(2) << elapsed
         << " s | max |I|=" << global_max_sz << " | max h_lb=" << setprecision(6) << global_max_hlb
         << " | hit_f1c=" << hit_f1c << endl;
    return 0;
}
