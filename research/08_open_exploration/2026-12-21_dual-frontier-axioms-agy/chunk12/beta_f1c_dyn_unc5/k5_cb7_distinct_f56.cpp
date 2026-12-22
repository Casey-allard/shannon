// Chunk 12 Goal B (Part 2) — Distinct / Shifted (F_5, F_6) Hunter for C_7^4 ⊠ Cbar_7!
//
// Exploits our newly proved exact theorem:
//   For ANY IS I of C_7^4 ⊠ Cbar_7 with c = |F_5 ∩ F_6|:
//     m_0 + m_2 + m_4 + c <= alpha(C_7^4) <= 115
//     m_1 + m_3 + m_5     <= alpha(C_7^4) <= 115
//     m_1 + m_3 + m_6     <= alpha(C_7^4) <= 115
//   Corollary 1: F_5 = F_6 => |I| <= 2*alpha(C_7^4) <= 230 < 236 (IMPOSSIBLE to hit 236!).
//   Corollary 2: m=[20,20,20,20,20,68,68] => c <= 55 (<= 48 if alpha=108), so F_5, F_6 MUST differ!
//
// Strategy:
//   1. Screen ALL 2,401 shifts s in Z_7^4 of d4_M108 (F_5 subset K, F_6 subset K+s)
//      to find the shifts maximizing |R(K ∪ (K+s))| and |K \ (K+s)| (so c <= 48!).
//   2. Also test ALL 8 sign-flip reflections of d4_M108 (with shift s)!
//   3. For the top shifts & reflections, pick (F_5, F_6) of size b in {60, 64, 68, 72}
//      with |F_5 ∩ F_6| <= 48, and run BOTH:
//        (a) Frozen (F_5, F_6) plateau LS maximizing |I| + min(m_0..m_4) bonus
//        (b) Unfrozen plateau LS maximizing capped-y* + |I| + overlap<=48 reward!
//   4. Also run full-graph 16,807-vert plateau LS with explicit target-profile pull
//      toward [20,20,20,20,20,68,68] and [24,24,24,24,24,60,60] and [30,30,30,30,30,48,48]!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra k5_cb7_distinct_f56.cpp -o k5_cb7_distinct_f56
#include <algorithm>
#include <array>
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
static int N4_OFF[81][4];
static constexpr double YSTAR_2068[7] = {0.4034, 0.5323, 0.3875, 0.5323, 0.4034, 0.5000, 0.5000};
static constexpr double YSTAR_2460[7] = {0.4250, 0.5150, 0.4150, 0.5150, 0.4250, 0.4820, 0.4820};

static inline int coord_id(int a, int b, int c, int d) {
    return ((a * 7 + b) * 7 + c) * 7 + d;
}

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
        int w1 = u % 7, t = u / 7;
        int d1 = t % 7, c1 = (t / 7) % 7, b1 = (t / 49) % 7, a1 = t / 343;
        int idx = 0;
        for (int dw : DWS) {
            int w2 = (w1 + dw) % 7;
            for (int i = 0; i < 81; i++) {
                if (dw == 0 && !N4_OFF[i][0] && !N4_OFF[i][1] && !N4_OFF[i][2] && !N4_OFF[i][3]) continue;
                int id4 = coord_id((a1+N4_OFF[i][0]+7)%7, (b1+N4_OFF[i][1]+7)%7, (c1+N4_OFF[i][2]+7)%7, (d1+N4_OFF[i][3]+7)%7);
                ADJ[u][idx++] = uint16_t(id4 * 7 + w2);
            }
        }
    }
}

static vector<int> load_m108(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    vector<int> out; int a, b, c, d;
    while (f >> a >> b >> c >> d) out.push_back(coord_id(a, b, c, d));
    return out;
}

static int shift_id4(int id, int sa, int sb, int sc, int sd, int fa=1, int fb=1, int fc=1, int fd=1) {
    int d = id % 7, c = (id / 7) % 7, b = (id / 49) % 7, a = id / 343;
    a = (fa * a + sa + 70) % 7;
    b = (fb * b + sb + 70) % 7;
    c = (fc * c + sc + 70) % 7;
    d = (fd * d + sd + 70) % 7;
    return coord_id(a, b, c, d);
}

static inline double h_lb(const array<int, 7>& m) {
    int sm = 0; for (int w = 0; w < 7; w++) sm += m[w];
    double best = (3.2588407547 / 7.0) * sm;
    for (int sh = 0; sh < 7; sh++) {
        double v1 = 0.0, v2 = 0.0;
        for (int w = 0; w < 7; w++) {
            v1 += YSTAR_2068[w] * m[(w + sh) % 7];
            v2 += YSTAR_2460[w] * m[(w + sh) % 7];
        }
        best = max(best, max(v1, v2));
    }
    static constexpr int K3[7][3] = {{0,2,4},{1,3,5},{2,4,6},{3,5,0},{4,6,1},{5,0,2},{6,1,3}};
    for (int i = 0; i < 7; i++) best = max(best, double(m[K3[i][0]]+m[K3[i][1]]+m[K3[i][2]]));
    return best;
}

struct Res {
    int best_sz = 0;
    double best_hlb = -1.0;
    array<int, 7> best_m{};
    int best_c = 0;
    vector<int> best_verts;
    // Also track max |I| separately!
    int max_sz = 0;
    double max_sz_hlb = -1.0;
    array<int, 7> max_sz_m{};
    vector<int> max_sz_verts;
};

static Res ls_skew(const vector<int>& init_verts, const array<int, 7>& tgt,
                   int n_steps, uint64_t seed, bool freeze_f56, double w_dist = 0.25) {
    mt19937_64 rng(seed);
    static thread_local uint8_t in_I[NV];
    static thread_local int conf[NV];
    memset(in_I, 0, sizeof(in_I));
    memset(conf, 0, sizeof(conf));
    array<int, 7> m{};
    vector<int> sel, mov; sel.reserve(320); mov.reserve(320);
    int cur_sz = 0;

    for (int u : init_verts) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u); m[u % 7]++; cur_sz++;
            if (!(freeze_f56 && u % 7 >= 5)) mov.push_back(u);
            for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
        }
    }
    vector<int> perm; perm.reserve(NV);
    for (int u = 0; u < NV; u++) {
        if (freeze_f56 && u % 7 >= 5) continue;
        perm.push_back(u);
    }
    shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u); mov.push_back(u); m[u % 7]++; cur_sz++;
            for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
        }
    }

    auto eval = [&](const array<int, 7>& mv) -> double {
        double s = double(mv[0]+mv[1]+mv[2]+mv[3]+mv[4]+mv[5]+mv[6]);
        if (w_dist > 0.0) {
            double pen = 0.0;
            for (int w = 0; w < 7; w++) {
                double d = double(mv[w] - tgt[w]);
                if (w >= 5 && d > 0) pen += 1.5 * d;
                else if (w < 5 && d < 0) pen += (-d);
            }
            s -= w_dist * pen;
        }
        return s;
    };

    double cur_sc = eval(m);
    Res res;
    res.best_sz = res.max_sz = cur_sz;
    res.best_hlb = res.max_sz_hlb = h_lb(m);
    res.best_m = res.max_sz_m = m;
    vector<uint8_t> best_in(in_I, in_I + NV);
    vector<uint8_t> max_in(in_I, in_I + NV);

    vector<int> dr, ad, fc; fc.reserve(1024);
    for (int step = 0; step < n_steps; step++) {
        if (mov.empty()) break;
        double frac = double(step) / double(n_steps);
        double T = 1.8 * pow(0.04 / 1.8, frac);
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
                if (freeze_f56 && v % 7 >= 5) continue;
                if (!in_I[v] && conf[v] == 0) fc.push_back(v);
            }
            if (!in_I[u] && conf[u] == 0) fc.push_back(u);
        }
        shuffle(fc.begin(), fc.end(), rng);
        ad.clear();
        for (int v : fc) {
            if (!in_I[v] && conf[v] == 0) {
                in_I[v] = 1; mov.push_back(v); ad.push_back(v); m[v % 7]++; cur_sz++;
                for (int k = 0; k < 404; k++) conf[ADJ[v][k]]++;
            }
        }
        double new_sc = eval(m);
        double delta = new_sc - cur_sc;
        double hl = h_lb(m);
        if (hl > res.best_hlb + 1e-9 || (abs(hl - res.best_hlb) < 1e-9 && cur_sz > res.best_sz)) {
            res.best_hlb = hl; res.best_sz = cur_sz; res.best_m = m;
            memcpy(best_in.data(), in_I, NV);
        }
        if (cur_sz > res.max_sz || (cur_sz == res.max_sz && hl > res.max_sz_hlb + 1e-9)) {
            res.max_sz = cur_sz; res.max_sz_hlb = hl; res.max_sz_m = m;
            memcpy(max_in.data(), in_I, NV);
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
    int c_ov = 0;
    for (int id4 = 0; id4 < N4; id4++) if (best_in[id4*7+5] && best_in[id4*7+6]) c_ov++;
    res.best_c = c_ov;
    for (int u = 0; u < NV; u++) {
        if (best_in[u]) res.best_verts.push_back(u);
        if (max_in[u]) res.max_sz_verts.push_back(u);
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
    string out_json = "k5_cb7_distinct_f56_results.json";
    if (argc > 1) m108_path = argv[1];
    if (argc > 2) out_json = argv[2];
    auto t0 = chrono::steady_clock::now();
    auto m108 = load_m108(m108_path);
    uint8_t in_k[N4]{};
    uint8_t nk_clos[N4]{};
    for (int u : m108) {
        in_k[u] = 1;
        int d = u%7, c=(u/7)%7, b=(u/49)%7, a=u/343;
        for (int i = 0; i < 81; i++) nk_clos[coord_id((a+N4_OFF[i][0]+7)%7,(b+N4_OFF[i][1]+7)%7,(c+N4_OFF[i][2]+7)%7,(d+N4_OFF[i][3]+7)%7)] = 1;
    }

    // 1. Screen ALL 2,401 shifts of d4_M108 for |K ∩ (K+s)| <= 48 maximizing |R(K ∪ (K+s))|!
    struct ShiftInfo { int sa, sb, sc, sd, ov, res_sz; };
    vector<ShiftInfo> best_shifts;
    for (int s = 1; s < N4; s++) {
        int sd = s%7, sc=(s/7)%7, sb=(s/49)%7, sa=s/343;
        int ov = 0;
        uint8_t kill[N4];
        memcpy(kill, nk_clos, N4);
        for (int u : m108) {
            int v = shift_id4(u, sa, sb, sc, sd);
            if (in_k[v]) ov++;
            int d = v%7, c=(v/7)%7, b=(v/49)%7, a=v/343;
            for (int i = 0; i < 81; i++) kill[coord_id((a+N4_OFF[i][0]+7)%7,(b+N4_OFF[i][1]+7)%7,(c+N4_OFF[i][2]+7)%7,(d+N4_OFF[i][3]+7)%7)] = 1;
        }
        int rsz = 0;
        for (int u = 0; u < N4; u++) if (!kill[u]) rsz++;
        if (ov <= 48) best_shifts.push_back({sa, sb, sc, sd, ov, rsz});
    }
    sort(best_shifts.begin(), best_shifts.end(), [](const ShiftInfo& x, const ShiftInfo& y) {
        return x.res_sz > y.res_sz;
    });
    cout << "Top 10 shifted copies of d4_M108 with overlap <= 48 (of " << best_shifts.size() << "):" << endl;
    for (int i = 0; i < min(10, (int)best_shifts.size()); i++) {
        const auto& si = best_shifts[i];
        cout << "  s=(" << si.sa << "," << si.sb << "," << si.sc << "," << si.sd
             << ") overlap=" << si.ov << " |R(K u K+s)|=" << si.res_sz << endl;
    }

    // 2. For top 6 shifts (and disjoint random pairs), seed F_5 subset K, F_6 subset K+s!
    // Also test target profiles [20,20,20,20,20,68,68], [24,24,24,24,24,60,60], [30,30,30,30,30,48,48]!
    struct OutRec {
        string tag;
        int sz, c_ov;
        double h_lb;
        array<int, 7> m;
        vector<int> verts;
    };
    vector<OutRec> outs;
    int n_threads = 8;

    cout << "\n=== SHIFTED DISTINCT (F_5, F_6) FROM d4_M108 ===" << endl;
    vector<pair<string, array<int, 7>>> targets = {
        {"t20_68", {20,20,20,20,20,68,68}},
        {"t24_60", {24,24,24,24,24,60,60}},
        {"t30_48", {30,30,30,30,30,48,48}},
    };
    for (const auto& [tname, tgt] : targets) {
        int b = tgt[5];
        mutex mtx; Res best_h, best_s;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < 48; tr += n_threads) {
                    const auto& si = best_shifts[tr % min(12, (int)best_shifts.size())];
                    mt19937_64 rg(0xD56001 + b * 997 + tr * 131);
                    vector<int> k1 = m108, k2;
                    k2.reserve(108);
                    for (int u : m108) k2.push_back(shift_id4(u, si.sa, si.sb, si.sc, si.sd));
                    shuffle(k1.begin(), k1.end(), rg);
                    shuffle(k2.begin(), k2.end(), rg);
                    vector<int> init;
                    for (int i = 0; i < b; i++) init.push_back(k1[i]*7 + 5);
                    for (int i = 0; i < b; i++) init.push_back(k2[i]*7 + 6);
                    bool freeze = (tr % 3 == 0);
                    double wd = (tr % 2 == 0) ? 0.35 : 0.0;
                    auto r = ls_skew(init, tgt, 200000, 0xD56777 + b*1009 + tr*73, freeze, wd);
                    lock_guard<mutex> lk(mtx);
                    if (r.best_hlb > best_h.best_hlb || (abs(r.best_hlb - best_h.best_hlb) < 1e-9 && r.best_sz > best_h.best_sz)) {
                        best_h = r;
                    }
                    if (r.max_sz > best_s.max_sz || (r.max_sz == best_s.max_sz && r.max_sz_hlb > best_s.max_sz_hlb)) {
                        best_s = r;
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
        cout << "  " << tname
             << " | best_h: |I|=" << best_h.best_sz << " h_lb=" << fixed << setprecision(3) << best_h.best_hlb
             << " c=" << best_h.best_c << " m=" << arr7_to_json(best_h.best_m)
             << " | max_I: |I|=" << best_s.max_sz << " h_lb=" << best_s.max_sz_hlb
             << " m=" << arr7_to_json(best_s.max_sz_m) << endl;
        outs.push_back({tname + "_best_h", best_h.best_sz, best_h.best_c, best_h.best_hlb, best_h.best_m, best_h.best_verts});
        outs.push_back({tname + "_max_I", best_s.max_sz, -1, best_s.max_sz_hlb, best_s.max_sz_m, best_s.max_sz_verts});
    }

    // 3. Also test seeding F_5=K(size 68), F_6=K'(size 68) with ZERO overlap from Z_7-shift K+s where
    //    F_1, F_3 are seeded from a K_108 residue? No, test s=(0,0,0,3) (big shift), s=(1,1,1,1), s=(0,0,1,2)!
    cout << "\n=== UNCONSTRAINED DISTINCT-OVERLAP FULL-GRAPH SKEW CLIMB (w_dist=0.5) ===" << endl;
    for (const auto& [tname, tgt] : targets) {
        mutex mtx; Res best_h, best_s;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < 32; tr += n_threads) {
                    auto r = ls_skew({}, tgt, 200000, 0x998800 + tgt[5]*7919 + tr*97, false, 0.5);
                    lock_guard<mutex> lk(mtx);
                    if (r.best_hlb > best_h.best_hlb || (abs(r.best_hlb - best_h.best_hlb) < 1e-9 && r.best_sz > best_h.best_sz)) best_h = r;
                    if (r.max_sz > best_s.max_sz) best_s = r;
                }
            });
        }
        for (auto& th : ths) th.join();
        cout << "  " << tname << "_free | best_h: |I|=" << best_h.best_sz << " h_lb=" << fixed << setprecision(3) << best_h.best_hlb
             << " c=" << best_h.best_c << " m=" << arr7_to_json(best_h.best_m) << endl;
        outs.push_back({tname + "_free_best_h", best_h.best_sz, best_h.best_c, best_h.best_hlb, best_h.best_m, best_h.best_verts});
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf(out_json);
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n  \"top_shifts\": [\n";
    for (int i = 0; i < min(10, (int)best_shifts.size()); i++) {
        const auto& si = best_shifts[i];
        jf << "    {\"s\": [" << si.sa << "," << si.sb << "," << si.sc << "," << si.sd
           << "], \"overlap\": " << si.ov << ", \"res_sz\": " << si.res_sz << "}"
           << (i + 1 < min(10, (int)best_shifts.size()) ? "," : "") << "\n";
    }
    jf << "  ],\n  \"runs\": [\n";
    for (size_t i = 0; i < outs.size(); i++) {
        const auto& r = outs[i];
        jf << "    {\"tag\": \"" << r.tag << "\", \"size\": " << r.sz
           << ", \"overlap_f56\": " << r.c_ov
           << ", \"h_lb\": " << fixed << setprecision(6) << r.h_lb
           << ", \"m\": " << arr7_to_json(r.m)
           << ", \"witness\": " << vec_to_json(r.verts) << "}"
           << (i + 1 < outs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    cout << "Saved " << out_json << " in " << el << " s" << endl;
    return 0;
}
