// Chunk 12 Goal B (Part 4) — Intensive Iterated Local Search (ILS) & Exact-Slope Climb
// on C_7^4 ⊠ Cbar_7 (16,807 vertices) pushing past our NEW records:
//   - |I| = 232 (m = [41,30,30,30,30,30,41], h_D = 108.765223)
//   - h_D = 108.988701 (|I| = 231, m = [48,27,27,27,27,27,48])
//   - b = 50 (|I| = 230, m = [50,50,26,26,26,26,26], h_D = 108.729860)
//
// Exact analytical slope along [a,a,a,a,a,b,b] (b >= a) in D(Cbar_7):
//   h_D([a,a,a,a,a,b,b]) = b + (1/r_0 - 1) * a = b + 2.2588407547 * a
//   F1c kill threshold:  b + 2.2588407547 * a > 112.785315!
//     (e.g. [27x5, 52x2], [24x5, 59x2], [20x5, 68x2], [19x5, 70x2]!)
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra k5_cb7_push_236.cpp -o k5_cb7_push_236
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
static constexpr double YSTAR_2748[7] = {0.4400, 0.4880, 0.4028, 0.4880, 0.4400, 0.5000, 0.5000};
static constexpr double C_SLOPE = 2.2588407547461085; // 1/r_0 - 1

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

// Fast exact conservative lower bound on h_D(m)
static inline double h_lb(const array<int, 7>& m) {
    int sm = 0; for (int w = 0; w < 7; w++) sm += m[w];
    double best = (3.2588407547 / 7.0) * sm;
    // Exact formula lower bound for any rotation (w, w+1) as (5, 6)!
    for (int sh = 0; sh < 7; sh++) {
        int b = min(m[(5 + sh) % 7], m[(6 + sh) % 7]);
        int a = min({m[(0+sh)%7], m[(1+sh)%7], m[(2+sh)%7], m[(3+sh)%7], m[(4+sh)%7]});
        if (b >= a) best = max(best, double(b) + C_SLOPE * double(a));
        double v1 = 0.0, v2 = 0.0;
        for (int w = 0; w < 7; w++) {
            v1 += YSTAR_2068[w] * m[(w + sh) % 7];
            v2 += YSTAR_2748[w] * m[(w + sh) % 7];
        }
        best = max({best, v1, v2});
    }
    static constexpr int K3[7][3] = {{0,2,4},{1,3,5},{2,4,6},{3,5,0},{4,6,1},{5,0,2},{6,1,3}};
    for (int i = 0; i < 7; i++) best = max(best, double(m[K3[i][0]]+m[K3[i][1]]+m[K3[i][2]]));
    return best;
}

static vector<int> load_witness_by_tag(const string& path, const string& tag) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    string key = "\"tag\": \"" + tag + "\"";
    auto p = s.find(key);
    if (p == string::npos) { cerr << "Tag not found: " << tag << endl; exit(1); }
    auto wp = s.find("\"witness\": [", p);
    auto ep = s.find(']', wp);
    string sub = s.substr(wp + 12, ep - (wp + 12));
    vector<int> out; int val = 0; bool in_n = false;
    for (char c : sub) {
        if (c >= '0' && c <= '9') { val = val*10 + (c-'0'); in_n = true; }
        else if (in_n) { out.push_back(val); val = 0; in_n = false; }
    }
    if (in_n) out.push_back(val);
    return out;
}

static vector<int> rot_verts(const vector<int>& vs, int sh) {
    vector<int> out; out.reserve(vs.size());
    for (int u : vs) out.push_back((u / 7) * 7 + ((u % 7 + sh) % 7));
    return out;
}

struct BestState {
    int sz = 0;
    double hlb = -1.0;
    array<int, 7> m{};
    vector<int> verts;
};

// ILS: alternates SA 1/2/3/4-drop plateau LS with targeted ruins-and-recreate kicks!
// Mode 0: maximize h_lb + 0.3*|I|
// Mode 1: pure |I| (break 232 -> 233+!)
// Mode 2: exact push along (5,6) >= b, (0..4) >= a (maximize b + C_SLOPE*a + 0.3*sum!)
static pair<BestState, BestState> run_ils(const vector<int>& seed_verts, int mode, int n_rounds,
                                          int steps_per_round, uint64_t seed) {
    mt19937_64 rng(seed);
    static thread_local uint8_t in_I[NV], best_h_in[NV], best_s_in[NV];
    static thread_local int conf[NV];
    memset(in_I, 0, sizeof(in_I));
    memset(conf, 0, sizeof(conf));
    array<int, 7> m{};
    vector<int> sel; sel.reserve(350);
    int cur_sz = 0;

    auto add_v = [&](int u) {
        in_I[u] = 1; sel.push_back(u); m[u % 7]++; cur_sz++;
        for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
    };
    auto rem_idx = [&](int p) -> int {
        int u = sel[p]; sel[p] = sel.back(); sel.pop_back();
        in_I[u] = 0; m[u % 7]--; cur_sz--;
        for (int k = 0; k < 404; k++) conf[ADJ[u][k]]--;
        return u;
    };

    for (int u : seed_verts) if (!in_I[u] && conf[u] == 0) add_v(u);
    vector<int> perm(NV); iota(perm.begin(), perm.end(), 0); shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) if (!in_I[u] && conf[u] == 0) add_v(u);

    auto eval = [&](const array<int, 7>& mv) -> double {
        double sm = double(mv[0]+mv[1]+mv[2]+mv[3]+mv[4]+mv[5]+mv[6]);
        if (mode == 1) return sm + 0.01 * h_lb(mv);
        if (mode == 2) {
            // Fixed orientation (5,6) high, (0..4) balanced!
            double b_eff = 0.5 * (mv[5] + mv[6]);
            double a_min = double(min({mv[0], mv[1], mv[2], mv[3], mv[4]}));
            double a_avg = 0.2 * (mv[0] + mv[1] + mv[2] + mv[3] + mv[4]);
            return b_eff + C_SLOPE * (0.65 * a_min + 0.35 * a_avg) + 0.25 * sm;
        }
        if (mode == 3) {
            // Aggressive skew: push F_5, F_6 to >= 52 while keeping F_0..F_4 >= 24!
            double b_min = double(min(mv[5], mv[6]));
            double a_min = double(min({mv[0], mv[1], mv[2], mv[3], mv[4]}));
            double skew_bonus = 0.6 * min(b_min, 72.0) + 1.5 * a_min;
            return h_lb(mv) + skew_bonus + 0.15 * sm;
        }
        return h_lb(mv) + 0.25 * sm;
    };

    BestState bh, bs;
    bh.sz = bs.sz = cur_sz;
    bh.hlb = bs.hlb = h_lb(m);
    bh.m = bs.m = m;
    memcpy(best_h_in, in_I, NV);
    memcpy(best_s_in, in_I, NV);

    // Keep track of round-start best
    vector<uint8_t> cur_best_in(in_I, in_I + NV);
    double cur_best_sc = eval(m);

    vector<int> dr, ad, fc; fc.reserve(1024);
    for (int rnd = 0; rnd < n_rounds; rnd++) {
        // Restore best of previous round (with probability 0.8) and apply a kick of size 4..10!
        if (rnd > 0 && (rng() % 5 != 0)) {
            memset(in_I, 0, sizeof(in_I));
            memset(conf, 0, sizeof(conf));
            sel.clear(); m = {}; cur_sz = 0;
            for (int u = 0; u < NV; u++) if (cur_best_in[u]) add_v(u);
        }
        if (rnd > 0) {
            int kick = 4 + int(rng() % 7);
            if (kick > (int)sel.size()) kick = (int)sel.size();
            fc.clear();
            for (int i = 0; i < kick; i++) {
                int u = rem_idx(int(rng() % sel.size()));
                for (int k = 0; k < 404; k++) fc.push_back(ADJ[u][k]);
            }
            shuffle(fc.begin(), fc.end(), rng);
            for (int v : fc) if (!in_I[v] && conf[v] == 0) add_v(v);
        }
        double cur_sc = eval(m);
        for (int step = 0; step < steps_per_round; step++) {
            if (sel.empty()) break;
            double frac = double(step) / double(steps_per_round);
            double T = 1.4 * pow(0.015 / 1.4, frac);
            int rm = rng() % 12;
            int kd = (rm < 5) ? 1 : (rm < 9 ? 2 : (rm < 11 ? 3 : 4));
            if (kd > (int)sel.size()) kd = (int)sel.size();
            dr.clear();
            for (int i = 0; i < kd; i++) dr.push_back(rem_idx(int(rng() % sel.size())));
            fc.clear();
            for (int u : dr) {
                for (int k = 0; k < 404; k++) {
                    int v = ADJ[u][k];
                    if (!in_I[v] && conf[v] == 0) fc.push_back(v);
                }
                if (!in_I[u] && conf[u] == 0) fc.push_back(u);
            }
            shuffle(fc.begin(), fc.end(), rng);
            ad.clear();
            for (int v : fc) if (!in_I[v] && conf[v] == 0) { add_v(v); ad.push_back(v); }
            double new_sc = eval(m);
            double delta = new_sc - cur_sc;
            double hl = h_lb(m);
            if (hl > bh.hlb + 1e-9 || (abs(hl - bh.hlb) < 1e-9 && cur_sz > bh.sz)) {
                bh.hlb = hl; bh.sz = cur_sz; bh.m = m; memcpy(best_h_in, in_I, NV);
            }
            if (cur_sz > bs.sz || (cur_sz == bs.sz && hl > bs.hlb + 1e-9)) {
                bs.sz = cur_sz; bs.hlb = hl; bs.m = m; memcpy(best_s_in, in_I, NV);
            }
            if (new_sc > cur_best_sc + 1e-9) {
                cur_best_sc = new_sc;
                memcpy(cur_best_in.data(), in_I, NV);
            }
            if (delta >= -1e-9 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(delta / T)) {
                cur_sc = new_sc;
            } else {
                for (int v : ad) {
                    in_I[v] = 0; m[v % 7]--; cur_sz--;
                    for (int k = 0; k < 404; k++) conf[ADJ[v][k]]--;
                }
                sel.resize(sel.size() - ad.size());
                for (int u : dr) add_v(u);
            }
        }
    }
    for (int u = 0; u < NV; u++) {
        if (best_h_in[u]) bh.verts.push_back(u);
        if (best_s_in[u]) bs.verts.push_back(u);
    }
    return {bh, bs};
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
    string in_json = "k5_cb7_climb_230_results.json";
    string out_json = "k5_cb7_push_236_results.json";
    if (argc > 1) in_json = argv[1];
    if (argc > 2) out_json = argv[2];

    auto w_2748 = rot_verts(load_witness_by_tag(in_json, "climb_w1_hlb_h"), 6); // [48,27..27,48] -> [27..27,48,48]
    auto w_3041 = rot_verts(load_witness_by_tag(in_json, "climb_w1_hlb_I"), 6); // [41,30..30,41] -> [30..30,41,41]
    auto w_2650 = rot_verts(load_witness_by_tag(in_json, "fresh_pure_hlb_h"), 5); // [50,50,26..26] -> [26..26,50,50]
    cout << "Loaded seeds: w_2748=" << w_2748.size() << " w_3041=" << w_3041.size() << " w_2650=" << w_2650.size() << endl;

    auto t0 = chrono::steady_clock::now();
    struct Cfg { string name; int seed_id; int mode; int workers; int rounds; int steps; };
    vector<Cfg> cfgs = {
        {"ils_2748_h",     1, 0, 16, 12, 80000},
        {"ils_2748_size",  1, 1, 16, 12, 80000},
        {"ils_2748_slope", 1, 2, 16, 12, 80000},
        {"ils_2748_skew",  1, 3, 16, 12, 80000},
        {"ils_3041_size",  2, 1, 16, 12, 80000},
        {"ils_3041_h",     2, 0, 16, 12, 80000},
        {"ils_2650_skew",  3, 3, 16, 12, 80000},
        {"ils_2650_slope", 3, 2, 16, 12, 80000},
    };
    struct Out { string tag; int sz; double hlb; array<int, 7> m; vector<int> verts; };
    vector<Out> outs;
    int n_threads = 8;

    for (const auto& c : cfgs) {
        const vector<int>& sd = (c.seed_id == 1) ? w_2748 : (c.seed_id == 2 ? w_3041 : w_2650);
        mutex mtx; BestState bh, bs;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int w = tid; w < c.workers; w += n_threads) {
                    auto [rh, rs] = run_ils(sd, c.mode, c.rounds, c.steps, 0x236001 + uint64_t(c.name[4])*997 + uint64_t(c.mode)*131 + w*7919);
                    lock_guard<mutex> lk(mtx);
                    if (rh.hlb > bh.hlb + 1e-9 || (abs(rh.hlb - bh.hlb) < 1e-9 && rh.sz > bh.sz)) bh = rh;
                    if (rs.sz > bs.sz || (rs.sz == bs.sz && rs.hlb > bs.hlb + 1e-9)) bs = rs;
                }
            });
        }
        for (auto& th : ths) th.join();
        cout << "  " << setw(16) << c.name
             << " | best_h: |I|=" << bh.sz << " h_lb=" << fixed << setprecision(3) << bh.hlb << " m=" << arr7_to_json(bh.m)
             << " | max_I: |I|=" << bs.sz << " h_lb=" << bs.hlb << " m=" << arr7_to_json(bs.m) << endl;
        outs.push_back({c.name + "_h", bh.sz, bh.hlb, bh.m, bh.verts});
        if (bs.m != bh.m) outs.push_back({c.name + "_I", bs.sz, bs.hlb, bs.m, bs.verts});
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf(out_json);
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n  \"runs\": [\n";
    for (size_t i = 0; i < outs.size(); i++) {
        const auto& r = outs[i];
        jf << "    {\"tag\": \"" << r.tag << "\", \"size\": " << r.sz
           << ", \"h_lb\": " << fixed << setprecision(6) << r.hlb
           << ", \"m\": " << arr7_to_json(r.m)
           << ", \"witness\": " << vec_to_json(r.verts) << "}"
           << (i + 1 < outs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    cout << "Saved " << out_json << " in " << el << " s" << endl;
    return 0;
}
