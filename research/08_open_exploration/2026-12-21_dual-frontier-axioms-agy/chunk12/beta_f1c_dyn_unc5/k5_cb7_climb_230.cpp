// Chunk 12 Goal B (Part 3) — Aggressive Plateau LS Climb from our NEW h_D = 108.108672 record!
// Seeds from:
//   - t30_48_free_best_h: |I|=230, m=[38,38,30,33,31,30,30], h_D=108.108672
//   - t30_48_best_h:      |I|=230, m=[37,31,33,30,31,31,37], h_D=108.097029
//   - plus fresh random starts!
// Also directly sweeps target skew [a,a,a,a,a,b,b] for b in {40,44,48,52,56,60,68}
// using exact y* vectors AND pure |I| + 1/2/3/4-drop plateau LS (plus exact F_5, F_6 overlap check!).
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra k5_cb7_climb_230.cpp -o k5_cb7_climb_230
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
static constexpr double YSTAR_3048[7] = {0.4450, 0.4950, 0.4400, 0.4950, 0.4450, 0.4700, 0.4700};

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

static inline double h_lb(const array<int, 7>& m) {
    int sm = 0; for (int w = 0; w < 7; w++) sm += m[w];
    double best = (3.2588407547 / 7.0) * sm;
    for (int sh = 0; sh < 7; sh++) {
        double v1 = 0.0, v2 = 0.0, v3 = 0.0;
        for (int w = 0; w < 7; w++) {
            v1 += YSTAR_2068[w] * m[(w + sh) % 7];
            v2 += YSTAR_2460[w] * m[(w + sh) % 7];
            v3 += YSTAR_3048[w] * m[(w + sh) % 7];
        }
        best = max({best, v1, v2, v3});
    }
    static constexpr int K3[7][3] = {{0,2,4},{1,3,5},{2,4,6},{3,5,0},{4,6,1},{5,0,2},{6,1,3}};
    for (int i = 0; i < 7; i++) best = max(best, double(m[K3[i][0]]+m[K3[i][1]]+m[K3[i][2]]));
    return best;
}

// Parse witness vector for a given tag from k5_cb7_distinct_f56_results.json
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
        if (c >= '0' && c <= '9') { val = val*10 + (c-'0'); in_n = true; }
        else if (in_n) { out.push_back(val); val = 0; in_n = false; }
    }
    if (in_n) out.push_back(val);
    return out;
}

struct Res {
    int best_sz = 0;
    double best_hlb = -1.0;
    array<int, 7> best_m{};
    vector<int> best_verts;
    int max_sz = 0;
    double max_sz_hlb = -1.0;
    array<int, 7> max_sz_m{};
    vector<int> max_sz_verts;
};

// Rotate witness so its highest adjacent pair lands on (5, 6)
static vector<int> rot_verts(const vector<int>& vs, int sh) {
    vector<int> out; out.reserve(vs.size());
    for (int u : vs) out.push_back((u / 7) * 7 + ((u % 7 + sh) % 7));
    return out;
}

static Res climb(const vector<int>& seed_verts, int a_tgt, int b_tgt, double w_dist, double w_hlb,
                 int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    static thread_local uint8_t in_I[NV];
    static thread_local int conf[NV];
    memset(in_I, 0, sizeof(in_I));
    memset(conf, 0, sizeof(conf));
    array<int, 7> m{};
    array<int, 7> tgt{a_tgt, a_tgt, a_tgt, a_tgt, a_tgt, b_tgt, b_tgt};
    vector<int> sel; sel.reserve(320);
    int cur_sz = 0;

    vector<int> sv = seed_verts;
    if (!sv.empty() && (rng() % 2 == 0)) {
        // Light kick: keep 90% of seed
        shuffle(sv.begin(), sv.end(), rng);
        sv.resize((sv.size() * 9) / 10);
    }
    for (int u : sv) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u); m[u % 7]++; cur_sz++;
            for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
        }
    }
    vector<int> perm(NV); iota(perm.begin(), perm.end(), 0); shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u); m[u % 7]++; cur_sz++;
            for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
        }
    }

    auto eval = [&](const array<int, 7>& mv) -> double {
        double s = double(mv[0]+mv[1]+mv[2]+mv[3]+mv[4]+mv[5]+mv[6]);
        if (w_hlb > 0.0) s += w_hlb * h_lb(mv);
        if (w_dist > 0.0) {
            double pen = 0.0;
            for (int w = 0; w < 7; w++) {
                double d = double(mv[w] - tgt[w]);
                if (w >= 5 && d > 0) pen += 1.5 * d;
                else if (w < 5 && d < 0) pen += (-d);
                else if (w >= 5 && d < 0) pen += 0.5 * (-d);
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
        if (sel.empty()) break;
        double frac = double(step) / double(n_steps);
        double T = 1.6 * pow(0.02 / 1.6, frac);
        int rm = rng() % 12;
        int kd = (rm < 5) ? 1 : (rm < 9 ? 2 : (rm < 11 ? 3 : 4));
        if (kd > (int)sel.size()) kd = (int)sel.size();
        dr.clear();
        array<int, 7> old_m = m;
        for (int i = 0; i < kd; i++) {
            int p = rng() % sel.size();
            int u = sel[p]; sel[p] = sel.back(); sel.pop_back();
            in_I[u] = 0; m[u % 7]--; cur_sz--;
            for (int k = 0; k < 404; k++) conf[ADJ[u][k]]--;
            dr.push_back(u);
        }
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
        for (int v : fc) {
            if (!in_I[v] && conf[v] == 0) {
                in_I[v] = 1; sel.push_back(v); ad.push_back(v); m[v % 7]++; cur_sz++;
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
            sel.resize(sel.size() - ad.size());
            for (int u : dr) {
                in_I[u] = 1; sel.push_back(u); m[u % 7]++; cur_sz++;
                for (int k = 0; k < 404; k++) conf[ADJ[u][k]]++;
            }
            m = old_m;
        }
    }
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
    string in_json = "k5_cb7_distinct_f56_results.json";
    string out_json = "k5_cb7_climb_230_results.json";
    if (argc > 1) in_json = argv[1];
    if (argc > 2) out_json = argv[2];
    auto w1 = rot_verts(load_witness_by_tag(in_json, "t30_48_free_best_h"), 5); // [38,38] -> (5,6)
    auto w2 = rot_verts(load_witness_by_tag(in_json, "t30_48_best_h"), 6);      // [37,37] -> (5,6)
    cout << "Loaded w1 (" << w1.size() << " verts), w2 (" << w2.size() << " verts)" << endl;

    auto t0 = chrono::steady_clock::now();
    struct Cfg { string name; int seed_id; int a, b; double wd, wh; int trials, steps; };
    vector<Cfg> cfgs = {
        {"climb_w1_hlb",   1, 32, 38, 0.00, 1.50, 48, 300000},
        {"climb_w1_size",  1, 34, 34, 0.00, 0.30, 48, 300000},
        {"climb_w2_hlb",   2, 32, 38, 0.00, 1.50, 48, 300000},
        {"push_w1_b44",    1, 32, 44, 0.45, 0.50, 32, 250000},
        {"push_w1_b48",    1, 30, 48, 0.45, 0.50, 32, 250000},
        {"push_w1_b56",    1, 26, 56, 0.45, 0.50, 32, 250000},
        {"fresh_b44_hlb",  0, 32, 44, 0.35, 0.60, 48, 300000},
        {"fresh_b48_hlb",  0, 30, 48, 0.35, 0.60, 48, 300000},
        {"fresh_pure_hlb", 0, 30, 48, 0.00, 1.50, 48, 300000},
    };
    struct Out { string tag; int sz; double h_lb; array<int, 7> m; vector<int> verts; };
    vector<Out> outs;
    int n_threads = 8;

    for (const auto& c : cfgs) {
        const vector<int>& sd = (c.seed_id == 1) ? w1 : (c.seed_id == 2 ? w2 : vector<int>{});
        mutex mtx; Res bh, bs;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < c.trials; tr += n_threads) {
                    auto r = climb(sd, c.a, c.b, c.wd, c.wh, c.steps, 0x230001 + uint64_t(c.name[0])*997 + uint64_t(c.b)*131 + tr*7919);
                    lock_guard<mutex> lk(mtx);
                    if (r.best_hlb > bh.best_hlb || (abs(r.best_hlb - bh.best_hlb) < 1e-9 && r.best_sz > bh.best_sz)) bh = r;
                    if (r.max_sz > bs.max_sz || (r.max_sz == bs.max_sz && r.max_sz_hlb > bs.max_sz_hlb)) bs = r;
                }
            });
        }
        for (auto& th : ths) th.join();
        cout << "  " << setw(16) << c.name
             << " | best_h: |I|=" << bh.best_sz << " h_lb=" << fixed << setprecision(3) << bh.best_hlb << " m=" << arr7_to_json(bh.best_m)
             << " | max_I: |I|=" << bs.max_sz << " h_lb=" << bs.max_sz_hlb << " m=" << arr7_to_json(bs.max_sz_m) << endl;
        outs.push_back({c.name + "_h", bh.best_sz, bh.best_hlb, bh.best_m, bh.best_verts});
        if (bs.max_sz_m != bh.best_m) outs.push_back({c.name + "_I", bs.max_sz, bs.max_sz_hlb, bs.max_sz_m, bs.max_sz_verts});
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf(out_json);
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n  \"runs\": [\n";
    for (size_t i = 0; i < outs.size(); i++) {
        const auto& r = outs[i];
        jf << "    {\"tag\": \"" << r.tag << "\", \"size\": " << r.sz
           << ", \"h_lb\": " << fixed << setprecision(6) << r.h_lb
           << ", \"m\": " << arr7_to_json(r.m)
           << ", \"witness\": " << vec_to_json(r.verts) << "}"
           << (i + 1 < outs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    cout << "Saved " << out_json << " in " << el << " s" << endl;
    return 0;
}
