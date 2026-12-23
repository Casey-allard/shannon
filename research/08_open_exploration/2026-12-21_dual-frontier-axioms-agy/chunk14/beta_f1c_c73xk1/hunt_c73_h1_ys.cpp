// Chunk 14 Goal A (Bonus) — y*-guided MWIS C++ hunter for C_7^3 ⊠ H_1
// Uses exact TH(C_9) dual vectors y* from:
//   - record 67-IS m=[8,5,5,2,6,7,8,12,14] (h = 33.10464608)
//   - skewed corner m=[18,18,5,5,5,5,5,5,5] (N=71, h = 34.72666733 > R0^-3!)
//   - skewed corner m=[21,21,4,4,4,4,4,4,4] (N=70, h = 34.37680588)
//   - skewed corner m=[27,27,2,2,2,2,2,2,2] (N=68, h = 33.68564717)
//   - skewed corner m=[30,30,1,1,1,1,1,1,1] (N=67, h = 33.34237323)
// Plus direct DLS optimizing w(I) = sum_{u in I} y*[u % 9] with exact (1,1), (1,2), (2,2) swaps!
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
#include <string>
#include <thread>
#include <vector>

using namespace std;

static inline bool c7_cl(int x, int y) { int d = (x - y + 7) % 7; return d <= 1 || d == 6; }
static inline bool h1_cl(int x, int y) { int d = (x - y + 9) % 9; return d == 0 || (d >= 2 && d <= 7); }

static constexpr int NV = 343 * 9;
static constexpr int MAXD = 188;
static uint16_t ADJ[NV][MAXD];
static uint64_t BIT[NV][49];

static void init_graph() {
    memset(BIT, 0, sizeof(BIT));
    for (int u = 0; u < NV; u++) {
        int c1 = u / 9, h1 = u % 9;
        int x1 = c1 / 49, y1 = (c1 / 7) % 7, z1 = c1 % 7, d = 0;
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
    for (int u : verts) for (int i = 0; i < MAXD; i++) if (mark[ADJ[u][i]]) return false;
    return true;
}

static array<int, 9> fiber_counts(const vector<int>& verts) {
    array<int, 9> m{};
    for (int u : verts) m[u % 9]++;
    return m;
}

struct Hit { double wsum; int sz; string tag; array<int, 9> m; vector<int> verts; };
static mutex g_mtx;
static vector<Hit> g_hits;

static void record_hit(const string& tag, const vector<int>& v, double wsum) {
    if (!verify_is(v)) { cerr << "INVALID IS " << tag << "\n"; exit(2); }
    auto m = fiber_counts(v);
    vector<int> sv = v; sort(sv.begin(), sv.end());
    lock_guard<mutex> lk(g_mtx);
    bool updated = false;
    for (auto& h : g_hits) {
        if (h.tag == tag) {
            if (wsum > h.wsum + 1e-9) { h = {wsum, (int)sv.size(), tag, m, sv}; }
            updated = true;
            break;
        }
    }
    if (!updated) g_hits.push_back({wsum, (int)sv.size(), tag, m, sv});
}

// Weighted DLS maximizing sum_{u in I} y[u % 9]
static void weighted_dls(const string& tag, const array<double, 9>& y, uint64_t seed, double seconds) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();

    uint8_t in_I[NV]{};
    int conf[NV]{};
    int pen[NV]; fill(pen, pen + NV, 1);
    double w_node[NV];
    for (int u = 0; u < NV; u++) w_node[u] = y[u % 9];

    vector<int> sel, best_v;
    double cur_w = 0.0, best_w = -1.0;

    auto add_v = [&](int u) { in_I[u] = 1; sel.push_back(u); cur_w += w_node[u]; for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]++; };
    auto rem_at = [&](int idx) { int u = sel[idx]; sel[idx] = sel.back(); sel.pop_back(); in_I[u] = 0; cur_w -= w_node[u]; for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]--; return u; };
    auto fill_g = [&]() {
        while (true) {
            int pick = -1; double bp = -1e18; int ties = 0;
            for (int v = 0; v < NV; v++) {
                if (!in_I[v] && conf[v] == 0) {
                    double sc = w_node[v] / (double)pen[v];
                    if (sc > bp + 1e-12) { bp = sc; pick = v; ties = 1; }
                    else if (fabs(sc - bp) < 1e-12) { ties++; if ((int)(rng() % ties) == 0) pick = v; }
                }
            }
            if (pick < 0) break;
            add_v(pick);
        }
    };

    fill_g();
    best_w = cur_w; best_v = sel;
    long long it = 0;
    vector<int> cand, ones;
    while (true) {
        it++;
        if ((it & 255) == 0) if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        bool added = false;
        for (int v = 0; v < NV; v++) if (!in_I[v] && conf[v] == 0) { add_v(v); added = true; }
        if (added) {
            fill_g();
            if (cur_w > best_w + 1e-9) { best_w = cur_w; best_v = sel; record_hit(tag, best_v, best_w); }
            continue;
        }
        // Try improving (1,1) or (1,2) swap
        bool imp = false;
        int ns = (int)sel.size();
        int st = (int)(rng() % max(1, ns));
        for (int si = 0; si < ns && !imp; si++) {
            int idx = (st + si) % ns;
            int u = sel[idx];
            double wu = w_node[u];
            cand.clear();
            for (int i = 0; i < MAXD; i++) {
                int v = ADJ[u][i];
                if (conf[v] == 1) cand.push_back(v);
            }
            int m = (int)cand.size();
            for (int a = 0; a < m && !imp; a++) {
                int va = cand[a];
                if (w_node[va] > wu + 1e-9) {
                    rem_at(idx); add_v(va); fill_g(); imp = true; break;
                }
                for (int b = a + 1; b < m; b++) {
                    int vb = cand[b];
                    if (w_node[va] + w_node[vb] > wu + 1e-9 && !(BIT[vb][va >> 6] & (1ULL << (va & 63)))) {
                        rem_at(idx); add_v(va); add_v(vb); fill_g(); imp = true; break;
                    }
                }
            }
        }
        if (imp) {
            if (cur_w > best_w + 1e-9) { best_w = cur_w; best_v = sel; record_hit(tag, best_v, best_w); }
            continue;
        }
        // Plateau (1,1) or penalty bump + drop
        ones.clear();
        for (int v = 0; v < NV; v++) if (!in_I[v] && conf[v] == 1) ones.push_back(v);
        if (!ones.empty() && u01(rng) < 0.80) {
            int bp_v = -1; double bp = 1e18;
            for (int t = 0; t < min(24, (int)ones.size()); t++) {
                int v = ones[rng() % ones.size()];
                double sc = (double)pen[v] / max(1e-6, w_node[v]);
                if (sc < bp) { bp = sc; bp_v = v; }
            }
            if (bp_v >= 0) {
                for (int i = 0; i < (int)sel.size(); i++) {
                    int u = sel[i];
                    if (BIT[bp_v][u >> 6] & (1ULL << (u & 63))) {
                        if (w_node[bp_v] >= w_node[u] - 0.12) {
                            int rem = rem_at(i); pen[rem]++; add_v(bp_v); fill_g();
                        }
                        break;
                    }
                }
            }
        } else {
            for (int u : sel) pen[u]++;
            if ((it & 63) == 0) for (int v = 0; v < NV; v++) if (pen[v] > 1) pen[v]--;
            int drops = min((int)sel.size() - 1, 1 + (int)(rng() % 5));
            for (int d = 0; d < drops; d++) rem_at((int)(rng() % sel.size()));
            if (u01(rng) < 0.45) {
                int v = (int)(rng() % NV);
                if (!in_I[v]) {
                    for (int i = (int)sel.size() - 1; i >= 0; i--) {
                        int u = sel[i];
                        if (BIT[v][u >> 6] & (1ULL << (u & 63))) rem_at(i);
                    }
                    add_v(v);
                }
            }
            fill_g();
        }
        if (cur_w > best_w + 1e-9) { best_w = cur_w; best_v = sel; record_hit(tag, best_v, best_w); }
    }
    record_hit(tag, best_v, best_w);
    auto bm = fiber_counts(best_v);
    lock_guard<mutex> lk(g_mtx);
    cout << "[y*-DLS] " << tag << " best_w=" << fixed << setprecision(6) << best_w
         << " |I|=" << best_v.size() << " m=[";
    for (int i = 0; i < 9; i++) cout << bm[i] << (i < 8 ? "," : "");
    cout << "] iters=" << it << endl;
}

int main(int argc, char** argv) {
    string ys_path = (argc >= 2) ? argv[1] : "";
    double budget = (argc >= 3) ? stod(argv[2]) : 25.0;
    string out_path = (argc >= 4) ? argv[3] : "hunt_c73_h1_ys_out.json";
    init_graph();

    // Parse simple lines: tag y0 y1 ... y8
    vector<pair<string, array<double, 9>>> vecs;
    ifstream ifs(ys_path);
    string line;
    while (getline(ifs, line)) {
        if (line.empty()) continue;
        string tag; array<double, 9> y{};
        // simple whitespace parse
        size_t p = 0;
        auto next_tok = [&]() -> string {
            while (p < line.size() && (line[p] == ' ' || line[p] == '\t')) p++;
            size_t s = p;
            while (p < line.size() && line[p] != ' ' && line[p] != '\t') p++;
            return line.substr(s, p - s);
        };
        tag = next_tok();
        if (tag.empty()) continue;
        bool ok = true;
        for (int i = 0; i < 9; i++) {
            string tok = next_tok();
            if (tok.empty()) { ok = false; break; }
            y[i] = stod(tok);
        }
        if (ok) vecs.push_back({tag, y});
    }
    cout << "Loaded " << vecs.size() << " y* vectors" << endl;

    vector<thread> threads;
    for (size_t i = 0; i < vecs.size(); i++) {
        threads.emplace_back([&, i]() {
            weighted_dls(vecs[i].first, vecs[i].second, 9001 + i * 137, budget);
        });
    }
    for (auto& th : threads) th.join();

    ofstream ofs(out_path);
    ofs << "{\n  \"hits\": [\n";
    for (size_t i = 0; i < g_hits.size(); i++) {
        const auto& h = g_hits[i];
        ofs << "    {\"tag\": \"" << h.tag << "\", \"size\": " << h.sz << ", \"wsum\": "
            << fixed << setprecision(10) << h.wsum << ", \"m\": [";
        for (int k = 0; k < 9; k++) ofs << h.m[k] << (k < 8 ? "," : "");
        ofs << "], \"verts\": [";
        for (size_t k = 0; k < h.verts.size(); k++) ofs << h.verts[k] << (k + 1 < h.verts.size() ? "," : "");
        ofs << "]}" << (i + 1 < g_hits.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    return 0;
}
