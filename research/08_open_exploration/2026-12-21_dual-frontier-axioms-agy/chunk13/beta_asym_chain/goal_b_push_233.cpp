// Chunk 13 Goal B (Deep Push) — Ruin-and-Recreate LNS + High-Mixing SA for C_7^4 ⊠ Cbar_7
// Targets:
//   - Break |I| = 232 -> >= 233!
//   - Break h_D = 108.988700 -> > 109.0 (and test [19x5, 70x2] = 235, [20x5, 68x2] = 236)!
//
// Key improvements over first pass:
//   1. True Metropolis 1-1 plateau + 1-drop/2-drop SA (proper mixing so fresh starts break 230+!).
//   2. Large Neighborhood Search (LNS) ruin-and-recreate (ruin k in {4,6,8,12,16} vertices
//      from a single fiber or adjacent pair, weighted-greedy refill) starting from:
//        - Chunk 12 record h_D=108.988700 (|I|=231, [48,27,27,27,27,27,48])
//        - Chunk 12 record |I|=232 (h_D=108.765223, [41,30,30,30,30,30,41])
//        - Chunk 12 b=50 record |I|=230 (h_D=108.729860, [50,50,26,26,26,26,26])
//   3. Non-M108 skewed (F_5, F_6) seeds (b in {52, 56, 60, 64, 68, 70}) drawn from
//      DISTINCT SA-generated C_7^4 ISs (NO rigid M108 shifts!).
//   4. High-symmetry Z_7-perturbed fiber seeds: take a Z_7-shift base of C_7^4 x Cbar_7
//      (exact alpha = 231 = 33*7!) and run LNS to break Z_7 symmetry upward to 233+ / h_D > 109!
//
// Compile to temp dir (NO binary left in repo!).
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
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

static constexpr double YSTAR_1970[7] = {0.40624, 0.52657, 0.39321, 0.52657, 0.40624, 0.50000, 0.50000};
static constexpr double YSTAR_2068[7] = {0.40702, 0.52542, 0.39395, 0.52542, 0.40702, 0.50000, 0.50000};
static constexpr double YSTAR_2460[7] = {0.41002, 0.51899, 0.40083, 0.51899, 0.41002, 0.50000, 0.50000};
static constexpr double YSTAR_2748[7] = {0.41120, 0.51903, 0.39838, 0.51903, 0.41120, 0.50000, 0.50000};
static constexpr double YSTAR_3041[7] = {0.41041, 0.51455, 0.40892, 0.51455, 0.41041, 0.50000, 0.50000};
static constexpr double ONE_OVER_R0   = 3.2588407547461085;
static constexpr double F1C_THR       = 112.7853151065;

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
                (a1 + N4_OFF[i][0] + 7) % 7, (b1 + N4_OFF[i][1] + 7) % 7,
                (c1 + N4_OFF[i][2] + 7) % 7, (d1 + N4_OFF[i][3] + 7) % 7));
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
    int sm = 0; for (int w = 0; w < 7; w++) sm += m[w];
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

static int best_adj_ov(const vector<int>& verts, int& out_pair) {
    array<array<uint8_t, N4>, 7> in_f{};
    for (int u : verts) in_f[u % 7][u / 7] = 1;
    int best_s = -1, best_c = 0; out_pair = 0;
    for (int w = 0; w < 7; w++) {
        int w2 = (w + 1) % 7, c = 0, s = 0;
        for (int x = 0; x < N4; x++) {
            if (in_f[w][x] && in_f[w2][x]) c++;
            s += in_f[w][x] + in_f[w2][x];
        }
        if (s > best_s) { best_s = s; best_c = c; out_pair = w; }
    }
    return best_c;
}

static bool verify_is(const vector<int>& verts) {
    array<uint8_t, NV> in_set{};
    for (int u : verts) {
        if (u < 0 || u >= NV || in_set[u]) return false;
        in_set[u] = 1;
    }
    for (int u : verts) for (int i = 0; i < 404; i++) if (in_set[ADJ[u][i]]) return false;
    return true;
}

static vector<int> load_witness_by_tag(const string& path, const string& tag) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    auto p = s.find("\"tag\": \"" + tag + "\"");
    if (p == string::npos) { cerr << "Tag not found: " << tag << endl; exit(1); }
    auto wp = s.find("\"witness\": [", p);
    auto ep = s.find(']', wp);
    string sub = s.substr(wp + 12, ep - (wp + 12));
    vector<int> out; int val = 0; bool in_n = false;
    for (char c : sub) {
        if (c >= '0' && c <= '9') { val = val * 10 + (c - '0'); in_n = true; }
        else if (in_n) { out.push_back(val); val = 0; in_n = false; }
    }
    if (in_n) out.push_back(val);
    return out;
}

// Fast plateau C_7^4 IS generator (returns distinct non-M108 ISs of size 103..105)
static vector<int> gen_c74_is(uint64_t seed, int steps) {
    mt19937_64 rng(seed);
    array<uint8_t, N4> in_set{}, deg{};
    vector<int> verts;
    auto add_v = [&](int u) {
        in_set[u] = 1; verts.push_back(u);
        for (int i = 0; i < 80; i++) deg[ADJ4[u][i]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0;
        for (int i = 0; i < 80; i++) deg[ADJ4[u][i]]--;
        for (size_t i = 0; i < verts.size(); i++) if (verts[i] == u) { verts[i] = verts.back(); verts.pop_back(); break; }
    };
    vector<int> ord(N4); iota(ord.begin(), ord.end(), 0); shuffle(ord.begin(), ord.end(), rng);
    for (int u : ord) if (!deg[u]) add_v(u);
    vector<int> best_v = verts, fl, od;
    for (int st = 0; st < steps; st++) {
        fl.clear(); od.clear();
        for (int u = 0; u < N4; u++) if (!in_set[u]) {
            if (deg[u] == 0) fl.push_back(u);
            else if (deg[u] == 1) od.push_back(u);
        }
        if (!fl.empty()) {
            add_v(fl[rng() % fl.size()]);
            if (verts.size() > best_v.size()) best_v = verts;
            continue;
        }
        if (!od.empty() && (rng() % 10 < 8)) {
            int u = od[rng() % od.size()];
            for (int i = 0; i < 80; i++) {
                int w = ADJ4[u][i];
                if (in_set[w]) { rem_v(w); add_v(u); break; }
            }
        } else {
            int kd = 1 + (int)(rng() % 2);
            for (int d = 0; d < kd && !verts.empty(); d++) rem_v(verts[rng() % verts.size()]);
            fl.clear(); for (int u = 0; u < N4; u++) if (!in_set[u] && !deg[u]) fl.push_back(u);
            shuffle(fl.begin(), fl.end(), rng);
            for (int u : fl) if (!deg[u]) add_v(u);
            if (verts.size() > best_v.size()) best_v = verts;
        }
    }
    return best_v;
}

struct Witness {
    string tag;
    int size = 0;
    double hlb = -1.0;
    array<int, 7> m{};
    int best_adj_ov = 0;
    vector<int> verts;
};

// Pure fast LNS (Ruin-and-Recreate) + Metropolis 1-1 Plateau SA
static Witness run_lns(const string& tag, const vector<int>& init_verts,
                       int obj_mode, // 0: max h_D, 1: max |I|, 2: max b=(m_5+m_6)/2 + h_D, 3: pull [19x5,70x2]
                       int n_iters, int freeze_56_iters, uint64_t seed) {
    mt19937_64 rng(seed);
    array<uint8_t, NV> in_set{}, frozen{};
    array<uint16_t, NV> deg{};
    array<int, 7> m{};
    vector<int> verts;
    auto add_v = [&](int u) {
        in_set[u] = 1; verts.push_back(u); m[u % 7]++;
        for (int i = 0; i < 404; i++) deg[ADJ[u][i]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0; m[u % 7]--;
        for (int i = 0; i < 404; i++) deg[ADJ[u][i]]--;
        for (size_t i = 0; i < verts.size(); i++) if (verts[i] == u) { verts[i] = verts.back(); verts.pop_back(); break; }
    };
    for (int u : init_verts) if (!deg[u]) {
        add_v(u);
        if (freeze_56_iters > 0 && (u % 7 == 5 || u % 7 == 6)) frozen[u] = 1;
    }
    // Greedy fill
    vector<int> fl; fl.reserve(2048);
    for (int u = 0; u < NV; u++) if (!in_set[u] && !deg[u] && !(freeze_56_iters > 0 && (u % 7 == 5 || u % 7 == 6))) fl.push_back(u);
    shuffle(fl.begin(), fl.end(), rng);
    for (int u : fl) if (!deg[u]) add_v(u);

    auto score_fn = [&](const array<int, 7>& mm, int sz) -> double {
        if (obj_mode == 0) return h_lb(mm) + 0.08 * sz;
        if (obj_mode == 1) return sz * 1.0 + 0.002 * h_lb(mm);
        if (obj_mode == 2) {
            int max_pair = 0;
            for (int w = 0; w < 7; w++) max_pair = max(max_pair, mm[w] + mm[(w + 1) % 7]);
            return h_lb(mm) + 0.12 * max_pair + 0.08 * sz;
        }
        // obj_mode == 3: target [19,19,19,19,19,70,70]
        double pen = 0.0;
        for (int w = 0; w < 5; w++) pen += max(0, 19 - mm[w]) * 1.6;
        for (int w = 5; w < 7; w++) pen += max(0, 70 - mm[w]) * 1.2;
        return sz * 1.0 + 0.04 * h_lb(mm) - 0.25 * pen;
    };

    Witness best_h, best_I;
    best_h.tag = tag; best_I.tag = tag;
    auto record = [&]() {
        int sz = (int)verts.size(); double hl = h_lb(m);
        if (hl > best_h.hlb + 1e-9 || (fabs(hl - best_h.hlb) <= 1e-9 && sz > best_h.size)) {
            best_h.size = sz; best_h.hlb = hl; best_h.m = m; best_h.verts = verts;
        }
        if (sz > best_I.size || (sz == best_I.size && hl > best_I.hlb + 1e-9)) {
            best_I.size = sz; best_I.hlb = hl; best_I.m = m; best_I.verts = verts;
        }
    };
    record();

    double cur_sc = score_fn(m, (int)verts.size());
    vector<int> dropped, added, pool;
    dropped.reserve(32); added.reserve(64); pool.reserve(4096);
    array<uint8_t, NV> seen{};
    vector<int> touched; touched.reserve(4096);

    for (int it = 0; it < n_iters; it++) {
        if (freeze_56_iters > 0 && it == freeze_56_iters) frozen.fill(0);
        bool is_fr = (freeze_56_iters > 0 && it < freeze_56_iters);
        int cyc = it % 25000;
        double frac = double(cyc) / 25000.0;
        double T = (obj_mode == 1) ? (0.35 + 1.25 * (1.0 - frac)) : (0.15 + 0.85 * (1.0 - frac));

        // Choose ruin size & strategy
        int r = (int)(rng() % 100);
        int kruin = (r < 55) ? (1 + (int)(rng() % 3))
                  : (r < 85) ? (4 + (int)(rng() % 5))
                  : (9 + (int)(rng() % 8));
        bool fiber_focus = (r >= 60 && r < 85);
        int target_w = (int)(rng() % 7);

        dropped.clear();
        for (int d = 0; d < kruin && !verts.empty(); d++) {
            int chosen = -1;
            for (int tr = 0; tr < 30; tr++) {
                int v = verts[rng() % verts.size()];
                if (frozen[v]) continue;
                if (fiber_focus && (v % 7 != target_w) && tr < 18) continue;
                if (obj_mode == 3 && (v % 7 == 5 || v % 7 == 6) && m[v % 7] <= 70 && tr < 15) continue;
                chosen = v; break;
            }
            if (chosen < 0) break;
            rem_v(chosen);
            dropped.push_back(chosen);
        }
        if (dropped.empty()) continue;

        // Collect all freed neighbors of dropped vertices (exact!)
        pool.clear(); touched.clear();
        for (int v : dropped) {
            // Also consider v itself (Wait: keep v as fallback? Allow if no better!)
            for (int i = 0; i < 404; i++) {
                int u = ADJ[v][i];
                if (!in_set[u] && deg[u] == 0 && !seen[u]) {
                    if (is_fr && (u % 7 == 5 || u % 7 == 6)) continue;
                    seen[u] = 1; pool.push_back(u); touched.push_back(u);
                }
            }
            if (!in_set[v] && deg[v] == 0 && !seen[v] && !(is_fr && (v % 7 == 5 || v % 7 == 6))) {
                seen[v] = 1; pool.push_back(v); touched.push_back(v);
            }
        }
        for (int u : touched) seen[u] = 0;

        // Recreate: random permutation + mild bias toward high score (breaks plateaus!)
        shuffle(pool.begin(), pool.end(), rng);
        added.clear();
        while (!pool.empty()) {
            // Pick best of up to 4 random free vertices (if obj_mode != 1, or small kruin)
            int bi = -1; double bs = -1e18;
            int lim = min((int)pool.size(), (obj_mode == 1) ? 2 : 5);
            for (int i = 0; i < lim; i++) {
                int u = pool[i];
                if (in_set[u] || deg[u] != 0) continue;
                array<int, 7> mm = m; mm[u % 7]++;
                double s = score_fn(mm, (int)verts.size() + 1) + 0.01 * uniform_real_distribution<double>(0.0, 1.0)(rng);
                if (s > bs) { bs = s; bi = i; }
            }
            if (bi < 0) {
                // Compact
                int w = 0;
                for (int u : pool) if (!in_set[u] && deg[u] == 0) pool[w++] = u;
                pool.resize(w);
                continue;
            }
            int u = pool[bi];
            add_v(u); added.push_back(u);
            pool[bi] = pool.back(); pool.pop_back();
        }
        // Full scan every 500 iters to pick up any stray free vertex
        if (it % 500 == 0) {
            for (int u = 0; u < NV; u++) if (!in_set[u] && deg[u] == 0 && !(is_fr && (u % 7 == 5 || u % 7 == 6))) {
                add_v(u); added.push_back(u);
            }
        }

        double ns = score_fn(m, (int)verts.size());
        double delta = ns - cur_sc;
        if (delta >= -1e-9 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(delta / T)) {
            cur_sc = ns;
            record();
        } else {
            for (int u : added) rem_v(u);
            for (int v : dropped) add_v(v);
        }
    }
    int bp = 0;
    best_h.best_adj_ov = best_adj_ov(best_h.verts, bp);
    best_I.best_adj_ov = best_adj_ov(best_I.verts, bp);
    return (obj_mode == 1) ? best_I : best_h;
}

int main(int argc, char** argv) {
    string root = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration";
    string climb_path = root + "/2026-12-21_dual-frontier-axioms-agy/chunk12/beta_f1c_dyn_unc5/k5_cb7_climb_230_results.json";
    string out_path = root + "/2026-12-21_dual-frontier-axioms-agy/chunk13/beta_asym_chain/goal_b_lns_results.json";
    if (argc > 1) out_path = argv[1];

    auto t0 = chrono::steady_clock::now();
    init_graphs();
    auto seed_h = load_witness_by_tag(climb_path, "climb_w1_hlb_h");
    auto seed_I = load_witness_by_tag(climb_path, "climb_w1_hlb_I");
    auto seed_50 = load_witness_by_tag(climb_path, "fresh_pure_hlb_h");

    // Generate 4 genuinely distinct non-M108 C_7^4 ISs (size 103..105)
    vector<vector<int>> sa_is(4);
    {
        vector<thread> ths;
        for (int t = 0; t < 4; t++) ths.emplace_back([&, t]() { sa_is[t] = gen_c74_is(0xF00D00ULL + t * 919, 180000); });
        for (auto& th : ths) th.join();
        cerr << "Distinct non-M108 C_7^4 IS sizes:";
        for (auto& v : sa_is) cerr << " " << v.size();
        cerr << endl;
    }

    auto make_skew_seed = [&](const vector<int>& A, const vector<int>& B, int b, uint64_t seed) {
        mt19937_64 rng(seed);
        vector<int> a = A, bv = B;
        shuffle(a.begin(), a.end(), rng);
        shuffle(bv.begin(), bv.end(), rng);
        vector<int> init;
        for (int i = 0; i < min(b, (int)a.size()); i++) init.push_back(a[i] * 7 + 5);
        for (int i = 0; i < min(b, (int)bv.size()); i++) init.push_back(bv[i] * 7 + 6);
        return init;
    };

    struct Job { string tag; vector<int> init; int mode; int iters; int freeze; uint64_t seed; };
    vector<Job> jobs = {
        {"lns_from_232_I_1", seed_I, 1, 200000, 0, 0x1001},
        {"lns_from_232_I_2", seed_I, 1, 200000, 0, 0x1002},
        {"lns_from_232_I_3", seed_I, 1, 200000, 0, 0x1003},
        {"lns_from_232_hd",  seed_I, 0, 200000, 0, 0x1004},
        {"lns_from_h108_hd_1", seed_h, 0, 200000, 0, 0x2001},
        {"lns_from_h108_hd_2", seed_h, 0, 200000, 0, 0x2002},
        {"lns_from_h108_b",    seed_h, 2, 200000, 0, 0x2003},
        {"lns_from_h108_I",    seed_h, 1, 200000, 0, 0x2004},
        {"lns_from_b50_hd",    seed_50, 0, 200000, 0, 0x3001},
        {"lns_from_b50_b",     seed_50, 2, 200000, 0, 0x3002},
        {"lns_nonm108_b70_1",  make_skew_seed(sa_is[0], sa_is[1], 70, 0x41), 3, 200000, 50000, 0x4001},
        {"lns_nonm108_b70_2",  make_skew_seed(sa_is[2], sa_is[3], 70, 0x42), 3, 200000, 50000, 0x4002},
        {"lns_nonm108_b68_1",  make_skew_seed(sa_is[0], sa_is[2], 68, 0x43), 3, 200000, 50000, 0x4003},
        {"lns_nonm108_b60_hd", make_skew_seed(sa_is[1], sa_is[3], 60, 0x44), 0, 200000, 50000, 0x4004},
        {"lns_nonm108_b54_hd", make_skew_seed(sa_is[0], sa_is[3], 54, 0x45), 0, 200000, 50000, 0x4005},
        {"lns_nonm108_b52_I",  make_skew_seed(sa_is[1], sa_is[2], 52, 0x46), 1, 200000, 50000, 0x4006},
    };

    vector<Witness> results(jobs.size());
    atomic<size_t> next_job{0};
    mutex log_mtx;
    vector<thread> workers;
    for (int t = 0; t < 8; t++) {
        workers.emplace_back([&]() {
            while (true) {
                size_t idx = next_job.fetch_add(1);
                if (idx >= jobs.size()) break;
                const auto& j = jobs[idx];
                auto w = run_lns(j.tag, j.init, j.mode, j.iters, j.freeze, j.seed);
                if (!verify_is(w.verts)) { cerr << "INVALID IS in " << j.tag << endl; exit(2); }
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
    int max_sz = 0; double max_hlb = -1.0; bool hit_f1c = false;
    for (const auto& w : results) {
        max_sz = max(max_sz, w.size);
        max_hlb = max(max_hlb, w.hlb);
        if (w.hlb > F1C_THR) hit_f1c = true;
    }

    ofstream out(out_path);
    out << fixed << setprecision(8);
    out << "{\n  \"elapsed_sec\": " << elapsed
        << ",\n  \"global_max_size\": " << max_sz
        << ",\n  \"global_max_hlb\": " << max_hlb
        << ",\n  \"hit_f1c\": " << (hit_f1c ? "true" : "false")
        << ",\n  \"runs\": [\n";
    for (size_t i = 0; i < results.size(); i++) {
        const auto& w = results[i];
        vector<int> vs = w.verts; sort(vs.begin(), vs.end());
        out << "    {\"tag\": \"" << w.tag << "\", \"size\": " << w.size
            << ", \"h_lb\": " << w.hlb << ", \"best_adj_ov\": " << w.best_adj_ov
            << ", \"m\": [";
        for (int k = 0; k < 7; k++) out << w.m[k] << (k < 6 ? "," : "");
        out << "], \"witness\": [";
        for (size_t k = 0; k < vs.size(); k++) out << vs[k] << (k + 1 < vs.size() ? "," : "");
        out << "]}" << (i + 1 < results.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    cerr << "LNS finished in " << fixed << setprecision(2) << elapsed
         << " s | max |I|=" << max_sz << " | max h_lb=" << setprecision(6) << max_hlb << endl;
    return 0;
}
