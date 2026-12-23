// Chunk 14 Goal A (v3) — Deep Adaptive-Penalty k-BLS on C_7^3 ⊠ H_1 (3,087 verts)
// Specifically engineered to break E=1 at K=68 (which v1 hit 3/3 times!) and test skewed corners
// m = (33-3t, 33-3t, t, t, t, t, t, t, t) for t = 1..6 (N = 67..72; N=71 breaks F1c!).
// Key upgrade over v1:
//   1. Adaptive vertex/pair tabu + penalty bumping on stuck E=1 pairs (forces basin escape!)
//   2. Scans ALL conflicted u in S AND ALL min-conf v outside S, plus (1,1) zero-dE drift
//   3. Exact 68->67 extraction whenever E=1, saving diverse m-profiles + E=1 witnesses
//   4. Also runs targeted skewed k-BLS for t=1 (67), t=2 (68), t=3 (69), t=4 (70), t=5 (71),
//      plus unconstrained K=68 across 4 independent threads with distinct escape strengths!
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

struct Hit { int sz; int edges; string tag; vector<int> verts; };
static mutex g_mtx;
static atomic<int> g_best_is{0};
static vector<Hit> g_hits;
static vector<array<int, 9>> g_seen_m;

static void record_is(const string& tag, const vector<int>& v) {
    if (!verify_is(v)) { cerr << "INVALID IS " << tag << "\n"; exit(2); }
    int sz = (int)v.size();
    lock_guard<mutex> lk(g_mtx);
    if (sz > g_best_is.load()) {
        g_best_is.store(sz);
        auto m = fiber_counts(v);
        cout << "[NEW BEST IS] " << tag << " |I|=" << sz << " m=[";
        for (int i = 0; i < 9; i++) cout << m[i] << (i < 8 ? "," : "");
        cout << "]" << endl;
    }
    if (sz >= 68) {
        vector<int> sv = v; sort(sv.begin(), sv.end());
        for (const auto& h : g_hits) if (h.sz == sz && h.edges == 0 && h.verts == sv) return;
        if (g_hits.size() < 200) g_hits.push_back({sz, 0, tag, sv});
    } else if (sz == 67) {
        auto m = fiber_counts(v);
        auto ms = m; sort(ms.begin(), ms.end());
        bool seen = false;
        for (const auto& sm : g_seen_m) if (sm == ms) { seen = true; break; }
        if (!seen && g_seen_m.size() < 30) {
            g_seen_m.push_back(ms);
            vector<int> sv = v; sort(sv.begin(), sv.end());
            g_hits.push_back({sz, 0, tag, sv});
        }
    }
}

static void record_e1_68(const string& tag, const vector<int>& S, int e) {
    if (e != 1 || S.size() != 68) return;
    lock_guard<mutex> lk(g_mtx);
    int n_e1 = 0;
    for (const auto& h : g_hits) if (h.sz == 68 && h.edges == 1) n_e1++;
    if (n_e1 < 12) {
        vector<int> sv = S; sort(sv.begin(), sv.end());
        for (const auto& h : g_hits) if (h.sz == 68 && h.edges == 1 && h.verts == sv) return;
        g_hits.push_back({68, 1, tag, sv});
    }
}

static void run_adaptive_kbls(const string& tag, int K, uint64_t seed, double seconds,
                              const vector<int>* warm = nullptr,
                              const array<int, 9>* target_m = nullptr,
                              int base_jump = 6, int stag_limit = 140) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();

    uint8_t in_S[NV]{};
    int conf[NV]{};
    int tabu[NV]{};
    int pen[NV]{}; // adaptive vertex penalty for escaping stuck E=1 basins!
    vector<int> S; S.reserve(K);
    int E = 0;

    auto add_s = [&](int u) { in_S[u] = 1; S.push_back(u); E += conf[u]; for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]++; };
    auto rem_v = [&](int u) { in_S[u] = 0; for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]--; E -= conf[u]; };

    if (target_m) {
        for (int h = 0; h < 9; h++) {
            int need = (*target_m)[h];
            while (need > 0) {
                int v = h + 9 * (int)(rng() % 343);
                if (!in_S[v]) { add_s(v); need--; }
            }
        }
    } else {
        if (warm) for (int u : *warm) if ((int)S.size() < K && !in_S[u]) add_s(u);
        while ((int)S.size() < K) {
            int bv = -1, bc = 1000;
            for (int t = 0; t < 24; t++) {
                int cv = (int)(rng() % NV); if (in_S[cv]) continue;
                if (conf[cv] < bc) { bc = conf[cv]; bv = cv; }
            }
            if (bv >= 0) add_s(bv);
        }
    }

    int best_E = E;
    long long step = 0, no_imp = 0, e1_hits = 0, last_e1_step = -100000;
    vector<int> hot_idx, low_v;
    hot_idx.reserve(K);
    low_v.reserve(128);

    while (true) {
        step++;
        if ((step & 511) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        }
        if (E == 0) {
            record_is(tag, S);
            if (K == 68) {
                // Keep searching? Actually return immediately on K>=68 breakthrough!
                return;
            }
            return;
        }
        if (K == 68 && E == 1 && step - last_e1_step > 300) {
            e1_hits++;
            last_e1_step = step;
            // Extract valid 67-IS
            vector<int> s67; s67.reserve(67);
            bool skipped = false;
            for (int u : S) {
                if (!skipped && conf[u] == 1) { skipped = true; continue; }
                s67.push_back(u);
            }
            if (s67.size() == 67 && verify_is(s67)) record_is(tag + "_e1drop", s67);
            if (e1_hits == 1) record_e1_68(tag, S, 1);
            // Bump penalty on the stuck edge endpoints!
            for (int u : S) if (conf[u] > 0) pen[u]++;
        }

        // Collect all conflicted vertices in S
        hot_idx.clear();
        for (int i = 0; i < K; i++) if (conf[S[i]] > 0) hot_idx.push_back(i);
        if (hot_idx.empty()) hot_idx.push_back((int)(rng() % K));

        int best_u_idx = -1, best_v = -1;
        double best_sc = 1e30;
        int ties = 0;
        bool use_pen = (no_imp > 30);

        if (target_m) {
            // Same-fiber swaps preserve exact target_m profile!
            for (int ui : hot_idx) {
                int u = S[ui];
                int h = u % 9;
                for (int v = h; v < NV; v += 9) {
                    if (in_S[v]) continue;
                    int adj = (BIT[u][v >> 6] & (1ULL << (v & 63))) ? 1 : 0;
                    int dE = conf[v] - conf[u] - adj;
                    if (tabu[v] > step && E + dE >= best_E) continue;
                    double sc = dE + (use_pen ? 0.08 * (pen[v] - pen[u]) : 0.0);
                    if (sc < best_sc - 1e-9) { best_sc = sc; best_u_idx = ui; best_v = v; ties = 1; }
                    else if (fabs(sc - best_sc) < 1e-9) { ties++; if ((int)(rng() % ties) == 0) { best_u_idx = ui; best_v = v; } }
                }
            }
        } else {
            // Find min-conf vertices outside S (all with conf <= min_c_out + 0)
            int min_c = 1000;
            low_v.clear();
            for (int v = 0; v < NV; v++) {
                if (in_S[v]) continue;
                int cv = conf[v];
                if (cv < min_c) { min_c = cv; low_v.clear(); low_v.push_back(v); }
                else if (cv == min_c && low_v.size() < 128) low_v.push_back(v);
            }
            for (int ui : hot_idx) {
                int u = S[ui];
                for (int v : low_v) {
                    int adj = (BIT[u][v >> 6] & (1ULL << (v & 63))) ? 1 : 0;
                    int dE = conf[v] - conf[u] - adj;
                    if (tabu[v] > step && E + dE >= best_E) continue;
                    double sc = dE + (use_pen ? 0.08 * (pen[v] - pen[u]) : 0.0);
                    if (sc < best_sc - 1e-9) { best_sc = sc; best_u_idx = ui; best_v = v; ties = 1; }
                    else if (fabs(sc - best_sc) < 1e-9) { ties++; if ((int)(rng() % ties) == 0) { best_u_idx = ui; best_v = v; } }
                }
            }
            // Also try random (1,1) zero-conflict swap when E==1 and stuck: pick random u with conf==0, swap with conf==1?
            if (best_u_idx < 0) {
                best_u_idx = hot_idx[rng() % hot_idx.size()];
                best_v = low_v.empty() ? (int)(rng() % NV) : low_v[rng() % low_v.size()];
                while (in_S[best_v]) best_v = (int)(rng() % NV);
            }
        }
        if (best_u_idx < 0) continue;

        int u_old = S[best_u_idx];
        rem_v(u_old);
        S[best_u_idx] = best_v;
        in_S[best_v] = 1;
        E += conf[best_v];
        for (int i = 0; i < MAXD; i++) conf[ADJ[best_v][i]]++;

        tabu[u_old] = (int)step + 6 + (int)(rng() % 14) + 2 * E;

        if (E < best_E) {
            best_E = E;
            no_imp = 0;
        } else {
            no_imp++;
            if (no_imp >= stag_limit) {
                no_imp = 0;
                for (int u : S) if (conf[u] > 0) pen[u]++;
                if ((step & 4095) == 0) for (int v = 0; v < NV; v++) if (pen[v] > 0) pen[v]--;
                int L = base_jump + (int)(rng() % max(3, base_jump));
                if (u01(rng) < 0.20) L = min(K / 3, base_jump * 3); // occasional deep jump!
                for (int j = 0; j < L; j++) {
                    int ui = (int)(rng() % K);
                    int uo = S[ui];
                    int vn;
                    if (target_m) {
                        int h = uo % 9;
                        do { vn = h + 9 * (int)(rng() % 343); } while (in_S[vn]);
                    } else {
                        do { vn = (int)(rng() % NV); } while (in_S[vn]);
                    }
                    rem_v(uo);
                    S[ui] = vn;
                    in_S[vn] = 1;
                    E += conf[vn];
                    for (int i = 0; i < MAXD; i++) conf[ADJ[vn][i]]++;
                }
            }
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[v3-BLS] " << tag << " K=" << K << " best_E=" << best_E << " e1_hits=" << e1_hits << " steps=" << step << endl;
}

int main(int argc, char** argv) {
    double budget = (argc >= 2) ? stod(argv[1]) : 50.0;
    string out_path = (argc >= 3) ? argv[2] : "hunt_c73_h1_bls_v3_out.json";
    auto t0 = chrono::steady_clock::now();
    init_graph();

    vector<int> w67_a = {37,85,86,101,198,206,371,372,441,442,666,674,689,690,800,841,842,855,974,975,995,996,1024,1025,1153,1154,1201,1202,1335,1336,1566,1574,1617,1618,1734,1735,1751,1752,1881,1882,1909,1910,1932,1933,2040,2041,2080,2081,2221,2229,2237,2245,2396,2397,2503,2567,2631,2717,2763,2818,2863,2864,2882,2973,2974,2990,2991};
    array<int, 9> m67_skew = {30,30,1,1,1,1,1,1,1};
    array<int, 9> m68_skew = {27,27,2,2,2,2,2,2,2};
    array<int, 9> m69_skew = {24,24,3,3,3,3,3,3,3};
    array<int, 9> m70_skew = {21,21,4,4,4,4,4,4,4};
    array<int, 9> m71_skew = {18,18,5,5,5,5,5,5,5};

    vector<thread> threads;
    // 4 threads pounding unconstrained K=68 with adaptive edge-penalty BLS!
    threads.emplace_back([&]() { run_adaptive_kbls("bls68_p1", 68, 1001, budget, nullptr, nullptr, 5, 110); });
    threads.emplace_back([&]() { run_adaptive_kbls("bls68_p2", 68, 2002, budget, &w67_a, nullptr, 8, 160); });
    threads.emplace_back([&]() { run_adaptive_kbls("bls68_p3", 68, 3003, budget, nullptr, nullptr, 12, 220); });
    threads.emplace_back([&]() { run_adaptive_kbls("bls68_p4", 68, 4004, budget, nullptr, nullptr, 4, 80); });
    // 4 threads testing EVERY skewed extreme corner m = (33-3t, 33-3t, t^7) for t=1..5!
    threads.emplace_back([&]() { run_adaptive_kbls("skew_t1_67", 67, 5001, budget, nullptr, &m67_skew, 4, 100); });
    threads.emplace_back([&]() { run_adaptive_kbls("skew_t2_68", 68, 6001, budget, nullptr, &m68_skew, 5, 120); });
    threads.emplace_back([&]() { run_adaptive_kbls("skew_t3_69", 69, 7001, budget, nullptr, &m69_skew, 6, 130); });
    threads.emplace_back([&]() {
        run_adaptive_kbls("skew_t4_70", 70, 8001, budget * 0.5, nullptr, &m70_skew, 6, 140);
        run_adaptive_kbls("skew_t5_71", 71, 8002, budget * 0.5, nullptr, &m71_skew, 6, 140);
    });

    for (auto& th : threads) th.join();
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

    ofstream ofs(out_path);
    ofs << "{\n";
    ofs << "  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n";
    ofs << "  \"best_is_size\": " << g_best_is.load() << ",\n";
    ofs << "  \"n_hits\": " << g_hits.size() << ",\n";
    ofs << "  \"hits\": [\n";
    for (size_t i = 0; i < g_hits.size(); i++) {
        const auto& h = g_hits[i];
        auto m = fiber_counts(h.verts);
        ofs << "    {\"tag\": \"" << h.tag << "\", \"size\": " << h.sz << ", \"edges\": " << h.edges << ", \"m\": [";
        for (int k = 0; k < 9; k++) ofs << m[k] << (k < 8 ? "," : "");
        ofs << "], \"verts\": [";
        for (size_t k = 0; k < h.verts.size(); k++) ofs << h.verts[k] << (k + 1 < h.verts.size() ? "," : "");
        ofs << "]}" << (i + 1 < g_hits.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    cout << "DONE v3 in " << fixed << setprecision(2) << el << "s | best_is=" << g_best_is.load()
         << " | hits=" << g_hits.size() << " | distinct_m67=" << g_seen_m.size() << endl;
    return 0;
}
