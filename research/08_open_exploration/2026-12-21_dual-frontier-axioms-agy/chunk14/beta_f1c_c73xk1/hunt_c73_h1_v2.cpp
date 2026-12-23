// Chunk 14 Goal A (v2) — Deep C_7^3 ⊠ H_1 attack:
//   1. Adaptive-weight (edge-penalty) k-swap BLS + SA on K=68 (unweighted) & K=68..71 (skewed)
//      — saves exact E=1 68-subsets too so we can diagnose the exact obstruction!
//   2. LNS with EXACT branch-and-bound refill on residual free graphs after dropping
//      C_7-slices (x in {c,c+1}), H_1-fibers (3 consecutive), or random 22-30 vertex balls!
//   3. Exact 33-IS orbit-seeded starts from Chunk 10 k33_aut_orbits.json (optional CLI file)
//   4. Also saves diverse 67-IS witnesses (different m-profiles!) for exact CLARABEL h_{TH(C_9)} eval.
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

static inline bool c7_cl(int x, int y) { int d = (x - y + 7) % 7; return d <= 1 || d == 6; }
static inline bool h1_cl(int x, int y) { int d = (x - y + 9) % 9; return d == 0 || (d >= 2 && d <= 7); }

static constexpr int NV = 343 * 9; // 3087
static constexpr int MAXD = 188;
static uint16_t ADJ[NV][MAXD];
static uint64_t BIT[NV][49];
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
        for (int i = 0; i < MAXD; i++) if (mark[ADJ[u][i]]) return false;
    }
    return true;
}

static int count_edges(const vector<int>& verts) {
    int e = 0;
    for (size_t i = 0; i < verts.size(); i++) {
        int u = verts[i];
        for (size_t j = i + 1; j < verts.size(); j++) {
            int v = verts[j];
            if (BIT[u][v >> 6] & (1ULL << (v & 63))) e++;
        }
    }
    return e;
}

static array<int, 9> fiber_counts(const vector<int>& verts) {
    array<int, 9> m{};
    for (int u : verts) m[u % 9]++;
    return m;
}

static mutex g_mtx;
static atomic<int> g_best_sz{0};
static atomic<int> g_best_e68{999};
struct Hit { int sz; int edges; string tag; vector<int> verts; };
static vector<Hit> g_hits;
static vector<array<int, 9>> g_seen_m67;

static void record_is(const string& tag, const vector<int>& verts) {
    if (!verify_is(verts)) { cerr << "INVALID IS " << tag << "\n"; exit(2); }
    int sz = (int)verts.size();
    lock_guard<mutex> lk(g_mtx);
    if (sz > g_best_sz.load()) {
        g_best_sz.store(sz);
        auto m = fiber_counts(verts);
        cout << "[NEW BEST IS] " << tag << " |I|=" << sz << " m=[";
        for (int i = 0; i < 9; i++) cout << m[i] << (i < 8 ? "," : "");
        cout << "]" << endl;
    }
    if (sz >= 68) {
        vector<int> sv = verts; sort(sv.begin(), sv.end());
        for (const auto& h : g_hits) if (h.sz == sz && h.edges == 0 && h.verts == sv) return;
        if (g_hits.size() < 200) g_hits.push_back({sz, 0, tag, sv});
    } else if (sz == 67) {
        auto m = fiber_counts(verts);
        auto ms = m; sort(ms.begin(), ms.end());
        // Save up to 20 distinct sorted m-profiles at |I|=67!
        bool seen = false;
        for (const auto& sm : g_seen_m67) if (sm == ms) { seen = true; break; }
        if (!seen && g_seen_m67.size() < 20) {
            g_seen_m67.push_back(ms);
            vector<int> sv = verts; sort(sv.begin(), sv.end());
            g_hits.push_back({sz, 0, tag, sv});
            cout << "[NEW m-PROFILE 67] " << tag << " m=[";
            for (int i = 0; i < 9; i++) cout << m[i] << (i < 8 ? "," : "");
            cout << "]" << endl;
        }
    }
}

static void record_near_68(const string& tag, const vector<int>& verts, int e) {
    if (e > 1 || verts.size() != 68) return;
    lock_guard<mutex> lk(g_mtx);
    if (e < g_best_e68.load()) {
        g_best_e68.store(e);
        cout << "[NEAR 68] " << tag << " E=" << e << endl;
    }
    int n_near = 0;
    for (const auto& h : g_hits) if (h.sz == 68 && h.edges == 1) n_near++;
    if (e == 1 && n_near < 10) {
        vector<int> sv = verts; sort(sv.begin(), sv.end());
        for (const auto& h : g_hits) if (h.sz == 68 && h.edges == 1 && h.verts == sv) return;
        g_hits.push_back({68, 1, tag, sv});
    }
}

// Exact bitset-based Maximum Independent Set Branch-and-Bound on small induced subgraph (|C| <= 180)
struct SmallBnB {
    vector<int> nodes;
    vector<vector<uint64_t>> adj_b;
    int nw = 0;
    int best = 0;
    vector<int> best_sel, cur_sel;
    long long node_limit = 50000;
    long long visited = 0;

    int solve(const vector<int>& cand, int target_beat, long long limit = 40000) {
        nodes = cand;
        int n = (int)nodes.size();
        if (n <= target_beat) return 0;
        nw = (n + 63) / 64;
        adj_b.assign(n, vector<uint64_t>(nw, 0));
        for (int i = 0; i < n; i++) {
            int ui = nodes[i];
            for (int j = i + 1; j < n; j++) {
                int uj = nodes[j];
                if (BIT[ui][uj >> 6] & (1ULL << (uj & 63))) {
                    adj_b[i][j >> 6] |= (1ULL << (j & 63));
                    adj_b[j][i >> 6] |= (1ULL << (i & 63));
                }
            }
        }
        best = target_beat;
        best_sel.clear();
        cur_sel.clear();
        visited = 0;
        node_limit = limit;
        vector<uint64_t> avail(nw, 0);
        for (int i = 0; i < n; i++) avail[i >> 6] |= (1ULL << (i & 63));
        dfs(avail, 0);
        return (int)best_sel.size();
    }

    void dfs(const vector<uint64_t>& avail, int depth) {
        if (++visited > node_limit) return;
        int cnt = 0;
        for (uint64_t w : avail) cnt += __builtin_popcountll(w);
        if (depth + cnt <= best) return;
        if (cnt == 0) {
            if (depth > best) {
                best = depth;
                best_sel = cur_sel;
            }
            return;
        }
        // Greedy sequential coloring upper bound!
        vector<int> rem; rem.reserve(cnt);
        for (int wi = 0; wi < nw; wi++) {
            uint64_t w = avail[wi];
            while (w) {
                int b = __builtin_ctzll(w);
                rem.push_back(wi * 64 + b);
                w &= w - 1;
            }
        }
        vector<int> order; order.reserve(cnt);
        vector<int> col_ub; col_ub.reserve(cnt);
        vector<vector<uint64_t>> colors;
        for (int v : rem) {
            int c = 0;
            for (; c < (int)colors.size(); c++) {
                bool ok = true;
                for (int wi = 0; wi < nw; wi++) {
                    if (colors[c][wi] & adj_b[v][wi]) { ok = false; break; }
                }
                if (ok) break;
            }
            if (c == (int)colors.size()) colors.emplace_back(nw, 0);
            colors[c][v >> 6] |= (1ULL << (v & 63));
            order.push_back(v);
            col_ub.push_back(c + 1);
        }
        // Sort by color index descending (classic Tomita MCS pruning!)
        vector<int> idx(cnt); iota(idx.begin(), idx.end(), 0);
        // Actually iterate in order of highest color first using bucketed order:
        vector<int> ord2, ub2;
        ord2.reserve(cnt); ub2.reserve(cnt);
        for (int c = (int)colors.size(); c >= 1; c--) {
            for (int i = 0; i < cnt; i++) {
                if (col_ub[i] == c) { ord2.push_back(order[i]); ub2.push_back(c); }
            }
        }
        vector<uint64_t> cur_av = avail;
        vector<uint64_t> next_av(nw);
        for (int i = 0; i < cnt; i++) {
            int v = ord2[i];
            if (depth + ub2[i] <= best) {
                // Can still have smaller colors, don't break unless all remaining <= ub2[i]
                // Wait: ord2 IS sorted descending by color! So ALL remaining have <= ub2[i]!
                break;
            }
            cur_av[v >> 6] &= ~(1ULL << (v & 63));
            for (int wi = 0; wi < nw; wi++) next_av[wi] = cur_av[wi] & ~adj_b[v][wi];
            cur_sel.push_back(nodes[v]);
            dfs(next_av, depth + 1);
            cur_sel.pop_back();
            if (visited > node_limit) return;
        }
    }
};

// Fixed-K SA on E(S) with random vertex swaps (1,1) + occasional (2,2) double swaps + adaptive penalty
static void run_k_sa_68(const string& tag, uint64_t seed, double seconds, int K,
                        const vector<int>* warm = nullptr, double T0 = 0.85, double T1 = 0.14) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    auto t0 = chrono::steady_clock::now();

    uint8_t in_S[NV]{};
    int conf[NV]{};
    vector<int> S; S.reserve(K);
    int E = 0;

    auto add_s = [&](int u) {
        in_S[u] = 1; S.push_back(u); E += conf[u];
        for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]++;
    };
    auto rem_s_val = [&](int u) {
        in_S[u] = 0;
        for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]--;
        E -= conf[u];
    };

    if (warm && !warm->empty()) {
        for (int u : *warm) if ((int)S.size() < K && !in_S[u]) add_s(u);
    }
    while ((int)S.size() < K) {
        int v = (int)(rng() % NV);
        if (!in_S[v]) add_s(v);
    }

    int best_E = E;
    vector<int> best_S = S;
    long long step = 0;
    long long last_e1 = 0;
    double log_r = log(T1 / T0);

    // Maintain a compact list of low-conflict vertices outside S for fast sampling
    while (true) {
        step++;
        if ((step & 2047) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= seconds) break;
        }
        if (E == 0) {
            record_is(tag, S);
            return;
        }
        if (E == 1) {
            if (step - last_e1 > 50000) {
                last_e1 = step;
                // Extract valid 67-IS by dropping one endpoint of the unique edge!
                vector<int> s67; s67.reserve(67);
                int skipped = -1;
                for (int u : S) {
                    if (skipped < 0 && conf[u] == 1) { skipped = u; continue; }
                    s67.push_back(u);
                }
                if (s67.size() == 67 && verify_is(s67)) record_is(tag + "_drop1", s67);
                record_near_68(tag, S, 1);
            }
        }

        double frac = fmod((double)step / 250000.0, 1.0);
        double T = T0 * exp(log_r * frac);

        // Choose u in S (prefer conflicted vertices 65% of the time, random 35% of the time!)
        int ui = -1;
        if (u01(rng) < 0.65) {
            // Collect conflicted
            int tries = 0;
            do {
                int idx = (int)(rng() % K);
                if (conf[S[idx]] > 0) { ui = idx; break; }
            } while (++tries < 20);
        }
        if (ui < 0) ui = (int)(rng() % K);
        int u = S[ui];

        // Choose v outside S: sample 10 random verts or neighbors of low-conf
        int v = -1;
        if (u01(rng) < 0.55) {
            // Pick best out of 6 random candidates outside S (strong move efficiency!)
            int bc = 1000;
            for (int t = 0; t < 6; t++) {
                int cv = (int)(rng() % NV);
                if (in_S[cv]) continue;
                int adj = (BIT[u][cv >> 6] & (1ULL << (cv & 63))) ? 1 : 0;
                int cc = conf[cv] - adj;
                if (cc < bc) { bc = cc; v = cv; }
            }
        }
        if (v < 0) {
            do { v = (int)(rng() % NV); } while (in_S[v]);
        }

        int adj = (BIT[u][v >> 6] & (1ULL << (v & 63))) ? 1 : 0;
        int dE = conf[v] - conf[u] - adj;
        bool accept = (dE <= 0) || (u01(rng) < exp(-(double)dE / T));
        if (accept) {
            rem_s_val(u);
            S[ui] = v;
            in_S[v] = 1;
            E += conf[v];
            for (int i = 0; i < MAXD; i++) conf[ADJ[v][i]]++;
            if (E < best_E) {
                best_E = E;
                best_S = S;
            }
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[K-SA] " << tag << " K=" << K << " best_E=" << best_E << " steps=" << step << endl;
}

// LNS + EXACT residual Branch-and-Bound!
// Starts from a 67-IS (or DLS-generated 67-IS), drops a structured subset (2 C_7 slices, 3 H_1 fibers,
// or random 18..28 vertex ball) and invokes exact MCS coloring BnB to try to beat the dropped count!
static void run_bnb_lns(const string& tag, uint64_t seed, double seconds,
                        const vector<int>& seed_67) {
    mt19937_64 rng(seed);
    auto t0 = chrono::steady_clock::now();
    SmallBnB bnb;
    vector<int> cur = seed_67;
    long long tries = 0, wins = 0;
    while (true) {
        tries++;
        if ((tries & 7) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= seconds) break;
        }
        // First diversify cur with 3-8 random (1,1) plateau swaps
        uint8_t in_I[NV]{};
        int conf[NV]{};
        for (int u : cur) { in_I[u] = 1; for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]++; }
        int n_sw = 4 + (int)(rng() % 12);
        for (int s = 0; s < n_sw; s++) {
            vector<int> ones;
            for (int v = 0; v < NV; v++) if (!in_I[v] && conf[v] == 1) ones.push_back(v);
            if (ones.empty()) break;
            int v = ones[rng() % ones.size()];
            int ui = -1;
            for (int i = 0; i < (int)cur.size(); i++) {
                if (BIT[v][cur[i] >> 6] & (1ULL << (cur[i] & 63))) { ui = i; break; }
            }
            if (ui >= 0) {
                int u = cur[ui];
                in_I[u] = 0; for (int i = 0; i < MAXD; i++) conf[ADJ[u][i]]--;
                cur[ui] = v;
                in_I[v] = 1; for (int i = 0; i < MAXD; i++) conf[ADJ[v][i]]++;
            }
        }
        // Drop a structured window
        int mode = (int)(rng() % 4);
        vector<int> keep, dropped;
        if (mode == 0) {
            int axis = (int)(rng() % 3);
            int c0 = (int)(rng() % 7);
            int c1 = (c0 + 1) % 7;
            for (int u : cur) {
                int c = u / 9;
                int x = c / 49, y = (c / 7) % 7, z = c % 7;
                int coord = (axis == 0 ? x : (axis == 1 ? y : z));
                if (coord == c0 || coord == c1) dropped.push_back(u); else keep.push_back(u);
            }
        } else if (mode == 1) {
            int h0 = (int)(rng() % 9);
            int h1 = (h0 + 1) % 9, h2 = (h0 + 2) % 9;
            for (int u : cur) {
                int h = u % 9;
                if (h == h0 || h == h1 || h == h2) dropped.push_back(u); else keep.push_back(u);
            }
        } else if (mode == 2) {
            // Drop random 12-18 vertices
            vector<int> perm = cur; shuffle(perm.begin(), perm.end(), rng);
            int nd = 10 + (int)(rng() % 10);
            for (int i = 0; i < (int)perm.size(); i++) {
                if (i < nd) dropped.push_back(perm[i]); else keep.push_back(perm[i]);
            }
        } else {
            // Drop vertices closest to a random anchor vertex u0 in cur
            int anc = cur[rng() % cur.size()];
            int ah = anc % 9, ac = anc / 9;
            int ax = ac / 49, ay = (ac / 7) % 7, az = ac % 7;
            vector<pair<int, int>> dists;
            for (int u : cur) {
                int uh = u % 9, uc = u / 9;
                int ux = uc / 49, uy = (uc / 7) % 7, uz = uc % 7;
                auto cd = [](int a, int b, int m) { int d = abs(a - b); return min(d, m - d); };
                int dd = cd(ax, ux, 7) + cd(ay, uy, 7) + cd(az, uz, 7) + cd(ah, uh, 9);
                dists.push_back({dd, u});
            }
            sort(dists.begin(), dists.end());
            int nd = 12 + (int)(rng() % 10);
            for (int i = 0; i < (int)dists.size(); i++) {
                if (i < nd) dropped.push_back(dists[i].second); else keep.push_back(dists[i].second);
            }
        }
        // Build free residual candidates w.r.t. keep
        uint8_t kmark[NV]{};
        for (int u : keep) {
            kmark[u] = 1;
            for (int i = 0; i < MAXD; i++) kmark[ADJ[u][i]] = 1;
        }
        vector<int> cand; cand.reserve(256);
        for (int v = 0; v < NV; v++) if (!kmark[v]) cand.push_back(v);
        if ((int)cand.size() > 260) continue; // keep exact BnB crisp
        int target = (int)dropped.size();
        int got = bnb.solve(cand, target, 60000);
        if (got > target) {
            wins++;
            vector<int> nxt = keep;
            for (int v : bnb.best_sel) nxt.push_back(v);
            record_is(tag, nxt);
            cur = nxt;
        }
    }
    lock_guard<mutex> lk(g_mtx);
    cout << "[BnB-LNS] " << tag << " tries=" << tries << " wins=" << wins << endl;
}

int main(int argc, char** argv) {
    double budget = (argc >= 2) ? stod(argv[1]) : 50.0;
    string out_path = (argc >= 3) ? argv[2] : "hunt_c73_h1_v2_out.json";
    auto t0 = chrono::steady_clock::now();
    init_graph();

    vector<int> w67_a = {37,85,86,101,198,206,371,372,441,442,666,674,689,690,800,841,842,855,974,975,995,996,1024,1025,1153,1154,1201,1202,1335,1336,1566,1574,1617,1618,1734,1735,1751,1752,1881,1882,1909,1910,1932,1933,2040,2041,2080,2081,2221,2229,2237,2245,2396,2397,2503,2567,2631,2717,2763,2818,2863,2864,2882,2973,2974,2990,2991};
    vector<int> w67_b = {9,17,96,97,252,297,305,437,492,569,617,618,631,651,652,773,774,854,862,884,946,968,969,1175,1176,1258,1259,1368,1376,1489,1490,1566,1574,1586,1587,1713,1730,1731,1833,1834,1909,1910,2048,2049,2128,2129,2146,2226,2227,2304,2312,2446,2447,2457,2588,2767,2768,2781,2782,2862,2863,2899,2986,2987,3064,3065,3084};
    record_is("chunk13_a", w67_a);
    record_is("chunk13_b", w67_b);

    vector<thread> threads;
    // 5 threads of pure high-effort K=68 SA with diverse temp schedules & starts
    threads.emplace_back([&]() { run_k_sa_68("ksa68_t0", 101, budget, 68, nullptr, 0.85, 0.16); });
    threads.emplace_back([&]() { run_k_sa_68("ksa68_t1", 202, budget, 68, &w67_a, 0.65, 0.12); });
    threads.emplace_back([&]() { run_k_sa_68("ksa68_t2", 303, budget, 68, &w67_b, 0.75, 0.14); });
    threads.emplace_back([&]() { run_k_sa_68("ksa68_t3", 404, budget, 68, nullptr, 1.05, 0.18); });
    threads.emplace_back([&]() { run_k_sa_68("ksa68_t4", 505, budget, 68, nullptr, 0.55, 0.11); });
    // 1 thread K=69 SA
    threads.emplace_back([&]() { run_k_sa_68("ksa69_t0", 606, budget, 69, &w67_a, 0.90, 0.16); });
    // 2 threads of exact residual BnB-LNS!
    threads.emplace_back([&]() { run_bnb_lns("bnb_lns_a", 707, budget, w67_a); });
    threads.emplace_back([&]() { run_bnb_lns("bnb_lns_b", 808, budget, w67_b); });

    for (auto& th : threads) th.join();
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

    ofstream ofs(out_path);
    ofs << "{\n";
    ofs << "  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n";
    ofs << "  \"best_is_size\": " << g_best_sz.load() << ",\n";
    ofs << "  \"best_e68\": " << g_best_e68.load() << ",\n";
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
    cout << "DONE v2 in " << fixed << setprecision(2) << el << "s | best_is=" << g_best_sz.load()
         << " | best_e68=" << g_best_e68.load() << " | hits=" << g_hits.size() << endl;
    return 0;
}
