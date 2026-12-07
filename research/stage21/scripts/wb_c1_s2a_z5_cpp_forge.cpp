#include <bits/stdc++.h>
using namespace std;

// Stage 21 Cycle 1 — Wedge B Strike 2A (v2 — Metropolis SA + (2,1) Gain + Warm/Cold Basin Hopping):
// Bit-sliced multi-threaded solver on weighted orbit graph Q_K^{ind} (e.g., Q_{Z_5}^{ind}: 3,269 orbits).
// Supports optional seed file (e.g., ref367) for basin-hopping + cold multi-start SA!

struct Graph {
    int n;
    vector<int> w;
    vector<vector<int>> adj;
    int W_words;
    vector<vector<uint64_t>> adj_bits;
};

struct XorShift64 {
    uint64_t s;
    XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline int randint(int m) { return (int)(next() % (uint64_t)m); }
    inline double rand01() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

static Graph G;
static vector<int> g_seed_sol;
static mutex g_mtx;
static set<vector<int>> g_solutions;
static vector<vector<int>> g_pool;
static int g_global_best = 0;

void worker(int tid, int target_w, long long steps_per_restart, int n_restarts, uint64_t base_seed) {
    XorShift64 rng(base_seed + 1000003ULL * (tid + 1));
    int n = G.n;
    vector<uint8_t> in_S(n, 0);
    vector<int> blk_cnt(n, 0);
    vector<int> blk_xor(n, 0);
    vector<int> S_list;
    S_list.reserve(128);
    vector<int> pos_in_S(n, -1);

    auto add_v = [&](int v) {
        in_S[v] = 1;
        pos_in_S[v] = (int)S_list.size();
        S_list.push_back(v);
        for (int u : G.adj[v]) {
            blk_cnt[u]++;
            blk_xor[u] ^= v;
        }
    };
    auto rem_v = [&](int v) {
        in_S[v] = 0;
        int p = pos_in_S[v];
        int last = S_list.back();
        S_list[p] = last;
        pos_in_S[last] = p;
        S_list.pop_back();
        pos_in_S[v] = -1;
        for (int u : G.adj[v]) {
            blk_cnt[u]--;
            blk_xor[u] ^= v;
        }
    };

    vector<vector<int>> t1_of(n);
    vector<int> conflicts;
    conflicts.reserve(16);

    for (int r = 0; r < n_restarts; r++) {
        fill(in_S.begin(), in_S.end(), 0);
        fill(blk_cnt.begin(), blk_cnt.end(), 0);
        fill(blk_xor.begin(), blk_xor.end(), 0);
        fill(pos_in_S.begin(), pos_in_S.end(), -1);
        S_list.clear();
        int cur_w = 0;

        // 75% elite-pool basin hopping (kicking 4..26 orbits = 20..130 vertices!), 25% hot cold-start!
        vector<int> chosen_seed;
        if (tid % 4 != 3) {
            lock_guard<mutex> lk(g_mtx);
            if (!g_pool.empty()) {
                chosen_seed = g_pool[rng.randint((int)g_pool.size())];
            } else if (!g_seed_sol.empty()) {
                chosen_seed = g_seed_sol;
            }
        }
        if (!chosen_seed.empty()) {
            int kick_sz = 4 + rng.randint(23); // 4..26 orbits!
            for (int i = (int)chosen_seed.size() - 1; i > 0; i--) swap(chosen_seed[i], chosen_seed[rng.randint(i + 1)]);
            int keep = max(10, (int)chosen_seed.size() - kick_sz);
            for (int i = 0; i < keep; i++) {
                if (!in_S[chosen_seed[i]] && blk_cnt[chosen_seed[i]] == 0) {
                    add_v(chosen_seed[i]); cur_w += G.w[chosen_seed[i]];
                }
            }
        }
        // Greedy random fill to maximal IS
        vector<int> perm(n);
        iota(perm.begin(), perm.end(), 0);
        for (int i = n - 1; i > 0; i--) swap(perm[i], perm[rng.randint(i + 1)]);
        for (int v : perm) {
            if (!in_S[v] && blk_cnt[v] == 0) { add_v(v); cur_w += G.w[v]; }
        }

        // Hotter schedule for weight-5 orbits (delta = -5, -10!)
        double T_start = (chosen_seed.empty()) ? 11.0 : 6.5;
        double T_end = 0.45;
        int best_r = cur_w;

        for (long long step = 1; step <= steps_per_restart; step++) {
            double frac = (double)step / (double)steps_per_restart;
            double T = T_start * pow(T_end / T_start, frac);

            // Pick a random vertex v not in S!
            int v = rng.randint(n);
            if (in_S[v]) {
                // Occasionally try dropping v (only if T high, usually skip)
                continue;
            }
            int bc = blk_cnt[v];
            if (bc == 0) {
                add_v(v);
                cur_w += G.w[v];
            } else if (bc == 1) {
                int b = blk_xor[v];
                int delta = G.w[v] - G.w[b];
                if (delta >= 0 || rng.rand01() < exp((double)delta / T)) {
                    rem_v(b); cur_w -= G.w[b];
                    add_v(v); cur_w += G.w[v];
                }
            } else if (bc <= 3) {
                // Collect exact blockers of v in S_list (fast bitmask check over S_list of size ~75!)
                conflicts.clear();
                int vw = v >> 6; uint64_t vbit = 1ULL << (v & 63);
                int loss = 0;
                for (int s : S_list) {
                    if (G.adj_bits[s][vw] & vbit) {
                        conflicts.push_back(s);
                        loss += G.w[s];
                    }
                }
                int delta = G.w[v] - loss;
                if (delta >= 0 || rng.rand01() < exp((double)delta / T)) {
                    for (int s : conflicts) { rem_v(s); cur_w -= G.w[s]; }
                    add_v(v); cur_w += G.w[v];
                    // Immediately try greedy refill among neighbors of removed blockers!
                    for (int s : conflicts) {
                        for (int u : G.adj[s]) {
                            if (!in_S[u] && blk_cnt[u] == 0) {
                                add_v(u); cur_w += G.w[u];
                            }
                        }
                    }
                }
            }

            // Periodic exact (2,1) gain polish + free refill every 4096 steps!
            if ((step & 4095) == 0) {
                bool improved = true;
                while (improved) {
                    improved = false;
                    for (int u = 0; u < n; u++) {
                        if (!in_S[u] && blk_cnt[u] == 0) {
                            add_v(u); cur_w += G.w[u]; improved = true;
                        }
                    }
                    for (int s : S_list) t1_of[s].clear();
                    for (int u = 0; u < n; u++) {
                        if (!in_S[u] && blk_cnt[u] == 1) t1_of[blk_xor[u]].push_back(u);
                    }
                    int best_g = 0, gb = -1, gu1 = -1, gu2 = -1;
                    for (int b : S_list) {
                        auto &vec = t1_of[b];
                        int sz = (int)vec.size();
                        for (int i = 0; i < sz; i++) {
                            int u1 = vec[i];
                            for (int j = i + 1; j < sz; j++) {
                                int u2 = vec[j];
                                if (!((G.adj_bits[u1][u2 >> 6] >> (u2 & 63)) & 1ULL)) {
                                    int g = G.w[u1] + G.w[u2] - G.w[b];
                                    if (g > best_g) { best_g = g; gb = b; gu1 = u1; gu2 = u2; }
                                }
                            }
                        }
                    }
                    if (best_g > 0) {
                        rem_v(gb); cur_w -= G.w[gb];
                        add_v(gu1); cur_w += G.w[gu1];
                        add_v(gu2); cur_w += G.w[gu2];
                        improved = true;
                    }
                }
            }

            if (cur_w > best_r) {
                best_r = cur_w;
                if (cur_w > g_global_best) {
                    lock_guard<mutex> lk(g_mtx);
                    if (cur_w > g_global_best) {
                        g_global_best = cur_w;
                        cout << "[NEW GLOBAL BEST] M=" << cur_w << " (tid=" << tid
                             << " r=" << r << " step=" << step << ")\n" << flush;
                    }
                }
            }
            if (cur_w >= target_w) {
                vector<int> sol = S_list;
                sort(sol.begin(), sol.end());
                bool ok = true;
                for (size_t i = 0; i < sol.size() && ok; i++) {
                    for (size_t j = i + 1; j < sol.size(); j++) {
                        int a = sol[i], b = sol[j];
                        if ((G.adj_bits[a][b >> 6] >> (b & 63)) & 1ULL) { ok = false; break; }
                    }
                }
                if (ok) {
                    lock_guard<mutex> lk(g_mtx);
                    if (cur_w > g_global_best) g_global_best = cur_w;
                    if (g_solutions.insert(sol).second) {
                        if (g_pool.size() < 256) g_pool.push_back(sol);
                        if (g_solutions.size() <= 60 || cur_w > target_w) {
                            cout << "[HIT #" << g_solutions.size() << "] M=" << cur_w
                                 << " orbits=" << sol.size() << " (tid=" << tid << ")\n" << flush;
                        }
                    }
                }
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " <graph_txt> <out_sols_txt> <target_w> <n_threads> <steps_per_restart> [n_restarts] [seed_txt]\n";
        return 1;
    }
    string gpath = argv[1];
    string opath = argv[2];
    int target_w = stoi(argv[3]);
    int n_threads = stoi(argv[4]);
    long long steps = stoll(argv[5]);
    int n_restarts = (argc >= 7) ? stoi(argv[6]) : 16;
    if (argc >= 8) {
        ifstream sin(argv[7]);
        int v;
        while (sin >> v) g_seed_sol.push_back(v);
    }

    ifstream in(gpath);
    int m_edges;
    in >> G.n >> m_edges;
    G.w.resize(G.n);
    G.adj.resize(G.n);
    G.W_words = (G.n + 63) / 64;
    G.adj_bits.assign(G.n, vector<uint64_t>(G.W_words, 0ULL));
    for (int i = 0; i < G.n; i++) in >> G.w[i];
    for (int e = 0; e < m_edges; e++) {
        int u, v; in >> u >> v;
        G.adj[u].push_back(v);
        G.adj[v].push_back(u);
        G.adj_bits[u][v >> 6] |= (1ULL << (v & 63));
        G.adj_bits[v][u >> 6] |= (1ULL << (u & 63));
    }
    cout << "Loaded orbit graph: n=" << G.n << ", edges=" << m_edges
         << ", seed=" << g_seed_sol.size() << ", target_w=" << target_w
         << ", threads=" << n_threads << ", restarts=" << n_restarts << "x" << steps << "\n" << flush;

    vector<thread> ths;
    for (int t = 0; t < n_threads; t++) {
        ths.emplace_back(worker, t, target_w, steps, n_restarts, 20261207ULL);
    }
    for (auto &th : ths) th.join();

    ofstream out(opath);
    out << g_global_best << " " << g_solutions.size() << "\n";
    for (auto &sol : g_solutions) {
        int sw = 0;
        for (int v : sol) sw += G.w[v];
        out << sw << " " << sol.size();
        for (int v : sol) out << " " << v;
        out << "\n";
    }
    cout << "DONE! Global best M=" << g_global_best << ", total distinct >=" << target_w
         << " solutions: " << g_solutions.size() << "\n" << flush;
    return 0;
}
