#include <bits/stdc++.h>
using namespace std;

// Stage 21 Cycle 1 — Wedge B PURE-PRIMAL Quadratic-Lift Q_max C++ Forge!
// Directly optimizes exact self-complementary Paley(p) quadratic lift:
//   Q_{r,b}(c) = sum_{x=0}^{p-1} c[x] * c[(r*x + b) % p]   (for C_5: Q_k(c) = c_k^2 + (c_{k-1}+c_{k+1})(c_{k-2}+c_{k+2}))
// Targets STRICTLY PRIMAL records (#431):
//   - C_5 ⊠ C_7^3 (1,715v):       Q_max >= 1,110 (beats alpha(C_7^6) = 1,109!) or M >= 75 (1,125!)
//   - Paley(13) ⊠ C_7^3 (4,459v): Q_max >= 1,110 (beats alpha(C_7^6) = 1,109!) or M >= 121 (1,127!)
// Supports BOTH fixed-alignment Q_{r0,b0} (smooth gradient into unbalanced regimes!) and max_{r,b} Q_{r,b}!

struct XorShift64 {
    uint64_t s;
    XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return s = x;
    }
    inline int randint(int m) { return (int)(next() % (uint64_t)m); }
    inline double rand01() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

struct ProdGraph {
    int p;           // 5 or 13
    int n_g;         // 343
    int n;           // p * n_g
    int W_words;
    vector<int> slice_of;
    vector<vector<int>> adj;
    vector<vector<uint64_t>> adj_bits;
    vector<int> qnrs;
};

static ProdGraph G;
static mutex g_mtx;
static int g_best_Q = 0;
static int g_best_M = 0;
static vector<int> g_best_Q_sol;
static vector<int> g_best_M_sol;
static vector<int> g_best_Q_cnts;

inline int eval_Q_all(const int* c) {
    int best = 0;
    int p = G.p;
    for (int r : G.qnrs) {
        for (int b = 0; b < p; b++) {
            int s = 0;
            for (int x = 0; x < p; x++) s += c[x] * c[(r * x + b) % p];
            if (s > best) best = s;
        }
    }
    return best;
}

inline int eval_Q_fixed(const int* c, int r0, int b0) {
    int s = 0, p = G.p;
    for (int x = 0; x < p; x++) s += c[x] * c[(r0 * x + b0) % p];
    return s;
}

void worker(int tid, int mode, long long steps_per_restart, int n_restarts, uint64_t base_seed) {
    // mode 0: optimize fixed Q_{r0,0} (unbalanced specialist!)
    // mode 1: optimize max_{r,b} Q_{r,b} (general quadratic!)
    // mode 2: optimize linear M with Q tie-breaker!
    XorShift64 rng(base_seed + 1000003ULL * (tid + 1));
    int n = G.n, p = G.p;
    int r0 = G.qnrs[0];
    vector<uint8_t> in_S(n, 0);
    vector<int> blk_cnt(n, 0);
    vector<int> blk_xor(n, 0);
    vector<int> S_list;
    S_list.reserve(256);
    vector<int> pos_in_S(n, -1);
    int cnts[32];

    auto add_v = [&](int v) {
        in_S[v] = 1;
        pos_in_S[v] = (int)S_list.size();
        S_list.push_back(v);
        cnts[G.slice_of[v]]++;
        for (int u : G.adj[v]) { blk_cnt[u]++; blk_xor[u] ^= v; }
    };
    auto rem_v = [&](int v) {
        in_S[v] = 0;
        int idx = pos_in_S[v];
        int last = S_list.back();
        S_list[idx] = last;
        pos_in_S[last] = idx;
        S_list.pop_back();
        pos_in_S[v] = -1;
        cnts[G.slice_of[v]]--;
        for (int u : G.adj[v]) { blk_cnt[u]--; blk_xor[u] ^= v; }
    };

    auto score_fn = [&]() -> double {
        if (mode == 0) return (double)eval_Q_fixed(cnts, r0, 0);
        if (mode == 1) return (double)eval_Q_all(cnts);
        return (double)S_list.size() * 20.0 + 0.05 * (double)eval_Q_all(cnts);
    };

    vector<int> conflicts;
    conflicts.reserve(16);
    vector<vector<int>> t1_of(n);

    for (int r = 0; r < n_restarts; r++) {
        fill(in_S.begin(), in_S.end(), 0);
        fill(blk_cnt.begin(), blk_cnt.end(), 0);
        fill(blk_xor.begin(), blk_xor.end(), 0);
        fill(pos_in_S.begin(), pos_in_S.end(), -1);
        S_list.clear();
        memset(cnts, 0, sizeof(cnts));

        // For mode 0 on C_5, half the restarts bias greedy fill to load slice 0 FIRST (unbalanced seed!)
        vector<int> perm(n);
        iota(perm.begin(), perm.end(), 0);
        for (int i = n - 1; i > 0; i--) swap(perm[i], perm[rng.randint(i + 1)]);
        if (mode == 0 && (r % 2 == 0)) {
            stable_partition(perm.begin(), perm.end(), [&](int v){ return G.slice_of[v] == 0; });
        }
        for (int v : perm) {
            if (!in_S[v] && blk_cnt[v] == 0) add_v(v);
        }

        double cur_sc = score_fn();
        double T_start = (mode == 2) ? 18.0 : ((p == 5) ? 35.0 : 28.0);
        double T_end = (mode == 2) ? 1.0 : 1.5;

        for (long long step = 1; step <= steps_per_restart; step++) {
            double frac = (double)step / (double)steps_per_restart;
            double T = T_start * pow(T_end / T_start, frac);

            int v = rng.randint(n);
            if (in_S[v]) continue;
            int bc = blk_cnt[v];
            if (bc == 0) {
                add_v(v);
                cur_sc = score_fn();
            } else if (bc == 1) {
                int b = blk_xor[v];
                rem_v(b); add_v(v);
                double nsc = score_fn();
                double delta = nsc - cur_sc;
                if (delta >= 0.0 || rng.rand01() < exp(delta / T)) {
                    cur_sc = nsc;
                } else {
                    rem_v(v); add_v(b);
                }
            } else if (bc == 2) {
                conflicts.clear();
                int vw = v >> 6; uint64_t vbit = 1ULL << (v & 63);
                for (int s : S_list) {
                    if (G.adj_bits[s][vw] & vbit) conflicts.push_back(s);
                }
                for (int s : conflicts) rem_v(s);
                add_v(v);
                // Quick greedy refill from neighbors of removed vertices
                vector<int> added_extra;
                for (int s : conflicts) {
                    for (int u : G.adj[s]) {
                        if (!in_S[u] && blk_cnt[u] == 0) {
                            add_v(u);
                            added_extra.push_back(u);
                        }
                    }
                }
                double nsc = score_fn();
                double delta = nsc - cur_sc;
                if (delta >= 0.0 || rng.rand01() < exp(delta / T)) {
                    cur_sc = nsc;
                } else {
                    for (int u : added_extra) rem_v(u);
                    rem_v(v);
                    for (int s : conflicts) add_v(s);
                }
            }

            // Periodic exact (2,1) gain polish every 8192 steps!
            if ((step & 8191) == 0) {
                bool imp = true;
                while (imp) {
                    imp = false;
                    for (int u = 0; u < n; u++) {
                        if (!in_S[u] && blk_cnt[u] == 0) { add_v(u); imp = true; }
                    }
                    for (int s : S_list) t1_of[s].clear();
                    for (int u = 0; u < n; u++) {
                        if (!in_S[u] && blk_cnt[u] == 1) t1_of[blk_xor[u]].push_back(u);
                    }
                    double best_sc = score_fn();
                    int gb = -1, gu1 = -1, gu2 = -1;
                    for (int b : S_list) {
                        auto &vec = t1_of[b];
                        int sz = (int)vec.size();
                        if (sz < 2) continue;
                        for (int i = 0; i < sz; i++) {
                            int u1 = vec[i];
                            for (int j = i + 1; j < sz; j++) {
                                int u2 = vec[j];
                                if (!((G.adj_bits[u1][u2 >> 6] >> (u2 & 63)) & 1ULL)) {
                                    // Test score change
                                    cnts[G.slice_of[b]]--; cnts[G.slice_of[u1]]++; cnts[G.slice_of[u2]]++;
                                    double sc2 = score_fn();
                                    cnts[G.slice_of[b]]++; cnts[G.slice_of[u1]]--; cnts[G.slice_of[u2]]--;
                                    if (sc2 > best_sc + 1e-9) {
                                        best_sc = sc2; gb = b; gu1 = u1; gu2 = u2;
                                    }
                                }
                            }
                        }
                    }
                    if (gb != -1) {
                        rem_v(gb); add_v(gu1); add_v(gu2);
                        imp = true;
                    }
                }
                cur_sc = score_fn();
            }

            int cur_M = (int)S_list.size();
            int cur_Q = eval_Q_all(cnts);
            if (cur_Q > g_best_Q || cur_M > g_best_M) {
                lock_guard<mutex> lk(g_mtx);
                if (cur_Q > g_best_Q) {
                    g_best_Q = cur_Q;
                    g_best_Q_sol = S_list;
                    g_best_Q_cnts.assign(cnts, cnts + p);
                    cout << "[NEW BEST Q] Q=" << cur_Q << " M=" << cur_M << " counts=[";
                    for (int k = 0; k < p; k++) cout << cnts[k] << (k+1<p?",":"");
                    cout << "] (tid=" << tid << " mode=" << mode << " r=" << r << ")\n" << flush;
                }
                if (cur_M > g_best_M) {
                    g_best_M = cur_M;
                    g_best_M_sol = S_list;
                    cout << "[NEW BEST M] M=" << cur_M << " Q=" << cur_Q << " counts=[";
                    for (int k = 0; k < p; k++) cout << cnts[k] << (k+1<p?",":"");
                    cout << "] (tid=" << tid << " mode=" << mode << " r=" << r << ")\n" << flush;
                }
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " <p:5|13> <out_txt> <n_threads> <steps_per_restart> <n_restarts>\n";
        return 1;
    }
    int p = stoi(argv[1]);
    string opath = argv[2];
    int n_threads = stoi(argv[3]);
    long long steps = stoll(argv[4]);
    int n_restarts = stoi(argv[5]);

    G.p = p; G.n_g = 343; G.n = p * 343;
    G.W_words = (G.n + 63) / 64;
    G.slice_of.resize(G.n);
    G.adj.resize(G.n);
    G.adj_bits.assign(G.n, vector<uint64_t>(G.W_words, 0ULL));

    // Quadratic residues / non-residues mod p
    set<int> qr;
    for (int x = 1; x < p; x++) qr.insert((x * x) % p);
    for (int x = 1; x < p; x++) if (!qr.count(x)) G.qnrs.push_back(x);

    auto h_conf = [&](int a, int b) -> bool {
        if (a == b) return true;
        int d = (a - b + p) % p;
        if (p == 5) return d == 1 || d == 4;
        return qr.count(d) > 0;
    };
    auto c7_conf = [](int a, int b) -> bool {
        int d = (a - b + 7) % 7;
        return d == 0 || d == 1 || d == 6;
    };

    vector<array<int,4>> coords(G.n);
    for (int h = 0; h < p; h++) {
        for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) for (int c = 0; c < 7; c++) {
            int id = h * 343 + (a * 7 + b) * 7 + c;
            coords[id] = {h, a, b, c};
            G.slice_of[id] = h;
        }
    }
    for (int i = 0; i < G.n; i++) {
        for (int j = i + 1; j < G.n; j++) {
            if (h_conf(coords[i][0], coords[j][0]) &&
                c7_conf(coords[i][1], coords[j][1]) &&
                c7_conf(coords[i][2], coords[j][2]) &&
                c7_conf(coords[i][3], coords[j][3])) {
                G.adj[i].push_back(j); G.adj[j].push_back(i);
                G.adj_bits[i][j >> 6] |= (1ULL << (j & 63));
                G.adj_bits[j][i >> 6] |= (1ULL << (i & 63));
            }
        }
    }
    cout << "Built PRIMAL Paley(" << p << ") ⊠ C_7^3: n=" << G.n
         << ", threads=" << n_threads << ", restarts=" << n_restarts << "x" << steps << "\n" << flush;

    vector<thread> ths;
    for (int t = 0; t < n_threads; t++) {
        int mode = t % 3; // 1/3 fixed-Q unbalanced, 1/3 max-Q, 1/3 linear-M!
        ths.emplace_back(worker, t, mode, steps, n_restarts, 202612079ULL);
    }
    for (auto &th : ths) th.join();

    // Verify zero conflicts on best_Q_sol and best_M_sol!
    auto check_is = [&](const vector<int>& sol) {
        for (size_t i = 0; i < sol.size(); i++)
            for (size_t j = i + 1; j < sol.size(); j++)
                if ((G.adj_bits[sol[i]][sol[j] >> 6] >> (sol[j] & 63)) & 1ULL)
                    throw runtime_error("CONFLICT IN SOLUTION!");
    };
    check_is(g_best_Q_sol);
    check_is(g_best_M_sol);

    ofstream out(opath);
    out << g_best_Q << " " << g_best_Q_sol.size() << "\n";
    for (int v : g_best_Q_sol)
        out << coords[v][0] << " " << coords[v][1] << " " << coords[v][2] << " " << coords[v][3] << "\n";
    out << "BEST_M " << g_best_M << "\n";
    for (int v : g_best_M_sol)
        out << coords[v][0] << " " << coords[v][1] << " " << coords[v][2] << " " << coords[v][3] << "\n";
    cout << "DONE PRIMAL Paley(" << p << ") ⊠ C_7^3: best_Q=" << g_best_Q
         << " (beat >1109? " << (g_best_Q > 1109 ? "YES!!!" : "NO") << "), best_M=" << g_best_M << "\n" << flush;
    return 0;
}
