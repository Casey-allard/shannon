// cograph_bls.cpp
// Blazing-fast OpenMP Bitset Breakout Local Search (BLS) + Exact (1,k)/(2,k) Swap Engine
// for Weighted Quadratic-Objective Co-Graph Independent Sets (AC-6, AC-6-C5, AC-8, AC-7/8-P13).
//
// Objective: maximize F(I) = (1/2) * sum_{c, c'} Q[c][c'] * a[c] * a[c'],
// where a[c] = sum_{v in I, group[v] == c} weight[v].
//
// Compile (zero /tmp):
//   mkdir -p .build_tmp && TMPDIR="$(pwd)/.build_tmp" g++ -pipe -O3 -march=native -fopenmp -std=c++17 cograph_bls.cpp -o cograph_bls && rm -rf .build_tmp

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static constexpr int MAX_K = 8;

struct Graph {
    int N = 0;
    int K = 0;
    int W = 0; // number of 64-bit words
    long long Q[MAX_K][MAX_K];
    vector<int> grp;
    vector<int> wt;
    vector<vector<int>> adj;
    vector<uint64_t> adj_bits; // N * W flat bitset
    vector<vector<int>> seeds; // optional warm-start vertex sets

    inline bool has_edge(int u, int v) const {
        return (adj_bits[(size_t)u * W + (v >> 6)] >> (v & 63)) & 1ULL;
    }

    inline long long eval_obj(const long long a[MAX_K]) const {
        long long s = 0;
        for (int i = 0; i < K; ++i) {
            for (int j = 0; j < K; ++j) {
                s += Q[i][j] * a[i] * a[j];
            }
        }
        return s / 2;
    }

    // Marginal gain of adding a vertex of (group c, weight w) to current counts a[]
    inline long long delta_add(const long long a[MAX_K], int c, int w) const {
        long long lin = 0;
        for (int j = 0; j < K; ++j) lin += Q[c][j] * a[j];
        return w * lin + (Q[c][c] * (long long)w * w) / 2;
    }

    // Marginal gain of removing a vertex of (group c, weight w) from current counts a[]
    inline long long delta_rem(const long long a[MAX_K], int c, int w) const {
        long long lin = 0;
        for (int j = 0; j < K; ++j) lin += Q[c][j] * a[j];
        return -w * lin + (Q[c][c] * (long long)w * w) / 2;
    }

    bool verify_is(const vector<int>& S, long long& out_obj, long long out_a[MAX_K]) const {
        for (int c = 0; c < K; ++c) out_a[c] = 0;
        for (size_t i = 0; i < S.size(); ++i) {
            int u = S[i];
            if (u < 0 || u >= N) return false;
            out_a[grp[u]] += wt[u];
            for (size_t j = i + 1; j < S.size(); ++j) {
                int v = S[j];
                if (u == v || has_edge(u, v)) return false;
            }
        }
        out_obj = eval_obj(out_a);
        return true;
    }
};

static Graph load_graph(const string& path) {
    Graph G;
    ifstream in(path);
    if (!in) {
        cerr << "ERROR: cannot open " << path << "\n";
        exit(1);
    }
    long long M = 0;
    int n_seeds = 0;
    in >> G.N >> G.K >> M >> n_seeds;
    G.W = (G.N + 63) / 64;
    memset(G.Q, 0, sizeof(G.Q));
    for (int i = 0; i < G.K; ++i)
        for (int j = 0; j < G.K; ++j)
            in >> G.Q[i][j];
    G.grp.resize(G.N);
    G.wt.resize(G.N);
    for (int i = 0; i < G.N; ++i) in >> G.grp[i] >> G.wt[i];
    G.adj.assign(G.N, {});
    G.adj_bits.assign((size_t)G.N * G.W, 0ULL);
    for (long long e = 0; e < M; ++e) {
        int u, v;
        in >> u >> v;
        if (u == v) continue;
        if (!G.has_edge(u, v)) {
            G.adj[u].push_back(v);
            G.adj[v].push_back(u);
            G.adj_bits[(size_t)u * G.W + (v >> 6)] |= (1ULL << (v & 63));
            G.adj_bits[(size_t)v * G.W + (u >> 6)] |= (1ULL << (u & 63));
        }
    }
    for (int s = 0; s < n_seeds; ++s) {
        int sz;
        in >> sz;
        vector<int> sv(sz);
        for (int i = 0; i < sz; ++i) in >> sv[i];
        G.seeds.push_back(move(sv));
    }
    return G;
}

struct State {
    const Graph& G;
    vector<uint8_t> in_sol;
    vector<uint8_t> locked;
    vector<int> sol;
    vector<int> sol_pos;
    vector<int> tight;
    vector<int> xor_nbr;
    vector<int> tabu_until;
    vector<int> freq;
    long long a[MAX_K];
    long long obj = 0;

    // Scratch buffers
    vector<uint8_t> banned;
    vector<int> free_list;
    vector<int> L1;

    explicit State(const Graph& g)
        : G(g), in_sol(g.N, 0), locked(g.N, 0), sol_pos(g.N, -1),
          tight(g.N, 0), xor_nbr(g.N, 0), tabu_until(g.N, 0), freq(g.N, 0),
          banned(g.N, 0) {
        for (int c = 0; c < MAX_K; ++c) a[c] = 0;
        sol.reserve(256);
        free_list.reserve(g.N);
        L1.reserve(256);
    }

    void clear() {
        fill(in_sol.begin(), in_sol.end(), 0);
        fill(locked.begin(), locked.end(), 0);
        fill(banned.begin(), banned.end(), 0);
        fill(sol_pos.begin(), sol_pos.end(), -1);
        fill(tight.begin(), tight.end(), 0);
        fill(xor_nbr.begin(), xor_nbr.end(), 0);
        fill(tabu_until.begin(), tabu_until.end(), 0);
        sol.clear();
        for (int c = 0; c < MAX_K; ++c) a[c] = 0;
        obj = 0;
    }

    inline void add_v(int v) {
        in_sol[v] = 1;
        sol_pos[v] = (int)sol.size();
        sol.push_back(v);
        int c = G.grp[v], w = G.wt[v];
        obj += G.delta_add(a, c, w);
        a[c] += w;
        freq[v]++;
        for (int nb : G.adj[v]) {
            tight[nb]++;
            xor_nbr[nb] ^= v;
        }
    }

    inline void rem_v(int v) {
        in_sol[v] = 0;
        int pos = sol_pos[v];
        int last = sol.back();
        sol[pos] = last;
        sol_pos[last] = pos;
        sol.pop_back();
        sol_pos[v] = -1;
        int c = G.grp[v], w = G.wt[v];
        obj += G.delta_rem(a, c, w);
        a[c] -= w;
        for (int nb : G.adj[v]) {
            tight[nb]--;
            xor_nbr[nb] ^= v;
        }
    }

    // Greedily fill all tight==0 vertices, optionally with group bias tilt[]
    void greedy_fill(mt19937_64& rng, const double tilt[MAX_K]) {
        while (true) {
            int best_v = -1;
            double best_score = -1e18;
            int ties = 0;
            for (int v = 0; v < G.N; ++v) {
                if (!in_sol[v] && !banned[v] && tight[v] == 0) {
                    long long dg = G.delta_add(a, G.grp[v], G.wt[v]);
                    // Prefer high marginal gain, mild tie-break on low degree and tilt
                    double sc = (double)dg * tilt[G.grp[v]] + 0.01 * G.wt[v] * tilt[G.grp[v]];
                    if (sc > best_score + 1e-9) {
                        best_score = sc;
                        best_v = v;
                        ties = 1;
                    } else if (sc > best_score - 1e-9) {
                        ties++;
                        if ((int)(rng() % ties) == 0) best_v = v;
                    }
                }
            }
            if (best_v < 0) break;
            add_v(best_v);
        }
    }

    // Force-insert v (evicting all its neighbors in sol) and greedily refill
    void force_insert(int v, int iter, int tenure, mt19937_64& rng, const double tilt[MAX_K]) {
        vector<int> to_rem;
        for (int nb : G.adj[v]) {
            if (in_sol[nb]) {
                if (locked[nb]) return; // respect locked vertices
                to_rem.push_back(nb);
            }
        }
        for (int u : to_rem) {
            rem_v(u);
            tabu_until[u] = iter + tenure + (int)(rng() % 5);
        }
        add_v(v);
        greedy_fill(rng, tilt);
    }

    // Local search: exact (0,1) adds + exact (1,k) swaps (removing 1 u in sol, adding best IS in L1(u))
    // Plus optional (2,k) swaps when plateauing!
    void local_search(mt19937_64& rng, bool do_two_swap) {
        double unit_tilt[MAX_K];
        for (int c = 0; c < MAX_K; ++c) unit_tilt[c] = 1.0;

        bool improved = true;
        while (improved) {
            improved = false;
            // First fill any free vertices
            greedy_fill(rng, unit_tilt);

            // Scan (1, k) swaps for every unlocked u in sol
            int best_u = -1;
            vector<int> best_adds;
            long long best_gain = 0;

            for (int idx = 0; idx < (int)sol.size(); ++idx) {
                int u = sol[idx];
                if (locked[u]) continue;

                // Gather L1(u) = {v not in sol : tight[v] == 1 && xor_nbr[v] == u}
                L1.clear();
                for (int nb : G.adj[u]) {
                    if (!in_sol[nb] && !banned[nb] && tight[nb] == 1 && xor_nbr[nb] == u) {
                        L1.push_back(nb);
                    }
                }
                if (L1.empty()) continue;

                // Virtual state after removing u
                long long a_rem[MAX_K];
                for (int c = 0; c < G.K; ++c) a_rem[c] = a[c];
                long long base_rem = obj + G.delta_rem(a, G.grp[u], G.wt[u]);
                a_rem[G.grp[u]] -= G.wt[u];

                int m = (int)L1.size();
                // 1a. Check all (1, 1) swaps
                for (int i = 0; i < m; ++i) {
                    int v1 = L1[i];
                    long long g1 = base_rem + G.delta_add(a_rem, G.grp[v1], G.wt[v1]) - obj;
                    if (g1 > best_gain) {
                        best_gain = g1;
                        best_u = u;
                        best_adds = {v1};
                    }
                }
                // 1b. Check all (1, 2) non-adjacent pairs in L1(u)
                if (m >= 2) {
                    int limit = min(m, 96);
                    for (int i = 0; i < limit; ++i) {
                        int v1 = L1[i];
                        long long a1[MAX_K];
                        for (int c = 0; c < G.K; ++c) a1[c] = a_rem[c];
                        long long obj1 = base_rem + G.delta_add(a_rem, G.grp[v1], G.wt[v1]);
                        a1[G.grp[v1]] += G.wt[v1];
                        for (int j = i + 1; j < limit; ++j) {
                            int v2 = L1[j];
                            if (G.has_edge(v1, v2)) continue;
                            long long obj2 = obj1 + G.delta_add(a1, G.grp[v2], G.wt[v2]);
                            if (obj2 - obj > best_gain) {
                                best_gain = obj2 - obj;
                                best_u = u;
                                best_adds = {v1, v2};
                            }
                            // Quick greedy 3rd/4th vertex if u had weight > 1 (e.g. orbit of size 6 or 8!)
                            if (G.wt[u] > 1 && m >= 3) {
                                long long a2[MAX_K];
                                for (int c = 0; c < G.K; ++c) a2[c] = a1[c];
                                a2[G.grp[v2]] += G.wt[v2];
                                long long cur_o = obj2;
                                vector<int> picked = {v1, v2};
                                for (int r = j + 1; r < limit; ++r) {
                                    int vr = L1[r];
                                    bool ok = true;
                                    for (int p : picked) if (G.has_edge(p, vr)) { ok = false; break; }
                                    if (!ok) continue;
                                    cur_o += G.delta_add(a2, G.grp[vr], G.wt[vr]);
                                    a2[G.grp[vr]] += G.wt[vr];
                                    picked.push_back(vr);
                                }
                                if (cur_o - obj > best_gain) {
                                    best_gain = cur_o - obj;
                                    best_u = u;
                                    best_adds = move(picked);
                                }
                            }
                        }
                    }
                }
            }

            if (best_u >= 0 && best_gain > 0) {
                rem_v(best_u);
                for (int v : best_adds) add_v(v);
                greedy_fill(rng, unit_tilt);
                improved = true;
                continue;
            }

            // Optional (2, k) swap when stuck at a strong local optimum
            if (do_two_swap && sol.size() <= 140) {
                int ssz = (int)sol.size();
                // Pick up to 24 random pairs or scan all pairs if small
                int max_checks = (ssz <= 50) ? (ssz * (ssz - 1) / 2) : 600;
                for (int chk = 0; chk < max_checks; ++chk) {
                    int i1, i2;
                    if (ssz <= 50) {
                        // deterministic pair decode
                        int acc = 0;
                        i1 = 0;
                        while (acc + (ssz - 1 - i1) <= chk) { acc += (ssz - 1 - i1); i1++; }
                        i2 = i1 + 1 + (chk - acc);
                    } else {
                        i1 = (int)(rng() % ssz);
                        i2 = (int)(rng() % (ssz - 1));
                        if (i2 >= i1) i2++;
                    }
                    int u1 = sol[i1], u2 = sol[i2];
                    if (locked[u1] || locked[u2]) continue;
                    // Temporarily remove u1, u2 and test greedy maximal add
                    long long old_obj = obj;
                    rem_v(u1);
                    rem_v(u2);
                    vector<int> cand;
                    for (int nb : G.adj[u1]) if (!in_sol[nb] && !banned[nb] && tight[nb] == 0) cand.push_back(nb);
                    for (int nb : G.adj[u2]) if (!in_sol[nb] && !banned[nb] && tight[nb] == 0) cand.push_back(nb);
                    sort(cand.begin(), cand.end());
                    cand.erase(unique(cand.begin(), cand.end()), cand.end());

                    vector<int> added;
                    while (true) {
                        int bv = -1;
                        long long bdg = -1;
                        for (int v : cand) {
                            if (!in_sol[v] && tight[v] == 0) {
                                long long dg = G.delta_add(a, G.grp[v], G.wt[v]);
                                if (dg > bdg) { bdg = dg; bv = v; }
                            }
                        }
                        if (bv < 0) break;
                        add_v(bv);
                        added.push_back(bv);
                    }
                    if (obj > old_obj) {
                        improved = true;
                        break;
                    } else {
                        // revert
                        for (int v : added) rem_v(v);
                        add_v(u2);
                        add_v(u1);
                    }
                }
            }
        }
    }
};

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: cograph_bls <graph.txt> <out_best.txt> <target_obj> <time_limit_s> <threads> [lock_seed_mode=0|1|2]\n";
        return 1;
    }
    string graph_path = argv[1];
    string out_path = argv[2];
    long long target_obj = stoll(argv[3]);
    double time_limit = stod(argv[4]);
    int n_threads = stoi(argv[5]);
    int seed_mode = (argc >= 7) ? stoi(argv[6]) : 0;
    // seed_mode: 0 = mixed (50% unlocked seed / 50% random), 1 = locked seed A0 (all seeds), 2 = unlocked seed only

    Graph G = load_graph(graph_path);
    printf("[BLS] Loaded %s: N=%d K=%d words=%d seeds=%zu target=%lld time=%.1fs threads=%d seed_mode=%d\n",
           graph_path.c_str(), G.N, G.K, G.W, G.seeds.size(), target_obj, time_limit, n_threads, seed_mode);
    fflush(stdout);

    auto t_start = chrono::steady_clock::now();
    atomic<long long> global_best{0};
    atomic<bool> stop_flag{false};
    vector<int> global_best_sol;
    long long global_best_a[MAX_K] = {0};

    omp_set_num_threads(n_threads);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ (uint64_t)(tid + 1) * 1315423911ULL ^ (uint64_t)time(nullptr));
        State st(G);
        long long local_best = 0;
        long long restarts = 0;
        long long bls_steps = 0;

        auto last_report = chrono::steady_clock::now();

        while (!stop_flag.load(memory_order_relaxed)) {
            double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
            if (elapsed >= time_limit) {
                stop_flag.store(true, memory_order_relaxed);
                break;
            }

            st.clear();
            restarts++;

            // Group tilt to diversify across weight tuples (e.g., (24,28,28) vs (32,28,28) vs (25,28,28))
            double tilt[MAX_K];
            for (int c = 0; c < G.K; ++c) {
                tilt[c] = 0.75 + 0.50 * (double)(rng() % 1000) / 1000.0;
            }
            if (restarts % 3 == 0) {
                for (int c = 0; c < G.K; ++c) tilt[c] = 1.0;
            }

            // Optional warm-start seeding
            if (seed_mode == 3) {
                // Ban group 0 completely (pure A1/A3 search)
                for (int v = 0; v < G.N; ++v) if (G.grp[v] == 0) st.banned[v] = 1;
            }
            bool use_seed = !G.seeds.empty() &&
                            (seed_mode == 1 || seed_mode == 2 || (seed_mode == 0 && (restarts % 2 == 1)));
            if (use_seed) {
                const auto& sv = G.seeds[(restarts + tid * 7) % G.seeds.size()];
                for (int v : sv) {
                    if (v >= 0 && v < G.N && !st.in_sol[v] && !st.banned[v] && st.tight[v] == 0) {
                        st.add_v(v);
                        if (seed_mode == 1) st.locked[v] = 1;
                    }
                }
                if (seed_mode == 1) {
                    // Freeze group 0 strictly to the seed (forbid adding any other group-0 vertices!)
                    for (int v = 0; v < G.N; ++v) {
                        if (G.grp[v] == 0 && !st.in_sol[v]) st.banned[v] = 1;
                    }
                }
            } else {
                // Random start: seed 1..3 random non-conflicting vertices
                int k0 = 1 + (int)(rng() % 3);
                for (int i = 0; i < k0; ++i) {
                    int v = (int)(rng() % G.N);
                    if (!st.in_sol[v] && !st.banned[v] && st.tight[v] == 0) st.add_v(v);
                }
            }

            st.greedy_fill(rng, tilt);
            st.local_search(rng, true);

            // BLS loop per restart: 400 breakout iterations
            int L = 2;
            int no_imp = 0;
            long long run_best = st.obj;
            vector<int> run_best_sol = st.sol;

            auto check_record = [&]() {
                if (st.obj > run_best) {
                    run_best = st.obj;
                    run_best_sol = st.sol;
                    no_imp = 0;
                    L = 1;
                }
                if (st.obj > local_best) local_best = st.obj;
                long long gb = global_best.load(memory_order_relaxed);
                if (st.obj > gb) {
                    #pragma omp critical
                    {
                        if (st.obj > global_best.load()) {
                            long long vo = 0, va[MAX_K];
                            if (G.verify_is(st.sol, vo, va) && vo == st.obj) {
                                global_best.store(vo);
                                global_best_sol = st.sol;
                                for (int c = 0; c < G.K; ++c) global_best_a[c] = va[c];
                                double dt = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
                                printf("[BLS t=%.2fs tid=%d] NEW BEST obj=%lld (a=[", dt, tid, vo);
                                for (int c = 0; c < G.K; ++c) printf("%lld%s", va[c], (c + 1 < G.K) ? "," : "");
                                printf("], |sol|=%zu)\n", st.sol.size());
                                fflush(stdout);
                                // Save immediately to out_path
                                ofstream out(out_path);
                                out << vo << "\n";
                                for (int c = 0; c < G.K; ++c) out << va[c] << (c + 1 < G.K ? " " : "\n");
                                out << st.sol.size() << "\n";
                                for (size_t i = 0; i < st.sol.size(); ++i)
                                    out << st.sol[i] << (i + 1 < st.sol.size() ? " " : "\n");
                                out.flush();
                                if (vo >= target_obj) {
                                    printf("[BLS] *** TARGET %lld REACHED (%lld)!! ***\n", target_obj, vo);
                                    fflush(stdout);
                                    // Don't immediately kill if we want to polish slightly higher for 3 more seconds? No, stop fast or keep going?
                                    // Stop immediately once target beaten so Python verifier certifies right away!
                                    stop_flag.store(true, memory_order_relaxed);
                                }
                            } else {
                                cerr << "ERROR: verification failed inside BLS!\n";
                                exit(2);
                            }
                        }
                    }
                }
            };

            check_record();

            int max_bls = (G.N <= 1000) ? 500 : 300;
            for (int iter = 1; iter <= max_bls && !stop_flag.load(memory_order_relaxed); ++iter) {
                bls_steps++;
                // Check wall clock periodically
                if ((iter & 31) == 0) {
                    double elapsed2 = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
                    if (elapsed2 >= time_limit) { stop_flag.store(true, memory_order_relaxed); break; }
                }

                // Periodically unlock seed vertices in mode 2 / 0; never unlock in mode 1
                // Directed / random breakout perturbation of strength L
                double ptilt[MAX_K];
                for (int c = 0; c < G.K; ++c) ptilt[c] = 1.0;
                if (iter % 17 == 0) {
                    int boost_c = (int)(rng() % G.K);
                    ptilt[boost_c] = 1.6;
                }

                bool strong_kick = (no_imp > 35 && (rng() % 3 == 0));
                int k_moves = strong_kick ? min(14, max(4, L + 3)) : L;
                for (int m = 0; m < k_moves; ++m) {
                    // Pick a candidate v not in sol with small tightness (1 or 2) and non-tabu, or random
                    int pick = -1;
                    long long best_sc = -1e15;
                    int samples = (G.N <= 1000) ? 60 : 90;
                    for (int s = 0; s < samples; ++s) {
                        int v = (int)(rng() % G.N);
                        if (st.in_sol[v] || st.banned[v]) continue;
                        if (!strong_kick && st.tabu_until[v] > iter) continue;
                        // Ensure no locked neighbor
                        bool hits_lock = false;
                        if (seed_mode == 1) {
                            for (int nb : G.adj[v]) if (st.in_sol[nb] && st.locked[nb]) { hits_lock = true; break; }
                            if (hits_lock) continue;
                        }
                        // Compute exact net gain of force-inserting v
                        long long dg = G.delta_add(st.a, G.grp[v], G.wt[v]);
                        long long loss = 0;
                        for (int nb : G.adj[v]) {
                            if (st.in_sol[nb]) {
                                loss += -G.delta_rem(st.a, G.grp[nb], G.wt[nb]);
                            }
                        }
                        long long sc = (long long)((double)dg * ptilt[G.grp[v]]) - loss - (long long)(st.freq[v] / 8);
                        if (sc > best_sc) {
                            best_sc = sc;
                            pick = v;
                        }
                    }
                    if (pick >= 0) {
                        st.force_insert(pick, iter, 7, rng, ptilt);
                    }
                }

                st.local_search(rng, (no_imp > 15));
                long long prev_rb = run_best;
                check_record();
                if (run_best == prev_rb) {
                    no_imp++;
                    L = min(10, 1 + no_imp / 12);
                }
            }

            if (tid == 0) {
                double since_rep = chrono::duration<double>(chrono::steady_clock::now() - last_report).count();
                if (since_rep >= 15.0) {
                    double dt = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
                    printf("[BLS progress t=%.1fs] global_best=%lld (t0 restarts=%lld steps=%lld)\n",
                           dt, global_best.load(), restarts, bls_steps);
                    fflush(stdout);
                    last_report = chrono::steady_clock::now();
                }
            }
        }
    }

    double total_dt = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
    printf("[BLS DONE t=%.2fs] final_best=%lld a=[", total_dt, global_best.load());
    for (int c = 0; c < G.K; ++c) printf("%lld%s", global_best_a[c], (c + 1 < G.K) ? "," : "");
    printf("]\n");
    fflush(stdout);
    return 0;
}
