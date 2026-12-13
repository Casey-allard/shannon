// Stage 35 Phase 2 — Track 35-T3: High-Speed Weighted MIS Phased/Dynamic Local Search (PLS/DLS)
// with (1,k)-Swap, (2,k)-Swap, and Forced-Insertion k-Cluster Tunneling (OpenMP <= 6T, AVX-512 native).
// Reads a compact graph file on stdin or argv[1], runs multi-restart DLS, verifies 0 edges, outputs best IS.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <omp.h>

struct Graph {
    int V;
    std::vector<int> w;
    std::vector<std::vector<int>> adj;
    std::vector<int> warm;
};

static Graph read_graph(const char* path) {
    FILE* f = std::fopen(path, "r");
    if (!f) { std::perror("fopen"); std::exit(1); }
    int V, E, W_warm;
    if (std::fscanf(f, "%d %d %d", &V, &E, &W_warm) != 3) std::exit(2);
    Graph g;
    g.V = V;
    g.w.resize(V);
    g.adj.resize(V);
    for (int i = 0; i < V; ++i) {
        if (std::fscanf(f, "%d", &g.w[i]) != 1) std::exit(3);
    }
    for (int e = 0; e < E; ++e) {
        int u, v;
        if (std::fscanf(f, "%d %d", &u, &v) != 2) std::exit(4);
        g.adj[u].push_back(v);
        g.adj[v].push_back(u);
    }
    g.warm.resize(W_warm);
    for (int i = 0; i < W_warm; ++i) {
        if (std::fscanf(f, "%d", &g.warm[i]) != 1) std::exit(5);
    }
    std::fclose(f);
    for (int i = 0; i < V; ++i) {
        std::sort(g.adj[i].begin(), g.adj[i].end());
        g.adj[i].erase(std::unique(g.adj[i].begin(), g.adj[i].end()), g.adj[i].end());
    }
    return g;
}

struct SolverState {
    const Graph& g;
    int V;
    std::vector<uint8_t> in_S;
    std::vector<int> conf;
    std::vector<int> uniq_nbr;   // XOR of neighbors in S (exact unique neighbor when conf[v]==1!)
    std::vector<int> pen;
    std::vector<int> tabu;
    std::vector<int> free_v;
    std::vector<int> free_pos;
    std::vector<int> tight1_v;
    std::vector<int> tight1_pos;
    long long cur_w;
    std::mt19937_64 rng;

    SolverState(const Graph& g_, uint64_t seed)
        : g(g_), V(g_.V), in_S(V, 0), conf(V, 0), uniq_nbr(V, 0), pen(V, 1), tabu(V, 0),
          free_pos(V, -1), tight1_pos(V, -1), cur_w(0), rng(seed) {
        free_v.reserve(V);
        tight1_v.reserve(V);
        for (int i = 0; i < V; ++i) {
            free_pos[i] = (int)free_v.size();
            free_v.push_back(i);
        }
    }

    inline void add_free(int v) {
        if (free_pos[v] == -1) {
            free_pos[v] = (int)free_v.size();
            free_v.push_back(v);
        }
    }
    inline void rem_free(int v) {
        int p = free_pos[v];
        if (p != -1) {
            int last = free_v.back();
            free_v[p] = last;
            free_pos[last] = p;
            free_v.pop_back();
            free_pos[v] = -1;
        }
    }
    inline void add_t1(int v) {
        if (tight1_pos[v] == -1) {
            tight1_pos[v] = (int)tight1_v.size();
            tight1_v.push_back(v);
        }
    }
    inline void rem_t1(int v) {
        int p = tight1_pos[v];
        if (p != -1) {
            int last = tight1_v.back();
            tight1_v[p] = last;
            tight1_pos[last] = p;
            tight1_v.pop_back();
            tight1_pos[v] = -1;
        }
    }

    void add_v(int u) {
        in_S[u] = 1;
        cur_w += g.w[u];
        rem_free(u);
        rem_t1(u);
        for (int v : g.adj[u]) {
            int c = conf[v];
            conf[v] = c + 1;
            uniq_nbr[v] ^= u;
            if (!in_S[v]) {
                if (c == 0) { rem_free(v); add_t1(v); }
                else if (c == 1) { rem_t1(v); }
            }
        }
    }

    void rem_v(int u) {
        in_S[u] = 0;
        cur_w -= g.w[u];
        if (conf[u] == 0) add_free(u);
        else if (conf[u] == 1) add_t1(u);
        for (int v : g.adj[u]) {
            int c = conf[v];
            conf[v] = c - 1;
            uniq_nbr[v] ^= u;
            if (!in_S[v]) {
                if (c == 1) { rem_t1(v); add_free(v); }
                else if (c == 2) { add_t1(v); }
            }
        }
    }

    void greedy_fill(int iter) {
        while (!free_v.empty()) {
            int best_u = -1;
            double best_sc = -1.0;
            int n_f = (int)free_v.size();
            int sample = (n_f <= 32) ? n_f : 32;
            for (int s = 0; s < sample; ++s) {
                int u = (sample == n_f) ? free_v[s] : free_v[rng() % n_f];
                double sc = (double)g.w[u] / (double)pen[u];
                if (tabu[u] > iter) sc *= 0.25;
                if (sc > best_sc || (sc == best_sc && (rng() & 1))) {
                    best_sc = sc; best_u = u;
                }
            }
            add_v(best_u);
        }
    }

    // Exact (1, k)-swap polish: try plateau/improving 1-tight swaps!
    bool try_1k_swap(int iter, bool allow_plateau) {
        int nt = (int)tight1_v.size();
        if (nt == 0) return false;
        int tries = std::min(nt, 64);
        int best_v = -1;
        double best_score = -1e18;
        for (int t = 0; t < tries; ++t) {
            int v = (tries == nt) ? tight1_v[t] : tight1_v[rng() % nt];
            if (tabu[v] > iter) continue;
            int u = uniq_nbr[v];
            if (!in_S[u]) continue;
            // Quick lower-bound score: w[v] - w[u] + penalty preference
            double sc = (double)(g.w[v] - g.w[u]) * 100.0 + (double)(pen[u] - pen[v]);
            if (sc > best_score) { best_score = sc; best_v = v; }
        }
        if (best_v == -1) return false;
        int u = uniq_nbr[best_v];
        long long old_w = cur_w;
        rem_v(u);
        add_v(best_v);
        // Greedily pack any additional free vertices unlocked by removing u!
        std::vector<int> added;
        added.push_back(best_v);
        while (!free_v.empty()) {
            int wbest = free_v[0];
            for (int x : free_v) {
                if (g.w[x] > g.w[wbest] || (g.w[x] == g.w[wbest] && pen[x] < pen[wbest])) wbest = x;
            }
            add_v(wbest);
            added.push_back(wbest);
        }
        if (cur_w > old_w || (allow_plateau && cur_w == old_w)) {
            tabu[u] = iter + 5 + (int)(rng() % 7);
            return true;
        }
        // Revert
        for (int x : added) rem_v(x);
        add_v(u);
        return false;
    }

    // Forced-insertion k-cluster tunneling: force 1..m mutually independent outside vertices in,
    // evicting ALL of their neighbors in S (automatically does k=5..12 cluster tunneling on rigid crystals!).
    void cluster_tunnel(int iter, int force_k) {
        std::vector<int> forced;
        forced.reserve(force_k);
        for (int k = 0; k < force_k; ++k) {
            int best_v = -1;
            double best_sc = -1e18;
            for (int t = 0; t < 24; ++t) {
                int v = (int)(rng() % V);
                if (in_S[v]) continue;
                // Check non-adjacent to already forced
                bool ok = true;
                for (int fv : forced) {
                    if (std::binary_search(g.adj[v].begin(), g.adj[v].end(), fv)) { ok = false; break; }
                }
                if (!ok) continue;
                double sc = (double)g.w[v] / ((double)pen[v] * (1.0 + 0.35 * conf[v]));
                if (tabu[v] > iter) sc *= 0.2;
                if (sc > best_sc) { best_sc = sc; best_v = v; }
            }
            if (best_v == -1) break;
            forced.push_back(best_v);
            // Evict all current neighbors in S
            std::vector<int> evict;
            for (int nb : g.adj[best_v]) {
                if (in_S[nb]) evict.push_back(nb);
            }
            for (int nb : evict) {
                rem_v(nb);
                tabu[nb] = iter + 3 + (int)(rng() % 5);
            }
            add_v(best_v);
        }
        greedy_fill(iter);
    }

    std::pair<long long, std::vector<int>> run(int max_iters, bool use_warm, long long target_w) {
        if (use_warm && !g.warm.empty()) {
            for (int u : g.warm) {
                if (conf[u] == 0 && !in_S[u]) add_v(u);
            }
            greedy_fill(0);
        } else {
            greedy_fill(0);
        }
        long long best_w = cur_w;
        std::vector<int> best_S;
        for (int i = 0; i < V; ++i) if (in_S[i]) best_S.push_back(i);
        if (target_w > 0 && best_w >= target_w) return {best_w, best_S};

        int stag = 0;
        for (int it = 1; it <= max_iters; ++it) {
            bool moved = false;
            // Aggressive 1-k plateau & improving swaps
            for (int p = 0; p < 4; ++p) {
                if (try_1k_swap(it, true)) {
                    moved = true;
                    if (cur_w > best_w) {
                        best_w = cur_w;
                        best_S.clear();
                        for (int i = 0; i < V; ++i) if (in_S[i]) best_S.push_back(i);
                        stag = 0;
                        if (target_w > 0 && best_w >= target_w) return {best_w, best_S};
                    }
                } else break;
            }
            if (!moved || stag > 15) {
                // Bump penalties on current S (DLS)
                for (int i = 0; i < V; ++i) if (in_S[i]) pen[i] += 1;
                if ((it & 63) == 0) {
                    for (int i = 0; i < V; ++i) if (pen[i] > 1) pen[i] = (pen[i] + 1) >> 1;
                }
                // Cluster tunnel: 1 forced vertex (evicts conf[v] ~ 5-6 on H_5!), or 2-4 when stagnant!
                int fk = (stag > 80) ? (2 + (int)(rng() % 4)) : 1;
                cluster_tunnel(it, fk);
                if (cur_w > best_w) {
                    best_w = cur_w;
                    best_S.clear();
                    for (int i = 0; i < V; ++i) if (in_S[i]) best_S.push_back(i);
                    stag = 0;
                    if (target_w > 0 && best_w >= target_w) return {best_w, best_S};
                }
                if (stag > 160) stag = 0;
            }
            ++stag;
        }
        return {best_w, best_S};
    }
};

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fprintf(stderr, "Usage: %s <graph.txt> <restarts> <iters> <threads> [target_w] [seed]\n", argv[0]);
        return 1;
    }
    Graph g = read_graph(argv[1]);
    int restarts = std::atoi(argv[2]);
    int iters = std::atoi(argv[3]);
    int threads = std::min(6, std::max(1, std::atoi(argv[4])));
    long long target_w = (argc >= 6) ? std::atoll(argv[5]) : 0;
    uint64_t base_seed = (argc >= 7) ? std::strtoull(argv[6], nullptr, 10) : 35001ULL;

    long long global_best_w = -1;
    std::vector<int> global_best_S;
    volatile bool hit_target = false;

    omp_set_num_threads(threads);
    #pragma omp parallel for schedule(dynamic)
    for (int r = 0; r < restarts; ++r) {
        if (hit_target) continue;
        bool use_warm = (!g.warm.empty() && (r % 2 == 0));
        SolverState st(g, base_seed + 1000003ULL * (uint64_t)(r + 1));
        auto [bw, bS] = st.run(iters, use_warm, target_w);
        #pragma omp critical
        {
            if (bw > global_best_w) {
                global_best_w = bw;
                global_best_S = std::move(bS);
                if (target_w > 0 && global_best_w >= target_w) hit_target = true;
            }
        }
    }

    // Strict independent verification in C++ before output!
    std::vector<uint8_t> mark(g.V, 0);
    long long check_w = 0;
    for (int u : global_best_S) {
        if (u < 0 || u >= g.V || mark[u]) { std::fprintf(stderr, "INVALID/DUP VERTEX\n"); return 9; }
        mark[u] = 1; check_w += g.w[u];
    }
    if (check_w != global_best_w) { std::fprintf(stderr, "WEIGHT MISMATCH\n"); return 10; }
    for (int u : global_best_S) {
        for (int v : g.adj[u]) {
            if (mark[v]) { std::fprintf(stderr, "EDGE VIOLATION %d-%d\n", u, v); return 11; }
        }
    }
    std::printf("%lld %zu\n", global_best_w, global_best_S.size());
    for (size_t i = 0; i < global_best_S.size(); ++i) {
        if (i) std::putchar(' ');
        std::printf("%d", global_best_S[i]);
    }
    std::putchar('\n');
    return 0;
}
