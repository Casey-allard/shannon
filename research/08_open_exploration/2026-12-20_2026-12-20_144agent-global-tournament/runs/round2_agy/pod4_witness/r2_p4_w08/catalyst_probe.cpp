// Fast multi-start SA / greedy / local-search probe for strong-product
// catalyst lifts C_7^a x C_7^b (a+b=8) with H in {C_5, C_7, Cbar_7, C_9}.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static inline int lee_dist(int a, int b) {
    int d = a - b;
    if (d < 0) d = -d;
    return d <= 3 ? d : 7 - d;
}

static inline int cyc_dist(int a, int b, int n) {
    int d = a - b;
    if (d < 0) d = -d;
    return d <= n - d ? d : n - d;
}

struct Graph {
    int n;
    vector<vector<int>> adj;
    vector<uint64_t> mask;
    int words;
    void init(int n_) {
        n = n_;
        adj.assign(n, {});
        words = (n + 63) / 64;
        mask.assign((size_t)n * words, 0ULL);
    }
    void add_edge(int u, int v) {
        if (u == v) return;
        uint64_t bit = 1ULL << (v & 63);
        if (mask[(size_t)u * words + (v >> 6)] & bit) return;
        mask[(size_t)u * words + (v >> 6)] |= bit;
        mask[(size_t)v * words + (u >> 6)] |= 1ULL << (u & 63);
        adj[u].push_back(v);
        adj[v].push_back(u);
    }
};

// Build strong product C_7^a \boxtimes H
static Graph build_product(int a, int h_n, const vector<vector<int>>& h_adj_closed) {
    int c7n = 1;
    for (int i = 0; i < a; i++) c7n *= 7;
    Graph g;
    g.init(c7n * h_n);

    vector<int> pow7(a, 1);
    for (int i = a - 2; i >= 0; i--) pow7[i] = pow7[i + 1] * 7;

    // Precompute C_7^a closed neighborhood offsets
    vector<int> c_offsets;
    function<void(int, int)> gen = [&](int dim, int off) {
        if (dim == a) { c_offsets.push_back(off); return; }
        for (int s = -1; s <= 1; s++) gen(dim + 1, off + s * pow7[dim]);
    };
    // Safer: decode coords per vertex
    vector<array<int, 4>> coords(c7n);
    for (int u = 0; u < c7n; u++) {
        int x = u;
        for (int i = a - 1; i >= 0; i--) { coords[u][i] = x % 7; x /= 7; }
    }
    vector<vector<int>> c_nbrs(c7n);
    vector<int> dvec(a);
    for (int u = 0; u < c7n; u++) {
        function<void(int, int)> rec = [&](int dim, int idx) {
            if (dim == a) { c_nbrs[u].push_back(idx); return; }
            for (int s = -1; s <= 1; s++) {
                int nc = (coords[u][dim] + s + 7) % 7;
                rec(dim + 1, idx + nc * pow7[dim]);
            }
        };
        rec(0, 0);
    }
    for (int u = 0; u < c7n; u++) {
        for (int hu = 0; hu < h_n; hu++) {
            int gu = u * h_n + hu;
            for (int v : c_nbrs[u]) {
                for (int hv : h_adj_closed[hu]) {
                    int gv = v * h_n + hv;
                    if (gu < gv) g.add_edge(gu, gv);
                }
            }
        }
    }
    return g;
}

static vector<vector<int>> make_H_closed(const string& name) {
    int n = 0;
    vector<vector<int>> hc;
    if (name == "C5") {
        n = 5; hc.assign(n, {});
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (cyc_dist(i, j, n) <= 1) hc[i].push_back(j);
    } else if (name == "C7") {
        n = 7; hc.assign(n, {});
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (cyc_dist(i, j, n) <= 1) hc[i].push_back(j);
    } else if (name == "Cbar7") {
        n = 7; hc.assign(n, {});
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (i == j || cyc_dist(i, j, n) >= 2) hc[i].push_back(j);
    } else if (name == "C9") {
        n = 9; hc.assign(n, {});
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (cyc_dist(i, j, n) <= 1) hc[i].push_back(j);
    } else if (name == "Cbar9") {
        n = 9; hc.assign(n, {});
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (i == j || cyc_dist(i, j, n) >= 2) hc[i].push_back(j);
    } else if (name == "C11") {
        n = 11; hc.assign(n, {});
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (cyc_dist(i, j, n) <= 1) hc[i].push_back(j);
    }
    return hc;
}

// Fast weighted 1-for-k / SA MIS solver (returns best independent set & weight)
struct SAResult {
    long long best_w;
    int best_sz;
    vector<int> best_set;
};

static SAResult solve_wmis(const Graph& g, const vector<long long>& w, int restarts, int steps_per_restart, uint64_t seed) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    int n = g.n;
    SAResult res{ -1, 0, {} };

    vector<int> in_set(n, 0);
    vector<int> conflict_cnt(n, 0);
    vector<int> order(n);
    iota(order.begin(), order.end(), 0);

    // Track 0-conflict non-set (free) vertices and 1-conflict non-set vertices (for fast 1-for-k swaps)
    vector<int> free_list, pos_free(n, -1);
    auto add_free = [&](int v) {
        if (pos_free[v] == -1 && !in_set[v] && conflict_cnt[v] == 0) {
            pos_free[v] = (int)free_list.size();
            free_list.push_back(v);
        }
    };
    auto rem_free = [&](int v) {
        int p = pos_free[v];
        if (p != -1) {
            int last = free_list.back();
            free_list[p] = last;
            pos_free[last] = p;
            free_list.pop_back();
            pos_free[v] = -1;
        }
    };

    vector<int> in_list, pos_in(n, -1);
    auto add_vertex = [&](int v, long long& cur_w) {
        in_set[v] = 1;
        pos_in[v] = (int)in_list.size();
        in_list.push_back(v);
        cur_w += w[v];
        rem_free(v);
        for (int u : g.adj[v]) {
            if (conflict_cnt[u] == 0) rem_free(u);
            conflict_cnt[u]++;
        }
    };
    auto rem_vertex = [&](int v, long long& cur_w) {
        in_set[v] = 0;
        int p = pos_in[v];
        int last = in_list.back();
        in_list[p] = last;
        pos_in[last] = p;
        in_list.pop_back();
        pos_in[v] = -1;
        cur_w -= w[v];
        for (int u : g.adj[v]) {
            conflict_cnt[u]--;
            if (conflict_cnt[u] == 0 && !in_set[u]) add_free(u);
        }
        if (conflict_cnt[v] == 0) add_free(v);
    };

    // Penalty-based SA: state is ANY subset, or force-add v and remove its conflicts!
    // Force-add (tight/independent-set-maintaining) SA is MUCH faster for strong products.
    vector<int> to_remove;
    to_remove.reserve(64);
    vector<int> candidates;
    candidates.reserve(64);

    for (int r = 0; r < restarts; r++) {
        fill(in_set.begin(), in_set.end(), 0);
        fill(conflict_cnt.begin(), conflict_cnt.end(), 0);
        fill(pos_free.begin(), pos_free.end(), -1);
        fill(pos_in.begin(), pos_in.end(), -1);
        free_list.clear();
        in_list.clear();
        for (int i = 0; i < n; i++) add_free(i);
        long long cur_w = 0;

        // Randomized greedy init
        shuffle(order.begin(), order.end(), rng);
        for (int v : order) {
            if (conflict_cnt[v] == 0) add_vertex(v, cur_w);
        }

        double max_w = 1.0;
        for (int i = 0; i < n; i++) max_w = max(max_w, (double)w[i]);
        double T0 = 1.5 * max_w, T1 = 0.05 * max_w;

        for (int step = 0; step < steps_per_restart; step++) {
            double frac = (double)step / max(1, steps_per_restart - 1);
            double T = T0 * pow(T1 / T0, frac);

            if (!free_list.empty()) {
                // Greedily pick best free vertex
                int bv = free_list[0];
                for (int v : free_list) if (w[v] > w[bv]) bv = v;
                add_vertex(bv, cur_w);
                continue;
            }

            // Pick a random non-set vertex v with small conflict count (or completely random)
            int v = (int)(rng() % n);
            if (in_set[v]) continue;
            // Try force-insert v: remove all conflicting in_set neighbors, then greedily fill freed vertices!
            if (conflict_cnt[v] > 4 && u01(rng) > 0.15) continue;

            to_remove.clear();
            long long loss = 0;
            for (int u : g.adj[v]) {
                if (in_set[u]) {
                    to_remove.push_back(u);
                    loss += w[u];
                }
            }
            long long delta = w[v] - loss;
            if (delta >= 0 || u01(rng) < exp((double)delta / T)) {
                for (int u : to_remove) rem_vertex(u, cur_w);
                add_vertex(v, cur_w);
                while (!free_list.empty()) {
                    // Pick random-tied max weight free
                    long long best_fw = -1;
                    int chosen = free_list[0];
                    int cnt = 0;
                    for (int fv : free_list) {
                        if (w[fv] > best_fw) { best_fw = w[fv]; chosen = fv; cnt = 1; }
                        else if (w[fv] == best_fw && (int)(rng() % (++cnt)) == 0) { chosen = fv; }
                    }
                    add_vertex(chosen, cur_w);
                }
                if (cur_w > res.best_w) {
                    res.best_w = cur_w;
                    res.best_sz = (int)in_list.size();
                    res.best_set = in_list;
                }
            }
        }
        // Final check
        if (cur_w > res.best_w) {
            res.best_w = cur_w;
            res.best_sz = (int)in_list.size();
            res.best_set = in_list;
        }
    }
    return res;
}

static bool verify_is(const Graph& g, const vector<int>& s) {
    vector<int> mark(g.n, 0);
    for (int v : s) {
        if (v < 0 || v >= g.n || mark[v]) return false;
        mark[v] = 1;
    }
    for (int v : s) {
        for (int u : g.adj[v]) if (mark[u]) return false;
    }
    return true;
}

int main(int argc, char** argv) {
    // Part 1: Max unweighted alpha of key catalyst products
    vector<tuple<int, string, int, int>> tests = {
        {2, "C5", 20, 40000},
        {2, "C7", 20, 40000},
        {2, "Cbar7", 20, 40000},
        {2, "C9", 20, 40000},
        {2, "Cbar9", 20, 40000},
        {3, "C5", 20, 120000},
        {3, "Cbar7", 20, 150000},
        {3, "C9", 10, 150000},
    };
    cout << "=== Unweighted alpha lower bounds ===\n";
    for (auto& [a, hname, rst, stp] : tests) {
        auto hc = make_H_closed(hname);
        int hn = (int)hc.size();
        Graph g = build_product(a, hn, hc);
        vector<long long> w(g.n, 1);
        auto r = solve_wmis(g, w, rst, stp, 12345ULL + a * 100 + hn);
        bool ok = verify_is(g, r.best_set);
        vector<int> cnt(hn, 0);
        for (int v : r.best_set) cnt[v % hn]++;
        cout << "C7^" << a << " x " << hname << " (n=" << g.n << "): alpha>=" << r.best_sz
             << " ok=" << ok << " counts=[";
        for (int i = 0; i < hn; i++) cout << (i ? "," : "") << cnt[i];
        cout << "]\n";
    }

    // Part 2: Weighted C_7^3 x Cbar_7 against d6_stage25_1118_cycle2 c0=[207,147,205,134,131,212,82]
    // and d6_stage25_1118 c0=[202,149,198,141,134,199,95]
    // and seed_d6_1109 c5=[19,40,327,8,359,8,348]
    cout << "\n=== Weighted C_7^3 x Cbar_7 vs d=6 records (target >= 12144) ===\n";
    {
        auto hc = make_H_closed("Cbar7");
        Graph g = build_product(3, 7, hc);
        vector<pair<string, vector<long long>>> profs = {
            {"1118_c0", {202,149,198,141,134,199,95}},
            {"1118cy2_c0", {207,147,205,134,131,212,82}},
            {"1109_c5", {19,40,327,8,359,8,348}},
        };
        for (auto& [pname, p] : profs) {
            vector<long long> w(g.n);
            for (int v = 0; v < g.n; v++) w[v] = p[v % 7];
            auto r = solve_wmis(g, w, 25, 180000, 999111ULL + p[0]);
            vector<int> cnt(7, 0);
            for (int v : r.best_set) cnt[v % 7]++;
            cout << "  " << pname << ": score=" << r.best_w << " |S|=" << r.best_sz
                 << " ok=" << verify_is(g, r.best_set) << " cnt=[";
            for (int i = 0; i < 7; i++) cout << (i ? "," : "") << cnt[i];
            cout << "]\n";
        }
    }

    // Part 3: Weighted C_7^2 x Cbar_7 vs seed_d7_3686 c5=[375,726,375,387,714,375,734]
    cout << "\n=== Weighted C_7^2 x Cbar_7 vs d=7 3686 slices (target >= 12144) ===\n";
    {
        auto hc = make_H_closed("Cbar7");
        Graph g = build_product(2, 7, hc);
        vector<pair<string, vector<long long>>> profs = {
            {"3686_c5", {375,726,375,387,714,375,734}},
            {"3686_c6", {383,714,387,375,726,375,726}},
        };
        for (auto& [pname, p] : profs) {
            vector<long long> w(g.n);
            for (int v = 0; v < g.n; v++) w[v] = p[v % 7];
            auto r = solve_wmis(g, w, 40, 60000, 777222ULL + p[0]);
            vector<int> cnt(7, 0);
            for (int v : r.best_set) cnt[v % 7]++;
            cout << "  " << pname << ": score=" << r.best_w << " |S|=" << r.best_sz
                 << " ok=" << verify_is(g, r.best_set) << " cnt=[";
            for (int i = 0; i < 7; i++) cout << (i ? "," : "") << cnt[i];
            cout << "]\n";
        }
    }

    // Part 4: Weighted C_7^3 x C_5 with 12143's W sizes [26, 341, 8, 359, 8]
    // and check for S70+ or better (s2+s4-s3) ratios!
    cout << "\n=== Weighted C_7^3 x C_5 vs 12143 W=[26,341,8,359,8] and variations ===\n";
    {
        auto hc = make_H_closed("C5");
        Graph g = build_product(3, 5, hc);
        vector<pair<string, vector<long long>>> profs = {
            {"W_12143", {26, 341, 8, 359, 8}},
            {"W_362_5", {26, 341, 5, 362, 5}},
            {"W_355_12", {26, 341, 12, 355, 12}},
            {"W_350_17", {26, 341, 17, 350, 17}},
            {"W_skew_surplus", {100, 100, 102, 99, 102}},
            {"W_sym_360", {10, 357, 10, 357, 10}},
            {"W_11", {0, 100, 101, 0, 101}},
            {"W_asym1", {5, 362, 5, 362, 5}},
            {"W_max_s2s4ms3", {0, 0, 100, 99, 100}},
        };
        for (auto& [pname, p] : profs) {
            vector<long long> w(g.n);
            for (int v = 0; v < g.n; v++) w[v] = p[v % 5];
            auto r = solve_wmis(g, w, 30, 180000, 555333ULL + p[2] * 31 + p[3]);
            vector<int> cnt(5, 0);
            for (int v : r.best_set) cnt[v % 5]++;
            cout << "  " << pname << ": score=" << r.best_w << " |S|=" << r.best_sz
                 << " ok=" << verify_is(g, r.best_set) << " cnt=[";
            for (int i = 0; i < 5; i++) cout << (i ? "," : "") << cnt[i];
            cout << "] s2+s4-s3=" << (cnt[2] + cnt[4] - cnt[3]) << " s1+s3=" << (cnt[1] + cnt[3]) << "\n";
        }
    }
    return 0;
}
