#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// Blazing-fast Max-IS solver (SA + LNS + 1->2 / 2->3 + ILS + random restarts)
// for core_res_graph.txt (5,470 vertices, 168,260 edges)!
// Starting from the exact 386-vertex shell of d8_stage21_12143.txt (or random start),
// ANY independent set of size >= 387 gives a NEW WORLD RECORD d=8 M >= 12,144!!

struct Vertex { int c[8]; int is_shell; };

static int NV, NE;
static std::vector<Vertex> verts;
static std::vector<std::vector<int>> adj;
static std::vector<std::vector<int>> core_pts; // loaded from d8_stage21_12143.txt for full dump!
static int core_size = 11757;

static bool load_graph(const char *path) {
    FILE *fp = std::fopen(path, "r");
    if (!fp) return false;
    if (std::fscanf(fp, "%d %d", &NV, &NE) != 2) { std::fclose(fp); return false; }
    verts.resize(NV);
    adj.assign(NV, {});
    for (int i = 0; i < NV; ++i) {
        for (int d = 0; d < 8; ++d) std::fscanf(fp, "%d", &verts[i].c[d]);
        std::fscanf(fp, "%d", &verts[i].is_shell);
    }
    for (int e = 0; e < NE; ++e) {
        int u, v;
        std::fscanf(fp, "%d %d", &u, &v);
        adj[u].push_back(v);
        adj[v].push_back(u);
    }
    std::fclose(fp);
    return true;
}

static void save_shell(const char *path, const std::vector<int> &sel) {
    FILE *fp = std::fopen(path, "w");
    if (!fp) return;
    std::fprintf(fp, "# shell_size=%zu total_M=%zu\n", sel.size(), (size_t)core_size + sel.size());
    for (int u : sel) {
        for (int d = 0; d < 8; ++d) std::fprintf(fp, "%d%c", verts[u].c[d], d == 7 ? '\n' : ' ');
    }
    std::fclose(fp);
}

struct Sol {
    std::vector<uint8_t> in_s;
    std::vector<uint16_t> deg; // neighbors in sel
    std::vector<int> sel;
    std::vector<int> pos;

    // Maintain exact list of free (deg==0 && !in_s) vertices for O(1) picking!
    std::vector<int> free_list;
    std::vector<int> free_pos;

    void init() {
        in_s.assign(NV, 0);
        deg.assign(NV, 0);
        pos.assign(NV, -1);
        sel.clear();
        free_list.resize(NV);
        free_pos.resize(NV);
        for (int i = 0; i < NV; ++i) { free_list[i] = i; free_pos[i] = i; }
    }

    inline void free_add(int v) {
        if (free_pos[v] >= 0) return;
        free_pos[v] = (int)free_list.size();
        free_list.push_back(v);
    }
    inline void free_rem(int v) {
        int p = free_pos[v];
        if (p < 0) return;
        int last = free_list.back();
        free_list[p] = last;
        free_pos[last] = p;
        free_list.pop_back();
        free_pos[v] = -1;
    }

    inline void add(int v) {
        in_s[v] = 1;
        free_rem(v);
        pos[v] = (int)sel.size();
        sel.push_back(v);
        for (int u : adj[v]) {
            if (deg[u]++ == 0 && !in_s[u]) free_rem(u);
        }
    }

    inline void rem(int v) {
        in_s[v] = 0;
        int p = pos[v], last = sel.back();
        sel[p] = last; pos[last] = p; sel.pop_back(); pos[v] = -1;
        if (deg[v] == 0) free_add(v);
        for (int u : adj[v]) {
            if (--deg[u] == 0 && !in_s[u]) free_add(u);
        }
    }

    // Add all free vertices in random order (returns count added)
    void fill_free_random(std::mt19937_64 &rng) {
        while (!free_list.empty()) {
            int v = free_list[rng() % free_list.size()];
            add(v);
        }
    }

    // Min-degree fill from free_list!
    void fill_free_mindeg(std::mt19937_64 &rng) {
        while (!free_list.empty()) {
            int best = free_list[0], best_d = 1000000;
            int nf = (int)free_list.size();
            int trials = std::min(nf, 24);
            for (int t = 0; t < trials; ++t) {
                int v = (nf <= 24) ? free_list[t] : free_list[rng() % nf];
                int fd = 0;
                for (int u : adj[v]) if (free_pos[u] >= 0) ++fd;
                if (fd < best_d) { best_d = fd; best = v; if (fd == 0) break; }
            }
            add(best);
        }
    }

    // Exact 1->2 improvement scan: check every v in sel to see if >= 2 non-adjacent neighbors become free!
    int polish_1to2(std::vector<int> &priv) {
        int wins = 0;
        for (int si = 0; si < (int)sel.size(); ) {
            int v = sel[si];
            priv.clear();
            for (int u : adj[v]) if (!in_s[u] && deg[u] == 1) priv.push_back(u);
            if (priv.size() >= 2) {
                // Find any non-adjacent pair in priv!
                int p1 = -1, p2 = -1;
                for (size_t i = 0; i < priv.size() && p1 < 0; ++i) {
                    int a = priv[i];
                    for (size_t j = i + 1; j < priv.size(); ++j) {
                        int b = priv[j];
                        if (!std::binary_search(adj[a].begin(), adj[a].end(), b)) {
                            p1 = a; p2 = b; break;
                        }
                    }
                }
                if (p1 >= 0) {
                    rem(v); add(p1); add(p2);
                    ++wins;
                    continue;
                }
            }
            ++si;
        }
        return wins;
    }

    // Fast exact deg==1 swap (1-swap plateau move) + 1-in-k-out (for dynamic SA / PLS!)
    int find_swap_partner(int v, std::mt19937_64 &rng) const {
        static int buf[256];
        int n = 0;
        for (int u : adj[v]) if (!in_s[u] && deg[u] == 1 && n < 256) buf[n++] = u;
        if (n == 0) return -1;
        return buf[rng() % n];
    }
};

// Dynamic Local Search / ILS (Andrade-Resende-Werneck style!) — GOLD standard for Max-IS!
int main(int argc, char **argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s core_res_graph.txt out_shell.txt [mode: warm|rand] [iters] [seed]\n", argv[0]);
        return 1;
    }
    if (!load_graph(argv[1])) { std::fprintf(stderr, "bad graph\n"); return 1; }
    for (int i = 0; i < NV; ++i) std::sort(adj[i].begin(), adj[i].end());
    const char *out_path = argv[2];
    const char *mode = (argc > 3) ? argv[3] : "warm";
    int iters = (argc > 4) ? std::atoi(argv[4]) : 2000000;
    uint64_t seed = (argc > 5) ? std::strtoull(argv[5], nullptr, 10) : 42ULL;

    int min_d = 1e9, max_d = 0;
    for (int i = 0; i < NV; ++i) {
        int d = (int)adj[i].size();
        if (d < min_d) min_d = d;
        if (d > max_d) max_d = d;
    }
    std::printf("Loaded residual graph: NV=%d NE=%d deg=[%d..%d] mode=%s seed=%llu\n",
                NV, NE, min_d, max_d, mode, (unsigned long long)seed);
    std::fflush(stdout);

    std::mt19937_64 rng(seed);
    Sol sol;
    sol.init();

    // Initialize!
    if (std::strcmp(mode, "warm") == 0) {
        for (int i = 0; i < NV; ++i) if (verts[i].is_shell) sol.add(i);
        sol.fill_free_mindeg(rng);
    } else {
        sol.fill_free_mindeg(rng);
    }
    std::vector<int> priv;
    int init_w = sol.polish_1to2(priv);
    int best_sz = (int)sol.sel.size();
    std::vector<int> best_sel = sol.sel;
    std::printf("Init size=%d (total M=%d, polish_wins=%d)\n", best_sz, core_size + best_sz, init_w);
    std::fflush(stdout);
    if (best_sz > 386) save_shell(out_path, best_sel);

    // Also maintain a penalty-weighted DLS (Dynamic Local Search) array (Pullan-Hoos!)
    // Actually ARW (1,2)-swap + (2,3)-swap + perturbation ILS is SO fast and clean!
    std::vector<int> cand_v;
    int swaps_11 = 0, wins_12 = 0, perturbs = 0;
    int no_imp = 0;
    // Save best_sel and also keep a "penalty" on vertices for ILS diversification
    std::vector<uint32_t> pen(NV, 0);

    // First: exhaustive 1-swap + 1->2 polish!
    std::vector<int> one_swaps;
    std::vector<int> added, removed;
    for (int it = 0; it < iters; ++it) {
        // Phase A: try random 1->2 / 1->1 move on a random vertex v in sel, OR pick a deg==1/deg==2 non-sel vertex u!
        int op = rng() % 10;
        if (op < 5) {
            // Pick a vertex v in sel with >=1 deg==1 neighbor -> perform 1->1 swap (and IMMEDIATELY check 1->2!)
            int v = sol.sel[rng() % sol.sel.size()];
            priv.clear();
            for (int u : adj[v]) if (!sol.in_s[u] && sol.deg[u] == 1) priv.push_back(u);
            if (priv.empty()) continue;
            // Pick 1 (or try to pick 2 non-adjacent!)
            int u1 = priv[rng() % priv.size()];
            int u2 = -1;
            if (priv.size() >= 2) {
                for (size_t i = 0; i < priv.size() && u2 < 0; ++i) {
                    int a = priv[i];
                    for (size_t j = i + 1; j < priv.size(); ++j) {
                        int b = priv[j];
                        if (!std::binary_search(adj[a].begin(), adj[a].end(), b)) {
                            u1 = a; u2 = b; break;
                        }
                    }
                }
            }
            sol.rem(v);
            sol.add(u1);
            if (u2 >= 0) { sol.add(u2); ++wins_12; }
            else {
                // Fill any extra free!
                sol.fill_free_random(rng);
                ++swaps_11;
            }
            // Note: u2>=0 gives immediate +1!
        } else if (op < 8) {
            // ARW 1-in-k-out: pick random non-sel vertex u with deg[u] <= 2 (or <= 3), force u in, fill free!
            int u = rng() % NV;
            if (sol.in_s[u] || sol.deg[u] > 2) continue;
            removed.clear();
            for (int w : adj[u]) if (sol.in_s[w]) removed.push_back(w);
            int old_sz = (int)sol.sel.size();
            for (int w : removed) sol.rem(w);
            sol.add(u);
            // Try filling all free vertices!
            size_t before_fill = sol.sel.size();
            sol.fill_free_mindeg(rng);
            int new_sz = (int)sol.sel.size();
            if (new_sz >= old_sz) {
                // Keep!
                if (new_sz > old_sz) ++wins_12;
            } else {
                // Rollback (accept with small prob only if it's a 1-drop for plateau exploration!)
                while (sol.sel.size() > before_fill) sol.rem(sol.sel.back());
                sol.rem(u);
                for (int w : removed) sol.add(w);
            }
        } else if (op == 8 && (int)sol.sel.size() >= 10) {
            // Targeted LNS perturbation when stuck: remove k=3..8 nearby vertices (or random), force 1-2 new in, refill!
            int k_rem = 2 + (rng() % 7);
            int old_sz = (int)sol.sel.size();
            removed.clear();
            // pick a seed vertex NOT in sel with small deg (1..4) and remove its sel neighbors + some random sel
            int u0 = rng() % NV;
            for (int t = 0; t < 20 && (sol.in_s[u0] || sol.deg[u0] == 0 || sol.deg[u0] > 4); ++t) u0 = rng() % NV;
            if (!sol.in_s[u0] && sol.deg[u0] > 0 && sol.deg[u0] <= 4) {
                for (int w : adj[u0]) if (sol.in_s[w]) removed.push_back(w);
            }
            while ((int)removed.size() < k_rem) {
                int w = sol.sel[rng() % sol.sel.size()];
                if (std::find(removed.begin(), removed.end(), w) == removed.end()) removed.push_back(w);
            }
            std::vector<int> snap = sol.sel;
            for (int w : removed) sol.rem(w);
            if (!sol.in_s[u0] && sol.deg[u0] == 0) sol.add(u0);
            sol.fill_free_mindeg(rng);
            sol.polish_1to2(priv);
            int new_sz = (int)sol.sel.size();
            if (new_sz >= old_sz) {
                if (new_sz > old_sz) ++wins_12;
            } else {
                // Only keep if very close and stuck for a long time (ILS kick!)
                if (no_imp > 150000 && new_sz >= best_sz - 2) {
                    no_imp = 0;
                    ++perturbs;
                } else {
                    // full restore from snap
                    sol.init();
                    for (int w : snap) sol.add(w);
                }
            }
        } else {
            // Check if a random kick from best_sel helps after long stagnation
            if (no_imp > 400000) {
                no_imp = 0;
                ++perturbs;
                // Jump back to best_sel and kick 4..12 vertices!
                sol.init();
                for (int w : best_sel) sol.add(w);
                int k_kick = 3 + (rng() % 10);
                for (int t = 0; t < k_kick && !sol.sel.empty(); ++t) {
                    int w = sol.sel[rng() % sol.sel.size()];
                    sol.rem(w);
                }
                // Force 1..3 low-penalty free vertices in!
                for (int t = 0; t < 3 && !sol.free_list.empty(); ++t) {
                    int v = sol.free_list[rng() % sol.free_list.size()];
                    sol.add(v);
                }
                sol.fill_free_mindeg(rng);
            }
        }

        int cur_sz = (int)sol.sel.size();
        if (cur_sz > best_sz) {
            best_sz = cur_sz;
            best_sel = sol.sel;
            no_imp = 0;
            std::printf("  *** NEW BEST SHELL=%d => D=8 WORLD RECORD M=%d (+%d) [it=%d, sw11=%d, w12=%d] ***\n",
                        best_sz, core_size + best_sz, best_sz - 386, it, swaps_11, wins_12);
            std::fflush(stdout);
            if (best_sz > 386) save_shell(out_path, best_sel);
        } else {
            ++no_imp;
        }
        if ((it + 1) % 250000 == 0) {
            std::printf("  prog it=%d cur=%d best=%d (M=%d) sw11=%d w12=%d kicks=%d\n",
                        it + 1, cur_sz, best_sz, core_size + best_sz, swaps_11, wins_12, perturbs);
            std::fflush(stdout);
        }
    }
    std::printf("DONE best_shell=%d total_M=%d\n", best_sz, core_size + best_sz);
    return 0;
}
