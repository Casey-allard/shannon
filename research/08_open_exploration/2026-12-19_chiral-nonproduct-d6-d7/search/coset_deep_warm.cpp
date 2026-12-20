#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

// Fast CSR + O(1)-tightness-list ILS + Exhaustive (2, >=3) Swap Solver for A2GR graphs
struct FastGraph {
    int M = 0;
    std::vector<int> weights;
    std::vector<uint32_t> reps;
    std::vector<std::vector<int>> adj;
};

static bool load_a2gr_csr(const std::string& path, FastGraph& g) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    char magic[4];
    in.read(magic, 4);
    int32_t hdr[6];
    in.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    g.M = hdr[5];
    uint64_t edge_cnt, total_wt;
    in.read(reinterpret_cast<char*>(&edge_cnt), sizeof(edge_cnt));
    in.read(reinterpret_cast<char*>(&total_wt), sizeof(total_wt));
    g.weights.resize(g.M);
    g.reps.resize(g.M);
    in.read(reinterpret_cast<char*>(g.weights.data()), g.M * sizeof(int32_t));
    in.read(reinterpret_cast<char*>(g.reps.data()), g.M * sizeof(uint32_t));
    g.adj.assign(g.M, {});
    for (int a = 0; a < g.M; ++a) {
        int32_t deg = 0;
        in.read(reinterpret_cast<char*>(&deg), sizeof(deg));
        if (deg > 0) {
            std::vector<int32_t> nbrs(deg);
            in.read(reinterpret_cast<char*>(nbrs.data()), deg * sizeof(int32_t));
            for (int32_t b : nbrs) {
                g.adj[a].push_back(b);
                g.adj[b].push_back(a);
            }
        }
    }
    return true;
}

struct SolverState {
    const FastGraph& g;
    std::vector<uint8_t> in_sol;
    std::vector<int> tight;
    std::vector<int> sol;
    std::vector<int> free_list;
    std::vector<int> free_pos;
    std::vector<int> one_list;
    std::vector<int> one_pos;
    int cur_wt = 0;

    explicit SolverState(const FastGraph& gr)
        : g(gr),
          in_sol(gr.M, 0),
          tight(gr.M, 0),
          free_pos(gr.M, -1),
          one_pos(gr.M, -1) {
        free_list.reserve(gr.M);
        for (int i = 0; i < gr.M; ++i) {
            free_pos[i] = (int)free_list.size();
            free_list.push_back(i);
        }
        one_list.reserve(gr.M);
        sol.reserve(512);
    }

    void reset() {
        std::fill(in_sol.begin(), in_sol.end(), 0);
        std::fill(tight.begin(), tight.end(), 0);
        sol.clear();
        free_list.clear();
        one_list.clear();
        std::fill(one_pos.begin(), one_pos.end(), -1);
        for (int i = 0; i < g.M; ++i) {
            free_pos[i] = i;
            free_list.push_back(i);
        }
        cur_wt = 0;
    }

    inline void list_add(std::vector<int>& lst, std::vector<int>& pos, int v) {
        if (pos[v] != -1) return;
        pos[v] = (int)lst.size();
        lst.push_back(v);
    }

    inline void list_rem(std::vector<int>& lst, std::vector<int>& pos, int v) {
        int p = pos[v];
        if (p == -1) return;
        int last = lst.back();
        lst[p] = last;
        pos[last] = p;
        lst.pop_back();
        pos[v] = -1;
    }

    inline void update_bucket(int v, int old_t, int new_t) {
        if (in_sol[v]) return;
        if (old_t == 0) list_rem(free_list, free_pos, v);
        else if (old_t == 1) list_rem(one_list, one_pos, v);
        if (new_t == 0) list_add(free_list, free_pos, v);
        else if (new_t == 1) list_add(one_list, one_pos, v);
    }

    void add_v(int u) {
        in_sol[u] = 1;
        list_rem(free_list, free_pos, u);
        list_rem(one_list, one_pos, u);
        sol.push_back(u);
        cur_wt += g.weights[u];
        for (int v : g.adj[u]) {
            int ot = tight[v];
            tight[v] = ot + 1;
            update_bucket(v, ot, ot + 1);
        }
    }

    void rem_v(int u) {
        in_sol[u] = 0;
        cur_wt -= g.weights[u];
        for (size_t i = 0; i < sol.size(); ++i) {
            if (sol[i] == u) {
                sol[i] = sol.back();
                sol.pop_back();
                break;
            }
        }
        if (tight[u] == 0) list_add(free_list, free_pos, u);
        else if (tight[u] == 1) list_add(one_list, one_pos, u);
        for (int v : g.adj[u]) {
            int ot = tight[v];
            tight[v] = ot - 1;
            update_bucket(v, ot, ot - 1);
        }
    }

    void fill_maximal(std::mt19937_64& rng, bool greedy) {
        while (!free_list.empty()) {
            int pick;
            if (greedy && free_list.size() > 1) {
                int best = free_list[rng() % free_list.size()];
                int tries = std::min((int)free_list.size(), 8);
                for (int t = 1; t < tries; ++t) {
                    int cv = free_list[rng() % free_list.size()];
                    // Favor higher weight & lower degree
                    if (g.weights[cv] > g.weights[best] ||
                        (g.weights[cv] == g.weights[best] && g.adj[cv].size() < g.adj[best].size()))
                        best = cv;
                }
                pick = best;
            } else {
                pick = free_list[rng() % free_list.size()];
            }
            add_v(pick);
        }
    }
};

// Exhaustive small-pool exact MWIS (pool <= 32 vertices)
static void exact_pool_mwis(const FastGraph& g, const std::vector<int>& pool,
                            std::vector<int>& best_pick, int& best_wt) {
    int n = (int)pool.size();
    best_wt = 0;
    best_pick.clear();
    if (n == 0) return;
    if (n > 28) {
        // Fallback greedy on oversized pool
        std::vector<int> cur;
        int wt = 0;
        for (int u : pool) {
            bool ok = true;
            for (int v : cur) {
                if (std::binary_search(g.adj[u].begin(), g.adj[u].end(), v)) { ok = false; break; }
            }
            if (ok) { cur.push_back(u); wt += g.weights[u]; }
        }
        best_wt = wt;
        best_pick = std::move(cur);
        return;
    }
    std::vector<uint32_t> mask(n, 0);
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (std::binary_search(g.adj[pool[i]].begin(), g.adj[pool[i]].end(), pool[j])) {
                mask[i] |= (1U << j);
                mask[j] |= (1U << i);
            }
        }
    }
    auto dfs = [&](auto& self, int idx, uint32_t blocked, int cur_w, uint32_t chosen,
                   int rem_w, uint32_t& best_mask) -> void {
        if (cur_w > best_wt) {
            best_wt = cur_w;
            best_mask = chosen;
        }
        if (idx >= n || cur_w + rem_w <= best_wt) return;
        int w_i = g.weights[pool[idx]];
        int next_rem = rem_w - w_i;
        if (!((blocked >> idx) & 1U)) {
            self(self, idx + 1, blocked | mask[idx], cur_w + w_i, chosen | (1U << idx), next_rem, best_mask);
        }
        self(self, idx + 1, blocked, cur_w, chosen, next_rem, best_mask);
    };
    int tot_rem = 0;
    for (int u : pool) tot_rem += g.weights[u];
    uint32_t best_mask = 0;
    dfs(dfs, 0, 0, 0, 0, tot_rem, best_mask);
    for (int i = 0; i < n; ++i) {
        if ((best_mask >> i) & 1U) best_pick.push_back(pool[i]);
    }
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: coset_deep <graph.a2gr> <iters> <seed> <out_reps.txt> [threads=10]\n";
        return 1;
    }
    std::string gpath = argv[1];
    int iters = std::stoi(argv[2]);
    uint64_t seed = std::stoull(argv[3]);
    std::string out_reps = argv[4];
    int threads = (argc > 5) ? std::min(10, std::stoi(argv[5])) : 10;
    omp_set_num_threads(threads);
    std::vector<int> initial;
    if(argc > 6){ std::ifstream fi(argv[6]); int v; while(fi>>v) initial.push_back(v); }

    FastGraph g;
    if (!load_a2gr_csr(gpath, g)) return 1;
    for (int a = 0; a < g.M; ++a) std::sort(g.adj[a].begin(), g.adj[a].end());

    int global_best_wt = 0;
    std::vector<int> global_best_sol;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed + 0x9e3779b97f4a7c15ULL * (uint64_t)(tid + 1));
        SolverState st(g);
        if(!initial.empty()) { for(int v:initial) st.add_v(v); st.fill_maximal(rng, true); }
        else st.fill_maximal(rng, true);
        int local_best_wt = st.cur_wt;
        std::vector<int> local_best_sol = st.sol;

        std::vector<int> two_tight_cnt(g.M, 0);
        std::vector<int> blocker_map(g.M, -1);

        for (int it = 0; it < iters; ++it) {
            // 1. Exhaustive (1, >=2) plateau/improving walk
            for (int step = 0; step < 256 && !st.one_list.empty(); ++step) {
                int cand = st.one_list[rng() % st.one_list.size()];
                int blocker = -1;
                for (int u : g.adj[cand]) {
                    if (st.in_sol[u]) { blocker = u; break; }
                }
                if (blocker == -1) break;
                int old_wt = st.cur_wt;
                std::vector<int> snap = st.sol;
                st.rem_v(blocker);
                st.add_v(cand);
                st.fill_maximal(rng, true);
                if (st.cur_wt > local_best_wt) {
                    local_best_wt = st.cur_wt;
                    local_best_sol = st.sol;
                } else if (st.cur_wt < old_wt && (rng() % 8 != 0)) {
                    st.reset();
                    for (int x : snap) st.add_v(x);
                }
            }

            // 2. Targeted (2, >=3) exact swap check on current solution!
            if ((it & 15) == 0 && st.sol.size() >= 2) {
                // Sample pairs or scan all pairs sharing a 2-tight vertex!
                std::vector<int> s_snap = st.sol;
                bool improved2 = false;
                // Find vertices with tight == 2 and their two blockers
                int ns = (int)s_snap.size();
                for (int idx_a = 0; idx_a < ns && !improved2; ++idx_a) {
                    int a = s_snap[idx_a];
                    // Temporarily remove a and see who becomes 1-tight!
                    st.rem_v(a);
                    // Now any v in one_list has unique remaining blocker b in st.sol!
                    // Count how many 1-tight vertices each b in st.sol has!
                    if (!st.one_list.empty()) {
                        std::vector<int> b_cands;
                        for (int v : st.one_list) {
                            for (int u : g.adj[v]) {
                                if (st.in_sol[u]) {
                                    if (two_tight_cnt[u] == 0) b_cands.push_back(u);
                                    two_tight_cnt[u]++;
                                    break;
                                }
                            }
                        }
                        for (int b : b_cands) {
                            int cnt = two_tight_cnt[b];
                            two_tight_cnt[b] = 0;
                            if (cnt >= 2 && !improved2) {
                                int rem_wt = g.weights[a] + g.weights[b];
                                st.rem_v(b);
                                int pool_wt = 0;
                                std::vector<int> pool_pick;
                                exact_pool_mwis(g, st.free_list, pool_pick, pool_wt);
                                if (pool_wt > rem_wt) {
                                    for (int p : pool_pick) st.add_v(p);
                                    if (st.cur_wt > local_best_wt) {
                                        local_best_wt = st.cur_wt;
                                        local_best_sol = st.sol;
                                    }
                                    improved2 = true;
                                } else {
                                    st.add_v(b);
                                }
                            }
                        }
                    }
                    if (!improved2) st.add_v(a);
                }
            }

            // 3. Perturb 2..5 elements & refill
            if ((it & 31) == 31) {
                st.reset();
                for (int x : local_best_sol) st.add_v(x);
            }
            int k_rem = std::min((int)st.sol.size(), 2 + (int)(rng() % 4));
            for (int t = 0; t < k_rem && !st.sol.empty(); ++t) {
                st.rem_v(st.sol[rng() % st.sol.size()]);
            }
            st.fill_maximal(rng, (rng() % 2 == 0));
            if (st.cur_wt > local_best_wt) {
                local_best_wt = st.cur_wt;
                local_best_sol = st.sol;
            }
        }

        #pragma omp critical
        {
            if (local_best_wt > global_best_wt) {
                global_best_wt = local_best_wt;
                global_best_sol = local_best_sol;
                std::cout << "[DEEP tid=" << tid << "] new_best=" << global_best_wt
                          << " (size=" << global_best_sol.size() << ")\n" << std::flush;
            }
        }
    }

    std::ofstream out(out_reps);
    for (int idx : global_best_sol) out << g.reps[idx] << "\n";
    std::cout << "DEEP_DONE M=" << g.M << " best_wt=" << global_best_wt
              << " num_selected=" << global_best_sol.size() << "\n";
    return 0;
}
