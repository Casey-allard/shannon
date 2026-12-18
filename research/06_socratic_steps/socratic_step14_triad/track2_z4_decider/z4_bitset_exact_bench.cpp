// Step 14 Track 2 — Custom Bit-Parallel AVX-512 C++ Exact Max-IS Solver on Z4_H150_152_4D
// Combines:
//   1. 576-bit (9 x uint64_t) bitset operations (AVX-512 popcnt / tzcnt).
//   2. Tomita MCS / San Segundo BBMCX sequential clique-partition coloring + exact ReColor.
//   3. Exact Li-Jiang-Manya Infra-Chromatic MaxSAT (disjoint UNSAT soft-clause cores via bitset UP).
//   4. Exact incremental 8 3D-slabs + 76 2D-slabs + 344 1D-tubes propagation + weighted clique-cap slab bound!
//   5. Soundness self-test: MUST find a valid 26-IS on the known wit26 orbit BEFORE testing >= 27!

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <string>
#include <vector>

using namespace std;

static constexpr int NMAX = 566;
static constexpr int W = 9; // 9 * 64 = 576 >= 566

struct Bits {
    uint64_t w[W];
    inline void clear() { memset(w, 0, sizeof(w)); }
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void reset(int i) { w[i >> 6] &= ~(1ULL << (i & 63)); }
    inline bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1ULL; }
    inline bool empty() const {
        uint64_t x = 0;
        for (int i = 0; i < W; ++i) x |= w[i];
        return x == 0;
    }
    inline int popcount() const {
        int s = 0;
        for (int i = 0; i < W; ++i) s += __builtin_popcountll(w[i]);
        return s;
    }
    inline int first_bit() const {
        for (int i = 0; i < W; ++i)
            if (w[i]) return (i << 6) + __builtin_ctzll(w[i]);
        return -1;
    }
    inline int pop_first() {
        for (int i = 0; i < W; ++i) {
            if (w[i]) {
                int b = __builtin_ctzll(w[i]);
                w[i] &= w[i] - 1;
                return (i << 6) + b;
            }
        }
        return -1;
    }
    inline Bits operator&(const Bits &o) const {
        Bits r;
        for (int i = 0; i < W; ++i) r.w[i] = w[i] & o.w[i];
        return r;
    }
    inline Bits operator|(const Bits &o) const {
        Bits r;
        for (int i = 0; i < W; ++i) r.w[i] = w[i] | o.w[i];
        return r;
    }
    inline Bits andnot(const Bits &o) const {
        Bits r;
        for (int i = 0; i < W; ++i) r.w[i] = w[i] & ~o.w[i];
        return r;
    }
    inline void iand(const Bits &o) { for (int i = 0; i < W; ++i) w[i] &= o.w[i]; }
    inline void iandnot(const Bits &o) { for (int i = 0; i < W; ++i) w[i] &= ~o.w[i]; }
    inline void ior(const Bits &o) { for (int i = 0; i < W; ++i) w[i] |= o.w[i]; }
    inline bool intersects(const Bits &o) const {
        for (int i = 0; i < W; ++i) if (w[i] & o.w[i]) return true;
        return false;
    }
    inline bool subset_of(const Bits &o) const {
        for (int i = 0; i < W; ++i) if (w[i] & ~o.w[i]) return false;
        return true;
    }
};

struct Cut {
    int rhs;
    int max_c;
    vector<pair<int, int>> ents; // (u, coeff)
    Bits mask_ge[5]; // mask_ge[k] = vertices u with coeff >= k (for k = 1..4)
};

struct Instance {
    int n, m_edges, n_clq, n_orbs, n_s2, n_t1;
    Bits adj[NMAX];    // neighbors in G (conflicts!)
    Bits nonadj[NMAX]; // non-neighbors in G (excluding self)
    int deg[NMAX];
    vector<vector<int>> orbits;
    int s3_rhs[8];
    int s3_w[8][NMAX];
    Bits s3_mask_ge[8][5]; // vertices u with s3_w[s][u] >= k (k=1..4)
    vector<Cut> s2_cuts;
    vector<Cut> t1_cuts;
    // Per-vertex incident cut lists (cut_idx, coeff)
    vector<pair<int, int>> v_s2[NMAX];
    vector<pair<int, int>> v_t1[NMAX];
    vector<vector<int>> perms;
    // Order of vertices for coloring (descending deg in G -> largest cliques first!)
    int col_order[NMAX];
    int orig_to_pos[NMAX];
};

static Instance G_INST;

static void load_instance(const string &path) {
    ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open %s\n", path.c_str()); exit(1); }
    auto &I = G_INST;
    fin >> I.n >> I.m_edges >> I.n_clq >> I.n_orbs >> I.n_s2 >> I.n_t1;
    for (int i = 0; i < I.n; ++i) { I.adj[i].clear(); I.deg[i] = 0; }
    for (int e = 0; e < I.m_edges; ++e) {
        int u, v; fin >> u >> v;
        I.adj[u].set(v); I.adj[v].set(u);
        I.deg[u]++; I.deg[v]++;
    }
    Bits all_v; all_v.clear();
    for (int i = 0; i < I.n; ++i) all_v.set(i);
    for (int i = 0; i < I.n; ++i) {
        I.nonadj[i] = all_v.andnot(I.adj[i]);
        I.nonadj[i].reset(i);
    }
    // Skip maximal cliques in file (we do dynamic bitset coloring!)
    for (int c = 0; c < I.n_clq; ++c) {
        int sz, tmp; fin >> sz;
        for (int j = 0; j < sz; ++j) fin >> tmp;
    }
    I.orbits.resize(I.n_orbs);
    for (int k = 0; k < I.n_orbs; ++k) {
        int sz; fin >> sz;
        I.orbits[k].resize(sz);
        for (int j = 0; j < sz; ++j) fin >> I.orbits[k][j];
    }
    // 8 raw 3D-slabs
    for (int s = 0; s < 8; ++s) {
        fin >> I.s3_rhs[s];
        for (int k = 0; k < 5; ++k) I.s3_mask_ge[s][k].clear();
        for (int u = 0; u < I.n; ++u) {
            fin >> I.s3_w[s][u];
            for (int k = 1; k <= I.s3_w[s][u] && k < 5; ++k) I.s3_mask_ge[s][k].set(u);
        }
    }
    // 76 2D-slabs
    I.s2_cuts.resize(I.n_s2);
    for (int j = 0; j < I.n_s2; ++j) {
        auto &ct = I.s2_cuts[j];
        int sz; fin >> ct.rhs >> sz;
        ct.max_c = 0;
        for (int k = 0; k < 5; ++k) ct.mask_ge[k].clear();
        ct.ents.resize(sz);
        for (int t = 0; t < sz; ++t) {
            int u, c; fin >> u >> c;
            ct.ents[t] = {u, c};
            if (c > ct.max_c) ct.max_c = c;
            for (int k = 1; k <= c && k < 5; ++k) ct.mask_ge[k].set(u);
            I.v_s2[u].push_back({j, c});
        }
    }
    // 344 1D-tubes
    I.t1_cuts.resize(I.n_t1);
    for (int j = 0; j < I.n_t1; ++j) {
        auto &ct = I.t1_cuts[j];
        int sz; fin >> ct.rhs >> sz;
        ct.max_c = 0;
        for (int k = 0; k < 5; ++k) ct.mask_ge[k].clear();
        ct.ents.resize(sz);
        for (int t = 0; t < sz; ++t) {
            int u, c; fin >> u >> c;
            ct.ents[t] = {u, c};
            if (c > ct.max_c) ct.max_c = c;
            for (int k = 1; k <= c && k < 5; ++k) ct.mask_ge[k].set(u);
            I.v_t1[u].push_back({j, c});
        }
    }
    int np; fin >> np;
    I.perms.resize(np, vector<int>(I.n));
    for (int p = 0; p < np; ++p)
        for (int u = 0; u < I.n; ++u) fin >> I.perms[p][u];
}

struct SolverStats {
    uint64_t nodes = 0;
    uint64_t prune_color = 0;
    uint64_t prune_maxsat = 0;
    uint64_t prune_slab3 = 0;
    uint64_t prune_cut_infeas = 0;
};

struct BitsetSolver {
    const Instance &I;
    int target_total;
    bool use_recolor;
    bool use_maxsat;
    bool use_slabs;
    double time_limit;
    chrono::steady_clock::time_point t_start;
    bool timed_out = false;
    bool found = false;
    vector<int> solution;
    SolverStats stats;

    // Dynamic cut slacks (modified & restored during DFS!)
    int rem_s3[8];
    int rem_s2[100];
    int rem_t1[400];
    int cur_stack[64];

    BitsetSolver(const Instance &inst, int tgt, bool rc=true, bool ms=true, bool sl=true, double tlim=30.0)
        : I(inst), target_total(tgt), use_recolor(rc), use_maxsat(ms), use_slabs(sl), time_limit(tlim) {}

    // Check if adding vertex v is feasible wrt all cuts and update P_next!
    // Returns false if infeasible; otherwise saves delta? Actually we pass slacks by value or undo!
    // For speed, undo on stack!
    inline bool push_vertex_cuts(int v, Bits &P_next) {
        if (!use_slabs) return true;
        // 1. 3D slabs
        for (int s = 0; s < 8; ++s) {
            int r = rem_s3[s] - I.s3_w[s][v];
            if (r < 0) {
                for (int b = 0; b < s; ++b) rem_s3[b] += I.s3_w[b][v];
                stats.prune_cut_infeas++;
                return false;
            }
            rem_s3[s] = r;
        }
        // 2. 2D slabs
        const auto &vs2 = I.v_s2[v];
        for (size_t i = 0; i < vs2.size(); ++i) {
            int j = vs2[i].first, c = vs2[i].second;
            int r = rem_s2[j] - c;
            if (r < 0) {
                for (size_t b = 0; b < i; ++b) rem_s2[vs2[b].first] += vs2[b].second;
                for (int s = 0; s < 8; ++s) rem_s3[s] += I.s3_w[s][v];
                stats.prune_cut_infeas++;
                return false;
            }
            rem_s2[j] = r;
        }
        // 3. 1D tubes
        const auto &vt1 = I.v_t1[v];
        for (size_t i = 0; i < vt1.size(); ++i) {
            int j = vt1[i].first, c = vt1[i].second;
            int r = rem_t1[j] - c;
            if (r < 0) {
                for (size_t b = 0; b < i; ++b) rem_t1[vt1[b].first] += vt1[b].second;
                for (size_t b = 0; b < vs2.size(); ++b) rem_s2[vs2[b].first] += vs2[b].second;
                for (int s = 0; s < 8; ++s) rem_s3[s] += I.s3_w[s][v];
                stats.prune_cut_infeas++;
                return false;
            }
            rem_t1[j] = r;
        }
        // Propagate tight cuts onto P_next (1 bitset ANDNOT per tight cut!)
        for (int s = 0; s < 8; ++s) {
            if (rem_s3[s] < 4) P_next.iandnot(I.s3_mask_ge[s][rem_s3[s] + 1]);
        }
        for (auto [j, c] : vs2) {
            if (rem_s2[j] < I.s2_cuts[j].max_c) P_next.iandnot(I.s2_cuts[j].mask_ge[rem_s2[j] + 1]);
        }
        for (auto [j, c] : vt1) {
            if (rem_t1[j] < I.t1_cuts[j].max_c) P_next.iandnot(I.t1_cuts[j].mask_ge[rem_t1[j] + 1]);
        }
        return true;
    }

    inline void pop_vertex_cuts(int v) {
        if (!use_slabs) return;
        for (int s = 0; s < 8; ++s) rem_s3[s] += I.s3_w[s][v];
        for (auto [j, c] : I.v_s2[v]) rem_s2[j] += c;
        for (auto [j, c] : I.v_t1[v]) rem_t1[j] += c;
    }

    // Core Tomita/BBMCX sequential clique-partition coloring of P + ReColor + MaxSAT + Weighted Slab3 Bound!
    // Partition P into cliques K[0..n_col-1] of G (so each K[c] has <= 1 vertex in any IS).
    // Returns list of branching candidates (vertices placed in classes >= need-1 after ReColor/MaxSAT)
    // OR returns empty if PRUNED!
    // Wait: to be 100% EXACT with MaxSAT:
    //   1. First color ALL of P into cliques K[0..m-1] (using greedy clique-forming: pick v in Q, add Q & adj[v]!).
    //      Notice: Wait! In standard Tomita coloring of complement(G), we iterate vertices v of P in order and insert v
    //      into the FIRST clique K[c] where K[c] \subseteq adj[v]! That allows ReColor on-the-fly!
    //   2. Check weighted 3D-slab clique-cap bound on K[0..m-1]!
    //   3. If m >= need and use_maxsat: run exact disjoint UNSAT soft-clause core detection on K[0..m-1]
    //      to see if m - n_cores < need! (100% sound prune!)
    //   4. Otherwise, return the branching list (vertices in K[k_min..m-1], ordered from highest class down,
    //      where k_min = need - 1 when we haven't absorbed vertices via MaxSAT!).
    //      Even sharper: if we ONLY branch on vertices NOT in K[0..need-2], wait: ANY independent set of size >= need
    //      MUST contain at least one vertex outside K[0..need-2] (because K[0..need-2] is a union of need-1 cliques,
    //      so can hold at most need-1 independent vertices!!).
    //      So branching on u in B = P \ (K[0] U ... U K[need-2]) (deleting u from P after its branch!) is 100% EXACT!
    //      AND even better: if MaxSAT finds a subset of cliques + a vertex u in B that is UNSAT? We can ALSO check
    //      full-set MaxSAT on K[0..m-1] to prune the entire node BEFORE branching!
    void dfs(int depth, Bits P) {
        if (found || timed_out) return;
        stats.nodes++;
        if ((stats.nodes & 4095ULL) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t_start).count() >= time_limit) {
                timed_out = true;
                return;
            }
        }
        int need = target_total - depth;
        if (need <= 0) {
            found = true;
            solution.assign(cur_stack, cur_stack + depth);
            return;
        }
        int pcnt = P.popcount();
        if (pcnt < need) return;

        // Fast O(1) 3D-slab remaining budget check!
        if (use_slabs) {
            if (2 * rem_s3[0] + 2 * rem_s3[1] + 2 * rem_s3[2] + rem_s3[3] < 8 * need ||
                2 * rem_s3[4] + 2 * rem_s3[5] + 2 * rem_s3[6] + rem_s3[7] < 8 * need) {
                stats.prune_slab3++;
                return;
            }
        }

        // Order vertices of P? Simple fast pass: build clique cover K[0..m-1] using standard greedy-clique-first
        // (for each clique K[c], grow a MAXIMAL clique inside Q = remaining P! That makes cliques HUGE [size 8-15]
        // instead of tiny, giving WAY tighter coloring bounds on sparse-G / dense-complement-G!!).
        // WAIT A SECOND! Compare:
        //   Method 1 (clique-at-a-time): pick v in Q (say min-deg or first bit), K_c = {v}, cand = Q & adj[v];
        //      while cand: pick u in cand, K_c |= {u}, cand &= adj[u]!
        //   Method 2 (vertex-at-a-time + ReColor): iterate v in P, place in first K_c with K_c <= adj[v]; if c >= need-1, try ReColor!
        // Notice: Method 1 builds MUCH larger cliques first (so K[0..need-2] absorbs WAY MORE vertices of P!!),
        // AND for the leftover vertices after K[0..need-2], we can try ReColor into K[0..need-2]!!
        // HYBRID (BEST OF BOTH WORLDS!!):
        //   Build cliques K[0], K[1], ..., K[need-2] greedily (clique-at-a-time, picking max-degree-in-Q vertex
        //   or simply first bit to grow large cliques fast!), THEN for remaining Q, try ReColor to absorb vertices
        //   into K[0..need-2], THEN finish coloring remaining Q into K[need-1..m-1]!
        Bits K[64];
        int m = 0;
        Bits Q = P;
        int k_lim = need - 1;

        // Build up to k_lim large cliques greedily
        while (!Q.empty() && m < k_lim) {
            // Pick vertex v in Q: first bit (or best-of-few max deg in Q? Let's just use first bit — super fast!)
            int v = Q.pop_first();
            Bits kc; kc.clear(); kc.set(v);
            Bits cand = Q & I.adj[v];
            while (!cand.empty()) {
                int u = cand.pop_first();
                kc.set(u);
                Q.reset(u);
                cand.iand(I.adj[u]);
            }
            K[m++] = kc;
        }

        if (Q.empty()) {
            // Covered ALL of P with m <= need - 1 cliques! PRUNE!
            stats.prune_color++;
            return;
        }

        // ReColor phase: try to absorb vertices v in Q into K[0..k_lim-1] via 1-step swap!
        if (use_recolor && k_lim >= 2) {
            Bits Q_scan = Q;
            while (!Q_scan.empty()) {
                int v = Q_scan.pop_first();
                bool absorbed = false;
                for (int c1 = 0; c1 < k_lim && !absorbed; ++c1) {
                    // Non-neighbors of v inside K[c1]
                    Bits diff = K[c1].andnot(I.adj[v]);
                    if (diff.empty()) {
                        // v directly joins K[c1]!
                        K[c1].set(v);
                        Q.reset(v);
                        absorbed = true;
                        break;
                    }
                    if (diff.popcount() == 1) {
                        int w = diff.first_bit();
                        // Can w move to some c2 != c1 in [0..k_lim-1]?
                        for (int c2 = 0; c2 < k_lim; ++c2) {
                            if (c2 == c1) continue;
                            if (K[c2].subset_of(I.adj[w])) {
                                K[c1].reset(w);
                                K[c2].set(w);
                                K[c1].set(v);
                                Q.reset(v);
                                absorbed = true;
                                break;
                            }
                        }
                    }
                }
            }
            if (Q.empty()) {
                stats.prune_color++;
                return;
            }
        }

        // Now color remaining Q into K[k_lim .. m-1] (save Q_branch = Q BEFORE emptying Q!)
        Bits Q_branch = Q;
        while (!Q.empty() && m < 64) {
            int v = Q.pop_first();
            Bits kc; kc.clear(); kc.set(v);
            Bits cand = Q & I.adj[v];
            while (!cand.empty()) {
                int u = cand.pop_first();
                kc.set(u);
                Q.reset(u);
                cand.iand(I.adj[u]);
            }
            K[m++] = kc;
        }

        // Weighted 3D-slab clique-cap bound on K[0..m-1]!
        if (use_slabs) {
            int cap[8];
            for (int s = 0; s < 8; ++s) {
                int sum_max = 0;
                for (int c = 0; c < m; ++c) {
                    // max_{u in K[c]} s3_w[s][u] using 4 bitset intersections (O(1)!)
                    int mx = 0;
                    if (K[c].intersects(I.s3_mask_ge[s][4])) mx = 4;
                    else if (K[c].intersects(I.s3_mask_ge[s][3])) mx = 3;
                    else if (K[c].intersects(I.s3_mask_ge[s][2])) mx = 2;
                    else if (K[c].intersects(I.s3_mask_ge[s][1])) mx = 1;
                    sum_max += mx;
                    if (sum_max >= rem_s3[s]) { sum_max = rem_s3[s]; break; }
                }
                cap[s] = sum_max;
            }
            if (2 * cap[0] + 2 * cap[1] + 2 * cap[2] + cap[3] < 8 * need ||
                2 * cap[4] + 2 * cap[5] + 2 * cap[6] + cap[7] < 8 * need) {
                stats.prune_slab3++;
                return;
            }
        }

        // Exact Infra-Chromatic MaxSAT (disjoint UNSAT subsets of color classes K[0..m-1])!
        // Only run when m - need <= 6 (when we have a real shot at pruning!)
        if (use_maxsat && m - need <= 6) {
            int excess = m - need + 1; // need at least `excess` disjoint UNSAT cores to prune!
            int cores_found = 0;
            bool used_cls[64] = {};
            int cls_sz[64];
            for (int c = 0; c < m; ++c) cls_sz[c] = K[c].popcount();

            // Try starting unit propagation from small unused classes (size 1, then size 2!)
            // First: size-1 classes (exact unit clause!)
            for (int start_c = m - 1; start_c >= 0 && cores_found < excess; --start_c) {
                if (used_cls[start_c] || cls_sz[start_c] != 1) continue;
                // Copy active classes
                Bits act[64];
                bool in_core[64] = {};
                int unit_q[64], qh = 0, qt = 0;
                for (int c = 0; c < m; ++c) if (!used_cls[c]) act[c] = K[c];

                // Enqueue start_c
                in_core[start_c] = true;
                unit_q[qt++] = start_c;
                bool conflict = false;

                while (qh < qt && !conflict) {
                    int cc = unit_q[qh++];
                    int v = act[cc].first_bit();
                    if (v < 0) { conflict = true; break; }
                    // Picking v eliminates adj[v] from all other unused classes!
                    for (int j = 0; j < m; ++j) {
                        if (used_cls[j] || j == cc) continue;
                        if (act[j].intersects(I.adj[v])) {
                            act[j].iandnot(I.adj[v]);
                            in_core[j] = true;
                            int pc = act[j].popcount();
                            if (pc == 0) { conflict = true; break; }
                            if (pc == 1) {
                                // Check if already queued? Actually each class only drops to size 1 once!
                                // Guard against duplicate enqueue
                                bool already = false;
                                for (int t = 0; t < qt; ++t) if (unit_q[t] == j) { already = true; break; }
                                if (!already) unit_q[qt++] = j;
                            }
                        }
                    }
                }
                if (conflict) {
                    // ALL classes with in_core[j] == true form an UNSAT subset!
                    // Mark them consumed so future cores are strictly DISJOINT!
                    for (int j = 0; j < m; ++j) if (in_core[j]) used_cls[j] = true;
                    cores_found++;
                }
            }
            if (cores_found >= excess) {
                stats.prune_maxsat++;
                return;
            }
        }

        // Branch on vertices in Q_branch (guaranteed: any IS of size >= need MUST use >= 1 vertex of Q_branch!)
        // Order Q_branch by descending color class (highest class first — smallest subproblems first!)
        int branch_list[NMAX];
        int nb = 0;
        for (int c = m - 1; c >= k_lim; --c) {
            Bits kc = K[c];
            while (!kc.empty()) branch_list[nb++] = kc.pop_first();
        }

        Bits P_cur = P;
        for (int i = 0; i < nb; ++i) {
            int v = branch_list[i];
            P_cur.reset(v);
            Bits P_next = P_cur & I.nonadj[v];
            if (P_next.popcount() >= need - 1) {
                if (push_vertex_cuts(v, P_next)) {
                    cur_stack[depth] = v;
                    dfs(depth + 1, P_next);
                    pop_vertex_cuts(v);
                    if (found || timed_out) return;
                }
            }
        }
    }

    bool solve(const vector<int> &forced, const Bits &P_init) {
        t_start = chrono::steady_clock::now();
        found = false; timed_out = false;
        stats = SolverStats{};
        for (int s = 0; s < 8; ++s) rem_s3[s] = I.s3_rhs[s];
        for (int j = 0; j < I.n_s2; ++j) rem_s2[j] = I.s2_cuts[j].rhs;
        for (int j = 0; j < I.n_t1; ++j) rem_t1[j] = I.t1_cuts[j].rhs;

        Bits P = P_init;
        for (size_t i = 0; i < forced.size(); ++i) {
            int u = forced[i];
            cur_stack[i] = u;
            if (!push_vertex_cuts(u, P)) return false;
            P.iand(I.nonadj[u]);
        }
        dfs((int)forced.size(), P);
        return found;
    }
};

static Bits build_orbit_rem(const Instance &I, int k_orb, int &u0_out) {
    Bits forb; forb.clear();
    for (int k = 0; k < k_orb; ++k)
        for (int u : I.orbits[k]) forb.set(u);
    u0_out = I.orbits[k_orb][0];
    Bits all_v; all_v.clear();
    for (int i = 0; i < I.n; ++i) all_v.set(i);
    Bits P = all_v.andnot(forb);
    P.iand(I.nonadj[u0_out]);
    return P;
}

int main() {
    load_instance("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/z4_instance_data.txt");
    const auto &I = G_INST;
    printf("Loaded Z4_H150_152_4D: n=%d, m=%d, orbits=%d, s2=%d, t1=%d\n", I.n, I.m_edges, I.n_orbs, I.n_s2, I.n_t1);

    // 1. SOUNDNESS SELF-TEST: find a 26-IS on full graph (wit26 starts at some orbit; test target=26 on full graph!)
    {
        Bits all_v; all_v.clear();
        for (int i = 0; i < I.n; ++i) all_v.set(i);
        // Test with u0 = 10 (which is in wit26!) and target = 26 -> MUST FIND 26-IS!
        BitsetSolver sol(I, 26, true, true, true, 10.0);
        auto t0 = chrono::steady_clock::now();
        bool ok = sol.solve({10}, all_v);
        double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        printf("[SOUNDNESS TEST target=26 forced={10}] found=%d (sz=%zu) nodes=%llu (%.3fs)\n",
               (int)ok, sol.solution.size(), (unsigned long long)sol.stats.nodes, el);
        if (ok) {
            // Verify 0 conflicts!
            for (size_t a = 0; a < sol.solution.size(); ++a)
                for (size_t b = a + 1; b < sol.solution.size(); ++b)
                    if (I.adj[sol.solution[a]].test(sol.solution[b])) { printf("CONFLICT BUG!\n"); return 2; }
            printf("  Verified 26-IS (0 conflicts) [PASS]!\n");
        }
        fflush(stdout);
    }

    // 2. Benchmark on ALREADY-CLOSED orbits k14 (CP-SAT 0.88s), k12 (CP-SAT 3.51s), k13 (CP-SAT 10.01s)!
    for (int k : {14, 12, 13}) {
        int u0;
        Bits P = build_orbit_rem(I, k, u0);
        BitsetSolver sol(I, 27, true, true, true, 20.0);
        auto t0 = chrono::steady_clock::now();
        bool ok = sol.solve({u0}, P);
        double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        printf("[C++ Bitset+Slab k=%2d u0=%3d rem=%3d] found=%d to=%d nodes=%9llu (%.2fM/s) pr(col=%llu ms=%llu s3=%llu cut=%llu) %.3fs\n",
               k, u0, P.popcount(), (int)ok, (int)sol.timed_out,
               (unsigned long long)sol.stats.nodes, sol.stats.nodes / max(1e-6, el) / 1e6,
               (unsigned long long)sol.stats.prune_color, (unsigned long long)sol.stats.prune_maxsat,
               (unsigned long long)sol.stats.prune_slab3, (unsigned long long)sol.stats.prune_cut_infeas, el);
        fflush(stdout);
    }

    // 3. Head-to-head showdown on OPEN LEAF k9_u220.v3 (rem=319, where 6w CP-SAT timed out at >30s!)
    {
        int u0;
        Bits P9 = build_orbit_rem(I, 9, u0);
        // Load k9_v3_bench.json? Just read forced=[220,3] and c1_k9 from file or pass exact rem!
        // Simple parse of rem array from k9_v3_bench.json:
        ifstream jf("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/k9_v3_bench.json");
        string js((istreambuf_iterator<char>(jf)), istreambuf_iterator<char>());
        auto ppos = js.find("\"rem\": [");
        auto pend = js.find("]", ppos);
        string sub = js.substr(ppos + 8, pend - (ppos + 8));
        Bits P_v3; P_v3.clear();
        size_t cur = 0;
        while (cur < sub.size()) {
            while (cur < sub.size() && (sub[cur] == ' ' || sub[cur] == ',')) ++cur;
            if (cur >= sub.size()) break;
            int val = 0;
            while (cur < sub.size() && isdigit(sub[cur])) { val = val * 10 + (sub[cur] - '0'); ++cur; }
            P_v3.set(val);
        }
        printf("\nLoaded k9_u220.v3: |P|=%d (expect 319)\n", P_v3.popcount());
        BitsetSolver sol(I, 27, true, true, true, 30.0);
        auto t0 = chrono::steady_clock::now();
        bool ok = sol.solve({220, 3}, P_v3);
        double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        printf("[SHOWDOWN k9_u220.v3 rem=319 (1-thread C++)] found=%d to=%d nodes=%9llu (%.2fM/s) pr(col=%llu ms=%llu s3=%llu cut=%llu) %.3fs\n",
               (int)ok, (int)sol.timed_out, (unsigned long long)sol.stats.nodes, sol.stats.nodes / max(1e-6, el) / 1e6,
               (unsigned long long)sol.stats.prune_color, (unsigned long long)sol.stats.prune_maxsat,
               (unsigned long long)sol.stats.prune_slab3, (unsigned long long)sol.stats.prune_cut_infeas, el);
        fflush(stdout);
    }
    return 0;
}
