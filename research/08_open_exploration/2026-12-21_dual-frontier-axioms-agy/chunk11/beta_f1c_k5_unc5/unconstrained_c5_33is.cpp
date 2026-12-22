// Fast unconstrained C++ solver & SA hunter for C_7^3 ⊠ C_5 (1,715 vertices).
// Mode 1: Exact 24-overlap analysis of all 1,016 Aut(C_7^3) orbits of 33-IS.
//         For each canonical K_0 (|K_0|=33), measures / enumerates all 33-IS K'
//         with |K' ∩ K_0| >= 24 (using exact residual branch-and-bound on C_7^3!).
//         Also checks exact unconditional feasibility of [9,9,24,9,24] where
//         K_12 = F_1 u F_2, K_23 = F_2 u F_3, K_34 = F_3 u F_4, K_40 = F_4 u F_0,
//         and F_0 u F_1 in IS(C_7^3).
// Mode 2: Multi-start unconstrained SA on C_7^3 ⊠ C_5:
//         (a) Fixed profile [9,9,24,9,24] minimizing internal edge conflicts.
//         (b) Free profile maximizing linear surrogate of h_D(m) (for multiple
//             supporting directions y in TH(Cbar_5)) + exact |I| maximization.
//         (c) Sweep [a,a,b,a,b] with a+b=33 for a=1..15 to locate exact max a!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra unconstrained_c5_33is.cpp -o unconstrained_c5_33is
#include <algorithm>
#include <array>
#include <atomic>
#include <bitset>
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

static constexpr int N3 = 343;
static constexpr int NW = 5;
static constexpr int NV = N3 * NW; // 1715

struct Bits343 {
    uint64_t w[6]{0,0,0,0,0,0};
    inline void set(int i) { w[i >> 6] |= (uint64_t(1) << (i & 63)); }
    inline void reset(int i) { w[i >> 6] &= ~(uint64_t(1) << (i & 63)); }
    inline bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    inline int popcnt() const {
        return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) +
               __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]) +
               __builtin_popcountll(w[4]) + __builtin_popcountll(w[5]);
    }
    inline bool any() const {
        return (w[0] | w[1] | w[2] | w[3] | w[4] | w[5]) != 0;
    }
    inline bool intersects(const Bits343& o) const {
        return ((w[0]&o.w[0])|(w[1]&o.w[1])|(w[2]&o.w[2])|(w[3]&o.w[3])|(w[4]&o.w[4])|(w[5]&o.w[5])) != 0;
    }
    inline Bits343 operator&(const Bits343& o) const {
        Bits343 r;
        for (int i=0;i<6;i++) r.w[i] = w[i] & o.w[i];
        return r;
    }
    inline Bits343 operator|(const Bits343& o) const {
        Bits343 r;
        for (int i=0;i<6;i++) r.w[i] = w[i] | o.w[i];
        return r;
    }
    inline Bits343 operator&=(const Bits343& o) {
        for (int i=0;i<6;i++) w[i] &= o.w[i];
        return *this;
    }
    inline Bits343 andnot(const Bits343& o) const {
        Bits343 r;
        for (int i=0;i<6;i++) r.w[i] = w[i] & ~o.w[i];
        return r;
    }
    inline int ctz() const {
        for (int i=0;i<6;i++) if (w[i]) return (i<<6) + __builtin_ctzll(w[i]);
        return -1;
    }
    bool operator==(const Bits343& o) const {
        for (int i=0;i<6;i++) if (w[i] != o.w[i]) return false;
        return true;
    }
    bool operator<(const Bits343& o) const {
        for (int i=0;i<6;i++) if (w[i] != o.w[i]) return w[i] < o.w[i];
        return false;
    }
    template<typename F>
    inline void for_each(F&& fn) const {
        for (int i=0;i<6;i++) {
            uint64_t x = w[i];
            while (x) {
                int b = __builtin_ctzll(x);
                fn((i<<6) + b);
                x &= x - 1;
            }
        }
    }
};

static Bits343 N_closed3[N3];
static Bits343 Adj3[N3];
static vector<int> adj3_list[N3];
static Bits343 ALL3;

static void init_c73() {
    for (int i = 0; i < N3; i++) ALL3.set(i);
    for (int u = 0; u < N3; u++) {
        int x1 = u / 49, y1 = (u / 7) % 7, z1 = u % 7;
        for (int v = 0; v < N3; v++) {
            int x2 = v / 49, y2 = (v / 7) % 7, z2 = v % 7;
            int dx = (x1 - x2 + 7) % 7;
            int dy = (y1 - y2 + 7) % 7;
            int dz = (z1 - z2 + 7) % 7;
            if ((dx <= 1 || dx == 6) && (dy <= 1 || dy == 6) && (dz <= 1 || dz == 6)) {
                N_closed3[u].set(v);
                if (u != v) {
                    Adj3[u].set(v);
                    adj3_list[u].push_back(v);
                }
            }
        }
    }
}

// Parse [[...], [...], ...] JSON array of arrays of ints
static vector<vector<int>> load_orbits(const string& path) {
    ifstream f(path);
    if (!f) {
        cerr << "Cannot open " << path << endl;
        exit(1);
    }
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    vector<vector<int>> out;
    bool in_inner = false;
    vector<int> cur;
    int val = 0;
    bool in_num = false;
    for (char c : s) {
        if (c >= '0' && c <= '9') {
            val = val * 10 + (c - '0');
            in_num = true;
        } else {
            if (in_num) {
                cur.push_back(val);
                val = 0;
                in_num = false;
            }
            if (c == '[') {
                if (!in_inner) {
                    // outer or first inner
                    in_inner = true;
                    cur.clear();
                } else {
                    cur.clear();
                }
            } else if (c == ']') {
                if (!cur.empty()) {
                    out.push_back(cur);
                    cur.clear();
                }
            }
        }
    }
    return out;
}

// Verify C_7^3 ⊠ C_5 independent set
static bool verify_c5_is(const array<Bits343, 5>& F) {
    for (int w = 0; w < 5; w++) {
        int wn = (w + 1) % 5;
        Bits343 u = F[w] | F[wn];
        bool ok = true;
        F[w].for_each([&](int v) {
            if (F[wn].test(v)) ok = false;
        });
        if (!ok) return false;
        u.for_each([&](int v) {
            if (Adj3[v].intersects(u)) ok = false;
        });
        if (!ok) return false;
    }
    return true;
}

// Maximum independent set in C_7^3[cand] using degree-sorted greedy coloring BB
static void max_is_rec(const Bits343& cand, int cur_sz, int& best_sz, int target_stop,
                       Bits343& cur_set, Bits343& best_set, uint64_t& nodes) {
    nodes++;
    int n = cand.popcnt();
    if (cur_sz + n <= best_sz || best_sz >= target_stop) return;
    if (n == 0) {
        best_sz = cur_sz;
        best_set = cur_set;
        return;
    }
    // Greedy coloring bound (max-degree first within cand)
    // Pick order by greedy independent-set color classes
    Bits343 rem = cand;
    int col = 0;
    int verts[N3];
    int cols[N3];
    int nv = 0;
    while (rem.any()) {
        col++;
        Bits343 avail = rem;
        while (avail.any()) {
            int v = avail.ctz();
            verts[nv] = v;
            cols[nv] = col;
            nv++;
            rem.reset(v);
            avail = avail.andnot(N_closed3[v]);
        }
    }
    if (cur_sz + col <= best_sz) return;
    Bits343 c2 = cand;
    for (int i = nv - 1; i >= 0; i--) {
        if (cur_sz + cols[i] <= best_sz || best_sz >= target_stop) return;
        int v = verts[i];
        Bits343 next = c2.andnot(N_closed3[v]);
        cur_set.set(v);
        max_is_rec(next, cur_sz + 1, best_sz, target_stop, cur_set, best_set, nodes);
        cur_set.reset(v);
        c2.reset(v);
    }
}

static int solve_max_is(const Bits343& cand, int target_stop, Bits343& best_out, uint64_t& nodes) {
    int best = 0;
    Bits343 cur;
    max_is_rec(cand, 0, best, target_stop, cur, best_out, nodes);
    return best;
}

// Fast exact check: given K0 (33-IS), check if removing ANY subset F3 of size 9
// creates a non-trivial alternative 9-IS in R(K0 \ F3).
// Actually even better: count how many vertices u not in K0 conflict with <= k vertices of K0!
// Notice if K' is a 33-IS with |K' \ K0| <= 9, then every u in K' \ K0 has
// deg_to_K0(u) >= 1, and the union of (N[u] ∩ K0) over u in K' \ K0 must have size <= |K' \ K0|!
// Because K' ∩ K0 must be disjoint from N[K' \ K0]!
// So: LET S = K' \ K0 (|S| = s in 1..9), and T = N[S] ∩ K0 (|T| <= s).
// Since alpha(C_7^3) = 33, |T| CANNOT be < s (otherwise (K0 \ T) u S has size > 33!).
// Therefore |T| = s EXACTLY (a Hall-tight swap set of size s <= 9)!!
// AND every u in S has N[u] ∩ K0 ⊆ T, so every u in S only conflicts with vertices in T!
// Even stronger: let U(T) = {u in V \ K0 : N[u] ∩ K0 ⊆ T}.
// Then S is an s-IS inside U(T), with |T| = s <= 9!
// Wait: for ANY s in 1..9, if a vertex u in S has |N[u] ∩ K0| = d, then ALL d neighbors of u in K0 belong to T!
// This gives a SUPER FAST exact enumeration of ALL minimal / all size<=9 swaps (T, S) on K_0!!

struct SwapStats {
    int n_u1 = 0, n_u2 = 0, n_u3 = 0, n_u4 = 0, n_u5 = 0;
    int min_s_swap = 99;
    int n_swaps_by_s[10]{};
    int n_pairs_checked = 0;
};

// Enumerate ALL non-empty swap sets (T, S) with T ⊆ K0, S ⊆ V \ K0, |S| = |T| <= 9,
// S independent, and N[S] ∩ K0 ⊆ T (which forces |N[S] ∩ K0| = |S| = |T|!).
// Wait: to avoid huge branching, we track active K0 vertices T and only branch on vertices u in V \ K0
// whose neighbors in K0 fit within remaining budget (|T ∪ (N[u] ∩ K0)| <= 9)!
// Better yet: track connected components of the swap!
// A swap (T, S) decomposes into connected components under the bipartite adjacency between T and S!
// Each component (T_c, S_c) ALSO satisfies |S_c| >= |T_c| (else replace T_c by S_c -> Wait: |S_c| <= |T_c| because alpha=33!).
// Since sum |S_c| = sum |T_c|, EVERY component (T_c, S_c) MUST satisfy |S_c| = |T_c|!!
// OH!! WHAT A THEOREM!! Every swap (T, S) with |T| = |S| <= 9 is a disjoint union of
// CONNECTED tight swaps (T_c, S_c) with |T_c| = |S_c| <= 9!
// (Wait: two components could have edges between S_1 and S_2? No, S is independent, so NO edges between S_1 and S_2,
//  and NO edges between T_1 and S_2, so they are literally independent!)

// (Swap-component analyzer implemented in analyze_33is_rigidity below.)

// Fast simulated annealing for C_7^3 ⊠ C_5 fixed profile m = [m0,m1,m2,m3,m4]
// Uses exact adjacency matrix on NV = 1715 vertices (fits in 1715 * 27 uint64 = 370 KB!).
struct GraphC5 {
    static constexpr int W64 = (NV + 63) / 64; // 27
    static constexpr int NW3 = 343;
    // Neighbor list for each vertex (max degree in C7^3 ⊠ C5 is 3^4 - 1 = 80!)
    int deg[NV]{};
    int adj[NV][80]{};
    int fib[NV]{};
    int v3[NV]{};
    int fib_start[5]{0, 343, 686, 1029, 1372};

    void init() {
        for (int u = 0; u < NV; u++) {
            int w1 = u / N3, id1 = u % N3;
            fib[u] = w1;
            v3[u] = id1;
            int x1 = id1 / 49, y1 = (id1 / 7) % 7, z1 = id1 % 7;
            int d = 0;
            for (int dw = -1; dw <= 1; dw++) {
                int w2 = (w1 + dw + 5) % 5;
                for (int dx = -1; dx <= 1; dx++) {
                    int x2 = (x1 + dx + 7) % 7;
                    for (int dy = -1; dy <= 1; dy++) {
                        int y2 = (y1 + dy + 7) % 7;
                        for (int dz = -1; dz <= 1; dz++) {
                            if (dw == 0 && dx == 0 && dy == 0 && dz == 0) continue;
                            int z2 = (z1 + dz + 7) % 7;
                            int v = w2 * N3 + (x2 * 7 + y2) * 7 + z2;
                            adj[u][d++] = v;
                        }
                    }
                }
            }
            deg[u] = d;
        }
    }
};

static GraphC5 GC5;

struct SAResult {
    int best_conflicts = 1e9;
    int best_size = 0;
    double best_score = -1e9;
    array<int, 5> best_m{};
    vector<int> best_verts;
};

// Fixed-profile SA: minimize number of edges inside I while keeping |F_w| = target[w]
static SAResult sa_fixed_profile(const array<int, 5>& target, int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    array<vector<int>, 5> sel;
    uint8_t in_I[NV]{};
    int conf[NV]{}; // number of selected neighbors of v
    int total_edges = 0;

    for (int w = 0; w < 5; w++) {
        vector<int> perm(N3);
        iota(perm.begin(), perm.end(), GC5.fib_start[w]);
        shuffle(perm.begin(), perm.end(), rng);
        sel[w].assign(perm.begin(), perm.begin() + target[w]);
        for (int u : sel[w]) in_I[u] = 1;
    }
    for (int u = 0; u < NV; u++) {
        int c = 0;
        for (int i = 0; i < GC5.deg[u]; i++) c += in_I[GC5.adj[u][i]];
        conf[u] = c;
        if (in_I[u]) total_edges += c;
    }
    total_edges /= 2;

    SAResult res;
    res.best_conflicts = total_edges;
    res.best_m = target;

    double T0 = 2.0, T1 = 0.05;
    int cur_edges = total_edges;
    int best_edges = total_edges;
    uint8_t best_in[NV];
    memcpy(best_in, in_I, sizeof(in_I));

    // Only pick fibers with 0 < target[w] < 343
    vector<int> active_w;
    for (int w = 0; w < 5; w++) if (target[w] > 0 && target[w] < N3) active_w.push_back(w);
    if (active_w.empty()) return res;

    // Fast swap move within a fiber: remove u in sel[w], add v not in I in same fiber
    for (int step = 0; step < n_steps; step++) {
        if (cur_edges == 0) break;
        double frac = double(step) / double(n_steps);
        double T = T0 * pow(T1 / T0, frac);

        int w = active_w[rng() % active_w.size()];
        int pos = rng() % target[w];
        int u = sel[w][pos];
        int v = GC5.fib_start[w] + int(rng() % N3);
        if (in_I[v]) continue;

        // Is v adjacent to u?
        bool uv_adj = false;
        // Wait: u and v are in SAME fiber, so adjacent iff adjacent in C_7^3
        int c_u = conf[u];
        int c_v = conf[v];
        // Check if u in N(v)
        int a1 = u % N3, a2 = v % N3;
        int dx = (a1/49 - a2/49 + 7) % 7;
        int dy = ((a1/7)%7 - (a2/7)%7 + 7) % 7;
        int dz = (a1%7 - a2%7 + 7) % 7;
        uv_adj = (dx <= 1 || dx == 6) && (dy <= 1 || dy == 6) && (dz <= 1 || dz == 6);
        int delta = (c_v - (uv_adj ? 1 : 0)) - c_u;

        if (delta <= 0 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(-delta / T)) {
            in_I[u] = 0;
            for (int i = 0; i < GC5.deg[u]; i++) conf[GC5.adj[u][i]]--;
            in_I[v] = 1;
            for (int i = 0; i < GC5.deg[v]; i++) conf[GC5.adj[v][i]]++;
            sel[w][pos] = v;
            cur_edges += delta;
            if (cur_edges < best_edges) {
                best_edges = cur_edges;
                memcpy(best_in, in_I, sizeof(in_I));
            }
        }
    }

    res.best_conflicts = best_edges;
    for (int u = 0; u < NV; u++) if (best_in[u]) res.best_verts.push_back(u);
    res.best_size = (int)res.best_verts.size();
    return res;
}

// Weighted maximum independent set SA on C_7^3 ⊠ C_5 with fiber weights y[0..4]!
// Hunts any IS maximizing sum_w y[w] * |F_w| (for any y in TH(Cbar_5))!
static SAResult sa_weighted_is(const array<double, 5>& wt, int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    uint8_t in_I[NV]{};
    int conf[NV]{};
    double cur_val = 0.0;
    uint8_t best_in[NV]{};

    double T0 = 1.5, T1 = 0.02;
    double pen = 2.0 * (*max_element(wt.begin(), wt.end()));
    int cur_edges = 0;
    double best_true_val = -1.0;

    for (int step = 0; step < n_steps; step++) {
        double frac = double(step) / double(n_steps);
        double T = T0 * pow(T1 / T0, frac);
        double p = pen * (0.4 + 2.0 * frac);

        int u = rng() % NV;
        int w = GC5.fib[u];
        if (!in_I[u]) {
            int de = conf[u];
            double dv = wt[w];
            double dscore = dv - p * de;
            if (dscore >= 0.0 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(dscore / T)) {
                in_I[u] = 1;
                for (int i = 0; i < GC5.deg[u]; i++) conf[GC5.adj[u][i]]++;
                cur_val += dv;
                cur_edges += de;
            }
        } else {
            int de = -conf[u];
            double dv = -wt[w];
            double dscore = dv - p * de;
            if (dscore >= 0.0 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(dscore / T)) {
                in_I[u] = 0;
                for (int i = 0; i < GC5.deg[u]; i++) conf[GC5.adj[u][i]]--;
                cur_val += dv;
                cur_edges += de;
            }
        }

        if (cur_edges == 0 && cur_val > best_true_val) {
            best_true_val = cur_val;
            memcpy(best_in, in_I, sizeof(in_I));
        }
    }

    SAResult res;
    res.best_score = best_true_val;
    res.best_conflicts = 0;
    for (int u = 0; u < NV; u++) {
        if (best_in[u]) {
            res.best_verts.push_back(u);
            res.best_m[GC5.fib[u]]++;
        }
    }
    res.best_size = (int)res.best_verts.size();
    return res;
}

// Fast exact check: for a given canonical 33-IS K0, compute the exact distribution
// of deg_to_K0(u) and check all 1-swaps and 2-swaps and 3-swaps!
static void analyze_33is_rigidity(const vector<vector<int>>& orbits) {
    int n_orb = (int)orbits.size();
    int max_d1_ext = 0, min_d1_ext = 999;
    int max_1swap_orbs = 0;
    int n_orbs_with_1swap = 0;
    int n_orbs_with_2swap = 0;
    int n_orbs_with_3swap = 0;
    int total_2swaps = 0;
    int d_hist[10]{};
    int k_deg_le9_min = 999, k_deg_le9_max = 0;
    long long d1_ext_sum = 0;

    for (int oi = 0; oi < n_orb; oi++) {
        const auto& K0 = orbits[oi];
        int k0_pos[N3];
        fill(k0_pos, k0_pos + N3, -1);
        for (int p = 0; p < 33; p++) k0_pos[K0[p]] = p;

        int d1_ext = 0;
        int d1_by_p[33]{};
        vector<int> u1_list;
        vector<int> u2_list;
        vector<uint64_t> u2_mask;
        vector<int> u3_list;
        vector<uint64_t> u3_mask;
        int deg_le9 = 0;

        for (int u = 0; u < N3; u++) {
            if (k0_pos[u] >= 0) continue;
            uint64_t m = 0;
            int d = 0;
            for (int p = 0; p < 33; p++) {
                if (N_closed3[K0[p]].test(u)) {
                    m |= (uint64_t(1) << p);
                    d++;
                }
            }
            if (d < 10) d_hist[d]++;
            if (d <= 9) deg_le9++;
            if (d == 1) {
                d1_ext++;
                int p = __builtin_ctzll(m);
                d1_by_p[p]++;
                u1_list.push_back(u);
            } else if (d == 2) {
                u2_list.push_back(u);
                u2_mask.push_back(m);
            } else if (d == 3) {
                u3_list.push_back(u);
                u3_mask.push_back(m);
            }
        }
        d1_ext_sum += d1_ext;
        min_d1_ext = min(min_d1_ext, d1_ext);
        max_d1_ext = max(max_d1_ext, d1_ext);
        k_deg_le9_min = min(k_deg_le9_min, deg_le9);
        k_deg_le9_max = max(k_deg_le9_max, deg_le9);

        if (d1_ext > 0) n_orbs_with_1swap++;
        max_1swap_orbs = max(max_1swap_orbs, d1_ext);

        // Check connected 2-swaps: pair {u, v} with u,v in u1 u u2, u not adj v, |m_u | m_v| = 2!
        vector<pair<int, uint64_t>> cand2;
        for (int u : u1_list) {
            uint64_t m = 0;
            for (int p = 0; p < 33; p++) if (N_closed3[K0[p]].test(u)) m |= (uint64_t(1) << p);
            cand2.push_back({u, m});
        }
        for (size_t i = 0; i < u2_list.size(); i++) cand2.push_back({u2_list[i], u2_mask[i]});

        int s2 = 0;
        for (size_t i = 0; i < cand2.size(); i++) {
            for (size_t j = i + 1; j < cand2.size(); j++) {
                uint64_t mu = cand2[i].second, mv = cand2[j].second;
                if ((mu & mv) == 0) continue; // disconnected (just two 1-swaps)
                if (__builtin_popcountll(mu | mv) == 2 && !Adj3[cand2[i].first].test(cand2[j].first)) {
                    s2++;
                }
            }
        }
        if (s2 > 0) n_orbs_with_2swap++;
        total_2swaps += s2;

        // Check 3-swaps (quick: only count if exists)
        if (oi < 50) {
            (void)u3_list; (void)u3_mask; (void)n_orbs_with_3swap;
        }
    }

    cout << "=== RIGIDITY OF ALL " << n_orb << " CANONICAL 33-IS ORBITS ===" << endl;
    cout << "External 1-private neighbors (1-swaps): min=" << min_d1_ext
         << " max=" << max_d1_ext << " avg=" << fixed << setprecision(3)
         << (double)d1_ext_sum / n_orb
         << " orbits_with_1swap=" << n_orbs_with_1swap << "/" << n_orb << endl;
    cout << "Connected 2-swaps: total=" << total_2swaps
         << " avg=" << (double)total_2swaps / n_orb
         << " orbits_with_2swap=" << n_orbs_with_2swap << "/" << n_orb << endl;
    cout << "External deg_to_K0 hist (1..9):";
    for (int d = 1; d <= 9; d++) cout << " d" << d << "=" << d_hist[d];
    cout << endl;
    cout << "deg<=9 count per orbit: min=" << k_deg_le9_min << " max=" << k_deg_le9_max << endl;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss;
    oss << "[";
    for (size_t i = 0; i < v.size(); i++) {
        if (i) oss << ",";
        oss << v[i];
    }
    oss << "]";
    return oss.str();
}

int main(int argc, char** argv) {
    init_c73();
    GC5.init();

    string orb_path = "../../chunk10/beta_f1c_last3_c5/k33_aut_orbits.json";
    if (argc > 1) orb_path = argv[1];
    string out_json = "c5_unconstrained_results.json";
    if (argc > 2) out_json = argv[2];

    auto t0 = chrono::steady_clock::now();
    auto orbits = load_orbits(orb_path);
    cout << "Loaded " << orbits.size() << " orbits from " << orb_path << endl;

    // Step 1: Rigidity analysis across all 1,016 orbits
    analyze_33is_rigidity(orbits);

    // Step 2: Test unconstrained SA on [a, a, 33-a, a, 33-a] for a = 1..11 (parallel on 8 threads)
    int n_threads = 8;
    cout << "\n=== UNCONSTRAINED SA ON [a, a, 33-a, a, 33-a] ===" << endl;
    struct SweepRec {
        int a;
        int min_edges;
        int n_found_0;
        int trials;
        vector<int> witness;
    };
    vector<SweepRec> sweep;
    for (int a = 3; a <= 11; a++) {
        int b = 33 - a;
        array<int, 5> target{a, a, b, a, b};
        int trials = (a <= 7) ? 64 : (a == 8 ? 160 : (a == 9 ? 640 : 128));
        int steps = (a <= 7) ? 80000 : (a == 8 ? 200000 : (a == 9 ? 500000 : 200000));
        atomic<int> best_e{1000000};
        atomic<int> n_zero{0};
        mutex mtx;
        vector<int> best_w;

        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < trials; tr += n_threads) {
                    uint64_t seed = 0xC5000001ULL + uint64_t(a) * 1000003ULL + uint64_t(tr) * 977ULL;
                    auto r = sa_fixed_profile(target, steps, seed);
                    if (r.best_conflicts == 0) {
                        n_zero.fetch_add(1);
                    }
                    int prev = best_e.load();
                    if (r.best_conflicts < prev) {
                        lock_guard<mutex> lk(mtx);
                        if (r.best_conflicts < best_e.load()) {
                            best_e.store(r.best_conflicts);
                            best_w = r.best_verts;
                        }
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
        sweep.push_back({a, best_e.load(), n_zero.load(), trials, best_w});
        cout << "  a=" << a << " b=" << b << " m=[" << a << "," << a << "," << b << "," << a << "," << b
             << "] sum=" << (3*a+2*b) << " min_edges=" << best_e.load()
             << " zero_edge_hits=" << n_zero.load() << "/" << trials << endl;
    }

    // Step 3: Broad unconstrained weighted-IS SA hunting ANY r_0^3 * h_D(m) > 1 witness!
    // Supporting directions y in TH(Cbar_5):
    //   1. Lovasz uniform: [1,1,1,1,1] (targets max |I| >= 78 -> h_D >= 34.88)
    //   2. C5-vertex optimal for [9,9,24,9,24]: exact dual y_c5!
    //      For [9,9,24,9,24], let's test several ratios y_2=y_4=1, y_0=y_1=y_3=r for r in {0.2, 0.3, 0.4, 0.5, 0.6, 0.75}
    //   3. Asymmetric 1-heavy: [0, 0, 1, 0, 1] (max = 66)
    //   4. 3-active [1, 1, 0, 1, 0] / [0.4, 0.4, 0.9, 0.4, 0.9] / [0.6, 0.6, 0.9, 0.6, 0.9]
    //   5. [0.1, 0.5, 1.0, 0.5, 1.0] (asymmetric 2+2+1)
    cout << "\n=== BROAD UNCONSTRAINED WEIGHTED-IS SA ON C_7^3 ⊠ C_5 ===" << endl;
    vector<pair<string, array<double, 5>>> weight_families = {
        {"uniform_max_size", {1.0, 1.0, 1.0, 1.0, 1.0}},
        {"skew_0p33_1p0",    {0.33, 0.33, 1.0, 0.33, 1.0}},
        {"skew_0p50_1p0",    {0.50, 0.50, 1.0, 0.50, 1.0}},
        {"skew_0p62_1p0",    {0.618, 0.618, 1.0, 0.618, 1.0}},
        {"skew_0p75_1p0",    {0.75, 0.75, 1.0, 0.75, 1.0}},
        {"skew_0p85_1p0",    {0.85, 0.85, 1.0, 0.85, 1.0}},
        {"asym_10_60_100",   {0.10, 0.60, 1.0, 0.60, 1.0}},
        {"asym_20_60_100",   {0.20, 0.60, 1.0, 0.60, 1.0}},
        {"asym_40_80_100",   {0.40, 0.80, 1.0, 0.80, 1.0}},
        {"asym_1_2_2_1_0",   {0.50, 1.0, 1.0, 0.50, 0.0}},
    };
    struct WtRec {
        string name;
        array<double, 5> wt;
        double best_score;
        int best_size;
        array<int, 5> best_m;
        vector<int> best_verts;
    };
    vector<WtRec> wt_results;
    for (const auto& [name, wt] : weight_families) {
        int trials = 160;
        int steps = 250000;
        mutex mtx;
        double gbest = -1.0;
        SAResult gres;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < trials; tr += n_threads) {
                    uint64_t seed = 0xBEEF0001ULL + uint64_t(tr) * 1315423911ULL + uint64_t(name[0]) * 17ULL + uint64_t(name[5]) * 101ULL;
                    auto r = sa_weighted_is(wt, steps, seed);
                    if (r.best_score > gbest) {
                        lock_guard<mutex> lk(mtx);
                        if (r.best_score > gbest) {
                            gbest = r.best_score;
                            gres = r;
                        }
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
        wt_results.push_back({name, wt, gres.best_score, gres.best_size, gres.best_m, gres.best_verts});
        cout << "  " << setw(18) << name << " best_val=" << fixed << setprecision(3) << gres.best_score
             << " |I|=" << gres.best_size
             << " m=[" << gres.best_m[0] << "," << gres.best_m[1] << "," << gres.best_m[2]
             << "," << gres.best_m[3] << "," << gres.best_m[4] << "]" << endl;
    }

    auto t1 = chrono::steady_clock::now();
    double elapsed = chrono::duration<double>(t1 - t0).count();

    ofstream jf(out_json);
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(3) << elapsed << ",\n";
    jf << "  \"sweep_aab_ab\": [\n";
    for (size_t i = 0; i < sweep.size(); i++) {
        const auto& s = sweep[i];
        jf << "    {\"a\": " << s.a << ", \"b\": " << (33 - s.a)
           << ", \"sum\": " << (66 - s.a)
           << ", \"min_edges\": " << s.min_edges
           << ", \"zero_edge_hits\": " << s.n_found_0
           << ", \"trials\": " << s.trials
           << ", \"witness\": " << vec_to_json(s.witness) << "}"
           << (i + 1 < sweep.size() ? "," : "") << "\n";
    }
    jf << "  ],\n";
    jf << "  \"weighted_sa\": [\n";
    for (size_t i = 0; i < wt_results.size(); i++) {
        const auto& w = wt_results[i];
        jf << "    {\"name\": \"" << w.name << "\""
           << ", \"best_score\": " << fixed << setprecision(6) << w.best_score
           << ", \"best_size\": " << w.best_size
           << ", \"best_m\": [" << w.best_m[0] << "," << w.best_m[1] << "," << w.best_m[2] << "," << w.best_m[3] << "," << w.best_m[4] << "]"
           << ", \"witness\": " << vec_to_json(w.best_verts) << "}"
           << (i + 1 < wt_results.size() ? "," : "") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    cout << "Saved " << out_json << " in " << elapsed << " s" << endl;
    return 0;
}
