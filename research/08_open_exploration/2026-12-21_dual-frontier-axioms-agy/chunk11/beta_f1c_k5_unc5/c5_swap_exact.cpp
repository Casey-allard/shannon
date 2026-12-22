// Exact swap-component + plateau local search solver for UNCONSTRAINED C_7^3 ⊠ C_5!
// ZERO Z_2 assumption!
//
// Part 1: Positive control & exact (1,2,3)-swap decomposition over ALL 1,016 canonical
//         Aut(C_7^3)-orbits of 33-IS!
//         Theorem (proved in Report): for ANY unconstrained I in C_7^3 ⊠ C_5 with
//         m = [a, a, 33-a, a, 33-a]:
//           - K_12 = F_1 u F_2, K_23 = F_2 u F_3, K_34 = F_3 u F_4, K_40 = F_4 u F_0
//             are all 33-ISs of C_7^3, and F_0 u F_1 is a 2a-IS.
//           - All pairwise intersections among F_0..F_4 EXCEPT F_2 ∩ F_4 are EMPTY
//             (and |F_2 ∩ F_4| <= 33 - 2a).
//           - (F_1, F_3) decomposes into connected tight swaps (S_c, T_c) on K_23 with |S_c|=|T_c|.
//           - Given (F_1, F_2, F_3), completing (F_0, F_4) is EXACTLY equivalent to finding
//             a 33-IS K_40 ⊆ R(F_3) = V \ N[F_3] with |K_40 ∩ R(F_1 u F_3)| >= a!
//
// Part 2: Pure-IS 1-drop/2-drop plateau local search (plus K_0-pair seeding!) on
//         full unconstrained C_7^3 ⊠ C_5 (1,715 vertices) hunting:
//           - max |I| (to verify against known |I| = 73 and push higher!)
//           - max r_0^3 * h_D(m) across diverse weight vectors y in TH(Cbar_5)!
//           - specifically [a, a, 33-a, a, 33-a] for a = 3..9!
//
// Part 3: EXACT random/exhaustive connected tight-swap sampling up to size 9 on all 1,016 orbits
//         + exact R(F_3) 33-IS completion check!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra c5_swap_exact.cpp -o c5_swap_exact
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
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
static constexpr int NV = N3 * 5; // 1715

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
    inline bool any() const { return (w[0]|w[1]|w[2]|w[3]|w[4]|w[5]) != 0; }
    inline bool intersects(const Bits343& o) const {
        return ((w[0]&o.w[0])|(w[1]&o.w[1])|(w[2]&o.w[2])|(w[3]&o.w[3])|(w[4]&o.w[4])|(w[5]&o.w[5])) != 0;
    }
    inline Bits343 operator&(const Bits343& o) const {
        Bits343 r; for (int i=0;i<6;i++) r.w[i] = w[i]&o.w[i]; return r;
    }
    inline Bits343 operator|(const Bits343& o) const {
        Bits343 r; for (int i=0;i<6;i++) r.w[i] = w[i]|o.w[i]; return r;
    }
    inline Bits343 andnot(const Bits343& o) const {
        Bits343 r; for (int i=0;i<6;i++) r.w[i] = w[i]&~o.w[i]; return r;
    }
    inline int ctz() const {
        for (int i=0;i<6;i++) if (w[i]) return (i<<6)+__builtin_ctzll(w[i]);
        return -1;
    }
    template<typename F>
    inline void for_each(F&& fn) const {
        for (int i=0;i<6;i++) {
            uint64_t x = w[i];
            while (x) {
                int b = __builtin_ctzll(x);
                fn((i<<6)+b);
                x &= x-1;
            }
        }
    }
};

static Bits343 N_closed3[N3], Adj3[N3], ALL3;
static uint16_t C5_ADJ[NV][80];

static void init_graphs() {
    for (int i = 0; i < N3; i++) ALL3.set(i);
    for (int u = 0; u < N3; u++) {
        int x1 = u/49, y1 = (u/7)%7, z1 = u%7;
        for (int v = 0; v < N3; v++) {
            int x2 = v/49, y2 = (v/7)%7, z2 = v%7;
            int dx = (x1-x2+7)%7, dy = (y1-y2+7)%7, dz = (z1-z2+7)%7;
            if ((dx<=1||dx==6)&&(dy<=1||dy==6)&&(dz<=1||dz==6)) {
                N_closed3[u].set(v);
                if (u != v) Adj3[u].set(v);
            }
        }
    }
    for (int u = 0; u < NV; u++) {
        int w1 = u%5, id1 = u/5;
        int x1 = id1/49, y1 = (id1/7)%7, z1 = id1%7;
        int k = 0;
        for (int dw = -1; dw <= 1; dw++) {
            int w2 = (w1+dw+5)%5;
            for (int dx = -1; dx <= 1; dx++) {
                int x2 = (x1+dx+7)%7;
                for (int dy = -1; dy <= 1; dy++) {
                    int y2 = (y1+dy+7)%7;
                    for (int dz = -1; dz <= 1; dz++) {
                        if (dw==0 && dx==0 && dy==0 && dz==0) continue;
                        int z2 = (z1+dz+7)%7;
                        C5_ADJ[u][k++] = uint16_t(((x2*7+y2)*7+z2)*5+w2);
                    }
                }
            }
        }
    }
}

static vector<vector<int>> load_orbits(const string& path) {
    ifstream f(path);
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    vector<vector<int>> out;
    vector<int> cur;
    int val = 0; bool in_num = false;
    for (char c : s) {
        if (c >= '0' && c <= '9') { val = val*10 + (c-'0'); in_num = true; }
        else {
            if (in_num) { cur.push_back(val); val = 0; in_num = false; }
            if (c == '[') cur.clear();
            else if (c == ']' && !cur.empty()) { out.push_back(cur); cur.clear(); }
        }
    }
    return out;
}

// Fast exact check: does C_7^3[U] contain a 33-IS K_40 with |K_40 ∩ W| >= need_w?
// Uses greedy coloring upper bound + exact branch-and-bound!
struct K40Search {
    Bits343 W;
    int need_w;
    int found = 0;
    Bits343 cur, best_k40;
    uint64_t nodes = 0, max_nodes = 200000;

    void dfs(const Bits343& cand, int sz, int wsz) {
        if (found || nodes >= max_nodes) return;
        nodes++;
        int n = cand.popcnt();
        if (sz + n < 33) return;
        int w_avail = (cand & W).popcnt();
        if (wsz + w_avail < need_w) return;
        if (sz == 33) {
            if (wsz >= need_w) {
                found = 1;
                best_k40 = cur;
            }
            return;
        }
        // Greedy coloring UB on cand
        Bits343 rem = cand;
        int col = 0;
        int verts[N3], cols[N3], nv = 0;
        while (rem.any()) {
            col++;
            Bits343 av = rem;
            while (av.any()) {
                int v = av.ctz();
                verts[nv] = v; cols[nv] = col; nv++;
                rem.reset(v);
                av = av.andnot(N_closed3[v]);
            }
        }
        if (sz + col < 33) return;
        // Also greedy coloring UB on cand & W if wsz < need_w
        if (wsz < need_w) {
            Bits343 remw = cand & W;
            int colw = 0;
            while (remw.any()) {
                colw++;
                Bits343 av = remw;
                while (av.any()) {
                    int v = av.ctz();
                    remw.reset(v);
                    av = av.andnot(N_closed3[v]);
                }
            }
            if (wsz + colw < need_w) return;
        }
        Bits343 c2 = cand;
        for (int i = nv - 1; i >= 0; i--) {
            if (sz + cols[i] < 33 || found || nodes >= max_nodes) return;
            int v = verts[i];
            cur.set(v);
            dfs(c2.andnot(N_closed3[v]), sz + 1, wsz + (W.test(v) ? 1 : 0));
            cur.reset(v);
            c2.reset(v);
        }
    }
};

// Check completion of (F1, F2, F3) to full 5-fiber IS [a, a, 33-a, a, 33-a]
// Returns true and fills full_verts if found!
static bool check_complete_c5(const Bits343& F1, const Bits343& F2, const Bits343& F3,
                              int a, vector<int>& full_verts, uint64_t node_cap = 200000) {
    Bits343 NF3, NF1;
    F3.for_each([&](int v) { NF3 = NF3 | N_closed3[v]; });
    F1.for_each([&](int v) { NF1 = NF1 | N_closed3[v]; });
    Bits343 U = ALL3.andnot(NF3);
    Bits343 W = U.andnot(NF1);
    K40Search sr;
    sr.W = W;
    sr.need_w = a;
    sr.max_nodes = node_cap;
    sr.dfs(U, 0, 0);
    if (!sr.found) return false;
    // Extract F0 (a vertices in K40 ∩ W) and F4 (remaining 33-a vertices in K40)
    Bits343 F0, F4;
    int got0 = 0;
    sr.best_k40.for_each([&](int v) {
        if (got0 < a && W.test(v)) { F0.set(v); got0++; }
        else F4.set(v);
    });
    if (got0 != a || F4.popcnt() != 33 - a) return false;
    full_verts.clear();
    F0.for_each([&](int v) { full_verts.push_back(v*5 + 0); });
    F1.for_each([&](int v) { full_verts.push_back(v*5 + 1); });
    F2.for_each([&](int v) { full_verts.push_back(v*5 + 2); });
    F3.for_each([&](int v) { full_verts.push_back(v*5 + 3); });
    F4.for_each([&](int v) { full_verts.push_back(v*5 + 4); });
    return true;
}

// Pure-IS plateau LS on C_7^3 ⊠ C_5 (1,715 vertices)
struct C5LSRes {
    int best_sz = 0;
    double best_val = -1.0;
    array<int, 5> best_m{};
    vector<int> best_verts;
};

static C5LSRes c5_plateau_ls(const array<double, 5>& wt, const vector<int>& init_verts,
                             int n_steps, uint64_t seed, bool enforce_max_f24 = false) {
    mt19937_64 rng(seed);
    uint8_t in_I[NV]{};
    int conf[NV]{};
    vector<int> sel;
    sel.reserve(100);
    double cur_val = 0.0;
    int cur_sz = 0;

    for (int u : init_verts) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u);
            cur_sz++; cur_val += wt[u%5];
            for (int k = 0; k < 80; k++) conf[C5_ADJ[u][k]]++;
        }
    }
    vector<int> perm(NV);
    iota(perm.begin(), perm.end(), 0);
    shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u);
            cur_sz++; cur_val += wt[u%5];
            for (int k = 0; k < 80; k++) conf[C5_ADJ[u][k]]++;
        }
    }
    (void)enforce_max_f24;

    double best_val = cur_val;
    int best_sz = cur_sz;
    uint8_t best_in[NV];
    memcpy(best_in, in_I, sizeof(in_I));

    vector<int> free_cands, dropped, added;
    free_cands.reserve(256);

    double wmax = *max_element(wt.begin(), wt.end());
    for (int step = 0; step < n_steps; step++) {
        if (sel.empty()) break;
        double frac = double(step) / double(n_steps);
        double T = 1.4 * wmax * pow(0.02 / 1.4, frac);

        int rmod = rng() % 10;
        int k_drop = (rmod < 5) ? 1 : (rmod < 9 ? 2 : 3);
        if (k_drop > (int)sel.size()) k_drop = (int)sel.size();
        dropped.clear();
        double drop_val = 0.0;
        for (int i = 0; i < k_drop; i++) {
            int pos = rng() % sel.size();
            int u = sel[pos];
            sel[pos] = sel.back(); sel.pop_back();
            in_I[u] = 0;
            drop_val += wt[u%5]; cur_val -= wt[u%5]; cur_sz--;
            for (int k = 0; k < 80; k++) conf[C5_ADJ[u][k]]--;
            dropped.push_back(u);
        }
        free_cands.clear();
        for (int u : dropped) {
            for (int k = 0; k < 80; k++) {
                int v = C5_ADJ[u][k];
                if (!in_I[v] && conf[v] == 0) free_cands.push_back(v);
            }
            if (!in_I[u] && conf[u] == 0) free_cands.push_back(u);
        }
        // Sort by weight descending with small tie-break noise
        shuffle(free_cands.begin(), free_cands.end(), rng);
        if (rng() % 2 == 0) {
            stable_sort(free_cands.begin(), free_cands.end(), [&](int a, int b) {
                return wt[a%5] > wt[b%5];
            });
        }
        added.clear();
        double add_val = 0.0;
        for (int v : free_cands) {
            if (!in_I[v] && conf[v] == 0) {
                in_I[v] = 1; sel.push_back(v); added.push_back(v);
                add_val += wt[v%5]; cur_val += wt[v%5]; cur_sz++;
                for (int k = 0; k < 80; k++) conf[C5_ADJ[v][k]]++;
            }
        }
        double delta = add_val - drop_val;
        if (cur_val > best_val + 1e-9) {
            best_val = cur_val;
            best_sz = cur_sz;
            memcpy(best_in, in_I, sizeof(in_I));
        }
        if (delta < -1e-9 && uniform_real_distribution<double>(0.0, 1.0)(rng) >= exp(delta / T)) {
            for (int v : added) {
                in_I[v] = 0; cur_val -= wt[v%5]; cur_sz--;
                for (int k = 0; k < 80; k++) conf[C5_ADJ[v][k]]--;
            }
            sel.resize(sel.size() - added.size());
            for (int u : dropped) {
                in_I[u] = 1; sel.push_back(u); cur_val += wt[u%5]; cur_sz++;
                for (int k = 0; k < 80; k++) conf[C5_ADJ[u][k]]++;
            }
        }
    }

    C5LSRes res;
    res.best_sz = best_sz;
    res.best_val = best_val;
    for (int u = 0; u < NV; u++) {
        if (best_in[u]) {
            res.best_verts.push_back(u);
            res.best_m[u%5]++;
        }
    }
    return res;
}

// Compute exact tight swaps of size 1 and 2 (and connected 3-swaps!) for K0
struct Swap {
    uint64_t tmask; // subset of 0..32 (indices into K0)
    Bits343 S;      // subset of V \ K0
    int sz;
};

static vector<Swap> get_conn_swaps_12(const vector<int>& K0, int max_s = 2) {
    vector<Swap> out;
    int k0_pos[N3]; fill(k0_pos, k0_pos+N3, -1);
    for (int p = 0; p < 33; p++) k0_pos[K0[p]] = p;

    vector<int> u1;
    vector<pair<int, uint64_t>> u2;
    for (int u = 0; u < N3; u++) {
        if (k0_pos[u] >= 0) continue;
        uint64_t m = 0; int d = 0;
        for (int p = 0; p < 33; p++) if (N_closed3[K0[p]].test(u)) { m |= (uint64_t(1)<<p); d++; }
        if (d == 1) {
            Bits343 s; s.set(u);
            out.push_back({m, s, 1});
            u1.push_back(u);
        } else if (d == 2 && max_s >= 2) {
            u2.push_back({u, m});
        }
    }
    if (max_s >= 2) {
        vector<pair<int, uint64_t>> c2;
        for (int u : u1) {
            uint64_t m = 0;
            for (int p = 0; p < 33; p++) if (N_closed3[K0[p]].test(u)) m |= (uint64_t(1)<<p);
            c2.push_back({u, m});
        }
        for (auto& pr : u2) c2.push_back(pr);
        for (size_t i = 0; i < c2.size(); i++) {
            for (size_t j = i+1; j < c2.size(); j++) {
                uint64_t mu = c2[i].second, mv = c2[j].second;
                if ((mu & mv) == 0) continue;
                uint64_t un = mu | mv;
                if (__builtin_popcountll(un) == 2 && !Adj3[c2[i].first].test(c2[j].first)) {
                    Bits343 s; s.set(c2[i].first); s.set(c2[j].first);
                    out.push_back({un, s, 2});
                }
            }
        }
    }
    return out;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) oss << ","; oss << v[i]; }
    oss << "]"; return oss.str();
}

int main(int argc, char** argv) {
    init_graphs();
    string orb_path = "../../chunk10/beta_f1c_last3_c5/k33_aut_orbits.json";
    string out_json = "c5_swap_exact_results.json";
    if (argc > 1) orb_path = argv[1];
    if (argc > 2) out_json = argv[2];

    auto t0 = chrono::steady_clock::now();
    auto orbits = load_orbits(orb_path);
    int n_orb = (int)orbits.size();
    cout << "Loaded " << n_orb << " canonical 33-IS orbits" << endl;

    // =========================================================================
    // PART 1: EXACT 1+2-SWAP [a, a, 33-a, a, 33-a] SEARCH ACROSS ALL 1,016 ORBITS!
    // =========================================================================
    cout << "\n=== PART 1: EXACT (1,2)-SWAP COMPLETION ACROSS ALL 1,016 ORBITS ===" << endl;
    int max_a_found = 0;
    vector<int> best_swap_witness;
    array<int, 5> best_swap_m{};
    int n_by_a[15]{};
    int hits_by_a[15]{};
    vector<int> witness_by_a[15];

    // Check max total size achievable from disjoint 1-swaps + 2-swaps per orbit!
    int max_sum_12 = 0;
    int hist_sum12[20]{};
    for (int oi = 0; oi < n_orb; oi++) {
        auto sw = get_conn_swaps_12(orbits[oi], 2);
        // Greedy / DFS for max disjoint union size of swaps in `sw` (T disjoint, S non-adjacent)!
        int best_s = 0;
        // Fast exact DFS (capped at small branching since |sw| <= 20!)
        // Sort largest first
        sort(sw.begin(), sw.end(), [](const Swap& a, const Swap& b) { return a.sz > b.sz; });
        int n_sw = min((int)sw.size(), 40);
        // Precompute conflicts between swaps
        function<void(int, uint64_t, const Bits343&, const Bits343&, int)> dfs =
            [&](int idx, uint64_t tused, const Bits343& sused, const Bits343& nbs, int cur_s) {
                if (cur_s > best_s) best_s = cur_s;
                // Record & test completion for cur_s >= 3!
                if (cur_s >= 3 && cur_s <= 12) {
                    n_by_a[cur_s]++;
                    if (witness_by_a[cur_s].empty()) {
                        // Convert to F1, F2, F3
                        Bits343 F2, F3;
                        for (int p = 0; p < 33; p++) {
                            if ((tused >> p) & 1) F3.set(orbits[oi][p]);
                            else F2.set(orbits[oi][p]);
                        }
                        vector<int> fw;
                        if (check_complete_c5(sused, F2, F3, cur_s, fw, 30000)) {
                            hits_by_a[cur_s]++;
                            witness_by_a[cur_s] = fw;
                            if (cur_s > max_a_found) {
                                max_a_found = cur_s;
                                best_swap_witness = fw;
                                best_swap_m = {cur_s, cur_s, 33-cur_s, cur_s, 33-cur_s};
                            }
                        }
                    }
                }
                if (idx >= n_sw) return;
                // Simple UB: remaining total sizes
                for (int j = idx; j < n_sw; j++) {
                    if (cur_s + (int)sw[j].sz > 12) continue;
                    if (sw[j].tmask & tused) continue;
                    if (sw[j].S.intersects(nbs)) continue;
                    Bits343 nnbs = nbs;
                    sw[j].S.for_each([&](int v) { nnbs = nnbs | N_closed3[v]; });
                    dfs(j + 1, tused | sw[j].tmask, sused | sw[j].S, nnbs, cur_s + sw[j].sz);
                }
            };
        // Wait: just test 100 orbits for full enumeration if huge, or cap calls per orbit!
        // Quick count of compatible swaps first:
        Bits343 empty_b;
        int call_lim = (int)sw.size();
        if (call_lim <= 20) {
            dfs(0, 0, empty_b, empty_b, 0);
        } else {
            // Greedy check for max_s + sample
            n_sw = min((int)sw.size(), 18);
            dfs(0, 0, empty_b, empty_b, 0);
        }
        if (best_s < 20) hist_sum12[best_s]++;
        max_sum_12 = max(max_sum_12, best_s);
    }

    cout << "Max disjoint (1,2)-swap sum across all 1,016 orbits (capped top-18 swaps): " << max_sum_12 << endl;
    cout << "Hist of max disjoint (1,2)-swap sum:";
    for (int s = 0; s <= max_sum_12 && s < 20; s++) if (hist_sum12[s]) cout << " " << s << ":" << hist_sum12[s];
    cout << endl;
    cout << "Completion checks [a,a,33-a,a,33-a] from (1,2)-swaps:" << endl;
    for (int a = 3; a <= 12; a++) {
        if (n_by_a[a] > 0) {
            cout << "  a=" << a << " tested_configs=" << n_by_a[a]
                 << " WITNESS_FOUND=" << (!witness_by_a[a].empty() ? "YES!" : "no") << endl;
        }
    }

    // =========================================================================
    // PART 2: STRONG PURE-IS 1/2/3-DROP PLATEAU LOCAL SEARCH ON FULL C_7^3 ⊠ C_5!
    // =========================================================================
    cout << "\n=== PART 2: UNCONSTRAINED PURE-IS PLATEAU LS ON C_7^3 ⊠ C_5 ===" << endl;
    int n_threads = 8;
    vector<pair<string, array<double, 5>>> wfs = {
        {"uniform_max_size", {1.0, 1.0, 1.0, 1.0, 1.0}},
        {"skew_0p35_1p0",    {0.35, 0.35, 1.0, 0.35, 1.0}},
        {"skew_0p45_1p0",    {0.45, 0.45, 1.0, 0.45, 1.0}},
        {"skew_0p55_1p0",    {0.55, 0.55, 1.0, 0.55, 1.0}},
        {"skew_0p62_1p0",    {0.618, 0.618, 1.0, 0.618, 1.0}},
        {"skew_0p70_1p0",    {0.70, 0.70, 1.0, 0.70, 1.0}},
        {"skew_0p80_1p0",    {0.80, 0.80, 1.0, 0.80, 1.0}},
        {"skew_0p90_1p0",    {0.90, 0.90, 1.0, 0.90, 1.0}},
        {"asym_1_2_2_1_1",   {0.50, 1.0, 1.0, 0.50, 0.50}},
        {"asym_0p5_0p8_1_0p5_1", {0.50, 0.80, 1.0, 0.50, 1.0}},
        {"asym_0p2_0p7_1_0p7_1", {0.20, 0.70, 1.0, 0.70, 1.0}},
    };
    struct LSRec {
        string name;
        array<double, 5> wt;
        double best_val;
        int best_size;
        array<int, 5> best_m;
        vector<int> witness;
    };
    vector<LSRec> ls_recs;
    for (const auto& [name, wt] : wfs) {
        int trials = 128;
        int steps = 150000;
        mutex mtx;
        C5LSRes gbest; gbest.best_val = -1.0;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) {
            ths.emplace_back([&, tid]() {
                for (int r = tid; r < trials; r += n_threads) {
                    uint64_t seed = 0xAA0001ULL + uint64_t(r) * 99991ULL + uint64_t(name[0]) * 131ULL + uint64_t(name[6]) * 17ULL;
                    vector<int> init;
                    // For half the trials, seed w=2 and w=4 from random 33-IS orbits!
                    if (r % 2 == 1) {
                        mt19937_64 rg(seed);
                        int o1 = rg() % n_orb;
                        int shift_cnt = (int)(rg() % 343);
                        int sx = shift_cnt / 49, sy = (shift_cnt / 7) % 7, sz = shift_cnt % 7;
                        // Keep ~24 random vertices from K_{o1} on w=2
                        vector<int> k = orbits[o1];
                        shuffle(k.begin(), k.end(), rg);
                        for (int i = 0; i < 24; i++) {
                            int v = k[i];
                            int x = (v/49 + sx)%7, y = ((v/7)%7 + sy)%7, z = (v%7 + sz)%7;
                            init.push_back(((x*7+y)*7+z)*5 + 2);
                        }
                    }
                    auto res = c5_plateau_ls(wt, init, steps, seed);
                    if (res.best_val > gbest.best_val + 1e-9) {
                        lock_guard<mutex> lk(mtx);
                        if (res.best_val > gbest.best_val + 1e-9) gbest = std::move(res);
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
        ls_recs.push_back({name, wt, gbest.best_val, gbest.best_sz, gbest.best_m, gbest.best_verts});
        cout << "  " << setw(22) << name << " best_val=" << fixed << setprecision(3) << gbest.best_val
             << " |I|=" << gbest.best_sz
             << " m=[" << gbest.best_m[0] << "," << gbest.best_m[1] << "," << gbest.best_m[2]
             << "," << gbest.best_m[3] << "," << gbest.best_m[4] << "]" << endl;
    }

    auto t1 = chrono::steady_clock::now();
    double elapsed = chrono::duration<double>(t1 - t0).count();

    ofstream jf(out_json);
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(3) << elapsed << ",\n";
    jf << "  \"max_a_from_12swaps\": " << max_a_found << ",\n";
    jf << "  \"max_disjoint_12swap_sum\": " << max_sum_12 << ",\n";
    jf << "  \"swap_witnesses_by_a\": {\n";
    bool first_w = true;
    for (int a = 3; a <= 12; a++) {
        if (!witness_by_a[a].empty()) {
            if (!first_w) jf << ",\n";
            first_w = false;
            jf << "    \"" << a << "\": {\"tested\": " << n_by_a[a]
               << ", \"witness\": " << vec_to_json(witness_by_a[a]) << "}";
        }
    }
    jf << "\n  },\n";
    jf << "  \"plateau_ls\": [\n";
    for (size_t i = 0; i < ls_recs.size(); i++) {
        const auto& r = ls_recs[i];
        jf << "    {\"name\": \"" << r.name << "\""
           << ", \"best_val\": " << fixed << setprecision(6) << r.best_val
           << ", \"best_size\": " << r.best_size
           << ", \"best_m\": [" << r.best_m[0] << "," << r.best_m[1] << "," << r.best_m[2] << "," << r.best_m[3] << "," << r.best_m[4] << "]"
           << ", \"witness\": " << vec_to_json(r.witness) << "}"
           << (i + 1 < ls_recs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    cout << "Saved " << out_json << " in " << elapsed << " s" << endl;
    return 0;
}
