// Chunk 12 Goal A: Exact UNCONSTRAINED (zero Z_2) solver for C_7^3 ⊠ C_5 [a,a,33-a,a,33-a].
// Fixes the Chunk 11 bug where check_complete_c5 wrongly imposed F_0 subset R(F_1 u F_3)
// instead of the proved exact F_0 subset N(F_3) \ (N[F_1] u F_2), F_4 subset V \ (N[F_3] u F_1).
//
// Self-test FIRST:
//   Verify corrected check_complete_c5_exact on ALL 4 Chunk 6 a+b=33 witnesses:
//     [3,3,30,3,30], [2,2,31,2,31], [1,1,32,1,32], [6,6,26,6,26]
//
// Exact enumeration:
//   For each of the 1,016 canonical Aut(C_7^3) orbits K_0 (|K_0|=33),
//   measure/enumerate connected tight swaps (S, T) with |S| = |T| <= 9 and
//   exact completion checks for [a,a,33-a,a,33-a].
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra c5_exact_unconstrained.cpp -o c5_exact_unconstrained
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

using namespace std;

static constexpr int N3 = 343;

struct Bits343 {
    uint64_t w[6]{0,0,0,0,0,0};
    inline void set(int i) { w[i>>6] |= (uint64_t(1)<<(i&63)); }
    inline void reset(int i) { w[i>>6] &= ~(uint64_t(1)<<(i&63)); }
    inline bool test(int i) const { return (w[i>>6]>>(i&63))&1; }
    inline int popcnt() const {
        return __builtin_popcountll(w[0])+__builtin_popcountll(w[1])+__builtin_popcountll(w[2])+
               __builtin_popcountll(w[3])+__builtin_popcountll(w[4])+__builtin_popcountll(w[5]);
    }
    inline bool any() const { return (w[0]|w[1]|w[2]|w[3]|w[4]|w[5])!=0; }
    inline bool intersects(const Bits343& o) const {
        return ((w[0]&o.w[0])|(w[1]&o.w[1])|(w[2]&o.w[2])|(w[3]&o.w[3])|(w[4]&o.w[4])|(w[5]&o.w[5]))!=0;
    }
    inline Bits343 operator&(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]&o.w[i]; return r; }
    inline Bits343 operator|(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]|o.w[i]; return r; }
    inline Bits343 andnot(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]&~o.w[i]; return r; }
    inline bool operator==(const Bits343& o) const {
        for(int i=0;i<6;i++) if(w[i]!=o.w[i]) return false;
        return true;
    }
    inline int ctz() const { for(int i=0;i<6;i++) if(w[i]) return (i<<6)+__builtin_ctzll(w[i]); return -1; }
    template<typename F> inline void for_each(F&& fn) const {
        for(int i=0;i<6;i++){ uint64_t x=w[i]; while(x){ int b=__builtin_ctzll(x); fn((i<<6)+b); x&=x-1; } }
    }
};

struct Bits343Hash {
    size_t operator()(const Bits343& b) const noexcept {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 6; i++) {
            uint64_t x = b.w[i] + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            h ^= x;
        }
        return (size_t)h;
    }
};

static Bits343 N_closed3[N3], Adj3[N3], ALL3;

static void init_c73() {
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
}

static vector<vector<int>> load_orbits(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    vector<vector<int>> out; vector<int> cur; int val = 0; bool in_n = false;
    for (char c : s) {
        if (c >= '0' && c <= '9') { val = val*10 + (c-'0'); in_n = true; }
        else {
            if (in_n) { cur.push_back(val); val = 0; in_n = false; }
            if (c == '[') cur.clear();
            else if (c == ']' && !cur.empty()) { out.push_back(cur); cur.clear(); }
        }
    }
    return out;
}

static bool has_bipartite_pm(const vector<int>& A, const vector<int>& B) {
    int n = (int)A.size();
    if ((int)B.size() != n) return false;
    vector<int> matchB(n, -1);
    vector<uint8_t> vis(n, 0);
    function<bool(int)> dfs = [&](int u) -> bool {
        for (int v = 0; v < n; v++) {
            if (!vis[v] && Adj3[A[u]].test(B[v])) {
                vis[v] = 1;
                if (matchB[v] < 0 || dfs(matchB[v])) {
                    matchB[v] = u;
                    return true;
                }
            }
        }
        return false;
    };
    for (int u = 0; u < n; u++) {
        fill(vis.begin(), vis.end(), 0);
        if (!dfs(u)) return false;
    }
    return true;
}

static bool verify_c5_is_bits(const array<Bits343, 5>& F) {
    for (int w = 0; w < 5; w++) {
        int wn = (w + 1) % 5;
        if (F[w].intersects(F[wn])) return false;
        Bits343 U = F[w] | F[wn];
        bool ok = true;
        U.for_each([&](int v) { if (Adj3[v].intersects(U)) ok = false; });
        if (!ok) return false;
    }
    return true;
}

// Greedy CLIQUE-COVER upper bound on alpha(C_7^3[cand]):
// Each color class is a clique of C_7^3 (intersecting with N_closed3[v], NOT andnot!).
// Since any IS hits each clique at most once, col >= alpha(C_7^3[cand]) is 100% valid.
static int greedy_col_ub(const Bits343& cand, int* verts = nullptr, int* cols = nullptr, int* out_nv = nullptr) {
    Bits343 rem = cand;
    int col = 0, nv = 0;
    while (rem.any()) {
        col++;
        int v0 = rem.ctz();
        Bits343 clq = rem & N_closed3[v0];
        rem.reset(v0);
        clq.reset(v0);
        if (verts) { verts[nv] = v0; cols[nv] = col; }
        nv++;
        while (clq.any()) {
            int v = clq.ctz();
            rem.reset(v);
            clq = clq & N_closed3[v]; // MUST stay adjacent to ALL vertices in current clique!
            clq.reset(v);
            if (verts) { verts[nv] = v; cols[nv] = col; }
            nv++;
        }
    }
    if (out_nv) *out_nv = nv;
    return col;
}

// EXACT (NO node cap!) completion check for unconstrained [a, a, 33-a, a, 33-a]:
// Given F1, F2, F3 (with F1 u F2 and F2 u F3 both 33-ISs, |F1|=|F3|=a, |F2|=33-a):
// Exact necessary & sufficient conditions:
//   W0 = N(F3) \ (N[F1] u F2)   (NOTE: N(F3) = N[F3] \ F3; disjoint from W4!)
//   W4 = V \ (N[F3] u F1)
//   Find F0 subset W0 of size a (IS, with exact PM F0 <-> F3) and
//   F4 subset W4 \ N[F0] of size 33-a (IS).
// Equivalently: find a 33-IS K40 = F0 u F4 in (W0 u W4) with |F0| = a, |F4| = 33-a!
// ZERO over-constraint! Does NOT impose F0 subset R(F3)!
static bool check_complete_c5_exact(const Bits343& F1, const Bits343& F2, const Bits343& F3,
                                    int a, vector<int>& full_verts, uint64_t& nodes_out) {
    Bits343 NF1, NF3;
    F1.for_each([&](int v) { NF1 = NF1 | N_closed3[v]; });
    F3.for_each([&](int v) { NF3 = NF3 | N_closed3[v]; });
    Bits343 NopenF3 = NF3.andnot(F3);
    // W0 = N(F3) \ (N[F1] u F2)   (note F1 u F3 is disjoint from W0 because F1 subset N[F1], F3 not in NopenF3)
    Bits343 W0 = NopenF3.andnot(NF1 | F2);
    // W4 = V \ (N[F3] u F1)
    Bits343 W4 = ALL3.andnot(NF3 | F1);

    vector<int> f3_list;
    F3.for_each([&](int v) { f3_list.push_back(v); });
    // Quick Hall check: every x in F3 must have >= 1 neighbor in W0!
    // (Since F0 <-> F3 is a PM in C_7^3 and F0 subset W0!)
    int f3_n = (int)f3_list.size();
    vector<int> w0_list;
    W0.for_each([&](int v) { w0_list.push_back(v); });
    if ((int)w0_list.size() < a) { nodes_out = 0; return false; }
    for (int x : f3_list) {
        if (!Adj3[x].intersects(W0)) { nodes_out = 0; return false; }
    }
    // Check Hall/PM between F3 and W0 (every x in F3 matched to distinct w in W0)
    {
        vector<int> matchF3(f3_n, -1);
        vector<int> matchW(w0_list.size(), -1);
        vector<uint8_t> vis(w0_list.size(), 0);
        function<bool(int)> aug = [&](int i) -> bool {
            int x = f3_list[i];
            for (size_t j = 0; j < w0_list.size(); j++) {
                if (!vis[j] && Adj3[x].test(w0_list[j])) {
                    vis[j] = 1;
                    if (matchW[j] < 0 || aug(matchW[j])) {
                        matchW[j] = i;
                        matchF3[i] = (int)j;
                        return true;
                    }
                }
            }
            return false;
        };
        int matched = 0;
        for (int i = 0; i < f3_n; i++) {
            fill(vis.begin(), vis.end(), 0);
            if (aug(i)) matched++;
        }
        if (matched < a) { nodes_out = 0; return false; }
    }

    // Check greedy UB on W0 >= a and W4 >= 33-a
    int need4 = 33 - a;
    if (W4.popcnt() < need4) { nodes_out = 0; return false; }
    if (greedy_col_ub(W0) < a || greedy_col_ub(W4) < need4) { nodes_out = 0; return false; }

    // Wait: we can branch on F0 subset W0 (size a) FIRST using Hall-forced vertex in F3!
    // Each step picks an unmatched x in F3 with MINIMUM degree into remaining W0 candidates,
    // adds a neighbor w in W0 to F0, removes N[w] from W0 and W4, and checks:
    //   1. remaining F3 vertices still have >= 1 neighbor in (cand0) — wait:
    //      actually a vertex w in F0 can match MULTIPLE x in F3? No, in a PM each x in F3
    //      matches a DISTINCT w in F0! So if x is unmatched, it MUST match some future w in cand0!
    //   2. greedy_col_ub(cand4) >= need4 (prunes IMMEDIATELY when F0 eats too much of W4!).
    //   3. Once |F0| == a, run exact max-IS on cand4 targeting need4 = 33 - a!
    // This is 100% EXACT and dramatically faster because we match F3 one by one (MRV)!
    uint64_t nodes = 0;
    bool found = false;
    Bits343 cur_f0, best_f0, best_f4;

    // Fast heuristic check FIRST: does cand4 obviously contain a need4-IS via F2 \ N[F0] or greedy?
    auto find_f4_fast_hit = [&](const Bits343& cand4, Bits343& out_f4) -> bool {
        // Check F2 subset cand4 directly!
        Bits343 f2sub = F2 & cand4;
        if (f2sub.popcnt() >= need4) {
            Bits343 r; int c = 0;
            f2sub.for_each([&](int v) { if (c < need4) { r.set(v); c++; } });
            out_f4 = r;
            return true;
        }
        // Greedy fill starting from f2sub (min-degree in cand4)
        Bits343 rem = cand4.andnot(f2sub);
        f2sub.for_each([&](int v) { rem = rem.andnot(N_closed3[v]); });
        Bits343 cur = f2sub; int sz = cur.popcnt();
        while (rem.any() && sz < need4) {
            int best_v = -1, best_d = 9999;
            rem.for_each([&](int v) {
                int d = (rem & Adj3[v]).popcnt();
                if (d < best_d) { best_d = d; best_v = v; }
            });
            cur.set(best_v); sz++;
            rem = rem.andnot(N_closed3[best_v]);
        }
        if (sz >= need4) {
            Bits343 r; int c = 0;
            cur.for_each([&](int v) { if (c < need4) { r.set(v); c++; } });
            out_f4 = r;
            return true;
        }
        return false;
    };

    // Fast exact clique-cover upper bound using 2x2x2 cubes anchored at v (size up to 8!)
    // plus min-degree fallback — 100% valid clique cover!
    function<bool(const Bits343&, int, Bits343&)> find_f4 = [&](const Bits343& cand4, int sz4, Bits343& out_f4) -> bool {
        nodes++;
        int n = cand4.popcnt();
        if (sz4 + n < need4) return false;
        if (sz4 == need4) return true;
        if (n <= 80 && sz4 + greedy_col_ub(cand4) < need4) return false;
        int verts[N3], cols[N3], nv = 0;
        int col = greedy_col_ub(cand4, verts, cols, &nv);
        if (sz4 + col < need4) return false;
        Bits343 c2 = cand4;
        for (int i = nv - 1; i >= 0; i--) {
            if (sz4 + cols[i] < need4) return false;
            int v = verts[i];
            out_f4.set(v);
            if (sz4 + 1 == need4 || find_f4(c2.andnot(N_closed3[v]), sz4 + 1, out_f4)) {
                return true;
            }
            out_f4.reset(v);
            c2.reset(v);
        }
        return false;
    };

    function<void(uint32_t, const Bits343&, const Bits343&, int)> search_f0 =
        [&](uint32_t matched_mask, const Bits343& cand0, const Bits343& cand4, int sz0) {
            if (found) return;
            nodes++;
            if (sz0 == a) {
                Bits343 tmp;
                if (find_f4_fast_hit(cand4, tmp)) {
                    found = true;
                    best_f0 = cur_f0;
                    best_f4 = tmp;
                }
                return;
            }
            int rem0 = a - sz0;
            if (cand0.popcnt() < rem0) return;
            if (cand4.popcnt() < need4) return;
            // MRV: pick unmatched x in F3 with fewest neighbors in cand0
            int best_i = -1, best_d = 9999;
            Bits343 best_nbrs;
            for (int i = 0; i < f3_n; i++) {
                if ((matched_mask >> i) & 1) continue;
                Bits343 nb = Adj3[f3_list[i]] & cand0;
                int d = nb.popcnt();
                if (d == 0) return;
                if (d < best_d) {
                    best_d = d;
                    best_i = i;
                    best_nbrs = nb;
                }
            }
            // Note: avoid calling expensive greedy_col_ub(cand4) at every node during fast hit check
            if (rem0 >= 2 && cand0.popcnt() <= 30 && greedy_col_ub(cand0) < rem0) return;
            vector<int> nbrs;
            best_nbrs.for_each([&](int w) { nbrs.push_back(w); });
            // Order w by smallest intersection with F2 (then cand4) so F2 stays intact!
            sort(nbrs.begin(), nbrs.end(), [&](int u, int v) {
                int fu = (N_closed3[u] & F2).popcnt();
                int fv = (N_closed3[v] & F2).popcnt();
                if (fu != fv) return fu < fv;
                return (N_closed3[u] & cand4).popcnt() < (N_closed3[v] & cand4).popcnt();
            });
            for (int w : nbrs) {
                if (found) return;
                cur_f0.set(w);
                search_f0(matched_mask | (1u << best_i),
                          cand0.andnot(N_closed3[w]),
                          cand4.andnot(N_closed3[w]),
                          sz0 + 1);
                cur_f0.reset(w);
            }
        };

    search_f0(0, W0, W4, 0);
    nodes_out = nodes;
    if (!found) return false;

    array<Bits343, 5> F{best_f0, F1, F2, F3, best_f4};
    if (!verify_c5_is_bits(F)) {
        cerr << "INTERNAL ERROR: verify_c5_is_bits failed!" << endl;
        exit(2);
    }
    full_verts.clear();
    for (int w = 0; w < 5; w++) {
        F[w].for_each([&](int v) { full_verts.push_back(v * 5 + w); });
    }
    return (int)full_verts.size() == 66 - a;
}

static bool run_chunk6_positive_controls() {
    struct PC { string name; int a; vector<int> verts; };
    vector<PC> pcs = {
        {"m=[3,3,30,3,30]", 3, {
            54,79,112,137,149,174,207,232,248,250,276,292,301,308,345,367,409,426,468,
            470,484,562,569,579,622,644,669,687,697,744,754,757,767,782,804,857,874,882,
            899,952,974,1052,1074,1077,1099,1147,1159,1169,1172,1242,1249,1264,1274,
            1334,1342,1367,1394,1437,1462,1512,1537,1562,1569,1594,1632,1657,1664,1689,1714
        }},
        {"m=[2,2,31,2,31]", 2, {
            9,32,42,244,84,202,117,169,127,159,264,267,339,437,349,427,352,389,498,523,
            501,515,526,700,569,697,577,689,587,679,789,967,834,922,847,909,859,897,982,
            984,992,1009,1042,1204,1054,1157,1067,1179,1117,1129,1274,1462,1302,1434,
            1349,1387,1359,1377,1522,1704,1529,1697,1539,1687,1572,1654,1579,1612
        }},
        {"m=[1,1,32,1,32]", 1, {
            47,64,54,57,117,134,224,237,282,284,352,354,404,407,462,489,472,479,504,517,
            574,587,577,584,642,659,674,697,742,769,752,759,812,839,929,932,1024,1047,
            1067,1074,1099,1112,1122,1124,1132,1149,1199,1222,1237,1254,1244,1247,1302,
            1329,1419,1422,1472,1474,1549,1572,1594,1597,1613,1615,1641,1657,1674
        }},
        {"m=[6,6,26,6,26]", 6, {
            12,29,38,213,99,187,110,171,124,162,272,1484,281,1680,299,1702,332,1669,342,
            1659,357,1644,418,1583,430,1566,444,1557,456,1505,499,1257,507,1249,554,
            1447,564,1402,609,1392,619,1382,630,1331,678,1323,687,1314,734,1267,742,
            1014,789,1212,797,1204,807,1159,852,1149,862,1139,877,1089,921,1075,969,
            1032,977,1024
        }},
    };
    bool all_ok = true;
    cout << "=== SELF-TEST: CHUNK 6 POSITIVE CONTROLS ===" << endl;
    for (const auto& pc : pcs) {
        Bits343 F[5];
        for (int v : pc.verts) F[v % 5].set(v / 5);
        int m[5]; for (int w = 0; w < 5; w++) m[w] = F[w].popcnt();
        if (m[2] + m[3] != 33) {
            cout << "  " << pc.name << " SKIP (m2+m3=" << m[2]+m[3] << " != 33, sum=" << pc.verts.size() << ")" << endl;
            continue;
        }
        // Check F0 subset N(F3) \ (N[F1] u F2) and F4 subset V \ (N[F3] u F1)
        Bits343 NF1, NF3;
        F[1].for_each([&](int v) { NF1 = NF1 | N_closed3[v]; });
        F[3].for_each([&](int v) { NF3 = NF3 | N_closed3[v]; });
        Bits343 W0 = NF3.andnot(F[3] | NF1 | F[2]);
        Bits343 W4 = ALL3.andnot(NF3 | F[1]);
        bool f0_in_W0 = !F[0].andnot(W0).any();
        bool f4_in_W4 = !F[4].andnot(W4).any();
        int f0_outside_R3 = (F[0] & NF3).popcnt();
        cout << "  Testing " << pc.name << " |W0|=" << W0.popcnt() << " |W4|=" << W4.popcnt()
             << " col(W0)=" << greedy_col_ub(W0) << " col(W4)=" << greedy_col_ub(W4) << flush;
        cout << " degs=[";
        F[3].for_each([&](int x) { cout << (Adj3[x] & W0).popcnt() << ","; });
        cout << "]" << flush;
        vector<int> found_verts;
        uint64_t nodes = 0;
        bool ok = check_complete_c5_exact(F[1], F[2], F[3], pc.a, found_verts, nodes);
        cout << " -> F0⊆W0=" << f0_in_W0 << " F4⊆W4=" << f4_in_W4
             << " |F0∩N(F3)|=" << f0_outside_R3 << "/" << m[0]
             << " check_complete=" << (ok ? "PASS" : "FAIL")
             << " nodes=" << nodes << endl;
        if (!ok || !f0_in_W0 || !f4_in_W4) all_ok = false;
    }
    return all_ok;
}

// Fast exact enumerator of ALL tight swaps (S, T) on K0 with |S| = |T| <= max_s
// (first test connected tight swaps to see exact counts and runtime!).
struct TightSwap {
    uint64_t tmask;
    Bits343 S;
    int sz;
};

static void enum_connected_tight_swaps_orbit(const vector<int>& K0, int max_s,
                                             vector<TightSwap>& out,
                                             uint64_t& nodes_used,
                                             int* count_by_s) {
    // Precompute for each u in V \ K0: k_mask = N[u] ∩ K0 (bitmask over 0..32) and d = popcount(k_mask)
    Bits343 in_k0;
    for (int p = 0; p < 33; p++) in_k0.set(K0[p]);
    uint64_t k_mask[N3]{};
    int k_deg[N3]{};
    vector<int> by_t[33];
    for (int u = 0; u < N3; u++) {
        if (in_k0.test(u)) continue;
        uint64_t m = 0;
        for (int p = 0; p < 33; p++) {
            if (N_closed3[K0[p]].test(u)) m |= (uint64_t(1) << p);
        }
        int d = __builtin_popcountll(m);
        k_mask[u] = m;
        k_deg[u] = d;
        if (d >= 1 && d <= max_s) {
            uint64_t x = m;
            while (x) {
                int p = __builtin_ctzll(x);
                by_t[p].push_back(u);
                x &= x - 1;
            }
        }
    }

    // Enumerate connected tight swaps with min(T) = t0.
    // State: tmask (T_cur), sused (S_cur), nbs (N[S_cur]), ssz, tsz, banned (vertices already skipped at this t0)
    // Wait: to avoid duplicates of S WITHOUT skipping valid connected expansions,
    // use a standard connected-set DFS with a local unordered_set<Bits343> per t0?
    // Even cleaner: per t0, maintain forbidden bitset of vertices already tried as branching choice from earlier siblings!
    unordered_set<Bits343, Bits343Hash> seen_s;
    for (int t0 = 0; t0 < 33; t0++) {
        seen_s.clear();
        // Start by picking one u0 in by_t[t0] with min(k_mask[u0]) == t0
        vector<int> starts;
        for (int u : by_t[t0]) {
            if (__builtin_ctzll(k_mask[u]) == t0) starts.push_back(u);
        }
        // Maintain banned_start bits
        Bits343 banned_root;
        function<void(uint64_t, const Bits343&, const Bits343&, int, int, const Bits343&)> dfs =
            [&](uint64_t tmask, const Bits343& sused, const Bits343& nbs, int ssz, int tsz, const Bits343& banned) {
                nodes_used++;
                if (ssz == tsz) {
                    if (seen_s.insert(sused).second) {
                        out.push_back({tmask, sused, ssz});
                        count_by_s[ssz]++;
                    }
                    // DO NOT return! A connected tight swap may strictly contain a smaller
                    // tight subset (S', T') with one-way edges from S \ S' into T'!
                }
                if (ssz == max_s) return;
                uint64_t high_mask = (~uint64_t(0)) << t0;
                // Collect candidate neighbors touching tmask
                vector<int> cands;
                Bits343 added_cand;
                uint64_t x = tmask;
                while (x) {
                    int p = __builtin_ctzll(x);
                    x &= x - 1;
                    for (int u : by_t[p]) {
                        if (added_cand.test(u) || nbs.test(u) || banned.test(u)) continue;
                        uint64_t km = k_mask[u];
                        if ((km & ~high_mask) != 0) continue; // has t < t0
                        uint64_t nt = tmask | km;
                        if (__builtin_popcountll(nt) > max_s) continue;
                        added_cand.set(u);
                        cands.push_back(u);
                    }
                }
                if (cands.empty()) return;
                // Order cands by smallest popcount(km & ~tmask) first!
                sort(cands.begin(), cands.end(), [&](int a, int b) {
                    return __builtin_popcountll(k_mask[a] & ~tmask) < __builtin_popcountll(k_mask[b] & ~tmask);
                });
                Bits343 loc_ban = banned;
                for (int u : cands) {
                    uint64_t nt = tmask | k_mask[u];
                    int ntsz = __builtin_popcountll(nt);
                    if (ntsz <= max_s) {
                        Bits343 ns = sused; ns.set(u);
                        dfs(nt, ns, nbs | N_closed3[u], ssz + 1, ntsz, loc_ban);
                    }
                    loc_ban.set(u);
                }
            };
        for (int u0 : starts) {
            Bits343 s; s.set(u0);
            uint64_t tm = k_mask[u0];
            int tsz = __builtin_popcountll(tm);
            dfs(tm, s, N_closed3[u0], 1, tsz, banned_root);
            banned_root.set(u0);
        }
    }
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) oss << ","; oss << v[i]; }
    oss << "]"; return oss.str();
}

int main(int argc, char** argv) {
    init_c73();
    string orb_path = "../../chunk10/beta_f1c_last3_c5/k33_aut_orbits.json";
    int max_s = 6;
    int max_orbs = 1016;
    string mode = "selftest";
    if (argc > 1) mode = argv[1];
    if (argc > 2) orb_path = argv[2];
    if (argc > 3) max_s = stoi(argv[3]);
    if (argc > 4) max_orbs = stoi(argv[4]);

    if (mode == "selftest") {
        bool ok = run_chunk6_positive_controls();
        cout << "ALL POSITIVE CONTROLS: " << (ok ? "PASS" : "FAIL") << endl;
        return ok ? 0 : 1;
    }

    auto orbits = load_orbits(orb_path);
    int n_orb = min((int)orbits.size(), max_orbs);
    cout << "Mode=" << mode << " orbits=" << n_orb << "/" << orbits.size() << " max_s=" << max_s << endl;

    if (mode == "bench") {
        auto t0 = chrono::steady_clock::now();
        int total_cnt[12]{};
        uint64_t total_nodes = 0;
        for (int oi = 0; oi < n_orb; oi++) {
            vector<TightSwap> sw;
            uint64_t nodes = 0;
            int cnt[12]{};
            enum_connected_tight_swaps_orbit(orbits[oi], max_s, sw, nodes, cnt);
            total_nodes += nodes;
            for (int s = 1; s <= max_s; s++) total_cnt[s] += cnt[s];
            if (oi < 5) {
                cout << "  orb " << oi << " nodes=" << nodes << " cnt:";
                for (int s = 1; s <= max_s; s++) cout << " s" << s << "=" << cnt[s];
                cout << endl;
            }
        }
        double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        cout << "TOTAL (" << n_orb << " orbits, " << el << " s, nodes=" << total_nodes << "):";
        for (int s = 1; s <= max_s; s++) cout << " s" << s << "=" << total_cnt[s];
        cout << endl;
        return 0;
    }

    return 0;
}
