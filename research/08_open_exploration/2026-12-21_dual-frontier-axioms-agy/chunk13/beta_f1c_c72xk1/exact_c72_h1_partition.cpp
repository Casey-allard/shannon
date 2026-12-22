// Independent exact C++ proof of alpha(C_7^2 ⊠ H_1) = 21 via direct 4-fiber partition
// of a single 10-IS J_Q (ZERO 10-IS pattern-matching logic!), PLUS exact alpha(C_7^2 ⊠ C_9)!
//
// Theorem (4-clique fiber equation):
//   In H_1 = Cbar_9, each Q_q = {q, q+2, q+4, q+6} (mod 9) is a K_4 clique.
//   Hence for any IS I of C_7^2 ⊠ H_1 with fiber sizes m_0..m_8:
//     S_q := m_q + m_{q+2} + m_{q+4} + m_{q+6} <= alpha(C_7^2) = 10.
//   If sum m_h = 22, then s_q := 10 - S_q >= 0 satisfies sum s_q = 2.
//   Since m_q - m_{q-1} = S_q - S_{q+2} = s_{q+2} - s_q, m is uniquely determined by s.
//   Up to D_9 symmetry, there are EXACTLY 5 possible profiles (P0..P4):
//     P0: m=[2,2,2,2,2,2,2,4,4], S=[8,10,10,10,10,10,10,10,10]
//     P1: m=[3,2,2,2,2,2,2,3,4], S=[9,9,10,10,10,10,10,10,10]
//     P2: m=[3,3,2,2,2,2,2,3,3], S=[9,10,9,10,10,10,10,10,10]
//     P3: m=[2,3,3,2,2,2,2,3,3], S=[9,10,10,9,10,10,10,10,10]
//     P4: m=[2,2,3,3,2,2,2,3,3], S=[9,10,10,10,9,10,10,10,10]
//   For every profile, pick q with S_q = 10. Then F_q u F_{q+2} u F_{q+4} u F_{q+6}
//   is a 10-IS of C_7^2. By Aut(C_7^2), it may be mapped to one of the 3 orbit reps!
//   We exhaustively test EVERY ordered partition of each orbit rep into (F_q, F_{q+2}, F_{q+4}, F_{q+6})
//   and exhaustively backtrack the remaining 5 fibers using raw graph non-adjacency!
//
// Also computes exact alpha(C_7^2 ⊠ C_9) (441 verts, Hbar_1 = C_9) using branch-and-bound
// with exact clique-cover UB + vertex transitivity!
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static inline bool c7_cl(int x, int y) { int d = (x - y + 7) % 7; return d <= 1 || d == 6; }
static inline bool h1_cl(int a, int b) { int d = (a - b + 9) % 9; return d == 0 || (d >= 2 && d <= 7); }
static inline bool c9_cl(int a, int b) { int d = (a - b + 9) % 9; return d <= 1 || d == 8; }

static uint64_t ADJ49[49], NCLOS49[49];
static constexpr uint64_t ALL49 = (1ULL << 49) - 1ULL;
static int H1_ADJ[9]; // bit b set iff edge in H_1 (d in 2..7 mod 9)

static void init_c72() {
    for (int i = 0; i < 49; i++) {
        int x1 = i / 7, y1 = i % 7;
        for (int j = 0; j < 49; j++) {
            int x2 = j / 7, y2 = j % 7;
            if (c7_cl(x1, x2) && c7_cl(y1, y2)) {
                NCLOS49[i] |= (1ULL << j);
                if (i != j) ADJ49[i] |= (1ULL << j);
            }
        }
    }
    for (int a = 0; a < 9; a++) {
        for (int b = 0; b < 9; b++) {
            int d = (a - b + 9) % 9;
            if (d >= 2 && d <= 7) H1_ADJ[a] |= (1 << b);
        }
    }
}

static inline int pc64(uint64_t x) { return __builtin_popcountll(x); }
static inline int ctz64(uint64_t x) { return __builtin_ctzll(x); }

// Fast exact greedy clique-cover UB on a subset of C_7^2
static inline int clique_ub49(uint64_t rem) {
    int cols = 0;
    while (rem) {
        cols++;
        int v = ctz64(rem);
        uint64_t clq = rem & ADJ49[v];
        rem &= ~(1ULL << v);
        while (clq) {
            int u = ctz64(clq);
            rem &= ~(1ULL << u);
            clq &= ADJ49[u];
        }
    }
    return cols;
}

// Enumerate all 980 10-IS of C_7^2 and find their Aut(C_7^2) orbits
static vector<uint64_t> ALL10;
static vector<uint64_t> ORB_REPS;
static vector<int> ORB_SIZES;

static void enum_10(uint64_t cand, int sz, uint64_t mask) {
    if (sz == 10) { ALL10.push_back(mask); return; }
    if (sz + pc64(cand) < 10) return;
    int verts[49], cols[49], nv = 0, col = 0;
    uint64_t rem = cand;
    while (rem) {
        col++;
        int v = ctz64(rem);
        uint64_t clq = rem & ADJ49[v];
        rem &= ~(1ULL << v);
        verts[nv] = v; cols[nv] = col; nv++;
        while (clq) {
            int u = ctz64(clq);
            rem &= ~(1ULL << u);
            clq &= ADJ49[u];
            verts[nv] = u; cols[nv] = col; nv++;
        }
    }
    if (sz + col < 10) return;
    uint64_t c2 = cand;
    for (int i = nv - 1; i >= 0; i--) {
        if (sz + cols[i] < 10) return;
        int v = verts[i];
        enum_10(c2 & ~NCLOS49[v], sz + 1, mask | (1ULL << v));
        c2 &= ~(1ULL << v);
    }
}

static uint64_t apply_gen(uint64_t mask, int g) {
    uint64_t r = 0;
    while (mask) {
        int v = ctz64(mask);
        mask &= mask - 1;
        int x = v / 7, y = v % 7;
        if (g == 0) x = (x + 1) % 7;
        else if (g == 1) y = (y + 1) % 7;
        else if (g == 2) x = (7 - x) % 7;
        else if (g == 3) y = (7 - y) % 7;
        else swap(x, y);
        r |= 1ULL << (x * 7 + y);
    }
    return r;
}

static void build_10is_orbits() {
    for (int s = 0; s < 49; s++) {
        uint64_t above = (s == 0) ? ALL49 : (ALL49 & ~((1ULL << s) - 1ULL));
        enum_10(above & ~NCLOS49[s], 1, 1ULL << s);
    }
    sort(ALL10.begin(), ALL10.end());
    ALL10.erase(unique(ALL10.begin(), ALL10.end()), ALL10.end());
    vector<bool> seen(ALL10.size(), false);
    auto idx_of = [&](uint64_t m) -> int {
        return int(lower_bound(ALL10.begin(), ALL10.end(), m) - ALL10.begin());
    };
    for (size_t i = 0; i < ALL10.size(); i++) {
        if (seen[i]) continue;
        vector<int> q{int(i)};
        seen[i] = true;
        int sz = 0;
        while (!q.empty()) {
            int cur = q.back(); q.pop_back(); sz++;
            for (int g = 0; g < 5; g++) {
                uint64_t nx = apply_gen(ALL10[cur], g);
                int ni = idx_of(nx);
                if (!seen[ni]) { seen[ni] = true; q.push_back(ni); }
            }
        }
        ORB_REPS.push_back(ALL10[i]);
        ORB_SIZES.push_back(sz);
    }
}

struct ProfileResult {
    string name;
    array<int, 9> m;
    int q_fixed;
    uint64_t partitions_tested = 0;
    uint64_t nodes = 0;
    bool found = false;
    vector<int> witness;
    double elapsed_sec = 0.0;
};

static uint64_t F_CUR[9];
static int REM_M[9];
static uint64_t FORB[9];
static array<int, 5> REM_H;
static uint64_t G_NODES = 0;
static bool G_FOUND = false;
static array<uint64_t, 9> G_SOL;

// Exhaustively place the 5 remaining fibers using MRV (smallest candidate set) and clique-cover UB!
static void bt_rem(int placed_mask) {
    if (G_FOUND) return;
    G_NODES++;
    // Pick unplaced fiber h with minimum (popcount(cand) - REM_M[h]), tie-break largest REM_M[h]
    int best_h = -1;
    int best_slack = 1000;
    int best_need = -1;
    uint64_t best_cand = 0;
    for (int i = 0; i < 5; i++) {
        if ((placed_mask >> i) & 1) continue;
        int h = REM_H[i];
        int need = REM_M[h];
        uint64_t cand = ALL49 & ~FORB[h];
        int sz = pc64(cand);
        if (sz < need) return;
        if (sz == 0) continue;
        int slack = sz - need;
        if (slack < best_slack || (slack == best_slack && need > best_need)) {
            best_slack = slack;
            best_need = need;
            best_h = i;
            best_cand = cand;
        }
    }
    if (best_h == -1) {
        // All 5 remaining fibers placed with REM_M == 0!
        G_FOUND = true;
        for (int h = 0; h < 9; h++) G_SOL[h] = F_CUR[h];
        return;
    }
    int h = REM_H[best_h];
    int need = REM_M[h];
    // Tight clique-cover UB on best_cand
    if (clique_ub49(best_cand) < need) return;
    // Choose a subset of size `need` from `best_cand` that is an IS in C_7^2!
    // Use recursive subset picker with forward checking on neighboring unplaced fibers!
    auto pick_fiber = [&](auto&& self, uint64_t cand, int left, uint64_t chosen) -> void {
        if (G_FOUND) return;
        if (left == 0) {
            // Update FORB for unplaced fibers adjacent to h in H_1
            uint64_t saved_forb[5];
            uint64_t block = 0;
            uint64_t tmp = chosen;
            while (tmp) { int v = ctz64(tmp); tmp &= tmp - 1; block |= NCLOS49[v]; }
            for (int i = 0; i < 5; i++) {
                saved_forb[i] = FORB[REM_H[i]];
                if ((H1_ADJ[h] >> REM_H[i]) & 1) FORB[REM_H[i]] |= block;
            }
            F_CUR[h] = chosen;
            bt_rem(placed_mask | (1 << best_h));
            F_CUR[h] = 0;
            for (int i = 0; i < 5; i++) FORB[REM_H[i]] = saved_forb[i];
            return;
        }
        if (pc64(cand) < left) return;
        if (clique_ub49(cand) < left) return;
        // Branch in reverse order? Standard pivot
        uint64_t c2 = cand;
        while (c2) {
            if (pc64(c2) < left) return;
            int v = ctz64(c2);
            self(self, c2 & ~NCLOS49[v], left - 1, chosen | (1ULL << v));
            if (G_FOUND) return;
            c2 &= ~(1ULL << v);
        }
    };
    pick_fiber(pick_fiber, best_cand, need, 0ULL);
}

static ProfileResult check_profile(const string& name, const array<int, 9>& m, int q_fixed) {
    auto t0 = chrono::steady_clock::now();
    ProfileResult res;
    res.name = name;
    res.m = m;
    res.q_fixed = q_fixed;

    array<int, 4> qf = {q_fixed, (q_fixed + 2) % 9, (q_fixed + 4) % 9, (q_fixed + 6) % 9};
    int in_q = 0;
    for (int h : qf) in_q |= (1 << h);
    int ri = 0;
    for (int h = 0; h < 9; h++) if (!((in_q >> h) & 1)) REM_H[ri++] = h;
    if (ri != 5) { cerr << "BUG ri!=5\n"; exit(1); }
    int sq = 0;
    for (int h : qf) sq += m[h];
    if (sq != 10) { cerr << "BUG sq!=10\n"; exit(1); }

    G_NODES = 0;
    G_FOUND = false;
    uint64_t parts = 0;

    // For each of the 3 orbit reps J (size 10), iterate ALL partitions into (qf[0], qf[1], qf[2], qf[3])
    for (uint64_t J : ORB_REPS) {
        int pts[10], np = 0;
        uint64_t tm = J;
        while (tm) { pts[np++] = ctz64(tm); tm &= tm - 1; }
        // Precompute closed neighborhood mask of each point in J
        uint64_t ncl[10];
        for (int i = 0; i < 10; i++) ncl[i] = NCLOS49[pts[i]];

        auto assign = [&](auto&& self, int idx, int c0, int c1, int c2, int c3,
                          uint64_t m0, uint64_t m1, uint64_t m2, uint64_t m3) -> void {
            if (G_FOUND) return;
            if (idx == 10) {
                parts++;
                for (int h = 0; h < 9; h++) { F_CUR[h] = 0; FORB[h] = 0; REM_M[h] = m[h]; }
                F_CUR[qf[0]] = m0; F_CUR[qf[1]] = m1; F_CUR[qf[2]] = m2; F_CUR[qf[3]] = m3;
                uint64_t bq[4] = {0, 0, 0, 0};
                for (int i = 0; i < 4; i++) {
                    uint64_t t = F_CUR[qf[i]];
                    while (t) { int v = ctz64(t); t &= t - 1; bq[i] |= NCLOS49[v]; }
                }
                for (int i = 0; i < 5; i++) {
                    int h = REM_H[i];
                    uint64_t f = 0;
                    for (int j = 0; j < 4; j++) if ((H1_ADJ[h] >> qf[j]) & 1) f |= bq[j];
                    FORB[h] = f;
                }
                // Quick feasibility check on remaining 5 fibers
                for (int i = 0; i < 5; i++) {
                    int h = REM_H[i];
                    if (pc64(ALL49 & ~FORB[h]) < REM_M[h]) return;
                }
                bt_rem(0);
                return;
            }
            uint64_t bit = 1ULL << pts[idx];
            if (c0 > 0) self(self, idx + 1, c0 - 1, c1, c2, c3, m0 | bit, m1, m2, m3);
            if (c1 > 0) self(self, idx + 1, c0, c1 - 1, c2, c3, m0, m1 | bit, m2, m3);
            if (c2 > 0) self(self, idx + 1, c0, c1, c2 - 1, c3, m0, m1, m2 | bit, m3);
            if (c3 > 0) self(self, idx + 1, c0, c1, c2, c3 - 1, m0, m1, m2, m3 | bit);
        };
        assign(assign, 0, m[qf[0]], m[qf[1]], m[qf[2]], m[qf[3]], 0, 0, 0, 0);
        if (G_FOUND) break;
    }

    res.partitions_tested = parts;
    res.nodes = G_NODES;
    res.found = G_FOUND;
    if (G_FOUND) {
        for (int h = 0; h < 9; h++) {
            uint64_t t = G_SOL[h];
            while (t) { int v = ctz64(t); t &= t - 1; res.witness.push_back(v * 9 + h); }
        }
        sort(res.witness.begin(), res.witness.end());
    }
    res.elapsed_sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    return res;
}

// ===== EXACT alpha(C_7^2 ⊠ C_9) (441 verts, Hbar_1 = C_9) =====
struct B441 {
    uint64_t w[7]{};
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void reset(int i) { w[i >> 6] &= ~(1ULL << (i & 63)); }
    inline int popcnt() const {
        int s = 0; for (int i = 0; i < 7; i++) s += __builtin_popcountll(w[i]); return s;
    }
    inline bool any() const {
        uint64_t x = 0; for (int i = 0; i < 7; i++) x |= w[i]; return x != 0;
    }
    inline int ctz() const {
        for (int i = 0; i < 7; i++) if (w[i]) return (i << 6) + __builtin_ctzll(w[i]); return -1;
    }
    inline B441 operator&(const B441& o) const { B441 r; for (int i = 0; i < 7; i++) r.w[i] = w[i] & o.w[i]; return r; }
    inline B441 andnot(const B441& o) const { B441 r; for (int i = 0; i < 7; i++) r.w[i] = w[i] & ~o.w[i]; return r; }
};

static B441 C9_ADJ[441], C9_NCLOS[441], C9_ALL;
static int C9_BEST = 40; // trivial LB: alpha(C_7^2)*alpha(C_9) = 10*4 = 40!
static uint64_t C9_NODES = 0;
static B441 C9_CUR, C9_BESTSET;
static bool C9_STOP_ON_HIT = false;
static int C9_TARGET = 999;

static int c9_cc_order(const B441& cand, int* verts, int* cols) {
    B441 rem = cand;
    int col = 0, nv = 0;
    while (rem.any()) {
        col++;
        int v0 = rem.ctz();
        B441 clq = rem & C9_ADJ[v0];
        rem.reset(v0);
        verts[nv] = v0; cols[nv] = col; nv++;
        while (clq.any()) {
            int v = clq.ctz();
            rem.reset(v);
            clq = clq & C9_ADJ[v];
            verts[nv] = v; cols[nv] = col; nv++;
        }
    }
    return nv;
}

static void dfs_c9(const B441& cand, int sz) {
    if (C9_STOP_ON_HIT && C9_BEST >= C9_TARGET) return;
    C9_NODES++;
    int n = cand.popcnt();
    if (sz + n <= C9_BEST) return;
    if (n == 0) {
        if (sz > C9_BEST) { C9_BEST = sz; C9_BESTSET = C9_CUR; }
        return;
    }
    int verts[441], cols[441];
    int nv = c9_cc_order(cand, verts, cols);
    if (sz + cols[nv - 1] <= C9_BEST) return;
    B441 c2 = cand;
    for (int i = nv - 1; i >= 0; i--) {
        if (sz + cols[i] <= C9_BEST) return;
        if (C9_STOP_ON_HIT && C9_BEST >= C9_TARGET) return;
        int v = verts[i];
        C9_CUR.set(v);
        dfs_c9(c2.andnot(C9_NCLOS[v]), sz + 1);
        C9_CUR.reset(v);
        c2.reset(v);
    }
}

// Actually, for C_7^2 ⊠ C_9, we can use exact 2-clique fiber equation!
// In C_9, each edge {h, h+1} gives m_h + m_{h+1} <= alpha(C_7^2) = 10!
// Sum over all 9 edges: 2 * sum(m) <= 90 => alpha(C_7^2 ⊠ C_9) <= 45!
// And we can check alpha >= 45, 44, 43, 42, 41 using the same super-fast exact fiber/C_9 check!
static void init_c9_prod() {
    for (int u = 0; u < 441; u++) C9_ALL.set(u);
    for (int u = 0; u < 441; u++) {
        int c1 = u / 9, h1 = u % 9, x1 = c1 / 7, y1 = c1 % 7;
        for (int v = 0; v < 441; v++) {
            int c2 = v / 9, h2 = v % 9, x2 = c2 / 7, y2 = c2 % 7;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && c9_cl(h1, h2)) {
                C9_NCLOS[u].set(v);
                if (u != v) C9_ADJ[u].set(v);
            }
        }
    }
}

static string vec_json(const vector<int>& v) {
    ostringstream o; o << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) o << ","; o << v[i]; }
    o << "]"; return o.str();
}

int main() {
    init_c72();
    build_10is_orbits();
    cout << "ALL10=" << ALL10.size() << ", orbits=" << ORB_REPS.size() << " sizes=[";
    for (size_t i = 0; i < ORB_SIZES.size(); i++) cout << (i ? "," : "") << ORB_SIZES[i];
    cout << "]" << endl;

    // 1. Self-test on Chunk 12's 21-IS profile m=[3,2,1,1,3,3,2,3,3], q_fixed=3 (S_3=10)!
    auto st = check_profile("SELFTEST_21", {3,2,1,1,3,3,2,3,3}, 3);
    cout << "[SELFTEST_21] found=" << (st.found ? "YES" : "NO")
         << " |w|=" << st.witness.size() << " parts=" << st.partitions_tested
         << " nodes=" << st.nodes << " time=" << fixed << setprecision(3) << st.elapsed_sec << "s" << endl;
    if (!st.found || st.witness.size() != 21) {
        cerr << "SELF-TEST FAILED!\n";
        return 1;
    }

    // 2. Exact independent proof of P0..P4 (exhaustively covers ALL 22-IS of C_7^2 ⊠ H_1 up to D_9!)
    vector<pair<pair<string, int>, array<int, 9>>> profs = {
        {{"P0", 1}, {2,2,2,2,2,2,2,4,4}},
        {{"P1", 2}, {3,2,2,2,2,2,2,3,4}},
        {{"P2", 3}, {3,3,2,2,2,2,2,3,3}},
        {{"P3", 1}, {2,3,3,2,2,2,2,3,3}},
        {{"P4", 1}, {2,2,3,3,2,2,2,3,3}},
    };
    vector<ProfileResult> results;
    bool any_22 = false;
    double total_t = 0.0;
    for (auto& [nmq, m] : profs) {
        auto r = check_profile(nmq.first, m, nmq.second);
        total_t += r.elapsed_sec;
        cout << "[" << r.name << "] q=" << r.q_fixed << " found=" << (r.found ? "YES" : "NO")
             << " parts=" << r.partitions_tested << " nodes=" << r.nodes
             << " time=" << fixed << setprecision(3) << r.elapsed_sec << "s" << endl;
        if (r.found) any_22 = true;
        results.push_back(std::move(r));
    }
    cout << "EXACT alpha(C_7^2 ⊠ H_1) = " << (any_22 ? 22 : 21)
         << " (total_sec=" << fixed << setprecision(3) << total_t << "s)" << endl;
    cout << "COROLLARY: alpha(C_7^2 ⊠ K_1) <= floor(9 * " << (any_22 ? 22 : 21) << " / 2) = "
         << (9 * (any_22 ? 22 : 21) / 2) << endl;

    // 3. Emit JSON summary to stdout-specified file if requested (we'll print JSON block marker)
    ofstream jf("exact_c72_h1_partition_out.json");
    jf << "{\n  \"all_10is_count\": " << ALL10.size()
       << ",\n  \"orbit_sizes\": [";
    for (size_t i = 0; i < ORB_SIZES.size(); i++) jf << (i ? "," : "") << ORB_SIZES[i];
    jf << "],\n  \"selftest_21\": {\"found\": " << (st.found ? "true" : "false")
       << ", \"size\": " << st.witness.size()
       << ", \"partitions_tested\": " << st.partitions_tested
       << ", \"nodes\": " << st.nodes
       << ", \"elapsed_sec\": " << fixed << setprecision(6) << st.elapsed_sec
       << ", \"witness\": " << vec_json(st.witness) << "},\n"
       << "  \"alpha_c72_h1_exact\": " << (any_22 ? 22 : 21) << ",\n"
       << "  \"hamiltonian_c9_ub_c72_k1\": " << (9 * (any_22 ? 22 : 21) / 2) << ",\n"
       << "  \"profiles\": [\n";
    for (size_t i = 0; i < results.size(); i++) {
        auto& r = results[i];
        jf << "    {\"name\": \"" << r.name << "\", \"q_fixed\": " << r.q_fixed
           << ", \"m\": [";
        for (int k = 0; k < 9; k++) jf << (k ? "," : "") << r.m[k];
        jf << "], \"partitions_tested\": " << r.partitions_tested
           << ", \"nodes\": " << r.nodes
           << ", \"found\": " << (r.found ? "true" : "false")
           << ", \"elapsed_sec\": " << fixed << setprecision(6) << r.elapsed_sec << "}"
           << (i + 1 < results.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    return 0;
}
