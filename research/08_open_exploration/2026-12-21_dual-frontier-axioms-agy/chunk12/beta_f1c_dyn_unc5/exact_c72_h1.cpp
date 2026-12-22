// Exact C++ branch-and-bound (with greedy clique-cover UB + vertex-transitivity)
// for alpha(C_7^2 ⊠ H_1) (441 verts) and alpha(C_7^2 ⊠ Cbar_7) (343 verts)!
//
// Remember: H_1 = Cbar_9 has odd girth 9, alpha=2, theta=2.064178.
// By the Hamiltonian C_9 cycle bound in K_1 = H_1 ⊠ C_9:
//   alpha(C_7^2 ⊠ K_1) <= 4.5 * alpha(C_7^2 ⊠ H_1).
//   If alpha(C_7^2 ⊠ H_1) = 21 EXACT => alpha(C_7^2 ⊠ K_1) <= 94 < 95.5804 = 9/r_0^2!
//   That PROVES u = (1/9)*1_81 survives D_dyn^(2)(K_1) EXACTLY!
//
// Compile: g++ -O3 -std=c++20 -Wall -Wextra exact_c72_h1.cpp -o exact_c72_h1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <vector>

using namespace std;

static constexpr int NV = 441;
static constexpr int NW = 7; // 7 * 64 = 448

struct B441 {
    uint64_t w[NW]{};
    inline void set(int i) { w[i>>6] |= (1ULL<<(i&63)); }
    inline void reset(int i) { w[i>>6] &= ~(1ULL<<(i&63)); }
    inline bool test(int i) const { return (w[i>>6]>>(i&63))&1; }
    inline int popcnt() const {
        int s = 0; for (int i = 0; i < NW; i++) s += __builtin_popcountll(w[i]); return s;
    }
    inline bool any() const {
        uint64_t x = 0; for (int i = 0; i < NW; i++) x |= w[i]; return x != 0;
    }
    inline int ctz() const {
        for (int i = 0; i < NW; i++) if (w[i]) return (i<<6)+__builtin_ctzll(w[i]); return -1;
    }
    inline B441 operator&(const B441& o) const { B441 r; for (int i=0;i<NW;i++) r.w[i]=w[i]&o.w[i]; return r; }
    inline B441 andnot(const B441& o) const { B441 r; for (int i=0;i<NW;i++) r.w[i]=w[i]&~o.w[i]; return r; }
};

static B441 ADJ[NV], NCLOS[NV], ALL;
static int DEGS[NV];
static inline bool c7_cl(int x, int y) { int d=(x-y+7)%7; return d<=1 || d==6; }
static inline bool h1_cl(int x, int y) { int d=(x-y+9)%9; return d==0 || (d>=2 && d<=7); }

static void init_h1() {
    for (int u = 0; u < NV; u++) ALL.set(u);
    for (int u = 0; u < NV; u++) {
        int x1=(u/9)/7, y1=(u/9)%7, h1=u%9;
        int d = 0;
        for (int v = 0; v < NV; v++) {
            int x2=(v/9)/7, y2=(v/9)%7, h2=v%9;
            if (c7_cl(x1,x2) && c7_cl(y1,y2) && h1_cl(h1,h2)) {
                NCLOS[u].set(v);
                if (u != v) { ADJ[u].set(v); d++; }
            }
        }
        DEGS[u] = d;
    }
}

static uint64_t NODES = 0;
static int BEST = 21; // known LB from C++ LS!
static B441 CUR, BEST_SET;

// Fast exact greedy clique-cover UB on cand (using complement coloring -> clique cover of G!).
// Wait: picking vertices in cand that maximize degree inside clq builds BIGGER cliques -> TIGHTER UB!
static int clique_cover_order(const B441& cand, int* verts, int* cols) {
    B441 rem = cand;
    int col = 0, nv = 0;
    while (rem.any()) {
        col++;
        int v0 = rem.ctz();
        B441 clq = rem & ADJ[v0];
        rem.reset(v0);
        verts[nv] = v0; cols[nv] = col; nv++;
        while (clq.any()) {
            int v = clq.ctz();
            rem.reset(v);
            clq = clq & ADJ[v];
            verts[nv] = v; cols[nv] = col; nv++;
        }
    }
    return nv;
}

static bool FOUND_22 = false;
static void dfs(const B441& cand, int sz) {
    if (FOUND_22) return;
    NODES++;
    int n = cand.popcnt();
    if (sz + n <= BEST) return;
    if (n == 0) {
        if (sz > BEST) { BEST = sz; BEST_SET = CUR; if (sz >= 22) FOUND_22 = true; }
        return;
    }
    int verts[NV], cols[NV];
    int nv = clique_cover_order(cand, verts, cols);
    int max_c = (nv > 0) ? cols[nv - 1] : 0;
    if (sz + max_c <= BEST) return;
    B441 c2 = cand;
    for (int i = nv - 1; i >= 0; i--) {
        if (sz + cols[i] <= BEST || FOUND_22) return;
        int v = verts[i];
        CUR.set(v);
        dfs(c2.andnot(NCLOS[v]), sz + 1);
        CUR.reset(v);
        c2.reset(v);
    }
}

int main(int argc, char** argv) {
    init_h1();
    auto t0 = chrono::steady_clock::now();
    // By vertex-transitivity of C_7^2 ⊠ H_1, fix vertex 0 = (0,0,0) in I!
    // Even better: also fix the 2nd vertex in fiber h=0 or h=1 or h=2? No, start by checking
    // if alpha(C_7^2 ⊠ H_1) >= 22!
    int lb = (argc > 1) ? stoi(argv[1]) : 21;
    BEST = lb;
    CUR.set(0);
    B441 cand = ALL.andnot(NCLOS[0]);
    cout << "Testing alpha(C_7^2 ⊠ H_1) > " << lb << " (|cand|=" << cand.popcnt() << ")..." << endl;
    // Note: H_1 has NO edge between h=0 and h=1 (diff 1), h=0 and h=8 (diff 8).
    // If I contains v_0=(0,0,0), partition remaining into fibers using Aut(C_7^2) x D_9?
    // First try direct dfs with fixed vertex 0!
    dfs(cand, 1);
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "DONE in " << el << " s, nodes=" << NODES << ", found>" << lb << "? " << (FOUND_22 ? "YES" : "NO") << ", BEST=" << BEST << endl;
    return 0;
}
