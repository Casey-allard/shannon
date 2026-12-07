#include <bits/stdc++.h>
using namespace std;

// Exact C++ Tomita max-clique on Q_L^c for top [10,5]_7 double-circulant codes
// L = { (u, u*A) : u in F_7^5 }, A = circ(a0,a1,a2,a3,a4).
// Target: alpha(Q_L) >= 9 (-> 9 * 16807 = 151,263 in C_7^10)!

struct Bitset {
    static constexpr int W = 22; // up to 1408 bits
    uint64_t b[W];
    Bitset() { memset(b, 0, sizeof(b)); }
    inline void set(int i) { b[i >> 6] |= (1ULL << (i & 63)); }
    inline void clear(int i) { b[i >> 6] &= ~(1ULL << (i & 63)); }
    inline bool test(int i) const { return (b[i >> 6] >> (i & 63)) & 1ULL; }
    inline int popcnt() const {
        int s = 0;
        for (int i = 0; i < W; i++) s += __builtin_popcountll(b[i]);
        return s;
    }
    inline bool empty() const {
        for (int i = 0; i < W; i++) if (b[i]) return false;
        return true;
    }
    inline int ctz() const {
        for (int i = 0; i < W; i++) if (b[i]) return (i << 6) + __builtin_ctzll(b[i]);
        return -1;
    }
    inline Bitset operator&(const Bitset& o) const {
        Bitset r;
        for (int i = 0; i < W; i++) r.b[i] = b[i] & o.b[i];
        return r;
    }
    inline Bitset andnot(const Bitset& o) const {
        Bitset r;
        for (int i = 0; i < W; i++) r.b[i] = b[i] & ~o.b[i];
        return r;
    }
};

static Bitset g_adj[1408];
static int g_best = 0;
static long long g_nodes = 0;

void dfs_clique(Bitset P, int sz) {
    g_nodes++;
    if (P.empty()) {
        if (sz > g_best) g_best = sz;
        return;
    }
    if (sz + P.popcnt() <= g_best) return;
    int order[1408], cols[1408], cnt = 0;
    Bitset rem = P;
    int c = 0;
    while (!rem.empty()) {
        c++;
        Bitset avail = rem;
        while (!avail.empty()) {
            int v = avail.ctz();
            order[cnt] = v;
            cols[cnt] = c;
            cnt++;
            rem.clear(v);
            avail.clear(v);
            avail = avail.andnot(g_adj[v]);
        }
    }
    for (int i = cnt - 1; i >= 0; i--) {
        if (sz + cols[i] <= g_best) return;
        int v = order[i];
        P.clear(v);
        dfs_clique(P & g_adj[v], sz + 1);
    }
}

int main() {
    // Generate all 243 vectors in {-1, 0, 1}^5
    vector<array<int,5>> X3;
    for (int a=-1;a<=1;a++) for (int b=-1;b<=1;b++) for (int c=-1;c<=1;c++)
        for (int d=-1;d<=1;d++) for (int e=-1;e<=1;e++)
            X3.push_back({a,b,c,d,e});
    int P5[5] = {2401, 343, 49, 7, 1};

    // Test top circulant rows (plus all unique L_inf>=2 circulants with nonadj_deg >= 500)
    vector<array<int,5>> U;
    for (auto &u : X3) {
        int nz = 0;
        for (int j=0;j<5;j++) if (u[j]!=0) { nz = u[j]; break; }
        if (nz == 1) U.push_back(u);
    }

    set<array<int,5>> seen;
    vector<tuple<int, array<int,5>>> top;
    for (int a0=0;a0<7;a0++) for (int a1=0;a1<7;a1++) for (int a2=0;a2<7;a2++)
    for (int a3=0;a3<7;a3++) for (int a4=0;a4<7;a4++) {
        array<int,5> a = {a0,a1,a2,a3,a4};
        int M[5][5];
        for (int r=0;r<5;r++) for (int c=0;c<5;c++) M[r][c] = a[(c - r + 5) % 5];
        bool ok = true;
        for (auto &u : U) {
            bool in_box = true;
            for (int c=0;c<5;c++) {
                int s = 0;
                for (int r=0;r<5;r++) s += u[r] * M[r][c];
                s = ((s % 7) + 7) % 7;
                if (s != 0 && s != 1 && s != 6) { in_box = false; break; }
            }
            if (in_box) { ok = false; break; }
        }
        if (!ok) continue;
        // Canonical under shift, rev, sign
        array<int,5> can = a;
        for (int sgn : {1, 6}) {
            array<int,5> b;
            for (int j=0;j<5;j++) b[j] = (sgn * a[j]) % 7;
            for (int sh=0;sh<5;sh++) {
                array<int,5> c1, c2;
                for (int j=0;j<5;j++) { c1[j] = b[(j+sh)%5]; c2[j] = b[(4-j+sh)%5]; }
                if (c1 < can) can = c1;
                if (c2 < can) can = c2;
            }
        }
        if (!seen.insert(can).second) continue;

        // Compute closed adj in Q_L
        vector<bool> adj_cl(16807, false);
        int XA[243][5];
        for (int i=0;i<243;i++) {
            for (int c=0;c<5;c++) {
                int s = 0;
                for (int r=0;r<5;r++) s += X3[i][r] * M[r][c];
                XA[i][c] = ((s % 7) + 7) % 7;
            }
        }
        int n_cl = 0;
        for (int i=0;i<243;i++) {
            for (int j=0;j<243;j++) {
                int enc = 0;
                for (int c=0;c<5;c++) {
                    int v = (X3[j][c] - XA[i][c] + 14) % 7;
                    enc = enc * 7 + v;
                }
                if (!adj_cl[enc]) { adj_cl[enc] = true; n_cl++; }
            }
        }
        int na = 16807 - n_cl;
        top.push_back({na, can});
    }
    sort(top.begin(), top.end(), [](auto &x, auto &y){ return get<0>(x) > get<0>(y); });
    cout << "Total unique L_inf>=2 circulants: " << top.size() << ", max nonadj_deg=" << get<0>(top[0]) << "\n" << flush;

    int global_best_alpha = 0;
    array<int,5> best_a = {0,0,0,0,0};
    int limit = (int)top.size();
    for (int ti = 0; ti < limit; ti++) {
        int na = get<0>(top[ti]);
        auto a = get<1>(top[ti]);
        int M[5][5];
        for (int r=0;r<5;r++) for (int c=0;c<5;c++) M[r][c] = a[(c - r + 5) % 5];
        vector<bool> adj_cl(16807, false);
        int XA[243][5];
        for (int i=0;i<243;i++) for (int c=0;c<5;c++) {
            int s=0; for (int r=0;r<5;r++) s += X3[i][r]*M[r][c];
            XA[i][c] = ((s%7)+7)%7;
        }
        for (int i=0;i<243;i++) for (int j=0;j<243;j++) {
            int enc = 0;
            for (int c=0;c<5;c++) enc = enc*7 + ((X3[j][c] - XA[i][c] + 14)%7);
            adj_cl[enc] = true;
        }
        vector<array<int,5>> na_pts;
        for (int v=0;v<16807;v++) if (!adj_cl[v]) {
            int t=v; array<int,5> p;
            for (int c=4;c>=0;c--) { p[c]=t%7; t/=7; }
            na_pts.push_back(p);
        }
        int n = (int)na_pts.size();
        for (int i=0;i<n;i++) g_adj[i] = Bitset();
        int max_d = 0;
        for (int i=0;i<n;i++) {
            int d=0;
            for (int j=i+1;j<n;j++) {
                int enc = 0;
                for (int c=0;c<5;c++) enc = enc*7 + ((na_pts[i][c]-na_pts[j][c]+7)%7);
                if (!adj_cl[enc]) { g_adj[i].set(j); g_adj[j].set(i); d++; }
            }
            max_d = max(max_d, d);
        }
        g_best = 0; g_nodes = 0;
        Bitset all;
        for (int i=0;i<n;i++) all.set(i);
        dfs_clique(all, 0);
        int alpha_QL = 1 + g_best;
        if (alpha_QL > global_best_alpha) { global_best_alpha = alpha_QL; best_a = a; }
        if (ti < 12 || alpha_QL >= 6) {
            cout << "a=(" << a[0]<<","<<a[1]<<","<<a[2]<<","<<a[3]<<","<<a[4]
                 << ") na_deg=" << n << " EXACT alpha(Q_L)=" << alpha_QL
                 << " (-> " << alpha_QL*16807 << " in C_7^10, nodes=" << g_nodes << ")\n" << flush;
        }
    }
    cout << "EXHAUSTIVE GLOBAL BEST alpha(Q_L) across ALL " << limit
         << " unique (16,807 total) double-circulant [10,5]_7 codes: "
         << global_best_alpha << " (best a=(" << best_a[0]<<","<<best_a[1]<<","<<best_a[2]<<","<<best_a[3]<<","<<best_a[4]
         << ") -> " << global_best_alpha*16807 << " in C_7^10; target >= 9)\n" << flush;
    return 0;
}
