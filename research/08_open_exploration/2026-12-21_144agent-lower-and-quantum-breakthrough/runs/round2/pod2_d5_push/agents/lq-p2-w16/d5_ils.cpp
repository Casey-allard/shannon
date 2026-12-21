// d5_ils.cpp — randomized maximum independent set search in C7^{boxtimes 5}.
// Graph: Cayley graph on Z_7^5 with connection set {-1,0,1}^5 \ {0} (degree 242).
// Implements randomized greedy with several orderings + ARW-style iterated local
// search (plateau 1-1 swaps, free insertions, ruin-and-recreate kicks).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <algorithm>
#include <numeric>
#include <random>
#include <chrono>
#include <string>
using namespace std;
using namespace std;
static const int D = 5;
static const int N = 16807;
static const int deg = 242;
static int adj[N][deg];
static int dg[N][D];

struct IntList {
    vector<int> v;
    vector<int> pos;
    IntList(): pos(N, -1) {}
    bool empty() const { return v.empty(); }
    int size() const { return (int)v.size(); }
    void add(int x) { if (pos[x] == -1) { pos[x] = (int)v.size(); v.push_back(x); } }
    void remove(int x) { int p = pos[x]; if (p == -1) return; int last = v.back(); v[p] = last; pos[last] = p; v.pop_back(); pos[x] = -1; }
    bool contains(int x) const { return pos[x] != -1; }
    int random_pick(mt19937_64 &rng) { return v[rng() % v.size()]; }
};

static inline int mod7(int x) { x %= 7; return x < 0 ? x + 7 : x; }

void build() {
    for (int u = 0; u < N; u++) {
        int t = u;
        for (int j = 0; j < D; j++) { dg[u][j] = t % 7; t /= 7; }
    }
    // offsets in {-1,0,1}^5, mod-7 digits
    vector<array<int,D>> offs;
    for (int code = 0; code < 243; code++) {
        int t = code; bool nz = false; array<int,D> o{}, oo{};
        for (int j = 0; j < D; j++) { int z = t % 3; t /= 3; int v = z - 1; o[j] = mod7(v); if (v != 0) nz = true; }
        if (nz) offs.push_back(o);
    }
    if ((int)offs.size() != deg) { fprintf(stderr, "deg mismatch %zu\n", offs.size()); exit(1); }
    for (int u = 0; u < N; u++) {
        for (int k = 0; k < deg; k++) {
            int idx = 0, p = 1;
            for (int j = 0; j < D; j++) { idx += ((dg[u][j] + offs[k][j]) % 7) * p; p *= 7; }
            adj[u][k] = idx;
        }
    }
}

struct Solver {
    mt19937_64 rng;
    vector<char> inS;
    vector<int> tight;
    vector<int> S;
    IntList l0, l1;
    Solver(uint64_t seed) : rng(seed), inS(N, 0), tight(N, 0) {}

    inline void set_tight(int v, int delta) {
        int old = tight[v], nw = old + delta;
        tight[v] = nw;
        if (!inS[v]) {
            if (old == 0) l0.remove(v);
            if (old == 1) l1.remove(v);
            if (nw == 0) l0.add(v);
            if (nw == 1) l1.add(v);
        }
    }
    inline void add_vertex(int u) {
        if (inS[u]) return;
        if (l0.contains(u)) l0.remove(u);
        if (l1.contains(u)) l1.remove(u);
        inS[u] = 1; S.push_back(u);
        for (int k = 0; k < deg; k++) set_tight(adj[u][k], +1);
    }
    inline void remove_vertex(int v) {
        if (!inS[v]) return;
        inS[v] = 0;
        // remove v from S: swap-pop
        for (int i = 0; i < (int)S.size(); i++) if (S[i] == v) { S[i] = S.back(); S.pop_back(); break; }
        // tight[v] unchanged; restore list membership
        if (tight[v] == 0) l0.add(v);
        if (tight[v] == 1) l1.add(v);
        for (int k = 0; k < deg; k++) set_tight(adj[v][k], -1);
    }
    void reset() {
        fill(inS.begin(), inS.end(), 0);
        fill(tight.begin(), tight.end(), 0);
        S.clear();
        l0 = IntList(); l1 = IntList();
        for (int u = 0; u < N; u++) l0.add(u);
    }
    void free_insert() {
        while (!l0.empty()) {
            if (l0.v.empty()) break;
            int idx = (int)(rng() % l0.v.size());
            int u = l0.v[idx];
            if (inS[u] || tight[u] != 0) { l0.remove(u); continue; }
            add_vertex(u);
        }
    }
    // build greedy with ordering; order values: 0 random, 1 lex, 2 reverse, 3 linear-form, 4 coordinate-lex random, 5 hash
    void greedy(int order, vector<int> *out = nullptr) {
        reset();
        vector<int> perm(N);
        iota(perm.begin(), perm.end(), 0);
        if (order == 0) {
            shuffle(perm.begin(), perm.end(), rng);
        } else if (order == 1) {
            // lex already
        } else if (order == 2) {
            reverse(perm.begin(), perm.end());
        } else if (order == 3) {
            // linear form a . x mod 7, random a; groups randomized by residue, sorted by residue then random tie-break
            array<int,D> a;
            for (int j = 0; j < D; j++) a[j] = rng() % 7;
            vector<uint64_t> key(N);
            for (int u = 0; u < N; u++) {
                int s = 0;
                for (int j = 0; j < D; j++) s += a[j] * dg[u][j];
                key[u] = ((uint64_t)(s % 7) << 32) | (rng() & 0xffffffffULL);
            }
            sort(perm.begin(), perm.end(), [&](int x, int y){ return key[x] < key[y]; });
        } else if (order == 4) {
            // random permutation refined by linear form over integers with random weights in {0,1,2,..}
            array<int,D> w;
            for (int j = 0; j < D; j++) w[j] = (int)(rng() % 13);
            vector<long long> key(N);
            for (int u = 0; u < N; u++) {
                long long s = 0;
                for (int j = 0; j < D; j++) s += w[j] * dg[u][j];
                key[u] = (s << 20) + (long long)(rng() & 0xfffff);
            }
            sort(perm.begin(), perm.end(), [&](int x, int y){ return key[x] < key[y]; });
        } else {
            // degree-based ordering: all vertices same degree (242) in Cayley graph; use tie-break random
            shuffle(perm.begin(), perm.end(), rng);
        }
        for (int u : perm) {
            if (!inS[u] && tight[u] == 0) add_vertex(u);
        }
        if (out) *out = S;
    }
    // load independent set from indices (assumed independent)
    void load(const vector<int> &indices) {
        reset();
        for (int u : indices) add_vertex(u);
        // sanity: any remaining free vertices? we do not auto-insert for loaded sets
    }
};

int main(int argc, char **argv) {
    // args: seed seconds outfile [start_mode: 0=random greedy, 1=from seed file] [order]
    uint64_t seed = argc > 1 ? stoull(argv[1]) : 1;
    double seconds = argc > 2 ? stod(argv[2]) : 10.0;
    string outfile = argc > 3 ? argv[3] : "best.txt";
    int mode = argc > 4 ? atoi(argv[4]) : 0;
    int order = argc > 5 ? atoi(argv[5]) : 0;
    build();
    Solver sv(seed);
    if (mode == 1) {
        string seedfile = argc > 6 ? argv[6] : "seed_d5_M367.txt";
        ifstream sf(seedfile);
        vector<int> inds;
        int a[D];
        while (true) {
            bool ok = true;
            for (int j = 0; j < D; j++) { if (!(sf >> a[j])) { ok = false; break; } }
            if (!ok) break;
            int idx = 0, p = 1;
            for (int j = 0; j < D; j++) { idx += mod7(a[j]) * p; p *= 7; }
            inds.push_back(idx);
        }
        sv.load(inds);
        sv.free_insert();
        cerr << "loaded " << inds.size() << " -> size " << sv.S.size() << endl;
    } else {
        sv.greedy(order);
    }
    int best = (int)sv.S.size();
    vector<int> bestS = sv.S;
    cerr << "greedy size " << best << " l0=" << sv.l0.size() << " l1=" << sv.l1.size() << endl;
    auto t0 = chrono::steady_clock::now();
    long long swaps = 0, steps = 0;
    double last_improve = 0;
    mt19937_64 &rng = sv.rng;
    while (true) {
        double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        if (el > seconds) break;
        steps++;
        sv.free_insert();
        if (!sv.l1.empty()) {
            int u = sv.l1.random_pick(rng);
            // find unique S-neighbor v
            int v = -1;
            for (int k = 0; k < deg; k++) { int w = adj[u][k]; if (sv.inS[w]) { v = w; break; } }
            if (v >= 0) {
                sv.remove_vertex(v);
                sv.add_vertex(u);
                swaps++;
            }
            sv.free_insert();
            if ((int)sv.S.size() > best) { best = (int)sv.S.size(); bestS = sv.S; last_improve = el; }
        } else {
            // maximal (no tight==1 candidate either): kick
            if (!sv.S.empty()) {
                int p = 1 + (int)(rng() % 3);
                for (int t = 0; t < p && !sv.S.empty(); t++) {
                    int idx = rng() % sv.S.size();
                    sv.remove_vertex(sv.S[idx]);
                }
                sv.free_insert();
            } else break;
        }
        // kick if no improvement for long
        if (el - last_improve > 0.15 + seconds * 0.005) {
            last_improve = el;
            // ruin: remove a random number of vertices (up to ~12%), then randomized refill
            int p = 2 + (int)(rng() % max(2, (int)sv.S.size() / 8));
            for (int t = 0; t < p; t++) {
                if (sv.S.empty()) break;
                int idx = rng() % sv.S.size();
                sv.remove_vertex(sv.S[idx]);
            }
            sv.free_insert();
            if ((int)sv.S.size() > best) { best = (int)sv.S.size(); bestS = sv.S; }
        }
    }
    // final free insert
    sv.free_insert();
    if ((int)sv.S.size() > best) { best = (int)sv.S.size(); bestS = sv.S; }
    cerr << "best " << best << " swaps " << swaps << " steps " << steps << " time " << seconds << endl;
    sort(bestS.begin(), bestS.end());
    ofstream ofs(outfile);
    for (int u : bestS) ofs << u << "\n";
    ofs.close();
    return 0;
}
