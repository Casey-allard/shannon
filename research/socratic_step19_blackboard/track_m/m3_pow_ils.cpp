// Track M3 — iterated local search for maximum independent sets in strong powers G^{m} (m = 2, 3) of a small
// graph G given by an edge list, with the power graph kept implicit.  Seeded from a block ("letter") product
// solution.  Single-threaded; run several seeds in parallel.
//
// Input files:
//   graph : first line n, then lines "u v" (0-based edges of G)
//   seed  : first line B (blocks), then B lines "k v1 ... vk" (vertex lists), then line T (chosen block tuples),
//           then T lines of m block ids.  The seed = union over chosen tuples of the product of blocks.
// Usage: m3_pow_ils <graph> <m> <seed> <seconds> <rngseed> <out_prefix>
// Output: <out_prefix>.best (binary uint32 ids, id = ((a*n+b)*n+c)) written whenever a new best is found
//         (rate-limited), <out_prefix>.log
//
// Moves (all exact, plateau-accepting ILS in the style of Andrade-Resende-Werneck):
//   perturb: force-insert a random non-solution vertex of tightness 1..KMAX, removing its solution neighbours;
//   repair : insert all free vertices around the change, then (1,2)-swaps on affected solution vertices;
//   accept if |S| >= |S_before|, otherwise roll back via an undo log.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <random>
#include <chrono>
#include <algorithm>
#include <string>

using namespace std;
typedef uint32_t u32;

static int n, M;
static vector<vector<int>> NB;      // closed neighbourhoods in G
static vector<uint8_t> ADJ;         // ADJ[a*n+b] = a==b or a~b
static size_t N;
static vector<uint8_t> insol;
static vector<uint16_t> tight;
static long long solsize = 0;
static vector<pair<u32, char>> undo;  // (vertex, 'i' inserted / 'r' removed)
static bool logging = false;

static inline void decode(u32 v, int* c) {
    if (M == 2) { c[0] = v / n; c[1] = v % n; }
    else { c[2] = v % n; u32 r = v / n; c[1] = r % n; c[0] = r / n; }
}
static inline u32 enc(const int* c) {
    return M == 2 ? (u32)(c[0] * n + c[1]) : (u32)((c[0] * n + c[1]) * n + c[2]);
}
template <class F> static inline void for_nbrs(u32 v, F f) {
    int c[3]; decode(v, c);
    if (M == 2) {
        for (int a : NB[c[0]]) for (int b : NB[c[1]]) { u32 u = a * n + b; if (u != v) f(u); }
    } else {
        for (int a : NB[c[0]]) for (int b : NB[c[1]]) { u32 ab = (a * n + b) * n; for (int cc : NB[c[2]]) { u32 u = ab + cc; if (u != v) f(u); } }
    }
}
static inline bool adjacent(u32 u, u32 v) {  // u != v assumed
    int a[3], b[3]; decode(u, a); decode(v, b);
    for (int k = 0; k < M; k++) if (!ADJ[a[k] * n + b[k]]) return false;
    return true;
}
static inline void ins(u32 v) {
    insol[v] = 1; solsize++;
    for_nbrs(v, [&](u32 u) { tight[u]++; });
    if (logging) undo.push_back({v, 'i'});
}
static inline void rem(u32 v) {
    insol[v] = 0; solsize--;
    for_nbrs(v, [&](u32 u) { tight[u]--; });
    if (logging) undo.push_back({v, 'r'});
}
static void rollback() {
    logging = false;
    for (size_t i = undo.size(); i-- > 0;) {
        if (undo[i].second == 'i') rem(undo[i].first); else ins(undo[i].first);
    }
    undo.clear();
}

static mt19937_64 rng;

// try a (1,2)-swap at solution vertex x; returns true if improved
static bool swap12(u32 x, vector<u32>& touched) {
    static vector<u32> T;
    T.clear();
    for_nbrs(x, [&](u32 u) { if (!insol[u] && tight[u] == 1) T.push_back(u); });
    if (T.size() < 2) return false;
    shuffle(T.begin(), T.end(), rng);
    for (size_t i = 0; i < T.size(); i++)
        for (size_t j = i + 1; j < T.size(); j++)
            if (!adjacent(T[i], T[j])) {
                rem(x); ins(T[i]); ins(T[j]);
                // greedily add any further free vertices around x
                for_nbrs(x, [&](u32 u) { if (!insol[u] && tight[u] == 0) { ins(u); touched.push_back(u); } });
                touched.push_back(T[i]); touched.push_back(T[j]);
                return true;
            }
    return false;
}

int main(int argc, char** argv) {
    if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
    const char* gpath = argv[1]; M = atoi(argv[2]); const char* spath = argv[3];
    double secs = atof(argv[4]); rng.seed(strtoull(argv[5], 0, 10)); string out = argv[6];
    FILE* f = fopen(gpath, "r"); if (!f) return 2;
    if (fscanf(f, "%d", &n) != 1) return 3;
    NB.assign(n, {}); ADJ.assign((size_t)n * n, 0);
    for (int i = 0; i < n; i++) { NB[i].push_back(i); ADJ[(size_t)i * n + i] = 1; }
    int a, b;
    while (fscanf(f, "%d %d", &a, &b) == 2) { NB[a].push_back(b); NB[b].push_back(a); ADJ[(size_t)a * n + b] = ADJ[(size_t)b * n + a] = 1; }
    fclose(f);
    N = 1; for (int k = 0; k < M; k++) N *= n;
    insol.assign(N, 0); tight.assign(N, 0);
    // seed
    f = fopen(spath, "r"); if (!f) return 4;
    int B; if (fscanf(f, "%d", &B) != 1) return 5;
    vector<vector<int>> blocks(B);
    for (int i = 0; i < B; i++) { int k; if (fscanf(f, "%d", &k) != 1) return 6; blocks[i].resize(k); for (int j = 0; j < k; j++) if (fscanf(f, "%d", &blocks[i][j]) != 1) return 7; }
    int T; if (fscanf(f, "%d", &T) != 1) return 8;
    long long seedsz = 0;
    for (int t = 0; t < T; t++) {
        int id[3]; for (int k = 0; k < M; k++) if (fscanf(f, "%d", &id[k]) != 1) return 9;
        if (M == 2) { for (int x : blocks[id[0]]) for (int y : blocks[id[1]]) { int c[3] = {x, y, 0}; u32 v = enc(c); if (insol[v]) { fprintf(stderr, "dup\n"); return 10; } if (tight[v]) { fprintf(stderr, "seed conflict\n"); return 11; } ins(v); seedsz++; } }
        else { for (int x : blocks[id[0]]) for (int y : blocks[id[1]]) for (int z : blocks[id[2]]) { int c[3] = {x, y, z}; u32 v = enc(c); if (insol[v]) { fprintf(stderr, "dup\n"); return 10; } ins(v); seedsz++; } }
    }
    fclose(f);
    // verify seed independence (cheap global check)
    long long bad = 0;
    for (u32 v = 0; v < N; v++) if (insol[v] && tight[v]) bad++;
    FILE* lg = fopen((out + ".log").c_str(), "w");
    fprintf(lg, "n=%d m=%d N=%zu seed=%lld seed_conflict_vertices=%lld\n", n, M, N, seedsz, bad); fflush(lg);
    if (bad) return 12;
    // fill free vertices
    for (u32 v = 0; v < N; v++) if (!insol[v] && tight[v] == 0) ins(v);
    long long best = solsize;
    fprintf(lg, "after greedy fill: %lld\n", best); fflush(lg);
    auto t0 = chrono::steady_clock::now();
    auto lastsave = t0;
    bool dirty = true;
    auto save = [&]() {
        FILE* o = fopen((out + ".best").c_str(), "wb");
        for (u32 v = 0; v < N; v++) if (insol[v]) fwrite(&v, 4, 1, o);
        fclose(o); dirty = false;
    };
    save();
    uniform_int_distribution<u32> pick(0, (u32)(N - 1));
    const int KMAX = 3;
    long long it = 0, acc = 0, imp = 0;
    double nextlog = 0;
    vector<u32> removed, touched, queue;
    while (true) {
        it++;
        if ((it & 1023) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el > secs) break;
            if (el > nextlog) { nextlog += 300; fprintf(lg, "it=%lld t=%.0f cur=%lld best=%lld acc=%lld imp=%lld\n", it, el, solsize, best, acc, imp); fflush(lg); }
            if (dirty && chrono::duration<double>(chrono::steady_clock::now() - lastsave).count() > 600) { save(); lastsave = chrono::steady_clock::now(); }
        }
        u32 v = pick(rng);
        if (insol[v] || tight[v] == 0 || tight[v] > KMAX) continue;
        long long before = solsize;
        logging = true; undo.clear(); removed.clear(); touched.clear();
        for_nbrs(v, [&](u32 u) { if (insol[u]) removed.push_back(u); });
        for (u32 r : removed) rem(r);
        ins(v);
        // free vertices around removed
        for (u32 r : removed) for_nbrs(r, [&](u32 u) { if (!insol[u] && tight[u] == 0) { ins(u); touched.push_back(u); } });
        // (1,2)-swaps on solution vertices near the change
        queue.clear();
        for (u32 r : removed) for_nbrs(r, [&](u32 u) { if (!insol[u] && tight[u] == 1) { for_nbrs(u, [&](u32 w) { if (insol[w]) queue.push_back(w); }); } });
        size_t qi = 0;
        while (qi < queue.size() && qi < 4096) {
            u32 x = queue[qi++];
            if (!insol[x]) continue;
            size_t tb = touched.size();
            if (swap12(x, touched)) {
                for (size_t k = tb; k < touched.size(); k++) for_nbrs(touched[k], [&](u32 u) { if (!insol[u] && tight[u] == 1) for_nbrs(u, [&](u32 w) { if (insol[w]) queue.push_back(w); }); });
            }
        }
        if (solsize < before) { rollback(); continue; }
        logging = false; undo.clear(); acc++;
        if (solsize > best) { best = solsize; imp++; dirty = true; fprintf(lg, "NEW BEST %lld at it=%lld\n", best, it); fflush(lg); }
    }
    // final: restore is not tracked; current solution is >= best only if no plateau loss (plateau never decreases)
    if (dirty) save();
    fprintf(lg, "DONE it=%lld best=%lld final=%lld\n", it, best, solsize); fclose(lg);
    return 0;
}
