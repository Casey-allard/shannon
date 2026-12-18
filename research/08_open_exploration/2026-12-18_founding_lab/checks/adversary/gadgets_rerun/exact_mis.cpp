#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <chrono>
#include <cstdint>
#include <algorithm>
using namespace std;
// Exact maximum independent set on the input graph.
// Internally solves maximum clique on the complement by bitset branch-and-bound
// with greedy-colouring bounds (Tomita-style MCQ).
static int n, W;
static vector<vector<unsigned long long>> cadj; // complement adjacency bits
static vector<int> bestSet, R;
static int best = 0;
static long long nodes = 0;
static chrono::steady_clock::time_point t0;

static inline bool isEmpty(const vector<unsigned long long>& a) {
    for (auto x : a) if (x) return false;
    return true;
}

static void colorSort(const vector<unsigned long long>& P,
                      vector<int>& order, vector<int>& color) {
    order.clear(); color.clear();
    vector<unsigned long long> rem = P, avail(W);
    int col = 0;
    while (!isEmpty(rem)) {
        col++;
        avail = rem;
        while (!isEmpty(avail)) {
            int v = -1;
            for (int w = 0; w < W; w++) {
                if (avail[w]) { v = w * 64 + __builtin_ctzll(avail[w]); break; }
            }
            if (v < 0) break;
            order.push_back(v); color.push_back(col);
            rem[v >> 6] &= ~(1ULL << (v & 63));
            avail[v >> 6] &= ~(1ULL << (v & 63));
            for (int w = 0; w < W; w++) avail[w] &= ~cadj[v][w];
        }
    }
}

static void expand(int depth, const vector<unsigned long long>& P) {
    nodes++;
    if ((nodes & ((1LL << 20) - 1)) == 0) {
        double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        cerr << "[progress] nodes=" << nodes << " best=" << best << " sec=" << sec << "\n";
        cerr.flush();
    }
    vector<int> order, color;
    colorSort(P, order, color);
    int m = (int)order.size();
    for (int i = m - 1; i >= 0; i--) {
        if (depth + color[i] <= best) return;
        int v = order[i];
        vector<unsigned long long> Pnew(W, 0);
        for (int j = 0; j < i; j++) {
            int u = order[j];
            if ((cadj[v][u >> 6] >> (u & 63)) & 1ULL)
                Pnew[u >> 6] |= (1ULL << (u & 63));
        }
        R.push_back(v);
        if (depth + 1 > best) { best = depth + 1; bestSet = R; }
        if (!isEmpty(Pnew)) expand(depth + 1, Pnew);
        R.pop_back();
    }
}

int main(int argc, char** argv) {
    if (argc < 2) { cerr << "usage: exact_mis edgefile [seedfile]\n"; return 2; }
    ifstream in(argv[1]);
    int m; in >> n >> m;
    vector<vector<unsigned long long>> adj(n, vector<unsigned long long>((n + 63) / 64, 0));
    W = (n + 63) / 64;
    for (int e = 0; e < m; e++) {
        int u, v; in >> u >> v;
        adj[u][v >> 6] |= 1ULL << (v & 63);
        adj[v][u >> 6] |= 1ULL << (u & 63);
    }
    cadj.assign(n, vector<unsigned long long>(W, ~0ULL));
    for (int i = 0; i < n; i++) {
        for (int w = 0; w < W; w++) cadj[i][w] &= ~adj[i][w];
        cadj[i][i >> 6] &= ~(1ULL << (i & 63));
        if (n % 64) cadj[i][W - 1] &= ((1ULL << (n % 64)) - 1);
    }
    if (argc >= 3) {
        ifstream sf(argv[2]);
        int s; sf >> s;
        best = s; bestSet.resize(s);
        for (int i = 0; i < s; i++) sf >> bestSet[i];
    }
    vector<unsigned long long> P(W, ~0ULL);
    if (n % 64) P[W - 1] = (1ULL << (n % 64)) - 1;
    t0 = chrono::steady_clock::now();
    expand(0, P);
    double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    // verify bestSet is an independent set in original graph using original adj
    bool ok = true;
    for (int i = 0; i < best; i++) for (int j = i + 1; j < best; j++) {
        int u = bestSet[i], v = bestSet[j];
        if ((adj[u][v >> 6] >> (v & 63)) & 1ULL) ok = false;
    }
    cout << "{\"n\":" << n << ",\"alpha\":" << best << ",\"nodes\":" << nodes
         << ",\"seconds\":" << sec << ",\"witness_ok\":" << (ok ? "true" : "false")
         << ",\"witness\":[";
    for (int i = 0; i < best; i++) { if (i) cout << ","; cout << bestSet[i]; }
    cout << "]}\n";
    return 0;
}
