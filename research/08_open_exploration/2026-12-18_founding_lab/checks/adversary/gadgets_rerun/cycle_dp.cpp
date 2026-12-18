#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <climits>
using namespace std;
// Maximum-weight closed walk of length 7 in a symmetric compatibility graph.
// Reads: ns, m; weights w[0..ns-1]; m undirected edges.
// A sequence S0..S6 with consecutive cyclic compatibility has weight sum w(Si).
// DP: start s, 6 transitions, require last vertex compatible with s.
int main(int argc, char** argv) {
    if (argc < 2) { cerr << "usage: cycle_dp compatfile [beststart]\n"; return 2; }
    ifstream in(argv[1]);
    int ns, m; in >> ns >> m;
    vector<int> w(ns);
    for (int i = 0; i < ns; i++) in >> w[i];
    vector<vector<int>> adj(ns);
    for (int e = 0; e < m; e++) {
        int u, v; in >> u >> v;
        adj[u].push_back(v); adj[v].push_back(u);
    }
    const int NEG = -1000000000;
    int best = -1, bestS = -1, bestV = -1;
    vector<int> dp(ns), ndp(ns);
    for (int s = 0; s < ns; s++) {
        fill(dp.begin(), dp.end(), NEG);
        dp[s] = w[s];
        for (int step = 1; step <= 6; step++) {
            fill(ndp.begin(), ndp.end(), NEG);
            for (int v = 0; v < ns; v++) {
                int b = NEG;
                for (int u : adj[v]) if (dp[u] > b) b = dp[u];
                if (b > NEG/2) ndp[v] = b + w[v];
            }
            dp.swap(ndp);
        }
        for (int v : adj[s]) {
            if (dp[v] > best) { best = dp[v]; bestS = s; bestV = v; }
        }
    }
    cout << "best=" << best << " start=" << bestS << " last=" << bestV << "\n";
    // reconstruct for bestS
    vector<vector<int>> par(7, vector<int>(ns, -1));
    fill(dp.begin(), dp.end(), NEG); dp[bestS] = w[bestS];
    for (int step = 1; step <= 6; step++) {
        fill(ndp.begin(), ndp.end(), NEG);
        for (int v = 0; v < ns; v++) {
            int b = NEG, bu = -1;
            for (int u : adj[v]) if (dp[u] > b) { b = dp[u]; bu = u; }
            if (b > NEG/2) { ndp[v] = b + w[v]; par[step][v] = bu; }
        }
        dp.swap(ndp);
    }
    vector<int> seq(7);
    int cur = bestV;
    seq[6] = cur;
    for (int step = 6; step >= 1; step--) {
        cur = par[step][cur];
        seq[step-1] = cur;
    }
    cout << "seq";
    for (int i = 0; i < 7; i++) cout << " " << seq[i];
    cout << "\nweights";
    for (int i = 0; i < 7; i++) cout << " " << w[seq[i]];
    cout << "\n";
    return 0;
}
