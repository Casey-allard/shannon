// xsearch.cpp — weighted MIS local search in C_7^{x5} with a forbidden mask (opus-lb-architect)
// Goal: X independent, |X| = 367, X ∩ F = ∅, maximise N_X = |X ∩ Nreg|.
// Input file: line1: 16807 chars mask codes per vertex: '0' forbidden, '1' allowed (A/D region), '2' allowed & N-region
//             line2: seed vertex ids (space separated) or empty
// Usage: xsearch <maskfile> <seconds> <eps> <seed> <outfile>
#include <bits/stdc++.h>
using namespace std;
static const int NV = 16807;
int nb[NV][242];
char code_[NV];
int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
    double secs = atof(argv[2]), eps = atof(argv[3]); unsigned sd = atoi(argv[4]);
    double T0 = argc > 6 ? atof(argv[6]) : 0.6, T1 = argc > 7 ? atof(argv[7]) : 0.02;
    ifstream in(argv[1]); string m; getline(in, m); string sline; getline(in, sline);
    for (int v = 0; v < NV; v++) code_[v] = m[v] - '0';
    int W[5] = {2401, 343, 49, 7, 1};
    for (int v = 0; v < NV; v++) {
        int c[5], t = v; for (int i = 4; i >= 0; i--) { c[i] = t % 7; t /= 7; }
        int k = 0;
        for (int o = 0; o < 243; o++) { if (o == 121) continue; int oo = o, u = 0;
            for (int i = 4; i >= 0; i--) { int d = oo % 3 - 1; oo /= 3; u += ((c[i] + d + 7) % 7) * W[i]; }
            nb[v][k++] = u; }
    }
    mt19937_64 rng(sd);
    vector<char> inX(NV, 0); vector<int> cnt(NV, 0); // cnt = # X-neighbours
    int sz = 0, nN = 0;
    auto add = [&](int v) { inX[v] = 1; sz++; if (code_[v] == 2) nN++; for (int k = 0; k < 242; k++) cnt[nb[v][k]]++; };
    auto rem = [&](int v) { inX[v] = 0; sz--; if (code_[v] == 2) nN--; for (int k = 0; k < 242; k++) cnt[nb[v][k]]--; };
    { stringstream ss(sline); int v; while (ss >> v) if (code_[v] && !inX[v] && cnt[v] == 0) add(v); }
    auto score = [&]() { return sz + eps * nN; };
    vector<int> allowed; for (int v = 0; v < NV; v++) if (code_[v]) allowed.push_back(v);
    double best = -1; vector<int> bestX; int bestSz = 0, bestN = 0;
    auto snapshot = [&]() { bestX.clear(); for (int v = 0; v < NV; v++) if (inX[v]) bestX.push_back(v); bestSz = sz; bestN = nN; };
    auto t0 = chrono::steady_clock::now();
    double T = T0; long it = 0;
    while (true) {
        if ((it & 1023) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el > secs) break;
            T = T0 * pow(T1 / T0, el / secs);
            if ((it & ((1 << 22) - 1)) == 0) { fprintf(stderr, "t=%.0fs it=%ld sz=%d N=%d best=(%d,%d) T=%.3f\n", el, it, sz, nN, bestSz, bestN, T); fflush(stderr);}
        }
        it++;
        // free additions
        int v = allowed[rng() % allowed.size()];
        if (inX[v]) continue;
        int c = cnt[v];
        if (c > 3) continue;
        // collect conflicting X members
        int confl[8], nc = 0;
        if (c > 0) for (int k = 0; k < 242 && nc < c; k++) if (inX[nb[v][k]]) confl[nc++] = nb[v][k];
        double before = score();
        double gain = 1 + (code_[v] == 2 ? eps : 0);
        for (int i = 0; i < nc; i++) gain -= 1 + (code_[confl[i]] == 2 ? eps : 0);
        if (gain >= 0 || exp(gain / T) > (rng() % 1000000) / 1e6) {
            for (int i = 0; i < nc; i++) rem(confl[i]);
            add(v);
            // greedy refill around removed vertices
            for (int i = 0; i < nc; i++) for (int k = 0; k < 242; k++) { int u = nb[confl[i]][k]; if (code_[u] && !inX[u] && cnt[u] == 0) add(u); }
            for (int i = 0; i < nc; i++) { int u = confl[i]; if (!inX[u] && cnt[u] == 0) add(u); }
        }
        double s = score();
        if (s > best + 1e-9) { best = s; snapshot(); }
    }
    // verify
    for (int a : bestX) for (int k = 0; k < 242; k++) { int u = nb[a][k]; if (binary_search(bestX.begin(), bestX.end(), u)) { fprintf(stderr, "INVALID\n"); return 2; } }
    for (int a : bestX) if (!code_[a]) { fprintf(stderr, "FORBIDDEN\n"); return 3; }
    FILE* f = fopen(argv[5], "w"); fprintf(f, "%d %d\n", bestSz, bestN); for (int a : bestX) fprintf(f, "%d ", a); fprintf(f, "\n"); fclose(f);
    printf("best |X|=%d N=%d\n", bestSz, bestN);
}
