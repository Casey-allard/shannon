#!/usr/bin/env python3
"""Build exact C_7^7 / (D_7 x Z_2) 12,662-orbit CSR .qgraph into .tmp_work_wa/ in <1s."""
import json, os, subprocess

BASE = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
TMP = f"{BASE}/.tmp_work_wa"
os.makedirs(TMP, exist_ok=True)

d = json.load(open(f"{BASE}/feeds/c7_7_D7xZ2_full_orbits.meta.json"))
reps = d["rep_x"]
ws = d["weights"]
with open(f"{TMP}/d7xz2_reps.txt", "w") as f:
    f.write(f"{len(reps)}\n")
    for w, r in zip(ws, reps):
        f.write(f"{w} " + " ".join(map(str, r)) + "\n")

cpp = r"""
#include <bits/stdc++.h>
using namespace std;
static inline int enc7(const int c[7]){int r=0;for(int i=0;i<7;++i)r=r*7+c[i];return r;}
int main(int argc, char** argv){
    ifstream fin(argv[1]);
    int n; fin >> n;
    vector<int> w(n);
    vector<array<int,7>> rep(n);
    vector<int> oid(823543, -1);
    for(int i=0;i<n;++i){
        fin >> w[i];
        for(int j=0;j<7;++j) fin >> rep[i][j];
        set<int> orb;
        for(int sh=0;sh<7;++sh) for(int rev=0;rev<2;++rev) for(int sgn : {1,-1}){
            int c[7];
            for(int j=0;j<7;++j){
                int idx = rev ? (6 - j) : j;
                int val = rep[i][(idx + sh) % 7];
                c[j] = (sgn == 1) ? val : ((7 - val) % 7);
            }
            orb.insert(enc7(c));
        }
        if((int)orb.size() != w[i]){ cerr << "Orbit size mismatch at " << i << ": " << orb.size() << " vs " << w[i] << "\n"; return 1; }
        for(int v : orb){
            if(oid[v] != -1){ cerr << "Orbit overlap!\n"; return 1; }
            oid[v] = i;
        }
    }
    vector<pair<int,int>> edges;
    edges.reserve(6000000);
    vector<int> seen(n, -1);
    for(int i=0;i<n;++i){
        const auto& c = rep[i];
        for(int k=0;k<2187;++k){
            int t=k, nc[7];
            for(int j=0;j<7;++j){ nc[j]=(c[j]+(t%3)-1+7)%7; t/=3; }
            int j = oid[enc7(nc)];
            if(j > i && seen[j] != i){ seen[j] = i; edges.push_back({i, j}); }
        }
    }
    FILE* fo = fopen(argv[2], "w");
    fprintf(fo, "%d %zu 1 28\n", n, edges.size());
    for(int i=0;i<n;++i) fprintf(fo, "%d%c", w[i], (i+1<n) ? ' ' : '\n');
    for(auto& e : edges) fprintf(fo, "%d %d\n", e.first, e.second);
    fclose(fo);
    printf("Built %s: n=%d edges=%zu avg_deg=%.2f\n", argv[2], n, edges.size(), 2.0*edges.size()/n);
    return 0;
}
"""
with open(f"{TMP}/build_d7xz2.cpp", "w") as f:
    f.write(cpp)
subprocess.check_call(["g++", "-O3", f"{TMP}/build_d7xz2.cpp", "-o", f"{TMP}/build_d7xz2"])
subprocess.check_call([f"{TMP}/build_d7xz2", f"{TMP}/d7xz2_reps.txt", f"{TMP}/c7_7_D7xZ2_full_12662v.qgraph"])
