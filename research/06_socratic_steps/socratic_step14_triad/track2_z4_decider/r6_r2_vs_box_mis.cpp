// Step 14 Track 2B: Fast 2-thread C++ B_0(M) (15,625v) + full-free MIS sweep across ALL 17 r=6
// edge-free matrices spanning R2 in [0.288, 3.297], directly testing the Y5_neg High-R2/K2 hypothesis!
// Strictly verifies 0 conflicts on raw 6D coordinates in Z_7^6.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

using namespace std;

static constexpr int N6 = 117649;
static constexpr int DEG6 = 728;
static int8_t COORD[N6][6];
static int8_t OFF6[DEG6][6];
static int8_t MOD7[21];

static void init_tables() {
    for (int i = 0; i < 21; ++i) MOD7[i] = (i % 7 + 7) % 7;
    for (int v = 0; v < N6; ++v) {
        int t = v;
        for (int j = 0; j < 6; ++j) { COORD[v][j] = t % 7; t /= 7; }
    }
    int oi = 0;
    for (int d0 = -1; d0 <= 1; ++d0)
    for (int d1 = -1; d1 <= 1; ++d1)
    for (int d2 = -1; d2 <= 1; ++d2)
    for (int d3 = -1; d3 <= 1; ++d3)
    for (int d4 = -1; d4 <= 1; ++d4)
    for (int d5 = -1; d5 <= 1; ++d5) {
        if (!d0 && !d1 && !d2 && !d3 && !d4 && !d5) continue;
        OFF6[oi][0]=d0; OFF6[oi][1]=d1; OFF6[oi][2]=d2;
        OFF6[oi][3]=d3; OFF6[oi][4]=d4; OFF6[oi][5]=d5;
        ++oi;
    }
}

static bool verify_raw(const vector<int> &verts) {
    vector<uint8_t> mk(N6, 0);
    for (int v : verts) { if (v < 0 || v >= N6 || mk[v]) return false; mk[v] = 1; }
    for (int v : verts) {
        const int8_t *c = COORD[v];
        for (int oi = 0; oi < DEG6; ++oi) {
            const int8_t *df = OFF6[oi];
            int nv = MOD7[c[0]+df[0]+7] + MOD7[c[1]+df[1]+7]*7 + MOD7[c[2]+df[2]+7]*49
                   + MOD7[c[3]+df[3]+7]*343 + MOD7[c[4]+df[4]+7]*2401 + MOD7[c[5]+df[5]+7]*16807;
            if (mk[nv]) return false;
        }
    }
    return true;
}

static pair<int, int> eval_box_mis(const int M[6][6], double sec, uint64_t seed) {
    vector<int> verts; verts.reserve(16000);
    for (int v = 0; v < N6; ++v) {
        bool ok = true;
        for (int i = 0; i < 6; ++i) {
            int s = 0;
            for (int j = 0; j < 6; ++j) s += M[i][j] * COORD[v][j];
            int r = s % 7;
            if (r == 3 || r == 4) { ok = false; break; }
        }
        if (ok) verts.push_back(v);
    }
    int n = (int)verts.size();
    static int g2l[N6];
    memset(g2l, -1, sizeof(g2l));
    for (int i = 0; i < n; ++i) g2l[verts[i]] = i;

    vector<vector<int>> adj(n);
    #pragma omp parallel for num_threads(2)
    for (int u = 0; u < n; ++u) {
        const int8_t *c = COORD[verts[u]];
        auto &au = adj[u]; au.reserve(120);
        for (int oi = 0; oi < DEG6; ++oi) {
            const int8_t *df = OFF6[oi];
            int nv = MOD7[c[0]+df[0]+7] + MOD7[c[1]+df[1]+7]*7 + MOD7[c[2]+df[2]+7]*49
                   + MOD7[c[3]+df[3]+7]*343 + MOD7[c[4]+df[4]+7]*2401 + MOD7[c[5]+df[5]+7]*16807;
            int lu = g2l[nv];
            if (lu >= 0) au.push_back(lu);
        }
        sort(au.begin(), au.end());
    }

    int best_sz = 0;
    vector<int> best_local;
    auto t0 = chrono::steady_clock::now();
    #pragma omp parallel num_threads(2)
    {
        mt19937_64 rng(seed + 10007ULL * omp_get_thread_num());
        vector<uint8_t> in_s(n, 0);
        vector<int16_t> conf(n, 0);
        vector<int> owner_sum(n, 0);
        vector<int> cur, free_l, tight_l;
        vector<int> pos_c(n,-1), pos_f(n,-1), pos_t(n,-1), tabu(n,0);
        vector<vector<int>> bkt(n);
        auto f_add = [&](int u){ if (pos_f[u]<0){ pos_f[u]=free_l.size(); free_l.push_back(u);} };
        auto f_rem = [&](int u){ int p=pos_f[u]; if(p>=0){ int l=free_l.back(); free_l[p]=l; pos_f[l]=p; free_l.pop_back(); pos_f[u]=-1;} };
        auto t_add = [&](int u){ if (pos_t[u]<0){ pos_t[u]=tight_l.size(); tight_l.push_back(u);} };
        auto t_rem = [&](int u){ int p=pos_t[u]; if(p>=0){ int l=tight_l.back(); tight_l[p]=l; pos_t[l]=p; tight_l.pop_back(); pos_t[u]=-1;} };
        auto add_v = [&](int u){
            in_s[u]=1; pos_c[u]=cur.size(); cur.push_back(u); f_rem(u); t_rem(u);
            for (int w : adj[u]) { int c=++conf[w]; owner_sum[w]+=u; if(!in_s[w]){ if(c==1){f_rem(w);t_add(w);} else if(c==2) t_rem(w);} }
        };
        auto rem_v = [&](int u){
            in_s[u]=0; int p=pos_c[u], l=cur.back(); cur[p]=l; pos_c[l]=p; cur.pop_back(); pos_c[u]=-1;
            if(conf[u]==0) f_add(u); else if(conf[u]==1) t_add(u);
            for (int w : adj[u]) { int c=--conf[w]; owner_sum[w]-=u; if(!in_s[w]){ if(c==0){t_rem(w);f_add(w);} else if(c==1) t_add(w);} }
        };
        int lb = 0;
        vector<int> lbest;
        while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < sec) {
            fill(in_s.begin(),in_s.end(),0); fill(conf.begin(),conf.end(),0); fill(owner_sum.begin(),owner_sum.end(),0);
            fill(pos_c.begin(),pos_c.end(),-1); fill(pos_f.begin(),pos_f.end(),-1); fill(pos_t.begin(),pos_t.end(),-1);
            fill(tabu.begin(),tabu.end(),0); cur.clear(); free_l.clear(); tight_l.clear();
            for (int u=0; u<n; ++u) f_add(u);
            while (!free_l.empty()) {
                int bu = free_l[rng()%free_l.size()];
                for (int k=0; k<2; ++k) { int c = free_l[rng()%free_l.size()]; if (adj[c].size() < adj[bu].size()) bu = c; }
                add_v(bu);
            }
            if ((int)cur.size() > lb) { lb = (int)cur.size(); lbest = cur; }
            int no_imp = 0;
            for (int step = 1; step <= 45000; ++step) {
                if ((step & 1023) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= sec) break;
                if (!free_l.empty()) {
                    while (!free_l.empty()) add_v(free_l[rng()%free_l.size()]);
                    if ((int)cur.size() > lb) { lb = (int)cur.size(); lbest = cur; no_imp = 0; }
                    continue;
                }
                vector<int> touched;
                for (int u : tight_l) { int v = owner_sum[u]; if (bkt[v].empty()) touched.push_back(v); bkt[v].push_back(u); }
                bool did12 = false;
                if (!touched.empty()) {
                    int s0 = rng()%touched.size();
                    for (size_t k=0; k<touched.size() && !did12; ++k) {
                        int v = touched[(s0+k)%touched.size()];
                        auto &bv = bkt[v];
                        for (size_t i=0; i<bv.size() && !did12; ++i)
                            for (size_t j=i+1; j<bv.size(); ++j)
                                if (!binary_search(adj[bv[i]].begin(), adj[bv[i]].end(), bv[j])) {
                                    rem_v(v); add_v(bv[i]); add_v(bv[j]); did12 = true; break;
                                }
                    }
                }
                for (int v : touched) bkt[v].clear();
                if (did12) { if ((int)cur.size() > lb) { lb = (int)cur.size(); lbest = cur; no_imp = 0; } continue; }
                int cu = -1;
                if (!tight_l.empty()) {
                    for (int t=0; t<16; ++t) { int u = tight_l[rng()%tight_l.size()]; if (tabu[u] <= step) { cu = u; break; } }
                }
                if (cu >= 0) { int v = owner_sum[cu]; rem_v(v); add_v(cu); tabu[v] = step + 7 + (rng()%9); }
                else { for (int kk=0; kk<2 && !cur.empty(); ++kk) { int v = cur[rng()%cur.size()]; rem_v(v); tabu[v] = step + 9; } }
                if (++no_imp > 10000) break;
            }
        }
        #pragma omp critical
        { if (lb > best_sz) { best_sz = lb; best_local = lbest; } }
    }
    vector<int> orig;
    for (int lu : best_local) orig.push_back(verts[lu]);
    vector<uint8_t> blk(N6, 0);
    for (int v : orig) {
        blk[v] = 1;
        const int8_t *c = COORD[v];
        for (int oi = 0; oi < DEG6; ++oi) {
            const int8_t *df = OFF6[oi];
            int nv = MOD7[c[0]+df[0]+7] + MOD7[c[1]+df[1]+7]*7 + MOD7[c[2]+df[2]+7]*49
                   + MOD7[c[3]+df[3]+7]*343 + MOD7[c[4]+df[4]+7]*2401 + MOD7[c[5]+df[5]+7]*16807;
            blk[nv] = 1;
        }
    }
    vector<int> ext = orig;
    for (int v = 0; v < N6; ++v) {
        if (!blk[v]) {
            ext.push_back(v); blk[v] = 1;
            const int8_t *c = COORD[v];
            for (int oi = 0; oi < DEG6; ++oi) {
                const int8_t *df = OFF6[oi];
                int nv = MOD7[c[0]+df[0]+7] + MOD7[c[1]+df[1]+7]*7 + MOD7[c[2]+df[2]+7]*49
                       + MOD7[c[3]+df[3]+7]*343 + MOD7[c[4]+df[4]+7]*2401 + MOD7[c[5]+df[5]+7]*16807;
                blk[nv] = 1;
            }
        }
    }
    if (!verify_raw(ext)) { fprintf(stderr, "VERIFY FAIL!\n"); exit(2); }
    return {best_sz, (int)ext.size()};
}

int main() {
    init_tables();
    ifstream fin("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/r6_mats_for_cpp.txt");
    int nmats; fin >> nmats;
    ofstream fout("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/r6_cpp_mis_out.txt");
    for (int k = 0; k < nmats; ++k) {
        string name; fin >> name;
        int M[6][6];
        for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) fin >> M[i][j];
        auto [inbox, ext] = eval_box_mis(M, 2.2, 14000ULL + 97ULL * k);
        printf("  %-26s -> inBox=%4d | +fullFree=%4d (rate=%.5f) [0-conf OK]\n",
               name.c_str(), inbox, ext, pow((double)ext, 1.0/6.0));
        fflush(stdout);
        fout << name << " " << inbox << " " << ext << "\n";
    }
    return 0;
}
