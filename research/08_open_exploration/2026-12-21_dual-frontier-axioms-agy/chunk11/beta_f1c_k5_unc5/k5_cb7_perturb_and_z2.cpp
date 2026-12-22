// Chunk 11 Goal B (Part 3) — 231-Perturbation Climb + Z_2-Quotient Hunt on C_7^4 ⊠ Cbar_7!
//
// 1. Perturb the 231 = alpha(C_7^3) * 7 = 33 * 7 lifts (K_33 x {(d,w): d=w}) across
//    10 diverse Aut(C_7^3) orbits from k33_aut_orbits.json, running aggressive 1/2/3-drop
//    plateau LS on the FULL 16,807-vertex graph to test if |I| can climb past 231 -> 243+!
// 2. Test Z_2 quotients of C_7^4 ⊠ Cbar_7 under (a,b,c,d,w) -> (g(a,b,c,d), (4-w) mod 7)
//    (~8,400 orbits each!) across 6 canonical involutions g in Aut(C_7^4):
//      (1,1,1,-1), (1,1,-1,-1), (1,-1,-1,-1), (-1,-1,-1,-1),
//      (1,1,1,1) swap(a,b), (1,1,-1,-1) swap(a,b)
//    using exact CLARABEL y* vectors for [20,20,20,20,20,68,68], [30,30,30,30,30,48,48],
//    [35,35,35,35,35,34,34], and uniform [1,1,1,1,1,1,1]!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra k5_cb7_perturb_and_z2.cpp -o k5_cb7_perturb_and_z2
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static constexpr int NV = 16807;
static inline int coord4(int a,int b,int c,int d){ return ((a*7+b)*7+c)*7+d; }
static inline bool c7_cl(int x,int y){ int df=(x-y+7)%7; return df<=1||df==6; }
static inline bool cb7_cl(int x,int y){ int df=(x-y+7)%7; return df==0||(df>=2&&df<=5); }

static uint16_t FULL_ADJ[NV][404];
static void init_full_adj() {
    static const int dws[5] = {0,2,3,4,5};
    for (int u=0;u<NV;u++) {
        int w1=u%7, t1=u/7;
        int d1=t1%7, c1=(t1/7)%7, b1=(t1/49)%7, a1=t1/343;
        int k=0;
        for (int dw : dws) {
            int w2=(w1+dw)%7;
            for (int da=-1;da<=1;da++) for (int db=-1;db<=1;db++)
            for (int dc=-1;dc<=1;dc++) for (int dd=-1;dd<=1;dd++) {
                if (dw==0&&da==0&&db==0&&dc==0&&dd==0) continue;
                FULL_ADJ[u][k++] = uint16_t(coord4((a1+da+7)%7,(b1+db+7)%7,(c1+dc+7)%7,(d1+dd+7)%7)*7+w2);
            }
        }
    }
}

static vector<vector<int>> load_orbits(const string& path) {
    ifstream f(path); string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    vector<vector<int>> out; vector<int> cur; int val=0; bool in_n=false;
    for (char c : s) {
        if (c>='0'&&c<='9') { val=val*10+(c-'0'); in_n=true; }
        else {
            if (in_n) { cur.push_back(val); val=0; in_n=false; }
            if (c=='[') cur.clear();
            else if (c==']'&&!cur.empty()) { out.push_back(cur); cur.clear(); }
        }
    }
    return out;
}

static vector<int> lift_k33_231(const vector<int>& k33, int shift_w = 0) {
    vector<int> out;
    out.reserve(231);
    for (int id3 : k33) {
        int a = id3/49, b = (id3/7)%7, c = id3%7;
        for (int d = 0; d < 7; d++) {
            int w = (d + shift_w) % 7;
            out.push_back(coord4(a,b,c,d)*7 + w);
        }
    }
    return out;
}

struct FullRes { int best_sz=0; double best_val=-1.0; array<int,7> best_m{}; vector<int> best_verts; };

static FullRes full_ls_perturb(const array<double,7>& wt, const vector<int>& init_verts,
                               int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    vector<uint8_t> in_I(NV, 0);
    vector<int> conf(NV, 0);
    vector<int> sel; sel.reserve(300);
    double cur_val = 0.0; int cur_sz = 0;
    for (int u : init_verts) if (!in_I[u]&&conf[u]==0) {
        in_I[u]=1; sel.push_back(u); cur_sz++; cur_val+=wt[u%7];
        const uint16_t* nb = FULL_ADJ[u];
        for (int k=0;k<404;k++) conf[nb[k]]++;
    }
    double best_val=cur_val; int best_sz=cur_sz; vector<uint8_t> best_in=in_I;
    vector<int> fc, dr, ad; fc.reserve(1024);
    double wmax=*max_element(wt.begin(),wt.end());
    for (int step=0;step<n_steps;step++) {
        if (sel.empty()) break;
        double frac=double(step)/double(n_steps);
        double T=0.9*wmax*pow(0.015/0.9, frac);
        int rm=rng()%10; int kd=(rm<5)?1:(rm<8?2:3);
        if (kd>(int)sel.size()) kd=(int)sel.size();
        dr.clear(); double dv=0.0;
        for (int i=0;i<kd;i++) {
            int p=rng()%sel.size(); int u=sel[p]; sel[p]=sel.back(); sel.pop_back();
            in_I[u]=0; dv+=wt[u%7]; cur_val-=wt[u%7]; cur_sz--;
            const uint16_t* nb=FULL_ADJ[u];
            for (int k=0;k<404;k++) conf[nb[k]]--;
            dr.push_back(u);
        }
        fc.clear();
        for (int u : dr) {
            const uint16_t* nb=FULL_ADJ[u];
            for (int k=0;k<404;k++) { int v=nb[k]; if (!in_I[v]&&conf[v]==0) fc.push_back(v); }
            if (!in_I[u]&&conf[u]==0) fc.push_back(u);
        }
        shuffle(fc.begin(),fc.end(),rng);
        ad.clear(); double av=0.0;
        for (int v : fc) if (!in_I[v]&&conf[v]==0) {
            in_I[v]=1; sel.push_back(v); ad.push_back(v); av+=wt[v%7]; cur_val+=wt[v%7]; cur_sz++;
            const uint16_t* nb=FULL_ADJ[v];
            for (int k=0;k<404;k++) conf[nb[k]]++;
        }
        double delta=av-dv;
        if (cur_val>best_val+1e-9 || (fabs(cur_val-best_val)<=1e-9 && cur_sz>best_sz)) {
            best_val=cur_val; best_sz=cur_sz; best_in=in_I;
        }
        if (delta<-1e-9 && uniform_real_distribution<double>(0.0,1.0)(rng)>=exp(delta/T)) {
            for (int v : ad) {
                in_I[v]=0; cur_val-=wt[v%7]; cur_sz--;
                const uint16_t* nb=FULL_ADJ[v];
                for (int k=0;k<404;k++) conf[nb[k]]--;
            }
            sel.resize(sel.size()-ad.size());
            for (int u : dr) {
                in_I[u]=1; sel.push_back(u); cur_val+=wt[u%7]; cur_sz++;
                const uint16_t* nb=FULL_ADJ[u];
                for (int k=0;k<404;k++) conf[nb[k]]++;
            }
        }
    }
    FullRes res; res.best_sz=best_sz; res.best_val=best_val;
    for (int u=0;u<NV;u++) if (best_in[u]) { res.best_verts.push_back(u); res.best_m[u%7]++; }
    return res;
}

// Z_2 quotient of C_7^4 ⊠ Cbar_7 under (a,b,c,d,w) -> (g(a,b,c,d), (4-w)%7)
struct Z2Quot {
    string name;
    int n_orb = 0;
    vector<vector<int>> orb_pts;   // full vertex ids (1 or 2)
    vector<int> orb_sz;
    vector<array<int,7>> orb_mw;
    vector<vector<int>> adj;
};

static Z2Quot build_z2_cb7(const string& name, array<int,4> sg, bool swap_ab) {
    auto sig = [&](int u) -> int {
        int w=u%7, t=u/7;
        int d=t%7, c=(t/7)%7, b=(t/49)%7, a=t/343;
        if (swap_ab) swap(a, b);
        a = sg[0]>0 ? a : (7-a)%7;
        b = sg[1]>0 ? b : (7-b)%7;
        c = sg[2]>0 ? c : (7-c)%7;
        d = sg[3]>0 ? d : (7-d)%7;
        w = (4 - w + 7) % 7;
        return coord4(a,b,c,d)*7 + w;
    };
    auto is_adj = [&](int u, int v) -> bool {
        if (u==v) return false;
        int w1=u%7,t1=u/7, w2=v%7,t2=v/7;
        if (!cb7_cl(w1,w2)) return false;
        int d1=t1%7,c1=(t1/7)%7,b1=(t1/49)%7,a1=t1/343;
        int d2=t2%7,c2=(t2/7)%7,b2=(t2/49)%7,a2=t2/343;
        return c7_cl(a1,a2)&&c7_cl(b1,b2)&&c7_cl(c1,c2)&&c7_cl(d1,d2);
    };

    Z2Quot q; q.name = name;
    vector<int> seen(NV, 0);
    vector<int> pt_to_orb(NV, -1);
    for (int u=0;u<NV;u++) {
        if (seen[u]) continue;
        int v = sig(u);
        seen[u] = seen[v] = 1;
        if (u == v) {
            int oi = q.n_orb++;
            pt_to_orb[u] = oi;
            q.orb_pts.push_back({u});
            q.orb_sz.push_back(1);
            array<int,7> mw{}; mw[u%7]=1; q.orb_mw.push_back(mw);
        } else if (!is_adj(u, v)) {
            int oi = q.n_orb++;
            pt_to_orb[u] = pt_to_orb[v] = oi;
            q.orb_pts.push_back({u, v});
            q.orb_sz.push_back(2);
            array<int,7> mw{}; mw[u%7]++; mw[v%7]++; q.orb_mw.push_back(mw);
        }
    }
    q.adj.resize(q.n_orb);
    vector<int> mark(q.n_orb, -1);
    for (int oi=0;oi<q.n_orb;oi++) {
        for (int u : q.orb_pts[oi]) {
            const uint16_t* nb = FULL_ADJ[u];
            for (int k=0;k<404;k++) {
                int oj = pt_to_orb[nb[k]];
                if (oj >= 0 && oj != oi && mark[oj] != oi) {
                    mark[oj] = oi;
                    q.adj[oi].push_back(oj);
                }
            }
        }
    }
    return q;
}

static FullRes z2_ls(const Z2Quot& q, const array<double,7>& wt, int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    int n = q.n_orb;
    vector<double> ow(n, 0.0);
    for (int i=0;i<n;i++) {
        double s = 0.0;
        for (int w=0;w<7;w++) s += wt[w]*q.orb_mw[i][w];
        ow[i] = s;
    }
    vector<uint8_t> in_I(n, 0);
    vector<int> conf(n, 0);
    vector<int> sel; sel.reserve(200);
    double cur_val = 0.0; int cur_sz = 0;

    vector<int> perm(n); iota(perm.begin(),perm.end(),0); shuffle(perm.begin(),perm.end(),rng);
    for (int u : perm) if (conf[u]==0) {
        in_I[u]=1; sel.push_back(u); cur_sz+=q.orb_sz[u]; cur_val+=ow[u];
        for (int v : q.adj[u]) conf[v]++;
    }
    double best_val=cur_val; int best_sz=cur_sz; vector<uint8_t> best_in=in_I;
    vector<int> fc, dr, ad; fc.reserve(1024);
    double wmax = 2.0 * (*max_element(wt.begin(),wt.end()));

    for (int step=0;step<n_steps;step++) {
        if (sel.empty()) break;
        double frac=double(step)/double(n_steps);
        double T=0.8*wmax*pow(0.02/0.8, frac);
        int kd=(rng()%4==0)?2:1;
        if (kd>(int)sel.size()) kd=(int)sel.size();
        dr.clear(); double dv=0.0;
        for (int i=0;i<kd;i++) {
            int p=rng()%sel.size(); int u=sel[p]; sel[p]=sel.back(); sel.pop_back();
            in_I[u]=0; dv+=ow[u]; cur_val-=ow[u]; cur_sz-=q.orb_sz[u];
            for (int v : q.adj[u]) conf[v]--;
            dr.push_back(u);
        }
        fc.clear();
        for (int u : dr) {
            for (int v : q.adj[u]) if (!in_I[v]&&conf[v]==0) fc.push_back(v);
            if (!in_I[u]&&conf[u]==0) fc.push_back(u);
        }
        shuffle(fc.begin(),fc.end(),rng);
        if (rng()%2==0) stable_sort(fc.begin(),fc.end(),[&](int a,int b){return ow[a]>ow[b];});
        ad.clear(); double av=0.0;
        for (int v : fc) if (!in_I[v]&&conf[v]==0) {
            in_I[v]=1; sel.push_back(v); ad.push_back(v); av+=ow[v]; cur_val+=ow[v]; cur_sz+=q.orb_sz[v];
            for (int w : q.adj[v]) conf[w]++;
        }
        double delta=av-dv;
        if (cur_val>best_val+1e-9) { best_val=cur_val; best_sz=cur_sz; best_in=in_I; }
        if (delta<-1e-9 && uniform_real_distribution<double>(0.0,1.0)(rng)>=exp(delta/T)) {
            for (int v : ad) {
                in_I[v]=0; cur_val-=ow[v]; cur_sz-=q.orb_sz[v];
                for (int w : q.adj[v]) conf[w]--;
            }
            sel.resize(sel.size()-ad.size());
            for (int u : dr) {
                in_I[u]=1; sel.push_back(u); cur_val+=ow[u]; cur_sz+=q.orb_sz[u];
                for (int v : q.adj[u]) conf[v]++;
            }
        }
    }
    FullRes res; res.best_sz=best_sz; res.best_val=best_val;
    for (int i=0;i<n;i++) if (best_in[i]) {
        for (int pt : q.orb_pts[i]) {
            res.best_verts.push_back(pt);
            res.best_m[pt%7]++;
        }
    }
    return res;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss<<"[";
    for (size_t i=0;i<v.size();i++) { if(i) oss<<","; oss<<v[i]; }
    oss<<"]"; return oss.str();
}

int main(int argc, char** argv) {
    init_full_adj();
    string orb_path = "../../chunk10/beta_f1c_last3_c5/k33_aut_orbits.json";
    string out_json = "k5_cb7_perturb_z2_results.json";
    if (argc>1) orb_path = argv[1];
    if (argc>2) out_json = argv[2];
    auto t0 = chrono::steady_clock::now();
    auto orbits = load_orbits(orb_path);
    int n_threads = 8;

    // PART 1: Perturb 231 = K_33 x {(d,w): d=w}!
    cout << "=== PART 1: PERTURBING 231 = K_33 x 7 ON FULL C_7^4 ⊠ Cbar_7 ===" << endl;
    array<double,7> w_unif{1,1,1,1,1,1,1};
    array<double,7> w_20_68{0.4034,0.5323,0.3875,0.5323,0.4034,0.5000,0.5000};
    array<double,7> w_35_34{0.6262,0.3396,0.6309,0.3396,0.6262,0.3482,0.3482};

    FullRes p231_best; p231_best.best_sz = 0; p231_best.best_val = -1.0;
    mutex mtx1;
    vector<thread> th1;
    int p_trials = 64;
    for (int tid=0;tid<n_threads;tid++) {
        th1.emplace_back([&, tid]() {
            for (int r=tid; r<p_trials; r+=n_threads) {
                uint64_t seed = 0x231001ULL + uint64_t(r)*99991ULL;
                mt19937_64 rg(seed);
                int oi = (r * 17) % (int)orbits.size();
                auto base = lift_k33_231(orbits[oi], int(rg()%7));
                // Keep 100% on r<16, 90% on r<32, 75% on r<48, 60% on r<64
                vector<int> init;
                int keep_pct = (r < 16) ? 100 : (r < 32 ? 90 : (r < 48 ? 75 : 60));
                for (int v : base) if (int(rg()%100) < keep_pct) init.push_back(v);
                auto res = full_ls_perturb(w_unif, init, 180000, seed);
                if (res.best_sz > p231_best.best_sz) {
                    lock_guard<mutex> lk(mtx1);
                    if (res.best_sz > p231_best.best_sz) p231_best = std::move(res);
                }
            }
        });
    }
    for (auto& th : th1) th.join();
    cout << "  BEST 231-PERTURB |I| = " << p231_best.best_sz
         << " m=[" << p231_best.best_m[0]<<","<<p231_best.best_m[1]<<","<<p231_best.best_m[2]
         << ","<<p231_best.best_m[3]<<","<<p231_best.best_m[4]<<","<<p231_best.best_m[5]<<","<<p231_best.best_m[6]<<"]" << endl;

    // PART 2: 6 CANONICAL Z_2 QUOTIENTS OF C_7^4 ⊠ Cbar_7!
    cout << "\n=== PART 2: 6 CANONICAL Z_2 QUOTIENTS OF C_7^4 ⊠ Cbar_7 ===" << endl;
    struct QSpec { string name; array<int,4> sg; bool sw; };
    vector<QSpec> specs = {
        {"cb7_111m1",      {1,1,1,-1},  false},
        {"cb7_11m1m1",     {1,1,-1,-1}, false},
        {"cb7_1m1m1m1",    {1,-1,-1,-1},false},
        {"cb7_m1m1m1m1",   {-1,-1,-1,-1},false},
        {"cb7_1111_sw",    {1,1,1,1},   true},
        {"cb7_11m1m1_sw",  {1,1,-1,-1}, true},
    };
    vector<pair<string, array<double,7>>> wsets = {
        {"unif",  w_unif},
        {"y2068", w_20_68},
        {"y3534", w_35_34},
    };
    struct QResRec {
        string qname, wname;
        int n_orb;
        int best_sz;
        double best_val;
        array<int,7> best_m;
        vector<int> witness;
    };
    vector<QResRec> qrecs;

    for (const auto& sp : specs) {
        auto q = build_z2_cb7(sp.name, sp.sg, sp.sw);
        cout << "  Quotient " << setw(15) << sp.name << " n_orb=" << q.n_orb << endl;
        for (const auto& [wn, wt] : wsets) {
            int trials = 24;
            int steps = 150000;
            mutex mtx;
            FullRes gb; gb.best_val = -1.0; gb.best_sz = 0;
            vector<thread> qths;
            for (int tid=0;tid<n_threads;tid++) {
                qths.emplace_back([&, tid]() {
                    for (int r=tid;r<trials;r+=n_threads) {
                        uint64_t seed = 0x22CB701ULL + uint64_t(r)*99991ULL + uint64_t(sp.name[4])*131ULL + uint64_t(wn[1])*17ULL;
                        auto res = z2_ls(q, wt, steps, seed);
                        if (res.best_val > gb.best_val + 1e-9 || (fabs(res.best_val-gb.best_val)<=1e-9 && res.best_sz>gb.best_sz)) {
                            lock_guard<mutex> lk(mtx);
                            if (res.best_val > gb.best_val + 1e-9 || (fabs(res.best_val-gb.best_val)<=1e-9 && res.best_sz>gb.best_sz))
                                gb = std::move(res);
                        }
                    }
                });
            }
            for (auto& th : qths) th.join();
            qrecs.push_back({sp.name, wn, q.n_orb, gb.best_sz, gb.best_val, gb.best_m, gb.best_verts});
            cout << "    [" << setw(5) << wn << "] |I|=" << setw(3) << gb.best_sz
                 << " val=" << fixed << setprecision(3) << gb.best_val
                 << " m=[" << gb.best_m[0]<<","<<gb.best_m[1]<<","<<gb.best_m[2]
                 << ","<<gb.best_m[3]<<","<<gb.best_m[4]<<","<<gb.best_m[5]<<","<<gb.best_m[6]<<"]" << endl;
        }
    }

    auto t1 = chrono::steady_clock::now();
    double elapsed = chrono::duration<double>(t1 - t0).count();

    ofstream jf(out_json);
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(3) << elapsed << ",\n";
    jf << "  \"perturb_231_best\": {\"size\": " << p231_best.best_sz
       << ", \"m\": [" << p231_best.best_m[0]<<","<<p231_best.best_m[1]<<","<<p231_best.best_m[2]
       << ","<<p231_best.best_m[3]<<","<<p231_best.best_m[4]<<","<<p231_best.best_m[5]<<","<<p231_best.best_m[6]<<"]"
       << ", \"witness\": " << vec_to_json(p231_best.best_verts) << "},\n";
    jf << "  \"z2_quotients\": [\n";
    for (size_t i=0;i<qrecs.size();i++) {
        const auto& r = qrecs[i];
        jf << "    {\"quotient\": \""<<r.qname<<"\", \"weight\": \""<<r.wname<<"\""
           << ", \"n_orb\": "<<r.n_orb
           << ", \"best_size\": "<<r.best_sz
           << ", \"best_val\": "<<fixed<<setprecision(6)<<r.best_val
           << ", \"best_m\": ["<<r.best_m[0]<<","<<r.best_m[1]<<","<<r.best_m[2]
           << ","<<r.best_m[3]<<","<<r.best_m[4]<<","<<r.best_m[5]<<","<<r.best_m[6]<<"]"
           << ", \"witness\": "<<vec_to_json(r.witness)<<"}"
           << (i+1<qrecs.size()?",":"") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    cout << "Saved " << out_json << " in " << elapsed << " s" << endl;
    return 0;
}
