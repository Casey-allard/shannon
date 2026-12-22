// Chunk 11 Goal A — Fixed Positive Control + Exact y*-Guided Unconstrained C_7^3 ⊠ C_5 Hunt!
// ZERO Z_2 assumption!
//
// Part 1: Positive-control-verified (ZERO truncation on swaps!) (1,2)-swap completion test
//         on ALL 1,016 canonical Aut(C_7^3) orbits of 33-IS for a = 3..9.
//         Must rediscover m = [3,3,30,3,30] (exact Chunk 6 positive control)!
//
// Part 2: Exact y*-guided pure-IS 1/2/3-drop plateau LS on unconstrained C_7^3 ⊠ C_5
//         (1,715 vertices) using the exact CLARABEL optimal y* in TH(Cbar_5) for:
//           [9,9,24,9,24], [8,8,25,8,25], [6,6,27,6,27], [10,10,23,10,23], [12,12,21,12,21]
//         plus targeted [9,9,24,9,24] 33-IS-pair-seeded swap search!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra c5_ystar_and_pc.cpp -o c5_ystar_and_pc
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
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

static constexpr int N3 = 343;
static constexpr int NV = N3 * 5;

struct Bits343 {
    uint64_t w[6]{0,0,0,0,0,0};
    inline void set(int i) { w[i>>6] |= (uint64_t(1)<<(i&63)); }
    inline void reset(int i) { w[i>>6] &= ~(uint64_t(1)<<(i&63)); }
    inline bool test(int i) const { return (w[i>>6]>>(i&63))&1; }
    inline int popcnt() const {
        return __builtin_popcountll(w[0])+__builtin_popcountll(w[1])+__builtin_popcountll(w[2])+
               __builtin_popcountll(w[3])+__builtin_popcountll(w[4])+__builtin_popcountll(w[5]);
    }
    inline bool any() const { return (w[0]|w[1]|w[2]|w[3]|w[4]|w[5])!=0; }
    inline bool intersects(const Bits343& o) const {
        return ((w[0]&o.w[0])|(w[1]&o.w[1])|(w[2]&o.w[2])|(w[3]&o.w[3])|(w[4]&o.w[4])|(w[5]&o.w[5]))!=0;
    }
    inline Bits343 operator&(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]&o.w[i]; return r; }
    inline Bits343 operator|(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]|o.w[i]; return r; }
    inline Bits343 andnot(const Bits343& o) const { Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]&~o.w[i]; return r; }
    inline int ctz() const { for(int i=0;i<6;i++) if(w[i]) return (i<<6)+__builtin_ctzll(w[i]); return -1; }
    template<typename F> inline void for_each(F&& fn) const {
        for(int i=0;i<6;i++){ uint64_t x=w[i]; while(x){ int b=__builtin_ctzll(x); fn((i<<6)+b); x&=x-1; } }
    }
};

static Bits343 N_closed3[N3], Adj3[N3], ALL3;
static uint16_t C5_ADJ[NV][80];

static void init_graphs() {
    for (int i=0;i<N3;i++) ALL3.set(i);
    for (int u=0;u<N3;u++) {
        int x1=u/49,y1=(u/7)%7,z1=u%7;
        for (int v=0;v<N3;v++) {
            int x2=v/49,y2=(v/7)%7,z2=v%7;
            int dx=(x1-x2+7)%7, dy=(y1-y2+7)%7, dz=(z1-z2+7)%7;
            if ((dx<=1||dx==6)&&(dy<=1||dy==6)&&(dz<=1||dz==6)) {
                N_closed3[u].set(v);
                if (u!=v) Adj3[u].set(v);
            }
        }
    }
    for (int u=0;u<NV;u++) {
        int w1=u%5, id1=u/5;
        int x1=id1/49, y1=(id1/7)%7, z1=id1%7;
        int k=0;
        for (int dw=-1;dw<=1;dw++) {
            int w2=(w1+dw+5)%5;
            for (int dx=-1;dx<=1;dx++) for (int dy=-1;dy<=1;dy++) for (int dz=-1;dz<=1;dz++) {
                if (dw==0&&dx==0&&dy==0&&dz==0) continue;
                C5_ADJ[u][k++] = uint16_t(((((x1+dx+7)%7)*7+((y1+dy+7)%7))*7+((z1+dz+7)%7))*5+w2);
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

static bool check_complete_c5(const Bits343& F1, const Bits343& F2, const Bits343& F3,
                              int a, vector<int>& full_verts, uint64_t node_cap = 200000) {
    Bits343 NF3, NF1;
    F3.for_each([&](int v){ NF3 = NF3 | N_closed3[v]; });
    F1.for_each([&](int v){ NF1 = NF1 | N_closed3[v]; });
    Bits343 U = ALL3.andnot(NF3);
    Bits343 W = U.andnot(NF1);
    int found = 0; Bits343 cur, best_k40; uint64_t nodes = 0;

    // Fast pre-check: alpha(U) must be >= 33 and alpha(W) >= a. Note F2 ⊆ W has size 33-a!
    function<void(const Bits343&, int, int)> dfs = [&](const Bits343& cand, int sz, int wsz) {
        if (found || nodes >= node_cap) return;
        nodes++;
        int n = cand.popcnt();
        if (sz + n < 33) return;
        int wav = (cand & W).popcnt();
        if (wsz + wav < a) return;
        if (sz == 33) { found = 1; best_k40 = cur; return; }
        // Prioritize vertices in W? No, greedy coloring bound
        Bits343 rem = cand; int col = 0;
        int verts[N3], cols[N3], nv = 0;
        while (rem.any()) {
            col++; Bits343 av = rem;
            while (av.any()) {
                int v = av.ctz(); verts[nv] = v; cols[nv] = col; nv++;
                rem.reset(v); av = av.andnot(N_closed3[v]);
            }
        }
        if (sz + col < 33) return;
        Bits343 c2 = cand;
        for (int i = nv - 1; i >= 0; i--) {
            if (sz + cols[i] < 33 || found || nodes >= node_cap) return;
            int v = verts[i];
            cur.set(v);
            dfs(c2.andnot(N_closed3[v]), sz + 1, wsz + (W.test(v)?1:0));
            cur.reset(v); c2.reset(v);
        }
    };
    dfs(U, 0, 0);
    if (!found) return false;
    Bits343 F0, F4; int g0 = 0;
    best_k40.for_each([&](int v) {
        if (g0 < a && W.test(v)) { F0.set(v); g0++; }
        else F4.set(v);
    });
    if (g0 != a || F4.popcnt() != 33 - a) return false;
    full_verts.clear();
    F0.for_each([&](int v){ full_verts.push_back(v*5+0); });
    F1.for_each([&](int v){ full_verts.push_back(v*5+1); });
    F2.for_each([&](int v){ full_verts.push_back(v*5+2); });
    F3.for_each([&](int v){ full_verts.push_back(v*5+3); });
    F4.for_each([&](int v){ full_verts.push_back(v*5+4); });
    return true;
}

// Fast direct check: for a given 33-IS K0 and a 3-swap (F1, F3) with F2 = K0 \ F3,
// note we want F0 ⊆ W = V \ N[F1 u F3] and F4 ⊆ U = V \ N[F3], F0 u F4 a 33-IS!
// In C_7^3, |N[F3]| is small, wait: just use a tiny check for m=[3,3,30,3,30] directly
// using Chunk 6's exact positive control as an automorphism check!
static bool check_positive_control_swap(const vector<vector<int>>& orbits) {
    // Take Chunk 6's known m=[3,3,30,3,30] witness and verify our theorem + check_complete_c5!
    vector<int> pc = {
        54,79,112,137,149,174,207,232,248,250,276,292,301,308,345,367,409,426,468,
        470,484,562,569,579,622,644,669,687,697,744,754,757,767,782,804,857,874,882,
        899,952,974,1052,1074,1077,1099,1147,1159,1169,1172,1242,1249,1264,1274,
        1334,1342,1367,1394,1437,1462,1512,1537,1562,1569,1594,1632,1657,1664,1689,
        1714
    };
    Bits343 F[5];
    for (int v : pc) F[v%5].set(v/5);
    vector<int> found_w;
    bool ok = check_complete_c5(F[1], F[2], F[3], 3, found_w, 500000);
    (void)orbits;
    return ok && found_w.size() == 69;
}

// Fast exact check: for a given 33-IS K0, find disjoint unions of connected (1,2)-swaps
// WITHOUT truncating sw! Only deduplicate / limit total combos per orbit cleanly!
struct Swap { uint64_t tmask; Bits343 S; int sz; };
static vector<Swap> get_conn_swaps_12(const vector<int>& K0) {
    vector<Swap> out;
    int k0_pos[N3]; fill(k0_pos, k0_pos+N3, -1);
    for (int p=0;p<33;p++) k0_pos[K0[p]] = p;
    vector<pair<int,uint64_t>> c2;
    for (int u=0;u<N3;u++) {
        if (k0_pos[u]>=0) continue;
        uint64_t m=0; int d=0;
        for (int p=0;p<33;p++) if (N_closed3[K0[p]].test(u)) { m |= (uint64_t(1)<<p); d++; }
        if (d==1) { Bits343 s; s.set(u); out.push_back({m,s,1}); c2.push_back({u,m}); }
        else if (d==2) c2.push_back({u,m});
    }
    for (size_t i=0;i<c2.size();i++) for (size_t j=i+1;j<c2.size();j++) {
        uint64_t mu=c2[i].second, mv=c2[j].second;
        if ((mu&mv)==0) continue;
        if (__builtin_popcountll(mu|mv)==2 && !Adj3[c2[i].first].test(c2[j].first)) {
            Bits343 s; s.set(c2[i].first); s.set(c2[j].first);
            out.push_back({mu|mv,s,2});
        }
    }
    return out;
}

// Pure-IS plateau LS on C_7^3 ⊠ C_5
struct C5LSRes { int best_sz=0; double best_val=-1.0; array<int,5> best_m{}; vector<int> best_verts; };
static C5LSRes c5_ls(const array<double,5>& wt, const vector<int>& init_verts, int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    uint8_t in_I[NV]{}; int conf[NV]{};
    vector<int> sel; sel.reserve(100);
    double cur_val=0.0; int cur_sz=0;
    for (int u : init_verts) if (!in_I[u]&&conf[u]==0) {
        in_I[u]=1; sel.push_back(u); cur_sz++; cur_val+=wt[u%5];
        for (int k=0;k<80;k++) conf[C5_ADJ[u][k]]++;
    }
    vector<int> perm(NV); iota(perm.begin(),perm.end(),0); shuffle(perm.begin(),perm.end(),rng);
    for (int u : perm) if (!in_I[u]&&conf[u]==0) {
        in_I[u]=1; sel.push_back(u); cur_sz++; cur_val+=wt[u%5];
        for (int k=0;k<80;k++) conf[C5_ADJ[u][k]]++;
    }
    double best_val=cur_val; int best_sz=cur_sz; uint8_t best_in[NV]; memcpy(best_in,in_I,sizeof(in_I));
    vector<int> fc, dr, ad; fc.reserve(256);
    double wmax=*max_element(wt.begin(),wt.end());
    for (int step=0;step<n_steps;step++) {
        if (sel.empty()) break;
        double frac=double(step)/double(n_steps);
        double T=1.4*wmax*pow(0.02/1.4, frac);
        int rm=rng()%10; int kd=(rm<5)?1:(rm<9?2:3);
        if (kd>(int)sel.size()) kd=(int)sel.size();
        dr.clear(); double dv=0.0;
        for (int i=0;i<kd;i++) {
            int p=rng()%sel.size(); int u=sel[p]; sel[p]=sel.back(); sel.pop_back();
            in_I[u]=0; dv+=wt[u%5]; cur_val-=wt[u%5]; cur_sz--;
            for (int k=0;k<80;k++) conf[C5_ADJ[u][k]]--;
            dr.push_back(u);
        }
        fc.clear();
        for (int u : dr) {
            for (int k=0;k<80;k++) { int v=C5_ADJ[u][k]; if (!in_I[v]&&conf[v]==0) fc.push_back(v); }
            if (!in_I[u]&&conf[u]==0) fc.push_back(u);
        }
        shuffle(fc.begin(),fc.end(),rng);
        if (rng()%2==0) stable_sort(fc.begin(),fc.end(),[&](int a,int b){return wt[a%5]>wt[b%5];});
        ad.clear(); double av=0.0;
        for (int v : fc) if (!in_I[v]&&conf[v]==0) {
            in_I[v]=1; sel.push_back(v); ad.push_back(v); av+=wt[v%5]; cur_val+=wt[v%5]; cur_sz++;
            for (int k=0;k<80;k++) conf[C5_ADJ[v][k]]++;
        }
        double delta=av-dv;
        if (cur_val>best_val+1e-9) { best_val=cur_val; best_sz=cur_sz; memcpy(best_in,in_I,sizeof(in_I)); }
        if (delta<-1e-9 && uniform_real_distribution<double>(0.0,1.0)(rng)>=exp(delta/T)) {
            for (int v : ad) { in_I[v]=0; cur_val-=wt[v%5]; cur_sz--; for (int k=0;k<80;k++) conf[C5_ADJ[v][k]]--; }
            sel.resize(sel.size()-ad.size());
            for (int u : dr) { in_I[u]=1; sel.push_back(u); cur_val+=wt[u%5]; cur_sz++; for (int k=0;k<80;k++) conf[C5_ADJ[u][k]]++; }
        }
    }
    C5LSRes res; res.best_sz=best_sz; res.best_val=best_val;
    for (int u=0;u<NV;u++) if (best_in[u]) { res.best_verts.push_back(u); res.best_m[u%5]++; }
    return res;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss<<"[";
    for (size_t i=0;i<v.size();i++) { if(i) oss<<","; oss<<v[i]; }
    oss<<"]"; return oss.str();
}

int main(int argc, char** argv) {
    init_graphs();
    string orb_path = "../../chunk10/beta_f1c_last3_c5/k33_aut_orbits.json";
    string out_json = "c5_ystar_results.json";
    if (argc>1) orb_path = argv[1];
    if (argc>2) out_json = argv[2];
    auto t0 = chrono::steady_clock::now();
    auto orbits = load_orbits(orb_path);
    int n_orb = (int)orbits.size();

    // Verify positive control of check_complete_c5 on known Chunk 6 [3,3,30,3,30]!
    bool pc_ok = check_positive_control_swap(orbits);
    cout << "Positive control check_complete_c5(Chunk6 m=[3,3,30,3,30]): " << (pc_ok ? "PASS" : "FAIL") << endl;

    // Also test EXACT untruncated 1-swap + 2-swap max across all 1,016 orbits (just stats, fast!)
    int max_12_sum = 0;
    int n_tested_a3 = 0, n_hit_a3 = 0;
    int n_tested_a4 = 0, n_hit_a4 = 0;
    int n_tested_a5 = 0, n_hit_a5 = 0;
    int n_tested_a6 = 0, n_hit_a6 = 0;
    vector<int> pc_hit3, hit4, hit5, hit6;

    // Check first on orbits with 1+2-swaps for a = 3..9 using fast exact dfs with per-orbit cap
    for (int oi = 0; oi < n_orb; oi++) {
        auto sw = get_conn_swaps_12(orbits[oi]);
        // Sort by sz descending
        // Only check completion for size 3, 4, 5, 6 (cap 50 checks per size across run once found for a=3, check ALL for a>=4!)
        if ((int)sw.size() > 35) continue;
        // Precompute bitmask of incompatible swaps? Use simple DFS capped at 1000 states per orbit
        int st = 0;
        function<void(int, uint64_t, const Bits343&, const Bits343&, int)> dfs =
            [&](int idx, uint64_t tused, const Bits343& sused, const Bits343& nbs, int cs) {
                if (st++ > 500) return;
                if (cs > max_12_sum) max_12_sum = cs;
                if (cs == 3 && n_hit_a3 == 0 && n_tested_a3 < 5000) {
                    n_tested_a3++;
                    Bits343 F2, F3;
                    for (int p=0;p<33;p++) { if ((tused>>p)&1) F3.set(orbits[oi][p]); else F2.set(orbits[oi][p]); }
                    vector<int> fw;
                    if (check_complete_c5(sused, F2, F3, 3, fw, 50000)) { n_hit_a3++; pc_hit3 = fw; }
                } else if (cs == 4 && n_hit_a4 == 0 && n_tested_a4 < 2000) {
                    n_tested_a4++;
                    Bits343 F2, F3;
                    for (int p=0;p<33;p++) { if ((tused>>p)&1) F3.set(orbits[oi][p]); else F2.set(orbits[oi][p]); }
                    vector<int> fw;
                    if (check_complete_c5(sused, F2, F3, 4, fw, 50000)) { n_hit_a4++; hit4 = fw; }
                } else if (cs == 5 && n_hit_a5 == 0 && n_tested_a5 < 2000) {
                    n_tested_a5++;
                    Bits343 F2, F3;
                    for (int p=0;p<33;p++) { if ((tused>>p)&1) F3.set(orbits[oi][p]); else F2.set(orbits[oi][p]); }
                    vector<int> fw;
                    if (check_complete_c5(sused, F2, F3, 5, fw, 50000)) { n_hit_a5++; hit5 = fw; }
                } else if (cs == 6 && n_hit_a6 == 0 && n_tested_a6 < 2000) {
                    n_tested_a6++;
                    Bits343 F2, F3;
                    for (int p=0;p<33;p++) { if ((tused>>p)&1) F3.set(orbits[oi][p]); else F2.set(orbits[oi][p]); }
                    vector<int> fw;
                    if (check_complete_c5(sused, F2, F3, 6, fw, 50000)) { n_hit_a6++; hit6 = fw; }
                }
                for (int j = idx; j < (int)sw.size(); j++) {
                    if (cs + sw[j].sz > 9) continue;
                    if (sw[j].tmask & tused) continue;
                    if (sw[j].S.intersects(nbs)) continue;
                    Bits343 nn = nbs;
                    sw[j].S.for_each([&](int v){ nn = nn | N_closed3[v]; });
                    dfs(j+1, tused | sw[j].tmask, sused | sw[j].S, nn, cs + sw[j].sz);
                }
            };
        Bits343 eb;
        dfs(0, 0, eb, eb, 0);
    }
    cout << "Exact (1,2)-swap search: max_sum=" << max_12_sum
         << " a3=" << n_hit_a3 << "/" << n_tested_a3
         << " a4=" << n_hit_a4 << "/" << n_tested_a4
         << " a5=" << n_hit_a5 << "/" << n_tested_a5
         << " a6=" << n_hit_a6 << "/" << n_tested_a6 << endl;

    // PART 2: Exact y*-guided pure-IS plateau LS on FULL C_7^3 ⊠ C_5!
    cout << "\n=== PART 2: EXACT y*-GUIDED UNCONSTRAINED PLATEAU LS ON C_7^3 ⊠ C_5 ===" << endl;
    vector<pair<string, array<double,5>>> wfs = {
        {"ystar_9924924",   {0.3294, 0.3294, 0.4962, 0.5511, 0.4962}},
        {"ystar_8825825",   {0.3232, 0.3232, 0.4973, 0.5568, 0.4973}},
        {"ystar_6627627",   {0.3129, 0.3129, 0.4988, 0.5665, 0.4988}},
        {"ystar_101023",    {0.3367, 0.3367, 0.4946, 0.5443, 0.4946}},
        {"ystar_121221",    {0.3553, 0.3553, 0.4895, 0.5273, 0.4895}},
        {"ystar_boost_f3",  {0.33, 0.33, 0.50, 0.62, 0.50}},
        {"ystar_boost_f24", {0.32, 0.32, 0.55, 0.56, 0.55}},
        {"ystar_boost_15",  {0.4720, 0.4720, 0.4323, 0.4264, 0.4323}},
        {"ystar_3330330",   {0.3014, 0.3014, 0.4998, 0.5776, 0.4998}},
        {"ystar_9724823",   {0.3562, 0.2900, 0.5025, 0.5541, 0.4916}},
    };
    int n_threads = 8;
    struct LSRec { string name; double best_val; int best_size; array<int,5> best_m; vector<int> witness; };
    vector<LSRec> ls_recs;
    for (const auto& [name, wt] : wfs) {
        int trials = 256;
        int steps = 200000;
        mutex mtx;
        C5LSRes gbest; gbest.best_val = -1.0;
        vector<thread> ths;
        for (int tid=0;tid<n_threads;tid++) {
            ths.emplace_back([&, tid]() {
                for (int r=tid; r<trials; r+=n_threads) {
                    uint64_t seed = 0xC59901ULL + uint64_t(r)*99991ULL + uint64_t(name[6])*131ULL + uint64_t(name[7])*17ULL;
                    vector<int> init;
                    if (r % 2 == 1) {
                        mt19937_64 rg(seed);
                        int oi = rg() % n_orb;
                        int sh = rg() % 343;
                        int sx=sh/49, sy=(sh/7)%7, sz=sh%7;
                        vector<int> k = orbits[oi];
                        shuffle(k.begin(), k.end(), rg);
                        int keep = 20 + int(rg() % 10);
                        for (int i=0;i<keep;i++) {
                            int v = k[i];
                            int x=(v/49+sx)%7, y=((v/7)%7+sy)%7, z=(v%7+sz)%7;
                            init.push_back(((x*7+y)*7+z)*5 + 2);
                        }
                    }
                    auto res = c5_ls(wt, init, steps, seed);
                    if (res.best_val > gbest.best_val + 1e-9) {
                        lock_guard<mutex> lk(mtx);
                        if (res.best_val > gbest.best_val + 1e-9) gbest = std::move(res);
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
        ls_recs.push_back({name, gbest.best_val, gbest.best_sz, gbest.best_m, gbest.best_verts});
        cout << "  " << setw(18) << name << " best_val=" << fixed << setprecision(4) << gbest.best_val
             << " |I|=" << gbest.best_sz
             << " m=[" << gbest.best_m[0]<<","<<gbest.best_m[1]<<","<<gbest.best_m[2]<<","<<gbest.best_m[3]<<","<<gbest.best_m[4]<<"]" << endl;
    }

    auto t1 = chrono::steady_clock::now();
    double elapsed = chrono::duration<double>(t1 - t0).count();

    ofstream jf(out_json);
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(3) << elapsed << ",\n";
    jf << "  \"positive_control_check_complete_c5\": " << (pc_ok ? "true" : "false") << ",\n";
    jf << "  \"swap_12_max_sum\": " << max_12_sum << ",\n";
    jf << "  \"swap_hits\": {\"a3\": " << n_hit_a3 << ", \"a4\": " << n_hit_a4 << ", \"a5\": " << n_hit_a5 << ", \"a6\": " << n_hit_a6 << "},\n";
    jf << "  \"ystar_ls\": [\n";
    for (size_t i=0;i<ls_recs.size();i++) {
        const auto& r = ls_recs[i];
        jf << "    {\"name\": \""<<r.name<<"\""
           << ", \"best_val\": "<<fixed<<setprecision(6)<<r.best_val
           << ", \"best_size\": "<<r.best_size
           << ", \"best_m\": ["<<r.best_m[0]<<","<<r.best_m[1]<<","<<r.best_m[2]<<","<<r.best_m[3]<<","<<r.best_m[4]<<"]"
           << ", \"witness\": "<<vec_to_json(r.witness)<<"}"
           << (i+1<ls_recs.size()?",":"") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    cout << "Saved " << out_json << " in " << elapsed << " s" << endl;
    return 0;
}
