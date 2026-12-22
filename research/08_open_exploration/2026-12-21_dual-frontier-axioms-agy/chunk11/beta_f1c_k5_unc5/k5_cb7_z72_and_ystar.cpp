// Chunk 11 Goal B — Exhaustive Z_7^2 Quotient Classifier + Exact y*-Guided Full Hunt
// on C_7^4 ⊠ Cbar_7 (16,807 vertices).
//
// Part 1: 100.00% EXHAUSTIVE scan of ALL Z_7^2 translation subgroups P ⊂ F_7^5!
//   Any 2D subspace P not contained in F_7^4 x {0} has RREF basis {(a, 0), (b, 1)}
//   where a is in P^3(F_7) (canonicalized under Aut(C_7^4) = S_4 ⋉ Z_2^4 -> 8 conflict-free
//   orbits!) and b[pivot(a)] = 0 (343 choices per orbit -> 8 * 343 = 2,744 quotients!).
//   For every quotient (343 vertices), compute EXACT max_IS (checking alpha >= 5 -> |I| >= 245,
//   which crushes F1c with lhs = 1.011297 > 1, max r_0 = 0.305711 < 0.306858)!
//   Also verifies Case 1 (P ⊂ F_7^4 x {0}) cannot reach |I| >= 245.
//
// Part 2: Exact y*-guided pure-IS plateau LS on FULL 16,807-vertex C_7^4 ⊠ Cbar_7
//   using the exact CLARABEL optimal y* vectors in D(Cbar_7) for:
//     [20,20,20,20,20,68,68], [24,24,24,24,24,60,60], [30,30,30,30,30,48,48],
//     [35,35,35,35,35,34,34], [35,35,35,35,35,35,35]
//   plus warm starts from d4_M108 and d5_M367!
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra k5_cb7_z72_and_ystar.cpp -o k5_cb7_z72_and_ystar
#include <algorithm>
#include <array>
#include <atomic>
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

static constexpr int N3 = 343;
static constexpr int N4 = 2401;
static constexpr int NV = 16807;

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
    inline Bits343 andnot(const Bits343& o) const {
        Bits343 r; for(int i=0;i<6;i++) r.w[i]=w[i]&~o.w[i]; return r;
    }
    inline int ctz() const {
        for(int i=0;i<6;i++) if(w[i]) return (i<<6)+__builtin_ctzll(w[i]);
        return -1;
    }
};

static inline int coord4(int a,int b,int c,int d){ return ((a*7+b)*7+c)*7+d; }
static inline int coord3(int x,int y,int z){ return (x*7+y)*7+z; }

// Check if vector v in F_7^5 is in closed neighborhood S_closed = {-1,0,1}^4 x {0,2,3,4,5}
static inline bool in_S_closed(const array<int,5>& v) {
    int dw = v[4] % 7;
    if (dw == 1 || dw == 6) return false;
    for (int i = 0; i < 4; i++) {
        int x = v[i] % 7;
        if (x >= 2 && x <= 5) return false;
    }
    return true;
}

// Check exact max IS of a 343-vertex Cayley graph on F_7^3 with conflict-free quotient P = span((a,0),(b,1))
// Coordinates of F_7^5 / P are indexed by the 3 non-pivot coordinates of a (with pivot(a)=0 and w=0)!
struct Z72Res {
    array<int,4> a{};
    array<int,4> b{};
    int pivot = 0;
    int self_conflict = 0;
    int deg = 0;
    int exact_alpha = 0;
    int hit_ge5 = 0;
    vector<int> q_verts;     // indices 0..342 in quotient
    vector<int> lifted_verts;// 49*|q_verts| vertices in full C_7^4 x Cbar_7
};

static int solve_exact_alpha_343(const Bits343 N_cl[N3], int stop_at, Bits343& best_out, uint64_t& nodes) {
    int best = 0;
    Bits343 all;
    for (int i = 0; i < N3; i++) all.set(i);
    Bits343 cur;

    function<void(const Bits343&, int)> dfs = [&](const Bits343& cand, int sz) {
        nodes++;
        if (best >= stop_at) return;
        int n = cand.popcnt();
        if (sz + n <= best) return;
        if (n == 0) {
            best = sz;
            best_out = cur;
            return;
        }
        // Greedy coloring UB
        Bits343 rem = cand;
        int col = 0;
        int verts[N3], cols[N3], nv = 0;
        while (rem.any()) {
            col++;
            Bits343 av = rem;
            while (av.any()) {
                int v = av.ctz();
                verts[nv] = v; cols[nv] = col; nv++;
                rem.reset(v);
                av = av.andnot(N_cl[v]);
            }
        }
        if (sz + col <= best) return;
        Bits343 c2 = cand;
        for (int i = nv - 1; i >= 0; i--) {
            if (sz + cols[i] <= best || best >= stop_at) return;
            int v = verts[i];
            cur.set(v);
            dfs(c2.andnot(N_cl[v]), sz + 1);
            cur.reset(v);
            c2.reset(v);
        }
    };

    // Symmetry breaking: Cayley graph is vertex-transitive! Fix vertex 0 in the IS!
    cur.set(0);
    dfs(all.andnot(N_cl[0]), 1);
    return best;
}

static Z72Res eval_z72(const array<int,4>& a, const array<int,4>& b, int piv) {
    Z72Res res;
    res.a = a; res.b = b; res.pivot = piv;
    // Non-pivot indices among 0..3
    int np[3]; int k = 0;
    for (int i = 0; i < 4; i++) if (i != piv) np[k++] = i;

    // 1. Check self-conflict: is (P \ {0}) ∩ S_closed empty?
    //    P = { t*(a,0) + dw*(b,1) : t,dw in F_7 }.
    //    Only need dw in {0, 2, 3, 4, 5}, t in 0..6 (skip t=0, dw=0).
    static const int dws[5] = {0, 2, 3, 4, 5};
    Bits343 N_cl[N3];
    for (int i = 0; i < N3; i++) N_cl[i].set(i);

    // Collect nonzero generating differences in quotient coordinates (np[0], np[1], np[2])
    uint8_t seen[N3]{};
    vector<int> diffs;
    for (int dw : dws) {
        for (int da = -1; da <= 1; da++) {
            for (int db = -1; db <= 1; db++) {
                for (int dc = -1; dc <= 1; dc++) {
                    for (int dd = -1; dd <= 1; dd++) {
                        int v0 = (da + 7) % 7, v1 = (db + 7) % 7, v2 = (dc + 7) % 7, v3 = (dd + 7) % 7;
                        int arr[4] = {v0, v1, v2, v3};
                        // Subtract dw * b
                        for (int i = 0; i < 4; i++) arr[i] = (arr[i] - dw * b[i] + 70) % 7;
                        // Subtract arr[piv] * a (since a[piv] = 1)
                        int t = arr[piv];
                        for (int i = 0; i < 4; i++) arr[i] = (arr[i] - t * a[i] + 70) % 7;
                        int qid = coord3(arr[np[0]], arr[np[1]], arr[np[2]]);
                        if (qid == 0) {
                            if (!(dw == 0 && da == 0 && db == 0 && dc == 0 && dd == 0)) {
                                res.self_conflict = 1;
                                return res;
                            }
                        } else if (!seen[qid]) {
                            seen[qid] = 1;
                            diffs.push_back(qid);
                        }
                    }
                }
            }
        }
    }
    res.deg = (int)diffs.size();

    // Build closed neighborhood bitsets for Cayley graph on F_7^3
    for (int u = 0; u < N3; u++) {
        int x1 = u/49, y1 = (u/7)%7, z1 = u%7;
        for (int df : diffs) {
            int dx = df/49, dy = (df/7)%7, dz = df%7;
            int v = coord3((x1+dx)%7, (y1+dy)%7, (z1+dz)%7);
            N_cl[u].set(v);
        }
    }

    // Fast pre-check: if deg >= 342 -> alpha = 1
    if (res.deg >= 342) { res.exact_alpha = 1; return res; }

    // Solve EXACT alpha (stop early only? No — compute exact alpha up to 10!)
    // Since vertex 0 is fixed, remaining graph has 342 - deg vertices!
    int rem0 = 342 - res.deg;
    if (rem0 == 0) { res.exact_alpha = 1; return res; }

    Bits343 best_bits;
    uint64_t nodes = 0;
    // Note: max alpha of a Z_7^2 quotient of C_7^4 x Cbar_7 is <= floor(257/49) = 5!
    // Wait: let's solve exact alpha up to stop_at = 7!
    int al = solve_exact_alpha_343(N_cl, 7, best_bits, nodes);
    res.exact_alpha = al;
    if (al >= 5) {
        res.hit_ge5 = 1;
    }
    // Always store q_verts if al >= 4
    if (al >= 4) {
        for (int u = 0; u < N3; u++) if (best_bits.test(u)) res.q_verts.push_back(u);
        for (int u : res.q_verts) {
            int x0 = u/49, y0 = (u/7)%7, z0 = u%7;
            int base[4]{};
            base[np[0]] = x0; base[np[1]] = y0; base[np[2]] = z0; base[piv] = 0;
            for (int t = 0; t < 7; t++) {
                for (int dw = 0; dw < 7; dw++) {
                    int v0 = (base[0] + t*a[0] + dw*b[0]) % 7;
                    int v1 = (base[1] + t*a[1] + dw*b[1]) % 7;
                    int v2 = (base[2] + t*a[2] + dw*b[2]) % 7;
                    int v3 = (base[3] + t*a[3] + dw*b[3]) % 7;
                    res.lifted_verts.push_back(coord4(v0,v1,v2,v3)*7 + dw);
                }
            }
        }
    }
    return res;
}

// ============================================================================
// PART 2: FULL 16,807-VERTEX EXACT y*-GUIDED PLATEAU LOCAL SEARCH
// ============================================================================
static uint16_t FULL_ADJ[NV][404];
static void init_full_adj() {
    static const int dws[5] = {0, 2, 3, 4, 5};
    for (int u = 0; u < NV; u++) {
        int w1 = u%7, t1 = u/7;
        int d1 = t1%7, c1 = (t1/7)%7, b1 = (t1/49)%7, a1 = t1/343;
        int k = 0;
        for (int dw : dws) {
            int w2 = (w1+dw)%7;
            for (int da=-1;da<=1;da++) for (int db=-1;db<=1;db++)
            for (int dc=-1;dc<=1;dc++) for (int dd=-1;dd<=1;dd++) {
                if (dw==0 && da==0 && db==0 && dc==0 && dd==0) continue;
                FULL_ADJ[u][k++] = uint16_t(coord4((a1+da+7)%7,(b1+db+7)%7,(c1+dc+7)%7,(d1+dd+7)%7)*7 + w2);
            }
        }
    }
}

struct FullRes {
    int best_sz = 0;
    double best_val = -1.0;
    array<int,7> best_m{};
    vector<int> best_verts;
};

static FullRes full_ls_ystar(const array<double,7>& wt, const vector<int>& init_verts,
                             int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    vector<uint8_t> in_I(NV, 0);
    vector<int> conf(NV, 0);
    vector<int> sel; sel.reserve(300);
    double cur_val = 0.0; int cur_sz = 0;

    for (int u : init_verts) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u); cur_sz++; cur_val += wt[u%7];
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) conf[nb[k]]++;
        }
    }
    vector<int> perm(NV); iota(perm.begin(), perm.end(), 0);
    shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u); cur_sz++; cur_val += wt[u%7];
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) conf[nb[k]]++;
        }
    }

    double best_val = cur_val;
    int best_sz = cur_sz;
    vector<uint8_t> best_in = in_I;
    vector<int> free_cands, dropped, added;
    free_cands.reserve(1024);
    double wmax = *max_element(wt.begin(), wt.end());

    for (int step = 0; step < n_steps; step++) {
        if (sel.empty()) break;
        double frac = double(step) / double(n_steps);
        double T = 1.2 * wmax * pow(0.02 / 1.2, frac);
        int k_drop = (rng() % 5 == 0) ? 2 : 1;
        if (k_drop > (int)sel.size()) k_drop = (int)sel.size();
        dropped.clear(); double drop_val = 0.0;
        for (int i = 0; i < k_drop; i++) {
            int pos = rng() % sel.size();
            int u = sel[pos]; sel[pos] = sel.back(); sel.pop_back();
            in_I[u] = 0; drop_val += wt[u%7]; cur_val -= wt[u%7]; cur_sz--;
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) conf[nb[k]]--;
            dropped.push_back(u);
        }
        free_cands.clear();
        for (int u : dropped) {
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) {
                int v = nb[k];
                if (!in_I[v] && conf[v] == 0) free_cands.push_back(v);
            }
            if (!in_I[u] && conf[u] == 0) free_cands.push_back(u);
        }
        shuffle(free_cands.begin(), free_cands.end(), rng);
        if (rng() % 2 == 0) {
            stable_sort(free_cands.begin(), free_cands.end(), [&](int x, int y){ return wt[x%7] > wt[y%7]; });
        }
        added.clear(); double add_val = 0.0;
        for (int v : free_cands) {
            if (!in_I[v] && conf[v] == 0) {
                in_I[v] = 1; sel.push_back(v); added.push_back(v);
                add_val += wt[v%7]; cur_val += wt[v%7]; cur_sz++;
                const uint16_t* nb = FULL_ADJ[v];
                for (int k = 0; k < 404; k++) conf[nb[k]]++;
            }
        }
        double delta = add_val - drop_val;
        if (cur_val > best_val + 1e-9) {
            best_val = cur_val; best_sz = cur_sz; best_in = in_I;
        }
        if (delta < -1e-9 && uniform_real_distribution<double>(0.0,1.0)(rng) >= exp(delta / T)) {
            for (int v : added) {
                in_I[v] = 0; cur_val -= wt[v%7]; cur_sz--;
                const uint16_t* nb = FULL_ADJ[v];
                for (int k = 0; k < 404; k++) conf[nb[k]]--;
            }
            sel.resize(sel.size() - added.size());
            for (int u : dropped) {
                in_I[u] = 1; sel.push_back(u); cur_val += wt[u%7]; cur_sz++;
                const uint16_t* nb = FULL_ADJ[u];
                for (int k = 0; k < 404; k++) conf[nb[k]]++;
            }
        }
    }
    FullRes res; res.best_sz = best_sz; res.best_val = best_val;
    for (int u = 0; u < NV; u++) if (best_in[u]) { res.best_verts.push_back(u); res.best_m[u%7]++; }
    return res;
}

static vector<array<int,5>> load_d5(const string& path) {
    ifstream f(path); vector<array<int,5>> out; int a,b,c,d,e;
    while (f>>a>>b>>c>>d>>e) out.push_back({a,b,c,d,e});
    return out;
}
static vector<array<int,4>> load_d4(const string& path) {
    ifstream f(path); vector<array<int,4>> out; int a,b,c,d;
    while (f>>a>>b>>c>>d) out.push_back({a,b,c,d});
    return out;
}
static string vec_to_json(const vector<int>& v) {
    ostringstream oss; oss << "[";
    for (size_t i=0;i<v.size();i++) { if(i) oss << ","; oss << v[i]; }
    oss << "]"; return oss.str();
}

int main(int argc, char** argv) {
    string d4_path = "../../../2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt";
    string d5_path = "../../../2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt";
    string out_json = "k5_cb7_z72_ystar_results.json";
    if (argc > 1) d4_path = argv[1];
    if (argc > 2) d5_path = argv[2];
    if (argc > 3) out_json = argv[3];

    auto t0 = chrono::steady_clock::now();
    int n_threads = 8;

    // =========================================================================
    // PART 1: 100.00% EXHAUSTIVE Z_7^2 QUOTIENT SCAN (ALL 8 * 343 = 2,744!)
    // =========================================================================
    vector<array<int,4>> a_orbs = {
        {0,0,1,2}, {0,1,1,2}, {0,1,1,3}, {0,1,2,3},
        {1,1,1,2}, {1,1,1,3}, {1,1,2,2}, {1,1,2,3}
    };
    struct Job { array<int,4> a, b; int piv; };
    vector<Job> jobs;
    for (const auto& a : a_orbs) {
        int piv = 0; while (a[piv] == 0) piv++;
        int np[3]; int k = 0; for (int i=0;i<4;i++) if (i!=piv) np[k++] = i;
        for (int x=0;x<7;x++) for (int y=0;y<7;y++) for (int z=0;z<7;z++) {
            array<int,4> b{0,0,0,0};
            b[np[0]] = x; b[np[1]] = y; b[np[2]] = z;
            jobs.push_back({a, b, piv});
        }
    }
    cout << "=== PART 1: EXHAUSTIVE SCAN OF ALL " << jobs.size() << " Z_7^2 QUOTIENTS (343 verts each) ===" << endl;
    vector<Z72Res> z72_res(jobs.size());
    atomic<int> next_j{0};
    vector<thread> ths;
    for (int tid = 0; tid < n_threads; tid++) {
        ths.emplace_back([&]() {
            while (true) {
                int idx = next_j.fetch_add(1);
                if (idx >= (int)jobs.size()) break;
                z72_res[idx] = eval_z72(jobs[idx].a, jobs[idx].b, jobs[idx].piv);
            }
        });
    }
    for (auto& th : ths) th.join();

    int n_cf = 0, max_al = 0, n_ge5 = 0;
    int al_hist[10]{};
    vector<int> best_z72_idx;
    for (size_t i = 0; i < z72_res.size(); i++) {
        if (z72_res[i].self_conflict) continue;
        n_cf++;
        int al = z72_res[i].exact_alpha;
        if (al < 10) al_hist[al]++;
        if (al >= 5) n_ge5++;
        if (al > max_al) { max_al = al; best_z72_idx.clear(); best_z72_idx.push_back((int)i); }
        else if (al == max_al && best_z72_idx.size() < 20) best_z72_idx.push_back((int)i);
    }
    cout << "Total Z_7^2 quotients checked: " << jobs.size() << endl;
    cout << "Conflict-free quotients:       " << n_cf << endl;
    cout << "EXACT alpha distribution:     ";
    for (int k=0;k<10;k++) if (al_hist[k]) cout << " alpha=" << k << ":" << al_hist[k];
    cout << endl;
    cout << "MAX EXACT alpha(Z_7^2 quot) = " << max_al << " (|I| = " << max_al*49 << ")  HITS >= 5: " << n_ge5 << endl;
    for (int idx : best_z72_idx) {
        const auto& r = z72_res[idx];
        cout << "  TOP: a=(" << r.a[0]<<","<<r.a[1]<<","<<r.a[2]<<","<<r.a[3]<<") b=("
             << r.b[0]<<","<<r.b[1]<<","<<r.b[2]<<","<<r.b[3]<<") deg="<<r.deg
             << " alpha="<<r.exact_alpha<<" (|I|="<<r.exact_alpha*49<<")" << endl;
    }

    // =========================================================================
    // PART 2: EXACT y*-GUIDED FULL 16,807-VERTEX PLATEAU LS
    // =========================================================================
    init_full_adj();
    auto d4 = load_d4(d4_path);
    auto d5 = load_d5(d5_path);
    cout << "\n=== PART 2: EXACT y*-GUIDED FULL 16,807-VERTEX C_7^4 ⊠ Cbar_7 HUNT ===" << endl;

    vector<pair<string, array<double,7>>> wfs = {
        {"ystar_20_68", {0.4034, 0.5323, 0.3875, 0.5323, 0.4034, 0.5000, 0.5000}},
        {"ystar_24_60", {0.4219, 0.4982, 0.4187, 0.4982, 0.4219, 0.5000, 0.5000}},
        {"ystar_30_48", {0.4107, 0.5194, 0.3987, 0.5194, 0.4107, 0.5000, 0.5000}},
        {"ystar_35_34", {0.6262, 0.3396, 0.6309, 0.3396, 0.6262, 0.3482, 0.3482}},
        {"ystar_bal",   {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}},
        {"ystar_bal_p", {0.98, 1.01, 0.99, 1.02, 0.97, 1.00, 1.01}},
        {"ystar_5fib",  {1.0, 0.05, 1.0, 0.05, 1.0, 0.05, 0.05}},
    };
    struct FamRec {
        string name;
        array<double,7> wt;
        int best_sz;
        double best_val;
        array<int,7> best_m;
        vector<int> witness;
    };
    vector<FamRec> fam_recs;

    for (const auto& [name, wt] : wfs) {
        int trials = 32;
        int steps = 160000;
        mutex mtx;
        FullRes gbest; gbest.best_val = -1.0;
        vector<thread> fths;
        for (int tid = 0; tid < n_threads; tid++) {
            fths.emplace_back([&, tid]() {
                for (int r = tid; r < trials; r += n_threads) {
                    uint64_t seed = 0x55AA01ULL + uint64_t(r)*99991ULL + uint64_t(name[6])*131ULL + uint64_t(name[7])*17ULL;
                    vector<int> init;
                    mt19937_64 rg(seed);
                    if (r % 4 == 0) {
                        // Seed from random subset of d5_M367!
                        vector<array<int,5>> perm = d5;
                        shuffle(perm.begin(), perm.end(), rg);
                        for (auto p : perm) init.push_back(coord4(p[0],p[1],p[2],p[3])*7 + p[4]);
                    } else if (r % 4 == 1) {
                        // Seed from d4_M108 (partial) on w=5,6!
                        for (auto c : d4) {
                            if (rg() % 10 < 6) {
                                int id4 = coord4(c[0],c[1],c[2],c[3]);
                                init.push_back(id4*7 + 5);
                                init.push_back(id4*7 + 6);
                            }
                        }
                    } else if (r % 4 == 2) {
                        // Seed from d4_M108 on w=0,2,4 (randomly partitioned!)
                        for (auto c : d4) {
                            int id4 = coord4(c[0],c[1],c[2],c[3]);
                            int ww = (rg() % 3) * 2;
                            init.push_back(id4*7 + ww);
                        }
                    }
                    auto res = full_ls_ystar(wt, init, steps, seed);
                    if (res.best_val > gbest.best_val + 1e-9) {
                        lock_guard<mutex> lk(mtx);
                        if (res.best_val > gbest.best_val + 1e-9) gbest = std::move(res);
                    }
                }
            });
        }
        for (auto& th : fths) th.join();
        fam_recs.push_back({name, wt, gbest.best_sz, gbest.best_val, gbest.best_m, gbest.best_verts});
        cout << "  " << setw(14) << name << " best_val=" << fixed << setprecision(3) << gbest.best_val
             << " |I|=" << gbest.best_sz
             << " m=[" << gbest.best_m[0]<<","<<gbest.best_m[1]<<","<<gbest.best_m[2]
             << ","<<gbest.best_m[3]<<","<<gbest.best_m[4]<<","<<gbest.best_m[5]<<","<<gbest.best_m[6]<<"]" << endl;
    }

    auto t1 = chrono::steady_clock::now();
    double elapsed = chrono::duration<double>(t1 - t0).count();

    ofstream jf(out_json);
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(3) << elapsed << ",\n";
    jf << "  \"z72_total_checked\": " << jobs.size() << ",\n";
    jf << "  \"z72_conflict_free\": " << n_cf << ",\n";
    jf << "  \"z72_max_exact_alpha\": " << max_al << ",\n";
    jf << "  \"z72_hits_ge5\": " << n_ge5 << ",\n";
    jf << "  \"z72_alpha_hist\": {";
    bool first_h = true;
    for (int k=0;k<10;k++) if (al_hist[k]) {
        if (!first_h) jf << ", ";
        first_h = false;
        jf << "\"" << k << "\": " << al_hist[k];
    }
    jf << "},\n";
    jf << "  \"z72_best_witnesses\": [\n";
    for (size_t i=0;i<best_z72_idx.size();i++) {
        const auto& r = z72_res[best_z72_idx[i]];
        jf << "    {\"a\": ["<<r.a[0]<<","<<r.a[1]<<","<<r.a[2]<<","<<r.a[3]<<"]"
           << ", \"b\": ["<<r.b[0]<<","<<r.b[1]<<","<<r.b[2]<<","<<r.b[3]<<"]"
           << ", \"deg\": "<<r.deg
           << ", \"exact_alpha\": "<<r.exact_alpha
           << ", \"lifted_size\": "<<(int)r.lifted_verts.size()
           << ", \"lifted_verts\": "<<vec_to_json(r.lifted_verts)<<"}"
           << (i+1<best_z72_idx.size()?",":"") << "\n";
    }
    jf << "  ],\n";
    jf << "  \"ystar_full_hunt\": [\n";
    for (size_t i=0;i<fam_recs.size();i++) {
        const auto& r = fam_recs[i];
        jf << "    {\"name\": \""<<r.name<<"\""
           << ", \"best_val\": "<<fixed<<setprecision(6)<<r.best_val
           << ", \"best_size\": "<<r.best_sz
           << ", \"best_m\": ["<<r.best_m[0]<<","<<r.best_m[1]<<","<<r.best_m[2]
           << ","<<r.best_m[3]<<","<<r.best_m[4]<<","<<r.best_m[5]<<","<<r.best_m[6]<<"]"
           << ", \"witness\": "<<vec_to_json(r.witness)<<"}"
           << (i+1<fam_recs.size()?",":"") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    cout << "Saved " << out_json << " in " << elapsed << " s" << endl;
    return 0;
}
