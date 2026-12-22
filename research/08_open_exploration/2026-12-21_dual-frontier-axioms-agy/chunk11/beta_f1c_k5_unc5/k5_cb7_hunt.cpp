// Fast C++ hunter for C_7^4 ⊠ Cbar_7 (16,807 vertices) — Chunk 11 Goal B.
//
// Part 1: ALL 35 Z_7 Cayley quotients (C_7^4 ⊠ Cbar_7) / Z_7 (2,401 vertices each)!
//         Every order-7 automorphism with w -> w+1 is a translation (s_a, s_b, s_c, s_d, 1)
//         (since 7 does not divide |S_4| = 24 or 2^4 = 16).
//         Up to Aut(C_7^4) = S_4 ⋉ D_7^4, s_1 <= s_2 <= s_3 <= s_4 in {0,1,2,3} gives ALL 35 classes!
//         A quotient IS of size >= 35 lifts to a Z_7-symmetric IS of size >= 245 in C_7^4 ⊠ Cbar_7,
//         giving h_D(m) >= 35 * 3.25884 = 114.059 > 112.785 = r_0^-4 (max r_0 <= 0.30571 < 0.30686)!
//
// Part 2: Structured lift from d4_M108.txt and d5_M367.txt + cyclic shifts!
//
// Part 3: Unconstrained SA directly on full C_7^4 ⊠ Cbar_7 (16,807 vertices) targeting
//         both balanced |I| >= 243 AND skewed m=[a,a,a,a,a,c,c] (a >= 19, c >= 70).
//
// Compile: g++ -O3 -std=c++20 -pthread -Wall -Wextra k5_cb7_hunt.cpp -o k5_cb7_hunt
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

static constexpr int N4 = 2401;   // 7^4
static constexpr int NW = 7;
static constexpr int NV = N4 * NW; // 16807

// Coordinates in Z_7^4
static inline void id4_to_coord(int id, int& a, int& b, int& c, int& d) {
    d = id % 7; id /= 7;
    c = id % 7; id /= 7;
    b = id % 7; id /= 7;
    a = id;
}
static inline int coord_to_id4(int a, int b, int c, int d) {
    return ((a * 7 + b) * 7 + c) * 7 + d;
}

static inline bool c7_cl(int x, int y) {
    int diff = (x - y + 7) % 7;
    return diff <= 1 || diff == 6;
}
static inline bool cb7_cl(int x, int y) {
    int diff = (x - y + 7) % 7;
    return diff == 0 || (diff >= 2 && diff <= 5);
}

// Fast bitset of size 2401 = 38 * 64 = 2432
struct Bits2401 {
    static constexpr int NW64 = 38;
    uint64_t w[NW64]{};
    inline void set(int i) { w[i >> 6] |= (uint64_t(1) << (i & 63)); }
    inline void reset(int i) { w[i >> 6] &= ~(uint64_t(1) << (i & 63)); }
    inline bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    inline int popcnt() const {
        int s = 0;
        for (int i = 0; i < NW64; i++) s += __builtin_popcountll(w[i]);
        return s;
    }
};

// Build Z_7 Cayley quotient adjacency list for shift vector s = (s0,s1,s2,s3)
struct QuotZ7 {
    array<int, 4> s;
    uint8_t valid[N4]{};
    int n_valid = 0;
    vector<int> adj[N4];
    int max_deg = 0;
    int min_deg = 0;
};

static QuotZ7 build_z7_quotient(const array<int, 4>& s) {
    QuotZ7 q;
    q.s = s;
    // Self-conflict: exists dw in {2,3,4,5} such that dw*s in {-1,0,1}^4 mod 7
    bool self_conf = false;
    for (int dw : {2, 3, 4, 5}) {
        bool ok = true;
        for (int i = 0; i < 4; i++) {
            int v = (dw * s[i]) % 7;
            if (!(v <= 1 || v == 6)) { ok = false; break; }
        }
        if (ok) { self_conf = true; break; }
    }
    if (self_conf) {
        q.n_valid = 0;
        return q;
    }
    q.n_valid = N4;
    fill(q.valid, q.valid + N4, 1);

    // Generating set: diffs = (dw*s + {-1,0,1}^4) mod 7 for dw in {0,2,3,4,5}, excluding 0
    vector<int> diffs;
    uint8_t seen[N4]{};
    for (int dw : {0, 2, 3, 4, 5}) {
        for (int da = -1; da <= 1; da++) {
            int a = (dw * s[0] + da + 70) % 7;
            for (int db = -1; db <= 1; db++) {
                int b = (dw * s[1] + db + 70) % 7;
                for (int dc = -1; dc <= 1; dc++) {
                    int c = (dw * s[2] + dc + 70) % 7;
                    for (int dd = -1; dd <= 1; dd++) {
                        int d = (dw * s[3] + dd + 70) % 7;
                        int id = coord_to_id4(a, b, c, d);
                        if (id != 0 && !seen[id]) {
                            seen[id] = 1;
                            diffs.push_back(id);
                        }
                    }
                }
            }
        }
    }
    // Note: {0,2,3,4,5} and {-1,0,1}^4 are symmetric under negation, so seen is symmetric!
    int mn = 1e9, mx = 0;
    for (int u = 0; u < N4; u++) {
        int a1, b1, c1, d1;
        id4_to_coord(u, a1, b1, c1, d1);
        q.adj[u].reserve(diffs.size());
        for (int df : diffs) {
            int da, db, dc, dd;
            id4_to_coord(df, da, db, dc, dd);
            int v = coord_to_id4((a1 + da) % 7, (b1 + db) % 7, (c1 + dc) % 7, (d1 + dd) % 7);
            q.adj[u].push_back(v);
        }
        int dg = (int)q.adj[u].size();
        mn = min(mn, dg);
        mx = max(mx, dg);
    }
    q.min_deg = mn;
    q.max_deg = mx;
    return q;
}

// Fast SA for max IS on a Z_7 quotient (2401 vertices)
struct QSARes {
    int best_sz = 0;
    vector<int> best_verts;
};

static QSARes sa_z7_quot(const QuotZ7& q, int n_steps, uint64_t seed) {
    QSARes res;
    if (q.n_valid == 0) return res;
    mt19937_64 rng(seed);
    uint8_t in_I[N4]{};
    int conf[N4]{};
    int cur_sz = 0;
    int cur_edges = 0;
    int best_sz = 0;
    uint8_t best_in[N4]{};

    double T0 = 1.8, T1 = 0.03;
    // Also maintain greedy repair: whenever cur_edges==0 check best_sz
    for (int step = 0; step < n_steps; step++) {
        double frac = double(step) / double(n_steps);
        double T = T0 * pow(T1 / T0, frac);
        double pen = 1.2 + 3.0 * frac;

        int u = rng() % N4;
        if (!in_I[u]) {
            int de = conf[u];
            double ds = 1.0 - pen * de;
            if (ds >= 0.0 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(ds / T)) {
                in_I[u] = 1;
                for (int v : q.adj[u]) conf[v]++;
                cur_sz++;
                cur_edges += de;
            }
        } else {
            int de = -conf[u];
            double ds = -1.0 - pen * de;
            if (ds >= 0.0 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(ds / T)) {
                in_I[u] = 0;
                for (int v : q.adj[u]) conf[v]--;
                cur_sz--;
                cur_edges += de;
            }
        }
        if (cur_edges == 0 && cur_sz > best_sz) {
            best_sz = cur_sz;
            memcpy(best_in, in_I, sizeof(in_I));
        }
    }
    res.best_sz = best_sz;
    for (int u = 0; u < N4; u++) if (best_in[u]) res.best_verts.push_back(u);
    return res;
}

// Also run pure-IS swap/1-2-local-search on Z_7 quotient (fast greedy add + swap!)
static QSARes ls_z7_quot(const QuotZ7& q, int n_iters, uint64_t seed) {
    QSARes res;
    if (q.n_valid == 0) return res;
    mt19937_64 rng(seed);
    uint8_t in_I[N4]{};
    int conf[N4]{};
    vector<int> sel;
    vector<int> free_list;
    int cur_sz = 0;
    int best_sz = 0;
    uint8_t best_in[N4]{};

    // Start from random maximal IS
    vector<int> perm(N4);
    iota(perm.begin(), perm.end(), 0);
    shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) {
        if (conf[u] == 0) {
            in_I[u] = 1;
            sel.push_back(u);
            cur_sz++;
            for (int v : q.adj[u]) conf[v]++;
        }
    }
    best_sz = cur_sz;
    memcpy(best_in, in_I, sizeof(in_I));

    // Track plateau/1-2-drop + greedy refill WITH proper revert!
    vector<int> dropped, added;
    for (int it = 0; it < n_iters; it++) {
        if (sel.empty()) break;
        double frac = double(it) / double(n_iters);
        double T = 0.8 * pow(0.03 / 0.8, frac);
        int k_drop = (rng() % 3 == 0) ? 2 : 1;
        if (k_drop > cur_sz) k_drop = cur_sz;
        dropped.clear();
        for (int k = 0; k < k_drop; k++) {
            int pos = rng() % sel.size();
            int u = sel[pos];
            sel[pos] = sel.back(); sel.pop_back();
            in_I[u] = 0;
            cur_sz--;
            for (int v : q.adj[u]) conf[v]--;
            dropped.push_back(u);
        }
        free_list.clear();
        for (int u : dropped) {
            for (int v : q.adj[u]) {
                if (!in_I[v] && conf[v] == 0) free_list.push_back(v);
            }
            if (!in_I[u] && conf[u] == 0) free_list.push_back(u);
        }
        shuffle(free_list.begin(), free_list.end(), rng);
        added.clear();
        for (int v : free_list) {
            if (!in_I[v] && conf[v] == 0) {
                in_I[v] = 1;
                sel.push_back(v);
                added.push_back(v);
                cur_sz++;
                for (int w : q.adj[v]) conf[w]++;
            }
        }
        int delta = (int)added.size() - (int)dropped.size();
        if (cur_sz > best_sz) {
            best_sz = cur_sz;
            memcpy(best_in, in_I, sizeof(in_I));
        }
        if (delta < 0 && uniform_real_distribution<double>(0.0, 1.0)(rng) >= exp(double(delta) / T)) {
            for (int v : added) {
                in_I[v] = 0;
                cur_sz--;
                for (int w : q.adj[v]) conf[w]--;
            }
            sel.resize(sel.size() - added.size());
            for (int u : dropped) {
                in_I[u] = 1;
                sel.push_back(u);
                cur_sz++;
                for (int v : q.adj[u]) conf[v]++;
            }
        }
    }
    res.best_sz = best_sz;
    for (int u = 0; u < N4; u++) if (best_in[u]) res.best_verts.push_back(u);
    return res;
}

// Check if a vertex set of C_7^4 ⊠ Cbar_7 is valid (0 edges)
static bool verify_cb7_is(const vector<int>& verts) {
    for (size_t i = 0; i < verts.size(); i++) {
        int u = verts[i];
        int w1 = u % 7, t1 = u / 7;
        int d1 = t1 % 7, c1 = (t1 / 7) % 7, b1 = (t1 / 49) % 7, a1 = t1 / 343;
        for (size_t j = i + 1; j < verts.size(); j++) {
            int v = verts[j];
            if (u == v) return false;
            int w2 = v % 7, t2 = v / 7;
            if (!cb7_cl(w1, w2)) continue;
            int d2 = t2 % 7, c2 = (t2 / 7) % 7, b2 = (t2 / 49) % 7, a2 = t2 / 343;
            if (c7_cl(a1, a2) && c7_cl(b1, b2) && c7_cl(c1, c2) && c7_cl(d1, d2)) return false;
        }
    }
    return true;
}

// Full-graph C_7^4 ⊠ Cbar_7 (16,807 vertices) using on-the-fly neighbor generation!
// Degree in C_7^4 ⊠ Cbar_7 = 3^4 * 5 - 1 = 404!
// Using a precomputed offset table of all 404 neighbors in Z_7^5? Wait: 16807 * 404 * 2 bytes = 13.5 MB (fits in L3 cache!).
// Better: 16807 * 404 * 2 = 13.5 MB! Even faster on Apple M-series!
static uint16_t FULL_ADJ[NV][404];
static uint8_t FULL_Initialized = 0;

static void init_full_adj() {
    if (FULL_Initialized) return;
    static const int dws[5] = {0, 2, 3, 4, 5};
    for (int u = 0; u < NV; u++) {
        int w1 = u % 7, t1 = u / 7;
        int d1 = t1 % 7, c1 = (t1 / 7) % 7, b1 = (t1 / 49) % 7, a1 = t1 / 343;
        int k = 0;
        for (int dw : dws) {
            int w2 = (w1 + dw) % 7;
            for (int da = -1; da <= 1; da++) {
                int a2 = (a1 + da + 7) % 7;
                for (int db = -1; db <= 1; db++) {
                    int b2 = (b1 + db + 7) % 7;
                    for (int dc = -1; dc <= 1; dc++) {
                        int c2 = (c1 + dc + 7) % 7;
                        for (int dd = -1; dd <= 1; dd++) {
                            if (dw == 0 && da == 0 && db == 0 && dc == 0 && dd == 0) continue;
                            int d2 = (d1 + dd + 7) % 7;
                            FULL_ADJ[u][k++] = uint16_t(coord_to_id4(a2, b2, c2, d2) * 7 + w2);
                        }
                    }
                }
            }
        }
    }
    FULL_Initialized = 1;
}

struct FullRes {
    int best_sz = 0;
    double best_val = -1.0;
    array<int, 7> best_m{};
    vector<int> best_verts;
};

// Pure-IS fast plateau local search (1-drop + greedy fill) on full 16,807-vertex graph,
// optionally seeded with an initial IS!
static FullRes full_ls(const array<double, 7>& wt, const vector<int>& init_verts,
                       int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    vector<uint8_t> in_I(NV, 0);
    vector<int> conf(NV, 0);
    vector<int> sel;
    sel.reserve(300);
    double cur_val = 0.0;
    int cur_sz = 0;

    // Seed
    for (int u : init_verts) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1;
            sel.push_back(u);
            cur_sz++;
            cur_val += wt[u % 7];
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) conf[nb[k]]++;
        }
    }
    // Greedy complete in random order
    vector<int> perm(NV);
    iota(perm.begin(), perm.end(), 0);
    shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1;
            sel.push_back(u);
            cur_sz++;
            cur_val += wt[u % 7];
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) conf[nb[k]]++;
        }
    }

    double best_val = cur_val;
    int best_sz = cur_sz;
    vector<uint8_t> best_in = in_I;

    // Also maintain a simple penalty-free tabu / SA over IS using 1-drop / 2-drop + greedy refill
    vector<int> free_cands;
    free_cands.reserve(1024);
    vector<int> dropped;
    vector<int> added;

    for (int step = 0; step < n_steps; step++) {
        if (sel.empty()) break;
        double frac = double(step) / double(n_steps);
        double T = 1.2 * pow(0.03 / 1.2, frac);

        int k_drop = (rng() % 5 == 0) ? 2 : 1;
        if (k_drop > (int)sel.size()) k_drop = (int)sel.size();
        dropped.clear();
        double drop_val = 0.0;
        for (int i = 0; i < k_drop; i++) {
            int pos = rng() % sel.size();
            int u = sel[pos];
            sel[pos] = sel.back(); sel.pop_back();
            in_I[u] = 0;
            drop_val += wt[u % 7];
            cur_val -= wt[u % 7];
            cur_sz--;
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) conf[nb[k]]--;
            dropped.push_back(u);
        }

        // Collect all newly free neighbors
        free_cands.clear();
        for (int u : dropped) {
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) {
                int v = nb[k];
                if (!in_I[v] && conf[v] == 0) free_cands.push_back(v);
            }
            if (!in_I[u] && conf[u] == 0) free_cands.push_back(u);
        }
        // Shuffle or pick highest-weight greedy with jitter
        shuffle(free_cands.begin(), free_cands.end(), rng);
        added.clear();
        double add_val = 0.0;
        for (int v : free_cands) {
            if (!in_I[v] && conf[v] == 0) {
                in_I[v] = 1;
                sel.push_back(v);
                added.push_back(v);
                add_val += wt[v % 7];
                cur_val += wt[v % 7];
                cur_sz++;
                const uint16_t* nb = FULL_ADJ[v];
                for (int k = 0; k < 404; k++) conf[nb[k]]++;
            }
        }
        double delta = add_val - drop_val;
        if (cur_val > best_val + 1e-9) {
            best_val = cur_val;
            best_sz = cur_sz;
            best_in = in_I;
        }
        if (delta < -1e-9 && uniform_real_distribution<double>(0.0, 1.0)(rng) >= exp(delta / T)) {
            // Revert!
            for (int v : added) {
                in_I[v] = 0;
                cur_val -= wt[v % 7];
                cur_sz--;
                const uint16_t* nb = FULL_ADJ[v];
                for (int k = 0; k < 404; k++) conf[nb[k]]--;
            }
            sel.resize(sel.size() - added.size());
            for (int u : dropped) {
                in_I[u] = 1;
                sel.push_back(u);
                cur_val += wt[u % 7];
                cur_sz++;
                const uint16_t* nb = FULL_ADJ[u];
                for (int k = 0; k < 404; k++) conf[nb[k]]++;
            }
        }
    }

    FullRes res;
    res.best_sz = best_sz;
    res.best_val = best_val;
    for (int u = 0; u < NV; u++) {
        if (best_in[u]) {
            res.best_verts.push_back(u);
            res.best_m[u % 7]++;
        }
    }
    return res;
}

// Also fast unconstrained penalty SA on full 16,807-vertex graph
static FullRes full_sa(const array<double, 7>& wt, const vector<int>& init_verts,
                       int n_steps, uint64_t seed) {
    mt19937_64 rng(seed);
    vector<uint8_t> in_I(NV, 0);
    vector<int> conf(NV, 0);
    double cur_val = 0.0;
    int cur_edges = 0;
    for (int u : init_verts) {
        if (!in_I[u]) {
            in_I[u] = 1;
            cur_edges += conf[u];
            cur_val += wt[u % 7];
            const uint16_t* nb = FULL_ADJ[u];
            for (int k = 0; k < 404; k++) conf[nb[k]]++;
        }
    }
    double best_val = (cur_edges == 0) ? cur_val : -1.0;
    vector<uint8_t> best_in = in_I;

    double wmax = *max_element(wt.begin(), wt.end());
    double T0 = 1.6 * wmax, T1 = 0.03 * wmax;

    for (int step = 0; step < n_steps; step++) {
        double frac = double(step) / double(n_steps);
        double T = T0 * pow(T1 / T0, frac);
        double pen = wmax * (0.9 + 2.5 * frac);

        int u = rng() % NV;
        if (!in_I[u]) {
            int de = conf[u];
            double dv = wt[u % 7];
            double ds = dv - pen * de;
            if (ds >= 0.0 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(ds / T)) {
                in_I[u] = 1;
                const uint16_t* nb = FULL_ADJ[u];
                for (int k = 0; k < 404; k++) conf[nb[k]]++;
                cur_val += dv;
                cur_edges += de;
            }
        } else {
            int de = -conf[u];
            double dv = -wt[u % 7];
            double ds = dv - pen * de;
            if (ds >= 0.0 || uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(ds / T)) {
                in_I[u] = 0;
                const uint16_t* nb = FULL_ADJ[u];
                for (int k = 0; k < 404; k++) conf[nb[k]]--;
                cur_val += dv;
                cur_edges += de;
            }
        }
        if (cur_edges == 0 && cur_val > best_val + 1e-9) {
            best_val = cur_val;
            best_in = in_I;
        }
    }

    FullRes res;
    res.best_val = best_val;
    if (best_val >= 0.0) {
        for (int u = 0; u < NV; u++) {
            if (best_in[u]) {
                res.best_verts.push_back(u);
                res.best_m[u % 7]++;
            }
        }
        res.best_sz = (int)res.best_verts.size();
    }
    return res;
}

static vector<array<int, 4>> load_d4(const string& path) {
    ifstream f(path);
    vector<array<int, 4>> out;
    int a, b, c, d;
    while (f >> a >> b >> c >> d) out.push_back({a, b, c, d});
    return out;
}

static string vec_to_json(const vector<int>& v) {
    ostringstream oss;
    oss << "[";
    for (size_t i = 0; i < v.size(); i++) {
        if (i) oss << ",";
        oss << v[i];
    }
    oss << "]";
    return oss.str();
}

int main(int argc, char** argv) {
    string d4_path = "../../../2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt";
    string out_json = "k5_cb7_results.json";
    if (argc > 1) d4_path = argv[1];
    if (argc > 2) out_json = argv[2];

    auto t0 = chrono::steady_clock::now();
    int n_threads = 8;

    // =========================================================================
    // PART 1: ALL 35 Z_7 Cayley quotients (s0 <= s1 <= s2 <= s3 in {0,1,2,3})
    // =========================================================================
    vector<array<int, 4>> shifts;
    for (int a = 0; a <= 3; a++)
        for (int b = a; b <= 3; b++)
            for (int c = b; c <= 3; c++)
                for (int d = c; d <= 3; d++)
                    shifts.push_back({a, b, c, d});

    cout << "=== PART 1: ALL " << shifts.size() << " Z_7 CAYLEY QUOTIENTS OF C_7^4 ⊠ Cbar_7 ===" << endl;
    struct Z7Rec {
        array<int, 4> s;
        int n_valid;
        int deg;
        int best_q;
        vector<int> q_verts;
        vector<int> lifted_verts;
    };
    vector<Z7Rec> z7_recs(shifts.size());
    atomic<int> next_idx{0};
    vector<thread> ths;
    for (int tid = 0; tid < n_threads; tid++) {
        ths.emplace_back([&]() {
            while (true) {
                int idx = next_idx.fetch_add(1);
                if (idx >= (int)shifts.size()) break;
                auto q = build_z7_quotient(shifts[idx]);
                Z7Rec rec;
                rec.s = shifts[idx];
                rec.n_valid = q.n_valid;
                rec.deg = q.max_deg;
                rec.best_q = 0;
                if (q.n_valid > 0) {
                    // Run 8 SA restarts + 16 fast plateau LS restarts!
                    for (int r = 0; r < 8; r++) {
                        uint64_t seed = 0x770001ULL + uint64_t(idx) * 10007ULL + uint64_t(r) * 97ULL;
                        auto sa = sa_z7_quot(q, 300000, seed);
                        if (sa.best_sz > rec.best_q) {
                            rec.best_q = sa.best_sz;
                            rec.q_verts = sa.best_verts;
                        }
                    }
                    for (int r = 0; r < 16; r++) {
                        uint64_t seed = 0x779901ULL + uint64_t(idx) * 10007ULL + uint64_t(r) * 131ULL;
                        auto ls = ls_z7_quot(q, 80000, seed);
                        if (ls.best_sz > rec.best_q) {
                            rec.best_q = ls.best_sz;
                            rec.q_verts = ls.best_verts;
                        }
                    }
                    // Lift to full C_7^4 ⊠ Cbar_7!
                    for (int id4 : rec.q_verts) {
                        int a0, b0, c0, d0;
                        id4_to_coord(id4, a0, b0, c0, d0);
                        for (int w = 0; w < 7; w++) {
                            int a = (a0 + w * rec.s[0]) % 7;
                            int b = (b0 + w * rec.s[1]) % 7;
                            int c = (c0 + w * rec.s[2]) % 7;
                            int d = (d0 + w * rec.s[3]) % 7;
                            rec.lifted_verts.push_back(coord_to_id4(a, b, c, d) * 7 + w);
                        }
                    }
                }
                z7_recs[idx] = std::move(rec);
            }
        });
    }
    for (auto& th : ths) th.join();

    int best_z7_idx = -1, best_z7_q = -1;
    for (size_t i = 0; i < z7_recs.size(); i++) {
        const auto& r = z7_recs[i];
        cout << "  s=(" << r.s[0] << "," << r.s[1] << "," << r.s[2] << "," << r.s[3]
             << ") valid=" << setw(4) << r.n_valid << " deg=" << setw(3) << r.deg
             << " best_q=" << setw(2) << r.best_q << " |I|=" << setw(3) << (r.best_q * 7) << endl;
        if (r.best_q > best_z7_q) {
            best_z7_q = r.best_q;
            best_z7_idx = (int)i;
        }
    }
    cout << "BEST Z_7 QUOTIENT: s=(" << z7_recs[best_z7_idx].s[0] << "," << z7_recs[best_z7_idx].s[1]
         << "," << z7_recs[best_z7_idx].s[2] << "," << z7_recs[best_z7_idx].s[3]
         << ") q=" << best_z7_q << " (|I|=" << best_z7_q * 7 << ")" << endl;

    // Deepen top-3 Z_7 quotients (more aggressive SA + LS!)
    vector<int> order(z7_recs.size());
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](int i, int j) {
        return z7_recs[i].best_q > z7_recs[j].best_q;
    });
    cout << "\n=== DEEPENING TOP-5 Z_7 QUOTIENTS ===" << endl;
    for (int rank = 0; rank < 5; rank++) {
        int idx = order[rank];
        if (z7_recs[idx].n_valid == 0) continue;
        auto q = build_z7_quotient(z7_recs[idx].s);
        atomic<int> bq{z7_recs[idx].best_q};
        mutex mtx;
        vector<int> bv = z7_recs[idx].q_verts;
        vector<thread> dths;
        for (int tid = 0; tid < n_threads; tid++) {
            dths.emplace_back([&, tid]() {
                for (int r = tid; r < 40; r += n_threads) {
                    uint64_t seed = 0xD70001ULL + uint64_t(idx) * 100003ULL + uint64_t(r) * 977ULL;
                    auto sa = ls_z7_quot(q, 250000, seed);
                    if (sa.best_sz > bq.load()) {
                        lock_guard<mutex> lk(mtx);
                        if (sa.best_sz > bq.load()) {
                            bq.store(sa.best_sz);
                            bv = sa.best_verts;
                        }
                    }
                }
            });
        }
        for (auto& th : dths) th.join();
        if (bq.load() > z7_recs[idx].best_q) {
            z7_recs[idx].best_q = bq.load();
            z7_recs[idx].q_verts = bv;
            z7_recs[idx].lifted_verts.clear();
            for (int id4 : bv) {
                int a0, b0, c0, d0;
                id4_to_coord(id4, a0, b0, c0, d0);
                for (int w = 0; w < 7; w++) {
                    int a = (a0 + w * z7_recs[idx].s[0]) % 7;
                    int b = (b0 + w * z7_recs[idx].s[1]) % 7;
                    int c = (c0 + w * z7_recs[idx].s[2]) % 7;
                    int d = (d0 + w * z7_recs[idx].s[3]) % 7;
                    z7_recs[idx].lifted_verts.push_back(coord_to_id4(a, b, c, d) * 7 + w);
                }
            }
        }
        cout << "  TOP-" << rank << " s=(" << z7_recs[idx].s[0] << "," << z7_recs[idx].s[1]
             << "," << z7_recs[idx].s[2] << "," << z7_recs[idx].s[3]
             << ") deep_best_q=" << z7_recs[idx].best_q << " |I|=" << z7_recs[idx].best_q * 7 << endl;
    }

    // Re-sort after deepening
    sort(order.begin(), order.end(), [&](int i, int j) {
        return z7_recs[i].best_q > z7_recs[j].best_q;
    });
    best_z7_idx = order[0];

    // =========================================================================
    // PART 2: FULL 16,807-VERTEX GRAPH — structured lifts + SA + LS!
    // =========================================================================
    init_full_adj();
    auto d4 = load_d4(d4_path);
    cout << "\nLoaded d4_M108 seed: " << d4.size() << " vertices" << endl;

    // Build structured lift seeds:
    //  Seed A: Best Z_7 lift!
    vector<int> seed_z7 = z7_recs[best_z7_idx].lifted_verts;
    //  Seed B: 2-fiber d4_M108 on w=5, w=6 (size 216)
    vector<int> seed_2fib;
    for (auto c : d4) {
        int id4 = coord_to_id4(c[0], c[1], c[2], c[3]);
        seed_2fib.push_back(id4 * 7 + 5);
        seed_2fib.push_back(id4 * 7 + 6);
    }
    //  Seed C: 2-fiber d4_M108 on w=5, w=6 with random c-subset (size 70) + greedy rest!

    vector<pair<string, array<double, 7>>> wt_families = {
        {"uniform_bal",     {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}},
        {"skew_0p5_1p0",    {0.50, 0.50, 0.50, 0.50, 0.50, 1.0, 1.0}},
        {"skew_0p4_1p0",    {0.40, 0.40, 0.40, 0.40, 0.40, 1.0, 1.0}},
        {"skew_0p6_1p0",    {0.60, 0.60, 0.60, 0.60, 0.60, 1.0, 1.0}},
        {"skew_0p7_1p0",    {0.70, 0.70, 0.70, 0.70, 0.70, 1.0, 1.0}},
        {"skew_0p8_1p0",    {0.80, 0.80, 0.80, 0.80, 0.80, 1.0, 1.0}},
        {"skew_2_3_skew",   {0.60, 0.30, 0.60, 0.30, 0.60, 1.0, 1.0}},
    };

    cout << "\n=== PART 2: FULL 16,807-VERTEX C_7^4 ⊠ Cbar_7 HUNT ===" << endl;
    struct FamRec {
        string name;
        array<double, 7> wt;
        int best_sz = 0;
        double best_val = -1.0;
        array<int, 7> best_m{};
        vector<int> best_verts;
    };
    vector<FamRec> fam_recs;

    for (const auto& [name, wt] : wt_families) {
        int trials = 24;
        mutex mtx;
        FullRes gbest;
        gbest.best_val = -1.0;
        gbest.best_sz = 0;

        vector<thread> fths;
        for (int tid = 0; tid < n_threads; tid++) {
            fths.emplace_back([&, tid]() {
                for (int r = tid; r < trials; r += n_threads) {
                    uint64_t seed = 0xF1C5001ULL + uint64_t(r) * 99991ULL + uint64_t(name[0]) * 31ULL + uint64_t(name[5]) * 131ULL;
                    FullRes res;
                    if (r < 8 && !seed_z7.empty() && name == "uniform_bal") {
                        // Perturb best Z_7 lift and run full_ls!
                        mt19937_64 rg(seed);
                        vector<int> init;
                        for (int v : seed_z7) if (rg() % 10 >= 2) init.push_back(v);
                        res = full_ls(wt, init, 120000, seed);
                    } else if (r >= 8 && r < 16 && name != "uniform_bal") {
                        // Seed from partial d4_M108 on w=5,6!
                        mt19937_64 rg(seed);
                        vector<int> init;
                        for (auto c : d4) {
                            if (rg() % 10 < 7) {
                                int id4 = coord_to_id4(c[0], c[1], c[2], c[3]);
                                init.push_back(id4 * 7 + 5);
                                init.push_back(id4 * 7 + 6);
                            }
                        }
                        res = full_ls(wt, init, 120000, seed);
                    } else if (r % 2 == 0) {
                        res = full_ls(wt, {}, 120000, seed);
                    } else {
                        res = full_sa(wt, {}, 1500000, seed);
                    }
                    if (res.best_val > gbest.best_val + 1e-9) {
                        lock_guard<mutex> lk(mtx);
                        if (res.best_val > gbest.best_val + 1e-9) {
                            gbest = std::move(res);
                        }
                    }
                }
            });
        }
        for (auto& th : fths) th.join();

        FamRec fr;
        fr.name = name;
        fr.wt = wt;
        fr.best_sz = gbest.best_sz;
        fr.best_val = gbest.best_val;
        fr.best_m = gbest.best_m;
        fr.best_verts = gbest.best_verts;
        fam_recs.push_back(std::move(fr));

        cout << "  " << setw(16) << name << " best_val=" << fixed << setprecision(3) << gbest.best_val
             << " |I|=" << gbest.best_sz
             << " m=[" << gbest.best_m[0] << "," << gbest.best_m[1] << "," << gbest.best_m[2]
             << "," << gbest.best_m[3] << "," << gbest.best_m[4] << "," << gbest.best_m[5]
             << "," << gbest.best_m[6] << "]" << endl;
    }

    auto t1 = chrono::steady_clock::now();
    double elapsed = chrono::duration<double>(t1 - t0).count();

    // Quick internal sanity check on best_z7_idx
    if (best_z7_idx >= 0 && !z7_recs[best_z7_idx].lifted_verts.empty()) {
        bool ok = verify_cb7_is(z7_recs[best_z7_idx].lifted_verts);
        cout << "Internal C++ 0-edge verify on best Z_7 lift: " << (ok ? "PASS" : "FAIL") << endl;
    }

    ofstream jf(out_json);
    jf << "{\n";
    jf << "  \"elapsed_sec\": " << fixed << setprecision(3) << elapsed << ",\n";
    jf << "  \"z7_quotients\": [\n";
    for (size_t i = 0; i < z7_recs.size(); i++) {
        const auto& r = z7_recs[i];
        jf << "    {\"s\": [" << r.s[0] << "," << r.s[1] << "," << r.s[2] << "," << r.s[3] << "]"
           << ", \"n_valid\": " << r.n_valid
           << ", \"deg\": " << r.deg
           << ", \"best_q\": " << r.best_q
           << ", \"lifted_size\": " << (int)r.lifted_verts.size();
        if (i == (size_t)best_z7_idx || r.best_q >= 33) {
            jf << ", \"lifted_verts\": " << vec_to_json(r.lifted_verts);
        } else {
            jf << ", \"lifted_verts\": []";
        }
        jf << "}" << (i + 1 < z7_recs.size() ? "," : "") << "\n";
    }
    jf << "  ],\n";
    jf << "  \"full_hunt\": [\n";
    for (size_t i = 0; i < fam_recs.size(); i++) {
        const auto& fr = fam_recs[i];
        jf << "    {\"name\": \"" << fr.name << "\""
           << ", \"best_val\": " << fixed << setprecision(6) << fr.best_val
           << ", \"best_size\": " << fr.best_sz
           << ", \"best_m\": [" << fr.best_m[0] << "," << fr.best_m[1] << "," << fr.best_m[2]
           << "," << fr.best_m[3] << "," << fr.best_m[4] << "," << fr.best_m[5] << "," << fr.best_m[6] << "]"
           << ", \"witness\": " << vec_to_json(fr.best_verts) << "}"
           << (i + 1 < fam_recs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    cout << "Saved " << out_json << " in " << elapsed << " s" << endl;
    return 0;
}
