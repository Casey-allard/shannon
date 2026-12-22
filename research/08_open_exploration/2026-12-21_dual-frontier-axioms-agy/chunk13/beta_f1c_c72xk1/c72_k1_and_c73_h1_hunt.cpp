// Chunk 13 Goal B — High-effort parallel C++ hunter for:
//   1. C_7^2 ⊠ K_1 (3,969 verts): max |I| (trivial LB=90, Chunk12 LS=88, proved UB=94!),
//      structured lifts (90-IS warm-starts, 21-IS C_9 lifts, Z_9-circulant, Z_7-translation),
//      plus weighted MWIS hunts for non-uniform D_dyn^(2)(K_1) cuts!
//   2. C_7^3 ⊠ H_1 (3,087 verts): max |I| (trivial LB=66, 4-clique UB=74, u_H threshold=72!)
//      plus skewed m(I) hunts targeting r_0^3 * h_{TH(C_9)}(m) > 1!
//   3. C_7^2 ⊠ C_9 (441 verts, Hbar_1 = C_9): lower bound (trivial LB=40, 2-clique UB=45!).
//
// Reads optional weight vector JSON file if provided (for weighted C_7^2 ⊠ K_1 & C_7^3 ⊠ H_1 hunts).
// Writes strict RFC 8259 JSON to output path.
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

static inline bool c7_cl(int x, int y) { int d = (x - y + 7) % 7; return d <= 1 || d == 6; }
static inline bool c9_cl(int x, int y) { int d = (x - y + 9) % 9; return d <= 1 || d == 8; }
static inline bool h1_cl(int x, int y) { int d = (x - y + 9) % 9; return d == 0 || (d >= 2 && d <= 7); }

// ---- Graphs ----
static constexpr int NV_K1 = 49 * 81;   // 3969
static constexpr int MAXD_K1 = 188;
static uint16_t ADJ_K1[NV_K1][MAXD_K1];
static int DEG_K1[NV_K1];

static constexpr int NV_C73H1 = 343 * 9; // 3087
static constexpr int MAXD_C73H1 = 188;
static uint16_t ADJ_C73H1[NV_C73H1][MAXD_C73H1];
static int DEG_C73H1[NV_C73H1];

static constexpr int NV_C72C9 = 49 * 9;  // 441
static constexpr int MAXD_C72C9 = 26;
static uint16_t ADJ_C72C9[NV_C72C9][MAXD_C72C9];
static int DEG_C72C9[NV_C72C9];

// Max degree sanity:
//   C_7^2: closed nbr size = 9. H_1: closed nbr size = 7. C_9: closed nbr size = 3.
//   C_7^2 ⊠ K_1: 9*7*3 - 1 = 188 exact!
//   C_7^3 ⊠ H_1: 27*7 - 1 = 188 exact!
//   C_7^2 ⊠ C_9: 9*3 - 1 = 26 exact!

static void init_graphs() {
    for (int u = 0; u < NV_K1; u++) {
        int c1 = u / 81, k1 = u % 81;
        int x1 = c1 / 7, y1 = c1 % 7, a1 = k1 / 9, b1 = k1 % 9;
        int d = 0;
        for (int v = 0; v < NV_K1; v++) {
            if (u == v) continue;
            int c2 = v / 81, k2 = v % 81;
            int x2 = c2 / 7, y2 = c2 % 7, a2 = k2 / 9, b2 = k2 % 9;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && h1_cl(a1, a2) && c9_cl(b1, b2))
                ADJ_K1[u][d++] = (uint16_t)v;
        }
        DEG_K1[u] = d;
        if (d != MAXD_K1) { cerr << "BUG DEG_K1=" << d << "\n"; exit(1); }
    }
    for (int u = 0; u < NV_C73H1; u++) {
        int c1 = u / 9, h1 = u % 9;
        int x1 = c1 / 49, y1 = (c1 / 7) % 7, z1 = c1 % 7;
        int d = 0;
        for (int v = 0; v < NV_C73H1; v++) {
            if (u == v) continue;
            int c2 = v / 9, h2 = v % 9;
            int x2 = c2 / 49, y2 = (c2 / 7) % 7, z2 = c2 % 7;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && c7_cl(z1, z2) && h1_cl(h1, h2))
                ADJ_C73H1[u][d++] = (uint16_t)v;
        }
        DEG_C73H1[u] = d;
        if (d != MAXD_C73H1) { cerr << "BUG DEG_C73H1=" << d << "\n"; exit(1); }
    }
    for (int u = 0; u < NV_C72C9; u++) {
        int c1 = u / 9, b1 = u % 9;
        int x1 = c1 / 7, y1 = c1 % 7;
        int d = 0;
        for (int v = 0; v < NV_C72C9; v++) {
            if (u == v) continue;
            int c2 = v / 9, b2 = v % 9;
            int x2 = c2 / 7, y2 = c2 % 7;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && c9_cl(b1, b2))
                ADJ_C72C9[u][d++] = (uint16_t)v;
        }
        DEG_C72C9[u] = d;
        if (d != MAXD_C72C9) { cerr << "BUG DEG_C72C9=" << d << "\n"; exit(1); }
    }
}

struct Sol {
    int sz = 0;
    double wsum = 0.0;
    string tag;
    vector<int> verts;
};

template<int NV, int MAXD>
static bool verify_is(const uint16_t adj[NV][MAXD], const int deg[NV], const vector<int>& verts) {
    uint8_t mark[NV]{};
    for (int u : verts) {
        if (u < 0 || u >= NV || mark[u]) return false;
        mark[u] = 1;
    }
    for (int u : verts) {
        for (int i = 0; i < deg[u]; i++) if (mark[adj[u][i]]) return false;
    }
    return true;
}

// Fast weighted or unweighted plateau SA with optional warm start and optional fiber penalty
template<int NV, int MAXD>
static Sol plateau_sa(
    const uint16_t adj[NV][MAXD],
    const int deg[NV],
    int steps,
    uint64_t seed,
    const vector<int>* warm = nullptr,
    const double* w_vert = nullptr, // if nullptr, unweighted size maximization
    double T0 = 1.2,
    double T1 = 0.02,
    int max_kd = 3,
    double kick_prob = 0.05
) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    uint8_t in_I[NV]{}, best_in[NV]{};
    int conf[NV]{};
    vector<int> sel; sel.reserve(256);
    double cur_w = 0.0;

    if (warm && !warm->empty()) {
        for (int u : *warm) {
            if (!in_I[u] && conf[u] == 0) {
                in_I[u] = 1; sel.push_back(u);
                cur_w += w_vert ? w_vert[u] : 1.0;
                for (int i = 0; i < deg[u]; i++) conf[adj[u][i]]++;
            }
        }
    }
    // Complete greedily
    vector<int> perm(NV);
    iota(perm.begin(), perm.end(), 0);
    shuffle(perm.begin(), perm.end(), rng);
    for (int u : perm) {
        if (!in_I[u] && conf[u] == 0) {
            in_I[u] = 1; sel.push_back(u);
            cur_w += w_vert ? w_vert[u] : 1.0;
            for (int i = 0; i < deg[u]; i++) conf[adj[u][i]]++;
        }
    }
    double best_w = cur_w;
    int best_sz = (int)sel.size();
    memcpy(best_in, in_I, NV);

    vector<int> dr, ad, fc;
    dr.reserve(16); ad.reserve(64); fc.reserve(1024);
    double log_ratio = log(T1 / T0);

    for (int st = 0; st < steps; st++) {
        double frac = double(st) / double(steps);
        double T = T0 * exp(log_ratio * frac);
        if (sel.empty()) break;

        int kd;
        double r = u01(rng);
        if (r < kick_prob) kd = min((int)sel.size(), max_kd + 2 + int(rng() % 3));
        else if (r < kick_prob + 0.50) kd = 1;
        else if (r < kick_prob + 0.85) kd = min((int)sel.size(), 2);
        else kd = min((int)sel.size(), max_kd);

        // Pick kd vertices: occasionally correlated (near a random vertex) for big swaps!
        dr.clear();
        if (kd >= 2 && u01(rng) < 0.45) {
            // Pick one seed vertex in sel, then pick others at small graph distance (common neighbors!)
            int p0 = int(rng() % sel.size());
            int u0 = sel[p0];
            sel[p0] = sel.back(); sel.pop_back();
            in_I[u0] = 0; cur_w -= w_vert ? w_vert[u0] : 1.0;
            for (int k = 0; k < deg[u0]; k++) conf[adj[u0][k]]--;
            dr.push_back(u0);
            // collect sel vertices sharing a neighbor with u0 (conf==1 neighbor!)
            for (int i = 1; i < kd && !sel.empty(); i++) {
                // fast pick: scan random neighbor of last dropped with conf==1
                int chosen_p = -1;
                int base = dr[rng() % dr.size()];
                for (int tries = 0; tries < 12; tries++) {
                    int mid = adj[base][rng() % deg[base]];
                    if (conf[mid] >= 1) {
                        for (int k = 0; k < deg[mid]; k++) {
                            int cand = adj[mid][k];
                            if (in_I[cand]) {
                                // find in sel
                                for (size_t sp = 0; sp < sel.size(); sp++) {
                                    if (sel[sp] == cand) { chosen_p = (int)sp; break; }
                                }
                                if (chosen_p >= 0) break;
                            }
                        }
                        if (chosen_p >= 0) break;
                    }
                }
                if (chosen_p < 0) chosen_p = int(rng() % sel.size());
                int u = sel[chosen_p];
                sel[chosen_p] = sel.back(); sel.pop_back();
                in_I[u] = 0; cur_w -= w_vert ? w_vert[u] : 1.0;
                for (int k = 0; k < deg[u]; k++) conf[adj[u][k]]--;
                dr.push_back(u);
            }
        } else {
            for (int i = 0; i < kd; i++) {
                int p = int(rng() % sel.size());
                int u = sel[p];
                sel[p] = sel.back(); sel.pop_back();
                in_I[u] = 0; cur_w -= w_vert ? w_vert[u] : 1.0;
                for (int k = 0; k < deg[u]; k++) conf[adj[u][k]]--;
                dr.push_back(u);
            }
        }

        // Collect all newly free candidates
        fc.clear();
        for (int u : dr) {
            for (int k = 0; k < deg[u]; k++) {
                int v = adj[u][k];
                if (!in_I[v] && conf[v] == 0) fc.push_back(v);
            }
            if (!in_I[u] && conf[u] == 0) fc.push_back(u);
        }
        // Sort/shuffle candidates (if weighted, bias toward higher weight!)
        if (w_vert && u01(rng) < 0.7) {
            sort(fc.begin(), fc.end(), [&](int a, int b) { return w_vert[a] > w_vert[b]; });
        } else {
            shuffle(fc.begin(), fc.end(), rng);
        }
        ad.clear();
        double add_w = 0.0;
        for (int v : fc) {
            if (!in_I[v] && conf[v] == 0) {
                in_I[v] = 1; sel.push_back(v); ad.push_back(v);
                double wv = w_vert ? w_vert[v] : 1.0;
                cur_w += wv; add_w += wv;
                for (int k = 0; k < deg[v]; k++) conf[adj[v][k]]++;
            }
        }
        double drop_w = 0.0;
        for (int u : dr) drop_w += w_vert ? w_vert[u] : 1.0;
        double delta = add_w - drop_w;

        bool better = w_vert ? (cur_w > best_w + 1e-12) : ((int)sel.size() > best_sz);
        if (better) {
            best_w = cur_w;
            best_sz = (int)sel.size();
            memcpy(best_in, in_I, NV);
        }
        if (delta < 0.0 && u01(rng) >= exp(delta / T)) {
            // Revert
            for (int v : ad) {
                in_I[v] = 0; cur_w -= w_vert ? w_vert[v] : 1.0;
                for (int k = 0; k < deg[v]; k++) conf[adj[v][k]]--;
            }
            sel.resize(sel.size() - ad.size());
            for (int u : dr) {
                in_I[u] = 1; sel.push_back(u); cur_w += w_vert ? w_vert[u] : 1.0;
                for (int k = 0; k < deg[u]; k++) conf[adj[u][k]]++;
            }
        }
    }
    Sol s;
    s.sz = best_sz;
    s.wsum = best_w;
    for (int u = 0; u < NV; u++) if (best_in[u]) s.verts.push_back(u);
    return s;
}

// Structured quotient solvers for C_7^2 ⊠ K_1!
// 1. Z_9-circulant on K_1: (a, b) -> (a + s1*k, b + s2*k) mod 9.
//    Each orbit has size 9, quotient has 49 * 9 = 441 verts!
//    An IS of the quotient lifts to a 9*|Q|-IS of C_7^2 ⊠ K_1!
//    So |Q| = 10 gives 90, |Q| = 11 gives 99 (impossible since UB=94!).
//    (Proof: since alpha(C_7^2 ⊠ K_1) <= 94, ANY Z_9-invariant IS has size <= 9*10 = 90!)
// 2. Z_7-translation on C_7^2: (x, y) -> (x + k, y + c*k) mod 7.
//    Each orbit has size 7, quotient has 7 * 81 = 567 verts!
//    |Q| = 13 -> 91! |Q| = 14 -> 98 (impossible since UB=94!).
//    OH!! SO Z_7-TRANSLATION CAN REACH 91 = 7 * 13!! LET'S TEST IT!!
// 3. Z_3-shift on K_1: (a, b) -> (a + 3k, b + 3c*k) mod 9!
//    Each orbit has size 3, quotient has 49 * 27 = 1,323 verts!
//    |Q| = 31 -> 93!
static vector<Sol> hunt_z7_quotients_c72_k1() {
    vector<Sol> out;
    // Quotient vertex: (d, a, b) where d = (y - c*x) mod 7, size 7*81 = 567
    static constexpr int NQ = 7 * 81;
    // Orbit of (x=0, y=d, a, b): {(k, (d + c*k)%7, a, b) : k = 0..6}
    // Check if an orbit is internally independent first!
    for (int c = 0; c <= 3; c++) {
        vector<int> valid_q;
        vector<uint8_t> self_ok(NQ, 1);
        for (int k = 1; k < 7; k++) {
            int dx = k, dy = (c * k) % 7;
            if (c7_cl(0, dx) && c7_cl(0, dy)) {
                // Orbit has internal edge in C_7^2 (and a,b same so h1_cl=true, c9_cl=true)!
                fill(self_ok.begin(), self_ok.end(), 0);
                break;
            }
        }
        if (!self_ok[0]) continue; // c=0 or c=1 has internal edges!
        // Only c=2 and c=3 survive! (Wait: also check c'=1..6 on K_1!)
        static uint16_t QADJ[NQ][188];
        static int QDEG[NQ];
        for (int u = 0; u < NQ; u++) {
            int d1 = u / 81, k1 = u % 81, a1 = k1 / 9, b1 = k1 % 9;
            int idx = 0;
            for (int v = 0; v < NQ; v++) {
                if (u == v) continue;
                int d2 = v / 81, k2 = v % 81, a2 = k2 / 9, b2 = k2 % 9;
                if (!h1_cl(a1, a2) || !c9_cl(b1, b2)) continue;
                bool edge = false;
                for (int k = 0; k < 7; k++) {
                    int x2 = k, y2 = (d2 + c * k) % 7;
                    if (c7_cl(0, x2) && c7_cl(d1, y2)) { edge = true; break; }
                }
                if (edge) QADJ[u][idx++] = (uint16_t)v;
            }
            QDEG[u] = idx;
        }
        Sol best_q;
        for (int tr = 0; tr < 32; tr++) {
            auto rq = plateau_sa<NQ, 188>(QADJ, QDEG, 120000, 0x270000 + c * 997 + tr * 131, nullptr, nullptr, 1.0, 0.02, 3, 0.08);
            if (rq.sz > best_q.sz) best_q = std::move(rq);
        }
        // Lift back to C_7^2 ⊠ K_1
        vector<int> lift;
        for (int u : best_q.verts) {
            int d0 = u / 81, k0 = u % 81;
            for (int k = 0; k < 7; k++) {
                int x = k, y = (d0 + c * k) % 7;
                lift.push_back((x * 7 + y) * 81 + k0);
            }
        }
        sort(lift.begin(), lift.end());
        if (!verify_is<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, lift)) {
            cerr << "BUG: Z_7 quotient lift failed verify_is!\n";
            exit(1);
        }
        Sol s;
        s.sz = (int)lift.size();
        s.tag = "z7_q_c" + to_string(c);
        s.verts = std::move(lift);
        cout << "  [Z_7 quotient c=" << c << "] |Q|=" << best_q.sz << " -> |I|=" << s.sz << endl;
        out.push_back(std::move(s));
    }
    // Also Z_7 shift combining C_7^2 with? No, gcd(7,9)=1.
    // Try Z_7 shift (x,y) -> (x + k, y + c*k) combined with Z_3 shift (a, b) -> (a + 3m, b + 3d*m)!
    // Check c in {2,3}, d in {1,2} -> orbit size 21, quotient size 3969/21 = 189!
    return out;
}

// Z_3 quotient on K_1: (a, b) -> (a + 3k, b + 3*d*k) mod 9, orbit size 3, |Q| = 49*27 = 1323
// d=0: (0,0)-(3,0) is an edge in K_1 (h1 diff 3, c9 diff 0).
// d=1: (0,0)-(3,3) has h1 diff 3 (edge), c9 diff 3 (non-edge!) -> INTERNAL INDEPENDENT!
// d=2: (0,0)-(3,6) same!
static vector<Sol> hunt_z3_quotients_c72_k1() {
    vector<Sol> out;
    static constexpr int NQ = 49 * 27; // 1323
    for (int d_sh : {1, 2}) {
        // Representative: c in 0..48, a in 0..2, b in 0..8 -> u = c*27 + a*9 + b
        static uint16_t QADJ[NQ][188];
        static int QDEG[NQ];
        int max_d = 0;
        for (int u = 0; u < NQ; u++) {
            int c1 = u / 27, k1 = u % 27, a1 = k1 / 9, b1 = k1 % 9;
            int x1 = c1 / 7, y1 = c1 % 7;
            int idx = 0;
            for (int v = 0; v < NQ; v++) {
                if (u == v) continue;
                int c2 = v / 27, k2 = v % 27, a2 = k2 / 9, b2 = k2 % 9;
                int x2 = c2 / 7, y2 = c2 % 7;
                if (!c7_cl(x1, x2) || !c7_cl(y1, y2)) continue;
                bool edge = false;
                for (int k = 0; k < 3; k++) {
                    int aa = (a2 + 3 * k) % 9, bb = (b2 + 3 * d_sh * k) % 9;
                    if (h1_cl(a1, aa) && c9_cl(b1, bb)) { edge = true; break; }
                }
                if (edge) QADJ[u][idx++] = (uint16_t)v;
            }
            QDEG[u] = idx;
            if (idx > max_d) max_d = idx;
        }
        Sol best_q;
        int n_tr = 32;
        mutex mtx;
        vector<thread> ths;
        for (int tid = 0; tid < 7; tid++) ths.emplace_back([&, tid]() {
            for (int tr = tid; tr < n_tr; tr += 7) {
                auto rq = plateau_sa<NQ, 188>(QADJ, QDEG, 200000, 0x230000 + d_sh * 4099 + tr * 997, nullptr, nullptr, 1.2, 0.02, 3, 0.07);
                lock_guard<mutex> lk(mtx);
                if (rq.sz > best_q.sz) best_q = std::move(rq);
            }
        });
        for (auto& th : ths) th.join();
        vector<int> lift;
        for (int u : best_q.verts) {
            int c0 = u / 27, k0 = u % 27, a0 = k0 / 9, b0 = k0 % 9;
            for (int k = 0; k < 3; k++) {
                int aa = (a0 + 3 * k) % 9, bb = (b0 + 3 * d_sh * k) % 9;
                lift.push_back(c0 * 81 + aa * 9 + bb);
            }
        }
        sort(lift.begin(), lift.end());
        if (!verify_is<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, lift)) {
            cerr << "BUG: Z_3 quotient lift failed verify_is!\n";
            exit(1);
        }
        Sol s;
        s.sz = (int)lift.size();
        s.tag = "z3_q_d" + to_string(d_sh);
        s.verts = std::move(lift);
        cout << "  [Z_3 quotient d=" << d_sh << " maxd=" << max_d << "] |Q|=" << best_q.sz << " -> |I|=" << s.sz << endl;
        out.push_back(std::move(s));
    }
    return out;
}

// Z_2 quotient? No, 9 is odd, 7 is odd!
// Build 10-IS of C_7^2: {(0,0),(0,5),(1,2),(2,0),(2,5),(3,3),(4,1),(4,6),(5,4),(6,2)}
static vector<int> sample_c72_10is() {
    vector<pair<int,int>> pts = {{0,0},{0,5},{1,2},{2,0},{2,5},{3,3},{4,1},{4,6},{5,4},{6,2}};
    vector<int> v;
    for (auto [x, y] : pts) v.push_back(x * 7 + y);
    return v;
}

// Build product 90-IS in C_7^2 ⊠ K_1: 10-IS(C_7^2) x {(a, a) : a in Z_9}
static vector<int> product_90_is() {
    auto c10 = sample_c72_10is();
    vector<int> v;
    for (int c : c10) for (int a = 0; a < 9; a++) v.push_back(c * 81 + a * 9 + a);
    return v;
}

// Build 21-IS of C_7^2 ⊠ H_1 lift along C_9: b in {0, 2, 4, 6} -> 84-IS!
static vector<int> lift_h1_21_to_k1() {
    vector<int> h21 = {2,45,55,87,97,107,134,142,180,224,225,235,257,267,277,355,365,373,390,400,410};
    vector<int> v;
    for (int b : {0, 2, 4, 6}) {
        for (int u : h21) {
            int c = u / 9, a = u % 9;
            v.push_back(c * 81 + a * 9 + b);
        }
    }
    return v;
}

// Build shifted 21-IS of C_7^2 ⊠ H_1 along C_9: b=0..8 cycling H_1 coords by +1?
// Try b=0 (h21), b=2 (shifted h21), b=4, b=6, b=8 (partial)!
static vector<int> sample_c73_33is() {
    // Standard 33-IS of C_7^3: {(x, y, z) : (x + 2y + 3z) mod 7 in ...} no, known exact construction:
    // Use greedy from fast SA on C_7^3 (343 verts)
    static constexpr int N3 = 343;
    static uint16_t A3[N3][26];
    static int D3[N3];
    for (int u = 0; u < N3; u++) {
        int x1 = u / 49, y1 = (u / 7) % 7, z1 = u % 7, d = 0;
        for (int v = 0; v < N3; v++) {
            if (u == v) continue;
            int x2 = v / 49, y2 = (v / 7) % 7, z2 = v % 7;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && c7_cl(z1, z2)) A3[u][d++] = (uint16_t)v;
        }
        D3[u] = d;
    }
    Sol best;
    for (int tr = 0; tr < 20; tr++) {
        auto r = plateau_sa<N3, 26>(A3, D3, 80000, 0xC73 + tr * 197, nullptr, nullptr, 1.0, 0.02, 3, 0.06);
        if (r.sz > best.sz) best = std::move(r);
        if (best.sz == 33) break;
    }
    return best.verts;
}

static string vec_json(const vector<int>& v) {
    ostringstream o; o << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) o << ","; o << v[i]; }
    o << "]"; return o.str();
}

static vector<int> fiber_hist(const vector<int>& verts, int mod_n) {
    vector<int> m(mod_n, 0);
    for (int u : verts) m[u % mod_n]++;
    return m;
}

static double h_c9_approx(const vector<int>& m) {
    // Lower bound via uniform u_H = (4.36008957/9) * 1_9 (exact for sum(m))
    // Plus simple skewed proxy: max of cyclic shifts / TH
    double s = 0;
    for (int x : m) s += x;
    return s * (4.360089570291663 / 9.0);
}

int main(int argc, char** argv) {
    string out_json = (argc > 1) ? argv[1] : "c72_k1_and_c73_h1_out.json";
    auto t0 = chrono::steady_clock::now();
    init_graphs();
    cout << "Graphs initialized: C_7^2⊠K_1 (" << NV_K1 << ", d=" << MAXD_K1
         << "), C_7^3⊠H_1 (" << NV_C73H1 << ", d=" << MAXD_C73H1
         << "), C_7^2⊠C_9 (" << NV_C72C9 << ", d=" << MAXD_C72C9 << ")" << endl;

    const int n_threads = 7;
    mutex mtx;

    // ===== 1. C_7^2 ⊠ C_9 (441 verts) =====
    cout << "\n=== 1. C_7^2 ⊠ C_9 (441 verts; LB=40, 2-clique UB=45) ===" << endl;
    Sol best_c72c9;
    {
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
            for (int tr = tid; tr < 70; tr += n_threads) {
                auto r = plateau_sa<NV_C72C9, MAXD_C72C9>(ADJ_C72C9, DEG_C72C9, 150000, 0xC72C9 + tr * 1009);
                lock_guard<mutex> lk(mtx);
                if (r.sz > best_c72c9.sz) { best_c72c9 = std::move(r); best_c72c9.tag = "free_sa"; }
            }
        });
        for (auto& th : ths) th.join();
    }
    if (!verify_is<NV_C72C9, MAXD_C72C9>(ADJ_C72C9, DEG_C72C9, best_c72c9.verts)) { cerr << "BAD c72c9\n"; return 1; }
    cout << "  Best C_7^2 ⊠ C_9: |I|=" << best_c72c9.sz << ", m=" << vec_json(fiber_hist(best_c72c9.verts, 9)) << endl;

    // ===== 2. C_7^2 ⊠ K_1 (3,969 verts; proved UB=94!) =====
    cout << "\n=== 2. C_7^2 ⊠ K_1 (3,969 verts; trivial LB=90, proved UB=94) ===" << endl;
    vector<Sol> k1_witnesses;

    // 2a. Structured quotients
    auto z7_sols = hunt_z7_quotients_c72_k1();
    for (auto& s : z7_sols) k1_witnesses.push_back(std::move(s));
    auto z3_sols = hunt_z3_quotients_c72_k1();
    for (auto& s : z3_sols) k1_witnesses.push_back(std::move(s));

    // 2b. Verify product 90-IS and 21-IS lift 84-IS
    auto p90 = product_90_is();
    if (!verify_is<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, p90) || p90.size() != 90) { cerr << "BAD p90\n"; return 1; }
    auto l84 = lift_h1_21_to_k1();
    if (!verify_is<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, l84) || l84.size() != 84) { cerr << "BAD l84\n"; return 1; }
    cout << "  Verified product 90-IS and 21-IS lift 84-IS (0 edges)." << endl;

    // 2c. High-effort warm-started & free plateau SA (hunting >= 91, 92, 93, 94!)
    Sol best_k1_free, best_k1_warm90, best_k1_warm84;
    best_k1_warm90.sz = 90; best_k1_warm90.verts = p90; best_k1_warm90.tag = "product_90";
    best_k1_warm84.sz = 84; best_k1_warm84.verts = l84; best_k1_warm84.tag = "lift_h1_21x4";
    {
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
            // Free SA: 70 trials x 400k steps
            for (int tr = tid; tr < 70; tr += n_threads) {
                auto r = plateau_sa<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, 400000, 0xC7281F00ULL + tr * 7919ULL, nullptr, nullptr, 1.3, 0.02, 3, 0.06);
                lock_guard<mutex> lk(mtx);
                if (r.sz > best_k1_free.sz) { best_k1_free = std::move(r); best_k1_free.tag = "free_sa_400k"; }
            }
            // Warm from product 90-IS: 56 trials x 400k steps (high kick!)
            for (int tr = tid; tr < 56; tr += n_threads) {
                auto r = plateau_sa<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, 400000, 0xC7281A00ULL + tr * 6151ULL, &p90, nullptr, 1.1, 0.02, 4, 0.09);
                lock_guard<mutex> lk(mtx);
                if (r.sz > best_k1_warm90.sz) { best_k1_warm90 = std::move(r); best_k1_warm90.tag = "warm90_sa_400k"; }
            }
            // Warm from lift 84-IS: 35 trials x 300k steps
            for (int tr = tid; tr < 35; tr += n_threads) {
                auto r = plateau_sa<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, 300000, 0xC7281B00ULL + tr * 5233ULL, &l84, nullptr, 1.3, 0.02, 4, 0.08);
                lock_guard<mutex> lk(mtx);
                if (r.sz > best_k1_warm84.sz) { best_k1_warm84 = std::move(r); best_k1_warm84.tag = "warm84_sa_300k"; }
            }
        });
        for (auto& th : ths) th.join();
    }
    // Also warm from best Z_3 quotient!
    Sol best_k1_warm_z3;
    for (auto& zs : z3_sols) {
        if (zs.sz >= 84) {
            best_k1_warm_z3 = zs;
            vector<thread> ths;
            for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
                for (int tr = tid; tr < 28; tr += n_threads) {
                    auto r = plateau_sa<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, 350000, 0xC7281C00ULL + zs.sz * 17 + tr * 3571ULL, &zs.verts, nullptr, 1.2, 0.02, 4, 0.08);
                    lock_guard<mutex> lk(mtx);
                    if (r.sz > best_k1_warm_z3.sz) { best_k1_warm_z3 = std::move(r); best_k1_warm_z3.tag = "warm_z3_sa"; }
                }
            });
            for (auto& th : ths) th.join();
            break;
        }
    }
    for (auto* sp : {&best_k1_free, &best_k1_warm90, &best_k1_warm84}) {
        if (!verify_is<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, sp->verts)) { cerr << "BAD k1\n"; return 1; }
        cout << "  [" << sp->tag << "] |I|=" << sp->sz << endl;
        k1_witnesses.push_back(*sp);
    }
    if (!best_k1_warm_z3.verts.empty()) {
        if (!verify_is<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, best_k1_warm_z3.verts)) { cerr << "BAD k1_wz3\n"; return 1; }
        cout << "  [" << best_k1_warm_z3.tag << "] |I|=" << best_k1_warm_z3.sz << endl;
        k1_witnesses.push_back(best_k1_warm_z3);
    }

    // 2d. Skewed non-uniform K_1 weight hunts! (e.g. putting weight 1.0 on EMB_CB7, or C_9-slice bias, or H_1 bias!)
    vector<int> emb_cb7 = {0, 9, 18, 27, 36, 46, 80};
    vector<double> w_emb(NV_K1, 0.01);
    for (int u = 0; u < NV_K1; u++) {
        int k = u % 81;
        for (int e : emb_cb7) if (k == e) w_emb[u] = 1.0;
    }
    // Also weight by C_9 slice {0,1} boost (non-uniform across C_9!)
    vector<double> w_h1_skew(NV_K1, 0.0);
    for (int u = 0; u < NV_K1; u++) {
        int a = (u % 81) / 9;
        // Boost a in {0, 8} strongly!
        double wa = (a == 0 || a == 8) ? 1.5 : 0.7;
        w_h1_skew[u] = wa;
    }
    // Weight by C_9 fiber bias (2 adjacent vertices in C_9)
    vector<double> w_k1_skew2(NV_K1, 0.0);
    for (int u = 0; u < NV_K1; u++) {
        int a = (u % 81) / 9, b = u % 9;
        w_k1_skew2[u] = (b == 0 || b == 1) ? 1.4 : ((a == b) ? 1.1 : 0.8);
    }
    // Weight by z_cb7 optimal point! (C_7 optimal y on emb_cb7, zero elsewhere!)
    // Exact y* on C_7 for 1_7 is uniform 1/vt(C_7) = 0.3014166 => z_cb7 = 1/(r0*7) = 0.46554868 on emb_cb7!
    vector<double> w_zcb7(NV_K1, 0.0);
    for (int u = 0; u < NV_K1; u++) {
        int k = u % 81;
        for (int e : emb_cb7) if (k == e) w_zcb7[u] = 0.465548679;
    }
    Sol best_w_emb, best_w_h1s, best_w_k1s2, best_w_zcb7;
    {
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
            for (int tr = tid; tr < 28; tr += n_threads) {
                auto r1 = plateau_sa<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, 200000, 0xD10000 + tr * 997, nullptr, w_emb.data(), 0.8, 0.01, 3, 0.06);
                auto r2 = plateau_sa<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, 200000, 0xD20000 + tr * 997, nullptr, w_h1_skew.data(), 0.9, 0.01, 3, 0.06);
                auto r3 = plateau_sa<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, 200000, 0xD30000 + tr * 997, nullptr, w_k1_skew2.data(), 0.9, 0.01, 3, 0.06);
                auto r4 = plateau_sa<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, 200000, 0xD40000 + tr * 997, nullptr, w_zcb7.data(), 0.5, 0.005, 3, 0.06);
                lock_guard<mutex> lk(mtx);
                if (r1.wsum > best_w_emb.wsum) { best_w_emb = std::move(r1); best_w_emb.tag = "skew_emb_cb7"; }
                if (r2.wsum > best_w_h1s.wsum) { best_w_h1s = std::move(r2); best_w_h1s.tag = "skew_h1_08"; }
                if (r3.wsum > best_w_k1s2.wsum) { best_w_k1s2 = std::move(r3); best_w_k1s2.tag = "skew_c9_01"; }
                if (r4.wsum > best_w_zcb7.wsum) { best_w_zcb7 = std::move(r4); best_w_zcb7.tag = "skew_zcb7"; }
            }
        });
        for (auto& th : ths) th.join();
    }
    for (auto* sp : {&best_w_emb, &best_w_h1s, &best_w_k1s2, &best_w_zcb7}) {
        if (!verify_is<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, sp->verts)) { cerr << "BAD k1 skew\n"; return 1; }
        cout << "  [" << sp->tag << "] |I|=" << sp->sz << " wsum=" << fixed << setprecision(6) << sp->wsum << endl;
        k1_witnesses.push_back(*sp);
    }

    // ===== 3. C_7^3 ⊠ H_1 (3,087 verts; trivial LB=66, 4-clique UB=74, u_H threshold=72!) =====
    cout << "\n=== 3. C_7^3 ⊠ H_1 (3,087 verts; LB=66, 4-clique UB=74, u_H threshold=72) ===" << endl;
    auto c33 = sample_c73_33is();
    cout << "  Sample C_7^3 IS size: " << c33.size() << endl;
    vector<int> p66;
    for (int c : c33) { p66.push_back(c * 9 + 0); p66.push_back(c * 9 + 1); }
    if (!verify_is<NV_C73H1, MAXD_C73H1>(ADJ_C73H1, DEG_C73H1, p66)) { cerr << "BAD p66\n"; return 1; }

    vector<Sol> c73h1_witnesses;
    Sol best_c73h1_free, best_c73h1_warm66;
    best_c73h1_warm66.sz = (int)p66.size(); best_c73h1_warm66.verts = p66; best_c73h1_warm66.tag = "product_66";
    // Also skewed weight targeting h_{TH(C_9)}(m) (e.g. Chunk 12's y* on C_9!)
    double y_c9_skew[9] = {0.58383791, 0.40643220, 0.51311833, 0.41906895, 0.49208652, 0.50459717, 0.40709394, 0.58350531, 0.40649260};
    vector<double> w_c73_y(NV_C73H1);
    for (int u = 0; u < NV_C73H1; u++) w_c73_y[u] = y_c9_skew[u % 9];
    // Extreme skew: boost {0, 1} fibers!
    vector<double> w_c73_01(NV_C73H1);
    for (int u = 0; u < NV_C73H1; u++) { int h = u % 9; w_c73_01[u] = (h == 0 || h == 1) ? 1.5 : 0.7; }
    // Extreme skew: boost {0, 4, 8}? No, in H_1 {0,1} are non-adj; {0,1,2} has 0-2 edge.
    Sol best_c73h1_wy, best_c73h1_w01;
    {
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
            for (int tr = tid; tr < 70; tr += n_threads) {
                auto r = plateau_sa<NV_C73H1, MAXD_C73H1>(ADJ_C73H1, DEG_C73H1, 400000, 0xC73A0000ULL + tr * 7919ULL, nullptr, nullptr, 1.3, 0.02, 3, 0.06);
                lock_guard<mutex> lk(mtx);
                if (r.sz > best_c73h1_free.sz) { best_c73h1_free = std::move(r); best_c73h1_free.tag = "free_sa_400k"; }
            }
            for (int tr = tid; tr < 42; tr += n_threads) {
                auto r = plateau_sa<NV_C73H1, MAXD_C73H1>(ADJ_C73H1, DEG_C73H1, 400000, 0xC73B0000ULL + tr * 6151ULL, &p66, nullptr, 1.2, 0.02, 4, 0.09);
                lock_guard<mutex> lk(mtx);
                if (r.sz > best_c73h1_warm66.sz) { best_c73h1_warm66 = std::move(r); best_c73h1_warm66.tag = "warm66_sa_400k"; }
            }
            for (int tr = tid; tr < 28; tr += n_threads) {
                auto ry = plateau_sa<NV_C73H1, MAXD_C73H1>(ADJ_C73H1, DEG_C73H1, 300000, 0xC73C0000ULL + tr * 4099ULL, nullptr, w_c73_y.data(), 0.7, 0.01, 3, 0.06);
                auto r01 = plateau_sa<NV_C73H1, MAXD_C73H1>(ADJ_C73H1, DEG_C73H1, 300000, 0xC73D0000ULL + tr * 4099ULL, nullptr, w_c73_01.data(), 0.9, 0.01, 3, 0.06);
                lock_guard<mutex> lk(mtx);
                if (ry.wsum > best_c73h1_wy.wsum) { best_c73h1_wy = std::move(ry); best_c73h1_wy.tag = "skew_y_c9"; }
                if (r01.wsum > best_c73h1_w01.wsum) { best_c73h1_w01 = std::move(r01); best_c73h1_w01.tag = "skew_h01"; }
            }
        });
        for (auto& th : ths) th.join();
    }
    for (auto* sp : {&best_c73h1_free, &best_c73h1_warm66, &best_c73h1_wy, &best_c73h1_w01}) {
        if (!verify_is<NV_C73H1, MAXD_C73H1>(ADJ_C73H1, DEG_C73H1, sp->verts)) { cerr << "BAD c73h1\n"; return 1; }
        auto m = fiber_hist(sp->verts, 9);
        cout << "  [" << sp->tag << "] |I|=" << sp->sz << " m=" << vec_json(m)
             << " h_unif_lb=" << fixed << setprecision(4) << h_c9_approx(m) << endl;
        c73h1_witnesses.push_back(*sp);
    }

    // ===== Save JSON =====
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf(out_json);
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n";
    jf << "  \"best_c72_c9\": {\"tag\": \"" << best_c72c9.tag << "\", \"size\": " << best_c72c9.sz
       << ", \"m\": " << vec_json(fiber_hist(best_c72c9.verts, 9))
       << ", \"verts\": " << vec_json(best_c72c9.verts) << "},\n";
    jf << "  \"c72_k1_witnesses\": [\n";
    for (size_t i = 0; i < k1_witnesses.size(); i++) {
        auto& s = k1_witnesses[i];
        jf << "    {\"tag\": \"" << s.tag << "\", \"size\": " << s.sz
           << ", \"wsum\": " << setprecision(10) << s.wsum
           << ", \"verts\": " << vec_json(s.verts) << "}"
           << (i + 1 < k1_witnesses.size() ? "," : "") << "\n";
    }
    jf << "  ],\n  \"c73_h1_witnesses\": [\n";
    for (size_t i = 0; i < c73h1_witnesses.size(); i++) {
        auto& s = c73h1_witnesses[i];
        jf << "    {\"tag\": \"" << s.tag << "\", \"size\": " << s.sz
           << ", \"wsum\": " << setprecision(10) << s.wsum
           << ", \"m\": " << vec_json(fiber_hist(s.verts, 9))
           << ", \"verts\": " << vec_json(s.verts) << "}"
           << (i + 1 < c73h1_witnesses.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    cout << "\nSaved " << out_json << " in " << el << " s" << endl;
    return 0;
}
