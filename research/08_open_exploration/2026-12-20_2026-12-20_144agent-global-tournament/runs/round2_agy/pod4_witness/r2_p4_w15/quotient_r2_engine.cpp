// quotient_r2_engine.cpp — High-speed C++17 -O3 engine for d=8 |H|=49 and |H|=7
// full-support coset-quotient optimization:
//   1. Exact d=4 (|Q|=343) and d=5 (|Q|=2401) |H|=7 solvers
//   2. Mode A: Targeted IS-mode SA (conf==1 plateau/improving, conf==2 release, LNS, slice break)
//   3. Mode B: K-fixed Min-Conflicts / Tabu-SA with L2-streaming contiguous conf[] window scan
//   4. Systematic irreducible H_49 landscape scanner (all nproj>=3 partitions)
//   5. Symmetry-breaking H_7 solver warm-started from H_49 witnesses
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static constexpr int D = 8;
static constexpr int N3 = 343;      // 7^3 (d=4 |H|=7)
static constexpr int N4 = 2401;     // 7^4 (d=5 |H|=7)
static constexpr int N6 = 117649;   // 7^6 (d=8 |H|=49)
static constexpr int N7 = 823543;   // 7^7 (d=8 |H|=7)
static constexpr int INV7[7] = {0, 1, 4, 5, 2, 3, 6};
static constexpr int POW7[8] = {1, 7, 49, 343, 2401, 16807, 117649, 823543};

inline int mod7(int x) {
    int r = x % 7;
    return r < 0 ? r + 7 : r;
}

static uint16_t add3[343][343];
static int add3_x343[343][343];
static uint16_t add2_x343[49][49];
static int add2_x16807[49][49];
static uint16_t add4[2401][7];  // not needed, use add3 + 1 digit
static uint8_t add1[7][7];

void init_tables() {
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            add1[a][b] = (uint8_t)((a + b) % 7);

    uint8_t d3[343][3];
    for (int x = 0; x < 343; ++x) {
        int t = x;
        for (int j = 0; j < 3; ++j) { d3[x][j] = (uint8_t)(t % 7); t /= 7; }
    }
    for (int a = 0; a < 343; ++a) {
        for (int b = 0; b < 343; ++b) {
            int s = 0;
            for (int j = 0; j < 3; ++j) {
                int c = d3[a][j] + d3[b][j];
                if (c >= 7) c -= 7;
                s += c * POW7[j];
            }
            add3[a][b] = (uint16_t)s;
            add3_x343[a][b] = s * 343;
        }
    }
    uint8_t d2[49][2];
    for (int x = 0; x < 49; ++x) {
        d2[x][0] = (uint8_t)(x % 7);
        d2[x][1] = (uint8_t)(x / 7);
    }
    for (int a = 0; a < 49; ++a) {
        for (int b = 0; b < 49; ++b) {
            int c0 = d2[a][0] + d2[b][0]; if (c0 >= 7) c0 -= 7;
            int c1 = d2[a][1] + d2[b][1]; if (c1 >= 7) c1 -= 7;
            int s = c0 + 7 * c1;
            add2_x343[a][b] = (uint16_t)(s * 343);
            add2_x16807[a][b] = s * 16807;
        }
    }
}

pair<int, int> support_and_nproj(const array<int, D>& v1, const array<int, D>& v2) {
    int fs = 1;
    uint8_t seen_p[8] = {0};
    for (int j = 0; j < D; ++j) {
        int a = mod7(v1[j]), b = mod7(v2[j]);
        if (a == 0 && b == 0) fs = 0;
        else {
            int p = (a == 0) ? 7 : (b * INV7[a]) % 7;
            seen_p[p] = 1;
        }
    }
    int nproj = 0;
    for (int i = 0; i < 8; ++i) nproj += seen_p[i];
    return {fs, nproj};
}

vector<int> line_weights_h49(const array<int, D>& v1, const array<int, D>& v2) {
    static const int coef[8][2] = {{1,0},{0,1},{1,1},{1,2},{1,3},{1,4},{1,5},{1,6}};
    vector<int> ws;
    for (int k = 0; k < 8; ++k) {
        int w = 0;
        for (int j = 0; j < D; ++j)
            if ((coef[k][0] * v1[j] + coef[k][1] * v2[j]) % 7 != 0) w++;
        ws.push_back(w);
    }
    sort(ws.begin(), ws.end());
    return ws;
}

bool build_parity_h49(const array<int, D>& v1, const array<int, D>& v2,
                      int P[6][D], int free_cols[6], int piv[2]) {
    int M[2][D];
    for (int j = 0; j < D; ++j) { M[0][j] = mod7(v1[j]); M[1][j] = mod7(v2[j]); }
    piv[0] = piv[1] = -1;
    int r = 0;
    for (int c = 0; c < D && r < 2; ++c) {
        int found = -1;
        for (int i = r; i < 2; ++i) if (M[i][c] != 0) { found = i; break; }
        if (found == -1) continue;
        if (found != r) for (int j = 0; j < D; ++j) swap(M[r][j], M[found][j]);
        int iv = INV7[M[r][c]];
        for (int j = 0; j < D; ++j) M[r][j] = (M[r][j] * iv) % 7;
        for (int i = 0; i < 2; ++i) {
            if (i != r && M[i][c] != 0) {
                int fac = M[i][c];
                for (int j = 0; j < D; ++j) M[i][j] = mod7(M[i][j] - fac * M[r][j]);
            }
        }
        piv[r++] = c;
    }
    if (r < 2) return false;
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            if (a == 0 && b == 0) continue;
            bool in_b1 = true;
            for (int j = 0; j < D; ++j) {
                int val = (a * M[0][j] + b * M[1][j]) % 7;
                if (val > 1 && val < 6) { in_b1 = false; break; }
            }
            if (in_b1) return false;
        }
    }
    int nf = 0;
    for (int c = 0; c < D; ++c) if (c != piv[0] && c != piv[1]) free_cols[nf++] = c;
    for (int i = 0; i < 6; ++i) {
        int fc = free_cols[i];
        for (int j = 0; j < D; ++j) P[i][j] = 0;
        P[i][fc] = 1;
        P[i][piv[0]] = mod7(-M[0][fc]);
        P[i][piv[1]] = mod7(-M[1][fc]);
    }
    return true;
}

bool build_parity_h7(const array<int, D>& v, int P[7][D], int free_cols[7], int& piv) {
    piv = -1;
    int m[D];
    for (int j = 0; j < D; ++j) {
        m[j] = mod7(v[j]);
        if (m[j] != 0 && piv == -1) piv = j;
    }
    if (piv == -1) return false;
    int iv = INV7[m[piv]];
    for (int j = 0; j < D; ++j) m[j] = (m[j] * iv) % 7;
    for (int a = 1; a < 7; ++a) {
        bool in_b1 = true;
        for (int j = 0; j < D; ++j) {
            int val = (a * m[j]) % 7;
            if (val > 1 && val < 6) { in_b1 = false; break; }
        }
        if (in_b1) return false;
    }
    int nf = 0;
    for (int c = 0; c < D; ++c) if (c != piv) free_cols[nf++] = c;
    for (int i = 0; i < 7; ++i) {
        int fc = free_cols[i];
        for (int j = 0; j < D; ++j) P[i][j] = 0;
        P[i][fc] = 1;
        P[i][piv] = mod7(-m[fc]);
    }
    return true;
}

vector<int> build_offsets_h49(const int P[6][D]) {
    vector<uint8_t> seen(N6, 0);
    vector<int> offs;
    offs.reserve(6560);
    int8_t b[D];
    for (int mask = 0; mask < 6561; ++mask) {
        int tmp = mask;
        bool nz = false;
        for (int j = 0; j < D; ++j) {
            int t = tmp % 3; tmp /= 3;
            b[j] = (int8_t)(t - 1);
            if (b[j] != 0) nz = true;
        }
        if (!nz) continue;
        int id = 0;
        for (int i = 0; i < 6; ++i) {
            int s = 0;
            for (int j = 0; j < D; ++j) s += P[i][j] * b[j];
            int r = s % 7; if (r < 0) r += 7;
            id += r * POW7[i];
        }
        if (id != 0 && !seen[id]) { seen[id] = 1; offs.push_back(id); }
    }
    sort(offs.begin(), offs.end());
    return offs;
}

vector<int> build_offsets_h7(const int P[7][D]) {
    vector<uint8_t> seen(N7, 0);
    vector<int> offs;
    offs.reserve(6560);
    int8_t b[D];
    for (int mask = 0; mask < 6561; ++mask) {
        int tmp = mask;
        bool nz = false;
        for (int j = 0; j < D; ++j) {
            int t = tmp % 3; tmp /= 3;
            b[j] = (int8_t)(t - 1);
            if (b[j] != 0) nz = true;
        }
        if (!nz) continue;
        int id = 0;
        for (int i = 0; i < 7; ++i) {
            int s = 0;
            for (int j = 0; j < D; ++j) s += P[i][j] * b[j];
            int r = s % 7; if (r < 0) r += 7;
            id += r * POW7[i];
        }
        if (id != 0 && !seen[id]) { seen[id] = 1; offs.push_back(id); }
    }
    sort(offs.begin(), offs.end());
    return offs;
}

struct Offs6 {
    int deg;
    vector<uint16_t> lo, hi;
    explicit Offs6(const vector<int>& offs) : deg((int)offs.size()), lo(deg), hi(deg) {
        for (int k = 0; k < deg; ++k) {
            lo[k] = (uint16_t)(offs[k] % 343);
            hi[k] = (uint16_t)(offs[k] / 343);
        }
    }
};

struct Offs7 {
    int deg;
    vector<uint16_t> o0;
    vector<uint8_t> o1, o2;
    explicit Offs7(const vector<int>& offs) : deg((int)offs.size()), o0(deg), o1(deg), o2(deg) {
        for (int k = 0; k < deg; ++k) {
            int x = offs[k];
            o0[k] = (uint16_t)(x % 343);
            int q = x / 343;
            o1[k] = (uint8_t)(q % 49);
            o2[k] = (uint8_t)(q / 49);
        }
    }
};

// Fast exact d-dim |H|=7 quotient solver (d=3, 4, 5)
vector<int> build_offsets_ddim_h7(const vector<int>& v) {
    int d = (int)v.size();
    int piv = -1;
    for (int j = 0; j < d; ++j) if (mod7(v[j]) != 0) { piv = j; break; }
    int iv = INV7[mod7(v[piv])];
    vector<int> m(d);
    for (int j = 0; j < d; ++j) m[j] = (mod7(v[j]) * iv) % 7;
    vector<int> fcs;
    for (int j = 0; j < d; ++j) if (j != piv) fcs.push_back(j);
    int N = POW7[d - 1];
    vector<uint8_t> seen(N, 0);
    vector<int> offs;
    int max_mask = 1;
    for (int j = 0; j < d; ++j) max_mask *= 3;
    vector<int> b(d);
    for (int mask = 0; mask < max_mask; ++mask) {
        int t = mask; bool nz = false;
        for (int j = 0; j < d; ++j) { b[j] = (t % 3) - 1; t /= 3; if (b[j]) nz = true; }
        if (!nz) continue;
        int id = 0;
        for (int i = 0; i < d - 1; ++i) {
            int fc = fcs[i];
            int r = mod7(b[fc] - m[fc] * b[piv]);
            id += r * POW7[i];
        }
        if (id != 0 && !seen[id]) { seen[id] = 1; offs.push_back(id); }
    }
    sort(offs.begin(), offs.end());
    return offs;
}

vector<int> solve_ddim_h7(const vector<int>& v, double time_sec, uint64_t seed) {
    int d = (int)v.size();
    int N = POW7[d - 1];
    auto offs = build_offsets_ddim_h7(v);
    int deg = (int)offs.size();
    // precompute coordinate addition table for d-1 <= 4
    vector<array<uint8_t, 4>> coords(N);
    for (int x = 0; x < N; ++x) {
        int t = x;
        for (int j = 0; j < d - 1; ++j) { coords[x][j] = (uint8_t)(t % 7); t /= 7; }
    }
    vector<array<uint8_t, 4>> ocoords(deg);
    for (int k = 0; k < deg; ++k) {
        int t = offs[k];
        for (int j = 0; j < d - 1; ++j) { ocoords[k][j] = (uint8_t)(t % 7); t /= 7; }
    }
    // flat neighbor table if small enough (d<=5 -> N<=2401, deg<=242 -> 580K ints = 2.3MB)
    vector<int> adj(N * deg);
    for (int u = 0; u < N; ++u) {
        int base = u * deg;
        for (int k = 0; k < deg; ++k) {
            int id = 0;
            for (int j = 0; j < d - 1; ++j)
                id += add1[coords[u][j]][ocoords[k][j]] * POW7[j];
            adj[base + k] = id;
        }
    }
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    vector<uint8_t> in_set(N, 0);
    vector<uint16_t> conf(N, 0);
    vector<int> cur, pos(N, -1), best_set;
    auto add_v = [&](int u) {
        in_set[u] = 1; pos[u] = (int)cur.size(); cur.push_back(u);
        const int* row = adj.data() + u * deg;
        for (int k = 0; k < deg; ++k) conf[row[k]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0; int p = pos[u]; int last = cur.back();
        cur[p] = last; pos[last] = p; cur.pop_back(); pos[u] = -1;
        const int* row = adj.data() + u * deg;
        for (int k = 0; k < deg; ++k) conf[row[k]]--;
    };
    auto clear_all = [&]() {
        cur.clear(); fill(in_set.begin(), in_set.end(), 0);
        fill(conf.begin(), conf.end(), 0); fill(pos.begin(), pos.end(), -1);
    };
    vector<int> free_l;
    auto greedy = [&]() {
        free_l.clear();
        for (int x = 0; x < N; ++x) if (!in_set[x] && conf[x] == 0) free_l.push_back(x);
        shuffle(free_l.begin(), free_l.end(), rng);
        for (int x : free_l) if (!in_set[x] && conf[x] == 0) add_v(x);
    };
    for (int r = 0; r < 10; ++r) {
        clear_all(); add_v((int)(rng() % N)); greedy();
        if (cur.size() > best_set.size()) best_set = cur;
    }
    clear_all();
    for (int x : best_set) add_v(x);
    auto t0 = chrono::steady_clock::now();
    vector<int> rem, add, cand;
    int iter = 0, stag = 0;
    while (true) {
        iter++;
        if ((iter & 255) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= time_sec) break;
        int old_sz = (int)cur.size();
        rem.clear(); add.clear(); cand.clear();
        double T = 1.0 * pow(0.05, (double)(iter % 2000) / 2000.0);
        if ((iter & 1) == 0 && old_sz >= 1) {
            // Find a conf==1 neighbor by scanning random window
            int st = (int)(rng() % N);
            int nb = -1;
            for (int t = 0; t < min(N, 256); ++t) {
                int z = st + t; if (z >= N) z -= N;
                if (!in_set[z] && conf[z] == 1) { nb = z; break; }
            }
            if (nb != -1) {
                const int* row = adj.data() + nb * deg;
                int u = -1;
                for (int k = 0; k < deg; ++k) if (in_set[row[k]]) { u = row[k]; break; }
                if (u != -1) {
                    rem.push_back(u); rem_v(u);
                    const int* ru = adj.data() + u * deg;
                    for (int k = 0; k < deg; ++k) {
                        int z = ru[k]; if (!in_set[z] && conf[z] == 0) cand.push_back(z);
                    }
                    shuffle(cand.begin(), cand.end(), rng);
                    for (int z : cand) if (!in_set[z] && conf[z] == 0) { add_v(z); add.push_back(z); }
                }
            }
        }
        if (rem.empty() && old_sz >= 1) {
            int u = cur[rng() % cur.size()];
            rem.push_back(u); rem_v(u);
            const int* ru = adj.data() + u * deg;
            for (int k = 0; k < deg; ++k) {
                int z = ru[k]; if (!in_set[z] && conf[z] == 0) cand.push_back(z);
            }
            shuffle(cand.begin(), cand.end(), rng);
            for (int z : cand) if (!in_set[z] && conf[z] == 0) { add_v(z); add.push_back(z); }
        }
        int delta = (int)cur.size() - old_sz;
        if (delta > 0) { stag = 0; if (cur.size() > best_set.size()) best_set = cur; }
        else if (delta == 0 || u01(rng) < exp((double)delta / T)) { stag++; }
        else { for (int z : add) rem_v(z); for (int z : rem) add_v(z); stag++; }
        if (stag >= 600) {
            stag = 0;
            int kk = 2 + (int)(rng() % 4);
            for (int r = 0; r < kk && !cur.empty(); ++r) rem_v(cur[rng() % cur.size()]);
            greedy();
            if (cur.size() > best_set.size()) best_set = cur;
        }
    }
    return best_set;
}

// Lift a product I1 x I2 into Z_7^6 coset indices for decomposable 4+4 H_49
// H_49 = <v1=(u1,0), v2=(0,u2)> where piv0 in 0..3 and piv1 in 4..7
vector<int> build_product_warm_4p4(const array<int, D>& v1, const array<int, D>& v2,
                                   const vector<int>& I1, const vector<int>& I2,
                                   const int free_cols[6]) {
    int piv0 = -1, piv1 = -1;
    for (int j = 0; j < 4; ++j) if (v1[j] != 0) { piv0 = j; break; }
    for (int j = 4; j < 8; ++j) if (v2[j] != 0) { piv1 = j; break; }
    vector<int> fc1, fc2;
    for (int j = 0; j < 4; ++j) if (j != piv0) fc1.push_back(j);
    for (int j = 4; j < 8; ++j) if (j != piv1) fc2.push_back(j);
    int fc_pos[8]; for (int j = 0; j < 8; ++j) fc_pos[j] = -1;
    for (int i = 0; i < 6; ++i) fc_pos[free_cols[i]] = i;

    vector<int> warm;
    warm.reserve(I1.size() * I2.size());
    for (int a : I1) {
        int coords[8] = {0};
        int t = a;
        for (int i = 0; i < 3; ++i) { coords[fc1[i]] = t % 7; t /= 7; }
        for (int b : I2) {
            int tb = b;
            for (int i = 0; i < 3; ++i) { coords[fc2[i]] = tb % 7; tb /= 7; }
            int id = 0;
            for (int i = 0; i < 6; ++i) id += coords[free_cols[i]] * POW7[i];
            warm.push_back(id);
        }
    }
    return warm;
}

// Project an H_49 coset set into an H_7 = <v> quotient inside Z_7^7
vector<int> lift_h49_to_h7(const array<int, D>& v1, const array<int, D>& v2,
                           const int fc49[6], const vector<int>& cs49,
                           const array<int, D>& hv, const int fc7[7]) {
    // Verify hv in span(v1, v2) is already guaranteed by caller
    vector<uint8_t> seen(N7, 0);
    vector<int> out;
    out.reserve(cs49.size() * 7);
    for (int cid : cs49) {
        int x[8] = {0};
        int t = cid;
        for (int i = 0; i < 6; ++i) { x[fc49[i]] = t % 7; t /= 7; }
        // Find a vector w in H_49 independent of hv; try v1 and v2
        for (int c = 0; c < 7; ++c) {
            int y[8];
            for (int j = 0; j < 8; ++j) y[j] = (x[j] + c * v1[j]) % 7;
            // mod hv: compute canonical free-col coordinates
            int piv = -1;
            for (int j = 0; j < 8; ++j) if (hv[j] != 0) { piv = j; break; }
            int iv = INV7[hv[piv]];
            int mul = (y[piv] * iv) % 7;
            int id = 0;
            for (int i = 0; i < 7; ++i) {
                int fc = fc7[i];
                int r = mod7(y[fc] - mul * hv[fc]);
                id += r * POW7[i];
            }
            if (!seen[id]) { seen[id] = 1; out.push_back(id); }
        }
    }
    if (out.size() < cs49.size() * 7) {
        // v1 was a multiple of hv; use v2
        fill(seen.begin(), seen.end(), 0);
        out.clear();
        for (int cid : cs49) {
            int x[8] = {0};
            int t = cid;
            for (int i = 0; i < 6; ++i) { x[fc49[i]] = t % 7; t /= 7; }
            for (int c = 0; c < 7; ++c) {
                int y[8];
                for (int j = 0; j < 8; ++j) y[j] = (x[j] + c * v2[j]) % 7;
                int piv = -1;
                for (int j = 0; j < 8; ++j) if (hv[j] != 0) { piv = j; break; }
                int iv = INV7[hv[piv]];
                int mul = (y[piv] * iv) % 7;
                int id = 0;
                for (int i = 0; i < 7; ++i) {
                    int fc = fc7[i];
                    int r = mod7(y[fc] - mul * hv[fc]);
                    id += r * POW7[i];
                }
                if (!seen[id]) { seen[id] = 1; out.push_back(id); }
            }
        }
    }
    return out;
}

// =========================================================================
// HYBRID HIGH-PERFORMANCE SOLVER FOR Z_7^6 (|H|=49, N=117,649)
// Combines:
//   - Mode A: Targeted IS-mode SA (conf==1 plateau/improving, conf==2 release, LNS)
//   - Mode B: K-fixed Min-Conflicts Tabu-SA with fast contiguous conf[] scan!
// =========================================================================
struct SearchResult {
    vector<int> best_set;
    int greedy_best = 0;
    int is_iters = 0;
    int kfix_iters = 0;
    int kfix_hits = 0;
};

// Check exact 0 conflicts of a set in Offs6
int verify_set_h49(const Offs6& O, const vector<int>& s) {
    vector<uint8_t> in_s(N6, 0);
    for (int u : s) {
        if (in_s[u]) return -1;
        in_s[u] = 1;
    }
    int conf = 0;
    for (int u : s) {
        const int* hr = add3_x343[u / 343];
        const uint16_t* lr = add3[u % 343];
        for (int k = 0; k < O.deg; ++k)
            if (in_s[hr[O.hi[k]] + lr[O.lo[k]]]) conf++;
    }
    return conf / 2;
}

int verify_set_h7(const Offs7& O, const vector<int>& s) {
    vector<uint8_t> in_s(N7, 0);
    for (int u : s) {
        if (in_s[u]) return -1;
        in_s[u] = 1;
    }
    int conf = 0;
    for (int u : s) {
        int q = u / 343;
        const uint16_t* r0 = add3[u % 343];
        const uint16_t* r1 = add2_x343[q % 49];
        const int* r2 = add2_x16807[q / 49];
        for (int k = 0; k < O.deg; ++k)
            if (in_s[r0[O.o0[k]] + r1[O.o1[k]] + r2[O.o2[k]]]) conf++;
    }
    return conf / 2;
}

SearchResult hybrid_solve_h49(const Offs6& O, const vector<int>* warm,
                              uint64_t seed, double is_sec, double kfix_sec,
                              int greedy_restarts = 8, int win_len = 4096) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    vector<uint8_t> in_set(N6, 0);
    vector<uint16_t> conf(N6, 0);
    vector<int> cur, pos(N6, -1);
    cur.reserve(512);
    const int deg = O.deg;
    const uint16_t* ohi = O.hi.data();
    const uint16_t* olo = O.lo.data();

    auto add_v = [&](int u) {
        in_set[u] = 1; pos[u] = (int)cur.size(); cur.push_back(u);
        const int* hr = add3_x343[u / 343];
        const uint16_t* lr = add3[u % 343];
        for (int k = 0; k < deg; ++k) conf[hr[ohi[k]] + lr[olo[k]]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0; int p = pos[u]; int last = cur.back();
        cur[p] = last; pos[last] = p; cur.pop_back(); pos[u] = -1;
        const int* hr = add3_x343[u / 343];
        const uint16_t* lr = add3[u % 343];
        for (int k = 0; k < deg; ++k) conf[hr[ohi[k]] + lr[olo[k]]]--;
    };
    auto clear_all = [&]() {
        cur.clear(); fill(in_set.begin(), in_set.end(), 0);
        fill(conf.begin(), conf.end(), 0); fill(pos.begin(), pos.end(), -1);
    };
    vector<int> free_l; free_l.reserve(8192);
    auto greedy_fill = [&]() {
        free_l.clear();
        for (int v = 0; v < N6; ++v) if (!in_set[v] && conf[v] == 0) free_l.push_back(v);
        shuffle(free_l.begin(), free_l.end(), rng);
        for (int v : free_l) if (!in_set[v] && conf[v] == 0) add_v(v);
    };

    SearchResult res;
    if (warm == nullptr) {
        for (int r = 0; r < greedy_restarts; ++r) {
            clear_all(); add_v((int)(rng() % N6)); greedy_fill();
            int sz = (int)cur.size();
            if (sz > res.greedy_best) { res.greedy_best = sz; res.best_set = cur; }
        }
        clear_all();
        for (int v : res.best_set) add_v(v);
    } else {
        for (int v : *warm) add_v(v);
        greedy_fill();
        res.greedy_best = (int)cur.size();
        res.best_set = cur;
    }

    // ---- Phase 1: Targeted IS-Mode SA ----
    if (is_sec > 0.0) {
        auto t0 = chrono::steady_clock::now();
        vector<int> cand, added, removed;
        cand.reserve(512); added.reserve(64); removed.reserve(16);
        int iter = 0, stag = 0;
        while (true) {
            iter++;
            if ((iter & 127) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= is_sec) break;
            if (cur.empty()) { greedy_fill(); continue; }
            double T = 1.0 * pow(0.04 / 1.0, (double)(iter % 3000) / 3000.0);
            int old_sz = (int)cur.size();
            removed.clear(); added.clear(); cand.clear();

            int mode = iter & 7;
            if (mode <= 3) {
                // Targeted conf==1 plateau/improving move via fast contiguous scan!
                int st = (int)(rng() % N6);
                int nb = -1;
                for (int t = 0; t < 512; ++t) {
                    int z = st + t; if (z >= N6) z -= N6;
                    if (!in_set[z] && conf[z] == 1) { nb = z; break; }
                }
                if (nb != -1) {
                    const int* hr = add3_x343[nb / 343];
                    const uint16_t* lr = add3[nb % 343];
                    int u = -1;
                    for (int k = 0; k < deg; ++k) {
                        int z = hr[ohi[k]] + lr[olo[k]];
                        if (in_set[z]) { u = z; break; }
                    }
                    if (u != -1) {
                        removed.push_back(u); rem_v(u);
                        cand.push_back(nb);
                        const int* hru = add3_x343[u / 343];
                        const uint16_t* lru = add3[u % 343];
                        for (int k = 0; k < deg; ++k) {
                            int z = hru[ohi[k]] + lru[olo[k]];
                            if (!in_set[z] && conf[z] == 0 && z != nb) cand.push_back(z);
                        }
                        if (cand.size() > 1) {
                            if (rng() & 1) shuffle(cand.begin() + 1, cand.end(), rng);
                            else shuffle(cand.begin(), cand.end(), rng);
                        }
                        for (int z : cand) if (!in_set[z] && conf[z] == 0) { add_v(z); added.push_back(z); }
                    }
                }
            } else if (mode <= 5 && old_sz >= 2) {
                // Targeted conf==2 2-blocker release via fast contiguous scan!
                int st = (int)(rng() % N6);
                int nb = -1;
                for (int t = 0; t < 512; ++t) {
                    int z = st + t; if (z >= N6) z -= N6;
                    if (!in_set[z] && conf[z] == 2) { nb = z; break; }
                }
                if (nb != -1) {
                    const int* hr = add3_x343[nb / 343];
                    const uint16_t* lr = add3[nb % 343];
                    int u = -1, w = -1;
                    for (int k = 0; k < deg; ++k) {
                        int z = hr[ohi[k]] + lr[olo[k]];
                        if (in_set[z]) {
                            if (u == -1) u = z;
                            else { w = z; break; }
                        }
                    }
                    if (u != -1 && w != -1) {
                        removed.push_back(u); rem_v(u);
                        removed.push_back(w); rem_v(w);
                        cand.push_back(nb);
                        for (int ru : removed) {
                            const int* hru = add3_x343[ru / 343];
                            const uint16_t* lru = add3[ru % 343];
                            for (int k = 0; k < deg; ++k) {
                                int z = hru[ohi[k]] + lru[olo[k]];
                                if (!in_set[z] && conf[z] == 0 && z != nb) cand.push_back(z);
                            }
                        }
                        if (cand.size() > 1) {
                            if (rng() & 1) shuffle(cand.begin() + 1, cand.end(), rng);
                            else shuffle(cand.begin(), cand.end(), rng);
                        }
                        for (int z : cand) if (!in_set[z] && conf[z] == 0) { add_v(z); added.push_back(z); }
                    }
                }
            }
            if (removed.empty()) {
                int u = cur[rng() % cur.size()];
                removed.push_back(u); rem_v(u);
                const int* hru = add3_x343[u / 343];
                const uint16_t* lru = add3[u % 343];
                for (int k = 0; k < deg; ++k) {
                    int z = hru[ohi[k]] + lru[olo[k]];
                    if (!in_set[z] && conf[z] == 0) cand.push_back(z);
                }
                shuffle(cand.begin(), cand.end(), rng);
                for (int z : cand) if (!in_set[z] && conf[z] == 0) { add_v(z); added.push_back(z); }
            }
            int delta = (int)cur.size() - old_sz;
            if (delta > 0) {
                stag = 0;
                if (cur.size() > res.best_set.size()) res.best_set = cur;
            } else if (delta == 0) {
                stag++;
            } else if (u01(rng) < exp((double)delta / T)) {
                stag++;
            } else {
                for (int z : added) rem_v(z);
                for (int ru : removed) add_v(ru);
                stag++;
            }
            if (stag >= 1200) {
                stag = 0;
                int kk = 4 + (int)(rng() % 10);
                if (kk >= (int)cur.size()) kk = 2;
                for (int r = 0; r < kk; ++r) rem_v(cur[rng() % cur.size()]);
                greedy_fill();
                if (cur.size() > res.best_set.size()) res.best_set = cur;
                // Occasionally jump back near best_set
                if ((rng() % 4) == 0 && cur.size() + 6 < res.best_set.size()) {
                    clear_all();
                    for (int v : res.best_set) add_v(v);
                    int kk2 = 5 + (int)(rng() % 8);
                    for (int r = 0; r < kk2 && !cur.empty(); ++r) rem_v(cur[rng() % cur.size()]);
                    greedy_fill();
                    if (cur.size() > res.best_set.size()) res.best_set = cur;
                }
            }
        }
        res.is_iters = iter;
    }

    // ---- Phase 2: K-Fixed Min-Conflicts Tabu-SA climbing K = best+1, best+2, ... ----
    if (kfix_sec > 0.0) {
        auto t0 = chrono::steady_clock::now();
        vector<int> tabu(N6, -100000);
        vector<int> conf_verts; conf_verts.reserve(512);
        vector<int> best_cands; best_cands.reserve(256);

        clear_all();
        for (int v : res.best_set) add_v(v);
        int64_t total_conf = 0;

        auto add_one_min_conf = [&]() {
            int st = (int)(rng() % N6);
            int best_v = -1, best_c = 100000;
            for (int t = 0; t < N6; t += 7) {
                int z = st + t; if (z >= N6) z -= N6;
                if (!in_set[z] && conf[z] < best_c) {
                    best_c = conf[z]; best_v = z;
                    if (best_c == 0) break;
                }
            }
            if (best_v == -1) {
                for (int z = 0; z < N6; ++z) if (!in_set[z]) { best_v = z; best_c = conf[z]; break; }
            }
            total_conf += best_c;
            add_v(best_v);
        };
        add_one_min_conf();

        int iter = 0;
        int stag = 0;
        int64_t best_conf_at_k = total_conf;
        int cycle = 6000;
        int tabu_len = 25;
        while (true) {
            iter++;
            if ((iter & 127) == 0) {
                if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= kfix_sec) break;
            }
            if (total_conf == 0) {
                // HIT! Exact independent set of size cur.size()!
                if (cur.size() > res.best_set.size()) {
                    res.best_set = cur;
                    res.kfix_hits++;
                }
                add_one_min_conf();
                best_conf_at_k = total_conf;
                stag = 0;
                continue;
            }
            int ph = iter % cycle;
            double T = 1.6 * pow(0.12 / 1.6, (double)ph / (double)cycle);
            // Collect conflicting vertices in cur
            conf_verts.clear();
            for (int u : cur) if (conf[u] > 0) conf_verts.push_back(u);
            if (conf_verts.empty()) { total_conf = 0; continue; }
            // Pick a conflicting vertex (slightly biased to higher conf[u])
            int u = conf_verts[rng() % conf_verts.size()];
            if (conf_verts.size() > 1 && (rng() & 1)) {
                int u2 = conf_verts[rng() % conf_verts.size()];
                if (conf[u2] > conf[u]) u = u2;
            }
            int old_cu = conf[u];
            rem_v(u);
            total_conf -= old_cu;

            // Fast contiguous window scan over conf[]!
            int st = (int)(rng() % N6);
            int best_c = 100000;
            best_cands.clear();
            int lim = win_len;
            for (int t = 0; t < lim; ++t) {
                int z = st + t; if (z >= N6) z -= N6;
                if (in_set[z] || z == u) continue;
                int cz = conf[z];
                if (cz > best_c) continue;
                if (iter - tabu[z] < tabu_len && cz > 0 && (total_conf + cz >= best_conf_at_k)) continue;
                if (cz < best_c) {
                    best_c = cz;
                    best_cands.clear();
                    best_cands.push_back(z);
                    if (best_c == 0 && best_cands.size() >= 1) {
                        // keep scanning briefly? Actually grab first conf==0 immediately!
                        break;
                    }
                } else {
                    if (best_cands.size() < 32) best_cands.push_back(z);
                }
            }
            int v = best_cands.empty() ? u : best_cands[rng() % best_cands.size()];
            int new_cv = (v == u) ? old_cu : (int)conf[v];
            int delta = new_cv - old_cu;
            if (v != u && (delta <= 0 || u01(rng) < exp(-(double)delta / T))) {
                add_v(v);
                total_conf += new_cv;
                tabu[u] = iter;
                if (total_conf < best_conf_at_k) {
                    best_conf_at_k = total_conf;
                    stag = 0;
                } else {
                    stag++;
                }
            } else {
                add_v(u);
                total_conf += old_cu;
                stag++;
            }
            // Occasional full restart from best_set + 1 min-conf (or ruin-and-recreate)
            if (stag >= 1800) {
                stag = 0;
                int target_k = (int)res.best_set.size() + 1;
                if ((rng() % 3) == 0) {
                    // Restart from best_set, kick 6..18 vertices, greedy-refill, pad to target_k
                    clear_all();
                    for (int x : res.best_set) add_v(x);
                    int kk = 8 + (int)(rng() % 18);
                    for (int r = 0; r < kk && !cur.empty(); ++r) rem_v(cur[rng() % cur.size()]);
                    greedy_fill();
                    total_conf = 0;
                    for (int x : cur) total_conf += conf[x];
                    total_conf /= 2;
                    while ((int)cur.size() > target_k) {
                        int ru = cur[rng() % cur.size()];
                        total_conf -= conf[ru]; rem_v(ru);
                    }
                    while ((int)cur.size() < target_k) add_one_min_conf();
                    best_conf_at_k = total_conf;
                } else {
                    // Kick 3..7 random vertices inside current K-set
                    int kk = 3 + (int)(rng() % 5);
                    for (int r = 0; r < kk && !cur.empty(); ++r) {
                        int ru = cur[rng() % cur.size()];
                        total_conf -= conf[ru]; rem_v(ru);
                    }
                    for (int r = 0; r < kk; ++r) add_one_min_conf();
                }
            }
        }
        res.kfix_iters = iter;
    }
    return res;
}

// =========================================================================
// HYBRID HIGH-PERFORMANCE SOLVER FOR Z_7^7 (|H|=7, N=823,543)
// =========================================================================
SearchResult hybrid_solve_h7(const Offs7& O, const vector<int>* warm,
                             uint64_t seed, double is_sec, double kfix_sec,
                             int win_len = 8192) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    vector<uint8_t> in_set(N7, 0);
    vector<uint16_t> conf(N7, 0);
    vector<int> cur, pos(N7, -1);
    cur.reserve(2500);
    const int deg = O.deg;
    const uint16_t* o0 = O.o0.data();
    const uint8_t* o1 = O.o1.data();
    const uint8_t* o2 = O.o2.data();

    auto add_v = [&](int u) {
        in_set[u] = 1; pos[u] = (int)cur.size(); cur.push_back(u);
        int q = u / 343;
        const uint16_t* r0 = add3[u % 343];
        const uint16_t* r1 = add2_x343[q % 49];
        const int* r2 = add2_x16807[q / 49];
        for (int k = 0; k < deg; ++k) conf[r0[o0[k]] + r1[o1[k]] + r2[o2[k]]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0; int p = pos[u]; int last = cur.back();
        cur[p] = last; pos[last] = p; cur.pop_back(); pos[u] = -1;
        int q = u / 343;
        const uint16_t* r0 = add3[u % 343];
        const uint16_t* r1 = add2_x343[q % 49];
        const int* r2 = add2_x16807[q / 49];
        for (int k = 0; k < deg; ++k) conf[r0[o0[k]] + r1[o1[k]] + r2[o2[k]]]--;
    };
    auto clear_all = [&]() {
        cur.clear(); fill(in_set.begin(), in_set.end(), 0);
        fill(conf.begin(), conf.end(), 0); fill(pos.begin(), pos.end(), -1);
    };
    vector<int> free_l; free_l.reserve(32768);
    auto greedy_fill = [&]() {
        free_l.clear();
        for (int v = 0; v < N7; ++v) if (!in_set[v] && conf[v] == 0) free_l.push_back(v);
        shuffle(free_l.begin(), free_l.end(), rng);
        for (int v : free_l) if (!in_set[v] && conf[v] == 0) add_v(v);
    };

    SearchResult res;
    if (warm == nullptr) {
        for (int r = 0; r < 3; ++r) {
            clear_all(); add_v((int)(rng() % N7)); greedy_fill();
            if ((int)cur.size() > res.greedy_best) { res.greedy_best = (int)cur.size(); res.best_set = cur; }
        }
        clear_all();
        for (int v : res.best_set) add_v(v);
    } else {
        for (int v : *warm) add_v(v);
        greedy_fill();
        res.greedy_best = (int)cur.size();
        res.best_set = cur;
    }

    // Phase 1: Targeted IS-mode SA
    if (is_sec > 0.0) {
        auto t0 = chrono::steady_clock::now();
        vector<int> cand, added, removed;
        cand.reserve(1024); added.reserve(64); removed.reserve(16);
        int iter = 0, stag = 0;
        while (true) {
            iter++;
            if ((iter & 63) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= is_sec) break;
            if (cur.empty()) { greedy_fill(); continue; }
            double T = 1.0 * pow(0.05, (double)(iter % 2500) / 2500.0);
            int old_sz = (int)cur.size();
            removed.clear(); added.clear(); cand.clear();
            int mode = iter & 3;
            if (mode <= 1) {
                int st = (int)(rng() % N7);
                int nb = -1;
                for (int t = 0; t < 1024; ++t) {
                    int z = st + t; if (z >= N7) z -= N7;
                    if (!in_set[z] && conf[z] == 1) { nb = z; break; }
                }
                if (nb != -1) {
                    int q = nb / 343;
                    const uint16_t* r0 = add3[nb % 343];
                    const uint16_t* r1 = add2_x343[q % 49];
                    const int* r2 = add2_x16807[q / 49];
                    int u = -1;
                    for (int k = 0; k < deg; ++k) {
                        int z = r0[o0[k]] + r1[o1[k]] + r2[o2[k]];
                        if (in_set[z]) { u = z; break; }
                    }
                    if (u != -1) {
                        removed.push_back(u); rem_v(u);
                        cand.push_back(nb);
                        int qu = u / 343;
                        const uint16_t* ru0 = add3[u % 343];
                        const uint16_t* ru1 = add2_x343[qu % 49];
                        const int* ru2 = add2_x16807[qu / 49];
                        for (int k = 0; k < deg; ++k) {
                            int z = ru0[o0[k]] + ru1[o1[k]] + ru2[o2[k]];
                            if (!in_set[z] && conf[z] == 0 && z != nb) cand.push_back(z);
                        }
                        if (cand.size() > 1) shuffle(cand.begin(), cand.end(), rng);
                        for (int z : cand) if (!in_set[z] && conf[z] == 0) { add_v(z); added.push_back(z); }
                    }
                }
            }
            if (removed.empty()) {
                int u = cur[rng() % cur.size()];
                removed.push_back(u); rem_v(u);
                int qu = u / 343;
                const uint16_t* ru0 = add3[u % 343];
                const uint16_t* ru1 = add2_x343[qu % 49];
                const int* ru2 = add2_x16807[qu / 49];
                for (int k = 0; k < deg; ++k) {
                    int z = ru0[o0[k]] + ru1[o1[k]] + ru2[o2[k]];
                    if (!in_set[z] && conf[z] == 0) cand.push_back(z);
                }
                shuffle(cand.begin(), cand.end(), rng);
                for (int z : cand) if (!in_set[z] && conf[z] == 0) { add_v(z); added.push_back(z); }
            }
            int delta = (int)cur.size() - old_sz;
            if (delta > 0) { stag = 0; if (cur.size() > res.best_set.size()) res.best_set = cur; }
            else if (delta == 0 || u01(rng) < exp((double)delta / T)) stag++;
            else { for (int z : added) rem_v(z); for (int ru : removed) add_v(ru); stag++; }
            if (stag >= 1500) {
                stag = 0;
                int kk = 6 + (int)(rng() % 18);
                if (kk >= (int)cur.size()) kk = 3;
                for (int r = 0; r < kk; ++r) rem_v(cur[rng() % cur.size()]);
                greedy_fill();
                if (cur.size() > res.best_set.size()) res.best_set = cur;
            }
        }
        res.is_iters = iter;
    }

    // Phase 2: K-fixed Min-Conflicts Tabu-SA on Z_7^7
    if (kfix_sec > 0.0) {
        auto t0 = chrono::steady_clock::now();
        vector<int> tabu(N7, -100000);
        vector<int> conf_verts; conf_verts.reserve(2048);
        vector<int> best_cands; best_cands.reserve(64);
        clear_all();
        for (int v : res.best_set) add_v(v);
        int64_t total_conf = 0;

        auto add_one_min_conf = [&]() {
            int st = (int)(rng() % N7);
            int best_v = -1, best_c = 100000;
            for (int t = 0; t < N7; t += 19) {
                int z = st + t; if (z >= N7) z -= N7;
                if (!in_set[z] && conf[z] < best_c) {
                    best_c = conf[z]; best_v = z;
                    if (best_c == 0) break;
                }
            }
            if (best_v == -1) {
                for (int z = 0; z < N7; ++z) if (!in_set[z]) { best_v = z; best_c = conf[z]; break; }
            }
            total_conf += best_c;
            add_v(best_v);
        };
        add_one_min_conf();
        int iter = 0, stag = 0;
        int64_t best_conf_at_k = total_conf;
        int cycle = 5000, tabu_len = 30;
        while (true) {
            iter++;
            if ((iter & 63) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= kfix_sec) break;
            if (total_conf == 0) {
                if (cur.size() > res.best_set.size()) {
                    res.best_set = cur;
                    res.kfix_hits++;
                }
                add_one_min_conf();
                best_conf_at_k = total_conf;
                stag = 0;
                continue;
            }
            double T = 1.6 * pow(0.12 / 1.6, (double)(iter % cycle) / (double)cycle);
            conf_verts.clear();
            for (int u : cur) if (conf[u] > 0) conf_verts.push_back(u);
            if (conf_verts.empty()) { total_conf = 0; continue; }
            int u = conf_verts[rng() % conf_verts.size()];
            if (conf_verts.size() > 1 && (rng() & 1)) {
                int u2 = conf_verts[rng() % conf_verts.size()];
                if (conf[u2] > conf[u]) u = u2;
            }
            int old_cu = conf[u];
            rem_v(u);
            total_conf -= old_cu;

            int st = (int)(rng() % N7);
            int best_c = 100000;
            best_cands.clear();
            for (int t = 0; t < win_len; ++t) {
                int z = st + t; if (z >= N7) z -= N7;
                if (in_set[z] || z == u) continue;
                int cz = conf[z];
                if (cz > best_c) continue;
                if (iter - tabu[z] < tabu_len && cz > 0 && (total_conf + cz >= best_conf_at_k)) continue;
                if (cz < best_c) {
                    best_c = cz; best_cands.clear(); best_cands.push_back(z);
                    if (best_c == 0) break;
                } else if (best_cands.size() < 32) {
                    best_cands.push_back(z);
                }
            }
            int v = best_cands.empty() ? u : best_cands[rng() % best_cands.size()];
            int new_cv = (v == u) ? old_cu : (int)conf[v];
            int delta = new_cv - old_cu;
            if (v != u && (delta <= 0 || u01(rng) < exp(-(double)delta / T))) {
                add_v(v); total_conf += new_cv; tabu[u] = iter;
                if (total_conf < best_conf_at_k) { best_conf_at_k = total_conf; stag = 0; }
                else stag++;
            } else {
                add_v(u); total_conf += old_cu; stag++;
            }
            if (stag >= 2200) {
                stag = 0;
                int target_k = (int)res.best_set.size() + 1;
                if ((rng() % 3) == 0) {
                    clear_all();
                    for (int x : res.best_set) add_v(x);
                    int kk = 15 + (int)(rng() % 35);
                    for (int r = 0; r < kk && !cur.empty(); ++r) rem_v(cur[rng() % cur.size()]);
                    greedy_fill();
                    total_conf = 0;
                    for (int x : cur) total_conf += conf[x];
                    total_conf /= 2;
                    while ((int)cur.size() > target_k) {
                        int ru = cur[rng() % cur.size()];
                        total_conf -= conf[ru]; rem_v(ru);
                    }
                    while ((int)cur.size() < target_k) add_one_min_conf();
                    best_conf_at_k = total_conf;
                } else {
                    int kk = 4 + (int)(rng() % 8);
                    for (int r = 0; r < kk && !cur.empty(); ++r) {
                        int ru = cur[rng() % cur.size()];
                        total_conf -= conf[ru]; rem_v(ru);
                    }
                    for (int r = 0; r < kk; ++r) add_one_min_conf();
                }
            }
        }
        res.kfix_iters = iter;
    }
    return res;
}

void write_h49_witness(const string& path, const string& label,
                       const array<int, D>& v1, const array<int, D>& v2,
                       const int free_cols[6], int deg, int nproj,
                       const vector<int>& cs) {
    ofstream f(path);
    f << "# label=" << label << " H_size=49 deg=" << deg << " nproj=" << nproj
      << " K=" << cs.size() << " M=" << (49 * (int)cs.size()) << "\n";
    f << "# v1:"; for (int j = 0; j < D; ++j) f << " " << mod7(v1[j]); f << "\n";
    f << "# v2:"; for (int j = 0; j < D; ++j) f << " " << mod7(v2[j]); f << "\n";
    f << "# free_cols:"; for (int i = 0; i < 6; ++i) f << " " << free_cols[i]; f << "\n";
    for (int c : cs) f << c << "\n";
}

void write_h7_witness(const string& path, const string& label,
                      const array<int, D>& v, const int free_cols[7],
                      int deg, const vector<int>& cs) {
    ofstream f(path);
    f << "# label=" << label << " H_size=7 deg=" << deg
      << " K=" << cs.size() << " M=" << (7 * (int)cs.size()) << "\n";
    f << "# v:"; for (int j = 0; j < D; ++j) f << " " << mod7(v[j]); f << "\n";
    f << "# free_cols:"; for (int i = 0; i < 7; ++i) f << " " << free_cols[i]; f << "\n";
    for (int c : cs) f << c << "\n";
}

struct H49Spec {
    string name;
    array<int, D> v1, v2;
    bool try_warm_4p4 = false;
};

vector<int> load_coset_file(const string& path) {
    vector<int> cs;
    ifstream f(path);
    string line;
    while (getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        cs.push_back(stoi(line));
    }
    return cs;
}

vector<int> best_d4_for(const array<int, 4>& u, double sec = 0.8) {
    vector<int> uv(u.begin(), u.end());
    vector<int> best;
    for (int r = 0; r < 4; ++r) {
        auto s = solve_ddim_h7(uv, sec / 4.0, 1000 + 37 * r + u[0] * 101 + u[1] * 13 + u[2] * 7 + u[3]);
        if (s.size() > best.size()) best = s;
    }
    return best;
}

// Generate diverse canonical irreducible full-support H_49 subspaces covering all partition types
vector<H49Spec> generate_irred_candidates() {
    vector<H49Spec> out;
    mt19937_64 rng(20261220ULL);
    // Projective point -> (a, b) representative
    static const int PP[8][2] = {{1,0},{0,1},{1,1},{1,2},{1,3},{1,4},{1,5},{1,6}};

    auto add_if_valid = [&](const string& name, array<int, D> v1, array<int, D> v2) {
        for (int j = 0; j < D; ++j) { v1[j] = mod7(v1[j]); v2[j] = mod7(v2[j]); }
        auto [fs, np] = support_and_nproj(v1, v2);
        if (!fs || np < 3) return;
        int P[6][D], fc[6], piv[2];
        if (!build_parity_h49(v1, v2, P, fc, piv)) return;
        out.push_back({name, v1, v2, false});
    };

    // 1. Near-decomposable (4, 3, 1) shears of all good 4+4 profiles!
    vector<array<int, 4>> d4_good = {{2,2,2,3}, {1,2,3,3}, {2,2,3,3}, {2,3,3,3}, {1,1,2,3}};
    for (size_t i = 0; i < d4_good.size(); ++i) {
        for (size_t j = 0; j < d4_good.size(); ++j) {
            if (i > 1 && j > 1) continue;
            for (int s : {1, 2, 3}) {
                array<int, D> v1 = {d4_good[i][0], d4_good[i][1], d4_good[i][2], d4_good[i][3], 0, 0, 0, s};
                array<int, D> v2 = {0, 0, 0, 0, d4_good[j][0], d4_good[j][1], d4_good[j][2], d4_good[j][3]};
                add_if_valid("shear431_" + to_string(i) + "_" + to_string(j) + "_s" + to_string(s), v1, v2);
            }
            // Shear the other end (coord 4 instead of 7)
            for (int s : {1, 2, 3}) {
                array<int, D> v1 = {d4_good[i][0], d4_good[i][1], d4_good[i][2], d4_good[i][3], s, 0, 0, 0};
                array<int, D> v2 = {0, 0, 0, 0, d4_good[j][0], d4_good[j][1], d4_good[j][2], d4_good[j][3]};
                add_if_valid("shear431b_" + to_string(i) + "_" + to_string(j) + "_s" + to_string(s), v1, v2);
            }
        }
    }

    // 2. Round 1 winner family (4, 2, 1, 1) and variations!
    add_if_valid("r1_irred_4211_orig", {2,1,1,1,0,0,1,1}, {0,0,0,0,2,1,2,5});
    add_if_valid("r1_irred_422_orig",  {2,1,1,1,0,0,1,1}, {0,0,0,0,2,1,1,2});
    add_if_valid("r1_irred_RS_orig",   {2,1,1,1,1,1,1,0}, {0,1,2,3,4,5,6,1});
    // Systematic (4, 2, 1, 1) with good 4-blocks & varying shears
    vector<array<int, 4>> b4s = {{2,2,2,3}, {1,2,3,3}, {2,2,3,3}, {2,3,3,3}, {1,1,1,2}, {1,2,2,2}, {1,1,2,3}};
    vector<array<int, 2>> b2s = {{2,3}, {1,2}, {1,3}, {1,1}, {2,2}};
    for (int bi = 0; bi < (int)b4s.size(); ++bi) {
        for (int b2i = 0; b2i < 3; ++b2i) {
            for (int t = 0; t < 2; ++t) {
                int p1 = 2 + (int)(rng() % 6);
                int p2 = 2 + (int)(rng() % 6);
                if (p2 == p1) p2 = (p1 == 7 ? 2 : p1 + 1);
                int s1 = 1 + (int)(rng() % 3);
                int s2 = 1 + (int)(rng() % 3);
                array<int, D> v1 = {b4s[bi][0], b4s[bi][1], b4s[bi][2], b4s[bi][3], 0, 0, s1 * PP[p1][0], s2 * PP[p2][0]};
                array<int, D> v2 = {0, 0, 0, 0, b2s[b2i][0], b2s[b2i][1], s1 * PP[p1][1], s2 * PP[p2][1]};
                add_if_valid("gen4211_" + to_string(bi) + "_" + to_string(b2i) + "_" + to_string(t), v1, v2);
            }
        }
    }

    // 3. Double-sheared (4, 2, 2) family
    for (int bi = 0; bi < 4; ++bi) {
        for (int p1 : {2, 3, 4}) {
            for (int s1 : {1, 2, 3}) {
                array<int, D> v1 = {b4s[bi][0], b4s[bi][1], b4s[bi][2], b4s[bi][3], 0, 0, 1, s1};
                array<int, D> v2 = {0, 0, 0, 0, 2, 3, PP[p1][1], (PP[p1][1] * s1) % 7};
                add_if_valid("gen422_" + to_string(bi) + "_p" + to_string(p1) + "_s" + to_string(s1), v1, v2);
            }
        }
    }

    // 4. All other full-support irreducible partitions (with max multiplicity <= 5)
    vector<vector<int>> parts = {
        {4,1,1,1,1}, {4,2,1,1}, {4,2,2}, {4,3,1},
        {3,3,2}, {3,3,1,1}, {3,2,2,1}, {3,2,1,1,1},
        {3,1,1,1,1,1}, {2,2,2,2}, {2,2,2,1,1}, {2,2,1,1,1,1},
        {2,1,1,1,1,1,1}, {1,1,1,1,1,1,1,1},
        {5,2,1}, {5,1,1,1}
    };
    for (const auto& pt : parts) {
        int n_samples = (pt[0] <= 4 && pt.size() <= 5) ? 8 : 5;
        for (int s = 0; s < n_samples; ++s) {
            // Try up to 40 times to get valid B1-free
            for (int tr = 0; tr < 40; ++tr) {
                vector<int> p_perm = {0,1,2,3,4,5,6,7};
                shuffle(p_perm.begin() + 2, p_perm.end(), rng);
                array<int, D> v1{}, v2{};
                int idx = 0;
                for (size_t g = 0; g < pt.size(); ++g) {
                    int p = p_perm[g];
                    for (int k = 0; k < pt[g]; ++k) {
                        int sc = 1 + (int)(rng() % 6);
                        v1[idx] = (sc * PP[p][0]) % 7;
                        v2[idx] = (sc * PP[p][1]) % 7;
                        idx++;
                    }
                }
                auto [fs, np] = support_and_nproj(v1, v2);
                int P[6][D], fc[6], piv[2];
                if (fs && np >= 3 && build_parity_h49(v1, v2, P, fc, piv)) {
                    string pname = "pt_";
                    for (int m : pt) pname += to_string(m);
                    pname += "_" + to_string(s);
                    out.push_back({pname, v1, v2, false});
                    break;
                }
            }
        }
    }

    // 5. Exact Fourier-motivated / 3+5 perturbed family (inspired by d=8 M=12,143!)
    // (1,1,3,0,0,0,0,0) etc. -> sample (5,2,1) & (3,3,2) & (3,2,1,1,1) with 2223-like scales on 4-blocks
    for (int s = 0; s < 16; ++s) {
        for (int tr = 0; tr < 40; ++tr) {
            array<int, D> v1{}, v2{};
            // Fix 3 cols in one point, 3 cols in another, 2 cols sheared
            int p2 = 2 + (int)(rng() % 6), p3 = 2 + (int)(rng() % 6);
            for (int j = 0; j < 3; ++j) { v1[j] = 1 + (int)(rng() % 6); v2[j] = 0; }
            for (int j = 3; j < 6; ++j) { v1[j] = 0; v2[j] = 1 + (int)(rng() % 6); }
            int sc1 = 1 + (int)(rng() % 6), sc2 = 1 + (int)(rng() % 6);
            v1[6] = (sc1 * PP[p2][0]) % 7; v2[6] = (sc1 * PP[p2][1]) % 7;
            v1[7] = (sc2 * PP[p3][0]) % 7; v2[7] = (sc2 * PP[p3][1]) % 7;
            int P[6][D], fc[6], piv[2];
            auto [fs, np] = support_and_nproj(v1, v2);
            if (fs && np >= 3 && build_parity_h49(v1, v2, P, fc, piv)) {
                out.push_back({"rand3311_" + to_string(s), v1, v2, false});
                break;
            }
        }
    }
    return out;
}

int main(int argc, char** argv) {
    init_tables();
    string mode = (argc >= 2) ? argv[1] : "all";
    string outdir = (argc >= 3) ? argv[2] : ".";
    int nthreads = (argc >= 4) ? stoi(argv[3]) : 8;

    // Exact d=4 best sets for all 4 valid full-support classes
    vector<array<int, 4>> d4_classes = {{2,2,2,3}, {1,2,3,3}, {2,2,3,3}, {2,3,3,3}};
    vector<string> d4_names = {"2223", "1233", "2233", "2333"};
    vector<vector<int>> d4_best(4);
    if (mode == "d4" || mode == "decomp" || mode == "all") {
        cout << "=== d=4 |H|=7 exact/best classes ===" << endl;
        for (int i = 0; i < 4; ++i) {
            d4_best[i] = best_d4_for(d4_classes[i], 1.2);
            cout << "D4 " << d4_names[i] << " K=" << d4_best[i].size() << " M=" << (7 * d4_best[i].size()) << endl;
        }
    }

    // ---- MODE: DECOMP (all 10 4+4 pairs, with Hybrid Phase 1 + Phase 2!) ----
    if (mode == "decomp" || mode == "all") {
        double is_sec = (argc >= 5) ? stod(argv[4]) : 3.0;
        double kf_sec = (argc >= 6) ? stod(argv[5]) : 12.0;
        cout << "=== DECOMP 4+4 H_49 DEEP SEARCH (is=" << is_sec << "s, kfix=" << kf_sec << "s) ===" << endl;
        vector<pair<int,int>> pairs;
        for (int i = 0; i < 4; ++i)
            for (int j = i; j < 4; ++j)
                pairs.emplace_back(i, j);
        // Also run all 8 threads on (2223,2223) and (2223,1233) and (1233,1233) separately!
        int global_best_K = 0;
        mutex mtx;
        for (auto [i, j] : pairs) {
            array<int, D> v1 = {d4_classes[i][0], d4_classes[i][1], d4_classes[i][2], d4_classes[i][3], 0, 0, 0, 0};
            array<int, D> v2 = {0, 0, 0, 0, d4_classes[j][0], d4_classes[j][1], d4_classes[j][2], d4_classes[j][3]};
            int P[6][D], fc[6], piv[2];
            if (!build_parity_h49(v1, v2, P, fc, piv)) continue;
            Offs6 O(build_offsets_h49(P));
            auto warm = build_product_warm_4p4(v1, v2, d4_best[i], d4_best[j], fc);
            int wc = verify_set_h49(O, warm);
            if (wc != 0) { cerr << "WARM FAIL " << d4_names[i] << "_" << d4_names[j] << " conf=" << wc << endl; continue; }

            vector<int> best_cs = warm;
            int total_is = 0, total_kf = 0, total_hits = 0;
            // Half threads warm, half threads cold (for (2223,2223),(2223,1233),(1233,1233) use 6 warm + 2 cold)
            int use_threads = (i <= 1 && j <= 1) ? nthreads : min(nthreads, 4);
            double t_is = (i <= 1 && j <= 1) ? is_sec : is_sec * 0.5;
            double t_kf = (i <= 1 && j <= 1) ? kf_sec : kf_sec * 0.5;
            vector<thread> ths;
            vector<SearchResult> srs(use_threads);
            for (int t = 0; t < use_threads; ++t) {
                bool use_w = (t < max(1, use_threads - 2));
                uint64_t sd = 700001ULL + 997 * (i * 10 + j) + 131 * t;
                ths.emplace_back([&, t, use_w, sd]() {
                    srs[t] = hybrid_solve_h49(O, use_w ? &warm : nullptr, sd, t_is, t_kf, 6, 4096);
                });
            }
            for (auto& th : ths) th.join();
            for (int t = 0; t < use_threads; ++t) {
                total_is += srs[t].is_iters;
                total_kf += srs[t].kfix_iters;
                total_hits += srs[t].kfix_hits;
                if (srs[t].best_set.size() > best_cs.size()) best_cs = srs[t].best_set;
            }
            int vc = verify_set_h49(O, best_cs);
            string lbl = "decomp_4p4_" + d4_names[i] + "_" + d4_names[j];
            cout << "DECOMP " << lbl << " deg=" << O.deg << " warmK=" << warm.size()
                 << " bestK=" << best_cs.size() << " M=" << (49 * best_cs.size())
                 << " hits=" << total_hits << " is=" << total_is << " kf=" << total_kf
                 << " conf=" << vc << endl;
            if ((int)best_cs.size() >= 225 && vc == 0) {
                write_h49_witness(outdir + "/" + lbl + "_K" + to_string(best_cs.size()) + ".txt",
                                  lbl, v1, v2, fc, O.deg, 2, best_cs);
            }
            if ((int)best_cs.size() > global_best_K && vc == 0) {
                global_best_K = (int)best_cs.size();
                write_h49_witness(outdir + "/best_h49_decomp.txt", lbl, v1, v2, fc, O.deg, 2, best_cs);
            }
        }
        // Also try 5+3 decomposable! Best d=5: [2,2,2,2,3], [1,2,2,3,3], [1,1,2,3,3]
        vector<array<int, 5>> d5_c = {{2,2,2,2,3}, {1,2,2,3,3}, {2,2,2,3,3}};
        for (int i = 0; i < (int)d5_c.size(); ++i) {
            array<int, D> v1 = {d5_c[i][0], d5_c[i][1], d5_c[i][2], d5_c[i][3], d5_c[i][4], 0, 0, 0};
            array<int, D> v2 = {0, 0, 0, 0, 0, 2, 2, 3};
            int P[6][D], fc[6], piv[2];
            if (!build_parity_h49(v1, v2, P, fc, piv)) continue;
            Offs6 O(build_offsets_h49(P));
            vector<thread> ths;
            vector<SearchResult> srs(nthreads);
            for (int t = 0; t < nthreads; ++t) {
                uint64_t sd = 910001ULL + 997 * i + 131 * t;
                ths.emplace_back([&, t, sd]() {
                    srs[t] = hybrid_solve_h49(O, nullptr, sd, 2.5, 4.0, 6, 4096);
                });
            }
            for (auto& th : ths) th.join();
            vector<int> best_cs;
            for (int t = 0; t < nthreads; ++t)
                if (srs[t].best_set.size() > best_cs.size()) best_cs = srs[t].best_set;
            int vc = verify_set_h49(O, best_cs);
            string lbl = "decomp_5p3_c" + to_string(i);
            cout << "DECOMP " << lbl << " deg=" << O.deg << " bestK=" << best_cs.size()
                 << " M=" << (49 * best_cs.size()) << " conf=" << vc << endl;
            if ((int)best_cs.size() > global_best_K && vc == 0) {
                global_best_K = (int)best_cs.size();
                write_h49_witness(outdir + "/best_h49_decomp.txt", lbl, v1, v2, fc, O.deg, 2, best_cs);
            }
        }
    }

    // ---- MODE: IRRED_SCREEN (screen ~200 diverse irreducible H_49 subspaces + deep search top 12!) ----
    if (mode == "irred" || mode == "all") {
        double screen_sec = (argc >= 5) ? stod(argv[4]) : 1.0;
        double deep_sec = (argc >= 6) ? stod(argv[5]) : 16.0;
        auto cands = generate_irred_candidates();
        cout << "=== IRRED H_49 SCREEN (" << cands.size() << " candidates, " << screen_sec << "s each on " << nthreads << " threads) ===" << endl;
        struct ScreenRes {
            int idx;
            int deg;
            int nproj;
            int bestK;
            int greedyK;
            vector<int> wts;
            vector<int> best_cs;
        };
        vector<ScreenRes> results(cands.size());
        atomic<int> next_i{0};
        vector<thread> pool;
        for (int th = 0; th < nthreads; ++th) {
            pool.emplace_back([&]() {
                while (true) {
                    int idx = next_i.fetch_add(1);
                    if (idx >= (int)cands.size()) break;
                    const auto& sp = cands[idx];
                    int P[6][D], fc[6], piv[2];
                    if (!build_parity_h49(sp.v1, sp.v2, P, fc, piv)) {
                        results[idx] = {idx, 0, 0, 0, 0, {}, {}};
                        continue;
                    }
                    Offs6 O(build_offsets_h49(P));
                    auto [fs, np] = support_and_nproj(sp.v1, sp.v2);
                    auto sr = hybrid_solve_h49(O, nullptr, 300001ULL + 1009 * idx,
                                               screen_sec * 0.45, screen_sec * 0.55, 6, 4096);
                    results[idx] = {idx, O.deg, np, (int)sr.best_set.size(), sr.greedy_best,
                                    line_weights_h49(sp.v1, sp.v2), move(sr.best_set)};
                }
            });
        }
        for (auto& th : pool) th.join();
        sort(results.begin(), results.end(), [](const ScreenRes& a, const ScreenRes& b) {
            if (a.bestK != b.bestK) return a.bestK > b.bestK;
            return a.deg < b.deg;
        });
        cout << "Top 25 screened irreducible H_49:" << endl;
        for (int r = 0; r < min(25, (int)results.size()); ++r) {
            const auto& rr = results[r];
            const auto& sp = cands[rr.idx];
            cout << "  #" << r+1 << " " << sp.name << " np=" << rr.nproj << " deg=" << rr.deg
                 << " wts=[";
            for (size_t k = 0; k < rr.wts.size(); ++k) cout << (k ? "," : "") << rr.wts[k];
            cout << "] gK=" << rr.greedyK << " K=" << rr.bestK << " M=" << (49 * rr.bestK)
                 << " v1=[";
            for (int j = 0; j < D; ++j) cout << (j ? "," : "") << sp.v1[j];
            cout << "] v2=[";
            for (int j = 0; j < D; ++j) cout << (j ? "," : "") << sp.v2[j];
            cout << "]" << endl;
        }

        // Deep search top 12 candidates on all threads!
        int topN = min(12, (int)results.size());
        cout << "=== IRRED H_49 DEEP SEARCH (top " << topN << ", " << deep_sec << "s each across " << nthreads << " threads) ===" << endl;
        int global_best_irred_K = 0;
        for (int r = 0; r < topN; ++r) {
            const auto& rr = results[r];
            const auto& sp = cands[rr.idx];
            int P[6][D], fc[6], piv[2];
            build_parity_h49(sp.v1, sp.v2, P, fc, piv);
            Offs6 O(build_offsets_h49(P));
            vector<int> best_cs = rr.best_cs;
            int total_hits = 0;
            vector<thread> ths;
            vector<SearchResult> srs(nthreads);
            for (int t = 0; t < nthreads; ++t) {
                bool use_w = (t < nthreads / 2);
                uint64_t sd = 5000001ULL + 4099 * r + 131 * t;
                ths.emplace_back([&, t, use_w, sd]() {
                    srs[t] = hybrid_solve_h49(O, use_w ? &rr.best_cs : nullptr, sd,
                                              deep_sec * 0.25, deep_sec * 0.75, 8, 4096);
                });
            }
            for (auto& th : ths) th.join();
            for (int t = 0; t < nthreads; ++t) {
                total_hits += srs[t].kfix_hits;
                if (srs[t].best_set.size() > best_cs.size()) best_cs = srs[t].best_set;
            }
            int vc = verify_set_h49(O, best_cs);
            cout << "DEEP_IRRED " << sp.name << " np=" << rr.nproj << " deg=" << O.deg
                 << " K=" << best_cs.size() << " M=" << (49 * best_cs.size())
                 << " hits=" << total_hits << " conf=" << vc << endl;
            if (vc == 0 && (int)best_cs.size() > global_best_irred_K) {
                global_best_irred_K = (int)best_cs.size();
                write_h49_witness(outdir + "/best_h49_irred.txt", sp.name, sp.v1, sp.v2, fc, O.deg, rr.nproj, best_cs);
            }
            if (vc == 0 && (int)best_cs.size() >= 213) {
                write_h49_witness(outdir + "/irred_" + sp.name + "_K" + to_string(best_cs.size()) + ".txt",
                                  sp.name, sp.v1, sp.v2, fc, O.deg, rr.nproj, best_cs);
            }
        }
    }

    // ---- MODE: IRRED_SINGLE (ultra-deep push on a single explicit v1, v2) ----
    if (mode == "irred_single") {
        // args: irred_single outdir nthreads is_sec kfix_sec name v1[0..7] v2[0..7]
        double is_sec = stod(argv[4]);
        double kf_sec = stod(argv[5]);
        string lbl = argv[6];
        array<int, D> v1, v2;
        for (int j = 0; j < D; ++j) v1[j] = mod7(stoi(argv[7 + j]));
        for (int j = 0; j < D; ++j) v2[j] = mod7(stoi(argv[15 + j]));
        string warm_path = (argc >= 24) ? argv[23] : "";
        vector<int> warm_cs;
        if (!warm_path.empty()) warm_cs = load_coset_file(warm_path);

        int P[6][D], fc[6], piv[2];
        if (!build_parity_h49(v1, v2, P, fc, piv)) { cerr << "INVALID H49" << endl; return 1; }
        auto [fs, np] = support_and_nproj(v1, v2);
        Offs6 O(build_offsets_h49(P));
        vector<thread> ths;
        vector<SearchResult> srs(nthreads);
        for (int t = 0; t < nthreads; ++t) {
            bool use_w = (!warm_cs.empty() && t < max(1, nthreads - 1));
            uint64_t sd = 8800001ULL + 997 * t + (uint64_t)chrono::steady_clock::now().time_since_epoch().count();
            ths.emplace_back([&, t, use_w, sd]() {
                srs[t] = hybrid_solve_h49(O, use_w ? &warm_cs : nullptr, sd, is_sec, kf_sec, 10, 4096);
            });
        }
        for (auto& th : ths) th.join();
        vector<int> best_cs;
        int total_hits = 0, total_kf = 0, total_is = 0;
        for (int t = 0; t < nthreads; ++t) {
            total_hits += srs[t].kfix_hits;
            total_kf += srs[t].kfix_iters;
            total_is += srs[t].is_iters;
            if (srs[t].best_set.size() > best_cs.size()) best_cs = srs[t].best_set;
        }
        int vc = verify_set_h49(O, best_cs);
        cout << "SINGLE_H49 " << lbl << " fs=" << fs << " np=" << np << " deg=" << O.deg
             << " K=" << best_cs.size() << " M=" << (49 * best_cs.size())
             << " hits=" << total_hits << " is=" << total_is << " kf=" << total_kf
             << " conf=" << vc << endl;
        if (vc == 0) {
            write_h49_witness(outdir + "/" + lbl + "_K" + to_string(best_cs.size()) + ".txt",
                              lbl, v1, v2, fc, O.deg, np, best_cs);
        }
    }

    // ---- MODE: H7_RELAX (lift an H_49 witness into H_7 and symmetry-break past M=11,025!) ----
    if (mode == "h7_relax") {
        // args: h7_relax outdir nthreads is_sec kfix_sec h49_witness_path label c1 c2
        double is_sec = stod(argv[4]);
        double kf_sec = stod(argv[5]);
        string wpath = argv[6];
        string lbl = argv[7];
        int c1 = stoi(argv[8]), c2 = stoi(argv[9]);
        // Parse v1, v2, free_cols, cosets from wpath
        array<int, D> v1{}, v2{};
        int fc49[6] = {0};
        vector<int> cs49;
        {
            ifstream f(wpath);
            string line;
            while (getline(f, line)) {
                if (line.rfind("# v1:", 0) == 0) {
                    istringstream iss(line.substr(5));
                    for (int j = 0; j < D; ++j) iss >> v1[j];
                } else if (line.rfind("# v2:", 0) == 0) {
                    istringstream iss(line.substr(5));
                    for (int j = 0; j < D; ++j) iss >> v2[j];
                } else if (line.rfind("# free_cols:", 0) == 0) {
                    istringstream iss(line.substr(12));
                    for (int i = 0; i < 6; ++i) iss >> fc49[i];
                } else if (!line.empty() && line[0] != '#') {
                    cs49.push_back(stoi(line));
                }
            }
        }
        array<int, D> hv;
        for (int j = 0; j < D; ++j) hv[j] = mod7(c1 * v1[j] + c2 * v2[j]);
        int P7[7][D], fc7[7], piv7;
        if (!build_parity_h7(hv, P7, fc7, piv7)) { cerr << "INVALID H7" << endl; return 1; }
        Offs7 O7(build_offsets_h7(P7));
        auto warm7 = lift_h49_to_h7(v1, v2, fc49, cs49, hv, fc7);
        int wc = verify_set_h7(O7, warm7);
        cout << "H7_LIFT " << lbl << " deg=" << O7.deg << " warmK=" << warm7.size()
             << " warmM=" << (7 * warm7.size()) << " conf=" << wc << endl;
        if (wc != 0) return 1;

        vector<thread> ths;
        vector<SearchResult> srs(nthreads);
        for (int t = 0; t < nthreads; ++t) {
            uint64_t sd = 9900001ULL + 1997 * t + c1 * 17 + c2 * 31;
            ths.emplace_back([&, t, sd]() {
                srs[t] = hybrid_solve_h7(O7, &warm7, sd, is_sec, kf_sec, 8192);
            });
        }
        for (auto& th : ths) th.join();
        vector<int> best_cs = warm7;
        int total_hits = 0, total_kf = 0, total_is = 0;
        for (int t = 0; t < nthreads; ++t) {
            total_hits += srs[t].kfix_hits;
            total_kf += srs[t].kfix_iters;
            total_is += srs[t].is_iters;
            if (srs[t].best_set.size() > best_cs.size()) best_cs = srs[t].best_set;
        }
        int vc = verify_set_h7(O7, best_cs);
        cout << "H7_RELAX " << lbl << " deg=" << O7.deg << " bestK=" << best_cs.size()
             << " M=" << (7 * best_cs.size()) << " hits=" << total_hits
             << " is=" << total_is << " kf=" << total_kf << " conf=" << vc << endl;
        if (vc == 0) {
            write_h7_witness(outdir + "/" + lbl + "_K" + to_string(best_cs.size()) + ".txt",
                             lbl, hv, fc7, O7.deg, best_cs);
        }
    }

    // ---- MODE: H7_COLD (all 14 classes or specific v) ----
    if (mode == "h7_cold") {
        double is_sec = stod(argv[4]);
        double kf_sec = stod(argv[5]);
        string lbl = argv[6];
        array<int, D> hv;
        for (int j = 0; j < D; ++j) hv[j] = mod7(stoi(argv[7 + j]));
        int P7[7][D], fc7[7], piv7;
        if (!build_parity_h7(hv, P7, fc7, piv7)) { cerr << "INVALID H7" << endl; return 1; }
        Offs7 O7(build_offsets_h7(P7));
        vector<thread> ths;
        vector<SearchResult> srs(nthreads);
        for (int t = 0; t < nthreads; ++t) {
            uint64_t sd = 7700001ULL + 1997 * t;
            ths.emplace_back([&, t, sd]() {
                srs[t] = hybrid_solve_h7(O7, nullptr, sd, is_sec, kf_sec, 8192);
            });
        }
        for (auto& th : ths) th.join();
        vector<int> best_cs;
        for (int t = 0; t < nthreads; ++t)
            if (srs[t].best_set.size() > best_cs.size()) best_cs = srs[t].best_set;
        int vc = verify_set_h7(O7, best_cs);
        cout << "H7_COLD " << lbl << " deg=" << O7.deg << " bestK=" << best_cs.size()
             << " M=" << (7 * best_cs.size()) << " conf=" << vc << endl;
        if (vc == 0) {
            write_h7_witness(outdir + "/" + lbl + "_K" + to_string(best_cs.size()) + ".txt",
                             lbl, hv, fc7, O7.deg, best_cs);
        }
    }

    return 0;
}
