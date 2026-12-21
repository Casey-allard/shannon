// h_quotient_engine.cpp — Fast C++17 -O3 engine for d=8 |H|=49 and |H|=7
// full-support coset-quotient classification, greedy + multi-start SA search,
// and exact witness export for independent Python verification in Z_7^8.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static constexpr int D = 8;
static constexpr int N6 = 117649;  // 7^6 (|H|=49)
static constexpr int N7 = 823543;  // 7^7 (|H|=7)
static constexpr int INV7[7] = {0, 1, 4, 5, 2, 3, 6};
static constexpr int POW7[8] = {1, 7, 49, 343, 2401, 16807, 117649, 823543};

inline int mod7(int x) {
    int r = x % 7;
    return r < 0 ? r + 7 : r;
}

// Split addition tables for blazing-fast Z_7^6 and Z_7^7 Cayley indexing
static uint16_t add3[343][343];
static int add3_x343[343][343];
static uint16_t add2_x343[49][49];
static int add2_x16807[49][49];

void init_tables() {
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

// Compute number of projective points in P^1(F_7) among columns of [v1; v2], and check full support
pair<int, int> support_and_nproj(const array<int, D>& v1, const array<int, D>& v2) {
    int fs = 1;
    uint8_t seen_p[8] = {0};
    for (int j = 0; j < D; ++j) {
        int a = mod7(v1[j]), b = mod7(v2[j]);
        if (a == 0 && b == 0) {
            fs = 0;
        } else {
            int p;
            if (a == 0) p = 7;
            else p = (b * INV7[a]) % 7;
            seen_p[p] = 1;
        }
    }
    int nproj = 0;
    for (int i = 0; i < 8; ++i) nproj += seen_p[i];
    return {fs, nproj};
}

// Build 6x8 parity-check matrix P for 2D subspace H = <v1, v2> <= Z_7^8
// Returns false if dim(H) < 2 or H intersects B_1 \ {0}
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

// Build 7x8 parity-check matrix P for 1D subspace H = <v> <= Z_7^8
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

// Build exact Cayley offsets for Z_7^6 (|H|=49)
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

// Build exact Cayley offsets for Z_7^7 (|H|=7)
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

// Generic split-index helpers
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

// Exact greedy + multi-start SA + targeted 2-blocker release on Z_7^6 (|H|=49)
struct WorkerResult {
    vector<int> best_set;
    int greedy_best = 0;
    int greedy_sum = 0;
    int n_restarts = 0;
    int n_iters = 0;
};

WorkerResult run_sa_h49(const Offs6& O, const vector<int>* warm, uint64_t seed, double time_sec) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    vector<uint8_t> in_set(N6, 0);
    vector<uint16_t> conf(N6, 0);
    vector<int> cur;
    cur.reserve(512);
    vector<int> pos(N6, -1);

    auto add_v = [&](int u) {
        in_set[u] = 1;
        pos[u] = (int)cur.size();
        cur.push_back(u);
        const int* hr = add3_x343[u / 343];
        const uint16_t* lr = add3[u % 343];
        const int deg = O.deg;
        const uint16_t* ohi = O.hi.data();
        const uint16_t* olo = O.lo.data();
        for (int k = 0; k < deg; ++k) conf[hr[ohi[k]] + lr[olo[k]]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0;
        int p = pos[u];
        int last = cur.back();
        cur[p] = last;
        pos[last] = p;
        cur.pop_back();
        pos[u] = -1;
        const int* hr = add3_x343[u / 343];
        const uint16_t* lr = add3[u % 343];
        const int deg = O.deg;
        const uint16_t* ohi = O.hi.data();
        const uint16_t* olo = O.lo.data();
        for (int k = 0; k < deg; ++k) conf[hr[ohi[k]] + lr[olo[k]]]--;
    };
    auto clear_all = [&]() {
        cur.clear();
        fill(in_set.begin(), in_set.end(), 0);
        fill(conf.begin(), conf.end(), 0);
        fill(pos.begin(), pos.end(), -1);
    };
    vector<int> free_list;
    free_list.reserve(4096);
    auto greedy_fill = [&]() {
        free_list.clear();
        for (int v = 0; v < N6; ++v) if (!in_set[v] && conf[v] == 0) free_list.push_back(v);
        shuffle(free_list.begin(), free_list.end(), rng);
        for (int v : free_list) if (!in_set[v] && conf[v] == 0) add_v(v);
    };

    WorkerResult res;
    auto t0 = chrono::steady_clock::now();

    // Multi-start greedy screen (only for cold runs)
    if (warm == nullptr) {
        int n_g = 6;
        for (int r = 0; r < n_g; ++r) {
            clear_all();
            add_v((int)(rng() % N6));
            greedy_fill();
            int sz = (int)cur.size();
            res.greedy_sum += sz;
            res.n_restarts++;
            if (sz > res.greedy_best) res.greedy_best = sz;
            if (sz > (int)res.best_set.size()) res.best_set = cur;
        }
        clear_all();
        for (int v : res.best_set) add_v(v);
    } else {
        for (int v : *warm) add_v(v);
        greedy_fill();
        res.greedy_best = (int)cur.size();
        res.greedy_sum = (int)cur.size();
        res.n_restarts = 1;
        res.best_set = cur;
    }

    // SA loop with geometric cooling + reheats, 1-remove refill, and 2-blocker release
    vector<int> cand, added, removed;
    cand.reserve(512); added.reserve(64); removed.reserve(16);
    int iter = 0, stagnant = 0;
    const int deg = O.deg;
    const uint16_t* ohi = O.hi.data();
    const uint16_t* olo = O.lo.data();
    const int cycle_len = 2500;

    while (true) {
        iter++;
        if ((iter & 127) == 0) {
            double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (dt >= time_sec) break;
        }
        if (cur.empty()) { greedy_fill(); continue; }
        int ph = iter % cycle_len;
        double T = 1.1 * pow(0.05 / 1.1, (double)ph / (double)cycle_len);

        int old_sz = (int)cur.size();
        removed.clear(); added.clear(); cand.clear();

        if ((iter & 3) == 0 && old_sz >= 2) {
            // Targeted 2-blocker release: remove u and another vertex w blocking a conf==2 neighbor nb of u
            int u = cur[rng() % cur.size()];
            const int* hr = add3_x343[u / 343];
            const uint16_t* lr = add3[u % 343];
            int nb_found = -1;
            int start_k = (int)(rng() % deg);
            for (int t = 0; t < deg; ++t) {
                int k = start_k + t; if (k >= deg) k -= deg;
                int nb = hr[ohi[k]] + lr[olo[k]];
                if (!in_set[nb] && conf[nb] == 2) { nb_found = nb; break; }
            }
            if (nb_found != -1) {
                // Find the other blocker w != u of nb_found
                const int* hr2 = add3_x343[nb_found / 343];
                const uint16_t* lr2 = add3[nb_found % 343];
                int w = -1;
                for (int k = 0; k < deg; ++k) {
                    int z = hr2[ohi[k]] + lr2[olo[k]];
                    if (in_set[z] && z != u) { w = z; break; }
                }
                if (w != -1) {
                    removed.push_back(u); rem_v(u);
                    removed.push_back(w); rem_v(w);
                    // Collect freed neighbors of u and w (including nb_found)
                    cand.push_back(nb_found);
                    for (int ru : removed) {
                        const int* hru = add3_x343[ru / 343];
                        const uint16_t* lru = add3[ru % 343];
                        for (int k = 0; k < deg; ++k) {
                            int z = hru[ohi[k]] + lru[olo[k]];
                            if (!in_set[z] && conf[z] == 0 && z != nb_found) cand.push_back(z);
                        }
                    }
                    // Keep nb_found first with 50% prob, else shuffle all
                    if (cand.size() > 1) {
                        if (rng() & 1) shuffle(cand.begin() + 1, cand.end(), rng);
                        else shuffle(cand.begin(), cand.end(), rng);
                    }
                    for (int z : cand) {
                        if (!in_set[z] && conf[z] == 0) { add_v(z); added.push_back(z); }
                    }
                }
            }
        }
        if (removed.empty()) {
            // Standard 1-remove + freed-neighbor greedy refill
            int u = cur[rng() % cur.size()];
            removed.push_back(u);
            rem_v(u);
            const int* hr = add3_x343[u / 343];
            const uint16_t* lr = add3[u % 343];
            for (int k = 0; k < deg; ++k) {
                int z = hr[ohi[k]] + lr[olo[k]];
                if (!in_set[z] && conf[z] == 0) cand.push_back(z);
            }
            if (!cand.empty()) {
                shuffle(cand.begin(), cand.end(), rng);
                for (int z : cand) {
                    if (!in_set[z] && conf[z] == 0) { add_v(z); added.push_back(z); }
                }
            }
        }

        int delta = (int)cur.size() - old_sz;
        if (delta > 0) {
            stagnant = 0;
            if (cur.size() > res.best_set.size()) res.best_set = cur;
        } else if (delta == 0) {
            stagnant++;
        } else if (u01(rng) < exp((double)delta / T)) {
            stagnant++;
        } else {
            // Revert
            for (int z : added) rem_v(z);
            for (int ru : removed) add_v(ru);
            stagnant++;
        }

        if (stagnant >= 900) {
            stagnant = 0;
            int k_kick = 3 + (int)(rng() % 5);
            if (k_kick >= (int)cur.size()) k_kick = 2;
            for (int r = 0; r < k_kick; ++r) rem_v(cur[rng() % cur.size()]);
            greedy_fill();
            if (cur.size() > res.best_set.size()) res.best_set = cur;
        }
    }
    res.n_iters = iter;
    return res;
}

// Exact greedy + multi-start SA on Z_7^7 (|H|=7)
WorkerResult run_sa_h7(const Offs7& O, uint64_t seed, double time_sec) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    vector<uint8_t> in_set(N7, 0);
    vector<uint16_t> conf(N7, 0);
    vector<int> cur;
    cur.reserve(2500);
    vector<int> pos(N7, -1);
    const int deg = O.deg;
    const uint16_t* o0 = O.o0.data();
    const uint8_t* o1 = O.o1.data();
    const uint8_t* o2 = O.o2.data();

    auto add_v = [&](int u) {
        in_set[u] = 1;
        pos[u] = (int)cur.size();
        cur.push_back(u);
        int q = u / 343;
        const uint16_t* r0 = add3[u % 343];
        const uint16_t* r1 = add2_x343[q % 49];
        const int* r2 = add2_x16807[q / 49];
        for (int k = 0; k < deg; ++k) conf[r0[o0[k]] + r1[o1[k]] + r2[o2[k]]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0;
        int p = pos[u];
        int last = cur.back();
        cur[p] = last;
        pos[last] = p;
        cur.pop_back();
        pos[u] = -1;
        int q = u / 343;
        const uint16_t* r0 = add3[u % 343];
        const uint16_t* r1 = add2_x343[q % 49];
        const int* r2 = add2_x16807[q / 49];
        for (int k = 0; k < deg; ++k) conf[r0[o0[k]] + r1[o1[k]] + r2[o2[k]]]--;
    };
    vector<int> free_list;
    free_list.reserve(16384);
    auto greedy_fill = [&]() {
        free_list.clear();
        for (int v = 0; v < N7; ++v) if (!in_set[v] && conf[v] == 0) free_list.push_back(v);
        shuffle(free_list.begin(), free_list.end(), rng);
        for (int v : free_list) if (!in_set[v] && conf[v] == 0) add_v(v);
    };

    WorkerResult res;
    auto t0 = chrono::steady_clock::now();

    // Multi-start greedy (2 fresh starts per worker to keep brisk)
    for (int r = 0; r < 2; ++r) {
        cur.clear();
        fill(in_set.begin(), in_set.end(), 0);
        fill(conf.begin(), conf.end(), 0);
        fill(pos.begin(), pos.end(), -1);
        add_v((int)(rng() % N7));
        greedy_fill();
        int sz = (int)cur.size();
        res.greedy_sum += sz;
        res.n_restarts++;
        if (sz > res.greedy_best) res.greedy_best = sz;
        if (sz > (int)res.best_set.size()) res.best_set = cur;
    }
    cur.clear();
    fill(in_set.begin(), in_set.end(), 0);
    fill(conf.begin(), conf.end(), 0);
    fill(pos.begin(), pos.end(), -1);
    for (int v : res.best_set) add_v(v);

    vector<int> cand, added, removed;
    cand.reserve(1024); added.reserve(64); removed.reserve(8);
    int iter = 0, stagnant = 0;
    const int cycle_len = 800;

    while (true) {
        iter++;
        if ((iter & 31) == 0) {
            double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (dt >= time_sec) break;
        }
        int ph = iter % cycle_len;
        double T = 1.0 * pow(0.05 / 1.0, (double)ph / (double)cycle_len);
        int old_sz = (int)cur.size();
        removed.clear(); added.clear(); cand.clear();

        int u = cur[rng() % cur.size()];
        removed.push_back(u);
        rem_v(u);
        int q = u / 343;
        const uint16_t* r0 = add3[u % 343];
        const uint16_t* r1 = add2_x343[q % 49];
        const int* r2 = add2_x16807[q / 49];
        for (int k = 0; k < deg; ++k) {
            int z = r0[o0[k]] + r1[o1[k]] + r2[o2[k]];
            if (!in_set[z] && conf[z] == 0) cand.push_back(z);
        }
        if (!cand.empty()) {
            shuffle(cand.begin(), cand.end(), rng);
            for (int z : cand) {
                if (!in_set[z] && conf[z] == 0) { add_v(z); added.push_back(z); }
            }
        }
        int delta = (int)cur.size() - old_sz;
        if (delta > 0) {
            stagnant = 0;
            if (cur.size() > res.best_set.size()) res.best_set = cur;
        } else if (delta == 0) {
            stagnant++;
        } else if (u01(rng) < exp((double)delta / T)) {
            stagnant++;
        } else {
            for (int z : added) rem_v(z);
            for (int ru : removed) add_v(ru);
            stagnant++;
        }
        if (stagnant >= 400) {
            stagnant = 0;
            int k_kick = 2 + (int)(rng() % 5);
            if (k_kick >= (int)cur.size()) k_kick = 2;
            for (int r = 0; r < k_kick; ++r) rem_v(cur[rng() % cur.size()]);
            greedy_fill();
            if (cur.size() > res.best_set.size()) res.best_set = cur;
        }
    }
    res.n_iters = iter;
    return res;
}

// Fast exact pairwise verifier in Z_7^8 (returns conflicts)
int64_t verify_h49_cosets_in_z78(const array<int, D>& v1, const array<int, D>& v2,
                                 const int free_cols[6], const vector<int>& cosets,
                                 const vector<int>& offs) {
    // Check coset independence first (O(K * deg) via hash/lookup)
    vector<uint8_t> in_c(N6, 0);
    for (int c : cosets) {
        if (c < 0 || c >= N6 || in_c[c]) return -1;
        in_c[c] = 1;
    }
    int64_t conflicts = 0;
    for (int c : cosets) {
        const int* hr = add3_x343[c / 343];
        const uint16_t* lr = add3[c % 343];
        for (int off : offs) {
            if (in_c[hr[off / 343] + lr[off % 343]]) conflicts++;
        }
    }
    if (conflicts > 0) return conflicts / 2;
    // Also double-check unwrapped coset representatives against H-shifts?
    // Every pair (x + h1, y + h2) conflicts iff (x - y) in H + B1 iff pi(x) - pi(y) in pi(B1)!
    (void)v1; (void)v2; (void)free_cols;
    return 0;
}

void write_witness_file(const string& path, const string& label, int H_size,
                        const vector<array<int, D>>& gens, int deg, int nproj,
                        const vector<int>& free_cols, const vector<int>& cosets) {
    ofstream fout(path);
    fout << "# label=" << label << " H_size=" << H_size << " deg=" << deg
         << " nproj=" << nproj << " K=" << cosets.size()
         << " M=" << (H_size * (int64_t)cosets.size()) << "\n";
    for (size_t gi = 0; gi < gens.size(); ++gi) {
        fout << "# v" << (gi + 1) << ":";
        for (int j = 0; j < D; ++j) fout << " " << gens[gi][j];
        fout << "\n";
    }
    fout << "# free_cols:";
    for (int fc : free_cols) fout << " " << fc;
    fout << "\n";
    for (int c : cosets) fout << c << "\n";
}

string arr_json(const array<int, D>& a) {
    ostringstream ss;
    ss << "[";
    for (int j = 0; j < D; ++j) ss << a[j] << (j + 1 < D ? "," : "");
    ss << "]";
    return ss.str();
}

int main(int argc, char** argv) {
    init_tables();
    string out_dir = (argc > 1) ? argv[1] : ".";
    int n_threads = (argc > 2) ? atoi(argv[2]) : 8;
    double sec_h49 = (argc > 3) ? atof(argv[3]) : 4.0;
    double sec_h7 = (argc > 4) ? atof(argv[4]) : 5.0;

    cout << "{" << endl;

    // ========== PHASE 1: Full-Support Irreducible |H|=49 Subspace Scan ==========
    auto t_scan0 = chrono::steady_clock::now();
    mt19937_64 rng(20261220ULL);
    int pool_n3zero[5] = {0, 1, 2, 5, 6};
    int pool_nz[4] = {1, 2, 5, 6};
    int pool_nz_all[6] = {1, 2, 3, 4, 5, 6};

    auto score_h49 = [&](const array<int, D>& v1, const array<int, D>& v2) -> int {
        int score = 0;
        for (int a = 0; a < 7; ++a) {
            for (int b = 0; b < 7; ++b) {
                if (a == 0 && b == 0) continue;
                bool in_b1 = true, has3 = false;
                int sv = 1;
                for (int j = 0; j < D; ++j) {
                    int val = (a * v1[j] + b * v2[j]) % 7;
                    if (val > 1 && val < 6) in_b1 = false;
                    if (val == 3 || val == 4) { has3 = true; break; }
                    if (val == 0) sv *= 3;
                    else if (val == 1 || val == 6) sv *= 2;
                }
                if (in_b1) return -1;
                if (!has3) score += sv;
            }
        }
        return score;
    };

    struct Cand { int score; int nproj; array<int, D> v1, v2; };
    vector<Cand> cands;
    cands.reserve(20000);
    int n_trials = 600000;
    int n_valid_irred = 0;
    int n_valid_decomp = 0;

    // Constructive + random sampling across regimes for full-support irreducible (nproj >= 3)
    for (int t = 0; t < n_trials; ++t) {
        array<int, D> v1{}, v2{};
        int mode = t % 6;
        if (mode == 0) {
            // Concentrated line multiplicities [5,1,1,1], [4,2,2], [4,3,1], [3,3,2]
            // Assign columns to ratios in P^1(F_7)
            int m1 = 3 + (int)(rng() % 3); // 3, 4, 5 on (1,0)
            int rem = D - m1;
            int m2 = 1 + (int)(rng() % rem); // >= 1 on (0,1)
            for (int j = 0; j < m1; ++j) {
                v1[j] = pool_nz[rng() % 4]; v2[j] = 0;
            }
            for (int j = m1; j < m1 + m2; ++j) {
                v1[j] = 0; v2[j] = pool_nz[rng() % 4];
            }
            for (int j = m1 + m2; j < D; ++j) {
                v1[j] = pool_nz[rng() % 4]; v2[j] = pool_nz[rng() % 4];
            }
        } else if (mode == 1) {
            // Sparse n3-zero {0,1,2,5,6}
            for (int j = 0; j < D; ++j) {
                v1[j] = pool_n3zero[rng() % 5];
                v2[j] = pool_n3zero[rng() % 5];
            }
        } else if (mode == 2) {
            // All nonzero {1,2,5,6}
            for (int j = 0; j < D; ++j) {
                v1[j] = pool_nz[rng() % 4];
                v2[j] = pool_nz[rng() % 4];
            }
        } else if (mode == 3) {
            // [6,1,1] style: 6 coords on (1,0), 1 on (0,1), 1 on (1,a)
            int m1 = 5 + (int)(rng() % 2);
            for (int j = 0; j < m1; ++j) {
                v1[j] = (j == 0 ? 2 : 1); v2[j] = 0;
            }
            v1[m1] = 0; v2[m1] = pool_nz_all[rng() % 6];
            for (int j = m1 + 1; j < D; ++j) {
                v1[j] = pool_nz[rng() % 4]; v2[j] = pool_nz[rng() % 4];
            }
            if (rng() & 1) v1[rng() % m1] = pool_nz[rng() % 4];
        } else if (mode == 4) {
            // Skewed [4, 2, 2] with exact {1,2} weights
            for (int j = 0; j < 4; ++j) { v1[j] = (j == 0 ? 2 : 1); v2[j] = 0; }
            for (int j = 4; j < 6; ++j) { v1[j] = 0; v2[j] = (j == 4 ? 2 : 1); }
            for (int j = 6; j < 8; ++j) {
                v1[j] = pool_nz[rng() % 4];
                v2[j] = pool_nz[rng() % 4];
            }
            if (rng() & 1) { v1[rng() % 4] = 2; }
        } else {
            // Uniform Z_7^8
            for (int j = 0; j < D; ++j) {
                v1[j] = (int)(rng() % 7);
                v2[j] = (int)(rng() % 7);
            }
        }
        auto [fs, nproj] = support_and_nproj(v1, v2);
        if (!fs || nproj < 2) continue;
        int sc = score_h49(v1, v2);
        if (sc < 0) continue;
        if (nproj >= 3) n_valid_irred++;
        else n_valid_decomp++;
        if (nproj >= 3 && sc >= 180) {
            cands.push_back({sc, nproj, v1, v2});
        }
    }
    sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.score > b.score; });

    struct SubInfo {
        string label;
        array<int, D> v1, v2;
        int deg, nproj, score;
    };
    int P[6][D], free_cols[6], piv2[2];
    vector<SubInfo> irred_eval;
    set<pair<int,int>> seen_dn;
    int checked = 0;
    for (const auto& c : cands) {
        if (checked >= 200) break;
        if (!build_parity_h49(c.v1, c.v2, P, free_cols, piv2)) continue;
        auto offs = build_offsets_h49(P);
        int deg = (int)offs.size();
        checked++;
        irred_eval.push_back({"irred_fs", c.v1, c.v2, deg, c.nproj, c.score});
    }
    sort(irred_eval.begin(), irred_eval.end(), [](const SubInfo& a, const SubInfo& b) {
        return a.deg != b.deg ? a.deg < b.deg : a.nproj < b.nproj;
    });
    double t_scan = chrono::duration<double>(chrono::steady_clock::now() - t_scan0).count();

    cout << "  \"scan_h49_irred\": {" << endl;
    cout << "    \"trials\": " << n_trials << ", \"valid_irred_sampled\": " << n_valid_irred
         << ", \"valid_decomp_sampled\": " << n_valid_decomp
         << ", \"exact_deg_checked\": " << checked
         << ", \"seconds\": " << fixed << setprecision(3) << t_scan << "," << endl;
    cout << "    \"top_candidates\": [" << endl;
    int n_top = min(10, (int)irred_eval.size());
    for (int i = 0; i < n_top; ++i) {
        const auto& e = irred_eval[i];
        cout << "      {\"rank\": " << (i + 1) << ", \"deg\": " << e.deg
             << ", \"nproj\": " << e.nproj << ", \"coll_score\": " << e.score
             << ", \"v1\": " << arr_json(e.v1) << ", \"v2\": " << arr_json(e.v2) << "}"
             << (i + 1 < n_top ? "," : "") << endl;
    }
    cout << "    ]" << endl;
    cout << "  }," << endl;

    // ========== PHASE 2: Run Greedy + Multi-Start SA on |H|=49 Full-Support Targets ==========
    // First compute exact d=4 |H|=7 best sets of size 15 for [2,2,2,3] and [1,2,3,3]
    auto solve_d4_15 = [](const array<int, 4>& v) -> vector<array<int, 4>> {
        int piv = 0;
        for (int j = 0; j < 4; ++j) if (v[j] != 0) { piv = j; break; }
        int iv = INV7[v[piv]];
        int fc[3], nf = 0;
        for (int j = 0; j < 4; ++j) if (j != piv) fc[nf++] = j;
        int P4[3][4]{};
        for (int i = 0; i < 3; ++i) { P4[i][fc[i]] = 1; P4[i][piv] = mod7(-v[fc[i]] * iv); }
        vector<uint8_t> seen(343, 0);
        vector<int> offs;
        for (int mask = 0; mask < 81; ++mask) {
            int b[4], tmp = mask; bool nz = false;
            for (int j = 0; j < 4; ++j) { b[j] = (tmp % 3) - 1; tmp /= 3; if (b[j]) nz = true; }
            if (!nz) continue;
            int id = 0;
            for (int i = 0; i < 3; ++i) {
                int s = 0;
                for (int j = 0; j < 4; ++j) s += P4[i][j] * b[j];
                id += mod7(s) * POW7[i];
            }
            if (id != 0 && !seen[id]) { seen[id] = 1; offs.push_back(id); }
        }
        mt19937_64 rg(777);
        vector<int> best;
        for (int r = 0; r < 1000; ++r) {
            vector<uint8_t> in(343, 0);
            vector<uint16_t> cf(343, 0);
            vector<int> cur;
            auto add4 = [&](int u) {
                in[u] = 1; cur.push_back(u);
                int u0 = u % 7, u1 = (u / 7) % 7, u2 = u / 49;
                for (int o : offs) {
                    int w = ((u0 + o % 7) % 7) + 7 * ((u1 + (o / 7) % 7) % 7) + 49 * ((u2 + o / 49) % 7);
                    cf[w]++;
                }
            };
            auto rem4 = [&](int u) {
                in[u] = 0;
                int u0 = u % 7, u1 = (u / 7) % 7, u2 = u / 49;
                for (int o : offs) {
                    int w = ((u0 + o % 7) % 7) + 7 * ((u1 + (o / 7) % 7) % 7) + 49 * ((u2 + o / 49) % 7);
                    cf[w]--;
                }
            };
            vector<int> ord(343);
            iota(ord.begin(), ord.end(), 0);
            shuffle(ord.begin(), ord.end(), rg);
            for (int u : ord) if (!in[u] && cf[u] == 0) add4(u);
            for (int it = 0; it < 250 && cur.size() < 15; ++it) {
                int idx = (int)(rg() % cur.size());
                int u = cur[idx];
                rem4(u);
                cur[idx] = cur.back(); cur.pop_back();
                vector<int> freed;
                for (int z = 0; z < 343; ++z) if (!in[z] && cf[z] == 0) freed.push_back(z);
                shuffle(freed.begin(), freed.end(), rg);
                for (int z : freed) if (!in[z] && cf[z] == 0) add4(z);
            }
            if (cur.size() > best.size()) best = cur;
            if (best.size() >= 15) break;
        }
        vector<array<int, 4>> reps;
        for (int c : best) {
            array<int, 4> x{};
            x[fc[0]] = c % 7; x[fc[1]] = (c / 7) % 7; x[fc[2]] = c / 49;
            reps.push_back(x);
        }
        return reps;
    };

    auto r4_a = solve_d4_15({2, 2, 2, 3});
    auto r4_b = solve_d4_15({1, 2, 3, 3});

    struct H49Target {
        string name;
        string kind; // "decomp" or "irred"
        array<int, D> v1, v2;
        bool use_warm;
        vector<array<int, 4>> warm_a, warm_b;
        double sec;
    };
    vector<H49Target> h49_targets;
    // Decomposable full-support targets (4+4, 5+3, 6+2)
    h49_targets.push_back({"decomp_4p4_2223_2223", "decomp_full_support",
        {2,2,2,3,0,0,0,0}, {0,0,0,0,2,2,2,3}, true, r4_a, r4_a, sec_h49});
    h49_targets.push_back({"decomp_4p4_2223_2223_cold", "decomp_full_support",
        {2,2,2,3,0,0,0,0}, {0,0,0,0,2,2,2,3}, false, {}, {}, sec_h49});
    h49_targets.push_back({"decomp_4p4_2223_1233", "decomp_full_support",
        {2,2,2,3,0,0,0,0}, {0,0,0,0,1,2,3,3}, true, r4_a, r4_b, sec_h49});
    h49_targets.push_back({"decomp_5p3_11112_112", "decomp_full_support",
        {1,1,1,1,2,0,0,0}, {0,0,0,0,0,1,1,2}, false, {}, {}, sec_h49 * 0.75});
    h49_targets.push_back({"decomp_6p2_111112_12", "decomp_full_support",
        {1,1,1,1,1,2,0,0}, {0,0,0,0,0,0,1,2}, false, {}, {}, sec_h49 * 0.75});

    // Add balanced higher-nproj irreducible full-support targets (avoiding the K_7 bottleneck of deg=4878)
    h49_targets.push_back({"irred_4_2_1_1_nproj4", "irred_full_support",
        {2,1,1,1,0,0,1,1}, {0,0,0,0,2,1,2,5}, false, {}, {}, sec_h49 * 1.25});
    h49_targets.push_back({"irred_4_2_2_nproj4", "irred_full_support",
        {2,1,1,1,0,0,1,1}, {0,0,0,0,2,1,1,2}, false, {}, {}, sec_h49});
    h49_targets.push_back({"irred_3_3_2_nproj4", "irred_full_support",
        {2,1,1,0,0,0,1,1}, {0,0,0,2,1,1,1,2}, false, {}, {}, sec_h49});
    h49_targets.push_back({"irred_reed_solomon_nproj8", "irred_full_support",
        {2,1,1,1,1,1,1,0}, {0,1,2,3,4,5,6,1}, false, {}, {}, sec_h49});

    // Pick top 1 distinct-degree min-deg irreducible full-support target (deg=4878)
    set<int> used_degs;
    int added_irred = 0;
    for (const auto& e : irred_eval) {
        if (used_degs.count(e.deg)) continue;
        used_degs.insert(e.deg);
        h49_targets.push_back({"irred_fs_deg" + to_string(e.deg) + "_p" + to_string(e.nproj),
            "irred_full_support", e.v1, e.v2, false, {}, {}, sec_h49 * 0.75});
        if (++added_irred >= 1) break;
    }

    cout << "  \"h49_results\": [" << endl;
    int best_h49_M = 0;
    int best_irred_M = 0;
    for (size_t ti = 0; ti < h49_targets.size(); ++ti) {
        const auto& T = h49_targets[ti];
        build_parity_h49(T.v1, T.v2, P, free_cols, piv2);
        auto [fs, nproj] = support_and_nproj(T.v1, T.v2);
        auto offs = build_offsets_h49(P);
        Offs6 O(offs);

        vector<int> warm_cosets;
        if (T.use_warm) {
            for (const auto& a : T.warm_a) {
                for (const auto& b : T.warm_b) {
                    int8_t x[D] = {(int8_t)a[0],(int8_t)a[1],(int8_t)a[2],(int8_t)a[3],
                                   (int8_t)b[0],(int8_t)b[1],(int8_t)b[2],(int8_t)b[3]};
                    int id = 0;
                    for (int i = 0; i < 6; ++i) {
                        int s = 0;
                        for (int j = 0; j < D; ++j) s += P[i][j] * x[j];
                        id += mod7(s) * POW7[i];
                    }
                    warm_cosets.push_back(id);
                }
            }
        }

        auto t0 = chrono::steady_clock::now();
        vector<WorkerResult> wres(n_threads);
        vector<thread> threads;
        for (int w = 0; w < n_threads; ++w) {
            threads.emplace_back([&, w]() {
                wres[w] = run_sa_h49(O, T.use_warm ? &warm_cosets : nullptr,
                                     100000 + (uint64_t)ti * 1000 + w, T.sec);
            });
        }
        for (auto& th : threads) th.join();
        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

        int best_w = 0, g_best = 0, g_sum = 0, g_cnt = 0, tot_it = 0;
        for (int w = 0; w < n_threads; ++w) {
            if (wres[w].best_set.size() > wres[best_w].best_set.size()) best_w = w;
            g_best = max(g_best, wres[w].greedy_best);
            g_sum += wres[w].greedy_sum;
            g_cnt += wres[w].n_restarts;
            tot_it += wres[w].n_iters;
        }
        const auto& bc = wres[best_w].best_set;
        int64_t conf_cnt = verify_h49_cosets_in_z78(T.v1, T.v2, free_cols, bc, offs);
        int K = (int)bc.size();
        int M = 49 * K;
        double root8 = pow((double)M, 1.0 / 8.0);
        vector<int> fc_vec(free_cols, free_cols + 6);
        string wfile = "";
        if (conf_cnt == 0 && (T.name == "decomp_4p4_2223_2223" || T.name == "decomp_4p4_2223_1233" ||
                              T.name == "irred_fs_deg4878_p3")) {
            wfile = "witness_" + T.name + ".txt";
            write_witness_file(out_dir + "/" + wfile, T.name, 49, {T.v1, T.v2}, O.deg, nproj, fc_vec, bc);
        }
        if (conf_cnt == 0 && T.kind == "irred_full_support" && M > best_irred_M) {
            best_irred_M = M;
            wfile = "best_h49_irred_witness.txt";
            write_witness_file(out_dir + "/" + wfile, T.name, 49, {T.v1, T.v2}, O.deg, nproj, fc_vec, bc);
        }
        if (conf_cnt == 0 && M > best_h49_M) {
            best_h49_M = M;
            write_witness_file(out_dir + "/best_h49_witness.txt", T.name, 49, {T.v1, T.v2}, O.deg, nproj, fc_vec, bc);
        }
        cout << "    {\"name\": \"" << T.name << "\", \"kind\": \"" << T.kind
             << "\", \"full_support\": " << (fs ? "true" : "false")
             << ", \"nproj\": " << nproj << ", \"deg\": " << O.deg
             << ", \"v1\": " << arr_json(T.v1) << ", \"v2\": " << arr_json(T.v2)
             << ", \"warm_start\": " << (T.use_warm ? "true" : "false")
             << ", \"warm_K\": " << warm_cosets.size()
             << ", \"greedy_best_K\": " << g_best
             << ", \"greedy_mean_K\": " << fixed << setprecision(2) << (g_cnt ? (double)g_sum / g_cnt : 0.0)
             << ", \"best_K\": " << K << ", \"M\": " << M
             << ", \"M_root8\": " << setprecision(8) << root8
             << ", \"conflicts\": " << conf_cnt
             << ", \"sa_iters_total\": " << tot_it
             << ", \"seconds\": " << setprecision(3) << dt
             << ", \"witness_file\": \"" << wfile << "\"}"
             << (ti + 1 < h49_targets.size() ? "," : "") << endl;
    }
    cout << "  ]," << endl;

    // ========== PHASE 3: Full-Support |H|=7 (|Q|=7^7=823,543) Greedy + Multi-Start SA ==========
    struct H7Target {
        string name;
        string profile;
        array<int, D> v;
    };
    vector<H7Target> h7_targets = {
        {"h7_fs_min_deg_7_1_0", "(0,7,1)", {2,2,2,2,2,2,2,3}},
        {"h7_fs_6_2_0",         "(0,6,2)", {2,2,2,2,2,2,3,3}},
        {"h7_fs_5_3_0",         "(0,5,3)", {2,2,2,2,2,3,3,3}},
        {"h7_fs_chiral_2_3_3",  "(2,3,3)", {1,1,2,2,2,3,3,3}},
    };

    cout << "  \"h7_results\": [" << endl;
    int best_h7_M = 0;
    for (size_t ti = 0; ti < h7_targets.size(); ++ti) {
        const auto& T = h7_targets[ti];
        int P7[7][D], fc7[7], piv7;
        build_parity_h7(T.v, P7, fc7, piv7);
        auto offs = build_offsets_h7(P7);
        Offs7 O(offs);

        auto t0 = chrono::steady_clock::now();
        vector<WorkerResult> wres(n_threads);
        vector<thread> threads;
        for (int w = 0; w < n_threads; ++w) {
            threads.emplace_back([&, w]() {
                wres[w] = run_sa_h7(O, 500000 + (uint64_t)ti * 1000 + w, sec_h7);
            });
        }
        for (auto& th : threads) th.join();
        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

        int best_w = 0, g_best = 0, g_sum = 0, g_cnt = 0, tot_it = 0;
        for (int w = 0; w < n_threads; ++w) {
            if (wres[w].best_set.size() > wres[best_w].best_set.size()) best_w = w;
            g_best = max(g_best, wres[w].greedy_best);
            g_sum += wres[w].greedy_sum;
            g_cnt += wres[w].n_restarts;
            tot_it += wres[w].n_iters;
        }
        const auto& bc = wres[best_w].best_set;
        // Exact coset-graph conflict check
        vector<uint8_t> in_c(N7, 0);
        int64_t conf_cnt = 0;
        for (int c : bc) {
            if (c < 0 || c >= N7 || in_c[c]) { conf_cnt = -1; break; }
            in_c[c] = 1;
        }
        if (conf_cnt == 0) {
            for (int c : bc) {
                int q = c / 343;
                const uint16_t* r0 = add3[c % 343];
                const uint16_t* r1 = add2_x343[q % 49];
                const int* r2 = add2_x16807[q / 49];
                for (int k = 0; k < O.deg; ++k) {
                    if (in_c[r0[O.o0[k]] + r1[O.o1[k]] + r2[O.o2[k]]]) conf_cnt++;
                }
            }
            conf_cnt /= 2;
        }
        int K = (int)bc.size();
        int M = 7 * K;
        double root8 = pow((double)M, 1.0 / 8.0);
        vector<int> fc_vec(fc7, fc7 + 7);
        string wfile = "";
        if (conf_cnt == 0 && M > best_h7_M) {
            best_h7_M = M;
            wfile = "best_h7_witness.txt";
            write_witness_file(out_dir + "/" + wfile, T.name, 7, {T.v}, O.deg, 1, fc_vec, bc);
        }
        cout << "    {\"name\": \"" << T.name << "\", \"profile\": \"" << T.profile
             << "\", \"full_support\": true, \"deg\": " << O.deg
             << ", \"v\": " << arr_json(T.v)
             << ", \"greedy_best_K\": " << g_best
             << ", \"greedy_mean_K\": " << fixed << setprecision(2) << (g_cnt ? (double)g_sum / g_cnt : 0.0)
             << ", \"best_K\": " << K << ", \"M\": " << M
             << ", \"M_root8\": " << setprecision(8) << root8
             << ", \"conflicts\": " << conf_cnt
             << ", \"sa_iters_total\": " << tot_it
             << ", \"seconds\": " << setprecision(3) << dt
             << ", \"witness_file\": \"" << wfile << "\"}"
             << (ti + 1 < h7_targets.size() ? "," : "") << endl;
    }
    cout << "  ]" << endl;
    cout << "}" << endl;
    return 0;
}
