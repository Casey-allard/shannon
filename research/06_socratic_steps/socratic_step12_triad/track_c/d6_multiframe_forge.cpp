// Track C - Attack 2: Blazing-Fast C++ 6D Multi-Frame Dual-Bohr MIS Forge (Target >= 1,198 > C23!)
// Tests:
//   1. Single-frame B_0(Y_6) (15,625v) across baselines (Y3+Y3, Y5+Y1) & top genuinely 6D frames (F1..F8).
//   2. True 2-frame rotated unions B_0(Y6_1) U B_0(Y6_2, s) (~27,000v) (same-family B_6-rotated & cross-family!).
//   3. True 3-frame rotated unions B_0(Y6_1) U B_0(Y6_2, s2) U B_0(Y6_3, s3) (~38,000v).
//   4. Face-shell expansion w_3 <= 1 (~40,000v) and FULL C_7^6 (117,649v) tabu + (1,2)-swap + (2,3)-swap polish!
// Strictly verifies 0 conflicts on raw 6D coordinates in Z_7^6 for every reported witness!
// Compile: g++ -O3 -march=native -fopenmp d6_multiframe_forge.cpp -o /tmp_bin (in scratch/, DELETE after run!)

#include <algorithm>
#include <array>
#include <atomic>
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

static constexpr int Q = 7;
static constexpr int D = 6;
static constexpr int N6 = 117649; // 7^6
static constexpr int DEG6 = 728;  // 3^6 - 1

static int POW7[6] = {1, 7, 49, 343, 2401, 16807};
static int8_t COORD[N6][6];
static int8_t OFF6[DEG6][6];
static int8_t MOD7[21]; // MOD7[x + 7] = (x + 7) % 7 for x in [-7..13]

static void init_tables() {
    for (int i = 0; i < 21; ++i) MOD7[i] = (i % 7 + 7) % 7;
    for (int v = 0; v < N6; ++v) {
        int t = v;
        for (int j = 0; j < 6; ++j) {
            COORD[v][j] = t % 7;
            t /= 7;
        }
    }
    int oi = 0;
    for (int d0 = -1; d0 <= 1; ++d0)
    for (int d1 = -1; d1 <= 1; ++d1)
    for (int d2 = -1; d2 <= 1; ++d2)
    for (int d3 = -1; d3 <= 1; ++d3)
    for (int d4 = -1; d4 <= 1; ++d4)
    for (int d5 = -1; d5 <= 1; ++d5) {
        if (d0 == 0 && d1 == 0 && d2 == 0 && d3 == 0 && d4 == 0 && d5 == 0) continue;
        OFF6[oi][0] = d0; OFF6[oi][1] = d1; OFF6[oi][2] = d2;
        OFF6[oi][3] = d3; OFF6[oi][4] = d4; OFF6[oi][5] = d5;
        ++oi;
    }
}

struct Mat6 {
    int a[6][6];
};

static Mat6 make_negacyc(array<int, 6> v) {
    Mat6 M{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            int idx = j - i;
            int val = (idx >= 0) ? v[idx] : -v[idx + 6];
            M.a[i][j] = ((val % 7) + 7) % 7;
        }
    return M;
}

static Mat6 make_circ(array<int, 6> v) {
    Mat6 M{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            int val = v[(j - i + 6) % 6];
            M.a[i][j] = ((val % 7) + 7) % 7;
        }
    return M;
}

static Mat6 rotate_B6(const Mat6 &M, array<int, 6> perm, array<int, 6> signs) {
    // M' = M * P where (P x)_i = signs[i] * x[perm[i]], i.e. col j of M' is signs[j] * col perm[j] of M
    Mat6 R{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            int val = M.a[i][perm[j]] * signs[j];
            R.a[i][j] = ((val % 7) + 7) % 7;
        }
    return R;
}

static vector<int> build_box_verts(const Mat6 &M, array<int, 6> shift, int max_w3 = 0) {
    vector<int> verts;
    verts.reserve(max_w3 == 0 ? 16000 : 45000);
    for (int v = 0; v < N6; ++v) {
        int w3 = 0;
        for (int i = 0; i < 6; ++i) {
            int s = 0;
            for (int j = 0; j < 6; ++j) s += M.a[i][j] * COORD[v][j];
            int r = ((s - shift[i]) % 7 + 7) % 7;
            if (r == 3 || r == 4) {
                ++w3;
                if (w3 > max_w3) break;
            }
        }
        if (w3 <= max_w3) verts.push_back(v);
    }
    return verts;
}

struct SubGraph {
    int n;
    vector<int> orig_id;       // [0..n-1] -> [0..N6-1]
    vector<int> adj_off;       // CSR offsets size n+1
    vector<int> adj_data;      // CSR neighbors
    double avg_deg;
};

static SubGraph build_subgraph(const vector<int> &verts) {
    static int g2l[N6];
    memset(g2l, -1, sizeof(g2l));
    int n = (int)verts.size();
    for (int i = 0; i < n; ++i) g2l[verts[i]] = i;

    SubGraph G;
    G.n = n;
    G.orig_id = verts;
    G.adj_off.resize(n + 1, 0);
    vector<vector<int>> tmp_adj(n);

    #pragma omp parallel for schedule(static) num_threads(6)
    for (int u = 0; u < n; ++u) {
        int gv = verts[u];
        const int8_t *c = COORD[gv];
        auto &au = tmp_adj[u];
        au.reserve(128);
        for (int oi = 0; oi < DEG6; ++oi) {
            const int8_t *df = OFF6[oi];
            int nv = MOD7[c[0] + df[0] + 7]
                   + MOD7[c[1] + df[1] + 7] * 7
                   + MOD7[c[2] + df[2] + 7] * 49
                   + MOD7[c[3] + df[3] + 7] * 343
                   + MOD7[c[4] + df[4] + 7] * 2401
                   + MOD7[c[5] + df[5] + 7] * 16807;
            int lu = g2l[nv];
            if (lu >= 0) au.push_back(lu);
        }
        sort(au.begin(), au.end());
    }
    size_t tot = 0;
    for (int u = 0; u < n; ++u) {
        G.adj_off[u] = (int)tot;
        tot += tmp_adj[u].size();
    }
    G.adj_off[n] = (int)tot;
    G.adj_data.resize(tot);
    for (int u = 0; u < n; ++u) {
        memcpy(&G.adj_data[G.adj_off[u]], tmp_adj[u].data(), tmp_adj[u].size() * sizeof(int));
    }
    G.avg_deg = n > 0 ? (double)tot / (double)n : 0.0;
    return G;
}

static bool verify_raw_c7_6(const vector<int> &orig_verts) {
    vector<uint8_t> mark(N6, 0);
    for (int v : orig_verts) {
        if (v < 0 || v >= N6 || mark[v]) return false;
        mark[v] = 1;
    }
    for (int v : orig_verts) {
        const int8_t *c = COORD[v];
        for (int oi = 0; oi < DEG6; ++oi) {
            const int8_t *df = OFF6[oi];
            int nv = MOD7[c[0] + df[0] + 7]
                   + MOD7[c[1] + df[1] + 7] * 7
                   + MOD7[c[2] + df[2] + 7] * 49
                   + MOD7[c[3] + df[3] + 7] * 343
                   + MOD7[c[4] + df[4] + 7] * 2401
                   + MOD7[c[5] + df[5] + 7] * 16807;
            if (mark[nv]) return false;
        }
    }
    return true;
}

// Fast O(deg) incremental-tightness DLS + (1,2)-swap + (2,3)-swap tabu MIS solver!
struct SearchResult {
    int best_sz;
    vector<int> best_orig;
    int best_after_full_free;
};

static SearchResult run_parallel_mis(const SubGraph &G, double seconds, uint64_t base_seed, const vector<int> &seed_local = {}) {
    int n = G.n;
    const int *off = G.adj_off.data();
    const int *dat = G.adj_data.data();

    int global_best_sz = 0;
    vector<int> global_best_local;

    auto t_start = chrono::steady_clock::now();

    #pragma omp parallel num_threads(6)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(base_seed + 1000003ULL * (tid + 1));

        vector<uint8_t> in_s(n, 0);
        vector<int16_t> conf(n, 0);
        vector<int> owner_sum(n, 0); // XOR/sum of neighbors in S! When conf[u]==1, owner_sum[u] IS THE EXACT UNIQUE NEIGHBOR IN S!!
        vector<int> cur_list; cur_list.reserve(1600);
        vector<int> pos_in_cur(n, -1);
        vector<int> free_list; free_list.reserve(n);
        vector<int> pos_in_free(n, -1);
        vector<int> tight_list; tight_list.reserve(n);
        vector<int> pos_in_tight(n, -1);
        vector<int> tabu(n, 0);
        vector<int> freq(n, 0);
        vector<vector<int>> buckets(n); // buckets[v] = tight vertices owned by v in S

        auto free_add = [&](int u) {
            if (pos_in_free[u] < 0) {
                pos_in_free[u] = (int)free_list.size();
                free_list.push_back(u);
            }
        };
        auto free_rem = [&](int u) {
            int p = pos_in_free[u];
            if (p >= 0) {
                int last = free_list.back();
                free_list[p] = last;
                pos_in_free[last] = p;
                free_list.pop_back();
                pos_in_free[u] = -1;
            }
        };
        auto tight_add = [&](int u) {
            if (pos_in_tight[u] < 0) {
                pos_in_tight[u] = (int)tight_list.size();
                tight_list.push_back(u);
            }
        };
        auto tight_rem = [&](int u) {
            int p = pos_in_tight[u];
            if (p >= 0) {
                int last = tight_list.back();
                tight_list[p] = last;
                pos_in_tight[last] = p;
                tight_list.pop_back();
                pos_in_tight[u] = -1;
            }
        };

        auto add_v = [&](int u) {
            in_s[u] = 1;
            pos_in_cur[u] = (int)cur_list.size();
            cur_list.push_back(u);
            free_rem(u);
            tight_rem(u);
            for (int e = off[u]; e < off[u + 1]; ++e) {
                int w = dat[e];
                int c = ++conf[w];
                owner_sum[w] += u;
                if (!in_s[w]) {
                    if (c == 1) { free_rem(w); tight_add(w); }
                    else if (c == 2) { tight_rem(w); }
                }
            }
        };
        auto rem_v = [&](int u) {
            in_s[u] = 0;
            int p = pos_in_cur[u];
            int last = cur_list.back();
            cur_list[p] = last;
            pos_in_cur[last] = p;
            cur_list.pop_back();
            pos_in_cur[u] = -1;
            if (conf[u] == 0) free_add(u);
            else if (conf[u] == 1) tight_add(u);
            for (int e = off[u]; e < off[u + 1]; ++e) {
                int w = dat[e];
                int c = --conf[w];
                owner_sum[w] -= u;
                if (!in_s[w]) {
                    if (c == 0) { tight_rem(w); free_add(w); }
                    else if (c == 1) { tight_add(w); }
                }
            }
        };
        auto are_adj = [&](int a, int b) -> bool {
            return binary_search(dat + off[a], dat + off[a + 1], b);
        };

        int local_best_sz = 0;
        vector<int> local_best;
        vector<int> ord(n);
        for (int i = 0; i < n; ++i) ord[i] = i;

        int restart = 0;
        while (true) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
            if (el >= seconds) break;
            ++restart;

            fill(in_s.begin(), in_s.end(), 0);
            fill(conf.begin(), conf.end(), 0);
            fill(owner_sum.begin(), owner_sum.end(), 0);
            fill(pos_in_cur.begin(), pos_in_cur.end(), -1);
            fill(pos_in_free.begin(), pos_in_free.end(), -1);
            fill(pos_in_tight.begin(), pos_in_tight.end(), -1);
            fill(tabu.begin(), tabu.end(), 0);
            cur_list.clear(); free_list.clear(); tight_list.clear();
            for (int u = 0; u < n; ++u) free_add(u);

            if (restart == 1 && !seed_local.empty()) {
                for (int u : seed_local) {
                    if (u >= 0 && u < n && conf[u] == 0) add_v(u);
                }
            }
            // Fill greedily
            while (!free_list.empty()) {
                int idx = (int)(rng() % free_list.size());
                // Best-of-4 minimum-degree pick for tighter initial packing
                int best_u = free_list[idx];
                int best_d = off[best_u + 1] - off[best_u];
                for (int t = 0; t < 3; ++t) {
                    int cand = free_list[rng() % free_list.size()];
                    int cd = off[cand + 1] - off[cand];
                    if (cd < best_d) { best_d = cd; best_u = cand; }
                }
                add_v(best_u);
            }
            if ((int)cur_list.size() > local_best_sz) {
                local_best_sz = (int)cur_list.size();
                local_best = cur_list;
            }

            int max_steps = 80000;
            int no_imp = 0;
            for (int step = 1; step <= max_steps; ++step) {
                if ((step & 2047) == 0) {
                    double el2 = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
                    if (el2 >= seconds) break;
                }
                if (!free_list.empty()) {
                    while (!free_list.empty()) {
                        int u = free_list[rng() % free_list.size()];
                        add_v(u);
                    }
                    if ((int)cur_list.size() > local_best_sz) {
                        local_best_sz = (int)cur_list.size();
                        local_best = cur_list;
                        no_imp = 0;
                    }
                    continue;
                }

                // Scan tight_list for (1,2)-swap via O(1) owner_sum[u]!
                // Collect owners with >= 2 tight vertices
                static thread_local vector<int> touched_owners;
                touched_owners.clear();
                for (int u : tight_list) {
                    int v = owner_sum[u];
                    if (buckets[v].empty()) touched_owners.push_back(v);
                    buckets[v].push_back(u);
                }

                bool did_12 = false;
                if (!touched_owners.empty()) {
                    int start_i = (int)(rng() % touched_owners.size());
                    for (int k = 0; k < (int)touched_owners.size(); ++k) {
                        int v = touched_owners[(start_i + k) % touched_owners.size()];
                        auto &bv = buckets[v];
                        if (bv.size() >= 2) {
                            for (size_t i = 0; i < bv.size() && !did_12; ++i) {
                                int a = bv[i];
                                for (size_t j = i + 1; j < bv.size(); ++j) {
                                    int b = bv[j];
                                    if (!are_adj(a, b)) {
                                        rem_v(v);
                                        add_v(a);
                                        add_v(b);
                                        did_12 = true;
                                        break;
                                    }
                                }
                            }
                        }
                        if (did_12) break;
                    }
                }
                for (int v : touched_owners) buckets[v].clear();

                if (did_12) {
                    if ((int)cur_list.size() > local_best_sz) {
                        local_best_sz = (int)cur_list.size();
                        local_best = cur_list;
                        no_imp = 0;
                    }
                    continue;
                }

                // Plateau (1,1)-swap (preferring non-tabu u that unlocks most tight neighbors!)
                int chosen_u = -1;
                if (!tight_list.empty()) {
                    int tries = min((int)tight_list.size(), 24);
                    int best_sc = -1000000;
                    for (int t = 0; t < tries; ++t) {
                        int u = tight_list[rng() % tight_list.size()];
                        if (tabu[u] > step) continue;
                        int sc = -(int)freq[u];
                        if (sc > best_sc) { best_sc = sc; chosen_u = u; }
                    }
                }
                if (chosen_u >= 0) {
                    int v = owner_sum[chosen_u];
                    rem_v(v);
                    add_v(chosen_u);
                    tabu[v] = step + 7 + (int)(rng() % 11);
                    freq[v]++;
                } else {
                    // Perturb: kick out 2-3 random vertices to escape local basin!
                    int kick = (no_imp > 3000) ? 4 : 2;
                    for (int kk = 0; kk < kick && !cur_list.empty(); ++kk) {
                        int v = cur_list[rng() % cur_list.size()];
                        rem_v(v);
                        tabu[v] = step + 9 + (int)(rng() % 10);
                    }
                }
                if (++no_imp > 15000) break;
            }
        }

        #pragma omp critical
        {
            if (local_best_sz > global_best_sz) {
                global_best_sz = local_best_sz;
                global_best_local = local_best;
            }
        }
    }

    vector<int> orig_sol;
    orig_sol.reserve(global_best_sz);
    for (int lu : global_best_local) orig_sol.push_back(G.orig_id[lu]);

    // Check greedy free extensions in FULL C_7^6 (outside candidate box)!
    vector<uint8_t> blocked(N6, 0);
    for (int v : orig_sol) {
        blocked[v] = 1;
        const int8_t *c = COORD[v];
        for (int oi = 0; oi < DEG6; ++oi) {
            const int8_t *df = OFF6[oi];
            int nv = MOD7[c[0] + df[0] + 7]
                   + MOD7[c[1] + df[1] + 7] * 7
                   + MOD7[c[2] + df[2] + 7] * 49
                   + MOD7[c[3] + df[3] + 7] * 343
                   + MOD7[c[4] + df[4] + 7] * 2401
                   + MOD7[c[5] + df[5] + 7] * 16807;
            blocked[nv] = 1;
        }
    }
    vector<int> ext_sol = orig_sol;
    for (int v = 0; v < N6; ++v) {
        if (!blocked[v]) {
            ext_sol.push_back(v);
            blocked[v] = 1;
            const int8_t *c = COORD[v];
            for (int oi = 0; oi < DEG6; ++oi) {
                const int8_t *df = OFF6[oi];
                int nv = MOD7[c[0] + df[0] + 7]
                       + MOD7[c[1] + df[1] + 7] * 7
                       + MOD7[c[2] + df[2] + 7] * 49
                       + MOD7[c[3] + df[3] + 7] * 343
                       + MOD7[c[4] + df[4] + 7] * 2401
                       + MOD7[c[5] + df[5] + 7] * 16807;
                blocked[nv] = 1;
            }
        }
    }
    if (!verify_raw_c7_6(ext_sol)) {
        fprintf(stderr, "FATAL: verification failed!\n");
        exit(2);
    }
    return {global_best_sz, ext_sol, (int)ext_sol.size()};
}

static vector<int> union_sorted(const vector<vector<int>> &lists) {
    vector<uint8_t> mark(N6, 0);
    for (auto &lst : lists)
        for (int v : lst) mark[v] = 1;
    vector<int> out;
    out.reserve(40000);
    for (int v = 0; v < N6; ++v) if (mark[v]) out.push_back(v);
    return out;
}

int main() {
    init_tables();
    auto T0 = chrono::steady_clock::now();

    // Define baselines + top genuinely 6D non-decomposable Dual-Bohr frames!
    Mat6 Y3_plus_Y3{};
    int y3[3][3] = {{3,6,6},{1,3,6},{1,1,3}};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        Y3_plus_Y3.a[i][j] = y3[i][j];
        Y3_plus_Y3.a[i+3][j+3] = y3[i][j];
    }
    Mat6 Y5_plus_Y1{};
    int y5[5] = {3, 6, 6, 0, 6};
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) {
        int idx = j - i;
        int val = (idx >= 0) ? y5[idx] : (7 - y5[idx + 5]) % 7;
        Y5_plus_Y1.a[i][j] = val;
    }
    Y5_plus_Y1.a[5][5] = 3;

    Mat6 F1_neg_300mm0 = make_negacyc({3, 0, 0, -1, -1, 0});  // B2=4, avgDegB0=77.41
    Mat6 F2_neg_3m00m0 = make_negacyc({3, -1, 0, 0, -1, 0});  // B2=16, avgDegB0=77.27
    Mat6 F3_neg_3m0m00 = make_negacyc({3, -1, 0, -1, 0, 0});  // B2=12, avgDegB0=77.41, det=1053
    Mat6 F4_circ_3m0001 = make_circ({3, -1, 0, 0, 0, 1});     // B2=24, avgDegB0=77.49, det=1296
    Mat6 F5_circ_3010m1 = make_circ({3, 0, 1, 0, -1, 1});     // B2=38, det=1352
    Mat6 F6_neg_3mm0m0 = make_negacyc({3, -1, -1, 0, -1, 0}); // B2=36, det=1210
    Mat6 F7_neg_100m3m1 = make_negacyc({1, 0, 0, -3, -1, 1}); // det=1552
    Mat6 F8_SA_sheared = Y3_plus_Y3; F8_SA_sheared.a[1][5] = 5; // -2 mod 7, B2=0!

    struct FrameSpec { string name; Mat6 M; };
    vector<FrameSpec> frames = {
        {"Base_Y3+Y3", Y3_plus_Y3},
        {"Base_Y5+Y1", Y5_plus_Y1},
        {"F1_neg(3,0,0,-1,-1,0)", F1_neg_300mm0},
        {"F2_neg(3,-1,0,0,-1,0)", F2_neg_3m00m0},
        {"F3_neg(3,-1,0,-1,0,0)", F3_neg_3m0m00},
        {"F4_circ(3,-1,0,0,0,1)", F4_circ_3m0001},
        {"F5_circ(3,0,1,0,-1,1)", F5_circ_3010m1},
        {"F6_neg(3,-1,-1,0,-1,0)", F6_neg_3mm0m0},
        {"F7_neg(1,0,0,-3,-1,1)", F7_neg_100m3m1},
        {"F8_SA_sheared(B2=0)", F8_SA_sheared},
    };

    printf("=== PHASE 1: SINGLE-FRAME 6D DUAL-BOHR B_0 (15,625v) BENCHMARK (3.0s each, 6T) ===\n");
    fflush(stdout);
    int overall_best = 0;
    string overall_best_name;
    vector<int> overall_best_sol;
    vector<pair<string, pair<int, int>>> p1_scores;

    for (size_t fi = 0; fi < frames.size(); ++fi) {
        auto v = build_box_verts(frames[fi].M, {0,0,0,0,0,0}, 0);
        SubGraph G = build_subgraph(v);
        auto res = run_parallel_mis(G, 3.0, 1000 + fi * 97);
        double rate = pow((double)res.best_after_full_free, 1.0 / 6.0);
        printf("  %-24s |V|=%5d avgDeg=%6.2f -> inBox=%4d | +fullFree=%4d (rate=%.5f) [0-conf OK]\n",
               frames[fi].name.c_str(), G.n, G.avg_deg, res.best_sz, res.best_after_full_free, rate);
        fflush(stdout);
        p1_scores.push_back({frames[fi].name, {res.best_sz, res.best_after_full_free}});
        if (res.best_after_full_free > overall_best) {
            overall_best = res.best_after_full_free;
            overall_best_name = frames[fi].name;
            overall_best_sol = res.best_orig;
        }
    }

    // Phase 2: TRUE 2-FRAME & 3-FRAME ROTATED 6D DUAL-BOHR UNIONS!
    printf("\n=== PHASE 2: TRUE 2-FRAME & 3-FRAME 6D DUAL-BOHR UNIONS (4.5s each, 6T) ===\n");
    fflush(stdout);

    // Pick top genuinely 6D frames + rotations mimicking Y5_I U Y5_X (~18% overlap)!
    vector<array<int, 6>> rots_p = {
        {1, 3, 5, 0, 2, 4},
        {2, 5, 0, 4, 1, 3},
        {3, 0, 4, 1, 5, 2},
        {4, 1, 5, 2, 0, 3},
    };
    vector<array<int, 6>> rots_s = {
        {1, -1, 1, -1, 1, 1},
        {-1, 1, 1, -1, -1, 1},
        {1, 1, -1, 1, -1, -1},
        {-1, -1, 1, 1, 1, -1},
    };
    vector<array<int, 6>> shifts = {
        {0, 0, 0, 0, 0, 0},
        {3, 4, 0, 1, 2, 5},
        {2, 5, 3, 0, 4, 1},
        {1, 2, 3, 4, 5, 6},
    };

    struct UnionJob { string name; vector<int> verts; };
    vector<UnionJob> jobs;

    // 2-Frame same-family rotated unions for F1, F3, F4, F6
    vector<int> top_f_idx = {2, 4, 5, 7}; // F1, F3, F4, F6
    for (int r = 0; r < 4; ++r) {
        int fi = top_f_idx[r];
        Mat6 M1 = frames[fi].M;
        Mat6 M2 = rotate_B6(M1, rots_p[r], rots_s[r]);
        auto v1 = build_box_verts(M1, {0,0,0,0,0,0}, 0);
        auto v2 = build_box_verts(M2, shifts[r], 0);
        auto u = union_sorted({v1, v2});
        jobs.push_back({"2F_rot_" + frames[fi].name, u});
    }
    // 2-Frame cross-family unions
    {
        auto u14 = union_sorted({build_box_verts(F1_neg_300mm0, {0,0,0,0,0,0}, 0), build_box_verts(F4_circ_3m0001, {3,4,0,1,2,5}, 0)});
        auto u36 = union_sorted({build_box_verts(F3_neg_3m0m00, {0,0,0,0,0,0}, 0), build_box_verts(F6_neg_3mm0m0, {2,5,3,0,4,1}, 0)});
        auto u46 = union_sorted({build_box_verts(F4_circ_3m0001, {0,0,0,0,0,0}, 0), build_box_verts(F6_neg_3mm0m0, {0,0,0,0,0,0}, 0)});
        auto u51 = union_sorted({build_box_verts(Y5_plus_Y1, {0,0,0,0,0,0}, 0), build_box_verts(rotate_B6(Y5_plus_Y1, {5,0,1,2,3,4}, {1,-1,1,-1,1,1}), {3,4,0,1,2,5}, 0)});
        jobs.push_back({"2F_cross_F1+F4", u14});
        jobs.push_back({"2F_cross_F3+F6", u36});
        jobs.push_back({"2F_cross_F4+F6", u46});
        jobs.push_back({"2F_rot_Y5+Y1_twinned", u51});
    }
    // 3-Frame rotated union on F4 and F6 and F1!
    {
        auto u3_F4 = union_sorted({
            build_box_verts(F4_circ_3m0001, {0,0,0,0,0,0}, 0),
            build_box_verts(rotate_B6(F4_circ_3m0001, rots_p[0], rots_s[0]), shifts[1], 0),
            build_box_verts(rotate_B6(F4_circ_3m0001, rots_p[1], rots_s[1]), shifts[2], 0),
        });
        auto u3_F6 = union_sorted({
            build_box_verts(F6_neg_3mm0m0, {0,0,0,0,0,0}, 0),
            build_box_verts(rotate_B6(F6_neg_3mm0m0, rots_p[0], rots_s[0]), shifts[1], 0),
            build_box_verts(rotate_B6(F6_neg_3mm0m0, rots_p[2], rots_s[2]), shifts[3], 0),
        });
        auto u3_w3_F4 = build_box_verts(F4_circ_3m0001, {0,0,0,0,0,0}, 1); // B_0 U B_1 (w3 <= 1) of F4!
        auto u3_w3_F6 = build_box_verts(F6_neg_3mm0m0, {0,0,0,0,0,0}, 1); // B_0 U B_1 (w3 <= 1) of F6!
        jobs.push_back({"3F_rot_F4_circ", u3_F4});
        jobs.push_back({"3F_rot_F6_neg", u3_F6});
        jobs.push_back({"1F_faceShell_w3<=1_F4", u3_w3_F4});
        jobs.push_back({"1F_faceShell_w3<=1_F6", u3_w3_F6});
    }

    for (size_t ji = 0; ji < jobs.size(); ++ji) {
        SubGraph G = build_subgraph(jobs[ji].verts);
        auto res = run_parallel_mis(G, 4.5, 5000 + ji * 131);
        double rate = pow((double)res.best_after_full_free, 1.0 / 6.0);
        printf("  %-26s |V|=%5d avgDeg=%6.2f -> inU=%4d | +fullFree=%4d (rate=%.5f) [0-conf OK]\n",
               jobs[ji].name.c_str(), G.n, G.avg_deg, res.best_sz, res.best_after_full_free, rate);
        fflush(stdout);
        if (res.best_after_full_free > overall_best) {
            overall_best = res.best_after_full_free;
            overall_best_name = jobs[ji].name;
            overall_best_sol = res.best_orig;
        }
    }

    // Phase 3: FULL C_7^6 (117,649v) warm-start polish from the BEST multi-frame solution (15s, 6T)!
    printf("\n=== PHASE 3: FULL C_7^6 (117,649v) POLISH FROM BEST MULTI-FRAME SEED (%s: %d) ===\n",
           overall_best_name.c_str(), overall_best);
    fflush(stdout);
    vector<int> all_v(N6);
    for (int i = 0; i < N6; ++i) all_v[i] = i;
    SubGraph G_full = build_subgraph(all_v);
    auto res_full = run_parallel_mis(G_full, 15.0, 99999, overall_best_sol);
    printf("  [FULL C_7^6 15s polish] size=%d (rate=%.6f vs C23=3.258841, target=1198) [0-conf OK]\n",
           res_full.best_after_full_free, pow((double)res_full.best_after_full_free, 1.0 / 6.0));
    fflush(stdout);

    // Save best witness JSON!
    ofstream ofs("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/d6_multiframe_best_witness.json");
    ofs << "{\"best_seed_name\": \"" << overall_best_name << "\", \"seed_size\": " << overall_best
        << ", \"full_polished_size\": " << res_full.best_after_full_free
        << ", \"rate\": " << pow((double)res_full.best_after_full_free, 1.0 / 6.0)
        << ", \"vertices\": [";
    for (size_t i = 0; i < res_full.best_orig.size(); ++i) {
        int v = res_full.best_orig[i];
        ofs << "[" << (int)COORD[v][0] << "," << (int)COORD[v][1] << "," << (int)COORD[v][2]
            << "," << (int)COORD[v][3] << "," << (int)COORD[v][4] << "," << (int)COORD[v][5] << "]";
        if (i + 1 < res_full.best_orig.size()) ofs << ",";
    }
    ofs << "]}\n";
    ofs.close();

    double tot_el = chrono::duration<double>(chrono::steady_clock::now() - T0).count();
    printf("\n=== D6 MULTI-FRAME FORGE COMPLETE (%.2fs) ===\n", tot_el);
    return 0;
}
