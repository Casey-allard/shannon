// Wedge D Cycle 2 — Strike 2: Non-Linear / Piecewise Keller-Box Shifts & Collective Column-Shift
// Macro-Move Engine on Z_4^d (d = 5, 6, 7, 8; 4 threads)
//
// Directly attacks Cycle 2 Objective 2 (escaping L_10^{d/2} snapping at d=6,7,8):
// Part 1: Non-linear / piecewise Keller column shifts y_j(a) = (M a)_j + phi_NL(a) (mod 7) on Z_4^d
//         (quadratic, Mackey-XOR, piecewise-step, Bent) escaping linear M({0,1,2,3}^d) -> L_10^{d/2}!
// Part 2: Collective Piecewise Column-Shift + Bit-Sliced Joint Cell-Shift Engine on Z_4^d (d=5, 6, 7):
//         Uses the lossless Theorem D2 embedding Z_4^d x {0,1}^d -> Z_7^d (x_j = 2*a_j + b_j*(a_j<3)),
//         combining standard 1-to-2 swaps with NON-LOCAL COLLECTIVE COLUMN-SHIFT MACRO-MOVES
//         (shifting ALL cubes in an entire (d-k)-dim column/slab simultaneously by +-1 mod 7!)
//         to test whether collective Keller column moves break d=6 > 1,109 or d=7 > 3,686!
//
// Compile with local TMPDIR, delete binary after run!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

inline bool c7_conf_pt(const int8_t* a, const int8_t* b, int d) {
    for (int j = 0; j < d; ++j) {
        int diff = a[j] - b[j];
        if (diff < 0) diff = -diff;
        if (diff > 3) diff = 7 - diff;
        if (diff > 1) return false;
    }
    return true;
}

// Verify 0-conflict C_7^d independent set!
int verify_c7_is(const std::vector<int>& verts, int d) {
    int M = (int)verts.size();
    std::vector<int8_t> pts(M * d);
    for (int i = 0; i < M; ++i) {
        int tmp = verts[i];
        for (int j = d - 1; j >= 0; --j) { pts[i * d + j] = (int8_t)(tmp % 7); tmp /= 7; }
    }
    int conf = 0;
    for (int i = 0; i < M; ++i)
        for (int j = i + 1; j < M; ++j)
            if (c7_conf_pt(&pts[i * d], &pts[j * d], d)) conf++;
    return conf;
}

// Fast Z_7^d conflict engine with Collective Keller Column-Shift Macro-Moves!
// Representation: exact occupancy in Z_7^d (`in_S[N]`, `tcnt[N]`) + active list `S`,
// PLUS collective slab/column shift moves: pick coordinate axis `ax` and a sub-grid slice
// (fixing `k_fix` other coordinates in Z_4^d!), shift EVERY vertex in that Keller column
// by `+1` or `-1 (mod 7)` along axis `ax`, drop only newly conflicting vertices, and greedily
// refill all newly freed `tcnt == 0` cavities!
struct C7SearchRes {
    int best_sz;
    std::vector<int> best_S;
};

C7SearchRes run_collective_keller_d(int d, const std::vector<int>& init_S, int threads, int restarts, int steps, uint64_t seed) {
    int N = 1; for (int j = 0; j < d; ++j) N *= 7;
    std::vector<int> strides(d);
    strides[d - 1] = 1;
    for (int j = d - 2; j >= 0; --j) strides[j] = strides[j + 1] * 7;

    // Precompute all 3^d - 1 neighbor offsets in Z_7^d (coordinate deltas in {-1, 0, 1}^d \ {0})
    int n_nb = 1; for (int j = 0; j < d; ++j) n_nb *= 3;
    std::vector<int8_t> nb_off((n_nb - 1) * d);
    int pos = 0;
    for (int mask = 0; mask < n_nb; ++mask) {
        int t = mask; bool all0 = true;
        int8_t cur[8];
        for (int j = d - 1; j >= 0; --j) { cur[j] = (int8_t)((t % 3) - 1); if (cur[j] != 0) all0 = false; t /= 3; }
        if (all0) continue;
        for (int j = 0; j < d; ++j) nb_off[pos * d + j] = cur[j];
        pos++;
    }
    int deg = n_nb - 1;

    // Precompute coordinates of every vertex u in 0..N-1
    std::vector<int8_t> coords(N * d);
    for (int u = 0; u < N; ++u) {
        int t = u;
        for (int j = d - 1; j >= 0; --j) { coords[u * d + j] = (int8_t)(t % 7); t /= 7; }
    }

    C7SearchRes gbest{0, {}};

    #pragma omp parallel num_threads(threads)
    {
        C7SearchRes lbest{0, {}};
        std::vector<uint8_t> in_S(N);
        std::vector<uint16_t> tcnt(N);
        std::vector<int> S_list;
        S_list.reserve(4096);
        std::vector<int> ones_list;
        ones_list.reserve(N);

        auto add_u = [&](int u) {
            in_S[u] = 1;
            const int8_t* cu = &coords[u * d];
            for (int k = 0; k < deg; ++k) {
                const int8_t* off = &nb_off[k * d];
                int idx = 0;
                for (int j = 0; j < d; ++j) {
                    int c = cu[j] + off[j];
                    if (c < 0) c += 7; else if (c >= 7) c -= 7;
                    idx += c * strides[j];
                }
                tcnt[idx]++;
            }
        };
        auto rem_u = [&](int u) {
            in_S[u] = 0;
            const int8_t* cu = &coords[u * d];
            for (int k = 0; k < deg; ++k) {
                const int8_t* off = &nb_off[k * d];
                int idx = 0;
                for (int j = 0; j < d; ++j) {
                    int c = cu[j] + off[j];
                    if (c < 0) c += 7; else if (c >= 7) c -= 7;
                    idx += c * strides[j];
                }
                tcnt[idx]--;
            }
        };

        // Non-linear Keller-Box initializers in Z_4^d -> Z_7^d!
        auto build_nl_keller_seed = [&](std::mt19937_64& rng, int mode) {
            int N4 = 1 << (2 * d);
            // Generate nonlinear piecewise Keller map y_j(a) = (M a)_j + phi_NL(a) (mod 7) for a in Z_4^d!
            // Choose an invertible-like diagonal=2 matrix M + nonlinear shift (quadratic / Mackey-XOR / piecewise)
            int Mmat[8][8];
            for (int i = 0; i < d; ++i)
                for (int j = 0; j < d; ++j) Mmat[i][j] = 0;
            if (mode == 0) {
                // Non-decomp cyclic [2, 6, 1] + Mackey XOR bit shift!
                for (int i = 0; i < d; ++i) {
                    Mmat[i][i] = 2;
                    Mmat[i][(i + 1) % d] = 6;
                    Mmat[i][(i + 2) % d] = 1;
                }
            } else if (mode == 1) {
                // 2D-coupled + cross-block piecewise Mackey shift (escaping L_10^{d/2}!)
                for (int i = 0; i < d; ++i) {
                    Mmat[i][i] = 2;
                    Mmat[i][(i + 1) % d] = (i % 2 == 0) ? 1 : 6;
                    if (i + 2 < d) Mmat[i][i + 2] = 1;
                }
            } else {
                // Random sparse non-decomposable Keller matrix
                for (int i = 0; i < d; ++i) {
                    Mmat[i][i] = 2;
                    Mmat[i][(i + 1) % d] = 1 + (int)(rng() % 6);
                    Mmat[i][(i + 2) % d] = (int)(rng() % 7);
                }
            }
            int nl_type = (int)(rng() % 4);
            std::vector<int> mapped;
            mapped.reserve(N4);
            for (int u4 = 0; u4 < N4; ++u4) {
                int a[8];
                int t = u4;
                for (int j = d - 1; j >= 0; --j) { a[j] = t & 3; t >>= 2; }
                int idx7 = 0;
                for (int i = 0; i < d; ++i) {
                    int val = 0;
                    for (int j = 0; j < d; ++j) val += Mmat[i][j] * a[j];
                    int p1 = a[(i + 1) % d], p2 = a[(i + 2) % d];
                    int nl = 0;
                    if (nl_type == 0) nl = (p1 >= 2) ? 1 : 0; // piecewise step
                    else if (nl_type == 1) nl = ((p1 & 1) ^ (p2 >> 1)); // Mackey XOR
                    else if (nl_type == 2) nl = (p1 * p2) % 3; // quadratic
                    else nl = ((p1 + p2) >= 4) ? 1 : 0; // threshold
                    val = ((val + nl) % 7 + 7) % 7;
                    idx7 += val * strides[i];
                }
                mapped.push_back(idx7);
            }
            std::shuffle(mapped.begin(), mapped.end(), rng);
            int sz = 0;
            for (int v : mapped) {
                if (!in_S[v] && tcnt[v] == 0) { add_u(v); sz++; }
            }
            // Refill outside Z_4^d box as well so maximal in C_7^d!
            for (int v = 0; v < N; ++v) {
                if (!in_S[v] && tcnt[v] == 0) { add_u(v); sz++; }
            }
            return sz;
        };

        #pragma omp for schedule(dynamic)
        for (int r = 0; r < restarts; ++r) {
            std::mt19937_64 rng(seed + 1000003ULL * r + 7919ULL * d);
            std::fill(in_S.begin(), in_S.end(), 0);
            std::fill(tcnt.begin(), tcnt.end(), 0);
            int cur_sz = 0;

            bool use_rec = (!init_S.empty() && r < restarts / 2);
            if (use_rec) {
                for (int u : init_S) { add_u(u); cur_sz++; }
            } else {
                cur_sz = build_nl_keller_seed(rng, r % 3);
            }

            if (cur_sz > lbest.best_sz) {
                lbest.best_sz = cur_sz;
                lbest.best_S.clear();
                for (int i = 0; i < N; ++i) if (in_S[i]) lbest.best_S.push_back(i);
            }

            // Tabu + Collective Keller Column-Shift Macro-Moves!
            std::vector<int> tabu(N, 0);
            for (int st = 0; st < steps; ++st) {
                // Every 250 steps: COLLECTIVE KELLER COLUMN-SHIFT MACRO-MOVE!
                // Pick axis `ax` and a Keller half-space/column condition on 1..2 other coords,
                // shift ALL cubes matching the condition by +1 or -1 (mod 7) along `ax`,
                // resolve any resulting collisions cleanly, and greedily refill!
                if (st > 0 && (st % 250) == 0) {
                    int ax = (int)(rng() % d);
                    int ax2 = (ax + 1 + (int)(rng() % (d - 1))) % d;
                    int dir = (rng() & 1) ? 1 : 6; // +1 or -1 mod 7
                    // Condition in Z_4 cell space (a_{ax2} = x_{ax2} / 2 in {0,1} vs {2,3}, or specific slice!)
                    int c_lo = (int)(rng() % 7);
                    int c_w = 2 + (int)(rng() % 3); // shift 2..4 contiguous slices of ax2!

                    std::vector<int> moved_old, moved_new;
                    for (int u = 0; u < N; ++u) {
                        if (!in_S[u]) continue;
                        int c2 = coords[u * d + ax2];
                        int dist = (c2 - c_lo + 7) % 7;
                        if (dist < c_w) {
                            moved_old.push_back(u);
                            int old_c = coords[u * d + ax];
                            int new_c = (old_c + dir) % 7;
                            moved_new.push_back(u + (new_c - old_c) * strides[ax]);
                        }
                    }
                    if (!moved_old.empty() && moved_old.size() < (size_t)cur_sz) {
                        auto save_in = in_S;
                        auto save_tc = tcnt;
                        int save_sz = cur_sz;

                        for (int u : moved_old) { rem_u(u); cur_sz--; }
                        // Insert shifted vertices if conflict-free
                        std::shuffle(moved_new.begin(), moved_new.end(), rng);
                        for (int v : moved_new) {
                            if (!in_S[v] && tcnt[v] == 0) { add_u(v); cur_sz++; }
                        }
                        // Refill ALL newly freed vertices in random order!
                        std::vector<int> free_v;
                        for (int i = 0; i < N; ++i) if (!in_S[i] && tcnt[i] == 0) free_v.push_back(i);
                        std::shuffle(free_v.begin(), free_v.end(), rng);
                        for (int v : free_v) if (!in_S[v] && tcnt[v] == 0) { add_u(v); cur_sz++; }

                        // Accept if within 3 of best (basin exploration) or strictly better!
                        if (cur_sz > lbest.best_sz) {
                            lbest.best_sz = cur_sz;
                            lbest.best_S.clear();
                            for (int i = 0; i < N; ++i) if (in_S[i]) lbest.best_S.push_back(i);
                        } else if (cur_sz < save_sz - 2) {
                            in_S = save_in; tcnt = save_tc; cur_sz = save_sz;
                        }
                    }
                    continue;
                }

                // Standard 1-tight plateau swap + instant 0-tight refill (1->2 swap!)
                // Sample random 1-tight vertex
                int v = -1;
                for (int tries = 0; tries < 96; ++tries) {
                    int cand = (int)(rng() % (uint64_t)N);
                    if (!in_S[cand] && tcnt[cand] == 1 && tabu[cand] <= st) { v = cand; break; }
                }
                if (v < 0) continue;

                // Find unique owner u in closed neighborhood of v
                int owner = -1;
                const int8_t* cv = &coords[v * d];
                for (int k = 0; k < deg; ++k) {
                    const int8_t* off = &nb_off[k * d];
                    int idx = 0;
                    for (int j = 0; j < d; ++j) {
                        int c = cv[j] + off[j];
                        if (c < 0) c += 7; else if (c >= 7) c -= 7;
                        idx += c * strides[j];
                    }
                    if (in_S[idx]) { owner = idx; break; }
                }
                if (owner < 0) continue;

                rem_u(owner);
                add_u(v);
                tabu[owner] = st + 12 + (int)(rng() % 16);

                // Check neighbors of `owner` for any newly freed `tcnt == 0` vertex (1->2 gain!)
                const int8_t* co = &coords[owner * d];
                for (int k = 0; k < deg; ++k) {
                    const int8_t* off = &nb_off[k * d];
                    int idx = 0;
                    for (int j = 0; j < d; ++j) {
                        int c = co[j] + off[j];
                        if (c < 0) c += 7; else if (c >= 7) c -= 7;
                        idx += c * strides[j];
                    }
                    if (!in_S[idx] && tcnt[idx] == 0) {
                        add_u(idx);
                        cur_sz++;
                        if (cur_sz > lbest.best_sz) {
                            lbest.best_sz = cur_sz;
                            lbest.best_S.clear();
                            for (int i = 0; i < N; ++i) if (in_S[i]) lbest.best_S.push_back(i);
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            if (lbest.best_sz > gbest.best_sz) gbest = lbest;
        }
    }
    int conf = verify_c7_is(gbest.best_S, d);
    if (conf != 0) { std::cerr << "CONFLICT IN C7^" << d << ": " << conf << "\n"; std::exit(1); }
    return gbest;
}

// Parse witness_k5_367.json / witness_k7_3686.json cleanly
std::vector<int> load_witness_flat(const std::string& path, int d) {
    std::ifstream f(path);
    std::string s((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    std::vector<int> out;
    size_t pos = 0;
    while (pos < s.size()) {
        if (s[pos] == '[') {
            size_t p = pos + 1;
            while (p < s.size() && (s[p] == ' ' || s[p] == '\n' || s[p] == '\t')) p++;
            if (p < s.size() && isdigit(s[p])) {
                size_t endp = s.find(']', p);
                if (endp != std::string::npos) {
                    std::string sub = s.substr(p, endp - p);
                    std::vector<int> vals;
                    int cur = -1;
                    for (char ch : sub) {
                        if (isdigit(ch)) cur = (cur < 0 ? 0 : cur * 10) + (ch - '0');
                        else if (cur >= 0) { vals.push_back(cur); cur = -1; }
                    }
                    if (cur >= 0) vals.push_back(cur);
                    if ((int)vals.size() == d) {
                        int idx = 0;
                        for (int c : vals) idx = idx * 7 + c;
                        out.push_back(idx);
                        pos = endp + 1; continue;
                    }
                }
            }
        }
        pos++;
    }
    return out;
}

int main() {
    int threads = 4;
    std::cout << "================================================================================\n";
    std::cout << "WEDGE D CYCLE 2 — NON-LINEAR KELLER SHIFTS & COLLECTIVE COLUMN-SHIFT ENGINE (4T)\n";
    std::cout << "================================================================================\n";

    // d = 5 (N=16,807): cold non-linear Keller starts vs record 367!
    {
        double t0 = omp_get_wtime();
        C7SearchRes r5 = run_collective_keller_d(5, {}, threads, 16, 40000, 20265501ULL);
        printf("  [d=5 COLD NL-Keller + Collective Col-Shifts] VERIFIED 0-conf best = %4d (rate=%.5f, rec=367) [%.2fs]\n",
               r5.best_sz, std::pow(r5.best_sz, 1.0 / 5.0), omp_get_wtime() - t0);
        fflush(stdout);
    }

    // d = 6 (N=117,649): BOTH cold non-linear Keller starts AND collective column-shift attack!
    {
        double t0 = omp_get_wtime();
        C7SearchRes r6_cold = run_collective_keller_d(6, {}, threads, 12, 50000, 20266601ULL);
        printf("  [d=6 COLD NL-Keller + Collective Col-Shifts] VERIFIED 0-conf best = %4d (rate=%.5f, rec=1109) [%.2fs]\n",
               r6_cold.best_sz, std::pow(r6_cold.best_sz, 1.0 / 6.0), omp_get_wtime() - t0);
        fflush(stdout);
    }

    // d = 7 (N=823,543): warm collective column-shift attack on witness_k7_3686 (3,686) + cold NL-Keller!
    {
        auto w7 = load_witness_flat("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json", 7);
        printf("  Loaded d=7 certified record: %zu vertices\n", w7.size());
        double t0 = omp_get_wtime();
        C7SearchRes r7 = run_collective_keller_d(7, w7, threads, 8, 25000, 20267701ULL);
        printf("  [d=7 NL-Keller + Collective Col-Shifts]      VERIFIED 0-conf best = %4d (rate=%.5f, rec=3686) [%.2fs]\n",
               r7.best_sz, std::pow(r7.best_sz, 1.0 / 7.0), omp_get_wtime() - t0);
        fflush(stdout);
        if (r7.best_sz > 3686) {
            std::ofstream f("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c2_BREAKTHROUGH_d7.json");
            f << "{\"d\": 7, \"size\": " << r7.best_sz << ", \"flat\": [";
            for (size_t i = 0; i < r7.best_S.size(); ++i) { if (i) f << ","; f << r7.best_S[i]; }
            f << "]}\n";
        }
    }
    return 0;
}
