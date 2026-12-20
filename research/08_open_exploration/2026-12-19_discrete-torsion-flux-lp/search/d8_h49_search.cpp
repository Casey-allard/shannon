// d8_h49_search.cpp — Fast C++ -O3 d=8 |H|=49 Quotient Classifier + Multi-Threaded ILS
// Compresses C_7^8 (5,764,801 vertices) into 7^6 = 117,649 cosets!
// Every coset independent set of size K unwraps to an exact M = 49*K independent set in C_7^8.
// Benchmarks: 248 cosets = 12,152 (> 367*33 = 12,111); 260 cosets = 12,740 (> 3.25884075^8 = 12,720.53 WORLD RECORD!).

#include <bits/stdc++.h>
using namespace std;

static constexpr int D = 8;
static constexpr int N_COSETS = 117649; // 7^6

struct Vec8 {
    int8_t c[D];
};

inline int mod7(int x) {
    int r = x % 7;
    return r < 0 ? r + 7 : r;
}

inline int dist7(int a) {
    int r = mod7(a);
    return r <= 3 ? r : 7 - r;
}

// Check if 2D subspace H = <v1, v2> is valid (|H|=49 and H \cap {-1,0,1}^8 = {0})
// Also compute exact quotient degree using B_1 = {-1,0,1}^8 \ {0} (6560 vectors)
// Wait: we can compute exact quotient degree in O(6560) by projecting B_1 to Z_7^6!
struct SubspaceInfo {
    array<int, D> v1, v2;
    int deg;
    int full_support;
    int n_n3_zero;
};

// Given v1, v2 spanning a 2D subspace H <= Z_7^8, build 6x8 parity-check matrix P (P * v1 = P * v2 = 0 mod 7)
bool build_parity_check(const array<int, D>& v1, const array<int, D>& v2, int P[6][D]) {
    // Row-reduce the 2x8 matrix [v1; v2] over F_7
    int M[2][D];
    for (int j = 0; j < D; ++j) { M[0][j] = mod7(v1[j]); M[1][j] = mod7(v2[j]); }
    int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    int piv[2] = {-1, -1};
    int r = 0;
    for (int c = 0; c < D && r < 2; ++c) {
        int found = -1;
        for (int i = r; i < 2; ++i) if (M[i][c] != 0) { found = i; break; }
        if (found == -1) continue;
        if (found != r) for (int j = 0; j < D; ++j) swap(M[r][j], M[found][j]);
        int iv = inv7[M[r][c]];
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

    // Check validity: no nonzero linear comb a*v1 + b*v2 in {-1,0,1}^8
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

    // Build 6x8 parity-check matrix P for the 6 free columns
    vector<int> free_cols;
    for (int c = 0; c < D; ++c) if (c != piv[0] && c != piv[1]) free_cols.push_back(c);
    for (int i = 0; i < 6; ++i) {
        int fc = free_cols[i];
        for (int j = 0; j < D; ++j) P[i][j] = 0;
        P[i][fc] = 1;
        P[i][piv[0]] = mod7(-M[0][fc]);
        P[i][piv[1]] = mod7(-M[1][fc]);
    }
    return true;
}

static int pow7[6] = {1, 7, 49, 343, 2401, 16807};

inline int project_vec(const int P[6][D], const int8_t b[D]) {
    int id = 0;
    for (int i = 0; i < 6; ++i) {
        int s = 0;
        for (int j = 0; j < D; ++j) s += P[i][j] * b[j];
        int r = s % 7;
        if (r < 0) r += 7;
        id += r * pow7[i];
    }
    return id;
}

// Compute exact neighbor offsets of coset 0 in Z_7^6 (excluding 0)
vector<int> build_offsets(const int P[6][D]) {
    static vector<uint8_t> seen(N_COSETS, 0);
    vector<int> offs;
    offs.reserve(6560);
    int8_t b[D];
    // Iterate all 3^8 = 6561 vectors in {-1,0,1}^8
    for (int mask = 0; mask < 6561; ++mask) {
        int tmp = mask;
        bool nz = false;
        for (int j = 0; j < D; ++j) {
            int t = tmp % 3; tmp /= 3;
            b[j] = (int8_t)(t - 1);
            if (b[j] != 0) nz = true;
        }
        if (!nz) continue;
        int id = project_vec(P, b);
        if (id != 0 && !seen[id]) {
            seen[id] = 1;
            offs.push_back(id);
        }
    }
    for (int x : offs) seen[x] = 0;
    sort(offs.begin(), offs.end());
    return offs;
}

// Fast Z_7^6 addition using precomputed digit table!
static uint8_t dig[N_COSETS][6];
void init_digits() {
    for (int x = 0; x < N_COSETS; ++x) {
        int t = x;
        for (int j = 0; j < 6; ++j) { dig[x][j] = t % 7; t /= 7; }
    }
}

inline int add_coset(int u, int off) {
    int res = 0;
    for (int j = 0; j < 6; ++j) {
        int s = dig[u][j] + dig[off][j];
        if (s >= 7) s -= 7;
        res += s * pow7[j];
    }
    return res;
}

// Verify unwrapped witness in C_7^8 (exact O(M^2) check on 49*K points? Even faster: check K cosets pairwise!)
// Actually, checking M=49*K points directly on C_7^8 takes ~0.5s for M=13,000 if we do bit/array check!
bool verify_full_d8(const array<int, D>& v1, const array<int, D>& v2, const int P[6][D], const vector<int>& cosets) {
    // Reconstruct one representative in Z_7^8 for each coset id:
    // Notice P[i][free_cols[i]] = 1, P[i][piv] = -M[r][free_cols[i]], so setting piv coords = 0 and free_cols[i] = dig[c][i]
    // gives exact representative x0 with P * x0 = dig[c]!
    // Wait: let's verify P * x0 == dig[c] directly!
    // Find which columns of P are identity (free_cols)
    int free_cols[6];
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < D; ++j) {
            if (P[i][j] == 1) {
                bool only = true;
                for (int i2 = 0; i2 < 6; ++i2) if (i2 != i && P[i2][j] != 0) only = false;
                if (only) { free_cols[i] = j; break; }
            }
        }
    }
    vector<array<int8_t, D>> pts;
    pts.reserve(cosets.size() * 49);
    for (int c : cosets) {
        array<int8_t, D> x0{};
        for (int i = 0; i < 6; ++i) x0[free_cols[i]] = (int8_t)dig[c][i];
        for (int a = 0; a < 7; ++a) {
            for (int b = 0; b < 7; ++b) {
                array<int8_t, D> p;
                for (int j = 0; j < D; ++j) p[j] = (int8_t)((x0[j] + a * v1[j] + b * v2[j]) % 7);
                pts.push_back(p);
            }
        }
    }
    // Check uniqueness
    sort(pts.begin(), pts.end());
    for (size_t i = 1; i < pts.size(); ++i) if (pts[i] == pts[i-1]) return false;
    // Check 0 conflicts across ALL pairs!
    size_t M = pts.size();
    for (size_t i = 0; i < M; ++i) {
        const auto& pi = pts[i];
        for (size_t j = i + 1; j < M; ++j) {
            const auto& pj = pts[j];
            bool adj = true;
            for (int k = 0; k < D; ++k) {
                int diff = pi[k] - pj[k];
                if (diff < 0) diff += 7;
                if (diff >= 2 && diff <= 5) { adj = false; break; }
            }
            if (adj) return false;
        }
    }
    return true;
}

// Fast ILS on quotient graph Q_H (117,649 vertices, Cayley offsets `offs`)
// Maintains conflict count `conf[v]` for every vertex v in 0..N_COSETS-1!
// Adding u increments conf[add(u, off)] for all off in offs; removing u decrements them.
// A vertex v is FREE iff !in_set[v] && conf[v] == 0.
// A vertex v is 1-TIGHT iff !in_set[v] && conf[v] == 1 (removing its unique blocker frees it!).
vector<int> run_ils_worker(const vector<int>& offs, int seed, double time_limit_sec) {
    mt19937_64 rng(seed);
    vector<uint8_t> in_set(N_COSETS, 0);
    vector<uint16_t> conf(N_COSETS, 0);
    vector<int> cur_set;
    cur_set.reserve(400);

    auto add_v = [&](int u) {
        in_set[u] = 1;
        cur_set.push_back(u);
        for (int off : offs) {
            conf[add_coset(u, off)]++;
        }
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0;
        for (int off : offs) {
            conf[add_coset(u, off)]--;
        }
    };

    // Fast greedy fill of all free vertices in random order
    vector<int> free_list;
    free_list.reserve(4096);
    auto greedy_fill = [&]() {
        free_list.clear();
        for (int v = 0; v < N_COSETS; ++v) if (!in_set[v] && conf[v] == 0) free_list.push_back(v);
        shuffle(free_list.begin(), free_list.end(), rng);
        for (int v : free_list) {
            if (!in_set[v] && conf[v] == 0) add_v(v);
        }
    };

    // Initial greedy
    int start_v = rng() % N_COSETS;
    add_v(start_v);
    greedy_fill();
    vector<int> best_set = cur_set;

    auto t0 = chrono::steady_clock::now();
    vector<int> cand;
    cand.reserve(256);

    int iter = 0;
    int stagnant = 0;
    while (true) {
        iter++;
        if ((iter & 127) == 0) {
            double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (dt >= time_limit_sec) break;
        }
        // Pick a random vertex u in cur_set, remove it, collect all newly freed vertices (conf == 0),
        // and check if >= 2 mutually non-adjacent newly freed vertices can be added (1-2 improvement)
        // or 1-1 plateau swap!
        int idx = rng() % cur_set.size();
        int u = cur_set[idx];
        rem_v(u);
        cur_set[idx] = cur_set.back();
        cur_set.pop_back();

        // Newly freed vertices are u itself + any neighbor of u with conf == 0!
        cand.clear();
        for (int off : offs) {
            int nb = add_coset(u, off);
            if (!in_set[nb] && conf[nb] == 0) cand.push_back(nb);
        }

        if (!cand.empty()) {
            // Try to find a pair in cand that are non-adjacent, or greedy add from cand
            shuffle(cand.begin(), cand.end(), rng);
            int added = 0;
            for (int w : cand) {
                if (!in_set[w] && conf[w] == 0) {
                    add_v(w);
                    added++;
                }
            }
            if (added >= 2) {
                stagnant = 0;
                if (cur_set.size() > best_set.size()) best_set = cur_set;
            } else if (added == 1) {
                stagnant++;
            } else {
                add_v(u);
                stagnant++;
            }
        } else {
            add_v(u);
            stagnant++;
        }

        // Kick if stagnant: remove k random vertices (k in 3..8) and greedily refill!
        if (stagnant >= 800) {
            stagnant = 0;
            int k = 3 + (rng() % 8);
            if (k >= (int)cur_set.size()) k = 2;
            for (int r = 0; r < k; ++r) {
                int ri = rng() % cur_set.size();
                int ru = cur_set[ri];
                rem_v(ru);
                cur_set[ri] = cur_set.back();
                cur_set.pop_back();
            }
            greedy_fill();
            if (cur_set.size() > best_set.size()) best_set = cur_set;
        }
    }
    return best_set;
}

int main(int argc, char** argv) {
    init_digits();
    double search_sec = (argc > 1) ? atof(argv[1]) : 25.0;
    int n_threads = (argc > 2) ? atoi(argv[2]) : 12;

    cout << "=== Phase 1: Scanning d=8 |H|=49 subspaces H <= Z_7^8 for minimum quotient degree ===" << endl;
    auto t0 = chrono::steady_clock::now();

    // Strategy: bias generators toward entries in {0, 1, 2, 5, 6} (i.e. n_3 == 0!) to maximize B_1 collisions
    // AND also sample unconstrained Z_7^8 generators!
    mt19937_64 rng(20261219);
    int P[6][D];
    int best_deg = 999999;
    vector<SubspaceInfo> top;

    // Fast filter: count how many vectors in H\{0} have n_3==0 (no +-3 entries) and high collision score
    // before calling build_offsets!
    auto score_subspace = [&](const array<int, D>& v1, const array<int, D>& v2) -> pair<bool, int> {
        // Quick validity + collision estimate
        int score = 0;
        int n_zero3 = 0;
        for (int a = 0; a < 7; ++a) {
            for (int b = 0; b < 7; ++b) {
                if (a == 0 && b == 0) continue;
                bool in_b1 = true;
                bool has3 = false;
                int s_vec = 1;
                for (int j = 0; j < D; ++j) {
                    int val = (a * v1[j] + b * v2[j]) % 7;
                    if (val > 1 && val < 6) in_b1 = false;
                    if (val == 3 || val == 4) { has3 = true; break; }
                    if (val == 0) s_vec *= 3;
                    else if (val == 1 || val == 6) s_vec *= 2;
                }
                if (in_b1) return {false, 0};
                if (!has3) { score += s_vec; n_zero3++; }
            }
        }
        return {true, score};
    };

    // Sample 400,000 candidate pairs (v1, v2) across 3 regimes:
    // 0: sparse low-norm {0,1,2,5,6} (targets ultra-low degree!)
    // 1: full-support {1,2,5,6} (no 0s, no 3s -> high collision + full support!)
    // 2: uniform Z_7^8
    int pool_n3zero[5] = {0, 1, 2, 5, 6};
    int pool_full[4]   = {1, 2, 5, 6};
    vector<pair<int, pair<array<int, D>, array<int, D>>>> candidates;
    candidates.reserve(5000);

    for (int trial = 0; trial < 400000; ++trial) {
        array<int, D> v1, v2;
        int mode = trial % 3;
        if (mode == 0) {
            for (int j = 0; j < D; ++j) {
                v1[j] = pool_n3zero[rng() % 5];
                v2[j] = pool_n3zero[rng() % 5];
            }
        } else if (mode == 1) {
            for (int j = 0; j < D; ++j) {
                v1[j] = pool_full[rng() % 4];
                v2[j] = pool_full[rng() % 4];
            }
        } else {
            for (int j = 0; j < D; ++j) {
                v1[j] = rng() % 7;
                v2[j] = rng() % 7;
            }
        }
        auto [ok, sc] = score_subspace(v1, v2);
        if (ok && sc >= 400) {
            candidates.push_back({sc, {v1, v2}});
        }
    }
    sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) { return a.first > b.first; });

    // Evaluate exact quotient degree on top 80 distinct-score candidates!
    set<int> seen_degs;
    vector<SubspaceInfo> evaluated;
    int checked = 0;
    for (const auto& item : candidates) {
        if (checked >= 80) break;
        const auto& v1 = item.second.first;
        const auto& v2 = item.second.second;
        if (!build_parity_check(v1, v2, P)) continue;
        auto offs = build_offsets(P);
        int deg = (int)offs.size();
        checked++;
        // Check if full support (every coord nonzero in at least one of v1, v2)
        int fs = 1;
        for (int j = 0; j < D; ++j) if (v1[j] == 0 && v2[j] == 0) fs = 0;
        evaluated.push_back({v1, v2, deg, fs, item.first});
    }
    sort(evaluated.begin(), evaluated.end(), [](const auto& a, const auto& b) { return a.deg < b.deg; });

    double t_scan = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "Scanned 400k subspaces, exact-checked " << checked << " top collision candidates in "
         << fixed << setprecision(2) << t_scan << "s." << endl;
    for (int i = 0; i < min(8, (int)evaluated.size()); ++i) {
        cout << "  Rank " << (i+1) << ": deg=" << evaluated[i].deg
             << " (full_supp=" << evaluated[i].full_support << ", coll_score=" << evaluated[i].n_n3_zero << ") v1=[";
        for (int j = 0; j < D; ++j) cout << evaluated[i].v1[j] << (j+1<D?",":"");
        cout << "] v2=[";
        for (int j = 0; j < D; ++j) cout << evaluated[i].v2[j] << (j+1<D?",":"");
        cout << "]" << endl;
    }

    // Phase 2: Run multi-threaded ILS on top 3 distinct-degree quotients (best overall + best full-support)!
    vector<SubspaceInfo> targets;
    for (const auto& e : evaluated) {
        bool dup = false;
        for (const auto& t : targets) if (t.deg == e.deg && t.full_support == e.full_support) dup = true;
        if (!dup) targets.push_back(e);
        if (targets.size() >= 3) break;
    }
    // Also ensure at least one full-support quotient is included
    bool has_fs = false;
    for (const auto& t : targets) if (t.full_support) has_fs = true;
    if (!has_fs) {
        for (const auto& e : evaluated) if (e.full_support) { targets.push_back(e); break; }
    }

    cout << "\n=== Phase 2: Running " << n_threads << "-thread ILS (" << search_sec << "s per quotient) ===" << endl;
    int global_best_M = 0;
    for (size_t ti = 0; ti < targets.size(); ++ti) {
        const auto& T = targets[ti];
        build_parity_check(T.v1, T.v2, P);
        auto offs = build_offsets(P);

        vector<vector<int>> results(n_threads);
        vector<thread> threads;
        for (int w = 0; w < n_threads; ++w) {
            threads.emplace_back([&, w]() {
                results[w] = run_ils_worker(offs, 10000 + (int)ti * 100 + w, search_sec);
            });
        }
        for (auto& th : threads) th.join();

        int best_w = 0;
        for (int w = 1; w < n_threads; ++w) if (results[w].size() > results[best_w].size()) best_w = w;
        const auto& best_cosets = results[best_w];
        int K = (int)best_cosets.size();
        int M = 49 * K;
        double root8 = pow((double)M, 1.0 / 8.0);
        bool ok = verify_full_d8(T.v1, T.v2, P, best_cosets);
        cout << "  [Target " << (ti+1) << " deg=" << T.deg << " fs=" << T.full_support << "] "
             << "best K=" << K << " cosets -> M=" << M << " (M^(1/8)=" << setprecision(8) << root8
             << ") | exact C_7^8 verify=" << (ok ? "PASS (0 conflicts, 0 dups)" : "FAIL") << endl;
        if (ok && M > global_best_M) {
            global_best_M = M;
            // Save best witness cosets to /tmp/shannon_dual_strike/best_d8_h49_cosets.txt
            ofstream fout("/tmp/shannon_dual_strike/best_d8_h49_cosets.txt");
            fout << "# deg=" << T.deg << " K=" << K << " M=" << M << "\n";
            fout << "# v1:"; for (int j = 0; j < D; ++j) fout << " " << T.v1[j]; fout << "\n";
            fout << "# v2:"; for (int j = 0; j < D; ++j) fout << " " << T.v2[j]; fout << "\n";
            for (int c : best_cosets) fout << c << "\n";
        }
    }
    cout << "\nGLOBAL BEST d=8 |H|=49 WITNESS: M = " << global_best_M
         << " (M^(1/8) = " << setprecision(8) << pow((double)global_best_M, 1.0/8.0) << ")" << endl;
    return 0;
}
