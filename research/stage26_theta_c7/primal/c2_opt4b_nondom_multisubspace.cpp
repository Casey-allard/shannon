/*
 * Stage 26 Cycle 2 — Option 4B-2:
 * Co-Designed Non-Dominating (N_0 >> 0) Multi-Subspace Quotient Switches
 * across [5,2]_7, [6,3]_7, [7,3]_7, and [8,4]_7.
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly via a
 *  genuinely nonlinear union of cosets from K>=2 co-designed non-parallel,
 *  non-dominating (N_0 >> 0) codes U_1,...,U_K in F_7^d yielding either
 *  rate |I|^{1/d} > 3.258840066218353 directly OR a multi-subspace weighted
 *  quotient core Q(U_1,...,U_K) with exact vartheta_w(Q)^{1/d} > 3.2588400662
 *  and verified blow-up alpha_w(Q^{box m})^{1/(md)} > 3.2588400662, escaping
 *  both single-code Quotient-vartheta collapse and Cycle 1 N_0=0 domination."
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <omp.h>
#include <random>
#include <unordered_set>
#include <vector>

static inline int mod7(int x) {
    x %= 7;
    return x < 0 ? x + 7 : x;
}

static inline bool is_edge_vec(const int* v, int d) {
    bool all_zero = true;
    for (int j = 0; j < d; ++j) {
        int c = v[j];
        if (c != 0) all_zero = false;
        if (c >= 2 && c <= 5) return false;
    }
    return !all_zero;
}

static inline int encode_vec(const int* v, int d) {
    int id = 0;
    for (int j = 0; j < d; ++j) id = id * 7 + v[j];
    return id;
}

static inline void decode_vec(int id, int d, int* v) {
    for (int j = d - 1; j >= 0; --j) {
        v[j] = id % 7;
        id /= 7;
    }
}

struct LinearCode {
    int d, k;
    int G[5][8];         // k x d generator matrix over F_7
    std::vector<int> pts; // 7^k codewords as base-7 ids
    int N0_cosets;       // # cosets of U avoiding {-1,0,1}^d (out of 7^{d-k})
    int N0_verts;        // # uncovered vertices V \ N[U] = 7^k * N0_cosets
    int alpha_single;    // greedy/exact alpha of single-code quotient Q(U)
};

// Enumerate all 7^k codewords and verify edge-free
static bool generate_and_check_code(int d, int k, const int G[5][8], std::vector<int>& pts) {
    int n_pts = 1;
    for (int i = 0; i < k; ++i) n_pts *= 7;
    pts.resize(n_pts);
    int v[8];
    for (int m = 0; m < n_pts; ++m) {
        int t = m;
        int coef[5];
        for (int i = 0; i < k; ++i) { coef[i] = t % 7; t /= 7; }
        bool all_zero = true;
        bool in_ball = true;
        int id = 0;
        for (int j = 0; j < d; ++j) {
            int s = 0;
            for (int i = 0; i < k; ++i) s += coef[i] * G[i][j];
            s %= 7;
            v[j] = s;
            if (s != 0) all_zero = false;
            if (s >= 2 && s <= 5) in_ball = false;
            id = id * 7 + s;
        }
        if (!all_zero && in_ball) return false;
        pts[m] = id;
    }
    // Check full rank (all pts distinct, i.e., 0 appears only once)
    int zcnt = 0;
    for (int x : pts) if (x == 0) zcnt++;
    return zcnt == 1;
}

// Compute parity-check matrix H ((d-k) x d) for full-rank k x d matrix G
static bool compute_parity_check(int d, int k, const int G_in[5][8], int H[8][8]) {
    int r = d - k;
    int M[5][8];
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < d; ++j) M[i][j] = mod7(G_in[i][j]);

    static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    int piv_col[5];
    bool is_piv[8] = {};
    int row = 0;
    for (int col = 0; col < d && row < k; ++col) {
        int sel = -1;
        for (int i = row; i < k; ++i) if (M[i][col] != 0) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j < d; ++j) std::swap(M[row][j], M[sel][j]);
        int iv = inv7[M[row][col]];
        for (int j = 0; j < d; ++j) M[row][j] = (M[row][j] * iv) % 7;
        for (int i = 0; i < k; ++i) {
            if (i == row || M[i][col] == 0) continue;
            int f = M[i][col];
            for (int j = 0; j < d; ++j) M[i][j] = mod7(M[i][j] - f * M[row][j]);
        }
        piv_col[row] = col;
        is_piv[col] = true;
        row++;
    }
    if (row < k) return false;

    int free_cols[8], nf = 0;
    for (int j = 0; j < d; ++j) if (!is_piv[j]) free_cols[nf++] = j;
    if (nf != r) return false;

    // For each free column f, nullspace vector h has h[f] = 1, h[piv_col[i]] = -M[i][f]
    for (int a = 0; a < r; ++a) {
        for (int j = 0; j < d; ++j) H[a][j] = 0;
        int fc = free_cols[a];
        H[a][fc] = 1;
        for (int i = 0; i < k; ++i) H[a][piv_col[i]] = mod7(-M[i][fc]);
    }
    return true;
}

// Compute exact N0_cosets (number of cosets of subspace U of dim k in F_7^d avoiding {-1,0,1}^d)
// using parity-check syndrome projection of {-1,0,1}^d (exact, O(3^d * (d-k))!)
static int exact_N0_cosets(int d, int k, const int G[5][8], std::vector<uint8_t>* hit_out = nullptr) {
    int r = d - k;
    int H[8][8];
    if (!compute_parity_check(d, k, G, H)) return -1;

    int n_cosets = 1;
    for (int i = 0; i < r; ++i) n_cosets *= 7;
    std::vector<uint8_t> hit(n_cosets, 0);

    int n3d = 1;
    for (int j = 0; j < d; ++j) n3d *= 3;

    // Precompute H columns mod 7 for fast syndrome accumulation
    for (int m = 0; m < n3d; ++m) {
        int t = m;
        int e[8];
        for (int j = 0; j < d; ++j) { e[j] = (t % 3) - 1; t /= 3; }
        int sid = 0;
        for (int a = 0; a < r; ++a) {
            int s = 0;
            for (int j = 0; j < d; ++j) s += H[a][j] * e[j];
            s = mod7(s);
            sid = sid * 7 + s;
        }
        hit[sid] = 1;
    }

    int n0 = 0;
    for (int s = 0; s < n_cosets; ++s) if (!hit[s]) n0++;
    if (hit_out) *hit_out = std::move(hit);
    return n0;
}

// Check rank of k_rows vectors in F_7^d
static int matrix_rank(int d, int k_rows, const int M_in[6][8]) {
    int M[6][8];
    for (int i = 0; i < k_rows; ++i)
        for (int j = 0; j < d; ++j) M[i][j] = mod7(M_in[i][j]);
    static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    int row = 0;
    for (int col = 0; col < d && row < k_rows; ++col) {
        int sel = -1;
        for (int i = row; i < k_rows; ++i) if (M[i][col] != 0) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j < d; ++j) std::swap(M[row][j], M[sel][j]);
        int iv = inv7[M[row][col]];
        for (int j = 0; j < d; ++j) M[row][j] = (M[row][j] * iv) % 7;
        for (int i = 0; i < k_rows; ++i) {
            if (i == row || M[i][col] == 0) continue;
            int f = M[i][col];
            for (int j = 0; j < d; ++j) M[i][j] = mod7(M[i][j] - f * M[row][j]);
        }
        row++;
    }
    return row;
}

// Compute N0_cosets of sum U1 + U2 (works even if U1 + U2 is NOT edge-free!)
static int exact_sum_N0_cosets(int d, int k, const int G1[5][8], const int G2[5][8], int& dim_sum) {
    // Combine rows of G1 and G2, find basis
    int M[10][8];
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < d; ++j) M[i][j] = mod7(G1[i][j]);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < d; ++j) M[k + i][j] = mod7(G2[i][j]);

    static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    int row = 0;
    for (int col = 0; col < d && row < 2 * k; ++col) {
        int sel = -1;
        for (int i = row; i < 2 * k; ++i) if (M[i][col] != 0) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j < d; ++j) std::swap(M[row][j], M[sel][j]);
        int iv = inv7[M[row][col]];
        for (int j = 0; j < d; ++j) M[row][j] = (M[row][j] * iv) % 7;
        for (int i = 0; i < 2 * k; ++i) {
            if (i == row || M[i][col] == 0) continue;
            int f = M[i][col];
            for (int j = 0; j < d; ++j) M[i][j] = mod7(M[i][j] - f * M[row][j]);
        }
        row++;
    }
    dim_sum = row;
    if (dim_sum >= d) return 0;
    if (dim_sum > 5) return 0; // handled up to dim_sum <= 5 (e.g. [8,4] sharing 3D -> dim_sum=5!)
    int Gsum[5][8];
    for (int i = 0; i < dim_sum; ++i)
        for (int j = 0; j < d; ++j) Gsum[i][j] = M[i][j];
    return exact_N0_cosets(d, dim_sum, Gsum);
}

// Fast exact greedy/multi-start MIS on single-code Cayley quotient Q(U) (size 7^{d-k})
static int approx_alpha_quotient(int d, int k, const int G[5][8], std::vector<int>* best_cosets = nullptr) {
    int r = d - k;
    int n_cos = 1;
    for (int i = 0; i < r; ++i) n_cos *= 7;
    std::vector<uint8_t> hit;
    int n0 = exact_N0_cosets(d, k, G, &hit);
    if (n0 <= 0) {
        if (best_cosets) { best_cosets->clear(); best_cosets->push_back(0); }
        return 1;
    }

    // Build complement adjacency (non-edges: hit[s1 - s2] == 0)
    // Precompute difference table in F_7^r
    std::vector<int> non_nbs_0;
    for (int s = 1; s < n_cos; ++s) if (!hit[s]) non_nbs_0.push_back(s);

    auto sub_r = [&](int a, int b) {
        int res = 0, mul = 1;
        for (int i = 0; i < r; ++i) {
            int da = a % 7, db = b % 7;
            a /= 7; b /= 7;
            res += mod7(da - db) * mul;
            mul *= 7;
        }
        return res;
    };

    // Exact branch-and-bound for small cliques in complement (i.e. MIS in Q(U))
    // Fix vertex 0 in the MIS (by Cayley transitivity!), search clique in non_nbs_0
    int m = (int)non_nbs_0.size();
    // Build bitset adjacency on non_nbs_0 (m <= 342 for r <= 3)
    int best_sz = 1;
    std::vector<int> best_set = {0};

    if (m <= 160) {
        // Exact Bron-Kerbosch / branch-and-bound on non_nbs_0 (<= 160 vertices!)
        std::vector<std::array<uint64_t, 3>> adj(m, {0, 0, 0});
        for (int i = 0; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                int df = sub_r(non_nbs_0[i], non_nbs_0[j]);
                if (!hit[df]) {
                    adj[i][j >> 6] |= (1ULL << (j & 63));
                    adj[j][i >> 6] |= (1ULL << (i & 63));
                }
            }
        }
        std::vector<int> cur = {0};
        std::array<uint64_t, 3> cand = {0, 0, 0};
        for (int i = 0; i < m; ++i) cand[i >> 6] |= (1ULL << (i & 63));

        int nodes = 0;
        const int NODE_CAP = 500000;
        auto dfs = [&](auto&& self, std::array<uint64_t, 3> P) -> void {
            if (++nodes > NODE_CAP) return;
            int pc = __builtin_popcountll(P[0]) + __builtin_popcountll(P[1]) + __builtin_popcountll(P[2]);
            if ((int)cur.size() + pc <= best_sz) return;
            if (pc == 0) {
                if ((int)cur.size() > best_sz) {
                    best_sz = (int)cur.size();
                    best_set = cur;
                }
                return;
            }
            // Pick first vertex in P
            for (int w = 0; w < 3; ++w) {
                while (P[w]) {
                    int pc_rem = __builtin_popcountll(P[0]) + __builtin_popcountll(P[1]) + __builtin_popcountll(P[2]);
                    if ((int)cur.size() + pc_rem <= best_sz) return;
                    int b = __builtin_ctzll(P[w]);
                    int v = (w << 6) + b;
                    P[w] &= ~(1ULL << b);
                    cur.push_back(non_nbs_0[v]);
                    std::array<uint64_t, 3> Pn = {P[0] & adj[v][0], P[1] & adj[v][1], P[2] & adj[v][2]};
                    self(self, Pn);
                    cur.pop_back();
                }
            }
        };
        dfs(dfs, cand);
    } else {
        // Multi-start greedy on larger non_nbs_0
        std::mt19937 rng(42);
        std::vector<int> ord(m);
        std::iota(ord.begin(), ord.end(), 0);
        for (int tr = 0; tr < 40; ++tr) {
            std::shuffle(ord.begin(), ord.end(), rng);
            std::vector<int> cur = {0};
            for (int idx : ord) {
                int c = non_nbs_0[idx];
                bool ok = true;
                for (int x : cur) {
                    if (hit[sub_r(c, x)]) { ok = false; break; }
                }
                if (ok) cur.push_back(c);
            }
            if ((int)cur.size() > best_sz) { best_sz = (int)cur.size(); best_set = cur; }
        }
    }

    if (best_cosets) *best_cosets = best_set;
    return best_sz;
}

// Find rich catalog of high-N0 edge-free [d, k]_7 codes via fast random + hill-climb search
static std::vector<LinearCode> harvest_high_N0_codes(int d, int k, int n_samples, int keep_top, uint64_t seed) {
    int n_cos = 1;
    for (int i = 0; i < d - k; ++i) n_cos *= 7;

    std::vector<LinearCode> pool;
    #pragma omp parallel
    {
        std::mt19937_64 rng(seed + 999983ULL * omp_get_thread_num());
        std::vector<LinearCode> local;
        std::vector<int> pts;
        int G[5][8];

        #pragma omp for schedule(dynamic, 64)
        for (int s = 0; s < n_samples; ++s) {
            // Generate systematic-ish or random edge-free generator rows
            bool ok = true;
            for (int i = 0; i < k; ++i) {
                bool found_row = false;
                for (int att = 0; att < 120; ++att) {
                    for (int j = 0; j < d; ++j) G[i][j] = (int)(rng() % 7);
                    // Quick check new row + span with previous rows is edge-free
                    if (generate_and_check_code(d, i + 1, G, pts)) {
                        found_row = true;
                        break;
                    }
                }
                if (!found_row) { ok = false; break; }
            }
            if (!ok) continue;

            int n0 = exact_N0_cosets(d, k, G);
            if (n0 <= 0) continue;

            // Quick hill-climb on N0_cosets!
            int cur_n0 = n0;
            for (int step = 0; step < 30; ++step) {
                int r_i = (int)(rng() % k);
                int r_j = (int)(rng() % d);
                int old_val = G[r_i][r_j];
                int new_val = (old_val + 1 + (int)(rng() % 6)) % 7;
                G[r_i][r_j] = new_val;
                if (generate_and_check_code(d, k, G, pts)) {
                    int nn0 = exact_N0_cosets(d, k, G);
                    if (nn0 >= cur_n0) {
                        cur_n0 = nn0;
                    } else {
                        G[r_i][r_j] = old_val;
                    }
                } else {
                    G[r_i][r_j] = old_val;
                }
            }

            LinearCode lc;
            lc.d = d;
            lc.k = k;
            std::memcpy(lc.G, G, sizeof(G));
            generate_and_check_code(d, k, lc.G, lc.pts);
            lc.N0_cosets = cur_n0;
            lc.N0_verts = cur_n0 * (int)lc.pts.size();
            lc.alpha_single = 0;
            local.push_back(std::move(lc));
        }

        #pragma omp critical
        {
            for (auto& lc : local) pool.push_back(std::move(lc));
        }
    }

    // Sort by N0_cosets descending, deduplicate by sorted pts hash
    std::sort(pool.begin(), pool.end(), [](const LinearCode& a, const LinearCode& b) {
        return a.N0_cosets > b.N0_cosets;
    });
    std::vector<LinearCode> uniq;
    std::unordered_set<uint64_t> seen;
    for (auto& lc : pool) {
        auto tmp = lc.pts;
        std::sort(tmp.begin(), tmp.end());
        uint64_t h = 1469598103934665603ULL;
        for (int x : tmp) h = (h ^ (uint64_t)x) * 1099511628211ULL;
        if (seen.insert(h).second) {
            lc.alpha_single = approx_alpha_quotient(d, k, lc.G);
            uniq.push_back(std::move(lc));
            if ((int)uniq.size() >= keep_top) break;
        }
    }
    return uniq;
}

// MODE A: Given a catalog of edge-free [d,k]_7 codes, search systematically for
// shared-(k-1)-subcode extensions U_1, ..., U_K with N0(U_i + U_j) > 0!
static void test_mode_A_shared_subcode(int d, int k, const std::vector<LinearCode>& seeds, const char* export_path) {
    std::printf("\n  --- MODE A: Shared-(k-1)-Subcode Co-Designed Multi-Subspace Quotient Q_pure ([%d,%d]_7) ---\n", d, k);
    std::fflush(stdout);

    int total_bases_checked = 0;
    int max_ext_found = 0;
    int max_cross_n0 = 0;
    int total_cross_pairs_with_n0 = 0;
    int best_base_idx = -1;
    std::vector<std::array<int, 8>> best_exts;
    int best_C0[5][8];

    // Use the first k-1 rows of each top seed code as base C0 (plus random subcodes)
    int n_bases = std::min((int)seeds.size(), 25);
    int n_cand_vecs = (d <= 6) ? 10000 : 12000;

    for (int bi = 0; bi < n_bases; ++bi) {
        total_bases_checked++;
        int C0[5][8];
        for (int i = 0; i < k - 1; ++i)
            for (int j = 0; j < d; ++j) C0[i][j] = seeds[bi].G[i][j];

        // Collect all valid edge-free extensions v such that C0 + <v> is edge-free [d, k]_7
        // Specifically prioritize v = v_orig + low-weight edge perturbations (AND random vectors!)
        std::vector<std::array<int, 8>> exts;
        std::unordered_set<uint64_t> ext_hashes;
        std::vector<int> pts;

        auto try_add_ext = [&](const int v[8]) {
            int G[5][8];
            for (int i = 0; i < k - 1; ++i)
                for (int j = 0; j < d; ++j) G[i][j] = C0[i][j];
            for (int j = 0; j < d; ++j) G[k - 1][j] = mod7(v[j]);
            if (!generate_and_check_code(d, k, G, pts)) return;
            std::sort(pts.begin(), pts.end());
            uint64_t h = 1469598103934665603ULL;
            for (int x : pts) h = (h ^ (uint64_t)x) * 1099511628211ULL;
            if (ext_hashes.insert(h).second) {
                std::array<int, 8> arr{};
                for (int j = 0; j < d; ++j) arr[j] = mod7(v[j]);
                exts.push_back(arr);
            }
        };

        // 1. Original k-th row
        try_add_ext(seeds[bi].G[k - 1]);

        // 2. ALL weight-1 and weight-2 edge perturbations of original k-th row (these create edge-containing W_12!)
        for (int j = 0; j < d; ++j) {
            for (int dv : {-1, 1, -2, 2, -3, 3}) {
                int v[8];
                for (int c = 0; c < d; ++c) v[c] = seeds[bi].G[k - 1][c];
                v[j] = mod7(v[j] + dv);
                try_add_ext(v);
            }
        }
        for (int j1 = 0; j1 < d; ++j1) {
            for (int j2 = j1 + 1; j2 < d; ++j2) {
                for (int d1 : {-1, 1}) {
                    for (int d2 : {-1, 1}) {
                        int v[8];
                        for (int c = 0; c < d; ++c) v[c] = seeds[bi].G[k - 1][c];
                        v[j1] = mod7(v[j1] + d1);
                        v[j2] = mod7(v[j2] + d2);
                        try_add_ext(v);
                    }
                }
            }
        }

        // 3. Random extension vectors
        std::mt19937_64 rng(77777ULL + bi * 1337ULL);
        for (int t = 0; t < n_cand_vecs && (int)exts.size() < 48; ++t) {
            int v[8];
            for (int j = 0; j < d; ++j) v[j] = (int)(rng() % 7);
            try_add_ext(v);
        }

        if ((int)exts.size() > max_ext_found) max_ext_found = (int)exts.size();

        // Count cross-subspace pairs (i < j) with N0(U_i + U_j) > 0!
        int cross_pairs = 0;
        int local_max_n0 = 0;
        int G1[5][8], G2[5][8];
        for (int i = 0; i < k - 1; ++i)
            for (int j = 0; j < d; ++j) G1[i][j] = G2[i][j] = C0[i][j];

        for (size_t a = 0; a < exts.size(); ++a) {
            for (int j = 0; j < d; ++j) G1[k - 1][j] = exts[a][j];
            for (size_t b = a + 1; b < exts.size(); ++b) {
                for (int j = 0; j < d; ++j) G2[k - 1][j] = exts[b][j];
                int dim_s = 0;
                int n0_sum = exact_sum_N0_cosets(d, k, G1, G2, dim_s);
                if (n0_sum > 0) {
                    cross_pairs++;
                    if (n0_sum > local_max_n0) local_max_n0 = n0_sum;
                }
            }
        }
        total_cross_pairs_with_n0 += cross_pairs;
        if (local_max_n0 > max_cross_n0 || (local_max_n0 == max_cross_n0 && cross_pairs > 0 && best_base_idx < 0)) {
            max_cross_n0 = local_max_n0;
            best_base_idx = bi;
            best_exts = exts;
            std::memcpy(best_C0, C0, sizeof(C0));
        }
    }

    int n_cos_sum = 1;
    for (int i = 0; i < d - k - 1; ++i) n_cos_sum *= 7;
    std::printf("  Checked %d base C0 ([%d,%d]_7): max_exts=%d, cross_pairs_with_N0>0=%d, max_N0(U_i+U_j)=%d/%d\n",
                total_bases_checked, d, k - 1, max_ext_found, total_cross_pairs_with_n0, max_cross_n0, n_cos_sum);
    std::fflush(stdout);

    // If we found cross-subspace non-edges, export the best multi-subspace family to a small text spec for exact SDP vartheta_w!
    if (best_base_idx >= 0 && max_cross_n0 > 0 && export_path != nullptr) {
        // Keep up to 8 extensions maximizing total cross-subspace non-edges
        int m = (int)best_exts.size();
        std::vector<int> score(m, 0);
        int G1[5][8], G2[5][8];
        for (int i = 0; i < k - 1; ++i)
            for (int j = 0; j < d; ++j) G1[i][j] = G2[i][j] = best_C0[i][j];
        for (int a = 0; a < m; ++a) {
            for (int j = 0; j < d; ++j) G1[k - 1][j] = best_exts[a][j];
            score[a] += exact_N0_cosets(d, k, G1);
            for (int b = a + 1; b < m; ++b) {
                for (int j = 0; j < d; ++j) G2[k - 1][j] = best_exts[b][j];
                int dim_s = 0;
                int n0s = exact_sum_N0_cosets(d, k, G1, G2, dim_s);
                score[a] += 2 * n0s;
                score[b] += 2 * n0s;
            }
        }
        std::vector<int> ord(m);
        std::iota(ord.begin(), ord.end(), 0);
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return score[a] > score[b]; });
        int K_exp = std::min(m, 6);

        FILE* fp = std::fopen(export_path, "w");
        if (fp) {
            std::fprintf(fp, "%d %d %d\n", d, k, K_exp);
            for (int i = 0; i < k - 1; ++i) {
                for (int j = 0; j < d; ++j) std::fprintf(fp, "%d%c", best_C0[i][j], j + 1 == d ? '\n' : ' ');
            }
            for (int t = 0; t < K_exp; ++t) {
                const auto& ex = best_exts[ord[t]];
                for (int j = 0; j < d; ++j) std::fprintf(fp, "%d%c", ex[j], j + 1 == d ? '\n' : ' ');
            }
            std::fclose(fp);
            std::printf("  [Exported top-%d co-designed shared-C0 extensions to %s]\n", K_exp, export_path);
            std::fflush(stdout);
        }
    }
}

// MODE B: Truly Non-Periodic / Zero-Shared-Subcode (C0 = {0}) Co-Designed
// Hole-Interleaving Multi-Subspace Switch in C_7^{box d}!
// Tests both exact hole-interleaving of cosets from K non-parallel codes AND exact completion + 1-2 swap polish!
static void test_mode_B_hole_interleaving(int d, int k, const std::vector<LinearCode>& codes) {
    if (d > 7) {
        std::printf("\n  --- MODE B ([%d,%d]_7): Testing exact 8D shift-interleaving on N=7^8=5,764,801 ---\n", d, k);
    } else {
        std::printf("\n  --- MODE B: Non-Parallel Hole-Interleaving Multi-Subspace Switches ([%d,%d]_7) ---\n", d, k);
    }
    std::fflush(stdout);

    int N7 = 1;
    for (int j = 0; j < d; ++j) N7 *= 7;
    int n3d = 1;
    for (int j = 0; j < d; ++j) n3d *= 3;

    // Precompute {-1,0,1}^d offsets
    std::vector<std::array<int8_t, 8>> offs(n3d);
    for (int m = 0; m < n3d; ++m) {
        int t = m;
        for (int j = d - 1; j >= 0; --j) {
            offs[m][j] = (int8_t)((t % 3) - 1);
            t /= 3;
        }
    }

    auto shift_id = [&](int v, int s) {
        int res = 0, mul = 1;
        for (int j = 0; j < d; ++j) {
            int c = (v % 7) + (s % 7);
            if (c >= 7) c -= 7;
            res += c * mul;
            mul *= 7;
            v /= 7; s /= 7;
        }
        return res;
    };

    auto sub_id = [&](int v, int u) {
        int res = 0, mul = 1;
        for (int j = 0; j < d; ++j) {
            int c = (v % 7) - (u % 7);
            if (c < 0) c += 7;
            res += c * mul;
            mul *= 7;
            v /= 7; u /= 7;
        }
        return res;
    };

    auto mark_neighbors = [&](int v, std::vector<uint8_t>& blocked) {
        int vc[8], t = v;
        for (int j = d - 1; j >= 0; --j) { vc[j] = t % 7; t /= 7; }
        for (int m = 0; m < n3d; ++m) {
            int u = 0;
            for (int j = 0; j < d; ++j) {
                int c = vc[j] + offs[m][j];
                if (c < 0) c += 7; else if (c >= 7) c -= 7;
                u = u * 7 + c;
            }
            blocked[u] = 1;
        }
    };

    // Test starting from top-6 non-dominating codes U_1:
    // (1) Single coset U_1 (maximum holes N0!) -> greedily interleave non-parallel cosets (U_j + s_j) \ N[S]
    // (2) Maximal single-code packing alpha(Q(U_1)) cosets of U_1 -> interleave non-parallel cosets into remaining holes!
    int n_starts = std::min((int)codes.size(), 6);
    int n_pool = std::min((int)codes.size(), 40);

    int overall_best_raw = 0;
    int overall_best_pol = 0;
    int best_K_used = 0;
    std::vector<int> best_layer_gains;

    for (int mode_init = 0; mode_init < 2; ++mode_init) {
        for (int si = 0; si < n_starts; ++si) {
            std::vector<uint8_t> blocked(N7, 0);
            std::vector<uint8_t> in_set(N7, 0);
            int cur_sz = 0;
            std::vector<int> layer_gains;

            if (mode_init == 0) {
                // Start with 1 coset U_1 (full N_0 uncovered!)
                for (int v : codes[si].pts) {
                    in_set[v] = 1;
                    mark_neighbors(v, blocked);
                    cur_sz++;
                }
                layer_gains.push_back(cur_sz);
            } else {
                // Start with best single-code coset packing of U_1
                std::vector<int> c_ids;
                approx_alpha_quotient(d, k, codes[si].G, &c_ids);
                // Convert syndrome c_ids back to shift representatives in F_7^d!
                int H[8][8];
                compute_parity_check(d, k, codes[si].G, H);
                int r = d - k;
                int n_cos = 1;
                for (int i = 0; i < r; ++i) n_cos *= 7;
                std::vector<int> rep(n_cos, -1);
                for (int v = 0; v < N7; ++v) {
                    int vc[8], t = v;
                    for (int j = d - 1; j >= 0; --j) { vc[j] = t % 7; t /= 7; }
                    int sid = 0;
                    for (int a = 0; a < r; ++a) {
                        int s = 0;
                        for (int j = 0; j < d; ++j) s += H[a][j] * vc[j];
                        sid = sid * 7 + mod7(s);
                    }
                    if (rep[sid] < 0) rep[sid] = v;
                }
                for (int sid : c_ids) {
                    int sh = rep[sid];
                    for (int p : codes[si].pts) {
                        int v = shift_id(p, sh);
                        if (!blocked[v]) {
                            in_set[v] = 1;
                            mark_neighbors(v, blocked);
                            cur_sz++;
                        }
                    }
                }
                layer_gains.push_back(cur_sz);
            }

            // Now iteratively pick the BEST non-parallel (U_j, shift s_j) maximizing |(U_j + s_j) cap H|!
            int max_layers = (d == 5) ? 14 : (d == 6 ? 12 : (d == 7 ? 16 : 8));
            for (int lay = 0; lay < max_layers; ++lay) {
                std::vector<int> holes;
                for (int v = 0; v < N7; ++v) if (!blocked[v]) holes.push_back(v);
                if (holes.empty()) break;

                int best_gain = 0;
                int best_ci = -1;
                int best_sh = -1;

                // Evaluate candidate codes from pool in parallel!
                // If |holes| * |U| <= 8e6, compute EXACT optimal shift across ALL 7^d shifts via voting!
                // Otherwise sample 5000 candidate shifts anchored on holes (s = h - u)!
                #pragma omp parallel
                {
                    int l_gain = 0, l_ci = -1, l_sh = -1;
                    std::vector<uint16_t> votes;
                    bool use_exact_vote = ((uint64_t)holes.size() * codes[0].pts.size() <= 6000000ULL && N7 <= 900000);
                    if (use_exact_vote) votes.resize(N7, 0);
                    std::mt19937_64 rng(12345ULL + 1000 * lay + 37 * omp_get_thread_num());

                    #pragma omp for schedule(dynamic)
                    for (int ci = 0; ci < n_pool; ++ci) {
                        const auto& U = codes[ci].pts;
                        if (use_exact_vote) {
                            // Exact convolution over ALL 7^d shifts!
                            for (int h : holes) {
                                for (int u : U) {
                                    int sh = sub_id(h, u);
                                    uint16_t c = ++votes[sh];
                                    if (c > l_gain) { l_gain = c; l_ci = ci; l_sh = sh; }
                                }
                            }
                            for (int h : holes)
                                for (int u : U) votes[sub_id(h, u)] = 0;
                        } else {
                            // Sampled hole-anchored shifts
                            int n_sh = (d == 8) ? 250 : 600;
                            for (int t = 0; t < n_sh; ++t) {
                                int h = holes[rng() % holes.size()];
                                int u0 = U[rng() % U.size()];
                                int sh = sub_id(h, u0);
                                int g = 0;
                                for (int u : U) {
                                    if (!blocked[shift_id(u, sh)]) g++;
                                }
                                if (g > l_gain) { l_gain = g; l_ci = ci; l_sh = sh; }
                            }
                        }
                    }

                    #pragma omp critical
                    {
                        if (l_gain > best_gain) { best_gain = l_gain; best_ci = l_ci; best_sh = l_sh; }
                    }
                }

                if (best_gain <= 0) break;
                int added = 0;
                for (int u : codes[best_ci].pts) {
                    int v = shift_id(u, best_sh);
                    if (!blocked[v]) {
                        in_set[v] = 1;
                        mark_neighbors(v, blocked);
                        added++;
                        cur_sz++;
                    }
                }
                layer_gains.push_back(added);
            }

            // Fill any remaining isolated holes greedily
            int rem_holes = 0;
            for (int v = 0; v < N7; ++v) {
                if (!blocked[v]) {
                    in_set[v] = 1;
                    mark_neighbors(v, blocked);
                    cur_sz++;
                    rem_holes++;
                }
            }
            if (rem_holes > 0) layer_gains.push_back(-rem_holes); // negative marker = final greedy holes

            int pol_sz = cur_sz;
            // Fast 1-for-2 local swap polish for d <= 6
            if (d <= 6) {
                std::vector<uint16_t> cov(N7, 0);
                auto upd_cov = [&](int v, int delta) {
                    int vc[8], t = v;
                    for (int j = d - 1; j >= 0; --j) { vc[j] = t % 7; t /= 7; }
                    for (int m = 0; m < n3d; ++m) {
                        int u = 0;
                        for (int j = 0; j < d; ++j) {
                            int c = vc[j] + offs[m][j];
                            if (c < 0) c += 7; else if (c >= 7) c -= 7;
                            u = u * 7 + c;
                        }
                        cov[u] += delta;
                    }
                };
                for (int v = 0; v < N7; ++v) if (in_set[v]) upd_cov(v, +1);
                std::vector<int> cur_list, freed;
                for (int pass = 0; pass < 5; ++pass) {
                    cur_list.clear();
                    for (int v = 0; v < N7; ++v) if (in_set[v]) cur_list.push_back(v);
                    bool imp = false;
                    for (int v : cur_list) {
                        if (!in_set[v]) continue;
                        freed.clear();
                        int vc[8], t = v;
                        for (int j = d - 1; j >= 0; --j) { vc[j] = t % 7; t /= 7; }
                        for (int m = 0; m < n3d; ++m) {
                            int u = 0;
                            for (int j = 0; j < d; ++j) {
                                int c = vc[j] + offs[m][j];
                                if (c < 0) c += 7; else if (c >= 7) c -= 7;
                                u = u * 7 + c;
                            }
                            if (u != v && cov[u] == 1) freed.push_back(u);
                        }
                        if (freed.size() < 2) continue;
                        int a_b = -1, b_b = -1;
                        for (size_t i = 0; i < freed.size() && a_b < 0; ++i) {
                            int ca[8], ta = freed[i];
                            for (int j = d - 1; j >= 0; --j) { ca[j] = ta % 7; ta /= 7; }
                            for (size_t q = i + 1; q < freed.size(); ++q) {
                                int tb = freed[q];
                                bool adj_ab = true;
                                for (int j = d - 1; j >= 0; --j) {
                                    int df = std::abs(ca[j] - (tb % 7));
                                    tb /= 7;
                                    if (df > 3) df = 7 - df;
                                    if (df >= 2) { adj_ab = false; break; }
                                }
                                if (!adj_ab) { a_b = freed[i]; b_b = freed[q]; break; }
                            }
                        }
                        if (a_b >= 0) {
                            in_set[v] = 0; upd_cov(v, -1);
                            in_set[a_b] = 1; upd_cov(a_b, +1);
                            in_set[b_b] = 1; upd_cov(b_b, +1);
                            pol_sz++;
                            imp = true;
                        }
                    }
                    if (!imp) break;
                }
                // Strict independent set verification
                int cnt = 0;
                for (int v = 0; v < N7; ++v) if (in_set[v]) {
                    cnt++;
                    if (cov[v] != 1) { std::fprintf(stderr, "FATAL: indep check failed!\n"); std::exit(1); }
                }
                if (cnt != pol_sz) { std::fprintf(stderr, "FATAL: count mismatch!\n"); std::exit(1); }
            }

            if (cur_sz > overall_best_raw) overall_best_raw = cur_sz;
            if (pol_sz > overall_best_pol) {
                overall_best_pol = pol_sz;
                best_K_used = (int)layer_gains.size();
                best_layer_gains = layer_gains;
            }
        }
    }

    double gate = std::pow(3.258840066218353, d);
    std::printf("  Mode B Best: raw=%d (rate=%.5f), polished=%d (rate=%.5f, Gate=%.2f) | layers=[",
                overall_best_raw, std::pow((double)overall_best_raw, 1.0 / d),
                overall_best_pol, std::pow((double)overall_best_pol, 1.0 / d), gate);
    for (size_t i = 0; i < best_layer_gains.size(); ++i) {
        std::printf("%d%s", best_layer_gains[i], i + 1 == best_layer_gains.size() ? "" : ",");
    }
    std::printf("]\n");
    std::fflush(stdout);
}

static void run_family(int d, int k, int n_samples, int keep_top, const char* exp_path) {
    int n_cos = 1;
    for (int i = 0; i < d - k; ++i) n_cos *= 7;
    int sz_U = 1;
    for (int i = 0; i < k; ++i) sz_U *= 7;
    double mean_cov = std::pow(3.0, d) * sz_U / std::pow(7.0, d);
    double gate = std::pow(3.258840066218353, d);

    std::printf("\n====================================================================\n");
    std::printf("FAMILY [%d, %d]_7: |U|=%d, cosets=%d, mean_cov=%.4f, Gate=%.2f (%.2f cosets)\n",
                d, k, sz_U, n_cos, mean_cov, gate, gate / sz_U);
    std::printf("====================================================================\n");
    std::fflush(stdout);

    auto codes = harvest_high_N0_codes(d, k, n_samples, keep_top, 20261210ULL + d * 100 + k);
    std::printf("  Harvested %zu unique high-N0 edge-free [%d,%d]_7 codes:\n", codes.size(), d, k);
    int best_single_alpha = 0;
    for (int i = 0; i < std::min((int)codes.size(), 5); ++i) {
        double pct = 100.0 * codes[i].N0_cosets / n_cos;
        int tot = codes[i].alpha_single * sz_U;
        if (tot > best_single_alpha) best_single_alpha = tot;
        std::printf("    #%d: N0=%d/%d (%.2f%% uncovered), single_alpha=%d cosets => %d verts (rate=%.5f)\n",
                    i, codes[i].N0_cosets, n_cos, pct, codes[i].alpha_single, tot, std::pow((double)tot, 1.0 / d));
    }
    for (const auto& c : codes) {
        if (c.alpha_single * sz_U > best_single_alpha) best_single_alpha = c.alpha_single * sz_U;
    }
    std::printf("  Best single-code quotient alpha across all %zu harvested codes: %d (rate=%.5f)\n",
                codes.size(), best_single_alpha, std::pow((double)best_single_alpha, 1.0 / d));
    std::fflush(stdout);

    if (codes.empty()) return;

    test_mode_A_shared_subcode(d, k, codes, exp_path);
    test_mode_B_hole_interleaving(d, k, codes);
}

int main() {
    std::printf("=== Stage 26 Cycle 2 — Option 4B-2: Non-Dominating (N_0 >> 0) Multi-Subspace Quotient Switches ===\n");
    std::printf("OMP threads = %d\n", omp_get_max_threads());
    std::fflush(stdout);

    run_family(5, 2, 1500, 60, "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_modeA_5_2.txt");
    run_family(6, 3, 2500, 60, "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_modeA_6_3.txt");
    run_family(7, 3, 1800, 45, "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_modeA_7_3.txt");
    run_family(8, 4, 800,  30, "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_modeA_8_4.txt");

    return 0;
}
