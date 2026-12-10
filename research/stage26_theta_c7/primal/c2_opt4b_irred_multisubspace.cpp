/*
 * Stage 26 Cycle 2 — Option 4B-2 (Phase 2: Irreducible High-Theta Non-Dominating Switches):
 * Strictly enforces FULL-SUPPORT / NON-PRODUCT irreducibility on [5,2]_7, [6,3]_7, [7,3]_7, [8,4]_7
 * so the search NEVER collapses onto degenerate zero-column product codes U' x {0}^r.
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly by
 *  constructing either a genuinely nonlinear multi-subspace switch of
 *  irreducible non-dominating (N_0 >> 0) codes with |I|^{1/d} > 3.2588400662
 *  OR a multi-subspace quotient core Q_pure(U_1,...,U_K) with exact
 *  vartheta_w(Q_pure)^{1/d} > 3.2588400662 and verified blow-up > 3.2588400662."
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

static bool generate_and_check_code(int d, int k, const int G[5][8], std::vector<int>& pts) {
    int n_pts = 1;
    for (int i = 0; i < k; ++i) n_pts *= 7;
    pts.resize(n_pts);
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
            if (s != 0) all_zero = false;
            if (s >= 2 && s <= 5) in_ball = false;
            id = id * 7 + s;
        }
        if (!all_zero && in_ball) return false;
        pts[m] = id;
    }
    int zcnt = 0;
    for (int x : pts) if (x == 0) zcnt++;
    return zcnt == 1;
}

// Check full support (no zero column) AND coordinate-irreducibility (cannot split [0..d-1] into A U B
// such that rank(G_A) + rank(G_B) == k, i.e., U != U_A x U_B).
static int submatrix_rank(int k, const int G[5][8], int col_mask, int d) {
    int M[5][8];
    int nc = 0;
    for (int j = 0; j < d; ++j) {
        if (col_mask & (1 << j)) {
            for (int i = 0; i < k; ++i) M[i][nc] = mod7(G[i][j]);
            nc++;
        }
    }
    static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    int row = 0;
    for (int col = 0; col < nc && row < k; ++col) {
        int sel = -1;
        for (int i = row; i < k; ++i) if (M[i][col] != 0) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j < nc; ++j) std::swap(M[row][j], M[sel][j]);
        int iv = inv7[M[row][col]];
        for (int j = 0; j < nc; ++j) M[row][j] = (M[row][j] * iv) % 7;
        for (int i = 0; i < k; ++i) {
            if (i == row || M[i][col] == 0) continue;
            int f = M[i][col];
            for (int j = 0; j < nc; ++j) M[i][j] = mod7(M[i][j] - f * M[row][j]);
        }
        row++;
    }
    return row;
}

static bool is_irreducible_code(int d, int k, const int G[5][8]) {
    // 1. No zero column
    for (int j = 0; j < d; ++j) {
        bool nz = false;
        for (int i = 0; i < k; ++i) if (mod7(G[i][j]) != 0) { nz = true; break; }
        if (!nz) return false;
    }
    // 2. No non-trivial coordinate split U = U_A x U_B (rank(G_A) + rank(G_B) == k)
    int full = (1 << d) - 1;
    for (int mask = 1; mask < (1 << (d - 1)); ++mask) {
        int rA = submatrix_rank(k, G, mask, d);
        int rB = submatrix_rank(k, G, full ^ mask, d);
        if (rA + rB == k) return false;
    }
    return true;
}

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

    for (int a = 0; a < r; ++a) {
        for (int j = 0; j < d; ++j) H[a][j] = 0;
        int fc = free_cols[a];
        H[a][fc] = 1;
        for (int i = 0; i < k; ++i) H[a][piv_col[i]] = mod7(-M[i][fc]);
    }
    return true;
}

static int exact_N0_cosets(int d, int k, const int G[5][8], std::vector<uint8_t>* hit_out = nullptr) {
    int r = d - k;
    int H[8][8];
    if (!compute_parity_check(d, k, G, H)) return -1;

    int n_cosets = 1;
    for (int i = 0; i < r; ++i) n_cosets *= 7;
    std::vector<uint8_t> hit(n_cosets, 0);

    int n3d = 1;
    for (int j = 0; j < d; ++j) n3d *= 3;

    for (int m = 0; m < n3d; ++m) {
        int t = m;
        int e[8];
        for (int j = 0; j < d; ++j) { e[j] = (t % 3) - 1; t /= 3; }
        int sid = 0;
        for (int a = 0; a < r; ++a) {
            int s = 0;
            for (int j = 0; j < d; ++j) s += H[a][j] * e[j];
            sid = sid * 7 + mod7(s);
        }
        hit[sid] = 1;
    }

    int n0 = 0;
    for (int s = 0; s < n_cosets; ++s) if (!hit[s]) n0++;
    if (hit_out) *hit_out = std::move(hit);
    return n0;
}

static int exact_sum_N0_cosets(int d, int k, const int G1[5][8], const int G2[5][8], int& dim_sum) {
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
    if (dim_sum >= d || dim_sum > 5) return 0;
    int Gsum[5][8];
    for (int i = 0; i < dim_sum; ++i)
        for (int j = 0; j < d; ++j) Gsum[i][j] = M[i][j];
    return exact_N0_cosets(d, dim_sum, Gsum);
}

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

    int m = (int)non_nbs_0.size();
    int best_sz = 1;
    std::vector<int> best_set = {0};

    if (m <= 180) {
        std::vector<std::array<uint64_t, 3>> adj(m, {0, 0, 0});
        for (int i = 0; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                if (!hit[sub_r(non_nbs_0[i], non_nbs_0[j])]) {
                    adj[i][j >> 6] |= (1ULL << (j & 63));
                    adj[j][i >> 6] |= (1ULL << (i & 63));
                }
            }
        }
        std::vector<int> cur = {0};
        std::array<uint64_t, 3> cand = {0, 0, 0};
        for (int i = 0; i < m; ++i) cand[i >> 6] |= (1ULL << (i & 63));
        int nodes = 0;
        auto dfs = [&](auto&& self, std::array<uint64_t, 3> P) -> void {
            if (++nodes > 600000) return;
            int pc = __builtin_popcountll(P[0]) + __builtin_popcountll(P[1]) + __builtin_popcountll(P[2]);
            if ((int)cur.size() + pc <= best_sz) return;
            if (pc == 0) {
                if ((int)cur.size() > best_sz) { best_sz = (int)cur.size(); best_set = cur; }
                return;
            }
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
        std::mt19937 rng(42);
        std::vector<int> ord(m);
        std::iota(ord.begin(), ord.end(), 0);
        for (int tr = 0; tr < 60; ++tr) {
            std::shuffle(ord.begin(), ord.end(), rng);
            std::vector<int> cur = {0};
            for (int idx : ord) {
                int c = non_nbs_0[idx];
                bool ok = true;
                for (int x : cur) if (hit[sub_r(c, x)]) { ok = false; break; }
                if (ok) cur.push_back(c);
            }
            if ((int)cur.size() > best_sz) { best_sz = (int)cur.size(); best_set = cur; }
        }
    }

    if (best_cosets) *best_cosets = best_set;
    return best_sz;
}

struct IrredCode {
    int d, k;
    int G[5][8];
    std::vector<int> pts;
    int N0_cosets;
    int alpha_single;
    int n_nonedge_pairs; // proxy for quotient Lovasz richness
};

static std::vector<IrredCode> harvest_irred_codes(int d, int k, int n_samples, int keep_top, uint64_t seed) {
    std::vector<IrredCode> pool;
    #pragma omp parallel
    {
        std::mt19937_64 rng(seed + 999983ULL * omp_get_thread_num());
        std::vector<IrredCode> local;
        std::vector<int> pts;
        int G[5][8];

        #pragma omp for schedule(dynamic, 64)
        for (int s = 0; s < n_samples; ++s) {
            bool ok = true;
            for (int i = 0; i < k; ++i) {
                bool found_row = false;
                for (int att = 0; att < 150; ++att) {
                    for (int j = 0; j < d; ++j) G[i][j] = (int)(rng() % 7);
                    if (generate_and_check_code(d, i + 1, G, pts)) { found_row = true; break; }
                }
                if (!found_row) { ok = false; break; }
            }
            if (!ok || !is_irreducible_code(d, k, G)) continue;

            int cur_n0 = exact_N0_cosets(d, k, G);
            if (cur_n0 <= 0) continue;

            // Hill-climb on N0_cosets WHILE STRICTLY PRESERVING IRREDUCIBILITY!
            for (int step = 0; step < 35; ++step) {
                int r_i = (int)(rng() % k);
                int r_j = (int)(rng() % d);
                int old_v = G[r_i][r_j];
                G[r_i][r_j] = (old_v + 1 + (int)(rng() % 6)) % 7;
                if (is_irreducible_code(d, k, G) && generate_and_check_code(d, k, G, pts)) {
                    int nn0 = exact_N0_cosets(d, k, G);
                    if (nn0 >= cur_n0) cur_n0 = nn0;
                    else G[r_i][r_j] = old_v;
                } else {
                    G[r_i][r_j] = old_v;
                }
            }

            IrredCode ic;
            ic.d = d;
            ic.k = k;
            std::memcpy(ic.G, G, sizeof(G));
            generate_and_check_code(d, k, ic.G, ic.pts);
            ic.N0_cosets = cur_n0;
            ic.alpha_single = 0;
            local.push_back(std::move(ic));
        }

        #pragma omp critical
        {
            for (auto& ic : local) pool.push_back(std::move(ic));
        }
    }

    // Deduplicate & compute exact single_alpha
    std::sort(pool.begin(), pool.end(), [](const IrredCode& a, const IrredCode& b) {
        return a.N0_cosets > b.N0_cosets;
    });
    std::vector<IrredCode> uniq;
    std::unordered_set<uint64_t> seen;
    for (auto& ic : pool) {
        auto tmp = ic.pts;
        std::sort(tmp.begin(), tmp.end());
        uint64_t h = 1469598103934665603ULL;
        for (int x : tmp) h = (h ^ (uint64_t)x) * 1099511628211ULL;
        if (seen.insert(h).second) {
            ic.alpha_single = approx_alpha_quotient(d, k, ic.G);
            uniq.push_back(std::move(ic));
            if ((int)uniq.size() >= keep_top * 2) break;
        }
    }
    // Sort primarily by (alpha_single * 10000 + N0_cosets) descending so best high-alpha high-N0 lead!
    std::sort(uniq.begin(), uniq.end(), [](const IrredCode& a, const IrredCode& b) {
        if (a.alpha_single != b.alpha_single) return a.alpha_single > b.alpha_single;
        return a.N0_cosets > b.N0_cosets;
    });
    if ((int)uniq.size() > keep_top) uniq.resize(keep_top);
    return uniq;
}

static void run_irred_family(int d, int k, int n_samples, int keep_top, const char* export_path) {
    int n_cos = 1;
    for (int i = 0; i < d - k; ++i) n_cos *= 7;
    int sz_U = 1;
    for (int i = 0; i < k; ++i) sz_U *= 7;
    double gate = std::pow(3.258840066218353, d);

    std::printf("\n====================================================================\n");
    std::printf("IRREDUCIBLE FAMILY [%d, %d]_7: |U|=%d, cosets=%d, Gate=%.2f (%.2f cosets)\n",
                d, k, sz_U, n_cos, gate, gate / sz_U);
    std::printf("====================================================================\n");
    std::fflush(stdout);

    auto codes = harvest_irred_codes(d, k, n_samples, keep_top, 987654321ULL + d * 100 + k);
    std::printf("  Harvested %zu unique IRREDUCIBLE non-dominating [%d,%d]_7 codes:\n", codes.size(), d, k);
    int max_n0_irred = 0;
    for (const auto& c : codes) if (c.N0_cosets > max_n0_irred) max_n0_irred = c.N0_cosets;
    for (int i = 0; i < std::min((int)codes.size(), 6); ++i) {
        double pct = 100.0 * codes[i].N0_cosets / n_cos;
        int tot = codes[i].alpha_single * sz_U;
        std::printf("    #%d: alpha_single=%d => %d verts (%.5f) | N0=%d/%d (%.2f%%) | G_row0=[",
                    i, codes[i].alpha_single, tot, std::pow((double)tot, 1.0 / d),
                    codes[i].N0_cosets, n_cos, pct);
        for (int j = 0; j < d; ++j) std::printf("%d%s", codes[i].G[0][j], j + 1 == d ? "]\n" : ",");
    }
    std::printf("  Max irreducible N0_cosets found: %d/%d (%.2f%%)\n", max_n0_irred, n_cos, 100.0 * max_n0_irred / n_cos);
    std::fflush(stdout);

    if (codes.empty()) return;

    // 1. Export top-12 irreducible codes for exact Python Cayley Lovasz vartheta(Q(U)) audit
    if (export_path != nullptr) {
        FILE* fp = std::fopen(export_path, "w");
        if (fp) {
            int n_exp = std::min((int)codes.size(), 12);
            std::fprintf(fp, "CODES %d %d %d\n", d, k, n_exp);
            for (int c = 0; c < n_exp; ++c) {
                std::fprintf(fp, "%d %d\n", codes[c].N0_cosets, codes[c].alpha_single);
                for (int i = 0; i < k; ++i)
                    for (int j = 0; j < d; ++j)
                        std::fprintf(fp, "%d%c", codes[c].G[i][j], j + 1 == d ? '\n' : ' ');
            }
            // Also check MODE A strictly among IRREDUCIBLE shared-(k-1)-subcode extensions!
            int total_cross = 0, max_cross_n0 = 0;
            int best_bi = -1;
            std::vector<std::array<int, 8>> best_exts;
            int best_C0[5][8];

            for (int bi = 0; bi < std::min((int)codes.size(), 20); ++bi) {
                int C0[5][8];
                for (int i = 0; i < k - 1; ++i)
                    for (int j = 0; j < d; ++j) C0[i][j] = codes[bi].G[i][j];

                std::vector<std::array<int, 8>> exts;
                std::unordered_set<uint64_t> ext_hashes;
                std::vector<int> pts;
                auto try_add = [&](const int v[8]) {
                    int G[5][8];
                    for (int i = 0; i < k - 1; ++i)
                        for (int j = 0; j < d; ++j) G[i][j] = C0[i][j];
                    for (int j = 0; j < d; ++j) G[k - 1][j] = mod7(v[j]);
                    if (!is_irreducible_code(d, k, G)) return;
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
                try_add(codes[bi].G[k - 1]);
                for (int j = 0; j < d; ++j) {
                    for (int dv : {-1, 1, -2, 2, -3, 3}) {
                        int v[8];
                        for (int c = 0; c < d; ++c) v[c] = codes[bi].G[k - 1][c];
                        v[j] = mod7(v[j] + dv);
                        try_add(v);
                    }
                }
                for (int j1 = 0; j1 < d; ++j1) {
                    for (int j2 = j1 + 1; j2 < d; ++j2) {
                        for (int d1 : {-1, 1}) for (int d2 : {-1, 1}) {
                            int v[8];
                            for (int c = 0; c < d; ++c) v[c] = codes[bi].G[k - 1][c];
                            v[j1] = mod7(v[j1] + d1); v[j2] = mod7(v[j2] + d2);
                            try_add(v);
                        }
                    }
                }
                std::mt19937_64 rng(55555ULL + bi * 1337ULL);
                for (int t = 0; t < 8000 && (int)exts.size() < 40; ++t) {
                    int v[8];
                    for (int j = 0; j < d; ++j) v[j] = (int)(rng() % 7);
                    try_add(v);
                }

                int G1[5][8], G2[5][8];
                for (int i = 0; i < k - 1; ++i)
                    for (int j = 0; j < d; ++j) G1[i][j] = G2[i][j] = C0[i][j];
                int loc_max = 0, loc_cnt = 0;
                for (size_t a = 0; a < exts.size(); ++a) {
                    for (int j = 0; j < d; ++j) G1[k - 1][j] = exts[a][j];
                    for (size_t b = a + 1; b < exts.size(); ++b) {
                        for (int j = 0; j < d; ++j) G2[k - 1][j] = exts[b][j];
                        int ds = 0;
                        int n0s = exact_sum_N0_cosets(d, k, G1, G2, ds);
                        if (n0s > 0) { loc_cnt++; if (n0s > loc_max) loc_max = n0s; }
                    }
                }
                total_cross += loc_cnt;
                if (loc_max > max_cross_n0) {
                    max_cross_n0 = loc_max;
                    best_bi = bi;
                    best_exts = exts;
                    std::memcpy(best_C0, C0, sizeof(C0));
                }
            }
            int n_cos_sum = 1;
            for (int i = 0; i < d - k - 1; ++i) n_cos_sum *= 7;
            std::printf("  [IRRED MODE A] 20 bases checked: cross_pairs(N0>0)=%d, max_N0(U_i+U_j)=%d/%d\n",
                        total_cross, max_cross_n0, n_cos_sum);
            std::fflush(stdout);

            if (best_bi >= 0 && max_cross_n0 > 0) {
                int m = (int)best_exts.size();
                std::vector<int> sc(m, 0);
                int G1[5][8], G2[5][8];
                for (int i = 0; i < k - 1; ++i)
                    for (int j = 0; j < d; ++j) G1[i][j] = G2[i][j] = best_C0[i][j];
                for (int a = 0; a < m; ++a) {
                    for (int j = 0; j < d; ++j) G1[k - 1][j] = best_exts[a][j];
                    sc[a] += exact_N0_cosets(d, k, G1);
                    for (int b = a + 1; b < m; ++b) {
                        for (int j = 0; j < d; ++j) G2[k - 1][j] = best_exts[b][j];
                        int ds = 0;
                        int n0s = exact_sum_N0_cosets(d, k, G1, G2, ds);
                        sc[a] += 3 * n0s; sc[b] += 3 * n0s;
                    }
                }
                std::vector<int> ord(m);
                std::iota(ord.begin(), ord.end(), 0);
                std::sort(ord.begin(), ord.end(), [&](int a, int b) { return sc[a] > sc[b]; });
                int K_exp = std::min(m, 8);
                std::fprintf(fp, "MODEA %d %d %d\n", d, k, K_exp);
                for (int i = 0; i < k - 1; ++i)
                    for (int j = 0; j < d; ++j)
                        std::fprintf(fp, "%d%c", best_C0[i][j], j + 1 == d ? '\n' : ' ');
                for (int t = 0; t < K_exp; ++t)
                    for (int j = 0; j < d; ++j)
                        std::fprintf(fp, "%d%c", best_exts[ord[t]][j], j + 1 == d ? '\n' : ' ');
            } else {
                std::fprintf(fp, "MODEA 0 0 0\n");
            }
            std::fclose(fp);
        }
    }

    // 2. MODE B: Non-parallel irreducible hole-interleaving switches (testing BOTH 1 coset, partial m-coset, AND full single_alpha starts!)
    int N7 = 1;
    for (int j = 0; j < d; ++j) N7 *= 7;
    int n3d = 1;
    for (int j = 0; j < d; ++j) n3d *= 3;
    std::vector<std::array<int8_t, 8>> offs(n3d);
    for (int m = 0; m < n3d; ++m) {
        int t = m;
        for (int j = d - 1; j >= 0; --j) { offs[m][j] = (int8_t)((t % 3) - 1); t /= 3; }
    }
    auto shift_id = [&](int v, int s) {
        int res = 0, mul = 1;
        for (int j = 0; j < d; ++j) {
            int c = (v % 7) + (s % 7); if (c >= 7) c -= 7;
            res += c * mul; mul *= 7; v /= 7; s /= 7;
        }
        return res;
    };
    auto sub_id = [&](int v, int u) {
        int res = 0, mul = 1;
        for (int j = 0; j < d; ++j) {
            int c = (v % 7) - (u % 7); if (c < 0) c += 7;
            res += c * mul; mul *= 7; v /= 7; u /= 7;
        }
        return res;
    };
    auto mark_nbs = [&](int v, std::vector<uint8_t>& blocked) {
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

    int best_raw = 0, best_pol = 0;
    std::vector<int> best_layers;
    int n_starts = std::min((int)codes.size(), 5);
    int n_pool = std::min((int)codes.size(), 35);

    for (int si = 0; si < n_starts; ++si) {
        std::vector<int> c_ids;
        approx_alpha_quotient(d, k, codes[si].G, &c_ids);
        int H[8][8];
        compute_parity_check(d, k, codes[si].G, H);
        int r = d - k;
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

        // Test starting with m_init = 1, max(1, |c_ids|-2), max(1, |c_ids|-1), and |c_ids| cosets of U_1!
        std::vector<int> m_inits = {1};
        if ((int)c_ids.size() >= 3) m_inits.push_back((int)c_ids.size() - 2);
        if ((int)c_ids.size() >= 2) m_inits.push_back((int)c_ids.size() - 1);
        m_inits.push_back((int)c_ids.size());

        for (int m_init : m_inits) {
            std::vector<uint8_t> blocked(N7, 0), in_set(N7, 0);
            int cur_sz = 0;
            std::vector<int> layers;
            for (int idx = 0; idx < m_init; ++idx) {
                int sh = rep[c_ids[idx]];
                int added = 0;
                for (int p : codes[si].pts) {
                    int v = shift_id(p, sh);
                    if (!blocked[v]) { in_set[v] = 1; mark_nbs(v, blocked); cur_sz++; added++; }
                }
                layers.push_back(added);
            }

            // Now greedily interleave NON-PARALLEL irreducible codes U_j != U_si into uncovered holes!
            int max_lay = (d <= 6) ? 12 : 10;
            for (int lay = 0; lay < max_lay; ++lay) {
                std::vector<int> holes;
                for (int v = 0; v < N7; ++v) if (!blocked[v]) holes.push_back(v);
                if (holes.empty()) break;

                int bg = 0, bci = -1, bsh = -1;
                bool use_exact = ((uint64_t)holes.size() * codes[0].pts.size() <= 5000000ULL && N7 <= 900000);
                #pragma omp parallel
                {
                    int lg = 0, lci = -1, lsh = -1;
                    std::vector<uint16_t> votes;
                    if (use_exact) votes.resize(N7, 0);
                    std::mt19937_64 rng(777ULL + 1000 * lay + 41 * omp_get_thread_num());
                    #pragma omp for schedule(dynamic)
                    for (int ci = 0; ci < n_pool; ++ci) {
                        if (ci == si) continue; // STRICTLY NON-PARALLEL!
                        const auto& U = codes[ci].pts;
                        if (use_exact) {
                            for (int h : holes) for (int u : U) {
                                int sh = sub_id(h, u);
                                uint16_t c = ++votes[sh];
                                if (c > lg) { lg = c; lci = ci; lsh = sh; }
                            }
                            for (int h : holes) for (int u : U) votes[sub_id(h, u)] = 0;
                        } else {
                            int nsh = (d == 8) ? 250 : 500;
                            for (int t = 0; t < nsh; ++t) {
                                int h = holes[rng() % holes.size()];
                                int u0 = U[rng() % U.size()];
                                int sh = sub_id(h, u0);
                                int g = 0;
                                for (int u : U) if (!blocked[shift_id(u, sh)]) g++;
                                if (g > lg) { lg = g; lci = ci; lsh = sh; }
                            }
                        }
                    }
                    #pragma omp critical
                    { if (lg > bg) { bg = lg; bci = lci; bsh = lsh; } }
                }
                if (bg <= 0) break;
                int added = 0;
                for (int u : codes[bci].pts) {
                    int v = shift_id(u, bsh);
                    if (!blocked[v]) { in_set[v] = 1; mark_nbs(v, blocked); added++; cur_sz++; }
                }
                layers.push_back(added);
            }

            // Greedy completion of remaining holes
            int rem = 0;
            for (int v = 0; v < N7; ++v) if (!blocked[v]) { in_set[v] = 1; mark_nbs(v, blocked); cur_sz++; rem++; }
            if (rem > 0) layers.push_back(-rem);

            int pol_sz = cur_sz;
            if (d <= 6) {
                std::vector<uint16_t> cov(N7, 0);
                auto upd = [&](int v, int del) {
                    int vc[8], t = v;
                    for (int j = d - 1; j >= 0; --j) { vc[j] = t % 7; t /= 7; }
                    for (int m = 0; m < n3d; ++m) {
                        int u = 0;
                        for (int j = 0; j < d; ++j) {
                            int c = vc[j] + offs[m][j];
                            if (c < 0) c += 7; else if (c >= 7) c -= 7;
                            u = u * 7 + c;
                        }
                        cov[u] += del;
                    }
                };
                for (int v = 0; v < N7; ++v) if (in_set[v]) upd(v, +1);
                std::vector<int> cl, fr;
                for (int pass = 0; pass < 5; ++pass) {
                    cl.clear();
                    for (int v = 0; v < N7; ++v) if (in_set[v]) cl.push_back(v);
                    bool imp = false;
                    for (int v : cl) {
                        if (!in_set[v]) continue;
                        fr.clear();
                        int vc[8], t = v;
                        for (int j = d - 1; j >= 0; --j) { vc[j] = t % 7; t /= 7; }
                        for (int m = 0; m < n3d; ++m) {
                            int u = 0;
                            for (int j = 0; j < d; ++j) {
                                int c = vc[j] + offs[m][j];
                                if (c < 0) c += 7; else if (c >= 7) c -= 7;
                                u = u * 7 + c;
                            }
                            if (u != v && cov[u] == 1) fr.push_back(u);
                        }
                        if (fr.size() < 2) continue;
                        int ab = -1, bb = -1;
                        for (size_t i = 0; i < fr.size() && ab < 0; ++i) {
                            int ca[8], ta = fr[i];
                            for (int j = d - 1; j >= 0; --j) { ca[j] = ta % 7; ta /= 7; }
                            for (size_t q = i + 1; q < fr.size(); ++q) {
                                int tb = fr[q]; bool adj = true;
                                for (int j = d - 1; j >= 0; --j) {
                                    int df = std::abs(ca[j] - (tb % 7)); tb /= 7;
                                    if (df > 3) df = 7 - df;
                                    if (df >= 2) { adj = false; break; }
                                }
                                if (!adj) { ab = fr[i]; bb = fr[q]; break; }
                            }
                        }
                        if (ab >= 0) {
                            in_set[v] = 0; upd(v, -1);
                            in_set[ab] = 1; upd(ab, +1);
                            in_set[bb] = 1; upd(bb, +1);
                            pol_sz++; imp = true;
                        }
                    }
                    if (!imp) break;
                }
            }
            if (cur_sz > best_raw) best_raw = cur_sz;
            if (pol_sz > best_pol) { best_pol = pol_sz; best_layers = layers; }
        }
    }

    std::printf("  [IRRED MODE B] Non-parallel hole-interleaving best: raw=%d (%.5f), pol=%d (%.5f, Gate=%.2f) | layers=[",
                best_raw, std::pow((double)best_raw, 1.0 / d),
                best_pol, std::pow((double)best_pol, 1.0 / d), gate);
    for (size_t i = 0; i < best_layers.size(); ++i)
        std::printf("%d%s", best_layers[i], i + 1 == best_layers.size() ? "" : ",");
    std::printf("]\n");
    std::fflush(stdout);
}

int main() {
    std::printf("=== Stage 26 Cycle 2 — Option 4B-2 (Phase 2): Strictly IRREDUCIBLE Non-Dominating Multi-Subspace Switches ===\n");
    std::fflush(stdout);

    run_irred_family(5, 2, 2000, 50, "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_irred_5_2.txt");
    run_irred_family(6, 3, 2500, 50, "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_irred_6_3.txt");
    run_irred_family(7, 3, 1800, 40, "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_irred_7_3.txt");
    run_irred_family(8, 4, 1200, 30, "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_irred_8_4.txt");

    return 0;
}
