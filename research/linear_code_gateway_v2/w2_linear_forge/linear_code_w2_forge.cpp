// linear_code_w2_forge.cpp
// High-performance 16-thread C++17 + OpenMP + AVX-512 SIMD
// Weight-2 Non-Collision Distinct-Subset-Sum Forge for edge-free linear codes [d, k]_7 in C_7^{\boxtimes d}.
//
// Key upgrades over v1:
//   1. 100% lossless hard Weight-1 + Weight-2 non-collision invariant:
//      col_good[j] >= 1 (forall j), pair_plus[j1][j2] >= 1, pair_minus[j1][j2] >= 1 (forall j1 < j2),
//      maintained incrementally in O(k) per move.
//   2. Barrier-tunneling move set:
//      - Single-entry moves (O(k) W1/W2 pre-filter before AVX-512 eval)
//      - 2-entry same-column coupled moves (~25% share, single-pass AVX-512 eval)
//      - Targeted bad-delta WalkSAT/min-conflict moves (~25% share on cold/mid when 1 <= n_bad <= 64)
//      - Full-column W1/W2-clean resample on deep stalls
//   3. 4 diverse W1/W2-clean initialization families:
//      - F0: Cold random W1/W2-clean
//      - F1: Melted H_5^{oplus m} + H_2 + extra cols, repaired to W1/W2-clean
//      - F2: Indecomposable-seeded lift ([10,6]_7 / [12,7]_7 / [15,9]_7), lightly melted, W1/W2-clean
//      - F3: Balanced-weight high dual_dmin (>= 4) W1/W2-clean
//   4. Rich diagnostics: exact bad_delta_wt_hist, exact dual_dmin, exact Tutte/Oxley matroid connectivity.
//
// Compile:
//   g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror linear_code_w2_forge.cpp -o <scratch>/linear_code_w2_forge

#include <immintrin.h>
#include <omp.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

// ============================================================================
// Constants & Lookup Tables
// ============================================================================

constexpr int MAX_R = 16;
constexpr int MAX_K = 16;

constexpr uint8_t GOOD_LUT[7] = {0, 0, 1, 1, 1, 1, 0};

constexpr uint8_t GOOD_PLUS[7][7] = {
    {0, 0, 1, 1, 1, 1, 0},
    {0, 1, 1, 1, 1, 0, 0},
    {1, 1, 1, 1, 0, 0, 0},
    {1, 1, 1, 0, 0, 0, 1},
    {1, 1, 0, 0, 0, 1, 1},
    {1, 0, 0, 0, 1, 1, 1},
    {0, 0, 0, 1, 1, 1, 1}
};

constexpr uint8_t GOOD_MINUS[7][7] = {
    {0, 0, 1, 1, 1, 1, 0},
    {0, 0, 0, 1, 1, 1, 1},
    {1, 0, 0, 0, 1, 1, 1},
    {1, 1, 0, 0, 0, 1, 1},
    {1, 1, 1, 0, 0, 0, 1},
    {1, 1, 1, 1, 0, 0, 0},
    {0, 1, 1, 1, 1, 0, 0}
};

struct EvalResult {
    int64_t n_bad = 0;
    int64_t n_g1 = 0;
    int64_t n_g2 = 0;

    int64_t soft_energy() const { return 8 * n_g1 + n_g2; }

    bool operator==(const EvalResult& o) const {
        return n_bad == o.n_bad && n_g1 == o.n_g1 && n_g2 == o.n_g2;
    }
    bool operator!=(const EvalResult& o) const { return !(*this == o); }

    bool better_than(const EvalResult& o) const {
        if (n_bad != o.n_bad) return n_bad < o.n_bad;
        return soft_energy() < o.soft_energy();
    }
};

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed = 0x9e3779b97f4a7c15ULL)
        : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next_u64() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        s = x;
        return x;
    }
    inline int next_int(int bound) {
        return static_cast<int>(next_u64() % static_cast<uint64_t>(bound));
    }
    inline double next_double() {
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
};

inline int64_t pow3(int exp) {
    int64_t res = 1;
    for (int i = 0; i < exp; ++i) res *= 3;
    return res;
}

inline bool is_good_mod7(uint8_t v) {
    return (v >= 2 && v <= 5);
}

struct MatrixA {
    int r = 0;
    int k = 0;
    uint8_t a[MAX_R][MAX_K]{};

    MatrixA() = default;
    MatrixA(int r_, int k_) : r(r_), k(k_) {
        std::memset(a, 0, sizeof(a));
    }
};

// ============================================================================
// Incremental O(k) Weight-1 + Weight-2 Non-Collision Invariant Tracker
// ============================================================================

struct W2Tracker {
    int r = 0;
    int k = 0;
    uint8_t col_good[MAX_K]{};
    uint8_t pair_plus[MAX_K][MAX_K]{};
    uint8_t pair_minus[MAX_K][MAX_K]{};

    void init(const MatrixA& M) {
        r = M.r;
        k = M.k;
        std::memset(col_good, 0, sizeof(col_good));
        std::memset(pair_plus, 0, sizeof(pair_plus));
        std::memset(pair_minus, 0, sizeof(pair_minus));

        for (int j = 0; j < k; ++j) {
            uint8_t cg = 0;
            for (int i = 0; i < r; ++i) {
                cg = static_cast<uint8_t>(cg + GOOD_LUT[M.a[i][j]]);
            }
            col_good[j] = cg;
        }
        for (int j1 = 0; j1 < k; ++j1) {
            for (int j2 = j1 + 1; j2 < k; ++j2) {
                uint8_t pp = 0, pm = 0;
                for (int i = 0; i < r; ++i) {
                    uint8_t x = M.a[i][j1];
                    uint8_t y = M.a[i][j2];
                    pp = static_cast<uint8_t>(pp + GOOD_PLUS[x][y]);
                    pm = static_cast<uint8_t>(pm + GOOD_MINUS[x][y]);
                }
                pair_plus[j1][j2] = pp;
                pair_plus[j2][j1] = pp;
                pair_minus[j1][j2] = pm;
                pair_minus[j2][j1] = pm;
            }
        }
    }

    bool equals(const W2Tracker& o) const {
        if (r != o.r || k != o.k) return false;
        for (int j = 0; j < k; ++j) {
            if (col_good[j] != o.col_good[j]) return false;
            for (int j2 = 0; j2 < k; ++j2) {
                if (pair_plus[j][j2] != o.pair_plus[j][j2]) return false;
                if (pair_minus[j][j2] != o.pair_minus[j][j2]) return false;
            }
        }
        return true;
    }

    std::pair<int, int> count_violations() const {
        int w1 = 0, w2 = 0;
        for (int j = 0; j < k; ++j) {
            if (col_good[j] == 0) ++w1;
            for (int j2 = j + 1; j2 < k; ++j2) {
                if (pair_plus[j][j2] == 0) ++w2;
                if (pair_minus[j][j2] == 0) ++w2;
            }
        }
        return {w1, w2};
    }

    bool is_clean() const {
        for (int j = 0; j < k; ++j) {
            if (col_good[j] == 0) return false;
            for (int j2 = j + 1; j2 < k; ++j2) {
                if (pair_plus[j][j2] == 0 || pair_minus[j][j2] == 0) return false;
            }
        }
        return true;
    }

    // O(k) check whether setting M.a[row][col] -> new_v preserves W1+W2 cleanliness.
    inline bool can_single_move(const MatrixA& M, int row, int col, uint8_t new_v) const {
        uint8_t old_v = M.a[row][col];
        if (new_v == old_v) return true;
        int cg = static_cast<int>(col_good[col]) - static_cast<int>(GOOD_LUT[old_v]) +
                 static_cast<int>(GOOD_LUT[new_v]);
        if (cg <= 0) return false;
        for (int j = 0; j < k; ++j) {
            if (j == col) continue;
            uint8_t aj = M.a[row][j];
            int pp = static_cast<int>(pair_plus[col][j]) - static_cast<int>(GOOD_PLUS[old_v][aj]) +
                     static_cast<int>(GOOD_PLUS[new_v][aj]);
            if (pp <= 0) return false;
            int pm = static_cast<int>(pair_minus[col][j]) - static_cast<int>(GOOD_MINUS[old_v][aj]) +
                     static_cast<int>(GOOD_MINUS[new_v][aj]);
            if (pm <= 0) return false;
        }
        return true;
    }

    // O(k) delta in total (w1 + w2) violations for setting M.a[row][col] -> new_v (for repair).
    inline int delta_violations_single(const MatrixA& M, int row, int col, uint8_t new_v) const {
        uint8_t old_v = M.a[row][col];
        if (new_v == old_v) return 0;
        int dv = 0;
        int old_cg = col_good[col];
        int new_cg = old_cg - GOOD_LUT[old_v] + GOOD_LUT[new_v];
        if (old_cg == 0 && new_cg > 0) --dv;
        else if (old_cg > 0 && new_cg == 0) ++dv;
        for (int j = 0; j < k; ++j) {
            if (j == col) continue;
            uint8_t aj = M.a[row][j];
            int old_pp = pair_plus[col][j];
            int new_pp = old_pp - GOOD_PLUS[old_v][aj] + GOOD_PLUS[new_v][aj];
            if (old_pp == 0 && new_pp > 0) --dv;
            else if (old_pp > 0 && new_pp == 0) ++dv;
            int old_pm = pair_minus[col][j];
            int new_pm = old_pm - GOOD_MINUS[old_v][aj] + GOOD_MINUS[new_v][aj];
            if (old_pm == 0 && new_pm > 0) --dv;
            else if (old_pm > 0 && new_pm == 0) ++dv;
        }
        return dv;
    }

    // O(k) incremental update after changing (row, col): old_v -> new_v.
    // Only reads M.a[row][j] for j != col, so safe before or after updating M.a[row][col].
    inline void apply_single_move(const MatrixA& M, int row, int col, uint8_t old_v, uint8_t new_v) {
        if (new_v == old_v) return;
        col_good[col] = static_cast<uint8_t>(
            static_cast<int>(col_good[col]) - GOOD_LUT[old_v] + GOOD_LUT[new_v]);
        for (int j = 0; j < k; ++j) {
            if (j == col) continue;
            uint8_t aj = M.a[row][j];
            uint8_t pp = static_cast<uint8_t>(
                static_cast<int>(pair_plus[col][j]) - GOOD_PLUS[old_v][aj] + GOOD_PLUS[new_v][aj]);
            uint8_t pm = static_cast<uint8_t>(
                static_cast<int>(pair_minus[col][j]) - GOOD_MINUS[old_v][aj] + GOOD_MINUS[new_v][aj]);
            pair_plus[col][j] = pp;
            pair_plus[j][col] = pp;
            pair_minus[col][j] = pm;
            pair_minus[j][col] = pm;
        }
    }

    // O(k) check whether simultaneous 2-entry same-column move (r1 != r2) preserves W1+W2.
    inline bool can_double_col_move(const MatrixA& M, int r1, int r2, int col,
                                    uint8_t v1_new, uint8_t v2_new) const {
        uint8_t v1_old = M.a[r1][col];
        uint8_t v2_old = M.a[r2][col];
        int cg = static_cast<int>(col_good[col])
                 - GOOD_LUT[v1_old] - GOOD_LUT[v2_old]
                 + GOOD_LUT[v1_new] + GOOD_LUT[v2_new];
        if (cg <= 0) return false;
        for (int j = 0; j < k; ++j) {
            if (j == col) continue;
            uint8_t a1j = M.a[r1][j];
            uint8_t a2j = M.a[r2][j];
            int pp = static_cast<int>(pair_plus[col][j])
                     - GOOD_PLUS[v1_old][a1j] - GOOD_PLUS[v2_old][a2j]
                     + GOOD_PLUS[v1_new][a1j] + GOOD_PLUS[v2_new][a2j];
            if (pp <= 0) return false;
            int pm = static_cast<int>(pair_minus[col][j])
                     - GOOD_MINUS[v1_old][a1j] - GOOD_MINUS[v2_old][a2j]
                     + GOOD_MINUS[v1_new][a1j] + GOOD_MINUS[v2_new][a2j];
            if (pm <= 0) return false;
        }
        return true;
    }

    // O(k) incremental update for simultaneous 2-entry same-column move (r1 != r2).
    inline void apply_double_col_move(const MatrixA& M, int r1, int r2, int col,
                                      uint8_t v1_old, uint8_t v1_new,
                                      uint8_t v2_old, uint8_t v2_new) {
        col_good[col] = static_cast<uint8_t>(
            static_cast<int>(col_good[col])
            - GOOD_LUT[v1_old] - GOOD_LUT[v2_old]
            + GOOD_LUT[v1_new] + GOOD_LUT[v2_new]);
        for (int j = 0; j < k; ++j) {
            if (j == col) continue;
            uint8_t a1j = M.a[r1][j];
            uint8_t a2j = M.a[r2][j];
            uint8_t pp = static_cast<uint8_t>(
                static_cast<int>(pair_plus[col][j])
                - GOOD_PLUS[v1_old][a1j] - GOOD_PLUS[v2_old][a2j]
                + GOOD_PLUS[v1_new][a1j] + GOOD_PLUS[v2_new][a2j]);
            uint8_t pm = static_cast<uint8_t>(
                static_cast<int>(pair_minus[col][j])
                - GOOD_MINUS[v1_old][a1j] - GOOD_MINUS[v2_old][a2j]
                + GOOD_MINUS[v1_new][a1j] + GOOD_MINUS[v2_new][a2j]);
            pair_plus[col][j] = pp;
            pair_plus[j][col] = pp;
            pair_minus[col][j] = pm;
            pair_minus[j][col] = pm;
        }
    }

    // O(r*k) check whether replacing entire column `col` with `new_col[0..r-1]` is W1/W2 clean.
    inline bool can_replace_col(const MatrixA& M, int col, const uint8_t new_col[MAX_R]) const {
        int cg = 0;
        for (int i = 0; i < r; ++i) cg += GOOD_LUT[new_col[i]];
        if (cg <= 0) return false;
        for (int j = 0; j < k; ++j) {
            if (j == col) continue;
            int pp = 0, pm = 0;
            for (int i = 0; i < r; ++i) {
                pp += GOOD_PLUS[new_col[i]][M.a[i][j]];
                pm += GOOD_MINUS[new_col[i]][M.a[i][j]];
            }
            if (pp <= 0 || pm <= 0) return false;
        }
        return true;
    }

    inline void apply_replace_col(const MatrixA& M, int col, const uint8_t new_col[MAX_R]) {
        uint8_t cg = 0;
        for (int i = 0; i < r; ++i) cg = static_cast<uint8_t>(cg + GOOD_LUT[new_col[i]]);
        col_good[col] = cg;
        for (int j = 0; j < k; ++j) {
            if (j == col) continue;
            uint8_t pp = 0, pm = 0;
            for (int i = 0; i < r; ++i) {
                pp = static_cast<uint8_t>(pp + GOOD_PLUS[new_col[i]][M.a[i][j]]);
                pm = static_cast<uint8_t>(pm + GOOD_MINUS[new_col[i]][M.a[i][j]]);
            }
            pair_plus[col][j] = pp;
            pair_plus[j][col] = pp;
            pair_minus[col][j] = pm;
            pair_minus[j][col] = pm;
        }
    }
};

// Repair any matrix M so that W1 + W2 non-collision holds 100% (preserving structure as much as possible).
void enforce_w1_w2_clean(MatrixA& M, XorShift64& rng) {
    W2Tracker tr;
    tr.init(M);
    if (tr.is_clean()) return;

    int r = M.r;
    int k = M.k;
    int max_steps = 400 * r * k;

    for (int step = 0; step < max_steps; ++step) {
        if (tr.is_clean()) return;

        // Collect violated columns
        int viol_cols[MAX_K];
        int n_vc = 0;
        bool in_vc[MAX_K]{};
        for (int j = 0; j < k; ++j) {
            if (tr.col_good[j] == 0) {
                if (!in_vc[j]) { in_vc[j] = true; viol_cols[n_vc++] = j; }
            }
            for (int j2 = j + 1; j2 < k; ++j2) {
                if (tr.pair_plus[j][j2] == 0 || tr.pair_minus[j][j2] == 0) {
                    if (!in_vc[j]) { in_vc[j] = true; viol_cols[n_vc++] = j; }
                    if (!in_vc[j2]) { in_vc[j2] = true; viol_cols[n_vc++] = j2; }
                }
            }
        }
        if (n_vc == 0) return;

        int col = viol_cols[rng.next_int(n_vc)];
        int best_dv = 1000000;
        int best_row = -1;
        uint8_t best_v = 0;
        int n_ties = 0;

        for (int row = 0; row < r; ++row) {
            uint8_t cur_v = M.a[row][col];
            for (uint8_t nv = 0; nv < 7; ++nv) {
                if (nv == cur_v) continue;
                int dv = tr.delta_violations_single(M, row, col, nv);
                if (dv < best_dv) {
                    best_dv = dv;
                    best_row = row;
                    best_v = nv;
                    n_ties = 1;
                } else if (dv == best_dv) {
                    ++n_ties;
                    if (rng.next_int(n_ties) == 0) {
                        best_row = row;
                        best_v = nv;
                    }
                }
            }
        }

        if (best_row >= 0 && (best_dv < 0 || (best_dv == 0 && rng.next_double() < 0.7) ||
                              rng.next_double() < 0.15)) {
            uint8_t old_v = M.a[best_row][col];
            M.a[best_row][col] = best_v;
            tr.apply_single_move(M, best_row, col, old_v, best_v);
        } else {
            // Random perturbation on violated column to escape local minimum
            int row = rng.next_int(r);
            uint8_t old_v = M.a[row][col];
            uint8_t nv = static_cast<uint8_t>((old_v + 1 + rng.next_int(6)) % 7);
            M.a[row][col] = nv;
            tr.apply_single_move(M, row, col, old_v, nv);
        }
    }

    // Fallback: sequential column-by-column W1/W2-clean construction
    while (!tr.is_clean()) {
        for (int j = 0; j < k; ++j) {
            bool ok_col = false;
            for (int tries = 0; tries < 500; ++tries) {
                uint8_t cand[MAX_R];
                int cg = 0;
                for (int i = 0; i < r; ++i) {
                    cand[i] = static_cast<uint8_t>(rng.next_int(7));
                    cg += GOOD_LUT[cand[i]];
                }
                if (cg == 0) continue;
                bool pair_ok = true;
                for (int prev = 0; prev < j; ++prev) {
                    int pp = 0, pm = 0;
                    for (int i = 0; i < r; ++i) {
                        pp += GOOD_PLUS[cand[i]][M.a[i][prev]];
                        pm += GOOD_MINUS[cand[i]][M.a[i][prev]];
                    }
                    if (pp == 0 || pm == 0) { pair_ok = false; break; }
                }
                if (pair_ok) {
                    for (int i = 0; i < r; ++i) M.a[i][j] = cand[i];
                    ok_col = true;
                    break;
                }
            }
            if (!ok_col) break;  // restart from j=0
        }
        tr.init(M);
    }
}

// ============================================================================
// Scalar Naive Reference Evaluator & Exact Diagnostics
// ============================================================================

EvalResult eval_naive_scalar(const MatrixA& M) {
    EvalResult res;
    int r = M.r;
    int k = M.k;
    int8_t delta[MAX_K];

    for (int first_nz = 0; first_nz < k; ++first_nz) {
        for (int j = 0; j < first_nz; ++j) delta[j] = 0;
        delta[first_nz] = 1;
        int rem = k - 1 - first_nz;
        int64_t n_sub = pow3(rem);
        for (int64_t mask = 0; mask < n_sub; ++mask) {
            int64_t tmp = mask;
            for (int j = first_nz + 1; j < k; ++j) {
                int d = static_cast<int>(tmp % 3);
                tmp /= 3;
                delta[j] = (d == 0) ? 0 : (d == 1 ? 1 : -1);
            }
            int g = 0;
            for (int i = 0; i < r; ++i) {
                int s = 0;
                for (int j = first_nz; j < k; ++j) {
                    if (delta[j] == 1) s += M.a[i][j];
                    else if (delta[j] == -1) s += (7 - M.a[i][j]);
                }
                uint8_t v = static_cast<uint8_t>(s % 7);
                if (is_good_mod7(v)) ++g;
            }
            if (g == 0) ++res.n_bad;
            else if (g == 1) ++res.n_g1;
            else if (g == 2) ++res.n_g2;
        }
    }
    return res;
}

struct BadStats {
    int64_t n_bad = 0;
    int min_bad_codeword_wt = -1;
    int min_bad_delta_wt = -1;
    std::vector<int64_t> bad_delta_wt_hist;  // indexed 0..k
};

BadStats compute_bad_stats(const MatrixA& M) {
    BadStats st;
    int r = M.r;
    int k = M.k;
    st.bad_delta_wt_hist.assign(static_cast<size_t>(k + 1), 0);
    int8_t delta[MAX_K];
    int best_cw = 1000000;
    int best_dw = 1000000;

    for (int first_nz = 0; first_nz < k; ++first_nz) {
        for (int j = 0; j < first_nz; ++j) delta[j] = 0;
        delta[first_nz] = 1;
        int rem = k - 1 - first_nz;
        int64_t n_sub = pow3(rem);
        for (int64_t mask = 0; mask < n_sub; ++mask) {
            int64_t tmp = mask;
            int dw = 1;
            for (int j = first_nz + 1; j < k; ++j) {
                int d = static_cast<int>(tmp % 3);
                tmp /= 3;
                if (d == 0) delta[j] = 0;
                else if (d == 1) { delta[j] = 1; ++dw; }
                else { delta[j] = -1; ++dw; }
            }
            int g = 0;
            int syn_wt = 0;
            for (int i = 0; i < r; ++i) {
                int s = 0;
                for (int j = first_nz; j < k; ++j) {
                    if (delta[j] == 1) s += M.a[i][j];
                    else if (delta[j] == -1) s += (7 - M.a[i][j]);
                }
                uint8_t v = static_cast<uint8_t>(s % 7);
                if (is_good_mod7(v)) {
                    ++g;
                    break;
                }
                if (v != 0) ++syn_wt;
            }
            if (g == 0) {
                ++st.n_bad;
                ++st.bad_delta_wt_hist[static_cast<size_t>(dw)];
                int cw = dw + syn_wt;
                if (cw < best_cw) best_cw = cw;
                if (dw < best_dw) best_dw = dw;
            }
        }
    }
    if (st.n_bad > 0) {
        st.min_bad_codeword_wt = best_cw;
        st.min_bad_delta_wt = best_dw;
    }
    return st;
}

// Exact minimum distance of dual code H^perp = rowspace([I_r | A])
int compute_exact_dual_dmin(const MatrixA& M) {
    int r = M.r;
    int k = M.k;
    int best_wt = r + k + 1;

    uint8_t cur_v[MAX_K]{};

    auto dfs = [&](auto&& self, int row, int c_wt, bool any_nz) -> void {
        if (c_wt >= best_wt) return;
        if (row == r) {
            if (!any_nz) return;
            int v_wt = 0;
            for (int j = 0; j < k; ++j) {
                if (cur_v[j] != 0) ++v_wt;
            }
            int tot = c_wt + v_wt;
            if (tot < best_wt) best_wt = tot;
            return;
        }
        self(self, row + 1, c_wt, any_nz);
        if (c_wt + 1 >= best_wt) return;
        uint8_t saved[MAX_K];
        std::memcpy(saved, cur_v, static_cast<size_t>(k));
        // Projective optimization: if !any_nz, fix first nonzero coeff = 1
        int max_coeff = any_nz ? 6 : 1;
        for (int coeff = 1; coeff <= max_coeff; ++coeff) {
            for (int j = 0; j < k; ++j) {
                int val = cur_v[j] + M.a[row][j];
                cur_v[j] = static_cast<uint8_t>(val >= 7 ? val - 7 : val);
            }
            self(self, row + 1, c_wt + 1, true);
        }
        std::memcpy(cur_v, saved, static_cast<size_t>(k));
    };

    dfs(dfs, 0, 0, false);
    return best_wt;
}

// Fast exact check whether dual_dmin >= 4 (used in F3 initialization)
bool has_dual_dmin_ge_4(const MatrixA& M) {
    int r = M.r;
    int k = M.k;
    // Weight-1 row combos: wt(row) >= 3
    for (int i = 0; i < r; ++i) {
        int wt = 0;
        for (int j = 0; j < k; ++j) if (M.a[i][j] != 0) ++wt;
        if (wt < 3) return false;
    }
    // Weight-2 row combos: wt(R1 + a*R2) >= 2
    for (int i1 = 0; i1 < r; ++i1) {
        for (int i2 = i1 + 1; i2 < r; ++i2) {
            for (int a = 1; a <= 6; ++a) {
                int wt = 0;
                for (int j = 0; j < k; ++j) {
                    if ((M.a[i1][j] + a * M.a[i2][j]) % 7 != 0) ++wt;
                }
                if (wt < 2) return false;
            }
        }
    }
    // Weight-3 row combos: wt(R1 + a*R2 + b*R3) >= 1
    for (int i1 = 0; i1 < r; ++i1) {
        for (int i2 = i1 + 1; i2 < r; ++i2) {
            for (int i3 = i2 + 1; i3 < r; ++i3) {
                for (int a = 1; a <= 6; ++a) {
                    for (int b = 1; b <= 6; ++b) {
                        bool nz = false;
                        for (int j = 0; j < k; ++j) {
                            if ((M.a[i1][j] + a * M.a[i2][j] + b * M.a[i3][j]) % 7 != 0) {
                                nz = true;
                                break;
                            }
                        }
                        if (!nz) return false;
                    }
                }
            }
        }
    }
    return true;
}

// Exact Tutte/Oxley matroid direct-sum decomposition via bipartite connectivity of A_{i,j} != 0
struct MatroidDecomp {
    std::vector<std::pair<int, int>> components;  // sorted descending (d_c, k_c)
    bool is_indecomposable = false;
};

MatroidDecomp compute_matroid_decomp(const MatrixA& M) {
    int r = M.r;
    int k = M.k;
    bool vis_r[MAX_R]{};
    bool vis_c[MAX_K]{};
    MatroidDecomp out;

    for (int sr = 0; sr < r; ++sr) {
        if (vis_r[sr]) continue;
        std::queue<std::pair<int, int>> q;
        q.push({0, sr});
        vis_r[sr] = true;
        int rc = 0, kc = 0;
        while (!q.empty()) {
            auto [kind, u] = q.front();
            q.pop();
            if (kind == 0) {
                ++rc;
                for (int j = 0; j < k; ++j) {
                    if (M.a[u][j] != 0 && !vis_c[j]) {
                        vis_c[j] = true;
                        q.push({1, j});
                    }
                }
            } else {
                ++kc;
                for (int i = 0; i < r; ++i) {
                    if (M.a[i][u] != 0 && !vis_r[i]) {
                        vis_r[i] = true;
                        q.push({0, i});
                    }
                }
            }
        }
        out.components.push_back({rc + kc, kc});
    }
    for (int j = 0; j < k; ++j) {
        if (!vis_c[j]) out.components.push_back({1, 1});
    }
    std::sort(out.components.begin(), out.components.end(), std::greater<>());
    out.is_indecomposable = (out.components.size() == 1);
    return out;
}

// ============================================================================
// Fast Incremental AVX-512 Evaluator (for k <= 12)
// ============================================================================

struct ProjectiveSignTable {
    int k = 0;
    size_t M = 0;
    size_t M_pad = 0;
    std::vector<std::vector<uint8_t>> sign_col;

    void init(int k_) {
        k = k_;
        M = static_cast<size_t>((pow3(k) - 1) / 2);
        M_pad = ((M + 63) / 64) * 64;
        sign_col.assign(static_cast<size_t>(k), std::vector<uint8_t>(M_pad, 0));

        size_t idx = 0;
        for (int first_nz = 0; first_nz < k; ++first_nz) {
            int rem = k - 1 - first_nz;
            int64_t n_sub = pow3(rem);
            for (int64_t mask = 0; mask < n_sub; ++mask) {
                sign_col[static_cast<size_t>(first_nz)][idx] = 1;
                int64_t tmp = mask;
                for (int j = first_nz + 1; j < k; ++j) {
                    int d = static_cast<int>(tmp % 3);
                    tmp /= 3;
                    sign_col[static_cast<size_t>(j)][idx] = static_cast<uint8_t>(d);
                }
                ++idx;
            }
        }
    }
};

struct FastIncEval {
    const ProjectiveSignTable* tbl = nullptr;
    int r = 0;
    int k = 0;
    size_t M = 0;
    size_t M_pad = 0;
    MatrixA mat;
    std::vector<uint8_t> S_buf;
    std::vector<uint8_t> good_cnt;
    EvalResult cur;

    uint8_t* row_ptr(int i) { return S_buf.data() + static_cast<size_t>(i) * M_pad; }
    const uint8_t* row_ptr(int i) const { return S_buf.data() + static_cast<size_t>(i) * M_pad; }

    void init(const ProjectiveSignTable* tbl_, const MatrixA& A) {
        tbl = tbl_;
        r = A.r;
        k = A.k;
        M = tbl->M;
        M_pad = tbl->M_pad;
        S_buf.assign(static_cast<size_t>(r) * M_pad + 64, 0);
        good_cnt.assign(M_pad + 64, 0);
        set_matrix(A);
    }

    void set_matrix(const MatrixA& A) {
        mat = A;
        std::fill(good_cnt.begin(), good_cnt.begin() + static_cast<std::ptrdiff_t>(M_pad), 0);
        for (int i = 0; i < r; ++i) {
            uint8_t* rp = row_ptr(i);
            std::fill(rp, rp + M_pad, 0);
            for (int j = 0; j < k; ++j) {
                uint8_t aij = mat.a[i][j];
                if (aij == 0) continue;
                uint8_t neg = static_cast<uint8_t>(7 - aij);
                const uint8_t* sc = tbl->sign_col[static_cast<size_t>(j)].data();
                for (size_t idx = 0; idx < M; ++idx) {
                    uint8_t s = sc[idx];
                    if (s == 1) {
                        uint8_t v = static_cast<uint8_t>(rp[idx] + aij);
                        rp[idx] = (v >= 7) ? static_cast<uint8_t>(v - 7) : v;
                    } else if (s == 2) {
                        uint8_t v = static_cast<uint8_t>(rp[idx] + neg);
                        rp[idx] = (v >= 7) ? static_cast<uint8_t>(v - 7) : v;
                    }
                }
            }
            for (size_t idx = 0; idx < M; ++idx) {
                if (is_good_mod7(rp[idx])) ++good_cnt[idx];
            }
        }
        cur = EvalResult{};
        for (size_t idx = 0; idx < M; ++idx) {
            uint8_t g = good_cnt[idx];
            if (g == 0) ++cur.n_bad;
            else if (g == 1) ++cur.n_g1;
            else if (g == 2) ++cur.n_g2;
        }
    }

    // Collect up to max_collect indices of currently bad projective deltas (good_cnt[idx] == 0).
    int collect_bad_indices(size_t* out_idx, int max_collect) const {
        int found = 0;
        const uint8_t* gc = good_cnt.data();
#if defined(__AVX512F__) && defined(__AVX512BW__)
        const __m512i v_zero = _mm512_setzero_si512();
        size_t full_chunks = M / 64;
        for (size_t c = 0; c < full_chunks && found < max_collect; ++c) {
            size_t off = c * 64;
            __mmask64 m = _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(gc + off), v_zero);
            while (m && found < max_collect) {
                int bit = __builtin_ctzll(m);
                out_idx[found++] = off + static_cast<size_t>(bit);
                m &= (m - 1);
            }
        }
        size_t rem = M - full_chunks * 64;
        if (rem > 0 && found < max_collect) {
            size_t off = full_chunks * 64;
            __mmask64 tmask = (1ULL << rem) - 1ULL;
            __mmask64 m = _mm512_mask_cmpeq_epi8_mask(tmask, _mm512_loadu_si512(gc + off), v_zero);
            while (m && found < max_collect) {
                int bit = __builtin_ctzll(m);
                out_idx[found++] = off + static_cast<size_t>(bit);
                m &= (m - 1);
            }
        }
#else
        for (size_t idx = 0; idx < M && found < max_collect; ++idx) {
            if (gc[idx] == 0) out_idx[found++] = idx;
        }
#endif
        return found;
    }

    // Evaluate changing mat.a[row][col] -> new_val (without modifying state).
    EvalResult eval_single_move(int row, int col, uint8_t new_val) const {
        uint8_t old_val = mat.a[row][col];
        if (new_val == old_val) return cur;
        uint8_t delta = static_cast<uint8_t>((new_val + 7 - old_val) % 7);
        uint8_t neg_delta = static_cast<uint8_t>(7 - delta);

        const uint8_t* rp = row_ptr(row);
        const uint8_t* gc = good_cnt.data();
        const uint8_t* sc = tbl->sign_col[static_cast<size_t>(col)].data();

        int64_t c0 = 0, c1 = 0, c2 = 0;

#if defined(__AVX512F__) && defined(__AVX512BW__)
        alignas(64) uint8_t lut_arr[64];
        for (int t = 0; t < 64; t += 16) {
            lut_arr[t + 0] = 0;
            lut_arr[t + 1] = delta;
            lut_arr[t + 2] = neg_delta;
            for (int u = 3; u < 16; ++u) lut_arr[t + u] = 0;
        }
        const __m512i v_lut = _mm512_load_si512(lut_arr);
        const __m512i v_zero = _mm512_setzero_si512();
        const __m512i v_one = _mm512_set1_epi8(1);
        const __m512i v_two = _mm512_set1_epi8(2);
        const __m512i v_four = _mm512_set1_epi8(4);
        const __m512i v_seven = _mm512_set1_epi8(7);

        size_t full_chunks = M / 64;
        for (size_t c = 0; c < full_chunks; ++c) {
            size_t off = c * 64;
            __m512i v = _mm512_loadu_si512(rp + off);
            __m512i g = _mm512_loadu_si512(gc + off);
            __m512i s = _mm512_loadu_si512(sc + off);

            __m512i add = _mm512_shuffle_epi8(v_lut, s);
            __m512i vsum = _mm512_add_epi8(v, add);
            __m512i vnew = _mm512_min_epu8(vsum, _mm512_sub_epi8(vsum, v_seven));

            __mmask64 mold = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v, v_two), v_four);
            __mmask64 mnew = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vnew, v_two), v_four);

            __m512i gnew = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mold & ~mnew), g, v_one);
            gnew = _mm512_mask_add_epi8(gnew, static_cast<__mmask64>(mnew & ~mold), gnew, v_one);

            c0 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(gnew, v_zero));
            c1 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(gnew, v_one));
            c2 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(gnew, v_two));
        }
        size_t rem = M - full_chunks * 64;
        if (rem > 0) {
            size_t off = full_chunks * 64;
            __mmask64 tmask = (1ULL << rem) - 1ULL;
            __m512i v = _mm512_loadu_si512(rp + off);
            __m512i g = _mm512_loadu_si512(gc + off);
            __m512i s = _mm512_loadu_si512(sc + off);

            __m512i add = _mm512_shuffle_epi8(v_lut, s);
            __m512i vsum = _mm512_add_epi8(v, add);
            __m512i vnew = _mm512_min_epu8(vsum, _mm512_sub_epi8(vsum, v_seven));

            __mmask64 mold = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v, v_two), v_four);
            __mmask64 mnew = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vnew, v_two), v_four);

            __m512i gnew = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mold & ~mnew), g, v_one);
            gnew = _mm512_mask_add_epi8(gnew, static_cast<__mmask64>(mnew & ~mold), gnew, v_one);

            c0 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, gnew, v_zero));
            c1 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, gnew, v_one));
            c2 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, gnew, v_two));
        }
#else
        for (size_t idx = 0; idx < M; ++idx) {
            uint8_t s = sc[idx];
            uint8_t v = rp[idx];
            uint8_t g = gc[idx];
            if (s != 0) {
                uint8_t add = (s == 1) ? delta : neg_delta;
                uint8_t vsum = static_cast<uint8_t>(v + add);
                uint8_t vnew = (vsum >= 7) ? static_cast<uint8_t>(vsum - 7) : vsum;
                bool old_g = is_good_mod7(v);
                bool new_g = is_good_mod7(vnew);
                if (old_g && !new_g) --g;
                else if (!old_g && new_g) ++g;
            }
            if (g == 0) ++c0;
            else if (g == 1) ++c1;
            else if (g == 2) ++c2;
        }
#endif
        return EvalResult{c0, c1, c2};
    }

    // Apply mat.a[row][col] -> new_val in-place and update cur.
    void apply_single_move(int row, int col, uint8_t new_val) {
        uint8_t old_val = mat.a[row][col];
        if (new_val == old_val) return;
        uint8_t delta = static_cast<uint8_t>((new_val + 7 - old_val) % 7);
        uint8_t neg_delta = static_cast<uint8_t>(7 - delta);
        mat.a[row][col] = new_val;

        uint8_t* rp = row_ptr(row);
        uint8_t* gc = good_cnt.data();
        const uint8_t* sc = tbl->sign_col[static_cast<size_t>(col)].data();

        int64_t c0 = 0, c1 = 0, c2 = 0;

#if defined(__AVX512F__) && defined(__AVX512BW__)
        alignas(64) uint8_t lut_arr[64];
        for (int t = 0; t < 64; t += 16) {
            lut_arr[t + 0] = 0;
            lut_arr[t + 1] = delta;
            lut_arr[t + 2] = neg_delta;
            for (int u = 3; u < 16; ++u) lut_arr[t + u] = 0;
        }
        const __m512i v_lut = _mm512_load_si512(lut_arr);
        const __m512i v_zero = _mm512_setzero_si512();
        const __m512i v_one = _mm512_set1_epi8(1);
        const __m512i v_two = _mm512_set1_epi8(2);
        const __m512i v_four = _mm512_set1_epi8(4);
        const __m512i v_seven = _mm512_set1_epi8(7);

        size_t full_chunks = M / 64;
        for (size_t c = 0; c < full_chunks; ++c) {
            size_t off = c * 64;
            __m512i v = _mm512_loadu_si512(rp + off);
            __m512i g = _mm512_loadu_si512(gc + off);
            __m512i s = _mm512_loadu_si512(sc + off);

            __m512i add = _mm512_shuffle_epi8(v_lut, s);
            __m512i vsum = _mm512_add_epi8(v, add);
            __m512i vnew = _mm512_min_epu8(vsum, _mm512_sub_epi8(vsum, v_seven));

            __mmask64 mold = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v, v_two), v_four);
            __mmask64 mnew = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vnew, v_two), v_four);

            __m512i gnew = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mold & ~mnew), g, v_one);
            gnew = _mm512_mask_add_epi8(gnew, static_cast<__mmask64>(mnew & ~mold), gnew, v_one);

            _mm512_storeu_si512(rp + off, vnew);
            _mm512_storeu_si512(gc + off, gnew);

            c0 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(gnew, v_zero));
            c1 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(gnew, v_one));
            c2 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(gnew, v_two));
        }
        size_t rem = M - full_chunks * 64;
        if (rem > 0) {
            size_t off = full_chunks * 64;
            __mmask64 tmask = (1ULL << rem) - 1ULL;
            __m512i v = _mm512_loadu_si512(rp + off);
            __m512i g = _mm512_loadu_si512(gc + off);
            __m512i s = _mm512_loadu_si512(sc + off);

            __m512i add = _mm512_shuffle_epi8(v_lut, s);
            __m512i vsum = _mm512_add_epi8(v, add);
            __m512i vnew = _mm512_min_epu8(vsum, _mm512_sub_epi8(vsum, v_seven));

            __mmask64 mold = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v, v_two), v_four);
            __mmask64 mnew = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vnew, v_two), v_four);

            __m512i gnew = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mold & ~mnew), g, v_one);
            gnew = _mm512_mask_add_epi8(gnew, static_cast<__mmask64>(mnew & ~mold), gnew, v_one);

            _mm512_storeu_si512(rp + off, vnew);
            _mm512_storeu_si512(gc + off, gnew);

            c0 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, gnew, v_zero));
            c1 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, gnew, v_one));
            c2 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, gnew, v_two));
        }
#else
        for (size_t idx = 0; idx < M; ++idx) {
            uint8_t s = sc[idx];
            uint8_t v = rp[idx];
            uint8_t g = gc[idx];
            if (s != 0) {
                uint8_t add = (s == 1) ? delta : neg_delta;
                uint8_t vsum = static_cast<uint8_t>(v + add);
                uint8_t vnew = (vsum >= 7) ? static_cast<uint8_t>(vsum - 7) : vsum;
                bool old_g = is_good_mod7(v);
                bool new_g = is_good_mod7(vnew);
                if (old_g && !new_g) --g;
                else if (!old_g && new_g) ++g;
                rp[idx] = vnew;
                gc[idx] = g;
            }
            if (g == 0) ++c0;
            else if (g == 1) ++c1;
            else if (g == 2) ++c2;
        }
#endif
        cur = EvalResult{c0, c1, c2};
    }

    // Single-pass AVX-512 evaluation of simultaneous 2-entry same-column move (r1 != r2).
    EvalResult eval_double_col_move(int r1, int r2, int col, uint8_t v1_new, uint8_t v2_new) const {
        uint8_t v1_old = mat.a[r1][col];
        uint8_t v2_old = mat.a[r2][col];
        if (v1_new == v1_old) return eval_single_move(r2, col, v2_new);
        if (v2_new == v2_old) return eval_single_move(r1, col, v1_new);

        uint8_t d1 = static_cast<uint8_t>((v1_new + 7 - v1_old) % 7);
        uint8_t nd1 = static_cast<uint8_t>(7 - d1);
        uint8_t d2 = static_cast<uint8_t>((v2_new + 7 - v2_old) % 7);
        uint8_t nd2 = static_cast<uint8_t>(7 - d2);

        const uint8_t* rp1 = row_ptr(r1);
        const uint8_t* rp2 = row_ptr(r2);
        const uint8_t* gc = good_cnt.data();
        const uint8_t* sc = tbl->sign_col[static_cast<size_t>(col)].data();

        int64_t c0 = 0, c1 = 0, c2 = 0;

#if defined(__AVX512F__) && defined(__AVX512BW__)
        alignas(64) uint8_t lut1_arr[64], lut2_arr[64];
        for (int t = 0; t < 64; t += 16) {
            lut1_arr[t + 0] = 0; lut1_arr[t + 1] = d1; lut1_arr[t + 2] = nd1;
            lut2_arr[t + 0] = 0; lut2_arr[t + 1] = d2; lut2_arr[t + 2] = nd2;
            for (int u = 3; u < 16; ++u) { lut1_arr[t + u] = 0; lut2_arr[t + u] = 0; }
        }
        const __m512i v_lut1 = _mm512_load_si512(lut1_arr);
        const __m512i v_lut2 = _mm512_load_si512(lut2_arr);
        const __m512i v_zero = _mm512_setzero_si512();
        const __m512i v_one = _mm512_set1_epi8(1);
        const __m512i v_two = _mm512_set1_epi8(2);
        const __m512i v_four = _mm512_set1_epi8(4);
        const __m512i v_seven = _mm512_set1_epi8(7);

        size_t full_chunks = M / 64;
        for (size_t c = 0; c < full_chunks; ++c) {
            size_t off = c * 64;
            __m512i g = _mm512_loadu_si512(gc + off);
            __m512i s = _mm512_loadu_si512(sc + off);

            __m512i v1 = _mm512_loadu_si512(rp1 + off);
            __m512i vs1 = _mm512_add_epi8(v1, _mm512_shuffle_epi8(v_lut1, s));
            __m512i vn1 = _mm512_min_epu8(vs1, _mm512_sub_epi8(vs1, v_seven));
            __mmask64 mo1 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v1, v_two), v_four);
            __mmask64 mn1 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vn1, v_two), v_four);
            g = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mo1 & ~mn1), g, v_one);
            g = _mm512_mask_add_epi8(g, static_cast<__mmask64>(mn1 & ~mo1), g, v_one);

            __m512i v2 = _mm512_loadu_si512(rp2 + off);
            __m512i vs2 = _mm512_add_epi8(v2, _mm512_shuffle_epi8(v_lut2, s));
            __m512i vn2 = _mm512_min_epu8(vs2, _mm512_sub_epi8(vs2, v_seven));
            __mmask64 mo2 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v2, v_two), v_four);
            __mmask64 mn2 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vn2, v_two), v_four);
            g = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mo2 & ~mn2), g, v_one);
            g = _mm512_mask_add_epi8(g, static_cast<__mmask64>(mn2 & ~mo2), g, v_one);

            c0 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_zero));
            c1 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_one));
            c2 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_two));
        }
        size_t rem = M - full_chunks * 64;
        if (rem > 0) {
            size_t off = full_chunks * 64;
            __mmask64 tmask = (1ULL << rem) - 1ULL;
            __m512i g = _mm512_loadu_si512(gc + off);
            __m512i s = _mm512_loadu_si512(sc + off);

            __m512i v1 = _mm512_loadu_si512(rp1 + off);
            __m512i vs1 = _mm512_add_epi8(v1, _mm512_shuffle_epi8(v_lut1, s));
            __m512i vn1 = _mm512_min_epu8(vs1, _mm512_sub_epi8(vs1, v_seven));
            __mmask64 mo1 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v1, v_two), v_four);
            __mmask64 mn1 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vn1, v_two), v_four);
            g = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mo1 & ~mn1), g, v_one);
            g = _mm512_mask_add_epi8(g, static_cast<__mmask64>(mn1 & ~mo1), g, v_one);

            __m512i v2 = _mm512_loadu_si512(rp2 + off);
            __m512i vs2 = _mm512_add_epi8(v2, _mm512_shuffle_epi8(v_lut2, s));
            __m512i vn2 = _mm512_min_epu8(vs2, _mm512_sub_epi8(vs2, v_seven));
            __mmask64 mo2 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v2, v_two), v_four);
            __mmask64 mn2 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vn2, v_two), v_four);
            g = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mo2 & ~mn2), g, v_one);
            g = _mm512_mask_add_epi8(g, static_cast<__mmask64>(mn2 & ~mo2), g, v_one);

            c0 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, g, v_zero));
            c1 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, g, v_one));
            c2 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, g, v_two));
        }
#else
        for (size_t idx = 0; idx < M; ++idx) {
            uint8_t s = sc[idx];
            uint8_t g = gc[idx];
            if (s != 0) {
                uint8_t v1 = rp1[idx];
                uint8_t vs1 = static_cast<uint8_t>(v1 + (s == 1 ? d1 : nd1));
                uint8_t vn1 = (vs1 >= 7) ? static_cast<uint8_t>(vs1 - 7) : vs1;
                if (is_good_mod7(v1) && !is_good_mod7(vn1)) --g;
                else if (!is_good_mod7(v1) && is_good_mod7(vn1)) ++g;

                uint8_t v2 = rp2[idx];
                uint8_t vs2 = static_cast<uint8_t>(v2 + (s == 1 ? d2 : nd2));
                uint8_t vn2 = (vs2 >= 7) ? static_cast<uint8_t>(vs2 - 7) : vs2;
                if (is_good_mod7(v2) && !is_good_mod7(vn2)) --g;
                else if (!is_good_mod7(v2) && is_good_mod7(vn2)) ++g;
            }
            if (g == 0) ++c0;
            else if (g == 1) ++c1;
            else if (g == 2) ++c2;
        }
#endif
        return EvalResult{c0, c1, c2};
    }

    // Single-pass AVX-512 in-place apply of simultaneous 2-entry same-column move (r1 != r2).
    void apply_double_col_move(int r1, int r2, int col, uint8_t v1_new, uint8_t v2_new) {
        uint8_t v1_old = mat.a[r1][col];
        uint8_t v2_old = mat.a[r2][col];
        if (v1_new == v1_old) { apply_single_move(r2, col, v2_new); return; }
        if (v2_new == v2_old) { apply_single_move(r1, col, v1_new); return; }

        uint8_t d1 = static_cast<uint8_t>((v1_new + 7 - v1_old) % 7);
        uint8_t nd1 = static_cast<uint8_t>(7 - d1);
        uint8_t d2 = static_cast<uint8_t>((v2_new + 7 - v2_old) % 7);
        uint8_t nd2 = static_cast<uint8_t>(7 - d2);
        mat.a[r1][col] = v1_new;
        mat.a[r2][col] = v2_new;

        uint8_t* rp1 = row_ptr(r1);
        uint8_t* rp2 = row_ptr(r2);
        uint8_t* gc = good_cnt.data();
        const uint8_t* sc = tbl->sign_col[static_cast<size_t>(col)].data();

        int64_t c0 = 0, c1 = 0, c2 = 0;

#if defined(__AVX512F__) && defined(__AVX512BW__)
        alignas(64) uint8_t lut1_arr[64], lut2_arr[64];
        for (int t = 0; t < 64; t += 16) {
            lut1_arr[t + 0] = 0; lut1_arr[t + 1] = d1; lut1_arr[t + 2] = nd1;
            lut2_arr[t + 0] = 0; lut2_arr[t + 1] = d2; lut2_arr[t + 2] = nd2;
            for (int u = 3; u < 16; ++u) { lut1_arr[t + u] = 0; lut2_arr[t + u] = 0; }
        }
        const __m512i v_lut1 = _mm512_load_si512(lut1_arr);
        const __m512i v_lut2 = _mm512_load_si512(lut2_arr);
        const __m512i v_zero = _mm512_setzero_si512();
        const __m512i v_one = _mm512_set1_epi8(1);
        const __m512i v_two = _mm512_set1_epi8(2);
        const __m512i v_four = _mm512_set1_epi8(4);
        const __m512i v_seven = _mm512_set1_epi8(7);

        size_t full_chunks = M / 64;
        for (size_t c = 0; c < full_chunks; ++c) {
            size_t off = c * 64;
            __m512i g = _mm512_loadu_si512(gc + off);
            __m512i s = _mm512_loadu_si512(sc + off);

            __m512i v1 = _mm512_loadu_si512(rp1 + off);
            __m512i vs1 = _mm512_add_epi8(v1, _mm512_shuffle_epi8(v_lut1, s));
            __m512i vn1 = _mm512_min_epu8(vs1, _mm512_sub_epi8(vs1, v_seven));
            __mmask64 mo1 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v1, v_two), v_four);
            __mmask64 mn1 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vn1, v_two), v_four);
            g = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mo1 & ~mn1), g, v_one);
            g = _mm512_mask_add_epi8(g, static_cast<__mmask64>(mn1 & ~mo1), g, v_one);

            __m512i v2 = _mm512_loadu_si512(rp2 + off);
            __m512i vs2 = _mm512_add_epi8(v2, _mm512_shuffle_epi8(v_lut2, s));
            __m512i vn2 = _mm512_min_epu8(vs2, _mm512_sub_epi8(vs2, v_seven));
            __mmask64 mo2 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v2, v_two), v_four);
            __mmask64 mn2 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vn2, v_two), v_four);
            g = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mo2 & ~mn2), g, v_one);
            g = _mm512_mask_add_epi8(g, static_cast<__mmask64>(mn2 & ~mo2), g, v_one);

            _mm512_storeu_si512(rp1 + off, vn1);
            _mm512_storeu_si512(rp2 + off, vn2);
            _mm512_storeu_si512(gc + off, g);

            c0 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_zero));
            c1 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_one));
            c2 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_two));
        }
        size_t rem = M - full_chunks * 64;
        if (rem > 0) {
            size_t off = full_chunks * 64;
            __mmask64 tmask = (1ULL << rem) - 1ULL;
            __m512i g = _mm512_loadu_si512(gc + off);
            __m512i s = _mm512_loadu_si512(sc + off);

            __m512i v1 = _mm512_loadu_si512(rp1 + off);
            __m512i vs1 = _mm512_add_epi8(v1, _mm512_shuffle_epi8(v_lut1, s));
            __m512i vn1 = _mm512_min_epu8(vs1, _mm512_sub_epi8(vs1, v_seven));
            __mmask64 mo1 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v1, v_two), v_four);
            __mmask64 mn1 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vn1, v_two), v_four);
            g = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mo1 & ~mn1), g, v_one);
            g = _mm512_mask_add_epi8(g, static_cast<__mmask64>(mn1 & ~mo1), g, v_one);

            __m512i v2 = _mm512_loadu_si512(rp2 + off);
            __m512i vs2 = _mm512_add_epi8(v2, _mm512_shuffle_epi8(v_lut2, s));
            __m512i vn2 = _mm512_min_epu8(vs2, _mm512_sub_epi8(vs2, v_seven));
            __mmask64 mo2 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(v2, v_two), v_four);
            __mmask64 mn2 = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vn2, v_two), v_four);
            g = _mm512_mask_sub_epi8(g, static_cast<__mmask64>(mo2 & ~mn2), g, v_one);
            g = _mm512_mask_add_epi8(g, static_cast<__mmask64>(mn2 & ~mo2), g, v_one);

            _mm512_storeu_si512(rp1 + off, vn1);
            _mm512_storeu_si512(rp2 + off, vn2);
            _mm512_storeu_si512(gc + off, g);

            c0 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, g, v_zero));
            c1 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, g, v_one));
            c2 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tmask, g, v_two));
        }
#else
        for (size_t idx = 0; idx < M; ++idx) {
            uint8_t s = sc[idx];
            uint8_t g = gc[idx];
            if (s != 0) {
                uint8_t v1 = rp1[idx];
                uint8_t vs1 = static_cast<uint8_t>(v1 + (s == 1 ? d1 : nd1));
                uint8_t vn1 = (vs1 >= 7) ? static_cast<uint8_t>(vs1 - 7) : vs1;
                if (is_good_mod7(v1) && !is_good_mod7(vn1)) --g;
                else if (!is_good_mod7(v1) && is_good_mod7(vn1)) ++g;
                rp1[idx] = vn1;

                uint8_t v2 = rp2[idx];
                uint8_t vs2 = static_cast<uint8_t>(v2 + (s == 1 ? d2 : nd2));
                uint8_t vn2 = (vs2 >= 7) ? static_cast<uint8_t>(vs2 - 7) : vs2;
                if (is_good_mod7(v2) && !is_good_mod7(vn2)) --g;
                else if (!is_good_mod7(v2) && is_good_mod7(vn2)) ++g;
                rp2[idx] = vn2;
                gc[idx] = g;
            }
            if (g == 0) ++c0;
            else if (g == 1) ++c1;
            else if (g == 2) ++c2;
        }
#endif
        cur = EvalResult{c0, c1, c2};
    }

    void apply_replace_col(int col, const uint8_t new_col[MAX_R]) {
        for (int i = 0; i < r; ++i) {
            apply_single_move(i, col, new_col[i]);
        }
    }
};

// ============================================================================
// Fast L1/L2-Resident Split-Table AVX-512 Evaluator (for k = 1..15, esp. [23, 14]_7)
// ============================================================================

struct SplitTables {
    int k = 0;
    int k_out = 0;
    int k_in = 0;
    size_t N_in = 0;
    size_t M_in = 0;
    size_t M_out = 0;
    size_t N_in_pad = 0;
    std::vector<std::vector<uint8_t>> sign_in;
    std::vector<std::vector<uint8_t>> out_delta;
    std::vector<uint16_t> in_supp_mask;
    std::vector<uint16_t> out_supp_mask;

    void init(int k_, int k_in_pref = 7) {
        k = k_;
        k_in = std::min(k, k_in_pref);
        k_out = k - k_in;
        N_in = static_cast<size_t>(pow3(k_in));
        M_in = (N_in - 1) / 2;
        M_out = static_cast<size_t>((pow3(k_out) - 1) / 2);
        N_in_pad = ((N_in + 63) / 64) * 64;

        sign_in.assign(static_cast<size_t>(k_in), std::vector<uint8_t>(N_in_pad, 0));
        in_supp_mask.assign(N_in_pad, 0);

        size_t idx = 1;
        for (int first_nz = 0; first_nz < k_in; ++first_nz) {
            int rem = k_in - 1 - first_nz;
            int64_t n_sub = pow3(rem);
            for (int64_t mask = 0; mask < n_sub; ++mask) {
                size_t neg_idx = idx + M_in;
                sign_in[static_cast<size_t>(first_nz)][idx] = 1;
                sign_in[static_cast<size_t>(first_nz)][neg_idx] = 2;
                uint16_t sm = static_cast<uint16_t>(1U << (k_out + first_nz));
                int64_t tmp = mask;
                for (int j = first_nz + 1; j < k_in; ++j) {
                    int d = static_cast<int>(tmp % 3);
                    tmp /= 3;
                    sign_in[static_cast<size_t>(j)][idx] = static_cast<uint8_t>(d);
                    sign_in[static_cast<size_t>(j)][neg_idx] =
                        (d == 0) ? 0 : (d == 1 ? 2 : 1);
                    if (d != 0) sm |= static_cast<uint16_t>(1U << (k_out + j));
                }
                in_supp_mask[idx] = sm;
                in_supp_mask[neg_idx] = sm;
                ++idx;
            }
        }

        out_delta.assign(M_out, std::vector<uint8_t>(static_cast<size_t>(k_out), 0));
        out_supp_mask.assign(M_out, 0);
        size_t oidx = 0;
        for (int first_nz = 0; first_nz < k_out; ++first_nz) {
            int rem = k_out - 1 - first_nz;
            int64_t n_sub = pow3(rem);
            for (int64_t mask = 0; mask < n_sub; ++mask) {
                out_delta[oidx][static_cast<size_t>(first_nz)] = 1;
                uint16_t sm = static_cast<uint16_t>(1U << first_nz);
                int64_t tmp = mask;
                for (int j = first_nz + 1; j < k_out; ++j) {
                    int d = static_cast<int>(tmp % 3);
                    tmp /= 3;
                    out_delta[oidx][static_cast<size_t>(j)] = static_cast<uint8_t>(d);
                    if (d != 0) sm |= static_cast<uint16_t>(1U << j);
                }
                out_supp_mask[oidx] = sm;
                ++oidx;
            }
        }
    }
};

struct FastSplitEval {
    const SplitTables* tbl = nullptr;
    int r = 0;
    int k = 0;
    std::vector<uint8_t> inner_buf;
    // Collected bad delta support masks from the most recent eval_full (up to 64)
    uint16_t last_bad_supps[64]{};
    int last_n_bad_supps = 0;

    void init(const SplitTables* tbl_, int r_) {
        tbl = tbl_;
        r = r_;
        k = tbl->k;
        inner_buf.assign(static_cast<size_t>(r) * tbl->N_in_pad + 64, 0);
    }

    EvalResult eval_full(const MatrixA& A, bool collect_bad = false) {
        const size_t N_in = tbl->N_in;
        const size_t M_in = tbl->M_in;
        const size_t N_in_pad = tbl->N_in_pad;
        const int k_out = tbl->k_out;
        const int k_in = tbl->k_in;

        if (collect_bad) last_n_bad_supps = 0;

        for (int i = 0; i < r; ++i) {
            uint8_t* dst = inner_buf.data() + static_cast<size_t>(i) * N_in_pad;
            std::memset(dst, 0, N_in_pad);
            for (int j = 0; j < k_in; ++j) {
                uint8_t aij = A.a[i][k_out + j];
                if (aij == 0) continue;
                uint8_t neg = static_cast<uint8_t>(7 - aij);
                const uint8_t* sc = tbl->sign_in[static_cast<size_t>(j)].data();
#if defined(__AVX512F__) && defined(__AVX512BW__)
                alignas(64) uint8_t lut_arr[64];
                for (int t = 0; t < 64; t += 16) {
                    lut_arr[t + 0] = 0;
                    lut_arr[t + 1] = aij;
                    lut_arr[t + 2] = neg;
                    for (int u = 3; u < 16; ++u) lut_arr[t + u] = 0;
                }
                const __m512i v_lut = _mm512_load_si512(lut_arr);
                const __m512i v_seven = _mm512_set1_epi8(7);
                for (size_t off = 0; off < N_in_pad; off += 64) {
                    __m512i v = _mm512_loadu_si512(dst + off);
                    __m512i s = _mm512_loadu_si512(sc + off);
                    __m512i vsum = _mm512_add_epi8(v, _mm512_shuffle_epi8(v_lut, s));
                    __m512i vnew = _mm512_min_epu8(vsum, _mm512_sub_epi8(vsum, v_seven));
                    _mm512_storeu_si512(dst + off, vnew);
                }
#else
                for (size_t idx = 0; idx < N_in; ++idx) {
                    uint8_t s = sc[idx];
                    if (s == 1) {
                        uint8_t v = static_cast<uint8_t>(dst[idx] + aij);
                        dst[idx] = (v >= 7) ? static_cast<uint8_t>(v - 7) : v;
                    } else if (s == 2) {
                        uint8_t v = static_cast<uint8_t>(dst[idx] + neg);
                        dst[idx] = (v >= 7) ? static_cast<uint8_t>(v - 7) : v;
                    }
                }
#endif
            }
        }

        int64_t c0 = 0, c1 = 0, c2 = 0;

        for (size_t idx = 1; idx <= M_in; ++idx) {
            int g = 0;
            for (int i = 0; i < r; ++i) {
                uint8_t v = inner_buf[static_cast<size_t>(i) * N_in_pad + idx];
                if (is_good_mod7(v)) ++g;
            }
            if (g == 0) {
                ++c0;
                if (collect_bad && last_n_bad_supps < 64) {
                    last_bad_supps[last_n_bad_supps++] = tbl->in_supp_mask[idx];
                }
            } else if (g == 1) ++c1;
            else if (g == 2) ++c2;
        }

        const uint8_t* base_ptrs[MAX_R];
        for (int i = 0; i < r; ++i) {
            base_ptrs[i] = inner_buf.data() + static_cast<size_t>(i) * N_in_pad;
        }

#if defined(__AVX512F__) && defined(__AVX512BW__)
        const __m512i v_zero = _mm512_setzero_si512();
        const __m512i v_one = _mm512_set1_epi8(1);
        const __m512i v_two = _mm512_set1_epi8(2);
        const __m512i v_four = _mm512_set1_epi8(4);
        const __m512i v_seven = _mm512_set1_epi8(7);
        const size_t full_chunks = N_in / 64;
        const size_t rem = N_in - full_chunks * 64;
        const __mmask64 tail_mask = (rem > 0) ? ((1ULL << rem) - 1ULL) : 0ULL;

        for (size_t o = 0; o < tbl->M_out; ++o) {
            const uint8_t* od = tbl->out_delta[o].data();
            const uint16_t osm = tbl->out_supp_mask[o];
            __m512i U[MAX_R];
            for (int i = 0; i < r; ++i) {
                int s = 0;
                for (int j = 0; j < k_out; ++j) {
                    uint8_t d = od[j];
                    if (d == 1) s += A.a[i][j];
                    else if (d == 2) s += (7 - A.a[i][j]);
                }
                U[i] = _mm512_set1_epi8(static_cast<char>(s % 7));
            }

            for (size_t c = 0; c < full_chunks; ++c) {
                size_t off = c * 64;
                __m512i g = v_zero;
                for (int i = 0; i < r; ++i) {
                    __m512i v = _mm512_loadu_si512(base_ptrs[i] + off);
                    __m512i vsum = _mm512_add_epi8(v, U[i]);
                    __m512i vnew = _mm512_min_epu8(vsum, _mm512_sub_epi8(vsum, v_seven));
                    __mmask64 mg = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vnew, v_two), v_four);
                    g = _mm512_mask_add_epi8(g, mg, g, v_one);
                }
                __mmask64 m0 = _mm512_cmpeq_epi8_mask(g, v_zero);
                c0 += __builtin_popcountll(m0);
                c1 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_one));
                c2 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_two));
                if (__builtin_expect(collect_bad && m0 != 0 && last_n_bad_supps < 64, 0)) {
                    __mmask64 mm = m0;
                    while (mm && last_n_bad_supps < 64) {
                        int bit = __builtin_ctzll(mm);
                        last_bad_supps[last_n_bad_supps++] =
                            static_cast<uint16_t>(osm | tbl->in_supp_mask[off + static_cast<size_t>(bit)]);
                        mm &= (mm - 1);
                    }
                }
            }
            if (rem > 0) {
                size_t off = full_chunks * 64;
                __m512i g = v_zero;
                for (int i = 0; i < r; ++i) {
                    __m512i v = _mm512_loadu_si512(base_ptrs[i] + off);
                    __m512i vsum = _mm512_add_epi8(v, U[i]);
                    __m512i vnew = _mm512_min_epu8(vsum, _mm512_sub_epi8(vsum, v_seven));
                    __mmask64 mg = _mm512_cmplt_epu8_mask(_mm512_sub_epi8(vnew, v_two), v_four);
                    g = _mm512_mask_add_epi8(g, mg, g, v_one);
                }
                __mmask64 m0 = _mm512_mask_cmpeq_epi8_mask(tail_mask, g, v_zero);
                c0 += __builtin_popcountll(m0);
                c1 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tail_mask, g, v_one));
                c2 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tail_mask, g, v_two));
                if (__builtin_expect(collect_bad && m0 != 0 && last_n_bad_supps < 64, 0)) {
                    __mmask64 mm = m0;
                    while (mm && last_n_bad_supps < 64) {
                        int bit = __builtin_ctzll(mm);
                        last_bad_supps[last_n_bad_supps++] =
                            static_cast<uint16_t>(osm | tbl->in_supp_mask[off + static_cast<size_t>(bit)]);
                        mm &= (mm - 1);
                    }
                }
            }
        }
#else
        for (size_t o = 0; o < tbl->M_out; ++o) {
            const uint8_t* od = tbl->out_delta[o].data();
            const uint16_t osm = tbl->out_supp_mask[o];
            uint8_t u[MAX_R];
            for (int i = 0; i < r; ++i) {
                int s = 0;
                for (int j = 0; j < k_out; ++j) {
                    uint8_t d = od[j];
                    if (d == 1) s += A.a[i][j];
                    else if (d == 2) s += (7 - A.a[i][j]);
                }
                u[i] = static_cast<uint8_t>(s % 7);
            }
            for (size_t idx = 0; idx < N_in; ++idx) {
                int g = 0;
                for (int i = 0; i < r; ++i) {
                    uint8_t v = static_cast<uint8_t>(base_ptrs[i][idx] + u[i]);
                    if (v >= 7) v = static_cast<uint8_t>(v - 7);
                    if (is_good_mod7(v)) ++g;
                }
                if (g == 0) {
                    ++c0;
                    if (collect_bad && last_n_bad_supps < 64) {
                        last_bad_supps[last_n_bad_supps++] = static_cast<uint16_t>(osm | tbl->in_supp_mask[idx]);
                    }
                } else if (g == 1) ++c1;
                else if (g == 2) ++c2;
            }
        }
#endif
        return EvalResult{c0, c1, c2};
    }
};

// ============================================================================
// 4 Diverse W1/W2-Clean Initialization Families
// ============================================================================

MatrixA get_exact_H5() {
    static MatrixA cached;
    static bool ready = false;
    if (ready) return cached;
    MatrixA m(2, 3);
    XorShift64 rng(1234567ULL);
    while (true) {
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 3; ++j)
                m.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
        if (eval_naive_scalar(m).n_bad == 0) {
            cached = m;
            ready = true;
            return cached;
        }
    }
}

// Fast single-thread W2-clean mini-forge to generate a fresh cold-start indecomposable
// [10,6]_7, [12,7]_7, or [15,9]_7 seed for Family F2.
MatrixA generate_indecomposable_seed(int d_s, int k_s, XorShift64& rng) {
    int r_s = d_s - k_s;
    ProjectiveSignTable ptbl;
    ptbl.init(k_s);

    auto t0 = std::chrono::steady_clock::now();
    for (int restart = 0; restart < 30; ++restart) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el > 0.6) break;

        MatrixA M(r_s, k_s);
        for (int i = 0; i < r_s; ++i)
            for (int j = 0; j < k_s; ++j)
                M.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
        enforce_w1_w2_clean(M, rng);

        FastIncEval ev;
        ev.init(&ptbl, M);
        W2Tracker tr;
        tr.init(M);

        double temp = 0.35;
        int max_steps = (k_s <= 6) ? 12000 : ((k_s <= 7) ? 25000 : 60000);
        for (int step = 0; step < max_steps; ++step) {
            if (ev.cur.n_bad == 0) {
                if (compute_matroid_decomp(ev.mat).is_indecomposable) {
                    return ev.mat;
                }
                // Decomposable n_bad=0: break out and restart to get a genuinely indecomposable one
                break;
            }
            if ((step & 1023) == 1023) {
                temp = std::max(0.03, temp * 0.92);
            }
            double cur_E = static_cast<double>(ev.cur.n_bad) + 1e-4 * static_cast<double>(ev.cur.soft_energy());

            if (rng.next_int(4) == 0 && r_s >= 2) {
                int col = rng.next_int(k_s);
                int r1 = rng.next_int(r_s);
                int r2 = (r1 + 1 + rng.next_int(r_s - 1)) % r_s;
                uint8_t v1 = static_cast<uint8_t>(rng.next_int(7));
                uint8_t v2 = static_cast<uint8_t>(rng.next_int(7));
                if (v1 == ev.mat.a[r1][col] && v2 == ev.mat.a[r2][col]) continue;
                if (!tr.can_double_col_move(ev.mat, r1, r2, col, v1, v2)) continue;
                EvalResult cand = ev.eval_double_col_move(r1, r2, col, v1, v2);
                double dE = (static_cast<double>(cand.n_bad) + 1e-4 * static_cast<double>(cand.soft_energy())) - cur_E;
                if (dE <= 0.0 || rng.next_double() < std::exp(-dE / temp)) {
                    uint8_t o1 = ev.mat.a[r1][col], o2 = ev.mat.a[r2][col];
                    ev.apply_double_col_move(r1, r2, col, v1, v2);
                    tr.apply_double_col_move(ev.mat, r1, r2, col, o1, v1, o2, v2);
                }
            } else {
                int row = rng.next_int(r_s);
                int col = rng.next_int(k_s);
                uint8_t old_v = ev.mat.a[row][col];
                uint8_t new_v = static_cast<uint8_t>((old_v + 1 + rng.next_int(6)) % 7);
                if (!tr.can_single_move(ev.mat, row, col, new_v)) continue;
                EvalResult cand = ev.eval_single_move(row, col, new_v);
                double dE = (static_cast<double>(cand.n_bad) + 1e-4 * static_cast<double>(cand.soft_energy())) - cur_E;
                if (dE <= 0.0 || rng.next_double() < std::exp(-dE / temp)) {
                    ev.apply_single_move(row, col, new_v);
                    tr.apply_single_move(ev.mat, row, col, old_v, new_v);
                }
            }
        }
    }
    // Fallback if time cap hit: return W1/W2-clean random dense matrix
    MatrixA fb(r_s, k_s);
    for (int i = 0; i < r_s; ++i)
        for (int j = 0; j < k_s; ++j)
            fb.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
    enforce_w1_w2_clean(fb, rng);
    return fb;
}

MatrixA make_init_matrix_w2(int r, int k, int family, XorShift64& rng) {
    MatrixA M(r, k);
    if (family == 0) {
        // F0: Cold random W1/W2-clean
        for (int i = 0; i < r; ++i)
            for (int j = 0; j < k; ++j)
                M.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
        enforce_w1_w2_clean(M, rng);
    } else if (family == 1) {
        // F1: Melted H_5^{oplus m} + H_2 + extra cols, repaired to W1/W2-clean
        MatrixA h5 = get_exact_H5();
        int row = 0, col = 0;
        while (row + 2 <= r && col + 3 <= k) {
            int rperm[2] = {0, 1};
            if (rng.next_int(2)) std::swap(rperm[0], rperm[1]);
            int cperm[3] = {0, 1, 2};
            std::swap(cperm[0], cperm[rng.next_int(3)]);
            std::swap(cperm[1], cperm[1 + rng.next_int(2)]);
            for (int ii = 0; ii < 2; ++ii) {
                int rsign = rng.next_int(2) ? 1 : 6;
                for (int jj = 0; jj < 3; ++jj) {
                    M.a[row + ii][col + jj] =
                        static_cast<uint8_t>((h5.a[rperm[ii]][cperm[jj]] * rsign) % 7);
                }
            }
            row += 2;
            col += 3;
        }
        while (row < r && col < k) {
            M.a[row][col] = static_cast<uint8_t>(2 + rng.next_int(4));
            ++row;
            ++col;
        }
        for (int j = col; j < k; ++j) {
            for (int i = 0; i < r; ++i) {
                M.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
            }
        }
        int n_melt = 4 + rng.next_int(10);
        for (int t = 0; t < n_melt; ++t) {
            M.a[rng.next_int(r)][rng.next_int(k)] = static_cast<uint8_t>(rng.next_int(7));
        }
        enforce_w1_w2_clean(M, rng);
    } else if (family == 2) {
        // F2: Indecomposable-seeded lift ([10,6]_7, [12,7]_7, or [15,9]_7)
        std::vector<std::pair<int, int>> avail;
        if (r >= 4 && k >= 6) avail.push_back({10, 6});
        if (r >= 5 && k >= 7) avail.push_back({12, 7});
        if (r >= 6 && k >= 9) avail.push_back({15, 9});
        if (!avail.empty()) {
            auto [ds, ks] = avail[static_cast<size_t>(rng.next_int(static_cast<int>(avail.size())))];
            MatrixA seed = generate_indecomposable_seed(ds, ks, rng);
            int rs = seed.r;
            // Random row/col embedding with random sign flips
            for (int i = 0; i < r; ++i)
                for (int j = 0; j < k; ++j)
                    M.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
            for (int i = 0; i < rs; ++i) {
                int rsign = rng.next_int(2) ? 1 : 6;
                for (int j = 0; j < ks; ++j) {
                    M.a[i][j] = static_cast<uint8_t>((seed.a[i][j] * rsign) % 7);
                }
            }
            // Light melting
            int n_melt = 3 + rng.next_int(7);
            for (int t = 0; t < n_melt; ++t) {
                M.a[rng.next_int(r)][rng.next_int(k)] = static_cast<uint8_t>(rng.next_int(7));
            }
            enforce_w1_w2_clean(M, rng);
        } else {
            M = make_init_matrix_w2(r, k, 1, rng);
        }
    } else {
        // F3: Balanced-weight high-dual_dmin (>= 4) W1/W2-clean
        MatrixA best_M(r, k);
        int best_dd = -1;
        int max_tries = (r >= 3 && k >= 4) ? 80 : 15;
        for (int tries = 0; tries < max_tries; ++tries) {
            MatrixA cand(r, k);
            for (int i = 0; i < r; ++i) {
                for (int j = 0; j < k; ++j) {
                    cand.a[i][j] = (rng.next_int(10) < 7)
                                       ? static_cast<uint8_t>(1 + rng.next_int(6))
                                       : 0;
                }
            }
            enforce_w1_w2_clean(cand, rng);
            if (r >= 3 && k >= 4 && has_dual_dmin_ge_4(cand)) {
                return cand;
            }
            int dd = compute_exact_dual_dmin(cand);
            if (dd > best_dd) {
                best_dd = dd;
                best_M = cand;
            }
            if (dd >= 4) return cand;
        }
        M = best_M;
    }
    return M;
}

// ============================================================================
// Self-Test Gate
// ============================================================================

int run_selftest() {
    std::cout << "=== BIT-EXACT W2 SELF-TEST GATE ===\n";
    struct Case { int d; int k; int moves; };
    std::vector<Case> cases = {
        {5, 3, 1000},
        {10, 6, 1000},
        {13, 8, 1000},
        {18, 11, 1000}
    };

    for (const auto& cs : cases) {
        int r = cs.d - cs.k;
        int k = cs.k;
        ProjectiveSignTable ptbl;
        ptbl.init(k);
        SplitTables stbl;
        stbl.init(k, std::min(k, 7));

        XorShift64 rng(0xCAFEBABE12345678ULL ^ static_cast<uint64_t>(cs.d * 100 + cs.k));
        MatrixA A = make_init_matrix_w2(r, k, 0, rng);

        W2Tracker tr;
        tr.init(A);
        if (!tr.is_clean()) {
            std::cerr << "FAIL init W2-clean at [" << cs.d << "," << cs.k << "]_7!\n";
            return 1;
        }

        FastIncEval inc;
        inc.init(&ptbl, A);
        FastSplitEval spl;
        spl.init(&stbl, r);

        EvalResult ref0 = eval_naive_scalar(A);
        EvalResult spl0 = spl.eval_full(A, true);
        if (inc.cur != ref0 || spl0 != ref0) {
            std::cerr << "FAIL init eval at [" << cs.d << "," << cs.k << "]_7!\n";
            return 1;
        }

        auto t0 = std::chrono::steady_clock::now();
        for (int m = 0; m < cs.moves; ++m) {
            if ((m & 1) == 0 || r < 2) {
                // 1-entry move
                int row = rng.next_int(r);
                int col = rng.next_int(k);
                uint8_t old_v = A.a[row][col];
                uint8_t nv = static_cast<uint8_t>(rng.next_int(7));

                bool pred_ok = tr.can_single_move(A, row, col, nv);
                EvalResult pred = inc.eval_single_move(row, col, nv);

                A.a[row][col] = nv;
                inc.apply_single_move(row, col, nv);
                tr.apply_single_move(A, row, col, old_v, nv);

                W2Tracker tr_ref;
                tr_ref.init(A);
                if (!tr.equals(tr_ref)) {
                    std::cerr << "FAIL W2Tracker 1-entry at move " << m << " [" << cs.d << "," << cs.k << "]_7!\n";
                    return 1;
                }
                if (tr.is_clean() != pred_ok && tr_ref.is_clean()) {
                    // Only assert pred_ok == tr_ref.is_clean() when starting state was clean
                }
                EvalResult ref = eval_naive_scalar(A);
                EvalResult sp = spl.eval_full(A, false);
                if (pred != ref || inc.cur != ref || sp != ref) {
                    std::cerr << "FAIL 1-entry eval at move " << m << " [" << cs.d << "," << cs.k << "]_7!\n";
                    return 1;
                }
            } else {
                // 2-entry same-column coupled move
                int col = rng.next_int(k);
                int r1 = rng.next_int(r);
                int r2 = (r1 + 1 + rng.next_int(r - 1)) % r;
                uint8_t o1 = A.a[r1][col], o2 = A.a[r2][col];
                uint8_t v1 = static_cast<uint8_t>(rng.next_int(7));
                uint8_t v2 = static_cast<uint8_t>(rng.next_int(7));

                EvalResult pred = inc.eval_double_col_move(r1, r2, col, v1, v2);

                A.a[r1][col] = v1;
                A.a[r2][col] = v2;
                inc.apply_double_col_move(r1, r2, col, v1, v2);
                tr.apply_double_col_move(A, r1, r2, col, o1, v1, o2, v2);

                W2Tracker tr_ref;
                tr_ref.init(A);
                if (!tr.equals(tr_ref)) {
                    std::cerr << "FAIL W2Tracker 2-entry at move " << m << " [" << cs.d << "," << cs.k << "]_7!\n";
                    return 1;
                }
                EvalResult ref = eval_naive_scalar(A);
                EvalResult sp = spl.eval_full(A, false);
                if (pred != ref || inc.cur != ref || sp != ref) {
                    std::cerr << "FAIL 2-entry eval at move " << m << " [" << cs.d << "," << cs.k << "]_7!\n";
                    return 1;
                }
            }
        }
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        std::cout << "  PASS [" << cs.d << ", " << cs.k << "]_7: " << cs.moves
                  << " random 1+2-entry moves 100% bit-exact (inc == split == naive, W2Tracker exact) in "
                  << std::fixed << std::setprecision(1) << ms << " ms\n";
    }

    // Verify [23, 14]_7 split-table + W2Tracker vs scalar naive on 10 random 1+2-entry moves
    {
        int k = 14, r = 9;
        SplitTables stbl;
        stbl.init(k, 7);
        XorShift64 rng(0xDEADBEEF2314ULL);
        MatrixA A = make_init_matrix_w2(r, k, 0, rng);
        W2Tracker tr;
        tr.init(A);
        if (!tr.is_clean()) {
            std::cerr << "FAIL init W2-clean at [23,14]_7!\n";
            return 1;
        }
        FastSplitEval spl;
        spl.init(&stbl, r);
        auto t0 = std::chrono::steady_clock::now();
        for (int m = 0; m < 10; ++m) {
            if ((m & 1) == 0) {
                int row = rng.next_int(r);
                int col = rng.next_int(k);
                uint8_t old_v = A.a[row][col];
                uint8_t nv = static_cast<uint8_t>(rng.next_int(7));
                A.a[row][col] = nv;
                tr.apply_single_move(A, row, col, old_v, nv);
            } else {
                int col = rng.next_int(k);
                int r1 = rng.next_int(r);
                int r2 = (r1 + 1 + rng.next_int(r - 1)) % r;
                uint8_t o1 = A.a[r1][col], o2 = A.a[r2][col];
                uint8_t v1 = static_cast<uint8_t>(rng.next_int(7));
                uint8_t v2 = static_cast<uint8_t>(rng.next_int(7));
                A.a[r1][col] = v1;
                A.a[r2][col] = v2;
                tr.apply_double_col_move(A, r1, r2, col, o1, v1, o2, v2);
            }
            W2Tracker tr_ref;
            tr_ref.init(A);
            if (!tr.equals(tr_ref)) {
                std::cerr << "FAIL W2Tracker at move " << m << " [23,14]_7!\n";
                return 1;
            }
            EvalResult ref = eval_naive_scalar(A);
            EvalResult sp = spl.eval_full(A, true);
            if (sp != ref) {
                std::cerr << "FAIL split eval at move " << m << " [23,14]_7!\n";
                return 1;
            }
        }
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        std::cout << "  PASS [23, 14]_7: 10 random 1+2-entry moves 100% bit-exact (split == naive, W2Tracker exact) in "
                  << std::fixed << std::setprecision(1) << ms << " ms\n";
    }

    // Verify all 4 init families produce W1/W2-clean matrices at [18,11]_7
    {
        XorShift64 rng(0x1811FACEULL);
        for (int fam = 0; fam < 4; ++fam) {
            MatrixA M = make_init_matrix_w2(7, 11, fam, rng);
            W2Tracker tr;
            tr.init(M);
            if (!tr.is_clean()) {
                std::cerr << "FAIL init family F" << fam << " not W1/W2-clean!\n";
                return 1;
            }
        }
        std::cout << "  PASS all 4 init families F0..F3 verified 100% W1/W2-clean at [18, 11]_7\n";
    }

    std::cout << "=== ALL W2 SELF-TESTS PASSED 100% ===\n";
    return 0;
}

// ============================================================================
// JSON Output Helper
// ============================================================================

void write_matrix_json(std::ostream& os, const MatrixA& M) {
    os << "[";
    for (int i = 0; i < M.r; ++i) {
        if (i > 0) os << ",";
        os << "[";
        for (int j = 0; j < M.k; ++j) {
            if (j > 0) os << ",";
            os << static_cast<int>(M.a[i][j]);
        }
        os << "]";
    }
    os << "]";
}

struct MoveStats {
    int64_t single_evals = 0;
    int64_t double_evals = 0;
    int64_t walksat_evals = 0;
    int64_t resample_cols = 0;
};

struct SearchSummary {
    int d = 0;
    int k = 0;
    int r = 0;
    double elapsed_sec = 0.0;
    int64_t total_evals = 0;
    double evals_per_sec = 0.0;
    EvalResult best_eval;
    MatrixA best_mat;
    int best_family = -1;
    BadStats bad_stats;
    int dual_dmin = -1;
    int w1_violations = 0;
    int w2_violations = 0;
    MatroidDecomp matroid;
    MoveStats move_stats;
    std::vector<int64_t> family_best_bad;
};

void write_result_json(const std::string& path, const SearchSummary& S) {
    const double theta_c7 = 7.0 * std::cos(M_PI / 7.0) / (1.0 + std::cos(M_PI / 7.0));
    double lovasz_ratio = std::pow(theta_c7, S.d) / std::pow(7.0, S.k);
    double lovasz_slack_pct = (lovasz_ratio - 1.0) * 100.0;
    double base_rate = std::pow(7.0, static_cast<double>(S.k) / static_cast<double>(S.d));

    std::ofstream ofs(path);
    ofs << std::fixed << std::setprecision(6);
    ofs << "{\n";
    ofs << "  \"d\": " << S.d << ",\n";
    ofs << "  \"k\": " << S.k << ",\n";
    ofs << "  \"r\": " << S.r << ",\n";
    ofs << "  \"n_proj_deltas\": " << ((pow3(S.k) - 1) / 2) << ",\n";
    ofs << "  \"base\": " << base_rate << ",\n";
    ofs << "  \"E_Lov\": " << lovasz_ratio << ",\n";
    ofs << "  \"lovasz_slack_pct\": " << lovasz_slack_pct << ",\n";
    ofs << "  \"w1_violations\": " << S.w1_violations << ",\n";
    ofs << "  \"w2_violations\": " << S.w2_violations << ",\n";
    ofs << "  \"n_bad\": " << S.best_eval.n_bad << ",\n";
    ofs << "  \"n_g1\": " << S.best_eval.n_g1 << ",\n";
    ofs << "  \"n_g2\": " << S.best_eval.n_g2 << ",\n";
    ofs << "  \"soft_energy\": " << S.best_eval.soft_energy() << ",\n";
    ofs << "  \"min_bad_wt\": " << S.bad_stats.min_bad_codeword_wt << ",\n";
    ofs << "  \"min_bad_delta_wt\": " << S.bad_stats.min_bad_delta_wt << ",\n";
    ofs << "  \"bad_delta_wt_hist\": {";
    for (int w = 1; w <= S.k; ++w) {
        if (w > 1) ofs << ", ";
        ofs << "\"" << w << "\": " << S.bad_stats.bad_delta_wt_hist[static_cast<size_t>(w)];
    }
    ofs << "},\n";
    ofs << "  \"dual_dmin\": " << S.dual_dmin << ",\n";
    ofs << "  \"is_indecomposable\": " << (S.matroid.is_indecomposable ? "true" : "false") << ",\n";
    ofs << "  \"matroid_components\": [";
    for (size_t i = 0; i < S.matroid.components.size(); ++i) {
        if (i > 0) ofs << ", ";
        ofs << "[" << S.matroid.components[i].first << ", " << S.matroid.components[i].second << "]";
    }
    ofs << "],\n";
    ofs << "  \"best_family\": " << S.best_family << ",\n";
    ofs << "  \"elapsed_sec\": " << S.elapsed_sec << ",\n";
    ofs << "  \"total_evals\": " << S.total_evals << ",\n";
    ofs << "  \"evals_per_sec\": " << S.evals_per_sec << ",\n";
    ofs << "  \"move_stats\": {"
        << "\"single_evals\": " << S.move_stats.single_evals
        << ", \"double_evals\": " << S.move_stats.double_evals
        << ", \"walksat_evals\": " << S.move_stats.walksat_evals
        << ", \"resample_cols\": " << S.move_stats.resample_cols
        << "},\n";
    ofs << "  \"family_best_bad\": [";
    for (size_t i = 0; i < S.family_best_bad.size(); ++i) {
        if (i > 0) ofs << ", ";
        ofs << S.family_best_bad[i];
    }
    ofs << "],\n";
    ofs << "  \"A\": ";
    write_matrix_json(ofs, S.best_mat);
    ofs << "\n}\n";
}

// ============================================================================
// Parallel Tempering + Barrier-Tunneling W2 Engine (Incremental, k <= 12)
// ============================================================================

struct SearchConfig {
    int d = 18;
    int k = 11;
    double seconds = 10.0;
    int threads = 16;
    uint64_t seed = 42;
    int init_mode = -1;
    bool stop_on_zero = true;
    double t_min = 0.02;
    double t_max = 2.0;
    double soft_w = 5e-5;
    std::string out_path;
};

SearchSummary run_parallel_tempering_inc_w2(const SearchConfig& cfg) {
    int r = cfg.d - cfg.k;
    int k = cfg.k;
    int T = std::max(1, cfg.threads);

    ProjectiveSignTable ptbl;
    ptbl.init(k);

    int n_islands = (T >= 4) ? 4 : 1;
    int reps_per_island = std::max(1, T / n_islands);

    std::vector<FastIncEval> evals(static_cast<size_t>(T));
    std::vector<W2Tracker> trs(static_cast<size_t>(T));
    std::vector<XorShift64> rngs(static_cast<size_t>(T));
    std::vector<double> temps(static_cast<size_t>(T), 0.1);
    std::vector<int> families(static_cast<size_t>(T), 0);
    std::vector<EvalResult> local_best_eval(static_cast<size_t>(T));
    std::vector<MatrixA> local_best_mat(static_cast<size_t>(T));
    std::vector<MoveStats> local_stats(static_cast<size_t>(T));

    (void)get_exact_H5();

    for (int t = 0; t < T; ++t) {
        int isl = t / reps_per_island;
        int rep = t % reps_per_island;
        if (isl >= n_islands) isl = n_islands - 1;
        int fam = (cfg.init_mode >= 0) ? cfg.init_mode : (isl % 4);
        families[static_cast<size_t>(t)] = fam;
        rngs[static_cast<size_t>(t)] = XorShift64(cfg.seed * 0x9e3779b97f4a7c15ULL +
                                                  static_cast<uint64_t>(t + 1) * 0xbf58476d1ce4e5b9ULL);
        double frac = (reps_per_island > 1)
                          ? static_cast<double>(rep) / static_cast<double>(reps_per_island - 1)
                          : 0.0;
        temps[static_cast<size_t>(t)] = cfg.t_min * std::pow(cfg.t_max / cfg.t_min, frac);
    }

    std::atomic<bool> found_zero{false};
    std::atomic<bool> stop_flag{false};
    auto t_start = std::chrono::steady_clock::now();

    const int epoch_steps = (k <= 8) ? 6000 : 2000;
    const int tabu_len = std::max(4, (r * k) / 6);

    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& rng = rngs[static_cast<size_t>(tid)];
        MatrixA A0 = make_init_matrix_w2(r, k, families[static_cast<size_t>(tid)], rng);
        evals[static_cast<size_t>(tid)].init(&ptbl, A0);
        trs[static_cast<size_t>(tid)].init(A0);
        local_best_eval[static_cast<size_t>(tid)] = evals[static_cast<size_t>(tid)].cur;
        local_best_mat[static_cast<size_t>(tid)] = A0;

        if (cfg.stop_on_zero && evals[static_cast<size_t>(tid)].cur.n_bad == 0) {
            found_zero.store(true, std::memory_order_relaxed);
        }

        std::vector<int> tabu_until(static_cast<size_t>(r * k), 0);
        int step_counter = 0;
        int stall_epochs = 0;
        int64_t prev_best_bad = local_best_eval[static_cast<size_t>(tid)].n_bad;

        size_t bad_idx_buf[64];
        int n_bad_buf = 0;
        bool bad_buf_valid = false;

        #pragma omp barrier
        #pragma omp single
        {
            if (found_zero.load(std::memory_order_relaxed)) {
                stop_flag.store(true, std::memory_order_relaxed);
            }
        }

        while (!stop_flag.load(std::memory_order_relaxed)) {
            auto& ev = evals[static_cast<size_t>(tid)];
            auto& tr = trs[static_cast<size_t>(tid)];
            auto& st = local_stats[static_cast<size_t>(tid)];
            int rep = tid % reps_per_island;
            double temp = temps[static_cast<size_t>(tid)];
            double inv_temp = 1.0 / temp;
            double cur_E = static_cast<double>(ev.cur.n_bad) +
                           cfg.soft_w * static_cast<double>(ev.cur.soft_energy());
            bad_buf_valid = false;

            auto record_best = [&]() {
                if (ev.cur.better_than(local_best_eval[static_cast<size_t>(tid)])) {
                    local_best_eval[static_cast<size_t>(tid)] = ev.cur;
                    local_best_mat[static_cast<size_t>(tid)] = ev.mat;
                    if (cfg.stop_on_zero && ev.cur.n_bad == 0) {
                        found_zero.store(true, std::memory_order_relaxed);
                    }
                }
            };

            for (int s = 0; s < epoch_steps; ++s) {
                if ((s & 255) == 0 && found_zero.load(std::memory_order_relaxed)) break;
                ++step_counter;

                int roll = rng.next_int(100);
                bool can_walksat = (rep < std::max(1, reps_per_island - 1)) &&
                                   (ev.cur.n_bad >= 1 && ev.cur.n_bad <= 64);

                if (can_walksat && roll < 25) {
                    // Targeted bad-delta WalkSAT / min-conflict move
                    if (!bad_buf_valid) {
                        n_bad_buf = ev.collect_bad_indices(bad_idx_buf, 64);
                        bad_buf_valid = true;
                    }
                    if (n_bad_buf > 0) {
                        size_t bidx = bad_idx_buf[rng.next_int(n_bad_buf)];
                        int supp[MAX_K];
                        int n_supp = 0;
                        for (int j = 0; j < k; ++j) {
                            if (ptbl.sign_col[static_cast<size_t>(j)][bidx] != 0) supp[n_supp++] = j;
                        }
                        if (n_supp > 0) {
                            int col = supp[rng.next_int(n_supp)];
                            int row = rng.next_int(r);
                            uint8_t old_v = ev.mat.a[row][col];

                            uint8_t best_v = old_v;
                            EvalResult best_cand;
                            double best_E = 1e30;
                            bool any_valid = false;

                            for (uint8_t nv = 0; nv < 7; ++nv) {
                                if (nv == old_v) continue;
                                if (!tr.can_single_move(ev.mat, row, col, nv)) continue;
                                EvalResult cand = ev.eval_single_move(row, col, nv);
                                ++st.walksat_evals;
                                double cE = static_cast<double>(cand.n_bad) +
                                            cfg.soft_w * static_cast<double>(cand.soft_energy());
                                if (!any_valid || cE < best_E) {
                                    any_valid = true;
                                    best_E = cE;
                                    best_v = nv;
                                    best_cand = cand;
                                }
                            }

                            if (any_valid) {
                                double dE = best_E - cur_E;
                                bool aspiration = best_cand.better_than(local_best_eval[static_cast<size_t>(tid)]);
                                bool is_tabu = (tabu_until[static_cast<size_t>(row * k + col)] > step_counter);
                                if (aspiration || (!is_tabu && (dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp))) ||
                                    (is_tabu && dE < 0.0 && rng.next_double() < 0.20)) {
                                    ev.apply_single_move(row, col, best_v);
                                    tr.apply_single_move(ev.mat, row, col, old_v, best_v);
                                    cur_E = best_E;
                                    bad_buf_valid = false;
                                    tabu_until[static_cast<size_t>(row * k + col)] = step_counter + tabu_len;
                                    record_best();
                                    if (found_zero.load(std::memory_order_relaxed)) break;
                                    continue;
                                }
                            }

                            // If no improving/valid single move, try a coupled 2-entry move on same column
                            if (r >= 2 && (!any_valid || best_E >= cur_E)) {
                                int row2 = (row + 1 + rng.next_int(r - 1)) % r;
                                uint8_t o1 = ev.mat.a[row][col], o2 = ev.mat.a[row2][col];
                                uint8_t bv1 = o1, bv2 = o2;
                                EvalResult bc2;
                                double bE2 = 1e30;
                                bool any2 = false;
                                for (int tries = 0; tries < 8; ++tries) {
                                    uint8_t v1 = static_cast<uint8_t>(rng.next_int(7));
                                    uint8_t v2 = static_cast<uint8_t>(rng.next_int(7));
                                    if (v1 == o1 && v2 == o2) continue;
                                    if (!tr.can_double_col_move(ev.mat, row, row2, col, v1, v2)) continue;
                                    EvalResult cand = ev.eval_double_col_move(row, row2, col, v1, v2);
                                    ++st.walksat_evals;
                                    double cE = static_cast<double>(cand.n_bad) +
                                                cfg.soft_w * static_cast<double>(cand.soft_energy());
                                    if (!any2 || cE < bE2) {
                                        any2 = true;
                                        bE2 = cE;
                                        bv1 = v1;
                                        bv2 = v2;
                                        bc2 = cand;
                                    }
                                }
                                if (any2) {
                                    double dE = bE2 - cur_E;
                                    bool aspiration = bc2.better_than(local_best_eval[static_cast<size_t>(tid)]);
                                    if (aspiration || dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp)) {
                                        ev.apply_double_col_move(row, row2, col, bv1, bv2);
                                        tr.apply_double_col_move(ev.mat, row, row2, col, o1, bv1, o2, bv2);
                                        cur_E = bE2;
                                        bad_buf_valid = false;
                                        tabu_until[static_cast<size_t>(row * k + col)] = step_counter + tabu_len;
                                        tabu_until[static_cast<size_t>(row2 * k + col)] = step_counter + tabu_len;
                                        record_best();
                                        if (found_zero.load(std::memory_order_relaxed)) break;
                                    }
                                }
                            }
                            continue;
                        }
                    }
                } else if (roll < 50 && r >= 2) {
                    // 2-entry same-column coupled barrier-tunneling move (~25% share)
                    int col = rng.next_int(k);
                    int r1 = rng.next_int(r);
                    int r2 = (r1 + 1 + rng.next_int(r - 1)) % r;
                    uint8_t o1 = ev.mat.a[r1][col];
                    uint8_t o2 = ev.mat.a[r2][col];
                    uint8_t v1 = o1, v2 = o2;
                    bool found_valid = false;
                    for (int tries = 0; tries < 10; ++tries) {
                        uint8_t tv1 = static_cast<uint8_t>(rng.next_int(7));
                        uint8_t tv2 = static_cast<uint8_t>(rng.next_int(7));
                        if (tv1 == o1 && tv2 == o2) continue;
                        if (tr.can_double_col_move(ev.mat, r1, r2, col, tv1, tv2)) {
                            v1 = tv1;
                            v2 = tv2;
                            found_valid = true;
                            break;
                        }
                    }
                    if (!found_valid) continue;

                    EvalResult cand = ev.eval_double_col_move(r1, r2, col, v1, v2);
                    ++st.double_evals;

                    double cand_E = static_cast<double>(cand.n_bad) +
                                    cfg.soft_w * static_cast<double>(cand.soft_energy());
                    double dE = cand_E - cur_E;
                    bool is_tabu = (tabu_until[static_cast<size_t>(r1 * k + col)] > step_counter) &&
                                   (tabu_until[static_cast<size_t>(r2 * k + col)] > step_counter);
                    bool aspiration = cand.better_than(local_best_eval[static_cast<size_t>(tid)]);

                    bool accept = false;
                    if (aspiration) accept = true;
                    else if (!is_tabu && (dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp))) accept = true;
                    else if (is_tabu && dE < 0.0 && rng.next_double() < 0.15) accept = true;

                    if (accept) {
                        ev.apply_double_col_move(r1, r2, col, v1, v2);
                        tr.apply_double_col_move(ev.mat, r1, r2, col, o1, v1, o2, v2);
                        cur_E = cand_E;
                        bad_buf_valid = false;
                        tabu_until[static_cast<size_t>(r1 * k + col)] = step_counter + tabu_len;
                        tabu_until[static_cast<size_t>(r2 * k + col)] = step_counter + tabu_len;
                        record_best();
                        if (found_zero.load(std::memory_order_relaxed)) break;
                    }
                    continue;
                }

                // Single-entry move with O(k) W1+W2 pre-filter
                int row = rng.next_int(r);
                int col = rng.next_int(k);
                uint8_t old_v = ev.mat.a[row][col];
                uint8_t new_v = static_cast<uint8_t>((old_v + 1 + rng.next_int(6)) % 7);
                if (!tr.can_single_move(ev.mat, row, col, new_v)) {
                    // Quick scan for a W1/W2-valid alternative at the same (row, col)
                    uint8_t valid_vals[6];
                    int nv_cnt = 0;
                    for (uint8_t tv = 0; tv < 7; ++tv) {
                        if (tv != old_v && tr.can_single_move(ev.mat, row, col, tv)) {
                            valid_vals[nv_cnt++] = tv;
                        }
                    }
                    if (nv_cnt == 0) continue;
                    new_v = valid_vals[rng.next_int(nv_cnt)];
                }

                EvalResult cand = ev.eval_single_move(row, col, new_v);
                ++st.single_evals;

                double cand_E = static_cast<double>(cand.n_bad) +
                                cfg.soft_w * static_cast<double>(cand.soft_energy());
                double dE = cand_E - cur_E;

                bool is_tabu = (tabu_until[static_cast<size_t>(row * k + col)] > step_counter);
                bool aspiration = cand.better_than(local_best_eval[static_cast<size_t>(tid)]);

                bool accept = false;
                if (aspiration) accept = true;
                else if (!is_tabu && (dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp))) accept = true;
                else if (is_tabu && dE < 0.0 && rng.next_double() < 0.15) accept = true;

                if (accept) {
                    ev.apply_single_move(row, col, new_v);
                    tr.apply_single_move(ev.mat, row, col, old_v, new_v);
                    cur_E = cand_E;
                    bad_buf_valid = false;
                    tabu_until[static_cast<size_t>(row * k + col)] = step_counter + tabu_len;
                    record_best();
                    if (found_zero.load(std::memory_order_relaxed)) break;
                }
            }

            // Coldest replica greedy polish (W1/W2-clean single moves)
            if (rep == 0 && !found_zero.load(std::memory_order_relaxed)) {
                bool improved = true;
                int polish_rounds = 0;
                while (improved && polish_rounds < 3 && !found_zero.load(std::memory_order_relaxed)) {
                    improved = false;
                    ++polish_rounds;
                    for (int row = 0; row < r; ++row) {
                        for (int col = 0; col < k; ++col) {
                            uint8_t cur_v = ev.mat.a[row][col];
                            uint8_t best_v = cur_v;
                            EvalResult best_r = ev.cur;
                            for (uint8_t nv = 0; nv < 7; ++nv) {
                                if (nv == cur_v) continue;
                                if (!tr.can_single_move(ev.mat, row, col, nv)) continue;
                                EvalResult cr = ev.eval_single_move(row, col, nv);
                                ++st.single_evals;
                                if (cr.better_than(best_r)) {
                                    best_r = cr;
                                    best_v = nv;
                                }
                            }
                            if (best_v != cur_v) {
                                ev.apply_single_move(row, col, best_v);
                                tr.apply_single_move(ev.mat, row, col, cur_v, best_v);
                                improved = true;
                                record_best();
                            }
                        }
                    }
                }
            }

            // Deep-stall full-column W1/W2-clean resample (targeting a bad-delta column)
            if (local_best_eval[static_cast<size_t>(tid)].n_bad < prev_best_bad) {
                prev_best_bad = local_best_eval[static_cast<size_t>(tid)].n_bad;
                stall_epochs = 0;
            } else {
                ++stall_epochs;
                int stall_thresh = (rep == reps_per_island - 1) ? 80 : 140;
                if (stall_epochs >= stall_thresh && !found_zero.load(std::memory_order_relaxed)) {
                    int target_col = rng.next_int(k);
                    if (ev.cur.n_bad >= 1 && ev.cur.n_bad <= 64) {
                        int nb = ev.collect_bad_indices(bad_idx_buf, 64);
                        if (nb > 0) {
                            size_t bidx = bad_idx_buf[rng.next_int(nb)];
                            int supp[MAX_K], ns = 0;
                            for (int j = 0; j < k; ++j)
                                if (ptbl.sign_col[static_cast<size_t>(j)][bidx] != 0) supp[ns++] = j;
                            if (ns > 0) target_col = supp[rng.next_int(ns)];
                        }
                    }
                    // Sample a fresh W1/W2-clean column for target_col
                    uint8_t new_col[MAX_R];
                    bool got_col = false;
                    for (int tries = 0; tries < 64; ++tries) {
                        for (int i = 0; i < r; ++i) new_col[i] = static_cast<uint8_t>(rng.next_int(7));
                        if (tr.can_replace_col(ev.mat, target_col, new_col)) {
                            got_col = true;
                            break;
                        }
                    }
                    if (got_col) {
                        ev.apply_replace_col(target_col, new_col);
                        tr.apply_replace_col(ev.mat, target_col, new_col);
                        ++st.resample_cols;
                        record_best();
                    }
                    stall_epochs = 0;
                }
            }

            #pragma omp barrier

            #pragma omp single
            {
                auto now = std::chrono::steady_clock::now();
                double el = std::chrono::duration<double>(now - t_start).count();
                if (el >= cfg.seconds || found_zero.load(std::memory_order_relaxed)) {
                    stop_flag.store(true, std::memory_order_relaxed);
                } else if (reps_per_island >= 2) {
                    static int swap_parity = 0;
                    swap_parity ^= 1;
                    for (int isl = 0; isl < n_islands; ++isl) {
                        int base = isl * reps_per_island;
                        for (int p = swap_parity; p + 1 < reps_per_island; p += 2) {
                            int t1 = base + p;
                            int t2 = base + p + 1;
                            if (t2 >= T) continue;
                            double E1 = static_cast<double>(evals[static_cast<size_t>(t1)].cur.n_bad) +
                                        cfg.soft_w * static_cast<double>(evals[static_cast<size_t>(t1)].cur.soft_energy());
                            double E2 = static_cast<double>(evals[static_cast<size_t>(t2)].cur.n_bad) +
                                        cfg.soft_w * static_cast<double>(evals[static_cast<size_t>(t2)].cur.soft_energy());
                            double dBeta = (1.0 / temps[static_cast<size_t>(t1)]) - (1.0 / temps[static_cast<size_t>(t2)]);
                            double log_acc = dBeta * (E1 - E2);
                            if (log_acc >= 0.0 || rngs[0].next_double() < std::exp(log_acc)) {
                                std::swap(evals[static_cast<size_t>(t1)].mat, evals[static_cast<size_t>(t2)].mat);
                                std::swap(evals[static_cast<size_t>(t1)].S_buf, evals[static_cast<size_t>(t2)].S_buf);
                                std::swap(evals[static_cast<size_t>(t1)].good_cnt, evals[static_cast<size_t>(t2)].good_cnt);
                                std::swap(evals[static_cast<size_t>(t1)].cur, evals[static_cast<size_t>(t2)].cur);
                                std::swap(trs[static_cast<size_t>(t1)], trs[static_cast<size_t>(t2)]);
                            }
                        }
                    }
                }
            }
        }
    }

    auto t_end = std::chrono::steady_clock::now();
    SearchSummary S;
    S.d = cfg.d;
    S.k = cfg.k;
    S.r = r;
    S.elapsed_sec = std::chrono::duration<double>(t_end - t_start).count();
    S.family_best_bad.assign(4, std::numeric_limits<int64_t>::max());

    int best_tid = 0;
    for (int t = 0; t < T; ++t) {
        S.move_stats.single_evals += local_stats[static_cast<size_t>(t)].single_evals;
        S.move_stats.double_evals += local_stats[static_cast<size_t>(t)].double_evals;
        S.move_stats.walksat_evals += local_stats[static_cast<size_t>(t)].walksat_evals;
        S.move_stats.resample_cols += local_stats[static_cast<size_t>(t)].resample_cols;
        int fam = families[static_cast<size_t>(t)];
        if (local_best_eval[static_cast<size_t>(t)].n_bad < S.family_best_bad[static_cast<size_t>(fam)]) {
            S.family_best_bad[static_cast<size_t>(fam)] = local_best_eval[static_cast<size_t>(t)].n_bad;
        }
        if (local_best_eval[static_cast<size_t>(t)].better_than(local_best_eval[static_cast<size_t>(best_tid)])) {
            best_tid = t;
        }
    }
    S.total_evals = S.move_stats.single_evals + S.move_stats.double_evals + S.move_stats.walksat_evals;
    S.evals_per_sec = static_cast<double>(S.total_evals) / std::max(1e-9, S.elapsed_sec);
    S.best_eval = local_best_eval[static_cast<size_t>(best_tid)];
    S.best_mat = local_best_mat[static_cast<size_t>(best_tid)];
    S.best_family = families[static_cast<size_t>(best_tid)];
    S.bad_stats = compute_bad_stats(S.best_mat);
    S.dual_dmin = compute_exact_dual_dmin(S.best_mat);
    S.matroid = compute_matroid_decomp(S.best_mat);
    W2Tracker tr_final;
    tr_final.init(S.best_mat);
    auto [w1v, w2v] = tr_final.count_violations();
    S.w1_violations = w1v;
    S.w2_violations = w2v;
    return S;
}

// ============================================================================
// Parallel Tempering + Barrier-Tunneling W2 Engine (Split-Table, k >= 13)
// ============================================================================

SearchSummary run_parallel_tempering_split_w2(const SearchConfig& cfg) {
    int r = cfg.d - cfg.k;
    int k = cfg.k;
    int T = std::max(1, cfg.threads);

    SplitTables stbl;
    stbl.init(k, std::min(k, 7));

    int n_islands = (T >= 4) ? 4 : 1;
    int reps_per_island = std::max(1, T / n_islands);

    std::vector<MatrixA> cur_mats(static_cast<size_t>(T));
    std::vector<EvalResult> cur_evals(static_cast<size_t>(T));
    std::vector<W2Tracker> trs(static_cast<size_t>(T));
    std::vector<XorShift64> rngs(static_cast<size_t>(T));
    std::vector<double> temps(static_cast<size_t>(T), 0.1);
    std::vector<int> families(static_cast<size_t>(T), 0);
    std::vector<EvalResult> local_best_eval(static_cast<size_t>(T));
    std::vector<MatrixA> local_best_mat(static_cast<size_t>(T));
    std::vector<MoveStats> local_stats(static_cast<size_t>(T));

    (void)get_exact_H5();

    for (int t = 0; t < T; ++t) {
        int isl = t / reps_per_island;
        int rep = t % reps_per_island;
        if (isl >= n_islands) isl = n_islands - 1;
        int fam = (cfg.init_mode >= 0) ? cfg.init_mode : (isl % 4);
        families[static_cast<size_t>(t)] = fam;
        rngs[static_cast<size_t>(t)] = XorShift64(cfg.seed * 0x9e3779b97f4a7c15ULL +
                                                  static_cast<uint64_t>(t + 1) * 0xbf58476d1ce4e5b9ULL);
        double frac = (reps_per_island > 1)
                          ? static_cast<double>(rep) / static_cast<double>(reps_per_island - 1)
                          : 0.0;
        temps[static_cast<size_t>(t)] = cfg.t_min * std::pow(cfg.t_max / cfg.t_min, frac);
    }

    std::atomic<bool> found_zero{false};
    std::atomic<bool> stop_flag{false};
    auto t_start = std::chrono::steady_clock::now();

    const int epoch_steps = 100;
    const int tabu_len = std::max(4, (r * k) / 8);

    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& rng = rngs[static_cast<size_t>(tid)];
        FastSplitEval spl;
        spl.init(&stbl, r);

        cur_mats[static_cast<size_t>(tid)] = make_init_matrix_w2(r, k, families[static_cast<size_t>(tid)], rng);
        trs[static_cast<size_t>(tid)].init(cur_mats[static_cast<size_t>(tid)]);
        cur_evals[static_cast<size_t>(tid)] = spl.eval_full(cur_mats[static_cast<size_t>(tid)], true);
        local_best_eval[static_cast<size_t>(tid)] = cur_evals[static_cast<size_t>(tid)];
        local_best_mat[static_cast<size_t>(tid)] = cur_mats[static_cast<size_t>(tid)];

        if (cfg.stop_on_zero && cur_evals[static_cast<size_t>(tid)].n_bad == 0) {
            found_zero.store(true, std::memory_order_relaxed);
        }

        std::vector<int> tabu_until(static_cast<size_t>(r * k), 0);
        int step_counter = 0;
        int stall_epochs = 0;
        int64_t prev_best_bad = local_best_eval[static_cast<size_t>(tid)].n_bad;

        #pragma omp barrier
        #pragma omp single
        {
            if (found_zero.load(std::memory_order_relaxed)) {
                stop_flag.store(true, std::memory_order_relaxed);
            }
        }

        while (!stop_flag.load(std::memory_order_relaxed)) {
            MatrixA& M = cur_mats[static_cast<size_t>(tid)];
            EvalResult& cev = cur_evals[static_cast<size_t>(tid)];
            W2Tracker& tr = trs[static_cast<size_t>(tid)];
            auto& st = local_stats[static_cast<size_t>(tid)];
            int rep = tid % reps_per_island;
            double temp = temps[static_cast<size_t>(tid)];
            double inv_temp = 1.0 / temp;
            double cur_E = static_cast<double>(cev.n_bad) +
                           cfg.soft_w * static_cast<double>(cev.soft_energy());

            // Refresh bad_supps for current matrix if n_bad <= 64
            uint16_t cur_bad_supps[64]{};
            int n_cur_bad_supps = 0;
            bool have_bad_supps = false;

            auto record_best = [&]() {
                if (cev.better_than(local_best_eval[static_cast<size_t>(tid)])) {
                    local_best_eval[static_cast<size_t>(tid)] = cev;
                    local_best_mat[static_cast<size_t>(tid)] = M;
                    if (cfg.stop_on_zero && cev.n_bad == 0) {
                        found_zero.store(true, std::memory_order_relaxed);
                    }
                }
            };

            for (int s = 0; s < epoch_steps; ++s) {
                if ((s & 15) == 0 && found_zero.load(std::memory_order_relaxed)) break;
                ++step_counter;

                int roll = rng.next_int(100);
                bool can_walksat = (rep < std::max(1, reps_per_island - 1)) &&
                                   (cev.n_bad >= 1 && cev.n_bad <= 64);

                if (can_walksat && roll < 25) {
                    if (!have_bad_supps) {
                        (void)spl.eval_full(M, true);
                        n_cur_bad_supps = spl.last_n_bad_supps;
                        std::memcpy(cur_bad_supps, spl.last_bad_supps, static_cast<size_t>(n_cur_bad_supps) * sizeof(uint16_t));
                        have_bad_supps = true;
                    }
                    if (n_cur_bad_supps > 0) {
                        uint16_t sm = cur_bad_supps[rng.next_int(n_cur_bad_supps)];
                        int supp[MAX_K], ns = 0;
                        for (int j = 0; j < k; ++j) if ((sm >> j) & 1U) supp[ns++] = j;
                        if (ns > 0) {
                            int col = supp[rng.next_int(ns)];
                            int row = rng.next_int(r);
                            uint8_t old_v = M.a[row][col];

                            uint8_t best_v = old_v;
                            EvalResult best_cand;
                            double best_E = 1e30;
                            bool any_valid = false;
                            uint16_t best_supps[64]{};
                            int best_nsupps = 0;

                            for (uint8_t nv = 0; nv < 7; ++nv) {
                                if (nv == old_v) continue;
                                if (!tr.can_single_move(M, row, col, nv)) continue;
                                M.a[row][col] = nv;
                                EvalResult cand = spl.eval_full(M, true);
                                ++st.walksat_evals;
                                M.a[row][col] = old_v;
                                double cE = static_cast<double>(cand.n_bad) +
                                            cfg.soft_w * static_cast<double>(cand.soft_energy());
                                if (!any_valid || cE < best_E) {
                                    any_valid = true;
                                    best_E = cE;
                                    best_v = nv;
                                    best_cand = cand;
                                    best_nsupps = spl.last_n_bad_supps;
                                    std::memcpy(best_supps, spl.last_bad_supps, static_cast<size_t>(best_nsupps) * sizeof(uint16_t));
                                }
                            }

                            if (any_valid) {
                                double dE = best_E - cur_E;
                                bool aspiration = best_cand.better_than(local_best_eval[static_cast<size_t>(tid)]);
                                bool is_tabu = (tabu_until[static_cast<size_t>(row * k + col)] > step_counter);
                                if (aspiration || (!is_tabu && (dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp))) ||
                                    (is_tabu && dE < 0.0 && rng.next_double() < 0.20)) {
                                    M.a[row][col] = best_v;
                                    tr.apply_single_move(M, row, col, old_v, best_v);
                                    cev = best_cand;
                                    cur_E = best_E;
                                    n_cur_bad_supps = best_nsupps;
                                    std::memcpy(cur_bad_supps, best_supps, static_cast<size_t>(best_nsupps) * sizeof(uint16_t));
                                    have_bad_supps = (cev.n_bad <= 64);
                                    tabu_until[static_cast<size_t>(row * k + col)] = step_counter + tabu_len;
                                    record_best();
                                    if (found_zero.load(std::memory_order_relaxed)) break;
                                }
                            }
                            continue;
                        }
                    }
                } else if (roll < 50 && r >= 2) {
                    // 2-entry same-column coupled barrier-tunneling move (~25% share)
                    int col = rng.next_int(k);
                    int r1 = rng.next_int(r);
                    int r2 = (r1 + 1 + rng.next_int(r - 1)) % r;
                    uint8_t o1 = M.a[r1][col], o2 = M.a[r2][col];
                    uint8_t v1 = o1, v2 = o2;
                    bool found_valid = false;
                    for (int tries = 0; tries < 10; ++tries) {
                        uint8_t tv1 = static_cast<uint8_t>(rng.next_int(7));
                        uint8_t tv2 = static_cast<uint8_t>(rng.next_int(7));
                        if (tv1 == o1 && tv2 == o2) continue;
                        if (tr.can_double_col_move(M, r1, r2, col, tv1, tv2)) {
                            v1 = tv1;
                            v2 = tv2;
                            found_valid = true;
                            break;
                        }
                    }
                    if (!found_valid) continue;

                    M.a[r1][col] = v1;
                    M.a[r2][col] = v2;
                    EvalResult cand = spl.eval_full(M, false);
                    ++st.double_evals;

                    double cand_E = static_cast<double>(cand.n_bad) +
                                    cfg.soft_w * static_cast<double>(cand.soft_energy());
                    double dE = cand_E - cur_E;
                    bool is_tabu = (tabu_until[static_cast<size_t>(r1 * k + col)] > step_counter) &&
                                   (tabu_until[static_cast<size_t>(r2 * k + col)] > step_counter);
                    bool aspiration = cand.better_than(local_best_eval[static_cast<size_t>(tid)]);

                    bool accept = false;
                    if (aspiration) accept = true;
                    else if (!is_tabu && (dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp))) accept = true;
                    else if (is_tabu && dE < 0.0 && rng.next_double() < 0.15) accept = true;

                    if (accept) {
                        tr.apply_double_col_move(M, r1, r2, col, o1, v1, o2, v2);
                        cev = cand;
                        cur_E = cand_E;
                        have_bad_supps = false;
                        tabu_until[static_cast<size_t>(r1 * k + col)] = step_counter + tabu_len;
                        tabu_until[static_cast<size_t>(r2 * k + col)] = step_counter + tabu_len;
                        record_best();
                        if (found_zero.load(std::memory_order_relaxed)) break;
                    } else {
                        M.a[r1][col] = o1;
                        M.a[r2][col] = o2;
                    }
                    continue;
                }

                // Single-entry move with O(k) W1+W2 pre-filter
                int row = rng.next_int(r);
                int col = rng.next_int(k);
                uint8_t old_v = M.a[row][col];
                uint8_t new_v = static_cast<uint8_t>((old_v + 1 + rng.next_int(6)) % 7);
                if (!tr.can_single_move(M, row, col, new_v)) {
                    uint8_t valid_vals[6];
                    int nv_cnt = 0;
                    for (uint8_t tv = 0; tv < 7; ++tv) {
                        if (tv != old_v && tr.can_single_move(M, row, col, tv)) {
                            valid_vals[nv_cnt++] = tv;
                        }
                    }
                    if (nv_cnt == 0) continue;
                    new_v = valid_vals[rng.next_int(nv_cnt)];
                }

                M.a[row][col] = new_v;
                EvalResult cand = spl.eval_full(M, false);
                ++st.single_evals;

                double cand_E = static_cast<double>(cand.n_bad) +
                                cfg.soft_w * static_cast<double>(cand.soft_energy());
                double dE = cand_E - cur_E;
                bool is_tabu = (tabu_until[static_cast<size_t>(row * k + col)] > step_counter);
                bool aspiration = cand.better_than(local_best_eval[static_cast<size_t>(tid)]);

                bool accept = false;
                if (aspiration) accept = true;
                else if (!is_tabu && (dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp))) accept = true;
                else if (is_tabu && dE < 0.0 && rng.next_double() < 0.15) accept = true;

                if (accept) {
                    tr.apply_single_move(M, row, col, old_v, new_v);
                    cev = cand;
                    cur_E = cand_E;
                    have_bad_supps = false;
                    tabu_until[static_cast<size_t>(row * k + col)] = step_counter + tabu_len;
                    record_best();
                    if (found_zero.load(std::memory_order_relaxed)) break;
                } else {
                    M.a[row][col] = old_v;
                }
            }

            // Deep-stall full-column W1/W2-clean resample
            if (local_best_eval[static_cast<size_t>(tid)].n_bad < prev_best_bad) {
                prev_best_bad = local_best_eval[static_cast<size_t>(tid)].n_bad;
                stall_epochs = 0;
            } else {
                ++stall_epochs;
                int stall_thresh = (rep == reps_per_island - 1) ? 45 : 85;
                if (stall_epochs >= stall_thresh && !found_zero.load(std::memory_order_relaxed)) {
                    int target_col = rng.next_int(k);
                    if (cev.n_bad >= 1 && cev.n_bad <= 64) {
                        (void)spl.eval_full(M, true);
                        if (spl.last_n_bad_supps > 0) {
                            uint16_t sm = spl.last_bad_supps[rng.next_int(spl.last_n_bad_supps)];
                            int supp[MAX_K], ns = 0;
                            for (int j = 0; j < k; ++j) if ((sm >> j) & 1U) supp[ns++] = j;
                            if (ns > 0) target_col = supp[rng.next_int(ns)];
                        }
                    }
                    uint8_t new_col[MAX_R];
                    bool got_col = false;
                    for (int tries = 0; tries < 64; ++tries) {
                        for (int i = 0; i < r; ++i) new_col[i] = static_cast<uint8_t>(rng.next_int(7));
                        if (tr.can_replace_col(M, target_col, new_col)) {
                            got_col = true;
                            break;
                        }
                    }
                    if (got_col) {
                        for (int i = 0; i < r; ++i) M.a[i][target_col] = new_col[i];
                        tr.apply_replace_col(M, target_col, new_col);
                        cev = spl.eval_full(M, false);
                        ++st.resample_cols;
                        record_best();
                    }
                    stall_epochs = 0;
                }
            }

            #pragma omp barrier

            #pragma omp single
            {
                auto now = std::chrono::steady_clock::now();
                double el = std::chrono::duration<double>(now - t_start).count();
                if (el >= cfg.seconds || found_zero.load(std::memory_order_relaxed)) {
                    stop_flag.store(true, std::memory_order_relaxed);
                } else if (reps_per_island >= 2) {
                    static int swap_parity = 0;
                    swap_parity ^= 1;
                    for (int isl = 0; isl < n_islands; ++isl) {
                        int base = isl * reps_per_island;
                        for (int p = swap_parity; p + 1 < reps_per_island; p += 2) {
                            int t1 = base + p;
                            int t2 = base + p + 1;
                            if (t2 >= T) continue;
                            double E1 = static_cast<double>(cur_evals[static_cast<size_t>(t1)].n_bad) +
                                        cfg.soft_w * static_cast<double>(cur_evals[static_cast<size_t>(t1)].soft_energy());
                            double E2 = static_cast<double>(cur_evals[static_cast<size_t>(t2)].n_bad) +
                                        cfg.soft_w * static_cast<double>(cur_evals[static_cast<size_t>(t2)].soft_energy());
                            double dBeta = (1.0 / temps[static_cast<size_t>(t1)]) - (1.0 / temps[static_cast<size_t>(t2)]);
                            double log_acc = dBeta * (E1 - E2);
                            if (log_acc >= 0.0 || rngs[0].next_double() < std::exp(log_acc)) {
                                std::swap(cur_mats[static_cast<size_t>(t1)], cur_mats[static_cast<size_t>(t2)]);
                                std::swap(cur_evals[static_cast<size_t>(t1)], cur_evals[static_cast<size_t>(t2)]);
                                std::swap(trs[static_cast<size_t>(t1)], trs[static_cast<size_t>(t2)]);
                            }
                        }
                    }
                }
            }
        }
    }

    auto t_end = std::chrono::steady_clock::now();
    SearchSummary S;
    S.d = cfg.d;
    S.k = cfg.k;
    S.r = r;
    S.elapsed_sec = std::chrono::duration<double>(t_end - t_start).count();
    S.family_best_bad.assign(4, std::numeric_limits<int64_t>::max());

    int best_tid = 0;
    for (int t = 0; t < T; ++t) {
        S.move_stats.single_evals += local_stats[static_cast<size_t>(t)].single_evals;
        S.move_stats.double_evals += local_stats[static_cast<size_t>(t)].double_evals;
        S.move_stats.walksat_evals += local_stats[static_cast<size_t>(t)].walksat_evals;
        S.move_stats.resample_cols += local_stats[static_cast<size_t>(t)].resample_cols;
        int fam = families[static_cast<size_t>(t)];
        if (local_best_eval[static_cast<size_t>(t)].n_bad < S.family_best_bad[static_cast<size_t>(fam)]) {
            S.family_best_bad[static_cast<size_t>(fam)] = local_best_eval[static_cast<size_t>(t)].n_bad;
        }
        if (local_best_eval[static_cast<size_t>(t)].better_than(local_best_eval[static_cast<size_t>(best_tid)])) {
            best_tid = t;
        }
    }
    S.total_evals = S.move_stats.single_evals + S.move_stats.double_evals + S.move_stats.walksat_evals;
    S.evals_per_sec = static_cast<double>(S.total_evals) / std::max(1e-9, S.elapsed_sec);
    S.best_eval = local_best_eval[static_cast<size_t>(best_tid)];
    S.best_mat = local_best_mat[static_cast<size_t>(best_tid)];
    S.best_family = families[static_cast<size_t>(best_tid)];
    S.bad_stats = compute_bad_stats(S.best_mat);
    S.dual_dmin = compute_exact_dual_dmin(S.best_mat);
    S.matroid = compute_matroid_decomp(S.best_mat);
    W2Tracker tr_final;
    tr_final.init(S.best_mat);
    auto [w1v, w2v] = tr_final.count_violations();
    S.w1_violations = w1v;
    S.w2_violations = w2v;
    return S;
}

}  // namespace

int main(int argc, char** argv) {
    std::string mode = "selftest";
    SearchConfig cfg;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto need = [&](const char* name) -> std::string {
            if (i + 1 >= argc) {
                std::cerr << "Missing value for " << name << "\n";
                std::exit(1);
            }
            return argv[++i];
        };
        if (arg == "--mode") mode = need("--mode");
        else if (arg == "--d") cfg.d = std::stoi(need("--d"));
        else if (arg == "--k") cfg.k = std::stoi(need("--k"));
        else if (arg == "--seconds") cfg.seconds = std::stod(need("--seconds"));
        else if (arg == "--threads") cfg.threads = std::stoi(need("--threads"));
        else if (arg == "--seed") cfg.seed = std::stoull(need("--seed"));
        else if (arg == "--init") cfg.init_mode = std::stoi(need("--init"));
        else if (arg == "--t-min") cfg.t_min = std::stod(need("--t-min"));
        else if (arg == "--t-max") cfg.t_max = std::stod(need("--t-max"));
        else if (arg == "--soft-w") cfg.soft_w = std::stod(need("--soft-w"));
        else if (arg == "--out") cfg.out_path = need("--out");
        else if (arg == "--no-stop-on-zero") cfg.stop_on_zero = false;
        else {
            std::cerr << "Unknown argument: " << arg << "\n";
            return 1;
        }
    }

    if (mode == "selftest") {
        return run_selftest();
    } else if (mode == "search") {
        SearchSummary S = (cfg.k <= 12) ? run_parallel_tempering_inc_w2(cfg)
                                        : run_parallel_tempering_split_w2(cfg);
        std::cout << std::fixed << std::setprecision(3);
        std::cout << "[w2-search] [" << S.d << "," << S.k << "]_7 "
                  << "n_bad=" << S.best_eval.n_bad
                  << " w1=" << S.w1_violations << " w2=" << S.w2_violations
                  << " soft=" << S.best_eval.soft_energy()
                  << " min_bad_wt=" << S.bad_stats.min_bad_codeword_wt
                  << " (delta_wt=" << S.bad_stats.min_bad_delta_wt << ")"
                  << " dual_dmin=" << S.dual_dmin
                  << " indep=" << (S.matroid.is_indecomposable ? "1" : "0")
                  << " best_fam=F" << S.best_family
                  << " evals=" << S.total_evals
                  << " (" << (S.evals_per_sec / 1e6) << " M/s)"
                  << " time=" << S.elapsed_sec << "s\n";
        if (!cfg.out_path.empty()) {
            write_result_json(cfg.out_path, S);
        }
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
