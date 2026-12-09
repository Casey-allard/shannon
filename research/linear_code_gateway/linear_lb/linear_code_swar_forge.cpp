// linear_code_swar_forge.cpp
// High-performance 16-thread C++17 + OpenMP + AVX-512/AVX2/SSE2 SIMD/SWAR
// Distinct-Subset-Sum Forge for edge-free linear codes [d, k]_7 in C_7^{\boxtimes d}.
//
// Compile:
//   g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror linear_code_swar_forge.cpp -o <scratch>/linear_code_swar_forge

#include <immintrin.h>
#include <omp.h>

#include <algorithm>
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
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

// ============================================================================
// Constants & Helpers
// ============================================================================

constexpr int MAX_R = 16;
constexpr int MAX_K = 16;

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

inline uint8_t mod7_u8(int x) {
    int m = x % 7;
    if (m < 0) m += 7;
    return static_cast<uint8_t>(m);
}

inline bool is_good_mod7(uint8_t v) {
    return (v >= 2 && v <= 5);
}

// ============================================================================
// Scalar Naive Reference Evaluator (for bit-exact verification & diagnostics)
// ============================================================================

struct MatrixA {
    int r = 0;
    int k = 0;
    uint8_t a[MAX_R][MAX_K]{};

    MatrixA() = default;
    MatrixA(int r_, int k_) : r(r_), k(k_) {
        std::memset(a, 0, sizeof(a));
    }
};

inline int col_good_count(const MatrixA& M, int col) {
    int cnt = 0;
    for (int i = 0; i < M.r; ++i) {
        if (is_good_mod7(M.a[i][col])) ++cnt;
    }
    return cnt;
}

inline void enforce_all_cols_have_good(MatrixA& M, XorShift64& rng) {
    for (int j = 0; j < M.k; ++j) {
        if (col_good_count(M, j) == 0) {
            int i = rng.next_int(M.r);
            M.a[i][j] = static_cast<uint8_t>(2 + rng.next_int(4));
        }
    }
}

EvalResult eval_naive_scalar(const MatrixA& M) {
    // Enumerate all (3^k - 1)/2 projective ternary vectors delta in {-1,0,+1}^k \ {0} / {+-1}
    // Representative: first nonzero entry is +1.
    // Iterative base-3 enumeration: for first_nz in 0..k-1:
    //   delta[0..first_nz-1] = 0, delta[first_nz] = +1,
    //   delta[first_nz+1..k-1] in {0, +1, -1} (3^(k-1-first_nz) combinations).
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
};

BadStats compute_bad_stats(const MatrixA& M) {
    BadStats st;
    int r = M.r;
    int k = M.k;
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

    // Recursive DFS over nonzero c in F_7^r, maintaining v = c^T A mod 7 and wt(c).
    uint8_t cur_v[MAX_K];
    std::memset(cur_v, 0, sizeof(cur_v));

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
        // c[row] = 0
        self(self, row + 1, c_wt, any_nz);
        // c[row] = 1..6
        if (c_wt + 1 >= best_wt) return;
        uint8_t saved[MAX_K];
        std::memcpy(saved, cur_v, static_cast<size_t>(k));
        for (int coeff = 1; coeff <= 6; ++coeff) {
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

// ============================================================================
// Fast Incremental SIMD/SWAR Evaluator (for k <= 12, especially [18, 11]_7)
// ============================================================================

struct ProjectiveSignTable {
    int k = 0;
    size_t M = 0;
    size_t M_pad = 0;
    // sign_col[j][idx] in {0, 1, 2}: 0 => 0, 1 => +1, 2 => -1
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
    // Aligned SoA buffers: S_row[r][M_pad], good_cnt[M_pad]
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
};

// ============================================================================
// Fast L1/L2-Resident Split-Table SIMD/SWAR Evaluator (for k = 1..15, esp. [23, 14]_7)
// Splits k = k_out + k_in with k_in = min(k, 7) => inner table <= 20 KB (100% L1d!).
// ============================================================================

struct SplitTables {
    int k = 0;
    int k_out = 0;
    int k_in = 0;
    size_t N_in = 0;       // 3^k_in
    size_t M_in = 0;       // (3^k_in - 1)/2
    size_t M_out = 0;      // (3^k_out - 1)/2
    size_t N_in_pad = 0;
    // Inner ternary vectors ordered as:
    //   idx 0           : all zeros
    //   idx 1 .. M_in   : projective inner vectors (first nonzero = +1)
    //   idx M_in+1 .. N_in-1 : negations of 1..M_in
    // Stored as sign_in[j][idx] in {0, 1, 2} for j in 0..k_in-1
    std::vector<std::vector<uint8_t>> sign_in;
    // Outer projective ternary vectors: out_delta[u][j] in {0, 1, 2} for u in 0..M_out-1, j in 0..k_out-1
    std::vector<std::vector<uint8_t>> out_delta;

    void init(int k_, int k_in_pref = 7) {
        k = k_;
        k_in = std::min(k, k_in_pref);
        k_out = k - k_in;
        N_in = static_cast<size_t>(pow3(k_in));
        M_in = (N_in - 1) / 2;
        M_out = static_cast<size_t>((pow3(k_out) - 1) / 2);
        N_in_pad = ((N_in + 63) / 64) * 64;

        sign_in.assign(static_cast<size_t>(k_in), std::vector<uint8_t>(N_in_pad, 0));
        // idx 0 is all zeros (already 0)
        size_t idx = 1;
        for (int first_nz = 0; first_nz < k_in; ++first_nz) {
            int rem = k_in - 1 - first_nz;
            int64_t n_sub = pow3(rem);
            for (int64_t mask = 0; mask < n_sub; ++mask) {
                size_t neg_idx = idx + M_in;
                sign_in[static_cast<size_t>(first_nz)][idx] = 1;
                sign_in[static_cast<size_t>(first_nz)][neg_idx] = 2;
                int64_t tmp = mask;
                for (int j = first_nz + 1; j < k_in; ++j) {
                    int d = static_cast<int>(tmp % 3);
                    tmp /= 3;
                    sign_in[static_cast<size_t>(j)][idx] = static_cast<uint8_t>(d);
                    sign_in[static_cast<size_t>(j)][neg_idx] =
                        (d == 0) ? 0 : (d == 1 ? 2 : 1);
                }
                ++idx;
            }
        }

        out_delta.assign(M_out, std::vector<uint8_t>(static_cast<size_t>(k_out), 0));
        size_t oidx = 0;
        for (int first_nz = 0; first_nz < k_out; ++first_nz) {
            int rem = k_out - 1 - first_nz;
            int64_t n_sub = pow3(rem);
            for (int64_t mask = 0; mask < n_sub; ++mask) {
                out_delta[oidx][static_cast<size_t>(first_nz)] = 1;
                int64_t tmp = mask;
                for (int j = first_nz + 1; j < k_out; ++j) {
                    int d = static_cast<int>(tmp % 3);
                    tmp /= 3;
                    out_delta[oidx][static_cast<size_t>(j)] = static_cast<uint8_t>(d);
                }
                ++oidx;
            }
        }
    }
};

struct FastSplitEval {
    const SplitTables* tbl = nullptr;
    int r = 0;
    int k = 0;
    // Per-thread tiny L1/L2-resident buffer: inner_v[r][N_in_pad]
    std::vector<uint8_t> inner_buf;

    void init(const SplitTables* tbl_, int r_) {
        tbl = tbl_;
        r = r_;
        k = tbl->k;
        inner_buf.assign(static_cast<size_t>(r) * tbl->N_in_pad + 64, 0);
    }

    EvalResult eval_full(const MatrixA& A) {
        const size_t N_in = tbl->N_in;
        const size_t M_in = tbl->M_in;
        const size_t N_in_pad = tbl->N_in_pad;
        const int k_out = tbl->k_out;
        const int k_in = tbl->k_in;

        // 1. Build inner_v[r][0..N_in-1] for columns k_out..k-1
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

        // 2. Case 1: delta_out == 0 => inner idx in [1 .. M_in]
        for (size_t idx = 1; idx <= M_in; ++idx) {
            int g = 0;
            for (int i = 0; i < r; ++i) {
                uint8_t v = inner_buf[static_cast<size_t>(i) * N_in_pad + idx];
                if (is_good_mod7(v)) ++g;
            }
            if (g == 0) ++c0;
            else if (g == 1) ++c1;
            else if (g == 2) ++c2;
        }

        // 3. Case 2: each projective delta_out in 0..M_out-1, all inner idx in [0 .. N_in-1]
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
                c0 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_zero));
                c1 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_one));
                c2 += __builtin_popcountll(_mm512_cmpeq_epi8_mask(g, v_two));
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
                c0 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tail_mask, g, v_zero));
                c1 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tail_mask, g, v_one));
                c2 += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(tail_mask, g, v_two));
            }
        }
#else
        for (size_t o = 0; o < tbl->M_out; ++o) {
            const uint8_t* od = tbl->out_delta[o].data();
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
                if (g == 0) ++c0;
                else if (g == 1) ++c1;
                else if (g == 2) ++c2;
            }
        }
#endif
        return EvalResult{c0, c1, c2};
    }
};

// ============================================================================
// Initialization Families
// ============================================================================

// Known exact H_5 = [5, 3]_7 edge-free matrix A_5 (2x3)
// Verify: delta in {(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),...} all have good coord.
// Let's use A_5 = [[2, 2, 3], [2, 5, 4]] (or [[2, 3, 2], [3, 2, 5]]):
// Check [[2, 2, 3], [2, 5, 4]]:
//  (1,0,0) -> (2,2) good
//  (0,1,0) -> (2,5) good
//  (0,0,1) -> (3,4) good
//  (1,1,0) -> (4,0) good
//  (1,-1,0)-> (0,4) good
//  (1,0,1) -> (5,6) good
//  (1,0,-1)-> (6,5) good
//  (0,1,1) -> (5,2) good
//  (0,1,-1)-> (6,1) BAD! Wait: (2-3, 5-4) = (6, 1) -> BAD!
// Good thing we checked! Let's find/use an exact H_5 = [5,3]_7:
// Standard H_5: rows of P = [I_2 | A_5]:
// Try A_5 = [[2, 3, 3], [3, 2, 5]]:
//  (1,0,0)->(2,3)g, (0,1,0)->(3,2)g, (0,0,1)->(3,5)g,
//  (1,1,0)->(5,5)g, (1,-1,0)->(6,1) BAD!
// Let's use A_5 = [[2, 2, 3], [3, 5, 2]]:
//  (1,0,0)->(2,3)g, (0,1,0)->(2,5)g, (0,0,1)->(3,2)g,
//  (1,1,0)->(4,1)g, (1,-1,0)->(0,5)g,
//  (1,0,1)->(5,5)g, (1,0,-1)->(6,1) BAD!
// Let's use A_5 = [[2, 3, 2], [2, 5, 4]]:
//  (1,0,0)->(2,2)g, (0,1,0)->(3,5)g, (0,0,1)->(2,4)g,
//  (1,1,0)->(5,0)g, (1,-1,0)->(6,4)g,
//  (1,0,1)->(4,6)g, (1,0,-1)->(0,5)g,
//  (0,1,1)->(5,2)g, (0,1,-1)->(1,1) BAD!
// Let's write a 5-line helper to construct a verified exact H_5 = [5,3]_7!
MatrixA get_exact_H5() {
    static MatrixA cached;
    static bool ready = false;
    if (ready) return cached;
    MatrixA m(2, 3);
    // Known H_5: [[2, 2, 3], [0, 3, 2]]? Check: (1,0,0)->(2,0)g, (0,1,0)->(2,3)g, (0,0,1)->(3,2)g,
    // (1,1,0)->(4,3)g, (1,-1,0)->(0,4)g, (1,0,1)->(5,2)g, (1,0,-1)->(6,5)g,
    // (0,1,1)->(5,5)g, (0,1,-1)->(6,1) BAD!
    // Quick deterministic search over 2x3 matrices (takes < 0.1 ms):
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

MatrixA make_init_matrix(int r, int k, int family, XorShift64& rng) {
    MatrixA M(r, k);
    if (family == 0) {
        // Family 0: Cold random
        for (int i = 0; i < r; ++i)
            for (int j = 0; j < k; ++j)
                M.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
    } else if (family == 1) {
        // Family 1: Melted H_5^{oplus m} oplus H_2 + extra cols
        MatrixA h5 = get_exact_H5();
        int row = 0, col = 0;
        while (row + 2 <= r && col + 3 <= k) {
            // Random sign/permutation of H_5 block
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
            M.a[row][col] = static_cast<uint8_t>(2 + rng.next_int(4));  // H_2 = [2,1]_7
            ++row;
            ++col;
        }
        // Fill remaining columns randomly
        for (int j = col; j < k; ++j) {
            for (int i = 0; i < r; ++i) {
                M.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
            }
        }
        // Light melting perturbations (5..15 random entries)
        int n_melt = 5 + rng.next_int(11);
        for (int t = 0; t < n_melt; ++t) {
            int i = rng.next_int(r);
            int j = rng.next_int(k);
            M.a[i][j] = static_cast<uint8_t>(rng.next_int(7));
        }
    } else if (family == 2) {
        // Family 2: Quasi-cyclic / Toeplitz / skew-circulant non-cyclic seed
        int sub = rng.next_int(3);
        if (sub == 0) {
            // Toeplitz
            std::vector<uint8_t> diag(static_cast<size_t>(r + k), 0);
            for (auto& x : diag) x = static_cast<uint8_t>(rng.next_int(7));
            for (int i = 0; i < r; ++i)
                for (int j = 0; j < k; ++j)
                    M.a[i][j] = diag[static_cast<size_t>(j - i + r)];
        } else if (sub == 1) {
            // Skew-circulant (wrap with sign flip)
            std::vector<uint8_t> base(static_cast<size_t>(k), 0);
            for (auto& x : base) x = static_cast<uint8_t>(rng.next_int(7));
            for (int i = 0; i < r; ++i) {
                for (int j = 0; j < k; ++j) {
                    int idx = j - i;
                    if (idx >= 0) M.a[i][j] = base[static_cast<size_t>(idx)];
                    else M.a[i][j] = static_cast<uint8_t>((7 - base[static_cast<size_t>(idx + k)]) % 7);
                }
            }
        } else {
            // Block-twisted H_5 blocks + sparse cross-couplings
            M = make_init_matrix(r, k, 1, rng);
            int n_twist = r + rng.next_int(r + 1);
            for (int t = 0; t < n_twist; ++t) {
                int i = rng.next_int(r);
                int j = rng.next_int(k);
                M.a[i][j] = static_cast<uint8_t>(1 + rng.next_int(6));
            }
        }
        // Small symmetry-breaking jitter
        int n_jit = 2 + rng.next_int(5);
        for (int t = 0; t < n_jit; ++t) {
            M.a[rng.next_int(r)][rng.next_int(k)] = static_cast<uint8_t>(rng.next_int(7));
        }
    } else {
        // Family 3: Balanced-weight d^perp >= 3 seed (all cols weight >= 2, pairwise non-proportional)
        auto col_prop = [&](int c1, int c2) {
            int ratio = -1;
            for (int i = 0; i < r; ++i) {
                uint8_t x = M.a[i][c1], y = M.a[i][c2];
                if (x == 0 && y == 0) continue;
                if (x == 0 || y == 0) return false;
                // find inv(x) * y mod 7
                int inv = 1;
                for (int t = 1; t < 7; ++t) if ((x * t) % 7 == 1) { inv = t; break; }
                int cur_r = (y * inv) % 7;
                if (ratio == -1) ratio = cur_r;
                else if (ratio != cur_r) return false;
            }
            return true;
        };
        for (int j = 0; j < k; ++j) {
            for (int tries = 0; tries < 200; ++tries) {
                int wt = 0;
                for (int i = 0; i < r; ++i) {
                    // Balanced density ~ 60-75% nonzero
                    uint8_t v = (rng.next_int(10) < 7) ? static_cast<uint8_t>(1 + rng.next_int(6)) : 0;
                    M.a[i][j] = v;
                    if (v != 0) ++wt;
                }
                if (wt < 2) continue;
                bool ok = true;
                for (int prev = 0; prev < j; ++prev) {
                    if (col_prop(prev, j)) { ok = false; break; }
                }
                if (ok) break;
            }
        }
    }
    enforce_all_cols_have_good(M, rng);
    return M;
}

// ============================================================================
// Self-Test Gate
// ============================================================================

int run_selftest() {
    std::cout << "=== BIT-EXACT SELF-TEST GATE ===\n";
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
        MatrixA A = make_init_matrix(r, k, 0, rng);

        FastIncEval inc;
        inc.init(&ptbl, A);
        FastSplitEval spl;
        spl.init(&stbl, r);

        EvalResult ref0 = eval_naive_scalar(A);
        EvalResult spl0 = spl.eval_full(A);
        if (inc.cur != ref0 || spl0 != ref0) {
            std::cerr << "FAIL init at [" << cs.d << "," << cs.k << "]_7: "
                      << "ref=(" << ref0.n_bad << "," << ref0.n_g1 << "," << ref0.n_g2 << ") "
                      << "inc=(" << inc.cur.n_bad << "," << inc.cur.n_g1 << "," << inc.cur.n_g2 << ") "
                      << "spl=(" << spl0.n_bad << "," << spl0.n_g1 << "," << spl0.n_g2 << ")\n";
            return 1;
        }

        // Test 1,000 random moves: compare inc.eval_single_move, inc.apply_single_move,
        // spl.eval_full, and eval_naive_scalar.
        // For (18,11) with M=88,573, scalar naive takes ~2ms per call -> 1000 calls = ~2s (fast!).
        auto t0 = std::chrono::steady_clock::now();
        for (int m = 0; m < cs.moves; ++m) {
            int row = rng.next_int(r);
            int col = rng.next_int(k);
            uint8_t nv = static_cast<uint8_t>(rng.next_int(7));

            EvalResult pred = inc.eval_single_move(row, col, nv);
            A.a[row][col] = nv;
            inc.apply_single_move(row, col, nv);

            // Check against scalar naive on all 1000 moves for (5,3),(10,6),(13,8) and
            // on all 1000 moves for (18,11) using OMP? Even single-thread naive for (18,11)
            // is 88,573 * 7 * 5 ops ~ 1ms/move -> 1s total!
            EvalResult ref = eval_naive_scalar(A);
            EvalResult sp = spl.eval_full(A);
            if (pred != ref || inc.cur != ref || sp != ref) {
                std::cerr << "FAIL move " << m << " at [" << cs.d << "," << cs.k << "]_7!\n";
                return 1;
            }
        }
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        std::cout << "  PASS [" << cs.d << ", " << cs.k << "]_7: " << cs.moves
                  << " random moves 100% bit-exact (inc == split == naive) in "
                  << std::fixed << std::setprecision(1) << ms << " ms\n";
    }

    // Also verify [23, 14]_7 split-table vs scalar naive on 10 random moves!
    {
        int k = 14, r = 9;
        SplitTables stbl;
        stbl.init(k, 7);
        XorShift64 rng(0xDEADBEEF2314ULL);
        MatrixA A = make_init_matrix(r, k, 0, rng);
        FastSplitEval spl;
        spl.init(&stbl, r);
        auto t0 = std::chrono::steady_clock::now();
        for (int m = 0; m < 10; ++m) {
            int row = rng.next_int(r);
            int col = rng.next_int(k);
            A.a[row][col] = static_cast<uint8_t>(rng.next_int(7));
            EvalResult ref = eval_naive_scalar(A);
            EvalResult sp = spl.eval_full(A);
            if (sp != ref) {
                std::cerr << "FAIL move " << m << " at [23,14]_7!\n";
                return 1;
            }
        }
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        std::cout << "  PASS [23, 14]_7: 10 random moves 100% bit-exact (split == naive) in "
                  << std::fixed << std::setprecision(1) << ms << " ms\n";
    }

    // Verify exact H_5 = [5,3]_7 helper
    MatrixA h5 = get_exact_H5();
    EvalResult h5r = eval_naive_scalar(h5);
    if (h5r.n_bad != 0) {
        std::cerr << "FAIL H_5 helper!\n";
        return 1;
    }
    std::cout << "  PASS H_5 = [5, 3]_7 exact seed verified (n_bad = 0)\n";
    std::cout << "=== ALL SELF-TESTS PASSED 100% ===\n";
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
    ofs << "  \"n_bad\": " << S.best_eval.n_bad << ",\n";
    ofs << "  \"n_g1\": " << S.best_eval.n_g1 << ",\n";
    ofs << "  \"n_g2\": " << S.best_eval.n_g2 << ",\n";
    ofs << "  \"soft_energy\": " << S.best_eval.soft_energy() << ",\n";
    ofs << "  \"min_bad_wt\": " << S.bad_stats.min_bad_codeword_wt << ",\n";
    ofs << "  \"min_bad_delta_wt\": " << S.bad_stats.min_bad_delta_wt << ",\n";
    ofs << "  \"dual_dmin\": " << S.dual_dmin << ",\n";
    ofs << "  \"best_family\": " << S.best_family << ",\n";
    ofs << "  \"elapsed_sec\": " << S.elapsed_sec << ",\n";
    ofs << "  \"total_evals\": " << S.total_evals << ",\n";
    ofs << "  \"evals_per_sec\": " << S.evals_per_sec << ",\n";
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
// Parallel Tempering + Tabu + Greedy Polish Engine
// ============================================================================

struct SearchConfig {
    int d = 18;
    int k = 11;
    double seconds = 10.0;
    int threads = 16;
    uint64_t seed = 42;
    int init_mode = -1;  // -1 => 4 diverse families across 4 islands; 0..3 => single family
    bool stop_on_zero = true;
    double t_min = 0.02;
    double t_max = 1.8;
    double soft_w = 5e-5;
    std::string out_path;
};

SearchSummary run_parallel_tempering_inc(const SearchConfig& cfg) {
    int r = cfg.d - cfg.k;
    int k = cfg.k;
    int T = std::max(1, cfg.threads);

    ProjectiveSignTable ptbl;
    ptbl.init(k);

    int n_islands = (T >= 4) ? 4 : 1;
    int reps_per_island = std::max(1, T / n_islands);

    std::vector<FastIncEval> evals(static_cast<size_t>(T));
    std::vector<XorShift64> rngs(static_cast<size_t>(T));
    std::vector<double> temps(static_cast<size_t>(T), 0.1);
    std::vector<int> families(static_cast<size_t>(T), 0);
    std::vector<EvalResult> local_best_eval(static_cast<size_t>(T));
    std::vector<MatrixA> local_best_mat(static_cast<size_t>(T));
    std::vector<int64_t> local_moves(static_cast<size_t>(T), 0);

    // Pre-initialize H_5 cache before parallel region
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

    // Epoch-based parallel tempering: every epoch_steps moves per thread, perform PT replica swaps
    // within each island on the barrier!
    const int epoch_steps = (k <= 8) ? 8000 : 2500;
    const int tabu_len = std::max(4, (r * k) / 6);

    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& rng = rngs[static_cast<size_t>(tid)];
        MatrixA A0 = make_init_matrix(r, k, families[static_cast<size_t>(tid)], rng);
        evals[static_cast<size_t>(tid)].init(&ptbl, A0);
        local_best_eval[static_cast<size_t>(tid)] = evals[static_cast<size_t>(tid)].cur;
        local_best_mat[static_cast<size_t>(tid)] = A0;

        if (cfg.stop_on_zero && evals[static_cast<size_t>(tid)].cur.n_bad == 0) {
            found_zero.store(true, std::memory_order_relaxed);
            stop_flag.store(true, std::memory_order_relaxed);
        }

        std::vector<int> tabu_until(static_cast<size_t>(r * k), 0);
        int step_counter = 0;
        int stall_epochs = 0;
        int64_t prev_best_bad = local_best_eval[static_cast<size_t>(tid)].n_bad;

        #pragma omp barrier

        while (!stop_flag.load(std::memory_order_relaxed)) {
            auto& ev = evals[static_cast<size_t>(tid)];
            double temp = temps[static_cast<size_t>(tid)];
            double inv_temp = 1.0 / temp;
            double cur_E = static_cast<double>(ev.cur.n_bad) +
                           cfg.soft_w * static_cast<double>(ev.cur.soft_energy());

            int64_t moved = 0;
            for (int s = 0; s < epoch_steps; ++s) {
                if ((s & 255) == 0 && stop_flag.load(std::memory_order_relaxed)) break;
                ++step_counter;
                int row = rng.next_int(r);
                int col = rng.next_int(k);
                uint8_t old_v = ev.mat.a[row][col];
                uint8_t new_v = static_cast<uint8_t>((old_v + 1 + rng.next_int(6)) % 7);
                // 100% lossless necessary condition for n_bad == 0: every column must have >= 1 entry in {2,3,4,5}.
                if (is_good_mod7(old_v) && !is_good_mod7(new_v) && col_good_count(ev.mat, col) == 1) {
                    new_v = static_cast<uint8_t>(2 + ((old_v - 2 + 1 + rng.next_int(3)) % 4));
                }

                EvalResult cand = ev.eval_single_move(row, col, new_v);
                ++moved;

                double cand_E = static_cast<double>(cand.n_bad) +
                                cfg.soft_w * static_cast<double>(cand.soft_energy());
                double dE = cand_E - cur_E;

                bool is_tabu = (tabu_until[static_cast<size_t>(row * k + col)] > step_counter);
                bool aspiration = cand.better_than(local_best_eval[static_cast<size_t>(tid)]);

                bool accept = false;
                if (aspiration) {
                    accept = true;
                } else if (!is_tabu && (dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp))) {
                    accept = true;
                } else if (is_tabu && dE < 0.0 && rng.next_double() < 0.15) {
                    accept = true;
                }

                if (accept) {
                    ev.apply_single_move(row, col, new_v);
                    cur_E = cand_E;
                    tabu_until[static_cast<size_t>(row * k + col)] = step_counter + tabu_len;

                    if (ev.cur.better_than(local_best_eval[static_cast<size_t>(tid)])) {
                        local_best_eval[static_cast<size_t>(tid)] = ev.cur;
                        local_best_mat[static_cast<size_t>(tid)] = ev.mat;
                        if (cfg.stop_on_zero && ev.cur.n_bad == 0) {
                            found_zero.store(true, std::memory_order_relaxed);
                            stop_flag.store(true, std::memory_order_relaxed);
                            break;
                        }
                    }
                }
            }
            local_moves[static_cast<size_t>(tid)] += moved;

            // Coldest replica in each island does a quick greedy polish pass if near-best
            int rep = tid % reps_per_island;
            if (rep == 0 && !stop_flag.load(std::memory_order_relaxed)) {
                bool improved = true;
                int polish_rounds = 0;
                while (improved && polish_rounds < 3 && !stop_flag.load(std::memory_order_relaxed)) {
                    improved = false;
                    ++polish_rounds;
                    for (int row = 0; row < r; ++row) {
                        for (int col = 0; col < k; ++col) {
                            uint8_t cur_v = ev.mat.a[row][col];
                            uint8_t best_v = cur_v;
                            EvalResult best_r = ev.cur;
                            int cgood = col_good_count(ev.mat, col);
                            for (uint8_t nv = 0; nv < 7; ++nv) {
                                if (nv == cur_v) continue;
                                if (is_good_mod7(cur_v) && !is_good_mod7(nv) && cgood == 1) continue;
                                EvalResult cr = ev.eval_single_move(row, col, nv);
                                ++local_moves[static_cast<size_t>(tid)];
                                if (cr.better_than(best_r)) {
                                    best_r = cr;
                                    best_v = nv;
                                }
                            }
                            if (best_v != cur_v) {
                                ev.apply_single_move(row, col, best_v);
                                improved = true;
                                if (ev.cur.better_than(local_best_eval[static_cast<size_t>(tid)])) {
                                    local_best_eval[static_cast<size_t>(tid)] = ev.cur;
                                    local_best_mat[static_cast<size_t>(tid)] = ev.mat;
                                    if (cfg.stop_on_zero && ev.cur.n_bad == 0) {
                                        found_zero.store(true, std::memory_order_relaxed);
                                        stop_flag.store(true, std::memory_order_relaxed);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // Mild reheat / restart on deep stall for hottest replica
            if (local_best_eval[static_cast<size_t>(tid)].n_bad < prev_best_bad) {
                prev_best_bad = local_best_eval[static_cast<size_t>(tid)].n_bad;
                stall_epochs = 0;
            } else {
                ++stall_epochs;
                if (rep == reps_per_island - 1 && stall_epochs > 400) {
                    MatrixA fresh = make_init_matrix(r, k, families[static_cast<size_t>(tid)], rng);
                    ev.set_matrix(fresh);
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
                    // Parallel tempering swaps between adjacent replicas within each island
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
                                // Swap temperatures (O(1), zero buffer copy!)
                                // Wait: swapping matrices or swapping temps? Swapping temps is O(1),
                                // OR swapping evals[t1]/evals[t2] pointers/vectors is O(1) via std::swap!
                                std::swap(evals[static_cast<size_t>(t1)].mat, evals[static_cast<size_t>(t2)].mat);
                                std::swap(evals[static_cast<size_t>(t1)].S_buf, evals[static_cast<size_t>(t2)].S_buf);
                                std::swap(evals[static_cast<size_t>(t1)].good_cnt, evals[static_cast<size_t>(t2)].good_cnt);
                                std::swap(evals[static_cast<size_t>(t1)].cur, evals[static_cast<size_t>(t2)].cur);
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
        S.total_evals += local_moves[static_cast<size_t>(t)];
        int fam = families[static_cast<size_t>(t)];
        if (local_best_eval[static_cast<size_t>(t)].n_bad < S.family_best_bad[static_cast<size_t>(fam)]) {
            S.family_best_bad[static_cast<size_t>(fam)] = local_best_eval[static_cast<size_t>(t)].n_bad;
        }
        if (local_best_eval[static_cast<size_t>(t)].better_than(local_best_eval[static_cast<size_t>(best_tid)])) {
            best_tid = t;
        }
    }
    S.evals_per_sec = static_cast<double>(S.total_evals) / std::max(1e-9, S.elapsed_sec);
    S.best_eval = local_best_eval[static_cast<size_t>(best_tid)];
    S.best_mat = local_best_mat[static_cast<size_t>(best_tid)];
    S.best_family = families[static_cast<size_t>(best_tid)];
    S.bad_stats = compute_bad_stats(S.best_mat);
    S.dual_dmin = compute_exact_dual_dmin(S.best_mat);
    return S;
}

SearchSummary run_parallel_tempering_split(const SearchConfig& cfg) {
    int r = cfg.d - cfg.k;
    int k = cfg.k;
    int T = std::max(1, cfg.threads);

    SplitTables stbl;
    stbl.init(k, std::min(k, 7));

    int n_islands = (T >= 4) ? 4 : 1;
    int reps_per_island = std::max(1, T / n_islands);

    std::vector<MatrixA> cur_mats(static_cast<size_t>(T));
    std::vector<EvalResult> cur_evals(static_cast<size_t>(T));
    std::vector<XorShift64> rngs(static_cast<size_t>(T));
    std::vector<double> temps(static_cast<size_t>(T), 0.1);
    std::vector<int> families(static_cast<size_t>(T), 0);
    std::vector<EvalResult> local_best_eval(static_cast<size_t>(T));
    std::vector<MatrixA> local_best_mat(static_cast<size_t>(T));
    std::vector<int64_t> local_moves(static_cast<size_t>(T), 0);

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

    const int epoch_steps = 120;
    const int tabu_len = std::max(4, (r * k) / 8);

    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& rng = rngs[static_cast<size_t>(tid)];
        FastSplitEval spl;
        spl.init(&stbl, r);

        cur_mats[static_cast<size_t>(tid)] = make_init_matrix(r, k, families[static_cast<size_t>(tid)], rng);
        cur_evals[static_cast<size_t>(tid)] = spl.eval_full(cur_mats[static_cast<size_t>(tid)]);
        local_best_eval[static_cast<size_t>(tid)] = cur_evals[static_cast<size_t>(tid)];
        local_best_mat[static_cast<size_t>(tid)] = cur_mats[static_cast<size_t>(tid)];

        if (cfg.stop_on_zero && cur_evals[static_cast<size_t>(tid)].n_bad == 0) {
            found_zero.store(true, std::memory_order_relaxed);
            stop_flag.store(true, std::memory_order_relaxed);
        }

        std::vector<int> tabu_until(static_cast<size_t>(r * k), 0);
        int step_counter = 0;

        #pragma omp barrier

        while (!stop_flag.load(std::memory_order_relaxed)) {
            MatrixA& M = cur_mats[static_cast<size_t>(tid)];
            EvalResult& cev = cur_evals[static_cast<size_t>(tid)];
            double temp = temps[static_cast<size_t>(tid)];
            double inv_temp = 1.0 / temp;
            double cur_E = static_cast<double>(cev.n_bad) +
                           cfg.soft_w * static_cast<double>(cev.soft_energy());

            int64_t moved = 0;
            for (int s = 0; s < epoch_steps; ++s) {
                if ((s & 15) == 0 && stop_flag.load(std::memory_order_relaxed)) break;
                ++step_counter;
                int row = rng.next_int(r);
                int col = rng.next_int(k);
                uint8_t old_v = M.a[row][col];
                uint8_t new_v = static_cast<uint8_t>((old_v + 1 + rng.next_int(6)) % 7);
                if (is_good_mod7(old_v) && !is_good_mod7(new_v) && col_good_count(M, col) == 1) {
                    new_v = static_cast<uint8_t>(2 + ((old_v - 2 + 1 + rng.next_int(3)) % 4));
                }

                M.a[row][col] = new_v;
                EvalResult cand = spl.eval_full(M);
                ++moved;

                double cand_E = static_cast<double>(cand.n_bad) +
                                cfg.soft_w * static_cast<double>(cand.soft_energy());
                double dE = cand_E - cur_E;

                bool is_tabu = (tabu_until[static_cast<size_t>(row * k + col)] > step_counter);
                bool aspiration = cand.better_than(local_best_eval[static_cast<size_t>(tid)]);

                bool accept = false;
                if (aspiration) {
                    accept = true;
                } else if (!is_tabu && (dE <= 0.0 || rng.next_double() < std::exp(-dE * inv_temp))) {
                    accept = true;
                } else if (is_tabu && dE < 0.0 && rng.next_double() < 0.15) {
                    accept = true;
                }

                if (accept) {
                    cev = cand;
                    cur_E = cand_E;
                    tabu_until[static_cast<size_t>(row * k + col)] = step_counter + tabu_len;

                    if (cev.better_than(local_best_eval[static_cast<size_t>(tid)])) {
                        local_best_eval[static_cast<size_t>(tid)] = cev;
                        local_best_mat[static_cast<size_t>(tid)] = M;
                        if (cfg.stop_on_zero && cev.n_bad == 0) {
                            found_zero.store(true, std::memory_order_relaxed);
                            stop_flag.store(true, std::memory_order_relaxed);
                            break;
                        }
                    }
                } else {
                    M.a[row][col] = old_v;
                }
            }
            local_moves[static_cast<size_t>(tid)] += moved;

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
        S.total_evals += local_moves[static_cast<size_t>(t)];
        int fam = families[static_cast<size_t>(t)];
        if (local_best_eval[static_cast<size_t>(t)].n_bad < S.family_best_bad[static_cast<size_t>(fam)]) {
            S.family_best_bad[static_cast<size_t>(fam)] = local_best_eval[static_cast<size_t>(t)].n_bad;
        }
        if (local_best_eval[static_cast<size_t>(t)].better_than(local_best_eval[static_cast<size_t>(best_tid)])) {
            best_tid = t;
        }
    }
    S.evals_per_sec = static_cast<double>(S.total_evals) / std::max(1e-9, S.elapsed_sec);
    S.best_eval = local_best_eval[static_cast<size_t>(best_tid)];
    S.best_mat = local_best_mat[static_cast<size_t>(best_tid)];
    S.best_family = families[static_cast<size_t>(best_tid)];
    S.bad_stats = compute_bad_stats(S.best_mat);
    S.dual_dmin = compute_exact_dual_dmin(S.best_mat);
    return S;
}

// ============================================================================
// Collect Multiple Cold-Start Solutions (for Indecomposability Study)
// ============================================================================

int run_collect(int d, int k, int n_runs, double max_sec_per_run, int threads,
                uint64_t seed, const std::string& out_path) {
    int r = d - k;
    ProjectiveSignTable ptbl;
    ptbl.init(k);

    std::vector<MatrixA> sols;
    std::vector<int> sol_seeds;
    std::vector<double> sol_times;

    for (int run = 0; run < n_runs; ++run) {
        SearchConfig cfg;
        cfg.d = d;
        cfg.k = k;
        cfg.seconds = max_sec_per_run;
        cfg.threads = threads;
        cfg.seed = seed + static_cast<uint64_t>(run) * 10007ULL;
        cfg.init_mode = 0;  // Strictly cold random!
        cfg.stop_on_zero = true;
        cfg.t_min = 0.02;
        cfg.t_max = 1.5;
        cfg.soft_w = 1e-4;

        SearchSummary S = run_parallel_tempering_inc(cfg);
        if (S.best_eval.n_bad == 0) {
            sols.push_back(S.best_mat);
            sol_seeds.push_back(run);
            sol_times.push_back(S.elapsed_sec);
        }
    }

    std::ofstream ofs(out_path);
    ofs << std::fixed << std::setprecision(4);
    ofs << "{\n";
    ofs << "  \"d\": " << d << ",\n";
    ofs << "  \"k\": " << k << ",\n";
    ofs << "  \"r\": " << r << ",\n";
    ofs << "  \"n_runs\": " << n_runs << ",\n";
    ofs << "  \"n_found\": " << sols.size() << ",\n";
    ofs << "  \"solutions\": [\n";
    for (size_t i = 0; i < sols.size(); ++i) {
        if (i > 0) ofs << ",\n";
        ofs << "    {\"run\": " << sol_seeds[i] << ", \"sec\": " << sol_times[i]
            << ", \"A\": ";
        write_matrix_json(ofs, sols[i]);
        ofs << "}";
    }
    ofs << "\n  ]\n}\n";

    std::cout << "[collect] [" << d << "," << k << "]_7: found " << sols.size()
              << "/" << n_runs << " cold-start n_bad=0 solutions -> " << out_path << "\n";
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    std::string mode = "selftest";
    SearchConfig cfg;
    int collect_runs = 20;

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
        else if (arg == "--runs") collect_runs = std::stoi(need("--runs"));
        else if (arg == "--no-stop-on-zero") cfg.stop_on_zero = false;
        else {
            std::cerr << "Unknown argument: " << arg << "\n";
            return 1;
        }
    }

    if (mode == "selftest") {
        return run_selftest();
    } else if (mode == "search") {
        SearchSummary S = (cfg.k <= 12) ? run_parallel_tempering_inc(cfg)
                                        : run_parallel_tempering_split(cfg);
        std::cout << std::fixed << std::setprecision(2);
        std::cout << "[search] [" << S.d << "," << S.k << "]_7 "
                  << "n_bad=" << S.best_eval.n_bad
                  << " soft=" << S.best_eval.soft_energy()
                  << " min_bad_wt=" << S.bad_stats.min_bad_codeword_wt
                  << " (delta_wt=" << S.bad_stats.min_bad_delta_wt << ")"
                  << " dual_dmin=" << S.dual_dmin
                  << " best_fam=" << S.best_family
                  << " evals=" << S.total_evals
                  << " (" << (S.evals_per_sec / 1e6) << " M/s)"
                  << " time=" << S.elapsed_sec << "s\n";
        if (!cfg.out_path.empty()) {
            write_result_json(cfg.out_path, S);
        }
        return 0;
    } else if (mode == "collect") {
        if (cfg.out_path.empty()) {
            std::cerr << "--out required for collect mode\n";
            return 1;
        }
        return run_collect(cfg.d, cfg.k, collect_runs, cfg.seconds, cfg.threads, cfg.seed, cfg.out_path);
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
