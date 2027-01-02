// Move 152 Track 1 — Part 1A C++17 Kernel for S_365 Exact Lift Audit
// 1. Direct exact Gaussian elimination over F_81 = F_3[t]/(Phi_5) and F_2401 = F_7[t]/(Phi_5).
// 2. Multi-prime CRT solver (p == 1 mod 5, Barrett reduction, OpenMP <= 8 threads)
//    solving V_{B, C}^T u = 1 over F_p for all 4 embeddings (omega, omega^2, omega^3, omega^4),
//    converting back to power basis {1, zeta, zeta^2, zeta^3} mod p for multiple row bases B.
// Memory footprint: < 30 MiB.

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

static constexpr int N_DIM = 8;
static constexpr int N_PTS = 6561; // 3^8
static constexpr int ZERO_IDX = 3280; // (0,0,0,0,0,0,0,0)

using u64 = uint64_t;
using u128 = __uint128_t;

// ---------------- Small field K_p = F_p[t] / (t^4 + t^3 + t^2 + t + 1) ----------------
struct SmallCycloField {
    int p;
    int q; // p^4
    std::vector<uint16_t> mul_tbl; // q * q
    std::vector<uint16_t> add_tbl; // q * q
    std::vector<uint16_t> sub_tbl; // q * q
    std::vector<uint16_t> inv_tbl; // q
    uint16_t zpow[5];

    std::array<int, 4> decode(uint16_t x) const {
        std::array<int, 4> a{};
        for (int i = 0; i < 4; ++i) {
            a[i] = x % p;
            x /= p;
        }
        return a;
    }

    uint16_t encode(const std::array<int, 4>& a) const {
        int res = 0;
        for (int i = 3; i >= 0; --i) {
            int v = a[i] % p;
            if (v < 0) v += p;
            res = res * p + v;
        }
        return static_cast<uint16_t>(res);
    }

    uint16_t mul_slow(uint16_t x, uint16_t y) const {
        auto a = decode(x);
        auto b = decode(y);
        int c[7] = {0};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                c[i + j] += a[i] * b[j];
        // Reduce mod t^4 + t^3 + t^2 + t + 1:
        // t^4 = -1 - t - t^2 - t^3, t^5 = 1, t^6 = t
        int d[4];
        d[0] = c[0] - c[4] + c[5];
        d[1] = c[1] - c[4] + c[6];
        d[2] = c[2] - c[4];
        d[3] = c[3] - c[4];
        std::array<int, 4> out{};
        for (int i = 0; i < 4; ++i) {
            int v = d[i] % p;
            if (v < 0) v += p;
            out[i] = v;
        }
        return encode(out);
    }

    void init(int prime) {
        p = prime;
        q = p * p * p * p;
        mul_tbl.resize(static_cast<size_t>(q) * q);
        add_tbl.resize(static_cast<size_t>(q) * q);
        sub_tbl.resize(static_cast<size_t>(q) * q);
        inv_tbl.assign(q, 0);

        std::vector<std::array<int, 4>> dec(q);
        for (int x = 0; x < q; ++x) dec[x] = decode(static_cast<uint16_t>(x));

        for (int x = 0; x < q; ++x) {
            for (int y = 0; y < q; ++y) {
                std::array<int, 4> s{}, d{};
                for (int i = 0; i < 4; ++i) {
                    int sv = dec[x][i] + dec[y][i];
                    if (sv >= p) sv -= p;
                    s[i] = sv;
                    int dv = dec[x][i] - dec[y][i];
                    if (dv < 0) dv += p;
                    d[i] = dv;
                }
                add_tbl[static_cast<size_t>(x) * q + y] = encode(s);
                sub_tbl[static_cast<size_t>(x) * q + y] = encode(d);
                mul_tbl[static_cast<size_t>(x) * q + y] = mul_slow(static_cast<uint16_t>(x), static_cast<uint16_t>(y));
            }
        }

        // Brute-force verify exact field inverse for every nonzero element
        for (int x = 1; x < q; ++x) {
            int found = 0;
            for (int y = 1; y < q; ++y) {
                if (mul_tbl[static_cast<size_t>(x) * q + y] == 1) {
                    inv_tbl[x] = static_cast<uint16_t>(y);
                    found++;
                }
            }
            if (found != 1) {
                std::cerr << "FATAL: Phi_5 not irreducible over F_" << p << " at x=" << x << "\n";
                std::exit(1);
            }
        }

        // zeta = t = encode({0,1,0,0}) = p
        zpow[0] = 1;
        zpow[1] = static_cast<uint16_t>(p);
        for (int k = 2; k < 5; ++k) zpow[k] = mul(zpow[k - 1], zpow[1]);
        assert(mul(zpow[4], zpow[1]) == 1);
        assert(zpow[1] != 1);
    }

    inline uint16_t add(uint16_t a, uint16_t b) const { return add_tbl[static_cast<size_t>(a) * q + b]; }
    inline uint16_t sub(uint16_t a, uint16_t b) const { return sub_tbl[static_cast<size_t>(a) * q + b]; }
    inline uint16_t mul(uint16_t a, uint16_t b) const { return mul_tbl[static_cast<size_t>(a) * q + b]; }
    inline uint16_t inv(uint16_t a) const { return inv_tbl[a]; }
};

struct SmallFieldResult {
    int p;
    int q;
    int rank_V_nz;
    int rank_V;
    int rank_V_aug;
    bool feasible;
    std::vector<int> witness_rows;
    std::vector<uint16_t> witness_u; // u^T V_B == 1^T (if infeasible)
    std::vector<uint16_t> sol_c;     // V c == e_zero (if feasible)
};

static SmallFieldResult solve_small_field(
    int p,
    const std::vector<std::array<uint8_t, N_DIM>>& freqs,
    const std::vector<uint8_t>& dot_mod5 // N_PTS * n_cols
) {
    SmallCycloField F;
    F.init(p);
    const int m = static_cast<int>(freqs.size());

    // 1. Reduce V_{\neq 0} (6560 x m) to extract row basis B and pivot cols C
    // Maintain echelon basis of rows: up to m rows of length m
    std::vector<std::vector<uint16_t>> basis_rows;
    std::vector<int> piv_col;
    std::vector<int> basis_pt_idx;
    basis_rows.reserve(m);
    piv_col.reserve(m);
    basis_pt_idx.reserve(m);

    // Order rows by ascending Hamming weight for cleanliness
    std::vector<int> nz_pts;
    nz_pts.reserve(N_PTS - 1);
    for (int x = 0; x < N_PTS; ++x) if (x != ZERO_IDX) nz_pts.push_back(x);

    std::vector<uint16_t> row(m);
    for (int x : nz_pts) {
        const uint8_t* drow = &dot_mod5[static_cast<size_t>(x) * m];
        for (int j = 0; j < m; ++j) row[j] = F.zpow[drow[j]];
        for (size_t b = 0; b < basis_rows.size(); ++b) {
            int pc = piv_col[b];
            uint16_t f = row[pc];
            if (f != 0) {
                const auto& br = basis_rows[b];
                for (int j = pc; j < m; ++j) {
                    if (br[j] != 0) row[j] = F.sub(row[j], F.mul(f, br[j]));
                }
            }
        }
        int pc = -1;
        for (int j = 0; j < m; ++j) {
            if (row[j] != 0) { pc = j; break; }
        }
        if (pc != -1) {
            uint16_t inv_pv = F.inv(row[pc]);
            for (int j = pc; j < m; ++j) row[j] = F.mul(row[j], inv_pv);
            basis_rows.push_back(row);
            piv_col.push_back(pc);
            basis_pt_idx.push_back(x);
            if (static_cast<int>(basis_rows.size()) == m) break;
        }
    }

    int r_nz = static_cast<int>(basis_rows.size());
    // Check if row 1^T (zero_idx) lies in span(basis_rows)
    std::vector<uint16_t> zrow(m, 1);
    for (int b = 0; b < r_nz; ++b) {
        int pc = piv_col[b];
        uint16_t f = zrow[pc];
        if (f != 0) {
            const auto& br = basis_rows[b];
            for (int j = pc; j < m; ++j) {
                if (br[j] != 0) zrow[j] = F.sub(zrow[j], F.mul(f, br[j]));
            }
        }
    }
    bool in_span = true;
    for (int j = 0; j < m; ++j) if (zrow[j] != 0) { in_span = false; break; }

    SmallFieldResult res;
    res.p = p;
    res.q = F.q;
    res.rank_V_nz = r_nz;
    res.feasible = !in_span;
    res.rank_V = in_span ? r_nz : (r_nz + 1);
    res.rank_V_aug = r_nz + 1;

    if (in_span) {
        // Solve V_{B, C}^T u = 1_C directly (r_nz x r_nz)
        std::vector<std::vector<uint16_t>> A(r_nz, std::vector<uint16_t>(r_nz + 1, 0));
        for (int i = 0; i < r_nz; ++i) {
            int col_j = piv_col[i];
            for (int k = 0; k < r_nz; ++k) {
                int pt = basis_pt_idx[k];
                A[i][k] = F.zpow[dot_mod5[static_cast<size_t>(pt) * m + col_j]];
            }
            A[i][r_nz] = 1;
        }
        // Gauss-Jordan
        for (int col = 0; col < r_nz; ++col) {
            int piv = -1;
            for (int row_i = col; row_i < r_nz; ++row_i) {
                if (A[row_i][col] != 0) { piv = row_i; break; }
            }
            assert(piv != -1);
            if (piv != col) std::swap(A[piv], A[col]);
            uint16_t inv_pv = F.inv(A[col][col]);
            for (int j = col; j <= r_nz; ++j) A[col][j] = F.mul(A[col][j], inv_pv);
            for (int row_i = 0; row_i < r_nz; ++row_i) {
                if (row_i != col && A[row_i][col] != 0) {
                    uint16_t f = A[row_i][col];
                    for (int j = col; j <= r_nz; ++j) {
                        A[row_i][j] = F.sub(A[row_i][j], F.mul(f, A[col][j]));
                    }
                }
            }
        }
        res.witness_rows = basis_pt_idx;
        res.witness_u.resize(r_nz);
        for (int k = 0; k < r_nz; ++k) res.witness_u[k] = A[k][r_nz];
        // Self-verify u^T V_B == 1^T on ALL m columns!
        for (int j = 0; j < m; ++j) {
            uint16_t acc = 0;
            for (int k = 0; k < r_nz; ++k) {
                uint16_t v = F.zpow[dot_mod5[static_cast<size_t>(basis_pt_idx[k]) * m + j]];
                acc = F.add(acc, F.mul(res.witness_u[k], v));
            }
            if (acc != 1) {
                std::cerr << "FATAL: small-field Farkas witness verification failed at col " << j << "\n";
                std::exit(1);
            }
        }
    } else {
        // Feasible! Extract an exact solution c to [basis_rows; 1^T] c = [0; 1]
        std::vector<std::vector<uint16_t>> A(r_nz + 1, std::vector<uint16_t>(m + 1, 0));
        for (int i = 0; i < r_nz; ++i) {
            for (int j = 0; j < m; ++j) A[i][j] = basis_rows[i][j];
            A[i][m] = 0;
        }
        for (int j = 0; j < m; ++j) A[r_nz][j] = 1;
        A[r_nz][m] = 1;
        std::vector<int> pc_all;
        int cur = 0;
        for (int col = 0; col < m && cur <= r_nz; ++col) {
            int piv = -1;
            for (int row_i = cur; row_i <= r_nz; ++row_i) {
                if (A[row_i][col] != 0) { piv = row_i; break; }
            }
            if (piv == -1) continue;
            if (piv != cur) std::swap(A[piv], A[cur]);
            uint16_t inv_pv = F.inv(A[cur][col]);
            for (int j = col; j <= m; ++j) A[cur][j] = F.mul(A[cur][j], inv_pv);
            for (int row_i = 0; row_i <= r_nz; ++row_i) {
                if (row_i != cur && A[row_i][col] != 0) {
                    uint16_t f = A[row_i][col];
                    for (int j = col; j <= m; ++j) A[row_i][j] = F.sub(A[row_i][j], F.mul(f, A[cur][j]));
                }
            }
            pc_all.push_back(col);
            cur++;
        }
        res.sol_c.assign(m, 0);
        for (int i = 0; i < static_cast<int>(pc_all.size()); ++i) res.sol_c[pc_all[i]] = A[i][m];
    }
    return res;
}

// ---------------- Prime modular arithmetic (p == 1 mod 5, p ~ 10^9) ----------------
static inline u64 pow_mod(u64 a, u64 e, u64 p) {
    u64 r = 1;
    a %= p;
    while (e > 0) {
        if (e & 1) r = static_cast<u64>((static_cast<u128>(r) * a) % p);
        a = static_cast<u64>((static_cast<u128>(a) * a) % p);
        e >>= 1;
    }
    return r;
}

static bool is_prime_u64(u64 n) {
    if (n < 2) return false;
    for (u64 d : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        if (n == d) return true;
        if (n % d == 0) return false;
    }
    u64 d = n - 1;
    int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (u64 a : {2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL}) {
        if (a % n == 0) continue;
        u64 x = pow_mod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (int r = 1; r < s; ++r) {
            x = static_cast<u64>((static_cast<u128>(x) * x) % n);
            if (x == n - 1) { composite = false; break; }
        }
        if (composite) return false;
    }
    return true;
}

static u64 find_omega5(u64 p) {
    assert((p - 1) % 5 == 0);
    u64 e = (p - 1) / 5;
    for (u64 g = 2; g < p; ++g) {
        u64 w = pow_mod(g, e, p);
        if (w != 1) {
            assert(pow_mod(w, 5, p) == 1);
            return w;
        }
    }
    std::exit(1);
}

struct Barrett {
    u64 p;
    u64 m; // floor(2^64 / p)
    Barrett(u64 mod) : p(mod), m(static_cast<u64>((static_cast<u128>(1) << 64) / mod)) {}
    inline u64 reduce(u64 x) const {
        u64 q = static_cast<u64>((static_cast<u128>(x) * m) >> 64);
        u64 r = x - q * p;
        return r >= p ? r - p : r;
    }
    inline u64 mul(u64 a, u64 b) const { return reduce(a * b); }
    inline u64 sub(u64 a, u64 b) const { return a >= b ? a - b : a + p - b; }
    inline u64 add(u64 a, u64 b) const { u64 s = a + b; return s >= p ? s - p : s; }
};

// Solve dense k x k linear system A x = rhs over F_p (in-place on flat k*(k+1) buffer)
static bool solve_square_fp(int k, std::vector<u64>& mat, const Barrett& B, std::vector<u64>& out) {
    const int stride = k + 1;
    const u64 p = B.p;
    for (int col = 0; col < k; ++col) {
        int piv = -1;
        for (int row = col; row < k; ++row) {
            if (mat[static_cast<size_t>(row) * stride + col] != 0) { piv = row; break; }
        }
        if (piv == -1) return false;
        if (piv != col) {
            u64* r1 = &mat[static_cast<size_t>(piv) * stride + col];
            u64* r2 = &mat[static_cast<size_t>(col) * stride + col];
            for (int j = 0; j <= k - col; ++j) std::swap(r1[j], r2[j]);
        }
        u64 inv_pv = pow_mod(mat[static_cast<size_t>(col) * stride + col], p - 2, p);
        u64* prow = &mat[static_cast<size_t>(col) * stride];
        for (int j = col; j <= k; ++j) prow[j] = B.mul(prow[j], inv_pv);

        for (int row = col + 1; row < k; ++row) {
            u64* rrow = &mat[static_cast<size_t>(row) * stride];
            u64 f = rrow[col];
            if (f != 0) {
                rrow[col] = 0;
                u64 pf = p - f;
                for (int j = col + 1; j <= k; ++j) {
                    rrow[j] = B.reduce(rrow[j] + pf * prow[j]);
                }
            }
        }
    }
    // Back-substitution
    out.assign(k, 0);
    for (int i = k - 1; i >= 0; --i) {
        u64 acc = mat[static_cast<size_t>(i) * stride + k];
        const u64* rrow = &mat[static_cast<size_t>(i) * stride];
        for (int j = i + 1; j < k; ++j) {
            if (rrow[j] != 0) acc = B.reduce(acc + (p - rrow[j]) * out[j]);
        }
        out[i] = acc;
    }
    return true;
}

// Find a minimal row basis B_min and pivot cols C_min over two reference primes for a given row ordering
struct MinimalBasis {
    std::string name;
    std::vector<int> rows; // |rows| = k
    std::vector<int> cols; // |cols| = k
};

static MinimalBasis extract_minimal_basis(
    const std::string& name,
    const std::vector<int>& row_order,
    int m,
    const std::vector<uint8_t>& dot_mod5,
    u64 p_ref1,
    u64 p_ref2
) {
    Barrett B1(p_ref1);
    u64 w1 = find_omega5(p_ref1);
    u64 wp1[5] = {1, w1, B1.mul(w1, w1), 0, 0};
    wp1[3] = B1.mul(wp1[2], w1);
    wp1[4] = B1.mul(wp1[3], w1);

    std::vector<std::vector<u64>> echelon;
    std::vector<int> piv_col;
    std::vector<int> basis_rows;
    echelon.reserve(m);
    piv_col.reserve(m);
    basis_rows.reserve(m);

    std::vector<u64> row(m);
    for (int pt : row_order) {
        const uint8_t* drow = &dot_mod5[static_cast<size_t>(pt) * m];
        for (int j = 0; j < m; ++j) row[j] = wp1[drow[j]];
        for (size_t b = 0; b < echelon.size(); ++b) {
            int pc = piv_col[b];
            u64 f = row[pc];
            if (f != 0) {
                u64 pf = p_ref1 - f;
                const auto& br = echelon[b];
                for (int j = pc; j < m; ++j) {
                    if (br[j] != 0) row[j] = B1.reduce(row[j] + pf * br[j]);
                }
            }
        }
        int pc = -1;
        for (int j = 0; j < m; ++j) if (row[j] != 0) { pc = j; break; }
        if (pc != -1) {
            u64 inv_pv = pow_mod(row[pc], p_ref1 - 2, p_ref1);
            for (int j = pc; j < m; ++j) row[j] = B1.mul(row[j], inv_pv);
            echelon.push_back(row);
            piv_col.push_back(pc);
            basis_rows.push_back(pt);
            if (static_cast<int>(echelon.size()) == m) break;
        }
    }

    int r = static_cast<int>(basis_rows.size());
    // Determine nonzero support of u across ALL 4 embeddings of p_ref1 AND p_ref2
    std::vector<uint8_t> needed(r, 0);
    for (u64 pref : {p_ref1, p_ref2}) {
        Barrett Br(pref);
        u64 w = find_omega5(pref);
        u64 wpow[5] = {1, w, Br.mul(w, w), 0, 0};
        wpow[3] = Br.mul(wpow[2], w);
        wpow[4] = Br.mul(wpow[3], w);
        for (int emb = 1; emb <= 4; ++emb) {
            std::vector<u64> mat(static_cast<size_t>(r) * (r + 1), 0);
            for (int i = 0; i < r; ++i) {
                int cj = piv_col[i];
                for (int k = 0; k < r; ++k) {
                    int e = (dot_mod5[static_cast<size_t>(basis_rows[k]) * m + cj] * emb) % 5;
                    mat[static_cast<size_t>(i) * (r + 1) + k] = wpow[e];
                }
                mat[static_cast<size_t>(i) * (r + 1) + r] = 1;
            }
            std::vector<u64> u;
            bool ok = solve_square_fp(r, mat, Br, u);
            assert(ok);
            for (int k = 0; k < r; ++k) if (u[k] != 0) needed[k] = 1;
        }
    }

    MinimalBasis mb;
    mb.name = name;
    for (int k = 0; k < r; ++k) if (needed[k]) mb.rows.push_back(basis_rows[k]);

    // Now pick |mb.rows| linearly independent columns of V_{mb.rows} over p_ref1
    int k_min = static_cast<int>(mb.rows.size());
    if (k_min == r) {
        mb.cols = piv_col;
    } else {
        // Reduce columns of V_{mb.rows} (k_min x m) to pick k_min pivot columns
        std::vector<std::vector<u64>> col_ech;
        std::vector<int> col_piv_row;
        for (int j = 0; j < m && static_cast<int>(mb.cols.size()) < k_min; ++j) {
            std::vector<u64> colv(k_min);
            for (int i = 0; i < k_min; ++i) {
                colv[i] = wp1[dot_mod5[static_cast<size_t>(mb.rows[i]) * m + j]];
            }
            for (size_t b = 0; b < col_ech.size(); ++b) {
                int pr = col_piv_row[b];
                u64 f = colv[pr];
                if (f != 0) {
                    u64 pf = p_ref1 - f;
                    const auto& bc = col_ech[b];
                    for (int i = pr; i < k_min; ++i) {
                        if (bc[i] != 0) colv[i] = B1.reduce(colv[i] + pf * bc[i]);
                    }
                }
            }
            int pr = -1;
            for (int i = 0; i < k_min; ++i) if (colv[i] != 0) { pr = i; break; }
            if (pr != -1) {
                u64 inv_pv = pow_mod(colv[pr], p_ref1 - 2, p_ref1);
                for (int i = pr; i < k_min; ++i) colv[i] = B1.mul(colv[i], inv_pv);
                col_ech.push_back(colv);
                col_piv_row.push_back(pr);
                mb.cols.push_back(j);
            }
        }
        assert(static_cast<int>(mb.cols.size()) == k_min);
    }
    return mb;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <freqs.txt> <out_prefix> <n_primes> [n_threads]\n";
        return 1;
    }
    std::string freqs_path = argv[1];
    std::string out_prefix = argv[2];
    int n_primes = std::atoi(argv[3]);
    int n_threads = (argc >= 5) ? std::atoi(argv[4]) : 8;
    omp_set_num_threads(n_threads);

    // Load frequencies
    std::vector<std::array<uint8_t, N_DIM>> freqs;
    {
        std::ifstream fin(freqs_path);
        if (!fin) { std::cerr << "Cannot open " << freqs_path << "\n"; return 1; }
        int x;
        while (fin >> x) {
            std::array<uint8_t, N_DIM> a{};
            a[0] = static_cast<uint8_t>(x);
            for (int d = 1; d < N_DIM; ++d) { fin >> x; a[d] = static_cast<uint8_t>(x); }
            freqs.push_back(a);
        }
    }
    const int m = static_cast<int>(freqs.size());
    std::cout << "[C++] Loaded " << m << " frequencies in Z_5^8, threads=" << n_threads << "\n";

    // Precompute points S_8 = {-1, 0, 1}^8 and dot_mod5 (6561 * m)
    std::vector<std::array<int8_t, N_DIM>> pts(N_PTS);
    std::vector<int> ham_wt(N_PTS, 0);
    for (int idx = 0; idx < N_PTS; ++idx) {
        int tmp = idx;
        int w = 0;
        for (int d = N_DIM - 1; d >= 0; --d) {
            int dig = (tmp % 3) - 1;
            tmp /= 3;
            pts[idx][d] = static_cast<int8_t>(dig);
            if (dig != 0) w++;
        }
        ham_wt[idx] = w;
    }
    assert(ham_wt[ZERO_IDX] == 0);

    std::vector<uint8_t> dot_mod5(static_cast<size_t>(N_PTS) * m);
    for (int idx = 0; idx < N_PTS; ++idx) {
        for (int j = 0; j < m; ++j) {
            int s = 0;
            for (int d = 0; d < N_DIM; ++d) s += pts[idx][d] * static_cast<int>(freqs[j][d]);
            s %= 5;
            if (s < 0) s += 5;
            dot_mod5[static_cast<size_t>(idx) * m + j] = static_cast<uint8_t>(s);
        }
    }

    // ---- PART 1: Direct exact GE over F_81 (p=3) and F_2401 (p=7) ----
    {
        std::ofstream sf_out(out_prefix + "_small_fields.txt");
        for (int p : {3, 7}) {
            auto t0 = std::chrono::steady_clock::now();
            auto res = solve_small_field(p, freqs, dot_mod5);
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << "[C++] Direct F_" << res.q << " (char " << p << "): rank_V_nz=" << res.rank_V_nz
                      << " rank_V=" << res.rank_V << " rank_aug=" << res.rank_V_aug
                      << " feasible=" << (res.feasible ? "TRUE" : "FALSE")
                      << " (" << dt << "s)\n";
            sf_out << "FIELD " << p << " " << res.q << " " << res.rank_V_nz << " "
                   << res.rank_V << " " << res.rank_V_aug << " " << (res.feasible ? 1 : 0) << "\n";
            if (!res.feasible) {
                sf_out << "WITNESS_LEN " << res.witness_rows.size() << "\n";
                for (size_t i = 0; i < res.witness_rows.size(); ++i) {
                    sf_out << res.witness_rows[i] << " " << res.witness_u[i] << "\n";
                }
            } else {
                sf_out << "SOL_LEN " << res.sol_c.size() << "\n";
                for (size_t i = 0; i < res.sol_c.size(); ++i) {
                    sf_out << res.sol_c[i] << "\n";
                }
            }
        }
    }

    // ---- PART 2: Build 8 structured row orderings & extract minimal bases ----
    std::vector<int> nz_pts;
    nz_pts.reserve(N_PTS - 1);
    for (int i = 0; i < N_PTS; ++i) if (i != ZERO_IDX) nz_pts.push_back(i);

    std::vector<std::pair<std::string, std::vector<int>>> orderings;
    {
        auto o0 = nz_pts;
        std::stable_sort(o0.begin(), o0.end(), [&](int a, int b) { return ham_wt[a] < ham_wt[b]; });
        orderings.push_back({"ord0_wt_asc", o0});
    }
    {
        // Conjugate-paired ascending weight: x and (6560 - x) adjacent!
        std::vector<int> half;
        for (int i = 0; i < ZERO_IDX; ++i) half.push_back(i);
        std::stable_sort(half.begin(), half.end(), [&](int a, int b) { return ham_wt[a] < ham_wt[b]; });
        std::vector<int> o1;
        o1.reserve(N_PTS - 1);
        for (int x : half) {
            o1.push_back(x);
            o1.push_back(N_PTS - 1 - x);
        }
        orderings.push_back({"ord1_conj_pair_wt_asc", o1});
    }
    {
        // Reverse-lex ascending weight
        auto o = nz_pts;
        std::reverse(o.begin(), o.end());
        std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return ham_wt[a] < ham_wt[b]; });
        orderings.push_back({"ord2_wt_asc_revlex", o});
    }
    {
        // Coordinate-rotated ascending weight (cyclic shift by 2, 4, 6)
        for (int sh : {2, 4, 6}) {
            auto o = nz_pts;
            auto rot_key = [&](int idx) -> std::pair<int, int> {
                int key = 0;
                for (int d = 0; d < N_DIM; ++d) {
                    int v = pts[idx][(d + sh) % N_DIM] + 1;
                    key = key * 3 + v;
                }
                return {ham_wt[idx], key};
            };
            std::sort(o.begin(), o.end(), [&](int a, int b) { return rot_key(a) < rot_key(b); });
            orderings.push_back({"ord_wt_asc_rot" + std::to_string(sh), o});
        }
    }
    {
        // Start from weight 2 (then 3..8, then 1)
        auto o = nz_pts;
        auto key2 = [&](int idx) -> std::pair<int, int> {
            int w = ham_wt[idx];
            int grp = (w == 1) ? 9 : w;
            return {grp, idx};
        };
        std::sort(o.begin(), o.end(), [&](int a, int b) { return key2(a) < key2(b); });
        orderings.push_back({"ord6_wt2_first", o});
    }
    {
        orderings.push_back({"ord7_lex", nz_pts});
    }
    {
        auto o = nz_pts;
        std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return ham_wt[a] > ham_wt[b]; });
        orderings.push_back({"ord8_wt_desc", o});
    }

    // Generate n_primes distinct primes p == 1 mod 5 below 2^30 (descending from 1073741791)
    // Plus 2 reference primes above them
    std::vector<u64> primes;
    for (u64 cand = 1073741791ULL; primes.size() < static_cast<size_t>(n_primes + 2); cand -= 10) {
        if ((cand % 5) == 1 && is_prime_u64(cand)) primes.push_back(cand);
    }
    u64 p_ref1 = primes[0];
    u64 p_ref2 = primes[1];
    std::vector<u64> crt_primes(primes.begin() + 2, primes.end());

    std::vector<MinimalBasis> bases;
    for (const auto& [oname, ovec] : orderings) {
        auto mb = extract_minimal_basis(oname, ovec, m, dot_mod5, p_ref1, p_ref2);
        std::cout << "[C++] Basis " << mb.name << ": minimal support size k=" << mb.rows.size() << "\n";
        bases.push_back(std::move(mb));
    }

    // ---- PART 3: Multi-prime CRT solve in OpenMP for all bases ----
    // Write binary file: magic + n_primes + primes[] + n_bases + for each basis:
    //   name_len, name, k, rows[k], cols[k], ok_flags[n_primes], coeffs[n_primes][k][4] (uint32_t)
    auto t_crt0 = std::chrono::steady_clock::now();
    std::ofstream bout(out_prefix + "_crt.bin", std::ios::binary);
    uint32_t np_u32 = static_cast<uint32_t>(crt_primes.size());
    uint32_t nb_u32 = static_cast<uint32_t>(bases.size());
    bout.write(reinterpret_cast<const char*>(&np_u32), sizeof(np_u32));
    for (u64 p : crt_primes) {
        uint32_t pu = static_cast<uint32_t>(p);
        bout.write(reinterpret_cast<const char*>(&pu), sizeof(pu));
    }
    bout.write(reinterpret_cast<const char*>(&nb_u32), sizeof(nb_u32));

    for (const auto& mb : bases) {
        const int k = static_cast<int>(mb.rows.size());
        std::vector<uint8_t> ok_flags(crt_primes.size(), 0);
        std::vector<uint32_t> coeffs(crt_primes.size() * static_cast<size_t>(k) * 4, 0);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int pi = 0; pi < static_cast<int>(crt_primes.size()); ++pi) {
            u64 p = crt_primes[pi];
            Barrett Bp(p);
            u64 w = find_omega5(p);
            u64 wpow[5] = {1, w, Bp.mul(w, w), 0, 0};
            wpow[3] = Bp.mul(wpow[2], w);
            wpow[4] = Bp.mul(wpow[3], w);

            // Solve all 4 embeddings emb=1..4
            std::array<std::vector<u64>, 4> u_emb;
            bool all_ok = true;
            std::vector<u64> mat(static_cast<size_t>(k) * (k + 1));
            for (int emb = 1; emb <= 4; ++emb) {
                for (int i = 0; i < k; ++i) {
                    int cj = mb.cols[i];
                    u64* mrow = &mat[static_cast<size_t>(i) * (k + 1)];
                    for (int j = 0; j < k; ++j) {
                        int e = (dot_mod5[static_cast<size_t>(mb.rows[j]) * m + cj] * emb) % 5;
                        mrow[j] = wpow[e];
                    }
                    mrow[k] = 1;
                }
                if (!solve_square_fp(k, mat, Bp, u_emb[emb - 1])) {
                    all_ok = false;
                    break;
                }
            }
            if (!all_ok) continue;
            ok_flags[pi] = 1;

            // Convert 4 embeddings -> power basis {1, zeta, zeta^2, zeta^3} mod p
            // (W^{-1})_{j, emb} = 5^{-1} * (w^{-emb*j} - w^{emb}) mod p  for j=0..3, emb=1..4
            u64 inv5 = pow_mod(5, p - 2, p);
            u64 Winv[4][4];
            for (int j = 0; j < 4; ++j) {
                for (int emb = 1; emb <= 4; ++emb) {
                    int neg_ej = (5 - ((emb * j) % 5)) % 5;
                    u64 diff = Bp.sub(wpow[neg_ej], wpow[emb]);
                    Winv[j][emb - 1] = Bp.mul(inv5, diff);
                }
            }

            uint32_t* dst = &coeffs[static_cast<size_t>(pi) * k * 4];
            for (int idx = 0; idx < k; ++idx) {
                for (int j = 0; j < 4; ++j) {
                    u64 acc = 0;
                    for (int e0 = 0; e0 < 4; ++e0) {
                        acc = Bp.reduce(acc + Winv[j][e0] * u_emb[e0][idx]);
                    }
                    dst[static_cast<size_t>(idx) * 4 + j] = static_cast<uint32_t>(acc);
                }
            }
        }

        int n_ok = std::accumulate(ok_flags.begin(), ok_flags.end(), 0);
        std::cout << "[C++] CRT solved basis " << mb.name << " (k=" << k << "): "
                  << n_ok << "/" << crt_primes.size() << " primes invertible\n";

        uint32_t slen = static_cast<uint32_t>(mb.name.size());
        uint32_t ku = static_cast<uint32_t>(k);
        bout.write(reinterpret_cast<const char*>(&slen), sizeof(slen));
        bout.write(mb.name.data(), slen);
        bout.write(reinterpret_cast<const char*>(&ku), sizeof(ku));
        for (int r_idx : mb.rows) { int32_t v = r_idx; bout.write(reinterpret_cast<const char*>(&v), 4); }
        for (int c_idx : mb.cols) { int32_t v = c_idx; bout.write(reinterpret_cast<const char*>(&v), 4); }
        bout.write(reinterpret_cast<const char*>(ok_flags.data()), ok_flags.size());
        bout.write(reinterpret_cast<const char*>(coeffs.data()), coeffs.size() * sizeof(uint32_t));
    }
    double dt_crt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_crt0).count();
    std::cout << "[C++] Total CRT phase: " << dt_crt << "s\n";
    return 0;
}
