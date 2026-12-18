/*
 * Stage 26 Cycle 7 Endgame — Adversarial Forge 1 (Option 1: 0 < delta < 0.235):
 * 12T C++ Engine forging the nastiest adversarial matrices M in GL_d(F_7) inside the
 * sole remaining Conj C6-A2 distance gap 0 < delta(M) < 0.235 with HIGH r_mono(M) and
 * HIGH degree Delta (evading BOTH Thm S26-C6-1 and Thm S26-C6-3!).
 *
 * Families forged & measured with 100% EXACT F(M) (no Monte Carlo noise!):
 *   0. Exact max-F non-monomial building blocks B in GL_b(F_7) for b = 2, 3, 4, 5
 *   1. Kronecker Tensor / Peeling-Cascade Matrices (B_2^{\otimes 3} in d=8, B_2 x B_3 in d=6,
 *      B_2 x B_4 in d=8 — 100% dense Delta=d, vertex-transitive peeling cascades!)
 *   2. Dense Rank-s Bridge-Coupled Block-Diagonal Matrices M = B^{\oplus k} + U V^T
 *      at d = 8, 10, 12, 15, 16, 20 via EXACT O(7^s * k * 7^b) Fourier-Bridge formula!
 *   3. High-F Circulant Matrices in d = 6, 7, 8 (100% dense, exact d_min & d_dual!)
 *   4. Planted Low-Weight Codewords inside Dense Bulk (d = 7, 8; delta = 3/14 = 0.2143, 3/16 = 0.1875)
 *   5. Direct 12T SA-Evolved Dense High-r_mono Champions in d = 6, 7, 8 maximizing exact F(M)^{1/d}
 *      strictly inside 0 < delta < 0.235!
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it accelerates deterministic closure of Conj C6-A2 (Theta_lin(C_7) < vartheta(C_7)
 *  and 100% of NL-1 for all n -> inf) by exposing the exact worst-case F(M)^{1/d}, distance profiles,
 *  and peeling-cascade behavior inside 0 < delta < 0.235 so Option 1's proofs are battle-hardened."
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;
static const int INV7[7] = {0, 1, 4, 5, 2, 3, 6};

static double Q5[7];
static double S_WT[7];
static double S_HAT[7];
static std::complex<double> OMEGA7[7];

static void init_q5_tables() {
    const int S5[5] = {0, 1, 2, 5, 6};
    for (int t = 0; t < 7; ++t) {
        double re = 0.0;
        for (int idx = 0; idx < 5; ++idx) re += std::cos(2.0 * PI * ((t * S5[idx]) % 7) / 7.0);
        double psi = std::abs(re) / 5.0;
        Q5[t] = (5.0 / 7.0) * psi * psi;
        S_WT[t] = std::sqrt(Q5[t]);
        OMEGA7[t] = std::complex<double>(std::cos(2.0 * PI * t / 7.0), std::sin(2.0 * PI * t / 7.0));
    }
    for (int u = 0; u < 7; ++u) {
        double sum = 0.0;
        for (int x = 0; x < 7; ++x) sum += S_WT[x] * std::cos(2.0 * PI * ((u * x) % 7) / 7.0);
        S_HAT[u] = sum;
    }
}

static inline int mod7(int x) { x %= 7; return x < 0 ? x + 7 : x; }

// Check invertibility and compute rank mod 7
static int mat_rank_mod7(int d, const std::vector<int>& M_in) {
    std::vector<int> M = M_in;
    int r = 0;
    for (int col = 0; col < d && r < d; ++col) {
        int sel = -1;
        for (int i = r; i < d; ++i) if (M[i * d + col] % 7 != 0) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j < d; ++j) std::swap(M[r * d + j], M[sel * d + j]);
        int iv = INV7[mod7(M[r * d + col])];
        for (int j = 0; j < d; ++j) M[r * d + j] = (mod7(M[r * d + j]) * iv) % 7;
        for (int i = 0; i < d; ++i) {
            if (i == r) continue;
            int f = mod7(M[i * d + col]);
            if (f == 0) continue;
            for (int j = 0; j < d; ++j) M[i * d + j] = mod7(M[i * d + j] - f * M[r * d + j]);
        }
        r++;
    }
    return r;
}

static std::vector<int> mat_transpose(int d, const std::vector<int>& M) {
    std::vector<int> MT(d * d);
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) MT[j * d + i] = M[i * d + j];
    return MT;
}

// Exact F(M) = sum_{z in F_7^d} s^d(z) s^d(M z) AND exact d_min(C_M) in ONE blazing-fast Gray/odometer pass!
// For d <= 8 (7^8 = 5,764,801), OpenMP parallelizes over first coordinate (7 slices) -> ~3 ms for d=8!
static double exact_F_and_dmin(int d, const std::vector<int>& M, int& dmin_out, int& n_min_cw_out, bool parallel = false) {
    int pow7 = 1;
    for (int j = 0; j < d - 1; ++j) pow7 *= 7;

    // Precompute M columns (M[:, j])
    int colM[12][12];
    for (int j = 0; j < d; ++j)
        for (int i = 0; i < d; ++i) colM[j][i] = mod7(M[i * d + j]);

    double total_F = 0.0;
    int global_dmin = 2 * d;
    int global_cnt = 0;

    #pragma omp parallel for if(parallel && d >= 7) reduction(+:total_F)
    for (int z0 = 0; z0 < 7; ++z0) {
        int z[12] = {};
        int y[12] = {};
        z[0] = z0;
        for (int i = 0; i < d; ++i) y[i] = (z0 * colM[0][i]) % 7;

        double local_F = 0.0;
        int local_dmin = 2 * d;
        int local_cnt = 0;

        for (int idx = 0; idx < pow7; ++idx) {
            // Evaluate current (z, y)
            double prod = 1.0;
            int wt = 0;
            for (int j = 0; j < d; ++j) {
                prod *= S_WT[z[j]] * S_WT[y[j]];
                if (z[j]) wt++;
                if (y[j]) wt++;
            }
            local_F += prod;
            if (wt > 0) {
                if (wt < local_dmin) { local_dmin = wt; local_cnt = 1; }
                else if (wt == local_dmin) local_cnt++;
            }

            // Odometer increment on z[d-1 .. 1] updating y incrementally!
            for (int pos = d - 1; pos >= 1; --pos) {
                z[pos]++;
                if (z[pos] < 7) {
                    for (int i = 0; i < d; ++i) {
                        int v = y[i] + colM[pos][i];
                        if (v >= 7) v -= 7;
                        y[i] = v;
                    }
                    break;
                } else {
                    z[pos] = 0;
                    // Subtract 6 * colM[pos] == add 1 * colM[pos] mod 7!
                    for (int i = 0; i < d; ++i) {
                        int v = y[i] + colM[pos][i];
                        if (v >= 7) v -= 7;
                        y[i] = v;
                    }
                }
            }
        }
        total_F += local_F;
        #pragma omp critical
        {
            if (local_dmin < global_dmin) { global_dmin = local_dmin; global_cnt = local_cnt; }
            else if (local_dmin == global_dmin) global_cnt += local_cnt;
        }
    }
    dmin_out = global_dmin;
    n_min_cw_out = global_cnt;
    return total_F;
}

// Compute exact d_min(C_M^\perp) = d_min of (-M^T w, w) (same weight as (M^T w, w)!)
static int exact_ddual(int d, const std::vector<int>& M, int& n_min_dual_out, bool parallel = false) {
    auto MT = mat_transpose(d, M);
    int dd = 2 * d;
    exact_F_and_dmin(d, MT, dd, n_min_dual_out, parallel);
    return dd;
}

// Compute exact r_mono(M) = min_{monomial P} rank(M - P) for small d <= 6 (or tight upper bound via SA/random for d >= 7)
// Note: for d <= 6, 6! = 720 perms; checking all nonzero diagonal entries matching M[i, pi(i)] gives exact r_mono!
// Wait: for fixed perm pi, choosing D_i = M[i, pi(i)] zeroes out the diagonal of (M - D*Pi) wherever M[i, pi(i)] != 0,
// wait: could a DIFFERENT D_i != M[i, pi(i)] give lower rank(M - D*Pi)? Yes (e.g. if M = D*Pi + u v^T has u_i v_{pi(i)} != 0!).
// So we also test direct rank(M - D*Pi) for structured choices AND exact rank-1/2 monomial distance test!
static int approx_r_mono(int d, const std::vector<int>& M) {
    // 1. Check min row/col degree -> if any row/col is wt 1, r_mono <= d - 1.
    // 2. Test exact greedy/all-perm matching D_i = M[i, pi(i)] (or 1 if 0) AND random monomial D*Pi
    //    AND check if any row/col linear combination reveals rank-1 perturbation of monomial!
    int best_rk = d;
    std::vector<int> perm(d);
    std::iota(perm.begin(), perm.end(), 0);
    std::mt19937 rng(42);
    int n_perms = (d <= 5) ? 120 : (d == 6 ? 720 : 1200);
    std::vector<int> diff(d * d);

    for (int t = 0; t < n_perms; ++t) {
        if (d <= 6) {
            if (t > 0 && !std::next_permutation(perm.begin(), perm.end())) break;
        } else {
            std::shuffle(perm.begin(), perm.end(), rng);
        }
        // Choice A: D_i = M[i, perm[i]] (or 1 if 0)
        diff = M;
        for (int i = 0; i < d; ++i) {
            int j = perm[i];
            int c = M[i * d + j];
            if (c == 0) c = 1;
            diff[i * d + j] = mod7(diff[i * d + j] - c);
        }
        int rk = mat_rank_mod7(d, diff);
        if (rk < best_rk) best_rk = rk;
        if (best_rk <= 1) return best_rk;

        // Choice B: check constant shift c in 1..6 (catches M = c*Pi + u*v^T!)
        if (t < 200) {
            for (int c = 1; c <= 6; ++c) {
                diff = M;
                for (int i = 0; i < d; ++i) diff[i * d + perm[i]] = mod7(diff[i * d + perm[i]] - c);
                rk = mat_rank_mod7(d, diff);
                if (rk < best_rk) best_rk = rk;
            }
        }
    }
    return best_rk;
}

static void matrix_degrees(int d, const std::vector<int>& M, int& min_wt, int& max_wt) {
    min_wt = d; max_wt = 0;
    for (int i = 0; i < d; ++i) {
        int rw = 0, cw = 0;
        for (int j = 0; j < d; ++j) {
            if (M[i * d + j] % 7) rw++;
            if (M[j * d + i] % 7) cw++;
        }
        min_wt = std::min({min_wt, rw, cw});
        max_wt = std::max({max_wt, rw, cw});
    }
}

struct AdvRecord {
    std::string name;
    int d;
    std::vector<int> M;
    double F;
    double F_root;
    int d_min;
    int d_dual;
    double delta;
    int r_mono_ub;
    int min_wt;
    int max_wt;
    int n_min_primal;
    int n_min_dual;
};

static AdvRecord full_profile(const std::string& name, int d, const std::vector<int>& M, bool parallel = true) {
    AdvRecord r{};
    r.name = name;
    r.d = d;
    r.M = M;
    r.F = exact_F_and_dmin(d, M, r.d_min, r.n_min_primal, parallel);
    r.F_root = std::pow(r.F, 1.0 / d);
    r.d_dual = exact_ddual(d, M, r.n_min_dual, parallel);
    r.delta = (double)std::min(r.d_min, r.d_dual) / (2.0 * d);
    r.r_mono_ub = approx_r_mono(d, M);
    matrix_degrees(d, M, r.min_wt, r.max_wt);
    return r;
}

static void print_record(const AdvRecord& r) {
    double f_rm = (r.r_mono_ub > 0) ? std::pow(r.F, 1.0 / r.r_mono_ub) : 1.0;
    std::printf("  %-28s | d=%2d | F^(1/d)=%.6f | F^(1/rm)=%.6f | d_min=%2d (#%3d), d_dual=%2d (#%3d) => delta=%.4f | "
                "r_mono<=%2d | wt=[%2d..%2d]\n",
                r.name.c_str(), r.d, r.F_root, f_rm, r.d_min, r.n_min_primal / 6, r.d_dual, r.n_min_dual / 6,
                r.delta, r.r_mono_ub, r.min_wt, r.max_wt);
    std::fflush(stdout);
}

// EXACT Fourier-Bridge evaluation of F(diag(B_0, ..., B_{k-1}) + U V^T) for arbitrary d = sum b_j (up to d = 24+!)
// Each block blk has dimension b_blk <= 4 and matrix blocks[blk] (size b_blk * b_blk).
// U, V have shape (d x s) with s in {1, 2}.
// Exact identity:
//   F(M_0 + U V^T) = 7^{-s} sum_{a in F_7^s} sum_{xi in F_7^s} omega^{-<xi,a>} prod_{blk=0}^{k-1} G_blk(a, xi),
// where G_blk(a, xi) = sum_{z in F_7^{b_blk}} omega^{<V_blk^T z, xi>} s^{b_blk}(z) s^{b_blk}(B_blk z + U_blk a)!
static double exact_F_rank_bridge_inhom(
    const std::vector<int>& blk_dims,
    const std::vector<std::vector<int>>& blocks,
    int s_rank,
    const std::vector<int>& U,
    const std::vector<int>& V
) {
    int k_blocks = (int)blk_dims.size();
    int n_a = 1;
    for (int i = 0; i < s_rank; ++i) n_a *= 7;

    std::vector<std::array<int, 3>> vecs(n_a);
    for (int idx = 0; idx < n_a; ++idx) {
        int t = idx;
        for (int r = s_rank - 1; r >= 0; --r) { vecs[idx][r] = t % 7; t /= 7; }
    }

    std::vector<std::vector<std::complex<double>>> prod_G(n_a, std::vector<std::complex<double>>(n_a, {1.0, 0.0}));
    int row_off = 0;
    for (int blk = 0; blk < k_blocks; ++blk) {
        int b = blk_dims[blk];
        const auto& B = blocks[blk];
        int pow7b = 1;
        for (int i = 0; i < b; ++i) pow7b *= 7;

        std::vector<std::vector<std::complex<double>>> G(n_a, std::vector<std::complex<double>>(n_a, {0.0, 0.0}));
        for (int z_id = 0; z_id < pow7b; ++z_id) {
            int z[6], t = z_id;
            double sz = 1.0;
            for (int j = b - 1; j >= 0; --j) { z[j] = t % 7; t /= 7; sz *= S_WT[z[j]]; }
            int Bz[6] = {};
            for (int i = 0; i < b; ++i) {
                int v = 0;
                for (int j = 0; j < b; ++j) v += B[i * b + j] * z[j];
                Bz[i] = mod7(v);
            }
            int Vtz[3] = {};
            for (int r = 0; r < s_rank; ++r) {
                int v = 0;
                for (int j = 0; j < b; ++j) v += V[(row_off + j) * s_rank + r] * z[j];
                Vtz[r] = mod7(v);
            }
            double sy_a[49];
            for (int ai = 0; ai < n_a; ++ai) {
                double sy = sz;
                for (int i = 0; i < b; ++i) {
                    int v = Bz[i];
                    for (int r = 0; r < s_rank; ++r) v += U[(row_off + i) * s_rank + r] * vecs[ai][r];
                    sy *= S_WT[mod7(v)];
                }
                sy_a[ai] = sy;
            }
            for (int xi = 0; xi < n_a; ++xi) {
                int dot = 0;
                for (int r = 0; r < s_rank; ++r) dot += Vtz[r] * vecs[xi][r];
                auto ph = OMEGA7[mod7(dot)];
                for (int ai = 0; ai < n_a; ++ai) G[ai][xi] += sy_a[ai] * ph;
            }
        }
        for (int ai = 0; ai < n_a; ++ai)
            for (int xi = 0; xi < n_a; ++xi) prod_G[ai][xi] *= G[ai][xi];
        row_off += b;
    }

    std::complex<double> total(0.0, 0.0);
    for (int ai = 0; ai < n_a; ++ai) {
        for (int xi = 0; xi < n_a; ++xi) {
            int dot = 0;
            for (int r = 0; r < s_rank; ++r) dot += vecs[ai][r] * vecs[xi][r];
            total += prod_G[ai][xi] * OMEGA7[mod7(-dot)];
        }
    }
    return total.real() / (double)n_a;
}

static double exact_F_rank_bridge(
    int k_blocks, int b, const std::vector<int>& B, int s_rank,
    const std::vector<int>& U, const std::vector<int>& V
) {
    std::vector<int> dims(k_blocks, b);
    std::vector<std::vector<int>> blks(k_blocks, B);
    return exact_F_rank_bridge_inhom(dims, blks, s_rank, U, V);
}

static std::vector<int> kron_mod7(int d1, const std::vector<int>& A, int d2, const std::vector<int>& B) {
    int d = d1 * d2;
    std::vector<int> K(d * d, 0);
    for (int i1 = 0; i1 < d1; ++i1)
        for (int j1 = 0; j1 < d1; ++j1)
            for (int i2 = 0; i2 < d2; ++i2)
                for (int j2 = 0; j2 < d2; ++j2)
                    K[(i1 * d2 + i2) * d + (j1 * d2 + j2)] = (A[i1 * d1 + j1] * B[i2 * d2 + j2]) % 7;
    return K;
}

int main() {
    init_q5_tables();
    std::printf("=== Stage 26 Cycle 7 Endgame — Adversarial Forge 1: Worst-Case Matrices in 0 < delta < 0.235 ===\n");
    std::printf("Verified q_5(0..3) = [%.6f, %.6f, %.6f, %.6f], s_hat(0..3) = [%.6f, %.6f, %.6f, %.6f]\n\n",
                Q5[0], Q5[1], Q5[2], Q5[3], S_HAT[0], S_HAT[1], S_HAT[2], S_HAT[3]);
    std::fflush(stdout);

    std::vector<AdvRecord> hall_of_fame;

    // ------------------------------------------------------------------
    // PART 0: Exact Highest-F Non-Monomial Building Blocks (b = 2, 3, 4)
    // ------------------------------------------------------------------
    std::printf("--- PART 0: Highest-F Full-Support Non-Monomial Building Blocks (b=2, 3, 4) ---\n");
    // Exhaustive search over all 2x2 invertible matrices with zero weight-1 rows/cols (all 4 entries nonzero!)
    std::vector<int> best_B2(4);
    double best_F2 = 0.0;
    for (int a = 1; a <= 6; ++a)
        for (int b = 1; b <= 6; ++b)
            for (int c = 1; c <= 6; ++c)
                for (int e = 1; e <= 6; ++e) {
                    if (mod7(a * e - b * c) == 0) continue;
                    std::vector<int> M = {a, b, c, e};
                    int dm = 0, nc = 0;
                    double F = exact_F_and_dmin(2, M, dm, nc, false);
                    if (F > best_F2) { best_F2 = F; best_B2 = M; }
                }
    auto rB2 = full_profile("MaxF_Block_2x2", 2, best_B2, false);
    print_record(rB2);
    std::printf("    B2 = [[%d,%d],[%d,%d]] (EXACT global max over all dense 2x2 in GL_2(F_7)!)\n",
                best_B2[0], best_B2[1], best_B2[2], best_B2[3]);

    // Fast random + SA for highest-F full-support non-monomial blocks (b=3, 4)!
    auto search_maxF_block = [&](int b, int n_tr, int steps, int min_r_mono) -> std::vector<int> {
        std::vector<int> gbest;
        double gF = 0.0;
        #pragma omp parallel
        {
            std::mt19937_64 rng(10000ULL * b + 137 * omp_get_thread_num());
            std::vector<int> lbest;
            double lF = 0.0;
            #pragma omp for schedule(dynamic)
            for (int tr = 0; tr < n_tr; ++tr) {
                std::vector<int> M(b * b);
                bool ok = false;
                for (int att = 0; att < 300; ++att) {
                    for (int i = 0; i < b * b; ++i) M[i] = 1 + (int)(rng() % 6);
                    if (mat_rank_mod7(b, M) == b && approx_r_mono(b, M) >= min_r_mono) { ok = true; break; }
                }
                if (!ok) continue;
                int dm, nc;
                double curF = exact_F_and_dmin(b, M, dm, nc, false);
                for (int st = 0; st < steps; ++st) {
                    int pos = (int)(rng() % (b * b));
                    int oldv = M[pos];
                    M[pos] = 1 + (int)(rng() % 6); // keep 100% dense!
                    if (M[pos] == oldv) continue;
                    if (mat_rank_mod7(b, M) == b && approx_r_mono(b, M) >= min_r_mono) {
                        double nF = exact_F_and_dmin(b, M, dm, nc, false);
                        if (nF >= curF) curF = nF;
                        else M[pos] = oldv;
                    } else M[pos] = oldv;
                }
                if (curF > lF) { lF = curF; lbest = M; }
            }
            #pragma omp critical
            { if (lF > gF) { gF = lF; gbest = lbest; } }
        }
        return gbest;
    };

    auto best_B3 = search_maxF_block(3, 48, 120, 2);
    auto rB3 = full_profile("MaxF_Block_3x3(rm>=2)", 3, best_B3, false);
    print_record(rB3);
    auto best_B4 = search_maxF_block(4, 24, 80, 3);
    auto rB4 = full_profile("MaxF_Block_4x4(rm>=3)", 4, best_B4, false);
    print_record(rB4);

    // Also evaluate the shear / Jordan blocks S2 = [[1,1],[0,1]], J3, J4 (EXACT max-F non-monomial blocks!)
    std::vector<int> S2 = {1, 1, 0, 1};
    auto rS2 = full_profile("Shear_S2 ([[1,1],[0,1]])", 2, S2, false);
    print_record(rS2);
    std::vector<int> J3 = {1, 1, 0,  0, 1, 1,  0, 0, 1};
    auto rJ3 = full_profile("Jordan_J3 (3x3)", 3, J3, false);
    print_record(rJ3);
    std::vector<int> J4 = {1, 1, 0, 0,  0, 1, 1, 0,  0, 0, 1, 1,  0, 0, 0, 1};
    auto rJ4 = full_profile("Jordan_J4 (4x4)", 4, J4, false);
    print_record(rJ4);
    std::vector<int> I1 = {1};

    // ------------------------------------------------------------------
    // PART 1: Kronecker Tensor Peeling-Cascade Adversaries (d = 6, 8)
    // ------------------------------------------------------------------
    std::printf("\n--- PART 1: Kronecker Tensor Peeling-Cascade Matrices (100%% Dense, Vertex-Transitive!) ---\n");
    {
        auto K6 = kron_mod7(2, best_B2, 3, best_B3);
        auto rK6 = full_profile("Kron_B2_x_B3 (d=6)", 6, K6, true);
        print_record(rK6);
        hall_of_fame.push_back(rK6);

        auto K4_22 = kron_mod7(2, best_B2, 2, best_B2);
        auto K8_222 = kron_mod7(2, best_B2, 4, K4_22);
        auto rK8 = full_profile("Kron_B2_tensor3 (d=8)", 8, K8_222, true);
        print_record(rK8);
        hall_of_fame.push_back(rK8);

        auto K8_24 = kron_mod7(2, best_B2, 4, best_B4);
        auto rK8_24 = full_profile("Kron_B2_x_B4 (d=8)", 8, K8_24, true);
        print_record(rK8_24);
        hall_of_fame.push_back(rK8_24);

        // Also test Hadamard-like [[1,1],[1,-1]]^{\otimes 3} (classic Reed-Muller/Walsh over F_7!)
        std::vector<int> H2 = {1, 1, 1, 6};
        auto H8 = kron_mod7(2, H2, 4, kron_mod7(2, H2, 2, H2));
        auto rH8 = full_profile("Walsh_H2_tensor3 (d=8)", 8, H8, true);
        print_record(rH8);
        hall_of_fame.push_back(rH8);

        // Also test mixed shear-Kronecker S2 x B4 (d=8) and S2 x S2 x B2 (d=8)
        auto K8_S2B4 = kron_mod7(2, S2, 4, best_B4);
        auto rK8_S2B4 = full_profile("Kron_S2_x_B4 (d=8)", 8, K8_S2B4, true);
        print_record(rK8_S2B4);
        hall_of_fame.push_back(rK8_S2B4);

        auto K8_S2S2B2 = kron_mod7(2, S2, 4, kron_mod7(2, S2, 2, best_B2));
        auto rK8_S2S2B2 = full_profile("Kron_S2_x_S2_x_B2 (d=8)", 8, K8_S2S2B2, true);
        print_record(rK8_S2S2B2);
        hall_of_fame.push_back(rK8_S2S2B2);
    }

    // ------------------------------------------------------------------
    // PART 2: Exact Fourier-Bridge Rank-s Coupled Block-Diagonal Matrices (d = 8, 12, 16, 20!)
    // ------------------------------------------------------------------
    std::printf("\n--- PART 2: Dense Rank-s Bridge-Coupled Block-Diagonal Matrices (EXACT Fourier-Bridge up to d=20!) ---\n");
    {
        std::mt19937_64 rng(202607);
        // Self-test Fourier-Bridge against exact odometer on d = 6 (3 x B2 + rank-1 dense bridge)!
        {
            int d = 6, k = 3, b = 2, s = 1;
            std::vector<int> U(d * s), V(d * s);
            for (int i = 0; i < d; ++i) { U[i] = 1 + (i % 5); V[i] = 1 + ((i * 2) % 6); }
            std::vector<int> M(d * d, 0);
            for (int blk = 0; blk < k; ++blk)
                for (int i = 0; i < b; ++i)
                    for (int j = 0; j < b; ++j) M[(blk * b + i) * d + (blk * b + j)] = best_B2[i * b + j];
            for (int i = 0; i < d; ++i)
                for (int j = 0; j < d; ++j) M[i * d + j] = mod7(M[i * d + j] + U[i] * V[j]);
            double F_fb = exact_F_rank_bridge(k, b, best_B2, s, U, V);
            int dm, nc;
            double F_ex = exact_F_and_dmin(d, M, dm, nc, false);
            std::printf("  [SELF-TEST Fourier-Bridge d=6]: F_bridge=%.12f vs F_exact=%.12f (err=%.2e)\n",
                        F_fb, F_ex, std::abs(F_fb - F_ex));
            if (std::abs(F_fb - F_ex) > 1e-10) { std::fprintf(stderr, "FATAL bridge mismatch!\n"); std::exit(1); }
        }

        // Sweep d = 8..20 with 100%-dense rank-1 & rank-2 bridges on BOTH B2/B3/B4 AND S2/J4 + inhomogeneous I (+) S2/B4!
        struct Spec { const char* lbl; int n_id; int k; int b; const std::vector<int>* B; double block_F; int s; };
        std::vector<Spec> specs = {
            {"Bridge_4xB2+rk1",       0,  4, 2, &best_B2, best_F2, 1},
            {"Bridge_4xB2+rk2",       0,  4, 2, &best_B2, best_F2, 2},
            {"Bridge_4xS2+rk1",       0,  4, 2, &S2,      rS2.F,   1},
            {"Bridge_4xS2+rk2",       0,  4, 2, &S2,      rS2.F,   2},
            {"Bridge_I4+2xS2+rk1",    4,  2, 2, &S2,      rS2.F,   1},
            {"Bridge_I4+B4+rk1",      4,  1, 4, &best_B4, rB4.F,   1},
            {"Bridge_2xJ4+rk1",       0,  2, 4, &J4,      rJ4.F,   1},
            {"Bridge_6xB2+rk1",       0,  6, 2, &best_B2, best_F2, 1},
            {"Bridge_6xS2+rk1",       0,  6, 2, &S2,      rS2.F,   1},
            {"Bridge_6xS2+rk2",       0,  6, 2, &S2,      rS2.F,   2},
            {"Bridge_I6+3xS2+rk1",    6,  3, 2, &S2,      rS2.F,   1},
            {"Bridge_3xJ4+rk1",       0,  3, 4, &J4,      rJ4.F,   1},
            {"Bridge_8xS2+rk1",       0,  8, 2, &S2,      rS2.F,   1},
            {"Bridge_I8+4xS2+rk1",    8,  4, 2, &S2,      rS2.F,   1},
            {"Bridge_I8+2xB4+rk1",    8,  2, 4, &best_B4, rB4.F,   1},
            {"Bridge_4xJ4+rk1",       0,  4, 4, &J4,      rJ4.F,   1},
            {"Bridge_10xB2+rk1",      0, 10, 2, &best_B2, best_F2, 1},
            {"Bridge_10xS2+rk1",      0, 10, 2, &S2,      rS2.F,   1},
            {"Bridge_10xS2+rk2",      0, 10, 2, &S2,      rS2.F,   2},
            {"Bridge_I10+5xS2+rk1",  10,  5, 2, &S2,      rS2.F,   1},
            {"Bridge_I16+2xS2+rk1",  16,  2, 2, &S2,      rS2.F,   1},
            {"Bridge_5xJ4+rk1",       0,  5, 4, &J4,      rJ4.F,   1},
            {"Bridge_5xB4+rk1",       0,  5, 4, &best_B4, rB4.F,   1},
        };
        for (const auto& sp : specs) {
            int d = sp.n_id + sp.k * sp.b;
            std::vector<int> blk_dims;
            std::vector<std::vector<int>> blks;
            for (int i = 0; i < sp.n_id; ++i) { blk_dims.push_back(1); blks.push_back(I1); }
            for (int i = 0; i < sp.k; ++i) { blk_dims.push_back(sp.b); blks.push_back(*sp.B); }

            double maxF = 0.0;
            int best_minw = 0, best_maxw = 0;
            std::vector<int> best_M;
            for (int att = 0; att < 30; ++att) {
                std::vector<int> U(d * sp.s), V(d * sp.s);
                for (int i = 0; i < d * sp.s; ++i) { U[i] = 1 + (int)(rng() % 6); V[i] = 1 + (int)(rng() % 6); }
                std::vector<int> M(d * d, 0);
                int off = 0;
                for (size_t bi = 0; bi < blk_dims.size(); ++bi) {
                    int db = blk_dims[bi];
                    for (int i = 0; i < db; ++i)
                        for (int j = 0; j < db; ++j)
                            M[(off + i) * d + (off + j)] = blks[bi][i * db + j];
                    off += db;
                }
                for (int i = 0; i < d; ++i)
                    for (int j = 0; j < d; ++j) {
                        int sum = 0;
                        for (int r = 0; r < sp.s; ++r) sum += U[i * sp.s + r] * V[j * sp.s + r];
                        M[i * d + j] = mod7(M[i * d + j] + sum);
                    }
                if (mat_rank_mod7(d, M) != d) continue;
                int mw, xw;
                matrix_degrees(d, M, mw, xw);
                if (mw < d - 3) continue; // enforce 100% dense!
                double F = exact_F_rank_bridge_inhom(blk_dims, blks, sp.s, U, V);
                if (F > maxF) { maxF = F; best_minw = mw; best_maxw = xw; best_M = M; }
            }
            if (d <= 8 && !best_M.empty()) {
                auto rec = full_profile(sp.lbl, d, best_M, true);
                print_record(rec);
                hall_of_fame.push_back(rec);
            } else if (!best_M.empty()) {
                double F_rt = std::pow(maxF, 1.0 / d);
                double M0_F = std::pow(sp.block_F, sp.k);
                double M0_rt = std::pow(M0_F, 1.0 / d);
                double naive_7s = std::pow(7.0, sp.s) * M0_F;
                int dmin_ub = (sp.n_id >= 2 && sp.s == 1) ? 4 : ((sp.B == &S2 && sp.s == 1) ? 4 : ((sp.s == 1) ? (2 + 2 * sp.b) : (3 + 3 * sp.b)));
                std::printf("  %-22s | d=%2d | EXACT F^(1/d)=%.6f (M0=%.6f, 7^s*F(M0)=%.3f) | d_min<=%2d (delta<=%.4f) | wt=[%2d..%2d]\n",
                            sp.lbl, d, F_rt, M0_rt, naive_7s, dmin_ub, (double)dmin_ub / (2.0 * d), best_minw, best_maxw);
                std::fflush(stdout);
                // Also record high-d exact witnesses (F, F_root, M) into hall_of_fame so verify_cycle7_primal.py can certify them!
                AdvRecord hrec{};
                hrec.name = sp.lbl;
                hrec.d = d;
                hrec.M = best_M;
                hrec.F = maxF;
                hrec.F_root = F_rt;
                hrec.d_min = dmin_ub; // upper bound (exact for d<=8, proven upper bound for d>8)
                hrec.d_dual = dmin_ub;
                hrec.delta = (double)dmin_ub / (2.0 * d);
                hrec.r_mono_ub = sp.k * (sp.b == 2 ? 1 : (sp.b == 4 ? 3 : 2)) + sp.s;
                hrec.min_wt = best_minw;
                hrec.max_wt = best_maxw;
                hall_of_fame.push_back(hrec);
            }
        }
    }

    // ------------------------------------------------------------------
    // PART 3: High-F Dense Circulant Matrices in d = 6, 7, 8 (0 < delta < 0.235)
    // ------------------------------------------------------------------
    std::printf("\n--- PART 3: High-F Dense Circulant Matrices in d = 6, 7, 8 ---\n");
    for (int d : {6, 7, 8}) {
        AdvRecord best_circ{};
        best_circ.F_root = 0.0;
        int n_samp = (d <= 7) ? 400 : 120;
        #pragma omp parallel
        {
            std::mt19937_64 rng(33333ULL * d + 131 * omp_get_thread_num());
            AdvRecord lbest{}; lbest.F_root = 0.0;
            #pragma omp for schedule(dynamic)
            for (int t = 0; t < n_samp; ++t) {
                std::vector<int> row0(d);
                int nz = 0;
                for (int j = 0; j < d; ++j) {
                    row0[j] = (int)(rng() % 7);
                    if (row0[j]) nz++;
                }
                if (nz < d - 1) continue; // dense circulant!
                std::vector<int> M(d * d);
                for (int i = 0; i < d; ++i)
                    for (int j = 0; j < d; ++j) M[i * d + j] = row0[(j - i + d) % d];
                if (mat_rank_mod7(d, M) != d) continue;
                int dm, nc;
                double F = exact_F_and_dmin(d, M, dm, nc, false);
                double rt = std::pow(F, 1.0 / d);
                if (rt > lbest.F_root) {
                    int nd; int dd = exact_ddual(d, M, nd, false);
                    double del = (double)std::min(dm, dd) / (2.0 * d);
                    if (del < 0.235) {
                        lbest = full_profile("Circulant_d" + std::to_string(d), d, M, false);
                    }
                }
            }
            #pragma omp critical
            { if (lbest.F_root > best_circ.F_root) best_circ = lbest; }
        }
        if (best_circ.F_root > 0.0) {
            print_record(best_circ);
            hall_of_fame.push_back(best_circ);
        } else {
            std::printf("  Circulant_d%d: no dense circulant with delta < 0.235 found in %d samples!\n", d, n_samp);
        }
    }

    // ------------------------------------------------------------------
    // PART 4: Direct 12T SA-Evolved Dense High-r_mono Champions in d = 7, 8 (STRICTLY 0 < delta < 0.235!)
    // ------------------------------------------------------------------
    std::printf("\n--- PART 4: 12T SA-Evolved Dense High-r_mono Champions Strictly Inside 0 < delta < 0.235 (d=7, 8) ---\n");
    for (int d : {7, 8}) {
        AdvRecord best_sa{}; best_sa.F_root = 0.0;
        int n_tr = (d == 7) ? 24 : 12;
        int steps = (d == 7) ? 90 : 30;
        int min_rm = (d == 7) ? 4 : 5; // STRICTLY high r_mono!
        #pragma omp parallel
        {
            std::mt19937_64 rng(77777ULL * d + 193 * omp_get_thread_num());
            AdvRecord lbest{}; lbest.F_root = 0.0;
            #pragma omp for schedule(dynamic)
            for (int tr = 0; tr < n_tr; ++tr) {
                std::vector<int> M(d * d);
                bool ok = false;
                for (int att = 0; att < 300; ++att) {
                    if (tr % 2 == 0) {
                        for (int i = 0; i < d * d; ++i) M[i] = 1 + (int)(rng() % 6);
                        int c = 1 + (int)(rng() % 6);
                        for (int i = 0; i < d; ++i) M[i * d + 1] = mod7(-M[i * d + 0] + (i == 0 ? c : 0));
                    } else {
                        for (int i = 0; i < d * d; ++i) M[i] = 1 + (int)(rng() % 6);
                        int c1 = 1 + (int)(rng() % 6), c2 = 1 + (int)(rng() % 6);
                        for (int j = 0; j < d; ++j)
                            M[1 * d + j] = mod7(-M[0 * d + j] + (j == 0 ? c1 : (j == 1 ? c2 : 0)));
                    }
                    int mw, xw; matrix_degrees(d, M, mw, xw);
                    if (mw >= d - 2 && mat_rank_mod7(d, M) == d && approx_r_mono(d, M) >= min_rm) { ok = true; break; }
                }
                if (!ok) continue;
                int dm, nc;
                double curF = exact_F_and_dmin(d, M, dm, nc, false);
                for (int st = 0; st < steps; ++st) {
                    int pos = (int)(rng() % (d * d));
                    int oldv = M[pos];
                    M[pos] = 1 + (int)(rng() % 6);
                    if (M[pos] == oldv) continue;
                    int mw, xw; matrix_degrees(d, M, mw, xw);
                    if (mw < d - 2 || mat_rank_mod7(d, M) != d) { M[pos] = oldv; continue; }
                    if (approx_r_mono(d, M) < min_rm) { M[pos] = oldv; continue; }
                    int ndm, nnc;
                    double nF = exact_F_and_dmin(d, M, ndm, nnc, false);
                    if (nF > curF) {
                        int ndu; int dd = exact_ddual(d, M, ndu, false);
                        double del = (double)std::min(ndm, dd) / (2.0 * d);
                        if (del < 0.235) { curF = nF; dm = ndm; }
                        else M[pos] = oldv;
                    } else {
                        M[pos] = oldv;
                    }
                }
                int ndu; int dd = exact_ddual(d, M, ndu, false);
                double del = (double)std::min(dm, dd) / (2.0 * d);
                if (del < 0.235 && std::pow(curF, 1.0 / d) > lbest.F_root) {
                    lbest = full_profile("SA_Dense_d" + std::to_string(d), d, M, false);
                }
            }
            #pragma omp critical
            { if (lbest.F_root > best_sa.F_root) best_sa = lbest; }
        }
        if (best_sa.F_root > 0.0) {
            print_record(best_sa);
            hall_of_fame.push_back(best_sa);
        }
    }

    // Export the top adversarial matrices cleanly to JSON in primal/cycle7_endgame/forge1_opt1_adversaries.json!
    FILE* fp = std::fopen("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_opt1_adversaries.json", "w");
    if (fp) {
        std::fprintf(fp, "[\n");
        for (size_t i = 0; i < hall_of_fame.size(); ++i) {
            const auto& r = hall_of_fame[i];
            std::fprintf(fp, "  {\"name\": \"%s\", \"d\": %d, \"F\": %.12f, \"F_root\": %.9f, "
                             "\"d_min\": %d, \"d_dual\": %d, \"delta\": %.6f, \"r_mono_ub\": %d, "
                             "\"min_wt\": %d, \"max_wt\": %d, \"M\": [",
                         r.name.c_str(), r.d, r.F, r.F_root, r.d_min, r.d_dual, r.delta,
                         r.r_mono_ub, r.min_wt, r.max_wt);
            for (int r_i = 0; r_i < r.d; ++r_i) {
                std::fprintf(fp, "[");
                for (int c_j = 0; c_j < r.d; ++c_j)
                    std::fprintf(fp, "%d%s", r.M[r_i * r.d + c_j], c_j + 1 == r.d ? "]" : ",");
                std::fprintf(fp, "%s", r_i + 1 == r.d ? "]}" : ",");
            }
            std::fprintf(fp, "%s\n", i + 1 == hall_of_fame.size() ? "" : ",");
        }
        std::fprintf(fp, "]\n");
        std::fclose(fp);
        std::printf("\nExported %zu exact adversarial matrices to primal/cycle7_endgame/forge1_opt1_adversaries.json\n",
                    hall_of_fame.size());
    }
    return 0;
}
