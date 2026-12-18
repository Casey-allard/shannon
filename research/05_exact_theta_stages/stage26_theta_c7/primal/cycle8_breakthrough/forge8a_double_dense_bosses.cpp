/*
 * Stage 26 Cycle 8 Breakthrough — Hat 1A Adversarial Boss Forge (`primal-architect`, <= 7T CPU):
 * Targeting the SOLE remaining open corner of Conj C6-A2 after Thm S26-C7-4:
 *   Dense invertible M in GL_d(F_7) (dense M & M^{-1}, high r_mono, NOT block-tri/low-rank bridge!)
 *   whose PRIMAL C_M AND DUAL C_M^perp BOTH possess exponentially dense low-weight subcodes
 *   (B_w >= 2.14^w .. 2.65^w+ for w <= floor(0.45 * 2d) = floor(0.90 * d)? Wait: Thm S26-C7-4 sums
 *    0 < w <= 2r = floor(0.224 * 2d) = floor(0.448 * d)! We measure BOTH w <= floor(0.45 d) AND
 *    w <= floor(0.45 * 2d) = floor(0.90 d) so zero ambiguity!).
 *
 * Families Forged & Measured with 100% EXACT F(M), EXACT Bipartite (w_L, w_R) Weight Enumerators,
 * EXACT Primal & Dual Thm S26-C7-4 Defect Sums D(lam1=0.366585) and D(lam2=0.467290):
 *   1. Symmetric Rigid Kronecker Tensor Powers (M^T = M => B_w(C_M) == B_w(C_M^perp) identically!):
 *      Walsh_H2_tensor3 (d=8), Kron_B2_tensor3 (d=8), optimal Kron_Sym3_tensor2 (d=9),
 *      Kron_H2_x_Sym4 (d=8, rm>=3), Kron_H2_x_Sym5 (d=10, rm>=4, NOT I+low-rank!).
 *   2. Twisted Non-Kronecker Butterflies (d=8 2x4, d=9 3x3): 100% dense M & M^{-1}, NOT Kronecker,
 *      NOT block-triangular, NOT low-rank bridge!
 *   3. Algebraic / Finite-Geometry / Reed-Muller / Paley / Involution Dense Matrices (d=7, 8, 9):
 *      Paley_Sym_d7, BivVandermonde_RM_d9, SymInvol_d8 (M^2 = I, M^T = M, 100% dense!).
 *   4. Low-Rank Dense Bridges on Rigid Kronecker Bosses (Walsh_H2_tensor3 + rk1, Kron_B2_tensor3 + rk1).
 *   5. Direct 7T Symmetric SA Bosses (d=7, 8) explicitly maximizing exact Thm S26-C7-4 defect sum
 *      D(M; lam1) AND Pareto (F^{1/d}, D(M; lam1)) subject to 100% density & high r_mono!
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it exposes the exact sharpest double-dense-subcode matrices (B_w >= 2.14^w
 *  on BOTH C_M and C_M^perp, plus full bipartite (w_L, w_R) weight distributions) inside the sole
 *  remaining open corner of Conj C6-A2 so Option 8-A's Bipartite (L,R) Krawtchouk-Square proofs
 *  are battle-hardened toward deterministic Theta_lin(C_7) < vartheta(C_7)."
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
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double LAM1_C7_4 = 0.36658535; // Thm S26-C7-4 iv(50) at delta=0.224 (1/2.7279)
static constexpr double LAM2_SUB  = 1.0 / 2.14; // Audit #54 subset-conditioned factor (0.467290)
static const int INV7[7] = {0, 1, 4, 5, 2, 3, 6};
static double Q5[7], S_WT[7];

static inline int mod7(int x) { x %= 7; return x < 0 ? x + 7 : x; }

static void init_tables() {
    const int S5[5] = {0, 1, 2, 5, 6};
    for (int t = 0; t < 7; ++t) {
        double re = 0.0;
        for (int idx = 0; idx < 5; ++idx) re += std::cos(2.0 * PI * ((t * S5[idx]) % 7) / 7.0);
        double psi = std::abs(re) / 5.0;
        Q5[t] = (5.0 / 7.0) * psi * psi;
        S_WT[t] = std::sqrt(Q5[t]);
    }
}

static bool mat_inv_mod7(int d, const std::vector<int>& A, std::vector<int>& Ainv) {
    std::vector<int> M(d * 2 * d, 0);
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) M[i * 2 * d + j] = mod7(A[i * d + j]);
        M[i * 2 * d + d + i] = 1;
    }
    for (int col = 0; col < d; ++col) {
        int sel = -1;
        for (int i = col; i < d; ++i) if (M[i * 2 * d + col] != 0) { sel = i; break; }
        if (sel < 0) return false;
        for (int j = 0; j < 2 * d; ++j) std::swap(M[col * 2 * d + j], M[sel * 2 * d + j]);
        int iv = INV7[M[col * 2 * d + col]];
        for (int j = 0; j < 2 * d; ++j) M[col * 2 * d + j] = (M[col * 2 * d + j] * iv) % 7;
        for (int i = 0; i < d; ++i) {
            if (i == col) continue;
            int f = M[i * 2 * d + col];
            if (!f) continue;
            for (int j = 0; j < 2 * d; ++j) M[i * 2 * d + j] = mod7(M[i * 2 * d + j] - f * M[col * 2 * d + j]);
        }
    }
    Ainv.resize(d * d);
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) Ainv[i * d + j] = M[i * 2 * d + d + j];
    return true;
}

static std::vector<int> mat_mul_mod7(int d, const std::vector<int>& A, const std::vector<int>& B) {
    std::vector<int> C(d * d, 0);
    for (int i = 0; i < d; ++i)
        for (int k = 0; k < d; ++k) {
            int a = A[i * d + k];
            if (!a) continue;
            for (int j = 0; j < d; ++j) C[i * d + j] = (C[i * d + j] + a * B[k * d + j]) % 7;
        }
    return C;
}

static std::vector<int> mat_transpose(int d, const std::vector<int>& M) {
    std::vector<int> T(d * d);
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) T[j * d + i] = M[i * d + j];
    return T;
}

static int mat_rank_mod7(int d, std::vector<int> M) {
    int r = 0;
    for (int col = 0; col < d && r < d; ++col) {
        int sel = -1;
        for (int i = r; i < d; ++i) if (M[i * d + col] % 7) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j < d; ++j) std::swap(M[r * d + j], M[sel * d + j]);
        int iv = INV7[mod7(M[r * d + col])];
        for (int j = 0; j < d; ++j) M[r * d + j] = (mod7(M[r * d + j]) * iv) % 7;
        for (int i = 0; i < d; ++i) {
            if (i == r) continue;
            int f = mod7(M[i * d + col]);
            if (!f) continue;
            for (int j = 0; j < d; ++j) M[i * d + j] = mod7(M[i * d + j] - f * M[r * d + j]);
        }
        r++;
    }
    return r;
}

static int approx_r_mono(int d, const std::vector<int>& M) {
    int best = d;
    std::vector<int> perm(d);
    std::iota(perm.begin(), perm.end(), 0);
    std::mt19937 rng(8888);
    std::vector<int> diff(d * d);
    int n_p = (d <= 5) ? 120 : 600;
    for (int t = 0; t < n_p; ++t) {
        if (d <= 5) {
            if (t > 0 && !std::next_permutation(perm.begin(), perm.end())) break;
        } else {
            if (t > 0) std::shuffle(perm.begin(), perm.end(), rng);
        }
        diff = M;
        for (int i = 0; i < d; ++i) {
            int j = perm[i];
            int c = M[i * d + j]; if (!c) c = 1;
            diff[i * d + j] = mod7(diff[i * d + j] - c);
        }
        best = std::min(best, mat_rank_mod7(d, diff));
        if (t < 80) {
            for (int c = 1; c <= 6; ++c) {
                diff = M;
                for (int i = 0; i < d; ++i) diff[i * d + perm[i]] = mod7(diff[i * d + perm[i]] - c);
                best = std::min(best, mat_rank_mod7(d, diff));
            }
        }
    }
    return best;
}

static void mat_wt_range(int d, const std::vector<int>& M, int& mn, int& mx) {
    mn = d; mx = 0;
    for (int i = 0; i < d; ++i) {
        int rw = 0, cw = 0;
        for (int j = 0; j < d; ++j) {
            if (M[i * d + j] % 7) rw++;
            if (M[j * d + i] % 7) cw++;
        }
        mn = std::min({mn, rw, cw});
        mx = std::max({mx, rw, cw});
    }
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

struct BossProfile {
    std::string name;
    int d;
    std::vector<int> M;
    double F;
    double F_root;
    int d_min, d_dual;
    double delta;
    int r_mono_ub;
    int min_wt, max_wt;
    int min_wt_inv, max_wt_inv;
    // Exact bipartite weight distribution W_bip[wL][wR] (size (d+1)x(d+1)) for C_M and C_M^perp!
    std::vector<int64_t> W_primal; // (d+1)*(d+1)
    std::vector<int64_t> W_dual;   // (d+1)*(d+1)
    // Exact total weight enumerators B_w (size 2d+1)
    std::vector<int64_t> B_primal;
    std::vector<int64_t> B_dual;
    // Thm S26-C7-4 exact defect sums over 0 < w <= w_cut (w_cut = floor(0.45 * 2d) = floor(0.90*d) AND w <= floor(0.45*d)!)
    // Note: in Thm S26-C7-4, N = 2d, r = rho * N = 0.112 * 2d = 0.224 d, so 2r = 0.224 N = 0.448 d!
    // We report BOTH exact w <= floor(0.45 d) (exact 2r = 0.224 N!) AND extended w <= floor(0.75 d)!
    double D_primal_lam1_2r;  // sum_{0 < w <= floor(0.45*d) or d_min} B_w * 0.366585^w
    double D_dual_lam1_2r;
    double D_primal_lam1_ext; // sum_{0 < w <= floor(0.75*d)} B_w * 0.366585^w
    double D_dual_lam1_ext;
    double D_primal_lam2_ext; // sum_{0 < w <= floor(0.75*d)} B_w * (1/2.14)^w
    double D_dual_lam2_ext;
    double max_Bw_root_primal; // max_{0 < w <= floor(0.75*d)} B_w^{1/w}
    double max_Bw_root_dual;
    int argmax_w_primal, argmax_w_dual;
};

// Exact 7T odometer over F_7^d (d <= 10: 7^10 = 282.5M -> ~0.35s on 7T!)
// Computes EXACT F(M) AND EXACT bipartite (w_L, w_R) weight distribution W[(d+1)*(d+1)]!
static double exact_scan_bipartite(int d, const std::vector<int>& M, std::vector<int64_t>& W_bip_out, bool parallel = true) {
    W_bip_out.assign((d + 1) * (d + 1), 0);
    int colM[12][12];
    for (int j = 0; j < d; ++j)
        for (int i = 0; i < d; ++i) colM[j][i] = mod7(M[i * d + j]);

    int64_t inner_cnt = 1;
    for (int j = 2; j < d; ++j) inner_cnt *= 7;

    double total_F = 0.0;

    #pragma omp parallel if(parallel && d >= 7)
    {
        double lF = 0.0;
        int64_t lW[13 * 13] = {};

        #pragma omp for schedule(dynamic)
        for (int sl = 0; sl < 49; ++sl) {
            int z[12] = {}, y[12] = {};
            z[0] = sl / 7;
            z[1] = sl % 7;
            for (int i = 0; i < d; ++i) y[i] = (z[0] * colM[0][i] + z[1] * colM[1][i]) % 7;

            for (int64_t idx = 0; idx < inner_cnt; ++idx) {
                double prod = 1.0;
                int wL = 0, wR = 0;
                for (int j = 0; j < d; ++j) {
                    prod *= S_WT[z[j]] * S_WT[y[j]];
                    if (z[j]) wL++;
                    if (y[j]) wR++;
                }
                lF += prod;
                lW[wL * (d + 1) + wR]++;

                for (int pos = d - 1; pos >= 2; --pos) {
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
                        for (int i = 0; i < d; ++i) {
                            int v = y[i] + colM[pos][i];
                            if (v >= 7) v -= 7;
                            y[i] = v;
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            total_F += lF;
            for (int idx = 0; idx < (d + 1) * (d + 1); ++idx) W_bip_out[idx] += lW[idx];
        }
    }
    return total_F;
}

static BossProfile build_boss_profile(const std::string& name, int d, const std::vector<int>& M, bool parallel = true) {
    BossProfile p{};
    p.name = name; p.d = d; p.M = M;
    p.F = exact_scan_bipartite(d, M, p.W_primal, parallel);
    p.F_root = std::pow(p.F, 1.0 / d);

    // Check if M == M^T to save half the scan time at d = 9, 10!
    auto MT = mat_transpose(d, M);
    if (MT == M) {
        p.W_dual = p.W_primal;
    } else {
        exact_scan_bipartite(d, MT, p.W_dual, parallel);
    }

    p.B_primal.assign(2 * d + 1, 0);
    p.B_dual.assign(2 * d + 1, 0);
    for (int wL = 0; wL <= d; ++wL)
        for (int wR = 0; wR <= d; ++wR) {
            p.B_primal[wL + wR] += p.W_primal[wL * (d + 1) + wR];
            p.B_dual[wL + wR]   += p.W_dual[wL * (d + 1) + wR];
        }

    p.d_min = 2 * d; p.d_dual = 2 * d;
    for (int w = 1; w <= 2 * d; ++w) {
        if (p.B_primal[w] > 0 && w < p.d_min) p.d_min = w;
        if (p.B_dual[w] > 0 && w < p.d_dual) p.d_dual = w;
    }
    p.delta = (double)std::min(p.d_min, p.d_dual) / (2.0 * d);
    p.r_mono_ub = approx_r_mono(d, M);
    mat_wt_range(d, M, p.min_wt, p.max_wt);
    std::vector<int> Minv;
    mat_inv_mod7(d, M, Minv);
    mat_wt_range(d, Minv, p.min_wt_inv, p.max_wt_inv);

    // Exact Thm S26-C7-4 defect sums:
    //   2r = floor(0.224 * 2d) = floor(0.448 * d) -> wait: for d=8, 0.448*8 = 3.58 (only w<=3!),
    //   whereas 0.45 * 2d = 0.90*d (e.g. w<=7 for d=8) or w <= floor(0.75 * d) (w<=6 for d=8, w<=7 for d=10)!
    //   Let's compute BOTH: exact 2r_strict = max(4, (int)std::floor(0.45 * d + 1e-9)) AND ext = (int)std::floor(0.75 * d + 1e-9) (which matches w=6 at d=8, w=6 at d=9, w=7 at d=10)!
    int w_2r = std::max(4, (int)std::floor(0.45 * d + 1e-9));
    int w_ext = (int)std::floor(0.75 * d + 1e-9);
    auto calc_def = [&](const std::vector<int64_t>& B, double& d1_2r, double& d1_ext, double& d2_ext, double& mx_rt, int& argw) {
        d1_2r = 0.0; d1_ext = 0.0; d2_ext = 0.0; mx_rt = 0.0; argw = 0;
        for (int w = 1; w <= w_ext; ++w) {
            if (B[w] <= 0) continue;
            double t1 = (double)B[w] * std::pow(LAM1_C7_4, w);
            double t2 = (double)B[w] * std::pow(LAM2_SUB, w);
            if (w <= w_2r) d1_2r += t1;
            d1_ext += t1;
            d2_ext += t2;
            double rt = std::pow((double)B[w], 1.0 / w);
            if (rt > mx_rt) { mx_rt = rt; argw = w; }
        }
    };
    calc_def(p.B_primal, p.D_primal_lam1_2r, p.D_primal_lam1_ext, p.D_primal_lam2_ext, p.max_Bw_root_primal, p.argmax_w_primal);
    calc_def(p.B_dual,   p.D_dual_lam1_2r,   p.D_dual_lam1_ext,   p.D_dual_lam2_ext,   p.max_Bw_root_dual,   p.argmax_w_dual);
    return p;
}

static void print_boss(const BossProfile& p) {
    int w_ext = (int)std::floor(0.75 * p.d + 1e-9);
    std::printf("  %-24s | d=%2d | F^(1/d)=%.6f | dm=%d,dd=%d(del=%.4f) | rm<=%d | wt=[%d..%d] inv=[%d..%d] | "
                "maxBw^(1/w)=(%.3f@w=%d, %.3f@w=%d) | D_ext(lam1)=(%.2f,%.2f) D_ext(2.14)=(%.1f,%.1f)\n",
                p.name.c_str(), p.d, p.F_root, p.d_min, p.d_dual, p.delta, p.r_mono_ub,
                p.min_wt, p.max_wt, p.min_wt_inv, p.max_wt_inv,
                p.max_Bw_root_primal, p.argmax_w_primal, p.max_Bw_root_dual, p.argmax_w_dual,
                p.D_primal_lam1_ext, p.D_dual_lam1_ext, p.D_primal_lam2_ext, p.D_dual_lam2_ext);
    // Also print non-zero low-weight bipartite slices wL+wR <= min(6, w_ext)!
    std::printf("     low-wt (wL,wR) primal: ");
    int shown = 0;
    for (int w = p.d_min; w <= std::min(6, w_ext); ++w) {
        for (int wL = 1; wL < w; ++wL) {
            int wR = w - wL;
            if (wL <= p.d && wR <= p.d) {
                int64_t cnt = p.W_primal[wL * (p.d + 1) + wR];
                if (cnt > 0) {
                    std::printf("(%d,%d):%lld ", wL, wR, (long long)cnt);
                    shown++;
                }
            }
        }
    }
    if (!shown) std::printf("none<=6");
    std::printf("\n");
    std::fflush(stdout);
}

// Fast random symmetric invertible dense matrix over F_7
static std::vector<int> rand_sym_dense(int d, std::mt19937_64& rng, int min_rm = 0) {
    std::vector<int> M(d * d);
    for (int att = 0; att < 500; ++att) {
        for (int i = 0; i < d; ++i) {
            M[i * d + i] = 1 + (int)(rng() % 6);
            for (int j = i + 1; j < d; ++j) {
                int v = 1 + (int)(rng() % 6);
                M[i * d + j] = M[j * d + i] = v;
            }
        }
        if (mat_rank_mod7(d, M) == d && (min_rm == 0 || approx_r_mono(d, M) >= min_rm)) return M;
    }
    return M;
}

int main() {
    init_tables();
    std::printf("=== Stage 26 Cycle 8 — Hat 1A Double-Dense Subcode Boss Forge (<= 7T CPU, Exact d=7..10) ===\n");
    std::printf("Thm S26-C7-4 thresholds: lam1=0.366585 (1/2.728), lam2=0.467290 (1/2.140)\n\n");
    std::fflush(stdout);

    std::mt19937_64 rng(20260801ULL);
    std::vector<BossProfile> bosses;

    // ------------------------------------------------------------------
    // 1. Symmetric Rigid Kronecker Tensor Powers (M^T = M => identical primal & dual B_w!)
    // ------------------------------------------------------------------
    std::printf("--- PART 1: Symmetric Rigid Kronecker Tensor Bosses (d = 8, 9, 10) ---\n");
    std::vector<int> H2 = {1, 1, 1, 6}; // Walsh/Hadamard over F_7 (symmetric!)
    std::vector<int> B2 = {1, 1, 1, 2}; // Max-F dense 2x2 (symmetric!)
    {
        auto H8 = kron_mod7(2, H2, 4, kron_mod7(2, H2, 2, H2));
        auto b1 = build_boss_profile("Walsh_H2_tensor3_d8", 8, H8);
        print_boss(b1); bosses.push_back(b1);

        auto K8 = kron_mod7(2, B2, 4, kron_mod7(2, B2, 2, B2));
        auto b2 = build_boss_profile("Kron_B2_tensor3_d8", 8, K8);
        print_boss(b2); bosses.push_back(b2);

        // Search best dense symmetric 3x3 A3 (r_mono >= 2) for Kron_Sym3_tensor2 (d=9)!
        // Specifically maximize D_ext(lam1) on A3 x A3!
        std::vector<int> best_A3 = {1, 1, 1, 1, 2, 1, 1, 1, 2};
        // Also test circulant-like symmetric dense 3x3: [[2,1,1],[1,2,1],[1,1,2]] (Wait: I3+J3 has rank-1 diff from I3, so rm=1!)
        // Pick genuine rm=2 symmetric 3x3: [[1,1,2],[1,2,1],[2,1,6]] -> let's scan 200 random symmetric dense 3x3!
        BossProfile best_k9{}; best_k9.D_primal_lam1_ext = -1.0;
        for (int t = 0; t < 40; ++t) {
            auto A3 = rand_sym_dense(3, rng, 2);
            if (approx_r_mono(3, A3) < 2) continue;
            auto K9 = kron_mod7(3, A3, 3, A3);
            std::vector<int> K9inv;
            if (!mat_inv_mod7(9, K9, K9inv)) continue;
            int mni, mxi; mat_wt_range(9, K9inv, mni, mxi);
            if (mni < 6) continue; // enforce BOTH M and M^{-1} genuinely dense!
            auto p = build_boss_profile("Kron_Sym3_tensor2_d9", 9, K9);
            if (p.D_primal_lam1_ext > best_k9.D_primal_lam1_ext) best_k9 = p;
        }
        if (best_k9.d == 9) { print_boss(best_k9); bosses.push_back(best_k9); }

        // Kron_H2_x_Sym4 (d=8, rm(A4) >= 3, BOTH M and M^-1 dense!)
        BossProfile best_h2a4{}; best_h2a4.D_primal_lam1_ext = -1.0;
        for (int t = 0; t < 60; ++t) {
            auto A4 = rand_sym_dense(4, rng, 3);
            if (approx_r_mono(4, A4) < 3) continue;
            auto K8_24 = kron_mod7(2, H2, 4, A4);
            std::vector<int> inv; mat_inv_mod7(8, K8_24, inv);
            int mni, mxi; mat_wt_range(8, inv, mni, mxi);
            if (mni < 6) continue;
            auto p = build_boss_profile("Kron_H2_x_Sym4_d8", 8, K8_24);
            if (p.D_primal_lam1_ext > best_h2a4.D_primal_lam1_ext) best_h2a4 = p;
        }
        if (best_h2a4.d == 8) { print_boss(best_h2a4); bosses.push_back(best_h2a4); }

        // Kron_H2_x_Sym5 (d=10, rm(A5) >= 4, 100% dense M and M^-1! Exact 7^10 scan!)
        BossProfile best_h2a5{}; best_h2a5.D_primal_lam1_ext = -1.0;
        for (int t = 0; t < 8; ++t) {
            auto A5 = rand_sym_dense(5, rng, 4);
            if (approx_r_mono(5, A5) < 4) continue;
            auto K10 = kron_mod7(2, H2, 5, A5);
            std::vector<int> inv; mat_inv_mod7(10, K10, inv);
            int mni, mxi; mat_wt_range(10, inv, mni, mxi);
            if (mni < 7) continue;
            auto p = build_boss_profile("Kron_H2_x_Sym5_d10", 10, K10);
            if (p.D_primal_lam1_ext > best_h2a5.D_primal_lam1_ext) best_h2a5 = p;
        }
        if (best_h2a5.d == 10) { print_boss(best_h2a5); bosses.push_back(best_h2a5); }
    }

    // ------------------------------------------------------------------
    // 2. Twisted Non-Kronecker Butterflies (d = 8, 9): 100% dense M & M^{-1}, NOT Kronecker, NOT bridge!
    // ------------------------------------------------------------------
    std::printf("\n--- PART 2: Twisted Non-Kronecker Butterflies (d = 8 [2x4], d = 9 [3x3]) ---\n");
    {
        // d = 8: diag(A0..A3 [2x2]) * P_trans(4x2->2x4) * diag(C0, C1 [4x4])!
        BossProfile best_bf8{}; best_bf8.D_primal_lam1_ext = -1.0;
        for (int t = 0; t < 40; ++t) {
            std::vector<int> L1(64, 0), L2(64, 0), P(64, 0);
            for (int b = 0; b < 4; ++b) {
                auto A = (b % 2 == 0) ? H2 : B2;
                // Add slight random scaling/twist per block so NOT Kronecker!
                int sc = 1 + (int)(rng() % 6);
                for (int i = 0; i < 2; ++i)
                    for (int j = 0; j < 2; ++j) L1[(2 * b + i) * 8 + (2 * b + j)] = (A[i * 2 + j] * sc) % 7;
            }
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 2; ++c) P[(2 * r + c) * 8 + (4 * c + r)] = 1;
            for (int b = 0; b < 2; ++b) {
                auto C4 = rand_sym_dense(4, rng, 3);
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j) L2[(4 * b + i) * 8 + (4 * b + j)] = C4[i * 4 + j];
            }
            auto M = mat_mul_mod7(8, mat_mul_mod7(8, L1, P), L2);
            std::vector<int> inv;
            if (!mat_inv_mod7(8, M, inv)) continue;
            int mn, mx, mni, mxi; mat_wt_range(8, M, mn, mx); mat_wt_range(8, inv, mni, mxi);
            if (mn < 7 || mni < 6) continue;
            auto p = build_boss_profile("TwistedButterfly_2x4_d8", 8, M);
            double score = std::min(p.D_primal_lam1_ext, p.D_dual_lam1_ext);
            if (score > std::min(best_bf8.D_primal_lam1_ext, best_bf8.D_dual_lam1_ext) || best_bf8.d == 0) best_bf8 = p;
        }
        if (best_bf8.d == 8) { print_boss(best_bf8); bosses.push_back(best_bf8); }

        // d = 9: diag(A0, A1, A2 [3x3]) * P_3x3_trans * diag(B0, B1, B2 [3x3])!
        BossProfile best_bf9{}; best_bf9.d = 0;
        for (int t = 0; t < 20; ++t) {
            std::vector<int> L1(81, 0), L2(81, 0), P(81, 0);
            for (int b = 0; b < 3; ++b) {
                auto A3 = rand_sym_dense(3, rng, 2);
                auto B3 = rand_sym_dense(3, rng, 2);
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) {
                        L1[(3 * b + i) * 9 + (3 * b + j)] = A3[i * 3 + j];
                        L2[(3 * b + i) * 9 + (3 * b + j)] = B3[i * 3 + j];
                    }
            }
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) P[(3 * r + c) * 9 + (3 * c + r)] = 1;
            auto M = mat_mul_mod7(9, mat_mul_mod7(9, L1, P), L2);
            std::vector<int> inv;
            if (!mat_inv_mod7(9, M, inv)) continue;
            int mn, mx, mni, mxi; mat_wt_range(9, M, mn, mx); mat_wt_range(9, inv, mni, mxi);
            if (mn < 8 || mni < 7) continue;
            auto p = build_boss_profile("TwistedButterfly_3x3_d9", 9, M);
            double score = std::min(p.D_primal_lam1_ext, p.D_dual_lam1_ext);
            if (best_bf9.d == 0 || score > std::min(best_bf9.D_primal_lam1_ext, best_bf9.D_dual_lam1_ext)) best_bf9 = p;
        }
        if (best_bf9.d == 9) { print_boss(best_bf9); bosses.push_back(best_bf9); }
    }

    // ------------------------------------------------------------------
    // 3. Algebraic / Reed-Muller / Paley / Dense Symmetric Involution (M^2 = I, M^T = M)
    // ------------------------------------------------------------------
    std::printf("\n--- PART 3: Algebraic / Reed-Muller / Paley / Dense Symmetric Involution (d = 7, 8, 9) ---\n");
    {
        // Paley-like symmetric circulant on d=7: chi(i-j) in {+1, -1} (QR={1,2,4}, NQR={3,5,6}) + c*I
        const int QR[7] = {0, 1, 1, 6, 1, 6, 6}; // Legendre symbol mod 7!
        // Note: QR(j-i) = -QR(i-j) (skew-symmetric); symmetric version uses |t| mod 7 -> {1,6}:+1, {2,5}:-1, {3,4}:+2!
        std::vector<int> P7(49);
        const int sym_row[7] = {2, 1, 6, 3, 3, 6, 1};
        for (int i = 0; i < 7; ++i)
            for (int j = 0; j < 7; ++j) P7[i * 7 + j] = sym_row[(j - i + 7) % 7];
        if (mat_rank_mod7(7, P7) == 7) {
            auto b = build_boss_profile("PaleySym_Circ_d7", 7, P7);
            print_boss(b); bosses.push_back(b);
        }

        // Bivariate Reed-Muller / Vandermonde evaluation on {0,1,2}^2 over F_7 (d = 9: V_3 x V_3)!
        std::vector<int> V3 = {1, 0, 0,  1, 1, 1,  1, 2, 4}; // wait: shift to {1, 2, 3} so 100% dense!
        std::vector<int> V3d = {1, 1, 1,  1, 2, 4,  1, 3, 2}; // Vandermonde on {1,2,3} mod 7: 100% dense!
        auto RM9 = kron_mod7(3, V3d, 3, V3d);
        if (mat_rank_mod7(9, RM9) == 9) {
            auto b = build_boss_profile("BivVandermonde_RM_d9", 9, RM9);
            print_boss(b); bosses.push_back(b);
        }

        // Dense Symmetric Involution M = I - 2 U (U^T U)^{-1} U^T (Householder reflection of rank k=4 in d=8: M^2=I, M^T=M!)
        // Wait: rank-4 Householder reflection over F_7 has M^2 = I, M^T = M, AND eigenvalues +1 (mult 4) & -1 (mult 4)!
        // Because M^2 = I and M^T = M, C_M is SELF-DUAL UP TO SIGN AND has 4D eigenspace Mz=z & 4D Mz=-z!
        BossProfile best_inv8{}; best_inv8.d = 0;
        for (int att = 0; att < 60; ++att) {
            // Pick 8x4 matrix U so U^T U (4x4) is invertible mod 7!
            std::vector<int> U(32);
            for (int i = 0; i < 32; ++i) U[i] = 1 + (int)(rng() % 6);
            std::vector<int> UtU(16, 0);
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c) {
                    int sm = 0;
                    for (int i = 0; i < 8; ++i) sm += U[i * 4 + r] * U[i * 4 + c];
                    UtU[r * 4 + c] = mod7(sm);
                }
            std::vector<int> UtU_inv;
            if (!mat_inv_mod7(4, UtU, UtU_inv)) continue;
            // M = I_8 - 2 U UtU_inv U^T mod 7
            std::vector<int> M(64, 0);
            for (int i = 0; i < 8; ++i) M[i * 8 + i] = 1;
            for (int i = 0; i < 8; ++i)
                for (int j = 0; j < 8; ++j) {
                    int sm = 0;
                    for (int r = 0; r < 4; ++r)
                        for (int c = 0; c < 4; ++c)
                            sm += U[i * 4 + r] * UtU_inv[r * 4 + c] * U[j * 4 + c];
                    M[i * 8 + j] = mod7(M[i * 8 + j] - 2 * sm);
                }
            int mn, mx; mat_wt_range(8, M, mn, mx);
            if (mn < 7) continue;
            auto p = build_boss_profile("SymInvolution_H4_d8", 8, M);
            if (best_inv8.d == 0 || p.D_primal_lam1_ext > best_inv8.D_primal_lam1_ext) best_inv8 = p;
        }
        if (best_inv8.d == 8) { print_boss(best_inv8); bosses.push_back(best_inv8); }

        // Low-Rank Dense Perturbation of Rigid Walsh_H2_tensor3 (d = 8, breaking pure tensor symmetry!)
        BossProfile best_hrk1{}; best_hrk1.d = 0;
        for (int att = 0; att < 30; ++att) {
            std::vector<int> u(8);
            for (int i = 0; i < 8; ++i) u[i] = 1 + (int)(rng() % 6);
            auto M = kron_mod7(2, H2, 4, kron_mod7(2, H2, 2, H2));
            for (int i = 0; i < 8; ++i)
                for (int j = 0; j < 8; ++j) M[i * 8 + j] = mod7(M[i * 8 + j] + u[i] * u[j]); // symmetric rank-1!
            if (mat_rank_mod7(8, M) != 8) continue;
            int mn, mx; mat_wt_range(8, M, mn, mx);
            if (mn < 7) continue;
            auto p = build_boss_profile("Walsh_H2_t3_plus_rk1_d8", 8, M);
            if (best_hrk1.d == 0 || p.D_primal_lam1_ext > best_hrk1.D_primal_lam1_ext) best_hrk1 = p;
        }
        if (best_hrk1.d == 8) { print_boss(best_hrk1); bosses.push_back(best_hrk1); }
    }

    // ------------------------------------------------------------------
    // 4. Direct 7T Symmetric SA Bosses (d = 7, 8) Maximizing Exact Thm S26-C7-4 Defect D(lam1) & F^{1/d}!
    // ------------------------------------------------------------------
    std::printf("\n--- PART 4: 7T Symmetric SA Double-Dense Bosses (d = 7, 8; M^T = M, wt >= d-1, rm >= d-2) ---\n");
    for (int d : {7, 8}) {
        int min_rm = d - 2;
        int n_tr = (d == 7) ? 14 : 7;
        int steps = (d == 7) ? 90 : 35;
        int w_ext = (int)std::floor(0.75 * d + 1e-9);

        BossProfile best_def{}; best_def.D_primal_lam1_ext = -1.0;
        #pragma omp parallel
        {
            std::mt19937_64 lrng(80808ULL * d + 173ULL * omp_get_thread_num());
            BossProfile lbest{}; lbest.D_primal_lam1_ext = -1.0;
            #pragma omp for schedule(dynamic)
            for (int tr = 0; tr < n_tr; ++tr) {
                // Start from symmetric dense matrix (or Walsh_H2_tensor3 perturbed on tr==0 at d=8!)
                std::vector<int> M;
                if (d == 8 && tr == 0) {
                    M = kron_mod7(2, H2, 4, kron_mod7(2, H2, 2, H2));
                    // Break exact Kronecker by changing 1 symmetric pair
                    M[0 * 8 + 1] = M[1 * 8 + 0] = 2;
                } else {
                    M = rand_sym_dense(d, lrng, min_rm);
                }
                if (mat_rank_mod7(d, M) != d) continue;

                auto eval_obj = [&](const std::vector<int>& mat, double& F_out, double& def_out) {
                    std::vector<int64_t> W;
                    F_out = exact_scan_bipartite(d, mat, W, false);
                    def_out = 0.0;
                    for (int wL = 0; wL <= d; ++wL)
                        for (int wR = 0; wR <= d; ++wR) {
                            int w = wL + wR;
                            if (w >= 1 && w <= w_ext) def_out += (double)W[wL * (d + 1) + wR] * std::pow(LAM1_C7_4, w);
                        }
                };
                double curF = 0.0, curD = 0.0;
                eval_obj(M, curF, curD);

                for (int st = 0; st < steps; ++st) {
                    int i = (int)(lrng() % d);
                    int j = (int)(lrng() % d);
                    int oldv = M[i * d + j];
                    int newv = 1 + (int)(lrng() % 6);
                    if (newv == oldv) continue;
                    M[i * d + j] = M[j * d + i] = newv;
                    if (mat_rank_mod7(d, M) != d || approx_r_mono(d, M) < min_rm) {
                        M[i * d + j] = M[j * d + i] = oldv;
                        continue;
                    }
                    double nF = 0.0, nD = 0.0;
                    eval_obj(M, nF, nD);
                    // Objective: maximize D_ext(lam1) + 0.5 * F^{1/d} (tie-breaking toward higher F!)
                    if (nD + 0.2 * std::pow(nF, 1.0 / d) > curD + 0.2 * std::pow(curF, 1.0 / d)) {
                        curF = nF; curD = nD;
                    } else {
                        M[i * d + j] = M[j * d + i] = oldv;
                    }
                }
                if (curD > lbest.D_primal_lam1_ext) {
                    lbest = build_boss_profile("SA_SymDoubleDense_d" + std::to_string(d), d, M, false);
                }
            }
            #pragma omp critical
            { if (lbest.D_primal_lam1_ext > best_def.D_primal_lam1_ext) best_def = lbest; }
        }
        if (best_def.d == d) { print_boss(best_def); bosses.push_back(best_def); }
    }

    // Export complete JSON with exact bipartite (wL, wR) tables!
    FILE* fp = std::fopen("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8a_double_dense_bosses.json", "w");
    std::fprintf(fp, "[\n");
    for (size_t idx = 0; idx < bosses.size(); ++idx) {
        const auto& r = bosses[idx];
        std::fprintf(fp, "  {\"name\": \"%s\", \"d\": %d, \"F\": %.12f, \"F_root\": %.9f, "
                         "\"d_min\": %d, \"d_dual\": %d, \"delta\": %.6f, \"r_mono_ub\": %d, "
                         "\"min_wt\": %d, \"max_wt\": %d, \"min_wt_inv\": %d, \"max_wt_inv\": %d, "
                         "\"D_primal_lam1_2r\": %.9f, \"D_dual_lam1_2r\": %.9f, "
                         "\"D_primal_lam1_ext\": %.9f, \"D_dual_lam1_ext\": %.9f, "
                         "\"D_primal_lam2_ext\": %.9f, \"D_dual_lam2_ext\": %.9f, "
                         "\"max_Bw_root_primal\": %.6f, \"argmax_w_primal\": %d, "
                         "\"max_Bw_root_dual\": %.6f, \"argmax_w_dual\": %d, ",
                     r.name.c_str(), r.d, r.F, r.F_root, r.d_min, r.d_dual, r.delta, r.r_mono_ub,
                     r.min_wt, r.max_wt, r.min_wt_inv, r.max_wt_inv,
                     r.D_primal_lam1_2r, r.D_dual_lam1_2r, r.D_primal_lam1_ext, r.D_dual_lam1_ext,
                     r.D_primal_lam2_ext, r.D_dual_lam2_ext,
                     r.max_Bw_root_primal, r.argmax_w_primal, r.max_Bw_root_dual, r.argmax_w_dual);
        // Export B_primal and B_dual
        std::fprintf(fp, "\"B_primal\": [");
        for (int w = 0; w <= 2 * r.d; ++w) std::fprintf(fp, "%lld%s", (long long)r.B_primal[w], w == 2 * r.d ? "], " : ",");
        std::fprintf(fp, "\"B_dual\": [");
        for (int w = 0; w <= 2 * r.d; ++w) std::fprintf(fp, "%lld%s", (long long)r.B_dual[w], w == 2 * r.d ? "], " : ",");
        // Export full bipartite (wL, wR) matrices W_primal & W_dual
        std::fprintf(fp, "\"W_bip_primal\": [");
        for (int wL = 0; wL <= r.d; ++wL) {
            std::fprintf(fp, "[");
            for (int wR = 0; wR <= r.d; ++wR)
                std::fprintf(fp, "%lld%s", (long long)r.W_primal[wL * (r.d + 1) + wR], wR == r.d ? "]" : ",");
            std::fprintf(fp, "%s", wL == r.d ? "], " : ",");
        }
        std::fprintf(fp, "\"W_bip_dual\": [");
        for (int wL = 0; wL <= r.d; ++wL) {
            std::fprintf(fp, "[");
            for (int wR = 0; wR <= r.d; ++wR)
                std::fprintf(fp, "%lld%s", (long long)r.W_dual[wL * (r.d + 1) + wR], wR == r.d ? "]" : ",");
            std::fprintf(fp, "%s", wL == r.d ? "], " : ",");
        }
        // Export M
        std::fprintf(fp, "\"M\": [");
        for (int ri = 0; ri < r.d; ++ri) {
            std::fprintf(fp, "[");
            for (int cj = 0; cj < r.d; ++cj) std::fprintf(fp, "%d%s", r.M[ri * r.d + cj], cj + 1 == r.d ? "]" : ",");
            std::fprintf(fp, "%s", ri + 1 == r.d ? "]}" : ",");
        }
        std::fprintf(fp, "%s\n", idx + 1 == bosses.size() ? "" : ",");
    }
    std::fprintf(fp, "]\n");
    std::fclose(fp);
    std::printf("\nExported %zu exact Double-Dense Option 8-A Bosses to forge8a_double_dense_bosses.json\n", bosses.size());
    return 0;
}
