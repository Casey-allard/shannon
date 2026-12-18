#!/usr/bin/env python3
"""
Clean-Slate Probe CS-3: Three Brand-New First-Principles Tests:
  (A) ORDER-3 TENSOR KREIN ADDITIVITY (Candidate New Higher-Order Spectral Point O_2^{(3)}(G)!):
      Given ANY 3-tensor S in C^{d x d x d} and orthogonal projections Q_1, ..., Q_m such that
          (Q_{i} x Q_{j} x Q_{k}) S = 0  whenever NOT (i == j == k),
      DOES  sum_{i=1}^m ||(Q_i x Q_i x Q_i) S||_F^2 <= ||S||_F^2  HOLD FOR ALL d, m, S, Q_i?!
      (And what about general k-tensors, and p != 2 norms?!)
      If TRUE, we immediately optimize O_2^{(3)}(C_5) and O_2^{(3)}(C_7) as a brand-new 3-point
      multiplicative spectral bound!

  (B) ASYMMETRIC / TRIANGULAR SCHATTEN-p ADDITIVITY:
      Given non-Hermitian S and projections L_i, R_i with L_i S R_j = 0 ONLY for i > j (upper-triangular),
      does sum_i ||L_i S R_i||_p^p <= ||S||_p^p hold, or can it be violated?

  (C) TOP-OF-POLYNOMIAL REVERSED LEE-YANG ZEROS & COMPLEX-FUGACITY MAGNETIC MOMENT:
      Analyze exact reversed polynomials z^alpha Z_n(1/z) from leeyang_atlas_part1.json and
      leeyang_3d_exact_polys.txt (C_5^3 vs C_6^3 vs C_5 x C_7^2 vs C_7^2 x P_2..7), checking
      complex-zero angular pinch toward the positive real axis, root gaps, and magnetization M(z).
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(42)

# ==============================================================================
# PART A: Adversarial Stress Test of Order-3 Tensor Krein Additivity
# ==============================================================================
def test_tensor3_krein_additivity():
    print("=== PART A: Order-3 Tensor Krein Additivity Test ===")
    # Test 1: Rank-1 projections Q_i = u_i u_i^T (unit vectors u_1, ..., u_m in R^d or C^d)
    # Condition: S(u_i, u_j, u_k) = 0 for all (i,j,k) not all equal, and S(u_i, u_i, u_i) = lam_i.
    # For fixed u_1, ..., u_m and target lam = (lam_1, ..., lam_m), what is the MINIMUM ||S||_F^2?
    # Notice: S(u_i, u_j, u_k) = <S, u_i x u_j x u_k>!
    # So finding min ||S||_F^2 subject to <S, v_alpha> = b_alpha is an EXACT LINEAR LEAST-NORM PROBLEM!
    # Let W be the matrix whose rows are vec(u_i x u_j x u_k) for all (i,j,k) in [m]^3!
    # Then min ||S||_F^2 = b^T (W W^T)^{+} b, where b is nonzero ONLY on diagonal (i,i,i) with value lam_i!
    # Wait: W W^T is the GRAM MATRIX of {u_i x u_j x u_k}, which is G^{⊗3} where G = U^T U!!
    # HOLD EVERYTHING!! STOP AND LOOK AT THAT FORMULA:
    #   If u_1, ..., u_m are linearly independent (G > 0), then W W^T = G ⊗ G ⊗ G is INVERTIBLE,
    #   and its inverse is (G^{-1}) ⊗ (G^{-1}) ⊗ (G^{-1})!!
    #   Therefore, for ANY target vector lam = (lam_1, ..., lam_m):
    #     min ||S||_F^2 = sum_{i,j=1}^m lam_i^* lam_j * ((G^{-1})_{ij})^3 !!
    #   SO THE MINIMUM POSSIBLE RATIO ||S||_F^2 / (sum_i |lam_i|^2) IS LITERALLY:
    #     lambda_min( (G^{-1})^{⊙3} )  (the 3rd Hadamard / Schur power of G^{-1}!!)!!
    #
    # WHOA!! CHECK THAT ANALYTICALLY!!
    # Let G = U^dagger U be an m x m correlation matrix (G > 0, diag(G) = 1)!
    # By Schur complement / Hadamard inequality:
    #   G^{-1} >= 0 (PSD) AND (G^{-1})_{ii} >= 1/G_{ii} = 1!!
    # Wait: what is the SMALLEST eigenvalue of (G^{-1})^{⊙3}?!
    # For m = 2: G = [[1, c], [c, 1]] -> G^{-1} = 1/(1-c^2) * [[1, -c], [-c, 1]]!
    # Then (G^{-1})^{⊙3} = 1/(1-c^2)^3 * [[1, -c^3], [-c^3, 1]]!
    # Its eigenvalues are (1 - c^3)/(1-c^2)^3 and (1 + c^3)/(1-c^2)^3 — BOTH >= 1 for ALL c in (-1, 1)!!
    # WAIT A SECOND!! WHAT ABOUT m = 3, 4, 5 AND GENERAL CORRELATION MATRIX G > 0 WITH diag(G) = 1?!
    # By Oppenheim / Schur product theorem, for ANY PSD matrix H = G^{-1} with H_{ii} >= 1:
    #   IS lambda_min(H^{⊙3}) >= 1 ALWAYS?! OR CAN lambda_min(H^{⊙3}) < 1?!
    # LET'S TEST IT RIGHT NOW FOR k = 2, 3, 4 AND m = 2, 3, 4, 5, 6!!

    results_A = {}
    for k in [2, 3, 4]:
        min_eigs = {}
        for m in [2, 3, 4, 5]:
            best_lmin = 1e9
            best_G = None
            # 1) Random sampling of correlation matrices G = U^T U (including near-singular!)
            for trial in range(4000):
                d_emb = m
                # Mix well-conditioned and ill-conditioned U
                scale = 10.0 ** rng.uniform(-2.0, 0.5)
                U = rng.standard_normal((d_emb, m))
                # add rank-1 correlation push on half of trials
                if trial % 2 == 0:
                    v0 = rng.standard_normal((d_emb, 1))
                    U = v0 + scale * U
                U /= np.linalg.norm(U, axis=0, keepdims=True)
                G = U.T @ U
                eigs_G = np.linalg.eigvalsh(G)
                if eigs_G[0] < 1e-8:
                    continue
                Ginv = np.linalg.inv(G)
                H_k = Ginv ** k  # elementwise k-th power (Hadamard power)
                lmin = float(np.linalg.eigvalsh(H_k)[0])
                if lmin < best_lmin:
                    best_lmin = lmin
                    best_G = G.copy()

            # 2) Adversarial optimization directly on Cholesky factors of G (diag=1)
            def obj_corr(params):
                # build m vectors in R^m, normalize columns
                U = params.reshape(m, m)
                norms = np.linalg.norm(U, axis=0, keepdims=True) + 1e-12
                U = U / norms
                G = U.T @ U + 1e-10 * np.eye(m)
                try:
                    Ginv = np.linalg.inv(G)
                except np.linalg.LinAlgError:
                    return 10.0
                H_k = Ginv ** k
                return float(np.linalg.eigvalsh(H_k)[0])

            for restart in range(15):
                x0 = rng.standard_normal(m * m)
                if restart < 5:
                    # start near correlated equiangular
                    x0 = np.ones((m, m)) + 0.3 * rng.standard_normal((m, m))
                    x0 = x0.ravel()
                res = minimize(obj_corr, x0, method='Nelder-Mead', options={'maxiter': 1500})
                if res.fun < best_lmin:
                    best_lmin = float(res.fun)
            min_eigs[f"m={m}"] = round(best_lmin, 8)
            print(f"  k={k}, m={m} (real G, diag=1): min lambda_min((G^-1)^{{⊙{k}}}) = {best_lmin:.8f}")

        # Also test COMPLEX Hermitian correlation matrices G = U^dagger U!
        best_lmin_C = 1e9
        m = 3
        for trial in range(4000):
            U = rng.standard_normal((m, m)) + 1j * rng.standard_normal((m, m))
            if trial % 2 == 0:
                v0 = rng.standard_normal((m, 1)) + 1j * rng.standard_normal((m, 1))
                U = v0 + (10.0 ** rng.uniform(-1.5, 0.3)) * U
            U /= np.linalg.norm(U, axis=0, keepdims=True)
            G = U.conj().T @ U
            if np.linalg.eigvalsh(G)[0] < 1e-8:
                continue
            Ginv = np.linalg.inv(G)
            # For complex: W W^dagger = G^T ⊗ G^T ⊗ G^T (or G ⊗ G ⊗ G) -> (G^{-1})^{⊙k}
            # Wait: check! <S, u_i ⊗ u_j ⊗ u_k> -> inner product of u_a⊗u_b⊗u_c and u_i⊗u_j⊗u_k
            # is G_{ai} G_{bj} G_{ck}! So diagonal block of (G⊗G⊗G)^{-1} has entries ((G^{-1})_{ij})^k!
            # Check if (G^{-1})^{⊙k} is Hermitian: YES, because G^{-1} is Hermitian so (G^{-1})_{ji} = conj((G^{-1})_{ij})!
            H_k = Ginv ** k
            lmin = float(np.linalg.eigvalsh(H_k)[0])
            if lmin < best_lmin_C:
                best_lmin_C = lmin
        min_eigs["m=3_complex"] = round(best_lmin_C, 8)
        print(f"  k={k}, m=3 (COMPLEX G, diag=1): min lambda_min((G^-1)^{{⊙{k}}}) = {best_lmin_C:.8f}")

        # Also test HIGHER-RANK projections Q_1, Q_2 (rank 2 in C^4) for k=3!
        if k == 3:
            max_ratio_rk2 = 0.0
            for trial in range(400):
                # Q1, Q2 rank-2 projections in R^4 -> span(Q1, Q2) = R^4 (4 basis vectors: u1,u2 in Q1, u3,u4 in Q2)
                # Let U = [U1 | U2] where U1^T U1 = I_2, U2^T U2 = I_2 (orthonormal bases of ran Q1, ran Q2!)
                A1 = rng.standard_normal((4, 2))
                U1, _ = np.linalg.qr(A1)
                A2 = rng.standard_normal((4, 2))
                if trial % 2 == 0:
                    A2 = U1 + 0.3 * rng.standard_normal((4, 2))
                U2, _ = np.linalg.qr(A2)
                U = np.hstack([U1, U2])  # 4x4
                G = U.T @ U
                if np.linalg.eigvalsh(G)[0] < 1e-7:
                    continue
                Ginv = np.linalg.inv(G)
                # Indices in [0,1]^3 (8 entries) and [2,3]^3 (8 entries) -> total 16 diagonal-block entries!
                # The 16x16 submatrix of (G^{-1})^{⊗3} on ([0,1]^3 union [2,3]^3) governs min ||S||_F^2 / (||Q1^3 S||_F^2 + ||Q2^3 S||_F^2)!
                idx_block = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)] + \
                            [(a, b, c) for a in (2, 3) for b in (2, 3) for c in (2, 3)]
                M16 = np.zeros((16, 16))
                for r_i, (a1, b1, c1) in enumerate(idx_block):
                    for r_j, (a2, b2, c2) in enumerate(idx_block):
                        M16[r_i, r_j] = Ginv[a1, a2] * Ginv[b1, b2] * Ginv[c1, c2]
                lmin16 = float(np.linalg.eigvalsh(M16)[0])
                ratio = 1.0 / lmin16
                if ratio > max_ratio_rk2:
                    max_ratio_rk2 = ratio
            min_eigs["rank2_d4_m2_max_ratio"] = round(max_ratio_rk2, 8)
            print(f"  k=3, rank-2 Q1,Q2 in R^4: max (||Q1^3 S||_F^2 + ||Q2^3 S||_F^2)/||S||_F^2 = {max_ratio_rk2:.8f}")

        results_A[f"k={k}"] = min_eigs
    return results_A

# ==============================================================================
# PART B: Asymmetric / Triangular Schatten-p Additivity Test
# ==============================================================================
def test_triangular_schatten():
    print("\n=== PART B: Asymmetric / Triangular Schatten-p Test (u_2^T S v_1 = 0 only) ===")
    # Test m=2, d=2: unit vectors u1, u2, v1, v2 with u2^T S v1 = 0 (ONLY ONE off-diagonal zero!)
    # Check max (|u1^T S v1|^p + |u2^T S v2|^p) / ||S||_p^p for p in {0.5, 1.0, 2.0}!
    results_B = {}
    for p_val in [0.5, 1.0, 2.0]:
        best_ratio = 0.0
        for restart in range(25):
            def neg_ratio(params):
                # S is 2x2 general real matrix; u1, u2, v1, v2 are unit vectors parameterized by angles
                S = params[:4].reshape(2, 2)
                th_u1, th_v1, th_v2 = params[4], params[5], params[6]
                u1 = np.array([math.cos(th_u1), math.sin(th_u1)])
                v1 = np.array([math.cos(th_v1), math.sin(th_v1)])
                v2 = np.array([math.cos(th_v2), math.sin(th_v2)])
                # Force u2 orthogonal to S v1!
                sv1 = S @ v1
                if np.linalg.norm(sv1) < 1e-10:
                    return 0.0
                u2 = np.array([-sv1[1], sv1[0]])
                u2 /= np.linalg.norm(u2)
                d1 = abs(float(u1 @ (S @ v1)))
                d2 = abs(float(u2 @ (S @ v2)))
                svals = np.linalg.svd(S, compute_uv=False)
                denom = float(np.sum(svals ** p_val))
                if denom < 1e-12:
                    return 0.0
                return -(d1 ** p_val + d2 ** p_val) / denom

            x0 = rng.standard_normal(7)
            res = minimize(neg_ratio, x0, method='Nelder-Mead', options={'maxiter': 2000})
            if -res.fun > best_ratio:
                best_ratio = float(-res.fun)
        results_B[f"p={p_val}"] = round(best_ratio, 8)
        print(f"  Triangular (u2^T S v1 = 0 only), p={p_val}: max ratio = {best_ratio:.8f}")
    return results_B

# ==============================================================================
# PART C: Exact Reversed-Polynomial Top-of-Spectrum Lee-Yang Zeros & Magnetic Moment
# ==============================================================================
def analyze_leeyang_top_spectrum():
    print("\n=== PART C: Exact Reversed Lee-Yang Zeros & Complex-Fugacity Magnetic Moment ===")
    polys = {}
    # Load Part 1 atlas
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/leeyang_atlas_part1.json") as f:
        p1 = json.load(f)
    for k in ["C_5xC_5", "C_6xC_6", "C_7xC_7", "C_5^2xC_5", "C_5^2xC_4", "C_5^2xC_6"]:
        if k in p1:
            polys[k] = [int(c) for c in p1[k]["coeffs"]]
    # Load 3D exact polys
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/leeyang_3d_exact_polys.txt") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 5 and parts[0] == "POLY":
                name = parts[1]
                deg = int(parts[3])
                coeffs = [int(x) for x in parts[5:]]
                assert len(coeffs) == deg + 1
                polys[name] = coeffs

    import mpmath
    mpmath.mp.dps = 50

    out_C = {}
    targets = ["C_5xC_5", "C_6xC_6", "C_7xC_7", "C_5^2xC_5", "C_6^2xC_6",
               "C_5xC_7xC_7", "C_7^2xP_3", "C_7^2xP_4", "C_7^2xP_5", "C_7^2xP_6", "C_7^2xP_7"]
    for name in targets:
        if name not in polys:
            continue
        coeffs = polys[name]  # c_0, c_1, ..., c_alpha (c_0 = 1)
        alpha = len(coeffs) - 1
        N_verts = coeffs[1]
        # Reversed polynomial R(w) = w^alpha Z(1/w) = sum_{k=0}^alpha c_{alpha - k} w^k
        # Roots w_j = 1 / zeta_j! Smallest |w_j| = 1 / |zeta_max| are the CLOSE-PACKING TOP ROOTS!
        # Wait: polyroots takes highest degree first: [c_alpha, c_{alpha-1}, ..., c_0] gives roots zeta_j!
        # And [c_0, c_1, ..., c_alpha] gives roots w_j = 1/zeta_j!
        # Use mpmath polyroots on reversed [c_0, c_1, ..., c_alpha] with extra precision!
        mp_coeffs_rev = [mpmath.mpf(c) for c in coeffs]  # c_0 w^alpha + c_1 w^{alpha-1} + ... + c_alpha = 0
        # Wait: Z(z) = sum_{k=0}^alpha c_k z^k = 0 -> substitute w = 1/z -> sum c_k w^{alpha-k} = 0 -> leading coeff is c_0 = 1!
        roots_w = mpmath.polyroots(mp_coeffs_rev, maxsteps=200, extraprec=50)
        # Convert to zeta = 1/w, sort by |zeta| ascending
        zetas = [1 / w for w in roots_w]
        zetas.sort(key=lambda z: abs(z))
        # Count complex roots (|Im| > 1e-20)
        complex_z = [z for z in zetas if abs(mpmath.im(z)) > mpmath.mpf('1e-18')]
        n_complex = len(complex_z)
        # Minimum angle to POSITIVE real axis (in degrees): 180 deg = negative real axis; 0 deg = positive real pinch!
        angles = [abs(float(mpmath.arg(z))) * 180.0 / math.pi for z in zetas]
        min_angle_deg = min(angles)
        # Top-3 largest modulus roots (close-packing phase transition roots!)
        top3 = zetas[-3:]
        top3_str = [f"({float(mpmath.re(z)):.4f}{float(mpmath.im(z)):+.4f}j, |z|={float(abs(z)):.4f}, arg={abs(float(mpmath.arg(z)))*180/math.pi:.1f}deg)" for z in top3]
        # Largest consecutive modulus ratio |zeta_{k+1}| / |zeta_k|
        mods = [float(abs(z)) for z in zetas]
        ratios = [(mods[i+1] / mods[i], i + 1) for i in range(len(mods) - 1)]
        max_gap, gap_idx = max(ratios)
        # Compute real-fugacity magnetization M(z) = z Z'(z) / (N Z(z)) and susceptibility chi(z) = z dM/dz
        # at logarithmic grid z in [1e-3, 1e4] to find PEAK susceptibility (phase-shift peak!)
        peak_chi = 0.0
        z_peak = 0.0
        M_at_peak = 0.0
        for logz in np.linspace(-3.0, 5.0, 401):
            zv = mpmath.mpf(10.0) ** mpmath.mpf(float(logz))
            # M(z) = (1/N) sum z/(z - zeta_k), chi(z) = (1/N) sum (-z * zeta_k) / (z - zeta_k)^2
            m_sum = mpmath.mpf(0)
            c_sum = mpmath.mpf(0)
            for zt in zetas:
                denom = zv - zt
                m_sum += zv / denom
                c_sum += (-zv * zt) / (denom * denom)
            m_val = float(mpmath.re(m_sum)) / N_verts
            c_val = float(mpmath.re(c_sum)) / N_verts
            if c_val > peak_chi:
                peak_chi = c_val
                z_peak = float(zv)
                M_at_peak = m_val

        # Top ratio i_{alpha-1} / i_alpha (jamming entropy barrier)
        jam_barrier = coeffs[-2] / float(coeffs[-1])
        out_C[name] = {
            "N": N_verts, "alpha": alpha, "i_alpha": coeffs[-1], "i_alpha_m1": coeffs[-2],
            "jam_barrier_ratio": round(jam_barrier, 4),
            "n_complex_zeros": n_complex,
            "min_angle_deg": round(min_angle_deg, 3),
            "R_min": round(mods[0], 6),
            "R_max": round(mods[-1], 4),
            "max_mod_gap": round(max_gap, 4),
            "gap_after_k_roots": gap_idx,
            "top3_roots": top3_str,
            "z_peak_suscept": round(z_peak, 5),
            "peak_chi_per_site": round(peak_chi, 6),
            "M_at_peak": round(M_at_peak, 6),
            "M_inf_alpha_over_N": round(alpha / float(N_verts), 6),
        }
        print(f"  {name:14s} | N={N_verts:3d} a={alpha:2d} | cplx={n_complex:2d} minArg={min_angle_deg:6.2f}deg "
              f"| maxGap={max_gap:7.2f}x@{gap_idx:2d}/{alpha:2d} | jam={jam_barrier:8.2f} "
              f"| peakChi={peak_chi:.5f} @z={z_peak:.4f} (M={M_at_peak:.4f}/{alpha/N_verts:.4f})")
    return out_C

def main():
    t0 = time.time()
    res = {
        "part_A_tensor3_krein": test_tensor3_krein_additivity(),
        "part_B_triangular_schatten": test_triangular_schatten(),
        "part_C_leeyang_top_spectrum": analyze_leeyang_top_spectrum(),
        "total_elapsed_s": round(time.time() - t0, 3),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/reverse_engineering/probe_cs3_new_invariants_out.json"
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print("Saved:", out_path)

if __name__ == "__main__":
    main()
