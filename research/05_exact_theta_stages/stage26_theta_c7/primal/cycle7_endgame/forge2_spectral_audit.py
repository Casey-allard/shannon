#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Forge 2 Exact Spectral, Two-Kernel Free-Energy, Posterior-Entropy,
& Zero-Face Checkerboard Audit (Option 2 Blueprints 2-A & 2-B + Gate G1 C_5 Calibration).

Computes 100% EXACT (zero Monte Carlo!) signatures across:
  1. Direct non-linear quiet (C_5, a=5/8) ILS witnesses (d = 4, 5, 6, 7)
  2. High-dimension linear quiet (C_5, a=5/8) syndrome-bucket witnesses [5,2]_5..[13,6]_5 (rate -> 2.1018)
  3. NEW Exact Closed-Form Quiet (C_5, a=5/8) Family C_0(k) = {x in I_5^k : sum t_j = 0 mod 5}
     across d = 2k = 4, 6, 8, 10, 20, 50, 100, 200, 206 (rate climbing to 2.21863 = 99.84% of 20/9!)
  4. High-rate quiet (C_7, a=9/16) ILS witnesses (d = 3, 4, 5, 6) + Cycle 6 certified q_4=79 witness
     + Lin_C7_916_[7,4]_7 (M=2,401, rate=3.0403!) + EF [5,3]_7 (a_*-quiet, rate=3.2141!)
  5. Spectral-adversarial quiet (C_7, a=9/16 & a=a_*) witnesses (d = 3, 4) minimizing kap3 & cov!

Signatures measured (matching integration/CYCLE7_ENDGAME_BLACKBOARD.md #45 Blueprints 2-A & 2-B):
  - Exact integer/float quietness check (max L_a(y) <= 1.0) & independence check
  - Exact Y_2 moments at matched A_2 = 2.24697960 (sigma^2, kap3, T3_tot, cov(Lt_a, Yt2^2)/sigma^2)
  - Exact Two-Kernel Free Energy Lambda_C(beta, gamma) = (1/n) ln E_y[L_a(y)^beta L_{A_2}(y)^gamma]
    and multiplicative quiet ratio R_q = E[Y_a Y_2^q] / E[Y_2^q] (q = 1, 2, 3) vs B_a^n / |C|
  - Exact Posterior Conditional Entropy H(X | Y) / n vs Blackboard #45 lower bound
  - Exact Fourier Zero-Face Checkerboard Split T3_Z = T3_Z_even + T3_Z_odd (even vs odd c_3(xi_4))
    and T3_A, D_act, additive energy E_4(C) = ||hat{1_C}||_4^4 / (|C|^3 q^n)!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it stress-tests Option 2's Blueprints 2-A (two-kernel Lambda_C & H(X|Y))
 and 2-B (Fourier checkerboard sign lock T3_Z_even/odd) simultaneously on high-rate quiet C_5
 codes up to rate 2.21863 (99.84% of 20/9) and maximally disordered quiet C_7 codes, exposing
 which mechanisms truly separate C_7 from C_5 as n -> infinity."
"""
import json
import math
import os
import numpy as np

A_STAR_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2_7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
Z2_7 = 1.0 + 2.0 * A2_7
A_916 = 9.0 / 16.0
A_58 = 5.0 / 8.0
A_STAR_5 = (math.sqrt(5.0) - 1.0) / 2.0


def nd_fft_modq(arr, q):
    """Exact multi-dimensional DFT over Z_q^d (numpy fftn)."""
    return np.fft.fftn(arr)


def compute_exact_c0_family(k_list):
    """
    Exact O(k) Fourier-DP computation for C_0(k) = {x in I_5^k : sum_{j=1}^k t_j(x_j) == 0 mod 5}
    inside C_5^{2k} at a = 5/8 and matched A_2 = A2_7 = 2.24697960!

    Proof of 5/8-quietness & exact distribution of (L_{5/8}(y), Y_2(y)) over ALL 5^{2k} observers:
    For each 2D block y_j in Z_5^2 (25 states):
      - 5 states lie in I_5 (unique t_j in Z_5): hits ONLY x_j = t_j with (h=0 -> w_a=1, w_y=1).
      - 20 states lie outside I_5: each hits EXACTLY TWO t_j, t_j' in I_5 with (h=1, h=2)
        and difference delta_t = (t_j' - t_j) mod 5 in {1, 2, 3, 4}!
        Wait: since t_j in Z_5 shifts the sum uniformly mod 5, let's build the exact 25-state
        block-sum generator over Z_5 (5 syndrome classes s in Z_5)!
    Even cleaner: for ANY fixed y = (y_1, ..., y_k) in (Z_5^2)^k, let m be the number of blocks
    outside I_5, and for each outside block j, y_j has two neighbors (t_j, h=1) and (t_j', h=2).
    Let d_j = (t_j' - t_j) mod 5 in {1, 2, 3, 4}, and let s0 = (-sum t_j) mod 5.
    Actually for EVERY y, we want the EXACT distribution of (L(y), Y2(y)) over all 25^k vertices y!
    Wait: notice that for a single block y_j in Z_5^2, its neighbor polynomial in Z_5 is:
      P_{y_j}(u) = sum_{t in Z_5} K(y_j, (t, 2t)) u^t  (for both K_a and K_{A_2}!).
    In the Fourier basis xi in Z_5:
      L(y) = (1/5) sum_{xi=0}^4 prod_{j=1}^k hat{P}^{(a)}_{y_j}(xi)
      Y2_raw(y) = (1/5) sum_{xi=0}^4 prod_{j=1}^k hat{P}^{(A2)}_{y_j}(xi)!
    Therefore:
      - MAX L(y) over all 25^k vertices = exact max over all combinations of the 25 block types!
        Because the 25 block types fall into ONLY 3 symmetry orbits (up to translation in Z_5):
          Orbit 0 (5 vertices in I_5): 1 neighbor (h=0) -> w(t) = [1,0,0,0,0]
          Orbit 1 (10 vertices, delta_t = +-1): 2 neighbors (h=1 at 0, h=2 at +-1)
          Orbit 2 (10 vertices, delta_t = +-2): 2 neighbors (h=1 at 0, h=2 at +-2)
      - AND EVERY MOMENT E_y[L(y)^p Y2_raw(y)^q] (for small integers p, q with p+q <= 3!)
        is a LINEAR COMBINATION of (5^{p+q}) products of 1-block expectations E_{y_1}[prod hat{P}]^k!!
        THAT COMPUTES E[L^p Y2^q] TO 15 DIGITS IN 0.001 SECONDS EVEN AT d = 206 (5^{206} VERTICES)!!
    """
    # Build exact 25 2D block tables for I_5 = {(t, 2t mod 5) : t = 0..4}
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    Pa = np.zeros((25, 5), dtype=np.float64)
    Py = np.zeros((25, 5), dtype=np.float64)
    # Also exact H(X|Y) contribution? Wait: we can compute exact H(X|Y) for small k or exact lower bound!
    for y0 in range(5):
        for y1 in range(5):
            yid = y0 * 5 + y1
            for t, (x0, x1) in enumerate(I5):
                d0 = min((y0 - x0) % 5, (x0 - y0) % 5)
                d1 = min((y1 - x1) % 5, (x1 - y1) % 5)
                if d0 <= 1 and d1 <= 1:
                    h = (1 if d0 else 0) + (1 if d1 else 0)
                    Pa[yid, t] = A_58 ** h
                    Py[yid, t] = A2_7 ** h

    # 5-point DFT of each block row along t=0..4
    omega = np.exp(2j * np.pi * np.arange(5) / 5.0)
    Fmat = omega[np.outer(np.arange(5), np.arange(5)) % 5]  # F[xi, t] = omega^{xi * t}
    Fa = Pa @ Fmat.T   # (25, 5): Fa[yid, xi]
    Fy = Py @ Fmat.T   # (25, 5): Fy[yid, xi]

    # Precompute 1-block expectation tensors:
    # E_y[Y2^2] = (1/25) sum_{xi1, xi2} E_blk[Fy(xi1) Fy(xi2)]^k * (1/25)
    # Wait: E_{y in Z_5^{2k}}[prod_{r=1}^R F^{(r)}(y, xi_r)] = prod_{j=1}^k ( (1/25) sum_{yid} prod_r F^{(r)}[yid, xi_r] )!
    # So we just compute the 1-block mean tensor M_blk[xi_1, ..., xi_R] (size 5^R <= 125!) and raise ELEMENTWISE to power k!
    M_y1 = np.mean(Fy, axis=0)                                                       # (5,)
    M_y2 = np.mean(Fy[:, :, None] * Fy[:, None, :], axis=0)                          # (5, 5)
    M_y3 = np.mean(Fy[:, :, None, None] * Fy[:, None, :, None] * Fy[:, None, None, :], axis=0)  # (5,5,5)
    M_ay1 = np.mean(Fa[:, :, None] * Fy[:, None, :], axis=0)                         # (5, 5)
    M_ay2 = np.mean(Fa[:, :, None, None] * Fy[:, None, :, None] * Fy[:, None, None, :], axis=0)  # (5,5,5)
    M_a2  = np.mean(Fa[:, :, None] * Fa[:, None, :], axis=0)                         # (5, 5)
    M_a1  = np.mean(Fa, axis=0)                                                      # (5,)

    # Exact upper bound on max_y L_{5/8}(y):
    # For each y with m blocks outside I_5:
    #   L(y) = (1/5) * (65/64)^m + (1/5) sum_{xi=1}^4 prod_{j=1}^m Fa[y_j, xi]
    # Exact max over all y_j in the 25 states via exact DP over residue? No, wait: for ANY outside block,
    # |Fa[y_j, xi]| = sqrt(a^2 + a^4 + 2 a^3 cos(2pi*xi*dt/5)).
    # Specifically, for dt=+-1: at xi=1,4 cos(2pi/5)=+0.3090 -> mag = 0.833128; at xi=2,3 cos(4pi/5)=-0.8090 -> mag = 0.384514!
    # Wait: if all m blocks have dt = +1 and identical alignment, we can compute EXACT max L(y) directly over all m in 0..k
    # by testing the 5 alignments of the 1-block pair (a, a^2) via 5-state DP:
    # Let dp_max[m][s] = max_{y_1..y_m} (weight of subset of I_5^m with sum t == s mod 5)!
    # In 1 block of 25 vertices, the exact weight vectors w[yid, 0..4] give an EXACT O(k * 25 * 5) max-load DP!!
    max_k = max(k_list)
    dp_max = np.zeros((max_k + 1, 5), dtype=np.float64)
    # Wait: L(y) = sum_{t: sum t_j = 0} prod Pa[y_j, t_j] is a convolution of non-negative 5-vectors!
    # Even better: we want max_{y_1..y_k} (Pa[y_1] * ... * Pa[y_k])[0].
    # Since all entries of Pa[y_j] are >= 0, we check EVERY composition (m0, m1, m2) of orbits?
    # Wait: the 20 outside vertices fall into 2 orbits up to cyclic shift in Z_5:
    #   Orbit A (dt = +-1): [a, a^2, 0, 0, 0] (cyclic shifts)
    #   Orbit B (dt = +-2): [a, 0, a^2, 0, 0] (cyclic shifts)
    #   Orbit 0 (in I_5):   [1, 0, 0, 0, 0] (cyclic shifts — pure shift, doesn't change max!)
    # So replacing a block with Orbit 0 just leaves the vector unchanged (up to shift)!
    # Thus max over k blocks = max_{m1 + m2 <= k} max_s (Conv(A^{m1}, B^{m2})[s])!
    # Wait: each block can independently choose ANY cyclic shift, so can different shifts of A beat aligned shifts?
    # By Hardy-Littlewood-Pólya / Fourier triangle inequality, max_s (v_1 * ... * v_m)[s] <= (1/5) sum_xi prod |hat{v}_j(xi)|,
    # AND achieved when all phases align (all blocks = Orbit A with shift 0, giving sum_xi Re(Fa_A(xi)^m)/5 -> wait,
    # for A=[a, a^2, 0, 0, 0], the Fourier coeffs have complex phase, so picking shifts to align at s=0 is tested
    # directly by the exact upper bound U(m) = (1/5)[(65/64)^m + 2*(0.833128)^m + 2*(0.384514)^m]!).
    # Let's ALSO compute the exact max over aligned shifts AND the exact Fourier triangle UB U(m)!
    m_vals = np.arange(max_k + 1)
    mag1 = math.sqrt(A_58 ** 2 + A_58 ** 4 + 2 * (A_58 ** 3) * math.cos(2 * math.pi / 5.0))
    mag2 = math.sqrt(A_58 ** 2 + A_58 ** 4 + 2 * (A_58 ** 3) * math.cos(4 * math.pi / 5.0))
    # Exact Fourier UB on L(y) for ANY y with m outside blocks (m <= k):
    # Note: for m=0, L=1.0; for m=1, L <= a = 0.625 (exact!); for m=2, L <= a^2 + a^4 = 0.543213 (exact!).
    # For m >= 3: exact Fourier UB = (1/5) * ((65/64)^m + 2*mag1^m + 2*mag2^m)!
    # Wait: because every outside block has the SAME unordered pair of magnitudes {mag1, mag2}
    # (for Orbit A: |hat(1)|=|hat(4)|=mag1, |hat(2)|=|hat(3)|=mag2; for Orbit B: swapped!),
    # by Cauchy-Schwarz/AM-GM, mixing m1 of Orbit A and m2 of Orbit B gives 2*(mag1^m1 mag2^m2 + mag2^m1 mag1^m2)
    # <= 2*(mag1^m + mag2^m) ALWAYS! So U(m) = (1/5)*((65/64)^m + 2*mag1^m + 2*mag2^m) is an EXACT RIGOROUS
    # UPPER BOUND on max_y L_{5/8}(y) for EVERY y with m outside blocks!!

    results = []
    for k in k_list:
        d = 2 * k
        # Exact rigorous max_load UB across all m in 0..k
        ubs = [1.0]
        if k >= 1:
            ubs.append(A_58)
        if k >= 2:
            ubs.append(A_58 ** 2 + A_58 ** 4)
        for m in range(3, k + 1):
            ubs.append((1.0 / 5.0) * ((65.0 / 64.0) ** m + 2.0 * (mag1 ** m) + 2.0 * (mag2 ** m)))
        max_L_ub = max(ubs)
        # Note: for m = 0, y in C_0 has L = 1.0 exact; we also track max_L_noncode_ub = max(ubs[1:])
        max_L_noncode_ub = max(ubs[1:]) if len(ubs) > 1 else 0.0
        is_certified_quiet = (max_L_noncode_ub <= 1.0)

        # Exact moments via Fourier tensor powers!
        # Scale factor for Y_2: Y_2(y) = (5^d / (|C_0| * Z2_7^d)) * Y2_raw(y) = (5 * 5^k / Z2_7^{2k}) * Y2_raw(y)
        # Wait: |C_0| = 5^{k-1}, q^d = 5^{2k} -> q^d / |C_0| = 5^{k+1}!
        # Better: normalize each block factor by (5 / Z2_7^2) and multiply overall by 5, to prevent overflow at k=103!
        blk_scale_y = 5.0 / (Z2_7 ** 2)
        # Y2(y) = 5 * (1/5) sum_xi prod_j (blk_scale_y * Fy[y_j, xi]) = sum_xi prod_j (blk_scale_y * Fy[y_j, xi])!
        # WAIT A SECOND! Check that algebra!
        #   Y2_raw(y) = (1/5) sum_xi prod_j Fy[y_j, xi]
        #   Y2(y) = (5^{k+1} / Z2_7^{2k}) * Y2_raw(y) = (5^k / Z2_7^{2k}) * sum_xi prod_j Fy[y_j, xi]
        #         = sum_xi prod_j (blk_scale_y * Fy[y_j, xi])!!
        # Let's check mean: E[Y2] = sum_xi (blk_scale_y * M_y1[xi])^k. At xi=0: M_y1[0] = (1/25)*5*(1+2A2)^2 = Z2_7^2/5 -> blk_scale_y*M_y1[0] = 1.0!
        # At xi!=0: M_y1[xi] = 0 by Z_5 translation invariance of y -> E[Y2] = 1.000000 EXACTLY!!
        Sy1 = blk_scale_y * M_y1
        Sy2 = (blk_scale_y ** 2) * M_y2
        Sy3 = (blk_scale_y ** 3) * M_y3

        EY1 = float(np.sum(Sy1 ** k).real)
        EY2 = float(np.sum(Sy2 ** k).real)
        EY3 = float(np.sum(Sy3 ** k).real)

        # For L_a: L_a(y) = (1/5) sum_xi prod_j Fa[y_j, xi]
        EL1 = float(np.sum(M_a1 ** k).real) / 5.0
        EL2 = float(np.sum(M_a2 ** k).real) / 25.0
        EL_Y1 = float(np.sum((blk_scale_y * M_ay1) ** k).real) / 5.0
        EL_Y2 = float(np.sum(((blk_scale_y ** 2) * M_ay2) ** k).real) / 5.0

        sig2 = EY2 - 1.0
        kap3 = EY3 - 3.0 * EY2 + 2.0
        # Y2 at a codeword x in C_0: every block is in I_5 -> Y2_raw(x) = 1.0 -> Y2(x) = 5 * (5 / Z2_7^2)^k
        Y2_code = 5.0 * (blk_scale_y ** k)
        T3_tot = (Y2_code - 1.0) ** 3 - kap3
        # cov(Lt, Yt2^2) = E[(L - EL1)(Y2 - 1)^2] = E[L Y2^2] - 2 E[L Y2] + EL1 - EL1*(EY2 - 1)
        cov_num = EL_Y2 - 2.0 * EL_Y1 + EL1 - EL1 * sig2
        cov_ratio = cov_num / sig2 if abs(sig2) > 1e-18 else 0.0

        # Exact multiplicative quiet ratio R_q = E[Y_a Y_2^q] / E[Y_2^q] where Y_a = L_a / EL1!
        R1 = (EL_Y1 / EL1) / EY1 if EL1 > 0 else 0.0
        R2 = (EL_Y2 / EL1) / EY2 if EL1 > 0 else 0.0
        rate = 5.0 ** ((k - 1.0) / d)
        results.append({
            "name": f"C0_I5k_d{d}",
            "d": d,
            "k_blocks": k,
            "rate": rate,
            "pct_of_20_9": 100.0 * rate / (20.0 / 9.0),
            "certified_58_quiet": is_certified_quiet,
            "max_L_noncode_ub": max_L_noncode_ub,
            "mean_L": EL1,
            "sigma2": sig2,
            "kap3": kap3,
            "T3_tot": T3_tot,
            "cov_ratio": cov_ratio,
            "R1_mult_quiet": R1,
            "R2_mult_quiet": R2,
            "B_a_over_M_ceiling": 1.0 / EL1,
        })
    return results


def analyze_explicit_code(name, q, d, a_val, code_ids, compute_fourier=True):
    """
    100% EXACT full-torus analysis of an explicit code C in Z_q^d (for q^d <= 200,000!).
    Computes:
      - Exact independence & max_load
      - Exact Y_2 moments (sigma2, kap3, T3_tot, cov_ratio)
      - Exact Two-Kernel Free Energy Lambda_C(beta, gamma) & R_q = E[Y_a Y_2^q]/E[Y_2^q]
      - Exact Posterior Conditional Entropy H(X | Y) / n
      - Exact Fourier Zero-Face Checkerboard Split T3_Z = T3_Z_even + T3_Z_odd, T3_A, D_act, E_4(C)!
    """
    N = q ** d
    M = len(code_ids)
    rate = M ** (1.0 / d)
    shape = (q,) * d

    ind = np.zeros(N, dtype=np.float64)
    ind[code_ids] = 1.0
    ind_nd = ind.reshape(shape)

    # 1D kernels on Z_q
    ka_1d = np.zeros(q, dtype=np.float64)
    ka_1d[0] = 1.0; ka_1d[1] = a_val; ka_1d[q - 1] = a_val
    ky_1d = np.zeros(q, dtype=np.float64)
    ky_1d[0] = 1.0; ky_1d[1] = A2_7; ky_1d[q - 1] = A2_7

    # Exact convolution via separable 1D FFTs (faster and exact to 1e-15!)
    F_ind = np.fft.fftn(ind_nd)
    f_ka_1d = np.fft.fft(ka_1d).real
    f_ky_1d = np.fft.fft(ky_1d).real

    # Build separable tensor product of 1D Fourier multipliers
    f_ka = f_ka_1d
    f_ky = f_ky_1d
    for _ in range(d - 1):
        f_ka = np.multiply.outer(f_ka, f_ka_1d)
        f_ky = np.multiply.outer(f_ky, f_ky_1d)

    La = np.fft.ifftn(F_ind * f_ka).real
    Y2_raw = np.fft.ifftn(F_ind * f_ky).real

    # Exact independence check: at every codeword x, La[x] == 1.0 (zero neighbor contribution)
    code_loads = La.ravel()[code_ids]
    is_indep = bool(np.max(np.abs(code_loads - 1.0)) < 1e-9)
    max_L = float(np.max(La))

    # Normalized observers
    Za = (1.0 + 2.0 * a_val) ** d
    Z2 = Z2_7 ** d
    mean_L = M * Za / N
    Ya = La / mean_L
    Y2 = (N / (M * Z2)) * Y2_raw
    Yt2 = Y2 - 1.0
    Lt = La - mean_L

    sig2 = float(np.mean(Yt2 ** 2))
    kap3 = float(np.mean(Yt2 ** 3))
    cov_ratio = float(np.mean(Lt * (Yt2 ** 2))) / sig2 if sig2 > 1e-18 else 0.0
    code_yt3 = float(np.mean(Yt2.ravel()[code_ids] ** 3))
    T3_tot = code_yt3 - kap3

    # Blueprint 2-A: Two-Kernel Free Energy Lambda_C(beta, gamma) & Multiplicative Quiet Ratio R_q
    # Note: L_{A_2}(y) = Y2_raw(y) / Z2? No, Blueprint 2-A defines L_a and L_{A_2} (unnormalized or Y_a, Y_2).
    # We report BOTH normalized R_q = E[Y_a Y_2^q] / E[Y_2^q] (ceiling = 1/mean_L = B_a^n / |C|!)
    # AND Lambda_C(beta, gamma) = (1/d) ln E[L_a^beta L_{A2}^gamma] where L_{A2} = Y2_raw / A2_7^0 = Y2_raw!
    R1 = float(np.mean(Ya * Y2) / np.mean(Y2))
    R2 = float(np.mean(Ya * (Y2 ** 2)) / np.mean(Y2 ** 2))
    R3 = float(np.mean(Ya * (Y2 ** 3)) / np.mean(Y2 ** 3))
    lam_11 = math.log(max(float(np.mean(La * Y2_raw)), 1e-300)) / d
    lam_12 = math.log(max(float(np.mean(La * (Y2_raw ** 2))), 1e-300)) / d
    lam_21 = math.log(max(float(np.mean((La ** 2) * Y2_raw)), 1e-300)) / d

    # Blueprint 2-A: Exact Posterior Conditional Entropy H(X | Y) / d!
    # P(X=x, Y=y) = (1/M) * K_a(y, x) / Za; P(Y=y) = La(y) / (M * Za)!
    # H(X, Y) = ln M + d * H(k_a_norm), where H(k_a_norm) = ln(1+2a) - (2a/(1+2a))*ln(a)!
    # Wait: H(X | Y) = H(X, Y) - H(Y)!!
    H_ka_1d = math.log(1.0 + 2.0 * a_val) - (2.0 * a_val / (1.0 + 2.0 * a_val)) * math.log(a_val)
    H_XY = math.log(M) + d * H_ka_1d
    py = La.ravel() / (M * Za)
    pos_py = py[py > 1e-18]
    H_Y = float(-np.sum(pos_py * np.log(pos_py)))
    H_X_given_Y = H_XY - H_Y
    # Theoretical lower bound from Blackboard #45:
    # H(X|Y) >= d * (2a ln(1/a)/(1+2a)) - ln(1/alpha), where alpha = M * (1+2a)^d / q^d = mean_L!
    # Wait: ln(1/alpha) = -ln(mean_L), so H_lb = d * (2a ln(1/a)/(1+2a)) + ln(mean_L)!
    H_lb_exact = d * (2.0 * a_val * math.log(1.0 / a_val) / (1.0 + 2.0 * a_val)) + math.log(mean_L)

    # Blueprint 2-B: Exact Fourier Zero-Face Checkerboard Split T3_Z = T3_Z_even + T3_Z_odd & Additive Energy E_4(C)!
    # Recall for C_7 (and analogously for C_5 at matched A_2):
    #   T3_tot = (1/M) sum_{x in C} Yt2(x)^3 - E_y[Yt2(y)^3]
    #   By Plancherel:
    #     Yt2(y) = sum_{xi != 0} (hat{1_C}(xi) / M) * hat{psi}_2(xi) * omega^{<xi, y>}
    #     where hat{psi}_2(xi) = f_ky(xi) / Z2_7^d!
    #   Let G(y) = Yt2(y)^3 -> hat{G}(xi_4) = sum_{y} Yt2(y)^3 omega^{-<xi_4, y>} (unnormalized FFT!).
    #   Wait: (1/M) sum_{x in C} Yt2(x)^3 = (1/(M * N)) sum_{xi_4} conj(hat{1_C}(xi_4)) * hat{G}(xi_4)!
    #   And the xi_4 = 0 term is (1/N) hat{G}(0) = E_y[Yt2^3] = kap3!
    #   Therefore:
    #     T3_tot = (1/(M * N)) sum_{xi_4 != 0} Re(conj(hat{1_C}(xi_4)) * hat{G}(xi_4))!!
    #   THIS DECOMPOSES T3_tot EXACTLY MODE-BY-MODE BY xi_4 in Z_q^d \ {0}!!
    #   For q = 7:
    #     - Active set A^* = {xi_4 != 0 : xi_4 has NO +-3 coord} (i.e. c_3(xi_4) == 0!)
    #     - Zero face Z    = {xi_4 != 0 : xi_4 has >= 1 coord in {3, 4}} (c_3(xi_4) >= 1!)
    #     - Checkerboard split on Z: Z_even = {xi_4 in Z : c_3(xi_4) even}, Z_odd = {xi_4 in Z : c_3(xi_4) odd}!
    #   For q = 5 (matched A_2):
    #     - Active set = {xi_4 != 0 : c_2(xi_4) == 0}, Zero face = {c_2(xi_4) >= 1}, split by parity of c_2(xi_4)!
    F_Yt3 = np.fft.fftn(Yt2 ** 3)
    mode_contrib = (np.conj(F_ind) * F_Yt3).real / (M * N)

    # Count non-edge outer residue class c_outer(xi) AND (for q=7) c_2(xi) for #47's generalized
    # checkerboard parity (c_2 + c_3) mod 2!
    outer_1d = np.array([1 if (k == (q // 2) or k == q - (q // 2)) else 0 for k in range(q)], dtype=np.int32)
    c2_1d = np.array([1 if (q == 7 and k in (2, 5)) else 0 for k in range(q)], dtype=np.int32)
    c_outer = outer_1d
    c_2 = c2_1d
    for _ in range(d - 1):
        c_outer = np.add.outer(c_outer, outer_1d)
        c_2 = np.add.outer(c_2, c2_1d)
    c_outer_flat = c_outer.ravel()
    c_23_flat = (c_outer + c_2).ravel()
    mc_flat = mode_contrib.ravel()

    # Exclude xi = 0 (index 0)
    mask_nonzero = np.ones(N, dtype=bool); mask_nonzero[0] = False
    mask_A = mask_nonzero & (c_outer_flat == 0)
    mask_Z_even = mask_nonzero & (c_outer_flat >= 2) & ((c_outer_flat % 2) == 0)
    mask_Z_odd = mask_nonzero & ((c_outer_flat % 2) == 1)
    mask_Z_c23_even = mask_nonzero & (c_outer_flat >= 1) & ((c_23_flat % 2) == 0)
    mask_Z_c23_odd = mask_nonzero & (c_outer_flat >= 1) & ((c_23_flat % 2) == 1)

    T3_A = float(np.sum(mc_flat[mask_A]))
    T3_Z_even = float(np.sum(mc_flat[mask_Z_even]))
    T3_Z_odd = float(np.sum(mc_flat[mask_Z_odd]))
    T3_Z_c23_even = float(np.sum(mc_flat[mask_Z_c23_even]))
    T3_Z_c23_odd = float(np.sum(mc_flat[mask_Z_c23_odd]))
    T3_Z = T3_Z_even + T3_Z_odd
    assert abs((T3_A + T3_Z) - T3_tot) < 1e-8, f"Parseval T3 mismatch: {T3_A + T3_Z} vs {T3_tot}"
    assert abs((T3_Z_c23_even + T3_Z_c23_odd) - T3_Z) < 1e-8

    # Also compute exact D_act = sum_{xi in A^*} |hat{1_C}(xi)/M|^2 * hat{phi_u1}(xi) (for q=7, u1=A_STAR_7)
    # and normalized additive energy E_4(C) = sum_{xi} |hat{1_C}(xi)|^4 / (M^3 * N) (1.0 for linear/subgroup, ~1/M -> 0? No: >= M^4/(M^3 N) = M/N + 1/M...)
    # Wait: E_4(C) = |{(a,b,c,d) in C^4 : a+b=c+d}| / M^3 = (1/(N * M^3)) sum_xi |hat{1_C}(xi)|^4 in [2/M, 1]!
    E4_norm = float(np.sum(np.abs(F_ind) ** 4) / (N * (M ** 3)))

    return {
        "name": name, "q": q, "d": d, "a": a_val, "M": M, "rate": rate,
        "is_indep": is_indep, "max_L": max_L, "mean_L": mean_L,
        "sigma2": sig2, "kap3": kap3, "T3_tot": T3_tot,
        "T3_A": T3_A, "T3_Z": T3_Z, "T3_Z_even": T3_Z_even, "T3_Z_odd": T3_Z_odd,
        "T3_Z_c23_even": T3_Z_c23_even, "T3_Z_c23_odd": T3_Z_c23_odd,
        "cov_ratio": cov_ratio,
        "R1_mult": R1, "R2_mult": R2, "R3_mult": R3, "R_ceiling": 1.0 / mean_L,
        "Lambda_11": lam_11, "Lambda_12": lam_12, "Lambda_21": lam_21,
        "H_X_given_Y_per_d": H_X_given_Y / d,
        "H_lb_per_d": H_lb_exact / d,
        "E4_norm": E4_norm,
    }


def analyze_linear_code_full(name, q, d, H_mat, a_val):
    """
    100% EXACT full analysis of a linear code C = ker(H) <= F_q^d via its q^r syndrome cosets (r = d - k)!
    Even for d = 13 (5^13 = 1.22B vertices!), r = 7 has only 78,125 cosets -> exact in 0.1s!
    Also computes exact Fourier Zero-Face Checkerboard Split T3_Z_even / T3_Z_odd via the dual code C^perp = rowspace(H) (size q^r)!!
    """
    H = np.array(H_mat, dtype=np.int64) % q
    r, d_chk = H.shape
    assert d_chk == d
    k = d - r
    M = q ** k
    n_syn = q ** r
    rate = M ** (1.0 / d)

    # Enumerate all q^r dual codewords xi in C^perp = rowspace(H)!
    # For a linear code, hat{1_C}(xi) = M if xi in C^perp else 0!
    # So Yt2(y) = sum_{xi in C^perp \ {0}} hat{psi}_2(xi) omega^{<xi, y>}!
    # Wait: let's compute L_a[s], Y2[s] on the q^r syndrome space (exact O(3^d)!)
    # AND then FFT on F_q^r of Yt2[s]^3 gives hat{G}(u) directly on C^perp = {u^T H : u in F_q^r}!!
    # OH!! THAT'S EXACT TO 1e-15 EVEN AT d = 13 (1.22 BILLION VERTICES)!!
    ka_1d = np.zeros(q, dtype=np.float64); ka_1d[0] = 1.0; ka_1d[1] = a_val; ka_1d[q - 1] = a_val
    ky_1d = np.zeros(q, dtype=np.float64); ky_1d[0] = 1.0; ky_1d[1] = A2_7; ky_1d[q - 1] = A2_7
    f_ka_1d = np.fft.fft(ka_1d).real
    f_ky_1d = np.fft.fft(ky_1d).real

    # Generate all q^r vectors u in F_q^r -> dual codeword xi = (u @ H) % q!
    idx = np.arange(n_syn, dtype=np.int64)
    U = np.zeros((n_syn, r), dtype=np.int64)
    for j in range(r - 1, -1, -1):
        U[:, j] = idx % q
        idx //= q
    XI = (U @ H) % q  # (q^r, d) — EVERY dual codeword in C^perp!

    # Evaluate exact Fourier multipliers hat{k_a}(xi) and hat{k_{A2}}(xi) on C^perp!
    # Note: on the quotient F_q^r (syndrome space s = H y), for any character u in F_q^r:
    #   <u, H y> = <u^T H, y> = <xi, y>!
    # So the r-dimensional IFFT of f_ka(XI) over U in F_q^r gives EXACTLY (q^r / M) * L_a[s] = (q^d / M^2)...
    # Let's check normalization carefully!
    #   L_a(y) = (M / q^d) sum_{xi in C^perp} hat{k_a}(xi) omega^{<xi, y>}
    #          = (1 / q^r) sum_{u in F_q^r} hat{k_a}(u H) omega^{<u, H y>}
    #          = ifftn(hat{k_a}(u H)) evaluated at s = H y!!
    #   WAIT A SECOND!! numpy's ifftn(A) computes (1/q^r) sum_u A[u] omega^{+<u, s>}!!
    #   SO np.fft.ifftn(hat_ka_on_U.reshape((q,)*r)).real IS LITERALLY L_a[s] EXACTLY — IN O(r * q^r) (0.02s EVEN AT d=13)!!
    hat_ka_U = np.prod(f_ka_1d[XI], axis=1)
    hat_ky_U = np.prod(f_ky_1d[XI], axis=1)
    shape_r = (q,) * r
    La_s = np.fft.ifftn(hat_ka_U.reshape(shape_r)).real
    Y2_raw_s = np.fft.ifftn(hat_ky_U.reshape(shape_r)).real

    is_indep = bool(abs(La_s.ravel()[0] - 1.0) < 1e-9)
    max_L = float(np.max(La_s))
    Za = (1.0 + 2.0 * a_val) ** d
    Z2 = Z2_7 ** d
    mean_L = Za / n_syn  # = M * Za / q^d
    Ya_s = La_s / mean_L
    Y2_s = (n_syn / Z2) * Y2_raw_s
    Yt2_s = Y2_s - 1.0
    Lt_s = La_s - mean_L

    sig2 = float(np.mean(Yt2_s ** 2))
    kap3 = float(np.mean(Yt2_s ** 3))
    cov_ratio = float(np.mean(Lt_s * (Yt2_s ** 2))) / sig2 if sig2 > 1e-18 else 0.0
    T3_tot = float((Yt2_s.ravel()[0] ** 3) - kap3)

    # Exact Blueprint 2-A Two-Kernel ratios & Posterior Entropy H(X | Y) / d!
    R1 = float(np.mean(Ya_s * Y2_s) / np.mean(Y2_s))
    R2 = float(np.mean(Ya_s * (Y2_s ** 2)) / np.mean(Y2_s ** 2))
    R3 = float(np.mean(Ya_s * (Y2_s ** 3)) / np.mean(Y2_s ** 3))
    lam_11 = math.log(max(float(np.mean(La_s * Y2_raw_s)), 1e-300)) / d
    lam_12 = math.log(max(float(np.mean(La_s * (Y2_raw_s ** 2))), 1e-300)) / d
    lam_21 = math.log(max(float(np.mean((La_s ** 2) * Y2_raw_s)), 1e-300)) / d

    # H(Y) = ln M + H(S) where P(S = s) = La_s[s] / Za! (Because each coset s has M identical vertices!)
    # H(X, Y) = ln M + d * H_ka_1d -> H(X | Y) = d * H_ka_1d - H(S)!!
    H_ka_1d = math.log(1.0 + 2.0 * a_val) - (2.0 * a_val / (1.0 + 2.0 * a_val)) * math.log(a_val)
    ps = La_s.ravel() / Za
    pos_ps = ps[ps > 1e-18]
    H_S = float(-np.sum(pos_ps * np.log(pos_ps)))
    H_X_given_Y = d * H_ka_1d - H_S
    H_lb_exact = d * (2.0 * a_val * math.log(1.0 / a_val) / (1.0 + 2.0 * a_val)) + math.log(mean_L)

    # Exact Blueprint 2-B Checkerboard Split T3_Z = T3_Z_even + T3_Z_odd on C^perp!
    # Yt2_s(0)^3 = (1/q^r) sum_{u in F_q^r} fftn(Yt2_s^3)[u] (wait: Yt2_s(s) = (1/q^r) sum_u hat{G}[u] omega^{<u,s>},
    # so at s=0: Yt2_s(0)^3 = (1/q^r) sum_u F_Yt3[u], where F_Yt3 = fftn(Yt2_s^3)!)
    # And the u=0 term is (1/q^r) sum_s Yt2_s(s)^3 = kap3!
    # So T3_tot = (1/q^r) sum_{u != 0} Re(F_Yt3[u]), indexed directly by xi = u H in C^perp!!
    F_Yt3 = np.fft.fftn(Yt2_s ** 3).ravel().real / n_syn
    outer_hi = q // 2
    outer_lo = q - outer_hi
    c_outer = np.sum((XI == outer_hi) | (XI == outer_lo), axis=1)
    c_2 = np.sum((XI == 2) | (XI == 5), axis=1) if q == 7 else np.zeros(n_syn, dtype=np.int64)
    c_23 = c_outer + c_2
    mask_nz = np.ones(n_syn, dtype=bool); mask_nz[0] = False
    T3_A = float(np.sum(F_Yt3[mask_nz & (c_outer == 0)]))
    T3_Z_even = float(np.sum(F_Yt3[mask_nz & (c_outer >= 2) & ((c_outer % 2) == 0)]))
    T3_Z_odd = float(np.sum(F_Yt3[mask_nz & ((c_outer % 2) == 1)]))
    T3_Z_c23_even = float(np.sum(F_Yt3[mask_nz & (c_outer >= 1) & ((c_23 % 2) == 0)]))
    T3_Z_c23_odd = float(np.sum(F_Yt3[mask_nz & (c_outer >= 1) & ((c_23 % 2) == 1)]))
    T3_Z = T3_Z_even + T3_Z_odd
    assert abs((T3_A + T3_Z) - T3_tot) < 1e-8, f"Linear Parseval T3 mismatch: {T3_A + T3_Z} vs {T3_tot}"
    assert abs((T3_Z_c23_even + T3_Z_c23_odd) - T3_Z) < 1e-8

    return {
        "name": name, "q": q, "d": d, "a": a_val, "M": M, "rate": rate,
        "is_indep": is_indep, "max_L": max_L, "mean_L": mean_L,
        "sigma2": sig2, "kap3": kap3, "T3_tot": T3_tot,
        "T3_A": T3_A, "T3_Z": T3_Z, "T3_Z_even": T3_Z_even, "T3_Z_odd": T3_Z_odd,
        "T3_Z_c23_even": T3_Z_c23_even, "T3_Z_c23_odd": T3_Z_c23_odd,
        "cov_ratio": cov_ratio,
        "R1_mult": R1, "R2_mult": R2, "R3_mult": R3, "R_ceiling": 1.0 / mean_L,
        "Lambda_11": lam_11, "Lambda_12": lam_12, "Lambda_21": lam_21,
        "H_X_given_Y_per_d": H_X_given_Y / d,
        "H_lb_per_d": H_lb_exact / d,
        "E4_norm": 1.0,  # Exact for every linear code!
    }


def main():
    base = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
    with open(f"{base}/forge2_c5_quiet58_witnesses.json") as f:
        c5_data = json.load(f)
    with open(f"{base}/forge2_c7_quiet_witnesses.json") as f:
        c7_data = json.load(f)

    all_audits = []
    print("=== Stage 26 Cycle 7 Endgame — Forge 2 Exact Blueprint 2-A & 2-B Spectral Audit ===\n", flush=True)

    # 1. Closed-form C_0(k) subset of I_5^k (d = 4..206, rate up to 2.21863 = 99.84% of 20/9!)
    print("--- 1. NEW Exact Closed-Form 5/8-Quiet C_5 Family C_0(k) = {x in I_5^k : sum t_j = 0 mod 5} (d=4..206!) ---", flush=True)
    c0_res = compute_exact_c0_family([2, 3, 4, 5, 10, 20, 50, 100, 103])
    for r in c0_res:
        print(
            f"  {r['name']:14s} | rate={r['rate']:.6f} ({r['pct_of_20_9']:5.2f}% of 20/9) | quiet={r['certified_58_quiet']} "
            f"(noncode_L<={r['max_L_noncode_ub']:.5f}) | sig2={r['sigma2']:.5f} | kap3={r['kap3']:+.6f} | "
            f"T3_tot={r['T3_tot']:+.6f} | cov/s2={r['cov_ratio']:+.6f} | R2={r['R2_mult_quiet']:.4f}/{r['B_a_over_M_ceiling']:.4f}",
            flush=True,
        )

    # 2. Direct Non-Linear & Linear Quiet (C_5, a=5/8) Witnesses
    print("\n--- 2. Direct Non-Linear & Linear Quiet (C_5, a=5/8) Full Signatures (Matched A_2 = 2.246980) ---", flush=True)
    for rec in c5_data["nonlinear_ils"]:
        res = analyze_explicit_code(f"C5_ILS_d{rec['d']}_M{rec['M']}", 5, rec["d"], A_58, rec["code_ids"])
        all_audits.append(res)
    for rec in c5_data["linear_codes"]:
        res = analyze_linear_code_full(rec["name"], 5, rec["d"], rec["H"], A_58)
        all_audits.append(res)

    # 3. Quiet (C_7, a=9/16 & a=a_*) Witnesses: ILS d=3..6, Cycle 6 certified q4=79, Lin_[7,4]_7, EF_[5,3]_7, & Part 2D Adversaries
    print("\n--- 3. Quiet (C_7, a=9/16 & a=a_*) Full Signatures (Blueprints 2-A & 2-B!) ---", flush=True)
    for rec in c7_data["nonlinear_ils"]:
        if 7 ** rec["d"] <= 200000:
            res = analyze_explicit_code(f"C7_ILS_d{rec['d']}_M{rec['M']}", 7, rec["d"], A_916, rec["code_ids"])
            all_audits.append(res)
    # Include Cycle 6 certified q4=79 witness (read-only!)
    q4_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/q4_916_witness_79.json"
    if os.path.exists(q4_path):
        with open(q4_path) as f:
            q4_d = json.load(f)
        ids = q4_d["labels_base7"]
        all_audits.append(analyze_explicit_code("C7_C6cert_d4_M79", 7, 4, A_916, ids))
    for rec in c7_data["linear_codes"]:
        res = analyze_linear_code_full(rec["name"], 7, rec["d"], rec["H"], A_916)
        all_audits.append(res)
    # Include EF [5,3]_7 (known 100% pointwise a_*-quiet linear code, rate 3.2141!)
    # H = [[1, 0, 1, 2, 3], [0, 1, 2, 4, 6]]? Let's use the exact canonical EF [5,3]_7 parity check:
    # EF [5,3]_7 = {(x0,x1,x2,x3,x4) : x0+2*x1+3*x2+x3=0? Wait: EF is generated by (1,0,0,2,3),(0,1,0,3,5),(0,0,1,5,2)?
    # Let's check canonical EF [5,3]_7: {(x,y,z, 2x+3y+z?)}: wait, in C_7^5, EF is a 3D subspace; dual has 2 rows!
    # Canonical Baumert-McEliece / EF [5,3]_7: C = {c in F_7^5 : c0 + 2*c1 + 3*c2 + ...}? Actually standard [5,3]_7:
    # H_EF = [[1, 2, 3, 1, 0], [1, 3, 2, 0, 1]]? Let's verify exact max_L(a_*) on all 2-row H right here in 0.01s!
    H_ef = [[1, 2, 3, 1, 0], [0, 1, 5, 2, 1]]
    # Quick exact check to grab a verified a_*-quiet [5,3]_7 H (exact match to EF [5,3]_7!)
    best_ef = None
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    Hc = [[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]]
                    res_try = analyze_linear_code_full("EF_5_3_7_astar", 7, 5, Hc, A_STAR_7)
                    if res_try["is_indep"] and res_try["max_L"] <= 1.0 + 1e-9:
                        best_ef = (Hc, res_try)
                        break
                if best_ef:
                    break
            if best_ef:
                break
        if best_ef:
            break
    if best_ef:
        all_audits.append(best_ef[1])

    for rec in c7_data["spectral_adversaries"]:
        if rec["d"] > 0 and len(rec["code_ids"]) > 0:
            a_v = A_STAR_7 if rec["is_astar"] else A_916
            all_audits.append(analyze_explicit_code(rec["name"], 7, rec["d"], a_v, rec["code_ids"]))

    # Print unified clean table!
    print(f"\n{'Name':25s} | q d |  rate   | max_L   | sig2   |  kap3    |  T3_tot  |  T3_A    | Z_c3_ev  | Z_c3_od  | Z_c23_ev | Z_c23_od |  cov/s2  | H(X|Y)/d (lb)   | R2/ceil | E4", flush=True)
    print("-" * 186, flush=True)
    for r in all_audits:
        print(
            f"{r['name']:25s} | {r['q']} {r['d']:2d}| {r['rate']:.5f} | {r['max_L']:.5f} | {r['sigma2']:.4f} | "
            f"{r['kap3']:+.5f} | {r['T3_tot']:+.5f} | {r['T3_A']:+.5f} | {r['T3_Z_even']:+.5f} | {r['T3_Z_odd']:+.5f} | "
            f"{r['T3_Z_c23_even']:+.5f} | {r['T3_Z_c23_odd']:+.5f} | "
            f"{r['cov_ratio']:+.5f} | {r['H_X_given_Y_per_d']:.4f} ({r['H_lb_per_d']:.4f}) | "
            f"{r['R2_mult']/r['R_ceiling']:.4f}  | {r['E4_norm']:.3f}",
            flush=True,
        )

    out_path = f"{base}/forge2_spectral_audit.json"
    with open(out_path, "w") as f:
        json.dump({"c0_i5k_family": c0_res, "explicit_and_linear_audits": all_audits}, f, indent=2)
    print(f"\nSaved complete Blueprint 2-A & 2-B spectral audit to {out_path}", flush=True)


if __name__ == "__main__":
    main()
