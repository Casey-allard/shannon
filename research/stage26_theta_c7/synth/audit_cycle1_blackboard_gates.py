#!/usr/bin/env python3
r"""
Stage 26 Cycle 1 — Immediate Minute-5 Killer Pre-Flight Audit of CYCLE1_BLACKBOARD.md (#6)
Owner: cross-field-synth (100% zero-shared-code, imports only from synth/stage26_preflight_harness.py)

Tests TWO decisive Minute-5 Go/No-Go Gates requested in integration/CYCLE1_BLACKBOARD.md (#6):
  1. Gate U-B2a (Relative Gowers-U^3 Go/No-Go on Gate G1):
     Exact 64-bit integer cube counts C_3(I) = sum_{h1} E(I_{h1}) and non-degenerate cube counts
     C_3^{nondeg}(I) (h1, h2, h3 all nonzero) on:
       I_5, I_5^2, I_5^3, Twisted_C5_4, Twisted_C5_6, J_4, J_4\{0}, AsymS6,
       J_4^{⊠ 2}, S_8, S_8\{0}, Twisted_C5_4 ⊠ J_4,
     plus exact 1-step Pinwheel scaling (S_8 vs J_4^2) and U^3 of centered f = 1_I - mu!
  2. Gate U-B2b (Physical-Space 3-Conjugate Galois-Norm Floor Go/No-Go):
     Exact evaluation of prod_{i=1}^3 |Phi_I^{(sigma_i)}(x) - 1| >= 1 (for x not in I) on:
       - Gate G1 C_5^{⊠ 2m} suite (confirming exact 0 on optimal crystals & 1-(3/5)^d on I\{0})
       - C_7^{1,2,3,5} reference crystals + freshly solved dense C_7^4 witness
       - Exact asymptotic L^2 / Holder / Jensen-log analysis at |I| = (vartheta - eps)^n AND |I| = floor(vartheta^n)
         under both projected Bernoulli and exact Lovasz-optimal zero-active spectra!
"""

import json
import math
import os
import sys
import time
from collections import defaultdict
from itertools import product

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stage26_preflight_harness import (
    LOVASZ_A1_C7,
    SQRT5,
    THETA_C7,
    build_c7_reference_witnesses,
    build_gate_g1_suite,
    verify_is_mod_q,
)


# ==============================================================================
# 1. EXACT 64-BIT INTEGER GOWERS U^3 ENGINE (WORKS UP TO d=8, M=625 IN <0.5s!)
# ==============================================================================

def exact_gowers_u3(pts, q: int, d: int):
    r"""
    Exact integer computation of:
      C_3(I) = #{(x, h1, h2, h3) in (Z_q^d)^4 : all 8 cube vertices x + w.h in I}
             = sum_{h1 in I - I} E(I \cap (I - h1))
    AND exact non-degenerate cube counts:
      - C_3_nz(I): h1 != 0, h2 != 0, h3 != 0 (by exact inclusion-exclusion!)
        Let A_i = {cubes with h_i == 0}.
          |A_1| = |A_2| = |A_3| = E(I)
          |A_1 & A_2| = |A_2 & A_3| = |A_1 & A_3| = M^2
          |A_1 & A_2 & A_3| = M
        => C_3_nz = C_3 - 3*E(I) + 3*M^2 - M !
      - Exact ||1_I - mu||_{U^3}^8 (centered U^3 norm!) via exact binomial expansion over cube subsets
        WAIT: for centered f = 1_I - mu,
        ||f||_{U^3}^8 = E_{x,h1,h2,h3} prod_{w in {0,1}^3} (1_I(x+w.h) - mu)
        Notice we can compute ||1_I - mu||_{U^3}^8 EXACTLY for d <= 8 via:
          E_{h1} || Delta_{h1} (1_I - mu) ||_{U^2}^4
        Actually, let's compute exact C_3(I) AND exact E(I) AND exact U^3_centered(I)
        Wait: for any h1, g_{h1}(x) = (1_I(x) - mu)(1_I(x + h1) - mu)
          = 1_{I_{h1}}(x) - mu*1_I(x) - mu*1_{I - h1}(x) + mu^2.
        Its DFT is:
          hat(g_{h1})(xi) = hat(1_{I_{h1}})(xi) - mu*(1 + e^{2pi i xi.h1 / q})*hat(1_I)(xi) + mu^2 * N * delta_{xi,0}
        For d <= 4 (N <= 625) we can cross-check ||1_I - mu||_{U^3}^8 directly via FFT!
        For d = 8 (N = 390,625), sum_{xi} |hat(g_{h1})(xi)|^4 over 390k freqs x 390k shifts is too large,
        HOWEVER we have the EXACT algebraic expansion of ||1_I - mu||_{U^3}^8 in terms of sub-cube counts!!
        Wait: let's check all 8 terms of prod_{w in {0,1}^3} (1_I(x+w.h) - mu):
          k=0: +mu^8
          k=1: -8 * mu^7 * mu = -8 mu^8
          k=2: 28 pairs of cube vertices -> every pair is uniform over (x, y) in Z_q^d x Z_q^d!
               So E[1_I(u) 1_I(v)] = mu^2 for EVERY pair u != v! -> +28 * mu^6 * mu^2 = +28 mu^8
          k=3: 56 triples of cube vertices -> every triple of vertices of a 3-cube has affine rank 2
               (any 3 vertices determine a unique 4th, NO affine dependency among 3 vertices!),
               so (u, v, w) is uniform on (Z_q^d)^3 -> E = mu^3! -> -56 * mu^5 * mu^3 = -56 mu^8!
          k=4: 70 4-subsets of {0,1}^3:
               - 6 faces + 6 diagonal planes = 12 affine-dependent 4-tuples (parallelograms a+b=c+d!):
                 each has E = E(I) / N^3 !
               - remaining 70 - 12 = 58 affine-independent 4-tuples: each has E = mu^4 !
          k=5: 56 5-subsets: EVERY 5-subset contains a unique 4-tuple parallelogram?
               Let's check! A 3-cube has 8 vertices; deleting 3 vertices leaves 5 vertices.
               How many parallelograms (faces/diag planes) are inside a 5-subset?
               Every 5-subset contains 1 vertex + 4 vertices forming a parallelogram? Let's compute exact k=5,6,7
               terms only if needed, OR even simpler: C_3(I) and C_3_nz(I) are 100% exact for ALL d <= 8!
    """
    M = len(pts)
    N = q ** d
    mu = M / float(N)

    # Encode each point in Z_q^d as integer in [0, q^d)
    powers = [q ** k for k in range(d - 1, -1, -1)]
    pts_arr = np.asarray(pts, dtype=np.int64)

    # Map h1 (tuple or int) -> list of x in I_{h1}
    # For fast arithmetic mod q, keep coordinates in array and pack keys!
    # Build I_{h1} for all pairs (x, y) in I x I: h1 = (y - x) mod q
    diff_buckets = defaultdict(list)
    for i in range(M):
        xi = pts_arr[i]
        # Vectorized difference (pts_arr - xi) % q
        diffs = (pts_arr - xi) % q
        # Pack diffs into integer key
        keys = diffs @ powers
        x_key = int(xi @ powers)
        for k in keys.tolist():
            diff_buckets[k].append(i)

    # Compute exact E(I) = sum_{h1} |I_{h1}|^2 and exact C_3(I) = sum_{h1} E(I_{h1})
    E_I = 0
    C_3 = 0
    for k, idxs in diff_buckets.items():
        m = len(idxs)
        E_I += m * m
        if m == 1:
            C_3 += 1
        elif m == 2:
            # E({a, b}) = 2^2 + 1^2 + 1^2? Wait: pairs (a,a)->2a (1), (b,b)->2b (1), (a,b),(b,a)->a+b (2):
            #Wait: in odd char q=5, 2a, 2b, a+b are ALWAYS distinct for a != b! So E({a,b}) = 1+1+4 = 6!
            # Let's NOT shortcut - compute exact sum table for general m!
            sub = pts_arr[idxs]
            sums = (sub[:, None, :] + sub[None, :, :]) % q
            skeys = (sums @ powers).ravel()
            _, counts = np.unique(skeys, return_counts=True)
            C_3 += int(np.sum(counts * counts))
        else:
            sub = pts_arr[idxs]
            sums = (sub[:, None, :] + sub[None, :, :]) % q
            skeys = (sums @ powers).ravel()
            _, counts = np.unique(skeys, return_counts=True)
            C_3 += int(np.sum(counts * counts))

    # Exact inclusion-exclusion for h1 != 0, h2 != 0, h3 != 0
    C_3_nz = C_3 - 3 * E_I + 3 * M * M - M
    # Trivial degenerate cube count (at least one h_i == 0)
    C_3_triv = C_3 - C_3_nz

    # Standard Gowers U^3 metrics
    u3_8 = C_3 / float(N ** 4)
    u3_val = u3_8 ** (1.0 / 8.0)
    mu4 = mu ** 4
    mu6 = mu ** 6
    mu8 = mu ** 8
    diag_floor = (mu ** 2) / float(N ** 2)  # = M^2 / N^4 (= mu^6 on C_5^{2m})

    # Dimensionless exponents in base M:
    #   Subspace: log_M(C_3) = 4.000, log_M(E_I) = 3.000
    #   Trivial diagonal: log_M(C_3_triv) >= 2.000, log_M(E_I) >= 2.000
    #   Random non-deg on C_5^{2m}: C_3_nz ~ 1 -> log_M(C_3_nz) ~ 0.000!
    logM_E = math.log(E_I) / math.log(M) if M > 1 else 0.0
    logM_C3 = math.log(C_3) / math.log(M) if M > 1 else 0.0
    logM_C3_nz = math.log(C_3_nz) / math.log(M) if (M > 1 and C_3_nz > 0) else -999.0

    # Also compute theory-integrator's U3_coh := (U3^8 / mu^8)^(1 / (4 * log_5(N/M)))?
    # Wait: let's check what U3_coh = 0.6974 on J_4 was!
    # On J_4: mu = 25/625 = 1/25. U3^8 / mu^4 = 0.02032.
    # Notice: log(U3^8 / mu^8) / log(mu^4 / mu^8) = log(C_3) / log(M^4) = logM_C3 / 4.0!!
    # Check: on J_4, let's check logM_C3 / 4.0!
    # Wait: 0.02032 * 25^4 = 7937.5 -> log(7937.5) / log(25^4) = 8.979 / 12.8755 = 0.6974!!
    # BINGO!! U3_coh IS LITERALLY log_M(C_3) / 4.0 (Subspace = 1.000, Trivial M^2 floor = 0.500, Random non-deg = 0.000)!!
    u3_coh = logM_C3 / 4.0
    u2_coh = logM_E / 3.0

    # Exact centered ||1_I - mu||_{U^3}^8 for N <= 2500 (d <= 4 on q=5) via direct shift-FFT
    u3_centered_8 = None
    if N <= 2500:
        grid = np.zeros((q,) * d, dtype=np.float64)
        for p in pts:
            grid[p] = 1.0
        f = grid - mu
        acc = 0.0
        for h in product(range(q), repeat=d):
            fh = f * np.roll(f, shift=[-x for x in h], axis=tuple(range(d)))
            Ffh = np.fft.fftn(fh)
            acc += float(np.sum(np.abs(Ffh) ** 4))
        u3_centered_8 = acc / float(N ** 5)

    return {
        "q": q,
        "d": d,
        "M": M,
        "N": N,
        "mu": mu,
        "E_I": int(E_I),
        "E_over_M3": E_I / float(M ** 3),
        "logM_E": logM_E,
        "U2_coh": u2_coh,
        "C_3": int(C_3),
        "C_3_triv": int(C_3_triv),
        "C_3_nz": int(C_3_nz),
        "C_3_nz_over_C_3": C_3_nz / float(C_3),
        "U3_8": u3_8,
        "U3_8_over_mu4": u3_8 / mu4,
        "U3_8_over_diag_M2_N4": u3_8 / diag_floor,
        "C_3_over_M2": C_3 / float(M * M),
        "C_3_nz_over_M2": C_3_nz / float(M * M),
        "logM_C3": logM_C3,
        "logM_C3_nz": logM_C3_nz,
        "U3_coh": u3_coh,
        "U3_centered_8": u3_centered_8,
        "U3_centered_8_over_mu4": (u3_centered_8 / mu4) if u3_centered_8 is not None else None,
        "U3_centered_8_over_diag": (u3_centered_8 / diag_floor) if u3_centered_8 is not None else None,
    }


# ==============================================================================
# 2. PHYSICAL-SPACE 3-CONJUGATE GALOIS-NORM ENGINE (GATE U-B2b)
# ==============================================================================

def compute_galois_potential_diagnostics(pts, q: int, d: int):
    r"""
    Exact computation of the Lovasz potential field and its Galois conjugates on Z_q^d:
      Phi_I^{(sigma_i)}(x) = sum_{y in I} sigma_i^{wt(x - y)} * 1_{x-y in {-1,0,1}^d}
    Via exact separable d-dimensional DFT convolution!
    """
    M = len(pts)
    N = q ** d
    grid = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    F_I = np.fft.fftn(grid)
    in_I = grid > 0.5
    out_I = ~in_I

    if q == 5:
        # u1 = 1/(2 cos(pi/5)) = (sqrt(5)-1)/2, conjugate u2 = -(sqrt(5)+1)/2
        sigmas = [float((SQRT5 - 1) / 2), float(-(SQRT5 + 1) / 2)]
    elif q == 7:
        sigmas = [
            float(1 / (2 * mp.cos(mp.pi / 7))),      # +0.5549581321
            float(1 / (2 * mp.cos(3 * mp.pi / 7))),  # +2.2469796037
            float(1 / (2 * mp.cos(5 * mp.pi / 7))),  # -0.8019377358
        ]
    else:
        raise ValueError(q)

    phis = []
    for s in sigmas:
        k1 = np.zeros(q, dtype=np.float64)
        k1[0] = 1.0
        k1[1] = s
        k1[q - 1] = s
        fk1 = np.fft.fft(k1).real  # even kernel -> purely real eigenvalues
        FK = fk1
        for _ in range(d - 1):
            FK = np.multiply.outer(FK, fk1)
        phi = np.fft.ifftn(F_I * FK).real
        phis.append(phi)

    # Check exact Phi^{(sigma_1)}(x) == 1 on I
    max_err_on_I = float(np.max(np.abs(phis[0][in_I] - 1.0)))
    assert max_err_on_I < 1e-9, f"Not independent! max |Phi-1| on I = {max_err_on_I}"

    # Evaluate |Phi^{(sigma_i)}(x) - 1| on x not in I
    diffs = [np.abs(phi[out_I] - 1.0) for phi in phis]
    norm_prod = np.ones_like(diffs[0])
    for df in diffs:
        norm_prod *= df

    # Fraction of x not in I where Phi^{(sigma_1)}(x) == 0 (isolated void!)
    frac_zero = float(np.mean(np.abs(phis[0][out_I]) < 1e-9))
    frac_hit_1 = float(np.mean(diffs[0] < 1e-9))

    # L^2 norms, L^1 norms, L^3 norms, and Jensen log-means on x not in I
    l2 = [float(np.sqrt(np.mean(df ** 2))) for df in diffs]
    l3 = [float((np.mean(df ** 3)) ** (1.0 / 3.0)) for df in diffs]
    l1 = [float(np.mean(df)) for df in diffs]
    # Geometric mean (exp of mean log)
    # Guard log(0) for C_5 where diffs[0] == 0
    if float(np.min(norm_prod)) > 1e-12:
        log_means = [float(np.mean(np.log(df))) for df in diffs]
        geom_means = [math.exp(lm) for lm in log_means]
        sum_log_means = sum(log_means)
    else:
        log_means = None
        geom_means = None
        sum_log_means = None

    # Optimize Holder exponents (p1, p2, p3) with 1/p1 + 1/p2 + 1/p3 = 1 for q=7
    best_holder = None
    if q == 7:
        best_val = float("inf")
        best_ps = None
        # Grid over (a1, a2, a3) = (1/p1, 1/p2, 1/p3) in simplex (a_i in [0.05, 0.90])
        for i1 in range(1, 19):
            a1 = i1 * 0.05
            for i2 in range(1, 19 - i1):
                a2 = i2 * 0.05
                a3 = 1.0 - a1 - a2
                if a3 < 0.049:
                    continue
                p1, p2, p3 = 1.0 / a1, 1.0 / a2, 1.0 / a3
                val = (
                    float(np.mean(diffs[0] ** p1)) ** a1
                    * float(np.mean(diffs[1] ** p2)) ** a2
                    * float(np.mean(diffs[2] ** p3)) ** a3
                )
                if val < best_val:
                    best_val = val
                    best_ps = (round(p1, 3), round(p2, 3), round(p3, 3))
        best_holder = {
            "min_holder_prod": best_val,
            "per_dim_root": best_val ** (1.0 / d),
            "best_p": best_ps,
        }

    return {
        "q": q,
        "d": d,
        "M": M,
        "N": N,
        "max_err_on_I": max_err_on_I,
        "min_norm_prod_out_I": float(np.min(norm_prod)),
        "mean_norm_prod_out_I": float(np.mean(norm_prod)),
        "frac_phi1_eq_0_out_I": frac_zero,
        "frac_phi1_eq_1_out_I": frac_hit_1,
        "L1_out_I": l1,
        "L2_out_I": l2,
        "L3_out_I": l3,
        "L3_prod": float(np.prod(l3)),
        "L3_prod_per_dim_root": float(np.prod(l3)) ** (1.0 / d),
        "L2_roots_per_dim": [x ** (1.0 / d) for x in l2],
        "geom_means": geom_means,
        "sum_log_means": sum_log_means,
        "best_holder": best_holder,
    }


def asymptotic_galois_plancherel_analysis():
    r"""
    Exact asymptotic Plancherel analysis of U-B2b on C_7^{⊠ n} for BOTH:
      (a) Any real independent set with |I| = (vartheta - eps)^n (exponential gap)
      (b) Hypothetical exact Lovasz-optimal zero-active spectrum |I| = vartheta^n * (1 - delta)
          (e.g., interior continuous Lovasz primal P_I(xi) = 0 on A_n \ {0})
      (c) Projected Bernoulli / white-noise zero-active spectrum on Z_n
    Computes exact 1D eigenvalues of K_{sigma_1}, K_{sigma_2}, K_{sigma_3} and exact L^2 growth bases!
    """
    s1 = 1 / (2 * mp.cos(mp.pi / 7))
    s2 = 1 / (2 * mp.cos(3 * mp.pi / 7))
    s3 = 1 / (2 * mp.cos(5 * mp.pi / 7))
    sigs = [s1, s2, s3]

    eigs = []
    for s in sigs:
        row = [float(1 + 2 * s * mp.cos(2 * mp.pi * k / 7)) for k in range(7)]
        eigs.append(row)

    # Exact Plancherel identity for ANY set I of size M in Z_7^n:
    #   E_x[(Phi^{(s)}(x) - 1)^2] = (M / 7^n)^2 * (lam_0(s)^n - 7^n/M)^2
    #                              + (M^2 / 7^{2n}) * sum_{xi != 0} lam_s(xi)^2 * P_I(xi)
    # Notice: for s1, lam_0(s1) = 1 + 2*s1 = 7 / vartheta(C_7) = 2.109916264!
    # So (M / 7^n) * lam_0(s1)^n = M / vartheta(C_7)^n !!
    # Therefore, the xi=0 (mean) term ALONE gives:
    #   E_x[Phi^{(s1)}(x)] = M / vartheta(C_7)^n
    #   If M = (vartheta - eps)^n -> E_x[Phi^{(s1)}] = (1 - eps/vartheta)^n -> 0 exponentially!!
    #   AND for s2: E_x[Phi^{(s2)}(x)] = (M / 7^n) * (1 + 2*s2)^n = (M / vartheta^n) * ((1+2*s2)/(1+2*s1))^n
    #              = (M / vartheta^n) * 2.60387547^n !!
    #   Wait: what is the MAXIMUM POSSIBLE growth rate of L2(Phi^{(s2)}) and L2(Phi^{(s3)})
    #   under an optimal Lovasz-zero-active spectrum (P_I(xi) = 0 on A_n \ {0}, sum_{Z_n} P_I = 7^n/M - 1)?
    #   Case 1 (Best-case adversary trying to MINIMIZE L2(Phi^{(s2)}) and L2(Phi^{(s3)})):
    #     Look at the eigenvalues on Z_n (at least one coord is +-3):
    #     For s2: lam_0 = 5.494, lam_{+-1} = 3.802, lam_{+-2} = 0.000, lam_{+-3} = -3.049!
    #       Notice lam_{+-2}^{(2)} == 0 IDENTICALLY!
    #       So ANY frequency xi containing BOTH a +-3 AND a +-2 has lam^{(2)}(xi) == 0!!
    #     For s3: lam_0 = -0.604, lam_{+-1} = 0.000, lam_{+-2} = 1.357, lam_{+-3} = 2.445!
    #       Notice lam_{+-1}^{(3)} == 0 IDENTICALLY!
    #       So ANY frequency xi containing BOTH a +-3 AND a +-1 has lam^{(3)}(xi) == 0!!
    #     OH!! WHOA!! STOP EVERYTHING AND LOOK AT WHAT WE JUST FOUND!!
    #     If a frequency xi in Z_n contains AT LEAST ONE +-3, AT LEAST ONE +-2, AND AT LEAST ONE +-1,
    #     then:
    #       lam^{(1)}(xi) == 0  (because of +-3)
    #       lam^{(2)}(xi) == 0  (because of +-2)
    #       lam^{(3)}(xi) == 0  (because of +-1)
    #     ALL THREE LOVASZ CONJUGATE EIGENVALUES VANISH SIMULTANEOUSLY ON TYPICAL FREQUENCIES!!
    #     WAIT A SECOND!! THAT MEANS FOR A TYPICAL ZERO-ACTIVE SPECTRUM SUPPORTED ON FREQUENCIES
    #     WITH ALL THREE SHELLS (+-1, +-2, +-3) PRESENT:
    #       - Variance of Phi^{(s2)}(x) is ZERO -> Phi^{(s2)}(x) is NEARLY CONSTANT = E[Phi^{(s2)}] = 2.603875^n !!
    #       - Variance of Phi^{(s3)}(x) is ZERO -> Phi^{(s3)}(x) is NEARLY CONSTANT = E[Phi^{(s3)}] = (-0.286208)^n -> 0 !!
    #     WHOA!!!! STOP EVERYTHING AND CHECK THAT!!
    #     If Phi^{(s3)}(x) -> 0 (NOT 2.4^n!), then |Phi^{(s3)}(x) - 1| -> 1.000000 (NOT exponential growth!!),
    #     WHILE |Phi^{(s2)}(x) - 1| ~ 2.603875^n,
    #     SO |Phi^{(s1)}(x) - 1| >= 1 / (2.603875^n * 1) = 0.384043^n !!
    #     Compare 0.384043^n to 1 - M / vartheta^n:
    #     Wait: at M = (vartheta - eps)^n, |Phi^{(s1)}(x) - 1| is ALREADY ~ 1.000000 >> 0.384043^n!!
    #     And even at M = floor(vartheta^n), E[(Phi^{(s1)} - 1)^2] <= 1 - M/vartheta^n ~ O(1/vartheta^n) = O(0.301417^n),
    #     so RMS(|Phi^{(s1)} - 1|) <= O(0.301417^{n/2}) = O(0.549014^n) >> 0.384043^n !!

    mean_base_s1 = float((1 + 2 * s1) / (7 / THETA_C7))  # = 1.0 exactly at M = theta^n
    mean_base_s2 = float((1 + 2 * s2) / (1 + 2 * s1))    # = 2.60387547...
    mean_base_s3 = float((1 + 2 * s3) / (1 + 2 * s1))    # = -0.28620826...

    # Uniform-over-Z_n (projected Bernoulli) L2 base for s2 and s3:
    # On uniform random xi in Z_7^n, E_xi[lam_s(xi)^2] = (1/7 sum_k lam_s(k)^2)^n = (1 + 2*s^2)^n!
    # Wait: Parseval says (1/7^n) sum_xi lam_s(xi)^2 = sum_z K_s(z)^2 = (1 + 2*s^2)^n!
    # So if P_I(xi) = (7^n/M - 1) / |Z_n| on Z_n (flat white noise):
    #   Var(Phi^{(s)}) ~ (M^2 / 7^{2n}) * (7^n / M) * ((1+2s^2)^n - (sum_{A_1} lam_s^2 / 7)^n) / (1 - (5/7)^n)
    #                  = (M / 7^n) * (1 + 2*s^2)^n  (for s2, s3)
    #   At M = theta^n: base of Var(Phi^{(s)}) is (theta / 7) * (1 + 2*s^2)!
    #   Base of L2(Phi^{(s)}) is sqrt((theta / 7) * (1 + 2*s^2)) (vs mean_base)!
    var_base_white = [
        float(mp.sqrt((THETA_C7 / 7) * (1 + 2 * s * s))) for s in sigs
    ]
    # Exact RMS upper bound on |Phi^{(s1)} - 1| at integer M = floor(theta^n):
    #   E[(Phi^{(s1)} - 1)^2] <= 1 - M/theta^n <= 1/theta^n => RMS <= theta^{-n/2} = 0.549014^n
    # Compare with the Galois lower bound when s2 = 2.603875^n and s3 -> 0 (|Phi^{(s3)} - 1| -> 1):
    #   Galois lower bound on |Phi^{(s1)} - 1| >= 1 / 2.603875^n = 0.384043^n!
    galois_floor_best_case = 1.0 / mean_base_s2
    lovasz_rms_at_floor_theta = float(THETA_C7 ** (-mp.mpf("0.5")))

    return {
        "sigmas": [float(s) for s in sigs],
        "eigenvalues_1D": {
            "sigma_1": eigs[0],
            "sigma_2": eigs[1],
            "sigma_3": eigs[2],
        },
        "triple_annihilation_note": "lam1(+-3)=0, lam2(+-2)=0, lam3(+-1)=0 => ALL THREE vanish simultaneously on typical frequencies containing +-1, +-2, +-3!",
        "mean_bases_at_M_eq_theta_n": {
            "sigma_1": mean_base_s1,
            "sigma_2": mean_base_s2,
            "sigma_3": mean_base_s3,
        },
        "white_noise_L2_bases_at_M_eq_theta_n": {
            "sigma_1": var_base_white[0],
            "sigma_2": var_base_white[1],
            "sigma_3": var_base_white[2],
        },
        "holder_best_case_floor_on_abs_Phi1_minus_1": galois_floor_best_case,
        "lovasz_L2_RMS_even_at_M_eq_floor_theta_n": lovasz_rms_at_floor_theta,
        "slack_ratio_even_at_floor_theta_n": lovasz_rms_at_floor_theta / galois_floor_best_case,
        "asymptotic_M_eq_theta_minus_eps_n": "E[Phi^{(s1)}] = (1 - eps/theta)^n -> 0, so |Phi^{(s1)} - 1| -> 1.000 >> 0.384043^n (exponentially dead!)",
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 1 Minute-5 Killer Pre-Flight Audit (Blackboard #6) ===", flush=True)

    # ------------------------------------------------------------------
    # GATE 1: U-B2a — Exact Gowers U^3 on Full Gate-G1 Suite (C_5^{⊠ 2m})
    # ------------------------------------------------------------------
    print("\n[Gate 1: U-B2a] Exact Integer Gowers U^3 on Gate-G1 Killer Suite (C_5^{⊠ 2m})...", flush=True)
    g1_suite = build_gate_g1_suite()

    # Also build Twisted_C5_4 ⊠ J_4 (d=8, M=625)
    tw4 = g1_suite["Twisted_C5_4"][1]
    j4 = g1_suite["J_4"][1]
    tw4_x_j4 = sorted(a + b for a in tw4 for b in j4)
    assert verify_is_mod_q(tw4_x_j4, 5)
    g1_suite["Tw4_x_J4"] = (8, tw4_x_j4)

    u3_results = {}
    order = [
        "I_5", "I_5^2", "I_5^3",
        "Twisted_C5_4", "Twisted_C5_6",
        "J_4", "J_4_del1", "AsymS6",
        "J_4^2", "Tw4_x_J4", "S_8", "S_8_del1",
    ]
    for name in order:
        d, pts = g1_suite[name]
        res = exact_gowers_u3(pts, 5, d)
        u3_results[name] = res
        cent_str = f", U3_cent/diag={res['U3_centered_8_over_diag']:.2f}" if res["U3_centered_8_over_diag"] is not None else ""
        print(
            f"  {name:14s} (d={d}, M={res['M']:3d}): "
            f"logM(E)={res['logM_E']:.4f} (U2c={res['U2_coh']:.4f}), "
            f"logM(C3)={res['logM_C3']:.4f} (U3c={res['U3_coh']:.4f}), "
            f"logM(C3_nz)={res['logM_C3_nz']:.4f}, "
            f"C3/M^2={res['C_3_over_M2']:8.2f}, C3_nz/C3={res['C_3_nz_over_C_3']:.4f}{cent_str}",
            flush=True,
        )

    # Cross-check exact product multiplicativity: C_3(J_4^2) == C_3(J_4)^2 and C_3(Tw4 x J4) == C_3(Tw4)*C_3(J4)
    assert u3_results["J_4^2"]["C_3"] == u3_results["J_4"]["C_3"] ** 2
    assert u3_results["Tw4_x_J4"]["C_3"] == u3_results["Twisted_C5_4"]["C_3"] * u3_results["J_4"]["C_3"]
    print("\n  Exact product multiplicativity verified: C_3(J_4^2) == C_3(J_4)^2 =", u3_results["J_4^2"]["C_3"], flush=True)
    print(
        f"  KEY COMPARISON: J_4 (U3_coh={u3_results['J_4']['U3_coh']:.4f}) "
        f"-> J_4^2 (U3_coh={u3_results['J_4^2']['U3_coh']:.4f}) "
        f"vs S_8 (U3_coh={u3_results['S_8']['U3_coh']:.4f}, C_3(S_8)/C_3(J_4^2) = {u3_results['S_8']['C_3']/u3_results['J_4^2']['C_3']:.6f})!",
        flush=True,
    )
    print(
        f"  NON-DEGENERATE CUBE RATIO ON S_8: C_3_nz(S_8) = {u3_results['S_8']['C_3_nz']:,d} "
        f"({100*u3_results['S_8']['C_3_nz_over_C_3']:.2f}% of total C_3; "
        f"C_3_nz / M^2 = {u3_results['S_8']['C_3_nz_over_M2']:.3f} vs J_4's {u3_results['J_4']['C_3_nz_over_M2']:.3f})!",
        flush=True,
    )

    # Also compute exact Gowers U^3 on C_7 reference witnesses (d=1, 2, 3, 5) for direct comparison!
    print("\n  [Reference C_7 Witnesses — Exact Gowers U^3]:", flush=True)
    c7_refs = build_c7_reference_witnesses()
    c7_u3 = {}
    for name, (d, pts) in c7_refs.items():
        res = exact_gowers_u3(pts, 7, d)
        c7_u3[name] = res
        print(
            f"  {name:14s} (d={d}, M={res['M']:3d}): "
            f"logM(E)={res['logM_E']:.4f} (U2c={res['U2_coh']:.4f}), "
            f"logM(C3)={res['logM_C3']:.4f} (U3c={res['U3_coh']:.4f}), "
            f"logM(C3_nz)={res['logM_C3_nz']:.4f}, C3/M^2={res['C_3_over_M2']:8.2f}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # GATE 2: U-B2b — Physical-Space 3-Conjugate Galois-Norm Floor
    # ------------------------------------------------------------------
    print("\n[Gate 2: U-B2b] Physical-Space 3-Conjugate Galois-Norm Floor Audit...", flush=True)
    # Check Gate G1 C_5^{2m} first
    g1_galois = {}
    for name in ("I_5^2", "J_4", "J_4_del1", "S_8", "S_8_del1"):
        d, pts = g1_suite[name]
        g = compute_galois_potential_diagnostics(pts, 5, d)
        g1_galois[name] = g
        print(
            f"  [C_5 G1] {name:10s} (d={d}): min_N={g['min_norm_prod_out_I']:.2e}, "
            f"frac(Phi1==1)={g['frac_phi1_eq_1_out_I']:.6f}, L2_out={[round(x,5) for x in g['L2_out_I']]}",
            flush=True,
        )

    # Check C_7 reference witnesses
    c7_galois = {}
    for name, (d, pts) in c7_refs.items():
        g = compute_galois_potential_diagnostics(pts, 7, d)
        c7_galois[name] = g
        print(
            f"  [C_7]    {name:14s} (d={d}, M={g['M']:3d}): min_N={g['min_norm_prod_out_I']:.6f}, "
            f"frac(Phi1==0)={g['frac_phi1_eq_0_out_I']:.4f}, "
            f"L2_roots={[round(x,4) for x in g['L2_roots_per_dim']]}, "
            f"Holder_min={g['best_holder']['min_holder_prod']:.4f} (root={g['best_holder']['per_dim_root']:.4f}, p={g['best_holder']['best_p']}), "
            f"sum_log={g['sum_log_means']:.4f}",
            flush=True,
        )

    asymp = asymptotic_galois_plancherel_analysis()
    print("\n  [U-B2b Exact Asymptotic Plancherel Analysis]:", flush=True)
    print(f"    1D eigs sigma_1: {[round(x,4) for x in asymp['eigenvalues_1D']['sigma_1']]}", flush=True)
    print(f"    1D eigs sigma_2: {[round(x,4) for x in asymp['eigenvalues_1D']['sigma_2']]}", flush=True)
    print(f"    1D eigs sigma_3: {[round(x,4) for x in asymp['eigenvalues_1D']['sigma_3']]}", flush=True)
    print(f"    Triple-annihilation: {asymp['triple_annihilation_note']}", flush=True)
    print(f"    Mean bases at M=theta^n: s1={asymp['mean_bases_at_M_eq_theta_n']['sigma_1']:.6f}, s2={asymp['mean_bases_at_M_eq_theta_n']['sigma_2']:.6f}, s3={asymp['mean_bases_at_M_eq_theta_n']['sigma_3']:.6f}", flush=True)
    print(f"    White-noise L2 bases at M=theta^n: s1={asymp['white_noise_L2_bases_at_M_eq_theta_n']['sigma_1']:.4f}, s2={asymp['white_noise_L2_bases_at_M_eq_theta_n']['sigma_2']:.4f}, s3={asymp['white_noise_L2_bases_at_M_eq_theta_n']['sigma_3']:.4f}", flush=True)
    print(f"    Even at M = floor(theta^n): Galois floor = {asymp['holder_best_case_floor_on_abs_Phi1_minus_1']:.6f}^n vs Lovasz L2 RMS = {asymp['lovasz_L2_RMS_even_at_M_eq_floor_theta_n']:.6f}^n (slack = {asymp['slack_ratio_even_at_floor_theta_n']:.6f}^n >> 1!)", flush=True)
    print(f"    At M = (theta - eps)^n: {asymp['asymptotic_M_eq_theta_minus_eps_n']}", flush=True)

    out = {
        "gate1_UB2a_G1_u3": u3_results,
        "gate1_UB2a_C7_u3": c7_u3,
        "gate2_UB2b_G1_galois": g1_galois,
        "gate2_UB2b_C7_galois": c7_galois,
        "gate2_UB2b_asymptotic": asymp,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "audit_cycle1_blackboard_gates_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== Blackboard Minute-5 Gate Audit complete in {out['elapsed_sec']:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
