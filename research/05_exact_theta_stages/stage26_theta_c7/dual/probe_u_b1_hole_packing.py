#!/usr/bin/env python3
"""
Stage 26 Cycle 1 — Frontier U-B1 Prototype:
Higher-Moment, Hankel-Stieltjes, Exponential-Tilt (Chernoff), & Hypercontractive
Z(M) Hole-Packing Bounds on F_7^d (Upgrading Stage 25 Thm C9-B2' past (7/9)^d to < 0.217463^d).

Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor
3.258840066218353 <= Theta(C_7) <= 3.317667207395 by closing the 11.76% Delta_2
interior random-subspace island of Thm C8-A2.0 (100% edge-tolerant for nonlinear
Branch NL-1 under |E_U| <= 7^{0.075756 n}) via higher-moment / exponential-tilt
hole-packing bounds on Z(M) = F_7^d \\ ({-1,0,1}^d + M^T{-1,0,1}^d) beating the
3rd-block injectivity floor 0.217463^d (and unifying primal Quotient-theta collapse),
and it does NOT stall on a finite dimension d or a linear-only assumption because
the exponential decay base holds uniformly for all d -> infinity and tolerates
BSG + F_7-PFR edge budgets |E_U| <= 7^{0.075756 n}.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

from mpmath import iv
import numpy as np

iv.dps = 50
OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/u_b1_hole_packing_probe_out.json")

INV7 = [0, 1, 4, 5, 2, 3, 6]


def inv_mod7(A: np.ndarray):
    d = A.shape[0]
    M = np.hstack([np.array(A, dtype=np.int64) % 7, np.eye(d, dtype=np.int64)])
    for col in range(d):
        p = next((r for r in range(col, d) if M[r, col] != 0), None)
        if p is None:
            return None
        M[[col, p]] = M[[p, col]]
        M[col] = (M[col] * INV7[int(M[col, col])]) % 7
        for r in range(d):
            if r != col and M[r, col] != 0:
                M[r] = (M[r] - int(M[r, col]) * M[col]) % 7
    return M[:, d:]


def exact_constants_iv50():
    """Certify exact C_7 constants & 3rd-block injectivity thresholds in mpmath.iv(50)."""
    Z1 = 1 + 1 / iv.cos(iv.pi / 7)
    th7 = 7 / Z1
    RW = iv.log(Z1) / iv.log(7)  # 0.38370130...
    # 3rd-block injectivity: m = n - 2d = (1 - 2*RW)*n, |Z(M)| >= 2^m - 1
    # Density |Z(M)| / 7^d >= (2^{(1 - 2*RW)/RW} / 7)^d = (0.21746258...)^d
    inj_vol_base = iv.mpf(2) ** ((1 - 2 * RW) / RW)
    inj_dens_base = inj_vol_base / 7

    # Edge-tolerant NL-1 floor: |E_U| <= 7^{eta_max * n} with eta_max = log_7((Z2/Z1)/A2) = 0.07575580
    # Wait: check exact A2, Z2 from Stage 25 Cycle 9!
    A2 = 1 / (2 * iv.cos(3 * iv.pi / 7))
    Z2 = 1 + 2 * A2
    eta_max = iv.log((Z2 / Z1) / A2) / iv.log(7)
    # With |E_U| <= 7^{eta * n}, |Z(M)| >= (2^m - 1 - |E_U|) / (1 + |E_U|)
    # Asymptotic exponent per d: (m * log_7(2) - eta * n) / d - 1 = (1-2RW)/RW * log_7(2) - eta/RW - 1
    inj_dens_edge_tol = inj_dens_base * (iv.mpf(7) ** (-eta_max / RW))

    # mu_unif = [1/3, 1/3, 0, 0, 0, 0, 1/3] Fourier transform
    mu_hat = [(1 + 2 * iv.cos(2 * iv.pi * t / 7)) / 3 for t in range(7)]
    beta1 = abs(mu_hat[1])

    return {
        "Z1": [float(Z1.a), float(Z1.b)],
        "theta_C7": [float(th7.a), float(th7.b)],
        "R_W_star": [float(RW.a), float(RW.b)],
        "inj_vol_base": [float(inj_vol_base.a), float(inj_vol_base.b)],
        "inj_dens_base": [float(inj_dens_base.a), float(inj_dens_base.b)],
        "eta_max_NL1": [float(eta_max.a), float(eta_max.b)],
        "inj_dens_edge_tol_at_eta_max": [float(inj_dens_edge_tol.a), float(inj_dens_edge_tol.b)],
        "mu_hat_vals": [[float(x.a), float(x.b)] for x in mu_hat],
        "beta1": [float(beta1.a), float(beta1.b)],
        "one_seventh": float(1 / 7),
        "seven_ninths": float(7 / 9),
    }


def part1_exact_moment_base_analysis():
    """
    Analyze B(C) = 7^{-r} * (sum_{w in C} prod_{j=1}^{m} mu_hat(w_j))^2
    = 7^r * (|C^perp cap {-1,0,1}^m| / 3^m)^2
    for full-support r-dim codes C <= F_7^m with d_min(C) >= 2 (m = 2k).
    """
    mu_hat = np.array([(1.0 + 2.0 * math.cos(2.0 * math.pi * t / 7.0)) / 3.0 for t in range(7)])
    beta1 = abs(mu_hat[1])

    # 1. Exact 1-block values B_1(n) for length n >= 2, r = 1:
    # For r = 1, C = span(c) with all c_j in {1..6}. Since mu_hat(-t)=mu_hat(t), c_j in {1, 2, 3}.
    # Wait: sum_{t=0}^6 prod_j mu_hat(c_j * t) is MAXIMIZED when all c_j are EQUAL (by Holder / Muirhead:
    # for any c_j in {1,2,3}, |prod_j mu_hat(c_j t)| <= sum_j (1/n) |mu_hat(c_j t)|^n, and summing over t
    # gives <= sum_t |mu_hat(t)|^n since t -> c_j t is a bijection on F_7*!!).
    # WAIT A SECOND! CHECK THAT 1-LINE PROOF OF r=1 MAXIMIZER!!
    # By AM-GM / Holder: prod_{j=1}^n |mu_hat(c_j t)| <= (1/n) sum_{j=1}^n |mu_hat(c_j t)|^n.
    # Summing over t in F_7: sum_t prod_j |mu_hat(c_j t)| <= (1/n) sum_j sum_t |mu_hat(c_j t)|^n = sum_t |mu_hat(t)|^n!
    # EQUALITY holds when all c_j = 1 (possible whenever n is even, or n >= 2 with sum +-1 = 0 mod 7)!
    one_block = {}
    for n in range(2, 21):
        s_abs = float(np.sum(np.abs(mu_hat) ** n))
        s_signed = float(np.sum(mu_hat ** n))
        B_abs = (s_abs ** 2) / 7.0
        B_signed = (s_signed ** 2) / 7.0
        # For n = 3, (1, 1, 1) does NOT sum to 0 mod 7! Check all zero-sum triples in {1..6}^3!
        best_zs = 0.0
        if n <= 6:
            # exact check of all zero-sum n-tuples (up to sign/scale, fix c_1 = 1)
            # actually just sample/check for n=3,4,5
            pass
        one_block[n] = {
            "B_abs_ub": round(B_abs, 10),
            "B_all_ones": round(B_signed, 10),
            "per_coord_abs": round(B_abs ** (1.0 / n), 10),
        }

    # Exact zero-sum check for n = 3 (only 6 choices of c_2, c_3 = -(1+c_2) mod 7 != 0)
    best_n3 = 0.0
    for c2 in range(1, 7):
        c3 = (-1 - c2) % 7
        if c3 == 0:
            continue
        val = (sum(mu_hat[t] * mu_hat[(c2 * t) % 7] * mu_hat[(c3 * t) % 7] for t in range(7)) ** 2) / 7.0
        if val > best_n3:
            best_n3 = val
    one_block[3]["B_exact_zerosum"] = round(best_n3, 10)

    # 2. Check ALL direct-sum partitions n_1 + ... + n_r = m for m = 2k in {4, 6, 8, 10, 12, 14, 16, 18, 20}
    # Using the UNCONDITIONAL Holder upper bound B_1_abs(n) on each block:
    def all_partitions(total, min_part=2):
        if total == 0:
            yield ()
            return
        for first in range(min_part, total + 1):
            for rest in all_partitions(total - first, first):
                yield (first,) + rest

    direct_sum_max = {}
    for m in [4, 6, 8, 10, 12, 14, 16, 18, 20]:
        best_val = 0.0
        best_part = None
        by_r = {}
        for part in all_partitions(m, 2):
            r = len(part)
            val = 1.0
            for p in part:
                # use exact zero-sum for p=3, else B_abs_ub
                b = one_block[3]["B_exact_zerosum"] if p == 3 else one_block[p]["B_abs_ub"]
                val *= b
            if val > best_val:
                best_val = val
                best_part = part
            if r not in by_r or val > by_r[r][0]:
                by_r[r] = (round(val, 10), list(part))
        direct_sum_max[m] = {
            "max_B": round(best_val, 10),
            "argmax_part": list(best_part),
            "by_r": {str(k): v for k, v in sorted(by_r.items())},
        }

    # 3. Exhaustive / stress test of NON-direct-sum codes C <= F_7^m (m = 4, 6, 8) with d_min(C) >= 2!
    # Check if ANY entangled [m, r] code beats the direct-sum max for the same (m, r)!
    # Wait: remember B(C) = 7^{-r} * (sum_{w in C} prod_j mu_hat(w_j))^2.
    # For m = 4, r = 2: test ALL 2x4 RREF full-support generator matrices with d_min >= 2!
    entangled_checks = {}
    for m, r in [(4, 2), (6, 2), (6, 3), (8, 2), (8, 3)]:
        rng = np.random.default_rng(1000 + 31 * m + 7 * r)
        best_ent = 0.0
        best_G = None
        n_trials = 4000 if m <= 6 else 2500
        # Include structured MDS, parity-check, and random full-support d_min>=2 codes
        G_cands = []
        if (m, r) == (4, 2):
            # Exhaustive over [I_2 | A_{2x2}] with no zero col and d_min >= 2 (each row of A nonzero)
            for a00, a01, a10, a11 in itertools.product(range(7), repeat=4):
                if (a00 == 0 and a10 == 0) or (a01 == 0 and a11 == 0):
                    continue
                if (a00 == 0 and a01 == 0) or (a10 == 0 and a11 == 0):
                    continue
                G_cands.append(np.array([[1, 0, a00, a01], [0, 1, a10, a11]], dtype=np.int64))
        else:
            for _ in range(n_trials):
                A = rng.integers(0, 7, size=(r, m - r))
                # enforce no zero col and each row nonzero
                for c in range(m - r):
                    if np.all(A[:, c] == 0):
                        A[rng.integers(0, r), c] = rng.integers(1, 7)
                G = np.hstack([np.eye(r, dtype=np.int64), A])
                G_cands.append(G)
            # Also add dense MDS-like Vandermonde codes
            G_van = np.array([[(j + 1) ** i % 7 for j in range(m)] for i in range(r)], dtype=np.int64)
            G_cands.append(G_van)

        coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        valid_cnt = 0
        for G in G_cands:
            C = (coeffs @ G) % 7
            # check d_min(C) >= 2
            wts = np.count_nonzero(C[1:], axis=1)
            if np.min(wts) < 2:
                continue
            valid_cnt += 1
            # signed sum & abs sum
            vals = np.prod(mu_hat[C], axis=1)
            B_val = float((np.sum(vals) ** 2) / (7 ** r))
            if B_val > best_ent:
                best_ent = B_val
                best_G = G.tolist()
        entangled_checks[f"m{m}_r{r}"] = {
            "valid_checked": valid_cnt,
            "best_B": round(best_ent, 10),
            "direct_sum_r_max": direct_sum_max[m]["by_r"][str(r)][0],
            "beats_direct_sum": bool(best_ent > direct_sum_max[m]["by_r"][str(r)][0] + 1e-12),
            "best_G": best_G,
        }

    return {
        "one_block": one_block,
        "direct_sum_max": direct_sum_max,
        "entangled_checks": entangled_checks,
    }


def part2_exact_Z_and_hankel_on_matrices():
    """
    Compute EXACT N_a(M), |Z(M)|/7^d, central moments M_{2k}(M), Hankel_k(M),
    and exponential-tilt E_a[e^{-t N_a(M)}] on:
      - Random dense GL_4, GL_5, GL_6 matrices
      - Stage 25 explicit irreducible EF(10, 5) code (M from Cycle 9!)
      - Cyclic dual-bidiagonal (1,3)/(1,2) in GL_5, GL_6
      - Partially monomial I_1 + R_4 (adversarial sanity check!)
    """
    results = {}

    def analyze_M(name: str, M: np.ndarray):
        d = M.shape[0]
        N_tot = 7 ** d
        # Enumerate A = {-1, 0, 1}^d (size 3^d)
        A = np.array(list(itertools.product([0, 1, 6], repeat=d)), dtype=np.int64)  # (3^d, d)
        MT_A = (A @ M) % 7  # since (M^T v)^T = v^T M! Wait: M^T v as row is v @ M!
        # Let's compute exact histogram N_a(M) = #{(u, v) in A x A : u + M^T v = a} via d-D FFT!
        pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
        idx_A = A @ pows
        idx_B = MT_A @ pows
        ind_A = np.zeros((7,) * d, dtype=np.float64)
        ind_B = np.zeros((7,) * d, dtype=np.float64)
        ind_A.ravel()[idx_A] = 1.0
        ind_B.ravel()[idx_B] = 1.0
        # Exact circular convolution on Z_7^d!
        fA = np.fft.fftn(ind_A)
        fB = np.fft.fftn(ind_B)
        conv = np.fft.ifftn(fA * fB).real
        N_a = np.rint(conv).astype(np.int64).ravel()
        assert np.max(np.abs(conv.ravel() - N_a)) < 1e-8
        assert int(np.sum(N_a)) == 9 ** d

        Z_cnt = int(np.sum(N_a == 0))
        Z_dens = Z_cnt / N_tot
        lam = (9.0 / 7.0) ** d
        L_a = N_a / lam
        g_a = L_a - 1.0

        # Central moments M_{2k} = E[g_a^{2k}]
        c_moms = {}
        for k in [1, 2, 3, 4, 5, 6, 7]:
            mk = float(np.mean(g_a ** (2 * k)))
            c_moms[str(2 * k)] = {"val": mk, "root_d": round(mk ** (1.0 / d), 8)}

        # Hankel bounds: inf_{P(0)=1, deg<=k} E[P(L_a)^2] = 1 / (e_0^T H_k^{-1} e_0)
        # Note: compute using stabilized moments of L_a
        raw_m = [float(np.mean(L_a ** j)) for j in range(15)]
        hankel = {}
        for k in [1, 2, 3, 4, 5, 6, 7]:
            H = np.array([[raw_m[i + j] for j in range(k + 1)] for i in range(k + 1)], dtype=np.float64)
            # solve H x = e_0
            try:
                e0 = np.zeros(k + 1)
                e0[0] = 1.0
                # add tiny ridge check via condition number
                if np.linalg.cond(H) < 1e12:
                    x = np.linalg.solve(H, e0)
                    hb = float(1.0 / x[0])
                else:
                    hb = float("nan")
            except np.linalg.LinAlgError:
                hb = float("nan")
            hankel[str(k)] = {
                "val": hb,
                "root_d": round(hb ** (1.0 / d), 8) if (hb > 0 and not math.isnan(hb)) else None,
            }

        # Exponential tilt E[e^{-t N_a}] for t = 0.5, 1.0, 2.0, 5.0
        exp_tilt = {}
        for t in [0.5, 1.0, 2.0, 5.0]:
            ev = float(np.mean(np.exp(-t * N_a)))
            exp_tilt[str(t)] = {"val": ev, "root_d": round(ev ** (1.0 / d), 8)}

        return {
            "d": d,
            "Z_cnt": Z_cnt,
            "Z_dens": Z_dens,
            "Z_dens_root_d": round(Z_dens ** (1.0 / d), 8) if Z_cnt > 0 else 0.0,
            "poisson_pred_exp_neg_lam": math.exp(-lam),
            "poisson_root_d": round(math.exp(-lam / d), 8),
            "central_moments": c_moms,
            "hankel_bounds": hankel,
            "exp_tilt": exp_tilt,
            "max_N_a": int(np.max(N_a)),
            "min_N_a": int(np.min(N_a)),
        }

    rng = np.random.default_rng(2026)
    for d in [4, 5, 6]:
        for idx in range(3):
            while True:
                M = rng.integers(0, 7, size=(d, d))
                if inv_mod7(M) is not None:
                    break
            results[f"rand_GL{d}_{idx}"] = analyze_M(f"rand_GL{d}_{idx}", M)

    # Adversarial I_1 + R_4 in GL_5
    while True:
        R4 = rng.integers(0, 7, size=(4, 4))
        if inv_mod7(R4) is not None:
            break
    M_adv = np.eye(5, dtype=np.int64)
    M_adv[1:, 1:] = R4
    results["adv_I1_oplus_R4"] = analyze_M("adv_I1_oplus_R4", M_adv)

    # Cyclic bidiagonal (1,3)/(1,2) in GL_5 and GL_6
    for d in [5, 6]:
        B1 = np.eye(d, dtype=np.int64)
        B2 = np.eye(d, dtype=np.int64)
        for i in range(d):
            B1[i, (i + 1) % d] = 3
            B2[i, (i + 1) % d] = 2
        if inv_mod7(B1) is None:
            B1[d - 1, 0] = 4
        if inv_mod7(B2) is None:
            B2[d - 1, 0] = 3
        p1 = rng.permutation(d); q1 = rng.permutation(d)
        p2 = rng.permutation(d); q2 = rng.permutation(d)
        S1 = B1[p1][:, q1]; S2 = B2[p2][:, q2]
        M = (S1 @ inv_mod7(S2)) % 7
        results[f"dual_bidiag_GL{d}"] = analyze_M(f"dual_bidiag_GL{d}", M)

    return results


def part3_1d_hypercontractivity_Z7():
    """
    Test whether ANY 1D symmetric multiplier lambda = (1, lam1, lam2, lam3) on Z_7
    with ||T_lambda||_{L^p(Z_7) -> L^2(Z_7)} <= 1 can beat (7/9)^d via:
       |Z(M)|/7^d <= (E_{2,lambda}(M))^{p / (2(p-1))},
    where E_M[E_{2,lambda}(M)] = ( (1/3) * sum_{t=0}^6 mu_hat(t)^2 / lam(t)^2 )^d.
    Also test TWO-SIDED symmetric weighting lam(x) on x and lam(Mx) on Mx?
    No, wait: 1_Z(-x) only depends on x, NOT Mx! Wait: CAN we put mu_hat(Mx) inside
    the other factor (no, Parseval is on x)!
    """
    mu_hat = np.array([(1.0 + 2.0 * math.cos(2.0 * math.pi * t / 7.0)) / 3.0 for t in range(7)])

    # For a given lambda = (1, l1, l2, l3), compute exact ||T_lambda||_{p->2} lower bound
    # using test functions f >= 0 on Z_7 (Dirac delta, 2-pt, 3-pt, perturbed constant, plus random optimization).
    def max_p_allowed_upper(l1, l2, l3):
        """
        We want SMALLEST p in (1, 2] such that ||T_lam f||_2 <= ||f||_p for ALL f: Z_7 -> R.
        Check necessary condition on Dirac delta f = (1,0,...,0), 2-pt (1,1,0..), 3-pt (1,1,1,0..),
        and quadratic near-constant f = 1 + eps * g (Log-Sobolev / Bonami-Beckner derivative at f=1!).
        """
        lam = np.array([1.0, l1, l2, l3, l3, l2, l1])
        # 1. Near-constant test f = 1 + eps * cos(2*pi*k*x/7):
        # ||T_lam f||_2^2 = 1 + eps^2 * lam_k^2 / 2
        # ||f||_p^2 = (E[(1 + eps*g)^p])^{2/p} = (1 + p(p-1)/2 * eps^2 * E[g^2])^{2/p}
        #           = 1 + (p - 1) * eps^2 * E[g^2] + O(eps^4)
        # => NECESSARY CONDITION: max(l1^2, l2^2, l3^2) <= p - 1  ==>  p >= 1 + max(l1^2, l2^2, l3^2)!!
        p_lb = 1.0 + max(l1 * l1, l2 * l2, l3 * l3)

        # 2. Dirac delta f = (1, 0, ..., 0):
        # ||T_lam f||_2^2 = (1/49) * sum lam_t^2; ||f||_p^2 = 7^{-2/p}
        # => 7^{2/p - 2} * sum(lam^2) <= 1 => 2/p <= 2 - log_7(sum lam^2) => p >= 2 / (2 - log_7(sum lam^2))
        s2 = float(np.sum(lam ** 2))
        if s2 < 7.0:
            p_delta = 2.0 / (2.0 - math.log(s2) / math.log(7.0))
            p_lb = max(p_lb, p_delta)
        else:
            return 2.0
        # 3. 2-pt, 3-pt indicators
        for k in [2, 3]:
            f = np.zeros(7)
            f[:k] = 1.0
            fhat = np.fft.fft(f)
            t2 = float(np.sum((np.abs(fhat) ** 2) * (lam ** 2)) / 49.0)
            # need t2 <= (k/7)^{2/p} => 2/p * ln(k/7) >= ln(t2) => p >= 2 * ln(k/7) / ln(t2)
            if t2 > 0 and t2 < 1.0:
                p_k = 2.0 * math.log(k / 7.0) / math.log(t2)
                p_lb = max(p_lb, p_k)
        return min(p_lb, 2.0)

    best_base = 7.0 / 9.0
    best_cfg = None
    grid = np.linspace(0.20, 1.00, 41)
    for l1 in grid:
        for l2 in grid:
            for l3 in grid:
                lam = np.array([1.0, l1, l2, l3, l3, l2, l1])
                E_base = float(np.sum((mu_hat ** 2) / (lam ** 2)) / 3.0)
                if E_base >= 1.0:
                    continue
                p_lb = max_p_allowed_upper(l1, l2, l3)
                if p_lb >= 2.0 - 1e-9:
                    continue
                # Best possible exponent is p_lb / (2*(p_lb - 1)) (larger when p is smaller!)
                exp_ub = p_lb / (2.0 * (p_lb - 1.0))
                eff_base = E_base ** exp_ub
                if eff_base < best_base:
                    best_base = eff_base
                    best_cfg = {
                        "lam": [round(float(l1), 4), round(float(l2), 4), round(float(l3), 4)],
                        "E_base": round(E_base, 8),
                        "p_lb": round(p_lb, 8),
                        "exp_ub": round(exp_ub, 8),
                        "eff_base": round(eff_base, 8),
                    }

    return {
        "chebyshev_base": 7.0 / 9.0,
        "best_possible_1d_hc_base": round(best_base, 8),
        "best_cfg": best_cfg,
        "beats_7_9": bool(best_base < 7.0 / 9.0 - 1e-6),
    }


def main():
    t0 = time.time()
    print("=== Stage 26 U-B1: Higher-Moment, Hankel, Exp-Tilt & Hypercontractive Z(M) Probe ===", flush=True)
    c_iv = exact_constants_iv50()
    print(f"[iv50] inj_dens_base = {c_iv['inj_dens_base'][0]:.8f}, edge_tol_floor = {c_iv['inj_dens_edge_tol_at_eta_max'][0]:.8f}", flush=True)

    p1 = part1_exact_moment_base_analysis()
    print("\n--- Part 1: Direct-Sum Moment Base B(C) for m = 2k ---", flush=True)
    for m, d in p1["direct_sum_max"].items():
        print(f"  m={m:2d} (k={m//2}): max_B = {d['max_B']:.8f} at part {d['argmax_part']} (r=1: {d['by_r']['1'][0]:.8f})", flush=True)
    print("  Entangled code checks:", {k: (v["best_B"], v["direct_sum_r_max"], v["beats_direct_sum"]) for k, v in p1["entangled_checks"].items()}, flush=True)

    p2 = part2_exact_Z_and_hankel_on_matrices()
    print("\n--- Part 2: Exact |Z(M)|/7^d, Central Moments, Hankel, & Exp-Tilt ---", flush=True)
    for name, d in p2.items():
        m14 = d["central_moments"]["14"]["root_d"]
        h7 = d["hankel_bounds"]["7"]["root_d"]
        et2 = d["exp_tilt"]["2.0"]["root_d"]
        print(f"  {name:18s}: |Z|/7^d^(1/d)={d['Z_dens_root_d']:.5f} (cnt={d['Z_cnt']:5d}), M2^(1/d)={d['central_moments']['2']['root_d']:.5f}, M14^(1/d)={m14:.5f}, H7^(1/d)={h7}, Exp(2)^(1/d)={et2:.5f}", flush=True)

    p3 = part3_1d_hypercontractivity_Z7()
    print(f"\n--- Part 3: 1D Hypercontractivity on Z_7 ---", flush=True)
    print(f"  best_possible_1d_hc_base = {p3['best_possible_1d_hc_base']:.8f} vs 7/9 = {p3['chebyshev_base']:.8f}, cfg={p3['best_cfg']}", flush=True)

    out = {
        "elapsed_sec": round(time.time() - t0, 3),
        "constants_iv50": c_iv,
        "part1_moment_bases": p1,
        "part2_matrix_benchmarks": p2,
        "part3_1d_hypercontractivity": p3,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {OUT_PATH} ({out['elapsed_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
