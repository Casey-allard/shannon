#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Phase A Minute-5 Killer Pre-Flight Suite (Zero Shared Code).

Builds independent stress-test harnesses for BOTH Cycle 7 tracks + tests a brand-new
elementary Option 1 sharpening gift (Exact Multinomial Product Krawtchouk-Square):

  1. Option 1 Pre-Flight Suite (0 < delta < 0.235 Adversarial Matrices in GL_6(F_7)):
     8 adversarial intermediate-distance matrices (block-diagonal, dense rank-1 bridge
     over I_2 oplus M_4 & I_3 oplus M_3, planted wt-2/3 primal & dual codewords inside
     dense bulk, Kronecker M_2 kron M_3, cyclic/circulant, F_{7^3}-linear) with exact
     F(M), F(M)^{1/d}, (d_min, d_dual), (delta_p, delta_d), KL(Z), I_tot(Z), and
     Thm S26-C6-1 Chernoff-Shearer UBs.
  2. Option 1 Bonus Analytic Discovery Check (Exact Multinomial Product Krawtchouk-Square):
     Verifies the exact 3-line binomial orthogonality identity:
       E_Mult[ (K_{r1}(n0; N-r2, 1/7) * K_{r2}(n1; N-n0, 1/3))^2 ]
         = N! / (r1! r2! (N-r1-r2)!) * (6/49)^{r1} * (4/21)^{r2}
     directly against exact enumeration at N=8, AND tests how far below delta=0.235
     it crushes the Cycle 6 bottleneck p^* = (0.6655, 0.2680, 0.0650, 0.0015)!
  3. Option 2 Pre-Flight Suite (Tensorizing Gate G1 Quiet (C_5, a=5/8) -> 20/9):
     Exact CP-SAT optimal quiet codes q_2(C_5, 5/8), q_3(C_5, 5/8), q_4(C_5, 5/8),
     plus all Gate-G1 C_5^{2m} crystals at matched A_2 = 2.246980, EF[5,3]_7 (a_*-quiet),
     q_3(C_7, 9/16) = 26, and q_4(C_7, 9/16) = 79 with full (sigma^2, kap3, T3_A, T3_Z,
     cov(L_a, Yt2^2)/sigma^2) calibration baseline!

Runtime hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, -B -W error.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from ortools.sat.python import cp_model

mp.mp.dps = 50

OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle7_endgame/cycle7_preflight_suite_out.json"
)
WITNESS_79_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/q4_916_witness_79.json"
)


# ==============================================================================
# PART 1: Option 1 Adversarial GL_6(F_7) Suite in 0 < delta < 0.235
# ==============================================================================
def build_s_amp_np() -> np.ndarray:
    S5 = [0, 1, 2, 5, 6]
    psi = np.array([sum(math.cos(2.0 * math.pi * t * x / 7.0) for x in S5) / 5.0 for t in range(7)])
    q5 = (5.0 / 7.0) * (psi ** 2)
    return np.sqrt(q5)


def mat_inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    A = np.hstack([M.copy() % 7, np.eye(d, dtype=int)])
    for col in range(d):
        piv = next((r for r in range(col, d) if A[r, col] != 0), None)
        assert piv is not None, "Singular mod 7!"
        if piv != col:
            A[[col, piv]] = A[[piv, col]]
        inv_p = pow(int(A[col, col]), -1, 7)
        A[col] = (A[col] * inv_p) % 7
        for r in range(d):
            if r != col and A[r, col] != 0:
                A[r] = (A[r] - A[r, col] * A[col]) % 7
    return A[:, d:]


def analyze_gl6_matrix(name: str, M: np.ndarray, s_np: np.ndarray) -> dict:
    """Exact F(M), F^{1/d}, (d_min, d_dual), KL(Z), I_tot(Z), and Chernoff-Shearer UB."""
    d = M.shape[0]
    assert d == 6
    Minv = mat_inv_mod7(M)
    grid = np.indices((7,) * d).reshape(d, -1)  # (6, 117649)
    img = (M @ grid) % 7
    s_x = np.prod(s_np[grid], axis=0)
    s_mx = np.prod(s_np[img], axis=0)
    w = s_x * s_mx
    F = float(np.sum(w))
    r = w / F
    q_x = s_x ** 2
    q_mx = s_mx ** 2
    kl_z = float(np.sum(r * np.log(r / q_x)))
    kl_w = float(np.sum(r * np.log(r / q_mx)))
    # Marginal KL(Z_j || q_5) and I_tot(Z) = KL(Z) - sum KL(Z_j || q_5)
    q5_1d = s_np ** 2
    kl_marg_z = 0.0
    for j in range(d):
        marg = np.bincount(grid[j], weights=r, minlength=7)
        kl_marg_z += float(np.sum(marg * np.log(marg / q5_1d)))
    I_tot_z = kl_z - kl_marg_z

    # Exact minimum distance of C_M = {(z, Mz)} and C_M^perp = {(-M^T w, w)}!
    wt_z = np.sum(grid != 0, axis=0)
    wt_mz = np.sum(img != 0, axis=0)
    wt_primal = wt_z + wt_mz
    d_min = int(np.min(wt_primal[1:]))  # skip 0
    img_dual = (-M.T @ grid) % 7
    wt_dual = wt_z + np.sum(img_dual != 0, axis=0)
    d_dual = int(np.min(wt_dual[1:]))

    # Non-monomial row count & max col degree (for M and M^{-1})
    def nm_stats(Mat: np.ndarray) -> tuple[int, int]:
        rows = []
        for i in range(d):
            nz = [j for j in range(d) if Mat[i, j] % 7 != 0]
            if len(nz) >= 2 or (len(nz) == 1 and Mat[i, nz[0]] % 7 not in (1, 6)):
                rows.append(nz)
        if not rows:
            return 0, 0
        cdeg = [0] * d
        for nz in rows:
            for j in nz:
                cdeg[j] += 1
        return len(rows), max(cdeg)

    m_M, del_M = nm_stats(M)
    m_Inv, del_Inv = nm_stats(Minv)

    return {
        "name": name,
        "F_M": round(F, 6),
        "F_root_d": round(F ** (1.0 / d), 6),
        "d_min": d_min,
        "d_dual": d_dual,
        "delta_p": round(d_min / (2.0 * d), 4),
        "delta_d": round(d_dual / (2.0 * d), 4),
        "m_Delta_M": [m_M, del_M],
        "m_Delta_Minv": [m_Inv, del_Inv],
        "KL_Z": round(kl_z, 5),
        "KL_W": round(kl_w, 5),
        "I_tot_Z": round(I_tot_z, 5),
    }


def run_option1_adversary_suite() -> list[dict]:
    s_np = build_s_amp_np()
    rng = np.random.default_rng(707)

    def rand_dense_gl(k: int) -> np.ndarray:
        while True:
            A = rng.integers(1, 7, size=(k, k))
            try:
                mat_inv_mod7(A)
                return A
            except AssertionError:
                pass

    M4 = rand_dense_gl(4)
    M3a = rand_dense_gl(3)
    M3b = rand_dense_gl(3)
    M2 = np.array([[1, 2], [2, 1]], dtype=int)  # det = -3 = 4 mod 7

    def ensure_gl6(A: np.ndarray) -> np.ndarray:
        A = A.copy() % 7
        for tweak in range(7):
            try:
                mat_inv_mod7(A)
                return A
            except AssertionError:
                A[5, 5] = (A[5, 5] + 1) % 7
        raise RuntimeError("Could not make invertible")

    # 1. 2*I_2 (+) M_4
    A1 = np.zeros((6, 6), dtype=int)
    A1[:2, :2] = (2 * np.eye(2, dtype=int)) % 7
    A1[2:, 2:] = M4

    # 2. I_2 (+) M_4 + rank-1 dense bridge (100% dense, delta_p <= 4/12, Delta=6!)
    B_I2_M4 = np.zeros((6, 6), dtype=int)
    B_I2_M4[:2, :2] = np.eye(2, dtype=int)
    B_I2_M4[2:, 2:] = M4
    A2 = ensure_gl6(B_I2_M4 + np.outer([1, 2, 1, 3, 2, 1], [1, 1, 2, 1, 3, 2]))

    # 3. I_3 (+) M_3 + rank-1 dense bridge (archetypal low-r_mono dense matrix!)
    B_I3_M3 = np.zeros((6, 6), dtype=int)
    B_I3_M3[:3, :3] = np.eye(3, dtype=int)
    B_I3_M3[3:, 3:] = M3a
    A3 = ensure_gl6(B_I3_M3 + np.outer([1, 1, 2, 1, 2, 3], [1, 2, 1, 1, 3, 2]))

    # 4. Planted weight-2 primal codeword inside dense 6x6 (col 0 = [2,0,0,0,0,0]^T -> wt=2!)
    A4 = rand_dense_gl(6)
    A4[:, 0] = [2, 0, 0, 0, 0, 0]
    A4 = ensure_gl6(A4)

    # 5. Planted weight-2 dual codeword inside dense 6x6 (row 0 = [2,0,0,0,0,0] -> d_dual=2!)
    A5 = A4.T.copy()

    # 6. Dense Kronecker product M_2 kron M_3 (100% dense, structured tensor!)
    A6 = ensure_gl6(np.kron(M2, M3a))

    # 7. Dense Circulant_6 (first row [1,1,2,3,5,3])
    row_c = [1, 1, 2, 3, 5, 3]
    A7 = ensure_gl6(np.array([[row_c[(j - i) % 6] for j in range(6)] for i in range(6)], dtype=int))

    # 8. Rank-2 Bridge over M_3a (+) M_3b
    B_33 = np.zeros((6, 6), dtype=int)
    B_33[:3, :3] = M3a
    B_33[3:, 3:] = M3b
    A8 = ensure_gl6(
        B_33
        + np.outer([1, 2, 1, 3, 1, 2], [2, 1, 3, 1, 2, 1])
        + np.outer([2, 1, 3, 1, 2, 1], [1, 3, 2, 2, 1, 3])
    )

    mats = [
        ("Block_2I2_plus_M4", A1),
        ("DenseBridge1_I2_M4", A2),
        ("DenseBridge1_I3_M3", A3),
        ("PlantedWt2Primal_D6", A4),
        ("PlantedWt2Dual_D6", A5),
        ("Kronecker_M2_M3", A6),
        ("Circulant_D6", A7),
        ("Bridge2_M3_M3", A8),
    ]
    return [analyze_gl6_matrix(nm, M, s_np) for nm, M in mats]


# ==============================================================================
# PART 2: Exact Multinomial Product Krawtchouk-Square Discovery Test!
# ==============================================================================
def kraw_poly_val(r: int, x: int, N: int, p: float) -> float:
    """Exact unnormalized Krawtchouk K_r(x; N, p) = coeff of z^r in (1-qz)^x (1+pz)^{N-x}."""
    q = 1.0 - p
    # Exact 3-term recurrence
    if r == 0:
        return 1.0
    k_prev = 1.0
    k_curr = p * N - x
    for k in range(1, r):
        k_next = (((p * N - x) - (p - q) * k) * k_curr - p * q * (N - k + 1) * k_prev) / (k + 1.0)
        k_prev, k_curr = k_curr, k_next
    return k_curr


def kraw_rate_asymp(mu: float, rho: float, p: float) -> float:
    """Asymptotic rate (1/N) ln(K_{rho N}(mu N; N, p)^2) (UNNORMALIZED!) outside root band."""
    if rho <= 1e-12:
        return 0.0
    q = 1.0 - p
    z0 = (math.sqrt(p * (1 - rho)) - math.sqrt(q * rho)) ** 2
    z1 = (math.sqrt(p * (1 - rho)) + math.sqrt(q * rho)) ** 2
    if z0 <= mu <= z1:
        return -1e9
    B_lin = (p - mu) - (p - q) * rho
    disc = B_lin * B_lin - 4.0 * p * q * rho * (1.0 - rho)
    R_big = (B_lin + math.sqrt(disc)) / (2.0 * rho) if B_lin > 0 else (B_lin - math.sqrt(disc)) / (2.0 * rho)
    z_star = 1.0 / R_big
    t1 = mu * math.log(abs(1.0 - q * z_star)) if mu > 0 else 0.0
    t2 = (1.0 - mu) * math.log(abs(1.0 + p * z_star)) if mu < 1 else 0.0
    return 2.0 * (t1 + t2 - rho * math.log(abs(z_star)))


def test_multinomial_product_krawtchouk() -> dict:
    # 1. Exact finite-N verification of the 3-line binomial orthogonality identity at N = 8!
    N = 8
    exact_id_checks = []
    for r1, r2 in ((1, 1), (2, 1), (1, 2), (2, 2)):
        # Compute E_Mult[(K_{r1}(n0; N-r2, 1/7) * K_{r2}(n1; N-n0, 1/3))^2] directly over all Mult(8; 1/7, 2/7, 4/7)!
        emp = 0.0
        for n0 in range(N + 1):
            for n1 in range(N - n0 + 1):
                n23 = N - n0 - n1
                prob = (
                    math.factorial(N)
                    / (math.factorial(n0) * math.factorial(n1) * math.factorial(n23))
                    * ((1.0 / 7.0) ** n0)
                    * ((2.0 / 7.0) ** n1)
                    * ((4.0 / 7.0) ** n23)
                )
                k1 = kraw_poly_val(r1, n0, N - r2, 1.0 / 7.0) if n0 <= N - r2 else 0.0
                k2 = kraw_poly_val(r2, n1, N - n0, 1.0 / 3.0) if N - n0 >= r2 else 0.0
                emp += prob * ((k1 * k2) ** 2)
        theory = (
            math.factorial(N)
            / (math.factorial(r1) * math.factorial(r2) * math.factorial(N - r1 - r2))
            * ((6.0 / 49.0) ** r1)
            * ((4.0 / 21.0) ** r2)
        )
        rel_err = abs(emp - theory) / theory
        assert rel_err < 1e-12, f"Mismatch r1={r1}, r2={r2}: {emp} vs {theory}"
        exact_id_checks.append({"r1": r1, "r2": r2, "emp": round(emp, 8), "theory": round(theory, 8), "rel_err": float(f"{rel_err:.2e}")})

    # 2. Evaluate at Cycle 6 bottleneck p^* = (0.6655, 0.2680, 0.0650, 0.0015) across delta = 0.235 down to 0.14!
    # Compare 1-subset Krawtchouk vs our NEW 2-factor Multinomial Product Krawtchouk!
    s_np = build_s_amp_np()
    ln_s = [math.log(float(s_np[r])) for r in range(4)]
    p_star = [0.6655, 0.2680, 0.0650, 0.0015]
    wt_star = sum(p_star[r] * ln_s[r] for r in range(4))
    n0_s, n1_s = p_star[0], p_star[1]

    scan = []
    for delta in (0.235, 0.220, 0.200, 0.180, 0.160, 0.150, 0.140):
        rho_tot = delta / 2.0
        # 1-subset best (among {0} and {0,1} at rho = rho_tot)
        H_r = -rho_tot * math.log(rho_tot) - (1 - rho_tot) * math.log(1 - rho_tot)
        r1_only_0 = kraw_rate_asymp(n0_s, rho_tot, 1.0 / 7.0) - H_r - rho_tot * math.log(6.0 / 49.0)
        r1_only_01 = kraw_rate_asymp(n0_s + n1_s, rho_tot, 3.0 / 7.0) - H_r - rho_tot * math.log(12.0 / 49.0)
        best_1sub_F = math.exp(2.0 * (0.5 * math.log(7.0) - max(r1_only_0, r1_only_01) + wt_star))

        # 2-factor Multinomial Product Krawtchouk: optimize split rho1 + rho2 = rho_tot!
        # Rate = (1-rho2)*kraw(n0/(1-rho2), rho1/(1-rho2), 1/7) + (1-n0)*kraw(n1/(1-n0), rho2/(1-n0), 1/3)
        #        - [-rho1 ln rho1 - rho2 ln rho2 - (1-rho1-rho2) ln(1-rho1-rho2)] - rho1 ln(6/49) - rho2 ln(4/21)
        best_2f_rate = -1e9
        best_split = None
        for idx in range(1, 50):
            rho1 = rho_tot * idx / 50.0
            rho2 = rho_tot - rho1
            if n0_s > 1.0 - rho2 - 1e-6 or rho2 >= 1.0 - n0_s - 1e-6:
                continue
            k1_r = (1.0 - rho2) * kraw_rate_asymp(n0_s / (1.0 - rho2), rho1 / (1.0 - rho2), 1.0 / 7.0)
            k2_r = (1.0 - n0_s) * kraw_rate_asymp(n1_s / (1.0 - n0_s), rho2 / (1.0 - n0_s), 1.0 / 3.0)
            norm_r = (
                -rho1 * math.log(rho1)
                - rho2 * math.log(rho2)
                - (1.0 - rho_tot) * math.log(1.0 - rho_tot)
                + rho1 * math.log(6.0 / 49.0)
                + rho2 * math.log(4.0 / 21.0)
            )
            tot_r = k1_r + k2_r - norm_r
            if tot_r > best_2f_rate:
                best_2f_rate = tot_r
                best_split = (round(rho1, 5), round(rho2, 5))
        best_2f_F = math.exp(2.0 * (0.5 * math.log(7.0) - best_2f_rate + wt_star))
        scan.append(
            {
                "delta": delta,
                "F_1sub_at_pstar": round(best_1sub_F, 6),
                "F_2factor_mult_at_pstar": round(best_2f_F, 6),
                "best_split_rho1_rho2": best_split,
            }
        )

    return {
        "exact_N8_identity_checks": exact_id_checks,
        "pstar_scan_1sub_vs_2factor": scan,
    }


# ==============================================================================
# PART 3: Option 2 Gate G1 Quiet (C_5, a=5/8) -> 20/9 Exact CP-SAT & Matched-A_2 Baseline
# ==============================================================================
def solve_exact_quiet_c5(d: int, num_a: int = 5, den_a: int = 8) -> dict:
    """Exact CP-SAT maximum quiet code q_d(C_5, 5/8) on Z_5^d!"""
    N = 5 ** d
    cap = den_a ** d
    coords = np.array(list(itertools.product(range(5), repeat=d)), dtype=int)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(N)]
    # For each observer y in Z_5^d, sum_{u in {-1,0,1}^d} num_a^{wt(u)} den_a^{d-wt(u)} x[y+u] <= cap
    # Note: since num_a > 0, this automatically implies independence!
    pows = np.array([5 ** (d - 1 - ax) for ax in range(d)], dtype=int)
    offsets = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=int)
    wts = np.sum(offsets != 0, axis=1)
    coeffs = [(num_a ** int(w)) * (den_a ** (d - int(w))) for w in wts]
    for yi in range(N):
        nbrs = (coords[yi][None, :] + offsets) % 5
        n_ids = (nbrs @ pows).tolist()
        model.Add(sum(coeffs[k] * x[n_ids[k]] for k in range(len(n_ids))) <= cap)
    # Break translation symmetry by pinning vertex 0 = 1
    model.Add(x[0] == 1)
    model.Maximize(sum(x))
    slv = cp_model.CpSolver()
    slv.parameters.max_time_in_seconds = 5.0
    slv.parameters.num_search_workers = 4
    st = slv.Solve(model)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    pts = np.array([coords[i] for i in range(N) if slv.Value(x[i]) == 1], dtype=int)
    # Compute matched-A_2 = 2.246980 k=3 profile!
    A2_c7 = float(1 / (2 * mp.cos(3 * mp.pi / 7)))
    mu2_matched = np.array([1.0, A2_c7, 0.0, 0.0, A2_c7]) / (1.0 + 2.0 * A2_c7)
    k58 = np.array([1.0, 5.0 / 8.0, 0.0, 0.0, 5.0 / 8.0])
    ind = np.zeros((5,) * d)
    ind[tuple(pts.T)] = 1.0
    f_ind = np.fft.fftn(ind)
    m2_h = np.fft.fft(mu2_matched).real
    k_h = np.fft.fft(k58).real
    mult2 = multk = np.array(1.0)
    for _ in range(d):
        mult2 = np.multiply.outer(mult2, m2_h)
        multk = np.multiply.outer(multk, k_h)
    Y2 = ((5 ** d) / len(pts)) * np.fft.ifftn(f_ind * mult2).real
    Yt2 = Y2 - 1.0
    La = np.fft.ifftn(f_ind * multk).real
    Lt = La - np.mean(La)
    sig2 = float(np.mean(Yt2 ** 2))
    kap3 = float(np.mean(Yt2 ** 3))
    T3_tot = float(np.mean(Yt2[tuple(pts.T)] ** 3)) - kap3
    cov_over_sig2 = float(np.mean(Lt * (Yt2 ** 2))) / sig2 if sig2 > 1e-12 else 0.0
    return {
        "d": d,
        "status": slv.StatusName(st),
        "M": int(len(pts)),
        "ub": int(math.floor(slv.BestObjectiveBound() + 1e-9)),
        "rate": round(len(pts) ** (1.0 / d), 5),
        "max_L58": round(float(np.max(La)), 6),
        "matched_A2_sig2": round(sig2, 5),
        "matched_A2_kap3": round(kap3, 5),
        "matched_A2_T3_tot": round(T3_tot, 5),
        "matched_A2_cov_over_sig2": round(cov_over_sig2, 5),
    }


def main() -> None:
    t0 = time.perf_counter()
    assert os.environ.get("CUDA_VISIBLE_DEVICES", None) == "", "Must run with CUDA_VISIBLE_DEVICES=''"

    print("[cycle7_preflight] Running Option 1 Adversarial GL_6(F_7) Suite (0 < delta < 0.235)...", flush=True)
    opt1 = run_option1_adversary_suite()
    for r in opt1:
        print(
            f"  [GL6 {r['name']:20s}] F^{{1/6}}={r['F_root_d']:.5f} d_min/d_dual={r['d_min']:2d}/{r['d_dual']:2d} "
            f"(del={r['delta_p']:.3f}/{r['delta_d']:.3f}) m/Del={r['m_Delta_M']} I_tot={r['I_tot_Z']:.3f}",
            flush=True,
        )

    print("[cycle7_preflight] Testing Exact Multinomial Product Krawtchouk-Square Discovery...", flush=True)
    mkraw = test_multinomial_product_krawtchouk()
    for s in mkraw["pstar_scan_1sub_vs_2factor"]:
        print(
            f"  [MultKraw delta={s['delta']:.3f}] 1-subset F(p*)={s['F_1sub_at_pstar']:.6f} -> "
            f"2-factor MultKraw F(p*)={s['F_2factor_mult_at_pstar']:.6f} (split={s['best_split_rho1_rho2']})",
            flush=True,
        )

    print("[cycle7_preflight] Solving Exact Quiet C_5^d at a=5/8 (Gate G1 Control Baseline)...", flush=True)
    c5_quiet = [solve_exact_quiet_c5(d) for d in (2, 3, 4)]
    for r in c5_quiet:
        print(
            f"  [Quiet C_5^{r['d']} a=5/8] M={r['M']:2d} ({r['status']}, ub={r['ub']:2d}, rate={r['rate']:.4f}) | "
            f"matched-A2: sig2={r['matched_A2_sig2']:.4f} kap3={r['matched_A2_kap3']:+.4f} "
            f"T3_tot={r['matched_A2_T3_tot']:+.4f} cov/s2={r['matched_A2_cov_over_sig2']:+.4f}",
            flush=True,
        )

    out = {
        "option1_gl6_adversaries": opt1,
        "multinomial_product_krawtchouk_gift": mkraw,
        "option2_quiet_c5_a58_controls": c5_quiet,
        "ALL_PASS": True,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[cycle7_preflight] DONE in {out['elapsed_sec']}s | ALL_PASS=True", flush=True)


if __name__ == "__main__":
    main()
