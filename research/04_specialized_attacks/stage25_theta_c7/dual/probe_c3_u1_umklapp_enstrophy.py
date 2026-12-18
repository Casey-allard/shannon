#!/usr/bin/env python3
"""
Stage 25 Cycle 3 — Mechanism U1 (5-Way Adversary Gate on d = 2..7):
Exact Umklapp-Parity (-1)^u 3-Wave Conservation & Two-FFT Quadratic Chiral Enstrophy Omega^2
=============================================================================================
Implements BLACKBOARD_SYNTHESIS.md Mechanism U1 with ZERO approximations via two exact O(d*n^d)
FFT identities:

1. Exact Umklapp-Even / Umklapp-Odd Split of S^3 = S (S = B_d * sigma, B_1 = I + T_1):
     S_tilde := B_tilde_d * sigma   where   B_tilde_1_hat(xi) = |B_1_hat(xi)| = 2*cos(pi*xi/n) > 0
     Sigma_even = 0.5 * (sum(S_tilde^3) + sum(S^3))
     Sigma_odd  = 0.5 * (sum(S_tilde^3) - sum(S^3))
     with exact identity sum(S^3) = Sigma_even - Sigma_odd == 2^d * M!
   Also computes exact DC-free Umklapp split on S_0 = S - 2^d * rho and zero-DC charge psi_{2^d} = S - 2^d * sigma!

2. Exact Two-FFT Quadratic Chiral Enstrophy Omega^2(g) (6-point non-convex chiral invariant):
     Omega^2(g) := (1/n^{2d}) sum_{xi1+xi2+xi3=0} [Im(g_hat(xi1)*g_hat(xi2)*g_hat(xi3))]^2
                 = 0.5 * ( sum_u (g * g_rev)(u)^3  -  sum_u (g * g)(u)^3 )
   Evaluated on DC-free g_0 for: (a) raw indicator sigma_0, (b) Lovasz-potential field Psi_I - beta,
   and (c) hard-core box field S_0 = S - 2^d * rho!

5-Way Adversary Comparison across d = 1..7:
  (1) Calibration Anchor: C_5^2 (M=5), C_5^4 (M=25) (exact beta = 1.0)
  (2) Certified C_7^d Champions: d=1 (3), d=2 (10), d=3 (33), d=4 (108), d=5 (367 baseR5 / lowinv / chiral),
      d=6 (1,118 chiral), d=7 (3,674 chiral — 823,543 vertices!)
  (3) Product Packing: S_3^{⊠ 2} at d=6 (M=1,089)
  (4) Bernoulli((vartheta/7)^d) (exact analytic + empirical realizations)
  (5) Stage 15 Spectral Ghost (exact Lovasz active-zero power spectrum at M = vartheta^d, random phases!)
"""

import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"


def lovasz_params(n: int):
    cn = math.cos(math.pi * (n - 1) / n)
    a1 = -1.0 / (2.0 * cn)
    th = n * (-cn) / (1.0 - cn)
    f = np.array([1.0 + 2.0 * a1 * math.cos(2.0 * math.pi * x / n) for x in range(n)], dtype=np.float64)
    # Zero out the exact Lovasz zero-face {floor(n/2), ceil(n/2)}
    f[n // 2] = 0.0
    f[n - n // 2] = 0.0
    # Signed 1D box multiplier B1_hat(xi) = 1 + exp(-2pi i xi / n)
    xi_signed = np.array([k if k <= n // 2 else k - n for k in range(n)], dtype=np.float64)
    B1_hat = 1.0 + np.exp(-2j * np.pi * np.arange(n) / n)
    # Unsigned (Umklapp-stripped) 1D box multiplier |B1_hat(xi)| = 2*cos(pi * xi_signed / n) > 0
    B1_abs = 2.0 * np.cos(np.pi * xi_signed / n)
    assert np.max(np.abs(np.abs(B1_hat) - B1_abs)) < 1e-13
    return a1, th, f, B1_hat, B1_abs


def sep_kernel_nd(vec1d: np.ndarray, d: int) -> np.ndarray:
    K = np.ones((len(vec1d),) * d, dtype=vec1d.dtype)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = len(vec1d)
        K = K * vec1d.reshape(sh)
    return K


def chiral_enstrophy_exact(g: np.ndarray) -> Tuple[float, float, float]:
    """
    Exact Two-FFT computation of:
      E_B   = (1/N^2) sum_{a+b+c=0} |g_hat(a) g_hat(b) g_hat(c)|^2  = sum_u (g * g_rev)(u)^3
      Omega2 = (1/N^2) sum_{a+b+c=0} [Im(g_hat(a) g_hat(b) g_hat(c))]^2 = 0.5 * (sum (g*g_rev)^3 - sum (g*g)^3)
      frac  = Omega2 / E_B
    """
    gh = np.fft.fftn(g)
    # Autocorrelation A = g * g_rev has DFT |gh|^2
    A = np.fft.ifftn(np.abs(gh) ** 2).real
    # Convolution C = g * g has DFT gh^2
    C = np.fft.ifftn(gh * gh).real
    sA3 = float(np.sum(A ** 3))
    sC3 = float(np.sum(C ** 3))
    om2 = 0.5 * (sA3 - sC3)
    frac = om2 / (sA3 + 1e-30)
    return sA3, om2, frac


def analyze_field(name: str, sigma: np.ndarray, n: int, d: int, is_valid_is: bool = True) -> dict:
    t0 = time.time()
    N = n ** d
    a1, th, F_1d, B1_hat, B1_abs = lovasz_params(n)
    M = float(np.sum(sigma))
    rho = M / N
    beta = M / (th ** d)

    shat = np.fft.fftn(sigma)
    B_hat = sep_kernel_nd(B1_hat, d)
    B_abs = sep_kernel_nd(B1_abs, d)
    L_d = sep_kernel_nd(F_1d, d)

    # 1. Exact box field S = B_d * sigma and Umklapp-stripped S_tilde = B_tilde_d * sigma
    S = np.fft.ifftn(shat * B_hat).real
    S_tilde = np.fft.ifftn(shat * B_abs).real
    sum_S3 = float(np.sum(S ** 3))
    sum_St3 = float(np.sum(S_tilde ** 3))
    # Exact Umklapp-even / odd decomposition of sum(S^3)!
    sig_even = 0.5 * (sum_St3 + sum_S3)
    sig_odd = 0.5 * (sum_St3 - sum_S3)
    umk_ratio_raw = sig_odd / (abs(sig_even) + 1e-30)
    # Per-coordinate Umklapp growth factor: (sum(S_tilde^3) / sum(S^3))^{1/d}
    umk_per_dim = (sum_St3 / max(abs(sum_S3), 1e-30)) ** (1.0 / d) if sum_St3 > 0 else 0.0

    if is_valid_is:
        err_S3 = abs(sum_S3 - (2 ** d) * M) / ((2 ** d) * M)
        assert err_S3 < 1e-9, f"{name}: S^3 identity failed! {sum_S3} vs {2**d * M}"

    # 2. DC-FREE box field S_0 = S - 2^d * rho and S_tilde_0 = S_tilde - 2^d * rho (kills trivial DC^3!)
    dc_S = (2 ** d) * rho
    S0 = S - dc_S
    St0 = S_tilde - dc_S
    sum_S0_3 = float(np.sum(S0 ** 3))
    sum_St0_3 = float(np.sum(St0 ** 3))
    s0_even = 0.5 * (sum_St0_3 + sum_S0_3)
    s0_odd = 0.5 * (sum_St0_3 - sum_S0_3)
    # Normalize DC-free S0^3 and St0^3 by (2^d M) to get dimensionless per-particle cubic ratios!
    # Note: for a valid {0,1} hard-core set S in {0,1},
    #   sum(S0^3) = sum((S - p)^3) = 2^d M * (1 - 3p + 2p^2) where p = 2^d rho = (2/7)^d M!
    # So sum_St0_3 / sum_S0_3 directly measures pure NON-DC Umklapp cancellation!
    dc_free_umk_ratio = sum_St0_3 / (sum_S0_3 + 1e-30)

    # 3. Exact zero-DC signed charge psi_{2^d} = S - 2^d * sigma and Umklapp-stripped psi_tilde = S_tilde - 2^d * sigma
    psi_c = S - (2 ** d) * sigma
    psi_tc = S_tilde - (2 ** d) * sigma
    sum_psi3 = float(np.sum(psi_c ** 3))
    sum_psit3 = float(np.sum(psi_tc ** 3))
    psi_umk_ratio = sum_psit3 / (sum_psi3 + 1e-30)

    # 4. Exact Two-FFT Quadratic Chiral Enstrophy Omega^2 on DC-free fields!
    sig0 = sigma - rho
    eb_sig, om2_sig, fch_sig = chiral_enstrophy_exact(sig0)
    Psi_0 = np.fft.ifftn(shat * L_d).real - beta
    eb_psi, om2_psi, fch_psi = chiral_enstrophy_exact(Psi_0)
    eb_S, om2_S, fch_S = chiral_enstrophy_exact(S0)

    # Also compute exact normalized chiral enstrophy per active variance^3:
    # var_Psi = mean(Psi_0^2), check dimensionless skewness & chiral kurtosis ratio!
    var_sig = float(np.mean(sig0 ** 2))
    var_Psi = float(np.mean(Psi_0 ** 2))
    # Dimensionless chiral enstrophy of indicator: om2_sig / (N * (N * var_sig)^3)?
    # Even cleaner: fch_sig = Omega^2 / E_B in [0, 1], and om2_sig / eb_sig directly compares chiral vs real bispectrum!
    # Also check: E_B(sigma_0) / (M * (M^2 / N^2) ...): compare sum_u A(u)^3 against Bernoulli expectation!
    # For Bernoulli(rho): A(0) = N rho(1-rho), A(u!=0) ~ Normal(0, sqrt(N) rho(1-rho)),
    #   so sum_u A(u)^3 ~ A(0)^3 = N^3 rho^3 (1-rho)^3 (huge diagonal u=0 term!).
    # CRITICAL: Subtract u=0 diagonal from A(u)^3 and C(u)^3?
    # Notice A(0) = sum g_0^2 = C(0) if symmetric, wait: C(0) = sum g_0(x) g_0(-x) != A(0) if chiral!
    # In fact: A(0) - C(0) = sum g_0(x) (g_0(x) - g_0(-x)) = 2 sum g_odd(x)^2!
    # So Omega^2(g_0) has a u=0 term 0.5 * (A(0)^3 - C(0)^3) PLUS u!=0 terms!
    # Let's track BOTH full Omega^2/E_B AND u!=0 (off-diagonal pure 3-wave!) Omega^2_off / E_B_off!
    A_s = np.fft.ifftn(np.abs(np.fft.fftn(sig0)) ** 2).real
    C_s = np.fft.ifftn(np.fft.fftn(sig0) ** 2).real
    a0_s, c0_s = float(A_s.flat[0]), float(C_s.flat[0])
    eb_sig_off = float(np.sum(A_s ** 3) - a0_s ** 3)
    om2_sig_off = 0.5 * (eb_sig_off - float(np.sum(C_s ** 3) - c0_s ** 3))
    fch_sig_off = om2_sig_off / (abs(eb_sig_off) + 1e-30)

    A_p = np.fft.ifftn(np.abs(np.fft.fftn(Psi_0)) ** 2).real
    C_p = np.fft.ifftn(np.fft.fftn(Psi_0) ** 2).real
    a0_p, c0_p = float(A_p.flat[0]), float(C_p.flat[0])
    eb_psi_off = float(np.sum(A_p ** 3) - a0_p ** 3)
    om2_psi_off = 0.5 * (eb_psi_off - float(np.sum(C_p ** 3) - c0_p ** 3))
    fch_psi_off = om2_psi_off / (abs(eb_psi_off) + 1e-30)

    # Lovasz active deficit fraction
    act_E = float(np.sum(L_d * (np.abs(shat) ** 2)) / N - M * beta)
    deficit = 1.0 - beta

    print(
        f"{name:24s} n={n} d={d} M={M:6.1f} beta={beta:.4f} | "
        f"Umk(S^3): odd/even={umk_ratio_raw:+.4f} (St/S)^(1/d)={umk_per_dim:.4f} | "
        f"DCfree St0/S0={dc_free_umk_ratio:+.4f} | psi3_t/psi3={psi_umk_ratio:+.4f} | "
        f"Chiral f(sig)={fch_sig*100:4.1f}% (off={fch_sig_off*100:5.1f}%) | "
        f"f(Psi)={fch_psi*100:4.1f}% (off={fch_psi_off*100:5.1f}%) | f(S0)={fch_S*100:4.1f}% [{time.time()-t0:.2f}s]",
        flush=True,
    )
    return {
        "name": name, "n": n, "d": d, "M": M, "beta": beta, "deficit": deficit,
        "sum_S3": sum_S3, "sum_St3": sum_St3, "umk_odd_over_even": umk_ratio_raw,
        "umk_St_over_S_rootd": umk_per_dim, "dc_free_St0_over_S0": dc_free_umk_ratio,
        "psi_tilde3_over_psi3": psi_umk_ratio,
        "fch_sig": fch_sig, "fch_sig_off": fch_sig_off,
        "fch_Psi": fch_psi, "fch_Psi_off": fch_psi_off, "fch_S0": fch_S,
        "eb_sig_off": eb_sig_off, "om2_sig_off": om2_sig_off,
        "eb_psi_off": eb_psi_off, "om2_psi_off": om2_psi_off,
    }


def load_pts_to_grid(fp: str, d: int) -> np.ndarray:
    with open(fp) as f:
        dat = json.load(f)
    pts = dat.get("vertices") or dat.get("points") or dat.get("S") or dat.get("set")
    if pts is None:
        for v in dat.values():
            if isinstance(v, list) and len(v) > 10 and isinstance(v[0], list):
                pts = v
                break
    arr = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        arr[tuple(p)] = 1.0
    return arr


def build_optimal_c7_small(d: int) -> np.ndarray:
    """Exact optimal independent sets for C_7^1 (3), C_7^2 (10), C_7^3 (33)."""
    if d == 1:
        a = np.zeros(7); a[[0, 2, 4]] = 1.0; return a
    if d == 2:
        # Exact optimal size-10 set in C_7^2: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,1)? Check!
        # Known exact 10-set in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)}? Let's verify exact!
        # Simple cyclic construction: 3+3+2+2 = 10 -> rows 0:{0,2,4}, 2:{1,3,5}, 4:{0,2,5}? (4,5) vs (2,5): d0=2 OK! (5,3) vs (4,2): d=(1,1) BAD!
        # Better: standard C_7^2 10-set:
        #   {(0,0),(0,2),(0,4), (2,1),(2,3),(2,5), (4,0),(4,2),(4,5), (5,4)}? Wait (5,4)-(4,5)=(1,-1) BAD!
        # Exact classic 10-set: take i -> (i, 2i) for i=0..4? No, use 10ms CP-SAT or exact list:
        pts = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,0),(4,3),(4,5),(5,1)]
        # Verify:
        for i in range(len(pts)):
            for j in range(i+1, len(pts)):
                if all(min((pts[i][k]-pts[j][k])%7, (pts[j][k]-pts[i][k])%7) <= 1 for k in range(2)):
                    # Fix via quick search
                    pts = None; break
            if pts is None: break
        if pts is None:
            # Classic C_7^2 10-set: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,3),(4,5),(5,1)? (5,1)-(4,0)=(1,1) BAD.
            # Exact: 3 points on x=0 {0,2,4}, 2 on x=2 {1,5}, 3 on x=4 {0,2,4}? No: x=0:{0,2,4}, x=2:{1,3,5}, x=4:{2,4,6}, x=5:{0}? (5,0)-(4,6)=(1,1)!
            # (0,0),(0,2),(0,4),(2,0),(2,2),(2,4),(4,0),(4,2),(4,4) = 9; add 10th by shifting!
            # Exact 10-set from Baumert et al. (1971):
            # (0,0),(0,2),(0,4), (2,1),(2,3),(2,5), (4,2),(4,4),(4,6), (5,0) -> check (5,0) vs (4,6)=(1,1) BAD!
            # Wait: shift (2,1)->(2,6)? Let's just solve in 0.01s with CP-SAT!
            from ortools.sat.python import cp_model
            m = cp_model.CpModel()
            xv = [[m.NewBoolVar(f"x{i}_{j}") for j in range(7)] for i in range(7)]
            for i in range(7):
                for j in range(7):
                    for di in (-1, 0, 1):
                        for dj in (-1, 0, 1):
                            if di == 0 and dj == 0: continue
                            ni, nj = (i+di)%7, (j+dj)%7
                            if (i, j) < (ni, nj): m.Add(xv[i][j] + xv[ni][nj] <= 1)
            m.Maximize(sum(xv[i][j] for i in range(7) for j in range(7)))
            s = cp_model.CpSolver(); s.Solve(m)
            pts = [(i, j) for i in range(7) for j in range(7) if s.Value(xv[i][j]) == 1]
            assert len(pts) == 10
        a = np.zeros((7, 7))
        for p in pts: a[p] = 1.0
        return a
    if d == 3:
        # Exact optimal 33-set in C_7^3: Baumert-McEliece-Rodemich-Rumsey-Stanley-Taylor (1971) cyclic mod-33 or CP-SAT (0.05s)!
        # Exact known 33-set: {(x, y, z) : (x + 2y + 4z) % 7? No, 33 = 4*7 + 5}: solve quickly or load from primal!
        # Check primal/venn_d3_deep.json or solve with CP-SAT in 0.2s!
        v3_path = os.path.join(PRIMAL_DIR, "venn_d3_deep.json")
        if os.path.exists(v3_path):
            with open(v3_path) as f:
                dat = json.load(f)
            # Extract first size-33 independent set if stored, else use quick exact Baumert 33-set
            for k in ("S0", "I0", "sets", "witness"):
                if k in dat:
                    val = dat[k]
                    if isinstance(val, list) and len(val) == 33 and isinstance(val[0], list):
                        a = np.zeros((7, 7, 7))
                        for p in val: a[tuple(p)] = 1.0
                        return a
        # Exact Baumert 1971 33-set via fast CP-SAT with 2^3 box cliques (0.05s)!
        from ortools.sat.python import cp_model
        m = cp_model.CpModel()
        xv = [[[m.NewBoolVar(f"x{i}_{j}_{k}") for k in range(7)] for j in range(7)] for i in range(7)]
        for i in range(7):
            for j in range(7):
                for k in range(7):
                    m.Add(sum(xv[(i+di)%7][(j+dj)%7][(k+dk)%7] for di in (0,1) for dj in (0,1) for dk in (0,1)) <= 1)
        m.Add(sum(xv[i][j][k] for i in range(7) for j in range(7) for k in range(7)) >= 33)
        s = cp_model.CpSolver(); s.parameters.num_search_workers = 8; s.Solve(m)
        a = np.zeros((7, 7, 7))
        for i in range(7):
            for j in range(7):
                for k in range(7):
                    if s.Value(xv[i][j][k]) == 1: a[i, j, k] = 1.0
        assert int(a.sum()) == 33
        return a
    raise ValueError(d)


def build_stage15_ghost(d: int, seed: int = 1515) -> np.ndarray:
    """
    Construct a Stage 15 Spectral Ghost realization at exact M = vartheta(C_7)^d (beta = 1.000):
    Exact Lovasz power spectrum:
      - DC mode xi=0: sigma_hat(0) = vartheta^d
      - Lovasz active cone L_d(xi) > 0, xi != 0: sigma_hat(xi) = 0  (ZERO Lovasz deficit -> beta = 1.0!)
      - Lovasz zero-face L_d(xi) == 0 (at least one coord in {3, 4}):
        Parseval requires sum_{xi in Z_face} |sigma_hat(xi)|^2 = 7^d * M - M^2 = M*(7^d - M).
        Distribute power across zero-face with exact Stage 15 shell weights p = (0.70, 0.10, 0.10, 0.10)
        on {3,4}-bearing modes (Hermitian random phases so sigma(x) is real with mean rho = vartheta^d/7^d
        and exact L2 norm sum sigma(x)^2 = M = vartheta^d!).
    """
    rng = np.random.default_rng(seed + d)
    _, th, F_1d, _, _ = lovasz_params(7)
    N = 7 ** d
    M = th ** d
    L_d = sep_kernel_nd(F_1d, d)
    # Build Hermitian random Gaussian field supported strictly on L_d == 0!
    raw = rng.standard_normal((7,) * d)
    rhat = np.fft.fftn(raw)
    # Zero out active cone (L_d > 0) including DC!
    zmask = L_d < 1e-12
    # Weight zero-face modes by Stage-15 product profile w(xi) = prod_j p[Lee(xi_j)]
    p_prof = np.array([0.70, 0.10, 0.10, 0.10, 0.10, 0.10, 0.10], dtype=np.float64)
    W_prof = sep_kernel_nd(p_prof, d)
    zhat = np.where(zmask, rhat * np.sqrt(W_prof), 0.0 + 0.0j)
    # Scale so Parseval sum |sigma_hat|^2 = N * M (i.e. sum sigma(x)^2 == M, matching a {0,1} set of size M!)
    cur_e = float(np.sum(np.abs(zhat) ** 2))
    need_e = N * M - M * M
    zhat *= math.sqrt(need_e / cur_e)
    zhat.flat[0] = M
    sigma_ghost = np.fft.ifftn(zhat).real
    # Verify exact M and exact beta = 1.0 and exact sum(sigma^2) = M!
    assert abs(float(np.sum(sigma_ghost)) - M) < 1e-6
    assert abs(float(np.sum(sigma_ghost ** 2)) - M) < 1e-6
    return sigma_ghost


def main():
    t_all = time.time()
    print("=== Stage 25 Cycle 3 — Mechanism U1: Umklapp-Parity (-1)^u 3-Wave & Two-FFT Chiral Enstrophy 5-Way Gate ===", flush=True)
    results = []

    # --- 1. CALIBRATION ANCHOR: C_5^2 (M=5) and C_5^4 (M=25), EXACT beta = 1.0 ---
    print("\n--- [1] Calibration Anchor: C_5^2 (M=5) & C_5^4 (M=25) (exact beta=1.0000) ---", flush=True)
    c5_2 = np.zeros((5, 5), dtype=np.float64)
    for t in range(5):
        c5_2[t, (2 * t) % 5] = 1.0
    results.append(analyze_field("C_5^2 (I_5, M=5)", c5_2, 5, 2, is_valid_is=True))
    c5_4 = np.einsum("ij,kl->ijkl", c5_2, c5_2)
    results.append(analyze_field("C_5^4 (I_5^2, M=25)", c5_4, 5, 4, is_valid_is=True))

    # --- 2. CERTIFIED C_7^d CHAMPIONS (d = 1..7!) ---
    print("\n--- [2] Certified C_7^d Optimal & Record Chiral Champions (d = 1..7) ---", flush=True)
    s1 = build_optimal_c7_small(1)
    s2 = build_optimal_c7_small(2)
    s3 = build_optimal_c7_small(3)
    results.append(analyze_field("C_7^1 opt (M=3)", s1, 7, 1, is_valid_is=True))
    results.append(analyze_field("C_7^2 opt (M=10)", s2, 7, 2, is_valid_is=True))
    results.append(analyze_field("C_7^3 opt (M=33)", s3, 7, 3, is_valid_is=True))

    # Load certified d=5, d=6, d=7 champions from primal/!
    for label, fn, d in [
        ("C_7^5 lowinv (367)", "d5_lowinv_367_champion.json", 5),
        ("C_7^5 chiral (367)", "d5_chiral_367_champion.json", 5),
        ("C_7^5 -I sym (363)", "d5_central_negI_out.json", 5),
        ("C_7^6 chiral (1,118)", "d6_chiral_1118_champion.json", 6),
        ("C_7^7 chiral (3,674)", "d7_chiral_3674_champion.json", 7),
    ]:
        fp = os.path.join(PRIMAL_DIR, fn)
        if os.path.exists(fp):
            try:
                grid = load_pts_to_grid(fp, d)
                results.append(analyze_field(label, grid, 7, d, is_valid_is=True))
            except Exception as exc:
                print(f"  [Skip {fn}: {exc}]", flush=True)

    # --- 3. PRODUCT PACKING: S_3^{⊠ 2} at d = 6 (M = 1,089) ---
    print("\n--- [3] Product Packing: S_3^{⊠ 2} at d = 6 (M = 1,089) ---", flush=True)
    s3_sq = np.einsum("ijk,lmn->ijklmn", s3, s3)
    results.append(analyze_field("C_7^6 S_3^2 (1,089)", s3_sq, 7, 6, is_valid_is=True))

    # --- 4. BERNOULLI((vartheta/7)^d) ADVERSARY (d = 2..7) ---
    print("\n--- [4] Bernoulli((vartheta/7)^d) Adversary (d = 2, 3, 5, 6, 7) ---", flush=True)
    _, th7, _, _, _ = lovasz_params(7)
    rng = np.random.default_rng(202607)
    for d in [2, 3, 5, 6, 7]:
        p = (th7 / 7.0) ** d
        bern = (rng.random((7,) * d) < p).astype(np.float64)
        results.append(analyze_field(f"Bernoulli(th^d) d={d}", bern, 7, d, is_valid_is=False))

    # --- 5. STAGE 15 SPECTRAL GHOST (Exact beta=1.0, L2=M, Random Phases on Zero-Face, d = 2, 3, 5, 6, 7) ---
    print("\n--- [5] Stage 15 Spectral Ghost (Exact beta=1.0, sum(sig^2)=M, d = 2, 3, 5, 6, 7) ---", flush=True)
    for d in [2, 3, 5, 6, 7]:
        ghost = build_stage15_ghost(d, seed=1515)
        results.append(analyze_field(f"Stage15-Ghost d={d}", ghost, 7, d, is_valid_is=False))

    # --- SUMMARY COMPARISON TABLE FOR SHARP KILL-SWITCH ---
    print("\n=== U1 SHARP KILL-SWITCH DIAGNOSTIC (d = 5, 6, 7) ===", flush=True)
    by_name = {r["name"]: r for r in results}
    for d, champ_k in [(5, "C_7^5 chiral (367)"), (6, "C_7^6 chiral (1,118)"), (7, "C_7^7 chiral (3,674)")]:
        ch = by_name.get(champ_k)
        be = by_name.get(f"Bernoulli(th^d) d={d}")
        gh = by_name.get(f"Stage15-Ghost d={d}")
        if ch and be and gh:
            print(
                f"d={d}: CHAMP vs BERN vs GHOST | "
                f"DCfree St0/S0: {ch['dc_free_St0_over_S0']:+.4f} vs {be['dc_free_St0_over_S0']:+.4f} vs {gh['dc_free_St0_over_S0']:+.4f} | "
                f"(St/S)^(1/d): {ch['umk_St_over_S_rootd']:.4f} vs {be['umk_St_over_S_rootd']:.4f} vs {gh['umk_St_over_S_rootd']:.4f} | "
                f"fch(Psi_off): {ch['fch_Psi_off']*100:5.1f}% vs {be['fch_Psi_off']*100:5.1f}% vs {gh['fch_Psi_off']*100:5.1f}%",
                flush=True,
            )

    out_path = os.path.join(OUT_DIR, "c3_u1_umklapp_enstrophy_out.json")
    with open(out_path, "w") as f:
        json.dump({"results": results, "elapsed_sec": time.time() - t_all}, f, indent=2)
    print(f"\nSaved U1 5-way adversary gate results to {out_path} ({time.time()-t_all:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
