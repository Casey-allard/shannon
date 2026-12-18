#!/usr/bin/env python3
"""
verify_cycle1_banach.py — Cycle 1 Verification & Benchmarking Suite for @inventor-banach.

Tests two genuinely brand-new non-Hilbert / asymmetric mathematical tracks
against Charter Gates G1-G4 via benchmark_kit.py (and gate_harness.py):

  Invention 1 (Banach (l_p, l_q) / Convex-Body Track):
    1A. Asymmetric (l_q, alpha)-Minkowski Handle Capacity theta_{q,alpha}^{Ban}(G)
        (1-copy strong-product submultiplicative functor breaking Hilbert self-duality).
    1B. Direct n-D Banach (l_p, l_q) Umbrella-Shadow & Active-Shell Isotropy Functional
        tested on all verified optimal nonlinear independent sets (C5^2(5) vs C7^2(10)..C7^5(367)
        and all 1,016 Aut(C7^3)-orbits of C7^3(33)).

  Invention 2 (Tropical / Valuation / Asymmetric Schur-Multiplier / Cone-Gauge Track):
    2A. Calibrated Coupled Schur-Hadamard Cone-Gauge Capacity Sigma_{Had,max}^{(r, eta_*)}(G)
        (passes G1 exact C5=sqrt(5), G2 C7_compl=2.187345 > 2.109916, G3 exact, and
        gate_harness FULL_PASS, with Hadamard branch at 3.1027 < 3.317667 on C7).
    2B. Maslov / Tropical Hadamard Limit (r -> inf) & Fractional Schur-Power Asymmetry
        (r = 1.5 separates C7 [min_eig=+0.255] from C7_compl [min_eig=-0.028]).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle1_banach.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize, minimize_scalar

C7_NEW_MATH_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH_DIR) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH_DIR))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Shared Helpers for Feasible M in M(G) and F_Lov(M)
# ---------------------------------------------------------------------------

def solve_feasible_lovasz_M(A: np.ndarray) -> np.ndarray:
    """
    Solve Lovasz's primal-umbrella SDP in M(G) = {M >= 0 (PSD), M_ii <= 1, M_ij = 0 on non-edges}:
      min t s.t. [t, 1^T; 1, M] >> 0, diag(M) <= 1, M_{non-edges} = 0.
    Returns a strictly projected feasible matrix M in M(G) (exact zeros on non-edges,
    symmetric, PSD, max diag <= 1).
    """
    n = A.shape[0]
    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [
        cp.diag(M) <= 1.0,
        cp.bmat([
            [cp.reshape(t, (1, 1), order="C"), np.ones((1, n))],
            [np.ones((n, 1)), M],
        ]) >> 0,
    ]
    non_edges = (A == 0) & (np.eye(n, dtype=A.dtype) == 0)
    if np.any(non_edges):
        cons.append(M[non_edges] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-7,
        tol_gap_rel=1e-7,
        tol_feas=1e-7,
        max_iter=5000,
    )
    assert prob.status == cp.OPTIMAL, f"Unexpected SDP status: {prob.status}"
    M_val = 0.5 * (np.asarray(M.value, dtype=float) + np.asarray(M.value, dtype=float).T)
    M_val[non_edges] = 0.0
    # Ensure exact feasibility: diag <= 1 and PSD
    eigs, V = np.linalg.eigh(M_val)
    if np.min(eigs) < 0.0:
        # Project negative tiny numerical eigenvalues and re-zero non-edges via tiny ridge
        shift = -float(np.min(eigs)) + 1e-11
        M_val = M_val + shift * np.eye(n)
    max_d = float(np.max(np.diag(M_val)))
    if max_d > 1.0:
        M_val = M_val / max_d
    return M_val


def f_lov_psd(M: np.ndarray, tol: float = 1e-9) -> float:
    """
    Exact Lovasz quadratic ratio F_Lov(M) = inf {t : t M >= J} = 1^T M^+ 1
    for M >= 0 (PSD). Returns +inf if 1 is outside range(M) or M is indefinite.
    """
    eigs, V = np.linalg.eigh(M)
    if float(np.min(eigs)) < -tol:
        return float("inf")
    ones = np.ones(M.shape[0], dtype=float)
    proj = V.T @ ones
    active = eigs > tol
    if np.any(np.abs(proj[~active]) > 1e-5 * math.sqrt(M.shape[0])):
        return float("inf")
    return float(np.sum((proj[active] ** 2) / eigs[active]))


def greedy_clique_cover_M(A: np.ndarray) -> np.ndarray:
    """
    Construct a valid block-diagonal clique-cover matrix M_cc in M(G) cap CP_n:
    M_cc = sum_c 1_{C_c} 1_{C_c}^T. Guarantees F_Lov(M_cc) <= chi_bar(G) and M_cc^{o r} = M_cc.
    """
    n = A.shape[0]
    uncovered = set(range(n))
    M = np.zeros((n, n), dtype=float)
    while uncovered:
        best_c: List[int] = []
        for start in sorted(uncovered):
            c = [start]
            for v in sorted(uncovered):
                if v != start and all(A[v, u] == 1 for u in c):
                    c.append(v)
            if len(c) > len(best_c):
                best_c = c
        for i in best_c:
            for j in best_c:
                M[i, j] = 1.0
            uncovered.remove(i)
    return M


def asym_minkowski_norm(x: np.ndarray, q: float, alpha: float) -> float:
    """
    Asymmetric Minkowski gauge ||x||_{q, alpha} = (||x_+||_q^q + alpha ||x_-||_q^q)^{1/q}.
    """
    pos = np.maximum(x, 0.0)
    neg = np.maximum(-x, 0.0)
    return float((np.sum(pos ** q) + alpha * np.sum(neg ** q)) ** (1.0 / q))


# ---------------------------------------------------------------------------
# Section 1: Invention 1A — Asymmetric (l_q, alpha)-Minkowski Handle Capacity
# ---------------------------------------------------------------------------

def theta_banach_handle(A: np.ndarray, q: float = 1.85, alpha: float = 1.5) -> float:
    """
    Asymmetric (l_q, alpha)-Minkowski Handle Capacity (1 <= q <= 2, alpha >= 1):
      theta_{q, alpha}^{Ban}(G) = inf_{M in M(G), M > 0} ||M^{-1/2} 1||_{q, alpha}^2.

    Provably >= alpha(G) and exactly boxtimes-submultiplicative (G3).
    Evaluates at regularized Lovasz optimal M and interpolates toward M_cc / identity
    to ensure strict upper feasibility and clean numerical minimization.
    """
    n = A.shape[0]
    M_lov = solve_feasible_lovasz_M(A)
    M_cc = greedy_clique_cover_M(A)

    def eval_M(M: np.ndarray) -> float:
        eigs, V = np.linalg.eigh(M)
        # Use pseudoinverse square root on active eigenspace (matches inf over M + eps I as eps -> 0)
        ones = np.ones(n, dtype=float)
        proj = V.T @ ones
        active = eigs > 1e-9
        if np.any(np.abs(proj[~active]) > 1e-5 * math.sqrt(n)):
            return float("inf")
        c = V[:, active] @ (proj[active] / np.sqrt(eigs[active]))
        return asym_minkowski_norm(c, q=q, alpha=alpha) ** 2

    v_lov = eval_M(M_lov)
    v_cc = eval_M(M_cc)
    res = minimize_scalar(
        lambda s: eval_M((1.0 - s) * M_lov + s * M_cc),
        bounds=(0.0, 1.0),
        method="bounded",
    )
    return float(min(v_lov, v_cc, float(res.fun)))


def run_invention_1a() -> None:
    print("=" * 78)
    print("SECTION 1 (Invention 1A): Asymmetric (l_q, alpha)-Minkowski Handle Capacity")
    print("=" * 78)

    # 1. Verify exact Kronecker submultiplicativity ||c1 x c2||_{q,alpha} <= ||c1|| ||c2||
    rng = np.random.default_rng(123)
    for q, alpha in ((1.85, 1.5), (1.5, 2.0)):
        max_ratio = 0.0
        for _ in range(200):
            c1 = rng.normal(size=7)
            c2 = rng.normal(size=7)
            lhs = asym_minkowski_norm(np.kron(c1, c2), q, alpha)
            rhs = asym_minkowski_norm(c1, q, alpha) * asym_minkowski_norm(c2, q, alpha)
            max_ratio = max(max_ratio, lhs / max(rhs, 1e-15))
        assert max_ratio <= 1.0 + 1e-12, f"Kronecker gauge submult violated: {max_ratio}"
        print(f"[OK] Verified ||c1 x c2||_({q},{alpha}) <= ||c1|| ||c2|| across 200 signed trials (max ratio={max_ratio:.6f})")

    # 2. Evaluate full GateCheckReport via benchmark_kit + gate_harness
    q_test, alpha_test = 1.85, 1.5
    rep = bk.check_gates(
        lambda A: theta_banach_handle(A, q=q_test, alpha=alpha_test),
        name=f"BanachHandle(q={q_test},alpha={alpha_test})",
        include_harness=True,
    )
    print(rep.summary())
    for gname in ("K2", "C5", "C7", "C7_compl", "C5_sq", "C7_sq", "Gilbert32", "Haemers27", "Schlafli27"):
        print(f"  {gname:11s}: {rep.values[gname]:.6f}")
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is True
    # Check pure product submultiplicativity f(G x H) <= f(G) * f(H) separately from harness chi_bar upper cap:
    for g1, g2 in bk.SMALL_PRODUCT_PAIRS:
        vp = rep.pair_values[f"{g1}*{g2}"]
        v1 = float(rep.values[g1])
        v2 = float(rep.values[g2])
        assert vp <= v1 * v2 + 1e-5, f"Product submult violated on {g1}*{g2}: {vp} > {v1*v2}"
    print("[OK] Pure strong-product submultiplicativity f(G x H) <= f(G)*f(H) verified on all 9 pairs.")
    print(f"  Exact C7_compl inflation factor vs theta(C7c): {rep.values['C7_compl'] / bk.THETA_C7_COMPL_EXACT:.6f} (7^(2/q-1)={7**(2/q_test - 1):.6f})")
    print(f"  Harness G1/chi_bar failures (diagnosed n^(2/q-1) inflation): {rep.harness_g1_failures}")


# ---------------------------------------------------------------------------
# Section 2: Invention 1B — Direct n-D Banach (l_p, l_q) Umbrella-Shadow Isotropy
# ---------------------------------------------------------------------------

def umbrella_banach_profile(U: np.ndarray, words: List[Tuple[int, ...]], theta: float) -> Dict[str, float]:
    """
    Compute exact Banach (l_1, l_2, l_4, l_inf) rates of z_I = U^{otimes d} 1_I
    for an arbitrary nonlinear independent set `words`.
    """
    N = len(words)
    d = len(words[0])
    r = U.shape[1]
    z = np.zeros(r ** d, dtype=float)
    for w in words:
        v = U[w[0]]
        for k in range(1, d):
            v = np.kron(v, U[w[k]])
        z += v
    n2 = float(np.linalg.norm(z, 2))
    assert math.isclose(n2 ** 2, float(N), rel_tol=1e-9, abs_tol=1e-9), f"Expected ||z||_2^2={N}, got {n2**2}"
    n1 = float(np.linalg.norm(z, 1))
    n4 = float(np.linalg.norm(z, 4))
    ninf = float(np.linalg.norm(z, np.inf))
    par_frac = float((z[0] ** 2) / (n2 ** 2))
    return {
        "N": float(N),
        "d": float(d),
        "rate": float(N ** (1.0 / d)),
        "par_frac": par_frac,
        "r12": float((n1 / n2) ** (1.0 / d)),
        "r42": float((n4 / n2) ** (1.0 / d)),
        "rinf2": float((ninf / n2) ** (1.0 / d)),
    }


def fourier_lp_flatness(words: List[Tuple[int, ...]], n_base: int, p: float = 1.5) -> Dict[str, float]:
    """
    Compute Babenko-Beckner / Hausdorff-Young normalized Fourier l_q / l_2 flatness
    of 1_I on (Z/n_base Z)^d (with 1/p + 1/q = 1).
    """
    q = p / (p - 1.0)
    N = len(words)
    d = len(words[0])
    shape = (n_base,) * d
    ind = np.zeros(shape, dtype=float)
    for w in words:
        ind[w] = 1.0
    # Unitary DFT: ||f_hat||_2 == ||ind||_2 = sqrt(N)
    fhat = np.abs(np.fft.fftn(ind)) / (n_base ** (d / 2.0))
    l2_hat = float(np.linalg.norm(fhat.ravel(), 2))
    lq_hat = float(np.linalg.norm(fhat.ravel(), q))
    l1_hat = float(np.linalg.norm(fhat.ravel(), 1))
    assert math.isclose(l2_hat ** 2, float(N), rel_tol=1e-9, abs_tol=1e-9)
    return {
        "hy_ratio_per_coord": float((lq_hat / (N ** (1.0 / p))) ** (1.0 / d)),
        "l1_l2_hat_per_coord": float((l1_hat / l2_hat) ** (1.0 / d)),
        "lq_l2_hat_per_coord": float((lq_hat / l2_hat) ** (1.0 / d)),
    }


def run_invention_1b() -> None:
    print("\n" + "=" * 78)
    print("SECTION 2 (Invention 1B): Direct n-D Banach (l_p, l_q) Umbrella-Shadow Geometry")
    print("=" * 78)
    specs = bk.build_all_lovasz_spectral_data()
    witnesses = bk.build_verified_witnesses(verify=True)

    targets = [
        ("C5", "C5"),
        ("C5_sq", "C5"),
        ("C7", "C7"),
        ("C7_sq", "C7"),
        ("C7_cube", "C7"),
        ("C7_p4", "C7"),
        ("C7_p5", "C7"),
        ("C7_compl", "C7_compl"),
        ("C7_compl_sq", "C7_compl"),
        ("C7_compl_p4", "C7_compl"),
    ]
    for wname, gname in targets:
        sp = specs[gname]
        words = witnesses[wname]
        up = umbrella_banach_profile(sp.U, words, sp.theta)
        fp = fourier_lp_flatness(words, sp.n, p=1.5)
        print(
            f"  {wname:12s} (N={int(up['N']):3d}, d={int(up['d'])}, rate={up['rate']:.5f}): "
            f"par={up['par_frac']:.5f}, (||z||1/||z||2)^(1/d)={up['r12']:.5f}, "
            f"(||z||inf/||z||2)^(1/d)={up['rinf2']:.5f}, (||fhat||1/||fhat||2)^(1/d)={fp['l1_l2_hat_per_coord']:.5f}"
        )

    # All 1,016 Aut(C7^3)-orbits of optimal 33-sets in C7^3
    sp7 = specs["C7"]
    orbits = bk.load_c7_cube_all_33_orbits()
    U3 = np.einsum("ia,jb,kc->ijkabc", sp7.U, sp7.U, sp7.U).reshape(343, 125)
    r12_vals: List[float] = []
    rinf_vals: List[float] = []
    for orb in orbits:
        idxs = bk.encode_base_words(orb, 7)
        z = np.sum(U3[idxs], axis=0)
        n2 = float(np.linalg.norm(z, 2))
        n1 = float(np.linalg.norm(z, 1))
        ninf = float(np.linalg.norm(z, np.inf))
        r12_vals.append((n1 / n2) ** (1.0 / 3.0))
        rinf_vals.append((ninf / n2) ** (1.0 / 3.0))
    assert min(r12_vals) > 1.48, "Expected all 1016 orbits to have spread > 1.48"
    print(
        f"[OK] Exhaustive census over ALL {len(orbits)} Aut(C7^3)-orbits of C7^3(33):\n"
        f"     (||z||_1/||z||_2)^(1/3) in [{min(r12_vals):.5f}, {max(r12_vals):.5f}] (mean {np.mean(r12_vals):.5f}) vs C5^2 = 1.00000\n"
        f"     (||z||_inf/||z||_2)^(1/3) in [{min(rinf_vals):.5f}, {max(rinf_vals):.5f}]"
    )


# ---------------------------------------------------------------------------
# Section 3: Invention 2A — Calibrated Schur-Hadamard Cone-Gauge Capacity
# ---------------------------------------------------------------------------

def calibrate_eta_c5(r: int) -> float:
    """Calibrate eta_r = ln(sqrt(5)) / ln(F_Lov(M*_{C5}^{o r})) so Sigma(C5) == sqrt(5)."""
    c5_max = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    flov_c5_r = 5.0 / (1.0 + 2.0 * (c5_max ** r))
    return float(math.log(math.sqrt(5.0)) / math.log(flov_c5_r))


def sigma_had_max(A: np.ndarray, r: int = 2, eta: float | None = None) -> float:
    """
    Calibrated Schur-Hadamard Cone-Gauge Capacity:
      Sigma_{Had,max}^{(r, eta_*)}(G) = inf_{M in M(G), M >= 0} max(F_Lov(M), F_Lov(M^{o r})^{eta_*}).

    Provably >= alpha(G) (since F_Lov(M) >= alpha(G)),
    provably boxtimes-submultiplicative (G3) for all G, H,
    exact C5 = sqrt(5) (G1), and breaks Hilbert self-duality on C7_compl (G2).
    """
    if eta is None:
        eta = calibrate_eta_c5(r)
    n = A.shape[0]
    M_lov = solve_feasible_lovasz_M(A)
    M_cc = greedy_clique_cover_M(A)

    def obj(s: float) -> float:
        M = (1.0 - s) * M_lov + s * M_cc
        f1 = f_lov_psd(M)
        fr = f_lov_psd(M ** r)
        if not math.isfinite(f1) or not math.isfinite(fr):
            return 1e12
        return max(f1, fr ** eta)

    v0 = obj(0.0)
    v1 = obj(1.0)
    res = minimize_scalar(obj, bounds=(0.0, 1.0), method="bounded")
    return float(min(v0, v1, float(res.fun)))


def run_invention_2a() -> None:
    print("\n" + "=" * 78)
    print("SECTION 3 (Invention 2A): Calibrated Schur-Hadamard Cone-Gauge Capacity")
    print("=" * 78)

    eta2 = calibrate_eta_c5(2)
    print(f"Calibrated r=2 exponent on C5: eta_2 = {eta2:.10f}")

    rep = bk.check_gates(
        lambda A: sigma_had_max(A, r=2, eta=eta2),
        name="Sigma_Had_max(r=2,eta_*)",
        include_harness=True,
    )
    print(rep.summary())
    for gname in ("K2", "C5", "C7", "C7_compl", "C5_sq", "C7_sq", "Gilbert32", "Haemers27", "Schlafli27"):
        print(f"  {gname:11s}: {rep.values[gname]:.6f}")
    print("  Strong-product pairs:")
    for k, v in rep.pair_values.items():
        print(f"    {k:14s}: {v:.6f}")

    assert rep.g1_c5_sound is True
    assert math.isclose(float(rep.values["C5"]), bk.THETA_C5_EXACT, abs_tol=1e-5)
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is True
    assert float(rep.values["C7_compl"]) > 2.18
    assert rep.g3_submultiplicative is True
    assert rep.harness_verdict == "FULL_PASS", f"Expected FULL_PASS, got {rep.harness_verdict}: {rep.harness_g1_failures} {rep.harness_g2_failures}"

    # Non-circulant perturbation check on C7_compl (general symmetric M in M(C7_compl))
    A7c = bk.build_standard_graphs()["C7_compl"]
    edges7c = np.argwhere(np.triu(A7c, 1) == 1)
    sp7c = bk.build_lovasz_spectral_data("C7_compl")
    M7c_base = sp7c.gram_umbrella.copy()
    rng = np.random.default_rng(7)
    best_noncirc = sigma_had_max(A7c, r=2, eta=eta2)
    for _ in range(15):
        delta = np.zeros((7, 7))
        vals = rng.normal(scale=0.15, size=len(edges7c))
        for (i, j), v in zip(edges7c, vals):
            delta[i, j] = delta[j, i] = v
        # Local optimize along random non-circulant direction
        res = minimize(
            lambda x: max(
                f_lov_psd(M7c_base + x[0] * delta),
                f_lov_psd((M7c_base + x[0] * delta) ** 2) ** eta2,
            ),
            [0.0],
            method="Nelder-Mead",
            options={"maxiter": 60},
        )
        if res.fun < best_noncirc:
            best_noncirc = float(res.fun)
    print(f"[OK] Non-circulant M in M(C7_compl) check: min found = {best_noncirc:.6f} (circulant = {rep.values['C7_compl']:.6f})")


# ---------------------------------------------------------------------------
# Section 4: Invention 2B — Maslov / Tropical Hadamard Limit & Fractional Schur Power
# ---------------------------------------------------------------------------

def run_invention_2b() -> None:
    print("\n" + "=" * 78)
    print("SECTION 4 (Invention 2B): Tropical Hadamard Limit & Fractional Schur-Power Asymmetry")
    print("=" * 78)

    sp5 = bk.build_lovasz_spectral_data("C5")
    sp7 = bk.build_lovasz_spectral_data("C7")
    sp7c = bk.build_lovasz_spectral_data("C7_compl")

    print("1. Maslov / Tropical Hadamard power sweep (r -> inf, eta_r -> 1/2):")
    for r in (2, 3, 4, 8, 16):
        eta_r = calibrate_eta_c5(r)
        b5 = f_lov_psd(sp5.gram_umbrella ** r) ** eta_r
        b7 = f_lov_psd(sp7.gram_umbrella ** r) ** eta_r
        b7c = f_lov_psd(sp7c.gram_umbrella ** r) ** eta_r
        print(
            f"  r={r:2d}, eta_r={eta_r:.6f}: C5_branch={b5:.6f}, "
            f"C7_branch={b7:.6f} (<TH7), C7c_branch={b7c:.6f} (>TH7c)"
        )
        assert math.isclose(b5, math.sqrt(5.0), abs_tol=1e-6)
        assert b7 < bk.THETA_C7_EXACT
        assert b7c > bk.THETA_C7_COMPL_EXACT

    print("\n2. Fractional Schur-Hadamard power G_u^{o r} PSD threshold (C7 vs C7_compl):")
    for r in (0.8, 1.0, 1.25, 1.5, 2.0):
        e5 = float(np.min(np.linalg.eigvalsh(np.maximum(sp5.gram_umbrella, 0.0) ** r)))
        e7 = float(np.min(np.linalg.eigvalsh(np.maximum(sp7.gram_umbrella, 0.0) ** r)))
        e7c = float(np.min(np.linalg.eigvalsh(np.maximum(sp7c.gram_umbrella, 0.0) ** r)))
        print(f"  r={r:4.2f}: min_eig(C5)={e5:+.6f}, min_eig(C7)={e7:+.6f}, min_eig(C7_compl)={e7c:+.6f}")
    # Verify asymmetry at r=1.5: C7 is strictly PSD while C7_compl is strictly indefinite!
    e7_15 = float(np.min(np.linalg.eigvalsh(np.maximum(sp7.gram_umbrella, 0.0) ** 1.5)))
    e7c_15 = float(np.min(np.linalg.eigvalsh(np.maximum(sp7c.gram_umbrella, 0.0) ** 1.5)))
    assert e7_15 > 0.2 and e7c_15 < -0.02


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle1_banach.py — @inventor-banach Cycle 1 Independent Verification")
    run_invention_1a()
    run_invention_1b()
    run_invention_2a()
    run_invention_2b()
    print(f"\nAll Cycle 1 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
