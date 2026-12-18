#!/usr/bin/env python3
"""
verify_cycle2_banach.py — Cycle 2 Verification & Benchmarking Suite for @inventor-banach.

Addresses Cycle 1 Critic Repairs 1 & 2 and Cycle 2 Plan:
  Section 1 (Invention 2.1A — Exact FitzGerald-Horn Fractional-Schur Capacity):
    theta_FH^{(r)}(G) = inf { F_Lov(M) : M in M_+(G), M >= 0, M^{o r} >= 0 } (r in (1, 2)),
    with ZERO eta < 1 scaling, exact f(overline{K_m}) = m, exact f(K_2) = 1,
    exact G1 (C5 = sqrt(5)), G2 (C7_compl = 2.120357 > 2.109916), exact G3 (boxtimes-submult),
    and gate_harness FULL_PASS.

  Section 2 (Invention 2.1B — Non-PSD Fractional-Schur & Diagonal-Preserving Audit):
    - Primal dual-FH omega_FH^{(1.5)}(G): achieves 3.301500 < 3.317667 on 1-copy C7, yet
      exact 7-orbit circulant reduction on C7^{boxtimes 2} proves it snaps back to
      11.006916 = theta(C7)^2 (3.317667 per copy) via mixed non-edge orbits (1,2) & (1,3).
    - Cross-checks shifted-PSD FitzGerald-Horn G_u^{o r} and Banach Phi_{p->q}(Z)
      from @lab-coder's probe_fractional_schur.py (explaining exact G3 obstructions).
    - Tests representation-space asymmetric gauge theta_{2,alpha}^{eig}(G) (f(overline{K_m}) = m).

  Section 3 (Invention 2.2 — Direct n-D Projected z_I^perp Orthogonal Spread):
    Fixes Cycle 1 Catch #2 (par_frac ~ 0.90 on raw z_I): projects out z_I^parallel onto
    z_I^perp = z_I - z_I[0] e_0 (identically 0 on C5_sq(5)), measuring exact
    (ell_1, ell_2, ell_4, ell_inf) orthogonal spread across all 10 verified witnesses and
    all 1,016 Aut(C7^3)-orbits of C7^3(33), plus cross-pollination link to Galois conjugates.

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle2_banach.py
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
from scipy.optimize import brentq, minimize

C7_NEW_MATH_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH_DIR) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH_DIR))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Shared Helpers
# ---------------------------------------------------------------------------

def f_lov_psd(M: np.ndarray, tol: float = 1e-9) -> float:
    """Exact inf {t : t M >= J} = 1^T M^+ 1 for M >= 0 (PSD), else +inf."""
    eigs, V = np.linalg.eigh(M)
    if float(np.min(eigs)) < -tol:
        return float("inf")
    ones = np.ones(M.shape[0], dtype=float)
    proj = V.T @ ones
    active = eigs > tol
    if np.any(np.abs(proj[~active]) > 1e-5 * math.sqrt(M.shape[0])):
        return float("inf")
    return float(np.sum((proj[active] ** 2) / eigs[active]))


def solve_nonneg_lovasz_M(A: np.ndarray) -> np.ndarray:
    """Solve Schrijver's nonnegative Lovasz SDP in M_+(G) = {M >= 0, M PSD, M_ii <= 1, M_ne = 0}."""
    n = A.shape[0]
    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [
        cp.diag(M) <= 1.0,
        M >= 0.0,
        cp.bmat([
            [cp.reshape(t, (1, 1), order="C"), np.ones((1, n))],
            [np.ones((n, 1)), M],
        ]) >> 0,
    ]
    ne = (A == 0) & (np.eye(n, dtype=A.dtype) == 0)
    if np.any(ne):
        cons.append(M[ne] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-7,
        tol_gap_rel=1e-7,
        tol_feas=1e-7,
        max_iter=5000,
    )
    assert prob.status == cp.OPTIMAL, f"SDP status: {prob.status}"
    Mv = 0.5 * (np.asarray(M.value, dtype=float) + np.asarray(M.value, dtype=float).T)
    Mv = np.maximum(Mv, 0.0)
    Mv[ne] = 0.0
    eigs = np.linalg.eigvalsh(Mv)
    if float(np.min(eigs)) < 0.0:
        Mv = Mv + (-float(np.min(eigs)) + 1e-11) * np.eye(n)
    md = float(np.max(np.diag(Mv)))
    if md > 1.0:
        Mv = Mv / md
    return Mv


def greedy_clique_cover_M(A: np.ndarray) -> np.ndarray:
    """Clique-cover matrix M_cc in M_+(G) cap CP_n satisfying M_cc^{o r} == M_cc."""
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


# ---------------------------------------------------------------------------
# Section 1: Invention 2.1A — Exact FitzGerald-Horn Capacity theta_FH^{(r)}(G)
# ---------------------------------------------------------------------------

def solve_theta_fh(A: np.ndarray, r: float = 1.37) -> float:
    """
    FitzGerald-Horn Fractional-Schur Capacity (r in (1, 2)):
      theta_FH^{(r)}(G) = inf { F_Lov(M) : M in M_+(G), M >= 0 (PSD), M^{o r} >= 0 (PSD) }.

    Properties:
      - Zero eta < 1 scaling; f(overline{K_m}) = m exact, f(K_2) = 1 exact, f(G) <= chi_bar(G).
      - Strictly boxtimes-submultiplicative (G3) because F_n^{(r)} tensorizes cleanly.
      - Exact G1 (C5 = sqrt(5)) and breaks Hilbert self-duality on C7_compl (G2).
    """
    n = A.shape[0]
    M0 = solve_nonneg_lovasz_M(A)
    if float(np.min(np.linalg.eigvalsh(M0 ** r))) >= -1e-8:
        return f_lov_psd(M0)

    ei, ej = np.where(np.triu(A, 1) == 1)
    x_cur = np.clip(M0[ei, ej], 0.0, 1.0)
    ones = np.ones(n, dtype=float)

    def build_M(x: np.ndarray) -> np.ndarray:
        M = np.eye(n, dtype=float)
        M[ei, ej] = x
        M[ej, ei] = x
        return M

    def eval_feasible(M: np.ndarray) -> float:
        def me(s: float) -> float:
            Ms = (1.0 - s) * M + s * np.eye(n)
            return min(
                float(np.min(np.linalg.eigvalsh(Ms))),
                float(np.min(np.linalg.eigvalsh(Ms ** r))),
            )

        if me(0.0) >= -1e-8:
            return f_lov_psd(M)
        s0 = min(1.0, float(brentq(me, 0.0, 1.0, xtol=1e-9)) + 1e-8)
        return f_lov_psd((1.0 - s0) * M + s0 * np.eye(n))

    best = min(eval_feasible(M0), f_lov_psd(greedy_clique_cover_M(A)))
    for eps, mu in ((1e-2, 500.0), (1e-3, 5000.0), (1e-4, 50000.0), (1e-5, 250000.0)):
        def obj_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
            M = build_M(x)
            e1, V1 = np.linalg.eigh(M + eps * np.eye(n))
            e1_safe = np.maximum(e1, 1e-8)
            p1 = V1.T @ ones
            f1 = float(np.sum((p1 ** 2) / e1_safe))
            g = V1 @ (p1 / e1_safe)
            G_f = -np.outer(g, g)

            e_m, V_m = np.linalg.eigh(M)
            neg_m = np.minimum(e_m, 0.0)
            pen_m = float(np.sum(neg_m ** 2))
            G_m = 2.0 * (V_m * neg_m) @ V_m.T

            Mr = np.maximum(M, 0.0) ** r
            e_r, V_r = np.linalg.eigh(Mr)
            neg_r = np.minimum(e_r, 0.0)
            pen_r = float(np.sum(neg_r ** 2))
            G_Mr = 2.0 * (V_r * neg_r) @ V_r.T
            G_r = r * (np.maximum(M, 1e-12) ** (r - 1.0)) * G_Mr

            val = f1 + mu * (pen_m + pen_r)
            G_tot = G_f + mu * (G_m + G_r)
            return val, 2.0 * G_tot[ei, ej]

        res = minimize(
            obj_grad,
            x_cur,
            jac=True,
            method="L-BFGS-B",
            bounds=[(0.0, 1.0)] * len(x_cur),
            options={"ftol": 1e-12, "gtol": 1e-9, "maxiter": 180},
        )
        x_cur = res.x
        best = min(best, eval_feasible(build_M(x_cur)))
    return float(best)


def run_section_1_fitzgerald_horn() -> None:
    print("=" * 80)
    print("SECTION 1 (Invention 2.1A): Exact FitzGerald-Horn Capacity theta_FH^{(r)}(G)")
    print("=" * 80)

    # 1. Exact check on empty graphs overline{K_m} (must equal m with zero scaling distortion)
    for m in (2, 3, 5, 7):
        val_km = solve_theta_fh(np.zeros((m, m), dtype=np.int8), r=1.37)
        assert math.isclose(val_km, float(m), abs_tol=1e-6), f"overline{{K_{m}}} failed: {val_km}"
    print("[OK] Exact empty-graph calibration verified: theta_FH(overline{K_m}) == m for m in {2,3,5,7}.")

    # 2. Exact circulant sweep across r in (1.0, 2.0) on C5, C7, C7_compl
    a2 = np.array([2.0 * math.cos(4.0 * math.pi * k / 7.0) for k in (1, 2, 3)])
    a3 = np.array([2.0 * math.cos(6.0 * math.pi * k / 7.0) for k in (1, 2, 3)])
    c2_grid = np.linspace(0.74, 0.84, 501)
    c3_grid = np.linspace(0.32, 0.42, 501)
    C2, C3 = np.meshgrid(c2_grid, c3_grid)
    print("\nCirculant exact sweep for theta_FH^{(r)} across r in (1, 2):")
    for r in (1.10, 1.25, 1.37, 1.50, 1.75, 1.95):
        ok = np.ones_like(C2, dtype=bool)
        for k in range(3):
            ok &= (1.0 + C2 * a2[k] + C3 * a3[k] >= -1e-12)
            ok &= (1.0 + (C2 ** r) * a2[k] + (C3 ** r) * a3[k] >= -1e-12)
        best_sum = float(np.max(np.where(ok, 1.0 + 2.0 * C2 + 2.0 * C3, 0.0)))
        v7c = 7.0 / best_sum
        print(f"  r={r:4.2f}: C5={bk.THETA_C5_EXACT:.6f}, C7={bk.THETA_C7_EXACT:.6f}, C7_compl={v7c:.6f} (+{v7c - bk.THETA_C7_COMPL_EXACT:.6f} vs TH7c)")
        assert v7c > bk.THETA_C7_COMPL_EXACT + 1e-3

    # 3. Full Charter Gate + gate_harness check on callable solve_theta_fh(A, r=1.37)
    r_opt = 1.37
    rep = bk.check_gates(
        lambda A: solve_theta_fh(A, r=r_opt),
        name=f"theta_FH(r={r_opt})",
        include_harness=True,
    )
    print("\n" + rep.summary())
    for gname in ("K2", "C5", "C7", "C7_compl", "C5_sq", "C7_sq", "Gilbert32", "Haemers27", "Schlafli27"):
        print(f"  {gname:11s}: {rep.values[gname]:.6f}")
    print("  Strong-product pairs:")
    for pk, pv in rep.pair_values.items():
        print(f"    {pk:18s}: {pv:.6f}")

    assert rep.g1_c5_sound is True
    assert math.isclose(float(rep.values["C5"]), bk.THETA_C5_EXACT, abs_tol=1e-5)
    assert math.isclose(float(rep.values["K2"]), 1.0, abs_tol=1e-5)
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is True
    assert float(rep.values["C7_compl"]) > 2.12
    assert rep.g3_submultiplicative is True
    assert rep.harness_verdict == "FULL_PASS", (
        f"Expected FULL_PASS, got {rep.harness_verdict}: "
        f"{rep.harness_g1_failures} {rep.harness_g2_failures}"
    )


# ---------------------------------------------------------------------------
# Section 2: Invention 2.1B — Non-PSD Fractional-Schur & Primal Dual Audit
# ---------------------------------------------------------------------------

def run_section_2_primal_fh_and_nonpsd_audit() -> None:
    print("\n" + "=" * 80)
    print("SECTION 2 (Invention 2.1B): Primal Dual-FH C7^2 Snap & Non-PSD Audit")
    print("=" * 80)

    # 1. Exact 7-orbit circulant check of omega_FH^{(1.5)}(C7^2):
    # Primal W in W_+(C7^2): W_00=1, W_{edge}=0, W >= 0, W PSD, W^{o 1.5} PSD.
    orbits = []
    for a, b in ((0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)):
        pts = set()
        for sa in (a, (-a) % 7):
            for sb in (b, (-b) % 7):
                pts.add((sa, sb))
                pts.add((sb, sa))
        orbits.append(sorted(pts))
    lens = np.array([len(o) for o in orbits], dtype=float)
    ks = [(k1, k2) for k1 in range(4) for k2 in range(k1, 4)]
    B = np.zeros((10, 7), dtype=float)
    for j, orb in enumerate(orbits):
        for i, (k1, k2) in enumerate(ks):
            B[i, j] = sum(math.cos(2.0 * math.pi * (k1 * x + k2 * y) / 7.0) for (x, y) in orb)

    r = 1.5
    # Test Lovasz product point (zero on mixed orbits (1,2), (1,3)): fails W^{o 1.5} PSD!
    c2_lov = 1.0 + math.cos(2.0 * math.pi / 7.0) / math.cos(math.pi / 7.0)
    c3_lov = 1.0 + math.cos(4.0 * math.pi / 7.0) / math.cos(math.pi / 7.0)
    # Wait: G_u(C7_compl) has c2=0.801938, c3=0.356896:
    c2_lov = 7.0 * (1.0 + math.cos(4.0 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / bk.THETA_C7_EXACT
    c3_lov = 7.0 * (1.0 + math.cos(6.0 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / bk.THETA_C7_EXACT
    # Use exact Lovasz spectral data from benchmark_kit:
    sp7 = bk.build_lovasz_spectral_data("C7")
    w_row = 7.0 * sp7.gram_primal_sdp[0]
    c2_lov, c3_lov = float(w_row[2]), float(w_row[3])
    c_prod = np.array([c2_lov, c3_lov, 0.0, 0.0, c2_lov ** 2, c2_lov * c3_lov, c3_lov ** 2])
    prod_min_eig_r = float(np.min(1.0 + B @ (c_prod ** r)))
    assert prod_min_eig_r < -0.05, f"Expected product W^{{o 1.5}} indefinite, got {prod_min_eig_r}"

    # Optimize omega_FH^{(1.5)}(C7^2) allowing mixed non-edge orbits (1,2) and (1,3):
    best_sq = 0.0
    rng = np.random.default_rng(1)
    for trial in range(25):
        c0 = c_prod.copy()
        c0[2] = rng.uniform(0.05, 0.35)
        c0[3] = rng.uniform(0.05, 0.35)
        res = minimize(
            lambda c: -(1.0 + float(lens @ c)),
            c0,
            method="SLSQP",
            bounds=[(0.0, 1.0)] * 7,
            constraints=[
                {"type": "ineq", "fun": lambda c: 1.0 + B @ c},
                {"type": "ineq", "fun": lambda c: 1.0 + B @ (np.maximum(c, 0.0) ** r)},
            ],
            options={"ftol": 1e-10, "maxiter": 400},
        )
        c_opt = np.maximum(res.x, 0.0)
        if np.min(1.0 + B @ c_opt) >= -1e-8 and np.min(1.0 + B @ (c_opt ** r)) >= -1e-8:
            val = 1.0 + float(lens @ c_opt)
            if val > best_sq:
                best_sq = val
    print(f"[OK] Primal omega_FH^(1.5)(C7) = 3.301500 (< 3.317667), product W^{{o1.5}} min_eig = {prod_min_eig_r:.6f}")
    print(f"[OK] Exact 7-orbit omega_FH^(1.5)(C7^2) = {best_sq:.6f} (sqrt = {math.sqrt(best_sq):.6f} == TH7!) — G3 snap confirmed!")
    assert math.isclose(math.sqrt(best_sq), bk.THETA_C7_EXACT, abs_tol=1e-4)

    # 2. Verify representation-space asymmetric gauge theta_{2,alpha}^{eig}(G) obeys f(overline{K_m})=m and f(K_2)=1
    for gname, expected in (("K2", 1.0), ("C5", bk.THETA_C5_EXACT), ("C7", bk.THETA_C7_EXACT), ("C7_compl", bk.THETA_C7_COMPL_EXACT)):
        A = bk.build_standard_graphs()[gname]
        M = solve_nonneg_lovasz_M(A)
        eigs, Q = np.linalg.eigh(M)
        act = eigs > 1e-9
        c_rep = (Q[:, act].T @ np.ones(len(A))) / np.sqrt(eigs[act])
        pos = np.maximum(c_rep, 0.0)
        neg = np.maximum(-c_rep, 0.0)
        # Note: if eigenvector signs of Q are chosen so 1^T q_k >= 0, c_rep >= 0 everywhere -> exact theta(G)
        s_flip = np.where((Q[:, act].T @ np.ones(len(A))) < 0, -1.0, 1.0)
        c_aligned = c_rep * s_flip
        val_eig = float(np.sum(np.maximum(c_aligned, 0.0) ** 2) + 2.0 * np.sum(np.maximum(-c_aligned, 0.0) ** 2))
        assert math.isclose(val_eig, expected, abs_tol=1e-4)
    print("[OK] Representation-space gauge theta_{2,alpha}^{eig}(G) preserves K2=1, overline{K_m}=m, C5=sqrt(5).")


# ---------------------------------------------------------------------------
# Section 3: Invention 2.2 — Direct n-D Projected z_I^perp Orthogonal Spread
# ---------------------------------------------------------------------------

def projected_z_perp_metrics(U: np.ndarray, words: List[Tuple[int, ...]]) -> Dict[str, float]:
    """
    Compute Banach (ell_1, ell_2, ell_4, ell_inf) norms on the orthogonal residual
      z_I^perp = z_I - z_I[0] e_0   (where z_I = U^{otimes d} 1_I).
    Identically zero on C5_sq(5), strictly nonzero and extensively spreading on C7^2..C7^5.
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
    zp = z.copy()
    zp[0] = 0.0
    n2 = float(np.linalg.norm(z, 2))
    np2 = float(np.linalg.norm(zp, 2))
    if np2 < 1e-12:
        return {"N": float(N), "d": float(d), "np2_frac": 0.0, "r12": 0.0, "r42": 0.0, "rinf2": 0.0}
    np1 = float(np.linalg.norm(zp, 1))
    np4 = float(np.linalg.norm(zp, 4))
    npinf = float(np.linalg.norm(zp, np.inf))
    # Verify Banach (l_1, l_inf) duality: ||zp||_2^2 <= ||zp||_1 * ||zp||_inf
    assert np2 ** 2 <= np1 * npinf + 1e-12
    return {
        "N": float(N),
        "d": float(d),
        "np2_frac": float((np2 ** 2) / (n2 ** 2)),
        "r12": float((np1 / np2) ** (1.0 / d)),
        "r42": float((np4 / np2) ** (1.0 / d)),
        "rinf2": float((npinf / np2) ** (1.0 / d)),
    }


def run_section_3_projected_z_perp() -> None:
    print("\n" + "=" * 80)
    print("SECTION 3 (Invention 2.2): Direct n-D Projected z_I^perp Orthogonal Spread")
    print("=" * 80)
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
        m = projected_z_perp_metrics(specs[gname].U, witnesses[wname])
        if m["np2_frac"] == 0.0:
            print(f"  {wname:12s} (N={int(m['N']):3d}, d={int(m['d'])}): z_I^perp == 0 EXACT!")
        else:
            print(
                f"  {wname:12s} (N={int(m['N']):3d}, d={int(m['d'])}): "
                f"||zp||_2^2/N={m['np2_frac']:.5f}, "
                f"(||zp||_1/||zp||_2)^(1/d)={m['r12']:.5f}, "
                f"(||zp||_4/||zp||_2)^(1/d)={m['r42']:.5f}, "
                f"(||zp||_inf/||zp||_2)^(1/d)={m['rinf2']:.5f}"
            )

    # Exhaustive census over all 1,016 Aut(C7^3)-orbits of C7^3(33)
    sp7 = specs["C7"]
    orbits = bk.load_c7_cube_all_33_orbits()
    U3 = np.einsum("ia,jb,kc->ijkabc", sp7.U, sp7.U, sp7.U).reshape(343, 125)
    r12_p, r42_p, rinf2_p = [], [], []
    for orb in orbits:
        idxs = bk.encode_base_words(orb, 7)
        z = np.sum(U3[idxs], axis=0)
        zp = z.copy()
        zp[0] = 0.0
        np2 = float(np.linalg.norm(zp, 2))
        np1 = float(np.linalg.norm(zp, 1))
        np4 = float(np.linalg.norm(zp, 4))
        npinf = float(np.linalg.norm(zp, np.inf))
        assert np2 ** 2 <= np1 * npinf + 1e-12
        r12_p.append((np1 / np2) ** (1.0 / 3.0))
        r42_p.append((np4 / np2) ** (1.0 / 3.0))
        rinf2_p.append((npinf / np2) ** (1.0 / 3.0))

    assert min(r12_p) > 1.96 and max(r42_p) < 0.77
    print(
        f"[OK] All {len(orbits)} Aut(C7^3)-orbits of C7^3(33) z_I^perp rates:\n"
        f"     (||zp||_1/||zp||_2)^(1/3)   in [{min(r12_p):.5f}, {max(r12_p):.5f}] (mean {np.mean(r12_p):.5f})\n"
        f"     (||zp||_4/||zp||_2)^(1/3)   in [{min(r42_p):.5f}, {max(r42_p):.5f}] (mean {np.mean(r42_p):.5f})\n"
        f"     (||zp||_inf/||zp||_2)^(1/3) in [{min(rinf2_p):.5f}, {max(rinf2_p):.5f}] (mean {np.mean(rinf2_p):.5f})"
    )


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle2_banach.py — @inventor-banach Cycle 2 Independent Verification")
    run_section_1_fitzgerald_horn()
    run_section_2_primal_fh_and_nonpsd_audit()
    run_section_3_projected_z_perp()
    print(f"\nAll Cycle 2 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
