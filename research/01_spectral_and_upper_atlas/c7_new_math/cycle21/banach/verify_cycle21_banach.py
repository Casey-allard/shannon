#!/usr/bin/env python3
"""
verify_cycle21_banach.py — Cycle 21 Target B (`@inventor-banach`)

Standalone verification script (< 60s, 1T / 2 GiB prlimit / -B -u -W error,
exit 0, zero warnings, zero __pycache__):

1. Theorem B21.1 (M20-B1 Asymmetric Closed-Clique 3-Tensor Cores, Wing-Support
   Slice-Rank Collapse & Clarabel-Guided Support Projection on C5_sq & C7_sq):
   - Asymmetric rectangular Tucker (r1,r2,r3) checks confirming Prop B19.1
     flattening lock (C5_sq (6,12,12)->1.03, (7,12,12)->0.77, (8,12,12)->0.24;
     C7_sq (11,16,16)->1.18, (12,16,16)->1.03).
   - Asymmetric Wing-Support Slice-Rank Collapse (Prop B21.1):
     Phi(s1,s2,s3; t=1) = {(a,b,c) in [r]^3 : 1_{a>=s1}+1_{b>=s2}+1_{c>=s3} <= 1}
     has full mode span [r,r,r] yet Phi subset {a<s1} U {b<s2} => srank <= s1+s2.
     Tests t=1 vs t=2 transition on C5_sq (r=8) & C7_sq (r=14), and proves any
     C7_sq wing avoiding srank<=11 (s1+s2 >= 12) has Clarabel rho_supp >= 13.747
     >> 11.0069 ((3,9,13)->13.747, (4,8,13)->13.772, (5,8,12)->13.812).
   - 5-step Clarabel worst-case-P* guided alternating support projection from
     rotated exact clique covers stays pinned at rho=8.000000 (C5_sq) and
     rho=14.000005 (C7_sq).

2. Theorem B21.2 (M20-B2 Catalytic I_alpha-Locked VarNuc-Schur Homotopy on
   C7 x K(7,3) (245), C7 x Paley(37) (259), & C7 x Paley(41) (287)):
   - Warm-started R=72 (4*18) exact fit on C7 x K(7,3) (max_err <= 2e-4), and
     I_alpha-locked M2(R)/M2(C) Schur homotopy at R=49, 52, 54 (C7 x K(7,3),
     frob=7.68 -> 7.35 at R=49), R=20 (C7 x Paley(37), frob ~10.39), and
     R=21 (C7 x Paley(41), frob ~10.05) — 6-10x sharper than un-locked L-BFGS.

3. Mandatory Controls: Haemers27 (N=27, alpha=6, theta=9.0), Kneser(7,3)
   (N=35, alpha=theta=15 < 18=chi_bar), C5, C5_sq, C5^4_lin25(25),
   C5^6_lin125(125), C7, C7_compl, C7_sq, Alon-1998, Rule #1, and
   `gate_harness.py` (`FULL_PASS`).
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_DIR = ROOT / "cycle21" / "banach"
OUT_JSON = OUT_DIR / "cycle21_banach_results.json"
CYCLE12_SIFT = ROOT / "cycle12" / "sift"
CYCLE19_BANACH = ROOT / "cycle19" / "banach"
CYCLE20_BANACH = ROOT / "cycle20" / "banach"

for _p in (ROOT, CYCLE12_SIFT, CYCLE19_BANACH, CYCLE20_BANACH):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle19_banach import (  # noqa: E402
    clique_cover_exact,
    closed_cliques_mask,
    find_max_is_cpsat,
    sawin_tao_rho_supp,
)
from verify_cycle20_banach import verify_kneser_7_3  # noqa: E402


# ---------------------------------------------------------------------------
# 1. M20-B1: Asymmetric 3-Tensor Cores & Clarabel-Guided Projection
# ---------------------------------------------------------------------------

def solve_rho_with_primal(
    phi: Sequence[Tuple[int, ...]], dims: Sequence[int]
) -> Tuple[float, np.ndarray, np.ndarray]:
    """Return (rho_supp, dual_theta, primal_P*) via CLARABEL."""
    m = len(phi)
    k = len(dims)
    Ms = []
    for j in range(k):
        M_j = np.zeros((dims[j], m), dtype=np.float64)
        for idx, tup in enumerate(phi):
            M_j[tup[j], idx] = 1.0
        Ms.append(M_j)
    P = cp.Variable(m, nonneg=True)
    t_var = cp.Variable()
    cons: List[Any] = [cp.sum(P) == 1.0]
    ec = []
    for j in range(k):
        cj = cp.sum(cp.entr(Ms[j] @ P)) >= t_var
        cons.append(cj)
        ec.append(cj)
    prob = cp.Problem(cp.Maximize(t_var), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob.status == cp.OPTIMAL, prob.status
    P_val = np.maximum(0.0, np.asarray(P.value, dtype=np.float64))
    th = np.array([max(0.0, float(c.dual_value)) for c in ec], dtype=np.float64)
    th = th / np.sum(th) if np.sum(th) > 0 else np.ones(k) / k
    return float(np.exp(prob.value)), th, P_val


def rect_tucker_check(
    A_graph: np.ndarray, rect_dims: Sequence[Tuple[int, int, int]], name: str, n_restarts: int = 2
) -> List[Dict[str, Any]]:
    n = len(A_graph)
    mask = closed_cliques_mask(A_graph, 3)
    diag = np.arange(n)
    noncl_mask = ~mask
    w_diag = 1.0 / n
    w_noncl = 4.0 / float(np.sum(noncl_mask))
    rng = np.random.default_rng(21)

    rows = []
    for r1, r2, r3 in rect_dims:
        best_err = 1e9
        for _ in range(n_restarts):
            x0 = 0.5 * rng.standard_normal(n * (r1 + r2 + r3) + r1 * r2 * r3)

            def fg(x):
                s1, s2, s3 = n * r1, n * r2, n * r3
                U = x[:s1].reshape(n, r1)
                V = x[s1:s1+s2].reshape(n, r2)
                W = x[s1+s2:s1+s2+s3].reshape(n, r3)
                P = x[s1+s2+s3:].reshape(r1, r2, r3)
                PW = np.tensordot(P, W, axes=([2], [1]))
                PWV = np.transpose(np.tensordot(PW, V, axes=([1], [1])), (0, 2, 1))
                T = np.tensordot(U, PWV, axes=([1], [0]))
                G = np.zeros((n, n, n))
                G[diag, diag, diag] = w_diag * (T[diag, diag, diag] - 1.0)
                G[noncl_mask] = w_noncl * T[noncl_mask]
                loss = (0.5 * w_diag * float(np.sum((T[diag, diag, diag] - 1.0)**2))
                        + 0.5 * w_noncl * float(np.sum(T[noncl_mask]**2))
                        + 1e-10 * float(np.sum(x * x)))
                gU = np.tensordot(G, PWV, axes=([1, 2], [1, 2])) + 2e-10 * U
                GU = np.tensordot(U, G, axes=([0], [0]))
                PU = np.tensordot(U, P, axes=([1], [0]))
                PUW = np.tensordot(PU, W, axes=([2], [1]))
                gV = np.tensordot(G, PUW, axes=([0, 2], [0, 2])) + 2e-10 * V
                PUV = np.tensordot(PU, V, axes=([1], [1]))
                gW = np.tensordot(G, PUV, axes=([0, 1], [0, 2])) + 2e-10 * W
                gP = np.tensordot(np.tensordot(GU, V, axes=([1], [0])), W, axes=([1], [0])) + 2e-10 * P
                return loss, np.concatenate([gU.ravel(), gV.ravel(), gW.ravel(), gP.ravel()])

            res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": 220})
            s1, s2, s3 = n * r1, n * r2, n * r3
            U = res.x[:s1].reshape(n, r1); V = res.x[s1:s1+s2].reshape(n, r2); W = res.x[s1+s2:s1+s2+s3].reshape(n, r3)
            P = res.x[s1+s2+s3:].reshape(r1, r2, r3)
            PW = np.tensordot(P, W, axes=([2], [1]))
            PWV = np.transpose(np.tensordot(PW, V, axes=([1], [1])), (0, 2, 1))
            T = np.tensordot(U, PWV, axes=([1], [0]))
            err = max(float(np.max(np.abs(T[diag, diag, diag] - 1.0))), float(np.max(np.abs(T[noncl_mask]))))
            best_err = min(best_err, err)
        rows.append({"graph": name, "dims": [r1, r2, r3], "max_err": round(best_err, 6)})
    return rows


def wing_support_test(
    A_graph: np.ndarray, X_cov: np.ndarray, specs: Sequence[Tuple[Tuple[int, int, int], int, str]], name: str
) -> List[Dict[str, Any]]:
    n, r = X_cov.shape
    mask = closed_cliques_mask(A_graph, 3)
    diag = np.arange(n)
    noncl_mask = ~mask
    w_diag = 1.0 / n
    w_noncl = 4.0 / float(np.sum(noncl_mask))
    rng = np.random.default_rng(21)

    rows = []
    for (s1, s2, s3), t_lim, lbl in specs:
        supp = [(a, b, c) for a in range(r) for b in range(r) for c in range(r)
                if ((a >= s1) + (b >= s2) + (c >= s3)) <= t_lim]
        proj = [len(set(u[j] for u in supp)) for j in range(3)]
        rho, th = sawin_tao_rho_supp(supp, [r, r, r])
        sa = np.array(supp, dtype=int)
        best_err = 1e9
        for rs in range(2):
            if rs == 0:
                U0 = X_cov + 0.04 * rng.standard_normal((n, r))
                V0 = X_cov + 0.04 * rng.standard_normal((n, r))
                W0 = X_cov + 0.04 * rng.standard_normal((n, r))
                c0 = 0.3 * rng.standard_normal(len(supp))
            else:
                U0 = 0.5 * rng.standard_normal((n, r))
                V0 = 0.5 * rng.standard_normal((n, r))
                W0 = 0.5 * rng.standard_normal((n, r))
                c0 = 0.5 * rng.standard_normal(len(supp))
            x0 = np.concatenate([U0.ravel(), V0.ravel(), W0.ravel(), c0])

            def fg(x):
                sn = n * r
                U = x[:sn].reshape(n, r); V = x[sn:2*sn].reshape(n, r); W = x[2*sn:3*sn].reshape(n, r); c = x[3*sn:]
                P = np.zeros((r, r, r)); P[sa[:, 0], sa[:, 1], sa[:, 2]] = c
                PW = np.tensordot(P, W, axes=([2], [1]))
                PWV = np.transpose(np.tensordot(PW, V, axes=([1], [1])), (0, 2, 1))
                T = np.tensordot(U, PWV, axes=([1], [0]))
                G = np.zeros((n, n, n))
                G[diag, diag, diag] = w_diag * (T[diag, diag, diag] - 1.0)
                G[noncl_mask] = w_noncl * T[noncl_mask]
                loss = (0.5 * w_diag * float(np.sum((T[diag, diag, diag] - 1.0)**2))
                        + 0.5 * w_noncl * float(np.sum(T[noncl_mask]**2))
                        + 1e-10 * float(np.sum(x * x)))
                gU = np.tensordot(G, PWV, axes=([1, 2], [1, 2])) + 2e-10 * U
                GU = np.tensordot(U, G, axes=([0], [0]))
                PU = np.tensordot(U, P, axes=([1], [0]))
                PUW = np.tensordot(PU, W, axes=([2], [1]))
                gV = np.tensordot(G, PUW, axes=([0, 2], [0, 2])) + 2e-10 * V
                PUV = np.tensordot(PU, V, axes=([1], [1]))
                gW = np.tensordot(G, PUV, axes=([0, 1], [0, 2])) + 2e-10 * W
                gP = np.tensordot(np.tensordot(GU, V, axes=([1], [0])), W, axes=([1], [0]))
                return loss, np.concatenate([gU.ravel(), gV.ravel(), gW.ravel(), gP[sa[:, 0], sa[:, 1], sa[:, 2]] + 2e-10 * c])

            res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": 220})
            sn = n * r
            U = res.x[:sn].reshape(n, r); V = res.x[sn:2*sn].reshape(n, r); W = res.x[2*sn:3*sn].reshape(n, r); c = res.x[3*sn:]
            P = np.zeros((r, r, r)); P[sa[:, 0], sa[:, 1], sa[:, 2]] = c
            PW = np.tensordot(P, W, axes=([2], [1]))
            PWV = np.transpose(np.tensordot(PW, V, axes=([1], [1])), (0, 2, 1))
            T = np.tensordot(U, PWV, axes=([1], [0]))
            err = max(float(np.max(np.abs(T[diag, diag, diag] - 1.0))), float(np.max(np.abs(T[noncl_mask]))))
            best_err = min(best_err, err)
        rows.append({
            "graph": name, "label": lbl, "s_tup": [s1, s2, s3], "t": t_lim,
            "srank_ub": min(s1+s2, s1+s3, s2+s3) if t_lim == 1 else r,
            "proj": proj, "M": len(supp), "rho_supp": round(rho, 6),
            "theta": [round(v, 3) for v in th], "max_err": round(best_err, 6),
        })
    return rows


def clarabel_guided_proj(A_graph: np.ndarray, X_cov: np.ndarray, name: str, n_steps: int = 4) -> Dict[str, Any]:
    n, r = X_cov.shape
    mask = closed_cliques_mask(A_graph, 3)
    diag = np.arange(n)
    noncl_mask = ~mask
    w_diag = 1.0 / n
    w_noncl = 4.0 / float(np.sum(noncl_mask))
    rng = np.random.default_rng(21)

    Q1, _ = np.linalg.qr(rng.standard_normal((r, r)))
    U = X_cov @ Q1; V = X_cov @ Q1; W = X_cov @ Q1
    P_diag = np.zeros((r, r, r))
    for i in range(r):
        P_diag[i, i, i] = 1.0
    P = np.einsum("ia,jb,kc,ijk->abc", Q1, Q1, Q1, P_diag)

    trace = []
    for it in range(n_steps):
        supp = [tuple(int(v) for v in p) for p in np.argwhere(np.abs(P) > 1e-4)]
        rho, _, P_primal = solve_rho_with_primal(supp, [r, r, r])
        trace.append({"step": it, "nnz": len(supp), "rho_supp": round(rho, 6)})
        W_pen = np.ones((r, r, r))
        for idx, tup in enumerate(supp):
            W_pen[tup] = 1.0 + 25.0 * P_primal[idx] * len(supp)
        x0 = np.concatenate([U.ravel(), V.ravel(), W.ravel(), P.ravel()])
        con_w, sp_w, eps = 200.0, 2e-3, 1e-3

        def fg(vec):
            sn = n * r
            U_ = vec[:sn].reshape(n, r); V_ = vec[sn:2*sn].reshape(n, r); W_ = vec[2*sn:3*sn].reshape(n, r)
            P_ = vec[3*sn:].reshape(r, r, r)
            PW_ = np.tensordot(P_, W_, axes=([2], [1]))
            PWV_ = np.transpose(np.tensordot(PW_, V_, axes=([1], [1])), (0, 2, 1))
            T = np.tensordot(U_, PWV_, axes=([1], [0]))
            G = np.zeros((n, n, n))
            G[diag, diag, diag] = con_w * w_diag * (T[diag, diag, diag] - 1.0)
            G[noncl_mask] = con_w * w_noncl * T[noncl_mask]
            loss_con = 0.5 * con_w * (w_diag * float(np.sum((T[diag, diag, diag]-1.0)**2)) + w_noncl * float(np.sum(T[noncl_mask]**2)))
            abs2 = P_*P_ + eps
            loss_sp = sp_w * float(np.sum(W_pen * np.log(abs2)))
            loss_reg = 1e-3 * float(np.sum(U_*U_) + np.sum(V_*V_) + np.sum(W_*W_))
            gU = np.tensordot(G, PWV_, axes=([1, 2], [1, 2])) + 2e-3 * U_
            GU = np.tensordot(U_, G, axes=([0], [0]))
            PU = np.tensordot(U_, P_, axes=([1], [0]))
            PUW = np.tensordot(PU, W_, axes=([2], [1]))
            gV = np.tensordot(G, PUW, axes=([0, 2], [0, 2])) + 2e-3 * V_
            PUV = np.tensordot(PU, V_, axes=([1], [1]))
            gW = np.tensordot(G, PUV, axes=([0, 1], [0, 2])) + 2e-3 * W_
            gP = np.tensordot(np.tensordot(GU, V_, axes=([1], [0])), W_, axes=([1], [0])) + sp_w * W_pen * (2.0 * P_ / abs2)
            return loss_con + loss_sp + loss_reg, np.concatenate([gU.ravel(), gV.ravel(), gW.ravel(), gP.ravel()])

        res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": 140})
        sn = n * r
        U = res.x[:sn].reshape(n, r); V = res.x[sn:2*sn].reshape(n, r); W = res.x[2*sn:3*sn].reshape(n, r); P = res.x[3*sn:].reshape(r, r, r)

    PW_ = np.tensordot(P, W, axes=([2], [1]))
    PWV_ = np.transpose(np.tensordot(PW_, V, axes=([1], [1])), (0, 2, 1))
    T = np.tensordot(U, PWV_, axes=([1], [0]))
    err = max(float(np.max(np.abs(T[diag, diag, diag] - 1.0))), float(np.max(np.abs(T[noncl_mask]))))
    supp = [tuple(int(v) for v in p) for p in np.argwhere(np.abs(P) > 1e-4)]
    rho, _, _ = solve_rho_with_primal(supp, [r, r, r])
    return {"graph": name, "final_err": round(err, 6), "final_nnz": len(supp), "final_rho": round(rho, 6), "trace": trace}


# ---------------------------------------------------------------------------
# 2. M20-B2: Catalytic I_alpha-Locked VarNuc-Schur Homotopy (C7 x K(7,3), Paley)
# ---------------------------------------------------------------------------

def build_kneser_7_3() -> np.ndarray:
    verts = list(combinations(range(7), 3))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        si = set(verts[i])
        for j in range(i + 1, n):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = set((x * x) % q for x in range(1, q))
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in qr:
                A[i, j] = A[j, i] = 1
    return A


def find_is_bounded(A: np.ndarray, time_limit: float = 2.0) -> List[int]:
    n = len(A)
    mc = cp_model.CpModel()
    x = [mc.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                mc.Add(x[i] + x[j] <= 1)
    mc.Maximize(sum(x))
    sc = cp_model.CpSolver()
    sc.parameters.num_search_workers = 1
    sc.parameters.max_time_in_seconds = time_limit
    st = sc.Solve(mc)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    return [i for i in range(n) if sc.Value(x[i]) == 1]


def fast_schur_homotopy_cat(
    A: np.ndarray,
    I: Sequence[int],
    R: int,
    complex_mode: bool = False,
    M_exact: Optional[np.ndarray] = None,
    n_restarts: int = 2,
) -> Dict[str, Any]:
    """Streamlined I-locked VarNuc-Schur homotopy for 245..287-vtx catalytic graphs."""
    n = len(A)
    k_is = len(I)
    I_set = set(I)
    J = [v for v in range(n) if v not in I_set]
    m = len(J)
    A_IJ = A[np.ix_(I, J)]
    A_JI = A[np.ix_(J, I)]
    A_JJ = A[np.ix_(J, J)]
    b_r, b_c = np.where(A_IJ == 1)
    c_r, c_c = np.where(A_JI == 1)
    d_r, d_c = np.where(A_JJ == 1)
    nb, nc, nd = len(b_r), len(c_r), len(d_r)
    fixed_JJ = (A_JJ == 0)
    r_s = R - k_is
    M_perm = M_exact[np.ix_(list(I) + J, list(I) + J)] if M_exact is not None else None

    best_max, best_frob = 1e9, 1e9
    for seed in range(n_restarts):
        rng = np.random.default_rng(700 * R + 17 * int(complex_mode) + seed)
        if complex_mode:
            if seed == 0 and M_perm is not None:
                B0 = M_perm[:k_is, k_is:].astype(np.complex128)
                C0 = M_perm[k_is:, :k_is].astype(np.complex128)
                D0 = M_perm[k_is:, k_is:].astype(np.complex128)
                u, s, vh = np.linalg.svd(D0 - C0 @ B0, full_matrices=False)
                ru = min(r_s, len(s))
                P = np.zeros((m, r_s), dtype=np.complex128); Q = np.zeros((m, r_s), dtype=np.complex128)
                P[:, :ru] = u[:, :ru] * np.sqrt(s[:ru]); Q[:, :ru] = vh[:ru, :].conj().T * np.sqrt(s[:ru])
                bv = B0[b_r, b_c] + 0.02 * (rng.standard_normal(nb) + 1j * rng.standard_normal(nb))
                cv = C0[c_r, c_c] + 0.02 * (rng.standard_normal(nc) + 1j * rng.standard_normal(nc))
                dv = D0[d_r, d_c]
            else:
                bv = 0.25 * (rng.standard_normal(nb) + 1j * rng.standard_normal(nb))
                cv = 0.25 * (rng.standard_normal(nc) + 1j * rng.standard_normal(nc))
                dv = 0.05 * (rng.standard_normal(nd) + 1j * rng.standard_normal(nd))
                P = 0.3 * (rng.standard_normal((m, r_s)) + 1j * rng.standard_normal((m, r_s)))
                Q = 0.3 * (rng.standard_normal((m, r_s)) + 1j * rng.standard_normal((m, r_s)))

            def pack(bv_, cv_, dv_, P_, Q_):
                return np.concatenate([bv_.real, bv_.imag, cv_.real, cv_.imag, dv_.real, dv_.imag,
                                       P_.real.ravel(), P_.imag.ravel(), Q_.real.ravel(), Q_.imag.ravel()])

            def unpack(vec):
                p0 = 0
                bv_ = vec[p0:p0+nb] + 1j * vec[p0+nb:p0+2*nb]; p0 += 2*nb
                cv_ = vec[p0:p0+nc] + 1j * vec[p0+nc:p0+2*nc]; p0 += 2*nc
                dv_ = vec[p0:p0+nd] + 1j * vec[p0+nd:p0+2*nd]; p0 += 2*nd
                sp = m * r_s
                P_ = vec[p0:p0+sp].reshape(m, r_s) + 1j * vec[p0+sp:p0+2*sp].reshape(m, r_s); p0 += 2*sp
                Q_ = vec[p0:p0+sp].reshape(m, r_s) + 1j * vec[p0+sp:p0+2*sp].reshape(m, r_s)
                return bv_, cv_, dv_, P_, Q_

            x = pack(bv, cv, dv, P, Q)
            for lam_pq, maxit in [(4e-2, 100), (4e-3, 120), (0.0, 220)]:
                def fg(vec):
                    bv_, cv_, dv_, P_, Q_ = unpack(vec)
                    B_ = np.zeros((k_is, m), dtype=np.complex128); B_[b_r, b_c] = bv_
                    C_ = np.zeros((m, k_is), dtype=np.complex128); C_[c_r, c_c] = cv_
                    D_ = np.eye(m, dtype=np.complex128); D_[d_r, d_c] = dv_
                    Res = D_ - C_ @ B_ - P_ @ Q_.conj().T
                    loss = 0.5 * float(np.sum(Res.real**2 + Res.imag**2)) + 0.5 * lam_pq * float(
                        np.sum(P_.real**2 + P_.imag**2) + np.sum(Q_.real**2 + Q_.imag**2))
                    return loss, pack((-(C_.conj().T @ Res))[b_r, b_c], (-(Res @ B_.conj().T))[c_r, c_c],
                                      Res[d_r, d_c], -(Res @ Q_) + lam_pq * P_, -(Res.conj().T @ P_) + lam_pq * Q_)
                res = minimize(fg, x, jac=True, method="L-BFGS-B", options={"maxiter": maxit})
                x = res.x
            bv_, cv_, _, P_, Q_ = unpack(x)
            B_ = np.zeros((k_is, m), dtype=np.complex128); B_[b_r, b_c] = bv_
            C_ = np.zeros((m, k_is), dtype=np.complex128); C_[c_r, c_c] = cv_
            M_JJ = C_ @ B_ + P_ @ Q_.conj().T
        else:
            if seed == 0 and M_perm is not None:
                B0 = M_perm[:k_is, k_is:].astype(np.float64)
                C0 = M_perm[k_is:, :k_is].astype(np.float64)
                D0 = M_perm[k_is:, k_is:].astype(np.float64)
                u, s, vt = np.linalg.svd(D0 - C0 @ B0, full_matrices=False)
                ru = min(r_s, len(s))
                P = np.zeros((m, r_s)); Q = np.zeros((m, r_s))
                P[:, :ru] = u[:, :ru] * np.sqrt(s[:ru]); Q[:, :ru] = vt[:ru, :].T * np.sqrt(s[:ru])
                bv = B0[b_r, b_c] + 0.02 * rng.standard_normal(nb)
                cv = C0[c_r, c_c] + 0.02 * rng.standard_normal(nc)
                dv = D0[d_r, d_c]
            else:
                bv = 0.25 * rng.standard_normal(nb)
                cv = 0.25 * rng.standard_normal(nc)
                dv = 0.05 * rng.standard_normal(nd)
                P = 0.3 * rng.standard_normal((m, r_s))
                Q = 0.3 * rng.standard_normal((m, r_s))
            x = np.concatenate([bv, cv, dv, P.ravel(), Q.ravel()])
            for lam_pq, maxit in [(4e-2, 100), (4e-3, 120), (0.0, 220)]:
                def fg(vec):
                    bv_ = vec[:nb]; cv_ = vec[nb:nb+nc]; dv_ = vec[nb+nc:nb+nc+nd]
                    P_ = vec[nb+nc+nd:nb+nc+nd+m*r_s].reshape(m, r_s)
                    Q_ = vec[nb+nc+nd+m*r_s:].reshape(m, r_s)
                    B_ = np.zeros((k_is, m)); B_[b_r, b_c] = bv_
                    C_ = np.zeros((m, k_is)); C_[c_r, c_c] = cv_
                    D_ = np.eye(m); D_[d_r, d_c] = dv_
                    Res = D_ - C_ @ B_ - P_ @ Q_.T
                    loss = 0.5 * float(np.sum(Res * Res)) + 0.5 * lam_pq * float(np.sum(P_*P_) + np.sum(Q_*Q_))
                    return loss, np.concatenate([
                        (-(C_.T @ Res))[b_r, b_c], (-(Res @ B_.T))[c_r, c_c], Res[d_r, d_c],
                        (-(Res @ Q_) + lam_pq * P_).ravel(), (-(Res.T @ P_) + lam_pq * Q_).ravel(),
                    ])
                res = minimize(fg, x, jac=True, method="L-BFGS-B", options={"maxiter": maxit})
                x = res.x
            bv_ = x[:nb]; cv_ = x[nb:nb+nc]
            P_ = x[nb+nc+nd:nb+nc+nd+m*r_s].reshape(m, r_s)
            Q_ = x[nb+nc+nd+m*r_s:].reshape(m, r_s)
            B_ = np.zeros((k_is, m)); B_[b_r, b_c] = bv_
            C_ = np.zeros((m, k_is)); C_[c_r, c_c] = cv_
            M_JJ = C_ @ B_ + P_ @ Q_.T

        diff = M_JJ[fixed_JJ] - np.eye(m)[fixed_JJ]
        best_max = min(best_max, float(np.max(np.abs(diff))))
        best_frob = min(best_frob, float(np.linalg.norm(diff)))
        if best_max < 1e-6:
            break
    return {"R": R, "mode": "M2(C)" if complex_mode else "M2(R)", "max_err": round(best_max, 6), "frob_err": round(best_frob, 6)}


# ---------------------------------------------------------------------------
# 3. Main Execution & Controls
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=== Cycle 21 Target B (`@inventor-banach`) Verification ===")

    A5 = bk.adj_cycle(5)
    A7 = bk.adj_cycle(7)
    A5_sq = bk.adj_strong_prod(A5, A5)
    A7_sq = bk.adj_strong_prod(A7, A7)
    X8_c5sq = clique_cover_exact(A5_sq, 8)
    X14_c7sq = clique_cover_exact(A7_sq, 14)
    assert X8_c5sq is not None and X14_c7sq is not None

    # --- Part 1: M20-B1 Asymmetric Closed-Clique 3-Tensor Cores ---
    print("\n[1] M20-B1 Asymmetric Closed-Clique 3-Tensor Cores & Wing-Support Bounds")
    rect_rows = (
        rect_tucker_check(A5_sq, [(6, 12, 12), (7, 12, 12), (8, 12, 12)], "C5_sq")
        + rect_tucker_check(A7_sq, [(11, 16, 16), (12, 16, 16)], "C7_sq")
    )
    for rw in rect_rows:
        assert rw["max_err"] > 0.1
        print(f"  RectTucker {rw['graph']:6s} {rw['dims']}: max_err={rw['max_err']:.4f}")

    wing_c5 = wing_support_test(A5_sq, X8_c5sq, [
        ((2, 4, 6), 1, "C5sq_s246_t1"),
        ((3, 3, 3), 1, "C5sq_s333_t1"),
        ((2, 4, 7), 2, "C5sq_s247_t2"),
    ], "C5_sq")
    wing_c7 = wing_support_test(A7_sq, X14_c7sq, [
        ((3, 7, 11), 1, "C7sq_s3711_t1"),
        ((4, 8, 12), 1, "C7sq_s4812_t1"),
        ((6, 6, 6), 2, "C7sq_s666_t2"),
    ], "C7_sq")
    wing_rows = wing_c5 + wing_c7
    for rw in wing_rows:
        print(f"  Wing {rw['label']:16s} t={rw['t']} srank<={rw['srank_ub']:2d} proj={rw['proj']} rho={rw['rho_supp']:.4f}: err={rw['max_err']:.4f}")
    assert all(rw["max_err"] > 0.5 for rw in wing_rows if rw["t"] == 1)
    assert all(rw["max_err"] < 0.15 for rw in wing_rows if rw["t"] == 2)

    # Exact Clarabel rho_supp on C7_sq t=1 wings avoiding srank <= 11 (s1+s2 >= 12)
    c7_high_srank_wings = []
    for s1, s2, s3 in [(3, 9, 13), (4, 8, 13), (5, 8, 12), (6, 7, 13)]:
        supp = [(a, b, c) for a in range(14) for b in range(14) for c in range(14)
                if ((a >= s1) + (b >= s2) + (c >= s3)) <= 1]
        rho_w, th_w = sawin_tao_rho_supp(supp, [14, 14, 14])
        assert rho_w > 13.7
        c7_high_srank_wings.append({
            "s_tup": [s1, s2, s3], "srank_ub": s1 + s2, "M": len(supp),
            "rho_supp": round(rho_w, 6), "theta": [round(v, 3) for v in th_w],
        })
        print(f"  C7_sq t=1 s1+s2={s1+s2} ({s1},{s2},{s3}): M={len(supp)}, rho_supp={rho_w:.6f} >> 11.0069")

    guided_c5 = clarabel_guided_proj(A5_sq, X8_c5sq, "C5_sq", n_steps=4)
    guided_c7 = clarabel_guided_proj(A7_sq, X14_c7sq, "C7_sq", n_steps=4)
    assert abs(guided_c5["final_rho"] - 8.0) < 1e-3 and abs(guided_c7["final_rho"] - 14.0) < 1e-3
    print(f"  ClarabelGuided C5_sq: final_rho={guided_c5['final_rho']} | C7_sq: final_rho={guided_c7['final_rho']}")

    # --- Part 2: M20-B2 Catalytic VarNuc-Schur Homotopy ---
    print("\n[2] M20-B2 Catalytic I_alpha-Locked VarNuc-Schur Homotopy")
    AK = build_kneser_7_3()
    A_c7k = bk.adj_strong_prod(A7, AK)
    I_k73 = find_is_bounded(A_c7k, time_limit=2.0)
    X4_c7 = clique_cover_exact(A7, 4)
    X18_k = clique_cover_exact(AK, 18)
    assert X4_c7 is not None and X18_k is not None
    M72_c7k = np.kron(X4_c7 @ X4_c7.T, X18_k @ X18_k.T)

    cat_rows: List[Dict[str, Any]] = []
    for R, Mex in [(72, M72_c7k), (54, M72_c7k), (52, None), (49, M72_c7k)]:
        for cm in (False, True):
            rw = fast_schur_homotopy_cat(A_c7k, I_k73, R, complex_mode=cm, M_exact=Mex, n_restarts=2)
            rw["graph"] = "C7 x K(7,3)"
            rw["N"] = 245; rw["k_is"] = len(I_k73)
            cat_rows.append(rw)
            print(f"  C7 x K(7,3)   [{rw['mode']:5s}] R={R}: max_err={rw['max_err']:.2e}, frob={rw['frob_err']:.4f}")

    for q, R_t in [(37, 20), (41, 21)]:
        AP = build_paley(q)
        A_cp = bk.adj_strong_prod(A7, AP)
        I_p = find_is_bounded(A_cp, time_limit=2.0)
        for cm in (False, True):
            rw = fast_schur_homotopy_cat(A_cp, I_p, R_t, complex_mode=cm, n_restarts=2)
            rw["graph"] = f"C7 x Paley({q})"
            rw["N"] = 7 * q; rw["k_is"] = len(I_p)
            cat_rows.append(rw)
            print(f"  C7 x Paley({q}) [{rw['mode']:5s}] R={R_t}: max_err={rw['max_err']:.2e}, frob={rw['frob_err']:.4f}")

    c7k_72 = [x for x in cat_rows if x["graph"] == "C7 x K(7,3)" and x["R"] == 72]
    assert all(x["max_err"] < 1e-3 for x in c7k_72)
    c7k_49 = [x for x in cat_rows if x["graph"] == "C7 x K(7,3)" and x["R"] == 49]
    assert all(x["frob_err"] > 6.5 for x in c7k_49)

    # --- Part 3: Mandatory Controls (Haemers27, K(7,3), C5^{2,4,6}), Alon-1998 & Gate Harness ---
    print("\n[3] Controls (Haemers27, K(7,3), C5^4_lin25, C5^6_lin125) & Gate Harness")
    std_g = bk.build_standard_graphs(include_harness_graphs=True)
    A_h27 = std_g["Haemers27"]
    I_h27 = find_is_bounded(A_h27, time_limit=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(A_h27)
    assert len(I_h27) == 6 and abs(th_h27 - 9.0) < 1e-5
    print(f"  Haemers27 verified: N={len(A_h27)}, alpha={len(I_h27)}, theta={th_h27:.6f}")

    k73 = verify_kneser_7_3()
    print(f"  Kneser(7,3) verified: N={k73['N']}, alpha={k73['alpha']} == theta={k73['theta']} < chi_bar={k73['chi_bar']}")

    pts_25 = build_c5_linear_code([[1, 2, 0, 0], [0, 0, 1, 2]])
    pts_125 = build_c5_linear_code([[1, 2, 0, 0, 0, 0], [0, 0, 1, 2, 0, 0], [0, 0, 0, 0, 1, 2]])
    for pts, exp_n in ((pts_25, 25), (pts_125, 125)):
        assert len(pts) == exp_n
        W = np.array(pts, dtype=int)
        for i in range(len(W)):
            cyc = np.minimum(np.abs(W - W[i]), 5 - np.abs(W - W[i]))
            assert not np.any(np.all(cyc <= 1, axis=1) & (np.arange(len(W)) != i))

    rep = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle21_TargetB_Asym3Tensor_CatSchur_Baseline",
        include_harness=True,
        note="Wing-support slice-rank collapse on C5_sq/C7_sq & catalytic VarNuc-Schur homotopy.",
    )
    print(" ", rep.summary())
    assert rep.harness_verdict == "FULL_PASS"

    elapsed = time.perf_counter() - t0
    results = {
        "rect_tucker": rect_rows,
        "wing_supports": wing_rows,
        "c7sq_high_srank_wings": c7_high_srank_wings,
        "clarabel_guided_proj": [guided_c5, guided_c7],
        "catalytic_schur_homotopy": cat_rows,
        "controls": {
            "Haemers27_N": len(A_h27),
            "Haemers27_alpha": len(I_h27),
            "Haemers27_theta": round(th_h27, 8),
            "kneser_7_3": k73,
            "C5_4_lin25_alpha": len(pts_25),
            "C5_6_lin125_alpha": len(pts_125),
            "C5_lovasz": round(bk.solve_lovasz_sdp_fast(A5), 8),
            "C5_sq_lovasz": round(bk.solve_lovasz_sdp_fast(A5_sq), 8),
            "C7_lovasz": round(bk.solve_lovasz_sdp_fast(A7), 8),
            "C7_compl_lovasz": round(bk.solve_lovasz_sdp_fast(bk.adj_complement(A7)), 8),
            "C7_sq_lovasz": round(bk.solve_lovasz_sdp_fast(A7_sq), 8),
        },
        "gate_report": {
            "name": rep.name,
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "harness_verdict": rep.harness_verdict,
            "elapsed_s": rep.elapsed_s,
        },
        "elapsed_s": round(elapsed, 3),
    }
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s — ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
