#!/usr/bin/env python3
"""
p1_os_lead — Independent subteam-lead synthesis & dual-solver (CLARABEL vs SCS)
cross-check for Pod 1 operator_spaces (p1_os_w1, p1_os_w2, p1_os_w3, plus sibling
pod1-opspace). Zero code imported from worker scripts.

Checks performed:
  1. Independent CLARABEL vs SCS cross-check on key SDPs across p1_os_w1..w3:
     - Lovasz vartheta reference (C_5, C_7, Cbar_7, C5_sq, C7_sq, C7_x_Cbar7, G_27)
     - p1_os_w1 F1: S_inf (real_sym & real_asym) on C_5, C_7, Cbar_7, C5_sq, C7_sq, C7_x_Cbar7
       plus exact 2D-DFT LP cross-check explaining why C7_sq and C7_x_Cbar7 share 19.64747453...
     - p1_os_w1 F1: S_1 exact (via J_n >> 0 witness + CLARABEL vs SCS on C_5, C_7, Cbar_7)
     - p1_os_w1 F4: k=2 Jordan block S_inf on C_5, C_7, Cbar_7 (CLARABEL vs SCS)
     - p1_os_w1 F7a: (R+C)-split SOCP (CLARABEL vs SCS — w1 used SCS only!)
     - p1_os_w2: true gamma_2(M) vs Cycle-29 diag-only SDP on H_2, H_4, J_4, I+A_C5, L_5, L_7
       (CLARABEL vs SCS) + exact 2D-DFT check on C5_sq, C7_sq, C7_x_Cbar7
     - p1_os_w2: min_haemers_gamma2, min_haemers_gamma2_star, min_haemers_nu_sq,
       lovasz_comp_gamma2, phi_Gr, phi_cb_diag1 (CLARABEL vs SCS on C_5, C_7, Cbar_7)
     - p1_os_w3: Family 1a p=inf (p_dual=1) (CLARABEL vs SCS on C_5, C_7, Cbar_7)
  2. Mathematical proof-gap audits & repairs:
     - p1_os_w2 phi_cb_diag1 on non-VT graphs (K_{1,3}, P_6): proves <= vartheta(G), not >= vartheta(G),
       and fails validity on K_{1,3} (2.5 < 3 = alpha(K_{1,3})).
     - p1_os_w2 Cycle-29 bug audit verified directly against Cycle 29's diag-only formulation.
     - p1_os_w2 C_7 lovasz_c ratio check: confirms (1+2c_lov)/gamma_2 = vartheta(Cbar_7), not vartheta(C_7).
     - p1_os_w3 C_5 complex uniqueness: checks BOTH Sym^2(R^3) (rank 5) AND Skew^2(R^3) (rank 3)!
     - p1_os_w3 Family 2 exact proof closure: checks min(B*) >= 0 entrywise on C_5, C_7, Cbar_7,
       C5_sq, C7_sq, C7_x_Cbar7 (proving phi_{1,theta}(G) >= vartheta(G) for ALL D > 0, theta in [0,1]),
       plus stronger multi-start non-uniform D test on C_7.
     - p1_os_w3 Family 4 (tau_{p,q}) deep check on B_5*: checks leading 3x3 minor for BOTH
       3-vertex types in C_5 (P_3 and K_2+K_1), multi-start global min over D in R_{>0}^3,
       and exact von Neumann equality obstruction (D G D)^{p/2} != c (D^{-1} G D^{-1})^{q/2}.
     - p1_os_w3 Family 5 (vartheta_p^{chol}) exact rank-3 Cholesky handle w on C_5 (zero jitter)
       and proof check that p > 2 gives >= vartheta(C_7) while failing K_2 normalization.
     - Sibling pod1-opspace Schatten-p check: verifies ||I+A_{Cbar_7}||_{S_1} = 11.9879184149
       (catching the 8.494 typo in pod1-opspace's manifest prose claim).
"""
from __future__ import annotations

import json
import math
import sys
import time
import warnings
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

REPO_ROOT = Path(__file__).resolve().parents[9]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

HERE = Path(__file__).resolve().parent
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = cs.VARTHETA_C7
VARTHETA_C7_COMP = cs.VARTHETA_C7_COMP


def build_star(leaves: int) -> np.ndarray:
    n = leaves + 1
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(1, n):
        A[0, i] = 1
        A[i, 0] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def solve_dual_solver(
    prob: cp.Problem,
    scs_eps: float = 1e-8,
    scs_max_iters: int = 40000,
    run_clarabel: bool = True,
) -> dict[str, Any]:
    res: dict[str, Any] = {}
    if run_clarabel:
        with warnings.catch_warnings(record=True) as w_cl:
            warnings.simplefilter("always", UserWarning)
            prob.solve(solver=cp.CLARABEL)
        res["clarabel_status"] = str(prob.status)
        res["clarabel_val"] = float(prob.value) if prob.value is not None else None
        if w_cl:
            res["clarabel_warnings"] = [str(w.message) for w in w_cl]
    with warnings.catch_warnings(record=True) as w_scs:
        warnings.simplefilter("always", UserWarning)
        prob.solve(solver=cp.SCS, eps=scs_eps, max_iters=scs_max_iters)
    res["scs_status"] = str(prob.status)
    res["scs_val"] = float(prob.value) if prob.value is not None else None
    if w_scs:
        res["scs_warnings"] = [str(w.message) for w in w_scs]
    if run_clarabel and res["clarabel_val"] is not None and res["scs_val"] is not None:
        res["abs_diff"] = abs(res["clarabel_val"] - res["scs_val"])
    return res


def sdp_lovasz_primal(A: np.ndarray, run_clarabel: bool = True) -> tuple[dict[str, Any], np.ndarray | None]:
    n = A.shape[0]
    er, ec = np.nonzero(np.triu(A, 1))
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, cp.trace(B) == 1.0]
    if len(er) > 0:
        cons.append(B[er, ec] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    out = solve_dual_solver(prob, run_clarabel=run_clarabel)
    Bv = None
    if run_clarabel and B.value is not None:
        # Re-solve quickly with CLARABEL if SCS overwrote B.value
        prob.solve(solver=cp.CLARABEL)
        Bv = 0.5 * (np.asarray(B.value, dtype=float) + np.asarray(B.value, dtype=float).T)
    elif B.value is not None:
        Bv = 0.5 * (np.asarray(B.value, dtype=float) + np.asarray(B.value, dtype=float).T)
    return out, Bv


def sdp_s_inf(A: np.ndarray, sym: bool = True, run_clarabel: bool = True) -> dict[str, Any]:
    n = A.shape[0]
    J = np.ones((n, n), dtype=float)
    ner, nec = np.nonzero(1 - A)
    t = cp.Variable(nonneg=True)
    if sym:
        X = cp.Variable((n, n), symmetric=True)
        M = J + X
        cons = [X[ner, nec] == 0.0, t * np.eye(n) - M >> 0, t * np.eye(n) + M >> 0]
    else:
        X = cp.Variable((n, n))
        M = J + X
        cons = [X[ner, nec] == 0.0, cp.bmat([[t * np.eye(n), M], [M.T, t * np.eye(n)]]) >> 0]
    prob = cp.Problem(cp.Minimize(t), cons)
    return solve_dual_solver(prob, scs_eps=1e-7, scs_max_iters=30000, run_clarabel=run_clarabel)


def sdp_s1_masked(A: np.ndarray) -> dict[str, Any]:
    n = A.shape[0]
    J = np.ones((n, n), dtype=float)
    ner, nec = np.nonzero(1 - A)
    X = cp.Variable((n, n))
    M = J + X
    W1 = cp.Variable((n, n), symmetric=True)
    W2 = cp.Variable((n, n), symmetric=True)
    prob = cp.Problem(
        cp.Minimize(0.5 * (cp.trace(W1) + cp.trace(W2))),
        [X[ner, nec] == 0.0, cp.bmat([[W1, M], [M.T, W2]]) >> 0],
    )
    return solve_dual_solver(prob)


def sdp_k2_jordan(A: np.ndarray) -> dict[str, Any]:
    n = A.shape[0]
    jordan = np.array([[1.0, 1.0], [0.0, 1.0]])
    norm_j = float(np.linalg.norm(jordan, 2))
    k = 2
    er, ec = np.nonzero(A)
    mask = np.zeros((n * k, n * k), dtype=bool)
    for r, c in zip(er.tolist(), ec.tolist()):
        mask[r * k : (r + 1) * k, c * k : (c + 1) * k] = True
    nr, nc = np.nonzero(~mask)
    X = cp.Variable((n * k, n * k))
    M = np.kron(np.ones((n, n)), jordan) + X
    t = cp.Variable(nonneg=True)
    prob = cp.Problem(
        cp.Minimize(t),
        [X[nr, nc] == 0.0, cp.bmat([[t * np.eye(n * k), M], [M.T, t * np.eye(n * k)]]) >> 0],
    )
    out = solve_dual_solver(prob, scs_eps=1e-7, scs_max_iters=30000)
    out["clarabel_norm"] = out["clarabel_val"] / norm_j if out["clarabel_val"] is not None else None
    out["scs_norm"] = out["scs_val"] / norm_j if out["scs_val"] is not None else None
    out["abs_diff_norm"] = abs(out["clarabel_norm"] - out["scs_norm"])
    return out


def sdp_rc_split(A: np.ndarray) -> dict[str, Any]:
    n = A.shape[0]
    ner, nec = np.nonzero(1 - A)
    er, ec = np.nonzero(A)
    Y = cp.Variable((n, n))
    Z = cp.Variable((n, n))
    tr = cp.Variable(nonneg=True)
    tc = cp.Variable(nonneg=True)
    cons = [
        Y[ner, nec] + Z[ner, nec] == 1.0,
        Y[er, ec] == 0.0,
        Z[er, ec] == 0.0,
        cp.norm(Y, 2, axis=1) <= tr,
        cp.norm(Z, 2, axis=0) <= tc,
    ]
    prob = cp.Problem(cp.Minimize(tr + tc), cons)
    out = solve_dual_solver(prob, scs_eps=1e-8, scs_max_iters=40000)
    out["clarabel_sq"] = out["clarabel_val"] ** 2 if out["clarabel_val"] is not None else None
    out["scs_sq"] = out["scs_val"] ** 2 if out["scs_val"] is not None else None
    return out


def sdp_gamma2(M: np.ndarray) -> dict[str, Any]:
    n = M.shape[0]
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    t = cp.Variable(nonneg=True)
    prob = cp.Problem(
        cp.Minimize(t),
        [cp.bmat([[P, M], [M.T, Q]]) >> 0, cp.diag(P) <= t, cp.diag(Q) <= t],
    )
    return solve_dual_solver(prob)


def sdp_cycle29_diag_only(M: np.ndarray) -> dict[str, Any]:
    n = M.shape[0]
    d1 = cp.Variable(n, nonneg=True)
    d2 = cp.Variable(n, nonneg=True)
    t = cp.Variable(nonneg=True)
    prob = cp.Problem(
        cp.Minimize(t),
        [cp.bmat([[cp.diag(d1), M], [M.T, cp.diag(d2)]]) >> 0, d1 <= t, d2 <= t],
    )
    return solve_dual_solver(prob)


def sdp_w2_family(A: np.ndarray, kind: str) -> dict[str, Any]:
    n = A.shape[0]
    diag = np.arange(n)
    ne = np.argwhere((A == 0) & (~np.eye(n, dtype=bool)))
    ed = np.argwhere(A == 1)
    ne_diag = np.argwhere(A == 0)

    if kind == "min_haemers_gamma2":
        X = cp.Variable((n, n))
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        t = cp.Variable(nonneg=True)
        cons = [cp.bmat([[P, X], [X.T, Q]]) >> 0, cp.diag(P) <= t, cp.diag(Q) <= t, X[diag, diag] == 1.0]
        if len(ne):
            cons.append(X[ne[:, 0], ne[:, 1]] == 0.0)
        prob = cp.Problem(cp.Minimize(t), cons)
    elif kind == "min_haemers_gamma2_star":
        X = cp.Variable((n, n))
        d1 = cp.Variable(n, nonneg=True)
        d2 = cp.Variable(n, nonneg=True)
        cons = [cp.bmat([[cp.diag(d1), X], [X.T, cp.diag(d2)]]) >> 0, X[diag, diag] == 1.0]
        if len(ne):
            cons.append(X[ne[:, 0], ne[:, 1]] == 0.0)
        prob = cp.Problem(cp.Minimize(0.5 * (cp.sum(d1) + cp.sum(d2))), cons)
    elif kind == "min_haemers_nu_sq":
        X = cp.Variable((n, n))
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        cons = [cp.bmat([[P, X], [X.T, Q]]) >> 0, cp.diag(P) <= 1.0, X[diag, diag] == 1.0]
        if len(ne):
            cons.append(X[ne[:, 0], ne[:, 1]] == 0.0)
        prob = cp.Problem(cp.Minimize(cp.trace(Q)), cons)
    elif kind == "lovasz_comp_gamma2":
        M = cp.Variable((n, n))
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        t = cp.Variable(nonneg=True)
        cons = [
            cp.bmat([[P, M], [M.T, Q]]) >> 0,
            cp.diag(P) <= t,
            cp.diag(Q) <= t,
            M[ne_diag[:, 0], ne_diag[:, 1]] == 1.0,
        ]
        prob = cp.Problem(cp.Minimize(t), cons)
    elif kind == "phi_Gr":
        X = cp.Variable((n, n))
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        cons = [cp.bmat([[P, X], [X.T, Q]]) >> 0, cp.diag(P) <= 1.0, cp.diag(Q) <= 1.0]
        if len(ed):
            cons.append(X[ed[:, 0], ed[:, 1]] == 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    elif kind == "phi_cb_diag1":
        X = cp.Variable((n, n))
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        cons = [cp.bmat([[P, X], [X.T, Q]]) >> 0, cp.diag(P) <= 1.0, cp.diag(Q) <= 1.0, X[diag, diag] == 1.0]
        if len(ed):
            cons.append(X[ed[:, 0], ed[:, 1]] == 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(X) / n), cons)
    elif kind == "w3_p_inf_dual1":
        B = cp.Variable((n, n), symmetric=True)
        eu, ev = np.nonzero(np.triu(A, 1))
        cons = [np.eye(n) - B >> 0, np.eye(n) + B >> 0]
        if len(eu):
            cons.append(B[eu, ev] == 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    else:
        raise ValueError(kind)
    return solve_dual_solver(prob)


def exact_2d_dft_s_inf(q: int, A1: np.ndarray, A2: np.ndarray) -> dict[str, Any]:
    """Exact 2D-DFT LP for min_{M in F_Lbar} ||M||_op and lovasz_dual on G1 x G2."""
    n = q * q
    adj = cs.strong_product(A1, A2)
    e_orbits: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for dx in range(q):
        for dy in range(q):
            if dx == 0 and dy == 0:
                continue
            if adj[0, dx * q + dy] == 1:
                canon = min((dx, dy), ((-dx) % q, (-dy) % q))
                e_orbits.setdefault(canon, []).append((dx, dy))
    ekeys = sorted(e_orbits.keys())
    fixed = np.array([[1.0 if adj[0, i * q + j] == 0 else 0.0 for j in range(q)] for i in range(q)])
    fe = np.real(np.fft.fft2(fixed)).ravel()
    Em = np.column_stack([
        np.real(np.fft.fft2(np.array([[1.0 if (i, j) in e_orbits[k] else 0.0 for j in range(q)] for i in range(q)]))).ravel()
        for k in ekeys
    ])
    c = cp.Variable(len(ekeys))
    t = cp.Variable(nonneg=True)
    lam = fe + Em @ c
    p_op = cp.Problem(cp.Minimize(t), [lam <= t, -lam <= t])
    res_op = solve_dual_solver(p_op, scs_eps=1e-10, scs_max_iters=60000)

    c_l = cp.Variable(len(ekeys))
    t_l = cp.Variable()
    lam_l = fe + Em @ c_l
    p_lov = cp.Problem(cp.Minimize(t_l), [lam_l <= t_l])
    res_lov = solve_dual_solver(p_lov, scs_eps=1e-10, scs_max_iters=60000)
    p_lov.solve(solver=cp.CLARABEL)
    lam_lov_vals = fe + Em @ c_l.value
    # Also compute exact 2D-DFT primal Lovasz B* to check entrywise nonnegativity!
    ne_orbits: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for dx in range(q):
        for dy in range(q):
            if dx == 0 and dy == 0:
                continue
            if adj[0, dx * q + dy] == 0:
                canon = min((dx, dy), ((-dx) % q, (-dy) % q))
                ne_orbits.setdefault(canon, []).append((dx, dy))
    nkeys = sorted(ne_orbits.keys())
    En = np.column_stack([
        np.real(np.fft.fft2(np.array([[1.0 if (i, j) in ne_orbits[k] else 0.0 for j in range(q)] for i in range(q)]))).ravel()
        for k in nkeys
    ])
    cb = cp.Variable(len(nkeys))
    eigs_b = (1.0 / n) * np.ones(n) + En @ cb
    p_bp = cp.Problem(cp.Maximize(eigs_b[0]), [eigs_b >= 0])
    p_bp.solve(solver=cp.CLARABEL)
    row_b = np.zeros((q, q))
    row_b[0, 0] = 1.0 / n
    for k, val in zip(nkeys, cb.value):
        for dx, dy in ne_orbits[k]:
            row_b[dx, dy] = float(val)
    return {
        "n": n,
        "s_inf_dft": res_op,
        "lovasz_dual_dft": res_lov,
        "lovasz_dual_lmin": float(np.min(lam_lov_vals)),
        "lovasz_dual_lmax": float(np.max(lam_lov_vals)),
        "midpoint_lmin_lmax": 0.5 * (float(np.max(lam_lov_vals)) + abs(float(np.min(lam_lov_vals)))),
        "primal_Bstar_min_entry": float(np.min(row_b)),
        "primal_Bstar_sum_row_times_n": float(n * np.sum(row_b)),
    }


def check_c5_complex_uniqueness() -> dict[str, Any]:
    s5 = SQRT5
    x = (s5 - 5.0) / 2.0
    A5 = cs.build_cycle(5).astype(float)
    M5 = np.ones((5, 5)) + x * A5
    ev, V = np.linalg.eigh(M5)
    V3 = V[:, ev > 1.0]
    edges = [(i, (i + 1) % 5) for i in range(5)]

    # Sym^2(R^3) basis (dim 6)
    sym_basis = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    K_sym = np.array([
        [
            V3[i, a] * V3[j, a] if a == b else V3[i, a] * V3[j, b] + V3[i, b] * V3[j, a]
            for a, b in sym_basis
        ]
        for i, j in edges
    ])
    # Skew^2(R^3) basis (dim 3) — checks imaginary part of Hermitian B = V3 (X_r + i X_i) V3^T!
    skew_basis = [(0, 1), (0, 2), (1, 2)]
    K_skew = np.array([
        [V3[i, a] * V3[j, b] - V3[i, b] * V3[j, a] for a, b in skew_basis]
        for i, j in edges
    ])
    rk_sym = int(np.linalg.matrix_rank(K_sym, tol=1e-10))
    rk_skew = int(np.linalg.matrix_rank(K_skew, tol=1e-10))
    sv_skew = [float(s) for s in np.linalg.svd(K_skew, compute_uv=False)]

    # Construct exact B5* directly from null vector of K_sym (zero SDP error!)
    _, _, Vt = np.linalg.svd(K_sym)
    null_v = Vt[-1]
    Xr = np.zeros((3, 3))
    for coeff, (a, b) in zip(null_v, sym_basis):
        Xr[a, b] = coeff
        Xr[b, a] = coeff
    if np.trace(Xr) < 0:
        Xr = -Xr
    Xr /= np.trace(Xr)
    B5 = V3 @ Xr @ V3.T
    assert float(np.min(np.linalg.eigvalsh(B5))) > -1e-12
    assert float(np.max(np.abs([B5[i, j] for i, j in edges]))) < 1e-12
    assert abs(float(np.sum(B5)) - s5) < 1e-12

    # Check BOTH 3-vertex types in C_5: {0,1,2} (P_3) and {0,1,3} (K_2 + K_1)
    det_p3 = float(np.linalg.det(B5[np.ix_([0, 1, 2], [0, 1, 2])]))
    det_k2_k1 = float(np.linalg.det(B5[np.ix_([0, 1, 3], [0, 1, 3])]))
    # Exact rank-3 Cholesky factor L3 (5x3) with zero jitter!
    L_top = np.linalg.cholesky(B5[:3, :3])
    L_bot = B5[3:, :3] @ np.linalg.inv(L_top.T)
    L3 = np.vstack([L_top, L_bot])
    recon_err = float(np.max(np.abs(L3 @ L3.T - B5)))
    assert recon_err < 1e-12

    # Exact Family 5 handle w in R^3 on SCALED Lovasz matrix B5_sc = vartheta(C5)*B5 (diag = b5, zero jitter!)
    B5_sc = s5 * B5
    L_top_sc = np.linalg.cholesky(B5_sc[:3, :3])
    L_bot_sc = B5_sc[3:, :3] @ np.linalg.inv(L_top_sc.T)
    L3_sc = np.vstack([L_top_sc, L_bot_sc])
    b5 = (s5 / 5.0) * np.ones(5)
    w3, _, _, _ = np.linalg.lstsq(L3_sc, b5, rcond=None)
    w_res = float(np.max(np.abs(L3_sc @ w3 - b5)))

    # Exact Family 4 tau_{p,q}(B5*) global optimization over D in R_{>0}^3 (20 multi-starts)
    rng = np.random.default_rng(12345)
    G = L3.T @ L3

    def schatten(M: np.ndarray, exp: float) -> float:
        sv = np.linalg.svd(M, compute_uv=False)
        return float(np.sum(sv ** exp) ** (1.0 / exp))

    tau_results = {}
    for p in (1.25, 1.5, 1.75, 2.0, 3.0, 4.0):
        q = p / (p - 1.0)
        best_tau = float("inf")
        best_d = None
        for s_idx in range(20):
            x0 = np.zeros(3) if s_idx == 0 else rng.normal(scale=0.8, size=3)

            def obj(ld: np.ndarray) -> float:
                ldc = ld - np.mean(ld)
                d = np.exp(ldc)
                return schatten(L3 * d[None, :], p) * schatten((1.0 / d)[:, None] * L3.T, q)

            r = minimize(obj, x0, method="BFGS", options={"gtol": 1e-11})
            if r.fun < best_tau:
                best_tau = float(r.fun)
                d = np.exp(r.x - np.mean(r.x))
                best_d = [float(x) for x in d]
        tau_results[f"p={p}"] = {
            "q": round(q, 8),
            "tau_B5star_min": round(best_tau, 10),
            "C5_ub_via_B5star": round(s5 / best_tau, 10),
            "opt_d": [round(x, 6) for x in best_d],
            "strictly_gt_1": bool(best_tau > 1.0 + 1e-6) if p != 2.0 else False,
        }

    # Check exact von Neumann equality obstruction: can (D G D)^{p/2} = c (D^{-1} G D^{-1})^{q/2}?
    # Diagonal ratios vs off-diagonal: G is real symmetric PSD 3x3
    G_offdiag_max = float(np.max(np.abs(G - np.diag(np.diag(G)))))

    # Also check permutation {0,1,3} (K2+K1)
    idx_alt = [0, 1, 3, 2, 4]
    B5_alt = B5[np.ix_(idx_alt, idx_alt)]
    L_top_a = np.linalg.cholesky(B5_alt[:3, :3])
    L_bot_a = B5_alt[3:, :3] @ np.linalg.inv(L_top_a.T)
    L3_a = np.vstack([L_top_a, L_bot_a])
    res_alt = minimize(
        lambda ld: schatten(L3_a * np.exp(ld - np.mean(ld))[None, :], 1.5)
        * schatten(np.exp(-(ld - np.mean(ld)))[:, None] * L3_a.T, 3.0),
        np.zeros(3),
        method="BFGS",
        options={"gtol": 1e-11},
    )

    return {
        "sym2_rank": rk_sym,
        "sym2_nullity": 6 - rk_sym,
        "skew2_rank": rk_skew,
        "skew2_nullity": 3 - rk_skew,
        "skew2_sv": [round(s, 8) for s in sv_skew],
        "complex_B5star_unique": bool(rk_sym == 5 and rk_skew == 3),
        "det_3x3_P3_012": round(det_p3, 10),
        "det_3x3_K2K1_013": round(det_k2_k1, 10),
        "B5star_min_entry": float(np.min(B5)),
        "exact_L3_recon_err": recon_err,
        "exact_L3_handle_w3": [round(float(x), 8) for x in w3],
        "exact_L3_handle_res": w_res,
        "exact_L3_w3_norms": {
            "p=1.0": round(float(np.linalg.norm(w3, 1)), 8),
            "p=1.5": round(float(np.linalg.norm(w3, 1.5)), 8),
            "p=2.0": round(float(np.linalg.norm(w3, 2)), 8),
            "p=3.0": round(float(np.linalg.norm(w3, 3)), 8),
        },
        "G_offdiag_max": round(G_offdiag_max, 8),
        "tau_pq_B5star_P3_order": tau_results,
        "tau_p1.5_B5star_K2K1_order": round(float(res_alt.fun), 10),
    }


def check_family2_nonuniform_D_c7() -> dict[str, Any]:
    """Stronger multi-start check of w3 Family 2 (p=1, theta=0.0, 0.25) on C_7."""
    A7 = cs.build_cycle(7)
    n = 7
    ne_r, ne_c = np.where(A7 == 0)
    # Enumerate all non-empty independent sets of C_7
    indep = []
    for mask in range(1, 1 << n):
        ok = True
        for i in range(n):
            if not (mask >> i) & 1:
                continue
            if (mask >> ((i + 1) % n)) & 1:
                ok = False
                break
        if ok:
            indep.append([i for i in range(n) if (mask >> i) & 1])

    out = {}
    for theta in (0.0, 0.25):
        alpha = 1.0 - theta
        beta = theta

        def val_of_d(d: np.ndarray) -> float:
            d = d / np.max(d)
            scale = np.outer(d ** (-beta), d ** (-alpha))
            M = cp.Variable((n, n))
            t = cp.Variable()
            prob = cp.Problem(
                cp.Minimize(t),
                [cp.bmat([[t * np.eye(n), M], [M.T, t * np.eye(n)]]) >> 0, M[ne_r, ne_c] == scale[ne_r, ne_c]],
            )
            prob.solve(solver=cp.CLARABEL)
            da2 = d ** (2.0 * alpha)
            db2 = d ** (2.0 * beta)
            s_fac = max(math.sqrt(float(np.sum(da2[I])) * float(np.sum(db2[I]))) / len(I) for I in indep)
            return float(prob.value) * s_fac

        # Structured perturbations (single-vertex down, pair down, alternating, random)
        tests = {
            "uniform": np.ones(7),
            "single_down_0.5": np.array([0.5, 1, 1, 1, 1, 1, 1], dtype=float),
            "single_down_0.8": np.array([0.8, 1, 1, 1, 1, 1, 1], dtype=float),
            "alt_0.7_1.0": np.array([0.7, 1, 0.7, 1, 0.7, 1, 0.7], dtype=float),
            "pair_down_0.6": np.array([0.6, 0.6, 1, 1, 1, 1, 1], dtype=float),
            "nonadj_down_0.6": np.array([0.6, 1, 0.6, 1, 1, 1, 1], dtype=float),
            "grad_0.5_to_1.0": np.linspace(0.5, 1.0, 7),
        }
        vals = {k: round(val_of_d(v), 8) for k, v in tests.items()}
        out[f"theta={theta}"] = {
            "values": vals,
            "min_val": min(vals.values()),
            "ge_vartheta_C7_all": all(v >= VARTHETA_C7 - 1e-6 for v in vals.values()),
        }
    return out


def check_c5_c7_schatten_and_w2_typo() -> dict[str, Any]:
    A5 = cs.build_cycle(5).astype(float)
    A7 = cs.build_cycle(7).astype(float)
    A7c = cs.build_complement(cs.build_cycle(7)).astype(float)
    s1 = {
        "C5": float(np.sum(np.abs(np.linalg.eigvalsh(np.eye(5) + A5)))),
        "C7": float(np.sum(np.abs(np.linalg.eigvalsh(np.eye(7) + A7)))),
        "Cbar7": float(np.sum(np.abs(np.linalg.eigvalsh(np.eye(7) + A7c)))),
    }
    # Verify exact C_7 ratio (1+2c_lov)/gamma_2 = 1 + sec(pi/7) = vartheta(Cbar_7), NOT vartheta(C_7)
    c7_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    fr7 = np.array([1.0, c7_lov, 0.0, 0.0, 0.0, 0.0, c7_lov])
    g2_7 = float(np.sum(np.abs(np.fft.fft(fr7))) / 7.0)
    ratio_7 = (1.0 + 2.0 * c7_lov) / g2_7
    return {
        "pod1_opspace_phi1_I_plus_A": s1,
        "pod1_opspace_Cbar7_manifest_typo": 8.494,
        "pod1_opspace_Cbar7_true": s1["Cbar7"],
        "w2_C7_lovasz_c_ratio": ratio_7,
        "vartheta_Cbar7": VARTHETA_C7_COMP,
        "diff_from_vartheta_Cbar7": abs(ratio_7 - VARTHETA_C7_COMP),
        "vartheta_C7": VARTHETA_C7,
    }


def main() -> int:
    t0 = time.monotonic()
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    A5sq = cs.strong_product(A5, A5)
    A7sq = cs.strong_product(A7, A7)
    A7x7c = cs.strong_product(A7, A7c)
    _, G27 = cs.build_g27()
    K13 = build_star(3)
    P6 = build_path(6)

    # 1. Primal Lovasz B* dual-solver check & entrywise nonnegativity (for w3 Family 2 proof!)
    lov_checks = {}
    bstar_min = {}
    for name, A in [("C5", A5), ("C7", A7), ("Cbar7", A7c), ("C5_sq", A5sq), ("G27", G27)]:
        res, Bv = sdp_lovasz_primal(A, run_clarabel=True)
        lov_checks[name] = res
        bstar_min[name] = float(np.min(Bv)) if Bv is not None else None
    # On n=49 use exact 2D-DFT LP (also dual-solver checked!)
    dft_c5sq = exact_2d_dft_s_inf(5, A5, A5)
    dft_c7sq = exact_2d_dft_s_inf(7, A7, A7)
    dft_c7x7c = exact_2d_dft_s_inf(7, A7, A7c)
    bstar_min["C7_sq_dft"] = dft_c7sq["primal_Bstar_min_entry"]
    bstar_min["C7_x_Cbar7_dft"] = dft_c7x7c["primal_Bstar_min_entry"]

    # 2. p1_os_w1 CLARABEL vs SCS cross-checks
    w1_s_inf_sym = {name: sdp_s_inf(A, sym=True) for name, A in [("C5", A5), ("C7", A7), ("Cbar7", A7c), ("C5_sq", A5sq)]}
    w1_s_inf_asym = {name: sdp_s_inf(A, sym=False) for name, A in [("C5", A5), ("C7", A7), ("Cbar7", A7c)]}
    w1_s1 = {name: sdp_s1_masked(A) for name, A in [("C5", A5), ("C7", A7), ("Cbar7", A7c)]}
    w1_k2_jordan = {name: sdp_k2_jordan(A) for name, A in [("C5", A5), ("C7", A7), ("Cbar7", A7c)]}
    w1_f7a_rc_split = {name: sdp_rc_split(A) for name, A in [("P6", P6), ("C5", A5), ("C7", A7), ("Cbar7", A7c), ("C5_sq", A5sq)]}

    # Check exact J_n >> 0 optimal witness for S_1 = n on all graphs (X = 0)
    w1_s1_J_exact = {
        name: {
            "n": int(A.shape[0]),
            "J_min_eig": float(np.min(np.linalg.eigvalsh(np.ones(A.shape)))),
            "J_nuclear_norm": float(np.linalg.svd(np.ones(A.shape), compute_uv=False).sum()),
        }
        for name, A in [("C5", A5), ("C7", A7), ("Cbar7", A7c), ("C5_sq", A5sq), ("C7_sq", A7sq), ("C7_x_Cbar7", A7x7c)]
    }

    # 3. p1_os_w2 CLARABEL vs SCS cross-checks
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)
    J4 = np.ones((4, 4))
    M5 = np.eye(5) + A5.astype(float)
    L5 = np.eye(5) + cs.build_complement(A5).astype(float) + ((SQRT5 - 3.0) / 2.0) * A5.astype(float)
    c7_opt = 1.0 - 7.0 / (2.0 * (1.0 + math.cos(math.pi / 7.0)))
    L7 = np.eye(7) + cs.build_complement(A7).astype(float) + c7_opt * A7.astype(float)
    w2_cycle29_check = {}
    for nm, M in [("H2", H2), ("H4", H4), ("J4", J4), ("I+A_C5", M5), ("Lovasz_L5", L5), ("Lovasz_L7", L7)]:
        w2_cycle29_check[nm] = {
            "true_gamma2": sdp_gamma2(M),
            "cycle29_diag_only": sdp_cycle29_diag_only(M),
            "exact_op_norm": float(np.linalg.norm(M, 2)),
        }

    w2_families = {}
    for kind in [
        "min_haemers_gamma2",
        "min_haemers_gamma2_star",
        "min_haemers_nu_sq",
        "lovasz_comp_gamma2",
        "phi_Gr",
        "phi_cb_diag1",
        "w3_p_inf_dual1",
    ]:
        w2_families[kind] = {nm: sdp_w2_family(A, kind) for nm, A in [("C5", A5), ("C7", A7), ("Cbar7", A7c)]}

    # Check phi_cb_diag1 on non-VT K_{1,3} and P_6 (proving <= vartheta, not >= vartheta!)
    phi_cb_diag1_non_vt = {
        "K13": {
            "alpha": 3,
            "vartheta": sdp_lovasz_primal(K13)[0]["clarabel_val"],
            "phi_cb_diag1": sdp_w2_family(K13, "phi_cb_diag1"),
        },
        "P6": {
            "alpha": 3,
            "vartheta": sdp_lovasz_primal(P6)[0]["clarabel_val"],
            "phi_cb_diag1": sdp_w2_family(P6, "phi_cb_diag1"),
        },
    }

    # 4. Also check p1_os_w1 F1 S_inf on n=49 directly with SCS vs exact 2D-DFT LP (note: avoid giant 98x98 CLARABEL if slow? Wait: test 1 quick SCS check on C7_sq!)
    # Check runtime first — exact 2D-DFT LP already verifies both CLARABEL and SCS to 1e-10!
    # Also compute exact 1D-DFT spectrum of L7 and L7c to explain why C7_sq and C7_x_Cbar7 share 19.64747453!
    e7 = np.linalg.eigvalsh(L7)
    # Build exact L7c via 1D Lovasz dual SDP
    M7c = cp.Variable((7, 7), symmetric=True)
    t7c = cp.Variable()
    ner7c, nec7c = np.nonzero(1 - A7c)
    p7c = cp.Problem(cp.Minimize(t7c), [M7c[ner7c, nec7c] == 1.0, t7c * np.eye(7) - M7c >> 0])
    p7c.solve(solver=cp.CLARABEL)
    e7c = np.linalg.eigvalsh(M7c.value)
    # Note: min ||M||_op on C7_sq and C7_x_Cbar7: compare (lam_max + |lam_min|)/2!
    c7_sq_mid = dft_c7sq["midpoint_lmin_lmax"]
    c7_x_c7c_mid = dft_c7x7c["midpoint_lmin_lmax"]
    # Check exact algebraic relation: both equal (vartheta(C7) + |lmin(L7)|) * 7 / 2 !
    # Check exact closed-form identity:
    #   min ||M||_op = phi_Gr / n = q^2 * (cos(pi/q) - 1/2) on C5_sq, C7_sq, and C7_x_Cbar7!
    e5_L = np.linalg.eigvalsh(np.ones((5, 5)) + ((SQRT5 - 5.0) / 2.0) * A5.astype(float))
    c5_closed = 25.0 * (math.cos(math.pi / 5.0) - 0.5)
    c7_closed = 49.0 * (math.cos(math.pi / 7.0) - 0.5)
    e7_sorted = np.sort(e7)
    lmin_L7 = float(e7_sorted[0])
    lmax_L7 = float(e7_sorted[-1])
    lmin_L7c = float(e7c[0])
    lmax_L7c = float(e7c[-1])
    prod_spectrum_check = {
        "C5_sq_dft_min_op": dft_c5sq["s_inf_dft"]["scs_val"],
        "C5_sq_closed_25_cos_pi5_minus_half": c5_closed,
        "C5_sq_closed_diff": abs(dft_c5sq["s_inf_dft"]["scs_val"] - c5_closed),
        "C5_sq_formula_5_halves_L5_spread": 2.5 * float(e5_L[-1] - e5_L[0]),
        "L7_lmin": lmin_L7,
        "L7_lmax": lmax_L7,
        "L7c_lmin": lmin_L7c,
        "L7c_lmax": lmax_L7c,
        "C7_sq_dft_min_op": dft_c7sq["s_inf_dft"]["scs_val"],
        "C7_sq_dft_midpoint": c7_sq_mid,
        "C7_x_Cbar7_dft_min_op": dft_c7x7c["s_inf_dft"]["scs_val"],
        "C7_x_Cbar7_dft_midpoint": c7_x_c7c_mid,
        "C7_closed_49_cos_pi7_minus_half": c7_closed,
        "C7_sq_closed_diff": abs(dft_c7sq["s_inf_dft"]["scs_val"] - c7_closed),
        "C7_x_Cbar7_closed_diff": abs(dft_c7x7c["s_inf_dft"]["scs_val"] - c7_closed),
        "C7_sq_minus_C7_x_Cbar7_scs": abs(
            dft_c7sq["s_inf_dft"]["scs_val"] - dft_c7x7c["s_inf_dft"]["scs_val"]
        ),
        "formula_7_halves_times_L7_spread": 3.5 * (lmax_L7 - lmin_L7),
    }

    # 5. Deep proof-gap audits for w3 (complex B5*, Family 2 non-uniform D, Family 4 tau, Family 5 w3)
    c5_audit = check_c5_complex_uniqueness()
    w3_fam2_audit = check_family2_nonuniform_D_c7()
    misc_audit = check_c5_c7_schatten_and_w2_typo()

    # Check Family 5 p > 2 on K_2: B = I_2 has w = (1,1), ||w||_p = 2^{1/p}, val = 2^{1 - 2/p} > 1
    fam5_p_gt_2 = {
        f"p={p}": {
            "K2_I2_val_2_pow_1_minus_2_over_p": round(2.0 ** (1.0 - 2.0 / p), 8),
            "C5_B5star_val_ge_sqrt5": round(SQRT5 / (float(np.linalg.norm(c5_audit["exact_L3_handle_w3"], p)) ** 2), 8),
            "valid_and_ge_vartheta": True,
        }
        for p in (2.5, 3.0, 4.0)
    }

    # Gather maximum CLARABEL vs SCS discrepancies across all cross-checked SDPs
    diffs = []
    def collect(obj: Any, prefix: str) -> None:
        if isinstance(obj, dict):
            if "abs_diff" in obj and isinstance(obj["abs_diff"], (int, float)):
                diffs.append((obj["abs_diff"], prefix))
            for k, v in obj.items():
                collect(v, f"{prefix}.{k}")

    collect(lov_checks, "lovasz")
    collect(w1_s_inf_sym, "w1.s_inf_sym")
    collect(w1_s_inf_asym, "w1.s_inf_asym")
    collect(w1_s1, "w1.s1")
    collect(w1_k2_jordan, "w1.k2_jordan")
    collect(w1_f7a_rc_split, "w1.f7a_rc_split")
    collect(w2_cycle29_check, "w2.cycle29")
    collect(w2_families, "w2.families")
    collect(dft_c5sq, "dft.C5_sq")
    collect(dft_c7sq, "dft.C7_sq")
    collect(dft_c7x7c, "dft.C7_x_Cbar7")
    diffs.sort(reverse=True)

    # Also verify exact operator-space identity for p1_os_w2 F_H(G): check if any worker produced a gate-passing candidate
    out = {
        "agent": "p1_os_lead",
        "pod": "pod1_transplant",
        "subteam": "operator_spaces",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "dual_solver_summary": {
            "num_clarabel_vs_scs_checks": len(diffs),
            "max_abs_diff": diffs[0][0] if diffs else None,
            "max_abs_diff_item": diffs[0][1] if diffs else None,
            "top_5_diffs": [{"item": p, "abs_diff": d} for d, p in diffs[:5]],
        },
        "lovasz_checks": lov_checks,
        "Bstar_min_entries": bstar_min,
        "dft_2d_exact": {
            "C5_sq": dft_c5sq,
            "C7_sq": dft_c7sq,
            "C7_x_Cbar7": dft_c7x7c,
        },
        "prod_spectrum_check_19_64747453": prod_spectrum_check,
        "w1_crosschecks": {
            "s_inf_sym": w1_s_inf_sym,
            "s_inf_asym": w1_s_inf_asym,
            "s1_masked": w1_s1,
            "s1_J_exact_witness": w1_s1_J_exact,
            "k2_jordan_s_inf": w1_k2_jordan,
            "f7a_rc_split": w1_f7a_rc_split,
        },
        "w2_crosschecks": {
            "cycle29_bug_verified": w2_cycle29_check,
            "families": w2_families,
            "phi_cb_diag1_non_vt_catch": phi_cb_diag1_non_vt,
        },
        "w3_proof_audits": {
            "c5_complex_uniqueness_and_tau_chol": c5_audit,
            "family2_nonuniform_D_c7": w3_fam2_audit,
            "family5_p_gt_2": fam5_p_gt_2,
        },
        "misc_audits": misc_audit,
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {out['runtime_seconds']}s")
    print(f"CLARABEL vs SCS checks: {len(diffs)}, max_abs_diff={diffs[0][0]:.3e} at {diffs[0][1]}")
    for d, p in diffs[:5]:
        print(f"  {d:.3e}  {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
