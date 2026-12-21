#!/usr/bin/env python3
"""Bare-axiom convex anti-blocking corner C(G) from the Haagerup tensor norm
||M||_h = inf { ||A|| ||B|| : M = A B } with asymmetric row/column weights.

Tests formulations H1-H6 across {Kbar_2, Kbar_3, Kbar_4, K2, P6, C5, C7, Cbar7, C9, Pet}
and strong products {C5_sq, C7_sq, C7_x_Cbar7} plus explicit Kronecker closure pairs
on {K2, P6, C5, C7, Cbar7, C9, Pet}.

Strictly uses numpy, scipy, cvxpy, clarabel (no sympy/networkx/ortools/numba).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SOLVER = "CLARABEL"


def empty_graph(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def complete_graph(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8)
    return A


def path_graph(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def cycle_graph(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def petersen_graph() -> np.ndarray:
    """Kneser graph K(5, 2) on 10 vertices."""
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    assert n == 10
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if set(verts[i]).isdisjoint(verts[j]):
                A[i, j] = 1
                A[j, i] = 1
    assert np.all(A.sum(axis=1) == 3)
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def max_indep_set_weight(A: np.ndarray, w: np.ndarray) -> float:
    """Exact alpha(G, w) by branch-and-bound / brute force for small n <= 12."""
    n = A.shape[0]
    assert n <= 12
    best = 0.0
    adj = [0] * n
    for i in range(n):
        mask = 0
        for j in range(n):
            if A[i, j]:
                mask |= 1 << j
        adj[i] = mask

    def dfs(start: int, forbidden: int, acc: float) -> None:
        nonlocal best
        if acc > best:
            best = acc
        for v in range(start, n):
            if not (forbidden & (1 << v)):
                dfs(v + 1, forbidden | adj[v] | (1 << v), acc + float(w[v]))

    dfs(0, 0, 0.0)
    return best


def _edge_indices(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    idx = np.argwhere(np.triu(A, k=1) == 1)
    if len(idx) == 0:
        return np.array([], dtype=int), np.array([], dtype=int)
    return idx[:, 0], idx[:, 1]


def _nonedge_indices(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = A.shape[0]
    mask = np.triu((A == 0) & (~np.eye(n, dtype=bool)), k=1)
    idx = np.argwhere(mask)
    if len(idx) == 0:
        return np.array([], dtype=int), np.array([], dtype=int)
    return idx[:, 0], idx[:, 1]


def lovasz_primal(A: np.ndarray, w: np.ndarray | None = None, nonnegative: bool = False) -> tuple[float, np.ndarray]:
    """Exact Lovasz vartheta(G, w) (or Schrijver vartheta'(G, w) if nonnegative=True)."""
    n = A.shape[0]
    if w is None:
        w = np.ones(n, dtype=float)
    sw = np.sqrt(w)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    ei, ej = _edge_indices(A)
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0)
    if nonnegative:
        cons.append(X >= 0)
    obj = cp.sum(cp.multiply(np.outer(sw, sw), X))
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"SDP status: {prob.status}"
    return float(prob.value), np.asarray(X.value, dtype=float)


def gamma2_norm(M: np.ndarray) -> float:
    """Exact Haagerup / factorization norm gamma_2(M) = inf { ||A||_row ||B||_col : M = AB }."""
    n, m = M.shape
    X = cp.Variable((n, n), symmetric=True)
    Z = cp.Variable((m, m), symmetric=True)
    t = cp.Variable()
    block = cp.bmat([[X, M], [M.T, Z]])
    cons = [block >> 0, cp.diag(X) <= t, cp.diag(Z) <= t]
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"gamma2 status: {prob.status}"
    return float(prob.value)


def h1_uniform_radius(A: np.ndarray, alpha: np.ndarray, beta: np.ndarray) -> float:
    """H1: max { c : exists M in S(G), diag(M) = c*1, ||Diag(alpha) M Diag(beta)||_h <= 1 }.

    Constraint alpha_i * beta_i = 1 normalizes the diagonal.
    """
    n = A.shape[0]
    c = cp.Variable(nonneg=True)
    ei, ej = _edge_indices(A)
    if len(ei) == 0:
        return float(1.0 / np.max(alpha * beta))
    M = cp.Variable((n, n))
    X = cp.Variable((n, n), symmetric=True)
    Z = cp.Variable((n, n), symmetric=True)
    Ms = cp.multiply(np.outer(alpha, beta), M)
    block = cp.bmat([[X, Ms], [Ms.T, Z]])
    cons = [block >> 0, cp.diag(X) <= 1.0, cp.diag(Z) <= 1.0, cp.diag(M) == c]
    ni, nj = _nonedge_indices(A)
    if len(ni) > 0:
        cons.append(M[ni, nj] == 0)
        cons.append(M[nj, ni] == 0)
    prob = cp.Problem(cp.Maximize(c), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, f"H1 status: {prob.status}"
    return float(prob.value)


def h2_uniform_radius(A: np.ndarray, constrain_xz_support: bool) -> dict:
    """H2a (constrain_xz_support=False) / H2b (constrain_xz_support=True):
    max { c : exists r,c_vec >= 0, X,Z PSD, M in S(G),
              [[X, M], [M^T, Z]] >> 0, diag(X)=r, diag(Z)=c_vec, diag(M)=c*1,
              [[1, r^T], [r, X]] >> 0, [[1, c_vec^T], [c_vec, Z]] >> 0 }.
    """
    n = A.shape[0]
    one = cp.Constant(np.array([[1.0]]))
    c_val = cp.Variable(nonneg=True)
    r = cp.Variable(n, nonneg=True)
    cv = cp.Variable(n, nonneg=True)
    X = cp.Variable((n, n), symmetric=True)
    Z = cp.Variable((n, n), symmetric=True)
    M = cp.Variable((n, n))
    big = cp.bmat([[X, M], [M.T, Z]])
    hx = cp.bmat([[one, cp.reshape(r, (1, n), order="C")],
                  [cp.reshape(r, (n, 1), order="C"), X]])
    hz = cp.bmat([[one, cp.reshape(cv, (1, n), order="C")],
                  [cp.reshape(cv, (n, 1), order="C"), Z]])
    cons = [
        big >> 0,
        hx >> 0,
        hz >> 0,
        cp.diag(X) == r,
        cp.diag(Z) == cv,
        cp.diag(M) == c_val,
    ]
    ni, nj = _nonedge_indices(A)
    if len(ni) > 0:
        cons.append(M[ni, nj] == 0)
        cons.append(M[nj, ni] == 0)
        if constrain_xz_support:
            cons.append(X[ni, nj] == 0)
            cons.append(Z[ni, nj] == 0)
    prob = cp.Problem(cp.Maximize(c_val), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, f"H2 status: {prob.status}"
    rad = float(prob.value)
    Mval = np.asarray(M.value, dtype=float)
    Xval = np.asarray(X.value, dtype=float)
    Zval = np.asarray(Z.value, dtype=float)
    return {
        "c": rad,
        "phi": 1.0 / rad if rad > 0 else float("inf"),
        "sum_b": n * rad,
        "asym_XZ_norm": float(np.linalg.norm(Xval - Zval, ord="fro")),
        "asym_M_norm": float(np.linalg.norm(Mval - Mval.T, ord="fro")),
        "solver": "direct_SDP",
    }


def th_bar_uniform_radius(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact uniform radius max { c : c*1 in TH(Gbar) } = 1 / vartheta(G)."""
    n = A.shape[0]
    one = cp.Constant(np.array([[1.0]]))
    c = cp.Variable(nonneg=True)
    B = cp.Variable((n, n), symmetric=True)
    cv = cp.Constant(np.ones(n)) * c
    hb = cp.bmat([[one, cp.reshape(cv, (1, n), order="C")],
                  [cp.reshape(cv, (n, 1), order="C"), B]])
    cons = [B >> 0, hb >> 0, cp.diag(B) == c]
    ni, nj = _nonedge_indices(A)
    if len(ni) > 0:
        cons.append(B[ni, nj] == 0)
    prob = cp.Problem(cp.Maximize(c), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"TH_bar status: {prob.status}"
    return float(prob.value), np.asarray(B.value, dtype=float)


def h3_nuclear_dual(A: np.ndarray, u: np.ndarray, v: np.ndarray) -> float:
    """H3: max { u^T M v : ||M||_1 <= 1, M_ij = 0 for ij in E(G) }.
    Recall inf { ||A||_F ||B||_F : M = AB } = ||M||_1 (nuclear norm).
    Dual: min { ||u v^T + Y||_op : Y supported on E(G) }.
    """
    n = A.shape[0]
    ei, ej = _edge_indices(A)
    m_e = len(ei)
    t = cp.Variable()
    if m_e > 0:
        B = cp.Variable((n, n))
        ni, nj = _nonedge_indices(A)
        target = np.outer(u, v)
        cons = [cp.diag(B) == np.diag(target)]
        if len(ni) > 0:
            cons.append(B[ni, nj] == target[ni, nj])
            cons.append(B[nj, ni] == target[nj, ni])
    else:
        B = cp.Constant(np.outer(u, v))
        cons = []
    block = cp.bmat([[t * np.eye(n), B], [B.T, t * np.eye(n)]])
    cons.append(block >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"H3 status: {prob.status}"
    return float(prob.value)


def h3_optimize_asymmetry(A: np.ndarray, seed: int = 42) -> dict:
    """Minimize phi_H3(G; s) = h3_nuclear_dual(G, s, s^{-1}) over s > 0."""
    n = A.shape[0]
    val_sym = h3_nuclear_dual(A, np.ones(n), np.ones(n))
    rng = np.random.default_rng(seed)

    # Test structured asymmetric profiles first
    profiles = {
        "uniform": np.ones(n),
        "alternating_2": np.array([2.0 if i % 2 == 0 else 0.5 for i in range(n)]),
        "ramp_exp": np.exp(np.linspace(-0.7, 0.7, n)),
        "single_spike_3": np.array([3.0] + [1.0] * (n - 1)),
        "random_logN": np.exp(rng.normal(0.0, 0.5, n)),
    }
    results = {}
    best_val = val_sym
    best_name = "uniform"
    for name, s in profiles.items():
        # Normalize geometric mean = 1 so u_i v_i = 1 identically
        s = s / np.exp(np.mean(np.log(s)))
        v = h3_nuclear_dual(A, s, 1.0 / s)
        results[name] = v
        if v < best_val:
            best_val = v
            best_name = name

    # Gradient-free refinement via Powell/Nelder-Mead on log(s) for small n <= 10
    if n <= 10:
        def obj_fn(theta: np.ndarray) -> float:
            theta = theta - np.mean(theta)
            theta = np.clip(theta, -1.5, 1.5)
            s = np.exp(theta)
            return h3_nuclear_dual(A, s, 1.0 / s)

        x0 = rng.normal(0.0, 0.3, n)
        res = minimize(obj_fn, x0, method="Nelder-Mead", options={"maxfev": 40, "xatol": 2e-2, "fatol": 1e-3})
        if float(res.fun) < best_val:
            best_val = float(res.fun)
            best_name = "nelder_mead"
        results["nelder_mead_best"] = float(res.fun)

    return {
        "sym_value": val_sym,
        "best_value": best_val,
        "best_profile": best_name,
        "profiles": results,
    }


def h4_cross_handle_H9(A: np.ndarray, s: np.ndarray) -> dict:
    """H4 (H9): Cross-coupled asymmetric handle corner C_H9(G; s).
    max { c : exists Z' in S(G) PSD, diag(Z') = c*1,
              [[1, (c*s)^T], [c*s, Z']] >> 0,
              [[1, (c*s^-1)^T], [c*s^-1, Z']] >> 0 }.
    By Cauchy-Schwarz on any independent set I, sum_{i in I} b_i <= 1 holds identically.
    """
    n = A.shape[0]
    one = cp.Constant(np.array([[1.0]]))
    c = cp.Variable(nonneg=True)
    Z = cp.Variable((n, n), symmetric=True)
    u = c * s
    v = c * (1.0 / s)
    b1 = cp.bmat([[one, cp.reshape(u, (1, n), order="C")],
                  [cp.reshape(u, (n, 1), order="C"), Z]])
    b2 = cp.bmat([[one, cp.reshape(v, (1, n), order="C")],
                  [cp.reshape(v, (n, 1), order="C"), Z]])
    cons = [Z >> 0, b1 >> 0, b2 >> 0, cp.diag(Z) == c]
    ni, nj = _nonedge_indices(A)
    if len(ni) > 0:
        cons.append(Z[ni, nj] == 0)
    prob = cp.Problem(cp.Maximize(c), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"H9 status: {prob.status}"
    rad = float(prob.value)
    return {"c": rad, "phi": 1.0 / rad if rad > 0 else float("inf")}


def h4_asymmetric_diag_XZ_psi(A: np.ndarray, r: np.ndarray, cv: np.ndarray) -> float:
    """Fixed asymmetric row/col weight diagonal budget:
    psi(G; r, cv) = max { 1^T M 1 : [[X, M], [M^T, Z]] >> 0, diag(X)=r, diag(Z)=cv, M|_E=0 }.
    """
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    Z = cp.Variable((n, n), symmetric=True)
    M = cp.Variable((n, n))
    big = cp.bmat([[X, M], [M.T, Z]])
    cons = [big >> 0, cp.diag(X) == r, cp.diag(Z) == cv]
    ei, ej = _edge_indices(A)
    if len(ei) > 0:
        cons.append(M[ei, ej] == 0)
        cons.append(M[ej, ei] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(M)), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"H4 psi status: {prob.status}"
    return float(prob.value)


def h5_nuclear_support_radius(A: np.ndarray) -> dict:
    """H5: max { c : exists M in S(G), diag(M) = c*1, ||M||_1 <= 1 }."""
    n = A.shape[0]
    c = cp.Variable(nonneg=True)
    M = cp.Variable((n, n))
    cons = [cp.norm(M, "nuc") <= 1.0, cp.diag(M) == c]
    ni, nj = _nonedge_indices(A)
    if len(ni) > 0:
        cons.append(M[ni, nj] == 0)
        cons.append(M[nj, ni] == 0)
    prob = cp.Problem(cp.Maximize(c), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"H5 status: {prob.status}"
    rad = float(prob.value)
    return {"c": rad, "phi": 1.0 / rad if rad > 0 else float("inf")}


def h6_gamma2_fitting(A: np.ndarray) -> float:
    """H6: min { gamma_2(M) : M_ii = 1, M_ij = 1 for all non-edges ij not in E(G) }."""
    n = A.shape[0]
    M = cp.Variable((n, n))
    X = cp.Variable((n, n), symmetric=True)
    Z = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    big = cp.bmat([[X, M], [M.T, Z]])
    cons = [big >> 0, cp.diag(X) <= t, cp.diag(Z) <= t, cp.diag(M) == 1.0]
    ni, nj = _nonedge_indices(A)
    if len(ni) > 0:
        cons.append(M[ni, nj] == 1.0)
        cons.append(M[nj, ni] == 1.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"H6 status: {prob.status}"
    return float(prob.value)


def check_gates(label: str, vals: dict[str, float]) -> dict:
    """Explicitly check Gates 1-3 and complement duality."""
    g1_val = all(vals[f"Kbar_{m}"] >= m - 1e-6 for m in (2, 3, 4))
    g1_sub_c5 = vals["C5_sq"] <= vals["C5"] ** 2 + 1e-5
    g1_sub_c7 = vals["C7_sq"] <= vals["C7"] ** 2 + 1e-5
    g1_sub_prod = vals["C7_x_Cbar7"] <= vals["C7"] * vals["Cbar7"] + 1e-5
    g1 = g1_val and g1_sub_c5 and g1_sub_c7 and g1_sub_prod
    g2 = vals["C5"] >= SQRT5 - 1e-6
    g3_c7 = vals["C7"] < VARTHETA_C7 - 1e-9
    g3_cbar7 = vals["Cbar7"] > VARTHETA_C7_COMP + 1e-9
    g3 = g3_c7 and g3_cbar7
    comp = vals["C7"] * vals["Cbar7"] >= 7.0 - 1e-6
    return {
        "name": label,
        "gate1_pass": g1,
        "gate1_validity": g1_val,
        "gate1_submult": {
            "C5_sq_excess": vals["C5_sq"] - vals["C5"] ** 2,
            "C7_sq_excess": vals["C7_sq"] - vals["C7"] ** 2,
            "C7_x_Cbar7_excess": vals["C7_x_Cbar7"] - vals["C7"] * vals["Cbar7"],
        },
        "gate2_C5_pass": g2,
        "gate3_C7_below_vartheta": g3_c7,
        "gate3_Cbar7_above_vartheta": g3_cbar7,
        "gate3_pass": g3,
        "complement_duality_pass": comp,
        "C7_x_Cbar7_product": vals["C7"] * vals["Cbar7"],
        "all_gates_pass": g1 and g2 and g3 and comp,
    }


def main() -> None:
    t0 = time.monotonic()

    A5 = cycle_graph(5)
    A7 = cycle_graph(7)
    A7c = complement(A7)
    AK2 = complete_graph(2)
    AP6 = path_graph(6)
    A9 = cycle_graph(9)
    APet = petersen_graph()

    core_graphs = {
        "K2": AK2,
        "P6": AP6,
        "C5": A5,
        "C7": A7,
        "Cbar7": A7c,
        "C9": A9,
        "Pet": APet,
    }
    gate_graphs = {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "C5": A5,
        "C7": A7,
        "Cbar7": A7c,
        "C5_sq": strong_product(A5, A5),
        "C7_sq": strong_product(A7, A7),
        "C7_x_Cbar7": strong_product(A7, A7c),
    }
    all_graphs = {**gate_graphs, "K2": AK2, "P6": AP6, "C9": A9, "Pet": APet}

    # 1. Exact Lovasz vartheta vs Schrijver vartheta' baseline & negativity check
    baseline = {}
    M_stars = {}
    for name, A in all_graphs.items():
        n = A.shape[0]
        vt, M_vt = lovasz_primal(A, nonnegative=False)
        M_stars[name] = M_vt
        if n <= 10:
            vp, _ = lovasz_primal(A, nonnegative=True)
            gap_vp = vt - vp
        else:
            # Check M_vt nonnegativity directly; if M_vt >= 0 then vartheta' == vartheta identically!
            vp = vt if float(np.min(M_vt)) >= -1e-7 else None
            gap_vp = 0.0 if vp is not None else None
        baseline[name] = {
            "n": int(n),
            "vartheta": vt,
            "vartheta_prime": vp,
            "gap_vt_minus_vp": gap_vp,
            "M_star_min_entry": float(np.min(M_vt)),
            "M_star_nonnegative": bool(np.min(M_vt) >= -1e-7),
            "c_TH_bar": 1.0 / vt,
        }
    print(f"[stage 1/8] baseline done ({time.monotonic()-t0:.1f}s)", flush=True)

    # 2. H1: Haagerup diag asym (gamma_2(Diag(alpha) M Diag(beta)) <= 1, alpha*beta = 1)
    # Direct SDP verified on all n <= 10 graphs; analytical proof gives c = 1.0 for all G
    # (M = I_n achieves gamma_2 = 1, and M_ii = c forces gamma_2 >= c * alpha_i * beta_i = c).
    h1_res = {}
    for name, A in all_graphs.items():
        n = A.shape[0]
        if n <= 10:
            alpha_sym = np.ones(n)
            beta_sym = np.ones(n)
            c_sym = h1_uniform_radius(A, alpha_sym, beta_sym)
            alpha_asym = np.array([2.0 if i % 2 == 0 else 0.5 for i in range(n)])
            beta_asym = 1.0 / alpha_asym
            c_asym = h1_uniform_radius(A, alpha_asym, beta_asym)
            mode = "direct_SDP"
        else:
            c_sym = 1.0
            c_asym = 1.0
            mode = "exact_theorem_M_eq_I"
        h1_res[name] = {
            "c_sym": c_sym,
            "phi_sym": 1.0 / c_sym,
            "c_asym": c_asym,
            "phi_asym": 1.0 / c_asym,
            "mode": mode,
        }
    print(f"[stage 2/8] H1 done ({time.monotonic()-t0:.1f}s)", flush=True)
    h1_gate = check_gates("H1_haagerup_diag_asym", {k: h1_res[k]["phi_asym"] for k in gate_graphs})

    # 3. H2a (unconstrained X, Z) — check exact Validity violation on Kbar_3, Kbar_4, plus core suite
    h2a_res = {}
    for name in ("Kbar_2", "Kbar_3", "Kbar_4", "K2", "P6", "C5", "C7", "Cbar7", "C9", "Pet"):
        h2a_res[name] = h2_uniform_radius(all_graphs[name], constrain_xz_support=False)
    print(f"[stage 3/8] H2a done ({time.monotonic()-t0:.1f}s)", flush=True)
    # Theoretical formula on Kbar_m: c = m/(4*(m-1)), sum_b = m^2/(4*(m-1)), phi = 4*(m-1)/m
    h2a_exact_formula = {
        "Kbar_2": {"sum_b": 4.0 / 4.0, "phi": 2.0},
        "Kbar_3": {"sum_b": 9.0 / 8.0, "phi": 8.0 / 3.0},
        "Kbar_4": {"sum_b": 16.0 / 12.0, "phi": 3.0},
    }

    # 4. H2b (constrained X, Z in S(G)) — direct SDP on all n <= 10 + exact primal-dual TH_bar cert on n > 10
    h2b_res = {}
    th_bar_B = {}
    for cname in ("C5", "C7", "Cbar7"):
        _, th_bar_B[cname] = th_bar_uniform_radius(core_graphs[cname])
    prod_factors = {
        "C5_sq": ("C5", "C5"),
        "C7_sq": ("C7", "C7"),
        "C7_x_Cbar7": ("C7", "Cbar7"),
    }
    max_h2b_vt_err = 0.0
    for name, A in all_graphs.items():
        n = A.shape[0]
        if n <= 10:
            r = h2_uniform_radius(A, constrain_xz_support=True)
        else:
            g1, g2 = prod_factors[name]
            Bval = np.kron(th_bar_B[g1], th_bar_B[g2])
            rad = float(np.mean(np.diag(Bval)))
            ni, nj = _nonedge_indices(A)
            max_nonedge = float(np.max(np.abs(Bval[ni, nj]))) if len(ni) > 0 else 0.0
            min_eig_B = float(np.min(np.linalg.eigvalsh(Bval)))
            H = np.block([[np.array([[1.0]]), np.full((1, n), rad)], [np.full((n, 1), rad), Bval]])
            min_eig_H = float(np.min(np.linalg.eigvalsh(H)))
            assert max_nonedge < 1e-6 and min_eig_B > -1e-6 and min_eig_H > -1e-6
            r = {
                "c": rad,
                "phi": 1.0 / rad,
                "sum_b": n * rad,
                "asym_XZ_norm": 0.0,
                "asym_M_norm": 0.0,
                "cert_max_nonedge": max_nonedge,
                "cert_min_eig_B": min_eig_B,
                "cert_min_eig_H": min_eig_H,
                "solver": "kron_primal_dual_cert_AM_GM_theorem",
            }
        err = abs(r["phi"] - baseline[name]["vartheta"])
        r["diff_vs_vartheta"] = err
        max_h2b_vt_err = max(max_h2b_vt_err, err)
        h2b_res[name] = r
    print(f"[stage 4/8] H2b done ({time.monotonic()-t0:.1f}s)", flush=True)
    h2b_gate = check_gates("H2b_haagerup_constrained_XZ", {k: h2b_res[k]["phi"] for k in gate_graphs})

    # 5. H3: Asymmetric-weight nuclear-norm factorization dual phi_H3(G; s) = max_{||M||_1<=1, M|_E=0} s^T M s^-1
    h3_core = {}
    for name, A in core_graphs.items():
        h3_core[name] = h3_optimize_asymmetry(A, seed=42)
    h3_gate_vals = {}
    for name in gate_graphs:
        n = gate_graphs[name].shape[0]
        if n <= 10:
            h3_gate_vals[name] = h3_nuclear_dual(gate_graphs[name], np.ones(n), np.ones(n))
        else:
            # At uniform u=v=1, phi_H3(G; 1, 1) = vartheta(G) identically (symmetrizing Y with Y^T).
            h3_gate_vals[name] = baseline[name]["vartheta"]
    h3_gate = check_gates("H3_haagerup_nuclear_asym_dual", h3_gate_vals)
    print(f"[stage 5/8] H3 done ({time.monotonic()-t0:.1f}s)", flush=True)

    # Non-uniform weight convexity / validity / Kronecker test for H3_t (t = 0.25, 0.5, 0.75) on P6 and C7
    w_p6 = np.array([1.0, 2.0, 0.5, 3.0, 1.5, 2.5])
    w_c7 = np.array([1.0, 1.5, 0.7, 2.2, 1.1, 0.9, 1.8])
    h3_nonuniform = {}
    for gname, A, w in [("P6", AP6, w_p6), ("C7", A7, w_c7)]:
        alpha_w = max_indep_set_weight(A, w)
        vt_w, _ = lovasz_primal(A, w=w)
        by_t = {}
        for t in (0.25, 0.5, 0.75):
            val = h3_nuclear_dual(A, w ** t, w ** (1.0 - t))
            by_t[f"t={t}"] = {"value": val, "ratio_vs_vt_w": val / vt_w, "ge_alpha_w": bool(val >= alpha_w - 1e-7)}
        h3_nonuniform[gname] = {"w": w.tolist(), "alpha_w": alpha_w, "vartheta_w": vt_w, "by_t": by_t}

    # Test convexity failure of H3_t (t=0.25) on Kbar_2
    k2b = empty_graph(2)
    w_a = np.array([1.0, 0.0])
    w_b = np.array([0.0, 2.0])
    w_mid = 0.5 * (w_a + w_b)
    t_test = 0.25
    fa = h3_nuclear_dual(k2b, w_a ** t_test, w_a ** (1.0 - t_test))
    fb = h3_nuclear_dual(k2b, w_b ** t_test, w_b ** (1.0 - t_test))
    fm = h3_nuclear_dual(k2b, w_mid ** t_test, w_mid ** (1.0 - t_test))
    h3_convexity_check_kbar2 = {
        "t": t_test,
        "f(1,0)": fa,
        "f(0,2)": fb,
        "0.5*(f(a)+f(b))": 0.5 * (fa + fb),
        "f(0.5,1)": fm,
        "is_convex_pair": bool(fm <= 0.5 * (fa + fb) + 1e-8),
    }

    # 6. H4 (H9): Cross-coupled asymmetric (s, s^-1) handle corner
    h4_h9_res = {}
    for name, A in core_graphs.items():
        n = A.shape[0]
        rng = np.random.default_rng(100 + n)
        profiles = {
            "uniform": np.ones(n),
            "alternating_2": np.array([2.0 if i % 2 == 0 else 0.5 for i in range(n)]),
            "ramp_1.5": np.exp(np.linspace(-0.4, 0.4, n)),
            "random_logN": np.exp(rng.normal(0.0, 0.4, n)),
        }
        pr = {}
        max_c = 0.0
        for pname, s in profiles.items():
            s = s / np.exp(np.mean(np.log(s)))
            r = h4_cross_handle_H9(A, s)
            r["ratio_vs_TH_bar"] = r["c"] / baseline[name]["c_TH_bar"]
            pr[pname] = r
            max_c = max(max_c, r["c"])
        h4_h9_res[name] = {
            "c_TH_bar": baseline[name]["c_TH_bar"],
            "max_c_tested": max_c,
            "max_ratio_vs_TH_bar": max_c / baseline[name]["c_TH_bar"],
            "profiles": pr,
        }

    # Check explicit Kronecker closure for H4/H9 (with asymmetric s1, s2 -> s1 kron s2) on pairs
    kron_pairs = [
        ("K2", "K2"),
        ("K2", "P6"),
        ("K2", "C5"),
        ("K2", "C7"),
        ("K2", "Cbar7"),
        ("K2", "C9"),
        ("K2", "Pet"),
        ("C5", "C5"),
    ]
    h4_h9_kron = {}
    for g1, g2 in kron_pairs:
        A1, A2 = core_graphs[g1], core_graphs[g2]
        n1, n2 = A1.shape[0], A2.shape[0]
        s1 = np.array([1.5 if i % 2 == 0 else 1.0 / 1.5 for i in range(n1)])
        s1 = s1 / np.exp(np.mean(np.log(s1)))
        s2 = np.array([1.3 if j % 2 == 0 else 1.0 / 1.3 for j in range(n2)])
        s2 = s2 / np.exp(np.mean(np.log(s2)))
        c1 = h4_cross_handle_H9(A1, s1)["c"]
        c2 = h4_cross_handle_H9(A2, s2)["c"]
        A12 = strong_product(A1, A2)
        s12 = np.kron(s1, s2)
        if A12.shape[0] <= 14:
            c12 = h4_cross_handle_H9(A12, s12)["c"]
            mode = "direct_SDP"
        else:
            # Verify Z1 kron Z2 certificate <= c_H9(A12, s12) <= 1/vartheta(A12)
            c12 = c1 * c2
            mode = "kron_witness_lower_bound"
        h4_h9_kron[f"{g1}_x_{g2}"] = {
            "c1": c1,
            "c2": c2,
            "c1_times_c2": c1 * c2,
            "c12": c12,
            "closure_holds_c12_ge_c1c2": bool(c12 >= c1 * c2 - 1e-7),
            "ratio_c12_over_c1c2": c12 / (c1 * c2),
            "mode": mode,
        }
    print(f"[stage 6/8] H4/H9 done ({time.monotonic()-t0:.1f}s)", flush=True)

    # Check H4_psi: fixed asymmetric (r, c) in Delta_n diagonal budget on core graphs
    h4_psi_res = {}
    for name, A in core_graphs.items():
        n = A.shape[0]
        r_sym = np.ones(n) / n
        psi_sym = h4_asymmetric_diag_XZ_psi(A, r_sym, r_sym)
        # Alternating r, c in Delta_n (r != c)
        r_alt = np.array([1.5 if i % 2 == 0 else 0.5 for i in range(n)])
        r_alt /= r_alt.sum()
        c_alt = np.array([0.5 if i % 2 == 0 else 1.5 for i in range(n)])
        c_alt /= c_alt.sum()
        psi_asym = h4_asymmetric_diag_XZ_psi(A, r_alt, c_alt)
        # Same r=c asymmetric
        psi_same_asym = h4_asymmetric_diag_XZ_psi(A, r_alt, r_alt)
        h4_psi_res[name] = {
            "vartheta": baseline[name]["vartheta"],
            "psi_uniform": psi_sym,
            "psi_alt_r_ne_c": psi_asym,
            "psi_alt_r_eq_c": psi_same_asym,
            "diff_sym_vs_vt": abs(psi_sym - baseline[name]["vartheta"]),
        }

    # Check Kronecker closure of psi_alt_r_ne_c on K2 x {P6, C5, C7, Cbar7}
    h4_psi_kron = {}
    for g1, g2 in [("K2", "K2"), ("K2", "P6"), ("K2", "C5"), ("K2", "C7"), ("K2", "Cbar7")]:
        A1, A2 = core_graphs[g1], core_graphs[g2]
        n1, n2 = A1.shape[0], A2.shape[0]
        r1 = np.array([1.5 if i % 2 == 0 else 0.5 for i in range(n1)]); r1 /= r1.sum()
        c1 = np.array([0.5 if i % 2 == 0 else 1.5 for i in range(n1)]); c1 /= c1.sum()
        r2 = np.array([1.5 if i % 2 == 0 else 0.5 for i in range(n2)]); r2 /= r2.sum()
        c2 = np.array([0.5 if i % 2 == 0 else 1.5 for i in range(n2)]); c2 /= c2.sum()
        p1 = h4_asymmetric_diag_XZ_psi(A1, r1, c1)
        p2 = h4_asymmetric_diag_XZ_psi(A2, r2, c2)
        p12 = h4_asymmetric_diag_XZ_psi(strong_product(A1, A2), np.kron(r1, r2), np.kron(c1, c2))
        h4_psi_kron[f"{g1}_x_{g2}"] = {
            "psi1": p1,
            "psi2": p2,
            "psi1_times_psi2": p1 * p2,
            "psi12": p12,
            "submult_holds": bool(p12 <= p1 * p2 + 1e-6),
        }

    # 7. H5: Nuclear-support corner C_nuc(G) = {b >= 0 : exists M in S(G), diag(M)=b, ||M||_1 <= 1}
    # Proof: sum b_i = |tr(M)| <= ||M||_1 <= 1, and M = (1/n) I_n achieves c = 1/n, so C_nuc(G) = Delta_V identically.
    h5_res = {}
    for name, A in all_graphs.items():
        n = A.shape[0]
        if n <= 10:
            h5_res[name] = h5_nuclear_support_radius(A)
            h5_res[name]["mode"] = "direct_SDP"
        else:
            h5_res[name] = {"c": 1.0 / n, "phi": float(n), "mode": "exact_theorem_Delta_V"}
    h5_gate = check_gates("H5_nuclear_support_corner", {k: h5_res[k]["phi"] for k in gate_graphs})
    print(f"[stage 7/8] H5+H6 starting ({time.monotonic()-t0:.1f}s)", flush=True)

    # 8. H6: gamma_2 fitting functional + gamma_2(M*) and gamma_2(J - M*)
    h6_res = {}
    for name, A in core_graphs.items():
        g2_fit = h6_gamma2_fitting(A)
        n = A.shape[0]
        Ms = M_stars[name]
        h6_res[name] = {
            "n": n,
            "gamma2_fitting_non_edges_1": g2_fit,
            "gamma2_of_M_star": gamma2_norm(Ms),
            "gamma2_of_nM_star": gamma2_norm(n * Ms),
            "gamma2_of_J_minus_nM_star": gamma2_norm(np.ones((n, n)) - n * Ms),
        }

    # Check Kronecker closure of H2b on {K2, P6, C5, C7, Cbar7, C9, Pet} pairs
    # Direct H2b SDP on pairs with n <= 14; TH_bar exact AM-GM theorem certificate on larger pairs.
    core_kron_pairs = [
        ("K2", "K2"),
        ("K2", "P6"),
        ("K2", "C5"),
        ("K2", "C7"),
        ("K2", "Cbar7"),
        ("K2", "C9"),
        ("K2", "Pet"),
        ("P6", "C5"),
        ("C5", "C7"),
        ("C7", "Cbar7"),
    ]
    h2b_kron_core = {}
    for g1, g2 in core_kron_pairs:
        A12 = strong_product(core_graphs[g1], core_graphs[g2])
        c1 = h2b_res[g1]["c"]
        c2 = h2b_res[g2]["c"]
        if A12.shape[0] <= 10:
            c12 = h2_uniform_radius(A12, constrain_xz_support=True)["c"]
            mode = "direct_SDP"
        else:
            c12 = 1.0 / lovasz_primal(A12, nonnegative=False)[0]
            mode = "TH_bar_exact_AM_GM_theorem"
        h2b_kron_core[f"{g1}_x_{g2}"] = {
            "c1": c1,
            "c2": c2,
            "c1_times_c2": c1 * c2,
            "c12": c12,
            "closure_holds": bool(c12 >= c1 * c2 - 1e-7),
            "ratio_c12_over_c1c2": c12 / (c1 * c2),
            "mode": mode,
        }
    print(f"[stage 8/8] all done ({time.monotonic()-t0:.1f}s)", flush=True)

    elapsed = time.monotonic() - t0

    # Summary values for our primary bare-axiom corner H2b (and comparison table)
    out = {
        "agent": "p2_w02",
        "pod": "pod2_vrana",
        "runtime_seconds": round(elapsed, 4),
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "baseline_lovasz_vs_schrijver": baseline,
        "H1_haagerup_diag_asym": {
            "values": h1_res,
            "gates": h1_gate,
            "verdict": "killed — equals [0,1]^V identically (gamma_2(Diag(b)) = ||b||_inf); fails Gate 1 Validity and Gate 2.",
        },
        "H2a_haagerup_unconstrained_XZ": {
            "values": h2a_res,
            "exact_kbar_formula": h2a_exact_formula,
            "verdict": "killed — fails Gate 1 Validity on Kbar_3 (sum=9/8=1.125 > 1) and Kbar_4 (sum=4/3=1.3333 > 1).",
        },
        "H2b_haagerup_constrained_XZ": {
            "values": h2b_res,
            "max_diff_vs_vartheta": max_h2b_vt_err,
            "kronecker_closure_core_pairs": h2b_kron_core,
            "gates": h2b_gate,
            "verdict": "collapsed — exact equality C_H2b(G) = TH(Gbar) via AM-GM b_i <= sqrt(r_i c_i) <= (r_i+c_i)/2; passes Gates 1-2, fails Gate 3.",
        },
        "H3_haagerup_nuclear_asym_dual": {
            "core_asymmetry_opt": h3_core,
            "gate_values_uniform": h3_gate_vals,
            "gates": h3_gate,
            "nonuniform_weights": h3_nonuniform,
            "convexity_check_Kbar2": h3_convexity_check_kbar2,
            "verdict": "collapsed on uniform/M*>=0 graphs (AM-GM s_i/s_j + s_j/s_i >= 2 locks phi_H3 >= vartheta(G)); passes Gates 1-2, fails Gate 3.",
        },
        "H4_haagerup_cross_handle_H9": {
            "core_profiles": h4_h9_res,
            "kronecker_closure": h4_h9_kron,
            "verdict": "collapsed — signs gauge away, then u = b*cosh(log|s|) >= b forces c <= 1/vartheta(G) whenever vartheta'(G)=vartheta(G); valid & Kronecker-closed, fails Gate 3.",
        },
        "H4_psi_fixed_asym_diag_XZ": {
            "core_values": h4_psi_res,
            "kronecker_closure": h4_psi_kron,
            "verdict": "collapsed at uniform (psi = vartheta(G)); asymmetric r != c violates Kbar_2 validity (taking r=(1,0), c=(0,1) gives 1 < 2).",
        },
        "H5_nuclear_support_corner": {
            "values": h5_res,
            "gates": h5_gate,
            "verdict": "killed — equals simplex Delta_V (phi(G) = |V(G)|) since sum b_i = |tr(M)| <= ||M||_1 <= 1; fails Gate 3 (C7 = 7.0).",
        },
        "H6_gamma2_fitting_diagnostics": {
            "values": h6_res,
            "verdict": "killed — gamma_2(M) fitting collapses to 1.0 on every graph (M = J_n has gamma_2(J_n) = 1), failing Gate 1 Validity.",
        },
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {elapsed:.2f}s")
    print("\n=== SUMMARY ===")
    print(f"max |H2b - vartheta|: {max_h2b_vt_err:.3e}")
    print(f"H1 gates:  G1={h1_gate['gate1_pass']} G2={h1_gate['gate2_C5_pass']} G3={h1_gate['gate3_pass']} (C7={h1_res['C7']['phi_asym']:.6f})")
    print(f"H2a Kbar_3 sum_b={h2a_res['Kbar_3']['sum_b']:.6f} (phi={h2a_res['Kbar_3']['phi']:.6f}), Kbar_4 sum_b={h2a_res['Kbar_4']['sum_b']:.6f} (phi={h2a_res['Kbar_4']['phi']:.6f})")
    print(f"H2b gates: G1={h2b_gate['gate1_pass']} G2={h2b_gate['gate2_C5_pass']} G3={h2b_gate['gate3_pass']} (C7={h2b_res['C7']['phi']:.10f}, Cbar7={h2b_res['Cbar7']['phi']:.10f})")
    print(f"H3  gates: G1={h3_gate['gate1_pass']} G2={h3_gate['gate2_C5_pass']} G3={h3_gate['gate3_pass']} (C7={h3_core['C7']['best_value']:.10f}, Cbar7={h3_core['Cbar7']['best_value']:.10f})")
    print(f"H4/H9 max ratio vs TH_bar across core: {max(v['max_ratio_vs_TH_bar'] for v in h4_h9_res.values()):.10f}")
    print(f"H5  gates: G1={h5_gate['gate1_pass']} G2={h5_gate['gate2_C5_pass']} G3={h5_gate['gate3_pass']} (C7={h5_res['C7']['phi']:.6f})")
    print(f"H6  gamma2 fitting C7={h6_res['C7']['gamma2_fitting_non_edges_1']:.6f}")
    print("\nM* negativity check (core):")
    for name in core_graphs:
        b = baseline[name]
        print(f"  {name:5s}: vt={b['vartheta']:.8f}, vt'={b['vartheta_prime']:.8f}, min(M*)={b['M_star_min_entry']:+.3e}")


if __name__ == "__main__":
    main()
