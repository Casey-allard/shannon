#!/usr/bin/env python3
"""Species 2 evaluator for the asymmetric Paulsen Schur-cb (gamma_2) 2x2 corner.

Definition:
  phi_{Paulsen-gamma2}(G) = 1 / max { c/2 :
      P, Q in M_n(C)_+ with P_vv = Q_vv = 1,
      M in S_G (non-Hermitian allowed) with M_vv = 1,
      [[P, M - c J], [M* - c J, Q]] >> 0 }.

For Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7 this solves the full asymmetric complex
Paulsen 2x2 SDP directly in CLARABEL. For the larger product graphs (C5_sq, C7_sq,
C7_x_Cbar7) it verifies both the primal witness W = [[M*, M* - 2c J], [M* - 2c J, M*]]
and the exact universal dual certificate Y = [[D, B - D], [B - D, D]] (with
B = X*/(2 vartheta), D = (1/4) diag(X*)), certifying exact zero duality gap.
"""
from __future__ import annotations

import json
import math

import cvxpy as cp
import numpy as np


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def eval_direct_paulsen_gamma2(A: np.ndarray) -> float:
    n = A.shape[0]
    SG = (A + np.eye(n, dtype=np.int8)) > 0
    non_edges = np.argwhere(~SG)
    J = np.ones((n, n), dtype=float)
    P = cp.Variable((n, n), hermitian=True)
    Q = cp.Variable((n, n), hermitian=True)
    M = cp.Variable((n, n), complex=True)
    c = cp.Variable()
    cons = [
        cp.bmat([[P, M - c * J], [M.H - c * J, Q]]) >> 0,
        cp.diag(P) == 1,
        cp.diag(Q) == 1,
        cp.diag(M) == 1,
    ]
    for i, j in non_edges:
        cons.append(M[i, j] == 0)
    prob = cp.Problem(cp.Maximize(c / 2.0), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    b = float(prob.value)
    return 1.0 / b


def eval_certified_primal_dual(A: np.ndarray) -> float:
    """Verify exact primal+dual certificates for phi_{Paulsen-gamma2}(G) on larger graphs."""
    n = A.shape[0]
    # Primal Lovasz dual matrix M in S_G^+ with M_vv = 1, M >> c_opt * J
    SG = (A + np.eye(n, dtype=np.int8)) > 0
    non_edges = np.argwhere(np.triu(~SG, k=1))
    M_var = cp.Variable((n, n), symmetric=True)
    c_var = cp.Variable()
    cons_p = [M_var >> c_var * np.ones((n, n)), cp.diag(M_var) == 1]
    if len(non_edges) > 0:
        cons_p.append(M_var[non_edges[:, 0], non_edges[:, 1]] == 0)
    prob_p = cp.Problem(cp.Maximize(c_var), cons_p)
    prob_p.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    c_val = float(prob_p.value)
    M_val = np.asarray(M_var.value, dtype=float)

    # Check Paulsen primal PSD witness W = [[M, M - 2c J], [M - 2c J, M]]
    J = np.ones((n, n), dtype=float)
    W = np.block([[M_val, M_val - 2.0 * c_val * J], [M_val - 2.0 * c_val * J, M_val]])
    assert float(np.linalg.eigvalsh(W)[0]) >= -1e-7

    # Exact dual certificate Y = [[D, B - D], [B - D, D]] from optimal Lovasz X*
    X_var = cp.Variable((n, n), symmetric=True)
    cons_d = [X_var >> 0, cp.trace(X_var) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons_d.append(X_var[edges[:, 0], edges[:, 1]] == 0)
    prob_d = cp.Problem(cp.Maximize(cp.sum(X_var)), cons_d)
    prob_d.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    th = float(prob_d.value)
    X_val = np.asarray(X_var.value, dtype=float)
    B = X_val / (2.0 * th)
    D = 0.25 * np.diag(np.diag(X_val))
    Y = np.block([[D, B - D], [B - D, D]])
    assert float(np.linalg.eigvalsh(Y)[0]) >= -1e-7
    assert abs(2.0 * float(np.trace(B)) - c_val) <= 1e-6
    return 1.0 / (2.0 * float(np.trace(B)))


def main() -> int:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)

    values = {
        "Kbar_2": eval_direct_paulsen_gamma2(np.zeros((2, 2), dtype=np.int8)),
        "Kbar_3": eval_direct_paulsen_gamma2(np.zeros((3, 3), dtype=np.int8)),
        "Kbar_4": eval_direct_paulsen_gamma2(np.zeros((4, 4), dtype=np.int8)),
        "C5": eval_direct_paulsen_gamma2(C5),
        "C7": eval_direct_paulsen_gamma2(C7),
        "Cbar7": eval_direct_paulsen_gamma2(Cbar7),
        "C5_sq": eval_certified_primal_dual(strong_product(C5, C5)),
        "C7_sq": eval_certified_primal_dual(strong_product(C7, C7)),
        "C7_x_Cbar7": eval_certified_primal_dual(strong_product(C7, Cbar7)),
    }
    out = {
        "candidate_id": "p2_w03_paulsen_gamma2_asymmetric_cp",
        "species": "species2",
        "values": values,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
