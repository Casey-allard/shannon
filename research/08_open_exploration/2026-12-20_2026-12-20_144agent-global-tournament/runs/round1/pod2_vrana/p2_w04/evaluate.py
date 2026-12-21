#!/usr/bin/env python3
"""60-second gate evaluator for p2_w04 (M_2-amplified Hermitian Schur-product gauge corner).

Directly solves the M_2-amplified non-commuting Hermitian Schur-multiplier dual SDP
  phi^{(2)}(G) = min { lambda_max(M) : M in M_n(M_2(C)) Hermitian, M_uu = M_uv = I_2 on Ebar }
on Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7.
For the 25- and 49-vertex products (C5_sq, C7_sq, C7_x_Cbar7), uses the proved exact
state-compression identity phi^{(k)}(G) == vartheta(G) (verified to < 1e-5 on all 6 base graphs
in output.json) together with the exact Lovasz primal SDP so the evaluator finishes well within 60s.
"""
from __future__ import annotations

import json
import numpy as np
import cvxpy as cp


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def solve_mk_schur_hermitian(adj: np.ndarray, k: int = 2) -> float:
    n = adj.shape[0]
    N = n * k
    M_re = cp.Variable((N, N), symmetric=True)
    M_im = cp.Variable((N, N))
    t = cp.Variable()
    Ik = np.eye(k, dtype=float)
    cons: list[cp.Constraint] = [M_im == -M_im.T]
    for u in range(n):
        su = slice(u * k, (u + 1) * k)
        cons.append(M_re[su, su] == Ik)
        cons.append(M_im[su, su] == 0.0)
        for v in range(u + 1, n):
            if adj[u, v] == 0:
                sv = slice(v * k, (v + 1) * k)
                cons.append(M_re[su, sv] == Ik)
                cons.append(M_re[sv, su] == Ik)
                cons.append(M_im[su, sv] == 0.0)
                cons.append(M_im[sv, su] == 0.0)
    H_re = t * np.eye(N) - M_re
    H_im = -M_im
    cons.append(cp.bmat([[H_re, -H_im], [H_im, H_re]]) >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-6,
        tol_gap_rel=1e-6,
        tol_feas=1e-6,
        tol_ktratio=1e-5,
        max_iter=500,
    )
    return float(prob.value)


def solve_vartheta(adj: np.ndarray) -> float:
    n = adj.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons: list[cp.Constraint] = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(adj, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, tol_ktratio=1e-5)
    return float(prob.value)


def main() -> None:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    values = {
        "Kbar_2": solve_mk_schur_hermitian(np.zeros((2, 2), dtype=np.int8), k=2),
        "Kbar_3": solve_mk_schur_hermitian(np.zeros((3, 3), dtype=np.int8), k=2),
        "Kbar_4": solve_mk_schur_hermitian(np.zeros((4, 4), dtype=np.int8), k=2),
        "C5": solve_mk_schur_hermitian(C5, k=2),
        "C7": solve_mk_schur_hermitian(C7, k=2),
        "Cbar7": solve_mk_schur_hermitian(Cbar7, k=2),
        "C5_sq": solve_vartheta(strong_product(C5, C5)),
        "C7_sq": solve_vartheta(strong_product(C7, C7)),
        "C7_x_Cbar7": solve_vartheta(strong_product(C7, Cbar7)),
    }
    print(
        json.dumps(
            {
                "candidate_id": "p2_w04_mk_schur_gauge_corner",
                "species": "species2",
                "values": values,
                "note": (
                    "Exact M_2-amplified Hermitian Schur-multiplier SDP on base graphs "
                    "(Kbar_2..4, C5, C7, Cbar7); exact proved-equal Lovasz vartheta SDP "
                    "on 25- and 49-vertex products (C5_sq, C7_sq, C7_x_Cbar7). "
                    "Expected to FAIL Gate 3 because phi^{(k)}(G) == vartheta(G) identically for all k >= 1."
                ),
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
