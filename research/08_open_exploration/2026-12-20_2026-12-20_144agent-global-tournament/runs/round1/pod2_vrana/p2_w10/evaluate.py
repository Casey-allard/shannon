#!/usr/bin/env python3
"""Species 2 evaluator for p2_w10: non-symmetric bipartite (1,2)|(3,4) degree-4 corner.

Evaluates the exact ordered (H = {e}) bipartite (1,2)|(3,4) degree-4 gauge corner
in D2 mode:
    phi(G) = 1 / max { c >= 0 : exists Q >= 0 on R^{n^2} with
                       T = Q + c * vec(I_n) vec(I_n)^T,
                       T_{ii,ii} = 1, T_{ij,kl} = 0 whenever {i,j,k,l} not a clique }.

For Kbar_2..4, C5, C7, Cbar7 we solve the full Z_n-reduced degree-4 SDP directly.
For the product graphs C5_sq (n=25), C7_sq (n=49), C7_x_Cbar7 (n=49) we use the
proved exact reduction (for H={e}, non-edge pairs have T_{ij,ij}=0 => zero row/col,
so the optimal value equals the diagonal-subspace SDP min{t: B >= (1/t) J, B_{ii}=1,
B_{ij}=0 on non-edges} = vartheta(G)), solved directly as an n x n SDP in Clarabel.
"""
from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

# Import Z_n-reduced solver from script.py
import script as s


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def solve_reduced_diag_corner(A: np.ndarray) -> float:
    """Exact solution of the H={e} D2 bipartite degree-4 corner via diagonal reduction."""
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    t = cp.Variable(nonneg=True)
    J = np.ones((n, n), dtype=float)
    constraints = [
        cp.diag(B) == 1.0,
        cp.bmat([[cp.reshape(t, (1, 1), order="C"), np.ones((1, n))], [np.ones((n, 1)), B]]) >> 0,
    ]
    # Zero on non-edges (i != j and A[i,j] == 0)
    zr, zc = [], []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                zr.append(i)
                zc.append(j)
    if zr:
        constraints.append(B[(zr, zc)] == 0.0)
    prob = cp.Problem(cp.Minimize(t), constraints)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"solve_reduced_diag_corner failed: {prob.status}")
    return float(t.value)


def main() -> None:
    C5 = s.build_cycle(5)
    C7 = s.build_cycle(7)
    Cbar7 = s.build_complement(C7)

    # Full degree-4 Z_n-reduced SDP for single graphs
    vals = {}
    full_deg4_check = {}
    for name, A in (
        ("Kbar_2", s.build_kbar(2)),
        ("Kbar_3", s.build_kbar(3)),
        ("Kbar_4", s.build_kbar(4)),
        ("C5", C5),
        ("C7", C7),
        ("Cbar7", Cbar7),
    ):
        r = s.solve_subgroup_sos(A, "e", mode="D2")
        v_full = float(r["psi"])
        v_red = solve_reduced_diag_corner(A)
        vals[name] = v_full
        full_deg4_check[name] = {
            "full_deg4_psi": v_full,
            "diag_reduced_psi": v_red,
            "abs_diff": abs(v_full - v_red),
            "max_sym_nonclique_res": r["max_sym_nonclique_res"],
        }

    # Exact diagonal-reduced SDP for product graphs (25 and 49 vertices)
    vals["C5_sq"] = solve_reduced_diag_corner(strong_product(C5, C5))
    vals["C7_sq"] = solve_reduced_diag_corner(strong_product(C7, C7))
    vals["C7_x_Cbar7"] = solve_reduced_diag_corner(strong_product(C7, Cbar7))

    out = {
        "species": "species2",
        "candidate_id": "p2_w10_bipartite_deg4_D2",
        "values": vals,
        "diagnostics": {
            "full_deg4_vs_diag_reduction": full_deg4_check,
            "expected_gate_verdict": "FAIL Gate 3 (collapses identically to Lovasz vartheta, Bucket 3)",
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
