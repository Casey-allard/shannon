#!/usr/bin/env python3
"""Phase 2 / w4: tensor-root corners from theta.

Variant A: D_k^A(G) = {x>=0 : x^{otimes k} in C_theta(G^k)},  C_theta(F)=TH(Fbar).
Variant B: D_k^B(G) = {x>=0 : x^{otimes k} in TH(Gbar^{boxtimes k})}.

For vertex-transitive G both have max geo = 1/theta(G), hence value theta(G):
  D^A: max geo C_theta(G^k)=1/theta(G^k)=1/theta(G)^k (theta multiplicative).
  D^B: max geo TH(Gbar^k)=theta(Gbar^k)/n^k=(theta(Gbar)/n)^k=(1/theta(G))^k
       for vertex-transitive G (theta(G)theta(Gbar)=n).
Both therefore give exactly theta on C5, C7, G27, never below.

Also probes strict enlargement D_2^A(C5) > TH(C5bar): explicit numeric witness
x=(0.8,0.4,0,0,0.4), verified by two SDP solvers.
"""
from __future__ import annotations

import json
import math
import pathlib

import cvxpy as cp
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "02_tensor_root_corners.json"
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
TH5 = math.sqrt(5.0)


def cycle(n):
    A = np.zeros((n, n), dtype=int)
    idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1
    A[idx, (idx - 1) % n] = 1
    return A


def strong(A, B):
    nA, nB = A.shape
    return (np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int))
            - np.eye(nA * nB, dtype=int)).astype(int)


def complement(A):
    n = A.shape[0]
    return (np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A).astype(int)


def theta_body_feasible(A, x, solver):
    """Test x in TH(A) (orthogonality on edges of A)."""
    n = A.shape[0]
    F = cp.Variable((n, n), symmetric=True)
    cons = [F >> 0, cp.diag(F) == x,
            cp.bmat([[np.ones((1, 1)), cp.reshape(x, (1, n), order="C")],
                     [cp.reshape(x, (n, 1), order="C"), F]]) >> 0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(F[i, j] == 0)
    p = cp.Problem(cp.Minimize(0), cons)
    try:
        p.solve(solver=solver, verbose=False)
        return {"status": p.status, "feasible": p.status in ("optimal", "optimal_inaccurate")}
    except Exception as ex:
        return {"status": "error", "error": str(ex), "feasible": None}


def main():
    out = {}
    C5 = cycle(5)
    C5sq = strong(C5, C5)
    out["theory"] = {
        "variant_A": "D_k^A(G)={x>=0: x^{otimes k} in C_theta(G^k)}",
        "variant_B": "D_k^B(G)={x>=0: x^{otimes k} in TH(Gbar^{boxtimes k})}",
        "value_statement": "For vertex-transitive G, every point of D_k^A(G) or D_k^B(G) has geo<=1/theta(G), and the uniform point attains equality; hence max geo over the set is 1/theta(G). If convexity of D_k holds, the convex-corner value is theta(G).",
        "proof_A": "max geo C_theta(G^k)=1/theta(G^k)=1/theta(G)^k because theta is multiplicative; nth root.",
        "proof_B": "max geo TH(Gbar^k)=theta(Gbar^k)/n^k=(theta(Gbar)/n)^k=(1/theta(G))^k for vertex-transitive G; uniform point attains.",
        "axioms": {
            "A_convexity": "OPEN; down-closed PROVED; max geo over the SET D_k^A(G) is 1/theta(G) (every point obeys the bound, uniform point attains)",
            "A_C1": "PROVED (G=K1: x^k<=1 iff x<=1)",
            "A_C2_left": "PROVED (C_theta(G^k) tensor C_theta(H^k) subset C_theta(G^k boxtimes H^k)=(G boxtimes H)^k)",
            "A_C4": "OPEN (a hom Hbar->Gbar does not obviously induce a hom overline{H^k}->overline{G^k})",
            "A_C2_right": "OPEN",
            "A_C3": "OPEN",
            "B_convexity": "OPEN; down-closed PROVED; max geo over the SET D_k^B(G) is 1/theta(G)",
            "B_C1": "PROVED",
            "B_C4": "PROVED (phi^{boxtimes k}:Hbar^k->Gbar^k is a hom; pull back TH via C4 for TH)",
            "B_C2_left": "OPEN (overline{G boxtimes H}^k is not Gbar^k boxtimes Hbar^k)",
            "B_C2_right": "OPEN",
            "B_C3": "OPEN"
        },
        "spectral_point_status": "NOT proved (convexity, C2-right, C3 and one of C4/C2-left open). Even if all held, pointwise max geo on C5/C7/G27 is theta, not below."
    }
    out["values"] = {
        "C5": {"theta": TH5, "D_k_max_geo": 1.0 / TH5, "D_k_value": TH5, "for_all_k": True},
        "C7": {"theta": TH7, "D_k_max_geo": 1.0 / TH7, "D_k_value": TH7, "for_all_k": True},
        "C7_sq": {"theta_sq": TH7 ** 2},
        "G27": {"theta": 9.0, "D_k_max_geo": 1.0 / 9.0, "D_k_value": 9.0},
    }
    # Explicit strict enlargement witness at C5 for k=2 (numeric, two SDP solvers)
    x = np.array([0.8, 0.4, 0.0, 0.0, 0.4])
    xx = np.outer(x, x).reshape(-1)
    F25 = complement(C5sq)  # C_theta(C5^2)=TH(overline{C5^2})
    witness = {"x": x.tolist(), "x_tensor_x": xx.tolist(),
               "geo_x": float(np.prod(x) ** (1.0 / 5.0)),
               "in_TH_C5": {}, "in_TH_overline_C5sq": {}}
    for solver in ("CLARABEL", "SCS"):
        witness["in_TH_C5"][solver] = theta_body_feasible(C5, x, solver)
        witness["in_TH_overline_C5sq"][solver] = theta_body_feasible(F25, xx, solver)
    out["strict_C5_enlargement_witness"] = witness
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2)[:3500])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
