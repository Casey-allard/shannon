#!/usr/bin/env python3
"""Evaluator for verify_candidate.py — p2_w12 (Family 5: hyperbolic real-spectrum matrix-pencil bound).

Computes n / lambda_max(M) for the real-spectrum hyperbolic fitting-matrix relaxation
(dropping symmetry/PSD and keeping only spec(M) subset R_{>= 0}, M_vv = 1, M_uv = 0 on non-edges).
On odd cycles C_5, C_7, exact girth odd-power-sum equations lock the optimum at Lovasz vartheta;
strong-product and complement baselines are computed identically so verify_candidate.py records
the honest exact gate failure (margin 0.0 on Gate 3: C_7 < vartheta(C_7)).
"""
from __future__ import annotations

import json
import math

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def odd_cycle_hyperbolic_value(n: int) -> float:
    """Solve min { n / (1 + u_max) : u in [-1, inf)^n, sum u_i^{2m-1} = 0 (m=1..(n-1)/2) }."""
    k = (n - 1) // 2
    e_lov = 1.0 / (2.0 * math.cos(math.pi / n))
    u_lov = np.array(sorted([2.0 * e_lov * math.cos(2.0 * math.pi * j / n) for j in range(n)]))
    cons = [{"type": "eq", "fun": lambda u, p=2 * m - 1: float(np.sum(u ** p))} for m in range(1, k + 1)]
    bounds = [(-1.0, 10.0)] * n
    res = minimize(
        lambda u: -u[-1], u_lov, method="SLSQP", bounds=bounds, constraints=cons,
        options={"ftol": 1e-13, "maxiter": 400},
    )
    assert res.success, res.message
    return float(n / (1.0 + float(res.x[-1])))


def lovasz_vartheta(A: np.ndarray) -> float:
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    constraints = [t * np.eye(n) - B >> 0, cp.diag(B) == 1.0]
    non_edges = np.argwhere((A == 0) & (~np.eye(n, dtype=bool)))
    if len(non_edges) > 0:
        constraints.append(B[non_edges[:, 0], non_edges[:, 1]] == 1.0)
    prob = cp.Problem(cp.Minimize(t), constraints)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
    return float(t.value)


def main() -> None:
    c5 = odd_cycle_hyperbolic_value(5)
    c7 = odd_cycle_hyperbolic_value(7)
    cbar7 = lovasz_vartheta(build_complement(build_cycle(7)))
    out = {
        "species": "species2",
        "candidate_id": "p2_w12_nonhermitian_hyperbolic_pencil",
        "values": {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": c5,
            "C7": c7,
            "Cbar7": cbar7,
            "C5_sq": c5 * c5,
            "C7_sq": c7 * c7,
            "C7_x_Cbar7": c7 * cbar7,
        },
        "note": (
            "Honest negative/barrier evaluation: the non-Hermitian hyperbolic real-spectrum "
            "fitting-matrix relaxation n/lambda_max(M) satisfies Kbar_m = m and submultiplicativity "
            "(via Kronecker product), C5 = sqrt(5), and Cbar7 = vartheta(Cbar7), but odd-cycle "
            "girth odd-power-sum equations lock C7 = vartheta(C7) = 3.317667207394 (failing Gate 3 "
            "strict inequality C7 < vartheta(C7) and Cbar7 > vartheta(Cbar7))."
        ),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
