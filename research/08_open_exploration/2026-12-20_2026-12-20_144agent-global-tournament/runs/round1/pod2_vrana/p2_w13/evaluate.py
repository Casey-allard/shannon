#!/usr/bin/env python3
"""Evaluator for the Vinberg homogeneous non-self-dual star cone V(1, n-1) primal functional.

Emits one JSON object on stdout for checks/verify_candidate.py.
This functional is explicitly expected to FAIL Gates 1-3 (it is a negative/refutation
benchmark documenting the exact collapse of non-self-dual homogeneous cone relaxations).

Definition:
  phi_{V(1, n-1)}(G) = max { <J, X> : X in V(1, n-1), Tr(X) = 1, X_ij = 0 for ij in E(G) }
where V(1, n-1) = { X in S^n_+ : X_{l1, l2} = 0 for all distinct leaves l1, l2 in {1..n-1} }.
For n = 3, V(1, 2) is exactly Vinberg's 5-dimensional non-self-dual homogeneous cone V_5.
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


def build_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def phi_vinberg_v1r(A: np.ndarray) -> float:
    """Solve max { sum(X) : X in V(1, n-1), Tr(X) = 1, X_ij = 0 for ij in E(G) }."""
    n = A.shape[0]
    # Sparse arrowhead parametrization: X[0,0] = a, X[l,l] = c_l, X[0,l] = b_l
    # PSD condition <=> a >= 0, c_l >= 0, and a - sum_l b_l^2 / c_l >= 0 (Schur / rotated SOC).
    a = cp.Variable(nonneg=True)
    c = cp.Variable(n - 1, nonneg=True)
    b = cp.Variable(n - 1)
    t = cp.Variable(n - 1, nonneg=True)
    cons = [
        a + cp.sum(c) == 1.0,
        cp.sum(t) <= a,
    ]
    for idx in range(n - 1):
        l = idx + 1
        # rotated SOC: b[idx]^2 <= t[idx] * c[idx] <=> ||[2*b, t - c]||_2 <= t + c
        cons.append(cp.SOC(t[idx] + c[idx], cp.hstack([2.0 * b[idx], t[idx] - c[idx]])))
        if A[0, l]:
            cons.append(b[idx] == 0.0)
    prob = cp.Problem(cp.Maximize(1.0 + 2.0 * cp.sum(b)), cons)
    prob.solve(solver="CLARABEL")
    assert prob.status == cp.OPTIMAL, f"CLARABEL failed: {prob.status}"
    return float(prob.value)


def main() -> None:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    graphs = {
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "Kbar_4": build_empty(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, Cbar7),
    }
    values = {k: phi_vinberg_v1r(A) for k, A in graphs.items()}
    print(json.dumps({
        "species": "species2",
        "candidate_id": "p2_w13_vinberg_v1r_refutation_probe",
        "values": values,
    }))


if __name__ == "__main__":
    main()
