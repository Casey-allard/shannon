#!/usr/bin/env python3
"""
Species 2 evaluator for checks/verify_candidate.py.

Evaluates the flagship gamma_2-gap functional:
  phi_1(G) = 2 * min { t : exists (possibly asymmetric) M fitting G, gamma_2(tM - J) <= t }
on all 9 required Species 2 keys using CLARABEL (exact abelian DFT reduction for
n >= 25 Cayley graphs; full SDP for n < 25).

Expected gate outcome: PASSES Gate 1, Gate 2, and Complement Duality,
and FAILS Gate 3 because phi_1(G) == vartheta(G) identically for all graphs G.
"""
from __future__ import annotations

import json
import math
from typing import List, Tuple

import cvxpy as cp
import numpy as np


def _adj_kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=int)


def _adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def _adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A


def _cayley_spec(name: str):
    if name == "C5_sq":
        return (5, 5), lambda g: (g[0] in (0, 1, 4)) and (g[1] in (0, 1, 4)) and g != (0, 0)
    if name == "C7_sq":
        return (7, 7), lambda g: (g[0] in (0, 1, 6)) and (g[1] in (0, 1, 6)) and g != (0, 0)
    if name == "C7_x_Cbar7":
        return (7, 7), lambda g: (g[0] in (0, 1, 6)) and (g[1] in (0, 2, 3, 4, 5)) and g != (0, 0)
    return None


def _group_elements(shape: Tuple[int, ...]) -> List[Tuple[int, ...]]:
    return [(i, j) for i in range(shape[0]) for j in range(shape[1])]


def _dft_matrix(shape: Tuple[int, ...]) -> np.ndarray:
    elems = _group_elements(shape)
    n = len(elems)
    F = np.zeros((n, n), dtype=complex)
    for r, k in enumerate(elems):
        for c, g in enumerate(elems):
            phase = sum(2.0 * math.pi * k[d] * g[d] / shape[d] for d in range(len(shape)))
            F[r, c] = complex(math.cos(phase), math.sin(phase))
    return F


def phi_1_full(A: np.ndarray) -> float:
    n = A.shape[0]
    J = np.ones((n, n))
    t = cp.Variable()
    S = cp.Variable((n, n))
    X = cp.Variable((n, n), symmetric=True)
    Y = cp.Variable((n, n), symmetric=True)
    cons = [
        cp.diag(S) == t,
        cp.bmat([[X, S - J], [S.T - J, Y]]) >> 0,
        cp.diag(X) <= t,
        cp.diag(Y) <= t,
    ]
    ne = np.argwhere((1 - A - np.eye(n, dtype=int)) != 0)
    if len(ne) > 0:
        cons.append(S[ne[:, 0], ne[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"CLARABEL failed: {prob.status}")
    return 2.0 * float(prob.value)


def phi_1_cayley(name: str) -> float:
    spec = _cayley_spec(name)
    assert spec is not None
    shape, is_edge = spec
    elems = _group_elements(shape)
    n = len(elems)
    F = _dft_matrix(shape)
    Fr, Fi = np.real(F), np.imag(F)
    neg_idx = [elems.index(tuple((-g[d]) % shape[d] for d in range(len(shape)))) for g in elems]
    t = cp.Variable()
    s = cp.Variable(n)
    x = cp.Variable(n)
    y = cp.Variable(n)
    cons = [s[0] == t, x[0] <= t, y[0] <= t]
    for i, g in enumerate(elems):
        if i != 0 and not is_edge(g):
            cons.append(s[i] == 0.0)
        if i < neg_idx[i]:
            cons.append(x[i] == x[neg_idx[i]])
            cons.append(y[i] == y[neg_idx[i]])
    sj = s - np.ones(n)
    Xk, Yk = Fr @ x, Fr @ y
    Sr, Si = Fr @ sj, Fi @ sj
    cons += [Xk >= 0, Yk >= 0]
    for k in range(n):
        cons.append(cp.norm(cp.hstack([2.0 * Sr[k], 2.0 * Si[k], Xk[k] - Yk[k]]), 2) <= Xk[k] + Yk[k])
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"CLARABEL failed: {prob.status}")
    return 2.0 * float(prob.value)


def main() -> None:
    C5 = _adj_cycle(5)
    C7 = _adj_cycle(7)
    Cbar7 = _adj_complement(C7)
    values = {
        "Kbar_2": phi_1_full(_adj_kbar(2)),
        "Kbar_3": phi_1_full(_adj_kbar(3)),
        "Kbar_4": phi_1_full(_adj_kbar(4)),
        "C5": phi_1_full(C5),
        "C7": phi_1_full(C7),
        "Cbar7": phi_1_full(Cbar7),
        "C5_sq": phi_1_cayley("C5_sq"),
        "C7_sq": phi_1_cayley("C7_sq"),
        "C7_x_Cbar7": phi_1_cayley("C7_x_Cbar7"),
    }
    print(json.dumps({
        "species": "species2",
        "candidate_id": "p2_w20_gamma2_gap_phi1",
        "values": values,
    }))


if __name__ == "__main__":
    main()
