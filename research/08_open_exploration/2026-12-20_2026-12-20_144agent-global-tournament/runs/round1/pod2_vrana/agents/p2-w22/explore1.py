#!/usr/bin/env python3
"""Exploration: exact graph invariants + Lagrangian quantities on the nine gate graphs."""
from __future__ import annotations
import sys, os, json, math, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl


def max_independent_set_ilp(A: np.ndarray) -> int:
    n = A.shape[0]
    c = -np.ones(n)
    constraints = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                row = np.zeros(n)
                row[i] = row[j] = 1.0
                constraints.append(row)
    if constraints:
        M = np.array(constraints)
        lc = LinearConstraint(M, -np.inf, np.ones(len(constraints)))
        res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1), constraints=lc,
                   options={"time_limit": 30.0})
        if not res.success:
            raise RuntimeError(res.message)
        return int(round(-res.fun))
    return n


def max_clique_ilp(A: np.ndarray) -> int:
    return max_independent_set_ilp(gl.complement(A))


def test_alpha():
    G = gl.gate_graphs()
    for k, A in G.items():
        n = A.shape[0]
        a = max_independent_set_ilp(A)
        w = max_clique_ilp(A)
        print(f"{k:12s} n={n:2d} m={int(A.sum()//2):3d} alpha={a:2d} omega={w:2d}", flush=True)


if __name__ == "__main__":
    test_alpha()
