#!/usr/bin/env python3
"""Independent CLARABEL verification of the convex power-cover values on
small validity witnesses.  Run with python3 -B -W error (no __pycache__)."""
from __future__ import annotations

import json
from pathlib import Path

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def maximal_cliques(A):
    n = A.shape[0]
    nb = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nb[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        bu, bc = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            c = (P & nb[v]).bit_count()
            if c > bc:
                bc, bu = c, v
            u &= ~b
        cand = P & ~nb[bu] if bu >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nb[v], X & nb[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return [c for c in out if c]


def alpha_exact(A):
    n = A.shape[0]
    nb = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nb[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            rec(cand & ~nb[v] & ~b, size + 1)
            cand &= ~b
            c &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


def phi_cvx(A, p):
    cls = maximal_cliques(A)
    n = A.shape[0]
    K = len(cls)
    R = np.zeros((n, K))
    for j, c in enumerate(cls):
        for v in c:
            R[v, j] = 1.0
    w = cp.Variable(K, nonneg=True)
    prob = cp.Problem(cp.Minimize(cp.sum(cp.power(w, p, approx=False))), [R @ w >= 1])
    prob.solve(solver=cp.CLARABEL, verbose=False)
    return float(prob.value), prob.status


def main():
    graphs = {
        "K3": np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], bool),
        "P3": np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], bool),
        "K2+K1": np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], bool),
        "Kbar3": np.zeros((3, 3), dtype=bool),
        "C4": cycle(4),
    }
    K222 = np.zeros((6, 6), bool)
    for i in range(6):
        for j in range(6):
            if i != j and (i // 2) != (j // 2):
                K222[i, j] = True
    K33 = np.zeros((6, 6), bool)
    K33[:3, 3:] = True
    K33[3:, :3] = True
    graphs["K222"] = K222
    graphs["K33"] = K33

    res = {}
    for p in (1.08, 66.0 / 61.0):
        key = f"{p:.12f}"
        res[key] = {}
        for name, A in graphs.items():
            v, status = phi_cvx(A, p)
            al = alpha_exact(A)
            # solver tolerance: equality at alpha is not a validity violation
            invalid = v < al - 1e-6
            res[key][name] = {
                "phi_clarabel": v,
                "alpha": al,
                "invalid_beyond_tolerance": bool(invalid),
                "status": status,
            }
            print(f"p={key} {name:6s} phi={v:.10f} alpha={al} invalid={invalid} status={status}")
    with open(HERE / "independent_check.json", "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2)
        fh.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
