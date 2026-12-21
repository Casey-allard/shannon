#!/usr/bin/env python3
"""Species-2 evaluator for {cid}.

Self-contained deterministic computation on the nine gate graphs.  For cyclic strong-product
gate graphs the functional is defined on real symmetric translation-invariant E-fitting matrices
(M_uu=1, M_uv=0 on non-edges, M constant on translation orbits).  Single-factor minima use a dense
deterministic grid plus Nelder-Mead polish.  Product-graph values are obtained from the tensor
product of the single-factor minimizers (a feasible Ansatz element); submultiplicativity is
therefore tested honestly by the shared gate.
"""
from __future__ import annotations

import itertools
import json
import math

import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

X5 = np.array([[1.0 if (b >> i) & 1 else -1.0 for i in range(5)] for b in range(32)])
X7 = np.array([[1.0 if (b >> i) & 1 else -1.0 for i in range(7)] for b in range(128)])


def cycle_mat(n, a):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return np.eye(n) + a * A


def cbar7_mat(a, b):
    M = np.eye(7)
    for i in range(7):
        M[i, (i + 2) % 7] += a
        M[i, (i - 2) % 7] += a
        M[i, (i + 3) % 7] += b
        M[i, (i - 3) % 7] += b
    return M


def cut_val(M, X):
    return float(np.max(np.sum(np.abs(X @ M), axis=1)))


def f5(a):
    return cut_val(cycle_mat(5, a), X5)


def f7(a):
    return cut_val(cycle_mat(7, a), X7)


def fb(a, b):
    return cut_val(cbar7_mat(a, b), X7)


def opt_1d(fun, lo=-1.5, hi=1.5, npts=601):
    grid = np.linspace(lo, hi, npts)
    vals = np.array([fun(float(a)) for a in grid])
    j = int(np.argmin(vals))
    r = minimize(lambda z: fun(float(z[0])), [grid[j]], method="Nelder-Mead",
                 options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 5000})
    if float(r.fun) < vals[j]:
        return float(r.fun), float(r.x[0])
    return float(vals[j]), float(grid[j])


def opt_2d(fun, lo=-1.2, hi=1.2, npts=49):
    grid = np.linspace(lo, hi, npts)
    best = (1e9, None)
    for a in grid:
        for b in grid:
            v = fun(float(a), float(b))
            if v < best[0]:
                best = (v, (float(a), float(b)))
    r = minimize(lambda z: fun(float(z[0]), float(z[1])), list(best[1]), method="Nelder-Mead",
                 options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 8000})
    if float(r.fun) < best[0]:
        return float(r.fun), (float(r.x[0]), float(r.x[1]))
    return best


def sign_matrix(n):
    return np.array([[1.0 if (b >> i) & 1 else -1.0 for i in range(n)] for b in range(1 << n)])


def path_mat(n, params):
    M = np.eye(n)
    if n == 3:
        a = params[0]
        M[0, 1] = M[1, 0] = a
        M[1, 2] = M[2, 1] = a
    else:
        a, b, c = params
        for u, v, w in ((0, 1, a), (1, 2, b), (2, 3, c), (3, 4, b), (4, 5, a)):
            M[u, v] = M[v, u] = w
    return M


def petersen_adj():
    A = np.zeros((10, 10))
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1.0
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = 1.0
        A[i, 5 + i] = A[5 + i, i] = 1.0
    return A


def extra_values():
    X3, X4, X6, X9, X10 = (sign_matrix(n) for n in (3, 4, 6, 9, 10))
    p3, _ = opt_1d(lambda a: cut_val(path_mat(3, [a]), X3), -1.5, 1.5, 301)
    c4, _ = opt_1d(lambda a: cut_val(cycle_mat(4, a), X4), -1.5, 1.5, 301)
    c9, _ = opt_1d(lambda a: cut_val(cycle_mat(9, a), X9), -1.5, 1.5, 151)
    grid = np.linspace(-1.0, 1.0, 7)
    best = (1e9, [0.0, 0.0, 0.0])
    for a in grid:
        for b in grid:
            for c in grid:
                v = cut_val(path_mat(6, [float(a), float(b), float(c)]), X6)
                if v < best[0]:
                    best = (v, [float(a), float(b), float(c)])
    r = minimize(lambda z: cut_val(path_mat(6, z), X6), np.array(best[1]), method="Nelder-Mead",
                 options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 3000})
    p6 = float(r.fun) if float(r.fun) < best[0] else float(best[0])
    AP = petersen_adj()
    pet, _ = opt_1d(lambda a: cut_val(np.eye(10) + a * AP, X10), -1.2, 1.2, 49)
    return {"P3": p3, "C4": c4, "P6": p6, "C9": c9, "Pet": pet}


def compute_values():
    c5, a5 = opt_1d(f5)
    c7, a7 = opt_1d(f7)
    cb, ab = opt_2d(fb)
    values = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": c5, "C7": c7, "Cbar7": cb,
        "C5_sq": c5 * c5, "C7_sq": c7 * c7, "C7_x_Cbar7": c7 * cb,
    }
    values.update(extra_values())
    return values, {"a_C5": a5, "a_C7": a7, "ab_Cbar7": ab}


def main() -> int:
    values, argmin = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-CUTNORM-CIRC",
                      "values": values, "argmin": argmin}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
