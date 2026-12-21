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

P = 0.5
TWO_PI = 2.0 * math.pi
KS5 = np.arange(1, 6)
KS7 = np.arange(1, 8)
CA5 = np.cos(TWO_PI * np.arange(5) / 5.0)
CA7 = np.cos(TWO_PI * np.arange(7) / 7.0)
CA2 = np.cos(4.0 * math.pi * np.arange(7) / 7.0)
CA3 = np.cos(6.0 * math.pi * np.arange(7) / 7.0)


def weak_from_lam(lam):
    s = np.sort(np.abs(lam), axis=-1)[..., ::-1]
    k = np.arange(1, s.shape[-1] + 1)
    return np.max(k * s ** P, axis=-1)


def val_c5_grid(a):
    return weak_from_lam(1.0 + 2.0 * a[..., None] * CA5)


def val_c7_grid(a):
    return weak_from_lam(1.0 + 2.0 * a[..., None] * CA7)


def val_cbar7_pair(a, b):
    return weak_from_lam(1.0 + 2.0 * a[..., None] * CA2 + 2.0 * b[..., None] * CA3)


def opt_1d(fun, lo=-2.0, hi=2.0, npts=8001):
    grid = np.linspace(lo, hi, npts)
    vals = fun(grid)
    j = int(np.argmin(vals))
    r = minimize(lambda z: float(fun(np.array([z[0]]))[0]), [grid[j]], method="Nelder-Mead",
                 options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 5000})
    if float(r.fun) < float(vals[j]):
        return float(r.fun), float(r.x[0])
    return float(vals[j]), float(grid[j])


def opt_2d(fun):
    grid = np.linspace(-1.8, 1.8, 241)
    aa, bb = np.meshgrid(grid, grid, indexing="ij")
    vals = fun(aa, bb)
    idx = np.unravel_index(int(np.argmin(vals)), vals.shape)
    best = (float(vals[idx]), (float(aa[idx]), float(bb[idx])))
    r = minimize(lambda z: float(fun(np.array([z[0]]), np.array([z[1]]))[0]), list(best[1]),
                 method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 8000})
    if float(r.fun) < best[0]:
        return float(r.fun), (float(r.x[0]), float(r.x[1]))
    return best


def cycle_mat(n, a):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return np.eye(n) + a * A


def cbar7_mat(a, b):
    n = 7
    M = np.eye(n)
    for i in range(n):
        M[i, (i + 2) % n] += a
        M[i, (i - 2) % n] += a
        M[i, (i + 3) % n] += b
        M[i, (i - 3) % n] += b
    return M


def weak_dense(M):
    s = np.sort(np.abs(np.linalg.eigvalsh(M)))[::-1]
    k = np.arange(1, len(s) + 1)
    return float(np.max(k * s ** P))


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


def weak_cycle(n, a):
    k = np.arange(1, n + 1)
    lam = 1.0 + 2.0 * a * np.cos(TWO_PI * np.arange(n) / n)
    s = np.sort(np.abs(lam))[::-1]
    return float(np.max(k * s ** P))


def opt_scalar(fun, lo=-1.5, hi=1.5, npts=3001):
    grid = np.linspace(lo, hi, npts)
    vals = np.array([float(fun(float(a))) for a in grid])
    j = int(np.argmin(vals))
    r = minimize(lambda z: float(fun(float(z[0]))), [grid[j]], method="Nelder-Mead",
                 options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 5000})
    if float(r.fun) < vals[j]:
        return float(r.fun), float(r.x[0])
    return float(vals[j]), float(grid[j])


def extra_values():
    p3, _ = opt_scalar(lambda a: weak_dense(path_mat(3, [a])), -1.5, 1.5, 3001)
    c4, _ = opt_scalar(lambda a: weak_cycle(4, a), -2.0, 2.0, 4001)
    c9, _ = opt_scalar(lambda a: weak_cycle(9, a), -2.0, 2.0, 8001)
    grid = np.linspace(-1.2, 1.2, 9)
    best = (1e9, [0.0, 0.0, 0.0])
    for a in grid:
        for b in grid:
            for c in grid:
                v = weak_dense(path_mat(6, [float(a), float(b), float(c)]))
                if v < best[0]:
                    best = (v, [float(a), float(b), float(c)])
    r = minimize(lambda z: weak_dense(path_mat(6, z)), np.array(best[1]), method="Nelder-Mead",
                 options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 8000})
    p6 = float(r.fun) if float(r.fun) < best[0] else float(best[0])
    AP = petersen_adj()
    pet, _ = opt_scalar(lambda a: weak_dense(np.eye(10) + a * AP), -1.5, 1.5, 3001)
    return {"P3": p3, "C4": c4, "P6": p6, "C9": c9, "Pet": pet}


def compute_values():
    c5, a5 = opt_1d(val_c5_grid)
    c7, a7 = opt_1d(val_c7_grid)
    cb, ab = opt_2d(val_cbar7_pair)
    M5, M7, Mb = cycle_mat(5, a5), cycle_mat(7, a7), cbar7_mat(*ab)
    c5sq = weak_dense(np.kron(M5, M5))
    c7sq = weak_dense(np.kron(M7, M7))
    c7b = weak_dense(np.kron(M7, Mb))
    values = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": c5, "C7": c7, "Cbar7": cb,
        "C5_sq": c5sq, "C7_sq": c7sq, "C7_x_Cbar7": c7b,
    }
    values.update(extra_values())
    return values, {"a_C5": a5, "a_C7": a7, "ab_Cbar7": ab}


def main() -> int:
    values, argmin = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-WEAKSCHATTEN-CIRC",
                      "values": values, "argmin": argmin}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
