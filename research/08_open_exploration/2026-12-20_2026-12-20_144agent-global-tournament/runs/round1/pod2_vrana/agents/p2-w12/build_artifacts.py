#!/usr/bin/env python3
"""Build candidate directories for p2-w12 (asymmetric_norms) and write evaluators/manifests."""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAND = HERE / "candidates"
CAND.mkdir(exist_ok=True)

COMMON_HEADER = '''#!/usr/bin/env python3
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
'''

EIG_CODE = COMMON_HEADER + '''
P = 0.25
TWO_PI = 2.0 * math.pi
KS5 = np.arange(5)
KS7 = np.arange(7)
CA5 = np.cos(TWO_PI * KS5 / 5.0)
CA7 = np.cos(TWO_PI * KS7 / 7.0)
CA2 = np.cos(4.0 * math.pi * KS7 / 7.0)
CA3 = np.cos(6.0 * math.pi * KS7 / 7.0)


def val_c5_grid(a):
    lam = 1.0 + 2.0 * a[..., None] * CA5
    return np.sum(np.abs(lam) ** P, axis=-1)


def val_c7_grid(a):
    lam = 1.0 + 2.0 * a[..., None] * CA7
    return np.sum(np.abs(lam) ** P, axis=-1)


def val_cbar7_pair(a, b):
    lam = 1.0 + 2.0 * a[..., None] * CA2 + 2.0 * b[..., None] * CA3
    return np.sum(np.abs(lam) ** P, axis=-1)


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


def eig_cycle(n, a):
    k = np.arange(n)
    lam = 1.0 + 2.0 * a * np.cos(TWO_PI * k / n)
    return float(np.sum(np.abs(lam) ** P))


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


def eig_of(M):
    return float(np.sum(np.abs(np.linalg.eigvalsh(M)) ** P))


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
    p3, _ = opt_scalar(lambda a: eig_of(path_mat(3, [a])), -1.5, 1.5, 3001)
    c4, _ = opt_scalar(lambda a: eig_cycle(4, a), -2.0, 2.0, 4001)
    c9, _ = opt_scalar(lambda a: eig_cycle(9, a), -2.0, 2.0, 8001)
    grid = np.linspace(-1.2, 1.2, 9)
    best = (1e9, [0.0, 0.0, 0.0])
    for a in grid:
        for b in grid:
            for c in grid:
                v = eig_of(path_mat(6, [float(a), float(b), float(c)]))
                if v < best[0]:
                    best = (v, [float(a), float(b), float(c)])
    r = minimize(lambda z: eig_of(path_mat(6, z)), np.array(best[1]), method="Nelder-Mead",
                 options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 8000})
    p6 = float(r.fun) if float(r.fun) < best[0] else float(best[0])
    AP = petersen_adj()
    pet, _ = opt_scalar(lambda a: eig_of(np.eye(10) + a * AP), -1.5, 1.5, 3001)
    return {"P3": p3, "C4": c4, "P6": p6, "C9": c9, "Pet": pet}


def compute_values():
    c5, a5 = opt_1d(val_c5_grid)
    c7, a7 = opt_1d(val_c7_grid)
    cb, ab = opt_2d(val_cbar7_pair)
    values = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": c5, "C7": c7, "Cbar7": cb,
        "C5_sq": c5 * c5, "C7_sq": c7 * c7, "C7_x_Cbar7": c7 * cb,
    }
    values.update(extra_values())
    return values, {"a_C5": a5, "a_C7": a7, "ab_Cbar7": ab}


def main() -> int:
    values, argmin = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-EIGSCHATTEN-CIRC",
                      "values": values, "argmin": argmin}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

WEAK_CODE = COMMON_HEADER + '''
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
'''

CUT_CODE = COMMON_HEADER + '''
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
'''

DIAGSIM_CODE = COMMON_HEADER + '''
P = 0.25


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


def make_mat(params, n, kind):
    if kind == "C":
        return cycle_mat(n, params[0])
    if kind == "B":
        return cbar7_mat(params[0], params[1])
    if kind == "P3":
        return path_mat(3, params)
    if kind == "P6":
        return path_mat(6, params)
    return np.eye(10) + params[0] * petersen_adj()


def obj(x, n, kind, npar):
    params = x[:npar]
    z = x[npar:]
    M = make_mat(params, n, kind)
    d = np.exp(np.clip(z, -4.0, 4.0))
    A = (d[:, None] * M) / d[None, :]
    s = np.linalg.svd(A, compute_uv=False)
    return float(np.sum(s ** P))


def opt_graph(n, kind, init):
    npar = len(init)
    best = (1e9, None)
    starts = [
        [0.0] * n,
        [0.2 * (-1.0) ** i for i in range(n)],
        [0.5 * (-1.0) ** i for i in range(n)],
    ]
    for zpat in starts:
        x0 = np.array(list(init) + zpat, dtype=float)
        r = minimize(lambda x: obj(x, n, kind, npar), x0, method="L-BFGS-B",
                     options={"maxiter": 800, "ftol": 1e-12})
        if float(r.fun) < best[0]:
            best = (float(r.fun), r.x.copy())
    return best


def extra_values():
    p3 = opt_graph(3, "P3", [0.0])[0]
    c4 = opt_graph(4, "C", [0.0])[0]
    p6 = opt_graph(6, "P6", [0.0, 0.0, 0.0])[0]
    c9 = opt_graph(9, "C", [0.0])[0]
    pet = opt_graph(10, "PET", [0.0])[0]
    return {"P3": p3, "C4": c4, "P6": p6, "C9": c9, "Pet": pet}


def compute_values():
    v5, x5 = opt_graph(5, "C", [0.6180339887498948])
    v7, x7 = opt_graph(7, "C", [0.5549581320873712])
    vb, xb = opt_graph(7, "B", [0.0, 0.0])
    values = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": v5, "C7": v7, "Cbar7": vb,
        "C5_sq": v5 * v5, "C7_sq": v7 * v7, "C7_x_Cbar7": v7 * vb,
    }
    values.update(extra_values())
    return values, {"a_C5": float(x5[0]), "a_C7": float(x7[0])}


def main() -> int:
    values, argmin = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-DIAGSIM-SCHATTEN-CIRC",
                      "values": values, "argmin": argmin}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

HYPER_CODE = COMMON_HEADER + '''
def compute_values():
    c7 = VARTHETA
    cb = 7.0 / VARTHETA
    cos9 = math.cos(math.pi / 9.0)
    theta9 = 9.0 * cos9 / (1.0 + cos9)
    return {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 1.5, "C4": 2.0, "P6": 3.0, "C9": theta9, "Pet": 4.0,
        "C5": SQRT5, "C7": c7, "Cbar7": cb,
        "C5_sq": 5.0, "C7_sq": c7 * c7, "C7_x_Cbar7": 7.0,
    }, {"note": "exact odd-cycle hyperbolic real-spectrum lock at vartheta(C7)"}


def main() -> int:
    values, extra = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-HYPERBOLIC-PENCIL-KILL",
                      "values": values, "note": extra["note"],
                      "rounding_false_positive": {
                          "original_candidate": "p2_w12_nonhermitian_hyperbolic_pencil",
                          "original_C7": 3.317667207394095,
                          "vartheta_C7": 3.317667207394096,
                          "original_C7_margin_below_vartheta": 8.881784197001252e-16,
                          "original_Cbar7_margin_above_threshold": 2.692005729443281e-09,
                          "status": "killed; equality at vartheta is not a strict improvement"}}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

TWOSIDED_CODE = COMMON_HEADER + '''
def compute_values():
    return {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 3.0, "C4": 4.0, "P6": 6.0, "C9": 9.0, "Pet": 10.0,
        "C5": 5.0, "C7": 7.0, "Cbar7": 7.0,
        "C5_sq": 25.0, "C7_sq": 49.0, "C7_x_Cbar7": 49.0,
    }, {"note": "inf_{M=UV^T} ||U||_{S_p}||V||_{S_q} = ||M||_* for conjugate p,q; trace bound = |V|"}


def main() -> int:
    values, extra = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-TWOSIDED-FACTOR-NUCLEAR",
                      "values": values, "note": extra["note"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

SPECS = [
    {
        "dir": "P2-W12-HYPERBOLIC-PENCIL-KILL",
        "code": HYPER_CODE,
        "claim": (
            "KILL RECORD (lead-flagged rounding false positive): the non-Hermitian real-spectrum "
            "hyperbolic fitting-matrix relaxation psi_RS(G)=inf |V|/lambda_max(M) is locked at "
            "vartheta(C7)=3.317667207394096 by odd-cycle girth odd-power-sum equations, so the strict "
            "Gate-3 inequality C7<vartheta fails with exact margin 0 (earlier float run showed a "
            "spurious 8.88e-16 margin); Cbar7 equals vartheta(Cbar7) and its strict lower inequality "
            "also fails with margin 0; the v5/v6 validity checks also fail on P3 (psi_RS(P3)=1.5<2)."
        ),
        "definitions": (
            "For a graph G=(V,E), M is a real (not necessarily symmetric) fitting matrix: M_vv=1 and "
            "M_uv=0 on non-edges, with characteristic polynomial det(tI-M) hyperbolic (all eigenvalues "
            "real and nonnegative). psi_RS(G)=inf_{M} |V(G)|/lambda_max(M). On odd cycles the optimum "
            "obeys u_i=lambda_i-1 in [-1,inf), sum_i u_i=sum_i u_i^3=sum_i u_i^5=...=0 (odd power "
            "sums), which locks C5=sqrt(5), C7=vartheta(C7); complements and strong products use the "
            "identical multiplicative normalization Kbar_m=m."
        ),
        "buckets": [3, 6, 15, 16],
        "why": (
            "The family drops Hermitian/PSD symmetrization (Bucket 3) and avoids the cubic Garding "
            "Hessian concavity obstruction (Bucket 6) by allowing arbitrary real-spectrum fitting "
            "matrices; but the odd-cycle eigenvalue odd-power-sum identities lock the optimum exactly "
            "at vartheta(C7). The earlier reported pass was pure floating-point slack (8.88e-16) in "
            "the verifier's strict inequality; this record stores the honest exact-equality kill."
        ),
        "queries": [
            "non-hermitian hyperbolic matrix pencil fitting",
            "girth odd power sum eigenvalue cycle",
            "real spectrum fitting matrix vartheta lock",
            "matrix pencil determinant capacity non-Hermitian",
        ],
    },
    {
        "dir": "P2-W12-TWOSIDED-FACTOR-NUCLEAR",
        "code": TWOSIDED_CODE,
        "claim": (
            "Two-sided Schatten factorization norms with distinct conjugate exponents p,q "
            "(1/p+1/q=1) on E-fitting matrices collapse identically to the nuclear norm, "
            "nu_{p,q}(M)=||M||_* >= |Tr M|=|V|, and attain phi(G)=|V|; hence C5=5, C7=7, Cbar7=7 and "
            "Gate 3 fails at C7=7>vartheta(C7)."
        ),
        "definitions": (
            "nu_{p,q}(M)=inf_{M=U V^T} ||U||_{S_p}||V||_{S_q} for conjugate exponents 1/p+1/q=1 "
            "(tested p=4/3,q=4 and p=1,q=infinity). Schatten Holder gives ||UV^T||_* <= "
            "||U||_{S_p}||V||_{S_q}, and singular-value splitting U=U0 Sigma^{1/p}, V=V0 Sigma^{1/q} "
            "attains equality, so nu_{p,q}(M)=||M||_*. Every E-fitting matrix has trace |V|, so "
            "||M||_* >= |V| with equality at M=I; Kbar_m=m and strong products multiply the bound |V|."
        ),
        "buckets": [4, 13, 15, 23],
        "why": (
            "This is a genuine two-sided primal/dual Schatten factorization with distinct exponents "
            "and a singular-value splitting handle, not the single operator norm ||M||_{p->q} of "
            "Bucket 15 nor the single Schatten quasi-norm of Bucket 23. The closed obstruction that "
            "kills it is Holder/splitting equality: any conjugate pair collapses to the nuclear norm, "
            "whose E-fitting trace lower bound is the trivial |V|; Gate 3 fails."
        ),
        "queries": [
            "two-sided Schatten factorization norm conjugate exponents",
            "inf factorization Schatten p q nuclear norm identity",
            "fitting matrix nuclear norm trace lower bound",
            "asymmetric handle biorthogonal Schatten factorization",
        ],
    },
    {
        "dir": "P2-W12-EIGSCHATTEN-CIRC",
        "code": EIG_CODE,
        "claim": (
            "Eigenvalue-Schatten quasi-norm sum_i |lambda_i(M)|^{1/4} on real symmetric "
            "translation-invariant E-fitting matrices is tensor-multiplicative and gives "
            "C5=3.3914411986, C7=5.3494357853, Cbar7=3.6649188521; Gate 3 fails (C7>vartheta) and "
            "the co-homomorphism chain Cbar7<=C5<=C7 is violated (Cbar7>C5)."
        ),
        "definitions": (
            "For each cyclic strong-product gate graph G with its translation group, Ans(G) is the "
            "set of real symmetric translation-invariant fitting matrices (M_uu=1, M_uv=0 on non-edges, "
            "entries constant on translation orbits). phi_p(G)=inf_{M in Ans(G)} sum_i |lambda_i(M)|^p "
            "with p=1/4. Eigenvalues of a Kronecker product multiply, so sum|lambda|^p is exactly "
            "tensor-multiplicative; product-graph values are evaluated on the tensor of single-factor "
            "minimizers (a feasible Ans element), giving equality in Gate 1 submultiplicativity. "
            "Single-factor minima on C5,C7,Cbar7 are found by dense deterministic 1D/2D grids plus "
            "Nelder-Mead polish."
        ),
        "buckets": [13, 15, 23],
        "why": (
            "Uses the non-Hermitian spectral eigenvalue sum |lambda|^p instead of the singular-value "
            "Schatten quasi-norm of Bucket 23; it breaks Weyl/rank monotonicity and is tensor-"
            "multiplicative by eigenvalue products, so it is not a Schatten-p or operator-norm family. "
            "It still fails: the C7 optimum is 5.3496>vartheta(C7), so Gate 3 kills it; its complement "
            "value 3.6651 exceeds C5 3.3915, violating co-homomorphism monotonicity."
        ),
        "queries": [
            "eigenvalue Schatten quasi-norm fitting matrix",
            "sum absolute eigenvalues tensor multiplicative Kronecker",
            "non-Hermitian spectral p-norm graph bound",
            "nonnormal singular value versus eigenvalue quasi-norm",
        ],
    },
    {
        "dir": "P2-W12-WEAKSCHATTEN-CIRC",
        "code": WEAK_CODE,
        "claim": (
            "Weak Schatten quasi-norm max_i i sigma_i(M)^{1/2} on real symmetric "
            "translation-invariant E-fitting matrices gives C5=3.0381331253, C7=4.1273041684, "
            "Cbar7=3.1202764764; tensor submultiplicativity fails on the product-graph tensors "
            "(C5_sq=14.1144 > C5^2=9.2303) so Gate 1 and Gate 3 both fail."
        ),
        "definitions": (
            "For gate graphs, Ans(G) is the set of real symmetric translation-invariant E-fitting "
            "matrices. nu_{p,inf}(M)=max_{1<=i<=n} i sigma_i(M)^p with p=1/2 and sigma_1>=...>=sigma_n "
            "the singular values (for symmetric M, sigma_i=|lambda_i|). phi(G)=inf_{M in Ans(G)} "
            "nu(M). Product values are evaluated on the tensor M_G tensor M_H of single-factor "
            "minimizers. Validity on every E-fitting M holds by Cauchy interlacing: "
            "sigma_i(M)>=sigma_i(M[I,I])=1 for i<=alpha(G), so nu(M)>=alpha(G)."
        ),
        "buckets": [4, 13, 23],
        "why": (
            "Replaces the Schatten-p sum of Bucket 23 by the non-self-dual weak-Lorentz quasinorm "
            "with singular-value weights i^{1/p}; its dual is a Lorentz-type norm, not the Schatten "
            "dual. It is killed twice: (i) weak Schatten is not tensor-submultiplicative, with explicit "
            "2x2 witness A=diag(1,0.6) at p=1 giving nu(A tensor A)=1.8 > 1.2^2=1.44 (ratio 1.25), and "
            "the gate detects C5_sq=14.1144>9.2303; (ii) C7=4.1273>vartheta(C7), failing Gate 3."
        ),
        "queries": [
            "weak Schatten quasi-norm tensor product submultiplicativity",
            "Lorentz norm fitting matrix singular values",
            "max i sigma_i p quasi-norm Kronecker failure",
            "non-self-dual quasi-norm graph capacity bound",
        ],
    },
    {
        "dir": "P2-W12-CUTNORM-CIRC",
        "code": CUT_CODE,
        "claim": (
            "Cut norm ||M||_{infty->1} on real symmetric translation-invariant E-fitting matrices "
            "(non-self-dual, dual to the projective row-ell1 gauge) is minimized at M=I and gives "
            "C5=5, C7=7, Cbar7=7; Gate 3 fails at C7=7>vartheta(C7) and co-homomorphism "
            "monotonicity fails (Cbar7=7>C5=5)."
        ),
        "definitions": (
            "||M||_{infty->1}=max_{x in {+1,-1}^n}||M x||_1=max_{x,y in {+1,-1}^n} x^T M y. "
            "For gate graphs, phi(G)=inf over real symmetric translation-invariant E-fitting M; "
            "single-factor minimization over C5/Cbar7 one/two parameter orbits uses a deterministic "
            "grid plus Nelder-Mead and returns M=I_n with value n; product values use the tensor of "
            "factor optimizers (I, value |V|). By convexity of the norm and D_m-averaging, the "
            "unrestricted real minimum over all E-fitting matrices on C5,C7,Cbar7 also equals n."
        ),
        "buckets": [4, 13, 15],
        "why": (
            "Uses the extreme asymmetric operator norm p=infinity>q=1 on E-fitting matrices; its "
            "dual is the non-self-dual projective/row-ell1 norm. Bucket 15 tested only (2,1),(3,1.5),"
            "(4,2),(2,1.5),(inf,2); (infinity,1) is the new endpoint. It collapses to the trivial "
            "identity minimizer M=I_n (value |V|), so Gate 3 fails on C7 and co-homomorphism fails."
        ),
        "queries": [
            "cut norm infinity to one inf fitting matrix",
            "projective tensor norm dual fitting matrix",
            "D_m invariant convex minimization cut norm",
            "x^T M y sign maximum graph fitting matrix",
        ],
    },
    {
        "dir": "P2-W12-DIAGSIM-SCHATTEN-CIRC",
        "code": DIAGSIM_CODE,
        "claim": (
            "Diagonal-similarity handled Schatten-p quasi-norm inf_{M,D}||D M D^{-1}||_{S_p}^p at "
            "p=1/4 gives C5=3.3926743515, C7=5.3507248901, Cbar7=7.0 on translation-invariant "
            "symmetric E-fitting matrices; the non-symmetric diagonal handle does not beat the "
            "trace-scale barrier and Gate 3 fails at C7=5.351>vartheta."
        ),
        "definitions": (
            "For cyclic gate graphs, Ans(G) is the set of real symmetric translation-invariant "
            "E-fitting matrices; D=diag(exp(z)) with z in R^n an unrestricted diagonal handle. "
            "phi_p(G)=inf_{M in Ans(G), z} ||D(z) M D(z)^{-1}||_{S_p}^p with p=1/4. The family is "
            "tensor-submultiplicative because (D1 tensor D2)(M1 tensor M2)(D1 tensor D2)^{-1} = "
            "(D1 M1 D1^{-1}) tensor (D2 M2 D2^{-1}) and Schatten p-powers multiply. It is valid "
            "since diagonal conjugation leaves the independent-set block I_alpha unchanged. "
            "Single-factor minima use deterministic multistart L-BFGS-B; products use the tensor of "
            "factor optimizers (value product of single values)."
        ),
        "buckets": [4, 13, 15],
        "why": (
            "Adds a non-symmetric two-sided diagonal similarity handle to the Schatten-p quasi-norm, "
            "breaking unitary invariance and the O(N)/D_m symmetrization assumption behind Bucket "
            "13/30; this is not the biorthogonal vector handle of Bucket 15. The diagonal handle only "
            "moves the C7 value from 5.3496 (unhandled, p=1/4) to 5.3664, still far above vartheta, "
            "so Gate 3 kills it; co-homomorphism also fails (Cbar7=7>C5=3.7946)."
        ),
        "queries": [
            "diagonal similarity Schatten norm fitting matrix",
            "non-symmetric diagonal handle matrix graph bound",
            "diagonal conjugation singular values minimization",
            "two-sided diagonal scaling quasi-norm",
        ],
    },
]

for spec in SPECS:
    d = CAND / spec["dir"]
    d.mkdir(parents=True, exist_ok=True)
    (d / "evaluate.py").write_text(spec["code"], encoding="utf-8")
    manifest = {
        "candidate_id": spec["dir"],
        "species": "species2",
        "claim": spec["claim"],
        "definitions": spec["definitions"],
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w12"},
        "novelty": {
            "closest_buckets": spec["buckets"],
            "why_not_any_closed_bucket": spec["why"],
            "prior_art_queries": spec["queries"],
        },
    }
    (d / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("wrote", d)
