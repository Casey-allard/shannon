#!/usr/bin/env python3
"""Compute P3, C4, P6, C9, Pet for the asymmetric-norm candidate families.

Ansatz: real symmetric E-fitting matrices invariant under the natural automorphism group:
- cycles C_n: D_n invariant -> M = I + a A(C_n)
- paths P_n: reversal invariant -> edge orbit parameters
- Petersen: Aut edge-transitive -> M = I + a A(Pet)
"""
from __future__ import annotations

import math
import numpy as np
from scipy.optimize import minimize

P = 0.25
W_P = 0.5


def cycle_adj(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def petersen_adj():
    A = np.zeros((10, 10))
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = 1
        A[i, 5 + i] = A[5 + i, i] = 1
    return A


def path_mat(n, params):
    M = np.eye(n)
    if n == 3:
        a = params[0]
        M[0, 1] = M[1, 0] = a
        M[1, 2] = M[2, 1] = a
    elif n == 6:
        a, b, c = params
        for (u, v, w) in ((0, 1, a), (1, 2, b), (2, 3, c), (3, 4, b), (4, 5, a)):
            M[u, v] = M[v, u] = w
    return M


def eigval(x, p=P):
    lam = np.linalg.eigvalsh(x)
    return float(np.sum(np.abs(lam) ** p))


def weakval(x, p=W_P):
    s = np.sort(np.abs(np.linalg.eigvalsh(x)))[::-1]
    k = np.arange(1, len(s) + 1)
    return float(np.max(k * s ** p))


def cutval(M, X):
    return float(np.max(np.sum(np.abs(X @ M), axis=1)))


def opt_1d(fun, lo=-2.0, hi=2.0, npts=4001):
    grid = np.linspace(lo, hi, npts)
    vals = np.array([fun(float(a)) for a in grid])
    j = int(np.argmin(vals))
    r = minimize(lambda z: fun(float(z[0])), [grid[j]], method="Nelder-Mead",
                 options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 5000})
    if float(r.fun) < vals[j]:
        return float(r.fun), float(r.x[0])
    return float(vals[j]), float(grid[j])


def opt_multi(fun, npar, starts):
    best = (1e9, None)
    for x0 in starts:
        r = minimize(fun, np.array(x0, dtype=float), method="Nelder-Mead",
                     options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 8000})
        if float(r.fun) < best[0]:
            best = (float(r.fun), r.x.copy())
    return best


def diag_obj(x, npar, matfun, n):
    params = x[:npar]
    z = x[npar:]
    M = matfun(params)
    d = np.exp(np.clip(z, -4.0, 4.0))
    A = (d[:, None] * M) / d[None, :]
    s = np.linalg.svd(A, compute_uv=False)
    return float(np.sum(s ** P))


def opt_diag(npar, matfun, n, init):
    best = (1e9, None)
    starts = [[0.0] * n, [0.2 * (-1.0) ** i for i in range(n)], [0.5 * (-1.0) ** i for i in range(n)]]
    for zpat in starts:
        x0 = np.array(list(init) + zpat, dtype=float)
        r = minimize(lambda x: diag_obj(x, npar, matfun, n), x0, method="L-BFGS-B",
                     options={"maxiter": 800, "ftol": 1e-12})
        if float(r.fun) < best[0]:
            best = (float(r.fun), r.x.copy())
    return best


# Sign matrices
Xs = {n: np.array([[1.0 if (b >> i) & 1 else -1.0 for i in range(n)] for b in range(1 << n)])
      for n in (3, 4, 6)}

for nm, n in (("P3", 3), ("C4", 4), ("P6", 6), ("C9", 9)):
    print(f"=== {nm} ===")
    if nm.startswith("C"):
        A = cycle_adj(n)
        mat = lambda a, n=n, A=A: np.eye(n) + a[0] * A if isinstance(a, np.ndarray) else np.eye(n) + a * A
        e = opt_1d(lambda a: eigval(np.eye(n) + a * A))[0]
        w = opt_1d(lambda a: weakval(np.eye(n) + a * A))[0]
        X = Xs.get(n)
        c = None
        if X is not None:
            c = opt_1d(lambda a: cutval(np.eye(n) + a * A, X), -1.5, 1.5, 601)[0]
        dg = opt_diag(1, lambda p: np.eye(n) + p[0] * A, n, [0.0])[0]
    else:
        npar = 1 if n == 3 else 3
        mf = lambda p, n=n: path_mat(n, p)
        starts_p3 = [[0.0], [1.0], [-1.0]]
        starts_p6 = [[0.0] * 3]
        if n == 6:
            for a in (-0.5, 0.0, 0.5):
                for b in (-0.5, 0.0, 0.5):
                    for cc in (-0.5, 0.0, 0.5):
                        starts_p6.append([a, b, cc])
        starts = starts_p3 if n == 3 else starts_p6
        e = opt_multi(lambda p: eigval(mf(p)), npar, starts)[0]
        w = opt_multi(lambda p: weakval(mf(p)), npar, starts)[0]
        X = Xs.get(n)
        c = opt_multi(lambda p: cutval(mf(p), X), npar, starts)[0] if X is not None else None
        dg = opt_diag(npar, mf, n, [0.0] * npar)[0]
    print(f"  eig_p25={e:.10f}  weak_p5={w:.10f}  cut={c}  diagsim_p25={dg:.10f}")

print("=== Pet ===")
A = petersen_adj()
e = opt_1d(lambda a: eigval(np.eye(10) + a * A))[0]
w = opt_1d(lambda a: weakval(np.eye(10) + a * A))[0]
Xp = np.array([[1.0 if (b >> i) & 1 else -1.0 for i in range(10)] for b in range(1024)])
c = opt_1d(lambda a: cutval(np.eye(10) + a * A, Xp), -1.5, 1.5, 301)[0]
dg = opt_diag(1, lambda p: np.eye(10) + p[0] * A, 10, [0.0])[0]
print(f"  eig_p25={e:.10f}  weak_p5={w:.10f}  cut={c}  diagsim_p25={dg:.10f}")

print("=== HYPERBOLIC psi_RS ===")
# C4: theta=2; C9: theta(C9); P3: n/(max lambda_max over real nonnegative spectrum)=3/2
cos9 = math.cos(math.pi / 9.0)
theta9 = 9.0 * cos9 / (1.0 + cos9)
print("P3=1.5 C4=2 P6=3 C9=", theta9, "Pet=4")
