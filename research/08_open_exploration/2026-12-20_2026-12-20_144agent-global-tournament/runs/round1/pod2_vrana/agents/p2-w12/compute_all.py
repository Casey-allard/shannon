#!/usr/bin/env python3
"""Compute exact single-factor values for the asymmetric/translation-invariant norm families.

All matrices below are real symmetric translation-invariant E-fitting matrices on the cyclic
gate graphs (M_ii=1, M_ij=0 on non-edges, constant on translation orbits).
"""
from __future__ import annotations

import math
import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def cycle_adj(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def cycle_mat(n, a):
    return np.eye(n) + a * cycle_adj(n)


def cbar7_mat(a, b):
    n = 7
    M = np.eye(n)
    for i in range(n):
        M[i, (i + 2) % n] += a
        M[i, (i - 2) % n] += a
        M[i, (i + 3) % n] += b
        M[i, (i - 3) % n] += b
    return M


X5 = np.array([[1.0 if (bits >> i) & 1 else -1.0 for i in range(5)] for bits in range(32)])
X7 = np.array([[1.0 if (bits >> i) & 1 else -1.0 for i in range(7)] for bits in range(128)])


def cut_val(M, X):
    return float(np.max(np.sum(np.abs(X @ M), axis=1)))


# ---------------- norm families on symmetric real matrices ----------------
def eig_p(M, p):
    lam = np.linalg.eigvalsh(M)
    return float(np.sum(np.abs(lam) ** p))


def weak_p(M, p):
    s = np.sort(np.abs(np.linalg.eigvalsh(M)))[::-1]
    k = np.arange(1, len(s) + 1)
    return float(np.max(k * s ** p))


def diagsim_p(a_params, z, n, p, kind):
    if kind == "C":
        M = cycle_mat(n, a_params[0])
    else:
        M = cbar7_mat(a_params[0], a_params[1])
    d = np.exp(np.clip(z, -4.0, 4.0))
    D = np.diag(d)
    A = D @ M @ D
    # D M D^{-1} => entries * d_i/d_j ; use explicit
    A = (d[:, None] * M) / d[None, :]
    s = np.linalg.svd(A, compute_uv=False)
    return float(np.sum(s ** p))


def opt_1d(fun, lo=-2.0, hi=2.0, npts=8001):
    grid = np.linspace(lo, hi, npts)
    vals = np.array([fun(float(a)) for a in grid])
    j = int(np.argmin(vals))
    r = minimize(lambda z: fun(float(z[0])), [grid[j]], method="Nelder-Mead",
                 options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 5000})
    a = float(r.x[0])
    v = float(r.fun)
    if v > vals[j]:
        a, v = float(grid[j]), float(vals[j])
    return v, a


def opt_2d(fun, lo=-1.8, hi=1.8, npts=241):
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
    return best[0], best[1]


def eig_fun_c5(a, p):
    return eig_p(cycle_mat(5, a), p)


def eig_fun_c7(a, p):
    return eig_p(cycle_mat(7, a), p)


def eig_fun_cbar7(a, b, p):
    return eig_p(cbar7_mat(a, b), p)


def weak_fun_c5(a, p):
    return weak_p(cycle_mat(5, a), p)


def weak_fun_c7(a, p):
    return weak_p(cycle_mat(7, a), p)


def weak_fun_cbar7(a, b, p):
    return weak_p(cbar7_mat(a, b), p)


def cut_fun_c5(a):
    return cut_val(cycle_mat(5, a), X5)


def cut_fun_c7(a):
    return cut_val(cycle_mat(7, a), X7)


def cut_fun_cbar7(a, b):
    return cut_val(cbar7_mat(a, b), X7)


print("vartheta(C7) =", repr(VARTHETA), "sqrt5 =", repr(SQRT5))

print("\n=== EIGSCHATTEN p=0.25 ===")
o = {}
o["C5"] = opt_1d(lambda a: eig_fun_c5(a, 0.25))
o["C7"] = opt_1d(lambda a: eig_fun_c7(a, 0.25))
o["Cbar7"] = opt_2d(lambda a, b: eig_fun_cbar7(a, b, 0.25))
for k, v in o.items():
    print(k, v)
print("tensor C5^2", o["C5"][0] ** 2, "C7^2", o["C7"][0] ** 2, "C7xCbar7", o["C7"][0] * o["Cbar7"][0])

print("\n=== WEAKSCHATTEN p=0.5 ===")
o2 = {}
o2["C5"] = opt_1d(lambda a: weak_fun_c5(a, 0.5))
o2["C7"] = opt_1d(lambda a: weak_fun_c7(a, 0.5))
o2["Cbar7"] = opt_2d(lambda a, b: weak_fun_cbar7(a, b, 0.5))
for k, v in o2.items():
    print(k, v)
# tensor values for weak Schatten (symmetric -> eigenvalues multiply; singular values = abs eig)
M5 = cycle_mat(5, o2["C5"][1]); M7 = cycle_mat(7, o2["C7"][1]); Mb = cbar7_mat(*o2["Cbar7"][1])
print("weak tensor C5^2", weak_p(np.kron(M5, M5), 0.5), "vs", o2["C5"][0] ** 2)
print("weak tensor C7^2", weak_p(np.kron(M7, M7), 0.5), "vs", o2["C7"][0] ** 2)
print("weak tensor C7xCbar7", weak_p(np.kron(M7, Mb), 0.5), "vs", o2["C7"][0] * o2["Cbar7"][0])
# explicit 2x2 digest witness p=1
A = np.diag([1.0, 0.6])
print("weak p=1 diag witness: nu(A)=", weak_p(A, 1.0), "nu(AxA)=", weak_p(np.kron(A, A), 1.0),
      "ratio=", weak_p(np.kron(A, A), 1.0) / weak_p(A, 1.0) ** 2)

print("\n=== CUTNORM (infty->1) ===")
o3 = {}
o3["C5"] = opt_1d(cut_fun_c5, -1.5, 1.5, 601)
o3["C7"] = opt_1d(cut_fun_c7, -1.5, 1.5, 601)
o3["Cbar7"] = opt_2d(cut_fun_cbar7, -1.2, 1.2, 49)
for k, v in o3.items():
    print(k, v)

print("\n=== EIGSCHATTEN p=0.5 ===")
o4 = {}
o4["C5"] = opt_1d(lambda a: eig_fun_c5(a, 0.5))
o4["C7"] = opt_1d(lambda a: eig_fun_c7(a, 0.5))
o4["Cbar7"] = opt_2d(lambda a, b: eig_fun_cbar7(a, b, 0.5))
for k, v in o4.items():
    print(k, v)

print("\n=== DIAGSIM SCHATTEN p=0.25 ===")
o5 = {}
for nm, n, kind, init in (("C5", 5, "C", [0.618]), ("C7", 7, "C", [0.555]),
                           ("Cbar7", 7, "B", [0.0, 0.0])):
    # starts: z=0 plus deterministic alternating patterns
    starts = []
    for scale in (0.0, 0.2, 0.5):
        starts.append([init[0], scale, -scale] if False else None)
    best = (1e9, None)
    param0 = init
    for zpat in ([0.0] * n, [0.2 * (-1.0) ** i for i in range(n)], [0.5 * (-1.0) ** i for i in range(n)]):
        x0 = np.array(list(param0) + zpat, dtype=float)
        r = minimize(lambda x: diagsim_p(x[:len(param0)], x[len(param0):], n, 0.25, kind),
                     x0, method="L-BFGS-B", options={"maxiter": 800, "ftol": 1e-12})
        if r.fun < best[0]:
            best = (float(r.fun), r.x)
    o5[nm] = best
    print(nm, best[0], "params", best[1][:len(init)] if nm != "Cbar7" else best[1][:2])

print("\n=== alpha/validity and co-homomorphism checks ===")
print("alpha: Kbar_m=m, C5=2, C7=3, Cbar7=2, C5_sq=5, C7_sq=10, C7xCbar7=7")
print("co-homomorphism chain Cbar7 <= C5 <= C7 requires phi(Cbar7)<=phi(C5)<=phi(C7)")
for name, d in (("eig0.25", o), ("weak0.5", o2), ("cut", o3), ("eig0.5", o4), ("diagsim0.25", o5)):
    c5, c7, cb = d["C5"][0], d["C7"][0], d["Cbar7"][0]
    print(name, "Cbar7<=C5?", cb <= c5 + 1e-9, "C5<=C7?", c5 <= c7 + 1e-9, "vals", cb, c5, c7)
