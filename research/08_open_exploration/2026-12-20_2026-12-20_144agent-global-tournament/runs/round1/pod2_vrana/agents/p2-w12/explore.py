#!/usr/bin/env python3
"""Exploration of non-self-dual norm families on E-fitting matrices of C5,C7,Cbar7.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error explore.py
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.optimize import minimize

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import graphlib as gl  # noqa: E402

G = gl.gate_graphs()


def fitting_cycle(M):
    n = M.shape[0]
    return np.allclose(np.diag(M), 1.0) and np.allclose(M[(~G_cycle(n)) & ~np.eye(n, dtype=bool)], 0.0)


def cycle_adj(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def cbar_adj(n):
    return np.ones((n, n)) - np.eye(n) - cycle_adj(n)


def cut_norm(M):
    """||M||_{infty -> 1} = max_{x in {+1,-1}^n} ||M x||_1 (real M)."""
    n = M.shape[0]
    best = 0.0
    for bits in range(1 << n):
        x = np.array([1.0 if (bits >> i) & 1 else -1.0 for i in range(n)])
        v = float(np.sum(np.abs(M @ x)))
        if v > best:
            best = v
    return best


print("=== 1. cut norm ||M||_{infty->1} on D_m-circulant E-fitting matrices ===")
# C5: M = I + a A
for n in (5, 7):
    A = cycle_adj(n)
    xs = [np.array([1.0 if (b >> i) & 1 else -1.0 for i in range(n)]) for b in range(1 << n)]
    def f(a):
        M = np.eye(n) + a[0] * A
        return max(float(np.sum(np.abs(M @ x))) for x in xs)
    res = minimize(f, [0.0], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-10, "maxiter": 5000})
    # grid search to confirm
    grid = np.linspace(-2, 2, 4001)
    vals = [f([a]) for a in grid]
    j = int(np.argmin(vals))
    print(f"C{n}: grid a={grid[j]:.6f} value={vals[j]:.8f}; NM a={res.x[0]:.8f} value={res.fun:.8f}")
    for a in (0.0, -0.25, -0.5, grid[j]):
        M = np.eye(n) + a * A
        print(f"   a={a:+.6f} cut={cut_norm(M):.8f}")

# Cbar7: M = I + a A2 + b A3
n = 7
A2 = np.zeros((n, n)); A3 = np.zeros((n, n))
for i in range(n):
    A2[i, (i + 2) % n] = 1; A2[i, (i - 2) % n] = 1
    A3[i, (i + 3) % n] = 1; A3[i, (i - 3) % n] = 1
xs = [np.array([1.0 if (b >> i) & 1 else -1.0 for i in range(n)]) for b in range(1 << n)]
def fcbar(ab):
    M = np.eye(n) + ab[0] * A2 + ab[1] * A3
    return max(float(np.sum(np.abs(M @ x))) for x in xs)
best = (1e9, None)
for a in np.linspace(-1.5, 1.5, 121):
    for b in np.linspace(-1.5, 1.5, 121):
        v = fcbar((a, b))
        if v < best[0]:
            best = (v, (a, b))
res = minimize(fcbar, list(best[1]), method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-10, "maxiter": 10000})
print(f"Cbar7: grid {best[1]} value={best[0]:.8f}; NM {res.x} value={res.fun:.8f}")

print("\n=== 2. eigenvalue-Schatten quasi-norm sum |lambda_i(M)|^p on circulant E-fitting M ===")
def eig_schatten(M, p):
    ev = np.linalg.eigvals(M)
    return float(np.sum(np.abs(ev) ** p))

for n in (5, 7):
    A = cycle_adj(n)
    for p in (0.1, 0.25, 0.35, 0.5, 0.75, 1.0):
        # real symmetric a
        grid = np.linspace(-2, 2, 4001)
        vals = [eig_schatten(np.eye(n) + a * A, p) for a in grid]
        j = int(np.argmin(vals))
        print(f"C{n} sym eig-S_{p}^p: min={vals[j]:.6f} at a={grid[j]:.4f}")
    # complex circulant with directed edge weights a (i->i+1), b (i->i-1)
    def fcomp(ab, p, n=n):
        a, b = ab[0] + 1j * ab[1], ab[2] + 1j * ab[3]
        M = np.eye(n, dtype=complex)
        for i in range(n):
            M[i, (i + 1) % n] = a
            M[i, (i - 1) % n] = b
        return eig_schatten(M, p)
    rng = np.random.default_rng(0)
    for p in (0.1, 0.25, 0.35, 0.5):
        bestv = 1e9; bestx = None
        for trial in range(20):
            x0 = rng.normal(0, 0.5, 4) if trial else np.zeros(4)
            r = minimize(lambda z: fcomp(z, p), x0, method="Nelder-Mead",
                         options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 4000})
            if r.fun < bestv:
                bestv, bestx = r.fun, r.x
        print(f"C{n} complex-circulant eig-S_{p}^p: min={bestv:.6f} at a={bestx[0]:+.3f}{bestx[1]:+.3f}i b={bestx[2]:+.3f}{bestx[3]:+.3f}i")

print("\n=== 3. diagonal-similarity optimized Schatten-p quasi-norm ===")
for n in (5, 7):
    A = cycle_adj(n)
    for p in (0.25, 0.35, 0.5, 0.75):
        def f(z, p=p, n=n):
            d = np.exp(z[:n])
            M = np.diag(d) @ (np.eye(n) + z[n] * A) @ np.diag(1.0 / d)
            s = np.linalg.svd(M, compute_uv=False)
            return float(np.sum(s ** p))
        bestv = 1e9; bestx = None
        rng = np.random.default_rng(1)
        for trial in range(30):
            x0 = rng.normal(0, 0.3, n + 1)
            r = minimize(f, x0, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-7, "maxiter": 5000})
            if r.fun < bestv:
                bestv, bestx = r.fun, r.x
        print(f"C{n} diag-sim S_{p}^p: min={bestv:.6f} a={bestx[n]:+.4f}")
