#!/usr/bin/env python3
"""Generalized polynomial F_lambda(G)=max_Delta [r x^T A_G x + x^T A_bar x + 2 lambda T_G(x)],
with r=3/7, triangles T_G only. Vectorized projected gradient ascent."""
from __future__ import annotations
import sys, os, time, math
import numpy as np

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl


def triangles_list(A):
    n = A.shape[0]
    out = []
    for i in range(n):
        ni = np.nonzero(A[i])[0]
        for j in ni:
            if j <= i:
                continue
            for k in ni:
                if k <= j:
                    continue
                if A[j, k]:
                    out.append((i, j, k))
    return np.array(out, dtype=int)


def proj_batch(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def max_poly_batch(A, r, lam, n_starts=64, iters=5000, seed=3):
    n = A.shape[0]
    Af = A.astype(float)
    Ab = gl.complement(A).astype(float)
    Q = r * Af + Ab
    tri = triangles_list(A)
    m = tri.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(min(n, 8)):
        e = np.zeros(n); e[i] = 1.0; cols.append(e)
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:n_starts], axis=1)
    L = 2.0 * float(np.linalg.eigvalsh(Q)[-1]) + 1.0
    if m > 0:
        # crude gradient bound for triangles
        L += 2.0 * lam * max(1.0, float(np.max(Af.sum(axis=1)) ** 2)) * 0.5
    prev = None
    for it in range(iters):
        G = 2.0 * (Q @ X)
        if m > 0:
            i, j, k = tri[:, 0], tri[:, 1], tri[:, 2]
            xi, xj, xk = X[i], X[j], X[k]
            # grad_i += 2 lam xj xk etc
            gi = np.zeros_like(X); gj = np.zeros_like(X); gk = np.zeros_like(X)
            np.add.at(gi, i, xj * xk)
            np.add.at(gj, j, xi * xk)
            np.add.at(gk, k, xi * xj)
            G = G + 2.0 * lam * (gi + gj + gk)
        Xn = proj_batch(X + G / L)
        if it % 100 == 0:
            if prev is not None and np.max(np.abs(Xn - X)) < 1e-13:
                X = Xn
                break
            prev = X.copy()
        X = Xn
    # evaluate final
    T = np.zeros(X.shape[1])
    if m > 0:
        T = np.sum(X[tri[:, 0]] * X[tri[:, 1]] * X[tri[:, 2]], axis=0)
    vals = np.einsum("ij,ij->j", X, Q @ X) + 2.0 * lam * T
    idx = int(np.argmax(vals))
    return float(vals[idx]), X[:, idx], T[idx]


if __name__ == "__main__":
    G = gl.gate_graphs()
    G.update({"P3": gl.path(3), "C4": gl.cycle(4), "P6": gl.path(6), "C9": gl.cycle(9), "Pet": gl.petersen()})
    r = 3.0 / 7.0
    for lam in (0.02, 0.05, 0.1, 0.2):
        print(f"\n=== lambda={lam} ===")
        vals = {}
        for k, A in G.items():
            if triangles_list(A).shape[0] == 0:
                # evaluate quadratic optimum via q solver? just use our previous exact values
                continue
            t0 = time.time()
            F, x, T = max_poly_batch(A, r, lam, n_starts=48, iters=3000, seed=4)
            vals[k] = (F, T, time.time() - t0)
            print(f"{k:12s} F={F:.12f} phi={1/(1-F):.12f} T={T:.6f} time={time.time()-t0:.1f}s", flush=True)
