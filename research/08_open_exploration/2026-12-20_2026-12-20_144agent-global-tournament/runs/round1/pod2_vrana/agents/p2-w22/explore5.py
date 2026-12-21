#!/usr/bin/env python3
"""q_t on C7^3 (and C7^2) via tensor-structured projected gradient, t=0.6."""
from __future__ import annotations
import sys, os, time, math
import numpy as np

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl


def proj_simplex_batch(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def apply_M(P: np.ndarray, d: int, t: float = 0.6) -> np.ndarray:
    """P shape (7,)*d + (S,). Apply M = (1-t)I + t B^{tensor d}, B=I+A_C7."""
    B = np.eye(7) + gl.cycle(7).astype(float)
    # apply B along each of first d axes
    out = P
    for ax in range(d):
        # move axis ax to front? use tensordot
        out = np.moveaxis(np.tensordot(B, out, axes=([1], [ax])), 0, ax)
    return (1 - t) * P + t * out


def q_min_power(d: int, t=0.6, n_starts=32, iters=6000, seed=0):
    n = 7 ** d
    rng = np.random.default_rng(seed)
    shape = (7,) * d + (-1,)
    cols = [np.ones(n) / n]
    # structured starts: uniform on some sparse patterns
    # random dirichlet
    for _ in range(n_starts - 1):
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols, axis=-1).reshape(shape)
    L = float(t * 3 ** d + (1 - t)) + 1e-9  # max eig of M: B max eig=3
    prev = None
    for it in range(iters):
        G = apply_M(X, d, t)
        Y = X - G / L
        Yf = Y.reshape(n, -1)
        Xf = proj_simplex_batch(Yf)
        X = Xf.reshape(shape)
        if it % 100 == 0:
            if prev is not None and np.max(np.abs(X - prev)) < 1e-14:
                break
            prev = X.copy()
    G = apply_M(X, d, t)
    vals = np.einsum("ij,ij->j", X.reshape(n, -1), G.reshape(n, -1))
    idx = int(np.argmin(vals))
    return float(vals[idx]), X.reshape(n, -1)[:, idx].copy()


if __name__ == "__main__":
    for d in (2, 3):
        t0 = time.time()
        q, x = q_min_power(d, t=0.6, n_starts=24 if d == 3 else 48, iters=5000, seed=11)
        print(f"C7^{d}: q={q:.15f} phi={1/q:.12f} (time {time.time()-t0:.1f}s)", flush=True)
        print("  q(C7)^d =", (31/101) ** d, " phi(C7)^d =", (101/31) ** d)
        supp = np.nonzero(x > 1e-7)[0]
        print("  support size", len(supp), "unique x", np.unique(np.round(x[x > 1e-7], 8)).tolist())
