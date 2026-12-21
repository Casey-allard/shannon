#!/usr/bin/env python3
"""Round-2 PO-2 lead exploration: where can q_t(G boxtimes H) < q_t(G)q_t(H)?"""
from __future__ import annotations
import sys, os, time, math, json
from fractions import Fraction
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..", "..", ".."))
# campaign root is 6 levels up from contrib/p2-w22? use explicit check
SHARED = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..", "round1", "pod2_vrana", "shared"))
sys.path.insert(0, SHARED)
import graphlib as gl


def proj_simplex_batch(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_min_batch(M, n_starts=48, iters=5000, seed=0):
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for _ in range(n_starts - 1):
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols, axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    prev = None
    for it in range(iters):
        Xn = proj_simplex_batch(X - (M @ X) / L)
        if it % 50 == 0:
            if prev is not None and np.max(np.abs(Xn - X)) < 1e-14:
                X = Xn
                break
            prev = X.copy()
        X = Xn
    vals = np.einsum("ij,ij->j", X, M @ X)
    idx = int(np.argmin(vals))
    return float(vals[idx]), X[:, idx]


def q_of(A, t, **kw):
    n = A.shape[0]
    M = np.eye(n) + t * A.astype(float)
    return q_min_batch(M, **kw)


def t_scan():
    G = {"C5": gl.cycle(5), "C7": gl.cycle(7), "Cbar7": gl.complement(gl.cycle(7)),
         "C5_sq": gl.strong_product(gl.cycle(5), gl.cycle(5)),
         "C7_sq": gl.strong_product(gl.cycle(7), gl.cycle(7)),
         "C7_x_Cbar7": gl.strong_product(gl.cycle(7), gl.complement(gl.cycle(7)))}
    print("=== t-scan of product ratios R=q(GxH)/(qG qH); R<1 => FAIL ===")
    for t in [0.55, 0.5714285714285714, 0.6, 0.62, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 1.0]:
        base = {}
        for k in ["C5", "C7", "Cbar7"]:
            base[k] = q_of(G[k], t, n_starts=40, iters=3500, seed=3)[0]
        r5 = q_of(G["C5_sq"], t, n_starts=48, iters=5000, seed=5)[0] / (base["C5"] ** 2)
        r7 = q_of(G["C7_sq"], t, n_starts=48, iters=5000, seed=5)[0] / (base["C7"] ** 2)
        rcross = q_of(G["C7_x_Cbar7"], t, n_starts=48, iters=5000, seed=5)[0] / (base["C7"] * base["Cbar7"])
        print(f"t={t:.6f} qC5={base['C5']:.9f} qC7={base['C7']:.9f} qCbar7={base['Cbar7']:.9f} "
              f"R_C5sq={r5:.8f} R_C7sq={r7:.8f} R_cross={rcross:.8f}", flush=True)


if __name__ == "__main__":
    t_scan()
