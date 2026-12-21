#!/usr/bin/env python3
"""Vectorized projected-gradient minimizer for q_t(G)=min_{x in Delta} x^T(I+tA_G)x.
Test gate values and submultiplicativity failures."""
from __future__ import annotations
import sys, os, math, time
import numpy as np

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl


def proj_simplex_batch(Y):
    """Euclidean projection of each column of Y onto the probability simplex."""
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_min_batch(M, n_starts=48, iters=5000, seed=0, extra_starts=None):
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    if extra_starts:
        for v in extra_starts:
            cols.append(np.asarray(v, float))
    for _ in range(n_starts - len(cols)):
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols, axis=1)
    X /= X.sum(axis=0, keepdims=True)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    prev = None
    for it in range(iters):
        Y = X - (M @ X) / L
        Xn = proj_simplex_batch(Y)
        if it % 50 == 0:
            if prev is not None and np.max(np.abs(Xn - X)) < 1e-14:
                X = Xn
                break
            prev = X.copy()
        X = Xn
    vals = np.einsum("ij,ij->j", X, M @ X)
    idx = int(np.argmin(vals))
    return float(vals[idx]), X[:, idx]


def q_min(M, **kw):
    return q_min_batch(M, **kw)


def main():
    G = gl.gate_graphs()
    t = 0.6
    print("=== t=0.6 gate graphs (vectorized) ===")
    res = {}
    t0 = time.time()
    for k, A in G.items():
        n = A.shape[0]
        M = np.eye(n) + t * A.astype(float)
        q, x = q_min(M, n_starts=80, iters=6000, seed=3)
        res[k] = q
        print(f"{k:12s} q={q:.15f} phi={1/q:.15f} t={time.time()-t0:.1f}s", flush=True)
    # print products check
    print("\nproducts:")
    print("C5 sq ratio", (1 / res["C5_sq"]) / (1 / res["C5"]) ** 2)
    print("C7 sq ratio", (1 / res["C7_sq"]) / (1 / res["C7"]) ** 2)
    print("C7xCb7 ratio", (1 / res["C7_x_Cbar7"]) / ((1 / res["C7"]) * (1 / res["Cbar7"])))

    # pairs search
    print("\n=== pair tests ===")
    extra = {
        "P6": gl.path(6),
        "C6": gl.cycle(6),
        "C4": gl.cycle(4),
        "K3": gl.clique_graph(3),
        "Pet": gl.petersen(),
    }
    allG = dict(G)
    allG.update(extra)
    base = {}
    for k, A in allG.items():
        base[k] = q_min(np.eye(A.shape[0]) + t * A.astype(float), n_starts=40, iters=4000, seed=5)[0]
        print(f"q({k})={base[k]:.12f} phi={1/base[k]:.9f}")

    pairs = [
        ("C5", "C7"),
        ("C5", "Cbar7"),
        ("C7", "Cbar7"),
        ("C7", "P6"),
        ("C7", "Pet"),
        ("C5", "Pet"),
        ("Cbar7", "Cbar7"),
        ("Cbar7", "P6"),
        ("C5", "C6"),
        ("C5", "C4"),
        ("C7", "C6"),
        ("C7", "C4"),
        ("Cbar7", "C6"),
        ("Cbar7", "C4"),
        ("P6", "P6"),
        ("Pet", "Pet"),
    ]
    for a, b in pairs:
        A, B = allG[a], allG[b]
        P = gl.strong_product(A, B)
        n = P.shape[0]
        M = np.eye(n) + t * P.astype(float)
        q, x = q_min(M, n_starts=48, iters=5000, seed=7)
        ratio = (base[a] * base[b]) / q  # >1 means q(GxH) < qG qH -> phi(GxH)>phiG phiH failure
        print(f"{a:6s} x {b:6s} n={n:2d} q={q:.12f} qGqH={base[a]*base[b]:.12f} FAILratio={ratio:.6f}", flush=True)


if __name__ == "__main__":
    main()
