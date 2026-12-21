#!/usr/bin/env python3
"""Inspect minimizers of x^T(I+t A)x on simplex for gate graphs at r=0.4 (t=0.6)."""
from __future__ import annotations
import sys, os, math
import numpy as np
from fractions import Fraction

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl


def min_quad_multi(M: np.ndarray, n_starts=120, iters=1500, seed=0):
    """Multi-start projected gradient / replicator for MIN of x^T M x on simplex M>=0."""
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    # For minimizing x^T M x with M - maybe indefinite. Use projected gradient descent with
    # exact simplex projection, step 1/L where L=largest eig of M.
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    def proj_simplex(v):
        u = np.sort(v)[::-1]
        css = np.cumsum(u)
        rho = np.nonzero(u * np.arange(1, len(v)+1) > (css - 1))[0][-1]
        theta = (css[rho] - 1) / (rho + 1)
        return np.maximum(v - theta, 0.0)
    starts = [np.ones(n)/n]
    for _ in range(n_starts):
        starts.append(rng.dirichlet(np.ones(n)))
    # also uniform on random independent sets / subsets
    for _ in range(n_starts):
        k = rng.integers(1, min(n, 10)+1)
        idx = rng.choice(n, size=k, replace=False)
        v = np.zeros(n); v[idx] = 1.0/k
        starts.append(v)
    best_val = 1e9; best_x = None
    for x in starts:
        x = x.copy()
        for it in range(iters):
            g = M @ x
            x_new = proj_simplex(x - g / L)
            if np.max(np.abs(x_new - x)) < 1e-15:
                x = x_new; break
            x = x_new
        val = float(x @ (M @ x))
        if val < best_val - 1e-15:
            best_val, best_x = val, x.copy()
    return best_val, best_x


def main():
    G = gl.gate_graphs()
    t = 0.6
    for k, A in G.items():
        n = A.shape[0]
        M = np.eye(n) + t * A.astype(float)
        val, x = min_quad_multi(M, n_starts=60, iters=3000, seed=2)
        supp = np.nonzero(x > 1e-8)[0]
        print(f"\n=== {k} n={n} m_min={val:.15f} phi={1/val:.15f}")
        print("support:", supp.tolist(), "size", len(supp))
        xs = np.round(x[supp], 6)
        print("x_supp:", xs.tolist())
        # group by values
        vals, counts = np.unique(np.round(x, 8), return_counts=True)
        print("unique values:", list(zip(vals.tolist(), counts.tolist())))


if __name__ == "__main__":
    main()
