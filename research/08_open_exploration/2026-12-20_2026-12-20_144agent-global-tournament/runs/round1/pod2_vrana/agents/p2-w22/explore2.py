#!/usr/bin/env python3
"""Exploration 2: asymmetric quadratic Lagrangian F_{r}(G)=max_{x in Delta} x^T (r A_G + A_barG) x
and generalized clique-polynomial Lagrangians."""
from __future__ import annotations
import sys, os, json, math
import numpy as np

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl


def replicator_max(Q: np.ndarray, n_starts: int = 80, iters: int = 400, seed: int = 0) -> tuple[float, np.ndarray]:
    """Multi-start replicator dynamics for max_{x in Delta} x^T Q x, Q>=0 symmetric."""
    n = Q.shape[0]
    rng = np.random.default_rng(seed)
    best_val = -1.0
    best_x = None
    starts = []
    starts.append(np.ones(n) / n)
    for i in range(n):
        e = np.zeros(n); e[i] = 1.0
        starts.append(e)
    # random dirichlet starts
    for _ in range(n_starts):
        starts.append(rng.dirichlet(np.ones(n)))
    # supports on random subsets
    for _ in range(n_starts // 2):
        k = rng.integers(2, min(n, 8) + 1)
        idx = rng.choice(n, size=k, replace=False)
        v = np.zeros(n); v[idx] = 1.0 / k
        starts.append(v)
    for x in starts:
        x = x.astype(float).copy()
        for _ in range(iters):
            y = Q @ x
            z = x * y
            s = z.sum()
            if s <= 1e-300:
                break
            x_new = z / s
            if np.max(np.abs(x_new - x)) < 1e-14:
                x = x_new
                break
            x = x_new
        val = float(x @ (Q @ x))
        if val > best_val + 1e-15:
            best_val, best_x = val, x.copy()
    return best_val, best_x


def main():
    G = gl.gate_graphs()
    names = list(G.keys())
    # r values to scan
    rs = [0.0, 0.1, 0.2, 0.3, 0.35, 0.38, 0.4, 0.42, 0.45, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0]
    base = {}
    for k, A in G.items():
        AB = gl.complement(A).astype(float)
        base[k] = (A.astype(float), AB)
    print("r        " + " ".join(f"{k:>10s}" for k in names))
    for r in rs:
        vals = []
        for k in names:
            A, AB = base[k]
            Q = r * A + AB
            v, x = replicator_max(Q, n_starts=40, iters=300, seed=1)
            vals.append(v)
        print(f"{r:7.3f}  " + " ".join(f"{v:10.6f}" for v in vals), flush=True)


if __name__ == "__main__":
    main()
