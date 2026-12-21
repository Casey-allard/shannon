#!/usr/bin/env python3
"""Explore generalized polynomial Lagrangians: quadratic tilt + triangle monomials."""
from __future__ import annotations
import sys, os, math, time
import numpy as np

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl


def tri_grad(A, x):
    D = x[:, None]
    AD = A * x[None, :]
    ADA = AD @ A
    # T = 1/6 trace(AD AD AD)
    B = AD @ AD @ AD
    T = np.trace(B) / 6.0
    M = AD @ AD @ A
    g = 0.5 * np.diag(M)
    return T, g


def max_poly(r, lam, A, n_starts=48, iters=3000, seed=1):
    """max_{x in Delta} x^T(r A_G + A_bar)x + 2 lam (T_G + T_bar), G adjacency A."""
    n = A.shape[0]
    Af = A.astype(float)
    Ab = gl.complement(A).astype(float)
    Q = r * Af + Ab
    rng = np.random.default_rng(seed)
    starts = [np.ones(n) / n]
    for i in range(n):
        e = np.zeros(n); e[i] = 1.0; starts.append(e)
    for _ in range(n_starts):
        starts.append(rng.dirichlet(np.ones(n)))
    # Lipschitz bound rough: 2*largest eig Q + 2 lam * bound
    L = 2.0 * float(np.linalg.eigvalsh(Q)[-1]) + 0.5
    best = -1e9; bestx = None
    for x in starts:
        x = x.copy()
        for it in range(iters):
            T1, g1 = tri_grad(Af, x)
            T2, g2 = tri_grad(Ab, x)
            grad = 2 * (Q @ x) + 2 * lam * (g1 + g2)
            # projected gradient ascent
            y = x + grad / L
            # project simplex
            u = np.sort(y)[::-1]
            css = np.cumsum(u)
            rho = np.nonzero(u * np.arange(1, n + 1) > (css - 1))[0][-1]
            theta = (css[rho] - 1) / (rho + 1)
            xn = np.maximum(y - theta, 0)
            if np.max(np.abs(xn - x)) < 1e-13:
                x = xn; break
            x = xn
        T1, _ = tri_grad(Af, x); T2, _ = tri_grad(Ab, x)
        val = float(x @ (Q @ x) + 2 * lam * (T1 + T2))
        if val > best:
            best, bestx = val, x.copy()
    return best, bestx


if __name__ == "__main__":
    G = gl.gate_graphs()
    for lam in (0.1, 0.3, 1.0):
        print(f"\n=== lambda={lam} ===")
        for k in ["Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"]:
            A = G[k] if k in G else None
            if A is None:
                if k == "P3": A = gl.path(3)
                elif k == "C4": A = gl.cycle(4)
                elif k == "P6": A = gl.path(6)
                elif k == "C9": A = gl.cycle(9)
                elif k == "Pet": A = gl.petersen()
            F, x = max_poly(3.0 / 7.0, lam, A, n_starts=24, iters=1500, seed=4)
            phi = 1.0 / (1.0 - F) if F < 1 else float("inf")
            print(f"{k:12s} F={F:.8f} phi={phi:.8f}", flush=True)
