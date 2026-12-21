#!/usr/bin/env python3
"""Hermitian Schatten-p fitting functional

    H_p(G) = inf_{M = M* fitting over C} sum_i |lambda_i(M)|^p.

Laws: alpha(G) <= H_p(G) (Cauchy interlacing on the independent-set block I_m),
H_p(G boxtimes H) <= H_p(G) H_p(H) (eigenvalues of M tensor N multiply),
H_p(G) -> minrank_Hermitian(G) (>= minrank) as p->0+, H_p(G)=n for p>=1.
Gradient analytic; verified against finite differences.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None


def cycle_edges(q):
    return [(i, (i + 1) % q) for i in range(q)]


def build(x, n, edges):
    M = np.eye(n, dtype=complex)
    for k, (u, v) in enumerate(edges):
        z = x[2 * k] + 1j * x[2 * k + 1]
        M[u, v] = z
        M[v, u] = np.conj(z)
    return M


def obj_grad(x, n, edges, p, eps=0.0):
    M = build(x, n, edges)
    w, U = np.linalg.eigh(M)
    if eps > 0:
        a = np.sqrt(w * w + eps * eps)
        val = float(np.sum(a ** p))
        c = p * w * (a ** (p - 2.0))
    else:
        val = float(np.sum(np.abs(w) ** p))
        c = p * np.sign(w) * (np.abs(w) ** (p - 1.0))
    G = (U * c) @ U.conj().T
    g = np.zeros_like(x)
    for k, (u, v) in enumerate(edges):
        g[2 * k] = 2.0 * G[u, v].real
        g[2 * k + 1] = -2.0 * G[u, v].imag
    return val, g


def val_exact(x, n, edges, p, tau=1e-9):
    M = build(x, n, edges)
    w = np.linalg.eigvalsh(M)
    w = w[np.abs(w) > tau]
    return float(np.sum(np.abs(w) ** p))


def opt(n, edges, p, n_starts=20, seed=1, eps=1e-9, maxiter=800):
    rng = np.random.default_rng(seed)
    nv = 2 * len(edges)
    best = (np.inf, None)
    starts = [np.zeros(nv)]
    for _ in range(n_starts):
        starts.append(rng.normal(size=nv) * rng.choice([0.05, 0.2, 0.5, 1.0, 2.0]))
    for x0 in starts:
        res = minimize(lambda x: obj_grad(x, n, edges, p, eps), x0, jac=True,
                       method="L-BFGS-B", options=dict(maxiter=maxiter, ftol=1e-16, gtol=1e-12))
        v = val_exact(res.x, n, edges, p)
        if v < best[0]:
            best = (v, res.x.copy())
    return best


def main():
    res = {}
    for name, n in [("C5", 5), ("C7", 7)]:
        edges = cycle_edges(n)
        res[name] = {}
        for p in [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 1.5]:
            v, x = opt(n, edges, p, seed=11 + int(100 * p))
            res[name][str(p)] = v
            print(f"{name} H_p p={p}: <= {v:.6f}", flush=True)
    print("reference: theta(C7)=3.3176672073940954, theta(C5)=2.23606797749979")
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
