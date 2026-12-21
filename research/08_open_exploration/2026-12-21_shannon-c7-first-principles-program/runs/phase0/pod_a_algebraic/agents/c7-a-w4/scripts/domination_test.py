#!/usr/bin/env python3
"""Small-graph test of the conjecture F_p(G) >= minrank(G).

For each graph: numerical minrank via alternating projection for rank r=1..n;
then analytic-gradient minimization of sum sigma_i^p over fitting matrices
(thresholded true value). Reports whether any F_p estimate undercuts minrank.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None


def fit_project(M, A):
    n = A.shape[0]
    P = M.copy()
    for i in range(n):
        for j in range(n):
            if i == j:
                P[i, j] = 1.0
            elif A[i, j] == 0:
                P[i, j] = 0.0
    return P


def minrank_num(A, trials=20, seed=1, steps=800):
    n = A.shape[0]
    rng = np.random.default_rng(seed)
    for r in range(1, n + 1):
        best = np.inf
        for t in range(trials):
            X = rng.normal(size=(n, r)) + 1j * rng.normal(size=(n, r))
            Y = rng.normal(size=(n, r)) + 1j * rng.normal(size=(n, r))
            M = X @ Y.conj().T
            for _ in range(steps):
                M = fit_project(M, A)
                U, s, Vh = np.linalg.svd(M, full_matrices=False)
                Mlow = (U[:, :r] * s[:r]) @ Vh[:r, :]
                diff = np.linalg.norm(M - Mlow)
                M = Mlow
                if diff < 1e-13:
                    break
            M = fit_project(M, A)
            s = np.linalg.svd(M, compute_uv=False)
            best = min(best, float(np.sqrt(np.sum(s[r:] ** 2))))
        if best < 1e-6:
            return r
    return n


def allowed_pairs(A):
    n = A.shape[0]
    return [(u, v) for u in range(n) for v in range(n) if u != v and A[u, v] == 1]


def fit_obj(x, A, pairs, p, eps=1e-9):
    n = A.shape[0]
    M = np.eye(n, dtype=complex)
    k = 0
    for (u, v) in pairs:
        M[u, v] = x[2 * k] + 1j * x[2 * k + 1]
        k += 1
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    se = np.sqrt(s * s + eps * eps)
    val = float(np.sum(se ** p))
    w = p * s * (se ** (p - 2.0))
    G = (U * w) @ Vh
    g = np.zeros_like(x)
    k = 0
    for (u, v) in pairs:
        g[2 * k] = G[u, v].real
        g[2 * k + 1] = G[u, v].imag
        k += 1
    return val, g


def Fp_est(A, p, nstarts=8, seed=3, eps=1e-9):
    pairs = allowed_pairs(A)
    rng = np.random.default_rng(seed)
    nv = len(pairs) * 2
    best = np.inf
    for t in range(nstarts + 1):
        x0 = np.zeros(nv) if t == 0 else rng.normal(size=nv) * rng.choice([0.05, 0.3, 1.0])
        res = minimize(lambda x: fit_obj(x, A, pairs, p, eps), x0, jac=True,
                       method="L-BFGS-B", options=dict(maxiter=500, ftol=1e-15, gtol=1e-10))
        n = A.shape[0]
        M = np.eye(n, dtype=complex)
        k = 0
        for (u, v) in pairs:
            M[u, v] = res.x[2 * k] + 1j * res.x[2 * k + 1]
            k += 1
        s = np.linalg.svd(M, compute_uv=False)
        s = s[s > 1e-9]
        best = min(best, float(np.sum(s ** p)))
    return best


def graphs():
    G = {}
    def from_edges(n, edges):
        A = np.zeros((n, n), dtype=int)
        for u, v in edges:
            A[u, v] = A[v, u] = 1
        return A
    G["K3"] = from_edges(3, [(0, 1), (1, 2), (0, 2)])
    G["P3"] = from_edges(3, [(0, 1), (1, 2)])
    G["K4"] = from_edges(4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    G["C4"] = from_edges(4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    G["P4"] = from_edges(4, [(0, 1), (1, 2), (2, 3)])
    G["K4-e"] = from_edges(4, [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)])
    G["K4-P3"] = from_edges(4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)])  # diamond
    G["C5"] = from_edges(5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)])
    G["K23"] = from_edges(5, [(i, j) for i in range(2) for j in range(2, 5)])
    G["W5"] = from_edges(5, [(0, i) for i in range(1, 5)] + [(i, i + 1) for i in range(1, 4)])
    return G


res = {}
for name, A in graphs().items():
    mr = minrank_num(A)
    row = dict(minrank=mr)
    for p in [0.2, 0.5]:
        val = Fp_est(A, p)
        row[str(p)] = val
    res[name] = row
    flag = " <-- COUNTEREXAMPLE" if min(row["0.2"], row["0.5"]) < mr - 1e-6 else ""
    print(f"{name}: minrank={mr}, F_0.2<={row['0.2']:.4f}, F_0.5<={row['0.5']:.4f}{flag}")
if OUT:
    with open(OUT, "w") as f:
        json.dump(res, f, indent=1)
print("DONE")
