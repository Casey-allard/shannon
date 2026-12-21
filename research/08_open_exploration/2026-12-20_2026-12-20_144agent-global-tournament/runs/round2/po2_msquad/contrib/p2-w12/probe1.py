#!/usr/bin/env python3
"""p2-w12 Round-2 probe: matrix inequalities and small-graph counterexample search
for q_t(G)=min_{x in Delta} x^T M_t(G) x, M_t(G)=I+t A_G, t=4/7.
"""
from __future__ import annotations
import itertools, json, math
import numpy as np
from scipy.optimize import minimize

T = 4.0 / 7.0


def M_of(A):
    return np.eye(A.shape[0]) + T * A.astype(float)


def strong(A, B):
    n, m = A.shape
    K = np.kron(A.astype(bool) | np.eye(n, dtype=bool), B.astype(bool) | np.eye(m, dtype=bool))
    np.fill_diagonal(K, False)
    return K.astype(int)


def proj_simplex_batch(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_min(M, n_starts=96, iters=4000, seed=1):
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n); v[i] = 1.0; cols.append(v)
    # uniform on every subset (for n<=12)
    if n <= 12:
        for mask in range(1, 1 << n):
            v = np.array([1.0 if (mask >> i) & 1 else 0.0 for i in range(n)])
            cols.append(v / v.sum())
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:max(n_starts, len(cols))], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-9
    for it in range(iters):
        X = proj_simplex_batch(X - (M @ X) / L)
    vals = np.einsum("ij,ij->j", X, M @ X)
    j = int(np.argmin(vals))
    return float(vals[j]), X[:, j]


# 1) test the marginalization inequality E(x) >= E_G(r) E_H(c) on random data
rng = np.random.default_rng(0)
worst = 1e9; worst_case = None
for trial in range(2000):
    n = int(rng.integers(2, 6)); m = int(rng.integers(2, 6))
    A = (rng.random((n, n)) < 0.5); A = np.triu(A, 1); A = A + A.T
    B = (rng.random((m, m)) < 0.5); B = np.triu(B, 1); B = B + B.T
    A = A.astype(int); B = B.astype(int)
    x = rng.dirichlet(np.ones(n * m)).reshape(n, m)
    MG = M_of(A); MH = M_of(B)
    Ntot = np.kron(A + np.eye(n), B + np.eye(m))
    E = x.size  # placeholder
    xf = x.reshape(-1)
    MGH = (1 - T) * np.eye(n * m) + T * np.kron(A + np.eye(n), B + np.eye(m))
    E = float(xf @ MGH @ xf)
    r = x.sum(axis=1); c = x.sum(axis=0)
    EG = float(r @ MG @ r); EH = float(c @ MH @ c)
    ratio = E / (EG * EH)
    if ratio < worst:
        worst = ratio; worst_case = (n, m, E, EG, EH)
print("min E(x)/(E_G(r)E_H(c)) over 2000 random tests:", worst, worst_case, flush=True)

# 2) small-graph pair counterexample search: all labeled graphs n<=4, random n=5
def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        A = np.zeros((n, n), dtype=int)
        for k, (i, j) in enumerate(pairs):
            if (mask >> k) & 1:
                A[i, j] = A[j, i] = 1
        yield A


def graphs_n(n, max_count=None, seed=0):
    if n <= 4:
        return list(all_graphs(n))
    rng2 = np.random.default_rng(seed)
    out = []
    for _ in range(max_count or 200):
        A = (rng2.random((n, n)) < rng2.uniform(0.1, 0.9)); A = np.triu(A, 1); A = A + A.T
        out.append(A.astype(int))
    return out

worst_ratio = 1e9; worst_pair = None
for n, gs in ((2, graphs_n(2)), (3, graphs_n(3)), (4, graphs_n(4, max_count=14, seed=7))):
    GS = []
    for A in gs:
        q, _ = q_min(M_of(A), n_starts=24, iters=800, seed=1)
        GS.append((A, q))
    for i, (A, qA) in enumerate(GS):
        for j, (B, qB) in enumerate(GS):
            qAB, _ = q_min(M_of(strong(A, B)), n_starts=24, iters=800, seed=1)
            ratio = qAB / (qA * qB)
            if ratio < worst_ratio:
                worst_ratio = ratio; worst_pair = (n, i, j, qA, qB, qAB)
    print(f"n={n}: graphs={len(GS)} worst ratio so far {worst_ratio:.6f}", worst_pair, flush=True)

print("FINAL worst ratio", worst_ratio, worst_pair)
