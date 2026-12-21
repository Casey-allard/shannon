#!/usr/bin/env python3
"""p2-w12 Round-2 probe 2: KKT-subset global q for small graphs; search product ratios."""
from __future__ import annotations
import itertools, math
import numpy as np
from scipy.optimize import minimize

T = 4.0 / 7.0


def M_of(A):
    n = A.shape[0]
    return np.eye(n) + T * A.astype(float)


def strong(A, B):
    n = A.shape[0]; m = B.shape[0]
    K = np.kron(A.astype(bool) | np.eye(n, dtype=bool), B.astype(bool) | np.eye(m, dtype=bool))
    np.fill_diagonal(K, False)
    return K.astype(int)


def q_kkt(M, tol=1e-9):
    """Exhaustive KKT over simplex supports; returns best stationary value and support."""
    n = M.shape[0]
    best = (1e9, None)
    for mask in range(1, 1 << n):
        S = [i for i in range(n) if (mask >> i) & 1]
        MS = M[np.ix_(S, S)]
        try:
            sol = np.linalg.solve(MS, np.ones(len(S)))
        except np.linalg.LinAlgError:
            continue
        den = float(np.sum(sol))
        if abs(den) < 1e-14:
            continue
        xS = sol / den
        lam = 1.0 / den
        if np.any(xS < -tol):
            continue
        x = np.zeros(n); x[S] = np.maximum(xS, 0.0)
        if x.sum() > 0:
            x = x / x.sum()
        Mx = M @ x
        # KKT: Mx = lam on support, Mx >= lam off support
        if np.max(np.abs(Mx[S] - lam)) > 1e-6:
            continue
        if len(S) < n and np.min(Mx[[i for i in range(n) if i not in S]]) < lam - 1e-6:
            continue
        val = float(x @ M @ x)
        if val < best[0]:
            best = (val, (tuple(S), x))
    return best


def proj_simplex_batch(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_pg(M, n_starts=128, iters=3000, seed=1):
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n); v[i] = 1.0; cols.append(v)
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:n_starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-9
    for _ in range(iters):
        X = proj_simplex_batch(X - (M @ X) / L)
    vals = np.einsum("ij,ij->j", X, M @ X)
    j = int(np.argmin(vals))
    return float(vals[j]), X[:, j]


print("=== KKT exact q on C5,C7,Cbar7 ===")
for nm, n, adj in (
    ("C5", 5, lambda i, j: (i - j) % 5 in (1, 4)),
    ("C7", 7, lambda i, j: (i - j) % 7 in (1, 6)),
    ("Cbar7", 7, lambda i, j: (i - j) % 7 in (2, 3, 4, 5)),
):
    A = np.array([[1 if i != j and adj(i, j) else 0 for j in range(n)] for i in range(n)])
    val, sup = q_kkt(M_of(A))
    print(nm, "q=", val, "phi=", 1 / val, "support=", sup[0], "x=", np.round(sup[1], 5), flush=True)


def unlabeled_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    seen = set(); out = []
    perms = list(itertools.permutations(range(n)))
    for mask in range(1 << len(pairs)):
        A = np.zeros((n, n), dtype=int)
        for k, (i, j) in enumerate(pairs):
            if (mask >> k) & 1:
                A[i, j] = A[j, i] = 1
        # quick canonical via min over permutations of edge bitmask
        best = None
        for p in perms:
            Ap = A[np.ix_(p, p)]
            key = tuple(Ap[np.triu_indices(n, 1)].tolist())
            if best is None or key < best:
                best = key
        if best not in seen:
            seen.add(best); out.append(np.array(A))
    return out


for n in (4, 5):
    GS = unlabeled_graphs(n)
    qs = []
    for A in GS:
        v, s = q_kkt(M_of(A))
        qs.append(v)
    print(f"n={n}: {len(GS)} unlabeled graphs, q values range {min(qs):.6f}..{max(qs):.6f}", flush=True)
    if n == 4:
        worst = (1e9, None)
        for i in range(len(GS)):
            for j in range(len(GS)):
                A = strong(GS[i], GS[j])
                # product size 16: projected gradient with many starts, plus KKT if feasible
                qpg, _ = q_pg(M_of(A), n_starts=96, iters=1200, seed=1)
                ratio = qpg / (qs[i] * qs[j])
                if ratio < worst[0]:
                    worst = (ratio, (i, j, qs[i], qs[j], qpg, int(A.sum() // 2)))
        print("n=4 worst product ratio qAB/(qAqB):", worst, flush=True)
        # also 4 x 5 sample
        GS5 = unlabeled_graphs(5)
        q5 = [q_kkt(M_of(A))[0] for A in GS5]
        sample5 = list(range(0, len(GS5), 7))[:5]
        worst2 = (1e9, None)
        for i in range(len(GS)):
            for j in sample5:
                A = strong(GS[i], GS5[j])
                qpg, _ = q_pg(M_of(A), n_starts=64, iters=800, seed=1)
                ratio = qpg / (qs[i] * q5[j])
                if ratio < worst2[0]:
                    worst2 = (ratio, (i, j, qs[i], q5[j], qpg, int(A.sum() // 2)))
        print("n=4x5 worst product ratio:", worst2, flush=True)
