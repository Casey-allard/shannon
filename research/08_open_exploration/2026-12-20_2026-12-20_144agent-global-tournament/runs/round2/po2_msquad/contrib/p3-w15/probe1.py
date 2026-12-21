#!/usr/bin/env python3
"""Exploratory probe: exact/numeric q(G) for small graphs; inspect minimizers."""
from __future__ import annotations
import itertools, json, math
from fractions import Fraction
import numpy as np

T = Fraction(4, 7)

def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A

def complement(A):
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C

def path(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A

def empty(n):
    return np.zeros((n, n), dtype=int)

def complete(n):
    A = np.ones((n, n), dtype=int)
    np.fill_diagonal(A, 0)
    return A

def circulant(n, gens):
    """gens: set of positive step residues; undirected."""
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for g in gens:
            A[i, (i + g) % n] = A[(i + g) % n, i] = 1
    return A

def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    NA = A + np.eye(n, dtype=int)
    NB = B + np.eye(m, dtype=int)
    M = np.kron(NA, NB) - np.eye(n * m, dtype=int)
    return M

def Qmat(A):
    """integer Q = 7 I + 4 A so that M = Q/7."""
    n = A.shape[0]
    return 7 * np.eye(n, dtype=int) + 4 * A.astype(int)

def frac_solve(A, b):
    """Exact solve of square rational system A x = b. Returns list or None if singular."""
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r; break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][j] - f * M[col][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]

def exact_q(A, verbose=False):
    """Exact min of x^T (I + 4/7 A) x over simplex via support enumeration.
    Returns (q as Fraction, list of all feasible KKT candidates as (mu_Q, support))."""
    Q = Qmat(A).astype(int)
    n = Q.shape[0]
    best = None; best_info = None
    cands = []
    singular = 0; inconsistent = 0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            Sl = list(S)
            QS = [[Q[i, j] for j in Sl] for i in Sl]
            y = frac_solve(QS, [1] * r)
            if y is None:
                singular += 1
                continue
            sy = sum(y)
            if sy == 0:
                inconsistent += 1
                continue
            mu = Fraction(1, 1) / sy
            x = [yi / sy for yi in y]
            if any(xi <= 0 for xi in x):
                continue
            # outside KKT check: (Q x)_j >= mu
            ok = True
            for j in range(n):
                if j in Sl:
                    continue
                v = sum(Fraction(Q[j, i]) * x[k] for k, i in enumerate(Sl))
                if v < mu:
                    ok = False; break
            if not ok:
                continue
            cands.append((mu, Sl, x))
            if best is None or mu < best:
                best = mu; best_info = (Sl, x)
    return best, best_info, cands, {"n_subsets": 2 ** n - 1, "singular": singular, "sy_zero": inconsistent}

# numeric projected gradient
def project_simplex_batch(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)

def numeric_q(A, n_starts=64, iters=8000, seed=7):
    n = A.shape[0]
    M = np.eye(n) + (4.0 / 7.0) * A.astype(float)
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n); v[i] = 1.0; cols.append(v)
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:n_starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    for it in range(iters):
        X = project_simplex_batch(X - (M @ X) / L)
    vals = np.einsum("ij,ij->j", X, M @ X)
    j = int(np.argmin(vals))
    return float(vals[j]), X[:, j]

if __name__ == "__main__":
    graphs = {
        "C5": cycle(5), "C7": cycle(7), "Cbar7": complement(cycle(7)),
        "P3": path(3), "P6": path(6), "C4": cycle(4), "C9": cycle(9),
        "K3": complete(3), "K4": complete(4),
    }
    for name, A in graphs.items():
        best, info, cands, meta = exact_q(A) if A.shape[0] <= 10 else (None, None, None, None)
        if best is not None:
            q = best / 7
            print(f"{name}: n={A.shape[0]} exact q={q} = {float(q):.12f} 1/q={float(7/best):.12f} support={info[0]} x={[str(v) for v in info[1]]} cands={len(cands)} meta={meta}")
        qn, xn = numeric_q(A)
        print(f"   numeric q={qn:.12f} 1/q={1/qn:.12f} x*={np.round(xn,5)}")
    # C5 x C5, C7 x C7 etc numeric
    for name, A in [("C5sq", strong(cycle(5), cycle(5))), ("C7sq", strong(cycle(7), cycle(7))), ("C5xC7", strong(cycle(5), cycle(7))), ("C7xCbar7", strong(cycle(7), complement(cycle(7))))]:
        qn, xn = numeric_q(A, n_starts=96, iters=12000)
        print(f"{name}: n={A.shape[0]} numeric q={qn:.12f} 1/q={1/qn:.12f} maxx={xn.max():.6f} nnz={int((xn>1e-6).sum())}")
