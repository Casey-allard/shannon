#!/usr/bin/env python3
"""Exploration for PO-2: exact KKT support enumeration on small graphs and
projected-gradient search for submultiplicativity counterexamples."""
from __future__ import annotations
import itertools, math, sys, time
from fractions import Fraction
import numpy as np


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def complement(A):
    C = ~A.copy(); np.fill_diagonal(C, False); return C


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


TILT = Fraction(4, 7)


def M_exact(A):
    n = A.shape[0]
    return [[Fraction(1) if i == j else (TILT if A[i, j] else Fraction(0))
             for j in range(n)] for i in range(n)]


def matvec(M, x):
    n = len(M)
    return [sum(M[i][j] * x[j] for j in range(n)) for i in range(n)]


def solve_linear(M, b):
    """Exact Gaussian elimination; returns None if singular."""
    n = len(M)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r; break
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(n + 1)]
    return [A[i][n] for i in range(n)]


def q_exact_support(A):
    """Enumerate all nonempty supports S and all KKT stationary points with
    support exactly S; return list of (value, x) candidates."""
    n = A.shape[0]
    M = M_exact(A)
    candidates = []
    for mask in range(1, 1 << n):
        S = [i for i in range(n) if mask >> i & 1]
        k = len(S)
        sub = [[M[i][j] for j in S] for i in S]
        one = [Fraction(1)] * k
        sol = solve_linear(sub, one)
        if sol is None:
            continue
        denom = sum(sol)
        if denom == 0:
            continue
        xS = [v / denom for v in sol]
        if any(v < 0 for v in xS):
            continue
        x = [Fraction(0)] * n
        for idx, i in enumerate(S):
            x[i] = xS[idx]
        # KKT: (Mx)_i equal mu on support, >= mu outside
        Mx = matvec(M, x)
        mu = Mx[S[0]]
        if any(Mx[i] != mu for i in S):
            continue
        if any(Mx[j] < mu for j in range(n) if not (mask >> j & 1)):
            continue
        # local second-order necessary check: sub PSD on sum-zero subspace
        # (for global min of a quadratic over the simplex it is necessary)
        ok = True
        # eigenvalues of symmetric sub matrix; zero direction check: build basis of 1^perp
        arr = np.array([[float(sub[a][b]) for b in range(k)] for a in range(k)])
        ev = np.linalg.eigvalsh(arr)
        n_neg = int(np.sum(ev < -1e-9))
        n_zero = int(np.sum(np.abs(ev) <= 1e-9))
        # 1^perp is spanned by eigenvectors orthogonal to one vector 1; approximate:
        # check v^T sub v >= -tol for v in 1^perp via conditioned eigenvalues
        # use projection P = I - 11^T/k
        P = np.eye(k) - np.ones((k, k)) / k
        B = P @ arr @ P
        evB = np.linalg.eigvalsh(B)
        if evB[0] < -1e-7:
            ok = False
        val = sum(x[i] * Mx[i] for i in range(n))
        candidates.append((val, x, "local_ok" if ok else "saddle", tuple(S)))
    return candidates


def q_exact(A):
    cands = q_exact_support(A)
    good = [c for c in cands if c[2] == "local_ok"]
    pool = good if good else cands
    best = min(pool, key=lambda c: c[0])
    return best


def project_simplex(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_numeric(A, n_starts=64, iters=4000, seed=20261220):
    n = A.shape[0]
    M = np.eye(n) + (4.0 / 7.0) * A.astype(float)
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(min(n, 10)):
        v = np.zeros(n); v[i] = 1.0; cols.append(v)
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:n_starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    prev = None
    for it in range(iters):
        Xn = project_simplex(X - (M @ X) / L)
        if it % 50 == 0:
            if prev is not None and np.max(np.abs(Xn - X)) < 1e-14:
                X = Xn; break
            prev = X.copy()
        X = Xn
    vals = np.einsum("ij,ij->j", X, M @ X)
    j = int(np.argmin(vals))
    return float(vals[j]), X[:, j]


if __name__ == "__main__":
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    for name, A in [("C5", C5), ("C7", C7), ("Cbar7", C7b)]:
        t0 = time.time()
        val, x, tag, S = q_exact(A)
        print(name, "q_exact=", val, float(val), "support=", S, "tag=", tag,
              "x=", [str(v) for v in x], f"({time.time()-t0:.2f}s)")
        qn, xn = q_numeric(A)
        print("   numeric", qn, "1/q", 1 / qn)
