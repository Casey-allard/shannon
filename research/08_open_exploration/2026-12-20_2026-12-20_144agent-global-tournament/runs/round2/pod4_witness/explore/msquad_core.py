#!/usr/bin/env python3
"""Exact/minimal-face computation of q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x over rationals."""
from fractions import Fraction as F
import itertools

C = F(4, 7)


def mat(A):
    n = len(A)
    return [[F(1) if i == j else (C if A[i][j] else F(0)) for j in range(n)] for i in range(n)]


def solve_linear(M, b):
    """Exact Gaussian elimination over Fractions; returns unique solution or None if singular."""
    n = len(M)
    a = [row[:] + [b[i]] for i, row in enumerate(M)]
    row = 0
    pivcols = []
    for col in range(n):
        piv = next((i for i in range(row, n) if a[i][col] != 0), None)
        if piv is None:
            continue
        a[row], a[piv] = a[piv], a[row]
        pv = a[row][col]
        a[row] = [v / pv for v in a[row]]
        for i in range(n):
            if i != row and a[i][col] != 0:
                f = a[i][col]
                a[i] = [a[i][j] - f * a[row][j] for j in range(n + 1)]
        pivcols.append(col)
        row += 1
    if len(pivcols) < n:
        return None
    x = [F(0)] * n
    for i, c in enumerate(pivcols):
        x[c] = a[i][n]
    return x


def stationary_on_support(Msub):
    """Return (x, val) stationary point on the relative interior (sum x=1, x>=0), or None."""
    k = len(Msub)
    # unknowns x_0..x_{k-1}, lam ; equations M x - lam*1 = 0 and sum x = 1
    aug = [[F(0)] * (k + 1) for _ in range(k + 1)]
    for i in range(k):
        for j in range(k):
            aug[i][j] = Msub[i][j]
        aug[i][k] = F(-1)
    for j in range(k):
        aug[k][j] = F(1)
    b = [F(0)] * k + [F(1)]
    sol = solve_linear(aug, b)
    if sol is None:
        return None
    x = sol[:k]
    lam = sol[k]
    if any(v < 0 for v in x):
        return None
    val = sum(x[i] * Msub[i][j] * x[j] for i in range(k) for j in range(k))
    return x, val, lam


def exact_q(A, verbose=False):
    n = len(A)
    M = mat(A)
    best = None
    bestinfo = None
    singular = 0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            Msub = [[M[i][j] for j in S] for i in S]
            out = stationary_on_support(Msub)
            if out is None:
                # check if singular (no unique stationary point)
                # test rank of Msub? handled by aug; count only
                singular += 1
                continue
            x, val, lam = out
            if best is None or val < best:
                best = val
                bestinfo = (S, x, val)
    return best, bestinfo, singular


def cycle(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[(i + 1) % n][i] = True
    return A


def path(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = True
    return A


def complement(A):
    n = len(A)
    return [[False if i == j else (not A[i][j]) for j in range(n)] for i in range(n)]


def strong_product(A, B):
    n, m = len(A), len(B)
    out = [[False] * (n * m) for _ in range(n * m)]
    for i in range(n):
        for j in range(m):
            for k in range(n):
                for l in range(m):
                    if (i, j) == (k, l):
                        continue
                    if (i == k or A[i][k]) and (j == l or B[j][l]):
                        out[i * m + j][k * m + l] = True
    return out


def from_graph6(n, bits):
    """Edges in lexicographic (i<j) order from integer bitmask."""
    A = [[False] * n for _ in range(n)]
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            if bits >> k & 1:
                A[i][j] = A[j][i] = True
            k += 1
    return A


def graph6_string(A):
    n = len(A)
    s = []
    for i in range(n):
        for j in range(i + 1, n):
            s.append('1' if A[i][j] else '0')
    return ''.join(s)
