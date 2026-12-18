#!/usr/bin/env python3
"""Exact m_1(3/5) = min_{p in simplex} p^T (I + sA(C7)) p by enumerating every support in rational arithmetic."""
import itertools
from fractions import Fraction as Fr

s = Fr(3, 5)
W = [[Fr(1) if i == j else (s if (i - j) % 7 in (1, 6) else Fr(0)) for j in range(7)] for i in range(7)]


def solve(M, b):
    n = len(M)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return None
        A[c], A[piv] = A[piv], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


kkt = []
for r in range(1, 8):
    for S in itertools.combinations(range(7), r):
        z = solve([[W[i][j] for j in S] for i in S], [Fr(1)] * r)
        if z is None or any(v <= 0 for v in z):
            continue
        m = 1 / sum(z)
        p = {S[k]: z[k] * m for k in range(r)}
        if all(sum(p.get(j, 0) * W[i][j] for j in range(7)) >= m for i in range(7)):
            kkt.append((m, S))
kkt.sort()
print('m_1(3/5) =', kkt[0][0], 'attained on', [S for m, S in kkt if m == kkt[0][0]])
