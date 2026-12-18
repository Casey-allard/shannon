#!/usr/bin/env python3
"""Exact facts about the plane lattice L = {(x, y, z) in Z7^3 : z = 2x + 3y} (49 states), n = 3.

Claims checked (Fractions; SymPy only for the polynomial identity at u1):
 (a) at rational s in (u1, u1^(1/3)): the KKT solution on L is uniform (1/49), m(L) = (1+2s^3)/49, every one of
     the 294 off-support slacks equals (-s^3 + 2s^2 + s - 1)/49 > 0, and the reduced tangent form is positive
     definite (exact pivots), so L is a strict local minimiser; C1(L) computed from the definitions equals
     3q(3q-2) with q = 2s^3/(1+2s^3), which is < 0 for all s < 1;
 (b) m(L) > m1(s) * m2_branch(s) >= T(s) (m2_branch = exact KKT value of the n = 2 branch reached from S20 by
     an exact active-set loop; any KKT value is >= the global m2), i.e. L does not violate SPC at these s;
 (c) at s = u1 (root of s^3 - 2s^2 - s + 1): (1 + 2s)^3 = 7(1 + 2s^3), i.e. m(L) = theta^-3 = m_3(u1), so L is
     a global minimiser at u1 (W6_SP: m_n(u1) = theta^-n), with C1 = 3q(3q-2) ~ -0.944.
"""
from fractions import Fraction as Fr

import sympy as sp

L = sorted(49 * x + 7 * y + (2 * x + 3 * y) % 7 for x in range(7) for y in range(7))
Lset = set(L)


def coords(i, n):
    c = []
    for _ in range(n):
        i, r = divmod(i, 7)
        c.append(r)
    return c[::-1]


def w_and_a(i, j, n, s):
    w, a = Fr(1), 0
    for u, v in zip(coords(i, n), coords(j, n)):
        d = (u - v) % 7
        if d == 0:
            continue
        if d in (1, 6):
            w *= s
            a += 1
        else:
            return Fr(0), None
    return w, a


def solve(M, rhs):
    n = len(M)
    T = [row[:] + [r] for row, r in zip(M, rhs)]
    for c in range(n):
        piv = next(r for r in range(c, n) if T[r][c] != 0)
        T[c], T[piv] = T[piv], T[c]
        inv = 1 / T[c][c]
        T[c] = [v * inv for v in T[c]]
        for r in range(n):
            if r != c and T[r][c] != 0:
                f = T[r][c]
                T[r] = [x - f * y for x, y in zip(T[r], T[c])]
    return [T[i][n] for i in range(n)]


def pd(R):
    A = [row[:] for row in R]
    n = len(A)
    for c in range(n):
        if A[c][c] <= 0:
            return False
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = A[r][c] / A[c][c]
                for k in range(c, n):
                    A[r][k] -= f * A[c][k]
    return True


def m2_branch(s):
    S = set([0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45])
    for _ in range(100):
        idx = sorted(S)
        z = solve([[w_and_a(i, j, 2, s)[0] for j in idx] for i in idx], [Fr(1)] * len(idx))
        tot = sum(z)
        p = {i: zi / tot for i, zi in zip(idx, z)}
        m = 1 / tot
        neg = [i for i in idx if p[i] < 0]
        if neg:
            S.discard(min(neg, key=lambda i: p[i]))
            continue
        sl = {y: sum(w_and_a(y, j, 2, s)[0] * p[j] for j in idx) - m for y in range(49) if y not in S}
        bad = [y for y, v in sl.items() if v < 0]
        if bad:
            S.add(min(bad, key=lambda y: sl[y]))
            continue
        return m, len(idx)
    raise RuntimeError


for s in (Fr(5550, 10000), Fr(111, 200) + Fr(1, 10000), Fr(14, 25), Fr(29, 50), Fr(3, 5), Fr(123, 200), Fr(7, 10)):
    k = 49
    Wl = [[w_and_a(i, j, 3, s)[0] for j in L] for i in L]
    z = solve(Wl, [Fr(1)] * k)
    tot = sum(z)
    p = {i: zi / tot for i, zi in zip(L, z)}
    m = 1 / tot
    assert all(v == Fr(1, 49) for v in p.values()) and m == (1 + 2 * s ** 3) / 49
    slack_val = (-s ** 3 + 2 * s ** 2 + s - 1) / 49
    for y in range(343):
        if y in Lset:
            continue
        v = sum(w_and_a(y, j, 3, s)[0] * p[j] for j in L) - m
        assert v == slack_val, (y, v, slack_val)
    R = [[Wl[i][j] - Wl[i][k - 1] - Wl[k - 1][j] + Wl[k - 1][k - 1] for j in range(k - 1)] for i in range(k - 1)]
    strict = slack_val > 0 and pd(R)
    # C1 from the definitions
    q, a = {}, {}
    for x in L:
        for y in L:
            w, aa = w_and_a(x, y, 3, s)
            if w:
                q[(x, y)] = p[x] * p[y] * w / m
                a[(x, y)] = aa
    h = {x: sum(v * a[(u, w)] for (u, w), v in q.items() if u == x) / p[x] for x in L}
    E = sum(v * a[e] for e, v in q.items())
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in L)
    Vr = sum(v * (a[(x, y)] - h[x] - h[y] + E) ** 2 for (x, y), v in q.items())
    C1 = 2 * Vh + E - Vr
    qq = 2 * s ** 3 / (1 + 2 * s ** 3)
    assert C1 == 3 * qq * (3 * qq - 2) and C1 < 0
    m1 = (1 + s - s * s) / (5 - s - s * s) if float(s) < (5 ** .5 - 1) / 2 else (1 + s) / (4 + 2 * s)
    m2, k2 = m2_branch(s)
    Tb = m1 * m2
    print('s=%-8s strict local min: %s  m(L)=%s  C1(L)=%s=%.6f  m(L) - m1*m2branch = %.3e (exact sign %+d; |S2|=%d)'
          % (s, strict, m, C1, float(C1), float(m - Tb), 1 if m > Tb else (-1 if m < Tb else 0), k2))

u = sp.symbols('u')
assert sp.rem(sp.expand((1 + 2 * u) ** 3 - 7 * (1 + 2 * u ** 3)), u ** 3 - 2 * u ** 2 - u + 1, u) == 0
u1 = 1 / (2 * sp.cos(sp.pi / 7))
assert abs(sp.N(u1 ** 3 - 2 * u1 ** 2 - u1 + 1, 50)) < 1e-45
qu = 2 * u1 ** 3 / (1 + 2 * u1 ** 3)
print('at s = u1: m(L) = theta^-3 exactly (polynomial identity); C1(L) = %.10f' % float(sp.N(3 * qu * (3 * qu - 2), 30)))
