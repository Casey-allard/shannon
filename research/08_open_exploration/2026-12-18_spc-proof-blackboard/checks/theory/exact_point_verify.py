#!/usr/bin/env python3
"""Theory seat: exact rational certificate for a strict local KKT minimiser of m_3(3/5) on a given support.

Checks, all in exact arithmetic (Python integers / fractions; no floating point in any decision):
 1. KKT: W_SS p = m 1, 1'p = 1 solved over Q; every weight > 0; every off-support slack (Wp)_y - m > 0.
 2. Strict local minimality: the tangent form v'W_SS v on {1'v = 0} is positive definite, via the integer matrix
    B_ij = M_ij - M_ik - M_kj + M_kk (M = 125 W_SS, basis e_i - e_k) and fraction-free Bareiss elimination
    (all leading principal minors > 0).  With strictly positive off-support slacks this is the second-order sufficient
    condition for a strict local minimiser of p'Wp on the simplex.
 3. Exact C1 = 2 Var_p(h) + E - Var_q(r) from the definitions, and the split C1 = R - D_o (R = 4Vh - 2<u,Ku>, D_o = Var_q(a) - E).
 4. Exact comparison of m with T = m1 * m2, m1 = 31/101 (n = 1 optimum at s = 3/5) and m2 = the exact value of the
    recorded n = 2 branch on support S20 (the value SPC uses; its global optimality at n = 2 is the open G2 input).
Usage: exact_point_verify.py point.json   (JSON with key "support": list of 0-based base-7 indices)
Shares no code with the float scripts in this folder.
"""
import itertools
import json
import sys
from fractions import Fraction as Fr

from sympy import QQ
from sympy.polys.matrices import DomainMatrix

SV = Fr(3, 5)
ST = list(itertools.product(range(7), repeat=3))


def wa(x, y):
    w, a = Fr(1), 0
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d in (1, 6):
            w *= SV
            a += 1
        elif d:
            return Fr(0), None
    return w, a


NB = [[(j, *wa(x, y)) for j, y in enumerate(ST) if wa(x, y)[0] != 0] for x in ST]


def solve(rows_w, k):
    rows = [[QQ(v.numerator, v.denominator) for v in r] for r in rows_w]
    z = DomainMatrix(rows, (k, k), QQ).lu_solve(DomainMatrix([[QQ(1)] for _ in range(k)], (k, 1), QQ)).to_list()
    return [Fr(int(e[0].numerator), int(e[0].denominator)) for e in z]


def bareiss_pd(B):
    """All leading principal minors of the integer symmetric matrix B positive (fraction-free Bareiss)."""
    A = [row[:] for row in B]
    n, prev, pivots = len(A), 1, []
    for k in range(n):
        if A[k][k] <= 0:
            return False, pivots + [A[k][k]]
        pivots.append(A[k][k])
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return True, pivots


def main(path):
    with open(path) as fh:
        S = sorted(json.load(fh)['support'])
    k, pos = len(S), {i: t for t, i in enumerate(S)}
    Wss = [[Fr(0)] * k for _ in range(k)]
    for t, i in enumerate(S):
        for j, w, _ in NB[i]:
            if j in pos:
                Wss[t][pos[j]] = w
    z = solve(Wss, k)
    tot = sum(z)
    p = {i: z[t] / tot for t, i in enumerate(S)}
    m = 1 / tot
    ok_pos = all(v > 0 for v in p.values())
    Wp = {y: sum(p.get(j, 0) * w for j, w, _ in NB[y]) for y in range(343)}
    ok_on = all(Wp[i] == m for i in S)
    slacks = [Wp[y] - m for y in range(343) if y not in p]
    ok_off = min(slacks) > 0
    # tangent form, integer matrix
    M = [[int(Wss[a][b] * 125) for b in range(k)] for a in range(k)]
    assert all(Wss[a][b] * 125 == M[a][b] for a in range(k) for b in range(k))
    B = [[M[a][b] - M[a][k - 1] - M[k - 1][b] + M[k - 1][k - 1] for b in range(k - 1)] for a in range(k - 1)]
    ok_pd, piv = bareiss_pd(B)
    # exact statistics
    h, E = {i: Fr(0) for i in S}, Fr(0)
    Ea2 = Fr(0)
    for x in S:
        for y, w, a in NB[x]:
            if y in p and a:
                qxy = p[x] * p[y] * w / m
                h[x] += p[y] * w * a / m
                E += qxy * a
                Ea2 += qxy * a * a
    u = {x: h[x] - E for x in S}
    Vh = sum(p[x] * u[x] ** 2 for x in S)
    Kuu = sum(p[x] * u[x] * sum(p[y] * w * u[y] for y, w, _ in NB[x] if y in p) / m for x in S)
    var_r = Fr(0)
    for x in S:
        for y, w, a in NB[x]:
            if y in p:
                r = a - h[x] - h[y] + E
                var_r += p[x] * p[y] * w / m * r * r
    C1 = 2 * Vh + E - var_r
    D_o = Ea2 - E * E - E
    R = 4 * Vh - 2 * Kuu
    assert C1 == R - D_o
    # T = m1 * m2(S20)
    A7 = lambda a, b: (a - b) % 7 in (1, 6)
    w1 = lambda a, b: Fr(1) if a == b else (SV if A7(a, b) else Fr(0))
    S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
    W2 = [[w1(i // 7, j // 7) * w1(i % 7, j % 7) for j in S20] for i in S20]
    z2 = solve(W2, 20)
    assert all(v > 0 for v in z2)
    m2 = 1 / sum(z2)
    m1 = Fr(31, 101)
    T = m1 * m2
    print('support %d: weights>0 %s | on-support residual 0 %s | all %d off-support slacks>0 %s (min %.4e)'
          % (k, ok_pos, ok_on, len(slacks), ok_off, float(min(slacks))))
    print('tangent form PD (exact Bareiss, %d pivots): %s (min pivot %d)' % (len(piv), ok_pd, min(piv)))
    print('m = %.16f   T = m1*m2(S20) = %.16f   m < T exactly: %s   (m/T = %.10f)' % (float(m), float(T), m < T, float(m / T)))
    print('C1 = %+.16f exactly (sign %s);  R = %.16f, D_o = %.16f, E = %.16f, Vh = %.16f'
          % (float(C1), '+' if C1 > 0 else '-', float(R), float(D_o), float(E), float(Vh)))
    print('C1 exact fraction: numerator %d digits, denominator %d digits' % (len(str(abs(C1.numerator))), len(str(C1.denominator))))
    return ok_pos and ok_on and ok_off and ok_pd


if __name__ == '__main__':
    print('ALL CHECKS PASS' if main(sys.argv[1]) else 'SOME CHECK FAILED')
