#!/usr/bin/env python3
"""Independent rational check of the n = 1 base case (shares no code with n1_symbolic.py).

For each rational s in a list spanning (u1, 1), every one of the 127 supports S of C7 is solved in exact
Fractions: x = W_SS^{-1} 1, p = x / sum x, m = 1 / sum x; KKT iff p > 0 on S and (W p)_j >= m off S.
Strict local minimiser iff KKT, all off-support slacks > 0 and Z^T W_SS Z (Z = [I; -1^T]) has only positive
pivots (exact symmetric elimination). C1 is computed from the definitions (W4_C1N3 section 1): q(x,y) =
p_x p_y W_xy / m, h = E_q[a | X], E, Vh = Var_p(h), r = a - h(X) - h(Y) + E, C1 = 2 Vh + E - E_q[r^2],
and the identities C1 = Theta + E_q[(h(X)-h(Y))^2], Var_q(a) - E = -E^2 are asserted at every KKT point.
Output: n1_rational.json.
"""
import itertools
import json
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
ADJ = [[(i - j) % 7 in (1, 6) for j in range(7)] for i in range(7)]
S_LIST = [Fr(555, 1000), Fr(56, 100), Fr(57, 100), Fr(58, 100), Fr(59, 100), Fr(3, 5), Fr(61, 100), Fr(615, 1000),
          Fr(6175, 10000), Fr(618, 1000), Fr(6181, 10000), Fr(62, 100), Fr(65, 100), Fr(7, 10), Fr(3, 4), Fr(4, 5),
          Fr(9, 10), Fr(95, 100), Fr(99, 100)]


def solve(M, rhs):
    n = len(M)
    A = [row[:] + [r] for row, r in zip(M, rhs)]
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return None
        A[c], A[piv] = A[piv], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


def pos_def(M):
    n = len(M)
    A = [row[:] for row in M]
    for c in range(n):
        if A[c][c] <= 0:
            return False
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            for k in range(c, n):
                A[r][k] -= f * A[c][k]
    return True


def run(s):
    W = [[Fr(1) if i == j else (s if ADJ[i][j] else Fr(0)) for j in range(7)] for i in range(7)]
    pts = []
    for k in range(1, 8):
        for S in itertools.combinations(range(7), k):
            Wss = [[W[i][j] for j in S] for i in S]
            x = solve(Wss, [Fr(1)] * k)
            assert x is not None
            sig = sum(x)
            if sig == 0:
                continue
            p = {i: xi / sig for i, xi in zip(S, x)}
            m = 1 / sig
            if min(p.values()) <= 0:
                continue
            Wp = [sum(W[j][i] * p[i] for i in S) for j in range(7)]
            slack = [Wp[j] - m for j in range(7) if j not in S]
            if slack and min(slack) < 0:
                continue
            assert all(Wp[i] == m for i in S)
            # strictness
            if k == 1:
                pd = True
            else:
                Z = [[Fr(1) if i == c else (Fr(-1) if i == k - 1 else Fr(0)) for c in range(k - 1)] for i in range(k)]
                WZ = [[sum(Wss[i][l] * Z[l][c] for l in range(k)) for c in range(k - 1)] for i in range(k)]
                R = [[sum(Z[l][a] * WZ[l][b] for l in range(k)) for b in range(k - 1)] for a in range(k - 1)]
                pd = pos_def(R)
            strict = pd and (not slack or min(slack) > 0)
            # C1 from the definitions
            q = {(i, j): p[i] * p[j] * W[i][j] / m for i in S for j in S if W[i][j] != 0}
            a = {(i, j): (1 if ADJ[i][j] else 0) for (i, j) in q}
            qX = {i: sum(v for (u, _), v in q.items() if u == i) for i in S}
            assert all(qX[i] == p[i] for i in S)
            h = {i: sum(v * a[(u, w)] for (u, w), v in q.items() if u == i) / qX[i] for i in S}
            E = sum(v * a[e] for e, v in q.items())
            Vh = sum(p[i] * (h[i] - E) ** 2 for i in S)
            Varr = sum(v * (a[(i, j)] - h[i] - h[j] + E) ** 2 for (i, j), v in q.items())
            VarA = sum(v * a[e] ** 2 for e, v in q.items()) - E * E
            grad = sum(v * (h[i] - h[j]) ** 2 for (i, j), v in q.items())
            C1 = 2 * Vh + E - Varr
            Theta = 2 * Vh - (VarA - E)
            assert C1 == Theta + grad
            assert VarA - E == -E * E
            assert C1 >= E * E > 0
            pts.append(dict(S=list(S), m=m, strict=strict, C1=C1, E=E))
    return pts


out = {}
for s in S_LIST:
    pts = run(s)
    strict = [p for p in pts if p['strict']]
    m1 = min(p['m'] for p in pts)
    shapes = sorted({len(p['S']) for p in strict})
    print('s=%-10s KKT points %3d, strict local minimisers %2d (support sizes %s), m1 = %s = %.10f, '
          'C1 at strict: %s; min C1 over all KKT points %.6f'
          % (s, len(pts), len(strict), shapes, min(p['m'] for p in strict), float(m1),
             sorted({'%.6f' % float(p['C1']) for p in strict}), float(min(p['C1'] for p in pts))))
    assert min(p['m'] for p in strict) == m1
    out[str(s)] = dict(n_kkt=len(pts), n_strict=len(strict), m1=str(m1),
                       strict=[dict(S=p['S'], m=str(p['m']), C1=str(p['C1']), C1_float=float(p['C1'])) for p in strict],
                       kkt=[dict(S=p['S'], m=str(p['m']), strict=p['strict'], C1_float=float(p['C1'])) for p in pts])
(HERE / 'n1_rational.json').write_text(json.dumps(out, indent=1))
print('wrote', HERE / 'n1_rational.json')
