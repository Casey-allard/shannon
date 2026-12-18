#!/usr/bin/env python3
"""Theory seat, exact check (rational arithmetic, no floating point in any decision).

At n = 3, s = 3/5, for a support S: solve the KKT system W_SS p = m 1, 1^T p = 1 exactly over Q, confirm it is a
KKT point (all weights > 0, all off-support slacks (Wp)_y - m > 0), then compute exactly
  E_i = E_q[a_i], h_i(x) = E_q[a_i | X = x], u = sum_i (h_i - E_i), Vh = Var_p(h), Kuu = <u, K u>_p,
  Cov_q(a_i, a_j), Var_r = E_q[(a - h(X) - h(Y) + E)^2], C1 = 2 Vh + E - Var_r (direct definition),
  S_self = 4 Vh - 2 Kuu + sum_i E_i^2,  X = 2 sum_{i<j} Cov_q(a_i, a_j),
and asserts the identity C1 == S_self - X exactly and Vh - Kuu >= 0 exactly; prints the exact sign of C1, X - S_self.
Written from the definitions; shares no code with c1_decomp.py.
"""
import itertools
import sys
from fractions import Fraction as Fr

from sympy import QQ
from sympy.polys.matrices import DomainMatrix

SV = Fr(3, 5)
ST = list(itertools.product(range(7), repeat=3))           # index = 49 x1 + 7 x2 + x3


def pair(x, y):
    """(W_xy, (a_1, a_2, a_3)) for states x, y; W_xy = 0 if incompatible."""
    w, ai = Fr(1), []
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d == 0:
            ai.append(0)
        elif d in (1, 6):
            w *= SV
            ai.append(1)
        else:
            return Fr(0), None
    return w, tuple(ai)


NB = [[(j, *pair(x, y)) for j, y in enumerate(ST) if pair(x, y)[0] != 0] for x in ST]
assert all(len(r) == 27 for r in NB)


def run(name, S):
    k, pos = len(S), {i: t for t, i in enumerate(S)}
    rows = [[QQ(0)] * k for _ in range(k)]
    for t, i in enumerate(S):
        for j, w, _ in NB[i]:
            if j in pos:
                rows[t][pos[j]] = QQ(w.numerator, w.denominator)
    z = DomainMatrix(rows, (k, k), QQ).lu_solve(DomainMatrix([[QQ(1)] for _ in range(k)], (k, 1), QQ)).to_list()
    z = [Fr(int(e[0].numerator), int(e[0].denominator)) for e in z]
    tot = sum(z)
    p = {i: z[t] / tot for t, i in enumerate(S)}
    m = 1 / tot
    assert all(v > 0 for v in p.values()), 'non-positive weight'
    Wp = {y: sum(p.get(j, 0) * w for j, w, _ in NB[y]) for y in range(343)}
    assert all(Wp[i] == m for i in S), 'on-support residual nonzero'
    min_slack = min(Wp[y] - m for y in range(343) if y not in p)
    assert min_slack > 0, 'off-support slack not positive'
    # replica law q(x,y) = p_x p_y W_xy / m on S x S
    h = {i: [Fr(0)] * 3 for i in S}
    E = [Fr(0)] * 3
    PP = [[Fr(0)] * 3 for _ in range(3)]
    for x in S:
        for y, w, ai in NB[x]:
            if y in p:
                qxy = p[x] * p[y] * w / m
                for c in range(3):
                    if ai[c]:
                        h[x][c] += p[y] * w / m
                        E[c] += qxy
                        for d in range(3):
                            if ai[d]:
                                PP[c][d] += qxy
    Etot = sum(E)
    u = {x: sum(h[x]) - Etot for x in S}
    Vh = sum(p[x] * u[x] ** 2 for x in S)
    Ku = {x: sum(p[y] * w * u[y] for y, w, _ in NB[x] if y in p) / m for x in S}
    Kuu = sum(p[x] * u[x] * Ku[x] for x in S)
    cov = [[PP[c][d] - E[c] * E[d] for d in range(3)] for c in range(3)]
    var_r = Fr(0)
    for x in S:
        hx = sum(h[x])
        for y, w, ai in NB[x]:
            if y in p:
                r = sum(ai) - hx - sum(h[y]) + Etot
                var_r += p[x] * p[y] * w / m * r * r
    C1 = 2 * Vh + Etot - var_r
    S_self = 4 * Vh - 2 * Kuu + sum(e * e for e in E)
    X = 2 * (cov[0][1] + cov[0][2] + cov[1][2])
    assert C1 == S_self - X, 'identity C1 = S_self - X fails'
    assert Vh - Kuu >= 0
    # over-dispersion split: D_o = Var_q(a) - E = X - sum_i E_i^2 ; R = 4 Vh - 2 Kuu ; C1 = R - D_o
    var_a = sum(PP[c][d] for c in range(3) for d in range(3)) - Etot * Etot
    D_o = var_a - Etot
    R_ = 4 * Vh - 2 * Kuu
    assert D_o == X - sum(e * e for e in E), 'over-dispersion split fails'
    assert C1 == R_ - D_o, 'C1 = R - D_o fails'
    tail = ('   exact: D_o = Var_q(a) - E = %+.16f (sign %s), R = 4Vh - 2Kuu = %.16f, R - D_o sign %s'
            % (float(D_o), '+' if D_o > 0 else ('-' if D_o < 0 else '0'), float(R_), '+' if R_ > D_o else '-'))
    sg = lambda v: '+' if v > 0 else ('-' if v < 0 else '0')
    print('%s: |S|=%d exact KKT ok (min off-slack %.4e); identity C1 = S_self - X holds exactly' % (name, k, float(min_slack)))
    print('   m=%.16f C1=%+.16f (sign %s)  S_self=%.16f  X=%.16f  X - S_self sign %s' %
          (float(m), float(C1), sg(C1), float(S_self), float(X), sg(X - S_self)))
    print('   Vh=%.12f Kuu=%.12f E_i=%s cov_q offdiag=%s' % (float(Vh), float(Kuu), [round(float(e), 12) for e in E],
                                                             [round(float(cov[a][b]), 12) for a, b in ((0, 1), (0, 2), (1, 2))]))
    print(tail)
    return C1, S_self, X


S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
which = sys.argv[1:] or ['S62', 'S87']
for nm in which:
    run(nm, {'S62': S62, 'S87': S87}[nm])
