#!/usr/bin/env python3
"""Independent verifier (shares no code with ../checks/) for the COMPLEX seat's n = 3 claims at s = 1/phi.

Claims checked, all in exact arithmetic over Q(sqrt5) (SymPy DomainMatrix over QQ<sqrt5>) unless marked:
  V3a. On the 63 states that remain of S87 when the 24 pinwheel-block states are dropped, the KKT system at s = 1/phi
       has a positive solution with m = (165 - 4 sqrt5)/5429; this point is the limit p*(1/phi) of the 87-state branch
       (checked numerically: the 87-state solution at 1/phi - 1e-9 is within 1e-7 of it).
  V3b. On S57u the KKT system at s = 1/phi has a positive solution with the same m, and every outside slack is >= 0.
  V3c. Envelope slopes at 1/phi: p^T W'(1/phi) p equals (2867343 - 1077726 sqrt5)/29474041 for p = p*(1/phi) (left,
       the 87-branch) and (2418168 - 894096 sqrt5)/29474041 for p = p57(1/phi) (right). They differ: a kink.
  V3d. At s = 34/55 (exact rationals): S57u is an exact KKT point, C1 > 0 exactly, C1 = 0.28396766...; the 63-state
       KKT point there has a negative tangent eigenvalue (numerical, two conventions), i.e. it is a saddle.
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error verify_complex_n3_golden.py
"""
import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
STATES = list(itertools.product(range(7), repeat=3))
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S57u = json.loads((HERE.parent / 'checks' / 'complex_n3_golden57.json').read_text())['S57u']   # data only
BLOCKS = [(1, 0, 5), (1, 0, 6), (1, 1, 5), (1, 1, 6), (1, 3, 1), (1, 4, 1), (2, 3, 1), (2, 3, 3), (2, 4, 1), (2, 4, 3),
          (3, 0, 5), (3, 0, 6), (3, 3, 3), (3, 4, 3), (3, 6, 5), (3, 6, 6), (5, 1, 1), (5, 1, 2), (5, 6, 2), (5, 6, 3),
          (6, 1, 1), (6, 1, 2), (6, 6, 2), (6, 6, 3)]
S63 = [x for x in S87 if STATES[x] not in BLOCKS]
assert len(S63) == 63


def expo(i, j):
    e = 0
    for u, v in zip(STATES[i], STATES[j]):
        d = (u - v) % 7
        if d == 1 or d == 6:
            e += 1
        elif d != 0:
            return None
    return e


K = sp.QQ.algebraic_field(sp.sqrt(5))
r5 = sp.sqrt(5)
tK = K.from_sympy((r5 - 1) / 2)
TP = [K.one, tK, tK * tK, tK * tK * tK]


def kkt_golden(S):
    k = len(S)
    M = DomainMatrix([[TP[expo(i, j)] if expo(i, j) is not None else K.zero for j in S] for i in S], (k, k), K)
    z = M.lu_solve(DomainMatrix([[K.one] for _ in S], (k, 1), K)).to_list()
    z = [row[0] for row in z]
    tot = sum(z, K.zero)
    p = {S[i]: z[i] / tot for i in range(k)}
    m = K.one / tot
    slack = {y: sum((TP[expo(y, x)] * px for x, px in p.items() if expo(y, x) is not None), K.zero) - m
             for y in range(343) if y not in p}
    return p, m, slack


def tosym(a):
    return sp.nsimplify(sp.radsimp(K.to_sympy(a)))


target_m = (165 - 4 * r5) / 5429
# W_S63(1/phi) is singular (it still contains the six golden 4-path fibers), so p*(1/phi) is pinned by the extra
# conditions V^T W'(1/phi) p = 0 that the analytic 87-branch satisfies at 1/phi (differentiate W p = m 1 and pair
# with the null vectors V). Build the null vectors independently and solve the augmented system by exact RREF.
phiK = K.from_sympy((1 + r5) / 2)
setS63 = set(S63)
null_vecs = []
for fixed in itertools.combinations(range(3), 2):
    free = [a for a in range(3) if a not in fixed][0]
    for va, vb in itertools.product(range(7), repeat=2):
        for st in range(7):
            run = []
            for r in range(4):
                xx = [0, 0, 0]
                xx[fixed[0]], xx[fixed[1]], xx[free] = va, vb, (st + r) % 7
                run.append(STATES.index(tuple(xx)))
            if all(x in setS63 for x in run):
                v = dict(zip(run, [K.one, -phiK, phiK, -K.one]))
                if all(sum((TP[expo(i, j)] * c for j, c in v.items() if expo(i, j) is not None), K.zero) == K.zero for i in S63):
                    null_vecs.append(v)
print('     golden 4-path null vectors of W_S63(1/phi) found independently: %d' % len(null_vecs))
assert len(null_vecs) == 6


def wprime0(i, j):
    e = expo(i, j)
    if e is None or e == 0:
        return K.zero
    return K.from_sympy(sp.Integer(e)) * TP[e - 1]


k = len(S63)
rows = []
for i in S63:
    rows.append([TP[expo(i, j)] if expo(i, j) is not None else K.zero for j in S63] + [-K.one, K.zero])
rows.append([K.one] * k + [K.zero, K.one])
for v in null_vecs:
    rows.append([sum((c * wprime0(i, j) for i, c in v.items()), K.zero) for j in S63] + [K.zero, K.zero])
Aug = DomainMatrix(rows, (len(rows), k + 2), K)
R, piv = Aug.rref()
assert list(piv) == list(range(k + 1)), 'solution not unique'
Rl = R.to_list()
p63 = {S63[a]: Rl[a][k + 1] for a in range(k)}
m63 = Rl[k][k + 1]
assert all(Rl[r][k + 1] == K.zero for r in range(k + 1, len(rows)))     # consistent
assert sp.simplify(tosym(m63) - target_m) == 0
assert all(float(tosym(v)) > 0 for v in p63.values())
print('V3a: p*(1/phi) from the augmented system on S63 (unique, consistent): m = %s, all 63 weights > 0: True'
      % sp.radsimp(tosym(m63)))
# numeric: 87-branch at 1/phi - 1e-9 is close to p63
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
x0 = (5 ** 0.5 - 1) / 2 - 1e-9
W1 = np.eye(7) + x0 * A7
Wn = np.kron(np.kron(W1, W1), W1)
z = np.linalg.solve(Wn[np.ix_(S87, S87)], np.ones(87))
p87 = dict(zip(S87, z / z.sum()))
dev = max(abs(p87[x] - (float(tosym(p63[x])) if x in p63 else 0.0)) for x in S87)
print('     the 87-state solution at 1/phi - 1e-9 differs from it by at most %.2e' % dev)
assert dev < 1e-6
p57, m57, sl57 = kkt_golden(S57u)
assert sp.simplify(tosym(m57) - target_m) == 0
assert all(float(tosym(v)) > 0 for v in p57.values())
neg = [y for y, v in sl57.items() if float(tosym(v)) < -1e-30]
print('V3b: S57u: exact KKT at 1/phi with the same m; weights > 0: True; outside slacks < 0: %d' % len(neg))
assert not neg


def wprime(i, j):
    e = expo(i, j)
    if e is None or e == 0:
        return K.zero
    return K.from_sympy(sp.Integer(e)) * TP[e - 1]


def env(p):
    tot = K.zero
    for i, pi in p.items():
        for j, pj in p.items():
            w = wprime(i, j)
            if w != K.zero:
                tot += pi * w * pj
    return sp.radsimp(tosym(tot))


left, right = env(p63), env(p57)
assert sp.simplify(left - (2867343 - 1077726 * r5) / 29474041) == 0
assert sp.simplify(right - (2418168 - 894096 * r5) / 29474041) == 0
print('V3c: slopes at 1/phi: left %s = %.12f, right %s = %.12f, jump %.6e' % (left, float(left), right, float(right), float(left - right)))

# V3d: exact KKT and C1 at 34/55 on S57u; the 63-state point is a saddle
q = Fraction(34, 55)


def wq(i, j):
    e = expo(i, j)
    return Fraction(0) if e is None else q ** e


def kkt_rational(S):
    k = len(S)
    M = sp.Matrix(k, k, lambda a, b: sp.Rational(wq(S[a], S[b]).numerator, wq(S[a], S[b]).denominator))
    z = M.LUsolve(sp.ones(k, 1))
    tot = sum(z)
    p = {S[a]: z[a] / tot for a in range(k)}
    m = 1 / tot
    slack = {y: sum(sp.Rational(wq(y, x).numerator, wq(y, x).denominator) * px for x, px in p.items()) - m
             for y in range(343) if y not in p}
    return p, m, slack


def c1_of(p, m):
    S = list(p)

    def adj(i, j):
        return sum(1 for u, v in zip(STATES[i], STATES[j]) if (u - v) % 7 in (1, 6))
    wr = {(i, j): sp.Rational(wq(i, j).numerator, wq(i, j).denominator) for i in S for j in S}
    qq = {key: p[key[0]] * p[key[1]] * w / m for key, w in wr.items()}
    h = {i: sum(wr[i, j] * adj(i, j) * p[j] for j in S) / m for i in S}
    E = sum(qq[i, j] * adj(i, j) for i in S for j in S)
    return 2 * sum(p[i] * (h[i] - E) ** 2 for i in S) + E - sum(qq[i, j] * (adj(i, j) - h[i] - h[j] + E) ** 2 for i in S for j in S)


pq, mq, slq = kkt_rational(S57u)
assert all(v > 0 for v in pq.values()) and all(v >= 0 for v in slq.values())
c1 = c1_of(pq, mq)
assert c1 > 0
print('V3d: s = 34/55, S57u: exact KKT (weights > 0, slacks >= 0), m = %.15f, C1 = %.12f > 0 (exact)' % (float(mq), float(c1)))
assert abs(float(c1) - 0.283967668) < 1e-8
# the 63-state point at 34/55 (active set from S87, numeric) and its tangent eigenvalue in two conventions
W1 = np.eye(7) + (34 / 55) * A7
Wn = np.kron(np.kron(W1, W1), W1)
S_ = set(S87)
while True:
    idv = sorted(S_)
    zz = np.linalg.solve(Wn[np.ix_(idv, idv)], np.ones(len(idv)))
    ps = zz / zz.sum()
    if ps.min() < -1e-13:
        S_.discard(idv[int(np.argmin(ps))])
        continue
    full = np.zeros(343)
    full[idv] = ps
    sl = Wn @ full - 1 / zz.sum()
    sl[idv] = np.inf
    if sl.min() < -1e-12:
        S_.add(int(np.argmin(sl)))
        continue
    break
k = len(idv)
P = np.eye(k) - np.ones((k, k)) / k
ev_plain = np.linalg.eigvalsh(P @ Wn[np.ix_(idv, idv)] @ P)
ev_plain = sorted(ev_plain, key=abs)[1:]          # drop the zero eigenvalue of the projector's kernel
sq = np.sqrt(ps)
Mk = sq[:, None] * Wn[np.ix_(idv, idv)] * sq[None, :] * zz.sum()
Pk = np.eye(k) - np.outer(sq, sq) / (sq @ sq)
ev_k = sorted(np.linalg.eigvalsh(Pk @ Mk @ Pk), key=abs)[1:]
print('     the 63-state KKT point at 34/55 (|S| = %d): min tangent eigenvalue %.3e (plain), %.3e (sqrt(p)-scaled K_T)' % (
    k, min(ev_plain), min(ev_k)))
assert k == 63 and min(ev_plain) < 0 and min(ev_k) < 0
print('ALL n = 3 GOLDEN CHECKS PASSED')
