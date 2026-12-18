#!/usr/bin/env python3
"""TEMPORAL seat: exact checks at the golden junction of the lowest known n = 3 branch.

Facts checked (arithmetic in Q(sqrt5) at s = 1/phi, rationals at s = 34/55):
  1. The 57-state support S57g of the strict local minimiser reached past 1/phi (temporal_runs.py: descent from the
     63-state saddle) is a subset of p*'s support S87.
  2. At s = 1/phi exactly, the KKT system on S57g has a solution with all 57 weights > 0; the 30 states of S87 \\ S57g
     have slack exactly 0; every other outside state has slack > 0.  Hence this point solves W_{S87} p = m 1 on S87, i.e.
     it lies in the affine family of KKT points of p*'s face at 1/phi (W_{S87} is singular there, null space = six golden
     4-run vectors), and m is continuous across 1/phi: the record branch passes through 1/phi with no jump in m.
  3. The value m(1/phi) in Q(sqrt5), and its decimal.
  4. At s = 34/55 (above 1/phi): the exact KKT point on S57g has all weights > 0, all outside slacks > 0, W_SS positive
     definite (Bareiss on the integer matrix 55^3 W_SS), and C1 > 0 exactly (written from the W4_C1N3 definition:
     q(x,y) = p_x p_y W_xy / m, a = #adjacent coordinates, h(x) = E_q[a | x], C1 = 2 Var_p(h) + E_q[a] - E_q[(a - h(x) -
     h(y) + E)^2]).  It is compared with the 63-state saddle value at 34/55 (golden-convergents' 34/55 row).
  5. One-sided slopes at 1/phi from the two sides (float, Danskin: m'(s) = p^T W'(s) p), for the record.
"""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_lib import Wn, dWn, exact_pd, kkt, run_profile  # noqa: E402

S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
rows = json.loads((HERE / 'temporal_runs.json').read_text())['rows']
cand = [r for r in rows if r['name'].startswith('strict local min below the saddle')]
S57g = sorted(cand[0]['support_list'])
assert all(sorted(r['support_list']) == S57g for r in cand), 'the two descents reached different supports'
X = list(itertools.product(range(7), repeat=3))
print('S57g =', S57g)
print('1. S57g subset of S87:', set(S57g) <= set(S87), '| |S87 \\ S57g| =', len(set(S87) - set(S57g)))
print('   run profile of S57g:', run_profile(S57g, 3)[0], '| of S87:', run_profile(S87, 3)[0])

K = sp.QQ.algebraic_field(sp.sqrt(5))
sv = K.from_sympy((sp.sqrt(5) - 1) / 2)
pw = [K.one, sv, sv * sv, sv * sv * sv]


def wK(i, j):
    a = 0
    for u, v in zip(X[i], X[j]):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return K.zero
    return pw[a]


M = DomainMatrix([[wK(i, j) for j in S57g] for i in S57g], (57, 57), K)
z = [r[0] for r in M.lu_solve(DomainMatrix([[K.one] for _ in S57g], (57, 1), K)).to_list()]
tot = sum(z, K.zero)
p = {S57g[k]: z[k] / tot for k in range(57)}
m = K.one / tot
pos = all(float(K.to_sympy(v)) > 0 for v in p.values())
slack = {y: sum((wK(y, x) * px for x, px in p.items()), K.zero) - m for y in range(343) if y not in p}
zero = sorted(y for y, v in slack.items() if v == K.zero)
neg = [y for y, v in slack.items() if v != K.zero and float(K.to_sympy(v)) < 0]
others = [float(K.to_sympy(v)) for y, v in slack.items() if v != K.zero]
extra_zero = sorted(set(zero) - (set(S87) - set(S57g)))
print('2. at s = 1/phi (exact, Q(sqrt5)): all 57 weights > 0: %s; outside states with slack exactly 0: %d; '
      'S87 \\ S57g is contained in them: %s; negative slacks: %d; smallest nonzero slack: %.4e' %
      (pos, len(zero), (set(S87) - set(S57g)) <= set(zero), len(neg), min(others)))
print('   zero-slack states outside S87 (also tight at 1/phi):', [X[y] for y in extra_zero])
sat = [r for r in rows if r['name'].startswith('63-state')]
if sat:
    S63 = set(sat[0]['support_list'])
    print('   63-state saddle support subset of S87: %s; S57g subset of S63: %s; extra tight states in S63: %s' %
          (S63 <= set(S87), set(S57g) <= S63, sorted(set(extra_zero) & S63)))
mexpr = sp.nsimplify(sp.radsimp(K.to_sympy(m)))
print('3. m(1/phi) =', mexpr, '= %.15f' % float(sp.N(mexpr, 30)))

# 4. exact KKT, PD and C1 at s = 34/55 on S57g
t = Fr(34, 55)
pwq = [Fr(1), t, t * t, t * t * t]


def wq(i, j):
    a = 0
    for u, v in zip(X[i], X[j]):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return Fr(0), None
    return pwq[a], a


Mq = DomainMatrix([[sp.QQ(wq(i, j)[0].numerator, wq(i, j)[0].denominator) for j in S57g] for i in S57g], (57, 57), sp.QQ)
zq = [Fr(int(e[0].numerator), int(e[0].denominator)) for e in Mq.lu_solve(DomainMatrix([[sp.QQ(1)] for _ in S57g], (57, 1), sp.QQ)).to_list()]
tq = sum(zq)
pq = {S57g[k]: zq[k] / tq for k in range(57)}
mq = 1 / tq
posq = min(pq.values()) > 0
slq = [sum(wq(y, x)[0] * px for x, px in pq.items()) - mq for y in range(343) if y not in pq]
pd, minpiv, negpiv = exact_pd(S57g, 3, t)
h = {}
for x in pq:
    h[x] = sum(pq[y] * wq(x, y)[0] * wq(x, y)[1] for y in pq if wq(x, y)[1] is not None) / mq
E = sum(pq[x] * h[x] for x in pq)
Vh = sum(pq[x] * (h[x] - E) ** 2 for x in pq)
Vr = Fr(0)
for x in pq:
    for y in pq:
        w, a = wq(x, y)
        if a is not None:
            q = pq[x] * pq[y] * w / mq
            Vr += q * (a - h[x] - h[y] + E) ** 2
C1 = 2 * Vh + E - Vr
print('4. s = 34/55 on S57g: weights > 0: %s; min outside slack = %.4e (> 0: %s); W_SS PD exactly: %s (negative pivots %s);'
      ' m = %.15f; C1 = %.12f (exact sign: %s)' % (posq, float(min(slq)), min(slq) > 0, pd, negpiv, float(mq), float(C1),
                                                    '+' if C1 > 0 else '-'))
print('   the 63-state KKT saddle at 34/55 has m = 0.028747132407159707 (golden-convergents table, C1 = 0.345061); '
      'S57g is lower by %.4e' % (0.028747132407159707 - float(mq)))

# 5. one-sided slopes near 1/phi (float)
phi_inv = (5 ** 0.5 - 1) / 2
for d in (1e-6, 1e-8):
    sl_, sr_ = phi_inv - d, phi_inv + d
    pl = kkt(Wn(sl_, 3), S87)[0]
    Wr = Wn(sr_, 3)
    pr = np.zeros(343)
    zz = np.linalg.solve(Wr[np.ix_(S57g, S57g)], np.ones(57))
    pr[S57g] = zz / zz.sum()
    print('5. d = %.0e: slope left (p* branch) = %.10f, slope right (S57g) = %.10f, m left = %.15f, m right = %.15f' %
          (d, pl @ dWn(sl_, 3) @ pl, pr @ dWn(sr_, 3) @ pr, pl @ Wn(sl_, 3) @ pl, pr @ Wr @ pr))
Path(HERE / 'temporal_golden_exact.json').write_text(json.dumps({
    'S57g': S57g, 'subset_of_S87': set(S57g) <= set(S87), 'zero_slack_states_equal_S87_minus_S57g': set(zero) == set(S87) - set(S57g),
    'weights_positive_at_1/phi': pos, 'negative_slacks_at_1/phi': len(neg), 'm_at_1/phi': str(mexpr),
    'C1_at_34/55': float(C1), 'C1_at_34/55_positive_exact': C1 > 0, 'W_SS_PD_at_34/55': pd, 'm_at_34/55': float(mq)}, indent=1) + '\n')
