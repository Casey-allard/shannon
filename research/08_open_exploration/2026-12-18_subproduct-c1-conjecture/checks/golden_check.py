#!/usr/bin/env python3
"""The golden-ratio endpoint (s = 1/phi) in the s-interpolation, two exact facts:

1. n = 1: the 5-state supports of m_1(s) (e.g. {0,2,4,5,6}, which contains the 4-vertex path 4-5-6-0) have
   det W_SS = (s^2 - s - 1)(s^2 + s - 1), which vanishes at s = 1/phi; the n = 1 optimum switches from 5 to 4 states there.
2. n = 3: the 57-state C1 < 0 basin reached from the Wave 6 support-62 witness (steps of 0.0025 from s = 3/5) has,
   at s = 1/phi exactly (arithmetic in Q(sqrt 5)), zero KKT slack at the outside state (5,4,4) and every other
   condition strict. So the basin stops being a KKT point exactly at s = 1/phi.
Also reports the floating-point endpoint of the original support-62 branch under fine tracking (about 0.6059).
"""
import itertools

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

PHI_INV = (5 ** 0.5 - 1) / 2
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]


def Wm(s):
    W1 = np.eye(7) + s * A7
    return np.kron(np.kron(W1, W1), W1)


def kkt(W, S, maxit=400):
    S = set(S)
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        ps = z / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(343)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - 1 / z.sum()
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return tuple(idx.tolist())
    return None


# 1. n = 1 determinant
t = sp.symbols('s')
W1s = sp.Matrix(7, 7, lambda i, j: 1 if i == j else (t if (i - j) % 7 in (1, 6) else 0))
print('n=1, support {0,2,4,5,6}: det W_SS =', sp.factor(W1s.extract([0, 2, 4, 5, 6], [0, 2, 4, 5, 6]).det()))

# 2. n = 3: original support-62 branch under fine tracking
S, end = tuple(S62), None
for s in np.arange(0.6, 0.63, 0.00005):
    r = kkt(Wm(s), S)
    if r is None:
        end = s
        break
    S = r
print('support-62 branch (fine steps of 5e-5): active set first fails at s = %.5f' % end)

# 3. n = 3: the 57-state basin and its exact slack at 1/phi
S = tuple(S62)
for s in np.arange(0.6, 0.61751, 0.0025):
    S = kkt(Wm(s), S)
S57 = list(S)
K = sp.QQ.algebraic_field(sp.sqrt(5))
sv = K.from_sympy((sp.sqrt(5) - 1) / 2)
pw = [K.one, sv, sv * sv, sv * sv * sv]
X = list(itertools.product(range(7), repeat=3))


def w(i, j):
    a = 0
    for u, v in zip(X[i], X[j]):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return K.zero
    return pw[a]


z = [r[0] for r in DomainMatrix([[w(i, j) for j in S57] for i in S57], (57, 57), K)
     .lu_solve(DomainMatrix([[K.one] for _ in S57], (57, 1), K)).to_list()]
tot = sum(z, K.zero)
p = {S57[k]: z[k] / tot for k in range(57)}
m = K.one / tot
slack = {y: sum((w(y, x) * px for x, px in p.items()), K.zero) - m for y in range(343) if y not in p}
zero = [X[y] for y, v in slack.items() if v == K.zero]
print('57-state basin at s = 1/phi (exact in Q(sqrt5)):')
print('  weights all positive:', all(float(K.to_sympy(v)) > 0 for v in p.values()))
print('  outside states with exactly zero slack:', zero)
print('  smallest other slack: %.4e' % min(float(K.to_sympy(v)) for v in slack.values() if v != K.zero))
