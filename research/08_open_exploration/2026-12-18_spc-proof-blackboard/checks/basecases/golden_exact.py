#!/usr/bin/env python3
"""Exact check in Q(sqrt 5) at s = 1/phi = (sqrt5 - 1)/2: the n = 2 minimiser's support S20 degenerates there.

At n = 1 the P4 block I + sA(P4) has determinant (s^2+s-1)(s^2-s-1), singular exactly at s = 1/phi; the strict
local minimiser switches from P4+K1 to P2+2K1 there (n1_symbolic.py). This script checks, with exact arithmetic
in the field Q(sqrt 5) (SymPy DomainMatrix over QQ<sqrt5>), that the KKT solution of the recorded n = 2 branch
support S20 (W_SS p = m 1, 1^T p = 1) has four weights EXACTLY zero at s = 1/phi (the 2 x 2 block
{2,3} x {2,3}), all others > 0, and all off-support slacks > 0. Signs of elements a + b sqrt5 are decided exactly (compare a^2 and 5 b^2).
"""
import itertools

import sympy as sp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix

K = QQ.algebraic_field(sp.sqrt(5))
r5 = K.from_sympy(sp.sqrt(5))
s = (r5 - K.one) / K(2)
assert s * s + s - K.one == K.zero                      # s = 1/phi


def sign(x):
    """Exact sign of x = a + b sqrt5 in Q(sqrt5)."""
    c = x.to_list() if hasattr(x, 'to_list') else x.rep.to_list()
    # ANP coefficients, highest degree first: [b, a] or [a] or []
    if len(c) == 0:
        return 0
    if len(c) == 1:
        a, b = QQ.to_sympy(c[0]), 0
    else:
        b, a = QQ.to_sympy(c[0]), QQ.to_sympy(c[1])
    a, b = sp.Rational(a), sp.Rational(b)
    if a >= 0 and b >= 0:
        return 0 if (a == 0 and b == 0) else 1
    if a <= 0 and b <= 0:
        return -1
    # opposite signs: compare a^2 with 5 b^2
    if a > 0:
        return 1 if a * a > 5 * b * b else (-1 if a * a < 5 * b * b else 0)
    return 1 if 5 * b * b > a * a else (-1 if 5 * b * b < a * a else 0)


def adj(u, v):
    return (u - v) % 7 in (1, 6)


def w2(i, j):
    a1, b1 = divmod(i, 7)
    a2, b2 = divmod(j, 7)
    w = K.one
    for u, v in ((a1, a2), (b1, b2)):
        if u == v:
            continue
        if adj(u, v):
            w = w * s
        else:
            return K.zero
    return w


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
k = len(S20)
M = DomainMatrix([[w2(i, j) for j in S20] for i in S20], (k, k), K)
z = M.lu_solve(DomainMatrix([[K.one] for _ in range(k)], (k, 1), K)).to_list()
z = [row[0] for row in z]
tot = sum(z[1:], z[0])
p = [zi / tot for zi in z]
m = K.one / tot
signs = [sign(pi) for pi in p]
zero_at = [S20[i] for i in range(k) if signs[i] == 0]
print('S20 at s = 1/phi: m =', K.to_sympy(m), '=', float(sp.N(K.to_sympy(m))))
print('weights: %d positive, %d zero (state %s = (x1,x2) %s), %d negative'
      % (signs.count(1), signs.count(0), zero_at, [divmod(i, 7) for i in zero_at], signs.count(-1)))
off = []
for y in range(49):
    if y in S20:
        continue
    v = sum([w2(y, j) * p[t] for t, j in enumerate(S20)], K.zero) - m
    off.append(sign(v))
print('off-support slacks: %d positive, %d zero, %d negative' % (off.count(1), off.count(0), off.count(-1)))
assert signs.count(0) == 4 and signs.count(-1) == 0 and off.count(1) == 49 - k
print('EXACT: the n = 2 branch support S20 loses exactly the 2x2 block {2,3}x{2,3} at s = 1/phi; m on it =',
      sp.nsimplify(K.to_sympy(m)))
