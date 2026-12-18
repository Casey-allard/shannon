#!/usr/bin/env python3
"""Exact check in Q(sqrt 5) at s = 1/phi of how the recorded n = 3 branches end (end supports from golden_check.py).

For the end-of-branch support of the W6 witness branch and of the S65 branch (golden_end_supports.json) we solve
W_SS z = 1 exactly over Q(sqrt5) at s = 1/phi, and decide exactly the signs of every weight and every
off-support slack. If W_SS is singular there we report its exact rank instead. For p* (S87) we compute the exact rank of W_SS at
s = 1/phi.
"""
import json
from pathlib import Path

import sympy as sp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix

K = QQ.algebraic_field(sp.sqrt(5))
r5 = K.from_sympy(sp.sqrt(5))
s = (r5 - K.one) / K(2)
assert s * s + s - K.one == K.zero


def sign(x):
    c = x.to_list()
    if not c:
        return 0
    if len(c) == 1:
        a, b = sp.Rational(QQ.to_sympy(c[0])), sp.Integer(0)
    else:
        b, a = sp.Rational(QQ.to_sympy(c[0])), sp.Rational(QQ.to_sympy(c[1]))
    if a >= 0 and b >= 0:
        return 0 if (a == 0 and b == 0) else 1
    if a <= 0 and b <= 0:
        return -1
    lhs, rhs = a * a, 5 * b * b
    if a > 0:
        return 1 if lhs > rhs else (-1 if lhs < rhs else 0)
    return 1 if rhs > lhs else (-1 if rhs < lhs else 0)


def w3(i, j):
    w = K.one
    for _ in range(3):
        i, u = divmod(i, 7)
        j, v = divmod(j, 7)
        d = (u - v) % 7
        if d == 0:
            continue
        if d in (1, 6):
            w = w * s
        else:
            return K.zero
    return w


ends = json.loads(Path(__file__).with_name('golden_end_supports.json').read_text())
for name in ('witness S62 branch', 'S65 branch'):
    S = ends[name]
    k = len(S)
    M = DomainMatrix([[w3(i, j) for j in S] for i in S], (k, k), K)
    rk = M.rank()
    if rk < k:
        print('%s (|S| = %d) at s = 1/phi: W_SS is singular, exact rank %d (nullity %d)' % (name, k, rk, k - rk),
              flush=True)
        continue
    z = [row[0] for row in M.lu_solve(DomainMatrix([[K.one] for _ in range(k)], (k, 1), K)).to_list()]
    tot = sum(z[1:], z[0])
    p = [zi / tot for zi in z]
    m = K.one / tot
    ws = [sign(v) for v in p]
    sl = []
    for y in range(343):
        if y in S:
            continue
        v = sum([w3(y, j) * p[t] for t, j in enumerate(S) if w3(y, j) != K.zero], K.zero) - m
        sl.append((sign(v), y))
    zeros = [y for sg, y in sl if sg == 0]
    print('%s (|S| = %d) at s = 1/phi: weights +%d 0:%d -%d; slacks +%d 0:%d -%d (zero-slack states %s); m = %.15f'
          % (name, k, ws.count(1), ws.count(0), ws.count(-1), sum(1 for g, _ in sl if g == 1), len(zeros),
             sum(1 for g, _ in sl if g == -1), zeros, float(sp.N(K.to_sympy(m), 30))), flush=True)
S87 = ends['p* S87']
M = DomainMatrix([[w3(i, j) for j in S87] for i in S87], (87, 87), K)
print('p* S87: exact rank of W_SS at s = 1/phi =', M.rank(), 'of 87', flush=True)
