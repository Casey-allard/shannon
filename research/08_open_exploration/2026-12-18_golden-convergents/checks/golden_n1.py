#!/usr/bin/env python3
"""n = 1 at the golden point: exact formulas for m_1(s) on both sides of s = 1/phi, the kink there, and the exact
values at the Fibonacci convergents of 1/phi, which Cassini's identity turns into Fibonacci expressions."""
import sympy as sp

s = sp.symbols('s')
phi = (1 + sp.sqrt(5)) / 2
W1 = sp.Matrix(7, 7, lambda i, j: 1 if i == j else (s if (i - j) % 7 in (1, 6) else 0))


def m_on(S):
    z = W1.extract(S, S).LUsolve(sp.ones(len(S), 1))
    return sp.factor(sp.simplify(1 / sum(z)))


m5, m4 = m_on([0, 2, 4, 5, 6]), m_on([0, 2, 4, 5])
x = 1 / phi
print('below 1/phi (5 states): m1 =', m5)
print('above 1/phi (4 states): m1 =', m4)
print('both equal', sp.nsimplify(sp.simplify(m5.subs(s, x))), 'at 1/phi; slopes there: %.12f (below) vs %.12f (above)'
      % (sp.N(sp.diff(m5, s).subs(s, x)), sp.N(sp.diff(m4, s).subs(s, x))))
F = [1, 1]
while len(F) < 16:
    F.append(F[-1] + F[-2])
for k in range(2, 13):
    q = sp.Rational(F[k], F[k + 1])
    if q < x:
        val, pred = m5.subs(s, q), sp.Rational(1 + 2 * F[k] * F[k + 1], 1 + 4 * F[k + 1] ** 2)
        form = '(1 + 2F_k F_k+1)/(1 + 4F_k+1^2)'
    else:
        val, pred = m4.subs(s, q), sp.Rational(F[k + 2], 2 * F[k + 3])
        form = 'F_k+2 / (2 F_k+3)'
    assert val == pred, (q, val, pred)
    print('%5d/%-5d %-5s m1 = %-14s = %s   F1 = %.10f' % (F[k], F[k + 1], 'below' if q < x else 'above', val, form, float(1 / val)))
print('limit: m1(1/phi) = (sqrt5 - 1)/4, F1 = 1 + sqrt5 = %.10f' % float(1 + sp.sqrt(5)))
