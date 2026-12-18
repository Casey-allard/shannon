#!/usr/bin/env python3
"""GEOMETRY seat, item 1: signature of the Gram matrix W_s = I + s A as a function of real s.

Exact part (SymPy):
  * C7: eigenvalues 1 + 2 s cos(2 pi k / 7); the four critical values -1/(2cos(2pi/7)), -1/2, u1 = 1/(2cos(pi/7)),
    u2 = 1/(2cos(3pi/7)); inertia on every interval, checked by exact real-root isolation of the characteristic
    polynomial at a rational point of each interval (no use of the closed form).
  * rank of W_s at u1 and u2 computed exactly in the number field Q(cos(2pi/7)) (DomainMatrix).
  * C5: same with the critical value 1/phi; rank 3 at 1/phi exactly in Q(sqrt5).
Numerical part: number of negative eigenvalues of W_s^{tensor n} for n = 1..4 at several s, against the formula
  N_-(n) = (7^n - 3^n)/2 on (u1, u2) and (7^n - (-1)^n)/2 for s > u2; rank 5^n at s = u1.
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error geometry_signature.py  (writes geometry_signature.json)
"""
import json
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

OUT = Path(__file__).with_suffix('.json')
s = sp.symbols('s')


def cyc(n, t):
    return sp.Matrix(n, n, lambda i, j: 1 if i == j else (t if (i - j) % n in (1, n - 1) else 0))


def inertia_exact(M):
    """Exact inertia (n_+, n_-, n_0) of a rational symmetric matrix via real-root isolation of its charpoly."""
    x = sp.symbols('x')
    P = sp.Poly(M.charpoly(x).as_expr(), x)
    roots = sp.real_roots(P)                      # with multiplicity, exact CRootOf / rationals
    assert len(roots) == M.shape[0]               # symmetric => all real
    npos = sum(1 for r in roots if r.is_positive)
    nneg = sum(1 for r in roots if r.is_negative)
    nzero = sum(1 for r in roots if r.is_zero)
    assert npos + nneg + nzero == M.shape[0]
    return npos, nneg, nzero


res = {}

# ---------------- C7 ----------------
u1 = 1 / (2 * sp.cos(sp.pi / 7))
u2 = 1 / (2 * sp.cos(3 * sp.pi / 7))
# the zero of 1 + 2 s cos(2 pi k/7) is s = -1/(2cos(2 pi k/7)); k = 0 | 1,6 | 2,5 | 3,4 give four distinct values
crit = sorted([sp.Rational(-1, 2), -1 / (2 * sp.cos(2 * sp.pi / 7)), u2, u1], key=lambda e: float(e))
crit_f = [float(e) for e in crit]
for k in range(7):   # every k gives one of the four values
    assert min(abs(float(-1 / (2 * sp.cos(2 * sp.pi * k / 7))) - v) for v in crit_f) < 1e-14
assert abs(float(u1) - crit_f[2]) < 1e-15 and abs(float(u2) - crit_f[3]) < 1e-15
# minimal polynomial check: u1, u2 and -1/(2cos(2pi/7)) are the three roots of u^3 - 2u^2 - u + 1
mp = [sp.minimal_polynomial(e, s) for e in crit]
res['C7_critical_values'] = {'values': crit_f, 'minimal_polynomials': [str(m) for m in mp]}
print('C7 critical s (where an eigenvalue of I+sA vanishes):', ['%.12f' % v for v in crit_f], 'min polys:', set(map(str, mp)))

tests = {'(-inf,-0.8019)': sp.Rational(-1), '(-0.8019,-1/2)': sp.Rational(-7, 10), 's=-1/2': sp.Rational(-1, 2),
         '(-1/2,u1)': sp.Rational(1, 2), '(-1/2,u1) at 0': sp.Integer(0), '(u1,u2) at 3/5': sp.Rational(3, 5),
         '(u1,u2) at 1/phi-ish 309/500': sp.Rational(309, 500), '(u1,u2) at 1': sp.Integer(1), '(u1,u2) at 2': sp.Integer(2),
         '(u2,inf) at 5/2': sp.Rational(5, 2)}
res['C7_inertia_exact'] = {}
for name, t in tests.items():
    ine = inertia_exact(cyc(7, t))
    res['C7_inertia_exact'][name] = ine
    print('C7 s=%-6s %-30s inertia (n+, n-, n0) = %s' % (t, name, ine))

# exact rank at u1 and u2 in K = Q(cos 2pi/7)
K = sp.QQ.algebraic_field(sp.cos(2 * sp.pi / 7))
cK = K.from_sympy(sp.cos(2 * sp.pi / 7))
cos6 = 4 * cK ** 3 - 3 * cK                       # cos(6pi/7) by the triple-angle formula
cos4 = 2 * cK ** 2 - 1                            # cos(4pi/7)
u1K = -K.one / (2 * cos6)                         # u1 = -1/(2cos(6pi/7)) = 1/(2cos(pi/7))
u2K = -K.one / (2 * cos4)                         # u2 = -1/(2cos(4pi/7)) = 1/(2cos(3pi/7))
assert abs(float(K.to_sympy(u1K)) - float(u1)) < 1e-14 and abs(float(K.to_sympy(u2K)) - float(u2)) < 1e-14


def WK(t, n=7):
    return DomainMatrix([[K.one if i == j else (t if (i - j) % n in (1, n - 1) else K.zero) for j in range(n)]
                         for i in range(n)], (n, n), K)


r1, r2 = WK(u1K).rank(), WK(u2K).rank()
res['C7_rank_at_u1_exact'] = r1
res['C7_rank_at_u2_exact'] = r2
print('C7 exact rank of I + u1 A = %d, of I + u2 A = %d (in Q(cos 2pi/7))' % (r1, r2))
# at u1 the eigenvalues are 1 + 2 u1 cos(2 pi k/7) >= 0 (PSD); at u2 two are negative -> signature (3,2,2)
eig_u1 = [1 + 2 * u1K * x for x in (K.one, cK, cos4, cos6)]
eig_u2 = [1 + 2 * u2K * x for x in (K.one, cK, cos4, cos6)]
res['C7_eigs_at_u1 (k=0,1,2,3)'] = [float(K.to_sympy(e)) for e in eig_u1]
res['C7_eigs_at_u2 (k=0,1,2,3)'] = [float(K.to_sympy(e)) for e in eig_u2]
assert eig_u1[3] == K.zero and eig_u2[2] == K.zero
print('C7 eigenvalues (k=0,1,2,3; k and 7-k equal) at u1:', ['%.6f' % v for v in res['C7_eigs_at_u1 (k=0,1,2,3)']])
print('C7 eigenvalues at u2:', ['%.6f' % v for v in res['C7_eigs_at_u2 (k=0,1,2,3)']])

# ---------------- C5 ----------------
phi = (1 + sp.sqrt(5)) / 2
KQ5 = sp.QQ.algebraic_field(sp.sqrt(5))
ph_inv = KQ5.from_sympy(1 / phi)
W5 = DomainMatrix([[KQ5.one if i == j else (ph_inv if (i - j) % 5 in (1, 4) else KQ5.zero) for j in range(5)] for i in range(5)],
                  (5, 5), KQ5)
res['C5_rank_at_1/phi_exact'] = W5.rank()
res['C5_inertia_exact'] = {str(t): inertia_exact(cyc(5, t)) for t in (sp.Rational(1, 2), sp.Rational(3, 5), sp.Rational(5, 8),
                                                                    sp.Rational(2, 3), sp.Integer(1), sp.Integer(3), sp.Rational(-1, 2),
                                                                    sp.Rational(-1), sp.Rational(-2))}
print('C5 exact rank of I + A/phi =', res['C5_rank_at_1/phi_exact'])
for k, v in res['C5_inertia_exact'].items():
    print('C5 s=%-5s inertia %s' % (k, v))

# ---------------- tensor powers (numerical) ----------------
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
u1f, u2f = float(u1), float(u2)
rows = []
for n in (1, 2, 3, 4):
    for sv in (u1f, 0.56, 0.6, (5 ** 0.5 - 1) / 2, 0.8, 1.0, 2.0, 2.5):
        W1 = np.eye(7) + sv * A7
        W = W1
        for _ in range(n - 1):
            W = np.kron(W, W1)
        ev = np.linalg.eigvalsh(W)
        # compare with the product formula (eigenvalues of a Kronecker power are products), then count signs
        lam = 1 + 2 * sv * np.cos(2 * np.pi * np.arange(7) / 7)
        prod = lam
        for _ in range(n - 1):
            prod = np.multiply.outer(prod, lam).ravel()
        assert np.abs(np.sort(prod) - ev).max() < 1e-10 * max(1.0, abs(ev).max())
        # smallest genuine |eigenvalue| is |lambda_3|^n ~ 7e-9 at s = 0.56, n = 4; numerical error ~ 1e-13
        tol = 1e-11 * max(1.0, abs(ev).max())
        npos, nneg, nzero = int((ev > tol).sum()), int((ev < -tol).sum()), int((abs(ev) <= tol).sum())
        if abs(sv - u1f) < 1e-15:
            pred = (5 ** n, 0, 7 ** n - 5 ** n)
        elif sv < u2f:
            pred = ((7 ** n + 3 ** n) // 2, (7 ** n - 3 ** n) // 2, 0)
        else:
            pred = ((7 ** n + (-1) ** n) // 2, (7 ** n - (-1) ** n) // 2, 0)
        ok = (npos, nneg, nzero) == pred
        rows.append({'n': n, 's': sv, 'inertia': [npos, nneg, nzero], 'predicted': list(pred), 'match': ok,
                     'min_eig': float(ev.min())})
        print('n=%d s=%.6f inertia=(%d,%d,%d) predicted=%s %s' % (n, sv, npos, nneg, nzero, pred, 'OK' if ok else 'MISMATCH'))
        assert ok
res['tensor_power_inertia'] = rows
res['formula'] = 'on (u1, u2): N_- = (7^n - 3^n)/2, N_+ = (7^n + 3^n)/2; at u1: rank 5^n PSD; above u2: N_- = (7^n - (-1)^n)/2'
OUT.write_text(json.dumps(res, indent=1, default=str) + '\n')
print('wrote', OUT.name)
