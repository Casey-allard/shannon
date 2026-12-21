#!/usr/bin/env python3
"""Cvetkovic inertia / shifted-spectral bound on C7^n (exact eigen-count DP).

A_{C7^n}+I = (A_{C7}+I)^{tensor n}.  Eigenvalues of A_{C7}+I:
  v0=3 (mult 1), v1=1+2cos(2pi/7) (mult 2), v2=1+2cos(4pi/7) (mult 2),
  v3=1+2cos(6pi/7) (mult 2), with v1,v2,v3 roots of x^3-2x^2-x+1=0.
Eigenvalues of A_{C7^n} are P-1 with P=prod v_j^{m_j}.
Cvetkovic bound B_n = n_0 + min(n_+,n_-), where n_+/n_-/n0 count P>1,
P<1, P=1.  The shifted scalar bound min_c n_+(I+cA) equals B_n (as c->0+/-).
"""
import json
import math
import os
from decimal import Decimal, getcontext
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
getcontext().prec = 100

# Newton refinement of the three cubic roots in high precision
poly = lambda x: x ** 3 - 2 * x ** 2 - x + 1
dpoly = lambda x: 3 * x ** 2 - 4 * x - 1


def refine(x0):
    x = Decimal(str(x0))
    for _ in range(80):
        x = x - poly(x) / dpoly(x)
    return x


roots_float = [1 + 2 * math.cos(2 * math.pi * k / 7) for k in (1, 2, 3)]
VR = [Decimal(3)] + [refine(x) for x in roots_float]
# check roots
for v in VR[1:]:
    assert abs(poly(v)) < Decimal('1e-80')


# exact arithmetic in Z[alpha]/(alpha^3-2alpha^2-alpha+1)
# v1 = alpha, v2 = alpha^2 - 2 alpha, v3 = 2 + alpha - alpha^2.
# multiplication reduction: alpha^3 = 2 alpha^2 + alpha - 1,
# alpha^4 = 5 alpha^2 + alpha - 2.
def fmul(x, y):
    a0, a1, a2 = x
    b0, b1, b2 = y
    c0 = a0 * b0
    c1 = a0 * b1 + a1 * b0
    c2 = a0 * b2 + a1 * b1 + a2 * b0
    c3 = a1 * b2 + a2 * b1
    c4 = a2 * b2
    return (c0 - c3 - 2 * c4, c1 + c3 + c4, c2 + 2 * c3 + 5 * c4)


def fpow(x, e):
    out = (1, 0, 0)
    b = x
    while e:
        if e & 1:
            out = fmul(out, b)
        b = fmul(b, b)
        e >>= 1
    return out


def counts(n):
    npos = nneg = nzero = 0
    n_fact = math.factorial(n)
    val_pows = {0: [fpow((3, 0, 0), i) for i in range(n + 1)],
                1: [fpow((0, 1, 0), i) for i in range(n + 1)],
                2: [fpow((0, -2, 1), i) for i in range(n + 1)],
                3: [fpow((2, 1, -1), i) for i in range(n + 1)]}
    alpha_dec = refine(roots_float[0])
    for m0 in range(n + 1):
        for m1 in range(n - m0 + 1):
            for m2 in range(n - m0 - m1 + 1):
                m3 = n - m0 - m1 - m2
                mult = (n_fact // (math.factorial(m0) * math.factorial(m1)
                                   * math.factorial(m2) * math.factorial(m3)))
                ways = mult * (2 ** (m1 + m2 + m3))
                prod = fmul(fmul(val_pows[0][m0], val_pows[1][m1]),
                            fmul(val_pows[2][m2], val_pows[3][m3]))
                coeff = (prod[0] - 1, prod[1], prod[2])
                if coeff == (0, 0, 0):
                    nzero += ways
                    continue
                # exact nonzero algebraic integer: determine sign by high precision evaluation
                val = Decimal(coeff[0]) + Decimal(coeff[1]) * alpha_dec + Decimal(coeff[2]) * alpha_dec ** 2
                if abs(val) < Decimal('1e-50'):
                    # raise precision if ever needed
                    getcontext().prec *= 2
                    alpha_dec = refine(roots_float[0])
                    val = Decimal(coeff[0]) + Decimal(coeff[1]) * alpha_dec + Decimal(coeff[2]) * alpha_dec ** 2
                if val > 0:
                    npos += ways
                else:
                    nneg += ways
    return npos, nneg, nzero


def main():
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    rows = []
    for n in range(1, 31):
        npos, nneg, nzero = counts(n)
        total = 7 ** n
        assert npos + nneg + nzero == total
        B = nzero + min(npos, nneg)
        rows.append(dict(n=n, total=total, n_plus=npos, n_minus=nneg, n_zero=nzero,
                         inertia_bound=B, root=B ** (1.0 / n),
                         bound_over_theta_n=B / (theta ** n),
                         plus_fraction=npos / total, minus_fraction=nneg / total))
        if n <= 16 or n % 5 == 0:
            print(n, 'n+', npos, 'n-', nneg, 'n0', nzero, 'B', B,
                  'B^(1/n)', round(B ** (1.0 / n), 6),
                  'B/theta^n', round(B / (theta ** n), 4), flush=True)
    # exact small-graph calibration of Cvetkovic on C5, C7, C7bar
    cal = {}
    for name, n, edge_dist in [('C5', 5, [1]), ('C7', 7, [1])]:
        vals = [2 * math.cos(2 * math.pi * k / n) for k in range(n)]
        npos = sum(v > 1e-10 for v in vals)
        nneg = sum(v < -1e-10 for v in vals)
        n0 = n - npos - nneg
        cal[name] = dict(n=n, n_plus=npos, n_minus=nneg, n_zero=n0,
                         inertia=n0 + min(npos, nneg),
                         alpha=3 if n == 7 else 2)
    # C7bar adjacency: J-I-A7
    vals_bar = []
    A7 = np.zeros((7, 7))
    for i in range(7):
        A7[i, (i + 1) % 7] = A7[(i + 1) % 7, i] = 1
    Abar = np.ones((7, 7)) - np.eye(7) - A7
    ev = np.linalg.eigvalsh(Abar)
    npos = int(np.sum(ev > 1e-8)); nneg = int(np.sum(ev < -1e-8)); n0 = 7 - npos - nneg
    cal['C7bar'] = dict(eigs=[float(x) for x in ev], n_plus=npos, n_minus=nneg,
                        n_zero=n0, inertia=n0 + min(npos, nneg), alpha=2)
    out = dict(theta_C7=theta, theta_powers={str(n): theta ** n for n in range(1, 11)},
               rows=rows, small_graph_calibration=cal,
               note=('Cvetkovic inertia bound B_n=min(n_+,n_-) (no zero eigenvalues) is >=21 at n=2, '
                     'already > theta^2=11.0069; fractions n+/7^n, n-/7^n tend to 1/2 and B_n^(1/n)->7>theta. '
                     'The shifted scalar bound min_c n_+(I+cA_n) equals this Cvetkovic bound.'))
    with open(os.path.join(OUT, '02_inertia_bounds.json'), 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
