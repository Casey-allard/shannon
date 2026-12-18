#!/usr/bin/env python3
"""COMPLEX seat, item 2 at n = 2 (exact): the recorded n = 2 branches S21 (from u1 to s*) and S20 (from s* on).

  * exact integer polynomials det, N, weight numerators u_x and outside-slack numerators sg_y for both supports
    (multi-modular evaluation + interpolation + CRT, checked against an independent Fraction solve at s = 3/5 and
    s = 56/100 and against stability under extra primes);
  * the bordered identity det_S20 * N_S21 - N_S20 * det_S21 = sg_48(S20)^2 and u_48(S21) = -sg_48(S20);
  * the switch point s*: its minimal polynomial, a non-abelian Galois test (unequal factor degrees mod some prime),
    and the C^1 junction there (equal first derivatives, different second derivatives);
  * the complex zeros and poles of m_S20 and m_S21 (after cancelling common factors) and their distance to [u1, 1];
  * factorisation of det_S20 and det_S21 over Q (which real zeros in (0, 1] are path thresholds).
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error complex_branches_n2.py > complex_branches_n2.out.txt
"""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import complex_exactlib as L  # noqa: E402

s = sp.symbols('s')
S21 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45, 48]
S20 = [x for x in S21 if x != 48]
U1 = 1 / (2 * np.cos(np.pi / 7))
OUT = {}


def branch_polys(S, n, primes, npts):
    E = L.adj_exponent_matrix(S, n)
    out, Eout = L.outside_rows(S, n)
    deg = n * len(S) + 2      # entries are s^a with a <= n, so every polynomial here has degree <= n*|S|
    vals, xss = [], []
    for p in primes:
        xs = np.arange(1, npts + 1, dtype=np.int64) * 7919 % p
        det, N, u, sg, ok = L.eval_branch_modp_safe(E, Eout, xs, p)
        assert ok.all()
        vals.append(np.column_stack([det, N, u, sg]))
        xss.append(xs.tolist())
    cols = L.interp_poly_columns(vals, xss, primes, deg)
    # extra-point check: the interpolant must reproduce the remaining evaluation points mod p
    for vals_p, xs, p in zip(vals, xss, primes):
        for col in range(vals_p.shape[1]):
            c = [x % p for x in cols[col]]
            for xi, yi in zip(xs[deg + 1:], vals_p[deg + 1:, col]):
                v = 0
                for cc in reversed(c):
                    v = (v * xi + cc) % p
                assert v == int(yi) % p
    P = [sp.Poly(list(reversed(c)), s) if any(c) else sp.Poly(0, s) for c in cols]
    k = len(S)
    return {'S': S, 'out': out, 'det': P[0], 'N': P[1], 'u': P[2:2 + k], 'sg': P[2 + k:]}


def fraction_solve(S, n, q):
    X = L.states(n)

    def w(x, y):
        v = Fr(1)
        for a, b in zip(X[x], X[y]):
            d = (a - b) % 7
            if d in (1, 6):
                v *= q
            elif d:
                return Fr(0)
        return v
    k = len(S)
    M = [[w(S[i], S[j]) for j in range(k)] + [Fr(1)] for i in range(k)]
    for c in range(k):
        r = next(r for r in range(c, k) if M[r][c] != 0)
        M[c], M[r] = M[r], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(k):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    z = [M[i][k] for i in range(k)]
    return 1 / sum(z), [zi / sum(z) for zi in z]


B = {}
for name, S in (('S21', S21), ('S20', S20)):
    b3 = branch_polys(S, 2, L.PRIMES[:3], 140)
    b4 = branch_polys(S, 2, L.PRIMES[:4], 140)
    same = all((x - y).is_zero for x, y in zip([b3['det'], b3['N']] + b3['u'] + b3['sg'], [b4['det'], b4['N']] + b4['u'] + b4['sg']))
    assert same, name
    for q in (Fr(3, 5), Fr(56, 100)):
        m_exact, p_exact = fraction_solve(S, 2, q)
        qq = sp.Rational(q.numerator, q.denominator)
        m_poly = sp.Rational(b4['det'].eval(qq)) / sp.Rational(b4['N'].eval(qq))
        assert m_poly == sp.Rational(m_exact.numerator, m_exact.denominator), (name, q)
        for i in range(len(S)):
            assert sp.Rational(b4['u'][i].eval(qq)) / sp.Rational(b4['N'].eval(qq)) == sp.Rational(p_exact[i].numerator, p_exact[i].denominator)
    B[name] = b4
    print('%s: deg det = %d, deg N = %d; stable under a 4th prime; m and all weights match an exact Fraction solve at'
          ' s = 3/5 and 56/100 (m(3/5) = %s)' % (name, b4['det'].degree(), b4['N'].degree(), sp.Rational(b4['det'].eval(sp.Rational(3, 5))) / sp.Rational(b4['N'].eval(sp.Rational(3, 5)))))

b21, b20 = B['S21'], B['S20']
i48 = b20['out'].index(48)
sg48 = b20['sg'][i48]
lhs = b20['det'] * b21['N'] - b20['N'] * b21['det']
assert (lhs - sg48 ** 2).is_zero
assert (b21['u'][S21.index(48)] + sg48).is_zero
print('\nidentity det_S20 N_S21 - N_S20 det_S21 = sg_48(S20)^2: exact;  u_48(S21) = -sg_48(S20): exact')

# the switch point s*
fl = sp.factor_list(sg48.as_expr())
print('sg_48(S20) factors over Q:', [(sp.degree(f, s), e) for f, e in fl[1]])
star = None
for f, e in fl[1]:
    for r in sp.Poly(f, s).intervals(eps=sp.Rational(1, 10 ** 18)):
        (lo, hi), mult = r
        if lo >= sp.Rational(5635, 10000) and hi <= sp.Rational(5636, 10000):
            star = (sp.Poly(f, s), lo, hi, e)
assert star is not None
fstar, lo, hi, e = star
print('s* lies in [%s, %s] (width < 1e-18), a simple root (multiplicity %d) of an irreducible factor of degree %d'
      % (float(lo), float(hi), e, fstar.degree()))
OUT['s_star'] = [str(lo), str(hi)]
OUT['s_star_minpoly_degree'] = fstar.degree()
# Galois: Q(s*) normal would force equal factor degrees mod every unramified prime
disc = sp.discriminant(fstar)
pattern_found = None
for p in sp.primerange(3, 400):
    if disc % p == 0 or fstar.LC() % p == 0:
        continue
    fp = sp.Poly(fstar.as_expr(), s, modulus=p)
    degs = sorted(sp.degree(g, s) for g, m in fp.factor_list()[1] for _ in range(m))
    if len(set(degs)) > 1:
        pattern_found = (p, degs)
        break
print('mod %d the minimal polynomial of s* factors with degrees %s (unequal) -> Q(s*) is not a normal field, so s* is'
      ' not in any abelian (cyclotomic) extension' % pattern_found)
assert pattern_found is not None
OUT['s_star_nonabelian_witness'] = {'p': int(pattern_found[0]), 'degrees': [int(d) for d in pattern_found[1]]}
OUT['s_star_minpoly'] = str(fstar.as_expr())
print('minimal polynomial of s*:', fstar.as_expr())

mp.mp.dps = 60


def mpoly(P):
    return [mp.mpf(int(c)) for c in P.all_coeffs()]


def ev(P, x):
    return mp.polyval(mpoly(P), x)


def dev(P, x, k=1):
    return mp.polyval(mpoly(P.diff(s) if k == 1 else P.diff(s).diff(s)), x)


sstar = mp.findroot(lambda x: ev(fstar, x), (mp.mpf(lo) + mp.mpf(hi)) / 2)


def derivs(b, x):
    # exact quotient-rule polynomials for m = det/N, m', m'' evaluated at x
    D, N = b['det'], b['N']
    n1, d1_ = D.diff(s) * N - D * N.diff(s), N ** 2
    n2, d2_ = n1.diff(s) * d1_ - n1 * d1_.diff(s), d1_ ** 2
    return ev(D, x) / ev(N, x), ev(n1, x) / ev(d1_, x), ev(n2, x) / ev(d2_, x)


m20 = lambda x: ev(b20['det'], x) / ev(b20['N'], x)
r21, r20 = derivs(b21, sstar), derivs(b20, sstar)
d1 = [r21[1], r20[1]]
d2 = [r21[2], r20[2]]
assert abs(r21[0] - r20[0]) < mp.mpf(10) ** -50
print('at s* = %s:  m = %s (both);  m\' = %s (S21) vs %s (S20);  m\'\' = %s vs %s'
      % (mp.nstr(sstar, 20), mp.nstr(m20(sstar), 15), mp.nstr(d1[0], 15), mp.nstr(d1[1], 15), mp.nstr(d2[0], 12), mp.nstr(d2[1], 12)))
print('det_S21(s*) = %s, det_S20(s*) = %s (both nonzero) -> C^1 junction: no kink at s*, only a jump in the second derivative'
      % (mp.nstr(ev(b21['det'], sstar), 8), mp.nstr(ev(b20['det'], sstar), 8)))
assert abs(d1[0] - d1[1]) < mp.mpf(10) ** -40 and abs(d2[0] - d2[1]) > mp.mpf(10) ** -6
OUT['C1_junction_at_s_star'] = {'m': float(m20(sstar)), 'slope': float(d1[0]), 'second_derivs': [float(d2[0]), float(d2[1])]}

# zeros/poles of the branch functions
print('\nsingularities of the branch functions (after cancelling gcd(det, N)):')
for name in ('S21', 'S20'):
    b = B[name]
    g = sp.gcd(b['det'], b['N'])
    num = sp.quo(b['det'], g)
    den = sp.quo(b['N'], g)
    gfac = sp.factor_list(g.as_expr())[1]
    dfac = sp.factor_list(b['det'].as_expr())[1]
    def rr01(f):
        return ['%.6f' % float(r) for r in sp.Poly(f, s).real_roots() if 0 < r <= 1]
    print(' %s: det = product of' % name)
    for f, mlt in dfac:
        print('        (%s)^%d   real roots in (0,1]: %s' % (f, mlt, rr01(f)))
    print('     cancelled common factors of det and N: %s' % ', '.join('(%s)^%d' % (f, m) for f, m in gfac))
    OUT[name + '_det_factors'] = [[str(f), int(mlt), rr01(f)] for f, mlt in dfac]
    OUT[name + '_cancelled'] = [[str(f), int(mlt)] for f, mlt in gfac]
    rec = {}
    for lab, P in (('zeros', num), ('poles', den)):
        rts = mp.polyroots(mpoly(P), maxsteps=400, extraprec=400) if P.degree() > 0 else []
        real = sorted(float(mp.re(r)) for r in rts if abs(mp.im(r)) < mp.mpf(10) ** -30)
        cplx = [r for r in rts if abs(mp.im(r)) >= mp.mpf(10) ** -30]

        def dist(r):
            x, y = float(mp.re(r)), abs(float(mp.im(r)))
            return float(np.hypot(max(U1 - x, 0, x - 1), y))
        cplx.sort(key=dist)
        rec[lab] = {'degree': P.degree(), 'real': real, 'nonreal_nearest': [[float(mp.re(r)), float(mp.im(r)), dist(r)] for r in cplx[:6]]}
        print('     %s: degree %d; real: %s; nearest non-real to [u1,1]: %s' % (
            lab, P.degree(), ['%.6f' % r for r in real],
            ['%.4f%+.4fi (d=%.4f)' % (float(mp.re(r)), float(mp.im(r)), dist(r)) for r in cplx[:4]]))
    OUT[name] = rec
Path(__file__).with_suffix('.json').write_text(json.dumps(OUT, indent=1) + '\n')
print('wrote', Path(__file__).with_suffix('.json').name)
