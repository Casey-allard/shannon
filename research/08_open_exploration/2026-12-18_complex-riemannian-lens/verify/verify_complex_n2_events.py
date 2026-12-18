#!/usr/bin/env python3
"""Independent verifier (shares no code with ../checks/) for the COMPLEX seat's n = 2 event table.

Branch functions are computed by fraction-free Bareiss determinants over Z[s] (SymPy DomainMatrix): det W_SS and
N = -det [[W_SS, 1], [1^T, 0]], m_S = det/N. The supports S21, S20 are the recorded n = 2 branch (C1 certificate),
S16 = S20 minus the 2x2 block {2,3}^2, and S14, S13 are read (as data) from ../checks/complex_n2_transitions.json.
Checks:
  N2a. numer(m_S21 - m_S20) contains the sextic 4s^6-4s^5+3s^4-s^3-5s^2+s+1 exactly twice (tangential: C^1), root in
       [0.5635, 0.5636]; Galois group S6.
  N2b. numer(m_S20 - m_S16) contains s^2+s-1 exactly twice (C^1 junction at 1/phi).
  N2c. det and N of S16 both contain q2 = s^4-s^3+s^2+s-1 squared (cancelled); numer(m_S16 - m_S14) contains q2
       exactly once (transversal: kink); Galois group of q2 is S4.
  N2d. m_S14 = 1/(4s^2-8s+14), m_S13 = (s+1)^2/(9s^2+18s+13); numer(m_S14 - m_S13) contains 4s^3+4s^2-3s-1 exactly
       once (kink), Galois S3.
  N2e. exact KKT validity (weights > 0, outside slacks >= 0) of S20 at 3/5, S16 at 16/25, S14 at 333/500, S13 at 7/10.
  N2f. one-sided slopes at the four points (high precision): equal at the first two, different at the last two.
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error verify_complex_n2_events.py
"""
import itertools
import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
R = sp.ZZ[s]
ST = list(itertools.product(range(7), repeat=2))
S21 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45, 48]
S20 = [x for x in S21 if x != 48]
S16 = [x for x in S20 if ST[x] not in [(2, 2), (2, 3), (3, 2), (3, 3)]]
ev = json.loads((HERE.parent / 'checks' / 'complex_n2_transitions.json').read_text())['events']
S14 = sorted(7 * a + b for a, b in ev[2]['new'])
S13 = sorted(7 * a + b for a, b in ev[3]['new'])
assert len(S14) == 14 and len(S13) == 13 and sorted(7 * a + b for a, b in ev[2]['old']) == S16


def ex(i, j):
    e = 0
    for u, v in zip(ST[i], ST[j]):
        d = (u - v) % 7
        if d in (1, 6):
            e += 1
        elif d:
            return None
    return e


def ent(i, j):
    e = ex(i, j)
    return R.zero if e is None else R.from_sympy(s ** e)


def branch(S):
    k = len(S)
    W = [[ent(i, j) for j in S] for i in S]
    det = DomainMatrix(W, (k, k), R).det()
    B = [row + [R.one] for row in W] + [[R.one] * k + [R.zero]]
    N = -DomainMatrix(B, (k + 1, k + 1), R).det()
    return sp.Poly(R.to_sympy(det), s), sp.Poly(R.to_sympy(N), s)


def mult(P, f):
    f = sp.Poly(f, s)
    k = 0
    while True:
        q, r = sp.div(P, f)
        if not r.is_zero:
            return k
        P, k = q, k + 1


def diffnum(b1, b2):
    d1, n1 = b1
    d2, n2 = b2
    g1, g2 = sp.gcd(d1, n1), sp.gcd(d2, n2)
    return sp.quo(d1, g1) * sp.quo(n2, g2) - sp.quo(d2, g2) * sp.quo(n1, g1)


B = {name: branch(S) for name, S in (('S21', S21), ('S20', S20), ('S16', S16), ('S14', S14), ('S13', S13))}
sext = 4 * s ** 6 - 4 * s ** 5 + 3 * s ** 4 - s ** 3 - 5 * s ** 2 + s + 1
gold = s ** 2 + s - 1
q2 = s ** 4 - s ** 3 + s ** 2 + s - 1
cub = 4 * s ** 3 + 4 * s ** 2 - 3 * s - 1

d = diffnum(B['S21'], B['S20'])
assert mult(d, sext) == 2
assert any(sp.Rational(5635, 10000) <= r <= sp.Rational(5636, 10000) for r in sp.Poly(sext, s).real_roots())
G6 = str(sp.galois_group(sext, s, by_name=True)[0])
print('N2a: sextic appears exactly twice in numer(m_S21 - m_S20); root in [0.5635,0.5636]; Galois %s' % G6)
assert G6.endswith('S6')
d = diffnum(B['S20'], B['S16'])
assert mult(d, gold) == 2
print('N2b: s^2+s-1 appears exactly twice in numer(m_S20 - m_S16): C^1 junction at 1/phi')
assert mult(B['S16'][0], q2) == 2 and mult(B['S16'][1], q2) == 2
d = diffnum(B['S16'], B['S14'])
assert mult(d, q2) == 1
G4 = str(sp.galois_group(q2, s, by_name=True)[0])
print('N2c: q2 divides det_S16 and N_S16 exactly twice each; numer(m_S16 - m_S14) contains q2 once; Galois %s' % G4)
assert G4.endswith('S4')
m14 = sp.cancel(B['S14'][0].as_expr() / B['S14'][1].as_expr())
m13 = sp.cancel(B['S13'][0].as_expr() / B['S13'][1].as_expr())
assert sp.simplify(m14 - 1 / (4 * s ** 2 - 8 * s + 14)) == 0
assert sp.simplify(m13 - (s + 1) ** 2 / (9 * s ** 2 + 18 * s + 13)) == 0
d = diffnum(B['S14'], B['S13'])
assert mult(d, cub) == 1
G3 = str(sp.galois_group(cub, s, by_name=True)[0])
print('N2d: m_S14 = 1/(4s^2-8s+14), m_S13 = (s+1)^2/(9s^2+18s+13); the cubic appears once; Galois %s' % G3)
assert G3.endswith('S3')


def kkt_exact(S, q):
    k = len(S)

    def w(i, j):
        e = ex(i, j)
        return Fraction(0) if e is None else q ** e
    M = [[w(S[a], S[b]) for b in range(k)] + [Fraction(1)] for a in range(k)]
    for c in range(k):
        r = next(r for r in range(c, k) if M[r][c] != 0)
        M[c], M[r] = M[r], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(k):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    z = [M[a][k] for a in range(k)]
    tot = sum(z)
    p = {S[a]: z[a] / tot for a in range(k)}
    m = 1 / tot
    sl = [sum(w(y, x) * px for x, px in p.items()) - m for y in range(49) if y not in p]
    return min(p.values()) > 0 and min(sl) >= 0, m


for name, S, q in (('S20', S20, Fraction(3, 5)), ('S16', S16, Fraction(16, 25)), ('S14', S14, Fraction(333, 500)),
                   ('S13', S13, Fraction(7, 10))):
    ok, m = kkt_exact(S, q)
    assert ok, name
    print('N2e: %s is an exact KKT point at s = %s (weights > 0, slacks >= 0), m = %s' % (name, q, m))

mp.mp.dps = 50


def mfun(b):
    dd, nn = b
    g = sp.gcd(dd, nn)
    a, c = sp.quo(dd, g), sp.quo(nn, g)
    return (lambda x: mp.polyval([mp.mpf(int(t)) for t in a.all_coeffs()], x) / mp.polyval([mp.mpf(int(t)) for t in c.all_coeffs()], x))


for lab, pair, f in (('s*', ('S21', 'S20'), sext), ('1/phi', ('S20', 'S16'), gold), ('q2 root', ('S16', 'S14'), q2),
                     ('cubic root', ('S14', 'S13'), cub)):
    x0 = [r for r in sp.Poly(f, s).real_roots() if 0.55 < r < 0.7][0]
    x0 = mp.mpf(sp.N(x0, 60))
    s1, s2 = mp.diff(mfun(B[pair[0]]), x0), mp.diff(mfun(B[pair[1]]), x0)
    print('N2f: at the %-10s (s = %s) slopes %s | %s  -> %s' % (lab, mp.nstr(x0, 15), mp.nstr(s1, 12), mp.nstr(s2, 12),
                                                                 'equal (C^1)' if abs(s1 - s2) < 1e-20 else 'different (kink)'))
    if lab in ('s*', '1/phi'):
        assert abs(s1 - s2) < 1e-20
    else:
        assert abs(s1 - s2) > 1e-4
print('ALL n = 2 EVENT CHECKS PASSED')
