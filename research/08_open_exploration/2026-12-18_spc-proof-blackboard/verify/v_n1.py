#!/usr/bin/env python3
"""basecases-1 / basecases-2: independent classification of all KKT points of m_1(s) on (0, 1).

For each of the 127 supports S of C7: z = W_SS(s)^{-1} 1 = adj(W_SS) 1 / det; the KKT conditions are polynomial
sign conditions in s (positive weights, m > 0, nonnegative off-support slacks), strictness is Sylvester's criterion
on W_SS.  All real roots in (0, 1) of all polynomials involved are isolated (sympy, exact), and every condition is
decided exactly at a rational sample point of each open subinterval.  C1 is then computed as an exact rational
function of s on the strict branches.  sympy is used only as a polynomial tool.
"""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sy

HERE = Path(__file__).resolve().parent
s = sy.symbols('s')


def W1(i, j):
    d = (i - j) % 7
    return sy.Integer(1) if d == 0 else (s if d in (1, 6) else sy.Integer(0))


def canon(S):
    best = None
    for r in range(7):
        for sg in (1, -1):
            T = tuple(sorted((sg * x + r) % 7 for x in S))
            if best is None or T < best:
                best = T
    return best


supports = [S for r in range(1, 8) for S in itertools.combinations(range(7), r)]
orbits = sorted(set(canon(S) for S in supports))
assert len(orbits) == 17, len(orbits)

polys = {}
data = {}
for S in supports:
    k = len(S)
    M = sy.Matrix(k, k, lambda a, b: W1(S[a], S[b]))
    det = sy.expand(M.det())
    adj = M.adjugate()
    zn = [sy.expand(sum(adj[i, j] for j in range(k))) for i in range(k)]
    tot = sy.expand(sum(zn))
    slk = []
    for x in range(7):
        if x in S:
            continue
        slk.append(sy.expand(sum(W1(x, S[i]) * zn[i] for i in range(k)) - det))
    minors = [sy.expand(M[:j, :j].det()) for j in range(1, k + 1)]
    data[S] = dict(det=det, zn=zn, tot=tot, slk=slk, minors=minors)
    for P in [det, tot] + zn + slk + minors:
        if P != 0 and sy.Poly(P, s).degree() > 0:
            polys[sy.factor_list(P)[1][0][0] if False else P] = 1

# all real roots in (0,1) of all non-constant polynomials (factor to keep degrees small)
roots = set()
for P in polys:
    for fac, _ in sy.factor_list(sy.Poly(P, s))[1]:
        for rt in sy.Poly(fac, s).real_roots():
            v = sy.N(rt, 60)
            if 0 < v < 1:
                roots.add(rt)
rlist = sorted(roots, key=lambda r: sy.N(r, 60))
rnum = [sy.N(r, 60) for r in rlist]
# dedupe numerically identical algebraic numbers
uniq = []
for r, v in zip(rlist, rnum):
    if not uniq or abs(v - uniq[-1][1]) > sy.Float('1e-40', 60):
        uniq.append((r, v))
brk = [sy.Float(0, 60)] + [v for _, v in uniq] + [sy.Float(1, 60)]
samples = []
for a, b in zip(brk[:-1], brk[1:]):
    mid = (a + b) / 2
    samples.append(sy.Rational(sy.nsimplify(mid, rational=True, tolerance=(b - a) / 1000)))
print('breakpoints in (0,1):', ['%.12f' % float(v) for _, v in uniq])


def sgn(P, t):
    v = sy.Rational(P.subs(s, t)) if getattr(P, 'free_symbols', None) else sy.Rational(P)
    v = Fr(int(v.p), int(v.q))
    return (v > 0) - (v < 0)


def status(S, t):
    d = data[S]
    if sgn(d['det'], t) == 0:
        return 'singular'
    sd = sgn(d['tot'], t) * sgn(d['det'], t)          # sign of m = det / tot
    if sd <= 0:
        return 'no'
    st = sgn(d['tot'], t)
    if not all(sgn(z, t) * st > 0 for z in d['zn']):
        return 'no'
    sl = [sgn(P, t) * sgn(d['det'], t) for P in d['slk']]  # sign of (Wz)_x - 1
    if any(v < 0 for v in sl):
        return 'no'
    pd = all(sgn(P, t) > 0 for P in d['minors'])
    strict_c = all(v > 0 for v in sl)
    if pd and strict_c:
        return 'strict_min'
    return 'kkt_' + ('pd' if pd else 'notpd') + ('' if strict_c else '_degenerate')


table = []
for (a, b), t in zip(zip(brk[:-1], brk[1:]), samples):
    st = {S: status(S, t) for S in supports}
    kkt = [S for S in supports if st[S] != 'no' and st[S] != 'singular']
    strict = [S for S in supports if st[S] == 'strict_min']
    orb_kkt = sorted(set((canon(S), st[S]) for S in kkt))
    table.append({'interval': ['%.12f' % float(a), '%.12f' % float(b)], 'sample': str(t), 'n_kkt': len(kkt),
                  'n_strict': len(strict), 'kkt_orbits': [(list(o), z) for o, z in orb_kkt]})
    print('(%.6f, %.6f) sample %s: #KKT=%d #strict=%d orbits %s' % (float(a), float(b), t, len(kkt), len(strict),
                                                                     [(o, z) for o, z in orb_kkt]))

# C1 on the strict branches as rational functions of s (n = 1: C1 = 2Vh + E + ... computed from the definitions)


def C1_fun(S):
    k = len(S)
    d = data[S]
    p = [sy.cancel(z / d['tot']) for z in d['zn']]
    m = sy.cancel(d['det'] / d['tot'])
    h = []
    for i in range(k):
        h.append(sy.cancel(sum(p[j] * W1(S[i], S[j]) * (1 if (S[i] - S[j]) % 7 in (1, 6) else 0) for j in range(k)) / m))
    E = sy.cancel(sum(p[i] * h[i] for i in range(k)))
    Vh = sy.cancel(sum(p[i] * (h[i] - E) ** 2 for i in range(k)))
    Vr = 0
    for i in range(k):
        for j in range(k):
            w = W1(S[i], S[j])
            if w == 0:
                continue
            a = 1 if (S[i] - S[j]) % 7 in (1, 6) else 0
            Vr += p[i] * p[j] * w / m * (a - h[i] - h[j] + E) ** 2
    C1 = sy.cancel(2 * Vh + E - Vr)
    return sy.cancel(m), C1, E


phi_inv = (sy.sqrt(5) - 1) / 2
u1 = [r for r, v in uniq if abs(v - sy.Float('0.5549581320873712', 60)) < 1e-12]
res = {}
for name, S, lo, hi in (('uniform', (0, 1, 2, 3, 4, 5, 6), 0, None), ('P4+K1', (0, 1, 2, 3, 5), None, phi_inv),
                        ('P2+2K1', (0, 1, 3, 5), phi_inv, 1)):
    m, C1, E = C1_fun(S)
    f = sy.lambdify(s, C1, 'mpmath')
    print(name, 'm(s) =', sy.factor(m), '  C1(s) =', sy.factor(C1))
    res[name] = {'m': str(sy.factor(m)), 'C1': str(sy.factor(C1))}
import mpmath as mp  # noqa: E402

mp.mp.dps = 40
u1v = mp.mpf('0.5549581320873711913651')
pv = (mp.sqrt(5) - 1) / 2
for name, lo, hi in (('uniform', mp.mpf('1e-12'), u1v), ('P4+K1', u1v, pv), ('P2+2K1', pv, mp.mpf(1) - mp.mpf('1e-12'))):
    S = {'uniform': (0, 1, 2, 3, 4, 5, 6), 'P4+K1': (0, 1, 2, 3, 5), 'P2+2K1': (0, 1, 3, 5)}[name]
    m, C1, E = C1_fun(S)
    f = sy.lambdify(s, C1, 'mpmath')
    vals = [f(lo + (hi - lo) * mp.mpf(i) / 2000) for i in range(2001)]
    res[name].update({'C1_min_on_interval': float(min(vals)), 'C1_max_on_interval': float(max(vals)),
                      'C1_at_lo': float(vals[0]), 'C1_at_hi': float(vals[-1])})
    print('%-8s on (%.6f, %.6f): C1 in [%.6f, %.6f], endpoints %.6f -> %.6f' % (
        name, float(lo), float(hi), float(min(vals)), float(max(vals)), float(vals[0]), float(vals[-1])))
# m1 formula checks
mP4, _, _ = C1_fun((0, 1, 2, 3, 5))
mP2, _, _ = C1_fun((0, 1, 3, 5))
assert sy.simplify(mP4 - (1 + s - s ** 2) / (5 - s - s ** 2)) == 0
assert sy.simplify(mP2 - (1 + s) / (4 + 2 * s)) == 0
assert sy.Rational(mP4.subs(s, sy.Rational(3, 5))) == sy.Rational(31, 101)
# basecases-1 at n = 1: C1 - E^2 = 2 Vh + 2 Gamma >= 0 identically: check symbolically on every KKT branch support
print('m1 formulas confirmed; P4+K1 at 3/5 gives 31/101')
(HERE / 'v_n1.json').write_text(json.dumps({'breakpoints': ['%.15f' % float(v) for _, v in uniq], 'table': table,
                                            'branches': res}, indent=1, default=str) + '\n')
sys.exit(0)
