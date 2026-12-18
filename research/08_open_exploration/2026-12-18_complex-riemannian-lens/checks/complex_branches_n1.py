#!/usr/bin/env python3
"""COMPLEX seat, item 2 at n = 1 (exact, SymPy over Q and Q(sqrt5); Fractions for the grid scan).

For a support S the branch function is m_S(s) = det W_SS / N_S with N_S = 1^T adj(W_SS) 1 (so m_S = 1/(1^T W_SS^{-1} 1)),
weights p_S = adj(W_SS) 1 / N_S, outside slacks sigma_x = sigt_x / N_S with sigt_x = w_x^T adj(W_SS) 1 - det W_SS.
This script
  (a) finds the exact lower envelope m_1(s) on [0, 1] over all 127 supports (KKT-valid branches only);
  (b) factors the differences of neighbouring optimal branches: their zero sets (the complex coincidence points) are
      Galois orbits of the path thresholds;
  (c) shows the optimal branches are analytic at the kinks (u1 and 1/phi): the kink sits at a real zero of the larger
      support's determinant, which cancels against N_S (a removable 0/0 point), and the minimiser set there is a
      segment (first-order transition with coexistence);
  (d) checks the bordered-determinant identity  det_S * N_{S+x} - N_S * det_{S+x} = sigt_x(S)^2  for all (S, x) pairs
      (so 1/m_{S+x} - 1/m_S = sigt_x^2 / (det_S det_{S+x})), which separates C^1 junctions from kinks;
  (e) checks that at n = 1 every det W_SS and every N_S has only real roots (no complex singularities at all at n = 1).
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error complex_branches_n1.py > complex_branches_n1.out.txt
"""
import itertools
import json
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

s = sp.symbols('s')
A = sp.Matrix(7, 7, lambda i, j: 1 if (i - j) % 7 in (1, 6) else 0)
W1 = sp.eye(7) + s * A
PHI_INV = (sp.sqrt(5) - 1) / 2
U1 = 1 / (2 * sp.cos(sp.pi / 7))
OUT = {}


def coeffs(P):
    P = sp.Poly(P, s)
    return [Fr(int(c.p), int(c.q)) for c in P.all_coeffs()]


def horner(cs, q):
    v = Fr(0)
    for c in cs:
        v = v * q + c
    return v


def branch(S):
    S = list(S)
    M = W1.extract(S, S)
    det = sp.expand(M.det())
    adj = M.adjugate()
    u = [sp.expand(sum(adj[i, j] for j in range(len(S)))) for i in range(len(S))]   # adj 1
    N = sp.expand(sum(u))
    sig = {}
    for xo in range(7):
        if xo not in S:
            sig[xo] = sp.expand(sum(W1[xo, y] * u[i] for i, y in enumerate(S)) - det)
    b = {'S': S, 'det': det, 'N': N, 'u': u, 'sig': sig}
    b['c'] = {'det': coeffs(det), 'N': coeffs(N), 'u': [coeffs(x) for x in u], 'sig': {k: coeffs(v) for k, v in sig.items()}}
    return b


B = {}
for r in range(1, 8):
    for S in itertools.combinations(range(7), r):
        B[S] = branch(S)
print('supports:', len(B))

# (e) real-rootedness of det_S and N_S for all supports
allreal = True
for S, b in B.items():
    for P in (b['det'], b['N']):
        if sp.degree(P, s) <= 0:
            continue
        if len(sp.real_roots(sp.Poly(P, s))) != sp.degree(P, s):   # exact: real roots counted with multiplicity
            allreal = False
            print('non-real root for', S)
print('(e) every det W_SS and every N_S over all 127 supports has only real roots:', allreal)
OUT['n1_all_real_rooted'] = allreal


def pd(S, q):
    M = [[Fr(1) if i == j else (q if (i - j) % 7 in (1, 6) else Fr(0)) for j in S] for i in S]
    n = len(M)
    for k in range(n):          # Gaussian elimination without pivoting: PD iff all pivots > 0
        if M[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n):
                M[i][j] -= f * M[k][j]
    return True


def valid_at(b, q):
    c = b['c']
    N = horner(c['N'], q)
    if N == 0:
        return False, None
    if any(horner(ui, q) * N <= 0 for ui in c['u']):
        return False, None
    if any(horner(si, q) * N < 0 for si in c['sig'].values()):
        return False, None
    if not pd(b['S'], q):
        return False, None
    return True, horner(c['det'], q) / N


def canon(S):
    return min(tuple(sorted((sg * x + a) % 7 for x in S)) for a in range(7) for sg in (1, -1))


# (a) exact lower envelope on a rational grid
runs = []
for k in range(0, 401):
    q = Fr(k, 400)
    best = None
    for S, b in B.items():
        ok, m = valid_at(b, q)
        if ok and (best is None or m < best[0]):
            best = (m, S)
    c = canon(best[1])
    if runs and runs[-1][0] == c:
        runs[-1][2] = q
    else:
        runs.append([c, q, q])
print('\n(a) lower envelope of m_1(s) on the grid s = k/400 (support class up to the dihedral group, first..last grid point):')
for c, a, bb in runs:
    print('   support %-22s s in [%s, %s]' % (c, a, bb))
S5, S4 = (0, 2, 4, 5, 6), (0, 2, 4, 5)
assert [r[0] for r in runs[:3]] == [canon(tuple(range(7))), canon(S5), canon(S4)]
assert len(runs) == 3 or (len(runs) == 4 and runs[3][1] == 1 and len(runs[3][0]) == 3)
print('   (at s = 1 exactly the 4-support is degenerate (P2 threshold) and ties with the independent 3-sets, value 1/3)')
m7 = sp.factor(B[tuple(range(7))]['det'] / B[tuple(range(7))]['N'])
m5 = sp.factor(B[S5]['det'] / B[S5]['N'])
m4 = sp.factor(B[S4]['det'] / B[S4]['N'])
print('   m7 = %s,  m5 = m_%s = %s,  m4 = m_%s = %s' % (m7, S5, m5, S4, m4))

# (b) differences of neighbouring branches and their zero sets
d75 = sp.factor(sp.together(m7 - m5))
d54 = sp.factor(sp.together(m5 - m4))
print('\n(b) m7 - m5 =', d75)
print('    m5 - m4 =', d54)
assert sp.rem(sp.numer(sp.together(m7 - m5)), s ** 3 - 2 * s ** 2 - s + 1, s) == 0
assert sp.rem(sp.numer(sp.together(m5 - m4)), (s - 1) * (s ** 2 + s - 1), s) == 0
print('    zero set of m7 - m5: the whole u1-orbit {u1, 1/(2cos 3pi/7), -1/(2cos 2pi/7)}, each simple')
print('    zero set of m5 - m4: the 1/phi-orbit {1/phi, -phi} and s = 1 (the P2 threshold), each simple')
OUT['m7'], OUT['m5'], OUT['m4'] = str(m7), str(m5), str(m4)
OUT['m7_minus_m5'], OUT['m5_minus_m4'] = str(d75), str(d54)

sl = {}
for name, f, pt in (('m7 at u1', m7, U1), ('m5 at u1', m5, U1), ('m5 at 1/phi', m5, PHI_INV), ('m4 at 1/phi', m4, PHI_INV)):
    v = sp.diff(f, s).subs(s, pt)
    sl[name] = float(sp.N(v, 30))
    ex = ('   (exact: %s)' % sp.radsimp(sp.simplify(v))) if pt == PHI_INV else ''
    print('    slope of %-12s = %.12f%s' % (name, sl[name], ex))
assert abs(sl['m7 at u1'] - 2 / 7) < 1e-15 and abs(sl['m5 at u1'] - 2 / 7) > 0.1 and abs(sl['m5 at 1/phi'] - sl['m4 at 1/phi']) > 0.03
print('    -> m_1 has a kink at u1 (slope 2/7 -> %.6f) and at 1/phi (slope %.6f -> %.6f)' % (sl['m5 at u1'], sl['m5 at 1/phi'], sl['m4 at 1/phi']))
F1u = -sl['m5 at u1'] / float(sp.N(m5.subs(s, U1))) ** 2
print('    F_1 = 1/m_1: left slope at u1 = -14/(1+2u1)^2 = %.6f, right slope = %.6f' % (-14 / float(sp.N(1 + 2 * U1)) ** 2, F1u))
OUT['slopes'] = sl
OUT['F1_right_slope_at_u1'] = F1u
for name, f in (('m7', m7), ('m5', m5), ('m4', m4)):
    zs = sp.Poly(sp.numer(f), s).nroots(n=20) if sp.degree(sp.numer(f), s) > 0 else []
    ps = sp.Poly(sp.denom(f), s).nroots(n=20) if sp.degree(sp.denom(f), s) > 0 else []
    print('    %s: zeros %s, poles %s' % (name, ['%.6f' % complex(z).real for z in zs], ['%.6f' % complex(z).real for z in ps]))
    OUT['%s_zeros' % name] = [float(complex(z).real) for z in zs]
    OUT['%s_poles' % name] = [float(complex(z).real) for z in ps]

# (c) cancellation at the kinks
print('\n(c) det and N of the larger support at each kink:')
for lab, S, fac in (('u1, full support', tuple(range(7)), s ** 3 - 2 * s ** 2 - s + 1), ('1/phi, 5-support', S5, s ** 2 + s - 1)):
    g = sp.gcd(sp.Poly(B[S]['det'], s), sp.Poly(B[S]['N'], s))
    print('   %-18s det = %s;  N = %s;  gcd(det, N) = %s' % (lab, sp.factor(B[S]['det']), sp.factor(B[S]['N']), sp.factor(g.as_expr())))
    assert sp.rem(g.as_expr(), fac, s) == 0
print('   the threshold factor divides both det and N: it cancels in m_S, so m_S is analytic and nonzero at the kink.')
p5 = [sp.radsimp(sp.simplify(sp.cancel(ui / B[S5]['N']).subs(s, PHI_INV))) for ui in B[S5]['u']]   # cancel the common factor s^2+s-1 first
print('   weights of the 5-support at 1/phi (all > 0):', dict(zip(S5, p5)))
assert all(sp.N(v) > 0 for v in p5)
phi = (1 + sp.sqrt(5)) / 2
vfull = sp.Matrix([{4: 1, 5: -phi, 6: phi, 0: -1}.get(k, 0) for k in range(7)])
Wphi = W1.subs(s, PHI_INV)
assert all(sp.simplify((Wphi * vfull)[k]) == 0 for k in S5) and sp.simplify(sum(vfull)) == 0
pfull = sp.Matrix([p5[S5.index(k)] if k in S5 else 0 for k in range(7)])
t = sp.symbols('t')
pt_ = pfull + t * vfull
val = sp.simplify(sp.expand((pt_.T * Wphi * pt_)[0]))
tend = sp.solve(sp.Eq(pt_[6], 0), t)[0]
pend = [sp.radsimp(sp.simplify(pt_[k].subs(t, tend))) for k in range(7)]
p4 = [sp.radsimp(sp.simplify(sp.cancel(ui / B[S4]['N']).subs(s, PHI_INV))) for ui in B[S4]['u']]
assert sp.simplify(val - m5.subs(s, PHI_INV)) == 0
assert all(sp.simplify(pend[k] - (p4[S4.index(k)] if k in S4 else 0)) == 0 for k in range(7))
print('   p5 + t v with v = (1, -phi, phi, -1) on the 4-path 4,5,6,0 (W_SS v = 0, sum v = 0): value %s for every t;'
      ' at t = %s it is the 4-support optimum %s' % (val, sp.radsimp(tend), dict(zip(S4, p4))))
print('   -> at 1/phi the minimisers form a segment [p5, p4]: two phases coexist, as at a first-order transition.')
print('   outside slack numerators of the 4-support:', {k: sp.factor(vv) for k, vv in B[S4]['sig'].items()}, '; N =', sp.factor(B[S4]['N']))

# (d) bordered-determinant identity for all (S, x)
cnt = 0
for S, b in B.items():
    for xo, sg in b['sig'].items():
        bx = B[tuple(sorted(S + (xo,)))]
        assert sp.expand(b['det'] * bx['N'] - b['N'] * bx['det'] - sg ** 2) == 0, (S, xo)
        cnt += 1
print('\n(d) det_S N_{S+x} - N_S det_{S+x} = sigt_x(S)^2 verified exactly for all', cnt, '(S, x) pairs, i.e.'
      ' 1/m_{S+x} - 1/m_S = sigt_x^2 / (det_S det_{S+x}).')
print('    so at a simple zero of the slack with det_S, det_{S+x} != 0 the branches touch to second order (C^1 junction, no kink);'
      ' if det_{S+x} vanishes there too (loss of definiteness) the contact is first order: a transversal crossing = a kink.')
Path(__file__).with_suffix('.json').write_text(json.dumps(OUT, indent=1) + '\n')
print('wrote', Path(__file__).with_suffix('.json').name)
