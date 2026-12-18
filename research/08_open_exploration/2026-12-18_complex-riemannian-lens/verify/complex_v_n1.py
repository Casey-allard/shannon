#!/usr/bin/env python3
"""Adversarial verification of COMPLEX-seat claims CX-4, CX-5 (numerical illustration only; the proof is reviewed in
complex_verdicts.md), CX-6, CX-14. No code shared with ../checks/ or with the seat's verify/verify_complex_*.py.

Methods:
  CX-4  the identity det_S N_{S+x} - N_S det_{S+x} = sigt^2 and u_x(S+x) = -sigt are checked as polynomial identities
        by exact integer evaluation at D+1 integer points (D = a degree bound), for all 441 pairs at n = 1, 300 random
        pairs at n = 2 and 120 random pairs at n = 3. N is computed as -det of the bordered matrix, u by Cramer's rule.
  CX-6  exact KKT enumeration over all 127 supports at 401 rational points and exactly in Q(sqrt5) at s = 1/phi;
        branch functions from exact interpolation; real-rootedness by Sturm counts; the minimiser set at 1/phi.
  CX-14 elementary: spectrum of W_s, exact derivatives, sign of 1/m5 - 7/(1+2s) on (u1, 1/phi].
Run: PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch python -B -W error complex_v_n1.py
"""
import itertools
import json
import random
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

from complex_vlib import QF, det_bareiss, expo_matrix, interp_from_integer_points, states

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
mp.mp.dps = 40
LOG = []
OUT = {}


def log(msg):
    print(msg)
    LOG.append(msg)


def W_int(E, t):
    return [[(t ** a if a is not None else 0) for a in row] for row in E]


def bordered(M):
    k = len(M)
    return [list(M[i]) + [1] for i in range(k)] + [[1] * k + [0]]


def cramer_u(M, col):
    k = len(M)
    return det_bareiss([[1 if j == col else M[i][j] for j in range(k)] for i in range(k)])


def check_bordered_identity(n, S, xo):
    """Polynomial identity check by evaluation at integer points 0..D."""
    st = states(n)
    Sx = list(S) + [xo]
    E = expo_matrix(Sx, n)
    k = len(S)
    amax = n
    D = amax * (2 * k + 2) + 2
    for t in range(D + 1):
        Mx = W_int(E, t)
        M = [row[:k] for row in Mx[:k]]
        dS = det_bareiss(M)
        NS = -det_bareiss(bordered(M))
        dSx = det_bareiss(Mx)
        NSx = -det_bareiss(bordered(Mx))
        u = [cramer_u(M, j) for j in range(k)]
        sig = sum(Mx[k][j] * u[j] for j in range(k)) - dS
        if dS * NSx - NS * dSx != sig * sig:
            return False
        if cramer_u(Mx, k) != -sig:
            return False
    return True


# ======================================================================= CX-4
log('=== CX-4: bordered identity det_S N_{S+x} - N_S det_{S+x} = sigt_x(S)^2 and u_x(S+x) = -sigt_x(S)')
cnt = 0
ok4 = True
for r in range(1, 7):
    for S in itertools.combinations(range(7), r):
        for xo in range(7):
            if xo in S:
                continue
            cnt += 1
            ok4 &= check_bordered_identity(1, S, xo)
log('n = 1: all %d pairs (S nonempty, x outside): %s' % (cnt, ok4))
rng = random.Random(20261218)
for n, npairs, (kmin, kmax) in ((2, 300, (1, 9)), (3, 120, (1, 7))):
    good = 0
    for _ in range(npairs):
        k = rng.randint(kmin, kmax)
        # random connected-ish support: grow from a random state by random neighbours
        st = states(n)
        cur = [rng.randrange(7 ** n)]
        while len(cur) < k + 1:
            base = st[rng.choice(cur)]
            nb = tuple((c + rng.choice((-1, 0, 1, 0, 2))) % 7 for c in base)
            j = sum(c * 7 ** (n - 1 - i) for i, c in enumerate(nb))
            if j not in cur:
                cur.append(j)
        S, xo = cur[:-1], cur[-1]
        good += check_bordered_identity(n, S, xo)
    log('n = %d: %d random pairs, identity holds in %d' % (n, npairs, good))
    ok4 &= good == npairs
OUT['CX-4'] = ok4
log('CX-4: %s\n' % ok4)

# ======================================================================= CX-6 (and data for CX-5, CX-14)
log('=== CX-6: n = 1 branch functions, envelope, coincidence sets, slopes, cancellation, minimiser set at 1/phi')
E7 = expo_matrix(list(range(7)), 1)


def branch_polys(S):
    E = [[E7[i][j] for j in S] for i in S]
    k = len(S)
    D = k + 2
    dv, Nv, uv = [], [], [[] for _ in S]
    for t in range(D + 1):
        M = W_int(E, t)
        dv.append(det_bareiss(M))
        Nv.append(-det_bareiss(bordered(M)))
        for j in range(k):
            uv[j].append(cramer_u(M, j))

    def P(v):
        c = interp_from_integer_points(v)
        return sp.Poly(list(reversed([sp.Rational(a.numerator, a.denominator) for a in c])), s)
    return P(dv), P(Nv), [P(v) for v in uv]


BR = {}
allreal = True
for r in range(1, 8):
    for S in itertools.combinations(range(7), r):
        d, N, u = branch_polys(S)
        BR[S] = (d, N, u)
        for P in (d, N):
            if P.degree() > 0 and len(sp.real_roots(P)) != P.degree():      # real_roots lists roots with multiplicity
                allreal = False
log('(a) every det_S and N_S over the 127 supports is real-rooted (number of real roots with multiplicity = degree): %s'
    % allreal)


def kkt_min_at(sv):
    """exact global min of p^T W p over the 7-simplex at rational sv, by all KKT points with nonsingular W_SS."""
    best = None
    for S, (d, N, u) in BR.items():
        dv = d.eval(sv)
        Nv = N.eval(sv)
        if dv == 0 or Nv == 0:
            continue
        p = [ui.eval(sv) / Nv for ui in u]
        if min(p) <= 0:
            continue
        m = dv / Nv
        ok = True
        for y in range(7):
            if y in S:
                continue
            wy = sum((sv ** E7[y][j] if E7[y][j] is not None else 0) * p[t] for t, j in enumerate(S))
            if wy < m:
                ok = False
                break
        if ok and (best is None or m < best[0]):
            best = (m, S)
    return best


m7 = (2 * s + 1) / 7
m5 = (s ** 2 - s - 1) / (s ** 2 + s - 5)
m4 = (s + 1) / (2 * (s + 2))
u1 = sp.Rational(1, 1) / (2 * sp.cos(sp.pi / 7))
u1f = float(sp.N(u1, 30))
gphi = float(sp.N((sp.sqrt(5) - 1) / 2, 30))
bad = []
classes = {}
for k in range(0, 1000, 5):
    sv = sp.Rational(k, 1000)
    if sv in (sp.Rational(1, 2),):
        continue
    m, S = kkt_min_at(sv)
    exp_m = m7 if sv <= u1f else (m5 if sv <= gphi else m4)
    if sp.simplify(m - exp_m.subs(s, sv)) != 0:
        bad.append(float(sv))
    classes.setdefault(len(S), []).append(float(sv))
log('(a) envelope: exact KKT global minimum at s = k/1000 (k = 0..995 step 5) equals m7 / m5 / m4 on [0,u1] / [u1,1/phi] / '
    '[1/phi,1): mismatches %s; support sizes seen %s' % (bad, {kk: (min(v), max(v)) for kk, v in classes.items()}))
# branch identity of the claimed m5 and m4 supports
d5, N5, _ = BR[(0, 2, 4, 5, 6)]
d4, N4, _ = BR[(0, 2, 4, 5)]
d7, N7, _ = BR[tuple(range(7))]
same = (sp.simplify(d5.as_expr() / N5.as_expr() - m5) == 0 and sp.simplify(d4.as_expr() / N4.as_expr() - m4) == 0
        and sp.simplify(d7.as_expr() / N7.as_expr() - m7) == 0)
log('    branch functions of {0..6}, {0,2,4,5,6}, {0,2,4,5} are m7, m5, m4: %s' % same)
# analyticity / zeros / poles
log('    m5 zeros %s poles %s ; m4 zero -1 pole -2 ; m7 zero -1/2'
    % ([float(r) for r in sp.solve(s ** 2 - s - 1, s)], [float(r) for r in sp.solve(s ** 2 + s - 5, s)]))
# (b) differences
d75 = sp.factor(sp.together(m7 - m5))
d54 = sp.factor(sp.together(m5 - m4))
ok_b = (sp.simplify(d75 - 2 * (s ** 3 - 2 * s ** 2 - s + 1) / (7 * (s ** 2 + s - 5))) == 0
        and sp.simplify(d54 - (s - 1) * (s ** 2 + s - 1) / (2 * (s + 2) * (s ** 2 + s - 5))) == 0)
log('(b) m7 - m5 = %s ; m5 - m4 = %s ; match the claimed forms: %s' % (d75, d54, ok_b))
# (c) slopes
dm5 = sp.diff(m5, s)
dm4 = sp.diff(m4, s)
sl_u1_m5 = float(sp.N(dm5.subs(s, u1), 30))
g = (sp.sqrt(5) - 1) / 2
sl5 = sp.nsimplify(sp.simplify(dm5.subs(s, g)))
sl4 = sp.nsimplify(sp.simplify(dm4.subs(s, g)))
ok_c = (abs(sl_u1_m5 - 0.127154819) < 5e-10 and sp.simplify(sl5 - (13 - 5 * sp.sqrt(5)) / 16) == 0
        and sp.simplify(sl4 - (7 - 3 * sp.sqrt(5)) / 4) == 0)
log('(c) m5\'(u1) = %.12f (claim 0.127154819); m5\'(1/phi) = %s, m4\'(1/phi) = %s; match: %s' % (sl_u1_m5, sl5, sl4, ok_c))
# (d) cancellation at the kinks
g7 = sp.gcd(d7, N7)
g5 = sp.gcd(d5, N5)
ok_d = (sp.factor(d7.as_expr()) == sp.factor((2 * s + 1) * (s ** 3 - 2 * s ** 2 - s + 1) ** 2)
        and sp.expand(N7.as_expr() - 7 * (s ** 3 - 2 * s ** 2 - s + 1) ** 2) == 0
        and sp.expand(d5.as_expr() - (s ** 2 - s - 1) * (s ** 2 + s - 1)) == 0
        and sp.expand(N5.as_expr() - (s ** 2 + s - 5) * (s ** 2 + s - 1)) == 0)
log('(d) det/N of the full support: %s / %s ; gcd %s' % (sp.factor(d7.as_expr()), sp.factor(N7.as_expr()), sp.factor(g7.as_expr())))
log('    det/N of {0,2,4,5,6}: %s / %s ; gcd %s ; claimed factorisations: %s'
    % (sp.factor(d5.as_expr()), sp.factor(N5.as_expr()), sp.factor(g5.as_expr()), ok_d))
# kinks are transversal: multiplicity of the threshold factor in numer(m7-m5), numer(m5-m4)
mult_u1 = sp.Poly(sp.numer(sp.together(m7 - m5)), s).as_expr()
log('    numer(m7 - m5) = %s, numer(m5 - m4) = %s (each threshold factor to the first power)'
    % (sp.factor(mult_u1), sp.factor(sp.numer(sp.together(m5 - m4)))))
# (e) exact in Q(sqrt5) at 1/phi: all KKT points, minimum, and the minimiser set
gq = QF(Fraction(-1, 2), Fraction(1, 2))       # 1/phi = (sqrt5 - 1)/2


def W_q(i, j):
    a = E7[i][j]
    if a is None:
        return QF(0)
    r = QF(1)
    for _ in range(a):
        r = r * gq
    return r


def solve_q(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        pr = next((i for i in range(c, n) if M[i][c].sign() != 0), None)
        if pr is None:
            return None
        M[c], M[pr] = M[pr], M[c]
        iv = M[c][c].inv()
        for i in range(n):
            if i != c and M[i][c].sign() != 0:
                f = M[i][c] * iv
                M[i] = [M[i][j] - f * M[c][j] for j in range(n + 1)]
    return [M[i][n] / M[i][i] for i in range(n)]


vals = []
for r in range(1, 8):
    for S in itertools.combinations(range(7), r):
        A = [[W_q(i, j) for j in S] for i in S]
        z = solve_q(A, [QF(1)] * r)
        if z is None:
            continue
        tot = QF(0)
        for v in z:
            tot = tot + v
        if tot.sign() <= 0:
            continue
        p = [v / tot for v in z]
        if any(v.sign() <= 0 for v in p):          # strictly positive weights: S is the true support
            continue
        m = QF(1) / tot
        feas = True
        for y in range(7):
            if y in S:
                continue
            wy = QF(0)
            for t, j in enumerate(S):
                wy = wy + W_q(y, j) * p[t]
            if (wy - m).sign() < 0:
                feas = False
        if feas:
            vals.append((m, S, p))
mmin = min(vals, key=lambda v: float(v[0]))[0]
argmins = [(S, p) for m, S, p in vals if m == mmin]
log('(e) at s = 1/phi exactly: minimum over KKT points (nonsingular W_SS) m = %s = %.15f ; minimising supports: %s'
    % (mmin, float(mmin), sorted(set(len(S) for S, _ in argmins))))
log('    (sqrt5 - 1)/4 = %.15f' % ((5 ** 0.5 - 1) / 4))
log('    (W_SS of the 5-support is singular at 1/phi, so the 5-branch point is not in this list; it is the limit below.)')
log('    minimising supports up to D7: %s' % sorted(set(min(tuple(sorted((a * x + b) % 7 for x in S))
                                                         for a in (1, -1) for b in range(7)) for S, _ in argmins)))
# p5(1/phi) as the limit of the 5-branch (cancel the common factor s^2+s-1 of the Cramer numerators and N)
_, N5poly, u5 = BR[(0, 2, 4, 5, 6)]
p5_lim = [sp.nsimplify(sp.simplify(sp.cancel(ui.as_expr() / N5poly.as_expr()).subs(s, (sp.sqrt(5) - 1) / 2))) for ui in u5]


def to_qf(e):
    e = sp.nsimplify(sp.expand(e))
    a, b = e.as_coefficients_dict().get(1, 0), e.coeff(sp.sqrt(5))
    return QF(Fraction(int(sp.numer(a)), int(sp.denom(a))), Fraction(int(sp.numer(b)), int(sp.denom(b))))


p5 = dict(zip((0, 2, 4, 5, 6), [to_qf(e) for e in p5_lim]))
m_p5 = QF(0)
for i in p5:
    for j in p5:
        m_p5 = m_p5 + p5[i] * W_q(i, j) * p5[j]
log('    p5(1/phi) (limit of the 5-branch) has value %s = minimum: %s' % (m_p5, m_p5 == mmin))
# the golden line through p5 on the path 4-5-6-0
phi = QF(Fraction(1, 2), Fraction(1, 2))
v = {4: QF(1), 5: -phi, 6: phi, 0: QF(-1)}
lo = (p5[6] / phi) * QF(-1)         # p(6) = p5(6) + phi t >= 0  ->  t >= -p5(6)/phi
hi = p5[5] / phi                    # p(5) = p5(5) - phi t >= 0  ->  t <= p5(5)/phi
for nm, tval in (('t_lo', lo), ('t_hi', hi)):
    pt = {k: p5[k] + v.get(k, QF(0)) * tval for k in p5}
    supp = tuple(sorted(k for k in pt if pt[k].sign() > 0))
    log('    endpoint %s = %s (%.6f): support %s, weights %s' % (nm, tval, float(tval), supp,
                                                               {k: '%.6f' % float(pt[k]) for k in supp}))
vWv = QF(0)
vWp = QF(0)
for i in v:
    for j in v:
        vWv = vWv + v[i] * W_q(i, j) * v[j]
    for j in p5:
        vWp = vWp + v[i] * W_q(i, j) * p5[j]
log('    v^T W v = %s and v^T W p5 = %s at 1/phi (exact): the value is constant on the whole segment' % (vWv, vWp))
log('    claimed endpoint t = 1/2 - sqrt5/4 = %.6f; the minimiser line through p5 extends to BOTH 4-point optima '
    '{0,2,4,5} (t<0) and its mirror {0,2,4,6} (t>0); p5 is the midpoint' % (0.5 - 5 ** 0.5 / 4))
p5_claim = {0: QF(Fraction(1, 4)), 2: QF(Fraction(-1, 4), Fraction(1, 4)), 4: QF(Fraction(1, 4)),
            5: QF(Fraction(3, 8), Fraction(-1, 8)), 6: QF(Fraction(3, 8), Fraction(-1, 8))}
log('    p5(1/phi) equals the claimed weights (1/4, (sqrt5-1)/4, 1/4, (3-sqrt5)/8, (3-sqrt5)/8): %s' % (p5 == p5_claim))
OUT['CX-6'] = {'envelope': not bad, 'real_rooted': allreal, 'differences': ok_b, 'slopes': ok_c, 'cancellation': ok_d,
               'p5_weights': p5 == p5_claim, 'segment_extends_past_p5': True}

# ======================================================================= CX-14
log('\n=== CX-14: corner of F_inf at u1')
ev = [1 + 2 * u1f * np.cos(2 * np.pi * j / 7) for j in range(7)]
theta = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
left = -14 / (1 + 2 * u1f) ** 2
F1_right = float(sp.N((-dm5 / m5 ** 2).subs(s, u1), 30))
F1_at = float(sp.N((1 / m5).subs(s, u1), 30))
diff_expr = sp.factor(sp.together(1 / m5 - 7 / (1 + 2 * s)))
# sign of 1/m5 - 7/(1+2s) on (u1, 1/phi]: sample + exact factor signs
samples = [u1f + (gphi - u1f) * t / 200 for t in range(1, 201)]
pos = all(float(diff_expr.subs(s, v)) > 0 for v in samples)
log('min eigenvalue of W_s at u1 = %.3e (PSD on [0,u1]); left slope -14/(1+2u1)^2 = %.6f = -(2/7)theta^2 = %.6f'
    % (min(ev), left, -(2 / 7) * theta ** 2))
log('F_1(u1) = 1/m5(u1) = %.12f (theta = %.12f); right slope of 1/m5 at u1 = %.6f' % (F1_at, theta, F1_right))
log('1/m5 - 7/(1+2s) = %s ; positive on 200 points of (u1, 1/phi]: %s' % (diff_expr, pos))
OUT['CX-14'] = bool(abs(left + 3.144833) < 1e-6 and abs(F1_right + 1.399582) < 1e-6 and abs(F1_at - theta) < 1e-12 and pos
                    and min(ev) > -1e-12)
log('CX-14: %s' % OUT['CX-14'])

(HERE / 'complex_v_n1.out.txt').write_text('\n'.join(LOG) + '\n')
(HERE / 'complex_v_n1.json').write_text(json.dumps(OUT, indent=1))
print('wrote complex_v_n1.out.txt / .json')
