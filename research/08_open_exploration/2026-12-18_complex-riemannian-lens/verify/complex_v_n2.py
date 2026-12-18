#!/usr/bin/env python3
"""Adversarial verification of COMPLEX-seat claim CX-7 (n = 2 events), the n = 2 parts of CX-15 and CX-16.
No code shared with ../checks/ or with the seat's verify/verify_complex_*.py; supports are read as DATA from
../checks/complex_n2_transitions.json.

Methods (different from the seat's multi-modular CRT and its verifier's Bareiss over Z[s]):
  * det_S, N_S, all weight numerators u_x (Cramer) and outside-slack numerators: exact integer determinants at the
    integer points s = 0..2|S|+2 and exact Newton interpolation over Q.
  * Galois groups from Frobenius cycle types (factorisation mod p) + Jordan's theorem, discriminants, the x^4+ax^2+b test.
  * Validity: exact KKT signs and EXACT inertia of the bordered matrix [[W_SS,1],[1^T,0]] (Jacobi minors) at rational points
    in every window (tangent positive definite <=> exactly one negative eigenvalue).
  * Global optimality (numerical): batched replicator dynamics on J - W from 500 starts per s (random sparse starts and
    random symmetry images of the five supports) + active-set polish; compared with the claimed piecewise branch.
Run: PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch python -B -W error complex_v_n2.py
"""
import itertools
import json
import math
import random
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp
from sympy.polys.domains import ZZ
from sympy.polys.galoistools import gf_factor_sqf

from complex_vlib import (det_bareiss, expo, expo_matrix, interp_from_integer_points, minors_bareiss,
                          neg_count_from_minors, states)

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
mp.mp.dps = 40
LOG = []
OUT = {}
ST2 = states(2)


def log(msg):
    print(msg, flush=True)
    LOG.append(msg)


ev = json.loads((HERE.parent / 'checks' / 'complex_n2_transitions.json').read_text())['events']
SUP = {'S21': [7 * a + b for a, b in ev[0]['old']], 'S20': [7 * a + b for a, b in ev[0]['new']],
       'S16': [7 * a + b for a, b in ev[1]['new']], 'S14': [7 * a + b for a, b in ev[2]['new']],
       'S13': [7 * a + b for a, b in ev[3]['new']]}
assert SUP['S20'] == [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]   # the brief's S20
assert set(SUP['S21']) - set(SUP['S20']) == {48}


def W_int(E, t):
    return [[(t ** a if a is not None else 0) for a in row] for row in E]


def bordered(M, c=1):
    k = len(M)
    return [list(M[i]) + [c] for i in range(k)] + [[c] * k + [0]]


def topoly(vals):
    c = interp_from_integer_points(vals)
    return sp.Poly(list(reversed([sp.Rational(a.numerator, a.denominator) for a in c])), s)


def branch_data(S):
    k = len(S)
    E = expo_matrix(S, 2)
    outside = [y for y in range(49) if y not in S]
    Ey = [[expo(ST2[y], ST2[x]) for x in S] for y in outside]
    D = 2 * k + 4
    dv, Nv, uv, sv = [], [], [[] for _ in S], [[] for _ in outside]
    for t in range(D + 1):
        M = W_int(E, t)
        d = det_bareiss(M)
        dv.append(d)
        Nv.append(-det_bareiss(bordered(M)))
        u = []
        for j in range(k):
            u.append(det_bareiss([[1 if c == j else M[i][c] for c in range(k)] for i in range(k)]))
            uv[j].append(u[-1])
        for r, row in enumerate(Ey):
            sv[r].append(sum((t ** a if a is not None else 0) * u[j] for j, a in enumerate(row)) - d)
    return {'E': E, 'det': topoly(dv), 'N': topoly(Nv), 'u': [topoly(v) for v in uv], 'out': outside,
            'sig': [topoly(v) for v in sv]}


BD = {nm: branch_data(S) for nm, S in SUP.items()}
M_ = {nm: sp.cancel(d['det'].as_expr() / d['N'].as_expr()) for nm, d in BD.items()}
RED = {}
for nm, m in M_.items():
    nu, de = sp.fraction(sp.factor(m))
    RED[nm] = (sp.Poly(nu, s), sp.Poly(de, s))
    log('%s: deg det %d, deg N %d, reduced m = %s  [degrees %d/%d]'
        % (nm, BD[nm]['det'].degree(), BD[nm]['N'].degree(), sp.factor(m), RED[nm][0].degree(), RED[nm][1].degree()))


def mult(P, f):
    P = sp.Poly(P, s)
    f = sp.Poly(f, s)
    k = 0
    while True:
        q, r = sp.div(P, f)
        if not r.is_zero:
            return k
        P = q
        k += 1


def numer_diff(a, b):
    return sp.Poly(sp.numer(sp.together(M_[a] - M_[b])), s)


def slope(nm, x):
    f = sp.lambdify(s, sp.diff(M_[nm], s), 'mpmath')
    return f(x)


def val(nm, x):
    return sp.lambdify(s, M_[nm], 'mpmath')(x)


def root_in(P, lo, hi):
    rts = [r for r in sp.Poly(P, s).nroots(n=40, maxsteps=200) if abs(sp.im(r)) < 1e-30 and lo < sp.re(r) < hi]
    return [mp.mpf(str(sp.re(r))) for r in rts]


# ----------------------------------------------------------------------------------------------- Galois by Frobenius
def frob_types(f, pmax=3000):
    P = sp.Poly(f, s)
    disc = sp.discriminant(P.as_expr(), s)
    lc = P.LC()
    types = set()
    for p in sp.primerange(3, pmax):
        if disc % p == 0 or lc % p == 0:
            continue
        coeffs = [int(c) % p for c in P.all_coeffs()]
        _, facs = gf_factor_sqf(coeffs, p, ZZ)          # p does not divide disc: f mod p is square-free
        types.add(tuple(sorted([len(g) - 1 for g in facs], reverse=True)))
    return types, disc


def galois_report(name, f, deg):
    irreducible = len(sp.factor_list(f)[1]) == 1 and sp.factor_list(f)[1][0][1] == 1
    types, disc = frob_types(f)
    sq = sp.sqrt(sp.Abs(disc)).is_integer and disc > 0
    res = {'irreducible': irreducible, 'disc': int(disc), 'disc_square': bool(sq), 'cycle_types': sorted(types)}
    if deg == 6:
        g = 'S6' if irreducible and (5, 1) in types and (2, 1, 1, 1, 1) in types else '?'
    elif deg == 4:
        g = 'S4' if irreducible and (3, 1) in types and (2, 1, 1) in types else '?'
    elif deg == 3:
        g = 'S3' if irreducible and not sq else ('C3' if irreducible else '?')
    else:
        g = '?'
    res['group'] = g
    log('  Galois(%s): irreducible %s, disc %s, Frobenius cycle types %s -> %s' % (name, irreducible, disc, sorted(types), g))
    return res


# ======================================================================= events
log('\n=== CX-7 events')
sextic = 4 * s ** 6 - 4 * s ** 5 + 3 * s ** 4 - s ** 3 - 5 * s ** 2 + s + 1
q1 = s ** 4 + 2 * s ** 2 - 1
q2 = s ** 4 - s ** 3 + s ** 2 + s - 1
q3 = s ** 4 + s ** 3 + s ** 2 - s - 1
cub = 4 * s ** 3 + 4 * s ** 2 - 3 * s - 1
gold = s ** 2 + s - 1
res = {}
# (1) s*: weight of (6,6) in S21
i48 = SUP['S21'].index(48)
u48 = BD['S21']['u'][i48]
fl = sp.factor_list(u48.as_expr())[1]
log('(1) weight numerator of (6,6) in S21 factors as %s' % [(sp.factor(g), e) for g, e in fl])
sx = root_in(sextic, 0.56, 0.57)
r1 = {'sextic_divides_u48': mult(u48, sextic) == 1, 's*': mp.nstr(sx[0], 22),
      'mult_numer(m21-m20)': mult(numer_diff('S21', 'S20'), sextic),
      'det21(s*)': float(BD['S21']['det'].eval(sp.Float(str(sx[0]), 40))),
      'det20(s*)': float(BD['S20']['det'].eval(sp.Float(str(sx[0]), 40))),
      'slopes': (mp.nstr(slope('S21', sx[0]), 12), mp.nstr(slope('S20', sx[0]), 12)),
      'galois': galois_report('sextic', sextic, 6)}
log('    s* = %s (claim 0.5635461759667168092); mult in numer(m21-m20) = %d; det21(s*) = %.3e, det20(s*) = %.3e; slopes %s'
    % (r1['s*'], r1['mult_numer(m21-m20)'], r1['det21(s*)'], r1['det20(s*)'], r1['slopes']))
res['1'] = r1
# (2) 1/phi: the four block weights of S20
blk = [7 * a + b for a in (2, 3) for b in (2, 3)]
mults = {ST2[x]: mult(BD['S20']['u'][SUP['S20'].index(x)], gold) for x in blk}
others = max(mult(BD['S20']['u'][j], gold) for j, x in enumerate(SUP['S20']) if x not in blk)
g0 = (mp.sqrt(5) - 1) / 2
r2 = {'block_weight_mults': {str(k): v for k, v in mults.items()}, 'other_weight_max_mult': others,
      'N20_mult': mult(BD['S20']['N'], gold), 'det20_mult': mult(BD['S20']['det'], gold),
      'mult_numer(m20-m16)': mult(numer_diff('S20', 'S16'), gold),
      'slopes': (mp.nstr(slope('S20', g0), 12), mp.nstr(slope('S16', g0), 12))}
log('(2) 1/phi: multiplicity of s^2+s-1 in the block weight numerators %s, other weights max %d, N20 %d, det20 %d; '
    'in numer(m20-m16) %d; slopes %s' % (mults, others, r2['N20_mult'], r2['det20_mult'], r2['mult_numer(m20-m16)'], r2['slopes']))
res['2'] = r2
# (3) q2 root: S16 degenerates
q2r = root_in(q2, 0.6, 0.7)[0]
r3 = {'q2_root': mp.nstr(q2r, 22), 'det16_mult': mult(BD['S16']['det'], q2), 'N16_mult': mult(BD['S16']['N'], q2),
      'mult_numer(m16-m14)': mult(numer_diff('S16', 'S14'), q2),
      'slopes': (mp.nstr(slope('S16', q2r), 12), mp.nstr(slope('S14', q2r), 12)),
      'values_equal': mp.nstr(val('S16', q2r) - val('S14', q2r), 5), 'galois_q2': galois_report('q2', q2, 4),
      'galois_q3': galois_report('q3', q3, 4)}
dropped = sorted(ST2[x] for x in set(SUP['S16']) - set(SUP['S14']))
log('(3) q2 root %s (claim 0.6609925318901199786): mult in det16 %d, N16 %d, numer(m16-m14) %d; slopes %s; dropped %s'
    % (r3['q2_root'], r3['det16_mult'], r3['N16_mult'], r3['mult_numer(m16-m14)'], r3['slopes'], dropped))
res['3'] = r3
# (4) cubic root: level crossing 14 -> 13
cr = root_in(cub, 0.6, 0.7)[0]
nd = numer_diff('S14', 'S13')
r4 = {'cubic_root': mp.nstr(cr, 22), 'numer(m14-m13)': str(sp.factor(nd.as_expr())), 'mult': mult(nd, cub),
      'slopes': (mp.nstr(slope('S14', cr), 12), mp.nstr(slope('S13', cr), 12)),
      'S14_formula': sp.simplify(M_['S14'] - 1 / (4 * s ** 2 - 8 * s + 14)) == 0,
      'S13_formula': sp.simplify(M_['S13'] - (s + 1) ** 2 / (9 * s ** 2 + 18 * s + 13)) == 0,
      'galois': galois_report('cubic', cub, 3),
      'subset_relation': (set(SUP['S13']) <= set(SUP['S14']), set(SUP['S14']) <= set(SUP['S13']))}
log('(4) cubic root %s (claim 0.6714615413885851040): numer(m14-m13) = %s (mult %d); slopes %s; m14 = 1/(4s^2-8s+14): %s; '
    'm13 = (s+1)^2/(9s^2+18s+13): %s' % (r4['cubic_root'], r4['numer(m14-m13)'], r4['mult'], r4['slopes'],
                                         r4['S14_formula'], r4['S13_formula']))
res['4'] = r4
res['q1_galois'] = 'D4 (x^4+ax^2+b with b=-1 non-square and b(a^2-4b) = -8 non-square; irreducible: %s)' % (
    len(sp.factor_list(q1)[1]) == 1)
log('  Galois(q1) %s' % res['q1_galois'])

# ======================================================================= exact validity in every window
log('\n=== exact validity (KKT signs + exact tangent inertia) at rational points in each window')
u1 = 1 / (2 * math.cos(math.pi / 7))
windows = {'S21': ['5552/10000', '5560/10000', '5600/10000', '5634/10000'],
           'S20': ['5637/10000', '5800/10000', '6000/10000', '6180/10000'],
           'S16': ['6181/10000', '6300/10000', '6500/10000', '6609/10000'],
           'S14': ['6611/10000', '6650/10000', '6700/10000', '6714/10000'],
           'S13': ['6715/10000', '7000/10000', '8000/10000', '9000/10000', '9900/10000', '9999/10000']}
valid = {}


def exact_valid(nm, sv):
    d = BD[nm]
    dv, Nv = d['det'].eval(sv), d['N'].eval(sv)
    p = [ui.eval(sv) / Nv for ui in d['u']]
    sl = [g.eval(sv) / Nv for g in d['sig']]
    a, b = sv.p, sv.q
    E = d['E']
    M = [[(a ** e) * (b ** (2 - e)) if e is not None else 0 for e in row] for row in E]
    Bm = bordered(M, b * b)
    mins = minors_bareiss(Bm)
    neg = neg_count_from_minors(mins) if mins else None
    return {'min_weight>0': min(p) > 0, 'min_slack>=0': min(sl) >= 0, 'bordered_neg': neg, 'm': float(dv / Nv)}


for nm, pts in windows.items():
    for ptxt in pts:
        sv = sp.Rational(ptxt)
        r = exact_valid(nm, sv)
        valid[(nm, ptxt)] = r
        log('  %s at s = %s: weights > 0 %s, slacks >= 0 %s, negative eigenvalues of the bordered matrix %s (1 = tangent PD), '
            'm = %.15f' % (nm, ptxt, r['min_weight>0'], r['min_slack>=0'], r['bordered_neg'], r['m']))
all_valid = all(r['min_weight>0'] and r['min_slack>=0'] and r['bordered_neg'] == 1 for r in valid.values())
log('all windows exactly valid (strict local minima): %s' % all_valid)
# S16 just past the q2 root: tangent PD fails?
for ptxt in ('6611/10000', '6620/10000'):
    r = exact_valid('S16', sp.Rational(ptxt))
    log('  S16 continued past the q2 root, s = %s: weights > 0 %s, slacks >= 0 %s, bordered negatives %s'
        % (ptxt, r['min_weight>0'], r['min_slack>=0'], r['bordered_neg']))
# just right of u1: S21 at u1 + tiny, and m21(u1) = 1/theta^2
m21_u1 = val('S21', mp.mpf(1) / (2 * mp.cos(mp.pi / 7)))
th = 7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))
log('  m_S21(u1) = %s ; 1/theta^2 = %s (S21 emanates from the uniform value at u1)' % (mp.nstr(m21_u1, 20), mp.nstr(1 / th ** 2, 20)))
u1m = mp.mpf(1) / (2 * mp.cos(mp.pi / 7))
sl_unif = 4 * (1 + 2 * u1m) / 49                     # d/ds ((1+2s)/7)^2
sl_21 = slope('S21', u1m)
log('  slope of m_2 at u1: left (uniform branch ((1+2s)/7)^2) = %s, right (S21) = %s -> m_2 itself has a kink AT u1 (the '
    'uniform -> S21 hand-over), which the claim does not list as an event' % (mp.nstr(sl_unif, 12), mp.nstr(sl_21, 12)))
OUT['u1_kink'] = {'left': float(sl_unif), 'right': float(sl_21)}
for ptxt in ('55497/100000', '55500/100000', '55510/100000'):
    r = exact_valid('S21', sp.Rational(ptxt))
    log('  S21 at s = %s: weights > 0 %s, slacks >= 0 %s, bordered negatives %s' % (ptxt, r['min_weight>0'],
                                                                                     r['min_slack>=0'], r['bordered_neg']))
OUT['validity'] = {'%s@%s' % k: v for k, v in valid.items()}

# ======================================================================= independent global search
log('\n=== numerical global search (replicator dynamics on J - W, 500 starts per s, active-set polish)')
Eall = np.array([[(-1 if expo(x, y) is None else expo(x, y)) for y in ST2] for x in ST2])


def Wnum(sv):
    W = np.where(Eall < 0, 0.0, sv ** np.maximum(Eall, 0))
    return W


def sym_maps():
    D7 = [(e, c) for e in (1, -1) for c in range(7)]
    out = []
    for sw in (False, True):
        for (e1, c1) in D7:
            for (e2, c2) in D7:
                out.append((sw, e1, c1, e2, c2))
    return out


SYM = sym_maps()


def apply_sym(g, x):
    sw, e1, c1, e2, c2 = g
    a, b = ST2[x]
    if sw:
        a, b = b, a
    return 7 * ((e1 * a + c1) % 7) + ((e2 * b + c2) % 7)


def polish(W, p):
    S = set(np.nonzero(p > 1e-7 * p.max())[0].tolist())
    for _ in range(80):
        Sl = sorted(S)
        Ws = W[np.ix_(Sl, Sl)]
        try:
            x = np.linalg.solve(Ws, np.ones(len(Sl)))
        except np.linalg.LinAlgError:
            break
        if x.sum() <= 0:
            break
        q = x / x.sum()
        if q.min() < -1e-13:
            S.discard(Sl[int(np.argmin(q))])
            continue
        pfull = np.zeros(49)
        pfull[Sl] = np.maximum(q, 0)
        pfull /= pfull.sum()
        g = W @ pfull
        m = pfull @ g
        out = [y for y in range(49) if y not in S]
        if out:
            sl = g[out] - m
            j = int(np.argmin(sl))
            if sl[j] < -1e-13:
                S.add(out[j])
                continue
        return pfull
    pfull = np.maximum(p, 0)
    return pfull / pfull.sum()


def claimed_m(sv):
    if sv <= float(r1['s*']):
        nm = 'S21'
    elif sv <= float(g0):
        nm = 'S20'
    elif sv <= float(q2r):
        nm = 'S16'
    elif sv <= float(cr):
        nm = 'S14'
    else:
        nm = 'S13'
    return float(val(nm, mp.mpf(sv))), nm


rng = np.random.default_rng(20261218)
pyr = random.Random(7)
grid = [u1 + 1e-6, u1 + 1e-4, u1 + 1e-3, 0.5565, 0.5570, 0.5575] + [round(0.56 + 0.005 * i, 4) for i in range(88)]
grid += [float(r1['s*']) - 1e-4, float(r1['s*']) + 1e-4, float(g0) - 1e-4, float(g0) + 1e-4, float(q2r) - 1e-4,
         float(q2r) + 1e-4, float(cr) - 1e-4, float(cr) + 1e-4]
grid = sorted(set(g for g in grid if u1 < g < 1))
worst = []
for sv in grid:
    W = Wnum(sv)
    B = 1.0 - W
    starts = []
    for _ in range(350):
        k = int(rng.integers(3, 30))
        p = np.zeros(49)
        idx_ = rng.choice(49, size=k, replace=False)
        p[idx_] = rng.dirichlet(np.ones(k) * 0.7)
        starts.append(p)
    for _ in range(150):
        nm = pyr.choice(list(SUP))
        g = pyr.choice(SYM)
        p = np.zeros(49)
        for x in SUP[nm]:
            p[apply_sym(g, x)] = 1.0 + 0.3 * rng.random()
        starts.append(p / p.sum())
    P = np.array(starts)
    for _ in range(3000):
        G = P @ B
        f = np.einsum('ij,ij->i', P, G)
        P = P * G / f[:, None]
    best = None
    seen = set()
    for p in P:
        key = tuple(np.nonzero(p > 1e-6)[0].tolist())
        if key in seen:
            continue
        seen.add(key)
        q = polish(W, p)
        m = q @ W @ q
        if best is None or m < best[0]:
            best = (m, int((q > 1e-12).sum()))
    cm, nm = claimed_m(sv)
    worst.append((sv, best[0] - cm, best[1], nm))
lower = [w for w in worst if w[1] < -1e-11]
log('grid of %d points in (u1, 1): largest (found - claimed) = %.3e, smallest = %.3e; points where the search found a value '
    'BELOW the claimed branch: %s' % (len(worst), max(w[1] for w in worst), min(w[1] for w in worst), lower))
log('support sizes of the best points found: %s' % sorted(set((w[3], w[2]) for w in worst)))
OUT['global_search'] = {'n_points': len(worst), 'max_gap': max(w[1] for w in worst), 'min_gap': min(w[1] for w in worst),
                        'below_claim': lower}

# ======================================================================= CX-15 (n = 2 part): singularities, stabilisers
log('\n=== CX-15 (n = 2): reduced degrees, nearest non-real singularity to [u1, 1], stabilisers')


def factored_roots(P):
    """roots with multiplicity, found factor by factor (irreducible factors over Q are square-free)."""
    P = sp.Poly(P, s)
    out = []
    if P.degree() <= 0:
        return out
    for g, e in sp.factor_list(P.as_expr())[1]:
        gp = sp.Poly(g, s)
        if gp.degree() == 0:
            continue
        rts = [complex(r) for r in gp.nroots(n=30, maxsteps=500)]
        out += rts * e
    return out


def seg_dist(z):
    x, y = z.real, z.imag
    if u1 <= x <= 1:
        return abs(y)
    return min(abs(z - u1), abs(z - 1))


sing = {}
for nm in SUP:
    nu, de = RED[nm]
    zs = factored_roots(nu)
    ps = factored_roots(de)
    nonreal = [(seg_dist(z), 'zero', z) for z in zs if abs(z.imag) > 1e-12] + \
              [(seg_dist(z), 'pole', z) for z in ps if abs(z.imag) > 1e-12]
    near = min(nonreal, key=lambda q: q[0]) if nonreal else None
    # stabiliser in D7 wr S2 and its orbits on S
    Sset = set(SUP[nm])
    stab = [g for g in SYM if {apply_sym(g, x) for x in Sset} == Sset]
    orbits = set()
    for x in Sset:
        orbits.add(min(apply_sym(g, x) for g in stab))
    sing[nm] = {'deg': (nu.degree(), de.degree()), 'nearest_nonreal': (near[0], near[1], str(near[2])) if near else None,
                'stabiliser': len(stab), 'orbits': len(orbits)}
    log('  %s: reduced %d/%d; nearest non-real %s; stabiliser order %d, %d orbits on S'
        % (nm, nu.degree(), de.degree(), ('%s %.4f%+.4fi at distance %.4f' % (near[1], near[2].real, near[2].imag, near[0]))
           if near else 'none', len(stab), len(orbits)))
OUT['CX-15_n2'] = sing

# ======================================================================= CX-16: bent P5 and triangle-fork thresholds
log('\n=== CX-16: small 2D shapes whose det carries q1, q2, q3')
P5b = [(0, 0), (1, 0), (2, 0), (3, 1), (3, 2)]
E = expo_matrix([7 * a + b for a, b in P5b], 2)
dP5 = topoly([det_bareiss(W_int(E, t)) for t in range(14)])
log('  bent P5 %s (edges a = 1,1,2,1): det = %s' % (P5b, sp.factor(dP5.as_expr())))
target = sp.Poly(sp.expand(q2 * q3), s)
found_tf = []
first_zero_q3 = []
cells = [(a, b) for a in range(4) for b in range(4)]
q3root = float(root_in(q3, 0.8, 0.9)[0])
for k in range(3, 8):
    for comb in itertools.combinations(cells, k):
        S = [7 * a + b for a, b in comb]
        E = expo_matrix(S, 2)
        # connected?
        adj = {i: [j for j in range(k) if j != i and E[i][j] is not None] for i in range(k)}
        seen = {0}
        st = [0]
        while st:
            i = st.pop()
            for j in adj[i]:
                if j not in seen:
                    seen.add(j)
                    st.append(j)
        if len(seen) < k:
            continue
        vals = [det_bareiss(W_int(E, t)) for t in range(2 * k + 1)]
        if k == 6 or k == 5 or k == 7:
            if all(v == target.eval(t) or v == -target.eval(t) for t, v in enumerate(vals)) and 2 * k >= 8:
                Pd = topoly(vals)
                if Pd == target or Pd == -target:
                    found_tf.append(comb)
        # first positive zero at the q3 root?
        Pd = None
        Wq = np.array([[q3root ** e if e is not None else 0.0 for e in row] for row in E])
        if abs(np.linalg.det(Wq)) < 1e-9:
            Pd = topoly(vals)
            if mult(Pd, q3) >= 1:
                pr = sorted(z.real for z in factored_roots(Pd) if abs(z.imag) < 1e-15 and z.real > 0)
                if pr and abs(pr[0] - q3root) < 1e-9:
                    first_zero_q3.append(comb)
log('  shapes (<= 7 cells in a 4x4 window) with det = +-q2*q3 ("triangle-fork"): %d, e.g. %s'
    % (len(found_tf), found_tf[:3]))
log('  shapes (<= 7 cells in a 4x4 window) whose FIRST positive zero of det is the q3 root 0.848375: %d'
    % len(first_zero_q3))
OUT['CX-16'] = {'bentP5_det': str(sp.factor(dP5.as_expr())), 'triangle_fork_examples': [list(c) for c in found_tf[:5]],
                'n_triangle_fork': len(found_tf), 'n_first_zero_q3': len(first_zero_q3)}
OUT['events'] = json.loads(json.dumps(res, default=str))
(HERE / 'complex_v_n2.out.txt').write_text('\n'.join(LOG) + '\n')
(HERE / 'complex_v_n2.json').write_text(json.dumps(OUT, indent=1, default=str))
print('wrote complex_v_n2.out.txt / .json')
