#!/usr/bin/env python3
"""Independent confirmation of the n = 3 zero of det W_SS(s) inside |s| < 1/2 found by complex_v_leeyang.py
(relevant to COMPLEX-seat claim CX-13 and its open question 2), and the n = 3 data of claim CX-15.

  Z1  exact det W_SS(s) of the found 60-state support as an integer polynomial (Bareiss at integer points +
      interpolation); number of zeros inside |s| = 1/2 by the argument principle (mpmath, 50 digits, 40000 points), and
      the smallest singular value of the complex matrix W_SS(s0) at the reported zero (and at a nearby point).
  Z2  a lower-bound scan: is there a smaller |zero| among subsets of that support (greedy deletions)?
  F2  n = 3 singularities of the verified reduced branch functions m_S87, m_S57u (verified in complex_v_n3.py):
      distances to [u1, 1]; stabilisers in Aut(C7^3) = D7 wr S3 (order 16464) and orbit counts.
Run: PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch python -B -W error complex_v_zero_n3.py
"""
import itertools
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

from complex_vlib import det_bareiss, expo, expo_matrix, interp_from_integer_points, states

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
LOG = []
OUT = {}
ST3 = states(3)


def log(msg):
    print(msg, flush=True)
    LOG.append(msg)


def W_int(E, t):
    return [[(t ** a if a is not None else 0) for a in row] for row in E]


rec = json.loads((HERE / 'complex_v_leeyang.json').read_text())['CX-13_n3_search']
S = [sum(c * 7 ** (2 - i) for i, c in enumerate(t)) for t in rec['support']]
E = expo_matrix(S, 3)
k = len(S)
vals = [det_bareiss(W_int(E, t)) for t in range(3 * k + 2)]
co = interp_from_integer_points(vals)
assert all(c.denominator == 1 for c in co)
coefs = [int(c) for c in co]                        # low -> high
P = sp.Poly(list(reversed(coefs)), s)
log('Z1: support of %d states; det W_SS(s) has degree %d, constant term %d' % (k, P.degree(), coefs[0]))
mp.mp.dps = 50
cf = [mp.mpf(c) for c in reversed(coefs)]           # high -> low for polyval


def Pval(z):
    return mp.polyval(cf, z)


Nn = 40000
tot = mp.mpf(0)
prev = Pval(mp.mpf('0.5'))
minabs = abs(prev)
for i in range(1, Nn + 1):
    z = mp.mpf('0.5') * mp.expj(2 * mp.pi * i / Nn)
    cur = Pval(z)
    minabs = min(minabs, abs(cur))
    d = mp.arg(cur / prev)
    tot += d
    prev = cur
wind = tot / (2 * mp.pi)
log('    argument principle on |s| = 1/2: winding number = %s (zeros inside); min |P| on the circle = %s'
    % (mp.nstr(wind, 12), mp.nstr(minabs, 5)))
z0 = complex(rec['zero'][0], rec['zero'][1])
for zz in (z0, z0 * 1.01):
    Wc = np.array([[zz ** a if a is not None else 0 for a in row] for row in E], dtype=complex)
    sv = np.linalg.svd(Wc, compute_uv=False)
    log('    smallest singular value of W_SS(%s) = %.3e (largest %.3f)' % (np.round(zz, 6), sv.min(), sv.max()))
OUT['Z1'] = {'degree': P.degree(), 'winding_inside_half': float(wind), 'zero': [z0.real, z0.imag],
             'support': rec['support']}
# polymer-gas reading of the smallest zero: is it near the imaginary axis because of a near-symmetry?
log('    |s0| = %.10f' % abs(z0))

# Z2: greedy deletions inside that support (cheap), to see whether a smaller zero exists nearby
Eall = np.array([[(-1 if expo(x, y) is None else expo(x, y)) for y in ST3] for x in ST3], dtype=np.int8)


def fmin(T):
    kk = len(T)
    Es = Eall[np.ix_(T, T)]
    C = np.zeros((3 * kk, 3 * kk))
    for a in range(3):
        C[:kk, a * kk:(a + 1) * kk] = -(Es == a + 1).astype(float)
    C[kk:2 * kk, :kk] = np.eye(kk)
    C[2 * kk:, kk:2 * kk] = np.eye(kk)
    mu = np.linalg.eigvals(C)
    return 1.0 / np.abs(mu).max()


cur = list(S)
fcur = fmin(cur)
improved = True
while improved and len(cur) > 3:
    improved = False
    for x in list(cur):
        T = [y for y in cur if y != x]
        f = fmin(T)
        if f < fcur - 1e-12:
            cur, fcur, improved = T, f, True
            break
log('Z2: greedy deletions from the 60-state support: smallest |zero| %.6f with %d states' % (fcur, len(cur)))
OUT['Z2'] = {'min_abs': float(fcur), 'size': len(cur), 'support': [list(ST3[x]) for x in sorted(cur)]}

# F2: n = 3 singularities and stabilisers
u1 = 1 / (2 * math.cos(math.pi / 7))


def seg_dist(z):
    if u1 <= z.real <= 1:
        return abs(z.imag)
    return min(abs(z - u1), abs(z - 1))


q3 = s ** 4 + s ** 3 + s ** 2 - s - 1
forms = {'S87': ((s - 1) * (s + 1) ** 3 * (s ** 2 - s - 1) * q3,
                 s ** 10 - 40 * s ** 9 + 29 * s ** 8 + 181 * s ** 7 - 82 * s ** 6 - 360 * s ** 5 - 46 * s ** 4 + 413 * s ** 3
                 + 177 * s ** 2 - 162 * s - 87),
         'S57u': ((s + 1) ** 3 * q3,
                  25 * s ** 7 + 64 * s ** 6 + 115 * s ** 5 + 206 * s ** 4 + 128 * s ** 3 - 105 * s ** 2 - 168 * s - 57)}
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S57 = json.loads((HERE.parent / 'checks' / 'complex_n3_golden57.json').read_text())['S57u']
D7 = [(e, c) for e in (1, -1) for c in range(7)]
AUT = [(perm, g) for perm in itertools.permutations(range(3)) for g in itertools.product(D7, repeat=3)]


def act(a, x):
    perm, g = a
    t = ST3[x]
    t = tuple(t[perm[i]] for i in range(3))
    t = tuple((g[i][0] * t[i] + g[i][1]) % 7 for i in range(3))
    return 49 * t[0] + 7 * t[1] + t[2]


# sanity: every map in AUT is an automorphism of the strong product (preserves the exponent pattern)
pairs = [(x, y) for x in range(0, 343, 17) for y in range(0, 343, 13)]
assert all(expo(ST3[act(a, x)], ST3[act(a, y)]) == expo(ST3[x], ST3[y]) for a in AUT[::97] for x, y in pairs)
for nm, (nu, de) in forms.items():
    zs, ps = [], []
    for expr, lst in ((nu, zs), (de, ps)):
        for gfac, e in sp.factor_list(expr)[1]:
            gp = sp.Poly(gfac, s)
            if gp.degree() > 0:
                lst += [complex(r) for r in gp.nroots(n=30, maxsteps=500)] * e
    cand = [(seg_dist(z), 'zero', z) for z in zs if abs(z.imag) > 1e-12] + \
           [(seg_dist(z), 'pole', z) for z in ps if abs(z.imag) > 1e-12]
    near = min(cand, key=lambda q: q[0])
    Sset = set(S87 if nm == 'S87' else S57)
    stab = [a for a in AUT if {act(a, x) for x in Sset} == Sset]
    orbits = {min(act(a, x) for a in stab) for x in Sset}
    log('F2: %s reduced %d/%d; nearest non-real %s %.6f%+.6fi at distance %.6f (< 0.72: %s); stabiliser order %d in '
        'D7 wr S3 (|G| = %d), %d orbits on S'
        % (nm, sp.Poly(nu, s).degree(), sp.Poly(de, s).degree(), near[1], near[2].real, near[2].imag, near[0],
           near[0] < 0.72, len(stab), len(AUT), len(orbits)))
    OUT['F2_' + nm] = {'nearest': [near[1], near[2].real, near[2].imag, near[0]], 'stabiliser': len(stab),
                       'orbits': len(orbits)}

(HERE / 'complex_v_zero_n3.out.txt').write_text('\n'.join(LOG) + '\n')
(HERE / 'complex_v_zero_n3.json').write_text(json.dumps(OUT, indent=1, default=str))
print('wrote complex_v_zero_n3.out.txt / .json')

# H3: radius guaranteed zero-free at n = 3 by the half-plane argument (spread of arg(mu_j mu_k mu_l) = 3*spread < pi),
#     minimised over the direction of s; and the same at n = 2 (2*spread < pi) for comparison.
cs = [math.cos(2 * math.pi * j / 7) for j in range(7)]


def spread(r, w):
    a = [math.atan2((2 * r * c) * math.sin(w), 1 + (2 * r * c) * math.cos(w)) for c in cs]
    return max(a) - min(a)


def radius(nn):
    best = 1.0
    for w in np.linspace(0, math.pi, 2001):
        lo, hi = 0.0, 0.5
        if nn * spread(hi * (1 - 1e-12), w) < math.pi:
            continue
        for _ in range(60):
            mid = (lo + hi) / 2
            if nn * spread(mid, w) < math.pi:
                lo = mid
            else:
                hi = mid
        best = min(best, lo)
    return best


r2, r3 = radius(2), radius(3)
log('H3: half-plane radius (all eigenvalue products of W = M^(x)n in an open half-plane) minimised over the direction of s: '
    'n = 2: %s ; n = 3: %.6f. So at n = 3 every det W_SS is zero-free for |s| < %.6f, and the true n = 3 minimum |zero| '
    'over supports lies in [%.6f, 0.365572]' % ('>= 0.5 (no direction binds below 1/2)' if r2 >= 0.5 else '%.6f' % r2,
                                                  r3, r3, r3))
OUT['H3'] = {'r2': r2, 'r3': r3}
(HERE / 'complex_v_zero_n3.out.txt').write_text('\n'.join(LOG) + '\n')
(HERE / 'complex_v_zero_n3.json').write_text(json.dumps(OUT, indent=1, default=str))
