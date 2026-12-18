#!/usr/bin/env python3
"""Adversarial check of TMP-18 (polyplet thresholds and family rules) and TMP-20 (block Riccati / Haynsworth /
symplectic transfer).

Independent methods: my own enumeration of free polyplets (growth + canonical form under the 8 symmetries of the
square); determinants as exact integer polynomials by evaluation at integer points + Newton interpolation; smallest
positive root by exact Sturm sequences over Q and rational bisection; minimal polynomial by factorisation of the
integer polynomial (SymPy factor_list) cross-checked by PSLQ integer-relation search (mpmath.findpoly); family
rules tested on wider planar families than the seat's; Haynsworth additivity tested on my own random block-
tridiagonal supports (n = 2 and n = 3 geometries).
OEIS A030222 (fetched 2026-12-18): "Number of n-polyplets (polyominoes connected at edges or corners); may contain
holes": 1, 2, 5, 22, 94, 524, 3031, ...
"""
import itertools
import json
import re
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_adv_lib import (adj_count, pinterp, ptrim, peval, squarefree, sturm_count)  # noqa: E402

mp.mp.dps = 60
OUT, FAIL, RES = [], [], {}
T0 = time.time()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def check(name, ok, detail=''):
    say(('PASS ' if ok else 'FAIL ') + name + (('  ' + detail) if detail else ''))
    if not ok:
        FAIL.append(name)


# ------------------------------------------------------------------------------------------- enumeration
def normalize(cells):
    mx = min(c[0] for c in cells)
    my = min(c[1] for c in cells)
    return tuple(sorted((x - mx, y - my) for x, y in cells))


SYMS = [lambda x, y: (x, y), lambda x, y: (-x, y), lambda x, y: (x, -y), lambda x, y: (-x, -y),
        lambda x, y: (y, x), lambda x, y: (-y, x), lambda x, y: (y, -x), lambda x, y: (-y, -x)]


def canon2(cells):
    return min(normalize([f(x, y) for x, y in cells]) for f in SYMS)


shapes = {1: {((0, 0),)}}
for k in range(2, 7):
    nxt = set()
    for sh in shapes[k - 1]:
        cs = set(sh)
        for (x, y) in sh:
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    c = (x + dx, y + dy)
                    if c not in cs:
                        nxt.add(canon2(list(cs | {c})))
    shapes[k] = nxt
counts = [len(shapes[k]) for k in range(1, 7)]
check('TMP-18 free polyplets with <= 6 cells: counts %s = OEIS A030222 (1, 2, 5, 22, 94, 524), total %d'
      % (counts, sum(counts)), counts == [1, 2, 5, 22, 94, 524] and sum(counts) == 648)


# ------------------------------------------------------------------------------------------- thresholds
def det_int(M):
    """exact determinant of an integer matrix (Fractions)."""
    M = [[Fr(v) for v in r] for r in M]
    n = len(M)
    det = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, n):
            if M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return det


def coupling(a, b, x):
    c = adj_count(a, b)          # planar cells with |dx|,|dy| <= 1 and no wrap for <= 6 cells
    if c is None:
        return 0
    return x ** c


def det_poly(cells):
    k = len(cells)
    xs = list(range(2 * k + 3))
    return pinterp(xs, [det_int([[coupling(a, b, x) for b in cells] for a in cells]) for x in xs])


def sturm_seq(a):
    from temporal_adv_lib import pdivmod, pderiv, pscale
    seq = [ptrim(a), pderiv(a)]
    while seq[-1] and len(seq[-1]) > 1:
        _, r = pdivmod(seq[-2], seq[-1])
        seq.append(pscale(r, Fr(-1)))
    return [q for q in seq if q]


def sturm_changes(seq, x):
    vals = [v for v in (peval(q, x) for q in seq) if v != 0]
    return sum(1 for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))


def smallest_root_upto1(P):
    """(lo, hi) isolating the smallest root of P in (0, 1], or None; exact Sturm bisection (sequence built once)."""
    sq = squarefree(P)
    seq = sturm_seq(sq)
    c0 = sturm_changes(seq, Fr(0))
    if c0 - sturm_changes(seq, Fr(1)) == 0:
        return None, sq
    lo, hi = Fr(0), Fr(1)
    for _ in range(100):
        mid = (lo + hi) / 2
        if c0 - sturm_changes(seq, mid) >= 1:
            hi = mid
        else:
            lo = mid
    return (lo, hi), sq


S = sp.Symbol('s')


def minpoly_of(P, iv):
    Pz = sp.Poly(sum(sp.Rational(c.numerator, c.denominator) * S ** i for i, c in enumerate(P)), S)
    lo, hi = iv
    for f, e in sp.factor_list(Pz)[1]:
        fl = [Fr(int(c)) for c in reversed(f.all_coeffs())]
        if sturm_count(squarefree(fl), lo, hi) >= 1:
            g = sp.Poly(f, S)
            if g.LC() < 0:
                g = -g
            return tuple(int(c) for c in g.all_coeffs())
    raise AssertionError('no factor vanishes in the isolating interval')


def sigma(k):
    return 1 / (2 * mp.cos(mp.pi / (k + 1)))


def classify(v):
    for k in range(2, 100):
        if abs(v - sigma(k)) < mp.mpf('1e-38'):
            return 'ladder sigma_%d' % k
        if abs(v * v - sigma(k)) < mp.mpf('1e-38'):
            return 'sqrt(sigma_%d)' % k
    return 'new'


distinct = {}
per_shape = []
t1 = time.time()
for k in range(1, 7):
    for sh in sorted(shapes[k]):
        cells = list(sh)
        P = det_poly(cells)
        iv, sq = smallest_root_upto1(P)
        if iv is None:
            per_shape.append((sh, None))
            continue
        lo, hi = iv
        if hi == 1 or (peval(sq, Fr(1)) == 0 and sturm_count(sq, Fr(0), Fr(1) - Fr(1, 2 ** 70)) == 0):
            per_shape.append((sh, 1))
            continue
        mpol = minpoly_of(P, iv)
        val = (mp.mpf(lo.numerator) / lo.denominator + mp.mpf(hi.numerator) / hi.denominator) / 2
        val = mp.findroot(lambda x: mp.polyval(list(mpol), x), val)      # 60-digit refinement on the minimal poly
        key = (mpol, mp.nstr(val, 40))
        distinct.setdefault(key, []).append(sh)
        per_shape.append((sh, key))
say('   thresholds for 648 shapes computed exactly in %.0fs' % (time.time() - t1))
vals = sorted(distinct.keys(), key=lambda k_: mp.mpf(k_[1]))
classes = {}
for key in vals:
    v = mp.mpf(key[1])
    c = classify(v)
    classes[key] = c
nlad = sum(c.startswith('ladder') for c in classes.values())
nsq = sum(c.startswith('sqrt') for c in classes.values())
new = [k_ for k_, c in classes.items() if c == 'new']
check('TMP-18 distinct thresholds below 1: %d = %d ladder + %d sqrt(ladder) + %d new' % (len(vals), nlad, nsq, len(new)),
      (len(vals), nlad, nsq, len(new)) == (89, 4, 9, 76))
lad_vals = sorted(c for c in classes.values() if c.startswith('ladder'))
sq_vals = sorted((int(c.split('_')[1].rstrip(')')) for c in classes.values() if c.startswith('sqrt')))
check('TMP-18 the ladder values are sigma_3..sigma_6 (u1, 1/sqrt3, 1/phi, 1/sqrt2); the square roots are sqrt(sigma_k), '
      'k = %s' % sq_vals, lad_vals == ['ladder sigma_3', 'ladder sigma_4', 'ladder sigma_5', 'ladder sigma_6']
      and sq_vals == list(range(3, 12)))
U1 = sigma(6)
r3, phi_inv, r2 = 1 / mp.sqrt(3), (mp.sqrt(5) - 1) / 2, 1 / mp.sqrt(2)
bins = {'(u1,1/sqrt3)': 0, '[1/sqrt3,1/phi)': 0, '[1/phi,1/sqrt2)': 0, '[1/sqrt2,1)': 0, 'below u1': 0}
for k_ in new:
    v = mp.mpf(k_[1])
    if v <= U1:
        bins['below u1'] += 1
    elif v < r3:
        bins['(u1,1/sqrt3)'] += 1
    elif v < phi_inv:
        bins['[1/sqrt3,1/phi)'] += 1
    elif v < r2:
        bins['[1/phi,1/sqrt2)'] += 1
    else:
        bins['[1/sqrt2,1)'] += 1
check('TMP-18 new values by interval: %s (claimed 1, 8, 64, 3)' % bins,
      [bins[b] for b in ('(u1,1/sqrt3)', '[1/sqrt3,1/phi)', '[1/phi,1/sqrt2)', '[1/sqrt2,1)')] == [1, 8, 64, 3]
      and bins['below u1'] == 0)
degs = {}
for k_ in new:
    degs[len(k_[0]) - 1] = degs.get(len(k_[0]) - 1, 0) + 1
check('TMP-18 minimal-polynomial degrees of the new values range over 3..12: %s (seat: 3:3 4:7 5:3 6:16 8:29 10:12 12:6)'
      % dict(sorted(degs.items())), min(degs) == 3 and max(degs) == 12 and dict(sorted(degs.items())) ==
      {3: 3, 4: 7, 5: 3, 6: 16, 8: 29, 10: 12, 12: 6})
# PSLQ cross-check of every degree
bad = []
with mp.workdps(250):
    for k_ in new:
        coeffs = list(k_[0])
        vhi = mp.findroot(lambda x: mp.polyval(coeffs, x), mp.mpf(k_[1]))   # 250-digit root of the factored poly
        rel = mp.findpoly(vhi, len(coeffs) - 1, maxcoeff=10 ** 8, maxsteps=200000)
        lower = mp.findpoly(vhi, len(coeffs) - 2, maxcoeff=10 ** 8, maxsteps=200000) if len(coeffs) > 2 else None
        if rel is None or lower is not None or [abs(c) for c in rel] != [abs(c) for c in coeffs]:
            bad.append((k_, rel, lower))
check('TMP-18 PSLQ (mpmath.findpoly) finds an integer relation of exactly the factored degree for all 76 new values',
      not bad, str(bad[:3]))
want = {'0.571521996020': 's**8 - 3*s**6 - 2*s**4 + 4*s**2 - 1', '0.605000333706': '2*s**4 + 2*s**2 - 1'}
v1 = [k_ for k_ in new if mp.nstr(mp.mpf(k_[1]), 12) in ('0.571521996020', '0.57152199602')]
v2 = [k_ for k_ in new if abs(mp.mpf(k_[1]) - mp.sqrt((mp.sqrt(3) - 1) / 2)) < 1e-40]
check('TMP-18 the new value in (u1, 1/sqrt3) is 0.571522 and 0.605000 = sqrt((sqrt3-1)/2) is among the new values',
      len(v1) == 1 and len(v2) == 1)
# compare with the seat's list of distinct values
seat_txt = (HERE.parent / 'checks' / 'temporal_shapes2d.out.txt').read_text()
blk = seat_txt[seat_txt.index('distinct threshold values (all classes) below 1, sorted:'):seat_txt.index('=== Part B')]
seat_vals = [float(x) for x in re.findall(r'^\s+(0\.\d{12})', blk, re.M)]
mine = sorted(float(mp.mpf(k_[1])) for k_ in vals)
check('TMP-18 my 89 values coincide with the seat\'s sorted list (to 1e-11)', len(seat_vals) == len(mine) and
      all(abs(a - b) < 1e-11 for a, b in zip(seat_vals, mine)))
RES['distinct'] = [(mp.nstr(mp.mpf(k_[1]), 15), classes[k_], list(k_[0]), len(distinct[k_])) for k_ in vals]


# ------------------------------------------------------------------------------------------- family rules
def thr_numeric(cells, torus=False):
    k = len(cells)
    A = np.zeros((k, k))
    D2 = np.zeros((k, k))
    for i, a in enumerate(cells):
        for j, b in enumerate(cells):
            if i == j:
                continue
            if torus:
                dx = (a[0] - b[0]) % 7
                dy = (a[1] - b[1]) % 7
                dx = min(dx, 7 - dx)
                dy = min(dy, 7 - dy)
            else:
                dx, dy = abs(a[0] - b[0]), abs(a[1] - b[1])
            if max(dx, dy) == 1:
                if dx + dy == 1:
                    A[i, j] = 1
                else:
                    D2[i, j] = 1
    lam = lambda s: np.linalg.eigvalsh(np.eye(k) + s * A + s * s * D2)[0]  # noqa: E731
    lo, hi = 0.0, 1.0
    if lam(hi) > 1e-12:
        return None
    for _ in range(70):
        mid = (lo + hi) / 2
        if lam(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def sig(k):
    return float(sigma(k)) if k >= 2 else np.inf


say('')
say('=== TMP-18 family rules (planar shapes; thresholds by bisection on lambda_min)')
ok_rect, ok_L, ok_T, ok_plus, ok_diag = True, True, True, True, True
viol = []
for a in range(1, 7):
    for b in range(a, 7):
        if a * b == 1:
            continue
        cells = [(x, y) for x in range(a) for y in range(b)]
        th = thr_numeric(cells)
        exp = min(sig(a), sig(b))
        # when sigma_a = sigma_b (squares, or s = 1) the product eigenvalue lambda_min(T_a)^2 is quadratic in the
        # distance to the threshold, so float bisection resolves only ~1e-8; add an exact-direction sign test
        tol = 1e-7 if (a == b or exp == 1.0) else 1e-9
        k_ = a * b
        Arook = np.zeros((k_, k_))
        Ad = np.zeros((k_, k_))
        for i_, c1 in enumerate(cells):
            for j_, c2 in enumerate(cells):
                dx, dy = abs(c1[0] - c2[0]), abs(c1[1] - c2[1])
                if max(dx, dy) == 1:
                    (Arook if dx + dy == 1 else Ad)[i_, j_] = 1
        lm = lambda s: np.linalg.eigvalsh(np.eye(k_) + s * Arook + s * s * Ad)[0]  # noqa: E731
        sign_ok = lm(exp - 1e-5) > 0 and (exp >= 1 or lm(exp + 1e-5) < 0)
        if th is None or abs(th - exp) > tol or not sign_ok:
            ok_rect = False
            viol.append(('rect', a, b, th, exp))
check('TMP-18 rectangles a x b (1 <= a <= b <= 6): threshold min(sigma_a, sigma_b)', ok_rect, str(viol[:4]))
viol = []
for a in range(1, 7):
    for b in range(1, 7):
        cells = [(0, 0)] + [(i, 0) for i in range(1, a + 1)] + [(0, j) for j in range(1, b + 1)]
        th = thr_numeric(cells)
        exp = sig(max(a, b) + 1)
        if th is None or abs(th - exp) > 1e-9:
            ok_L = False
            viol.append(('L', a, b, th, exp))
check('TMP-18 L-shapes, arms a, b = 1..6: threshold sigma(longest line) = sigma_{max(a,b)+1}', ok_L, str(viol[:4]))
viol = []
for c in range(1, 4):
    for tlen in range(1, 7):
        cells = [(i, 0) for i in range(-c, c + 1)] + [(0, j) for j in range(1, tlen + 1)]
        th = thr_numeric(cells)
        exp = sig(max(2 * c + 1, tlen + 1))
        if th is None or abs(th - exp) > 1e-9:
            ok_T = False
            viol.append(('T', 2 * c + 1, tlen, th, exp))
check('TMP-18 T-shapes, centred bar 3/5/7 and stem 1..6: threshold sigma(longest line)', ok_T, str(viol[:4]))
viol = []
for a, b, c, d in itertools.product(range(1, 5), repeat=4):
    cells = [(0, 0)] + [(i, 0) for i in range(1, a + 1)] + [(-i, 0) for i in range(1, b + 1)] + \
            [(0, j) for j in range(1, c + 1)] + [(0, -j) for j in range(1, d + 1)]
    th = thr_numeric(cells)
    exp = sig(max(a + b + 1, c + d + 1))
    if th is None or abs(th - exp) > 1e-9:
        ok_plus = False
        viol.append(('plus', a, b, c, d, th, exp))
check('TMP-18 plus shapes with arms (a,b,c,d) in 1..4 (256 shapes, unequal arms included): threshold '
      'sigma(longest line)', ok_plus, str(viol[:4]))
# off-centre T (a bar with a perpendicular stem at any position) - exploratory, not claimed
viol_off = []
for L in range(2, 7):
    for j in range(L):
        for tlen in range(1, 6):
            cells = [(i, 0) for i in range(L)] + [(j, y) for y in range(1, tlen + 1)]
            th = thr_numeric(cells)
            exp = sig(max(L, tlen + 1))
            if th is None or abs(th - exp) > 1e-9:
                viol_off.append((L, j, tlen, th, exp))
say('INFO off-centre T / Y shapes (bar L <= 6, stem at any position, length <= 5): %d of %d violate '
    '"threshold = sigma(longest line)"%s' % (len(viol_off), 5 * 6 * 5 // 2 * 0 + sum(L * 5 for L in range(2, 7)),
                                            (': e.g. ' + str(viol_off[:3])) if viol_off else ''))
for k in range(2, 7):
    th = thr_numeric([(i, i) for i in range(k)])
    ok_diag &= th is not None and abs(th - float(mp.sqrt(sigma(k)))) < 1e-9
th7 = thr_numeric([(i, i) for i in range(7)], torus=True)
check('TMP-18 diagonal windows of k = 2..6 cells: sqrt(sigma_k); full torus diagonal (7 cells): sqrt(u1) = %.6f'
      % float(mp.sqrt(U1)), ok_diag and abs(th7 - float(mp.sqrt(U1))) < 1e-9)
# planar vs torus caveat: the plus of arm 3 contains a full row of 7 cells
pl3 = [(0, 0)] + [(i, 0) for i in (1, 2, 3, -1, -2, -3)] + [(0, j) for j in (1, 2, 3, -1, -2, -3)]
say('INFO plus of arm 3 (13 cells): planar threshold %.6f (sigma_7); on the 7-torus its rows close into C7: %.6f (u1)'
    % (thr_numeric(pl3), thr_numeric([((x % 7), (y % 7)) for x, y in pl3], torus=True)))

# ------------------------------------------------------------------------------------------- TMP-20
say('')
say('=== TMP-20 block Riccati along one coordinate, Haynsworth inertia additivity, symplectic transfer')
rng = np.random.default_rng(99)


def gram_float(cells, s):
    k = len(cells)
    G = np.eye(k)
    for i in range(k):
        for j in range(k):
            if i != j:
                c = adj_count(cells[i], cells[j])
                if c is not None:
                    G[i, j] = s ** c
    return G


def inertia(M, tol=1e-9):
    ev = np.linalg.eigvalsh(M)
    return np.array([(ev > tol).sum(), (ev < -tol).sum(), (np.abs(ev) <= tol).sum()])


ncase = nskip = 0
ok = True
for trial in range(6000):
    n = 2 if trial % 2 == 0 else 3
    k = rng.integers(2, 7)                       # time length (planar time: rows t, t+1 coupled only)
    rows = []
    for t in range(k):
        m_ = rng.integers(1, 5)
        if n == 2:
            pts = sorted(set(int(v) for v in rng.integers(0, 7, size=m_)))
            rows.append([(t, v) for v in pts])
        else:
            pts = sorted(set((int(a), int(b)) for a, b in rng.integers(0, 7, size=(m_, 2))))
            rows.append([(t,) + p for p in pts])
    cells = [c for r in rows for c in r]
    s = rng.uniform(0.3, 1.2)
    # time is planar: forbid wrap-around coupling between t = 0 and t = k-1 by construction (k <= 6 < 7)
    G = gram_float(cells, s)
    sizes = [len(r) for r in rows]
    offs = np.cumsum([0] + sizes)
    Z = None
    tot = np.zeros(3, dtype=int)
    singular = False
    for t in range(k):
        Bt = G[offs[t]:offs[t + 1], offs[t]:offs[t + 1]]
        if t == 0:
            Z = Bt
        else:
            C = G[offs[t - 1]:offs[t], offs[t]:offs[t + 1]]
            if abs(np.linalg.det(Z)) < 1e-8 or np.min(np.abs(np.linalg.eigvalsh(Z))) < 1e-8:
                singular = True
                break
            Z = Bt - C.T @ np.linalg.solve(Z, C)
        if np.min(np.abs(np.linalg.eigvalsh(Z))) < 1e-8:
            singular = True
            break
        tot += inertia(Z)
    if singular or np.min(np.abs(np.linalg.eigvalsh(G))) < 1e-8:
        nskip += 1
        continue
    ok &= (tot == inertia(G)).all()
    ncase += 1
check('TMP-20 Haynsworth additivity In(W_SS) = sum_t In(Z_t) on %d random block-tridiagonal supports (n = 2, 3; '
      'random s in (0.3, 1.2); %d near-singular cases skipped)' % (ncase, nskip), ok)
okS = True
for trial in range(500):
    r = rng.integers(1, 7)
    B = rng.normal(size=(r, r))
    B = B + B.T
    C = rng.normal(size=(r, r))
    Ci = np.linalg.inv(C)
    M = np.block([[B @ Ci, -C.T], [Ci, np.zeros((r, r))]])
    J = np.block([[np.zeros((r, r)), np.eye(r)], [-np.eye(r), np.zeros((r, r))]])
    okS &= np.allclose(M.T @ J @ M, J, atol=1e-8 * max(1, np.abs(M).max() ** 2))
    Zs = rng.normal(size=(r, r))
    Zs = Zs + Zs.T + 5 * np.eye(r)
    P_, Q_, R_ = B @ Ci, -C.T, Ci
    lf = (P_ @ Zs + Q_) @ np.linalg.inv(R_ @ Zs)
    okS &= np.allclose(lf, B - C.T @ np.linalg.solve(Zs, C), atol=1e-7 * max(1, np.abs(lf).max()))
check('TMP-20 M = [[B C^-1, -C^T],[C^-1, 0]] is symplectic (M^T J M = J) for random symmetric B and invertible C, and '
      'its linear-fractional action is Z -> B - C^T Z^-1 C (500 cases)', okS)
okP = True
for trial in range(300):
    m_ = rng.integers(1, 6)
    R = sorted(set(int(v) for v in rng.integers(0, 7, size=m_)))
    k = rng.integers(2, 7)
    s = rng.uniform(0.3, 0.95)
    cells = [(t, v) for t in range(k) for v in R]
    G = gram_float(cells, s)
    WR = gram_float([(0, v) for v in R], s)
    d = 1.0
    Z = WR
    for t in range(1, k):
        C = G[:len(R), len(R):2 * len(R)] if t == 1 else s * WR
        if abs(d) < 1e-9:
            break
        Z = WR - (s * WR).T @ np.linalg.solve(Z, s * WR)
        d = 1 - s * s / d
        okP &= np.allclose(Z, d * WR, atol=1e-9)
check('TMP-20 product shapes R x P_k: block pivots Z_t = d_t W_R with d_t the scalar Mobius pivots (300 cases)', okP)

say('')
say('ALL PASS' if not FAIL else 'FAILURES: %s' % FAIL)
say('total time %.0fs' % (time.time() - T0))
(HERE / 'temporal_adv_shapes.out.txt').write_text('\n'.join(OUT) + '\n')
(HERE / 'temporal_adv_shapes.json').write_text(json.dumps(RES, indent=1, default=str) + '\n')
