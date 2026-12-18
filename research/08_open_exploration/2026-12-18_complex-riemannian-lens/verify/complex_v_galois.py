#!/usr/bin/env python3
"""Adversarial verification of COMPLEX-seat claims CX-1, CX-2, CX-3, CX-11 (no code shared with ../checks/ or with the
seat's verify/verify_complex_*.py; only verify/complex_vlib.py, written for this verification).

Methods (chosen to differ from the seat's):
  CX-1  det(I+sA(C_N)) from the matching + cycle expansion (not a matrix determinant); exact integer determinants at
        integer points + exact interpolation as a second route; minimal polynomials of 1/(2cos(k pi/N)) by sympy's
        minimal_polynomial on the closed-form cosines; the Galois map checked as an exact polynomial remainder AND as an
        exact identity in cos(theta).
  CX-2  minimal polynomial of theta from the closed form; resultant from a hand-built 4x4 Sylvester matrix.
  CX-3  complete splitting decided by brute-force root counting mod p for every prime p < 5000, p != 5, 7.
  CX-11 det(I+sA(P_k)) (exact integer determinants + interpolation) against I(P_{k-1}; -s^2) from brute-force
        enumeration of independent sets (k <= 16) and from the path recursion (k <= 30).
Run: PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch python -B -W error complex_v_galois.py
"""
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import sympy as sp

from complex_vlib import det_bareiss, interp_from_integer_points

HERE = Path(__file__).resolve().parent
s, x, th = sp.symbols('s x theta')
mp.mp.dps = 50
OUT = {}
LOG = []


def log(msg):
    print(msg)
    LOG.append(msg)


def det_poly_pencil(adj_pairs, nverts):
    """det(I + s A) for the graph with the given edges, by exact integer determinants at s = 0..nverts and interpolation."""
    vals = []
    for t in range(nverts + 1):
        M = [[1 if i == j else 0 for j in range(nverts)] for i in range(nverts)]
        for (i, j) in adj_pairs:
            M[i][j] = t
            M[j][i] = t
        vals.append(det_bareiss(M))
    c = interp_from_integer_points(vals)
    return sp.Poly(list(reversed([sp.Rational(v.numerator, v.denominator) for v in c])), s)


def matchings_count(edges, nverts):
    """number of k-matchings for each k, brute force."""
    cnt = {}
    E = list(edges)
    for r in range(0, nverts // 2 + 1):
        c = 0
        for comb in itertools.combinations(E, r):
            used = set()
            ok = True
            for (i, j) in comb:
                if i in used or j in used:
                    ok = False
                    break
                used.add(i)
                used.add(j)
            if ok:
                c += 1
        cnt[r] = c
    return cnt


def cycle_det_by_polymers(N):
    """det(I + sA(C_N)) = sum_M (-s^2)^|M| + 2(-1)^(N-1) s^N (the only cycle polymer of C_N is C_N itself)."""
    edges = [(i, (i + 1) % N) for i in range(N)]
    mk = matchings_count(edges, N)
    return sp.Poly(sum(c * (-s ** 2) ** k for k, c in mk.items()) + 2 * (-1) ** (N - 1) * s ** N, s)


# ======================================================================= CX-1
log('=== CX-1: singular points, Galois orbits, the map g(s) = s^2/(2s^2-1)')
cubic = sp.Poly(s ** 3 - 2 * s ** 2 - s + 1, s)
dC7 = cycle_det_by_polymers(7)
dC7b = det_poly_pencil([(i, (i + 1) % 7) for i in range(7)], 7)
claimC7 = sp.Poly((2 * s + 1) * (s ** 3 - 2 * s ** 2 - s + 1) ** 2, s)
ok_c7 = dC7 == claimC7 and dC7b == claimC7
log('det(I+sA(C7)) by polymer expansion = %s ; by integer dets = same: %s ; equals (2s+1)(s^3-2s^2-s+1)^2: %s'
    % (dC7.as_expr(), dC7b == dC7, ok_c7))
disc = sp.discriminant(cubic.as_expr(), s)
log('discriminant of s^3-2s^2-s+1 = %s (square: %s); irreducible over Q: %s'
    % (disc, sp.sqrt(disc).is_integer, len(sp.factor_list(cubic.as_expr())[1]) == 1))
roots_claim = {'u1': 1 / (2 * sp.cos(sp.pi / 7)), '1/(2cos 3pi/7)': 1 / (2 * sp.cos(3 * sp.pi / 7)),
               '-1/(2cos 2pi/7)': -1 / (2 * sp.cos(2 * sp.pi / 7))}
num_claim = {'u1': 0.5549581321, '1/(2cos 3pi/7)': 2.2469796037, '-1/(2cos 2pi/7)': -0.8019377358}
ok_roots = True
for k, e in roots_claim.items():
    mpoly = sp.minimal_polynomial(e, x)
    val = float(sp.N(e, 30))
    good = sp.Poly(mpoly, x) == sp.Poly(cubic.as_expr().subs(s, x), x) and abs(val - num_claim[k]) < 6e-11
    ok_roots &= good
    log('  %-16s = %.12f  minimal polynomial %s  matches cubic and 10-digit value: %s' % (k, val, mpoly, good))
dC5 = cycle_det_by_polymers(5)
ok_c5 = dC5 == sp.Poly((2 * s + 1) * (s ** 2 + s - 1) ** 2, s)
r5 = sorted(float(r) for r in sp.solve(s ** 2 + s - 1, s))
log('det(I+sA(C5)) = %s = (2s+1)(s^2+s-1)^2: %s ; orbit %s = {-phi, 1/phi}' % (dC5.as_expr(), ok_c5, r5))

# path dets and thresholds, k = 2..8
claimed_minpoly = {2: x - 1, 3: 2 * x ** 2 - 1, 4: x ** 2 + x - 1, 5: 3 * x ** 2 - 1, 6: x ** 3 - 2 * x ** 2 - x + 1,
                   7: 2 * x ** 4 - 4 * x ** 2 + 1, 8: x ** 3 + 3 * x ** 2 - 1}
claimed_pathdet = {2: (1 - s) * (1 + s), 3: 1 - 2 * s ** 2, 4: (s ** 2 - s - 1) * (s ** 2 + s - 1),
                   5: (s - 1) * (s + 1) * (3 * s ** 2 - 1), 6: -(s ** 3 - 2 * s ** 2 - s + 1) * (s ** 3 + 2 * s ** 2 - s - 1),
                   7: -(2 * s ** 2 - 1) * (2 * s ** 4 - 4 * s ** 2 + 1),
                   8: (s - 1) * (s + 1) * (s ** 3 - 3 * s ** 2 + 1) * (s ** 3 + 3 * s ** 2 - 1)}
ok_paths = True
for k in range(2, 9):
    dk = det_poly_pencil([(i, i + 1) for i in range(k - 1)], k)
    thr = 1 / (2 * sp.cos(sp.pi / (k + 1)))
    mpol = sp.minimal_polynomial(thr, x)
    same_det = dk == sp.Poly(sp.expand(claimed_pathdet[k]), s)
    same_mp = sp.Poly(mpol, x) == sp.Poly(claimed_minpoly[k], x) or sp.Poly(mpol, x) == sp.Poly(-claimed_minpoly[k], x)
    # threshold = smallest positive root of det(I+sA(P_k)) ; it is a root of the claimed minimal polynomial
    pos = sorted(r for r in sp.Poly(dk, s).nroots(n=30) if abs(sp.im(r)) < 1e-25 and sp.re(r) > 0)
    first = float(sp.re(pos[0]))
    thr_ok = abs(first - float(thr)) < 1e-20
    ok_paths &= same_det and same_mp and thr_ok
    log('  P%d: det = %s  [claimed factorisation: %s]; threshold %.12f = first positive zero: %s; minpoly %s [claimed: %s]'
        % (k, sp.factor(dk.as_expr()), same_det, float(thr), thr_ok, mpol, same_mp))

# Galois generator zeta -> zeta^2 as g(s) = s^2/(2s^2-1)
g = s ** 2 / (2 * s ** 2 - 1)
ok_g = True
for N in (3, 5, 7, 9, 11, 13, 15):
    # singular points of det(I+sA(C_N)): s_j = -1/(2cos(2 pi j/N)), j = 0..N-1; g must map s_j to s_{2j}
    for j in range(N):
        sj = mp.mpf(-1) / (2 * mp.cos(2 * mp.pi * j / N))
        s2j = mp.mpf(-1) / (2 * mp.cos(2 * mp.pi * (2 * j % N) / N))
        gv = sj ** 2 / (2 * sj ** 2 - 1)
        if abs(gv - s2j) > mp.mpf(10) ** -40:
            ok_g = False
# exact: g maps the root set of the cubic to itself (remainder of numerator of cubic(g(s)) by the cubic is 0)
num_cg = sp.numer(sp.together(cubic.as_expr().subs(s, g)))
rem_c = sp.rem(sp.Poly(num_cg, s), cubic)
num_q = sp.numer(sp.together((s ** 2 + s - 1).subs(s, g)))
rem_q = sp.rem(sp.Poly(num_q, s), sp.Poly(s ** 2 + s - 1, s))
u1 = mp.mpf(1) / (2 * mp.cos(mp.pi / 7))
orbit = [u1]
for _ in range(3):
    v = orbit[-1]
    orbit.append(v ** 2 / (2 * v ** 2 - 1))
iphi = (mp.sqrt(5) - 1) / 2
gphi = iphi ** 2 / (2 * iphi ** 2 - 1)
gmphi = (-1 / iphi) ** 2 / (2 * (1 / iphi) ** 2 - 1)
# angle: s = 1/(2 cos th)  ->  g(s) = 1/(2 cos(pi - 2 th)) as an exact trigonometric identity
ang = sp.simplify(sp.trigsimp(g.subs(s, 1 / (2 * sp.cos(th))) - 1 / (2 * sp.cos(sp.pi - 2 * th))))
log('g maps s_j -> s_{2j} on every odd cycle N = 3..15 (50 digits): %s; exact remainders cubic: %s, golden: %s'
    % (ok_g, rem_c.as_expr(), rem_q.as_expr()))
log('g-orbit of u1: %s' % ['%.10f' % float(v) for v in orbit])
log('g(1/phi) = %.12f (-phi = %.12f); g(-phi) = %.12f; angle identity g(1/(2cos th)) - 1/(2cos(pi-2th)) simplifies to %s'
    % (float(gphi), -float(1 / iphi), float(gmphi), ang))
ok_cx1 = (ok_c7 and ok_roots and ok_c5 and ok_paths and ok_g and rem_c.is_zero and rem_q.is_zero and ang == 0
          and abs(orbit[1] + mp.mpf('0.8019377358')) < 1e-10 and abs(orbit[2] - mp.mpf('2.2469796037')) < 1e-10
          and abs(orbit[3] - u1) < 1e-40 and abs(gphi + 1 / iphi) < 1e-40 and abs(gmphi - iphi) < 1e-40
          and disc == 49)
OUT['CX-1'] = ok_cx1
log('CX-1 all parts: %s\n' % ok_cx1)

# ======================================================================= CX-2
log('=== CX-2: Galois conjugates of theta(C7)')
theta = 7 * sp.cos(sp.pi / 7) / (1 + sp.cos(sp.pi / 7))
mpth = sp.minimal_polynomial(theta, x)
ok_mp = sp.Poly(mpth, x) == sp.Poly(x ** 3 + 7 * x ** 2 - 49 * x + 49, x)
conj = sorted([complex(r).real for r in sp.Poly(mpth, x).nroots(n=30)], reverse=True)
claimed = [3.3176672074, 1.2741266791, -11.5917938865]
sj = {'u1': 1 / (2 * mp.cos(mp.pi / 7)), 'b': 1 / (2 * mp.cos(3 * mp.pi / 7)), 'c': -1 / (2 * mp.cos(2 * mp.pi / 7))}
unif = sorted([float(7 / (1 + 2 * v)) for v in sj.values()], reverse=True)
lam = {j: 2 * mp.cos(2 * mp.pi * j / 7) for j in (3, 2, 1)}
hoff = [float(-7 * lam[j] / (2 - lam[j])) for j in (3, 2, 1)]
ok_vals = all(abs(a - b) < 6e-11 for a, b in zip(conj, claimed)) and all(abs(a - b) < 1e-12 for a, b in zip(conj, unif)) \
    and all(abs(a - b) < 1e-12 for a, b in zip(conj, hoff))
# Sylvester matrix of f = s^3 - 2s^2 - s + 1 (deg 3) and h = (2x) s + (x - 7) (deg 1): (1+3) x (1+3)
f = [1, -2, -1, 1]
h = [2 * x, x - 7]
Syl = sp.zeros(4, 4)
Syl[0, 0:4] = sp.Matrix([f])            # deg h = 1 row of f
for r in range(3):                       # deg f = 3 rows of h
    Syl[1 + r, r:r + 2] = sp.Matrix([h])
res_hand = sp.expand(Syl.det())
res_sympy = sp.expand(sp.resultant(cubic.as_expr(), x * (1 + 2 * s) - 7, s))
ok_res = sp.expand(res_hand - (-7) * (x ** 3 + 7 * x ** 2 - 49 * x + 49)) == 0 and sp.expand(res_hand - res_sympy) == 0
# star-polygon reading: theta (Lovasz) = -n lam_min/(lam_max - lam_min) = the j = 3 value
lov = float(-7 * lam[3] / (2 - lam[3]))
log('minimal polynomial of theta = %s (claimed x^3+7x^2-49x+49: %s); conjugates %s' % (mpth, ok_mp, ['%.10f' % c for c in conj]))
log('7/(1+2s_j) over the u1-orbit = %s ; -7 lam_j/(2-lam_j), j=3,2,1 = %s ; all agree: %s'
    % (['%.10f' % v for v in unif], ['%.10f' % v for v in hoff], ok_vals))
log('Res_s by hand-built Sylvester matrix = %s ; equals -7(x^3+7x^2-49x+49) and sympy.resultant: %s' % (sp.factor(res_hand), ok_res))
log('Lovasz theta(C7) = %.12f equals the j=3 ({7/3}) value: %s' % (lov, abs(lov - float(sp.N(theta))) < 1e-12))
OUT['CX-2'] = bool(ok_mp and ok_vals and ok_res)
log('CX-2 all parts: %s\n' % OUT['CX-2'])

# ======================================================================= CX-3
log('=== CX-3: complete splitting in Q(sqrt5, cos 2pi/7)')


def nroots_mod(coefs, p):
    return [r for r in range(p) if sum(c * pow(r, len(coefs) - 1 - i, p) for i, c in enumerate(coefs)) % p == 0]


primes = [q for q in range(2, 5000) if all(q % d for d in range(2, int(q ** 0.5) + 1))]
mismatch = []
split = []
for q in primes:
    if q in (5, 7):
        continue
    sq = len(nroots_mod([1, 1, -1], q)) == 2
    cu = len(nroots_mod([1, -2, -1, 1], q)) == 3
    both = sq and cu
    crit = q % 35 in (1, 6, 29, 34)
    if both != crit:
        mismatch.append(q)
    if both:
        split.append(q)
r29 = {'1/phi orbit': nroots_mod([1, 1, -1], 29), 'u1 orbit': nroots_mod([1, -2, -1, 1], 29),
       'theta orbit': nroots_mod([1, 7, -49, 49], 29)}
img = sorted((7 * pow(1 + 2 * r, -1, 29)) % 29 for r in r29['u1 orbit'])
log('primes < 5000 (p != 5, 7): brute-force complete splitting <=> p = +-1, +-6 mod 35; mismatches: %s' % mismatch)
log('first completely split primes: %s' % split[:8])
log('mod 29: %s ; image of the u1-orbit under s -> 7/(1+2s): %s' % (r29, img))
# degree of the field: [Q(sqrt5):Q] = 2 and [Q(cos 2pi/7):Q] = 3 are coprime, so the compositum has degree 6
ok3 = (not mismatch and split[:6] == [29, 41, 71, 139, 181, 211] and r29['1/phi orbit'] == [5, 23]
       and r29['u1 orbit'] == [4, 8, 19] and r29['theta orbit'] == [4, 21, 26] and img == [4, 21, 26])
OUT['CX-3'] = ok3
log('CX-3 all parts: %s\n' % ok3)

# ======================================================================= CX-11
log('=== CX-11: det(I+sA(P_k)) = I(P_{k-1}; -s^2); thresholds = closest Lee-Yang zeros, decreasing to 1/4')
lam_s = sp.symbols('lam')


def indep_poly_path_bruteforce(L):
    """I(P_L; lam) by enumerating all subsets of the L vertices."""
    poly = 0
    for mask in range(1 << L):
        if mask & (mask >> 1):
            continue
        poly += lam_s ** bin(mask).count('1')
    return sp.Poly(poly, lam_s)


def indep_poly_path_rec(L):
    a, b = sp.Poly(1, lam_s), sp.Poly(1 + lam_s, lam_s)   # I(P_0), I(P_1)
    if L == 0:
        return a
    for _ in range(L - 1):
        a, b = b, b + sp.Poly(lam_s, lam_s) * a
    return b


ok11 = True
prev_abs = None
mono = True
for k in range(1, 31):
    if k <= 16:
        dk = det_poly_pencil([(i, i + 1) for i in range(k - 1)], k)
        Ik = indep_poly_path_bruteforce(k - 1)
        assert Ik == indep_poly_path_rec(k - 1)
    else:
        dk = None
        Ik = indep_poly_path_rec(k - 1)
    sub = sp.Poly(Ik.as_expr().subs(lam_s, -s ** 2), s)
    if dk is not None and dk != sub:
        ok11 = False
    if k >= 2:
        rts = [complex(r) for r in Ik.nroots(n=40)]
        closest = min(rts, key=abs)
        formula = -1 / (4 * math.cos(math.pi / (k + 1)) ** 2)
        if abs(closest.imag) > 1e-20 or abs(closest.real - formula) > 1e-12:
            ok11 = False
        if prev_abs is not None and not abs(closest) < prev_abs:
            mono = False
        prev_abs = abs(closest)
log('identity exact for k = 1..16 (brute-force independent sets vs integer determinants): %s' % ok11)
log('closest zero of I(P_(k-1); lam) is real and equals -1/(4cos^2(pi/(k+1))) for k = 2..30, strictly decreasing in |.|: %s;'
    ' |lam_30| = %.6f, limit 1/4' % (mono, prev_abs))
D = 2
log('Shearer radius for max degree %d: (D-1)^(D-1)/D^D = %s' % (D, sp.Rational((D - 1) ** (D - 1), D ** D)))
OUT['CX-11'] = bool(ok11 and mono)
log('CX-11 computational parts: %s' % OUT['CX-11'])

(HERE / 'complex_v_galois.out.txt').write_text('\n'.join(LOG) + '\n')
(HERE / 'complex_v_galois.json').write_text(json.dumps(OUT, indent=1))
print('wrote complex_v_galois.out.txt / .json')
