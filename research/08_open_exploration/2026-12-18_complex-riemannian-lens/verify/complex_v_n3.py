#!/usr/bin/env python3
"""Adversarial verification of COMPLEX-seat claims CX-8, CX-9, CX-10 and the n = 3 parts of CX-15, CX-16.
No code shared with ../checks/ or with the seat's verify/verify_complex_*.py. Data read: S87 (the record support, as
listed in ../../2026-12-18_m3-low-branch-search/checks/c1_exact_check.py), S57u and the 24 vanishing states from
../checks/complex_n3_golden57.json.

Methods (different from the seat's CRT reconstruction and its verifier's SymPy DomainMatrix over QQ<sqrt5>):
  CX-8   The CLAIMED closed forms are tested as polynomial identities: det_S87 = c*F_det with
         F_det = (s-1)^33 (s+1)^33 (s^2-s-1)^6 (s^2+s-1)^6 q1^12 q2^6 q3^6 (degree 186), N_S87 = c'*F_det*den/num, by
         evaluation at more points than the degree bound modulo 14 fresh primes below 2^30; a Bregman permanent bound
         on the coefficients makes the identity exact over Z. m(3/5) by exact integer Bareiss. Inertia by exact Jacobi
         minors at rational points.
  CX-9   Exact arithmetic in Z[phi] (fraction-free Bareiss with exact division by the norm), nothing presupposed about
         which states vanish: the limit point p*(1/phi) is the unique solution of W p = m 1, sum p = 1, V^T W' p = 0.
  CX-10  Exact rationals at 34/55 (integer Bareiss + Fraction back substitution), exact inertia of the bordered matrix,
         C1 from the definition (W4_C1N3 section 1 as transcribed in the brief), float tangent spectra in two conventions.
Run: PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch python -B -W error complex_v_n3.py
"""
import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

from complex_vlib import (INV_PHI, QF, ZPhi, batch_det_modp, bregman_log2, build_batch, det_bareiss, expo, expo_matrix,
                          minors_bareiss, neg_count_from_minors, primes_below, qf_back_substitute, states, zphi_pow,
                          zphi_solve_upper)

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
mp.mp.dps = 40
LOG = []
OUT = {}
ST3 = states(3)
T0 = time.time()


def log(msg):
    print('[%6.1fs] %s' % (time.time() - T0, msg), flush=True)
    LOG.append(msg)


S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
G57 = json.loads((HERE.parent / 'checks' / 'complex_n3_golden57.json').read_text())
S57 = G57['S57u']
BLOCKS = [tuple(t) for t in G57['p87_weights_vanishing_at_inv_phi']]
S63 = [x for x in S87 if ST3[x] not in BLOCKS]
assert len(S87) == 87 and len(S57) == 57 and len(S63) == 63 and set(S57) <= set(S87)

q1 = s ** 4 + 2 * s ** 2 - 1
q2 = s ** 4 - s ** 3 + s ** 2 + s - 1
q3 = s ** 4 + s ** 3 + s ** 2 - s - 1
gold = s ** 2 + s - 1
num87 = sp.Poly((s - 1) * (s + 1) ** 3 * (s ** 2 - s - 1) * q3, s)
den87 = sp.Poly(s ** 10 - 40 * s ** 9 + 29 * s ** 8 + 181 * s ** 7 - 82 * s ** 6 - 360 * s ** 5 - 46 * s ** 4 + 413 * s ** 3
                + 177 * s ** 2 - 162 * s - 87, s)
num57 = sp.Poly((s + 1) ** 3 * q3, s)
den57 = sp.Poly(25 * s ** 7 + 64 * s ** 6 + 115 * s ** 5 + 206 * s ** 4 + 128 * s ** 3 - 105 * s ** 2 - 168 * s - 57, s)
num63 = sp.Poly((s + 1) ** 3 * (s ** 2 - s - 1) * q3, s)
den63 = sp.Poly(25 * s ** 9 + 33 * s ** 8 + 14 * s ** 7 + 27 * s ** 6 - 175 * s ** 5 - 415 * s ** 4 - 197 * s ** 3 + 192 * s ** 2
                + 225 * s + 63, s)
Fdet87 = sp.Poly((s - 1) ** 33 * (s + 1) ** 33 * (s ** 2 - s - 1) ** 6 * gold ** 6 * q1 ** 12 * q2 ** 6 * q3 ** 6, s)
PRIMES = primes_below(2 ** 30, 14)


def l1(P):
    return sum(abs(int(c)) for c in sp.Poly(P, s).all_coeffs())


def poly_mod_vals(P, ts, p):
    co = [int(c) % p for c in sp.Poly(P, s).all_coeffs()]
    out = []
    for t in ts:
        r = 0
        for c in co:
            r = (r * t + c) % p
        out.append(r)
    return np.array(out, dtype=np.int64)


def degree_bound(E):
    return sum(max(a for a in row if a is not None) for row in E)


def bregman_bounds(E):
    rows = [sum(1 for a in row if a is not None) for row in E]
    b_det = bregman_log2(rows)
    b_N = bregman_log2([r + 1 for r in rows] + [len(E)])
    return b_det, b_N


def modular_identity(E, lhs_fn, ts, label):
    """lhs_fn(det_vals, N_vals, ts, p) -> residue array that must vanish; returns list of (prime, ok)."""
    res = []
    for p in PRIMES:
        dv = batch_det_modp(build_batch(E, ts, p), p)
        Nv = (-batch_det_modp(build_batch(E, ts, p, border=True), p)) % p
        r = lhs_fn(dv, Nv, ts, p)
        res.append((p, bool(np.all(r % p == 0))))
    return res


# ======================================================================= CX-8
log('=== CX-8: closed forms of det_S87, N_S87 and m_S87')
E87 = expo_matrix(S87, 3)
D87 = degree_bound(E87)
bd, bN = bregman_bounds(E87)
ts = list(range(1, D87 + 12))
lcf = abs(int(Fdet87.LC()))
# constants c, c' from s = 0 (W = I): det = 1, N = 87
c_det = Fraction(1, int(Fdet87.eval(0)))
FN87 = sp.Poly(sp.quo(Fdet87 * den87, num87), s)
assert sp.rem(Fdet87 * den87, num87).is_zero
c_N = Fraction(87, int(FN87.eval(0)))
log('degree bound %d; constants det = %s*F_det, N = %s*F_N (from s = 0); deg F_det = %d, deg F_N = %d'
    % (D87, c_det, c_N, Fdet87.degree(), FN87.degree()))
assert c_det.denominator == 1 and c_N.denominator == 1
cd, cn = int(c_det), int(c_N)


def id_det(dv, Nv, ts_, p):
    return (dv - cd * poly_mod_vals(Fdet87, ts_, p)) % p


def id_N(dv, Nv, ts_, p):
    return (Nv - cn * poly_mod_vals(FN87, ts_, p)) % p


r_det = modular_identity(E87, id_det, ts, 'det')
r_N = modular_identity(E87, id_N, ts, 'N')
logprod = sum(math.log2(p) for p in PRIMES)
need_det = 1 + max(bd, math.log2(l1(Fdet87))) + 1
need_N = 1 + max(bN, math.log2(l1(FN87))) + 1
ok8a = all(ok for _, ok in r_det) and all(ok for _, ok in r_N) and logprod > need_det and logprod > need_N
log('det_S87 = %d*F_det mod every prime: %s; N_S87 = %d*F_N mod every prime: %s; log2(prod p) = %.1f > needed %.1f (det), %.1f (N): %s'
    % (cd, all(ok for _, ok in r_det), cn, all(ok for _, ok in r_N), logprod, need_det, need_N,
       logprod > max(need_det, need_N)))
g = sp.gcd(num87, den87)
mult_gold_det = 6
log('gcd(num, den) = %s -> m_S87 = num/den in lowest terms; gcd(det, N) has degree %d; multiplicity of s^2+s-1: det %d, '
    'N %d (num(1/phi) != 0: %s, den(1/phi) != 0: %s)'
    % (g.as_expr(), Fdet87.degree() - num87.degree(), mult_gold_det, 6,
       sp.simplify(num87.as_expr().subs(s, (sp.sqrt(5) - 1) / 2)) != 0,
       sp.simplify(den87.as_expr().subs(s, (sp.sqrt(5) - 1) / 2)) != 0))
# exact value at 3/5
a_, b_ = 3, 5
M35 = [[(a_ ** e) * (b_ ** (3 - e)) if e is not None else 0 for e in row] for row in E87]
d35 = det_bareiss(M35)
B35 = [list(M35[i]) + [1] for i in range(87)] + [[1] * 87 + [0]]
n35 = -det_bareiss(B35)
# det(cW) = c^87 det W ; -det([[cW,1],[1,0]]) = c^86 N  ->  m = det W / N = d35 / (c * n35)
m35 = Fraction(d35, 125 * n35)
log('m_S87(3/5) by exact integer Bareiss = %s (recorded m* = 2218112/77998197: %s); num/den at 3/5 = %s'
    % (m35, m35 == Fraction(2218112, 77998197), Fraction(int(num87.eval(sp.Rational(3, 5)) * 5 ** 10),
                                                         int(den87.eval(sp.Rational(3, 5)) * 5 ** 10))))
# inertia of W_S87 by exact Jacobi minors at rational points between the zeros of F_det in (0,1)
inert = {}
for txt in ('3/5', '617/1000', '619/1000', '63/100', '643/1000', '644/1000', '65/100', '66/100', '662/1000', '75/100',
            '848/1000', '849/1000', '9/10', '99/100'):
    q = Fraction(txt)
    M = [[(q.numerator ** e) * (q.denominator ** (3 - e)) if e is not None else 0 for e in row] for row in E87]
    mins = minors_bareiss(M)
    inert[txt] = neg_count_from_minors(mins) if mins else None
log('negative eigenvalues of W_S87(s) (exact): %s' % inert)
zeros01 = sorted(set(float(sp.re(r)) for f in ((s - 1), (s + 1), s ** 2 - s - 1, gold, q1, q2, q3)
                     for r in sp.Poly(f, s).nroots(n=20) if abs(sp.im(r)) < 1e-15 and 0 < sp.re(r) < 1))
log('zeros of F_det in (0,1): %s' % ['%.6f' % z for z in zeros01])
OUT['CX-8'] = {'det_identity': all(ok for _, ok in r_det), 'N_identity': all(ok for _, ok in r_N), 'rigorous_bound': ok8a,
               'm35': str(m35), 'inertia': inert}

# ======================================================================= reduced forms of S57u and S63 (for CX-9/10/15/16)
log('\n=== reduced branch functions of S57u and S63: det*den == N*num as polynomial identities')
for nm, S, nu, de in (('S57u', S57, num57, den57), ('S63', S63, num63, den63)):
    E = expo_matrix(S, 3)
    Db = degree_bound(E)
    ts_ = list(range(1, Db + max(nu.degree(), de.degree()) + 12))
    bdet, bNN = bregman_bounds(E)

    def id_red(dv, Nv, tt, p, nu=nu, de=de):
        return (dv * poly_mod_vals(de, tt, p) - Nv * poly_mod_vals(nu, tt, p)) % p
    rr = modular_identity(E, id_red, ts_, nm)
    need = 2 + max(bdet + math.log2(l1(de)), bNN + math.log2(l1(nu)))
    cop = sp.gcd(nu, de).degree() == 0
    log('%s: det*den == N*num mod all 14 primes: %s; log2(prod p) %.1f > needed %.1f: %s; gcd(num, den) = 1: %s'
        % (nm, all(ok for _, ok in rr), logprod, need, logprod > need, cop))
    OUT['reduced_' + nm] = all(ok for _, ok in rr) and logprod > need and cop

# multiplicity of small factors in det_S57u mod p (interpolation mod p), for CX-16
E57 = expo_matrix(S57, 3)
D57 = degree_bound(E57)
pts = list(range(1, D57 + 2))


def interp_modp(xs, ys, p):
    """Newton interpolation mod p; returns coefficients high -> low."""
    n = len(xs)
    c = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) * pow(xs[i] - xs[i - j], -1, p) % p
    poly = [0]
    for i in range(n - 1, -1, -1):
        # poly = poly * (x - xs[i]) + c[i]
        newp = [0] * (len(poly) + 1)
        for k, a in enumerate(poly):
            newp[k] = (newp[k] + a) % p
            newp[k + 1] = (newp[k + 1] - a * xs[i]) % p
        newp[-1] = (newp[-1] + c[i]) % p
        poly = newp
    while len(poly) > 1 and poly[0] == 0:
        poly = poly[1:]
    return poly


def mult_modp(Pc, f, p):
    fp = sp.Poly(f, s, modulus=p)
    P = sp.Poly(Pc, s, modulus=p)
    k = 0
    while True:
        qq, rr = sp.div(P, fp)
        if not rr.is_zero:
            return k
        P = qq
        k += 1


mults57 = {}
for p in PRIMES[:2]:
    dv = batch_det_modp(build_batch(E57, pts, p), p)
    Nv = (-batch_det_modp(build_batch(E57, pts, p, border=True), p)) % p
    pd = interp_modp(pts, [int(v) for v in dv], p)
    pn = interp_modp(pts, [int(v) for v in Nv], p)
    mults57[p] = {nm: (mult_modp(pd, f, p), mult_modp(pn, f, p)) for nm, f in
                  (('s-1', s - 1), ('s+1', s + 1), ('s^2-s-1', s ** 2 - s - 1), ('s^2+s-1', gold), ('q1', q1), ('q2', q2),
                   ('q3', q3))}
    mults57[p]['deg'] = (len(pd) - 1, len(pn) - 1)
log('S57u: (multiplicity in det, in N) mod two primes (upper bounds for the multiplicities over Q): %s' % mults57)

# ======================================================================= CX-9 (exact in Z[phi])
log('\n=== CX-9: exact analysis at s = 1/phi in Z[phi] / Q(sqrt5)')
PH = ZPhi(0, 1)


def W_phi(E):
    return [[zphi_pow(INV_PHI, a) if a is not None else ZPhi(0, 0) for a in row] for row in E]


def Wd_phi(E):
    return [[(zphi_pow(INV_PHI, a - 1) * a if (a is not None and a >= 1) else ZPhi(0, 0)) for a in row] for row in E]


Wp87 = W_phi(E87)
Wd87 = Wd_phi(E87)
# rank of W_S87(1/phi)
pc, Aech, rank = zphi_solve_upper([row + [ZPhi(0, 0)] for row in Wp87])
log('rank of W_S87(1/phi) over Q(sqrt5) = %d (nullity %d)' % (rank, 87 - rank))
# golden 4-path fibers inside S87
pos = {x: i for i, x in enumerate(S87)}
Sset = set(S87)
fibers = []
for d in range(3):
    for other in itertools.product(range(7), repeat=2):
        line = []
        for c in range(7):
            t = list(other)
            t.insert(d, c)
            line.append(sum(v * 7 ** (2 - i) for i, v in enumerate(t)))
        inS = [x in Sset for x in line]
        for c in range(7):
            run = [line[(c + j) % 7] for j in range(4)]
            if all(inS[(c + j) % 7] for j in range(4)) and not inS[(c - 1) % 7] and not inS[(c + 4) % 7]:
                fibers.append(run)
golden = []
for run in fibers:
    v = [ZPhi(0, 0)] * 87
    for j, x in enumerate(run):
        v[pos[x]] = [ZPhi(1, 0), ZPhi(0, -1), ZPhi(0, 1), ZPhi(-1, 0)][j]
    Wv = [sum((Wp87[i][j] * v[j] for j in range(87) if not v[j].is_zero()), ZPhi(0, 0)) for i in range(87)]
    if all(w.is_zero() for w in Wv):
        golden.append((run, v))
log('maximal 4-runs along coordinate lines inside S87: %d; those whose golden vector (1,-phi,phi,-1) is an exact null vector: %d'
    % (len(fibers), len(golden)))
log('  golden fibers (as state tuples): %s' % [[ST3[x] for x in run] for run, _ in golden])
V = [v for _, v in golden]
# augmented system: unknowns p_0..p_86, m ; rows: W p - m 1 = 0 (87), sum p = 1, V^T W' p = 0 (6)
rows = []
for i in range(87):
    rows.append(list(Wp87[i]) + [ZPhi(-1, 0), ZPhi(0, 0)])
rows.append([ZPhi(1, 0)] * 87 + [ZPhi(0, 0), ZPhi(1, 0)])
for v in V:
    coef = [sum((v[i] * Wd87[i][j] for i in range(87) if not v[i].is_zero()), ZPhi(0, 0)) for j in range(87)]
    rows.append(coef + [ZPhi(0, 0), ZPhi(0, 0)])
pc, Aech, rk = zphi_solve_upper(rows)
sol, consistent = qf_back_substitute(pc, Aech, rk, 89)
log('augmented system: rank %d of 88 unknowns, consistent: %s' % (rk, consistent))
pstar = sol[:87]
m_phi = sol[87]
zeros = sorted(ST3[S87[i]] for i in range(87) if pstar[i].sign() == 0)
negs = [ST3[S87[i]] for i in range(87) if pstar[i].sign() < 0]
claim_m = QF(Fraction(165, 5429), Fraction(-4, 5429))
log('p*(1/phi): %d zero weights, %d negative; zero set == the 24 pinwheel-block states: %s' % (len(zeros), len(negs),
                                                                                              set(zeros) == set(BLOCKS)))
log('m87(1/phi) = %s = %.15f ; claimed (165 - 4 sqrt5)/5429: %s' % (m_phi, float(m_phi), m_phi == claim_m))
# left slope p*^T W' p*
left = QF(0)
for i in range(87):
    if pstar[i].sign() == 0:
        continue
    acc = QF(0)
    for j in range(87):
        if pstar[j].sign() != 0 and not Wd87[i][j].is_zero():
            acc = acc + Wd87[i][j].to_qf() * pstar[j]
    left = left + pstar[i] * acc
claim_left = QF(Fraction(2867343, 29474041), Fraction(-1077726, 29474041))
# second route: derivative of the verified reduced function num/den at 1/phi
mexpr = num87.as_expr() / den87.as_expr()
gq = (sp.sqrt(5) - 1) / 2
m_rf = sp.nsimplify(sp.radsimp(sp.simplify(mexpr.subs(s, gq))))
d_rf = sp.nsimplify(sp.radsimp(sp.simplify(sp.diff(mexpr, s).subs(s, gq))))
log('left slope p*^T W\'(1/phi) p* = %s = %.12f ; claimed: %s ; from d/ds(num/den): %s (value %s)'
    % (left, float(left), left == claim_left, d_rf, m_rf))
# V^T W' p* = 0 and Q = V^T W' V
VWp = []
for v in V:
    acc = QF(0)
    for i in range(87):
        if v[i].is_zero():
            continue
        for j in range(87):
            if pstar[j].sign() != 0 and not Wd87[i][j].is_zero():
                acc = acc + v[i].to_qf() * Wd87[i][j].to_qf() * pstar[j]
    VWp.append(acc)
Q = [[None] * 6 for _ in range(6)]
for a in range(6):
    for b in range(6):
        acc = ZPhi(0, 0)
        for i in range(87):
            if V[a][i].is_zero():
                continue
            for j in range(87):
                if not V[b][j].is_zero() and not Wd87[i][j].is_zero():
                    acc = acc + V[a][i] * Wd87[i][j] * V[b][j]
        Q[a][b] = acc.to_qf()
Qs = sp.Matrix(6, 6, lambda i, j: sp.Rational(Q[i][j].a) + sp.Rational(Q[i][j].b) * sp.sqrt(5))
lam = sp.symbols('lam')
cp = sp.factor(sp.expand((Qs - lam * sp.eye(6)).det()), extension=sp.sqrt(5))
evq = sorted(float(e) for e in np.linalg.eigvalsh(np.array(Qs.evalf(30).tolist(), dtype=float)))
log('V^T W\'(1/phi) p* = 0 for all six: %s ; char poly of Q = V^T W\' V: %s ; eigenvalues %s'
    % (all(x.sign() == 0 for x in VWp), cp, ['%.9f' % e for e in evq]))
# the polytope T = {t : p* + V t >= 0}
cons = []      # (state index, list of (fiber a, coefficient)) with p*_i
for i in range(87):
    co = [(a, V[a][i].to_qf()) for a in range(6) if not V[a][i].is_zero()]
    if co:
        cons.append((i, co))
multi = [c for c in cons if len(c[1]) > 1]
log('constraints of T: %d states touched by the six golden vectors; states shared by two or more fibers: %d; '
    'touched states with p* = 0: %d' % (len(cons), len(multi), sum(1 for i, _ in cons if pstar[i].sign() == 0)))
# vertex enumeration: every choice of 6 tight constraints with a nonsingular system (float search, exact confirmation)
Af = np.zeros((len(cons), 6))
bf = np.zeros(len(cons))
for r, (i, co) in enumerate(cons):
    for a, c in co:
        Af[r, a] = float(c)
    bf[r] = -float(pstar[i])                 # A t >= -p*
cand = {}
for comb in itertools.combinations(range(len(cons)), 6):
    A6 = Af[list(comb)]
    if abs(np.linalg.det(A6)) < 1e-9:
        continue
    t = np.linalg.solve(A6, bf[list(comb)])
    if np.all(Af @ t - bf >= -1e-9):
        key = tuple(np.round(t, 9))
        cand.setdefault(key, comb)


def qf_solve6(rows_, rhs_):
    n = 6
    M = [list(rows_[i]) + [rhs_[i]] for i in range(n)]
    for c in range(n):
        pr = next(i for i in range(c, n) if M[i][c].sign() != 0)
        M[c], M[pr] = M[pr], M[c]
        iv = M[c][c].inv()
        for i in range(n):
            if i != c and M[i][c].sign() != 0:
                f = M[i][c] * iv
                M[i] = [M[i][j] - f * M[c][j] for j in range(n + 1)]
    return [M[i][n] / M[i][i] for i in range(n)]


verts = []
for key, comb in cand.items():
    rows_ = []
    rhs_ = []
    for r in comb:
        i, co = cons[r]
        row = [QF(0)] * 6
        for a, c in co:
            row[a] = c
        rows_.append(row)
        rhs_.append(QF(0) - pstar[i])
    t = qf_solve6(rows_, rhs_)
    feas = all((pstar[i] + sum((c * t[a] for a, c in co), QF(0))).sign() >= 0 for i, co in cons)
    if feas:
        verts.append(t)
uniq = []
for t in verts:
    if not any(all(x == y for x, y in zip(t, u)) for u in uniq):
        uniq.append(t)
best = None
for t in uniq:
    val = QF(0)
    for a in range(6):
        for b in range(6):
            val = val + t[a] * Q[a][b] * t[b]
    if best is None or (val - best[0]).sign() < 0:
        best = (val, t)
log('T has %d vertices (exactly feasible, distinct); t = 0 is interior (p* > 0 on all touched states): %s'
    % (len(uniq), all(pstar[i].sign() > 0 for i, _ in cons)))
right = left + best[0]
claim_right = QF(Fraction(2418168, 29474041), Fraction(-894096, 29474041))
zeroed = sorted(ST3[S87[i]] for i, co in cons if (pstar[i] + sum((c * best[1][a] for a, c in co), QF(0))).sign() == 0
                and pstar[i].sign() != 0)
log('min of t^T Q t over the %d vertices = %s = %.12f ; right slope = %s = %.12f ; claimed right: %s'
    % (len(uniq), best[0], float(best[0]), right, float(right), right == claim_right))
log('the minimising vertex zeroes: %s' % zeroed)
# S57u at 1/phi: exact KKT, PD, slope
E57m = expo_matrix(S57, 3)
Wp57 = W_phi(E57m)
pc57, A57, rk57 = zphi_solve_upper([row + [ZPhi(1, 0)] for row in Wp57])
x57, cons57 = qf_back_substitute(pc57, A57, rk57, 58)
tot = sum(x57, QF(0))
m57 = QF(1) / tot
p57 = [v * m57 for v in x57]
# outside slacks
outs = [y for y in range(343) if y not in set(S57)]
minsl = None
nneg = 0
for y in outs:
    acc = QF(0)
    for j, x in enumerate(S57):
        a = expo(ST3[y], ST3[x])
        if a is not None:
            acc = acc + zphi_pow(INV_PHI, a).to_qf() * p57[j]
    sl = acc - m57
    nneg += sl.sign() < 0
d57 = Wd_phi(E57m)
xWx = QF(0)
for i in range(57):
    acc = QF(0)
    for j in range(57):
        if not d57[i][j].is_zero():
            acc = acc + d57[i][j].to_qf() * x57[j]
    xWx = xWx + x57[i] * acc
slope57 = m57 * m57 * xWx
# leading principal minors of W_S57u(1/phi) in Z[phi] (Bareiss without pivoting) -> positive definiteness
Am = [list(r) for r in Wp57]
prev = ZPhi(1, 0)
pd_ok = True
for k in range(57):
    akk = Am[k][k]
    if akk.to_qf().sign() <= 0:
        pd_ok = False
        break
    for i in range(k + 1, 57):
        for j in range(k + 1, 57):
            Am[i][j] = (Am[i][j] * akk - Am[i][k] * Am[k][j]).exact_div(prev)
    prev = akk
log('S57u at 1/phi: m = %s (equals m87(1/phi): %s); weights > 0: %s; outside slacks < 0: %d; W_SS positive definite '
    '(all leading minors > 0): %s; slope m^2 x^T W\' x = %s = %.12f equals the Danskin right slope: %s'
    % (m57, m57 == m_phi, all(v.sign() > 0 for v in p57), nneg, pd_ok, slope57, float(slope57), slope57 == right))
# transversality from the (verified) reduced functions
nd = sp.Poly(sp.numer(sp.together(num87.as_expr() / den87.as_expr() - num57.as_expr() / den57.as_expr())), s)
k = 0
P = nd
while sp.rem(P, sp.Poly(gold, s)).is_zero:
    P = sp.quo(P, sp.Poly(gold, s))
    k += 1
log('multiplicity of s^2+s-1 in numer(m87 - m57u) = %d ; numer factors: %s' % (k, sp.factor(nd.as_expr())))
# S63 branch at 1/phi: tangential continuation?
m63e = num63.as_expr() / den63.as_expr()
v63 = sp.nsimplify(sp.radsimp(sp.simplify(m63e.subs(s, gq))))
d63 = sp.nsimplify(sp.radsimp(sp.simplify(sp.diff(m63e, s).subs(s, gq))))
log('S63 branch at 1/phi: value %s, slope %s (equal to m87 value and LEFT slope: %s, %s)'
    % (v63, d63, sp.simplify(v63 - m_rf) == 0, sp.simplify(d63 - d_rf) == 0))
OUT['CX-9'] = {'rank': rank, 'n_golden': len(golden), 'zero_set_is_blocks': set(zeros) == set(BLOCKS),
               'm': m_phi == claim_m, 'left': left == claim_left, 'right': right == claim_right,
               'Q_eigs': evq, 'min_T': float(best[0]), 'S57_slope_equals_right': slope57 == right,
               'S57_pd': pd_ok, 'S57_slacks_neg': nneg, 'transversal_mult': k}

# ======================================================================= CX-10 (exact at 34/55)
log('\n=== CX-10: s = 34/55 exact')
sv = Fraction(34, 55)


def exact_kkt(S):
    E = expo_matrix(S, 3)
    k = len(S)
    M = [[(34 ** e) * (55 ** (3 - e)) if e is not None else 0 for e in row] for row in E]   # 55^3 W
    # fraction-free forward elimination on [M | 1], then Fraction back substitution
    A = [list(M[i]) + [1] for i in range(k)]
    prev = 1
    for c in range(k):
        pr = next(i for i in range(c, k) if A[i][c] != 0)
        A[c], A[pr] = A[pr], A[c]
        akk = A[c][c]
        for i in range(c + 1, k):
            aik = A[i][c]
            for j in range(c + 1, k + 1):
                A[i][j] = (A[i][j] * akk - aik * A[c][j]) // prev
            A[i][c] = 0
        prev = akk
    x = [Fraction(0)] * k
    for i in range(k - 1, -1, -1):
        acc = Fraction(A[i][k])
        for j in range(i + 1, k):
            acc -= A[i][j] * x[j]
        x[i] = acc / A[i][i]
    # x solves (55^3 W) x = 1  ->  W (55^3 x) = 1
    x = [v * 55 ** 3 for v in x]
    tot = sum(x)
    m = 1 / tot
    p = {S[i]: x[i] * m for i in range(k)}
    Wf = lambda a: sv ** a
    slack_min = None
    for y in range(343):
        if y in p:
            continue
        acc = Fraction(0)
        for xx, w in p.items():
            a = expo(ST3[y], ST3[xx])
            if a is not None:
                acc += Wf(a) * w
        sl = acc - m
        slack_min = sl if slack_min is None or sl < slack_min else slack_min
    mins = minors_bareiss(M)
    Bm = [list(M[i]) + [55 ** 3] for i in range(k)] + [[55 ** 3] * k + [0]]
    minsB = minors_bareiss(Bm)
    return {'m': m, 'p': p, 'minw': min(p.values()), 'slack_min': slack_min,
            'neg_W': neg_count_from_minors(mins) if mins else None,
            'neg_bordered': neg_count_from_minors(minsB) if minsB else None, 'E': E}


def c1_exact(p, m):
    S = sorted(p)
    h = {}
    for x in S:
        acc = Fraction(0)
        for y in S:
            a = expo(ST3[x], ST3[y])
            if a:
                acc += p[y] * sv ** a * a
        h[x] = acc / m
    Ea = sum(p[x] * h[x] for x in S)
    Vh = sum(p[x] * (h[x] - Ea) ** 2 for x in S)
    Vr = Fraction(0)
    for x in S:
        for y in S:
            a = expo(ST3[x], ST3[y])
            if a is None:
                continue
            q = p[x] * p[y] * sv ** a / m
            r = a - h[x] - h[y] + Ea
            Vr += q * r * r
    return 2 * Vh + Ea - Vr


def tangent_eigs(S, p, m):
    k = len(S)
    W = np.array([[float(sv) ** e if e is not None else 0.0 for e in row] for row in expo_matrix(S, 3)])
    one = np.ones(k) / math.sqrt(k)
    Qb, _ = np.linalg.qr(np.column_stack([one, np.eye(k)[:, :k - 1]]))
    plain = np.linalg.eigvalsh(Qb[:, 1:].T @ W @ Qb[:, 1:])
    sq = np.sqrt(np.array([float(p[x]) for x in S]))
    Mk = sq[:, None] * W * sq[None, :] / float(m)
    Qk, _ = np.linalg.qr(np.column_stack([sq / np.linalg.norm(sq), np.eye(k)[:, :k - 1]]))
    kt = np.linalg.eigvalsh(Qk[:, 1:].T @ Mk @ Qk[:, 1:])
    return plain.min(), kt.min()


R57 = exact_kkt(S57)
R63 = exact_kkt(S63)
c157 = c1_exact(R57['p'], R57['m'])
t57 = tangent_eigs(S57, R57['p'], R57['m'])
t63 = tangent_eigs(S63, R63['p'], R63['m'])
log('S57u at 34/55: m = %s = %.15f; min weight > 0: %s; min outside slack = %.3e (>= 0: %s); negative eigenvalues of W_SS: %s '
    '(PD); bordered negatives %s; C1 = %.12f (> 0: %s); tangent lambda_min plain %.4e, K_T %.4e'
    % (R57['m'], float(R57['m']), R57['minw'] > 0, float(R57['slack_min']), R57['slack_min'] >= 0, R57['neg_W'],
       R57['neg_bordered'], float(c157), c157 > 0, t57[0], t57[1]))
log('S63 at 34/55: m = %.15f; min weight > 0: %s; min outside slack = %.3e (>= 0: %s); bordered negatives %s '
    '(tangent negatives %s); tangent lambda_min plain %.4e, K_T %.4e'
    % (float(R63['m']), R63['minw'] > 0, float(R63['slack_min']), R63['slack_min'] >= 0, R63['neg_bordered'],
       (R63['neg_bordered'] - 1) if R63['neg_bordered'] is not None else None, t63[0], t63[1]))
log('m(S57u) - m(S63) = %.6e ; m(S57u) == 5507513210011/191586074692955: %s'
    % (float(R57['m'] - R63['m']), R57['m'] == Fraction(5507513210011, 191586074692955)))
# local search around the two points (replicator on J - W from perturbations)
Wn = np.array([[float(sv) ** expo(x, y) if expo(x, y) is not None else 0.0 for y in ST3] for x in ST3])
Bn = 1.0 - Wn
rng = np.random.default_rng(55)
starts = []
for base in (R57['p'], R63['p']):
    for _ in range(100):
        p0 = np.zeros(343)
        for x_, w in base.items():
            p0[x_] = float(w)
        extra = rng.choice(343, size=int(rng.integers(1, 12)), replace=False)
        p0[extra] += rng.random(len(extra)) * 0.01
        p0 = p0 * np.exp(0.15 * rng.standard_normal(343))
        starts.append(p0 / p0.sum())
P = np.array(starts)
for _ in range(6000):
    G = P @ Bn
    f = np.einsum('ij,ij->i', P, G)
    P = P * G / f[:, None]
vals = np.einsum('ij,jk,ik->i', P, Wn, P)
log('local search from 200 perturbations of S57u / S63 at 34/55 (replicator, 6000 steps): best m = %.15f vs S57u %.15f '
    '(found - S57u = %.3e)' % (vals.min(), float(R57['m']), vals.min() - float(R57['m'])))
OUT['CX-10'] = {'m57': str(R57['m']), 'C1_57': float(c157), 'S57_PD': R57['neg_W'] == 0, 'S57_kkt': R57['minw'] > 0 and
                R57['slack_min'] >= 0, 'S63_kkt': R63['minw'] > 0 and R63['slack_min'] >= 0,
                'S63_tangent_negatives': (R63['neg_bordered'] - 1) if R63['neg_bordered'] is not None else None,
                't63': list(map(float, t63)), 'diff': float(R57['m'] - R63['m']), 'local_search_gap': float(vals.min() -
                                                                                                         float(R57['m']))}

# ======================================================================= CX-16 (n = 3): S57u up to and past the q2 root
log('\n=== CX-16 (n = 3): the S57u branch between 1/phi and the q2 root, and just past it')
q2r = [r for r in sp.Poly(q2, s).nroots(n=30) if abs(sp.im(r)) < 1e-20 and 0 < sp.re(r) < 1][0]
log('q2 root = %s' % sp.N(q2r, 20))
for txt in ('619/1000', '63/100', '64/100', '6436/10000', '6437/10000', '65/100', '66/100', '6609/10000', '6610/10000',
            '6611/10000', '6620/10000'):
    q = Fraction(txt)
    E = E57m
    k = 57
    M = [[(q.numerator ** e) * (q.denominator ** (3 - e)) if e is not None else 0 for e in row] for row in E]
    Bm = [list(M[i]) + [q.denominator ** 3] for i in range(k)] + [[q.denominator ** 3] * k + [0]]
    minsB = minors_bareiss(Bm)
    mins = minors_bareiss(M)
    # weights and slacks (float64 is enough for signs far from zero; report the minimum)
    Wf = np.array([[float(q) ** e if e is not None else 0.0 for e in row] for row in E])
    xx = np.linalg.solve(Wf, np.ones(k))
    m_ = 1 / xx.sum()
    pp = xx * m_
    Wall = np.array([[float(q) ** expo(ST3[y], ST3[x]) if expo(ST3[y], ST3[x]) is not None else 0.0 for x in S57]
                     for y in range(343)])
    sl = Wall @ pp - m_
    sl_out = np.delete(sl, S57)
    log('  s = %-10s negatives of W_SS %s, bordered %s (tangent negatives %s); min weight %.3e; min outside slack %.3e'
        % (txt, neg_count_from_minors(mins) if mins else None, neg_count_from_minors(minsB) if minsB else None,
           (neg_count_from_minors(minsB) - 1) if minsB else None, pp.min(), sl_out.min()))

(HERE / 'complex_v_n3.out.txt').write_text('\n'.join(LOG) + '\n')
(HERE / 'complex_v_n3.json').write_text(json.dumps(OUT, indent=1, default=str))
print('wrote complex_v_n3.out.txt / .json')
