#!/usr/bin/env python3
"""COMPLEX seat, item 2 at n = 3 (exact): the branch of the record point p* (support S87, from W6_B3 /
2026-12-18_m3-low-branch-search) as a rational function, and what happens to it at s = 1/phi.

A. det W_SS(s), N(s) = 1^T adj(W_SS) 1 and the 87 weight numerators u_x(s) as integer polynomials: evaluation at 304
   points modulo 12 primes (batched elimination), vectorised Newton interpolation, CRT; checked by (i) the 32 extra
   points per prime, (ii) identical result from 10 and from 12 primes, (iii) m(3/5) = 2218112/77998197 (the exact
   value recorded for p*).
B. Multiplicity of s^2 + s - 1 in det, N and every u_x; gcd(det, N); square-free structure; known small factors.
C. Real zeros of det in (0, 1] by an inertia scan (count of negative eigenvalues of W_SS(s)).
D. The kink at 1/phi from Danskin's theorem: p*(1/phi) exactly in Q(sqrt5) (reduced branch), the six golden null
   vectors V, Q = V^T W'(1/phi) V, the polytope T = {t : p*(1/phi) + V t >= 0}; left slope m87'(1/phi), right slope
   m87'(1/phi) + min_T t^T Q t. Numerical check of the prediction at s = 1/phi + eps.
E. Where the golden campaign's 63-state point sits relative to this.
Writes complex_branches_n3.json and complex_branches_n3_polys.json (the integer coefficients).
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error complex_branches_n3.py > complex_branches_n3.out.txt
"""
import itertools
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import complex_exactlib as L  # noqa: E402

T0 = time.time()
s = sp.symbols('s')
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
X = L.states(3)
K = len(S87)
OUT = {}
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1


def W3(x):
    W1 = np.eye(7) + x * A7
    return np.kron(np.kron(W1, W1), W1)


# ---------------- A. multi-modular branch polynomials ----------------
E = L.adj_exponent_matrix(S87, 3)
Eout = np.zeros((0, K), dtype=np.int64)
DEG = 3 * K + 2
NPTS = DEG + 1 + 32
coef_mod = []
for p in L.PRIMES[:12]:
    xs = np.arange(1, NPTS + 1, dtype=np.int64) * 7919 % p
    det, N, u, sg, ok = L.eval_branch_modp_safe(E, Eout, xs, p)
    assert ok.all()
    vals = np.column_stack([det, N, u])
    cm = L.interp_columns_fast(vals, xs, p, DEG)
    # extra points: Horner over all columns at once
    for xi, row in zip(xs[DEG + 1:], vals[DEG + 1:]):
        acc = np.zeros(cm.shape[0], dtype=np.int64)
        for d in range(DEG, -1, -1):
            acc = ((acc * int(xi)) % p + cm[:, d]) % p
        assert np.array_equal(acc, row % p)
    coef_mod.append(cm)
print('A. evaluated and interpolated mod 12 primes (extra-point check passed) in %.1fs' % (time.time() - T0), flush=True)
C10 = L.crt_matrix(coef_mod[:10], L.PRIMES[:10])
C12 = L.crt_matrix(coef_mod, L.PRIMES[:12])
assert C10 == C12
print('   CRT with 10 primes = CRT with 12 primes (all %d polynomials)' % len(C12))
polys = [sp.Poly(list(reversed(c)), s) for c in C12]
DET, NN, U = polys[0], polys[1], polys[2:]
q = sp.Rational(3, 5)
m35 = sp.Rational(DET.eval(q)) / sp.Rational(NN.eval(q))
assert m35 == sp.Rational(2218112, 77998197), m35
print('   m_S87(3/5) = %s = recorded m* exactly; deg det = %d, deg N = %d, max |coef| ~ 10^%d' % (
    m35, DET.degree(), NN.degree(), max(len(str(abs(int(c)))) for c in DET.all_coeffs()) - 1), flush=True)
Path(__file__).with_name('complex_branches_n3_polys.json').write_text(json.dumps(
    {'S87': S87, 'det_low_to_high': [str(c) for c in C12[0]], 'N_low_to_high': [str(c) for c in C12[1]]}) + '\n')

# ---------------- B. factor structure ----------------
F = sp.Poly(s ** 2 + s - 1, s)


def mult(P, f):
    k, qq = 0, P
    while not qq.is_zero:
        qo, r = sp.div(qq, f)
        if not r.is_zero:
            break
        qq, k = qo, k + 1
    return k, qq


kd, DETr = mult(DET, F)
kn, NNr = mult(NN, F)
ku = [mult(Ux, F)[0] for Ux in U]
print('\nB. multiplicity of s^2+s-1: det %d, N %d, weights min %d / max %d' % (kd, kn, min(ku), max(ku)))
OUT['mult_golden'] = {'det': kd, 'N': kn, 'weights_min': min(ku), 'weights_max': max(ku)}
cands = {'s-1': s - 1, 's+1': s + 1, 's': s, '2s^2-1': 2 * s ** 2 - 1, 's^2-s-1': s ** 2 - s - 1, '3s^2-1': 3 * s ** 2 - 1,
         's^3-2s^2-s+1': s ** 3 - 2 * s ** 2 - s + 1, 's^3+2s^2-s-1': s ** 3 + 2 * s ** 2 - s - 1,
         's^4+2s^2-1': s ** 4 + 2 * s ** 2 - 1, 's^4-s^3+s^2+s-1': s ** 4 - s ** 3 + s ** 2 + s - 1,
         's^4+s^3+s^2-s-1': s ** 4 + s ** 3 + s ** 2 - s - 1, 's^2+1': s ** 2 + 1}
small = {}
for name, f in cands.items():
    small[name] = (mult(DET, sp.Poly(f, s))[0], mult(NN, sp.Poly(f, s))[0])
print('   other small factors (mult in det, mult in N):', {k: v for k, v in small.items() if v != (0, 0)})
OUT['small_factor_mults'] = small
g = sp.gcd(DET, NN)
num, den = sp.quo(DET, g), sp.quo(NN, g)
print('   gcd(det, N) has degree %d; reduced m_S87 = num/den with deg num = %d, deg den = %d' % (g.degree(), num.degree(), den.degree()), flush=True)
OUT['degrees'] = {'det': DET.degree(), 'N': NN.degree(), 'gcd': g.degree(), 'num': num.degree(), 'den': den.degree()}
sq_num = sp.sqf_list(num.as_expr())
sq_den = sp.sqf_list(den.as_expr())
print('   square-free decomposition degrees: num %s, den %s' % ([(sp.degree(f, s), e) for f, e in sq_num[1]],
                                                                 [(sp.degree(f, s), e) for f, e in sq_den[1]]), flush=True)

# ---------------- C. real zeros of det in (0, 1] by inertia ----------------
idx = S87
prev = None
crossings = []
grid = np.linspace(0.0005, 0.9995, 2000)
for x in grid:
    ev = np.linalg.eigvalsh(W3(x)[np.ix_(idx, idx)])
    neg = int((ev < 0).sum())
    if prev is not None and neg != prev[1]:
        crossings.append((prev[0], float(x), prev[1], neg))
    prev = (float(x), neg)
print('\nC. inertia scan of W_S87(s) on (0,1): negative-eigenvalue count changes at')
real_zero_report = []
for a, b, n0, n1 in crossings:
    hits = [name for name, f in list(cands.items()) + [('s^2+s-1', s ** 2 + s - 1)] if
            any(a - 1e-9 <= float(r) <= b + 1e-9 for r in sp.Poly(f, s).real_roots())]
    print('   (%.4f, %.4f]: %d -> %d  (known factors with a root there: %s)' % (a, b, n0, n1, hits))
    real_zero_report.append({'interval': [a, b], 'neg_before': n0, 'neg_after': n1, 'known_factor': hits})
OUT['inertia_changes'] = real_zero_report

# ---------------- D. the kink at 1/phi ----------------
R5 = sp.sqrt(5)
t_ = (R5 - 1) / 2          # 1/phi
phi = (1 + R5) / 2


def at_golden(P):
    r = sp.rem(P, F)
    c = r.all_coeffs()
    a, b = (c[1], c[0]) if len(c) == 2 else (c[0], 0)
    return sp.nsimplify(a) + sp.nsimplify(b) * t_


Nr = sp.quo(NN, F ** kn)
Nval = sp.radsimp(at_golden(Nr))
assert sp.N(Nval) != 0
pstar = []
for Ux in U:
    Ur = sp.quo(Ux, F ** kn)
    assert sp.rem(Ux, F ** kn).is_zero
    pstar.append(sp.radsimp(at_golden(Ur) / Nval))
mstar = sp.radsimp(at_golden(sp.quo(DET, F ** kn)) / Nval)
assert kd == kn
print('\nD. p*(1/phi) and m87(1/phi) exactly in Q(sqrt5): m87(1/phi) = %s = %.15f; min weight %.3e (all > 0: %s)' % (
    mstar, float(mstar), min(float(v) for v in pstar), all(float(v) > 0 for v in pstar)), flush=True)
assert abs(sum(float(v) for v in pstar) - 1) < 1e-12
# golden null vectors on 4-path fibers
sup = set(S87)
fibers = []
for fixed in itertools.combinations(range(3), 2):
    free = [a for a in range(3) if a not in fixed][0]
    for vals_ in itertools.product(range(7), repeat=2):
        for start in range(7):
            sts = []
            for r_ in range(4):
                xx = [0, 0, 0]
                xx[fixed[0]], xx[fixed[1]], xx[free] = vals_[0], vals_[1], (start + r_) % 7
                sts.append(X.index(tuple(xx)))
            if all(v in sup for v in sts):
                fibers.append(sts)


def wexp(i, j):
    a = 0
    for u_, v_ in zip(X[i], X[j]):
        d = (u_ - v_) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return None
    return a


Vcols = []
for fb in fibers:
    v = {fb[0]: sp.Integer(1), fb[1]: -phi, fb[2]: phi, fb[3]: sp.Integer(-1)}
    ok = True
    for i in S87:
        tot = 0
        for j, c in v.items():
            a = wexp(i, j)
            if a is not None:
                tot += c * t_ ** a
        if sp.radsimp(sp.expand(tot)) != 0:
            ok = False
            break
    if ok:
        Vcols.append(v)
print('   4-path fibers inside S87: %d; those whose golden vector (1,-phi,phi,-1) is an exact null vector of W_SS(1/phi): %d'
      % (len(fibers), len(Vcols)))
assert len(Vcols) == 6
# first-order identity V^T W'(1/phi) p* = 0 and Q = V^T W' V
pdict = dict(zip(S87, pstar))


def wprime(i, j):
    a = wexp(i, j)
    return 0 if a in (None, 0) else a * t_ ** (a - 1)


first = []
Q = sp.zeros(6, 6)
for a_, va in enumerate(Vcols):
    tot = 0
    for i, ci in va.items():
        for j in S87:
            wp = wprime(i, j)
            if wp:
                tot += ci * wp * pdict[j]
    first.append(sp.radsimp(sp.expand(tot)))
    for b_, vb in enumerate(Vcols):
        tq = 0
        for i, ci in va.items():
            for j, cj in vb.items():
                wp = wprime(i, j)
                if wp:
                    tq += ci * cj * wp
        Q[a_, b_] = sp.radsimp(sp.expand(tq))
assert all(f_ == 0 for f_ in first)
Qf = np.array(Q.evalf(30).tolist(), dtype=float)
evQ = np.linalg.eigvalsh(Qf)
print('   V^T W\'(1/phi) p*(1/phi) = 0 exactly (all six); Q = V^T W\'(1/phi) V has eigenvalues %s (negative semidefinite: %s)'
      % (np.round(evQ, 6), bool(evQ.max() <= 1e-12)))
# left slope = p*^T W' p*
lslope = 0
for i in S87:
    for j in S87:
        wp = wprime(i, j)
        if wp:
            lslope += pdict[i] * wp * pdict[j]
lslope = sp.radsimp(sp.expand(lslope))
# polytope T and min of t^T Q t over its vertices
U_ = sorted({i for v in Vcols for i in v})
Amat = np.array([[float(v.get(i, 0)) for v in Vcols] for i in U_])
bvec = np.array([float(pdict[i]) for i in U_])
best, verts = None, 0
for comb in itertools.combinations(range(len(U_)), 6):
    Asub = Amat[list(comb)]
    if abs(np.linalg.det(Asub)) < 1e-10:
        continue
    tv = np.linalg.solve(Asub, -bvec[list(comb)])
    if (bvec + Amat @ tv).min() < -1e-12:
        continue
    verts += 1
    val = float(tv @ Qf @ tv)
    if best is None or val < best[0] - 1e-14:
        best = (val, tv, [U_[c] for c in comb])
rslope = float(lslope) + best[0]
zeros_at_best = [U_[k] for k in range(len(U_)) if abs(bvec[k] + Amat[k] @ best[1]) < 1e-10]
print('   T = {t: p*(1/phi) + V t >= 0} uses %d coordinates; %d vertices; min of t^T Q t over T = %.12f' % (len(U_), verts, best[0]))
print('   slopes of m_3 at 1/phi along the p* branch: left = m87\'(1/phi) = %s = %.12f, right = %.12f  -> kink of size %.3e'
      % (lslope, float(lslope), rslope, -best[0]))
print('   the minimising vertex zeroes %d states: %s' % (len(zeros_at_best), [X[z] for z in zeros_at_best]))
OUT['golden_kink'] = {'m87_at_inv_phi': str(mstar), 'left_slope': float(lslope), 'right_slope': rslope,
                      'jump': -best[0], 'Q_eigenvalues': evQ.tolist(), 'vertices': verts,
                      'zeroed_states': [list(X[z]) for z in zeros_at_best]}
# numerical check of the prediction just above 1/phi
Splus = [i for i in S87 if i not in zeros_at_best]
s0 = float(t_)
print('   check at s = 1/phi + eps (active-set KKT from S87 minus the zeroed states):')
chk = []
for eps in (1e-6, 1e-5, 1e-4, 1e-3):
    W = W3(s0 + eps)
    S_ = set(Splus)
    for _ in range(500):
        idv = np.array(sorted(S_))
        z = np.linalg.solve(W[np.ix_(idv, idv)], np.ones(len(idv)))
        ps, mm = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-14:
            S_.discard(int(idv[np.argmin(ps)]))
            continue
        full = np.zeros(343)
        full[idv] = ps
        sl = W @ full - mm
        sl[idv] = np.inf
        if sl.min() < -1e-13:
            S_.add(int(np.argmin(sl)))
            continue
        break
    kk = len(idv)
    Qb, _ = np.linalg.qr(np.column_stack([np.ones(kk), np.eye(kk)[:, :kk - 1]]))
    lmin = np.linalg.eigvalsh(Qb[:, 1:].T @ W[np.ix_(idv, idv)] @ Qb[:, 1:])[0]
    pred = float(mstar) + eps * rslope
    lin_left = float(mstar) + eps * float(lslope)
    chk.append({'eps': eps, 'support': kk, 'm': mm, 'predicted_right': pred, 'continuation_of_left_branch': lin_left, 'tangent_lmin': lmin})
    print('     eps=%.0e: |S|=%d m=%.15f  m - (m*+eps*right) = %+.3e  m - (m*+eps*left) = %+.3e  tangent lmin %.2e' % (
        eps, kk, mm, mm - pred, mm - lin_left, lmin))
OUT['golden_kink_check'] = chk
# ---------------- E. the 63-state point of the golden campaign ----------------


def active_set(W, S0, maxit=3000):
    S_ = set(S0)
    for _ in range(maxit):
        idv = np.array(sorted(S_))
        z = np.linalg.solve(W[np.ix_(idv, idv)], np.ones(len(idv)))
        ps, mm = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-13:
            S_.discard(int(idv[np.argmin(ps)]))
            continue
        full = np.zeros(343)
        full[idv] = ps
        sl = W @ full - mm
        sl[idv] = np.inf
        if sl.min() < -1e-12:
            S_.add(int(np.argmin(sl)))
            continue
        return idv.tolist(), mm
    return None


resE = {}
for x in (0.6185, float(sp.Rational(34, 55))):
    W = W3(x)
    a1 = active_set(W, S87)
    a2 = active_set(W, Splus)
    resE[str(x)] = {'from_S87': {'size': len(a1[0]), 'm': a1[1], 'subset_of_S87': set(a1[0]) <= set(S87)},
                    'from_S87_minus_zeroed': {'size': len(a2[0]), 'm': a2[1]}}
    print('\nE. s = %.6f: active-set KKT from S87 (the golden campaign tracker) -> |S| = %d, m = %.15f (subset of S87: %s);'
          ' from S87 minus the zeroed states -> |S| = %d, m = %.15f' % (x, len(a1[0]), a1[1], set(a1[0]) <= set(S87), len(a2[0]), a2[1]))
OUT['E'] = resE
Path(__file__).with_suffix('.json').write_text(json.dumps(OUT, indent=1, default=str) + '\n')
print('wrote', Path(__file__).with_suffix('.json').name, 'total %.1fs' % (time.time() - T0))
