#!/usr/bin/env python3
"""Adversarial check of TMP-12 (pinwheel, n = 2) and TMP-13 (events of the lowest known n = 2 branch).

Independent methods: rational functions of s obtained by exact Fraction solves at many integer/rational points and
Newton interpolation (no symbolic solver); exact Q(sqrt5) and Q(alpha) number-field arithmetic at the junctions;
a frame-consistent branch rebuilt by my own continuation + monotone active-set descent; the "lowest" status tested
by my own multistart (random Dirichlet starts + monotone descent) on a grid of s.
"""
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_adv_lib import (NF, states, adj_count, gram, solve_exact, inertia_exact, nullspace_exact, rank_exact,  # noqa
                              king_components_2d, Wfloat, dWfloat, kkt_float, active_set, descend_monotone, pinterp,
                              pmul, padd, psub, ptrim, pdivmod, peval, squarefree, sturm_count, isolate_root, pstr)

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


X2 = states(2)
U1 = 1 / (2 * np.cos(np.pi / 7))
PHI_INV = (5 ** 0.5 - 1) / 2
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
BLOCK = [16, 17, 23, 24]
S21 = sorted(S20 + [48])
S16 = sorted(set(S20) - set(BLOCK))
seat = json.loads((HERE.parent / 'checks' / 'temporal_runs.json').read_text())['rows']
S14_seat = next(r['support_list'] for r in seat if r['n'] == 2 and abs(r['s'] - 0.67) < 1e-9)
S13_seat = next(r['support_list'] for r in seat if r['n'] == 2 and abs(r['s'] - 0.7) < 1e-9)


def zvec_frac(S, s):
    G = gram(S, X2, [Fr(1), s, s * s])
    return solve_exact(G, [Fr(1)] * len(S))


def det_frac(M):
    M = [list(r) for r in M]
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
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return det


def det_poly(S):
    k = len(S)
    xs = list(range(2 * k + 3))
    return pinterp(xs, [det_frac(gram(S, X2, [Fr(1), Fr(x), Fr(x * x)])) for x in xs])


def adj_numerators(S):
    """polynomials N_i with z_i = N_i / det (z = W_SS^{-1} 1): N_i = z_i * det interpolated."""
    k = len(S)
    xs = list(range(2 * k + 8))
    dets, zs = [], []
    for x in xs:
        G = gram(S, X2, [Fr(1), Fr(x), Fr(x * x)])
        d = det_frac(G)
        z = solve_exact(G, [Fr(1)] * k) if d != 0 else None
        dets.append(d)
        zs.append(z)
    good = [i for i in range(len(xs)) if dets[i] != 0]
    D = pinterp([xs[i] for i in good], [dets[i] for i in good])
    Ns = [pinterp([xs[i] for i in good], [zs[i][j] * dets[i] for i in good]) for j in range(k)]
    return D, Ns


def poly_hi(coeffs_high_first):
    return [Fr(c) for c in reversed(coeffs_high_first)]


# ------------------------------------------------------------------------------------------- TMP-12 pinwheel
say('=== TMP-12: the n = 2 pinwheel')
comps = king_components_2d([X2[i] for i in S20])
check('S20 splits into king components of sizes {6, 6, 8}', sorted(len(c) for c in comps) == [6, 6, 8])
P = [9, 16, 17, 18, 22, 23, 24, 31]
pin_cells = sorted(X2[i] for i in P)
check('the 8-cell component is P = {(1,2),(2,2),(2,3),(2,4),(3,1),(3,2),(3,3),(4,3)}, invariant under (a,b) -> (b,5-a)',
      pin_cells in [sorted(c) for c in comps] and sorted(((b, (5 - a) % 7) for a, b in pin_cells)) == pin_cells)
D_P, N_P = adj_numerators(P)
idxB = [P.index(i) for i in BLOCK]
idxT = [P.index(i) for i in P if i not in BLOCK]
zB_target_num, zB_target_den = [Fr(1), Fr(-1), Fr(-1)], pmul(pmul(pmul([Fr(1), Fr(1)], [Fr(1), Fr(1)]), [Fr(1), Fr(1)]), [Fr(1), Fr(-1)])
okB = all(ptrim(pmul(N_P[j], zB_target_den)) == ptrim(pmul(zB_target_num, D_P)) for j in idxB)
# tip: z_tip = 1 - s(1+s) z_B  <=>  N_tip * den_B = den_B * D - s(1+s) * num_B * D / ... use cross-multiplication
okT = True
for j in idxT:
    lhs = pmul(N_P[j], zB_target_den)
    rhs = psub(pmul(D_P, zB_target_den), pmul(pmul([Fr(0), Fr(1), Fr(1)], zB_target_num), D_P))
    okT &= ptrim(lhs) == ptrim(rhs)
check('TMP-12 z_B = (1-s-s^2)/((1+s)^3(1-s)) on the 4 block states, z_tip = 1 - s(1+s) z_B on the 4 tips '
      '(exact polynomial identities, numerators interpolated from exact solves)', okB and okT)
pin_det = ptrim(pmul(pmul(pmul(pmul([Fr(-1), Fr(1)], [Fr(-1), Fr(1)]), pmul([Fr(-1), Fr(1)], [Fr(-1), Fr(1)])),
                          pmul(pmul([Fr(1), Fr(1)], [Fr(1), Fr(1)]), pmul([Fr(1), Fr(1)], [Fr(1), Fr(1)]))),
                     pmul([Fr(-1), 0, Fr(2), 0, Fr(1)], [Fr(-1), 0, Fr(2), 0, Fr(1)])))
check('TMP-12 det W_P = (s-1)^4 (s+1)^4 (s^4+2s^2-1)^2', ptrim(D_P) == pin_det)
# Stage 18 Thm 4B.2 prior formulas: w_(3,3) = (1-a-a^2)/((1-a)(1+a)^3), w_(2,3) = 1/((1-a)(1+a)^2)
tipform = all(ptrim(pmul(N_P[j], pmul(pmul([Fr(1), Fr(-1)], [Fr(1), Fr(1)]), [Fr(1), Fr(1)]))) == ptrim(D_P) for j in idxT)
check('TMP-12 the tip weight equals Stage 18 Thm 4B.2\'s w_(2,3) = 1/((1-s)(1+s)^2) (so both formulas are prior)', tipform)

# whole S20: which states' weights carry the factor s^2+s-1 -> evaluate z at 1/phi exactly
K5 = NF([Fr(-1), Fr(1), Fr(1)], PHI_INV, 'Q5')
t5 = K5.t
tp5 = [K5.one, t5, t5 * t5]
G20 = gram(S20, X2, tp5)
z20 = solve_exact(G20, [K5.one] * 20)
zero_states = [S20[i] for i in range(20) if z20[i].is_zero()]
check('TMP-12 in the S20 KKT system exactly the four block weights vanish at 1/phi (exact Q(sqrt5))',
      sorted(zero_states) == sorted(BLOCK))
vals = {}
for s in (Fr(3, 5), Fr(2, 3)):
    z = zvec_frac(S20, s)
    m = 1 / sum(z)
    vals[str(s)] = sorted(set(z[S20.index(i)] * m for i in BLOCK))
check('TMP-12 block weights on S20: 13975/6138044 at 3/5 and -531/77236 at 2/3',
      vals['3/5'] == [Fr(13975, 6138044)] and vals['2/3'] == [Fr(-531, 77236)], str(vals))
G16 = gram(S16, X2, tp5)
z16 = solve_exact(G16, [K5.one] * 16)
m20 = sum(z20[1:], z20[0]).inv()
m16 = sum(z16[1:], z16[0]).inv()
p20 = {S20[i]: z20[i] * m20 for i in range(20)}
p16 = {S16[i]: z16[i] * m16 for i in range(16)}
coincide = all((p20[i] - p16.get(i, K5.zero)).is_zero() for i in S20)
sq5 = 2 * t5 + 1
check('TMP-12 at 1/phi the S20 and S16 KKT points coincide, m = 5/71 + 3 sqrt5/284 (exact)',
      coincide and m20 == m16 == Fr(5, 71) + 3 * sq5 / 284, 'm = %s' % m20)
# slopes at 1/phi from both sides (C^1)
dp = [K5.zero, K5.one, 2 * t5]


def slope_nf(p, K, dpow):
    v = K.zero
    for x, px in p.items():
        for y, py in p.items():
            a = adj_count(X2[x], X2[y])
            if a:
                v = v + px * py * dpow[a]
    return v


sl20, sl16 = slope_nf(p20, K5, dp), slope_nf(p16, K5, dp)
check('TMP-12 the n = 2 branch is C^1 at 1/phi: slope(S20) = slope(S16) = %.9f (exact equality)' % float(sl20), sl20 == sl16)
e16 = gram(S16, X2, [Fr(1), Fr(16, 25), Fr(256, 625)])
z = solve_exact(e16, [Fr(1)] * 16)
m = 1 / sum(z)
pz = [zi * m for zi in z]
sl = [sum(pz[j] * (Fr(1) if adj_count(X2[y], X2[S16[j]]) == 0 else (Fr(16, 25) if adj_count(X2[y], X2[S16[j]]) == 1 else
      (Fr(256, 625) if adj_count(X2[y], X2[S16[j]]) == 2 else 0))) for j in range(16)) - m for y in range(49) if y not in S16]
check('TMP-12 S16 is a strict minimiser at 16/25 (exact: weights > 0, slacks > 0, W_SS PD)', min(pz) > 0 and min(sl) > 0
      and inertia_exact(e16) == (16, 0, 0), 'm = %s' % m)
# composition reading: 1/(1-(s+s^2)) = sum F_{k+1} s^k
ser = [Fr(1)]
for k in range(1, 30):
    ser.append(ser[k - 1] + (ser[k - 2] if k >= 2 else 0))
fib = [1, 1]
while len(fib) < 30:
    fib.append(fib[-1] + fib[-2])
check('TMP-12 1/(1-(s+s^2)) = sum F_{k+1} s^k (series through s^29)', [int(x) for x in ser] == fib[:30])

# ------------------------------------------------------------------------------------------- TMP-13 events
say('')
say('=== TMP-13: events of the lowest known n = 2 branch')
# (a) S21 -> S20: weight of (6,6) = index 48
c13 = sorted(next(c for c in king_components_2d([X2[i] for i in S21]) if (6, 6) in c))
C13 = sorted(i for i in S21 if X2[i] in c13)
D13, N13 = adj_numerators(C13)
num48 = N13[C13.index(48)]
deg6 = poly_hi([4, -4, 3, -1, -5, 1, 1])
deg8 = poly_hi([4, 0, 0, -4, -5, -1, -1, 1, 1])
check('TMP-13(a) S21 = 13-cell component (containing (6,6)) + the 8-cell pinwheel', len(C13) == 13)
check('TMP-13(a) z_(6,6) = (4s^6-4s^5+3s^4-s^3-5s^2+s+1)/(4s^8-4s^5-5s^4-s^3-s^2+s+1) exactly -- the formula of '
      'Stage 18 Thm 4B.2 (w_(0,0)), so the degree-6 polynomial is PRIOR, not new', ptrim(pmul(num48, deg8)) == ptrim(pmul(deg6, D13)))
lo, hi = isolate_root(deg6, Fr(5635, 10000), Fr(5636, 10000), bits=120)
r6 = (lo + hi) / 2
check('TMP-13(a) its root in (0.5635, 0.5636) is 0.563546175966717 and lies in the G2_BRANCH_VALIDITY bracket '
      '[0.5635461759667167, 0.5635461759667169]', abs(float(r6) - 0.563546175966717) < 1e-15 and
      Fr('0.5635461759667167') < r6 < Fr('0.5635461759667169') and sturm_count(squarefree(deg6), Fr(5635, 10000), Fr(5636, 10000)) == 1)

# helper: float m and slope of a support at s
def m_and_slope(S, s):
    W = Wfloat(s, 2)
    p, m = kkt_float(W, S)
    return m, p @ dWfloat(s, 2) @ p, p


ma, sa, _ = m_and_slope(S21, float(r6))
mb, sb, _ = m_and_slope(S20, float(r6))
check('TMP-13(a) no kink at the S21 -> S20 event: m and slope agree (%.12f / %.12f, %.9f / %.9f)' % (ma, mb, sa, sb),
      abs(ma - mb) < 1e-14 and abs(sa - sb) < 1e-12)

# (b) 1/phi covered above (four block weights vanish together, C^1)

# (c) alpha: W_S16 singular via the two 6-cell staircases; continue S16 past alpha by monotone descent
alpha_poly = poly_hi([1, -1, 1, 1, -1])
stairs = [sorted(i for i in S16 if X2[i] in c) for c in king_components_2d([X2[i] for i in S16]) if len(c) == 6]
ok = len(stairs) == 2
for st in stairs:
    ok &= ptrim(det_poly(st)) == ptrim(pmul(alpha_poly, poly_hi([1, 1, 1, -1, -1])))
check('TMP-13(c) S16 = 4 isolated tips + two 6-cell staircases, each with det (s^4-s^3+s^2+s-1)(s^4+s^3+s^2-s-1)', ok)
lo, hi = isolate_root(alpha_poly, Fr(66, 100), Fr(662, 1000), bits=200)
alpha = float((lo + hi) / 2)
check('TMP-13(c) alpha = %.15f (root of s^4-s^3+s^2+s-1)' % alpha, abs(alpha - 0.660992531890120) < 1e-14)
Ka = NF(alpha_poly, alpha, 'Qa')
ta = Ka.t
tpa = [Ka.one, ta, ta * ta]
G16a = gram(S16, X2, tpa)
ns16 = nullspace_exact(G16a)
check('TMP-13(c) W_S16(alpha) has nullity exactly 2 (exact Q(alpha)); both null vectors have zero sum',
      len(ns16) == 2 and all(sum(v[1:], v[0]).is_zero() for v in ns16))
# continue from S16 just above alpha
rng = np.random.default_rng(1)
s_above = alpha + 1e-4
W = Wfloat(s_above, 2)
p16, m16f = kkt_float(W, S16)
found = {}
for _ in range(40):
    r = descend_monotone(W, p16, rng)
    if r is not None:
        found[r[2]] = r[1]
cands = sorted((m_, S_) for S_, m_ in found.items())
S14 = list(cands[0][1])
say('   descent from S16 at alpha + 1e-4: minima (m, |S|): %s' % [(round(m_, 12), len(S_)) for m_, S_ in cands[:5]])
check('TMP-13(c) the continuation past alpha is a 14-state strict minimiser S14 contained in S16 (one state dropped per '
      'staircase)', len(S14) == 14 and set(S14) <= set(S16))
# exact KKT of S14 at alpha: weights > 0, the two dropped states tight, no negative slack; m equal to S16's face value
G14a = gram(S14, X2, tpa)
z14 = solve_exact(G14a, [Ka.one] * 14)
m14a = sum(z14[1:], z14[0]).inv()
p14a = {S14[i]: z14[i] * m14a for i in range(14)}
slk = {}
for y in range(49):
    if y in p14a:
        continue
    v = Ka.zero
    for x, px in p14a.items():
        a = adj_count(X2[y], X2[x])
        if a is not None:
            v = v + px * tpa[a]
    slk[y] = v - m14a
dropped = sorted(set(S16) - set(S14))
# S16's face value at alpha: consistent particular solution of W_S16 p = m 1
free = nullspace_exact.last_free
keep = [i for i in range(16) if i not in free]
zk = solve_exact([[G16a[i][j] for j in keep] for i in keep], [Ka.one] * len(keep))
xfull = [Ka.zero] * 16
for a_, i in enumerate(keep):
    xfull[i] = zk[a_]
consistent = all((sum((G16a[i][j] * xfull[j] for j in range(16)), Ka.zero) - 1).is_zero() for i in range(16))
m16a = sum(xfull[1:], xfull[0]).inv()
check('TMP-13(c) at alpha (exact): S14 weights > 0, its 2 dropped states are tight, no negative slack, and '
      'm_S14(alpha) = face value of S16 (m continuous)', all(v.sign() > 0 for v in p14a.values()) and
      all(slk[y].is_zero() for y in dropped) and all(v.is_zero() or v.sign() > 0 for v in slk.values())
      and consistent and m14a == m16a, 'm = %.15f' % float(m14a))
# slopes: right = S14 at alpha, left = limit of S16 (first-order perturbation, exact)
dpa = [Ka.zero, Ka.one, 2 * ta]
right = slope_nf(p14a, Ka, dpa)
W1 = [[(dpa[adj_count(X2[a], X2[b])] if adj_count(X2[a], X2[b]) is not None else Ka.zero) for b in S16] for a in S16]


def mv(M, v):
    return [sum((M[i][j] * v[j] for j in range(len(v)) if not M[i][j].is_zero()), Ka.zero) for i in range(len(M))]


A2 = [[sum((ns16[i][k] * mv(W1, ns16[j])[k] for k in range(16)), Ka.zero) for j in range(2)] for i in range(2)]
W1x = mv(W1, xfull)
b2 = [-sum((ns16[i][k] * W1x[k] for k in range(16)), Ka.zero) for i in range(2)]
cc = solve_exact(A2, b2)
z0 = [xfull[k] + cc[0] * ns16[0][k] + cc[1] * ns16[1][k] for k in range(16)]
p0 = {S16[k]: z0[k] * m16a for k in range(16)}
left = slope_nf(p0, Ka, dpa)
check('TMP-13(c) concave kink at alpha: slope %.6f -> %.6f (claimed 0.031502 -> 0.024789)' % (float(left), float(right)),
      abs(float(left) - 0.031502) < 5e-7 and abs(float(right) - 0.024789) < 5e-7)

# (d) crossing S14 / S13 at the root of 4s^3+4s^2-3s-1
D14, N14 = adj_numerators(S14)
D13b, N13b = adj_numerators(S13_seat)
sumN14 = [Fr(0)]
for nn in N14:
    sumN14 = padd(sumN14, nn)
sumN13 = [Fr(0)]
for nn in N13b:
    sumN13 = padd(sumN13, nn)
# 1/m = sumN/D; check 1/m_S13 = 9 + 4/(1+s)^2
lhs = pmul(sumN13, pmul([Fr(1), Fr(1)], [Fr(1), Fr(1)]))
rhs = pmul(D13b, padd(pmul([Fr(9)], pmul([Fr(1), Fr(1)], [Fr(1), Fr(1)])), [Fr(4)]))
check('TMP-13(d) 1/m(S13) = 9 + 4/(1+s)^2 (exact)', ptrim(lhs) == ptrim(rhs))
diffnum = psub(pmul(sumN14, D13b), pmul(sumN13, D14))
cub = poly_hi([4, 4, -3, -1])
q, r = pdivmod(diffnum, cub)
check('TMP-13(d) 1/m(S14) - 1/m(S13) has the factor 4s^3+4s^2-3s-1', not r)
lo, hi = isolate_root(cub, Fr(67, 100), Fr(673, 1000), bits=120)
rc = float((lo + hi) / 2)
a_, b_, c_, d_ = 4, 4, -3, -1
disc = 18 * a_ * b_ * c_ * d_ - 4 * b_ ** 3 * d_ + b_ ** 2 * c_ ** 2 - 4 * a_ * c_ ** 3 - 27 * a_ ** 2 * d_ ** 2
check('TMP-13(d) crossing at %.15f; discriminant %d (not a square: Galois group S3, not cyclic)' % (rc, disc),
      abs(rc - 0.671461541388585) < 1e-14 and disc == 1264 and int(disc ** 0.5) ** 2 != disc)
m14c, s14c, _ = m_and_slope(S14, rc)
m13c, s13c, _ = m_and_slope(S13_seat, rc)
check('TMP-13(d) kink at the crossing: slopes %.6f -> %.6f (claimed 0.024152 -> 0.015743); m equal (%.2e)'
      % (s14c, s13c, abs(m14c - m13c)), abs(s14c - 0.024152) < 5e-7 and abs(s13c - 0.015743) < 5e-7 and abs(m14c - m13c) < 1e-15)
rows = []
for sv in (0.665, 0.67, 0.673, 0.675, 0.677):
    m14v = m_and_slope(S14, sv)[0]
    m13v = m_and_slope(S13_seat, sv)[0]
    rows.append((sv, 1 / m14v, 1 / m13v))
    say('   s = %.3f: 1/m(S14) = %.6f, 1/m(S13) = %.6f -> %s lower' % (sv, 1 / m14v, 1 / m13v, 'S13' if m13v < m14v else 'S14'))
check('TMP-13(d) at 0.673, 0.675, 0.677 the 13-state value is lower; Stage 30\'s 1/m = 10.4356 at 0.67 matches S14',
      all(r[2] > r[1] for r in rows if r[0] >= 0.673) and abs(rows[1][1] - 10.4356) < 6e-5)
# S14 is still a strict local minimiser past the crossing (so the crossing is a switch of branch, not an end)
W = Wfloat(0.68, 2)
p, m = kkt_float(W, S14)
sl_ = W @ p - m
sl_[S14] = np.inf
check('TMP-13(d) S14 is still a strict KKT minimiser at 0.68 (crossing, not an endpoint)',
      p[S14].min() > 0 and sl_.min() > 0 and np.linalg.eigvalsh(W[np.ix_(S14, S14)])[0] > 0)


# ------------------------------------------------------------------------------------------- multistart
say('')
say('=== independent multistart: is anything lower than the claimed branch? (random Dirichlet + monotone descent)')


def claimed_m(s):
    cands = []
    for S_ in (S21, S20, S16, S14, S13_seat):
        W = Wfloat(s, 2)
        try:
            p, m = kkt_float(W, S_)
        except np.linalg.LinAlgError:
            continue
        if p[list(S_)].min() < -1e-12:
            continue
        sl_ = W @ p - m
        sl_[list(S_)] = np.inf
        if sl_.min() < -1e-12:
            continue
        if np.linalg.eigvalsh(W[np.ix_(list(S_), list(S_))])[0] < -1e-12:
            continue
        cands.append((m, len(S_)))
    return min(cands)


rng = np.random.default_rng(2026)
grid = list(np.linspace(U1 + 2e-4, 0.999, 70)) + [3 ** -0.5 - 1e-3, 3 ** -0.5 + 1e-3, 2 ** -0.5 - 1e-3, 2 ** -0.5 + 1e-3,
                                                  PHI_INV - 1e-3, PHI_INV + 1e-3, alpha - 1e-3, alpha + 1e-3, rc - 1e-3,
                                                  rc + 1e-3]
worst = -np.inf
nstart = 600
lower_found = []
for sv in grid:
    W = Wfloat(sv, 2)
    best = np.inf
    for _ in range(nstart):
        q0 = rng.dirichlet(np.ones(49) * rng.choice([0.05, 0.2, 1.0]))
        r = descend_monotone(W, q0, rng)
        if r is not None:
            best = min(best, r[1])
    cm, csz = claimed_m(sv)
    worst = max(worst, cm - best)
    if best < cm - 1e-13:
        lower_found.append((sv, best, cm))
check('TMP-13 lowest-branch status: %d starts at each of %d values of s found nothing below the claimed branch '
      '(max claimed - found = %.2e)' % (nstart, len(grid), worst), not lower_found, str(lower_found[:3]))
# nothing at 1/sqrt3 or 1/sqrt2: the claimed optimum support is the same on both sides
for name, sv in (('1/sqrt3', 3 ** -0.5), ('1/sqrt2', 2 ** -0.5)):
    a1, a2 = claimed_m(sv - 1e-3)[1], claimed_m(sv + 1e-3)[1]
    check('TMP-13 no event at %s: lowest support size %d on both sides' % (name, a1), a1 == a2)

say('')
say('ALL PASS' if not FAIL else 'FAILURES: %s' % FAIL)
say('total time %.0fs' % (time.time() - T0))
RES['S14_frame_consistent'] = S14
RES['alpha'] = alpha
RES['crossing'] = rc
(HERE / 'temporal_adv_n2.out.txt').write_text('\n'.join(OUT) + '\n')
(HERE / 'temporal_adv_n2.json').write_text(json.dumps(RES, indent=1, default=str) + '\n')
