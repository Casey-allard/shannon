#!/usr/bin/env python3
"""Adversarial check of seat GEOMETRY claims G-11, G-12, G-13 (single-letter problems on cycles).

Method (different from the seat's exhaustive float enumeration + bisection):
  * structural reduction: for n = 1 on C_q any proper support is a cyclic sequence of runs (paths) and gaps;
    the KKT point is block diagonal, value 1/sum_i tau(k_i) with tau(k) = 1^T (I + sA(P_k))^{-1} 1; validity
    = positive weights, P_k positive definite (leading path determinants), and gap slacks (gap 1: s(z_end + z_start)
    >= 1, gap 2: s z_end >= 1 on both sides, gap >= 3 impossible).  All in exact rational arithmetic.
  * the optimal pattern is scanned on an exact rational grid; every change is located by exact rational
    bisection to 1e-15 and compared with the path thresholds; at the claimed even thresholds the two patterns'
    values are shown EQUAL exactly in the number field (singular runs handled by the bordered system).
  * G-12: independent exhaustive enumeration of all 127 supports of C7 at 60 rational s (exact Sylvester inertia,
    exact slacks), plus the heptagon at u1 in the cubic field and the golden segment at 1/phi in Q(sqrt5).
  * G-13: Fisher-Rao Hessian at the uniform point by second differences on the sphere (40 digits).
"""
import itertools
import json
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry_adv_lib import INVPHI, QS5, NumberField, inertia, solve  # noqa: E402

mp.mp.dps = 60
OUT = {}


def path_mat(k, s):
    return [[(1 if i == j else (s if abs(i - j) == 1 else 0 * s)) for j in range(k)] for i in range(k)]


def zrun(k, s):
    return solve(path_mat(k, s), [s * 0 + 1] * k)


def path_dets(k, s):
    D = [s * 0 + 1, s * 0 + 1]          # D_0 = 1, D_1 = 1
    for j in range(2, k + 1):
        D.append(D[-1] - s * s * D[-2])
    return D[1:k + 1]


def patterns(q):
    """cyclic sequences ((k1,g1),...,(kr,gr)), k >= 1, g in {1,2}, sum = q, canonical up to rotation/reflection."""
    out = set()

    def rec(seq, tot):
        if tot == q:
            out.add(canon(tuple(seq)))
            return
        for k in range(1, q):
            for g in (1, 2):
                if tot + k + g <= q:
                    rec(seq + [(k, g)], tot + k + g)
    rec([], 0)
    return sorted(out)


def canon(seq):
    r = len(seq)
    cands = []
    for i in range(r):
        rot = seq[i:] + seq[:i]
        cands.append(rot)
        # reflection: reverse the order of runs; gaps shift: (k1,g1),(k2,g2).. reversed -> (k_r, g_{r-1}), ...
        ks = [x[0] for x in rot][::-1]
        gs = [x[1] for x in rot][::-1]
        gs = gs[1:] + gs[:1]
        cands.append(tuple(zip(ks, gs)))
    return min(cands)


def evaluate(pat, s, cache):
    tot = s * 0
    strict = True
    r = len(pat)
    for i, (k, g) in enumerate(pat):
        if k not in cache:
            dets = path_dets(k, s)
            z = zrun(k, s) if all((d > 0) if not isinstance(d, (QS5,)) else d.sign() > 0 for d in dets) else None
            cache[k] = z
        z = cache[k]
        if z is None or any(v <= 0 for v in z):
            return None
        tot = tot + sum(z[1:], z[0])
    for i, (k, g) in enumerate(pat):
        k2 = pat[(i + 1) % r][0]
        ze, zs = cache[k][-1], cache[k2][0]
        if g == 1:
            sl = s * (ze + zs) - 1
            if sl < 0:
                return None
            strict &= sl > 0
        else:
            for v in (s * ze - 1, s * zs - 1):
                if v < 0:
                    return None
                strict &= v > 0
    return tot, strict


def optimum(q, s, pats):
    cache = {}
    best, arg = None, []
    for pat in pats:
        e = evaluate(pat, s, cache)
        if e is None:
            continue
        if best is None or e[0] > best:
            best, arg = e[0], [pat]
        elif e[0] == best:
            arg.append(pat)
    return best, arg


def runtype(pat):
    return tuple(sorted(k for k, g in pat))


thr = {k: 1 / (2 * mp.cos(mp.pi / (k + 1))) for k in range(1, 12)}
g11 = {}
ok11 = True
for q in (9, 11):
    pats = patterns(q)
    u1q = thr[q - 1]
    lo = int(mp.floor(u1q * 10000)) + 1
    grid = [Fr(j, 10000) for j in range(lo, 10000)]
    prev = None
    changes = []
    for s in grid:
        best, arg = optimum(q, s, pats)
        types = sorted(set(runtype(a) for a in arg))
        assert len(types) == 1, (s, arg)
        cur = (types[0], arg[0])
        if prev is not None and cur[0] != prev[1][0]:
            changes.append((prev[0], s, prev[1], cur))
        prev = (s, cur)
    recs = []
    for a, b, old, new in changes:
        lo_, hi_ = a, b
        while hi_ - lo_ > Fr(1, 10 ** 15):
            mid = (lo_ + hi_) / 2
            t = runtype(optimum(q, mid, pats)[1][0])
            if t == old[0]:
                lo_ = mid
            else:
                hi_ = mid
        loc = (lo_ + hi_) / 2
        near = min(thr, key=lambda k: abs(thr[k] - loc))
        recs.append({'from': old[0], 'to': new[0], 'old_pattern': old[1], 'new_pattern': new[1], 'location': float(loc),
                     'nearest_threshold_k': near, 'dist': float(abs(thr[near] - loc))})
    # odd thresholds: no change across them (exact evaluation at s_k -+ 1e-7)
    odd = {}
    for k in (7, 5, 3):
        if thr[k] > u1q:
            sL = Fr(int(mp.floor(thr[k] * 10 ** 12)) - 100000, 10 ** 12)
            sR = Fr(int(mp.floor(thr[k] * 10 ** 12)) + 100000, 10 ** 12)
            odd[k] = [runtype(optimum(q, sL, pats)[1][0]), runtype(optimum(q, sR, pats)[1][0])]
    g11['C%d' % q] = {'start_type_above_u1': [list(x) for x in [runtype(optimum(q, grid[0], pats)[1][0])]], 'changes': recs,
                      'odd_thresholds_no_change': {str(k): v for k, v in odd.items()}, 'num_patterns': len(pats)}
    ok11 &= all(r['nearest_threshold_k'] % 2 == 0 and r['dist'] < 1e-13 for r in recs)
    ok11 &= all(v[0] == v[1] for v in odd.values())
    print('G-11 C%d: start %s' % (q, g11['C%d' % q]['start_type_above_u1']))
    for r in recs:
        print('    %s -> %s at %.15f, nearest P%d threshold, |diff| = %.1e' % (r['from'], r['to'], r['location'], r['nearest_threshold_k'], r['dist']))
    print('    odd thresholds (types just below / above):', odd)


# exact equality of the two pattern values at the even thresholds (bordered system for the singular run)
def tau_at(k, s, singular, gvec=None):
    if not singular:
        z = zrun(k, s)
        return sum(z[1:], z[0])
    M = path_mat(k, s)
    zero = s * 0
    Mb = [row + [gvec[i]] for i, row in enumerate(M)] + [list(gvec) + [zero]]
    sol = solve(Mb, [zero + 1] * k + [zero])
    assert (sol[-1] == zero) if not hasattr(sol[-1], 'iszero') else sol[-1].iszero()
    return sum(sol[1:k], sol[0])


fields = {6: NumberField([1, -1, -2, 1], thr[6]),            # u1(C7): t^3 - 2t^2 - t + 1
          8: NumberField([-1, 0, 3, 1], thr[8])}             # u1(C9): u^3 + 3u^2 - 1
exact_eq = {}
from geometry_adv_lib import nullspace  # noqa: E402
for k in (8, 6, 4):
    s = INVPHI if k == 4 else fields[k].gen()
    ns = nullspace(path_mat(k, s))
    assert len(ns) == 1
    gv = ns[0]
    zero = s * 0
    Mk = path_mat(k, s)
    resid = [sum((Mk[i][j] * gv[j] for j in range(k)), zero) for i in range(k)]
    assert all(r.iszero() for r in resid)
    gsum = sum(gv[1:], gv[0])
    tk = tau_at(k, s, True, gv)
    tk2 = tau_at(k - 2, s, False)
    # old pattern has runs (..., k), new has (..., 1, k-2): the remaining runs coincide, so compare tau(k) with 1 + tau(k-2)
    diff = tk - (1 + tk2)
    exact_eq['k=%d' % k] = {'null_vector_sum_zero': gsum.iszero(), 'tau(k)_minus_1_minus_tau(k-2)_is_zero': diff.iszero(),
                            'tau_k': float(tk), '1+tau_(k-2)': float(1 + tk2)}
    ok11 &= gsum.iszero() and diff.iszero()
g11['exact_equal_values_at_even_thresholds'] = exact_eq
print('G-11 exact equality tau(k) = 1 + tau(k-2) at s_k:', exact_eq)
g11['all_ok'] = ok11
OUT['G-11'] = g11

# ---------------------------------------------------------------------------------------------------- G-12
def cycW(S, s):
    return [[(1 if a == b else (s if (a - b) % 7 in (1, 6) else 0 * s)) for b in S] for a in S]


def all_kkt(s):
    res = []
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            M = cycW(S, s)
            try:
                z = solve(M, [s * 0 + 1] * r)
            except ZeroDivisionError:
                res.append((S, 'singular'))
                continue
            if any(v <= 0 for v in z):
                continue
            tot = sum(z)
            p = {x: v / tot for x, v in zip(S, z)}
            m = 1 / tot
            sl = {y: sum((s if (y - x) % 7 in (1, 6) else 0) * px for x, px in p.items()) - m for y in range(7) if y not in p}
            if any(v < 0 for v in sl.values()):
                continue
            iner = inertia(M)
            res.append((S, m, iner, min(sl.values()) if sl else None))
    return res


def run_type(S):
    Sset = set(S)
    if len(Sset) == 7:
        return (7,)
    out = []
    for v in Sset:
        if (v - 1) % 7 not in Sset:
            L = 1
            while (v + L) % 7 in Sset:
                L += 1
            out.append(L)
    return tuple(sorted(out))


u1 = thr[6]
ip = (mp.sqrt(5) - 1) / 2
IPQ = Fr(618033988749895, 10 ** 15)      # rational within 1e-15 of 1/phi; no grid point lies in between
seat11 = [Fr(14, 25), Fr(29, 50), Fr(3, 5), Fr(8, 13), Fr(13, 21), Fr(31, 50), Fr(13, 20), Fr(7, 10), Fr(4, 5), Fr(9, 10), Fr(19, 20)]
grid1 = sorted(set(seat11 + [Fr(j, 1000) for j in range(556, 618, 2)] + [Fr(j, 1000) for j in range(619, 1000, 13)] + [Fr(6179, 10000), Fr(6181, 10000)]))
g12 = {'points': []}
ok12 = True
for s in grid1:
    res = all_kkt(s)
    sing = [r for r in res if r[1] == 'singular']
    cands = [r for r in res if r[1] != 'singular']
    mmin = min(r[1] for r in cands if r[2][1] == 0 and r[2][2] == 0)
    allmin = [r for r in cands if r[1] == mmin]
    types = sorted(set(run_type(r[0]) for r in allmin))
    strict = all(r[2] == (len(r[0]), 0, 0) and r[3] is not None and r[3] > 0 for r in allmin)
    exp_type = (1, 4) if s < IPQ else (1, 1, 2)
    good = len(allmin) == 7 and types == [exp_type] and strict and not sing
    g12['points'].append({'s': str(s), 'm': str(mmin), 'num_global_minimisers': len(allmin), 'types': types, 'strict': strict,
                          'singular_principal_blocks': len(sing)})
    ok12 &= good
print('G-12 exhaustive exact enumeration at %d rationals in (u1,1): all have exactly 7 strict global minimisers of the claimed type: %s'
      % (len(grid1), ok12))
# m1 closed forms
ok12 &= all(Fr(pt['m']) == ((Fr(pt['s']) ** 2 - Fr(pt['s']) - 1) / (Fr(pt['s']) ** 2 + Fr(pt['s']) - 5) if Fr(pt['s']) < IPQ
                            else (Fr(pt['s']) + 1) / (2 * (Fr(pt['s']) + 2))) for pt in g12['points'])
# heptagon at u1 (cubic field)
K = NumberField([1, -1, -2, 1], u1)
t = K.gen()
S5 = (0, 1, 2, 3, 5)
z = solve(cycW(S5, t), [K.one()] * 5)
tot = sum(z[1:], z[0])
pv = {x: v / tot for x, v in zip(S5, z)}
full = [pv.get(x, K.zero()) for x in range(7)]
Wfull = cycW(tuple(range(7)), t)
d = [full[x] - K.el([Fr(1, 7)]) for x in range(7)]
ker_ok = all(sum((Wfull[i][j] * d[j] for j in range(7)), K.zero()).iszero() for i in range(7))
fval = sum((full[i] * Wfull[i][j] * full[j] for i in range(7) for j in range(7)), K.zero())
f_ok = (fval - (1 + 2 * t) / 7).iszero()
pos_ok = all(full[x].sign() > 0 for x in S5) and full[4].iszero() and full[6].iszero()
w = sum(mp.mpf(float(0)) + full[x].value() * mp.e ** (-2j * mp.pi * 3 * x / 7) for x in range(7))
edges = [float((w * mp.e ** (2j * mp.pi * 3 * x / 7)).real) for x in range(7)]
g12['heptagon'] = {'p_minus_uniform_in_kernel_exact': ker_ok, 'f_equals_(1+2u1)/7_exact': f_ok, 'support_and_zeros_ok': pos_ok,
                   '|w|': float(abs(w)), 'u1': float(u1), 'Re(w omega^3x)': edges, 'zeros_at_distance_2': (6 - 4) % 7 == 2}
ok12 &= ker_ok and f_ok and pos_ok and abs(abs(w) - u1) < 1e-40 and abs(min(edges) + 0.5) < 1e-40 and abs(mp.mpf(1) / 2 / mp.cos(mp.pi / 7) - u1) < 1e-50
# C5 analogue: P2 + P1 point at 1/phi lies in uniform + ker(I + A/phi)
z5 = solve([[(1 if a == b else (INVPHI if (a - b) % 5 in (1, 4) else QS5(0))) for b in (1, 2, 4)] for a in (1, 2, 4)], [QS5(1)] * 3)
t5 = sum(z5[1:], z5[0])
p5 = {x: v / t5 for x, v in zip((1, 2, 4), z5)}
f5 = [p5.get(x, QS5(0)) - QS5(Fr(1, 5)) for x in range(5)]
W5 = [[(1 if a == b else (INVPHI if (a - b) % 5 in (1, 4) else QS5(0))) for b in range(5)] for a in range(5)]
g12['C5_pentagon_vertex_in_kernel_exact'] = all(sum((W5[i][j] * f5[j] for j in range(5)), QS5(0)).iszero() for i in range(5))
ok12 &= g12['C5_pentagon_vertex_in_kernel_exact']
# golden segment at 1/phi (exact in Q(sqrt5))
def kkt_c7(S, s):
    z = solve(cycW(S, s), [QS5(1)] * len(S))
    tot = sum(z[1:], z[0])
    return {x: v / tot for x, v in zip(S, z)}, 1 / tot


pA, mA = kkt_c7((0, 1, 3, 5), INVPHI)
pB, mB = kkt_c7((0, 2, 3, 5), INVPHI)
vecA = [pA.get(x, QS5(0)) for x in range(7)]
vecB = [pB.get(x, QS5(0)) for x in range(7)]
W7 = cycW(tuple(range(7)), INVPHI)
fq = lambda v: sum((v[i] * W7[i][j] * v[j] for i in range(7) for j in range(7)), QS5(0))  # noqa: E731
mid = [(a + b) / 2 for a, b in zip(vecA, vecB)]
quarter = [(3 * a + b) / 4 for a, b in zip(vecA, vecB)]
dirv = [b - a for a, b in zip(vecA, vecB)]
golden = [QS5(1), -QS5(Fr(1, 2), Fr(1, 2)), QS5(Fr(1, 2), Fr(1, 2)), QS5(-1)]
ratio_ok = all((dirv[x] * golden[0] - golden[x] * dirv[0]).iszero() for x in range(4)) and dirv[5].iszero() and dirv[4].iszero() and dirv[6].iszero()
slA = {y: sum((W7[y][x] * vecA[x] for x in range(7)), QS5(0)) - mA for y in (2, 4, 6)}
g12['golden_segment'] = {'f_A_eq_f_B': (mA - mB).iszero(), 'f_mid_eq': (fq(mid) - mA).iszero(), 'f_quarter_eq': (fq(quarter) - mA).iszero(),
                         'mid_support': [x for x in range(7) if not mid[x].iszero()], 'direction_is_golden_vector_on_0123': ratio_ok,
                         'm_at_1/phi': float(mA), 'm_formula_(s+1)/(2(s+2))': float((INVPHI + 1) / (2 * (INVPHI + 2))),
                         'slacks_of_A_at_2_4_6': {k: float(v) for k, v in slA.items()}, 'slack_2_and_6_exactly_zero': slA[2].iszero() and slA[6].iszero()}
ok12 &= ((mA - mB).iszero() and (fq(mid) - mA).iszero() and (fq(quarter) - mA).iszero() and ratio_ok
         and g12['golden_segment']['mid_support'] == [0, 1, 2, 3, 5] and slA[2].iszero() and slA[6].iszero() and slA[4].sign() > 0)
g12['all_ok'] = ok12
OUT['G-12'] = {k: v for k, v in g12.items() if k != 'points'}
OUT['G-12']['num_rational_points'] = len(grid1)
OUT['G-12']['points_summary'] = [(p['s'], p['num_global_minimisers'], p['types'], p['strict']) for p in g12['points']]
print('G-12 heptagon:', g12['heptagon'])
print('G-12 C5 pentagon vertex in kernel:', g12['C5_pentagon_vertex_in_kernel_exact'])
print('G-12 golden segment:', g12['golden_segment'])
print('G-12 ALL', ok12)

# ---------------------------------------------------------------------------------------------------- G-13
mp.mp.dps = 40
g13 = {}
ok13 = True
x0 = [1 / mp.sqrt(7)] * 7
Qb, _ = np.linalg.qr(np.column_stack([np.ones(7), np.eye(7)[:, :6]]))
basis = []
for j in range(1, 7):
    v = [mp.mpf(float(Qb[i, j])) for i in range(7)]
    for u in [x0] + basis:
        dd = sum(a * c for a, c in zip(v, u))
        v = [a - dd * c for a, c in zip(v, u)]
    nv = mp.sqrt(sum(a * a for a in v))
    basis.append([a / nv for a in v])
for s in (mp.mpf('0.5'), u1, mp.mpf('0.6'), mp.mpf(1)):
    Wf = [[(1 if a == b else (s if (a - b) % 7 in (1, 6) else 0)) for b in range(7)] for a in range(7)]

    def f(x):
        pp = [v * v for v in x]
        return sum(pp[i] * Wf[i][j] * pp[j] for i in range(7) for j in range(7))

    def curve(xi, tt):
        y = [a + tt * b for a, b in zip(x0, xi)]
        nr = mp.sqrt(sum(v * v for v in y))
        return [v / nr for v in y]

    h = mp.mpf('1e-12')
    H = np.zeros((6, 6))
    for i in range(6):
        for j in range(i, 6):
            xa = [a + b for a, b in zip(basis[i], basis[j])]
            xb = [a - b for a, b in zip(basis[i], basis[j])]
            qa = (f(curve(xa, h)) - 2 * f(curve(xa, 0)) + f(curve(xa, -h))) / h ** 2
            qb = (f(curve(xb, h)) - 2 * f(curve(xb, 0)) + f(curve(xb, -h))) / h ** 2
            H[i, j] = H[j, i] = float((qa - qb) / 4)
    evFR = np.sort(np.linalg.eigvalsh(H / 4))                       # Fisher-Rao = round / 4
    pred = np.sort([float(2 * (1 + 2 * s * mp.cos(2 * mp.pi * k / 7)) / 7) for k in range(1, 7)])
    g13['s=%.6f' % float(s)] = {'FR_eigs_FD': evFR.tolist(), 'pred_(2/7)(1+2s cos)': pred.tolist(), 'err': float(np.max(np.abs(evFR - pred))),
                                'negatives': int((evFR < -1e-9).sum())}
    ok13 &= g13['s=%.6f' % float(s)]['err'] < 1e-9
ok13 &= g13['s=0.600000']['negatives'] == 2 and g13['s=1.000000']['negatives'] == 2 and g13['s=0.500000']['negatives'] == 0
g13['value_at_3/5'] = g13['s=0.600000']['FR_eigs_FD'][0]
# sublevel disconnection at 3/5: the 7 global minimisers are isolated and strict (G-12 at s = 3/5)
pt35 = next(p for p in g12['points'] if p['s'] == '3/5')
g13['global_minimisers_at_3/5'] = pt35['num_global_minimisers']
g13['all_principal_blocks_nonsingular_at_3/5'] = pt35['singular_principal_blocks'] == 0
ok13 &= pt35['num_global_minimisers'] == 7 and pt35['strict'] and pt35['singular_principal_blocks'] == 0
g13['all_ok'] = ok13
OUT['G-13'] = g13
print('G-13', {k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk in ('err', 'negatives')}) for k, v in g13.items()})

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'geometry_adv_n1.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1, default=str)
print('wrote geometry_adv_n1.json')
