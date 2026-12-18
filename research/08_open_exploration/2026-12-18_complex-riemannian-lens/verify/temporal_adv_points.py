#!/usr/bin/env python3
"""Adversarial check of TMP-8, TMP-9, TMP-10, TMP-11, TMP-19, TMP-25 (temporal seat).

Data: original supports read from their sources (c1_exact_check.py lists S87/N87/S62/S65; W4_C1N3.md Appendices A/B
for B = S85 and N85 = S83); the derived supports (63-state saddle, S57g, 57-state basin) are REBUILT here by my own
active-set tracking and descent, then compared with the seat's lists.  Exact arithmetic: Fractions at rational s,
my own Q(sqrt5) / Q(sqrt2) / Q(alpha) number-field arithmetic at the algebraic junctions.  Inertia by exact symmetric
elimination (the seat used Bareiss leading minors); C1 recomputed from the W4_C1N3 section-1 definitions.
"""
import json
import re
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_adv_lib import (NF, NFE, psub, descend_monotone, states, adj_count, gram, runs_by_direction, inertia_exact, solve_exact,  # noqa
                              rank_exact, nullspace_exact, king_components_2d, slices, Wfloat, dWfloat, active_set,
                              kkt_float, c1_float, pinterp, pdivmod, ptrim, pmul, squarefree, sturm_count,
                              isolate_root, peval, pstr)

R = Path('/home/callard/shannon/research')
SEAT = R / '08_open_exploration/2026-12-18_complex-riemannian-lens/checks'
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


# ------------------------------------------------------------------------------------------- data
def grab(name, text):
    m = re.search(r'^%s = \[([0-9,\s]+)\]' % name, text, re.M)
    return [int(x) for x in m.group(1).replace('\n', ' ').split(',') if x.strip()]


src = (R / '08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py').read_text()
S87, N87, S62, S65 = (grab(k, src) for k in ('S87', 'N87', 'S62', 'S65'))
w4 = (R / '07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4/W4_C1N3.md').read_text()
lists = re.findall(r'`\[([0-9eE\.,\s\-]+)\]`', w4[w4.index('## Appendix A'):])
S85 = [int(x) for x in lists[0].split(',')]
S83 = [int(x) for x in lists[2].split(',')]
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
seat_rows = json.loads((SEAT / 'temporal_runs.json').read_text())['rows']
seat_S57g = json.loads((SEAT / 'temporal_golden_exact.json').read_text())['S57g']

X3 = states(3)
X2 = states(2)
PHI_INV = (5 ** 0.5 - 1) / 2


def seat_support(name_prefix, s):
    for r in seat_rows:
        if r['name'].startswith(name_prefix) and abs(r['s'] - s) < 1e-9:
            return sorted(r['support_list'])
    return None


# ------------------------------------------------------------------------------------------- exact tools
def exact_point(S, s, n):
    """exact KKT on support S at rational s: returns dict with m, p, min weight, min outside slack, inertia."""
    X = states(n)
    spow = [Fr(1), s, s * s, s ** 3, s ** 4]
    G = gram(S, X, spow)
    z = solve_exact(G, [Fr(1)] * len(S))
    tot = sum(z)
    m = 1 / tot
    p = {i: zi * m for i, zi in zip(S, z)}
    Sset = set(S)
    slacks = {}
    for y in range(7 ** n):
        if y in Sset:
            continue
        v = Fr(0)
        for x, px in p.items():
            a = adj_count(X[y], X[x])
            if a is not None:
                v += px * spow[a]
        slacks[y] = v - m
    inert = inertia_exact(G)
    return {'m': m, 'p': p, 'minw': min(p.values()), 'minslack': min(slacks.values()) if slacks else None,
            'slacks': slacks, 'inertia': inert}


def c1_exact(p, s, n):
    X = states(n)
    S = list(p)
    spow = [Fr(1), s, s * s, s ** 3]
    m = Fr(0)
    pair = []
    for x in S:
        for y in S:
            a = adj_count(X[x], X[y])
            if a is not None:
                w = spow[a]
                m += p[x] * p[y] * w
                pair.append((x, y, w, a))
    h = {x: Fr(0) for x in S}
    for x, y, w, a in pair:
        h[x] += p[y] * w * a
    h = {x: v / m for x, v in h.items()}
    E = sum(p[x] * h[x] for x in S)
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in S)
    Vr = Fr(0)
    for x, y, w, a in pair:
        q = p[x] * p[y] * w / m
        r = a - h[x] - h[y] + E
        Vr += q * r * r
    return 2 * Vh + E - Vr, m


def runs_str(S, n):
    return {d: dict(v) for d, v in runs_by_direction(S, n).items()}


SIGMA = {2: 1.0, 3: 2 ** -0.5, 4: PHI_INV, 5: 3 ** -0.5, 6: 1 / (2 * np.cos(np.pi / 7)), 7: 0.0}


def ladder_ok(S, n, s):
    """every run of length k in 2..6 has s < sigma_k, and no full fibre if s >= u1"""
    h = runs_by_direction(S, n)
    for d, hist in h.items():
        for L in hist:
            if L == 7:
                return False
            if L >= 2 and not (float(s) < SIGMA[L]):
                return False
    return True


# ------------------------------------------------------------------------------------------- 1. tracking
say('=== 1. rebuild the derived supports by my own tracking')
W06 = Wfloat(0.6, 3)
pp = np.zeros(343)
pp[S87] = np.array(N87, dtype=float) / sum(N87)
pk, mk = kkt_float(W06, S87)
check('p* = S87/N87 is the KKT point of its support at 3/5 (float)', np.abs(pk - pp).max() < 1e-15 and sum(N87) == 623985576)


def track_up(S, s_from, s_to, step):
    s = s_from
    while s < s_to - 1e-13:
        s = min(s_to, s + step)
        r = active_set(Wfloat(s, 3), S)
        S = r[2]
    return S


S63_a = track_up(tuple(S87), 0.6, 34 / 55, 0.0005)
S63_b = track_up(tuple(S87), 0.6, 0.6185, 0.0005)
say('   p* tracked by active set (no second-order check) to 34/55: |S| = %d; to 0.6185: |S| = %d' % (len(S63_a), len(S63_b)))
check('63-state KKT point at 34/55 and 0.6185 reproduced; equals the seat\'s support lists',
      len(S63_a) == 63 and sorted(S63_a) == seat_support('63-state KKT point at s=34/55', 34 / 55)
      and sorted(S63_b) == seat_support('63-state KKT point at s=0.6185', 0.6185))


def descend_from(s, S, rng, ntries=60):
    """monotone primal active-set descent (temporal_adv_lib.descend_monotone) from the KKT saddle on S."""
    W = Wfloat(s, 3)
    p, m = kkt_float(W, S)
    found = {}
    for _ in range(ntries):
        r = descend_monotone(W, p, rng)
        if r is None:
            continue
        q, mq, Sq = r
        idx = np.array(Sq)
        if np.linalg.eigvalsh(W[np.ix_(idx, idx)])[0] > 1e-12:
            found[Sq] = mq
    return sorted((mq, S_) for S_, mq in found.items())


rng = np.random.default_rng(5)
mins = descend_from(34 / 55, S63_a, rng)
say('   descent from the 63-state saddle at 34/55: %d distinct strict local minima reached; m (|S|):' % len(mins))
RES['descent_cluster_34_55'] = [(m, len(S_), sorted(S_) == sorted(seat_S57g), set(S_) <= set(S87)) for m, S_ in mins]
for m, S_ in mins[:8]:
    say('      %.15f (%d)%s' % (m, len(S_), '  <- S57g (seat)' if sorted(S_) == sorted(seat_S57g) else ''))
S57g = sorted(mins[0][1])
check('TMP-10 lowest minimum reached by descent from the saddle at 34/55 is the seat\'s S57g', S57g == sorted(seat_S57g),
      '|S| = %d, m = %.15f' % (len(S57g), mins[0][0]))
check('TMP-10 S57g is a subset of S87 and of the 63-state support', set(S57g) <= set(S87) and set(S57g) <= set(S63_a))


# 57-state basin from S62 (golden_check path: steps 0.0025 from 0.6 to 0.6175)
S = tuple(S62)
for s in np.arange(0.6, 0.61751, 0.0025):
    S = active_set(Wfloat(s, 3), S)[2]
Sbasin = sorted(S)
check('57-state C1<0 basin rebuilt from S62 (steps 0.0025 to 0.6175) equals the seat\'s list',
      len(Sbasin) == 57 and Sbasin == seat_support('57-state C1<0 basin', 0.6175))

# ------------------------------------------------------------------------------------------- 2. exact checks
say('')
say('=== 2. exact KKT / inertia / runs at the named points (Fractions)')
pts = []
S21 = sorted(S20 + [48])
S16 = sorted(set(S20) - {16, 17, 23, 24})
for s in (Fr(139, 250), Fr(14, 25)):
    pts.append(('S21 (n=2)', 2, s, S21))
for s in (Fr(1409, 2500), Fr(29, 50), Fr(3, 5)):
    pts.append(('S20 (n=2)', 2, s, S20))
for s in (Fr(31, 50), Fr(16, 25), Fr(263, 400), Fr(13, 20), Fr(33, 50)):
    pts.append(('S16 (n=2)', 2, s, S16))
S14 = seat_support('n=2 best of 768 starts', 0.67)
S13 = seat_support('n=2 best of 768 starts', 0.7)
pts.append(('S14 (n=2)', 2, Fr(67, 100), S14))
for s in (Fr(7, 10), Fr(3, 4), Fr(4, 5), Fr(17, 20), Fr(9, 10), Fr(19, 20), Fr(99, 100)):
    pts.append(('S13 (n=2)', 2, s, S13))
for nm, S_ in (('p* S87', S87), ('B S85', S85), ('N85 S83', S83), ('S62', S62), ('S65', S65)):
    pts.append((nm, 3, Fr(3, 5), sorted(S_)))
pts.append(('57-state basin', 3, Fr(247, 400), Sbasin))
for nm, s in (("p*'s branch", Fr(29, 50)), ("p*'s branch", Fr(57, 100)), ("p*'s branch", Fr(14, 25))):
    pts.append((nm, 3, s, seat_support("p*'s branch at %d/%d" % (s.numerator, s.denominator), float(s))))
for s in (Fr(247, 400), Fr(309, 500)):
    pts.append(("p*'s branch (S87)", 3, s, sorted(S87)))
for s in (Fr(1237, 2000), Fr(34, 55)):
    pts.append(('63-state KKT point', 3, s, sorted(S63_a)))
    pts.append(('S57g', 3, s, S57g))

recorded = {}
for r in seat_rows:
    recorded.setdefault((r['n'], round(r['s'], 6), len(r['support_list'])), r)

n_strict = n_viol = 0
table = []
for nm, n, s, S_ in pts:
    t0 = time.time()
    e = exact_point(S_, s, n)
    npos, nneg, nz = e['inertia']
    strict = e['minw'] > 0 and e['minslack'] > 0 and nneg == 0 and nz == 0
    lad = ladder_ok(S_, n, s)
    rec = recorded.get((n, round(float(s), 6), len(S_)))
    c1 = None
    if n == 3:
        p = np.zeros(343)
        for i, v in e['p'].items():
            p[i] = float(v)
        c1 = c1_float(p, Wfloat(float(s), 3), 3)
    row = {'name': nm, 'n': n, 's': str(s), 'size': len(S_), 'm': float(e['m']), 'min_weight': float(e['minw']),
           'min_slack': float(e['minslack']), 'inertia': [npos, nneg, nz], 'strict': strict, 'ladder_ok': lad,
           'runs': runs_str(S_, n), 'C1': c1}
    if rec is not None:
        row['seat_m'] = rec['m']
        row['seat_runs'] = rec['runs_by_direction']
        row['m_match'] = abs(rec['m'] - float(e['m'])) < 1e-12
        row['runs_match'] = {int(d): {int(k): v for k, v in h.items()} for d, h in rec['runs_by_direction'].items()} == row['runs']
        if 'C1' in rec and c1 is not None:
            row['C1_match'] = abs(rec['C1'] - c1) < 1e-10
        if 'exact_negative_pivots' in rec:
            row['negpiv_match'] = rec['exact_negative_pivots'] == nneg
    table.append(row)
    if nm != '63-state KKT point':
        n_strict += strict
        n_viol += strict and not lad
    say('   %-20s n=%d s=%-9s |S|=%3d m=%.12f minw=%+.2e minslack=%+.2e inertia(+,-,0)=%s strict=%s ladder=%s %s%s'
        % (nm, n, s, len(S_), float(e['m']), float(e['minw']), float(e['minslack']), (npos, nneg, nz), strict, lad,
           '' if c1 is None else 'C1=%.9f ' % c1,
           '' if rec is None else 'seat-match m:%s runs:%s%s%s' % (row['m_match'], row['runs_match'],
                                                                     ' C1:%s' % row.get('C1_match') if 'C1_match' in row else '',
                                                                     ' negpiv:%s' % row.get('negpiv_match') if 'negpiv_match' in row else '')))
RES['named_points'] = table
named = [r for r in table if r['name'] != '63-state KKT point']
check('TMP-8 %d named points: all strict local minimisers (exact KKT, weights > 0, slacks > 0, W_SS PD exactly) and '
      '0 ladder violations' % len(named), n_strict == len(named) and n_viol == 0, 'strict %d / %d' % (n_strict, len(named)))
check('TMP-8 m, run histograms (and C1, negative-pivot counts where recorded) agree with the seat\'s table',
      all(r.get('m_match', True) and r.get('runs_match', True) and r.get('C1_match', True) and r.get('negpiv_match', True)
          for r in table))
pst = next(r for r in table if r['name'] == 'p* S87')
check('TMP-8 p* run histogram per direction 1:37 2:9 3:8 4:2', all(h == {1: 37, 2: 9, 3: 8, 4: 2} for h in pst['runs'].values()))
sad = [r for r in table if r['name'] == '63-state KKT point']
check('TMP-9 63-state KKT point at 34/55 and 0.6185: exact KKT (weights > 0, slacks > 0) with exactly 6 negative '
      'eigenvalues of W_SS (exact inertia), runs 1:37 2:9 4:2 per direction',
      all(r['min_weight'] > 0 and r['min_slack'] > 0 and r['inertia'][1] == 6 and r['inertia'][2] == 0 and
          all(h == {1: 37, 2: 9, 4: 2} for h in r['runs'].values()) for r in sad))

# golden 4-runs of the saddle: one negative direction per run (exact: W restricted to each 4-run is T_4 with one
# negative eigenvalue at s > 1/phi, and the six runs are disjoint principal blocks)
def four_runs(S, n=3):
    X = states(n)
    Sx = set(X[i] for i in S)
    out = []
    for d in range(n):
        fib = {}
        for x in Sx:
            fib.setdefault(x[:d] + x[d + 1:], set()).add(x[d])
        for key, vals in fib.items():
            for v in vals:
                if (v - 1) % 7 not in vals and all((v + j) % 7 in vals for j in range(4)) and (v + 4) % 7 not in vals:
                    out.append([index_of_tuple(key[:d] + ((v + j) % 7,) + key[d:]) for j in range(4)])
    return out


def index_of_tuple(x):
    return 49 * x[0] + 7 * x[1] + x[2]


fr63 = four_runs(S63_a)
dirs63 = sorted(next(d for d in range(3) if len({X3[i][d] for i in run}) == 4) for run in fr63)
check('TMP-9 the 63-state support contains exactly six 4-runs (2 per direction); they overlap (union of %d states)'
      % len(set(sum(fr63, []))), len(fr63) == 6 and dirs63 == [0, 0, 1, 1, 2, 2])

# S57g at 34/55: exact m, C1 sign, gap to saddle
s = Fr(34, 55)
eg = exact_point(S57g, s, 3)
es = exact_point(sorted(S63_a), s, 3)
c1g, mg = c1_exact(eg['p'], s, 3)
geo_m = Fr(5507513210011, 191586074692955)
check('TMP-10 S57g at 34/55: exact KKT, weights > 0, all outside slacks > 0, W_SS PD (exact inertia), '
      'm = %s = %.12f equals the geometry seat\'s 5507513210011/191586074692955' % (eg['m'], float(eg['m'])),
      eg['minw'] > 0 and eg['minslack'] > 0 and eg['inertia'] == (57, 0, 0) and eg['m'] == geo_m == mg)
check('TMP-10 C1(S57g, 34/55) exact = %.12f > 0; saddle m - S57g m = %.4e' % (float(c1g), float(es['m'] - eg['m'])),
      c1g > 0 and abs(float(c1g) - 0.283967668179) < 1e-11 and abs(float(es['m'] - eg['m']) - 1.93e-7) < 0.01e-7)
RES['S57g_34_55'] = {'m': str(eg['m']), 'C1': float(c1g), 'saddle_m': str(es['m'])}
say('   [%.0fs]' % (time.time() - T0))

# ------------------------------------------------------------------------------------------- 3. exact at 1/phi
say('')
say('=== 3. exact analysis at s = 1/phi in Q(sqrt5) (generator t = 1/phi, t^2 + t - 1 = 0)')
K = NF([Fr(-1), Fr(1), Fr(1)], PHI_INV, 'Q5')
t = K.t
tp = [K.one, t, t * t, t * t * t, t * t * t * t]
sq5 = 2 * t + 1


def kkt_nf(S, tpow):
    G = gram(S, X3, tpow)
    z = solve_exact(G, [tpow[0]] * len(S))
    tot = sum(z[1:], z[0])
    m = tot.inv()
    p = {i: zi * m for i, zi in zip(S, z)}
    return p, m


def slacks_nf(p, m, tpow, excl):
    out = {}
    for y in range(343):
        if y in excl:
            continue
        v = tpow[0] * 0
        for x, px in p.items():
            a = adj_count(X3[y], X3[x])
            if a is not None:
                v = v + px * tpow[a]
        out[y] = v - m
    return out


pg, mg5 = kkt_nf(S57g, tp)
slg = slacks_nf(pg, mg5, tp, set(S57g))
zero = sorted(y for y, v in slg.items() if v.is_zero())
negs = [y for y, v in slg.items() if not v.is_zero() and v.sign() < 0]
drop = sorted(set(S87) - set(S57g))
target_m = (165 - 4 * sq5) / 5429
check('TMP-11 S57g KKT at 1/phi: all 57 weights > 0 (exact sign)', all(v.sign() > 0 for v in pg.values()))
check('TMP-11 zero slack exactly on the 30 states of S87 \\ S57g plus %d further states; no negative slack'
      % (len(zero) - len(drop)), set(drop) <= set(zero) and len(drop) == 30 and len(zero) == 36 and not negs,
      'extra tight: %s' % [X3[y] for y in zero if y not in drop])
check('TMP-11 m(1/phi) = (165 - 4 sqrt5)/5429 exactly', mg5 == target_m, 'm = %s' % mg5)
in57 = inertia_exact(gram(S57g, X3, tp))
check('TMP-16 (1/phi junction) W_S57g(1/phi) is positive definite (exact inertia %s), so S_after has no singular block'
      % (in57,), in57 == (57, 0, 0))

# W_S87 at 1/phi: rank and null space
t1 = time.time()
G87 = gram(sorted(S87), X3, tp)
ns = nullspace_exact(G87)
rk = 87 - len(ns)
S87s = sorted(S87)
supp_null = sorted(set(S87s[i] for v in ns for i in range(87) if not v[i].is_zero()))
fr87 = four_runs(S87s)
gold_states = sorted(set(sum(fr87, [])))
free87 = nullspace_exact.last_free
check('TMP-11 W_S87(1/phi) has rank 81 exactly; its null space is supported on the union of the six 4-runs of p* '
      '(%d states; the runs overlap), each null vector sums to 0' % len(gold_states), rk == 81 and set(supp_null) <= set(gold_states) and len(fr87) == 6
      and all(sum(v[1:], v[0]).is_zero() for v in ns), '[%.0fs]' % (time.time() - t1))
# golden vector on each run is an exact null vector
okg = True
for run in fr87:
    g = {run[0]: K.one, run[1]: -(t + 1), run[2]: (t + 1), run[3]: -K.one}
    for y in S87s:
        v = K.zero
        for x, gx in g.items():
            a = adj_count(X3[y], X3[x])
            if a is not None:
                v = v + gx * tp[a]
        okg &= v.is_zero()
gvecs = []
for run in fr87:
    gv = [K.zero] * 87
    for j_, val in zip(run, (K.one, -(t + 1), (t + 1), -K.one)):
        gv[S87s.index(j_)] = val
    gvecs.append(gv)
check('TMP-11 on each of the six 4-runs (1,-phi,phi,-1) is an exact null vector of W_S87(1/phi); the six are linearly '
      'independent, so they span the kernel', okg and rank_exact(gvecs) == 6)

# every KKT solution on S87 at 1/phi vanishes on the 24 non-golden dropped states
nongold = sorted(set(drop) - set(gold_states))
aug = [row + [K.one] for row in G87]
# particular solution: solve on S87 minus one state per run (null directions removed) after checking consistency
keep = [i for i in range(87) if i not in free87]   # complement of the RREF free columns: nonsingular block
Gk = [[G87[i][j] for j in keep] for i in keep]
zk = solve_exact(Gk, [K.one] * len(keep))
x = [K.zero] * 87
for a_, i in enumerate(keep):
    x[i] = zk[a_]
resid = [sum((G87[i][j] * x[j] for j in range(87)), K.zero) - 1 for i in range(87)]
consistent = all(r_.is_zero() for r_ in resid)
tot = sum(x[1:], x[0])
m87 = tot.inv()
p0part = {S87s[i]: x[i] * m87 for i in range(87)}
vanish = all(p0part[y].is_zero() for y in nongold) and all(all(v[S87s.index(y)].is_zero() for v in ns) for y in nongold)
check('TMP-11 W_S87 p = m 1 is consistent at 1/phi with m = (165-4sqrt5)/5429; every solution vanishes on the 24 '
      'dropped states not on golden runs (particular solution 0 there, null space 0 there)',
      consistent and m87 == target_m and vanish and len(nongold) == 24)
# the 24 states = 2x2 blocks of p*'s 8-cell pinwheel slice components with det (s-1)^4 (s+1)^4 (s^4+2s^2-1)^2


def comp_det_poly(cells):
    k = len(cells)
    xs = list(range(2 * k + 2))
    vals = []
    for xv in xs:
        sp = [Fr(1), Fr(xv), Fr(xv * xv)]
        M = [[Fr(0) if adj_count(a, b) is None else sp[adj_count(a, b)] for b in cells] for a in cells]
        # determinant by elimination
        det = Fr(1)
        A = [list(r_) for r_ in M]
        for c in range(k):
            pr = next((r_ for r_ in range(c, k) if A[r_][c] != 0), None)
            if pr is None:
                det = Fr(0)
                break
            if pr != c:
                A[c], A[pr] = A[pr], A[c]
                det = -det
            det *= A[c][c]
            for r_ in range(c + 1, k):
                if A[r_][c] != 0:
                    f = A[r_][c] / A[c][c]
                    A[r_] = [u - f * w for u, w in zip(A[r_], A[c])]
        vals.append(det)
    return pinterp(xs, vals)


pin_target = ptrim(pmul(pmul(pmul([Fr(-1), Fr(1)], [Fr(-1), Fr(1)]), pmul([Fr(-1), Fr(1)], [Fr(-1), Fr(1)])),
                        pmul(pmul(pmul([Fr(1), Fr(1)], [Fr(1), Fr(1)]), pmul([Fr(1), Fr(1)], [Fr(1), Fr(1)])),
                             pmul([Fr(-1), 0, Fr(2), 0, Fr(1)], [Fr(-1), 0, Fr(2), 0, Fr(1)]))))
blocks = []
npin = 0
for (d, v, cells) in slices(S87s, 3):
    for comp in king_components_2d(cells):
        if len(comp) != 8:
            continue
        if ptrim(comp_det_poly(comp)) != pin_target:
            continue
        npin += 1
        cs = set(comp)
        # the 2x2 block: cells with 3 other block cells among rook/diag neighbours
        for (a, b) in comp:
            if {((a + 1) % 7, b), (a, (b + 1) % 7), ((a + 1) % 7, (b + 1) % 7)} <= cs:
                for (aa, bb) in ((a, b), ((a + 1) % 7, b), (a, (b + 1) % 7), ((a + 1) % 7, (b + 1) % 7)):
                    full = (aa, bb)
                    full = full[:d] + (v,) + full[d:]
                    blocks.append(index_of_tuple(full))
check('TMP-11 p* has exactly six 8-cell slice components with det (s-1)^4(s+1)^4(s^4+2s^2-1)^2; their 2x2 blocks are '
      'exactly the 24 dropped non-golden states', npin == 6 and sorted(set(blocks)) == nongold)

# one-sided slopes at 1/phi: right = S57g point, left = limit of the S87 branch (first-order perturbation, exact)
dpow = [K.zero, K.one, 2 * t, 3 * t * t, 4 * t * t * t]   # d/ds s^a = a s^(a-1)


def quad_dW(p):
    v = K.zero
    items = list(p.items())
    for x, px in items:
        if px.is_zero():
            continue
        for y, py in items:
            if py.is_zero():
                continue
            a = adj_count(X3[x], X3[y])
            if a:
                v = v + px * py * dpow[a]
    return v


right = quad_dW(pg)
# left: p0 = m (x_p + U c), (U^T W1 U) c = -U^T W1 x_p
W1 = [[(dpow[adj_count(X3[a], X3[b])] if adj_count(X3[a], X3[b]) is not None else K.zero) for b in S87s] for a in S87s]
U = ns


def mv(Mx, v):
    return [sum((Mx[i][j] * v[j] for j in range(len(v)) if not Mx[i][j].is_zero()), K.zero) for i in range(len(Mx))]


W1U = [mv(W1, u) for u in U]
W1x = mv(W1, x)
A6 = [[sum((U[i][k_] * W1U[j][k_] for k_ in range(87)), K.zero) for j in range(len(U))] for i in range(len(U))]
b6 = [-sum((U[i][k_] * W1x[k_] for k_ in range(87)), K.zero) for i in range(len(U))]
cvec = solve_exact(A6, b6)
z0 = [x[k_] + sum((cvec[i] * U[i][k_] for i in range(len(U))), K.zero) for k_ in range(87)]
p0 = {S87s[k_]: z0[k_] * m87 for k_ in range(87)}
left = quad_dW(p0)
diff_null = [p0[y] - pg.get(y, K.zero) for y in S87s]
# is p0 - pg in the null space?  (W_S87 (p0 - pg) = 0)
in_null = all(v.is_zero() for v in mv(G87, diff_null))
check('TMP-11 one-sided slopes at 1/phi: left (limit of the S87 branch, exact first-order perturbation) = %.7f, '
      'right (S57g) = %.7f; concave kink; p0 - p_S57g lies in ker W_S87' % (float(left), float(right)),
      abs(float(left) - 0.0155213) < 5e-7 and abs(float(right) - 0.0142128) < 5e-7 and (left - right).sign() > 0
      and in_null and all(p0[y].is_zero() for y in nongold))
RES['slopes_1_phi'] = {'left': float(left), 'right': float(right), 'left_exact': str(left.c), 'right_exact': str(right.c)}
pl_, pr_ = np.zeros(343), np.zeros(343)
for k_, v_ in p0.items():
    pl_[k_] = float(v_)
for k_, v_ in pg.items():
    pr_[k_] = float(v_)
pl_[np.abs(pl_) < 1e-15] = 0.0
Wphi = Wfloat(PHI_INV, 3)
c1l, c1r = c1_float(pl_, Wphi, 3), c1_float(pr_, Wphi, 3)
check('TMP-17 C1 at the 1/phi limit points: %.4f (p*\'s branch) -> %.4f (S57g); claimed 0.3450 -> 0.2839' % (c1l, c1r),
      abs(c1l - 0.3450) < 5e-4 and abs(c1r - 0.2839) < 5e-4)
RES['C1_1_phi'] = [c1l, c1r]
say('   [%.0fs]' % (time.time() - T0))

# ------------------------------------------------------------------------------------------- 4. TMP-25 chains
say('')
say('=== 4. TMP-25: the degenerate chains (exact)')


def chain_det(couplings):
    """det of the tridiagonal chain with off-diagonals s (rook, code 1) or s^2 (diagonal, code 2)."""
    polys = [[Fr(0), Fr(1)] if c == 1 else [Fr(0), Fr(0), Fr(1)] for c in couplings]
    Dm2, Dm1 = [Fr(1)], [Fr(1)]
    for b in polys:
        Dj = psub(Dm1, pmul(pmul(b, b), Dm2))
        Dm2, Dm1 = Dm1, Dj
    return ptrim(Dm1)


d3 = chain_det([1, 2, 1])
check('TMP-25 chain (s, s^2, s): det = 1 - 2 s^2 exactly', d3 == [Fr(1), Fr(0), Fr(-2)], str(d3))
g6 = [Fr(1), Fr(-1), Fr(-1), Fr(1), Fr(-1)]        # g(s) = 1 - s - s^2 + s^3 - s^4
gm6 = [Fr(1), Fr(1), Fr(-1), Fr(-1), Fr(-1)]       # g(-s)
d5 = chain_det([1, 2, 1, 2, 1])
check('TMP-25 chain (s, s^2, s, s^2, s): det = g(s) g(-s), g = 1 - s - s^2 + s^3 - s^4', d5 == ptrim(pmul(g6, gm6)))


def chain_null(Kf, couplings):
    tt = Kf.t
    k = len(couplings) + 1
    Mx = [[Kf.zero] * k for _ in range(k)]
    for i in range(k):
        Mx[i][i] = Kf.one
    for j, c in enumerate(couplings):
        Mx[j][j + 1] = Mx[j + 1][j] = tt if c == 1 else tt * tt
    return nullspace_exact(Mx)


K2 = NF([Fr(-1, 2), Fr(0), Fr(1)], 2 ** -0.5, 'Q2')                 # t = 1/sqrt2
Ka = NF([Fr(-1), Fr(1), Fr(1), Fr(-1), Fr(1)], 0.66099253189012, 'Qa')  # t^4 - t^3 + t^2 + t - 1 = 0
for Kf, cp, nm in ((K, [1, 1, 1], 'golden 4-run at 1/phi'), (K2, [1, 2, 1], '2-domino staircase at 1/sqrt2'),
                   (Ka, [1, 2, 1, 2, 1], '3-domino staircase at alpha')):
    nsv = chain_null(Kf, cp)
    v = nsv[0]
    ssum = sum(v[1:], v[0])
    say('   %-32s nullity %d, null vector %s, sum exactly zero: %s' % (nm, len(nsv), [float(u) for u in v], ssum.is_zero()))
    check('TMP-25 %s: one-dimensional kernel with zero-sum null vector' % nm, len(nsv) == 1 and ssum.is_zero())
v2 = chain_null(K2, [1, 2, 1])[0]
ratio = [u / v2[0] for u in v2]
sqrt2 = 2 * K2.t
check('TMP-25 2-domino null vector is proportional to (-1, sqrt2, -sqrt2, 1)',
      ratio[1] == -sqrt2 and ratio[2] == sqrt2 and ratio[3] == -1)
# axis 3-run at 1/sqrt2 and 5-run at 1/sqrt3: nonzero null sums (cannot pin)
K3 = NF([Fr(-1, 3), Fr(0), Fr(1)], 3 ** -0.5, 'Q3')
n3 = chain_null(K2, [1, 1])[0]
n5 = chain_null(K3, [1, 1, 1, 1])[0]
check('TMP-25 axis 3-run at 1/sqrt2 and axis 5-run at 1/sqrt3 have nonzero null sums (odd runs cannot pin)',
      not sum(n3[1:], n3[0]).is_zero() and not sum(n5[1:], n5[0]).is_zero())
# the minimal polynomial check: alpha root of s^4 - s^3 + s^2 + s - 1 and g(alpha) = 0
check('TMP-25 alpha = 0.660992531890 is a root of g and of s^4 - s^3 + s^2 + s - 1 (g = -(that quartic))',
      ptrim([-c for c in g6]) == [Fr(-1), Fr(1), Fr(1), Fr(-1), Fr(1)])

# ------------------------------------------------------------------------------------------- 5. TMP-19 slices
say('')
say('=== 5. TMP-19: 2D slice thresholds (king components on the torus); exact det polynomial + numeric bisection')


def comp_threshold_numeric(cells):
    k = len(cells)
    A = np.zeros((k, k))
    D2 = np.zeros((k, k))
    for i, a in enumerate(cells):
        for j, b in enumerate(cells):
            c = adj_count(a, b)
            if c == 1:
                A[i, j] = 1
            elif c == 2:
                D2[i, j] = 1
    lo, hi = 0.0, 1.0

    def lam(s):
        return np.linalg.eigvalsh(np.eye(k) + s * A + s * s * D2)[0]
    if lam(hi) > 1e-13:
        return None
    for _ in range(80):
        mid = (lo + hi) / 2
        if lam(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def comp_threshold_exact(cells):
    P = comp_det_poly(cells)
    sq = squarefree(P)
    # smallest root in (0, 1]
    if sturm_count(sq, Fr(0), Fr(1)) == 0:
        return None, None
    lo, hi = Fr(0), Fr(1)
    for _ in range(60):
        mid = (lo + hi) / 2
        if sturm_count(sq, Fr(0), mid) >= 1:
            hi = mid
        else:
            lo = mid
    return float((lo + hi) / 2), sq


def slice_profile(S, n=3):
    th = []
    if n == 2:
        cells_sets = [(None, None, [X2[i] for i in S])]
    else:
        cells_sets = slices(S, 3)
    for (d, v, cells) in cells_sets:
        for comp in king_components_2d(cells):
            if len(comp) < 2:
                continue
            tn = comp_threshold_numeric(comp)
            te = None
            if len(comp) <= 10:
                te, _ = comp_threshold_exact(comp)
                if (tn is None) != (te is None) or (tn is not None and abs(tn - te) > (1e-6 if te > 0.999 else 1e-11)):
                    raise AssertionError('threshold mismatch %s %s %s' % (comp, tn, te))
            th.append((tn if tn is not None else 9.0, len(comp), d, v))
    th.sort()
    return th


def hist(th):
    out = {}
    for v, sz, d, val in th:
        key = round(v, 6)
        out[key] = out.get(key, 0) + 1
    return out


prof = {}
for nm, S_ in (('p*', S87), ('B', S85), ('N85', S83), ('S65', S65), ('S62', S62), ('57-state basin', Sbasin),
               ('S57g', S57g), ("p*'s branch 29/50", seat_support("p*'s branch at 29/50", 0.58)),
               ("p*'s branch 57/100", seat_support("p*'s branch at 57/100", 0.57)),
               ("p*'s branch 14/25", seat_support("p*'s branch at 14/25", 0.56))):
    th = slice_profile(sorted(S_))
    prof[nm] = th
    h = hist(th)
    say('   %-20s binding %.10f (component size %d) | histogram (value: count, below 1): %s'
        % (nm, th[0][0], th[0][1], {k: v for k, v in sorted(h.items()) if k < 0.999999}))
th20 = slice_profile(S20, n=2)
say('   %-20s binding %.10f (component size %d) | %s' % ('n=2 S20', th20[0][0], th20[0][1], hist(th20)))
RES['slices'] = {k: [list(x) for x in v[:8]] for k, v in prof.items()}
a_ = 0.660992531890120
r2 = 2 ** -0.5
pin = (2 ** 0.5 - 1) ** 0.5
ok = all(abs(prof[k][0][0] - PHI_INV) < 1e-12 for k in ('p*', 'B', 'N85', 'S65', "p*'s branch 29/50"))
ok_p = not any(0.6 < v < PHI_INV - 1e-12 for v, *_ in prof['p*'])
hp = hist(prof['p*'])
next_ok = hp.get(round(PHI_INV, 6)) == 6 and hp.get(round(pin, 6)) == 6 and hp.get(round(a_, 6)) == 6
check('TMP-19 p*, B, N85, S65 and p*\'s branch at 29/50 bind at 1/phi; p* has no component threshold in (3/5, 1/phi); '
      'p*\'s next thresholds sqrt(sqrt2-1) (6 components) and alpha (6)', ok and ok_p and next_ok, str(sorted(hp.items())[:5]))
s62 = prof['S62'][0][0]
check('TMP-19 S62 binds at 0.667115 (root of s^6 - s^4 - 2s^2 + 1) and has no 4-run',
      abs(s62 - 0.667114583795) < 1e-11 and abs(s62 ** 6 - s62 ** 4 - 2 * s62 ** 2 + 1) < 1e-12
      and all(4 not in h for h in runs_by_direction(S62, 3).values()))
check('TMP-19 57-state basin binds at 0.693205; S57g binds at alpha; n=2 S20 binds at sqrt(sqrt2-1) = 0.643594',
      abs(prof['57-state basin'][0][0] - 0.693205464624) < 1e-11 and abs(prof['S57g'][0][0] - a_) < 1e-11
      and abs(th20[0][0] - pin) < 1e-12)
b1425 = prof["p*'s branch 14/25"][0]
check('TMP-19 p*\'s branch at 14/25 binds at 0.569385 (component size %d)' % b1425[1], abs(b1425[0] - 0.5693848806) < 1e-9)
# degree of the binding number at 14/25: squarefree det of its component, irreducible factor containing the root
for (d, v, cells) in slices(seat_support("p*'s branch at 14/25", 0.56), 3):
    for comp in king_components_2d(cells):
        if len(comp) == b1425[1]:
            tn = comp_threshold_numeric(comp)
            if tn is not None and abs(tn - b1425[0]) < 1e-12:
                P = comp_det_poly(comp)
                import sympy as sp  # only for the factorisation of an integer polynomial
                xs = sp.Symbol('s')
                Pz = sp.Poly(sum(sp.Rational(c.numerator, c.denominator) * xs ** i for i, c in enumerate(P)), xs)
                facs = sp.factor_list(Pz)[1]
                deg = [f.degree() for f, e in facs if abs(float(f.as_expr().subs(xs, b1425[0]))) < 1e-6]
                say('   14/25 binding component: det degree %d, irreducible factor through the root has degree %s'
                    % (Pz.degree(), deg))
                check('TMP-19 the 14/25 binding threshold has minimal polynomial of degree 28', deg == [28])
                break
        else:
            continue
        break

say('')
say('ALL PASS' if not FAIL else 'FAILURES: %s' % FAIL)
say('total time %.0fs' % (time.time() - T0))
(HERE / 'temporal_adv_points.out.txt').write_text('\n'.join(OUT) + '\n')
(HERE / 'temporal_adv_points.json').write_text(json.dumps(RES, indent=1, default=str) + '\n')
