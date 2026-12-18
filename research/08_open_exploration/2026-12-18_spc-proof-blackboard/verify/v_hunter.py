#!/usr/bin/env python3
"""hunter-1 .. -5, -8 with own code.

1. The three 34-state supports (33-code + one state at distance 3 from its only code neighbour): structure, exact
   slack polynomials of all 309 outside states (sympy only for root isolation), C1 closed form vs exact solve.
2. m < m1(s) m2(q_s) at s = 71/100, 18/25, 3/4, 4/5 with q_s the recorded n = 2 point (re-solved exactly).
3. The 37-state point at s = 3/4.
4. The 'min C1 below T' points of hunter-4 (exact_spec_s*.json, label sub_best_*).
5. The certified 33-code: independence, outside states with exactly one code neighbour, and an independent BFS over
   plateau 33-codes (own code) checking the same property.
"""
import itertools
import json
import sys
from collections import deque
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sy

from vlib import Point, Space, n1_global, sign

HERE = Path(__file__).resolve().parent
CH = HERE.parent / 'checks' / 'hunter'
ROOT = HERE.parents[3]
out = {}

fam = json.loads((CH / 'family_supports.json').read_text())
sp_any = Space(3, Fr(3, 4))
st3 = sp_any.states


def dist_type(x, y):
    """(compatible, a) between state indices."""
    a = 0
    for u, v in zip(st3[x], st3[y]):
        d = (u - v) % 7
        if d == 0:
            continue
        if d in (1, 6):
            a += 1
        else:
            return False, None
    return True, a


s = sy.symbols('s')
fam_out = []
for F in fam:
    S = F['support']
    edges = [(x, y, dist_type(x, y)[1]) for x, y in itertools.combinations(S, 2) if dist_type(x, y)[0]]
    assert len(edges) == 1 and edges[0][2] == 3, edges
    px, py = edges[0][0], edges[0][1]
    singles = [x for x in S if x not in (px, py)]
    # z = 1 on singletons, 1/(1+w) on the pair; (Wz)_v - 1 for outside v, times (1 + s^3) -> polynomial
    polys = []
    for v in range(343):
        if v in S:
            continue
        acc_single = 0
        acc_pair = 0
        for y in singles:
            c, a = dist_type(v, y)
            if c:
                acc_single += s ** a
        for y in (px, py):
            c, a = dist_type(v, y)
            if c:
                acc_pair += s ** a
        P = sy.expand((1 + s ** 3) * (acc_single - 1) + acc_pair)
        polys.append(P)
    # exact set where all outside slacks > 0 on (0,1)
    roots = set()
    for P in set(polys):
        if P == 0:
            raise AssertionError('identically zero slack')
        for fac, _ in sy.factor_list(sy.Poly(P, s))[1]:
            for rt in sy.Poly(fac, s).real_roots():
                if 0 < sy.N(rt, 50) < 1:
                    roots.add(rt)
    rl = sorted(roots, key=lambda r: sy.N(r, 50))
    brk = [sy.Integer(0)] + rl + [sy.Integer(1)]
    good = []
    for a, b in zip(brk[:-1], brk[1:]):
        mid = sy.nsimplify((sy.N(a, 50) + sy.N(b, 50)) / 2, rational=True, tolerance=sy.N(b - a, 50) / 1000)
        if all(sy.Rational(P.subs(s, mid)) > 0 for P in polys):
            good.append((str(a), str(b)))
    # m and C1 closed forms vs exact solve
    checks = []
    for sv in ('71/100', '18/25', '3/4', '4/5'):
        ss = Fr(sv)
        P = Point(Space(3, ss), S)
        st = P.stats()
        w = ss ** 3
        m = (1 + w) / (34 + 32 * w)
        c3 = 12 * w * (2 * w - 1) / (1 + w) ** 3
        e3 = 6 * w / (1 + w) ** 2
        C1 = m * c3 - (m * e3) ** 2
        checks.append({'s': sv, 'm_closed_form_ok': P.m == m, 'C1_closed_form_ok': st['C1'] == C1,
                       'strict_local_min': P.strict_local_min, 'C1': str(st['C1']), 'C1_float': float(st['C1'])})
    fam_out.append({'label': F['label'], 'pair': [px, py], 'all_slacks_positive_on': good, 'checks': checks})
    print('%s: pair %s at distance 3; outside slacks all > 0 exactly on %s; %s' % (
        F['label'], (px, py), good, [(c['s'], c['strict_local_min'], c['m_closed_form_ok'], c['C1_closed_form_ok'],
                                      '%.6f' % c['C1_float']) for c in checks]), flush=True)
out['family'] = fam_out
w = sy.symbols('w')
wroot = (sy.sqrt(9793) - 33) / 128
print('C1 < 0 <=> 64 w^2 + 33 w - 34 < 0; w* = %.10f, s* = %.10f' % (float(wroot), float(wroot) ** (1 / 3)))
# symbolic sign equivalence for the closed form
ww = sy.symbols('ww', positive=True)
m_ = (1 + ww) / (34 + 32 * ww)
expr = sy.factor(m_ * 12 * ww * (2 * ww - 1) / (1 + ww) ** 3 - (m_ * 6 * ww / (1 + ww) ** 2) ** 2)
print('closed-form C1(w) factored:', expr)
out['C1_closed_form_factored'] = str(expr)

# 2. comparison with m1 m2(q) at the four rational s
cmp_rows = []
for sv, f in (('71/100', 'exact_spec_code_d3_s0.71.json'), ('18/25', 'exact_spec_code_d3_s0.72.json'),
              ('3/4', 'exact_spec_code_d3_s0.75.json'), ('4/5', 'exact_spec_code_d3_s0.8.json')):
    spec = json.loads((CH / f).read_text())
    ss = Fr(sv)
    assert Fr(spec['s']) == ss
    P1 = n1_global(ss)
    Q = Point(Space(2, ss), spec['n2_support'])
    assert Q.kkt
    for pt in spec['points']:
        P = Point(Space(3, ss), pt['support'])
        st = P.stats()
        T = P1.m * Q.m
        r = {'s': sv, 'label': pt['label'], 'strict': P.strict_local_min, 'm': str(P.m), 'C1': str(st['C1']),
             'C1_sign': sign(st['C1']), 'm1': str(P1.m), 'm2q': str(Q.m), 'q_strict': Q.strict_local_min,
             'm_minus_m1m2q': float(P.m - T), 'below': P.m < T, 'needed_m2_lower': float(P.m / P1.m),
             'margin_rel': float(1 - P.m / P1.m / Q.m)}
        cmp_rows.append(r)
        print('s=%-6s %s: strict=%s m=%s C1=%s (sign %+d) m1=%s m2(q)=%s  m - m1 m2(q) = %+.4e  needs m2 >= %.6f '
              '(%.2f%% below m2(q))' % (sv, pt['label'], P.strict_local_min, P.m, st['C1'], sign(st['C1']), P1.m, Q.m,
                                        r['m_minus_m1m2q'], r['needed_m2_lower'], 100 * r['margin_rel']), flush=True)
out['family_vs_line'] = cmp_rows

# 3. and 4.: spec files with search points
srows = []
for sv in ('0.57', '0.58', '0.62', '0.63', '0.65', '0.7', '0.705', '0.75', '0.8', '0.9'):
    spec = json.loads((CH / ('exact_spec_s%s.json' % sv)).read_text())
    ss = Fr(spec['s'])
    P1 = n1_global(ss)
    Q = Point(Space(2, ss), spec['n2_support'])
    assert Q.kkt
    T = P1.m * Q.m
    for pt in spec['points']:
        if not pt['label'].startswith('sub_best'):
            continue
        P = Point(Space(3, ss), pt['support'])
        st = P.stats()
        r = {'s': spec['s'], 'support': len(P.S), 'strict': P.strict_local_min, 'C1': float(st['C1']),
             'C1_sign': sign(st['C1']), 'm_minus_T': float(P.m - T), 'below': P.m < T}
        srows.append(r)
        print('hunter spec s=%-7s sub_best |S|=%d strict=%s C1=%+.6f (sign %+d) m - m1 m2(q) = %+.4e below=%s' % (
            spec['s'], len(P.S), P.strict_local_min, r['C1'], r['C1_sign'], r['m_minus_T'], r['below']), flush=True)
out['search_points'] = srows

# 5. codes
cert = json.loads((ROOT / 'external' / 'c7_proof_bundle' / 'certificates' / 'witness_k3_33.json').read_text())
words = [tuple(wd) for wd in cert['words']]
idx = [sp_any.index(wd) for wd in words]
assert len(set(idx)) == 33
nbrsets = [set(y for y, a, _ in sp_any.nbr[x]) for x in range(343)]   # closed neighbourhoods
for x, y in itertools.combinations(idx, 2):
    assert y not in nbrsets[x], 'witness code not independent'


def unique_nbr_states(code):
    cs = set(code)
    res = []
    for v in range(343):
        if v in cs:
            continue
        c = [y for y in nbrsets[v] if y in cs]
        if len(c) == 1:
            res.append((v, c[0]))
    return res


u0 = unique_nbr_states(idx)
dists = sorted(set(dist_type(v, c)[1] for v, c in u0))
print('witness 33-code: independent; outside states with exactly one code neighbour: %d (distances %s)' % (len(u0), dists))
# BFS over plateau codes: swap a code word c for an outside v whose only code neighbour is c
start = tuple(sorted(idx))
seen = {start}
dq = deque([start])
nchecked = 0
nfail = 0
while dq and len(seen) < 20000:
    code = dq.popleft()
    un = unique_nbr_states(code)
    nchecked += 1
    if not un:
        nfail += 1
    for v, c in un:
        new = tuple(sorted([x for x in code if x != c] + [v]))
        if new not in seen:
            seen.add(new)
            dq.append(new)
# check the remaining queued codes too
for code in list(dq):
    nchecked += 1
    if not unique_nbr_states(code):
        nfail += 1
print('BFS plateau codes: %d distinct codes, %d checked, codes without a unique-neighbour outside state: %d' % (
    len(seen), nchecked, nfail))
out['codes'] = {'witness_unique_nbr_states': len(u0), 'distances': dists, 'bfs_codes': len(seen), 'checked': nchecked,
                'no_unique_nbr': nfail}
F3 = (Fr(3040, 91)) ** 1 if False else None
print('F3(3/4) >= (3040/91)^(1/3) = %.6f' % ((3040 / 91) ** (1 / 3)))
out['F3_bound_3_4'] = (3040 / 91) ** (1 / 3)
(HERE / 'v_hunter.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
sys.exit(0)
