#!/usr/bin/env python3
"""Exact analysis, as functions of s, of the 'code + one distance-3 pair' family (standalone; no shared code).

Let S be a 33-code of C7^3 (independent set of the strong product) and x an outside state whose only neighbour in S is y, with
x - y = (+-1, +-1, +-1) (all three coordinates adjacent). On S' = S + {x}, W_S'S' is the identity plus one 2x2 block
[[1, w], [w, 1]], w = s^3. Hence (exactly, for every s in (0,1)):
  p_z = m (z in S - {y}),  p_x = p_y = m / (1 + w),  m = (1 + w) / (34 + 32 w),  W_S'S' > 0 (eigenvalues 1, 1 +- w);
  C1 = m c3 - (m e3)^2 with c3 = 12 w (2w - 1) / (1 + w)^3, e3 = 6 w / (1 + w)^2 (component formula, report section 4),
  C1 < 0  <=>  64 w^2 + 33 w - 34 < 0  <=>  s < s_C1 := ((sqrt(9793) - 33) / 128)^(1/3).
KKT (strict complementarity) holds iff for every outside v: sigma_v(s) = sum_{z in S-{y}, z ~ v} s^d(v,z)
  + (s^d(v,y) [v ~ y] + s^d(v,x) [v ~ x]) / (1 + w) - 1 > 0. This script computes, for the supports listed in the input,
the exact set of s in (0,1) where every sigma_v > 0 (sympy root isolation of the integer polynomials (1 + s^3) sigma_v),
checks the closed form of m and C1 against an exact rational evaluation from the definitions at a few rational s,
and reports the exact interval on which the family member is a strict local KKT minimiser with C1 < 0.
Usage: family_exact.py supports.json out.json
"""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

inp = json.loads(Path(sys.argv[1]).read_text())
OUT = Path(sys.argv[2])
STATES = list(itertools.product(range(7), repeat=3))
s = sp.symbols('s')


def rel(u, v):
    d = (u - v) % 7
    return 0 if d == 0 else (1 if d in (1, 6) else None)


def dist(i, j):
    """number of differing coordinates if i, j are equal-or-adjacent in every coordinate, else None"""
    ds = [rel(a, b) for a, b in zip(STATES[i], STATES[j])]
    return None if None in ds else sum(ds)


def analyse(Sp):
    Sp = sorted(Sp)
    adj_pairs = [(i, j) for i, j in itertools.combinations(Sp, 2) if dist(i, j) is not None]
    assert len(adj_pairs) == 1, 'support is not a code plus one pair'
    (a, b), = adj_pairs
    assert dist(a, b) == 3, 'the pair is not at distance 3'
    pair = {a, b}
    singles = [z for z in Sp if z not in pair]
    assert len(singles) == 32
    w = s ** 3
    polys = {}
    for v in range(343):
        if v in Sp:
            continue
        P = sp.Integer(-1) * (1 + w)
        for z in singles:
            d = dist(v, z)
            if d is not None:
                P += s ** d * (1 + w)
        for z in pair:
            d = dist(v, z)
            if d is not None:
                P += s ** d
        key = sp.Poly(sp.expand(P), s).all_coeffs()
        polys.setdefault(tuple(key), []).append(v)
    # breakpoints in (0,1)
    roots = set()
    for key in polys:
        P = sp.Poly(list(key), s)
        for r in P.real_roots():
            if 0 < r < 1:
                roots.add(r)
    pts = sorted(roots, key=lambda r: float(r))
    edges = [sp.Integer(0)] + pts + [sp.Integer(1)]
    good = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mid = sp.Rational(sp.nsimplify((float(lo) + float(hi)) / 2, rational=True))
        ok = all(sp.Poly(list(key), s).eval(mid) > 0 for key in polys)
        good.append((lo, hi, ok))
    intervals = []
    for lo, hi, ok in good:
        if ok:
            if intervals and intervals[-1][1] == lo:
                intervals[-1] = (intervals[-1][0], hi)
            else:
                intervals.append((lo, hi))
    return {'pair': sorted(pair), 'distinct_slack_polys': len(polys), 'kkt_open_intervals': intervals}


def exact_point(Sp, sv):
    """KKT solve and C1 from the definitions at rational s (no closed forms used)."""
    sv = Fr(sv)
    Sp = sorted(Sp)
    pos = {i: t for t, i in enumerate(Sp)}
    k = len(Sp)
    Wm = [[Fr(0)] * k for _ in range(k)]
    A = [[0] * k for _ in range(k)]
    for i in Sp:
        for j in Sp:
            d = dist(i, j)
            if d is not None:
                Wm[pos[i]][pos[j]] = sv ** d
                A[pos[i]][pos[j]] = d
    # solve W z = 1 by Gauss-Jordan
    M = [row[:] + [Fr(1)] for row in Wm]
    for c in range(k):
        piv = next(r for r in range(c, k) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        for r in range(k):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    z = [M[r][k] / M[r][r] for r in range(k)]
    m = 1 / sum(z)
    p = [zi * m for zi in z]
    h = [sum(p[j] * Wm[i][j] * A[i][j] for j in range(k)) / m for i in range(k)]
    E = sum(p[i] * h[i] for i in range(k))
    Vh = sum(p[i] * (h[i] - E) ** 2 for i in range(k))
    Vr = sum(p[i] * p[j] * Wm[i][j] / m * (A[i][j] - h[i] - h[j] + E) ** 2 for i in range(k) for j in range(k) if Wm[i][j])
    return m, 2 * Vh + E - Vr


res = {'s_C1_exact': '((sqrt(9793) - 33)/128)^(1/3)', 's_C1': float((((sp.sqrt(9793) - 33) / 128)) ** sp.Rational(1, 3)), 'items': []}
wq = sp.symbols('w')
for item in inp:
    Sp = item['support']
    an = analyse(Sp)
    checks = []
    for sv in ('71/100', '3/4', '4/5'):
        m, C1 = exact_point(Sp, sv)
        wv = Fr(sv) ** 3
        m_cf = (1 + wv) / (34 + 32 * wv)
        c3 = 12 * wv * (2 * wv - 1) / (1 + wv) ** 3
        e3 = 6 * wv / (1 + wv) ** 2
        C1_cf = m_cf * c3 - (m_cf * e3) ** 2
        assert m == m_cf and C1 == C1_cf, ('closed form mismatch', sv)
        checks.append({'s': sv, 'm': str(m), 'C1': str(C1), 'C1_float': float(C1)})
    iv = [(str(a), float(a), str(b), float(b)) for a, b in an['kkt_open_intervals']]
    rec = {'label': item.get('label'), 'pair': an['pair'], 'distinct_slack_polys': an['distinct_slack_polys'], 'kkt_open_intervals': iv,
           'closed_form_checks': checks}
    res['items'].append(rec)
    print(item.get('label'), 'pair', an['pair'], 'KKT (strict complementarity) on', [(a[1], a[3]) for a in iv],
          '| exact KKT endpoints:', [(a[0], a[2]) for a in iv], '| closed forms match exact solve at 71/100, 3/4, 4/5', flush=True)
print('C1 < 0 exactly for s < s_C1 =', res['s_C1'])
OUT.write_text(json.dumps(res, indent=1) + '\n')
