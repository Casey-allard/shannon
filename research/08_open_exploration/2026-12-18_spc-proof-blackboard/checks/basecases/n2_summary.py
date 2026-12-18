#!/usr/bin/env python3
"""Summary table of the exact n = 2 results (reads n2_s*_exact.json written by n2_exact.py; exact rationals).

For each s: number of classes (all re-verified exactly as strict local minimisers), number with m < m1^2,
number with m = m1^2 exactly, min C1 overall and below m1^2, min Theta, number with C1 <= 0.
At s = 3/5 also: which classes sit exactly at m1^2 and whether their C1 equals 2 C1(p1) exactly.
"""
import json
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = []
for f in sorted(HERE.glob('n2_s*_exact.json'), key=lambda p: float(p.name[4:].split('_')[0])):
    d = json.loads(f.read_text())
    sm, cl = d['summary'], d['classes']
    thr = Fr(sm['threshold_m1sq'])
    assert all(c['valid_strict_local_min'] for c in cl)
    below = [c for c in cl if Fr(c['m']) < thr]
    at = [c for c in cl if Fr(c['m']) == thr]
    nonpos = [c for c in cl if Fr(c['C1']) <= 0]
    rows.append((sm['s'], len(cl), len(below), len(at), min(c['C1_float'] for c in cl),
                 min((c['C1_float'] for c in below + at), default=float('nan')), sm['min_Theta'], len(nonpos),
                 sm['lowest_m_float']))
    if sm['s'] == '3/5':
        n1 = json.loads((HERE / 'n1_rational.json').read_text())['3/5']['strict'][0]
        c1p1 = Fr(n1['C1'])
        print('s = 3/5: classes exactly at m1^2 = %s:' % thr)
        for c in at:
            print('   k=%d C1=%s  equals 2 C1(p1) exactly: %s' % (c['k'], '%.15f' % c['C1_float'], Fr(c['C1']) == 2 * c1p1))
        P = sorted(7 * a + b for a in (0, 1, 2, 3, 5) for b in (0, 1, 2, 3, 5))
print('%-8s %7s %8s %8s %9s %12s %9s %6s %12s' % ('s', 'classes', '<m1^2', '=m1^2', 'min C1', 'min C1 <=m1^2',
                                                  'min Theta', 'C1<=0', 'lowest m'))
for r in rows:
    print('%-8s %7d %8d %8d %9.5f %12.5f %9.5f %6d %12.10f' % r)
(HERE / 'n2_summary.json').write_text(json.dumps(
    [dict(s=r[0], classes=r[1], below=r[2], at=r[3], min_C1=r[4], min_C1_at_or_below=r[5], min_Theta=r[6],
          n_C1_nonpositive=r[7], lowest_m=r[8]) for r in rows], indent=1))
