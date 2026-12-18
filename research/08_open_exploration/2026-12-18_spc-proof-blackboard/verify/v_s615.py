#!/usr/bin/env python3
"""Exact checks away from s = 3/5 (own code, vlib.py):
  * spectral-10: the Theta-targeted below-line point at s = 123/200 (support 61), including exact strictness
    (W_SS positive definite by Sylvester; the seat only had a float lambda_min).
  * theory-9: three points of the S57 branch, at s = 123/200, 31/50 (0.62) and 249/400 (0.6225), which the
    theory seat reports below T with C1 = 0.0357, 0.0155, 0.0116 (float).
T(s) = m1(s) m2(s): m1 by exhaustive enumeration (exact global n = 1 value), m2 from the recorded n = 2 support
(S20 below 1/phi; the 16-state supports recorded in hunter/line_all.json above 1/phi), each re-solved and checked
as a strict local KKT minimiser in exact arithmetic.  m2 is a best-known value, not a certified global one.
"""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

from vlib import S20, Point, Space, n1_global, sign

HERE = Path(__file__).resolve().parent
CH = HERE.parent / 'checks'
line = json.loads((CH / 'hunter' / 'line_all.json').read_text())
track = json.loads((CH / 'theory' / 'S57_branch_track.json').read_text())['rows']
spec = json.loads((CH / 'spectral' / 'theta_targeted_123_200.json').read_text())

out = {}


def T_of(s, key):
    s = Fr(s)
    P1 = n1_global(s)
    sp2 = Space(2, s)
    cands = {'line_all_support': line[key]['m2_support']}
    if s < Fr(618, 1000):
        cands['S20'] = S20
    best = None
    info = {}
    for nm, sup in cands.items():
        P2 = Point(sp2, sup, nm)
        info[nm] = {'strict_local_min': P2.strict_local_min, 'm2': float(P2.m), 'm2_exact': str(P2.m)}
        if P2.strict_local_min and (best is None or P2.m < best.m):
            best = P2
    assert best is not None
    return P1, best, info


for s_str, key in (('123/200', '0.615'), ('31/50', '0.62'), ('249/400', '0.6225')):
    s = Fr(s_str)
    P1, P2, info = T_of(s, key)
    T = P1.m * P2.m
    rec = {'m1': str(P1.m), 'm1_support': P1.S, 'm2': str(P2.m), 'm2_candidates': info, 'T': float(T)}
    assert abs(float(T) - line[key]['T']) < 1e-12, (float(T), line[key]['T'])
    sp3 = Space(3, s)
    pts = {}
    row = [r for r in track if abs(r['s'] - float(s)) < 1e-12]
    assert len(row) == 1
    pts['S57_branch'] = row[0]['support']
    if s_str == '123/200':
        e = min(spec['sub'], key=lambda e: e['end']['Theta'])
        pts['spectral10_Theta_min'] = sorted(e['end_support'])
    rec['points'] = {}
    for nm, sup in pts.items():
        P = Point(sp3, sup, nm)
        st = P.stats()
        lam, _ = P.lambda_min_KT()
        r = {'support': len(P.S), 'strict_local_min': P.strict_local_min, 'weights_positive': P.weights_positive,
             'min_off_slack': float(P.min_slack), 'W_SS_PD': P.W_SS_PD, 'lambda_min_KT': lam,
             'm': float(P.m), 'm_minus_T': float(P.m - T), 'm_minus_T_sign': sign(P.m - T), 'm_over_T': float(P.m / T),
             'C1': float(st['C1']), 'C1_sign': sign(st['C1']), 'Theta': float(st['Theta']), 'Theta_sign': sign(st['Theta']),
             'q111': float(st['qpat'][(1, 1, 1)]), 'X': float(st['X']), 'D': float(st['D']), 'R': float(st['R']),
             'x': float(st['x']), 'y': float(st['y'])}
        rec['points'][nm] = r
        print('s=%-8s %-22s |S|=%d strict=%s (min slack %.3e, W_SS PD %s, lam %.2e) m-T=%+.4e (sign %+d) m/T=%.6f '
              'C1=%+.6f Theta=%+.6f q111=%.5f X=%.4f y=%.4f' % (
                  s_str, nm, len(P.S), P.strict_local_min, float(P.min_slack), P.W_SS_PD, lam, r['m_minus_T'],
                  r['m_minus_T_sign'], r['m_over_T'], r['C1'], r['Theta'], r['q111'], r['X'], r['y']), flush=True)
    out[s_str] = rec
    print('   T(%s) = m1 %s x m2 %s = %.13g ; m2 candidates %s' % (s_str, P1.m, P2.m, float(T), info), flush=True)

(HERE / 'v_s615.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
sys.exit(0)
