#!/usr/bin/env python3
"""basecases-4 .. -7: the plane L = {(x, y, z) : z = 2x + 3y} in C7^3, own code.

* exact KKT solve on L at seven rational s: uniform weights, m = (1 + 2 s^3)/49, all 294 off-support slacks equal
  to (-s^3 + 2 s^2 + s - 1)/49, W_LL positive definite, C1 = 3q(3q - 2) with q = 2s^3/(1 + 2s^3);
* m(L) - m1(s) m2(q_s) > 0 where q_s is the recorded n = 2 best point at s (re-solved exactly here) -- an upper bound
  for T(s), so m(L) > T(s) follows;
* at s = u1 the identity (1 + 2u)^3 = 7 (1 + 2u^3) mod u^3 - 2u^2 - u + 1, and C1(L) there;
* the envelope slope: E(L), E(p1), E(p2) near u1 and the predicted gap slope theta^-3 (E(L) - E1 - E2)/u1.
"""
import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sy

from vlib import Point, Space, n1_global, sign

HERE = Path(__file__).resolve().parent
line = json.loads((HERE.parent / 'checks' / 'hunter' / 'line_all.json').read_text())
out = {}
Lsup = sorted(49 * x + 7 * y + (2 * x + 3 * y) % 7 for x in range(7) for y in range(7))
assert len(Lsup) == 49

# W-adjacent pairs inside L: only differences +-(1,-1,-1)
sp_any = Space(3, Fr(3, 5))
diffs = set()
for x in Lsup:
    for y, a, pat in sp_any.nbr[x]:
        if y in set(Lsup) and y != x:
            dx = tuple((sp_any.states[y][i] - sp_any.states[x][i]) % 7 for i in range(3))
            diffs.add(dx)
print('differences between W-adjacent states of L:', sorted(diffs))
out['L_internal_differences'] = sorted(diffs)

rows = []
for sv, key in (('111/200', '0.555'), ('5551/10000', '0.555'), ('14/25', '0.56'), ('29/50', '0.58'), ('3/5', '0.6'),
                ('123/200', '0.615'), ('7/10', '0.7')):
    s = Fr(sv)
    sp3 = Space(3, s)
    P = Point(sp3, Lsup)
    st = P.stats()
    s3 = s ** 3
    q = 2 * s3 / (1 + 2 * s3)
    slack_formula = (-s3 + 2 * s * s + s - 1) / 49
    assert all(v == Fr(1, 49) for v in P.p.values())
    assert P.m == (1 + 2 * s3) / 49
    assert len(P.slack) == 294 and all(v == slack_formula for v in P.slack.values())
    assert st['C1'] == 3 * q * (3 * q - 2)
    P1 = n1_global(s)
    sp2 = Space(2, s)
    P2 = Point(sp2, line[key]['m2_support'])
    assert P2.kkt, 'recorded n = 2 support not KKT at %s' % sv
    T_up = P1.m * P2.m
    gap = P.m - T_up
    rows.append({'s': sv, 'strict_local_min': P.strict_local_min, 'm_L': str(P.m), 'C1_L': str(st['C1']),
                 'C1_L_float': float(st['C1']), 'slack_all_equal_formula': True, 'm1': str(P1.m),
                 'n2_support_size': len(P2.S), 'n2_strict': P2.strict_local_min, 'm_L_minus_m1m2q': float(gap),
                 'sign': sign(gap)})
    print('s=%-10s L strict=%s m(L)=%s C1(L)=%s=%.6f | m(L) - m1 m2(q) = %+.4e (sign %+d; |S2|=%d strict %s)' % (
        sv, P.strict_local_min, P.m, st['C1'], float(st['C1']), float(gap), sign(gap), len(P2.S), P2.strict_local_min),
        flush=True)
out['L_rows'] = rows

# s = u1
u = sy.symbols('u')
cub = u ** 3 - 2 * u ** 2 - u + 1
lhs = sy.rem(sy.expand((1 + 2 * u) ** 3), cub, u)
rhs = sy.rem(sy.expand(7 * (1 + 2 * u ** 3)), cub, u)
assert sy.expand(lhs - rhs) == 0
u1 = 1 / (2 * math.cos(math.pi / 7))
theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
qq = 2 * u1 ** 3 / (1 + 2 * u1 ** 3)
C1u1 = 3 * qq * (3 * qq - 2)
print('u1 identity: (1+2u)^3 == 7(1+2u^3) mod cubic: True  (both reduce to %s); C1(L) at u1 = %.10f; m(L)=%.15g theta^-3=%.15g'
      % (lhs, C1u1, (1 + 2 * u1 ** 3) / 49, theta ** -3))
out['u1'] = {'identity': True, 'reduced': str(lhs), 'C1_L_at_u1': C1u1, 'm_L': (1 + 2 * u1 ** 3) / 49, 'theta_m3': theta ** -3}

# envelope slope near u1: E of L, of p1 (P4+K1 branch) and of p2 (recorded n = 2 branch at 0.555), at s -> u1+
ss = Fr(5549582, 10000000)            # just above u1 = 0.55495813...
assert float(ss) > u1
E_L = 3 * qq
P1 = n1_global(ss)
E1 = float(Point(Space(1, ss), P1.S).stats()['E'])
P2 = Point(Space(2, ss), line['0.555']['m2_support'])
E2 = float(P2.stats()['E'])
slope = theta ** -3 * (E_L - E1 - E2) / u1
g1 = [r['m_L_minus_m1m2q'] for r in rows if r['s'] == '111/200'][0]
g2 = [r['m_L_minus_m1m2q'] for r in rows if r['s'] == '14/25'][0]
print('near u1: E(L)=%.4f E(p1)=%.4f E(p2)=%.4f (P2 KKT %s, |S2|=%d) sum=%.4f diff=%.4f -> slope theta^-3*diff/u1 = %.5f; '
      'observed gap/(s-u1): %.5f at 0.555, %.5f at 0.56' % (E_L, E1, E2, P2.kkt, len(P2.S), E1 + E2, E_L - E1 - E2, slope,
                                                            g1 / (0.555 - u1), g2 / (0.56 - u1)))
out['envelope'] = {'E_L': E_L, 'E_p1': E1, 'E_p2': E2, 'slope_pred': slope, 'obs_0555': g1 / (0.555 - u1),
                   'obs_056': g2 / (0.56 - u1)}
(HERE / 'v_lattice3.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
sys.exit(0)
