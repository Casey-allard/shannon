#!/usr/bin/env python3
"""marginals-8 endpoint at s = 123/200 (exact), basecases-12 n = 2 kappa/pos over the 232 classes at 3/5 (exact),
spectral-5 fibre slack factors at the other exact points (s = 3/5)."""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import v_points_s35_supports as SU
from vlib import S20, Point, Space, n1_global

HERE = Path(__file__).resolve().parent
out = {}
# marginals-8 endpoint
s = Fr(123, 200)
sup = json.loads(Path('/home/callard/shannon/scratch/m8_end_0615.json').read_text())
P = Point(Space(3, s), sup)
st = P.stats()
T = n1_global(s).m * Point(Space(2, s), S20).m
print('marginals-8 s=0.615 endpoint: |S|=%d strict=%s C1=%.6f q111=%.5f m-T=%+.4e' % (
    len(P.S), P.strict_local_min, float(st['C1']), float(st['qpat'][(1, 1, 1)]), float(P.m - T)))
out['m8_end_0615'] = {'strict': P.strict_local_min, 'C1': float(st['C1']), 'q111': float(st['qpat'][(1, 1, 1)]),
                      'm_minus_T': float(P.m - T)}
# basecases-12 n = 2 kappa/pos
s = Fr(3, 5)
sp2 = Space(2, s)
d = json.loads((HERE.parent / 'checks' / 'basecases' / 'n2_s0.6_exact.json').read_text())
kp = [float(Point(sp2, c['support']).stats()['kappa'] / Point(sp2, c['support']).stats()['pos_part']) for c in d['classes']]
print('basecases-12 n=2 at 3/5: max kappa/pos over %d classes = %.4f' % (len(kp), max(kp)))
out['n2_max_kappa_over_pos'] = max(kp)
# spectral-5 fibre slacks
sp3 = Space(3, s)
m1 = n1_global(s).m
m2 = Point(sp2, S20).m
rows = {}
for nm, sup in (('p*', SU.S87), ('S63', SU.S63), ('S59', SU.S59), ('S57', SU.S57), ('witness', SU.S62)):
    P = Point(sp3, sup)
    p, m = P.p, P.m
    vals = []
    for J in [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2)]:
        act = Fr(0)
        for x in P.S:
            for y, a, pat in sp3.nbr[x]:
                if y in P.pos and all(sp3.states[x][j] == sp3.states[y][j] for j in J):
                    act += p[x] * p[y] * sp3.spow[a] / m
        mass = {}
        for x in P.S:
            key = tuple(sp3.states[x][j] for j in J)
            mass[key] = mass.get(key, Fr(0)) + p[x]
        bound = (m2 if len(J) == 1 else m1) * sum(v * v for v in mass.values()) / m
        vals.append(float(act / bound))
    rows[nm] = vals
    print('spectral-5 fibre slack factors %-8s: F1 %s  F2 %s' % (nm, ['%.3f' % v for v in vals[:3]], ['%.3f' % v for v in vals[3:]]))
out['fibre'] = rows
(HERE / 'v_misc2.json').write_text(json.dumps(out, indent=1) + '\n')
sys.exit(0)
