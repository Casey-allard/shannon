#!/usr/bin/env python3
"""Spot checks at the witness (own code): spectral-5 fibre slack factors, spectral-3 diagonal states,
theory-4 split of q(a=3) over the four diagonal directions, and spectral-12 CSB1 at p1^{x3} (exact)."""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import v_points_s35_supports as SU
from vlib import S20, Point, Space, n1_global

HERE = Path(__file__).resolve().parent
s = Fr(3, 5)
sp3 = Space(3, s)
W = Point(sp3, SU.S62)
st = W.stats()
p, m = W.p, W.m
m1 = n1_global(s).m
m2 = Point(Space(2, s), S20).m
out = {}


def wc(a, b):
    d = (a - b) % 7
    return Fr(1) if d == 0 else (s if d in (1, 6) else Fr(0))


# fibre slack factors: q(x_J = y_J) versus sum over fibres of m_{3-|J|} * mass^2 / m
fib = {}
for J in [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2)]:
    act = Fr(0)
    for x in W.S:
        for y, a, pat in sp3.nbr[x]:
            if y in W.pos and all(sp3.states[x][j] == sp3.states[y][j] for j in J):
                act += p[x] * p[y] * sp3.spow[a] / m
    mass = {}
    for x in W.S:
        key = tuple(sp3.states[x][j] for j in J)
        mass[key] = mass.get(key, Fr(0)) + p[x]
    mlow = m2 if len(J) == 1 else m1
    bound = mlow * sum(v * v for v in mass.values()) / m
    fib[str(J)] = float(act / bound)
print('spectral-5 fibre slack factors at the witness:', {k: round(v, 3) for k, v in fib.items()})
out['fibre_slack_witness'] = fib

# diagonal states: every q-neighbour y != x differs in all three coordinates
diag = []
for x in W.S:
    nb = [(y, a) for y, a, _ in sp3.nbr[x] if y in W.pos and y != x]
    if nb and all(a == 3 for _, a in nb):
        p0 = p[x] / m
        diag.append((x, float(p0), float(1 - p0), float(st['d'][x]), float(st['u'][x]), float(st['g'][x])))
dm = sum(p[x] for x, *_ in diag)
print('spectral-3 diagonal states at the witness: %d states, p-mass %.3f; P(a=0|x) range [%.3f, %.3f]; d range [%.3f, %.3f]'
      % (len(diag), float(dm), min(r[1] for r in diag), max(r[1] for r in diag), min(r[3] for r in diag),
         max(r[3] for r in diag)))
out['diag_states'] = {'n': len(diag), 'mass': float(dm), 'P_a0': [min(r[1] for r in diag), max(r[1] for r in diag)],
                      'd': [min(r[3] for r in diag), max(r[3] for r in diag)],
                      'u2_plus_g_max': max(r[4] ** 2 + r[5] for r in diag)}
# q(a=3) by signed diagonal direction class (+-(1,1,1), +-(1,1,-1), +-(1,-1,1), +-(-1,1,1))
cls = {}
for x in W.S:
    for y, a, pat in sp3.nbr[x]:
        if y in W.pos and a == 3:
            d = tuple((sp3.states[y][i] - sp3.states[x][i]) % 7 for i in range(3))
            sg = tuple(1 if c == 1 else -1 for c in d)
            key = sg if sg[0] == 1 else tuple(-c for c in sg)
            cls[key] = cls.get(key, Fr(0)) + p[x] * p[y] * sp3.spow[3] / m
print('theory-4 q(a=3) by diagonal direction at the witness:', {str(k): round(float(v), 4) for k, v in cls.items()})
out['q3_by_direction'] = {str(k): float(v) for k, v in cls.items()}
# CSB1 at p1^{x3}
P1 = n1_global(s)
P3 = Point(sp3, [49 * a + 7 * b + c for a in P1.S for b in P1.S for c in P1.S])
s3 = P3.stats()
mx = max(s3['d'][x] - s3['u'][x] ** 2 - s3['g'][x] for x in P3.S)
print('spectral-12 p1^3: m = %.10f, C1 = %.5f, max_x [d - u^2 - g] = %.4f (exact)' % (float(P3.m), float(s3['C1']), float(mx)))
out['csb1_p1cubed'] = float(mx)
(HERE / 'v_misc.json').write_text(json.dumps(out, indent=1) + '\n')
sys.exit(0)
