#!/usr/bin/env python3
"""basecases-9: are the strict one-dimensional lattice supports of C7^2 a single symmetry orbit?
Brute force over the 392 automorphisms of C7 x C7 (D7 x D7 and the swap), plus exact checks (own vlib) of the
second family {(x, 3x + j) : j in {0, 2, 4}} found by the grid scan in v_n2.py."""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

from vlib import Point, Space, n1_global, sign

HERE = Path(__file__).resolve().parent


def lat(a, J):
    return frozenset((x, (a * x + j) % 7) for x in range(7) for j in J)


d7 = [(e, c) for e in (1, -1) for c in range(7)]
autos = []
for (e1, c1), (e2, c2), sw in itertools.product(d7, d7, (False, True)):
    autos.append((e1, c1, e2, c2, sw))
assert len(autos) == 392


def apply(g, S):
    e1, c1, e2, c2, sw = g
    out = set()
    for x, y in S:
        u, v = (e1 * x + c1) % 7, (e2 * y + c2) % 7
        out.add((v, u) if sw else (u, v))
    return frozenset(out)


A = lat(3, (0, 1, 2))
B = lat(3, (0, 2, 4))
orbA = set(apply(g, A) for g in autos)
print('orbit of A = {(x,3x+j): j=0,1,2}: %d supports; B = {(x,3x+j): j=0,2,4} in it: %s' % (len(orbA), B in orbA))
res = {'orbit_A_size': len(orbA), 'B_in_orbit_A': B in orbA, 'rows': []}
for sv in ('5551/10000', '14/25', '57/100', '23/40', '29/50', '3/5'):
    s = Fr(sv)
    m1 = n1_global(s).m
    for name, L in (('A', A), ('B', B)):
        sup = sorted(7 * x + y for x, y in L)
        P = Point(Space(2, s), sup)
        st = P.stats()
        r = {'s': sv, 'family': name, 'strict': P.strict_local_min, 'kkt': P.kkt, 'W_SS_PD': P.W_SS_PD,
             'min_slack': float(P.min_slack), 'C1': float(st['C1']), 'C1_sign': sign(st['C1']),
             'm_over_m1sq': float(P.m / m1 ** 2), 'Theta': float(st['Theta'])}
        res['rows'].append(r)
        print('s=%-10s %s strict=%s (kkt %s, PD %s, min slack %+.3e) C1=%+.6f Theta=%+.6f m/m1^2=%.6f' % (
            sv, name, P.strict_local_min, P.kkt, P.W_SS_PD, float(P.min_slack), float(st['C1']), float(st['Theta']),
            float(P.m / m1 ** 2)))
(HERE / 'v_lattice2_orbits.json').write_text(json.dumps(res, indent=1) + '\n')
sys.exit(0)
