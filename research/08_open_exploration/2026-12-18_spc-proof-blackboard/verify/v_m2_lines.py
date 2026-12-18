#!/usr/bin/env python3
"""(a) hunter-2 input: own multistart for the best n = 2 value m2(s) at s = 0.7075, 3/4, 4/5 (replicator + active set,
own code), compared with the value m/m1 the hunter family needs.  Numerical only (no certificate).
(b) hunter-6 consequence: no exact strict local minimiser at s >= 1/phi contains a straight 4-line, none at
s >= 1/sqrt2 a straight 3-line (checked on every exactly verified point of the other scripts)."""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

from vlib import Point, Space, n1_global

HERE = Path(__file__).resolve().parent
CH = HERE.parent / 'checks'


def w1f(sv):
    W = np.eye(7)
    for i in range(7):
        W[i, (i + 1) % 7] = W[i, (i - 1) % 7] = sv
    return W


def best_m2(sv, nstart, rng):
    W = np.kron(w1f(sv), w1f(sv))
    best = (1.0, None)
    for _ in range(nstart):
        k = rng.integers(6, 49)
        p = np.zeros(49)
        sub = rng.choice(49, size=k, replace=False)
        p[sub] = rng.dirichlet(np.ones(k) * rng.choice([0.2, 1.0, 5.0]))
        for _ in range(4000):
            Wp = W @ p
            mm = p @ Wp
            pn = p * (1 - Wp) / (1 - mm)
            if np.abs(pn - p).max() < 1e-15:
                p = pn
                break
            p = pn
        S = list(np.flatnonzero(p > 1e-7))
        ok = False
        for _ in range(100):
            M = W[np.ix_(S, S)]
            try:
                z = np.linalg.solve(M, np.ones(len(S)))
            except np.linalg.LinAlgError:
                break
            if z.min() <= 0:
                S.pop(int(np.argmin(z)))
                continue
            mm = 1 / z.sum()
            q = np.zeros(49)
            q[S] = z * mm
            sl = W @ q - mm
            sl[S] = 1
            if sl.min() < -1e-13:
                S.append(int(np.argmin(sl)))
                S.sort()
                continue
            ok = True
            break
        if ok and mm < best[0]:
            best = (mm, tuple(S))
    return best


rng = np.random.default_rng(99)
need = {'0.7075': 0.0947309487984622, '3/4': 0.09407894736842105, '4/5': 0.09336297237218165}
rows = {}
for sv in ('0.7075', '3/4', '4/5'):
    sf = float(Fr(sv)) if '/' in sv else float(sv)
    m, S = best_m2(sf, 20000, rng)
    # exact re-solve of the best support
    P = Point(Space(2, Fr(sv)), list(S))
    rows[sv] = {'best_m2_float': m, 'exact_m2': float(P.m), 'exact_kkt': P.kkt, 'support': len(P.S),
                'needed_lower_bound': need[sv], 'margin_rel': 1 - need[sv] / float(P.m)}
    print('s=%-6s own multistart (20000 starts): best m2 = %.12f (exact re-solve %.12f, KKT %s, |S|=%d); family needs m2 >= %.6f (%.2f%% below)'
          % (sv, m, float(P.m), P.kkt, len(P.S), need[sv], 100 * rows[sv]['margin_rel']), flush=True)


def lines(sup, k):
    S = set(sup)
    cnt = 0
    for x in sup:
        st = (x // 49, (x // 7) % 7, x % 7)
        for c in range(3):
            ok = True
            for t in range(1, k):
                y = list(st)
                y[c] = (y[c] + t) % 7
                if 49 * y[0] + 7 * y[1] + y[2] not in S:
                    ok = False
                    break
            cnt += ok
    return cnt


chk = []
track = json.loads((CH / 'theory' / 'S57_branch_track.json').read_text())['rows']
for r in track:
    if r['s'] >= 0.6181:
        chk.append(('S57-branch s=%s' % r['s'], r['s'], r['support']))
for f in ['exact_spec_s0.62.json', 'exact_spec_s0.63.json', 'exact_spec_s0.65.json', 'exact_spec_s0.7.json',
          'exact_spec_s0.705.json', 'exact_spec_s0.75.json', 'exact_spec_s0.8.json', 'exact_spec_s0.9.json']:
    spec = json.loads((CH / 'hunter' / f).read_text())
    for pt in spec['points']:
        chk.append((pt['label'], float(Fr(spec['s'])), pt['support']))
bad = []
for nm, sv, sup in chk:
    l4, l3 = lines(sup, 4), lines(sup, 3)
    if (sv >= (5 ** 0.5 - 1) / 2 and l4) or (sv >= 2 ** -0.5 and l3):
        bad.append((nm, sv, l4, l3))
print('hunter-6 check on %d recorded strict minimisers above the thresholds: violations %s' % (len(chk), bad))
rows['hunter6_violations'] = bad
rows['hunter6_checked'] = len(chk)
(HERE / 'v_m2_lines.json').write_text(json.dumps(rows, indent=1, default=str) + '\n')
sys.exit(0)
