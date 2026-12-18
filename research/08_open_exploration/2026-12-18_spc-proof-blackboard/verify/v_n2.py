#!/usr/bin/env python3
"""basecases-3, -9, -10 (n = 2), own code.

(a) Exact re-verification of every class recorded in checks/basecases/n2_s0.6_exact.json (strict local KKT
    minimiser, C1, Theta, comparison with m1^2), and of the six classes with m = m1^2 at s = 3/5.
(b) The lattice {(x, 3x + j) : j = 0, 1, 2}: exact strictness, C1, m / m1^2, kappa / pos at rational s, and an
    independent scan of all 7 * 127 = 889 supports {(x, a x + j) : j in J} on the grid s = 0.555 : 0.005 : 0.995.
(c) An independent float multistart (replicator dynamics + active-set polish, own code) at the eight s values of
    basecases-3, looking for strict local minimisers with C1 <= 0; the lowest-C1 point at each s is re-checked
    exactly.
"""
import itertools
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

from vlib import Point, Space, n1_global, sign

HERE = Path(__file__).resolve().parent
CH = HERE.parent / 'checks' / 'basecases'
out = {}
t0 = time.time()

# ------------------------------------------------------------------ (a) recorded classes at 3/5
s = Fr(3, 5)
sp2 = Space(2, s)
P1 = n1_global(s)
m1 = P1.m
C1p1 = Point(Space(1, s), P1.S).stats()['C1']
d = json.loads((CH / 'n2_s0.6_exact.json').read_text())
cls = d['classes']
n_strict = n_below = n_eq = 0
minC1 = minTh = None
eq = []
bad = []
for c in cls:
    P = Point(sp2, c['support'])
    st = P.stats()
    ok = P.strict_local_min
    if not ok:
        bad.append(c['support'])
        continue
    n_strict += 1
    assert P.m == Fr(c['m']), 'm differs from recorded'
    assert abs(float(st['C1']) - c['C1_float']) < 1e-12
    if minC1 is None or st['C1'] < minC1:
        minC1 = st['C1']
    if minTh is None or st['Theta'] < minTh:
        minTh = st['Theta']
    if P.m < m1 * m1:
        n_below += 1
    if P.m == m1 * m1:
        n_eq += 1
        eq.append({'support': P.S, 'C1': float(st['C1']), 'C1_eq_2C1p1': st['C1'] == 2 * C1p1})
out['a_classes_3_5'] = {'n_classes': len(cls), 'n_strict_exact': n_strict, 'not_strict': bad, 'n_below_m1sq': n_below,
                        'n_equal_m1sq': n_eq, 'min_C1': float(minC1), 'min_Theta': float(minTh),
                        'equal_classes': eq, '2C1(p1)': float(2 * C1p1)}
print('(a) 3/5: %d classes, %d strict (exact), below m1^2: %d, equal: %d, min C1 %.6f, min Theta %.6f' % (
    len(cls), n_strict, n_below, n_eq, float(minC1), float(minTh)))
for e in eq:
    print('    m = m1^2 class: C1 = %.6f  (== 2 C1(p1) = %.6f exactly: %s)' % (e['C1'], float(2 * C1p1), e['C1_eq_2C1p1']))

# ------------------------------------------------------------------ (b) lattice {(x, 3x + j)}


def lattice_support(a, J):
    return sorted(7 * x + (a * x + j) % 7 for x in range(7) for j in J)


Lsup = lattice_support(3, (0, 1, 2))
rows = []
for sv in ('5551/10000', '14/25', '57/100', '29/50', '581/1000', '583/1000', '3/5'):
    ss = Fr(sv)
    P = Point(Space(2, ss), Lsup)
    m1s = n1_global(ss).m
    st = P.stats()
    rows.append({'s': sv, 'strict_local_min': P.strict_local_min, 'kkt': P.kkt, 'W_SS_PD': P.W_SS_PD,
                 'min_slack': float(P.min_slack), 'C1': float(st['C1']), 'C1_sign': sign(st['C1']),
                 'm_over_m1sq': float(P.m / m1s ** 2), 'kappa_over_pos': float(st['kappa'] / st['pos_part'])})
    print('(b) lattice s=%-10s strict=%s (kkt %s, W_SS PD %s, min slack %+.3e) C1=%+.6f m/m1^2=%.6f kappa/pos=%.3f' % (
        sv, P.strict_local_min, P.kkt, P.W_SS_PD, float(P.min_slack), float(st['C1']), float(P.m / m1s ** 2),
        float(st['kappa'] / st['pos_part'])))
out['b_lattice'] = rows

# scan of all 889 one-dimensional lattice supports, float with exact confirmation of hits
grid = [round(0.555 + 0.005 * i, 3) for i in range(int(round((0.995 - 0.555) / 0.005)) + 1)]


def w1f(sv):
    W = np.eye(7)
    for i in range(7):
        W[i, (i + 1) % 7] = W[i, (i - 1) % 7] = sv
    return W


hits = {}
for sv in grid:
    W2 = np.kron(w1f(sv), w1f(sv))
    for a in range(7):
        for r in range(1, 8):
            for J in itertools.combinations(range(7), r):
                S = lattice_support(a, J)
                M = W2[np.ix_(S, S)]
                ev = np.linalg.eigvalsh(M)
                if ev[0] <= 1e-12:
                    continue
                z = np.linalg.solve(M, np.ones(len(S)))
                if z.min() <= 0:
                    continue
                m = 1 / z.sum()
                p = np.zeros(49)
                p[S] = z * m
                sl = W2 @ p - m
                sl[S] = 1.0
                if sl.min() > 1e-12:
                    hits.setdefault((a, J), []).append(sv)
print('(b) strict lattice supports on the grid (a, J): %d' % len(hits))
orbit_hits = {}
for (a, J), svs in hits.items():
    orbit_hits[str((a, J))] = [min(svs), max(svs), len(svs)]
print('    ', orbit_hits)
out['b_lattice_scan'] = orbit_hits

# ------------------------------------------------------------------ (c) independent multistart


def search(sv, nstart, rng):
    W = np.kron(w1f(sv), w1f(sv))
    B = 1.0 - W
    found = {}
    for it in range(nstart):
        k = rng.integers(8, 49)
        sub = rng.choice(49, size=k, replace=False)
        p = np.zeros(49)
        p[sub] = rng.dirichlet(np.ones(k) * rng.choice([0.3, 1.0, 3.0]))
        for _ in range(3000):
            Bp = B @ p
            v = p @ Bp
            pn = p * Bp / v
            if np.abs(pn - p).max() < 1e-13:
                p = pn
                break
            p = pn
        # active-set polish
        S = list(np.where(p > 1e-7)[0])
        for _ in range(60):
            M = W[np.ix_(S, S)]
            try:
                z = np.linalg.solve(M, np.ones(len(S)))
            except np.linalg.LinAlgError:
                break
            if z.min() <= 0:
                S.pop(int(np.argmin(z)))
                continue
            m = 1 / z.sum()
            q = np.zeros(49)
            q[S] = z * m
            sl = W @ q - m
            sl[S] = 1.0
            if sl.min() < -1e-12:
                S.append(int(np.argmin(sl)))
                S.sort()
                continue
            break
        else:
            continue
        key = tuple(sorted(S))
        if key in found:
            continue
        M = W[np.ix_(key, key)]
        if np.linalg.eigvalsh(M)[0] <= 1e-10:
            continue
        z = np.linalg.solve(M, np.ones(len(key)))
        if z.min() <= 0:
            continue
        m = 1 / z.sum()
        q = np.zeros(49)
        q[list(key)] = z * m
        sl = W @ q - m
        sl[list(key)] = 1
        if sl.min() <= 1e-12:
            continue
        found[key] = m
    return found


rng = np.random.default_rng(20261218)
res_c = {}
for sv_str in ('29/50', '3/5', '123/200', '13/20', '7/10', '4/5', '9/10', '97/100'):
    sv = Fr(sv_str)
    t1 = time.time()
    found = search(float(sv), 6000, rng)
    spx = Space(2, sv)
    m1s = n1_global(sv).m
    best = None
    nbelow = 0
    vals = []
    for key, m in found.items():
        P = Point(spx, list(key))
        if not P.strict_local_min:
            continue
        st = P.stats()
        vals.append(float(st['C1']))
        if P.m <= m1s ** 2:
            nbelow += 1
        if best is None or st['C1'] < best[0]:
            best = (st['C1'], P)
    res_c[sv_str] = {'distinct_strict': len(vals), 'n_le_m1sq': nbelow, 'min_C1': float(best[0]),
                     'min_C1_support_size': len(best[1].S), 'n_C1_nonpos': sum(v <= 0 for v in vals),
                     'seconds': time.time() - t1}
    print('(c) s=%-7s distinct strict minimisers %d (m <= m1^2: %d); min C1 = %.6f (|S|=%d, exact); C1<=0: %d  [%.0fs]' % (
        sv_str, len(vals), nbelow, float(best[0]), len(best[1].S), res_c[sv_str]['n_C1_nonpos'], time.time() - t1),
        flush=True)
out['c_search'] = res_c
out['seconds'] = time.time() - t0
(HERE / 'v_n2.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
sys.exit(0)
