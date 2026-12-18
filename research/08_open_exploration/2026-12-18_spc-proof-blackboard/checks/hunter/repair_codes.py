#!/usr/bin/env python3
"""Repaired 33-codes as SPC test points at large s.

A 33-code is never a KKT point for s < 1 (codes.py: every plateau code has an outside state covered once at distance 1).
The active-set KKT solve started from the code support adds the violating states one at a time ("repair") and returns a
nearby KKT point. For such near-code points the support splits into small strong-product components, and
C1 = m * sum_j c_j - E^2 with per-component c_j (hunter report, section 4); distance-3 pairs have c < 0 for s < 2^(-1/3).
For each plateau code (BFS from the certified witness code, as in codes.py) and each s, record m - T, C1, lambda_min,
support size and the component structure of the repaired point.
Usage: repair_codes.py out.json line_all.json s1,s2,... [n_codes]
"""
import itertools
import json
import sys
import time
from collections import Counter, deque
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402

OUT = Path(sys.argv[1])
LINE = json.loads(Path(sys.argv[2]).read_text())
SV = [float(v) for v in sys.argv[3].split(',')]
NC = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
STATES = list(itertools.product(range(7), repeat=3))
IDX = {x: i for i, x in enumerate(STATES)}
ADJ = hlib.adjn(3)
STRONG = (hlib.wn(0.5, 3) > 0) & ~np.eye(343, dtype=bool)
NBS = [set(np.flatnonzero(STRONG[i]).tolist()) for i in range(343)]
w = json.loads(Path('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json').read_text())['words']
S0 = frozenset(IDX[tuple(v)] for v in w)


def plateau(cap):
    seen, queue = {S0}, deque([S0])
    while queue and len(seen) < cap:
        S = queue.popleft()
        outside = [x for x in range(343) if x not in S]
        hit = {x: NBS[x] & S for x in outside}
        for x in outside:
            if len(hit[x]) == 1:
                (y,) = hit[x]
                T = frozenset(S - {y} | {x})
                if T not in seen:
                    seen.add(T)
                    queue.append(T)
                    if len(seen) >= cap:
                        break
    return list(seen)


def components(S):
    S = list(S)
    left, comps = set(S), []
    while left:
        a = left.pop()
        comp, stack = [a], [a]
        while stack:
            u = stack.pop()
            for v in list(left):
                if v in NBS[u]:
                    left.discard(v)
                    comp.append(v)
                    stack.append(v)
        comps.append(comp)
    return comps


def comp_type(c):
    if len(c) == 1:
        return 'single'
    if len(c) == 2:
        return 'pair_d%d' % int(ADJ[c[0], c[1]])
    return 'cluster%d' % len(c)


t0 = time.time()
codes = plateau(NC)
print('codes: %d (%.0fs)' % (len(codes), time.time() - t0), flush=True)
out = {}
for s in SV:
    W = hlib.wn(s, 3)
    if str(round(s, 6)) in LINE:
        T = LINE[str(round(s, 6))]['T']
    else:                                   # m_1 exact enumeration, m_2 by KKT continuation of the nearest recorded global support
        gk = min((float(k) for k in LINE), key=lambda g: abs(g - s))
        T = hlib.m1_exact_float(s)[0] * hlib.kkt(hlib.wn(s, 2), LINE[str(gk)]['m2_support'])[1]
    rows = []
    for S in codes:
        r = hlib.kkt(W, S)
        if r is None:
            continue
        p, m, sup, _ = r
        lam = hlib.lam_min(W, p)
        rows.append((m - T, hlib.c1(W, ADJ, p), lam, len(sup), sup))
    strict = [x for x in rows if x[2] > 1e-9]
    below = [x for x in strict if x[0] <= 0]
    neg = [x for x in strict if x[1] <= 0]
    negb = [x for x in below if x[1] <= 0]
    best_b = min(below, key=lambda x: x[1]) if below else None
    best_n = min(neg, key=lambda x: x[0]) if neg else None
    rec = {'s': s, 'T': T, 'n_kkt': len(rows), 'n_strict': len(strict), 'n_below': len(below), 'n_C1_le_0': len(neg),
           'n_below_C1_le_0': len(negb),
           'min_C1_below': best_b[1] if best_b else None, 'min_C1_below_point': {'m_minus_T': best_b[0], 'C1': best_b[1], 'lam': best_b[2],
                                                                                   'support': best_b[3], 'S': list(best_b[4]),
                                                                                   'components': dict(Counter(comp_type(c) for c in components(best_b[4])))} if best_b else None,
           'closest_C1_le_0': {'m_minus_T': best_n[0], 'C1': best_n[1], 'lam': best_n[2], 'support': best_n[3], 'S': list(best_n[4]),
                               'components': dict(Counter(comp_type(c) for c in components(best_n[4])))} if best_n else None,
           'min_m_point': (lambda b: {'m_minus_T': b[0], 'C1': b[1], 'lam': b[2], 'support': b[3], 'S': list(b[4]),
                                      'components': dict(Counter(comp_type(c) for c in components(b[4])))})(min(strict, key=lambda x: x[0])) if strict else None,
           'C1_range_strict': [min(x[1] for x in strict), max(x[1] for x in strict)] if strict else None,
           'm_minus_T_range_strict': [min(x[0] for x in strict), max(x[0] for x in strict)] if strict else None}
    out[str(s)] = rec
    if rec['min_m_point']:
        print('   lowest-m repaired code: m-T %+.3e C1 %+.5f |S| %d %s' % (rec['min_m_point']['m_minus_T'], rec['min_m_point']['C1'],
              rec['min_m_point']['support'], rec['min_m_point']['components']), flush=True)
    print('s=%.3f T=%.9f repaired codes: %d KKT, %d strict, %d below line, %d with C1<=0, %d below with C1<=0 | min C1 below %s | '
          'closest C1<=0: %s  (%.0fs)' % (s, T, len(rows), len(strict), len(below), len(neg), len(negb),
                                          ('%.5f (m-T %.2e, |S| %d, %s)' % (best_b[1], best_b[0], best_b[3], rec['min_C1_below_point']['components'])) if best_b else '-',
                                          ('C1 %.5f at m-T %+.2e (|S| %d, %s)' % (best_n[1], best_n[0], best_n[3], rec['closest_C1_le_0']['components'])) if best_n else '-',
                                          time.time() - t0), flush=True)
OUT.write_text(json.dumps(out, indent=1) + '\n')
