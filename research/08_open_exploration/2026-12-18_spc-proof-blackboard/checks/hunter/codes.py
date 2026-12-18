#!/usr/bin/env python3
"""Uniform distributions on maximum independent sets (33-codes) of C7^3 as KKT points of m_3(s).

For an independent set S of the strong product, W_SS = I, so the uniform p on S has m = 1/|S| and E_q[a] = 0, h = 0, r = 0,
hence C1 = 0 exactly. It is a KKT point iff P_x(s) = sum_{y in S, y ~ x} s^{d(x,y)} >= 1 for every x outside S
(d = number of coordinates where x, y differ), strictly complementary iff every P_x(s) > 1, and then a strict local
minimiser (W_SS = I is positive definite). The KKT threshold is s_code(S) = max over outside x of the positive root of P_x = 1.

Codes: the certified 33-code external/c7_proof_bundle/certificates/witness_k3_33.json, plus every 33-code reachable from it
by (1,1)- and (2,2)-swaps (plateau breadth-first search, capped). Symmetric images share s_code, so the search is over the
plateau graph, not over the symmetry group. Usage: codes.py out.json [cap]
"""
import itertools
import json
import sys
import time
from collections import deque
from pathlib import Path

import sympy as sp

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'codes.json')
CAP = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
STATES = list(itertools.product(range(7), repeat=3))
IDX = {x: i for i, x in enumerate(STATES)}


def rel(u, v):
    d = (u - v) % 7
    return 0 if d == 0 else (1 if d in (1, 6) else None)


NB = []
for x in STATES:
    lst = []
    for y in STATES:
        if x == y:
            continue
        ds = [rel(a, b) for a, b in zip(x, y)]
        if None in ds:
            continue
        lst.append((IDX[y], sum(ds)))
    NB.append(lst)
NBS = [set(j for j, _ in l) for l in NB]
w = json.loads(Path('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json').read_text())['words']
S0 = frozenset(IDX[tuple(v)] for v in w)
assert len(S0) == 33 and all(not (NBS[i] & S0) for i in S0)

s_ = sp.symbols('s')
ROOT = {}


def root_exact(c):
    if c not in ROOT:
        P = c[1] * s_ + c[2] * s_ ** 2 + c[3] * s_ ** 3 - 1
        rs = [r for r in sp.Poly(P, s_).real_roots() if r > 0]
        ex = min(rs, key=lambda r: float(r)) if rs else sp.oo
        ROOT[c] = (float(ex) if rs else float('inf'), ex)
    return ROOT[c][1]


def root(c):
    root_exact(c)
    return ROOT[c][0]


def coverage(S):
    cov = {}
    for x in range(343):
        if x in S:
            continue
        c = [0, 0, 0, 0]
        for j, d in NB[x]:
            if j in S:
                c[d] += 1
        cov[x] = tuple(c)
    return cov


def s_code(S):
    cov = coverage(S)
    worst = max(set(cov.values()), key=root)
    return root(worst), worst, cov


def neighbours_on_plateau(S):
    """33-codes obtained by (1,1)-swaps and (2,2)-swaps."""
    out = []
    outside = [x for x in range(343) if x not in S]
    hit = {x: NBS[x] & S for x in outside}
    for x in outside:
        if len(hit[x]) == 1:
            (y,) = hit[x]
            out.append(frozenset(S - {y} | {x}))
    two = [x for x in outside if len(hit[x]) <= 2]
    for x1, x2 in itertools.combinations(two, 2):
        if x2 in NBS[x1]:
            continue
        rem = hit[x1] | hit[x2]
        if len(rem) == 2:
            out.append(frozenset(S - rem | {x1, x2}))
    return out


t0 = time.time()
seen = {S0}
queue = deque([S0])
rows = []
while queue and len(seen) < CAP:
    S = queue.popleft()
    for T in neighbours_on_plateau(S):
        assert len(T) == 33
        if T not in seen:
            seen.add(T)
            queue.append(T)
            if len(seen) >= CAP:
                break
print('plateau codes found: %d (%.0fs)' % (len(seen), time.time() - t0), flush=True)
best = None
hist = {}
for S in seen:
    r, worst, _ = s_code(S)
    key = round(r, 9)
    hist[key] = hist.get(key, 0) + 1
    if best is None or r < best[0]:
        best = (r, worst, S)
vals = sorted(hist)
print('distinct s_code values (count):', [(k, hist[k]) for k in vals][:30])
r0, worst0, _ = s_code(S0)
print('witness code: s_code = %s = %.9f, worst coverage (c1,c2,c3) = %s' % (root_exact(worst0), r0, worst0[1:]))
print('best code: s_code = %s = %.9f, worst coverage = %s' % (root_exact(best[1]), best[0], best[1][1:]))
OUT.write_text(json.dumps({'n_codes': len(seen), 'witness_S': sorted(S0), 'witness_s_code': r0, 'witness_s_code_exact': str(root_exact(worst0)),
                           'witness_worst_coverage': list(worst0[1:]), 'best_S': sorted(best[2]), 'best_s_code': best[0],
                           'best_s_code_exact': str(root_exact(best[1])), 'best_worst_coverage': list(best[1][1:]),
                           'hist': {str(k): hist[k] for k in vals}}, indent=1) + '\n')
print('done %.0fs' % (time.time() - t0))
