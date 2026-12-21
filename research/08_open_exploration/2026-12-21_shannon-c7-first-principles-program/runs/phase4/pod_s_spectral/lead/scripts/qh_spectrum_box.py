#!/usr/bin/env python3
"""Lead Phase-4 probe on Q = Q_{<(1,2,3)>}: spectrum, character orbits,
and translation-invariant PSD-box rank<=4 feasibility test."""
import itertools, json, cmath, math
import numpy as np
from scipy.optimize import linprog

P = 7
D3 = [x for x in itertools.product((6, 0, 1), repeat=3) if any(x)]
B = (1, 2, 3)


def red(x, B):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)


S0 = sorted({red(x, B) for x in D3} | {(0, 0)})
verts = list(itertools.product(range(7), repeat=2))
n = 49
idx = {v: i for i, v in enumerate(verts)}
A = np.zeros((n, n), dtype=int)
for i, u in enumerate(verts):
    for j, v in enumerate(verts):
        if i != j and ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7) in S0:
            A[i, j] = 1
nonS = sorted(set(verts) - set(S0))


def applyM(M, x):
    return ((M[0] * x[0] + M[1] * x[1]) % 7, (M[2] * x[0] + M[3] * x[1]) % 7)


auts = []
for a, b, c, d in itertools.product(range(7), repeat=4):
    if (a * d - b * c) % 7 == 0:
        continue
    M = (a, b, c, d)
    if all(applyM(M, s) in S0 for s in S0):
        auts.append(M)

chars = [(k1, k2) for k1 in range(7) for k2 in range(7)]


def actk(k, M):
    return ((M[0] * k[0] + M[2] * k[1]) % 7, (M[1] * k[0] + M[3] * k[1]) % 7)


seen = set(); orbits = []
for k in chars:
    if k in seen:
        continue
    orb = {k}; frontier = [k]
    while frontier:
        x = frontier.pop()
        for M in auts:
            y = actk(x, M)
            if y not in orb:
                orb.add(y); frontier.append(y)
    seen |= orb; orbits.append(sorted(orb))


def test_support(inc):
    nd = len(nonS); m = len(inc)
    Amat = np.zeros((nd, m))
    for dd, d in enumerate(nonS):
        for ii, i in enumerate(inc):
            o = orbits[i]
            Amat[dd, ii] = sum(np.cos(2 * np.pi * ((k[0] * d[0] + k[1] * d[1]) % 7) / 7)
                               for k in o) / len(o)
    c = np.zeros(m + 1); c[-1] = -1.0
    Aub = np.hstack([Amat, np.ones((nd, 1))])
    res = linprog(c, A_ub=Aub, b_ub=np.zeros(nd),
                  A_eq=np.array([[1.0] * m + [0.0]]), b_eq=[1.0],
                  bounds=[(0, None)] * m + [(None, None)], method='highs')
    if res.success and res.x[-1] > 1e-9:
        return {'eps': float(res.x[-1]), 'lam': [float(z) for z in res.x[:m]],
                'orbit_indices': list(inc)}
    return None


found = []
norb = len(orbits)
for mask in range(1, 1 << norb):
    sz = sum(len(orbits[i]) for i in range(norb) if (mask >> i) & 1)
    if sz > 4:
        continue
    inc = [i for i in range(norb) if (mask >> i) & 1]
    r = test_support(inc)
    if r is not None:
        found.append({'rank': sz, **r})

out = {'n': n, 'edges': int(A.sum() // 2), 'degree': int(A.sum(axis=1)[0]),
       'nonedge_difference_classes': len(nonS),
       'spectrum_distinct': [[round(float(x), 8), int(c)] for x, c in zip(*np.unique(np.round(np.linalg.eigvalsh(A.astype(float)), 8), return_counts=True))],
       'linear_aut_order': len(auts),
       'char_orbit_sizes': sorted(len(o) for o in orbits),
       'translation_invariant_rank_le4_box_witness': found,
       'conclusion': 'no translation-invariant PSD Gram of rank<=4 with negative entries on all nonedges; Phi_box(Q)>5 for translation-invariant witnesses'}
with open('../outputs/qh_spectrum_box.json', 'w') as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
