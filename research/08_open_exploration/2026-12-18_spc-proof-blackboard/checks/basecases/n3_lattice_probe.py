#!/usr/bin/env python3
"""Probe suggested by the n = 2 base case: n = 3 'lattice' supports, tested against the SPC line T(s) = m1(s) m2(s).

At n = 2 the strict local minimiser with the smallest C1 (0.029) is the translation-invariant set
{(x, y) : y - 3x in {0,1,2}}; it sits just above m1^2, and m/m1^2 -> 1 as s -> u1. The n = 3 analogues are
    S(a, b, J) = {(x, y, z) : z - a x - b y in J},   a, b in Z7, J a nonempty subset of Z7,
and, one rank lower, R(a, b, J1, J2) = {(x, a x + j, b x + k) : j in J1, k in J2} with J1, J2 intervals of
length <= 4 (a, b in {0..3}: sign changes are symmetries).
For each support and each s on a grid in (u1, 0.62) we test strict local minimality (exact-support KKT solve,
all weights > 0, all off-support slacks > 0, reduced tangent form PD) and record C1 and m - T(s). Float64.
Usage: n3_lattice_probe.py out.json
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
O = np.ones((7, 7))
ADJ3 = (np.kron(np.kron(A7, O), O) + np.kron(np.kron(O, A7), O) + np.kron(np.kron(O, O), A7))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]


def m1(s):
    return (1 + s - s * s) / (5 - s - s * s) if s < (5 ** .5 - 1) / 2 else (1 + s) / (4 + 2 * s)


def m2_branch(s):
    W1 = np.eye(7) + s * A7
    W2 = np.kron(W1, W1)
    S = set(S20)
    for _ in range(300):
        idx = sorted(S)
        z = np.linalg.solve(W2[np.ix_(idx, idx)], np.ones(len(idx)))
        if z.min() < 0:
            S.discard(idx[int(np.argmin(z))])
            continue
        p = np.zeros(49)
        p[idx] = z / z.sum()
        sl = W2 @ p - 1 / z.sum()
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return 1 / z.sum()
    raise RuntimeError


def test(W, S):
    S = sorted(S)
    k = len(S)
    Ws = W[np.ix_(S, S)]
    try:
        z = np.linalg.solve(Ws, np.ones(k))
    except np.linalg.LinAlgError:
        return None
    if z.sum() <= 0:
        return None
    ps = z / z.sum()
    if ps.min() <= 1e-12:
        return None
    m = 1 / z.sum()
    p = np.zeros(343)
    p[S] = ps
    sl = np.delete(W @ p - m, S)
    if sl.min() <= 1e-12:
        return None
    B = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))[0][:, 1:]
    if np.linalg.eigvalsh(B.T @ Ws @ B)[0] <= 1e-10:
        return None
    As = ADJ3[np.ix_(S, S)]
    Q = np.outer(ps, ps) * Ws / m
    h = (Q * As).sum(1) / ps
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    return float(m), float(2 * Vh + E - (Q * R * R).sum())


fams = {}
INTERVALS = [tuple((c + d) % 7 for d in range(L)) for c in range(7) for L in range(1, 5)]
for a in range(4):            # a -> -a and b -> -b are symmetries (reflect a coordinate)
    for b in range(4):
        for r in range(1, 7):
            for J in itertools.combinations(range(7), r):
                S = tuple(sorted(49 * x + 7 * y + (a * x + b * y + j) % 7 for x in range(7) for y in range(7) for j in J))
                fams.setdefault(S, ('rank2', a, b, J))
for a in range(4):
    for b in range(4):
        for J1 in INTERVALS:
            for J2 in INTERVALS:
                if True:
                    if True:
                        S = tuple(sorted(49 * x + 7 * ((a * x + j) % 7) + (b * x + k) % 7
                                         for x in range(7) for j in J1 for k in J2))
                        fams.setdefault(S, ('rank1', a, b, J1, J2))
print('distinct supports: %d' % len(fams), flush=True)
out = []
for s in (0.556, 0.56, 0.565, 0.57, 0.58, 0.59, 0.6, 0.61, 0.615):
    W1 = np.eye(7) + s * A7
    W = np.kron(np.kron(W1, W1), W1)
    T = m1(s) * m2_branch(s)
    hits = []
    for S, lab in fams.items():
        r = test(W, S)
        if r is not None:
            hits.append(dict(label=str(lab), k=len(S), m=r[0], C1=r[1], m_minus_T=r[0] - T))
    neg = [h for h in hits if h['C1'] <= 0]
    below = [h for h in hits if h['m_minus_T'] <= 0]
    lo = min(hits, key=lambda h: h['C1']) if hits else None
    print('s=%.3f T=%.10f strict lattice points %4d; below T %d; C1<=0 %d; min C1 %s; min m-T %s'
          % (s, T, len(hits), len(below), len(neg), ('%+.5f (%s, m-T=%+.2e)' % (lo['C1'], lo['label'], lo['m_minus_T']))
             if lo else '-', ('%+.3e' % min(h['m_minus_T'] for h in hits)) if hits else '-'), flush=True)
    out.append(dict(s=s, T=T, n=len(hits), below=below, negative=neg, lowest_C1=lo))
Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
