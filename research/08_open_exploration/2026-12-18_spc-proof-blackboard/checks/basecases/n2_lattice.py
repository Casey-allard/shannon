#!/usr/bin/env python3
"""n = 2: the 'lattice' (translation-invariant) supports S(a, J) = {(x, a x + j) : x in Z7, j in J}.

At s = 0.58 the n = 2 strict local minimiser with the smallest C1 (0.0291) is S(3, {0,1,2}), a set invariant
under (x1, x2) -> (x1 + 1, x2 + 3). This script scans every slope a in Z7 and every nonempty J (889 supports)
over a grid of s in [0.555, 0.995] and records, at each s, which are strict local KKT minimisers and their C1
(float64; any C1 <= 0.01 would be re-solved exactly). Also the 'axis' family S = {(x, j) : j in J} is a = 0.
Usage: n2_lattice.py out.json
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
ADJ = np.kron(A7, O) + np.kron(O, A7)


def analyse(s, S):
    W1 = np.eye(7) + s * A7
    W = np.kron(W1, W1)
    k = len(S)
    try:
        z = np.linalg.solve(W[np.ix_(S, S)], np.ones(k))
    except np.linalg.LinAlgError:
        return None
    if z.sum() <= 0:
        return None
    ps = z / z.sum()
    if ps.min() <= 1e-12:
        return None
    m = 1 / z.sum()
    p = np.zeros(49)
    p[S] = ps
    sl = np.delete(W @ p - m, S)
    if sl.size and sl.min() <= 1e-12:
        return None
    if k > 1:
        B = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))[0][:, 1:]
        if np.linalg.eigvalsh(B.T @ W[np.ix_(S, S)] @ B)[0] <= 1e-10:
            return None
    Ws, As = W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    Q = np.outer(ps, ps) * Ws / m
    h = (Q * As).sum(1) / ps
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    return float(m), float(2 * Vh + E - (Q * R * R).sum())


def m1(s):
    return (1 + s - s * s) / (5 - s - s * s) if s < (5 ** .5 - 1) / 2 else (1 + s) / (4 + 2 * s)


supports = {}
for a in range(7):
    for r in range(1, 8):
        for J in itertools.combinations(range(7), r):
            S = tuple(sorted(7 * x + (a * x + j) % 7 for x in range(7) for j in J))
            supports.setdefault(S, (a, J))
grid = [round(v, 4) for v in np.arange(0.555, 0.996, 0.005)]
out = []
for s in grid:
    best = None
    rows = []
    for S, (a, J) in supports.items():
        r = analyse(s, list(S))
        if r is None:
            continue
        m, C1 = r
        rows.append(dict(a=a, J=list(J), m=m, C1=C1, m_over_m1sq=m / m1(s) ** 2))
    if rows:
        lo = min(rows, key=lambda r: r['C1'])
        out.append(dict(s=s, n_strict=len(rows), min_C1=lo['C1'], at=lo,
                        types=sorted({(r['a'] % 7 in (0,), len(r['J'])) for r in rows})))
        print('s=%.3f strict lattice supports %3d  min C1 %+.5f at slope %d J=%s m/m1^2=%.5f'
              % (s, len(rows), lo['C1'], lo['a'], lo['J'], lo['m_over_m1sq']), flush=True)
    else:
        out.append(dict(s=s, n_strict=0))
        print('s=%.3f no strict lattice support' % s, flush=True)
Path(sys.argv[1]).write_text(json.dumps(out, indent=1, default=str))


# kappa form at the lattice point S(3, {0,1,2}), s = 0.58 (see budget.py for the identity)
def kappa_form(s, S):
    W1 = np.eye(7) + s * A7
    W = np.kron(W1, W1)
    Ws = W[np.ix_(S, S)]
    z = np.linalg.solve(Ws, np.ones(len(S)))
    ps = z / z.sum()
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    Ai = [np.kron(A7, O)[np.ix_(S, S)], np.kron(O, A7)[np.ix_(S, S)]]
    As = Ai[0] + Ai[1]
    h = (Q * As).sum(1) / ps
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    grad = (Q * (h[:, None] - h[None, :]) ** 2).sum()
    hi = [(Q * A).sum(1) / ps for A in Ai]
    ei = [(Q * A).sum() for A in Ai]
    vi = [(ps * (a - b) ** 2).sum() for a, b in zip(hi, ei)]
    kap = 2 * (ps * ((Q * Ai[0] * Ai[1]).sum(1) / ps - hi[0] * hi[1])).sum()
    pos = Vh + sum(vi) + sum(e * e for e in ei) + grad
    return float(pos - kap), float(kap), float(pos)


SL = sorted(7 * x + (3 * x + j) % 7 for x in range(7) for j in range(3))
c1v, kap, pos = kappa_form(0.58, SL)
print('lattice S(3,{0,1,2}) at s=0.58: C1 = %.5f, kappa = %.4f, kappa/pos = %.4f' % (c1v, kap, kap / pos))
