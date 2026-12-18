#!/usr/bin/env python3
"""Exact C1 along p*'s branch: follow the branch from s=3/5 downward in floating point (active-set KKT),
then at chosen rational s re-solve the KKT system exactly on the tracked support and compute C1 exactly,
using the exact checker c1_exact_check.py (imported; its NBR table is rebuilt for each s)."""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_exact_check as X  # noqa: E402

A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1


def Wmat(s):
    W1 = np.eye(7) + s * A7
    return np.kron(np.kron(W1, W1), W1)


def kkt_refine(p, W, maxit=400):
    S = set(np.flatnonzero(p > 1e-9).tolist())
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(343)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, idx
    raise RuntimeError('active set did not settle')


def nbr(s):
    rows = []
    for x in X.STATES:
        row = []
        for j, y in enumerate(X.STATES):
            w, a = Fr(1), 0
            for u, v in zip(x, y):
                d = (u - v) % 7
                if d in (1, 6):
                    w *= s
                    a += 1
                elif d:
                    w = Fr(0)
                    break
            if w:
                row.append((j, w, a))
        rows.append(row)
    return rows


targets = [Fr(29, 50), Fr(57, 100), Fr(14, 25)]
p = np.zeros(343)
p[X.S87] = np.array(X.N87) / 623985576
grid = np.round(np.arange(0.6, 0.5599, -0.0025), 6)
out = []
for s in grid:
    p, idx = kkt_refine(p, Wmat(s))
    hit = [t for t in targets if abs(float(t) - s) < 1e-9]
    if hit:
        t = hit[0]
        X.NBR = nbr(t)
        sup, dropped = sorted(idx.tolist()), []
        while True:                                   # exact active set: drop weights <= 0, add violated states
            pe = X.kkt_solve(sup)
            bad = [i for i, v in pe.items() if v <= 0]
            if bad:
                worst = min(bad, key=lambda i: pe[i])
                sup.remove(worst)
                dropped.append(worst)
                continue
            m, on, off = X.check_kkt(pe)
            if off < 0:
                Wp = {i: sum(pe.get(j, 0) * w for j, w, _ in X.NBR[i]) for i in range(343) if i not in pe}
                sup = sorted(sup + [min(Wp, key=lambda i: Wp[i] - m)])
                continue
            break
        assert on == 0 and off >= 0 and min(pe.values()) > 0, ('not an exact KKT point', float(off))
        print('s', t, 'dropped exactly-nonpositive states:', dropped, flush=True)
        st = X.stats(pe, m)
        out.append({'s': str(t), 'support': len(pe), 'm': float(m), 'min_off_slack': float(off),
                    'C1': float(st['C1']), 'Theta': float(st['Theta']), 'C1_positive_exact': st['C1'] > 0})
        print(json.dumps(out[-1]), flush=True)
Path(sys.argv[1] if len(sys.argv) > 1 else 'c1_branch_exact.json').write_text(json.dumps(out, indent=1) + '\n')
