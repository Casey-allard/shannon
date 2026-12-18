#!/usr/bin/env python3
"""Best-product line T(s) = m_1(s) * m_2(s) at n = 3 on a grid of s.

m_1(s): exact enumeration of all 127 supports of the 7-cycle problem (float64 here; exact rationals in exact_verify.py).
m_2(s): global search over the 49-state simplex: 4096 FISTA multistarts (four start families), active-set KKT refinement of
every distinct support, the recorded branch S20/S21, and a full single drop/add/swap neighbourhood check around the best
point. This is numerical evidence that m_2 is global, not a proof.
Usage: line.py out.json [comma-separated s values]
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'line.json')
rng = np.random.default_rng(2026_12_18)
grid = sorted(set(np.round(np.r_[np.arange(0.555, 0.75001, 0.0025), [0.57, 0.58, 0.62, 0.63, 0.65, 0.70]], 6).tolist()))
if len(sys.argv) > 2:                                  # optional explicit grid, e.g. 0.8,0.85,0.9
    grid = sorted(set(round(float(v), 6) for v in sys.argv[2].split(',')))


def m2_global(s):
    W2 = hlib.wn(s, 2)
    P = [rng.dirichlet(np.ones(49), 1024), rng.dirichlet(np.full(49, 0.3), 1024), rng.dirichlet(np.full(49, 0.1), 1024)]
    R = np.zeros((1024, 49))
    for b in range(1024):
        R[b, rng.choice(49, rng.integers(5, 30), replace=False)] = 1
    P.append(R / R.sum(axis=1, keepdims=True))
    X = hlib.fista(W2, np.vstack(P), 2500, 2 * (1 + 2 * s) ** 2)
    seen, best, best_sup = set(), np.inf, None
    for x in X:
        sup = tuple(np.flatnonzero(x > 1e-9).tolist())
        if sup in seen:
            continue
        seen.add(sup)
        r = hlib.kkt(W2, sup)
        if r is not None and r[1] < best:
            best, best_sup = r[1], r[2]
    branch = [hlib.kkt(W2, S) for S in (hlib.S20, hlib.S21)]
    branch = min((b[1] for b in branch if b is not None), default=np.nan)
    if branch < best:
        best = branch
        best_sup = min((b for b in (hlib.kkt(W2, hlib.S20), hlib.kkt(W2, hlib.S21)) if b is not None), key=lambda b: b[1])[2]
    # full neighbourhood check around the best point (repeat while improving)
    improved = True
    while improved:
        improved = False
        ins = list(best_sup)
        outs = [j for j in range(49) if j not in set(ins)]
        moves = [(i, None) for i in ins] + [(None, j) for j in outs] + [(i, j) for i in ins for j in outs]
        for i, j in moves:
            c = set(best_sup)
            if i is not None:
                c.discard(i)
            if j is not None:
                c.add(j)
            r = hlib.kkt(W2, c)
            if r is not None and r[1] < best - 1e-15:
                best, best_sup, improved = r[1], r[2], True
                break
    full = hlib.kkt(W2, best_sup)[0]
    return best, best_sup, branch, len(seen), hlib.lam_min(W2, full)


t0 = time.time()
rows = {}
for s in grid:
    a, S1 = hlib.m1_exact_float(s)
    b, sup2, br, nsup, lm2 = m2_global(s)
    rows[str(s)] = {'s': s, 'm1': a, 'm1_support': list(S1), 'm2': b, 'm2_support': list(sup2), 'm2_branch_S20_S21': br,
                    'm2_lambda_min': lm2, 'distinct_supports_tried': nsup, 'T': a * b, 'F_product': (a * b) ** (-1 / 3)}
    print('s=%.4f m1=%.12f m2=%.12f (|S2|=%d, branch-global=%.1e) T=%.12f Fprod=%.6f  %.0fs' % (
        s, a, b, len(sup2), br - b, a * b, (a * b) ** (-1 / 3), time.time() - t0), flush=True)
OUT.write_text(json.dumps(rows, indent=1) + '\n')
print('done %.0fs' % (time.time() - t0))
