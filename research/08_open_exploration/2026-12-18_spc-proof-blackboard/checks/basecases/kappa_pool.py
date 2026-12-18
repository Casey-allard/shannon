#!/usr/bin/env python3
"""kappa (conditional cross-coordinate covariance) over the marginals seat's n = 3 pool (read-only input), float64.

Identity (budget.py): Theta = Vh + sum_i (Var_p(h_i) + e_i^2) - kappa, C1 = Theta + 2 Gamma, kappa =
sum_{i != j} E_p[Cov_q(a_i, a_j | X)]. Tabulates kappa and kappa / (positive part) against m - T for every
strict local minimiser in ../marginals/pool_s0600.json (s = 3/5, T = m1 m2).
Usage: kappa_pool.py pool.json out.json
"""
import json
import sys
from pathlib import Path

import numpy as np

src = json.loads(Path(sys.argv[1]).read_text())
s, T = src['s'], src['T']
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W = np.kron(np.kron(W1, W1), W1)
O = np.ones((7, 7))
COORD = [np.kron(np.kron(A7, O), O), np.kron(np.kron(O, A7), O), np.kron(np.kron(O, O), A7)]


def kappa_stats(S):
    S = sorted(S)
    z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
    ps = z / z.sum()
    Ws = W[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    Ai = [C[np.ix_(S, S)] for C in COORD]
    As = sum(Ai)
    h = (Q * As).sum(axis=1) / ps
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    grad = (Q * (h[:, None] - h[None, :]) ** 2).sum()
    hi = [(Q * A).sum(axis=1) / ps for A in Ai]
    ei = [(Q * A).sum() for A in Ai]
    vi = [(ps * (a - b) ** 2).sum() for a, b in zip(hi, ei)]
    kap = sum((ps * ((Q * Ai[i] * Ai[j]).sum(axis=1) / ps - hi[i] * hi[j])).sum()
              for i in range(3) for j in range(3) if i != j)
    pos = Vh + sum(vi) + sum(e * e for e in ei) + grad
    q3 = (Q * (np.abs(As - 3) < 1e-9)).sum()
    return float(m), float(pos - kap), float(kap), float(kap / pos), float(q3)


rows = []
for pt in src['points']:
    m, C1, kap, ratio, q3 = kappa_stats(pt['support'])
    assert abs(C1 - pt['C1']) < 1e-8, (C1, pt['C1'])
    rows.append(dict(m=m, C1=C1, kappa=kap, ratio=ratio, q3=q3, below=m <= T))
below = [r for r in rows if r['below']]
above = [r for r in rows if not r['below']]
print('pool: %d strict local minimisers (%d below T = %.10f)' % (len(rows), len(below), T))
for lab, grp in (('below T', below), ('above T', above)):
    print('  %-8s kappa in [%.4f, %.4f], kappa/pos max %.4f, q_3 max %.4f, C1 min %.4f'
          % (lab, min(r['kappa'] for r in grp), max(r['kappa'] for r in grp), max(r['ratio'] for r in grp),
             max(r['q3'] for r in grp), min(r['C1'] for r in grp)))
corr = np.corrcoef([r['kappa'] for r in rows], [r['C1'] for r in rows])[0, 1]
print('  correlation(kappa, C1) over the pool: %.3f' % corr)
Path(sys.argv[2]).write_text(json.dumps(dict(T=T, n=len(rows), n_below=len(below),
                                             below_max_ratio=max(r['ratio'] for r in below),
                                             above_max_ratio=max(r['ratio'] for r in above),
                                             below_max_kappa=max(r['kappa'] for r in below),
                                             above_max_kappa=max(r['kappa'] for r in above),
                                             corr_kappa_C1=corr, rows=rows), indent=0))
