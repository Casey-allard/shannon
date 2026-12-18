#!/usr/bin/env python3
"""Lower bound on m_2(s) = min_{p in simplex(49)} p^T (W_s (x) W_s) p from Parrilo's K^1 cone (Bomze-de Klerk form):
W - mu J is copositive if there are symmetric M^1..M^n with W - mu J - M^i PSD, M^i_ii = 0, M^i_jj + 2 M^j_ij = 0 (i != j),
M^i_jk + M^j_ik + M^k_ij >= 0 (i < j < k). Then m_2(s) >= mu. Numerical (CLARABEL) probe only: it says whether K^1 is
strong enough to certify the best-product line at large s; no exact certificate is produced here.
Usage: m2_k1_bound.py s
"""
import itertools
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402

s = float(sys.argv[1])
n = 49
W = hlib.wn(s, 2)
J = np.ones((n, n))
mu = cp.Variable()
M = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
cons = []
for i in range(n):
    cons.append(W - mu * J - M[i] >> 0)
    cons.append(M[i][i, i] == 0)
for i in range(n):
    for j in range(n):
        if i != j:
            cons.append(M[i][j, j] + 2 * M[j][i, j] == 0)
trip = list(itertools.combinations(range(n), 3))
cons.append(cp.hstack([M[i][j, k] + M[j][i, k] + M[k][i, j] for i, j, k in trip]) >= 0)
t0 = time.time()
prob = cp.Problem(cp.Maximize(mu), cons)
prob.solve(solver=cp.CLARABEL)
print('s=%.4f K1 lower bound on m2: %.10f  status %s  (%.0fs)' % (s, mu.value, prob.status, time.time() - t0), flush=True)
