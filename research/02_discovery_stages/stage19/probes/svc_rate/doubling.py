#!/usr/bin/env python3
"""Doubling recursion test: from a feasible support S_d (m rows) try S_{d+1} = {(s,a_s),(s,b_s): s in S_d}
(2m rows, dim 4m = 2 k_d) with a_s,b_s in Z_7 chosen by SA, weights by LP.  If it always works, k_{d+1} <= 2 k_d.
Also tries the generalised move with the duplicated row s' free (pricing) when --free.
usage: doubling.py d timelimit seed  (uses built-in S_d lists)"""
import sys, itertools, time
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '.')
from support_lp import edges

SOL = {1: [(3,)], 2: [(1, 3), (3, 1)], 3: [(1, 1, 4), (1, 4, 1), (2, 4, 5), (3, 0, 1)],
       4: None}
def lpval(Z, rows):
    R = np.array(rows); A = np.cos(2*np.pi*(Z @ R.T % 7)/7); e, m = A.shape
    r = linprog(np.r_[np.zeros(m), 1.0], A_ub=np.hstack([A, -np.ones((e, 1))]), b_ub=np.zeros(e),
                A_eq=np.r_[np.ones(m), 0.0][None, :], b_eq=[1.0], bounds=[(0, None)]*m + [(None, None)], method="highs")
    return r.fun

if __name__ == "__main__":
    d, tl, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    S = SOL[d]; m = len(S); rng = np.random.default_rng(seed); Z = edges(d+1)
    ab = rng.integers(0, 7, size=2*m)
    mk = lambda ab: [tuple(s) + (int(ab[i]),) for i, s in enumerate(S)] + [tuple(s) + (int(ab[m+i]),) for i, s in enumerate(S)]
    t = lpval(Z, mk(ab)); best = (t, ab.copy()); T = 0.02; t0 = time.time(); it = 0
    while time.time() - t0 < tl and best[0] >= 0:
        it += 1
        ab2 = ab.copy(); i = rng.integers(2*m); ab2[i] = rng.integers(7)
        t2 = lpval(Z, mk(ab2))
        if t2 < t or rng.random() < np.exp(-(t2 - t)/T): ab, t = ab2, t2
        if t < best[0]: best = (t, ab.copy())
        T *= 0.999
    print(f"doubling d={d}->{d+1}: dim {4*m}  best LP t={best[0]:.5f} feasible={best[0]<0} iters={it}", mk(best[1]))
