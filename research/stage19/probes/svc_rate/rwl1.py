#!/usr/bin/env python3
"""Sparse invariant strict colourings via iteratively reweighted L1:
min sum_s w_s c_s  s.t.  sum_s c_s cos(2pi s.z/7) <= -1 (z in E), c >= 0 ; w_s <- 1/(c_s + delta), random restarts.
Then polish: for the best support, try dropping each column (LP feasibility).  usage: rwl1.py d restarts timelimit"""
import sys, time
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '.')
from ls_support import setup

def solve_w(C, w):
    e, N = C.shape
    r = linprog(w, A_ub=C, b_ub=-np.ones(e), bounds=[(0, None)]*N, method="highs")
    return r.x if r.status == 0 else None

def feasible(C, S):
    if not S: return False
    r = linprog(np.zeros(len(S)), A_ub=C[:, S], b_ub=-np.ones(C.shape[0]), bounds=[(0, None)]*len(S), method="highs")
    return r.status == 0

def prune(C, S, rng):
    S = list(S); changed = True
    while changed:
        changed = False
        for i in rng.permutation(len(S)):
            if i >= len(S): continue
            T = S[:i] + S[i+1:]
            if feasible(C, T): S = T; changed = True; break
    return S

if __name__ == "__main__":
    d, restarts, tl = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    R, Z, C = setup(d); e, N = C.shape
    rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 0)
    best = None; t0 = time.time()
    for rs in range(restarts):
        if time.time() - t0 > tl: break
        w = rng.uniform(0.5, 1.5, N)
        for it in range(12):
            x = solve_w(C, w)
            w = 1.0/(x + 1e-3*(x.max())) * rng.uniform(0.9, 1.1, N)
        S = [i for i in range(N) if x[i] > 1e-7*x.max()]
        S = prune(C, S, rng)
        if best is None or len(S) < len(best):
            best = S
            print(f"d={d} restart={rs} m={len(S)} dim={2*len(S)} rate={(2*len(S))**(1/d):.4f} t={time.time()-t0:.1f}s",
                  [tuple(int(a) for a in R[i]) for i in S]); sys.stdout.flush()
