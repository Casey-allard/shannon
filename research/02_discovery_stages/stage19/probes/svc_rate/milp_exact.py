#!/usr/bin/env python3
"""Exact invariant MILP (copy of ../wc_box_index_ub_milp.py logic, parametrised): min dim of
f = sum c_s cos(2pi s.z/n) with f <= -1e-3 (sum c <= 1 scale) on E = {0,+-1}^d \\ 0 in Z_n^d.
usage: milp_exact.py n d timelimit"""
import itertools, time, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

def run(n, d, tl):
    pts = list(itertools.product(range(n), repeat=d))
    neg = lambda s: tuple((-a) % n for a in s)
    reps, idx = [], {}
    for s in pts:
        if s in idx: continue
        idx[s] = idx[neg(s)] = len(reps); reps.append(s)
    m = len(reps)
    w = np.array([1.0 if not any(s) else 2.0 for s in reps])
    E = [z for z in pts if any(z) and all(min(a, n - a) <= 1 for a in z) and z <= neg(z)]
    A = np.array([[np.cos(2*np.pi*np.dot(s, z)/n) for s in reps] for z in E])
    cons = [LinearConstraint(np.hstack([A, np.zeros_like(A)]), -np.inf, -1e-3),
            LinearConstraint(np.hstack([np.eye(m), -np.eye(m)]), -np.inf, 0.0)]
    t0 = time.time()
    r = milp(np.concatenate([np.zeros(m), w]), constraints=cons,
             integrality=np.concatenate([np.zeros(m), np.ones(m)]),
             bounds=Bounds(np.zeros(2*m), np.ones(2*m)), options={"time_limit": tl})
    supp = [reps[i] for i in range(m) if r.x is not None and r.x[m+i] > 0.5]
    lb = r.fun*(1-r.mip_gap) if r.x is not None else None
    print(f"C_{n}^{d}: k_inv={r.fun} (proven LB {lb}) status={r.status} {time.time()-t0:.1f}s support={supp}"); sys.stdout.flush()

if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]))
