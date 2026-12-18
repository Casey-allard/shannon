#!/usr/bin/env python3
"""Wedge C C1 Task 3 kill-switch: UPPER bound on the Z_2 Box-index of H_d = C_7^{boxtimes d}.

Lemma 3A.0 (Stage18UB.lean): strict vector colouring of H in R^k (<v_x,v_y> < 0 on EDGES of H)
=> ind_{Z2}(Box(H)) + 2 <= k + 1.
So if H_d admits strict vector colourings in dimension k_d with k_d^{1/d} -> c < 7/vartheta(C_7)
= 2.109916, the topological chi route can NEVER certify Theta(C_7) < vartheta(C_7).

Translation-invariant exact MILP (same engine as wc_phibox_cayley_milp.py but with the edge set
A = {0,+-1}^d minus 0 instead of the non-edge set).  Also prints the umbrella-tensor bound 3^d - 1.
"""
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
    print(f"C_{n}^{d}: k_inv={r.fun} (proven LB {lb}) status={r.status} {time.time()-t0:.1f}s  "
          f"k^(1/d)={r.fun**(1/d):.4f}  umbrella 3^d-1={3**d-1}  needed>(n/theta)^d")
    print("   support:", supp); sys.stdout.flush()

if __name__ == "__main__":
    for n, d, tl in [(7, 1, 5), (7, 2, 5), (7, 3, 20), (5, 2, 5), (5, 3, 15)]:
        run(n, d, tl)
