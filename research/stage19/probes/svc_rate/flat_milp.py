#!/usr/bin/env python3
"""Minimum dimension of an EXACTLY FLAT translation-invariant strict colouring of H_d:
f = sum c_s cos(2pi s.z/7), sum c = 1, f(z) = -eps (same eps) for all z in E={0,+-1}^d\\0, eps >= eps_min.
Flat colourings are closed under the umbrella product with re-tuning (B=eps_b, C=eps_a):
   k^flat_{a+b}+1 <= (k^flat_a+1)(k^flat_b+1),  hence lim k_d^{1/d} <= (k^flat_d+1)^{1/d} for every d.
MILP via scipy/HiGHS.  usage: flat_milp.py d timelimit [eps_min]"""
import sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
sys.path.insert(0, '.')
from ls_support import setup

d, tl = int(sys.argv[1]), float(sys.argv[2])
emin = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-4
R, Z, C = setup(d); e, N = C.shape
# vars: c (N), y (N), eps (1)
nv = 2*N + 1
A_eq = np.hstack([C, np.zeros((e, N)), np.ones((e, 1))])          # C c + eps = 0
A_sum = np.r_[np.ones(N), np.zeros(N), 0.0][None, :]               # sum c = 1
A_link = np.hstack([np.eye(N), -np.eye(N), np.zeros((N, 1))])      # c - y <= 0
cons = [LinearConstraint(A_eq, 0, 0), LinearConstraint(A_sum, 1, 1), LinearConstraint(A_link, -np.inf, 0)]
cost = np.r_[np.zeros(N), 2*np.ones(N), 0.0]
integ = np.r_[np.zeros(N), np.ones(N), 0]
lb = np.r_[np.zeros(2*N), emin]; ub = np.r_[np.ones(2*N), 1.0]
t0 = time.time()
r = milp(cost, constraints=cons, integrality=integ, bounds=Bounds(lb, ub), options={"time_limit": tl, "disp": False})
print(f"d={d} status={r.status} msg={r.message}")
if r.x is not None:
    x = r.x; S = [i for i in range(N) if x[N+i] > 0.5]
    lbd = r.fun*(1-r.mip_gap) if hasattr(r, 'mip_gap') and r.mip_gap is not None else None
    print(f"flat k <= {r.fun:.0f} (proven LB {lbd}) eps={x[-1]:.6g}  rate (k+1)^(1/d)={(r.fun+1)**(1/d):.4f}  {time.time()-t0:.1f}s")
    print("support:", [(tuple(int(a) for a in R[i]), round(float(x[i]), 6)) for i in S])
    f = C[:, S] @ x[S]
    print("check max/min f on E:", f.max(), f.min())
