"""Seat Delta d3b: solver-accuracy probe for the symmetry-reduced Gmix^2 SDP (claim: theta(Gmix^2)=theta(Gmix)^2;
which solver settings reach 1e-8 agreement)."""
import sys, time, warnings
import numpy as np, cvxpy as cp
sys.path.insert(0, ".")
from d3_pair_coupling import build, LAYERS
spec = LAYERS["Gmix"]
for kw in [dict(solver="CLARABEL"), dict(solver="CLARABEL", max_iter=400, tol_gap_abs=1e-10, tol_gap_rel=1e-10,
           tol_feas=1e-10, tol_ktratio=1e-8, equilibrate_max_iter=50)]:
    for specs in ([spec], [spec, spec]):
        x, total, cons, orb = build(specs)
        p = cp.Problem(cp.Maximize(total), cons)
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            p.solve(**kw)
        print(len(specs), kw.get("max_iter"), p.status, f"{p.value:.12f}", f"{time.time()-t0:.1f}s", flush=True)
print("theta^2 from 1-factor (last run):")
