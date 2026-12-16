"""Seat Delta d3c.  Claim checked: the layer-coupling range over the delta-optimal face of Gmix^2 is
NONDEGENERATE (span ~ const as delta -> 0) rather than ~ sqrt(delta).  Control: G1^2 (split, must be
degenerate).  Also the single-gadget face of Gmix (random functionals) for uniqueness."""
import sys, time, warnings
import numpy as np, cvxpy as cp
sys.path.insert(0, ".")
from d3_pair_coupling import build, LAYERS
KW = dict(solver="CLARABEL", max_iter=400, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10,
          tol_ktratio=1e-8)
def solve(p):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        p.solve(**KW)
    return p.status
name = sys.argv[1]
spec = LAYERS[name]
x1, tot1, c1, _ = build([spec]); p = cp.Problem(cp.Maximize(tot1), c1); solve(p); th = p.value
print(f"{name}: theta={th:.12f}", flush=True)
x, total, cons, orbits = build([spec, spec])
f = np.array([1.0 if O[0] == O[1] else -1.0 for O in orbits])
for delta in (1e-3, 1e-4, 1e-5):
    vals, sts = [], []
    for s in (1, -1):
        p = cp.Problem(cp.Maximize(s * (f @ x)), cons + [total >= th * th - delta]); sts.append(solve(p)); vals.append(s * p.value)
    print(f"  delta={delta:.0e}: span={vals[0]-vals[1]:.4e}  [{vals[1]:.6f},{vals[0]:.6f}] {sts}", flush=True)
