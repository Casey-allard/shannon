"""Seat Delta d6. Claim (consistency check of Theorem D-4 / Lemma D-2'): for Gmix the orbit-averaged dual
exposed face W = {w in TH(complement of Gmix) : <y, w> = 1} is the single point w = 1/theta (uniform);
if it were a segment, the layer-coupling direction could not lie in L_{Gmix^2} (contradicting d3c).
Control: G1 (split), where W must contain the segment (lambda/t on layer a, (1-lambda) t/7 on layer b).
Test: range of the layer-a sum of w over {w in TH(Gbar): <y,w> >= 1 - delta}."""
import sys, warnings, numpy as np, cvxpy as cp
sys.path.insert(0, ".")
from d2_gadgets import th_problem, bicirculant, T7
KW = dict(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
ya_mix, yb_mix, th_mix = 0.40708667299472579268, 0.44781934071432220271, 5.98434209596333596772
cases = {
    "Gmix": (bicirculant({1, 6}, {2, 5}, {0}), ya_mix, yb_mix, th_mix),
    "G1": (bicirculant({1, 6}, {1, 3, 4, 6}, {0}), T7 / 7, 1 / T7, T7 + 7 / T7),
}
for name, (A, ya, yb, th) in cases.items():
    Ac = 1 - A - np.eye(14, dtype=int)
    y = np.array([ya] * 7 + [yb] * 7)
    fa = np.array([1.0] * 7 + [0.0] * 7)
    for delta in (1e-5, 1e-7):
        v = []
        for s in (1, -1):
            p, w = th_problem(Ac, sense_vec=s * fa, sumlb=None)
            p = cp.Problem(p.objective, p.constraints + [y @ w >= 1 - delta])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                p.solve(**KW)
            v.append(s * p.value)
        print(f"{name} delta={delta:.0e}: layer-a mass of w in [{v[1]:.7f}, {v[0]:.7f}] span={v[0]-v[1]:.2e}"
              f"  (uniform 1/theta gives {7/th:.7f})", flush=True)
