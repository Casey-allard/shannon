"""Seat Delta d5b. Claim: the diagonal 42-core D_{0..5} of C7xC7 (theta = t^2) has a single-point
optimal face (random-functional span ~ sqrt(delta)), or not (span ~ const)."""
import sys, warnings, numpy as np, cvxpy as cp
sys.path.insert(0, ".")
from d2_gadgets import th_problem, T7
from d5_diag_scan import diag_union
KW = dict(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
A, verts = diag_union((0, 1, 2, 3, 4, 5))
th = T7 ** 2
rng = np.random.default_rng(5)
fs = [rng.standard_normal(42) for _ in range(3)]
for delta in (1e-4, 1e-6, 1e-8):
    spans = []
    for f in fs:
        v = []
        for s in (1, -1):
            p, x = th_problem(A, sense_vec=s * f, sumlb=th - delta)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                p.solve(**KW)
            v.append(s * p.value)
        spans.append(v[0] - v[1])
    print(f"delta={delta:.0e}: spans {['%.3e' % s for s in spans]}", flush=True)
