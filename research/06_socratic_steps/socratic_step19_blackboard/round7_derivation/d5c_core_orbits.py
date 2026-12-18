"""Seat Delta d5c. Claim: the orbit-averaged optimal face of the diagonal 42-core D_{0..5} is
2-dimensional in the plane sum = t^2 (then it contains points with x/theta rational, i.e. the core is
Galois-proportional and harmless by R11).  Test: extreme values of the orbit sums
s_{05} = sum over D0 u D5, s_{14}, s_{23} over the face (delta = 1e-7), and a 2D check: the three
points maximising s05, s14, s23 are affinely independent in the plane."""
import sys, warnings, numpy as np, cvxpy as cp
sys.path.insert(0, ".")
from d2_gadgets import th_problem, T7
from d5_diag_scan import diag_union
KW = dict(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
A, verts = diag_union((0, 1, 2, 3, 4, 5))
th = T7 ** 2
def ind(ds):
    return np.array([1.0 if d in ds else 0.0 for (i, d) in verts])
fun = {"s05": ind({0, 5}), "s14": ind({1, 4}), "s23": ind({2, 3})}
pts = {}
for delta in (1e-6, 1e-8):
    for name, f in fun.items():
        for s in (1, -1):
            p, x = th_problem(A, sense_vec=s * f, sumlb=th - delta)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                p.solve(**KW)
            xv = np.array(x.value).ravel()
            pts[(delta, name, s)] = np.array([fun[k] @ xv for k in ("s05", "s14", "s23")])
        print(f"delta={delta:.0e} {name}: range [{pts[(delta,name,-1)][list(fun).index(name)]:.6f}, "
              f"{pts[(delta,name,1)][list(fun).index(name)]:.6f}]", flush=True)
    P = np.array([pts[(delta, n, s)] for n in fun for s in (1, -1)])
    Q = P[:, :2] - P[0, :2]
    print(f"   orbit-sum points (s05,s14,s23):\n{np.round(P, 6)}\n   2D rank (sv of differences): "
          f"{np.round(np.linalg.svd(Q, compute_uv=False), 6)}", flush=True)
