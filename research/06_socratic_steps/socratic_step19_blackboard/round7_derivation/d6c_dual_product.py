"""Seat Delta d6c. Claim: the dual exposed face of Gmix^2,  W = {w in TH(complement of Gmix^2):
<y(x)y, w> = 1}, is rigid in the layer-coupling direction (span ~ sqrt(delta)), i.e. the dual face does
NOT enlarge on the product although the primal face does (d3c).  Then J'(Gmix^2) has no super-Leibniz
defect beyond the factors (prediction of Theorem D-3/D-5 discussion).  Control: G1^2 (split): the dual
face contains the full layer segments, coupling range nondegenerate."""
import sys, warnings, numpy as np, cvxpy as cp
sys.path.insert(0, ".")
from d3_pair_coupling import build, LAYERS
KW = dict(solver="CLARABEL", max_iter=400, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
T7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
Y = {"Gmix": np.array([0.40708667299472579268, 0.44781934071432220271]), "G1": np.array([T7 / 7, 1 / T7])}
for name in ("G1", "Gmix"):
    spec = LAYERS[name]
    x, total, cons, orbits = build([spec, spec], complement=True)
    yy = np.array([Y[name][O[0]] * Y[name][O[1]] for O in orbits])
    f = np.array([1.0 if O[0] == O[1] else -1.0 for O in orbits])
    for delta in (1e-4, 1e-6):
        v, st = [], []
        for s in (1, -1):
            p = cp.Problem(cp.Maximize(s * (f @ x)), cons + [49 * (yy @ x) >= 1 - delta])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                p.solve(**KW)
            v.append(s * p.value); st.append(p.status)
        print(f"{name}^2 dual face, delta={delta:.0e}: coupling of w in [{v[1]:.7f},{v[0]:.7f}] span={v[0]-v[1]:.2e} {st}", flush=True)
