"""CLARABEL on deduplicated K1 n=2 SDPs at s=.56,.58,.60; plus attempt of extra
valid K1 cut idea is recorded verbatim."""
import json, sys, time, warnings
from pathlib import Path
import numpy as np
import cvxpy as cp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from k1_lib import orbit_maps, build_k1_constraints, orbit_indicator_vectors, w_vector

OUT = HERE.parent / "outputs"
n = 2; N = 49
maps = orbit_maps(n); Kh = maps["Kh"]; orb = maps["orb_pair"]
B = orbit_indicator_vectors(n, maps)
cand = {0.56: 0.0911629981345412, 0.58: 0.09226538771089599, 0.6: 0.09325707016762995}
res = {}
for s in [0.56, 0.58, 0.6]:
    A, b = build_k1_constraints(n, s, maps)
    # exact dedupe
    seen = {}; keep = []
    for i in range(A.shape[0]):
        key = (tuple(np.round(A[i], 12)), round(float(b[i]), 12))
        if key not in seen:
            seen[key] = i; keep.append(i)
    A = A[keep]; b = b[keep]
    mvar = cp.Variable(); h = cp.Variable(Kh); x = cp.hstack([mvar, h])
    H = cp.reshape(B @ h, (N, N), order="C")
    pr = cp.Problem(cp.Maximize(mvar), [H >> 0, A @ x + b >= 0])
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tok = False
        try:
            val = pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        except Exception as e:
            print("clarabel exc", e, flush=True); val = None
    dt = time.time() - t0
    res[str(s)] = {"m_K1": float(val) if val is not None else None, "status": pr.status,
                   "time": dt, "n_ineq_unique": int(A.shape[0]),
                   "candidate": cand[s],
                   "gap": (cand[s] - float(val)) if val is not None else None}
    print("n=2 dedup CLARABEL s=%.2f val=%s status=%s time=%.2fs unique=%d" % (s, val, pr.status, dt, len(keep)), flush=True)
(OUT / "02_k1_n2_dedup_clarabel.json").write_text(json.dumps(res, indent=2))
print("wrote", OUT / "02_k1_n2_dedup_clarabel.json")
