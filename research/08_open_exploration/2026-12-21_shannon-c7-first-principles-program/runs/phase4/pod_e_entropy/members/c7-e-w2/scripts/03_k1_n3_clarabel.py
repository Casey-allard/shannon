"""CLARABEL on deduplicated Parrilo K1 SDP at n=3, s=3/5.
Saves h_orbit_values and reconstructed Gram orbit for replay if it solves."""
import json, sys, time, warnings
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from k1_n3_lib import maps_fast, constraints_fast

OUT = HERE.parent / "outputs"
n = 3; s = 0.6; N = 7 ** n
maps = maps_fast(n)
Kh = maps["Kh"]; orb = maps["orb_pair"]; Ktr = maps["Ktr"]
B = sp.csr_matrix((np.ones(N * N), (np.arange(N * N), orb.reshape(-1))), shape=(N * N, Kh))
A, b = constraints_fast(n, s, maps)
seen = {}; keep = []
for i in range(A.shape[0]):
    key = (tuple(np.round(A[i], 12)), round(float(b[i]), 12))
    if key not in seen:
        seen[key] = i; keep.append(i)
A = A[keep]; b = b[keep]
print("n=3 unique constraints", A.shape, flush=True)
mvar = cp.Variable(); h = cp.Variable(Kh); x = cp.hstack([mvar, h])
H = cp.reshape(B @ h, (N, N), order="C")
pr = cp.Problem(cp.Maximize(mvar), [H >> 0, A @ x + b >= 0])
t0 = time.time()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        val = pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
        status = pr.status
    except Exception as e:
        print("CLARABEL exc", repr(e), flush=True); val = None; status = "exception"
dt = time.time() - t0
res = {"n": n, "s": s, "N": N, "Kh": Kh, "Kd_nonzero": int(maps["Kd"] - 1), "Ktr": Ktr,
       "n_ineq_dedup": int(A.shape[0]), "status": status,
       "m_K1": (float(val) if val is not None else None), "time": dt,
       "candidate_m3": 0.028437990688425785, "candidate_m3_exact": "2218112/77998197"}
if val is not None:
    res["gap_to_candidate"] = 0.028437990688425785 - float(val)
    res["rel_gap_fraction"] = res["gap_to_candidate"] / 0.028437990688425785
    hv = np.asarray(h.value, dtype=float).reshape(-1)
    res["h_orbit_values_float"] = hv.tolist()
    Hd = hv[orb]
    res["min_eig_H0"] = float(np.linalg.eigvalsh((Hd + Hd.T) / 2).min())
    xv = np.concatenate([[float(mvar.value)], hv])
    res["min_ineq_slack"] = float((A @ xv + b).min())
    res["verdict"] = "numeric CLARABEL value; not a rigorous rational certificate"
with open(OUT / "03_k1_n3_clarabel.json", "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps({k: res.get(k) for k in ["status", "m_K1", "gap_to_candidate", "rel_gap_fraction", "time"]}, indent=2), flush=True)
print("wrote", OUT / "03_k1_n3_clarabel.json", flush=True)
