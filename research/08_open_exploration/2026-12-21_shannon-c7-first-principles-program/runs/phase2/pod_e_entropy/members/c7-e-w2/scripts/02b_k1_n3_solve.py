"""Deduped Parrilo K1 SDP at n=3, s=3/5 (SCS)."""
import json, sys, time, warnings
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
sys.path.insert(0, str(Path(__file__).resolve().parent))
from k1_n3_lib import maps_fast, constraints_fast

HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
n = 3; s = 0.6; N = 7 ** n
maps = maps_fast(n)
Kh = maps["Kh"]; orb = maps["orb_pair"]; Ktr = maps["Ktr"]
B = sp.csr_matrix((np.ones(N * N), (np.arange(N * N), orb.reshape(-1))), shape=(N * N, Kh))
A, b = constraints_fast(n, s, maps)
print("raw constraints", A.shape, flush=True)
# dedupe exact rows (round to 1e-12; coefficients are small integers and b in sums of powers of .6)
seen = {}; keep = []
for i in range(A.shape[0]):
    key = (tuple(np.round(A[i], 12)), round(float(b[i]), 12))
    if key in seen: continue
    seen[key] = i; keep.append(i)
A = A[keep]; b = b[keep]
print("unique constraints", A.shape, "build done", flush=True)
mvar = cp.Variable(); h = cp.Variable(Kh); x = cp.hstack([mvar, h])
H = cp.reshape(B @ h, (N, N), order="C")
pr = cp.Problem(cp.Maximize(mvar), [H >> 0, A @ x + b >= 0])
t0 = time.time()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        val = pr.solve(solver=cp.SCS, eps=1e-5, max_iters=20000, verbose=False)
    except Exception as e:
        print("SCS exc", e); val = None
dt = time.time() - t0
res = {"n": n, "s": s, "N": N, "Kh": Kh, "Kd_nonzero": int(maps["Kd"] - 1), "Ktr": Ktr,
       "n_ineq_raw": 2887, "n_ineq_dedup": int(A.shape[0]), "status": pr.status,
       "m_K1": (float(val) if val is not None else None), "time": dt,
       "candidate_m3_exact": "2218112/77998197", "candidate_m3": 0.028437990688425785,
       "note": "deduped K1 SDP; numeric SCS value"}
if val is not None:
    res["gap_to_candidate"] = 0.028437990688425785 - float(val)
    res["rel_gap_fraction"] = res["gap_to_candidate"] / 0.028437990688425785
    hv = np.asarray(h.value, dtype=float).reshape(-1)
    Hd = hv[orb]
    res["min_eig_H0"] = float(np.linalg.eigvalsh((Hd + Hd.T) / 2).min())
    xv = np.concatenate([[float(mvar.value)], hv])
    res["min_ineq_slack"] = float((A @ xv + b).min())
with open(OUT / "02_k1_n3_dedup.json", "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps({k: res.get(k) for k in ["n_ineq_dedup", "status", "m_K1", "gap_to_candidate", "rel_gap_fraction", "time"]}, indent=2))
print("wrote", OUT / "02_k1_n3_dedup.json", flush=True)
