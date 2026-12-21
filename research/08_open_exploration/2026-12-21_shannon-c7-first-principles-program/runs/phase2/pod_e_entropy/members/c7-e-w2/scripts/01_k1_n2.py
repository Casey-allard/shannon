"""Reproduce Parrilo K1 copositive SDP at n=2 (fresh derivation/implementation)."""
import json, math, time, sys, warnings
from pathlib import Path
import numpy as np
import cvxpy as cp
sys.path.insert(0, str(Path(__file__).resolve().parent))
from k1_lib import orbit_maps, build_k1_constraints, orbit_indicator_vectors, w_vector

HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
n = 2; N = 7 ** n
t0 = time.time(); maps = orbit_maps(n, verbose=True); print("orbit maps time", time.time() - t0, flush=True)
Kh = maps["Kh"]; orb = maps["orb_pair"]
B = orbit_indicator_vectors(n, maps)   # (N*N, Kh)
cand = {0.56: 0.0911629981345412, 0.58: 0.09226538771089599, 0.6: 0.09325707016762995}
res = {}
for s in [0.56, 0.58, 0.6]:
    A, b = build_k1_constraints(n, s, maps)
    mvar = cp.Variable()
    h = cp.Variable(Kh)
    Hvec = B @ h
    H = cp.reshape(Hvec, (N, N), order="C")
    x = cp.hstack([mvar, h])
    cons = [H >> 0, A @ x + b >= 0]
    pr = cp.Problem(cp.Maximize(mvar), cons)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            val = pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        except Exception as e:
            print("CLARABEL failed", e)
            val = pr.solve(solver=cp.SCS, eps=1e-8, max_iters=50000)
    dt = time.time() - t0
    hv = np.array(h.value).reshape(-1)
    Hd = np.zeros((N, N))
    for i in range(N):
        for j in range(N): Hd[i, j] = hv[orb[i, j]]
    xv = np.concatenate([[float(mvar.value)], hv])
    slack = A @ xv + b
    res[str(s)] = {"m_K1": float(mvar.value), "status": pr.status, "time": dt,
                   "candidate": cand[s], "gap": cand[s] - float(mvar.value),
                   "rel_gap_fraction": (cand[s] - float(mvar.value)) / cand[s],
                   "min_eig_H0": float(np.linalg.eigvalsh(Hd).min()),
                   "min_ineq_slack": float(slack.min()),
                   "n_ineq": int(A.shape[0]), "Kh": Kh,
                   "prior_Stage30_m_K1_at_0.6": 0.092765171}
    print("s=%.2f m_K1=%.9f cand=%.9f gap=%.3e rel=%.4f%% status=%s time=%.1fs mineigH=%.2e minslack=%.2e"
          % (s, res[str(s)]["m_K1"], cand[s], res[str(s)]["gap"], 100*res[str(s)]["rel_gap_fraction"],
             pr.status, dt, res[str(s)]["min_eig_H0"], res[str(s)]["min_ineq_slack"]), flush=True)
with open(OUT / "01_k1_n2.json", "w") as f:
    json.dump({"n": n, "Kh": Kh, "Kd": maps["Kd"], "Ktr": maps["Ktr"], "results": res,
               "note": "Fresh K1 derivation; 181 H-orbit variables matches Stage-30 receipt. Numeric SDP values."}, f, indent=2)
print("wrote", OUT / "01_k1_n2.json")
