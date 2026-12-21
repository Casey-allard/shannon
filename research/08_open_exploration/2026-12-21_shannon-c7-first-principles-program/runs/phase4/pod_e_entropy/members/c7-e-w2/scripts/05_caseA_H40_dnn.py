"""Case A (0 isolated in support) reduction: m_A = m_H40/(1+m_H40).
Certify Case A has no minimizer <= candidate if DNN lower bound on H40 exceeds
candidate/(1-candidate).  H40 = 49 states minus closed confusability N[0]."""
import json, sys, time, warnings
from pathlib import Path
import numpy as np
import cvxpy as cp
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
s = 0.6
W1 = np.zeros((7, 7))
for i in range(7):
    W1[i, i] = 1.0; W1[i, (i + 1) % 7] = s; W1[i, (i - 1) % 7] = s
W = np.kron(W1, W1)
N0 = [x0 * 7 + x1 for x0 in (0, 1, 6) for x1 in (0, 1, 6)]
H40 = [i for i in range(49) if i not in N0]
assert len(H40) == 40
Wr = W[np.ix_(H40, H40)]
n = 40
# primal DNN
X = cp.Variable((n, n), symmetric=True)
pr = cp.Problem(cp.Minimize(cp.sum(cp.multiply(Wr, X))), [X >> 0, X >= 0, cp.sum(X) == 1])
t0 = time.time()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        vp = pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        sp_status = pr.status
    except Exception as e:
        print("clarabel primal exc", repr(e), flush=True)
        vp = pr.solve(solver=cp.SCS, eps=1e-7, max_iters=50000); sp_status = pr.status
dtp = time.time() - t0
# dual: max t s.t. Wr - tJ = Z + Y, Z>=0 PSD, Y>=0
Z = cp.Variable((n, n), symmetric=True); Y = cp.Variable((n, n), nonneg=True); t = cp.Variable()
du = cp.Problem(cp.Maximize(t), [Wr - t * np.ones((n, n)) - Y == Z, Z >> 0])
t0 = time.time()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        vd = du.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        sd_status = du.status
    except Exception as e:
        print("clarabel dual exc", repr(e), flush=True)
        vd = du.solve(solver=cp.SCS, eps=1e-7, max_iters=50000); sd_status = du.status
dtd = time.time() - t0
mc = 143104 / 1534511
mH_needed = mc / (1 - mc)
res = {"H40_states": H40, "n": 40, "s": s, "DNN_primal": float(vp), "DNN_dual": float(vd),
       "status_primal": sp_status, "status_dual": sd_status,
       "time_primal": dtp, "time_dual": dtd,
       "candidate_m2": mc, "mH_needed_for_caseA_to_beat_candidate": mH_needed,
       "caseA_min_if_mH": float(vd / (1 + vd)),
       "caseA_ruled_out_below_candidate": bool(vd > mH_needed),
       "note": "DNN dual value is a numeric lower bound on m_H40; case A reduction m_A=m_H/(1+m_H) exact."}
(OUT / "05_caseA_H40_dnn.json").write_text(json.dumps(res, indent=2))
print(json.dumps({k: res[k] for k in ["DNN_primal","DNN_dual","mH_needed_for_caseA_to_beat_candidate","caseA_ruled_out_below_candidate","time_primal","time_dual"]}, indent=2))
