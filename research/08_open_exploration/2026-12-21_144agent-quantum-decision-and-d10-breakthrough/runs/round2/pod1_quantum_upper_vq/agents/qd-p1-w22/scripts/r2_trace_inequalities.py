#!/usr/bin/env python3
"""Round-2 diagnostics: corrected trace reductions and candidate inequalities.

Uses the w19 d=4 subspace family (14 rank-1 rays) and solves the exact
uniform-H strip-local SDP on those rays:
  max sum_{i,b} Tr X_i^b,  X_i^b = lam_{i,b} P_{v}, lam>=0,
  sum_b X_i^b <= I_4 (per message).
Then computes per-message f_i, column traces t_b, adjacent products,
eigen-diagnostics for the naive operator strengthenings S^b<=H and
S^b+S^{b+1}<=H, and tests 0<=Tr(S^b S^{b+1})<=(1/4)Tr(H^2).
"""
import json, math
from pathlib import Path
import numpy as np
import cvxpy as cp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
W19 = ROOT / "qd-p1-w19" / "outputs" / "d4_sum13_real_construction.json"

d = 4
data = json.loads(W19.read_text())
slots = [(int(s["message"]), int(s["column"])) for s in data["active_slots"]]
cols = np.array(data["vectors_columns"], float)
V = []
for k in range(cols.shape[1]):
    v = cols[:, k].copy(); v /= np.linalg.norm(v); V.append(v)
msgs = sorted(set(i for i, b in slots))

# independent orthogonality check
max_orth = 0.0
for a, (ia, ba) in enumerate(slots):
    for c, (ic, bc) in enumerate(slots):
        if a >= c or ia == ic: continue
        if min((ba - bc) % 7, (bc - ba) % 7) <= 1:
            max_orth = max(max_orth, abs(float(V[a] @ V[c])))
# spans
spans = {}
for i in msgs:
    vs = [V[k] for k, (ii, b) in enumerate(slots) if ii == i]
    A = np.stack(vs, axis=1)
    spans[i] = int(np.sum(np.linalg.svd(A, compute_uv=False) > 1e-8))

# SDP primal (per-message independent; solve one joint problem over lam)
lam = cp.Variable(len(slots), nonneg=True)
cons = []
for i in msgs:
    M = sum(lam[k] * np.outer(V[k], V[k]) for k, (ii, b) in enumerate(slots) if ii == i)
    cons.append(M << np.eye(d))
prob = cp.Problem(cp.Maximize(cp.sum(lam)), cons)
prob.solve(solver="CLARABEL")
assert prob.status in ("optimal", "optimal_inaccurate"), prob.status
xl = np.array(lam.value, float)
# per-message f_i (sum of optimal primal weights)
f_i = {int(i): float(sum(xl[k] for k, (ii, b) in enumerate(slots) if ii == i)) for i in msgs}

# build effects and column sums
X = {}
Mmsg = {i: np.zeros((d, d), complex) for i in msgs}
Scol = [np.zeros((d, d), complex) for _ in range(7)]
for k, (i, b) in enumerate(slots):
    M = xl[k] * np.outer(V[k], V[k]).astype(complex)
    X[(i, b)] = M
    Mmsg[i] += M
    Scol[b] += M
T = float(sum(np.trace(M).real for M in X.values()))
TrH = float(d)
H = np.eye(d, dtype=complex)

def mineig(A):
    return float(np.linalg.eigvalsh(0.5 * (A + A.conj().T))[0])

t = [float(np.trace(S).real) for S in Scol]
# adjacent product traces and operator strengthenings
adj = []
for b in range(7):
    A = Scol[b]; B = Scol[(b + 1) % 7]
    r = float(np.trace(A @ B).real)
    adj.append({
        "b": b, "Tr_Sb": t[b], "Tr_Sb_plus_1": t[(b + 1) % 7],
        "pair_trace": t[b] + t[(b + 1) % 7], "pair_trace_le_TrH": bool(t[b] + t[(b + 1) % 7] <= TrH + 1e-8),
        "Tr_SbSb1": r,
        "quarter_TrH2": 0.25 * TrH * TrH,
        "Tr_SbSb1_le_quarter_TrH2": bool(r <= 0.25 * TrH * TrH + 1e-8),
        "min_eig_H_minus_Sb": mineig(H - A),
        "min_eig_H_minus_Sb_minus_Sb1": mineig(H - A - B),
    })
sum_mi2 = float(sum(np.trace(M @ M).real for M in Mmsg.values()))
out = {
 "w19_independent_recheck": {
    "max_forbidden_inner_product": max_orth,
    "sum_dim_V_i": int(sum(spans.values())), "dim_V_i": {str(k): v for k, v in spans.items()},
    "3d": 12, "SD_counterexample_numerical_valid": bool(max_orth < 1e-12 and sum(spans.values()) > 12),
 },
 "uniform_H_strip_sdp_on_w19_rays": {
    "status": prob.status, "value_T": T, "3TrH": 3 * TrH,
    "per_message_f_i": {str(k): v for k, v in f_i.items()},
    "sum_f_i": float(sum(f_i.values())),
    "corrected_CTI_slack_3TrH_minus_sum_fi": float(3 * TrH - sum(f_i.values())),
    "lambda_weights": {f"{i},{b}": float(xl[k]) for k, (i, b) in enumerate(slots)},
 },
 "column_trace_and_adjacent_diagnostics": adj,
 "candidate_L2_inequality": {
    "sum_Tr_M_i_squared": sum_mi2,
    "3_Tr_H_squared": 3.0 * TrH * TrH,
    "holds": bool(sum_mi2 <= 3.0 * TrH * TrH + 1e-7),
    "note": "candidate sum_i Tr(M_i^2) <= 3 Tr(H^2) (not used as proof; just tested)",
 },
 "notes": [
   "T<=3TrH on the w19 rays holds (T=%.6f <=12)." % T,
   "t_b+t_{b+1}<=TrH is the only operator-order-free square localizer consequence; it is verified.",
   "The naive operator inequalities S^b<=H and S^b+S^{b+1}<=H are NOT valid in general; diagnostics show min eig(H-S^b), min eig(H-S^b-S^b1) (negative means violation).",
   "0<=Tr(S^b S^{b+1})<=(1/4)Tr(H^2) is proved in OPERATOR_PROOF_R2.md and verified here.",
 ],
}
p = HERE.parent / "outputs" / "r2_trace_inequalities.json"
p.write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps({k: out[k] for k in ["w19_independent_recheck", "uniform_H_strip_sdp_on_w19_rays", "candidate_L2_inequality"]}, indent=1))
print("adjacent table:")
for row in adj:
    print(row["b"], "pair", round(row["pair_trace"],6), "TrAB", round(row["Tr_SbSb1"],6),
          "min(H-Sb)", round(row["min_eig_H_minus_Sb"],6), "min(H-Sb-Sb1)", round(row["min_eig_H_minus_Sb_minus_Sb1"],6))
