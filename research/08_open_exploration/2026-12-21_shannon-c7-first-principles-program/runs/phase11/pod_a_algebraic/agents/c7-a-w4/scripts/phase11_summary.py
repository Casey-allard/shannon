#!/usr/bin/env python3
"""Phase 11 summary: exact rational KKT data at s=.56/.58/.60, K1 and DNN
lower bounds, structural invariants of the n=2 candidate."""
import json
import math
from fractions import Fraction as F
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = None
for q in HERE.parents:
    if (q / "runs" / "phase9").is_dir() and (q / "runs" / "phase2").is_dir():
        CAMPAIGN = q
        break
assert CAMPAIGN is not None
N2 = CAMPAIGN / "runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"
K1 = CAMPAIGN / "runs/phase2/pod_e_entropy/members/c7-e-w2/outputs/01_k1_n2.json"
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
DNN = 1 / THETA ** 2

with open(N2) as fh:
    rows = json.load(fh)
with open(K1) as fh:
    k1 = json.load(fh)


def Wmat(s):
    W = np.eye(7)
    for i in range(7):
        W[i, (i + 1) % 7] = s
        W[i, (i - 1) % 7] = s
    return np.kron(W, W)


out = {"theta": THETA, "DNN_theta_minus2": DNN, "rows": []}
for s in [0.56, 0.58, 0.6]:
    o = [r for r in rows if abs(r["s"] - s) < 1e-12][0]
    p = np.array(o["p"], float)
    p = p / p.sum()
    M = Wmat(s)
    m_self = float(p @ M @ p)
    P = p.reshape(7, 7)
    # exact rational representation from prior CSV ints
    ex = o.get("exact", {})
    m_exact = None
    if "m_num" in ex:
        m_exact = F(ex["m_num"], ex["m_den"])
    k1v = k1["results"][str(s)]["m_K1"]
    row = dict(
        s=s, m_candidate=float(o["m"]), m_candidate_self=float(m_self),
        m_exact=str(m_exact) if m_exact is not None else None,
        m_exact_float=float(m_exact) if m_exact is not None else None,
        support_size=int(o["support_size"]),
        min_weight=float(min(v for v in p if v > 1e-14)),
        on_support_residual=float(o["on_support_residual"]),
        min_off_support_slack=float(o["min_off_support_slack"]),
        lam_min_W_tangent=float(o["lam_min_W_tangent"]),
        lam_min_K_T=float(o["lam_min_K_T"]),
        rank_P=int(np.linalg.matrix_rank(P, tol=1e-8)),
        max_asymmetry_P=float(np.max(np.abs(P - P.T))),
        energy_transpose_diff=float(abs(p @ (Wmat(s) @ p) - p.reshape(7, 7).T.ravel() @ M @ p.reshape(7, 7).T.ravel())),
        K1_lower=float(k1v),
        DNN_lower=float(DNN),
        gap_candidate_minus_K1=float(float(o["m"]) - k1v),
        gap_candidate_minus_DNN=float(float(o["m"]) - DNN),
        K1_certified_within_1e6=bool(float(o["m"]) - k1v <= 1e-6),
        unique_weights=sorted(set(np.round([v for v in p if v > 1e-12], 9).tolist())),
        weight_counts=sorted([int(c) for c in np.unique(np.round([v for v in p if v > 1e-12], 9), return_counts=True)[1]]),
    )
    out["rows"].append(row)
    print(json.dumps(row, indent=1))

# summary structural facts at s=.56: translation average energy
s = 0.56
o = [r for r in rows if abs(r["s"] - s) < 1e-12][0]
P = np.array(o["p"], float).reshape(7, 7)
P /= P.sum()
pavg = np.ones(49) / 49.0
out["translation_average_energy_s056"] = float(pavg @ Wmat(s) @ pavg)
out["candidate_energy_s056"] = float(o["m"])
out["translation_average_is_worse"] = bool(out["translation_average_energy_s056"] > out["candidate_energy_s056"])
with open(HERE.parent / "outputs" / "phase11_summary.json", "w") as f:
    json.dump(out, f, indent=1)
print("DONE")
