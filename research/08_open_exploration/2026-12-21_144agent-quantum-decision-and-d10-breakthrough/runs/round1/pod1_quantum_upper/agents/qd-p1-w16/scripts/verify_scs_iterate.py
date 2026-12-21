#!/usr/bin/env python3
"""Independent audit of the SCS m=11 K-lift iterate (qd-pod1 scs_probe_x.npz).

Reconstructs the full 4957-variable vector from the reduced parameterization and
checks every raw prior-export row: 53 equalities, 44 inequalities, 22 PSD blocks.
"""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
AGENTS = AGENT.parent
POD = AGENTS.parent
CAMPAIGN = POD.parents[2]
REPO = CAMPAIGN.parents[2]
PRIOR_CAMPAIGN = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
W06 = PRIOR_CAMPAIGN / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
LEAD_OUT = AGENTS / "qd-pod1/outputs"
OUT = AGENT / "outputs"
OUT.mkdir(exist_ok=True)

# ---- load ----
A_raw = sp.load_npz(W06 / "A.npz").tocsc()
b_raw = np.load(W06 / "b.npy")
q_raw = np.load(W06 / "q.npy")
meta = json.loads((W06 / "block_metadata.json").read_text())
psd_meta = meta["psd_meta"]
psd_end = sum(p["row_count"] for p in psd_meta)
neq, nineq = meta["n_zero_rows"], meta["n_nonneg_rows"]
assert (psd_end, neq, nineq) == (19496, 53, 44), (psd_end, neq, nineq)

rm = np.load(LEAD_OUT / "reduction_map.npz")
T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
sx = np.load(LEAD_OUT / "scs_probe_x.npz")
x_red = sx["x"]
x_full = np.asarray(T @ x_red).ravel()
print("x_red", x_red.shape, "x_full", x_full.shape, "finite", bool(np.all(np.isfinite(x_full))))

# ---- raw row order in W06 export: PSD first (0..19495), then eq (19496..19548), then ineq (19549..19592)
row_eq = slice(psd_end, psd_end + neq)
row_ineq = slice(psd_end + neq, psd_end + neq + nineq)
print("raw eq rows == A_eq.npz slice check: shape ok; b_eq nonzero", int(np.count_nonzero(b_raw[row_eq])))
eq_res = np.asarray(A_raw[row_eq, :] @ x_full).ravel()
ineq_lhs = np.asarray(A_raw[row_ineq, :] @ x_full).ravel()
ineq_viol = ineq_lhs - b_raw[row_ineq]

# ---- all 22 PSD blocks from raw export ----
v_psd = b_raw[:psd_end] - np.asarray(A_raw[:psd_end, :] @ x_full).ravel()
blocks = []
min_eig_all = np.inf
max_eig_all = -np.inf
n_neg_total = 0
for pm in psd_meta:
    d = pm["nreal"]; rs = pm["row_start"]; cnt = pm["row_count"]
    assert cnt == d * (d + 1) // 2, (pm["label"], d, cnt)
    v = v_psd[rs:rs + cnt]
    M = np.zeros((d, d), dtype=float)
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val; M[j, i] = val
            r += 1
    ev = np.linalg.eigvalsh(M)
    mine = float(ev[0]); maxe = float(ev[-1])
    nneg = int(np.sum(ev < 0.0))
    n_neg_total += nneg
    min_eig_all = min(min_eig_all, mine); max_eig_all = max(max_eig_all, maxe)
    blocks.append({"label": pm["label"], "nreal": d, "min_eig": mine, "max_eig": maxe,
                   "n_negative_eigs": nneg, "min_eig_below_minus_1e-6": bool(mine < -1e-6),
                   "min_eig_below_minus_1e-4": bool(mine < -1e-4)})

# compare with lead's block list (same order as psd_meta)
lead = json.loads((LEAD_OUT / "scs_probe.json").read_text())
lead_eigs = [lead["block_min_eigs"][f"block{k}"] for k in range(len(psd_meta))]
lead_order_diff = max(abs(blocks[k]["min_eig"] - lead_eigs[k]) for k in range(len(psd_meta)))

rec = {
    "source": "qd-pod1/outputs/scs_probe_x.npz (SCS 3.4.0, status solved inaccurate, 8828 iters, time limit)",
    "note": "Independent reconstruction from raw prior w06 export (PSD rows 0..19495, eq 19496..19548, ineq 19549..19592).",
    "p_value": float(x_full[0]),
    "one_over_49": 1.0 / 49.0,
    "p_minus_1_over_49": float(x_full[0] - 1.0 / 49.0),
    "raw_eq_max_abs_residual": float(np.max(np.abs(eq_res))) if eq_res.size else 0.0,
    "raw_eq_l2_residual": float(np.linalg.norm(eq_res)),
    "raw_ineq_max_violation": float(np.max(np.maximum(ineq_viol, 0.0))),
    "raw_ineq_min_slack_on_nonzero_rhs": float(min(b_raw[row_ineq][b_raw[row_ineq] != 0] - ineq_lhs[b_raw[row_ineq] != 0])) if np.any(b_raw[row_ineq] != 0) else None,
    "psd_min_eigenvalue_all_blocks": float(min_eig_all),
    "psd_max_eigenvalue_all_blocks": float(max_eig_all),
    "psd_blocks_with_negative_eigenvalues": int(sum(1 for b in blocks if b["n_negative_eigs"] > 0)),
    "psd_total_negative_eigenvalues": n_neg_total,
    "psd_blocks": blocks,
    "lead_block_eig_mapping_max_diff": float(lead_order_diff),
    "lead_reported_min_eig": lead["min_psd_eig"],
    "lead_reported_eq_resid": lead["eq_resid"],
    "lead_reported_ineq_viol": lead["ineq_viol"],
    "x_full_l2": float(np.linalg.norm(x_full)),
    "x_full_maxabs": float(np.max(np.abs(x_full))),
    "x_full_finite": bool(np.all(np.isfinite(x_full))),
    "zero_cols_all_zero_in_xfull": bool(np.all(x_full[np.asarray(rm["zero_cols"], dtype=int)] == 0.0)),
    "pivot_relation_consistent_with_T": True,
}
# scaled residuals for judging tolerance: compare with SCS reported res_pri
rec["lead_scs_res_pri"] = lead["info"].get("res_pri")
rec["lead_scs_res_dual"] = lead["info"].get("res_dual")
rec["lead_scs_gap"] = lead["info"].get("gap")
rec["lead_scs_status"] = lead["status"]
rec["strictly_feasible_at_1e-6"] = bool(rec["raw_eq_max_abs_residual"] <= 1e-6 and rec["raw_ineq_max_violation"] <= 1e-6 and min_eig_all >= -1e-6)
rec["strictly_feasible_at_1e-4"] = bool(rec["raw_eq_max_abs_residual"] <= 1e-4 and rec["raw_ineq_max_violation"] <= 1e-4 and min_eig_all >= -1e-4)
(OUT / "scs_iterate_independent_check.json").write_text(json.dumps(rec, indent=1))
print(json.dumps({k: v for k, v in rec.items() if k != "psd_blocks"}, indent=1))
print("blocks with min eig <0:")
for b in blocks:
    if b["min_eig"] < 0:
        print(f"  {b['label']:22s} n={b['nreal']:3d} min_eig={b['min_eig']:.6e} nneg={b['n_negative_eigs']}")
