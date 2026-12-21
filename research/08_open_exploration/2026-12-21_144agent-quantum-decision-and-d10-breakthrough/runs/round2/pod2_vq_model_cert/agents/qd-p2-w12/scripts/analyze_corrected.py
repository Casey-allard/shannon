#!/usr/bin/env python3
"""Fast dual/Farkas-side analysis of the sign-corrected V_Q model and the
lead corrected-model SCS receipt (primal x only).

Checks:
  * p=x[0] vs cap 1/49; primal eq/ineq/PSD residuals on the corrected model;
  * VQ block slack = +svec(K_V(x)) and its eigenvalues at:
      - lead corrected SCS x (valid model),
      - round-1 no-VQ SCS candidate xold,
      - round-1 wrong-sign VQ probe x (which imposed K_V<=0);
  * dual-bound sign and status from lead JSON: D = -dobj = b^T y; exclusion
    requires D=0 exactly; D~1/49 is vacuous.
Writes outputs/corrected_model_analysis.json.  Diagnostic only.
"""
import json, math
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
M = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
LEAD = CAMPAIGN / "runs/round2/pod2_vq_model_cert/agents/qd-pod2/outputs"
P1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1"


def unpack(v, dims):
    mats = []
    off = 0
    for d in dims:
        mat = np.zeros((d, d))
        rr = off
        for i in range(d):
            for j in range(i, d):
                val = v[rr] / math.sqrt(2.0) if i != j else v[rr]
                mat[i, j] = val
                mat[j, i] = val
                rr += 1
        mats.append(mat)
        off = rr
    return mats


def eig_range(mats):
    evs = [np.linalg.eigvalsh(0.5 * (m + m.T)) for m in mats]
    return {"min_eig": float(min(e[0] for e in evs)),
            "max_eig": float(max(e[-1] for e in evs)),
            "block_min_eigs": [float(e[0]) for e in evs],
            "block_max_eigs": [float(e[-1]) for e in evs]}


with open(M / "VQ_psd_labels.json") as f:
    plab = json.load(f)
labels = plab["labels"]
dims = np.load(M / "VQ_psd_dims.npy").tolist()
Apsd = sp.load_npz(M / "VQ_full_Apsd_rowmajor.npz").tocsr()
Aineq = sp.load_npz(M / "VQ_full_Aineq44.npz").tocsr()
Aeq = sp.load_npz(M / "VQ_full_Aeq749.npz").tocsr()
bpsd = np.load(M / "VQ_full_bpsd.npy")
bineq = np.load(M / "VQ_full_bineq.npy")
q = np.load(M / "VQ_full_q.npy")
# sign verification
with np.load(P1 / "outputs/vq_blocks.npz") as zz:
    Rstack = np.vstack([np.asarray(zz[f"R{k}"], dtype=np.float64) for k in range(10)])
Dsign = Apsd[19496:, :] + sp.csr_matrix(Rstack)
sign_maxabs = float(np.max(np.abs(Dsign.data))) if Dsign.nnz else 0.0
sign_fro = float(sp.linalg.norm(Dsign))
Avq_rows = Apsd[19496:, :]

with np.load(LEAD / "lead_scs_corrected_x.npz") as zz:
    xlead = np.asarray(zz["x"], dtype=np.float64)
with open(LEAD / "lead_scs_corrected.json") as _f:
    lead = json.load(_f)
with np.load(P1 / "outputs/scs_vq_x.npz") as zz:
    xwrong = np.asarray(zz["x"], dtype=np.float64)
with np.load(P1 / "outputs/scs_aug_x.npz") as zz:
    xold = np.asarray(zz["x"], dtype=np.float64)

# slack for lead x: s = b - A x
s_all = bpsd - Apsd @ xlead
s_ineq = bineq - Aineq @ xlead
s_old_mats = unpack(s_all[:19496], dims[:22])
s_vq_mats = unpack(s_all[19496:], dims[22:])
old_e = eig_range(s_old_mats)
vq_e = eig_range(s_vq_mats)
# K_V at other x
def kv_at(x):
    # slack VQ rows = b_vq - A_vq x = 0 - (-R x) = R x = svec(K_V)
    v = -Avq_rows @ x
    return eig_range(unpack(v, dims[22:]))
kv_xold = kv_at(xold)
kv_xwrong = kv_at(xwrong)
kv_xlead = vq_e

cap = 1.0 / 49.0
p_lead = float(xlead[0])
D_lead = -float(lead["dobj"])
res = {
    "diagnostic_only": True,
    "sign": {
        "A_vq_plus_R_maxabs": sign_maxabs,
        "A_vq_plus_R_fro": sign_fro,
        "conclusion": "corrected export A_vq = -R exactly; slack b - A x = +R x = svec(K_V) >= 0",
    },
    "lead_corrected_receipt": {
        "json": {k: lead[k] for k in ("status", "iters", "pobj", "dobj", "pres", "dres",
                                       "p", "eq_max", "ineq_viol", "min_psd_eig", "elapsed_s")},
        "p_from_x": p_lead,
        "qTx_equals_minus_p": float(q @ xlead),
        "cap_1_over_49": cap,
        "p_over_cap": p_lead / cap,
        "D_equals_minus_dobj": D_lead,
        "D_minus_cap": D_lead - cap,
        "weak_duality_pobj_minus_dobj": float(lead["pobj"]) - float(lead["dobj"]),
        "D_interpretation": ("D=b^T y is an upper bound on p only if y is dual feasible (dres=1.07e-3 here: not); "
                             "even if feasible D~1/49>0 is vacuous for exclusion (Np<=1 already gives p<=1/49). "
                             "Exclusion requires exact D=0; D<0 impossible because x=0 is primal feasible with p=0."),
    },
    "primal_check_lead_x_corrected_model": {
        "Aeq749_x_maxabs": float(np.max(np.abs(Aeq @ xlead))),
        "ineq_violation_max": float(np.max(np.maximum(Aineq @ xlead - bineq, 0.0))),
        "ineq_slack_min": float(np.min(s_ineq)),
        "old_blocks_eig": old_e,
        "vq_blocks_eig": vq_e,
        "min_psd_eig_all": float(min(old_e["min_eig"], vq_e["min_eig"])),
        "compare_json_min_psd_eig": float(lead["min_psd_eig"]),
        "VQ_all_near_psd_or_positive": bool(vq_e["min_eig"] > -1e-5),
    },
    "KV_at_candidates": {
        "lead_corrected_x": kv_xlead,
        "round1_noVQ_xold": kv_xold,
        "round1_wrongsign_probe_x": kv_xwrong,
        "note": ("VQ blocks are the slack of the corrected model (K_V >= 0 required). "
                 "The round-1 no-VQ candidate violates K_V; the round-1 wrong-sign probe "
                 "moved to K_V <= 0 and is invalid for valid K_V >= 0."),
    },
}
with open(OUT / "corrected_model_analysis.json", "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res, indent=1))
