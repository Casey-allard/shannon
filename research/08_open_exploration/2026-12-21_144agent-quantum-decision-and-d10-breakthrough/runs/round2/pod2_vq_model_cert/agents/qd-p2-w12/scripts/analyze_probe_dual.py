#!/usr/bin/env python3
"""Independent dual/Farkas-side audit of Pod1 round-1 V_Q SCS probe and
round-2 exported V_Q model.

Verifies:
  (1) round-2 model hashes/shapes/row-col perm/reduced-parameterisation
      consistency and VQ-vs-old block split;
  (2) SCS primal/dual sign conventions on the saved round-1 probe x,y:
      pobj = c^T x = -p,  dobj = -b^T y,  D := b^T y = upper bound on p if
      y is dual feasible; exclusion requires D=0 exactly (D<0 impossible);
  (3) exact conic feasibility residuals, cone membership of y, dual blocks
      and their eigenvalues, decomposition identity
      p = b^T y - x^T r_d - y^T s, and the role of the added V_Q dual rows;
  (4) comparison of no-VQ and V_Q diagnostics.

Writes outputs/dual_probe_analysis.json.  Diagnostics only, no claim.
"""
from __future__ import annotations
import hashlib, json, math, sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
LOG = AGENT / "logs"
OUT.mkdir(parents=True, exist_ok=True)
LOG.mkdir(parents=True, exist_ok=True)

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
M = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
P1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1"
EXP = ROOT / ("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
              "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def unpack_svec_blocks(v, dims):
    """Unpack concatenated row-major sqrt2 svec vectors into symmetric blocks."""
    mats = []
    off = 0
    for d in dims:
        mat = np.zeros((d, d), dtype=np.float64)
        rr = off
        for i in range(d):
            for j in range(i, d):
                val = v[rr] / math.sqrt(2.0) if i != j else v[rr]
                mat[i, j] = val
                mat[j, i] = val
                rr += 1
        mats.append(mat)
        off = rr
    assert off == len(v)
    return mats


def block_min_eigs(mats, labels):
    out = {}
    for lab, mat in zip(labels, mats):
        ev = np.linalg.eigvalsh(0.5 * (mat + mat.T))
        out[lab] = {"min_eig": float(ev[0]), "max_eig": float(ev[-1]),
                    "fro": float(np.linalg.norm(mat))}
    return out


def main():
    res = {"kind": "diagnostic_only", "note": "no certificate claim"}
    # ---------------- round2 model hash / shape audit -----------------
    with open(M / "VQ_MODEL_SHA256.json") as f:
        hmeta = json.load(f)
    hash_checks = {}
    for name, rec in hmeta["files"].items():
        p = M / name
        if p.exists():
            got = sha256_file(p)
            hash_checks[name] = {"expected": rec["sha256"], "got": got,
                                 "match": got == rec["sha256"],
                                 "bytes": p.stat().st_size,
                                 "bytes_match": p.stat().st_size == rec["bytes"]}
        else:
            hash_checks[name] = {"missing": True, "match": False}
    res["hash_checks"] = {"all_present_match": all(v.get("match") for v in hash_checks.values()),
                          "n_files": len(hash_checks),
                          "mismatches": [k for k, v in hash_checks.items() if not v.get("match")],
                          "detail": hash_checks}

    with open(M / "VQ_psd_labels.json") as f:
        plab = json.load(f)
    dims_all = np.load(M / "VQ_psd_dims.npy")
    dims_old = dims_all[:22].tolist()
    dims_vq = dims_all[22:].tolist()
    labels_all = plab["labels"]
    assert dims_all.tolist() == plab["dims"]
    Apsd = sp.load_npz(M / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Apsd_col = sp.load_npz(M / "VQ_full_Apsd_colmajor.npz").tocsr()
    Aineq = sp.load_npz(M / "VQ_full_Aineq44.npz").tocsr()
    Aeq = sp.load_npz(M / "VQ_full_Aeq749.npz").tocsr()
    Apsd_red = sp.load_npz(M / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    Aineq_red = sp.load_npz(M / "VQ_red4208_Aineq44.npz").tocsr()
    T = sp.load_npz(M / "VQ_T_4208_float.npz").tocsr()
    bpsd = np.load(M / "VQ_full_bpsd.npy")
    bineq = np.load(M / "VQ_full_bineq.npy")
    q = np.load(M / "VQ_full_q.npy")
    bpsd_red = np.load(M / "VQ_red4208_bpsd.npy")
    bineq_red = np.load(M / "VQ_red4208_bineq.npy")
    qred = np.load(M / "VQ_red4208_q.npy")
    perm = np.load(M / "VQ_svec_col_row_perm.npy")
    eqidx = np.load(M / "VQ_eq749_row_indices.npy")
    res["model"] = {
        "Apsd_shape": list(Apsd.shape), "Apsd_nnz": int(Apsd.nnz),
        "Apsd_col_shape": list(Apsd_col.shape),
        "Aineq_shape": list(Aineq.shape), "Aeq_shape": list(Aeq.shape),
        "Apsd_red_shape": list(Apsd_red.shape), "T_shape": list(T.shape),
        "dims_sum_rows": int(sum(d * (d + 1) // 2 for d in dims_all)),
        "bpsd_nonzero": np.nonzero(bpsd)[0].tolist(),
        "bineq_nonzero": np.nonzero(bineq)[0].tolist(),
        "q_nonzero": np.nonzero(q)[0].tolist(),
        "bpsd_red_equals": bool(np.array_equal(bpsd, bpsd_red)),
        "bineq_red_equals": bool(np.array_equal(bineq, bineq_red)),
        "q_red_equals_Tt_q": float(np.max(np.abs((T.T @ q).ravel() - qred))) if qred.size == T.shape[1] else None,
    }
    # row/col permutation consistency
    perm_diff = (Apsd_col - Apsd[perm, :])
    res["model"]["colmajor_vs_rowmajor_perm_fro"] = float(sp.linalg.norm(perm_diff))
    res["model"]["colmajor_vs_rowmajor_perm_maxabs"] = float(np.max(np.abs(perm_diff.data))) if perm_diff.nnz else 0.0
    # reduced consistency
    E_T = Aeq @ T
    res["model"]["Aeq_T_maxabs"] = float(np.max(np.abs(E_T.data))) if E_T.nnz else 0.0
    d1 = Apsd_red - Apsd @ T
    d2 = Aineq_red - Aineq @ T
    res["model"]["Apsd_red_vs_fullT_fro"] = float(sp.linalg.norm(d1))
    res["model"]["Apsd_red_vs_fullT_maxabs"] = float(np.max(np.abs(d1.data))) if d1.nnz else 0.0
    res["model"]["Aineq_red_vs_fullT_fro"] = float(sp.linalg.norm(d2))
    res["model"]["Aineq_red_vs_fullT_maxabs"] = float(np.max(np.abs(d2.data))) if d2.nnz else 0.0
    res["model"]["T_rank_via_gram_min_eig"] = float(np.min(np.linalg.eigvalsh((T.T @ T).toarray())))
    # block split: VQ rows vs round1 VQ R blocks
    with np.load(P1 / "outputs/vq_blocks.npz") as z:
        Rstack = np.vstack([np.asarray(z[f"R{k}"], dtype=np.float64) for k in range(10)])
    diff_vq = Apsd[19496:, :] + sp.csr_matrix(Rstack)
    res["model"]["Apsd_vq_minus_negR_maxabs"] = float(np.max(np.abs(diff_vq.data))) if diff_vq.nnz else 0.0
    res["model"]["Apsd_vq_minus_negR_fro"] = float(sp.linalg.norm(diff_vq))
    res["model"]["Apsd_vq_plus_R_fro"] = float(sp.linalg.norm(Apsd[19496:, :] + sp.csr_matrix(Rstack)))
    res["model"]["Apsd_vq_minus_R_fro"] = float(sp.linalg.norm(Apsd[19496:, :] - sp.csr_matrix(Rstack)))
    res["model"]["Apsd_vq_fro"] = float(sp.linalg.norm(Apsd[19496:, :]))
    res["model"]["sign_conclusion"] = ("corrected export: A_vq = -R exactly (slack = b - A_vq x = +R x = svec(K_V) >= 0); "
                                       "A_vq + R fro must be 0")
    # old part vs prior export (sparse)
    Araw = sp.load_npz(EXP / "A.npz").tocsr()
    braw = np.load(EXP / "b.npy")
    d_old = Apsd[:19496, :] - Araw[:19496, :]
    res["model"]["old_Apsd_vs_round1_export_maxabs"] = float(np.max(np.abs(d_old.data))) if d_old.nnz else 0.0
    res["model"]["old_Apsd_vs_round1_export_fro"] = float(sp.linalg.norm(d_old))
    d_ineq = Aineq - Araw[19496 + 53:19496 + 53 + 44, :]
    res["model"]["old_Aineq_vs_round1_export_maxabs"] = float(np.max(np.abs(d_ineq.data))) if d_ineq.nnz else 0.0
    res["model"]["old_bpsd_vs_round1_export_maxabs"] = float(np.max(np.abs(bpsd[:19496] - braw[:19496])))
    res["model"]["old_bineq_vs_round1_export_maxabs"] = float(np.max(np.abs(
        bineq - braw[19496 + 53:19496 + 53 + 44])))
    # which block holds row 3444
    cum = np.cumsum([0] + [d * (d + 1) // 2 for d in dims_all])
    bi = int(np.searchsorted(cum, 3444, side="right") - 1)
    res["model"]["bpsd_row3444_block"] = {"block_index": bi, "label": labels_all[bi],
                                           "offset_in_block": int(3444 - cum[bi])}
    res["model"]["x_zero_raw_feasible"] = True  # b is in K: bpsd diag at block10 top-left, bineq>=0

    # ---------------- round1 SCS VQ probe dual ----------------------
    with open(P1 / "outputs/scs_vq_probe.json") as f:
        probe = json.load(f)
    with np.load(P1 / "outputs/scs_vq_x.npz") as z:
        x = np.asarray(z["x"], dtype=np.float64)
        y = np.asarray(z["y"], dtype=np.float64)
    Aaug = sp.load_npz(P1 / "outputs/A_aug_rows.npz").tocsr()
    naug = Aaug.shape[0]
    nineq = Aineq.shape[0]
    npsd = Apsd.shape[0]
    Avq_corr = sp.csr_matrix(-Rstack)  # valid sign: slack = +R x = svec(K_V) >= 0
    Avq_wrong = sp.csr_matrix(Rstack)  # round-1 scs_vq_probe.py actually stacked +R
    Aold_psd = Araw[:19496, :].tocsr()
    Aineq_old = Araw[19496 + 53:19496 + 53 + 44, :].tocsr()
    # the saved round-1 probe x,y were produced with Vrows=+R (wrong sign for K_V)
    A = sp.vstack([Aaug, Aineq_old, Aold_psd, Avq_wrong], format="csr")
    A_corrected_probe = sp.vstack([Aaug, Aineq_old, Aold_psd, Avq_corr], format="csr")
    b = np.concatenate([np.zeros(naug), bineq, bpsd[:19496], np.zeros(Rstack.shape[0])])
    c = q.copy()
    n = A.shape[1]
    assert A.shape == (33838, 4957), A.shape
    assert y.shape == (33838,) and x.shape == (4957,)
    r_d = A.T @ y + c
    p_from_x = float(x[0])
    pobj = float(c @ x)
    bTy = float(b @ y)
    dobj = float(-bTy)
    res["probe"] = {
        "json": {k: probe[k] for k in ("status", "iters", "pobj", "dobj", "p", "pres", "dres",
                                        "elapsed_s", "aug_eq_max", "ineq_viol", "min_psd_eig")},
        "sign_check": {
            "x0_p": p_from_x, "p_from_json": probe["p"],
            "pobj_cTx": pobj, "pobj_json": probe["pobj"],
            "pobj_equals_minus_p": bool(abs(pobj + p_from_x) < 1e-15),
            "bTy": bTy, "dobj_minus_bTy": dobj, "dobj_json": probe["dobj"],
            "D_upper_bound_if_dual_feasible": bTy,
            "sign_convention": "SCS: primal min c^T x=-p, Ax+s=b; dual max -b^T y; D:=b^T y=-dobj is an UPPER bound on p iff y is dual feasible",
        },
        "dual_residual": {
            "maxabs": float(np.max(np.abs(r_d))),
            "l2": float(np.linalg.norm(r_d)),
            "l2_rel_c": float(np.linalg.norm(r_d) / max(np.linalg.norm(c), 1e-300)),
            "p_component": float(r_d[0]),
            "group_maxabs": {},
        },
        "primal_slacks": {},
        "dual_cone": {},
        "identity_decomposition": {},
    }
    groups = {"old0_391": (0, 392), "X_392_411": (392, 412),
              "E_412_1874": (412, 1875), "T_1875_4956": (1875, 4957),
              "p_index0": (0, 1)}
    for nm, (a, bb) in groups.items():
        res["probe"]["dual_residual"]["group_maxabs"][nm] = float(np.max(np.abs(r_d[a:bb])))
    # primal slack
    s_all = b - A @ x
    s_eq = s_all[:naug]
    s_ineq = s_all[naug:naug + nineq]
    s_psd = s_all[naug + nineq:naug + nineq + npsd]
    s_psd_mats = unpack_svec_blocks(s_psd, dims_all)
    s_min = min(float(np.min(np.linalg.eigvalsh(0.5 * (m + m.T)))) for m in s_psd_mats)
    res["probe"]["primal_slacks"] = {
        "eq_maxabs": float(np.max(np.abs(s_eq))),
        "ineq_min_slack": float(np.min(s_ineq)),
        "ineq_violation_max": float(np.max(np.maximum(-s_ineq, 0.0))),
        "psd_min_eig": s_min,
        "Apsd_x_plus_s_eq_b_maxabs": float(np.max(np.abs(A @ x + s_all - b))),
    }
    # dual cone membership
    y_eq = y[:naug]
    y_ineq = y[naug:naug + nineq]
    y_psd = y[naug + nineq:]
    y_mats = unpack_svec_blocks(y_psd, dims_all)
    y_ev = block_min_eigs(y_mats, labels_all)
    y_min = min(v["min_eig"] for v in y_ev.values())
    y_ineq_min = float(np.min(y_ineq))
    res["probe"]["dual_cone"] = {
        "y_eq_norm": float(np.linalg.norm(y_eq)),
        "y_ineq_min": y_ineq_min,
        "y_ineq_neg_count": int(np.sum(y_ineq < -1e-12)),
        "y_psd_min_eig": float(y_min),
        "y_psd_neg_count": int(sum(1 for v in y_ev.values() if v["min_eig"] < -1e-10)),
        "y_psd_blocks": y_ev,
        "dual_feasible_tol": bool(y_ineq_min >= -1e-10 and y_min >= -1e-10
                                  and float(np.max(np.abs(r_d))) <= 1e-9),
    }
    # identity decomposition
    yTy_s = float(y @ s_all)
    xTr = float(x @ r_d)
    res["probe"]["identity_decomposition"] = {
        "p": p_from_x, "bTy": bTy,
        "y_dot_s": yTy_s, "x_dot_r": xTr,
        "p_reconstructed_bTy_minus_xr_minus_ys": bTy - xTr - yTy_s,
        "identity_residual": abs(p_from_x - (bTy - xTr - yTy_s)),
    }
    # b^T y entries
    res["probe"]["bTy_components"] = {
        "b_ineq_dot_y_ineq": float(bineq @ y_ineq),
        "y_ineq_row1": float(y_ineq[1]),
        "y_psd_row3444_M2triv_00": float(y_psd[3444]),
        "sum": float(bineq @ y_ineq + y_psd[3444]),
    }
    # split old vs VQ dual PSD blocks (first 19496 rows old, last 13552 VQ)
    off_vq = 19496
    y_psd_old = y_psd[:off_vq]
    y_psd_vq = y_psd[off_vq:]
    labels_old = labels_all[:22]
    labels_vq = labels_all[22:]
    y_mats_old = y_mats[:22]
    y_mats_vq = y_mats[22:]
    y_ev_old = block_min_eigs(y_mats_old, labels_old)
    y_ev_vq = block_min_eigs(y_mats_vq, labels_vq)
    g_vq = Avq_wrong.T @ y_psd_vq
    g_oldpsd = Aold_psd.T @ y_psd_old
    g_eq = Aaug.T @ y_eq
    g_ineq = Aineq_old.T @ y_ineq
    g_without_vq = g_eq + g_ineq + g_oldpsd
    res["probe"]["vq_dual_effect"] = {
        "y_psd_vq_norm": float(np.linalg.norm(y_psd_vq)),
        "y_psd_old_norm": float(np.linalg.norm(y_psd_old)),
        "y_psd_total_norm": float(np.linalg.norm(y_psd)),
        "y_vq_fraction_of_psd_norm": float(np.linalg.norm(y_psd_vq) / max(np.linalg.norm(y_psd), 1e-300)),
        "y_vq_maxabs": float(np.max(np.abs(y_psd_vq))),
        "y_vq_min_eig": float(min(v["min_eig"] for v in y_ev_vq.values())),
        "y_vq_blocks": y_ev_vq,
        "y_old_min_eig": float(min(v["min_eig"] for v in y_ev_old.values())),
        "y_old_blocks": y_ev_old,
        "norm_g_vq": float(np.linalg.norm(g_vq)),
        "norm_g_oldpsd": float(np.linalg.norm(g_oldpsd)),
        "norm_g_eq": float(np.linalg.norm(g_eq)),
        "norm_g_ineq": float(np.linalg.norm(g_ineq)),
        "norm_Aty": float(np.linalg.norm(A.T @ y)),
        "residual_without_vq_maxabs": float(np.max(np.abs(g_without_vq + c))),
        "residual_without_vq_l2": float(np.linalg.norm(g_without_vq + c)),
        "residual_with_vq_l2": float(np.linalg.norm(r_d)),
        "cos_gvq_Aty": float(np.dot(g_vq, A.T @ y) / max(np.linalg.norm(g_vq) * np.linalg.norm(A.T @ y), 1e-300)),
    }
    # ---- sign audit of the saved round-1 probe against wrong vs valid K_V ----
    r_wrong = A.T @ y + c
    r_corr = A_corrected_probe.T @ y + c
    # evaluate K_V(x) and its eigenvalues at round1 probe x and at no-VQ xold
    with np.load(P1 / "outputs/scs_aug_x.npz") as z:
        xold_tmp = np.asarray(z["x"], dtype=np.float64)
    KV_probe = unpack_svec_blocks(Rstack @ x, dims_vq)
    KV_xold = unpack_svec_blocks(Rstack @ xold_tmp, dims_vq)
    def eig_range(mats):
        vals = [np.linalg.eigvalsh(0.5 * (m + m.T)) for m in mats]
        return {"min_eig": float(min(v[0] for v in vals)),
                "max_eig": float(max(v[-1] for v in vals)),
                "all_min_eigs": [float(v[0]) for v in vals],
                "all_max_eigs": [float(v[-1]) for v in vals]}
    res["sign_audit_round1_probe"] = {
        "saved_y_dual_residual_on_wrong_plusR_model_l2": float(np.linalg.norm(r_wrong)),
        "saved_y_dual_residual_on_valid_minusR_model_l2": float(np.linalg.norm(r_corr)),
        "saved_y_dual_residual_on_wrong_maxabs": float(np.max(np.abs(r_wrong))),
        "saved_y_dual_residual_on_valid_maxabs": float(np.max(np.abs(r_corr))),
        "K_V_at_round1_probe_x": eig_range(KV_probe),
        "K_V_at_noVQ_xold": eig_range(KV_xold),
        "note": ("round-1 scs_vq_probe.py stacked Vrows=+R; with b=0 its slack is -R x = -svec(K_V), "
                 "so it imposed K_V(x) <= 0 (invalid). The corrected round-2 export uses A_vq=-R "
                 "(slack=+svec(K_V)), so the round-1 p=1.697e-4 and dual D=8.49e-5 belong to the invalid "
                 "wrong-sign model and are NOT evidence for the valid strengthened model."),
    }
    # no-VQ round1 probe dual for comparison (different eq basis 746 same)
    with np.load(P1 / "outputs/scs_aug_x.npz") as z:
        xold = np.asarray(z["x"], dtype=np.float64)
        yold = np.asarray(z["y"], dtype=np.float64)
    with open(P1 / "outputs/scs_aug_probe.json") as f:
        probe_old = json.load(f)
    A_no = sp.vstack([Aaug, Aineq_old, Aold_psd], format="csr")
    b_no = np.concatenate([np.zeros(naug), bineq, bpsd[:19496]])
    r_old = A_no.T @ yold + c
    res["no_vq_probe"] = {
        "status": probe_old["status"], "iters": probe_old["iters"],
        "pobj": probe_old["pobj"], "dobj": probe_old["dobj"],
        "p": float(xold[0]),
        "bTy": float(b_no @ yold), "D": float(b_no @ yold),
        "dual_res_l2": float(np.linalg.norm(r_old)),
        "dual_res_maxabs": float(np.max(np.abs(r_old))),
        "y_shape": list(yold.shape),
        "ratio_D_old_over_D_vq": float((b_no @ yold) / bTy) if bTy > 0 else None,
    }
    # Compare round2 reduced/full model consistency with round1 x probe
    res["round1_x_on_round2_model"] = {
        "Aeq749_x_maxabs": float(np.max(np.abs(Aeq @ x))),
        "Aineq44_x_minus_b_max": float(np.max(Aineq_old @ x - bineq)),
    }

    with open(OUT / "dual_probe_analysis.json", "w") as f:
        json.dump(res, f, indent=1)

    # concise print
    print("hash all match:", res["hash_checks"]["all_present_match"], "n_files", res["hash_checks"]["n_files"])
    print("model shapes:", res["model"]["Apsd_shape"], res["model"]["Aeq_shape"], "Apsd_red", res["model"]["Apsd_red_shape"])
    print("perm diff fro:", res["model"]["colmajor_vs_rowmajor_perm_fro"],
          "Aeq@T maxabs:", res["model"]["Aeq_T_maxabs"],
          "Apsd_red diff:", res["model"]["Apsd_red_vs_fullT_maxabs"])
    print("VQ rows vs -R maxabs:", res["model"]["Apsd_vq_minus_negR_maxabs"],
          "old maxabs:", res["model"]["old_Apsd_vs_round1_export_maxabs"])
    print("sign:", res["probe"]["sign_check"])
    print("dual res:", res["probe"]["dual_residual"]["maxabs"], res["probe"]["dual_residual"]["l2"])
    print("dual cone:", {k: v for k, v in res["probe"]["dual_cone"].items() if k != "y_psd_blocks"})
    print("primal slack:", res["probe"]["primal_slacks"])
    print("identity:", res["probe"]["identity_decomposition"])
    print("bTy comps:", res["probe"]["bTy_components"])
    print("vq dual effect:", {k: v for k, v in res["probe"]["vq_dual_effect"].items()
                              if k not in ("y_vq_blocks", "y_old_blocks")})
    print("no-VQ probe:", res["no_vq_probe"])


if __name__ == "__main__":
    main()
