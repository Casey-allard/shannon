#!/usr/bin/env python3
"""qd-p1-w17: independent structural verification of the lead's cleaned reduced
m=11 K-lift model (read-only from qd-pod1/outputs) against the raw w06 export.

Checks:
  * T maps reduced -> full variables: free cols identity, zero cols 0, pivot
    substitution satisfies every raw equality row (Aeq_raw T = 0);
  * Aord_raw @ T equals the lead's Ared (ineq + PSD rows), bord == b_ord,
    qred == T^T q;
  * evaluates the saved SCS diagnostic candidate on the RAW export with our
    own svec / eigenvalue code.
Writes outputs/reduction_verification.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w17lib as L  # noqa: E402

LEAD = L.POD1 / "qd-pod1" / "outputs"


def main():
    raw = L.load_export(11)
    Araw = raw["A"]  # cleaned csc, original row order PSD, eq, ineq
    braw = raw["b"]
    qraw = raw["q"]
    meta = raw["block_metadata"]
    psd_end = raw["n_psd_rows"]
    neq, nineq = raw["n_zero"], raw["n_nonneg"]
    dims = [p["nreal"] for p in raw["psd"]]
    # lead row order: [eq(53), ineq(44), PSD(19496)]
    perm_lead_to_raw = np.concatenate(
        [np.arange(psd_end, psd_end + neq), np.arange(psd_end + neq, psd_end + neq + nineq), np.arange(0, psd_end)]
    )
    Araw_lead = Araw[perm_lead_to_raw, :].tocsc()
    braw_lead = braw[perm_lead_to_raw]

    rm = np.load(LEAD / "reduction_map.npz", allow_pickle=True)
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    free_cols = rm["free_cols"]
    pivot_cols = rm["pivot_cols"]
    zero_cols = rm["zero_cols"]
    Ared = sp.load_npz(LEAD / "Ared.npz").tocsc()
    bord = np.load(LEAD / "bord.npy")
    qred = np.load(LEAD / "qred.npy")

    out = {
        "shapes": {
            "Araw": list(Araw.shape),
            "Ared": list(Ared.shape),
            "T": list(T.shape),
            "n_free": int(free_cols.size),
            "n_pivot": int(pivot_cols.size),
            "n_zero": int(zero_cols.size),
        },
        "sha256": {
            "Araw": L.sha256_file(Path(raw["dir"]) / "A.npz"),
            "Ared": L.sha256_file(LEAD / "Ared.npz"),
            "bord": L.sha256_file(LEAD / "bord.npy"),
            "qred": L.sha256_file(LEAD / "qred.npy"),
            "reduction_map": L.sha256_file(LEAD / "reduction_map.npz"),
        },
    }

    # (1) T structure
    Td = T.tocsr()
    # each free column is the unit vector at free_cols[j]
    sub = T[free_cols, :].tocsr()
    sub_id_err = float(abs(sub - sp.eye(free_cols.size, format="csr")).max()) if sub.nnz else 0.0
    zero_rows = T[zero_cols, :]
    zr_err = float(abs(zero_rows).max()) if zero_rows.nnz else 0.0
    out["T_structure"] = {
        "free_block_identity_max_err": sub_id_err,
        "zero_cols_max_abs": zr_err,
        "T_nnz": int(T.nnz),
        "expected_identity_nnz": int(free_cols.size),
    }

    # (2) raw equality rows annihilated by T
    Aeq_raw = Araw[psd_end:psd_end + neq, :].tocsr()
    eqT = Aeq_raw @ T
    out["raw_equalities_on_T"] = {
        "max_abs": float(abs(eqT).max()) if eqT.nnz else 0.0,
        "nnz": int(eqT.nnz),
    }

    # (3) Araw_lead @ T == Ared (all rows; equality rows should be ~0)
    M = (Araw_lead @ T).tocsr()
    diff = M - Ared
    out["Ared_match"] = {
        "max_abs_diff_all": float(abs(diff).max()) if diff.nnz else 0.0,
        "nnz_diff": int(diff.nnz),
        "Ared_eq_rows_max_abs": float(abs(Ared[:neq, :]).max()) if Ared[:neq, :].nnz else 0.0,
        "Araw_lead_nnz": int(Araw_lead.nnz),
        "T_times_Ared_nnz": int(M.nnz),
    }
    db = float(np.max(np.abs(braw_lead - bord)))
    qT = T.T @ qraw
    dq = float(np.max(np.abs(qT - qred)))
    out["rhs_obj_match"] = {
        "bord_max_abs_diff": db,
        "qred_vs_Tt_q_max_abs_diff": dq,
        "bord_nonzero_rows": np.flatnonzero(bord).tolist(),
        "bord_nonzero_vals": bord[np.flatnonzero(bord)].tolist(),
        "qred_nonzero": np.flatnonzero(qred).tolist(),
        "qred_first": float(qred[0]),
    }

    # (4) evaluate saved lead SCS candidate independently on the raw export
    cand_path = LEAD / "scs_probe_x.npz"
    if cand_path.exists():
        xr = np.load(cand_path)["x"]
        xf = np.asarray(T @ xr).ravel()
        s_full_raw = braw - Araw @ xf  # raw row order: PSD, eq, ineq
        # PSD blocks are at the start of raw row order
        min_eig = float("inf")
        per_block = {}
        for pm in raw["psd"]:
            st = pm["row_start"]
            v = s_full_raw[st:st + pm["row_count"]]
            Mx = L.svec_to_mat(v, pm["nreal"])
            ev = np.linalg.eigvalsh(0.5 * (Mx + Mx.T))
            per_block[pm["label"]] = {"min": float(ev[0]), "max": float(ev[-1])}
            min_eig = min(min_eig, float(ev[0]))
        eqres = s_full_raw[psd_end:psd_end + neq]
        inres = -s_full_raw[psd_end + neq:psd_end + neq + nineq]  # raw slack is b-Ax; ineq violation max(Ax-b)
        out["scs_candidate_raw_eval"] = {
            "xred_l2": float(np.linalg.norm(xr)),
            "p": float(xf[0]),
            "zero_col_max_abs": float(np.max(np.abs(xf[zero_cols]))),
            "eq_max_abs": float(np.max(np.abs(eqres))),
            "ineq_viol_max": float(np.max(np.maximum(inres, 0.0))),
            "min_psd_eig": min_eig,
            "per_block": per_block,
            "qTx_minus_p_minus": float(qraw @ xf + xf[0]),
        }

    (L.OUT / "reduction_verification.json").write_text(json.dumps(L.json_safe(out), indent=2))
    print(json.dumps(out, indent=2)[:6000])


if __name__ == "__main__":
    main()
