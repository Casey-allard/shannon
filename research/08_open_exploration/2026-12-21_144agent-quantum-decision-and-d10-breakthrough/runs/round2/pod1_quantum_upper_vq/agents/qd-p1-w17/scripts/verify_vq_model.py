#!/usr/bin/env python3
"""qd-p1-w17 Round-2: independent verification of the exported VQ model
(hashes, shapes, reduced=full@T, row/col svec permutation, rhs/objective).
Writes outputs/vq_model_verification.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w17vq as L  # noqa: E402


def main():
    man = json.loads((L.MODEL / "VQ_MODEL_SHA256.json").read_text())
    out = {"agent": "qd-p1-w17", "hashes": {}, "shapes": {}, "relations": {}}
    # hash check of declared files
    bad = []
    for name, info in man["files"].items():
        p = L.MODEL / name
        ok = p.exists() and L.sha256_file(p) == info["sha256"] and p.stat().st_size == info["bytes"]
        out["hashes"][name] = bool(ok)
        if not ok:
            bad.append(name)
    for name, info in man.get("extra_files", {}).items():
        p = L.MODEL / name
        ok = p.exists() and L.sha256_file(p) == info["sha256"]
        out["hashes"][name] = bool(ok)
        if not ok:
            bad.append(name)
    out["hashes_all_ok"] = len(bad) == 0
    out["hashes_bad"] = bad

    dims, labels, bmeta = L.load_meta()
    full = L.load_full()
    red = L.load_reduced()
    T = red["T"]
    out["shapes"] = {
        "dims": dims,
        "n_blocks": len(dims),
        "psd_rows": int(full["Apsd"].shape[0]),
        "full_vars": int(full["Apsd"].shape[1]),
        "n_ineq": int(full["Aineq"].shape[0]),
        "n_eq749": int(full["Aeq749"].shape[0]),
        "red_vars": int(red["Ared_rm"].shape[1]),
        "T": list(T.shape),
        "T_nnz": int(T.nnz),
    }
    out["shapes"]["psd_rows_expected"] = int(sum(d * (d + 1) // 2 for d in dims))
    out["shapes"]["dims_sum_rows"] = int(sum(d * (d + 1) // 2 for d in dims))

    # row-major vs col-major permutation
    perm = np.load(L.MODEL / "VQ_svec_col_row_perm.npy")
    d_rm_cm = red["Ared_rm"][perm, :] - red["Ared_cm"]
    out["relations"]["Ared_colmajor_eq_rowmajor_permuted"] = {
        "max_abs_diff": float(abs(d_rm_cm).max()) if d_rm_cm.nnz else 0.0,
        "nnz_diff": int(d_rm_cm.nnz),
        "perm_len": int(perm.size),
        "perm_is_permutation": bool(np.array_equal(np.sort(perm), np.arange(perm.size))),
    }

    # full = red via T
    for nm, F, R in (
        ("Apsd_rm", full["Apsd"], red["Ared_rm"]),
        ("Aineq", full["Aineq"], red["Aineq_red"]),
    ):
        M = (F @ T).tocsr()
        diff = M - R
        out["relations"][nm + "_full_times_T_vs_red"] = {
            "max_abs_diff": float(abs(diff).max()) if diff.nnz else 0.0,
            "nnz_diff": int(diff.nnz),
            "F_nnz": int(F.nnz),
            "M_nnz": int(M.nnz),
            "R_nnz": int(R.nnz),
        }
    qT = T.T @ full["q"]
    out["relations"]["qred_vs_Tt_q"] = {
        "max_abs_diff": float(np.max(np.abs(qT - red["qred"]))),
        "q_nonzero": np.flatnonzero(full["q"]).tolist(),
        "q_nonzero_vals": full["q"][np.flatnonzero(full["q"])].tolist(),
        "qred_nonzero_head": np.flatnonzero(red["qred"])[:10].tolist(),
        "qred_nonzero_count": int(np.count_nonzero(red["qred"])),
        "qred_first_vals": red["qred"][:5].tolist(),
    }
    for nm, fv, rv in (
        ("bpsd", full["bpsd"], red["bpsd"]),
        ("bineq", full["bineq"], red["bineq"]),
    ):
        out["relations"][nm] = {
            "full_red_max_abs_diff": float(np.max(np.abs(fv - rv))),
            "nonzero_rows": np.flatnonzero(fv).tolist(),
            "nonzero_vals": fv[np.flatnonzero(fv)].tolist(),
        }
    eqT = full["Aeq749"] @ T
    out["relations"]["Aeq749_times_T"] = {
        "max_abs": float(abs(eqT).max()) if eqT.nnz else 0.0,
        "nnz": int(eqT.nnz),
    }
    # T structure: free columns identity? T has 4957 rows, 4208 cols, n rows 4957
    # check whether row 0 of T is e_0 (p is free variable z[0])
    T0 = T.getrow(0).toarray().ravel()
    out["relations"]["T_row0"] = {
        "nnz": int(np.count_nonzero(T0)),
        "col_nonzero": np.flatnonzero(T0).tolist(),
        "vals": T0[T0 != 0].tolist()[:20],
    }
    (L.OUT / "vq_model_verification.json").write_text(json.dumps(L.json_safe(out), indent=2))
    print(json.dumps(L.json_safe(out), indent=2)[:5000])


if __name__ == "__main__":
    main()
