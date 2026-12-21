#!/usr/bin/env python3
"""qd-p1-w17 Round-2: verify saved SCS x/y candidates on the FULL corrected-sign
VQ model (4,957 vars, 32 blocks, 749 equalities) using the exact T map.

For reduced primal x: map x_full = T x, evaluate raw full residuals.
For reduced dual y (feas_p / maxp): check cone membership (row-major block
min eigenvalues, nonneg minimum), reduced stationarity, b^T y; then restore the
749 eliminated equality multipliers by least squares on Aeq749^T and report
the remaining full stationarity and full b^T y (Farkas sign).
Writes outputs/vq_candidate_verification.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import lsqr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w17vq as L  # noqa: E402


def verify_dual(y, kind, p0, red, full):
    dims = red["dims"]
    nP = int(red["Ared_rm"].shape[0])
    if kind == "feas":
        y0 = float(y[0])
        y_nn = y[1:45]
        y_psd = y[45:]
        e0 = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, red["Ared_rm"].shape[1]))
        stat_red = e0.T @ np.array([y0]) + red["Aineq_red"].T @ y_nn + red["Ared_rm"].T @ y_psd
        bTy_red = float(p0 * y0 + red["bineq"] @ y_nn + red["bpsd"] @ y_psd)
        # full stationarity before restoring eq multipliers
        e0full = np.zeros(full["Apsd"].shape[1]); e0full[0] = 1.0
        r = full["Aineq"].T @ y_nn + full["Apsd"].T @ y_psd + y0 * e0full
        bTy_full = float(p0 * y0 + full["bineq"] @ y_nn + full["bpsd"] @ y_psd)
    else:  # maxp
        y_nn = y[:44]
        y_psd = y[44:]
        stat_red = red["Aineq_red"].T @ y_nn + red["Ared_rm"].T @ y_psd + red["qred"]
        bTy_red = float(red["bineq"] @ y_nn + red["bpsd"] @ y_psd)
        r = full["Aineq"].T @ y_nn + full["Apsd"].T @ y_psd + full["q"]
        bTy_full = float(full["bineq"] @ y_nn + full["bpsd"] @ y_psd)
    mins = L.psd_block_min_eigs(y_psd, dims)
    assert y_psd.size == nP, (y_psd.size, nP)
    # restore eliminated equality multipliers: Aeq^T y_eq = -r
    Aeq = full["Aeq749"].tocsr()
    ls = lsqr(Aeq.T, -np.asarray(r).ravel(), atol=1e-14, btol=1e-14, iter_lim=8000)
    r_rest = Aeq.T @ ls[0] + r
    return {
        "kind": kind,
        "p0": p0 if kind == "feas" else None,
        "n_y": int(y.size),
        "dual_min_psd_eig": float(min(mins)),
        "dual_psd_block_min_eigs": mins,
        "dual_nonneg_min": float(np.min(y_nn)),
        "nonneg_count": int(y_nn.size),
        "reduced_stationarity_linf": float(np.max(np.abs(stat_red))),
        "reduced_stationarity_l2": float(np.linalg.norm(stat_red)),
        "bTy_reduced": bTy_red,
        "full_stationarity_before_eq_restore_linf": float(np.max(np.abs(r))),
        "full_stationarity_before_eq_restore_l2": float(np.linalg.norm(r)),
        "full_stationarity_after_eq_restore_linf": float(np.max(np.abs(r_rest))),
        "full_stationarity_after_eq_restore_l2": float(np.linalg.norm(r_rest)),
        "restored_eq_multipliers_max_abs": float(np.max(np.abs(ls[0]))),
        "bTy_full": bTy_full,
        "farkas_sign_bTy_negative": bool(bTy_full < 0),
        "y_sha256": L.sha256_arr(y),
    }


def main():
    red = L.load_reduced()
    full = L.load_full()
    T = red["T"]
    out = {"agent": "qd-p1-w17", "note": "independent verification on full corrected-sign VQ model (32 blocks, 33048 row-major svec rows, 749 equalities, 4957 vars)",
           "model_hashes": {}, "runs": {}}
    # record key model hashes
    for fn in ("VQ_full_Apsd_rowmajor.npz", "VQ_red4208_Apsd_rowmajor.npz", "VQ_T_4208_float.npz",
               "VQ_full_Aeq749.npz", "VQ_full_Aineq44.npz"):
        out["model_hashes"][fn] = L.sha256_file(L.MODEL / fn)

    for jf in sorted(L.OUT.glob("scs_vq_*.json")):
        tag = jf.stem[len("scs_vq_"):]
        if tag.endswith("_x") or tag.endswith("_y"):
            continue
        try:
            rec = json.loads(jf.read_text())
        except Exception:
            continue
        item = {"status": rec.get("status"), "iterations": rec.get("iterations"),
                "elapsed_s": rec.get("elapsed_s"), "setting_eps": rec.get("settings", {}).get("eps_abs"),
                "time_limit": rec.get("settings", {}).get("time_limit_secs")}
        xf = L.OUT / f"scs_vq_{tag}_x.npz"
        if xf.exists():
            d = np.load(xf)
            key = "x" if "x" in d.files else d.files[0]
            xr = np.asarray(d[key], dtype=float)
            if xr.size == red["Ared_rm"].shape[1] + 1:
                zr, tval = xr[:-1], float(xr[-1])
                ev = L.reduced_eval_x(zr, red)
                ev["t"] = tval
                ev["task"] = rec.get("task")
            else:
                zr = xr
                ev = L.reduced_eval_x(zr, red) if zr.size == red["Ared_rm"].shape[1] else None
            if ev is not None:
                # full evaluation via T
                xfull = np.asarray(T @ zr[:red["Ared_rm"].shape[1]]).ravel()
                fv = L.full_eval_x(xfull, full)
                item["primal_reduced"] = {k: v for k, v in ev.items() if k != "psd_block_min_eigs"}
                item["primal_full_raw"] = {
                    "p": fv["p"],
                    "eq749_max_abs": fv["eq749_max_abs"],
                    "ineq_min_slack": fv["ineq_min_slack"],
                    "ineq_viol_max": fv["ineq_viol_max"],
                    "min_psd_eig": fv["min_psd_eig"],
                    "x_full_sha256": fv["x_sha256"],
                    "t": ev.get("t"),
                }
        yf = L.OUT / f"scs_vq_{tag}_y.npz"
        if yf.exists() and rec.get("problem") != "elastic_phase1" and rec.get("problem") != "farkas_dual_margin":
            y = np.asarray(np.load(yf)["y"], dtype=float)
            nP = int(red["Ared_rm"].shape[0])
            if rec.get("c_mode") == "q" and y.size == 45 + nP:
                # reduced maxp with p fixed: dual layout same as feas; skip
                kind = None
            elif "p0" in rec and y.size == 45 + nP:
                kind = "feas"
            elif y.size == 44 + nP:
                kind = "maxp"
            else:
                kind = None
            if kind is not None:
                item["dual_full_check"] = verify_dual(y, kind, rec.get("p0", None), red, full)
        out["runs"][tag] = item
    (L.OUT / "vq_candidate_verification.json").write_text(json.dumps(L.json_safe(out), indent=2))
    print(json.dumps(L.json_safe(out), indent=2)[:8000])


if __name__ == "__main__":
    main()
