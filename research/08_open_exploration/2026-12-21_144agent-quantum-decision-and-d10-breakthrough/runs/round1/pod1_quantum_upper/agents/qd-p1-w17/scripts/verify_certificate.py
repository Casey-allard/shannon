#!/usr/bin/env python3
"""qd-p1-w17: independent residual / cone / stationarity verification of the
saved SCS diagnostic candidates on the RAW prior w06 export.

Reads only:
  * raw w06 export m11 (A, b, q, block metadata) via w17lib
  * lead reduction_map T (Ared = Araw_lead @ T, verified exactly in
    verify_reduced_model.py)
  * saved SCS x / y vectors (outputs/scs17_*_{x,y}.npz)
Writes outputs/certificate_crosscheck.json.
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
OUT = L.OUT


def raw_eval_x(xfull, raw):
    A = raw["A"]
    b = raw["b"]
    q = raw["q"]
    psd_end = raw["n_psd_rows"]
    neq, nineq = raw["n_zero"], raw["n_nonneg"]
    s = b - A @ xfull
    min_eig = float("inf")
    per = {}
    for pm in raw["psd"]:
        st = pm["row_start"]
        v = s[st:st + pm["row_count"]]
        M = L.svec_to_mat(v, pm["nreal"])
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        per[pm["label"]] = {"min": float(ev[0]), "max": float(ev[-1])}
        min_eig = min(min_eig, float(ev[0]))
    seq = s[psd_end:psd_end + neq]
    sin = s[psd_end + neq:psd_end + neq + nineq]
    return {
        "p": float(xfull[0]),
        "qTx": float(q @ xfull),
        "x_l2": float(np.linalg.norm(xfull)),
        "eq_max_abs": float(np.max(np.abs(seq))),
        "ineq_min_slack": float(np.min(sin)),
        "ineq_viol_max": float(np.max(np.maximum(-sin, 0.0))),
        "min_psd_eig": float(min_eig),
        "per_block": per,
        "x_full_sha256": L.sha256_arr(xfull),
    }


def main():
    raw = L.load_export(11)
    Araw = raw["A"]
    braw = raw["b"]
    qraw = raw["q"]
    psd_end = raw["n_psd_rows"]
    neq, nineq = raw["n_zero"], raw["n_nonneg"]
    dims = [p["nreal"] for p in raw["psd"]]
    rm = np.load(LEAD / "reduction_map.npz", allow_pickle=True)
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))

    out = {"agent": "qd-p1-w17", "note": "independent raw-export verification; SCS diagnostic only, not a certificate"}
    for tag, fname in (("maxp180", "scs17_maxp180_x.npz"), ("fixedcap180", "scs17_fixedcap180_x.npz")):
        xr = np.load(OUT / fname)["x"]
        xfull = np.asarray(T @ xr).ravel()
        rec = raw_eval_x(xfull, raw)
        rec["x_red_l2"] = float(np.linalg.norm(xr))
        rec["zero_cols_max_abs"] = float(np.max(np.abs(xfull[rm["zero_cols"]])))
        rec["p_minus_1_over_49"] = float(rec["p"] - 1.0 / 49.0)
        out[f"primal_{tag}"] = rec

    # dual of maxp: SCS cone order [l:44, s:dims] on rows [ineq(44); PSD(19496)]
    y = np.load(OUT / "scs17_maxp180_y.npz")["y"]
    y_nn = y[:nineq]
    y_psd = y[nineq:]
    yraw = np.concatenate([y_psd, np.zeros(neq), y_nn])
    min_eig = float("inf")
    per = {}
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        M = L.svec_to_mat(y_psd[off:off + cnt], d)
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        per[str(k)] = float(ev[0])
        min_eig = min(min_eig, float(ev[0]))
        off += cnt
    stat = Araw.T @ yraw + qraw
    from scipy.sparse.linalg import lsqr

    Aeq_raw = Araw[psd_end:psd_end + neq, :].tocsr()
    ls = lsqr(Aeq_raw.T, -np.asarray(stat).ravel(), atol=1e-14, btol=1e-14, iter_lim=5000)
    stat_restored = Aeq_raw.T @ ls[0] + stat
    out["dual_maxp180"] = {
        "dual_min_psd_eig": float(min_eig),
        "dual_psd_block_min_eigs": per,
        "dual_nonneg_min": float(np.min(y_nn)),
        "stationarity_linf_reduced_raw_full_vec": float(np.max(np.abs(stat))),
        "stationarity_l2_reduced_raw_full_vec": float(np.linalg.norm(stat)),
        "stationarity_linf_after_restoring_eliminated_eq_multipliers": float(np.max(np.abs(stat_restored))),
        "stationarity_l2_after_restoring_eliminated_eq_multipliers": float(np.linalg.norm(stat_restored)),
        "restored_eq_multipliers_max_abs": float(np.max(np.abs(ls[0]))),
        "bTy_upper_bound_on_p": float(braw @ yraw),
        "is_exact_certificate": False,
        "why_not": "after restoring the 53 eliminated equality multipliers the stationarity residual is ~4.6e-5 (nonzero); PSD min eig is -1.4e-17 (negative at machine precision); and b^T y = +0.0204 > 0 cannot exclude p>0 anyway",
        "y_sha256": L.sha256_arr(yraw),
    }

    # dual of fixedcap: rows [zero(1): x0 = 1/49; nonneg 44; PSD 19496]
    yf = np.load(OUT / "scs17_fixedcap180_y.npz")["y"]
    yzero = yf[:1]
    y_nn = yf[1:1 + nineq]
    y_psd = yf[1 + nineq:]
    Aineq = Araw[psd_end + neq:psd_end + neq + nineq, :]
    Apsd = Araw[:psd_end, :]
    e0 = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, Araw.shape[1]))
    statf = e0.T @ yzero + Aineq.T @ y_nn + Apsd.T @ y_psd  # c = 0
    min_eigf = float("inf")
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        M = L.svec_to_mat(y_psd[off:off + cnt], d)
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        min_eigf = min(min_eigf, float(ev[0]))
        off += cnt
    bf = np.concatenate([np.array([1.0 / 49.0]), braw[psd_end + neq:psd_end + neq + nineq], braw[:psd_end]])
    Aeq_aug = sp.vstack([Aeq_raw, e0], format="csr")
    lsf = lsqr(Aeq_aug.T, -np.asarray(statf).ravel(), atol=1e-14, btol=1e-14, iter_lim=5000)
    statf_restored = Aeq_aug.T @ lsf[0] + statf
    out["dual_fixedcap180"] = {
        "dual_zero_multiplier": float(yzero[0]),
        "dual_min_psd_eig": float(min_eigf),
        "dual_nonneg_min": float(np.min(y_nn)),
        "stationarity_linf_reduced_raw_full_vec": float(np.max(np.abs(statf))),
        "stationarity_l2_reduced_raw_full_vec": float(np.linalg.norm(statf)),
        "stationarity_linf_after_restoring_eliminated_eq_multipliers": float(np.max(np.abs(statf_restored))),
        "stationarity_l2_after_restoring_eliminated_eq_multipliers": float(np.linalg.norm(statf_restored)),
        "restored_eq_multipliers_max_abs": float(np.max(np.abs(lsf[0]))),
        "b_aug_Ty": float(bf @ yf),
        "is_exact_certificate": False,
        "why_not": "SCS inaccurate dual: restored stationarity residual ~1e-5-1e-4, PSD min eig -3.9e-18 (negative at machine precision); also fixedcap problem has c=0 so this dual carries no exclusion bound",
    }
    # lead's own SCS candidate x (scs_probe_x) re-check on raw export through T
    lx = LEAD / "scs_probe_x.npz"
    if lx.exists():
        xr = np.load(lx)["x"]
        xfull = np.asarray(T @ xr).ravel()
        rec = raw_eval_x(xfull, raw)
        out["primal_lead_scs_probe"] = {
            k: rec[k]
            for k in ("p", "eq_max_abs", "ineq_min_slack", "ineq_viol_max", "min_psd_eig")
        }
    # phase1 smoke honest record
    ph = OUT / "phase1_smoke.json"
    if ph.exists():
        d = json.loads(ph.read_text())
        out["phase1_clarabel_smoke"] = {
            "status": d.get("status"),
            "iterations": d.get("iterations"),
            "wall_time_s": d.get("wall_time_s"),
            "obj_val_primal": d.get("obj_val_primal"),
            "obj_val_dual": d.get("obj_val_dual"),
            "r_prim": d.get("r_prim"),
            "r_dual": d.get("r_dual"),
            "returned_x_p": d.get("solution", {}).get("p"),
            "returned_x_eq_residual": d.get("solution", {}).get("eq_residual"),
            "verdict": "CLARABEL NumericalError at iter 1; returned x=0 does not satisfy p=p0; no feasibility claim from CLARABEL",
        }
    (OUT / "certificate_crosscheck.json").write_text(json.dumps(L.json_safe(out), indent=2))
    for k in ("primal_maxp180", "primal_fixedcap180", "dual_maxp180", "dual_fixedcap180", "primal_lead_scs_probe", "phase1_clarabel_smoke"):
        if k in out:
            v = out[k]
            print(k, {kk: vv for kk, vv in v.items() if kk not in ("per_block", "dual_psd_block_min_eigs")})
    print("saved", OUT / "certificate_crosscheck.json")


if __name__ == "__main__":
    main()
