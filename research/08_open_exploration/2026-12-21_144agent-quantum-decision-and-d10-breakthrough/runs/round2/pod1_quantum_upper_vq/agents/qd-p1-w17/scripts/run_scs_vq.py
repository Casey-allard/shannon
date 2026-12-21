#!/usr/bin/env python3
"""qd-p1-w17 Round-2: SCS diagnostic runs on the VQ-strengthened model
(reduced 4208 row-major).  SCS is diagnostic only; never a sole claim.

Tasks
  maxp      : min -p  s.t. Aineq z + s = bineq (s>=0), Apsd z + s = bpsd (s in PSD)
  feas_p    : feasibility (c=0) with p = p0 added (zero cone); SCS may report
              primal infeasible and return a dual y (numerical Farkas candidate)
  maxp_p    : c = qred with p = p0 added (for comparison)
  elastic_p : min t  s.t. p=p0, bineq-Aineq z + t >=0, bpsd-Apsd z + t I >=0, t>=0
  farkas_p  : direct dual Farkas margin SDP for the p=p0 feasibility system:
              max t  s.t. z in K*, A^T z = 0, b^T z + t <= 0,
              sum diag(z_psd)+sum z_nonneg+sum(u+v) = 1, z_zero = u-v.
              Solved with SCS (diagnostic).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scs

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w17vq as L  # noqa: E402


def _save(name, **arrs):
    np.savez_compressed(L.OUT / name, **arrs)


def _eval_reduced_x(z, red):
    z = np.asarray(z, dtype=float)
    r = L.reduced_eval_x(z, red)
    return r


def _eval_dual_maxp(y, red):
    """y ordered as SCS cone [l:44, s:dims] on rows [ineq; PSD rowmajor]."""
    y = np.asarray(y, dtype=float)
    dims = red["dims"]
    n_ineq = 44
    y_nn = y[:n_ineq]
    y_psd = y[n_ineq:]
    mins = L.psd_block_min_eigs(y_psd, dims)
    stat_red = red["Aineq_red"].T @ y_nn + red["Ared_rm"].T @ y_psd + red["qred"]
    bTy = float(red["bineq"] @ y_nn + red["bpsd"] @ y_psd)
    return {
        "dual_min_psd_eig": float(min(mins)),
        "dual_psd_block_min_eigs": mins,
        "dual_nonneg_min": float(np.min(y_nn)),
        "reduced_stationarity_linf": float(np.max(np.abs(stat_red))),
        "reduced_stationarity_l2": float(np.linalg.norm(stat_red)),
        "bTy": bTy,
        "implied_upper_bound_on_p": bTy,
        "y_sha256": L.sha256_arr(y),
    }


def _eval_dual_feas(y, red, p0, dims):
    """y ordered as SCS cone [z:1, l:44, s:dims] for augmented rows [eq p=p0; ineq; PSD]."""
    y = np.asarray(y, dtype=float)
    yz = y[:1]
    y_nn = y[1:1 + 44]
    y_psd = y[1 + 44:]
    mins = L.psd_block_min_eigs(y_psd, dims)
    e0 = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, red["Ared_rm"].shape[1]))
    stat = e0.T @ yz + red["Aineq_red"].T @ y_nn + red["Ared_rm"].T @ y_psd
    bTy = float(p0 * yz[0] + red["bineq"] @ y_nn + red["bpsd"] @ y_psd)
    return {
        "dual_eq_multiplier": float(yz[0]),
        "dual_min_psd_eig": float(min(mins)),
        "dual_psd_block_min_eigs": mins,
        "dual_nonneg_min": float(np.min(y_nn)),
        "reduced_stationarity_linf": float(np.max(np.abs(stat))),
        "reduced_stationarity_l2": float(np.linalg.norm(stat)),
        "bTy": bTy,
        "farkas_negative_bTy": bool(bTy < 0),
        "y_sha256": L.sha256_arr(y),
    }


def task_maxp(red, args, tag):
    dims = red["dims"]
    A2 = sp.vstack([red["Aineq_red"], red["Ared_rm"]]).tocsc()
    b2 = np.concatenate([red["bineq"], red["bpsd"]])
    c = red["qred"].copy()
    cone = {"l": 44, "s": dims}
    settings = dict(verbose=True, max_iters=args.max_iters, eps_abs=args.eps, eps_rel=args.eps,
                    time_limit_secs=args.time_limit, normalize=True)
    print(f"[w17vq-scs] task={tag} A={A2.shape} nnz={A2.nnz} settings={ {k:v for k,v in settings.items() if k!='verbose'} }", flush=True)
    t0 = time.perf_counter()
    sol = scs.solve({"A": A2, "b": b2, "c": c}, cone, **settings)
    el = time.perf_counter() - t0
    info = sol.get("info", {})
    rec = {
        "agent": "qd-p1-w17", "solver": "SCS", "scs_version": getattr(scs, "__version__", "?"),
        "diagnostic_only": True, "task": tag, "model": "VQ reduced4208 row-major",
        "settings": {k: v for k, v in settings.items() if k != "verbose"},
        "elapsed_s": el, "status": info.get("status"), "status_val": info.get("status_val"),
        "iterations": info.get("iter"), "pobj": info.get("pobj"), "dobj": info.get("dobj"),
        "info_res_pri": info.get("res_pri"), "info_res_dual": info.get("res_dual"),
        "info_gap": info.get("gap"),
    }
    x = sol.get("x"); y = sol.get("y")
    if x is not None:
        rec["primal"] = _eval_reduced_x(x, red)
        _save(f"scs_vq_{tag}_x.npz", x=np.asarray(x))
    if y is not None:
        rec["dual"] = _eval_dual_maxp(y, red)
        _save(f"scs_vq_{tag}_y.npz", y=np.asarray(y))
    (L.OUT / f"scs_vq_{tag}.json").write_text(json.dumps(L.json_safe(rec), indent=2))
    return rec


def task_feas_p(red, args, tag, p0, c_mode="zero"):
    dims = red["dims"]
    n = red["Ared_rm"].shape[1]
    row0 = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, n))
    A2 = sp.vstack([row0, red["Aineq_red"], red["Ared_rm"]]).tocsc()
    b2 = np.concatenate([np.array([p0]), red["bineq"], red["bpsd"]])
    c = np.zeros(n) if c_mode == "zero" else red["qred"].copy()
    cone = {"z": 1, "l": 44, "s": dims}
    settings = dict(verbose=True, max_iters=args.max_iters, eps_abs=args.eps, eps_rel=args.eps,
                    time_limit_secs=args.time_limit, normalize=True)
    print(f"[w17vq-scs] task={tag} p0={p0} A={A2.shape} nnz={A2.nnz} c={c_mode}", flush=True)
    t0 = time.perf_counter()
    sol = scs.solve({"A": A2, "b": b2, "c": c}, cone, **settings)
    el = time.perf_counter() - t0
    info = sol.get("info", {})
    rec = {
        "agent": "qd-p1-w17", "solver": "SCS", "scs_version": getattr(scs, "__version__", "?"),
        "diagnostic_only": True, "task": tag, "p0": p0, "c_mode": c_mode,
        "model": "VQ reduced4208 row-major + eq p=p0",
        "settings": {k: v for k, v in settings.items() if k != "verbose"},
        "elapsed_s": el, "status": info.get("status"), "status_val": info.get("status_val"),
        "iterations": info.get("iter"), "pobj": info.get("pobj"), "dobj": info.get("dobj"),
        "info_res_pri": info.get("res_pri"), "info_res_dual": info.get("res_dual"),
        "info_gap": info.get("gap"),
    }
    x = sol.get("x"); y = sol.get("y")
    if x is not None:
        rec["primal"] = _eval_reduced_x(x, red)
        _save(f"scs_vq_{tag}_x.npz", x=np.asarray(x))
    if y is not None:
        rec["dual"] = _eval_dual_feas(y, red, p0, dims)
        _save(f"scs_vq_{tag}_y.npz", y=np.asarray(y))
    (L.OUT / f"scs_vq_{tag}.json").write_text(json.dumps(L.json_safe(rec), indent=2))
    return rec


def task_elastic_p(red, args, tag, p0):
    dims = red["dims"]
    n = red["Ared_rm"].shape[1]
    N = n + 1  # [z, t]
    # zero row: z[0] = p0
    r0 = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, N))
    h0 = np.array([float(p0)])
    # nonneg: Aineq_red z - t + s = bineq ; and t >= 0: -t + s = 0
    Ax_in = sp.hstack([red["Aineq_red"], sp.csc_matrix((44, 1))]).tocsc()
    tcol = sp.csc_matrix((np.full(45, -1.0), (np.arange(45), np.full(45, n))), shape=(45, N))
    rows_in = sp.vstack([Ax_in, sp.csc_matrix((1, N))]).tocsc() + tcol
    h_in = np.concatenate([red["bineq"], [0.0]])
    # PSD: Apsd_red z - t * svec(I) + s = bpsd (row-major)
    dpos = L.rm_diag_indices(dims)
    dvec = np.zeros(red["Ared_rm"].shape[0])
    dvec[dpos] = 1.0
    Ax_psd = sp.hstack([red["Ared_rm"], sp.csc_matrix((red["Ared_rm"].shape[0], 1))]).tocsc()
    tcol2 = sp.csc_matrix((-dvec, (np.arange(dvec.size), np.full(dvec.size, n))), shape=(dvec.size, N))
    rows_psd = Ax_psd + tcol2
    h_psd = red["bpsd"]
    A2 = sp.vstack([r0, rows_in, rows_psd]).tocsc()
    b2 = np.concatenate([h0, h_in, h_psd])
    c = np.zeros(N); c[n] = 1.0
    cone = {"z": 1, "l": 45, "s": dims}
    settings = dict(verbose=True, max_iters=args.max_iters, eps_abs=args.eps, eps_rel=args.eps,
                    time_limit_secs=args.time_limit, normalize=True)
    print(f"[w17vq-scs] task={tag} p0={p0} A={A2.shape} nnz={A2.nnz}", flush=True)
    t0 = time.perf_counter()
    sol = scs.solve({"A": A2, "b": b2, "c": c}, cone, **settings)
    el = time.perf_counter() - t0
    info = sol.get("info", {})
    rec = {
        "agent": "qd-p1-w17", "solver": "SCS", "scs_version": getattr(scs, "__version__", "?"),
        "diagnostic_only": True, "task": tag, "problem": "elastic_phase1", "p0": p0,
        "model": "VQ reduced4208 row-major + eq p=p0 + t shift",
        "settings": {k: v for k, v in settings.items() if k != "verbose"},
        "elapsed_s": el, "status": info.get("status"), "status_val": info.get("status_val"),
        "iterations": info.get("iter"), "pobj": info.get("pobj"), "dobj": info.get("dobj"),
        "info_res_pri": info.get("res_pri"), "info_res_dual": info.get("res_dual"),
        "info_gap": info.get("gap"),
    }
    if sol.get("x") is not None:
        w = np.asarray(sol["x"], dtype=float)
        z = w[:n]; tval = float(w[n])
        s = b2 - A2 @ w
        rec["solution"] = {
            "t": tval,
            "p": float(z[0]),
            "eq_residual": float(abs(s[0])),
            "ineq_min_slack_shifted": float(np.min(s[1:1 + 44])),
            "t_nonneg_slack": float(s[1 + 44]),
            "min_psd_eig_shifted_cone": float(np.min(L.psd_block_min_eigs(s[46:], dims))),
            "orig_x_eval": _eval_reduced_x(z, red),
            "z_sha256": L.sha256_arr(z),
        }
        _save(f"scs_vq_{tag}_x.npz", x=z, t=np.array([tval]))
    if sol.get("y") is not None:
        _save(f"scs_vq_{tag}_y.npz", y=np.asarray(sol["y"]))
    (L.OUT / f"scs_vq_{tag}.json").write_text(json.dumps(L.json_safe(rec), indent=2))
    return rec


def build_farkas_p(red, p0):
    """CLARABEL/SCS-compatible data for the dual Farkas margin SDP of the
    p=p0 feasibility system. Rows of returned A are in SCS cone order:
    [zero(n+1); nonneg(44+2+1); PSD(row-major dims)], with
    cone = {'z': n+1, 'l': 44+2+1, 's': dims}.
    Variables w = [t, z_psd(nP), z_nonneg(44), u(1), v(1)].
    """
    dims = red["dims"]
    n = red["Ared_rm"].shape[1]
    nP = int(red["Ared_rm"].shape[0])
    N = 1 + nP + 44 + 2
    it = 0
    izp = 1
    izn = 1 + nP
    iu = 1 + nP + 44
    iv = iu + 1
    # PSD slack rows (nP rows): s = z_psd
    rng = np.arange(nP)
    Rpsd = sp.csc_matrix((-np.ones(nP), (rng, izp + rng)), shape=(nP, N))
    # zero rows: stationarity (n rows) + normalization (1 row)
    # A_sys^T z = e0^T u - e0^T v + Aineq_red^T z_nonneg + Ared_rm^T z_psd = 0
    Mstat = sp.hstack(
        [
            sp.csc_matrix((n, 1)),
            red["Ared_rm"].T.tocsc(),
            red["Aineq_red"].T.tocsc(),
            sp.csc_matrix(([1.0], ([0], [0])), shape=(n, 1)),
            sp.csc_matrix(([-1.0], ([0], [0])), shape=(n, 1)),
        ],
        format="csc",
    )
    normrow = np.zeros((1, N))
    normrow[0, izp + L.rm_diag_indices(dims)] = 1.0
    normrow[0, izn:izn + 44] = 1.0
    normrow[0, iu:iu + 2] = 1.0
    Mzero = sp.vstack([Mstat, sp.csc_matrix(normrow)], format="csc")
    hzero = np.zeros(n + 1)
    hzero[n] = 1.0
    # nonneg rows: z_nonneg (44), u, v, margin
    nn = 44 + 2 + 1
    Ann = sp.lil_matrix((nn, N))
    for k in range(44):
        Ann[k, izn + k] = -1.0
    Ann[44, iu] = -1.0
    Ann[45, iv] = -1.0
    # margin row: s = -(t + b^T z) >= 0 ; b = [p0 (zero); bineq; bpsd]
    mrow = 46
    Ann[mrow, 0] = 1.0
    Ann[mrow, izp:izp + nP] = red["bpsd"]
    Ann[mrow, izn:izn + 44] = red["bineq"]
    Ann[mrow, iu] = p0
    Ann[mrow, iv] = -p0
    Ann = Ann.tocsc()
    A = sp.vstack([Mzero, Ann, Rpsd]).tocsc()
    b = np.concatenate([hzero, np.zeros(nn), np.zeros(nP)])
    c = np.zeros(N)
    c[0] = -1.0
    cone = {"z": n + 1, "l": nn, "s": dims}
    meta = {"N": N, "nP": nP, "n": n, "izp": izp, "izn": izn, "iu": iu, "iv": iv, "p0": float(p0)}
    return A, b, c, cone, meta


def task_farkas_p(red, args, tag, p0):
    A, b, c, cone, meta = build_farkas_p(red, p0)
    settings = dict(verbose=True, max_iters=args.max_iters, eps_abs=args.eps, eps_rel=args.eps,
                    time_limit_secs=args.time_limit, normalize=True)
    print(f"[w17vq-scs] task={tag} FARKAS p0={p0} A={A.shape} nnz={A.nnz} N={meta['N']}", flush=True)
    t0 = time.perf_counter()
    sol = scs.solve({"A": A, "b": b, "c": c}, cone, **settings)
    el = time.perf_counter() - t0
    info = sol.get("info", {})
    rec = {
        "agent": "qd-p1-w17", "solver": "SCS", "scs_version": getattr(scs, "__version__", "?"),
        "diagnostic_only": True, "task": tag, "problem": "farkas_dual_margin", "p0": p0,
        "settings": {k: v for k, v in settings.items() if k != "verbose"},
        "elapsed_s": el, "status": info.get("status"), "status_val": info.get("status_val"),
        "iterations": info.get("iter"), "pobj": info.get("pobj"), "dobj": info.get("dobj"),
        "info_res_pri": info.get("res_pri"), "info_res_dual": info.get("res_dual"),
        "info_gap": info.get("gap"), "N": meta["N"], "A_shape": list(A.shape), "A_nnz": int(A.nnz),
    }
    if sol.get("x") is not None:
        w = np.asarray(sol["x"], dtype=float)
        tval = float(w[0])
        dims = red["dims"]
        nP = meta["nP"]
        zpsd = w[meta["izp"]:meta["izp"] + nP]
        znn = w[meta["izn"]:meta["izn"] + 44]
        u = w[meta["iu"]]
        v = w[meta["iv"]]
        zzero = u - v
        # evaluate Farkas conditions directly
        stat = np.asarray(red["Aineq_red"].T @ znn + red["Ared_rm"].T @ zpsd, dtype=float).ravel()
        stat[0] += zzero
        bTz = float(p0 * zzero + red["bineq"] @ znn + red["bpsd"] @ zpsd)
        mins = L.psd_block_min_eigs(zpsd, dims)
        normv = float(np.sum(zpsd[L.rm_diag_indices(dims)]) + np.sum(znn) + u + v)
        rec["solution"] = {
            "t_margin": tval,
            "bTz": bTz,
            "minus_bTz": -bTz,
            "stationarity_linf": float(np.max(np.abs(stat))),
            "z_psd_min_eig": float(min(mins)),
            "z_psd_block_min_eigs": mins,
            "z_nonneg_min": float(np.min(znn)) if znn.size else 0.0,
            "u": float(u), "v": float(v),
            "normalization": normv,
            "t_plus_bTz": float(tval + bTz),
            "certificate_positive_margin": bool(tval > 0),
            "z_sha256": L.sha256_arr(w),
        }
        _save(f"scs_vq_{tag}_w.npz", w=w)
    (L.OUT / f"scs_vq_{tag}.json").write_text(json.dumps(L.json_safe(rec), indent=2))
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", choices=["maxp", "feas_p", "maxp_p", "elastic_p", "farkas_p"], required=True)
    ap.add_argument("--p0", type=float, default=1.0 / 49.0)
    ap.add_argument("--eps", type=float, default=1e-4)
    ap.add_argument("--time-limit", type=float, default=60.0)
    ap.add_argument("--max-iters", type=int, default=20000)
    ap.add_argument("--tag", default="")
    args = ap.parse_args()
    import scs  # noqa: F401 (imported for version)

    red = L.load_reduced()
    if args.task == "maxp":
        tag = args.tag or "maxp"
        rec = task_maxp(red, args, tag)
    elif args.task == "feas_p":
        tag = args.tag or f"feas_p{args.p0:g}"
        rec = task_feas_p(red, args, tag, args.p0, c_mode="zero")
    elif args.task == "maxp_p":
        tag = args.tag or f"maxp_p{args.p0:g}"
        rec = task_feas_p(red, args, tag, args.p0, c_mode="q")
    elif args.task == "elastic_p":
        tag = args.tag or f"elastic_p{args.p0:g}"
        rec = task_elastic_p(red, args, tag, args.p0)
    elif args.task == "farkas_p":
        tag = args.tag or f"farkas_p{args.p0:g}"
        rec = task_farkas_p(red, args, tag, args.p0)
    print(json.dumps(
        {k: rec.get(k) for k in ("task", "elapsed_s", "status", "iterations", "pobj", "dobj",
                                  "info_res_pri", "info_res_dual", "info_gap")}, indent=1), flush=True)
    for blk in ("primal", "dual", "solution"):
        if blk in rec:
            v = rec[blk]
            print(blk.upper(), json.dumps({k: vv for k, vv in v.items() if k != "psd_block_min_eigs" and k != "dual_psd_block_min_eigs"}, indent=1), flush=True)


if __name__ == "__main__":
    main()
