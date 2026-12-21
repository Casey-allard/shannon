#!/usr/bin/env python3
"""qd-p1-w17: independent SCS diagnostic cross-check on the cleaned reduced
m=11 K-lift model (read-only lead outputs Ared/bord/qred, verified in
verify_reduced_model.py).

Diagnostic ONLY (never a sole claim).

Tasks:
  maxp    : min -p  s.t. Aineq x + s>=0, Apsd x + s in PSD  (the lead max-p)
  fixedcap: feasibility with 49 p = 1 added (zero cone) -> is p=1/49 attained?
  fixedp  : feasibility with p = P0 (default 1/1000) added
  maxp_noineq : maxp with only PSD rows (diagnostic)
Records: status, iters, residuals (own computation), p, dual cone min eig,
dual stationarity, b^T y, block min eigs, timings. Saves arrays.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w17lib as L  # noqa: E402

LEAD = L.POD1 / "qd-pod1" / "outputs"


def load_reduced():
    Ared = sp.load_npz(LEAD / "Ared.npz").tocsc()
    bord = np.load(LEAD / "bord.npy")
    qred = np.load(LEAD / "qred.npy")
    meta = json.loads((Path(L.PRIOR_W06 / "m11") / "block_metadata.json").read_text())
    dims = [int(p["nreal"]) for p in meta["psd_meta"]]
    neq, nineq = 53, 44
    Aineq = Ared[neq:neq + nineq, :].tocsc()
    Apsd = Ared[neq + nineq:, :].tocsc()
    bineq = bord[neq:neq + nineq]
    bpsd = bord[neq + nineq:]
    return Ared, bord, qred, dims, Aineq, bineq, Apsd, bpsd


def eval_x(x, Ared, bord, dims, neq=53, nineq=44):
    x = np.asarray(x, dtype=float)
    res = Ared @ x - bord
    eq = res[:neq]
    ineq = res[neq:neq + nineq]
    psd = res[neq + nineq:]
    # slack = b - A x = -res
    min_eig = float("inf")
    per = {}
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        M = L.svec_to_mat(-psd[off:off + cnt], d)
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        per[k] = float(ev[0])
        min_eig = min(min_eig, float(ev[0]))
        off += cnt
    return {
        "p": float(x[0]),
        "x_l2": float(np.linalg.norm(x)),
        "x_linf": float(np.max(np.abs(x))),
        "eq_max_abs": float(np.max(np.abs(eq))) if eq.size else 0.0,
        "ineq_viol_max": float(np.max(np.maximum(ineq, 0.0))) if ineq.size else 0.0,
        "min_psd_eig": min_eig,
        "block_min_eigs": per,
        "x_sha256": L.sha256_arr(x),
    }


def eval_y(y, c, A2, b2, dims, nineq, nzero=0):
    y = np.asarray(y, dtype=float)
    stat = A2.T @ y + c
    ylin = y[nzero:nzero + nineq]
    ypsd = y[nzero + nineq:]
    min_eig = float("inf")
    off = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        M = L.svec_to_mat(ypsd[off:off + cnt], d)
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        min_eig = min(min_eig, float(ev[0]))
        off += cnt
    return {
        "dual_min_psd_eig": float(min_eig),
        "dual_ineq_min": float(np.min(ylin)) if ylin.size else 0.0,
        "dual_stationarity_linf": float(np.max(np.abs(stat))),
        "dual_bTy": float(b2 @ y),
        "y_sha256": L.sha256_arr(y),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", choices=["maxp", "fixedcap", "fixedp", "maxp_noineq"], default="maxp")
    ap.add_argument("--p0", type=float, default=1.0 / 1000.0)
    ap.add_argument("--eps", type=float, default=1e-5)
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--max-iters", type=int, default=20000)
    ap.add_argument("--tag", default="")
    args = ap.parse_args()
    import scs

    Ared, bord, qred, dims, Aineq, bineq, Apsd, bpsd = load_reduced()
    tag = args.tag or args.task
    if args.task == "maxp":
        A2 = sp.vstack([Aineq, Apsd]).tocsc()
        b2 = np.concatenate([bineq, bpsd])
        c = qred.copy()
        cone = {"l": 44, "s": dims}
        nzero = 0
        nineq_eff = 44
    elif args.task == "maxp_noineq":
        A2 = Apsd.tocsc()
        b2 = bpsd.copy()
        c = qred.copy()
        cone = {"s": dims}
        nzero = 0
        nineq_eff = 0
    elif args.task in ("fixedcap", "fixedp"):
        pval = 1.0 / 49.0 if args.task == "fixedcap" else args.p0
        row = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, Ared.shape[1]))
        A2 = sp.vstack([row, Aineq, Apsd]).tocsc()
        b2 = np.concatenate([np.array([pval]), bineq, bpsd])
        c = np.zeros(Ared.shape[1])
        cone = {"z": 1, "l": 44, "s": dims}
        nzero = 1
        nineq_eff = 44
    settings = dict(
        verbose=True,
        max_iters=args.max_iters,
        eps_abs=args.eps,
        eps_rel=args.eps,
        time_limit_secs=args.time_limit,
        normalize=True,
    )
    print(f"[w17-scs] task={tag} A2={A2.shape} nnz={A2.nnz} settings={settings}", flush=True)
    t0 = time.perf_counter()
    sol = scs.solve({"A": A2, "b": b2, "c": c}, cone, **settings)
    elapsed = time.perf_counter() - t0
    info = sol.get("info", {})
    rec = {
        "agent": "qd-p1-w17",
        "solver": "SCS",
        "scs_version": getattr(scs, "__version__", "?"),
        "diagnostic_only": True,
        "task": args.task,
        "settings": {k: v for k, v in settings.items() if k != "verbose"},
        "elapsed_s": elapsed,
        "status": info.get("status"),
        "status_val": info.get("status_val"),
        "iterations": info.get("iter"),
        "pobj": info.get("pobj"),
        "dobj": info.get("dobj"),
        "info_res_pri": info.get("res_pri"),
        "info_res_dual": info.get("res_dual"),
        "info_gap": info.get("gap"),
        "info_solve_time_ms": info.get("solve_time"),
    }
    x = sol.get("x")
    y = sol.get("y")
    if x is not None:
        ev = eval_x(x, Ared, bord, dims)
        rec["primal"] = ev
        np.savez_compressed(L.OUT / f"scs17_{tag}_x.npz", x=np.asarray(x))
        if args.task == "maxp":
            rec["objective_minus_p"] = float(qred @ x)
    if y is not None:
        dy = eval_y(y, c, A2, b2, dims, nineq_eff, nzero=nzero)
        rec["dual"] = dy
        np.savez_compressed(L.OUT / f"scs17_{tag}_y.npz", y=np.asarray(y))
        if args.task == "maxp":
            rec["implied_upper_bound_on_p"] = float(-dy["dual_bTy"])
            rec["dual_obj_minus_minus_p"] = float(-dy["dual_bTy"] - (info.get("dobj") if info.get("dobj") is not None else float("nan")))
    (L.OUT / f"scs17_{tag}.json").write_text(json.dumps(L.json_safe(rec), indent=2))
    print(
        json.dumps(
            {
                k: rec.get(k)
                for k in (
                    "task",
                    "elapsed_s",
                    "status",
                    "iterations",
                    "pobj",
                    "dobj",
                    "info_res_pri",
                    "info_res_dual",
                    "info_gap",
                )
            },
            indent=1,
        ),
        flush=True,
    )
    if x is not None:
        print("PRIMAL", {k: v for k, v in rec["primal"].items() if k != "block_min_eigs"}, flush=True)
    if y is not None:
        print("DUAL", rec["dual"], flush=True)


if __name__ == "__main__":
    main()
