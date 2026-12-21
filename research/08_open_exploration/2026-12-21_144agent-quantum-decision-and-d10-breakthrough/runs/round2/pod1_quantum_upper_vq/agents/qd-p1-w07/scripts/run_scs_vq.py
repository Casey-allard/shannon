#!/usr/bin/env python3
"""qd-p1-w07 Round 2: long SCS run on VQ-strengthened degree-4 clique-localizer SDP.

SCS is a DIAGNOSTIC ONLY (no certificate claim).  Tasks:
  maxp  : min -p = c^T z, c=-e_0 (=qred), s.t. Aineq z + s_l = b_ineq, Apsd z + s_s = b_psd
  homog : homogeneous feasibility C_VQ ∩ {p=1}: vars [z; t], constraints
          [Aineq, -b_ineq][z;t]+s=0, [Apsd, -b_psd][z;t]+s=0, z[0]=1, c=0.
Model variants:
  red  : VQ_red4208_* (4208 vars, equalities eliminated exactly via VQ_T_4208_float)
  full : VQ_full_* (4957 vars, 749 equalities in zero cone)

Outputs (under this agent's outputs/):
  log_<tag>.txt        full verbose SCS iteration log (redirected by caller)
  <tag>_x.npz          raw SCS x,y,s (+ x_full for the reduced model)
  <tag>_receipt.json   status, iterations, objectives, residuals, PSD/dual eigs, hashes
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
RUN2 = AGENT.parent.parent
MODEL = RUN2 / "model"


def sha_arr(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def svec_to_mat(v, d):
    """Row-major upper-triangle sqrt(2)-scaled svec -> symmetric d x d matrix."""
    M = np.zeros((d, d))
    p = 0
    for i in range(d):
        for j in range(i, d):
            val = v[p] / np.sqrt(2.0) if i != j else v[p]
            M[i, j] = val
            M[j, i] = val
            p += 1
    return M


def load_model(variant):
    dims = np.load(MODEL / "VQ_psd_dims.npy").astype(int).tolist()
    if variant == "red":
        Apsd = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
        Aineq = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz").tocsr()
        q = np.load(MODEL / "VQ_red4208_q.npy")
        bpsd = np.load(MODEL / "VQ_red4208_bpsd.npy")
        bineq = np.load(MODEL / "VQ_red4208_bineq.npy")
        T = np.load(MODEL / "VQ_T_4208_float.npz")
        T = sp.csr_matrix((T["data"], T["indices"], T["indptr"]), shape=tuple(int(x) for x in T["shape"]))
        return {"variant": "red", "n": Apsd.shape[1], "Apsd": Apsd, "Aineq": Aineq,
                "q": q, "bpsd": bpsd, "bineq": bineq, "dims": dims, "T": T,
                "Aeq": None, "zeq": 0}
    else:
        Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
        Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
        Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
        q = np.load(MODEL / "VQ_full_q.npy")
        bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
        bineq = np.load(MODEL / "VQ_full_bineq.npy")
        return {"variant": "full", "n": Apsd.shape[1], "Apsd": Apsd, "Aineq": Aineq,
                "q": q, "bpsd": bpsd, "bineq": bineq, "dims": dims, "T": None,
                "Aeq": Aeq, "zeq": Aeq.shape[0]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", choices=["maxp", "homog"], default="maxp")
    ap.add_argument("--variant", choices=["red", "full"], default="red")
    ap.add_argument("--time-limit", type=float, default=1800.0)
    ap.add_argument("--eps-abs", type=float, default=1e-8)
    ap.add_argument("--eps-rel", type=float, default=1e-8)
    ap.add_argument("--eps-infeas", type=float, default=1e-9)
    ap.add_argument("--max-iters", type=int, default=500000)
    ap.add_argument("--tag", default="maxp_red")
    ap.add_argument("--warmstart", default=None, help="npz with x,y,s from previous SCS run (same task/variant)")
    ap.add_argument("--normalize", type=int, default=1)
    args = ap.parse_args()

    t0 = time.time()
    M = load_model(args.variant)
    dims = M["dims"]
    n = M["n"]
    print(f"[w07] loaded {args.variant} model n={n} Apsd={M['Apsd'].shape} nnz={M['Apsd'].nnz} "
          f"Aineq={M['Aineq'].shape} nnz={M['Aineq'].nnz} in {time.time()-t0:.1f}s; task={args.task}", flush=True)

    # assemble SCS data
    if args.task == "maxp":
        if args.variant == "red":
            A = sp.vstack([M["Aineq"], M["Apsd"]], format="csc")
            b = np.concatenate([M["bineq"], M["bpsd"]])
            c = M["q"].copy()
            cone = {"l": int(M["Aineq"].shape[0]), "s": dims}
            nvar = n
        else:
            A = sp.vstack([M["Aeq"], M["Aineq"], M["Apsd"]], format="csc")
            b = np.concatenate([np.zeros(M["Aeq"].shape[0]), M["bineq"], M["bpsd"]])
            c = M["q"].copy()
            cone = {"z": int(M["Aeq"].shape[0]), "l": int(M["Aineq"].shape[0]), "s": dims}
            nvar = n
        pvec = np.zeros(nvar); pvec[0] = 1.0  # p = x[0] = z[0]
        task_meta = {"task": "maxp", "objective": "min -p (c=-e0=q)", "p_index": 0}
    else:
        # homogeneous cone C ∩ {p=1}; variables [z; t]
        if args.variant == "red":
            Aineq_h = sp.hstack([M["Aineq"], sp.csc_matrix(-M["bineq"][:, None])], format="csc")
            Apsd_h = sp.hstack([M["Apsd"], sp.csc_matrix(-M["bpsd"][:, None])], format="csc")
            rowp = sp.csc_matrix((np.array([1.0]), (np.array([0]), np.array([0]))), shape=(1, n + 1))
            A = sp.vstack([rowp, Aineq_h, Apsd_h], format="csc")
            b = np.zeros(A.shape[0]); b[0] = 1.0  # zero-cone row: p = z[0] = 1
            c = np.zeros(n + 1)
            cone = {"z": 1, "l": int(M["Aineq"].shape[0]), "s": dims}
            nvar = n + 1
        else:
            Aeq_h = sp.hstack([M["Aeq"], sp.csc_matrix((M["Aeq"].shape[0], 1))], format="csc")
            Aineq_h = sp.hstack([M["Aineq"], sp.csc_matrix(-M["bineq"][:, None])], format="csc")
            Apsd_h = sp.hstack([M["Apsd"], sp.csc_matrix(-M["bpsd"][:, None])], format="csc")
            rowp = sp.csc_matrix((np.array([1.0]), (np.array([0]), np.array([0]))), shape=(1, n + 1))
            A = sp.vstack([Aeq_h, rowp, Aineq_h, Apsd_h], format="csc")
            b = np.zeros(A.shape[0]); b[int(M["Aeq"].shape[0])] = 1.0  # p = z[0] = 1
            c = np.zeros(n + 1)
            cone = {"z": int(M["Aeq"].shape[0]) + 1, "l": int(M["Aineq"].shape[0]), "s": dims}
            nvar = n + 1
        pvec = np.zeros(nvar); pvec[0] = 1.0
        task_meta = {"task": "homog", "objective": "feasibility C_VQ ∩ {p=1}, vars [z;t], c=0", "p_index": 0}

    print(f"[w07] assembled A {A.shape} nnz {A.nnz}; b nz {np.flatnonzero(b)[:5]}; c nz {np.flatnonzero(c)[:5]}", flush=True)

    data = {"A": A, "b": b, "c": c}
    if args.warmstart:
        ws = np.load(args.warmstart)
        xw = np.asarray(ws["x"], dtype=float)
        yw = np.asarray(ws["y"], dtype=float)
        sw = np.asarray(ws["s"], dtype=float)
        if xw.size == nvar:
            data["x"] = xw; data["y"] = yw; data["s"] = sw
            print(f"[w07] warm start loaded from {args.warmstart}", flush=True)
        else:
            print(f"[w07] warm start size mismatch x {xw.size} vs {nvar}; ignored", flush=True)

    import scs
    settings = dict(verbose=True, max_iters=int(args.max_iters),
                    eps_abs=float(args.eps_abs), eps_rel=float(args.eps_rel),
                    eps_infeas=float(args.eps_infeas),
                    time_limit_secs=float(args.time_limit),
                    normalize=bool(args.normalize))
    print(f"[w07] SCS settings {settings}", flush=True)
    t1 = time.time()
    try:
        sol = scs.solve(data, cone, **settings)
        err = None
    except Exception as exc:  # noqa: BLE001
        sol = None
        err = f"{type(exc).__name__}: {exc}"
    wall = time.time() - t1
    print(f"[w07] scs.solve returned after {wall:.1f}s err={err}", flush=True)

    rec = {
        "agent": "qd-p1-w07", "solver": "SCS", "scs_version": scs.__version__,
        "diagnostic_only": True,
        "variant": args.variant, "task": args.task, "tag": args.tag,
        "settings": settings, "warmstart": args.warmstart,
        "elapsed_s": wall, "load_s": t1 - t0, "error": err,
        "A_shape": [int(A.shape[0]), int(A.shape[1])], "A_nnz": int(A.nnz),
        "cone": {k: (v if isinstance(v, int) else list(v)) for k, v in cone.items()},
        "question": "does p -> 0, SCS report infeasible, or p stay > 0?",
    }
    if sol is None:
        rec["status"] = "solver_exception"
        (OUT / f"{args.tag}_receipt.json").write_text(json.dumps(rec, indent=2, default=str))
        return
    info = sol.get("info", {})
    x = np.asarray(sol["x"], dtype=float)
    y = np.asarray(sol["y"], dtype=float)
    s = np.asarray(sol["s"], dtype=float)
    info_json = {}
    for k, v in info.items():
        try:
            if isinstance(v, (str, bool, int, float)):
                info_json[k] = v
            elif isinstance(v, (np.floating, np.integer)):
                info_json[k] = v.item()
            else:
                info_json[k] = str(v)
        except Exception:
            info_json[k] = str(v)
    rec["info"] = info_json
    rec["status"] = info.get("status")
    rec["iterations"] = int(info.get("iter", -1)) if info.get("iter") is not None else None
    rec["x_l2"] = float(np.linalg.norm(x)); rec["x_linf"] = float(np.max(np.abs(x)))
    rec["x_sha256"] = sha_arr(x.astype("<f8"))
    rec["y_sha256"] = sha_arr(y.astype("<f8"))
    rec["s_sha256"] = sha_arr(s.astype("<f8"))
    rec["p"] = float(x[0])

    # ---- independent residuals at x ----
    z = x[:n]  # reduced coordinates (t excluded if homog)
    tval = float(x[n]) if args.task == "homog" else 1.0
    rec["t"] = tval
    rec["p_over_t"] = float(z[0] / tval) if tval != 0 else None
    # ineq rows: slack = b*t - A z >= 0
    r_ineq = M["Aineq"] @ z - M["bineq"] * tval
    rec["ineq_viol_max"] = float(np.max(np.maximum(r_ineq, 0.0)))
    rec["ineq_slack_min"] = float(np.min(M["bineq"] * tval - M["Aineq"] @ z))
    # eq residual if full model
    if args.variant == "full":
        r_eq = M["Aeq"] @ z
        rec["eq_max_abs"] = float(np.max(np.abs(r_eq))) if r_eq.size else 0.0
        if args.task == "homog":
            rec["p_eq_resid"] = float(abs(z[0] - 1.0))
    else:
        rec["eq_max_abs"] = 0.0
        rec["eq_note"] = "equalities eliminated exactly in reduced model"
        if args.task == "homog":
            rec["p_eq_resid"] = float(abs(z[0] - 1.0))
    # PSD primal blocks: slack = bpsd*t - Apsd z (row-major svec)
    sl = M["bpsd"] * tval - M["Apsd"] @ z
    off = 0
    min_eigs = {}
    mine = float("inf")
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        Mb = svec_to_mat(sl[off:off + cnt], d)
        ev = float(np.linalg.eigvalsh(0.5 * (Mb + Mb.T))[0])
        min_eigs[f"b{k}"] = ev
        if ev < mine:
            mine = ev
        off += cnt
    rec["min_psd_eig"] = float(mine)
    rec["block_min_eigs"] = min_eigs

    # ---- dual diagnostics: y = [y_zero, y_lin, y_psd] per cone layout ----
    nz = int(cone.get("z", 0)); ny_lin = int(cone["l"]); ny_psd = int(sum(d * (d + 1) // 2 for d in dims))
    y_z = y[:nz]; y_lin = y[nz:nz + ny_lin]; y_psd = y[nz + ny_lin:nz + ny_lin + ny_psd]
    rec["dual_zero_linf"] = float(np.max(np.abs(y_z))) if y_z.size else 0.0
    rec["dual_lin_min"] = float(np.min(y_lin)) if y_lin.size else None
    off = 0
    dual_min = {}
    dmin = float("inf")
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        Yb = svec_to_mat(y_psd[off:off + cnt], d)
        ev = float(np.linalg.eigvalsh(0.5 * (Yb + Yb.T))[0])
        dual_min[f"b{k}"] = ev
        if ev < dmin:
            dmin = ev
        off += cnt
    rec["dual_psd_min_eig"] = float(dmin)
    rec["dual_psd_block_min_eigs"] = dual_min
    # stationarity A^T y + c and dual objective b^T y
    stat = A.T @ y + c
    rec["dual_stationarity_linf"] = float(np.max(np.abs(stat)))
    rec["dual_stationarity_l2"] = float(np.linalg.norm(stat))
    bTy = float(b @ y)
    rec["bTy"] = bTy
    rec["neg_bTy"] = -bTy
    rec["pobj_reported"] = info.get("pobj")
    rec["dobj_reported"] = info.get("dobj")
    rec["dual_bound_p"] = bTy if args.task == "maxp" else None
    rec["primal_minus_dual_bound"] = float(z[0] - bTy) if args.task == "maxp" else None

    # full original x for reduced variant
    if args.variant == "red":
        xfull = M["T"] @ z
        rec["x_full_sha256"] = sha_arr(xfull.astype("<f8"))
        rec["p_reduced_vs_full"] = float(xfull[0] - x[0])
        # full eq residual on 749 eq rows? (not loaded; T derived from exact param)
        sav = {"x": x, "y": y, "s": s, "x_full": xfull}
    else:
        sav = {"x": x, "y": y, "s": s}
    np.savez_compressed(OUT / f"{args.tag}_xy.npz", **sav)
    rec["xy_file"] = str(OUT / f"{args.tag}_xy.npz")
    rec["xy_sha256"] = hashlib.sha256((OUT / f"{args.tag}_xy.npz").read_bytes()).hexdigest()
    (OUT / f"{args.tag}_receipt.json").write_text(json.dumps(rec, indent=2, default=str))
    print("[w07] summary:", json.dumps({k: rec[k] for k in (
        "status", "iterations", "elapsed_s", "p", "pobj_reported", "dobj_reported",
        "bTy", "ineq_viol_max", "eq_max_abs", "min_psd_eig",
        "dual_psd_min_eig", "dual_stationarity_linf") if k in rec}, default=str), flush=True)
    print(f"[w07] wrote {OUT / (args.tag + '_receipt.json')} and {OUT / (args.tag + '_xy.npz')}", flush=True)


if __name__ == "__main__":
    main()
