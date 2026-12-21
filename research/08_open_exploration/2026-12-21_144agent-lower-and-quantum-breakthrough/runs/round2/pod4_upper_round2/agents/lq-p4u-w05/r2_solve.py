#!/usr/bin/env python3
"""Round-2 (R2-5) primary direct-CLARABEL solver for the full K clique-localizer lift.

Builds the w06 degree-4 minimal lift (mode K, 4,957 variables at m=11) with the
sparse svec pipeline and solves it with the direct CLARABEL Python API.
Saves raw primal x, dual z, primal slack s, reconstructed primal/dual PSD block
matrices, hashes, status, objectives, residuals, settings and timing after each
solve; appends compact receipts to outputs/r2_runs.json continuously.
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from direct_sdp import (
    SvecBlock,
    block_scale_frobenius,
    column_norm_scale,
    column_max_scale,
    settings_dict,
    smat,
    solve,
)
from clique_data import build_clique_data

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)
RUNS_PATH = OUT / "r2_runs.json"


def sha256_arr(a) -> str:
    a = np.ascontiguousarray(a)
    return hashlib.sha256(a.tobytes()).hexdigest()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_runs():
    if RUNS_PATH.exists():
        with open(RUNS_PATH, encoding="utf-8") as fh:
            return json.load(fh)
    return {"agent": "lq-p4u-w05", "pod": "pod4_upper_r2", "seat": 5, "task": "task-32", "runs": {}}


def save_runs(d):
    tmp = RUNS_PATH.with_suffix(".json.tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(d, fh, indent=1, default=str)
    tmp.replace(RUNS_PATH)


def settings_used(s):
    keys = (
        "tol_gap_abs", "tol_gap_rel", "tol_feas", "max_iter", "presolve_enable",
        "equilibrate_enable", "equilibrate_max_iter", "equilibrate_min_scaling",
        "equilibrate_max_scaling", "iterative_refinement_enable",
        "static_regularization_enable", "dynamic_regularization_enable", "verbose",
    )
    return {k: getattr(s, k) for k in keys if hasattr(s, k)}


def psd_layout(data, p_fixed=None, phase1=False):
    me = data.eq_rows.shape[0] + (1 if p_fixed is not None else 0)
    mi = data.ineq_rows.shape[0] + (1 if phase1 else 0)
    names, sizes, nbs, starts = [], [], [], []
    pos = me + mi
    for blk in data.blocks:
        d = blk.size
        nb = d * (d + 1) // 2
        names.append(blk.name)
        sizes.append(int(d))
        nbs.append(int(nb))
        starts.append(int(pos))
        pos += nb
    return {"n_eq": int(me), "n_ineq": int(mi), "block_names": names, "block_sizes": sizes,
            "block_svec_counts": nbs, "psd_row_starts": starts, "total_rows": int(pos)}


def save_raw(key, rec, data, settings, meta):
    """Save raw x/z/s plus reconstructed PSD matrices and hashes to outputs/."""
    x = np.asarray(rec["x"], dtype=float)
    z = np.asarray(rec["z"], dtype=float)
    s = np.asarray(rec["s"], dtype=float)
    p_fixed = meta.get("p_fixed")
    phase1 = bool(meta.get("phase1", False))
    lay = psd_layout(data, p_fixed=p_fixed, phase1=phase1)
    arrays = {"x": x, "z": z, "s": s,
              "block_sizes": np.array(lay["block_sizes"], dtype=np.int32),
              "block_svec_counts": np.array(lay["block_svec_counts"], dtype=np.int32),
              "psd_row_starts": np.array(lay["psd_row_starts"], dtype=np.int64)}
    # split dual variables
    me, mi = lay["n_eq"], lay["n_ineq"]
    arrays["z_eq"] = z[:me]
    arrays["z_ineq"] = z[me:me + mi]
    # reconstructed primal/dual PSD matrices for each block
    primal_mats, dual_mats = {}, {}
    for i, blk in enumerate(data.blocks):
        d = blk.size
        zb = z[lay["psd_row_starts"][i]: lay["psd_row_starts"][i] + lay["block_svec_counts"][i]]
        Z = smat(zb, d)
        M = data.eval_block(i, x)
        nm = blk.name.replace(":", "_").replace("+", "p").replace(" ", "_")
        dual_mats[nm] = Z
        primal_mats[nm] = M
        arrays["dual_psd__" + nm] = Z
        arrays["primal_psd__" + nm] = M
    npz_path = OUT / f"raw_{key}.npz"
    np.savez_compressed(str(npz_path), **arrays)
    hashes = {
        "npz_file_sha256": sha256_file(npz_path),
        "x_sha256": sha256_arr(x),
        "z_sha256": sha256_arr(z),
        "s_sha256": sha256_arr(s),
    }
    # compact summary
    pr = rec.get("primal", {})
    du = rec.get("dual", {})
    summary = {
        "key": key,
        "meta": meta,
        "solver": "CLARABEL",
        "status": rec.get("status"),
        "raw_status": rec.get("raw_status"),
        "exception": rec.get("exception"),
        "iterations": rec.get("iterations"),
        "wall_time_s": rec.get("wall_time_s"),
        "solve_time_s": rec.get("solve_time_s"),
        "solver_obj_val": rec.get("raw_obj_primal"),
        "solver_obj_val_dual": rec.get("raw_obj_dual"),
        "solver_r_prim": rec.get("r_prim_clarabel"),
        "solver_r_dual": rec.get("r_dual_clarabel"),
        "conic": rec.get("conic"),
        "settings": settings_used(settings),
        "primal": {
            "p": pr.get("p"),
            "phase1_t": pr.get("phase1_t"),
            "p_fixed_residual": pr.get("p_fixed_residual"),
            "max_abs_eq_residual": pr.get("max_abs_eq_residual"),
            "max_ineq_violation": pr.get("max_ineq_violation"),
            "min_block_eig": pr.get("min_block_eig"),
            "min_rel_block_eig": pr.get("min_rel_block_eig"),
            "blocks": [
                {k: b[k] for k in ("name", "size", "min_eig", "max_eig", "norm_max_abs", "rel_min_eig")}
                for b in pr.get("blocks", [])
            ],
        },
        "dual": {
            "min_dual_block_eig": du.get("min_dual_block_eig"),
            "min_dual_rel_eig": du.get("min_dual_rel_eig"),
            "min_z_ineq": du.get("min_z_ineq"),
            "z_eq_l2": du.get("z_eq_l2"),
            "z_ineq_l2": du.get("z_ineq_l2"),
            "z_l2": du.get("z_l2"),
            "stationarity_inf": du.get("stationarity_inf"),
            "stationarity_x_inf": du.get("stationarity_x_inf"),
            "stationarity_t": du.get("stationarity_t"),
            "b_dot_z": du.get("b_dot_z"),
            "obj_dual": du.get("obj_dual"),
            "farkas_margin": du.get("farkas_margin_b_dot_z_over_norm"),
            "blocks": [
                {k: b[k] for k in ("name", "size", "min_eig", "max_eig", "norm_max_abs", "rel_min_eig", "svec_norm")}
                for b in du.get("blocks", [])
            ],
        },
        "layout": lay,
        "arrays": {
            "npz": str(npz_path.name),
            **hashes,
            "x_shape": list(x.shape), "z_shape": list(z.shape), "s_shape": list(s.shape),
        },
    }
    meta_path = OUT / f"raw_{key}.meta.json"
    with open(meta_path, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=1, default=str)
    summary["meta_file_sha256"] = sha256_file(meta_path)
    return summary


def build(m: int):
    t0 = time.perf_counter()
    print(f"[m={m}] building mode K model ...", flush=True)
    data, aux = build_clique_data(m, "K", verbose=True)
    bt = time.perf_counter() - t0
    info = {
        "m": m, "mode": "K", "n_variables": data.n, "n_blocks": len(data.blocks),
        "block_names": [b.name for b in data.blocks],
        "block_sizes": [b.size for b in data.blocks],
        "block_svec_counts": [b.size * (b.size + 1) // 2 for b in data.blocks],
        "coef_nnz": int(sum(b.coef_svec.nnz for b in data.blocks)),
        "n_equality_rows": int(data.eq_rows.shape[0]),
        "n_inequality_rows": int(data.ineq_rows.shape[0]),
        "meta": {k: v for k, v in data.meta.items() if k != "global_sel"},
        "build_time_s": bt,
    }
    with open(OUT / f"build_m{m}.json", "w", encoding="utf-8") as fh:
        json.dump(info, fh, indent=1, default=str)
    print(f"[m={m}] built: n={data.n} blocks={len(data.blocks)} nnz={info['coef_nnz']} t={bt:.1f}s", flush=True)
    return data, aux, info


def pre_scale_data(data, var_scale, block_scale):
    """Apply x = var_scale*y and block weights in place (returns new data copy)."""
    d = data.copy()
    vs = np.asarray(var_scale, dtype=float)
    ws = np.asarray(block_scale, dtype=float)
    for k, blk in enumerate(d.blocks):
        w = float(ws[k])
        if isinstance(blk, SvecBlock):
            C = blk.coef_svec
            # scale columns by var_scale
            C2 = C @ sp.diags(vs)
            if w != 1.0:
                C2 = sp.diags(np.full(C2.shape[0], w)) @ C2
            blk.coef_svec = C2.tocsr()
            if w != 1.0:
                blk.const_svec = blk.const_svec * w
        else:
            blk.coef = blk.coef * vs[None, None, :] * w
            blk.const = blk.const * w
    d.eq_rows = d.eq_rows * vs[None, :]
    d.ineq_rows = d.ineq_rows * vs[None, :]
    d.q_max_p = d.q_max_p * vs
    return d


def run_task(m, data, task, settings, p_fixed=None, scaling="colnorm_blockscaled", tag=None, var_scale_name=None):
    runkey = tag or f"m{m}_{task}_{scaling}" + (f"_p{p_fixed}" if p_fixed is not None else "")
    var_scale = column_norm_scale(data, include_rows=True)
    block_scale = block_scale_frobenius(data)
    if scaling == "none":
        var_scale = np.ones(data.n)
        block_scale = np.ones(len(data.blocks))
    elif scaling == "colnorm":
        block_scale = np.ones(len(data.blocks))
    elif scaling == "colnorm_blockscaled":
        pass
    elif scaling == "colmax_blockscaled":
        var_scale = column_max_scale(data, include_rows=True)
    elif scaling == "blockscaled":
        var_scale = np.ones(data.n)
    else:
        raise ValueError(scaling)
    print(f"[{runkey}] solving task={task} scaling={scaling} ...", flush=True)
    t0 = time.perf_counter()
    try:
        if task == "maxp":
            r = solve(data, settings=settings, var_scale=var_scale, block_scale=block_scale, objective="max_p")
            phase1 = False
        elif task == "feas":
            r = solve(data, settings=settings, var_scale=var_scale, block_scale=block_scale,
                      p_fixed=p_fixed, objective="feas")
            phase1 = False
        elif task == "phase1":
            r = solve(data, settings=settings, var_scale=var_scale, block_scale=block_scale,
                      phase1=True, phase1_block_coeff=np.ones(len(data.blocks)),
                      phase1_t_scale=1.0, objective="phase1")
            phase1 = True
        else:
            raise ValueError(task)
    except Exception as exc:  # noqa: BLE001
        print(f"[{runkey}] EXCEPTION {type(exc).__name__}: {exc}", flush=True)
        r = {"status": "EXCEPTION", "exception": f"{type(exc).__name__}: {exc}", "wall_time_s": time.perf_counter() - t0}
        phase1 = (task == "phase1")
    print(f"[{runkey}] solve returned status={r.get('status')} exc={r.get('exception')} wall={time.perf_counter()-t0:.1f}s", flush=True)
    meta = {
        "m": m, "mode": "K", "task": task, "p_fixed": p_fixed, "phase1": phase1,
        "scaling": scaling,
        "scaling_description": {
            "var_scale": "column_norm (blocks + rows), x=diag(scale)*y" if scaling != "none" else "none",
            "block_scale": "w_k=1/max|coeff block k|" if "blockscaled" in scaling or scaling == "blockscaled" else "none",
        },
        "settings_repr": str(settings_used(settings)),
        "total_wall_s": time.perf_counter() - t0,
    }
    summary = None
    if r.get("x") is not None and r.get("z") is not None:
        try:
            summary = save_raw(runkey, r, data, settings, meta)
            print(f"[{runkey}] saved raw_{runkey}.npz sha={summary['arrays']['npz_file_sha256'][:16]}", flush=True)
        except Exception as exc:  # noqa: BLE001
            print(f"[{runkey}] save_raw failed: {type(exc).__name__}: {exc}", flush=True)
            summary = {"key": runkey, "meta": meta, "status": r.get("status"), "exception": r.get("exception"),
                       "save_error": f"{type(exc).__name__}: {exc}"}
    else:
        summary = {"key": runkey, "meta": meta, "status": r.get("status"), "exception": r.get("exception"),
                   "iterations": r.get("iterations"), "wall_time_s": r.get("wall_time_s"),
                   "solver_obj_val": r.get("raw_obj_primal"), "solver_obj_val_dual": r.get("raw_obj_dual"),
                   "settings": settings_used(settings)}
    runs = load_runs()
    runs["runs"][runkey] = summary
    save_runs(runs)
    # concise print
    if summary.get("primal"):
        pr = summary["primal"]
        du = summary.get("dual", {})
        print(f"[{runkey}] p={pr.get('p')} t={pr.get('phase1_t')} min_eig={pr.get('min_block_eig')} "
              f"eq={pr.get('max_abs_eq_residual')} ineq={pr.get('max_ineq_violation')} "
              f"dual_obj={du.get('obj_dual')} dual_min_eig={du.get('min_dual_block_eig')} b.z={du.get('b_dot_z')}", flush=True)
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, nargs="+", default=[10, 11])
    ap.add_argument("--tasks", default="maxp")
    ap.add_argument("--scalings", default="colnorm_blockscaled")
    ap.add_argument("--p-grid", default="0.001,0.0005,0.0001")
    ap.add_argument("--max-iter", type=int, default=200)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--time-limit", type=float, default=None)
    args = ap.parse_args()
    settings = settings_dict(verbose=False, tol_gap_abs=args.tol, tol_gap_rel=args.tol,
                             tol_feas=args.tol, max_iter=args.max_iter)
    if args.time_limit is not None:
        settings.time_limit = float(args.time_limit)
    for m in args.m:
        data, aux, info = build(m)
        gc.collect()
        for task in [t.strip() for t in args.tasks.split(",") if t.strip()]:
            if task == "maxp":
                for sc in [s.strip() for s in args.scalings.split(",") if s.strip()]:
                    run_task(m, data, "maxp", settings, scaling=sc)
            elif task == "fixedp":
                for pfix in [float(x) for x in args.p_grid.split(",") if x.strip()]:
                    for sc in [s.strip() for s in args.scalings.split(",") if s.strip()]:
                        run_task(m, data, "feas", settings, p_fixed=pfix, scaling=sc)
            elif task == "phase1":
                for sc in [s.strip() for s in args.scalings.split(",") if s.strip()]:
                    run_task(m, data, "phase1", settings, scaling=sc)
        del data, aux
        gc.collect()


if __name__ == "__main__":
    main()
