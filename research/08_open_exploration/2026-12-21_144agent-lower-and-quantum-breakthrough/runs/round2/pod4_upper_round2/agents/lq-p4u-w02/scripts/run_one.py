#!/usr/bin/env python3
"""w02 Round-2 driver: direct CLARABEL on degree-4 clique-localizer lifts.

Modes (valid relaxations of the w06 clique lift, see clique_data.py):
  X   : old degree-3 + L_{H^2}                (412 vars, 22 blocks)
  E   : old degree-3 + L_{B_0(Q0)^2}          (1855 vars)
  HE  : old + L_{H^2} + L_{B_0(Q0)^2}         (1875 vars)
  HmB : old + L_{(H-B_0(Q0))^2}               (4957 vars, 22 blocks)
  K   : old + full 2x2 master block           (4957 vars, 12 blocks)
Saves outputs/run_{mode}_m{m}.json (summary + receipts) and
outputs/run_{mode}_m{m}_arrays.npz (primal x, dual z, s, hashes, SDP data for
successful/interesting runs).
"""
from __future__ import annotations
import argparse, hashlib, json, sys, time, warnings
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))

from direct_sdp import (  # noqa: E402
    SvecBlock, column_norm_scale, block_scale_frobenius, settings_dict, solve,
)
from clique_data import build_clique_data  # noqa: E402


def sha256_arr(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def save_data_blocks(data, path_prefix):
    """Save block matrices and equality/inequality rows in compressed npz."""
    arrs = {
        "eq_rows": data.eq_rows,
        "eq_rhs": data.eq_rhs,
        "ineq_rows": data.ineq_rows,
        "ineq_rhs": data.ineq_rhs,
        "q_max_p": data.q_max_p,
        "p_idx": np.array(data.p_idx),
    }
    names = []
    for k, blk in enumerate(data.blocks):
        names.append(blk.name)
        arrs[f"b{k}_const_svec"] = blk.const_svec
        C = blk.coef_svec
        arrs[f"b{k}_data"] = C.data
        arrs[f"b{k}_indices"] = C.indices
        arrs[f"b{k}_indptr"] = C.indptr
        arrs[f"b{k}_shape"] = np.array(C.shape)
        arrs[f"b{k}_d"] = np.array(blk.d)
    np.savez_compressed(str(path_prefix) + "_sdadata.npz", **arrs)
    return names


def compact_rec(rec):
    """Copy of receipt without the large vectors (saved separately)."""
    out = {}
    for k, v in rec.items():
        if k in ("x", "y", "z", "s"):
            out[k + "_sha256"] = sha256_arr(np.asarray(v, dtype=float))
            out[k + "_shape"] = list(np.asarray(v).shape)
            out[k + "_l2"] = float(np.linalg.norm(v))
            out[k + "_linf"] = float(np.max(np.abs(v))) if np.size(v) else 0.0
        elif k == "primal" and isinstance(v, dict):
            pv = dict(v)
            out[k] = pv
        else:
            out[k] = v
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--tasks", default="maxp")
    ap.add_argument("--p-grid", default="0.01,0.001,0.0005")
    ap.add_argument("--save-sdp-data", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    print(f"[w02] building mode={args.mode} m={args.m} ...", flush=True)
    data, aux = build_clique_data(args.m, args.mode)
    t_build = time.time() - t0
    meta = {
        "mode": args.mode, "m": args.m, "n_variables": int(data.n),
        "n_blocks": len(data.blocks),
        "block_names": [b.name for b in data.blocks],
        "block_sizes": [b.size for b in data.blocks],
        "n_equality_rows": int(data.eq_rows.shape[0]),
        "n_inequality_rows": int(data.ineq_rows.shape[0]),
        "nnz": int(sum(b.coef_svec.nnz for b in data.blocks)),
        "build_time_s": t_build,
    }
    print(f"[w02] built n={data.n} blocks={len(data.blocks)} nnz={meta['nnz']} in {t_build:.1f}s", flush=True)
    out = {"meta": meta, "runs": {}, "agent": "lq-p4u-w02", "pod": "pod4_upper_r2",
           "sdp_data_sha256": {}}
    if args.save_sdp_data:
        pref = OUT / f"run_{args.mode}_m{args.m}"
        names = save_data_blocks(data, pref)
        out["sdp_data_file"] = pref.name + "_sdadata.npz"
        out["sdp_data_block_names"] = names
        # hash the saved file
        with open(str(pref) + "_sdadata.npz", "rb") as fh:
            out["sdp_data_file_sha256"] = hashlib.sha256(fh.read()).hexdigest()
    sv = settings_dict()
    sc = column_norm_scale(data, include_rows=True)
    bs = block_scale_frobenius(data)
    tasks = [t.strip() for t in args.tasks.split(",") if t.strip()]
    arrays = {}
    for task in tasks:
        runs = []
        if task == "maxp":
            runs.append(("maxp_default", dict(settings=sv, var_scale=sc, objective="max_p")))
            runs.append(("maxp_tight_none", dict(settings=settings_dict(tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9), objective="max_p")))
        elif task == "phase1":
            runs.append(("phase1_colnorm_blockscale", dict(settings=sv, var_scale=sc, block_scale=bs,
                            phase1=True, phase1_block_coeff=np.ones(len(data.blocks)), objective="phase1")))
        elif task == "fixedp":
            for pf in [float(x) for x in args.p_grid.split(",") if x]:
                runs.append((f"fixedp_{pf}", dict(settings=sv, var_scale=sc, p_fixed=pf, objective="feas")))
        elif task == "feas":
            runs.append(("feas", dict(settings=sv, var_scale=sc, objective="feas")))
        for label, kw in runs:
            t1 = time.time()
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                rec = solve(data, **kw)
            w = [str(x.message) for x in caught]
            rec["warnings"] = w
            rec["elapsed_total_s"] = time.time() - t1
            out["runs"][label] = compact_rec(rec)
            if "x" in rec:
                arrays[f"{label}_x"] = np.asarray(rec["x"], dtype=float)
            if "z" in rec:
                arrays[f"{label}_z"] = np.asarray(rec["z"], dtype=float)
            if "s" in rec:
                arrays[f"{label}_s"] = np.asarray(rec["s"], dtype=float)
            pr = rec.get("primal", {})
            du = rec.get("dual", {})
            print(f"[w02] {args.mode} m={args.m} {label}: status={rec.get('status')} "
                  f"obj={du.get('obj_dual')} p={pr.get('p')} t={pr.get('phase1_t')} "
                  f"min_eig={pr.get('min_block_eig')} dual_min_eig={du.get('min_dual_block_eig')} "
                  f"b.z={du.get('b_dot_z')} time={rec['elapsed_total_s']:.1f}s", flush=True)
            # save incrementally
            with open(OUT / f"run_{args.mode}_m{args.m}.json", "w", encoding="utf-8") as fh:
                json.dump(out, fh, indent=1, default=str)
            np.savez_compressed(str(OUT / f"run_{args.mode}_m{args.m}_arrays.npz"), **arrays)
    print(f"[w02] done mode={args.mode} m={args.m} total={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
