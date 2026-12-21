#!/usr/bin/env python3
"""make_manifests.py -- aggregate W05 run records, re-verify every saved best
candidate via lower/common/c7sq.verify_ensemble, and write candidate arrays +
manifests into outputs/candidates/ plus outputs/summary.json.
"""
from __future__ import annotations
import glob
import hashlib
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs")
LOWER = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(LOWER, "common"))
import searchlib as sl
import c7sq


def load_jsonl(path):
    recs = []
    if not os.path.exists(path):
        return recs
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                recs.append(json.loads(line))
    return recs


def main():
    summary = {"agent": "lq-p4l-w05", "m": 11,
               "block_frame_runs": {}, "povm_exact_sum_runs": {},
               "candidates": {}, "gradient_validation": {}, "small_example": {}}
    # gradient validation
    gpath = os.path.join(OUT, "gradient_checks.json")
    if os.path.exists(gpath):
        with open(gpath) as fh:
            g = json.load(fh)
        summary["gradient_validation"] = {
            "all_ok": g.get("all_ok"),
            "max_abs_by_param": {c["param"] + "_r%d_%s" % (c["r"], c["real"]): c["max_abs_err"]
                                 for c in g.get("checks", [])},
        }
    spath = os.path.join(OUT, "small_example.json")
    if os.path.exists(spath):
        with open(spath) as fh:
            summary["small_example"] = json.load(fh)

    # ---------------- block-frame records ----------------
    block_recs = []
    for path in sorted(glob.glob(os.path.join(OUT, "runs", "block_*.jsonl"))):
        block_recs.extend(load_jsonl(path))
    block_groups = {}
    for rec in block_recs:
        if "error" in rec:
            continue
        key = (int(rec["r"]), int(rec["K"]), bool(rec["real"]), rec.get("init", "random"))
        block_groups.setdefault(key, []).append(rec)
    block_summ = []
    for key, recs in sorted(block_groups.items()):
        r, K, real, init = key
        vals = [rec["best_Fo"] for rec in recs]
        best = min(recs, key=lambda x: x["best_Fo"])
        block_summ.append({
            "r": r, "K": K, "real": real, "init": init, "n_runs": len(recs),
            "best_Fo": float(best["best_Fo"]), "worst_Fo": float(max(vals)),
            "median_Fo": float(np.median(vals)),
            "best_seed": int(best["seed"]),
            "best_verify_residual": best.get("verify", {}).get("residual_metric"),
        })
    summary["block_frame_runs"]["by_r_K_real_init"] = block_summ
    summary["block_frame_runs"]["total_records"] = len(block_recs)
    overall_block = {}
    for key, recs in sorted(block_groups.items()):
        r, K, real, init = key
        kk = "%d_%d_%s" % (r, K, "real" if real else "cplx")
        v = min(rec["best_Fo"] for rec in recs)
        if kk not in overall_block or v < overall_block[kk]["best_Fo"]:
            b = min(recs, key=lambda x: x["best_Fo"])
            overall_block[kk] = {"best_Fo": float(v), "seed": int(b["seed"]),
                                 "init": init,
                                 "verify_residual_metric": b.get("verify", {}).get("residual_metric")}
    summary["block_frame_runs"]["best_by_r_K_real"] = overall_block

    # ---------------- POVM records ----------------
    povm_recs = []
    for path in sorted(glob.glob(os.path.join(OUT, "runs", "povm_*.jsonl"))):
        povm_recs.extend(load_jsonl(path))
    povm_groups = {}
    for rec in povm_recs:
        if "error" in rec:
            continue
        key = (int(rec["r"]), bool(rec["real"]), rec.get("init", "random"))
        povm_groups.setdefault(key, []).append(rec)
    povm_summ = []
    for key, recs in sorted(povm_groups.items()):
        r, real, init = key
        vals = [rec["O_final"] for rec in recs]
        best = min(recs, key=lambda x: x["O_final"])
        povm_summ.append({
            "r": r, "real": real, "init": init, "n_runs": len(recs),
            "best_O": float(best["O_final"]), "worst_O": float(max(vals)),
            "median_O": float(np.median(vals)),
            "best_seed": int(best["seed"]),
            "best_verify_residual": best.get("verify", {}).get("residual_metric"),
            "best_verify_cross_product_fro_max": best.get("verify", {}).get("cross_product_fro_max"),
            "best_lam": best.get("lam"),
            "best_nit": best.get("nit"), "best_status": best.get("status"),
        })
    summary["povm_exact_sum_runs"]["by_r_real_init"] = povm_summ
    summary["povm_exact_sum_runs"]["total_records"] = len(povm_recs)
    overall_povm = {}
    for key, recs in sorted(povm_groups.items()):
        r, real, init = key
        kk = "%d_%s" % (r, "real" if real else "cplx")
        v = min(rec["O_final"] for rec in recs)
        if kk not in overall_povm or v < overall_povm[kk]["best_O"]:
            b = min(recs, key=lambda x: x["O_final"])
            overall_povm[kk] = {"best_O": float(v), "seed": int(b["seed"]),
                                "init": init,
                                "verify_residual_metric": b.get("verify", {}).get("residual_metric"),
                                "verify_cross_product_fro_max": b.get("verify", {}).get("cross_product_fro_max")}
    summary["povm_exact_sum_runs"]["best_by_r_real"] = overall_povm

    # ---------------- save/verify best candidates ----------------
    cand_dir = os.path.join(OUT, "candidates")
    os.makedirs(cand_dir, exist_ok=True)
    # block bests (complex only unless a real npz exists)
    for npz in sorted(glob.glob(os.path.join(OUT, "arrays", "best_block_*.npz"))):
        base = os.path.basename(npz)[len("best_block_"):-len(".npz")]
        z = np.load(npz)
        Q, lam, r, K = z["Q"], z["lam"], int(z["r"]), int(z["K"])
        rho, betas = sl.block_to_beta(Q, lam, K)
        ver = c7sq.verify_ensemble(rho.astype(np.complex128), betas.astype(np.complex128))
        meta = {"source": "block_frame", "config": base, "r": r, "K": K,
                "Fo": float(sl.block_obj_grad_fast2([Q[i] for i in range(Q.shape[0])],
                                                     lam.astype(np.float64), K, need_grad=False)[0]),
                "verify": ver, "array_sha256": {"Q": c7sq.hash_array(Q), "lam": c7sq.hash_array(lam)}}
        man = c7sq.save_candidate(cand_dir, rho, betas, meta=meta,
                                  prefix="block_%s_best" % base)
        summary["candidates"]["block_%s_best" % base] = {
            "manifest": os.path.abspath(os.path.join(cand_dir, "block_%s_best.manifest.json" % base)),
            "npz": os.path.abspath(os.path.join(cand_dir, "block_%s_best.npz" % base)),
            "verify_residual_metric": ver["residual_metric"],
            "verify_cross_product_fro_max": ver["cross_product_fro_max"],
            "verify_feasible_numeric_1e-12": ver["feasible_numeric_1e-12"],
            "Fo": meta["Fo"],
        }
    # POVM bests
    for npz in sorted(glob.glob(os.path.join(OUT, "arrays", "best_povm_*.npz"))):
        base = os.path.basename(npz)[len("best_povm_"):-len(".npz")]
        z = np.load(npz)
        A, lam, r = z["A"], z["lam"], int(z["r"])
        rho = np.diag(lam).astype(np.complex128)
        rh = np.diag(np.sqrt(lam))
        betas = rh[None, None, :, :] @ A @ rh[None, None, :, :]
        ver = c7sq.verify_ensemble(rho, betas.astype(np.complex128))
        O = float(sl.povm_objective_fast(A, lam.astype(np.float64), need_grad=False)[0])
        meta = {"source": "povm_exact_sum", "config": base, "r": r,
                "O": O, "lam": [float(x) for x in lam],
                "verify": ver, "array_sha256": {"A": c7sq.hash_array(A), "lam": c7sq.hash_array(lam)}}
        man = c7sq.save_candidate(cand_dir, rho, betas, meta=meta,
                                  prefix="povm_%s_best" % base)
        summary["candidates"]["povm_%s_best" % base] = {
            "manifest": os.path.abspath(os.path.join(cand_dir, "povm_%s_best.manifest.json" % base)),
            "npz": os.path.abspath(os.path.join(cand_dir, "povm_%s_best.npz" % base)),
            "verify_residual_metric": ver["residual_metric"],
            "verify_cross_product_fro_max": ver["cross_product_fro_max"],
            "verify_feasible_numeric_1e-12": ver["feasible_numeric_1e-12"],
            "O": O,
        }
    with open(os.path.join(OUT, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print("wrote summary.json with", len(summary["candidates"]), "candidate manifests")
    print(json.dumps({"overall_block_best": summary["block_frame_runs"]["best_by_r_K_real"],
                      "overall_povm_best": summary["povm_exact_sum_runs"]["best_by_r_real"]}, indent=2))


if __name__ == "__main__":
    main()
