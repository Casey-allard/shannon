#!/usr/bin/env python3
"""r2_summarize.py -- aggregate Round-2 polish/search JSONL records, re-verify
the best saved round-2 arrays via common.verify_ensemble, and write
outputs/summary.json (+ per-best near-candidate records, explicitly NOT
povm_code manifests)."""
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


def verify_arrays(A, lam):
    r = A.shape[2]
    rho = np.diag(lam).astype(np.complex128)
    rh = np.diag(np.sqrt(lam))
    betas = rh[None, None, :, :] @ A @ rh[None, None, :, :]
    ver = c7sq.verify_ensemble(rho, betas.astype(np.complex128))
    O = float(sl.povm_objective_fast(A, lam, need_grad=False)[0])
    return rho, betas, ver, O


def main():
    recs = []
    for path in sorted(glob.glob(os.path.join(OUT, "runs", "r2_polish_*.jsonl"))):
        for rec in load_jsonl(path):
            if "error" not in rec:
                rec["_file"] = os.path.basename(path)
                recs.append(rec)
    r1_baseline = {
        "r2_cplx": 1.472525e-4, "r2_real": 1.472526e-4,
        "r3_cplx": 9.61860e-5, "r3_real": 1.05001e-4,
        "r4_cplx": 6.82139e-5, "r4_real": 6.45212e-5,
        "r5_cplx": 4.86170e-5, "r5_real": 5.11757e-5,
    }
    groups = {}
    for rec in recs:
        key = (int(rec["r"]), bool(rec["real"]))
        groups.setdefault(key, []).append(rec)
    best_by_r_field = {}
    group_summ = []
    for (r, real), rs in sorted(groups.items()):
        vals = [x["verify"]["residual_metric"] for x in rs]
        best = min(rs, key=lambda x: x["verify"]["residual_metric"])
        kk = "r%d_%s" % (r, "real" if real else "cplx")
        best_by_r_field[kk] = {
            "name": best["name"], "r": r, "real": real, "init": best["init"],
            "noise": best["noise"], "seed": best["seed"],
            "O0_packed": best["O0_packed"], "O_final": best["O_final"],
            "nit": best["nit"], "nfev": best["nfev"], "seconds": best["seconds"],
            "verify": best["verify"], "saved_npz": best.get("saved_npz"),
            "round1_residual_metric": r1_baseline.get(kk),
            "relative_improvement_over_round1": (
                None if r1_baseline.get(kk) is None else
                1.0 - best["verify"]["residual_metric"] / r1_baseline[kk]),
        }
        # per name group
        byname = {}
        for x in rs:
            byname.setdefault(x["name"], []).append(x)
        for nm, xs in sorted(byname.items()):
            b = min(xs, key=lambda x: x["verify"]["residual_metric"])
            group_summ.append({
                "name": nm, "r": r, "real": real, "n_runs": len(xs),
                "best_residual": b["verify"]["residual_metric"],
                "best_O": b["O_final"], "init": b["init"], "noise": b["noise"],
                "seed": b["seed"], "saved_npz": b.get("saved_npz"),
            })
    # Independently re-verify each best saved npz
    independent = {}
    for kk, row in best_by_r_field.items():
        npz = row.get("saved_npz")
        if npz and os.path.exists(npz):
            z = np.load(npz)
            A, lam = z["A"], z["lam"]
            rho, betas, ver, O = verify_arrays(A, lam)
            independent[kk] = {
                "npz": os.path.abspath(npz),
                "O_from_saved": O,
                "verify": ver,
                "array_sha256": {"A": c7sq.hash_array(A), "lam": c7sq.hash_array(lam)},
                "near_candidate_record_only": True,
                "povm_code_manifest_written": False,
            }
            # explicit near-candidate record (not a povm_code manifest)
            recdir = os.path.join(OUT, "candidates")
            os.makedirs(recdir, exist_ok=True)
            with open(os.path.join(recdir, "near_candidate_%s.json" % kk), "w") as fh:
                json.dump({"label": "NUMERICAL_NEAR_CANDIDATE_ONLY_NOT_POVM_CODE",
                           "r": row["r"], "real": row["real"],
                           "name": row["name"], "O": O, "verify": ver,
                           "arrays_npz": os.path.abspath(npz),
                           "array_sha256": {"A": c7sq.hash_array(A), "lam": c7sq.hash_array(lam)},
                           "note": "Only manifest as povm_code if all residuals < 1e-12; these do not qualify."},
                          fh, indent=2)
    # Scan every saved round-2 array, re-verify it, and record the best
    # residual candidate and best-O candidate per (r, field). This is robust
    # to the runner retaining only the O-best record for a group.
    saved_scan = {}
    for npz in sorted(glob.glob(os.path.join(OUT, "arrays", "r2_best_*.npz"))):
        z = np.load(npz)
        A, lam = z["A"], z["lam"]
        rr = int(A.shape[2])
        # field from filename: ..._<r>_cplx_... or ..._<r>_real_...
        parts = os.path.basename(npz).split("_")
        field = "cplx" if "cplx" in parts else ("real" if "real" in parts else "unknown")
        rho, betas, ver, O = verify_arrays(A, lam)
        rec = {"npz": os.path.abspath(npz), "r": rr, "field": field,
               "O_from_saved": O, "verify": ver,
               "array_sha256": {"A": c7sq.hash_array(A), "lam": c7sq.hash_array(lam)}}
        saved_scan.setdefault("r%d_%s" % (rr, field), []).append(rec)
    best_saved = {}
    for kk, rows in sorted(saved_scan.items()):
        b_res = min(rows, key=lambda x: x["verify"]["residual_metric"])
        b_O = min(rows, key=lambda x: x["O_from_saved"])
        best_saved[kk] = {
            "best_residual_saved": {"npz": b_res["npz"], "O": b_res["O_from_saved"],
                                    "verify_residual_metric": b_res["verify"]["residual_metric"],
                                    "verify_cross_product_fro_max": b_res["verify"]["cross_product_fro_max"],
                                    "feasible_numeric_1e-12": b_res["verify"]["feasible_numeric_1e-12"]},
            "best_O_saved": {"npz": b_O["npz"], "O": b_O["O_from_saved"],
                             "verify_residual_metric": b_O["verify"]["residual_metric"],
                             "verify_cross_product_fro_max": b_O["verify"]["cross_product_fro_max"]},
            "n_saved_arrays": len(rows),
            "all_saved_residuals": sorted(x["verify"]["residual_metric"] for x in rows),
        }
        with open(os.path.join(OUT, "candidates", "near_candidate_%s.json" % kk), "w") as fh:
            json.dump({"label": "NUMERICAL_NEAR_CANDIDATE_ONLY_NOT_POVM_CODE",
                       "r": b_res["r"], "field": kk.split("_")[1],
                       "best_saved_residual": b_res,
                       "best_saved_O": {"npz": b_O["npz"], "O": b_O["O_from_saved"],
                                        "verify_residual_metric": b_O["verify"]["residual_metric"]},
                       "note": "Only manifest as povm_code if all residuals < 1e-12; these do not qualify."},
                      fh, indent=2)
    summary = {
        "agent": "lq-p4l-w05", "round": 2, "m": 11,
        "n_records": len(recs),
        "best_observed_by_r_field": best_by_r_field,
        "best_saved_by_r_field": best_saved,
        "independent_reverification_of_record_selected_best": independent,
        "all_named_groups": group_summ,
        "feasible_candidates_found": [],
        "notes": "Nonzero residuals are numerical near-candidates only, NOT povm_code certificates. No m=11 code found.",
    }
    with open(os.path.join(OUT, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print("wrote summary.json; records:", len(recs))
    for k in sorted(best_by_r_field):
        b = best_by_r_field[k]
        print("observed %-8s res=%.6e O=%.8g src=%-55s" % (
            k, b["verify"]["residual_metric"], b["O_final"], b["name"]))
    for k in sorted(best_saved):
        b = best_saved[k]
        print("saved    %-8s res=%.6e O=%.8g npz=%s" % (
            k, b["best_residual_saved"]["verify_residual_metric"], b["best_residual_saved"]["O"],
            os.path.basename(b["best_residual_saved"]["npz"])))


if __name__ == "__main__":
    main()
