#!/usr/bin/env python3
"""summarize_r2.py -- aggregate all R2-6 (W02) outputs into SUMMARY_R2.json/md.

Reads outputs/pilot/*.json (pgd_polish continuation runs), outputs/runs/*.json
(if any) and outputs/gns/gns_extraction.json.  Computes sha256 receipts for the
saved best arrays (shape/dtype/hash) and ranks every run by
cross_product_fro_max.  Does NOT create a candidate manifest: no run reached
all residuals < 1e-12.  Deterministic; exits 0.
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import w02lib as L

AGENT = os.path.normpath(os.path.join(_HERE, ".."))
OUT = os.path.join(AGENT, "outputs")


def hash_npz_arrays(path):
    with np.load(path) as z:
        return {k: L.c7sq.hash_array(z[k]) for k in z.files}


def main():
    runs = []
    for p in sorted(glob.glob(os.path.join(OUT, "pilot", "*.json")) +
                    glob.glob(os.path.join(OUT, "runs", "*.json"))):
        with open(p) as fh:
            d = json.load(fh)
        if "final_report" not in d:
            continue
        fr, br = d["final_report"], d["best_report"]
        fa, ba = d.get("final_alignment", {}), d.get("best_alignment", {})
        tag = d["tag"]
        best_npz = os.path.join(os.path.dirname(p), tag + "_best.npz")
        runs.append({
            "tag": tag, "r": d["r"], "m": d["m"], "iters": d["iters"],
            "method": d["method"], "rho_mode": d["rho_mode"],
            "eta0": d["eta0"], "eta_grow": d.get("eta_grow"),
            "eta_max": d["eta_max"], "inner_a": d["inner_a"],
            "init_npz": d.get("init_npz"),
            "init_crossmax": d["initial_report"]["cross_max"],
            "init_Fo": d["initial_report"]["Fo_beta"],
            "init_sumres": d["initial_report"]["sum_residual"],
            "init_mineig": d["initial_report"]["min_eig_beta"],
            "best_iter": d["best_iter"],
            "best_crossmax": br["cross_max"], "best_Fo": br["Fo_beta"],
            "best_sumres": br["sum_residual"], "best_mineig": br["min_eig_beta"],
            "best_worst_align": ba.get("worst_align"),
            "best_rms_align": ba.get("rms_align"),
            "final_crossmax": fr["cross_max"], "final_Fo": fr["Fo_beta"],
            "final_sumres": fr["sum_residual"], "final_mineig": fr["min_eig_beta"],
            "final_worst_align": fa.get("worst_align"),
            "final_rms_align": fa.get("rms_align"),
            "witness_found": bool(d.get("witness_found")),
            "common_verify_best_crossmax": d["common_verify_best"]["cross_product_fro_max"],
            "common_verify_best_feasible": d["common_verify_best"]["feasible_numeric_1e-12"],
            "candidate_manifest": d.get("candidate_manifest"),
            "best_npz": os.path.relpath(best_npz, AGENT) if os.path.exists(best_npz) else None,
            "final_npz": os.path.relpath(os.path.join(os.path.dirname(p), tag + "_final.npz"), AGENT),
            "json": os.path.relpath(p, AGENT),
            "elapsed_sec": d.get("elapsed_sec"),
        })
    gns = None
    gpath = os.path.join(OUT, "gns", "gns_extraction.json")
    if os.path.exists(gpath):
        with open(gpath) as fh:
            gd = json.load(fh)
        gns = {}
        for key in ("r16", "r25", "r36"):
            if key in gd:
                x = gd[key]
                gns[key] = {
                    "r": x["r"], "raw_min_eig_G": x["raw_min_eig_G"],
                    "crossmax": x["residual_report"]["cross_product_fro_max"],
                    "sumres": x["residual_report"]["sum_residual"],
                    "min_eig_beta": x["residual_report"]["min_eig_beta"],
                    "alignment": x["alignment"],
                    "npz": "outputs/gns/gns_%s.npz" % key,
                }
    runs_sorted = sorted(runs, key=lambda x: x["best_crossmax"])
    best = runs_sorted[0] if runs_sorted else None
    best_r3 = min((x for x in runs if x["r"] == 3), key=lambda x: x["best_crossmax"], default=None)
    best_r5 = min((x for x in runs if x["r"] == 5), key=lambda x: x["best_crossmax"], default=None)

    # receipts for the best arrays (sha256 shape/dtype) -- NOT a candidate manifest
    receipts = {}
    for x in runs_sorted[:4]:
        if x["best_npz"]:
            receipts[x["tag"]] = {
                "best_npz": x["best_npz"],
                "arrays": hash_npz_arrays(os.path.join(AGENT, x["best_npz"])),
                "best_crossmax": x["best_crossmax"],
                "best_Fo": x["best_Fo"],
                "status": "noncertificate numerical near-candidate; residuals >> 1e-12",
            }
    summary = {
        "agent": "lq-p4l-w02", "pod": "pod4_lower", "round": 2,
        "task": "R2-6 PGD / alternating-projection continuation and polish on general PSD beta ensemble",
        "n_polish_runs": len(runs), "witness_found_any": any(x["witness_found"] for x in runs),
        "candidate_manifest_created": False,
        "no_manifest_reason": "no run reached all residuals < 1e-12",
        "best_run": best,
        "best_r3": best_r3, "best_r5": best_r5,
        "runs": runs_sorted,
        "gns_extraction": gns,
        "best_array_receipts": receipts,
    }
    with open(os.path.join(OUT, "SUMMARY_R2.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    lines = ["# W02 Round-2 summary (R2-6 PGD/AP continuation and polish)", ""]
    lines.append("Polish runs collected: %d ; witness_found_any=%s ; candidate manifest created=%s (no residual < 1e-12)." %
                 (len(runs), summary["witness_found_any"], summary["candidate_manifest_created"]))
    lines.append("")
    lines.append("| tag | r | method | rho | iters | eta0/grow/max | init crossmax | best crossmax | best Fo | best sumres | min_eig_beta | rms_align | worst_align |")
    lines.append("|---|---:|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|")
    for x in runs_sorted:
        lines.append("| %s | %d | %s | %s | %d | %g/%g/%g | %.6g | **%.6g** | %.6g | %.2e | %.3e | %.4g | %.4g |" % (
            x["tag"], x["r"], x["method"], x["rho_mode"], x["iters"],
            x["eta0"], x["eta_grow"], x["eta_max"], x["init_crossmax"],
            x["best_crossmax"], x["best_Fo"], x["best_sumres"], x["best_mineig"],
            x["best_rms_align"] if x["best_rms_align"] is not None else float("nan"),
            x["best_worst_align"] if x["best_worst_align"] is not None else float("nan")))
    lines.append("")
    lines.append("## GNS extraction regenerated from Upper-W08 pseudo-moment (near-candidates, not codes)")
    if gns:
        lines.append("")
        lines.append("| rank | raw min eig G | crossmax (PSD-clipped, trace-1) | sumres | min_eig_beta | rms_align | worst_align |")
        lines.append("|---:|---:|---:|---:|---:|---:|---:|")
        for key in ("r16", "r25", "r36"):
            if key in gns:
                x = gns[key]
                lines.append("| %d | %.3e | %.4g | %.2e | %.3e | %.4g | %.4g |" % (
                    x["r"], x["raw_min_eig_G"], x["crossmax"], x["sumres"],
                    x["min_eig_beta"], x["alignment"]["rms_align"], x["alignment"]["worst_align"]))
    lines.append("")
    if best:
        lines.append("Best polish result: `%s` (r=%d): crossmax %.6g (from %.6g), Fo %.6g, sumres %.2e, min_eig_beta %.3e, rms_align %.4g, worst_align %.4g." %
                     (best["tag"], best["r"], best["best_crossmax"], best["init_crossmax"],
                      best["best_Fo"], best["best_sumres"], best["best_mineig"],
                      best["best_rms_align"], best["best_worst_align"]))
    lines.append("")
    lines.append("No result is < 1e-12; all are numerical near-candidates only.  Scale-invariant range alignment worsened slightly under raw-Fo polishing, documenting that raw cross residual can decrease by mass spreading / block redistribution without ranges becoming orthogonal.")
    with open(os.path.join(OUT, "SUMMARY_R2.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("\nwrote SUMMARY_R2.json and SUMMARY_R2.md")


if __name__ == "__main__":
    main()
