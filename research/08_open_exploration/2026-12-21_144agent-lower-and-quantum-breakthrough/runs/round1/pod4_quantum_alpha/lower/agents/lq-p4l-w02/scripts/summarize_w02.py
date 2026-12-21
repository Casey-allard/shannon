#!/usr/bin/env python3
"""summarize_w02.py -- aggregate all W02 numerical runs into SUMMARY.json/md.

Scans outputs/{block_frame,ap_dr,sinkhorn}/*.json, computes scale-invariant
alignment metrics from the stored .npz arrays, ranks every run by raw residual
and by alignment residual, saves the top candidates through the shared
common.save_candidate format (with shape/dtype hashes), and writes a captured
summary table.  Deterministic; exits 0.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/summarize_w02.py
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

AGENT_DIR = os.path.normpath(os.path.join(_HERE, ".."))
OUT = os.path.join(AGENT_DIR, "outputs")


def load_json(path):
    with open(path) as fh:
        return json.load(fh)


def extract_betas_from_npz(npz_path):
    with np.load(npz_path) as z:
        if "betas" in z:
            return np.array(z["betas"], dtype=np.complex128)
    return None


def main():
    runs = []
    # block-frame runs
    for p in sorted(glob.glob(os.path.join(OUT, "block_frame", "*.json"))):
        d = load_json(p)
        tag = d.get("tag", os.path.basename(p)[:-5])
        r = d.get("r")
        K = d.get("K", r)
        rep = d.get("residual_report", {})
        npz = os.path.join(os.path.dirname(p), tag + "_best.npz")
        align = None
        if os.path.exists(npz):
            B = extract_betas_from_npz(npz)
            if B is not None:
                align = L.alignment_metrics(B)
        runs.append({
            "family": "block_frame", "tag": tag, "r": r, "K": K,
            "init": d.get("init"), "seed": d.get("seed"),
            "steps": d.get("steps"), "best_step": d.get("best_step"),
            "best_Fo": d.get("best_Fo_frame", d.get("best_Fo")),
            "residual_metric": rep.get("residual_metric"),
            "sum_residual": rep.get("sum_residual"),
            "cross_product_fro_max": rep.get("cross_product_fro_max"),
            "min_eig_beta": rep.get("min_eig_beta"),
            "min_eig_rho": rep.get("min_eig_rho"),
            "worst_align": None if align is None else align["worst_align"],
            "rms_align": None if align is None else align["rms_align"],
            "npz": os.path.relpath(npz, AGENT_DIR) if os.path.exists(npz) else None,
            "json": os.path.relpath(p, AGENT_DIR),
            "witness_found": d.get("witness_found", False),
            "common_verify_feasible": d.get("common_verify", {}).get(
                "feasible_numeric_1e-12") if d.get("common_verify") else None,
            "elapsed_sec": d.get("elapsed_sec"),
        })
    # AP/DR/PGD runs
    for p in sorted(glob.glob(os.path.join(OUT, "ap_dr", "*.json"))):
        d = load_json(p)
        if "final_report" not in d:
            continue
        tag = d.get("tag", os.path.basename(p)[:-5])
        rep = d["final_report"]
        npz = os.path.join(os.path.dirname(p), tag + "_final.npz")
        align = None
        if os.path.exists(npz):
            B = extract_betas_from_npz(npz)
            if B is not None:
                align = L.alignment_metrics(B)
        runs.append({
            "family": "ap_dr_" + d.get("method", "?"), "tag": tag, "r": d.get("r"),
            "K": d.get("r"), "init": d.get("init"), "seed": d.get("seed"),
            "steps": d.get("iters"), "best_step": None,
            "best_Fo": rep.get("Fo_beta"),
            "residual_metric": max(rep.get("cross_max", 0.0), rep.get("sum_residual", 0.0)),
            "sum_residual": rep.get("sum_residual"),
            "cross_product_fro_max": rep.get("cross_max"),
            "min_eig_beta": rep.get("min_eig_beta"),
            "min_eig_rho": rep.get("min_eig_rho"),
            "worst_align": None if align is None else align["worst_align"],
            "rms_align": None if align is None else align["rms_align"],
            "npz": os.path.relpath(npz, AGENT_DIR) if os.path.exists(npz) else None,
            "json": os.path.relpath(p, AGENT_DIR),
            "witness_found": d.get("witness_found", False),
            "common_verify_feasible": d.get("common_verify", {}).get(
                "feasible_numeric_1e-12") if d.get("common_verify") else None,
            "elapsed_sec": d.get("elapsed_sec"),
            "rho_mode": d.get("rho_mode"),
            "z_top": d.get("z_top"),
        })
    # Sinkhorn runs
    for p in sorted(glob.glob(os.path.join(OUT, "sinkhorn", "*.json"))):
        d = load_json(p)
        if "final_report" not in d:
            continue
        tag = d.get("tag", os.path.basename(p)[:-5])
        rep = d["final_report"]
        npz = os.path.join(os.path.dirname(p), tag + "_final.npz")
        align = None
        if os.path.exists(npz):
            B = extract_betas_from_npz(npz)
            if B is not None:
                align = L.alignment_metrics(B)
        runs.append({
            "family": "sinkhorn", "tag": tag, "r": d.get("r"), "K": d.get("r"),
            "init": d.get("init"), "seed": d.get("seed"),
            "steps": d.get("iters"), "best_step": None,
            "best_Fo": rep.get("Fo_beta"),
            "residual_metric": max(rep.get("cross_max", 0.0), rep.get("sum_residual", 0.0)),
            "sum_residual": rep.get("sum_residual"),
            "cross_product_fro_max": rep.get("cross_max"),
            "min_eig_beta": rep.get("min_eig_beta"),
            "min_eig_rho": rep.get("min_eig_rho"),
            "worst_align": None if align is None else align["worst_align"],
            "rms_align": None if align is None else align["rms_align"],
            "npz": os.path.relpath(npz, AGENT_DIR) if os.path.exists(npz) else None,
            "json": os.path.relpath(p, AGENT_DIR),
            "witness_found": d.get("witness_found", False),
            "common_verify_feasible": d.get("common_verify", {}).get(
                "feasible_numeric_1e-12") if d.get("common_verify") else None,
            "elapsed_sec": d.get("elapsed_sec"),
            "rho_mode": d.get("rho_mode"), "balancer": d.get("balancer"),
        })

    def key_metric(x, name):
        v = x.get(name)
        return float("inf") if v is None else float(v)

    with_align = [x for x in runs if x["worst_align"] is not None]
    best_raw = min(with_align, key=lambda x: key_metric(x, "residual_metric"))
    best_rms = min(with_align, key=lambda x: key_metric(x, "rms_align"))
    best_worst = min(with_align, key=lambda x: key_metric(x, "worst_align"))
    best_fo = min(with_align, key=lambda x: key_metric(x, "best_Fo"))

    # save best candidates via common.save_candidate
    saved = {}
    for label, rec in (("best_raw_residual", best_raw),
                       ("best_rms_alignment", best_rms),
                       ("best_worst_alignment", best_worst)):
        npz_abs = os.path.join(AGENT_DIR, rec["npz"])
        B = extract_betas_from_npz(npz_abs)
        rho = B[0].sum(axis=0)
        rho = 0.5 * (rho + rho.conj().T)
        cdir = os.path.join(OUT, "best_candidates", label)
        man = L.save_best(cdir, "candidate", rho, B, meta={
            "source_run": rec["tag"], "family": rec["family"], "r": rec["r"],
            "K": rec["K"], "residual_metric": rec["residual_metric"],
            "worst_align": rec["worst_align"], "rms_align": rec["rms_align"],
            "warning": "numerically infeasible candidate (NOT a witness); stored for audit only",
        })
        saved[label] = {"source": rec["tag"], "dir": os.path.relpath(cdir, AGENT_DIR),
                        "manifest": man}

    summary = {
        "agent": "lq-p4l-w02",
        "task": "W02 general-PSD beta feasibility search (block-frame K=1..r, Sinkhorn/AP/DR/PGD)",
        "n_runs": len(runs),
        "witness_found_any": any(bool(x.get("witness_found")) for x in runs),
        "best_raw_residual": best_raw,
        "best_rms_alignment": best_rms,
        "best_worst_alignment": best_worst,
        "best_Fo": best_fo,
        "saved_best_candidates": saved,
        "runs": runs,
    }
    with open(os.path.join(OUT, "SUMMARY.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    # markdown table
    lines = []
    lines.append("# W02 run summary (auto-generated by scripts/summarize_w02.py)")
    lines.append("")
    lines.append("Total runs: %d ; witness_found_any=%s" % (len(runs), summary["witness_found_any"]))
    lines.append("")
    lines.append("Column key: Fo = 2 sum_{i<j,u~v} ||beta_i^u beta_j^v||_F^2; "
                 "rawmax = max ||beta_i^u beta_j^v||_F; worst_align / rms_align are the "
                 "scale-invariant range-alignment residuals; sumres = max_i ||sum_u beta_i^u - rho||_F.")
    lines.append("")
    lines.append("| family | tag | r | K | steps | Fo | rawmax | sumres | worst_align | rms_align | min_eig_beta |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for x in sorted(runs, key=lambda x: (x["family"], x["r"] or 0, x["K"] or 0, x["tag"])):
        def f(v, fmt="%.3g"):
            return "-" if v is None else (fmt % v)
        lines.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            x["family"], x["tag"], x["r"], x["K"], x["steps"],
            f(x["best_Fo"]), f(x["cross_product_fro_max"]), f(x["sum_residual"]),
            f(x["worst_align"]), f(x["rms_align"]), f(x["min_eig_beta"])))
    lines.append("")
    lines.append("## Best-by metric")
    lines.append("")
    for label, rec in (("best raw residual", best_raw), ("best RMS alignment", best_rms),
                       ("best worst alignment", best_worst), ("best Fo", best_fo)):
        lines.append("- **%s**: `%s` (r=%s, K=%s, rawmax=%.3g, Fo=%.3g, worst_align=%.4g, rms_align=%.4g)" %
                     (label, rec["tag"], rec["r"], rec["K"],
                      rec["cross_product_fro_max"] or 0.0, rec["best_Fo"] or 0.0,
                      rec["worst_align"], rec["rms_align"]))
    lines.append("")
    lines.append("Witness found: **%s**. No run reached residual < 1e-12; all numbers are "
                 "numerical negative evidence only, not a nonexistence proof." %
                 summary["witness_found_any"])
    with open(os.path.join(OUT, "SUMMARY.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines[:12]))
    print("... wrote", os.path.join(OUT, "SUMMARY.json"), "and SUMMARY.md")
    print("best_raw=", best_raw["tag"], "residual_metric=", best_raw["residual_metric"])
    print("best_rms_align=", best_rms["tag"], best_rms["rms_align"])
    print("best_worst_align=", best_worst["tag"], best_worst["worst_align"])


if __name__ == "__main__":
    main()
