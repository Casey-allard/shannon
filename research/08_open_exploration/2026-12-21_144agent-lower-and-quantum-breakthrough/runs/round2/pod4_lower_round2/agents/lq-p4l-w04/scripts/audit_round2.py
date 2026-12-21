#!/usr/bin/env python3
"""audit_round2.py -- W04 independent audit of all Round-2 (and selected
Round-1) candidate arrays under agents/*/outputs/.

* Finds every .npz under the requested agents' outputs/ dirs.
* Deduplicates by SHA-256 (same bytes audited once, all paths recorded).
* Recomputes residuals with independent_residuals.py (fresh graph/constraint
  implementation, imports nothing from producers or common/c7sq.py).
* Cross-checks the top candidates against scripts/verify_povm_witness.py
  (second independent implementation, incl. Y-factor and frame support).
* Saves:
    outputs/round2_audit/candidates_audit.json
    outputs/round2_audit/audit_summary.json
    outputs/round2_audit/verifier_crosscheck.json
    outputs/round1_audit/candidates_audit.json (if --which includes round1)

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/audit_round2.py [--which round2|round1|all]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
AGENTS = os.path.dirname(AGENT)
ROUND2 = os.path.dirname(AGENTS)
RUNS = os.path.dirname(ROUND2)
CAMPAIGN = os.path.dirname(RUNS)
R1_AGENTS = os.path.join(RUNS, "round1", "pod4_quantum_alpha", "lower", "agents")

if HERE not in sys.path:
    sys.path.insert(0, HERE)
import independent_residuals as IR  # noqa: E402
import verify_povm_witness as V  # noqa: E402

OUT_R2 = os.path.join(AGENT, "outputs", "round2_audit")
OUT_R1 = os.path.join(AGENT, "outputs", "round1_audit")


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_npz(roots, skip_dirs=()):
    out = []
    for root in roots:
        if not os.path.isdir(root):
            continue
        for d, dirs, files in os.walk(root):
            dirs.sort()
            skip = False
            for sd in skip_dirs:
                if os.path.abspath(d) == os.path.abspath(sd) or \
                        os.path.abspath(d).startswith(os.path.abspath(sd) + os.sep):
                    skip = True
                    break
            if skip:
                continue
            for f in sorted(files):
                if f.endswith(".npz"):
                    out.append(os.path.join(d, f))
    return out


def audit_paths(paths, outdir, skip_self=None):
    os.makedirs(outdir, exist_ok=True)
    by_sha = {}
    order = []
    for p in paths:
        s = _sha(p)
        if s not in by_sha:
            by_sha[s] = {"sha256": s, "paths": [p]}
            order.append(s)
        else:
            by_sha[s]["paths"].append(p)
    rows = []
    for k, s in enumerate(order):
        rec = by_sha[s]
        p = rec["paths"][0]
        t = time.time()
        try:
            row = IR.audit_npz(p)
        except Exception as exc:
            row = {"info": {"path": os.path.abspath(p), "file": os.path.basename(p)},
                   "verdict": "ERROR",
                   "error": "%s: %s" % (type(exc).__name__, exc)}
        row["sha256"] = s
        row["all_paths"] = rec["paths"]
        row["n_duplicate_paths"] = len(rec["paths"])
        row["audit_wall_sec"] = round(time.time() - t, 3)
        rows.append(row)
        print("[%d/%d] %s %s m=%s r=%s metric=%s verdict=%s (%.1fs)" % (
            k + 1, len(order), os.path.basename(p), row.get("representation"),
            row.get("m"), row.get("r"),
            ("%.6g" % row["orthogonality_residual_fro_max"]
             if "orthogonality_residual_fro_max" in row else "-"),
            row.get("verdict"), time.time() - t), flush=True)
    with open(os.path.join(outdir, "candidates_audit.json"), "w",
              encoding="utf-8") as fh:
        json.dump(rows, fh, indent=2)
    return rows


def summarize(rows, label):
    ok_rows = [r for r in rows if "orthogonality_residual_fro_max" in r]
    by_key = sorted(ok_rows, key=lambda r: r["orthogonality_residual_fro_max"])
    ready = [r for r in rows if r.get("shared_schema_ready")]
    by_r = {}
    for r in ok_rows:
        rr = r.get("r")
        if rr not in by_r or r["orthogonality_residual_fro_max"] < by_r[rr]["orthogonality_residual_fro_max"]:
            by_r[rr] = r
    def brief(r):
        return {
            "file": r["info"]["file"],
            "path": r["info"]["path"],
            "sha256": r.get("sha256"),
            "representation": r.get("representation"),
            "m": r.get("m"), "r": r.get("r"),
            "orthogonality_residual_fro_max": r.get("orthogonality_residual_fro_max"),
            "sum_residual_max_abs": r.get("sum_residual_max_abs",
                                           r.get("derived_beta_sum_residual_max_abs")),
            "sum_A_minus_I_max_abs": r.get("sum_A_minus_I_max_abs"),
            "min_eig_rho": r.get("min_eig_rho"),
            "min_eig_matrices": r.get("min_eig_matrices"),
            "hermiticity_max": max(r.get("hermiticity_rho", 0),
                                   r.get("hermiticity_matrices", 0)),
            "trace_rho_abs_err": r.get("trace_rho_abs_err"),
            "residual_metric": r.get("residual_metric"),
            "n_duplicate_paths": r.get("n_duplicate_paths"),
            "all_paths": r.get("all_paths"),
        }
    return {
        "label": label,
        "n_unique_arrays": len(rows),
        "n_audio_finite": len(ok_rows),
        "n_ready_shared_schema": len(ready),
        "ready": [brief(r) for r in ready],
        "best_overall": [brief(r) for r in by_key[:10]],
        "best_per_rank": {str(k): brief(v) for k, v in sorted(by_r.items())},
        "errors": [{"file": r["info"].get("file"), "error": r.get("error")}
                   for r in rows if "orthogonality_residual_fro_max" not in r],
    }


def crosscheck_verifier(rows, outdir, top_n=10):
    ok_rows = [r for r in rows if "orthogonality_residual_fro_max" in r]
    top = sorted(ok_rows, key=lambda r: r["orthogonality_residual_fro_max"])[:top_n]
    ready = [r for r in rows if r.get("shared_schema_ready")]
    sel = {r["info"]["path"]: r for r in top + ready}
    out = []
    for path, ind in sel.items():
        rec = {"path": path, "file": os.path.basename(path),
               "sha256": ind.get("sha256")}
        try:
            rep = V.verify_file(path, tol=1e-12)
            res = rep["result"]
            rec["verifier_verdict"] = rep["verdict"]
            rec["verifier_representation"] = res["representation"]
            rec["verifier_residuals"] = res["residuals"]
            rec["verifier_checks"] = res["checks"]
            # compare cross metric
            vcross = res["residuals"].get("cross_product_fro_max",
                                          res["residuals"].get("A_form_fro_max"))
            icross = ind.get("orthogonality_residual_fro_max")
            rec["cross_abs_diff"] = (abs(float(vcross) - float(icross))
                                     if vcross is not None and icross is not None
                                     else None)
            rec["agree_within_1e-9_rel"] = bool(
                rec["cross_abs_diff"] is not None and
                rec["cross_abs_diff"] <= 1e-9 * max(1.0, abs(float(vcross))))
        except Exception as exc:
            rec["error"] = "%s: %s" % (type(exc).__name__, exc)
        out.append(rec)
        print("crosscheck", rec["file"], rec.get("verifier_verdict"),
              "diff", rec.get("cross_abs_diff"), flush=True)
    with open(os.path.join(outdir, "verifier_crosscheck.json"), "w",
              encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--which", default="round2",
                    choices=["round2", "round1", "all"])
    ap.add_argument("--round1-subdirs", default=None,
                    help="comma-separated round1 agent output subdirs to scan "
                         "(default: listed near-candidates + all best/candidates)")
    args = ap.parse_args(argv)
    summary = {}
    if args.which in ("round2", "all"):
        paths = collect_npz([os.path.join(AGENTS, d, "outputs")
                             for d in sorted(os.listdir(AGENTS))
                             if d != os.path.basename(AGENT)],
                            skip_dirs=[os.path.join(AGENT, "outputs")])
        rows = audit_paths(paths, OUT_R2)
        summary["round2"] = summarize(rows, "round2")
        cc = crosscheck_verifier(rows, OUT_R2, top_n=10)
        summary["round2"]["verifier_crosscheck"] = [
            {"file": c["file"], "verdict": c.get("verifier_verdict"),
             "cross_abs_diff": c.get("cross_abs_diff"),
             "agree": c.get("agree_within_1e-9_rel")} for c in cc]
        with open(os.path.join(OUT_R2, "audit_summary.json"), "w",
                  encoding="utf-8") as fh:
            json.dump(summary["round2"], fh, indent=2)
    if args.which in ("round1", "all"):
        # Round-1 near-candidates listed in ROUND2_CONTEXT plus all W01/W02/
        # W05/W07/W11 saved arrays.  Read-only inputs.
        roots = []
        for d in ("lq-p4l-w05/outputs/candidates", "lq-p4l-w02/outputs/ap_dr",
                  "lq-p4l-w07/outputs/psd_best", "lq-p4l-w11/outputs/arrays",
                  "lq-p4l-w01/outputs/best_frames"):
            roots.append(os.path.join(R1_AGENTS, d))
        paths = collect_npz(roots)
        rows = audit_paths(paths, OUT_R1)
        summary["round1"] = summarize(rows, "round1_selected")
        cc = crosscheck_verifier(rows, OUT_R1, top_n=8)
        summary["round1"]["verifier_crosscheck"] = [
            {"file": c["file"], "verdict": c.get("verifier_verdict"),
             "cross_abs_diff": c.get("cross_abs_diff"),
             "agree": c.get("agree_within_1e-9_rel")} for c in cc]
        with open(os.path.join(OUT_R1, "audit_summary.json"), "w",
                  encoding="utf-8") as fh:
            json.dump(summary["round1"], fh, indent=2)
    print(json.dumps({k: {"n_unique": v["n_unique_arrays"],
                          "n_ready": v["n_ready_shared_schema"],
                          "best": v["best_overall"][:3]} for k, v in summary.items()},
                     indent=2)[:6000])


if __name__ == "__main__":
    main()
