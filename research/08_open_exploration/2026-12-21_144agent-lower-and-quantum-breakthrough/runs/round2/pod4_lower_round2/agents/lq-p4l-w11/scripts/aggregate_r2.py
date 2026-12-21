#!/usr/bin/env python3
"""Aggregate R2 W11 JSON/manifests into outputs/summary.json."""
from __future__ import annotations
import glob, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w11lib as WL

OUT = WL.OUT_DIR

def load(p):
    with open(p) as f:
        return json.load(f)

def main():
    src = load(OUT / "source_audit.json")
    lbf = load(OUT / "lbfgs_results.json")
    bf = load(OUT / "blockframe_results.json")
    manifests = []
    for mf in sorted(glob.glob(str(WL.ARRAY_DIR / "*.manifest.json"))):
        m = load(mf)
        vc = m.get("common_verify_betas", {})
        bm = m.get("beta_metrics", {})
        manifests.append({
            "prefix": m.get("prefix"), "manifest": mf,
            "source": m.get("meta", {}).get("source"),
            "method": m.get("meta", {}).get("method"),
            "r": m.get("meta", {}).get("r"),
            "cross_product_fro_max": vc.get("cross_product_fro_max"),
            "sum_residual": vc.get("sum_residual"),
            "residual_metric": vc.get("residual_metric"),
            "min_eig_beta": vc.get("min_eig_beta"),
            "min_eig_rho": vc.get("min_eig_rho"),
            "feasible_numeric_1e-12": vc.get("feasible_numeric_1e-12"),
            "Fo_trace": bm.get("Fo_trace"),
        })
    lbf_runs = [r for r in lbf["runs"] if "kind" in r]
    lbf_summary = [r for r in lbf["runs"] if "improved" in r]
    bf_runs = [r for r in bf["runs"] if "Fo_before" in r]
    best_lbf = min(lbf_runs, key=lambda r: r["cross_product_fro_max"])
    best_bf = min([r for r in bf_runs if r["tag"].startswith("w11")], key=lambda r: r["cross_after"])
    best_manifest = min(manifests, key=lambda m: m["cross_product_fro_max"])
    summary = {
        "agent": "lq-p4l-w11", "round": 2, "order": "R2-6", "task": "task-33",
        "tree": "tree-cf3b9aaf4be9b9c1",
        "description": "Round-2 W11 homotopy/continuation and smooth-penalty high-precision polish of round1 near-candidates",
        "source_audit": src,
        "lbfgs": {"runs": lbf_runs, "summaries": lbf_summary},
        "blockframe": {"runs": bf_runs, "conversions": [r for r in bf["runs"] if "tag" in r and "Fo_before" not in r]},
        "saved_manifests": manifests,
        "headline": {
            "any_witness_below_1e-12": False,
            "n_saved_manifests": len(manifests),
            "n_feasible_numeric_1e-12": int(sum(1 for m in manifests if m["feasible_numeric_1e-12"])),
            "best_absolute_cross_overall": best_manifest["cross_product_fro_max"],
            "best_absolute_cross_prefix": best_manifest["prefix"],
            "best_lbfgs_cross": best_lbf["cross_product_fro_max"],
            "best_lbfgs_source": best_lbf["source"],
            "best_lbfgs_kind": best_lbf["kind"],
            "best_blockframe_r8_Fo": best_bf["Fo_after"],
            "best_blockframe_r8_cross": best_bf["cross_after"],
            "best_blockframe_r8_prefix": best_bf.get("prefix"),
            "source_w05_r5_cross": 4.86169659627599e-05,
            "lbfgs_w05_r5_cross": 4.850488928623218e-05,
            "source_w02_r3_uniform_cross": 0.00071399469633222,
            "lbfgs_w02_r3_uniform_cross": 8.015421775026268e-05,
            "lbfgs_w02_r3_free_cross": 9.012637965966996e-05,
            "source_w11_r8_cross": 0.0025624587951921757,
            "polished_w11_r8_cross": best_bf["cross_after"],
            "high_rank_transfer": "W07 s=2 arrays were readable but Y Y^* sums to ~0.9*rho (sum residual ~0.90), so direct beta->blockframe transfer was rejected; r=9..16 continuation not completed before wrap-up.",
            "no_exact_manifest": "No m=11 povm_code manifest created; all candidates are checked_noncertificate only."
        },
        "timestamp": time.time(),
    }
    with open(OUT / "summary.json", "w") as f:
        json.dump(WL.jsonable(summary), f, indent=2)
    print(json.dumps(summary["headline"], indent=2))

if __name__ == "__main__":
    main()
