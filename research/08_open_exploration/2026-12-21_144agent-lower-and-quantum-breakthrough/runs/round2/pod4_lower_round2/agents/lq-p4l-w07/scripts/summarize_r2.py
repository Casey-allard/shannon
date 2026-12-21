#!/usr/bin/env python3
"""Assemble outputs/summary_r2.json from existing round-1 baselines and
round-2 GNS outputs (no search is launched here)."""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
CAMPAIGN = HERE.parents[5]
R1 = CAMPAIGN / "runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w07/outputs"


def main():
    with open(R1 / "frame_search_primary.json") as fh:
        fr = json.load(fh)
    with open(R1 / "psd_search_s2_r9_12.json") as fh:
        ps = json.load(fh)
    with open(OUT / "gns_r16.json") as fh:
        gns = json.load(fh)

    by_method = {}
    # 1. frame-exact K=1 inherited from round 1
    fr_rows = {}
    for r in sorted(fr["best_by_r"], key=int):
        v = fr["best_by_r"][r]
        fr_rows[str(r)] = {
            "best_Fo": v["best_Fo"], "Fo_diagonal": v["Fo_diagonal"],
            "Fo_distinct_edges": v["Fo_distinct_edges"],
            "init": v["init"], "seed": v["seed"],
            "usable_criterion_Fo_lt_1e-12": bool(v["best_Fo"] < 1e-12),
        }
    by_method["frame_exact_K1"] = {
        "status": "inherited_from_round1_W07_primary_sweep",
        "ranks": list(range(9, 17)),
        "best_by_r": fr_rows,
        "witness_found": bool(fr["witness_found"]),
        "note": "Fo = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2; rank-one-per-site K=1 ansatz. Round-2 continuation not launched before wrap-up directive.",
    }
    # 2. factor-rank s=2 general PSD inherited from round 1
    s2_rows = {}
    for r in sorted(ps["best_by_r"], key=int):
        v = ps["best_by_r"][r]
        rep = v["residual_report"]
        s2_rows[str(r)] = {
            "best_F": v["best_F"],
            "max_cross_product_fro": rep["max_cross_product_fro"],
            "residual_metric": rep["residual_metric_own"],
            "sum_residual": rep["sum_residual"],
            "min_eig_beta": rep["min_eig_beta"],
            "init": v["init"], "seed": v["seed"],
            "usable_criterion_residual_lt_1e-12": bool(rep["residual_metric_own"] < 1e-12),
        }
    by_method["factor_rank_s2_PSD"] = {
        "status": "inherited_from_round1_W07_psd_search_s2_r9_12",
        "ranks": [9, 10, 11, 12],
        "best_by_r": s2_rows,
        "witness_found": False,
        "note": "Beta rank <=2 per site with exact POVM retraction. Round-2 continuation/extension was prepared in r2_utils.py but not launched before the wrap-up directive.",
    }
    by_method["factor_rank_s3_to_6_PSD"] = {
        "status": "not_run_due_to_round2_wrapup_directive",
        "ranks": list(range(9, 13)),
        "best_by_r": {},
        "witness_found": False,
        "note": "Utilities r2_utils.pad_factor/load_factor/residual_metrics/save_factor_best are present and runnable; no search launched after lead stop-searches directive.",
    }
    by_method["blockframe_K_gt_1"] = {
        "status": "not_run_due_to_round2_wrapup_directive",
        "ranks": list(range(9, 17)),
        "best_by_r": {},
        "witness_found": False,
        "note": "converters/utilities factor_to_blockframe, blockframe_residual_metrics, save_block_best are in r2_utils.py. Confirmed round-1 W11 arrays exist only for r=3..8 (none for r=9..16); no round-2 block-frame search launched after stop-searches directive.",
    }
    gd = gns["G_direct"]
    by_method["gns_r16_correct_conjugation"] = {
        "status": "completed_round2",
        "r": 16, "ranks": [16],
        "best_by_r": {"16": {
            "max_cross_product_fro_scaled": gd["max_cross_product_fro_scaled"],
            "residual_metric": gd["residual_metric_scaled"],
            "sum_residual": gd["sum_residual_scaled"],
            "min_eig_all_G": gd["min_eig_all_G"],
            "min_eig_H0_before_norm": gd["H0_min_eig_before_norm"],
            "H0_trace_before_norm": gd["H0_trace"],
            "max_i_diff_Hi_H0": gd["max_i_diff_Hi_H0"],
            "usable_criterion_residual_lt_1e-12": bool(gd["residual_metric_scaled"] < 1e-12),
        }},
        "witness_found": False,
        "note": "Correct site-dependent conjugation E[newidx].T L0 E[newidx] (same as lead Gc; scaled residual 3.26358e-5, all G PSD with min eig +1.187e-6). Near-candidate only, NOT a coded manifest.",
    }
    by_method["gns_r16_upper_w08_formula_audit"] = {
        "status": "audited_artifact_not_site_dependent",
        "r": 16,
        "site_variation_max": gns["w08_formula"]["G_w08_site_variation_max"],
        "witness_found": False,
        "note": "W08 formula E[newidx].T@(L0 E)[newidx] is invariant under the permutation P (max variation 1.84e-18 across tested sites); it yields a constant operator, not the genuine GNS multiplication tuple. Lead reported normalized residual 2.29078e-5 for this constant-candidate; it is a checked non-certificate, not an m=11 code.",
    }
    summary = {
        "agent": "lq-p4l-w07",
        "pod": "pod4_lower",
        "round": 2,
        "task": "R2-6",
        "headline": "No m=11 witness; all residuals/fo >> 1e-12. Round-2 completed GNS r=16 reconstruction/audit: correct conjugation residual 3.263580081e-5; W08 upper formula is site-invariant (variation 1.84e-18). Round-2 factor/block search extensions not launched before wrap-up directive; round-1 best baselines recorded below.",
        "methods": by_method,
        "any_residual_lt_1e-12": False,
        "any_povm_code_manifest": False,
        "runtime_note": "Shared host load average ~100-380 during round 2; gns_r16 extraction wall 79 s (5.3 s user).",
    }
    with open(OUT / "summary_r2.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps({
        "gns_r16_correct_residual": gd["residual_metric_scaled"],
        "gns_w08_variation": gns["w08_formula"]["G_w08_site_variation_max"],
        "factor_s2_best_residual_by_r": {r: v["residual_metric"] for r, v in s2_rows.items()},
        "frame_K1_best_Fo_by_r": {r: v["best_Fo"] for r, v in fr_rows.items()},
        "witness": False,
    }, indent=2))


if __name__ == "__main__":
    main()
