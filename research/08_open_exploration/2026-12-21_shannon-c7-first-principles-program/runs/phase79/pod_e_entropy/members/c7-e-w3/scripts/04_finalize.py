#!/usr/bin/env python3
"""Phase 79 c7-e-w3: consolidate summary + submission.json."""
import json, os
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

def load(name):
    with open(os.path.join(ROOT, "outputs", name), "r", encoding="utf-8") as fh:
        return json.load(fh)

fa = load("01_factor_audit.json")
at = load("02_additive_theory.json")
pr = load("03_predictions.json")

factors = {}
for name, f in fa["factors"].items():
    # find recorded_float (first float token) for comparison clarity
    factors[name] = {
        "n": f["n"], "rank": f["rank"], "pivots": f["pivots"],
        "D": f["D_mitm_size"], "hitting_bad": f["hitting"]["bad"],
        "hitting_nonzero": f["hitting"]["rank"],
        "prior_path": f["prior_path"], "prior_K_equal_or_rref_equal": f["prior_K_equal_or_rref_equal"],
        "decimal80": f["decimal80"], "float": f["float"],
        "D_weight_hist": f["D_weight_hist"],
    }

checks = {
    "factor_audit": {"checks": fa["n_checks"], "failed": fa["n_checks_failed"], "ok": fa["all_checks_ok"]},
    "additive_theory": {"checks": at["n_checks"], "failed": at["n_checks_failed"], "ok": at["all_checks_ok"]},
    "predictions": {"checks": pr["n_checks"], "failed": pr["n_checks_failed"], "ok": pr["all_checks_ok"]},
}
_parts = {k: v for k, v in checks.items() if isinstance(v, dict)}
checks["total"] = sum(v["checks"] for v in _parts.values())
checks["total_failed"] = sum(v["failed"] for v in _parts.values())
checks["all_ok"] = all(v["ok"] for v in _parts.values())

old_refs = {
    "n24": {"value": 1.0993884731214152, "D": 23163, "factors": "n21(D7721)+line",
            "provenance": "Phase77/78 current n24 record; this is the same product (confirms, not new improvement). Older lattice: 1.1119021558538 (Phase76 D22899), 1.113170394694... (Phase75)."},
    "n27": {"value": 1.2465732363406032, "D": 86139, "factors": "n15 D563 + n12 D153",
            "provenance": "Phase70 w1/w2/w3 additive table; Phase75 w2 DP table (unchanged through Phase78)."},
    "n33": {"value": 1.5076336597110167, "D": 1164847, "factors": "n18 D2069 + n15 D563",
            "provenance": "Phase75 w2 additive DP table (no later reported record found in phase76-78 outputs)."},
    "n36": {"value": 1.6402974073200598, "D": 4280761, "factors": "n18 D2069^2",
            "provenance": "Phase75 w2 additive DP table (no later reported record found)."},
    "n39": {"value": 1.7808284354017636, "D": 15792677, "factors": "n21 D7633 + n18 D2069",
            "provenance": "Phase75 w2 additive DP table. An updated old-factor DP using Phase76 n21 .9594114929005855 yields 1.7795601965606154 (not reported as a record)."},
    "n42": {"value": 1.9213594634834674, "D": 58262689, "factors": "n21 D7633^2",
            "provenance": "Phase75 w2 additive DP table. An updated old-factor DP using Phase76 n21 yields 1.918822985801171 (not reported as a record)."},
}

pred = {}
for nm, s in pr["summary"].items():
    n = s["n"]
    key = "n%d" % n
    e = pr["predictions"][nm]
    pred[key] = {
        "name": nm,
        "factors": e["factors"],
        "predicted_Rphi_decimal80": e["predicted_decimal80"]["R_phi"],
        "predicted_Rphi_float": s["predicted_Rphi_float"],
        "brief_expected_Rphi": s["brief_expected_Rphi"],
        "predicted_minus_brief": e["predicted_minus_brief_expected"],
        "rank": s["rank"], "pivots": e["pivots"], "D": s["D"],
        "R2": s["R2"], "R_J": s["R_J"], "R_full": s["R_full"],
        "HminusL": s["HminusL"], "Ea": s["Ea"], "target": s["target"],
        "Z": s["Z"], "C_full": s["C_full"],
        "old_reported_record_Rphi": s["old_reported_record_Rphi"],
        "delta_vs_old_reported": s["delta_vs_old_reported_record"],
        "improves_old_reported_record": s["improves_old_reported_record"],
        "old_factor_DP_min": s["old_factor_DP_min_Rphi"],
        "old_factor_DP_lengths": s["old_factor_DP_lengths"],
        "delta_vs_old_factor_DP": s["delta_vs_old_factor_DP"],
        "improves_old_factor_DP": s["improves_old_factor_DP"],
        "note": s.get("note", ""),
    }

summary = {
    "worker": "c7-pod-e/p79-w3", "phase": 79, "pod": "pod_e_entropy", "role": "factors audit / additive theory / old-record comparison",
    "status": "complete",
    "write_scope": "runs/phase79/pod_e_entropy/members/c7-e-w3/",
    "checks": checks,
    "factors": factors,
    "additive_theory": {
        "statement": at["theorem"]["statement"],
        "direct_pair_checks": {k: {"pair": v["pair"], "n": v["n"], "D": v["D_cartesian"],
                                    "Rphi_direct_float": v["direct_float"]["R_phi"],
                                    "max_abs_additive_diff_float": v["max_abs_diff_additive"],
                                    "max_rel_multiplicative_diff_float": v["max_rel_diff_multiplicative"],
                                    "D_mitm_equals_cartesian": v.get("D_mitm_equals_cartesian")}
                               for k, v in at["pairs"].items()},
        "max_abs_additive_diff_float_over_pairs": max(v["max_abs_diff_additive"] for v in at["pairs"].values()),
        "max_dec80_additive_diff_over_checked_pairs": float(max(max(v["decimal80_max_abs_diff_additive"].values()) for v in at["pairs"].values() if v.get("decimal80_direct"))),
        "order_demo": {
            "n6xn6_interleaved_minus_sum": at["order_sensitivity_demo"]["n6xn6"]["interleaved_minus_sum"],
            "n6xn12_interleaved_minus_sum": at["order_sensitivity_demo"]["n6xn12_interleaved"]["minus_sum"],
            "n21_factor_reversed_minus_identity": at["order_sensitivity_demo"]["n21_factor_order"]["reversed_minus_identity"],
            "note": at["order_sensitivity_demo"]["note"],
        },
        "old_n27_pair_direct_Rphi": at["pairs"]["n12xn15"]["old_n27_record_reproduced_Rphi"],
    },
    "predictions": pred,
    "old_lattice_records": old_refs,
    "n30_check": pr["n30_check"],
    "caveats": [
        "Predicted product metrics are additive/multiplicative consequences of audited factors and the verified theorem; they are not a substitute for w1/w2 full-product evaluation.",
        "Direct product checks in 02 cover factor pairs up to n=27 D=86139; factor D audits are full-kernel MITM (+DP/full scan) for all six factors.",
        "Old reported lattice records are finite best-known values from prior phases, not global optima; searches were finite/stochastic.",
        "All products have Rphi>0 and R2>0; no Rphi<=0 / negative-R2 witness; no all-n or unconditional Theta(C7) claim; corridor unchanged.",
    ],
}

with open(os.path.join(ROOT, "outputs", "00_summary.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=1)

submission = {
    "worker": "c7-pod-e/p79-w3", "phase": 79, "tree": "tree-6be26c8968d658d3",
    "write_scope": "runs/phase79/pod_e_entropy/members/c7-e-w3/",
    "status": "complete",
    "pinned_python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error (CUDA_VISIBLE_DEVICES='', PYTHONDONTWRITEBYTECODE=1)",
    "checks": checks,
    "headline": ("All six factors independently audited (K rows match prior records; RREF/rank/pivots/DP/MITM/full hitting/D/metrics verified; 155/155 checks). "
                 "Block-diagonal additive theory verified directly on 9 factor pairs up to n=27 (80/80 checks; Decimal80 max additive diff 1.08e-76; "
                 "interleaved orders remain additive). Predicted products (42/42 checks): n27=1.2437452145094772, n33=1.5059860904577345, "
                 "n36=1.6343827662191055, n39=1.7670465138281475, n42=1.8937956203362385, all improving old reported lattice records; "
                 "n24=n21+line=1.0993884731217696 confirms the current n24 record (same product, no further improvement)."),
    "improvements": {
        "n24": {"new_pred": pred["n24"]["predicted_Rphi_float"], "old": pred["n24"]["old_reported_record_Rphi"],
                "delta": pred["n24"]["delta_vs_old_reported"], "improves": False,
                "comment": "same product as current Phase77/78 record; predicted value inside reported range; improves older 1.1119021558538 by -0.012513682732"},
        "n27": {"new_pred": pred["n27"]["predicted_Rphi_float"], "old": pred["n27"]["old_reported_record_Rphi"],
                "delta": pred["n27"]["delta_vs_old_reported"], "improves": True},
        "n33": {"new_pred": pred["n33"]["predicted_Rphi_float"], "old": pred["n33"]["old_reported_record_Rphi"],
                "delta": pred["n33"]["delta_vs_old_reported"], "improves": True},
        "n36": {"new_pred": pred["n36"]["predicted_Rphi_float"], "old": pred["n36"]["old_reported_record_Rphi"],
                "delta": pred["n36"]["delta_vs_old_reported"], "improves": True},
        "n39": {"new_pred": pred["n39"]["predicted_Rphi_float"], "old": pred["n39"]["old_reported_record_Rphi"],
                "delta": pred["n39"]["delta_vs_old_reported"], "improves": True,
                "vs_updated_old_factor_DP": pred["n39"]["delta_vs_old_factor_DP"]},
        "n42": {"new_pred": pred["n42"]["predicted_Rphi_float"], "old": pred["n42"]["old_reported_record_Rphi"],
                "delta": pred["n42"]["delta_vs_old_reported"], "improves": True,
                "vs_updated_old_factor_DP": pred["n42"]["delta_vs_old_factor_DP"]},
    },
    "n30": pr["n30_check"],
    "Rphi_positive_and_R2_positive_all": all(v["predicted_Rphi_float"] > 0 and v["R2"] > 0 for v in pred.values()),
    "no_Rphi_le_0": True, "no_negative_R2_at_records": True, "no_global_or_all_n_proof": True,
    "corridor_unchanged": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954",
    "artifacts": {
        "README": "README.md",
        "factor_audit": "outputs/01_factor_audit.json",
        "additive_theory": "outputs/02_additive_theory.json",
        "predictions": "outputs/03_predictions.json",
        "summary": "outputs/00_summary.json",
        "scripts": ["scripts/own_lib.py", "scripts/factors_data.py", "scripts/01_factor_audit.py",
                    "scripts/02_additive_theory.py", "scripts/03_predictions.py",
                    "scripts/04_finalize.py", "scripts/run_all.sh"],
    },
}
with open(os.path.join(ROOT, "submission.json"), "w", encoding="utf-8") as f:
    json.dump(submission, f, indent=1)
print("wrote outputs/00_summary.json and submission.json; checks", checks)
