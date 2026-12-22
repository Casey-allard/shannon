#!/usr/bin/env python3
"""Phase70 c7-e-w1: compact summary.json builder from the full product JSON."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"

with open(OUT / "01_phase70_w1_products.json", encoding="utf-8") as f:
    d = json.load(f)

P = d["products"]
STATS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]

def compact(rec):
    return {
        "name": rec["name"], "factors": rec["factors"], "length": rec["length"],
        "rank": rec["rank"], "pivots": rec["pivots"], "D": rec["D"],
        "D_cartesian_exact": rec["D_cartesian_exact"],
        "hitting_bad": rec["hitting_brute"]["bad"],
        "hitting_nonzero_total": rec["hitting_brute"]["nonzero_total"],
        "hitting_all_hit": rec["hitting_brute"]["all_hit"],
        "trie_np_vs_scalar_max_abs_diff": rec["trie_np_vs_scalar_max_abs_diff"],
        "additive_max_abs_diff": rec["additive_max_abs_diff"],
        "coord_concat_max_abs_diff": rec["coord_concat_max_abs_diff"],
        "brief_max_abs_diff": rec["brief_max_abs_diff"],
        "stats": {k: rec["stats"][k] for k in STATS},
    }

imp = d["improvements"]
summary = {
    "phase": 70, "pod": "pod_e_entropy", "worker": "c7-pod-e/p70-w1",
    "status": d["status"], "wall_seconds": d["wall_seconds"],
    "checks_passed": sum(1 for c in d["checks"] if c["pass"]),
    "checks_total": len(d["checks"]),
    "new_records": {
        "n21": {
            "construction": "n18_D2069 oplus line_(1,2,3)",
            "rank": P["n21_new"]["rank"], "pivots": P["n21_new"]["pivots"],
            "D": P["n21_new"]["D"],
            "hitting_bad": P["n21_new"]["hitting_brute"]["bad"],
            "hitting_nonzero_total": P["n21_new"]["hitting_brute"]["nonzero_total"],
            "stats": {k: P["n21_new"]["stats"][k] for k in STATS},
            "R_phi": P["n21_new"]["stats"]["R_phi"],
            "old_record_R_phi": imp["n21"]["old_record_R_phi"],
            "old_record_construction": "n15_D563 oplus K6min",
            "improvement_vs_old_record": imp["n21"]["improvement_vs_old_record"],
            "old_absolute_R_phi": imp["n21"]["old_absolute_R_phi"],
            "old_absolute_construction": "n12_D153 oplus n9_C1",
            "improvement_vs_old_absolute": imp["n21"]["improvement_vs_old_absolute"],
            "brief_predicted_new_R_phi": imp["n21"]["brief_predicted_new_R_phi"],
            "abs_diff_vs_brief_prediction": imp["n21"]["abs_diff_new_vs_brief_prediction"],
            "delta_new_minus_old_record": imp["n21"]["delta_new_minus_old_record"],
            "delta_new_minus_old_absolute": imp["n21"]["delta_new_minus_old_absolute"],
        },
        "n24": {
            "construction": "n18_D2069 oplus K6min",
            "rank": P["n24_new"]["rank"], "pivots": P["n24_new"]["pivots"],
            "D": P["n24_new"]["D"],
            "hitting_bad": P["n24_new"]["hitting_brute"]["bad"],
            "hitting_nonzero_total": P["n24_new"]["hitting_brute"]["nonzero_total"],
            "stats": {k: P["n24_new"]["stats"][k] for k in STATS},
            "R_phi": P["n24_new"]["stats"]["R_phi"],
            "old_record_R_phi": imp["n24"]["old_record_R_phi"],
            "old_record_construction": "n15_D563 oplus n9_C1",
            "improvement_vs_old_record": imp["n24"]["improvement_vs_old_record"],
            "old_absolute_R_phi": imp["n24"]["old_absolute_R_phi"],
            "old_absolute_construction": "n12_D153 oplus n12_D153",
            "improvement_vs_old_absolute": imp["n24"]["improvement_vs_old_absolute"],
            "brief_predicted_new_R_phi": imp["n24"]["brief_predicted_new_R_phi"],
            "abs_diff_vs_brief_prediction": imp["n24"]["abs_diff_new_vs_brief_prediction"],
            "delta_new_minus_old_record": imp["n24"]["delta_new_minus_old_record"],
            "delta_new_minus_old_absolute": imp["n24"]["delta_new_minus_old_absolute"],
        },
    },
    "factors": {
        nm: {
            "rank": f["rank"], "pivots": f["pivots"], "n": f["n"], "D": f["D"],
            "hitting_bad": f["hit"]["bad"], "hitting_nonzero_total": f["hit"]["nonzero_total"],
            "brief_max_abs_diff": f["brief_max_abs_diff"],
            "trie_np_vs_scalar_max_abs_diff": f["trie_np_vs_scalar_max_abs_diff"],
            "stats": {k: f["stats"][k] for k in STATS},
        } for nm, f in d["factors"].items()
    },
    "products": {k: compact(v) for k, v in P.items()},
    "old_record_reproduction": d["old_record_reproduction"],
    "checks": [{"id": c["id"], "pass": c["pass"]} for c in d["checks"]],
    "files": {
        "full": "outputs/01_phase70_w1_products.json",
        "console": "outputs/01_run_console.log",
        "readme": "README.md", "submission": "submission.json",
    },
}
with open(OUT / "summary.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2)
print("wrote", OUT / "summary.json", "status", summary["status"],
      "checks", summary["checks_passed"], "/", summary["checks_total"])
