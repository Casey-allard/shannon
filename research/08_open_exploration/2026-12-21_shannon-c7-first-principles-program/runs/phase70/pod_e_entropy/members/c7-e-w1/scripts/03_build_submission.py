#!/usr/bin/env python3
"""Phase70 c7-e-w1: build submission.json from outputs/01_phase70_w1_products.json."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
with open(OUT / "01_phase70_w1_products.json", encoding="utf-8") as f:
    d = json.load(f)
P, imp, fac = d["products"], d["improvements"], d["factors"]
STATS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]

def product_entry(tag, new_key, old_key, abs_key, old_name, abs_name):
    a = P[new_key]
    i = imp[tag]
    return {
        **{k: a["stats"][k] for k in STATS},
        "construction": "n18_D2069 \u2295 " + ("line_(1,2,3)" if tag == "n21" else "K6min"),
        "rank": a["rank"], "pivots": a["pivots"], "D": a["D"],
        "hitting_bad": a["hitting_brute"]["bad"],
        "hitting_nonzero_total": a["hitting_brute"]["nonzero_total"],
        "brief_predicted_R_phi": i["brief_predicted_new_R_phi"],
        "abs_diff_vs_brief_prediction":
            abs(a["stats"]["R_phi"] - i["brief_predicted_new_R_phi"]),
        "incumbent_record": old_name,
        "incumbent_R_phi_recomputed": i["old_record_R_phi"],
        "improvement_vs_incumbent_record": i["improvement_vs_old_record"],
        "incumbent_absolute": abs_name,
        "incumbent_absolute_R_phi_recomputed": i["old_absolute_R_phi"],
        "improvement_vs_incumbent_absolute": i["improvement_vs_old_absolute"],
        "delta_new_minus_incumbent_record": i["delta_new_minus_old_record"],
    }

sub = {
    "worker": "c7-pod-e/p70-w1",
    "phase": 70, "pod": "pod_e_entropy", "status": d["status"],
    "task": "construct n21=n18(D2069)\u2295line and n24=n18(D2069)\u2295K6min via block_diag; "
            "exact full product D-trie, rank/hitting/D/additivity; compare old records",
    "new_n21_R_phi_record": P["n21_new"]["stats"]["R_phi"],
    "new_n24_R_phi_record": P["n24_new"]["stats"]["R_phi"],
    "n21": product_entry("n21", "n21_new", "n21_old_record", "n21_old_absolute",
                         "n15_D563 \u2295 K6min (Phase68 w1)",
                         "n12_D153 \u2295 n9_C1"),
    "n24": product_entry("n24", "n24_new", "n24_old_record", "n24_old_absolute",
                         "n15_D563 \u2295 n9_C1 (Phase68 w1)",
                         "n12_D153 \u2295 n12_D153"),
    "factors": {
        nm: {
            "n": fac[nm]["n"], "rank": fac[nm]["rank"], "pivots": fac[nm]["pivots"],
            "D": fac[nm]["D"],
            "hitting_bad": fac[nm]["hit"]["bad"],
            "hitting_nonzero_total": fac[nm]["hit"]["nonzero_total"],
            "brief_max_abs_diff": fac[nm]["brief_max_abs_diff"],
            "stats": {k: fac[nm]["stats"][k] for k in STATS},
        } for nm in ["n18_D2069", "line_123", "K6min"]
    },
    "k21_rows": P["n21_new"]["K_rows"],
    "k24_rows": P["n24_new"]["K_rows"],
    "verification": {
        "checks_passed": sum(1 for c in d["checks"] if c["pass"]),
        "checks_total": len(d["checks"]), "status": d["status"],
        "n21_trie_np_vs_scalar_max_abs_diff":
            P["n21_new"]["trie_np_vs_scalar_max_abs_diff"],
        "n24_trie_np_vs_scalar_max_abs_diff":
            P["n24_new"]["trie_np_vs_scalar_max_abs_diff"],
        "n21_additive_max_abs_diff": P["n21_new"]["additive_max_abs_diff"],
        "n24_additive_max_abs_diff": P["n24_new"]["additive_max_abs_diff"],
        "n21_coord_concat_max_abs_diff":
            max(P["n21_new"]["coord_concat_max_abs_diff"].values()),
        "n24_coord_concat_max_abs_diff":
            max(P["n24_new"]["coord_concat_max_abs_diff"].values()),
        "n21_brief_max_abs_diff": P["n21_new"]["brief_max_abs_diff"],
        "n24_brief_max_abs_diff": P["n24_new"]["brief_max_abs_diff"],
        "hitting": "brute all nonzero rowspace codewords: n21 0/823542 bad, "
                   "n24 0/5764800 bad; block-diagonal structural argument also recorded",
        "kernel_enumeration": "factors independently re-derived from RREF rows by exact "
                              "free-coordinate enumeration of ker(K) cap {-1,0,1}^n",
        "old_records_recomputed": {
            "n21_old_record_R_phi": P["n21_old_record"]["stats"]["R_phi"],
            "n21_old_record_brief": imp["n21"]["old_record_R_phi"],
            "n24_old_record_R_phi": P["n24_old_record"]["stats"]["R_phi"],
            "n24_old_record_brief": imp["n24"]["old_record_R_phi"],
            "n21_old_absolute_R_phi": P["n21_old_absolute"]["stats"]["R_phi"],
            "n24_old_absolute_R_phi": P["n24_old_absolute"]["stats"]["R_phi"],
        },
    },
    "tradeoff": {
        "n21_vs_old_record": imp["n21"]["delta_new_minus_old_record"],
        "n24_vs_old_record": imp["n24"]["delta_new_minus_old_record"],
        "n21_vs_old_absolute": imp["n21"]["delta_new_minus_old_absolute"],
        "n24_vs_old_absolute": imp["n24"]["delta_new_minus_old_absolute"],
        "note": "All deltas are new minus incumbent (negative = better for R_phi, R2, R_J, "
                "R_full). n21 improves R_phi, R_J, R_full vs both incumbents (R2 regresses). "
                "n24 improves R_phi only vs Phase68 record; R2, R_J, R_full all regress vs "
                "that record (R_full still better than the older D153^2 absolute). "
                "H-L and Z are identical across all n21 (resp. n24) candidates.",
    },
    "files": {
        "full": "outputs/01_phase70_w1_products.json",
        "summary": "outputs/summary.json",
        "console": "outputs/01_run_console.log",
        "readme": "README.md",
        "scripts": ["scripts/tensor_lib.py", "scripts/01_phase70_w1_products.py",
                    "scripts/02_summary.py", "scripts/03_build_submission.py"],
    },
}
with open(MEMBER / "submission.json", "w", encoding="utf-8") as f:
    json.dump(sub, f, indent=1, ensure_ascii=False)
print("wrote", MEMBER / "submission.json")
