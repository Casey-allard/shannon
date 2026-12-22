#!/usr/bin/env python3
"""Phase70 w2: build concise submission.json + outputs/summary.json from
outputs/01_verification.json (no recomputation; pure extraction)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
r = json.loads((OUT / "01_verification.json").read_text())

SC = ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J",
      "R_full", "HminusL")
DEC = ("R_phi_dec", "R2_dec", "R_J_dec", "R_full_dec", "HminusL_dec")


def slim_factor(f):
    return {
        "n": f["n"], "rank": f["rank"], "pivots": f["pivots"],
        "D_size": f["D_size"], "hitting_bad": f["hitting_bad_brute_all_nonzero"],
        "hitting_total": f["hitting_nonzero_total"],
        "float": f["float"], "decimal70": f["decimal70"],
        "all_checks_ok": f["all_checks_ok"],
    }


def slim_product(p):
    o = {
        "n": p["n"], "factors": p["factors"], "K": p["K"],
        "rank": p["rank"], "pivots": p["pivots"],
        "input_is_canonical_rref": p["input_is_canonical_rref"],
        "D_size_product": p["D_size_product"],
        "D_size_direct_mitm": p["D_size_direct_mitm"],
        "D_direct_mitm_split": p["D_direct_mitm_split"],
        "D_signed_set_equals_product": p["D_signed_set_equals_product"],
        "D_weight_max_abs_diff_direct_vs_product":
            p["D_weight_max_abs_diff_direct_vs_product"],
        "max_abs_mod7_residual_over_product_D":
            p["max_abs_mod7_residual_over_product_D"],
        "hitting_bad_brute_all_nonzero": p["hitting_bad_brute_all_nonzero"],
        "hitting_nonzero_total": p["hitting_nonzero_total"],
        "hitting_brute_wall_s": p["hitting_brute_wall_s"],
        "full_product_D_trie": p["full_product_D_trie"],
        "additive_metrics": p["additive_metrics"],
        "max_abs_diff_additive_vs_full_trie":
            p["max_abs_diff_additive_vs_full_trie"],
        "level_array_max_abs_diffs_additive_vs_full_trie":
            p["level_array_max_abs_diffs_additive_vs_full_trie"],
        "max_abs_diff_direct_vs_product_trie":
            p["max_abs_diff_direct_vs_product_trie"],
        "additive_decimal70": p["additive_decimal70"],
        "decimal70_full_trie": p.get("decimal70_full_trie"),
        "decimal70_full_trie_float": p.get("decimal70_full_trie_float"),
        "decimal70_full_trie_wall_s": p.get("decimal70_full_trie_wall_s"),
        "decimal70_abs_diff_full_trie_vs_additive":
            p.get("decimal70_abs_diff_full_trie_vs_additive"),
        "decimal70_full_trie_equals_additive_within_1e-60":
            p.get("decimal70_full_trie_equals_additive_within_1e-60"),
        "checks_vs_brief": p["checks_vs_brief"],
        "all_checks_ok": p["all_checks_ok"],
        "wall_s": p["wall_s"],
    }
    return o


def slim_old(p):
    o = {
        "n": p["n"], "factors": p["factors"], "rank": p["rank"],
        "pivots": p["pivots"], "D_size_product": p["D_size_product"],
        "full_product_D_trie": p["full_product_D_trie"],
        "additive_decimal70": p["additive_decimal70"],
        "max_abs_diff_additive_vs_full_trie":
            p["max_abs_diff_additive_vs_full_trie"],
        "hitting_bad_brute_all_nonzero":
            p.get("hitting_bad_brute_all_nonzero"),
        "hitting_nonzero_total": p.get("hitting_nonzero_total"),
        "checks_vs_brief": p["checks_vs_brief"],
        "all_checks_ok": p["all_checks_ok"],
    }
    return o


sub = {
    "phase": 70,
    "worker": "c7-pod-e/p70-w2",
    "member": "c7-e-w2",
    "role": "independent construction/verification of n21=n18(D2069)(+)line and "
            "n24=n18(D2069)(+)K6min: own evaluator, MITM, brute hitting, "
            "additive R2/RJ/Rfull, Decimal70, old-record comparison",
    "status": "FINAL",
    "write_scope": "runs/phase70/pod_e_entropy/members/c7-e-w2/",
    "evaluator": r["evaluator"],
    "all_factors_ok": r["all_factors_ok"],
    "all_products_ok": r["all_products_ok"],
    "all_old_records_ok": r["all_old_ok"],
    "all_ok": r["all_ok"],
    "wall_s": r["wall_s"],
    "factors": {k: slim_factor(v) for k, v in r["factors"].items()},
    "products": {k: slim_product(v) for k, v in r["products"].items()},
    "old_records": {k: slim_old(v) for k, v in r["old_records"].items()},
    "comparisons": r["comparisons"],
}
(MEMBER / "submission.json").write_text(json.dumps(sub, indent=1))

summary = {
    "all_ok": r["all_ok"],
    "all_factors_ok": r["all_factors_ok"],
    "all_products_ok": r["all_products_ok"],
    "all_old_records_ok": r["all_old_ok"],
    "n21": {k: sub["products"]["n21"][k] for k in (
        "rank", "pivots", "D_size_product", "D_size_direct_mitm",
        "hitting_bad_brute_all_nonzero", "hitting_nonzero_total",
        "full_product_D_trie", "additive_metrics", "additive_decimal70",
        "decimal70_full_trie", "all_checks_ok")},
    "n24": {k: sub["products"]["n24"][k] for k in (
        "rank", "pivots", "D_size_product", "D_size_direct_mitm",
        "hitting_bad_brute_all_nonzero", "hitting_nonzero_total",
        "full_product_D_trie", "additive_metrics", "additive_decimal70",
        "decimal70_full_trie", "all_checks_ok")},
    "comparisons": r["comparisons"],
}
(OUT / "summary.json").write_text(json.dumps(summary, indent=1))
print("wrote submission.json and outputs/summary.json; all_ok =", r["all_ok"])
