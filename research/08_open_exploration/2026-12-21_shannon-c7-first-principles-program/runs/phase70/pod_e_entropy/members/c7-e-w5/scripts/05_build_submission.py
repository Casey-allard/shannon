#!/usr/bin/env python3
"""c7-e-w5: build submission.json from the aggregated audit report."""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs"


def main():
    rep = json.loads((OUT / "ptc_phase70_report.json").read_text())
    w1 = json.loads((OUT / "ptc_phase70_w1_audit.json").read_text())

    def prod_summary(nm):
        p = rep["products"][nm]
        rc = rep["record_comparison"][nm]
        return {
            "construction": "n18_D2069 oplus " + ("line_(1,2,3)" if nm == "n21" else "K6min"),
            "n": p["n"], "rank": p["rank"], "pivots": p["pivots"], "K_is_RREF": p["K_is_RREF"],
            "D": p["D"], "D_splits": p["D_splits"],
            "D_equals_cartesian_factor_product": p["D_equals_cartesian"],
            "D_digest_lex": p["D_digest_lex"],
            "D_valid": p["D_valid"],
            "hitting_bad_nonzero": p["hitting_bad"],
            "hitting_nonzero_total": p["hitting_nonzero_total"],
            "hitting_exhaustive": True,
            "R_phi_dec70": p["R_phi_dec70"], "R_phi_float": p["R_phi_float"],
            "R_phi_w1_reported_float": rep["w1_reported_records"][nm + "_new"]["w1_claimed_R_phi"],
            "R2_dec70": p["R2_dec70"], "R2_float": p["R2_float"],
            "R_J_dec70": p["R_J_dec70"], "R_J_float": p["R_J_float"],
            "R_full_dec70": p["R_full_dec70"], "R_full_float": p["R_full_float"],
            "HminusL_dec70": p["HminusL_dec70"], "Ea_dec70": p["Ea_dec70"],
            "target_dec70": p["target_dec70"], "Z_dec70": p["Z_dec70"],
            "C_full_dec70": p["C_full_dec70"],
            "claims_all_agree": p["claims_all_agree"],
            "additivity_all_agree": p["additivity_all_agree"],
            "additivity_max_abs_residual_dec70": p["additivity_max_abs_residual_dec70"],
            "levelwise_all_agree": p["levelwise_all_agree"],
            "incumbent": rc["incumbent_construction"],
            "incumbent_R_phi_brief": rc["incumbent_brief_R_phi"],
            "incumbent_R_phi_dec70": rc["incumbent_dec70_R_phi"],
            "improvement_dec70": rc["R_phi_improvement_dec70"],
            "improvement_brief_claimed": rc["brief_implied_improvement"],
            "improvement_agree_with_brief": rc["improvement_agree_with_brief"],
            "is_new_record": rc["new_is_new_record"],
            "record_metric_comparison": {
                k: {"incumbent_dec70": v["incumbent_dec70"], "new_dec70": v["new_dec70"],
                    "delta_new_minus_old_dec70": v["delta_new_minus_old_dec70"],
                    "lower_is_better": v["lower_is_better"], "new_is_better": v["new_is_better"]}
                for k, v in rc["metrics"].items()
            },
        }

    fac = {}
    for nm, f in rep["factors"].items():
        fac[nm] = {
            "n": f["n"], "rank": f["rank"], "pivots": f["pivots"], "K_is_RREF": f["K_is_RREF"],
            "D": f["D"], "D_splits": f["D_splits"], "D_digest_lex": f["D_digest_lex"],
            "D_valid": f["D_valid"],
            "hitting_bad_nonzero": f["hitting_bad"], "hitting_nonzero_total": f["hitting_nonzero_total"],
            "R_phi_dec70": f["R_phi_dec70"], "R2_dec70": f["R2_dec70"],
            "R_J_dec70": f["R_J_dec70"], "R_full_dec70": f["R_full_dec70"],
            "HminusL_dec70": f["HminusL_dec70"], "Ea_dec70": f["Ea_dec70"],
            "target_dec70": f["target_dec70"], "Z_dec70": f["Z_dec70"],
            "C_full_dec70": f["C_full_dec70"], "claims_all_agree": f["claims_all_agree"],
        }

    sub = {
        "member": "c7-e-w5",
        "name": "p70-w5",
        "phase": 70,
        "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3",
        "task": "independent PTC audit: factors n18 D2069 rows/line/K6min; products n21/n24 exact rank/hitting/D/Rphi/R2/RJ/Rfull/additivity/new-record claims; audit w1 reported records; brief peer poll",
        "status": rep["verdict"],
        "overall_pass": rep["verdict"] == "PASS",
        "checks": rep["verdicts"],
        "definitions": "K r x n over F7; hitting: every nonzero c in F7^r has some coordinate of cK mod 7 in {3,4}; D = {d in {-1,0,1}^n : K d^T = 0 mod 7} (zero included); p(d) proportional u^wt(d), u = 1/(2 cos(pi/7)); target = E[wt] ln(1/u); Rphi = sum_i E[phi(C_i)] - target; R2 = sum_i E[-ln C_i] - target; R_J = -sum_i ln(E[C_i]) - target; R_full = -ln(sum p^2) - target; H-L = ln Z; lower is better for all R metrics. Decimal70 = 70 significant digits.",
        "factors": fac,
        "products": {
            "n21": prod_summary("n21"),
            "n24": prod_summary("n24"),
        },
        "additivity": {
            "method": "exact Decimal70 direct-product trie vs sum (or product for Z/C_full) of factor tries; residuals <= ~4e-66",
            "n21_max_abs_residual_dec70": rep["products"]["n21"]["additivity_max_abs_residual_dec70"],
            "n24_max_abs_residual_dec70": rep["products"]["n24"]["additivity_max_abs_residual_dec70"],
            "factor_products_exact_D": "n21 D6207 = D18(2069) x Dline(3); n24 D22759 = D18(2069) x DK6(11); both equal MITM D lexicographically",
            "levelwise_structure": "levels 0..17 match n18 factor levels; levels 19..n-1 match factor levels 1..; junction level 18 mixes last block-1 coordinate with first block-2 coordinate; totals additive",
        },
        "w1_output_audit": {
            "source": w1["source"], "source_sha256": w1["source_sha256"],
            "status": w1["verdict"],
            "n21": rep["w1_reported_records"]["n21_new"],
            "n24": rep["w1_reported_records"]["n24_new"],
            "record_improvement_claims_agree": w1["record_claims"],
        },
        "honest_tradeoffs": rep["honest_tradeoffs"],
        "peer_poll_snapshot": rep["peer_poll"],
        "corridor": "unchanged: 3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954; no global-optimality/all-n proof; finite code evaluations only; R_phi > 0 everywhere; no R_phi<=0 candidate",
        "artifacts": rep["artifacts"],
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    print("wrote", ROOT / "submission.json")
    print("status:", sub["status"], "checks:", json.dumps(sub["checks"]))
    print("n21 record", sub["products"]["n21"]["R_phi_dec70"], "new:", sub["products"]["n21"]["is_new_record"])
    print("n24 record", sub["products"]["n24"]["R_phi_dec70"], "new:", sub["products"]["n24"]["is_new_record"])


if __name__ == "__main__":
    main()
