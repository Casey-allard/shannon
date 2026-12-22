#!/usr/bin/env python3
"""c7-e-w5: aggregate Phase 70 audit JSONs into final report (JSON + TXT)."""
from __future__ import annotations

import json
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"


def build():
    own = json.loads((OUT / "ptc_phase70_audit.json").read_text())
    w1 = json.loads((OUT / "ptc_phase70_w1_audit.json").read_text())
    poll = json.loads((OUT / "ptc_phase70_peer_poll.json").read_text())

    verdicts = dict(own["verdicts"])
    verdicts["w1_reported_n21_record"] = bool(w1["all_pass"])
    verdicts["w1_reported_n24_record"] = bool(w1["all_pass"])
    overall = bool(own["overall_pass"] and w1["all_pass"])

    # compact factor table
    fsum = {}
    for nm, r in own["factors"].items():
        fsum[nm] = {
            "n": r["n"], "rank": r["rank"], "pivots": r["pivots"], "K_is_RREF": r["K_is_RREF"],
            "D": r["D"], "D_splits": r["D_splits"], "D_digest_lex": r["D_digest_lex"],
            "D_valid": r["D_validity"]["all_valid"],
            "hitting_bad": r["hitting"]["bad_nonzero"], "hitting_nonzero_total": r["hitting"]["nonzero_words"],
            "R_phi_dec70": r["stats_decimal70"]["R_phi"],
            "R2_dec70": r["stats_decimal70"]["R2"],
            "R_J_dec70": r["stats_decimal70"]["R_J"],
            "R_full_dec70": r["stats_decimal70"]["R_full"],
            "HminusL_dec70": r["stats_decimal70"]["HminusL"],
            "Ea_dec70": r["stats_decimal70"]["Ea"],
            "target_dec70": r["stats_decimal70"]["target"],
            "Z_dec70": r["stats_decimal70"]["Z"],
            "C_full_dec70": r["stats_decimal70"]["C_full"],
            "claims_all_agree": r["claims_all_agree"],
        }
    psum = {}
    for nm, r in own["products"].items():
        psum[nm] = {
            "n": r["n"], "rank": r["rank"], "pivots": r["pivots"], "K_is_RREF": r["K_is_RREF"],
            "D": r["D"], "D_splits": r["D_splits"], "D_cartesian_size": r["D_cartesian_factor_product_size"],
            "D_equals_cartesian": r["D_equals_cartesian_factor_product_lex"],
            "D_digest_lex": r["D_digest_lex"], "D_valid": r["D_validity"]["all_valid"],
            "hitting_bad": r["hitting"]["bad_nonzero"], "hitting_nonzero_total": r["hitting"]["nonzero_words"],
            "R_phi_float": r["stats_float"]["R_phi"],
            "R_phi_dec70": r["stats_decimal70"]["R_phi"],
            "R2_float": r["stats_float"]["R2"], "R2_dec70": r["stats_decimal70"]["R2"],
            "R_J_float": r["stats_float"]["R_J"], "R_J_dec70": r["stats_decimal70"]["R_J"],
            "R_full_float": r["stats_float"]["R_full"], "R_full_dec70": r["stats_decimal70"]["R_full"],
            "HminusL_dec70": r["stats_decimal70"]["HminusL"],
            "Ea_dec70": r["stats_decimal70"]["Ea"],
            "target_dec70": r["stats_decimal70"]["target"],
            "Z_dec70": r["stats_decimal70"]["Z"],
            "C_full_dec70": r["stats_decimal70"]["C_full"],
            "claims_all_agree": r["claims_all_agree"],
            "additivity_all_agree": r["additivity_all_agree"],
            "levelwise_all_agree": r["levelwise_all_agree"],
            "additivity_max_abs_residual_dec70": max(
                abs(Decimal(v["residual"])) for v in r["additivity_decimal70"].values()).__str__(),
        }
    # record comparison with Decimal70 deltas for all metrics
    rc_tab = {}
    inc = own["incumbents"]
    for nm, inc_key, prod_key in [("n21", "n21_incumbent", "n21"), ("n24", "n24_incumbent", "n24")]:
        old = inc[inc_key]["stats_decimal70"]
        oldf = inc[inc_key]["stats_float"]
        new = own["products"][prod_key]["stats_decimal70"]
        newf = own["products"][prod_key]["stats_float"]
        rows = {}
        for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
            dold = Decimal(old[k])
            dnew = Decimal(new[k])
            delta = dnew - dold  # new minus old
            better = None
            if k in ("R_phi", "R2", "R_J", "R_full"):
                better = bool(delta < 0)  # lower is better
            rows[k] = {
                "incumbent_dec70": old[k], "new_dec70": new[k],
                "delta_new_minus_old_dec70": format(delta, "f") if abs(delta) < Decimal("1e-5") else str(delta),
                "incumbent_float": oldf[k], "new_float": newf[k],
                "lower_is_better": k in ("R_phi", "R2", "R_J", "R_full"),
                "new_is_better": better,
            }
        rc_tab[nm] = {
            "incumbent_construction": inc["record_comparison"][nm]["incumbent_construction"],
            "incumbent_brief_R_phi": inc["record_comparison"][nm]["incumbent_brief_R_phi"],
            "incumbent_dec70_R_phi": old["R_phi"],
            "incumbent_float_R_phi": oldf["R_phi"],
            "new_dec70_R_phi": new["R_phi"],
            "new_float_R_phi": newf["R_phi"],
            "R_phi_improvement_dec70": inc["record_comparison"][nm]["improvement_dec70"],
            "brief_implied_improvement": inc["record_comparison"][nm]["brief_implied_improvement"],
            "improvement_agree_with_brief": inc["record_comparison"][nm]["improvement_agree_with_brief"],
            "new_strictly_better_R_phi": inc["record_comparison"][nm]["new_strictly_better_R_phi"],
            "new_is_new_record": bool(inc["record_comparison"][nm]["new_strictly_better_R_phi"]),
            "metrics": rows,
        }

    # w1 audit summary
    w1sum = {}
    for nm, r in w1["products"].items():
        w1sum[nm] = {
            "rank": r["rank"], "pivots": r["pivots"], "D": r["D"], "D_splits": r["D_splits"],
            "hitting_bad": r["hitting"]["bad_nonzero"], "hitting_nonzero_total": r["hitting"]["nonzero_words"],
            "w1_claimed_R_phi": r["w1_claimed"]["stats"]["R_phi"],
            "our_float_R_phi": r["stats_float"]["R_phi"],
            "our_dec70_R_phi": r["stats_decimal70"]["R_phi"],
            "max_abs_diff_vs_w1_claims": r["claims_vs_w1_max_abs_diff"],
            "K_equals_brief_blockdiag": r["K_equals_brief_blockdiag"],
            "verdict": r["verdict"],
        }

    report = {
        "member": "c7-e-w5",
        "name": "p70-w5",
        "phase": 70,
        "pod": "pod_e_entropy",
        "role": "independent PTC audit (factors n18 D2069 / line / K6min; products n21/n24; w1 record audit)",
        "verdict": "PASS" if overall else "FAIL",
        "verdicts": verdicts,
        "factors": fsum,
        "products": psum,
        "record_comparison": rc_tab,
        "w1_reported_records": w1sum,
        "w1_record_claims_agree": w1["record_claims"],
        "honest_tradeoffs": {
            "n21": "new n21 improves R_phi, R_J and R_full vs incumbent n15_D563+K6min, but R2 is higher (worse) by ~%.6e; Ea/target increase (which lowers R_phi); H-L/Z identical." % (
                float(rc_tab["n21"]["metrics"]["R2"]["delta_new_minus_old_dec70"])),
            "n24": "new n24 improves only R_phi (by 1.716e-4) and C_full; R2, R_J and R_full are all slightly worse than incumbent n15_D563+n9C1 (bare R_phi record).",
            "all": "All R values remain positive; no R_phi<=0; no global-optimality or all-n claim; corridor unchanged.",
        },
        "peer_poll": {"generated_at": poll["generated_at"],
                      "w1": "status PASS; same K21/K24; independently audited PASS (see w1_reported_records)",
                      "w2": "at snapshot 01_verification.json all_factors_ok=true, products still being written (n21 decimal Rphi matches ours; n24 hitting bad=0/5764800 logged)",
                      "w3": "all_checks_ok=true; dec80 n18/n21/n24 Rphi identical to our dec70 prefixes",
                      "pod_e_root": "no root PHASE70_RESULTS yet at snapshot"},
        "artifacts": [
            "README.md", "submission.json",
            "scripts/audit_lib.py", "scripts/01_ptc_phase70_audit.py",
            "scripts/02_audit_w1_outputs.py", "scripts/03_peer_poll.py", "scripts/04_final_report.py",
            "outputs/ptc_phase70_audit.json", "outputs/ptc_phase70_w1_audit.json",
            "outputs/ptc_phase70_peer_poll.json", "outputs/ptc_phase70_report.json",
            "outputs/ptc_phase70_report.txt", "outputs/01_audit.log", "outputs/02_w1_audit.log",
            "outputs/03_peer_poll.log", "outputs/04_final_report.log",
        ],
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    (OUT / "ptc_phase70_report.json").write_text(json.dumps(report, indent=1))

    L = []
    L.append("c7-e-w5 Phase 70 independent PTC audit - VERDICT: %s" % report["verdict"])
    L.append("=" * 78)
    L.append("Factors (exact rank / exhaustive hitting / MITM D / Decimal70 metrics):")
    for nm, r in fsum.items():
        L.append("  %-12s n=%2d rank=%d piv=%s RREF=%s D=%d splits=%s bad=%d/%d valid=%s Rphi=%s" % (
            nm, r["n"], r["rank"], r["pivots"], r["K_is_RREF"], r["D"], r["D_splits"],
            r["hitting_bad"], r["hitting_nonzero_total"], r["D_valid"], r["R_phi_dec70"]))
        L.append("      R2=%s" % r["R2_dec70"])
        L.append("      R_J=%s  R_full=%s" % (r["R_J_dec70"], r["R_full_dec70"]))
        L.append("      Rphi_dec70... claims_all_agree=%s" % r["claims_all_agree"])
    L.append("")
    L.append("Products (contiguous block diag):")
    for nm, r in psum.items():
        L.append("  %-4s n=%2d rank=%d piv=%s RREF=%s D=%d splits=%s cart=%d D_eq_cart=%s bad=%d/%d" % (
            nm, r["n"], r["rank"], r["pivots"], r["K_is_RREF"], r["D"], r["D_splits"],
            r["D_cartesian_size"], r["D_equals_cartesian"], r["hitting_bad"], r["hitting_nonzero_total"]))
        L.append("       Rphi_dec70=%s" % r["R_phi_dec70"])
        L.append("       R2_dec70=%s" % r["R2_dec70"])
        L.append("       R_J_dec70=%s" % r["R_J_dec70"])
        L.append("       R_full_dec70=%s" % r["R_full_dec70"])
        L.append("       HminusL=%s Ea=%s target=%s Z=%s Cfull=%s" % (
            r["HminusL_dec70"], r["Ea_dec70"], r["target_dec70"], r["Z_dec70"], r["C_full_dec70"]))
        L.append("       claims_all_agree=%s additivity=%s (max|res|=%s) levelwise=%s" % (
            r["claims_all_agree"], r["additivity_all_agree"],
            r["additivity_max_abs_residual_dec70"], r["levelwise_all_agree"]))
    L.append("")
    L.append("Record comparison (incumbents reconstructed from Phase 68 w1 factors; Decimal70):")
    for nm, r in rc_tab.items():
        L.append("  %s incumbent (%s): Rphi=%s (float %s, brief %s)" % (
            nm, r["incumbent_construction"], r["incumbent_dec70_R_phi"], r["incumbent_float_R_phi"],
            r["incumbent_brief_R_phi"]))
        L.append("     new Rphi_dec70=%s (float %s)" % (r["new_dec70_R_phi"], r["new_float_R_phi"]))
        L.append("     improvement old-new=%s (brief implied %s) agree=%s NEW_RECORD=%s" % (
            r["R_phi_improvement_dec70"], r["brief_implied_improvement"],
            r["improvement_agree_with_brief"], r["new_strictly_better_R_phi"]))
        for k, mv in r["metrics"].items():
            L.append("       %-7s old=%s new=%s delta(new-old)=%s better=%s" % (
                k, mv["incumbent_dec70"], mv["new_dec70"],
                mv["delta_new_minus_old_dec70"], mv["new_is_better"]))
    L.append("")
    L.append("w1 reported records audit (%s):" % w1["source"])
    for nm, r in w1sum.items():
        L.append("  %s: rank=%d piv=%s D=%d splits=%s bad=%d/%d w1_Rphi=%s our_dec70=%s maxdiff=%s %s" % (
            nm, r["rank"], r["pivots"], r["D"], r["D_splits"], r["hitting_bad"],
            r["hitting_nonzero_total"], r["w1_claimed_R_phi"], r["our_dec70_R_phi"],
            r["max_abs_diff_vs_w1_claims"], r["verdict"]))
    L.append("")
    L.append("Honest tradeoffs:")
    for k, v in report["honest_tradeoffs"].items():
        L.append("  - %s: %s" % (k, v))
    L.append("Verdicts: " + json.dumps(verdicts))
    L.append("Overall: %s" % report["verdict"])
    txt = "\n".join(L) + "\n"
    (OUT / "ptc_phase70_report.txt").write_text(txt)
    print(txt)
    return 0 if overall else 1


if __name__ == "__main__":
    raise SystemExit(build())
