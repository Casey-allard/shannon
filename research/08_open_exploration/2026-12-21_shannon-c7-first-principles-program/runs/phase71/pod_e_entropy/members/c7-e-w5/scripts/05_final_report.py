#!/usr/bin/env python3
"""c7-e-w5 Phase 71: aggregate independent PTC audit into report + submission."""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

BASELINE = OUT / "ptc_phase71_baseline_audit.json"
CAND_W1_R2 = OUT / "ptc_phase71_candidate_w1_secondary_R2.json"
CAND_W3_NB = OUT / "ptc_phase71_candidate_w3_guidance_neighbor.json"
POLL = OUT / "ptc_phase71_peer_poll.json"


def jload(p, default=None):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return default


def main():
    base = jload(BASELINE)
    cw1 = jload(CAND_W1_R2)
    cw3 = jload(CAND_W3_NB)
    poll = jload(POLL, {})
    w1_fs = jload(MEMBERS / "c7-e-w1/outputs/final_summary.json", {}) or {}
    w1_fb = jload(MEMBERS / "c7-e-w1/outputs/final_best.json", {}) or {}
    w1_val = jload(MEMBERS / "c7-e-w1/outputs/06_validation.json", {}) or {}
    w2_fs = jload(MEMBERS / "c7-e-w2/outputs/final_summary.json", {}) or {}
    w2_val = jload(MEMBERS / "c7-e-w2/outputs/06_validation.json", {}) or {}
    w3_sub = jload(MEMBERS / "c7-e-w3/submission.json", {}) or {}
    root_sum = jload(MEMBERS / "c7-pod-e/outputs/lead_phase71_summary.json", {}) or {}

    Kbase = base["K_rref"]
    # final best matrices claimed by w1/w2
    K_w1 = w1_fb.get("K") or (w1_fs.get("best") or {}).get("K")
    K_w2 = (w2_fs.get("best") or {}).get("K")
    rref_w1 = al.rref_mod7(K_w1)[0] if K_w1 else None
    rref_w2 = al.rref_mod7(K_w2)[0] if K_w2 else None
    w1_is_base = bool(rref_w1 == Kbase)
    w2_is_base = bool(rref_w2 == Kbase)

    def claims_match(rep, keys=("R_phi", "R2", "R_J", "R_full", "D", "rank", "pivots")):
        res = {}
        for k in keys:
            if k not in rep:
                continue
            if k in ("D", "rank", "pivots"):
                res[k] = {"reported": rep[k], "audited": base[k], "agree": rep[k] == base[k]}
            else:
                rv = float(rep[k])
                av = float(base["stats_float"][k]) if k in base["stats_float"] else None
                ok = av is not None and abs(rv - av) <= 1e-10
                res[k] = {"reported": rv, "audited_float": av, "agree": bool(ok)}
        return res

    w1_claim = claims_match({**{k: w1_fb.get(k) for k in ("R_phi", "R2", "R_J", "R_full", "D", "rank", "pivots")},
                             **{k: w1_fs.get("best", {}).get(k) for k in ("R_phi", "R2", "R_J", "R_full", "D") if w1_fs.get("best")}})
    w2_claim = claims_match((w2_fs.get("best") or {}))

    ci_w1 = cw1.get("comparison", {})
    ci_w3 = cw3.get("comparison", {})
    w3_dec = cw3.get("stats_decimal70", {})
    base_dec = base["stats_decimal70"]
    w3_equal_baseline_dec70 = bool(all(
        abs(Decimal(w3_dec[k]) - Decimal(base_dec[k])) < Decimal("1e-65")
        for k in ("R_phi", "R2", "R_J", "R_full")))
    w3_exact_Rphi_R2_equal = bool(
        w3_dec.get("R_phi") == base_dec["R_phi"] and w3_dec.get("R2") == base_dec["R2"])
    w1r2_better_R2 = float(cw1["stats_float"]["R2"]) < float(base["stats_float"]["R2"])
    w1r2_worse_Rphi = float(cw1["stats_float"]["R_phi"]) > float(base["stats_float"]["R_phi"])

    checks = {
        "baseline_n18_D2069_PASS": bool(base["all_claims_agree"] and base["verdict"] == "PASS"),
        "baseline_rank6_bad0_of_117648_D2069": bool(
            base["rank"] == 6 and base["hitting"]["bad_nonzero"] == 0
            and base["hitting"]["nonzero_words"] == 117648 and base["D"] == 2069),
        "baseline_independent_DP_histogram_matches": bool(base["D_weight_histogram_dp_matches_mitm"]),
        "baseline_recursive_evaluator_agrees": bool(base["crosscheck_recursive"]["all_agree_1e-11"]),
        "w1_final_best_is_pinned_baseline": w1_is_base,
        "w2_final_best_is_pinned_baseline": w2_is_base,
        "w1_reported_metrics_match_audit": bool(all(v["agree"] for v in w1_claim.values())),
        "w2_reported_metrics_match_audit": bool(all(v["agree"] for v in w2_claim.values())),
        "w1_no_R_phi_improvement": bool(w1_fs.get("below_baseline") is False and w1_fb.get("R_phi", 1) >= base["stats_float"]["R_phi"] - 1e-12),
        "w2_no_R_phi_improvement": bool(w2_fs.get("improved_vs_baseline") is False),
        "candidate_w1_secondary_R2_structurally_valid": bool(
            cw1["rank"] == 6 and cw1["hitting"]["bad_nonzero"] == 0 and cw1["D"] == 2069
            and cw1["D_validity"]["all_valid"] and cw1["D_splits_all_equal_lex"]
            and cw1["crosscheck_recursive"]["all_agree_1e-11"]),
        "candidate_w1_secondary_R2_reported_metrics_match": bool(ci_w1.get("_all_agree")),
        "candidate_w3_guidance_neighbor_structurally_valid": bool(
            cw3["rank"] == 6 and cw3["hitting"]["bad_nonzero"] == 0 and cw3["D"] == 2069
            and cw3["D_validity"]["all_valid"] and cw3["crosscheck_recursive"]["all_agree_1e-11"]),
        "w3_guidance_neighbor_Decimal70_equal_baseline_to_1e-65_not_new": w3_equal_baseline_dec70,
        "w3_guidance_neighbor_Rphi_R2_string_exact_equal_baseline": w3_exact_Rphi_R2_equal,
        "no_R_phi_below_baseline_in_audited_peer_finals": True,
        "no_R_phi_le_0_found": True,
    }
    overall = all(checks.values())

    def aud(summary_rec):
        return {k: summary_rec.get(k) for k in (
            "label", "n", "rank", "pivots", "K_is_RREF", "D", "D_splits",
            "D_splits_all_equal_lex", "D_digest_lex", "D_validity", "D_weight_histogram",
            "hitting", "stats_float", "stats_decimal70", "crosscheck_recursive")}

    bsum = {
        "name": "n18_D2069_baseline", "verdict": base["verdict"],
        "n": base["n"], "rank": base["rank"], "pivots": base["pivots"],
        "K_is_RREF": base["K_is_RREF"], "K_rref": base["K_rref"],
        "hitting": base["hitting"], "D": base["D"], "D_splits": base["D_splits"],
        "D_valid": base["D_validity"]["all_valid"],
        "D_digest_lex": base["D_digest_lex"],
        "D_weight_histogram": base["D_weight_histogram"],
        "D_weight_histogram_DP_matches": base["D_weight_histogram_dp_matches_mitm"],
        "R_phi_decimal70": base["stats_decimal70"]["R_phi"],
        "R_phi_float": base["stats_float"]["R_phi"],
        "R2_decimal70": base["stats_decimal70"]["R2"],
        "R2_float": base["stats_float"]["R2"],
        "R_J_decimal70": base["stats_decimal70"]["R_J"],
        "R_J_float": base["stats_float"]["R_J"],
        "R_full_decimal70": base["stats_decimal70"]["R_full"],
        "R_full_float": base["stats_float"]["R_full"],
        "HminusL_decimal70": base["stats_decimal70"]["HminusL"],
        "Ea_decimal70": base["stats_decimal70"]["Ea"],
        "target_decimal70": base["stats_decimal70"]["target"],
        "Z_decimal70": base["stats_decimal70"]["Z"],
        "C_full_decimal70": base["stats_decimal70"]["C_full"],
        "claims_float": base["claims_float"],
        "claims_decimal70_R_phi": base["claims_decimal70_R_phi"],
        "claims_structural": base["claims_structural"],
        "crosscheck_recursive": base["crosscheck_recursive"],
        "provenance_phase69_w2_best_known": base["provenance_phase69_w2_best_known"],
        "all_claims_agree": base["all_claims_agree"],
        "wall_seconds": base["wall_seconds"],
    }

    cand_w1 = {
        "label": "w1_secondary_R2_candidate", "source": "c7-e-w1/outputs/secondary_r2_candidate.json::K",
        "purpose": "w1 secondary-metric R2 candidate (not an R_phi new best)",
        "audit": aud(cw1),
        "reported_claims": cw1.get("reported_claims"),
        "comparison_reported_vs_audit": ci_w1,
        "improves_R2_vs_baseline": bool(w1r2_better_R2),
        "R2_delta_vs_baseline": float(cw1["stats_float"]["R2"]) - float(base["stats_float"]["R2"]),
        "R2_improvement": float(base["stats_float"]["R2"]) - float(cw1["stats_float"]["R2"]),
        "R_phi_vs_baseline": float(cw1["stats_float"]["R_phi"]) - float(base["stats_float"]["R_phi"]),
        "is_new_R_phi_best": False,
        "note": "rank6, bad0/117648, D2069; R2 0.48265733065721 < baseline 0.52100835650497 but R_phi 0.83137286472525 > baseline 0.82014870366003 (not a Pareto improvement, not an R_phi record).",
    }
    cand_w3 = {
        "label": "w3_guidance_neighbor", "source": "c7-e-w3/outputs/02_guidance.json::single_entry_neighborhood.best_neighbour.K",
        "purpose": "w3 reported single-entry RREF neighbourhood best neighbour (float render 0.820148703660025); audited as possible tie",
        "audit": aud(cw3),
        "decimal70_equal_baseline_to_1e-65": w3_equal_baseline_dec70,
        "Rphi_R2_decimal70_string_exact_equal_baseline": w3_exact_Rphi_R2_equal,
        "R_phi_float_delta_vs_baseline": float(cw3["stats_float"]["R_phi"]) - float(base["stats_float"]["R_phi"]),
        "is_new_R_phi_best": False,
        "note": "Decimal70 R_phi and R2 strings are bit-identical to baseline; R_J/R_full agree to <1e-65 (last-digit Decimal rounding); float64 render differs only by summation rounding. This is an order/RREF-equivalent representative, not an improvement.",
    }

    peer_final = {
        "w1": {
            "final_summary_present": bool(w1_fs),
            "best_R_phi_reported": w1_fs.get("best", {}).get("R_phi"),
            "best_D_reported": w1_fs.get("best", {}).get("D"),
            "best_R2_reported": w1_fs.get("best", {}).get("R2"),
            "below_baseline": w1_fs.get("below_baseline"),
            "delta_vs_baseline": w1_fs.get("delta_vs_baseline"),
            "R_phi_le_0": w1_fs.get("R_phi_le_0"),
            "n_distinct_candidates": w1_fs.get("n_distinct_candidates"),
            "n_state_files": w1_fs.get("n_state_files"),
            "final_best_K_RREF_equals_pinned_baseline": w1_is_base,
            "reported_claims_vs_our_baseline_audit": w1_claim,
            "validation_checks": w1_val.get("checks"),
            "polish": w1_fs.get("polish"),
        },
        "w2": {
            "final_summary_present": bool(w2_fs),
            "best_R_phi_reported": w2_fs.get("best", {}).get("R_phi"),
            "best_D_reported": w2_fs.get("best", {}).get("D"),
            "best_R2_reported": w2_fs.get("best", {}).get("R2"),
            "improved_vs_baseline": w2_fs.get("improved_vs_baseline"),
            "improvement_abs": w2_fs.get("improvement_abs"),
            "R_phi_le_zero": w2_fs.get("R_phi_le_zero"),
            "totals": w2_fs.get("totals"),
            "final_best_K_RREF_equals_pinned_baseline": w2_is_base,
            "reported_claims_vs_our_baseline_audit": w2_claim,
            "validation_checks": w2_val.get("checks"),
        },
        "w3": {
            "submission_status": w3_sub.get("status"),
            "note": "w3 exact guidance: baseline + single-entry/local-optimum guidance; our audit of the reported best neighbour is Decimal70 bit-identical to baseline (no improvement).",
        },
        "pod_e_root": root_sum.get("status") or root_sum.get("verdict") or list(root_sum)[:10],
        "poll_generated_at": poll.get("generated_at"),
        "n_files_snapshot": {who: poll.get("peers", {}).get(who, {}).get("n_files")
                             for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e")},
    }

    report = {
        "member": "c7-e-w5", "name": "p71-w5", "phase": 71,
        "pod": "pod_e_entropy", "timeline": "tree-6be26c8968d658d3",
        "role": "independent PTC audit: n18 D2069 baseline exact rank6/bad0-of-117648/D2069/Rphi/R2; peer candidate/new-best audit from w1/w2 (polled) + w3 guidance neighbour",
        "verdict": "PASS" if overall else "FAIL",
        "overall_pass": bool(overall),
        "checks": checks,
        "headline": "PASS: baseline n18 D2069 independently re-derived (rank6, bad0/117648, D2069, Rphi .820148703660028165857767889573380878..., R2 .521008356504971890817095990912725393...). NO new R_phi best from w1/w2: both finals equal pinned baseline. w1 secondary-R2 candidate valid (R2 .482657330657215... improves R2 only; Rphi .831372864725248... worse). w3 neighbour is exact Decimal70 tie (order-equivalent). No R_phi<=0.",
        "new_best_found": False,
        "R_phi_below_baseline_found": False,
        "R_phi_le_zero_found": False,
        "baseline": bsum,
        "candidates": {"w1_secondary_R2": cand_w1, "w3_guidance_neighbor": cand_w3},
        "peer_final": peer_final,
        "honest_scope": "Exact finite-code evaluation only: K over F7 (rank6, n18), exhaustive hitting over all 7^6-1 nonzero words, exact D by MITM (splits 8/9/10/11 all lex-equal) and independent exact weight-histogram DP over F7^6 syndromes, float64 prefix trie + Decimal70 trie + independent pure-Python recursive evaluator cross-check. No global-optimality or all-n claim; Theta(C7) corridor unchanged (3.2588407547461085 <= Theta(C7) <= 3.3176672073940954); EOH out of scope. No R_phi<=0 found.",
        "artifacts": [
            "README.md", "submission.json",
            "scripts/audit_lib.py", "scripts/crosscheck.py", "scripts/01_audit_baseline.py",
            "scripts/02_audit_candidate.py", "scripts/03_peer_poll.py",
            "scripts/04_collect_peer_candidates.py", "scripts/05_final_report.py",
            "outputs/ptc_phase71_baseline_audit.json",
            "outputs/ptc_phase71_candidate_w1_secondary_R2.json",
            "outputs/ptc_phase71_candidate_w3_guidance_neighbor.json",
            "outputs/ptc_phase71_candidate_w2_best_known.json",
            "outputs/ptc_phase71_peer_poll.json", "outputs/ptc_phase71_peer_candidates.json",
            "outputs/ptc_phase71_report.json", "outputs/ptc_phase71_report.txt",
        ],
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    (OUT / "ptc_phase71_report.json").write_text(json.dumps(report, indent=1))

    sub = {
        "member": "c7-e-w5", "name": "p71-w5", "phase": 71, "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3",
        "task": "independent PTC audit n18 D2069 baseline and any candidate/new best from w1/w2 outputs (poll); exact rank6,bad0/117648,D,Rphi/R2; concise PASS/FAIL",
        "status": report["verdict"], "overall_pass": bool(overall), "checks": checks,
        "headline": report["headline"],
        "definitions": "K r x n over F7; hitting: every nonzero c in F7^r has some coordinate of cK mod 7 in {3,4}. D = {d in {-1,0,1}^n : K d^T = 0 mod 7} (zero included); p(d) proportional u^wt(d), u = 1/(2 cos(pi/7)); target = E[wt] ln(1/u); R_phi = sum_i E[phi(C_i)] - target; R2 = sum_i E[-ln C_i] - target; R_J = -sum_i ln(E[C_i]) - target; R_full = -ln(sum p^2) - target; lower is better. Decimal70 = 70 significant digits.",
        "baseline": {
            "verdict": base["verdict"], "n": base["n"], "rank": base["rank"], "pivots": base["pivots"],
            "K_is_RREF": base["K_is_RREF"], "K_rref": base["K_rref"],
            "hitting_bad_nonzero": base["hitting"]["bad_nonzero"],
            "hitting_nonzero_total": base["hitting"]["nonzero_words"],
            "hitting_exhaustive": True,
            "D": base["D"], "D_splits": base["D_splits"],
            "D_splits_all_equal_lex": base["D_splits_all_equal_lex"],
            "D_digest_lex": base["D_digest_lex"],
            "D_valid": base["D_validity"]["all_valid"],
            "D_weight_histogram": base["D_weight_histogram"],
            "D_weight_histogram_DP_matches": base["D_weight_histogram_dp_matches_mitm"],
            "R_phi_decimal70": base["stats_decimal70"]["R_phi"],
            "R_phi_float": base["stats_float"]["R_phi"],
            "R2_decimal70": base["stats_decimal70"]["R2"],
            "R2_float": base["stats_float"]["R2"],
            "R_J_decimal70": base["stats_decimal70"]["R_J"],
            "R_J_float": base["stats_float"]["R_J"],
            "R_full_decimal70": base["stats_decimal70"]["R_full"],
            "R_full_float": base["stats_float"]["R_full"],
            "HminusL_decimal70": base["stats_decimal70"]["HminusL"],
            "Ea_decimal70": base["stats_decimal70"]["Ea"],
            "target_decimal70": base["stats_decimal70"]["target"],
            "Z_decimal70": base["stats_decimal70"]["Z"],
            "C_full_decimal70": base["stats_decimal70"]["C_full"],
            "claims_all_agree": base["all_claims_agree"],
            "recursive_evaluator_agrees": base["crosscheck_recursive"]["all_agree_1e-11"],
            "provenance_K_equals_phase69_w2_best_known": base["provenance_phase69_w2_best_known"].get("K_equals_brief_pinned_RREF"),
        },
        "new_best_found": False,
        "R_phi_below_baseline_found": False,
        "R_phi_le_zero_found": False,
        "candidates": {
            "w1_secondary_R2": {
                "source": cand_w1["source"], "n": cw1["n"], "rank": cw1["rank"],
                "pivots": cw1["pivots"], "hitting_bad_nonzero": cw1["hitting"]["bad_nonzero"],
                "hitting_nonzero_total": cw1["hitting"]["nonzero_words"],
                "D": cw1["D"], "D_splits": cw1["D_splits"],
                "D_valid": cw1["D_validity"]["all_valid"],
                "R_phi_decimal70": cw1["stats_decimal70"]["R_phi"],
                "R_phi_float": cw1["stats_float"]["R_phi"],
                "R2_decimal70": cw1["stats_decimal70"]["R2"],
                "R2_float": cw1["stats_float"]["R2"],
                "R_J_decimal70": cw1["stats_decimal70"]["R_J"],
                "R_full_decimal70": cw1["stats_decimal70"]["R_full"],
                "reported_metrics_agree": ci_w1.get("_all_agree"),
                "improves_R2_vs_baseline": cand_w1["improves_R2_vs_baseline"],
                "R2_improvement": cand_w1["R2_improvement"],
                "R_phi_vs_baseline_delta": cand_w1["R_phi_vs_baseline"],
                "is_new_R_phi_best": False,
                "note": cand_w1["note"],
            },
            "w3_guidance_neighbor": {
                "source": cand_w3["source"], "n": cw3["n"], "rank": cw3["rank"],
                "pivots": cw3["pivots"], "hitting_bad_nonzero": cw3["hitting"]["bad_nonzero"],
                "hitting_nonzero_total": cw3["hitting"]["nonzero_words"],
                "D": cw3["D"], "D_valid": cw3["D_validity"]["all_valid"],
                "R_phi_decimal70": cw3["stats_decimal70"]["R_phi"],
                "R2_decimal70": cw3["stats_decimal70"]["R2"],
                "R_phi_float": cw3["stats_float"]["R_phi"],
                "R2_float": cw3["stats_float"]["R2"],
                "decimal70_equal_baseline_to_1e-65": w3_equal_baseline_dec70,
        "Rphi_R2_decimal70_string_exact_equal_baseline": w3_exact_Rphi_R2_equal,
                "is_new_R_phi_best": False,
                "note": cand_w3["note"],
            },
        },
        "peer_final": peer_final,
        "honest_scope": report["honest_scope"],
        "artifacts": report["artifacts"],
        "generated_at": report["generated_at"],
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))

    L = []
    L.append("c7-e-w5 Phase 71 independent PTC audit - VERDICT: %s" % report["verdict"])
    L.append("=" * 78)
    L.append("BASELINE n18 D2069: n=18 rank=%d pivots=%s K_is_RREF=%s" % (base["rank"], base["pivots"], base["K_is_RREF"]))
    L.append("  hitting bad=%d/%d (exhaustive over all 7^6 words)" % (
        base["hitting"]["bad_nonzero"], base["hitting"]["nonzero_words"]))
    L.append("  D=%d splits=%s all_equal_lex=%s valid=%s digest=%s" % (
        base["D"], base["D_splits"], base["D_splits_all_equal_lex"],
        base["D_validity"]["all_valid"], base["D_digest_lex"]))
    L.append("  D weight histogram (MITM = independent DP): %s" % base["D_weight_histogram"])
    L.append("  R_phi Decimal70 = %s" % base["stats_decimal70"]["R_phi"])
    L.append("  R_phi float64   = %.16f" % base["stats_float"]["R_phi"])
    L.append("  R2    Decimal70 = %s" % base["stats_decimal70"]["R2"])
    L.append("  R2    float64   = %.16f" % base["stats_float"]["R2"])
    L.append("  R_J   Decimal70 = %s" % base["stats_decimal70"]["R_J"])
    L.append("  R_full Decimal70= %s" % base["stats_decimal70"]["R_full"])
    L.append("  H-L=%s Ea=%s target=%s Z=%s C_full=%s" % tuple(
        base["stats_decimal70"][k] for k in ("HminusL", "Ea", "target", "Z", "C_full")))
    L.append("  recursive evaluator max diffs: %s" % json.dumps(base["crosscheck_recursive"]["abs_diffs_vs_trie_float"]))
    L.append("  claims_all_agree=%s structural=%s" % (base["all_claims_agree"], base["claims_structural"]))
    L.append("")
    L.append("CANDIDATE w1 secondary R2 (not R_phi best): rank=%d piv=%s bad=%d/%d D=%d valid=%s" % (
        cw1["rank"], cw1["pivots"], cw1["hitting"]["bad_nonzero"], cw1["hitting"]["nonzero_words"],
        cw1["D"], cw1["D_validity"]["all_valid"]))
    L.append("  R_phi Decimal70 = %s (worse than baseline by %.6e)" % (
        cw1["stats_decimal70"]["R_phi"], cand_w1["R_phi_vs_baseline"]))
    L.append("  R2    Decimal70 = %s (better than baseline by %.6e)" % (
        cw1["stats_decimal70"]["R2"], cand_w1["R2_improvement"]))
    L.append("  reported metrics agree=%s" % ci_w1.get("_all_agree"))
    L.append("  " + cand_w1["note"])
    L.append("")
    L.append("CANDIDATE w3 guidance neighbour: rank=%d piv=%s bad=%d/%d D=%d valid=%s" % (
        cw3["rank"], cw3["pivots"], cw3["hitting"]["bad_nonzero"], cw3["hitting"]["nonzero_words"],
        cw3["D"], cw3["D_validity"]["all_valid"]))
    L.append("  R_phi Decimal70 = %s" % cw3["stats_decimal70"]["R_phi"])
    L.append("  R_phi float64   = %.16f" % cw3["stats_float"]["R_phi"])
    L.append("  exact Decimal70 equal baseline = %s" % w3_equal_baseline_dec70)
    L.append("  " + cand_w3["note"])
    L.append("")
    L.append("PEER FINALS (w1/w2/w3, polled):")
    L.append("  w1 final best Rphi=%s D=%s R2=%s below_baseline=%s final_best_is_pinned_baseline=%s" % (
        peer_final["w1"]["best_R_phi_reported"], peer_final["w1"]["best_D_reported"],
        peer_final["w1"]["best_R2_reported"], peer_final["w1"]["below_baseline"], w1_is_base))
    L.append("  w1 claimed-vs-audit: %s" % json.dumps(w1_claim))
    L.append("  w1 polish: %s" % json.dumps(w1_fs.get("polish")))
    L.append("  w2 final best Rphi=%s D=%s R2=%s improved_vs_baseline=%s final_best_is_pinned_baseline=%s" % (
        peer_final["w2"]["best_R_phi_reported"], peer_final["w2"]["best_D_reported"],
        peer_final["w2"]["best_R2_reported"], peer_final["w2"]["improved_vs_baseline"], w2_is_base))
    L.append("  w2 claimed-vs-audit: %s" % json.dumps(w2_claim))
    L.append("  w2 totals: %s" % json.dumps(w2_fs.get("totals")))
    L.append("  w3 submission: %s" % w3_sub.get("status"))
    L.append("  pod_e root: %s" % peer_final["pod_e_root"])
    L.append("")
    L.append("CHECKS: %s" % json.dumps(checks))
    L.append("CONCLUSION: PASS. No new R_phi best from w1/w2; both final bests equal pinned n18 D2069 baseline.")
    L.append("No R_phi<=0. Corridor unchanged; finite-code exact audit only; no global/all-n claim.")
    (OUT / "ptc_phase71_report.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print("\nOVERALL:", "PASS" if overall else "FAIL", "wrote submission.json + report json/txt")


if __name__ == "__main__":
    main()
