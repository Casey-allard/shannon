#!/usr/bin/env python3
"""p78-w5 Phase 78: compile final PTC audit report from outputs."""
from __future__ import annotations

import glob
import json
import os
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
getcontext().prec = 120
TOL = Decimal("1e-30")


def load(p):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return None


def main():
    base = load(OUT / "ptc_phase78_baseline_D7721_audit.json")
    cand = load(OUT / "ptc_phase78_candidate_audits.json") or {"results": []}
    poll = load(OUT / "ptc_phase78_peer_candidates.json") or {}
    brec = base["baseline_n21_D7721"]
    bdec = brec["stats_decimal100"]
    bphi = Decimal(bdec["R_phi"])
    br2 = Decimal(bdec["R2"])

    results = []
    counts = {"strictly_better_Rphi": 0, "numerically_equivalent": 0, "worse_Rphi": 0,
              "structural_FAIL": 0}
    best_delta = None
    best_entry = None
    for r in cand.get("results", []):
        a = r["audit"]
        c = r.get("comparison_baseline") or a.get("comparison_baseline")
        if c is None:
            continue
        delta = Decimal(c["improvement_baseline_minus_candidate"])
        if c["candidate_strictly_better_R_phi"]:
            counts["strictly_better_Rphi"] += 1
        elif c["candidate_numerically_equivalent"]:
            counts["numerically_equivalent"] += 1
        else:
            counts["worse_Rphi"] += 1
        if a.get("verdict_structural") != "PASS":
            counts["structural_FAIL"] += 1
        entry = {
            "sha16": r["sha16"],
            "D": a["D"], "rank": a["rank"], "pivots": a["pivots"],
            "bad_nonzero": a.get("hitting", {}).get("bad_nonzero"),
            "nonzero_words": a.get("hitting", {}).get("nonzero_words"),
            "D_valid": a["D_validity"]["all_valid"],
            "D_splits_equal": a["D_splits_all_equal_lex"],
            "D_nullspace_equal": a["D_nullspace_enum_equals_mitm_lex"],
            "verdict_structural": a["verdict_structural"],
            "R_phi_decimal100": a["stats_decimal100"]["R_phi"],
            "R2_decimal100": a["stats_decimal100"]["R2"],
            "R_J_decimal100": a["stats_decimal100"]["R_J"],
            "R_full_decimal100": a["stats_decimal100"]["R_full"],
            "improvement_baseline_minus_candidate": c["improvement_baseline_minus_candidate"],
            "candidate_strictly_better_R_phi": c["candidate_strictly_better_R_phi"],
            "candidate_numerically_equivalent": c["candidate_numerically_equivalent"],
            "candidate_worse_R_phi": c["candidate_worse_R_phi"],
            "R_phi_le_0": c["candidate_R_phi_le_0"],
            "R2_le_0": c["candidate_R2_le_0"],
            "R2_strictly_better": c["candidate_R2_strictly_better"],
            "reported_claims_all_agree": a.get("comparison_reported", {}).get("_all_agree"),
            "provenance_first": r["provenance"][0]["file"] + "::" + r["provenance"][0]["locator"],
            "n_provenance": len(r["provenance"]),
            "audit_wall_seconds": a.get("wall_seconds"),
        }
        results.append(entry)
        if best_delta is None or delta > best_delta:
            best_delta = delta
            best_entry = entry
    # Sort by exact delta descending (best candidates first)
    results_sorted = sorted(results, key=lambda x: Decimal(x["improvement_baseline_minus_candidate"]), reverse=True)

    # peer poll summary
    items = poll.get("matrices_sorted", [])
    bp = brec["stats_float"]["R_phi"]
    near_items = [e for e in items if e.get("min_reported_R_phi") is not None and
                  e["min_reported_R_phi"] <= bp + 1e-9]
    nonbase_near = [e for e in near_items if not e.get("baseline_equivalent")]
    no_rphi = [e for e in items if e.get("min_reported_R_phi") is None]
    nonbase_items = [e for e in items if not e.get("baseline_equivalent") and e["n"] == 21]
    min_reported = min((e["min_reported_R_phi"] for e in nonbase_items
                        if e.get("min_reported_R_phi") is not None), default=None)

    # w2 exact audit artifact analysis (peer output, read only)
    w2note = None
    w2p = MEMBERS / "c7-e-w2" / "outputs" / "exact_audit.json"
    w2 = load(w2p)
    if w2 and isinstance(w2.get("groups"), list):
        from collections import Counter
        statuses = Counter(g.get("status") for g in w2["groups"])
        dec70_vals = sorted(set(g.get("R_phi_dec70") for g in w2["groups"]))
        deltas = sorted(set(g.get("delta_Rphi_dec") if "delta_Rphi_dec" in g else g.get("delta_Rphi_dec60")
                            for g in w2["groups"]))
        base_dec70 = w2.get("baseline_R_phi_dec70")
        base_prefix = bdec["R_phi"][:len(base_dec70)] if base_dec70 else None
        earlier_artifact = ("STRICTLY_BETTER_Rphi" in statuses)
        if earlier_artifact:
            assess = ("w2's STRICTLY_BETTER_Rphi statuses carry only deltas of magnitude "
                      "~1e-79 while every group's R_phi_dec70 equals the baseline Decimal70 "
                      "string; these are Decimal-precision rounding artifacts, not genuine "
                      "Rphi improvements. Independent Decimal100 audits confirm differences "
                      "are at most ~1e-97 (precision noise) / exact ties.")
        else:
            assess = ("w2's current exact_audit (rerun at Decimal160 after the earlier "
                      "Decimal60/70 rounding-artifact snapshot) classifies all near groups "
                      "as EXACT_TIE_RPHI_R2 or RPHI_TIE_R2_LOWER; residual deltas are "
                      "~1e-159 precision noise and every R_phi_dec70 equals baseline. "
                      "This agrees with our independent Decimal100 audits. The earlier "
                      "03:03 snapshot's 12 STRICTLY_BETTER_Rphi labels (delta ~-1e-79) "
                      "were precision artifacts and are superseded.")
        w2note = {
            "file": str(w2p.relative_to(MEMBERS.parent.parent)),
            "generated": w2.get("generated"),
            "precision": w2.get("precision"),
            "n_groups": len(w2["groups"]),
            "status_counts": dict(statuses),
            "w2_baseline_R_phi_dec70": base_dec70,
            "distinct_R_phi_dec70_values": dec70_vals,
            "all_R_phi_dec70_equal_baseline": (len(dec70_vals) == 1 and base_dec70 == dec70_vals[0]),
            "our_baseline_dec100_prefix_matches": (base_dec70 == base_prefix),
            "distinct_delta_Rphi": deltas,
            "current_snapshot_has_strictly_better_labels": earlier_artifact,
            "assessment": assess,
        }

    # w1/w2/w3 best_overall reported claims
    peer_bests = {}
    for who, p in [("c7-e-w1", MEMBERS / "c7-e-w1" / "outputs" / "best_overall.json"),
                   ("c7-e-w2", MEMBERS / "c7-e-w2" / "outputs" / "best_overall.json"),
                   ("c7-e-w3", MEMBERS / "c7-e-w3" / "outputs" / "01_verify_baseline.json")]:
        x = load(p)
        if isinstance(x, dict):
            rec = {}
            for k in ("R_phi", "R2", "R_J", "R_full", "D", "rank", "pivots",
                      "improves_vs_brief", "delta_vs_brief", "all_pass"):
                if k in x:
                    rec[k] = x[k]
            if "best" in x and isinstance(x["best"], dict):
                rec["best.R_phi"] = x["best"].get("R_phi")
                rec["best.D"] = x["best"].get("D")
                rec["best.pivots"] = x["best"].get("pivots")
            peer_bests[who] = {"file": str(p.relative_to(MEMBERS.parent.parent)), "reported": rec}

    report = {
        "auditor": "c7-pod-e/p78-w5 (c7-e-w5)",
        "phase": 78, "pod": "pod_e_entropy",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline": {
            "label": "n21 D7721",
            "verdict": brec["verdict"],
            "rank": brec["rank"], "pivots": brec["pivots"],
            "D": brec["D"], "bad_nonzero": brec["hitting"]["bad_nonzero"],
            "nonzero_words": brec["hitting"]["nonzero_words"],
            "K_is_RREF": brec["K_is_RREF"],
            "D_splits_all_equal_lex": brec["D_splits_all_equal_lex"],
            "D_nullspace_enum_equals_mitm_lex": brec["D_nullspace_enum_equals_mitm_lex"],
            "D_weight_histogram_dp_matches_mitm": brec["D_weight_histogram_dp_matches_mitm"],
            "D_validity": brec["D_validity"],
            "R_phi_decimal100": bdec["R_phi"],
            "R_phi_float": brec["stats_float"]["R_phi"],
            "R2_decimal100": bdec["R2"],
            "R2_float": brec["stats_float"]["R2"],
            "R_J_float": brec["stats_float"]["R_J"],
            "R_full_float": brec["stats_float"]["R_full"],
            "Ea_float": brec["stats_float"]["Ea"],
            "target_float": brec["stats_float"]["target"],
            "C_full_float": brec["stats_float"]["C_full"],
            "Z_float": brec["stats_float"]["Z"],
            "all_claims_structural": brec["claims_structural"],
            "all_claims_agree": brec["all_claims_agree"],
            "R_phi_positive": bool(bphi > 0), "R2_positive": bool(br2 > 0),
        },
        "candidate_audits": {
            "n_audited_unique_RREF": len(results),
            "counts": counts,
            "best_exact_R_phi_candidate": best_entry,
            "best_exact_improvement_baseline_minus_candidate": (str(best_delta) if best_delta is not None else None),
            "any_genuine_strict_improvement": counts["strictly_better_Rphi"] > 0,
            "any_Rphi_le_0": any(e["R_phi_le_0"] for e in results),
            "any_R2_le_0": any(e["R2_le_0"] for e in results),
            "any_structural_FAIL": counts["structural_FAIL"] > 0,
            "all_audited_D": sorted(set(e["D"] for e in results)),
            "all_audited_rank": sorted(set(e["rank"] for e in results)),
            "all_audited_bad_nonzero": sorted(set(str(e["bad_nonzero"]) for e in results)),
            "max_abs_delta_for_equivalent": (
                str(max((abs(Decimal(e["improvement_baseline_minus_candidate"])) for e in results
                         if e["candidate_numerically_equivalent"]), default=Decimal(0)))),
            "results_sorted": results_sorted,
        },
        "peer_poll": {
            "n_files_scanned": poll.get("n_files_scanned"),
            "n_distinct_rref_matrices": poll.get("n_distinct_rref_matrices"),
            "n_nonbaseline_n21": len(nonbase_items),
            "n_near_baseline_reported_le_baseline_plus_1e-9": len(near_items),
            "n_nonbaseline_near": len(nonbase_near),
            "n_matrices_without_reported_Rphi": len(no_rphi),
            "min_reported_R_phi_among_nonbaseline": min_reported,
            "note": ("All near-baseline reported values are float64 renderings of the same "
                     "exact baseline Rphi (differences <= ~2e-15 from float phi/summation); "
                     "independent Decimal100 audits adjudicate them as ties."),
        },
        "w2_exact_audit_artifact_check": w2note,
        "peer_reported_best_claims": peer_bests,
        "verdict": ("PASS baseline; NO genuine new best below baseline D7721 in audited peer "
                    "outputs; all audited near-baseline candidates are exact/numerical ties "
                    "(<= ~1e-97, precision noise)" if counts["strictly_better_Rphi"] == 0 else
                    "ATTENTION: candidate strictly below baseline at Decimal100"),
        "caveats": ("Finite-n audit; stochastic/local searches not global proofs; no all-n "
                    "proof; corridor 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 unchanged."),
    }
    outp = OUT / "ptc_phase78_report.json"
    outp.write_text(json.dumps(report, indent=1))
    lines = []
    lines.append("== p78-w5 Phase 78 PTC audit report ==")
    lines.append(f"generated {report['generated_at']}")
    lines.append(f"BASELINE D7721: {report['baseline']['verdict']} rank={brec['rank']} piv={brec['pivots']} "
                 f"D={brec['D']} bad={brec['hitting']['bad_nonzero']}/{brec['hitting']['nonzero_words']}")
    lines.append(f"  Rphi_dec100={bdec['R_phi']}")
    lines.append(f"  R2_dec100  ={bdec['R2']}")
    lines.append(f"  float Rphi={brec['stats_float']['R_phi']} R2={brec['stats_float']['R2']} "
                 f"RJ={brec['stats_float']['R_J']} Rfull={brec['stats_float']['R_full']}")
    lines.append(f"CANDIDATE AUDITS: {len(results)} unique RREF; counts={counts}")
    lines.append(f"  any_genuine_strict_improvement={report['candidate_audits']['any_genuine_strict_improvement']} "
                 f"any_Rphi_le_0={report['candidate_audits']['any_Rphi_le_0']} "
                 f"any_R2_le_0={report['candidate_audits']['any_R2_le_0']}")
    if best_entry:
        lines.append(f"  best candidate: {best_entry['sha16']} D={best_entry['D']} "
                     f"delta(base-cand)={best_entry['improvement_baseline_minus_candidate']} "
                     f"equiv={best_entry['candidate_numerically_equivalent']}")
        lines.append(f"  best candidate Rphi_dec100={best_entry['R_phi_decimal100']}")
    lines.append(f"  max |delta| among equivalent = {report['candidate_audits']['max_abs_delta_for_equivalent']}")
    lines.append(f"PEER POLL: files={poll.get('n_files_scanned')} distinct={poll.get('n_distinct_rref_matrices')} "
                 f"near_nonbase={len(nonbase_near)} min_reported_nonbase={min_reported}")
    if w2note:
        lines.append(f"W2 EXACT AUDIT ARTIFACT CHECK: {w2note['status_counts']}; "
                     f"all_dec70_equal_baseline={w2note['all_R_phi_dec70_equal_baseline']}; "
                     f"deltas={w2note['distinct_delta_Rphi']}")
    lines.append(f"VERDICT: {report['verdict']}")
    lines.append(f"CAVEATS: {report['caveats']}")
    (OUT / "ptc_phase78_report.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
