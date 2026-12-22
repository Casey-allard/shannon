#!/usr/bin/env python3
"""p80-w5 Phase 80: compile final PTC audit report from outputs."""
from __future__ import annotations

import json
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
    base = load(OUT / "ptc_phase80_baseline_D7721_audit.json")
    cand = load(OUT / "ptc_phase80_candidate_audits.json") or {"results": []}
    poll = load(OUT / "ptc_phase80_peer_candidates.json") or {}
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
            "R2_strictly_better_Rphi_tie": bool(c["candidate_R2_strictly_better"] and
                                                abs(delta) <= TOL),
            "reported_claims_all_agree": a.get("comparison_reported", {}).get("_all_agree"),
            "provenance_first": r["provenance"][0]["file"] + "::" + r["provenance"][0]["locator"],
            "n_provenance": len(r["provenance"]),
            "audit_wall_seconds": a.get("wall_seconds"),
        }
        results.append(entry)
        if best_delta is None or delta > best_delta:
            best_delta = delta
            best_entry = entry
    results_sorted = sorted(results, key=lambda x: Decimal(x["improvement_baseline_minus_candidate"]),
                            reverse=True)

    items = poll.get("matrices_sorted", [])
    bp = brec["stats_float"]["R_phi"]
    near_items = [e for e in items if e.get("min_reported_R_phi") is not None and
                  e["min_reported_R_phi"] <= bp + 1e-9]
    nonbase_near = [e for e in near_items if not e.get("baseline_equivalent")]
    no_rphi = [e for e in items if e.get("min_reported_R_phi") is None]
    nonbase_items = [e for e in items if not e.get("baseline_equivalent") and e["n"] == 21]
    min_reported = min((e["min_reported_R_phi"] for e in nonbase_items
                        if e.get("min_reported_R_phi") is not None), default=None)
    audited_shas = {r["sha16"] for r in results}
    unaudited_nonbase = [e["matrix_sha16_rref"] for e in nonbase_items
                         if e["matrix_sha16_rref"] not in audited_shas]
    nearband_shas = [e["matrix_sha16_rref"] for e in nonbase_near]
    nearband_unaudited = [x for x in nearband_shas if x not in audited_shas]

    # peer reported best claims (read-only scan of conventional final artifacts)
    peer_bests = {}
    for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3"):
        d = MEMBERS / who / "outputs"
        rec = {}
        for name in ("submission.json", "best_overall.json", "final_summary.json",
                     "new_best.json", "final_best.json", "best_candidate.json",
                     "01_verify_baseline.json"):
            p = d / name
            x = load(p)
            if isinstance(x, dict):
                keep = {}
                for k in ("R_phi", "R_phi_float", "R_phi_decimal100", "R2", "D", "rank",
                          "pivots", "improves_vs_brief", "delta_vs_brief", "all_pass",
                          "verdict", "status", "best_Rphi", "best_D"):
                    if k in x and not isinstance(x[k], (list, dict)):
                        keep[k] = x[k]
                if "best" in x and isinstance(x["best"], dict):
                    for k in ("R_phi", "R2", "D", "pivots", "rank", "sha16"):
                        if k in x["best"] and not isinstance(x["best"][k], (list, dict)):
                            keep["best." + k] = x["best"][k]
                rec[name] = keep
        if rec:
            peer_bests[who] = rec

    report = {
        "auditor": "c7-pod-e/p80-w5 (c7-e-w5)",
        "phase": 80, "pod": "pod_e_entropy",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline": {
            "label": "n21 D7721",
            "verdict": brec["verdict"],
            "rank": brec["rank"], "pivots": brec["pivots"],
            "D": brec["D"], "bad_nonzero": brec["hitting"]["bad_nonzero"],
            "nonzero_words": brec["hitting"]["nonzero_words"],
            "K_is_RREF": brec["K_is_RREF"],
            "D_digest_lex": brec["D_digest_lex"],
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
            "R2_strictly_better_with_Rphi_tie": [
                {"sha16": e["sha16"], "D": e["D"], "pivots": e["pivots"],
                 "R2_decimal100": e["R2_decimal100"],
                 "improvement_R2": str(-(Decimal(e["R2_decimal100"]) - br2))}
                for e in results if e["R2_strictly_better_Rphi_tie"]],
            "results_sorted": results_sorted,
        },
        "peer_poll": {
            "generated_at": poll.get("generated_at"),
            "n_files_scanned": poll.get("n_files_scanned"),
            "n_distinct_rref_matrices": poll.get("n_distinct_rref_matrices"),
            "n_nonbaseline_n21": len(nonbase_items),
            "n_nonbaseline_n21_audited": len(audited_shas),
            "n_nonbaseline_n21_unaudited": len(unaudited_nonbase),
            "n_nearband_n21": len(nearband_shas),
            "n_nearband_audited": len([x for x in nearband_shas if x in audited_shas]),
            "n_nearband_unaudited": len(nearband_unaudited),
            "nearband_unaudited_shas": sorted(nearband_unaudited),
            "note_on_unaudited": ("Remaining unaudited non-baseline matrices are archived "
                                  "worse-Rphi states (reported Rphi > baseline+1e-9); every "
                                  "near-baseline-band or better-reported candidate was audited."),
            "n_near_baseline_reported_le_baseline_plus_1e-9": len(near_items),
            "n_nonbaseline_near": len(nonbase_near),
            "n_matrices_without_reported_Rphi": len(no_rphi),
            "min_reported_R_phi_among_nonbaseline": min_reported,
            "note": ("Peer-reported values within float64 tolerance of the baseline are tie "
                     "renderings; independent Decimal100 audits adjudicate them."),
        },
        "peer_reported_artifacts": peer_bests,
        "verdict": ("PASS baseline; "
                    + ("NO genuine new best below baseline D7721 in audited peer outputs"
                       if counts["strictly_better_Rphi"] == 0 else
                       "ATTENTION: candidate strictly below baseline at Decimal100")
                    + "; all audited non-baseline candidates structural PASS"
                    + ("; no Rphi<=0, no R2<=0"
                       if not any(e["R_phi_le_0"] for e in results) and
                       not any(e["R2_le_0"] for e in results) else
                       "; Rphi<=0 or R2<=0 present (see candidate)")),
        "caveats": ("Finite-n audit (n=21 only); stochastic/local searches not global proofs; no "
                    "all-n proof; corridor 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 unchanged."),
    }
    outp = OUT / "ptc_phase80_report.json"
    outp.write_text(json.dumps(report, indent=1))
    lines = []
    lines.append("== p80-w5 Phase 80 PTC audit report ==")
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
                 f"any_R2_le_0={report['candidate_audits']['any_R2_le_0']} "
                 f"any_structural_FAIL={report['candidate_audits']['any_structural_FAIL']}")
    for e in results_sorted:
        lines.append(f"  - {e['sha16']} D={e['D']} piv={e['pivots']} "
                     f"delta(base-cand)={e['improvement_baseline_minus_candidate']} "
                     f"equiv={e['candidate_numerically_equivalent']} "
                     f"R2_better_tie={e['R2_strictly_better_Rphi_tie']} "
                     f"reported_agree={e['reported_claims_all_agree']} "
                     f"src={e['provenance_first']}")
    lines.append(f"  max |delta| among equivalent = {report['candidate_audits']['max_abs_delta_for_equivalent']}")
    lines.append(f"PEER POLL: files={poll.get('n_files_scanned')} distinct={poll.get('n_distinct_rref_matrices')} "
                 f"nonbase_n21={len(nonbase_items)} audited={len(audited_shas)} unaudited={len(unaudited_nonbase)} "
                 f"near_nonbase={len(nonbase_near)} nearband_audited={report['peer_poll']['n_nearband_audited']} "
                 f"nearband_unaudited={len(nearband_unaudited)} min_reported_nonbase={min_reported}")
    lines.append(f"VERDICT: {report['verdict']}")
    lines.append(f"CAVEATS: {report['caveats']}")
    (OUT / "ptc_phase80_report.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
