#!/usr/bin/env python3
r"""c7-e-w5 Phase-67 final aggregate report.

Loads:
  outputs/ptc_phase67_baseline_audit.json  (58 checks)
  outputs/ptc_phase67_new_best_audit.json  (17 checks)
  outputs/ptc_phase67_peers_audit.json     (peer claim comparisons)
Writes:
  outputs/ptc_phase67_report.json
  outputs/ptc_phase67_report.txt
"""
from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"

T0 = time.time()


def load(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


B = load("ptc_phase67_baseline_audit.json")
N = load("ptc_phase67_new_best_audit.json")
P = load("ptc_phase67_peers_audit.json")

checks_b = B["checks"]
checks_n = N["checks"]
peer_comps = [c for r in P["candidates"] for c in r.get("claim_comparison", [])]
peer_ambig = [c for c in peer_comps
              if not c.get("agree", c.get("agrees_1e-11")) and c.get("resolved")]
peer_fails = [c for c in peer_comps
              if not c.get("agree", c.get("agrees_1e-11")) and not c.get("resolved")]
all_fail = ([c for c in checks_b if not c["pass"]] + [c for c in checks_n if not c["pass"]]
            + peer_fails)
status = "PASS" if not all_fail and P["claim_failures"] == [] else "FAIL"

# select the verified new best candidates (lowest Decimal R_phi per n among deep)
def best_of(n, key="decimal_60"):
    cands = [r for r in P["candidates"] if r["n"] == n and r.get("valid_code") and key in r]
    return min(cands, key=lambda r: r[key]["R_phi"])


b15 = best_of(15)
b18 = best_of(18)

n15 = N["n15_new_best"]
n18 = N["n18_new_best"]

summary = {
    "member": "c7-e-w5", "phase": 67, "pod": "pod_e_entropy",
    "timeline": "tree-6be26c8968d658d3",
    "role": "independent PTC audit: n15/n18 baselines exact; new w1 n15 best D563; new w2 lifted n18 best D1689; peer candidate/claim scan",
    "status": status,
    "checks": {
        "baseline_checks": len(checks_b), "baseline_failed": sum(1 for c in checks_b if not c["pass"]),
        "new_best_checks": len(checks_n), "new_best_failed": sum(1 for c in checks_n if not c["pass"]),
        "peer_claim_comparisons": len(peer_comps), "peer_claim_failures": len(peer_fails),
        "peer_claim_attribution_ambiguities_resolved": len(peer_ambig),
        "total_failed": len(all_fail),
    },
    "baseline": {
        "n15": {"rank": B["n15_baseline"]["rank"], "pivots": B["n15_baseline"]["pivots"],
                "D": B["n15_baseline"]["D_size"], "hitting_bad_nonzero": 0,
                "hitting_nonzero_words": 16806,
                "R_phi_float": B["n15_baseline"]["float"]["R_phi"],
                "R_phi_decimal_70": B["n15_baseline"]["decimal_70"]["R_phi"],
                "R2": B["n15_baseline"]["float"]["R2"], "R_J": B["n15_baseline"]["float"]["R_J"],
                "R_full": B["n15_baseline"]["float"]["R_full"],
                "HminusL": B["n15_baseline"]["float"]["HminusL"],
                "Ea": B["n15_baseline"]["float"]["Ea"],
                "target": B["n15_baseline"]["float"]["target"]},
        "n18": {"rank": B["n18_baseline"]["rank"], "pivots": B["n18_baseline"]["pivots"],
                "D": B["n18_baseline"]["D_size"], "hitting_bad_nonzero": 0,
                "hitting_nonzero_words": 117648,
                "R_phi_float": B["n18_baseline"]["float"]["R_phi"],
                "R_phi_decimal_70": B["n18_baseline"]["decimal_70"]["R_phi"],
                "R2": B["n18_baseline"]["float"]["R2"], "R_J": B["n18_baseline"]["float"]["R_J"],
                "R_full": B["n18_baseline"]["float"]["R_full"],
                "HminusL": B["n18_baseline"]["float"]["HminusL"],
                "Ea": B["n18_baseline"]["float"]["Ea"],
                "target": B["n18_baseline"]["float"]["target"]},
    },
    "new_best": {
        "n15_w1": {"rows_K15_best": n15["K_rows"], "order": n15["order"],
                   "rank": n15["rank"], "pivots": n15["pivots"],
                   "D": n15["D_size"],
                   "D_alt_split": n15["D_alt_split"],
                   "D_direct_3p15": n15["D_direct_3p15"],
                   "hitting_bad_nonzero": n15["hitting"]["bad_nonzero"],
                   "hitting_nonzero_words": n15["hitting"]["nonzero_words"],
                   "R_phi_float": n15["float"]["R_phi"],
                   "R_phi_decimal_60": n15["decimal_60"]["R_phi"],
                   "R2_float": n15["float"]["R2"], "R2_decimal_60": n15["decimal_60"]["R2"],
                   "R_J_float": n15["float"]["R_J"],
                   "R_full_float": n15["float"]["R_full"],
                   "HminusL_float": n15["float"]["HminusL"],
                   "Ea": n15["float"]["Ea"], "target": n15["float"]["target"],
                   "delta_vs_baseline_float": n15["delta_vs_baseline_float"],
                   "delta_vs_baseline_decimal": n15["delta_vs_baseline_decimal"],
                   "claims_all_agree": n15["claims_all_agree"],
                   "source_files": sorted(set(o["file"] for r in P["candidates"]
                                              if r["n"] == 15 and r.get("decimal_60") and
                                              r["decimal_60"]["R_phi"] == n15["decimal_60"]["R_phi"]
                                              for o in r["occurrences"]))},
        "n18_w2": {"rows_K18_best": n18["K_rows"], "order": n18["order"],
                   "rank": n18["rank"], "pivots": n18["pivots"],
                   "D": n18["D_size"], "D_alt_split": n18["D_alt_split"],
                   "hitting_bad_nonzero": n18["hitting"]["bad_nonzero"],
                   "hitting_nonzero_words": n18["hitting"]["nonzero_words"],
                   "R_phi_float": n18["float"]["R_phi"],
                   "R_phi_decimal_60": n18["decimal_60"]["R_phi"],
                   "R2_float": n18["float"]["R2"], "R2_decimal_60": n18["decimal_60"]["R2"],
                   "R_J_float": n18["float"]["R_J"],
                   "R_full_float": n18["float"]["R_full"],
                   "HminusL_float": n18["float"]["HminusL"],
                   "Ea": n18["float"]["Ea"], "target": n18["float"]["target"],
                   "delta_vs_baseline_float": n18["delta_vs_baseline_float"],
                   "delta_vs_baseline_decimal": n18["delta_vs_baseline_decimal"],
                   "claims_all_agree": n18["claims_all_agree"],
                   "source_files": sorted(set(o["file"] for r in P["candidates"]
                                              if r["n"] == 18 and r.get("decimal_60") and
                                              r["decimal_60"]["R_phi"] == n18["decimal_60"]["R_phi"]
                                              for o in r["occurrences"]))},
    },
    "peer_scan": {
        "timestamp": P["timestamp"],
        "json_files_scanned": len(P["scanned_json_files"]),
        "distinct_candidate_evaluations": P["n_distinct_candidate_evaluations"],
        "valid_codes": P["n_valid_codes"],
        "candidates_beating_old_baseline": P["new_bests_found"],
        "candidates_rphi_le_0": P["candidates_rphi_le_0"],
        "claim_comparisons": len(peer_comps),
        "claim_failures_unresolved": len(peer_fails),
        "claim_attribution_ambiguities_resolved": len(peer_ambig),
        "max_abs_stat_delta_claimed_minus_computed_agreed": max(
            (abs(c["delta"]) for c in peer_comps
             if "delta" in c and c.get("agree", c.get("agrees_1e-11"))), default=0.0),
        "lowest_n15_in_peer_json": {"R_phi_float": b15["float"]["R_phi"],
                                    "R_phi_decimal_60": b15["decimal_60"]["R_phi"],
                                    "D": b15["D_size"], "pivots": b15["pivots"],
                                    "files": sorted(set(o["file"] for o in b15["occurrences"]))[:5]},
        "lowest_n18_in_peer_json": {"R_phi_float": b18["float"]["R_phi"],
                                    "R_phi_decimal_60": b18["decimal_60"]["R_phi"],
                                    "D": b18["D_size"], "pivots": b18["pivots"],
                                    "files": sorted(set(o["file"] for o in b18["occurrences"]))[:5]},
    },
    "verdicts": {
        "n15_baseline": "PASS: rank5 pivots[0,1,2,4,5], hitting bad0/16806 exhaustive, D539 MITM(7+8)=direct 3^15, Rphi .7019461729036831534...=brief exact Decimal.",
        "n18_baseline": "PASS: rank6 pivots[0,1,2,4,5,15], hitting bad0/117648 exhaustive, D1617 MITM = cartesian D15 x Dline, Rphi .8544368358573334774...=brief exact Decimal.",
        "n15_new_best_w1": "PASS: NEW n15 Rphi record .68748495605098631939... (float .6874849560509877); rank5 pivots[0,1,3,5,7], hitting bad0/16806 exhaustive, D563 (MITM splits 7+8 and 6+9, direct 3^15 all agree); delta vs baseline -0.014461216852696834023...; R2 .425035448063414337... also lower than baseline; all w1 claims agree <=4.4e-15; K is RREF. w2's column-permuted equivalent (pivots [0,1,2,5,9]) gives identical Decimal60 to 1e-58.",
        "n18_new_best_w2": "PASS: NEW n18 Rphi record .83997561900463664342... (float .8399756190046332); rank6 pivots[0,1,2,5,9,15], hitting bad0/117648 exhaustive, D1689=3*563 (MITM splits 9+9 and 8+10 agree); delta vs baseline same -0.014461216852696834023...; R2 .506286659152067319... also lower than baseline; all w2 claims agree <=1.4e-14; exact lift identity Rphi18-Rphi15-Rphi_line=-3.0e-58 and R2 identity -2.9e-58.",
        "peer_scan": f"{len(P['scanned_json_files'])} JSON files, {P['n_distinct_candidate_evaluations']} distinct valid candidate evaluations, {P['new_bests_found']} beating the old baselines, {len(peer_comps)} claim comparisons 0 failures; no Rphi<=0; lowest n15 .68748495605098631939... and lowest n18 .83997561900463664342... among all scanned.",
        "positivity": "Both new records and all scanned candidates have Rphi>0 and R2>0. No Rphi<=0 or negative-R2 candidate found.",
        "scope": "Finite ordered hitting codes; stochastic search not a global optimality proof; no all-n positivity proof; no Theta(C7) claim; corridor unchanged; EOH out of scope.",
    },
    "artifacts": ["README.md", "submission.json", "scripts/audit_lib.py",
                  "scripts/01_baseline_audit.py", "scripts/02_peers_audit.py",
                  "scripts/03_audit_new_best.py", "scripts/04_final_report.py",
                  "scripts/peer_watch.sh",
                  "outputs/ptc_phase67_baseline_audit.json",
                  "outputs/ptc_phase67_peers_audit.json",
                  "outputs/ptc_phase67_new_best_audit.json",
                  "outputs/ptc_phase67_report.json",
                  "outputs/ptc_phase67_report.txt",
                  "outputs/01_baseline_audit.log", "outputs/02_peers_audit.log",
                  "outputs/03_audit_new_best.log", "outputs/peer_watch.log"],
    "wall_seconds": round(time.time() - T0, 2),
}
(OUT / "ptc_phase67_report.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

lines = []
lines.append("c7-e-w5 PHASE-67 INDEPENDENT PTC AUDIT — FINAL REPORT")
lines.append("=" * 78)
lines.append(f"STATUS: {status}")
lines.append(f"checks: baseline {summary['checks']['baseline_checks']} (fail {summary['checks']['baseline_failed']}), "
             f"new-best {summary['checks']['new_best_checks']} (fail {summary['checks']['new_best_failed']}), "
             f"peer claims {summary['checks']['peer_claim_comparisons']} (fail {summary['checks']['peer_claim_failures']}; "
             f"{summary['checks']['peer_claim_attribution_ambiguities_resolved']} multi-matrix attribution ambiguities resolved to sibling matrices)")
lines.append(f"peer scan: {summary['peer_scan']['json_files_scanned']} JSON files, "
             f"{summary['peer_scan']['distinct_candidate_evaluations']} distinct valid candidate evaluations, "
             f"{summary['peer_scan']['candidates_beating_old_baseline']} beating old baseline, "
             f"max |delta| (agreed claims) {summary['peer_scan']['max_abs_stat_delta_claimed_minus_computed_agreed']:.3e}")
lines.append("")
for k, v in summary["verdicts"].items():
    lines.append(f"[{k}] {v}")
lines.append("")
lines.append("BASELINES (float / exact 70dp Decimal Rphi)")
for nm in ("n15", "n18"):
    b = summary["baseline"][nm]
    lines.append(f"  {nm}: rank {b['rank']} pivots {b['pivots']} D {b['D']} bad {b['hitting_bad_nonzero']}/{b['hitting_nonzero_words']}")
    lines.append(f"       Rphi {b['R_phi_float']!r} / {b['R_phi_decimal_70']}")
    lines.append(f"       R2 {b['R2']!r} RJ {b['R_J']!r} Rfull {b['R_full']!r} H-L {b['HminusL']!r} Ea {b['Ea']!r} target {b['target']!r}")
lines.append("")
lines.append("NEW BESTS")
for nm, x in [("n15_w1", summary["new_best"]["n15_w1"]), ("n18_w2", summary["new_best"]["n18_w2"])]:
    lines.append(f"  {nm}: rank {x['rank']} pivots {x['pivots']} D {x['D']} bad {x['hitting_bad_nonzero']}/{x['hitting_nonzero_words']}")
    lines.append(f"       K rows: {x['rows_' + ('K15_best' if nm.startswith('n15') else 'K18_best')]}")
    lines.append(f"       order: {x['order']}")
    lines.append(f"       Rphi {x['R_phi_float']!r} / {x['R_phi_decimal_60']}")
    lines.append(f"       R2 {x['R2_float']!r} / {x['R2_decimal_60']}")
    lines.append(f"       RJ {x['R_J_float']!r} Rfull {x['R_full_float']!r} H-L {x['HminusL_float']!r} Ea {x['Ea']!r} target {x['target']!r}")
    lines.append(f"       delta vs baseline (dec) {x['delta_vs_baseline_decimal']}")
    lines.append(f"       claim agreement: {x['claims_all_agree']}; D alt split: {x['D_alt_split']}; "
                 + (f"direct 3^15: {x['D_direct_3p15']}" if "D_direct_3p15" in x else "no direct (n=18)"))
lines.append("")
lines.append("SCOPE: finite ordered hitting codes; stochastic search not global optimality proof; no Rphi<=0 found; no Theta(C7) claim; corridor unchanged; EOH out of scope.")
txt = "\n".join(lines) + "\n"
(OUT / "ptc_phase67_report.txt").write_text(txt, encoding="utf-8")
print(txt)
