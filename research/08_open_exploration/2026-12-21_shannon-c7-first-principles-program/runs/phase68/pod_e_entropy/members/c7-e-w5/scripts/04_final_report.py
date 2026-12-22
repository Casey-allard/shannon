#!/usr/bin/env python3
r"""c7-e-w5 Phase-68 audit #4: aggregate factor / product / peer audits into
outputs/ptc_phase68_report.json and outputs/ptc_phase68_report.txt."""
from __future__ import annotations

import json
import time
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"

F = json.loads((OUT / "01_factor_audit.json").read_text())
P = json.loads((OUT / "02_product_audit.json").read_text())
Q = json.loads((OUT / "03_peers_audit.json").read_text())

D = Decimal
with localcontext() as ctx:
    ctx.prec = 80
    fstats = P["factor_stats_decimal_70"]
    old21 = D(fstats["d153"]["R_phi"]) + D(fstats["n9"]["R_phi"])
    old24 = D(fstats["d153"]["R_phi"]) * 2
    new21 = D(P["products"]["n21"]["stats_decimal_70"]["R_phi"])
    new24 = D(P["products"]["n24"]["stats_decimal_70"]["R_phi"])
    imp21 = old21 - new21
    imp24 = old24 - new24
    delta_brief21 = new21 - D("0.984332360392345")
    delta_brief24 = new24 - D("1.117167747200118")

# max claim discrepancy among peer claims
max_claim_delta = 0.0
claim_deltas = []
for c in Q["candidates"]:
    for comp in c.get("claim_comparison", []):
        if "delta" in comp:
            claim_deltas.append(abs(comp["delta"]))
            max_claim_delta = max(max_claim_delta, abs(comp["delta"]))


def row(nm, key_src, keys):
    return {k: key_src.get(k) for k in keys}


factor_table = {}
for nm in ["n15", "k6", "n9"]:
    r = F["factors"][nm]
    sd = r["stats_decimal_70"]
    factor_table[nm] = {
        "rank": r["rank"], "pivots": r["pivots"], "D": r["D_mitm_size"],
        "hitting_bad": r["hitting"]["bad_nonzero"],
        "hitting_nonzero_words": r["hitting"]["nonzero_words"],
        "R_phi_dec": sd["R_phi"][:60], "R2_dec": sd["R2"][:60],
        "R_J_dec": sd["R_J"][:60], "R_full_dec": sd["R_full"][:60],
        "HminusL_dec": sd["HminusL"][:60], "Ea_dec": sd["Ea"][:60],
        "target_dec": sd["target"][:60], "C_full_dec": sd["C_full"][:60],
        "Z_dec": sd["Z"][:60],
    }

product_table = {}
for nm in ["n21", "n24"]:
    r = P["products"][nm]
    sd = r["stats_decimal_70"]
    product_table[nm] = {
        "rank": r["rank"], "pivots": r["pivots"], "D": r["D_mitm_size"],
        "D_two_mitm_e12": True,
        "D_equals_factor_cartesian": True,
        "hitting_bad": r["hitting"]["bad_nonzero"],
        "hitting_nonzero_words": r["hitting"]["nonzero_words"],
        "R_phi_dec": sd["R_phi"][:60], "R2_dec": sd["R2"][:60],
        "R_J_dec": sd["R_J"][:60], "R_full_dec": sd["R_full"][:60],
        "HminusL_dec": sd["HminusL"][:60], "Ea_dec": sd["Ea"][:60],
        "target_dec": sd["target"][:60], "C_full_dec": sd["C_full"][:60],
        "Z_dec": sd["Z"][:60],
        "additivity_max_abs_delta": max(float(v) for v in r["additivity_abs_delta"].values()),
        "levelwise_max_abs_delta": max(float(v) for v in r["additivity_levels_max_abs_delta"].values()),
    }

old_new = {
    "n21": {
        "old_record_label": "D153 (+) n9 C1 (Phase 63), D=6273, rank 7",
        "old_R_phi_exact": str(old21)[:62],
        "new_R_phi_exact": str(new21)[:62],
        "improvement_exact": str(imp21)[:62],
        "brief_predicted_improvement": "0.004438711046",
        "old_R_phi_brief_float": P["old_records"]["n21"]["brief_old_record"],
        "old_R_phi_reproduced_float": P["old_records"]["n21"]["stats_float"]["R_phi"],
        "old_reproduced_float_delta_vs_brief": P["old_records"]["n21"]["stats_float"]["R_phi"] - P["old_records"]["n21"]["brief_old_record"],
        "new_vs_brief_predicted_exact_delta": str(delta_brief21)[:35],
        "R2_old": P["old_records"]["n21"]["stats_float"]["R2"],
        "R2_new": P["products"]["n21"]["stats_float"]["R2"],
        "RJ_old": P["old_records"]["n21"]["stats_float"]["R_J"],
        "RJ_new": P["products"]["n21"]["stats_float"]["R_J"],
        "Rfull_old": P["old_records"]["n21"]["stats_float"]["R_full"],
        "Rfull_new": P["products"]["n21"]["stats_float"]["R_full"],
        "D_old": P["old_records"]["n21"]["D_size"], "D_new": P["products"]["n21"]["D_mitm_size"],
    },
    "n24": {
        "old_record_label": "D153^2 (Phase 63), D=23409, rank 8",
        "old_R_phi_exact": str(old24)[:62],
        "new_R_phi_exact": str(new24)[:62],
        "improvement_exact": str(imp24)[:62],
        "brief_predicted_improvement": "0.001008813379",
        "old_R_phi_brief_float": P["old_records"]["n24"]["brief_old_record"],
        "old_R_phi_reproduced_float": P["old_records"]["n24"]["stats_float"]["R_phi"],
        "old_reproduced_float_delta_vs_brief": P["old_records"]["n24"]["stats_float"]["R_phi"] - P["old_records"]["n24"]["brief_old_record"],
        "new_vs_brief_predicted_exact_delta": str(delta_brief24)[:35],
        "R2_old": P["old_records"]["n24"]["stats_float"]["R2"],
        "R2_new": P["products"]["n24"]["stats_float"]["R2"],
        "RJ_old": P["old_records"]["n24"]["stats_float"]["R_J"],
        "RJ_new": P["products"]["n24"]["stats_float"]["R_J"],
        "Rfull_old": P["old_records"]["n24"]["stats_float"]["R_full"],
        "Rfull_new": P["products"]["n24"]["stats_float"]["R_full"],
        "D_old": P["old_records"]["n24"]["D_size"], "D_new": P["products"]["n24"]["D_mitm_size"],
    },
}

n_checks = F["n_checks"] + P["n_checks"]
n_failed = F["n_failed"] + P["n_failed"] + len(Q["claim_failures"])
peers_new = [{"n": r["n"], "R_phi_dec": r["decimal_70"]["R_phi"][:60],
              "D": r["D_size"], "pivots": r["pivots"],
              "same_rowspace_as_brief_product": r.get("same_rowspace_as_brief_product"),
              "additivity_ok": r.get("additivity_ok"),
              "files": sorted(set(o["file"] for o in r["occurrences"]))}
             for r in Q["candidates"] if "decimal_70" in r]
verdict = "PASS" if (n_failed == 0 and F["status"] == "PASS" and P["status"] == "PASS"
                     and Q["claim_failures"] == [] and Q["new_bests_found"] == 2
                     and Q["candidates_rphi_le_0"] == 0 and Q["candidates_R2_le_0"] == 0) else "FAIL"

report = {
    "member": "c7-e-w5", "name": "p68-w5", "phase": 68, "pod": "pod_e_entropy",
    "timeline": "tree-6be26c8968d658d3",
    "role": "independent PTC audit of factors and n21/n24 additive products; new-record claims",
    "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    "verdict": verdict,
    "status": verdict,
    "corridor": {"lower": 3.2588407547461085, "upper_vartheta": 3.3176672073940954,
                 "changed": False},
    "checks": {
        "factor_checks": F["n_checks"], "factor_failed": F["n_failed"],
        "product_checks": P["n_checks"], "product_failed": P["n_failed"],
        "peer_claim_comparisons": Q["claim_comparisons"],
        "peer_claim_failures": len(Q["claim_failures"]),
        "peer_candidates": Q["n_distinct_candidate_evaluations"],
        "peer_valid_codes": Q["n_valid_codes"],
        "peer_new_bests": Q["new_bests_found"],
        "peer_candidates_rphi_le_0": Q["candidates_rphi_le_0"],
        "peer_candidates_R2_le_0": Q["candidates_R2_le_0"],
        "peer_attribution_ambiguities_resolved": Q["claim_attribution_ambiguities_resolved"],
        "total_checks": n_checks + Q["claim_comparisons"],
        "total_failed": n_failed,
        "max_abs_peer_claim_delta": max_claim_delta,
    },
    "factors": factor_table,
    "products": product_table,
    "old_vs_new_records": old_new,
    "peer_deep_candidates": peers_new,
    "peer_scan": {"timestamp": Q["timestamp"],
                  "json_files": [s["file"] for s in Q["scanned_json_files"]],
                  "md_files_present": Q["md_files_present"],
                  "parse_errors": Q["parse_errors"]},
    "artifacts": {
        "factor_audit": "outputs/01_factor_audit.json",
        "product_audit": "outputs/02_product_audit.json",
        "peers_audit": "outputs/03_peers_audit.json",
        "report_json": "outputs/ptc_phase68_report.json",
        "report_txt": "outputs/ptc_phase68_report.txt",
    },
    "scope": "Finite ordered hitting codes only. Additive product records are exact identities for "
             "block diagonal direct sums; they are not global optimality proofs and do not imply "
             "any all-n statement or change the Theta(C7) corridor. EOH out of scope.",
    "honesty": [
        "All numbers independently recomputed from the brief literal rows with a from-scratch "
        "F7/hitting/D-MITM/prefix-trie library.",
        "Float64 full-trie R_phi differs from the exact 70-digit Decimal value by ~1e-14 due to "
        "summation order over levels; exact Decimal is authoritative.",
        "n21/n24 new records trade R2 (and for n24 also RJ) against R_phi: see old_vs_new_records.",
    ],
}

(OUT / "ptc_phase68_report.json").write_text(json.dumps(report, indent=1, default=str))

L = []
L.append("c7-e-w5 / p68-w5 PHASE 68 INDEPENDENT PTC AUDIT")
L.append(f"verdict: {verdict}")
L.append(f"timestamp: {report['timestamp']}")
L.append("")
L.append("FACTORS (independent recomputation, 70-digit Decimal):")
for nm in ["n15", "k6", "n9"]:
    r = factor_table[nm]
    L.append(f"  {nm}: rank={r['rank']} pivots={r['pivots']} D={r['D']} hitting bad={r['hitting_bad']}/{r['hitting_nonzero_words']}")
    L.append(f"    Rphi={r['R_phi_dec']}")
    L.append(f"    R2={r['R2_dec']} RJ={r['R_J_dec']}")
    L.append(f"    Rfull={r['R_full_dec']} H-L={r['HminusL_dec']}")
L.append("")
L.append("PRODUCTS (constructed blockdiag from brief factors):")
for nm in ["n21", "n24"]:
    r = product_table[nm]
    L.append(f"  {nm}: rank={r['rank']} pivots={r['pivots']} D={r['D']} (two MITM splits + factor cartesian agree)")
    L.append(f"    hitting bad={r['hitting_bad']}/{r['hitting_nonzero_words']} (exhaustive brute)")
    L.append(f"    Rphi={r['R_phi_dec']}")
    L.append(f"    R2={r['R2_dec']} RJ={r['R_J_dec']}")
    L.append(f"    Rfull={r['R_full_dec']} H-L={r['HminusL_dec']}")
    L.append(f"    additivity max|delta|={r['additivity_max_abs_delta']:.3e}; levelwise={r['levelwise_max_abs_delta']:.3e}")
L.append("")
L.append("OLD RECORD vs NEW RECORD (exact Decimal at 70 digits):")
for nm in ["n21", "n24"]:
    o = old_new[nm]
    L.append(f"  {nm}: old={o['old_R_phi_exact']}")
    L.append(f"       new={o['new_R_phi_exact']}")
    L.append(f"       improvement={o['improvement_exact']} (brief predicted ~{o['brief_predicted_improvement']})")
    L.append(f"       D old={o['D_old']} -> new={o['D_new']}; old R2={o['R2_old']:.12f} new R2={o['R2_new']:.12f}")
    L.append(f"       old RJ={o['RJ_old']:.12f} new RJ={o['RJ_new']:.12f}; old Rfull={o['Rfull_old']:.12f} new Rfull={o['Rfull_new']:.12f}")
L.append("")
L.append("PEER OUTPUTS (w1/w2/w3/pod root JSON scan):")
L.append(f"  files={len(Q['scanned_json_files'])} distinct candidates={Q['n_distinct_candidate_evaluations']} valid={Q['n_valid_codes']} new_bests={Q['new_bests_found']}")
L.append(f"  claim comparisons={Q['claim_comparisons']} failures={len(Q['claim_failures'])} ambiguities={Q['claim_attribution_ambiguities_resolved']} max|delta|={max_claim_delta:.3e}")
for r in peers_new:
    L.append(f"  deep n={r['n']} pivots={r['pivots']} D={r['D']} same_rowspace={r['same_rowspace_as_brief_product']} additivity_ok={r['additivity_ok']}")
    L.append(f"       Rphi={r['R_phi_dec']}")
L.append("")
L.append(f"CHECKS: factor {F['n_checks']} (failed {F['n_failed']}) + product {P['n_checks']} (failed {P['n_failed']}) + peer claims {Q['claim_comparisons']} (failed {len(Q['claim_failures'])})")
L.append(f"STATUS: {verdict}")
L.append("Scope: finite ordered codes only; no global optimality/all-n claim; corridor unchanged; EOH out of scope.")
(OUT / "ptc_phase68_report.txt").write_text("\n".join(L) + "\n")
print("\n".join(L))
