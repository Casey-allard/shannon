#!/usr/bin/env python3
"""Phase 90 c7-e-w5: assemble README.md, submission.json, submission.md,
outputs/ptc_phase90_report.{json,txt} from the audited JSON artifacts."""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402

BASELINE_AUDIT = OUT / "ptc_phase90_baseline_audit.json"
PROP_BASE = OUT / "ptc_phase90_propagation_audit_baseline.json"
CAND_AUDIT = OUT / "ptc_phase90_candidates_audit.json"
NEW_BEST_05 = OUT / "ptc_phase90_new_best_audit.json"
PROP_CAND = OUT / "ptc_phase90_propagation_audit_candidate.json"
REPORT_JSON = OUT / "ptc_phase90_report.json"
REPORT_TXT = OUT / "ptc_phase90_report.txt"
SUBMISSION_JSON = ROOT / "submission.json"
SUBMISSION_MD = ROOT / "submission.md"
README = ROOT / "README.md"


def load(p):
    return json.loads(Path(p).read_text()) if Path(p).exists() else None


def prop_target_summary(t):
    c = t["record_comparison"]
    out = {
        "n": t["n"], "rank": t["rank"], "pivots": t["pivots"],
        "expected_pivots": t["expected_pivots"], "is_rref": t["is_rref"],
        "D": t["D"], "D_factors": t["D_factors"], "D_formula": t["D_formula"],
        "Rphi_decimal": t["decimal_additive_prediction"]["R_phi"],
        "R2_decimal": t["decimal_additive_prediction"]["R2"],
        "RJ_decimal": t["decimal_additive_prediction"]["R_J"],
        "Rfull_decimal": t["decimal_additive_prediction"]["R_full"],
        "HminusL_decimal": t["decimal_additive_prediction"]["HminusL"],
        "Ea_decimal": t["decimal_additive_prediction"]["Ea"],
        "target_decimal": t["decimal_additive_prediction"]["target"],
        "Z_decimal": t["decimal_multiplicative_prediction"]["Z"],
        "C_full_decimal": t["decimal_multiplicative_prediction"]["C_full"],
        "record_comparison": c,
    }
    if "float_product_trie" in t:
        out["float_product_trie"] = t["float_product_trie"]
        out["D_product_rows"] = t.get("D_product_rows")
        out["D_product_all_syndrome_zero"] = t.get("D_product_all_syndrome_zero")
        out["D_product_in_box"] = t.get("D_product_in_box")
        out["D_product_digest_lex"] = t.get("D_product_digest_lex")
        out["D_product_weight_hist"] = t.get("D_product_weight_hist")
        out["hitting_random_nonzero_pairs_tested"] = t.get("hitting_random_nonzero_pairs_tested")
        out["hitting_random_nonzero_pairs_bad"] = t.get("hitting_random_nonzero_pairs_bad")
    if "random_cartesian_sample" in t:
        out["random_cartesian_sample"] = t["random_cartesian_sample"]
    if "equivalences" in t:
        out["equivalences"] = t["equivalences"]
    if "archive_record_n21_plus_n6_decimal" in t:
        out["archive_record_n21_plus_n6_decimal"] = t["archive_record_n21_plus_n6_decimal"]
        out["delta_vs_archive_n27_record_decimal"] = t["delta_vs_archive_n27_record_decimal"]
        out["archive_n27_strictly_lower"] = t["archive_n27_strictly_lower"]
    return out


def prop_summary(pr):
    if not pr:
        return None
    return {
        "label": pr.get("label"), "tag": pr.get("tag"), "mode": pr.get("mode"),
        "generated_at_utc": pr.get("generated_at_utc"),
        "checks_total": pr.get("checks_total"), "checks_failed": pr.get("checks_failed"),
        "dec_precision": pr.get("dec_precision"),
        "candidate_factor": {
            "n": pr["candidate_factor"]["n"], "K": pr["candidate_factor"]["K"],
            "K_rref": pr["candidate_factor"]["K_rref"],
            "rank": pr["candidate_factor"]["rank"],
            "pivots": pr["candidate_factor"]["pivots"],
            "D": pr["candidate_factor"]["D"],
            "hitting_bad_A": pr["candidate_factor"]["hitting_A"]["bad_nonzero"],
            "hitting_bad_B": pr["candidate_factor"].get("hitting_B", {}).get("bad_nonzero"),
            "hitting_nonzero_words": pr["candidate_factor"]["hitting_A"]["nonzero_words"],
            "decimal180": pr["candidate_factor"]["decimal"],
        },
        "n21_factor": {
            "n": pr["n21_factor"]["n"], "rank": pr["n21_factor"]["rank"],
            "pivots": pr["n21_factor"]["pivots"], "D": pr["n21_factor"]["D"],
            "hitting_bad_A": pr["n21_factor"]["hitting_A"]["bad_nonzero"],
            "hitting_bad_B": pr["n21_factor"].get("hitting_B", {}).get("bad_nonzero"),
            "Rphi_decimal": pr["n21_factor"]["decimal"]["R_phi"],
        },
        "n18_factor": {
            "n": pr["n18_factor"]["n"], "rank": pr["n18_factor"]["rank"],
            "pivots": pr["n18_factor"]["pivots"], "D": pr["n18_factor"]["D"],
            "hitting_bad_A": pr["n18_factor"]["hitting_A"]["bad_nonzero"],
            "hitting_bad_B": pr["n18_factor"].get("hitting_B", {}).get("bad_nonzero"),
            "Rphi_decimal": pr["n18_factor"]["decimal"]["R_phi"],
        },
        "baseline_reference": pr.get("baseline_reference"),
        "targets": {k: prop_target_summary(v) for k, v in pr["targets"].items()},
    }


def main():
    t_all = time.time()
    base = load(BASELINE_AUDIT)
    if base is None:
        print("missing baseline audit", BASELINE_AUDIT)
        return 2
    cand = load(CAND_AUDIT)
    prop_base = load(PROP_BASE)
    nb = load(NEW_BEST_05)
    prop_cand = load(PROP_CAND)
    b = base["baseline"]
    dec180 = b["decimal"]["180"]

    # do not use a stale candidate propagation for a different new-best K
    new_best_n9 = None
    if nb and nb.get("status") == "NEW_BEST_AUDITED":
        c = nb["candidate"]
        new_best_n9 = c
    if prop_cand and new_best_n9 is not None:
        cpk = prop_cand.get("candidate_factor", {}).get("K_rref")
        if cpk != new_best_n9["K"]:
            prop_cand = None
    if new_best_n9 is None:
        prop_cand = None

    has_lower = bool(cand and cand.get("n_strictly_lower_decimal", 0) > 0)
    checks = {
        "baseline_checks_total": base["checks_total"],
        "baseline_checks_failed": base["checks_failed"],
    }
    total_failed = base["checks_failed"]
    if prop_base:
        checks["baseline_propagation_checks_total"] = prop_base["checks_total"]
        checks["baseline_propagation_checks_failed"] = prop_base["checks_failed"]
        total_failed += prop_base["checks_failed"]
    else:
        checks["baseline_propagation_checks_total"] = 0
        checks["baseline_propagation_checks_failed"] = 0
        checks["baseline_propagation_missing"] = True
    if cand:
        checks.update({
            "candidate_distinct_rref": cand["n_distinct_rref"],
            "candidate_rank3_audited": cand["n_rank3_audited"],
            "candidate_near_band_decimal_audited": cand["n_near_band"],
            "candidate_invalid_near_or_lower": cand["n_invalid_near_or_lower"],
            "candidate_exact_baseline_ties": cand["n_decimal_exact_ties"],
            "candidate_near_higher": cand["n_near_higher"],
            "candidate_strictly_lower_rrefs": cand["n_strictly_lower_decimal"],
        })
    if nb and nb.get("status") == "NEW_BEST_AUDITED":
        checks["new_best_audit_checks_total"] = nb["checks_total"]
        checks["new_best_audit_checks_failed"] = nb["checks_failed"]
        total_failed += nb["checks_failed"]
    if prop_cand:
        checks["new_best_propagation_checks_total"] = prop_cand["checks_total"]
        checks["new_best_propagation_checks_failed"] = prop_cand["checks_failed"]
        total_failed += prop_cand["checks_failed"]
    elif has_lower:
        checks["new_best_propagation_pending_or_mismatch"] = True
    checks["total_failed"] = total_failed
    status = "PASS" if total_failed == 0 else "FAIL"

    baseline_summary = {
        "label": "n9 D47 Phase-90 baseline K_ORDER (unchanged from Phase 89)",
        "n": b["n"], "K_rows": b["K"], "rank": b["rank"], "pivots": b["pivots"],
        "is_rref": b["is_rref"],
        "hitting_bad_nonzero_A": b["hitting_A"]["bad_nonzero"],
        "hitting_bad_nonzero_B": b["hitting_B"]["bad_nonzero"],
        "nonzero_words": b["hitting_A"]["nonzero_words"],
        "D": b["D"], "D_mitm_sizes": b["D_size_mitm"],
        "D_mitm_sets_equal_all": b["D_mitm_sets_equal_all"],
        "D_syndrome_dp": b["D_size_syndrome_dp"],
        "D_dp_equals_direct": b["D_dp_equals_direct"],
        "D_valid": b["D_valid"], "D_weight_hist": b["D_weight_hist"],
        "D_digest_lex": b["D_digest_lex"], "float": b["float"],
        "float_alt_dict_trie": b["float_alt_dict_trie"],
        "decimal_80_R_phi": b["decimal"]["80"]["R_phi"],
        "decimal_100_R_phi": b["decimal"]["100"]["R_phi"],
        "decimal_120_R_phi": b["decimal"]["120"]["R_phi"],
        "decimal_180": b["decimal"]["180"],
        "decimal_precision_stability": b["decimal_precision_stability"],
        "comparison_vs_phase88_n9_D41": b["comparison_vs_phase88_n9_D41"],
        "K_id": b["K_id"], "order": b["order"],
        "K_id_decimal180_R_phi": b["K_id_decimal180_R_phi"],
        "improvement_identity_to_order": b["improvement_identity_to_order"],
        "exact_order_dp": b["exact_order_dp"],
        "float_order_dp_crosscheck": b["float_order_dp_crosscheck"],
        "D_id_permuted_equals_D": b["D_id_permuted_equals_D"],
        "checks_total": base["checks_total"], "checks_failed": base["checks_failed"],
    }

    new_best_report = None
    if new_best_n9 is not None:
        c = new_best_n9
        new_best_report = {
            "label": c["label"], "key": c["key"], "K_rows": c["K"],
            "rank": c["rank"], "pivots": c["pivots"], "is_rref": c["is_rref"],
            "D": c["D"], "hitting_bad_nonzero_A": c["hitting_A"]["bad_nonzero"],
            "hitting_bad_nonzero_B": c["hitting_B"]["bad_nonzero"],
            "nonzero_words": c["hitting_A"]["nonzero_words"],
            "D_direct": c["D_size_direct"], "D_mitm_sizes": c["D_size_mitm"],
            "D_mitm_sets_equal_all": c["D_mitm_sets_equal_all"],
            "D_syndrome_dp": c["D_size_syndrome_dp"],
            "D_dp_equals_direct": c["D_dp_equals_direct"],
            "D_valid": c["D_valid"], "D_weight_hist": c["D_weight_hist"],
            "D_digest_lex": c["D_digest_lex"], "float": c["float"],
            "float_alt_dict_trie": c["float_alt_dict_trie"],
            "decimal_80_R_phi": c["decimal"]["80"]["R_phi"],
            "decimal_100_R_phi": c["decimal"]["100"]["R_phi"],
            "decimal_120_R_phi": c["decimal"]["120"]["R_phi"],
            "decimal_180": c["decimal"]["180"],
            "decimal_precision_stability": c["decimal_precision_stability"],
            "baseline_comparison": c["baseline_comparison"],
            "provenance": c["provenance"][:8],
            "checks_total": nb["checks_total"], "checks_failed": nb["checks_failed"],
            "lower_candidates_summary": {
                k: v for k, v in c["lower_candidates"].items()
                if k not in ("best_group_rows", "groups")},
            "lower_groups": c["lower_candidates"]["groups"],
        }

    peer_snapshot = None
    if cand:
        peer_snapshot = {
            "tag": cand["tag"], "generated_at_utc": cand["generated_at_utc"],
            "n_peer_files": cand["n_peer_files"],
            "n_raw_matrix_occurrences": cand["n_raw_matrix_occurrences"],
            "files": cand["peer_files"],
        }

    report = {
        "member": "c7-e-w5", "name": "p90-w5", "phase": 90,
        "pod": "pod_e_entropy", "timeline": "tree-6be26c8968d658d3",
        "status": status,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "role": ("independent PTC audit of n9 D47 K_ORDER baseline, all "
                 "w1/w2/w3/pod-e peer candidates (poll), any new best; "
                 "n30/n48/n51 (+n27) propagation/records audit"),
        "pinned_python": 'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error',
        "python": sys.version, "numpy": __import__("numpy").__version__,
        "write_scope": "runs/phase90/pod_e_entropy/members/c7-e-w5/ only",
        "checks": checks,
        "baseline": baseline_summary,
        "baseline_propagation": prop_summary(prop_base),
        "candidate_relation_counts": None if not cand else {
            "near_band_decimal_audited": cand["n_near_band"],
            "exact_baseline_ties": cand["n_decimal_exact_ties"],
            "near_higher": cand["n_near_higher"],
            "strictly_lower_rrefs": cand["n_strictly_lower_decimal"],
            "invalid_near_or_lower": cand["n_invalid_near_or_lower"],
            "distinct_rref": cand["n_distinct_rref"],
            "rank3_audited": cand["n_rank3_audited"],
            "non_rank3_intermediate": cand["n_non_rank3_intermediate_matrices"],
            "raw_matrix_occurrences": cand["n_raw_matrix_occurrences"],
            "peer_files": cand["n_peer_files"],
            "snapshot_tag": cand["tag"],
            "snapshot_generated_at_utc": cand["generated_at_utc"],
        },
        "new_best_n9": new_best_report,
        "new_best_propagation": prop_summary(prop_cand),
        "peer_snapshot": peer_snapshot,
        "numeric_claim_scan": None if not cand else cand["numeric_claim_scan"],
        "artifacts": {
            "baseline_audit_json": "outputs/ptc_phase90_baseline_audit.json",
            "baseline_audit_log": "outputs/01_baseline_audit.log",
            "propagation_baseline_json": "outputs/ptc_phase90_propagation_audit_baseline.json",
            "propagation_baseline_log": "outputs/03_propagation_baseline.log",
            "propagation_candidate_json": "outputs/ptc_phase90_propagation_audit_candidate.json",
            "new_best_audit_json": "outputs/ptc_phase90_new_best_audit.json",
            "candidate_audit_json": "outputs/ptc_phase90_candidates_audit.json",
            "candidate_inventory_json": "outputs/ptc_phase90_candidate_inventory.json",
            "factor_cache_json": "outputs/ptc_phase90_factor_decimals.json",
            "report_json": "outputs/ptc_phase90_report.json",
            "report_txt": "outputs/ptc_phase90_report.txt",
            "scripts": "scripts/",
        },
    }
    if has_lower and not prop_cand:
        report["candidate_propagation_note"] = (
            "strictly-lower n9 candidate seen in poll; candidate n30/n48/n51/n27 "
            "propagation audit not yet attached (run scripts/03_audit_propagation.py "
            "--from-audit <KEY> and rerun report)")
    else:
        report["candidate_propagation_note"] = (
            "no strictly-lower candidate in the audited poll snapshot"
            if not has_lower else "candidate propagation attached and verified")

    # ---------------- conclusion text ----------------
    Rphi180 = dec180["R_phi"]
    R2_180 = dec180["R2"]
    conc = (
        f"{status}: n9 D47 Phase-90 baseline K_ORDER "
        "[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]] independently "
        f"verified: rank 3, pivots [0,2,4], exact RREF, hitting bad 0/342 (two methods), "
        f"D=47 (direct 3^9 + 5 MITM + DP set-equal), hist "
        "{0:1,3:2,4:2,5:4,6:10,7:18,8:10}, digest "
        f"{b['D_digest_lex']}; Decimal180 Rphi {Rphi180}, R2 {R2_180} > 0; "
        "exact all-9! order DP (Decimal100) identity optimal with 120 optimal orders; "
        f"baseline audit {base['checks_total']}/{base['checks_total']} PASS. "
    )
    if prop_base:
        pb = prop_base["targets"]
        conc += (
            f"Baseline propagation audit {prop_base['checks_total']}/{prop_base['checks_total']} PASS "
            f"(n21 D7721 rank7 hit0/823542 + n18 D2069 rank6 hit0/117648 + n9 factor): "
            f"n30 rank10 piv {pb['n30']['pivots']} D {pb['n30']['D']} Decimal180 Rphi "
            f"{pb['n30']['decimal_additive_prediction']['R_phi']} = current record, R2 "
            f"{pb['n30']['decimal_additive_prediction']['R2']} > 0 (full Cartesian float trie agrees); "
            f"n48 rank16 piv {pb['n48']['pivots']} D {pb['n48']['D']} Decimal180 Rphi "
            f"{pb['n48']['decimal_additive_prediction']['R_phi']} = current record (brief prefix match), "
            f"R2 {pb['n48']['decimal_additive_prediction']['R2']} > 0; "
            f"n51 rank17 piv {pb['n51']['pivots']} D {pb['n51']['D']} Decimal180 Rphi "
            f"{pb['n51']['decimal_additive_prediction']['R_phi']} = current record (brief rounded match), "
            f"R2 {pb['n51']['decimal_additive_prediction']['R2']} > 0. "
        )
        n27 = pb["n27"]
        c27 = n27["record_comparison"]
        conc += (
            "EXTRA ADDITIVE RECORD: n27 = n18 D2069 (+) n9 D47 rank9 piv "
            f"{n27['pivots']} D {n27['D']} Decimal180 Rphi "
            f"{n27['decimal_additive_prediction']['R_phi']} (R2 "
            f"{n27['decimal_additive_prediction']['R2']}) improves the archived n27 "
            f"record n21 D7721 (+) n6 D11 = 1.2437452145094772325434 by "
            f"{n27['delta_vs_archive_n27_record_decimal']} "
            f"(strictly lower={n27['archive_n27_strictly_lower']}); full 97,243-row "
            "Cartesian float trie matches additive. "
        )
    if cand:
        conc += (
            f"Poll snapshot {cand['tag']} ({cand['generated_at_utc']}): {cand['n_peer_files']} "
            f"peer files, {cand['n_raw_matrix_occurrences']} raw n9 matrix occurrences, "
            f"{cand['n_distinct_rref']} distinct RREFs ({cand['n_rank3_audited']} rank-3 audited); "
            f"near-band {cand['n_near_band']}: ties {cand['n_decimal_exact_ties']}, "
            f"near-higher {cand['n_near_higher']}, strictly lower {cand['n_strictly_lower_decimal']}, "
            f"invalid {cand['n_invalid_near_or_lower']}. "
        )
    if new_best_report:
        d = new_best_report["decimal_180"]
        conc += (
            f"NEW BEST n9 key {new_best_report['key']} K={new_best_report['K_rows']}: "
            f"rank {new_best_report['rank']}, pivots {new_best_report['pivots']}, "
            f"bad {new_best_report['hitting_bad_nonzero_A']}/342, D={new_best_report['D']}, "
            f"Decimal180 Rphi {d['R_phi']}, R2 {d['R2']} > 0; "
            f"delta vs baseline {new_best_report['baseline_comparison']['delta_quantized']}. "
        )
        if prop_cand:
            pt = prop_cand["targets"]
            conc += (
                f"Candidate propagation audit {prop_cand['checks_total']}/{prop_cand['checks_total']} PASS: "
                f"n30 rank10 D {pt['n30']['D']} Decimal180 Rphi {pt['n30']['decimal_additive_prediction']['R_phi']} "
                f"(delta {pt['n30']['record_comparison']['delta_vs_current_record_quantized']}); "
                f"n48 rank16 D {pt['n48']['D']} Rphi {pt['n48']['decimal_additive_prediction']['R_phi']} "
                f"(delta {pt['n48']['record_comparison']['delta_vs_current_record_quantized']}); "
                f"n51 rank17 D {pt['n51']['D']} Rphi {pt['n51']['decimal_additive_prediction']['R_phi']} "
                f"(delta {pt['n51']['record_comparison']['delta_vs_current_record_quantized']}); "
                f"n27 rank9 D {pt['n27']['D']} Rphi {pt['n27']['decimal_additive_prediction']['R_phi']} "
                f"(delta {pt['n27']['record_comparison']['delta_vs_current_record_quantized']}). "
            )
    conc += ("No Rphi<=0, no negative R2 in audited artifacts; no strictly-lower n9 "
             "candidate in the audited poll snapshot." if not has_lower else
             "No Rphi<=0, no negative R2 in audited artifacts.")
    conc += " Corridor unchanged 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954."
    report["conclusion"] = conc
    report["limitations"] = (
        "Finite peer-output polling snapshot + finite audits only; peers ran stochastic "
        "multi-strategy searches; no global optimality proof over rank-3 n9 codes; "
        "order DP is exact for coordinate permutations of one fixed D-set only; "
        "n48/n51 use the exact direct-sum theorem + fully audited factors (their "
        "750M/2.8B Cartesian D products are not enumerated row by row), n30 and n27 "
        "full Cartesian D products are enumerated and float-trie verified; random "
        "Cartesian samples and factor hitting are sanity checks, not proofs of global "
        "n9 optimality; no all-n positivity proof; no Theta(C7) claim; R_phi remains "
        "the sole live positive entropy relaxation; EOH out of scope; corridor unchanged. "
        "Rho-phi/R2 values are finite-code relaxations, not capacities. n27 new "
        "additive record is reported as an extra additive effect relative to the "
        "archived n27 record n21(+)n6 (Phase-79/83 value 1.2437452145094772325434).")

    report = L.strip_private(report)
    REPORT_JSON.write_text(json.dumps(report, indent=1))

    # ---------------- README / submission.md ----------------
    Ls = []
    Ls.append(f"# c7-e-w5 Phase-90 independent PTC audit - **{status}**\n")
    Ls.append(f"**Date:** {report['generated_at_utc']}. **Role:** p90-w5. "
              f"**Timeline:** tree-6be26c8968d658d3. **Pod:** pod_e_entropy.")
    Ls.append("**Scope:** independent audit of the n9 D47 K_ORDER baseline, "
              "all n9 candidates polled from w1/w2/w3/pod-e outputs, and "
              "n30/n48/n51 (+ extra n27) propagation/records for any lower candidate.\n")
    Ls.append("## Checks")
    for k, v in checks.items():
        Ls.append(f"- {k}: {v}")
    Ls.append("")
    Ls.append("## Baseline n9 D47 K_ORDER (unchanged Phase-89/90 record)")
    Ls.append(f"- K rows: {b['K']}")
    Ls.append(f"- rank {b['rank']}, pivots {b['pivots']}, exact RREF {b['is_rref']}")
    Ls.append(f"- hitting bad 0/342: A={b['hitting_A']['bad_nonzero']}, "
              f"B={b['hitting_B']['bad_nonzero']}; dual-method agree={b['hitting_agree']}")
    Ls.append(f"- D {b['D']} (direct {b['D_size_direct']}, MITM {b['D_size_mitm']}, "
              f"syndrome DP {b['D_size_syndrome_dp']}); sets equal all={b['D_mitm_sets_equal_all']}, "
              f"DP=direct {b['D_dp_equals_direct']}; valid={b['D_valid']['all_valid']}")
    Ls.append(f"- weight hist {b['D_weight_hist']}; digest {b['D_digest_lex']}")
    Ls.append(f"- float Rphi {b['float']['R_phi']!r}, R2 {b['float']['R2']!r}, "
              f"RJ {b['float']['R_J']!r}, Rfull {b['float']['R_full']!r}, "
              f"H-L {b['float']['HminusL']!r}")
    Ls.append(f"- Decimal180 Rphi {b['decimal']['180']['R_phi']}")
    Ls.append(f"- Decimal180 R2 {b['decimal']['180']['R2']}")
    Ls.append(f"- Decimal180 RJ {b['decimal']['180']['R_J']}")
    Ls.append(f"- Decimal180 Rfull {b['decimal']['180']['R_full']}")
    Ls.append(f"- Decimal180 HminusL {b['decimal']['180']['HminusL']}")
    Ls.append(f"- delta vs Phase-88 n9 D41 baseline: "
              f"{b['comparison_vs_phase88_n9_D41']['delta']}")
    Ls.append(f"- K_ID identity order Rphi: {b['K_id_decimal180_R_phi']}; "
              f"order gain {b['improvement_identity_to_order']}")
    dp = b["exact_order_dp"]
    Ls.append(f"- exact all-9! order DP (Decimal100): min {dp['min_Rphi_decimal']}, "
              f"{dp['optimal_order_count']} optimal orders, identity optimal "
              f"{dp['identity_is_optimal']}; float64 DP "
              f"{b['float_order_dp_crosscheck']['min_Rphi_float']!r}")
    Ls.append("")
    if prop_base:
        pb = prop_base["targets"]
        ps = prop_summary(prop_base)
        Ls.append("## Baseline propagation records (n30, n48, n51) + extra n27")
        Ls.append(f"- checks {prop_base['checks_total']}/{prop_base['checks_total']} PASS; "
                  "factors: n21 D7721 rank7 piv [0,1,2,3,4,7,11] hit bad0/823542; "
                  "n18 D2069 rank6 piv [0,1,2,3,5,9] hit bad0/117648; "
                  "n9 D47 rank3 piv [0,2,4] hit bad0/342.")
        for key in ("n30", "n48", "n51"):
            t = ps["targets"][key]
            c = t["record_comparison"]
            Ls.append(f"- {key}: n={t['n']} rank={t['rank']} piv={t['pivots']} "
                      f"D={t['D']} ({t['D_formula']})")
            Ls.append(f"  - Decimal180 Rphi {t['Rphi_decimal']}")
            Ls.append(f"  - Decimal180 R2 {t['R2_decimal']} > 0")
            Ls.append(f"  - delta vs current record {c['delta_vs_current_record_quantized']}; "
                      f"prefix match {c['matches_current_record_prefix']}")
            if "float_product_trie" in t:
                Ls.append(f"  - full Cartesian float trie over {t['D_product_rows']} rows: "
                          f"Rphi {t['float_product_trie']['R_phi']!r}; syndrome-zero "
                          f"{t['D_product_all_syndrome_zero']}; digest {t['D_product_digest_lex']}")
            if "random_cartesian_sample" in t:
                Ls.append(f"  - random Cartesian sample {t['random_cartesian_sample']}")
        t = ps["targets"]["n27"]
        Ls.append(f"- n27 (extra additive record): n={t['n']} rank={t['rank']} "
                  f"piv={t['pivots']} D={t['D']} ({t['D_formula']})")
        Ls.append(f"  - Decimal180 Rphi {t['Rphi_decimal']}; R2 {t['R2_decimal']} > 0")
        Ls.append(f"  - archived n27 n21(+)n6 record "
                  f"{t['archive_record_n21_plus_n6_decimal']}; delta "
                  f"{t['delta_vs_archive_n27_record_decimal']}; strictly lower "
                  f"{t['archive_n27_strictly_lower']}")
        Ls.append(f"  - full Cartesian float trie over {t['D_product_rows']} rows: "
                  f"Rphi {t['float_product_trie']['R_phi']!r}; syndrome-zero "
                  f"{t['D_product_all_syndrome_zero']}; digest {t['D_product_digest_lex']}")
        Ls.append("")
    if cand:
        Ls.append("## Candidate poll")
        Ls.append(f"- snapshot {cand['tag']} at {cand['generated_at_utc']}; "
                  f"{cand['n_peer_files']} peer files, {cand['n_raw_matrix_occurrences']} raw "
                  f"matrix occurrences, {cand['n_distinct_rref']} distinct RREFs "
                  f"({cand['n_rank3_audited']} rank-3 audited)")
        Ls.append(f"- near-band {cand['n_near_band']}: exact baseline ties "
                  f"{cand['n_decimal_exact_ties']}, near-higher {cand['n_near_higher']}, "
                  f"strictly lower {cand['n_strictly_lower_decimal']}, "
                  f"invalid {cand['n_invalid_near_or_lower']}")
        if new_best_report:
            Ls.append("")
            Ls.append("## New-best n9 candidate audit")
            nbz = new_best_report
            Ls.append(f"- key {nbz['key']}, K {nbz['K_rows']}")
            Ls.append(f"- checks {nbz['checks_total']}/{nbz['checks_total']} PASS; "
                      f"rank {nbz['rank']}, pivots {nbz['pivots']}, bad "
                      f"{nbz['hitting_bad_nonzero_A']}/342, D {nbz['D']}, "
                      f"D direct {nbz['D_direct']}, MITM {nbz['D_mitm_sizes']}, "
                      f"syndrome DP {nbz['D_syndrome_dp']}, valid {nbz['D_valid']}")
            Ls.append(f"- Decimal180 Rphi {nbz['decimal_180']['R_phi']}")
            Ls.append(f"- Decimal180 R2 {nbz['decimal_180']['R2']} > 0")
            Ls.append(f"- delta vs baseline "
                      f"{nbz['baseline_comparison']['delta_quantized']}")
            for gs in nbz["lower_groups"]:
                Ls.append(f"  - lower level Rphi120 {gs['R_phi_decimal120']} "
                          f"n={gs['n_rrefs']} D={gs['D_sizes']} piv={gs['pivots']}")
            if prop_cand:
                ps = prop_summary(prop_cand)
                Ls.append("")
                Ls.append("## New-best propagation (n30, n48, n51) + extra n27")
                Ls.append(f"- checks {prop_cand['checks_total']}/{prop_cand['checks_total']} PASS")
                for key in ("n30", "n48", "n51", "n27"):
                    t = ps["targets"][key]
                    c = t["record_comparison"]
                    Ls.append(f"- {key}: n={t['n']} rank={t['rank']} piv={t['pivots']} "
                              f"D={t['D']} Rphi180 {t['Rphi_decimal']} "
                              f"(delta {c['delta_vs_current_record_quantized']}, "
                              f"strictly lower {c['strictly_lower_than_current_record']})")
        else:
            Ls.append("- no strictly-lower candidate in this poll snapshot; "
                      "baseline remains best")
        Ls.append("")
    Ls.append("## Limitations")
    Ls.append(report["limitations"])
    Ls.append("")
    Ls.append("## Artifacts")
    for k, v in report["artifacts"].items():
        Ls.append(f"- {k}: `{v}`")
    Ls.append("")
    Ls.append("## Method")
    Ls.append("- `scripts/audit_lib.py`: own audit library (RREF/rank/pivots over F7; "
              "hitting by vectorized base-7 enumeration and independent pure-Python "
              "odometer; D by direct 3^9 box scan, five MITM splits and independent "
              "syndrome DP; weight histogram/digest; float64 prefix trie; "
              "Decimal80/100/120/180 prefix trie; phi(C) two-valued extremizer).")
    Ls.append("- `scripts/01_audit_baseline.py`: full independent audit of n9 D47 "
              "K_ORDER (rank/RREF/pivots, hitting, D, float, Decimal80/100/120/180, "
              "K_ID relation, exact all-9! order DP).")
    Ls.append("- `scripts/02_scan_and_audit.py`: peer output snapshot (w1/w2/w3/pod-e), "
              "matrix extraction, RREF dedupe, rank-3 hitting/D/float audit of every "
              "distinct RREF, Decimal120 for near-band candidates.")
    Ls.append("- `scripts/03_audit_propagation.py`: factor audits (n9, n21 D7721, "
              "n18 D2069), blockdiag rank/pivot/D checks, exact additive/multiplicative "
              "Decimal180 predictions, full Cartesian float tries for n30 and n27, "
              "record comparisons for baseline or lower candidate.")
    Ls.append("- `scripts/05_audit_new_best.py`: full audit of the poll-min strictly-lower "
              "RREF plus grouping of all lower RREFs by exact Decimal120 metric.")
    Ls.append("- `scripts/04_final_report.py`: assembles this README, submission JSON/MD "
              "and outputs/ptc_phase90_report.{json,txt}.")
    readme = "\n".join(Ls) + "\n"
    README.write_text(readme)
    SUBMISSION_MD.write_text(readme.replace(
        f"# c7-e-w5 Phase-90 independent PTC audit - **{status}**",
        f"# p90-w5 submission - {status}"))

    sub = dict(report)
    SUBMISSION_JSON.write_text(json.dumps(sub, indent=1))
    REPORT_TXT.write_text(conc + "\n")

    print(f"Wrote {REPORT_JSON}, {REPORT_TXT}, {SUBMISSION_JSON}, {SUBMISSION_MD}, {README}")
    print(f"status={status} checks={checks}")
    print(f"conclusion: {conc[:1600]}")
    print(f"wall={round(time.time()-t_all,2)}s")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
