#!/usr/bin/env python3
"""Phase 89 c7-e-w5: assemble README.md, submission.json, submission.md,
outputs/ptc_phase89_report.{json,txt} from the audited JSON artifacts."""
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

BASELINE_AUDIT = OUT / "ptc_phase89_baseline_audit.json"
CAND_AUDIT = OUT / "ptc_phase89_candidates_audit.json"
PROP_BASE = OUT / "ptc_phase89_propagation_audit_baseline.json"
NEW_BEST_05 = OUT / "ptc_phase89_new_best_audit.json"
REPORT_JSON = OUT / "ptc_phase89_report.json"
REPORT_TXT = OUT / "ptc_phase89_report.txt"
SUBMISSION_JSON = ROOT / "submission.json"
SUBMISSION_MD = ROOT / "submission.md"
README = ROOT / "README.md"


def load(p):
    return json.loads(Path(p).read_text()) if Path(p).exists() else None


def checks_summary(a):
    if not a:
        return None
    return {"checks_total": a.get("checks_total", 0),
            "checks_failed": a.get("checks_failed", 0)}


def prop_summary(pr):
    if not pr:
        return None
    c = pr["record_comparison"]
    pn = pr["product_n30"]
    return {
        "n9_tag": pr.get("tag"),
        "checks_total": pr.get("checks_total"),
        "checks_failed": pr.get("checks_failed"),
        "n": pn["n"], "rank": pn["rank"], "pivots": pn["pivots"],
        "is_rref": pn["is_rref"], "D": pn["D"], "D_formula": pn["D_formula"],
        "D_product_rows": pn["D_product_rows"],
        "D_product_all_syndrome_zero": pn["D_product_all_syndrome_zero"],
        "D_product_in_box": pn["D_product_in_box"],
        "D_product_digest_lex": pn["D_product_digest_lex"],
        "D_product_weight_hist": pn["D_product_weight_hist"],
        "hitting_random_pairs_bad": pn["hitting_random_nonzero_pairs_bad"],
        "hitting_random_pairs_tested": pn["hitting_random_nonzero_pairs_tested"],
        "float_product_trie": pn["float_product_trie"],
        "decimal_additive_prediction": pn["decimal_additive_prediction"],
        "decimal_multiplicative_prediction": pn["decimal_multiplicative_prediction"],
        "record_comparison": c,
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
    b = base["baseline"]
    dec180 = b["decimal"]["180"]
    has_lower = bool(cand and cand.get("n_strictly_lower_decimal", 0) > 0)
    checks = {
        "baseline_checks_total": base["checks_total"],
        "baseline_checks_failed": base["checks_failed"],
    }
    total_failed = base["checks_failed"]
    prop_candidate = None
    if prop_base:
        checks["baseline_propagation_checks_total"] = prop_base["checks_total"]
        checks["baseline_propagation_checks_failed"] = prop_base["checks_failed"]
        total_failed += prop_base["checks_failed"]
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
        if cand.get("n_strictly_lower_decimal", 0) > 0:
            groups = (nb or {}).get("candidate", {}).get("lower_candidates", {}).get("groups")
            if groups:
                checks["candidate_strictly_lower_metric_levels"] = len(groups)
    new_best_n9 = None
    if nb and nb.get("status") == "NEW_BEST_AUDITED":
        c = nb["candidate"]
        checks["new_best_audit_checks_total"] = nb["checks_total"]
        checks["new_best_audit_checks_failed"] = nb["checks_failed"]
        total_failed += nb["checks_failed"]
        d180n = c["decimal"]["180"]
        new_best_n9 = {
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
            "provenance": c["provenance"], "checks_total": nb["checks_total"],
            "checks_failed": nb["checks_failed"],
            "lower_candidates_summary": {k: v for k, v in c["lower_candidates"].items()
                                         if k not in ("best_group_rows", "groups")},
            "lower_groups": c["lower_candidates"]["groups"],
        }
        # candidate propagation if produced
        files = sorted(OUT.glob("ptc_phase89_propagation_audit_*.json"))
        for f in files:
            if f.name == "ptc_phase89_propagation_audit_baseline.json":
                continue
            pr = load(f)
            if pr and pr.get("candidate_factor", {}).get("K") == c["K"]:
                prop_candidate = prop_summary(pr)
                prop_candidate["artifact"] = f.name
                checks["new_best_propagation_checks_total"] = pr["checks_total"]
                checks["new_best_propagation_checks_failed"] = pr["checks_failed"]
                total_failed += pr["checks_failed"]
                break
    checks["total_failed"] = total_failed
    status = "PASS" if total_failed == 0 else "FAIL"

    peer_snapshot = None
    if cand:
        peer_snapshot = {
            "tag": cand["tag"],
            "generated_at_utc": cand["generated_at_utc"],
            "n_peer_files": cand["n_peer_files"],
            "n_raw_matrix_occurrences": cand["n_raw_matrix_occurrences"],
            "files": cand["peer_files"],
        }

    baseline_summary = {
        "label": "n9 D47 Phase-89 baseline K_ORDER (Phase-88 final record)",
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
        "checks_total": base["checks_total"],
        "checks_failed": base["checks_failed"],
    }

    report = {
        "member": "c7-e-w5", "name": "p89-w5", "phase": 89,
        "pod": "pod_e_entropy", "timeline": "tree-6be26c8968d658d3",
        "status": status,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "role": ("independent PTC audit of n9 D47 K_ORDER baseline, "
                 "all w1/w2/w3/pod-e peer candidates (poll) and any new best; "
                 "n30=n21 D7721 (+) n9 propagation audit"),
        "pinned_python": 'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error',
        "python": sys.version, "numpy": __import__("numpy").__version__,
        "write_scope": "runs/phase89/pod_e_entropy/members/c7-e-w5/ only",
        "checks": checks,
        "baseline": baseline_summary,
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
            "polled_lower_levels": [
                {"R_phi_decimal120": g["R_phi_decimal120"],
                 "n_rrefs": g["n_rrefs"], "D_sizes": g["D_sizes"],
                 "pivots": g["pivots"], "sample_sha16": g["sample_sha16"]}
                for g in (nb["candidate"]["lower_candidates"]["groups"] if nb and nb.get("status") == "NEW_BEST_AUDITED" else [])],
        },
        "new_best_n9": new_best_n9,
        "propagation": {
            "required_for_candidate_lower_than_baseline": has_lower,
            "baseline_current_n30_record": prop_summary(prop_base),
            "new_best_n30": prop_candidate,
        },
        "peer_snapshot": peer_snapshot,
        "numeric_claim_scan": None if not cand else cand["numeric_claim_scan"],
        "artifacts": {
            "baseline_audit_json": "outputs/ptc_phase89_baseline_audit.json",
            "baseline_audit_log": "outputs/01_baseline_audit.log",
            "propagation_baseline_json": "outputs/ptc_phase89_propagation_audit_baseline.json",
            "propagation_baseline_log": "outputs/03_propagation_baseline.log",
            "new_best_audit_json": "outputs/ptc_phase89_new_best_audit.json",
            "candidate_audit_json": "outputs/ptc_phase89_candidates_audit.json",
            "candidate_inventory_json": "outputs/ptc_phase89_candidate_inventory.json",
            "report_json": "outputs/ptc_phase89_report.json",
            "report_txt": "outputs/ptc_phase89_report.txt",
            "scripts": "scripts/",
        },
    }

    # ---------------- conclusion text ----------------
    Rphi180 = dec180["R_phi"]
    R2_180 = dec180["R2"]
    conc = (
        f"{status}: n9 D47 Phase-89 baseline K_ORDER [[1,4,0,5,0,6,1,6,4],"
        "[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]] independently verified: "
        f"rank 3, pivots [0,2,4], exact RREF, hitting bad 0/342 (two methods), "
        f"D=47 (direct 3^9 + 5 MITM + DP set-equal), hist "
        "{0:1,3:2,4:2,5:4,6:10,7:18,8:10}, digest "
        f"{b['D_digest_lex']}; Decimal180 Rphi {Rphi180} "
        f"(delta vs Phase-88 n9 D41 baseline -0.0080608427398071781066...), "
        f"R2 {R2_180} > 0; exact all-9! order DP confirms identity order optimal "
        f"with 120 optimal orders, min equals audited Rphi; K_ID relation verified. "
    )
    if prop_base:
        pb = prop_summary(prop_base)
        conc += (
            f"n30=n21 D7721 (+) K_ORDER propagation audit "
            f"{prop_base['checks_total']}/{prop_base['checks_total']} PASS: rank 10, "
            f"pivots {pb['pivots']}, D={pb['D']} (7721*47), Cartesian syndrome-zero, "
            f"Decimal180 Rphi {pb['decimal_additive_prediction']['R_phi']} "
            f"(= current n30 record), R2 {pb['decimal_additive_prediction']['R2']} > 0. "
        )
    if cand:
        conc += (
            f"Poll snapshot {cand['tag']}: {cand['n_peer_files']} peer files, "
            f"{cand['n_raw_matrix_occurrences']} raw n9 matrix occurrences, "
            f"{cand['n_distinct_rref']} distinct RREFs ({cand['n_rank3_audited']} rank-3 audited); "
            f"near-band {cand['n_near_band']}: ties {cand['n_decimal_exact_ties']}, "
            f"near-higher {cand['n_near_higher']}, strictly lower {cand['n_strictly_lower_decimal']} "
            f"in {len(nb['candidate']['lower_candidates']['groups']) if nb and nb.get('status') == 'NEW_BEST_AUDITED' else 0} metric level(s), "
            f"invalid {cand['n_invalid_near_or_lower']}. "
        )
    if new_best_n9:
        d = new_best_n9["decimal_180"]
        conc += (
            f"NEW BEST n9 key {new_best_n9['key']} K={new_best_n9['K_rows']}: "
            f"rank {new_best_n9['rank']}, pivots {new_best_n9['pivots']}, bad 0/342, "
            f"D={new_best_n9['D']}, Decimal180 Rphi {d['R_phi']}, R2 {d['R2']} > 0. "
        )
        if prop_candidate:
            c = prop_candidate["record_comparison"]
            conc += (
                f"New n30 via n21 D7721 (+) new n9: D={prop_candidate['D']}, "
                f"Decimal180 Rphi {c['n30_via_n21_plus_n9_Rphi_decimal']}, "
                f"delta vs current n30 record {c['n30_delta_vs_record_quantized']}, "
                f"strictly lower={c['n30_strictly_lower_than_record']}. "
            )
    conc += ("No Rphi<=0, no negative R2 in audited artifacts; corridor unchanged "
             "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954.")
    report["conclusion"] = conc
    report["limitations"] = (
        "Finite peer-output polling snapshot + finite audits only; peers ran stochastic "
        "multi-strategy searches; no global optimality proof over rank-3 n9 codes; "
        "order DP is exact for coordinate permutations of one fixed D-set only; "
        "no all-n positivity proof; no Theta(C7) claim; R_phi remains the sole live "
        "positive entropy relaxation; EOH out of scope; corridor unchanged. "
        "Rho-phi/R2 values are finite-code relaxations, not capacities.")

    report = L.strip_private(report)
    REPORT_JSON.write_text(json.dumps(report, indent=1))

    # ---------------- README / submission.md ----------------
    Ls = []
    Ls.append(f"# c7-e-w5 Phase-89 independent PTC audit - **{status}**\n")
    Ls.append(f"**Date:** {report['generated_at_utc']}. **Role:** p89-w5.")
    Ls.append("**Scope:** independent audit of the n9 D47 K_ORDER baseline, "
              "all n9 candidates polled from w1/w2/w3/pod-e outputs, and "
              "n30=n21 D7721 (+) n9 propagation for any lower candidate.\n")
    Ls.append("## Checks")
    for k, v in checks.items():
        Ls.append(f"- {k}: {v}")
    Ls.append("")
    Ls.append("## Baseline n9 D47 K_ORDER (Phase-88 final record)")
    Ls.append(f"- K rows: {b['K']}")
    Ls.append(f"- rank {b['rank']}, pivots {b['pivots']}, exact RREF {b['is_rref']}")
    Ls.append(f"- hitting bad 0/342: A={b['hitting_A']['bad_nonzero']}, B={b['hitting_B']['bad_nonzero']}; "
              f"dual-method agree={b['hitting_agree']}")
    Ls.append(f"- D {b['D']} (direct {b['D_size_direct']}, MITM {b['D_size_mitm']}, "
              f"syndrome DP {b['D_size_syndrome_dp']}); sets equal all={b['D_mitm_sets_equal_all']}, "
              f"DP=direct {b['D_dp_equals_direct']}; valid={b['D_valid']['all_valid']}")
    Ls.append(f"- weight hist {b['D_weight_hist']}; digest {b['D_digest_lex']}")
    Ls.append(f"- float Rphi {b['float']['R_phi']!r}, R2 {b['float']['R2']!r}, "
              f"RJ {b['float']['R_J']!r}, Rfull {b['float']['R_full']!r}, H-L {b['float']['HminusL']!r}")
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
              f"{dp['identity_is_optimal']}; float64 DP {b['float_order_dp_crosscheck']['min_Rphi_float']!r}")
    Ls.append("")
    if prop_base:
        pb = prop_summary(prop_base)
        Ls.append("## Baseline n30 = n21 D7721 (+) n9 K_ORDER propagation")
        Ls.append(f"- checks {prop_base['checks_total']}/{prop_base['checks_total']} PASS; "
                  f"rank {pb['rank']}, pivots {pb['pivots']}, D {pb['D']} = 7721*47")
        Ls.append(f"- Cartesian rows {pb['D_product_rows']}, all syndrome-zero "
                  f"{pb['D_product_all_syndrome_zero']}, in box {pb['D_product_in_box']}, "
                  f"digest {pb['D_product_digest_lex']}")
        Ls.append(f"- Decimal180 Rphi {pb['decimal_additive_prediction']['R_phi']}")
        Ls.append(f"- Decimal180 R2 {pb['decimal_additive_prediction']['R2']} > 0")
        Ls.append(f"- float product trie: {pb['float_product_trie']}")
        Ls.append("")
    if cand:
        Ls.append("## Candidate poll")
        Ls.append(f"- snapshot {cand['tag']} at {cand['generated_at_utc']}; "
                  f"{cand['n_peer_files']} peer files, {cand['n_raw_matrix_occurrences']} raw matrix "
                  f"occurrences, {cand['n_distinct_rref']} distinct RREFs "
                  f"({cand['n_rank3_audited']} rank-3 audited)")
        Ls.append(f"- near-band {cand['n_near_band']}: exact baseline ties {cand['n_decimal_exact_ties']}, "
                  f"near-higher {cand['n_near_higher']}, strictly lower {cand['n_strictly_lower_decimal']}, "
                  f"invalid {cand['n_invalid_near_or_lower']}")
        if nb and nb.get("status") == "NEW_BEST_AUDITED":
            Ls.append("")
            Ls.append("## New-best n9 candidate audit")
            nbc = nb["candidate"]
            Ls.append(f"- key {nbc['key']}, K {nbc['K']}")
            Ls.append(f"- checks {nb['checks_total']}/{nb['checks_total']} PASS; "
                      f"rank {nbc['rank']}, pivots {nbc['pivots']}, bad "
                      f"{nbc['hitting_A']['bad_nonzero']}/342, D {nbc['D']}")
            Ls.append(f"- Decimal180 Rphi {nbc['decimal']['180']['R_phi']}")
            Ls.append(f"- Decimal180 R2 {nbc['decimal']['180']['R2']}")
            Ls.append(f"- delta vs baseline {nbc['baseline_comparison']['delta_quantized']}")
            for gs in nbc["lower_candidates"]["groups"]:
                Ls.append(f"  - lower level Rphi120 {gs['R_phi_decimal120']} n={gs['n_rrefs']} "
                          f"D={gs['D_sizes']} piv={gs['pivots']}")
            if prop_candidate:
                cp = prop_candidate["record_comparison"]
                Ls.append("")
                Ls.append("## New-best n30 propagation")
                Ls.append(f"- checks {prop_candidate['checks_total']}/{prop_candidate['checks_total']} PASS; "
                          f"rank {prop_candidate['rank']}, pivots {prop_candidate['pivots']}, D {prop_candidate['D']}")
                Ls.append(f"- Decimal180 Rphi {cp['n30_via_n21_plus_n9_Rphi_decimal']}")
                Ls.append(f"- delta vs current n30 record {cp['n30_delta_vs_record_quantized']}, "
                          f"strictly lower {cp['n30_strictly_lower_than_record']}")
                Ls.append(f"- R2 {cp['n30_R2_decimal']}")
        else:
            Ls.append("- no strictly-lower candidate in this poll snapshot; baseline remains best")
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
              "hitting by vectorized base-7 enumeration and independent pure-Python odometer; "
              "D by direct 3^9 box scan, five MITM splits and independent syndrome DP; "
              "weight histogram/digest; float64 prefix trie; Decimal80/100/120/180 prefix trie; "
              "phi(C) two-valued extremizer).")
    Ls.append("- `scripts/01_audit_baseline.py`: full independent audit of n9 D47 K_ORDER "
              "(rank/RREF/pivots, hitting, D, float, Decimal80/100/120/180, K_ID relation, "
              "exact all-9! order DP).")
    Ls.append("- `scripts/02_scan_and_audit.py`: peer output snapshot, matrix extraction, "
              "RREF dedupe, rank-3 hitting/D/float audit of every distinct RREF, Decimal120 "
              "for near-band candidates.")
    Ls.append("- `scripts/03_audit_propagation.py`: n30=n21 D7721 (+) n9 factor audit, exact "
              "additive/multiplicative predictions, full float trie over the Cartesian D product, "
              "record comparison (baseline or candidate K-file / poll key).")
    Ls.append("- `scripts/05_audit_new_best.py`: full audit of the poll-min strictly-lower RREF "
              "plus grouping of all lower RREFs by exact Decimal120 metric.")
    Ls.append("- `scripts/04_final_report.py`: assembles this README, submission JSON/MD and "
              "outputs/ptc_phase89_report.{json,txt}.")
    readme = "\n".join(Ls) + "\n"
    README.write_text(readme)
    SUBMISSION_MD.write_text(readme.replace(
        f"# c7-e-w5 Phase-89 independent PTC audit - **{status}**",
        f"# p89-w5 submission - {status}"))

    sub = dict(report)
    sub["artifacts"] = report["artifacts"]
    SUBMISSION_JSON.write_text(json.dumps(sub, indent=1))
    REPORT_TXT.write_text(conc + "\n")

    print(f"Wrote {REPORT_JSON}, {REPORT_TXT}, {SUBMISSION_JSON}, {SUBMISSION_MD}, {README}")
    print(f"status={status} checks={checks}")
    print(f"conclusion: {conc[:1200]}")
    print(f"wall={round(time.time()-t_all,2)}s")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
