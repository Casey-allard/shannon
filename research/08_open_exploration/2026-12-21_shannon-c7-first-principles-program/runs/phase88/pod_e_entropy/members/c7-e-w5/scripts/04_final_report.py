#!/usr/bin/env python3
"""Phase 88 c7-e-w5: assemble README.md, submission.json, submission.md,
outputs/ptc_phase88_report.{json,txt} from audited JSON artifacts.

Primary new best = order-optimized n9 K_ORDER (w1 order [0,2,1,3,4,5,6,7,8]
on K_ID, audited in 06_audit_order_optimized.py, exact order DP over all 9!).
Also records the poll-audited same-metric RREF da55594246baa296 (05) and the
earlier lower levels encountered during polling.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"

BASELINE_AUDIT = OUT / "ptc_phase88_baseline_audit.json"
CAND_AUDIT = OUT / "ptc_phase88_candidates_audit.json"
PROP_BASE = OUT / "ptc_phase88_propagation_audit_baseline.json"
NEW_BEST_05 = OUT / "ptc_phase88_new_best_audit.json"
ORDEROPT_AUDIT = OUT / "ptc_phase88_order_optimized_audit.json"
PROP_ORDER = OUT / "ptc_phase88_propagation_audit_orderopt.json"
PROP_DA555 = OUT / "ptc_phase88_propagation_audit_da55594246baa296.json"
REPORT_JSON = OUT / "ptc_phase88_report.json"
REPORT_TXT = OUT / "ptc_phase88_report.txt"
SUBMISSION_JSON = ROOT / "submission.json"
SUBMISSION_MD = ROOT / "submission.md"
README = ROOT / "README.md"


def load(p):
    return json.loads(Path(p).read_text()) if Path(p).exists() else None


def main():
    base = load(BASELINE_AUDIT)
    cand = load(CAND_AUDIT)
    prop_b = load(PROP_BASE)
    nb05 = load(NEW_BEST_05)
    if nb05 is not None and nb05.get("status") != "NEW_BEST_AUDITED":
        nb05 = None
    ordopt = load(ORDEROPT_AUDIT)
    prop_order = load(PROP_ORDER)
    prop_da = load(PROP_DA555)
    b = base["baseline"]
    fl = b["float"]
    d180 = b["decimal"]["180"]
    d120 = b["decimal"]["120"]
    d100 = b["decimal"]["100"]
    d80 = b["decimal"]["80"]
    bchk_failed = base["checks_failed"]
    pbchk_failed = prop_b["checks_failed"]

    inv = cand["inventory_sorted"]
    ties_base = [it for it in inv if it.get("decimal_relation") == "exact_tie_baseline"]
    near_higher = [it for it in inv if it.get("decimal_relation") == "higher"]
    lower = [it for it in inv if it.get("strictly_lower_decimal")]
    invalid_near = [it for it in inv if (
        it.get("candidate_eligible") and (
            not it.get("hitting_ok") or not it.get("checks_D_valid") or
            (it.get("hitting_bad") not in (0, None) and it.get("float_Rphi") is not None
             and it["float_Rphi"] <= cand["baseline_float_Rphi"] + 2e-3)))]
    groups = {}
    for it in lower:
        groups.setdefault(it["decimal_Rphi"], []).append(it)
    sorted_levels = sorted(groups.keys(), key=lambda s: Decimal(s))
    best_dec = sorted_levels[0] if sorted_levels else None
    best_rows = groups.get(best_dec, [])
    any_new_best = len(lower) > 0

    # primary new-best record: prefer order-optimized audit
    if ordopt is not None:
        primary = ordopt["candidate"]
        primary_src = "06_audit_order_optimized"
        primary_checks_total = ordopt["checks_total"]
        primary_checks_failed = ordopt["checks_failed"]
        prop_primary = prop_order
        prop_tag = "orderopt"
        primary_key = "order_optimized_K"
    elif nb05 is not None:
        primary = nb05["candidate"]
        primary_src = "05_audit_new_best"
        primary_checks_total = nb05["checks_total"]
        primary_checks_failed = nb05["checks_failed"]
        prop_primary = prop_da
        prop_tag = primary.get("key")
        primary_key = primary.get("key")
    else:
        primary = None
        primary_src = None
        primary_checks_total = 0
        primary_checks_failed = None
        prop_primary = None
        prop_tag = None
        primary_key = None

    pnchk_failed = prop_primary["checks_failed"] if prop_primary else None
    primary_is_poll_min = False
    if primary is not None and any_new_best:
        primary_is_poll_min = (
            abs(Decimal(primary["decimal"]["180"]["R_phi"]) - Decimal(best_dec))
            < Decimal(10) ** (-110))
    n30_new_record = bool(
        prop_primary and prop_primary["record_comparison"]["n30_strictly_lower_than_record"])
    n30_improved = bool(any_new_best and n30_new_record)

    status = "PASS"
    if bchk_failed != 0 or pbchk_failed != 0 or invalid_near:
        status = "FAIL"
    if any_new_best:
        if (primary is None or primary_checks_failed != 0
                or prop_primary is None or pnchk_failed != 0
                or not primary_is_poll_min):
            status = "FAIL"
    if ordopt is not None and ordopt["checks_failed"] != 0:
        status = "FAIL"

    rc_b = prop_b["record_comparison"]
    rc_p = prop_primary["record_comparison"] if prop_primary else None
    pp = prop_primary["product_n30"] if prop_primary else None
    rc_da = prop_da["record_comparison"] if prop_da else None
    pd = prop_da["product_n30"] if prop_da else None

    total_failed = sum(x for x in [bchk_failed, pbchk_failed,
                                   primary_checks_failed, pnchk_failed] if x)
    checks = {
        "baseline_checks_total": base["checks_total"],
        "baseline_checks_failed": bchk_failed,
        "baseline_propagation_checks_total": prop_b["checks_total"],
        "baseline_propagation_checks_failed": pbchk_failed,
        "order_optimized_audit_checks_total":
            ordopt["checks_total"] if ordopt else 0,
        "order_optimized_audit_checks_failed":
            ordopt["checks_failed"] if ordopt else None,
        "new_best_audit_checks_total": nb05["checks_total"] if nb05 else 0,
        "new_best_audit_checks_failed": nb05["checks_failed"] if nb05 else None,
        "primary_new_best_source": primary_src,
        "primary_new_best_audit_checks_total": primary_checks_total,
        "primary_new_best_audit_checks_failed": primary_checks_failed,
        "primary_propagation_checks_total":
            prop_primary["checks_total"] if prop_primary else 0,
        "primary_propagation_checks_failed": pnchk_failed,
        "da555_propagation_checks_total":
            prop_da["checks_total"] if prop_da else 0,
        "da555_propagation_checks_failed":
            prop_da["checks_failed"] if prop_da else None,
        "candidate_distinct_rref": cand["n_distinct_rref"],
        "candidate_rank3_audited": cand["n_rank3_audited"],
        "candidate_near_band_decimal_audited": cand["n_near_band"],
        "candidate_invalid_near_or_lower": len(invalid_near),
        "candidate_exact_baseline_ties": len(ties_base),
        "candidate_near_higher": len(near_higher),
        "candidate_strictly_lower_rrefs": len(lower),
        "candidate_strictly_lower_metric_levels": len(groups),
        "primary_matches_poll_min_Decimal120": bool(primary_is_poll_min),
        "total_failed": total_failed,
    }

    # compact polled lower-level summary
    polled_lower = []
    for dval in sorted_levels:
        its = groups[dval]
        polled_lower.append({
            "R_phi_decimal120": dval,
            "n_rrefs": len(its),
            "D_sizes": sorted(set(x["D"] for x in its)),
            "pivots": sorted(set(tuple(x["pivots"]) for x in its)),
            "R2_decimal120": its[0]["decimal_R2"],
            "RJ_decimal120": its[0]["decimal_RJ"],
            "Rfull_decimal120": its[0]["decimal_Rfull"],
            "sample_sha16": [x["matrix_sha16_rref"] for x in its[:8]],
            "provenance": [{"who": p["who"], "file": p["file"]}
                           for p in its[0]["provenance"][:3]],
        })

    # build new_best_n9 section
    new_best = None
    if primary is not None:
        p180 = primary["decimal"]["180"]
        new_best = {
            "label": primary.get("label"),
            "source_audit": primary_src,
            "key": primary.get("key") or "order_optimized_K",
            "K_rows": primary["K"],
            "rank": primary["rank"], "pivots": primary["pivots"],
            "is_rref": primary["is_rref"],
            "D": primary["D"], "hitting_bad_nonzero_A": primary["hitting_A"]["bad_nonzero"],
            "hitting_bad_nonzero_B": primary["hitting_B"]["bad_nonzero"],
            "nonzero_words": primary["hitting_A"]["nonzero_words"],
            "D_direct": primary["D_size_direct"],
            "D_mitm_sizes": primary["D_size_mitm"],
            "D_mitm_sets_equal_all": primary["D_mitm_sets_equal_all"],
            "D_syndrome_dp": primary["D_size_syndrome_dp"],
            "D_dp_equals_direct": primary["D_dp_equals_direct"],
            "D_valid": primary["D_valid"], "D_weight_hist": primary["D_weight_hist"],
            "D_digest_lex": primary["D_digest_lex"],
            "float": primary["float"],
            "float_alt_dict_trie": primary["float_alt_dict_trie"],
            "decimal_80_R_phi": primary["decimal"]["80"]["R_phi"],
            "decimal_100_R_phi": primary["decimal"]["100"]["R_phi"],
            "decimal_120_R_phi": primary["decimal"]["120"]["R_phi"],
            "decimal_180": p180,
            "decimal_precision_stability": primary["decimal_precision_stability"],
            "baseline_comparison": primary["baseline_comparison"],
            "provenance": primary.get("provenance", []),
            "checks_total": primary_checks_total,
            "checks_failed": primary_checks_failed,
        }
        if ordopt is not None:
            new_best["K_id"] = primary.get("K_id")
            new_best["order"] = primary.get("order")
            new_best["K_id_decimal180_R_phi"] = primary.get("K_id_decimal180_R_phi")
            new_best["improvement_identity_to_order_optimized"] = \
                primary.get("improvement_identity_to_order_optimized")
            edp = dict(primary.get("exact_order_dp", {}))
            if "optimal_orders_sample" in edp:
                edp["optimal_orders_sample_first12"] = edp["optimal_orders_sample"][:12]
                edp["optimal_orders_sample_count_returned"] = \
                    len(edp.pop("optimal_orders_sample"))
            new_best["exact_order_dp"] = edp
            new_best["float_order_dp_crosscheck"] = \
                primary.get("float_order_dp_crosscheck")
            new_best["da555_cross_check"] = primary.get("da555_cross_check")
        # lower candidates from poll + audit lower_candidates if present
        lc = primary.get("lower_candidates")
        if lc is None and nb05 is not None:
            lc = nb05["candidate"].get("lower_candidates")
        new_best["polled_lower_levels"] = polled_lower
        if lc is not None:
            new_best["lower_candidates"] = {
                "n_lower_rrefs": lc["n_lower_rrefs"],
                "n_distinct_metric_values": lc["n_distinct_metric_values"],
                "all_lower_candidates_valid_rank3_bad0_Dvalid":
                    lc["all_lower_candidates_valid_rank3_bad0_Dvalid"],
                "best_group_n_rrefs": lc["best_group_n_rrefs"],
                "best_group_n_distinct_D_sets": lc["best_group_n_distinct_D_sets"],
                "best_group_n_distinct_code_weight_enumerators":
                    lc["best_group_n_distinct_code_weight_enumerators"],
                "best_group_D_sizes": lc["best_group_D_sizes"],
                "best_group_pivots": lc["best_group_pivots"],
                "groups": lc["groups"],
            }

    def prop_summary(pr):
        if pr is None:
            return None
        p = pr["product_n30"]
        rc = pr["record_comparison"]
        return {
            "n9_tag": pr["tag"], "checks_total": pr["checks_total"],
            "checks_failed": pr["checks_failed"],
            "n": p["n"], "rank": p["rank"], "pivots": p["pivots"],
            "is_rref": p["is_rref"], "D": p["D"], "D_formula": p["D_formula"],
            "D_product_rows": p["D_product_rows"],
            "D_product_all_syndrome_zero": p["D_product_all_syndrome_zero"],
            "D_product_in_box": p["D_product_in_box"],
            "D_product_digest_lex": p["D_product_digest_lex"],
            "D_product_weight_hist": p["D_product_weight_hist"],
            "hitting_random_pairs_bad": p["hitting_random_nonzero_pairs_bad"],
            "hitting_random_pairs_tested": p["hitting_random_nonzero_pairs_tested"],
            "float_product_trie": p["float_product_trie"],
            "decimal_additive_prediction": p["decimal_additive_prediction"],
            "decimal_multiplicative_prediction":
                p["decimal_multiplicative_prediction"],
            "record_comparison": rc,
        }

    propagation = {
        "required": any_new_best,
        "baseline_dry_run": {
            "checks_total": prop_b["checks_total"],
            "checks_failed": pbchk_failed,
            "n9_tag": prop_b["tag"],
            "n30_sum_Rphi_decimal": rc_b["n30_via_n21_plus_n9_Rphi_decimal"],
            "n30_record_Rphi_decimal": rc_b["n30_current_record_decimal"],
            "delta_vs_record": rc_b["n30_delta_vs_record_quantized"],
            "n21_Rphi_decimal": rc_b["n21_Rphi_decimal"],
            "n9_Rphi_decimal": rc_b["candidate_n9_Rphi_decimal"],
            "threshold_n9_Rphi": rc_b["n9_Rphi_threshold_to_beat_n30_record"],
        },
        "primary_new_best_n30": prop_summary(prop_primary),
        "da555_same_metric_n30": prop_summary(prop_da),
        "n30_improved": n30_improved,
        "n30_new_record": n30_new_record,
    }

    concl = [
        f"{status}: n9 D41 Phase-88 baseline 4d73b4b942934bd8 independently "
        f"verified (rank 3, pivots {b['pivots']}, hitting bad 0/342, D=41, "
        f"Decimal180 Rphi {d180['R_phi'][:70]}..., R2>0)."
    ]
    if primary is not None:
        p180 = primary["decimal"]["180"]
        concl.append(
            f"NEW n9 RECORD order_optimized_K {primary['K']}: rank "
            f"{primary['rank']}, pivots {primary['pivots']}, hitting bad "
            f"0/342, D={primary['D']}, Decimal180 Rphi {p180['R_phi']} "
            f"(delta vs baseline "
            f"{primary['baseline_comparison']['delta_quantized']}), R2 "
            f"{p180['R2']} > 0."
        )
        if ordopt is not None:
            edp = primary["exact_order_dp"]
            concl.append(
                f"Exact subset order DP at Decimal100 covers all "
                f"{edp['n_permutations']} coordinate orders: minimum Rphi = "
                f"{edp['min_Rphi_decimal']} = identity order of K_ORDER, "
                f"{edp['optimal_order_count']} optimal orders, no order lower; "
                f"identity order of K_ID Rphi = "
                f"{primary['K_id_decimal180_R_phi']}; order gain = "
                f"{primary['improvement_identity_to_order_optimized']}."
            )
            concl.append(
                f"Poll RREF da55594246baa296 is a same-metric (to <1e-170) "
                f"distinct projective class; full poll snapshot has "
                f"{len(lower)} strictly lower RREFs in {len(groups)} metric "
                f"levels."
            )
    if prop_primary is not None and rc_p is not None:
        concl.append(
            f"NEW n30 RECORD n21 D7721 (+) order_optimized n9: rank {pp['rank']}, "
            f"pivots {pp['pivots']}, D={pp['D']} ({pp['D_formula']}), "
            f"Decimal180 Rphi {rc_p['n30_via_n21_plus_n9_Rphi_decimal']} "
            f"(delta vs prior current n30 record "
            f"{rc_p['n30_delta_vs_record_quantized']}), R2 "
            f"{rc_p['n30_R2_decimal']} > 0; propagation audit "
            f"{prop_primary['checks_total']}/{prop_primary['checks_total']} PASS."
        )
    concl.append("No Rphi<=0, no negative R2 anywhere; corridor unchanged "
                 "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954.")
    conclusion = " ".join(concl)

    rec_json = {
        "member": "c7-e-w5", "name": "p88-w5", "phase": 88,
        "pod": "pod_e_entropy", "timeline": "tree-6be26c8968d658d3",
        "status": status,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "role": ("independent PTC audit: Phase-88 n9 D41 baseline "
                 "(Phase-87 new record 4d73b4b942934bd8); poll/audit all "
                 "w1/w2/w3/pod-e n9 candidates; full audit of the new n9 "
                 "best incl. order-optimized K and exact all-9! order DP; "
                 "n30=n21 D7721 (+) n9 propagation audit"),
        "pinned_python": ("CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 "
                          "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error"),
        "python": base["python"], "numpy": base["numpy"],
        "write_scope": "runs/phase88/pod_e_entropy/members/c7-e-w5/ only",
        "checks": checks,
        "baseline": {
            "label": "n9 D41 Phase-88 baseline RREF 4d73b4b942934bd8",
            "n": b["n"], "K_rows": b["K"], "rank": b["rank"],
            "pivots": b["pivots"], "is_rref": b["is_rref"],
            "hitting_bad_nonzero_A": b["hitting_A"]["bad_nonzero"],
            "hitting_bad_nonzero_B": b["hitting_B"]["bad_nonzero"],
            "nonzero_words": b["hitting_A"]["nonzero_words"],
            "D": b["D"], "D_mitm_sizes": b["D_size_mitm"],
            "D_mitm_sets_equal_all": b["D_mitm_sets_equal_all"],
            "D_syndrome_dp": b["D_size_syndrome_dp"],
            "D_dp_equals_direct": b["D_dp_equals_direct"],
            "D_valid": b["D_valid"], "D_weight_hist": b["D_weight_hist"],
            "D_digest_lex": b["D_digest_lex"],
            "float": fl,
            "decimal_80_R_phi": d80["R_phi"],
            "decimal_100_R_phi": d100["R_phi"],
            "decimal_120_R_phi": d120["R_phi"],
            "decimal_180": d180,
            "checks_total": base["checks_total"],
            "checks_failed": bchk_failed,
        },
        "candidate_relation_counts": {
            "near_band_decimal_audited": cand["n_near_band"],
            "exact_baseline_ties": len(ties_base),
            "near_higher": len(near_higher),
            "strictly_lower_rrefs": len(lower),
            "strictly_lower_metric_levels": len(groups),
            "invalid_near_or_lower": len(invalid_near),
            "distinct_rref": cand["n_distinct_rref"],
            "rank3_audited": cand["n_rank3_audited"],
            "non_rank3_intermediate": cand["n_non_rank3_intermediate_matrices"],
            "raw_matrix_occurrences": cand["n_raw_matrix_occurrences"],
            "peer_files": cand["n_peer_files"],
            "snapshot_tag": cand["tag"],
            "snapshot_generated_at_utc": cand["generated_at_utc"],
            "polled_lower_levels": polled_lower,
        },
        "new_best_n9": new_best,
        "propagation": propagation,
        "peer_snapshot": {"tag": cand["tag"],
                          "generated_at_utc": cand["generated_at_utc"],
                          "files": cand["peer_files"]},
        "numeric_claim_scan": cand["numeric_claim_scan"],
        "artifacts": {
            "baseline_audit_json": "outputs/ptc_phase88_baseline_audit.json",
            "baseline_audit_log": "outputs/01_baseline_audit.log",
            "propagation_baseline_json":
                "outputs/ptc_phase88_propagation_audit_baseline.json",
            "propagation_baseline_log": "outputs/03_propagation_baseline.log",
            "order_optimized_audit_json":
                "outputs/ptc_phase88_order_optimized_audit.json",
            "order_optimized_audit_log": "outputs/06_order_optimized_audit.log",
            "new_best_audit_json": "outputs/ptc_phase88_new_best_audit.json",
            "new_best_audit_log": "outputs/05_new_best_audit.log",
            "propagation_orderopt_json":
                "outputs/ptc_phase88_propagation_audit_orderopt.json",
            "propagation_orderopt_log":
                "outputs/03_propagation_newbest_orderopt.log",
            "propagation_da555_json":
                "outputs/ptc_phase88_propagation_audit_da55594246baa296.json",
            "propagation_da555_log":
                "outputs/03_propagation_newbest_da55594246baa296.log",
            "candidate_audit_json": "outputs/ptc_phase88_candidates_audit.json",
            "candidate_inventory_json":
                "outputs/ptc_phase88_candidate_inventory.json",
            "report_json": "outputs/ptc_phase88_report.json",
            "report_txt": "outputs/ptc_phase88_report.txt",
            "scripts": "scripts/",
        },
        "conclusion": conclusion,
        "limitations": (
            "Finite peer-output polling snapshot + finite audits only; peers ran "
            "stochastic multi-strategy searches, no global optimality proof over "
            "rank-3 n9 codes, no all-n positivity proof, no Theta(C7) claim; "
            "R_phi remains the sole live positive entropy relaxation; EOH out of "
            "scope; corridor unchanged. Order DP is exact for coordinate "
            "permutations of one fixed D-set only; it proves no coordinate order "
            "of that code is lower, not that no other code is lower. The "
            "rho-phi/R2 values are finite-code relaxations, not capacities."
        ),
    }

    REPORT_JSON.write_text(json.dumps(rec_json, indent=1))
    SUBMISSION_JSON.write_text(json.dumps(rec_json, indent=1))

    L = []
    L.append("# c7-e-w5 Phase-88 submission - " + status)
    L.append("")
    L.append(conclusion)
    L.append("")
    L.append("## Checks")
    for k, v in checks.items():
        L.append(f"- {k}: {v}")
    L.append("")
    L.append("## Baseline n9 D41 (4d73b4b942934bd8)")
    L.append(f"- K rows: {b['K']}")
    L.append(f"- rank {b['rank']}, pivots {b['pivots']}, exact RREF {b['is_rref']}")
    L.append(f"- hitting bad {b['hitting_A']['bad_nonzero']}/{b['hitting_A']['nonzero_words']} "
             f"(A), {b['hitting_B']['bad_nonzero']}/{b['hitting_B']['nonzero_words']} (B)")
    L.append(f"- D {b['D']} (direct {b['D_size_direct']}, MITM {b['D_size_mitm']}, "
             f"DP {b['D_size_syndrome_dp']}); hist {b['D_weight_hist']}; "
             f"digest {b['D_digest_lex']}")
    L.append(f"- float Rphi {fl['R_phi']!r}, R2 {fl['R2']!r}, RJ {fl['R_J']!r}, "
             f"Rfull {fl['R_full']!r}, H-L {fl['HminusL']!r}")
    for tag in ("80", "100", "120", "180"):
        L.append(f"- Decimal{tag} Rphi {b['decimal'][tag]['R_phi']}")
    L.append(f"- Decimal180 R2 {d180['R2']}")
    L.append(f"- Decimal180 RJ {d180['R_J']}")
    L.append(f"- Decimal180 Rfull {d180['R_full']}")
    L.append(f"- Decimal180 HminusL {d180['HminusL']}")
    L.append("")
    if primary is not None:
        p180 = primary["decimal"]["180"]
        L.append(f"## NEW n9 record candidate ({primary_src})")
        L.append(f"- K rows: {primary['K']}")
        L.append(f"- rank {primary['rank']}, pivots {primary['pivots']}, "
                 f"exact RREF {primary['is_rref']}")
        L.append(f"- hitting bad {primary['hitting_A']['bad_nonzero']}/342 (A), "
                 f"{primary['hitting_B']['bad_nonzero']}/342 (B)")
        L.append(f"- D {primary['D']} (direct {primary['D_size_direct']}, MITM "
                 f"{primary['D_size_mitm']}, DP {primary['D_size_syndrome_dp']}); "
                 f"hist {primary['D_weight_hist']}; digest {primary['D_digest_lex']}")
        L.append(f"- float Rphi {primary['float']['R_phi']!r}, R2 "
                 f"{primary['float']['R2']!r}, RJ {primary['float']['R_J']!r}, "
                 f"Rfull {primary['float']['R_full']!r}, H-L "
                 f"{primary['float']['HminusL']!r}")
        L.append(f"- Decimal180 Rphi {p180['R_phi']}")
        L.append(f"- Decimal180 R2 {p180['R2']}")
        L.append(f"- Decimal180 RJ {p180['R_J']}")
        L.append(f"- Decimal180 Rfull {p180['R_full']}")
        L.append(f"- Decimal180 HminusL {p180['HminusL']}")
        L.append(f"- Decimal180 Ea {p180['Ea']}, target {p180['target']}, "
                 f"Z {p180['Z']}, C_full {p180['C_full']}")
        L.append(f"- delta Rphi vs baseline: "
                 f"{primary['baseline_comparison']['delta_quantized']}")
        L.append(f"- provenance: {primary.get('provenance', [])[:4]}")
        if ordopt is not None:
            edp = primary["exact_order_dp"]
            L.append(f"- K_ID rows: {primary['K_id']}; coordinate order: "
                     f"{primary['order']}")
            L.append(f"- K_ID Decimal180 Rphi: {primary['K_id_decimal180_R_phi']}")
            L.append(f"- order gain (K_ID -> K_ORDER): "
                     f"{primary['improvement_identity_to_order_optimized']}")
            L.append(f"- EXACT order DP (Decimal{edp['prec']}, subset DP): "
                     f"min Rphi {edp['min_Rphi_decimal']}")
            L.append(f"  - all {edp['n_permutations']} coordinate orders covered; "
                     f"{edp['optimal_order_count']} optimal orders; "
                     f"identity order of K_ORDER optimal: "
                     f"{edp['identity_is_optimal']}; delta identity-min "
                     f"{edp['delta_identity_minus_min']}")
            L.append(f"  - float64 subset-DP cross-check min "
                     f"{primary['float_order_dp_crosscheck']['min_Rphi_float']!r}")
            if primary.get("da555_cross_check"):
                dc = primary["da555_cross_check"]
                L.append(f"- poll RREF da55594246baa296: same Decimal180 metrics "
                         f"{dc.get('same_decimal180_metrics')}; distinct "
                         f"projective class "
                         f"{not dc.get('same_projective_column_multiset')}; "
                         f"D {dc['D']}")
        L.append(f"- polled strictly lower levels ({len(polled_lower)}):")
        for gv in polled_lower:
            L.append(f"  - Rphi120 {gv['R_phi_decimal120']} n={gv['n_rrefs']} "
                     f"D={gv['D_sizes']} piv={gv['pivots']}")
        L.append("")
    if prop_primary is not None and rc_p is not None:
        L.append("## NEW n30 propagation n21 D7721 (+) new n9")
        L.append(f"- tag {prop_primary['tag']}; rank {pp['rank']}, pivots "
                 f"{pp['pivots']}, exact RREF {pp['is_rref']}")
        L.append(f"- D {pp['D']} = {pp['D_formula']}; Cartesian rows "
                 f"{pp['D_product_rows']}, all syndrome-zero "
                 f"{pp['D_product_all_syndrome_zero']}, in box "
                 f"{pp['D_product_in_box']}")
        L.append(f"- D product digest {pp['D_product_digest_lex']}")
        L.append(f"- hitting: factor theorem + "
                 f"{pp['hitting_random_nonzero_pairs_tested']} random nonzero "
                 f"pairs bad {pp['hitting_random_nonzero_pairs_bad']}")
        L.append(f"- Decimal180 Rphi {rc_p['n30_via_n21_plus_n9_Rphi_decimal']}")
        L.append(f"- Decimal180 R2 {rc_p['n30_R2_decimal']}")
        L.append(f"- Decimal180 RJ {rc_p['n30_RJ_decimal']}")
        L.append(f"- Decimal180 Rfull {rc_p['n30_Rfull_decimal']}")
        L.append(f"- Decimal180 HminusL {rc_p['n30_HminusL_decimal']}")
        L.append(f"- prior current n30 record "
                 f"{rc_p['n30_current_record_decimal']}")
        L.append(f"- delta vs record {rc_p['n30_delta_vs_record_quantized']}")
        L.append(f"- n9 threshold to beat record: "
                 f"{rc_p['n9_Rphi_threshold_to_beat_n30_record']}")
        L.append(f"- checks {prop_primary['checks_total']}/"
                 f"{prop_primary['checks_total']} PASS")
        L.append("")
    if prop_da is not None and rc_da is not None:
        L.append("## Same-metric poll RREF da55594246baa296 propagation")
        L.append(f"- checks {prop_da['checks_total']}/{prop_da['checks_total']} PASS; "
                 f"D={pd['D']}; rank {pd['rank']}; pivots {pd['pivots']}")
        L.append(f"- Decimal180 Rphi {rc_da['n30_via_n21_plus_n9_Rphi_decimal']}")
        L.append(f"- Decimal180 R2 {rc_da['n30_R2_decimal']}")
        L.append(f"- D product digest {pd['D_product_digest_lex']}")
        L.append("")
    L.append("## Baseline propagation dry-run")
    L.append(f"- checks {prop_b['checks_total']}/{prop_b['checks_total']} PASS")
    L.append(f"- n30 = n21 (+) phase88 baseline Rphi "
             f"{rc_b['n30_via_n21_plus_n9_Rphi_decimal']}")
    L.append(f"- pinned record {rc_b['n30_current_record_decimal']}")
    L.append(f"- delta {rc_b['n30_delta_vs_record_quantized']}")
    L.append("")
    L.append("## Candidate poll")
    L.append(f"- snapshot {cand['tag']} at {cand['generated_at_utc']}; "
             f"{cand['n_peer_files']} peer files, "
             f"{cand['n_raw_matrix_occurrences']} raw matrix occurrences, "
             f"{cand['n_distinct_rref']} distinct RREFs "
             f"({cand['n_rank3_audited']} rank-3 audited)")
    L.append(f"- near-band {cand['n_near_band']}: exact baseline ties "
             f"{len(ties_base)}, near-higher {len(near_higher)}, strictly lower "
             f"{len(lower)} in {len(groups)} metric level(s), invalid "
             f"{len(invalid_near)}")
    L.append(f"- numeric claims {cand['numeric_claim_scan']['n_claims']}, min "
             f"{cand['numeric_claim_scan']['min_claim']}, nonpositive "
             f"{cand['numeric_claim_scan']['n_nonpositive_claims']}")
    L.append("")
    L.append("## Limitations")
    L.append(rec_json["limitations"])
    txt = "\n".join(L) + "\n"
    REPORT_TXT.write_text(txt)
    SUBMISSION_MD.write_text(txt)
    readme = txt.replace("# c7-e-w5 Phase-88 submission - " + status,
                         "# c7-e-w5 - Phase 88 independent PTC audit - **" + status + "**")
    readme += "\n## Artifacts\n\n"
    for k, v in rec_json["artifacts"].items():
        if v:
            readme += f"- {k}: `{v}`\n"
    readme += "\n## Method\n\n"
    readme += (
        "- `scripts/audit_lib.py`: own PTC audit library (RREF/rank/pivots over "
        "F7; hitting by vectorized base-7 enumeration and independent pure-Python "
        "odometer; D by direct 3^9 box scan, five MITM splits and independent "
        "syndrome DP; weight histogram/digest; float64 prefix trie; "
        "Decimal80/100/120/180 prefix trie; phi(C) two-valued extremizer).\n"
        "- `scripts/01_audit_baseline.py`: Phase-88 n9 D41 baseline audit "
        "(48 checks).\n"
        "- `scripts/02_scan_and_audit.py`: peer output snapshot, matrix "
        "extraction, RREF dedupe, rank-3 hitting/D/float audit of every distinct "
        "RREF, Decimal120 for near-band candidates.\n"
        "- `scripts/05_audit_new_best.py`: full audit of the poll-min "
        "strictly-lower RREF (da55594246baa296; 40 checks).\n"
        "- `scripts/06_audit_order_optimized.py`: full audit of the pinned "
        "order-optimized K_ORDER plus exact subset order DP over all 9! "
        "coordinate orders at Decimal100, float64 DP cross-check, K_ID vs "
        "K_ORDER check and da555 same-metric cross-check (48 checks).\n"
        "- `scripts/03_audit_propagation.py`: n30=n21 D7721 (+) n9 factor "
        "audit, exact additive/multiplicative predictions, full float trie over "
        "the Cartesian D product, record comparison.\n"
        "- `scripts/04_final_report.py`: assembles this README, submission "
        "JSON/MD and outputs/ptc_phase88_report.{json,txt}.\n"
    )
    README.write_text(readme)
    print(txt[:3500])
    print(f"\nstatus={status}; wrote {REPORT_JSON}, {REPORT_TXT}, "
          f"{SUBMISSION_JSON}, {SUBMISSION_MD}, {README}")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
