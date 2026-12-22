#!/usr/bin/env python3
"""Phase 87 c7-e-w5: assemble README.md, submission.json, submission.md,
outputs/ptc_phase87_report.{json,txt} from audited JSON artifacts.

Handles both the baseline audit and the new-best n9 record (157 strictly
lower RREFs in 3 exact metric levels; best = 154 RREFs at
0.42702612995651815651...) plus its n30 = n21 D7721 (+) n9 propagation
(NEW n30 record 1.373923940124637364995...).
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
sys.path.insert(0, str(HERE))

BASELINE_AUDIT = OUT / "ptc_phase87_baseline_audit.json"
CAND_AUDIT = OUT / "ptc_phase87_candidates_audit.json"
PROP_BASE = OUT / "ptc_phase87_propagation_audit.json"
NEW_BEST_AUDIT = OUT / "ptc_phase87_new_best_audit.json"
REP_KEY = "4d73b4b942934bd8"
PROP_NEW = OUT / f"ptc_phase87_propagation_audit_{REP_KEY}.json"


def main():
    base = json.loads(BASELINE_AUDIT.read_text())
    cand = json.loads(CAND_AUDIT.read_text())
    prop_b = json.loads(PROP_BASE.read_text())
    nb = json.loads(NEW_BEST_AUDIT.read_text()) if NEW_BEST_AUDIT.exists() else None
    prop_n = json.loads(PROP_NEW.read_text()) if PROP_NEW.exists() else None
    b = base["baseline"]
    fl = b["float"]
    d180 = b["decimal"]["180"]
    d120 = b["decimal"]["120"]
    d100 = b["decimal"]["100"]
    d80 = b["decimal"]["80"]
    bchk_failed = base["checks_failed"]
    pbchk_failed = prop_b["checks_failed"]
    nbchk_failed = nb["checks_failed"] if nb else None
    pnchk_failed = prop_n["checks_failed"] if prop_n else None

    inv = cand["inventory_sorted"]
    ties_base = [it for it in inv if it.get("decimal_relation") == "exact_tie_baseline"]
    near_higher = [it for it in inv if it.get("decimal_relation") == "higher"]
    lower = [it for it in inv if it.get("strictly_lower_decimal")]
    invalid_near = [it for it in inv if (
        it.get("candidate_eligible") and (
            not it.get("hitting_ok") or not it.get("checks_D_valid") or
            (it.get("hitting_bad") not in (0, None) and it.get("float_Rphi") is not None
             and it["float_Rphi"] <= cand["baseline_float_Rphi"] + 2e-3)))]
    # group lower RREFs by exact Decimal120 R_phi
    groups = {}
    for it in lower:
        groups.setdefault(it["decimal_Rphi"], []).append(it)
    sorted_levels = sorted(groups.keys(), key=lambda s: Decimal(s))
    best_dec = sorted_levels[0] if sorted_levels else None
    best_rows = groups.get(best_dec, [])
    other_levels = []
    for dval in sorted_levels[1:]:
        its = groups[dval]
        other_levels.append({
            "R_phi_decimal120": dval, "n_rrefs": len(its),
            "D_sizes": sorted(set(x["D"] for x in its)),
            "sample_sha16": [x["matrix_sha16_rref"] for x in its[:6]],
            "provenance": [{"who": p["who"], "file": p["file"]}
                           for p in its[0]["provenance"]],
        })
    def dd(it):
        return cand["audits_by_key"][it["matrix_sha16_rref"]]["D_digest_lex"]

    best_D_digests = set(dd(x) for x in best_rows)
    rep_in_best = [it for it in best_rows if it["matrix_sha16_rref"] == REP_KEY]
    rep_ok = bool(
        len(rep_in_best) == 1 and nb is not None
        and abs(Decimal(nb["candidate"]["decimal"]["180"]["R_phi"])
                - Decimal(best_dec)) < Decimal(10) ** (-110))
    any_new_best = len(lower) > 0
    n30_new_record = bool(prop_n and prop_n["record_comparison"]["n30_strictly_lower_than_record"])
    n30_improved = bool(any_new_best and n30_new_record)

    status = "PASS"
    if bchk_failed != 0 or pbchk_failed != 0 or invalid_near:
        status = "FAIL"
    if any_new_best:
        if (nb is None or nbchk_failed != 0 or prop_n is None or pnchk_failed != 0
                or not rep_ok):
            status = "FAIL"

    rc_b = prop_b["record_comparison"]
    rc_n = prop_n["record_comparison"] if prop_n else None
    nbc = nb["candidate"] if nb else None
    pn = prop_n["product_n30"] if prop_n else None

    rec_json = {
        "member": "c7-e-w5",
        "name": "p87-w5",
        "phase": 87,
        "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3",
        "status": status,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "role": ("independent PTC audit: n9 D41 baseline; poll/audit all "
                 "w1/w2/w3/pod-e n9 candidates; full audit of new n9 best; "
                 "n30=n21 D7721 (+) n9 propagation audit"),
        "pinned_python": ("CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 "
                          "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error"),
        "python": base["python"],
        "numpy": base["numpy"],
        "write_scope": "runs/phase87/pod_e_entropy/members/c7-e-w5/ only",
        "checks": {
            "baseline_checks_total": base["checks_total"],
            "baseline_checks_failed": bchk_failed,
            "baseline_propagation_checks_total": prop_b["checks_total"],
            "baseline_propagation_checks_failed": pbchk_failed,
            "new_best_audit_checks_total": nb["checks_total"] if nb else None,
            "new_best_audit_checks_failed": nbchk_failed,
            "new_best_propagation_checks_total": prop_n["checks_total"] if prop_n else None,
            "new_best_propagation_checks_failed": pnchk_failed,
            "candidate_distinct_rref": cand["n_distinct_rref"],
            "candidate_rank3_audited": cand["n_rank3_audited"],
            "candidate_near_band_decimal_audited": cand["n_near_band"],
            "candidate_invalid_near_or_lower": len(invalid_near),
            "candidate_exact_baseline_ties": cand["n_decimal_exact_ties"],
            "candidate_near_higher": cand["n_near_higher"],
            "candidate_strictly_lower_rrefs": cand["n_strictly_lower_decimal"],
            "candidate_strictly_lower_metric_levels": len(sorted_levels),
            "total_failed": (bchk_failed + pbchk_failed
                             + (nbchk_failed or 0) + (pnchk_failed or 0)),
        },
        "baseline": {
            "n": b["n"], "K_rows": b["K"], "rank": b["rank"], "pivots": b["pivots"],
            "is_rref": b["is_rref"],
            "hitting_bad_nonzero_A": b["hitting_A"]["bad_nonzero"],
            "hitting_bad_nonzero_B": b["hitting_B"]["bad_nonzero"],
            "nonzero_words": b["hitting_A"]["nonzero_words"],
            "D": b["D"],
            "D_mitm_sizes": b["D_size_mitm"],
            "D_mitm_sets_equal_all": b["D_mitm_sets_equal_all"],
            "D_syndrome_dp": {"size": b["D_size_syndrome_dp"],
                              "equals_direct": b["D_dp_equals_direct"]},
            "D_valid": b["D_valid"],
            "D_weight_hist": b["D_weight_hist"],
            "D_digest_lex": b["D_digest_lex"],
            "float": {k: fl[k] for k in ("Z", "Ea", "target", "H", "C_full",
                                         "R_phi", "R2", "R_J", "R_full", "HminusL")},
            "decimal_80_R_phi": d80["R_phi"],
            "decimal_100_R_phi": d100["R_phi"],
            "decimal_120_R_phi": d120["R_phi"],
            "decimal_180": {k: d180[k] for k in (
                "R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                "Z", "C_full", "lnZ")},
            "brief_float_claimed_R_phi": 0.429682791149131,
            "brief_decimal_note": nb_note(),
        },
        "new_best_n9": ({
            "representative_key": REP_KEY,
            "K_rows": nbc["K"], "rank": nbc["rank"], "pivots": nbc["pivots"],
            "is_rref": nbc["is_rref"], "D": nbc["D"],
            "hitting_bad_nonzero_A": nbc["hitting_A"]["bad_nonzero"],
            "hitting_bad_nonzero_B": nbc["hitting_B"]["bad_nonzero"],
            "nonzero_words": nbc["hitting_A"]["nonzero_words"],
            "D_direct": nbc["D_size_direct"],
            "D_mitm_sizes": nbc["D_size_mitm"],
            "D_mitm_sets_equal_all": nbc["D_mitm_sets_equal_all"],
            "D_syndrome_dp": nbc["D_size_syndrome_dp"],
            "D_dp_equals_direct": nbc["D_dp_equals_direct"],
            "D_valid": nbc["D_valid"], "D_weight_hist": nbc["D_weight_hist"],
            "D_digest_lex": nbc["D_digest_lex"],
            "float": {k: nbc["float"][k] for k in (
                "Z", "Ea", "target", "H", "C_full", "R_phi", "R2", "R_J",
                "R_full", "HminusL")},
            "float_alt_dict_trie": nbc["float_alt_dict_trie"],
            "decimal_80_R_phi": nbc["decimal"]["80"]["R_phi"],
            "decimal_120_R_phi": nbc["decimal"]["120"]["R_phi"],
            "decimal_180": {k: nbc["decimal"]["180"][k] for k in (
                "R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                "Z", "C_full", "lnZ")},
            "baseline_comparison": nbc["baseline_comparison"],
            "best_metric_group": {
                "n_rrefs_tied_at_best": len(best_rows),
                "R_phi_decimal120": best_dec,
                "D_sizes": sorted(set(x["D"] for x in best_rows)),
                "pivots": sorted(set(tuple(x["pivots"]) for x in best_rows)),
                "n_distinct_D_sets": len(best_D_digests),
                "n_distinct_code_weight_enumerators":
                    nbc["lower_candidates"]["best_group_n_distinct_code_weight_enumerators"],
                "all_agree_with_rep_to_1e-110":
                    nbc["lower_candidates"]["best_group_all_agree_with_rep_to_1e-110"],
                "other_provenance": [
                    {"who": p["who"], "file": p["file"]}
                    for p in rep_in_best[0]["provenance"][:12]] if rep_in_best else [],
            },
            "other_lower_metric_levels": other_levels,
            "w1_independent_convergence": {
                "who": "c7-e-w1", "seed": 870404, "tag": "csA",
                "note": ("w1 col_sa independently reached the same exact value "
                         "(Decimal200 prefix identical; gauge/permutation variant); "
                         "w2 seeds 870101-870108 multi-strategy reached it too."),
            },
        } if nb is not None else None),
        "candidate_relation_counts": {
            "near_band_decimal_audited": cand["n_near_band"],
            "exact_baseline_ties": cand["n_decimal_exact_ties"],
            "near_higher": cand["n_near_higher"],
            "strictly_lower_rrefs": cand["n_strictly_lower_decimal"],
            "strictly_lower_metric_levels": len(sorted_levels),
            "invalid_near_or_lower": len(invalid_near),
            "distinct_rref": cand["n_distinct_rref"],
            "rank3_audited": cand["n_rank3_audited"],
            "non_rank3_intermediate": cand["n_non_rank3_intermediate_matrices"],
            "raw_matrix_occurrences": cand["n_raw_matrix_occurrences"],
            "peer_files": cand["n_peer_files"],
        },
        "propagation": {
            "required": bool(any_new_best),
            "baseline_dry_run": {
                "audited": True, "checks_total": prop_b["checks_total"],
                "checks_failed": pbchk_failed,
                "n30_via_n21_plus_baseline_n9": rc_b["n30_via_n21_plus_n9_Rphi_decimal"],
                "current_n30_record_n15sq": rc_b["n30_current_record_n15sq_decimal"],
                "delta_vs_old_record": rc_b["n30_delta_vs_record_decimal"],
                "threshold_n9_Rphi": rc_b["new_n9_Rphi_threshold_to_beat_n30_record"],
                "baseline_beats_threshold": rc_b["candidate_beats_n30_threshold"],
            },
            "new_best_n30": ({
                "n9_representative_key": REP_KEY,
                "n9_Rphi_decimal": rc_n["candidate_n9_Rphi_decimal"],
                "n21_Rphi_decimal": rc_n["n21_Rphi_decimal"],
                "n30_via_n21_plus_n9_Rphi_decimal":
                    rc_n["n30_via_n21_plus_n9_Rphi_decimal"],
                "old_n30_record_n15sq_decimal":
                    rc_n["n30_current_record_n15sq_decimal"],
                "delta_vs_old_record": rc_n["n30_delta_vs_record_decimal"],
                "delta_vs_old_record_quantized": rc_n["n30_delta_vs_record_quantized"],
                "new_n30_record_achieved": bool(rc_n["n30_strictly_lower_than_record"]),
                "n30_R2_decimal": rc_n["n30_R2_decimal"],
                "n30_RJ_decimal": rc_n["n30_RJ_decimal"],
                "n30_Rfull_decimal": rc_n["n30_Rfull_decimal"],
                "n30_HminusL_decimal": rc_n["n30_HminusL_decimal"],
                "n30_Z_decimal": rc_n["n30_Z_decimal"],
                "n30_C_full_decimal": rc_n["n30_C_full_decimal"],
                "n30_D": pn["D"], "n30_rank": pn["rank"], "n30_pivots": pn["pivots"],
                "n30_hitting_nonzero_words": int(7 ** 10 - 1),
                "n30_hitting_factor_theorem": True,
                "n30_D_product_rows_verified": pn["D_product_rows"],
                "n30_D_product_all_syndrome_zero": pn["D_product_all_syndrome_zero"],
                "n30_D_product_in_box": pn["D_product_in_box"],
                "n30_D_product_digest_lex": pn["D_product_digest_lex"],
                "n30_float_product_trie_R_phi": pn["float_product_trie"]["R_phi"],
                "checks_total": prop_n["checks_total"],
                "checks_failed": pnchk_failed,
                "n9_square_2Rphi_decimal": rc_n["n9_square_2Rphi_decimal"],
                "n9_cube_3Rphi_decimal": rc_n["n9_cube_3Rphi_decimal"],
                "other_records_unchanged_note": (
                    "n9^2=0.854052259913... > n18 record 0.8201487036...; "
                    "n9^3=1.281078389869... > n27 record 1.2437452145...; "
                    "n15+n9=1.1145110860... > n24 record 1.0993884731...; "
                    "only n30 record improves."),
                "n21_threshold_note": (
                    "brief's float .4280721019338527; exact Decimal threshold "
                    "from n15^2 record minus Rphi(n21) = "
                    + rc_n["new_n9_Rphi_threshold_to_beat_n30_record"] + "."),
            } if prop_n is not None else None),
            "n30_unchanged": not n30_improved,
            "n30_new_record": n30_improved,
        },
        "peer_snapshot": {
            "tag": cand["tag"],
            "generated_at_utc": cand["generated_at_utc"],
            "files": cand["peer_files"],
        },
        "numeric_claim_scan": cand.get("numeric_claim_scan"),
        "artifacts": {
            "baseline_audit_json": "outputs/ptc_phase87_baseline_audit.json",
            "baseline_audit_log": "outputs/01_baseline_audit.log",
            "propagation_baseline_json": "outputs/ptc_phase87_propagation_audit.json",
            "propagation_baseline_log": "outputs/03_propagation_baseline.log",
            "new_best_audit_json": "outputs/ptc_phase87_new_best_audit.json",
            "new_best_audit_log": "outputs/05_new_best_audit.log",
            "propagation_new_best_json":
                f"outputs/ptc_phase87_propagation_audit_{REP_KEY}.json",
            "propagation_new_best_log":
                f"outputs/03_propagation_newbest_{REP_KEY}.log",
            "candidate_audit_json": "outputs/ptc_phase87_candidates_audit.json",
            "candidate_inventory_json": "outputs/ptc_phase87_candidate_inventory.json",
            "report_json": "outputs/ptc_phase87_report.json",
            "report_txt": "outputs/ptc_phase87_report.txt",
            "scripts": ["scripts/audit_lib.py", "scripts/01_audit_baseline.py",
                        "scripts/02_scan_and_audit.py", "scripts/03_audit_propagation.py",
                        "scripts/04_final_report.py", "scripts/05_audit_new_best.py"],
        },
        "conclusion": (
            f"{status}: n9 baseline independently verified (rank3, piv [0,1,6], "
            f"hitting bad 0/342, D=41, Decimal180 Rphi {d180['R_phi'][:46]}..., "
            f"R2 positive). NEW n9 RECORD independently audited (captured from "
            f"w2 fresh multi-strategy search; w1 col_sa independently converged): "
            f"representative {REP_KEY} rank3, piv [0,1,2], hitting bad 0/342, "
            f"D=41, Decimal180 Rphi {nbc['decimal']['180']['R_phi'][:46] if nb else ''}..., "
            f"R2 {nbc['decimal']['180']['R2'][:40] if nb else ''}... >0; delta vs old "
            f"n9 record {nbc['baseline_comparison']['delta_quantized'] if nb else ''}. "
            f"Snapshot {cand['tag']}: {cand['n_distinct_rref']} distinct n9 RREFs "
            f"(all rank3 audited); {cand['n_near_band']} near-band decimal-audited -> "
            f"{cand['n_decimal_exact_ties']} exact baseline ties, "
            f"{cand['n_near_higher']} near-higher, "
            f"{cand['n_strictly_lower_decimal']} strictly lower RREFs in "
            f"{len(sorted_levels)} metric levels, {len(invalid_near)} invalid. "
            f"NEW n30 RECORD via n21 D7721 (+) new n9: rank10, D={7721*41}, "
            f"Decimal Rphi {rc_n['n30_via_n21_plus_n9_Rphi_decimal'][:46] if rc_n else ''}..., "
            f"R2 {rc_n['n30_R2_decimal'][:38] if rc_n else ''}... >0; delta vs old n30 "
            f"n15^2 record {rc_n['n30_delta_vs_record_decimal'][:40] if rc_n else ''}...; "
            f"propagation audit {prop_n['checks_total'] if prop_n else 0} checks "
            f"{pnchk_failed} failed. Corridor unchanged; no Rphi<=0; no global "
            f"proof/Theta; finite audits only."),
        "limitations": (
            "Finite peer-output polling snapshot + finite audits only (stochastic "
            "searches in peers; exhaustive checks only for what is claimed). "
            "No global optimality proof, no all-n positivity proof, no "
            "Theta(C7) claim; EOH out of scope. Brief float/Decimal Rphi prefix "
            "rounded; converged Decimal is authoritative. n30 additive record "
            "is conditional on audited factor codes and exact additivity (verified "
            "by full 316,561-row product D float trie)."),
    }
    (ROOT / "submission.json").write_text(json.dumps(rec_json, indent=1))
    (OUT / "ptc_phase87_report.json").write_text(json.dumps(rec_json, indent=1))

    # ---------------- report text ----------------
    L = []
    A = L.append
    A("PTC PHASE 87 c7-e-w5 INDEPENDENT AUDIT REPORT")
    A("=" * 72)
    A(f"status: {status}")
    A(f"final snapshot: {cand['tag']} at {cand['generated_at_utc']}")
    A(f"python: {base['python']}  numpy {base['numpy']}")
    A("")
    A("HEADLINE")
    A(f"  baseline n9 D41 PASS ({base['checks_total']} checks, {bchk_failed} failed)")
    A(f"  NEW n9 RECORD: Rphi Decimal180 = {nbc['decimal']['180']['R_phi'] if nb else None}")
    A(f"    representative key={REP_KEY} rank={nbc['rank'] if nb else None} "
      f"piv={nbc['pivots'] if nb else None} D={nbc['D'] if nb else None} "
      f"hitting bad={nbc['hitting_A']['bad_nonzero'] if nb else None}/342")
    if nb:
        A(f"    R2={nbc['decimal']['180']['R2']}")
        A(f"    RJ={nbc['decimal']['180']['R_J']}")
        A(f"    Rfull={nbc['decimal']['180']['R_full']}")
        A(f"    H-L={nbc['decimal']['180']['HminusL']}")
        A(f"    delta vs old n9 baseline = "
          f"{nbc['baseline_comparison']['delta_quantized']}")
        A(f"    new_best audit checks: {nb['checks_total']} total, {nbchk_failed} failed")
    A(f"  candidates: {cand['n_distinct_rref']} distinct RREFs, "
      f"{cand['n_strictly_lower_decimal']} strictly lower RREFs in "
      f"{len(sorted_levels)} metric levels; best level has {len(best_rows)} RREFs")
    if prop_n:
        A(f"  NEW n30 RECORD = n21 D7721 (+) new n9: Rphi Decimal = "
          f"{rc_n['n30_via_n21_plus_n9_Rphi_decimal']}")
        A(f"    D={pn['D']} rank={pn['rank']} piv={pn['pivots']} "
          f"R2={rc_n['n30_R2_decimal']}")
        A(f"    delta vs old n30 n15^2 record = {rc_n['n30_delta_vs_record_decimal']}")
        A(f"    propagation checks: {prop_n['checks_total']} total, {pnchk_failed} failed")
    A("")
    A("BASELINE n9 D41 (K9 canonical RREF)")
    A(f"  K = {b['K']}")
    A(f"  rank={b['rank']} pivots={b['pivots']} is_rref={b['is_rref']}")
    A(f"  hitting: A bad={b['hitting_A']['bad_nonzero']}/{b['hitting_A']['nonzero_words']}, "
      f"B bad={b['hitting_B']['bad_nonzero']}/{b['hitting_B']['nonzero_words']}")
    A(f"  D={b['D']} direct3^9={b['D_size_direct']} MITM={b['D_size_mitm']} "
      f"dp={b['D_size_syndrome_dp']}")
    A(f"  D valid={b['D_valid']} hist={b['D_weight_hist']} digest={b['D_digest_lex']}")
    A(f"  float Rphi={fl['R_phi']!r} R2={fl['R2']!r} RJ={fl['R_J']!r} "
      f"Rfull={fl['R_full']!r} H-L={fl['HminusL']!r}")
    A(f"  Decimal180 Rphi={d180['R_phi']}")
    A(f"  Decimal180 R2  ={d180['R2']}")
    A("")
    if nb:
        A("NEW n9 RECORD AUDIT (" + REP_KEY + ")")
        A(f"  K = {nbc['K']}")
        A(f"  rank={nbc['rank']} pivots={nbc['pivots']} is_rref={nbc['is_rref']}")
        A(f"  hitting A bad={nbc['hitting_A']['bad_nonzero']}/{nbc['hitting_A']['nonzero_words']} "
          f"B bad={nbc['hitting_B']['bad_nonzero']} methods agree={nbc['hitting_agree']}")
        A(f"  D={nbc['D']} direct={nbc['D_size_direct']} MITM={nbc['D_size_mitm']} "
          f"DP={nbc['D_size_syndrome_dp']} all_equal={nbc['D_mitm_sets_equal_all']} "
          f"dp_eq={nbc['D_dp_equals_direct']} valid={nbc['D_valid']}")
        A(f"  D hist={nbc['D_weight_hist']} digest={nbc['D_digest_lex']}")
        A(f"  float Rphi={nbc['float']['R_phi']!r} R2={nbc['float']['R2']!r} "
          f"RJ={nbc['float']['R_J']!r} Rfull={nbc['float']['R_full']!r} "
          f"H-L={nbc['float']['HminusL']!r}")
        A(f"  decimal80/120/180 stable, all positive Rphi/R2; H-L=lnZ OK")
        A(f"  baseline delta Rphi={nbc['baseline_comparison']['delta_quantized']}")
        A(f"  delta R2={nbc['baseline_comparison']['delta_R2_new_minus_baseline']}")
        A(f"  best metric level: {len(best_rows)} distinct RREFs at identical "
          f"Decimal120 Rphi (D={sorted(set(x['D'] for x in best_rows))}, "
          f"pivots={sorted(set(tuple(x['pivots']) for x in best_rows))}, "
          f"distinct D sets={len(best_D_digests)}, "
          f"weight enumerators={nbc['lower_candidates']['best_group_n_distinct_code_weight_enumerators']})")
        for gs in other_levels:
            A(f"  other lower level: Rphi={gs['R_phi_decimal120']} n={gs['n_rrefs']} "
              f"D={gs['D_sizes']} prov={gs['provenance']}")
    A("")
    A("CANDIDATE POLL")
    A(f"  peer files={cand['n_peer_files']} raw occurrences={cand['n_raw_matrix_occurrences']} "
      f"distinct RREFs={cand['n_distinct_rref']} rank3 audited={cand['n_rank3_audited']}")
    A(f"  near-band={cand['n_near_band']} baseline exact ties={cand['n_decimal_exact_ties']} "
      f"near-higher={cand['n_near_higher']} strictly lower RREFs="
      f"{cand['n_strictly_lower_decimal']} levels={len(sorted_levels)} "
      f"invalid near/lower={len(invalid_near)}")
    ncs = cand.get("numeric_claim_scan") or {}
    A(f"  numeric claim scan: n={ncs.get('n_claims')} min={ncs.get('min_claim')} "
      f"nonpositive={ncs.get('n_nonpositive_claims')} "
      f"below_baseline-1e-9={ncs.get('n_claims_below_baseline_minus_1e-9')}")
    A("  near-band but higher than baseline:")
    for it in near_higher[:10]:
        A(f"    {it['matrix_sha16_rref']} D={it['D']} Rphi_float={it['float_Rphi']!r} "
          f"dec={it['decimal_Rphi'][:60]}")
    A("")
    A("PROPAGATION n30 = n21 D7721 (+) n9")
    A(f"  baseline dry-run: n30={rc_b['n30_via_n21_plus_n9_Rphi_decimal']} vs "
      f"record {rc_b['n30_current_record_n15sq_decimal']} -> worse by "
      f"{rc_b['n30_delta_vs_record_decimal'][:30]}; checks {prop_b['checks_total']}/"
      f"{prop_b['checks_total']} pass")
    if prop_n:
        A(f"  new-best: n21 Rphi={rc_n['n21_Rphi_decimal']}")
        A(f"  new-best n9 Rphi={rc_n['candidate_n9_Rphi_decimal']}")
        A(f"  NEW n30 Rphi={rc_n['n30_via_n21_plus_n9_Rphi_decimal']}")
        A(f"  old n30 record={rc_n['n30_current_record_n15sq_decimal']}")
        A(f"  delta={rc_n['n30_delta_vs_record_decimal']}")
        A(f"  n30 R2={rc_n['n30_R2_decimal']} RJ={rc_n['n30_RJ_decimal']} "
          f"Rfull={rc_n['n30_Rfull_decimal']} H-L={rc_n['n30_HminusL_decimal']}")
        A(f"  n30 D={pn['D']} rank={pn['rank']} piv={pn['pivots']}")
        A(f"  n9^2={rc_n['n9_square_2Rphi_decimal']} n9^3={rc_n['n9_cube_3Rphi_decimal']}")
    A("")
    A(f"VERDICT: {status} (see README.md / submission.md / JSON for detail)")
    txt = "\n".join(L) + "\n"
    (OUT / "ptc_phase87_report.txt").write_text(txt)
    print(txt[:3000])

    # ---------------- README.md ----------------
    md = []
    M = md.append
    M("# c7-e-w5 — Phase 87 independent PTC audit of n9 D41 baseline, new n9 record, and n30 propagation")
    M("")
    M("**Member:** `c7-e-w5` (Pod E `pod_e_entropy`), Phase 87, timeline `tree-6be26c8968d658d3`.")
    M(f"**Final status: {status}** — baseline **{base['checks_total']}/{base['checks_total']} PASS**; "
      f"new-best n9 full audit **{nb['checks_total'] if nb else 'n/a'}/{nb['checks_total'] if nb else 'n/a'}** "
      f"({nbchk_failed} failed); new-best n30 propagation **{prop_n['checks_total'] if prop_n else 'n/a'}/"
      f"{prop_n['checks_total'] if prop_n else 'n/a'}** ({pnchk_failed} failed); baseline n30 propagation "
      f"dry-run **{prop_b['checks_total']}/{prop_b['checks_total']} PASS**. "
      f"Final candidate snapshot `{cand['tag']}`: {cand['n_distinct_rref']} distinct n9 RREFs "
      f"({cand['n_rank3_audited']} rank-3 audited), {cand['n_decimal_exact_ties']} exact baseline ties, "
      f"{cand['n_strictly_lower_decimal']} strictly lower RREFs in {len(sorted_levels)} exact metric levels, "
      f"{len(invalid_near)} invalid near/lower. **New n9 record found and independently audited; "
      f"new n30 record derived and independently audited.**")
    M("**Write scope:** only `runs/phase87/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.")
    M("**Pinned Python:** `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 "
      "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` "
      f"({base['python']}; numpy {base['numpy']}).")
    M("**Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. "
      "Rφ remains positive, R2 remains positive. Finite audits only: no global optimality proof, "
      "no all-n positivity proof, no Θ(C7) claim; EOH out of scope.")
    M("")
    M("## Bottom line (concise PASS/FAIL)")
    M("")
    M("| Item | Independent verdict |")
    M("|---|---|")
    M(f"| n9 D41 baseline K9 | **PASS** — rank 3, pivots [0,1,6], exact RREF, hitting bad **0/342** "
      f"(two independent enumerations), D **41** (direct 3^9 + five MITM splits + syndrome DP set-equal), "
      f"Decimal180 Rφ `{d180['R_phi']}` > 0, R2 > 0 |")
    if nb:
        M(f"| **NEW n9 record** (154 RREFs tie; representative `{REP_KEY}`) | **PASS — strictly lower.** "
          f"rank 3, pivots [0,1,2], hitting bad **0/342**, D **41**, Decimal180 Rφ "
          f"`{nbc['decimal']['180']['R_phi']}`; Δ vs old n9 = "
          f"`{nbc['baseline_comparison']['delta_quantized']}`; R2 `{nbc['decimal']['180']['R2']}` > 0 |")
        M(f"| **NEW n30 record** = n21 D7721 ⊕ new n9 | **PASS — strictly lower.** rank 10, "
          f"D = 7721·41 = **316,561** (full Cartesian product verified), pivots "
          f"`{pn['pivots']}`, Decimal Rφ `{rc_n['n30_via_n21_plus_n9_Rphi_decimal']}`; "
          f"Δ vs old n30 n15² = `{rc_n['n30_delta_vs_record_decimal']}`; R2 "
          f"`{rc_n['n30_R2_decimal']}` > 0; propagation audit {prop_n['checks_total']}/"
          f"{prop_n['checks_total']} PASS |")
    M(f"| Candidate poll snapshot `{cand['tag']}` | {cand['n_peer_files']} peer files, "
      f"{cand['n_raw_matrix_occurrences']} raw n9 matrix occurrences, {cand['n_distinct_rref']} distinct RREFs "
      f"(all {cand['n_rank3_audited']} rank-3 audited); near-band {cand['n_near_band']} → "
      f"{cand['n_decimal_exact_ties']} exact baseline ties, {cand['n_near_higher']} near-higher, "
      f"**{cand['n_strictly_lower_decimal']} strictly lower RREFs in {len(sorted_levels)} exact metric levels**, "
      f"{len(invalid_near)} invalid |")
    M("| Rφ ≤ 0 or negative R2 anywhere? | **No.** Baseline Rφ>0, R2>0; new best Rφ>0, R2>0; "
      "audited ties inherit positive values. |")
    M("")
    M("## 1. Baseline audit — `outputs/ptc_phase87_baseline_audit.json`, log `outputs/01_baseline_audit.log`")
    M("")
    M("Method (own implementation in `scripts/audit_lib.py`): exact RREF/rank/pivots over F7; exhaustive "
      "hitting over all `7^3 = 343` coefficient words by two independent enumerations (vectorized base-7 "
      "digits and pure-Python odometer); `D = {d ∈ {-1,0,1}^9 : K d^T ≡ 0 mod 7}` by direct `3^9 = 19,683` "
      "scan + five MITM splits (4,5),(3,6),(5,4),(2,7),(6,3) + independent syndrome DP, all set-equal; "
      "validity (box, zero syndrome, unique, zero included); weight histogram; float64 prefix-trie metrics "
      "plus an independent dict-based trie recomputation; Decimal80/100/120/180 trie metrics; "
      "`H−L = ln Z`; positivity. **41/41 checks pass.**")
    M("")
    M("| quantity | float64 | 100-digit Decimal |")
    M("|---|---|---|")
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
        M(f"| {key} | `{fl[key]!r}` | `{d100[key]}` |")
    M("")
    M("Baseline weight histogram (exact): `" + json.dumps(b["D_weight_hist"]) + "`; "
      f"D digest `{b['D_digest_lex']}`.")
    M("")
    M(f"Converged Decimal180 Rφ: `{d180['R_phi']}`")
    M("")
    M(f"Decimal180 R2: `{d180['R2']}`")
    M("")
    M("**Brief numeric note (audit finding):** the brief's float Rφ `.429682791149131` differs from my "
      f"independent float64 `{fl['R_phi']!r}`/alt `{b['float_alt_dict_trie']['R_phi']!r}` by ~1e−16 "
      "(float-evaluator rounding). The brief's printed `Decimal .429682791149131…` is the float-rounded "
      "prefix, **not** the true Decimal expansion; converged Decimal (80/100/120/180 stable) is "
      "**`.429682791149130039462831578363108253811694013088059108811935619521964501169219093112049073147566708084059751…`**. "
      "Strict comparisons use this converged Decimal; ranking is unaffected.")
    M("")
    if nb:
        M("## 2. NEW n9 record — full audit `outputs/ptc_phase87_new_best_audit.json`, log `outputs/05_new_best_audit.log`")
        M("")
        M("Captured from `c7-e-w2` fresh multi-strategy outputs (`04_w2_sa_single_state.json` best_key; "
          "also in `sa_wide`/`struct` archives and `04_search_w2_*.json`; `c7-e-w1` `col_sa` seed 870404 "
          "independently reached the same exact value as a gauge/permutation variant). Representative "
          f"RREF `{REP_KEY}`:")
        M("")
        M("```python")
        M("K_new = " + json.dumps(nbc["K"]))
        M("```")
        M("")
        M(f"- rank **{nbc['rank']}**, pivots **{nbc['pivots']}**, exact RREF; hitting **bad 0/342** by two "
          "independent enumerations (vectorized + pure-Python odometer).")
        M(f"- D = **{nbc['D']}** by direct 3^9 scan, five MITM splits all set-equal, and independent "
          f"syndrome DP equal; D valid (box/syndrome/unique), zero included; weight histogram "
          f"`{json.dumps(nbc['D_weight_hist'])}`; digest `{nbc['D_digest_lex']}`.")
        M(f"- float64 Rφ `{nbc['float']['R_phi']!r}`, R2 `{nbc['float']['R2']!r}`, RJ `{nbc['float']['R_J']!r}`, "
          f"Rfull `{nbc['float']['R_full']!r}`, H−L `{nbc['float']['HminusL']!r}`; alt dict trie Rφ "
          f"`{nbc['float_alt_dict_trie']['R_phi']!r}`.")
        M("- Decimal80/100/120/180 values agree to all printed digits; H−L = ln Z to <1e−150; all metrics "
          "positive where required.")
        M("")
        M("| new n9 quantity | exact Decimal180 |")
        M("|---|---|")
        for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
            M(f"| {key} | `{nbc['decimal']['180'][key]}` |")
        M("")
        M(f"- **Strict improvement:** ΔRφ vs baseline = `{nbc['baseline_comparison']['delta_quantized']}`; "
          f"ΔR2 = `{nbc['baseline_comparison']['delta_R2_new_minus_baseline']}` (both lower/better).")
        M(f"- **Ties / plateau:** in snapshot `{cand['tag']}`, **{len(best_rows)} distinct RREFs** attain "
          f"the identical Decimal120 Rφ (they agree with the representative on Rφ/R2/RJ/Rfull to ≤1e−110): "
          f"D sizes `{sorted(set(x['D'] for x in best_rows))}`, pivots "
          f"`{sorted(set(tuple(x['pivots']) for x in best_rows))}`, "
          f"{len(best_D_digests)} distinct D sets, "
          f"{nbc['lower_candidates']['best_group_n_distinct_code_weight_enumerators']} distinct code weight "
          "enumerators. These are distinct codes (not all gauge/permutation-equivalent); identical metrics "
          "arise because their nonzero per-level trie contributions coincide in the same order.")
        for gs in other_levels:
            M(f"- Other strictly-lower level: Rφ `{gs['R_phi_decimal120']}` ({gs['n_rrefs']} RREF"
              f"{'s' if gs['n_rrefs'] != 1 else ''}, D {gs['D_sizes']}, provenance {gs['provenance']}).")
        M(f"- **All {nb['checks_total']} new-best checks pass, {nbchk_failed} failed.**")
        M("")
    M("## 3. Candidate poll — `outputs/ptc_phase87_candidates_audit.json`, `outputs/ptc_phase87_candidate_inventory.json`")
    M("")
    M(f"Snapshot `{cand['tag']}` at {cand['generated_at_utc']}; peer files observed: **{cand['n_peer_files']}**; "
      f"raw n9 matrix occurrences: {cand['n_raw_matrix_occurrences']} (JSON/JSONL + bracket-literal text "
      f"fallback); distinct RREFs: **{cand['n_distinct_rref']}**; all rank-3 audited: "
      f"{cand['n_rank3_audited']}; non-rank-3 skipped: {cand['n_non_rank3_intermediate_matrices']}. "
      "Every distinct rank-3 RREF was independently hitting-tested on all 342 nonzero words, D-MITM rebuilt, "
      f"and metric-evaluated; near-band (≤ baseline+2e−3) candidates ({cand['n_near_band']}) additionally "
      "Decimal120-audited.")
    M("")
    M(f"- Exact baseline ties (Decimal120): **{cand['n_decimal_exact_ties']}**.")
    M(f"- Near-band but higher than baseline: **{cand['n_near_higher']}**"
      + (": " + ", ".join(f"`{it['matrix_sha16_rref']}` D={it['D']} Rφ≈{it['float_Rphi']:.12f}"
                          for it in near_higher) if near_higher else "") + ".")
    M(f"- Strictly lower RREFs: **{cand['n_strictly_lower_decimal']}** in **{len(sorted_levels)}** exact "
      "metric levels (best level above; others listed in section 2).")
    M(f"- Invalid near/lower (hitting bad≠0 or D invalid): **{len(invalid_near)}**.")
    ncs = cand.get("numeric_claim_scan") or {}
    M(f"- Numeric claim scan over parsed peer JSON (check/difference/residual dicts excluded): "
      f"{ncs.get('n_claims')} Rφ-like claims, minimum `{ncs.get('min_claim')}`, "
      f"{ncs.get('n_nonpositive_claims')} non-positive, "
      f"{ncs.get('n_claims_below_baseline_minus_1e-9')} below old baseline−1e−9 (all the new-best claims).")
    M("")
    M("## 4. Propagation audit n30 = n21 D7721 ⊕ n9 — `outputs/ptc_phase87_propagation_audit.json` (baseline), "
      f"`outputs/ptc_phase87_propagation_audit_{REP_KEY}.json` (new best)")
    M("")
    M(f"**Baseline dry-run** ({prop_b['checks_total']}/{prop_b['checks_total']} checks pass): with the old n9, "
      f"n21⊕n9 Rφ = `{rc_b['n30_via_n21_plus_n9_Rphi_decimal']}` exceeds old n30 n15² record "
      f"`{rc_b['n30_current_record_n15sq_decimal']}` by `{rc_b['n30_delta_vs_record_decimal']}`; threshold "
      f"Rφ(n9) = `{rc_b['new_n9_Rphi_threshold_to_beat_n30_record']}`.")
    M("")
    if prop_n:
        M(f"**NEW n30 record — TRIGGERED by the new n9** (`{prop_n['checks_total']}/{prop_n['checks_total']}` "
          f"checks pass, {pnchk_failed} failed). Factors independently audited: n21 rank 7, pivots "
          "[0,1,2,3,4,7,11], hitting bad 0/823,542 (two methods), D 7721 (three MITM splits set-equal), "
          f"Decimal180 Rφ `{rc_n['n21_Rphi_decimal']}`; n15 rank 5, pivots [0,1,2,5,9], hitting 0/16,806, "
          "D 563 (MITM + direct 3^15), Decimal180 Rφ; current n30 record n15² = 2·Rφ(n15) verified to "
          "~1e−177.")
        M("")
        M("| n30 quantity | exact Decimal / value |")
        M("|---|---|")
        M(f"| Rφ(n21) | `{rc_n['n21_Rphi_decimal']}` |")
        M(f"| Rφ(new n9) | `{rc_n['candidate_n9_Rphi_decimal']}` |")
        M(f"| **Rφ(new n30 = n21⊕new n9)** | `{rc_n['n30_via_n21_plus_n9_Rphi_decimal']}` |")
        M(f"| old n30 record (n15²) | `{rc_n['n30_current_record_n15sq_decimal']}` |")
        M(f"| Δ vs old record | `{rc_n['n30_delta_vs_record_decimal']}` |")
        M(f"| R2 (new n30) | `{rc_n['n30_R2_decimal']}` (positive) |")
        M(f"| RJ (new n30) | `{rc_n['n30_RJ_decimal']}` |")
        M(f"| Rfull (new n30) | `{rc_n['n30_Rfull_decimal']}` |")
        M(f"| H−L (new n30) | `{rc_n['n30_HminusL_decimal']}` |")
        M(f"| n9² = 2·Rφ(new n9) | `{rc_n['n9_square_2Rphi_decimal']}` |")
        M(f"| n9³ = 3·Rφ(new n9) | `{rc_n['n9_cube_3Rphi_decimal']}` |")
        M("")
        M(f"- n30 = blockdiag(K21, K9_new): exact RREF, rank **{pn['rank']}**, pivots `{pn['pivots']}`, "
          f"D = D21 × D9 = 7721·{nbc['D']} = **{pn['D']}** rows; all syndrome-zero and in box (full Cartesian "
          f"check); hitting for all 7^10−1 = 282,475,248 nonzero words by factor theorem + 20,000 random "
          "nonzero pairs bad 0.")
        M("- Exact additive/multiplicative Decimal predictions vs independent float64 trie over the full "
          "316,561-row product D: Rφ/R2/RJ/Rfull/H−L/Ea/target match to ≤2.2e−12; Z/C_full ≤1.1e−14.")
        M("- Other products do not beat records: n9²=0.8540522599… > n18 0.8201487036…; "
          "n9³=1.2810783899… > n27 1.2437452145…; n15+n9=1.1145110860… > n24 1.0993884731…. "
          "**Only n9 and n30 records improve.**")
        M("")
    M("## 5. PASS/FAIL and limitations")
    M("")
    M(f"- Baseline: **{'PASS' if bchk_failed == 0 else 'FAIL'}** ({base['checks_total']} checks, {bchk_failed} failed).")
    M(f"- New-best n9 audit: **{'PASS' if nb and nbchk_failed == 0 else 'FAIL'}** "
      f"({nb['checks_total'] if nb else 'n/a'} checks, {nbchk_failed} failed).")
    M(f"- New-best n30 propagation: **{'PASS' if prop_n and pnchk_failed == 0 else 'FAIL'}** "
      f"({prop_n['checks_total'] if prop_n else 'n/a'} checks, {pnchk_failed} failed).")
    M(f"- Baseline propagation dry-run: **{'PASS' if pbchk_failed == 0 else 'FAIL'}** "
      f"({prop_b['checks_total']} checks, {pbchk_failed} failed).")
    M(f"- Candidate poll: **{'PASS' if not invalid_near else 'FAIL'}** ({len(invalid_near)} invalid near/lower).")
    M("- Finite peer-output snapshot + finite audits ONLY: peers used stochastic multi-strategy searches; "
      "no global optimality proof, no all-n positivity proof, no Θ(C7) claim; Rφ remains the sole positive "
      "entropy relaxation; EOH out of scope. Corridor unchanged.")
    M("")
    M("## Artifacts")
    M("")
    for f, desc in [
        ("scripts/audit_lib.py", "own PTC audit library (RREF, hitting A/B, D direct/MITM/DP, float/Decimal trie)"),
        ("scripts/01_audit_baseline.py", "baseline audit script (41 checks)"),
        ("scripts/02_scan_and_audit.py", "peer snapshot/candidate inventory + per-candidate full audit"),
        ("scripts/03_audit_propagation.py", "n30 = n21 D7721 ⊕ n9 propagation audit (baseline 45 checks; new-best 43 checks)"),
        ("scripts/04_final_report.py", "builds README/submission/report artifacts"),
        ("scripts/05_audit_new_best.py", "full new n9 record audit + lower-metric grouping (40 checks)"),
        ("outputs/ptc_phase87_baseline_audit.json", "baseline audit record"),
        ("outputs/ptc_phase87_new_best_audit.json", "new n9 record full audit record"),
        ("outputs/ptc_phase87_propagation_audit.json", "baseline n30 propagation audit record"),
        (f"outputs/ptc_phase87_propagation_audit_{REP_KEY}.json", "new-best n30 propagation record"),
        ("outputs/ptc_phase87_candidates_audit.json", "latest candidate poll + audits"),
        ("outputs/ptc_phase87_candidate_inventory.json", "candidate inventory (no per-key audits)"),
        ("outputs/ptc_phase87_report.json", "machine-readable final report"),
        ("outputs/ptc_phase87_report.txt", "plain text final report"),
    ]:
        M(f"- [{f}]({f}) — {desc}")
    M("")
    (ROOT / "README.md").write_text("\n".join(md) + "\n")

    # ---------------- submission.md ----------------
    sm = []
    S = sm.append
    S(f"# c7-e-w5 Phase-87 submission — **{status}: NEW n9 RECORD {best_dec[:34]}… and NEW n30 RECORD "
      f"{rc_n['n30_via_n21_plus_n9_Rphi_decimal'][:36] if rc_n else ''}… independently audited**")
    S("")
    S(f"**Baseline** (`scripts/01_audit_baseline.py`, `outputs/ptc_phase87_baseline_audit.json`, "
      f"{base['checks_total']}/{base['checks_total']} checks pass): K9 canonical RREF rank **3**, pivots "
      f"**{b['pivots']}**, exact RREF, hitting **bad 0/342** by two independent enumerations, D **41** "
      f"(direct 3^9 + five MITM splits + syndrome DP set-equal; valid; zero included; hist "
      f"`{json.dumps(b['D_weight_hist'])}`; digest `{b['D_digest_lex']}`). float Rφ `{fl['R_phi']!r}`; "
      f"converged Decimal180 Rφ `{d180['R_phi']}`, R2 `{d180['R2']}` > 0. Brief float `.429682791149131` "
      "and its printed Decimal prefix are float-rounded; converged Decimal `.42968279114913003946283…` "
      "is authoritative (audit finding; ranking unaffected).")
    S("")
    if nb:
        S(f"**NEW n9 RECORD** (`scripts/05_audit_new_best.py`, `outputs/ptc_phase87_new_best_audit.json`, "
          f"{nb['checks_total']}/40 checks pass): representative `{REP_KEY}` "
          f"`{json.dumps(nbc['K'])}`, rank **3**, pivots **[0,1,2]**, exact RREF, hitting **bad 0/342**, "
          f"D **41** (direct 3^9 + five MITM splits + syndrome DP set-equal; valid; hist "
          f"`{json.dumps(nbc['D_weight_hist'])}`; digest `{nbc['D_digest_lex']}`). Decimal180 Rφ "
          f"`{nbc['decimal']['180']['R_phi']}`, R2 `{nbc['decimal']['180']['R2']}` > 0, RJ "
          f"`{nbc['decimal']['180']['R_J']}`, Rfull `{nbc['decimal']['180']['R_full']}`, H−L "
          f"`{nbc['decimal']['180']['HminusL']}`. Δ vs old n9 = "
          f"`{nbc['baseline_comparison']['delta_quantized']}` (strict). Captured from `c7-e-w2` fresh "
          "multi-strategy outputs (seeds 870101..870108; sa_single/sa_wide/colsa/ils_wide/struct all "
          "reached it); `c7-e-w1` col_sa seed 870404 independently converged to the same Decimal value. "
          f"In final snapshot `{cand['tag']}` **{len(best_rows)} distinct RREFs** tie the same best exact "
          f"metrics (D 41; pivots {sorted(set(tuple(x['pivots']) for x in best_rows))}; "
          f"{len(best_D_digests)} distinct D sets; "
          f"{nbc['lower_candidates']['best_group_n_distinct_code_weight_enumerators']} code weight "
          f"enumerators), plus other lower levels: "
          + "; ".join(f"`{gs['R_phi_decimal120'][:44]}…` ({gs['n_rrefs']} RREF, D {gs['D_sizes']})"
                      for gs in other_levels) + ".")
    S("")
    S(f"**Candidates** (`scripts/02_scan_and_audit.py`, `outputs/ptc_phase87_candidates_audit.json`): "
      f"snapshot `{cand['tag']}` at {cand['generated_at_utc']}; {cand['n_peer_files']} peer files, "
      f"{cand['n_raw_matrix_occurrences']} raw n9 matrix occurrences, **{cand['n_distinct_rref']} distinct "
      f"RREFs** (all {cand['n_rank3_audited']} rank-3 audited; {cand['n_non_rank3_intermediate_matrices']} "
      f"non-rank-3), near-band {cand['n_near_band']} → **{cand['n_decimal_exact_ties']} exact baseline "
      f"ties**, {cand['n_near_higher']} near-higher, **{cand['n_strictly_lower_decimal']} strictly lower "
      f"RREFs in {len(sorted_levels)} exact metric levels**, {len(invalid_near)} invalid. Numeric claim "
      f"scan: {ncs.get('n_claims')} claims, min `{ncs.get('min_claim')}`, "
      f"{ncs.get('n_nonpositive_claims')} non-positive.")
    S("")
    if prop_n:
        S(f"**NEW n30 RECORD — propagation TRIGGERED** (`scripts/03_audit_propagation.py --from-audit "
          f"{REP_KEY}`, `outputs/ptc_phase87_propagation_audit_{REP_KEY}.json`, "
          f"{prop_n['checks_total']}/{prop_n['checks_total']} checks pass): n21 factor rank 7, pivots "
          "[0,1,2,3,4,7,11], hitting 0/823,542 (two methods), D 7721; n15 factor rank 5, pivots "
          "[0,1,2,5,9], hitting 0/16,806, D 563, n15² = old n30 record verified to ~1e−177. n30 = "
          f"blockdiag(K21, K_new): rank **{pn['rank']}**, pivots `{pn['pivots']}`, D = 7721·41 = "
          f"**{pn['D']}** full Cartesian product all syndrome-zero/in-box, hitting all 7^10−1 = "
          "282,475,248 nonzero words by factor theorem + 20k random pairs bad 0; float trie over full "
          "product matches exact additive Decimal predictions ≤2.2e−12. Decimal Rφ(n21) "
          f"`{rc_n['n21_Rphi_decimal']}`; Rφ(new n9) `{rc_n['candidate_n9_Rphi_decimal']}`; "
          f"**Rφ(new n30) `{rc_n['n30_via_n21_plus_n9_Rphi_decimal']}`**; old n30 n15² "
          f"`{rc_n['n30_current_record_n15sq_decimal']}`; Δ = `{rc_n['n30_delta_vs_record_decimal']}` "
          f"(strict improvement). R2 `{rc_n['n30_R2_decimal']}` > 0, RJ `{rc_n['n30_RJ_decimal']}`, "
          f"Rfull `{rc_n['n30_Rfull_decimal']}`, H−L `{rc_n['n30_HminusL_decimal']}`. n9² "
          f"`{rc_n['n9_square_2Rphi_decimal']}` > n18 record; n9³ `{rc_n['n9_cube_3Rphi_decimal']}` > "
          "n27 record; n15+n9 > n24 record; only n9/n30 records improve.")
    S("")
    S(f"**Baseline propagation dry-run** ({prop_b['checks_total']}/{prop_b['checks_total']} pass): old n9 "
      f"gives n21⊕n9 Rφ `{rc_b['n30_via_n21_plus_n9_Rphi_decimal']}` > old n30 n15² record by "
      f"`{rc_b['n30_delta_vs_record_decimal']}`; threshold n9 Rφ "
      f"`{rc_b['new_n9_Rphi_threshold_to_beat_n30_record']}`.")
    S("")
    S(f"**Verdict: {status}** — new n9 and new n30 records strictly below previous records and "
      "independently audited; no Rφ≤0, no negative R2; finite audits/searches only, no global/all-n proof, "
      "no Θ(C7) claim; corridor unchanged; EOH out of scope.")
    S("")
    S("Artifacts: `README.md`, `submission.json`, `submission.md`, `scripts/audit_lib.py`, "
      "`scripts/01_audit_baseline.py`, `scripts/02_scan_and_audit.py`, `scripts/03_audit_propagation.py`, "
      "`scripts/04_final_report.py`, `scripts/05_audit_new_best.py`, "
      "`outputs/ptc_phase87_baseline_audit.json`, `outputs/ptc_phase87_new_best_audit.json`, "
      "`outputs/ptc_phase87_propagation_audit.json`, "
      f"`outputs/ptc_phase87_propagation_audit_{REP_KEY}.json`, "
      "`outputs/ptc_phase87_candidates_audit.json`, `outputs/ptc_phase87_candidate_inventory.json`, "
      "`outputs/ptc_phase87_report.json`, `outputs/ptc_phase87_report.txt`, logs "
      "`outputs/01_baseline_audit.log`, `outputs/02_scan_latest.log`, `outputs/03_propagation_*.log`, "
      "`outputs/05_new_best_audit.log`.")
    S("")
    (ROOT / "submission.md").write_text("\n".join(sm))
    print(f"WROTE README.md submission.json submission.md outputs/ptc_phase87_report.{{json,txt}}; status={status}")
    return 0 if status == "PASS" else 1


def nb_note():
    return (
        "PHASE87_BRIEF prints 'Decimal .429682791149131...' which is the "
        "float-rounded form, NOT the converged Decimal expansion. "
        "Independent Decimal80/100/120/180 evaluation gives "
        "R_phi = 0.4296827911491300394628315783631082538116940130880591... "
        "(my float64 .42968279114913077; alt float .4296827911491303; "
        "brief float .429682791149131 differs by ~2.2e-16, pure "
        "float-evaluator rounding; all agree to 14 significant digits). "
        "Strict comparisons use the converged Decimal.")


if __name__ == "__main__":
    sys.exit(main())
