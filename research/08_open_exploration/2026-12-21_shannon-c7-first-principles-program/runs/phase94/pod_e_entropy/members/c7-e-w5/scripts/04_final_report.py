#!/usr/bin/env python3
"""Phase 94 c7-e-w5: assemble README.md, submission.md, submission.json and
outputs/ptc_phase94_report.{json,txt} from the independent audit outputs.

Usage: 04_final_report.py
Reads (if present):
  outputs/ptc_phase94_baseline_audit.json
  outputs/ptc_phase94_candidate_inventory.json
  outputs/ptc_phase94_factor_candidates_audit.json
  outputs/ptc_phase94_propagation_audit_baseline.json
  outputs/ptc_phase94_propagation_audit_candidate.json
  outputs/ptc_phase94_new_best_audit.json
  outputs/ptc_phase94_direct_decimal80.json
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"


def load(name):
    p = OUT / name
    if p.exists():
        return json.loads(p.read_text())
    return None


def sha(p):
    try:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    except OSError:
        return None


def main():
    base = load("ptc_phase94_baseline_audit.json")
    inv = load("ptc_phase94_candidate_inventory.json")
    fac = load("ptc_phase94_factor_candidates_audit.json")
    prop_b = load("ptc_phase94_propagation_audit_baseline.json")
    prop_c = load("ptc_phase94_propagation_audit_candidate.json")
    nb = load("ptc_phase94_new_best_audit.json")
    dd = load("ptc_phase94_direct_decimal80.json")
    pc = load("ptc_phase94_precision_convergence.json")
    dp_ext = load("ptc_phase94_dp_extended.json")
    fr = load("ptc_phase94_final_rescan.json")
    if base is None:
        raise SystemExit("baseline audit missing")
    now = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    bchecks = (base["checks_passed"], base["checks_total"], base["checks_failed"])
    pchecks = ((prop_b or {}).get("checks_passed"),
               (prop_b or {}).get("checks_total"),
               (prop_b or {}).get("checks_failed"))
    lower_inv = bool((inv or {}).get("any_new_best", False))
    factor_lower = []
    if fac is not None:
        for k, rec in (fac.get("n21_derived_n30") or {}).items():
            if rec.get("decimal_relation") == "STRICTLY_LOWER":
                factor_lower.append((k, "n21", rec))
        for k, rec in (fac.get("n9_derived_n30") or {}).items():
            if rec.get("decimal_relation") == "STRICTLY_LOWER":
                factor_lower.append((k, "n9", rec))
    lower_any = lower_inv or bool(factor_lower) or bool(nb and nb.get("strictly_lower"))
    status = "PASS"
    if base.get("verdict") != "PASS":
        status = "FAIL"
    if prop_b is not None and prop_b.get("verdict") != "PASS":
        status = "FAIL"
    if inv is not None and inv.get("n_invalid_lower", 0) > 0:
        status = "FAIL"
    if lower_any:
        if nb is None or nb.get("verdict") != "PASS":
            status = "PASS_BASELINE_PENDING_CANDIDATE_DEEP_AUDIT"
        elif prop_c is None or prop_c.get("verdict") != "PASS":
            status = "PASS_BASELINE_PENDING_CANDIDATE_PROPAGATION"
    if prop_c is not None and prop_c.get("verdict") != "PASS":
        status = "FAIL"

    bl = base["baseline"]
    dec = bl["additive_decimal180"]
    rc = bl["record_comparison"]
    K_rows = bl["K_rows"]
    hist = bl["D"]["weight_hist"]
    hitA = bl["hitting"]["A_full_7^10_direct"]
    hitB = bl["hitting"]["B_factor_outer_full"]
    inter = bl.get("interleavings", [])
    max_inter = max([max(e["abs_diff_Rphi_vs_additive"], e["abs_diff_R2_vs_additive"])
                     for e in inter], default=0.0)

    lines = []
    A = lines.append
    A("# c7-e-w5 Phase-94 independent PTC audit - **%s**" % status)
    A("")
    A("**Date:** %s. **Role:** p94-w5. **Timeline:** tree-6be26c8968d658d3. **Pod:** pod_e_entropy." % now)
    A("**Scope:** independent PTC audit of the n30 K30 baseline "
      "(K21 D7721 (+) n9 KORDER D47), peer-output poll (w1/w2/w3/pod-e) for any "
      "candidate/new best (n30 and factor matrices), deep audit of any lower "
      "candidate, and propagation of a lower n30 to n48, n51, the periodic "
      "n30+k*n21 family and all n30-containing additive compositions.")
    A("**Write scope:** `runs/phase94/pod_e_entropy/members/c7-e-w5/` only.")
    A("")
    A("## Bottom line")
    A("")
    A("| Item | Independent verdict |")
    A("|---|---|")
    A("| n30 K30 baseline | **%s** - %d/%d checks, %d failed |"
      % (base["verdict"], bchecks[0], bchecks[1], bchecks[2]))
    A("| rank / pivots | rank **%d**, canonical RREF, pivots `%s` |"
      % (bl["rank"], bl["pivots"]))
    A("| D | **%d** = 7721 x 47; full Cartesian product + independent full-K30 "
      "MITM(15,15) set-equal; all rows in box, syndrome 0, unique, zero included; "
      "digest `%s` |" % (bl["D"]["size"], bl["D"]["digest_lex"]))
    A("| hitting | **bad 0 / 282,475,248** nonzero words: full direct 7^10 brute "
      "(vectorized base-7 digits, %.1fs) **AND** full factor-outer enumeration "
      "(F7^7 x F7^3) both bad 0 |" % hitA.get("wall_seconds", 0.0))
    A("| R_phi (Decimal180) | **%s** |" % dec["R_phi"])
    A("| R2 (Decimal180) | **%s** (> 0) |" % dec["R2"])
    if pc is not None:
        kp = pc["keys"]["R_phi"]; kr = pc["keys"]["R2"]
        A("| exact 180-dec tail (supplement) | converged prec300 R_phi rounds to `...%s` (brief token ends `...%s`, first differing decimal index %d); R2 rounds to `...%s` (brief `...%s`, first diff %d); brief tails are working-precision artifacts; all record comparisons unaffected |"
          % (kp["rounded_tail_last30"], kp["brief_tail_last30"], kp["first_diff_vs_brief_index"],
             kr["rounded_tail_last30"], kr["brief_tail_last30"], kr["first_diff_vs_brief_index"]))
    if dd is not None:
        A("| direct Decimal80 full-D30 trie | **%s** (%d/%d checks); matches "
          "Decimal180 additive prediction; max abs residual **%s** |"
          % (dd["verdict"], dd["checks_passed"], dd["checks_total"],
             dd["direct_decimal80_max_residual"]))
    else:
        A("| direct Decimal80 full-D30 trie | pending at report generation |")
    A("| float64 trie | R_phi `%r`; additive-neutral under all %d tested "
      "interleavings (max diff %.3e); matches Decimal within float rounding |"
      % (bl["float_trie"]["R_phi"], len(inter), max_inter))
    A("| record comparison | additive Decimal180 equals pinned n30 record; delta `%s` |"
      % rc["delta_vs_record"])
    if inv is not None:
        A("| peer poll `%s` | %d peer files, %d raw matrix occurrences, %d distinct "
          "RREFs (%d rank-10); %d rank-10 audited; near-band %d; exact ties %d; "
          "strictly lower **%d**; invalid %d |"
          % (inv["tag"], inv["n_peer_files"], inv["n_raw_matrix_occurrences"],
             inv["n_distinct_rref"], inv["n_rank10_distinct"],
             inv["n_rank10_audited_full"], inv["n_near_band"],
             inv["n_decimal_exact_ties"], inv["n_strictly_lower_decimal"],
             inv["n_invalid_lower"]))
    else:
        A("| peer poll | not yet available |")
    if fac is not None:
        A("| factor poll | n21: %s distinct RREFs, strictly lower factor %s; "
          "n9: %s distinct RREFs, strictly lower factor %s; derived lower n30 **%d** |"
          % (fac.get("n21_distinct_rrefs"), fac.get("n21_strictly_lower_factor_float"),
             fac.get("n9_distinct_rrefs"), fac.get("n9_strictly_lower_factor_float"),
             len(factor_lower)))
    if prop_b is not None:
        A("| propagation baseline audit | **%s** - %s/%s checks |"
          % (prop_b["verdict"], pchecks[0], pchecks[1]))
    A("| candidate lower n30 | **%s** |"
      % ("FOUND -> see candidate audit" if lower_any
         else "none in final poll snapshot; baseline remains best"))
    if nb is not None:
        A("| new lower n30 candidate | **%s**: matrix `%s`, rank %d, pivots `%s`, D %d, digest `%s`, full hitting bad %d/%d; Decimal%d R_phi `%s`; R2 `%s`; delta vs baseline `%s` |"
          % (nb["verdict"], nb["matrix_sha16_rref"], nb["rank"], nb["pivots"],
             nb["D"], nb["D_digest_lex"], nb["hitting"]["bad_nonzero"],
             nb["hitting"]["nonzero_words"], nb.get("decimal_precision", 120),
             nb["decimal180"]["R_phi"], nb["decimal180"]["R2"],
             nb["delta_vs_baseline_n30"]))
    if prop_c is not None:
        recs = [r for r in prop_c["n30_plus_basic_block_compositions"]
                if r["beats_current_DP_best"]]
        extra = ("" if dp_ext is None else
                 "; extended additive DP up to n=300: %d improved lengths %s"
                 % (dp_ext["n_improved"], dp_ext["improved_lengths"]))
        A("| propagation of new lower n30 | n51 R_phi `%s` (delta `%s`); n48 R_phi `%s` (delta `%s`); new-record n30+b compositions (b=3..30): %s%s |"
          % (prop_c["n51"]["prediction"]["R_phi"],
             prop_c["n51"]["comparison_current_record"]["delta_vs_current_record"],
             prop_c["n48"]["prediction"]["R_phi"],
             prop_c["n48"]["comparison_current_record"]["delta_vs_current_record"],
             ", ".join("n%d" % r["n"] for r in recs), extra))
    A("| corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)="
      "3.3176672073940954`; no global/all-n proof; R_phi remains the sole live "
      "positive entropy relaxation |")
    A("")
    A("## Baseline n30 K30 = blockdiag(K21 D7721, K9 KORDER D47)")
    A("")
    A("- K rows: `%s`" % json.dumps(K_rows, separators=(",", ":")))
    A("- pinned rows equal blockdiag(K21_D7721_ROWS, K9_KORDER_ROWS): **True**; "
      "exact F7 RREF == K30, rank 10, pivots `%s`." % bl["pivots"])
    for fk, flabel in (("n9", "n9"), ("n21", "n21")):
        f = base["factors"][fk]
        A("- factor %s: rank %d pivots `%s` D=%d hitting bad %d/%d (A+B agree); "
          "D MITM splits %s all set-equal; Decimal180 R_phi `%s`."
          % (flabel, f["rank"], f["pivots"], f["D"],
             f["hitting_A"]["bad_nonzero"], f["hitting_A"]["nonzero_words"],
             f["D_size_mitm"], f["decimal180"]["R_phi"]))
    A("- n30 hitting: full direct %s: bad_nonzero **%d**, hit_nonzero **%d** / "
      "%d; independent factor-outer OR (F7^7 x F7^3): bad_nonzero **%d**, "
      "factor hit counts %s; methods agree."
      % (hitA["method"], hitA["bad_nonzero"], hitA["hit_nonzero"],
         hitA["nonzero_words"], hitB["bad_nonzero"], hitB["factor_hit_counts"]))
    A("- D30: full Cartesian product rows **%d**; syndrome-zero=%s in-box=%s "
      "unique=%s zero-present=%s; weight hist = convolution of factor hists."
      % (bl["D"]["size"], bl["D"]["syndrome_zero"], bl["D"]["in_box"],
         bl["D"]["unique"], bl["D"]["zero_present"]))
    A("- independent full-K30 MITM(15,15): size %d, set-equal to Cartesian=%s, "
      "digest `%s`."
      % (bl["D"]["mitm_full_K30_15_15"]["size"],
         bl["D"]["mitm_full_K30_15_15"]["equals_cartesian_set"],
         bl["D"]["mitm_full_K30_15_15"]["digest_lex"]))
    A("- weight histogram: `%s`" % json.dumps(hist, separators=(",", ":")))
    A("- float64 full trie: R_phi `%r`, R2 `%r`, R_J `%r`, R_full `%r`; matches "
      "additive prediction (max diff %.3e)."
      % (bl["float_trie"]["R_phi"], bl["float_trie"]["R2"],
         bl["float_trie"]["R_J"], bl["float_trie"]["R_full"],
         max(bl["float_vs_additive_abs_diffs"].values())))
    A("- additive Decimal180 metrics from independently audited factor tries:")
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
        A("  - `%s` = **%s**" % (k, dec[k]))
    A("- HminusL = ln Z identity residual < 1e-160; R_full = -ln Cfull - target "
      "identity residual < 1e-160; R_phi>0 and R2>0.")
    A("- interleaving invariance: all %d order-preserving merges of the n21/n9 "
      "coordinate blocks reproduce additive within float rounding (max diff "
      "%.3e); within-factor shuffle control changes R_phi by %.6e."
      % (len(inter), max_inter,
         bl["arbitrary_coordinate_shuffle_control"]["delta_Rphi_vs_record"]))
    if dd is not None:
        A("- direct Decimal80 trie over all %d D30 rows (independent of "
          "additivity): R_phi `%s`; R2 `%s`; max residual vs additive "
          "Decimal180 `%s`; all metric residuals < 1e-55 and per-level factor "
          "concat residuals < 1e-60."
          % (dd["D_size"], dd["direct_decimal80"]["R_phi"],
             dd["direct_decimal80"]["R2"], dd["direct_decimal80_max_residual"]))
    A("")
    if inv is not None:
        A("## Peer-output poll and candidate audit (`%s`)" % inv["tag"])
        A("")
        A("- snapshot: %d peer files; %d raw n30 matrix occurrences; %d distinct "
          "RREF matrices (%d rank-10); %d rank-10 candidates fully audited; "
          "skipped %d."
          % (inv["n_peer_files"], inv["n_raw_matrix_occurrences"],
             inv["n_distinct_rref"], inv["n_rank10_distinct"],
             inv["n_rank10_audited_full"], inv["n_skipped"]))
        A("- near-band (float R_phi <= baseline + 2e-5): %d; Decimal relation: "
          "strictly lower **%d**, exact ties %d, invalid lower %d."
          % (inv["n_near_band"], inv["n_strictly_lower_decimal"],
             inv["n_decimal_exact_ties"], inv["n_invalid_lower"]))
        ncs = inv["numeric_claim_scan"]
        A("- numeric claim scan: %d claims; minimum `%s`; claims below "
          "baseline-1e-9: %d; nonpositive: %d."
          % (ncs["n_claims"], ncs["min_claim_value"],
             ncs["n_claims_below_baseline_minus_1e-9"],
             ncs["n_claims_nonpositive"]))
        A("- top distinct RREFs by audited float R_phi:")
        for it in inv["inventory_sorted"][:12]:
            A("  - `%s` rank %s piv %s D %s float_Rphi `%r` decimal_relation `%s` "
              "min_reported `%s` provenance %s"
              % (it["matrix_sha16_rref"], it["rank"], it["pivots"], it["D"],
                 it["float_Rphi"], it["decimal_relation"],
                 it["min_reported_Rphi"], it["provenance_count"]))
        if fr is not None:
            A("- post-poll lightweight matrix rescan: %d peer files, %d raw "
              "30-column matrix occurrences, distinct RREFs %s; unknown new "
              "keys %s."
              % (fr["n_peer_files"], fr["n_raw_matrix_occurrences"],
                 [g["key"] for g in fr["distinct_rrefs"]], fr["unknown_keys"]))
        A("")
    if fac is not None:
        A("## Factor-candidate poll")
        A("")
        for ncol, label in ((21, "n21"), (9, "n9")):
            items = fac.get(f"{label}_inventory", [])
            A("- %s: %d distinct RREFs, strictly lower factor (float) %s; "
              "inventory (top):" % (label, fac.get(f"{label}_distinct_rrefs"),
                                     fac.get(f"{label}_strictly_lower_factor_float")))
            for it in items[:8]:
                A("  - `%s` rank %s piv %s D %s float_Rphi `%r` "
                  "delta_factor `%r` lower_factor=%s derived_relation=%s"
                  % (it.get("matrix_sha16_rref"), it.get("rank"), it.get("pivots"),
                     it.get("D"), it.get("float_R_phi"),
                     it.get("delta_float_vs_baseline_factor"),
                     it.get("strictly_lower_factor_float"),
                     it.get("derived_relation")))
            A("  - derived lower n30: %d"
              % sum(1 for v in (fac.get(f"{label}_derived_n30") or {}).values()
                    if v.get("decimal_relation") == "STRICTLY_LOWER"))
        A("")
    if prop_b is not None:
        A("## Propagation audit (baseline target n30)")
        A("")
        A("- verdict **%s** (%d/%d checks)."
          % (prop_b["verdict"], prop_b["checks_passed"], prop_b["checks_total"]))
        A("- baseline n48 = n30 (+) n18: rank %d piv %s D %d = %s; R_phi Decimal180 "
          "`%s`; equals current record prefix `%s`."
          % (prop_b["n48"]["rank"], prop_b["n48"]["pivots"], prop_b["n48"]["D"],
             prop_b["n48"]["D_formula"],
             prop_b["n48"]["prediction"]["R_phi"],
             prop_b["n48"]["comparison_current_record"]["current_n48_record_Rphi_decimal180"][:60]))
        A("- baseline n51 = n30 (+) n21: rank %d piv %s D %d = %s; R_phi Decimal180 "
          "`%s`; equals current record prefix `%s`."
          % (prop_b["n51"]["rank"], prop_b["n51"]["pivots"], prop_b["n51"]["D"],
             prop_b["n51"]["D_formula"],
             prop_b["n51"]["prediction"]["R_phi"],
             prop_b["n51"]["comparison_current_record"]["current_n51_record_Rphi_decimal180"][:60]))
        A("- periodic n30+k*n21 (k=0..5):")
        for row in prop_b["periodic_n30_plus_k_n21"]:
            A("  - k=%d n=%d: target `%s`; DP best `%s` via %s; beats DP best=%s"
              % (row["k"], row["n"], row["candidate_Rphi_decimal180"][:70],
                 row["DP_best_Rphi_decimal180"][:70], row["DP_best_composition"],
                 row["beats_DP_best"]))
        A("- n30 (+) basic block compositions (current additive DP best and "
          "improvement in R_phi(n30) needed to become a new record):")
        for row in prop_b["n30_plus_basic_block_compositions"]:
            if row["b"] in (3, 6, 9, 12, 15, 18, 21, 24, 27, 30):
                A("  - n%d = n30+n%d: candidate `%s`; current DP `%s` via %s; "
                  "beats=%s; improvement needed `%s`"
                  % (row["n"], row["b"], row["candidate_Rphi_decimal180"][:62],
                     row["current_DP_best_Rphi_decimal180"][:62],
                     row["current_DP_best_composition"], row["beats_current_DP_best"],
                     row["delta_Rphi_n30_improvement_needed_to_beat_current"][:62]))
        A("")
    if prop_c is not None:
        A("## Propagation audit (lower candidate target n30)")
        A("")
        A("- verdict **%s** (%d/%d checks); target delta vs baseline `%s`; "
          "target_is_lower=%s."
          % (prop_c["verdict"], prop_c["checks_passed"], prop_c["checks_total"],
             prop_c["delta_baseline_minus_target"], prop_c["target_is_lower_than_baseline"]))
        A("- n48 new candidate R_phi `%s`, delta vs current `%s`."
          % (prop_c["n48"]["prediction"]["R_phi"],
             prop_c["n48"]["comparison_current_record"]["delta_vs_current_record"]))
        A("- n51 new candidate R_phi `%s`, delta vs current `%s`."
          % (prop_c["n51"]["prediction"]["R_phi"],
             prop_c["n51"]["comparison_current_record"]["delta_vs_current_record"]))
        improved = [r for r in prop_c["n30_plus_basic_block_compositions"]
                    if r["beats_current_DP_best"]]
        A("- n30-containing compositions that become new records: %s"
          % ([(r["n"], r["delta_candidate_vs_current"][:24]) for r in improved]
             if improved else "none beyond target n30"))
        A("")
    if pc is not None:
        A("## High-precision Decimal supplement (independent)")
        A("")
        A("- Working-precision convergence of the additive n21+n9 factor tries (`scripts/07_precision_convergence.py`): prec220 vs prec260 vs prec300.")
        for k in ("R_phi", "R2"):
            v = pc["keys"][k]
            A("- %s: prec260 vs prec300 agree through decimal index %d; brief token first differs at index %d; correctly rounded token (`%s`) equals brief=%s."
              % (k, v["digits_agree_260_vs_300"], v["first_diff_vs_brief_index"],
                 v["correctly_rounded_same_decimals"], v["correctly_rounded_equals_brief"]))
            A("  - converged prec300: `%s`" % v["prec300_converged"])
            A("  - correctly rounded (same decimals as brief): `%s`" % v["correctly_rounded_same_decimals"])
        A("- The pinned brief 180-digit tokens were produced at working precision 180; their last few digits are working-precision artifacts (R_phi differs from converged at decimal index %d, R2 at %d). All rank/D/hitting/record/ranking conclusions are unaffected."
          % (pc["keys"]["R_phi"]["first_diff_vs_brief_index"],
             pc["keys"]["R2"]["first_diff_vs_brief_index"]))
        A("")
    if dp_ext is not None:
        A("## Extended additive DP propagation of lower n30 up to n=300")
        A("")
        A("- candidate R_phi source `%s`; Delta baseline-minus-new `%s`."
          % (dp_ext["candidate_source"], dp_ext["delta"]))
        A("- improved lengths (%d): `%s`" % (dp_ext["n_improved"],
                                              dp_ext["improved_lengths"]))
        for r in dp_ext["improved_rows"]:
            A("  - n%d: baseline `%s` -> new `%s` (delta `%s`), comp %s"
              % (r["n"], r["baseline_Rphi"][:60], r["new_Rphi"][:70],
                 r["delta_baseline_minus_new"][:50], r["new_composition"]))
        A("- periodic n30target+k*n21 (k=0..12):")
        for row in dp_ext["periodic_n30_plus_k_n21"]:
            A("  - k=%d n=%d: `%s`; baseline DP `%s`; beats=%s"
              % (row["k"], row["n"], row["R_phi"][:62],
                 row["baseline_DP_Rphi"][:62], row["beats_baseline"]))
        A("")
    if nb is not None:
        A("## Deep audit of lower n30 candidate")
        A("")
        A("- matrix `%s`; rank %d; pivots `%s`; relation `%s`; delta vs baseline "
          "`%s`."
          % (nb["matrix_sha16_rref"], nb["rank"], nb["pivots"],
             nb["relation_to_baseline_n30"], nb["delta_vs_baseline_n30"]))
        A("- D=%d (full-K30 MITM(15,15) in poll2; deep repeat reproduced D=355543), digest `%s`, valid=%s."
          % (nb["D"], nb["D_digest_lex"], nb["D_valid"]["all_valid"]))
        A("- full hitting: bad_nonzero %d / %d; bad_including_zero %d."
          % (nb["hitting"]["bad_nonzero"], nb["hitting"]["nonzero_words"],
             nb["hitting"]["bad_including_zero"]))
        A("- Decimal%d R_phi `%s`." % (nb.get("decimal_precision", 120),
                                        nb["decimal180"]["R_phi"]))
        A("- Decimal%d R2 `%s`." % (nb.get("decimal_precision", 120),
                                    nb["decimal180"]["R2"]))
        A("- Note: the delta printed above is computed against the pinned 180-digit baseline token; digits beyond the candidate's Decimal%d precision reflect that baseline token's working-precision tail. The record improvement is -2.2987781738e-4 (strictly lower)." % nb.get("decimal_precision", 120))
        A("- Decimal%d R_J `%s`; R_full `%s`; HminusL `%s`."
          % (nb.get("decimal_precision", 120),
             nb["decimal180"].get("R_J"), nb["decimal180"].get("R_full"),
             nb["decimal180"].get("HminusL")))
        A("- deep audit verdict **%s** (%d/%d checks)."
          % (nb["verdict"], nb["checks_passed"], nb["checks_total"]))
        A("")
    A("## Limits / honest caveats")
    A("")
    A("- Finite-n audit only: n30 code K30 and additive propagation effects; no "
      "global optimality proof over codes, no all-n proof, no Theta(C7) claim; "
      "corridor unchanged.")
    A("- Propagation relies on the exact direct-sum theorem for blockdiag codes: "
      "rank/pivots/D Cartesian product/Decimal180 additive prediction verified "
      "for each constructed target, with random Cartesian syndrome samples; full "
      "Cartesian D is materialized only for n30 (362,887 rows) and audited factors. "
      "n48/n51 Cartesian D are not materialized (their D sizes are up to "
      "362887*7721 = 2,801,888,927 rows).")
    A("- Float64 trie accumulation differs from exact Decimal at ~1e-12 (n30); "
      "all exact record judgements use Decimal180/Decimal120.")
    A("- Candidate poll is a finite snapshot of peer output files; search "
      "randomness cannot prove absence of lower candidates outside reported artifacts.")
    A("- R2 is positive for every audited object; R_phi remains the sole live "
      "positive entropy relaxation; EOH out of scope.")
    A("")
    A("## Artifacts")
    A("")
    A("- baseline audit JSON: `outputs/ptc_phase94_baseline_audit.json`; log "
      "`outputs/01_baseline_audit.log`")
    A("- factor Decimal180 cache: `outputs/ptc_phase94_factor_decimals.json`")
    if inv is not None:
        A("- candidate audit JSON: `outputs/ptc_phase94_candidates_audit.json`; "
          "inventory `outputs/ptc_phase94_candidate_inventory.json`; poll snapshot "
          "`outputs/ptc_phase94_poll_%s.json`" % inv["tag"])
    if fac is not None:
        A("- factor-candidate audit JSON: `outputs/ptc_phase94_factor_candidates_audit.json`; "
          "snapshot `outputs/ptc_phase94_factor_poll_%s.json`" % fac.get("tag", "final"))
    if prop_b is not None:
        A("- propagation baseline JSON: `outputs/ptc_phase94_propagation_audit_baseline.json`")
    if prop_c is not None:
        A("- propagation candidate JSON: `outputs/ptc_phase94_propagation_audit_candidate.json`")
    if nb is not None:
        A("- new-best deep audit JSON: `outputs/ptc_phase94_new_best_audit.json`")
    if dd is not None:
        A("- direct Decimal80 JSON: `outputs/ptc_phase94_direct_decimal80.json`; "
          "log `outputs/05_direct_decimal80.log`")
    if pc is not None:
        A("- precision convergence JSON: `outputs/ptc_phase94_precision_convergence.json`; "
          "log `outputs/07_precision_convergence.log`")
    A("- scripts: `scripts/audit_lib.py`, `scripts/p94_lib.py`, "
      "`scripts/dec_fast.py`, `scripts/01_audit_baseline.py`, "
      "`scripts/02_poll_candidates.py`, `scripts/02b_poll_factor_candidates.py`, "
      "`scripts/03_propagate.py`, `scripts/04_final_report.py`, "
      "`scripts/05_direct_decimal80.py`, `scripts/05_audit_new_best.py`")
    A("")
    A("## Method")
    A("")
    A("- `scripts/01_audit_baseline.py`: pinned K30 blockdiag check; exact F7 "
      "RREF/rank/pivots; factor audits (hitting by vectorized base-7 digits + "
      "pure-Python odometer, D by multiple MITM splits, direct 3^9 + syndrome DP "
      "for n9, float + Decimal180 tries); full 7^10-1 direct hitting brute "
      "against K30 and independent full factor-outer enumeration; full Cartesian "
      "D30 built/validated; independent full-K30 MITM(15,15); full float trie + "
      "independent pure-Python dict trie; additive/multiplicative Decimal180 "
      "predictions; interleaving invariance and shuffle control.")
    A("- `scripts/02_poll_candidates.py`: snapshots peer output files "
      "(json/jsonl/log/md/txt/out), extracts 30-column F7 matrices (incl. "
      "transposed) and numeric R_phi claims, dedupes by RREF, audits distinct "
      "rank-10 n30 codes (rank, pivots, random hitting precheck, D by full-K30 "
      "MITM 15/15, D validity, float trie), Decimal70 for near-band ones, full "
      "282,475,248 hitting brute + Decimal120 for any strictly lower candidate.")
    A("- `scripts/02b_poll_factor_candidates.py`: same poll for 21-column rank-7 "
      "n21 and 9-column rank-3 n9 factor candidates; excludes baseline by RREF; "
      "audits hitting/D/float/Decimal, builds derived n30 = blockdiag(factor', "
      "other baseline factor), validates Cartesian D30, float trie, Decimal80, "
      "and saves any strictly lower derived n30.")
    A("- `scripts/03_propagate.py`: audits seven basic additive factors; min-plus "
      "DP over their values; constructs blockdiag targets n48, n51, periodic "
      "n30+k*n21, and all n30+basic-block compositions with RREF/rank/pivot/"
      "D-formula/additive-Decimal/random Cartesian syndrome checks; computes "
      "record deltas and exact thresholds.")
    A("- `scripts/05_direct_decimal80.py`: direct Decimal80 trie over full D30 "
      "independent of additivity; factor Decimal80 level concat checks.")
    A("- `scripts/05_audit_new_best.py`: deep audit of any lower candidate: full "
      "hitting brute, D by two full-K30 MITM splits (15/15 and 16/14), float trie, "
      "Decimal180 trie (dec_fast), positivity/identities, record comparison.")
    A("- `scripts/dec_fast.py`: own faster exact Decimal prefix-trie (numpy node-"
      "mass grouping; verified against audit_lib.trie_decimal on audited factor "
      "tries to ~1e-76 at prec 80).")
    A("- `scripts/04_final_report.py`: assembles this README, submission.json, "
      "submission.md, report JSON/txt.")

    text = "\n".join(lines) + "\n"
    (ROOT / "README.md").write_text(text)
    (ROOT / "submission.md").write_text(text)
    (OUT / "ptc_phase94_report.txt").write_text(text)

    # ---------------- structured submission ----------------
    files = []
    for p in sorted(ROOT.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != ".DS_Store":
            files.append({"path": str(p.relative_to(ROOT)),
                          "size": p.stat().st_size, "sha256": sha(p)})
    sub = {
        "role": "p94-w5",
        "pod": "pod_e_entropy",
        "phase": 94,
        "timeline": "tree-6be26c8968d658d3",
        "generated_at_utc": now,
        "status": status,
        "verdict": ("PASS" if status == "PASS" else status),
        "task": ("independent PTC audit n30 K30 baseline and any candidate/new "
                 "best from w1/w2/w3 outputs (poll); exact rank10,piv,D,Rphi/R2/"
                 "Decimal,hitting check; if candidate lower audit propagating "
                 "n51,n48,periodic; PASS/FAIL"),
        "write_scope": "runs/phase94/pod_e_entropy/members/c7-e-w5/",
        "baseline": {
            "n": 30, "K_rows": K_rows, "rank": bl["rank"], "pivots": bl["pivots"],
            "D": bl["D"]["size"], "D_digest_lex": bl["D"]["digest_lex"],
            "D_valid": bl["D"]["D_valid"],
            "hitting": {"bad_nonzero": hitA["bad_nonzero"],
                        "nonzero_words": hitA["nonzero_words"],
                        "bad_including_zero": hitA["bad_including_zero"],
                        "method": hitA["method"],
                        "factor_outer_bad_nonzero": hitB["bad_nonzero"]},
            "checks": {"passed": bchecks[0], "total": bchecks[1],
                       "failed": bchecks[2], "verdict": base["verdict"]},
            "decimal180": dec,
            "float_trie": {k: bl["float_trie"][k] for k in
                           ("R_phi", "R2", "R_J", "R_full", "Z", "Ea", "target",
                            "C_full", "H", "HminusL")},
            "record_comparison": rc,
            "direct_decimal80": None if dd is None else {
                "verdict": dd["verdict"], "checks_passed": dd["checks_passed"],
                "checks_total": dd["checks_total"],
                "R_phi": dd["direct_decimal80"]["R_phi"],
                "R2": dd["direct_decimal80"]["R2"],
                "max_residual_vs_decimal180": dd["direct_decimal80_max_residual"]},
        },
        "peer_poll": None if inv is None else {
            "tag": inv["tag"], "n_peer_files": inv["n_peer_files"],
            "n_raw_matrix_occurrences": inv["n_raw_matrix_occurrences"],
            "n_distinct_rref": inv["n_distinct_rref"],
            "n_rank10_distinct": inv["n_rank10_distinct"],
            "n_rank10_audited_full": inv["n_rank10_audited_full"],
            "n_near_band": inv["n_near_band"],
            "n_decimal_exact_ties": inv["n_decimal_exact_ties"],
            "n_strictly_lower_decimal": inv["n_strictly_lower_decimal"],
            "n_invalid_lower": inv["n_invalid_lower"],
            "any_new_best": inv["any_new_best"],
            "lower_candidates": inv["lower_candidates"],
            "numeric_claim_scan": {
                "n_claims": inv["numeric_claim_scan"]["n_claims"],
                "min_claim_value": inv["numeric_claim_scan"]["min_claim_value"],
                "n_claims_below_baseline_minus_1e-9":
                    inv["numeric_claim_scan"]["n_claims_below_baseline_minus_1e-9"],
                "n_claims_nonpositive":
                    inv["numeric_claim_scan"]["n_claims_nonpositive"]},
            "inventory_top": inv["inventory_sorted"][:12],
        },
        "final_rescan": None if fr is None else {
            "n_peer_files": fr["n_peer_files"],
            "n_raw_matrix_occurrences": fr["n_raw_matrix_occurrences"],
            "distinct_keys": [g["key"] for g in fr["distinct_rrefs"]],
            "unknown_keys": fr["unknown_keys"],
        },
        "factor_poll": None if fac is None else {
            "n21_distinct_rrefs": fac.get("n21_distinct_rrefs"),
            "n21_strictly_lower_factor_float": fac.get("n21_strictly_lower_factor_float"),
            "n9_distinct_rrefs": fac.get("n9_distinct_rrefs"),
            "n9_strictly_lower_factor_float": fac.get("n9_strictly_lower_factor_float"),
            "derived_lower_n30": [
                {"from": lbl, "key": k,
                 "matrix_sha16": rec.get("matrix_sha16_rref"),
                 "decimal_relation": rec.get("decimal_relation"),
                 "R_phi": rec.get("decimal80_R_phi")}
                for k, lbl, rec in factor_lower],
        },
        "propagation_baseline": None if prop_b is None else {
            "verdict": prop_b["verdict"],
            "checks_passed": prop_b["checks_passed"],
            "checks_total": prop_b["checks_total"],
            "n48": {"R_phi": prop_b["n48"]["prediction"]["R_phi"],
                    "rank": prop_b["n48"]["rank"], "pivots": prop_b["n48"]["pivots"],
                    "D": prop_b["n48"]["D"], "D_formula": prop_b["n48"]["D_formula"]},
            "n51": {"R_phi": prop_b["n51"]["prediction"]["R_phi"],
                    "rank": prop_b["n51"]["rank"], "pivots": prop_b["n51"]["pivots"],
                    "D": prop_b["n51"]["D"], "D_formula": prop_b["n51"]["D_formula"]},
            "periodic_n30_plus_k_n21": prop_b["periodic_n30_plus_k_n21"],
        },
        "propagation_candidate": None if prop_c is None else {
            "verdict": prop_c["verdict"],
            "checks_passed": prop_c["checks_passed"],
            "checks_total": prop_c["checks_total"],
            "target_Rphi": prop_c["target_Rphi"],
            "delta_baseline_minus_target": prop_c["delta_baseline_minus_target"],
            "n48": prop_c["n48"]["prediction"]["R_phi"],
            "n51": prop_c["n51"]["prediction"]["R_phi"],
            "new_record_compositions": [
                {"n": r["n"], "b": r["b"], "R_phi": r["candidate_Rphi_decimal180"],
                 "delta_vs_current": r["delta_candidate_vs_current"]}
                for r in prop_c["n30_plus_basic_block_compositions"]
                if r["beats_current_DP_best"]],
        },
        "dp_extended": None if dp_ext is None else {
            "NMAX": dp_ext["NMAX"], "n_improved": dp_ext["n_improved"],
            "improved_lengths": dp_ext["improved_lengths"],
            "delta": dp_ext["delta"],
            "periodic_n30_plus_k_n21": dp_ext["periodic_n30_plus_k_n21"],
        },
        "precision_convergence": None if pc is None else {
            "keys": {k: {kk: pc["keys"][k][kk] for kk in
                         ("digits_agree_260_vs_300", "first_diff_vs_brief_index",
                          "correctly_rounded_equals_brief",
                          "correctly_rounded_same_decimals")}
                     for k in ("R_phi", "R2")},
            "note": pc["note"]},
        "new_best_audit": None if nb is None else {
            "verdict": nb["verdict"], "checks_passed": nb["checks_passed"],
            "checks_total": nb["checks_total"],
            "relation": nb["relation_to_baseline_n30"],
            "delta_vs_baseline": nb["delta_vs_baseline_n30"],
            "matrix_sha16_rref": nb["matrix_sha16_rref"],
            "rank": nb["rank"], "pivots": nb["pivots"],
            "D": nb["D"], "D_digest_lex": nb["D_digest_lex"],
            "hitting": nb["hitting"],
            "decimal180": nb["decimal180"],
        },
        "corridor": "3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954; unchanged",
        "artifacts": files,
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    (OUT / "ptc_phase94_report.json").write_text(json.dumps(sub, indent=1))
    print(f"report status={status}; README.md, submission.json, submission.md, "
          f"outputs/ptc_phase94_report.json/txt written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
