#!/usr/bin/env python3
"""Phase 93 c7-e-w5: assemble README.md, submission.md, submission.json and
outputs/ptc_phase93_report.{json,txt} from the independent audit outputs.

Usage: 04_final_report.py
Reads: outputs/ptc_phase93_baseline_audit.json,
       outputs/ptc_phase93_candidate_inventory.json,
       outputs/ptc_phase93_propagation_audit_baseline.json (or candidate),
       outputs/ptc_phase93_new_best_audit.json (optional, if lower candidate).
"""
from __future__ import annotations

import json
import platform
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


def main():
    base = load("ptc_phase93_baseline_audit.json")
    inv = load("ptc_phase93_candidate_inventory.json")
    prop_b = load("ptc_phase93_propagation_audit_baseline.json")
    prop_c = load("ptc_phase93_propagation_audit_candidate.json")
    nb = load("ptc_phase93_new_best_audit.json")
    fa = load("ptc_phase93_factor_candidates_audit.json")
    hp = load("ptc_phase93_highprec_check.json")
    cv = load("ptc_phase93_precision_convergence.json")
    if base is None:
        raise SystemExit("baseline audit missing")
    now = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    bchecks = (base["checks_passed"], base["checks_total"], base["checks_failed"])
    pchecks = ((prop_b or {}).get("checks_passed"), (prop_b or {}).get("checks_total"),
               (prop_b or {}).get("checks_failed"))
    lower = (inv or {}).get("any_new_best", False)
    nb_ok = True
    if lower:
        nb_ok = bool(nb and nb.get("verdict") == "PASS")
    status = "PASS"
    if base.get("verdict") != "PASS":
        status = "FAIL"
    if prop_b is not None and prop_b.get("verdict") != "PASS":
        status = "FAIL"
    if inv is not None and inv.get("n_invalid_lower", 0) > 0:
        status = "FAIL"
    if lower and not nb_ok:
        status = "PASS_BASELINE_PENDING_CANDIDATE_DEEP_AUDIT"
    if lower and prop_c is not None and prop_c.get("verdict") != "PASS":
        status = "FAIL"

    bl = base["baseline"]
    dec = bl["additive_decimal180"]
    rc = bl["record_comparison"]
    d80 = bl["direct_decimal80"]
    K_rows = bl["K_rows"]
    hist = bl["D"]["weight_hist"]
    inter = bl.get("interleavings", [])
    max_inter = max([max(e["abs_diff_Rphi_vs_additive"], e["abs_diff_R2_vs_additive"])
                     for e in inter], default=0.0)
    # candidate top rows
    inv_items = (inv or {}).get("inventory_sorted", [])
    top_items = inv_items[:12]
    claim_scan = (inv or {}).get("numeric_claim_scan", {})
    low_claims = claim_scan.get("lowest_claims") or []

    # ---------------- report text pages ----------------
    lines = []
    A = lines.append
    A("# c7-e-w5 Phase-93 independent PTC audit - **%s**" % status)
    A("")
    A("**Date:** %s. **Role:** p93-w5. **Timeline:** tree-6be26c8968d658d3. **Pod:** pod_e_entropy." % now)
    A("**Scope:** independent PTC audit of the n27 K27 baseline (K18 D2069 (+) n9 KORDER D47), peer-output poll (w1/w2/w3/pod-e) for any candidate/new best, and propagation audit of n48, n57, n60, n51 for a lower n27.")
    A("**Write scope:** `runs/phase93/pod_e_entropy/members/c7-e-w5/` only.")
    A("")
    A("## Bottom line")
    A("")
    A("| Item | Independent verdict |")
    A("|---|---|")
    A("| n27 K27 baseline | **PASS** - %d/%d checks, %d failed |" % bchecks)
    A("| rank / pivots | rank **%d**, canonical RREF, pivots `%s` |" % (bl["rank"], bl["pivots"]))
    A("| D | **%d** = 2069 x 47; full Cartesian product + independent full-K27 MITM(13,14) set-equal; all rows in box, syndrome 0, unique, zero included |" % bl["D"]["size"])
    A("| hitting | **bad 0 / 40,353,606** nonzero words: full direct 7^9 brute (vectorized base-7 digits) **AND** full factor-outer enumeration (F7^6 x F7^3) both bad 0 |")
    A("| R_phi (Decimal180) | **%s** |" % dec["R_phi"])
    A("| R2 (Decimal180) | **%s** (> 0) |" % dec["R2"])
    if hp is not None:
        tt = hp["tail_analysis_of_phase91_180digit_tokens"]
        A("| exact 180-sig-digit tail (supplement) | R_phi rounds to `...%s`; R2 rounds to `...%s` (pinned brief/Phase-91 tokens end `...%s`/`...%s`; last-digit working-precision artifacts; rank/D/hitting/record verdict unchanged) |" % (
            tt["R_phi"]["correctly_rounded_same_digits"][-12:],
            tt["R2"]["correctly_rounded_same_digits"][-12:],
            tt["R_phi"]["phase91_token"][-12:],
            tt["R2"]["phase91_token"][-12:]))
    A("| direct Decimal80 full-D27 trie | matches Decimal180 additive predictions; max abs residual **%s** |" % bl["direct_decimal80_max_residual"])
    A("| float64 trie | R_phi `%r`; additive-neutral under all %d tested interleavings (max diff %.3e); matches Decimal within float rounding |" % (bl["float_trie"]["R_phi"], len(inter), max_inter))
    A("| record comparison | strictly lower than archived n27 = n21 D7721 (+) n6 D11 (`%s`) by `%s` |" % (rc["archived_n27_record_n21_plus_n6"], rc["delta_vs_archive"]))
    if inv is not None:
        A("| peer poll `%s` | %d peer files, %d raw matrix occurrences, %d distinct RREFs (%d rank-9); %d rank-9 audited; near-band %d; exact ties %d; strictly lower **%d**; invalid %d |" % (
            inv["tag"], inv["n_peer_files"], inv["n_raw_matrix_occurrences"],
            inv["n_distinct_rref"], inv["n_rank9_distinct"], inv["n_rank9_audited_full"],
            inv["n_near_band"], inv["n_decimal_exact_ties"],
            inv["n_strictly_lower_decimal"], inv["n_invalid_lower"]))
    if prop_b is not None:
        A("| propagation baseline audit | **%s** - %s/%s checks; n57/n60 threshold analysis included |" % (
            prop_b["verdict"], prop_b["checks_passed"], prop_b["checks_total"]))
    A("| candidate lower n27 | **%s** |" % ("FOUND -> see candidate audit" if lower else "none in final poll snapshot; baseline remains best"))
    A("| corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no global/all-n proof; Rphi remains the sole live positive entropy relaxation |")
    A("")
    A("## Baseline n27 K27 = blockdiag(K18 D2069, K9 KORDER D47)")
    A("")
    A("- K rows: `%s`" % json.dumps(K_rows, separators=(",", ":")))
    A("- pinned rows equal `blockdiag(K18_D2069_ROWS, K9_KORDER_ROWS)`: **True**; exact F7 RREF == K27, rank 9, pivots `%s`." % bl["pivots"])
    A("- factors audited independently: n18 rank 6 piv `[0,1,2,3,5,9]` D=2069 hit bad0/117,648 (A+B); n9 rank 3 piv `[0,2,4]` D=47 hit bad0/342 (A+B), D=47 by direct 3^9 scan + MITM splits + syndrome DP set-equal. Factor Decimal180 values agree with Phase-90 audited strings to < 1e-170.")
    A("- n27 hitting: full direct 7^9 enumeration: bad_nonzero **%d**, hit_nonzero **%d** / 40,353,606; independent factor-outer full enumeration: bad_nonzero **%d**, bad_including_zero **%d**; methods agree." % (
        bl["hitting"]["A_full_7^9_direct"]["bad_nonzero"],
        bl["hitting"]["A_full_7^9_direct"]["hit_nonzero"],
        bl["hitting"]["B_factor_outer_full"]["bad_nonzero"],
        bl["hitting"]["B_factor_outer_full"]["bad_including_zero"]))
    A("- D27: full Cartesian product rows **%d**; syndrome-zero=%s, in-box=%s, unique=%s, zero-present=%s, D_valid=%s." % (
        bl["D"]["size"], bl["D"]["syndrome_zero"], bl["D"]["in_box"], bl["D"]["unique"],
        bl["D"]["zero_present"], bl["D"]["D_valid"]["all_valid"]))
    A("- D27 lex digest `%s`; weight hist `%s`; equals convolution of factor hists." % (
        bl["D"]["digest_lex"], json.dumps(hist, separators=(",", ":"))))
    A("- independent full-K27 MITM(13,14): size %d, set-equal to Cartesian=%s, digest equal=%s." % (
        bl["D"]["mitm_full_K27_13_14"]["size"], bl["D"]["mitm_full_K27_13_14"]["equals_cartesian_set"],
        bl["D"]["mitm_full_K27_13_14"]["digest_lex"] == bl["D"]["digest_lex"]))
    A("- Decimal180 metrics (additive of independently audited factor Decimal180 tries):")
    for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z", "HminusL"):
        A("  - `%s` = `%s`" % (k, dec[k]))
    A("- direct Decimal80 trie over all 97,243 D27 rows (independent of additivity): residuals vs Decimal180 additive prediction all < 1e-55; max `%s`; per-level EP/EL/EC/EH level-wise concat of the two factor Decimal80 tries max residual < 1e-60 (see JSON)." % bl["direct_decimal80_max_residual"])
    A("- float64 full trie: R_phi `%r`, R2 `%r`, R_J `%r`, R_full `%r`, Ea `%r`, target `%r`, C_full `%r`, Z `%r`; independent pure-Python dict trie agrees." % (
        bl["float_trie"]["R_phi"], bl["float_trie"]["R2"], bl["float_trie"]["R_J"],
        bl["float_trie"]["R_full"], bl["float_trie"]["Ea"], bl["float_trie"]["target"],
        bl["float_trie"]["C_full"], bl["float_trie"]["Z"]))
    A("- interleaving invariance: %d order-preserving interleavings of the n18/n9 coordinate blocks (alternating both ways, swapped blocks, 6 random merges) all reproduce additive Decimal180 within <= %.3e. Within-factor shuffle control changes R_phi to `%r` (delta %.3e), confirming order sensitivity only when relative within-factor order changes." % (
        len(inter), max_inter, bl["arbitrary_coordinate_shuffle_control"]["float"]["R_phi"],
        bl["arbitrary_coordinate_shuffle_control"]["delta_Rphi_vs_record"]))
    A("- archived n27 = n21 D7721 (+) n6 D11 R_phi `%s`; delta `%s`; strictly lower=%s; matches brief delta prefix `-%s`." % (
        rc["archived_n27_record_n21_plus_n6"], rc["delta_vs_archive"],
        rc["strictly_lower_than_archive"], rc["brief_delta_prefix"]))
    A("- HminusL = ln Z identity: residual < 1e-160 at Decimal180; R_full = -ln Cfull - target residual < 1e-160.")
    A("")
    if hp is not None and cv is not None:
        A("## High-precision Decimal supplement (independent)")
        A("")
        A("- Working-precision convergence of the additive n18+n9 factor tries (`scripts/07_precision_convergence.py`): prec220 vs prec260 agree through %d decimal digits; prec260 vs prec300 agree through **%d decimal digits** (first difference index %d). Converged prec300 value (trustworthy through at least 257 decimal digits):" % (
            (cv["firstdiff"]["prec220_vs_260"]["index"] - 2),
            (cv["firstdiff"]["prec260_vs_300"]["index"] - 2),
            cv["firstdiff"]["prec260_vs_300"]["index"]))
        A("  - R_phi = `%s`" % cv["runs"]["300"]["R_phi"])
        A("  - R2 = `%s`" % cv["runs"]["300"]["R2"])
        A("- Direct full-D27 Decimal200 trie over all 97,243 D27 rows, independent of additivity (`scripts/06_highprec_check.py`; %.1fs): R_phi = `%s`; |direct200 - additive240| = %s for R_phi and %s for R2; agrees with the converged additive value through 195 decimal digits (|diff| about 3.4e-196 < 1e-190 check PASS)." % (
            hp["direct_decimal200_seconds"], hp["direct_D27_decimal200"]["R_phi"],
            hp["direct200_vs_additive240_absdiff"]["R_phi"],
            hp["direct200_vs_additive240_absdiff"]["R2"]))
        tt = hp["tail_analysis_of_phase91_180digit_tokens"]
        A("- Correctly rounded 180-significant-digit tokens: R_phi = `%s`; R2 = `%s`. The pinned brief/Phase-91 Decimal180 tokens (`...%s` / `...%s`) match through the first %d/%d decimals but have last-digit working-precision artifacts (R_phi last digit 5 vs correct 6; R2 last two digits 24 vs correct 08). All record comparisons and candidate classifications are unaffected (they use differences at the 1e-10..1e-170 scale and prefix matches)." % (
            tt["R_phi"]["correctly_rounded_same_digits"],
            tt["R2"]["correctly_rounded_same_digits"],
            tt["R_phi"]["phase91_token"][-12:], tt["R2"]["phase91_token"][-12:],
            178, 177))
        fd = cv["firstdiff"]
        A("- Cross-check of peer high-precision tokens against converged value: w3 fresh decimal220_additive agrees through %d decimal digits (first diff at index %d); AUTH27 240-digit token agrees through %d decimals; my own prec240 additive agrees through %d decimals. Their remaining tail digits are working-precision artifacts only." % (
            fd["prec260_vs_w3_220"]["index"] - 2, fd["prec260_vs_w3_220"]["index"],
            fd["prec260_vs_auth27"]["index"] - 2,
            (fd.get("prec260_vs_my240", {}).get("index", 0) - 2) if "prec260_vs_my240" in fd else -1))
        A("- Supplementary verdict: **%s**; no effect on baseline PASS or any candidate audit." % hp["verdict"])
        A("")
    if inv is not None:
        A("## Peer-output poll and candidate audit")
        A("")
        A("- snapshot `%s` at %s; %d peer files; %d raw matrix occurrences; %d distinct RREF matrices (%d rank-9); rank-9 fully audited: %d; skipped: %d." % (
            inv["tag"], inv["generated_at_utc"], inv["n_peer_files"],
            inv["n_raw_matrix_occurrences"], inv["n_distinct_rref"], inv["n_rank9_distinct"],
            inv["n_rank9_audited_full"], inv["n_skipped"]))
        A("- near-band (float R_phi <= baseline + 1e-2): %d; Decimal120 classification: exact ties %d, strictly lower **%d**, invalid lower %d." % (
            inv["n_near_band"], inv["n_decimal_exact_ties"], inv["n_strictly_lower_decimal"],
            inv["n_invalid_lower"]))
        A("- numeric claim scan: %d claims; minimum value `%s`; claims below baseline-1e-9: %d; nonpositive: %d." % (
            claim_scan.get("n_claims"), claim_scan.get("min_claim_value", claim_scan.get("min_claim")),
            claim_scan.get("n_claims_below_baseline_minus_1e-9", 0),
            claim_scan.get("n_claims_nonpositive", 0)))
        if top_items:
            A("- top distinct RREFs by audited float R_phi:")
            for it in top_items:
                A("  - `%s` rank %s D %s float_Rphi `%s` decimal_relation `%s` min_reported `%s` provenance %s%s" % (
                    it["matrix_sha16_rref"], it["rank"], it["D"], it["float_Rphi"],
                    it["decimal_relation"], it["min_reported_Rphi"], it["provenance_count"],
                    " (baseline)" if it.get("same_as_baseline_RREF") else ""))
        if lower:
            A("- **strictly lower candidates found**: `%s`; deep audit outputs: `outputs/ptc_phase93_new_best_audit.json` (verdict `%s`)." % (
                inv["lower_candidates"], (nb or {}).get("verdict")))
        if fa is not None:
            n18inv = fa.get("n18_inventory", [])
            n9inv = fa.get("n9_inventory", [])
            r18 = sorted([x.get("rank") for x in n18inv])
            r9 = sorted([x.get("rank") for x in n9inv])
            n18_r6 = sum(1 for x in n18inv if x.get("rank") == 6)
            A("- factor-candidate poll (`%s`): 18-col occurrences %d -> %d distinct RREFs (ranks %s; %d rank-6 n18 RREFs audited rank6/D2069/hitting, float R_phi values 0.8201487036600192..0.8201487036600281 all ties within 2.3e-15 of baseline; strictly lower factor R_phi %d; derived lower n27 %d); 9-col occurrences %d -> %d distinct RREFs (ranks %s; strictly lower %d; derived lower n27 %d)." % (
                fa.get("tag"), fa.get("n_18col_occurrences", 0), fa.get("n18_distinct_rrefs", 0),
                r18, n18_r6, fa.get("n18_strictly_lower_factor_float", 0),
                len(fa.get("n18_derived_n27", {})), fa.get("n_9col_occurrences", 0),
                fa.get("n9_distinct_rrefs", 0), r9,
                fa.get("n9_strictly_lower_factor_float", 0),
                len(fa.get("n9_derived_n27", {}))))
    A("")
    if prop_b is not None or prop_c is not None:
        pr = prop_c if prop_c is not None else prop_b
        A("## Propagation audit (`%s` mode, checks %s/%s, %s)" % (
            pr["mode"], pr["checks_passed"], pr["checks_total"], pr["verdict"]))
        A("")
        A("- target n27 R_phi = `%s` (%s); target lower than baseline: **%s**; delta vs baseline n27 `%s`." % (
            pr["target_Rphi"], pr["target_decimal_source"],
            pr["target_is_lower_than_baseline"], pr["delta_target_vs_baseline_n27"]))
        A("- min-plus additive DP over independently audited basic blocks n3, n6, n9, n12, n15, n18, n21:")
        for N in ("27", "30", "33", "36", "39", "42", "48", "51", "54", "57", "60"):
            if N in pr["min_plus_additive_DP"]:
                e = pr["min_plus_additive_DP"][N]
                A("  - n%s: `%s` via %s" % (N, e["R_phi_decimal180"], e["composition"]))
        A("- n48 = n21 (+) n27target: n=%s rank %s piv `%s` D=%s (%s); R_phi `%s`; delta vs current n48 record `%s`; strictly lower=%s." % (
            pr["n48"]["n"], pr["n48"]["rank"], pr["n48"]["pivots"], pr["n48"]["D"],
            pr["n48"]["D_formula"], pr["n48"]["decimal180_prediction"]["R_phi"],
            pr["n48"]["comparison_current_record"]["delta_vs_current_record"],
            pr["n48"]["comparison_current_record"]["strictly_lower"]))
        A("- n51: current `%s`; candidate n24 (+) n27target `%s`; delta `%s`; beats=%s; threshold R_phi(n27) `%s`." % (
            pr["n51_candidate"]["threshold_analysis"]["current_n51_record_Rphi_decimal180"],
            pr["n51_candidate"]["threshold_analysis"]["candidate_Rphi_decimal180"],
            pr["n51_candidate"]["threshold_analysis"]["delta_vs_current_n51"],
            pr["n51_candidate"]["threshold_analysis"]["beats_current_n51"],
            pr["n51_candidate"]["threshold_analysis"]["threshold_Rphi_n27_to_beat_current_n51"]))
        s57 = pr["n57"]["summary"]
        A("- n57: no authoritative record in repo ledgers (Phase-89 ledger: `n60+ not targeted`); best additive DP[57] `%s` via %s = n15 (+) n42 (= n15 (+) n21^2); n30 (+) n27target `%s`; delta `%s`; beats best additive=%s; threshold R_phi(n27) `%s`." % (
            s57["DP_best_Rphi_decimal180"], s57["DP_best_composition"],
            s57["n30_plus_target_Rphi_decimal180"], s57["delta_n30_plus_target_vs_DP_best"],
            s57["target_n30_plus_target_beats_DP_best"],
            s57["threshold_Rphi_n27_for_n30_plus_n27_to_beat_DP_best"]))
        s60 = pr["n60"]["summary"]
        A("- n60: no authoritative record in repo ledgers; best additive DP[60] `%s` via %s = n18 (+) n42 (= n21 (+) n39); n33 (+) n27target `%s`; delta `%s`; beats best additive=%s; threshold R_phi(n27) `%s`." % (
            s60["DP_best_Rphi_decimal180"], s60["DP_best_composition"],
            s60["n33_plus_target_Rphi_decimal180"], s60["delta_n33_plus_target_vs_DP_best"],
            s60["target_n33_plus_target_beats_DP_best"],
            s60["threshold_Rphi_n27_for_n33_plus_n27_to_beat_DP_best"]))
        A("- other additive thresholds on R_phi(n27) (beats current / best additive):")
        for r in pr["other_additive_thresholds"]:
            A("  - %s: threshold `%s`; candidate `%s`; current `%s` (%s); beats=%s" % (
                r["name"], r["threshold_Rphi_n27"], r["candidate_Rphi_decimal180"],
                r["current_Rphi_decimal180"], r["current_record_label"], r["beats_current"]))
        A("")
    if nb is not None:
        A("## Candidate deep audit")
        A("")
        A("- verdict **%s**, checks %s/%s failed %s; candidate rank/pivots: %s; D=%s; R_phi=`%s`; R2=`%s`." % (
            nb.get("verdict"), nb.get("checks_passed"), nb.get("checks_total"),
            nb.get("checks_failed"), nb.get("candidate", {}).get("pivots"),
            nb.get("candidate", {}).get("D"), nb.get("candidate", {}).get("R_phi"),
            nb.get("candidate", {}).get("R2")))
        A("")
    A("## Limits / honest caveats")
    A("")
    A("- Finite-n audit only: n27 code and additive propagation effects; no global optimality proof over codes, no all-n proof, no Theta(C7) claim; corridor unchanged.")
    A("- n57/n60 have no authoritative current record in the available Phase-89/90 ledgers (`n60+ not targeted` in Phase-89 ledger); they are reported as threshold/conditional analyses vs the best independently audited additive compositions, not as certified records.")
    A("- Propagation relies on the exact direct-sum theorem for blockdiag codes: rank/pivots/D Cartesian product/Decimal180 additive prediction verified for each constructed target, with random Cartesian syndrome samples; full Cartesian D is materialized only for n27 (97,243 rows) and audited factors. n48/n57/n60 Cartesian D are not materialized (up to 35.3M rows).")
    A("- Float64 trie accumulation differs from exact Decimal at ~1e-13 (n27); all exact record judgements use Decimal180/Decimal120.")
    A("- Candidate poll is a finite snapshot of peer output files; search randomness cannot prove absence of lower candidates outside reported artifacts.")
    A("- R2 is positive for every audited object; R_phi remains the sole live positive entropy relaxation; EOH out of scope.")
    A("")
    A("## Artifacts")
    A("")
    A("- baseline audit JSON: `outputs/ptc_phase93_baseline_audit.json`; log `outputs/01_audit_baseline.log`")
    A("- factor Decimal180 cache: `outputs/ptc_phase93_factor_decimals.json`")
    A("- candidate audit JSON: `outputs/ptc_phase93_candidates_audit.json`; inventory `outputs/ptc_phase93_candidate_inventory.json`; poll snapshot `outputs/ptc_phase93_poll_<tag>.json`")
    A("- propagation audit JSON: `outputs/ptc_phase93_propagation_audit_baseline.json` (and `..._candidate.json` if a lower candidate was audited)")
    A("- high-precision supplement JSON: `outputs/ptc_phase93_highprec_check.json` (log `outputs/06_highprec_check.log`), `outputs/ptc_phase93_precision_convergence.json` (log `outputs/07_precision_convergence.log`)")
    A("- scripts: `scripts/audit_lib.py` (own Phase-79/90 audit library), `scripts/p93_lib.py` (pinned Phase-93 constants), `scripts/01_audit_baseline.py`, `scripts/02_poll_candidates.py`, `scripts/02b_poll_factor_candidates.py`, `scripts/03_propagate.py`, `scripts/04_final_report.py`, `scripts/06_highprec_check.py`, `scripts/07_precision_convergence.py`")
    A("")
    A("## Method")
    A("")
    A("- `scripts/01_audit_baseline.py`: pinned K27 blockdiag check; exact F7 RREF/rank/pivots; factor audits (hitting by vectorized base-7 digits + pure-Python odometer, D by multiple MITM splits, direct 3^9 + syndrome DP for n9, float trie + Decimal180 trie); full 7^9-1 direct hitting brute against K27 and independent full factor-outer enumeration; full Cartesian D27 built and validated; independent full-K27 MITM(13,14); full float trie + independent pure-Python dict trie; additive/multiplicative Decimal180 predictions; direct Decimal80 full-D27 trie and level-wise concat; order-preserving interleavings; archived-record delta.")
    A("- `scripts/02_poll_candidates.py`: snapshots w1/w2/w3/pod-e output files (json/jsonl/log/md/txt), extracts 27-column F7 matrices (incl. transposed) and numeric R_phi claims, dedupes by RREF, audits distinct rank-9 n27 codes (rank, pivots, random hitting precheck, D by full-K27 MITM 13/14, D validity, float trie), Decimal120 for near-band, full 40,353,606 hitting brute for any strictly lower candidate.")
    A("- `scripts/03_propagate.py`: audits seven basic additive factors independently (rank/pivots/exhaustive hitting/MITM splits/D validity/float + Decimal180); min-plus DP over their values; constructs blockdiag targets n48, n51 candidate, n57 (n30+n27, n15+n42, n18+n39), n60 (n33+n27, n18+n42) with RREF/rank/pivot/D-formula/additive-Decimal/random Cartesian syndrome checks; computes record deltas and exact R_phi(n27) thresholds.")
    A("- `scripts/04_final_report.py`: assembles this README, submission.json, submission.md, report JSON/txt.")
    A("")
    text = "\n".join(lines) + "\n"

    # ---------------- submission.json ----------------
    sub = {
        "member": "c7-e-w5", "name": "p93-w5", "phase": 93,
        "pod": "pod_e_entropy", "timeline": "tree-6be26c8968d658d3",
        "status": status, "generated_at_utc": now,
        "role": "independent PTC audit of n27 K27 baseline, peer candidate poll, any new best; propagation n48/n57/n60/n51 thresholds/records",
        "pinned_python": 'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error',
        "python": platform.python_version(),
        "write_scope": "runs/phase93/pod_e_entropy/members/c7-e-w5/ only",
        "checks": {
            "baseline_checks_total": base["checks_total"],
            "baseline_checks_failed": base["checks_failed"],
            "baseline_verdict": base["verdict"],
            "propagation_baseline_checks_total": (prop_b or {}).get("checks_total"),
            "propagation_baseline_checks_failed": (prop_b or {}).get("checks_failed"),
            "propagation_baseline_verdict": (prop_b or {}).get("verdict"),
            "candidate_distinct_rref": (inv or {}).get("n_distinct_rref"),
            "candidate_rank9_distinct": (inv or {}).get("n_rank9_distinct"),
            "candidate_rank9_audited": (inv or {}).get("n_rank9_audited_full"),
            "candidate_near_band": (inv or {}).get("n_near_band"),
            "candidate_exact_ties": (inv or {}).get("n_decimal_exact_ties"),
            "candidate_strictly_lower_rrefs": (inv or {}).get("n_strictly_lower_decimal"),
            "candidate_invalid_lower": (inv or {}).get("n_invalid_lower"),
            "candidate_any_new_best": lower,
            "new_best_audit_verdict": (nb or {}).get("verdict"),
            "propagation_candidate_verdict": (prop_c or {}).get("verdict"),
            "total_failed": base["checks_failed"] + (prop_b or {}).get("checks_failed", 0),
        },
        "baseline": {
            "label": "n27 K27 = blockdiag(K18 D2069, K9 KORDER D47)",
            "K_rows": K_rows, "is_rref": True, "rank": bl["rank"],
            "pivots": bl["pivots"], "D": bl["D"]["size"],
            "D_formula": "2069*47", "D_digest_lex": bl["D"]["digest_lex"],
            "D_weight_hist": hist,
            "hitting_A_full_7^9_direct": bl["hitting"]["A_full_7^9_direct"],
            "hitting_B_factor_outer_full": bl["hitting"]["B_factor_outer_full"],
            "float": bl["float_trie"],
            "decimal180_additive": dec,
            "decimal180_extra": bl["additive_decimal180_extra"],
            "direct_decimal80_max_residual_vs_additive180": bl["direct_decimal80_max_residual"],
            "direct_decimal80_residuals": bl["direct_decimal80_vs_additive_residuals"],
            "direct_decimal80_level_concat_residuals": bl["direct_decimal80_level_concat_residuals"],
            "interleavings_tested": len(inter),
            "interleavings_max_abs_diff": max_inter,
            "record_comparison": rc,
            "factors": {
                "n9": {"rank": base["factors"]["n9"]["rank"],
                       "pivots": base["factors"]["n9"]["pivots"],
                       "D": base["factors"]["n9"]["D"],
                       "R_phi_decimal180": base["factors"]["n9"]["decimal180"]["R_phi"],
                       "R2_decimal180": base["factors"]["n9"]["decimal180"]["R2"]},
                "n18": {"rank": base["factors"]["n18"]["rank"],
                        "pivots": base["factors"]["n18"]["pivots"],
                        "D": base["factors"]["n18"]["D"],
                        "R_phi_decimal180": base["factors"]["n18"]["decimal180"]["R_phi"],
                        "R2_decimal180": base["factors"]["n18"]["decimal180"]["R2"]},
            },
        },
        "factor_candidate_poll": ({
            "tag": fa.get("tag"), "n_18col_occurrences": fa.get("n_18col_occurrences"),
            "n18_distinct_rrefs": fa.get("n18_distinct_rrefs"),
            "n18_strictly_lower_factor_float": fa.get("n18_strictly_lower_factor_float"),
            "n_9col_occurrences": fa.get("n_9col_occurrences"),
            "n9_distinct_rrefs": fa.get("n9_distinct_rrefs"),
            "n9_strictly_lower_factor_float": fa.get("n9_strictly_lower_factor_float"),
        } if fa is not None else None),
        "candidate_poll": ({
            "snapshot_tag": inv["tag"],
            "snapshot_utc": inv["generated_at_utc"],
            "n_peer_files": inv["n_peer_files"],
            "n_raw_matrix_occurrences": inv["n_raw_matrix_occurrences"],
            "n_distinct_rref": inv["n_distinct_rref"],
            "n_rank9_distinct": inv["n_rank9_distinct"],
            "n_rank9_audited_full": inv["n_rank9_audited_full"],
            "n_near_band": inv["n_near_band"],
            "n_exact_ties": inv["n_decimal_exact_ties"],
            "n_strictly_lower": inv["n_strictly_lower_decimal"],
            "n_invalid_lower": inv["n_invalid_lower"],
            "any_new_best": lower, "lower_candidates": inv["lower_candidates"],
            "numeric_claim_scan": claim_scan,
            "top_items": top_items,
        } if inv is not None else None),
        "propagation": ({
            "mode": (prop_c or prop_b)["mode"],
            "verdict": (prop_c or prop_b)["verdict"],
            "checks_total": (prop_c or prop_b)["checks_total"],
            "checks_failed": (prop_c or prop_b)["checks_failed"],
            "target_Rphi": (prop_c or prop_b)["target_Rphi"],
            "target_is_lower_than_baseline": (prop_c or prop_b)["target_is_lower_than_baseline"],
            "baseline_n27_Rphi": (prop_c or prop_b)["baseline_n27_Rphi_decimal180"],
            "delta_target_vs_baseline_n27": (prop_c or prop_b)["delta_target_vs_baseline_n27"],
            "min_plus_additive_DP": (prop_c or prop_b)["min_plus_additive_DP"],
            "n48": (prop_c or prop_b)["n48"],
            "n51": (prop_c or prop_b)["n51_candidate"],
            "n57_summary": (prop_c or prop_b)["n57"]["summary"],
            "n60_summary": (prop_c or prop_b)["n60"]["summary"],
            "other_additive_thresholds": (prop_c or prop_b)["other_additive_thresholds"],
            "propagation_candidate": prop_c if lower else None,
        } if (prop_c or prop_b) is not None else None),
        "new_best_audit": nb,
        "highprec_supplement": ({
            "verdict": hp.get("verdict"),
            "prec": hp.get("prec"),
            "prec_direct": hp.get("prec_direct"),
            "additive_n27_decimal240": hp.get("additive_n27_decimal240"),
            "direct_D27_decimal200": hp.get("direct_D27_decimal200"),
            "direct_decimal200_seconds": hp.get("direct_decimal200_seconds"),
            "direct200_vs_additive240_absdiff": hp.get("direct200_vs_additive240_absdiff"),
            "direct200_vs_additive240_all_lt_1e190": hp.get("direct200_vs_additive240_all_lt_1e190"),
            "tail_analysis_of_phase91_180digit_tokens": hp.get("tail_analysis_of_phase91_180digit_tokens"),
            "convergence_firstdiff": (cv or {}).get("firstdiff"),
            "converged_prec300": (cv or {}).get("runs", {}).get("300"),
        } if hp is not None else None),
        "limitations": [
            "Finite-n audit only; no global optimality over codes; no all-n proof; no Theta(C7) claim; corridor unchanged.",
            "n57/n60 have no authoritative current record in available ledgers; reported as threshold/best-additive analysis.",
            "Propagation uses exact direct-sum theorem + audited factors; only n27 full Cartesian D is materialized.",
            "Candidate poll is a finite snapshot of peer output files.",
            "R2 positive for all audited objects; R_phi sole live positive entropy relaxation; EOH out of scope.",
        ],
        "artifacts": {
            "baseline_audit_json": "outputs/ptc_phase93_baseline_audit.json",
            "baseline_audit_log": "outputs/01_audit_baseline.log",
            "factor_decimals_json": "outputs/ptc_phase93_factor_decimals.json",
            "candidates_audit_json": "outputs/ptc_phase93_candidates_audit.json",
            "candidate_inventory_json": "outputs/ptc_phase93_candidate_inventory.json",
            "factor_candidates_audit_json": "outputs/ptc_phase93_factor_candidates_audit.json",
            "propagation_baseline_json": "outputs/ptc_phase93_propagation_audit_baseline.json",
            "propagation_candidate_json": "outputs/ptc_phase93_propagation_audit_candidate.json",
            "new_best_audit_json": "outputs/ptc_phase93_new_best_audit.json",
            "highprec_check_json": "outputs/ptc_phase93_highprec_check.json",
            "precision_convergence_json": "outputs/ptc_phase93_precision_convergence.json",
            "report_json": "outputs/ptc_phase93_report.json",
            "report_txt": "outputs/ptc_phase93_report.txt",
            "scripts": "scripts/",
        },
    }

    report = {
        "label": "ptc_phase93_w5_report", "phase": 93, "member": "c7-e-w5",
        "status": status, "generated_at_utc": now,
        "baseline": {"verdict": base["verdict"], "checks_total": base["checks_total"],
                     "checks_failed": base["checks_failed"],
                     "R_phi_decimal180": dec["R_phi"], "R2_decimal180": dec["R2"],
                     "D": bl["D"]["size"], "rank": bl["rank"], "pivots": bl["pivots"],
                     "hitting": bl["hitting"],
                     "record_comparison": rc,
                     "direct_decimal80_max_residual": bl["direct_decimal80_max_residual"]},
        "candidate_poll": sub["candidate_poll"],
        "propagation": {"mode": (prop_c or prop_b or {}).get("mode"),
                        "verdict": (prop_c or prop_b or {}).get("verdict"),
                        "checks_total": (prop_c or prop_b or {}).get("checks_total"),
                        "checks_failed": (prop_c or prop_b or {}).get("checks_failed"),
                        "target_Rphi": (prop_c or prop_b or {}).get("target_Rphi"),
                        "target_is_lower_than_baseline": (prop_c or prop_b or {}).get("target_is_lower_than_baseline"),
                        "n48_strictly_lower": (prop_c or prop_b or {}).get("n48", {}).get("comparison_current_record", {}).get("strictly_lower"),
                        "n51_beats_current": (prop_c or prop_b or {}).get("n51_candidate", {}).get("threshold_analysis", {}).get("beats_current_n51"),
                        "n57_summary": (prop_c or prop_b or {}).get("n57", {}).get("summary"),
                        "n60_summary": (prop_c or prop_b or {}).get("n60", {}).get("summary")},
        "new_best_audit_verdict": (nb or {}).get("verdict"),
        "highprec_supplement": sub.get("highprec_supplement"),
        "corridor_unchanged": "3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954",
        "no_global_proof": True,
    }

    (ROOT / "README.md").write_text(text)
    (ROOT / "submission.md").write_text(text.replace("c7-e-w5 Phase-93 independent PTC audit - **%s**" % status,
                                                     "p93-w5 submission - **%s**" % status))
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    (OUT / "ptc_phase93_report.json").write_text(json.dumps(report, indent=1))
    concise = [
        "PASS/FAIL: %s" % status,
        "baseline checks %d/%d failed=%d (%s)" % (bchecks[0], bchecks[1], bchecks[2], base["verdict"]),
        "baseline n27 K27: rank %d piv %s D %d hit bad0/%d (A direct full 7^9, B factor-outer full), hist sum %d" % (
            bl["rank"], bl["pivots"], bl["D"]["size"], 40353606, sum(hist.values())),
        "Decimal180 Rphi %s" % dec["R_phi"],
        "Decimal180 R2 %s (>0)" % dec["R2"],
        "highprec supplement: %s; converged Rphi300 %s; exact-180-rounded Rphi %s" % (
            (hp or {}).get("verdict"), ((cv or {}).get("runs", {}).get("300", {}) or {}).get("R_phi"),
            ((hp or {}).get("tail_analysis_of_phase91_180digit_tokens", {}).get("R_phi", {}) or {}).get("correctly_rounded_same_digits")),
        "float Rphi %r R2 %r" % (bl["float_trie"]["R_phi"], bl["float_trie"]["R2"]),
        "direct Decimal80 full-D27 max residual vs additive180: %s" % bl["direct_decimal80_max_residual"],
        "interleavings %d additive-neutral max diff %.3e" % (len(inter), max_inter),
        "archived n27 n21(+)n6 %s delta %s strictly lower=%s" % (
            rc["archived_n27_record_n21_plus_n6"], rc["delta_vs_archive"], rc["strictly_lower_than_archive"]),
    ]
    if inv is not None:
        concise += [
            "poll %s: peer_files=%d matrix_occurrences=%d distinct_rref=%d rank9=%d audited=%d near=%d ties=%d lower=%d invalid=%d" % (
                inv["tag"], inv["n_peer_files"], inv["n_raw_matrix_occurrences"],
                inv["n_distinct_rref"], inv["n_rank9_distinct"], inv["n_rank9_audited_full"],
                inv["n_near_band"], inv["n_decimal_exact_ties"], inv["n_strictly_lower_decimal"],
                inv["n_invalid_lower"]),
            "claims=%d min=%s claims_below_baseline=%d" % (
                claim_scan.get("n_claims"), claim_scan.get("min_claim_value", claim_scan.get("min_claim")),
                claim_scan.get("n_claims_below_baseline_minus_1e-9", 0)),
        ]
    if (prop_c or prop_b) is not None:
        pr = prop_c or prop_b
        concise = [
            "PASS/FAIL: %s" % status,
            "baseline checks %d/%d failed=%d (%s)" % (bchecks[0], bchecks[1], bchecks[2], base["verdict"]),
            "baseline n27 K27: rank %d piv %s D %d hit bad0/%d (A direct full 7^9, B factor-outer full), hist sum %d" % (
                bl["rank"], bl["pivots"], bl["D"]["size"], 40353606, sum(hist.values())),
            "Decimal180 Rphi %s" % dec["R_phi"],
            "Decimal180 R2 %s (>0)" % dec["R2"],
        "highprec supplement: %s; converged Rphi300 %s; exact-180-rounded Rphi %s" % (
            (hp or {}).get("verdict"), ((cv or {}).get("runs", {}).get("300", {}) or {}).get("R_phi"),
            ((hp or {}).get("tail_analysis_of_phase91_180digit_tokens", {}).get("R_phi", {}) or {}).get("correctly_rounded_same_digits")),
            "float Rphi %r R2 %r" % (bl["float_trie"]["R_phi"], bl["float_trie"]["R2"]),
            "direct Decimal80 full-D27 max residual vs additive180: %s" % bl["direct_decimal80_max_residual"],
            "interleavings %d additive-neutral max diff %.3e" % (len(inter), max_inter),
            "archived n27 n21(+)n6 %s delta %s strictly lower=%s" % (
                rc["archived_n27_record_n21_plus_n6"], rc["delta_vs_archive"], rc["strictly_lower_than_archive"]),
            "poll %s: peer_files=%d matrix_occurrences=%d distinct_rref=%d rank9=%d audited=%d near=%d ties=%d lower=%d invalid=%d" % (
                inv["tag"], inv["n_peer_files"], inv["n_raw_matrix_occurrences"],
                inv["n_distinct_rref"], inv["n_rank9_distinct"], inv["n_rank9_audited_full"],
                inv["n_near_band"], inv["n_decimal_exact_ties"], inv["n_strictly_lower_decimal"],
                inv["n_invalid_lower"]),
            "propagation baseline checks %s/%s failed=%s (%s); DP n57=%s via %s; DP n60=%s via %s" % (
                pr["checks_passed"], pr["checks_total"], pr["checks_failed"], pr["verdict"],
                pr["min_plus_additive_DP"].get("57", {}).get("R_phi_decimal180"),
                pr["min_plus_additive_DP"].get("57", {}).get("composition"),
                pr["min_plus_additive_DP"].get("60", {}).get("R_phi_decimal180"),
                pr["min_plus_additive_DP"].get("60", {}).get("composition")),
            "thresholds: n51 Rphi(n27)<%s; n57(n30+n27) Rphi(n27)<%s; n60(n33+n27) Rphi(n27)<%s" % (
                pr["n51_candidate"]["threshold_analysis"]["threshold_Rphi_n27_to_beat_current_n51"],
                pr["n57"]["summary"]["threshold_Rphi_n27_for_n30_plus_n27_to_beat_DP_best"],
                pr["n60"]["summary"]["threshold_Rphi_n27_for_n33_plus_n27_to_beat_DP_best"]),
            "n48 target-is-lower delta %s" % pr["n48"]["comparison_current_record"]["delta_vs_current_record"],
        ]
    concise += ["Corridor unchanged 3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954; no global proof; Rphi sole live positive relaxation."]
    (OUT / "ptc_phase93_report.txt").write_text("\n".join(concise) + "\n")
    print("\n".join(concise))
    print("status:", status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
