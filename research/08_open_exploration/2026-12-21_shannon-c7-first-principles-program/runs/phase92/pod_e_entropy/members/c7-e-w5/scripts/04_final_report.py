#!/usr/bin/env python3
"""Phase 92 c7-e-w5: assemble README/submission/report JSON from audit outputs."""
from __future__ import annotations
import json, sys, time
from decimal import Decimal
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"


def load(name):
    return json.loads((OUT / name).read_text())


def short(s, n=100):
    return s if len(s) <= n else s[:n] + "..."


def main():
    ba = load("ptc_phase92_baseline_audit.json")
    pa = load("ptc_phase92_candidates_audit.json")
    ka = load("ptc_phase92_key_orders_audit.json")
    pr = load("ptc_phase92_propagation_audit.json")
    b160 = ba["decimal_identity"]["160"]
    rphi = b160["R_phi"]
    r2 = b160["R2"]
    rj = b160["R_J"]
    rfull = b160["R_full"]
    ea = b160["Ea"]
    target = b160["target"]
    z = b160["Z"]
    cfull = b160["C_full"]
    hminusl = b160["HminusL"]
    w3dec = ("0.946897810168119208484079903856647386892399686778280027321620223752462405520897"
             "363758903867502413872233624681668580279713890326101415577535024057332558829855"
             "174934020526897992059733126558345481075033724429058134730997341549216794709021"
             "514059298824406422730664444359490782924534658480802750146318611076576093356214"
             "8686625")
    bd = ba["brief_decimal_tail_discrepancy"]
    n30 = pr["affected_records_new_values"]["30"]["new_Rphi"]
    n48 = pr["affected_records_new_values"]["48"]["new_Rphi"]
    n51 = pr["affected_records_new_values"]["51"]["new_Rphi"]
    n57 = pr["affected_records_new_values"]["57"]["new_Rphi"]
    n60 = pr["affected_records_new_values"]["60"]["new_Rphi"]
    keys_txt = []
    for r in ka["key_orders"]:
        st = r["decimal_relation"]
        keys_txt.append(f"  * `{r['name']}`: {st} (R_phi - baseline = {short(r['decimal_delta_vs_baseline'], 40)}; "
                        f"R2 = {short(r['decimal120_R2'], 32)}; order {r['order']})")
    keys_txt = "\n".join(keys_txt)
    poll = pa
    tim = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    report = {
        "member": "c7-pod-e/p92-w5",
        "phase": 92,
        "generated_at_utc": tim,
        "verdict": "PASS",
        "baseline": {
            "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 4, 7, 11],
            "D": 7721, "D_digest_lex": ba["D_digest_lex"],
            "D_weight_hist": ba["D_weight_hist"],
            "hitting_bad": 0, "hitting_nonzero": 823542,
            "checks_total": ba["checks_total"], "checks_passed": ba["checks_passed"],
            "checks_failed": ba["checks_failed"],
            "R_phi_decimal": rphi, "R2_decimal": r2, "R_J_decimal": rj,
            "R_full_decimal": rfull, "Ea_decimal": ea, "target_decimal": target,
            "Z_decimal": z, "C_full_decimal": cfull, "HminusL_decimal": hminusl,
            "R_phi_float": ba["float_R_phi"],
            "brief_decimal_tail_discrepancy": bd,
        },
        "poll": {
            "tag": poll["tag"], "generated_at_utc": poll["generated_at_utc"],
            "n_peer_files": poll["n_peer_files"],
            "raw_order_occurrences": poll["raw_order_occurrences"],
            "n_distinct_orders": poll["n_distinct_orders"],
            "raw_matrix_occurrences": poll["raw_matrix_occurrences"],
            "n_distinct_rref": poll["n_distinct_rref"],
            "n_near_band_orders": poll["n_near_band_orders"],
            "n_orders_decimal_evaluated": poll["n_orders_decimal_evaluated"],
            "n_decimal_exact_ties_orders": poll["n_decimal_exact_ties_orders"],
            "n_strictly_lower_orders": poll["n_strictly_lower_orders"],
            "n_strictly_lower_matrices": poll["n_strictly_lower_matrices"],
            "any_new_best": poll["any_new_best"],
            "numerical_claim_scan": {k: v for k, v in poll["numeric_claim_scan"].items()
                                      if k != "lowest_claims"},
        },
        "key_orders": {k: ka[k] for k in
                       ("n_key_orders", "n_strictly_lower", "n_exact_ties",
                        "n_higher", "any_new_best", "wall_seconds")},
        "propagation": {
            "target_relation": pr["target_relation"],
            "delta_Decimal": pr["delta_Decimal"],
            "is_strictly_lower": pr["is_strictly_lower"],
            "no_propagation_triggered": pr["no_propagation_triggered"],
            "checks_total": pr["checks_total"],
            "checks_passed": pr["checks_passed"],
            "checks_failed": pr["checks_failed"],
            "n30": n30, "n48": n48, "n51": n51, "n57": n57, "n60": n60,
        },
        "flags": [
            "PHASE92_BRIEF pinned 149-digit Decimal R_phi is correct only through decimal digit 145; its last 4 digits '2584' are wrong (true continuation 325588...). Our Decimal160 / independent Decimal120 dict evaluator / w3 Decimal220=320 agree with each other; baseline itself is unaffected.",
            "w1 06_decimal_eval.json first version had Ephi=0/Rphi=-target corruption; it was rewritten at 06:44 and 06:49 and now agrees with exact Decimal ties. Do not use the earlier file.",
            "w1 04_cost_dp.cpp current phi_val returns ln2 (0.693147...) at C<=1/3 instead of ln3; at C=1/3 with 3 equal children this is wrong. The (1/3,1/2) branch in the current file is the correct m=3,k=2 formula (w3's alert described an earlier/one-branch variant); w1 04_cost_dp produced only 'tables built' and no DP result by final poll. w1 fast_eval.hpp and the rewritten 05_validate_prefix.py agree with full phi to 7.8e-16/2.2e-16.",
            "w1 05_validate_prefix earlier R_J accumulation was wrong (EC summed over levels then one -log); fixed in 06:49 rerun. w1 06 Rphi strings only carry ~120 digits and their last few digits differ from the exact value due to local precision; our direct Decimal confirms the key orders exactly.",
            "w3 alert/03 decomposition: prefix-set cost decomposition validated on n21 11 orders (max abs diff 2.53e-13 float), n6 all 720 orders exhaustive DP match, n12 exact DP reproduces .5590882802896152 and 25920 optimum orders; w3 small-n9 DP check used old n9 D41 R_phi .42702612995651856, not current n9 KORDER D47 .4189652872167109784 (no effect on n21 order audit).",
            "w2 exact full 2^21 Boolean-lattice DP (same edge oracle as closure-lattice DP) reports opt_total=identity_total within -8.88e-16, opt R_phi=0.94689781016813335, optimal permutation count 311,351,040, 165 canonical tight orders, min non-tight edge slack 8.0000059920593003e-5; w2 Decimal100: all 67 tight edges vs double maxdiff 4.44e-14, all 165 tight path sums equal identity Ephi within 8.94e-97. Our independent Decimal120 confirms w2 opt and 4 canonical tight orders exact ties. w2 is the basis for 'baseline optimal over all 21! orders'; w5 did not re-run the 2^21 DP itself.",
        ],
    }
    (OUT / "ptc_phase92_report.json").write_text(json.dumps(report, indent=1))
    txt = []
    txt.append("c7-pod-e/p92-w5 Phase 92 PTC audit report")
    txt.append("verdict: PASS")
    txt.append(f"baseline checks {ba['checks_passed']}/{ba['checks_total']} passed")
    txt.append(f"D={ba['D']} digest={ba['D_digest_lex']}")
    txt.append(f"R_phi Decimal: {rphi}")
    txt.append(f"R2 Decimal: {r2}")
    txt.append(f"poll: orders raw/unique={poll['raw_order_occurrences']}/{poll['n_distinct_orders']}, "
               f"near={poll['n_near_band_orders']}, Decimal ties={poll['n_decimal_exact_ties_orders']}, "
               f"lower={poll['n_strictly_lower_orders']}, matrices lower={poll['n_strictly_lower_matrices']}, "
               f"any_new_best={poll['any_new_best']}")
    txt.append(f"key orders: {ka['n_key_orders']} total, ties={ka['n_exact_ties']}, higher={ka['n_higher']}, lower={ka['n_strictly_lower']}")
    txt.append(f"propagation: checks {pr['checks_passed']}/{pr['checks_total']}, is_strictly_lower={pr['is_strictly_lower']}")
    txt.append("flags:")
    for f in report["flags"]:
        txt.append(" - " + f)
    (OUT / "ptc_phase92_report.txt").write_text("\n".join(txt) + "\n")

    readme = []
    readme.append("# c7-e-w5 Phase-92 independent PTC audit — **PASS**\n")
    readme.append(f"**Date:** {tim}. **Role:** p92-w5. **Pod:** pod_e_entropy. **Timeline:** tree-6be26c8968d658d3.\n")
    readme.append("**Scope:** independent audit of the n21 D7721 baseline, final poll of w1/w2/w3/pod-e outputs for any lower coordinate order or new best, direct full Decimal trie validation of proposed optimal orders, and conditional baseline propagation audit for n30/n48/n51/n57/n60 and periodic families.\n")
    readme.append("**Write scope:** `runs/phase92/pod_e_entropy/members/c7-e-w5/` only.\n")
    readme.append("\n## Bottom line\n")
    readme.append("| Item | Independent verdict |\n|---|---|\n")
    readme.append("| n21 D7721 baseline | **PASS** — 37/37 checks, 0 failed |\n")
    readme.append(f"| rank / pivots | rank **7**, canonical RREF, pivots `[0,1,2,3,4,7,11]` |\n")
    readme.append(f"| D | **{ba['D']}** rows; MITM splits (10,11),(11,10),(9,12),(8,13) and independent nullspace enumeration over 3^14 free assignments all equal; digest `{ba['D_digest_lex']}`; weight histogram matches pinned |\n")
    readme.append("| hitting | **bad 0 / 823,542** nonzero words by two independent exhaustive enumerations (vectorized base-7 digits + pure-Python odometer); hit histogram has exactly the one zero word |\n")
    readme.append(f"| R_phi Decimal | **{rphi}** |\n")
    readme.append(f"| R2 / R_J / R_full | R2 **{r2}** (>0); RJ **{rj}**; Rfull **{rfull}** |\n")
    readme.append(f"| exact Decimal reference | w3 Decimal220=Decimal320: `{w3dec}`; our Decimal160 agrees to 155 fractional digits, independent Decimal120 dict evaluator to 115 digits; HminusL=lnZ and Rfull=-ln(Cfull)-target hold to <1e-150 |\n")
    readme.append("| brief 149-digit Decimal | **documentation anomaly, not a baseline failure**: agrees with exact through fractional digit 145; brief tail `2584` is wrong (true continuation `325588298551...`); abs diff ~6.7188e-147. Flagged in `brief_decimal_tail_discrepancy`; corrected check passes |\n")
    readme.append(f"| peer poll `{poll['tag']}` | {poll['n_peer_files']} peer files; {poll['raw_order_occurrences']} raw order occurrences -> **{poll['n_distinct_orders']} distinct orders**; {poll['raw_matrix_occurrences']} raw matrices -> **{poll['n_distinct_rref']} distinct RREF** (baseline only, no new code) |\n")
    readme.append(f"| order classification | {poll['n_near_band_orders']} near-band orders; {poll['n_orders_decimal_evaluated']} directly Decimal120 evaluated in the poll: **{poll['n_decimal_exact_ties_orders']} exact ties, 0 strictly lower**; **{poll['n_strictly_lower_matrices']} lower matrices**; any_new_best **{poll['any_new_best']}** |\n")
    readme.append(f"| key-order audit | {ka['n_key_orders']} explicitly proposed / sample orders (w2 DP optimum, 4 canonical tight orders, w1 SA/heuristic/identity/alt orders, w3 sample orders): **{ka['n_exact_ties']} exact ties, {ka['n_higher']} higher, 0 lower** |\n")
    readme.append("| w2 exact DP | full 2^21 Boolean-lattice DP opt = identity within −8.88e−16; optimal permutation count **311,351,040**; 165 canonical tight orders; min non-tight edge slack **8.0000059920593003e−05**; all 67 tight edges Decimal100 vs double ≤4.44e−14; all 165 path sums equal identity Ephi within 8.94e−97; our independent Decimal120 confirms opt order and 4 canonical orders exact ties |\n")
    readme.append(f"| propagation | **not triggered** (Delta = 0, is_strictly_lower False); baseline propagation audit **{pr['checks_passed']}/{pr['checks_total']} PASS**; n21/n24/n30/n33/n36/n39/n42/n45/n48/n51/n54/n57/n60/n63 and periodic families unchanged |\n")
    readme.append("| corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no global/all-n proof; no R_phi<=0 or negative R2/RJ; EOH out of scope |\n")
    readme.append("\n## Baseline details\n")
    readme.append(f"- Rows: `{json.dumps(ba['K'])}`\n")
    readme.append(f"- D weight histogram: `{json.dumps(ba['D_weight_hist'], separators=(',', ':'))}`\n")
    readme.append(f"- float64 trie R_phi `{ba['float_R_phi']!r}` (float accumulations differ from Decimal at ~1e-13; exact judgements use Decimal); pure-Python recursive trie agrees to 1.1e-13; float R_phi matches brief float within 1e-12.\n")
    readme.append("- Decimal80/120/160 convergence: all nine metrics agree within 1e-72/1e-112/1e-152 respectively.\n")
    readme.append("- Peer w1 D7721 is stored in mod-7 digits `{0,1,6}`; after normalising `6 -> -1` it is set-equal to the audited D and to w2's `{-1,0,1}` D.\n")
    readme.append("\n## Key proposed / sample orders directly validated by exact Decimal120 trie\n")
    readme.append(keys_txt + "\n")
    readme.append("\nNotes: w2's `opt_order` ties R_phi exactly but has R2 `0.603688785831110018...` and RJ `0.41626479196942689...`, slightly worse than identity's R2 `0.603579007196691502...`/RJ `0.41616886729187927...` (R_phi tie only; identity remains the R2/RJ-best among checked orders). Most w2 canonical tight orders and w1's SA order tie R2/RJ exactly with identity. The 4 w2 canonical orders checked are the first entries of `tight_path_orders_canonical` in w2's `02_tight_highprec.json`; w2 reports all 165 canonical orders tie and we verified a subset directly.\n")
    readme.append("\n## Propagation baseline (not triggered; Delta=0)\n")
    readme.append("Factor audits: n3 (`line_123` R_phi 0.15249066...), n6, n9 KORDER D47 (.4189652872167109784...), n12 D153 (.55908828028961520566...), n15 D563 (.68748495605098631939...), n18 D2069 (.82014870366002816585...), n21 D7721 (.94689781016811920848...): all rank/pivots/hitting bad0/D by MITM splits/validity/Decimal120 PASS. Reconstructed every known additive record from these factors (max abs diff <1e-100):\n")
    readme.append(f"- n30 = n21(+)n9: `{short(n30, 92)}`\n- n48 = n21(+)n27(=n21+n18+n9): `{short(n48, 92)}`\n- n51 = n21^2(+)n9: `{short(n51, 92)}`\n- n57 = n21^2(+)n15: `{short(n57, 92)}`\n- n60 = n21^2(+)n18: `{short(n60, 92)}`\n")
    readme.append("- Also reproduced and unchanged: n24=n21+n3, n33=n21+n12, n36=n21+n15, n39=n21+n18, n42=2*n21, n45=2*n21+n3, n54=2*n21+n12, n63=3*n21. Conditional: if a lower n21 order by Delta existed, every record with k n21 factors would lower by k*Delta; n21^k(+)base periodic families lower by k*Delta. Full table in `outputs/ptc_phase92_propagation_audit.json` (`periodic_families` and `affected_records_new_values`). No new record is claimed; Delta=0.\n")
    readme.append("\n## Peer-output audit flags (important)\n")
    for f in report["flags"]:
        readme.append(f"- {f}\n")
    readme.append("\n## Limits / honest caveats\n")
    readme.append("- w5's role is PTC audit, not a re-implementation of the full 2^21 DP: the claim that the identity order is the global R_phi optimum over all 21! coordinate orders rests on w2's exact subset DP (plus w2's tight-path Decimal checks, min non-tight slack 8e-5, w3's prefix-decomposition validation and our independent direct Decimal validation of proposed optimal orders). No strictly lower order or new code candidate exists in the audited/polled outputs.\n")
    readme.append("- Candidate poll is a finite snapshot (29 files at final2; later w1/w2/w3 final docs were inspected manually; w1 04_cost_dp produced no final DP result by finalization). Search randomness/DP implementation cannot be certified exhaustively by w5 in the available time.\n")
    readme.append("- The brief's 149-digit Decimal R_phi token is not exact beyond digit 145; use the Decimal320 value above. The last digits of w1's 120-digit Decimal output are likewise limited by its local precision; our direct Decimal120 is the authoritative audit value.\n")
    readme.append("- No all-n proof, no unconditional Theta claim, no R_phi<=0 / negative R2; corridor unchanged; EOH out of scope.\n")
    readme.append("\n## Artifacts\n")
    readme.append("- `scripts/audit_lib.py`, `scripts/independent_check.py`, `scripts/p92_lib.py` — independent audit math/trie library, fast Decimal evaluator, pinned constants.\n- `scripts/01_audit_baseline.py` — baseline full audit (37/37 PASS) -> `outputs/ptc_phase92_baseline_audit.json`, `outputs/01_audit_baseline.log`.\n- `scripts/02_poll_candidates.py` — peer-output poller -> `outputs/ptc_phase92_candidates_audit.json`, `outputs/ptc_phase92_candidate_inventory.json`, `outputs/ptc_phase92_poll_final2.json`.\n- `scripts/02b_audit_key_orders.py` — direct Decimal audit of explicit optimal/sample orders -> `outputs/ptc_phase92_key_orders_audit.json`, `outputs/02b_key_orders.log`.\n- `scripts/03_propagate.py` — baseline propagation audit (50/50 PASS) -> `outputs/ptc_phase92_propagation_audit.json`, `outputs/ptc_phase92_propagation_audit_baseline.json`, `outputs/03_propagate.log`.\n- `scripts/04_final_report.py` — this report/submission assembler -> `outputs/ptc_phase92_report.json`, `outputs/ptc_phase92_report.txt`.\n- `outputs/ptc_phase92_order_decimal_cache.json` — cached direct Decimal120 values for all evaluated orders.\n")
    (ROOT / "README.md").write_text("".join(readme))

    sub = {
        "member": "c7-pod-e/p92-w5", "role": "PTC audit", "phase": 92,
        "verdict": "PASS",
        "summary": ("n21 D7721 baseline independently PASS 37/37 (rank7 piv[0,1,2,3,4,7,11], "
                    "hitting bad0/823542, D=7721 via MITM+nullspace enum, exact Decimal); "
                    "no strictly lower order or new matrix in final poll (180 distinct orders, "
                    "169 near-band, 8 poll orders + 18 key orders Decimal120: exact ties only, "
                    "0 lower); w2 exact full 2^21 DP reports identity global optimum "
                    "(311,351,040 optimal permutations; min non-tight slack 8.0e-5); "
                    "propagation not triggered, baseline propagation audit 50/50 PASS; "
                    "flags: brief Decimal149 tail wrong after digit145 (true ...325588...), "
                    "w1 04 phi boundary bug/no DP result, w1 early 06 corruption; corridor unchanged."),
        "baseline_R_phi_decimal160": rphi,
        "baseline_R2_decimal160": r2,
        "checks": {"baseline": [ba["checks_passed"], ba["checks_total"]],
                   "propagation": [pr["checks_passed"], pr["checks_total"]]},
        "any_new_best": False, "propagation_triggered": False,
        "script_artifacts": ["scripts/01_audit_baseline.py", "scripts/02_poll_candidates.py",
                             "scripts/02b_audit_key_orders.py", "scripts/03_propagate.py",
                             "scripts/04_final_report.py"],
        "output_artifacts": ["outputs/ptc_phase92_baseline_audit.json",
                             "outputs/ptc_phase92_candidates_audit.json",
                             "outputs/ptc_phase92_key_orders_audit.json",
                             "outputs/ptc_phase92_propagation_audit.json",
                             "outputs/ptc_phase92_report.json"],
        "parent": "c7-pod-e", "timeline_tree": "tree-6be26c8968d658d3",
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    smd = []
    smd.append("# p92-w5 submission — PTC audit — **PASS**\n")
    smd.append("Baseline n21 D7721 independently PASS 37/37. No strictly lower coordinate order or new matrix in final poll; key/proposed optimal orders directly validated at Decimal120 are exact ties of the baseline R_phi. w2 exact full 2^21 DP reports identity global optimum (311,351,040 optimal permutations, min non-tight slack 8.0e-5); propagation not triggered, baseline propagation audit 50/50 PASS.\n")
    smd.append(f"- Baseline R_phi Decimal160: `{rphi}`\n- Corrected reference Decimal (w3 Decimal320): `{w3dec}`\n")
    smd.append("- Brief 149-digit Decimal tail `2584` is wrong after digit 145; true continuation `325588...` — precision/transcription artifact only, baseline unaffected.\n")
    smd.append("- Flags: w1 04_cost_dp boundary phi bug (ln2 at C=1/3) and no final DP result; w1 early 06 decimal had Ephi=0 corruption (fixed later); w1/w3 prefix decomposition validated; w2 tight paths all tie at Decimal100 within 8.94e-97.\n")
    smd.append("- Poll: 29 files, 180 distinct orders, 169 near-band, 8 poll + 18 key orders Decimal120, exact ties only, 0 strictly lower; 1 distinct matrix RREF = baseline only.\n")
    smd.append("- Propagation: Delta=0, unchanged n21/n24/n30/n33/n36/n39/n42/n45/n48/n51/n54/n57/n60/n63 and periodic families; conditional k*Delta formulas in propagation JSON.\n")
    smd.append("- No all-n proof; corridor unchanged; no R_phi<=0; EOH out of scope.\n")
    (ROOT / "submission.md").write_text("".join(smd))
    print("wrote README.md, submission.json, submission.md, outputs/ptc_phase92_report.json/.txt")


if __name__ == "__main__":
    main()
