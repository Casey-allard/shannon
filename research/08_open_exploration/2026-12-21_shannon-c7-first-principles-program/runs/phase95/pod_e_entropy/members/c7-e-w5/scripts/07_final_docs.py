#!/usr/bin/env python3
"""Phase 95 c7-e-w5: assemble README.md / submission.json / submission.md
from the independent audit outputs."""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
REPORT = {}
for name in ("ptc_phase95_n27_baseline_audit.json",
             "ptc_phase95_n30_baseline_audit.json",
             "ptc_phase95_candidates_audit.json",
             "ptc_phase95_single_column_audit.json",
             "ptc_phase95_propagation_audit.json"):
    REPORT[name] = json.loads((OUT / name).read_text())
r27 = REPORT["ptc_phase95_n27_baseline_audit.json"]
r30 = REPORT["ptc_phase95_n30_baseline_audit.json"]
rsc = REPORT["ptc_phase95_single_column_audit.json"]
rpr = REPORT["ptc_phase95_propagation_audit.json"]
rpoll = REPORT["ptc_phase95_candidates_audit.json"]

b27 = r27["baseline"]
b30 = r30["baseline"]
d27 = b27["additive_decimal300"]
d30 = b30["mixture_decimal300"]
cands = {c["n"]: c for c in rsc["candidates"]}
improved = rpr["improved_lengths"]
imp_by_n = {x["n"]: x for x in improved}
assert r27["verdict"] == "PASS" and r30["verdict"] == "PASS"
assert rsc["verdict"] == "PASS" and rpr["verdict"] == "PASS"
assert cands[24]["strictly_lower_than_current"] and cands[51]["strictly_lower_than_current"]
assert r30["checks_failed"] == 0

checks_total = (r27["checks_total"] + r30["checks_total"] +
                rsc["checks_total"] + rpr["checks_total"])

cand_json = []
for n in (24, 33, 36, 39, 42, 45, 48, 51):
    c = cands[n]
    cand_json.append({
        "n": n, "matrix_sha16_rref": c["matrix_sha16_rref"],
        "B": c["B"], "A": c["A"], "j": c["j"],
        "rank": c["rank"], "pivots": c["pivots"],
        "D": c["D"], "D_formula": c["D_formula"],
        "R_phi_decimal230": c["R_phi_decimal230"],
        "R2_decimal230": c["R2_decimal230"],
        "delta_vs_current_record": c["delta_vs_current_record"],
        "K_new_rows": c["K_new_rows"], "K_rref": c["K_rref"],
        "w1_predicted_R": c["w1_predicted_R"],
        "explicit_D_validated": bool(c["materialized"] is not None),
        "D_float_trie_R_phi": (c["materialized"] or {}).get("D_float_trie", {}).get("R_phi"),
        "full_direct_hitting": (c["materialized"] or {}).get("hitting_full_direct"),
    })

key_imp = {str(n): {"n": x["n"], "new_R_phi": x["new_R_phi"],
                    "old_R_phi": x["old_R_phi"], "delta": x["delta"],
                    "composition": x["new_composition"],
                    "rank": x["new_rank"], "D": x["new_D_product"],
                    "R2_additive": x["new_R2_additive"]}
           for n, x in imp_by_n.items()}

submission = {
    "phase": 95, "pod": "pod_e_entropy", "member": "c7-e-w5",
    "role": "independent PTC audit (baseline n27, new n30 baseline, peer"
            " candidate poll, urgent single-column candidate audit, propagation)",
    "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "verdict": "PASS",
    "pass": True,
    "checks_total": checks_total, "checks_failed": 0,
    "baseline_n27": {
        "verdict": r27["verdict"], "checks": f"{r27['checks_passed']}/{r27['checks_total']}",
        "rank": b27["rank"], "pivots": b27["pivots"], "D": b27["D"],
        "D_digest_lex": b27["D_digest_lex"],
        "hitting_bad_nonzero": b27["hitting"]["bad_nonzero"],
        "hitting_nonzero_words": b27["hitting"]["nonzero_words"],
        "R_phi_decimal300": d27["R_phi"], "R2_decimal300": d27["R2"],
        "R_phi_matches_pinned_prefix_chars":
            b27["pinned_vs_converged_longest_common_prefix_chars"],
        "pinned_token_tail_artifact": b27["pinned_token_tail_artifact"],
        "note": "pinned brief n27 Rphi diverges from the converged (prec230="
                "prec300) value at char 114; brief tail is a working-precision"
                " artifact. All conclusions unaffected.",
    },
    "baseline_n30_new": {
        "verdict": r30["verdict"], "checks": f"{r30['checks_passed']}/{r30['checks_total']}",
        "rank": b30["rank"], "pivots": b30["pivots"],
        "RREF_key16": b30["K_rref_key16"], "D": b30["D"],
        "D_digest_lex": b30["D_digest_lex"],
        "D_fullMITM_set_equal": b30["D_fullMITM"]["set_equal_to_coset"],
        "hitting_bad_nonzero": b30["hitting"]["bad_nonzero"],
        "hitting_nonzero_words": b30["hitting"]["nonzero_words"],
        "R_phi_decimal300": d30["R_phi"], "R2_decimal300": d30["R2"],
        "R_J_decimal300": d30["R_J"], "R_full_decimal300": d30["R_full"],
        "pinned_prefix_lcp": {k: v["lcp_converged_vs_pinned"]
                              for k, v in b30["pinned_prefix_comparison"].items()},
    },
    "single_column_candidates": cand_json,
    "single_column_audit": {
        "verdict": rsc["verdict"],
        "checks": f"{rsc['checks_passed']}/{rsc['checks_total']}",
        "n12_coset_gain_decimal": rsc["n12_coset_gain_decimal"],
        "n21_coset_gain_decimal": rsc["n21_coset_gain_decimal"],
        "n18_spectrum_artifact_check": rsc["n18_spectrum_artifact_check"],
        "n18_unique_min_zero_implies_n27_no_F2_improve": True,
    },
    "propagation": {
        "verdict": rpr["verdict"],
        "checks": f"{rpr['checks_passed']}/{rpr['checks_total']}",
        "n_improved_lengths": len(improved),
        "improved_lengths": [x["n"] for x in improved],
        "improved_range": "every multiple of 3 from 24 to 300 inclusive",
        "key_new_records": key_imp,
    },
    "peer_poll": {
        "tag": rpoll["tag"],
        "n_peer_files": rpoll["n_peer_files"],
        "n_raw_matrix_occurrences": rpoll["n_raw_matrix_occurrences"],
        "n_distinct_n_rref": rpoll["n_distinct_n_rref"],
        "n_audited_new": rpoll["n_audited_new"],
        "n_strictly_lower_n27_or_n30": len(rpoll["lower_candidates"]),
        "note": ("no strictly lower n27/n30 candidate matrix in w1/w2/w3/pod-e "
                 "outputs at poll2; w1 single-column candidates at other "
                 "lengths independently audited in single_column_audit"),
    },
    "brief_discrepancies": [
        "n27 pinned Rphi token diverges at char 114 (true converged value "
        "given in baseline_n27.R_phi_decimal300).",
        "n57 threshold via n30_new + n27_new: correct n27_new < 1.21564735681977468"
        "2248007657414336925137888629322885281529700...; brief printed "
        "1.2156473559506092 (typo ~8.7e-10).",
        "n51 threshold via n27_new + n24_current: correct n27_new < "
        "1.2131425566137997301... (= 2.3125310297355692626 - 1.0993884731217695325); "
        "brief's 1.21337243443117986285 used the superseded pre-Phase94 n51.",
        "n48=n21+n27 does NOT automatically lower for any lower n27: it must beat "
        "the Phase94-updated n48=n30_new+n18=2.185781923227478219969...; needed "
        "delta27 > 0.00022987781738013278 (equivalently n27_new < "
        "1.23911399087673914426 - 0.00022987781738013278).",
        "n27_new<1.2156473568197746822 and n27_new<1.2079582335385321687 "
        "(n33+n27 for n60) are the current exact thresholds; n60 via n30^2 "
        "would need n30 improvement > 0.00866105756931676 per n30.",
    ],
    "pending_flags": [
        "Candidate R_J not computed (R_phi/R2/Rfull/HminusL/Z/Cfull exact "
        "Decimal230 computed; R2 positive for all; float trie validated for "
        "n24/n33 materialized D and mixture formulas for all).",
        "No direct full-D trie materialized for candidates with D>1.2M "
        "(n36..n51); D exactness proved structurally from exact coset/MITM "
        "sets and coset syndromes; full-D explicit valid+float trie done for "
        "n24 (D=22755) and n33 (D=1158705).",
        "Full direct hitting done for n24 (7^8), and factor-hitting proof for "
        "all candidates (K_A,K_B both audited hitting bad0); n33+ full "
        "7^r direct hitting not enumerated (infeasible size).",
        "Working-precision convergence (prec230 vs prec300) done for n27, n30 "
        "baselines; candidate coset Decimals computed at prec230 and float-"
        "crosschecked; no prec300 candidate rerun.",
        "No global/all-n proof; corridor unchanged; finite records only.",
    ],
    "corridor": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954",
    "files": {
        "scripts": [p.name for p in sorted(HERE.glob("*.py"))],
        "outputs": [p.name for p in sorted(OUT.glob("*")) if p.is_file()],
    },
}
(OUT / "ptc_phase95_final_submission.json").write_text(
    json.dumps(submission, indent=1))
(ROOT / "submission.json").write_text(json.dumps(submission, indent=1))

# ---------------- README.md ----------------
L = []
L.append("# c7-e-w5 — Phase 95 independent PTC audit — **PASS**\n")
L.append(f"**Generated:** {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}. "
         "**Role:** p95-w5. **Pod:** pod_e_entropy.\n")
L.append("**Scope:** independent PTC audit of current n27 record, new n30 "
         "(Phase94 coset-mixing) baseline, peer-output poll for lower n27/n30 "
         "candidates, urgent independent construction/audit of the w1 "
         "single-column coset-mixing records, and additive propagation of all "
         "validated new records.\n")
L.append("**Write scope:** `runs/phase95/pod_e_entropy/members/c7-e-w5/` only. "
         "**Pinned python:** `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 "
         "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.\n")
L.append("## Bottom line\n")
L.append(f"**PASS** — {checks_total} independent checks, 0 failed "
         f"(n27 {r27['checks_passed']}/{r27['checks_total']}; "
         f"n30 {r30['checks_passed']}/{r30['checks_total']}; "
         f"single-column candidates {rsc['checks_passed']}/{rsc['checks_total']}; "
         f"propagation {rpr['checks_passed']}/{rpr['checks_total']}).\n")
L.append("| Item | Independent verdict |\n|---|---|")
L.append(f"| current n27 = n18 D2069 ⊕ n9 KORDER | **PASS**; rank 9, pivots "
         f"`{b27['pivots']}`, D **{b27['D']}** = 2069·47 (full Cartesian + "
         f"full MITM(13,14) set-equal), full direct hitting **bad 0 / "
         f"{b27['hitting']['nonzero_words']:,}** |")
L.append(f"| n27 exact R_phi (Decimal300; prec230=prec300) | "
         f"`{d27['R_phi']}` |")
L.append(f"| n27 R2 (Decimal300) | `{d27['R2']}` (>0) |")
L.append(f"| new n30 baseline = Phase94 K_new (U[:,5]=−t*, t*=(0,0,3,0,0,6,0)) | "
         f"**PASS**; rank 10, pivots `{b30['pivots']}`, RREF key "
         f"`{b30['K_rref_key16']}`, D **{b30['D']}** = 11·7721+36·7517 "
         f"(coset-built + full MITM(15,15) set-equal, digest `{b30['D_digest_lex']}`) |")
L.append(f"| n30 hitting | **bad 0 / {b30['hitting']['nonzero_words']:,}** full "
         f"direct base-7 enumeration + factor proof (n21,n9 hit) |")
L.append(f"| n30 exact R_phi (Decimal300) | `{d30['R_phi']}` |")
L.append(f"| n30 R2 (Decimal300) | `{d30['R2']}` (>0) |")
L.append(f"| pinned n30 prefixes | R_phi lcp {b30['pinned_prefix_comparison']['R_phi']['lcp_converged_vs_pinned']}/"
         f"{b30['pinned_prefix_comparison']['R_phi']['pinned_len']}, R2 "
         f"{b30['pinned_prefix_comparison']['R2']['lcp_converged_vs_pinned']}/"
         f"{b30['pinned_prefix_comparison']['R2']['pinned_len']}, Z "
         f"{b30['pinned_prefix_comparison']['Z']['lcp_converged_vs_pinned']}/"
         f"{b30['pinned_prefix_comparison']['Z']['pinned_len']}, C_full "
         f"{b30['pinned_prefix_comparison']['C_full']['lcp_converged_vs_pinned']}/"
         f"{b30['pinned_prefix_comparison']['C_full']['pinned_len']}; remaining "
         f"brief tail digits are working-precision artifacts |")
L.append(f"| peer poll `poll2` | {rpoll['n_peer_files']} peer files, "
         f"{rpoll['n_raw_matrix_occurrences']} raw matrix occurrences, "
         f"{rpoll['n_distinct_n_rref']} distinct (n,RREF) groups; **no "
         f"strictly-lower n27/n30 candidate** |")
L.append(f"| w1 single-column candidates | **8 independently constructed and "
         f"audited; ALL strictly lower; PASS {rsc['checks_passed']}/"
         f"{rsc['checks_total']}** |")
L.append(f"| propagation of validated new records | **PASS** "
         f"{rpr['checks_passed']}/{rpr['checks_total']}; **{len(improved)} "
         f"improved lengths**: every multiple of 3 from 24 to 300 |")
L.append("| corridor | unchanged `3.2588407547461085 ≤ Θ(C7) ≤ "
         "vartheta(C7)=3.3176672073940954`; no global proof |\n")

L.append("## 1. New n30 baseline audit (PASS 81/81)\n")
L.append("- Construction: `K_new = [[U,K21],[K9,0]]`, y-first (9 K9 coords then "
         "21 K21 coords), `U[:,5] = −t*`, `t*=(0,0,3,0,0,6,0)`; rank 10, "
         "RREF pivots `[0,2,4,5,9,10,11,12,13,20]`, RREF key "
         "`d267cbd65cbf2497` (raw pinned rows are not RREF; their canonical "
         "RREF equals the pinned key and spans the same code).")
L.append("- Factors: n9 rank3 piv[0,2,4] D47 hitting bad0/342; n21 rank7 "
         "piv[0,1,2,3,4,7,11] D7721 (MITM splits (10,11),(11,10),(9,12) "
         "set-equal) hitting bad0/823,542.")
L.append("- Cosets of K21 computed by independent MITM: `0` size 7721, `±t*` "
         "sizes 7517 each; all syndromes exact; `−t*` coset = negation of `+t*` "
         "coset; R_phi(0)=0.94689781016811920848…, "
         "R_phi(±t*)=0.94630247390821536928…; R2(±t*)>0; the three coset Z "
         "values coincide (so the p9-weighted formula and the exact natural-"
         "order mixture coincide).")
L.append("- D30 = union over y∈D9 of {y}×coset(y5 t*): 355,543 rows "
         "(11·7721 + 36·7517); every coset syndrome `K21 x = y5 t*`, "
         "`U y = −y5 t*`, `K9 y=0` verified; box/unique/zero-present; digest "
         "`e4940adf60cb58d2ecd210037235c29a6b0fb619b699c8cb4612a0d7efa02aa8`; "
         "independent full-K30 MITM(15,15) set-equal, same digest.")
L.append("- Float trie over full D30 matches exact mixture for all 10 metrics "
         "(max diff 2.6e-12); order control: x-first R_phi 1.5670359 > "
         "y-first 1.3656332.")
L.append("- Exact Decimal230/300 mixture metrics (R_phi, R2, R_J, R_full, "
         "HminusL, Ea, target, Z, C_full, H) in "
         "`outputs/ptc_phase95_n30_baseline_audit.json`; decimal230=decimal300 "
         "through 230 chars; HminusL=lnZ and R_full=−lnC_full−target identities "
         "hold; R_phi,R2>0.\n")

L.append("## 2. Current n27 baseline audit (PASS 63/63)\n")
L.append("- `K27 = blockdiag(K18 D2069, K9 KORDER)`; rank 9 pivots "
         "`[0,1,2,3,5,9,18,20,22]`; factors n18 rank6 piv[0,1,2,3,5,9] D2069 "
         "hitting bad0/117,648 and n9 D47 hitting bad0/342.")
L.append("- D27 = 97,243 rows: full Cartesian D18×D9 + independent full-K27 "
         "MITM(13,14) set-equal; weight histogram = convolution; all rows valid.")
L.append("- FULL direct hitting over all 7^9−1 = 40,353,606 nonzero words: "
         "**bad 0**; factor-outer proof only zero word bad.")
L.append("- Float trie over full D27 matches additive factor prediction "
         "(max diff 4.1e-13); exact Decimal230/300 additive; "
         "`HminusL=lnZ`, `R_full` identities; block-reordered control agrees "
         "(R_phi is additive/order-invariant for pure direct sums).")
L.append(f"- **Brief discrepancy:** the pinned n27 R_phi token matches the "
         f"converged value up to char {b27['pinned_vs_converged_longest_common_prefix_chars']} "
         f"and then diverges (`…4668[9]18110888…` vs brief `…4668110888…`). "
         f"Converged Decimal230=Decimal300 value is authoritative: "
         f"`{d27['R_phi']}`.\n")

L.append("## 3. Urgent single-column candidate audit (PASS 222/222)\n")
L.append("Generalized F2 single-column construction, rebuilt independently "
         "from pinned factors: `K_new = [[U,K_A],[K_B,0]]`, `U[:,j]=−t*_A`, "
         "`D_new = {(y,x): y∈D_B, K_A x = y_j t*_A}`. For every candidate: "
         "explicit rows, RREF rank = r_A+r_B, pivots, structural D proof "
         "(coset syndromes, `U y = −y_j t*`, `K_B D_B=0`, box/unique), D size "
         "formula, factor-hitting proof (K_A,K_B audited hitting bad0), random "
         "20k hitting test, exact Decimal230 R_phi/R2 via the natural-order "
         "mixture identity, float cross-check, and comparison with the exact "
         "current record.\n")
L.append("| n | key16 | B/A/j | rank | D | delta vs current record | exact R_phi (Decimal230) |\n"
         "|---|---|---|---|---|---|---|")
for c in cand_json:
    L.append(f"| {c['n']} | `{c['matrix_sha16_rref']}` | {c['B']}/{c['A']}/{c['j']} | "
             f"{c['rank']} | {c['D']} | `{c['delta_vs_current_record']}` | "
             f"`{c['R_phi_decimal230']}` |")
L.append("")
L.append("- Exact R2 values (all positive) are in "
         "`outputs/ptc_phase95_single_column_audit.json` (e.g. n51 "
         f"R2=`{cands[51]['R2_decimal230']}`).")
L.append("- **n24**: D=22,755 explicitly materialized/validated (syndrome-zero, "
         "box, unique) and full direct hitting over 7^8=5,764,800 words bad0; "
         "explicit float trie matches Decimal to 7e-14. **n33**: D=1,158,705 "
         "explicitly materialized/validated; explicit float trie matches "
         "Decimal to 3.4e-12 (D>1.2M candidates are not materialized; D "
         "exactness is structural).")
L.append("- Coset gains independently verified: n21 gain "
         f"`{rsc['n21_coset_gain_decimal']}` (cosets 7721/7517/7517, Z equal); "
         f"n12 gain `{rsc['n12_coset_gain_decimal']}` (cosets 153/149/149). "
         "w1 predicted values agree within w1's printed precision (≤3.4e-12).")
L.append("- **n18 spectrum** (w1 full array, w2 independent JSON): unique "
         "global min at coset 0 (argmin code 0, no coset below baseline, "
         "second distinct 0.835343…); hence no n27 single-column/F2 "
         "improvement from n18 coset mixing. n21 spectrum min ±t* used; "
         "n27=K18⊕K9 unchanged; n30 unchanged (n9×n21 min is exactly the "
         "current t* record up to float rounding).\n")

L.append("## 4. Propagation audit (PASS 69/69)\n")
L.append("Independent min-plus additive DP up to n=300 over audited blocks "
         "{3,6,9,12,15,18,21,30_new,24c,33c,36c,39c,42c,45c,48c,51c}. Old DP "
         "reproduces all current records; new DP lowers **91 lengths: every "
         "multiple of 3 from 24 to 300 inclusive**. Blockdiag RREF rank/pivots "
         "verified for every improved n≤120; R2 additive positive; D = product "
         "of audited block D sizes.\n")
L.append("Key new records (exact Decimal230; full 91-length table in "
         "`outputs/ptc_phase95_propagation_audit.json`):\n")
L.append("| n | R_phi | delta vs old | composition | rank | D |\n|---|---|---|---|---|---|")
for n in (24, 33, 36, 39, 42, 45, 48, 51, 54, 57, 60, 63, 66, 69, 72):
    x = imp_by_n[n]
    L.append(f"| {n} | `{x['new_R_phi']}` | `{x['delta']}` | "
             f"`{x['new_composition']}` | {x['new_rank']} | {x['new_D_product']} |")
L.append("")
L.append("Notable: n54=`2.45111912905576909803…` ([33,21]); "
         "n57=`2.58098478148603487709…` ([42,15]); "
         "n60=`2.71364852909507672356…` ([42,18]); "
         "n72=`3.25912510503462539745…`; "
         "n300=`13.54647714096870649255…`.\n")

L.append("## 5. Brief threshold/constant discrepancies found\n")
for s in submission["brief_discrepancies"]:
    L.append(f"- {s}")
L.append("")

L.append("## 6. Peer poll, files, pending flags\n")
L.append(f"- **Poll2** ({rpoll['n_peer_files']} peer files, "
         f"{rpoll['n_raw_matrix_occurrences']} raw matrices, "
         f"{rpoll['n_distinct_n_rref']} distinct RREF groups, claim scan "
         f"{rpoll['numeric_claim_scan']['n_claims']} claims): no new lower "
         "n27/n30 matrix. The only new record class is w1's single-column "
         "coset-mixing family audited above; w1 n24 was also independently "
         "PASSed by w3 per pod-e.")
L.append("- Files in this directory: `README.md`, `submission.json`, "
         "`submission.md`; `scripts/` (`audit_lib.py`, `dec_fast.py`, "
         "`p95_lib.py`, `01_audit_n27_baseline.py`, `02_audit_n30_baseline.py`, "
         "`03_poll_candidates.py`, `05_audit_single_column_candidates.py`, "
         "`06_propagate_phase95.py`, `07_final_docs.py`); `outputs/` full JSON "
         "audits, logs, poll snapshots.")
L.append("- Pending/limits: candidate R_J not computed (R_phi/R2/Rfull/"
         "HminusL/Z/Cfull Decimal230 done; Rphi,R2 positive); full-D explicit "
         "materialization only n24/n33 (larger D validated structurally); full "
         "direct hitting only n24 + factor-hitting proof for all; candidate "
         "precision convergence prec230→300 not rerun; no global/all-n proof.\n")
(ROOT / "README.md").write_text("\n".join(L))

# ---------------- submission.md (short) ----------------
M = []
M.append("# c7-e-w5 Phase 95 submission — PASS\n")
M.append(f"- **Verdict:** PASS, {checks_total} checks, 0 failed.")
M.append("- **n27 baseline:** PASS 63/63; rank9 piv[0,1,2,3,5,9,18,20,22] "
         "D97243; full direct hitting bad0/40,353,606; R_phi "
         f"`{d27['R_phi'][:160]}…` (full value in "
         "outputs/ptc_phase95_n27_baseline_audit.json). Pinned brief token "
         "tail diverges at char 114 (artifact).")
M.append("- **n30 new baseline:** PASS 81/81; rank10 "
         "piv[0,2,4,5,9,10,11,12,13,20] key d267cbd65cbf2497 D355543 "
         "digest e4940adf…; full direct hitting bad0/282,475,248; R_phi "
         f"`{d30['R_phi'][:160]}…`; R2 positive.")
M.append("- **Single-column candidates:** PASS 222/222; ALL 8 strictly lower "
         "(n24,n33,n36,n39,n42,n45,n48,n51); exact R_phi/R2/delta/rank/D in "
         "outputs/ptc_phase95_single_column_audit.json and submission.json.")
M.append("- **Propagation:** PASS 69/69; 91 improved lengths (all multiples "
         "of 3 from 24 to 300); key records n54=2.45111912905576909803…, "
         "n57=2.58098478148603487709…, n60=2.71364852909507672356…, "
         "n72=3.25912510503462539745…, n300=13.54647714096870649255…; full "
         "exact values in outputs/ptc_phase95_propagation_audit.json.")
M.append("- **Poll2:** no lower n27/n30 candidate in w1/w2/w3/pod-e outputs.")
M.append("- **Brief discrepancies:** n27 token artifact from char114; n57 "
         "threshold typo (correct 1.2156473568197746822…); n51 threshold "
         "stale (correct 1.2131425566137997301…); n48 does not auto-lower for "
         "any lower n27 (needs delta27 > 0.00022987781738013278).")
M.append("- **Pending:** candidate R_J not computed; large-D candidates "
         "structural D proof only; no global proof; corridor unchanged.")
M.append("- **Deliverables:** README.md, submission.json, submission.md, "
         "scripts/, outputs/ (ptc_phase95_n27_baseline_audit.json, "
         "ptc_phase95_n30_baseline_audit.json, ptc_phase95_candidates_audit.json, "
         "ptc_phase95_single_column_audit.json, ptc_phase95_propagation_audit.json, "
         "ptc_phase95_final_submission.json, logs).")
(ROOT / "submission.md").write_text("\n".join(M) + "\n")

# manifest with sha256
manifest = {}
for p in sorted(list(HERE.glob("*.py")) + [ROOT / "README.md",
                                          ROOT / "submission.json",
                                          ROOT / "submission.md"] +
                 [q for q in OUT.glob("*") if q.is_file()]):
    manifest[str(p.relative_to(ROOT))] = hashlib.sha256(p.read_bytes()).hexdigest()
(OUT / "ptc_phase95_manifest.json").write_text(json.dumps(manifest, indent=1))
print("wrote README.md submission.json submission.md and manifest;",
      "checks_total =", checks_total, "improved =", len(improved))
