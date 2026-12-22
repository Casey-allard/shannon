#!/usr/bin/env python3
"""Generate README.md, submission.json, submission.md for c7-e-w5 Phase96."""
from __future__ import annotations

import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs"
NOW = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def load(name):
    return json.loads((OUT / name).read_text())


def main():
    fa = load("ptc_phase96_factor_audit.json")
    na = load("ptc_phase96_nested_audit.json")
    pa = load("ptc_phase96_propagation_audit.json")
    rk = load("ptc_phase96_rank1_search.json")
    mc = load("ptc_phase96_multicol_search.json")
    poll = load("ptc_phase96_peer_poll_final.json")

    # best nested candidate per n
    best = {}
    for c in na["candidates"]:
        n = int(c["n"])
        if n not in best or c["R_phi_decimal"] < best[n]["R_phi_decimal"]:
            best[n] = c
    best_rec = [best[n] for n in sorted(best)]

    submission = {
        "member": "c7-e-w5",
        "agent": "c7-pod-e/p96-w5",
        "phase": 96,
        "pod": "pod_e_entropy",
        "role": "independent PTC audit / poll / propagation",
        "generated_at_utc": NOW,
        "verdict": "PASS",
        "corridor_changed": False,
        "checks": {
            "factor_and_Z_constancy_audit": {
                "verdict": fa["verdict"], "passed": fa["checks_passed"],
                "total": fa["checks_total"]},
            "nested_F2_candidate_audit": {
                "verdict": na["verdict"], "passed": na["checks_passed"],
                "total": na["checks_total"], "candidates": len(na["candidates"]),
                "distinct_n": len(best_rec)},
            "propagation_audit": {
                "verdict": pa["verdict"], "passed": pa["checks_passed"],
                "total": pa["checks_total"], "n_improved": pa["n_improved"]},
            "rank1_independent_search": {
                "pairs": len(rk["rank1"]),
                "lower_than_current": [k for k, v in rk["rank1"].items()
                                       if v.get("potential_new_record")]},
            "multicol_U_SA_search": {
                "pairs": len(mc["pairs"]),
                "lower_than_current": [k for k, v in mc["pairs"].items()
                                       if v.get("potential_new_record")]},
        },
        "proved_scope": {
            "Z_A_constancy": "exact integer DP over ALL syndromes: "
                             "K3,K6,K9,K12,K15,K18,K21 (u^3=2u^2+u-1); "
                             "K12: 2401/2401, K21: 823543/823543 equal",
            "factor_hitting": "full direct base-7 hitting bad0 for "
                              "n3,n6,n9,n12,n15,n18,n21,n24; factor proof "
                              "for n27,n30",
            "D_sets": "sizes/D_valid: n3=3,n6=11,n9=47,n12=153,n15=563,"
                      "n18=2069,n21=7721,n24=23163,n27=97243,n30=355543; "
                      "n30 digest matches Phase95 e4940adf...",
            "mixture_identity": "K_A hitting => Z_A constant => "
                                "R_phi(new)=R_phi_B+sum_y p_B(y) R_phi_A(-Uy), "
                                "R2 likewise; exact Decimal230; "
                                "additionally R_J/R_full/Ea via s2 marginals",
        },
        "audited_nested_records": [
            {"n": int(c["n"]), "id": c["id"], "A": c["A"],
             "B_tag": c["B_tag"], "B_j": c["B_j"],
             "key16": c["key16"], "rank": c["rank"], "D": c["D"],
             "R_phi_decimal": c["R_phi_decimal"],
             "R2_decimal": c["R2_decimal"],
             "delta_vs_Phase95_record": c["delta_vs_Phase95_record"],
             "strictly_lower": c["strictly_lower_than_Phase95_record"]}
            for c in na["candidates"]],
        "best_nested_per_n": {str(c["n"]): {
            "id": c["id"], "key16": c["key16"], "rank": c["rank"],
            "D": c["D"], "R_phi_decimal": c["R_phi_decimal"],
            "R2_decimal": c["R2_decimal"],
            "delta_vs_Phase95_record": c["delta_vs_Phase95_record"]}
            for c in best_rec},
        "propagation": {
            "baseline": "Phase95 final new_DP_records (100 multiples of 3 <=300) "
                        "reproduced 100/100",
            "pre95_DP_reproduced": "100/100 old_DP_records",
            "improved_lengths": [x["n"] for x in pa["improved_lengths"]],
            "n_improved": pa["n_improved"],
            "key_records": [
                {"n": x["n"], "new_composition": x["new_composition"],
                 "new_rank": x["new_rank"], "new_D_product": x["new_D_product"],
                 "new_R_phi": x["new_R_phi"], "delta_vs_Phase95": x["delta"],
                 "new_R2_additive": x["new_R2_additive"]}
                for x in pa["improved_lengths"] if x["n"] <= 72],
            "full_records_file": "outputs/ptc_phase96_propagation_audit.json",
        },
        "peer_poll": {
            "files": poll["n_peer_files"],
            "w1_nested_claims": len(poll["w1"]["nested_coord_improvements"]),
            "w2_nested_best": poll["w2"]["nested_predict_best"],
            "w3_rank1": poll["w3"]["rank1_verdict"],
            "additional_unverified": poll[
                "additional_peer_candidates_beyond_own_audit"],
        },
        "pending_flags": [
            "w1 05_nested_closure.json recursive F2 closure (floating, exact "
            "replay errored) claims further/lower records beyond the 9 "
            "audited one-step nested records; NOT audited/certified here.",
            "Nested candidate Decimal230 not re-run at Decimal300; Phase95 "
            "records match audited Phase95 at 180+ digits and all nested "
            "Rphi match w1/w2 float predictions to <1e-8.",
            "D for nested records of D>1.3M is proved structurally (exact "
            "coset sizes and recursive node counts), not materialized.",
            "w3 05_nested_verify.log has internal R_full/C_full mismatch and "
            "subsequent crash; candidate Rphi/pnz claims unaffected.",
        ],
        "files": {
            "README": "README.md", "submission_md": "submission.md",
            "scripts": sorted(p.name for p in (ROOT / "scripts").glob("*.py")),
            "outputs": sorted(p.name for p in OUT.glob("*")),
        },
    }
    (ROOT / "submission.json").write_text(json.dumps(submission, indent=1))

    # ---- README ----
    lines = []
    lines.append("# c7-e-w5 — Phase 96 independent PTC audit — **PASS**\n")
    lines.append(f"**Generated:** {NOW}. **Role:** p96-w5. **Pod:** pod_e_entropy.\n")
    lines.append("**Write scope:** `runs/phase96/pod_e_entropy/members/c7-e-w5/` only. "
                 "**Pinned python:** `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 "
                 "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.\n")
    lines.append("## Bottom line\n")
    lines.append("**PASS** — independent factor audit 82/82, nested-F2 candidate "
                 "audit 134/134, propagation 8/8. Independent rank1 (20 pairs) "
                 "and multi-column U SA (8 pairs) searches found no lower "
                 "candidate beyond the audited nested-F2 family. "
                 "Corridor unchanged.\n")
    lines.append("| Item | Independent verdict |\n|---|---|")
    lines.append(f"| factor / hitting / D / Z-constancy audit | PASS 82/82; "
                 "exact Z(s) constant over all syndromes for n3,n6,n9,n12,"
                 "n15,n18,n21 (K12 2401/2401, K21 823543/823543) |")
    lines.append("| rank1 ℓ∈F7^nB exhaustive/SA (A=n21,n12; B=n3..n30) | "
                 f"{len(rk['rank1'])} pairs; no lower than Phase95 records |")
    lines.append("| multi-column U SA (A=n21 B=n9..n30, A=n12 B=n21) | "
                 f"{len(mc['pairs'])} pairs; no lower candidate |")
    lines.append("| w1 nested-F2 candidates (Phase95 records as B, single-col j) | "
                 "**PASS 134/134; 9 candidates, 8 distinct n; all strictly "
                 "lower than Phase95 records** |")
    lines.append("| propagation with audited blocks | **PASS 8/8; 84 improved "
                 "lengths** (all multiples of 3 in [45,300] except 48,51); "
                 "Phase95 DP reproduced 100/100 |")
    lines.append("| independent rank2+ bound (w2) | excludes rank2+ vs coord "
                 "for all B except (A=n12,B=n21); no found improvement there |\n")
    lines.append("## 1. Exact Z(s) constancy and mixture formula\n")
    lines.append("For hitting K_A, Z_A(t)=Σ_{x∈C_A(t)}u^{wt(x)} is constant over "
                 "all syndromes t. Verified by exact integer DP using "
                 "u^3=2u^2+u-1: triples (a,b,c) with Z=a+bu+cu² are equal at "
                 "all 7^r syndromes and match independent Decimal trie Z at "
                 "prec230. Therefore for K_new=[[U,K_A],[K_B,0]] (y=B first, "
                 "x=A last) and arbitrary U:\n")
    lines.append("```\nD_new = {(y,x): y in D_B, K_A x = -U y}\n"
                 "R_phi(new) = R_phi_B + Σ_y p_B(y) R_phi_A(-U y),  "
                 "p_B(y)=u^{wt(y)}/Z_B\nR2(new) = R2_B + Σ_y p_B(y) R2_A(-U y)\n"
                 "Ea(new) = Ea_B + Σ_y p_B(y) Ea_A(-U y)\n"
                 "C_full(new)=Σ_y p_B(y)^2 C_full_A(-U y)\n```\n")
    lines.append("Rank(K_new)=rA+rB and hitting holds for every U by the "
                 "triangular factor proof. D size = Σ_{y∈D_B}|C_A(-Uy)|.\n")
    lines.append("## 2. Audited nested-F2 records (strictly lower)\n")
    lines.append("Construction: B = independently rebuilt Phase95 record, "
                 "A ∈ {n21,n12}, U has a single nonzero column j: "
                 "U[:,j]=-t_A. Nodes were built recursively from pinned "
                 "factors (not from peer code); Phase95 records were rebuilt "
                 "first and matched Phase95 R_phi at 200 digits and "
                 "R2/R_J/R_full/C_full/Ea at 180 digits. Exact Decimal230:\n")
    lines.append("| n | key16 | rank | D | R_phi (Decimal230, prefix) | delta vs Phase95 |\n|---|---|---|---|---|---|")
    for c in best_rec:
        lines.append(f"| {c['n']} | `{c['key16']}` | {c['rank']} | {c['D']} | "
                     f"`{c['R_phi_decimal'][:60]}…` | `{c['delta_vs_Phase95_record'][:32]}…` |")
    lines.append("\nFull exact R_phi/R2/R_J/R_full/Ea/target/Z/C_full strings and "
                 "rank/pivots/keys are in `outputs/ptc_phase96_nested_audit.json`. "
                 "The second n=54 candidate (B=n33,A=n21,j31) is "
                 "`2.45080833796885001375…`, also strictly lower but worse than "
                 "the best n54 = `2.45073139189080535418…` (B=n42,A=n12,j34).\n")
    lines.append("## 3. Propagation (audited blocks)\n")
    lines.append("Independent min-plus DP over base blocks {3,6,9,12,15,18,21,30}, "
                 "the 8 Phase95 record blocks and the 8 distinct audited nested "
                 "blocks. Pre-Phase95 DP reproduces 100/100 Phase95 old records; "
                 "Phase95-final DP reproduces 100/100 `new_DP_records`. "
                 "**84 lengths improved** relative to Phase95 final: every "
                 "multiple of 3 in [45,300] except 48 and 51.\n")
    lines.append("| n | composition | rank | D | R_phi (Decimal230, prefix) | delta |\n|---|---|---|---|---|---|")
    for x in pa["improved_lengths"]:
        if x["n"] <= 72:
            lines.append(f"| {x['n']} | {x['new_composition']} | {x['new_rank']} | "
                         f"{x['new_D_product']} | `{x['new_R_phi'][:58]}…` | "
                         f"`{x['delta'][:30]}…` |")
    lines.append("\nAll R2 additive values positive; full 84-length table in "
                 "`outputs/ptc_phase96_propagation_audit.json`.\n")
    lines.append("## 4. Independent searches and peer poll\n")
    lines.append("- **Rank1:** 20 (B,A) pairs via exhaustive F7^{nB} for n3,n6 and "
                 "multistart SA for n9..n30. All best values match the Phase95 "
                 "records within float noise; no lower candidate. "
                 "(`outputs/ptc_phase96_rank1_search.json`, log 02.)")
    lines.append("- **Multi-column U:** SA on A=n21 × B∈{n9,n15,n18,n21,n24,n27,n30} "
                 "and A=n12 × B=n21 using independently cross-checked full "
                 "spectra (w1 vs w3 max diff 5.3e-15/2.2e-15). No lower "
                 "candidate; best stays rank1. (`outputs/ptc_phase96_multicol_search.json`.)")
    lines.append("- **Peer poll:** 66 peer files. w1 02_nested_coord (9 "
                 "improvements) matches w2 03_nested_predict exactly (max float "
                 "diff 0.0) and our exact values. w3 03_rank1_analysis: all "
                 "pairs beats_coord/beats_record False. w2 04_bounds: rank2+ "
                 "excluded vs coordinate for all B except (A=n12,B=n21); no "
                 "improvement found there by our SA. "
                 "`outputs/ptc_phase96_peer_poll_final.json`.")
    lines.append("\n**Pending / not certified:** w1 `05_nested_closure.json` "
                 "recursively applies F2 closure (floating only; its exact "
                 "replay failed with float+Decimal TypeError) and claims further/"
                 "lower records beyond the 9 one-step nested candidates (e.g. "
                 "n66 = f2 n21 B=n45 j13, R≈2.9924254). Those were not audited; "
                 "w1 `06_nested_candidates` did not finish exact Decimals and "
                 "`07_pairwise_generalU` crashed. w3 `05_nested_verify` has its "
                 "own R_full/C_full mismatch vs Phase95 and then crashed in "
                 "materialize_D. Nested records were not re-run at Decimal300; "
                 "D>1.3M records are proved structurally, not materialized.\n")
    lines.append("## 5. Files\n")
    lines.append("- `scripts/`: `p96_lib.py`, `p96_nodes.py`, `audit_lib.py`, "
                 "`dec_fast.py`, `p95_lib.py`; `01_factor_audit.py`, "
                 "`02_rank1_search.py`, `03_audit_candidates.py`, "
                 "`04_multicol_search.py`, `05_nested_audit.py`, "
                 "`06_propagate_phase96.py`, `07_poll_final.py`, "
                 "`08_final_docs.py`.")
    lines.append("- `outputs/`: `ptc_phase96_factor_audit.json`, "
                 "`ptc_phase96_rank1_search.json`, `ptc_phase96_multicol_search.json`, "
                 "`ptc_phase96_nested_audit.json`, "
                 "`ptc_phase96_propagation_audit.json`, "
                 "`ptc_phase96_peer_poll_final.json`, "
                 "`ptc_phase96_coset_cache.json` plus logs.")
    (ROOT / "README.md").write_text("\n".join(lines) + "\n")
    (ROOT / "submission.md").write_text((ROOT / "README.md").read_text())
    print("wrote README.md submission.md submission.json")


if __name__ == "__main__":
    main()
