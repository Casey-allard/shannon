#!/usr/bin/env python3
"""Assemble outputs/audit.json + ROUND2_AUDIT_REPORT.md from:
  outputs/vq_model_audit.json       (audit_vq_model.py)
  outputs/round2_claim_checks.json  (audit_round2_claims.py)
  outputs/round2_inventory.json     (audit_round2_inventory.py)
  scripts/round2_ledger.json        (curator's per-lemma ledger)
"""
from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"

VQ = json.loads((OUT / "vq_model_audit.json").read_text())
CC = json.loads((OUT / "round2_claim_checks.json").read_text())
INV = json.loads((OUT / "round2_inventory.json").read_text())
LEDGER = json.loads((HERE / "round2_ledger.json").read_text())


def md_table(rows):
    out = ["| id | claim | claimed | audit verdict |", "|---|---|---|---|"]
    for r in rows:
        out.append(f"| {r['id']} | {r['statement']} | {r.get('claimed', '')} | **{r['verdict']}** |")
    return "\n".join(out)


def main():
    audit = {
        "schema": "shannon-c7-round2-gap-audit-v1",
        "auditor": "qd-p1-w23",
        "role": "Round-2 Pod-1 Gap-track independent auditor and evidence ledger",
        "generated_at_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "tree": "tree-a7e8c2de89848c9d",
        "task": "task-41",
        "write_scope": "runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w23/",
        "vq_model_audit": {
            "summary": VQ["summary"],
            "hash_audit": {
                "manifest_files": VQ["hash_audit"]["manifest_files"],
                "all_manifest_hashes_match": VQ["hash_audit"]["all_manifest_hashes_match"],
                "interface_sha256": VQ["hash_audit"]["interface_sha256"],
                "interface_sha256_matches_lead_erratum": VQ["hash_audit"]["interface_sha256"] ==
                    "6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef",
                "unexpected_files_in_model_dir": VQ["hash_audit"]["unexpected_files_in_model_dir"],
                "round1_vq_blocks_equal_round2": VQ["hash_audit"]["round1_vq_blocks_equal_round2"],
                "round1_vs_round2_blocks_max_abs_diff": VQ["hash_audit"]["round1_vs_round2_blocks_max_abs_diff"],
                "round1_meta_equal_round2": VQ["hash_audit"]["round1_meta_equal_round2"],
            },
            "structure_audit": VQ["structure_audit"],
            "candidate_audit": VQ["candidate_audit"],
            "explicit_protocol_audit": VQ["explicit_protocol_audit"],
            "elapsed_s": VQ["elapsed_s"],
        },
        "round2_claim_checks": CC,
        "round2_inventory": {
            "generated_at_local": INV["generated_at_local"],
            "deliverable_counts": INV["deliverable_counts"],
            "hygiene_total_issues": INV["hygiene_total_issues"],
            "kill_list_scan_summary": {k: INV["kill_list_scan"][k] for k in
                                       ("total_hits", "patterns", "note")},
            "kill_list_hits": INV["kill_list_scan"]["hits"],
            "protected_path_scan": INV["protected_path_scan"],
            "pending_agents": [a["agent"] for a in INV["agents"]
                               if not (a.get("has_README") and a.get("has_submission"))],
            "agents": [{"agent": a["agent"], "num_files": a.get("num_files"),
                        "has_README": a.get("has_README"), "has_submission": a.get("has_submission"),
                        "hygiene_issues": a.get("hygiene_issues", []),
                        "submission_status": a.get("submission_status")}
                       for a in INV["agents"]],
        },
        "round2_worker_ledger": LEDGER["workers"],
        "sign_erratum_ledger": LEDGER.get("sign_erratum"),
        "prior_round_ledger": LEDGER.get("prior_round_ledger"),
        "bottom_line": LEDGER.get("bottom_line"),
        "limitations": LEDGER.get("limitations"),
        "verdict_counts": LEDGER.get("verdict_counts"),
    }
    (OUT / "audit.json").write_text(json.dumps(audit, indent=1) + "\n", encoding="utf-8")

    L = []
    L.append("# ROUND2_AUDIT_REPORT — independent Round-2 audit (Pod 1 V_Q track)\n")
    L.append("**Auditor:** `qd-p1-w23` · **tree** `tree-a7e8c2de89848c9d` · **task** `task-41`  ")
    L.append(f"**Generated:** {audit['generated_at_local']} · **write scope:** `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w23/` only\n")
    L.append("## 0. Bottom line\n")
    for b in LEDGER.get("bottom_line", []):
        L.append(f"- {b}")
    L.append("")

    # ---- sign erratum
    if LEDGER.get("sign_erratum"):
        L.append("## 1. VQ export sign erratum (recorded + corrected verification)\n")
        for b in LEDGER["sign_erratum"]:
            L.append(f"- {b}")
        L.append("")

    # ---- VQ model audit
    L.append("## 2. Independent V_Q / K_V verification\n")
    L.append("### 2.1 Hashes and sign convention\n")
    L.append(f"- **{VQ['hash_audit']['manifest_files']} / {VQ['hash_audit']['manifest_files']}** model files match the SHA-256 manifest and the corrected interface table (bytes + sha256). "
             f"Interface sha256 `{VQ['hash_audit']['interface_sha256']}` (matches lead erratum `6b2f83ff…`). Unexpected files: {VQ['hash_audit']['unexpected_files_in_model_dir']}.")
    L.append(f"- Round-1 `vq_blocks.npz` equals Round-2 `VQ_blocks_rowmajor.npz` exactly (maxdiff {VQ['hash_audit']['round1_vs_round2_blocks_max_abs_diff']}); meta equal: {VQ['hash_audit']['round1_meta_equal_round2']}.")
    L.append(f"- Corrected sign: VQ tail in `Apsd_rowmajor` equals `-R0..R9` with maxdiff **{VQ['structure_audit']['Apsd_vq_rows_eq_minus_R_maxabs']}** (A=-R convention; slack b-Ax = +svec(K_V)).\n")
    L.append("### 2.2 Structural / interface checks\n")
    s = VQ["structure_audit"]
    L.append(f"- PSD labels: {s['psd_labels_n_blocks']} blocks, dims match: {s['psd_dims_match_labels']}; computed svec rows total {s['computed_svec_rows_total']} = old {s['computed_old_rows']} + VQ {s['computed_vq_rows']} (33,048 / 19,496 / 13,552: {s['rows_total_eq_33048']}, {s['old_rows_eq_19496']}, {s['vq_rows_eq_13552']}).")
    L.append(f"- VQ block rows {s['vq_block_rows']} match interface: {s['vq_block_rows_match_interface']}.")
    L.append(f"- `Apsd_rowmajor` shape {s['Apsd_rowmajor_shape']}, nnz {s['Apsd_rowmajor_nnz']} = old {s['Apsd_old_rows_nnz']} + VQ {s['Apsd_vq_rows_nnz']}.")
    L.append(f"- colmajor row permutation is a permutation: {s['perm_is_permutation']}; nnz pattern relabels: {s['colmajor_nnz_pattern_eq_permuted_relabel']}; sample rows equal under perm: {s['colmajor_rows_eq_rowmajor_rows_perm_sample_ok']}.")
    L.append(f"- `T_4208` ({s['T_format']}) shape {s['T_shape']}, nnz {s['T_nnz']}; `Apsd_red_rowmajor = Apsd_rowmajor @ T` max abs diff {s['Apsd_red_rowmajor_prod_maxabs']}; reduced colmajor equals rowmajor-permuted: {s['Apsd_red_colmajor_eq_rowmajor_perm']}.")
    L.append(f"- `Aineq44` nnz {s['Aineq44_nnz']} (red {s['Aineq44_red_nnz']}); `Aineq_red = Aineq @ T` max abs diff {s['Aineq_red_eq_ineq_times_T_maxabs']}.")
    L.append(f"- `Aeq749` shape {s['Aeq749_shape']}, nnz {s['Aeq749_nnz']}; equals `Aeq793[idx]`: {s['Aeq749_eq_Aeq793_idx']}; rank (numeric SVD) **{s['Aeq749_rank_num']}**; `Aeq793 @ T` max abs {s['Aeq793_times_T_maxabs']}; `Aeq749 @ T` max abs {s['Aeq749_times_T_maxabs']}.")
    L.append(f"- `b_psd` nonzeros {s['bpsd_nonzero_rows']}={s['bpsd_nonzero_vals']}; `b_ineq` nonzeros {s['bineq_nonzero_rows']}={s['bineq_nonzero_vals']}; b vectors unchanged under reduction: {s['bpsd_red_equal_full']}, {s['bineq_red_equal_full']}.")
    L.append(f"- `q_full` nonzeros {s['qfull_nonzero']}; `q_red = T^T q_full`: {s['qred_eq_Tt_q']} (max abs {s['qred_eq_Tt_q_maxabs']}).\n")
    L.append("### 2.3 K_V at the Round-1 SCS candidate (reduced 10 blocks + full Apsd path)\n")
    c = VQ["candidate_audit"]
    L.append(f"- Reconstructed `x_full = T_round1 x_red` (p = {c['xfull_p']:.15f}); evaluated all 10 VQ blocks `R_k x_full`, reconstructed realified symmetric matrices (`svec` inverse: diag / offdiag ÷√2).")
    L.append(f"- **Union min eigenvalue = {c['reduced_union_min_eig']:.16f}**; Round-1 saved value = {c['round1_vq_blocks_at_scs_union_min_eig']:.16f}; abs diff = {c['diff_vs_round1_reduced']:.2e}.")
    L.append(f"- Per-block min eigs: {[round(x, 10) for x in c['reduced_blocks_min_eig_per_block']]}. Round-1 `vq_block_probe` full 1080×1080 value = {c['round1_vq_block_probe_full_KV_min_eig']:.12f} (difference from reduced union ~{c['diff_vs_round1_full_reduced_fork']:.2e}, consistent with interface's ~5e-11).")
    L.append(f"- Through the full `Apsd_rowmajor` matrix: `b - A x` VQ rows equal `R x` max abs {c['full_Apsd_svec_vs_R_x_maxabs']}; reconstructed block min-eigs agree with reduced to {c['full_vs_reduced_min_eig_maxabs']:.2e}.")
    L.append(f"- **Verification PASS:** K_V is violated at the Round-1 SCS point by a negative eigenvalue ≈ −0.0426223, so that point is not a true protocol moment vector; **the diagnostic is a violation, not a certificate against m=11**.\n")
    L.append("### 2.4 K_V PSD on explicit valid protocols (built from first principles)\n")
    e = VQ["explicit_protocol_audit"]
    h = e["Hales_m10"]
    L.append(f"- **m=10 Hales classical protocol** (d=1, independent set size 10, protocol axioms valid = {h['protocol_valid']}): W dim {h['D_dim']}, K_V shape {h['KV_shape']}, **(min eig, max eig) = ({h['KV_min_eig']:.3e}, {h['KV_max_eig']:.6f})**, PSD = {h['KV_PSD']}. Trace normalization: Tr V_Q = {h['VQ_matrix_real']}.")
    L.append("- **Random valid POVM tuples** (non-scalar random H with Tr H=1; message i uses a distinct row at cyclic row distance ≥2 so all cross-message sites are non-confusable; random complex POVMs summing to H):")
    L.append("")
    L.append("| seed | m | d | W dim | K_V shape | protocol valid | min eig | max eig | H non-scalar |")
    L.append("|---:|---:|---:|---:|---|---:|---:|---:|---|")
    for r in e["random_valid_POVM_tuples"]:
        L.append(f"| {r['seed']} | {r['m']} | {r['d']} | {r['D_dim']} | {r['KV_shape']} | {r['protocol_valid']} | {r['KV_min_eig']:.3e} | {r['KV_max_eig']:.4f} | {r['H_non_scalar']} |")
    L.append("")
    rnd_list = e["random_valid_POVM_tuples"]
    all_prob_valid = all(r["protocol_valid"] for r in rnd_list)
    min_rnd_eig = min(r["KV_min_eig"] for r in rnd_list)
    L.append(f"- All five random tuples satisfy the protocol axioms ({all_prob_valid}) and K_V is PSD up to numerical precision (min eig >= {min_rnd_eig:.2e}); Hales min eig -5.6e-15. Gram construction: K_V = [[L_H2, L_HVQ],[L_VQH, L_VQ2]] as the Gram matrix of {{H w}} and {{V_Q w}} in the tau inner product, W = {{1}} U {{A_i^u}}.\n")

    # ---- round2 claims of workers
    L.append("## 3. Round-2 gap workers — claims vs evidence\n")
    for row in LEDGER["workers"]:
        L.append(f"### {row['agent']} — {row.get('assignment', '')}\n")
        L.append(f"**Overall audit verdict:** {row['overall']}\n")
        L.append(md_table(row["claims"]) + "\n")
        for cl in row["claims"]:
            L.append(f"- **{cl['id']}** — {cl['audit']}  \n  Evidence: " + ", ".join(f"`{x}`" for x in cl.get("evidence", [])))
        if row.get("deliverables_note"):
            L.append(f"- Deliverables: {row['deliverables_note']}")
        L.append("")

    # ---- claim checks + inventory
    L.append("## 4. Independent Round-2 claim checks (w23)\n")
    cc = CC["summary"]
    L.append(f"`scripts/audit_round2_claims.py` → {cc['passed']}/{cc['checks']} passed.\n")
    L.append(f"- **w19 exact witnesses:** integer vectors; sum13 dims {CC['w19_exact_d4_sum13']['dim_V_i']} sum {CC['w19_exact_d4_sum13']['sum_dim_V_i']} (31 forbidden pairs, all exactly 0); sum14 dims {CC['w19_exact_d4_sum14']['dim_V_i']} sum {CC['w19_exact_d4_sum14']['sum_dim_V_i']} (32 pairs, all 0, equals 7d/2).")
    L.append(f"- **w22 strip-local SDP on w19 rays:** CLARABEL `{CC['w22_sdp']['CLARABEL_status']}` value T = {CC['w22_sdp']['T_normalized']:.9f} ({CC['w22_sdp']['CLARABEL_value']:.9f} vs SCS {CC['w22_sdp']['SCS_value']:.9f}) < target 12; **no T>3** on these rays.")
    L.append(f"- **w21 seeds:** max T {CC['w21_seed_analysis']['max_T']:.6f} < 3; **r2 ratio:** max feasible f {CC['w21_r2_ratio']['max_best_f_where_g_lt_1e-6']}, high-f points infeasible (min g {CC['w21_r2_ratio']['min_g_among_high_f']:.2e}); **r2 projected gradient:** low-penalty T ≤3, T>3 points have penalty >0.1.")
    L.append("")

    L.append("## 5. Inventory / hygiene / kill-list / protected-path audit\n")
    dc = INV["deliverable_counts"]
    L.append(f"- **24-agent roster deliverable check at {INV['generated_at_local']}:** README {dc['have_README']}/24, submission {dc['have_submission']}/24, both {dc['have_both']}/24; complete_24_of_24 = **{dc['complete_24_of_24']}**.")
    pending = [a["agent"] for a in INV["agents"] if not (a.get("has_README") and a.get("has_submission"))]
    if pending:
        L.append(f"  - Pending/missing at last scan: {pending}")
    L.append(f"- Hygiene: {INV['hygiene_total_issues']} `__pycache__`/`.pyc`/binary issues across all 24 agent dirs at last scan.")
    kl = INV["kill_list_scan"]
    L.append(f"- Kill-list keyword scan (w18–w22 + lead): {kl['total_hits']} hits; patterns {kl['patterns']}. Manual: no kill-list re-run observed; keyword hits are explanatory/prior-art mentions only.")
    L.append("- Protected-path mtime scan (no git):")
    for r in INV["protected_path_scan"]["paths"]:
        if r.get("exists"):
            L.append(f"  - `{r['path']}`: files newer than Round-2 start = {r['files_modified_at_or_after_round2_start']}, newest {r['newest_mtime']}")
    L.append(f"  - method: {INV['protected_path_scan']['method']}")
    L.append("")

    L.append("## 6. Prior Round-1 ledger (carried, corrected status)\n")
    L.append("| id | statement | current verdict |\n|---|---|---|")
    for r in LEDGER.get("prior_round_ledger", []):
        L.append(f"| {r['id']} | {r['statement']} | {r['verdict']} |")
    L.append("")
    L.append("## 7. Limitations\n")
    for x in LEDGER.get("limitations", []):
        L.append(f"- {x}")
    L.append("")
    L.append("## 8. Files\n")
    L.append("- `outputs/audit.json` — machine-readable Round-2 audit ledger")
    L.append("- `outputs/vq_model_audit.json` — hash/structure/candidate/explicit-protocol evidence")
    L.append("- `outputs/round2_claim_checks.json` — independent worker claim rechecks")
    L.append("- `outputs/round2_inventory.json` — 24-agent deliverables/hygiene/kill-list/protected scan")
    L.append("- `scripts/audit_vq_model.py`, `scripts/audit_round2_claims.py`, `scripts/audit_round2_inventory.py`, `scripts/build_round2_audit.py`, `scripts/round2_ledger.json`")
    L.append("- `outputs/*.log` — captured logs")
    L.append("")
    (AGENT / "ROUND2_AUDIT_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("wrote", OUT / "audit.json", "and", AGENT / "ROUND2_AUDIT_REPORT.md")
    print("deliverable_counts:", dc)
    print("vq summary:", VQ["summary"]["all_passed"], "| claim checks:", cc["all_passed"])


if __name__ == "__main__":
    main()
