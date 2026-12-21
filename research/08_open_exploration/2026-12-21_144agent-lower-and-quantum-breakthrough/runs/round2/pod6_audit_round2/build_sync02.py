#!/usr/bin/env python3
"""Assemble campaign-root SYNC_02.md/json from the Pod-6 Round-2 audit."""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[2]
OUT = HERE


def load(name):
    return json.loads((OUT / name).read_text())


def sha(path: Path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


p1 = load("audit_pod1_r2.json")
p2 = load("audit_pod2_r2.json")
p3 = load("audit_pod3_r2.json")
p4u = load("audit_pod4_upper_r2.json")
p4l = load("audit_pod4_lower_r2.json")
p5 = load("audit_pod5_r2.json")
prot = load("audit_protected_paths.json")
verifier_path = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"

pod2_fixtures_bad = [x for x in p2["fixtures"] if Path(x["path"]).name.startswith("bad_")]
pod2_fixtures_good = [x for x in p2["fixtures"] if not Path(x["path"]).name.startswith("bad_")]

gns = next(x for x in p4l["independent_ensemble_recomputations"] if x["file"].endswith("gns_r16_correct_candidate.npz"))
gns_gu = next(x for x in p4l["independent_ensemble_recomputations"] if x["file"].endswith("gns_r16/gns_r16_candidate.npz"))
best_polished = max(
    [x for x in p4l["independent_ensemble_recomputations"] if x["file"].endswith("polished_d6.npz")],
    key=lambda x: x["residual_metric"],
)

sync = {
    "sync": "SYNC_02",
    "campaign": "2026-12-21_144agent-lower-and-quantum-breakthrough",
    "tree": "tree-cf3b9aaf4be9b9c1",
    "tasks": ["lq-pod6", "lq-sync1", "lq-sync2"],
    "shared_task": "task-28",
    "hard_sync": 2,
    "round": 2,
    "generated_by": "lq-pod6",
    "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    "verifier": {
        "path": "checks/verify_lower_and_quantum.py",
        "version": "1.1.0",
        "sha256": sha(verifier_path),
        "selftest": "64/64 matched, exit 0",
        "audit_driver": "runs/round2/pod6_audit_round2/audit_round2.py",
    },
    "executive": {
        "final_corridor": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954",
        "certified_baseline": "3.2588407547461085",
        "upper_bound": "3.3176672073940954",
        "corridor_movement_round2": False,
        "corridor_movement_campaign": False,
        "baseline_beating_new_records_round2": 0,
        "baseline_beating_records_total_campaign": 0,
        "definite_baseline_beating_survivors": [],
        "verified_new_intermediate_records_round2": [],
        "retained_round1_intermediate_records": [
            {"d": 6, "M": 1119, "sha256": "53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e", "note": "intermediate only; below M>=1198 threshold"},
            {"d": 6, "M": 1120, "sha256": "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7", "note": "new intermediate over seed 1118; below M>=1198 threshold"},
        ],
        "accepted_round2_candidate_witnesses": {
            "pod1_official": p1["official_ok"],
            "pod2_official": p2["official_candidates_ok"],
            "pod3_official": sum(1 for x in p3["results"] if x["ok"]),
            "total_exact_verified": p1["official_ok"] + p2["official_candidates_ok"] + sum(1 for x in p3["results"] if x["ok"]),
            "note": "All are baseline/alias copies or sub-baseline controls. None is a new record or baseline-beating survivor.",
        },
        "alpha_star_c7_sq": "{10,11}",
        "quantum_bracket": "10 <= alpha*(C7^2) <= 11 (UNCHANGED)",
        "quantum_decisions_round2": 0,
        "lean_strict_accepted": p5["strict_verified_accepted"],
        "lean_declarations_verified": p5["replay_declarations_total"],
        "lean_axiom_union": p5["axiom_union"],
    },
    "pods": {
        "pod1_d6_push": {
            "headcount": 24,
            "official_round2_witnesses": p1["official_count"],
            "official_ok": p1["official_ok"],
            "extra_recognized_objects": {
                "valid_witnesses": [x["path"] for x in p1["other_recognized_discrete_objects"] if x["ok"]],
                "verifier_output_jsons_not_witnesses": [x["path"] for x in p1["other_recognized_discrete_objects"] if not x["ok"]],
            },
            "best_d6_M": 1120,
            "best_d5_M": 367,
            "d6_target_M": 1198,
            "d5_target_M": 368,
            "baseline_beating": 0,
            "verdict": "PASS (honest negative): 3 official Round-2 witnesses are baseline/alias copies (d5 M367; d6 M1120 ×2), all exact-verified; START and w12 baseline copies verified; no M>1120, no d5 M368. Extensive local exact/negative evidence only; not global optimality. No corridor move.",
        },
        "pod2_d5_push": {
            "headcount": 24,
            "ledger_entries": p2["ledger_entries"],
            "official_candidates": p2["official_candidates"],
            "official_candidates_ok": p2["official_candidates_ok"],
            "fixture_or_control_files": p2["fixture_or_control_files"],
            "negative_fixtures": len(pod2_fixtures_bad),
            "negative_fixtures_rejected": sum(1 for x in pod2_fixtures_bad if not x["ok"]),
            "positive_fixture_controls_ok": sum(1 for x in pod2_fixtures_good if x["ok"]),
            "fixture_expectation_mismatches": len(p2["fixture_expectation_mismatches"]),
            "max_candidate_M": p2["max_candidate_M"],
            "target_M": 368,
            "baseline_beating": 0,
            "verdict": "PASS (honest negative): 19/19 official Round-2 candidates exact-verified, all M=367 or M=343 (max M=367 <368); 15 fixture/control files match expectations. No M=368; no baseline beat; quotient/local obstructions not global optimality. Torus route remained closed.",
        },
        "pod3_d6_support": {
            "headcount": 24,
            "explicit_discrete_witness_files": len(p3["results"]),
            "all_ok": p3["all_ok"],
            "max_M": p3["max_M"],
            "target_M": 1198,
            "baseline_beating": 0,
            "candidates_above_1120_reported": p3.get("report_candidates_above_1120"),
            "baseline_beating_reported": p3.get("report_baseline_beating_candidates"),
            "verified_witnesses": [{"path": x["path"], "M": x["M"], "d": x["d"], "ok": x["ok"]} for x in p3["results"]],
            "verdict": "PASS (honest negative): 6/6 explicit d6 witnesses verified; M=1120 baseline copies, M=1119 base copy, and M=1078 structured quotient; max M=1120, 0 above 1120, 0 baseline beats. Negative subproblem/local-search evidence only; not global optimality.",
        },
        "pod4_upper_round2": {
            "headcount": 12,
            "attempted_official_npa_manifests": p4u["official_attempted_claim_count"],
            "accepted_npa_certificates": p4u["accepted_certificates"],
            "selftest_fixture_manifests": p4u["selftest_fixture_manifests"],
            "schema_checklist_objects_not_manifests": len(p4u["schema_checklist_objects_not_manifests"]),
            "attempted_results": [{"path": x["path"], "id": x["id"], "ok": x["ok"], "accepted": x["accepted"], "failed_checks": x["failed_checks"]} for x in p4u["official_attempted_npa_degree4_claim_manifests"]],
            "degree4_clarabel_certificate": None,
            "exact_interval_dual_certificate": None,
            "gap_lemma_proved": False,
            "overclaim": False,
            "verdict": "PASS (honest negative): 0 accepted npa_degree4 certificates. The single attempted official manifest (w02 mode-X m11, MaxTime/non-PSD) is rejected; 3 selftest fixtures rejected; 1 schema checklist is not a manifest. Full K CLARABEL runs MaxTime/1 iter; modes X/E NumericalError/non-PSD. No Gap proof. max p vs alpha* semantics caveat recorded; no overclaim, no SCS-only claim.",
        },
        "pod4_lower_round2": {
            "headcount": 12,
            "povm_code_manifests": p4l["povm_code_manifests"],
            "m10_controls_ok": p4l["povm_manifests_ok_controls"],
            "accepted_m11_codes": p4l["accepted_m11_codes"],
            "m11_claim_manifests": p4l["m11_claim_manifests"],
            "control_results": [{"path": x["path"], "id": x["id"], "ok": x["ok"], "accepted": x["accepted"], "m": x.get("m"), "claim_type": x.get("claim_type")} for x in p4l["manifest_results"]],
            "independently_recomputed_strongest_arrays": [
                {"file": x["file"], "residual_metric": x.get("residual_metric"), "cross_product_fro_max": x.get("cross_product_fro_max"),
                 "min_eig_beta": x.get("min_eig_beta"), "min_eig_rho": x.get("min_eig_rho"),
                 "feasible_numeric_1e-12": x.get("feasible_numeric_1e-12")}
                for x in p4l["independent_ensemble_recomputations"]
            ],
            "best_polished_d6_residual": best_polished["residual_metric"],
            "best_polished_d6_min_eig_beta": best_polished["min_eig_beta"],
            "corrected_gns_Gc": {
                "residual_metric": gns["residual_metric"],
                "cross_product_fro_max": gns["cross_product_fro_max"],
                "min_eig_beta": gns["min_eig_beta"],
                "min_eig_rho": gns["min_eig_rho"],
                "sum_residual_fro": gns["sum_residual_fro"],
                "max_dev_beta_from_global_mean": gns["max_dev_beta_from_global_mean"],
                "feasible_numeric_1e-12": gns["feasible_numeric_1e-12"],
                "verdict": "Corrected conjugation Gc is PSD near-ensemble with residual 3.263580081073688e-5 (verified independently, matches report); site-dependent (deviation 1.536e-3), non-code, not polished.",
            },
            "upper_w08_Gu_variant": {
                "residual_metric": gns_gu["residual_metric"],
                "max_dev_beta_from_global_mean": gns_gu["max_dev_beta_from_global_mean"],
                "verdict": "Gu is site/message-constant (deviation 1.80e-17) and residual 2.290778307956164e-5; also a PSD near-ensemble, not a code.",
            },
            "witness_threshold": 1e-12,
            "float_only_code_claim": False,
            "verdict": "PASS (honest negative): 1 m=10 control manifest ok=true accepted=false; 0 accepted m=11 codes, 0 m=11 claim manifests. Independent recomputation confirms best polished d6 residual ~2.5093e-6 and corrected GNS Gc ~3.2636e-5, both >>1e-12. No code/certificate; bracket unchanged.",
        },
        "pod5_lean_round2": {
            "headcount": 24,
            "manifests_checked": 24,
            "strict_accepted": p5["strict_verified_accepted"],
            "strict_failed": p5["strict_failed"],
            "accepted_as_certificate": p5["accepted_as_certificate"],
            "replay_declarations_total": p5["replay_declarations_total"],
            "axiom_union": p5["axiom_union"],
            "all_axioms_allowed": p5["all_axioms_allowed"],
            "forbidden_static_hits_primary": p5["forbidden_static_hits_primary"],
            "eval_lines_primary": p5["eval_lines_primary"],
            "non_init_imports": p5["non_init_imports"],
            "w23_single_prime_present": p5["w23_single_prime_present"],
            "w23_double_prime_present": p5["w23_double_prime_present"],
            "w18_SeedD5_declarations": p5["w18_SeedD5_declarations"],
            "w18_full_367_claimed": p5["w18_full_367_claimed"],
            "master_theorem_declarations": p5["master_theorem_declarations"],
            "small_discrete_witnesses": p5["small_discrete_witnesses"],
            "d6_lean_certificate_claimed": False,
            "verdict": "PASS (cleanup verified): **24/24 strict v1.1.0 manifests accepted with pinned --rerun-lean**, 391 declarations, axiom union subset of allowed; 0 forbidden static hits; 0 #eval lines in primary modules; 0 non-Init imports; w23 single-prime fixed; master torus blow-up retained. d6 M1119/M1120 Lean certificates were NOT completed and are NOT claimed; w18 full 367 decide not claimed.",
        },
        "pod6_audit_round2": {
            "headcount": 1,
            "verifier": "checks/verify_lower_and_quantum.py v1.1.0 sha256 " + sha(verifier_path),
            "selftest": "64/64",
            "audit_artifacts": "runs/round2/pod6_audit_round2/",
            "note": "Final independent audit complete; SYNC_02 written; task-28 marked completed after delivery.",
        },
    },
    "definite_survivors": [],
    "failed_or_blocked_items": [
        "No baseline-beating discrete/torus witness in Round 2 or the whole campaign: d6 best remains M=1120 (78 short of M>=1198); d5 best remains M=367 (1 short of M=368); no new intermediate >M=1120.",
        "Pod1/Pod2/Pod3 Round-2 negatives are finite-neighborhood, algebraic/local, or bounded stochastic evidence; none is a global optimality proof of alpha(C7^5)=367 or alpha(C7^6)=1120. Host load/time-limited searches and wrap-up cut several planned runs; Pod2 k=2 quotient alpha=8, K=3/K=4 MILPs and Pod3 larger bands/fibers remain open.",
        "Pod4 upper: no CLARABEL degree-4 certificate. Full K-lift CLARABEL MaxTime/1 iteration with non-PSD garbage; modes X/E NumericalError/non-PSD; no exact/interval dual. Structural SDP issues: explicit-zero bloat, 552 missing zero rows, 23 redundant inequalities, and natural NPA objective max p is not alpha* (needs exact infeasibility/Farkas or D<=0 mapping). Gap strip inequality and general projection-rank d>=4 remain open.",
        "Pod4 lower: no m=11 code; best polished residual ~2.5093e-6 and corrected GNS Gc ~3.2636e-5, far above 1e-12; Gc not polished and nonstationary; no exact algebraic lift. Only m=10 control manifest; bracket remains {10,11}.",
        "Pod5: d6 M1119/M1120 Lean certificate was NOT completed in Round 2 (declared blocker: kernel decide cost ~18 min naive; bucket-checker design prepared only); no Lean theorem claimed. w18 full 367-point decide remains unproved (only 100-point subset theorem).",
        "Protected/old-tournament paths: Pod6 touched 0 protected paths and 0 old-tournament paths; protected targets have 0 mtime-newer files. Old tournament has 687 mtime-newer files from concurrent external Antigravity activity, not from Pod6/this campaign. Root must verify the staged git diff before commit (Pod6 ran no git commands).",
    ],
    "lean_cleanup_verified": {
        "strict_v1_1_0_rerun_le_lean_accepted": "24/24",
        "declarations": 391,
        "axiom_union": ["Classical.choice", "Quot.sound", "propext"],
        "forbidden_static_hits": 0,
        "eval_lines_in_primaries": 0,
        "non_init_imports": 0,
        "w23_single_prime_fixed": True,
        "master_torus_blowup_retained": True,
        "d6_M1119_M1120_lean_certificate": "NOT COMPLETED / NOT CLAIMED",
    },
    "protected_paths_audit": {
        "pod6_wrote_protected_or_old_paths": [],
        "pod6_count": 0,
        "protected_targets_mtime_newer_files": 0,
        "old_tournament_mtime_newer_files_external": prot.get("old_tournament_mtime_newer_count", 0),
        "method": prot["method"],
        "interpretation": prot["interpretation"],
        "git_commands_run_by_pod6": False,
        "root_action": "Root only: verify final staged diff contains zero protected paths and zero old-tournament paths, then commit.",
    },
    "artifacts": {
        "audit_dir": "runs/round2/pod6_audit_round2/",
        "files": [
            "audit_round2.py", "audit_pod1_r2.json", "audit_pod2_r2.json", "audit_pod3_r2.json",
            "audit_pod4_upper_r2.json", "audit_pod4_lower_r2.json",
            "pod5_lean_manifests_rerun.json", "audit_pod5_r2.json", "audit_protected_paths.json",
            "build_sync02.py",
        ],
    },
}

(CAMPAIGN / "SYNC_02.json").write_text(json.dumps(sync, indent=2, sort_keys=True) + "\n", encoding="utf-8")

L = []
L.append("# SYNC_02 — Round-2 final independent audit (Pod 6)\n")
L.append(f"- Campaign: `2026-12-21_144agent-lower-and-quantum-breakthrough`; tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod6`, `lq-sync1`, `lq-sync2`; shared task `task-28`.")
L.append(f"- Generated by `lq-pod6` at {sync['generated_utc']}. Verifier: `checks/verify_lower_and_quantum.py` v1.1.0 sha256 `{sha(verifier_path)}`; selftest **64/64**.")
L.append("- Round-2 Pods 1–5 artifacts audited read-only; Pod6 wrote only its allowed files and campaign-root `SYNC_02.md/json`. No git commands were run by Pod6.\n")
L.append("## Executive final verdict\n")
L.append("- **Final corridor UNCHANGED:** `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`. **No corridor movement in Round 2 or the campaign.**")
L.append("- **Baseline-beating new records Round 2: 0. Baseline-beating survivors (definite): NONE.**")
L.append("- **No new intermediate record above d6 M=1120.** Retained Round-1 intermediate records only: d6 M=1119/M=1120 (both exact-verified, both below baseline threshold M>=1198).")
L.append("- **Round-2 accepted official candidate witnesses:** Pod1 3/3, Pod2 19/19, Pod3 6/6 = **28/28 exact-verified**, all baseline/alias copies or sub-baseline controls; none is a new record and none beats the baseline.")
L.append("- **Quantum unchanged:** `10 <= alpha*(C7^2) <= 11`, `{10,11}` open. Pod4 upper: 0 accepted npa_degree4 certificates; Pod4 lower: 0 m=11 codes/manifests; corrected GNS Gc residual 3.2636e-5 is a PSD near-ensemble, NOT a code.")
L.append("- **Pod5 Lean cleanup verified: 24/24 strict v1.1.0 manifests accepted with pinned `--rerun-lean`**, 391 declarations, axiom union `{Classical.choice, Quot.sound, propext}`, 0 forbidden static hits, 0 #eval lines in primaries, 0 non-Init imports; w23 typo fixed; master torus blow-up retained; d6 M1119/M1120 Lean certificates NOT completed and NOT claimed.\n")
L.append("## Pod 1 — d6 push (24/24)\n")
L.append("- Official Round-2 witnesses (3): `w03` d5 M367 baseline copy, `w17` d6 M1120 baseline re-verification, `w18` d6 M1120 alias; **all 3 exact-verified by both methods**. START and w12 baseline copy also verified; two verifier-output JSONs are mis-tagged `kind=discrete_z7` and are not witnesses.")
L.append("- **Best M: d6 1120, d5 367.** No M>1120, no d5 M368, **0 baseline beats**. Extensive exact local negatives (all blocker/star/fiber/slice/signature pools, LNS/tabu/SA/PT bounded runs) are local/bounded only, not global optimality proofs. **PASS — honest negative.**\n")
L.append("## Pod 2 — d5 push (24/24)\n")
L.append(f"- Ledger 34 entries: **19/19 official candidate witnesses verified** (all M=367 or M=343; max M=367); 15 fixture/control files: 14 negative fixtures rejected, 1 positive control accepted; 0 expectation mismatches. **0 M=368, 0 baseline beats.**")
L.append("- Exhaustive k=2/k=3 quotient enumeration, exact local obstructions, MILP/LP negative searches below M=368; all local/bounded, not global optimality. No binaries remain (reported deleted). **PASS — honest negative.**\n")
L.append("## Pod 3 — d6 support (24/24)\n")
L.append("- **6/6 explicit d6 witnesses verified**: M=1120 baseline copies (4 files), M=1119 base copy (1), M=1078 structured order-49 quotient (1). **Max M=1120, 0 above 1120, 0 baseline beats.** Negative exact subproblem/local-search evidence only; not global optimality. **PASS — honest negative.**\n")
L.append("## Pod 4 upper (12/12)\n")
L.append(f"- **1 attempted official `npa_degree4` manifest** (w11 reconstructed w02 mode-X m11 receipt) — **rejected** by shared verifier (`solver.status_decisive`, `objectives.primal_dual_agreement`, `residuals.bounded`, `psd.min_eigenvalues_bounded` fail). **0 accepted certificates.** 3 selftest fixtures rejected; 1 schema checklist JSON is not a manifest.")
L.append("- Full K-lift (4,957 vars, 22 blocks) built/exported, but CLARABEL full-K runs `MaxTime` after 1 iter with non-PSD garbage; modes X/E `NumericalError`/non-PSD; no exact/interval dual. No Gap Lemma strip proof (`Tr V_P <=3`, `S_a>=1` open; only commuting/uniform-H cases and d<=3 projection rank proved). Semantic caution: natural NPA objective max `p` is not `alpha*`; exclusion needs Farkas/infeasibility or D<=0 mapping. **No overclaim, no SCS-only claim. PASS — honest negative.**\n")
L.append("## Pod 4 lower (12/12)\n")
L.append("- **1 official `povm_code` manifest = m=10 control, ok=true, accepted=false, status checked_noncertificate.** **0 accepted m=11 codes; 0 m=11 claim manifests.**")
L.append(f"- Independent recomputation of strongest arrays: best polished d6 residual **{best_polished['residual_metric']:.12g}** (min eig beta {best_polished['min_eig_beta']:.3e}); corrected GNS **Gc** residual **{gns['residual_metric']:.12g}**, min eig beta {gns['min_eig_beta']:.3e}, min eig rho {gns['min_eig_rho']:.6g}, sum residual {gns['sum_residual_fro']:.3e}, site-variation {gns['max_dev_beta_from_global_mean']:.3e} (genuinely site-dependent, not constant), **not a code** (>>1e-12), not polished. Gu variant constant (deviation {gns_gu['max_dev_beta_from_global_mean']:.3e}) with residual {gns_gu['residual_metric']:.12g}; also not a code.")
L.append("- No float-only code claim; no exact algebraic lift; bracket `{10,11}` unchanged. **PASS — honest negative.**\n")
L.append("## Pod 5 Lean (24/24)\n")
L.append("- **24/24 strict v1.1.0 manifests accepted by fresh pinned `--rerun-lean` audit**, **391 declarations**, axiom union `{Classical.choice, Quot.sound, propext}` ⊆ allowed; imports Init-only; **0 forbidden static hits; 0 `#eval` lines in primary modules**.")
L.append("- w23 manifest fixed: `Pod5.p5FloorLemma_indep'` single-prime present, double-prime absent. Master torus blow-up theorem declarations present in lead, w11, w20 with allowed axioms. w18 only 100-point subset `p5SeedD5Sub_packing`; full 367-point decide NOT claimed. Small witnesses d1 M3, d2 M7/M10, d3 M33 exact-verified.")
L.append("- **d6 M1119/M1120 Lean certificate NOT completed — NOT claimed.** `witness_d6/STATUS.md` records the honest blocker (kernel decide cost / wrap-up); only Round-1 Python exact verification remains. **PASS — cleanup verified; formalization blocker honest.**\n")
L.append("## Definite survivors\n")
L.append("- **NONE baseline-beating.** No new record or corridor move; no quantum decision. No inflated claims.\n")
L.append("## Remaining blockers / honest limitations\n")
for it in sync["failed_or_blocked_items"]:
    L.append("- " + it)
L.append("\n## Protected / old-tournament path audit\n")
L.append("- **Pod 6 wrote 0 protected and 0 old-tournament paths.** Filesystem mtime scan: **0** files newer than campaign creation under the five protected targets (`ShannonC7`, `papers`, `RESULTS.md`, `research/02_discovery_stages`, `research/05_exact_theta_stages`).")
L.append(f"- Old `2026-12-20_..._144agent-global-tournament` path has **{prot.get('old_tournament_mtime_newer_count', 0)}** mtime-newer files from concurrent external Antigravity activity (explicitly out of scope/running concurrently); these are not written by Pod6 or this campaign's pods. Root must confirm the staged git diff contains zero protected paths and zero old-tournament paths before commit.")
L.append("- Pod6 ran no git commands (teammates prohibited from git).\n")
L.append("## Final status\n")
L.append("- `SYNC_02.md` and `SYNC_02.json` delivered; shared task `task-28` marked completed after delivery. Root may proceed to final staged-diff/protected-path audit and commit.")
(CAMPAIGN / "SYNC_02.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("wrote", CAMPAIGN / "SYNC_02.md", CAMPAIGN / "SYNC_02.json")
