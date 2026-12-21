#!/usr/bin/env python3
"""Assemble campaign-root SYNC_01.md/json from the Pod-6 independent audit."""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
OUT = HERE


def load(name):
    return json.loads((OUT / name).read_text())


def sha(path: Path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


p1 = load("audit_pod1.json")
p2 = load("audit_pod2.json")
p3 = load("audit_pod3.json")
p4 = load("audit_pod4.json")
p5 = load("audit_pod5.json")
lemma = load("audit_lemma.json")
verifier_path = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"

# corrected summaries (bound key differs between discrete and half-grid torus certs)
p3_groups = p3["unique_group_results"]
p3_beats = 0
for x in p3_groups:
    b = x.get("bound") or {}
    if b.get("beats_certified_baseline") or b.get("beats_baseline_exact"):
        p3_beats += 1

p2_explicit = p2["explicit"]
p2_beats = 0
for x in p2_explicit:
    b = x.get("bound") or {}
    if b.get("beats_certified_baseline") or b.get("beats_baseline_exact"):
        p2_beats += 1

new_records = [
    {
        "d": x["d"], "M": x["M"], "witness_id": x["id"], "path": x["path"],
        "sha256": x["sha256"], "verified_both_methods": bool(x["ok"] and not x["failed_checks"]),
        "beats_certified_baseline": False,
        "exact_bound_certificate": x["bound"],
        "label": "new intermediate d=6 integer record; NOT a certified-baseline improvement",
    }
    for x in p1["official_new_intermediate_candidates"]
]

sync = {
    "sync": "SYNC_01",
    "campaign": "2026-12-21_144agent-lower-and-quantum-breakthrough",
    "tree": "tree-cf3b9aaf4be9b9c1",
    "tasks": ["lq-pod6", "lq-sync1", "lq-sync2"],
    "shared_task": "task-28",
    "hard_sync": 1,
    "generated_by": "lq-pod6",
    "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    "verifier": {
        "path": "checks/verify_lower_and_quantum.py",
        "version": "1.1.0",
        "sha256": sha(verifier_path),
        "selftest": "64/64 matched, exit 0",
        "audit_driver": "runs/round1/pod6_verifier/audit/sync01/audit_sync01.py",
    },
    "executive": {
        "certified_baseline": "3.2588407547461085",
        "certified_corridor_before": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954",
        "certified_corridor_after": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 (UNCHANGED)",
        "corridor_movement": False,
        "baseline_beating_new_records": 0,
        "accepted_official_candidates": 2,
        "accepted_official_candidates_scope": "Both are new intermediate d=6 discrete witnesses (M=1119 and M=1120), verified 0-conflict by both exact methods; both are strictly below the certified-baseline threshold M>=1198. No baseline-beating candidate was accepted. Baseline copies, bad controls, selftest fixtures, compact generators and the retracted w06 false positive are NOT counted.",
        "accepted_official_candidate_details": new_records,
        "verified_new_intermediate_records": new_records,
        "verified_lean_modules_kernel_clean": p5["kernel_clean_modules_after_metadata_review"],
        "strict_lean_manifest_gate_accepted": p5["strict_verifier_accepted"],
        "quantum_decision": None,
        "quantum_bracket": "10 <= alpha*(C7^2) <= 11 (UNCHANGED)",
        "alpha_star_c7_sq": "{10,11}",
    },
    "pods": {
        "pod1_lower_records": {
            "headcount": "24/24 (ROSTER verified)",
            "scan_summary": p1["scan_summary"],
            "recognized_kind_objects_in_scan": p1["recognized_objects"],
            "official_candidates": p1["official_candidate_count"],
            "accepted_official_candidates": p1["accepted_official_candidates"],
            "baseline_beating": 0,
            "new_intermediate_records": new_records,
            "baseline_or_control_verified": [
                {"id": x["id"], "d": x["d"], "M": x["M"], "path": x["path"], "sha256": x["sha256"]}
                for x in p1["baseline_or_control_verified"]
            ],
            "rejected_objects": p1["rejected_objects"],
            "d6_1120_relative_to_repo": p1["d6_1120_relative_to_repo"],
            "verdict": "PASS as intermediate records only; NO corridor move. w06 r=1 M=1119 false positive retracted, not counted; unverified 1127 claim absent/unsubstantiated and not counted.",
        },
        "pod2_torus_highd": {
            "headcount": "24/24",
            "ledger_entries": p2["ledger_entries"],
            "explicit_audited": p2["explicit_audited"],
            "explicit_ok": p2["explicit_ok"],
            "explicit_failed": p2["explicit_failed"],
            "torus_explicit_audited": p2["torus_explicit_audited"],
            "torus_explicit_ok": p2["torus_explicit_ok"],
            "discrete_explicit_audited": p2["discrete_explicit_audited"],
            "discrete_explicit_ok": p2["discrete_explicit_ok"],
            "compact_or_unverified_ledger_entries": len(p2["compact_or_unverified_ledger_entries"]),
            "compact_entry_list": p2["compact_or_unverified_ledger_entries"],
            "baseline_beating": p2_beats,
            "best_M_per_d": p2["best_M_per_d"],
            "rounding_lemma": {
                "statement": lemma["statement"],
                "verdict": "PROVED (written proof independently checked; exact rational grid sanity check 0 violations)",
                "exact_grid_cases": lemma["exact_rational_grid_check"]["cases"],
                "exact_grid_violations": [
                    lemma["exact_rational_grid_check"]["violations_floor_X_plus_half"],
                    lemma["exact_rational_grid_check"]["violations_floor_X"],
                ],
                "pair_cases": lemma["exact_rational_grid_check"]["pair_cases_with_delta_ge_2"],
                "pair_violations": lemma["exact_rational_grid_check"]["pair_violations"],
                "consequence": "M_torus(d)=alpha(C7^strong d) for every d; continuous-torus route has no finite-d advantage over discrete codes. Rational-subgroup lattice packings strictly weaker (d3 lattice 31 < alpha 33; d4 lattice 105 < seed 108).",
            },
            "note_d11_explicit": "d=11 discrete M=235298 is an oversized explicit witness not re-run by Pod6; exact integer comparison shows below baseline; not a new record.",
            "verdict": "PASS: 40/40 explicit ledger witnesses (38 torus + 2 discrete) independently verified; 0 new baseline-beating records. Structural rounding lemma verified correct.",
        },
        "pod3_blowup": {
            "headcount": "24/24",
            "unique_positive_explicit_witness_groups": p3["unique_positive_explicit_witness_groups"],
            "unique_groups_ok": p3["unique_groups_ok"],
            "unique_groups_failed": p3["unique_groups_failed"],
            "torus_unique_groups": p3["torus_unique_groups"],
            "torus_unique_groups_ok": p3["torus_unique_groups_ok"],
            "discrete_unique_groups": p3["discrete_unique_groups"],
            "discrete_unique_groups_ok": p3["discrete_unique_groups_ok"],
            "explicit_positive_files_in_groups": p3["explicit_witness_files_positive"],
            "negative_fixture_files": p3["negative_fixture_files"],
            "negative_fixtures_rejected": p3["negative_fixtures_rejected"],
            "negative_fixture_note": "28/29 w04 negative fixtures rejected as invalid. The one accepted file (negative/discrete_wrong_kind.json) is a mathematically valid continuous_torus M=1 witness (kind continuous_torus, point [0]); it is only a kind-mismatch fixture for Pod3's discrete parser, not a false accept and not a record.",
            "baseline_beating_among_materialized": p3_beats,
            "materialized_groups_bound_checked": sum(1 for x in p3_groups if x.get("bound")),
            "best_materialized_by_root": p3["best_materialized_by_root"][:8],
            "compact_or_nonmaterialized_generator_objects": p3["compact_or_nonmaterialized_generator_objects"],
            "compact_bound_checked": p3["compact_bound_checked"],
            "compact_objects_above_baseline": p3["compact_objects_above_baseline"],
            "best_saved_materialized": {"d": 10, "M": 134705, "root_float": 3.2579046656150563, "beats_baseline": False},
            "d500_compact_roots": {
                "BPZ_w08": {"root": 3.2588279859200070, "relation": "below baseline by ~1.2769e-5", "bound_below_exact": True},
                "Tandon_w09": {"root": 3.2588326203532663, "relation": "below baseline by ~8.1344e-6", "bound_below_exact": True},
            },
            "torus_discrete_equivalence": "Valid: floor(2x) also maps torus cyclic L_inf>=1 to Z7 cyclic distance>=2 (difference in {2,3,4}); checked exactly in audit_lemma.json; half-grid torus witnesses reduced exactly to discrete codes and verified.",
            "verdict": "PASS: all materialized positive witnesses (63 unique content groups; 91 files) verified 0-conflict by two exact methods; all 119 non-materialized/compact objects exact-bound-checked below baseline; 0 baseline-beating records.",
        },
        "pod4_upper": {
            "headcount": "12/12",
            "official_npa_degree4_manifests": p4["upper"]["official_npa_degree4_manifests"],
            "selftest_fixture_npa_manifests": p4["upper"]["selftest_fixture_npa_degree4_manifests"],
            "selftest_fixture_scan_summary": p4["upper"]["selftest_scan_summary"],
            "degree4_clarabel_certificate": None,
            "gap_lemma_status": "W1/W2 open; no proof of sum_Q d(Q)>=9; only local L3/L4 lemmas and strip reduction",
            "overclaim": False,
            "verdict": "PASS (honest negative): no official CLARABEL degree-4 exclusion, no Gap Lemma, alpha*(C7^2)<=10 NOT proved; only 3 synthetic selftest fixtures exist and none is accepted; no overclaim.",
        },
        "pod4_lower": {
            "headcount": "12/12",
            "official_povm_code_manifests": p4["lower"]["official_povm_code_manifests"],
            "manifest_ok_controls": p4["lower"]["manifest_ok_controls"],
            "accepted_m11_codes": p4["lower"]["accepted_m11_codes"],
            "m11_claim_manifests": p4["lower"]["m11_claim_manifests"],
            "controls": [{"id": x["id"], "ok": x["ok"], "accepted": x["accepted"], "status": "checked_noncertificate", "m": x.get("manifest_m"), "claim_type": x.get("claim_type")} for x in p4["lower"]["results"]],
            "best_reported_residual": 4.86169659627599e-05,
            "witness_threshold": 1e-12,
            "float_only_code_claim": False,
            "verdict": "PASS (honest negative): only five m=10 calibration/control manifests, all ok=true accepted=false; 0 m=11 codes; no float-only code claim; alpha*(C7^2) in {10,11}.",
        },
        "pod5_lean": {
            "headcount": "24/24",
            "manifests_checked": p5["manifests_checked"],
            "strict_verifier_accepted": p5["strict_verifier_accepted"],
            "strict_verifier_failed": p5["strict_verifier_failed"],
            "kernel_clean_modules_after_metadata_review": p5["kernel_clean_modules_after_metadata_review"],
            "actual_kernel_declarations_with_allowed_axioms": 391,
            "axiom_union": ["Classical.choice", "Quot.sound", "propext"],
            "campaign_forbidden_static_hits": {"sorry": 0, "admit": 0, "axiom": 0, "native_decide": 0},
            "eval_receipt_modules": p5["eval_receipt_modules"],
            "metadata_findings": p5["metadata_findings"],
            "master_theorem_declarations": p5["master_theorem_declarations"],
            "w18_seed_d5": p5["w18_seed_d5"],
            "verdict": "KERNEL-CLEAN 24/24 modules: pinned Lean 4.32.2 replay succeeds with allowed axioms, no forbidden campaign tokens. Strict v1.1.0 manifest gate accepts 19/24; 5 non-soundness findings: 4 modules contain #eval diagnostic receipts (w12,w14,w15,w18) flagged by expanded policy (not proofs; replay clean), and w23 manifest lists Pod5.p5FloorLemma_indep'' instead of actual Pod5.p5FloorLemma_indep' (corrected in-memory replay passes; Pod5 files not modified).",
        },
        "pod6_verifier": {
            "verifier": "checks/verify_lower_and_quantum.py v1.1.0 sha256 " + sha(verifier_path),
            "selftest": "64/64",
            "pre_sync_cross_checks": {
                "w06_adversarial_suite": "98/98",
                "w23_discrete_io_probe": "110/110 zero flags",
                "w23_quantum_lean_probe": "57/57 zero flags",
                "w16_lean_fixtures": "10/10",
            },
            "own_status": "Round-1 audit complete; SYNC_01 written. No new lower-bound or quantum decision claimed.",
        },
    },
    "failed_or_blocked_items": [
        "No baseline-beating discrete or torus record in any pod: certified lower bound unchanged at 3.2588407547461085.",
        "Pod1 d6 best M=1120 < threshold M>=1198; d5 368 not found; d7 M>=3904/d8 M>=12721 not reached; long search tracks truncated by restart; negative searches are not optimality proofs.",
        "Pod2 d11 explicit M=235298 not re-run by Pod6 (oversized; below baseline by exact arithmetic); 8 compressed/coset ledger entries not full point lists (5 with exact M/d all below baseline; 3 helper H certificates have no M claim). Torus route structurally closed by rounding lemma.",
        "Pod3 compact d500 BPZ/Tandon reconstructions remain below baseline by ~1.28e-5 / ~8.13e-6; no lift of sub-baseline factors can beat baseline; negative fixtures kind-mismatch note above.",
        "Pod4 upper: no degree-4 CLARABEL certificate, no official npa_degree4 manifest, no Gap Lemma/strip inequality; m=3 clique lift attempt killed earlier; 3 selftest fixtures only. Pod4 lower: no m=11 POVM code; best residual ~4.86e-5; numerical negative evidence only.",
        "Pod5: four modules include #eval diagnostic receipts (w12,w14,w15,w18) flagged by expanded hardened static policy; w23 manifest declaration typo; w18 full 367-point decide not claimed (only 100-point subset packing theorem); these are metadata/policy cleanup items, not theorem soundness failures.",
        "Pod6 did not run any git command (teammates prohibited from git); root must audit staged commit diff for zero protected/old-tournament paths before commit.",
    ],
    "structural_results_verified": [
        "Pod2 half-grid rounding lemma M_torus(d)=alpha(C7^strong d) for all d: proof independently checked; exact rational grid 6216 cases + 6132 pair cases, 0 violations.",
        "Pod3 torus-discrete equivalence map floor(2x) mod7 also valid; half-grid witnesses verified exactly by reduction to discrete.",
        "Pod1 d6 M=1120/M=1119 explicit witnesses exact-verified both methods; d6 M=1120 is new intermediate over seed 1118; no verified prior 1127 record found.",
        "Pod5 master torus blow-up theorem present in lead, w11 and w20 manifests; declarations p5Master_torus_to_thetaGe, p5Master_torus_to_thetaGeRat, p5Master_z7_to_thetaGe, p5Master_z7_to_thetaGeRat (and w20 p5TorusCertificate_thetaGe) kernel-replayed with allowed axioms.",
    ],
    "round2_reallocation": [
        {
            "track": "d6 M1120 -> M>=1198 (highest priority)",
            "assigned": ["Pod1 lead + d6 workers (w07,w08,w09,w10 etc.)", "reallocated Pod2/Pod3 search capacity"],
            "order": "Start from exact witness agents/lq-p1-w09/witness_d6_M1120.json (sha256 ed86c4fe...); run LNS/plateau/fiber-release/multi-slice MILP targeted at M=1121..1198; every improvement must be stored as WITNESS_FORMAT discrete_z7 and pass checks/verify_lower_and_quantum.py with both exact methods. M=1120 is intermediate only; only M>=1198 moves the corridor.",
        },
        {
            "track": "d5 M367 -> M368 (shortest ceiling gain)",
            "assigned": ["Pod1 d5 workers / reallocated Pod2 capacity"],
            "order": "Target M=368 in Z7^5; M=368 already beats baseline (root 3.259639438693). Use exact 0-conflict verification; d5 M368 would immediately enable d10 M=135424 >135093 via product/blow-up.",
        },
        {
            "track": "Pod2 torus/high-d",
            "assigned": ["lq-pod2 + all 23 workers reallocated"],
            "order": "Treat torus route as structurally closed at finite d (M_torus(d)=alpha(C7^strong d)); stop general continuous-torus/lattice/Bragg search. Reallocate workers to assist d6 M1120/d5 M368 discrete search, formalize/verify rounding lemma and compact coset certificates, or support Pod1 exact checks.",
        },
        {
            "track": "Pod3 composition/blow-up",
            "assigned": ["lq-pod3 + workers reallocated"],
            "order": "Sub-baseline factor rates cannot lift above baseline; stop broad lift sweeps from 367 seed. Reallocate to assist d6/d5 discrete search; keep exact lift engine ready to multiply any baseline-beating factor (e.g. d5 M368 -> d10 M135424; d6 M1198 -> d12 M1,435,204). Record structural kill memo.",
        },
        {
            "track": "Pod4 upper (alpha*<=10 route)",
            "assigned": ["lq-pod4-upper + 11 workers"],
            "order": "Continue targeted degree-4: solve minimal explicit 2x2 clique-localizer lift (4,957 vars / doubled blocks) with CLARABEL on unloaded CPU, or sector reduction; emit npa_degree4 manifest with threshold=11, positive margin>=1e-6, primal+dual residuals, PSD block receipt hashes, claimed objective/min eig. Alternative exact/interval dual. Gap Lemma: prove strip inequality Tr V_{P_a}<=3 / S_a>=1 or find exact counterexample; do not claim alpha*<=10 without verified receipt.",
        },
        {
            "track": "Pod4 lower (alpha*>=11 route)",
            "assigned": ["lq-pod4-lower + 11 workers"],
            "order": "Continue general PSD m=11 POVM/frame targeted searches (r=3..16, K>1) and polish rank-16 GNS/low-rank near-candidates; only report m=11 code if exact/verified Gram+orthogonality<1e-12 in povm_code manifest; no float-only claim. Record controls only as checked_noncertificate.",
        },
        {
            "track": "Pod5 Lean formalization",
            "assigned": ["lq-pod5 + workers"],
            "order": "Fix w23 manifest typo (declaration name single prime Pod5.p5FloorLemma_indep'); move/remove #eval receipt lines from primary modules (or label as non-proof diagnostics); formalize new d6 M1120/M1119 intermediate record and any Round-2 new witness (discrete or rational torus) with pinned Lean 4.32.2 and allowed axioms; keep master theorem and 391 declarations kernel-clean; do not claim w18 full 367 decide unless completed.",
        },
        {
            "track": "Pod6 verification / SYNC_02",
            "assigned": ["lq-pod6"],
            "order": "Round 2: rerun final verifier fresh on all Round-2 candidates (Lean --rerun-lean), audit closed-bucket compliance and protected paths, write SYNC_02.md/json; keep task-28 in progress until SYNC_02.",
        },
    ],
    "protected_paths_audit": {
        "git_commands_run_by_pod6": False,
        "note": "Teammates are prohibited from git; root must audit staged diff paths. Pod6 wrote only checks/verify_lower_and_quantum.py, checks/test_verify_lower_and_quantum.py, runs/round1/pod6_verifier/**, and now campaign-root SYNC_01.md/json.",
        "protected_or_old_tournament_paths_touched_by_pod6": [],
    },
    "artifacts": {
        "audit_dir": "runs/round1/pod6_verifier/audit/sync01/",
        "audit_files": [
            "audit_sync01.py", "scan_pod1.json", "audit_pod1.json", "audit_lemma.json",
            "audit_pod2.json", "audit_pod3.json", "pod4_upper_scan.json", "pod4_lower_scan.json",
            "audit_pod4.json", "pod5_lean_manifests_rerun.json", "pod5_discrete_witnesses.json", "audit_pod5.json",
        ],
    },
}

(CAMPAIGN / "SYNC_01.json").write_text(json.dumps(sync, indent=2, sort_keys=True) + "\n", encoding="utf-8")

# ---- Markdown mirror ----
L = []
L.append("# SYNC_01 — Round-1 hard-sync independent audit (Pod 6)\n")
L.append(f"- Campaign: `2026-12-21_144agent-lower-and-quantum-breakthrough`; tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod6`, `lq-sync1`, `lq-sync2`; shared task `task-28`.")
L.append(f"- Generated by `lq-pod6` at {sync['generated_utc']}. Verifier: `checks/verify_lower_and_quantum.py` v1.1.0 sha256 `{sha(verifier_path)}`; selftest **64/64**.")
L.append("- Hard-sync-1 audit read Pods 1–5 read-only; no other pod or master-map file was modified. No git commands were run (root owns commit/diff audit).\n")
L.append("## Executive verdict\n")
L.append("- **Certified lower bound unchanged:** `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`. **Corridor movement: NO.**")
L.append("- **Baseline-beating new records: 0.** **Accepted official candidates: 2** — both are new intermediate `d=6` discrete records **M=1119 and M=1120**, exact-verified 0-conflict by both methods, both strictly below the certified-baseline threshold **M>=1198**. They are not certified-baseline improvements.")
L.append("- **Quantum decision unchanged:** `10 <= alpha*(C7^2) <= 11`, `{10,11}` open. Pod 4 produced no degree-4 CLARABEL exclusion and no m=11 code.")
L.append("- **Lean:** 24/24 primary modules are **kernel-clean** under pinned Lean 4.32.2 replay with allowed axioms and zero forbidden campaign tokens. Strict v1.1.0 manifest gate accepts **19/24**; 5 non-soundness findings are 4 `#eval` diagnostic-receipt modules and 1 w23 manifest declaration-name typo.\n")
L.append("## Pod 1 — direct discrete records (`pod1_lower_records`, 24/24)\n")
L.append("- Recognized 10 `discrete_z7` JSON objects: **2 official new intermediate candidates**, 6 baseline/control verified, 2 rejected (one verifier-output JSON mis-tagged kind, one intentional bad conflict control).")
L.append("- **Accepted official candidates (2):**")
for x in new_records:
    L.append(f"  - `{x['witness_id']}` — d={x['d']}, M={x['M']}, sha256 `{x['sha256']}`, both exact methods pass, exact bound below baseline (threshold M>=1198). Path `{x['path']}`.")
L.append("- Baseline-reference copies d5 M367, d6 M1118, d7 M3686, d8 M12143 all exact 0-conflict; not new records.")
L.append("- `d6 M=1120` is a **new intermediate integer record** (+2 over seed M=1118) relative to all explicit verified repo records found. The prior-working-state **1127** claim: no explicit witness/verified claim exists in Pod1, seeds, or previous-tournament artifacts; prior text mentions 1127 only as an unattained quotient target (23×49). **Label: unverified/unsubstantiated, not a record, not counted.**")
L.append("- Pod1 `lq-p1-w06` initial r=1 M=1119 line was a **retracted false positive** (`CORRECTION_NOTE.md`); not counted. Only w09 M=1119/M=1120 count.")
L.append("- No baseline beat; d5 368 not found. **Verdict: PASS as intermediate records only; no corridor move.**\n")
L.append("## Pod 2 — high-d/torus (`pod2_torus_highd`, 24/24)\n")
L.append(f"- Ledger **48** witness/cert entries: **40/40 explicit witnesses re-verified** ({p2['torus_explicit_audited']}/38 torus, 2/2 discrete); 8 compact/oversized entries handled separately. **0 baseline-beating records.**")
L.append("- Best verified per d (explicit): d1=3, d2=10, d3=31, d4=108, d5=367, d6=1118, d7=3686, d8=12143, d9=39636 (torus M=39636, root 3.24264), d10=79233 (discrete H4, root 3.08952). All below baseline where applicable.")
L.append("- 8 compact/unverified ledger entries: 5 have exact (M,d) below baseline by exact integer comparison; 3 are subgroup H helper certificates without an M claim. The d11 explicit 235,298-point discrete witness was not re-run by Pod6 (oversized; exact comparison below baseline) — not counted as record.")
L.append("- **Half-grid rounding lemma `M_torus(d) = alpha(C7^⊠d)` — independently verified CORRECT.** Upper map R(2x)=floor(2x+1/2) mod7: for scaled coordinate distance δ∈[2,7/2], rounded difference is in {2,3,4} (cyclic Z7 distance ≥2); lower map x→x/2 is an exact isometric section; rounding is injective; proof valid for all real points/all d. Exact rational grid check: 6,216 Y/δ cases and 6,132 pair cases, **0 violations**; Pod3's floor(2x) variant also valid. Consequence: continuous-torus route gives no finite-d advantage over discrete codes; rational-subgroup lattice packings strictly weaker.\n")
L.append("## Pod 3 — composition/blow-up (`pod3_blowup`, 24/24)\n")
L.append(f"- **63/63 unique positive explicit witness content groups verified** by both exact methods: 38/38 discrete + 25/25 torus (91 explicit positive files; half-grid torus reduced exactly to Z7 and verified). **0 baseline-beating materialized witnesses.**")
L.append("- Best saved materialized witness: **d10 M=134705** (w07 Gao binary product), root 3.2579046656150563 < baseline; d10 threshold 135093. Verified d11 M=117649 is below-baseline but lower rate. Other verified partials: d10 M134689, M120744, M117649; d9 M39636; etc.")
L.append("- **119/119 non-materialized/compact objects** exact-bound-checked (all below baseline; 92 compact_generator + 9 linear_subgroup_generator + 1 discrete complement + 17 metadata/generator entries). Pod3's headline d500 BPZ root 3.2588279859 and Tandon root 3.2588326204 are below baseline by ~1.2769e-5 and ~8.1344e-6 respectively; exact big-integer comparison confirms below. No baseline beat.")
L.append("- Negative fixtures: 28/29 rejected as invalid. The one accepted `fixtures/negative/discrete_wrong_kind.json` is a mathematically valid `continuous_torus` d=1 M=1 witness (kind continuous_torus, point [0]); it was only a kind-mismatch fixture for Pod3's discrete parser — not a false accept, not a record.")
L.append("- Torus↔discrete equivalence (floor(2x) mod7) independently checked valid. **Verdict: PASS; no baseline-beating witness; structural/lift claims below baseline.**\n")
L.append("## Pod 4 — quantum (`pod4_quantum_alpha`, upper 12/12 + lower 12/12)\n")
L.append("- **Upper:** **0 official `npa_degree4` manifests / 0 CLARABEL degree-4 dual-eigenvalue certificates**. Only 3 synthetic selftest fixtures exist under w11 `outputs/selftest_fixtures/`, none accepted (not official candidates). No Gap Lemma / strip inequality proof; degree-4 reduction counts and minimal 4,957-var lift are partial algebra, not a certificate. `alpha*(C7^2)<=10` NOT proved. **No overclaim found.**")
L.append("- **Lower:** **5 official `povm_code` manifests, all m=10 calibration controls: ok=true, accepted=false, status checked_noncertificate.** **0 accepted m=11 codes; 0 m=11 claim manifests.** Best reported residual ~**4.86e-5** (W05 r=5 complex) >> 1e-12 witness threshold; other JSON `m=11` files are numerical search outputs, not POVM codes/certificates. No float-only code claim. **Bracket remains `{10,11}`.**\n")
L.append("## Pod 5 — Lean (`pod5_lean`, 24/24)\n")
L.append(f"- **24/24 primary modules kernel-clean** under independent pinned Lean 4.32.2 replay (`--json --trust=0`, sanitized env): **391 actual declarations** with axiom union `{{'Classical.choice','Quot.sound','propext'}} ⊂ allowed`; zero hits for campaign-forbidden `sorry/admit/axiom/native_decide`; imports Init-only.")
L.append(f"- Strict v1.1.0 manifest gate: **{p5['strict_verifier_accepted']}/24 accepted**; failures: `w12,w14,w15,w18` contain `#eval` diagnostic receipts (expanded hardened static policy flags `#eval`; campaign four-token scan is clean; replay clean — not proofs), and `w23` manifest declares `Pod5.p5FloorLemma_indep''` (double prime) instead of actual source theorem `Pod5.p5FloorLemma_indep'`; corrected in-memory replay passes, Pod5 files untouched.")
L.append("- **Master torus blow-up theorem independently kernel-replayed** in lead `Pod5Master.lean`, w11, and w20: declarations `p5Master_torus_to_thetaGe`, `p5Master_torus_to_thetaGeRat`, `p5Master_z7_to_thetaGe`, `p5Master_z7_to_thetaGeRat` (lead & w11), `p5TorusCertificate_thetaGe` (w20), all with allowed axioms.")
L.append("- **`lq-p5-w18`:** only 100-point subset packing theorem `p5SeedD5Sub_packing` present; **full 367-point `decide` packing is NOT claimed/proved**; `#eval` receipts not proofs. Small kernel witnesses d1 M3, d2 M7/M10, d3 M33 verified by Pod6.\n")
L.append("## Pod 6 — own pre-sync artifacts\n")
L.append("- Verifier v1.1.0 sha256 `" + sha(verifier_path) + "`, selftest **64/64**, w06 suite 98/98, w23 discrete/IO 110/110 zero flags, w23 quantum/Lean 57/57 zero flags, w16 Lean fixtures 10/10. ROSTER headcount 24; POD_REPORT pre-sync on disk.\n")
L.append("## Failed / blocked items (explicit)\n")
for it in sync["failed_or_blocked_items"]:
    L.append("- " + it)
L.append("\n## Round-2 reallocation orders (target strongest verified partials)\n")
for i, r in enumerate(sync["round2_reallocation"], 1):
    L.append(f"### R2-{i}: {r['track']}")
    L.append(f"- Assigned: {r['assigned']}")
    L.append(f"- Order: {r['order']}\n")
L.append("## Protected-path / commit-diff note\n")
L.append("- Pod 6 ran **no git commands** (teammates prohibited). Root must run the final staged-diff/protected-path audit (zero paths under `ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`, or old `2026-12-20_...` tournament). Pod 6 wrote only its allowed verifier/test, `runs/round1/pod6_verifier/**`, and campaign-root `SYNC_01.md/json`.\n")
(CAMPAIGN / "SYNC_01.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("wrote", CAMPAIGN / "SYNC_01.md", CAMPAIGN / "SYNC_01.json")
