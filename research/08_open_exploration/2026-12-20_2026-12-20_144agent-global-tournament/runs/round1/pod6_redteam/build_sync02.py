#!/usr/bin/env python3
"""Build campaign-root SYNC_02.md/.json and MASTER_OBSTRUCTION_MAP_APPEND_02.md from Pod 6 Round-2 audit."""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

POD = Path(__file__).resolve().parent
ROUND1 = POD.parent
ROOT = POD.parents[2]
R2 = ROUND1.parent / "round2"

audit = json.loads((POD / "sync2_audit_results.json").read_text(encoding="utf-8"))
mathr = json.loads((POD / "round2_math_results.json").read_text(encoding="utf-8"))
wl1 = json.loads((POD / "sync_witness_lean_results.json").read_text(encoding="utf-8"))
snap = json.loads((POD / "round2_snapshot.json").read_text(encoding="utf-8"))

by_id = {}
for r in audit["candidates"]:
    cid = r.get("candidate_id")
    if cid not in by_id:
        by_id[cid] = r

t4_ids = ["T4-BOHR-LINF-1118", "T4-ENTROPY-FOURIER", "T4-SHEARER-TC-1118"]
t2_ids = sorted({r["candidate_id"] for r in audit["candidates"] if r["pod"] == "round2/t2_quantum"})
t3_ids = sorted({r["candidate_id"] for r in audit["candidates"] if r["pod"] == "round2/t3_statmech"})
t4_entries = []
for cid in t4_ids:
    r = by_id[cid]
    t4_entries.append({
        "candidate_id": cid, "species": r.get("species"), "manifest": r.get("manifest"),
        "formal_v7_gate_passed": bool(r.get("gate_passed")),
        "independent_gate_passed": bool(r.get("independent_passed")),
        "deterministic": r.get("deterministic"),
        "values": (r.get("gate_raw_output") or {}).get("values"),
        "classification": "gate_only_finite_level_diagnostic_not_all_d",
        "proof_verified_survivor": False,
        "reason": "Finite d=4..7 diagnostic on corrected record codes; manifest explicitly claims no all-d theorem/Theta bound.",
    })

po1 = {
    "candidate_id": "P2-W04-CLOSEDWALK-FCC",
    "verdict": "REFUTED / KILLED (Vrana co-homomorphism monotonicity + tensor closure)",
    "formal_v7_gate_passed": False,
    "failed_checks": by_id["P2-W04-CLOSEDWALK-FCC"].get("gate_failed_checks"),
    "corner_values_independent_LP": {g: mathr["po1_corner_lp"][g]["phi"] for g in ("P3", "C4", "P6", "C7", "Kbar_2", "Kbar_3", "C5")},
    "monotonicity_violations": mathr["po1_v7_violations"],
    "cohom_maps_valid": {k: v["valid"] for k, v in mathr["cohom_maps"].items()},
    "tensor_closure_counterexamples": {
        "C7_algebraic_1_plus_4(W-1)^2": {
            "W": "19^3 / 51^223/100", "W_gt_427_over_400": True,
            "weight_at_W_gt_427_over_400": "40729/40000 = 1.018225 > 1",
            "J_size": 10, "J_independent": True,
        },
        "C7_rational": {"weight_exact": "40729/40000", "weight_float": 1.018225,
                        "J_size": 10, "J_independent": True},
        "C9_uniform": {"weight_formula": "(8/9) w0^2", "weight_float": 1.0129921919529394,
                       "J_size": 18, "J_independent": True},
        "C17_uniform": {"weight_exact": "17/16", "weight_float": 1.0625, "J_size": 68, "J_independent": True},
    },
    "other_axiom_failures_reported_not_rederived": ["P4 pullback weighted QSTAB 1.029011936856>1", "P3 disjoint-union defect 0.053942353274", "P2 chain-rule defect 0.029480073 bits", "normalization/range F(Cbar7,delta)>0"],
    "proof_verified_survivor": False,
    "evidence": ["runs/round1/pod6_redteam/sync2_audit_results.json", "runs/round1/pod6_redteam/round2_math_results.json",
                 "runs/round2/po1_closedwalk_fcc/KILL_ADDENDUM.md", "runs/round2/refutation_audit/contrib/p2-w22/gate_result_v7.json"],
}
po2 = {
    "candidate_id": "P2-W22-MS-QUAD-47",
    "verdict": "REFUTED / KILLED (Vrana co-homomorphism monotonicity P6<=Kbar_3)",
    "formal_v7_gate_passed": False,
    "failed_checks": by_id["P2-W22-MS-QUAD-47"].get("gate_failed_checks"),
    "q_P6_exact": mathr["po2_msquad_exact"]["q_P6_exact"],
    "q_Kbar3_exact": mathr["po2_msquad_exact"]["q_Kbar3_exact"],
    "phi_P6_exact": mathr["po2_msquad_exact"]["phi_P6_exact"],
    "phi_Kbar3": 3.0,
    "margin_phi_P6_minus_3": mathr["po2_msquad_exact"]["margin_phiP6_minus_3"],
    "margin_float": mathr["po2_msquad_exact"]["margin_float"],
    "witnesses": {"x1": "(61,0,49,21,21,49)/201", "x2": "(49,21,21,49,0,61)/201",
                  "both_objective_exact": "61/201"},
    "cohom_equivalence": {"P6_to_Kbar3_maps": [[0, 0, 1, 1, 2, 2], [0, 0, 2, 2, 1, 1]],
                          "Kbar3_to_P6_independent_set": [0, 2, 4]},
    "proof_verified_survivor": False,
    "evidence": ["runs/round1/pod6_redteam/sync2_audit_results.json", "runs/round1/pod6_redteam/round2_math_results.json",
                 "runs/round2/po2_msquad/KILL_ADDENDUM.md", "runs/round2/refutation_audit/contrib/p2-w22/reproduce.py"],
}

append_entries = [
    {
        "id": "E1_v7",
        "kind": "gate_addendum",
        "statement": "Gate v7 (sha256 428ac551..., selftest 17/17) adds four verified co-homomorphism monotonicity checks: P3<=Kbar_2 via [0,0,1], C4<=Kbar_2 via [0,0,1,1], P6<=Kbar_3 via [0,0,1,1,2,2] (also [0,0,2,2,1,1]), P6<=C7 via [0,0,2,2,4,4] (also [0,0,4,4,2,2]). Together with Kbar_m anchors and independent sets {0,2} in P3/C4 and {0,2,4} in P6, every spectral point is forced to phi(P3)=phi(C4)=2 and phi(P6)=3. All maps verified edge-by-edge on complements; corner values independently reproduced by an LP for the P2-W04 object.",
        "evidence": ["checks/verify_candidate.py", "runs/round1/pod6_redteam/round2_math_results.json", "runs/round1/pod6_redteam/sync2_audit_results.json"],
        "independently_reviewed": True,
    },
    {
        "id": "E2_PO1",
        "kind": "candidate_refutation",
        "statement": "P2-W04-CLOSEDWALK-FCC REFUTED. Independent LP reproduces phi(P3)=2.4369773604518072, phi(C4)=2.068510089292281, phi(P6)=3.373720863910995, phi(C7)=3.278602262107158, phi(Kbar_2)=2, phi(Kbar_3)=3: violates P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7. Tensor closure C(G)xC(H) subset C(G boxtimes H) is false: exact C7xC7 rational witness weight 40729/40000=1.018225>1 (J size 10); algebraic witness 1+4(W-1)^2>1 with W=19^3/51^(223/100)>427/400; C9xC9 uniform witness (8/9)w0^2=1.01299219...>1 (J size 18); C17xC17 uniform witness 17/16=1.0625>1 (J size 68). All four J are exact zero-conflict independent sets.",
        "evidence": ["runs/round1/pod6_redteam/round2_math_results.json", "runs/round1/pod6_redteam/sync2_audit_results.json", "runs/round2/po1_closedwalk_fcc/KILL_ADDENDUM.md"],
        "independently_reviewed": True,
    },
    {
        "id": "E3_PO2",
        "kind": "candidate_refutation",
        "statement": "P2-W22-MS-QUAD-47 REFUTED by Vrana co-homomorphism monotonicity: P6 and Kbar_3 are co-homomorphism equivalent (hom complement(P6)->K3 maps [0,0,1,1,2,2]/[0,0,2,2,1,1]; independent set {0,2,4} gives Kbar_3<=P6), forcing phi(P6)=phi(Kbar_3)=3, but exact KKT/support enumeration gives q(P6)=61/201 so phi(P6)=201/61=3.2950819672131146, margin 18/61>0. Exact witnesses x=(61,0,49,21,21,49)/201 and x=(49,21,21,49,0,61)/201 both give objective 61/201. Validity phi>=alpha is intact; the failed axiom is monotonicity.",
        "evidence": ["runs/round1/pod6_redteam/round2_math_results.json", "runs/round2/po2_msquad/KILL_ADDENDUM.md", "runs/round1/pod6_redteam/sync2_audit_results.json"],
        "independently_reviewed": True,
    },
    {
        "id": "E4_T1",
        "kind": "reviewed_no_go",
        "statement": "T-1 verified no-gos: (a) matrix-valued auxiliary polynomials give an explicit F7 design with d=1 block-convolution matrix rank 7 (rank/r=7/2=3.5), hence all-d rate (7/2)^d=3.5^d > vartheta(C7); the exact optimum equals closed fractional Haemers H_f^F(C7^d)=(7/2)^d (Bucket 16). (b) k-variable total-degree slice-rank for k<=5 has rate >= Gamma_7(4/5)=3.431078214893738 > vartheta(C7) (verified minimization), so no such certificate can beat vartheta. The p1b-w1 'Theorem 1' partition-rank floor has a flagged proof gap and is NOT certified or appended.",
        "evidence": ["runs/round2/t1_auxpoly/ROUND2_REPORT.md", "runs/round1/pod6_redteam/round2_math_results.json"],
        "independently_reviewed": True,
    },
    {
        "id": "E5_T3",
        "kind": "reviewed_no_go",
        "statement": "T-3 verified no-go: I_Cbar7(lambda)=1+7lambda+7lambda^2 and I_C5(lambda)=1+5lambda+5lambda^2, so I_Cbar7-I_C5=2lambda+2lambda^2>0 for every lambda>0; positive hard-core / annealed log-partition functionals violate monotonicity Cbar7<=C5 for all lambda>0. All 18 T-3 candidate manifests fail gate v7 (0/18); no T-3 survivor.",
        "evidence": ["runs/round2/t3_statmech/ROUND2_REPORT.md", "runs/round1/pod6_redteam/round2_math_results.json", "runs/round1/pod6_redteam/sync2_audit_results.json"],
        "independently_reviewed": True,
    },
]

reallocation = [
    {
        "id": "ORD2-1", "workstream": "PO-1 (P2-W04-CLOSEDWALK-FCC)", "status": "closed/refuted",
        "agents": ["p2-w04", "p2-w01", "p2-w03", "p2-w05", "p2-w06", "p2-w07", "p2-w08", "p2-w09", "p2-w10",
                   "p2-w11", "p1a-addcomb", "p1a-w3", "pod1-limits", "p1f-w2", "p3-w04", "p3-w05", "p3-w07",
                   "p3-w09", "p3-w10", "p3-w11", "p3-w13", "p3-w16"],
        "orders": [
            {"to": "Round-3 fresh task T-5 (new all-d sub-theta mechanism outside Buckets 1-28)", "agents": ["p2-w01", "p2-w03", "p2-w05", "p2-w06", "p2-w07", "p2-w08", "p2-w09", "p2-w10", "p2-w11", "pod1-limits"]},
            {"to": "retained exact-audit pool (verify T-1/T-3 no-gos and future witnesses; no candidate status)", "agents": ["p2-w04", "p1a-addcomb", "p1a-w3", "p1f-w2", "p3-w10", "p3-w11"]},
            {"to": "join PO-1b closure audit (resolve 8 inconclusive co-hom pairs, try global definition)", "agents": ["p3-w04", "p3-w05", "p3-w07", "p3-w09", "p3-w13", "p3-w16"]},
        ],
    },
    {
        "id": "ORD2-2", "workstream": "PO-2 (P2-W22-MS-QUAD-47)", "status": "closed/refuted",
        "agents": ["p2-w22", "p2-w12", "p2-w13", "p2-w14", "p2-w15", "p2-w16", "p2-w17", "p2-w20", "p2-w21",
                   "p1a-w1", "p1a-w2", "p1c-w2", "p1f-w1", "p1f-w3"],
        "note": "The 8 p3-w* agents originally assigned to PO-2 moved to T-4 after the PO-2 refutation and are listed only under ORD2-6.",
        "orders": [
            {"to": "Round-3 fresh task T-5 (new all-d sub-theta mechanism)", "agents": ["p2-w12", "p2-w13", "p2-w14", "p2-w15", "p2-w16", "p2-w17", "p2-w20", "p2-w21", "p1a-w1", "p1a-w2"]},
            {"to": "retained exact-audit pool", "agents": ["p2-w22", "p1f-w1", "p1f-w3"]},
            {"to": "T-4 all-d proof / T-5 fresh mechanism", "agents": ["p1c-w2"]},
        ],
    },
    {
        "id": "ORD2-3", "workstream": "T-1 auxiliary polynomials", "status": "killed/no survivors",
        "agents": ["pod1-alggeom", "p1b-w1", "p1b-w2", "p1b-w3"],
        "orders": [
            {"to": "proof-gap audit only (not a candidate): decide/retract p1b-w1 Theorem 1 partition-rank floor", "agents": ["p1b-w1", "p1b-w2"]},
            {"to": "Round-3 fresh task T-5", "agents": ["pod1-alggeom", "p1b-w3"]},
        ],
    },
    {
        "id": "ORD2-4", "workstream": "T-2 quantum/non-signaling", "status": "killed/no survivors (0/6 v7)",
        "agents": ["pod1-qinfo", "p1e-w1", "p1e-w2", "p1e-w3"],
        "orders": [
            {"to": "Round-3 fresh task T-5 (must break a named closed assumption; tested quantum/NS classes closed)", "agents": ["pod1-qinfo", "p1e-w1", "p1e-w2", "p1e-w3"]},
        ],
    },
    {
        "id": "ORD2-5", "workstream": "T-3 statistical mechanics / entropy", "status": "killed/no survivors (0/18 v7)",
        "agents": ["pod1-statmech", "p1d-w1", "p1d-w2", "p1d-w3"],
        "orders": [
            {"to": "Round-3 fresh task T-5 (must exhibit signed cancellation beyond single-fugacity/algebraic anchor kills)", "agents": ["pod1-statmech", "p1d-w1", "p1d-w2", "p1d-w3"]},
        ],
    },
    {
        "id": "ORD2-6", "workstream": "T-4 global-in-d diagnostics", "status": "3 finite gate-only diagnostics; no all-d proof",
        "agents": ["p3-w01", "p3-w02", "p3-w03", "p3-w12", "p3-w18", "p3-w20", "p3-w23", "p3-w06", "p3-w08",
                   "p3-w14", "p3-w15", "p3-w17", "p3-w19", "p3-w21", "p3-w22"],
        "orders": [
            {"to": "PO-T4 proof obligations (all-d theorem or retirement; NOT survivors)", "agents": ["p3-w23", "p3-w06", "p3-w18"],
             "tasks": {"p3-w23": "T4-BOHR-LINF-1118 all-d bound", "p3-w06": "T4-SHEARER-TC-1118 all-d bound", "p3-w18": "T4-ENTROPY-FOURIER all-d bound (open target m_d>log(7/(2vartheta))>0)"}},
            {"to": "Round-3 fresh task T-5", "agents": ["p3-w01", "p3-w02", "p3-w03", "p3-w12", "p3-w20"]},
            {"to": "retained exact-audit / T-5 support", "agents": ["p3-w08", "p3-w14", "p3-w15", "p3-w17", "p3-w19", "p3-w21", "p3-w22"]},
        ],
    },
    {
        "id": "ORD2-7", "workstream": "PO-1b finite-poset ansatz", "status": "blocked/open, no witness, not survivor",
        "agents": ["pod1-opspace", "p1c-w1", "p1c-w3"],
        "orders": [
            {"to": "resolve 8 inconclusive co-hom tests exactly + attempt global C(G) definition; if no proof, retire", "agents": ["pod1-opspace", "p1c-w1", "p1c-w3"]},
        ],
    },
    {
        "id": "ORD2-8", "workstream": "Pod4 witness lab / Pod5 Lean", "status": "retained (not dead)",
        "agents": ["pod2-vrana", "p2-w02", "p2-w18", "p2-w19", "p2-w23", "pod4-witness", "pod5-lean"],
        "orders": [
            {"to": "retained: pod2-vrana + p2-w02/w18/w19/w23 feasibility/audit support; Pod4 exact counterexample/witness verification; Pod5 formalizes only independently surviving claims", "agents": ["pod2-vrana", "p2-w02", "p2-w18", "p2-w19", "p2-w23", "pod4-witness", "pod5-lean"]},
        ],
    },
]

sync = {
    "campaign": ROOT.name,
    "round": 2,
    "timeline": {"tree": "c5f2cc0dd3e255de", "tasks": ["r2-sync", "reallocate"]},
    "shared_task": "task-21",
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "gate": audit["gate"],
    "audit_summary": {
        "round2_files_snapshotted": snap["file_count"],
        "manifests_audited": len(audit["candidates"]),
        "unique_candidates": len(audit["unique_candidates"]),
        "round2_manifests": sum(1 for r in audit["candidates"] if r["pod"].startswith("round2/")),
        "round1_extra_manifests": sum(1 for r in audit["candidates"] if r["pod"] == "round1_extra"),
        "formal_v7_gate_passes_total": sum(s["gate_passed"] for s in audit["summaries"].values()),
        "formal_v7_gate_passes_by_group": {g: s["gate_passed"] for g, s in audit["summaries"].items()},
        "independent_gate_agreement": "50/50 manifests (0 mismatches)",
        "deterministic": "50/50 manifests",
        "proof_verified_survivors": 0,
        "gate_only_passers": {
            "T4_finite_diagnostics": t4_ids,
            "round1_recheck_passes": ["P3-BOHR-LINF", "POD1C-FINITE-POSET-ANSATZ"],
        },
        "workstream_candidate_counts": {
            "T-1": 0, "T-2": {"total": 6, "v7_pass": 0}, "T-3": {"total": 18, "v7_pass": 0},
            "T-4": {"total": 3, "v7_pass": 3, "all_d_proof": 0},
            "PO-1": {"P2-W04 v7_pass": False}, "PO-2": {"P2-W22 v7_pass": False},
            "PO-1b": {"round1_POD1C v7_pass": True, "global_proof": False, "inconclusive_cohom_tests": 8},
        },
        "new_lean_files": 0,
        "impossibility_append_entries": len(append_entries),
    },
    "survivors": [],
    "survivor_verdict": "ZERO proof-verified survivors. T-4's three finite Species-1 diagnostics pass numeric gate v7 but are not all-d certificates; P3-BOHR-LINF and POD1C-FINITE-POSET-ANSATZ rechecks remain Round-1 gate-only items. Both Round-1 provisional candidates (P2-W04, P2-W22) are refuted. T-1/T-2/T-3 produced no candidates passing v7; PO-1b is blocked/open.",
    "gate_only_passers": {
        "T4": t4_entries,
        "round1_recheck": [
            {"candidate_id": "P3-BOHR-LINF", "manifest": by_id["P3-BOHR-LINF"]["manifest"],
             "formal_v7_gate_passed": True, "classification": "round1_finite_level_gate_only (unchanged)"},
            {"candidate_id": "POD1C-FINITE-POSET-ANSATZ", "manifest": by_id["POD1C-FINITE-POSET-ANSATZ"]["manifest"],
             "formal_v7_gate_passed": True, "classification": "round1_gate_only_finite_poset_blocked_open (unchanged)"},
        ],
    },
    "refutations": {"PO-1_P2-W04": po1, "PO-2_P2-W22": po2},
    "workstreams": {
        "T-1": {"survivors": 0, "candidates": 0, "verified_no_gos": ["matrix-valued aux poly exact rate (7/2)^d=3.5>theta (Bucket16)", "k<=5 slice-rank rate >=Gamma7(4/5)=3.431078214893738>theta"], "proof_gap_excluded": "p1b-w1 Theorem1 partition-rank floor NOT certified"},
        "T-2": {"survivors": 0, "candidates": 6, "v7_pass": 0, "candidate_ids": t2_ids, "note": "all six records fail v7; no all-d quantum/NS functional"},
        "T-3": {"survivors": 0, "candidates": 18, "v7_pass": 0, "candidate_ids": t3_ids, "verified_no_gos": ["I_Cbar7-I_C5=2lambda+2lambda^2>0 for all lambda>0 (positive hard-core/annealed monotonicity kill)"], "note": "all 18 fail v7; other algebraic family kills reported but not re-derived by Pod6"},
        "T-4": {"survivors": 0, "candidates": 3, "v7_pass": 3, "all_d_proof": 0, "gate_only": t4_ids,
                "corrected_benchmark_verified": "d6 M=1118 (two distinct sets) and d8 M=12143 remain independently verified; round2 d6 copies sha256 match Round1 verified files"},
        "PO-1b": {"survivors": 0, "status": "blocked_open_no_witness", "round1_candidate_v7_passed": True,
                  "inconclusive_cohom_tests": 8, "note": "no global C(G) definition; no closure/contravariance proof; not admitted"},
        "pod4": {"survivors": 0, "note": "four co-hom maps independently verified by Pod4 and re-verified by Pod6"},
        "pod5": {"survivors": 0, "note": "standby; no new compiled Lean files in Round 2"},
    },
    "impossibility_theorems": append_entries,
    "reallocation_orders": reallocation,
    "evidence_paths": {
        "round2_snapshot": "runs/round1/pod6_redteam/round2_snapshot.json",
        "v7_manifest_audit": "runs/round1/pod6_redteam/sync2_audit_results.json",
        "v7_audit_stdout": "runs/round1/pod6_redteam/sync2_audit_v7.stdout.txt",
        "independent_math_verification": "runs/round1/pod6_redteam/round2_math_results.json",
        "round2_reports": "runs/round2/*/ROUND2_REPORT.{md,json}",
        "round2_kill_addenda": ["runs/round2/po1_closedwalk_fcc/KILL_ADDENDUM.md", "runs/round2/po2_msquad/KILL_ADDENDUM.md"],
    },
    "round1_benchmark_hashes": {
        "d6_stage25_1118": wl1["pod4_witness_audit"]["d6_M1118_a"].get("sha256"),
        "d6_stage25_1118_cycle2": wl1["pod4_witness_audit"]["d6_M1118_b"].get("sha256"),
        "d8_stage21_12143": wl1["pod4_witness_audit"]["d8_M12143"].get("sha256"),
    },
}

# ---------------------------------------------------------------- SYNC_02.md
L = []
L.append("# SYNC_02 — Round 2 hard-sync audit (Pod 6 red-team)")
L.append("")
L.append("## 1. Surviving candidates (proof-verified)")
L.append("")
L.append("**Zero proof-verified survivors.** Gate v7 (`sha256 428ac551…`, selftest 17/17) was rerun fresh in new "
         f"processes on all {audit['candidates'].__len__()} candidate manifests ({sum(1 for r in audit['candidates'] if r['pod'].startswith('round2/'))} Round-2 manifests plus 3 frozen Round-1 provisional originals). All runs were deterministic; "
         "the independent Pod-6 v7 checker agreed with the shared verifier on all 50 manifests. Round-2 workstreams "
         "T-1/T-2/T-3/T-4 produced no proof-verified survivor; both Round-1 provisional candidates are refuted.")
L.append("")
L.append("| workstream | candidates / manifests | v7 formal passes | proof-verified survivors | verdict |")
L.append("|---|---:|---:|---:|---|")
L.append("| PO-1 `P2-W04-CLOSEDWALK-FCC` | 10 manifests: frozen original + 9 copies (all fail identically) | 0 | 0 | REFUTED: 4 monotonicity failures + tensor-closure counterexamples |")
L.append("| PO-2 `P2-W22-MS-QUAD-47` | 10 manifests: frozen original + 9 copies (all fail identically) | 0 | 0 | REFUTED: `P6_le_Kbar_3` only |")
L.append("| T-1 auxiliary polynomials | 0 | — | 0 | killed; no candidate |")
L.append("| T-2 quantum / non-signaling | 6 | 0 | 0 | killed; all 6 fail v7 |")
L.append("| T-3 statistical mechanics / entropy | 18 | 0 | 0 | killed; all 18 fail v7 |")
L.append("| T-4 global-in-d diagnostics | 3 | 3 | 0 | gate-only finite d=4..7 diagnostics; no all-d certificate |")
L.append("| PO-1b finite-poset ansatz | Round-1 object rechecked | 1 | 0 | blocked/open, no global definition or closure proof; not admitted |")
L.append("| Round-1 recheck `P3-BOHR-LINF` | copy under refutation_audit | 1 | 0 | Round-1 finite diagnostic, unchanged gate-only |")
L.append("")
L.append("### Gate-only passers (NOT survivors)")
L.append("")
L.append("| candidate_id | species | d4 | d5 | d6 | d7 | classification |")
L.append("|---|---|---:|---:|---:|---:|---|")
for e in t4_entries:
    v = e["values"]
    L.append(f"| `{e['candidate_id']}` | {e['species']} | {v['d4']:.10g} | {v['d5']:.10g} | {v['d6']:.10g} | {v['d7']:.10g} | gate-only finite-level diagnostic (not an all-d bound) |")
L.append("")
L.append("Paths: `runs/round2/t4_globald/contrib/p3-w23/candidates/T4-BOHR-LINF-1118/`, "
         "`…/p3-w18/candidates/T4-ENTROPY-FOURIER/`, `…/p3-w06/candidates/T4-SHEARER-TC-1118/` "
         "(each manifest.json + evaluate.py + output.json; fresh v7 pass 21/21 species-1 checks). "
         "All three claims state finite-level/numerical only; no all-d theorem. "
         "Rechecked Round-1 gate-only items: `POD1C-FINITE-POSET-ANSATZ` passes v7 42/42 but has no global C(G) definition/closure; "
         "`P3-BOHR-LINF` passes v7 21/21 unchanged as a finite diagnostic. Neither is admitted.")
L.append("")
L.append("### Refuted Round-1 provisional candidates (removed from the pool)")
L.append("")
L.append("**PO-1 `P2-W04-CLOSEDWALK-FCC` — REFUTED.** Independent LP reproduces the frozen values: "
         f"phi(P3)={mathr['po1_corner_lp']['P3']['phi']:.12f}, phi(C4)={mathr['po1_corner_lp']['C4']['phi']:.12f}, "
         f"phi(P6)={mathr['po1_corner_lp']['P6']['phi']:.12f}, phi(C7)={mathr['po1_corner_lp']['C7']['phi']:.12f}, "
         "phi(Kbar_2)=2, phi(Kbar_3)=3. Against the verified co-homomorphisms these violate `P3≤Kbar_2`, `C4≤Kbar_2`, "
         "`P6≤Kbar_3`, `P6≤C7` (fresh v7 gate: exactly these four failed checks, exit 2). Tensor closure is also false: "
         "C7⊠C7 exact rational witness weight `40729/40000 = 1.018225 > 1` (J size 10), algebraic witness `1+4(W−1)^2 > 1` "
         "with `W=19^3/51^(223/100) > 427/400`; C9⊠C9 uniform witness `(8/9)w0^2 = 1.01299219… > 1` (J size 18); "
         "C17⊠C17 uniform witness `17/16 = 1.0625 > 1` (J size 68). All four J are zero-conflict independent sets.")
L.append("")
L.append("**PO-2 `P2-W22-MS-QUAD-47` — REFUTED.** Exact Fraction KKT/support enumeration gives "
         f"`q(P6) = {mathr['po2_msquad_exact']['q_P6_exact']}`, `phi(P6) = {mathr['po2_msquad_exact']['phi_P6_exact']} = "
         f"{mathr['po2_msquad_exact']['phi_P6_float']:.15f}`, while `q(Kbar_3)=1/3`, `phi(Kbar_3)=3`. "
         "P6 and Kbar_3 are co-homomorphism equivalent (`P6≤Kbar_3` via `[0,0,1,1,2,2]`/`[0,0,2,2,1,1]`, "
         "`Kbar_3≤P6` via independent `{0,2,4}`), so monotonicity forces phi(P6)=3; the exact gap is "
         f"`{mathr['po2_msquad_exact']['margin_phiP6_minus_3']}`. Fresh v7 gate fails exactly `gate0.monotonicity.P6_le_Kbar_3` "
         "for every copy. Exact witnesses `x=(61,0,49,21,21,49)/201` and `x=(49,21,21,49,0,61)/201` both give objective 61/201.")
L.append("")
L.append("Exact machine-readable verdicts, copies, hashes and paths: `SYNC_02.json`; full audit: "
         "`runs/round1/pod6_redteam/sync2_audit_results.json`; independent math checks: `round2_math_results.json`; "
         "Round-2 file snapshot: `round2_snapshot.json` (962 files).")
L.append("")
L.append("## 2. Newly compiled Lean lemmas")
L.append("")
L.append("**None.** Pod 5 was on standby in Round 2 (no `runs/round2/pod5_lean` compilation report); no new Lean files "
         "or axiom checks were produced. The Round-1 staging library (25 scratch files, 262 axiom checks) remains intact.")
L.append("")
L.append("## 3. Newly proved impossibility theorems proposed for the master map")
L.append("")
L.append("Only independently verified entries are listed; full wording/evidence is in `MASTER_OBSTRUCTION_MAP_APPEND_02.md` "
         "(proposed append; master map not edited).")
L.append("")
for e in append_entries:
    L.append(f"- **{e['id']} ({e['kind']}):** {e['statement']}")
L.append("")
L.append("No new all-d Θ(C₇) upper bound, corridor move, or survivor was obtained. Workstream statuses excluded from theorems: "
         "T-2 6/6 fail v7 (no survivor), T-4 three finite gate-only diagnostics, PO-1b blocked/open, p1b-w1 Theorem 1 proof gap uncertified.")
L.append("")
L.append("## 4. Reallocation orders for dead sub-teams / residual blockers")
L.append("")
L.append("PO-1 and PO-2 are closed/refuted; T-1, T-2, T-3 are killed with no survivors; T-4 has only three finite gate-only "
         "diagnostics (proof obligations PO-T4a/b/c, no all-d proof); PO-1b is blocked/open. Pod4 witness lab and Pod5 Lean "
         "are retained. Residual blockers: (i) no all-d global mechanism below ϑ(C₇) exists; (ii) PO-1b lacks a global C(G), "
         "closure/contravariance proof and has 8 inconclusive co-hom tests; (iii) p1b-w1 Theorem 1 partition-rank floor proof gap "
         "must be decided or retracted; (iv) T-4's three diagnostics require all-d proofs to become anything more than gate-only; "
         "(v) the certified corridor is unchanged: 3.258840066218353 ≤ Θ(C₇) ≤ 3.3176672070940954.")
L.append("")
L.append("| order | workstream | status | reallocation |")
L.append("|---|---|---|---|")
L.append("| ORD2-1 | PO-1 (22 agents) | closed/refuted | 10 → Round-3 fresh task T-5; 6 → retained exact-audit pool; 6 → PO-1b closure audit |")
L.append("| ORD2-2 | PO-2 (14 agents; 8 p3 agents moved to T-4) | closed/refuted | 10 → T-5; 3 → retained exact-audit pool; 1 → T-4/T-5 support |")
L.append("| ORD2-3 | T-1 (4) | killed | 2 (`p1b-w1`,`p1b-w2`) → proof-gap audit only; 2 → T-5 |")
L.append("| ORD2-4 | T-2 (4) | killed (0/6 v7) | 4 → T-5 |")
L.append("| ORD2-5 | T-3 (4) | killed (0/18 v7) | 4 → T-5 |")
L.append("| ORD2-6 | T-4 (15) | 3 gate-only diagnostics | `p3-w23`,`p3-w06`,`p3-w18` → PO-T4a/b/c all-d proofs; 5 → T-5; 7 → retained audit/T-5 support |")
L.append("| ORD2-7 | PO-1b (3) | blocked/open, not survivor | 3 → resolve 8 inconclusive co-hom tests + global definition; else retire |")
L.append("| ORD2-8 | Pod4 / Pod5 / pod2 support (pod2-vrana,p2-w02,w18,w19,w23) | retained, not dead | Pod4 exact witness verification; Pod5 formalizes only independently surviving claims; pod2 support retained for audit |")
L.append("")
L.append("Exact agent lists and task statements are in `SYNC_02.json` `reallocation_orders`. No files of other pods or the "
         "master map were modified; no commits/pushes were made.")
L.append("")
(ROOT / "SYNC_02.md").write_text("\n".join(L) + "\n", encoding="utf-8")
(ROOT / "SYNC_02.json").write_text(json.dumps(sync, indent=2) + "\n", encoding="utf-8")

# ---------------------------------------------------------------- APPEND_02.md
A = []
A.append("# MASTER_OBSTRUCTION_MAP_APPEND_02 — Round-2 reviewed impossibilities / errata candidates (proposed, NOT applied)")
A.append("")
A.append("Round-2 hard-sync output of Pod 6 (`pod6-redteam`, task-21). The root integrates this append; **Pod 6 did not edit "
         "`MASTER_OBSTRUCTION_MAP_2026-12-20.md`**. Gate v7 (`checks/verify_candidate.py`, sha256 "
         "`428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`, selftest 17/17). Every entry below was "
         "independently recomputed from definitions/witness files by Pod 6 (`round2_math_results.json`, "
         "`sync2_audit_results.json`); unverified/reported-only claims are explicitly excluded.")
A.append("")
A.append("## A. Gate v7 monotonicity addendum (verified)")
A.append("")
A.append(append_entries[0]["statement"])
A.append("")
A.append("Evidence: `checks/verify_candidate.py`; `runs/round1/pod6_redteam/round2_math_results.json`; `runs/round1/pod6_redteam/sync2_audit_results.json`; `runs/round2/pod4_witness/cohom_maps/output.json`.")
A.append("")
A.append("## B. Refuted Round-1 provisional candidates (verified)")
A.append("")
A.append("### E2_PO1 — `P2-W04-CLOSEDWALK-FCC` is not a Vrana spectral point")
A.append("")
A.append(append_entries[1]["statement"])
A.append("")
A.append("Evidence: `runs/round1/pod6_redteam/round2_math_results.json`; `runs/round2/po1_closedwalk_fcc/KILL_ADDENDUM.md`; `runs/round2/po1_closedwalk_fcc/contrib/p1a-w3/witness_C7xC7.json`; `runs/round2/po1_closedwalk_fcc/contrib/p2-w04/output_c17.json`; `runs/round2/po1_closedwalk_fcc/contrib/p1f-w2/output.json`.")
A.append("")
A.append("### E3_PO2 — `P2-W22-MS-QUAD-47` is not a Vrana spectral point")
A.append("")
A.append(append_entries[2]["statement"])
A.append("")
A.append("Evidence: `runs/round1/pod6_redteam/round2_math_results.json`; `runs/round2/po2_msquad/KILL_ADDENDUM.md`; `runs/round2/po2_msquad/contrib/p2-w22/script.py`.")
A.append("")
A.append("## C. T-1 / T-3 reviewed no-gos (verified subset)")
A.append("")
A.append("### E4_T1 — auxiliary-polynomial no-gos")
A.append("")
A.append(append_entries[3]["statement"])
A.append("")
A.append("Evidence: `runs/round2/t1_auxpoly/ROUND2_REPORT.md`; `runs/round1/pod6_redteam/round2_math_results.json` (rank check + Gamma_7 minimization).")
A.append("")
A.append("### E5_T3 — positive hard-core / annealed monotonicity no-go")
A.append("")
A.append(append_entries[4]["statement"])
A.append("")
A.append("Evidence: `runs/round2/t3_statmech/ROUND2_REPORT.md`; `runs/round1/pod6_redteam/round2_math_results.json`; `runs/round1/pod6_redteam/sync2_audit_results.json`.")
A.append("")
A.append("## D. Not appended (reported only / open / uncertified)")
A.append("")
A.append("- T-2 quantum/non-signaling: all 6 candidate records fail v7 (0/6); no theorem with independently re-derived proof was certified by Pod 6; retained as a workstream kill record in `SYNC_02.json`.")
A.append("- T-3 algebraic family kills beyond the positive hard-core/annealed identity (complex single-fugacity resultant, matching/monomer-dimer/fermionic/Ihara/vertex-determinant anchor kills) were reported by T-3 but not independently re-derived by Pod 6; not appended as theorems.")
A.append("- T-4: three finite d=4..7 Species-1 diagnostics pass v7 (`T4-BOHR-LINF-1118`, `T4-ENTROPY-FOURIER`, `T4-SHEARER-TC-1118`) but are not all-d certificates or Θ bounds; gate-only, not appended as theorems.")
A.append("- PO-1b (`POD1C-FINITE-POSET-ANSATZ`): passes v7 42/42 formally but remains blocked/open; no global C(G) definition, no Kronecker closure/contravariance proof, no counterexample witness; 8 co-hom tests inconclusive. Not a survivor.")
A.append("- `p1b-w1` Theorem 1 (`srank >= prank >= ... >= (7/2)^d`): proof gap flagged by T-1 lead; the step `rank(M) <= prank(T)` is not valid in general. Excluded from certification; do not cite.")
A.append("- d8 M=12127: already rejected in SYNC_01 (prose only). Corrected d6 M=1118 and d8 M=12143 remain Round-1 verified records; Round-2 d6 copies match verified hashes (44dc8835…, e66ea058…).")
A.append("")
A.append("## E. Verification trail")
A.append("")
A.append("- Gate v7 fresh reruns: `runs/round1/pod6_redteam/sync_audit_v7.py` → `sync2_audit_results.json` / `sync2_audit_v7.stdout.txt` (50 manifests, 32 unique candidates; independent agreement 50/50; deterministic 50/50; formal v7 passes = T4 3 + P3-BOHR-LINF recheck + POD1C recheck).")
A.append("- Independent math: `runs/round1/pod6_redteam/round2_math_verify.py` → `round2_math_results.json` (10/10 assertions pass).")
A.append("- Snapshot: `runs/round1/pod6_redteam/round2_snapshot.json` (962 files under `runs/round2`).")
A.append("- Workstream reports: `runs/round2/*/ROUND2_REPORT.{md,json}`, `po1_closedwalk_fcc/KILL_ADDENDUM.md`, `po2_msquad/KILL_ADDENDUM.md`, `runs/round2/pod4_witness/cohom_maps/`.")
A.append("")
(ROOT / "MASTER_OBSTRUCTION_MAP_APPEND_02.md").write_text("\n".join(A) + "\n", encoding="utf-8")

print(json.dumps({
    "SYNC_02.md lines": len(L), "APPEND_02.md lines": len(A),
    "audit_summary": sync["audit_summary"], "json_keys": list(sync.keys()),
}, indent=2))
