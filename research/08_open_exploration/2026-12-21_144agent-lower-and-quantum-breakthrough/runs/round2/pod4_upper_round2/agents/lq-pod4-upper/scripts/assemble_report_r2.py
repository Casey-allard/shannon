#!/usr/bin/env python3
"""Assemble ROUPER_REPORT_R2.json from the 12 Round-2 seats."""
import json, os, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAD = HERE.parent
UPPER2 = LEAD.parent.parent
AGENTS = UPPER2 / "agents"
NAMES = ["lq-pod4-upper"] + [f"lq-p4u-w{i:02d}" for i in range(1, 12)]

with open(UPPER2 / "ROSTER.json") as f:
    roster = json.load(f)

seats = []
for name in NAMES:
    d = AGENTS / name
    sub = None
    if (d / "submission.json").exists():
        with open(d / "submission.json") as f:
            sub = json.load(f)
    files = []
    for dp, _, fs in os.walk(d):
        for fn in fs:
            files.append(str(Path(dp, fn).relative_to(d)))
    seats.append({
        "seat": next((m["seat"] for m in roster["members"] if m["name"] == name), None),
        "agent": name,
        "dir": f"agents/{name}",
        "submission_present": sub is not None,
        "readme_present": (d / "README.md").exists(),
        "status": None if sub is None else sub.get("status"),
        "claim": None if sub is None else sub.get("claim"),
        "n_files": len(files),
        "n_outputs": sum(1 for x in files if x.startswith("outputs/")),
    })

report = {
    "tree": "tree-cf3b9aaf4be9b9c1",
    "tasks": "lq-pod4,lq-reallocate",
    "shared_task": "task-32",
    "pod": "pod4_quantum_alpha_upper_round2",
    "round": 2,
    "order": "R2-5",
    "generated_local": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    "roster": {"file": "ROSTER.json", "total_members": roster["total_members"],
               "worker_count": roster["worker_count"], "lead": "lq-pod4-upper"},
    "verdict": {
        "alpha_star_bracket": [10, 11],
        "alpha_star_le_10_proved": False,
        "m11_excluded_by_round2_clarabel": False,
        "valid_npa_degree4_certificate": False,
        "exact_or_interval_dual_certificate": False,
        "official_npa_degree4_manifests": 0,
        "rejected_test_manifest": 1,
        "scs_only_claims": 0,
        "gap_strip_inequality_proved": False,
        "gap_strip_counterexample_found": False,
        "note": ("R2-5 produced the exact 4,957-variable K-lift model/export and "
                 "independent structural verification, but CLARABEL did not return "
                 "a valid solution: full K m=10/m=11 hit MaxTime after 1 iteration "
                 "(w06), w05/lead builds captured no solution, and smaller mode X/E "
                 "runs were NumericalError/non-PSD. No valid npa_degree4 certificate, "
                 "no exact/interval dual certificate, no strip-inequality proof and "
                 "no exact counterexample. alpha*(C7^2) in {10,11} remains open."),
    },
    "key_results": {
        "k_lift_model": {
            "n_variables": 4957,
            "breakdown": {"old": 392, "X": 20, "E": 1463, "T": 3082},
            "n_psd_blocks": 22,
            "block_sizes_realified": [42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48],
            "k_blocks_complex": [42,20,12,6,24,12,24,12,48,24],
            "k_blocks_realified": [84,40,24,12,48,24,48,24,96,48],
            "equality_rows": 53, "equality_rank": 27, "nullspace_dimension": 4930,
            "inequality_rows": 44, "inequality_rank": 21,
            "A_shape": [19593, 4957], "A_stored_nnz": 749500, "A_true_nnz": 269877,
            "svec_nnz": 1523393, "build_time_s": 97.9,
            "hash_exports": "agents/lq-p4u-w06/outputs/sdp_export/m10,m11 + SHA256.json",
            "verified_by": "w03, w09, w01",
        },
        "clarabel_outcomes": {
            "w06_full_K_m10": {"status": "MaxTime", "iterations": 1, "wall_s": 577.15,
                "p": 0.017532219051615734, "obj_val_dual": -0.5158269342834967,
                "r_prim": 0.475591559565622, "r_dual": 7.8603408389217595,
                "min_primal_eig": -1.9461965029046802, "min_dual_eig": -15.63126773059396,
                "dual_stationarity_linf": 203.70671211498038, "certificate": False},
            "w06_full_K_m11": {"status": "MaxTime", "iterations": 1, "wall_s": 589.23,
                "p": 0.016892194851244376, "obj_val_dual": -0.5113152647603648,
                "r_prim": 0.475345447309066, "r_dual": 7.90722055625765,
                "min_primal_eig": -1.954159857746391, "min_dual_eig": -16.515589017933916,
                "dual_stationarity_linf": 203.52746237579788, "certificate": False},
            "w05_full_K_m10": {"status": "incomplete_stopped_at_finalize", "note": "scaled max_p still running after ~16 min (~2.37GB RSS); no output captured"},
            "lead_full_K_m11": {"status": "cancelled_at_wrapup_without_output", "build_time_s": 97.9, "certificate": False},
            "w02_modeX_m11": {"statuses": ["NumericalError","NumericalError","AlmostSolved(phase1)"],
                "primal_min_eigs": [-35.369409179721806, -26.239674833667696, -0.17612392301110066],
                "certificate": False},
            "w02_modeE_m11": {"statuses": ["NumericalError","NumericalError"],
                "primal_min_eigs": [-0.1775866839354402, -0.043906198856165715],
                "certificate": False},
            "w02_modeX_m10": {"primal_min_eigs": [-59.36424272870081, -173.29951747737158],
                "statuses": ["NumericalError","AlmostSolved"], "certificate": False},
        },
        "diagnostics_found": {
            "explicit_zeros_in_A": "stored 749,500 nnz vs true 269,877; A_eq stored 262,721 vs true 955; A_ineq stored 218,108 vs true 251",
            "missing_zero_rows": "w01: 552 valid exact scalar zero rows missing from as-built equalities (X 3 orbits cols 392,393,396; E +177 extra zero orbits; T +186 orbits = 372 cols); sum-rule equalities derived but not row-generated; tighter 4,954-var/17-X lift possible",
            "redundancies": "w09: 23/44 inequality rows rank-redundant; objective max p is not alpha* directly; manifest alpha* mapping must be documented",
            "w05_flag_resolved": "w05 flagged build_reduced_blocks 'Mo = Qs[ws,:].T @ Qs[wt,:]'; resolved: pair_list returns index arrays, so Mo is the orbit-sum matching full_K; w06 m=3 full-vs-reduced pass (7.73e-12) and w03 structure PASS",
            "performance_issue": "full-K CLARABEL ~577-589 s per iteration under load ~300-435; dense KKT factorization with 4,957 vars + 19,496 svec rows makes many iterations infeasible in this environment",
        },
        "gap_strip": {
            "proved_special": [
                "w07 R2-A: strip inequality Tr V_{P_a}<=3 holds for every commuting/diagonal protocol",
                "w07 R2-B: uniform H=I_d/d gives Tr V_{P_a} <= (1/d) sum_i dim V_i; subspace-dimension lemma sum_i dim V_i <= 3d is sufficient",
                "w08: commuting/diagonal strip-local effects T<=3 via alpha(C7)=3; projection rank sum <=3d proved exactly for d<=3; sum rank=3d attained for all d>=1",
                "w10: sum rank=3d attained for every d>=1; proved sum rank <=3d for d<=3; d=4/5/6 excess patterns 29/91/239, saturation kills 8/14/15",
            ],
            "numerical": "w10 projected-gradient min penalty 0.34661 vs ~1e-14 feasible; w08 multi-message PSD-effect searches infeasible (T=3.22-3.45 with violations; random T=8-11 with orth violations); no strip-local >3; d=4 equality projections have sum P_b=3I (eigs 3,3,3,3 to 5e-9)",
            "open": "general noncommuting strip inequality Tr V_{P_a}<=3 / S_a>=1 unproved; no exact counterexample; projection conjecture sum P_b <= 3I unproved for d>=4; projection subfamily does not cover general positive strip operators",
            "hales_n7": "strip masses [3,3,3,3,3,2,3], S_a [1,1,1,1,1,3,1], D=9",
        },
        "audit": {
            "w11_rejected_manifest_test": "complete npa_degree4 manifest built from w02 mode-X m=11 best point; Pod-6 shared verifier -> ok=false, accepted=false, status=rejected; failed solver.status_decisive, objectives.primal_dual_agreement, residuals.bounded, psd.min_eigenvalues_bounded",
            "w03_verification": "structure PASS; w06 m10/m11 receipts rejected (MaxTime, huge stationarity); only manifest is w11 rejected test; Pod-6 run exit1 checked1 failed1 accepted0",
            "w09_schema": "K lift is valid degree-4 clique-localizer subcone relaxation; schema conventions documented; objective max p is not alpha*",
            "zero_valid_certificates": True,
        },
    },
    "seats": seats,
    "open_obligations": [
        "Clean the SDP assembly: drop explicit zeros, add the 552 missing zero rows and sum-rule equalities, eliminate the 27 equality rows / fix pivot variables, drop 23 redundant inequalities, fix zero X orbits -> cleaner 4,954-var/17-X model.",
        "Re-run direct CLARABEL on the cleaned/equality-eliminated K lift on an unloaded CPU with a long time budget (or a more scalable solver/interior-point warm start); obtain a genuine solution.",
        "Obtain a valid positive-margin dual (or exact infeasibility/Farkas) certificate; w04's exact/interval pipeline is implemented but needs a valid numeric dual; document the true alpha* mapping (max p SDP objective is not alpha*).",
        "Prove the Gap strip inequality Tr V_{P_a}<=3 / S_a>=1 for general noncommuting protocols, or find an exact counterexample; alternatively prove sum rank P_b<=3d / sum P_b<=3I for projections d>=4.",
    ],
    "scope_compliance": {
        "writes_only_under_round2_dir": True,
        "no_git": True,
        "no_protected_or_old_paths": True,
        "no_scs_only_claims": True,
        "pycache_or_pyc": 0,
        "environment": "CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
    },
}

with open(UPPER2 / "ROUPER_REPORT_R2.json", "w") as f:
    json.dump(report, f, indent=1)
print("wrote", UPPER2 / "ROUPER_REPORT_R2.json")
