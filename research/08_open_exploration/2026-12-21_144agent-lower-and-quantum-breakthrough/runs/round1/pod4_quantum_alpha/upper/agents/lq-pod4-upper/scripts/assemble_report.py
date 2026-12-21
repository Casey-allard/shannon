#!/usr/bin/env python3
"""Assemble the Pod 4 Upper Round-1 ROUPER_REPORT.json from the 12 seats."""
import json
import os
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAD_DIR = HERE.parent
UPPER = LEAD_DIR.parent.parent
AGENTS = UPPER / "agents"

NAMES = ["lq-pod4-upper"] + [f"lq-p4u-w{i:02d}" for i in range(1, 12)]


def read_json(p):
    with open(p) as f:
        return json.load(f)


def main():
    roster = read_json(UPPER / "ROSTER.json")
    seats = []
    for name in NAMES:
        d = AGENTS / name
        sub = read_json(d / "submission.json") if (d / "submission.json").exists() else None
        files = []
        for dp, _, fs in os.walk(d):
            for fn in fs:
                files.append(str(Path(dp, fn).relative_to(d)))
        seats.append({
            "seat": (next((m["seat"] for m in roster["members"] if m["name"] == name), None)),
            "agent": name,
            "dir": f"agents/{name}",
            "submission_present": sub is not None,
            "readme_present": (d / "README.md").exists(),
            "status": None if sub is None else sub.get("status"),
            "claim": None if sub is None else sub.get("claim"),
            "scripts": [] if sub is None else sub.get("scripts", []),
            "outputs": [] if sub is None else sub.get("outputs", []),
            "n_files": len(files),
            "n_python": sum(1 for x in files if x.endswith(".py")),
            "n_outputs": sum(1 for x in files if x.startswith("outputs/")),
        })

    report = {
        "tree": "tree-cf3b9aaf4be9b9c1",
        "tasks": "lq-pod4",
        "shared_task": "task-25",
        "pod": "pod4_quantum_alpha_upper",
        "half": "upper",
        "round": 1,
        "generated_local": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "roster": {
            "file": "ROSTER.json",
            "total_members": roster["total_members"],
            "worker_count": roster["worker_count"],
            "lead": "lq-pod4-upper",
            "members": [m["name"] for m in roster["members"]],
        },
        "verdict": {
            "alpha_star_bracket": [10, 11],
            "upper_bound_below_11_proved": False,
            "alpha_star_equals_10_proved": False,
            "m11_excluded_by_degree4_clarabel": False,
            "degree4_clarabel_primal_dual_solution_obtained": False,
            "gap_lemma_D_ge_9_proved": False,
            "m11_protocol_constructed": False,
            "scs_only_claims": 0,
            "certified_upper_bound": "floor(theta(C7)^2) = 11; exact theta(C7)^2 = 11.006915699018139",
            "note": ("The 12-seat upper half produced exact degree-4 NPA reductions, exact "
                     "clique-localizer formulations, local Gap-Lemma operator lemmas, and a "
                     "strip-defect reduction, but no degree-4 CLARABEL exclusion certificate, "
                     "no dual/Farkas certificate below 11, and no m=11 protocol. "
                     "alpha*(C7^2) in {10,11} remains open."),
        },
        "key_results": {
            "degree4_reduction_counts": {
                "source": "w01,w02,w03",
                "orbit_slots_k1_to_k4_m10_m11": [1, 17, 371, 33784],
                "free_moment_parameters_after_sum_rules_m10_m11": 31809,
                "sum_rule_ranks_k1_to_k4_m10_m11": [0, 1, 23, 2340],
                "raw_M4_blocks_m10_m11": 20,
                "raw_M4_max_block": 1592,
                "raw_M4_sum_block_size_sq": 8475301,
                "full_M2_80_blocks_max_148_sum_sq_226483": True,
                "tractability": "full degree-4 symmetric SDP not tractable here",
            },
            "degree4_clique_localizer_lift": {
                "source": "w02,w06",
                "operator": "K_i(Q)=[[L_{H^2},L_{H B_i(Q)}],[L_{B_i(Q) H},L_{B_i(Q)^2}]] >= 0",
                "new_functionals": ["X[b,c]=tau(A_b H^2 A_c)", "T[b,c]=tau(A_b H B_0(Q0) A_c)", "E[b,c]=tau(A_b B_0(Q0)^2 A_c)"],
                "parameters_m10_m11": 4957,
                "doubled_block_orders": [42, 20, 12, 6, 24, 12, 24, 12, 48, 24],
                "m3_full_vs_reduced_spectrum_error": 7.73e-12,
                "clarabel_status": "not solved (m=3 CVXPY/CLARABEL attempt killed after ~6m26s; m=10/m=11 not executed before wrap-up)",
            },
            "normalization_corrections": {
                "source": "w06,w09",
                "tau": "Tr/d, tau(1)=1, tau(H)=1/d",
                "tau_HX_equals_tau_X": False,
                "sum_i_A_i_Q_le_H": "false for non-uniform H (explicit full m=2 protocol counterexample with H-V_Q eigenvalue -1/4; Tr V_Q<=Tr H and R_Q^2>=0 remain valid)",
            },
            "gap_lemma": {
                "source": "w07,lead,w08,w10",
                "proved_local": [
                    "L0 d(Q)>=0, D=n^2-4m",
                    "L1 psi(Q)<=d(Q)",
                    "L2 Tr(R_+)<=1, Tr(R_-)<=1-d, ||R||_1<=2-d",
                    "L3 (new) psi >= ||R||_1^2/(1+sqrt(t))^2 >= (1-sqrt(t))^2",
                    "L4 (new) u<=s<=(rho+u)/2<=rho<=1, t<=F<=sqrt(t), F>=sqrt(u), F^2>=u",
                    "global sum rules Sigma_Q V_Q=4mH, Sigma_Q R_Q=DH, trace identities",
                ],
                "refuted_candidates": ["||R||_1<=2d", "F^2>=Tr(HB)", "psi<=2d-||R||_1", "p>=2q", "F<=Tr(HB)", "Tr(HB)>=(TrB)^2", "Tr(B^2)>=(TrB)^2", "psi>=d/2"],
                "strip_defect_reduction": "S_a=sum_b d(Q_{a,b})=7-2Tr V_{P_a}; D=sum_a S_a=49-4m==1 mod 4; S_a>=1 for all a => D>=9 => m<=10",
                "strip_local_attainment": "3.0 exactly in d=3 (subspace dims [2,1,2,1,1,1,1]); no >3 found",
                "global_D_ge_9_proved": False,
                "sharpest_proved_global_bound": "D>=5 from theta; D=5 only remaining value below 9",
            },
            "alternative_routes": {
                "source": "w10",
                "theta_C7_sq": 11.006915699018139,
                "clarabel_theta_prime": 11.006915829155902,
                "theta_strip": 3.317667208017922,
                "pairwise_trace_strip_LP": 3.5,
                "scalar_fractional_clique_LP": 12.25,
                "m12_feasible_in_LP": True,
                "degree4_dual_raw_invariant_parameters": 175943,
                "verdict": "no alternative route below 11 found; degree-4 NPA is the only systematic route tested",
            },
            "falsifier_extraction": {
                "source": "w08",
                "m11_tuple_found": False,
                "baseline_scs_p0005_obstructions": "d=1/(49p)=40.816 non-integer; purity d>=36; moment rank 530 => d>=24",
                "gns_rank16_candidate": "near-feasible PSD 16x16, orthogonality residual 4.90e-6 (not exact)",
                "projection_sum_ranks_le_3d": "numerically in all tested patterns d=1..9 (max 3d attained); excess patterns loss floor ~0.3466; not a proof",
            },
            "baseline_audit": {
                "source": "w09,w11",
                "degree3_slots": 392,
                "degree3_blocks": [21, 10, 6, 3, 12, 6, 12, 6, 24, 12, 50, 49],
                "degree3_sum_rows": 50,
                "degree3_rank": 24,
                "degree3_total_rank_with_closed_b": 27,
                "m10_clarabel": "optimal_inaccurate p~1/49 (reproduced)",
                "m11_scs_pseudo_moment_min_eig": -1.920352989609279e-9,
                "m11_certificate": "none; SCS-only pseudo-moment rejected",
            },
        },
        "seats": seats,
        "certificate_ledger": {
            "npa_degree4_manifests": 0,
            "clarabel_degree4_certificates": 0,
            "exact_dual_certificates": 0,
            "scs_only_claims": 0,
            "certified_upper_exclusions": 0,
        },
        "open_obligations": [
            "Prove alpha*(C7^2)<=10 or construct an exact m=11 protocol; bracket {10,11} remains.",
            "Solve the degree-4 NPA SDP (full: 31,809 free vars / 20 blocks max 1592; or minimal clique lift: 4,957 vars / doubled blocks) with CLARABEL and obtain a positive-margin dual certificate <11 or a primal m=11 feasible point.",
            "Prove the Gap Lemma sum_Q d(Q)>=9 (equivalently exclude D=5 at n=7), e.g. prove the strip inequality Tr V_{P_a}<=3 for every row-pair.",
            "Obtain an exact/interval PSD dual receipt (rounding/PSD-shift or rational symmetry bases); current receipts are numerical only.",
            "Polish the GNS rank-16 near-feasible extraction (orthogonality residual 4.90e-6) or prove it cannot be made exact.",
        ],
        "what_would_be_needed": [
            "Degree-4 NPA: a CLARABEL dual solution with dual objective < 11 - 1e-6 (threshold 11) and verified PSD dual blocks/residuals, or a primal feasible m=11 point. Pod 6's shared verifier expects an npa_degree4 manifest (level 4, CLARABEL-only, dual_receipt threshold/margin, psd_min_eigenvalues, residuals <=1e-6).",
            "Computational: the full degree-4 symmetric SDP is out of reach here (20 blocks, max 1592, sum sizes^2 8.48M); the 4,957-var clique-localizer lift is built but not solved; requires stable scaling/phase-I and time on an unloaded machine.",
            "Gap Lemma: a global/multi-clique operator inequality beyond L0-L4 coupling the seven squares of a row-pair (strip inequality) or other multi-Q sum-rule inequality. Local and scalar/trace/theta relaxations are insufficient (theta(strip)=3.3177>3; LP 3.5; scalar LP allows m=12).",
        ],
        "scope_compliance": {
            "writes_only_under_upper": True,
            "no_git_operations": True,
            "no_protected_paths": True,
            "no_scs_only_claims": True,
            "no_other_pod_outputs_read": True,
            "pycache_or_pyc_in_upper": 0,
            "environment": "CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
        },
    }
    out = UPPER / "ROUPER_REPORT.json"
    with open(out, "w") as f:
        json.dump(report, f, indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()
