#!/usr/bin/env python3
"""Assemble the compact qd-p2-w15 summary.json from the raw saved outputs."""
from __future__ import annotations

import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    gram = load("sdp_gram_scan.json")
    valid = load("sdp_valid_scan.json")
    weyl = load("weyl_shor_sdp.json")
    thr = load("weyl_shor_threshold.json")
    nl = load("weyl_nonlinear_check.json")
    duals = load("sdp_dual_receipts.json")

    prior11 = [x for x in gram["prior_R2"] if x["m"] == 11][0]
    prior12 = [x for x in gram["prior_R2"] if x["m"] == 12][0]
    rm = gram["ratio_max"]
    rest_scan = gram["actual_scan"]
    maxS = gram.get("actual_maxS", [])

    wd = [e["value"] for e in weyl.get("dual_nonzero", [])]
    summary = {
        "agent": "qd-p2-w15",
        "pod": "pod2_quantum_lower",
        "assignment": "SDP/moment feasibility bounds for local-dimension m=11 ensembles",
        "environment": {
            "python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
            "CUDA_VISIBLE_DEVICES": "",
            "solvers": ["CLARABEL", "SCS (backup)"],
            "numpy": "2.5.4", "scipy": "1.18.1", "cvxpy": "1.9.4",
        },
        "big_picture": {
            "global_claim": "none: alpha*(C7 strong C7) remains in {10,11}; no m=11 witness, no global exclusion",
            "no_residual_below_1e-12": True,
        },
        "relaxations": {
            "R1_general_HS_Gram_prior_R2": {
                "description": "Aut x S_m invariant Hilbert-Schmidt Gram relaxation G_{(i,u),(j,v)}=Tr(beta_i^u beta_j^v), normalized S=1^T P 1=1, PSD blocks P-Q and P+(m-1)Q, Q=0 on confusable orbits, entrywise nonnegativity, P1=Q1.",
                "m11": {
                    "status": prior11["status"], "objective": 0.0, "time_s": prior11["time"],
                    "S": prior11.get("S"), "Tr_P": prior11.get("Tr_P"),
                    "P_00": prior11.get("P_00"),
                    "min_eig_P_minus_Q": prior11.get("min_eig_P_minus_Q"),
                    "min_eig_P_plus_m1_Q": prior11.get("min_eig_P_plus_m1_Q"),
                },
                "m12_control": {"status": prior12["status"], "time_s": prior12["time"]},
                "implication": "Feasible at m=11 (so this first-order Gram relaxation cannot exclude m=11); infeasible at m=12 reproduces the prior theta-floor 11.0069.",
            },
            "R1b_scale_invariant_ratio_S_over_TrP": {
                "status": rm["status"], "max_S_over_TrP": rm.get("value"),
                "time_s": rm["time"], "m": 11,
                "note": "S=1^T P1=Tr(rho^2), TrP=sum_u Tr((beta_i^u)^2), ratio <=49.",
            },
            "R2_valid_actual_scale_Gram_with_identity_row": {
                "description": "Actual-scale Gram relaxation with identity-vector consequence S=Tr(rho^2) in [1/r,1], P_00=Tr((beta_i^u)^2) >= 1/(2401 r), beta_i^u <= rho (P,Q entries <= S/49), PSD blocks, Q=0 confusable, entrywise nonnegative, P1=Q1. All constraints are necessary for every exact r x r ensemble after Aut x S_m averaging.",
                "scan_r_statuses": [{"r": x["r"], "status": x["status"], "S": x.get("S"),
                                     "P_00": x.get("P_00"),
                                     "min_eig_P_minus_Q": x.get("min_eig_P_minus_Q"),
                                     "min_eig_P_plus_m1_Q": x.get("min_eig_P_plus_m1_Q")}
                                    for x in valid["scan"]],
                "conclusion": "FEASIBLE (optimal; r=7,10 optimal_inaccurate with |negative eig| <=1.1e-9) for every tested r=1..100. No local-dimension exclusion follows from the valid first-order Gram+trace relaxation. Obstruction is nonconvex PSD-matrix/rank structure.",
            },
            "R2b_restricted_uniform_trace_symmetric_Gram": {
                "description": "The previous actual-scale relaxation plus the additional bound P_00 <= 1/2401. This bound holds for an ensemble with Tr(beta_i^u)=1/49 for every i,u (the uniform-trace symmetric ansatz / a relaxation of the S_m-symmetric exact problem), but is NOT a valid consequence for the symmetrized Gram matrix of an arbitrary exact ensemble. Therefore this is an explicitly restricted relaxation.",
                "scan_r_statuses": [{"r": x["r"], "status": x["status"], "S": x.get("S"),
                                     "P_00": x.get("P_00")} for x in rest_scan],
                "infeasible_below": [x["r"] for x in rest_scan if x["status"] == "infeasible"],
                "optimal_at_and_above": [x["r"] for x in rest_scan if x["status"].startswith("optimal")],
                "threshold_ratio_max": {"value": rm.get("value"), "time_s": rm["time"]},
                "integer_threshold_estimate": 49,
                "maxS_checks": [{"r": x.get("r"), "status": x["status"], "value": x.get("value")}
                                for x in maxS],
                "implication": "Infeasible for r<=48 and feasible for r>=49 e.g. r=49,50,56,64. This is an infeasibility result ONLY for the restricted uniform-trace symmetric relaxation; it is NOT a valid lower bound on the local dimension of unrestricted exact ensembles (the valid R2 relaxation is feasible for all tested r).",
            },
            "R3_weyl_covariant_d7_level1_Shor_moment": {
                "description": "r=d=7, Weyl-Heisenberg (Z7^2) covariant ansatz beta_i^g=U_g B_i U_g^*, 11 Hermitian seeds B_i, Tr B_i=1/49; gauge x S_m averaged level-1 Shor/Shor moment relaxation in the 49 real coordinates of Herm_7; reduced LP in 25 mu + 25 nu variables (50 vars, 257 constraints).",
                "m11": {"status": weyl["status"], "time_s": weyl["time"],
                        "n_vars": weyl["n_vars"], "n_constraints": weyl["n_constraints"],
                        "warnings": weyl.get("warnings", []),
                        "dual_nonzero_count": len(weyl.get("dual_nonzero", [])),
                        "dual_abs_max": max(abs(x) for x in wd) if wd else None,
                        "dual_abs_min": min(abs(x) for x in wd) if wd else None,
                        "dual_full_receipt": "outputs/weyl_shor_sdp.json:dual_nonzero"},
                "m_threshold_scan": thr["threshold_scan"],
                "margin_at_m11": thr["margin_m11"],
                "scs_backup_m11": thr["scs_backup"],
                "duals_and_margins_note": "CLARABEL returned infeasible; all 257 constraint dual values are recorded in outputs/weyl_shor_sdp.json (compact stats here). Uniform-violation LP minimum is t*=8.72e-6 > 0; SCS independently returns infeasible. These are float solver receipts, not exact rational certificates.",
                "implication": "No exact d=7 Weyl-Heisenberg-covariant m=11 ensemble exists (indeed the same relaxation is infeasible for every m>=5; m=2,3,4 optimal). Restricted ansatz only: does NOT exclude arbitrary ensembles or settle global alpha*.",
            },
            "R4_direct_nonlinear_feasibility_check_d7": {
                "description": "Projected gradient on the nonconvex Weyl-covariant d=7 seeds B_i >=0, Tr B_i=1/49, objective sum_{i!=j,Delta in {-1,0,1}^2} ||B_i U_Delta B_j U_Delta^*||_F^2; seeds: LP-moment covariance clipping + homogeneous Gaussian rounding (8 starts) and random PSD controls (4 starts).",
                "best_residual_metric_overall": nl["best_residual_metric_overall"],
                "best_residual_by_tag": [{"tag": r["tag"], "best_residual_metric": r["best_residual_metric"],
                                          "init_residual_metric": r["init_residual"]["residual_metric"]}
                                         for r in nl["results"]],
                "margin_lp": nl.get("margin_lp"),
                "implication": "No survivor anywhere near 1e-12 (best 6.49e-5, random PSD control; LP-moment-seeded best 8.77e-5). Numerical local search only; no witness claim. Consistent with the d=7 Weyl-covariant LP no-go.",
            },
        },
        "gram_dual_receipts": [
            {"case": x["case"], "status": x["status"], "time_s": x["time"],
             "n_duals": len(x["duals"]),
             "psd_block_dual_min_eigs": [
                 {"i": d["i"], "min_eig": d.get("min_eig"), "max_eig": d.get("max_eig")}
                 for d in x["duals"] if "min_eig" in d]}
            for x in duals
        ],
        "files": {
            "scripts": sorted(["lib_c7sq.py", "sdp_gram_scan.py", "sdp_valid_scan.py",
                               "weyl_shor_sdp.py", "weyl_shor_threshold.py",
                               "weyl_nonlinear_check.py", "sdp_dual_receipts.py",
                               "make_summary.py"]),
            "outputs": sorted(["sdp_gram_scan.json", "sdp_valid_scan.json",
                               "weyl_shor_sdp.json", "weyl_shor_threshold.json",
                               "weyl_nonlinear_check.json", "sdp_dual_receipts.json",
                               "summary.json"]),
        },
        "sha256": {},
    }
    for rel in ["scripts/lib_c7sq.py", "scripts/sdp_gram_scan.py", "scripts/sdp_valid_scan.py",
                "scripts/weyl_shor_sdp.py", "scripts/weyl_shor_threshold.py",
                "scripts/weyl_nonlinear_check.py", "scripts/sdp_dual_receipts.py",
                "outputs/sdp_gram_scan.json", "outputs/sdp_valid_scan.json",
                "outputs/weyl_shor_sdp.json", "outputs/weyl_shor_threshold.json",
                "outputs/weyl_nonlinear_check.json", "outputs/sdp_dual_receipts.json"]:
        p = os.path.join(ROOT, rel)
        if os.path.exists(p):
            summary["sha256"][rel] = sha(p)

    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("written", os.path.join(OUT, "summary.json"))


if __name__ == "__main__":
    main()
