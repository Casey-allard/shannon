#!/usr/bin/env python3
"""Assemble outputs/summary.json, outputs/MANIFEST.json and submission.json."""
from __future__ import annotations

import json

import common_paths as CP


def load(name):
    with open(CP.OUT / name) as f:
        return json.load(f)


def main():
    audit = load("best_audit.json")
    uniform = load("uniform_direction_analysis.json")
    seeds = load("seeds_audit.json")
    seeds7 = load("seeds_audit_d7.json")
    init = load("init_states.json")
    init7 = load("init_state_d7.json")
    runs = {}
    for tag in ("rlbfgs_d4", "rlbfgs_d5", "rlbfgs_d6", "rlbfgs_d7_r49"):
        runs[tag] = load(f"runs/{tag}.json")

    rows = {}
    status_text = {
        4: "trivial UNIFORM-FLOOR ARTIFACT: rho=I/16, beta=I/784; deviation from exact uniform family ~1e-10; residual equals uniform floor 1/(2401*16^(3/2)); NOT a code or non-uniform candidate",
        5: "weakly NON-UNIFORM numerical near-candidate, NOT a local minimum: uniform ensemble is a descent direction; residual above uniform floor; NOT a <1e-12 witness",
        6: "weakly NON-UNIFORM numerical near-candidate, NOT a local minimum: uniform ensemble is a descent direction; residual above uniform floor; NOT a <1e-12 witness",
        7: "weakly NON-UNIFORM numerical near-candidate, NOT a local minimum: uniform ensemble is a descent direction; residual above uniform floor; NOT a <1e-12 witness",
    }
    run_tags = {4: "rlbfgs_d4", 5: "rlbfgs_d5", 6: "rlbfgs_d6", 7: "rlbfgs_d7_r49"}
    for d in (4, 5, 6, 7):
        c = audit["candidates"][str(d)]
        m = uniform["d"][str(d)]
        r = runs[run_tags[d]]
        rval = c["verify_ensemble"]["residual_metric"]
        rows[str(d)] = {
            "d": d, "r": d * d,
            "best_residual_metric": rval,
            "verify_ensemble": c["verify_ensemble"],
            "F_engine": c["state_consistency"]["F_engine"],
            "grad_norm_engine": c["state_consistency"]["grad_norm_engine"],
            "min_eig_beta": c["beta_eig_min"],
            "min_eig_rho": c["rho_eig_min"],
            "sum_residual": c["verify_ensemble"]["sum_residual"],
            "uniform_floor_exact": m["uniform_mc_exact"],
            "uniform_dev_max_fro_beta_minus_rho_over_49": m["max_fro_beta_minus_rho_over_49"],
            "uniform_dev_max_abs_beta_minus_rho_over_49": m["max_abs_beta_minus_rho_over_49"],
            "rho_eigen_spread": m["rho_eigen_spread_max_minus_min"],
            "init_vs_best_uniform_trend": m.get("init_vs_best_uniform_trend"),
            "uniform_direction_dF_dt": m["dF_dt_uniform_analytic"],
            "uniform_direction_is_descent": m["negative_derivative_is_descent"],
            "ambient_beta_gradient_fro_norm": m["ambient_beta_gradient_fro_norm"],
            "seed_residual_cross": (seeds["d"][str(d)]["verify_seed"]["cross_product_fro_max"]
                                    if d <= 6 else seeds7["verify_seed"]["cross_product_fro_max"]),
            "init_cleaned_residual": (init[str(d)]["mc"] if d <= 6 else init7["mc"]),
            "run_stop_reason": r["stop_reason"],
            "run_best_iter": r["best_iter"],
            "run_elapsed_s": r["elapsed_s"],
            "run_history_points": len(r["history"]),
            "best_npz": c["npz"],
            "best_npz_sha256": c["npz_sha256"],
            "best_arrays_npz": c["arrays_npz"],
            "best_arrays_npz_sha256": c["arrays_npz_sha256"],
            "witness_below_1e-12": c["is_exact_m11_witness"],
            "status": status_text[d],
        }
    residuals = {int(d): rows[d]["best_residual_metric"] for d in rows}
    best_d = min(residuals, key=residuals.get)
    best_original = min((residuals[d] for d in (4, 5, 6)))
    summary = {
        "agent": "qd-p2-w02", "pod": "pod2_quantum_lower",
        "candidate_table": rows,
        "best_residual_overall": residuals[best_d],
        "best_residual_overall_d": best_d,
        "best_residual_original_d4_d5_d6": best_original,
        "uniform_floor_formula": "mc_uniform(r) = sqrt(r)/(49*r)^2 = 1/(2401*r^(3/2)) for beta_i^u = I/(49r), rho = I/r",
        "uniform_floors": {"16": 1.0 / (2401 * 16 ** 1.5),
                           "25": 1.0 / (2401 * 25 ** 1.5),
                           "36": 1.0 / (2401 * 36 ** 1.5),
                           "49": 1.0 / (2401 * 49 ** 1.5)},
        "verdict": ("No m=11 witness; no residual < 1e-12 (all best residuals ~1.6e-6..6.5e-6). "
                    "d=4 is the trivial uniform-floor artifact rho=I/16, beta=I/784. "
                    "d=5,6,7 are weakly non-uniform but the exact uniform ensemble is a descent "
                    "direction from each (and uniform_dev / rho eigen spread decrease from init to best), "
                    "so they are drifting toward the uniform floor, not genuine local minima. "
                    "alpha*(C7^2) remains in {10,11}."),
    }
    CP.write_json(CP.OUT / "summary.json", summary)

    # manifest of artifacts
    files = []
    for p in sorted(CP.AGENT.rglob("*")):
        if p.is_file() and p.name != "MANIFEST.json":
            files.append({"path": str(p.relative_to(CP.AGENT)),
                          "bytes": p.stat().st_size,
                          "sha256": CP.sha_file(p)})
    CP.write_json(CP.OUT / "MANIFEST.json",
                  {"agent": "qd-p2-w02", "files": files,
                   "n_files": len(files)})

    scripts = [f["path"] for f in files if f["path"].startswith("scripts/")]
    outputs = [f["path"] for f in files if f["path"].startswith("outputs/")]
    notes = [
        "Corrected site-dependent Gc = D^{-1/2} E_r[newidx]^T L0 E_r[newidx] D^{-1/2} independently reconstructed for r=16,25,36,49 from the degree-3 SCS p=0.0005 pseudo-moment; r=16 matches prior W07 G_direct to 3.1e-18.",
        "Feasible PSD-factor manifold: V_i in St(49r,r), L on ||L||_F=1, beta_i^u = L V_i^{u*} V_i^u L^dag, rho=L L^dag. PSD and equal message sums hold by construction to ~1e-16; analytic Riemannian gradient verified against finite differences (test_engine.json, d=4 FD rel err ~2e-5).",
        "d=4/r=16 converged to the trivial UNIFORM-FLOOR ARTIFACT: rho=I/16, beta=I/784, max deviation 1.18e-10; residual 6.507705288e-6 = 1/(2401*16^{3/2}). Do NOT treat as a genuine non-uniform code.",
        "d=5/r=25, d=6/r=36 (and d=7/r=49) are weakly non-uniform arrays; verified by common/c7sq.verify_ensemble with residual_metric 3.933557e-6, 2.277418e-6, 1.638785e-6; min eig beta ~ -5e-19..-8e-19 (numerical zero), sum residual ~1e-16.",
        "Uniform direction test: at each of d=5,6,7 the exact feasible straight path beta(t)=(1-t)beta+t*I/(49r), rho(t)=(1-t)rho+t*I/r gives F(t) monotonically decreasing to the uniform value, with analytic dF/dt at t=0 = -1.04e-7 (d5), -3.58e-8 (d6), -2.11e-8 (d7). uniform_dev and rho eigen spread decrease from init to best. So these are not genuine local minima; they drift toward the uniform floor 1/(2401*r^{3/2}).",
        "Uniform floor values: r=25 -> 3.331945e-6, r=36 -> 1.928209e-6, r=49 -> 1.214266e-6. The uniform family residual can be made numerically small by taking huge r, but its products are never exactly zero; it is NOT an exact zero-error code or a <1e-12 witness claim.",
        "No m=11 povm_code manifest produced; no exact Q(zeta7) lift attempted because every residual is >1e-6 (six orders above 1e-12). alpha*(C7^2) remains in {10,11}.",
        "All runs wrote only under runs/round1/pod2_quantum_lower/agents/qd-p2-w02/; prior campaign read-only; no git, no installs, CUDA_VISIBLE_DEVICES=''.",
    ]
    submission = {
        "agent": "qd-p2-w02",
        "pod": "pod2_quantum_lower",
        "assignment": "Riemannian L-BFGS on corrected site-dependent Gc PSD-factor manifold",
        "claim": ("Corrected Gc seeds at d=4,5,6,7 (r=16,25,36,49) polished by Riemannian L-BFGS on a PSD-factor manifold with equal message sums by construction. "
                  "Best verified residual_metric: d4 6.507705e-6 (trivial uniform artifact), d5 3.933557e-6, d6 2.277418e-6, d7/r49 1.638785e-6. "
                  "No <1e-12 witness, no m=11 code; d5/d6/d7 weakly non-uniform but the uniform ensemble is a descent direction (drifting to uniform floors). alpha*(C7^2) remains {10,11}."),
        "status": ("numerical near-candidates only; d4 = uniform-floor artifact; d5/d6/d7 = weakly non-uniform iterates not stationary local minima; "
                   "NO m=11 witness; NO residual <1e-12; alpha*(C7^2) in {10,11} unchanged"),
        "best_residual": residuals[best_d],
        "best_residual_details": {
            "overall_best_d": best_d, "overall_best_r": best_d * best_d,
            "original_assigned_d4_d5_d6_best_residual": residuals[6],
            "per_d_residual_metric": {str(k): v for k, v in residuals.items()},
            "uniform_floor_by_r": summary["uniform_floors"],
            "note": "d7/r49 1.638785e-6 is the overall best saved; among original r=16/25/36 the best non-uniform is d6 2.277418e-6; d4 6.507705e-6 is the trivial uniform artifact."
        },
        "scripts": scripts,
        "outputs": outputs,
        "files": [f["path"] for f in files],
        "notes": notes,
    }
    CP.write_json(CP.AGENT / "submission.json", submission)
    print("wrote summary.json, MANIFEST.json, submission.json; best_residual=", residuals[best_d],
          "per_d=", residuals)


if __name__ == "__main__":
    main()
