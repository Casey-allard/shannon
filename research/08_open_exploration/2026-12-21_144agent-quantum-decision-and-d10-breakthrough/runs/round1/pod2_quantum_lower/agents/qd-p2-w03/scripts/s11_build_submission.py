#!/usr/bin/env python3
"""qd-p2-w03 step 11: re-verify final candidates with common.verify_ensemble and
assemble submission.json (reproducible)."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w03lib as L


def load(p):
    with open(p, "r") as fh:
        return json.load(fh)


def main():
    here = Path(__file__).resolve().parent.parent
    os.chdir(here)
    rep = load("outputs/reports/s09_summary_exact.json")
    unif = load("outputs/reports/uniform_identity_check.json")

    final_tags = ["lbfgs_gc_d4_lbfgs", "lbfgs_gc_d5_cont",
                  "lbfgs_gc_d6_cont", "lbfgs_polished_d6_lbfgs"]
    verified = {}
    for tag in final_tags:
        with np.load(f"outputs/arrays/{tag}.npz") as z:
            rho = np.asarray(z["rho"], dtype=np.complex128)
            b = np.asarray(z["betas"], dtype=np.complex128)
        v = L.c7sq.verify_ensemble(rho, b)
        an = rep["final_candidate_analysis"][tag]
        if tag == "lbfgs_gc_d4_lbfgs":
            cls = "uniform-floor artifact (converged to rho=I/r, beta=rho/49)"
        elif tag == "lbfgs_polished_d6_lbfgs":
            cls = "trivial uniform artifact (rho rank 33, beta=rho/49)"
        else:
            cls = "weakly non-uniform candidate, still descending toward uniform-family floor"
        verified[tag] = {
            "r": int(an["r"]),
            "cross_product_fro_max": v["cross_product_fro_max"],
            "sum_residual": v["sum_residual"],
            "min_eig_beta": v["min_eig_beta"],
            "min_eig_rho": v["min_eig_rho"],
            "F": an["F"],
            "residual_metric": v["residual_metric"],
            "feasible_numeric_1e-12": bool(v["feasible_numeric_1e-12"]),
            "dev_abs_beta_minus_rho_over_49": an["dev_abs_beta_minus_rho_over_49"],
            "dev_rel_beta_minus_rho_over_49": an["dev_rel_beta_minus_rho_over_49"],
            "full_rank_uniform_floor_cross": an["full_rank_uniform_floor_cross"],
            "F_over_full_rank_uniform_floor": an["F_over_full_rank_uniform_floor"],
            "classification": cls,
        }
        print(tag, v["cross_product_fro_max"], v["sum_residual"],
              v["feasible_numeric_1e-12"], flush=True)

    all_files = []
    for root, dirs, fnames in os.walk("."):
        dirs.sort()
        for fn in sorted(fnames):
            rel = os.path.normpath(os.path.join(root, fn))
            if rel.startswith("./"):
                rel = rel[2:]
            all_files.append(rel)
    all_files = sorted(all_files)
    files = [f for f in all_files if f != "outputs/MANIFEST.json"]
    outputs = [f for f in files if f.startswith("outputs/")]
    scripts = [f for f in files if f.startswith("scripts/")]

    sub = {
        "agent": "qd-p2-w03",
        "pod": "pod2_quantum_lower",
        "assignment": "L-BFGS / trust-constr high-precision polish of Gc and d6 lead",
        "claim": (
            "Reconstructed corrected site-dependent GNS Gc seeds d=4,5,6 (r=16,25,36; r=16 matches lead "
            "gns_r16_correct to 0.0); built an exact-sum PSD POVM parameterisation (X=LL^H, A=S^-1/2 X S^-1/2, "
            "beta=D A D, lam=softmax(theta), rho=diag(lam)) with analytic gradients verified by finite differences "
            "(r=3 rel err 5e-9..1.6e-7, r=16 rel err 1.8e-9..1.1e-8) and ran L-BFGS-B. Gc d=4 converges to the "
            "trivial uniform ensemble rho=I16/16, beta=rho/49: verified cross 6.5077052460e-6 equals exact uniform "
            "floor 1/(16^1.5*2401)=6.5077051229e-6 (F/floor 1.000000000000005, dev_rel 7.05e-8). Gc d=5/d=6 final "
            "verified cross 3.7327529113e-6 / 2.1244076850e-6 (F/floor 1.0865 / 1.0662) are still weakly non-uniform "
            "(dev_rel 0.2165 / 0.1901) and monotonically descending toward the uniform-family floors 3.331945e-6 / "
            "1.928209e-6. Prior W06/lead polished_d4/d5/d6 and gns_norm_d4/d5/d6 are the trivial uniform artifact "
            "beta_i^u=rho/49 (max abs dev <=4.4e-14; residual=||rho^2||_F/2401); our L-BFGS on polished_d6 reaches "
            "the rank-33 uniform floor 2.1970347700e-6. Max-focused IRLS stalled at 9.04e-6 (> uniform floor); "
            "perturbed multistarts around uniform and SLSQP/trust-constr on a 24-dim feasible subspace return to the "
            "uniform floor (no negative-curvature escape found). NO residual <1e-12, NO m=11 code, NO povm_code "
            "manifest; alpha*(C7 strong-square) in {10,11} unchanged."
        ),
        "status": "numerical near-candidates only; no m=11 witness; uniform-family artifact identified",
        "best_residual": float(verified["lbfgs_gc_d6_cont"]["cross_product_fro_max"]),
        "best_residual_note": (
            "best verified residual_metric=2.1244076850e-6 at Gc d6 r=36 (lbfgs_gc_d6_cont); still ~2.1e6 "
            "times above 1e-12; it is a weakly non-uniform candidate still descending toward the uniform-family "
            "floor 1.9282089253e-6, not a code."
        ),
        "scripts": scripts,
        "outputs": outputs,
        "files": ["README.md", "submission.json"] + files,
        "verified_final_candidates": verified,
        "headline_residuals": rep["headline"],
        "uniform_floor_values": rep["uniform_floors"],
        "uniform_floor_formula": (
            "uniform beta_i^u=rho/49 => product rho^2/2401 => cross=||rho^2||_F/2401, minimized at "
            "rho=I_r/r giving 1/(r^(3/2)*2401); F=24255*cross^2"
        ),
        "uniform_artifact_verification": {
            "polished_d4_maxabs_beta_minus_rho_over_49": unif["polished_d4"]["maxabs_beta_minus_rho_over_49"],
            "polished_d5_maxabs_beta_minus_rho_over_49": unif["polished_d5"]["maxabs_beta_minus_rho_over_49"],
            "polished_d6_maxabs_beta_minus_rho_over_49": unif["polished_d6"]["maxabs_beta_minus_rho_over_49"],
            "gns_norm_d4_maxabs": unif["gns_norm_d4"]["maxabs_beta_minus_rho_over_49"],
            "gns_norm_d5_maxabs": unif["gns_norm_d5"]["maxabs_beta_minus_rho_over_49"],
            "gns_norm_d6_maxabs": unif["gns_norm_d6"]["maxabs_beta_minus_rho_over_49"],
            "exact_rational_r16_r25_r36": "outputs/reports/s09_summary_exact.json exact_uniform",
        },
        "notes": [
            "All final candidates independently verified with PRIOR/common/c7sq.py verify_ensemble; feasible_numeric_1e-12=False for every candidate.",
            "No exact lift to Q(zeta7) attempted because no candidate is below the 1e-12 numerical witness threshold.",
            "Saved candidate manifests under outputs/candidates are c7sq.save_candidate array manifests marked witness:false, NOT verifier povm_code manifests.",
            "Gc raw d5/d6 have tiny negative eigenvalues (-2.763e-6, -1.925e-6); Dykstra PSD/equal-sum repair + 1e-9 identity regularization used before packing into softmax POVM parameters. Original-frame arrays saved.",
            "d5/d6 runs were interrupted by harness restart after checkpointing; checkpoints audited (s06) then continued to final values (s05 --init-ckpt).",
            "np.longdouble is 8-byte float64 on this arm64 host; no mpmath/gmpy2/sympy/flint installed. Exact Fraction/60-digit Decimal used for uniform-floor certificate only.",
            "No global minimality claim for the uniform floor; only local basin/trajectory and uniform-ansatz exact statement.",
            "Read-only inputs only; writes confined to this agent directory.",
        ],
        "falsifier": (
            "Any explicit (rho, betas) with c7sq.verify_ensemble residual_metric < 1e-12 and PSD/trace/sum "
            "checks would contradict the no-witness statement; none found."
        ),
    }
    with open("submission.json", "w") as fh:
        json.dump(sub, fh, indent=2)
    print("submission written; best_residual", sub["best_residual"], "n_files", len(sub["files"]))


if __name__ == "__main__":
    main()
