#!/usr/bin/env python3
"""qd-p2-w03 step 9: exact rational uniform-family certificate, final residual
table, and uniform-distance analysis of the saved candidates."""
from __future__ import annotations

import json
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w03lib as L

getcontext().prec = 60


def load_json(p):
    with open(p, "r") as fh:
        return json.load(fh)


def exact_uniform_check(r):
    """Exact rational statements for rho=I/r, beta_i^u=I/(49 r)."""
    beta_diag = Fraction(1, 49 * r)
    rho_diag = Fraction(1, r)
    sum_exact = (49 * beta_diag == rho_diag)
    trace_exact = (r * rho_diag == 1)
    # beta_i^u beta_j^v = beta_diag^2 I_r  (nonzero diagonal)
    prod_diag = beta_diag * beta_diag
    prod_nonzero_exact = bool(prod_diag != 0)
    cross_sq_exact = r * prod_diag * prod_diag  # ||beta_diag^2 I_r||_F^2
    # sqrt(cross_sq_exact) in high-precision decimal
    cross_dec = (Decimal(cross_sq_exact.numerator) /
                 Decimal(cross_sq_exact.denominator)).sqrt()
    return {
        "r": r,
        "beta_diag_fraction": str(beta_diag),
        "rho_diag_fraction": str(rho_diag),
        "sum_u_beta_equals_rho_exact": bool(sum_exact),
        "trace_rho_one_exact": bool(trace_exact),
        "beta_psd_exact": True,
        "cross_product_diagonal_fraction": str(prod_diag),
        "cross_product_nonzero_exact": prod_nonzero_exact,
        "cross_fro_sq_fraction": str(cross_sq_exact),
        "cross_fro_60digits": str(cross_dec),
        "F_uniform_60digits": str(Decimal(24255) * cross_dec * cross_dec),
        "fits_1e-12_witness_condition": False,
        "note": ("uniform ensemble is exactly feasible (PSD, exact sums, trace 1) "
                 "but has strictly nonzero cross products; never a code"),
    }


def main():
    summary = {"agent": "qd-p2-w03", "step": "summary_exact"}
    # ---------------- exact uniform-family certificate --------------------
    summary["exact_uniform"] = {str(r): exact_uniform_check(r) for r in (4, 9, 16, 25, 36, 49, 64)}

    s02 = load_json(L.REPORTS / "s02_reconstruct_baseline.json")
    s04 = load_json(L.REPORTS / "s04_prepare_seeds.json")
    s05_d4 = load_json(L.REPORTS / "s05_lbfgs_gc_d4_lbfgs.json")
    s05_d5 = load_json(L.REPORTS / "s05_lbfgs_gc_d5_cont.json")
    s05_d6 = load_json(L.REPORTS / "s05_lbfgs_gc_d6_cont.json")
    s05_pd6 = load_json(L.REPORTS / "s05_lbfgs_polished_d6_lbfgs.json")
    s08 = load_json(L.REPORTS / "s08_escape_tests.json")
    unif = load_json(L.REPORTS / "uniform_identity_check.json")

    # ---------------- final candidate table --------------------------------
    rows = []
    # raw Gc seeds
    for d, r in ((4, 16), (5, 25), (6, 36)):
        g = s02["gc"][str(d)]["verify_ensemble"]
        p = s04["seeds"][f"gc_d{d}"]
        rows.append({
            "tag": f"gc_d{d}_raw_normalized",
            "r": r,
            "cross_product_fro_max": g["cross_product_fro_max"],
            "sum_residual": g["sum_residual"],
            "min_eig_beta": g["min_eig_beta"],
            "min_eig_rho": g["min_eig_rho"],
            "F": s02["gc"][str(d)]["F"],
            "stage": "Gc reconstruction before PSD repair",
            "feasible_numeric_1e-12": False,
        })
        rows.append({
            "tag": f"gc_d{d}_repaired_regularized_seed",
            "r": r,
            "cross_product_fro_max": p["cross_from_p"],
            "sum_residual": p["sum_from_p"],
            "F": p["F_from_p"],
            "grad_norm": p["grad_norm"],
            "stage": "Dykstra PSD/equal-sum repair + 1e-9 identity regularization",
            "feasible_numeric_1e-12": False,
        })
    for tag, r, rep, name in (
        ("lbfgs_gc_d4_lbfgs", 16, s05_d4, "Gc d=4 L-BFGS-B F-minimization"),
        ("lbfgs_gc_d5_cont", 25, s05_d5, "Gc d=5 L-BFGS-B F-minimization (checkpoint + continuation)"),
        ("lbfgs_gc_d6_cont", 36, s05_d6, "Gc d=6 L-BFGS-B F-minimization (checkpoint + continuation)"),
        ("lbfgs_polished_d6_lbfgs", 36, s05_pd6, "prior W06 polished_d6 (uniform artifact) L-BFGS-B"),
    ):
        v = rep["final"]["verify_ensemble"]
        rows.append({
            "tag": tag, "r": r,
            "cross_product_fro_max": v["cross_product_fro_max"],
            "sum_residual": v["sum_residual"],
            "min_eig_beta": v["min_eig_beta"],
            "min_eig_rho": v["min_eig_rho"],
            "F": rep["final"]["F"],
            "stage": name,
            "feasible_numeric_1e-12": bool(v["feasible_numeric_1e-12"]),
        })
    # verify final arrays again + uniform distances
    final_analysis = {}
    floor = {}
    for r in (16, 25, 36):
        floor[str(r)] = {
            "cross_floor": float(Decimal(1) / (Decimal(2401) * Decimal(r) * Decimal(r).sqrt())),
            "F_floor": float(Decimal(24255) / (Decimal(2401) ** 2 * Decimal(r) ** 3)),
        }
    for tag in ("lbfgs_gc_d4_lbfgs", "lbfgs_gc_d5_resume", "lbfgs_gc_d5_cont",
                "lbfgs_gc_d6_resume", "lbfgs_gc_d6_cont", "lbfgs_polished_d6_lbfgs"):
        with np.load(L.ARRAYS / f"{tag}.npz") as z:
            rho = np.asarray(z["rho"], dtype=np.complex128)
            b = np.asarray(z["betas"], dtype=np.complex128)
        r = b.shape[2]
        unif_b = rho[None, None, :, :] / 49.0
        fm = L.fast_metrics(b)
        ver = L.c7sq.verify_ensemble(rho, b)
        er = np.linalg.eigvalsh(L.herm(rho))
        floor_c = floor[str(r)]["cross_floor"]
        final_analysis[tag] = {
            "r": r,
            "verify_cross": ver["cross_product_fro_max"],
            "verify_sum": ver["sum_residual"],
            "verify_min_eig_beta": ver["min_eig_beta"],
            "verify_min_eig_rho": ver["min_eig_rho"],
            "F": fm["F"],
            "dev_abs_beta_minus_rho_over_49": float(np.max(np.abs(b - unif_b))),
            "dev_rel_beta_minus_rho_over_49": float(
                np.linalg.norm(b - unif_b) / np.linalg.norm(b)),
            "rho_max_abs_dev_from_1_over_r": float(np.max(np.abs(er - 1.0 / r))),
            "rho_min_eig": float(er.min()),
            "rho_max_eig": float(er.max()),
            "cross_uniform_at_current_rho": float(np.linalg.norm(rho @ rho, "fro") / 2401.0),
            "full_rank_uniform_floor_cross": floor_c,
            "F_over_full_rank_uniform_floor": fm["F"] / floor[str(r)]["F_floor"],
            "feasible_numeric_1e-12": bool(ver["feasible_numeric_1e-12"]),
        }
    summary["final_candidate_table"] = rows
    summary["uniform_floors"] = floor
    summary["final_candidate_analysis"] = final_analysis

    # ---------------- uniform artifact check (prior polished + gns_norm) ---
    summary["prior_uniform_artifact"] = unif

    # ---------------- baseline comparison ----------------------------------
    summary["baseline_w06_polished"] = {
        str(d): {
            "cross": s02["polished_w06"][str(d)]["verify_ensemble"]["cross_product_fro_max"],
            "F": s02["polished_w06"][str(d)]["F"],
            "sum": s02["polished_w06"][str(d)]["verify_ensemble"]["sum_residual"],
            "min_eig_beta": s02["polished_w06"][str(d)]["verify_ensemble"]["min_eig_beta"],
            "min_eig_rho": s02["polished_w06"][str(d)]["verify_ensemble"]["min_eig_rho"],
        } for d in (4, 5, 6)
    }

    # ---------------- escape tests summary ----------------------------------
    summary["escape_tests"] = {
        "fd_r16": s08["fd_r16"],
        "uniform_r16_F_over_floor": s08["uniform_r16"]["F_ratio_to_floor"],
        "multistart": {k: {"final_F": v["final_F"], "final_cross": v["final_cross"],
                           "F_over_floor": v["F_over_floor"],
                           "below_floor": v["below_floor"]}
                       for k, v in s08["multistart"].items()},
        "subspace_SLSQP": s08["subspace"]["SLSQP"],
        "subspace_trust_constr": s08["subspace"]["trust-constr"],
        "random_curvature_all_positive": all(
            row["mean_minus_floor"] > 0 for row in s08["uniform_random_curvature"]),
    }

    summary["headline"] = {
        "any_witness_below_1e-12": False,
        "best_residual_overall": min(
            [r["cross_product_fro_max"] for r in rows if r.get("cross_product_fro_max")] +
            [final_analysis[t]["verify_cross"] for t in final_analysis]),
        "best_nontrivial_Gc": {
            "d4_lbfgs": final_analysis["lbfgs_gc_d4_lbfgs"]["verify_cross"],
            "d5_lbfgs_cont": final_analysis["lbfgs_gc_d5_cont"]["verify_cross"],
            "d6_lbfgs_cont": final_analysis["lbfgs_gc_d6_cont"]["verify_cross"],
        },
        "conclusion": ("L-BFGS-B F-minimization from the nonuniform corrected Gc seeds "
                       "descends toward the trivial uniform ensemble beta_i^u=rho/49; "
                       "d4 converged to rho=I/16 with cross=6.507705e-6 equal to the exact "
                       "uniform floor 1/(16^{3/2}*2401). d5/d6 final cross 3.732753e-6 / "
                       "2.124408e-6 are above their full-rank uniform floors but still on the "
                       "uniform-family trajectory. No <1e-12 candidate, no m=11 code."),
    }
    L.write_json(L.REPORTS / "s09_summary_exact.json", summary)
    L.write_json(L.OUT / "SUMMARY.json", summary)
    print(json.dumps(summary["headline"], indent=2))
    for row in rows:
        print(row["tag"], "r=", row["r"], "cross=", "%.6e" % row["cross_product_fro_max"],
              "sum=", "%.2e" % row["sum_residual"], "F=", "%.6e" % row["F"])


if __name__ == "__main__":
    main()
