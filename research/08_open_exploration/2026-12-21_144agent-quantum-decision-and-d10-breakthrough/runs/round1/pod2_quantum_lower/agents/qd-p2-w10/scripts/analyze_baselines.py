#!/usr/bin/env python3
"""Diagnostic: compare PRIOR best residuals with the completely depolarising
POVM beta_i^u = I_r/(49r), rho=I_r/r at the same rank r.

Its exact verify_ensemble residual metric is
    residual_metric = cross_product_fro_max = sqrt(r)/(49 r)^2
                     = 1/(49^2 r^{3/2})
(sum residual = 0, all eigenvalues > 0).  Writes
outputs/trivial_baseline_comparison.json.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
PRIOR = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
         "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
         "runs/round2/pod4_lower_round2")
sys.path.insert(0, os.path.join(PRIOR, "common"))
import c7sq  # noqa: E402


def trivial_verify(r):
    rho = np.eye(r, dtype=np.complex128) / r
    betas = np.tile(np.eye(r, dtype=np.complex128)[None, None, :, :] / (49.0 * r),
                    (11, 49, 1, 1))
    return c7sq.verify_ensemble(rho, betas)


def main():
    with open(os.path.join(OUT, "prior_scan.json")) as fh:
        scan = json.load(fh)
    rows = []
    for rstr, rec in scan["best_by_rank"].items():
        r = int(rstr)
        triv = float(np.sqrt(r) / (49.0 * r) ** 2)
        prior = rec["residual_metric"]
        rows.append({
            "r": r, "prior_best_residual": prior,
            "prior_path": rec["path"],
            "trivial_depolarising_residual": triv,
            "ratio_prior_over_trivial": prior / triv,
            "prior_worse_than_trivial": bool(prior >= triv * (1 - 1e-12)),
        })
    # independent numerical confirmation for two ranks (r=5 and r=9)
    confirm = {}
    for r in (5, 9):
        v = trivial_verify(r)
        confirm[str(r)] = {k: float(v[k]) for k in
                           ("sum_residual", "cross_product_fro_max", "residual_metric",
                            "min_eig_rho", "min_eig_beta", "hermiticity_rho",
                            "hermiticity_beta_max")}
        confirm[str(r)]["formula"] = float(np.sqrt(r) / (49.0 * r) ** 2)
        confirm[str(r)]["diff_formula"] = abs(confirm[str(r)]["cross_product_fro_max"]
                                             - confirm[str(r)]["formula"])
    out = {"rows": rows, "numerical_confirmation": confirm,
           "conclusion": ("At every rank r>=3 with a prior saved rho+betas best array, "
                          "the prior 'best' residual is >= the completely depolarising "
                          "POVM residual 1/(49^2 r^{3/2}) (up to the r=3 rounding at 1e-12); "
                          "the prior near-candidates are therefore not meaningful "
                          "progress toward an m=11 code, only near the trivial mixed POVM.")}
    with open(os.path.join(OUT, "trivial_baseline_comparison.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    for row in rows:
        print(f"r={row['r']:2d} prior={row['prior_best_residual']:.4e} "
              f"trivial={row['trivial_depolarising_residual']:.4e} "
              f"ratio={row['ratio_prior_over_trivial']:.4f}")
    print("confirmation", confirm)


if __name__ == "__main__":
    main()
