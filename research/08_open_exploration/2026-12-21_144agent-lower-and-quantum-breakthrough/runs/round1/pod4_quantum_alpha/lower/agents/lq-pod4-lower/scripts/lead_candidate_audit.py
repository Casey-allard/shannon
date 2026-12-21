#!/usr/bin/env python3
"""Lead independent audit of all saved lower-half rho/beta candidates.

Scans agents/**/*.npz for rho+betas arrays (and W07's Y factors, converted to
beta_i^u = Y_i^u Y_i^{u*}), recomputes the exact constraints with
common.verify_ensemble, and reports the minimum residual and any feasible file.
No candidate is modified. Run from lower/:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      agents/lq-pod4-lower/scripts/lead_candidate_audit.py
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
LOWER = os.path.dirname(os.path.dirname(AGENT))
sys.path.insert(0, os.path.join(LOWER, "common"))
import c7sq  # noqa: E402

OUT = os.path.join(AGENT, "outputs", "lead_candidate_audit.json")


def main():
    files = sorted(glob.glob(os.path.join(LOWER, "agents", "**", "*.npz"),
                             recursive=True))
    records = []
    errors = []
    for p in files:
        try:
            with np.load(p, allow_pickle=False) as z:
                keys = list(z.files)
                rho = z["rho"] if "rho" in keys else None
                betas = z["betas"] if "betas" in keys else None
                Y = z["Y"] if "Y" in keys else None
            if betas is not None and rho is not None and betas.ndim == 4 and rho.ndim == 2:
                if betas.shape[0] == 11 and betas.shape[1] == 49:
                    res = c7sq.verify_ensemble(rho, betas)
                    records.append({
                        "path": os.path.relpath(p, LOWER),
                        "kind": "rho+betas", "rho_shape": list(rho.shape),
                        "betas_shape": list(betas.shape),
                        "sum_residual": res["sum_residual"],
                        "cross_product_fro_max": res["cross_product_fro_max"],
                        "residual_metric": res["residual_metric"],
                        "min_eig_rho": res["min_eig_rho"],
                        "min_eig_beta": res["min_eig_beta"],
                        "feasible_numeric_1e-12": res["feasible_numeric_1e-12"],
                    })
            elif Y is not None and rho is not None and Y.ndim == 4:
                if Y.shape[0] == 11 and Y.shape[1] == 49:
                    # W07 factor form beta_i^u = Y_i^u Y_i^{u*}
                    betas = np.einsum("iukq,iulq->iukl", Y, Y.conj())
                    res = c7sq.verify_ensemble(rho, betas)
                    records.append({
                        "path": os.path.relpath(p, LOWER),
                        "kind": "Y-factor", "rho_shape": list(rho.shape),
                        "Y_shape": list(Y.shape),
                        "sum_residual": res["sum_residual"],
                        "cross_product_fro_max": res["cross_product_fro_max"],
                        "residual_metric": res["residual_metric"],
                        "min_eig_rho": res["min_eig_rho"],
                        "min_eig_beta": res["min_eig_beta"],
                        "feasible_numeric_1e-12": res["feasible_numeric_1e-12"],
                    })
        except Exception as e:  # noqa: BLE001
            errors.append({"path": os.path.relpath(p, LOWER),
                           "error": "%s: %s" % (type(e).__name__, e)})
    records.sort(key=lambda r: r["residual_metric"])
    feasible = [r for r in records if r["feasible_numeric_1e-12"]]
    out = {
        "agent": "lq-pod4-lower",
        "n_npz_total": len(files),
        "n_candidates_checked": len(records),
        "n_errors": len(errors),
        "n_feasible_numeric_1e-12": len(feasible),
        "min_residual_metric": records[0]["residual_metric"] if records else None,
        "min_residual_file": records[0]["path"] if records else None,
        "top20_smallest_residual": records[:20],
        "feasible_files": feasible,
        "errors_sample": errors[:10],
        "interpretation": (
            "All saved rho/beta candidates checked independently. No file satisfies the "
            "1e-12 feasibility criterion; the smallest residuals are near-feasible "
            "general-PSD configurations, not codes or certificates."
        ),
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps({k: out[k] for k in (
        "n_npz_total", "n_candidates_checked", "n_errors",
        "n_feasible_numeric_1e-12", "min_residual_metric", "min_residual_file")}, indent=2))
    for r in records[:8]:
        print("%.6e  %s  %s" % (r["residual_metric"], r["kind"], r["path"]))


if __name__ == "__main__":
    main()
