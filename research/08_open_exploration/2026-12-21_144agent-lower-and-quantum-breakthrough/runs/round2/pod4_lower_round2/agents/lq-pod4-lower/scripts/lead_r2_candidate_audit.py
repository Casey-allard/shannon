#!/usr/bin/env python3
"""Lead Round-2 candidate audit: scan every .npz under round2 agents, run
common.verify_ensemble on rho/beta(s) ensembles, report smallest residual and
any candidate feasible at 1e-12. Writes only under lead outputs."""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
R2 = os.path.dirname(os.path.dirname(AGENT))
OUT = os.path.join(AGENT, "outputs", "lead_r2_candidate_audit.json")
sys.path.insert(0, os.path.join(R2, "common"))
import c7sq  # noqa: E402


def main():
    files = sorted(glob.glob(os.path.join(R2, "agents", "**", "*.npz"), recursive=True))
    recs = []
    errs = []
    for p in files:
        try:
            with np.load(p, allow_pickle=False) as z:
                keys = list(z.files)
                rho = z["rho"] if "rho" in keys else None
                betas = None
                for k in ("betas", "beta", "effects"):
                    if k in keys:
                        betas = z[k]
                        break
                if rho is None or betas is None:
                    continue
                rho = np.asarray(rho)
                betas = np.asarray(betas)
                if rho.ndim != 2 or betas.ndim != 4:
                    continue
                if betas.shape[0] != 11 or betas.shape[1] != 49:
                    continue
                if rho.shape[0] != betas.shape[2] or rho.shape[1] != betas.shape[3]:
                    continue
                res = c7sq.verify_ensemble(rho, betas)
                rel = os.path.relpath(p, R2)
                recs.append({
                    "path": rel, "r": int(res["r"]), "m": int(res["m"]),
                    "sum_residual": res["sum_residual"],
                    "cross_product_fro_max": res["cross_product_fro_max"],
                    "residual_metric": res["residual_metric"],
                    "min_eig_rho": res["min_eig_rho"],
                    "min_eig_beta": res["min_eig_beta"],
                    "hermiticity_beta_max": res["hermiticity_beta_max"],
                    "feasible_numeric_1e-12": res["feasible_numeric_1e-12"],
                    "psd_within_1e-9": bool(res["min_eig_beta"] >= -1e-9 and res["min_eig_rho"] >= -1e-9),
                    "psd_within_1e-12": bool(res["min_eig_beta"] >= -1e-12 and res["min_eig_rho"] >= -1e-12),
                })
        except Exception as e:  # noqa: BLE001
            errs.append({"path": os.path.relpath(p, R2), "error": "%s: %s" % (type(e).__name__, e)})
    recs.sort(key=lambda x: x["residual_metric"])
    feasible = [x for x in recs if x["feasible_numeric_1e-12"]]
    psd_near = [x for x in recs if x["psd_within_1e-9"]]
    best_psd = next((x for x in recs if x["psd_within_1e-9"]), None)
    best_r16 = next((x for x in recs if x["psd_within_1e-9"] and x["r"] <= 16), None)
    out = {
        "agent": "lq-pod4-lower", "round": 2,
        "n_npz_total": len(files), "n_candidates_checked": len(recs),
        "n_errors": len(errs), "n_feasible_numeric_1e-12": len(feasible),
        "n_psd_within_1e-9": len(psd_near),
        "best_overall": best_psd,
        "best_r_le_16_psd": best_r16,
        "top25_smallest_residual": recs[:25],
        "feasible_files": feasible,
        "errors_sample": errs[:10],
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps({k: (out[k] if k not in ("top25_smallest_residual",) else None) for k in (
        "n_npz_total", "n_candidates_checked", "n_errors",
        "n_feasible_numeric_1e-12", "n_psd_within_1e-9",
        "best_overall", "best_r_le_16_psd")}, indent=2))
    print("top 12:")
    for x in recs[:12]:
        print("%.6e r=%d minb=%+.2e minrho=%+.2e psd9=%s  %s" % (
            x["residual_metric"], x["r"], x["min_eig_beta"], x["min_eig_rho"],
            x["psd_within_1e-9"], x["path"]))


if __name__ == "__main__":
    main()
