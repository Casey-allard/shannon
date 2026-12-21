#!/usr/bin/env python3
"""Independent re-verification of every saved qd-p2-w10 candidate with the
PRIOR shared verifier common/c7sq.verify_ensemble (read-only).

Reads outputs/arrays/*.npz, recomputes rho/betas from Q,lam as well as checking
the stored rho,betas, verifies shape conventions and exact-sum residual, and
writes outputs/final_verification.json (top tables by residual and Fo).
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import frame9 as f9  # noqa: E402

AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ARRAYS = os.path.join(OUT, "arrays")
PRIOR = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
         "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
         "runs/round2/pod4_lower_round2")
sys.path.insert(0, os.path.join(PRIOR, "common"))
import c7sq  # noqa: E402


def main():
    files = sorted(glob.glob(os.path.join(ARRAYS, "*.npz")))
    recs = []
    errors = []
    for f in files:
        tag = os.path.splitext(os.path.basename(f))[0]
        try:
            with np.load(f) as z:
                Q = np.asarray(z["Q"])
                lam = np.asarray(z["lam"])
                rho_st = np.asarray(z["rho"])
                betas_st = np.asarray(z["betas"])
            # The saved arrays are the exact-sum frame (Q,lam).  Rebuild the
            # ensemble from Q,lam with frame9 and check it against stored.
            rho, betas, Y = f9.frame_to_betas(Q, lam)
            diff_rho = float(np.max(np.abs(rho - rho_st)))
            diff_beta = float(np.max(np.abs(betas - betas_st)))
            # Independent verifier (PRIOR common/c7sq.py).
            v = c7sq.verify_ensemble(rho_st, betas_st)
            Fo = float(f9.objective_grad(Q, lam, need_grad=False)[0])
            R = float(f9.objective_grad_R(Q, lam, need_grad=False)[0])
            recs.append({
                "tag": tag, "file": os.path.basename(f),
                "K": int(Q.shape[2]), "r": int(Q.shape[-1]), "real": not np.iscomplexobj(Q),
                "Fo": Fo, "R": R,
                "sum_residual": float(v["sum_residual"]),
                "cross_product_fro_max": float(v["cross_product_fro_max"]),
                "residual_metric": float(v["residual_metric"]),
                "min_eig_rho": float(v["min_eig_rho"]),
                "min_eig_beta": float(v["min_eig_beta"]),
                "hermiticity_rho": float(v["hermiticity_rho"]),
                "hermiticity_beta_max": float(v["hermiticity_beta_max"]),
                "feasible_numeric_1e-12": bool(v["feasible_numeric_1e-12"]),
                "max_diff_rho_rebuilt_vs_stored": diff_rho,
                "max_diff_betas_rebuilt_vs_stored": diff_beta,
            })
        except Exception as e:  # noqa: BLE001
            errors.append({"tag": tag, "error": repr(e)})
    by_res = sorted(recs, key=lambda x: x["residual_metric"])
    by_Fo = sorted(recs, key=lambda x: x["Fo"])
    n_feasible = sum(1 for r in recs if r["feasible_numeric_1e-12"])
    out = {
        "n_files_checked": len(files), "n_records": len(recs), "n_errors": len(errors),
        "errors": errors,
        "n_feasible_numeric_1e-12": int(n_feasible),
        "best_residual": by_res[0] if by_res else None,
        "best_Fo": by_Fo[0] if by_Fo else None,
        "top15_by_residual": by_res[:15],
        "top15_by_Fo": by_Fo[:15],
        "all_records": recs,
    }
    with open(os.path.join(OUT, "final_verification.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("checked", len(recs), "files; errors", len(errors), "feasible", n_feasible)
    print("TOP BY RESIDUAL")
    for r in by_res[:12]:
        print(f"  {r['residual_metric']:.6e} sum={r['sum_residual']:.2e} "
              f"minEigB={r['min_eig_beta']:.2e} Fo={r['Fo']:.4e} {r['tag']}")
    print("TOP BY Fo")
    for r in by_Fo[:10]:
        print(f"  {r['Fo']:.6e} R={r['R']:.3e} res={r['residual_metric']:.4e} {r['tag']}")


if __name__ == "__main__":
    main()
