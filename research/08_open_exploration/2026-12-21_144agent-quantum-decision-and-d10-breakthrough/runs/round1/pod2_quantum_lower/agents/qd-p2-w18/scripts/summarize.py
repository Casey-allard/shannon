#!/usr/bin/env python3
"""Aggregate trajectories and independently re-verify every saved array."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import homotopy_lib as H
import c7sq

OUT = H.OUT_DIR


def summarize():
    H.ensure_dirs()
    trajs = []
    for f in sorted(H.TRAJ_DIR.glob("*.json")):
        with open(f) as fh:
            d = json.load(fh)
        trajs.append({
            "file": str(f.relative_to(OUT)),
            "tag": d.get("tag", f.stem),
            "d": d.get("d"), "K": d.get("K"), "mode": d.get("mode"),
            "seed": d.get("seed"), "objective": d.get("objective", "fo"),
            "schedule": d.get("schedule"), "stages": len(d.get("stages", [])),
            "steps": d.get("steps"), "final_steps": d.get("final_steps"),
            "lr": d.get("lr"), "total_sec": d.get("total_sec"),
            "init_audit": d.get("init_audit"),
            "best_stage": d.get("best_stage"), "best_w": d.get("best_w"),
            "best_audit": d.get("best_audit"),
            "final_audit": d.get("final_audit"),
            "stage_trajectory": [
                {"stage": st["stage"], "w": st["w"],
                 "Fw_start": st["Fw_start"], "Fw_best": st["Fw_best"],
                 "Fo_trace": st["Fo_trace"],
                 "G_sq_full": st.get("G_sq_full"),
                 "cross_product_fro_max": st["cross_product_fro_max"],
                 "sum_residual": st["sum_residual"],
                 "residual_metric": st["residual_metric"],
                 "min_eig_beta": st["min_eig_beta"],
                 "lam": st["lam"]}
                for st in d.get("stages", [])
            ],
        })
    arrays = []
    for f in sorted(H.ARRAY_DIR.glob("*.npz")):
        z = np.load(f)
        rho = z["rho"]
        betas = z["betas"]
        Q = z["Q"]
        theta = z["theta"]
        au = c7sq.verify_ensemble(rho, betas)
        # consistency of packed arrays vs Q,theta parametrisation
        rho2, betas2 = H.pack_ensemble(Q, theta)
        pack_err = float(max(np.max(np.abs(rho - rho2)),
                             np.max(np.abs(betas - betas2))))
        arrays.append({
            "file": str(f.relative_to(OUT)),
            "prefix": f.stem,
            "d": int(Q.shape[-1]), "K": int(Q.shape[2]),
            "m": int(Q.shape[0]),
            "residual_metric": float(au["residual_metric"]),
            "sum_residual": float(au["sum_residual"]),
            "cross_product_fro_max": float(au["cross_product_fro_max"]),
            "Fo_trace": float(au.get("Fo_trace", np.nan)) if "Fo_trace" in au else None,
            "min_eig_beta": float(au["min_eig_beta"]),
            "min_eig_rho": float(au["min_eig_rho"]),
            "hermiticity_beta_max": float(au["hermiticity_beta_max"]),
            "rho_fro": float(au["rho_fro"]),
            "feasible_numeric_1e-12": bool(au["feasible_numeric_1e-12"]),
            "pack_consistency_max_abs_err": pack_err,
        })
    arrays_sorted = sorted(arrays, key=lambda x: x["residual_metric"])
    best = arrays_sorted[0] if arrays_sorted else None
    summary = {
        "agent": "qd-p2-w18",
        "pod": "pod2_quantum_lower",
        "assignment": "Homotopy/continuation/penalty annealing for m=11 ensembles",
        "n_trajectories": len(trajs),
        "n_arrays": len(arrays),
        "n_feasible_numeric_1e-12": int(sum(a["feasible_numeric_1e-12"] for a in arrays)),
        "any_witness_below_1e-12": bool(any(a["feasible_numeric_1e-12"] for a in arrays)),
        "best_residual_array": best,
        "best_residual_metric": (best["residual_metric"] if best else None),
        "trajectories": trajs,
        "arrays": arrays_sorted,
        "honesty": ("All trajectories are numerical near-candidates only; none "
                    "satisfies the <1e-12 residual threshold, no m=11 povm_code "
                    "manifest or exact certificate is claimed, alpha*(C7^2) in {10,11} "
                    "is unchanged. Sum residual stays at machine precision because "
                    "the block-frame parametrisation enforces sum_u beta_i^u = rho "
                    "exactly; the positive floor is in the cross-product residual."),
    }
    H.write_json(OUT / "summary.json", summary)
    print(json.dumps({k: summary[k] for k in
                      ("n_trajectories", "n_arrays", "n_feasible_numeric_1e-12",
                       "any_witness_below_1e-12", "best_residual_metric")}, indent=1))
    for t in trajs:
        ba = t["best_audit"] or {}
        print(f"{t['tag']:>22s} d={t['d']} obj={t['objective']} best_res={ba.get('residual_metric'):.6e} "
              f"best_stage={t['best_stage']} final_cross={t['final_audit']['cross_product_fro_max']:.3e} "
              f"final_Fo={t['final_audit']['Fo_trace']:.4f}")
    print("best array:", best["prefix"] if best else None,
          best["residual_metric"] if best else None)
    return summary


if __name__ == "__main__":
    summarize()
