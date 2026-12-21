#!/usr/bin/env python3
"""Audit round1 read-only source candidates with round2 common.verify_ensemble."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r2lib as RT
import w11lib as WL

OUT = WL.OUT_DIR
SOURCES = {
 "w05_r5_best": RT.R1_LOWER / "lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz",
 "w05_r4_real": RT.R1_LOWER / "lq-p4l-w05/outputs/candidates/povm_4_real_best.npz",
 "w05_r3_best": RT.R1_LOWER / "lq-p4l-w05/outputs/candidates/povm_3_cplx_best.npz",
 "w02_r3_uniform": RT.R1_LOWER / "lq-p4l-w02/outputs/ap_dr/pgd_r3_uniform_s0_final.npz",
 "w02_r3_free": RT.R1_LOWER / "lq-p4l-w02/outputs/ap_dr/pgd_r3_free_s0_final.npz",
 "w11_r8_K4_best": RT.R1_LOWER / "lq-p4l-w11/outputs/arrays/blockframe_r8_K4_warm_seed20270121.npz",
 "w11_r3_K3_best": RT.R1_LOWER / "lq-p4l-w11/outputs/arrays/blockframe_r3_K3_warm_seed20265021.npz",
 "w11_r5_K5_best": RT.R1_LOWER / "lq-p4l-w11/outputs/arrays/blockframe_r5_K5_warm_seed20267221.npz",
}
def normalized_cross(beta):
    norms = np.sqrt(np.sum(np.abs(beta) ** 2, axis=(2, 3)))
    worst = 0.0
    for i in range(11):
        for j in range(i + 1, 11):
            Z = np.einsum("pac,pcb->pab", beta[i][WL.CONF_U], beta[j][WL.CONF_V], optimize=True)
            nz = np.sqrt(np.sum(np.abs(Z) ** 2, axis=(1, 2)))
            den = norms[i][WL.CONF_U] * norms[j][WL.CONF_V]
            ok = den > 0
            if np.any(ok):
                worst = max(worst, float(np.max(nz[ok] / den[ok])))
    return worst

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    recs = {}
    for name, p in SOURCES.items():
        z = np.load(p); rho = z["rho"]; beta = z["betas"]
        vc = RT.c7sq.verify_ensemble(0.5 * (rho + rho.conj().T), beta, tol=1e-12)
        bm = WL.beta_metrics(beta, rho)
        recs[name] = {
            "path": str(p), "r": int(beta.shape[2]),
            "m": int(beta.shape[0]), "nv": int(beta.shape[1]),
            "common_verify": {k: vc[k] for k in (
                "sum_residual", "cross_product_fro_max", "residual_metric",
                "hermiticity_rho", "hermiticity_beta_max", "min_eig_rho",
                "min_eig_beta", "feasible_numeric_1e-12")},
            "Fo_trace": bm["Fo_trace"],
            "normalized_cross_max": normalized_cross(beta),
            "rho_eigs": [float(x) for x in np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))],
        }
        print(name, "r", recs[name]["r"], "cross", vc["cross_product_fro_max"],
              "sum", vc["sum_residual"], "norm", recs[name]["normalized_cross_max"], flush=True)
    with open(OUT / "source_audit.json", "w") as f:
        json.dump(WL.jsonable({"description": "Round1 source candidate audit with round2 common.verify_ensemble",
                               "candidates": recs, "timestamp": time.time()}), f, indent=2)

if __name__ == "__main__":
    main()
