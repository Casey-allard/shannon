#!/usr/bin/env python3
"""s03: independently re-verify prior r=7 (d=7) near-candidates with the
pinned common c7sq.verify_ensemble, and save the residual survey.

Sources (read-only, prior campaign):
  prior R1 lower lq-p4l-w01/outputs/best_frames/r07_best.npz   (rank-one frame W)
  prior R1 lower lq-p4l-w11/outputs/arrays/blockframe_r7_*.npz (general block frame K=1,4,7)
  prior R1 lower lq-p4l-w06/outputs/hcov_best_r7_d*_s0.npz     (cyclic Z7 covariant frames)
Output: outputs/prior_r7_residuals.json
"""
from __future__ import annotations

import glob
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w08_lib as L  # noqa: E402

BASE = (L.PRIOR / "runs/round1/pod4_quantum_alpha/lower/agents")


def audit_one(name, rho, betas, source):
    r = L.c7sq.verify_ensemble(np.asarray(rho, dtype=np.complex128),
                               np.asarray(betas, dtype=np.complex128))
    keep = {k: r[k] for k in (
        "m", "r", "sum_residual", "cross_product_fro_max",
        "residual_metric", "min_eig_rho", "min_eig_beta",
        "hermiticity_rho", "hermiticity_beta_max", "rho_fro",
        "feasible_numeric_1e-12")}
    keep["name"] = name
    keep["source"] = source
    return keep


def main():
    out = {"description": "Prior r=7/d=7 candidates re-verified with pinned "
                          "PRIOR/common/c7sq.verify_ensemble (independent metric)",
           "candidates": []}
    # W01 r07 frame
    f = BASE / "lq-p4l-w01/outputs/best_frames/r07_best.npz"
    with np.load(f) as z:
        rho = np.asarray(z["rho"], dtype=np.complex128)
        W = np.asarray(z["W"], dtype=np.complex128)
    betas = np.einsum("iua,iub->iuab", W, W.conj())
    out["candidates"].append(audit_one("lq-p4l-w01/r07_best", rho, betas, str(f)))
    print("W01 r07_best metric", out["candidates"][-1]["residual_metric"], flush=True)

    # W11 r7 block frames
    for f in sorted(glob.glob(str(BASE / "lq-p4l-w11/outputs/arrays/blockframe_r7_*.npz"))):
        with np.load(f) as z:
            rho = np.asarray(z["rho"], dtype=np.complex128)
            betas = np.asarray(z["betas"], dtype=np.complex128)
        out["candidates"].append(
            audit_one("lq-p4l-w11/" + os.path.basename(f), rho, betas, f))
        print(os.path.basename(f), "metric", out["candidates"][-1]["residual_metric"],
              flush=True)

    # W06 hcov r7 frames
    for f in sorted(glob.glob(str(BASE / "lq-p4l-w06/outputs/hcov_best_r7_d*_s0.npz"))):
        with np.load(f) as z:
            W = np.asarray(z["W"], dtype=np.complex128)
        # W rows are conj(w); reconstruct beta_i^u = w w^*:
        betas = np.einsum("iua,iub->iuab", W.conj(), W)
        rho = betas[0].sum(axis=0)
        out["candidates"].append(
            audit_one("lq-p4l-w06/" + os.path.basename(f), rho, betas, f))
        print(os.path.basename(f), "metric", out["candidates"][-1]["residual_metric"],
              flush=True)

    metrics = [c["residual_metric"] for c in out["candidates"]]
    out["best_residual_metric"] = float(min(metrics))
    out["best_candidate"] = out["candidates"][int(np.argmin(metrics))]["name"]
    out["n_candidates"] = len(metrics)
    out["n_below_1e-12"] = int(sum(m < 1e-12 for m in metrics))
    L.save_json("prior_r7_residuals.json", out)
    print("BEST r7 metric", out["best_residual_metric"], out["best_candidate"])


if __name__ == "__main__":
    main()
