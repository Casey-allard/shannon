#!/usr/bin/env python3
"""Audit prior round-1 r=7,8 candidates (rank-one K=1 and block-frame K=r)
against the shared exact definitions in c7sq.py. Read-only on prior data."""
from __future__ import annotations
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c7sq

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
R1L = (ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
       "runs/round1/pod4_quantum_alpha/lower/agents")
OUT = HERE.parent / "outputs" / "audit"
OUT.mkdir(parents=True, exist_ok=True)


def residual_fast(rho, betas):
    rs = c7sq.verify_ensemble(rho, betas)
    return rs


def audit_candidate(tag, path, r):
    with np.load(path, allow_pickle=True) as z:
        keys = list(z.files)
        if "betas" in keys:
            betas = np.asarray(z["betas"], dtype=np.complex128)
            if "rho" in keys:
                rho = np.asarray(z["rho"], dtype=np.complex128)
            else:
                rho = betas[0].sum(axis=0)
        elif "W" in keys:
            W = np.asarray(z["W"], dtype=np.complex128)
            rho, betas = c7sq.frame_to_betas(W)
        elif "Q" in keys and "lam" in keys:
            Q = np.asarray(z["Q"], dtype=np.complex128)
            lam = np.asarray(z["lam"], dtype=np.float64)
            W = Q * lam[None, None, :]
            rho, betas = c7sq.frame_to_betas(W)
        else:
            raise ValueError(f"no usable arrays in {path}: {keys}")
    # Hermitianise exactly for the audit? No: audit the saved arrays as-is.
    rs = c7sq.verify_ensemble(rho, betas)
    rec = {"tag": tag, "path": str(path), "r": int(r), "keys": keys,
           "rho_trace_re": float(np.trace(rho).real),
           "residual_metric": rs["residual_metric"],
           "cross_product_fro_max": rs["cross_product_fro_max"],
           "sum_residual": rs["sum_residual"],
           "min_eig_beta": rs["min_eig_beta"],
           "min_eig_rho": rs["min_eig_rho"],
           "hermiticity_beta_max": rs["hermiticity_beta_max"],
           "feasible_numeric_1e-12": rs["feasible_numeric_1e-12"]}
    return rec


def main():
    recs = []
    cands = []
    for r in (7, 8):
        for kind in ("K1", "K4", "K7" if r == 7 else "K8"):
            for init in ("random", "warm"):
                p = R1L / "lq-p4l-w11/outputs/arrays" / f"blockframe_r{r}_{kind}_{init}_seed*.npz"
                g = sorted(p.parent.glob(p.name))
                for q in g:
                    # W11 arrays store A=Q_i^*Q_i and betas; also reconstruct W if needed.
                    cands.append((f"w11_r{r}_{kind}_{init}", q, r))
    for r in (7, 8):
        for q in sorted((R1L / "lq-p4l-w08/outputs/best_arrays").glob(f"best_r{r}_*.npz")):
            cands.append((f"w08_r{r}_{q.stem}", q, r))
        cands.append((f"w01_r{r}_best", R1L / "lq-p4l-w01/outputs/best_frames" / f"r{r:02d}_best.npz", r))
    cands.append(("w02_r8_K1", R1L / "lq-p4l-w02/outputs/block_frame/r8_K1_random_s0_best.npz", 8))
    cands.append(("w02_r8_K8", R1L / "lq-p4l-w02/outputs/block_frame/r8_K8_random_s0_best.npz", 8))
    for tag, p, r in cands:
        try:
            rec = audit_candidate(tag, p, r)
        except Exception as e:  # noqa: BLE001
            rec = {"tag": tag, "path": str(p), "error": str(e)}
        recs.append(rec)
        print(json.dumps(rec), flush=True)
    with open(OUT / "prior_r7_r8_audit.json", "w") as f:
        json.dump(recs, f, indent=2)
    ok = [x for x in recs if "residual_metric" in x]
    ok.sort(key=lambda x: x["residual_metric"])
    print("\nBEST PRIOR r7/r8 by residual metric:")
    for x in ok[:10]:
        print(f"  {x['tag']:40s} r={x['r']} Fo? cross={x['cross_product_fro_max']:.6e} "
              f"metric={x['residual_metric']:.6e} sum={x['sum_residual']:.2e} "
              f"minEig={x['min_eig_beta']:.2e} tr={x['rho_trace_re']:.4f}")


if __name__ == "__main__":
    main()
