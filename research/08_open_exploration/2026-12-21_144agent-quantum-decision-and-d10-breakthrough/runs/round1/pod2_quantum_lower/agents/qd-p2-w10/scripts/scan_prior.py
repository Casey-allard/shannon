#!/usr/bin/env python3
"""Scan read-only PRIOR round-2 arrays for best feasible rho/beta near-candidates per rank.

Fast shift-convolution residual estimator (same quantities as common/c7sq.py
verify_ensemble).  Writes outputs/prior_scan.json.  Read-only on PRIOR.
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time

import numpy as np

PRIOR = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
         "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
         "runs/round2/pod4_lower_round2")
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs")
N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]
SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
SHIDX = np.zeros((len(SHIFTS), NV), dtype=np.int64)
for _si, (_d1, _d2) in enumerate(SHIFTS):
    for _u, (_a, _b) in enumerate(VERT):
        SHIDX[_si, _u] = VERT.index(((_a + _d1) % 7, (_b + _d2) % 7))
M = np.array([[1.0 if all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(VERT[u], VERT[v]))
               else 0.0 for v in range(NV)] for u in range(NV)])


def fast_metrics(rho, betas):
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, r2 = betas.shape
    sum_res = 0.0
    for i in range(m):
        sum_res = max(sum_res, float(np.max(np.abs(betas[i].sum(axis=0) - rho))))
    worst = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            # for each shift, beta_i[u] @ beta_j[u+shift]
            for si in range(len(SHIFTS)):
                B = betas[j][SHIDX[si]]
                C = np.matmul(betas[i], B)
                nrm = float(np.max(np.linalg.norm(C, axis=(1, 2))))
                if nrm > worst:
                    worst = nrm
    herr = float(np.max(np.abs(betas - np.conj(np.swapaxes(betas, -1, -2)))))
    mine = float(min(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))),
                     min(float(np.min(np.linalg.eigvalsh(0.5 * (betas[i, u] + betas[i, u].conj().T))))
                         for i in range(m) for u in range(nv))))
    return {"sum_residual": sum_res, "cross_product_fro_max": worst,
            "residual_metric": max(sum_res, worst),
            "min_eig_all": mine, "herm_beta_max": herr,
            "r": int(r), "m": int(m)}


def main():
    t0 = time.time()
    files = sorted(glob.glob(os.path.join(PRIOR, "agents", "**", "*.npz"), recursive=True))
    recs = []
    skipped = []
    for f in files:
        try:
            with np.load(f) as z:
                if "rho" in z.files and "betas" in z.files:
                    rho = np.asarray(z["rho"])
                    betas = np.asarray(z["betas"])
                    if rho.ndim == 2 and betas.ndim == 4 and betas.shape[0] == 11 and betas.shape[1] == 49:
                        met = fast_metrics(rho, betas)
                        rec = {"path": os.path.relpath(f, PRIOR), "r": met["r"],
                               "sum_residual": met["sum_residual"],
                               "cross_product_fro_max": met["cross_product_fro_max"],
                               "residual_metric": met["residual_metric"],
                               "min_eig_all": met["min_eig_all"]}
                        recs.append(rec)
                        continue
                skipped.append({"path": os.path.relpath(f, PRIOR), "reason": "no rho/betas 11x49"})
        except Exception as e:  # noqa: BLE001
            skipped.append({"path": os.path.relpath(f, PRIOR), "reason": repr(e)[:120]})
    by_r = {}
    for rec in recs:
        r = rec["r"]
        if r not in by_r or rec["residual_metric"] < by_r[r]["residual_metric"]:
            by_r[r] = rec
    out = {"n_files": len(files), "n_checked": len(recs), "n_skipped": len(skipped),
           "elapsed_s": time.time() - t0,
           "best_by_rank": {str(k): v for k, v in sorted(by_r.items())},
           "top10": sorted(recs, key=lambda x: x["residual_metric"])[:10],
           "skipped_sample": skipped[:30]}
    with open(os.path.join(OUT, "prior_scan.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k not in ("top10", "skipped_sample")}, indent=2))
    print("TOP10")
    for rec in out["top10"]:
        print(f"  {rec['residual_metric']:.4e} r={rec['r']} {rec['path']}")


if __name__ == "__main__":
    main()
