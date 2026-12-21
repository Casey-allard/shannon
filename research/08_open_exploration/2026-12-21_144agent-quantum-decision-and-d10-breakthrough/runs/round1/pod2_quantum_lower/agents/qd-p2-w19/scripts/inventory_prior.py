#!/usr/bin/env python3
"""Inventory prior round-2 lower-half .npz candidates in PRIOR/agents/*/outputs,
compute the official common/c7sq.verify_ensemble residual, and select the best
warm-seed arrays per rank r=3..11."""
from __future__ import annotations

import glob
import json
import os
import time

import numpy as np

import searchlib as S


def main():
    t0 = time.time()
    files = sorted(glob.glob(str(S.PRIOR / "agents" / "*" / "outputs" / "**" / "*.npz"),
                              recursive=True))
    entries = []
    skipped = []
    for f in files:
        rel = os.path.relpath(f, str(S.PRIOR))
        try:
            with np.load(f, allow_pickle=False) as z:
                keys = set(z.files)
                if "rho" not in keys or "betas" not in keys:
                    skipped.append({"file": rel, "reason": "no rho+betas keys",
                                    "keys": sorted(keys)})
                    continue
                rho = np.asarray(z["rho"])
                betas = np.asarray(z["betas"])
        except Exception as exc:  # noqa: BLE001
            skipped.append({"file": rel, "reason": type(exc).__name__ + ": " + str(exc)})
            continue
        if rho.ndim != 2 or rho.shape[0] != rho.shape[1]:
            skipped.append({"file": rel, "reason": "rho shape " + str(rho.shape)})
            continue
        r = int(rho.shape[0])
        if betas.shape != (11, 49, r, r):
            skipped.append({"file": rel, "reason": "betas shape " + str(betas.shape)})
            continue
        if r > 12:
            skipped.append({"file": rel, "reason": "rank outside 1..12 grid"})
            continue
        if rho.dtype.kind not in "fc" or betas.dtype.kind not in "fc":
            skipped.append({"file": rel, "reason": "non-numeric dtype"})
            continue
        t1 = time.time()
        res = S.official_residual(rho, betas)
        rec = {
            "path": f, "relpath": rel, "r": r,
            "residual_metric": res["residual_metric"],
            "cross_product_fro_max": res["cross_product_fro_max"],
            "sum_residual": res["sum_residual"],
            "min_eig_rho": res["min_eig_rho"], "min_eig_beta": res["min_eig_beta"],
            "sha256": S.sha256_file(f), "verify_seconds": time.time() - t1,
        }
        entries.append(rec)
    by_rank = {}
    for rec in entries:
        by_rank.setdefault(rec["r"], []).append(rec)
    table = {}
    for r, lst in sorted(by_rank.items()):
        lst = sorted(lst, key=lambda x: x["residual_metric"])
        table[str(r)] = {"best": lst[0], "top": lst[:5],
                         "n_candidates": len(lst)}
    out = {
        "agent": "qd-p2-w19",
        "prior_root": str(S.PRIOR),
        "n_npz_total": len(files),
        "n_used_rho_betas": len(entries),
        "n_skipped": len(skipped),
        "seconds": time.time() - t0,
        "by_rank": table,
        "all_used": sorted(entries, key=lambda x: (x["r"], x["residual_metric"])),
        "skipped": skipped,
    }
    S.write_json(S.OUT / "prior_best_by_rank.json", table)
    S.write_json(S.OUT / "prior_scan.json", out)
    print("npz total", len(files), "used", len(entries), "skipped", len(skipped))
    for r in sorted(table, key=int):
        b = table[r]["best"]
        print(f"r={int(r):2d} best residual={b['residual_metric']:.6e}  {b['relpath']}")


if __name__ == "__main__":
    main()
