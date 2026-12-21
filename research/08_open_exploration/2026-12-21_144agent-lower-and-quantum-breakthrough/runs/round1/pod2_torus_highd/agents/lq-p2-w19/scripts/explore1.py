#!/usr/bin/env python3
"""Exploration 1: |F| statistics and validity for random subspaces H, d=12."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import D, cube_vectors, random_subspace, Quotient, greedy_independent, conflicts  # noqa: E402

OUT = HERE.parent / "results"
OUT.mkdir(exist_ok=True)


def main():
    rng = np.random.default_rng(20261221)
    cube = cube_vectors(D)
    print(f"cube rows {cube.shape}, p3 check sum {int((cube==0).sum())}", flush=True)
    report = {}
    for k in (5, 6):
        t0 = time.time()
        n_try = 12 if k == 5 else 80
        valid = []
        allF = []
        for trial in range(n_try):
            rows, piv = random_subspace(k, D, rng)
            q = Quotient(rows, cube=cube)
            stats = q.stats()
            allF.append(stats["F_size"])
            if q.valid():
                valid.append((stats, rows))
            if trial < 3 or (q.valid() and len(valid) <= 3):
                print(f"k={k} trial {trial}: valid={q.valid()} |F|={stats['F_size']} dens={stats['F_density']:.4f}", flush=True)
        dt = time.time() - t0
        report[f"k{k}"] = {
            "n_try": n_try, "n_valid": len(valid), "sec": dt,
            "F_sizes_all": allF,
            "F_sizes_valid": [v[0]["F_size"] for v in valid],
            "F_density_valid_mean": float(np.mean([v[0]["F_density"] for v in valid])) if valid else None,
        }
        print(f"k={k}: valid {len(valid)}/{n_try}, |F| valid range "
              f"{min(report[f'k{k}']['F_sizes_valid'], default=None)}..{max(report[f'k{k}']['F_sizes_valid'], default=None)}, {dt:.1f}s", flush=True)
        # for first valid H, try greedy independent sets
        if valid:
            stats, rows = valid[0]
            q = Quotient(rows, cube=cube)
            tg = time.time()
            best = greedy_independent(q, rng, reps=8, verbose=True)
            print(f"  greedy best I={len(best)} M={len(best)*7**k} conflicts={conflicts(q,best)} ({time.time()-tg:.1f}s)", flush=True)
            report[f"k{k}"]["greedy"] = {"I": len(best), "M": len(best) * 7 ** k}
    (OUT / "explore1.json").write_text(json.dumps(report, indent=1))
    print("wrote", OUT / "explore1.json")


if __name__ == "__main__":
    main()
