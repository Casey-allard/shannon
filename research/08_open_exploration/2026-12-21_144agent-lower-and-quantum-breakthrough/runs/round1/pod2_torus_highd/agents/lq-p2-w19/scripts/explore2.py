#!/usr/bin/env python3
"""Exploration 2 (k=5): corrected random greedy + Hoffman spectral bound over valid H."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import D, cube_vectors, random_subspace, Quotient, greedy_independent, conflicts, spectrum  # noqa: E402

OUT = HERE.parent / "results"
OUT.mkdir(exist_ok=True)


def main():
    rng = np.random.default_rng(777)
    cube = cube_vectors(D)
    records = []
    k = 5
    target_I = 86
    t0 = time.time()
    n_valid = 0
    trials = 0
    while n_valid < 12 and trials < 40:
        trials += 1
        rows, piv = random_subspace(k, D, rng)
        q = Quotient(rows, cube=cube)
        if not q.valid():
            continue
        n_valid += 1
        rec = {"rows": rows, "pivots": q.pivots, "F_size": int(len(q.F_idx)),
               "F_density": float(len(q.F_idx)) / (q.N - 1)}
        tg = time.time()
        best = greedy_independent(q, rng, reps=12)
        rec["greedy_I"] = len(best)
        rec["greedy_M"] = len(best) * 7 ** k
        rec["greedy_conflicts"] = conflicts(q, best)
        rec["greedy_sec"] = time.time() - tg
        ts = time.time()
        sp = spectrum(q)
        rec["spectrum"] = sp
        rec["spectrum_sec"] = time.time() - ts
        records.append(rec)
        print(f"valid#{n_valid} trial{trials}: |F|={rec['F_size']} dens={rec['F_density']:.4f} "
              f"greedy_I={len(best)} (conf {rec['greedy_conflicts']}) "
              f"lmin={sp['lambda_min']:.1f} lmax={sp['lambda_max_nonprincipal']:.1f} "
              f"hoffman={sp['hoffman_bound']:.1f} distinct={sp['distinct_eigenvalues']} "
              f"t={time.time()-t0:.0f}s", flush=True)
    (OUT / "explore2.json").write_text(json.dumps({"k": k, "target_I": target_I, "records": records}, indent=1))
    print("wrote explore2.json")


if __name__ == "__main__":
    main()
