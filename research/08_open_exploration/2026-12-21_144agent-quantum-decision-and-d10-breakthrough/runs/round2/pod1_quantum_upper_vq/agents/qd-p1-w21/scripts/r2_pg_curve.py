#!/usr/bin/env python3
"""Measure the orthogonality-penalty floor P_min as a function of the trace
target T = 3 + eps, for d=4 and d=5 seeds, to see how infeasibility scales as
the excess trace tends to zero."""
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from r2_pg import run

sd = np.load(OUT / "seeds_r2.npz")
targets = [3.001, 3.002, 3.005, 3.01, 3.02, 3.05, 3.1, 3.2]
res = []
jobs = [("classical_d4", 4), ("eqproj_P_d4_1_2_2_2_1_2_2", 4),
        ("classical_d5", 5), ("eqproj_P_d5_2_2_3_2_2_3_1", 5),
        ("w20_C024_d7", 7)]
for name, d in jobs:
    X0 = sd[name]
    for tgt in targets:
        t = time.time()
        r = run(X0, d, tgt, mu=300.0, iters=160, inner=12)
        r.update({"d": d, "seed": name, "target": tgt, "seconds": time.time() - t})
        res.append(r)
        print(f"{name} target={tgt:.3f}: T={r['T']:.6f} P={r['P']:.3e} "
              f"best_high={r['best_high_T']} ({r['seconds']:.1f}s)", flush=True)
        with open(OUT / "r2_pg_curve.json", "w") as f:
            json.dump(res, f, indent=2)
