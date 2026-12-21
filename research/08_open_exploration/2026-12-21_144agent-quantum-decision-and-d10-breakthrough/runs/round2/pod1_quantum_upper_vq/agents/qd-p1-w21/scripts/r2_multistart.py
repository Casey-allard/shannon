#!/usr/bin/env python3
"""Round-2 multi-start projected-gradient exploration (perturbed equality/w19
seeds + random feasible starts), tracking the minimal orthogonality penalty
P at trace target T >= 3.01 and 3.02."""
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from r2_pg import run, proj_C_batch

sd = np.load(OUT / "seeds_r2.npz")
meta = json.load(open(OUT / "seeds_r2_meta.json"))
res = []
rng = np.random.default_rng(424242)

# d=4 perturbed seeds
d = 4
base_keys = ["eqproj_P_d4_1_2_2_2_1_2_2", "w19_d4", "classical_d4"]
for k in base_keys:
    X0 = sd[k]
    for eps in (0.005, 0.02, 0.08):
        for rep in range(1):
            noise = rng.normal(scale=eps, size=X0.shape)
            Xp = X0 + 0.5 * (noise + np.swapaxes(noise, -1, -2))
            r = run(Xp, d, 3.02, mu=200.0, iters=120, inner=10)
            r.update({"d": d, "seed": f"{k}_noise{eps}_{rep}", "target": 3.02})
            res.append(r)
            print(f"{r['seed']}: T={r['T']:.6f} P={r['P']:.3e} bestP={r['bestP']['P']:.2e} "
                  f"high={r['best_high_T']}", flush=True)
            with open(OUT / "r2_multistart.json", "w") as f:
                json.dump(res, f, indent=2)

# random feasible starts at d=4, d=5, d=7
for d, n in ((4, 10), (5, 6), (7, 4)):
    for k in range(n):
        r = rng.normal(scale=0.25, size=(11, 7, d, d))
        X0 = proj_C_batch(r, iters=25)
        rr = run(X0, d, 3.01, mu=200.0, iters=100, inner=10)
        rr.update({"d": d, "seed": f"random_{k}", "target": 3.01})
        res.append(rr)
        print(f"d={d} random_{k}: T={rr['T']:.6f} P={rr['P']:.3e} "
              f"high={rr['best_high_T']}", flush=True)
        with open(OUT / "r2_multistart.json", "w") as f:
            json.dump(res, f, indent=2)
