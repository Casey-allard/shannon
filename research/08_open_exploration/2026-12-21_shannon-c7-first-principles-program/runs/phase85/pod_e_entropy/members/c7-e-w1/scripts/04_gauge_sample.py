#!/usr/bin/env python3
"""Phase 85 w1: fresh-seed random-gauge single-entry neighbor sample on n15 baseline."""
import json, random, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15_lib85 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
rng = random.Random(850505)
ev = L.Eval85()
base = ev.eval_K(L.K15)[0]
K = L.K15
t0 = time.time()
N = 4000
feasible = 0
vals = []
for _ in range(N):
    M = [list(row) for row in K]
    for _ in range(rng.randint(2, 10)):
        i = rng.randrange(5); j = rng.randrange(5)
        if i == j:
            a = rng.choice((2, 3, 4, 5, 6)); M[i] = [(x * a) % 7 for x in M[i]]
        else:
            a = rng.randrange(1, 7); M[i] = [(M[i][c] + a * M[j][c]) % 7 for c in range(15)]
    i = rng.randrange(5); j = rng.randrange(15); d = rng.randrange(1, 7)
    M[i][j] = (M[i][j] + d) % 7
    rec, info = ev.eval_K(M)
    if rec is not None:
        feasible += 1
        vals.append(rec["R_phi"])
out = {
    "probe": "random-gauge single-entry neighbors of baseline",
    "seed": 850505, "proposals": N, "feasible_raw": feasible,
    "exact_evals_unique": ev.counts["evals"], "cache_hits": ev.counts["cache_hit"],
    "hit_reject": ev.counts["hit_fail"],
    "min_float_R_phi": min(vals) if vals else None,
    "below_baseline_float": sum(v < base["R_phi"] for v in vals),
    "below_baseline_by_1e-9": sum(v < base["R_phi"] - 1e-9 for v in vals),
    "baseline_float_R_phi": base["R_phi"],
    "top20_float": sorted(vals)[:20],
    "seconds": round(time.time() - t0, 2),
    "strict_improvement": bool(vals and min(vals) < base["R_phi"] - 1e-9),
}
(OUT / "04_gauge_sample.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
