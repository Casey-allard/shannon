#!/usr/bin/env python3
"""Combine Gao gadget profiles (outputs/gao_probe_results.json) into d=7 binary-product sizes."""
from pathlib import Path
import json
HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
with (OUT / "gao_probe_results.json").open() as f:
    results = json.load(f)
# exact d5 profile obtained by prior agent lq-p3-w07 (exhaustive gadget search):
# (a,t,s,o,h,v) = (367,4,367,349,9,9)
best5 = {int(k): v for k, v in results["d5"]["best_by_t"].items()}
best5[4] = {"a": 367, "t": 4, "s": 367, "o": 349, "h": 9, "v": 9,
            "state": [1, 0, 0, 1, 1, 0, 1], "shift": [0, 0, 0, 6, 0], "source": "w07 exact"}
results["d5"]["best_by_t_exact_plus_sampled"] = {str(k): v for k, v in best5.items()}
combos = []
for d1, d2 in [(1, 5), (2, 5), (3, 4), (4, 3), (5, 2), (5, 1)]:
    bt1 = {int(k): v for k, v in results[f"d{d1}"]["best_by_t"].items()}
    bt2 = {int(k): v for k, v in results[f"d{d2}"]["best_by_t"].items()}
    if d1 == 5:
        bt1 = best5
    if d2 == 5:
        bt2 = best5
    for t1, p1 in sorted(bt1.items()):
        for t2, p2 in sorted(bt2.items()):
            a12 = (p1["a"] - p1["t"]) * (p2["a"] - p2["t"]) + p1["t"] * p2["s"] + p1["s"] * p2["t"]
            combos.append({"d1": d1, "d2": d2, "t1": p1["t"], "t2": p2["t"],
                           "s1": p1["s"], "s2": p2["s"], "a12": int(a12)})
combos.sort(key=lambda z: -z["a12"])
print("Top Gao d=7 binary-product sizes (factor profiles d1..d5):")
for c in combos[:12]:
    print("  ", c)
# d1 x d6 upper bound using only a1=3,t1<=2,s1<=3,a2=1120,t2=219 (d6 private pairs),s2<=1120
ub = max((3 - t1) * (1120 - 219) + t1 * 1120 + s1 * 219
         for t1 in (1, 2) for s1 in ((3,) if t1 == 1 else (2,)))
print("d1 x d6 Gao optimistic upper bound (s2<=1120, t2=219):", ub)
with (OUT / "gao_pair_combos.json").open("w") as f:
    json.dump({"combos": combos, "d1_d6_optimistic_upper_bound": int(ub),
               "note": "d6 profile not exhaustively enumerated (t=219 private pairs); bound assumes s2=1120"}, f, indent=1)
