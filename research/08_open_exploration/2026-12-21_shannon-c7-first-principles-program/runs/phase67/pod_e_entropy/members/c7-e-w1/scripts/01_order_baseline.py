#!/usr/bin/env python3
"""Phase 67 w1: coordinate-order landscape for n15 baseline (swaps + SA)."""
import sys, os, json, time, math
from pathlib import Path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n15eval as E
import fast15 as F

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

K15 = [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
       [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
       [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
       [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
       [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]

def main():
    t0 = time.time()
    key = E.rref_key(K15, 15, 5)
    fe = F.FastEval()
    D, wt = F.build_D_rref(key, 15)
    base = fe.stats(D, wt)
    BASE = base["R_phi"]
    rng = np.random.default_rng(6701)
    out = {"baseline_R_phi": BASE, "baseline_R2": base["R2"]}
    ts = time.time()
    swaps = []
    for i in range(15):
        for j in range(i + 1, 15):
            o = list(range(15)); o[i], o[j] = o[j], o[i]
            r = fe.stats(D, wt, order=o)
            swaps.append({"swap": [i, j], "R_phi": r["R_phi"], "R2": r["R2"]})
    swaps.sort(key=lambda x: x["R_phi"])
    out["all_105_swaps"] = {
        "best": swaps[0], "top10": swaps[:10],
        "below_baseline": sum(1 for x in swaps if x["R_phi"] < BASE - 1e-12),
        "min": swaps[0]["R_phi"], "max": swaps[-1]["R_phi"],
        "wall_s": time.time() - ts}
    print("swaps best", swaps[0], "below", out["all_105_swaps"]["below_baseline"],
          "wall", round(out["all_105_swaps"]["wall_s"], 2), flush=True)

    # SA + hillclimb over coordinate orders for baseline D
    ts = time.time()
    restarts = 6
    iters = 2500
    best_overall = {"R_phi": BASE, "order": list(range(15))}
    per_restart = []
    for rs in range(restarts):
        cur = list(map(int, rng.permutation(15)))
        rr = fe.stats(D, wt, order=cur)
        best = dict(rr); bo = cur[:]
        T0, T1 = 0.015, 3e-5
        for it in range(iters):
            u = rng.random()
            o = cur[:]
            if u < 0.55:
                i, j = map(int, rng.choice(15, size=2, replace=False))
                o[i], o[j] = o[j], o[i]
            elif u < 0.8:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                o = cur[:i] + cur[i + 1:j + 1] + [cur[i]] + cur[j + 1:]
            elif u < 0.93:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                o[i:j + 1] = reversed(o[i:j + 1])
            else:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                a = cur[:i] + cur[j:] + cur[i:j]
                o = a
            r2 = fe.stats(D, wt, order=o)
            temp = T0 * (T1 / T0) ** ((it + 1) / iters)
            delta = r2["R_phi"] - rr["R_phi"]
            if delta < 0 or rng.random() < math.exp(-delta / max(temp, 1e-12)):
                cur = o; rr = r2
                if rr["R_phi"] < best["R_phi"] - 1e-13:
                    best = dict(rr); bo = cur[:]
        per_restart.append({"restart": rs, "best_R_phi": best["R_phi"], "order": bo})
        if best["R_phi"] < best_overall["R_phi"] - 1e-13:
            best_overall = {"R_phi": best["R_phi"], "R2": best["R2"], "order": bo}
        print("order SA restart", rs, "best", best["R_phi"], "global", best_overall["R_phi"], flush=True)
    out["order_SA"] = {"restarts": restarts, "iters": iters,
                       "evals": restarts * (iters + 1),
                       "best": best_overall,
                       "per_restart": per_restart,
                       "improved_vs_identity": best_overall["R_phi"] < BASE - 1e-12,
                       "wall_s": time.time() - ts}
    out["wall_s"] = time.time() - t0
    (OUT / "01_order_baseline.json").write_text(json.dumps(out, indent=1))
    print("done wall", round(out["wall_s"], 2), "best overall", best_overall["R_phi"],
          "improved", out["order_SA"]["improved_vs_identity"])

if __name__ == "__main__":
    main()
