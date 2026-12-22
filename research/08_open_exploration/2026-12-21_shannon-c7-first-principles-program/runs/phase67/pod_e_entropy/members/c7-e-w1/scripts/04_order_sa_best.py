#!/usr/bin/env python3
"""Phase 67 w1: dedicated coordinate-order SA/hillclimb on the final best n15 key."""
import json, math, os, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15eval as E
import fast15 as F
OUT = HERE.parent / "outputs"

def main():
    t0 = time.time()
    res = json.loads((OUT / "02_deep_search_results.json").read_text())
    best = res["best"]
    key = tuple(tuple(int(x) for x in r) for r in best["key"])
    order0 = [int(x) for x in best["order"]]
    fe = F.FastEval()
    D, wt = F.build_D_rref(key, 15)
    r0 = fe.stats(D, wt, order=order0)
    rng = np.random.default_rng(67002)
    out = {"key": [list(r) for r in key], "order_start": order0,
           "R_phi_start": r0["R_phi"], "R2_start": r0["R2"]}
    # all swaps
    swaps = []
    for i in range(15):
        for j in range(i + 1, 15):
            o = list(order0); o[i], o[j] = o[j], o[i]
            r = fe.stats(D, wt, order=o)
            swaps.append({"swap": [i, j], "R_phi": r["R_phi"]})
    swaps.sort(key=lambda x: x["R_phi"])
    out["all_swaps"] = {"best": swaps[0], "min": swaps[0]["R_phi"], "max": swaps[-1]["R_phi"],
                        "below_start": sum(1 for x in swaps if x["R_phi"] < r0["R_phi"] - 1e-12)}
    print("swaps best", swaps[0], "below", out["all_swaps"]["below_start"], flush=True)
    # SA restarts
    restarts, iters = 6, 1600
    best_overall = {"R_phi": r0["R_phi"], "order": order0}
    per = []
    ts = time.time()
    for rs in range(restarts):
        cur = list(map(int, rng.permutation(15))) if rs > 0 else list(order0)
        rr = fe.stats(D, wt, order=cur)
        best = {"R_phi": rr["R_phi"], "R2": rr["R2"]}; bo = cur[:]
        T0, T1 = 0.012, 2e-5
        for it in range(iters):
            u = rng.random(); o = cur[:]
            if u < 0.55:
                i, j = map(int, rng.choice(15, size=2, replace=False)); o[i], o[j] = o[j], o[i]
            elif u < 0.8:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                x = o[i]; del o[i]; o.insert(j, x)
            elif u < 0.93:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False))); o[i:j+1] = reversed(o[i:j+1])
            else:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                o = o[:i] + o[j:] + o[i:j]
            r2 = fe.stats(D, wt, order=o)
            temp = T0 * (T1 / T0) ** ((it + 1) / iters)
            delta = r2["R_phi"] - rr["R_phi"]
            if delta < 0 or rng.random() < math.exp(-delta / max(temp, 1e-12)):
                cur = o; rr = r2
                if rr["R_phi"] < best["R_phi"] - 1e-13:
                    best = {"R_phi": rr["R_phi"], "R2": rr["R2"]}; bo = cur[:]
        per.append({"restart": rs, "best_R_phi": best["R_phi"], "order": bo})
        if best["R_phi"] < best_overall["R_phi"] - 1e-13:
            best_overall = {"R_phi": best["R_phi"], "R2": best["R2"], "order": bo}
        print("order SA restart", rs, "best", best["R_phi"], "overall", best_overall["R_phi"], flush=True)
    out["order_SA"] = {"restarts": restarts, "iters": iters,
                       "evals": restarts * (iters + 1), "per_restart": per,
                       "best": best_overall,
                       "improved_vs_start": best_overall["R_phi"] < r0["R_phi"] - 1e-12,
                       "wall_s": time.time() - ts}
    out["wall_s"] = time.time() - t0
    (OUT / "04_order_sa_best.json").write_text(json.dumps(out, indent=1))
    print("done wall", round(out["wall_s"], 2), "best", best_overall["R_phi"],
          "improved", out["order_SA"]["improved_vs_start"])

if __name__ == "__main__":
    main()
