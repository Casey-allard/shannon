#!/usr/bin/env python3
"""p91-w2 fresh-seed order SA on the n18 D2069 factor and n9 D47 factor.
Because R_phi(R1 (+) R2; pi) = R_phi(R1; pi|n1) + R_phi(R2; pi|n2) exactly for
direct sums (verified numerically in 01), a lower order value for either factor
immediately lowers n27 (and n48/n57 for n18)."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L

OUT = HERE.parent / "outputs"


def sa_worker(args):
    wid, seed, budget, which = args
    rng = np.random.default_rng(seed)
    if which == "n18":
        D, wt, _ = L.D_rref(L.K18)
        base_order = list(range(18))
    else:
        D, wt, _ = L.D_rref(L.K9)
        base_order = list(range(9))
    n = D.shape[1]
    r0 = L.trie_stats(D, wt)["R_phi"]
    t0 = time.time()
    best_R = r0
    best_order = list(base_order)
    stats = {"proposals": 0, "evals": 0, "accepted": 0, "restarts": 0,
             "best_R": r0, "best_order": list(base_order), "R_below": 0,
             "elapsed": 0.0, "seed": seed, "worker": wid, "which": which}
    top = []
    while time.time() - t0 < budget:
        pi = list(base_order)
        rng.shuffle(pi)
        R = L.trie_stats(D, wt, order=pi)["R_phi"]
        stats["evals"] += 1
        stats["restarts"] += 1
        T0 = 0.008 + 0.02 * rng.random()
        for step in range(1, 2501):
            if time.time() - t0 >= budget:
                break
            T = T0 * (1.0 - step / 2500.0) + 1e-7
            p2 = list(pi)
            if rng.random() < 0.6:
                i, j = (int(x) for x in rng.choice(n, size=2, replace=False))
                p2[i], p2[j] = p2[j], p2[i]
            else:
                i, j = (int(x) for x in rng.choice(n + 1, size=2, replace=False)) if False else (int(rng.integers(n)), int(rng.integers(n)))
                if i == j:
                    continue
                x = p2.pop(i)
                p2.insert(j, x)
            stats["proposals"] += 1
            r = L.trie_stats(D, wt, order=p2)["R_phi"]
            stats["evals"] += 1
            d = r - R
            if d <= 0 or rng.random() < np.exp(-d / T):
                pi, R = p2, r
                stats["accepted"] += 1
            if R < best_R - 1e-13:
                best_R = R
                best_order = list(pi)
                stats["best_R"] = best_R
                stats["best_order"] = list(best_order)
                stats["R_below"] = 1
            rec = (R, list(pi))
            if len(top) < 25:
                top.append(rec)
                top.sort()
            elif R < top[-1][0]:
                top[-1] = rec
                top.sort()
    stats["top"] = [{"R_phi": r, "order": o} for r, o in top[:25]]
    stats["elapsed"] = round(time.time() - t0, 2)
    with open(OUT / f"04_order_{which}_w{wid}.json", "w") as f:
        json.dump(stats, f)
    return {k: stats[k] for k in ("best_R", "R_below", "evals", "accepted", "proposals", "restarts", "seed", "worker", "which")} | {"best_order": stats["best_order"]}


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "n18"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 120.0
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 910501
    t0 = time.time()
    tasks = [(w, seed0 + w, budget, which) for w in range(nproc)]
    with mp.get_context("fork").Pool(nproc) as pool:
        res = pool.map(sa_worker, tasks)
    best = min(res, key=lambda r: r["best_R"])
    summ = {"which": which, "seed0": seed0, "workers": nproc, "budget": budget,
            "best_R": best["best_R"], "best_order": best["best_order"],
            "any_below_baseline": any(r["R_below"] for r in res),
            "results": res, "seconds": round(time.time() - t0, 2)}
    with open(OUT / f"04_order_{which}_summary.json", "w") as f:
        json.dump(summ, f, indent=1)
    print("DONE", which, "best_R", repr(best["best_R"]), "below", summ["any_below_baseline"],
          "evals", sum(r["evals"] for r in res), "sec", summ["seconds"], flush=True)
