#!/usr/bin/env python3
"""p93-w2: deep fresh-seed order SA/ILS on the n18 D2069 factor using the
C-accelerated exact trie (0.7 ms/eval).  Any lower R_phi(order) lowers n27
= n18 (+) K9 via the additive order theorem; validate order by lib91.

Fresh seeds 930501+.  Writes outputs/04_order_<tag>_w*.json, summary.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import fast18 as F

OUT = HERE.parent / "outputs"


def worker(args):
    wid, seed, budget, tag, rpath, cfg = args
    E = F.Fast18C()
    D, wt, _ = L.D_rref(L.K18)
    D = np.ascontiguousarray(D, dtype=np.int8)
    wt = np.ascontiguousarray(wt, dtype=np.int16)
    rng = np.random.default_rng(seed)
    base_order = np.arange(18, dtype=np.int32)
    r0 = float(E.eval_D(D, wt, order=base_order)["R_phi"])
    best = {"R": r0, "order": base_order.tolist()}
    t0 = time.time()
    stats = {"evals": 0, "accepted": 0, "restarts": 0, "below": 0}
    last = time.time()
    T0 = cfg.get("T0", 0.01)
    Tend = cfg.get("Tend", 2e-5)
    cyc_steps = cfg.get("steps", 4000)
    ncyc = 0
    while time.time() - t0 < budget:
        ncyc += 1
        stats["restarts"] += 1
        # start: identity (40%), random (40%), small perturbation of best (20%)
        u = rng.random()
        if u < 0.4:
            order = base_order.copy()
        elif u < 0.8:
            order = base_order.copy(); rng.shuffle(order)
        else:
            order = np.array(best["order"], dtype=np.int32)
            for _ in range(int(rng.integers(1, 4))):
                i, j = (int(x) for x in rng.choice(18, size=2, replace=False))
                order[i], order[j] = order[j], order[i]
        Rcur = float(E.eval_D(D, wt, order=order)["R_phi"])
        stats["evals"] += 1
        for step in range(cyc_steps):
            if time.time() - t0 >= budget:
                break
            frac = step / max(1, cyc_steps - 1)
            T = T0 * (Tend / T0) ** frac
            p2 = order.copy()
            mv = rng.random()
            if mv < 0.55:
                i, j = (int(x) for x in rng.choice(18, size=2, replace=False))
                p2[i], p2[j] = p2[j], p2[i]
            elif mv < 0.9:
                i, j = (int(x) for x in rng.choice(18, size=2, replace=False))
                x = int(p2[i])
                p2 = np.delete(p2, i)
                p2 = np.insert(p2, j, x)
            else:
                i, j, k = (int(x) for x in rng.choice(18, size=3, replace=False))
                p2 = np.delete(p2, [i, j, k])
                ins = rng.permutation([order[i], order[j], order[k]])
                # insert at sorted positions approximately
                for pos, val in zip(sorted([i, j, k]), ins):
                    p2 = np.insert(p2, min(pos, len(p2)), val)
            Rp = float(E.eval_D(D, wt, order=p2)["R_phi"])
            stats["evals"] += 1
            dR = Rp - Rcur
            if dR <= 0 or rng.random() < np.exp(-dR / max(T, 1e-12)):
                order, Rcur = p2, Rp
                stats["accepted"] += 1
                if Rp < best["R"] - 1e-11:
                    best = {"R": Rp, "order": [int(x) for x in p2]}
                    stats["below"] += 1
        if time.time() - last > 8:
            last = time.time()
            with open(rpath, "w") as f:
                json.dump({"worker": wid, "seed": seed, "tag": tag, "best": best,
                           "evals": stats["evals"], "accepted": stats["accepted"],
                           "restarts": stats["restarts"], "below": stats["below"],
                           "base_R": r0, "done": False,
                           "elapsed": round(time.time() - t0, 1)}, f)
    stats.update({"best_R": best["R"], "best_order": best["order"], "seed": seed,
                  "worker": wid, "tag": tag, "base_R": r0, "done": True,
                  "elapsed": round(time.time() - t0, 2)})
    with open(rpath, "w") as f:
        json.dump(stats, f, indent=1)
    return {"worker": wid, "seed": seed, "evals": stats["evals"],
            "accepted": stats["accepted"], "restarts": stats["restarts"],
            "below": stats["below"], "best_R": best["R"], "best_order": best["order"]}


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "order"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 180.0
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 930501
    cfg = json.loads(sys.argv[5]) if len(sys.argv) > 5 else {}
    t0 = time.time()
    tasks = [(w, seed0 + 11 * w, budget, tag, str(OUT / f"04_order_{tag}_w{w}.json"), cfg)
             for w in range(nproc)]
    with mp.get_context("fork").Pool(nproc) as pool:
        res = pool.map(worker, tasks)
    best = min(res, key=lambda r: r["best_R"])
    E = F.Fast18C()
    D, wt, _ = L.D_rref(L.K18)
    ref_id = float(E.eval_D(np.ascontiguousarray(D, np.int8), np.ascontiguousarray(wt, np.int16))["R_phi"])
    summ = {"experiment": "n18 order SA/ILS deep (fresh phase93 seeds)", "tag": tag,
            "seed0": seed0, "workers": nproc, "budget": budget, "cfg": cfg,
            "base_order_R": ref_id,
            "total_evals": sum(r["evals"] for r in res),
            "total_accepted": sum(r["accepted"] for r in res),
            "total_restarts": sum(r["restarts"] for r in res),
            "total_below": sum(r["below"] for r in res),
            "best_R": best["best_R"], "best_order": best["best_order"],
            "workers_results": res,
            "improved": bool(best["best_R"] < ref_id - 1e-11),
            "seconds": round(time.time() - t0, 2)}
    with open(OUT / f"04_order_{tag}_summary.json", "w") as f:
        json.dump(summ, f, indent=1)
    print("DONE order", tag, {k: summ[k] for k in ("base_order_R", "total_evals", "total_accepted",
                                                   "total_restarts", "total_below", "best_R",
                                                   "improved", "seconds")}, "best_order", best["best_order"], flush=True)


if __name__ == "__main__":
    main()
