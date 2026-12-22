#!/usr/bin/env python3
"""Phase 69 w1: dedicated coordinate-order SA/hillclimb on the final best n15 key.

Reads the best candidate across the phase69 w1 deep-search result files
(01*_deep_search_results.json) — or an explicitly given candidate JSON —
and searches coordinate permutations only (D fixed) with:
  * all 105 single-swap neighbors,
  * multi-restart SA over swap / insertion / reversal / rotation / segment
    shuffle / full random permutation moves.
Writes outputs/03_order_sa_best.json.
"""
import argparse, glob, json, math, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15eval as E
import fast15 as F

OUT = HERE.parent / "outputs"
BASELINE_RPHI = 0.6874849560509868


def pick_best():
    best = None
    for fp in sorted(glob.glob(str(OUT / "01*_deep_search_results.json"))):
        try:
            r = json.loads(Path(fp).read_text())
        except Exception:
            continue
        b = r.get("best")
        if b is None:
            continue
        if best is None or b["R_phi"] < best[1]["R_phi"]:
            best = (fp, b)
    if best is None:
        raise SystemExit("no deep search results found")
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", type=str, default=None,
                    help="JSON file with best.key/best.order (default: auto-pick)")
    ap.add_argument("--restarts", type=int, default=10)
    ap.add_argument("--iters", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=69003)
    ap.add_argument("--seconds", type=float, default=0.0,
                    help="optional wall budget for SA (0 = no wall cap)")
    ap.add_argument("--out", type=str, default="03_order_sa_best.json")
    args = ap.parse_args()

    t0 = time.time()
    if args.candidate:
        res = json.loads(Path(args.candidate).read_text())
        best_ent = res.get("best", res)
        src = args.candidate
    else:
        src, best_ent = pick_best()
    key = tuple(tuple(int(x) for x in r) for r in best_ent["key"])
    order0 = [int(x) for x in best_ent["order"]]
    fe = F.FastEval()
    D, wt = F.build_D_rref(key, 15)
    r0 = fe.stats(D, wt, order=order0)
    rng = np.random.default_rng(args.seed)
    out = {"phase": 69, "worker": "c7-pod-e/p69-w1", "source": src,
           "key": [list(r) for r in key], "order_start": order0,
           "R_phi_start": r0["R_phi"], "R2_start": r0["R2"],
           "baseline_R_phi": BASELINE_RPHI, "seed": args.seed,
           "restarts": args.restarts, "iters": args.iters}
    # all swaps
    swaps = []
    for i in range(15):
        for j in range(i + 1, 15):
            o = list(order0); o[i], o[j] = o[j], o[i]
            r = fe.stats(D, wt, order=o)
            swaps.append({"swap": [i, j], "R_phi": r["R_phi"]})
    swaps.sort(key=lambda x: x["R_phi"])
    out["all_swaps"] = {"best": swaps[0], "min": swaps[0]["R_phi"],
                        "max": swaps[-1]["R_phi"],
                        "below_start": sum(1 for x in swaps
                                           if x["R_phi"] < r0["R_phi"] - 1e-12),
                        "below_baseline": sum(1 for x in swaps
                                              if x["R_phi"] < BASELINE_RPHI - 1e-10)}
    print("swaps best", swaps[0], "below_start", out["all_swaps"]["below_start"], flush=True)

    best_overall = {"R_phi": r0["R_phi"], "R2": r0["R2"], "order": order0}
    per = []
    ts = time.time()
    T0, T1 = 0.012, 2e-5
    for rs in range(args.restarts):
        if args.seconds > 0 and time.time() - ts > args.seconds:
            break
        cur = list(order0) if rs == 0 else list(map(int, rng.permutation(15)))
        rr = fe.stats(D, wt, order=cur)
        best = {"R_phi": rr["R_phi"], "R2": rr["R2"]}
        bo = cur[:]
        it_done = 0
        for it in range(args.iters):
            if args.seconds > 0 and time.time() - ts > args.seconds:
                break
            it_done = it + 1
            u = rng.random(); o = cur[:]
            if u < 0.40:
                i, j = map(int, rng.choice(15, size=2, replace=False))
                o[i], o[j] = o[j], o[i]
            elif u < 0.58:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                x = o[i]; del o[i]; o.insert(j, x)
            elif u < 0.74:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                o[i:j + 1] = reversed(o[i:j + 1])
            elif u < 0.84:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                o = o[:i] + o[j:] + o[i:j]
            elif u < 0.92:
                i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
                seg = o[i:j + 1]; rng.shuffle(seg); o[i:j + 1] = seg
            else:
                rng.shuffle(o)
            r2 = fe.stats(D, wt, order=o)
            temp = T0 * (T1 / T0) ** ((it + 1) / max(args.iters, 1))
            delta = r2["R_phi"] - rr["R_phi"]
            if delta < 0 or rng.random() < math.exp(-min(delta / max(temp, 1e-12), 50.0)):
                cur = o; rr = r2
                if rr["R_phi"] < best["R_phi"] - 1e-13:
                    best = {"R_phi": rr["R_phi"], "R2": rr["R2"]}; bo = cur[:]
        per.append({"restart": rs, "best_R_phi": best["R_phi"],
                    "order": bo, "iters": it_done})
        if best["R_phi"] < best_overall["R_phi"] - 1e-13:
            best_overall = {"R_phi": best["R_phi"], "R2": best["R2"], "order": bo}
        print("order SA restart", rs, "best", best["R_phi"],
              "overall", best_overall["R_phi"], "wall", round(time.time() - ts, 1), flush=True)
        if time.time() - ts > 0 and args.seconds > 0 and time.time() - ts > args.seconds:
            break
    out["order_SA"] = {"restarts_done": len(per), "iters": args.iters,
                       "evals": len(per) * (args.iters + 1),
                       "per_restart": per, "best": best_overall,
                       "improved_vs_start": best_overall["R_phi"] < r0["R_phi"] - 1e-12,
                       "below_baseline": best_overall["R_phi"] < BASELINE_RPHI - 1e-9,
                       "wall_s": time.time() - ts}
    out["R_phi_best"] = best_overall["R_phi"]
    out["improved_vs_start"] = out["order_SA"]["improved_vs_start"]
    out["below_baseline"] = out["order_SA"]["below_baseline"]
    out["wall_s"] = time.time() - t0
    (OUT / args.out).write_text(json.dumps(out, indent=1))
    print("done wall", round(out["wall_s"], 2), "best", best_overall["R_phi"],
          "improved", out["improved_vs_start"], "below_baseline", out["below_baseline"])


if __name__ == "__main__":
    main()
