#!/usr/bin/env python3
"""Exact whole-block / subset-of-blocks drop-and-refill trials (small routed
blocks first; the big B x B block is handled last and flagged).

For a set D of dropped blocks, the exact neighborhood-count array of the
remaining seed is
    f_D(x,y) = f_base(x,y) - sum_{i in D} g_i(x) h_i(y),
computed only on the support of each term (exact int16).  Every point with
f_D == 0 is addable; we run randomized greedy maximal refills.  A trial with
net gain > 0 would give an explicit M > 134705 witness candidate.
"""
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm

AG = Path(__file__).resolve().parent
CACHE = AG / "_cache"
N5 = bm.N5
SMALL = [1, 2, 3, 4, 5, 6]


def main():
    m = bm.BlockModel(with_f=False)
    f_base = np.load(CACHE / "f_base_int16.npy")
    n5 = m.n5
    rng = np.random.default_rng(20261221)

    def neigh(key):
        x, y = divmod(int(key), N5)
        return (n5[x][:, None].astype(np.int32) * N5 + n5[y][None, :].astype(np.int32)).reshape(-1)

    def drop_blocks(f, dropped):
        fw = f.reshape(N5, N5)
        for i in dropped:
            gi, hi = m.g[i], m.h[i]
            nzg = np.flatnonzero(gi)
            nzh = np.flatnonzero(hi)
            fw[np.ix_(nzg, nzh)] -= gi[nzg][:, None] * hi[nzh][None, :]

    def greedy(fw):
        fflat = fw.reshape(-1)
        cand = np.flatnonzero(fflat == 0).astype(np.int64)
        n = len(cand)
        added = []
        while n:
            i = int(rng.integers(n))
            key = int(cand[i])
            if fflat[key] != 0:
                n -= 1; cand[i] = cand[n]; continue
            added.append(key)
            fflat[neigh(key)] += 1
            n -= 1; cand[i] = cand[n]
        return added

    # Order: single small blocks, then pairs, then larger subsets, then all.
    trials = []
    for i in SMALL:
        trials.append((f"block{i}_{m.names[i]}", [i]))
    for a in range(len(SMALL)):
        for b in range(a + 1, len(SMALL)):
            trials.append((f"pair_{SMALL[a]}_{SMALL[b]}", [SMALL[a], SMALL[b]]))
    for size in (3, 4, 5, 6):
        import itertools
        for comb in itertools.combinations(SMALL, size):
            trials.append(("subset_" + "_".join(map(str, comb)), list(comb)))
    # big block at the very end
    trials.append(("block0_B1xB2", [0]))

    results = []
    out_path = AG / "block_drop_results.json"
    for name, dropped in trials:
        t0 = time.time()
        f = f_base.copy()
        drop_blocks(f, dropped)
        nrem = int(sum(m.sizes[i][0] * m.sizes[i][1] for i in dropped))
        nzero = int((f == 0).sum())
        added = greedy(f)
        net = len(added) - nrem
        rec = {"trial": name, "dropped_blocks": dropped,
               "dropped_block_names": [m.names[i] for i in dropped],
               "removed_points": nrem, "addable_after_drop": nzero,
               "greedy_added": len(added), "net_gain": net,
               "final_M": 134705 + net, "seconds": round(time.time() - t0, 2)}
        if net > 0:
            rec["added_keys"] = [int(x) for x in added]
        results.append(rec)
        print(json.dumps({k: v for k, v in rec.items() if k != "added_keys"}), flush=True)
        # incremental save
        best = max(results, key=lambda r: r["net_gain"])
        out = {"seed_M": 134705, "trials": results, "best": best,
               "best_final_M": 134705 + best["net_gain"],
               "exceeds_seed": best["net_gain"] > 0,
               "reaches_baseline_threshold": 134705 + best["net_gain"] >= 135093}
        with open(out_path, "w") as fh:
            json.dump(out, fh, indent=1)
    best = max(results, key=lambda r: r["net_gain"])
    print("BEST", best["trial"], "net", best["net_gain"], "final_M", 134705 + best["net_gain"], flush=True)


if __name__ == "__main__":
    main()
