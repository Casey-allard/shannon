#!/usr/bin/env python3
"""Step 1: blocker-count distribution of the base d=6 M=1120 independent set
and pool sizes / pool-graph statistics for k=1..4."""
import json
import os
import time
import numpy as np
import d6lib

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    t0 = time.time()
    w, pts = d6lib.load_points()
    S_idx = d6lib.encode(pts)
    assert len(set(S_idx.tolist())) == 1120
    base_ver = d6lib.verify_two_methods(pts)
    assert base_ver["ok"]
    bcnt, nbr = d6lib.blocker_counts(S_idx)
    inS = np.zeros(d6lib.N, dtype=bool)
    inS[S_idx] = True
    outside = ~inS
    hist = {str(c): int((bcnt[outside] == c).sum()) for c in range(0, 12)}
    hist[">=12"] = int((bcnt[outside] >= 12).sum())
    out = {
        "base_witness": {"id": w["witness_id"], "M": 1120, "two_method_verification": base_ver},
        "blocker_count_outside_histogram": hist,
        "outside_total": int(outside.sum()),
        "check_sum_of_bcnt": int(bcnt.sum()),
        "expected_sum_1120x729": 1120 * 729,
        "bcnt_max": int(bcnt.max()),
        "bcnt_min_outside": int(bcnt[outside].min()),
        "unblocked_outside_count": int((bcnt[outside] == 0).sum()),
        "pool_stats": {},
    }
    assert int(bcnt.sum()) == 1120 * 729
    print("histogram:", hist, flush=True)
    for k in (0, 1, 2, 3, 4):
        t = time.time()
        pool_idx = d6lib.pool_for_k(S_idx, bcnt, k)
        if len(pool_idx) == 0:
            out["pool_stats"][str(k)] = {"pool_size": 0}
            continue
        pool_id, blockers, edges = d6lib.build_pool_data(S_idx, pool_idx, nbr)
        bl_sizes = np.array([len(b) for b in blockers])
        out["pool_stats"][str(k)] = {
            "k": k,
            "pool_size": int(len(pool_idx)),
            "blocker_set_size_histogram": {str(s): int((bl_sizes == s).sum()) for s in range(0, k + 1)},
            "n_S_pool_edges": int(bl_sizes.sum()),
            "pool_pool_conflict_edges": int(len(edges)),
            "max_blocker_set_size": int(bl_sizes.max()) if len(bl_sizes) else 0,
            "seconds": round(time.time() - t, 1),
        }
        print(f"k={k}: pool={len(pool_idx)} blockers_hist={out['pool_stats'][str(k)]['blocker_set_size_histogram']} "
              f"S-pool edges={int(bl_sizes.sum())} pool-pool edges={len(edges)} t={time.time()-t:.1f}s", flush=True)
    out["elapsed_seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(HERE, "pool_stats.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote pool_stats.json, elapsed", out["elapsed_seconds"])


if __name__ == "__main__":
    main()
