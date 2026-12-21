#!/usr/bin/env python3
"""Reproduce Round-2 pool statistics and exact MIS runs for K=1,2,3.

Captured output is in output_pools.txt (run was stopped at lead HARD STOP
after the K=3 8-second time-boxed probe).  No M>=368 witness was found.
"""
import collections
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mis_exact as me

SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"


def main():
    pts = me.load_points_txt(str(SEED))
    out = {"seed_M": len(pts), "seed_verify": me.verify_independent(pts),
           "pools": {}}
    print("seed", len(pts), "verify", out["seed_verify"])
    for K, tl in ((1, 10), (2, 20), (3, 8)):
        t = time.time()
        pool = me.build_exchange_pool(pts, K)
        cs = pool["conflict_sets"]
        groups = collections.Counter(tuple(sorted(c)) for c in cs)
        deg = [a.bit_count() for a in pool["adj"]]
        P = (1 << pool["n"]) - 1
        _, b = me.greedy_clique_cover(P, pool["adj"])
        rec = {"K": K, "n": pool["n"], "n_seed": pool["n_seed"],
               "outside": pool["n"] - pool["n_seed"],
               "build_s": round(time.time() - t, 3),
               "conflict_size_hist": dict(collections.Counter(map(len, cs))),
               "distinct_conflict_sets": len(groups),
               "max_conflict_set_multiplicity": max(groups.values()) if groups else 0,
               "edges": sum(deg) // 2,
               "degree_min": min(deg), "degree_mean": sum(deg) / len(deg),
               "degree_max": max(deg),
               "root_clique_cover_bound_orig_labels": b[-1],
               "time_limit": tl}
        print(f"K={K} n={pool['n']} outside={rec['outside']} build={rec['build_s']}s "
              f"edges={rec['edges']} root_bound={b[-1]}")
        t = time.time()
        rep = me.solve_pool_report(pool["verts"], pool["adj"],
                                   initial_vertices=list(range(367)),
                                   time_limit=tl, relabel=False)
        rec["result"] = {k: rep[k] for k in
                         ("best_size", "nodes", "root_upper_bound", "complete",
                          "timed_out", "elapsed_s", "incumbent_source")}
        rec["result"]["best_is_seed"] = (rep["best_vertices"] == list(range(367)))
        print(f"  solve ->", rec["result"])
        out["pools"][str(K)] = rec
    (HERE / "results_pools.json").write_text(
        json.dumps(out, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
