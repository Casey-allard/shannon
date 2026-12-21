"""d=6 exact 1-D fiber-release enumeration from the M=1120 point set.

For every coordinate c and every occupied 1-D fiber (fixed remaining 5 coords),
let R = I cap fiber (size 1 or 2 here).  Compute the exact pool
pool(R) = {q : N(q) cap I subseteq R} and its exact maximum independent set.
Also record all size-2 fibers' pairs.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lns_engine as E  # noqa: E402
import d6_repack as Rm  # noqa: E402

D = 6


def main():
    t0 = time.time()
    P = Rm.load_points(os.path.join(HERE, "start_points.txt"))
    M = P.shape[0]
    st = E.State(P, D)
    out = {"M": int(M), "fibers": [], "positives": [], "max_gain": 0,
           "counts": {}, "elapsed_s": 0}
    gain_keys = {}
    size_hist = {}
    n_fibers = 0
    n_eval = 0
    n_alpha_gt1 = 0
    for c in range(D):
        groups = {}
        for i, row in enumerate(P.tolist()):
            key = tuple(row[:c] + row[c + 1:])
            groups.setdefault(key, []).append(i)
        for key, idxs in groups.items():
            n_fibers += 1
            k = len(idxs)
            size_hist[str(k)] = size_hist.get(str(k), 0) + 1
            R_idx = np.array(idxs, dtype=np.int64)
            pool = st.pool_of_release_idx(st.idx[R_idx])
            ps = int(pool.size)
            if ps == k:
                alpha = k
                proved = True
                chosen = None
            else:
                n_eval += 1
                adj = st.conflict_adj(pool)
                g = E.mis_greedy(ps, adj, rounds=3)
                best, nodes, proved = E.mis_exact(ps, adj, node_limit=3_000_000, init_best=g)
                alpha = len(best)
                chosen = pool[np.array(best, dtype=np.int64)] if proved else None
            gain = alpha - k
            if alpha > 1:
                n_alpha_gt1 += 1
            rec = {"c": c, "fiber": list(key), "k": k, "pool": ps, "alpha": int(alpha),
                   "gain": int(gain), "proved": bool(proved)}
            out["fibers"].append(rec)
            if gain > 0 and proved:
                out["positives"].append({**rec, "R_idx": R_idx.tolist(),
                                         "chosen_idx": chosen.tolist() if chosen is not None else []})
            if gain > out["max_gain"]:
                out["max_gain"] = int(gain)
    out["counts"] = {"occupied_fibers": n_fibers, "size_hist": size_hist,
                     "nontrivial_pool_evaluated": n_eval, "alpha_gt1": n_alpha_gt1,
                     "positives": len(out["positives"])}
    out["elapsed_s"] = round(time.time() - t0, 1)
    with open(os.path.join(HERE, "output_fiber_release.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("fibers", out["counts"], "max_gain", out["max_gain"], "elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
