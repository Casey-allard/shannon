"""Probe d=6 unions of cosets of order-49 subgroups (H=ker M, dim 2):
quotient F7^4, |D| = |M({-1,0,1}^6)|, alpha = independence number of Cayley
graph on 2401 vertices.  Target for a new intermediate record: alpha >= 23
(M = 49*alpha >= 1127 > 1120).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w21_coset as K
import w21_search as S

SEED_M = 1120
FACTOR = 49


def main():
    samples = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 40000
    restarts = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 20261221
    rng = np.random.default_rng(seed0)
    rows = []
    best = 0
    t0 = time.time()
    for s in range(samples):
        M = K.rand_matrix(6, 4, rng)
        D, triv, zc = K.D_of_matrix(M, 6)
        rec = {"sample": s, "matrix": M.tolist(), "absD": len(D),
               "trivial_zero": bool(triv), "zero_rep_count": int(zc)}
        if triv:
            adj = K.build_adj_bits(D, 4)
            gcnt, gmask = K.greedy_bits(adj, rng, restarts=10)
            cnt, mask = S.ils(adj, rng, iters=iters, restarts=restarts)
            rec["greedy_alpha"] = int(gcnt)
            rec["alpha_best"] = int(cnt)
            rec["M_total"] = int(cnt * FACTOR)
            rec["beats_1120"] = bool(cnt * FACTOR > SEED_M)
            rec["S_vertices"] = S.mask_to_list(mask)
            best = max(best, cnt * FACTOR)
        rows.append(rec)
        print(f"s={s} |D|={len(D)} triv={bool(triv)} greedy={rec.get('greedy_alpha')} "
              f"alpha={rec.get('alpha_best')} M={rec.get('M_total')} best={best} "
              f"({time.time()-t0:.1f}s)", flush=True)
    out = {"kind": "probe_d6_r4_cosets_order49", "samples": rows,
           "best_M": best, "elapsed_s": time.time() - t0}
    with open(os.path.join(HERE, "probe_d6_r4.json"), "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print("wrote probe_d6_r4.json best", best)


if __name__ == "__main__":
    main()
