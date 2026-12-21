"""Search random d=6 order-49-subgroup coset quotients (r=4, n=2401) with
bitset ILS; save best candidate incrementally."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w21_coset as K
import w21_search as S

FACTOR = 49
SEED_M = 1120


def main():
    samples = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 80000
    restarts = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 20261222
    tag = sys.argv[5] if len(sys.argv) > 5 else "a"
    rng = np.random.default_rng(seed0)
    rows = []
    best_alpha = 0
    best_rec = None
    t0 = time.time()
    for s in range(samples):
        M = K.rand_matrix(6, 4, rng)
        D, triv, zc = K.D_of_matrix(M, 6)
        rec = {"sample": s, "matrix": M.tolist(), "absD": len(D),
               "trivial_zero": bool(triv)}
        if triv:
            adj = K.build_adj_bits(D, 4)
            cnt, mask = S.ils(adj, rng, iters=iters, restarts=restarts)
            rec["alpha_best"] = int(cnt)
            rec["M_total"] = int(cnt * FACTOR)
            rec["S_vertices"] = S.mask_to_list(mask)
            if cnt > best_alpha:
                best_alpha = cnt
                best_rec = rec
                with open(os.path.join(HERE, f"search_d6_r4_best_{tag}.json"), "w") as f:
                    json.dump({"kind": "d6_r4_coset_best", "matrix": M.tolist(),
                               "absD": len(D), "alpha": int(cnt),
                               "M_total": int(cnt * FACTOR),
                               "S_vertices": S.mask_to_list(mask)}, f, indent=2)
                    f.write("\n")
        rows.append(rec)
        print(f"[{tag}] s={s} |D|={len(D)} triv={bool(triv)} alpha={rec.get('alpha_best')} "
              f"M={rec.get('M_total')} best_alpha={best_alpha} best_M={best_alpha*FACTOR} "
              f"({time.time()-t0:.1f}s)", flush=True)
    with open(os.path.join(HERE, f"search_d6_r4_log_{tag}.json"), "w") as f:
        json.dump({"samples": rows, "best_alpha": best_alpha,
                   "best_M": best_alpha * FACTOR, "iters": iters,
                   "restarts": restarts, "seed": seed0}, f, indent=2)
        f.write("\n")
    print("DONE best_alpha", best_alpha, "best_M", best_alpha * FACTOR)


if __name__ == "__main__":
    main()
