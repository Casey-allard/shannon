"""Fast survey: random d=6 quotients of codim r (r=4 factor 49, r=5 factor 7)
with adjacency-free greedy restarts."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w21_coset as K
import w21_fast as F

SEED_M = 1120


def main():
    r = int(sys.argv[1]); samples = int(sys.argv[2])
    restarts = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 424242
    rng = np.random.default_rng(seed0)
    factor = 7 ** (6 - r)
    rows = []
    best = (0, None)
    t0 = time.time()
    for s in range(samples):
        M = K.rand_matrix(6, r, rng)
        D, triv, zc = K.D_of_matrix(M, 6)
        rec = {"sample": s, "matrix": M.tolist(), "absD": len(D),
               "trivial_zero": bool(triv)}
        if triv:
            Darr = F.darr_of(D, r)
            sel = F.fast_greedy_restarts(Darr, r, rng, restarts=restarts)
            rec["greedy_alpha"] = len(sel)
            rec["M_total"] = len(sel) * factor
            if len(sel) > best[0]:
                best = (len(sel), rec)
        rows.append(rec)
        if (s + 1) % 10 == 0 or s == samples - 1:
            print(f"r={r} s={s} |D|={len(D)} triv={bool(triv)} "
                  f"alpha={rec.get('greedy_alpha')} M={rec.get('M_total')} "
                  f"best_alpha={best[0]} best_M={best[0]*factor} "
                  f"({time.time()-t0:.1f}s)", flush=True)
    with open(os.path.join(HERE, f"probe_fast_r{r}.json"), "w") as f:
        json.dump({"r": r, "samples": rows, "best_alpha": best[0],
                   "best_M": best[0] * factor, "restarts": restarts,
                   "seed": seed0}, f, indent=2)
        f.write("\n")
    alphas = [x["greedy_alpha"] for x in rows if "greedy_alpha" in x]
    print("DONE r", r, "trivial", len(alphas), "/", samples,
          "alpha min/med/max", min(alphas), sorted(alphas)[len(alphas)//2],
          max(alphas), "best_M", best[0] * factor, "elapsed", round(time.time()-t0, 1))


if __name__ == "__main__":
    main()
