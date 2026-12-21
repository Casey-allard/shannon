"""Search coset-union constructions: random quotient maps + bitset ILS.

Usage: 03_coset_search.py d r samples seed iters restarts [tag]
Writes coset_search_d{d}_r{r}[_tag].json with per-matrix results.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w21_common as C
import w21_coset as K
import w21_search as S


def main():
    d = int(sys.argv[1])
    r = int(sys.argv[2])
    samples = int(sys.argv[3])
    seed = int(sys.argv[4])
    iters = int(sys.argv[5])
    restarts = int(sys.argv[6])
    tag = sys.argv[7] if len(sys.argv) > 7 else ""
    rng = np.random.default_rng(seed)
    factor = 7 ** (d - r)
    seed_M = {5: 367, 6: 1118, 7: 3686, 8: 12143}[d]
    rows = []
    best_overall = 0
    t0 = time.time()
    for s in range(samples):
        Mmat = K.rand_matrix(d, r, rng)
        D, triv, zc = K.D_of_matrix(Mmat, d)
        rec = {"sample": s, "matrix": Mmat.tolist(), "absD": len(D),
               "trivial_zero": bool(triv), "zero_rep_count": int(zc)}
        if triv:
            adj = K.build_adj_bits(D, r)
            cnt, mask = S.ils(adj, rng, iters=iters, restarts=restarts)
            rec["alpha_best"] = int(cnt)
            rec["M_total"] = int(cnt * factor)
            rec["beats_seed"] = bool(cnt * factor > seed_M)
            rec["beats_certified_baseline"] = bool(C.beats_baseline(cnt * factor, d))
            rec["S_vertices"] = S.mask_to_list(mask)
            if cnt * factor > best_overall:
                best_overall = cnt * factor
        rows.append(rec)
        print(f"d={d} r={r} s={s}: |D|={len(D)} triv={bool(triv)} "
              f"alpha={rec.get('alpha_best')} M={rec.get('M_total')} "
              f"best={best_overall} ({time.time()-t0:.1f}s)", flush=True)
    out = {"d": d, "r": r, "seed": seed, "iters": iters, "restarts": restarts,
           "samples": rows, "best_M": best_overall, "seed_M": seed_M,
           "factor": factor}
    fn = os.path.join(HERE, f"coset_search_d{d}_r{r}{('_'+tag) if tag else ''}.json")
    C.write_json(fn, out)
    print("wrote", fn, "best_M", best_overall)


if __name__ == "__main__":
    main()
