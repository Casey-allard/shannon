"""Probe random quotient maps: |D| distribution and greedy independent-set size
in the quotient Cayley graph.  Usage: 02_probe_cosets.py d r samples"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w21_common as C
import w21_coset as K


def main():
    d = int(sys.argv[1])
    r = int(sys.argv[2])
    samples = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 12345 + 100 * d + r
    rng = np.random.default_rng(seed)
    factor = 7 ** (d - r)
    rows = []
    t0 = time.time()
    for s in range(samples):
        M = K.rand_matrix(d, r, rng)
        D, triv, zc = K.D_of_matrix(M, d)
        rec = {"sample": s, "M": M.tolist(), "absD": len(D), "trivial_zero": triv,
               "zero_rep_count": zc}
        if triv:
            if r <= 4:
                adj = K.build_adj_bits(D, r)
                cnt, mask = K.greedy_bits(adj, rng, restarts=15)
                rec["greedy_alpha"] = cnt
                rec["greedy_M_total"] = cnt * factor
            else:
                S = K.random_greedy_tuple(D, r, rng, restarts=1)
                rec["greedy_alpha"] = len(S)
                rec["greedy_M_total"] = len(S) * factor
        rows.append(rec)
        print(f"d={d} r={r} s={s}: |D|={len(D)} triv={triv} "
              f"alpha={rec.get('greedy_alpha')} M={rec.get('greedy_M_total')} "
              f"({time.time()-t0:.1f}s)", flush=True)
    out = {"d": d, "r": r, "samples": rows, "seed": seed}
    fn = os.path.join(HERE, f"probe_cosets_d{d}_r{r}.json")
    C.write_json(fn, out)
    print("wrote", fn)


if __name__ == "__main__":
    main()
