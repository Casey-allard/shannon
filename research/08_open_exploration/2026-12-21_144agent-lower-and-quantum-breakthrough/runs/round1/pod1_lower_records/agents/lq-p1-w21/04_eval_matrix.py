"""Evaluate a given quotient matrix from a JSON file with strong bitset ILS.
Usage: 04_eval_matrix.py jsonfile {matrix|sample:N} d r iters restarts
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
    js = sys.argv[1]; key = sys.argv[2]; d = int(sys.argv[3]); r = int(sys.argv[4])
    iters = int(sys.argv[5]); restarts = int(sys.argv[6])
    with open(js) as f:
        data = json.load(f)
    if key.startswith("sample:"):
        M = np.array(data["samples"][int(key.split(":")[1])]["matrix"], dtype=np.int16)
    else:
        M = np.array(data[key], dtype=np.int16)
    D, triv, zc = K.D_of_matrix(M, d)
    print("M=", M.tolist(), "|D|=", len(D), "triv=", triv, "zc=", zc)
    if not triv:
        return
    t0 = time.time()
    adj = K.build_adj_bits(D, r)
    rng = np.random.default_rng(4242)
    cnt, mask = S.ils(adj, rng, iters=iters, restarts=restarts, verbose=True)
    factor = 7 ** (d - r)
    print(f"d={d} r={r} alpha={cnt} M_total={cnt*factor} factor={factor} time={time.time()-t0:.1f}s")
    print("S_vertices=", S.mask_to_list(mask))
    out = {"d": d, "r": r, "matrix": M.tolist(), "absD": len(D),
           "alpha_best": cnt, "S_vertices": S.mask_to_list(mask),
           "M_total": cnt * factor, "iters": iters, "restarts": restarts}
    fn = os.path.join(HERE, f"eval_d{d}_r{r}_absD{len(D)}.json")
    C.write_json(fn, out)
    print("wrote", fn)


if __name__ == "__main__":
    main()
