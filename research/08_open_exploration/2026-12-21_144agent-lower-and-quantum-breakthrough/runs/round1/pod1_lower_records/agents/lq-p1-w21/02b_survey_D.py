"""Survey |D| = |M({-1,0,1}^d)| for quotient maps M (r x d, rank r) with the
trivial-zero condition, and simulated-anneal to minimize |D|.
Usage: 02b_survey_D.py d r samples seed
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w21_common as C
import w21_coset as K


def climb(M, d, r, rng, nsteps=8000):
    M = np.array(M, dtype=np.int16).copy()
    D, triv, zc = K.D_of_matrix(M, d)
    if not triv:
        return None, None
    cur = len(D)
    best = cur
    bestM = M.copy()
    T = 0.7
    for it in range(nsteps):
        i = int(rng.integers(0, r)); j = int(rng.integers(0, d))
        old = int(M[i, j]); new = int(rng.integers(0, 7))
        if new == old:
            continue
        M[i, j] = new
        if K.matrix_rank_mod7(M) != r:
            M[i, j] = old
            T *= 0.9995
            continue
        D2, triv2, zc2 = K.D_of_matrix(M, d)
        if not triv2:
            M[i, j] = old
            T *= 0.9995
            continue
        s2 = len(D2)
        if s2 <= cur or rng.random() < np.exp(-(s2 - cur) / max(T, 1e-3)):
            cur = s2
            if s2 < best:
                best = s2
                bestM = M.copy()
        else:
            M[i, j] = old
        T *= 0.9995
    return bestM, best


def main():
    d = int(sys.argv[1]); r = int(sys.argv[2]); samples = int(sys.argv[3]); seed = int(sys.argv[4])
    rng = np.random.default_rng(seed)
    vals = []
    t0 = time.time()
    for s in range(samples):
        M = K.rand_matrix(d, r, rng)
        D, triv, zc = K.D_of_matrix(M, d)
        if triv:
            vals.append((len(D), M.tolist()))
    vals.sort(key=lambda t: t[0])
    print(f"d={d} r={r} trivial count {len(vals)}/{samples}")
    if not vals:
        return
    arr = [v[0] for v in vals]
    print("min|D|", arr[0], "q10", arr[len(arr)//10], "median", arr[len(arr)//2],
          "max", arr[-1], f"({time.time()-t0:.1f}s)")
    global_best = (arr[0], vals[0][1])
    ever_best = global_best
    for k in range(min(10, len(vals))):
        M0 = np.array(vals[k][1], dtype=np.int16)
        Mb, b = climb(M0, d, r, rng, nsteps=8000)
        if Mb is not None and b < global_best[0]:
            global_best = (b, Mb.tolist())
            print("  new best |D|", b, "matrix", Mb.tolist(), flush=True)
    out = {"d": d, "r": r, "random_min_absD": arr[0],
           "random_min_matrix": vals[0][1],
           "climb_best_absD": global_best[0], "climb_best_matrix": global_best[1]}
    fn = os.path.join(HERE, f"survey_D_d{d}_r{r}.json")
    C.write_json(fn, out)
    print("wrote", fn, "best", global_best[0])


if __name__ == "__main__":
    main()
