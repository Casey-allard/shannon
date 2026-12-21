#!/usr/bin/env python3
"""Analyse the mapped 367 seed: distance distribution and first-order jam L.P."""
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
sys.path.insert(0, str(HERE))
import pod2_exact  # noqa: E402
import torus_pack as tp  # noqa: E402

SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"


def main():
    P = pod2_exact.load_points_txt(str(SEED), d=5)
    y = tp.seed_to_torus(P)
    M = y.shape[0]
    Dm = tp.wrap_diff(y)
    delta = np.abs(Dm)
    dinf = delta.max(axis=2) * 3.5
    iu = np.triu_indices(M, 1)
    vals = dinf[iu]
    c = Counter(np.round(vals, 6).tolist())
    print("pair distance histogram (original units):")
    for k in sorted(c):
        print(f"   d={k}: {c[k]} pairs ({c[k]/len(vals)*100:.2f}%)")

    # Tight pairs (d=1 exactly). For each: best coord (argmax delta), sign of diff.
    tight = {}
    for idx in range(len(iu[0])):
        i, j = int(iu[0][idx]), int(iu[1][idx])
        if dinf[i, j] <= 1.0 + 1e-12:
            k = int(delta[i, j].argmax())
            sgn = 1.0 if Dm[i, j, k] > 0 else -1.0
            tight[(i, j)] = (k, sgn)
    print("number of tight pairs at distance 1:", len(tight))

    # LP: variables v[0..5M-1], t ; max t
    # constraint: s*(v_ik - v_jk) >= t  =>  -s v_ik + s v_jk + t <= 0
    # |v_ik| <= 1 ; t <= 1
    nv = 5 * M
    nrows = len(tight)
    A = lil_matrix((nrows, nv + 1))
    for r, ((i, j), (k, s)) in enumerate(tight.items()):
        A[r, 5 * i + k] = -s
        A[r, 5 * j + k] = s
        A[r, nv] = 1.0
    A = A.tocsr()
    b = np.zeros(nrows)
    bounds = [(-1.0, 1.0)] * nv + [(-1.0, 1.0)]
    c = np.zeros(nv + 1); c[nv] = -1.0
    res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method="highs")
    print("LP status:", res.status, res.message)
    print("max first-order margin t =", -res.fun if res.fun is not None else None)
    if res.x is not None:
        t = res.x[nv]
        v = res.x[:nv].reshape(M, 5)
        print("t =", t, " |v|max =", np.abs(v).max(), " |mean v|=", np.abs(v.mean(axis=0)))
        # count active pairs with equality
        sat = 0
        for (i, j), (k, s) in tight.items():
            if abs(s * (v[i, k] - v[j, k]) - t) < 1e-7:
                sat += 1
        print("tight pairs saturating at t:", sat)


if __name__ == "__main__":
    main()
