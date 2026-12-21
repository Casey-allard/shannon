#!/usr/bin/env python3
"""Differential-evolution (global) search for low G_p at d=2, selected p."""
import json
import sys
import numpy as np
from scipy.optimize import differential_evolution

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PAIRS = [(u, v) for u in range(7) for v in [(u + 1) % 7, (u - 1) % 7]]


def build(x, d=2):
    M = np.zeros((7 * d, 7 * d), dtype=complex)
    for v in range(7):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (u, v) in PAIRS:
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = \
            (x[k:k + d * d] + 1j * x[k + d * d:k + 2 * d * d]).reshape(d, d)
        k += 2 * d * d
    return M


def obj_fun(x, p):
    M = build(x, 2)
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > 1e-10]
    return float(np.sum(s ** p) / 2.0)


def main():
    nv = 4 * len(PAIRS) * 2  # len(PAIRS)=14 -> 112
    res = {}
    for p in [0.05, 0.2, 0.5]:
        r = differential_evolution(lambda x: obj_fun(x, p), [(-4.0, 4.0)] * nv,
                                   seed=42 + int(100 * p), maxiter=45, popsize=5,
                                   tol=1e-7, polish=False, updating="immediate",
                                   workers=1)
        M = build(r.x, 2)
        s = np.linalg.svd(M, compute_uv=False)
        s = s[s > 1e-10]
        val = float(np.sum(s ** p) / 2.0)
        res[str(p)] = dict(value=val, de_fun=float(r.fun),
                           clique_bound=3.5 * 2 ** p,
                           n_singular=int(len(s)))
        print(f"DE d=2 p={p}: best G_p <= {val:.6f} (clique bound {3.5*2**p:.6f})", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
