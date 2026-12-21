#!/usr/bin/env python3
"""Reconstruct and explicitly verify the D7 wr S2-invariant rank-16 sign matrix on C7^2
from outputs/symmetric_bounds_c7_4.json (wreath_n2)."""
import itertools
import json
import math
import os

import numpy as np


def compositions4(n):
    out = []
    for a in range(n + 1):
        for b in range(n + 1 - a):
            for c in range(n + 1 - a - b):
                out.append((a, b, c, n - a - b - c))
    return out


def type_of(g):
    t = [0, 0, 0, 0]
    for d in g:
        t[min(d % 7, (-d) % 7)] += 1
    return tuple(t)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "..", "outputs", "symmetric_bounds_c7_4.json")) as f:
        d = json.load(f)
    w = d["wreath_n2"]["w"]
    types = compositions4(2)
    tidx = {t: i for i, t in enumerate(types)}
    # f(g) = sum_f w_f sum_{y type f} cos(2 pi y.g/7) (real because type closed under negation)
    def f(g):
        g = tuple(g)
        val = 0.0
        for fi, ftype in enumerate(types):
            if w[fi] == 0.0:
                continue
            # enumerate y of type ftype
            s = 0.0
            for y in itertools.product(range(7), repeat=2):
                if type_of(y) == ftype:
                    dot = (y[0] * g[0] + y[1] * g[1]) % 7
                    s += math.cos(2 * math.pi * dot / 7.0)
            val += w[fi] * s
        return val

    verts = list(itertools.product(range(7), repeat=2))
    X = np.zeros((49, 49))
    for i, x in enumerate(verts):
        for j, y in enumerate(verts):
            X[i, j] = f(((x[0] - y[0]) % 7, (x[1] - y[1]) % 7))
    ev = np.linalg.eigvalsh(X)
    rank = int(np.sum(ev > 1e-8))
    off = [(i, j) for i in range(49) for j in range(49) if i != j]
    nonedges = [(i, j) for i, j in off if any(min((verts[i][k] - verts[j][k]) % 7, (verts[j][k] - verts[i][k]) % 7) >= 2 for k in range(2))]
    edges = [(i, j) for i, j in off if (i, j) not in set(nonedges)]
    # invariance checks: translation (add (1,0)), sign flip coordinate 0, coordinate swap
    def perm_matrix(mapping):
        P = np.zeros((49, 49))
        for i, v in enumerate(verts):
            j = verts.index(mapping(v))
            P[i, j] = 1.0
        return P
    gens = {
        "translate_(1,0)": lambda v: ((v[0] + 1) % 7, v[1]),
        "signflip_coord0": lambda v: ((-v[0]) % 7, v[1]),
        "swap": lambda v: (v[1], v[0]),
    }
    inv = {}
    for name, fn in gens.items():
        P = perm_matrix(fn)
        inv[name] = float(np.max(np.abs(P @ X @ P.T - X)))
    out = {
        "rank": rank,
        "lambda_min": float(ev.min()),
        "max_nonedge_entry": float(max(X[i, j] for i, j in nonedges)),
        "min_edge_entry": float(min(X[i, j] for i, j in edges)),
        "max_diag_dev_from_1": float(np.max(np.abs(np.diag(X) - 1.0))),
        "invariance_max_abs_diff": inv,
        "n_nonedges_ordered": len(nonedges),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
