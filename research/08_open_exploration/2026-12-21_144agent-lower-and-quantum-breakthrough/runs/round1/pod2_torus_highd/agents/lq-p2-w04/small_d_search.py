#!/usr/bin/env python3
"""Random / exhaustive search for best lattice index M in small dimensions.

Canonical column-HNF lower triangular B: diagonal d_i>0, 0 <= B[i][j] < d_i for i>j.
Packing condition is translation/permutation invariant; index M = prod d_i.
"""
from __future__ import annotations

import argparse
import itertools
import json
import random
import time

from search_tools import evaluate_B


def random_lower_tri(diag, rng, reduced=True):
    d = len(diag)
    B = [[0] * d for _ in range(d)]
    for i in range(d):
        B[i][i] = diag[i]
        for j in range(i):
            B[i][j] = rng.randrange(diag[i]) if reduced else rng.randrange(-diag[i], diag[i] + 1)
    return B


def diag_tuples_with_product(d, lo, hi, last_max=3, min_diag=1):
    """All ordered d-tuples diag with lo<=prod<=hi, diag[-1]<=last_max."""
    res = []

    def rec(prefix, prod):
        k = len(prefix)
        if k == d - 1:
            # choose last
            for last in range(1, last_max + 1):
                if prod * last >= lo and prod * last <= hi:
                    res.append(tuple(prefix + [last]))
            return
        # bound remaining
        maxd = hi // prod if prod else hi
        for x in range(1, int(maxd) + 1):
            rec(prefix + [x], prod * x)

    rec([], 1)
    return res


def random_search(d, lo, hi, n_per_tuple=20, seed=0, last_max=3, verbose=False):
    rng = random.Random(seed)
    tuples = diag_tuples_with_product(d, lo, hi, last_max=last_max)
    best = {}
    t0 = time.time()
    for diag in tuples:
        M = 1
        for x in diag:
            M *= x
        for _ in range(n_per_tuple):
            B = random_lower_tri(diag, rng)
            r = evaluate_B(B)
            if r is None:
                continue
            key = r["ok"]
            if r["ok"]:
                if M not in best or r["min_cyc"] > best[M]["min_cyc"]:
                    best[M] = {"M": M, "min_cyc": r["min_cyc"], "ratio": r["ratio"],
                               "B": B, "diag": list(diag)}
            # also track best ratio for each diag
        if verbose:
            print("diag", diag, "M", M, flush=True)
    return best, len(tuples), time.time() - t0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, default=4)
    ap.add_argument("--lo", type=int, default=1)
    ap.add_argument("--hi", type=int, default=121)
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="d4")
    a = ap.parse_args()
    best, ntup, dt = random_search(a.d, a.lo, a.hi, a.n, a.seed, verbose=False)
    print("d", a.d, "ntuples", ntup, "time %.1f" % dt)
    for M in sorted(best):
        r = best[M]
        print("M", M, "min_cyc", r["min_cyc"], "ratio %.4f" % r["ratio"], "diag", r["diag"], "B", r["B"])
    with open(f"{a.tag}_best.json", "w") as f:
        json.dump({"d": a.d, "best": {str(M): r for M, r in best.items()},
                   "best_M": max(best) if best else None}, f, indent=1)
