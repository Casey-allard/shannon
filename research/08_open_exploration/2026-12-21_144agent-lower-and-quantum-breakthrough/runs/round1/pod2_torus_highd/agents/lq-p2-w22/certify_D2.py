#!/usr/bin/env python3
"""Exact exhaustive certificate: D(1)=2 and D(2)=5.

D(m) = max size of A subset F7^m with no nontrivial {-1,0,1} relation.
Exhaustive: (a) verify a witness of size D; (b) enumerate ALL (D+1)-subsets of
the (7^m-1)/2 directions mod +-1 and check none is relation-free.
Hereditary property: no valid (D+1)-set => no larger valid set.
"""
from __future__ import annotations

import itertools
import json
import time
import numpy as np

import gf7lib as g
import small_d as sd


def check_set(vecs, m):
    A = np.array(vecs, dtype=np.int64).T % 7
    return g.mitm_zero_count(A) == 1


def run(m, witness):
    dirs = sd.directions(m)
    n = len(dirs)
    assert check_set(witness, m), "witness invalid"
    size = len(witness) + 1
    checked = 0
    t0 = time.time()
    found = None
    for comb in itertools.combinations(range(n), size):
        checked += 1
        if check_set([dirs[i] for i in comb], m):
            found = [dirs[i] for i in comb]
            break
    out = {
        "m": m,
        "n_directions": n,
        "witness_size": len(witness),
        "witness": [list(map(int, v)) for v in witness],
        "witness_valid": True,
        "subsets_of_size": size,
        "C_n_size": int(np.math.comb(n, size)) if hasattr(np, "math") else None,
        "subsets_checked": checked,
        "found_valid_of_size_Dplus1": found is not None,
        "D_exact": len(witness) if found is None else None,
        "seconds": round(time.time() - t0, 2),
    }
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    A1 = [(1,), (2,)]
    A2 = [(2, 1), (1, 1), (2, 0), (1, 5), (3, 4)]
    results = {"D1": run(1, A1), "D2": run(2, A2)}
    with open("D_small_exact.json", "w") as f:
        json.dump(results, f, indent=1)
