#!/usr/bin/env python3
"""Search D(m) = max |A| subset F7^m with no nontrivial {-1,0,1} relation.

Equivalent dual form: an m x d parity-check matrix whose kernel avoids B\\{0}.
A valid m x d matrix gives a linear code H = ker A <= F7^d of dimension d-m
with H cap {-1,0,1}^d = {0}, i.e. an independent set of size 7^{d-m} in C7^{box d}.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
import numpy as np

import gf7lib as g

P = 7


def all_directions(m):
    """Canonical representatives of nonzero F7^m vectors modulo +-1."""
    vals = np.array(list(itertools.product(range(P), repeat=m)), dtype=np.int8)
    nz = vals.any(axis=1)
    v = vals[nz]
    first_idx = np.argmax(v != 0, axis=1)
    first = v[np.arange(len(v)), first_idx]
    v = v[(first >= 1) & (first <= 3)]
    return v.astype(np.int64)


def encode(vec, m):
    return int(sum(int(vec[i]) * (P ** (m - 1 - i)) for i in range(m)))


def greedy_trial(m, dirs, dir_idx, rng, length_bias=0.0):
    """Random greedy construction of a valid ternary-zero-sum-free set."""
    shape = (7,) * m
    T = np.zeros(shape, dtype=bool)
    T[(0,) * m] = True
    chosen = []
    while True:
        allowed_mask = ~T.ravel()[dir_idx]
        allowed = np.nonzero(allowed_mask)[0]
        if allowed.size == 0:
            break
        pick = int(allowed[rng.integers(0, allowed.size)])
        v = dirs[pick]
        chosen.append(v)
        vt = tuple(int(x) for x in v)
        neg = tuple(int((-x) % P) for x in v)
        axes = tuple(range(m))
        T = T | np.roll(T, vt, axis=axes) | np.roll(T, neg, axis=axes)
    return chosen


def greedy_search(m, trials, seed=0, time_limit=None):
    rng = np.random.default_rng(seed)
    dirs = all_directions(m)
    dir_idx = np.array([encode(v, m) for v in dirs], dtype=np.int64)
    best = []
    t0 = time.time()
    for t in range(trials):
        cur = greedy_trial(m, dirs, dir_idx, rng)
        if len(cur) > len(best):
            best = cur
            print(f"  m={m} trial {t}: new best {len(best)}  t={time.time()-t0:.1f}s", flush=True)
        if time_limit is not None and time.time() - t0 > time_limit:
            print(f"  m={m} time limit after {t+1} trials", flush=True)
            break
    return best


def relation_count(A):
    """Number of nonzero x in {-1,0,1}^d with A x = 0; A shape (m,d)."""
    return g.mitm_zero_count(np.asarray(A, dtype=np.int64) % P) - 1


if __name__ == "__main__":
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 500
    tl = float(sys.argv[3]) if len(sys.argv) > 3 else 60.0
    t0 = time.time()
    best = greedy_search(m, trials, seed=12345, time_limit=tl)
    A = np.array(best, dtype=np.int64).T  # m x len
    rc = relation_count(A)
    out = {
        "m": m,
        "D_lower": len(best),
        "relation_count": int(rc),
        "vectors": [list(map(int, v)) for v in best],
        "trials": trials,
        "seconds": round(time.time() - t0, 2),
    }
    print(json.dumps({k: out[k] for k in ("m", "D_lower", "relation_count", "trials", "seconds")}))
    with open(f"out_D{m}.json", "w") as f:
        json.dump(out, f, indent=1)
