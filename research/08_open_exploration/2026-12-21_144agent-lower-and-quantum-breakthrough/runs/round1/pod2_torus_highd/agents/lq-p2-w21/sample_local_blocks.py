#!/usr/bin/env python3
"""Sample valid r=2 local parity-check blocks of length 5 and compute exact quotient data."""
from __future__ import annotations

import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np

P = 7
OUT = Path(__file__).resolve().parent


def enc(arr, r):
    arr = np.asarray(arr, dtype=np.int64)
    return arr @ (P ** np.arange(r, dtype=np.int64))


B5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64) % P


def rank_mod7(A):
    M = np.array(A, dtype=np.int64) % P
    m, n = M.shape
    r = 0
    for c in range(n):
        nz = np.nonzero(M[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        M[[r, i]] = M[[i, r]]
        M[r] = (M[r] * pow(int(M[r, c]), -1, P)) % P
        for j in range(m):
            if j != r and M[j, c] % P:
                M[j] = (M[j] - int(M[j, c]) * M[r]) % P
        r += 1
    return r


def quotient_data(A):
    r = A.shape[0]
    Gsize = P ** r
    # relation count in {-1,0,1}^5 \ {0}: A b =0
    y = (B5 @ A.T) % P
    counts = Counter(enc(y, r).tolist())
    zero_count = counts.get(0, 0)
    valid = (zero_count == 1)
    F = sorted(counts.keys())
    Fset = set(F)
    # exact local alpha by brute max clique on missing set
    missing = [i for i in range(Gsize) if i not in Fset]
    coords = [(i % P, i // P) for i in range(Gsize)]
    adj = {}
    for x in missing:
        ax = coords[x]
        adj[x] = set()
        for y in missing:
            if x == y:
                continue
            ay = coords[y]
            d = ((ax[0] - ay[0]) % P, (ax[1] - ay[1]) % P)
            if d[0] + P * d[1] not in Fset:
                adj[x].add(y)
    best = 0

    def expand(sz, cand):
        nonlocal best
        if sz + len(cand) <= best:
            return
        if not cand:
            if sz > best:
                best = sz
            return
        cl = list(cand)
        for i, v in enumerate(cl):
            if sz + len(cl) - i <= best:
                return
            expand(sz + 1, cand.intersection(adj[v]))
            cand = cand - {v}

    expand(0, set(missing))
    alpha = int(best + 1)  # add vertex 0, adjacent to all missing
    return valid, zero_count, tuple(F), alpha


def main():
    rng = np.random.default_rng(20261222)
    trials = 12000
    valid_examples = {}
    Fsize_hist = Counter()
    alpha_hist = Counter()
    bad_hist = Counter()
    valid_count = 0
    for t in range(1, trials + 1):
        A = rng.integers(0, P, size=(2, 5), dtype=np.int64)
        if rank_mod7(A) != 2:
            continue
        # fast valid check using counts (B5 small)
        y = (B5 @ A.T) % P
        zi = enc(y, 2)
        # count zeros via np.count_nonzero
        z = int(np.count_nonzero(zi == 0))
        bad_hist[z - 1] += 1
        if z != 1:
            continue
        valid_count += 1
        # compute F once valid; relation count already exact exhaustive over 3^5
        F = tuple(sorted(set(zi.tolist())))
        Fsize_hist[len(F)] += 1
        # store at most a few representatives per F mask
        if F not in valid_examples:
            valid, zc, Ft, alpha = quotient_data(A)
            valid_examples[F] = {"A": A.tolist(), "F_size": len(F),
                                 "missing": [i for i in range(49) if i not in set(F)],
                                 "alpha_quotient": alpha}
            alpha_hist[alpha] += 1
    out = {
        "trials": trials,
        "rng_seed": 20261222,
        "valid_count": valid_count,
        "bad_vector_histogram": {str(k): int(v) for k, v in sorted(bad_hist.items())},
        "F_size_histogram": {str(k): int(v) for k, v in sorted(Fsize_hist.items())},
        "unique_F_masks": len(valid_examples),
        "local_alpha_histogram_over_unique_masks": {str(k): int(v) for k, v in sorted(alpha_hist.items())},
        "examples_sorted_by_F_size": sorted(valid_examples.values(), key=lambda x: (x["F_size"], x["alpha_quotient"]))[:20],
        "all_examples": list(valid_examples.values()),
    }
    (OUT / "local_block_n5_sample.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: out[k] for k in ("trials", "valid_count", "bad_vector_histogram", "F_size_histogram", "unique_F_masks", "local_alpha_histogram_over_unique_masks")}, indent=2))


if __name__ == "__main__":
    main()
