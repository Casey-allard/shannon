#!/usr/bin/env python3
"""Greedy / randomized construction of dissociated sets in F_7^5.

A set of columns c_1..c_m in F_7^5 is dissociated iff all 2^m subset sums are
distinct, equivalently no nonzero x in {-1,0,1}^m has sum x_i c_i = 0.
Size 13 would give a valid H_8 = ker(P) (P = 5x13) with H_8 ∩ B = {0}.
"""
import numpy as np
import qlib
import json, sys, time

G = 7 ** 5
DIG = qlib.decode_indices(np.arange(G, dtype=np.int64), 5).astype(np.int16)
POW = (7 ** np.arange(5, dtype=np.int64))


def enc(Y):
    return (np.asarray(Y, dtype=np.int64) @ POW).astype(np.int64)


def shift_bool(D, c_dig):
    """Boolean array of D + c."""
    idx = np.flatnonzero(D)
    if idx.size == 0:
        return np.zeros(G, dtype=bool)
    nd = DIG[idx]
    out = np.zeros(G, dtype=bool)
    out[enc((nd + c_dig) % 7)] = True
    return out


def greedy(seed, max_m=13, verbose=False):
    rng = np.random.default_rng(seed)
    S = np.zeros(1, dtype=np.int64)  # subset sums
    D = np.zeros(G, dtype=bool); D[0] = True  # difference set S-S
    cols = []
    while len(cols) < max_m:
        missing = np.flatnonzero(~D)
        if missing.size == 0:
            break
        # random choice among missing
        c = int(missing[rng.integers(missing.size)])
        c_dig = DIG[c].astype(np.int16)
        # update S
        newS = enc((DIG[S].astype(np.int16) + c_dig) % 7)
        S2 = np.concatenate([S, newS])
        if np.unique(S2).size != S2.size:
            print("BUG collision")
            break
        S = S2
        # update D = D ∪ (D+c) ∪ (D-c)
        Dp = shift_bool(D, c_dig)
        Dm = shift_bool(D, (-c_dig) % 7)
        D = D | Dp | Dm
        cols.append(c)
        if verbose:
            print("m", len(cols), "|S|", S.size, "|D|", int(D.sum()), "missing", int((~D).sum()))
    return cols, S, D


if __name__ == "__main__":
    res = {}
    t0 = time.time()
    best = []
    sizes = []
    for seed in range(40):
        cols, S, D = greedy(seed, max_m=13)
        sizes.append(len(cols))
        if len(cols) > len(best):
            best = cols
            print("seed", seed, "size", len(cols), "cols", cols, "elapsed", round(time.time()-t0, 1), flush=True)
        if len(cols) == 13:
            print("FOUND 13!", cols, "seed", seed)
            break
    res["sizes"] = sizes
    res["best"] = best
    res["best_size"] = len(best)
    res["elapsed"] = round(time.time()-t0, 1)
    print(json.dumps(res))
    with open("dissoc_greedy_output.json", "w") as f:
        json.dump(res, f, indent=1)
