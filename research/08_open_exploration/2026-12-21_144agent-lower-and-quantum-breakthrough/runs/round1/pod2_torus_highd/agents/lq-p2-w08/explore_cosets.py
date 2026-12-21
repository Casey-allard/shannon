#!/usr/bin/env python3
"""Fast randomized greedy / local search for H-invariant codes in Z_7^d."""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

from coset_common import (all_box, decode_rows, encode_rows, phi_vec,
                          quotient_map, random_subspace, valid_subspace)


def greedy_ins(offsets_off, m, n, rng, v_to_vec, vec_to_enc):
    """One randomized greedy maximal independent set.

    offsets_off: encoded nonzero D offsets.
    v_to_vec: decode table (n x m).
    vec_to_enc: encode function on (k x m).
    """
    order = rng.permutation(n)
    blocked = np.zeros(n, dtype=bool)
    S = []
    for v in order:
        if blocked[v]:
            continue
        S.append(int(v))
        # block v+d for all d in D (including v itself)
        vv = v_to_vec[v]
        W = (vv[None, :] + D_vecs) % 7
        blocked[vec_to_enc(W)] = True
    return S


def greedy_from_seed(D_vecs, offsets_off, m, n, rng, v_to_vec, vec_to_enc, seed):
    blocked = np.zeros(n, dtype=bool)
    S = []
    for v in seed:
        v = int(v)
        if blocked[v]:
            return None
        S.append(v)
        W = (v_to_vec[v][None, :] + D_vecs) % 7
        blocked[vec_to_enc(W)] = True
    order = rng.permutation(n)
    for v in order:
        if blocked[v]:
            continue
        S.append(int(v))
        W = (v_to_vec[v][None, :] + D_vecs) % 7
        blocked[vec_to_enc(W)] = True
    return S


def local_improve(D_vecs, offsets_off, m, n, rng, v_to_vec, vec_to_enc, S,
                  time_limit=30.0):
    """Iterated local search: remove a random selected vertex / small cluster,
    refill greedily; keep improvements or equal-size sideways moves."""
    t0 = time.time()
    best = list(S)
    cur = list(S)
    cur_set = set(cur)
    while time.time() - t0 < time_limit:
        k = len(cur)
        # remove 1..3 random selected vertices
        rem = rng.integers(1, min(4, k + 1))
        kill_idx = rng.choice(len(cur), size=int(rem), replace=False)
        killed = [cur[i] for i in kill_idx]
        base = [v for i, v in enumerate(cur) if i not in set(int(x) for x in kill_idx)]
        # rebuild blocked
        blocked = np.zeros(n, dtype=bool)
        for v in base:
            W = (v_to_vec[v][None, :] + D_vecs) % 7
            blocked[vec_to_enc(W)] = True
        # candidate pool: unblocked vertices; try random order refill
        cand = np.nonzero(~blocked)[0]
        rng.shuffle(cand)
        S2 = list(base)
        for v in cand:
            if blocked[v]:
                continue
            S2.append(int(v))
            W = (v_to_vec[v][None, :] + D_vecs) % 7
            blocked[vec_to_enc(W)] = True
            if len(S2) > k + 8:
                break
        if len(S2) > len(best):
            best = list(S2)
            cur = S2
        elif len(S2) >= k or rng.random() < 0.05:
            cur = S2
        if len(best) >= getattr(local_improve, "target", 10 ** 9):
            break
    return best


def setup(d, r, rng_seed, ntries=300, prefer=None):
    rng = np.random.default_rng(rng_seed)
    B = all_box(d)
    found = []
    seen = set()
    for _ in range(ntries):
        H = [[rng.integers(0, 7) for _ in range(d)] for _ in range(r)]
        ok, data = valid_subspace(np.array(H), d, B)
        if not ok:
            continue
        R, pivs, free, D = data
        key = tuple(map(tuple, R.tolist()))
        if key in seen:
            continue
        seen.add(key)
        found.append(data)
    return found


def main():
    global D_vecs
    d = int(sys.argv[1])
    r = int(sys.argv[2])
    target_k = int(sys.argv[3])
    nH = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    secs = float(sys.argv[5]) if len(sys.argv) > 5 else 20.0
    rng_seed = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    B = all_box(d)
    m = d - r
    n = 7 ** m
    rng = np.random.default_rng(rng_seed)
    Hs = setup(d, r, rng_seed, ntries=400)
    print(f"d={d} r={r} m={m} n={n} valid_subspaces_found={len(Hs)}", flush=True)
    v_to_vec = decode_rows(np.arange(n, dtype=np.int64), m)
    vec_to_enc = lambda W: encode_rows(W, m)
    best_overall = (0, None)
    for hi, data in enumerate(Hs[:nH]):
        R, pivs, free, D = data
        D = np.unique(D, axis=0)
        # D must equal phi(B) injective -> len(D)=3^d
        D_enc = np.unique(encode_rows(D, m))
        offsets_off = D_enc[D_enc != 0]
        D_vecs = decode_rows(D_enc, m)
        # one fast greedy
        S = greedy_ins(offsets_off, m, n, rng, v_to_vec, vec_to_enc)
        if len(S) > best_overall[0]:
            best_overall = (len(S), (hi, S))
        print(f" H{hi}: greedy k={len(S)}", flush=True)
        if len(S) >= target_k:
            break
    print("BEST", best_overall[0], "target", target_k, flush=True)


if __name__ == "__main__":
    main()
