#!/usr/bin/env python3
"""Deterministic search for dissociated column sets in F_7^r.

A set of d columns h_1,...,h_d in F_7^r is *dissociated* iff all 2^d subset
sums are distinct, equivalently there is no nonzero x in {0,+-1}^d with
sum_i x_i h_i = 0.  For H=[h_1..h_d] (r x d) this is equivalent to
C = ker(H) <= F_7^d satisfying C intersect {0,+-1}^d = {0}.

The greedy randomized construction below adds columns one at a time; a new
candidate h is accepted only if the translated subset-sum set S+h is disjoint
from S (so the subset sums stay distinct).  Everything is exact integer
arithmetic; a final check enumerates all 2^d subset sums.

Usage:
  python search_dissociated.py                 # verify stored columns only (fast)
  python search_dissociated.py --rediscover    # rerun the deterministic search
All Python runs must use the pinned interpreter and -B -W error.
"""
from __future__ import annotations
import argparse
import itertools
import json
import random
import time

from torus_engine import FOUND_COLUMNS, dissociated_subset_sums, matrix_rank

R = 7


def addv(a, b, r):
    return tuple((x + y) % R for x, y in zip(a, b))


def all_vectors(r):
    return [v for v in itertools.product(range(R), repeat=r) if any(v)]


def greedy_trial(r, d, rng, vectors):
    """One randomized greedy construction attempt; returns list or None."""
    S = {(0,) * r}
    hs = []
    for _ in range(d):
        cand = vectors[:]
        rng.shuffle(cand)
        found = None
        for h in cand:
            if h in S:
                continue
            Sh = {addv(s, h, r) for s in S}
            if not (Sh & S):
                found = h
                break
        if found is None:
            return None
        hs.append(found)
        S |= {addv(s, found, r) for s in S}
    return hs


def find_dissociated(r, d, seed, trials=3000):
    rng = random.Random(seed)
    vectors = all_vectors(r)
    for _ in range(trials):
        got = greedy_trial(r, d, rng, vectors)
        if got is not None:
            return got
    return None


def verify_columns(d, r, cols):
    H = [[cols[j][i] % R for j in range(d)] for i in range(r)]
    return {
        "d": d, "r": r,
        "dissociated": dissociated_subset_sums(cols, r),
        "rank_H": matrix_rank(H),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rediscover", action="store_true")
    ap.add_argument("--max-seeds", type=int, default=200)
    args = ap.parse_args()
    out = {"stored_columns_verification": {}, "rediscovered": {}}
    for d in range(4, 11):
        r, stored = FOUND_COLUMNS[d]
        v = verify_columns(d, r, stored)
        ok = v["dissociated"]["all_distinct"] and v["rank_H"] == r
        out["stored_columns_verification"][str(d)] = {
            "r": r, "k": d - r, "M": 7 ** (d - r),
            "columns": [list(c) for c in stored],
            "all_subset_sums_distinct": v["dissociated"]["all_distinct"],
            "num_distinct_subset_sums": v["dissociated"]["num_distinct_sums"],
            "rank_H": v["rank_H"], "ok": ok,
        }
        print(f"verify d={d} r={r} M={7**(d-r)} dissociated={v['dissociated']['all_distinct']} rank={v['rank_H']} ok={ok}", flush=True)
    if args.rediscover:
        t0 = time.time()
        for d in range(4, 11):
            r = FOUND_COLUMNS[d][0]
            target_k = d - r
            # expected column count d
            found = None
            for seed in range(args.max_seeds):
                hs = find_dissociated(r, d, seed, trials=3000)
                if hs is not None:
                    found = (seed, hs)
                    break
            if found is None:
                print(f"rediscover d={d} r={r}: NOT FOUND within {args.max_seeds} seeds", flush=True)
                out["rediscovered"][str(d)] = {"found": False}
            else:
                seed, hs = found
                check = verify_columns(d, r, hs)
                out["rediscovered"][str(d)] = {
                    "found": True, "seed": seed, "r": r, "k": target_k,
                    "columns": [list(x) for x in hs],
                    "dissociated": check["dissociated"],
                    "rank_H": check["rank_H"],
                }
                print(f"rediscover d={d} r={r}: seed={seed} columns={hs} ok={check['dissociated']['all_distinct'] and check['rank_H']==r} t={time.time()-t0:.1f}s", flush=True)
        out["rediscover_seconds"] = round(time.time() - t0, 2)
    with open("search_dissociated_results.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("wrote search_dissociated_results.json", flush=True)


if __name__ == "__main__":
    main()
