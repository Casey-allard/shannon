#!/usr/bin/env python3
"""Randomized greedy / local-search discovery for rank-1 cyclic torus packings.

Uses the exact reduction of cyclic_search.py:
  masks S(c) over t=1..M-1, need union of <= d masks = full; then gcd check.
Discovery only; any candidate is re-verified exactly.
"""
from __future__ import annotations

import argparse
import json
import random
import time
from math import gcd

from cyclic_search import masks_for_M, ceil_2M_over_7


def build(M, d, restarts=200, seed=0, time_limit=20.0):
    r, mm = masks_for_M(M)
    full = (1 << (M - 1)) - 1
    reps = list(mm.items())  # (mask, [c...])
    # sort reps by popcount descending; keep all unique masks
    cand = [(m, cl) for m, cl in reps]
    n = len(cand)
    pcs = [m.bit_count() for m, _ in cand]
    rng = random.Random(seed)
    t0 = time.time()
    best = 0
    best_sel = None
    for it in range(restarts):
        if time.time() - t0 > time_limit:
            break
        cov = 0
        sel = []
        for step in range(d):
            rem = full & ~cov
            if not rem:
                break
            # score all candidates by marginal coverage
            scores = []
            for j, (m, cl) in enumerate(cand):
                sc = (m & rem).bit_count()
                if sc > 0:
                    scores.append((sc, j))
            if not scores:
                break
            scores.sort(reverse=True)
            maxsc = scores[0][0]
            # randomized: choose among candidates with score >= maxsc - delta
            if it == 0:
                pick = scores[0][1]
            else:
                delta = rng.choice([0, 0, 0, 1, 2, 3, 5, 8])
                pool = [j for sc, j in scores if sc >= maxsc - delta][:12]
                pick = rng.choice(pool)
            cov |= cand[pick][0]
            sel.append(pick)
        extra_cov = cov.bit_count()
        if extra_cov > best:
            best = extra_cov
            best_sel = list(sel)
        if cov == full:
            # try select reps with gcd 1: here just try first reps and random reps
            for attempt in range(20):
                cs = []
                for j in sel:
                    cl = cand[j][1]
                    cs.append(cl[0] if attempt == 0 else rng.choice(cl))
                g = 0
                for c in cs:
                    g = gcd(g, c)
                if gcd(g, M) == 1:
                    return {"ok": True, "M": M, "d": d, "r": r, "c": cs,
                            "iter": it, "t": time.time() - t0}
    return {"ok": False, "M": M, "d": d, "r": r, "best_cov": best,
            "need": M - 1, "t": time.time() - t0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--M", type=int, required=True)
    ap.add_argument("--restarts", type=int, default=200)
    ap.add_argument("--time_limit", type=float, default=20.0)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    res = build(args.M, args.d, args.restarts, args.seed, args.time_limit)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
