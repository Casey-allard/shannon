#!/usr/bin/env python3
"""Local search for rank-1 cyclic torus packings (discovery only).

Exact reduction as in cyclic_search.py.  Greedy construction followed by
1-swap / 2-swap local search on the bitmask cover.
"""
from __future__ import annotations

import argparse
import json
import random
import time
from math import gcd

from cyclic_search import masks_for_M


def cover_or(cand, sel):
    c = 0
    for j in sel:
        c |= cand[j][0]
    return c


def local_opt(cand, full, sel, max_pass=100):
    d = len(sel)
    cov = cover_or(cand, sel)
    for _ in range(max_pass):
        improved = False
        best_gain = 0
        best_move = None
        for pos in range(d):
            rest = 0
            for k in range(d):
                if k != pos:
                    rest |= cand[sel[k]][0]
            rem = full & ~rest
            cur = cand[sel[pos]][0]
            cur_cov = (cur & rem).bit_count()
            # try all candidates for this position
            for j, (m, cl) in enumerate(cand):
                g = (m & rem).bit_count() - cur_cov
                if g > best_gain:
                    best_gain = g
                    best_move = (pos, j)
        if best_move is not None:
            sel[best_move[0]] = best_move[1]
            cov = cover_or(cand, sel)
            improved = True
        if not improved:
            break
    return sel, cov


def run(M, d, restarts=60, seed=0, time_limit=30.0):
    r, mm = masks_for_M(M)
    full = (1 << (M - 1)) - 1
    cand = [(m, cl) for m, cl in mm.items()]
    n = len(cand)
    rng = random.Random(seed)
    t0 = time.time()
    best = 0
    best_sel = None
    best_cs = None
    for it in range(restarts):
        if time.time() - t0 > time_limit:
            break
        # randomized greedy
        cov = 0
        sel = []
        for step in range(d):
            rem = full & ~cov
            if not rem:
                break
            scores = []
            for j, (m, cl) in enumerate(cand):
                sc = (m & rem).bit_count()
                if sc > 0:
                    scores.append((sc, j))
            scores.sort(reverse=True)
            maxsc = scores[0][0]
            delta = 0 if it == 0 else rng.choice([0, 0, 1, 2, 3, 5, 8, 13, 21])
            pool = [j for sc, j in scores if sc >= maxsc - delta][:16]
            pick = rng.choice(pool)
            cov |= cand[pick][0]
            sel.append(pick)
        while len(sel) < d:
            sel.append(rng.randrange(n))
        sel, cov = local_opt(cand, full, sel)
        # occasional random kick + re-opt
        if cov != full and rng.random() < 0.5:
            sel2 = list(sel)
            sel2[rng.randrange(d)] = rng.randrange(n)
            sel2, cov2 = local_opt(cand, full, sel2)
            if cov2.bit_count() >= cov.bit_count():
                sel, cov = sel2, cov2
        cnt = cov.bit_count()
        if cnt > best:
            best = cnt
            best_sel = list(sel)
        if cov == full:
            for attempt in range(50):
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
    ap.add_argument("--restarts", type=int, default=60)
    ap.add_argument("--time_limit", type=float, default=30.0)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    res = run(args.M, args.d, args.restarts, args.seed, args.time_limit)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
