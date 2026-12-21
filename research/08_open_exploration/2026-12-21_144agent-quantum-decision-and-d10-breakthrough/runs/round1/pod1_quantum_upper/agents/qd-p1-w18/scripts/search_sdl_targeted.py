#!/usr/bin/env python3
"""Targeted numerical feasibility search for SDL (direct-sum form).

We sample rank profiles on (message i, column b) pairs with per-message total
dimension <= d (needed for direct sum in C^d) and per-column total <= d.
Minimise cross-message overlap penalty on the Stiefel product with Adam.
A zero-penalty point with sum dim(V_i) > 3d refutes SDL.
"""
import argparse
import itertools
import json
import numpy as np
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from search_sdl import run_profile


def sample_profile(d, m, rng, style):
    while True:
        ranks = np.zeros((m, 7), dtype=int)
        if style == "one_per_col":
            # each message gets total d dimensions split over random columns
            for i in range(m):
                rem = d
                cols = rng.permutation(7)
                for b in cols:
                    if rem == 0:
                        break
                    k = rng.integers(1, rem + 1)
                    ranks[i, b] = k
                    rem -= k
        elif style == "rank1_three":
            for i in range(m):
                cols = rng.choice(7, size=3, replace=False)
                for b in cols:
                    ranks[i, b] = 1
        elif style == "rank1_four":
            for i in range(m):
                cols = rng.choice(7, size=4, replace=False)
                for b in cols:
                    ranks[i, b] = 1
        elif style == "two_blocks":
            for i in range(m):
                a = 1 + rng.integers(0, max(1, d - 1))
                cols = rng.choice(7, size=2, replace=False)
                ranks[i, cols[0]] = a
                ranks[i, cols[1]] = d - a
        if np.all(ranks.sum(axis=1) <= d) and np.all(ranks.sum(axis=0) <= d):
            return ranks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--steps", type=int, default=300)
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--d", type=int, default=3)
    ap.add_argument("--m", type=int, default=4)
    ap.add_argument("--style", default="rank1_three")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    results = []
    candidates = []
    for t in range(args.n):
        ranks = sample_profile(args.d, args.m, rng, args.style)
        res = run_profile(args.d, args.m, ranks, rng, steps=args.steps, lr=0.08)
        res["pen"] = float(res["pen"])
        res["target"] = int(ranks.sum())
        results.append(res)
        if res["pen"] < 1e-9:
            print(f"FEASIBLE t={t} pen={res['pen']:.2e} dims={res['dims']} "
                  f"target={res['target']} ranks={ranks.tolist()}", flush=True)
            if res["total"] > 3 * args.d:
                candidates.append(res)
        if t % 10 == 0:
            feasible = [r for r in results if r["pen"] < 1e-9]
            best = min(results, key=lambda r: r["pen"])
            print(f"[{t}/{args.n}] pen={res['pen']:.2e} bestpen={best['pen']:.2e} "
                  f"feasible={len(feasible)} max_feas_total="
                  f"{max([r['total'] for r in feasible], default=0)}", flush=True)
    out = dict(seed=args.seed, d=args.d, m=args.m, style=args.style,
               results=results, candidates=candidates)
    if args.out:
        with open(args.out, "w") as f:
            json.dump(out, f, indent=2)
    print("done candidates", len(candidates), flush=True)


if __name__ == "__main__":
    main()
