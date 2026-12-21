#!/usr/bin/env python3
"""Random rank-pattern search for C7 cross-orthogonal subspace families
with potential sum_i dim V_i > 3d (candidate counterexamples)."""
from __future__ import annotations
import json, sys, time, argparse
import numpy as np
from opt import run_pattern, Problem, optimize, span_ranks


def random_pattern(rng, d, m, style="balanced", fill_prob=1.0):
    active = []
    if style == "lines":
        # each column: choose subset of messages, each rank 1
        for b in range(7):
            perm = rng.permutation(m)
            k = rng.integers(1, d + 1)
            for i in perm[:k]:
                if rng.random() < fill_prob:
                    active.append((int(i), b, 1))
    elif style == "balanced":
        for b in range(7):
            perm = rng.permutation(m)
            rem = d
            for i in perm:
                if rem <= 0:
                    break
                if rng.random() > fill_prob:
                    continue
                r = int(rng.integers(1, rem + 1))
                active.append((int(i), b, r))
                rem -= r
    return active


def potential(active, d):
    by = {}
    for i, b, r in active:
        by.setdefault(i, 0)
        by[i] += r
    return sum(min(d, s) for s in by.values())


PER_COL_CACHE = {}


def per_col_partitions(d):
    """All tuples of (message_count-based) rank multisets summing <= d."""
    def rec(rem, maxparts, cur):
        yield tuple(cur)
        if maxparts == 0:
            return
        for r in range(1, rem + 1):
            cur.append(r)
            yield from rec(rem - r, maxparts - 1, cur)
            cur.pop()
    return list(rec(d, d, []))


def sample_pattern(rng, d, m, mode):
    """Random pattern per column from a rank-multiset distribution, then assign messages."""
    parts = per_col_partitions(d)
    active = []
    for b in range(7):
        if mode == "sparse":
            # weight towards total w in {d-1,d}
            cand = [p for p in parts if len(p) <= 3 and sum(p) >= max(1, d - 1)]
        elif mode == "lines":
            cand = [p for p in parts if all(r == 1 for r in p) and len(p) >= 1]
        elif mode == "mix":
            cand = [p for p in parts if len(p) >= 2]
        else:
            cand = parts
        p = cand[rng.integers(len(cand))]
        msgs = rng.permutation(m)[:len(p)]
        for i, r in zip(msgs, p):
            active.append((int(i), b, int(r)))
    return active


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, default=4)
    ap.add_argument("--m", type=int, default=4)
    ap.add_argument("--trials", type=int, default=100)
    ap.add_argument("--mode", default="sparse")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--iters", type=int, default=2500)
    ap.add_argument("--restarts", type=int, default=2)
    ap.add_argument("--target", type=float, default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    target = args.target if args.target is not None else 3 * args.d
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    best = None
    found = []
    feasible_count = 0
    tried = 0
    for tr in range(args.trials):
        active = sample_pattern(rng, args.d, args.m, args.mode)
        pot = potential(active, args.d)
        if pot <= target:
            continue
        tried += 1
        res = run_pattern(args.d, active, iters=args.iters, restarts=args.restarts,
                          seed=args.seed * 100000 + tr)
        res["potential"] = pot
        res["trial"] = tr
        best = res
        if res["feasible"]:
            feasible_count += 1
            print("FEASIBLE", tr, "sum", res["sum_span"], "pot", pot, "active", active, flush=True)
            if res["sum_span"] > target:
                found.append(res)
                print("FOUND COUNTEREXAMPLE", flush=True)
                break
            if best is None or res["sum_span"] > best.get("sum_span", -1):
                pass
        if tr % 10 == 0:
            print("tr", tr, "tried", tried, "feas", feasible_count, "lastloss", res["loss"],
                  "bestsum", max([f["sum_span"] for f in found], default=None),
                  "elapsed", round(time.time() - t0, 1), flush=True)
    out = {"args": vars(args), "found": found, "feasible_count": feasible_count,
           "tried_high_potential": tried, "elapsed": time.time() - t0}
    print("SUMMARY", json.dumps(out)[:2000])
    if args.out:
        json.dump(out, open(args.out, "w"), indent=1)
