#!/usr/bin/env python3
"""enumerate_moves.py -- exhaustive one-move order families for n21 / n27.

Spaces:
  n21 : S_21 orders of D7721          (evaluated by C++ trie, m=7721,n=21)
  n27d: S_27 orders of D27, direct    (C++ trie on D27, m=84931,n=27)
  n27c: S_27 orders of D27, composite (r21(pi|21) + r6(pi|6); exact by the
        block additivity theorem, verified against direct C++ to ~1e-12)

Families (permutations of identity order):
  adjacent_swaps, transpositions, insertions, reversals, block_swaps,
  three_cycles, double_transpositions.

Baseline = identity order.  For each family we report count evaluated, count
strictly below baseline (val < base - margin), count tied (|val-base|<=margin),
count worse, min value and argmin order.  margin default 1e-9 (float C++ sum
noise is ~5e-12 for n27, ~1e-14 for n21).
"""
from __future__ import annotations

import argparse
import itertools
import json
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n27_lib as L  # noqa: E402
import decimal_stats as DS  # noqa: E402

_G = {}


def _init(space):
    _G["space"] = space
    if space == "n21":
        D, wt = L.build_D21()
        _G["fo"] = L.FastOrderEvalN(D, wt)
        _G["base"] = _G["fo"].rphi(list(range(21)))
    elif space == "n27d":
        D, wt = L.materialize_D27()
        _G["fo"] = L.FastOrderEvalN(D, wt)
        _G["base"] = _G["fo"].rphi(list(range(27)))
    elif space == "n27c":
        D21, w21 = L.build_D21()
        D6, w6 = L.build_D6()
        _G["fo21"] = L.FastOrderEvalN(D21, w21)
        _G["fo6"] = L.FastOrderEvalN(D6, w6)
        _G["base"] = _G["fo21"].rphi(list(range(21))) + _G["fo6"].rphi(list(range(6)))
    else:
        raise SystemExit("bad space")


def _eval(perm):
    sp = _G["space"]
    if sp in ("n21", "n27d"):
        return _G["fo"].rphi(list(perm))
    r21 = [x for x in perm if x < 21]
    r6 = [x - 21 for x in perm if x >= 21]
    return _G["fo21"].rphi(r21) + _G["fo6"].rphi(r6)


def _work(args):
    chunk, base, margin = args
    stats = {}
    top = []
    for family, perm in chunk:
        v = _eval(perm)
        st = stats.setdefault(family, {"n": 0, "below": 0, "tie": 0, "worse": 0,
                                       "min": float("inf"), "argmin": None})
        st["n"] += 1
        if v < base - margin:
            st["below"] += 1
        elif abs(v - base) <= margin:
            st["tie"] += 1
        else:
            st["worse"] += 1
        if v < st["min"]:
            st["min"] = v
            st["argmin"] = list(perm)
        if len(top) < 8 or v < top[-1][0]:
            top.append((v, list(perm)))
            top.sort(key=lambda t: t[0])
            top = top[:8]
    return stats, top


def make_moves(n, families):
    """Yield (family, perm) for requested families; dedup within each family."""
    idp = list(range(n))
    out = []

    def add(fam, perm):
        out.append((fam, tuple(perm)))

    if "adjacent_swaps" in families:
        for i in range(n - 1):
            p = idp[:]
            p[i], p[i + 1] = p[i + 1], p[i]
            add("adjacent_swaps", p)
    if "transpositions" in families:
        for i, j in itertools.combinations(range(n), 2):
            p = idp[:]
            p[i], p[j] = p[j], p[i]
            add("transpositions", p)
    if "insertions" in families:
        seen = set()
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                p = idp[:]
                x = p.pop(i)
                p.insert(j, x)
                t = tuple(p)
                if t not in seen:
                    seen.add(t)
                    add("insertions", p)
    if "reversals" in families:
        for i, j in itertools.combinations(range(n), 2):
            p = idp[:]
            p[i:j + 1] = p[i:j + 1][::-1]
            add("reversals", p)
    if "block_swaps" in families:
        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n + 1):
                    p = idp[:i] + idp[j:k] + idp[i:j] + idp[k:]
                    add("block_swaps", p)
    if "three_cycles" in families:
        for a, b, c in itertools.combinations(range(n), 3):
            p = idp[:]
            p[a], p[b], p[c] = idp[b], idp[c], idp[a]
            add("three_cycles", p)
            p2 = idp[:]
            p2[a], p2[b], p2[c] = idp[c], idp[a], idp[b]
            add("three_cycles", p2)
    if "double_transpositions" in families:
        for a, b, c, d in itertools.combinations(range(n), 4):
            for pairs in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
                p = idp[:]
                for x, y in pairs:
                    p[x], p[y] = idp[y], idp[x]
                add("double_transpositions", p)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--space", required=True, choices=["n21", "n27d", "n27c"])
    ap.add_argument("--families", default="all")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--margin", type=float, default=1e-9)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-evals", type=int, default=0)
    args = ap.parse_args()
    n = 21 if args.space == "n21" else 27
    fams = ["adjacent_swaps", "transpositions", "insertions", "reversals",
            "block_swaps", "three_cycles", "double_transpositions"]
    if args.families != "all":
        fams = args.families.split(",")
    t0 = time.time()
    moves = make_moves(n, fams)
    if args.max_evals:
        moves = moves[:args.max_evals]
    print(f"[{args.space}] generated {len(moves)} moves across {fams} in {time.time()-t0:.2f}s", flush=True)
    # baseline value (computed in this process too)
    _init(args.space)
    base = _G["base"]
    print(f"baseline identity C++ value = {base!r}", flush=True)
    _G.clear()
    # chunks
    chunks = []
    csize = 128 if args.space == "n27d" else 512
    for st in range(0, len(moves), csize):
        chunks.append((moves[st:st + csize], base, args.margin))
    agg = {}
    top = []
    used = 0
    with mp.Pool(args.workers, initializer=_init, initargs=(args.space,)) as pool:
        for stats, tp in pool.imap_unordered(_work, chunks):
            used += sum(s["n"] for s in stats.values())
            for fam, s in stats.items():
                a = agg.setdefault(fam, {"n": 0, "below": 0, "tie": 0, "worse": 0,
                                         "min": float("inf"), "argmin": None})
                a["n"] += s["n"]
                a["below"] += s["below"]
                a["tie"] += s["tie"]
                a["worse"] += s["worse"]
                if s["min"] < a["min"]:
                    a["min"] = s["min"]
                    a["argmin"] = s["argmin"]
            for v, p in tp:
                top.append((v, p))
            top.sort(key=lambda t: t[0])
            top = top[:20]
    dt = time.time() - t0
    res = {"space": args.space, "families": fams, "n_coord": n,
           "baseline_identity": base, "margin": args.margin,
           "n_moves_generated": len(moves), "n_evals_done": used,
           "seconds": dt, "evals_per_s": used / dt if dt > 0 else None,
           "family_stats": {k: {"n": v["n"], "below_margin": v["below"],
                                "tie": v["tie"], "worse": v["worse"],
                                "min": v["min"], "argmin": v["argmin"]}
                            for k, v in sorted(agg.items())},
           "top20": [{"R_phi": v, "order": p} for v, p in top],
           "n_any_below_baseline": sum(1 for v, p in top if v < base - 1e-6)}
    OUT.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res["family_stats"], indent=1), flush=True)
    print("total below_margin:", sum(v["below_margin"] for v in res["family_stats"].values()),
          "tie:", sum(v["tie"] for v in res["family_stats"].values()),
          "worse:", sum(v["worse"] for v in res["family_stats"].values()),
          "seconds", round(dt, 2), flush=True)
    print("BEST top5:", [(v, p) for v, p in res["top20"][:5]], flush=True)


if __name__ == "__main__":
    main()
