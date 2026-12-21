#!/usr/bin/env python3
"""Screen small subgroup-quotient codes Z_7^d / H (small N=7^(d-k)).

Usage: screen_small.py d k n_H iters restarts [exhaustive1]
For k=1 with exhaustive1 flag, enumerate all 1-dim subspaces.
Writes results/screen_d{d}_k{k}.json and prints best tables.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import Quotient, cube_vectors, random_subspace, conflicts  # noqa: E402
from local_search import MIS  # noqa: E402

OUT = HERE.parent / "results"
OUT.mkdir(exist_ok=True)


def all_1dim(d):
    import itertools
    for v in itertools.product(range(7), repeat=d):
        # canonical: first nonzero entry is 1, and all entries before are 0
        if not any(v):
            continue
        first = next(i for i, x in enumerate(v) if x)
        if v[first] != 1:
            continue
        yield [list(v)]


def run_search(d, k, n_H, iters, restarts, exhaustive1=False, seed=12345, extra_iters=1500):
    rng = np.random.default_rng(seed)
    cube = cube_vectors(d)
    t0 = time.time()
    best_alpha = -1
    best_rows = None
    best_I = None
    recs = []
    seen_rows = set()
    tried = 0
    valid = 0
    gen = all_1dim(d) if exhaustive1 else None
    if exhaustive1 and k != 1:
        raise SystemExit("exhaustive1 only for k=1")
    while tried < n_H:
        if exhaustive1:
            try:
                rows = next(gen)
            except StopIteration:
                break
        else:
            rows, piv = random_subspace(k, d, rng)
            key = tuple(tuple(r) for r in rows)
            if key in seen_rows:
                continue
            seen_rows.add(key)
        tried += 1
        q = Quotient(rows, cube=cube)
        if not q.valid():
            continue
        valid += 1
        mis = MIS(q)
        best = mis.run(rng, iters=iters, restarts=restarts)
        alpha = len(best)
        if alpha > best_alpha:
            # refine
            mis2 = MIS(q)
            b2 = mis2.run(rng, iters=extra_iters, restarts=2)
            if len(b2) > alpha:
                best, alpha = b2, len(b2)
            if alpha > best_alpha:
                best_alpha = alpha
                best_rows = rows
                best_I = sorted(int(x) for x in best)
                print(f"  new best alpha={alpha} |F|={len(q.F_idx)} d={d} k={k} M={alpha*7**k} "
                      f"tried={tried} valid={valid} t={time.time()-t0:.1f}s", flush=True)
        recs.append({"rows": rows, "F_size": int(len(q.F_idx)), "alpha_found": alpha,
                     "M": alpha * 7 ** k})
        if tried % 25 == 0 or exhaustive1:
            pass
    out = {"d": d, "k": k, "N": 7 ** (d - k), "tried": tried, "valid": valid,
           "best_alpha": best_alpha, "best_M": best_alpha * 7 ** k,
           "best_rows": best_rows, "best_I": best_I,
           "target_M": None, "sec": time.time() - t0,
           "F_sizes": sorted(set(r["F_size"] for r in recs)),
           "top": sorted(recs, key=lambda r: -r["alpha_found"])[:15]}
    tag = f"screen_d{d}_k{k}" + ("_exh1" if exhaustive1 else "")
    (OUT / f"{tag}.json").write_text(json.dumps(out, indent=1))
    print(f"[d={d} k={k}] tried={tried} valid={valid} best_alpha={best_alpha} best_M={best_alpha*7**k} "
          f"time={time.time()-t0:.1f}s -> {tag}.json", flush=True)
    return out


if __name__ == "__main__":
    d = int(sys.argv[1]); k = int(sys.argv[2]); n_H = int(sys.argv[3])
    iters = int(sys.argv[4]); restarts = int(sys.argv[5])
    exh = len(sys.argv) > 6 and sys.argv[6] == "exhaustive1"
    run_search(d, k, n_H, iters, restarts, exhaustive1=exh)
