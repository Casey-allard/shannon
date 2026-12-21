#!/usr/bin/env python3
"""Parallel batch runner for cyclic greedy+local search over M values."""
from __future__ import annotations

import json
import sys
import time

from cyclic_search import local_search, uncovered_for


def run_one(M):
    t0 = time.time()
    A, U = local_search(M, verbose=False)
    return {"M": int(M), "A": [int(x) for x in A], "uncovered": int(len(U)),
            "sample_uncovered": [int(x) for x in U[:12]], "time_s": round(time.time() - t0, 2)}


if __name__ == "__main__":
    import multiprocessing as mp
    Ms = [int(x) for x in sys.argv[1:]]
    if not Ms:
        Ms = [12721, 12757, 13007, 13121, 13337, 13513, 13999, 14009, 14321, 14591, 12979, 13477]
    out = []
    with mp.Pool(min(8, len(Ms))) as pool:
        for res in pool.imap_unordered(run_one, Ms):
            out.append(res)
            print(json.dumps(res), flush=True)
    best = min(out, key=lambda r: r["uncovered"])
    print("BEST", json.dumps(best), flush=True)
    with open("cyclic_batch_results.json", "w") as f:
        json.dump(out, f, indent=1)
