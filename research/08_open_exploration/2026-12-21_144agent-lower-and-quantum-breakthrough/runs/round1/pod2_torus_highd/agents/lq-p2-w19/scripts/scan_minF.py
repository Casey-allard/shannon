#!/usr/bin/env python3
"""Scan many random H for small |F| (cheap) and run MIS on the best ones.

Usage: scan_minF.py d k n_samples topT iters restarts [seed]
Writes results/scan_d{d}_k{k}.json
"""
from __future__ import annotations

import heapq
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import Quotient, cube_vectors, random_subspace  # noqa: E402
from local_search import MIS  # noqa: E402

OUT = HERE.parent / "results"
OUT.mkdir(exist_ok=True)


def main():
    d = int(sys.argv[1]); k = int(sys.argv[2]); n_samples = int(sys.argv[3])
    topT = int(sys.argv[4]); iters = int(sys.argv[5]); restarts = int(sys.argv[6])
    seed = int(sys.argv[7]) if len(sys.argv) > 7 else 20261220
    rng = np.random.default_rng(seed)
    cube = cube_vectors(d)
    t0 = time.time()
    valid_F = []
    n_valid = 0
    # keep topT smallest valid |F| (max-heap via negative)
    heap = []
    for s in range(n_samples):
        rows, piv = random_subspace(k, d, rng)
        q = Quotient(rows, cube=cube)
        if not q.valid():
            continue
        n_valid += 1
        Fs = int(len(q.F_idx))
        valid_F.append(Fs)
        item = (-Fs, s, rows)
        if len(heap) < topT:
            heapq.heappush(heap, item)
        elif Fs < -heap[0][0]:
            heapq.heapreplace(heap, item)
        if (s + 1) % max(1, n_samples // 10) == 0:
            print(f"  scanned {s+1}/{n_samples} valid={n_valid} t={time.time()-t0:.1f}s", flush=True)
    cand = sorted([(-neg, s, rows) for neg, s, rows in heap])
    print(f"valid={n_valid}/{n_samples}, |F| min={min(valid_F) if valid_F else None} max={max(valid_F) if valid_F else None} "
          f"topT F={[c[0] for c in cand[:8]]}", flush=True)
    recs = []
    best_alpha = -1
    best = None
    for Fs, s, rows in cand:
        q = Quotient(rows, cube=cube)
        mis = MIS(q)
        I = mis.run(rng, iters=iters, restarts=restarts)
        alpha = len(I)
        recs.append({"F_size": Fs, "rows": rows, "alpha": alpha, "M": alpha * 7 ** k})
        if alpha > best_alpha:
            best_alpha = alpha
            best = {"rows": rows, "F_size": Fs, "alpha": alpha, "M": alpha * 7 ** k,
                    "I": sorted(int(x) for x in I)}
            print(f"  new best alpha={alpha} |F|={Fs} M={alpha*7**k} t={time.time()-t0:.1f}s", flush=True)
    out = {"d": d, "k": k, "N": 7 ** (d - k), "n_samples": n_samples, "n_valid": n_valid,
           "F_min": min(valid_F) if valid_F else None, "F_max": max(valid_F) if valid_F else None,
           "F_all": valid_F,
           "best": best, "top": sorted(recs, key=lambda r: -r["alpha"])[:20],
           "sec": time.time() - t0}
    tag = f"scan_d{d}_k{k}"
    (OUT / f"{tag}.json").write_text(json.dumps(out, indent=1))
    print(f"[scan d={d} k={k}] best alpha={best_alpha} M={best_alpha*7**k} -> {tag}.json", flush=True)


if __name__ == "__main__":
    main()
