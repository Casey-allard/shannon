"""Round-2 multi-fiber release pool profiling for M=1120.

Families:
  band2: {x_j in {a,a+1 mod 7}}                     42 sets
  pair_any: {x_j = a or x_j = b}, a<b              126 sets
  cross_fiber: {x_j=a} U {x_k=b}, j<k              735 sets
  band3: {x_j in {a,a+1,a+2 mod 7}}                42 sets
Writes r2_release_pools_output.json.
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

import r2lib

HERE = Path(__file__).resolve().parent
Q = 7
D = 6


def main() -> None:
    t0 = time.time()
    pts = r2lib.load_start_pts()
    M = len(pts)
    neigh = r2lib.build_neigh(pts)
    mult = r2lib.coverage(neigh)

    def rec(sel, meta):
        nR = int(len(sel))
        if nR == 0:
            return {**meta, "n_removed": 0, "n_pool": 0, "free_pool": 0}
        mr = np.bincount(neigh[sel].ravel(), minlength=r2lib.NC)
        npool = int((mr == mult).sum())
        return {**meta, "n_removed": nR, "n_pool": npool, "free_pool": npool - nR}

    out: dict = {"M": M, "families": {}}

    band2 = []
    for j in range(D):
        for a in range(Q):
            sel = np.flatnonzero((pts[:, j] == a) | (pts[:, j] == (a + 1) % Q))
            band2.append(rec(sel, {"coord": j, "values": [a, (a + 1) % Q]}))
    band2.sort(key=lambda r: -r["free_pool"])
    out["families"]["band2"] = band2

    pair_any = []
    for j in range(D):
        for a in range(Q):
            for b in range(a + 1, Q):
                sel = np.flatnonzero((pts[:, j] == a) | (pts[:, j] == b))
                pair_any.append(rec(sel, {"coord": j, "values": [a, b]}))
    pair_any.sort(key=lambda r: -r["free_pool"])
    out["families"]["pair_any_top"] = pair_any[:80]
    out["families"]["pair_any_stats"] = {
        "count": len(pair_any),
        "min_pool": min(r["n_pool"] for r in pair_any),
        "max_pool": max(r["n_pool"] for r in pair_any),
    }

    cross = []
    for j, k in itertools.combinations(range(D), 2):
        for a in range(Q):
            for b in range(Q):
                sel = np.flatnonzero((pts[:, j] == a) | (pts[:, k] == b))
                cross.append(rec(sel, {"coords": [j, k], "values": [a, b]}))
    cross.sort(key=lambda r: -r["free_pool"])
    out["families"]["cross_fiber_top"] = cross[:80]
    out["families"]["cross_fiber_stats"] = {
        "count": len(cross),
        "min_pool": min(r["n_pool"] for r in cross),
        "max_pool": max(r["n_pool"] for r in cross),
        "min_removed": min(r["n_removed"] for r in cross),
        "max_removed": max(r["n_removed"] for r in cross),
    }

    band3 = []
    for j in range(D):
        for a in range(Q):
            vals = [a, (a + 1) % Q, (a + 2) % Q]
            sel = np.flatnonzero(np.isin(pts[:, j], vals))
            band3.append(rec(sel, {"coord": j, "values": vals}))
    band3.sort(key=lambda r: -r["free_pool"])
    out["families"]["band3_top"] = band3[:30]

    out["elapsed_s"] = round(time.time() - t0, 3)
    (HERE / "r2_release_pools_output.json").write_text(json.dumps(out, indent=1) + "\n")
    print("band2 top:")
    for r in band2[:12]:
        print(" ", r)
    print("pair_any stats", out["families"]["pair_any_stats"], "top:")
    for r in pair_any[:12]:
        print(" ", r)
    print("cross_fiber stats", out["families"]["cross_fiber_stats"], "top:")
    for r in cross[:12]:
        print(" ", r)
    print("band3 top:")
    for r in band3[:10]:
        print(" ", r)
    print("elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
