#!/usr/bin/env python3
"""Exhaustive scan of cyclic subgroups H = <h> <= F_7^d of order 7.

For each projective line (canonical first nonzero coordinate = 1):
  valid iff H cap B = {0}
  Dsize = |phi(B)| = |B + H| / 7  (smaller = sparser quotient graph = better)
Writes best lines to candidates/lines_d{d}.json.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

from coset_common import all_box


def scan(d):
    B = all_box(d).astype(np.int64)  # (3^d, d) values in 0..6
    nB = len(B)
    m = d - 1
    pow7 = 7 ** np.arange(m, dtype=np.int64)
    best = []
    dist = {}
    t0 = time.time()
    total = 0
    validn = 0
    # iterate canonical h: first nonzero = 1
    for p in range(d):
        # h[0..p-1] = 0, h[p] = 1, rest arbitrary
        rest = d - p - 1
        for tail in itertools.product(range(7), repeat=rest):
            h = [0] * p + [1] + list(tail)
            total += 1
            # validity: t*h mod 7 in B for some t?
            # B == values in {0,1,6}
            ok = True
            for t in range(1, 7):
                th = [(t * x) % 7 for x in h]
                if all(x in (0, 1, 6) for x in th):
                    ok = False
                    break
            if not ok:
                continue
            validn += 1
            hv = np.array(h, dtype=np.int64)
            # quotient coords: free = all j != p; phi(v)_j = v_j - v_p*h_j
            vp = B[:, p]
            W = (B - vp[:, None] * hv[None, :]) % 7
            free = [j for j in range(d) if j != p]
            enc = W[:, free] @ pow7
            ds = len(np.unique(enc))
            dist[ds] = dist.get(ds, 0) + 1
            if len(best) < 30 or ds < best[-1][0]:
                best.append((ds, p, tuple(h)))
                best.sort(key=lambda x: x[0])
                best = best[:30]
    print(f"d={d} lines={total} valid={validn} secs={time.time()-t0:.1f}")
    print("Dsize distribution (smallest 15):",
          sorted(dist.items())[:15])
    Path("candidates").mkdir(exist_ok=True)
    Path(f"candidates/lines_d{d}.json").write_text(json.dumps(
        {"d": d, "total": total, "valid": validn,
         "dist": {str(k): v for k, v in sorted(dist.items())},
         "best": [{"Dsize": b[0], "pivot": b[1], "h": list(b[2])}
                  for b in best]}, indent=1))
    for b in best[:10]:
        print("  best", b)


if __name__ == "__main__":
    scan(int(sys.argv[1]))
