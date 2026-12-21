#!/usr/bin/env python3
"""Longer outer-code decompositions of d=10 (beyond length 2 over Z7^5).

1. Exact alpha(C7^2) by HiGHS MILP (49 vertices, 196 edges).
2. DP over integer partitions of 10 using the best known codes per part
   (d=1: 3 exact, d=2: alpha exact from (1), d=3: 33 lower bound, d=4: 108,
   d=5: 367, d=6: 1120, d=7: 3686, d=8: 12143): maximum pure-product size.
   (These are inner codes; a length-k outer code over product blocks cannot
   exceed the best pure product unless a non-product outer code improves it.)
3. Note on length-5 outer codes over inner sets in Z7^2: every two distinct
   maximum (size-10) independent sets of C7^2 are incompatible (their union
   would be an independent set of size 20 > alpha=10), so an outer code using
   only maximum-size inner symbols has at most one codeword -> M <= 10^5.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error longer_outer_codes.py
"""
import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent


def alpha_c7_squared():
    d = 2
    pts = list(itertools.product(range(7), repeat=d))
    n = len(pts)
    idx = {p: i for i, p in enumerate(pts)}
    rows = []
    cols = []
    r = 0
    for i, p in enumerate(pts):
        for off in itertools.product((0, 1, 6), repeat=d):
            if all(o == 0 for o in off):
                continue
            q = tuple((p[k] - off[k]) % 7 for k in range(d))
            j = idx.get(q)
            if j is not None and j > i:
                rows += [r, r]
                cols += [i, j]
                r += 1
    A = csr_matrix((np.ones(2 * r), (rows, cols)), shape=(r, n))
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=[LinearConstraint(A, -np.inf, np.ones(r))],
               options={"time_limit": 120.0, "mip_rel_gap": 0.0})
    sel = [i for i in range(n) if res.x is not None and res.x[i] > 0.5]
    return {"n": n, "edges": r, "status": int(res.status),
            "alpha": len(sel), "example": [list(pts[i]) for i in sel]}


def main():
    t0 = time.time()
    a2 = alpha_c7_squared()
    print("alpha(C7^2) exact:", a2["alpha"], "status", a2["status"], "edges", a2["edges"])
    # best known values (lower bounds except d1 exact 3, d2 exact from above)
    val = {1: 3, 2: a2["alpha"], 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143}
    exact = {1: True, 2: True}
    # DP max product over ordered/unordered partitions of n using parts in val
    from functools import lru_cache

    @lru_cache(None)
    def best(n):
        if n == 0:
            return (1, ())
        out = (0, ())
        for k in sorted(val):
            if k <= n:
                p, parts = best(n - k)
                if p * val[k] > out[0]:
                    out = (p * val[k], tuple(sorted(parts + (k,))))
        return out
    table = {}
    for n in range(1, 11):
        p, parts = best(n)
        table[n] = {"max_product": p, "partition": list(parts)}
    print("DP pure-product maxima:", {k: v["max_product"] for k, v in table.items()})
    print("d=10 best pure-product partition:", table[10])
    # alpha(C7^2) max sets pairwise incompatible proof note
    out = {"alpha_C7_squared": a2, "known_values": val, "exact_flags": {str(k): v for k, v in exact.items()},
           "dp_best_product_by_dim": table,
           "max_pure_product_d10": table[10]["max_product"],
           "best_length2_outer_code_M": 134753,
           "note": "All pure-product decompositions of d=10 using known codes are <= 134689 < 134753 < 135093; nonlinear length>2 outer codes over small inner factors would need to beat these products by a large margin. For Z7^2 inner maximum 10-sets are pairwise incompatible.",
           "seconds": round(time.time() - t0, 1)}
    (HERE / "longer_outer_codes.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
