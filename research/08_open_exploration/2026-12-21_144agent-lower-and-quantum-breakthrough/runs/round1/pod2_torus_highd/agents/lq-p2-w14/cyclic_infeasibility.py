#!/usr/bin/env python3
"""Exhaustive exact negative result for the rank-1 cyclic torus family in d=3,4.

For d=3 we prove: no c-tuple in Z_M^d (M in 32..42) has union_{i} S(c_i) = all
t=1..M-1 (even ignoring the gcd/order condition).  For d=4 the same for
M in 106..150.  Combined with the explicit feasible witnesses at M=31 / M=105,
this proves the exact maximum order of a rank-1 cyclic subgroup packing in
(R/(7/2)Z)^3 is 31 and in (R/(7/2)Z)^4 is 105.

The DFS is complete: candidates sorted by popcount descending, chosen masks
non-increasing in that order, pruned only by (i) suffix union must contain the
uncovered bits and (ii) sum of largest remaining popcounts >= uncovered count.
"""
from __future__ import annotations

import json
from cyclic_search import solve_M

OUT = []
for d, lo, hi in [(3, 32, 42), (4, 106, 150)]:
    row = {"d": d, "M_from": hi, "M_to": lo, "any_cover_M": [], "checked": 0}
    for M in range(hi, lo - 1, -1):
        res = solve_M(M, d, require_gcd=False)
        row["checked"] += 1
        if res["ok"]:
            row["any_cover_M"].append(M)
        print(f"d={d} M={M} any_cover={res['ok']} nodes={res['nodes']}", flush=True)
    OUT.append(row)
with open("cyclic_infeasibility_above_max.json", "w") as f:
    json.dump(OUT, f, indent=1)
    f.write("\n")
print(json.dumps(OUT))
