#!/usr/bin/env python3
"""Exact Hall/matching obstruction for the dominant T0 (slice B=359, 327
cosets) versus its fiber-8 neighbours (T1+T2+T3, 335 cosets).

If a T0 coset replaces B by I\\A with |A|=k<8 (pool weight 367-k, gain 8-k),
every adjacent fiber-8 coset must shrink its slice to an independent subset of
H(A), hence to size <= k (loss >= 8-k).  A matching saturating all 327 T0
cosets into the 335 fiber-8 neighbours proves |N(U)| >= |U| for every U and
therefore sum-neighbour-loss >= sum-gain for every uniform-k switch set U.
"""
from __future__ import annotations

import collections
import json
from pathlib import Path

from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

HERE = Path(__file__).resolve().parent


def main():
    with open(HERE / "ps135473_analysis.json") as f:
        a = json.load(f)
    cos = a["cosets"]
    T0 = [x for x in cos if x["fiber_size"] == 359]
    f8 = [x for x in cos if x["fiber_size"] == 8]
    idx8 = {tuple(x["c"]): i for i, x in enumerate(f8)}
    rows = []
    cols = []
    for i, x in enumerate(T0):
        for nb in x["neighbors"]:
            t = tuple(nb)
            if t in idx8:
                rows.append(i)
                cols.append(idx8[t])
    M = csr_matrix(([1] * len(rows), (rows, cols)), shape=(len(T0), len(f8)))
    match = maximum_bipartite_matching(M, perm_type="column")
    matched = int(sum(1 for x in match if x >= 0))
    out = {
        "T0_cosets": len(T0), "fiber8_neighbors": len(f8),
        "bipartite_edges_T0_fiber8": len(rows),
        "maximum_matching_saturating_T0": matched,
        "hall_condition_holds": matched == len(T0),
        "unmatched_T0": int(len(T0) - matched),
        "argument": ("matching saturates T0 => for every U subset T0, |N(U)|>=|U|. "
                     "For uniform hole A (|A|=k<8), each switched T0 gains 8-k and "
                     "each neighbour in N(U) loses at least 8-k, so net change "
                     "(8-k)(|U|-|N(U)|) <= 0.  Hence no improvement from this family."),
    }
    with open(HERE / "t0_matching_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
