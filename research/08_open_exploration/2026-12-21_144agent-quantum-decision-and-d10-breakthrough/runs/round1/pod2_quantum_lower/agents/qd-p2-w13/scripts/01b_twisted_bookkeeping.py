#!/usr/bin/env python3
"""01b -- refined twisted message-orbit bookkeeping.

For each transitive subgroup G = Z7^2 semidirect L (L <= D8; 10 actual subgroups)
we determine which orbit sizes 1..11 can occur in a finite G-set (indices of
subgroups of G) and enumerate the necessary rank-budget conditions for a
message-permuting twisted covariant ensemble with m=11 and r in {7,8}.
"""
from __future__ import annotations

import itertools
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import wlib as W

OUT = os.path.join(os.path.dirname(HERE), "outputs")

d8 = W.d8_elements()
# rebuild subgroups of D8 exactly as in 01
d8_items = list(d8.items())
ident_key = tuple(__import__("numpy").eye(2, dtype=int).flatten())
all_subgroups = set()
import numpy as np
for k in range(1, 9):
    for comb in itertools.combinations(d8_items, k):
        mats = [np.array(kk, dtype=int).reshape(2, 2) for kk in [tuple(A.flatten()) for _, A in comb]]
        S = {ident_key} | {tuple(A.flatten()) for A in mats}
        changed = True
        while changed:
            changed = False
            cur = [np.array(kk, dtype=int).reshape(2, 2) for kk in list(S)]
            for A in cur:
                for B in mats:
                    tc = tuple(((A @ B) % 7).flatten())
                    if tc not in S:
                        S.add(tc)
                        changed = True
        all_subgroups.add(frozenset(S))

recs = []
for S in sorted(all_subgroups, key=lambda s: (len(s), sorted(s))):
    elems = [k for k in d8 if tuple(d8[k].flatten()) in S]
    order = len(S)
    # linear parts all det 1?
    inSL = all(int(round(np.linalg.det(d8[k].astype(float)))) % 7 == 1 for k in elems)
    # Does L fix a line of F7^2?  For index-7 subgroup (requires L-invariant order-7 P).
    lines_fixed = []
    for (x, y) in [(1, t) for t in range(7)] + [(0, 1)]:
        v = np.array([x, y]) % 7
        if all(tuple(((np.array(A) @ v) % 7).tolist()) in [tuple((c * v % 7).tolist()) for c in range(1, 7)]
               for A in [np.array(kk, dtype=int).reshape(2, 2) for kk in S]):
            lines_fixed.append((x, y))
    # possible orbit sizes s<=11 : s = index of subgroup of G.  We use the proven
    # classification: s=1 always; s=2 iff L!=1; s=4 iff |L| in {4,8}; s=7 iff L has
    # an invariant line (L in {1, Z2(reflection/-reflection), V4}); s=8 iff |L|=8.
    poss = {1}
    if order > 1:
        poss.add(2)
    if order in (4, 8):
        poss.add(4)
    if len(lines_fixed) > 0:
        poss.add(7)
    if order == 8:
        poss.add(8)
    recs.append({"order": order, "elements": elems, "in_SL2_7": inSL,
                 "n_invariant_lines": len(lines_fixed), "possible_orbit_sizes_le11": sorted(poss)})

# de-duplicate by (order, elements) already unique; summarise
summary = {}
for rec in recs:
    poss = sorted(rec["possible_orbit_sizes_le11"])
    parts = []

    def gen(rem, maxpart, cur):
        if rem == 0:
            parts.append(tuple(cur))
            return
        for s in poss:
            if s <= min(rem, maxpart):
                gen(rem - s, s, cur + [s])

    gen(11, 11, [])
    feasible = []
    for part in sorted(set(parts)):
        for r in (7, 8):
            def rec_c(j, budget, cur):
                if j == len(part):
                    if all((49 * c) % s == 0 for s, c in zip(part, cur)):
                        feasible.append({"r": r, "part": list(part), "c": list(cur)})
                    return
                s = part[j]
                for c in range(1, min(s, budget) + 1):
                    rec_c(j + 1, budget - c, cur + [c])

            rec_c(0, r, [])
    key = f"order{rec['order']}_" + "-".join(rec["elements"])
    summary[key] = {
        "order": rec["order"], "elements": rec["elements"], "in_SL2_7": rec["in_SL2_7"],
        "n_invariant_lines": rec["n_invariant_lines"],
        "possible_orbit_sizes_le11": poss,
        "n_partitions_of_11": len(set(parts)),
        "partitions_of_11": [list(p) for p in sorted(set(parts))],
        "n_feasible_rank1": len(feasible),
        "feasible_rank1": feasible,
    }

out = {"refined_twisted_bookkeeping": summary,
       "note": ("necessary conditions only: orbit sizes must be indices of subgroups of G; "
                "at each vertex sum of active ranks <= r; each message in an orbit of size s "
                "is active at 49*c/s vertices, which must be an integer.")}
W.jdump(out, os.path.join(OUT, "01b_twisted_bookkeeping.json"))
for k, v in summary.items():
    print(k, "inSL", v["in_SL2_7"], "lines", v["n_invariant_lines"], "sizes", v["possible_orbit_sizes_le11"],
          "feasible", v["n_feasible_rank1"],
          "examples", [f"{f['part']}:{f['c']}@r{f['r']}" for f in v["feasible_rank1"][:6]])
