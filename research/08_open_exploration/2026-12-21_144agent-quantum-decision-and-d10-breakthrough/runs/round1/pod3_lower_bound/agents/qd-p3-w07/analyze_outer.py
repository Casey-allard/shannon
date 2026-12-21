#!/usr/bin/env python3
"""Exact outer-layer decomposition of the d=10 M=134705 Gao seed witness.

Reads the campaign seed witness and the prior w07 gadget, writes
outer_seed_analysis.json in this agent directory.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_outer.py
"""
from __future__ import annotations

import json
import time
from collections import Counter, defaultdict
from pathlib import Path

from outerlib import (
    NVERT, bitmask, closed_neighborhood_mask, cross_independent_bits,
    is_independent_bits, points_from_mask, popcount, vcoords, vidx,
    baseline_report,
)

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
PRIOR = CAMP.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SEED = CAMP / "seeds" / "d10_M134705.json"
GADGET = PRIOR / "runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json"


def load_gadget():
    with open(GADGET) as f:
        g = json.load(f)
    out = {}
    for name in ["I", "R", "Q", "P_H", "P_V", "X", "X0", "XH", "XV", "B"]:
        if name == "B":
            out[name] = [p for p in g["I"] if p not in g["R"]]
        else:
            out[name] = g[name]
    return g, out


def main():
    t0 = time.time()
    report = {}
    with open(SEED) as f:
        w = json.load(f)
    pts = [tuple(p) for p in w["points"]]
    assert len(pts) == len(set(pts)) == w["claimed_M"] == 134705
    assert all(len(p) == 10 and all(0 <= c <= 6 for c in p) for p in pts)
    report["seed"] = {
        "path": str(SEED),
        "witness_id": w["witness_id"],
        "d": w["d"],
        "M": len(pts),
        "baseline": baseline_report(len(pts), 10),
    }

    # exact independence by bitset over Z7^10 is too big to enumerate all
    # neighbours structurally; verify via the exact product-box rule instead:
    # split points into 5+5, build slice map and check every slice independent
    # and every confusable outer pair cross-independent (this is an EXACT
    # equivalence: (c,y)~(c',y') iff c~c' and y~y').
    slices = defaultdict(set)
    for p in pts:
        slices[p[:5]].add(tuple(p[5:]))
    L = sorted(slices)
    slice_bits = {c: bitmask(S) for c, S in slices.items()}
    Nslice = {c: closed_neighborhood_mask(slice_bits[c]) for c in L}
    # verify each slice independent
    for c in L:
        assert is_independent_bits(slice_bits[c]), c
    # verify the whole code by direct check of all confusable outer pairs
    outer_edges = []
    Lidx = {c: i for i, c in enumerate(L)}
    for i in range(len(L)):
        ci = L[i]
        # all vertices confusable with ci are ci + {-1,0,1}^5
        for d in [(a, b, c, e, f) for a in (-1, 0, 1) for b in (-1, 0, 1)
                  for c in (-1, 0, 1) for e in (-1, 0, 1) for f in (-1, 0, 1)]:
            cj = tuple((ci[k] + d[k]) % 7 for k in range(5))
            j = Lidx.get(cj)
            if j is not None and j > i:
                outer_edges.append((i, j))
    for i, j in outer_edges:
        assert cross_independent_bits(slice_bits[L[i]], slice_bits[L[j]], Nslice[L[i]]), (L[i], L[j])
    report["decomposition"] = {
        "support_size": len(L),
        "slice_size_histogram": dict(sorted(Counter(len(S) for S in slices.values()).items())),
        "outer_confusable_pair_count": len(outer_edges),
        "exact_slice_checks_all_pass": True,
    }

    # verify the whole code directly inside the 10-d torus using the slice
    # equivalence: every pair of points with confusable first coordinates must
    # have non-confusable second coordinates.  The above assertion covers all
    # outer confusable pairs exactly (the neighbour enumeration is complete),
    # and within each slice independence is exact.  Hence the union is
    # independent.
    g, G = load_gadget()
    sets = {}
    for name, plist in G.items():
        b = bitmask(plist)
        assert popcount(b) == len(plist) == len(set(map(tuple, plist)))
        sets[name] = b
    I, X, B, R, Q, X0, XH, XV = (sets[k] for k in ["I", "X", "B", "R", "Q", "X0", "XH", "XV"])
    report["gadget_check"] = {
        "sizes": {k: popcount(v) for k, v in sets.items()},
        "I_independent": is_independent_bits(I),
        "X_independent": is_independent_bits(X),
        "B_independent": is_independent_bits(B),
        "R_independent": is_independent_bits(R),
        "Q_independent": is_independent_bits(Q),
        "X0_XH_XV_partition_X": (X0 | XH | XV) == X and popcount(X0) + popcount(XH) + popcount(XV) == popcount(X),
        "P_H_equals_R": G["P_H"] == G["R"],
        "P_V_equals_Q": G["P_V"] == G["Q"],
        "Q_confusable_with_I_only_at_R": all(
            (closed_neighborhood_mask(1 << vidx(q)) & I) == (1 << vidx(r))
            for q, r in zip(G["Q"], G["R"])
        ),
    }

    # classify each outer coset by which seed slice it carries
    kind = {}
    for c in L:
        S = slices[c]
        sb = slice_bits[c]
        names = []
        if sb == B:
            names.append("B")
        if sb == (X0 | XH):
            names.append("X0|XH")
        if sb == R:
            names.append("R")
        if sb == Q:
            names.append("Q")
        if sb == XV:
            names.append("XV")
        kind[c] = "+".join(names) if names else "UNKNOWN"
    assert "UNKNOWN" not in kind.values()
    by_kind_c = Counter(kind.values())
    by_kind_w = Counter()
    for c in L:
        by_kind_w[kind[c]] += len(slices[c])
    # membership of cosets in gadget partitions (I, X, Q)
    mem = Counter()
    for c in L:
        tags = []
        cb = 1 << vidx(c)
        if cb & I:
            tags.append("I")
        if cb & X:
            tags.append("X")
        if cb & Q:
            tags.append("Q")
        mem["+".join(tags)] += 1
    report["seed_slice_types"] = {
        "by_coset_count": dict(by_kind_c),
        "by_word_count": dict(by_kind_w),
        "coset_membership_in_I_X_Q": dict(mem),
        "total_words": sum(by_kind_w.values()),
    }

    # outer edges by (kind, kind) pair and the exact compatibility witness
    edge_kinds = Counter()
    for i, j in outer_edges:
        a, b = sorted([kind[L[i]], kind[L[j]]])
        edge_kinds[f"{a} -- {b}"] += 1
    report["outer_confusable_pairs_by_kind"] = dict(sorted(edge_kinds.items()))

    # outer confusability degrees per kind
    deg = Counter()
    for c in L:
        deg[kind[c]] = 0
    for i, j in outer_edges:
        deg[kind[L[i]]] += 1
        deg[kind[L[j]]] += 1
    report["outer_confusable_degree_sum_by_kind"] = dict(deg)

    # I and X membership of L
    Lb = bitmask(L)
    report["support_equals_I_union_X_union_Q"] = (Lb == (I | X | Q))
    report["support_intersections"] = {
        "L_and_I": popcount(Lb & I),
        "L_and_X": popcount(Lb & X),
        "L_and_Q": popcount(Lb & Q),
        "I_and_X": popcount(I & X),
        "I_and_Q": popcount(I & Q),
        "X_and_Q": popcount(X & Q),
    }

    # candidate slice sizes / cross-compat matrix among named inner sets
    names = ["I", "X", "B", "X0|XH", "R", "Q", "XV", "XH", "X0"]
    named_bits = {
        "I": I, "X": X, "B": B, "X0|XH": X0 | XH, "R": R, "Q": Q,
        "XV": XV, "XH": XH, "X0": X0,
    }
    Nnamed = {k: closed_neighborhood_mask(v) for k, v in named_bits.items()}
    compat = {}
    for a in names:
        compat[a] = {}
        for b in names:
            compat[a][b] = cross_independent_bits(named_bits[a], named_bits[b], Nnamed[a])
    report["named_set_cross_independent"] = compat

    report["seconds"] = round(time.time() - t0, 2)
    with open(HERE / "outer_seed_analysis.json", "w") as f:
        json.dump(report, f, indent=1)
    print(json.dumps({k: v for k, v in report.items() if k not in ("named_set_cross_independent", "seed")}, indent=1))
    print("seed baseline:", report["seed"]["baseline"])
    print("wrote outer_seed_analysis.json", report["seconds"], "s")


if __name__ == "__main__":
    main()
