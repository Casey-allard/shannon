#!/usr/bin/env python3
"""Exact outer-layer analysis of the canonical-PS d=10 M=134753 witness."""
from __future__ import annotations

import collections
import json
import time
from pathlib import Path

from outerlib import (
    NVERT, OFFS5, bitmask, closed_neighborhood_mask, cross_independent_bits,
    is_independent_bits, points_from_mask, popcount, vidx, vcoords,
    baseline_report,
)

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[5] if False else Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
WIT = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"


def main():
    t0 = time.time()
    with open(WIT) as f:
        w = json.load(f)
    pts = [tuple(p) for p in w["points"]]
    assert len(pts) == len(set(pts)) == w["claimed_M"] == 134753
    slices = collections.defaultdict(set)
    for p in pts:
        slices[p[:5]].add(tuple(p[5:]))
    L = sorted(slices)
    Lidx = {c: i for i, c in enumerate(L)}
    hist = collections.Counter(len(slices[c]) for c in L)
    report = {"witness": str(WIT), "M": len(pts), "support_size": len(L),
              "fiber_histogram": {str(k): v for k, v in sorted(hist.items())},
              "baseline": baseline_report(len(pts), 10)}
    print("support", len(L), "hist", hist, flush=True)

    sb = {c: bitmask(slices[c]) for c in L}
    Nb = {c: closed_neighborhood_mask(sb[c]) for c in L}
    for c in L:
        assert is_independent_bits(sb[c]), c

    # outer confusable edges induced on support
    edges = []
    for i, ci in enumerate(L):
        for d in OFFS5:
            cj = tuple((ci[k] + d[k]) % 7 for k in range(5))
            j = Lidx.get(cj)
            if j is not None and j > i:
                edges.append((i, j))
    for i, j in edges:
        assert cross_independent_bits(sb[L[i]], sb[L[j]], Nb[L[i]]), (L[i], L[j])
    adj = [[] for _ in L]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    report["outer_edges"] = len(edges)
    report["degree_histogram"] = dict(sorted(collections.Counter(len(a) for a in adj).items()))
    # connected components
    seen = [False] * len(L)
    comps = []
    for s in range(len(L)):
        if seen[s]:
            continue
        st = [s]
        seen[s] = True
        comp = []
        while st:
            v = st.pop()
            comp.append(v)
            for u in adj[v]:
                if not seen[u]:
                    seen[u] = True
                    st.append(u)
        comps.append(comp)
    comps.sort(key=len, reverse=True)
    report["component_count"] = len(comps)
    report["component_sizes"] = dict(sorted(collections.Counter(len(c) for c in comps).items()))
    report["largest_components_first10"] = [[L[i] for i in c] for c in comps[:10]]
    # component metadata: size, edges, fiber hist, isolated?
    compinfo = []
    for comp in comps:
        cs = set(comp)
        ec = sum(1 for i in comp for j in adj[i] if j in cs) // 2
        fh = collections.Counter(len(slices[L[i]]) for i in comp)
        compinfo.append({"n": len(comp), "edges": ec,
                         "fiber_hist": {str(k): v for k, v in sorted(fh.items())},
                         "cosets": [list(L[i]) for i in comp] if len(comp) <= 30 else None})
    report["components_summary"] = compinfo[:80]
    print("components", len(comps), "size hist", report["component_sizes"],
          "edges", len(edges), "degrees", report["degree_histogram"], flush=True)

    # edge counts by fiber-size pair
    ep = collections.Counter()
    for i, j in edges:
        a, b = len(slices[L[i]]), len(slices[L[j]])
        ep[tuple(sorted((a, b)))] += 1
    report["edges_by_fiber_size_pair"] = {str(k): v for k, v in sorted(ep.items())}

    # distinct slice masks
    mask_groups = collections.defaultdict(list)
    for c in L:
        mask_groups[sb[c]].append(c)
    report["distinct_slice_masks"] = len(mask_groups)
    report["distinct_mask_sizes"] = sorted(collections.Counter(popcount(m) for m in mask_groups).items())
    # allowed region per coset given all other slices fixed (union of closed nbhds of neighbors)
    allowed_hist = collections.Counter()
    allowed_by_fiber = collections.defaultdict(list)
    refill_options = {"any_addable": 0}
    region_map = {}
    for i, c in enumerate(L):
        U = 0
        for j in adj[i]:
            U |= Nb[L[j]]
        reg = ((1 << NVERT) - 1) & ~U
        sz = popcount(reg)
        region_map[c] = reg
        allowed_hist[sz] += 1
        allowed_by_fiber[len(slices[c])].append(sz)
        if popcount(reg & ~closed_neighborhood_mask(sb[c])) > 0:
            refill_options["any_addable"] += 1
    report["allowed_region_size_histogram"] = dict(sorted(allowed_hist.items()))
    report["allowed_by_fiber"] = {str(k): {"n": len(v), "min": min(v), "max": max(v),
                                          "sum": sum(v)} for k, v in allowed_by_fiber.items()}
    # For each fiber size, number of distinct slice masks and how many distinct allowed region masks
    report["distinct_allowed_masks"] = len(set(region_map.values()))

    # Save the per-coset slice / allowed-region descriptors compactly for later stages
    out = {"report": report,
           "cosets": [{"c": list(c), "fiber_size": len(slices[c]),
                       "slice": sorted([list(y) for y in slices[c]]),
                       "degree": len(adj[i]),
                       "allowed_size": popcount(region_map[c]),
                       "neighbors": [list(L[j]) for j in adj[i]]}
                      for i, c in enumerate(L)]}
    with open(HERE / "ps135473_analysis.json", "w") as f:
        json.dump(out, f, separators=(",", ":"))
    with open(HERE / "ps135473_summary.json", "w") as f:
        json.dump(report, f, indent=1)
    print(json.dumps({k: v for k, v in report.items()
                      if k not in ("components_summary", "largest_components_first10")}, indent=1))
    print("seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
