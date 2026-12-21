#!/usr/bin/env python3
"""Exact seed verification and conflict-count census for d=6 M=1120."""
from __future__ import annotations

import json
import time
from collections import Counter

import numpy as np

import d6lib as L


def main():
    t0 = time.time()
    obj = json.loads(L.BASE_PATH.read_text(encoding="utf-8"))
    pts = L.load_points()
    ids = L.ids_from_points(pts)
    base_sha = L.sha256_file(L.BASE_PATH)
    assert base_sha == "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7", base_sha
    assert len(ids) == 1120 and len(set(ids)) == 1120
    ver = L.verify_ids_double(ids)
    assert ver["both_zero_conflict"], {k: ver[k] for k in ("M",)}
    counts = L.counts_from_centers(ids)
    inS = L.membership(ids)
    assert np.all(counts[inS] == 1)
    outside_counts = counts[~inS]
    hist = np.bincount(outside_counts, minlength=int(outside_counts.max()) + 1)
    hist_dict = {str(i): int(v) for i, v in enumerate(hist) if int(v) != 0}
    zeros = np.flatnonzero((~inS) & (counts == 0))
    ones = np.flatnonzero((~inS) & (counts == 1))
    two = np.flatnonzero((~inS) & (counts == 2))
    # Coordinate slice occupancy.
    coords = L.COORDS[ids]
    axis_occ = []
    for axis in range(L.D):
        cnt = np.bincount(coords[:, axis], minlength=7)
        axis_occ.append([int(x) for x in cnt])
    # Pairwise fiber occupation histograms (2D coordinate fibers: fix D-2 coords).
    fiber_hists = {}
    for a, b in [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (2, 3), (3, 4), (4, 5), (0, 3)]:
        others = [j for j in range(L.D) if j not in (a, b)]
        key = np.zeros(len(ids), dtype=np.int32)
        for j in others:
            key = key * 7 + coords[:, j]
        kc = np.bincount(key, minlength=7 ** len(others))
        fh = Counter(int(x) for x in kc)
        fiber_hists[f"free{a}{b}"] = {
            "fiber_count": int(len(kc)),
            "max_fiber": int(kc.max()),
            "histogram": {str(k): int(v) for k, v in sorted(fh.items())},
        }
    out = {
        "script": "analyze_seed.py",
        "elapsed_s": time.time() - t0,
        "base_path": str(L.BASE_PATH),
        "base_sha256": base_sha,
        "base_witness_id": obj.get("witness_id"),
        "d": L.D,
        "N": L.N,
        "vertices": L.NV,
        "seed_M": len(ids),
        "seed_verification": ver,
        "seed_maximal_iff_zero_addable": True,
        "addable_zero_conflict_outside_count": int(len(zeros)),
        "addable_vertex_ids_first_50": [int(x) for x in zeros[:50]],
        "outside_conflict_count_histogram": hist_dict,
        "outside_conflict_count_min": int(outside_counts.min()),
        "outside_conflict_count_max": int(outside_counts.max()),
        "outside_conflict_count_mean": float(outside_counts.mean()),
        "private_neighbors_count1": int(len(ones)),
        "count2_outside": int(len(two)),
        "coordinate_slice_occupancy_axis0_to_axis5": axis_occ,
        "two_free_coordinate_fiber_census": fiber_hists,
        "notes": [
            "All 117,649 vertices of Z7^6 accounted for exactly.",
            "counts[v]=|closed(v) intersect S|; seed centers have count1.",
            "Independent set verification: (A) centers bitset S with closed_729(x) & S == {x}; (B) direct pairwise cyclic Chebyshev loop.",
        ],
    }
    L.write_json(L.HERE / "d6_seed_census.json", out)
    print(json.dumps({k: out[k] for k in (
        "base_sha256", "seed_M", "seed_verification", "addable_zero_conflict_outside_count",
        "outside_conflict_count_histogram", "private_neighbors_count1", "count2_outside",
        "coordinate_slice_occupancy_axis0_to_axis5", "elapsed_s")}, indent=2))


if __name__ == "__main__":
    main()
