#!/usr/bin/env python3
"""Exact structural census of the d=4, M=108 seed in Z7^4.

No third-party dependency beyond the standard library.  All coordinate
arithmetic is integer arithmetic; methods (A) and (B) are independent.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
SEED = ROOT / "seeds" / "d4_M108.txt"
OUT = Path(__file__).resolve().parent / "seed_census.json"
N = 7
D = 4
NV = N ** D


def cyc_dist(a: int, b: int) -> int:
    diff = (a - b) % N
    return min(diff, N - diff)


def encode(point: tuple[int, ...]) -> int:
    idx = 0
    for c in point:
        idx = idx * N + c
    return idx


def decode(idx: int) -> tuple[int, ...]:
    out = [0] * D
    for j in range(D - 1, -1, -1):
        out[j] = idx % N
        idx //= N
    return tuple(out)


def parse_seed(path: Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        vals = tuple(int(tok) for tok in line.split())
        if len(vals) != D or any(not (0 <= v < N) for v in vals):
            raise ValueError(f"bad seed row: {raw!r}")
        pts.append(vals)
    return pts


def build_closed_masks() -> list[int]:
    """closed_mask[i] is the 81-vertex closed C7^4-neighborhood of i."""
    offsets = list(itertools.product((-1, 0, 1), repeat=D))
    masks = [0] * NV
    coords = [decode(i) for i in range(NV)]
    for i, p in enumerate(coords):
        m = 0
        for off in offsets:
            q = tuple((p[j] + off[j]) % N for j in range(D))
            m |= 1 << encode(q)
        assert m.bit_count() == 3 ** D
        masks[i] = m
    return masks


def verify_mark(point_ids: list[int], closed: list[int]) -> dict:
    """Method (A): centers bitset S, check closed(x) intersect S == {x}."""
    S = 0
    for i in point_ids:
        S |= 1 << i
    worst = 0
    bad = []
    for i in point_ids:
        extra = (closed[i] & S) & ~(1 << i)
        c = extra.bit_count()
        if c > worst:
            worst = c
        if c:
            bad.append(i)
    return {
        "method": "big-integer centers bitset with 3^4 closed-neighborhood intersection",
        "distinct_points": S.bit_count(),
        "max_foreign_centers_in_closed_neighborhood": worst,
        "bad_center_indices_first_10": bad[:10],
        "zero_conflict": (S.bit_count() == len(point_ids) and worst == 0),
    }


def verify_pairwise(points: list[tuple[int, ...]]) -> dict:
    """Method (B): direct pairwise cyclic-coordinate Chebyshev test."""
    bad = []
    min_maxdist = 99
    for u in range(len(points)):
        pu = points[u]
        for v in range(u + 1, len(points)):
            pv = points[v]
            dd = [cyc_dist(pu[j], pv[j]) for j in range(D)]
            md = max(dd)
            if md < min_maxdist:
                min_maxdist = md
            if md < 2:
                bad.append([u, v, dd])
                if len(bad) >= 10:
                    break
        if len(bad) >= 10:
            break
    return {
        "method": "direct pairwise cyclic-coordinate Chebyshev loop",
        "pairs_tested": len(points) * (len(points) - 1) // 2,
        "min_chebyshev_distance": min_maxdist,
        "conflict_pairs_first_10": bad,
        "zero_conflict": len(bad) == 0,
    }


def private_neighbor_census(seed_ids: list[int], closed: list[int]) -> dict:
    """For v outside seed, let B(v) be closed seed points conflicting with v.

    Private neighbours of a seed point are vertices outside seed whose only
    conflicting seed point is that one.  Counts are exact incidence counts.
    """
    seed_set = set(seed_ids)
    conflict_seed = [0] * NV  # bitset over seed positions
    counts = Counter()
    zero = []
    private = Counter()  # seed position -> count of outside vertices with B(v)={seed pos}
    for v in range(NV):
        if v in seed_set:
            continue
        mask = 0
        for k, s in enumerate(seed_ids):
            if (closed[v] >> s) & 1:
                mask |= 1 << k
        c = mask.bit_count()
        conflict_seed[v] = mask
        counts[c] += 1
        if c == 0:
            zero.append(v)
        elif c == 1:
            private[mask.bit_length() - 1] += 1
    return conflict_seed, counts, zero, private


def main() -> None:
    seed_pts = parse_seed(SEED)
    seed_ids = [encode(p) for p in seed_pts]
    closed = build_closed_masks()
    ver_a = verify_mark(seed_ids, closed)
    ver_b = verify_pairwise(seed_pts)
    assert ver_a["zero_conflict"], ver_a
    assert ver_b["zero_conflict"], ver_b
    assert len(seed_ids) == 108 and len(set(seed_ids)) == 108

    conflict_seed, counts, zero, private = private_neighbor_census(seed_ids, closed)

    # Coordinate-slice occupancy and number of distinct seed points on slices.
    slices = []
    for axis in range(D):
        cnt = Counter(p[axis] for p in seed_pts)
        slices.append([cnt.get(i, 0) for i in range(N)])

    # Exact coverage multiplicity of every vertex by seed closed neighborhoods.
    coverage = [0] * NV
    for s in seed_ids:
        m = closed[s]
        x = m
        while x:
            lsb = x & -x
            coverage[lsb.bit_length() - 1] += 1
            x ^= lsb
    cov_hist = Counter(coverage)
    assert cov_hist[0] == counts[0]
    assert 0 not in cov_hist

    # Product slices / 2D fiber occupancy, useful for LNS bookkeeping.
    pair_axes = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    fiber_hist = {}
    for a, b in pair_axes:
        c = Counter((p[a], p[b]) for p in seed_pts)
        h = Counter(c.values())
        fiber_hist[f"{a}{b}"] = {
            "nonempty_fibers": len(c),
            "max_fiber": max(c.values()),
            "histogram_size_to_count": {str(k): v for k, v in sorted(h.items())},
        }

    addable = zero
    one_conflict_total = counts.get(1, 0)
    private_hist = Counter(private.values())
    result = {
        "seed_file": str(SEED),
        "seed_sha256": hashlib.sha256(SEED.read_bytes()).hexdigest(),
        "d": D,
        "N": N,
        "vertices": NV,
        "seed_claimed_M": len(seed_pts),
        "seed_M": len(seed_ids),
        "seed_pairwise_verification": ver_b,
        "seed_bitmask_verification": ver_a,
        "seed_maximal_iff_zero_addable": True,
        "addable_zero_conflict_vertices": len(addable),
        "addable_vertex_indices": addable,
        "outside_seed_conflict_count_distribution": {
            str(k): counts.get(k, 0) for k in range(0, 82)
        },
        "outside_seed_conflict_count_histogram": {
            "min": min(conflict_seed[v].bit_count() for v in range(NV) if v not in set(seed_ids)),
            "max": max(conflict_seed[v].bit_count() for v in range(NV) if v not in set(seed_ids)),
            "nonzero_buckets": {str(k): v for k, v in sorted(counts.items())},
        },
        "one_conflict_total": one_conflict_total,
        "private_neighbor_counts_by_seed_position": [private.get(k, 0) for k in range(108)],
        "private_neighbor_histogram": {str(k): v for k, v in sorted(private_hist.items())},
        "seed_coverage_multiplicity_histogram": {str(k): v for k, v in sorted(cov_hist.items())},
        "coordinate_slice_occupancy_axis0_to_axis3": slices,
        "two_dimensional_fiber_census": fiber_hist,
        "notes": [
            "All counts are exact integer counts over all 2401 vertices of Z7^4.",
            "Seed verification uses (A) centers bitset S with closed(x) intersect S == {x}, and (B) direct pairwise cyclic Chebyshev distances.",
            "A vertex outside the seed with c conflicts requires deleting at least c seed points before insertion; c=0 gives a pure augmentation.",
        ],
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: result[k] for k in [
        "seed_M", "seed_pairwise_verification", "seed_bitmask_verification",
        "addable_zero_conflict_vertices", "outside_seed_conflict_count_histogram",
        "private_neighbor_histogram", "seed_coverage_multiplicity_histogram",
        "coordinate_slice_occupancy_axis0_to_axis3", "two_dimensional_fiber_census",
    ]}, indent=2))


if __name__ == "__main__":
    main()
