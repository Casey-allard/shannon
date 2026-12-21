#!/usr/bin/env python3
"""Shared exact Z7^4 graph utilities for lq-p3-w20."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

N = 7
D = 4
NV = N ** D
HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
SEED_PATH = CAMPAIGN_ROOT / "seeds" / "d4_M108.txt"


def cyc_dist(a: int, b: int) -> int:
    diff = (a - b) % N
    return min(diff, N - diff)


def encode(point: tuple[int, ...] | list[int]) -> int:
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


def parse_seed(path: Path = SEED_PATH) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        vals = tuple(int(tok) for tok in line.split())
        if len(vals) != D or any(not (0 <= v < N) for v in vals):
            raise ValueError(f"bad point row: {raw!r}")
        pts.append(vals)
    return pts


def build_closed_masks() -> list[int]:
    """closed[i] = {vertices at cyclic L_inf distance <= 1 from i}, size 81."""
    offsets = list(itertools.product((-1, 0, 1), repeat=D))
    coords = [decode(i) for i in range(NV)]
    masks = [0] * NV
    for i, p in enumerate(coords):
        m = 0
        for off in offsets:
            q = tuple((p[j] + off[j]) % N for j in range(D))
            m |= 1 << encode(q)
        assert m.bit_count() == 3 ** D
        masks[i] = m
    return masks


def build_conflict_lists(closed: list[int] | None = None) -> list[list[int]]:
    """conflict[i] excludes i and contains all 80 confusable vertices."""
    if closed is None:
        closed = build_closed_masks()
    out = []
    for i in range(NV):
        m = closed[i] & ~(1 << i)
        row = []
        while m:
            b = m & -m
            row.append(b.bit_length() - 1)
            m ^= b
        assert len(row) == 80
        out.append(row)
    return out


def verify_bitmask(point_ids: list[int], closed: list[int]) -> dict:
    S = 0
    for i in point_ids:
        S |= 1 << i
    bad = []
    worst = 0
    for i in point_ids:
        c = ((closed[i] & S) & ~(1 << i)).bit_count()
        if c > worst:
            worst = c
        if c:
            bad.append(i)
    return {
        "method": "big-integer centers bitset S; closed_3^4(x) & S == {x}",
        "distinct_points": S.bit_count(),
        "max_foreign_centers_in_closed_neighborhood": worst,
        "bad_center_indices_first_10": bad[:10],
        "zero_conflict": S.bit_count() == len(point_ids) and worst == 0,
    }


def verify_pairwise_points(points: list[tuple[int, ...] | list[int]]) -> dict:
    bad = []
    min_md = 99
    pairs = 0
    for u in range(len(points)):
        pu = points[u]
        for v in range(u + 1, len(points)):
            pv = points[v]
            pairs += 1
            md = 0
            for j in range(D):
                d = cyc_dist(int(pu[j]), int(pv[j]))
                if d > md:
                    md = d
            if md < min_md:
                min_md = md
            if md < 2:
                bad.append([u, v, md])
                if len(bad) >= 10:
                    return {
                        "method": "direct pairwise cyclic-coordinate Chebyshev loop",
                        "pairs_tested": pairs,
                        "min_chebyshev_distance": min_md,
                        "conflict_pairs_first_10": bad,
                        "zero_conflict": False,
                    }
    return {
        "method": "direct pairwise cyclic-coordinate Chebyshev loop",
        "pairs_tested": pairs,
        "min_chebyshev_distance": min_md,
        "conflict_pairs_first_10": bad,
        "zero_conflict": len(bad) == 0,
    }


def verify_ids_double(point_ids: list[int], closed: list[int]) -> dict:
    pts = [decode(i) for i in point_ids]
    a = verify_bitmask(point_ids, closed)
    b = verify_pairwise_points(pts)
    return {"M": len(point_ids), "bitmask": a, "pairwise": b, "both_zero_conflict": a["zero_conflict"] and b["zero_conflict"]}


def seed_sha256() -> str:
    return hashlib.sha256(SEED_PATH.read_bytes()).hexdigest()


def write_json(path: Path, obj: object) -> None:
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
