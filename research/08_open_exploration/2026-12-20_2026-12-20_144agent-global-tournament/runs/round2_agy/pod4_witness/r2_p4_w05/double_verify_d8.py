#!/usr/bin/env python3
"""Exact double-method verifier for independent sets in C_7^8.

Method 1: 2^8-cube packing disjointness (u, v adjacent iff (u+{0,1}^8) cap (v+{0,1}^8) != empty).
Method 2: Separable 1D cyclic dilation degree count (deg[u] == 1 iff u has no distinct neighbor)
          + exact uncovered (deg == 0) maximality check + exact 3D/1D structural diagnostics.
"""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np


def load_coords(path: Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = tuple(int(tok) for tok in s.split())
            if len(vals) != 8 or not all(0 <= v < 7 for v in vals):
                raise ValueError(f"Invalid coordinate row: {s!r}")
            pts.append(vals)
    return pts


def verify_d8_double(path: Path) -> dict:
    pts = load_coords(path)
    m = len(pts)
    m_unique = len(set(pts))
    arr = np.array(pts, dtype=np.int8)
    powers = 7 ** np.arange(7, -1, -1, dtype=np.int64)
    n_total = 7 ** 8

    # Method 1: 2^8-cube packing disjointness
    cube = np.zeros(n_total, dtype=np.uint8)
    offsets = np.array([[(mask >> b) & 1 for b in range(8)] for mask in range(256)], dtype=np.int8)
    for off in offsets:
        sidx = ((arr + off) % 7) @ powers
        np.add.at(cube, sidx, 1)
    m1_max_count = int(cube.max())
    m1_collisions = int((cube > 1).sum())
    m1_covered = int((cube > 0).sum())

    # Method 2: Separable 1D cyclic dilation
    occ = np.zeros((7,) * 8, dtype=np.uint8)
    occ[tuple(arr.T)] = 1
    deg = occ.astype(np.uint16)
    for ax in range(8):
        deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
    m2_occ_max_deg = int(deg[occ == 1].max())
    m2_occ_min_deg = int(deg[occ == 1].min())
    m2_uncovered = int((deg == 0).sum())
    m2_deg1_noncode = int(((deg == 1) & (occ == 0)).sum())
    m2_deg2_noncode = int(((deg == 2) & (occ == 0)).sum())

    # Structural C_5 x C_7^3 factorization summary
    by3: dict[tuple[int, ...], set[tuple[int, ...]]] = defaultdict(set)
    for p in pts:
        by3[p[:3]].add(p[3:])
    fiber_hist = sorted(Counter(len(v) for v in by3.values()).items())
    slice_1d = [
        [int(np.sum(arr[:, c] == v)) for v in range(7)]
        for c in range(8)
    ]

    ok = (
        m == m_unique
        and m1_max_count == 1
        and m1_collisions == 0
        and m2_occ_max_deg == 1
        and m2_occ_min_deg == 1
    )
    return {
        "file": str(path),
        "M": m,
        "unique": m_unique,
        "rate_M_pow_1_8": float(m ** (1.0 / 8.0)),
        "exact_ok": ok,
        "method1_cube_packing": {
            "max_count": m1_max_count,
            "collisions": m1_collisions,
            "covered": m1_covered,
            "total": n_total,
            "coverage_fraction": m1_covered / n_total,
        },
        "method2_separable_dilation": {
            "occ_min_deg": m2_occ_min_deg,
            "occ_max_deg": m2_occ_max_deg,
            "uncovered_deg0": m2_uncovered,
            "maximal": m2_uncovered == 0,
            "deg1_noncode": m2_deg1_noncode,
            "deg2_noncode": m2_deg2_noncode,
        },
        "structure": {
            "num_3d_prefixes": len(by3),
            "fiber_size_hist": fiber_hist,
            "slice_1d_min_max": [(min(s), max(s)) for s in slice_1d],
        },
    }


def main() -> int:
    tourn = Path(__file__).resolve().parents[4]
    default_in = tourn / "runs/round1/pod4_witness/data/d8_stage21_12143.txt"
    in_path = Path(sys.argv[1]) if len(sys.argv) > 1 else default_in
    res = verify_d8_double(in_path)
    print(json.dumps(res, indent=2))
    return 0 if res["exact_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
