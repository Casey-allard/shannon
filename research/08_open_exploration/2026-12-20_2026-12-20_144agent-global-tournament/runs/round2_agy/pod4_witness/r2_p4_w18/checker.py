#!/opt/homebrew/opt/python@3.15/bin/python3
"""Standalone exact double-verifier for independent sets in C_n^2.

Performs five independent exact integer checks (zero external dependencies):
  1. All-pairs cyclic Lee-distance conflict check: max(d_n(x1,x2), d_n(y1,y2)) >= 2.
  2. 2x2-clique packing check: |I ∩ Q(a,b)| <= 1 for all (a,b) in Z_n^2.
  3. Arbitrary-precision integer bitmask independence & maximality check.
  4. Row-pair double-counting upper-bound check: |I_i| + |I_{i+1}| <= (n-1)//2.
  5. Exact optimality comparison against floor(n * ((n-1)//2) / 2).

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checker.py [witness.json ...]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def lee_dist(a: int, b: int, n: int) -> int:
    d = (a - b) % n
    return d if d <= n - d else n - d


def verify_witness_dict(data: dict) -> dict:
    n = int(data["n"])
    if n < 3 or n % 2 == 0:
        raise ValueError(f"Expected odd n >= 3, got {n}")
    raw_verts = data["vertices"]
    verts = [(int(v[0]), int(v[1])) for v in raw_verts]
    m = len(verts)

    # Coordinate range & uniqueness
    for x, y in verts:
        if not (0 <= x < n and 0 <= y < n):
            raise ValueError(f"Vertex {(x, y)} out of range [0, {n - 1}]")
    vert_set = set(verts)
    if len(vert_set) != m:
        raise ValueError(f"Duplicate vertices found: len(list)={m}, len(set)={len(vert_set)}")

    # Method 1: all-pairs cyclic Lee-distance check
    pair_conflicts = 0
    min_chebyshev_lee = n
    for i in range(m):
        x1, y1 = verts[i]
        for j in range(i + 1, m):
            x2, y2 = verts[j]
            d = max(lee_dist(x1, x2, n), lee_dist(y1, y2, n))
            if d < min_chebyshev_lee:
                min_chebyshev_lee = d
            if d <= 1:
                pair_conflicts += 1

    # Method 2: 2x2-clique packing check
    clique_overlaps = 0
    occupied_cliques = 0
    for a in range(n):
        for b in range(n):
            cnt = 0
            for dx in (0, 1):
                for dy in (0, 1):
                    if ((a + dx) % n, (b + dy) % n) in vert_set:
                        cnt += 1
            if cnt > 0:
                occupied_cliques += 1
            if cnt > 1:
                clique_overlaps += 1
    empty_cliques = n * n - occupied_cliques

    # Method 3: exact integer bitmask independence & maximality check
    n_sq = n * n
    full_mask = (1 << n_sq) - 1
    i_mask = 0
    for x, y in verts:
        i_mask |= 1 << (x * n + y)

    bitmask_conflicts = 0
    covered_mask = 0
    for x, y in verts:
        closed_n = 0
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                closed_n |= 1 << (((x + dx) % n) * n + ((y + dy) % n))
        v_bit = 1 << (x * n + y)
        open_n = closed_n ^ v_bit
        if i_mask & open_n:
            bitmask_conflicts += 1
        covered_mask |= closed_n

    uncovered_mask = full_mask ^ covered_mask
    uncovered_count = uncovered_mask.bit_count()

    # Method 4: row-pair double-counting certificate
    rows: list[list[int]] = [[] for _ in range(n)]
    for x, y in sorted(verts):
        rows[x].append(y)
    alpha_cn = (n - 1) // 2
    row_sizes = [len(r) for r in rows]
    row_pair_sums = [row_sizes[i] + row_sizes[(i + 1) % n] for i in range(n)]
    row_pair_conflicts = 0
    for i in range(n):
        ys = rows[i] + rows[(i + 1) % n]
        if len(set(ys)) != len(ys):
            row_pair_conflicts += 1
            continue
        ys_sorted = sorted(ys)
        for k in range(len(ys_sorted)):
            d = lee_dist(ys_sorted[k], ys_sorted[(k + 1) % len(ys_sorted)], n)
            if d <= 1 and len(ys_sorted) > 1:
                row_pair_conflicts += 1
    row_pair_upper = (n * alpha_cn) // 2
    row_pair_bound_ok = (
        row_pair_conflicts == 0
        and max(row_pair_sums) <= alpha_cn
        and sum(row_pair_sums) == 2 * m
        and m <= row_pair_upper
    )

    # Check declared claimed size if present
    declared_size = data.get("size")
    size_matches = declared_size is None or int(declared_size) == m

    all_passed = (
        pair_conflicts == 0
        and clique_overlaps == 0
        and occupied_cliques == 4 * m
        and bitmask_conflicts == 0
        and row_pair_bound_ok
        and size_matches
    )

    return {
        "graph": f"C_{n}^2",
        "n": n,
        "num_vertices_graph": n_sq,
        "size": m,
        "rate_sqrt": m ** 0.5,
        "pair_conflicts": pair_conflicts,
        "min_chebyshev_lee_dist": min_chebyshev_lee,
        "clique_overlaps": clique_overlaps,
        "occupied_2x2_cliques": occupied_cliques,
        "empty_2x2_cliques": empty_cliques,
        "bitmask_conflicts": bitmask_conflicts,
        "uncovered_vertices": uncovered_count,
        "is_maximal": uncovered_count == 0,
        "row_sizes": row_sizes,
        "row_pair_sums": row_pair_sums,
        "max_row_pair_sum": max(row_pair_sums),
        "alpha_cn": alpha_cn,
        "row_pair_conflicts": row_pair_conflicts,
        "row_pair_upper_bound": row_pair_upper,
        "is_optimal_alpha": m == row_pair_upper and all_passed,
        "all_checks_passed": all_passed,
    }


def main(argv: list[str]) -> int:
    here = Path(__file__).resolve().parent
    paths = [Path(p) for p in argv[1:]] if len(argv) > 1 else [
        here / "witness_c13_sq_39.json",
        here / "witness_c15_sq_52.json",
    ]
    results = []
    ok = True
    for p in paths:
        data = json.loads(p.read_text(encoding="utf-8"))
        res = verify_witness_dict(data)
        res["file"] = p.name
        results.append(res)
        ok = ok and res["all_checks_passed"]
    print(json.dumps({"all_passed": ok, "results": results}, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
