#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent pure-stdlib exact integer checker for C_n^{boxtimes 2} independent sets.

Uses zero floating-point arithmetic and shares zero code with script.py.
Checks every witness via four independent methods:
  1. All-pairs cyclic distance check (O(M^2))
  2. Exact 2x2 clique-grid cover check (O(n^2))
  3. Integer bitmask strong-product neighborhood check (O(M))
  4. Difference-set exclusion check against {-1, 0, 1}^2 mod n

Also verifies inclusion-maximality, disjoint 2x2-block hole count (n^2 - 4M),
row/column adjacent-strip projections, and the exact written upper bound
alpha(C_n^{boxtimes 2}) <= floor(n * ((n - 1) // 2) / 2) for odd n >= 3.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def _validate_format(n: object, raw_vertices: object) -> tuple[int, list[tuple[int, int]]]:
    if not isinstance(n, int) or isinstance(n, bool) or n < 3 or n % 2 == 0:
        raise ValueError(f"Expected odd integer n >= 3, got {n!r}")
    if not isinstance(raw_vertices, list):
        raise ValueError("Expected 'vertices' to be a list")
    verts: list[tuple[int, int]] = []
    for idx, pt in enumerate(raw_vertices):
        if not isinstance(pt, list) or len(pt) != 2:
            raise ValueError(f"Vertex #{idx} is not a 2-element list: {pt!r}")
        x, y = pt[0], pt[1]
        if (
            not isinstance(x, int)
            or isinstance(x, bool)
            or not isinstance(y, int)
            or isinstance(y, bool)
        ):
            raise ValueError(f"Vertex #{idx} has non-integer coordinates: {pt!r}")
        if not (0 <= x < n and 0 <= y < n):
            raise ValueError(f"Vertex #{idx} out of range [0, {n}): {pt!r}")
        verts.append((x, y))
    if len(set(verts)) != len(verts):
        raise ValueError(f"Duplicate vertices found: {len(verts)} entries vs {len(set(verts))} unique")
    return n, verts


def _cyc_dist(a: int, b: int, n: int) -> int:
    d = (a - b) % n
    return d if d <= n - d else n - d


def _neighbor_mask(x: int, y: int, n: int) -> int:
    """Bitmask of the 8 strong-product neighbors of (x, y) in C_n^{boxtimes 2}."""
    mask = 0
    for dx in (-1, 0, 1):
        nx = (x + dx) % n
        for dy in (-1, 0, 1):
            if dx == 0 and dy == 0:
                continue
            ny = (y + dy) % n
            mask |= 1 << (nx * n + ny)
    return mask


def verify_witness_data(data: dict) -> dict:
    n, verts = _validate_format(data.get("n"), data.get("vertices"))
    m = len(verts)
    k = (n - 1) // 2
    exact_upper_bound = (n * k) // 2
    if "size" in data and data["size"] != m:
        raise ValueError(f"Claimed size {data['size']} != actual len(vertices) {m}")

    # Method 1: all-pairs cyclic distance
    m1_conflicts = 0
    for i in range(m):
        xi, yi = verts[i]
        for j in range(i + 1, m):
            xj, yj = verts[j]
            dx = _cyc_dist(xi, xj, n)
            dy = _cyc_dist(yi, yj, n)
            if dx <= 1 and dy <= 1:
                m1_conflicts += 1

    # Method 2: exact 2x2 clique grid
    grid = [[0] * n for _ in range(n)]
    for x, y in verts:
        grid[x][y] += 1
    grid_sum = sum(sum(row) for row in grid)
    m2_bad_cliques = 0
    for r in range(n):
        rn = (r + 1) % n
        for c in range(n):
            cn = (c + 1) % n
            if grid[r][c] + grid[rn][c] + grid[r][cn] + grid[rn][cn] > 1:
                m2_bad_cliques += 1

    # Method 3: integer bitmask closed-neighborhood / conflict check
    occupied = 0
    for x, y in verts:
        occupied |= 1 << (x * n + y)
    m3_conflicts = 0
    for x, y in verts:
        if _neighbor_mask(x, y, n) & occupied:
            m3_conflicts += 1

    # Method 4: forbidden difference set {-1, 0, 1}^2 mod n
    forbidden = {(dx % n, dy % n) for dx in (-1, 0, 1) for dy in (-1, 0, 1)}
    m4_conflicts = 0
    for i in range(m):
        xi, yi = verts[i]
        for j in range(m):
            if i == j:
                continue
            xj, yj = verts[j]
            if ((xi - xj) % n, (yi - yj) % n) in forbidden:
                m4_conflicts += 1

    # Inclusion-maximality check
    addable_vertices = []
    for x in range(n):
        for y in range(n):
            bit = 1 << (x * n + y)
            if occupied & bit:
                continue
            if (_neighbor_mask(x, y, n) & occupied) == 0:
                addable_vertices.append([x, y])

    # Disjoint 2x2 block coverage (anchor at each (x, y) in I)
    cover = [[0] * n for _ in range(n)]
    overlap_cells = 0
    for x, y in verts:
        for dx in (0, 1):
            for dy in (0, 1):
                cx, cy = (x + dx) % n, (y + dy) % n
                cover[cx][cy] += 1
                if cover[cx][cy] > 1:
                    overlap_cells += 1
    uncovered_cells = sum(1 for r in range(n) for c in range(n) if cover[r][c] == 0)

    # Row / column counts and strip projections (exact upper bound sanity check)
    row_counts = [sum(grid[r]) for r in range(n)]
    col_counts = [sum(grid[r][c] for r in range(n)) for c in range(n)]
    row_strip_sums = [row_counts[r] + row_counts[(r + 1) % n] for r in range(n)]
    col_strip_sums = [col_counts[c] + col_counts[(c + 1) % n] for c in range(n)]

    # Verify each strip projection is genuinely conflict-free in C_n
    strip_projection_ok = True
    for r in range(n):
        rn = (r + 1) % n
        ys = [y for x, y in verts if x == r or x == rn]
        if len(set(ys)) != len(ys) or len(ys) > k:
            strip_projection_ok = False
        for i in range(len(ys)):
            for j in range(i + 1, len(ys)):
                if _cyc_dist(ys[i], ys[j], n) <= 1:
                    strip_projection_ok = False
    for c in range(n):
        cn = (c + 1) % n
        xs = [x for x, y in verts if y == c or y == cn]
        if len(set(xs)) != len(xs) or len(xs) > k:
            strip_projection_ok = False
        for i in range(len(xs)):
            for j in range(i + 1, len(xs)):
                if _cyc_dist(xs[i], xs[j], n) <= 1:
                    strip_projection_ok = False

    # Translation stabilizer in Z_n^2
    vert_set = set(verts)
    stabilizer = []
    for dx in range(n):
        for dy in range(n):
            if all(((x + dx) % n, (y + dy) % n) in vert_set for x, y in verts):
                stabilizer.append([dx, dy])

    # Optional closed-form check for n=9: {(x, (s*x + 2j) % 9) : x in Z_9, j in {0, 1}} for s in {4, 5}
    closed_form_c9_formula = None
    closed_form_c9_match = None
    if n == 9:
        c9_s4 = {(x, (4 * x + 2 * j) % 9) for x in range(9) for j in (0, 1)}
        c9_s5 = {(x, (5 * x + 2 * j) % 9) for x in range(9) for j in (0, 1)}
        if vert_set == c9_s4:
            closed_form_c9_match = True
            closed_form_c9_formula = "{(x, (4*x + 2*j) mod 9) : x in Z_9, j in {0, 1}}"
        elif vert_set == c9_s5:
            closed_form_c9_match = True
            closed_form_c9_formula = "{(x, (5*x + 2*j) mod 9) : x in Z_9, j in {0, 1}}"
        else:
            closed_form_c9_match = False

    passed = (
        m1_conflicts == 0
        and m2_bad_cliques == 0
        and grid_sum == m
        and m3_conflicts == 0
        and m4_conflicts == 0
        and strip_projection_ok
        and overlap_cells == 0
        and uncovered_cells == n * n - 4 * m
        and m <= exact_upper_bound
    )

    return {
        "graph": f"C_{n}^2",
        "n": n,
        "num_vertices": n * n,
        "size": m,
        "alpha_exact_upper_bound": exact_upper_bound,
        "achieves_exact_alpha": m == exact_upper_bound,
        "passed": passed,
        "checks": {
            "method1_all_pairs_conflicts": m1_conflicts,
            "method2_bad_2x2_cliques": m2_bad_cliques,
            "method2_grid_sum_equals_size": grid_sum == m,
            "method3_bitmask_conflicts": m3_conflicts,
            "method4_forbidden_diff_conflicts": m4_conflicts,
            "strip_projection_valid_all_strips": strip_projection_ok,
            "disjoint_2x2_overlap_cells": overlap_cells,
            "uncovered_2x2_holes": uncovered_cells,
            "expected_holes_n2_minus_4M": n * n - 4 * m,
        },
        "inclusion_maximal": len(addable_vertices) == 0,
        "addable_vertices_count": len(addable_vertices),
        "addable_vertices": addable_vertices,
        "row_counts": row_counts,
        "col_counts": col_counts,
        "row_strip_sums": row_strip_sums,
        "col_strip_sums": col_strip_sums,
        "translation_stabilizer_order": len(stabilizer),
        "translation_stabilizer": stabilizer,
        "closed_form_c9_match": closed_form_c9_match,
        "closed_form_c9_formula": closed_form_c9_formula,
    }


def verify_witness_file(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    result = verify_witness_data(data)
    result["file"] = path.name
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", help="witness JSON file(s) to verify")
    args = parser.parse_args(argv)

    results = []
    all_ok = True
    for f in args.files:
        res = verify_witness_file(Path(f))
        results.append(res)
        if not res["passed"]:
            all_ok = False
    print(json.dumps({"all_passed": all_ok, "results": results}, indent=2, sort_keys=True))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
