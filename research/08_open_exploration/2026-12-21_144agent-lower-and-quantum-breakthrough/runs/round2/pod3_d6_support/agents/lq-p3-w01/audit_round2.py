#!/usr/bin/env python3
"""Round-2 exact audit and structural census for d=6 base witnesses M=1120 / M=1119.

Deliverables built by this script (all under this agent directory):
  * two independent exact zero-conflict checks for witness_d6_M1120.json and
    witness_d6_M1119.json:
      Method A: Python big-integer bitset of S; for every nonzero offset
                o in {-1,0,1}^6, (S shifted by o) & S must be empty, which is
                equivalent to N_closed[x] & S = {x} for every x in S.
      Method B: direct cyclic-coordinate pairwise Chebyshev loop over all
                M(M-1)/2 pairs, exact integer distances in C7 per coordinate.
  * invocation of the shared campaign verifier checks/verify_lower_and_quantum.py
    on both witnesses (report saved as shared_verifier_report.json);
  * structural census of M1120, M1119, and the d6 seed M1118:
      - 1D layer histograms (per axis, 7 coordinate layers)
      - 2D layer histograms (15 coordinate pairs x 7x7 cells; marginal checks)
      - exact set intersections among M1120, M1119, seed M1118
      - coverage multiplicity / private-neighbor / blocker histograms in Z_7^6
      - canonical hashes (Pod1 int64 canonical hash, sorted-coordinate hash,
        raw-file sha256)
  * pure-integer threshold comparisons (imports exact_threshold.py).

CLI:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      audit_round2.py --out round2_audit.json
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      audit_round2.py --selftest --out selftest_round2_audit.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import struct
import subprocess
import sys
from collections import Counter
from decimal import Decimal, ROUND_HALF_EVEN, localcontext
from fractions import Fraction
from itertools import product
from pathlib import Path

from exact_threshold import (
    BASELINE_DECIMAL,
    BASELINE_DEN,
    BASELINE_NUM,
    D6_SEED_M,
    D6_THRESHOLD_M,
    baseline_min_M,
    beats_baseline,
    decimal_root_str,
    relation,
    verify_d6_threshold,
)

HERE = Path(__file__).resolve().parent
POD3_DIR = HERE.parents[1]
CAMPAIGN_ROOT = HERE.parents[4]
COMMON_BASE = POD3_DIR / "common" / "base"
SEEDS_DIR = CAMPAIGN_ROOT / "seeds"
SHARED_VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_lower_and_quantum.py"
ROUND1_POD1_W09 = (
    CAMPAIGN_ROOT
    / "runs"
    / "round1"
    / "pod1_lower_records"
    / "agents"
    / "lq-p1-w09"
)

D = 6
SEED_D6_FILE = SEEDS_DIR / "d6_M1118.txt"

WITNESS_SPECS = [
    {
        "name": "M1120",
        "file": COMMON_BASE / "witness_d6_M1120.json",
        "expected_M": 1120,
        "expected_sha256": "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7",
        "expected_witness_id": "lq-p1-w09-d6-M1120-lns-v1",
    },
    {
        "name": "M1119",
        "file": COMMON_BASE / "witness_d6_M1119.json",
        "expected_M": 1119,
        "expected_sha256": "53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e",
        "expected_witness_id": "lq-p1-w09-d6-M1119-lns-v1",
    },
]

CANONICAL_TEXT_ENCODING = (
    "sorted lexicographic list of integer d-tuples, one tuple per line "
    "'c0 c1 ... c(d-1)\\n' in ASCII, terminal newline included (d coordinates per line)"
)
POD1_HASH_ENCODING = (
    "sha256 over ASCII header 'd=<d>;M=<M>;' then row-major little-endian "
    "signed int64 coordinates (matching lq-p1-w09 common.py sha256_points)"
)


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------
def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(Path(path).read_bytes())


def encode_base7(p: tuple[int, ...]) -> int:
    c = 0
    step = 1
    for x in p:
        c += x * step
        step *= 7
    return c


def decode_base7(code: int, d: int) -> tuple[int, ...]:
    vals = []
    for _ in range(d):
        vals.append(code % 7)
        code //= 7
    return tuple(vals)


def sorted_text_bytes(points, sort: bool = True) -> bytes:
    pts = sorted(points) if sort else list(points)
    text = "\n".join(" ".join(str(c) for c in p) for p in pts) + "\n"
    return text.encode("ascii")


def sorted_text_sha256(points) -> str:
    return sha256_bytes(sorted_text_bytes(points, sort=True))


def parsed_order_text_sha256(points) -> str:
    return sha256_bytes(sorted_text_bytes(points, sort=False))


def pod1_canonical_sha256(points, d: int) -> str:
    h = hashlib.sha256()
    h.update(f"d={d};M={len(points)};".encode("ascii"))
    buf = bytearray()
    for p in points:
        for c in p:
            buf += struct.pack("<q", int(c))
    h.update(bytes(buf))
    return h.hexdigest()


def canonical_json_sha256(points) -> str:
    text = json.dumps(sorted([list(p) for p in points]), separators=(",", ":"))
    return sha256_bytes(text.encode("ascii"))


def parse_seed_text(text: str, d: int) -> dict:
    points = []
    comments = []
    blanks = 0
    total = 0
    for lineno, raw in enumerate(text.splitlines(), 1):
        total += 1
        s = raw.strip()
        if not s:
            blanks += 1
            continue
        if s.startswith("#"):
            comments.append({"line": lineno, "text": s})
            continue
        toks = s.split()
        if len(toks) != d:
            raise ValueError(f"line {lineno}: expected {d} coords, got {len(toks)}")
        points.append(tuple(int(t, 10) for t in toks))
    return {
        "points": points,
        "total_lines": total,
        "blank_lines_ignored": blanks,
        "comment_lines_ignored": comments,
    }


def validate_points(points, d: int) -> dict:
    """Check coordinate type/range/arity/distinctness exactly."""
    bad_coords = []
    bad_arity = []
    for i, p in enumerate(points):
        if len(p) != d:
            bad_arity.append(i)
            continue
        for c in p:
            if not isinstance(c, int) or isinstance(c, bool) or not (0 <= c <= 6):
                bad_coords.append({"index": i, "coordinate": c})
                break
    unique = set(tuple(p) for p in points)
    return {
        "d": d,
        "parsed_M": len(points),
        "distinct": len(unique) == len(points),
        "distinct_count": len(unique),
        "duplicate_count": len(points) - len(unique),
        "all_coordinates_integer_0_to_6": len(bad_coords) == 0,
        "bad_coordinate_count": len(bad_coords),
        "bad_arity_count": len(bad_arity),
    }


# ---------------------------------------------------------------------------
# Exact verification Method A: center bitset / closed-neighborhood box test
# ---------------------------------------------------------------------------
def neighbor_codes_for_points(points, d: int) -> list[list[int]]:
    """Closed-neighborhood codes N_closed[x] in base-7 cell order.

    Inner ordering follows itertools.product((-1,0,1), repeat=d): coordinate 0
    changes slowest, coordinate d-1 fastest.  Each row has 3**d codes.
    """
    out = []
    for p in points:
        codes = [0]
        step = 1
        for xi in p:
            vals = (((xi - 1) % 7) * step, xi * step, ((xi + 1) % 7) * step)
            codes = [c + v for c in codes for v in vals]
            step *= 7
        out.append(codes)
    return out


def offsets_d(d: int):
    return list(product((-1, 0, 1), repeat=d))


def verify_method_a_center_bitset(points, d: int, neighbor_codes=None) -> dict:
    """Big-integer bitset test of N_closed[x] & S = {x} for all x in S.

    S is a Python int with one bit per vertex of Z_7^d (base-7 code).  For every
    nonzero offset o in {-1,0,1}^d, shift S by o (coordinatewise cyclic mod 7)
    and require (shift_o S) & S == 0.  A nonzero intersection is exactly a pair
    of distinct codewords at cyclic Chebyshev distance <= 1, i.e. a conflict.
    """
    n = len(points)
    nspace = 7**d
    nbytes = (nspace + 7) // 8
    if neighbor_codes is None:
        neighbor_codes = neighbor_codes_for_points(points, d)
    codes = [encode_base7(tuple(p)) for p in points]

    buf = bytearray(nbytes)
    for c in codes:
        buf[c >> 3] |= 1 << (c & 7)
    S = int.from_bytes(buf, "little")
    s_bit_count = S.bit_count()

    offsets = offsets_d(d)
    nonzero_offsets = 0
    intersections_nonzero = 0
    first_conflict = None
    for k, o in enumerate(offsets):
        if all(v == 0 for v in o):
            continue
        nonzero_offsets += 1
        b = bytearray(nbytes)
        for i in range(n):
            c = neighbor_codes[i][k]
            b[c >> 3] |= 1 << (c & 7)
        shifted = int.from_bytes(b, "little")
        inter = shifted & S
        if inter:
            intersections_nonzero += 1
            if first_conflict is None:
                low = inter & -inter
                code = low.bit_length() - 1
                i_found = None
                for i in range(n):
                    if neighbor_codes[i][k] == code:
                        i_found = i
                        break
                j_found = None
                for j in range(n):
                    if codes[j] == code:
                        j_found = j
                        break
                first_conflict = {
                    "offset": list(o),
                    "intersection_bit_count": inter.bit_count(),
                    "intersection_cell_base7": code,
                    "shifted_point_index": i_found,
                    "center_point_index": j_found,
                    "shifted_point": (
                        list(points[i_found]) if i_found is not None else None
                    ),
                    "center_point": (
                        list(points[j_found]) if j_found is not None else None
                    ),
                }
    passed = (
        s_bit_count == n
        and nonzero_offsets == 3**d - 1
        and intersections_nonzero == 0
    )
    return {
        "passed": bool(passed),
        "method": "Python big-integer bitset: for every nonzero offset o in {-1,0,1}^d, (shift_o S) & S == 0; equivalent to N_closed[x] & S = {x} for all x in S",
        "space_bits": nspace,
        "space_bytes": nbytes,
        "S_bit_count": s_bit_count,
        "M": n,
        "distinct_codewords_in_bitset": bool(s_bit_count == n),
        "closed_neighborhood_size": 3**d,
        "nonzero_offsets_tested": nonzero_offsets,
        "expected_nonzero_offsets": 3**d - 1,
        "offsets_with_nonempty_intersection": intersections_nonzero,
        "conflicts_found": intersections_nonzero,
        "first_conflict": first_conflict,
    }


# ---------------------------------------------------------------------------
# Exact verification Method B: direct cyclic-coordinate pairwise loop
# ---------------------------------------------------------------------------
def verify_method_b_direct_pairwise(points, d: int) -> dict:
    """Naive exhaustive pairwise exact cyclic-Chebyshev loop over all pairs."""
    n = len(points)
    conflicts = 0
    first_conflict = None
    min_maxdist = None
    dist_hist = Counter()
    for i in range(n - 1):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            maxd = 0
            for c in range(d):
                diff = pi[c] - pj[c]
                if diff < 0:
                    diff = -diff
                if diff > 3:
                    diff = 7 - diff
                if diff > maxd:
                    maxd = diff
                    if maxd == 3:
                        break
            dist_hist[maxd] += 1
            if maxd >= 2:
                if min_maxdist is None or maxd < min_maxdist:
                    min_maxdist = maxd
            else:
                conflicts += 1
                if first_conflict is None:
                    first_conflict = {
                        "i": i,
                        "j": j,
                        "point_i": list(pi),
                        "point_j": list(pj),
                        "cyclic_linf_distance": maxd,
                    }
    pairs_total = n * (n - 1) // 2
    return {
        "passed": bool(conflicts == 0),
        "method": "direct cyclic-coordinate pairwise Chebyshev loop over all unordered pairs (exact integer)",
        "M": n,
        "d": d,
        "pairs_total": pairs_total,
        "pairs_observed": int(sum(dist_hist.values())),
        "conflicts_found": conflicts,
        "first_conflict": first_conflict,
        "min_cyclic_linf_distance": min_maxdist if conflicts == 0 else 0,
        "chebyshev_distance_histogram": {
            str(k): int(dist_hist.get(k, 0)) for k in sorted(dist_hist)
        },
    }


# ---------------------------------------------------------------------------
# Structural census
# ---------------------------------------------------------------------------
def hist_dict(values) -> dict:
    c = Counter(values)
    return {str(k): int(c[k]) for k in sorted(c)}


def census_for_set(points, d: int, neighbor_codes=None) -> dict:
    n = len(points)
    nspace = 7**d
    nbh = 3**d
    if neighbor_codes is None:
        neighbor_codes = neighbor_codes_for_points(points, d)

    # --- coverage multiplicity c(y) = |S intersect N_closed[y]| for all y ---
    cov = [0] * nspace
    for codes in neighbor_codes:
        for c in codes:
            cov[c] += 1
    hist = Counter(cov)
    maxcov = max(cov) if cov else 0
    counts_by_c = {str(k): int(hist.get(k, 0)) for k in range(0, maxcov + 1)}
    sum_counts_ok = sum(counts_by_c.values()) == nspace
    weighted_ok = sum(k * v for k, v in hist.items()) == n * nbh

    free_codes = [c for c, v in enumerate(cov) if v == 0]
    free_count = len(free_codes)
    free_info = {"count": free_count}
    if free_count:
        sample = free_codes[:50]
        free_info["sample_up_to_50"] = [
            list(decode_base7(c, d)) for c in sample
        ]
        free_info["full_list_included"] = free_count <= 50
        free_info["sample_sha256_sorted_coords"] = sorted_text_sha256(
            [decode_base7(c, d) for c in free_codes]
        ) if free_count <= 5000 else None

    # --- per-codeword private neighbors and shared/blocked open neighbors ---
    p_list = []
    center_cov_ok = True
    for i, p in enumerate(points):
        center_code = encode_base7(tuple(p))
        if cov[center_code] != 1:
            center_cov_ok = False
        q = 0
        for c in neighbor_codes[i]:
            if cov[c] == 1:
                q += 1
        p_list.append(q - 1)  # exclude the codeword's own center x
    s_list = [(nbh - 1) - p for p in p_list]
    hist_p = hist_dict(p_list)
    hist_s = hist_dict(s_list)
    sum_p = sum(p_list)
    unique_vertices = int(hist.get(1, 0))
    invariant_private_sum = sum_p == unique_vertices - n

    # --- number of other codewords whose closed box overlaps N[x] ---
    # On C7, radius-1 intervals around two centers intersect iff cyclic distance
    # <= 2 in every coordinate.  For a valid independent set this is max dist=2.
    overlap = [0] * n
    for i in range(n - 1):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            all_le2 = True
            for c in range(d):
                diff = pi[c] - pj[c]
                if diff < 0:
                    diff = -diff
                if diff > 3:
                    diff = 7 - diff
                if diff > 2:
                    all_le2 = False
                    break
            if all_le2:
                overlap[i] += 1
                overlap[j] += 1

    # --- 1D layer histograms ---
    h1_counts = []
    for axis in range(d):
        row = [0] * 7
        for p in points:
            row[p[axis]] += 1
        h1_counts.append(row)
    h1_axes = []
    h1_all = []
    for axis, row in enumerate(h1_counts):
        h1_all.extend(row)
        h1_axes.append(
            {
                "axis": axis,
                "counts_0_to_6": row,
                "sum": sum(row),
                "min": min(row),
                "max": max(row),
                "range_max_minus_min": max(row) - min(row),
                "nonzero_values": sum(1 for v in row if v),
                "empty_values": sum(1 for v in row if v == 0),
            }
        )
    h1_sum_ok = all(sum(row) == n for row in h1_counts)

    # --- 2D layer histograms ---
    h2_pairs = []
    h2_all = []
    consistent = True
    for a in range(d):
        for b in range(a + 1, d):
            counts = [[0] * 7 for _ in range(7)]
            for p in points:
                counts[p[a]][p[b]] += 1
            cells = [counts[i][j] for i in range(7) for j in range(7)]
            h2_all.extend(cells)
            row_sums = [sum(counts[i]) for i in range(7)]
            col_sums = [sum(counts[i][j] for i in range(7)) for j in range(7)]
            marg_ok = (
                row_sums == h1_counts[a] and col_sums == h1_counts[b]
            )
            consistent = consistent and marg_ok
            h2_pairs.append(
                {
                    "axes": [a, b],
                    "counts_rows_axis_a_cols_axis_b": counts,
                    "sum": sum(cells),
                    "min": min(cells),
                    "max": max(cells),
                    "range_max_minus_min": max(cells) - min(cells),
                    "nonzero_cells": sum(1 for v in cells if v),
                    "empty_cells": sum(1 for v in cells if v == 0),
                    "marginals_consistent_with_1d": bool(marg_ok),
                }
            )

    return {
        "M": n,
        "d": d,
        "space_vertices": nspace,
        "closed_neighborhood_size": nbh,
        "coverage_multiplicity_histogram_over_all_vertices": counts_by_c,
        "coverage_sum_check": {
            "sum_of_histogram_counts_equals_7^d": bool(sum_counts_ok),
            "sum_k_times_count_equals_M_times_3^d": bool(weighted_ok),
            "M_times_3^d": n * nbh,
            "space_vertices": nspace,
        },
        "free_vertices": free_info,
        "maximal_independent_set": bool(free_count == 0),
        "blocker_histogram_definition": (
            "For every y in Z_7^d, c(y)=|S intersect N_closed[y]| is the number "
            "of codewords blocking y (y is within cyclic L_inf distance <=1 of "
            "those codewords). c=0 free, c=1 uniquely dominated, c>=2 multiply blocked."
        ),
        "private_neighbor_histogram": {
            "definition": (
                "For each codeword x in S, p(x) = #{y outside S : "
                "N_closed[y] intersect S = {x}} = number of vertices y whose "
                "unique blocking codeword is x. q(x)=p(x)+1 includes the center x "
                "itself (closed private region). Histogram counts codewords by p(x)."
            ),
            "per_codeword_histogram": hist_p,
            "min": min(p_list) if p_list else None,
            "max": max(p_list) if p_list else None,
            "sum": int(sum_p),
            "mean_exact_fraction": f"{sum_p}/{n}" if n else "0/0",
            "mean_decimal_12": (
                format_decimal_fraction(sum_p, n, 12) if n else None
            ),
            "center_coverage_all_one": bool(center_cov_ok),
            "uniquely_covered_vertices_count": unique_vertices,
            "invariant_sum_p_equals_unique_vertices_minus_M": bool(
                invariant_private_sum
            ),
        },
        "blocked_open_neighbors_per_codeword_histogram": {
            "definition": (
                "s(x) = 728 - p(x) = number of open neighbors of x (size 3^d-1) "
                "that are also in the closed neighborhood of at least one other "
                "codeword; complement of p(x)."
            ),
            "per_codeword_histogram": hist_s,
            "min": min(s_list) if s_list else None,
            "max": max(s_list) if s_list else None,
            "sum": int(sum(s_list)),
        },
        "overlapping_closed_box_codewords_per_codeword_histogram": {
            "definition": (
                "For each codeword x, number of other codewords x' with "
                "N_closed[x] intersect N_closed[x'] != empty, equivalently "
                "cyclic L_inf distance(x,x') <= 2 in every coordinate."
            ),
            "per_codeword_histogram": hist_dict(overlap),
            "min": min(overlap) if overlap else None,
            "max": max(overlap) if overlap else None,
            "sum": int(sum(overlap)),
            "sum_equals_twice_pairs_at_chebyshev_distance_2": bool(
                sum(overlap) % 2 == 0
            ),
        },
        "one_dimensional_layer_histograms": {
            "axes": h1_axes,
            "aggregate_layer_count_histogram": hist_dict(h1_all),
            "total_layers": d * 7,
            "all_axis_sums_equal_M": bool(h1_sum_ok),
        },
        "two_dimensional_layer_histograms": {
            "pairs": h2_pairs,
            "pair_count": d * (d - 1) // 2,
            "cells_per_pair": 49,
            "total_cells": len(h2_all),
            "aggregate_cell_count_histogram": hist_dict(h2_all),
            "all_marginals_consistent_with_1d": bool(consistent),
        },
    }


def format_decimal_fraction(num: int, den: int, digits: int = 12) -> str:
    with localcontext() as ctx:
        ctx.prec = digits + 30
        v = Decimal(num) / Decimal(den)
        q = v.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_EVEN)
        return format(q, "f")


# ---------------------------------------------------------------------------
# Set intersections
# ---------------------------------------------------------------------------
def intersection_relation(name_a: str, a_points, name_b: str, b_points) -> dict:
    sa = set(tuple(p) for p in a_points)
    sb = set(tuple(p) for p in b_points)
    inter = sorted(sa & sb)
    only_a = sorted(sa - sb)
    only_b = sorted(sb - sa)
    union = sa | sb
    jac = Fraction(len(inter), len(union)) if union else Fraction(0, 1)
    return {
        "a": name_a,
        "b": name_b,
        "a_size": len(sa),
        "b_size": len(sb),
        "intersection_size": len(inter),
        "only_a_size": len(only_a),
        "only_b_size": len(only_b),
        "union_size": len(union),
        "jaccard_exact": f"{jac.numerator}/{jac.denominator}",
        "jaccard_decimal_12": format_decimal_fraction(
            jac.numerator, jac.denominator, 12
        ),
        "a_subset_of_b": len(only_a) == 0,
        "b_subset_of_a": len(only_b) == 0,
        "intersection_sha256_sorted_coords": sorted_text_sha256(inter),
        "only_a_sha256_sorted_coords": sorted_text_sha256(only_a),
        "only_b_sha256_sorted_coords": sorted_text_sha256(only_b),
        "only_a_points": [list(p) for p in only_a],
        "only_b_points": [list(p) for p in only_b],
    }


def triple_intersection_info(name_sets: list[tuple[str, list]]) -> dict:
    sets = [(name, set(tuple(p) for p in pts)) for name, pts in name_sets]
    common = None
    for _, s in sets:
        common = s if common is None else (common & s)
    common = sorted(common or set())
    union = set()
    for _, s in sets:
        union |= s
    return {
        "sets": [name for name, _ in sets],
        "triple_intersection_size": len(common),
        "triple_intersection_points": [list(p) for p in common],
        "triple_intersection_sha256_sorted_coords": sorted_text_sha256(common),
        "union_all_size": len(union),
    }


# ---------------------------------------------------------------------------
# Witness / seed audit
# ---------------------------------------------------------------------------
def audit_witness_spec(spec: dict) -> tuple[dict, list[tuple[int, ...]]]:
    path = spec["file"]
    raw = path.read_bytes()
    file_sha = sha256_bytes(raw)
    obj = json.loads(raw.decode("utf-8"))
    points = [tuple(p) for p in obj["points"]]
    d = obj.get("d")
    M = len(points)
    expected_M = spec["expected_M"]

    val = validate_points(points, d)
    pod1_hash = pod1_canonical_sha256(points, d)
    sorted_hash = sorted_text_sha256(points)
    order_hash = parsed_order_text_sha256(points)

    metadata_checks = {
        "raw_file_sha256": file_sha,
        "expected_raw_file_sha256": spec["expected_sha256"],
        "raw_file_sha256_matches_sync_expected": file_sha == spec["expected_sha256"],
        "witness_id": obj.get("witness_id"),
        "expected_witness_id": spec["expected_witness_id"],
        "witness_id_matches": obj.get("witness_id") == spec["expected_witness_id"],
        "kind": obj.get("kind"),
        "kind_is_discrete_z7": obj.get("kind") == "discrete_z7",
        "d": d,
        "d_is_6": d == D,
        "claimed_M": obj.get("claimed_M"),
        "claimed_M_matches_len_points": obj.get("claimed_M") == M,
        "M_matches_expected": M == expected_M,
        "distinct": val["distinct"],
        "distinct_count": val["distinct_count"],
        "duplicate_count": val["duplicate_count"],
        "all_coordinates_integer_0_to_6": val["all_coordinates_integer_0_to_6"],
        "embedded_sha256": obj.get("sha256"),
        "computed_pod1_canonical_sha256": pod1_hash,
        "embedded_sha256_matches_pod1_canonical": obj.get("sha256") == pod1_hash,
        "source": obj.get("source"),
        "notes": obj.get("notes"),
        "status_label": obj.get("status_label"),
        "embedded_beats_certified_baseline": obj.get("beats_certified_baseline"),
    }

    # provenance: raw coordinate text listed in source, if it exists in Pod1
    provenance = {"available": False}
    src = obj.get("source") or {}
    raw_rel = src.get("raw_coordinates")
    if raw_rel:
        raw_path = ROUND1_POD1_W09 / raw_rel
        if raw_path.is_file():
            raw_text = raw_path.read_text(encoding="utf-8")
            raw_pts = []
            for line in raw_text.splitlines():
                s = line.strip()
                if s:
                    raw_pts.append(tuple(int(t) for t in s.split()))
            provenance = {
                "available": True,
                "path": str(raw_path.relative_to(CAMPAIGN_ROOT)),
                "sha256": sha256_file(raw_path),
                "expected_sha256": src.get("raw_coordinates_sha256"),
                "sha256_matches": sha256_file(raw_path)
                == src.get("raw_coordinates_sha256"),
                "coordinate_count": len(raw_pts),
                "same_order_as_witness_points": raw_pts == points,
                "same_set_as_witness_points": set(raw_pts) == set(points),
            }
        else:
            provenance = {"available": False, "path_checked": str(raw_path)}

    # --- independent exact verifications ---
    neighbor_codes = neighbor_codes_for_points(points, d)
    method_a = verify_method_a_center_bitset(points, d, neighbor_codes=neighbor_codes)
    method_b = verify_method_b_direct_pairwise(points, d)
    pass_agree = bool(
        method_a["passed"] and method_b["passed"] and val["distinct"]
    )

    # cross-check the witness's own embedded verification/source m-iii claims
    embedded_crosscheck = {}
    verif = obj.get("verification") or {}
    emb_direct = verif.get("direct") or {}
    emb_bitmask = verif.get("bitmask") or {}
    emb_miii = src.get("method_iii") or {}
    embedded_crosscheck = {
        "embedded_direct": {
            "present": bool(emb_direct),
            "conflicts": emb_direct.get("conflicts"),
            "ok": emb_direct.get("ok"),
            "matches_method_b": (
                emb_direct.get("conflicts") == method_b["conflicts_found"]
                and emb_direct.get("ok") == method_b["passed"]
            ),
        },
        "embedded_bitmask": {
            "present": bool(emb_bitmask),
            "conflicts": emb_bitmask.get("conflicts"),
            "ok": emb_bitmask.get("ok"),
            "bits": emb_bitmask.get("bits"),
            "matches_method_a": (
                emb_bitmask.get("conflicts") == method_a["conflicts_found"]
                and emb_bitmask.get("ok") == method_a["passed"]
                and emb_bitmask.get("bits") == 7**d
            ),
        },
        "embedded_method_iii": {
            "present": bool(emb_miii),
            "pairs": emb_miii.get("pairs"),
            "conflicts": emb_miii.get("conflicts"),
            "min_cyclic_linf_distance": emb_miii.get("min_cyclic_linf_distance"),
            "ok": emb_miii.get("ok"),
            "matches_method_b": (
                emb_miii.get("pairs") == method_b["pairs_total"]
                and emb_miii.get("conflicts") == method_b["conflicts_found"]
                and emb_miii.get("min_cyclic_linf_distance")
                == method_b["min_cyclic_linf_distance"]
                and emb_miii.get("ok") == method_b["passed"]
            ),
        },
    }

    census = census_for_set(points, d, neighbor_codes=neighbor_codes)

    thresh = relation(M, d)
    result = {
        "name": spec["name"],
        "path": str(path.relative_to(CAMPAIGN_ROOT)),
        "d": d,
        "M": M,
        "expected_M": expected_M,
        "metadata_checks": metadata_checks,
        "provenance_raw_coordinates": provenance,
        "canonical_hashes": {
            "raw_file_sha256": file_sha,
            "pod1_canonical_int64_sha256": pod1_hash,
            "pod1_encoding": POD1_HASH_ENCODING,
            "embedded_sha256_matches_pod1_canonical": (
                obj.get("sha256") == pod1_hash
            ),
            "sorted_coords_text_sha256": sorted_hash,
            "parsed_order_coords_text_sha256": order_hash,
            "canonical_json_compact_sha256": canonical_json_sha256(points),
            "canonical_text_encoding": CANONICAL_TEXT_ENCODING,
        },
        "exact_methods": {
            "method_a_center_bitset": method_a,
            "method_b_direct_pairwise": method_b,
            "both_methods_pass": pass_agree,
            "methods_agree_zero_conflicts": (
                method_a["passed"] == method_b["passed"]
            ),
        },
        "embedded_verification_crosscheck": embedded_crosscheck,
        "threshold": thresh,
        "structural_census": census,
        "valid_audit": bool(
            file_sha == spec["expected_sha256"]
            and obj.get("claimed_M") == M
            and M == expected_M
            and d == D
            and val["distinct"]
            and val["all_coordinates_integer_0_to_6"]
            and pass_agree
            and obj.get("sha256") == pod1_hash
        ),
    }
    return result, points


def audit_seed_d6() -> tuple[dict, list[tuple[int, ...]]]:
    raw = SEED_D6_FILE.read_bytes()
    text = raw.decode("utf-8")
    parsed = parse_seed_text(text, D)
    points = parsed["points"]
    val = validate_points(points, D)
    neighbor_codes = neighbor_codes_for_points(points, D)
    method_a = verify_method_a_center_bitset(points, D, neighbor_codes=neighbor_codes)
    method_b = verify_method_b_direct_pairwise(points, D)
    census = census_for_set(points, D, neighbor_codes=neighbor_codes)
    result = {
        "name": "seed_M1118",
        "path": str(SEED_D6_FILE.relative_to(CAMPAIGN_ROOT)),
        "d": D,
        "M": len(points),
        "raw_file_sha256": sha256_bytes(raw),
        "total_lines": parsed["total_lines"],
        "blank_lines_ignored": parsed["blank_lines_ignored"],
        "comment_lines_ignored": len(parsed["comment_lines_ignored"]),
        "comment_lines": parsed["comment_lines_ignored"],
        "validation": val,
        "canonical_hashes": {
            "raw_file_sha256": sha256_bytes(raw),
            "pod1_canonical_int64_sha256": pod1_canonical_sha256(points, D),
            "pod1_encoding": POD1_HASH_ENCODING,
            "sorted_coords_text_sha256": sorted_text_sha256(points),
            "parsed_order_coords_text_sha256": parsed_order_text_sha256(points),
            "canonical_json_compact_sha256": canonical_json_sha256(points),
            "canonical_text_encoding": CANONICAL_TEXT_ENCODING,
        },
        "exact_methods": {
            "method_a_center_bitset": method_a,
            "method_b_direct_pairwise": method_b,
            "both_methods_pass": bool(method_a["passed"] and method_b["passed"]),
        },
        "threshold": relation(len(points), D),
        "structural_census": census,
        "valid_audit": bool(
            method_a["passed"]
            and method_b["passed"]
            and val["distinct"]
            and val["all_coordinates_integer_0_to_6"]
            and len(points) == D6_SEED_M
        ),
    }
    return result, points


# ---------------------------------------------------------------------------
# Shared verifier invocation
# ---------------------------------------------------------------------------
def run_shared_verifier(witness_paths: list[Path], report_name: str, stdout_name: str) -> dict:
    report_path = HERE / report_name
    stdout_path = HERE / stdout_name
    rel_paths = [str(p.relative_to(CAMPAIGN_ROOT)) for p in witness_paths]
    cmd = [
        sys.executable,
        "-B",
        "-W",
        "error",
        str(SHARED_VERIFIER),
    ]
    for rp in rel_paths:
        cmd += ["--witness", rp]
    cmd += ["--json-out", str(report_path)]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        cmd,
        cwd=str(CAMPAIGN_ROOT),
        capture_output=True,
        text=True,
        env=env,
    )
    stdout_path.write_text(proc.stdout, encoding="utf-8")
    if proc.returncode != 0:
        raise RuntimeError(
            f"shared verifier failed rc={proc.returncode}: {proc.stderr[:1000]}"
        )
    with open(report_path, encoding="utf-8") as fh:
        report = json.load(fh)
    results = []
    for r in report.get("results", []):
        results.append(
            {
                "path": r.get("path"),
                "id": r.get("id"),
                "kind": r.get("kind"),
                "ok": r.get("ok"),
                "accepted": r.get("accepted"),
                "status": r.get("status"),
                "checks_all_ok": all(c.get("ok") for c in r.get("checks", [])),
                "check_names": [c.get("name") for c in r.get("checks", [])],
                "failed_checks": [
                    c for c in r.get("checks", []) if not c.get("ok")
                ],
            }
        )
    return {
        "script": str(SHARED_VERIFIER.relative_to(CAMPAIGN_ROOT)),
        "script_sha256": sha256_file(SHARED_VERIFIER),
        "tool": report.get("tool"),
        "version": report.get("version"),
        "ok": report.get("ok"),
        "summary": report.get("summary"),
        "results": results,
        "report_file": report_name,
        "stdout_file": stdout_name,
        "command": cmd,
    }


# ---------------------------------------------------------------------------
# Full audit
# ---------------------------------------------------------------------------
def full_audit(out_path: Path | None = None, run_shared: bool = True) -> dict:
    witness_results = []
    point_sets = {}
    for spec in WITNESS_SPECS:
        res, pts = audit_witness_spec(spec)
        witness_results.append(res)
        point_sets[spec["name"]] = pts
        if not res["valid_audit"]:
            raise AssertionError(f"witness audit failed for {spec['name']}")

    seed_res, seed_pts = audit_seed_d6()
    if not seed_res["valid_audit"]:
        raise AssertionError("seed d6 audit failed")
    point_sets["seed_M1118"] = seed_pts

    intersections = {
        "M1120_vs_M1119": intersection_relation(
            "M1120", point_sets["M1120"], "M1119", point_sets["M1119"]
        ),
        "M1120_vs_seed_M1118": intersection_relation(
            "M1120", point_sets["M1120"], "seed_M1118", point_sets["seed_M1118"]
        ),
        "M1119_vs_seed_M1118": intersection_relation(
            "M1119", point_sets["M1119"], "seed_M1118", point_sets["seed_M1118"]
        ),
        "triple": triple_intersection_info(
            [
                ("M1120", point_sets["M1120"]),
                ("M1119", point_sets["M1119"]),
                ("seed_M1118", point_sets["seed_M1118"]),
            ]
        ),
    }

    shared = None
    if run_shared:
        shared = run_shared_verifier(
            [spec["file"] for spec in WITNESS_SPECS],
            "shared_verifier_report.json",
            "shared_verifier_stdout.txt",
        )
        if not shared.get("ok") or shared.get("summary", {}).get("failed") != 0:
            raise AssertionError("shared verifier did not pass both witnesses")

    d6_threshold = verify_d6_threshold()
    if not d6_threshold["threshold_certified"]:
        raise AssertionError("d6 threshold check failed")

    comparisons = {
        name: relation(M, D)
        for name, M in [
            ("seed_M1118", 1118),
            ("M1119", 1119),
            ("M1120", 1120),
            ("M1121", 1121),
            ("M1197", 1197),
            ("M1198", 1198),
        ]
    }

    summary = {
        "M1120_valid_both_methods": witness_results[0]["exact_methods"][
            "both_methods_pass"
        ],
        "M1119_valid_both_methods": witness_results[1]["exact_methods"][
            "both_methods_pass"
        ],
        "seed_M1118_valid_both_methods": seed_res["exact_methods"][
            "both_methods_pass"
        ],
        "embedded_sha256_M1120_matches": witness_results[0]["metadata_checks"][
            "embedded_sha256_matches_pod1_canonical"
        ],
        "embedded_sha256_M1119_matches": witness_results[1]["metadata_checks"][
            "embedded_sha256_matches_pod1_canonical"
        ],
        "shared_verifier_ok": shared.get("ok") if shared else None,
        "shared_verifier_passed": (
            shared.get("summary", {}).get("passed") if shared else None
        ),
        "M1120_beats_certified_baseline": comparisons["M1120"]["beats_baseline"],
        "M1119_beats_certified_baseline": comparisons["M1119"]["beats_baseline"],
        "seed_M1118_beats_certified_baseline": comparisons["seed_M1118"][
            "beats_baseline"
        ],
        "M1120_label": comparisons["M1120"]["d6"]["label"],
        "M1119_label": comparisons["M1119"]["d6"]["label"],
        "d6_certified_baseline_threshold_M": D6_THRESHOLD_M,
        "d6_floor_B_pow_6": d6_threshold["floor_B_pow_6"],
        "d6_threshold_certified": d6_threshold["threshold_certified"],
        "M1120_is_new_intermediate_integer_record": comparisons["M1120"]["d6"][
            "is_new_intermediate_integer_record"
        ],
        "M1120_is_baseline_improvement": comparisons["M1120"]["d6"][
            "is_baseline_improvement"
        ],
        "M1120_maximal_independent_set": witness_results[0]["structural_census"][
            "maximal_independent_set"
        ],
        "M1119_maximal_independent_set": witness_results[1]["structural_census"][
            "maximal_independent_set"
        ],
        "seed_M1118_maximal_independent_set": seed_res["structural_census"][
            "maximal_independent_set"
        ],
        "M1120_vs_M1119_intersection_size": intersections["M1120_vs_M1119"][
            "intersection_size"
        ],
        "M1120_vs_seed_intersection_size": intersections[
            "M1120_vs_seed_M1118"
        ]["intersection_size"],
        "M1119_vs_seed_intersection_size": intersections[
            "M1119_vs_seed_M1118"
        ]["intersection_size"],
        "triple_intersection_size": intersections["triple"][
            "triple_intersection_size"
        ],
        "M1120_sorted_coords_sha256": witness_results[0]["canonical_hashes"][
            "sorted_coords_text_sha256"
        ],
        "M1119_sorted_coords_sha256": witness_results[1]["canonical_hashes"][
            "sorted_coords_text_sha256"
        ],
        "seed_sorted_coords_sha256": seed_res["canonical_hashes"][
            "sorted_coords_text_sha256"
        ],
    }

    result = {
        "audit_id": "lq-p3-w01-round2-d6-audit-v1",
        "agent": "lq-p3-w01",
        "pod": "pod3_d6_support",
        "round": 2,
        "tree": "tree-cf3b9aaf4be9b9c1",
        "tasks": "lq-pod3,lq-reallocate / task-31",
        "scope": (
            "Exact audit of common/base d6 M=1120 and M=1119 witnesses by two "
            "independent exact methods + shared verifier; structural census "
            "and intersections with seed M=1118; pure-integer threshold "
            "comparison and d6 threshold M>=1198 verification."
        ),
        "baseline": {
            "fraction": f"{BASELINE_NUM}/{BASELINE_DEN}",
            "decimal": BASELINE_DECIMAL,
            "exact_rule": "M > B^d iff M*10^(16d) > 32588407547461085^d (pure integer)",
        },
        "d6_threshold_check": d6_threshold,
        "witnesses": witness_results,
        "seed_d6_M1118": seed_res,
        "set_intersections": intersections,
        "threshold_comparisons": comparisons,
        "shared_verifier": shared,
        "summary": summary,
    }
    return result


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------
def selftest() -> dict:
    checks = []

    def chk(name, cond, detail=""):
        checks.append({"name": name, "passed": bool(cond), "detail": str(detail)})
        if not cond:
            raise AssertionError(f"SELFTEST FAILED: {name}: {detail}")

    # parser
    parsed = parse_seed_text("# c\n\n0 1\n2 3\n", 2)
    chk("parser_points", parsed["points"] == [(0, 1), (2, 3)], parsed["points"])
    chk("parser_comment_blank", len(parsed["comment_lines_ignored"]) == 1 and parsed["blank_lines_ignored"] == 1)
    bad = False
    try:
        parse_seed_text("1 2 3\n", 2)
    except ValueError:
        bad = True
    chk("parser_bad_arity_rejected", bad)

    # hashing formulas
    p1 = [(1, 2), (3, 4)]
    expected_pod1 = hashlib.sha256(
        b"d=2;M=2;"
        + struct.pack("<q", 1)
        + struct.pack("<q", 2)
        + struct.pack("<q", 3)
        + struct.pack("<q", 4)
    ).hexdigest()
    chk("pod1_hash_formula", pod1_canonical_sha256(p1, 2) == expected_pod1)
    chk(
        "sorted_text_hash_formula",
        sorted_text_sha256(p1) == hashlib.sha256(b"1 2\n3 4\n").hexdigest(),
    )
    chk("ordered_text_hash_differs", sorted_text_sha256(p1) != parsed_order_text_sha256(list(reversed(p1))))

    # valid fixtures: both exact methods accept, naive is same as method B
    valid_fixtures = {
        "d2_basic": (2, [(0, 0), (2, 0), (0, 2)]),
        "d2_wrap_safe": (2, [(6, 0), (1, 0)]),
        "d2_same_first_second_safe": (2, [(2, 0), (2, 2)]),
        "d1_max_C7": (1, [(0,), (2,), (4,)]),
        "d3_like": (3, [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2)]),
    }
    for name, (d, pts) in valid_fixtures.items():
        ma = verify_method_a_center_bitset(pts, d)
        mb = verify_method_b_direct_pairwise(pts, d)
        chk(f"{name}_A_pass", ma["passed"], ma)
        chk(f"{name}_B_pass", mb["passed"], mb)
        chk(f"{name}_B_min_dist_ge_2", mb["min_cyclic_linf_distance"] >= 2, mb["min_cyclic_linf_distance"])

    # invalid fixtures: both exact methods reject
    invalid_fixtures = {
        "adjacent": (2, [(0, 0), (1, 0)]),
        "wrap_conflict": (2, [(6, 0), (0, 0)]),
        "adjacent_wrap_all": (2, [(6, 2), (0, 3)]),
        "duplicate": (2, [(2, 2), (2, 2)]),
        "d1_adjacent": (1, [(0,), (1,)]),
    }
    for name, (d, pts) in invalid_fixtures.items():
        ma = verify_method_a_center_bitset(pts, d)
        mb = verify_method_b_direct_pairwise(pts, d)
        chk(f"{name}_A_reject", not ma["passed"], ma)
        chk(f"{name}_B_reject", not mb["passed"], mb)

    # census invariants on tiny fixtures
    for d, pts in [
        (2, [(0, 0), (2, 0), (0, 2)]),
        (2, [(6, 0), (1, 0)]),
    ]:
        c = census_for_set(pts, d)
        M = len(pts)
        nbh = 3**d
        chk(
            f"census_d{d}_M{M}_sum_counts",
            c["coverage_sum_check"]["sum_of_histogram_counts_equals_7^d"]
            and c["coverage_sum_check"]["sum_k_times_count_equals_M_times_3^d"],
            c["coverage_sum_check"],
        )
        chk(
            f"census_d{d}_M{M}_private_invariant",
            c["private_neighbor_histogram"][
                "invariant_sum_p_equals_unique_vertices_minus_M"
            ],
            c["private_neighbor_histogram"],
        )
        chk(
            f"census_d{d}_M{M}_center_cov",
            c["private_neighbor_histogram"]["center_coverage_all_one"],
        )
        chk(
            f"census_d{d}_M{M}_1d_sums",
            c["one_dimensional_layer_histograms"]["all_axis_sums_equal_M"]
            and c["one_dimensional_layer_histograms"]["total_layers"] == d * 7,
        )
        chk(
            f"census_d{d}_M{M}_2d_marginals",
            c["two_dimensional_layer_histograms"][
                "all_marginals_consistent_with_1d"
            ]
            and c["two_dimensional_layer_histograms"]["pair_count"]
            == d * (d - 1) // 2,
        )
        chk(
            f"census_d{d}_M{M}_blocked_complement",
            c["blocked_open_neighbors_per_codeword_histogram"]["sum"]
            + c["private_neighbor_histogram"]["sum"]
            == M * (nbh - 1),
        )
        # every pair max-distance 2 in valid fixture d2 -> overlap sum = 2*pairs
        chk(
            f"census_d{d}_M{M}_overlap_even",
            c["overlapping_closed_box_codewords_per_codeword_histogram"][
                "sum_equals_twice_pairs_at_chebyshev_distance_2"
            ],
        )

    # intersection relation
    rel = intersection_relation(
        "A", [(0, 0), (1, 1)], "B", [(1, 1), (2, 2)]
    )
    chk(
        "intersection_basic",
        rel["intersection_size"] == 1
        and rel["only_a_size"] == 1
        and rel["only_b_size"] == 1
        and rel["union_size"] == 3
        and rel["jaccard_exact"] == "1/3",
        rel,
    )
    tr = triple_intersection_info(
        [("A", [(0, 0), (1, 1)]), ("B", [(1, 1), (2, 2)]), ("C", [(1, 1), (3, 3)])]
    )
    chk("triple_basic", tr["triple_intersection_size"] == 1 and tr["union_all_size"] == 4, tr)

    # threshold module checks through imported functions
    d6 = verify_d6_threshold()
    chk("d6_threshold_certified", d6["threshold_certified"], d6["floor_B_pow_6"])
    chk("d6_1198_beats", beats_baseline(1198, 6))
    chk("d6_1197_fails", not beats_baseline(1197, 6))
    chk("d6_1120_fails", not beats_baseline(1120, 6))
    chk("d6_min_M", baseline_min_M(6) == 1198)
    chk("threshold_relation_d6_1198", relation(1198, 6)["d6"]["is_baseline_improvement"])
    chk(
        "threshold_relation_d6_1121",
        relation(1121, 6)["d6"]["is_new_intermediate_integer_record"]
        and not relation(1121, 6)["d6"]["is_baseline_improvement"],
    )
    chk("root_display_1198", decimal_root_str(1198, 6, 80).startswith("3.2589382857393588384983"))

    # optional on-disk witness hash assertions (no heavy audit)
    if COMMON_BASE.is_dir():
        for spec in WITNESS_SPECS:
            if spec["file"].is_file():
                chk(
                    f"disk_sha_{spec['name']}",
                    sha256_file(spec["file"]) == spec["expected_sha256"],
                    sha256_file(spec["file"]),
                )

    return {
        "selftest_id": "lq-p3-w01-round2-audit-selftest-v1",
        "all_passed": True,
        "passed": len(checks),
        "failed": 0,
        "checks": checks,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(HERE / "round2_audit.json"))
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--skip-shared-verifier", action="store_true")
    args = ap.parse_args(argv)

    if args.selftest:
        res = selftest()
        text = json.dumps(res, indent=2, sort_keys=True)
        if args.out:
            Path(args.out).write_text(text + "\n", encoding="utf-8")
        if not args.quiet:
            print(text)
        return 0

    res = full_audit(Path(args.out) if args.out else None, run_shared=not args.skip_shared_verifier)
    text = json.dumps(res, indent=2, sort_keys=True)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    if not args.quiet:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
