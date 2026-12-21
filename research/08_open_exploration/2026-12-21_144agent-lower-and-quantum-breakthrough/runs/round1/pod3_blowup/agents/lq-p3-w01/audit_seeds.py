#!/usr/bin/env python3
"""Seed audit for Pod 3 worker lq-p3-w01.

Parses the five read-only campaign seed files, verifies each independent set in
Z_7^d by TWO independent exact methods, hashes the raw files and the canonical
parsed coordinates, and compares every seed size against the pure-integer
baseline B = 32588407547461085 / 10^16 and (auxiliary) vartheta(C7).

Method 1 (bitmask / box packing in Z_7^d, exact):
    For a point x in Z_7^d mark the 2^d directed unit-cube cells
        x + {0,1}^d   (mod 7 each coordinate).
    Two closed boxes of this form intersect iff for every coordinate the two
    centers differ by -1, 0 or +1 mod 7, i.e. iff the two points are equal or
    adjacent in C7^{\\boxtimes d}.  Hence the boxes are pairwise disjoint iff the
    set is independent.  Cells are marked in chunked Python big-integer words
    (64-bit words keyed by cell>>6); the assembled full Python int must have
    bit_count == 2^d * M with no duplicate bit.

Method 2 (direct pairwise cyclic-coordinate loop, exact integer):
    For every unordered pair (x,y) whose first-coordinate cyclic distance is
    <= 1, explicitly compute the cyclic distance min(|x_i-y_i|, 7-|x_i-y_i|)
    for every coordinate.  A pair is a conflict iff all distances are <= 1.
    Pairs whose first-coordinate cyclic distance is >= 2 are independent by
    definition and are counted as auto-safe.  Every unordered pair is covered
    exactly once (same first-coordinate bucket, or adjacent cyclic buckets).

CLI:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      audit_seeds.py --selftest --out selftest_seed_audit.json
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      audit_seeds.py --out seed_audit.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

from exact_baseline import (
    BASELINE_DECIMAL,
    BASELINE_NUM,
    BASELINE_DEN,
    VARTHETA_FORMULA,
    baseline_floor_pow,
    baseline_lhs_rhs,
    baseline_min_M,
    baseline_relation,
    beats_baseline,
    decimal_root_str,
    vartheta_compare,
    vartheta_floor_pow,
)

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
DEFAULT_SEEDS_DIR = CAMPAIGN_ROOT / "seeds"

SEED_SPECS = [
    {"d": 4, "expected_M": 108, "filename": "d4_M108.txt", "sha256_prefix": "fe438f33338f2401"},
    {"d": 5, "expected_M": 367, "filename": "d5_M367.txt", "sha256_prefix": "d10f43a2b03eb020"},
    {"d": 6, "expected_M": 1118, "filename": "d6_M1118.txt", "sha256_prefix": "44dc88356a469f9d"},
    {"d": 7, "expected_M": 3686, "filename": "d7_M3686.txt", "sha256_prefix": "a03c223141d149a9"},
    {"d": 8, "expected_M": 12143, "filename": "d8_M12143.txt", "sha256_prefix": "79e5decb5fe82755"},
]

CANONICAL_ENCODING = (
    "sorted lexicographic list of integer d-tuples, one tuple per line "
    "'c0 c1 ... c(d-1)\\n' in ASCII, terminal newline included (d coordinates per line)"
)


# ---------------------------------------------------------------------------
# Parsing and hashing
# ---------------------------------------------------------------------------
def parse_seed_text(text: str, d: int) -> dict:
    """Parse seed text: ignore blank lines and lines starting with '#'."""
    points = []
    comment_lines = []
    blank_count = 0
    total_lines = 0
    for lineno, raw in enumerate(text.splitlines(), 1):
        total_lines += 1
        s = raw.strip()
        if not s:
            blank_count += 1
            continue
        if s.startswith("#"):
            comment_lines.append({"line": lineno, "text": s})
            continue
        toks = s.split()
        if len(toks) != d:
            raise ValueError(
                f"line {lineno}: expected {d} coordinates, got {len(toks)}: {raw!r}"
            )
        try:
            coords = tuple(int(t, 10) for t in toks)
        except ValueError as exc:
            raise ValueError(f"line {lineno}: non-integer coordinate in {raw!r}") from exc
        points.append(coords)
    return {
        "points": points,
        "total_lines": total_lines,
        "blank_lines_ignored": blank_count,
        "comment_lines_ignored": comment_lines,
    }


def canonical_bytes(points: list[tuple[int, ...]], sort: bool = True) -> bytes:
    pts = sorted(points) if sort else list(points)
    text = "\n".join(" ".join(str(c) for c in p) for p in pts) + "\n"
    return text.encode("ascii")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


# ---------------------------------------------------------------------------
# Method 1: exact bitmask / 2^d box packing
# ---------------------------------------------------------------------------
def verify_method1_box_bitmask(points: list[tuple[int, ...]], d: int) -> dict:
    """Mark x+{0,1}^d in Z_7^d using chunked big-integer bitmasks.

    Disjointness of these 2^d boxes is equivalent to zero conflicts in
    C7^{\\boxtimes d}.
    """
    words: dict[int, int] = {}
    cells_per_point = 1 << d
    pow7 = [7**i for i in range(d)]
    for idx, p in enumerate(points):
        codes = [0]
        for i in range(d):
            xi = p[i]
            step = pow7[i]
            xj = xi + 1
            if xj == 7:
                xj = 0
            nxt = []
            for c in codes:
                nxt.append(c + xi * step)
                nxt.append(c + xj * step)
            codes = nxt
        for code in codes:
            wi = code >> 6
            bit = 1 << (code & 63)
            old = words.get(wi, 0)
            if old & bit:
                # Locate the earlier point owning this cell for the kill record.
                owner = None
                for j in range(idx):
                    q = points[j]
                    cc = code
                    ok = True
                    for k in range(d):
                        dig = cc % 7
                        cc //= 7
                        if not (dig == q[k] or dig == (q[k] + 1) % 7):
                            ok = False
                            break
                    if ok:
                        owner = j
                        break
                return {
                    "passed": False,
                    "conflict": {
                        "cell_base7_index": code,
                        "marked_by_point_index": idx,
                        "marked_by_point": list(p),
                        "already_covered_by_point_index": owner,
                        "already_covered_by_point": (
                            list(points[owner]) if owner is not None else None
                        ),
                    },
                    "cells_marked_before_collision": sum(
                        w.bit_count() for w in words.values()
                    ),
                }
            words[wi] = old | bit

    expected = len(points) * cells_per_point
    marked = sum(w.bit_count() for w in words.values())

    # Assemble the full big integer bitmask (little-endian bytes -> Python int)
    # and independently re-count its set bits.
    nbits = 7**d
    buf = bytearray((nbits + 7) // 8)
    for wi, w in words.items():
        off = wi * 8
        for b in range(8):
            byte = (w >> (8 * b)) & 0xFF
            if byte:
                if off + b >= len(buf):
                    raise AssertionError("marked cell outside Z_7^d")
                buf[off + b] |= byte
    packed = int.from_bytes(buf, "little")
    packed_bits = packed.bit_count()
    ok = marked == expected and packed_bits == expected and len(words) > 0
    return {
        "passed": bool(ok),
        "method": "chunked big-integer bitmask packing of directed 2^d boxes x+{0,1}^d",
        "box_offsets": "{0,1}^d",
        "cells_per_point": cells_per_point,
        "expected_cells": expected,
        "cells_marked": marked,
        "distinct_64bit_words": len(words),
        "full_int_bit_count": packed_bits,
        "full_int_bit_length": packed.bit_length(),
        "cells_total_in_space": nbits,
        "collision_free": bool(ok),
    }


# ---------------------------------------------------------------------------
# Method 2: direct cyclic-coordinate pairwise loop
# ---------------------------------------------------------------------------
def _cyc_dist7(a: int, b: int) -> int:
    diff = a - b
    if diff < 0:
        diff = -diff
    return diff if diff <= 3 else 7 - diff


def verify_method2_direct_pairwise(points: list[tuple[int, ...]], d: int) -> dict:
    """Explicit pairwise cyclic-coordinate Chebyshev conflict loop.

    Iterates every unordered pair whose first-coordinate cyclic distance is
    <= 1; pairs with first-coordinate distance >= 2 are auto-safe.  This covers
    every unordered pair exactly once.
    """
    n = len(points)
    buckets: list[list[tuple[int, ...]]] = [[] for _ in range(7)]
    for p in points:
        buckets[p[0]].append(p)
    pairs_total = n * (n - 1) // 2
    pairs_same_first = 0
    pairs_adjacent_first = 0
    checked = 0

    def check_pair(pi, pj, group, i, j):
        # first-coordinate cyclic distance is known to be 0 or 1 here
        for c in range(1, d):
            diff = pi[c] - pj[c]
            if diff < 0:
                diff = -diff
            if diff > 3:
                diff = 7 - diff
            if diff >= 2:
                return None  # independent in this coordinate
        # all coordinates have cyclic distance <= 1 -> conflict
        return {
            "group": group,
            "i": i,
            "j": j,
            "point_i": list(pi),
            "point_j": list(pj),
            "cyclic_coord_dists": [0] + [_cyc_dist7(pi[c], pj[c]) for c in range(1, d)],
        }

    # same first-coordinate bucket pairs
    for g in range(7):
        A = buckets[g]
        m = len(A)
        pairs_same_first += m * (m - 1) // 2
        for i in range(m):
            pi = A[i]
            for j in range(i + 1, m):
                checked += 1
                bad = check_pair(pi, A[j], f"same_coord0={g}", i, j)
                if bad is not None:
                    return {
                        "passed": False,
                        "conflict": bad,
                        "pairs_total": pairs_total,
                        "pairs_checked_all_coords": checked,
                    }
    # adjacent cyclic buckets: (0,1),(1,2),...,(5,6),(6,0)
    for g in range(7):
        A = buckets[g]
        B = buckets[(g + 1) % 7]
        pairs_adjacent_first += len(A) * len(B)
        for i, pi in enumerate(A):
            for j, pj in enumerate(B):
                checked += 1
                bad = check_pair(pi, pj, f"adjacent_coord0={g},{(g + 1) % 7}", i, j)
                if bad is not None:
                    return {
                        "passed": False,
                        "conflict": bad,
                        "pairs_total": pairs_total,
                        "pairs_checked_all_coords": checked,
                    }

    auto_safe = pairs_total - pairs_same_first - pairs_adjacent_first
    ok = (
        checked == pairs_same_first + pairs_adjacent_first
        and pairs_same_first + pairs_adjacent_first + auto_safe == pairs_total
    )
    return {
        "passed": bool(ok),
        "method": "direct cyclic-coordinate pairwise Chebyshev loop",
        "pairs_total": pairs_total,
        "pairs_same_first_coord_bucket": pairs_same_first,
        "pairs_adjacent_first_coord_buckets": pairs_adjacent_first,
        "pairs_checked_all_coordinates": checked,
        "pairs_auto_safe_first_coord_cyclic_dist_ge_2": auto_safe,
        "conflicts_found": 0,
        "pair_partition_exhaustive": bool(ok),
    }


def naive_pairwise(points: list[tuple[int, ...]], d: int) -> dict:
    """Unoptimised full pair loop, used only in self-tests to cross-check."""
    conflicts = 0
    first = None
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            mx = 0
            for c in range(d):
                dd = _cyc_dist7(points[i][c], points[j][c])
                if dd > mx:
                    mx = dd
            if mx <= 1:
                conflicts += 1
                if first is None:
                    first = {"i": i, "j": j, "points": [list(points[i]), list(points[j])]}
    return {"conflicts_found": conflicts, "first_conflict": first}


# ---------------------------------------------------------------------------
# Full audit of one seed
# ---------------------------------------------------------------------------
def audit_one(spec: dict, seeds_dir: Path, aux_cache: dict | None = None) -> dict:
    d = spec["d"]
    expected_M = spec["expected_M"]
    path = Path(seeds_dir) / spec["filename"]
    raw = path.read_bytes()
    text = raw.decode("utf-8")
    parsed = parse_seed_text(text, d)
    points = parsed["points"]
    M = len(points)
    sha_file = sha256_bytes(raw)
    canon_sorted = canonical_bytes(points, sort=True)
    canon_order = canonical_bytes(points, sort=False)
    sha_canon_sorted = sha256_bytes(canon_sorted)
    sha_canon_order = sha256_bytes(canon_order)

    coord_values = [c for p in points for c in p]
    min_coord = min(coord_values)
    max_coord = max(coord_values)
    in_range = all(0 <= c <= 6 for c in coord_values)
    unique_points = set(points)
    distinct_count = len(unique_points)
    distinct = distinct_count == M

    # --- two independent exact verifications ---
    m1 = verify_method1_box_bitmask(points, d)
    m2 = verify_method2_direct_pairwise(points, d)
    # For extra safety on the smaller seeds, also cross-check the optimised
    # direct loop against the fully naive loop (d <= 6 keeps this cheap).
    naive = None
    if d <= 6:
        nv = naive_pairwise(points, d)
        naive = {
            "ran": True,
            "conflicts_found": nv["conflicts_found"],
            "first_conflict": nv["first_conflict"],
            "agrees_with_method2": nv["conflicts_found"] == m2.get("conflicts_found", 0),
        }
        if nv["conflicts_found"] != 0 or not naive["agrees_with_method2"]:
            raise AssertionError(f"naive cross-check failed for {spec['filename']}")

    # --- exact baseline relation ---
    brel = baseline_relation(M, d)
    min_M_b = baseline_min_M(d)
    assert min_M_b == baseline_floor_pow(d) + 1
    seed_baseline = {
        "beats_baseline": brel["beats_baseline"],
        "exact_inequality": brel["exact_inequality"],
        "lhs_M_times_10_pow_16d": brel["lhs"],
        "rhs_32588407547461085_pow_d": brel["rhs"],
        "margin_lhs_minus_rhs": brel["margin_lhs_minus_rhs"],
        "strict_inequality_M_times_10_pow_16d_leq_rhs": not brel["beats_baseline"],
        "floor_B_pow_d": brel["floor_B_pow_d"],
        "min_M_to_beat_baseline": min_M_b,
        "deficit_M_to_threshold": min_M_b - M,
        "root_80_display_M_pow_1_over_d": decimal_root_str(M, d, 80),
        "root_80_display_min_threshold_pow_1_over_d": decimal_root_str(min_M_b, d, 80),
    }

    # --- auxiliary vartheta relation ---
    if aux_cache is not None and d in aux_cache:
        vf = aux_cache[d]
    else:
        vf = vartheta_floor_pow(d)
        if aux_cache is not None:
            aux_cache[d] = vf
    vc = vartheta_compare(M, d)
    seed_vartheta = {
        "beats_vartheta": vc["beats_vartheta"],
        "relation": vc["relation"],
        "comparison": vc["comparison"],
        "bracket_bits": vc["bracket_bits"],
        "floor_vartheta_pow_d": vf["floor_vartheta_pow_d"],
        "min_M_to_beat_vartheta": vf["min_M_to_beat_vartheta"],
        "deficit_M_to_vartheta_threshold": vf["min_M_to_beat_vartheta"] - M,
        "note": "auxiliary certified algebraic interval check; NOT the baseline comparator",
    }

    return {
        "file": str(path),
        "fileName": spec["filename"],
        "d": d,
        "expected_M": expected_M,
        "parsed_M": M,
        "count_matches_expected": M == expected_M,
        "distinct": distinct,
        "distinct_count": distinct_count,
        "duplicate_count": M - distinct_count,
        "coordinate_min": min_coord,
        "coordinate_max": max_coord,
        "all_coordinates_in_0_to_6": in_range,
        "total_lines": parsed["total_lines"],
        "blank_lines_ignored": parsed["blank_lines_ignored"],
        "comment_lines_ignored": len(parsed["comment_lines_ignored"]),
        "comment_lines": parsed["comment_lines_ignored"],
        "sha256_file": sha_file,
        "expected_sha256_prefix_readme": spec["sha256_prefix"],
        "sha256_matches_readme_prefix": sha_file.startswith(spec["sha256_prefix"]),
        "canonical_coordinate_encoding": CANONICAL_ENCODING,
        "sha256_canonical_sorted_coords": sha_canon_sorted,
        "sha256_canonical_parsed_order_coords": sha_canon_order,
        "canonical_sorted_bytes_length": len(canon_sorted),
        "method1_box_bitmask": m1,
        "method2_direct_pairwise": m2,
        "naive_pairwise_cross_check": naive,
        "methods_agree_valid": bool(m1["passed"] and m2["passed"]),
        "seed_fully_valid": bool(
            m1["passed"]
            and m2["passed"]
            and distinct
            and in_range
            and M == expected_M
        ),
        "baseline": seed_baseline,
        "vartheta_aux": seed_vartheta,
    }


def full_audit(seeds_dir: Path) -> dict:
    aux_cache: dict[int, dict] = {}
    seeds = []
    for spec in SEED_SPECS:
        seeds.append(audit_one(spec, seeds_dir, aux_cache))
    all_valid = all(r["seed_fully_valid"] for r in seeds)
    all_below = all(not r["baseline"]["beats_baseline"] for r in seeds)
    all_hash_prefix = all(r["sha256_matches_readme_prefix"] for r in seeds)

    # Explicit headline threshold confirmations requested by the task.
    examples = {
        "d4_M108_seed_fails_baseline": baseline_relation(108, 4),
        "d4_M112_fails_baseline": baseline_relation(112, 4),
        "d4_M113_would_beat_baseline": baseline_relation(113, 4),
        "d5_M367_seed_fails_baseline": baseline_relation(367, 5),
        "d5_M368_would_beat_baseline": baseline_relation(368, 5),
        "d6_M1118_seed_fails_baseline": baseline_relation(1118, 6),
        "d6_M1198_would_beat_baseline": baseline_relation(1198, 6),
        "d7_M3686_seed_fails_baseline": baseline_relation(3686, 7),
        "d7_M3904_would_beat_baseline": baseline_relation(3904, 7),
        "d8_M12143_seed_fails_baseline": baseline_relation(12143, 8),
        "d8_M12721_would_beat_baseline": baseline_relation(12721, 8),
    }
    conclusion = (
        "All five seeds are valid zero-conflict independent sets and satisfy "
        "M*10^(16d) <= 32588407547461085^d, so none beats B^(1/d). "
        "The first integer sizes that would beat the baseline are d=4 M=113 "
        "(B^4=112..., 113 beats) and d=5 M=368 (B^5=367..., 368 beats)."
    )
    return {
        "audit_id": "lq-p3-w01-seed-audit-v1",
        "agent": "lq-p3-w01",
        "pod": "pod3_blowup",
        "tree": "tree-cf3b9aaf4be9b9c1",
        "tasks": "lq-pod3 / task-24",
        "status": "computer-assisted (exact arithmetic)",
        "baseline": {
            "fraction": f"{BASELINE_NUM}/{BASELINE_DEN}",
            "decimal": BASELINE_DECIMAL,
            "exact_test": "M > B^d iff M * 10^(16d) > 32588407547461085^d (pure integer)",
            "vartheta_formula": VARTHETA_FORMULA,
            "vartheta_note": "auxiliary certified algebraic interval check ONLY; baseline comparison is pure integer",
        },
        "seeds_dir": str(seeds_dir),
        "seeds": seeds,
        "summary": {
            "seed_count": len(seeds),
            "all_seeds_valid": bool(all_valid),
            "all_seeds_below_baseline": bool(all_below),
            "all_file_sha256_match_readme_prefix": bool(all_hash_prefix),
            "no_single_seed_beats_baseline": bool(all_below),
            "no_single_seed_beats_vartheta_aux": all(
                not r["vartheta_aux"]["beats_vartheta"] for r in seeds
            ),
            "dimensions": [r["d"] for r in seeds],
            "sizes": [r["parsed_M"] for r in seeds],
            "sha256_file": {r["fileName"]: r["sha256_file"] for r in seeds},
            "sha256_canonical_sorted_coords": {
                r["fileName"]: r["sha256_canonical_sorted_coords"] for r in seeds
            },
        },
        "threshold_examples": examples,
        "conclusion": conclusion,
    }


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------
def selftest(seeds_dir: Path | None = None) -> dict:
    checks = []

    def chk(name, cond, detail=""):
        checks.append({"name": name, "passed": bool(cond), "detail": str(detail)})
        if not cond:
            raise AssertionError(f"SELFTEST FAILED: {name}: {detail}")

    # --- parser tests ---
    parsed = parse_seed_text("# c1\n\n0 1 2\n 3 4 5  \n# c2\n", 3)
    chk("parser_points", parsed["points"] == [(0, 1, 2), (3, 4, 5)], parsed)
    chk("parser_comments", len(parsed["comment_lines_ignored"]) == 2)
    chk("parser_blanks", parsed["blank_lines_ignored"] == 1)
    bad_arity = False
    try:
        parse_seed_text("1 2\n", 3)
    except ValueError:
        bad_arity = True
    chk("parser_wrong_arity_rejected", bad_arity)
    bad_int = False
    try:
        parse_seed_text("1 x 3\n", 3)
    except ValueError:
        bad_int = True
    chk("parser_noninteger_rejected", bad_int)

    # --- valid fixtures (both methods must accept; naive must agree) ---
    valid_fixtures = {
        "d2_basic": (2, [(0, 0), (2, 0), (0, 2)]),
        "d2_wrap_safe": (2, [(6, 0), (1, 0)]),
        "d2_same_first_second_safe": (2, [(2, 0), (2, 2)]),
        "d1_max_C7": (1, [(0,), (2,), (4,)]),
        "d3_corners_like": (3, [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2)]),
    }
    for name, (d, pts) in valid_fixtures.items():
        m1 = verify_method1_box_bitmask(pts, d)
        m2 = verify_method2_direct_pairwise(pts, d)
        nv = naive_pairwise(pts, d)
        chk(f"{name}_method1_pass", m1["passed"], m1)
        chk(f"{name}_method2_pass", m2["passed"], m2)
        chk(f"{name}_naive_zero", nv["conflicts_found"] == 0, nv)

    # --- invalid fixtures (both methods must reject) ---
    invalid_fixtures = {
        "adjacent_direct": (2, [(0, 0), (1, 0)]),
        "wrap_conflict": (2, [(6, 0), (0, 0)]),
        "adjacent_buckets_conflict": (2, [(6, 2), (0, 3)]),
        "duplicate_point": (2, [(2, 2), (2, 2)]),
        "d1_adjacent": (1, [(0,), (1,)]),
        "d1_wrap_adjacent": (1, [(6,), (0,)]),
    }
    for name, (d, pts) in invalid_fixtures.items():
        m1 = verify_method1_box_bitmask(pts, d)
        m2 = verify_method2_direct_pairwise(pts, d)
        nv = naive_pairwise(pts, d)
        chk(f"{name}_method1_reject", not m1["passed"], m1)
        chk(f"{name}_method2_reject", not m2["passed"], m2)
        chk(f"{name}_naive_conflict", nv["conflicts_found"] > 0, nv)

    # --- baseline comparator tests ---
    chk("baseline_d4_108_fails", not beats_baseline(108, 4))
    chk("baseline_d4_113_beats", beats_baseline(113, 4))
    chk("baseline_d5_367_fails", not beats_baseline(367, 5))
    chk("baseline_d5_368_beats", beats_baseline(368, 5))
    chk("baseline_min_M_d4", baseline_min_M(4) == 113)
    chk("baseline_min_M_d5", baseline_min_M(5) == 368)
    for d, expected in {6: 1198, 7: 3904, 8: 12721}.items():
        chk(f"baseline_min_M_d{d}", baseline_min_M(d) == expected)
    lhs, rhs = baseline_lhs_rhs(108, 4)
    chk(
        "baseline_exact_lhs_rhs_d4_108",
        lhs == 108 * 10**64 and rhs == 32588407547461085**4 and lhs <= rhs,
        f"lhs={lhs} rhs={rhs}",
    )

    # --- auxiliary vartheta tests ---
    chk("vartheta_d4_121_fails", not vartheta_compare(121, 4)["beats_vartheta"])
    chk("vartheta_d4_122_beats", vartheta_compare(122, 4)["beats_vartheta"])
    chk("vartheta_d5_401_fails", not vartheta_compare(401, 5)["beats_vartheta"])
    chk("vartheta_d5_402_beats", vartheta_compare(402, 5)["beats_vartheta"])
    vf4 = vartheta_floor_pow(4)
    chk("vartheta_floor_d4", vf4["floor_vartheta_pow_d"] == 121, vf4)

    # --- if seeds are present, just verify file hashes match README prefixes ---
    if seeds_dir is not None and Path(seeds_dir).is_dir():
        for spec in SEED_SPECS:
            p = Path(seeds_dir) / spec["filename"]
            if p.is_file():
                h = hashlib.sha256(p.read_bytes()).hexdigest()
                chk(
                    f"seed_hash_prefix_{spec['filename']}",
                    h.startswith(spec["sha256_prefix"]),
                    h,
                )

    # --- display root sanity ---
    chk(
        "root_display_368_d5",
        decimal_root_str(368, 5, 80).startswith("3.259639438692658"),
        decimal_root_str(368, 5, 80)[:30],
    )

    return {
        "selftest_id": "lq-p3-w01-audit-seeds-selftest-v1",
        "all_passed": True,
        "passed": len(checks),
        "failed": 0,
        "checks": checks,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--seeds-dir", default=str(DEFAULT_SEEDS_DIR))
    ap.add_argument("--out", default=str(HERE / "seed_audit.json"))
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    if args.selftest:
        res = selftest(Path(args.seeds_dir))
        text = json.dumps(res, indent=2, sort_keys=True)
        if args.out:
            Path(args.out).write_text(text + "\n", encoding="utf-8")
        if not args.quiet:
            print(text)
        return 0

    res = full_audit(Path(args.seeds_dir))
    # Hard assertions: this audit is deterministic and should only exit 0 when
    # every seed passes both independent methods and every hash/count matches.
    assert res["summary"]["all_seeds_valid"], "a seed failed validation"
    assert res["summary"]["all_file_sha256_match_readme_prefix"], "seed hash mismatch"
    assert res["summary"]["all_seeds_below_baseline"], "a seed unexpectedly beats B"
    text = json.dumps(res, indent=2, sort_keys=True)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    if not args.quiet:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
