#!/usr/bin/env python3
"""Standalone exact zero-conflict verifier for C7^{boxtimes d} coordinate witnesses.

Usage: python3 -B -W error verify_exact.py FILE [FILE ...]

The verifier does not import any solver or search code.  It checks coordinate
range, duplicate/unique counts, and counts every conflicting unordered pair by
exact Python big-integer bit masks over the witness indices.
"""
import hashlib
import json
import math
import sys


def parse_file(path, d):
    coords = []
    bad_lines = 0
    with open(path) as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != d:
                bad_lines += 1
                continue
            try:
                row = tuple(int(x) for x in parts)
            except ValueError:
                bad_lines += 1
                continue
            coords.append(row)
    return coords, bad_lines


def verify(path, d=7):
    with open(path, "rb") as f:
        digest = hashlib.sha256(f.read()).hexdigest()
    coords, bad_lines = parse_file(path, d)
    n_parsed = len(coords)
    unique = set(coords)
    n_unique = len(unique)
    duplicates = n_parsed - n_unique
    out_of_range = sum(1 for row in coords for x in row if x < 0 or x >= 7)
    # Use one representative per unique point for the conflict mask count.
    # Duplicate pairs are reported separately and also counted if present.
    rows = list(unique)
    m = len(rows)
    masks = [[0] * 7 for _ in range(d)]
    for idx, row in enumerate(rows):
        bit = 1 << idx
        for j, val in enumerate(row):
            masks[j][val] |= bit
    all_bits = (1 << m) - 1
    directed_conflicts = 0
    for idx, row in enumerate(rows):
        mask = all_bits
        for j, val in enumerate(row):
            mask &= (
                masks[j][(val - 1) % 7]
                | masks[j][val]
                | masks[j][(val + 1) % 7]
            )
        mask &= ~(1 << idx)
        directed_conflicts += mask.bit_count()
    unique_conflict_pairs = directed_conflicts // 2
    # If duplicates exist, equal-coordinate entries are conflicting pairs too.
    duplicate_conflict_pairs = 0
    if duplicates:
        counts = {}
        for row in coords:
            counts[row] = counts.get(row, 0) + 1
        duplicate_conflict_pairs = sum(c * (c - 1) // 2 for c in counts.values())
    total_conflict_pairs = unique_conflict_pairs + duplicate_conflict_pairs
    valid_shape = (
        bad_lines == 0
        and out_of_range == 0
        and duplicates == 0
        and n_parsed > 0
        and len(rows[0]) == d
    )
    rate = math.exp(math.log(n_unique) / d) if n_unique > 0 else 0.0
    return {
        "file": path,
        "sha256": digest,
        "dimension": d,
        "parsed_lines": n_parsed,
        "unique_count": n_unique,
        "M": n_unique,
        "duplicates": duplicates,
        "out_of_range_values": out_of_range,
        "malformed_lines": bad_lines,
        "conflicting_pairs": total_conflict_pairs,
        "conflict_count": total_conflict_pairs,
        "rate_M_pow_1_over_d": rate,
        "pass_zero_conflict": bool(valid_shape and total_conflict_pairs == 0),
    }


def main(paths):
    results = [verify(p, 7) for p in paths]
    print(json.dumps({"d": 7, "results": results}, indent=2))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: verify_exact.py FILE [FILE ...]")
    main(sys.argv[1:])
