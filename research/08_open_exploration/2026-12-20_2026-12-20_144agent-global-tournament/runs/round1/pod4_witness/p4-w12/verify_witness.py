#!/usr/bin/env python3
"""Standalone exact verifier for p4-w12 witness coordinate files.

This file does NOT import script.py or any external project code.
It parses each witnesses/*.txt file, checks range/duplicates, and counts
conflicting pairs by two independent exact methods:
  (1) Python big-int coordinate bitmasks (per-position bits);
  (2) vectorized pairwise coordinate differences (numpy, integer arithmetic).
A pair {u,v} conflicts iff for every coordinate j,
    (u_j - v_j) mod 7 in {0,1,6}.
Zero conflicting pairs is exactly independence in C_7^{boxtimes d}.

Run: python3 -B -W error verify_witness.py
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_file(path, d):
    rows = []
    bad = 0
    duplicates = 0
    seen = set()
    with open(path, "r") as fh:
        lines = fh.readlines()
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.replace(",", " ").split()
        try:
            vals = [int(x) for x in toks]
        except ValueError:
            bad += 1
            continue
        if len(vals) != d or any(v < 0 or v > 6 for v in vals):
            bad += 1
            continue
        t = tuple(vals)
        if t in seen:
            duplicates += 1
        seen.add(t)
        rows.append(vals)
    return np.array(rows, dtype=np.int64), len(rows), len(seen), duplicates, bad


def conflicts_bitmask(coords, d):
    M = len(coords)
    masks = [[0] * 7 for _ in range(d)]
    for i in range(M):
        bit = 1 << i
        row = coords[i]
        for j in range(d):
            masks[j][int(row[j])] |= bit
    ordered = 0
    for i in range(M):
        row = coords[i]
        m = (1 << M) - 1
        for j in range(d):
            a = int(row[j])
            m &= masks[j][(a - 1) % 7] | masks[j][a] | masks[j][(a + 1) % 7]
        m &= ~(1 << i)
        ordered += m.bit_count()
    assert ordered % 2 == 0
    return ordered // 2


def conflicts_pairwise(coords, d):
    M = len(coords)
    A = coords.astype(np.int16)
    total = 0
    for i in range(M):
        if i + 1 >= M:
            break
        diff = (A[i + 1:] - A[i]) % 7
        # conflicting iff every coordinate diff in {0,1,6}
        mask = np.all((diff <= 1) | (diff >= 6), axis=1)
        total += int(mask.sum())
    return total


def main():
    out = {"agent": "p4-w12", "verifier": "verify_witness.py (standalone)", "status": "computer-assisted (exact arithmetic)", "files": {}}
    specs = [(4, "flat_d4_M103.txt"), (5, "flat_d5_M314.txt"), (6, "flat_d6_M942.txt"), (7, "flat_d7_M2746.txt")]
    all_ok = True
    for d, fn in specs:
        path = BASE / "witnesses" / fn
        coords, parsed, unique, dup, bad = parse_file(path, d)
        c1 = conflicts_bitmask(coords, d)
        c2 = conflicts_pairwise(coords, d)
        M = len(coords)
        ok = (parsed == unique == M and dup == 0 and bad == 0 and c1 == c2 == 0)
        all_ok = all_ok and ok
        out["files"][fn] = {
            "d": d,
            "sha256": sha256_file(path),
            "parsed_rows": parsed,
            "unique_rows": unique,
            "duplicate_rows": dup,
            "out_of_range_or_malformed": bad,
            "M": M,
            "rate_M_pow_1_over_d": float(M ** (1.0 / d)),
            "conflicting_pairs_bitmask": int(c1),
            "conflicting_pairs_pairwise": int(c2),
            "pass": bool(ok),
        }
    out["all_pass"] = bool(all_ok)
    print(json.dumps(out, indent=1, sort_keys=True))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
