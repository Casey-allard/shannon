#!/usr/bin/env python3
"""Standalone pure-stdlib exact zero-conflict verifier for p4-w17.

Usage: python3 -B -W error standalone_verify.py FILE [FILE ...]

Conflict relation on Z_7^d: distinct u,v conflict iff for every coordinate j,
(u_j - v_j) mod 7 is in {0,1,6}.  Uses only Python ints (M-bit coordinate
masks) and no code from any other directory or package.
"""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path


def parse_file(path):
    raw = Path(path).read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    pts = []
    noninteger_lines = 0
    for line in raw.decode("utf-8").splitlines():
        text = line.split("#", 1)[0].strip()
        if not text:
            continue
        toks = text.split()
        try:
            pts.append(tuple(int(t) for t in toks))
        except ValueError:
            noninteger_lines += 1
    return raw, sha, pts, noninteger_lines


def verify(path):
    raw, sha, pts, nonint = parse_file(path)
    M = len(pts)
    dims = sorted({len(p) for p in pts})
    d_ok = len(dims) == 1
    d = dims[0] if d_ok else None
    dim_errors = sum(1 for p in pts if len(p) != d) if d is not None else M
    out_of_range = sum(1 for p in pts for x in p if not (0 <= x < 7))
    unique_count = len(set(pts))
    duplicate_count = M - unique_count

    masks = [[0] * 7 for _ in range(d or 0)]
    for i, p in enumerate(pts):
        if d is None or len(p) != d:
            continue
        bit = 1 << i
        for j, x in enumerate(p):
            if 0 <= x < 7:
                masks[j][x] |= bit

    I_mask = (1 << M) - 1
    degs = [0] * M
    conflicts_twice = 0
    for i, p in enumerate(pts):
        if d is None or len(p) != d:
            continue
        m = I_mask
        valid = True
        for j, x in enumerate(p):
            if not (0 <= x < 7):
                valid = False
                break
            m &= masks[j][(x - 1) % 7] | masks[j][x] | masks[j][(x + 1) % 7]
        if not valid:
            m = 0
        m &= ~(1 << i)
        c = m.bit_count()
        degs[i] = c
        conflicts_twice += c
    conflicting_pairs = conflicts_twice // 2
    passed = bool(d_ok and dim_errors == 0 and out_of_range == 0
                  and duplicate_count == 0 and conflicting_pairs == 0
                  and conflicts_twice % 2 == 0 and M > 0)
    rate = (M ** (1.0 / d)) if (d and M > 0) else None
    return {
        "file": str(path),
        "sha256": sha,
        "bytes": len(raw),
        "dimensions": d,
        "dimensions_consistent": d_ok,
        "dim_errors": dim_errors,
        "M": M,
        "parsed_count": M,
        "unique_count": unique_count,
        "duplicate_count": duplicate_count,
        "out_of_range_count": out_of_range,
        "noninteger_lines": nonint,
        "conflicting_pairs": conflicting_pairs,
        "internal_degree_histogram": {str(k): int(v) for k, v in sorted(Counter(degs).items())},
        "max_internal_degree": max(degs) if degs else 0,
        "rate_M_pow_1_over_d": rate,
        "zero_conflict": bool(conflicting_pairs == 0),
        "pass": passed,
    }


def main(argv):
    if len(argv) < 2:
        print("usage: standalone_verify.py FILE [FILE ...]", file=sys.stderr)
        return 2
    out = {
        "agent": "p4-w17",
        "tool": "standalone_verify.py (pure stdlib, exact M-bit coordinate bitmasks)",
        "results": [verify(a) for a in argv[1:]],
    }
    out["all_pass"] = all(r["pass"] for r in out["results"])
    print(json.dumps(out, indent=2))
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
