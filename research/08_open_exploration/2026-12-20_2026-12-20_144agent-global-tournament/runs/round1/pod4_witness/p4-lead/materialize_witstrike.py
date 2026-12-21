#!/usr/bin/env python3
"""Decode integer-encoded WIT_STRIKE witnesses as base-7 vectors (big-endian: last coord = least significant)."""
from pathlib import Path
HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
for src, dst, d in [("d7_WIT_STRIKE3_3670.txt", "d7_WIT_STRIKE3_3670_coords.txt", 7),
                    ("d8_WIT_STRIKE3_12111.txt", "d8_WIT_STRIKE3_12111_coords.txt", 8)]:
    ids = [int(x) for x in (DATA / src).read_text().split()]
    assert min(ids) >= 0 and max(ids) < 7 ** d
    rows = []
    for t in ids:
        v = [0] * d
        for k in range(d - 1, -1, -1):
            v[k] = t % 7
            t //= 7
        rows.append(" ".join(map(str, v)))
    (DATA / dst).write_text("# decoded big-endian base-7 from " + src + "\n" + "\n".join(rows) + "\n")
    print(src, "->", dst, "lines", len(rows))
