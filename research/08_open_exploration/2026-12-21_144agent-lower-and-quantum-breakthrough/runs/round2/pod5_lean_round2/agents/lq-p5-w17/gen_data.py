#!/usr/bin/env python3
"""Generate the Lean literal for the d=4 M=108 seed witness and
independently verify it (exact integer cyclic-distance check).

Run from the agent directory with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gen_data.py
"""
import hashlib
from pathlib import Path

SEED = Path(__file__).resolve().parents[5] / "seeds" / "d4_M108.txt"
OUT = Path(__file__).resolve().parent


def cyc(n, a, b):
    d = (a + n - b) % n
    return min(d, n - d)


def main():
    raw_bytes = SEED.read_bytes()
    print("seed sha256:", hashlib.sha256(raw_bytes).hexdigest())
    rows = []
    for line in raw_bytes.decode("utf-8").splitlines():
        s = line.strip()
        if not s:
            continue
        pts = [int(x) for x in s.split()]
        assert len(pts) == 4 and all(0 <= x < 7 for x in pts), pts
        rows.append(pts)
    print("rows:", len(rows))
    assert len(rows) == 108
    assert len({tuple(r) for r in rows}) == 108, "duplicate point"
    conflicts = 0
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            bad = all(cyc(7, rows[i][k], rows[j][k]) < 2 for k in range(4))
            if bad:
                conflicts += 1
                print("CONFLICT", i, j, rows[i], rows[j])
    print("pairs:", len(rows) * (len(rows) - 1) // 2, "conflicts:", conflicts)
    assert conflicts == 0
    lines = []
    for r in rows:
        lines.append("  [" + ", ".join(str(x) for x in r) + "]")
    literal = "[\n" + ",\n".join(lines) + "\n]"
    (OUT / "d4_literal.txt").write_text(literal + "\n", encoding="utf-8")
    print("wrote d4_literal.txt")


if __name__ == "__main__":
    main()
