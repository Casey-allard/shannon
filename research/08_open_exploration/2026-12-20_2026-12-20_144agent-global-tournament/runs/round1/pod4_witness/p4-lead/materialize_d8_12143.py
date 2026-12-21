#!/usr/bin/env python3
"""Materialize the Stage-21 C1 d=8 record (M=12143) as explicit Z_7^8 coordinates.

Read-only inputs (never modified):
  ShannonC7/TandonDataLower.lean                        (baseR5 tries tB5,tPH5,tXV5,tX05,tXH5,tPV5)
  research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json
Output: ../data/d8_stage21_12143.txt (rewritten identically on every run)
"""
from __future__ import annotations
import json, re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[6]   # .../shannon
assert (ROOT / "ShannonC7" / "TandonDataLower.lean").is_file(), ROOT
LEAN = ROOT / "ShannonC7" / "TandonDataLower.lean"
CAT = ROOT / "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"
OUT = HERE.parent / "data" / "d8_stage21_12143.txt"


def parse_trie7_lean(path: Path, name: str):
    txt = path.read_text(encoding="utf-8")
    m = re.search(rf"def\s+{re.escape(name)}\s*:\s*Trie7\s+5\s*:=\s*", txt)
    if not m:
        raise ValueError(name)
    toks = re.findall(r"\.n|\.l|\.e|\(|\)", txt[m.end():])
    idx = 0

    def parse_node(depth):
        nonlocal idx
        tok = toks[idx]
        if tok == "(":
            idx += 1
            r = parse_node(depth)
            assert toks[idx] == ")"
            idx += 1
            return r
        if tok == ".e":
            idx += 1
            return []
        if tok == ".l":
            idx += 1
            return [()]
        if tok == ".n":
            idx += 1
            out = []
            for d in range(7):
                for t in parse_node(depth - 1):
                    out.append((d,) + t)
            return out
        raise ValueError(tok)

    return parse_node(5)


def main():
    tB5 = sorted(parse_trie7_lean(LEAN, "tB5"))
    tPH5 = sorted(parse_trie7_lean(LEAN, "tPH5"))
    tXV5 = sorted(parse_trie7_lean(LEAN, "tXV5"))
    tX05 = sorted(parse_trie7_lean(LEAN, "tX05"))
    tXH5 = sorted(parse_trie7_lean(LEAN, "tXH5"))
    tPV5 = sorted(parse_trie7_lean(LEAN, "tPV5"))
    fib = {0: tB5, 1: tPH5, 2: sorted(set(tXV5) | set(tX05)), 3: tXH5, 4: tPV5}
    print("base fiber counts:", [len(fib[h]) for h in range(5)], "total", sum(len(fib[h]) for h in range(5)))
    d = json.loads(CAT.read_text(encoding="utf-8"))
    pts = [(int(h), tuple(int(x) for x in v)) for h, v in d["vertices"]]
    lifted = []
    for h, u in pts:
        for v in fib[(2 * h) % 5]:
            lifted.append(tuple(u) + tuple(v))
    print("catalyst vertices:", len(pts), "lifted:", len(lifted), "unique:", len(set(lifted)))
    assert len(lifted) == 12143 and len(set(lifted)) == 12143
    OUT.write_text(
        "# Materialized from Stage21C1 record: 70-vertex C5 x C7^3 catalyst lifted via tau(h)=2h mod 5\n"
        "# against baseR5 fibers parsed from ShannonC7/TandonDataLower.lean; see materialize_d8_12143.py\n"
        + "\n".join(" ".join(map(str, v)) for v in lifted) + "\n",
        encoding="utf-8",
    )
    print("wrote", OUT)


if __name__ == "__main__":
    main()
