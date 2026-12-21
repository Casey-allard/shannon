#!/usr/bin/env python3
"""Standalone exact verifier for d=6 coordinate witnesses (p4-w13).

No imports from outside this directory; uses stdlib + numpy only.  Exact
integer arithmetic: no floating point enters any independence decision.

Usage: python3 -B -W error verify_witness.py FILE [FILE ...]
Prints one JSON object mapping each file name to its verification result.
"""
from __future__ import annotations
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

D = 6
N = 7 ** D


def verify(path: Path):
    coords = []
    bad = []
    with open(path, "r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != D:
                bad.append({"line": lineno, "reason": "arity"})
                continue
            try:
                v = tuple(int(x) for x in parts)
            except ValueError:
                bad.append({"line": lineno, "reason": "noninteger"})
                continue
            coords.append((lineno, v))
    oor = [{"line": ln, "v": list(v)} for ln, v in coords if any(x < 0 or x >= 7 for x in v)]
    good = [(ln, v) for ln, v in coords if all(0 <= x < 7 for x in v)]
    seen = {}
    dups = []
    uniq = []
    for ln, v in good:
        if v in seen:
            dups.append({"line": ln, "first_line": seen[v]})
        else:
            seen[v] = ln
            uniq.append(v)
    M = len(uniq)
    # exact bitmask conflict count
    B = [[0] * 7 for _ in range(D)]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1
    directed = 0
    first_conf = []
    for i, u in enumerate(uniq):
        m = full
        for j in range(D):
            a = u[j]
            m &= B[j][(a - 1) % 7] | B[j][a] | B[j][(a + 1) % 7]
        m &= ~(1 << i)
        directed += m.bit_count()
        if m and len(first_conf) < 5:
            j = (m & -m).bit_length() - 1
            first_conf.append({"u": list(u), "v": list(uniq[j]),
                               "diff_mod7": [(uniq[j][k] - u[k]) % 7 for k in range(D)]})
    bitmask_conflicts = directed // 2
    # independent numpy pairwise cross-check in chunks
    pairwise = 0
    if M:
        arr = np.asarray(uniq, dtype=np.int16)
        for s in range(0, M, 128):
            chunk = arr[s:s + 128]
            diff = (chunk[:, None, :] - arr[None, :, :]) % 7
            cm = np.all((diff <= 1) | (diff >= 6), axis=2)
            for r in range(chunk.shape[0]):
                g = s + r
                if g + 1 < M:
                    pairwise += int(cm[r, g + 1:].sum())
    ok = (not bad and not oor and not dups and bitmask_conflicts == 0
          and pairwise == 0 and M > 0)
    return {
        "file": path.name,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "d": D,
        "parsed_lines": len(coords),
        "unique_vertices": M,
        "duplicates_count": len(dups),
        "out_of_range_count": len(oor),
        "wrong_arity_or_parse": bad[:5],
        "pairs_checked": M * (M - 1) // 2,
        "conflicting_pairs_bitmask_exact": bitmask_conflicts,
        "conflicting_pairs_numpy_pairwise": pairwise,
        "methods_agree": bitmask_conflicts == pairwise,
        "conflicts_first": first_conf,
        "M": M,
        "rate_M_pow_1_over_d": M ** (1.0 / D) if M else 0.0,
        "PASS_zero_conflicts_unique_in_range": bool(ok),
    }


def main(argv):
    here = Path(__file__).resolve().parent
    files = [Path(a) for a in argv[1:]] or [
        here / "seed_d6_1109.txt",
        here / "stage25_d6_1118_chiral_witness.txt",
        here / "stage25_d6_1118_cycle2_witness.txt",
        here / "witness_d6_best.txt",
    ]
    out = {}
    for p in files:
        if not p.is_absolute():
            p = here / p
        out[p.name] = verify(p)
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main(sys.argv)
