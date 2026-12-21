#!/usr/bin/env python3
"""Independent check of Pod4 F7-linear rank-deficient witness sets (d5 M=343, d7 M=2401)."""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

POD = Path(__file__).resolve().parent
ROUND1 = POD.parent
P4 = ROUND1 / "pod4_witness"


def parse(p: Path, d: int) -> np.ndarray:
    rows = []
    with p.open(encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.replace(",", " ").split()
            if len(parts) == d:
                rows.append([int(x) % 7 for x in parts])
    return np.asarray(rows, dtype=np.int16)


def conflicts(arr: np.ndarray, d: int) -> int:
    M = len(arr)
    weights = 7 ** np.arange(d, dtype=np.int64)
    codes = arr.astype(np.int64) @ weights
    sc = np.sort(codes)
    offs = [t for t in itertools.product((0, 1, 6), repeat=d) if next((x for x in t if x != 0), 0) == 1]
    c = 0
    for s in offs:
        sh = (arr + np.asarray(s, dtype=np.int16)) % 7
        scd = sh.astype(np.int64) @ weights
        idx = np.clip(np.searchsorted(sc, scd), 0, M - 1)
        c += int(np.sum(sc[idx] == scd))
    return c


def rank_mod7(mat: np.ndarray) -> int:
    m = mat.astype(np.int64).copy() % 7
    rows, cols = m.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if m[i, c] % 7:
                piv = i
                break
        if piv is None:
            continue
        m[[r, piv]] = m[[piv, r]]
        inv = pow(int(m[r, c]), -1, 7)
        m[r] = (m[r] * inv) % 7
        for i in range(rows):
            if i != r and m[i, c] % 7:
                m[i] = (m[i] - m[i, c] * m[r]) % 7
        r += 1
        if r == rows:
            break
    return r


def main() -> int:
    out = {}
    for name, p, d, k in (
        ("d5_k3_343", P4 / "p4-w10/witnesses/d5_k3_343.txt", 5, 3),
        ("d7_k4_2401", P4 / "p4-w10/witnesses/d7_k4_2401.txt", 7, 4),
    ):
        arr = parse(p, d)
        M = len(arr)
        S = {tuple(x) for x in arr.tolist()}
        contains0 = (0,) * d in S
        sample = list(S)[:50]
        closed = all(tuple((np.asarray(a) + np.asarray(b)) % 7) in S for a in sample for b in sample) if contains0 else False
        r = rank_mod7(arr)
        conf = conflicts(arr, d)
        out[name] = {
            "file": str(p.relative_to(ROUND1)), "d": d, "M": M, "k": k,
            "unique": len(S), "contains_zero": contains0, "closed_first50": bool(closed),
            "rank_F7_of_set": r, "expected_k": k, "conflicts": conf,
            "pass": bool(len(S) == M == 7 ** k and contains0 and closed and r == k and conf == 0),
        }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
