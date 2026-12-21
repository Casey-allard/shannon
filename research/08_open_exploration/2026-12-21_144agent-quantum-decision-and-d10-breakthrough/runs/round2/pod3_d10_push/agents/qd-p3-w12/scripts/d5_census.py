#!/usr/bin/env python3
"""Exact private-neighbour census for a d=5 M=367 code in Z_7^5.

Two independent exact methods:
  (A) separable integer 3^5 cyclic box sum of the indicator 1_I -> f(q)
  (B) direct enumeration of N(q)=q+{-1,0,1}^5 for every q with f(q)==1
      against the Python set of code points.
Reports t = #{q not in I : f(q)=1}, distinct centres, centre multiplicities,
coverage histogram, independence conflict count.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

D = 5
Q = 7
N = Q ** D
W = np.array([Q ** (D - 1 - k) for k in range(D)], dtype=np.int64)
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)


def flat_of(pts):
    return (np.asarray(pts, dtype=np.int64) * W).sum(axis=1)


def load_points(path):
    with open(path) as f:
        d = json.load(f)
    if isinstance(d, dict):
        return d.get("best_points") or d.get("points")
    return d


def census(points):
    pts = np.asarray(points, dtype=np.int64)
    assert pts.ndim == 2 and pts.shape[1] == D
    assert pts.min() >= 0 and pts.max() < Q
    flat = flat_of(pts)
    assert len(set(flat.tolist())) == len(flat), "duplicate points"
    # independence via direct pairwise
    conf = 0
    for i in range(len(pts)):
        dd = np.abs(pts[i + 1:] - pts[i])
        dd = np.minimum(dd, Q - dd)
        conf += int((dd.max(axis=1) <= 1).sum())
    assert conf == 0, f"code not independent: {conf} conflicts"
    # method A: integer box sum
    ind = np.zeros(N, dtype=np.int32)
    ind[flat] = 1
    arr = ind.reshape((Q,) * D)
    for j in range(D):
        arr = np.roll(arr, 1, axis=j) + arr + np.roll(arr, -1, axis=j)
    f = arr.reshape(-1)
    Sb = np.zeros(N, dtype=bool)
    Sb[flat] = True
    assert f.min() >= 1, "non-maximal code (uncovered cell)"
    priv = (f == 1) & (~Sb)
    q = np.flatnonzero(priv)
    t = int(len(q))
    # method B: direct unique blocker recovery
    pairs = []
    for qq in q.tolist():
        c = np.array(np.unravel_index(qq, (Q,) * D), dtype=np.int64)
        nbr = ((c[None, :] + OFFS) % Q * W).sum(axis=1)
        sel = flat[np.isin(flat, nbr)] if False else np.intersect1d(flat, nbr)
        assert len(sel) == 1, (qq, len(sel))
        pairs.append((int(sel[0]), int(qq)))
    centres = sorted(set(r for r, qq in pairs))
    mult = Counter(r for r, qq in pairs)
    hist = np.bincount(f, minlength=int(f.max()) + 1)
    res = {
        "M": int(len(pts)),
        "independent_conflicts": conf,
        "t": t,
        "distinct_centres": len(centres),
        "centre_multiplicity": {str(int(r)): int(c) for r, c in sorted(mult.items(), key=lambda kv: -kv[1])},
        "multiplicity_histogram": {str(int(k)): int(v) for k, v in sorted(Counter(mult.values()).items())},
        "coverage_histogram": {str(int(k)): int(v) for k, v in enumerate(hist) if v},
        "min_coverage": int(f.min()),
        "max_coverage": int(f.max()),
        "sum_f_squared": int((f.astype(np.int64) ** 2).sum()),
        "private_pairs": [[r, qq] for r, qq in pairs],
        "points_flat_sha256": hashlib.sha256(",".join(map(str, sorted(flat.tolist()))).encode()).hexdigest(),
        "points": pts.tolist(),
    }
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--points-json", required=True)
    ap.add_argument("--out", default="")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    pts = load_points(a.points_json)
    r = census(pts)
    out = {k: v for k, v in r.items() if k != "points"}
    out["source_json"] = a.points_json
    out["tag"] = a.tag
    print(json.dumps(out, indent=1))
    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        with open(a.out, "w") as f:
            json.dump(r, f, indent=1)


if __name__ == "__main__":
    main()
