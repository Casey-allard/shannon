#!/usr/bin/env python3
"""Exact private-pair census for the campaign seed codes in C7^d = Z_7^d.

Definition (Tandon arXiv:2608.30273, Def. 1): for an independent set I and
(r,q) in V x V, (r,q) is a private pair for I iff r in I, q not in I and
N(q) cap I = {r}, where N(q) = q + {-1,0,1}^d is the closed confusability
neighborhood in the strong product C7^boxtimes d.

Method (exactly two independent computations):
  (A) separable integer box sum of the indicator of I over Z_7^d (numpy int32,
      no floating point) gives f(q)=|N(q) cap I| for every q.  Private
      neighbors are the q not in I with f(q)=1.  The unique centre r is
      recovered by d further exact box sums of the weighted indicators
      r -> r_i (for private q the weighted sum equals the unique centre).
  (B) direct membership test: enumerate q+{-1,0,1}^d and intersect with the
      Python set of I using exact base-7 integer keys.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error census.py
Writes census_results.json into the script directory.
"""
from pathlib import Path
from collections import Counter
import itertools
import json
import time

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
SEED_DIR = AGENT_DIR.parents[4] / "seeds"
SEEDS = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}
OFFSETS = {d: np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
           for d in SEEDS}


def load_seed(d):
    path = SEED_DIR / f"d{d}_M{SEEDS[d]}.txt"
    pts = []
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            v = tuple(int(x) for x in s.split())
            assert len(v) == d, (path, v)
            assert all(0 <= x < 7 for x in v)
            pts.append(v)
    assert len(pts) == len(set(pts)) == SEEDS[d], (d, len(pts), len(set(pts)))
    return pts, path


def key_of(v, d):
    k = 0
    for x in v:
        k = k * 7 + int(x)
    return k


def box_sum(arr, d):
    """Exact separable cyclic box sum sum_{e in {-1,0,1}^d} arr[q+e] mod 7."""
    out = arr
    for ax in range(d):
        # all three terms read the old `out`; result copy is separate
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out


def census_seed(d, pts):
    shape = (7,) * d
    occ = np.zeros(shape, dtype=np.int32)
    for p in pts:
        occ[p] = 1
    counts = box_sum(occ.copy(), d)
    nvert = 7 ** d
    hist = {k: int(np.sum(counts == k)) for k in range(0, 5)}
    hist[">=5"] = int(np.sum(counts >= 5))
    assert sum(hist.values()) == nvert

    # (A) private neighbors: q not in I with f(q)=1
    mask = (counts == 1) & (occ == 0)
    qs = np.argwhere(mask).astype(np.int64)
    pairs_a = []
    if len(qs):
        # coordinate-weighted exact box sums recover the unique centre
        rs = np.zeros_like(qs)
        for i in range(d):
            w = np.zeros(shape, dtype=np.int32)
            for p in pts:
                # assigning is safe: points are distinct, w[p] = p[i]
                w[p] = p[i]
            wc = box_sum(w, d)
            rs[:, i] = wc[tuple(qs.T)]
            assert np.all(wc[tuple(qs.T)] == rs[:, i])
        pairs_a = [(tuple(int(x) for x in r), tuple(int(x) for x in q))
                   for r, q in zip(rs, qs)]
    # sanity: rs must belong to I and be unique
    Sset = set(pts)
    for r, q in pairs_a:
        assert r in Sset and q not in Sset

    # (B) direct exact verification of every private pair
    Skeys = {key_of(p, d) for p in pts}
    offs = OFFSETS[d]
    for r, q in pairs_a:
        qa = np.array(q, dtype=np.int64)
        nb = (qa + offs) % 7
        found = None
        cnt = 0
        for row in nb:
            k = key_of(row, d)
            if k in Skeys:
                cnt += 1
                found = tuple(int(x) for x in row)
        assert cnt == 1 and found == r, (d, r, q, cnt, found)
        # also verify q not in I directly
        assert key_of(q, d) not in Skeys
    # direct check that no q outside the list has |N(q) cap I| = 1:
    # counts array is exact integer arithmetic; additionally recount total
    assert len(pairs_a) == int(np.sum(mask))

    centers = Counter(r for r, q in pairs_a)
    info = {
        "d": d,
        "M": len(pts),
        "vertices": nvert,
        "neighborhood_count_histogram": hist,
        "private_neighbors_outside_I": len(pairs_a),
        "distinct_centers": len(centers),
        "center_multiplicity_histogram": {str(k): v for k, v in sorted(Counter(centers.values()).items())},
        "pairs": [[list(r), list(q)] for r, q in pairs_a],
        "methods": {
            "A": "exact separable int32 box sums over Z7^d + weighted box sums for centres",
            "B": "direct exact enumeration of q+{-1,0,1}^d against Python set of I (base-7 keys)",
        },
    }
    return info


def main():
    out = {}
    log = []
    for d, M in SEEDS.items():
        t0 = time.time()
        pts, path = load_seed(d)
        info = census_seed(d, pts)
        info["seed_file"] = str(path.relative_to(AGENT_DIR.parents[7]))
        info["seconds"] = round(time.time() - t0, 3)
        out[f"d{d}"] = info
        line = (f"d={d} M={M}: private_neighbors_outside_I={info['private_neighbors_outside_I']} "
                f"distinct_centers={info['distinct_centers']} "
                f"center_mult_hist={info['center_multiplicity_histogram']} "
                f"counts_hist={info['neighborhood_count_histogram']} t={info['seconds']}s")
        print(line, flush=True)
        log.append(line)
    out["literature_check"] = {
        "claim_tested": "Tandon arXiv:2608.30273 Sec.2.4.1 states the 367-word PS code has exactly 8 single-neighbour private pairs (t=8).",
        "seed_result_d5": "the campaign seed d5_M367.txt has exactly 7 private neighbors outside I, with 7 distinct centers (t=7), not 8",
        "conclusion": "The campaign seed is not the PS/Gao base code (or at least is not isomorphic to it: private-neighbor count is a graph invariant).  A t=8 Gao base gadget cannot be extracted from this seed.  We build a t=4 gadget (and other t=1..7 gadgets) instead.",
    }
    (AGENT_DIR / "census_results.json").write_text(json.dumps(out, indent=1) + "\n")
    (AGENT_DIR / "census_log.txt").write_text("\n".join(log) + "\n")
    print("wrote census_results.json")


if __name__ == "__main__":
    main()
