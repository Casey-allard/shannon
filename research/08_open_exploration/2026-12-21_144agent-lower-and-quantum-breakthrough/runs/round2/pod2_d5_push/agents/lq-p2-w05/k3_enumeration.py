#!/usr/bin/env python3
"""Exhaustive enumeration of all 3-dimensional F7-subspaces H of F7^5 with
H cap B = {0}, B = {-1,0,1}^5.

Method: dual parameterisation H = W^perp where W is a 2-dimensional subspace
of F7^5.  All 2-dim subspaces are enumerated once via their unique 2x5 RREF
(140,050 of them).  For each row vector w in F7^5 we precompute a 242-bit
integer mask of b in B\\{0} with w.b = 0 mod 7.  Then H cap B = {0} iff
mask(w1) & mask(w2) == 0.

For every valid H we compute F = pi(B\\{0}) subset F7^2 where
pi(x) = (w1.x, w2.x), and the exact independence number of the Cayley graph
Cay(F7^2, F) (alpha=1 iff |F| = 48, i.e. the graph is complete).  Exact
integer arithmetic only.
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def dot(w, b):
    return (w[0] * b[0] + w[1] * b[1] + w[2] * b[2] + w[3] * b[3] + w[4] * b[4]) % 7


def make_box():
    out = []
    for x in itertools.product((0, 1, 6), repeat=5):
        if any(x):
            out.append(x)
    return out


BOX = make_box()
assert len(BOX) == 242


def mask_of(w):
    m = 0
    for i, b in enumerate(BOX):
        if dot(w, b) == 0:
            m |= (1 << i)
    return m


def main():
    t0 = time.time()
    pivot_counts = {}
    valid = []
    total = 0
    # cache mask by row tuple
    masks = {}

    def getmask(w):
        m = masks.get(w)
        if m is None:
            m = mask_of(w)
            masks[w] = m
        return m

    for p1 in range(5):
        for p2 in range(p1 + 1, 5):
            free1 = [c for c in range(p1 + 1, 5) if c != p2]
            free2 = [c for c in range(p2 + 1, 5)]
            nfree = len(free1) + len(free2)
            pivot_counts[str((p1, p2))] = 7 ** nfree
            for vals in itertools.product(range(7), repeat=nfree):
                total += 1
                w1 = [0, 0, 0, 0, 0]
                w1[p1] = 1
                for c, v in zip(free1, vals[:len(free1)]):
                    w1[c] = v
                w2 = [0, 0, 0, 0, 0]
                w2[p2] = 1
                for c, v in zip(free2, vals[len(free1):]):
                    w2[c] = v
                w1t = tuple(w1)
                w2t = tuple(w2)
                if getmask(w1t) & getmask(w2t):
                    continue
                # valid H = W^perp; compute quotient support F
                F = set()
                for b in BOX:
                    q = (dot(w1t, b), dot(w2t, b))
                    F.add(q)
                F.discard((0, 0))
                valid.append({"pivots": [p1, p2], "w1": w1t, "w2": w2t,
                              "F_size": len(F), "F": sorted(F) if len(F) < 48 else None})
                if len(valid) % 100 == 0:
                    print(f"valid so far {len(valid)} total {total} elapsed {time.time()-t0:.1f}s", flush=True)

    assert total == 140050, total
    # alpha exact for any valid H with |F| < 48 (theory says none).
    alpha_stats = {}
    for v in valid:
        fs = v["F_size"]
        alpha_stats[fs] = alpha_stats.get(fs, 0) + 1
        if fs < 48:
            raise SystemExit(f"UNEXPECTED F_size {fs} for valid H {v['w1']} {v['w2']}")
    out = {
        "d": 5,
        "box_nonzero_size": len(BOX),
        "total_2dim_subspaces_W": total,
        "pivot_counts": pivot_counts,
        "num_valid_k3_H": len(valid),
        "F_size_distribution": alpha_stats,
        "all_valid_have_F_size_48_alpha_1": all(v["F_size"] == 48 for v in valid),
        "valid_examples": valid[:10],
        "valid_all": [{"pivots": v["pivots"], "w1": list(v["w1"]), "w2": list(v["w2"])} for v in valid],
        "elapsed_s": round(time.time() - t0, 2),
    }
    (HERE / "k3_enumeration.json").write_text(json.dumps(out, indent=1))
    print("valid", len(valid), "total", total, "F sizes", alpha_stats,
          "elapsed", round(time.time() - t0, 2))
    print("wrote k3_enumeration.json")


if __name__ == "__main__":
    main()
