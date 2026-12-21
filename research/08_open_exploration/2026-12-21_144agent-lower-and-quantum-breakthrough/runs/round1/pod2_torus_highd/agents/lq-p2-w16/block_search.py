#!/usr/bin/env python3
"""Exhaustive enumeration of small block quotients (b=4 k=1,2), greedy alpha lower bounds."""
import itertools, json, time, sys
import numpy as np
from lib import *
from search_util import Cayley, search_block

def canon_rref_rows(rows, b):
    R, piv = rref(rows, b)
    if len(R) != len(rows):
        return None
    # canonical: re-rref already unique for row space
    return tuple(tuple(r) for r in R), tuple(piv)

def enum_k1(b):
    out = []
    for h in itertools.product(range(7), repeat=b):
        if all(x == 0 for x in h):
            continue
        # canonical projective representative: first nonzero coord = 1
        first = next(i for i, x in enumerate(h) if x != 0)
        if h[first] != 1:
            continue
        H, piv = rref([list(h)], b)
        out.append((H, piv))
    return out

def enum_k2(b):
    out = []
    # RREF 2 x b with pivots p1<p2
    for p1 in range(b):
        for p2 in range(p1 + 1, b):
            free = [c for c in range(b) if c not in (p1, p2)]
            # entries: row0 at p1=1, p2=0, free cols anything; row1 at p2=1, p1=0, free anything
            slots = [(0, c) for c in free] + [(1, c) for c in free]
            for vals in itertools.product(range(7), repeat=len(slots)):
                M = [[0] * b for _ in range(2)]
                M[0][p1] = 1
                M[1][p2] = 1
                for (r, c), v in zip(slots, vals):
                    M[r][c] = v
                out.append((M, (p1, p2)))
    return out

def block_F(b, H, piv, cube=None):
    Pmat = parity_check(H, b, piv)
    if cube is None:
        cube = all_cube(b)
    F = cube_image(Pmat, b, cube)
    return Pmat, F

if __name__ == "__main__":
    b = int(sys.argv[1]); k = int(sys.argv[2]); restarts = int(sys.argv[3]) if len(sys.argv)>3 else 60
    cube = all_cube(b)
    cands = enum_k1(b) if k == 1 else enum_k2(b)
    print(f"b={b} k={k} candidates={len(cands)}", flush=True)
    rows = []
    t0 = time.time()
    for H, piv in cands:
        ok = valid_subspace(H, b)
        if not ok:
            continue
        Pmat, F = block_F(b, H, piv, cube)
        m = b - k
        cg, best = search_block(m, F, restarts=restarts, seed=7)
        rows.append({"b": b, "k": k, "H": [list(map(int, r)) for r in H], "valid": True,
                     "Fsize": int(len(F)), "N": cg.N, "greedy_alpha": len(best)})
    rows.sort(key=lambda r: (-r["greedy_alpha"], r["Fsize"]))
    print("time", time.time() - t0)
    # summarize
    from collections import Counter
    print("alpha counts:", Counter(r["greedy_alpha"] for r in rows))
    print("top 15:")
    for r in rows[:15]:
        print(json.dumps(r))
    with open(f"blocks_b{b}_k{k}.json", "w") as f:
        json.dump({"b": b, "k": k, "n_candidates": len(cands), "rows": rows}, f)
