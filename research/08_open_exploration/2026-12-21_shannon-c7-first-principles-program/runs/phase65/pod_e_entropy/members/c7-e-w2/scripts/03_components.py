#!/usr/bin/env python3
"""Exhaustive component discovery:
- rank-1 hitting lines in F7^n for n=3..6 (projective enumeration), best Rphi over orders;
- rank-2 hitting subspaces in F7^4 (all 2850) and F7^5 (all 140344) via RREF enumeration.
"""
import itertools
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import entropy_eval as ev
import fast_eval as fe
import fast_hit as fh

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)


def projective_reps(n):
    reps = []
    for p in range(n):
        for tail in itertools.product(range(7), repeat=n - 1 - p):
            reps.append((0,) * p + (1,) + tail)
    return reps


def rref_rank_r(n, r):
    for piv in itertools.combinations(range(n), r):
        free = []
        for i in range(r):
            for c in range(piv[i] + 1, n):
                if c not in piv:
                    free.append((i, c))
        for vals in itertools.product(range(7), repeat=len(free)):
            M = [[0] * n for _ in range(r)]
            for i, p in enumerate(piv):
                M[i][p] = 1
            for (i, c), v in zip(free, vals):
                M[i][c] = v
            yield M, piv


def best_order_rphi(D, n, exhaustive=True, rng=None, attempts=200):
    ds = fe.DStats(D, n)
    if exhaustive and n <= 4:
        best = (1e9, None)
        for p in itertools.permutations(range(n)):
            v = ds.rphi(list(p))
            if v < best[0]:
                best = (v, list(p))
        return best[0], best[1]
    p = list(range(n))
    best = (ds.rphi(p), p)
    if rng is None:
        import random
        rng = random.Random(1)
    for _ in range(attempts):
        q = p[:]
        rng.shuffle(q)
        v = ds.rphi(q)
        if v < best[0]:
            best = (v, q)
    return best


t0 = time.time()
out = {}

# rank-1 lines n=3..6
lines = {}
for n in range(3, 7):
    hm = fh.HitMask(1)
    # for rank1, a line vector v is column of K (1 x n); hitmask works
    hits = []
    for v in projective_reps(n):
        mask = 0
        for x in v:
            mask |= hm.col_mask([x])
        if mask == hm.full:
            hits.append(v)
    print("n", n, "rank1 hitting lines", len(hits), "time", round(time.time() - t0, 2), flush=True)
    rows = []
    for v in hits:
        rr = ev.rref_mod7([list(v)])[0]
        D = ev.signed_kernel_mitm(rr)
        ds = fe.DStats(D, n)
        # evaluate identity and all n! for n<=4, else SA sample + identity
        if n <= 4:
            bo = best_order_rphi(D, n, exhaustive=True)
        else:
            bo = best_order_rphi(D, n, exhaustive=False, attempts=100)
        s = ds.seq(bo[1], exact=True)
        rows.append({"v": list(v), "n": n, "D": len(D), "order": bo[1], "R_phi": s["R_phi"], "R2": s["R2"]})
    rows.sort(key=lambda z: z["R_phi"])
    lines[n] = {"count": len(hits), "best": rows[:5], "min_Rphi": rows[0]["R_phi"] if rows else None}
    print("  best", rows[0] if rows else None, flush=True)
out["rank1_lines"] = lines

# rank-2 n=4 and n=5 exhaustive
for n in (4, 5):
    hm = fh.HitMask(2)
    cols = []
    for c0 in range(7):
        for c1 in range(7):
            cols.append(hm.col_mask([c0, c1]))
    # index table
    idx = {(c0, c1): hm.col_mask([c0, c1]) for c0 in range(7) for c1 in range(7)}
    hits = []
    total = 0
    for M, piv in rref_rank_r(n, 2):
        total += 1
        mask = 0
        r0, r1 = M
        for j in range(n):
            mask |= idx[(r0[j], r1[j])]
        if mask == hm.full:
            hits.append((tuple(tuple(row) for row in M), piv))
    print("n", n, "rank2 total", total, "hitting", len(hits), "time", round(time.time() - t0, 2), flush=True)
    rows = []
    for K, piv in hits:
        D = ev.signed_kernel_mitm(K)
        ds = fe.DStats(D, n)
        if n <= 4:
            bo = best_order_rphi(D, n, exhaustive=True)
        else:
            bo = best_order_rphi(D, n, exhaustive=False, attempts=80)
        s = ds.seq(bo[1], exact=True)
        rows.append({"K": [list(r) for r in K], "pivots": list(piv), "n": n, "D": len(D), "order": bo[1], "R_phi": s["R_phi"], "R2": s["R2"]})
    rows.sort(key=lambda z: z["R_phi"])
    out[f"rank2_n{n}"] = {"total": total, "hitting_count": len(hits), "best": rows[:10], "min_Rphi": rows[0]["R_phi"] if rows else None}
    print("  best", rows[0] if rows else None, flush=True)

out["wall_s"] = time.time() - t0
(OUT / "03_components.json").write_text(json.dumps(out, indent=2))
print("wrote", OUT / "03_components.json", "wall", out["wall_s"], flush=True)
