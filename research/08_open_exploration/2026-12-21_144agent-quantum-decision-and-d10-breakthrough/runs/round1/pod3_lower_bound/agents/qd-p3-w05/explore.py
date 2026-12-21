#!/usr/bin/env python3
"""Exploratory exact analysis of the cavity (single-point addable set) of the
d=10 M=134705 Gao seed in Z7^10.

Run from campaign root or anywhere:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error explore.py

All arithmetic is exact integer / Python-int bitsets.  No floats.
"""
import itertools
import json
import sys
import time
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]  # .../2026-12-21_...-breakthrough
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"

COORD = list(itertools.product(range(7), repeat=5))
D5 = list(itertools.product((-1, 0, 1), repeat=5))


def enc(p):
    return ((((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]) * 7 + p[4])


def dec(i):
    p = [0] * 5
    for k in range(4, -1, -1):
        p[k] = i % 7
        i //= 7
    return tuple(p)


def main():
    t0 = time.time()
    w = json.loads(SEED.read_text())
    pts = [tuple(p) for p in w["points"]]
    assert len(pts) == 134705 and len(set(pts)) == 134705
    d = w["d"]
    assert d == 10
    print("seed loaded", len(pts), "seconds", round(time.time() - t0, 2))

    # ---- distinct 5D halves ----
    U = sorted({p[:5] for p in pts})
    V = sorted({p[5:] for p in pts})
    print("distinct first halves", len(U), "distinct second halves", len(V))

    # group points by first half
    groups = {}
    for p in pts:
        groups.setdefault(p[:5], []).append(p[5:])
    print("nonempty first-half groups", len(groups))

    # ---- neighbor bitmasks in Z7^5 ----
    # nbmask[v] = bitset of N[v] (closed cyclic L_inf ball radius 1)
    # precompute neighbor value lists via coordinate arithmetic
    nblists = []
    for i in range(16807):
        c = dec(i)
        nblists.append([enc(tuple((c[k] + dl[k]) % 7 for k in range(5))) for dl in D5])
    print("nblists built", round(time.time() - t0, 2))

    # V_u = N[second-half group of u]
    Vu = {}
    for u, vs in groups.items():
        b = 0
        for v in vs:
            for j in nblists[enc(v)]:
                b |= 1 << j
        Vu[enc(u)] = b
    print("Vu built for", len(Vu), "groups; seconds", round(time.time() - t0, 2))

    ALL = (1 << 16807) - 1
    addable_rows = []
    total_add = 0
    for i in range(16807):
        f = 0
        for j in nblists[i]:
            f |= Vu.get(j, 0)
        a = ALL ^ f
        addable_rows.append(a)
        total_add += a.bit_count()
    print("total single-point addable =", total_add, "seconds", round(time.time() - t0, 2))

    # ---- materialize addable candidates ----
    cand = []
    for i, a in enumerate(addable_rows):
        u = dec(i)
        while a:
            lsb = a & -a
            j = lsb.bit_length() - 1
            cand.append(u + dec(j))
            a ^= lsb
    assert len(cand) == total_add, (len(cand), total_add)
    cand_enc = [enc(p[:5]) * 16807 + enc(p[5:]) for p in cand]
    assert len(set(cand_enc)) == len(cand)

    # distribution over first-half u
    from collections import Counter
    cnt_u = Counter(p[:5] for p in cand)
    cnt_v = Counter(p[5:] for p in cand)
    print("candidate rows (u with >=1 addable):", len(cnt_u))
    print("candidate row size histogram:", sorted(Counter(cnt_u.values()).items()))
    print("candidate col size histogram:", sorted(Counter(cnt_v.values()).items()))
    if cnt_u:
        print("max row", max(cnt_u.values()), "min row", min(cnt_u.values()))
    else:
        print("max row n/a, min row n/a (no addable candidates)")
    # is the support symmetric between halves? (seed is symmetric Gao product)
    symm = {u: (v, cnt_u[v]) for u, v in cnt_u.items() if v in cnt_u}
    print("support u == support v ?", set(cnt_u) == set(cnt_v))

    out = {
        "seed_n": len(pts),
        "distinct_first_halves": len(U),
        "distinct_second_halves": len(V),
        "nonempty_first_half_groups": len(groups),
        "total_single_point_addable": total_add,
        "candidate_rows": len(cnt_u),
        "candidate_cols": len(cnt_v),
        "row_size_histogram": {str(k): v for k, v in sorted(Counter(cnt_u.values()).items())},
        "col_size_histogram": {str(k): v for k, v in sorted(Counter(cnt_v.values()).items())},
        "support_symmetric": set(cnt_u) == set(cnt_v),
        "candidates": [list(p) for p in cand],
    }
    (AGENT_DIR / "explore_out.json").write_text(json.dumps(out, separators=(",", ":")))
    print("wrote explore_out.json; total seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
