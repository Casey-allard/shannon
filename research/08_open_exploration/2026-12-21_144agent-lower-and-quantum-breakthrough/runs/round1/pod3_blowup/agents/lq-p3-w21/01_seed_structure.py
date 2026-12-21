#!/usr/bin/env python3
"""Seed d5_M367 exact verification and product/fiber structure.

Run (pinned interpreter):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_seed_structure.py
Writes results/seed_structure.json next to this script.
"""
import json
import os
import sys
import hashlib
import itertools
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../../../../.."))
SEED = os.path.join(ROOT, "seeds", "d5_M367.txt")

D = 5
SIZE = 7 ** D


def parse_seed(path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            assert len(parts) == D, line
            pts.append(tuple(int(x) for x in parts))
    return pts


def encode(p):
    idx = 0
    for x in p:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def cyc_dist(a, b):
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def conflicting(u, v):
    return all(cyc_dist(a, b) <= 1 for a, b in zip(u, v))


def main():
    with open(SEED, "rb") as _f:
        seed_sha = hashlib.sha256(_f.read()).hexdigest()
    pts = parse_seed(SEED)
    M = len(pts)
    assert M == 367, M
    assert len(set(pts)) == M
    assert all(0 <= x < 7 for p in pts for x in p)

    code_mask = 0
    codes = []
    for p in pts:
        idx = encode(p)
        codes.append(idx)
        code_mask |= (1 << idx)

    # --- Check A: big-int bitmask closed neighborhoods ---
    # independence <=> for every codeword p, N[p] intersect S == {p}.
    offsets = list(itertools.product((-1, 0, 1), repeat=D))
    fails_A = []
    for p in pts:
        nm = 0
        for off in offsets:
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            nm |= 1 << encode(q)
        inter = nm & code_mask
        if inter != (1 << encode(p)):
            fails_A.append(p)
    assert not fails_A, ("bitmask check failed", fails_A[:3])

    # --- Check B: independent direct cyclic pairwise ---
    pair_count = 0
    min_sep = 99
    for i in range(M):
        for j in range(i + 1, M):
            pair_count += 1
            sep = max(cyc_dist(a, b) for a, b in zip(pts[i], pts[j]))
            if sep < min_sep:
                min_sep = sep
            assert sep >= 2, ("cyclic pairwise conflict", pts[i], pts[j], sep)
    assert pair_count == M * (M - 1) // 2

    # --- exact conflict counts c(v) = |I intersect N[v]| for all 7^5 vertices ---
    # convolution by mapping each seed over its 3^5 closed neighborhood
    counts = [0] * SIZE
    for p in pts:
        for off in offsets:
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            counts[encode(q)] += 1

    in_mask = set(codes)
    out_counts = Counter()
    for idx in range(SIZE):
        if idx in in_mask:
            continue
        out_counts[counts[idx]] += 1
    hist = {str(k): int(v) for k, v in sorted(out_counts.items())}
    min_out = min(int(k) for k in out_counts)
    max_out = max(int(k) for k in out_counts)

    # sanity: inside vertices count includes themselves (>=1)
    inside_self = all(counts[i] >= 1 for i in codes)

    # --- 1D fiber (slice) distributions ---
    one_d = {}
    for coord in range(D):
        slices = [0] * 7
        for p in pts:
            slices[p[coord]] += 1
        one_d[str(coord)] = {
            "slices": slices,
            "min": min(slices), "max": max(slices),
            "hist": {str(k): int(v) for k, v in sorted(Counter(slices).items())},
        }

    # --- 2D slice distributions (fix any 3 coordinates -> 49 cells) ---
    two_d = {}
    for fixed in itertools.combinations(range(D), 3):
        counts49 = Counter()
        for p in pts:
            key = tuple(p[i] for i in fixed)
            counts49[key] += 1
        vals = [counts49.get(key, 0) for key in itertools.product(range(7), repeat=3)]
        # vals[c] = selected cells in the C7^2 slice at fixed triple
        two_d[",".join(map(str, fixed))] = {
            "cells_total": 49 * 343 if False else 49,
            "slices_nonempty": int(sum(1 for v in vals if v > 0)),
            "slices_empty": int(sum(1 for v in vals if v == 0)),
            "sum": int(sum(vals)),
            "min": int(min(vals)), "max": int(max(vals)),
            "hist": {str(k): int(v) for k, v in sorted(Counter(vals).items())},
        }

    # --- 2-coordinate fiber (fix 2 coords -> 343 fibers of C7^3) ---
    three_d = {}
    for fixed in itertools.combinations(range(D), 2):
        cnt = Counter()
        for p in pts:
            cnt[tuple(p[i] for i in fixed)] += 1
        vals = [cnt.get(key, 0) for key in itertools.product(range(7), repeat=2)]
        # = selected cells in the C7^3 column indexed by fixed 2 coordinates
        three_d[",".join(map(str, fixed))] = {
            "slices_nonempty": int(sum(1 for v in vals if v > 0)),
            "slices_empty": int(sum(1 for v in vals if v == 0)),
            "sum": int(sum(vals)),
            "min": int(min(vals)), "max": int(max(vals)),
            "hist": {str(k): int(v) for k, v in sorted(Counter(vals).items())},
        }

    # --- 1D fibers of the Hamming weight / coordinate view for the
    # C7^2 x C7^3 split: how many C7^2-independent cells per C7^3 fibre. ---
    # Use canonical split first 2 coords = C7^2, last 3 = C7^3.
    split_2_3 = {}
    for a, b in [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]:
        rest = [i for i in range(D) if i not in (a, b)]
        cnt = Counter()
        for p in pts:
            cnt[tuple(p[i] for i in rest)] += 1
        vals = [cnt.get(key, 0) for key in itertools.product(range(7), repeat=3)]
        split_2_3[f"C2({a},{b})xC3({','.join(map(str, rest))})"] = {
            "columns_nonempty": int(sum(1 for v in vals if v > 0)),
            "columns_empty": int(sum(1 for v in vals if v == 0)),
            "min": int(min(vals)), "max": int(max(vals)),
            "sum": int(sum(vals)),
            "hist": {str(k): int(v) for k, v in sorted(Counter(vals).items())},
        }

    # --- outside conflict graph summary ---
    outside_vertices = SIZE - M
    sum_out_deg = sum(242 - counts[idx] for idx in range(SIZE) if idx not in in_mask)
    outside_edges = sum_out_deg // 2
    assert sum_out_deg % 2 == 0

    # candidate pool sizes by <=k conflicts with seed
    pools = {}
    for k in range(0, 7):
        pools[str(k)] = int(sum(v for c, v in out_counts.items() if c <= k))

    out = {
        "seed_file": "seeds/d5_M367.txt",
        "seed_sha256": seed_sha,
        "d": D,
        "M": M,
        "distinct": True,
        "all_coords_in_0_6": True,
        "check_A_bitmask_closed_neighborhoods": {"pass": True, "note": "N[p] & S == {p} for every p"},
        "check_B_direct_cyclic_pairwise": {"pass": True, "pairs": pair_count, "min_chebyshev_sep": min_sep},
        "closed_neighborhood_size": 3 ** D,
        "counts_inside_min": int(min(counts[i] for i in codes)),
        "outside_vertices": outside_vertices,
        "conflict_count_hist_outside": hist,
        "min_conflicts_outside": min_out,
        "max_conflicts_outside": max_out,
        "outside_conflict_graph": {
            "vertices": outside_vertices,
            "edges": outside_edges,
            "sum_degrees": sum_out_deg,
            "note": "deg_out(v)=242-conflicts(v) because every conflicting neighbor of an outside vertex is either in I (conflicts) or outside",
        },
        "candidate_pool_sizes_le_k": pools,
        "one_d_slices": one_d,
        "two_d_slices_fix3": two_d,
        "two_coord_fibers_fix2": three_d,
        "split_C7_2_x_C7_3_columns": split_2_3,
    }
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "seed_structure.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    # concise stdout
    print("M=", M, "seed_sha256=", seed_sha)
    print("check A bitmask: PASS; check B pairwise: PASS, pairs=", pair_count, "min_sep=", min_sep)
    print("conflict count hist outside:", hist)
    print("min conflicts outside:", min_out, "max:", max_out)
    print("pool sizes <=k:", pools)
    print("outside conflict graph: vertices", outside_vertices, "edges", outside_edges)
    for c in range(D):
        print("1D coord", c, one_d[str(c)]["slices"])
    for k, v in two_d.items():
        print("2D fix3", k, "nonempty", v["slices_nonempty"], "empty", v["slices_empty"], "hist", v["hist"])
    for k, v in three_d.items():
        print("fix2 C7^3 fibers", k, "nonempty", v["slices_nonempty"], "hist", v["hist"])
    for k, v in split_2_3.items():
        print("split", k, "nonempty", v["columns_nonempty"], "hist", v["hist"])


if __name__ == "__main__":
    main()
