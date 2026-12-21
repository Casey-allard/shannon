#!/usr/bin/env python3
"""Round-2 lq-p3-w21: exact verification and structure of d=6 M=1120 base witness.

Run:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R01_seed_structure.py
Writes results/seed_structure.json.
"""
import hashlib
import itertools
import json
import os
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../../../../.."))
BASE = os.path.join(ROOT, "runs", "round2", "pod3_d6_support", "common", "base", "witness_d6_M1120.json")
D = 6
SIZE = 7 ** D
W = 7 ** np.arange(D - 1, -1, -1, dtype=np.int64)


def encode(p):
    idx = 0
    for x in p:
        idx = idx * 7 + int(x)
    return idx


def main():
    t_start = time.time()
    with open(BASE, "r", encoding="utf-8") as f:
        w = json.load(f)
    pts = [tuple(int(x) for x in p) for p in w["points"]]
    M = len(pts)
    assert w["kind"] == "discrete_z7" and w["d"] == 6
    assert w["claimed_M"] == M == 1120, (w["claimed_M"], M)
    with open(BASE, "rb") as f:
        base_sha = hashlib.sha256(f.read()).hexdigest()
    print("loaded M=", M, "base_sha=", base_sha, flush=True)
    assert base_sha == "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7", base_sha
    assert len(set(pts)) == M
    pts_arr = np.array(pts, dtype=np.int16)
    assert pts_arr.min() >= 0 and pts_arr.max() <= 6

    # coordinate table for all vertices
    idx = np.arange(SIZE, dtype=np.int64)
    coords = np.empty((SIZE, D), dtype=np.int8)
    tmp = idx.copy()
    for j in range(D - 1, -1, -1):
        coords[:, j] = (tmp % 7).astype(np.int8)
        tmp //= 7

    # per-coordinate per-value big-int masks
    BM = [[0] * 7 for _ in range(D)]
    for j in range(D):
        for v in range(7):
            bits = np.zeros(SIZE, dtype=np.uint8)
            with np.errstate(invalid="ignore"):
                pass
            nz = np.flatnonzero(coords[:, j] == v)
            bits[nz] = 1
            BM[j][v] = int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")
    BIT = [[BM[j][(x - 1) % 7] | BM[j][x] | BM[j][(x + 1) % 7] for x in range(7)] for j in range(D)]

    encs = [encode(p) for p in pts]
    code_mask = 0
    for e in encs:
        code_mask |= 1 << e

    # Check A: exact big-int bitmask closed neighborhoods N[p] & S == {p}
    for p, e in zip(pts, encs):
        nm = BIT[0][p[0]]
        for j in range(1, D):
            nm &= BIT[j][p[j]]
        if (nm & code_mask) != (1 << e):
            raise AssertionError(("bitmask conflict", p))
    print("check A bitmask: PASS", flush=True)

    # Check B: exact direct cyclic pairwise on all pairs (numpy integer arithmetic)
    pa = pts_arr.astype(np.int32)
    maxd = np.zeros((M, M), dtype=np.int8)
    for j in range(D):
        diff = np.abs(pa[:, j][:, None] - pa[:, j][None, :])
        diff = np.minimum(diff, 7 - diff)
        np.maximum(maxd, diff.astype(np.int8), out=maxd)
    offd = ~np.eye(M, dtype=bool)
    assert maxd[offd].min() == 2, int(maxd[offd].min())
    # also pure-python spot check of a deterministic subset for sanity
    assert int(np.max(maxd[offd] == 0)) == 0
    pairs = M * (M - 1) // 2
    print("check B direct cyclic: PASS pairs=", pairs, "min_sep=", int(maxd[offd].min()), flush=True)

    # all closed neighborhoods of seed points (1120 x 729 index matrix)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)
    nb_idx = ((pts_arr[:, None, :].astype(np.int16) + offs[None, :, :]) % 7).astype(np.int64)
    nb_idx = (nb_idx * W[None, None, :]).sum(axis=2)  # (M,729)
    counts = np.bincount(nb_idx.ravel(), minlength=SIZE).astype(np.int32)

    # conflict masks: bitmask of seed ids conflicting with each vertex
    cm_list = [0] * SIZE
    for si, e in enumerate(encs):
        bit = 1 << si
        for q in nb_idx[si]:
            q = int(q)
            cm_list[q] |= bit
    seed_set = set(encs)
    outside_mask = np.ones(SIZE, dtype=bool)
    outside_mask[encs] = False
    out_counts = Counter()
    for q in np.flatnonzero(outside_mask):
        out_counts[int(counts[q])] += 1
    hist = {str(k): int(v) for k, v in sorted(out_counts.items())}
    min_out = int(min(out_counts))
    max_out = int(max(out_counts))
    pools = {str(k): int(sum(v for c, v in out_counts.items() if c <= k)) for k in range(0, 9)}
    out_vertices = int(outside_mask.sum())
    sum_out_deg = int(sum((728 - int(counts[q])) for q in np.flatnonzero(outside_mask)))
    assert sum_out_deg % 2 == 0
    # check inside self counts
    inside_min = int(counts[encs].min())

    # region size histograms
    def size_hist_fixed(fixed):
        """subset of seed with each coordinate in fixed equal to value; return counts over all values."""
        k = len(fixed)
        # encode keys base 7 over fixed coords
        key = np.zeros(M, dtype=np.int64)
        for i, j in enumerate(fixed):
            key = key * 7 + pts_arr[:, j].astype(np.int64)
        n = 7 ** k
        c = np.bincount(key, minlength=n)
        return c

    one_d = {}
    for j in range(D):
        c = size_hist_fixed([j])
        one_d[str(j)] = {"counts": [int(x) for x in c], "hist": {str(k): int(v) for k, v in sorted(Counter(map(int, c)).items())}}

    two_fixed = {}
    for fixed in itertools.combinations(range(D), 2):
        c = size_hist_fixed(list(fixed))
        two_fixed[",".join(map(str, fixed))] = {
            "n_fibers": len(c), "sum": int(c.sum()),
            "nonempty": int((c > 0).sum()), "empty": int((c == 0).sum()),
            "min": int(c.min()), "max": int(c.max()),
            "hist": {str(k): int(v) for k, v in sorted(Counter(map(int, c)).items())},
        }

    three_fixed = {}
    for fixed in itertools.combinations(range(D), 3):
        c = size_hist_fixed(list(fixed))
        three_fixed[",".join(map(str, fixed))] = {
            "n_slices": len(c), "sum": int(c.sum()),
            "nonempty": int((c > 0).sum()), "empty": int((c == 0).sum()),
            "min": int(c.min()), "max": int(c.max()),
            "hist": {str(k): int(v) for k, v in sorted(Counter(map(int, c)).items())},
        }

    four_fixed_hist = {}
    for fixed in itertools.combinations(range(D), 4):
        c = size_hist_fixed(list(fixed))
        four_fixed_hist[",".join(map(str, fixed))] = {
            "n_cells": len(c), "sum": int(c.sum()),
            "nonempty": int((c > 0).sum()), "empty": int((c == 0).sum()),
            "min": int(c.min()), "max": int(c.max()),
            "hist": {str(k): int(v) for k, v in sorted(Counter(map(int, c)).items())},
        }

    out = {
        "agent": "lq-p3-w21",
        "base_witness": {
            "path": "runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json",
            "sha256": base_sha,
            "d": 6, "M": M, "distinct": True,
        },
        "exact_checks": {
            "A_bitmask_closed_neighborhoods": "PASS (1120 codewords; N[p]&S == {p})",
            "B_direct_cyclic_pairwise": {"pairs": pairs, "min_chebyshev_sep": 2, "pass": True},
        },
        "size_total": SIZE,
        "closed_neighborhood_size": 3 ** D,
        "outside_vertices": out_vertices,
        "counts_inside_min": inside_min,
        "conflict_count_hist_outside": hist,
        "min_conflicts_outside": min_out,
        "max_conflicts_outside": max_out,
        "outside_conflict_graph": {"vertices": out_vertices, "edges": sum_out_deg // 2, "sum_degrees": sum_out_deg},
        "candidate_pool_sizes_le_k_outside": pools,
        "one_d_layers": one_d,
        "two_coord_fibers_fix2": two_fixed,
        "three_coord_slices_fix3": three_fixed,
        "four_coord_cells_fix4": four_fixed_hist,
        "seconds": round(time.time() - t_start, 2),
    }
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "seed_structure.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    # save compact conflict data for later scripts (pickle-free json is huge; use npz in results? temp only /tmp allowed but scripts need reproducibility)
    print("M=", M, "sha=", base_sha)
    print("check A PASS; check B PASS pairs=", pairs)
    print("outside conflict hist:", hist)
    print("min_out:", min_out, "max_out:", max_out, "outside edges:", sum_out_deg // 2)
    print("pools <=k:", pools)
    print("1D layers:", {k: v["counts"] for k, v in one_d.items()})
    for k, v in two_fixed.items():
        print("fix2", k, "nonempty", v["nonempty"], "hist", v["hist"])
    for k, v in three_fixed.items():
        print("fix3", k, "nonempty", v["nonempty"], "max", v["max"], "hist", v["hist"])
    print("fix4 sample", list(four_fixed_hist.items())[:3])
    print("seconds", out["seconds"])


if __name__ == "__main__":
    main()
