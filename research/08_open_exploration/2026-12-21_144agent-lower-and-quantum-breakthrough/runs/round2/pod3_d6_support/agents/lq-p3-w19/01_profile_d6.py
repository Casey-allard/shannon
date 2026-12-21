#!/usr/bin/env python3
"""Round-2 Step 1: verify base d6 M1120 witness and profile boundary in C7^{boxtimes 6}.

Outputs: results_profile_d6.json
"""
import itertools
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "common" / "base" / "witness_d6_M1120.json"
D = 6
N = 7 ** D
OFFSETS = list(itertools.product((-1, 0, 1), repeat=D))
W7 = [7 ** (D - 1 - i) for i in range(D)]


def encode(pt):
    idx = 0
    for x in pt:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def main():
    t0 = time.time()
    doc = json.loads(BASE.read_text())
    pts = [tuple(int(x) for x in p) for p in doc["points"]]
    M = len(pts)
    assert M == doc["claimed_M"] == 1120
    assert len(set(pts)) == M
    assert all(len(p) == D and all(0 <= x < 7 for x in p) for p in pts)
    idxs = [encode(p) for p in pts]
    idxset = set(idxs)

    # Method (i): boolean bitset array of selected centres; for each p, count
    # selected points in its closed 3^6 conflict box N[p]; must be exactly {p}.
    sel = np.zeros(N, dtype=bool)
    sel[idxs] = True
    box_ok = True
    for i, p in enumerate(pts):
        cnt = 0
        for off in OFFSETS:
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            if sel[encode(q)]:
                cnt += 1
        if cnt != 1:
            box_ok = False
            print("BOX FAIL", i, p, cnt)
            break
    # Method (ii): direct pairwise cyclic Chebyshev distance >= 2.
    X = np.array(pts, dtype=np.int16)
    pair_ok = True
    mincheb = 99
    for i in range(0, M, 64):
        Xi = X[i:i + 64, None, :]
        Xj = X[None, :, :]
        diff = np.abs(Xi - Xj)
        diff = np.minimum(diff, 7 - diff)
        cheb = diff.max(axis=2)
        # mask self and already checked pairs not needed; min over upper triangle i<j
        rows = np.arange(i, min(i + 64, M))[:, None]
        cols = np.arange(M)[None, :]
        mask = cols > rows
        vals = cheb[mask]
        if vals.size:
            mn = int(vals.min())
            if mn < mincheb:
                mincheb = mn
            if mn < 2:
                pair_ok = False
                print("PAIR FAIL", i, mn)
                break
    if not pair_ok:
        mincheb = 1
    assert box_ok and pair_ok and mincheb >= 2

    # Build conflict signature for every vertex (seed-ordinal bit positions).
    sig = [0] * N
    for i, p in enumerate(pts):
        bit = 1 << i
        for off in OFFSETS:
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            sig[encode(q)] |= bit
    for i, ix in enumerate(idxs):
        assert sig[ix] == (1 << i), ("seed self signature", i)

    outside = [v for v in range(N) if v not in idxset]
    dist = Counter(sig[v].bit_count() for v in outside)
    # distinct signatures for small k
    distinct = defaultdict(set)
    for v in outside:
        s = sig[v]
        k = s.bit_count()
        if k <= 5:
            distinct[k].add(s)
    singles = [v for v in outside if sig[v].bit_count() == 1]
    singles_by_neighbor = defaultdict(list)
    for v in singles:
        u = sig[v].bit_length() - 1
        singles_by_neighbor[u].append(v)

    out = {
        "base_witness": str(BASE),
        "M": M, "d": D, "N": N,
        "verified_method_i_box_bitset": bool(box_ok),
        "verified_method_ii_direct_pairwise": bool(pair_ok),
        "min_pairwise_cyclic_chebyshev": int(mincheb),
        "outside_vertices": len(outside),
        "conflict_count_distribution_outside": {str(k): int(v) for k, v in sorted(dist.items())},
        "addable_count": int(dist.get(0, 0)),
        "single_neighbour_count": len(singles),
        "single_neighbour_group_sizes": sorted([len(x) for x in singles_by_neighbor.values()], reverse=True),
        "single_neighbour_vertices": [
            {"vertex": list(decode(v)), "unique_seed_neighbour_index": sig[v].bit_length() - 1}
            for v in singles
        ],
        "distinct_signature_counts_small_k": {str(k): len(v) for k, v in sorted(distinct.items())},
        "max_conflicts": max(dist),
        "elapsed_s": round(time.time() - t0, 3),
    }
    (HERE / "results_profile_d6.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: out[k] for k in ["M", "d", "N", "verified_method_i_box_bitset",
                                           "verified_method_ii_direct_pairwise", "min_pairwise_cyclic_chebyshev",
                                           "conflict_count_distribution_outside", "addable_count",
                                           "single_neighbour_count", "single_neighbour_group_sizes",
                                           "distinct_signature_counts_small_k", "max_conflicts", "elapsed_s"]}, indent=2))


if __name__ == "__main__":
    main()
