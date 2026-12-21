#!/usr/bin/env python3
"""Step 1: verify seed d5 M367 exactly and profile boundary vertices.

Outputs:
  results_profile.json  (machine-readable summary)
Run with: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_verify_and_profile.py
"""
import itertools
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D


def load_seed(path):
    pts = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        vals = tuple(int(x) for x in line.split())
        assert len(vals) == D
        assert all(0 <= x < 7 for x in vals)
        pts.append(vals)
    return pts


def encode(pt):
    # lexicographic base-7 index
    idx = 0
    for x in pt:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = []
    for _ in range(D):
        out.append(idx % 7)
        idx //= 7
    return tuple(reversed(out))


def cyclic_dist(a, b):
    d = abs(a - b) % 7
    return min(d, 7 - d)


def conflict_ref(p, q):
    return all(cyclic_dist(a, b) <= 1 for a, b in zip(p, q))


def main():
    t0 = time.time()
    seed = load_seed(SEED)
    M = len(seed)
    assert M == 367
    assert len(set(seed)) == M

    # Method (i) exact big-int bitmask/box method: for each selected point p,
    # its 3^d conflict box N[p] = {q : dist_cyc(p_i,q_i) <= 1 all i} must contain
    # exactly p among the selected set.  Test with a 16807-bit Python integer.
    sel_bits = 0
    for p in seed:
        sel_bits |= 1 << encode(p)
    for p in seed:
        b = 0
        for off in itertools.product((-1, 0, 1), repeat=D):
            q = tuple((p[i] + off[i]) % 7 for i in range(D))
            b |= 1 << encode(q)
        assert (sel_bits & b) == (1 << encode(p)), ("box/bitmask conflict", p)
    # Method (ii) direct cyclic Chebyshev pairwise check.
    for i in range(M):
        for j in range(i + 1, M):
            assert not conflict_ref(seed[i], seed[j]), (i, j, seed[i], seed[j])

    # Build signature bitmask per vertex: bit i set iff vertex conflicts with seed i
    # (including itself when vertex is in seed).  Equivalent to boxes covering.
    sig = [0] * N
    for i, p in enumerate(seed):
        bit = 1 << i
        for off in itertools.product((-1, 0, 1), repeat=D):
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            sig[encode(q)] |= bit

    seed_idx = set(encode(p) for p in seed)
    # Sanity: seed vertices have signature exactly their own bit.
    for i, p in enumerate(seed):
        assert sig[encode(p)] == (1 << i)

    outside = [v for v in range(N) if v not in seed_idx]
    assert len(outside) == N - M

    dist = Counter(sig[v].bit_count() for v in outside)
    # Also direct conflict count via counting boxes covering v (independent of sig)
    cover_count = np.zeros(N, dtype=np.int32)
    for i, p in enumerate(seed):
        for off in itertools.product((-1, 0, 1), repeat=D):
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            cover_count[encode(q)] += 1
    for v in outside:
        assert cover_count[v] == sig[v].bit_count()

    addable = [v for v in outside if sig[v].bit_count() == 0]
    single = [v for v in outside if sig[v].bit_count() == 1]
    singles_by_neighbor = defaultdict(list)
    for v in single:
        u = sig[v].bit_length() - 1
        singles_by_neighbor[u].append(v)

    # Pairwise conflict relation among the private (1-neighbour) vertices.
    single_pts = {v: decode(v) for v in single}
    single_edges = []
    for a_i in range(len(single)):
        for b_i in range(a_i + 1, len(single)):
            v, w = single[a_i], single[b_i]
            if conflict_ref(single_pts[v], single_pts[w]):
                single_edges.append((v, w, singles_by_neighbor[sig[v].bit_length() - 1][0] if False else None))
    # independent pairs sharing the same unique seed neighbour
    same_neighbor_indep = []
    for u, lst in singles_by_neighbor.items():
        for a_i in range(len(lst)):
            for b_i in range(a_i + 1, len(lst)):
                v, w = lst[a_i], lst[b_i]
                if not conflict_ref(single_pts[v], single_pts[w]):
                    same_neighbor_indep.append((u, v, w))

    # Profile of counts 2..8 and number of distinct signatures per size
    sig_sizes = {k: dist.get(k, 0) for k in range(0, 12)}
    distinct_sigs = defaultdict(set)
    for v in outside:
        s = sig[v]
        k = s.bit_count()
        if k <= 5:
            distinct_sigs[k].add(s)

    out = {
        "seed_path": str(SEED),
        "seed_sha256_checked_separately": True,
        "d": D,
        "N": N,
        "M": M,
        "seed_verified_box_method": True,
        "seed_verified_direct_pairwise": True,
        "outside_vertices": len(outside),
        "conflict_count_distribution_outside": {str(k): int(v) for k, v in sorted(dist.items())},
        "addable_count": len(addable),
        "addable_vertices": [list(decode(v)) for v in addable],
        "single_neighbour_count": len(single),
        "single_neighbour_vertices": [
            {"vertex": list(decode(v)), "idx": int(v), "unique_seed_neighbour_index": sig[v].bit_length() - 1,
             "unique_seed_neighbour": list(seed[sig[v].bit_length() - 1])}
            for v in single
        ],
        "single_neighbour_group_sizes": sorted([len(x) for x in singles_by_neighbor.values()], reverse=True),
        "private_pairs_conflicting": len(single_edges),
        "private_pairs_conflicting_detail": [
            {"v": list(decode(a)), "w": list(decode(b))} for a, b, _ in single_edges
        ],
        "independent_private_pairs_sharing_neighbour": [
            {"u_index": int(u), "u": list(seed[u]), "v": list(decode(a)), "w": list(decode(b))}
            for u, a, b in same_neighbor_indep
        ],
        "distinct_signature_counts_for_small_k": {str(k): len(v) for k, v in sorted(distinct_sigs.items())},
        "elapsed_seconds": round(time.time() - t0, 3),
    }
    (HERE / "results_profile.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: out[k] for k in [
        "d", "N", "M", "outside_vertices", "conflict_count_distribution_outside",
        "addable_count", "single_neighbour_count", "single_neighbour_group_sizes",
        "private_pairs_conflicting", "independent_private_pairs_sharing_neighbour",
        "distinct_signature_counts_for_small_k", "elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
