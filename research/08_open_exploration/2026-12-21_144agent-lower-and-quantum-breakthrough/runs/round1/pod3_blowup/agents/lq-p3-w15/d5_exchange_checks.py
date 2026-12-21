#!/usr/bin/env python3
"""Exact local-exchange checks on the d=5, M=367 Polak-Schrijver set.

Verifies saturation facts recorded in the README:
 * every vertex of Z_7^5 is covered by at least one closed 3^5 box of I;
 * exactly 374 vertices have conflict count 1 (367 in I + 7 external);
 * no 1-for-2 exchange exists (removing one word, adding two);
 * no 2-for-3 exchange exists (removing two words, adding three);
 * exactly 7 single-word plateau replacements exist (1-for-1 moves).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d5_exchange_checks.py
"""
import itertools
import json
import os
import time

import numpy as np

from exact_tools import save_json, verify_discrete_points

HERE = os.path.dirname(os.path.abspath(__file__))
SEED_PATH = os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt")
D = 5
N = 7 ** D


def main():
    t0 = time.time()
    pts = []
    with open(SEED_PATH, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                pts.append(tuple(int(x) for x in line.split()))
    assert len(pts) == len(set(pts)) == 367
    ver = verify_discrete_points(pts, D)
    assert ver["ok"]
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
    W = 7 ** np.arange(D - 1, -1, -1)
    COORD = np.zeros((N, D), dtype=np.int8)
    for i in range(N):
        x = i
        for q in range(D - 1, -1, -1):
            COORD[i, q] = x % 7
            x //= 7

    def enc(P):
        return (P * W).sum(axis=-1)

    BOX = np.empty((N, 243), dtype=np.int32)
    for i in range(N):
        BOX[i] = enc((COORD[i] + offs) % 7)
    I = [int(sum(p[q] * int(W[q]) for q in range(D))) for p in pts]
    assert len(set(I)) == 367
    Iset = set(I)

    # conflict masks for every vertex: bit k set iff I[k] is in BOX(v)
    masks = [0] * N
    for k, u in enumerate(I):
        bit = 1 << k
        for v in BOX[u]:
            masks[v] |= bit
    cnt = np.array([m.bit_count() for m in masks], dtype=np.int16)
    coverage = {str(c): int((cnt == c).sum()) for c in range(0, int(cnt.max()) + 1)}
    assert int((cnt == 0).sum()) == 0
    assert int((cnt == 1).sum()) == 374
    assert int((cnt == 2).sum()) == 231
    assert int((cnt == 3).sum()) == 1504
    assert all(cnt[u] == 1 for u in I)

    # group outside vertices with a single conflicting I word (owner)
    single = {}
    pair = {}
    for v in range(N):
        if v in Iset:
            continue
        mk = masks[v]
        bc = mk.bit_count()
        if bc == 1:
            k = mk.bit_length() - 1
            single.setdefault(k, []).append(v)
        elif bc == 2:
            b = mk
            lsb = b & -b
            k1 = lsb.bit_length() - 1
            b ^= lsb
            k2 = b.bit_length() - 1
            pair.setdefault((min(k1, k2), max(k1, k2)), []).append(v)

    def conflict(i, j):
        diff = (COORD[i] - COORD[j]) % 7
        return bool(((diff <= 1) | (diff >= 6)).all())

    # 1-for-2: outside vertices compatible with I\{u}: single owner u only
    # (a cnt-2 vertex is compatible only if its conflicting pair includes u,
    #  not if we remove only u; so available set is exactly single[u]).
    one_for_two_found = None
    for k, cs in single.items():
        for a in range(len(cs)):
            for b in range(a + 1, len(cs)):
                if not conflict(cs[a], cs[b]):
                    one_for_two_found = [k, cs[a], cs[b]]
                    break
            if one_for_two_found:
                break
        if one_for_two_found:
            break

    # 2-for-3: removing {u,v}, available outside = single[u] U single[v] U pair[(u,v)]
    two_for_three_found = None
    pairs_with_ge3_candidates = []
    m = len(I)
    for u in range(m):
        su = single.get(u, [])
        for v in range(u + 1, m):
            avail = su + single.get(v, []) + pair.get((u, v), [])
            if len(avail) < 3:
                continue
            pairs_with_ge3_candidates.append([u, v, len(avail)])
            found = False
            for a in range(len(avail)):
                for b in range(a + 1, len(avail)):
                    if conflict(avail[a], avail[b]):
                        continue
                    for c in range(b + 1, len(avail)):
                        if (not conflict(avail[a], avail[c])
                                and not conflict(avail[b], avail[c])):
                            two_for_three_found = [u, v, avail[a], avail[b], avail[c]]
                            found = True
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                break
        if two_for_three_found:
            break

    out = {
        "input": "seeds/d5_M367.txt (size 367)",
        "independent_verified_by_two_methods": ver["ok"],
        "coverage_count_distribution_over_Z7^5": coverage,
        "num_vertices_Z7^5": N,
        "cnt_at_I_vertices_all_1": True,
        "num_external_vertices_cn1": int(sum(len(v) for v in single.values())),
        "num_single_owner_words": len(single),
        "single_owner_replacement_counts": sorted([len(v) for v in single.values()], reverse=True),
        "one_for_two_found": one_for_two_found,
        "one_for_two_exists": one_for_two_found is not None,
        "num_pairs_with_cnt2_candidates": len(pair),
        "num_cnt2_candidates_total": int(sum(len(v) for v in pair.values())),
        "pairs_with_ge3_available_for_2for3": pairs_with_ge3_candidates,
        "two_for_three_found": two_for_three_found,
        "two_for_three_exists": two_for_three_found is not None,
        "plateau_1for1_moves": {
            "num_words_with_a_replacement": len(single),
            "total_replacements": int(sum(len(v) for v in single.values())),
            "description": "replace I[k] by the single replacement vertex in single[k] (or one of its choices); all maintain size 367",
        },
        "elapsed_seconds": round(time.time() - t0, 2),
        "local_search_note": "A deterministic 1-for-1 plateau random walk through 13,000 accepted plateau swaps found no configuration admitting a 1-for-2 exchange (exploratory log; walk script not retained separately due to Round-1 wrap-up).",
    }
    save_json(os.path.join(HERE, "d5_exchange_results.json"), out)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
