"""Enumerate ALL equal-size single-cover-set plateau moves from the M=367 seed.

For every distinct cover set R (|R|<=10) we enumerate all maximum independent
sets (size |R|) of the freed pool F_R = {v : cover(v) subset R}.  Replacing R
by any alternative MIS gives another 367-point independent set.
"""
import json
import os
import sys
import time
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d5lib as L

SEED = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt"))


def enum_max_indep(conflict, n, target, limit=200000):
    """Enumerate all independent sets of size target in graph with conflict masks.
    Uses bitset max-clique-style enumeration on the complement."""
    full = (1 << n) - 1
    adj = [full & ~conflict[i] & ~(1 << i) for i in range(n)]
    results = []

    def color_sort(P):
        order = []
        colour = 0
        rem = P
        while rem:
            colour += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                avail &= ~lsb
                avail &= ~adj[v]
                rem &= ~lsb
                order.append((v, colour))
        return order

    def expand(P, size, cur):
        if len(results) >= limit:
            return
        order = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            v, colour = order[idx]
            if size + colour < target:
                return
            bit = 1 << v
            ns = size + 1
            if ns == target:
                results.append(cur | bit)
            else:
                newP = P & adj[v]
                if newP:
                    expand(newP, ns, cur | bit)
            P &= ~bit
            if len(results) >= limit:
                return

    if target == 0:
        return [0]
    expand(full, 0, 0)
    return results


def build_state_structure(ids, balls):
    """returns covers list, by_cover dict, count_by_cover."""
    covers = [[] for _ in range(L.N)]
    for i, p in enumerate(ids):
        for v in balls[p]:
            covers[int(v)].append(i)  # local indices 0..M-1
    by_cover = defaultdict(list)
    for v in range(L.N):
        by_cover[frozenset(covers[v])].append(v)
    return by_cover


def main():
    t0 = time.time()
    pts = sorted(L.load_points_txt(SEED))
    ids = sorted(L.points_to_ids(pts))
    balls = L.build_ball_table()
    M = len(ids)
    by_cover = build_state_structure(ids, balls)
    print(f"state0 M={M} distinct cover sets={len(by_cover)}")

    seed_fset = frozenset(ids)
    moves = []  # (R_local, alt_local_tuple)
    alt_counts = Counter()
    R_alt_info = []
    for R, vs in by_cover.items():
        c = len(R)
        if c > 12:
            continue
        Rl = list(R)
        F = []
        for mask in range(1, 1 << c):
            S = frozenset(Rl[i] for i in range(c) if mask >> i & 1)
            vl = by_cover.get(S)
            if vl:
                F.extend(vl)
        if len(F) <= c:
            continue
        idx = {v: i for i, v in enumerate(F)}
        conflict = [0] * len(F)
        for i, v in enumerate(F):
            mask = 0
            for u in balls[v]:
                j = idx.get(int(u))
                if j is not None and j != i:
                    mask |= 1 << j
            conflict[i] = mask
        sols = enum_max_indep(conflict, len(F), c, limit=100000)
        # original solution local indices
        orig = 0
        for p in R:
            orig |= 1 << idx[ids[p]]
        alts = [s for s in sols if s != orig]
        alt_counts[c] += len(alts)
        if alts:
            R_alt_info.append((c, len(R), len(F), len(sols), len(alts)))
            # convert each alt to tuple of global vertex ids
            for s in alts:
                chosen_global = tuple(sorted(F[i] for i in range(len(F)) if s >> i & 1))
                # removed global ids = ids[p] for p in R
                removed = tuple(sorted(ids[p] for p in R))
                moves.append((removed, chosen_global))
        if len(R_alt_info) % 500 == 0 and alts:
            print(f"  progress cover_size={c} |F|={len(F)} sols={len(sols)} alts={len(alts)} elapsed {time.time()-t0:.1f}s", flush=True)
    print("alternative MIS counts by |R|:", dict(sorted(alt_counts.items())))
    print(f"total alternative moves (with multiplicity): {len(moves)}")
    # unique resulting states
    uniq = set()
    for removed, chosen in moves:
        removed_set = set(removed)
        chosen_set = set(chosen)
        # new state = (seed - removed) union chosen
        state = frozenset((seed_fset - removed_set) | chosen_set)
        assert len(state) == M
        uniq.add(state)
    print(f"unique neighboring 367-states: {len(uniq)}")
    print("cover sets with alternatives:", len(R_alt_info))
    print("examples:", R_alt_info[:15])
    out = {
        "M": M,
        "alt_mis_counts_by_R_size": dict(sorted(alt_counts.items())),
        "cover_sets_with_alternatives": len(R_alt_info),
        "total_moves": len(moves),
        "unique_neighbor_states": len(uniq),
        "R_alt_info_sample": R_alt_info[:30],
        "elapsed_sec": time.time() - t0,
    }
    with open(os.path.join(HERE, "outputs", "plateau_scan.json"), "w") as f:
        json.dump(out, f, indent=1)
    # save unique states for further BFS (as sorted id tuples) if not too many
    if len(uniq) <= 5000:
        with open(os.path.join(HERE, "outputs", "plateau_neighbors.json"), "w") as f:
            json.dump([sorted(s) for s in uniq], f)
    print(f"elapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
