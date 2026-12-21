#!/usr/bin/env python3
"""Exact recombination / path relinking for d=6 independent sets.

- Pairwise exact maximum independent set in A union B.  Since A and B are each
  independent, all conflicts in A union B lie between A\\B and B\\A, so the
  conflict graph is bipartite and max independent set = |A union B| - maximum
  matching (Konig).  Reconstructs the actual MIS.
- Random-translation recombination: exact MIS of A union (A+t).
- Greedy path relinking A -> B over many random orders (only conflicts between
  A\\B and B\\A are relevant), saving every new best >1120 as a witness.
"""
import argparse
import glob
import json
import os
import random
import sys

import numpy as np

from d6_lns import DIG, N, W, encode_pts, idx_to_pts, nbrs, save_witness, verify_two_methods, HERE

sys.setrecursionlimit(20000)


def load_witness(path):
    with open(path, encoding="utf-8") as fh:
        o = json.load(fh)
    assert o["kind"] == "discrete_z7" and o["d"] == 6, path
    idxs = set(encode_pts(o["points"]))
    assert len(idxs) == len(o["points"]), path
    ok, info, _ = verify_two_methods(idxs)
    assert ok, (path, info)
    return idxs


def conflicts_between(P, Q):
    """adjacency list: for each p in P indices into sorted Q."""
    Qa = np.array(Q, dtype=np.int64)
    out = []
    for p in P:
        d = np.abs(DIG[Qa].astype(np.int16) - DIG[p].astype(np.int16))
        d = np.minimum(d, 7 - d)
        out.append(np.nonzero((d <= 1).all(axis=1))[0].tolist())
    return out


def exact_union_mis(A, B, want_set=True):
    inter = A & B
    L = sorted(A - B)
    R = sorted(B - A)
    adj = conflicts_between(L, R)
    # Hopcroft-Karp / Kuhn maximum matching
    matchR = [-1] * len(R)
    matchL = [-1] * len(L)

    def dfs(u, seen):
        for v in adj[u]:
            if seen[v]:
                continue
            seen[v] = True
            if matchR[v] == -1 or dfs(matchR[v], seen):
                matchR[v] = u
                matchL[u] = v
                return True
        return False

    m = 0
    for u in range(len(L)):
        if dfs(u, [False] * len(R)):
            m += 1
    size = len(inter) + len(L) + len(R) - m
    if not want_set:
        return size, m, len(inter), len(L), len(R)
    # Konig: alternating reachability from unmatched left vertices
    ZL = [False] * len(L)
    ZR = [False] * len(R)
    stack = [u for u in range(len(L)) if matchL[u] == -1]
    for u in stack:
        ZL[u] = True
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if matchL[u] == v:
                continue  # only unmatched L->R edges
            if not ZR[v]:
                ZR[v] = True
                u2 = matchR[v]
                if u2 != -1 and not ZL[u2]:
                    ZL[u2] = True
                    stack.append(u2)
    # min vertex cover = (L\ZL) union (R cap ZR); MIS = complement in L union R
    chosen = set(inter)
    for i, u in enumerate(L):
        if ZL[i]:
            chosen.add(u)
    for j, v in enumerate(R):
        if not ZR[j]:
            chosen.add(v)
    assert len(chosen) == size, (len(chosen), size)
    ok, info, _ = verify_two_methods(chosen)
    assert ok, info
    return size, m, len(inter), len(L), len(R), chosen


def translated(S, t):
    out = set()
    for p in S:
        c = DIG[p]
        q = [int((c[k] + t[k]) % 7) for k in range(6)]
        out.add(q[0] + 7 * q[1] + 49 * q[2] + 343 * q[3] + 2401 * q[4] + 16807 * q[5])
    return out


def path_relink(A, B, rng, trials=100):
    """Greedy path relinking A -> B. Returns best set seen (includes A, B)."""
    inter = A & B
    L = sorted(A - B)
    R = sorted(B - A)
    adj = conflicts_between(L, R)  # for each L conflict R indices
    # transpose
    radj = [[] for _ in R]
    for i, vs in enumerate(adj):
        for j in vs:
            radj[j].append(i)
    best = set(A)
    best_set = set(A)
    for _ in range(trials):
        # random order of R; maintain remaining L and current chosen set
        # instead of materializing S each step, track selected B points and removed L
        order = list(range(len(R)))
        rng.shuffle(order)
        # dynamic greedy variant half the time: always take zero-blocker if exists
        remaining_L = set(range(len(L)))
        chosen_R = []
        chosen_L = set()
        cur_size = len(inter) + len(L)
        mode = rng.random() < 0.5
        pos = 0
        while pos < len(order):
            if mode:
                # find a remaining R with zero blockers among remaining L
                zero = None
                for j in order[pos:]:
                    if not any(u in remaining_L for u in radj[j]):
                        zero = j
                        break
                if zero is not None:
                    order.remove(zero)
                    order.insert(pos, zero)
            j = order[pos]
            pos += 1
            blockers = [u for u in radj[j] if u in remaining_L]
            for u in blockers:
                remaining_L.discard(u)
                cur_size -= 1
            chosen_R.append(j)
            cur_size += 1
            if cur_size > len(best_set):
                best_set = set(inter)
                for u in remaining_L:
                    best_set.add(L[u])
                for jj in chosen_R:
                    best_set.add(R[jj])
                best = set(best_set)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glob", default=os.path.join(HERE, "witness_d6_M*.json"))
    ap.add_argument("--extra", nargs="*", default=[])
    ap.add_argument("--translations", type=int, default=0)
    ap.add_argument("--relink-trials", type=int, default=50)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--outdir", default=HERE)
    args = ap.parse_args()
    paths = sorted(set(glob.glob(args.glob) + list(args.extra)))
    codes = {}
    for p in paths:
        try:
            S = load_witness(p)
        except Exception as e:
            print("skip", p, e)
            continue
        codes[os.path.basename(p)] = S
    print("loaded", len(codes), "codes:", {k: len(v) for k, v in codes.items()})
    best_M = max(len(v) for v in codes.values())
    rng = random.Random(args.seed)
    names = sorted(codes)

    # pairwise exact MIS
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            A, B = codes[names[i]], codes[names[j]]
            res = exact_union_mis(A, B, want_set=True)
            size, m, nint, nL, nR, chosen = res
            print(f"pair {names[i]} vs {names[j]}: |A|={len(A)} |B|={len(B)} inter={nint} "
                  f"diffs=({nL},{nR}) match={m} => MIS={size}")
            if size > best_M or size > 1120:
                best_M = max(best_M, size)
                path = save_witness(chosen, f"recomb{i}_{j}", args.outdir,
                                    f"exact bipartite MIS of union {names[i]}, {names[j]}")
                print("  SAVED", path, "M=", size)

    # translation recombination
    if args.translations > 0:
        for name in names:
            A = codes[name]
            if len(A) < 1100:
                continue
            for t in range(args.translations):
                tr = tuple(rng.randrange(7) for _ in range(6))
                B = translated(A, tr)
                res = exact_union_mis(A, B, want_set=True)
                size = res[0]
                if size > best_M or size > 1120:
                    best_M = max(best_M, size)
                    path = save_witness(res[-1], f"trans_{name[:12]}_{t}", args.outdir,
                                        f"exact MIS of union {name} and translation {tr}")
                    print("TRANSLATION SAVED", path, "M=", size)
            print("translation batch done", name)

    # path relinking (greedy walk)
    if args.relink_trials > 0:
        for i in range(len(names)):
            for j in range(len(names)):
                if i == j:
                    continue
                A, B = codes[names[i]], codes[names[j]]
                if len(A) < 1100 or len(B) < 1100:
                    continue
                S = path_relink(A, B, rng, trials=args.relink_trials)
                if len(S) > len(A):
                    print(f"relink {names[i]} -> {names[j]} best {len(S)}")
                if len(S) > best_M or len(S) > 1120:
                    best_M = max(best_M, len(S))
                    path = save_witness(S, f"relink_{i}_{j}", args.outdir,
                                        f"greedy path relinking {names[i]} -> {names[j]}")
                    print("RELINK SAVED", path, "M=", len(S))
    print("recombine done best_M=", best_M)


if __name__ == "__main__":
    main()
