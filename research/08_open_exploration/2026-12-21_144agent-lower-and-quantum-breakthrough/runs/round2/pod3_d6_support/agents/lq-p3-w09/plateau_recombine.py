#!/usr/bin/env python3
"""Sample distinct M=1120 plateau states by exact sideways LNS moves, then test
all pairs by exact bipartite maximum independent set of their union (and a few
random path-relinking walks).  Any >1120 result is saved + verified.
"""
import argparse
import json
import os
import random
import sys
import time

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

import d6_lns as D
from d6_lns import N, HERE, save_witness, verify_two_methods


def union_mis_fast(A, B):
    inter = A & B
    L = sorted(A - B)
    R = sorted(B - A)
    nL, nR = len(L), len(R)
    if nL == 0 or nR == 0:
        chosen = set(inter) | set(L) | set(R)
        return len(chosen), chosen, (nL, nR, 0)
    Qa = np.array(R, dtype=np.int64)
    rows = []
    cols = []
    for ii, p in enumerate(L):
        d = np.abs(D.DIG[Qa].astype(np.int16) - D.DIG[p].astype(np.int16))
        d = np.minimum(d, 7 - d)
        nb = np.nonzero((d <= 1).all(axis=1))[0]
        rows.extend([ii] * len(nb))
        cols.extend(int(j) for j in nb)
    if rows:
        g = coo_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(nL, nR)).tocsr()
        ml = maximum_bipartite_matching(g, perm_type="column")
    else:
        g = coo_matrix((nL, nR), dtype=np.int8).tocsr()
        ml = -np.ones(nL, dtype=int)
    m = int((ml >= 0).sum())
    size = len(inter) + nL + nR - m
    # alternating reachability from unmatched left
    adj = [[] for _ in range(nL)]
    for u, v in zip(rows, cols):
        adj[u].append(v)
    mr = [-1] * nR
    for u, v in enumerate(ml):
        if v >= 0:
            mr[v] = u
    ZL = [False] * nL
    ZR = [False] * nR
    stack = [u for u in range(nL) if ml[u] < 0]
    for u in stack:
        ZL[u] = True
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if ml[u] == v:
                continue
            if not ZR[v]:
                ZR[v] = True
                u2 = mr[v]
                if u2 != -1 and not ZL[u2]:
                    ZL[u2] = True
                    stack.append(u2)
    chosen = set(inter)
    for i, u in enumerate(L):
        if ZL[i]:
            chosen.add(u)
    for j, v in enumerate(R):
        if not ZR[j]:
            chosen.add(v)
    assert len(chosen) == size, (len(chosen), size)
    return size, chosen, (nL, nR, m)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default="../../common/base/witness_d6_M1120.json")
    ap.add_argument("--time", type=float, default=30.0)
    ap.add_argument("--snaps", type=int, default=60)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tag", default="plateau")
    ap.add_argument("--outdir", default=HERE)
    args = ap.parse_args()
    with open(args.start, encoding="utf-8") as fh:
        o = json.load(fh)
    idxs = D.encode_pts(o["points"])
    rng = random.Random(args.seed)
    nprng = np.random.default_rng(args.seed)
    st = D.State(idxs)
    snaps = [frozenset(st.S)]
    seen = {frozenset(st.S)}
    t0 = time.time()
    acc = 0
    it = 0
    while time.time() - t0 < args.time and len(snaps) < args.snaps and it < 400000:
        it += 1
        Sset = st.S
        if rng.random() < 0.6:
            v = -1
            for _ in range(40):
                cand = int(nprng.integers(0, N))
                if 2 <= int(st.cnt[cand]) <= 9:
                    v = cand
                    break
            if v < 0:
                continue
            R = [int(x) for x in D.nbrs(v) if int(x) in Sset]
            force = v if rng.random() < 0.5 else -1
        else:
            k = rng.randint(2, 24)
            k = min(k, len(Sset))
            R = [int(x) for x in nprng.choice(np.fromiter(Sset, dtype=np.int64), size=k, replace=False)]
            force = -1
        if not R:
            continue
        rlen = len(R)
        st.remove(R)
        I = D.greedy_refill(st.cnt, nprng, force=force, tries=1)
        if len(I) == rlen:
            st.add(I)
            acc += 1
            if len(snaps) < args.snaps and acc % 25 == 0:
                fs = frozenset(st.S)
                if fs not in seen:
                    seen.add(fs)
                    snaps.append(fs)
        else:
            st.add(R)
        if it % 20000 == 0:
            print(f"it={it} acc={acc} snaps={len(snaps)} t={time.time()-t0:.1f}", flush=True)
    print(f"sampled {len(snaps)} distinct M=1120 states in {time.time()-t0:.1f}s (acc={acc} it={it})", flush=True)
    best_size = 1120
    best_set = None
    n = len(snaps)
    for i in range(n):
        for j in range(i + 1, n):
            sz, chosen, stats = union_mis_fast(set(snaps[i]), set(snaps[j]))
            if sz > best_size:
                print("PAIR GAIN", i, j, sz, stats, flush=True)
                ok, info, _ = verify_two_methods(chosen)
                assert ok, info
                best_size = sz
                best_set = chosen
                path = save_witness(chosen, f"{args.tag}_{i}_{j}", args.outdir,
                                    f"exact MIS of union of two plateau states #{i},#{j}")
                print("SAVED", path, "M=", sz, flush=True)
    print("plateau pair recombination max =", best_size, flush=True)
    if best_set is not None:
        with open(os.path.join(args.outdir, f"plateau_best_{args.tag}.json"), "w", encoding="utf-8") as fh:
            json.dump({"best_M": best_size, "method": "plateau pair exact MIS"}, fh)


if __name__ == "__main__":
    main()
