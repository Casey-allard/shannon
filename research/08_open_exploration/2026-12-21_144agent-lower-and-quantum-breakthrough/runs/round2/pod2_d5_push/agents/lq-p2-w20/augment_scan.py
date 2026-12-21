#!/usr/bin/env python3
"""Scan a 367-set for (t,t+1)-swap augmentations: remove t points, add t+1."""
import sys, json, time, itertools
import numpy as np
import d5lib as L

def blockers(S):
    Sidx = L.bits_to_np(S)
    cnt = L.conflict_counts(S)
    # blocker lists for vertices with cnt <= 3 (not in S); for s in S blocker is {s}
    cnt = cnt.astype(np.int64)
    b1 = {}   # v -> blocker s (cnt==1, v notin S)
    b2 = {}   # v -> list of two blockers (cnt==2)
    b3 = {}
    Sset = set(int(x) for x in Sidx)
    nz = np.flatnonzero(cnt > 0)
    # For efficiency iterate s and its neighbors
    for s in Sidx:
        nb = L.CNI[int(s)].astype(np.int64)
        for v in nb:
            v = int(v)
            if v == int(s):
                continue
            c = cnt[v]
            if c == 1:
                b1[v] = int(s)
            elif c == 2:
                b2.setdefault(v, []).append(int(s))
            elif c == 3:
                b3.setdefault(v, []).append(int(s))
    return cnt, Sidx, b1, b2, b3

def test_triples(cand, cnb):
    """Find 3 pairwise non-conflicting vertices in cand list; return None or triple."""
    # cand small
    m = len(cand)
    for i in range(m):
        u = cand[i]
        for j in range(i+1, m):
            v = cand[j]
            if (cnb[u] >> v) & 1:
                continue
            for k in range(j+1, m):
                w = cand[k]
                if (cnb[u] >> w) & 1 or (cnb[v] >> w) & 1:
                    continue
                return (u, v, w)
    return None

def scan_23(S, cnb, limit_report=10):
    t0=time.time()
    cnt, Sidx, b1, b2, b3 = blockers(S)
    print("blockers built: cnt1 nonS", len(b1), "cnt2", len(b2), "cnt3", len(b3), "time", round(time.time()-t0,2))
    # U[s] = [s] + cnt1 neighbors of s
    U = {int(s): [int(s)] for s in Sidx}
    for v, s in b1.items():
        U[s].append(v)
    # U_{s,t} for cnt2 vertices
    U2 = {}
    for v, ss in b2.items():
        assert len(ss)==2
        a, b = sorted(ss)
        U2.setdefault((a, b), []).append(v)
    print("U2 keys:", len(U2), "size hist:", np.bincount([len(x) for x in U2.values()])[:10].tolist() if U2 else None)
    found = []
    # pairs with U2 nonempty first
    keys = list(U2.keys())
    # all pairs of S too: iterate all pairs? only pairs where U2 exists OR |U_s|+|U_t|>=3
    bigU = [u for u, lst in U.items() if len(lst) >= 2]
    print("S points with |U_s|>=2:", len(bigU), "sizes", [len(U[u]) for u in bigU])
    # candidate pairs: union of U2 keys and pairs involving bigU
    pairs = set(keys)
    for u in bigU:
        for s in Sidx:
            s = int(s)
            if s != u:
                pairs.add((min(u,s), max(u,s)))
    print("candidate pairs:", len(pairs), "time", round(time.time()-t0,2), flush=True)
    for (a, b) in pairs:
        cand = list(U.get(a, [a])) + list(U.get(b, [b])) + U2.get((a, b), [])
        # remove duplicates
        cand = list(dict.fromkeys(cand))
        if len(cand) < 3:
            continue
        tr = test_triples(cand, cnb)
        if tr is not None:
            found.append((a, b, tr, cand))
            if len(found) >= limit_report:
                break
    print("(2,3) augmentations found:", len(found), "time", round(time.time()-t0,2))
    for f in found[:5]:
        print("  remove", f[0], f[1], "add", f[2], "cand", f[3])
    return found, cnt

if __name__ == "__main__":
    Pts = L.load_seed()
    S = L.pts_to_bitset(Pts)
    cnb = L.get_cnb()
    found, cnt = scan_23(S, cnb)
    if found:
        a, b, tr, cand = found[0]
        Sidx = L.bits_to_np(S)
        rem = {a, b}
        keep = [int(x) for x in Sidx if int(x) not in rem]
        new = keep + list(tr)
        assert len(new) == 368
        Pts2 = np.array([list(map(int, [((i // (7**j)) % 7) for j in range(5)])) for i in new], dtype=np.int64)
        # simpler decode via d5lib
        Pts2 = L.bitset_to_pts(L.bitset_from_indices(new))
        print("new size", len(Pts2), "check:", L.check_independent(Pts2))
        np.savetxt("candidate_d5_M368.txt", Pts2, fmt="%d")
        json.dump({"found": True, "remove": [a, b], "add": list(tr), "cand": cand}, open("augment_result.json", "w"), indent=1)
    else:
        json.dump({"found": False, "pairs_checked": None}, open("augment_result.json", "w"), indent=1)
