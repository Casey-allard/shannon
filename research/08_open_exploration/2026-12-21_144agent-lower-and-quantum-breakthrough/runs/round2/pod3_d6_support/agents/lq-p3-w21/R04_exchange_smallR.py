#!/usr/bin/env python3
"""Exhaustive small-removal exchange search around d=6 M=1120 base witness.

For R subset of seed vertices: P(R) = {v outside : C(v) subset R}.  If
alpha(P(R)) >= |R|+1 then removing R and adding an independent set in P(R)
gives an independent set of size 1120 - |R| + alpha(P(R)) > 1120.
Candidate R of size k are exactly the size-k unions of conflict sets C(v).

Usage: R04_exchange_smallR.py KMAX
Writes results/exchange_smallR_k{k}.json and witness JSON if improvement.
"""
import itertools
import json
import os
import sys
import time
import hashlib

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


def cyc_dist(a, b):
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def conflicting(u, v):
    return all(cyc_dist(int(a), int(b)) <= 1 for a, b in zip(u, v))


def load_pts():
    with open(BASE, "r", encoding="utf-8") as f:
        w = json.load(f)
    return [tuple(int(x) for x in p) for p in w["points"]]


def build_data(pts):
    M = len(pts)
    pts_arr = np.array(pts, dtype=np.int16)
    idx = np.arange(SIZE, dtype=np.int64)
    coords = np.empty((SIZE, D), dtype=np.int8)
    tmp = idx.copy()
    for j in range(D - 1, -1, -1):
        coords[:, j] = (tmp % 7).astype(np.int8)
        tmp //= 7
    encs = [encode(p) for p in pts]
    seed_set = set(encs)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)
    nb_idx = ((pts_arr[:, None, :].astype(np.int16) + offs[None, :, :]) % 7).astype(np.int64)
    nb_idx = (nb_idx * W[None, None, :]).sum(axis=2)
    cm = {}
    for si in range(M):
        bit = 1 << si
        for q in nb_idx[si]:
            q = int(q)
            if q in seed_set:
                continue
            cm[q] = cm.get(q, 0) | bit
    return pts, coords, encs, cm


def verify(pts):
    n = len(pts)
    if len(set(pts)) != n:
        return False, "duplicate"
    if not all(0 <= x < 7 for p in pts for x in p):
        return False, "range"
    # bitmask closed neighborhoods via precomputed per-coordinate masks
    idx = np.arange(SIZE, dtype=np.int64)
    coords = np.empty((SIZE, D), dtype=np.int8)
    tmp = idx.copy()
    for j in range(D - 1, -1, -1):
        coords[:, j] = (tmp % 7).astype(np.int8)
        tmp //= 7
    BM = [[0] * 7 for _ in range(D)]
    for j in range(D):
        for v in range(7):
            bits = np.zeros(SIZE, dtype=np.uint8)
            bits[np.flatnonzero(coords[:, j] == v)] = 1
            BM[j][v] = int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")
    BIT = [[BM[j][(x - 1) % 7] | BM[j][x] | BM[j][(x + 1) % 7] for x in range(7)] for j in range(D)]
    encs = [encode(p) for p in pts]
    code_mask = 0
    for e in encs:
        code_mask |= 1 << e
    for p, e in zip(pts, encs):
        nm = BIT[0][p[0]]
        for j in range(1, D):
            nm &= BIT[j][p[j]]
        if (nm & code_mask) != (1 << e):
            return False, ("bitmask conflict", p)
    pa = np.array(pts, dtype=np.int32)
    maxd = np.zeros((n, n), dtype=np.int8)
    for j in range(D):
        diff = np.abs(pa[:, j][:, None] - pa[:, j][None, :])
        diff = np.minimum(diff, 7 - diff)
        np.maximum(maxd, diff.astype(np.int8), out=maxd)
    offd = ~np.eye(n, dtype=bool)
    if int(maxd[offd].min()) < 2:
        return False, "direct cyclic conflict"
    return True, "bitmask+pairwise exact pass"


def mis_exact(pts_list):
    n = len(pts_list)
    if n == 0:
        return 0, []
    adj = [0] * n
    for i in range(n):
        ui = pts_list[i]
        for j in range(i + 1, n):
            if conflicting(ui, pts_list[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    best = [0]
    bestmask = [0]

    def cover_bound(avail):
        cnt = 0
        rem = avail
        while rem:
            vbit = rem & -rem
            v = vbit.bit_length() - 1
            clique = vbit
            cand = rem & adj[v]
            while cand:
                wbit = cand & -cand
                w = wbit.bit_length() - 1
                clique |= wbit
                cand &= adj[w]
            rem &= ~clique
            cnt += 1
        return cnt

    def rec(avail, cur, curmask):
        if cur + avail.bit_count() <= best[0]:
            return
        if avail == 0:
            if cur > best[0]:
                best[0] = cur
                bestmask[0] = curmask
            return
        if cur + cover_bound(avail) <= best[0]:
            return
        a = avail
        v = -1
        vd = -1
        while a:
            vb = a & -a
            i = vb.bit_length() - 1
            d = (adj[i] & avail).bit_count()
            if d > vd:
                vd = d
                v = i
            a ^= vb
        vb = 1 << v
        rec(avail & ~(vb | adj[v]), cur + 1, curmask | vb)
        rec(avail & ~vb, cur, curmask)

    rec((1 << n) - 1, 0, 0)
    sel = [i for i in range(n) if (bestmask[0] >> i) & 1]
    return best[0], sel


def save_witness(new_pts, method):
    n = len(new_pts)
    os.makedirs(os.path.join(HERE, "witness"), exist_ok=True)
    wpath = os.path.join(HERE, "witness", f"lq-p3-w21-discrete_z7-d6-M{n}-v1.json")
    wobj = {"witness_id": f"lq-p3-w21-discrete_z7-d6-M{n}-v1", "kind": "discrete_z7", "d": 6,
            "claimed_M": n, "points": [list(map(int, p)) for p in new_pts],
            "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w21", "method": method},
            "notes": "Independent set verified by two exact methods in this directory."}
    with open(wpath, "w", encoding="utf-8") as f:
        json.dump(wobj, f, indent=2)
    with open(wpath, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    return wpath, sha


def main():
    Kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    t0 = time.time()
    pts = load_pts()
    M = len(pts)
    assert M == 1120
    pts, coords, encs, cm = build_data(pts)
    print("built data", round(time.time() - t0, 2), "s", flush=True)
    groups = {}
    for qi, mask in cm.items():
        groups.setdefault(mask, []).append(qi)
    base_by_size = {}
    for mask in groups:
        base_by_size.setdefault(mask.bit_count(), set()).add(mask)
    base_set = set(groups.keys())
    base_list = sorted(base_set)
    print("distinct conflict sets by size:", {k: len(v) for k, v in sorted(base_by_size.items())}, flush=True)

    # union families U[k] of size k (unions of conflict sets)
    U = [set() for _ in range(Kmax + 1)]
    for k in range(1, min(Kmax, max(base_by_size)) + 1):
        U[k] = set(base_by_size.get(k, set()))
    full_mask = (1 << M) - 1
    for a in range(1, Kmax + 1):
        tA = time.time()
        Ua = sorted(U[a])
        added = 0
        if a <= Kmax - 2:
            for A in Ua:
                for C in base_list:
                    Uc = A | C
                    bc = Uc.bit_count()
                    if bc <= Kmax and Uc not in U[bc]:
                        U[bc].add(Uc)
                        added += 1
        elif a == Kmax - 1:
            for A in Ua:
                comp = full_mask ^ A
                subs = []
                s = A
                while True:
                    subs.append(s)
                    if s == 0:
                        break
                    s = (s - 1) & A
                xb_list = []
                c = comp
                while c:
                    xb = c & -c
                    xb_list.append(xb)
                    c ^= xb
                for S in subs:
                    for xb in xb_list:
                        if (S | xb) in base_set:
                            Uc = A | xb
                            if Uc not in U[a + 1]:
                                U[a + 1].add(Uc)
                                added += 1
        print(f"closure a={a} |U[a]|={len(Ua)} added={added} sec={round(time.time()-tA,1)}", flush=True)

    summary = {"Kmax": Kmax, "base_M": M, "by_k": []}
    best_total = M
    for k in range(1, Kmax + 1):
        tk = time.time()
        stats = {"k": k, "n_R": len(U[k]), "n_with_P_ge_k1": 0, "max_P": 0,
                 "max_gain": None, "hist_gain": {}, "positive": []}
        for Rmask in sorted(U[k]):
            P = []
            sub = Rmask
            while sub:
                g = groups.get(sub)
                if g:
                    P.extend(g)
                sub = (sub - 1) & Rmask
            if len(P) < k + 1:
                continue
            stats["n_with_P_ge_k1"] += 1
            if len(P) > stats["max_P"]:
                stats["max_P"] = len(P)
            ptsP = [tuple(int(x) for x in coords[q]) for q in P]
            alpha, sel = mis_exact(ptsP)
            gain = alpha - k
            if stats["max_gain"] is None or gain > stats["max_gain"]:
                stats["max_gain"] = gain
            stats["hist_gain"][str(gain)] = stats["hist_gain"].get(str(gain), 0) + 1
            if gain > 0:
                removed = [si for si in range(M) if (Rmask >> si) & 1]
                kept = [pts[si] for si in range(M) if si not in set(removed)]
                new_pts = kept + [ptsP[i] for i in sel]
                ok, msg = verify(new_pts)
                rec = {"removed_seed_ids": removed, "alpha": alpha, "total": len(new_pts),
                       "verified": bool(ok), "verify_msg": msg}
                stats["positive"].append(rec)
                if ok and len(new_pts) > M:
                    wpath, sha = save_witness(new_pts, f"exhaustive small-removal exchange k={k} around d6 M=1120 base")
                    rec["witness_path"] = wpath
                    rec["witness_sha256"] = sha
                    best_total = max(best_total, len(new_pts))
                    print("*** NEW WITNESS M=", len(new_pts), wpath, sha, flush=True)
        stats["seconds"] = round(time.time() - tk, 2)
        summary["by_k"].append(stats)
        print(f"k={k}: |R|={stats['n_R']} P>=k+1: {stats['n_with_P_ge_k1']} max_P={stats['max_P']} "
              f"max_gain={stats['max_gain']} hist={stats['hist_gain']} sec={stats['seconds']}", flush=True)
        with open(os.path.join(HERE, "results", f"exchange_smallR_k{k}.json"), "w", encoding="utf-8") as f:
            json.dump(stats, f, indent=2, sort_keys=True)
    summary["best_total"] = best_total
    summary["seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, "results", "exchange_smallR_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
    print("done best_total=", best_total, "seconds=", summary["seconds"])


if __name__ == "__main__":
    main()
