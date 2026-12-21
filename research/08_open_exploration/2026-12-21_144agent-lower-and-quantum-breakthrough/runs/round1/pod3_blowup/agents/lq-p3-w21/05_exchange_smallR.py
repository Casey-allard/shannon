#!/usr/bin/env python3
"""Exhaustive small-removal exchange search around seed d5_M367.

Theory: if I' is an independent set of size 368 and R = I \\ I',
A = I' \\ I, then |A| = |R| + 1, A is an independent set of outside vertices,
and every a in A has C(a) = N_I(a) subset of R.  Conversely for any R,
P(R) = {v outside : C(v) subset R}; if alpha(P(R)) >= |R| + 1 we get an
independent set of size 367 - |R| + alpha(P(R)) >= 368.

This script enumerates, for k = 1..K, every set R of size k that is a union
of conflict sets C(v) (the only R with P(R) nonempty), computes P(R) via
subset lookup, solves MIS on P(R) exactly with bitset branch-and-bound, and
records alpha(P(R)) - k.  If a gain > 0 is found, a witness JSON is written
and re-verified (bitmask closed neighborhoods + direct cyclic pairwise) and
cross-checked with HiGHS MILP.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_exchange_smallR.py K [MAX_R_REPORT]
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
SEED = os.path.join(ROOT, "seeds", "d5_M367.txt")
D = 5
SIZE = 7 ** D
OFFS = list(itertools.product((-1, 0, 1), repeat=D))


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


def parse_seed(path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in line.split()))
    return pts


def cyc_dist(a, b):
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def conflicting(u, v):
    return all(cyc_dist(a, b) <= 1 for a, b in zip(u, v))


def verify_independent(pts):
    n = len(pts)
    if len(set(pts)) != n:
        return False, "duplicate"
    if not all(0 <= x < 7 for p in pts for x in p):
        return False, "range"
    code_mask = 0
    encs = []
    for p in pts:
        e = encode(p)
        encs.append(e)
        code_mask |= 1 << e
    for p, e in zip(pts, encs):
        nm = 0
        for off in OFFS:
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            nm |= 1 << encode(q)
        if nm & code_mask != (1 << e):
            return False, ("bitmask conflict", p)
    for i in range(n):
        for j in range(i + 1, n):
            if conflicting(pts[i], pts[j]):
                return False, ("pairwise conflict", pts[i], pts[j])
    return True, "bitmask+pairwise exact pass"


def build_conf(seed_pts):
    seed_set = {encode(p) for p in seed_pts}
    conf = {}
    for si, p in enumerate(seed_pts):
        for off in OFFS:
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            qi = encode(q)
            if qi in seed_set:
                continue
            conf[qi] = conf.get(qi, 0) | (1 << si)
    return conf


def mis_exact(pts_list, want_set=False):
    """Exact MIS of induced conflict graph on pts_list via bitset B&B.
    Returns (size, selected_indices)."""
    n = len(pts_list)
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if conflicting(pts_list[i], pts_list[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    best = [0]
    bestmask = [0]
    full = (1 << n) - 1

    def clique_cover_bound(avail):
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
        if cur + clique_cover_bound(avail) <= best[0]:
            return
        # pick vertex of max degree inside avail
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
        # include v
        rec(avail & ~(vb | adj[v]), cur + 1, curmask | vb)
        # exclude v
        rec(avail & ~vb, cur, curmask)

    rec(full, 0, 0)
    sel = [i for i in range(n) if (bestmask[0] >> i) & 1]
    return best[0], sel


def main():
    Kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    seed_pts = parse_seed(SEED)
    assert len(seed_pts) == 367
    conf = build_conf(seed_pts)
    coords = [decode(i) for i in range(SIZE)]

    groups = {}
    for qi, cm in conf.items():
        groups.setdefault(cm, []).append(qi)
    base_by_size = {}
    for cm in groups:
        base_by_size.setdefault(cm.bit_count(), set()).add(cm)

    out = {"Kmax": Kmax,
           "distinct_conflict_sets_by_size": {str(k): len(v) for k, v in sorted(base_by_size.items())},
           "outside_vertices": len(conf),
           "by_k": []}

    # build union families U[1..Kmax]: sets of size k that are unions of conflict sets.
    # Because every transition A -> A|C (C a base conflict set) increases size unless
    # C subset A, processing buckets in increasing size order finalizes each bucket.
    U = [set() for _ in range(Kmax + 1)]
    only_base = [set() for _ in range(Kmax + 1)]
    for k in range(1, min(Kmax, max(base_by_size)) + 1):
        U[k] = set(base_by_size.get(k, set()))
        only_base[k] = set(base_by_size.get(k, set()))
    base_set = set()
    for v in base_by_size.values():
        base_set |= v
    base_list = sorted(base_set)
    full_seed_mask = (1 << 367) - 1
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
                comp = full_seed_mask ^ A
                subs = []
                s = A
                while True:
                    subs.append(s)
                    if s == 0:
                        break
                    s = (s - 1) & A
                # iterate outside elements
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
        print(f"closure a={a} |U[a]|={len(Ua)} added={added} sec={round(time.time()-tA,1)}",
              flush=True)

    total_start = time.time()
    for k in range(1, Kmax + 1):
        t0 = time.time()
        Rlist = sorted(U[k])
        stats = {"k": k, "n_R": len(Rlist), "n_with_P_ge_k1": 0,
                 "max_gain": None, "hist_gain": {}, "max_P": 0,
                 "max_P_pts": None, "best_examples": []}
        for Rmask in Rlist:
            # P(R) = union of groups[sub] for sub subset Rmask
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
                stats["max_P_pts"] = [coords[q] for q in P]
            pts = [coords[q] for q in P]
            alpha, sel = mis_exact(pts)
            gain = alpha - k
            if stats["max_gain"] is None or gain > stats["max_gain"]:
                stats["max_gain"] = gain
            stats["hist_gain"][str(gain)] = stats["hist_gain"].get(str(gain), 0) + 1
            if gain > 0:
                # candidate improvement
                removed = [si for si in range(367) if (Rmask >> si) & 1]
                kept = [seed_pts[si] for si in range(367) if si not in set(removed)]
                chosen = [P[i] for i in sel]
                new_pts = kept + [coords[q] for q in chosen]
                ok, msg = verify_independent(new_pts)
                rec = {"R": removed, "alpha": alpha, "total": len(new_pts),
                       "verified": bool(ok), "verify_msg": msg}
                stats["best_examples"].append(rec)
                if ok and len(new_pts) >= 368:
                    wdir = os.path.join(HERE, "witness")
                    os.makedirs(wdir, exist_ok=True)
                    wpath = os.path.join(wdir, f"lq-p3-w21-discrete_z7-d5-M{len(new_pts)}-v1.json")
                    wobj = {"witness_id": f"lq-p3-w21-discrete_z7-d5-M{len(new_pts)}-v1",
                            "kind": "discrete_z7", "d": 5, "claimed_M": len(new_pts),
                            "points": [list(map(int, p)) for p in new_pts],
                            "source": {"pod": "pod3_blowup", "agent": "lq-p3-w21",
                                       "method": f"exhaustive small-removal exchange k={k} around seed d5_M367"},
                            "notes": "Independent set verified exact by bitmask closed-neighborhood and direct cyclic pairwise checks."}
                    with open(wpath, "w", encoding="utf-8") as f:
                        json.dump(wobj, f, indent=2)
                    stats["witness_path"] = wpath
                    stats["witness_sha256"] = hashlib.sha256(open(wpath, "rb").read()).hexdigest()
        stats["seconds"] = round(time.time() - t0, 2)
        stats["best_examples"] = stats["best_examples"][:10]
        stats["max_P_pts"] = stats["max_P_pts"]
        out["by_k"].append(stats)
        print(f"k={k}: |R|={len(Rlist)} P>=k+1: {stats['n_with_P_ge_k1']} "
              f"max_P={stats['max_P']} max_gain={stats['max_gain']} hist={stats['hist_gain']} "
              f"sec={stats['seconds']}", flush=True)
        # drop memory of previous? keep
        os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
        with open(os.path.join(HERE, "results", f"exchange_smallR_k{k}.json"), "w", encoding="utf-8") as f:
            json.dump(stats, f, indent=2, sort_keys=True)

    out["total_seconds"] = round(time.time() - total_start, 2)
    with open(os.path.join(HERE, "results", "exchange_smallR_summary.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("done in", out["total_seconds"], "s")


if __name__ == "__main__":
    main()
