#!/usr/bin/env python3
"""Shared helpers for d=6 Z7^6 exact exchange / fiber census (lq-p3-w19 Round 2)."""
import itertools
import json
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "common" / "base" / "witness_d6_M1120.json"
CACHE = HERE / "groups_le5.json"
D = 6
N = 7 ** D
W7 = [7 ** (D - 1 - i) for i in range(D)]
OFFSETS = list(itertools.product((-1, 0, 1), repeat=D))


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


def load_base_points():
    doc = json.loads(BASE.read_text())
    pts = [tuple(int(x) for x in p) for p in doc["points"]]
    assert len(pts) == 1120 and len(set(pts)) == 1120
    return pts


def conflict(p, q):
    for a, b in zip(p, q):
        dl = abs(a - b) % 7
        if 2 <= dl <= 5:
            return False
    return True


def build_groups(maxk=5, verbose=True):
    """Return dict seed-ordinal bitmask -> list of outside vertex indices,
    for every outside vertex with <= maxk conflicts with the base seed."""
    if CACHE.exists():
        raw = json.loads(CACHE.read_text())
        if raw.get("maxk", 0) >= maxk:
            groups = {int(k): v for k, v in raw["groups"].items()}
            if verbose:
                print(f"loaded groups cache {CACHE.name}: {len(groups)} masks", flush=True)
            return groups
    pts = load_base_points()
    idxs = [encode(p) for p in pts]
    idxset = set(idxs)
    sig = [0] * N
    for i, p in enumerate(pts):
        bit = 1 << i
        for off in OFFSETS:
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            sig[encode(q)] |= bit
    groups = defaultdict(list)
    for v in range(N):
        if v in idxset:
            continue
        s = sig[v]
        if s.bit_count() <= maxk:
            groups[s].append(v)
    groups = dict(groups)
    CACHE.write_text(json.dumps({"maxk": maxk,
                                 "groups": {str(k): v for k, v in groups.items()}}))
    if verbose:
        print(f"built+saved groups cache: {len(groups)} masks", flush=True)
    return groups


def bits_to_idx(mask):
    out = []
    while mask:
        b = mask & -mask
        out.append(b.bit_length() - 1)
        mask ^= b
    return out


def pool_for_mask(mask, groups):
    p = []
    m = mask
    while True:
        if m in groups:
            p.extend(groups[m])
        if m == 0:
            break
        m = (m - 1) & mask
    return p


def verify_two_methods(points):
    """(i) bitset/box: selected-in-N[p] count == 1 for every p;
    (ii) direct pairwise cyclic Chebyshev >= 2."""
    pts = [tuple(int(x) for x in p) for p in points]
    assert len(pts) == len(set(pts))
    d = len(pts[0])
    Nloc = 7 ** d
    assert all(len(p) == d and all(0 <= x < 7 for x in p) for p in pts)
    sel = bytearray(Nloc)
    def enc(p):
        v = 0
        for x in p:
            v = v * 7 + x
        return v
    for p in pts:
        sel[enc(p)] = 1
    box_ok = True
    for p in pts:
        cnt = 0
        for off in itertools.product((-1, 0, 1), repeat=d):
            q = tuple((p[k] + off[k]) % 7 for k in range(d))
            if sel[enc(q)]:
                cnt += 1
        if cnt != 1:
            box_ok = False
            break
    pair_ok = True
    mincheb = 99
    for i in range(len(pts)):
        a = pts[i]
        for j in range(i + 1, len(pts)):
            b = pts[j]
            cheb = 0
            for x, y in zip(a, b):
                dl = abs(x - y) % 7
                cd = dl if dl <= 3 else 7 - dl
                if cd > cheb:
                    cheb = cd
            if cheb < mincheb:
                mincheb = cheb
            if cheb < 2:
                pair_ok = False
                break
        if not pair_ok:
            break
    return box_ok, pair_ok, mincheb


def max_indep_bnb(pts):
    """Exact maximum independent set on conflict graph of list pts.
    Branch-and-bound on complement graph with greedy-coloring bound.
    Returns (alpha, chosen_pts)."""
    n = len(pts)
    if n == 0:
        return 0, []
    adjc = [0] * n
    for i in range(n):
        pi = pts[i]
        m = 0
        for j in range(n):
            if i == j:
                continue
            if not conflict(pi, pts[j]):
                m |= 1 << j
        adjc[i] = m
    best_size = 0
    best_mask = 0

    def expand(Rsize, Rmask, P):
        nonlocal best_size, best_mask
        if P == 0:
            if Rsize > best_size:
                best_size = Rsize
                best_mask = Rmask
            return
        order = []
        bounds = []
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(color)
                uncolored &= ~b
                avail &= ~b & ~adjc[v]
        for i in range(len(order) - 1, -1, -1):
            if Rsize + bounds[i] <= best_size:
                return
            v = order[i]
            bv = 1 << v
            newP = P & adjc[v]
            if newP:
                expand(Rsize + 1, Rmask | bv, newP)
            else:
                if Rsize + 1 > best_size:
                    best_size = Rsize + 1
                    best_mask = Rmask | bv
            P &= ~bv

    expand(0, 0, (1 << n) - 1)
    chosen = [pts[i] for i in range(n) if (best_mask >> i) & 1]
    return best_size, chosen
