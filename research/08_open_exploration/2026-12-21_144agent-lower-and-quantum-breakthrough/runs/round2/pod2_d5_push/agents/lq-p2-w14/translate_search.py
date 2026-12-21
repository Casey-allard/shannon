#!/usr/bin/env python3
"""Round-2 symmetry-reduced search: translation-invariant independent sets in Z7^5.

If S is invariant under translation by nonzero t in Z7^5 (order 7), then S is
the full preimage of an independent set I in the quotient graph Q_t on
Z7^5/<t> ~= Z7^4.  Q_t is a Cayley graph on Z7^4 with connection set
D_t = canonical projection of B = {-1,0,1}^5.  For |I|=k one gets |S|=7k.

Self-conflict-free (no nonzero lambda*t in B) is required for D_t to exclude
inadmissible self-loops; for good t, D_t has 243 elements incl. 0.

Target: |I| >= 53 gives |S| >= 371 > 368 threshold.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D5 = 5
N5 = 7 ** D5


def enc5(v):
    r = 0
    for x in v:
        r = r * 7 + x
    return r


def canon_type(t):
    """Signed-permutation + scalar canonical type of nonzero direction t in Z7^5:
    multiset of nonzero coordinate projective classes in {1,2,3} (abs mod +-),
    up to cyclic rotation (scalar multiplication by 2 or 4)."""
    classes = []
    for x in t:
        x %= 7
        if x == 0:
            continue
        c = min(x, 7 - x)  # in {1,2,3}
        classes.append(c)
    classes.sort()
    if not classes:
        return None
    # rotations multiply class values by 2 mod 7 up to sign: 1->2,2->3,3->1
    def rot(c):
        return 1 if c == 3 else c + 1
    reps = []
    cur = classes[:]
    for _ in range(3):
        reps.append(tuple(sorted(cur)))
        cur = [rot(c) for c in cur]
    return min(reps)


def is_good(t):
    """True iff no nonzero lambda has lambda*t in B={-1,0,1}^5."""
    for lam in range(1, 7):
        if all(((lam * x) % 7) in (0, 1, 6) for x in t):
            return False
    return True


def all_subgroup_representatives():
    """One representative per subgroup of order 7 in Z7^5: normalized first
    nonzero coordinate to 1."""
    reps = []
    for v in itertools.product(range(7), repeat=D5):
        if v == (0,) * D5:
            continue
        first = next(x for x in v if x != 0)
        if first != 1:
            continue
        reps.append(v)
    return reps


def quotient_data(t):
    i0 = next(i for i in range(D5) if t[i] != 0)
    inv = pow(int(t[i0]), -1, 7)
    others = [i for i in range(D5) if i != i0]
    B = list(itertools.product((0, 1, 6), repeat=D5))
    Dset = set()
    for b in B:
        lam = (b[i0] * inv) % 7
        y = tuple((b[j] - lam * t[j]) % 7 for j in others)
        Dset.add(y)
    Dlist = sorted(Dset)
    return i0, others, Dlist


def build_adjacency(t):
    i0, others, Dlist = quotient_data(t)
    coords = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int16)  # (2401,4) lex
    n = len(coords)
    adj = np.zeros((n, n), dtype=bool)
    idx = np.arange(n)
    for d in Dlist:
        shift = (coords + np.array(d, dtype=np.int16)) % 7
        # index of shift row
        sidx = shift[:, 0].astype(np.int32)
        for k in range(1, 4):
            sidx = sidx * 7 + shift[:, k]
        adj[idx, sidx] = True
    # convert rows to python int bitsets
    packed = np.packbits(adj, axis=1, bitorder="little")
    rows = [int.from_bytes(packed[i].tobytes(), "little") for i in range(n)]
    return {"i0": i0, "others": others, "D": Dlist, "rows": rows, "n": n}


def greedy_restarts(rows, n, restarts=300, seed=0, target=None):
    rng = np.random.default_rng(seed)
    best = []
    for r in range(restarts):
        order = rng.permutation(n)
        blocked = 0
        sel = []
        for v in order:
            v = int(v)
            if not ((blocked >> v) & 1):
                sel.append(v)
                blocked |= rows[v]
        if len(sel) > len(best):
            best = sel
            if target is not None and len(best) >= target:
                return best
    return best


def decode_vertex(v):
    x = [0, 0, 0, 0]
    for k in range(3, -1, -1):
        x[k] = v % 7
        v //= 7
    return x


def coset_points(t, i0, others, sel):
    """Return full preimage point list (|S| = 7*len(sel)) in Z7^5."""
    pts = []
    inv = pow(int(t[i0]), -1, 7)
    for v in sel:
        y = decode_vertex(int(v))
        # rep in Z7^5 with coordinate i0 = 0
        base = [0] * D5
        for k, j in enumerate(others):
            base[j] = y[k]
        for lam in range(7):
            p = tuple((base[j] + lam * t[j]) % 7 for j in range(D5))
            pts.append(p)
    return pts


def main():
    target_I = 53
    reps = all_subgroup_representatives()
    # group by canonical type
    types = {}
    for t in reps:
        types.setdefault(canon_type(t), []).append(t)
    print(f"total order-7 subgroups: {len(reps)}; canonical types: {len(types)}", flush=True)
    good_types = {k: v for k, v in types.items() if is_good(v[0])}
    print(f"good types: {len(good_types)}", flush=True)
    rows_out = []
    for k in sorted(good_types, key=lambda z: (len(z), z)):
        ts = good_types[k]
        t = ts[0]
        nsub = len(ts)
        t0 = time.time()
        gdat = build_adjacency(t)
        rows = gdat["rows"]
        best = greedy_restarts(rows, gdat["n"], restarts=120, seed=1, target=target_I)
        dt = time.time() - t0
        row = {"type": list(k), "rep_t": list(t), "num_subgroups": nsub,
               "greedy_best_I": len(best), "target_I": target_I,
               "time": dt}
        print(json.dumps(row), flush=True)
        rows_out.append(row)
        if len(best) >= target_I:
            pts = coset_points(t, gdat["i0"], gdat["others"], best)
            with open(HERE / "translation_candidate.json", "w") as f:
                json.dump({"t": list(t), "I": [int(v) for v in best],
                           "points": [list(p) for p in pts]}, f)
            print("FOUND candidate M=", len(pts), flush=True)
            break
    with open(HERE / "translate_type_scan.json", "w") as f:
        json.dump(rows_out, f, indent=1)


if __name__ == "__main__":
    main()
