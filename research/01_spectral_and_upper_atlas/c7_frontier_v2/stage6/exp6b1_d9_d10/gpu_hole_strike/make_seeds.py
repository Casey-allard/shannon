#!/usr/bin/env python3
"""Build 10D seed witnesses (int32 base-7 ids, coord0 most significant) for the ILS strike."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from c7lib import *

OUT = Path(os.path.dirname(os.path.abspath(__file__))) / "seeds"
OUT.mkdir(exist_ok=True)
T = STAGE5 / "track1a_q2"
L = {k: load_ids(T / f"base_{k}.txt") for k in "BNADOHV"}


def sep(P, Q):
    """True iff no p in P, q in Q with p ~= q (closed)."""
    mark = np.zeros(N5, dtype=bool)
    mark[closed_nbhd_ids(P).ravel()] = True
    return not mark[Q].any()


def rect_union(pairs):
    ids = [(P[:, None] * N5 + Q[None, :]).ravel() for P, Q in pairs]
    for i in range(len(pairs)):
        for j in range(i + 1, len(pairs)):
            (P1, Q1), (P2, Q2) = pairs[i], pairs[j]
            assert sep(P1, P2) or sep(Q1, Q2), (i, j)
    for P, Q in pairs:
        assert is_indep(P) and is_indep(Q)
    allids = np.concatenate(ids)
    assert len(np.unique(allids)) == len(allids)
    return np.sort(allids).astype(np.int32)


def save(name, ids):
    ids.tofile(OUT / f"{name}.i32")
    print(name, len(ids), flush=True)


# C2_S3B record: B*B, N*V, A*H, D*V, H*D, V*N, V*A  (try sigma variants A<->D on either side)
C2 = [("B", "B"), ("N", "V"), ("A", "H"), ("D", "V"), ("H", "D"), ("V", "N"), ("V", "A")]
sig = {"A": "D", "D": "A"}
best = None
for s1 in (0, 1):
    for s2 in (0, 1):
        pairs = [(L[sig.get(u, u) if s1 else u], L[sig.get(v, v) if s2 else v]) for u, v in C2]
        try:
            ids = rect_union(pairs)
        except AssertionError:
            continue
        print("C2 variant", s1, s2, len(ids))
        if best is None or len(ids) > len(best):
            best = ids
save("C2rec", best)
X = {k: load_ids(k) for k in ("ref367", "C367_B", "WIT_CAL5")}
save("refxref", rect_union([(X["ref367"], X["ref367"])]))
save("refxC367B", rect_union([(X["ref367"], X["C367_B"])]))
save("C367BxCAL5", rect_union([(X["C367_B"], X["WIT_CAL5"])]))
