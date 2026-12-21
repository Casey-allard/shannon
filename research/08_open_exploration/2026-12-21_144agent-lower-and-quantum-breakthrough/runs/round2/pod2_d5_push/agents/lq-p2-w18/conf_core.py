#!/usr/bin/env python3
"""Exact conflict structure for Z_7^5 independent sets (d=5). Discovery-only."""
from __future__ import annotations
import itertools, json, os, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEED_PATH = CAMPAIGN / "seeds" / "d5_M367.txt"
TOOLS_DIR = CAMPAIGN / "runs" / "round2" / "pod2_d5_push" / "tools"

POW = (7 ** np.arange(5, dtype=np.int64))
# all 5D vertices in coordinate order matching base-7 encoding (index = enc)
ALL_COORDS = np.zeros((7 ** 5, 5), dtype=np.int64)
_t = np.arange(7 ** 5, dtype=np.int64)
for _j in range(5):
    ALL_COORDS[:, _j] = _t % 7
    _t = _t // 7
NB = 3 ** 5
B_OFFSETS = np.array(list(itertools.product([-1, 0, 1], repeat=5)), dtype=np.int64)  # centered
B_OFFSETS_MOD = B_OFFSETS % 7


def enc(coords):
    return np.asarray(coords, dtype=np.int64) @ POW


def coords_of(encs):
    encs = np.asarray(encs, dtype=np.int64)
    out = np.zeros((len(encs), 5), dtype=np.int64)
    t = encs.copy()
    for j in range(5):
        out[:, j] = t % 7
        t = t // 7
    return out


def load_seed():
    sys.path.insert(0, str(TOOLS_DIR))
    import pod2_exact as PE
    pts = PE.load_points_txt(str(SEED_PATH), d=5)
    return np.array(pts, dtype=np.int64)


def conflict_counts(Scoords):
    """counts[v] = #{(s,b): s in S, b in B, v = s+b}; includes self for v in S."""
    counts = np.zeros(7 ** 5, dtype=np.int16)
    for s in Scoords:
        idx = enc((s % 7 + B_OFFSETS_MOD) % 7)
        counts[idx] += 1
    return counts


def build_blockers(Scoords, S_encs, threshold=None):
    """blockers[v] = list of seed indices i with v - S[i] in B (closed cube).
    Only defined for v outside S (for v in S self is included)."""
    nb = {int(v): [] for v in enc(Scoords)}
    # Instead return dict only for outside vertices
    out = {}
    SE = [int(x) for x in S_encs]
    Sset = set(SE)
    for i, s in enumerate(Scoords):
        idx = enc((s % 7 + B_OFFSETS_MOD) % 7)
        for v in idx:
            v = int(v)
            if v in Sset:
                continue
            if threshold is not None:
                # caller filters later
                pass
            out.setdefault(v, []).append(i)
    return out


def outside_hist(counts, S_encs):
    Sset = np.zeros(7 ** 5, dtype=bool)
    Sset[S_encs] = True
    ho = counts[~Sset]
    vals, freq = np.unique(ho, return_counts=True)
    return {int(v): int(f) for v, f in zip(vals, freq)}


if __name__ == "__main__":
    S = load_seed()
    S_encs = enc(S)
    sys.path.insert(0, str(TOOLS_DIR))
    import pod2_exact as PE
    v = PE.verify_discrete(S.tolist(), 5)
    print("seed verify:", json.dumps(v))
    counts = conflict_counts(S)
    hist = outside_hist(counts, S_encs)
    print("outside conflict histogram:", json.dumps(hist))
    print("sum outside:", sum(hist.values()), "expected", 7 ** 5 - len(S))
    # blockers restricted to counts<=3
    bl = build_blockers(S, S_encs)
    low = []
    for vv, lst in bl.items():
        c = int(counts[vv])
        if c <= 3:
            low.append((vv, c, lst))
    low.sort(key=lambda x: (x[1], x[0]))
    print("num outside with count<=3:", len(low))
    for vv, c, lst in low:
        if c <= 1:
            print("v=", vv, "coords=", coords_of([vv])[0].tolist(), "count=", c,
                  "blockers(seed idx)=", lst,
                  "blocker coords=", [S[i].tolist() for i in lst])
