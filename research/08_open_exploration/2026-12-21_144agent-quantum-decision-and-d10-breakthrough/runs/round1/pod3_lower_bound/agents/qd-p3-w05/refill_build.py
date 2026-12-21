#!/usr/bin/env python3
"""Build and cache exact per-coset allowed sets A_u for all 738 used first-layer
cosets of the d10 seed.  Output: coset_allowed.npz (u indices, seed sizes,
allowed masks packed as uint8 bits).  Independent recomputation of lead's
allowed counts."""
import itertools
import json
import time
from pathlib import Path
import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"
D5 = list(itertools.product((-1, 0, 1), repeat=5))


def enc(p):
    return ((((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]) * 7 + p[4])


def dec_vec(n=16807):
    idx = np.arange(n, dtype=np.int64)
    p = np.zeros((n, 5), dtype=np.int64)
    for k in range(4, -1, -1):
        p[:, k] = idx % 7
        idx //= 7
    return p


def main():
    t0 = time.time()
    w = json.loads(SEED.read_text())
    pts = [tuple(p) for p in w["points"]]
    groups = {}
    for p in pts:
        groups.setdefault(p[:5], set()).add(p[5:])
    nbs = []
    for i in range(16807):
        p = [0] * 5
        x = i
        for k in range(4, -1, -1):
            p[k] = x % 7
            x //= 7
        nbs.append([enc(tuple((p[k] + dl[k]) % 7 for k in range(5))) for dl in D5])
    V = {}
    for u, vs in groups.items():
        b = 0
        for v in vs:
            for j in nbs[enc(v)]:
                b |= 1 << j
        V[enc(u)] = b
    ALL = (1 << 16807) - 1
    ulist = sorted(groups, key=enc)
    allowed = np.zeros((len(ulist), 2101), dtype=np.uint8)
    for row, u in enumerate(ulist):
        ui = enc(u)
        f = 0
        for j in nbs[ui]:
            if j != ui:
                f |= V.get(j, 0)
        a = ALL ^ f
        # pack bits little-endian by vertex index
        allowed[row] = np.frombuffer(a.to_bytes(2101, "little"), dtype=np.uint8)
    uidx = np.array([enc(u) for u in ulist], dtype=np.int32)
    sizes = np.array([len(groups[u]) for u in ulist], dtype=np.int32)
    np.savez(AGENT_DIR / "coset_allowed.npz", uidx=uidx, sizes=sizes, allowed=allowed)
    print("saved coset_allowed.npz rows", len(ulist), "seconds", round(time.time() - t0, 2))
    # quick stats check
    for row in range(len(ulist)):
        pass
    from collections import Counter
    cnts = np.unpackbits(allowed, axis=1, bitorder="little")[:, :16807].sum(axis=1)
    print("allowed size by seed size:", sorted(Counter(zip(sizes.tolist(), cnts.tolist())).items())[:10])
    # histogram grouped
    d = {}
    for s, c in zip(sizes.tolist(), cnts.tolist()):
        d.setdefault(s, Counter())[c] += 1
    for s in sorted(d):
        print(" seed size", s, "allowed hist", sorted(d[s].items())[:8])


if __name__ == "__main__":
    main()
