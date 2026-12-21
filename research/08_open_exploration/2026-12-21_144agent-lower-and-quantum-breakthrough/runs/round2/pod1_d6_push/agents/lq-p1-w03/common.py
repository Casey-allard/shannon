"""Shared structures for the d=5 Z_7^5 0-conflict (independent set) search.

Graph: vertices Z_7^5, index = sum_i x_i * 7^i.
Conflicts: two distinct vertices u,v conflict iff (u-v) mod 7 in {-1,0,1}^5
(the strong product C_7^{boxtimes 5}); each vertex has 242 neighbours.
"""
import numpy as np

D = 5
N = 7 ** D
POW7 = [7 ** i for i in range(D)]
OFFS = np.array([(a, b, c, d, e) for a in (-1, 0, 1) for b in (-1, 0, 1)
                 for c in (-1, 0, 1) for d in (-1, 0, 1) for e in (-1, 0, 1)],
                dtype=np.int16)  # (243, 5)
COORDS = np.array([[(v // POW7[i]) % 7 for i in range(D)] for v in range(N)],
                  dtype=np.int16)


def idx_of(coords):
    return int(sum(int(c) * POW7[i] for i, c in enumerate(coords)))


def build_neighbors():
    """nb[v, k] = flat index of v + OFFS[k] (mod 7 in each coordinate)."""
    nb = np.empty((N, len(OFFS)), dtype=np.int32)
    for k, dlt in enumerate(OFFS):
        c2 = (COORDS + dlt[None, :]) % 7
        nb[:, k] = (c2.astype(np.int64) * np.array(POW7, dtype=np.int64)).sum(axis=1)
    return nb


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            assert len(parts) == D, line
            pts.append([int(t) for t in parts])
    pts = np.array(pts, dtype=np.int16)
    return pts


def adjacent(u, v):
    """True iff u != v and u,v conflict (difference in {-1,0,1}^5 mod 7)."""
    du = COORDS[int(u)]
    dv = COORDS[int(v)]
    for i in range(D):
        if ((int(du[i]) - int(dv[i])) % 7) not in (0, 1, 6):
            return False
    return True


def points_to_indices(pts):
    pts = np.asarray(pts, dtype=np.int64)
    return (pts * np.array(POW7, dtype=np.int64)[None, :]).sum(axis=1).astype(np.int32)
