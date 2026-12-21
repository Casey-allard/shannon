#!/usr/bin/env python3
"""Round-2 shared helpers for the d=5 Z_7^5 conflict graph (C7^{boxtimes 5}).

Vertex indexing: for x=(x0..x4) in {0..6}^5, idx = sum_k x_k * 7^k.
Conflict: max_k cyclic_7(x_k - y_k) <= 1, i.e. difference in {-1,0,1}^5 minus {0}.
Graph is 242-regular on N=16807 vertices.
"""
from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np

D = 5
POW7 = np.array([7 ** k for k in range(D)], dtype=np.int64)
N = 7 ** D  # 16807

# all 242 nonzero deltas in {-1,0,1}^5
DELTAS = np.array([d for d in itertools.product([-1, 0, 1], repeat=D)
                   if any(x != 0 for x in d)], dtype=np.int64)
assert len(DELTAS) == 242


def coords_of(indices):
    i = np.asarray(indices, dtype=np.int64)
    out = np.empty((len(i), D), dtype=np.int64)
    for k in range(D):
        out[:, k] = (i // (7 ** k)) % 7
    return out


def idx_of(coords):
    c = np.asarray(coords, dtype=np.int64)
    return c @ POW7


ALL_COORDS = coords_of(np.arange(N))


def build_nbr():
    """NBR[i, j] = index of vertex i + DELTAS[j] (mod 7 in every coord)."""
    nbr = np.empty((N, 242), dtype=np.int32)
    for j, dl in enumerate(DELTAS):
        cc = (ALL_COORDS + dl) % 7
        nbr[:, j] = cc @ POW7
    return nbr


def neg_perm():
    """PERM[j] = slot of delta -DELTAS[j]."""
    lookup = {tuple(dl): j for j, dl in enumerate(DELTAS)}
    return np.array([lookup[tuple(-dl)] for dl in DELTAS], dtype=np.int64)


def vertex_of_coord_tuple(t):
    return int(sum(int(t[k]) * (7 ** k) for k in range(D)))


def load_seed_indices(seed_path):
    pts = []
    with open(seed_path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(v) for v in s.split()]
            assert len(vals) == D
            pts.append(vals)
    P = np.array(pts, dtype=np.int64)
    return idx_of(P), P


def conf_counts(S_idx, nbr):
    """conf[v] = number of neighbors of v in S for all v (int16 array N)."""
    conf = np.zeros(N, dtype=np.int32)
    for u in S_idx:
        conf[nbr[u]] += 1
    return conf
