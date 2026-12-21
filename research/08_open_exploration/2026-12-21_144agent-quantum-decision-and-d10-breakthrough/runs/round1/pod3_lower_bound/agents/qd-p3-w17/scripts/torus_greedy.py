#!/usr/bin/env python3
r"""Fast exact randomized greedy + LNS primitives on Z_7^d for a symmetric
connection set K (forbidden differences).

An independent set S satisfies (S - S) cap K = empty (distinct pairs).
Plain C7^d: K = box minus {0}.  Cyclic phase lift H_delta: K = (box cup (delta+box)) minus {0}.
"""
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wd_common as wc


def connection_offsets(d, delta=None):
    """K \\ {0}: offsets whose difference is forbidden (symmetric)."""
    box = wc.offsets_box(d)
    if delta is None:
        K = box % 7
    else:
        K = np.concatenate([box, (delta[None, :] + box) % 7,
                            ((-delta)[None, :] + box) % 7], axis=0)
    # map -1,0,1 style offsets? box entries are in {-1,0,1} interpreted mod 7.
    K = np.unique(K % 7, axis=0)
    zero = np.all(K % 7 == 0, axis=1)
    K = K[~zero]
    # symmetry check
    Kset = set(map(tuple, K.tolist()))
    for k in map(tuple, K.tolist()):
        assert tuple((-np.array(k)) % 7) in Kset
    return K.astype(np.int64)


class TorusGraph:
    def __init__(self, d, delta=None):
        self.d = d
        self.N = 7 ** d
        self.K = connection_offsets(d, delta)
        self.Kenc = wc.encode(self.K)  # not directly usable as additive shifts
        self.delta = None if delta is None else np.asarray(delta, dtype=np.int64)

    def neighbors(self, p):
        """base-7 indices of p + K (K stored mod 7)."""
        return wc.encode((p[None, :] + self.K) % 7)

    def full_neighbors_flat(self, flat_idx_chunk):
        """Vectorized: for array of point indices, return (n, |K|) neighbor idx."""
        P = wc.decode(np.asarray(flat_idx_chunk), self.d)
        Q = (P[:, None, :] + self.K[None, :, :]) % 7
        return wc.encode(Q)

    def greedy(self, rng, order=None):
        N, d = self.N, self.d
        blocked = np.zeros(N, dtype=bool)
        if order is None:
            order = rng.permutation(N)
        sel = []
        K = self.K
        for i in order:
            if blocked[i]:
                continue
            sel.append(int(i))
            p = wc.decode(np.array([int(i)]), d)[0]
            nb = wc.encode((p[None, :] + K) % 7)
            blocked[nb] = True
        return np.array(sel, dtype=np.int64)

    def greedy_from(self, rng, seed_idx, blocked=None):
        """Extend a seed independent set greedily in random order.
        seed_idx: indices already chosen (assumed independent)."""
        N, d = self.N, self.d
        if blocked is None:
            blocked = self.blocked_mask(seed_idx)
        # candidates: unblocked, not in seed (seed is blocked? blocked marks N_K(seed) excluding seed itself?)
        order = rng.permutation(N)
        sel = list(map(int, seed_idx))
        K = self.K
        for i in order:
            if blocked[i]:
                continue
            sel.append(int(i))
            p = wc.decode(np.array([int(i)]), d)[0]
            blocked[wc.encode((p[None, :] + K) % 7)] = True
            blocked[i] = True
        return np.array(sel, dtype=np.int64)

    def blocked_mask(self, sel_idx):
        """blocked[v] = True iff v in sel or v conflicts with some s in sel."""
        N, d = self.N, self.d
        blocked = np.zeros(N, dtype=bool)
        sel_idx = np.asarray(sel_idx, dtype=np.int64)
        if len(sel_idx) == 0:
            return blocked
        blocked[sel_idx] = True
        B = 2048
        for s in range(0, len(sel_idx), B):
            nb = self.full_neighbors_flat(sel_idx[s:s + B])
            blocked[nb.reshape(-1)] = True
        return blocked

    def greedy_pack_candidates(self, rng, cand_idx):
        """Greedy independent set restricted to candidate indices."""
        if len(cand_idx) == 0:
            return np.array([], dtype=np.int64)
        cand = np.asarray(cand_idx, dtype=np.int64)
        candset = np.zeros(self.N, dtype=bool)
        candset[cand] = True
        order = cand[rng.permutation(len(cand))]
        chosen_mask = np.zeros(self.N, dtype=bool)
        blocked = ~candset
        sel = []
        d = self.d
        K = self.K
        for i in order:
            if blocked[i]:
                continue
            sel.append(int(i))
            p = wc.decode(np.array([int(i)]), d)[0]
            nb = wc.encode((p[None, :] + K) % 7)
            blocked[nb] = True
            blocked[i] = True
        return np.array(sel, dtype=np.int64)


def check_independent_torus(graph, sel_idx):
    """Exact check via counts on dense array using K."""
    sel = np.asarray(sel_idx, dtype=np.int64)
    N, d = graph.N, graph.d
    if len(sel) == 0:
        return True
    present = np.zeros(N, dtype=bool)
    present[sel] = True
    # every occupied point must see no other occupied point in p+K
    B = 4096
    for s in range(0, len(sel), B):
        nb = graph.full_neighbors_flat(sel[s:s + B])  # (n,|K|)
        hits = present[nb.reshape(-1)]
        if hits.any():
            return False
    return True
