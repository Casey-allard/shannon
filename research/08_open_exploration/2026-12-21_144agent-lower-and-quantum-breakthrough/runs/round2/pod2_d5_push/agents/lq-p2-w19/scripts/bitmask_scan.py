#!/usr/bin/env python3
"""Fast bitset machinery for Z_7^5 windows over the d=5 M=367 seed.

Vertices are indexed by base-7 integer idx = x0*2401+x1*343+x2*49+x3*7+x4.
adj[v] is a Python int bitmask of all vertices conflicting with v
(including v itself).  Window masks combine by bit operations.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = AGENT.parents[4]
SEED = CAMPAIGN / "seeds" / "d5_M367.txt"
OUT = AGENT / "results"
OUT.mkdir(exist_ok=True)

D = 5
N = 7 ** 5
POW = [7 ** (4 - j) for j in range(5)]


def load_seed():
    pts = []
    with open(SEED) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append([int(t) for t in s.split()])
    return np.array(pts, dtype=np.int8)


def encode(V):
    V = np.asarray(V, dtype=np.int64)
    return (V * np.array(POW, dtype=np.int64)).sum(axis=1).astype(np.int64)


def all_vertices():
    # order matching encode: x0*2401+...+x4
    return np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)


class Masks:
    def __init__(self):
        self.allv = all_vertices()
        self.adj = self._build_adj()
        self.S = load_seed()
        assert len(self.S) == 367
        self.Smask = 0
        for idx in encode(self.S):
            self.Smask |= (1 << int(idx))
        self.P = self.S
        self.band = {}
        for c in range(5):
            for w in (1, 2, 3):
                for a in range(7):
                    vals = [(a + j) % 7 for j in range(w)]
                    m = 0
                    col = self.allv[:, c]
                    ok = np.isin(col, vals)
                    for idx in np.nonzero(ok)[0]:
                        m |= (1 << int(idx))
                    self.band[(c, a, w)] = m

    def _build_adj(self):
        N = len(self.allv)
        allv16 = self.allv.astype(np.int16)
        offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)
        adj = [0] * N
        t0 = time.time()
        for i in range(N):
            v = allv16[i]
            nb = (v[None, :] + offs) % 7
            nidx = encode(nb)
            row = np.zeros(N, dtype=bool)
            row[nidx] = True
            # np.packbits is big-endian bit order; use int.from_bytes and we will
            # consistently use bit position = vertex index. Build integer directly
            # from sorted indices via a bytes-based method: use little-endian bit
            # order by reversing bytes? Simpler: construct via np.packbits(...,
            # bitorder='little').
            b = np.packbits(row, bitorder="little").tobytes()
            adj[i] = int.from_bytes(b, "little")
            if i % 3000 == 0:
                print(f"  adj {i}/{N} t={time.time()-t0:.1f}s", flush=True)
        return adj

    def window_masks(self, kind, spec):
        """Return integer vertex mask for a window description."""
        if kind == "band":
            c, a, w = spec
            return self.band[(c, a, w)]
        if kind == "inter":
            (c1, a1, w1), (c2, a2, w2) = spec
            return self.band[(c1, a1, w1)] & self.band[(c2, a2, w2)]
        if kind == "union":
            (c1, a1, w1), (c2, a2, w2) = spec
            return self.band[(c1, a1, w1)] | self.band[(c2, a2, w2)]
        raise ValueError(kind)

    def candidates(self, Wmask):
        fixed_mask = self.Smask & ~Wmask
        Nmask = 0
        t = fixed_mask
        while t:
            lsb = t & -t
            p = lsb.bit_length() - 1
            Nmask |= self.adj[p]
            t ^= lsb
        allowed = Wmask & ~Nmask
        S_in = (Wmask & self.Smask).bit_count()
        return allowed, S_in


def indices_from_mask(m):
    out = []
    while m:
        lsb = m & -m
        out.append(lsb.bit_length() - 1)
        m ^= lsb
    return out


if __name__ == "__main__":
    import pickle
    t0 = time.time()
    M = Masks()
    print("built masks", round(time.time() - t0, 1), "s", flush=True)
    with open(OUT / "masks.pkl", "wb") as f:
        pickle.dump({"adj": M.adj, "S": M.S, "band": M.band}, f, protocol=4)
    # quick stats
    allv = M.allv
    for w in (1, 2, 3):
        stats = []
        for c in range(5):
            for a in range(7):
                Wm = M.band[(c, a, w)]
                allowed, sin_ = M.candidates(Wm)
                stats.append((sin_, allowed.bit_count()))
        print("band w", w, "|S_in|", min(s[0] for s in stats), max(s[0] for s in stats),
              "|C|", min(s[1] for s in stats), max(s[1] for s in stats), flush=True)
