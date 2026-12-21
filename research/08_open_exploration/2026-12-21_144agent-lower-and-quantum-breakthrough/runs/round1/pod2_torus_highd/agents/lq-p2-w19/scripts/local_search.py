#!/usr/bin/env python3
"""Local search (random greedy + plateau/swap ILS) for independent sets in the
quotient Cayley graph G = F_7^m with forbidden difference set F.

Uses an exact conflict-count array over G maintained by cyclic rolls.
All reported sizes are exact independent sets verified with common.conflicts.
"""
from __future__ import annotations

import time

import numpy as np


class MIS:
    def __init__(self, q):
        self.q = q
        self.m = q.m
        self.shape = (7,) * self.m
        self.N = q.N
        self.F16 = q.F_bool.astype(np.int16).reshape(self.shape)
        self.cnt = np.zeros(self.N, dtype=np.int16)
        self.inS = np.zeros(self.N, dtype=bool)
        self.S = []

    def _roll(self, arr, digs):
        m = self.m
        out = arr
        for j in range(m):
            dj = digs[j]
            if dj:
                out = np.roll(out, dj, axis=m - 1 - j)
        return out

    def _digs(self, v):
        d = []
        t = v
        for _ in range(self.m):
            d.append(t % 7)
            t //= 7
        return d

    def add(self, v):
        v = int(v)
        assert not self.inS[v]
        assert self.cnt[v] == 0
        self.cnt += self._roll(self.F16, self._digs(v)).reshape(-1)
        self.inS[v] = True
        self.S.append(v)

    def remove(self, v):
        v = int(v)
        assert self.inS[v]
        self.cnt -= self._roll(self.F16, self._digs(v)).reshape(-1)
        self.inS[v] = False
        self.S.remove(v)

    def free_vertices(self):
        return np.flatnonzero((self.cnt == 0) & (~self.inS))

    def greedy_fill(self, rng):
        while True:
            cand = np.flatnonzero((self.cnt == 0) & (~self.inS))
            if len(cand) == 0:
                break
            v = int(cand[rng.integers(len(cand))])
            self.add(v)

    def run(self, rng, iters=5000, restarts=1, verbose=False, time_limit=None):
        t0 = time.time()
        best = []
        for restart in range(restarts):
            # reset
            self.cnt[:] = 0
            self.inS[:] = False
            self.S = []
            self.greedy_fill(rng)
            if len(self.S) > len(best):
                best = list(self.S)
            tabu = {}
            for it in range(iters):
                if time_limit is not None and (it & 63) == 0 and time.time() - t0 > time_limit:
                    break
                cand = np.flatnonzero((self.cnt == 0) & (~self.inS))
                if len(cand):
                    # add a free vertex (prefer nothing special)
                    v = int(cand[rng.integers(len(cand))])
                    self.add(v)
                    if len(self.S) > len(best):
                        best = list(self.S)
                        if verbose:
                            print(f"  it {it} restart {restart}: new best {len(best)}", flush=True)
                    continue
                # plateau move: remove u, add a free v != u
                u = int(self.S[rng.integers(len(self.S))])
                self.remove(u)
                cand = np.flatnonzero((self.cnt == 0) & (~self.inS))
                # exclude u for this step (tabu) if alternatives exist
                alt = cand[cand != u]
                if len(alt):
                    v = int(alt[rng.integers(len(alt))])
                    self.add(v)
                elif len(cand):
                    self.add(u)
                else:
                    # should not happen since u itself is free now
                    self.add(u)
                if verbose and (it % 500 == 0):
                    print(f"  it {it} restart {restart}: size {len(self.S)} best {len(best)} t={time.time()-t0:.1f}s", flush=True)
            if verbose:
                print(f" restart {restart} done: size {len(self.S)} best {len(best)} t={time.time()-t0:.1f}s", flush=True)
        return best
