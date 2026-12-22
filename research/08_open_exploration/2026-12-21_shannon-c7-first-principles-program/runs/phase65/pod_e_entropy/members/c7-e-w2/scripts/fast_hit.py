#!/usr/bin/env python3
"""Fast exact hitting checker via precomputed projective bit masks for F7^d."""
import itertools
import numpy as np


class HitMask:
    """For rank d, bit a (over all nonzero a in F7^d) is covered by column c iff
    a.c mod 7 is in {3,4}.  Hitting iff OR over all n columns covers all bits.
    """
    def __init__(self, d):
        self.d = d
        self.nonzero = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int16)[1:]
        self.N = len(self.nonzero)
        self.full = (1 << self.N) - 1
        reps = []
        for p in range(d):
            for tail in itertools.product(range(7), repeat=d - 1 - p):
                reps.append((0,) * p + (1,) + tail)
        reps = np.array(reps, dtype=np.int16)
        self.reps = reps
        self.P = {}
        chunk = 400
        for s in range(0, len(reps), chunk):
            C = reps[s:s + chunk]
            vals = (self.nonzero.astype(np.int32) @ C.T.astype(np.int32)) % 7
            for j in range(C.shape[0]):
                v = vals[:, j]
                key = tuple(int(x) for x in C[j])
                ms = []
                for k in (1, 2, 3):
                    sel = (v == k) | (v == (-k) % 7)
                    ms.append(int.from_bytes(np.packbits(sel, bitorder="little").tobytes(), "little"))
                self.P[key] = tuple(ms)

    def col_mask(self, col):
        c = [int(x) % 7 for x in col]
        p = None
        for i, x in enumerate(c):
            if x:
                p = i
                break
        if p is None:
            return 0
        lam = c[p]
        inv = pow(lam, 5, 7)
        nv = tuple((x * inv) % 7 for x in c)
        r = (3 * inv) % 7
        k = r if r <= 3 else 7 - r
        return self.P[nv][k - 1]

    def masks_from_columns(self, cols):
        m = 0
        for c in cols:
            m |= self.col_mask(c)
        return m

    def col_masks_from_K(self, K):
        K = [[int(x) % 7 for x in row] for row in K]
        d = len(K)
        n = len(K[0])
        return [self.col_mask([K[i][j] for i in range(d)]) for j in range(n)]

    def masks_from_K(self, K):
        return self.masks_from_columns(self.col_masks_from_K(K))

    def bad_from_masks(self, m):
        return (self.full ^ m).bit_count()

    def bad_from_K(self, K):
        return self.bad_from_masks(self.masks_from_K(K))

    def hitting_from_K(self, K):
        return self.bad_from_K(K) == 0
