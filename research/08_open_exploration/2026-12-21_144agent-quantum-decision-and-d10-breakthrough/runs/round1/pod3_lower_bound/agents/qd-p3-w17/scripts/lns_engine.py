#!/usr/bin/env python3
"""Fast exact dense-array LNS / domain-wall repair engine for independent sets
in C7^{boxtimes d} on Z_7^d.

State: selected flat base-7 indices S and an exact integer count array cnt of
length 7^d with
    cnt[v] = #{s in S : v in s + B},   B = {-1,0,1}^d.
Then S is independent iff cnt[s] == 1 for all s in S, and v is addable iff
cnt[v] == 0.  Additions/removals are performed by separable exact 3^d box sums
of dense indicator arrays; randomized greedy refill marks the dense boolean
blocked array directly with np.ix_ boxes.  All arithmetic is exact integer.
"""
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wd_common as wc


def _digits(c, d):
    out = [0] * d
    x = c
    for k in range(d - 1, -1, -1):
        out[k] = x % 7
        x //= 7
    return out


def _ix(p, d):
    return tuple(np.array([(p[k] - 1) % 7, p[k], (p[k] + 1) % 7]) for k in range(d))


def box_counts_dense(A, dtype=np.int16):
    """Exact cyclic 3^d box sum of a dense (7,)*d integer array."""
    C = A.astype(dtype)
    for axis in range(C.ndim):
        C = C + np.roll(C, 1, axis) + np.roll(C, -1, axis)
    return C


class TorusLNS:
    def __init__(self, d, seed=None):
        self.d = d
        self.N = 7 ** d
        self.shape = (7,) * d
        self.cnt = np.zeros(self.N, dtype=np.int16)
        self.inS = np.zeros(self.N, dtype=bool)
        self.S = np.zeros(0, dtype=np.int64)
        # coordinate weights (coordinate 0 most significant)
        self.w = [7 ** (d - 1 - k) for k in range(d)]
        # dt[k][v] = length-3 shifts to flat index for digit v at coordinate k
        self.dt = [np.array([[(((v + s) % 7) - v) * self.w[k] for s in (-1, 0, 1)]
                             for v in range(7)], dtype=np.int32) for k in range(d)]
        # digit lookup table (N, d) int8
        self.DIG = wc.decode(np.arange(self.N, dtype=np.int64), d).astype(np.int8)
        if seed is not None:
            self.build(seed)

    def box_flat(self, c):
        """Flat base-7 indices of the 3^d closed box around vertex c."""
        d = self.d
        digits = self.DIG[c]
        off = self.dt[0][digits[0]]
        for k in range(1, d):
            off = np.add.outer(off, self.dt[k][digits[k]])
        return (np.int32(c) + off.reshape(-1)).astype(np.int32)

    def _box_count_update(self, idxs, sign):
        """Return +- delta array (int16) for box counts of a set of points."""
        idxs = np.asarray(idxs, dtype=np.int64)
        m = len(idxs)
        if m == 0:
            return None
        if m * (3 ** self.d) < self.N // 8:
            # sparse accumulation via flat fancy indexing
            nb = np.concatenate([self.box_flat(int(c)) for c in idxs])
            hist = np.bincount(nb, minlength=self.N).astype(np.int16)
            return hist
        return self._counts_of(idxs).reshape(-1)

    # ---------- construction / bulk updates ----------
    def build(self, P):
        P = np.asarray(P)
        idx = wc.encode(P) if P.ndim == 2 else P.astype(np.int64)
        idx = np.unique(idx)
        self.S = idx.astype(np.int64)
        self.N = 7 ** self.d
        self.inS[:] = False
        self.inS[self.S] = True
        self.cnt[:] = self._counts_of(self.S).reshape(-1)
        self.validate()

    def _counts_of(self, idx):
        A = np.zeros(self.shape, dtype=np.int16)
        A.reshape(-1)[np.asarray(idx, dtype=np.int64)] = 1
        return box_counts_dense(A)

    def validate(self):
        if len(self.S):
            vals = self.cnt[self.S]
            assert int(vals.min()) == 1 and int(vals.max()) == 1, (
                int(vals.min()), int(vals.max()))
        assert self.inS.sum() == len(self.S)

    def points(self):
        return wc.decode(self.S, self.d)

    def remove_idx(self, idxs):
        idxs = np.asarray(idxs, dtype=np.int64)
        if len(idxs) == 0:
            return
        dec = self._box_count_update(idxs, -1)
        self.cnt -= dec
        self.inS[idxs] = False
        # remove from S
        keep = ~np.isin(self.S, idxs)
        self.S = self.S[keep]

    def add_idx(self, idxs):
        idxs = np.asarray(idxs, dtype=np.int64)
        if len(idxs) == 0:
            return
        inc = self._box_count_update(idxs, 1)
        self.cnt += inc
        self.inS[idxs] = True
        self.S = np.concatenate([self.S, idxs.astype(np.int64)])

    # ---------- randomized greedy refill ----------
    def refill(self, rng, base_cnt=None, trials=1, pool=None):
        """Extend the current (or given) state by randomized greedy packing of
        all addable vertices.  pool may be a superset of candidates (e.g. the
        union of the boxes of the removed points); it is filtered by cnt==0.
        Returns added indices.  Mutates self when base_cnt is None."""
        external = base_cnt is not None
        if not external:
            base_cnt = self.cnt
        d = self.d
        shape = self.shape
        best_added = None
        best_newcnt = None
        for tr in range(trials):
            cnt0 = base_cnt
            blk_flat = cnt0 > 0  # fresh bool array
            if pool is None:
                pool = np.flatnonzero(cnt0 == 0)
            else:
                pool = np.asarray(pool, dtype=np.int64)
                pool = pool[cnt0[pool] == 0]
            rng.shuffle(pool)
            added = []
            for c in pool:
                c = int(c)
                if blk_flat[c]:
                    continue
                added.append(c)
                nb = self.box_flat(c)
                blk_flat[nb] = True
            added = np.array(added, dtype=np.int64)
            if best_added is None or len(added) > len(best_added):
                best_added = added
                if len(added):
                    best_newcnt = base_cnt + self._box_count_update(added, 1)
                else:
                    best_newcnt = base_cnt.copy()
        if external:
            return best_added, best_newcnt
        if len(best_added):
            self.cnt[:] = best_newcnt
            self.inS[best_added] = True
            self.S = np.concatenate([self.S, best_added.astype(np.int64)])
        return best_added, self.cnt

    # ---------- structured neighbourhoods ----------
    def slab_indices(self, axis, layer_values):
        P = wc.decode(self.S, self.d)
        mask = np.isin(P[:, axis], np.asarray(layer_values, dtype=np.int64))
        return self.S[mask]

    def linear_indices(self, a, value_set):
        P = wc.decode(self.S, self.d)
        vals = (P @ np.asarray(a, dtype=np.int64)) % 7
        mask = np.isin(vals, np.asarray(value_set, dtype=np.int64))
        return self.S[mask]

    def ball_blockers(self, rng):
        for _ in range(100):
            v = int(rng.integers(0, self.N))
            if not self.inS[v]:
                break
        else:
            return None, None
        flat = self.box_flat(v)
        blockers = flat[self.inS[flat]]
        return v, blockers

    def snapshot(self):
        return self.S.copy(), self.cnt.copy(), self.inS.copy()

    def restore(self, snap):
        S, cnt, inS = snap
        self.S = S.copy()
        self.cnt[:] = cnt
        self.inS[:] = inS
