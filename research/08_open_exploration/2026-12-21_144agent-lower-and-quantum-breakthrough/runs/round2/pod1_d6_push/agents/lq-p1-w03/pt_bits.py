r"""Bitset-based vectorized parallel tempering engine for Z_7^5 independent sets.

State per replica r:
  bits[r]  : uint64 words (W = ceil(16807/64)) = indicator of selected set S_r
  occ[r]   : uint8 array length N (occupancy, for O(1) membership tests)
  sel[r,m] : list of M selected ids
  E[r]     : exact number of conflicting pairs
Precomputed:
  masks[v] : uint64 words of the 243-element closed neighbourhood v + {-1,0,1}^5
Swap move a -> b:
  conf_a = popcount(bits & masks[a]) - 1      (# neighbours of a in S \ {a})
  bits_wo_a = bits ^ bit[a]
  conf_b = popcount(bits_wo_a & masks[b])     (# neighbours of b in S \ {a})
  delta = conf_b - conf_a
Metropolis acceptance exp(-delta/T).  All popcounts are vectorized over replicas.
"""
import os
import numpy as np
import common

W = (common.N + 63) // 64


def build_masks():
    masks = np.zeros((common.N, W), dtype=np.uint64)
    rows = np.arange(common.N)
    nb = common.build_neighbors()
    for k in range(nb.shape[1]):
        cols = nb[:, k].astype(np.int64)
        word = cols >> 6
        bit = np.uint64(1) << (cols & 63).astype(np.uint64)
        masks[rows, word] |= bit
    return masks, nb


def ids_to_bits(ids):
    b = np.zeros(W, dtype=np.uint64)
    word = ids >> 6
    bit = np.uint64(1) << (ids & 63).astype(np.uint64)
    np.bitwise_or.at(b, word, bit)
    return b


class PTBits:
    def __init__(self, masks, nb, R, M, temps, rng):
        self.masks = masks
        self.nb = nb
        self.R = R
        self.M = M
        self.temps = np.asarray(temps, dtype=np.float64)
        self.rng = rng
        self.N = common.N
        self.rows = np.arange(R, dtype=np.int64)
        self.bits = np.zeros((R, W), dtype=np.uint64)
        self.occ = np.zeros((R, self.N), dtype=np.int8)
        self.sel = np.zeros((R, M), dtype=np.int32)
        self.E = np.zeros(R, dtype=np.int32)
        self._init()

    def _load(self, r, ids):
        ids = np.asarray(ids, dtype=np.int64)
        assert len(ids) == self.M and len(set(ids.tolist())) == self.M
        self.bits[r] = ids_to_bits(ids)
        self.occ[r] = 0
        self.occ[r, ids] = 1
        self.sel[r] = ids.astype(np.int32)
        # energy = sum over selected of popcount(bits & masks[a]) - M, halved
        s = 0
        b = self.bits[r]
        for a in ids:
            s += int(np.bitwise_count(b & self.masks[a]).sum())
        self.E[r] = (s - self.M) // 2

    def _init(self):
        seed_path = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                             '..', '..', '..', '..', '..',
                                             'seeds', 'd5_M367.txt'))
        seed_pts = common.load_seed(seed_path)
        sid = common.points_to_indices(seed_pts)
        cseed = np.zeros(self.N, dtype=np.int16)
        for v in sid:
            cseed[self.nb[v]] += 1
        Sseed = np.zeros(self.N, dtype=bool)
        Sseed[sid] = True
        c1 = np.nonzero((cseed == 1) & (~Sseed))[0]
        c2 = np.nonzero((cseed == 2) & (~Sseed))[0]
        for r in range(self.R):
            mode = r % 4
            if self.M == 367:
                if mode in (0, 1):
                    ids = sid.copy()
                elif mode == 2:
                    k = int(self.rng.integers(1, 10))
                    keep = np.delete(sid, self.rng.choice(len(sid), size=k, replace=False))
                    cur = np.zeros(self.N, dtype=bool)
                    cur[keep] = True
                    cc = np.zeros(self.N, dtype=np.int16)
                    for v in keep:
                        cc[self.nb[v]] += 1
                    good = np.nonzero((cc == 0) & (~cur))[0]
                    add = []
                    while len(add) < k and len(good) > 0:
                        v = int(good[self.rng.integers(len(good))])
                        add.append(v)
                        cur[v] = True
                        cc[self.nb[v]] += 1
                        good = good[cc[good] == 0]
                    ids = np.concatenate([keep, np.array(add, dtype=np.int32)])
                    while len(ids) < self.M:
                        cand = self.rng.integers(self.N, size=64)
                        cand = cand[~cur[cand]]
                        v = int(cand[np.argmin(cc[cand])])
                        ids = np.append(ids, v)
                        cur[v] = True
                        cc[self.nb[v]] += 1
                else:
                    order = self.rng.permutation(self.N)
                    cur = np.zeros(self.N, dtype=bool)
                    cc = np.zeros(self.N, dtype=np.int16)
                    chosen = []
                    for v in order:
                        if cc[v] == 0:
                            chosen.append(int(v))
                            cur[v] = True
                            cc[self.nb[v]] += 1
                    if len(chosen) > self.M:
                        chosen = chosen[:self.M]
                    ids = np.array(chosen, dtype=np.int32)
                    while len(ids) < self.M:
                        cand = self.rng.integers(self.N, size=64)
                        cand = cand[~cur[cand]]
                        v = int(cand[np.argmin(cc[cand])])
                        ids = np.append(ids, v)
                        cur[v] = True
                        cc[self.nb[v]] += 1
                sh = self.rng.integers(0, 7, size=common.D)
                coords = (common.COORDS[ids] + sh[None, :]) % 7
                ids = (coords.astype(np.int64) * np.array(common.POW7)).sum(axis=1).astype(np.int32)
            else:
                if mode == 0:
                    b = int(c1[self.rng.integers(len(c1))])
                    ids = np.concatenate([sid, [b]])
                elif mode == 1:
                    b = int(c2[self.rng.integers(len(c2))])
                    ids = np.concatenate([sid, [b]])
                elif mode == 2:
                    k = int(self.rng.integers(1, 8))
                    keep = np.delete(sid, self.rng.choice(len(sid), size=k, replace=False))
                    cur = np.zeros(self.N, dtype=bool)
                    cur[keep] = True
                    cc = np.zeros(self.N, dtype=np.int16)
                    for v in keep:
                        cc[self.nb[v]] += 1
                    good = np.nonzero((cc == 0) & (~cur))[0]
                    add = []
                    while len(add) < k + 1 and len(good) > 0:
                        v = int(good[self.rng.integers(len(good))])
                        add.append(v)
                        cur[v] = True
                        cc[self.nb[v]] += 1
                        good = good[cc[good] == 0]
                    ids = np.concatenate([keep, np.array(add, dtype=np.int32)])
                    while len(ids) < self.M:
                        cand = self.rng.integers(self.N, size=64)
                        cand = cand[~cur[cand]]
                        v = int(cand[np.argmin(cc[cand])])
                        ids = np.append(ids, v)
                        cur[v] = True
                        cc[self.nb[v]] += 1
                else:
                    order = self.rng.permutation(self.N)
                    cur = np.zeros(self.N, dtype=bool)
                    cc = np.zeros(self.N, dtype=np.int16)
                    chosen = []
                    for v in order:
                        if cc[v] == 0:
                            chosen.append(int(v))
                            cur[v] = True
                            cc[self.nb[v]] += 1
                    if len(chosen) > self.M:
                        chosen = chosen[:self.M]
                    ids = np.array(chosen, dtype=np.int32)
                    while len(ids) < self.M:
                        cand = self.rng.integers(self.N, size=64)
                        cand = cand[~cur[cand]]
                        v = int(cand[np.argmin(cc[cand])])
                        ids = np.append(ids, v)
                        cur[v] = True
                        cc[self.nb[v]] += 1
                if mode in (0, 1):
                    sh = self.rng.integers(0, 7, size=common.D)
                    coords = (common.COORDS[ids] + sh[None, :]) % 7
                    ids = (coords.astype(np.int64) * np.array(common.POW7)).sum(axis=1).astype(np.int32)
            self._load(r, ids)

    def step(self, mode_mix=(0.40, 0.25, 0.20, 0.15)):
        R, M, N = self.R, self.M, self.N
        rng = self.rng
        rows = self.rows
        pm = np.asarray(mode_mix) / np.sum(mode_mix)
        modes = rng.choice(4, size=R, p=pm)
        apos = rng.integers(0, M, size=R)
        a = self.sel[rows, apos].astype(np.int64)
        # NOTE: 'a' is chosen uniformly among the M selected vertices.
        # choose b
        local = (modes == 1) | (modes == 3)
        b = np.empty(R, dtype=np.int64)
        li = np.nonzero(local)[0]
        if len(li):
            off = rng.integers(1, common.OFFS.shape[0], size=len(li))
            b[li] = self.nb[a[li], off]
        gi = np.nonzero(~local)[0]
        if len(gi):
            v = rng.integers(0, N, size=len(gi))
            bad = self.occ[gi, v] == 1
            while np.any(bad):
                v[bad] = rng.integers(0, N, size=int(bad.sum()))
                bad = self.occ[gi, v] == 1
            b[gi] = v
        # local candidates can hit an occupied vertex (incl. a itself): resample them
        bad = self.occ[rows, b] == 1
        guard = 0
        while np.any(bad) and guard < 50:
            bi = np.nonzero(bad)[0]
            v = rng.integers(0, N, size=len(bi))
            keep = self.occ[bi, v] == 0
            b[bi[keep]] = v[keep]
            bad = self.occ[rows, b] == 1
            guard += 1
        assert not np.any(bad), 'could not find unoccupied b'
        # conf_a and bits without a
        ma = self.masks[a]
        ca = np.bitwise_count(self.bits & ma).sum(axis=1).astype(np.int32) - 1
        word_a = a >> 6
        bit_a = np.uint64(1) << (a & 63).astype(np.uint64)
        bits2 = self.bits.copy()
        bits2[rows, word_a] ^= bit_a
        mb = self.masks[b]
        cb = np.bitwise_count(bits2 & mb).sum(axis=1).astype(np.int32)
        delta = cb - ca
        T = self.temps
        acc = delta <= 0
        posd = ~acc
        if np.any(posd):
            p = np.exp(-delta[posd] / T[posd])
            acc[posd] = rng.random(int(posd.sum())) < p
        ai = np.nonzero(acc)[0]
        if len(ai):
            aa = a[ai]
            bb = b[ai]
            word_b = bb >> 6
            bit_b = np.uint64(1) << (bb & 63).astype(np.uint64)
            # bits2 already has a removed for every row; only apply to accepted
            self.bits[ai] = bits2[ai]
            self.bits[ai, word_b] |= bit_b
            self.occ[ai, aa] = 0
            self.occ[ai, bb] = 1
            self.sel[ai, apos[ai]] = bb.astype(np.int32)
            self.E[ai] += delta[ai]
        return delta, acc


    def pt_swap(self, L, C):
        """Replica-exchange sweep between adjacent temperature levels.

        Row layout: r = level*C + chain, level 0 = coldest.
        Returns (number_attempted, number_accepted, per_level_acceptance_rates).
        """
        lo = np.arange((L - 1) * C, dtype=np.int64)
        hi = lo + C
        beta = 1.0 / self.temps
        Elo = self.E[lo].astype(np.float64)
        Ehi = self.E[hi].astype(np.float64)
        loga = (Elo - Ehi) * (beta[lo] - beta[hi])
        acc = self.rng.random(len(lo)) < np.exp(np.minimum(0.0, loga))
        rl = lo[acc]
        rh = hi[acc]
        if len(rl):
            tmp = self.bits[rl].copy()
            self.bits[rl] = self.bits[rh]
            self.bits[rh] = tmp
            ts = self.sel[rl].copy()
            self.sel[rl] = self.sel[rh]
            self.sel[rh] = ts
            te = self.E[rl].copy()
            self.E[rl] = self.E[rh]
            self.E[rh] = te
            self.occ[rl] = 0
            self.occ[rh] = 0
            self.occ[rl[:, None], self.sel[rl]] = 1
            self.occ[rh[:, None], self.sel[rh]] = 1
        rates = []
        for l in range(L - 1):
            m = acc[l * C:(l + 1) * C]
            rates.append(float(m.mean()))
        return int(len(lo)), int(acc.sum()), rates

    def _count_sel(self, idx, verts):
        m = self.masks[verts]
        return np.bitwise_count(self.bits[idx] & m).sum(axis=1).astype(np.int32)
