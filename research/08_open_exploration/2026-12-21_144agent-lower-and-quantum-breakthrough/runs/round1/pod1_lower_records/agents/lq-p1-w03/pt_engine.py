"""Vectorized fixed-size simulated annealing / parallel tempering for Z_7^5.

All replicas have the same target size M.  State per replica:
  S[r, v]   : bool occupancy
  c[r, v]   : |S_r intersect (v + {-1,0,1}^5)|   (int16)
  E[r]      : number of conflicting pairs
  sel[r, m] : sorted-or-any list of the M selected vertex ids
Swap move: remove selected a, add unselected b.
  delta = c[b] - (c[a]-1) - 1_{a adjacent b}
Accepted with Metropolis probability exp(-delta/T).
Proposal modes per step (mixed):
  mode 0: uniform random a, uniform random unselected b
  mode 1: uniform random a, b uniform in a+{-1,0,1}^5 \\ {a} (local relocate)
  mode 2: high-conflict a (c[a] >= 2 chosen via rejection), uniform random b
  mode 3: high-conflict a, local b
The chain is a heuristic; every verified witness is checked exactly afterwards.
"""
import os
import numpy as np
import common

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..'))
SEED_PATH = os.path.join(ROOT, 'seeds', 'd5_M367.txt')


class PT:
    def __init__(self, nb, R, M, temps, rng, init_ids=None):
        self.nb = nb
        self.R = R
        self.M = M
        self.temps = np.asarray(temps, dtype=np.float64)
        assert len(self.temps) == R
        self.rng = rng
        self.N = common.N
        self.rows = np.arange(R)
        self.S = np.zeros((R, self.N), dtype=bool)
        self.c = np.zeros((R, self.N), dtype=np.int16)
        self.E = np.zeros(R, dtype=np.int32)
        self.sel = np.zeros((R, M), dtype=np.int32)
        self.pos = np.arange(M)
        self._init(init_ids)

    def _load(self, r, ids):
        ids = np.asarray(ids, dtype=np.int32)
        assert len(ids) == self.M and len(set(ids.tolist())) == self.M
        self.S[r, ids] = True
        self.sel[r] = ids
        nb = self.nb
        # c via bincount of nb[ids]
        flat = nb[ids].ravel()
        self.c[r] = np.bincount(flat, minlength=self.N).astype(np.int16)
        self.E[r] = int((self.c[r, ids].astype(np.int64) - 1).sum() // 2)

    def _init(self, init_ids):
        seed = common.load_seed(SEED_PATH)
        sid = common.points_to_indices(seed)
        cseed = np.zeros(self.N, dtype=np.int16)
        for v in sid:
            cseed[self.nb[v]] += 1
        Sseed = np.zeros(self.N, dtype=bool)
        Sseed[sid] = True
        # c=1 unselected vertices for lowest-energy seed-plus starts
        c1 = np.nonzero((cseed == 1) & (~Sseed))[0]
        c2 = np.nonzero((cseed == 2) & (~Sseed))[0]
        for r in range(self.R):
            mode = r % 4
            if mode == 0:
                b = int(c1[self.rng.integers(len(c1))])
                ids = np.concatenate([sid, [b]])
            elif mode == 1:
                b = int(c2[self.rng.integers(len(c2))])
                ids = np.concatenate([sid, [b]])
            elif mode == 2:
                # perturbed seed: drop k, greedily add k+1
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
                if len(ids) < self.M:
                    # fill with lowest-c candidates
                    cc2 = cc.copy()
                    while len(ids) < self.M:
                        # sample candidates, take min c
                        cand = self.rng.integers(self.N, size=64)
                        cand = cand[~cur[cand]]
                        v = int(cand[np.argmin(cc[cand])])
                        ids = np.append(ids, v)
                        cur[v] = True
                        cc[self.nb[v]] += 1
            else:
                # random greedy then fill to M by lowest-c additions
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
            # random relabel / translations for diversity on seed-based modes
            if mode in (0, 1):
                # apply random torus translation
                sh = self.rng.integers(0, 7, size=common.D)
                coords = (common.COORDS[ids] + sh[None, :]) % 7
                ids = (coords.astype(np.int64) * np.array(common.POW7)).sum(axis=1).astype(np.int32)
            self._load(r, ids)

    def compute_adj(self, a, b):
        d = (common.COORDS[a] - common.COORDS[b]) % 7
        return np.all((d <= 1) | (d == 6), axis=1)

    def step(self, mode_mix=(0.40, 0.25, 0.20, 0.15)):
        """One vectorized Metropolis attempt per replica."""
        R, M, N = self.R, self.M, self.N
        nb, rng = self.nb, self.rng
        rows = self.rows
        pm = np.asarray(mode_mix) / np.sum(mode_mix)
        modes = rng.choice(4, size=R, p=pm)
        # choose a: uniform position, or high-conflict by rejection
        apos = rng.integers(0, M, size=R)
        a = self.sel[rows, apos]
        high = modes >= 2
        # rejection to get high-conflict a: c[a] >= 2 (probability ~ P(conflicted))
        tries = 0
        need = np.nonzero(high & (self.c[rows, a] < 2))[0]
        while len(need) > 0 and tries < 12:
            p2 = rng.integers(0, M, size=len(need))
            a2 = self.sel[need, p2]
            ok = self.c[need, a2] >= 2
            a[need[ok]] = a2[ok]
            apos[need[ok]] = p2[ok]
            need = need[~ok]
            tries += 1
        # choose b: local (neighbour of a, excluding a) or global random unselected
        local = (modes == 1) | (modes == 3)
        b = np.empty(R, dtype=np.int32)
        li = np.nonzero(local)[0]
        if len(li):
            off = rng.integers(1, len(common.OFFS), size=len(li))
            b[li] = nb[a[li], off]
        gi = np.nonzero(~local)[0]
        if len(gi):
            v = rng.integers(0, N, size=len(gi))
            bad = self.S[gi, v]
            while np.any(bad):
                v[bad] = rng.integers(0, N, size=int(bad.sum()))
                bad = self.S[gi, v]
            b[gi] = v
        # a local candidate can be an occupied vertex (incl. a itself): resample it
        bad = self.S[rows, b]
        guard = 0
        while np.any(bad) and guard < 50:
            bi = np.nonzero(bad)[0]
            v = rng.integers(0, N, size=len(bi))
            keep = ~self.S[bi, v]
            b[bi[keep]] = v[keep]
            bad = self.S[rows, b]
            guard += 1
        assert not np.any(bad), 'could not find unoccupied b'
        ca = self.c[rows, a].astype(np.int32)
        cb = self.c[rows, b].astype(np.int32)
        adj = self.compute_adj(a, b).astype(np.int32)
        delta = cb - ca + 1 - adj
        # Metropolis accept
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
            self.E[ai] += delta[ai]
            self.S[ai, aa] = False
            self.S[ai, bb] = True
            self.sel[ai, apos[ai]] = bb
            self.c[ai[:, None], nb[aa]] -= 1
            self.c[ai[:, None], nb[bb]] += 1
        return int(delta.min()) if len(delta) else 0, int(acc.sum())

    def pt_swap(self):
        """Replica-exchange sweeps between adjacent temperature levels.
        Expects replica r = level * C + chain, with C chains per level."""
        raise NotImplementedError

    def snapshot_row(self, r):
        ids = self.sel[r].copy()
        return ids, int(self.E[r])
