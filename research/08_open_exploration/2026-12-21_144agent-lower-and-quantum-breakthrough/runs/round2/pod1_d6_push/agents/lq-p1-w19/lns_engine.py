"""LNS release-and-repack engine for Z7^d independent sets (d=8).

State holds point set I (encoded idx, coords, M), the exact neighbourhood
count array cnt(q)=|N(q) cap I|, and offset table for the {0,+-1}^d box.

pool_of_release(R): exact set of q with N(q) cap I subseteq R (includes R).
max_independent_exact: bitset branch-and-bound MIS on an induced pool graph.
"""
import numpy as np

D = 6
N = 7 ** D


def make_offsets(d=D):
    return np.array(np.meshgrid(*[[-1, 0, 1]] * d, indexing="ij"),
                    dtype=np.int64).reshape(d, -1).T.copy()


class State:
    def __init__(self, pts, d=D):
        self.d = d
        self.N = 7 ** d
        P = np.asarray(pts, dtype=np.int64)
        self.P = P
        self.M = P.shape[0]
        self.idx = encode(P, d)
        I = np.zeros(self.N, dtype=bool)
        I[self.idx] = True
        self.I = I
        self.Igrid = I.reshape((7,) * d)
        a = self.Igrid.astype(np.int16)
        for ax in range(d):
            a = a + np.roll(a, 1, axis=ax) + np.roll(a, -1, axis=ax)
        self.cnt = a.reshape(-1)
        self.offs = make_offsets(d)  # (3^d, d)
        self.lut = np.full(self.N, -1, dtype=np.int32)
        self.lut[self.idx] = np.arange(self.M, dtype=np.int32)

    def box_indices(self, p_idx):
        """All encoded vertices in the closed box N(p) for encoded point p_idx."""
        p = indices_to_points(np.array([p_idx]), self.d)[0]
        Q = (p[None, :] + self.offs) % 7
        return encode(Q, self.d)

    def box_indices_coord(self, p):
        Q = (p[None, :] + self.offs) % 7
        return encode(Q, self.d)

    def pool_of_release(self, R_coords):
        """R_coords: (k,d) integer coords of removed I points (subset of I).
        Returns sorted unique encoded indices of the exact pool."""
        R = np.asarray(R_coords, dtype=np.int64)
        if R.size == 0:
            return np.flatnonzero(self.cnt >= 0)  # everything (not used)
        allidx = []
        for r in R:
            allidx.append(self.box_indices_coord(r))
        allidx = np.concatenate(allidx)
        uniq, lc = np.unique(allidx, return_counts=True)
        return uniq[self.cnt[uniq].astype(np.int64) == lc]

    def pool_of_release_idx(self, R_idx):
        """Same, given encoded I indices."""
        R = indices_to_points(np.asarray(R_idx, dtype=np.int64), self.d)
        return self.pool_of_release(R)

    def conflict_adj(self, pool_idx):
        """Bitset adjacency (list of Python ints) of the conflict graph on the
        encoded vertices pool_idx."""
        Q = indices_to_points(np.asarray(pool_idx, dtype=np.int64), self.d)
        k = Q.shape[0]
        # pairwise cyclic distance tensor (chunked to bound memory)
        adj = [0] * k
        if k == 0:
            return adj
        # compute in chunks of rows
        chunk = max(1, int(4e6 // max(1, k * self.d)))
        for a0 in range(0, k, chunk):
            a1 = min(k, a0 + chunk)
            diff = np.abs(Q[a0:a1, None, :] - Q[None, :, :])
            diff = np.minimum(diff, 7 - diff)
            conf = np.all(diff <= 1, axis=2)
            for r in range(a1 - a0):
                row = conf[r]
                row[a0 + r] = False
                bits = np.packbits(row.astype(np.uint8), bitorder="little")
                # convert packed bytes to python int efficiently
                v = int.from_bytes(bits.tobytes(), "little")
                adj[a0 + r] = v
        return adj


def encode(P, d=D):
    P = np.asarray(P, dtype=np.int64)
    if P.ndim == 1:
        P = P[None, :]
    v = np.zeros(P.shape[0], dtype=np.int64)
    for c in range(d):
        v = v * 7 + P[:, c]
    return v


def indices_to_points(idx, d=D):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.zeros((len(idx), d), dtype=np.int64)
    for c in range(d - 1, -1, -1):
        out[:, c] = idx % 7
        idx = idx // 7
    return out


def mis_greedy(k, adj, rng=None, rounds=1):
    """Greedy independent set on bitset-adjacency graph; returns list of vertices."""
    if rng is None:
        rng = np.random.default_rng(0)
    best = []
    for _ in range(rounds):
        rem = (1 << k) - 1
        chosen = []
        while rem:
            # choose vertex of minimum degree within rem (greedy)
            # sample all if k small else random order
            if k <= 2000:
                tmp = rem
                bv, bd = -1, 10 ** 9
                while tmp:
                    low = tmp & -tmp
                    i = low.bit_length() - 1
                    d = (adj[i] & rem).bit_count()
                    if d < bd:
                        bd = d
                        bv = i
                    tmp ^= low
                v = bv
            else:
                # random candidate order
                tmp = rem
                cand = []
                while tmp:
                    low = tmp & -tmp
                    cand.append(low.bit_length() - 1)
                    tmp ^= low
                order = rng.permutation(len(cand))
                v = cand[order[0]]
            chosen.append(v)
            rem &= ~adj[v]
            rem &= ~(1 << v)
        if len(chosen) > len(best):
            best = chosen
    return best


def mis_exact(k, adj, node_limit=None, init_best=None):
    """Exact branch-and-bound MIS on bitset graph (k vertices).
    Returns (best_list, nodes, proved_optimal).
    """
    best = list(init_best) if init_best is not None else []
    nodes = 0
    status = {"proved": True}

    def rec(cand, chosen):
        nonlocal best, nodes
        nodes += 1
        if node_limit is not None and nodes > node_limit:
            status["proved"] = False
            return
        if not cand:
            if len(chosen) > len(best):
                best = list(chosen)
            return
        if len(chosen) + cand.bit_count() <= len(best):
            return
        # branching vertex: max degree in cand (tie: low index)
        tmp = cand
        bv, bd = -1, -1
        while tmp:
            low = tmp & -tmp
            i = low.bit_length() - 1
            d = (adj[i] & cand).bit_count()
            if d > bd:
                bd = d
                bv = i
                if d == cand.bit_count() - 1:
                    break
            tmp ^= low
        v = bv
        # include v
        chosen.append(v)
        rec(cand & ~adj[v] & ~(1 << v), chosen)
        chosen.pop()
        if node_limit is not None and nodes > node_limit:
            status["proved"] = False
            return
        # exclude v
        rec(cand & ~(1 << v), chosen)

    rec((1 << k) - 1, [])
    return best, nodes, status["proved"]
