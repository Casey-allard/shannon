"""Shared library for d=6 Z_7^d lower-bound star-exchange / LNS work.

Agent lq-p1-w17, Round 2 (pod1_d6_push).  Derived from the Round-1 d=8 library,
generalised to dimension D (default 6).

Grid Z_7^D is stored as a flat numpy array of length 7**D, big-endian base-7
(coordinate 0 is the most significant digit), reshaped to (7,)*D so axis j is
coordinate j.

Conflict: two distinct points conflict iff every coordinate has cyclic distance
<= 1 (mod 7).  Closed neighbourhood N[p] = p + {-1,0,1}^D (cyclic), size 3^D.
forb[p] = |S cap N[p]|; S is independent iff forb[x] == 1 for every x in S.

Zero dependencies beyond numpy.
"""
import itertools as _it
import json

import numpy as np

D = 6
SEVEN = 7
TOTAL = SEVEN ** D  # 117649
W = SEVEN ** np.arange(D - 1, -1, -1, dtype=np.int64)


def set_dim(d):
    global D, TOTAL, W
    D = int(d)
    TOTAL = SEVEN ** D
    W = SEVEN ** np.arange(D - 1, -1, -1, dtype=np.int64)


def load_points(path, d=D):
    """Load explicit integer points from a WITNESS_FORMAT JSON witness or a
    plain text seed (whitespace-separated integer rows, '#' comments)."""
    if path.endswith('.json'):
        with open(path) as f:
            obj = json.load(f)
        pts = np.array(obj['points'], dtype=np.int64)
        if pts.ndim != 2 or pts.shape[1] != d:
            raise ValueError(f"bad witness shape {pts.shape} for d={d}")
        return pts
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            rows.append([int(x) for x in s.split()])
    pts = np.array(rows, dtype=np.int64)
    if pts.ndim != 2 or pts.shape[1] != d:
        raise ValueError(f"bad seed shape {pts.shape} for d={d}")
    return pts


def decode(idx, d=None):
    """flat big-endian base-7 indices -> (n,d) int64 coordinate array."""
    if d is None:
        d = D
    idx = np.atleast_1d(np.asarray(idx, dtype=np.int64))
    out = np.empty((idx.size, d), dtype=np.int64)
    r = idx.copy()
    for j in range(d - 1, -1, -1):
        out[:, j] = r % SEVEN
        r //= SEVEN
    return out


def encode(pts, d=None):
    if d is None:
        d = D
    w = SEVEN ** np.arange(d - 1, -1, -1, dtype=np.int64)
    pts = np.asarray(pts, dtype=np.int64)
    return (pts * w).sum(axis=1)


def build_forb_idx(occ_idx, d=None):
    """Exact forbidden-count array from occupied flat indices via separable
    3-point cyclic rolling sums along each axis (uint16)."""
    if d is None:
        d = D
    occ = np.zeros(SEVEN ** d, dtype=np.uint16)
    occ[occ_idx] = 1
    t = occ.reshape((SEVEN,) * d)
    for axis in range(d):
        t = t + np.roll(t, 1, axis) + np.roll(t, -1, axis)
    return t.reshape(SEVEN ** d)


# ---------------------------------------------------------------------------
# Fast flat-index neighbourhoods (big-endian layout)
# ---------------------------------------------------------------------------
class Nbr:
    """Callable: (base_flat_index, coord_vector) -> int64 array of 3^D distinct
    flat indices of the cyclic closed neighbourhood N[p]."""

    def __init__(self, d=None):
        self.d = D if d is None else d
        self.off = np.array(list(_it.product((-1, 0, 1), repeat=self.d)), dtype=np.int8)
        self.dw = (self.off.astype(np.int64) * W).sum(axis=1)
        self.lo = [self.off[:, j] == -1 for j in range(self.d)]
        self.hi = [self.off[:, j] == 1 for j in range(self.d)]
        self.pow3 = [3 ** j for j in range(self.d)]
        self.cache = {}

    def key_of(self, c):
        k = 0
        for j in range(self.d):
            v = int(c[j])
            if v == 0:
                k += self.pow3[j]
            elif v == 6:
                k += 2 * self.pow3[j]
        return k

    def mask_correction(self, key):
        corr = np.zeros(3 ** self.d, dtype=np.int64)
        k = key
        for j in range(self.d):
            b = k % 3
            k //= 3
            if b == 1:
                corr[self.lo[j]] += 7 * W[j]
            elif b == 2:
                corr[self.hi[j]] -= 7 * W[j]
        return corr

    def __call__(self, base, c):
        key = self.key_of(c)
        corr = self.cache.get(key)
        if corr is None:
            corr = self.mask_correction(key)
            self.cache[key] = corr
        return base + self.dw + corr


def mis_exact_with_set(adj):
    """Maximum independent set of a graph given compatibility bitmasks adj[i]
    (bit j set iff i,j compatible).  Exact branch & bound; returns (size, mask)."""
    n = len(adj)
    best = [0, 0]

    def expand(cand, chosen):
        size = chosen.bit_count()
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if size > best[0]:
                best[0] = size
                best[1] = chosen
            return
        while cand:
            if size + cand.bit_count() <= best[0]:
                return
            v = (cand & -cand).bit_length() - 1
            cand &= ~(1 << v)
            expand(cand & adj[v], chosen | (1 << v))
        if size > best[0]:
            best[0] = size
            best[1] = chosen

    expand((1 << n) - 1, 0)
    return best[0], best[1]


def extras_max_gain(confl, compat):
    """confl: Python int bitmasks over R (which R-points an extra conflicts
    with); compat: bitmasks over X (compatibility among extras).
    Returns (best gain, best chosen mask), gain = |X'| - |union confl|."""
    n = len(confl)
    if n == 0:
        return 0, 0
    best = [0, 0]

    def rec(cand, chosen_cnt, chosen_mask, forb):
        g = chosen_cnt - forb.bit_count()
        if g > best[0]:
            best[0] = g
            best[1] = chosen_mask
        while cand:
            if chosen_cnt + cand.bit_count() - forb.bit_count() <= best[0]:
                return
            lb = cand & -cand
            v = lb.bit_length() - 1
            cand ^= lb
            rec(cand & compat[v], chosen_cnt + 1, chosen_mask | lb, forb | confl[v])

    rec((1 << n) - 1, 0, 0, 0)
    return best[0], best[1]


def compat_masks(coords):
    """bitmask adjacency of compatibility (non-conflict) among rows of coords."""
    n = coords.shape[0]
    if n <= 1:
        return [0] * n
    c = coords.astype(np.int64)
    diff = np.abs(c[:, None, :] - c[None, :, :])
    dist = np.minimum(diff, SEVEN - diff)
    conf = (dist <= 1).all(axis=2)
    np.fill_diagonal(conf, True)
    compat = ~conf
    adj = []
    for i in range(n):
        bits = 0
        for j in np.flatnonzero(compat[i]).tolist():
            bits |= 1 << j
        adj.append(bits)
    return adj


def conflicts_exact_pairwise(pts, d=None):
    """Exact count of conflicting unordered pairs (direct cyclic coordinate
    Chebyshev test, integer arithmetic)."""
    if d is None:
        d = D
    pts = np.asarray(pts, dtype=np.int64)
    m = pts.shape[0]
    cnt = 0
    minmax = 99
    for i in range(m - 1):
        diff = np.abs(pts[i + 1:] - pts[i])
        dist = np.minimum(diff, SEVEN - diff)
        maxd = dist.max(axis=1)
        bad = (dist <= 1).all(axis=1)
        cnt += int(bad.sum())
        v = int(maxd.min())
        if v < minmax:
            minmax = v
    return cnt, minmax
