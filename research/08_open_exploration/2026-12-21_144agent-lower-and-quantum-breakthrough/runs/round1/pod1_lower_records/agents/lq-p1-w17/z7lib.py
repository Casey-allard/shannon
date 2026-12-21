"""Shared library for d=8 Z_7^d lower-bound LNS/tabu work (agent lq-p1-w17).

Grid Z_7^8 is stored as a flat numpy array of length 7**8 = 5,764,801, big-endian
base-7 (coordinate 0 is the most significant digit), reshaped to (7,)*8 so axis j
is coordinate j.

Conflict: two distinct points conflict iff every coordinate has cyclic distance
<= 1 (i.e. they agree up to +-1 mod 7 in all 8 coordinates).  Equivalently the
closed neighbourhood N[p] = p + {-1,0,1}^8 (cyclic) has size 3^8 = 6561.
An independent set S is a packing; forb[p] = |S cap N[p]|; S is independent iff
forb[x] == 1 for every x in S (the point itself is always counted).

Zero external dependencies beyond numpy.
"""
import numpy as np

D = 8
SEVEN = 7
TOTAL = SEVEN ** D  # 5764801
W8 = SEVEN ** np.arange(D - 1, -1, -1, dtype=np.int64)  # big-endian weights


def load_seed(path, d=D):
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


def decode(idx, d=D):
    """flat big-endian base-7 indices -> (n,d) int64 coordinate array."""
    idx = np.atleast_1d(np.asarray(idx, dtype=np.int64))
    out = np.empty((idx.size, d), dtype=np.int64)
    r = idx.copy()
    for j in range(d - 1, -1, -1):
        out[:, j] = r % SEVEN
        r //= SEVEN
    return out


def encode(pts):
    pts = np.asarray(pts, dtype=np.int64)
    return (pts * W8).sum(axis=1)


def build_forb_idx(occ_idx):
    """Exact forbidden-count array from occupied flat indices, via separable
    3-point cyclic rolling sums along each of the 8 axes."""
    occ = np.zeros(TOTAL, dtype=np.uint16)
    occ[occ_idx] = 1
    t = occ.reshape((SEVEN,) * D)
    for axis in range(D):
        t = t + np.roll(t, 1, axis) + np.roll(t, -1, axis)
    return t.reshape(TOTAL)


def coords_of(flat):
    return decode(flat)


def nbhd_slices(c, d=D):
    """tuple of index arrays for np.ix_ neighbourhood of coordinate vector c."""
    return tuple(np.array([(c[j] - 1) % SEVEN, c[j] % SEVEN, (c[j] + 1) % SEVEN],
                          dtype=np.int64) for j in range(d))


def cyclic_dist(a, b, d=D):
    """coordinate-wise cyclic distance matrix-ish helper for small arrays."""
    diff = np.abs(np.asarray(a, dtype=np.int64)[:, None, :] -
                  np.asarray(b, dtype=np.int64)[None, :, :])
    return np.minimum(diff, SEVEN - diff)


def conflicts_exact(pts, d=D):
    """Return number of conflicting unordered pairs (pure exact integer check).
    O(M^2) with vectorisation; use only for independent verification."""
    pts = np.asarray(pts, dtype=np.int64)
    m = pts.shape[0]
    cnt = 0
    for i in range(0, m, 256):
        block = pts[i:i + 256]
        diff = np.abs(block[:, None, :] - pts[None, :, :])
        dist = np.minimum(diff, SEVEN - diff)
        bad = (dist <= 1).all(axis=2)
        # only count j > global row index
        rows = np.arange(i, i + block.shape[0])[:, None]
        cols = np.arange(m)[None, :]
        cnt += int((bad & (cols > rows)).sum())
    return cnt


# ---------------------------------------------------------------------------
# Fast flat-index neighbourhoods (big-endian layout)
# ---------------------------------------------------------------------------
import itertools as _it

_OFF = np.array(list(_it.product((-1, 0, 1), repeat=8)), dtype=np.int8)
_DW = (_OFF.astype(np.int64) * W8).sum(axis=1)
_LO = [_OFF[:, j] == -1 for j in range(8)]
_HI = [_OFF[:, j] == 1 for j in range(8)]
_POW3 = [3 ** j for j in range(8)]


class Nbr:
    """Callable: (base_flat_index, coord_vector) -> int64 array of 6561
    distinct flat indices of the cyclic closed neighbourhood N[p]."""

    def __init__(self):
        self.cache = {}

    def key_of(self, c):
        k = 0
        for j in range(8):
            v = int(c[j])
            if v == 0:
                k += _POW3[j]
            elif v == 6:
                k += 2 * _POW3[j]
        return k

    def mask_correction(self, key):
        corr = np.zeros(6561, dtype=np.int64)
        k = key
        for j in range(8):
            b = k % 3
            k //= 3
            if b == 1:
                corr[_LO[j]] += 7 * W8[j]
            elif b == 2:
                corr[_HI[j]] -= 7 * W8[j]
        return corr

    def __call__(self, base, c):
        key = self.key_of(c)
        corr = self.cache.get(key)
        if corr is None:
            corr = self.mask_correction(key)
            self.cache[key] = corr
        return base + _DW + corr


def mis_exact_from_compat(adj):
    """Maximum independent set of a compatibility graph given as bitmask list
    adj[i] (bit j set iff i,j compatible).  Exact branch & bound (small n)."""
    n = len(adj)
    best = [0]

    def expand(cand, size):
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if size > best[0]:
                best[0] = size
            return
        while cand:
            if size + cand.bit_count() <= best[0]:
                return
            v = (cand & -cand).bit_length() - 1
            cand &= ~(1 << v)
            expand(cand & adj[v], size + 1)
        if size > best[0]:
            best[0] = size

    expand((1 << n) - 1, 0)
    return best[0]


def mis_exact_with_set(adj):
    """Same as mis_exact_from_compat but also returns one optimal set."""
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
