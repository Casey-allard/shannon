"""Shared exact / fast utilities for d=7 Z7^7 independent-set search.

Coordinate convention: point x = (x_0,...,x_6) in Z_7^7 maps to integer
index  sum_i x_i * 7^i.

Two points conflict (are confusable in C7^{⊠7}) iff for every coordinate i
the cyclic distance mod 7 is <= 1, i.e. their difference lies in
{-1,0,1}^7 minus {0}.  Equivalently, the closed Chebyshev-1 ball
B(x) = x + {-1,0,1}^7 (size 3^7 = 2187) contains y.
"""
import numpy as np

D = 7
N = 7 ** D                 # 823543
POW7 = (7 ** np.arange(D)).astype(np.int64)
OFFSETS = None             # (2187, 7) int8, row 0 = zero offset
OFFSET_IS_ZERO = None


def _build_offsets():
    global OFFSETS, OFFSET_IS_ZERO
    if OFFSETS is not None:
        return
    import itertools
    arr = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int8)
    # sort so zero vector is row 0
    zero = np.all(arr == 0, axis=1)
    order = np.concatenate([np.where(zero)[0], np.where(~zero)[0]])
    OFFSETS = arr[order]
    OFFSET_IS_ZERO = zero[order]
    assert OFFSETS.shape == (2187, D)


_build_offsets()
NOFF = OFFSETS.shape[0]    # 2187
# nonzero offsets only: 2186
NZOFFSETS = OFFSETS[~OFFSET_IS_ZERO]


def coords_to_index(coords):
    coords = np.asarray(coords, dtype=np.int64)
    return coords @ POW7


def index_to_coords(idx):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.empty(idx.shape + (D,), dtype=np.int8)
    r = idx.copy()
    for i in range(D):
        out[..., i] = (r % 7).astype(np.int8)
        r //= 7
    return out


ALL_COORDS = index_to_coords(np.arange(N, dtype=np.int64))  # (N,7) int8, 5.8 MB


def load_seed_txt(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            parts = s.split()
            if len(parts) != D:
                raise ValueError("bad line %r" % line)
            v = [int(p) for p in parts]
            if any(x < 0 or x > 6 for x in v):
                raise ValueError("coordinate out of range")
            pts.append(v)
    return np.array(pts, dtype=np.int8)


def points_to_idx(points):
    return np.asarray(points, dtype=np.int64) @ POW7


def neighbor_indices_for_point(idx):
    """(2187,) int32 indices of closed Chebyshev-1 neighbourhood of point idx."""
    c = ALL_COORDS[idx].astype(np.int16)
    nc = (c[None, :] + OFFSETS) % 7          # (2187,7)
    return (nc.astype(np.int64) @ POW7).astype(np.int32)


def neighbor_indices_for_points(idxs, chunk=256):
    """(len(idxs), 2187) int32 closed-neighbourhood indices, chunked."""
    idxs = np.asarray(idxs, dtype=np.int64)
    out = np.empty((len(idxs), NOFF), dtype=np.int32)
    for s in range(0, len(idxs), chunk):
        e = min(s + chunk, len(idxs))
        c = ALL_COORDS[idxs[s:e]].astype(np.int16)     # (b,7)
        nc = (c[:, None, :] + OFFSETS[None, :, :]) % 7  # (b,2187,7)
        out[s:e] = (nc.astype(np.int64) @ POW7).astype(np.int32)
    return out


def build_hit(idxs):
    """hit[v] = number of points of S whose closed ball contains v."""
    idxs = np.asarray(idxs, dtype=np.int64)
    nbr = neighbor_indices_for_points(idxs)             # (M,2187)
    hit = np.bincount(nbr.ravel(), minlength=N).astype(np.int32)
    return hit, nbr


def conflict_pairs_from_hit(hit, idxs):
    """Number of conflicting unordered pairs among occupied idxs."""
    idxs = np.asarray(idxs, dtype=np.int64)
    return int((hit[idxs].astype(np.int64) - 1).sum() // 2)


# ----------------------------------------------------------------------------
# Exact independent verifiers (two methods)
# ----------------------------------------------------------------------------
_DIGIT_MASKS = None


def _digit_masks():
    """M[i][v] = big-int bitmask of Z7^7 points whose i-th digit equals v."""
    global _DIGIT_MASKS
    if _DIGIT_MASKS is not None:
        return _DIGIT_MASKS
    masks = [[0] * 7 for _ in range(D)]
    for i in range(D):
        s = int(POW7[i])
        period = 7 * s
        # G has a 1 at every multiple of `period` below N
        G = ((1 << N) - 1) // ((1 << period) - 1)
        for v in range(7):
            masks[i][v] = (((1 << s) - 1) << (v * s)) * G
        # sanity: the 7 masks partition all N bits
        assert sum(masks[i][v].bit_count() for v in range(7)) == N
    _DIGIT_MASKS = masks
    return masks


def _translate_mask(S, off, masks):
    """Return bitmask T(S) where T(x) = x + off (coordinatewise mod 7)."""
    for i in range(D):
        o = int(off[i])
        if o == 0:
            continue
        r = o % 7
        s = int(POW7[i])
        Mi = masks[i]
        newS = 0
        for v in range(7):
            part = S & Mi[v]
            if part:
                w = (v + r) % 7
                shift = (w - v) * s
                if shift >= 0:
                    newS |= part << shift
                else:
                    newS |= part >> (-shift)
        S = newS
    return S


def verify_method_a_bitmask(points):
    """Exact method A: Python big-int bitmask + torus-translation test.

    S is a single 823543-bit Python integer.  For every nonzero offset
    off in {-1,0,1}^7 the bitmask of S translated by off is computed with
    coordinatewise mod-7 rotations, and (S & T(S)) must be empty.  Uses
    only Python arbitrary-precision integers (no numpy / no pairwise loop).
    """
    import itertools
    pts = [tuple(int(v) for v in p) for p in points]
    m = len(pts)
    if len(set(pts)) != m:
        return False, "duplicate points"
    for p in pts:
        if len(p) != D or any(v < 0 or v > 6 for v in p):
            return False, "coordinate out of range"
    S = 0
    for p in pts:
        idx = 0
        for i in range(D):
            idx += p[i] * (7 ** i)
        S |= (1 << idx)
    if S.bit_count() != m:
        return False, "bitcount mismatch"
    masks = _digit_masks()
    for off in itertools.product((-1, 0, 1), repeat=D):
        if all(o == 0 for o in off):
            continue
        T = _translate_mask(S, off, masks)
        if T & S:
            return False, "conflict at offset %r" % (off,)
    return True, "ok"


def verify_method_b_direct(points):
    """Exact method B: direct pairwise cyclic coordinate/Chebyshev test.

    Uses O(M^2) direct integer loops over pairs and coordinates
    (independent of the bitmask method and of any numpy state).
    """
    pts = [tuple(int(v) for v in p) for p in points]
    m = len(pts)
    if len(set(pts)) != m:
        return False, "duplicate points"
    for p in pts:
        if len(p) != D or any(v < 0 or v > 6 for v in p):
            return False, "coordinate out of range"
    # pure integer pair loop
    for i in range(m):
        a = pts[i]
        for j in range(i + 1, m):
            b = pts[j]
            ok = False
            for k in range(D):
                diff = a[k] - b[k]
                if diff < 0:
                    diff = -diff
                if diff > 3:
                    diff = 7 - diff
                if diff >= 2:
                    ok = True
                    break
            if not ok:
                return False, "conflict pair %d %d" % (i, j)
    return True, "ok"


def verify_method_b_fast(points):
    """Exact method B (fast, numpy int64): direct cyclic coordinate test.

    For every pair compute per-coordinate cyclic distance and check max >= 2.
    Chunked to bound memory.  Independent of method A's bitmasks.
    """
    P = np.asarray(points, dtype=np.int64)
    m = len(P)
    if P.shape != (m, D):
        return False, "bad shape"
    if np.any(P < 0) or np.any(P > 6):
        return False, "coordinate out of range"
    if len(set(map(tuple, P.tolist()))) != m:
        return False, "duplicate points"
    for s in range(0, m, 512):
        e = min(s + 512, m)
        diff = np.abs(P[s:e, None, :] - P[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        # conflict iff max over coords <= 1
        ok = (diff.max(axis=2) >= 2)
        # mask out diagonal (explicit index assignment; fill_diagonal on a
        # non-contiguous chunk view mis-writes in numpy 2.5)
        rows = np.arange(e - s)
        ok[rows, s + rows] = True
        if not ok.all():
            return False, "conflict pair"
    return True, "ok"


def canonical_sha256_bytes(data):
    import hashlib
    return hashlib.sha256(data).hexdigest()
