"""Exact discrete Z7^d witness utilities for lq-p1-w18 (d=8 SA/PT).

Two independent exact zero-conflict verifiers:
  (i)  big-integer bitmask dilation over the 7^d flat index space;
  (ii) direct chunked cyclic-coordinate Chebyshev test.
"""
import hashlib
import json
import os

import numpy as np


def load_points_txt(path):
    pts = []
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(t) for t in s.split()))
    return pts


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------
# Method (i): exact big-integer bitmask dilation
# ----------------------------------------------------------------------------
_MASK_CACHE = {}


def _dilation_masks(d):
    if d in _MASK_CACHE:
        return _MASK_CACHE[d]
    N = 7 ** d
    full = (1 << N) - 1
    masks = []
    for j in range(d):
        s = 7 ** j
        period = 7 * s
        # top cell: x_j == 6 ; bottom cell: x_j == 0
        top_pat = ((1 << s) - 1) << (6 * s)
        bot_pat = (1 << s) - 1
        rep = 0
        # geometric repetition factor: sum_{k=0}^{N/period-1} 2^{k*period}
        count = N // period
        # build via doubling
        rep = 1
        cur = 1
        # geometric sum with ratio 2^period and count terms
        # use formula ((1 << (period*count)) - 1) // ((1 << period) - 1)
        rep = ((1 << N) - 1) // ((1 << period) - 1)
        top = top_pat * rep
        bot = bot_pat * rep
        not_top = full ^ top
        not_bot = full ^ bot
        masks.append((s, top, bot, not_top, not_bot))
    _MASK_CACHE[d] = (N, full, masks)
    return _MASK_CACHE[d]


def occupancy_bits(pts, d):
    N, full, masks = _dilation_masks(d)
    assert len(pts) <= 7 ** d
    ints = []
    for p in pts:
        idx = 0
        s = 1
        for c in p:
            idx += int(c) * s
            s *= 7
        ints.append(idx)
    if len(set(ints)) != len(ints):
        raise ValueError("duplicate points")
    bits = 0
    # group into a bytearray then int.from_bytes is fast
    buf = bytearray((N + 7) // 8)
    for idx in ints:
        buf[idx >> 3] |= 1 << (idx & 7)
    return int.from_bytes(buf, "little")


def bitmask_verify(pts, d):
    """Return (ok, message). Method (i): exact big-int dilation."""
    N, full, masks = _dilation_masks(d)
    if len(pts) != len(set(map(tuple, pts))):
        return False, "duplicate points"
    for p in pts:
        if len(p) != d or any((not isinstance(c, (int, np.integer))) or c < 0 or c > 6 for c in p):
            return False, "bad coordinate"
    occ = occupancy_bits(pts, d)
    if occ.bit_count() != len(pts):
        return False, "occupancy popcount mismatch"
    dil = occ
    for j in range(d):
        s, top, bot, not_top, not_bot = masks[j]
        b = dil
        plus = ((b & not_top) << s) | ((b & top) >> (6 * s))
        minus = ((b & not_bot) >> s) | ((b & bot) << (6 * s))
        dil = b | plus | minus
    bad = occ & dil
    if bad != occ:
        # at least one occupied point has a distinct occupied neighbor
        extra = (bad ^ occ).bit_count()
        return False, "conflict detected (%d occupied bits have extra neighbors)" % extra
    return True, "ok (bitmask dilation)"


# ----------------------------------------------------------------------------
# Method (ii): direct cyclic Chebyshev pairwise test
# ----------------------------------------------------------------------------
def direct_verify(pts, d, chunk=512):
    """Return (ok, message). Method (ii): direct chunked pairwise test."""
    P = np.asarray(pts, dtype=np.int64)
    n = len(P)
    if P.shape != (n, d):
        return False, "shape mismatch"
    if P.min() < 0 or P.max() > 6:
        return False, "out of range"
    flat = P[:, 0].copy()
    mult = 1
    for j in range(d):
        flat = flat + P[:, j] * (7 ** j)
    if len(np.unique(flat)) != n:
        return False, "duplicates"
    for i in range(0, n, chunk):
        b = min(chunk, n - i)
        a = P[i:i + b, None, :]
        diff = a - P[None, :, :]
        cyc = np.minimum(diff % 7, (-diff) % 7)
        conf = np.all(cyc <= 1, axis=2)
        # clear self matches
        rows = np.arange(b)
        conf[rows, i + rows] = False
        if conf.any():
            return False, "conflict detected in chunk starting %d" % i
    return True, "ok (direct cyclic Chebyshev)"


def verify_both(pts, d):
    ok1, m1 = bitmask_verify(pts, d)
    ok2, m2 = direct_verify(pts, d)
    return (ok1 and ok2), m1, m2


def write_witness(path, witness_id, d, pts, method, notes):
    pts = [[int(c) for c in p] for p in pts]
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": int(d),
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "pod1_lower_records", "agent": "lq-p1-w18", "method": method},
        "notes": notes,
    }
    with open(path, "w") as f:
        json.dump(obj, f)
    return obj
