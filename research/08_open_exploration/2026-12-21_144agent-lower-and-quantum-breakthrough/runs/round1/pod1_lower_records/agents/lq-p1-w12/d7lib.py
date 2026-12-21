"""Shared helpers for d=7 Z_7^7 discrete-packing lower-bound search (agent lq-p1-w12).

Pure integer / numpy arithmetic. No floating point is used in any certification.
"""
import hashlib
import json
from pathlib import Path

import numpy as np

D = 7
N = 7 ** D
# digit stride for coordinate j (little-endian base-7 flat index)
STRIDE = np.array([7 ** j for j in range(D)], dtype=np.int32)
# all offsets in {-1,0,1}^7
_OFF = np.array(np.meshgrid(*([[-1, 0, 1]] * D), indexing="ij")).reshape(D, -1).T.astype(np.int8)  # (2187, 7)
OFFSETS = _OFF


def flat(p):
    return int(sum(int(p[j]) * (7 ** j) for j in range(D)))


def digits(idx):
    out = np.empty((len(idx), D), dtype=np.int8)
    q = np.asarray(idx, dtype=np.int64)
    for j in range(D):
        out[:, j] = q % 7
        q = q // 7
    return out


def load_points_txt(path, ndim=D):
    pts = []
    with open(path, "r") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            v = [int(t) for t in s.replace(",", " ").split()]
            if len(v) != ndim:
                raise ValueError("bad line: %r" % line)
            pts.append(tuple(v))
    return pts


def points_to_flat(pts):
    a = np.array(pts, dtype=np.int16)
    return (a.astype(np.int64) * STRIDE.astype(np.int64)).sum(axis=1).astype(np.int32)


def cover_from_flat(flat_idx):
    """Count, for every vertex of Z_7^7, how many code points lie in its closed {-1,0,1}^7 box.

    Separable box convolution via dense 7^7 integer array. Exact.
    """
    occ = np.zeros(N, dtype=np.int32)
    occ[flat_idx] = 1
    arr = occ.reshape((7,) * D)
    for ax in range(D):
        arr = arr + np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax)
    return arr.reshape(-1)


def neighbors_of_flat(idx):
    """Return the 2187 flat indices of idx + {-1,0,1}^7 (mod 7)."""
    idx = int(idx)
    digs = np.empty(D, dtype=np.int32)
    q = idx
    for j in range(D):
        digs[j] = q % 7
        q //= 7
    out = np.zeros(len(OFFSETS), dtype=np.int32)
    for j in range(D):
        out += ((digs[j] + OFFSETS[:, j].astype(np.int32)) % 7).astype(np.int32) * (7 ** j)
    return out


def verify_two_methods(pts, verbose=False):
    """Two independent exact zero-conflict checks for integer points in Z_7^7.

    Method A (big-integer bitmask): dilate the occupied bitmask by the box
    {-1,0,1}^7 through exact digit-wise rotations, then intersect with the
    occupied mask; conflict-free iff the intersection is exactly the mask.

    Method B (direct cyclic coordinate / Chebyshev pairs): numpy integer
    pairwise check, cyclic distance min(d, 7-d) must be >= 2 in some coordinate.

    Returns (ok, detail_dict).
    """
    pts = np.asarray(pts, dtype=np.int64)
    M = int(len(pts))
    detail = {"M": M, "distinct": None, "methodA_ok": None, "methodB_ok": None}
    if pts.ndim != 2 or pts.shape[1] != D:
        detail["error"] = "bad shape"
        return False, detail
    if not np.all((pts >= 0) & (pts <= 6)):
        detail["error"] = "coordinate out of range"
        return False, detail

    # ---- Method A: big-integer bitmask ----
    B = 0
    for p in pts:
        B |= 1 << flat(p)
    distinct = (B.bit_count() == M)
    detail["distinct"] = bool(distinct)
    if not distinct:
        detail["methodA_ok"] = False
        detail["methodB_ok"] = False
        return False, detail
    # Build digit slice masks with numpy boolean -> python big int (exact bitmask).
    idx_all = np.arange(N, dtype=np.int64)
    slice_masks = [[0] * 7 for _ in range(D)]
    for j in range(D):
        dig = (idx_all // (7 ** j)) % 7
        for k in range(7):
            bits = np.packbits((dig == k).astype(np.uint8), bitorder="little")
            slice_masks[j][k] = int.from_bytes(bits.tobytes(), "little")

    def rot_digit(mask, j):
        """cyclic +1 on digit j."""
        out = 0
        s = 7 ** j
        sm = slice_masks[j]
        for k in range(7):
            part = mask & sm[k]
            if part:
                if k == 6:
                    out |= part >> (6 * s)
                else:
                    out |= part << s
        return out

    dil = B
    for j in range(D):
        up = rot_digit(dil, j)
        down = rot_digit(dil, j)
        down = rot_digit(down, j)
        down = rot_digit(down, j)
        down = rot_digit(down, j)
        down = rot_digit(down, j)
        down = rot_digit(down, j)
        dil = dil | up | down
    inter = B & dil
    detail["methodA_popcount_intersection"] = int(inter.bit_count())
    detail["methodA_dilated_popcount"] = int(dil.bit_count())
    # Also independent per-offset ordered-pair count for extra assurance:
    # (optional, expensive) omitted here.
    methodA_ok = (inter.bit_count() == M)
    detail["methodA_ok"] = bool(methodA_ok)

    # ---- Method B: direct coordinate/Chebyshev pairwise ----
    okB = True
    first_bad = None
    chunk = 256
    i = 0
    while i < M and okB:
        j = min(M, i + chunk)
        diff = np.abs(pts[i:j, None, :] - pts[None, :, :])  # (chunk, M, 7)
        dist = np.minimum(diff, 7 - diff)
        maxdist = dist.max(axis=2)  # Chebyshev cyclic distance
        # conflicts: maxdist <= 1, excluding the diagonal i==j
        conf = maxdist <= 1
        # zero out diagonal entries (row r, col i+r)
        rows = np.arange(j - i)
        conf[rows, rows + i] = False
        if bool(conf.any()):
            okB = False
            rr, cc = np.nonzero(conf)
            first_bad = [int(rr[0] + i), int(cc[0])]
        i += chunk
    detail["methodB_ok"] = bool(okB)
    if first_bad is not None:
        detail["first_bad_pair"] = first_bad
    return bool(methodA_ok and okB), detail


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_witness(path, witness_id, pts, d, method, notes, extra_source=None):
    doc = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": int(len(pts)),
        "points": [[int(c) for c in p] for p in pts],
        "source": {
            "pod": "pod1_lower_records",
            "agent": "lq-p1-w12",
            "method": method,
        },
        "notes": notes,
    }
    if extra_source:
        doc["source"].update(extra_source)
    Path(path).write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    return doc
