"""Shared exact helpers for d=6 Z_7^6 discrete-packing lower-bound search (lq-p1-w12, R2)."""
import hashlib
import json
from pathlib import Path

import numpy as np

D = 6
N = 7 ** D
STRIDE = np.array([7 ** j for j in range(D)], dtype=np.int64)
_OFF = np.array(np.meshgrid(*([[-1, 0, 1]] * D), indexing="ij")).reshape(D, -1).T.astype(np.int8)
OFFSETS = _OFF


def flat(p):
    return int(sum(int(p[j]) * (7 ** j) for j in range(D)))


def points_to_flat(pts):
    a = np.asarray(pts, dtype=np.int64)
    return (a * STRIDE).sum(axis=1)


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


def load_witness_json(path):
    doc = json.loads(Path(path).read_text())
    return doc, [tuple(int(c) for c in p) for p in doc["points"]]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_two_methods(pts, d=D):
    """Two independent exact zero-conflict checks for integer points in Z_7^d.

    Method A: big-integer bitmask dilation by the box {-1,0,1}^d via exact
      digit-wise cyclic rotations; conflict-free iff dilated mask intersect
      occupied mask has popcount == M.
    Method B: direct numpy integer pairwise cyclic Chebyshev distance.
    """
    pts = np.asarray(pts, dtype=np.int64)
    M = int(len(pts))
    n = 7 ** d
    detail = {"M": M, "d": d, "distinct": None, "methodA_ok": None, "methodB_ok": None}
    if pts.ndim != 2 or pts.shape[1] != d:
        detail["error"] = "bad shape %r" % (pts.shape,)
        return False, detail
    if not np.all((pts >= 0) & (pts <= 6)):
        detail["error"] = "coordinate out of range"
        return False, detail
    B = 0
    for p in pts:
        B |= 1 << int(sum(int(p[j]) * (7 ** j) for j in range(d)))
    distinct = (B.bit_count() == M)
    detail["distinct"] = bool(distinct)
    if not distinct:
        detail["methodA_ok"] = False
        detail["methodB_ok"] = False
        return False, detail

    idx_all = np.arange(n, dtype=np.int64)
    slice_masks = [[0] * 7 for _ in range(d)]
    for j in range(d):
        dig = (idx_all // (7 ** j)) % 7
        for k in range(7):
            bits = np.packbits((dig == k).astype(np.uint8), bitorder="little")
            slice_masks[j][k] = int.from_bytes(bits.tobytes(), "little")

    def rot_digit(mask, j):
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
    for j in range(d):
        up = rot_digit(dil, j)
        down = up
        for _ in range(5):
            down = rot_digit(down, j)  # total 6 rotations = -1 mod 7
        dil = dil | up | down
    inter = B & dil
    detail["methodA_popcount_intersection"] = int(inter.bit_count())
    detail["methodA_dilated_popcount"] = int(dil.bit_count())
    methodA_ok = (inter.bit_count() == M)
    detail["methodA_ok"] = bool(methodA_ok)

    okB = True
    first_bad = None
    chunk = 512
    i = 0
    while i < M and okB:
        j = min(M, i + chunk)
        diff = np.abs(pts[i:j, None, :] - pts[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        maxdist = dist.max(axis=2)
        conf = maxdist <= 1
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


def check_baseline_integer(M, d, baseline="3.2588407547461085"):
    """Exact integer check M > baseline**d using Fraction."""
    from fractions import Fraction
    b = Fraction(baseline)
    return bool(Fraction(M) > b ** d)


def write_witness(path, witness_id, pts, d, method, notes, extra_source=None):
    doc = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": int(len(pts)),
        "points": [[int(c) for c in p] for p in pts],
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w12",
            "method": method,
        },
        "notes": notes,
    }
    if extra_source:
        doc["source"].update(extra_source)
    Path(path).write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    return doc
