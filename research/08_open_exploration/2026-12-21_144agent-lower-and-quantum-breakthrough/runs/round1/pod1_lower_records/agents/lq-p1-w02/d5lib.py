"""Shared exact utilities for d=5 Z_7^5 king-packing independent sets.

This module contains only deterministic integer / bitmask routines and numpy
bookkeeping helpers. It never claims a record by itself: verify_witness.py is
the independent two-method exact checker.
"""
import hashlib
import itertools
import json

import numpy as np

D = 5
BASE = 7
N = BASE ** D  # 16807
BALL = 3 ** D  # 243

POW7 = [BASE ** (D - 1 - j) for j in range(D)]


def encode(coords):
    v = 0
    for c in coords:
        v = v * BASE + c
    return v


def decode(idx):
    cs = [0] * D
    for j in range(D - 1, -1, -1):
        cs[j] = idx % BASE
        idx //= BASE
    return tuple(cs)


def load_points_txt(path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) != D:
                raise ValueError(f"bad line: {line!r}")
            p = tuple(int(x) for x in parts)
            if any(x < 0 or x >= BASE for x in p):
                raise ValueError(f"out of range: {p}")
            pts.append(p)
    return pts


def canonical_points(pts):
    return sorted(pts)


def points_to_ids(pts):
    ids = [encode(p) for p in pts]
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate points")
    return ids


def build_ball_table():
    """balls[idx, :] = all vertices conflicting with idx (includes idx), 243."""
    digits = np.empty((N, D), dtype=np.int8)
    t = np.arange(N, dtype=np.int32)
    for j in range(D - 1, -1, -1):
        digits[:, j] = t % BASE
        t //= BASE
    deltas = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int8)
    assert deltas.shape == (BALL, D)
    balls = np.empty((N, BALL), dtype=np.int32)
    for k in range(BALL):
        shifted = (digits + deltas[k]) % BASE
        enc = np.zeros(N, dtype=np.int32)
        for j in range(D):
            enc = enc * BASE + shifted[:, j]
        balls[:, k] = enc
    return balls


def ball_masks_python(ids):
    """Exact Python big-int bitmasks for balls of the given vertex ids.

    Bit i corresponds to vertex i (0..16806). Returned dict id -> mask.
    """
    out = {}
    shifts_cache = None
    for v in ids:
        if v in out:
            continue
        ds = decode(v)
        m = 0
        for delta in itertools.product((-1, 0, 1), repeat=D):
            c = tuple((ds[j] + delta[j]) % BASE for j in range(D))
            m |= 1 << encode(c)
        out[v] = m
    return out


def full_mask(ids):
    m = 0
    for v in ids:
        m |= 1 << v
    return m


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def save_witness(path, pts, witness_id, method, notes, claimed_M=None):
    pts = sorted(tuple(int(c) for c in p) for p in pts)
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": len(pts) if claimed_M is None else claimed_M,
        "points": [list(p) for p in pts],
        "source": {
            "pod": "pod1_lower_records",
            "agent": "lq-p1-w02",
            "method": method,
        },
        "notes": notes,
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1, sort_keys=False)
        f.write("\n")
    return obj
