#!/usr/bin/env python3
"""Common utilities for C7^5 MILP / independent-set work (Round 2, lq-p2-w17)."""
from __future__ import annotations
import itertools, sys
from pathlib import Path
import numpy as np

D5 = 5
N5 = 7 ** 5  # 16807
_HERE = Path(__file__).resolve().parent
_SEED = _HERE.parents[4] / "seeds" / "d5_M367.txt"


def decode(labels, d=5):
    labels = np.atleast_1d(np.asarray(labels, dtype=np.int64))
    out = np.empty((len(labels), d), dtype=np.int64)
    x = labels.copy()
    for j in range(d - 1, -1, -1):
        out[:, j] = x % 7
        x //= 7
    return out


def encode(digits):
    digits = np.asarray(digits, dtype=np.int64)
    if digits.ndim == 1:
        digits = digits[None, :]
    w = np.array([7 ** (digits.shape[1] - 1 - j) for j in range(digits.shape[1])],
                 dtype=np.int64)
    return digits @ w


# all 3^5 - 1 nonzero forbidden differences (closed-neighbourhood cube)
_vals = np.array([0, 1, 6], dtype=np.int64)
_g = np.meshgrid(*([_vals] * 5), indexing="ij")
_Bdigit = np.stack([x.reshape(-1) for x in _g], axis=1)  # (243,5)
B_LABELS = encode(_Bdigit)  # includes 0
D_LABELS = B_LABELS[B_LABELS != 0]  # 242 nonzero conflicts
D_DIGITS = decode(D_LABELS)
IS_CUBE = np.zeros(N5, dtype=bool)
IS_CUBE[B_LABELS] = True


def load_seed(path=None):
    p = Path(path) if path else _SEED
    pts = []
    with open(p) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.replace(",", " ").split()]
            assert len(vals) == 5, s
            pts.append(vals)
    A = np.array(pts, dtype=np.int64) % 7
    return A


def labels_of(points):
    return encode(np.asarray(points, dtype=np.int64) % 7)


def neighbors_labels(v_labels):
    """All labels w adjacent to / equal to v (closed neighbourhood, 243 each).

    v_labels: (m,) int array. Returns (m,243) labels.
    """
    v = np.atleast_1d(np.asarray(v_labels, dtype=np.int64))
    vd = decode(v)
    out = (vd[:, None, :] + _Bdigit[None, :, :]) % 7
    return encode(out.reshape(-1, 5)).reshape(len(v), len(_Bdigit))


def is_independent_labels(labels):
    """Exact pairwise conflict check on distinct labels; returns (ok, first_bad_pair)."""
    labs = sorted(set(int(x) for x in labels))
    if len(labs) != len(labels):
        return False, ("duplicate", None)
    digs = decode(np.array(labs, dtype=np.int64))
    n = len(labs)
    for i in range(n):
        dd = (digs[i][None, :] - digs[:i]) % 7
        ll = encode(dd)
        if IS_CUBE[ll].any():
            j = int(np.flatnonzero(IS_CUBE[ll])[0])
            return False, (labs[i], labs[j])
    return True, None


def adj_matrix_rows(labels_subset):
    """Boolean adjacency (including self) among a small list of labels."""
    labs = np.asarray(labels_subset, dtype=np.int64)
    d = decode(labs)
    n = len(labs)
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        diff = (d - d[i][None, :]) % 7
        A[i] = IS_CUBE[encode(diff)]
    return A
