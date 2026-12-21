"""Shared exact utilities for Z7^d independent-set work (d <= 8).

Encoding: a point (x_0,...,x_{d-1}) -> int sum x_i * 7^i (little-endian base 7).
Dilation by the closed {0,+-1}^d box is done by 1-D cyclic OR-dilation along
each axis on a (7,)*d boolean array.
"""
import numpy as np

D = 8
P7 = 7


def load_points(path, d=8):
    pts = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = tuple(int(t) for t in s.split())
            if len(row) != d:
                raise ValueError(f"bad row {row!r}")
            if any(x < 0 or x > 6 for x in row):
                raise ValueError(f"out of range row {row!r}")
            pts.append(row)
    return pts


def points_to_indices(pts):
    """Big-endian base-7 encoding: after reshape((7,)*d), array axis c is
    coordinate c."""
    return encode_points(np.asarray(pts, dtype=np.int64))


def indices_to_points(idx, d=8):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.zeros((len(idx), d), dtype=np.int64)
    for c in range(d - 1, -1, -1):
        out[:, c] = idx % 7
        idx = idx // 7
    return out


def encode_points(P, d=8):
    P = np.asarray(P, dtype=np.int64)
    if P.ndim == 1:
        P = P[None, :]
    v = np.zeros(P.shape[0], dtype=np.int64)
    for c in range(d):
        v = v * 7 + P[:, c]
    return v


def grid_shape(d=8):
    return (7,) * d


def point_indicator(pts, d=8):
    idx = points_to_indices(pts)
    arr = np.zeros(7 ** d, dtype=bool)
    arr[idx] = True
    return arr.reshape(grid_shape(d))


def dilate(arr, axes=None):
    """Closed {0,+-1} cyclic dilation along the given axes."""
    out = arr.copy()
    d = arr.ndim
    if axes is None:
        axes = range(d)
    for ax in axes:
        out = out | np.roll(out, 1, axis=ax) | np.roll(out, -1, axis=ax)
    return out


def independent_part(C):
    """Given a boolean symmetric conflict adjacency matrix, return True iff
    no off-diagonal True entry. C may be a full matrix."""
    return not bool(np.any(np.triu(C, 1)))
