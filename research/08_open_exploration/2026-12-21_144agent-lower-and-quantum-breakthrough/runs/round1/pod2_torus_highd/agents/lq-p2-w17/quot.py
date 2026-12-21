#!/usr/bin/env python3
"""Subgroup-quotient discrete code tools for Z_7^10 / H.

All arithmetic in F7. Exact integer computations only for certificates.
"""
from __future__ import annotations
import itertools
import numpy as np

P = 7
D = 10
N_CUBE = 3 ** D  # 59049


def rref(basis):
    """RREF of list of integer vectors over F7. Returns (rows, pivots)."""
    rows = [np.array(v, dtype=np.int64) % 7 for v in basis]
    m = len(rows)
    pivots = []
    r = 0
    for c in range(D):
        if r >= m:
            break
        piv = None
        for i in range(r, m):
            if rows[i][c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(int(rows[r][c]), -1, 7)
        rows[r] = (rows[r] * inv) % 7
        for i in range(m):
            if i != r and rows[i][c] != 0:
                rows[i] = (rows[i] - int(rows[i][c]) * rows[r]) % 7
        pivots.append(c)
        r += 1
    rows = rows[:r]
    return rows, pivots


def span_elements(rows):
    """All 7^k combinations of RREF rows; returns (n,10) array mod 7."""
    k = len(rows)
    if k == 0:
        return np.zeros((1, D), dtype=np.int16)
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int16)
    R = np.array(rows, dtype=np.int16) % 7
    return (coeffs @ R) % 7


def in_cube_set(v):
    """Vector over F7 represented in 0..6; check v in {-1,0,1} = {0,1,6}."""
    v = v % 7
    return np.all((v == 0) | (v == 1) | (v == 6))


def h_avoids_cube(rows):
    """Check H cap B = {0}: every nonzero element of H has a coord not in {0,1,6}."""
    E = span_elements(rows)
    mask_bad = np.all((E == 0) | (E == 1) | (E == 6), axis=1)
    # only the zero combination may be bad
    return int(mask_bad.sum()) == 1


def cube_points():
    vals = np.array([0, 1, 6], dtype=np.int16)  # 0, +1, -1 mod 7
    grids = np.meshgrid(*([vals] * D), indexing="ij")
    return np.stack([g.reshape(-1) for g in grids], axis=1)


_CUBE = None


def get_cube():
    global _CUBE
    if _CUBE is None:
        _CUBE = cube_points()
    return _CUBE


def coset_labels(rows, pivots, pts):
    """Map pts (n,10) in F7 to coset labels in F7^(10-k) base-7 integer.

    RREF rows: subtract multiples of rows to zero out pivot coordinates.
    Returns (labels int64 array, nonpivot list).
    """
    R = np.array(rows, dtype=np.int64) % 7
    V = pts.astype(np.int64) % 7
    V = V.copy()
    for i, p in enumerate(pivots):
        c = V[:, p]
        V = (V - c[:, None] * R[i][None, :]) % 7
    nonpiv = [j for j in range(D) if j not in pivots]
    labs = np.zeros(len(pts), dtype=np.int64)
    for j in nonpiv:
        labs = labs * 7 + V[:, j]
    return labs, nonpiv


def image_F(rows, pivots=None):
    """Return sorted int array of F = image of cube B in G."""
    if pivots is None:
        rows, pivots = rref(rows)
    labs, nonpiv = coset_labels(rows, pivots, get_cube())
    return np.unique(labs), nonpiv, (rows, pivots)


def cube_label_vec(rows, pivots, v):
    """Label of single vector or (n,10) array."""
    return coset_labels(rows, pivots, np.atleast_2d(np.asarray(v)))


def decode_label(lab, nonpiv):
    """label int -> vector in F7^10 (zeros on pivots)."""
    t = len(nonpiv)
    v = np.zeros(D, dtype=np.int64)
    x = int(lab)
    for j in reversed(nonpiv):
        v[j] = x % 7
        x //= 7
    return v


def lift_coset(lab, rows, pivots, nonpiv):
    """Canonical representative (zeros on pivots) of coset."""
    return decode_label(lab, nonpiv)
