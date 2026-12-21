"""Exact linear algebra over GF(2), using Python ints as bit rows.

No floating point and no third-party dependency is used here.
A row is an int whose bit j is the coefficient of column j.
"""

from __future__ import annotations


def gf2_rank(rows):
    """Rank over GF(2) by Gaussian elimination on bit-packed rows."""
    basis = {}
    rank = 0
    for x in rows:
        x = int(x)
        while x:
            p = x.bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                rank += 1
                break
    return rank


def gf2_nullspace(rows, ncols):
    """Basis of the right nullspace of the matrix whose rows are given.

    Returns a list of ints (vectors) of length ncols each.
    """
    # Row-reduce rows, keeping pivots keyed by highest bit.
    basis = {}
    for x in rows:
        x = int(x)
        while x:
            p = x.bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    pivots = sorted(basis.keys(), reverse=True)
    pivot_set = set(pivots)
    free = [j for j in range(ncols) if j not in pivot_set]
    out = []
    for f in free:
        v = 1 << f
        # back-substitute: for each pivot p, coefficient of p is
        # dot(basis[p] without p, v); add p if 1.
        for p in pivots:
            row = basis[p]
            # coefficient at p is 1; set it so row dot v = 0
            if ((row & v).bit_count() & 1):
                v |= (1 << p)
        out.append(v)
    return out


def gf2_rank_columns(rows, ncols):
    """Rank of the matrix given by rows (same as gf2_rank)."""
    return gf2_rank(rows)


def bits_of(x, n=-1):
    """Return sorted list of set bit positions of int x (optionally limit)."""
    out = []
    while x:
        low = x & -x
        out.append(low.bit_length() - 1)
        x ^= low
    if n >= 0:
        out = [j for j in out if j < n]
    return out
