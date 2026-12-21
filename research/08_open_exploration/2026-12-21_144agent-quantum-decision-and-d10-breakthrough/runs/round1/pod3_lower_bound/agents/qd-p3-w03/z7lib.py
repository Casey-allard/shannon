#!/usr/bin/env python3
"""Exact integer helpers for the d=5 factor Z7^5 and d=10 = Z7^5 x Z7^5.

All arithmetic is exact integer / boolean numpy.  No floating point decides any
conflict or size.

Conflict in C7^boxtimes 5: two words a,b in Z7^5 conflict iff for every coord i
the cyclic difference (a_i - b_i) mod 7 lies in {0,1,6}, i.e. iff
a - b lies in BOX = {0,1,6}^5 (mod 7).
"""
import itertools
import numpy as np

D = 5
SIZE = 7 ** D
POW7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
BOX_OFFS = np.array(list(itertools.product((0, 1, 6), repeat=D)), dtype=np.int64)

# multiplies a boolean/int array by 7 along every axis (identity reshape trick
# not needed: we use numpy roll on shape (7,)*5)


def as_grid(points):
    """Return boolean array of shape (7,)*5 marking the points."""
    g = np.zeros((7,) * D, dtype=bool)
    if len(points):
        pts = np.asarray(points, dtype=np.int64) % 7
        g[tuple(pts.T)] = True
    return g


def points_of(grid):
    idx = np.argwhere(grid)
    return [tuple(int(v) for v in row) for row in idx]


def dilate(grid):
    """Closed confusability neighbourhood N(S) = S + BOX (includes S itself)."""
    out = grid.copy()
    # separable 1-D closure: for each axis, out <- out OR roll(out, +-1)
    for ax in range(D):
        base = out.copy()
        for sh in (1, -1):
            out |= np.roll(base, sh, axis=ax)
    return out


def box_dilate_mask():
    """Boolean array of the box {0,1,6}^5 (used for difference counting)."""
    g = np.zeros((7,) * D, dtype=bool)
    g[tuple(BOX_OFFS.T)] = True
    return g


BOX_MASK = box_dilate_mask()


def independent(points, dil=None):
    """Exact independence test: no two distinct points differ by a nonzero box vector."""
    pts = [tuple(int(v) % 7 for v in p) for p in points]
    if len(set(pts)) != len(pts):
        return False
    if not pts:
        return True
    g = as_grid(pts)
    # distinct-point conflicts: dilate strictly (shift by nonzero box offsets)
    for off in itertools.product((0, 1, 6), repeat=D):
        if all(o == 0 for o in off):
            continue
        # g[x] and g[x+off] both true -> conflict.  np.roll(g, -off) at x = g[x+off]
        shifted = np.roll(g, shift=tuple(-int(o) for o in off), axis=tuple(range(D)))
        if np.any(g & shifted):
            return False
    return True


def compat_grid(ga, gb):
    """Exact cross-independence of sets marked by boolean grids ga, gb."""
    return not np.any(dilate(ga) & gb)


def compat_points(A, B):
    return compat_grid(as_grid(A), as_grid(B))


def cross_pairs(A, B):
    """Count conflicting pairs (a,b) with a-b in BOX; exact integer."""
    ga = as_grid(A)
    gb = as_grid(B)
    c = 0
    for off in BOX_OFFS:
        # a - b = off  -> b = a - off
        c += int(np.sum(ga & np.roll(gb, shift=tuple(int(o) for o in off), axis=tuple(range(D)))))
    return c


def shift_points(points, delta):
    return [tuple((int(p[i]) + int(delta[i])) % 7 for i in range(D)) for p in points]


def enc(p):
    v = 0
    for x in p:
        v = v * 7 + int(x)
    return v


def dec(v):
    out = []
    for _ in range(D):
        out.append(v % 7)
        v //= 7
    return tuple(reversed(out))


def d10_make(pairs_first_second):
    """pairs (x,y) in Z7^5 x Z7^5 -> 10-tuples."""
    return [tuple(x) + tuple(y) for x, y in pairs_first_second]


def d10_independent_direct(points10):
    """Direct pairwise exact check for d=10 (O(M^2); also used cross-checks)."""
    g = np.zeros((7,) * 10, dtype=bool)
    if len(points10):
        pts = np.asarray(points10, dtype=np.int64) % 7
        g[tuple(pts.T)] = True
    if int(g.sum()) != len(points10):
        return False
    d = dilate10(g)
    # conflict pairs: a-b in BOX10 with a != b
    for off in itertools.product((0, 1, 6), repeat=10):
        if all(o == 0 for o in off):
            continue
        shifted = np.roll(g, shift=tuple(-int(o) for o in off), axis=tuple(range(10)))
        if np.any(g & shifted):
            return False
    return True


def dilate10(grid):
    out = grid.copy()
    for ax in range(10):
        base = out.copy()
        for sh in (1, -1):
            out |= np.roll(base, sh, axis=ax)
    return out
