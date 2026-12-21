#!/usr/bin/env python3
"""Shared exact bitset library for the outer-layer d=10 study (qd-p3-w07).

Vertices of Z7^5 are encoded base-7: idx = sum_i x[i]*7^i.
All neighborhood / independence / cross-independence tests are exact integer
bit operations on Python int bitsets; no floating point is used.
"""
from __future__ import annotations

import itertools
from pathlib import Path

# neighbour offsets {-1,0,1}^5 (closed box, includes (0,...,0))
OFFS5 = list(itertools.product((-1, 0, 1), repeat=5))
POW7 = [7 ** i for i in range(5)]
NVERT = 7 ** 5


def vidx(x) -> int:
    return sum(int(x[i]) * POW7[i] for i in range(5))


def vcoords(i: int):
    c = []
    for _ in range(5):
        c.append(i % 7)
        i //= 7
    return tuple(c)


def _build_masks():
    """Closed-neighbourhood bitmask for every vertex of Z7^5."""
    masks = [0] * NVERT
    for a in range(NVERT):
        x = vcoords(a)
        m = 0
        for d in OFFS5:
            y = tuple((x[i] + d[i]) % 7 for i in range(5))
            m |= 1 << vidx(y)
        masks[a] = m
    return masks


NMASK = _build_masks()
# open neighbourhood (exclude self)
OMASK = [NMASK[a] & ~(1 << a) for a in range(NVERT)]
# closed-neighbourhood of a single vertex is symmetric: b in NMASK[a] iff a in NMASK[b]


def bitmask(points) -> int:
    m = 0
    for p in points:
        m |= 1 << vidx(p)
    return m


def points_from_mask(m: int):
    out = []
    while m:
        lsb = m & -m
        i = lsb.bit_length() - 1
        out.append(vcoords(i))
        m ^= lsb
    return out


def popcount(m: int) -> int:
    return m.bit_count()


def closed_neighborhood_mask(Sbits: int) -> int:
    """Union of closed neighbourhoods of all vertices in the bitset S."""
    m = 0
    s = Sbits
    while s:
        lsb = s & -s
        i = lsb.bit_length() - 1
        m |= NMASK[i]
        s ^= lsb
    return m


def is_independent_bits(Sbits: int) -> bool:
    """True iff S contains no two distinct confusable vertices."""
    m = 0
    s = Sbits
    while s:
        lsb = s & -s
        i = lsb.bit_length() - 1
        m |= OMASK[i]
        s ^= lsb
    return (m & Sbits) == 0


def is_independent(points) -> bool:
    return is_independent_bits(bitmask(points))


def confusable(a, b) -> bool:
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(5))


def cross_independent_bits(Sbits: int, Tbits: int, N_S=None) -> bool:
    if N_S is None:
        N_S = closed_neighborhood_mask(Sbits)
    return (N_S & Tbits) == 0


def translate_bits(Sbits: int, shift) -> int:
    m = 0
    s = Sbits
    while s:
        lsb = s & -s
        i = lsb.bit_length() - 1
        x = vcoords(i)
        y = tuple((x[k] + shift[k]) % 7 for k in range(5))
        m |= 1 << vidx(y)
        s ^= lsb
    return m


def powerset(seq):
    seq = list(seq)
    for r in range(len(seq) + 1):
        for c in itertools.combinations(seq, r):
            yield c


def baseline_report(M: int, d: int = 10):
    num = 32588407547461085
    lhs = M * (10 ** (16 * d))
    rhs = num ** d
    return {
        "M": M,
        "d": d,
        "beats_baseline": bool(lhs > rhs),
        "threshold_M_min": rhs // (10 ** (16 * d)) + 1,
        "exact_difference": str(lhs - rhs),
    }
