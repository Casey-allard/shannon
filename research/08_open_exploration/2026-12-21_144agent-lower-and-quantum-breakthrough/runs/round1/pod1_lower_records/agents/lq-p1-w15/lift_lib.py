#!/usr/bin/env python3
"""Compressed prefix/tail representation of Z_7^7 codes.

Every subset I of Z_7^7 can be written as a map p -> T_p where p is the
first five coordinates (an element of Z_7^5) and T_p is the set of
last-two-coordinate tails t=(x5,x6) that occur with prefix p.

Validity of I is exactly:
  (a) every T_p is an independent set in C7^2;
  (b) for every distinct close pair p,q in Z_7^5 (p-q in {-1,0,1}^5),
      T_p and T_q are cross-compatible: no t in T_p, u in T_q with
      t-u in {-1,0,1}^2 (closed adjacency includes t == u).
"""
import os
from functools import lru_cache

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds"))

D5N = 7 ** 5  # 16807
FULL49 = (1 << 49) - 1


def cell_index(a, b):
    return a * 7 + b


# closed Chebyshev neighborhood bitmask of each tail cell in Z7^2
NB_TAIL = [0] * 49
for _a in range(7):
    for _b in range(7):
        m = 0
        for _da in (-1, 0, 1):
            for _db in (-1, 0, 1):
                m |= 1 << cell_index((_a + _da) % 7, (_b + _db) % 7)
        NB_TAIL[cell_index(_a, _b)] = m


def independent2(mask):
    """Check mask is an independent set in C7^2 (no distinct adjacent cells)."""
    m = mask
    while m:
        lb = m & -m
        v = lb.bit_length() - 1
        m ^= lb
        # NB without self does not include cell v; NB_TAIL[v] includes v itself
        if (m & (NB_TAIL[v] ^ lb)) != 0:
            return False
    return True


def encode_prefix(p):
    v = 0
    for x in p:
        v = v * 7 + x
    return v


def decode_prefix(v):
    out = []
    for _ in range(5):
        out.append(v % 7)
        v //= 7
    return tuple(reversed(out))


# neighbor table: for each offset in {-1,0,1}^5 \ {0}, a permutation arr
# such that F[p] |= U[nbr(p, offset)].  We precompute shifted arrays on the fly
# via reshape + roll.
_SHAPE5 = (7, 7, 7, 7, 7)
_OFFSETS5 = [(da, db, dc, dd, de) for da in (-1, 0, 1) for db in (-1, 0, 1)
             for dc in (-1, 0, 1) for dd in (-1, 0, 1) for de in (-1, 0, 1)
             if (da, db, dc, dd, de) != (0, 0, 0, 0, 0)]


def forbidden_masks(U, exclude_self=True):
    """Given U[q]=OR_{t in T_q} NB_TAIL[t] for each prefix q (int64 array),
    compute F[p] = OR_{q close to p, q != p} U[q] for all p."""
    grid = U.reshape(_SHAPE5)
    F = np.zeros(D5N, dtype=np.int64)
    for off in _OFFSETS5:
        if exclude_self:
            sh = grid
            for ax, d in enumerate(off):
                if d:
                    sh = np.roll(sh, d, axis=ax)
            F |= sh.reshape(-1)
        else:
            F |= np.roll(U, off)  # unused
    return F


def load_d7_seed():
    pts = []
    with open(os.path.join(SEEDS, "d7_M3686.txt"), "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(t) for t in s.split()))
    state = {}
    for p in pts:
        v = encode_prefix(p[:5])
        t = cell_index(p[5], p[6])
        state[v] = state.get(v, 0) | (1 << t)
    return state


def state_to_U(state):
    U = np.zeros(D5N, dtype=np.int64)
    for p, mask in state.items():
        u = 0
        m = mask
        while m:
            lb = m & -m
            t = lb.bit_length() - 1
            m ^= lb
            u |= NB_TAIL[t]
        U[p] = u
    return U


def state_to_points(state):
    pts = []
    for p in sorted(state):
        pc = decode_prefix(p)
        m = state[p]
        while m:
            lb = m & -m
            t = lb.bit_length() - 1
            m ^= lb
            pts.append(pc + (t // 7, t % 7))
    return pts


def state_size(state):
    return sum(m.bit_count() for m in state.values())


# ---------------- exact max independent set on an allowed cell mask ----
_mis_cache = {}


def max_independent_allowed(allowed):
    """Exact maximum independent set of C7^2 induced on the cells in
    `allowed` (49-bit mask). Returns (size, cell_mask)."""
    if allowed in _mis_cache:
        return _mis_cache[allowed]
    # branch and bound with memoisation
    memo = {}

    def rec(mask):
        if mask == 0:
            return 0, 0
        if mask in memo:
            return memo[mask]
        # pick cell with largest degree within mask (break ties low index)
        best_v = -1
        best_deg = -1
        mm = mask
        while mm:
            lb = mm & -mm
            v = lb.bit_length() - 1
            mm ^= lb
            deg = (mask & (NB_TAIL[v] ^ lb)).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_v = v
        v = best_v
        lb = 1 << v
        # include v
        s1, m1 = rec(mask & ~NB_TAIL[v])
        s1 += 1
        m1 |= lb
        # exclude v
        s2, m2 = rec(mask & ~lb)
        if s1 >= s2:
            res = (s1, m1)
        else:
            res = (s2, m2)
        memo[mask] = res
        return res

    res = rec(allowed)
    _mis_cache[allowed] = res
    return res
