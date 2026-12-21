"""Base/fiber model for d=7 with base = coordinates 0..4 (Z7^5) and fiber =
coordinates 5,6 (Z7^2).  A point is (b, f); two points conflict iff their base
parts conflict in C7^5 (all 5 cyclic coordinate distances <= 1) AND their fiber
parts conflict in C7^2 (both cyclic distances <= 1).
"""
from collections import defaultdict, Counter

import common as C

NB = 7 ** 5  # 16807 base cells
NF = 49      # fiber C7^2
POW5 = [7 ** i for i in range(5)]


def base_idx(b):
    return b[0] + 7 * b[1] + 49 * b[2] + 343 * b[3] + 2401 * b[4]


def base_tuple(idx):
    out = []
    for _ in range(5):
        out.append(idx % 7)
        idx //= 7
    return tuple(out)


def fiber_idx(f):
    return f[0] * 7 + f[1]


def fiber_tuple(idx):
    return (idx // 7, idx % 7)


def build(point_list):
    """Return fibers: dict base_idx -> set of fiber_idx, and adjacency tables."""
    fibers = defaultdict(set)
    for p in point_list:
        b = base_idx(p[:5])
        f = fiber_idx(p[5:])
        fibers[b].add(f)
    return fibers


# closed neighbourhoods -----------------------------------------------------
def _offsets(n):
    out = [()]
    for _ in range(n):
        out = [o + (e,) for o in out for e in (-1, 0, 1)]
    return out


OFF5 = _offsets(5)
OFF2 = _offsets(2)


def base_neighbours(b):
    """All 3^5=243 base indices in the closed conflict nbhd of base b."""
    bt = base_tuple(b)
    out = []
    for o in OFF5:
        t = tuple((bt[i] + o[i]) % 7 for i in range(5))
        out.append(base_idx(t))
    return out


def fiber_closed_mask(f):
    ft = fiber_tuple(f)
    m = 0
    for o in OFF2:
        a = (ft[0] + o[0]) % 7
        c = (ft[1] + o[1]) % 7
        m |= 1 << (a * 7 + c)
    return m


FIBER_NB_MASK = [fiber_closed_mask(f) for f in range(NF)]
FIBER_OPEN_MASK = [FIBER_NB_MASK[f] & ~(1 << f) for f in range(NF)]

# adjacency of host G2 for MIS (open neighbourhood within candidates)
FIBER_ADJ = [FIBER_OPEN_MASK[f] for f in range(NF)]

# base neighbourhood cache (list of tuples, 243 each) built lazily
_BASE_NB_CACHE = {}


def base_nb(b):
    v = _BASE_NB_CACHE.get(b)
    if v is None:
        v = tuple(base_neighbours(b))
        _BASE_NB_CACHE[b] = v
    return v


def exact_mis_fiber(mask):
    """Exact maximum independent set of the C7^2 fiber graph on vertex set
    `mask` (49-bit).  Returns (size, chosen_mask).  Bitset branch and bound.
    """
    if mask == 0:
        return 0, 0
    best = [0, 0]  # size, mask

    # adjacency restricted is FIBER_ADJ; use simple recursive B&B on high degree
    def rec(cand, chosen, size):
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if size > best[0]:
                best[0] = size
                best[1] = chosen
            return
        # select vertex in cand with maximum degree inside cand
        m = cand
        bv = -1
        bd = -1
        while m:
            lb = m & -m
            v = lb.bit_length() - 1
            deg = (FIBER_ADJ[v] & cand).bit_count()
            if deg > bd:
                bd = deg
                bv = v
            m ^= lb
        vb = 1 << bv
        # branch 1: include bv
        rec(cand & ~FIBER_ADJ[bv] & ~vb, chosen | vb, size + 1)
        # branch 2: exclude bv
        rec(cand & ~vb, chosen, size)

    rec(mask, 0, 0)
    return best[0], best[1]
