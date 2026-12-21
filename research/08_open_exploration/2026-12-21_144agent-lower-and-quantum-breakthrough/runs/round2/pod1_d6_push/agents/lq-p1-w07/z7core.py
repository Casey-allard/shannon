"""Exact Z7^d helpers for independent sets in C7^{boxtimes d}.

Only integer arithmetic is used for verification.  numpy is used only as a
speed aid for the incremental forbidden-count occupancy array.
"""
import itertools
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[5]
SEED_D6 = ROOT / "seeds" / "d6_M1118.txt"


def load_points(path, d):
    pts = []
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        p = [int(t) for t in s.replace(",", " ").split()]
        assert len(p) == d, (line, d)
        assert all(0 <= v < 7 for v in p), line
        pts.append(p)
    assert len({tuple(p) for p in pts}) == len(pts), "duplicate point in seed"
    return [tuple(p) for p in pts]


def flatten(p, d):
    v = 0
    for j, x in enumerate(p):
        v += int(x) * (7 ** j)
    return v


def unflatten(v, d):
    out = []
    for _ in range(d):
        out.append(v % 7)
        v //= 7
    return tuple(out)


class Core:
    def __init__(self, d=6):
        self.d = d
        self.N = 7 ** d
        self.strides = [7 ** j for j in range(d)]
        offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
        self.offs = offs  # (3^d, d), rows are conflict offsets
        self.K = len(offs)
        self.contrib = np.empty((d, 7, self.K), dtype=np.int32)
        for j in range(d):
            self.contrib[j] = ((np.arange(7, dtype=np.int32)[:, None] + offs[None, :, j]) % 7) * self.strides[j]
        self.contrib = self.contrib.reshape(d, 7, self.K)
        self.cnt = np.zeros(self.N, dtype=np.int16)
        self.S = []  # list of flattened selected vertices
        self.Sset = set()

    def nbr_indices(self, p):
        """indices of the closed conflict ball p + {-1,0,1}^d."""
        if isinstance(p, (int, np.integer)):
            p = unflatten(int(p), self.d)
        c = self.contrib
        return c[0, p[0]] + c[1, p[1]] + c[2, p[2]] + c[3, p[3]] + c[4, p[4]] + c[5, p[5]]

    def add(self, p):
        if isinstance(p, (int, np.integer)):
            p = tuple(unflatten(int(p), self.d))
        assert self.cnt[flatten(p, self.d)] == 0, f"point {p} is blocked"
        v = flatten(p, self.d)
        idx = self.nbr_indices(p)
        self.cnt[idx] += 1
        self.S.append(v)
        self.Sset.add(v)

    def remove(self, v):
        if not isinstance(v, (int, np.integer)):
            v = flatten(v, self.d)
        assert v in self.Sset
        p = unflatten(int(v), self.d)
        idx = self.nbr_indices(p)
        self.cnt[idx] -= 1
        self.S.remove(int(v))
        self.Sset.remove(int(v))

    def populate(self, pts):
        self.cnt[:] = 0
        self.S = []
        self.Sset = set()
        for p in pts:
            self.add(p)

    def conflicts(self, u, v):
        pu = unflatten(u, self.d) if isinstance(u, (int, np.integer)) else u
        pv = unflatten(v, self.d) if isinstance(v, (int, np.integer)) else v
        for a, b in zip(pu, pv):
            z = (a - b) % 7
            if z >= 2 and z <= 5:
                return False
        return True

    def free_vertices(self):
        return np.flatnonzero(self.cnt == 0)

    def points(self):
        return [unflatten(v, self.d) for v in self.S]


# ---------------- independent exact verification (two methods) -------------

def verify_direct(points, d):
    """Method 1: direct cyclic-coordinate/Chebyshev pair test, pure Python."""
    n = len(points)
    if len(set(map(tuple, points))) != n:
        return False, "duplicate"
    for p in points:
        if len(p) != d or any(not isinstance(x, int) or x < 0 or x > 6 for x in p):
            return False, "bad coordinate"
    for i in range(n):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            ok = False
            for a, b in zip(pi, pj):
                z = abs(a - b)
                z = min(z, 7 - z)
                if z >= 2:
                    ok = True
                    break
            if not ok:
                return False, f"conflict pair {i},{j}: {pi} vs {pj}"
    return True, f"{n} points, {n*(n-1)//2} pairs, all separated"


def verify_bitmask(points, d):
    """Method 2: exact big-integer bitmask of closed neighborhoods.

    Each point maps to a bit in an integer; conflict ball is the bit-set of
    its 3^d offsets.  Pair separation is checked by intersecting shifted
    masks via exact integer arithmetic (translation of bit positions is
    represented by adding offsets and re-indexing in a dict, then reducing
    with Python's exact big-int AND).  The key loop over every pair is
    exact and independent of verify_direct's coordinate arithmetic.
    """
    n = len(points)
    if len(set(map(tuple, points))) != n:
        return False, "duplicate"
    K = 3 ** d
    base = 1 << 0
    # Map each point to a single-bit integer at index flatten(p).
    bits = []
    seen = 0
    for p in points:
        if len(p) != d or any(not isinstance(x, int) or not (0 <= x <= 6) for x in p):
            return False, "bad coordinate"
        v = 0
        for j, x in enumerate(p):
            v += x * (7 ** j)
        if (seen >> v) & 1:
            return False, "duplicate"
        seen |= 1 << v
        bits.append(v)
    # Exact check using bitmask of forbidden offsets applied to a set:
    # for each selected p, the translated conflict set is computed with
    # modular integer arithmetic and tested for intersection with `seen`.
    offs = list(itertools.product((-1, 0, 1), repeat=d))
    for p, v in zip(points, bits):
        mask = 0
        for off in offs:
            w = 0
            for j in range(d):
                w += ((p[j] + off[j]) % 7) * (7 ** j)
            mask |= 1 << w
        inter = seen & mask
        if inter != (1 << v):
            # any other selected point in the closed conflict ball is a conflict
            return False, f"conflict for point index {bits.index(v)}"
    return True, f"{n} points, {K}-offset big-int bitmask intersection exact"


def verify_two_methods(points, d):
    a = verify_direct(points, d)
    b = verify_bitmask(points, d)
    if not (a[0] and b[0]):
        raise AssertionError(f"verification failed: direct={a}, bitmask={b}")
    return {"direct": a[1], "bitmask": b[1]}


def threshold_ok(M, d, baseline="3.2588407547461085"):
    """Exact rational check M^(1/d) > baseline, via M > baseline^d."""
    from fractions import Fraction
    b = Fraction(baseline)
    return Fraction(M) > b ** d
