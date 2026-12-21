"""Common exact utilities for lq-p3-w03 twisted strong-product glueings.

All arithmetic is exact integer arithmetic on Z_7^d.  Python 3.15, -B -W error.
"""
from __future__ import annotations

import itertools
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEEDS = CAMPAIGN / "seeds"

BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10**16


def parse_seed(name: str, d: int) -> list[tuple[int, ...]]:
    path = SEEDS / name
    pts = []
    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != d:
                raise ValueError(f"{name}: line {raw!r} has {len(parts)} coords, expected {d}")
            p = tuple(int(x) % 7 for x in parts)
            pts.append(p)
    if len(set(pts)) != len(pts):
        raise ValueError(f"{name}: duplicate points")
    return pts


def cyclic_dist(a: int, b: int) -> int:
    """Cyclic distance on Z_7 in {0,1,2,3}."""
    r = (a - b) % 7
    return min(r, 7 - r)


def conflict_pair_pairwise(points: list[tuple[int, ...]], d: int):
    """Method (ii): direct pairwise cyclic-coordinate Chebyshev loop.

    Returns None if independent, else (i, j, point_i, point_j, dist_vector)
    where dist_vector[k] = cyclic distance.
    """
    n = len(points)
    for i in range(n):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            dv = [cyclic_dist(pi[k], pj[k]) for k in range(d)]
            if max(dv) <= 1:
                return {"i": i, "j": j, "point_i": list(pi), "point_j": list(pj),
                        "cyclic_distance_vector": dv}
    return None


def encode(p: tuple[int, ...], d: int) -> int:
    """Base-7 integer encoding of a point."""
    idx = 0
    for x in p:
        idx = idx * 7 + x
    return idx


def conflict_pair_bitmask(points: list[tuple[int, ...]], d: int):
    """Method (i): exact big-integer occupancy bitmask against 3^d closed
    neighbourhood shifts (translation-invariant correlation check).

    A pair x != y conflicts iff y - x in {-1,0,1}^d mod 7.  We store
    occ = sum 2^{encode(p)} and for every point x test whether any non-zero
    offset delta in {-1,0,1}^d lands on an occupied cell.
    """
    occ = 0
    for p in points:
        occ |= 1 << encode(p, d)
    offsets = [o for o in itertools.product((-1, 0, 1), repeat=d) if any(o)]
    for i, p in enumerate(points):
        for off in offsets:
            q = tuple((p[k] + off[k]) % 7 for k in range(d))
            if (occ >> encode(q, d)) & 1:
                j = points.index(q)
                dv = [cyclic_dist(p[k], q[k]) for k in range(d)]
                return {"i": i, "j": j, "point_i": list(p), "point_j": list(q),
                        "cyclic_distance_vector": dv}
    return None


def check_independent_two_methods(points: list[tuple[int, ...]], d: int):
    """Return (ok, details).  Runs both exact methods."""
    pts = [tuple(p) for p in points]
    if len(set(pts)) != len(pts):
        return False, {"error": "duplicate points", "n": len(pts), "distinct": len(set(pts))}
    for p in pts:
        if len(p) != d or any(not (0 <= x <= 6) for x in p):
            return False, {"error": "coordinate out of range", "point": list(p)}
    c_bit = conflict_pair_bitmask(pts, d)
    c_pair = conflict_pair_pairwise(pts, d)
    ok = (c_bit is None) and (c_pair is None)
    return ok, {
        "n": len(pts),
        "distinct": len(set(pts)),
        "method_i_bitmask_conflict": c_bit,
        "method_ii_pairwise_conflict": c_pair,
        "two_methods_agree": (c_bit is None) == (c_pair is None),
    }


# ---------------------------------------------------------------------------
# Automorphism group of C7^⊠d:  (D14)^d ⋊ S_d
#   a coordinate map is x -> s*x + b mod 7, s in {+1,-1}.
#   an element is (perm, signs, shifts) acting as
#       g(x)_j = signs[j] * x[perm[j]] + shifts[j]  (mod 7)
#   where perm is a permutation of range(d).
# ---------------------------------------------------------------------------

def apply_aut(p, g):
    perm, signs, shifts = g
    d = len(p)
    return tuple((signs[j] * p[perm[j]] + shifts[j]) % 7 for j in range(d))


def compose_aut(g1, g2, d):
    """Return g1 o g2."""
    perm1, signs1, shifts1 = g1
    perm2, signs2, shifts2 = g2
    # g1(g2(x))_j = s1_j * (s2_{p1_j} x_{p2_{p1_j}} + b2_{p1_j}) + b1_j
    perm = tuple(perm2[perm1[j]] for j in range(d))
    signs = tuple((signs1[j] * signs2[perm1[j]]) % 7 for j in range(d))
    shifts = tuple((signs1[j] * shifts2[perm1[j]] + shifts1[j]) % 7 for j in range(d))
    return (perm, signs, shifts)


def inverse_aut(g, d):
    perm, signs, shifts = g
    inv_perm = [0] * d
    for j in range(d):
        inv_perm[perm[j]] = j
    inv_signs = tuple(signs[inv_perm[k]] % 7 for k in range(d))  # s^{-1}=s
    inv_shifts = tuple((-signs[inv_perm[k]] * shifts[inv_perm[k]]) % 7 for k in range(d))
    return (tuple(inv_perm), inv_signs, inv_shifts)


def identity_aut(d):
    return (tuple(range(d)), tuple(1 for _ in range(d)), tuple(0 for _ in range(d)))


def is_identity_aut(g, d):
    return g == identity_aut(d)


def automorphism_group_order(d: int) -> int:
    import math
    return (14 ** d) * math.factorial(d)


class LCG:
    """Deterministic tiny LCG for reproducible sampling."""
    def __init__(self, seed):
        self.x = seed & ((1 << 64) - 1)

    def next(self):
        self.x = (self.x * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        return self.x >> 11

    def randbelow(self, n):
        return self.next() % n

    def shuffle(self, arr):
        for i in range(len(arr) - 1, 0, -1):
            j = self.randbelow(i + 1)
            arr[i], arr[j] = arr[j], arr[i]


def random_aut(d, rng: LCG):
    perm = list(range(d))
    rng.shuffle(perm)
    signs = tuple(1 if rng.randbelow(2) == 0 else 6 for _ in range(d))
    shifts = tuple(rng.randbelow(7) for _ in range(d))
    return (tuple(perm), signs, shifts)


def sha256_points(points, d) -> str:
    h = hashlib.sha256()
    for p in points:
        h.update((",".join(str(x) for x in p) + "\n").encode())
    return h.hexdigest()


def exact_beats_baseline(M: int, d: int) -> bool:
    return M * (BASELINE_DEN ** d) > BASELINE_NUM ** d
