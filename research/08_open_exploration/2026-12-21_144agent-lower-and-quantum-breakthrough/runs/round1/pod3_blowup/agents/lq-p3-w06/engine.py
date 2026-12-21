"""Exact engine for fiber substitution / row-dependent lifts over Z7^d.

All arithmetic is integer / exact.  No floating point is used in any
certificate or baseline comparison.

Pinned interpreter:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""

from __future__ import annotations

import itertools
import json
import hashlib
from pathlib import Path

Q = 7
BASELINE_NUM = 32588407547461085   # 3.2588407547461085 * 10^16
BASELINE_DEN = 10 ** 16

# Campaign seeds (read-only inputs); resolved relative to this file.
HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[5] if False else None  # not relied upon; see SEEDS_DIR below
SEEDS_DIR = (HERE.parents[4] / "seeds")


def seed_path(name: str) -> Path:
    p = SEEDS_DIR / name
    if p.exists():
        return p
    # fall back to searching upward for the campaign seeds directory
    for anc in HERE.parents:
        cand = anc / "seeds" / name
        if cand.exists():
            return cand
    raise FileNotFoundError(name)


def parse_seed(name: str):
    pts = []
    for line in seed_path(name).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(tok) for tok in s.split()))
    return pts


SEEDS = {
    "d4_M108": ("d4_M108.txt", 4, 108),
    "d5_M367": ("d5_M367.txt", 5, 367),
    "d6_M1118": ("d6_M1118.txt", 6, 1118),
    "d7_M3686": ("d7_M3686.txt", 7, 3686),
    "d8_M12143": ("d8_M12143.txt", 8, 12143),
}


def cyc(a: int, b: int) -> int:
    """Cyclic distance on Z7 (values 0..3)."""
    d = (a - b) % 7
    return min(d, 7 - d)


def close_coord(a: int, b: int) -> bool:
    """True iff symbols are confusable in C7 (cyclic distance <= 1)."""
    return cyc(a, b) <= 1


def close_vec(u, v) -> bool:
    """True iff u, v are confusable in C7^{boxtimes len(u)}."""
    return all(cyc(x, y) <= 1 for x, y in zip(u, v))


def independent(points) -> bool:
    """Exact direct cyclic-coordinate Chebyshev check (method ii)."""
    pts = list(points)
    n = len(pts)
    for i in range(n):
        for j in range(i + 1, n):
            if close_vec(pts[i], pts[j]):
                return False
    return True


def find_conflict(points):
    pts = list(points)
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if close_vec(pts[i], pts[j]):
                return (i, j, pts[i], pts[j])
    return None


def _encode(pt) -> int:
    idx = 0
    for x in pt:
        idx = idx * 7 + x
    return idx


def _decode(idx: int, d: int):
    out = [0] * d
    for k in range(d - 1, -1, -1):
        out[k] = idx % 7
        idx //= 7
    return tuple(out)


def half_space_offsets(d: int):
    """Unique nonzero offsets in {-1,0,1}^d with first nonzero entry == +1.

    Every ordered confusable pair (p, q), p != q, has q = p + off (mod 7) for
    exactly one such offset (or p = q + (-off)).  Testing all p and these
    offsets therefore detects every pair at least once.
    """
    out = []
    for off in itertools.product((-1, 0, 1), repeat=d):
        for o in off:
            if o != 0:
                if o == 1:
                    out.append(off)
                break
    return out


def box_bitmask_check(points, d: int):
    """Method (i): exact closed 3^d box-neighborhood overlap test.

    Returns (ok, conflict_info).  Two exact integer implementations:

    * If 7^d <= 20,000,000 and M * 3^d <= 2e8: a numpy boolean lookup table
      indexed by base-7 integer point codes.  For each point p and each
      half-space box offset off in {-1,0,1}^d we compute p+off mod 7 exactly
      in int64 arithmetic and look it up.  This is the "mark the box
      neighborhood" test in an exact integer array.
    * Otherwise a pure-Python set of base-7 point codes, probing p+off.

    Both are independent of the direct pairwise cyclic-coordinate check in
    `independent` (they only use base-7 integer codes and integer modular
    additions in {-1,0,1}).
    """
    pts = [tuple(p) for p in points]
    for p in pts:
        if len(p) != d:
            return False, ("bad dimension", p)
        if any(not (0 <= x <= 6) for x in p):
            return False, ("out of range", p)
    if len(set(pts)) != len(pts):
        return False, ("duplicate",)
    offs = half_space_offsets(d)
    if 7 ** d <= 20_000_000 and len(pts) * (3 ** d) <= 200_000_000:
        import numpy as np
        coords = np.array(pts, dtype=np.int64)
        codes = np.zeros(len(pts), dtype=np.int64)
        for k in range(d):
            codes = codes * 7 + coords[:, k]
        table = np.zeros(7 ** d, dtype=bool)
        table[codes] = True
        weights = [7 ** (d - 1 - k) for k in range(d)]
        for off in offs:
            nbr = np.zeros(len(pts), dtype=np.int64)
            for k in range(d):
                nbr += ((coords[:, k] + off[k]) % 7) * weights[k]
            hit = table[nbr]
            if hit.any():
                i = int(np.flatnonzero(hit)[0])
                q = tuple((x + o) % 7 for x, o in zip(pts[i], off))
                return False, ("box-neighborhood overlap", pts[i], q)
        return True, None
    S = set()
    for p in pts:
        code = 0
        for x in p:
            code = code * 7 + x
        S.add(code)
    weights = [7 ** (d - 1 - k) for k in range(d)]
    for p in pts:
        for off in offs:
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            code = 0
            for x in q:
                code = code * 7 + x
            if code in S:
                return False, ("box-neighborhood overlap", p, q)
    return True, None


def verify_witness_points(points, d: int):
    """Both exact independent methods.  Returns dict of evidence."""
    ok1, info = box_bitmask_check(points, d)
    ok2 = independent(points)
    # also verify point count / ranges / distinctness
    distinct = len({tuple(p) for p in points})
    in_range = all(len(p) == d and all(isinstance(x, int) and 0 <= x <= 6 for x in p) for p in points)
    return {
        "M": len(points),
        "d": d,
        "method_bitmask_box": ok1,
        "method_bitmask_detail": None if ok1 else str(info),
        "method_direct_chebyshev": ok2,
        "distinct": distinct,
        "in_range": in_range,
        "sha256": sha256_points(points),
    }


def sha256_points(points) -> str:
    h = hashlib.sha256()
    for p in points:
        h.update((",".join(str(x) for x in p) + "\n").encode())
    return h.hexdigest()


def beats_baseline(M: int, D: int) -> bool:
    """Exact: M * 10^(16 D) > 32588407547461085^D."""
    lhs = M * (BASELINE_DEN ** D)
    rhs = BASELINE_NUM ** D
    return lhs > rhs


def baseline_relation(M: int, D: int):
    """Return exact comparison integers and signs (no floats)."""
    lhs = M * (BASELINE_DEN ** D)
    rhs = BASELINE_NUM ** D
    return {
        "M": M,
        "D": D,
        "lhs": lhs,
        "rhs": rhs,
        "lhs_gt_rhs": lhs > rhs,
        "lhs_eq_rhs": lhs == rhs,
        "lhs_minus_rhs": lhs - rhs,
    }


def threshold(D: int) -> int:
    """Minimal integer M with M * 10^(16D) > NUM^D (exact integer search)."""
    # binary search on M using exact big ints
    lo, hi = 1, 7 ** D
    while lo < hi:
        mid = (lo + hi) // 2
        if beats_baseline(mid, D):
            hi = mid
        else:
            lo = mid + 1
    return lo


# ---------------------------------------------------------------------------
# Fibers
# ---------------------------------------------------------------------------

def cyclic_box_offsets(e: int):
    return list(itertools.product((-1, 0, 1), repeat=e))


def externally_separated(F, G, forbidden_offsets=None) -> bool:
    """True iff every u in F, v in G has cyclic Chebyshev distance >= 2
    (i.e. some coordinate differs by >= 2).  F and G live in Z7^e."""
    for u in F:
        for v in G:
            if all(cyc(a, b) <= 1 for a, b in zip(u, v)):
                return False
    return True


def independent_set_of_Z7e(e: int):
    """Enumerate all nonempty independent subsets of Z7^e for e=1,2.

    e=1: C7 has alpha=3 -> 7 singletons + 14 pairs + 7 triples = 28 sets.
    e=2: C7^2 has alpha=10; enumeration by exact backtracking.
    """
    if e == 1:
        out = []
        for r in (1, 2, 3):
            for c in itertools.combinations(range(7), r):
                if all(cyc(a, b) >= 2 for a, b in itertools.combinations(c, 2)):
                    out.append(frozenset((x,) for x in c))
        return out
    if e == 2:
        pts = [(x, y) for x in range(7) for y in range(7)]
        # adjacency = confusable
        adj = {i: 0 for i in range(49)}
        for i, p in enumerate(pts):
            for j, q in enumerate(pts):
                if i != j and close_vec(p, q):
                    adj[i] |= 1 << j
        out = []
        # Enumerate cliques in the compatibility graph (= independent sets in
        # confusability graph).  Bron-Kerbosch style with canonical order.
        def rec(start, allowed, chosen):
            if chosen:
                out.append(frozenset(pts[i] for i in chosen))
            cand = allowed
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cand ^= lsb
                new_allowed = (cand & allowed) & ~adj[v]
                # restrict to indices > v to avoid duplicates
                new_allowed &= ~((1 << (v + 1)) - 1)
                rec(v + 1, new_allowed, chosen + [v])
        rec(0, (1 << 49) - 1, [])
        return out
    raise ValueError("enumeration only implemented for e<=2")


def cliques_in_compat_graph(e: int):
    """All maximal independent sets of C7^{boxtimes e}, e=1,2 (for alpha)."""
    if e == 1:
        return [frozenset((i,)) for i in []]
    raise NotImplementedError


def max_independent_set_Z7e(e: int):
    """Exact maximum independent set size of C7^{boxtimes e} for e=1,2."""
    if e == 1:
        return 3
    if e == 2:
        pts = [(x, y) for x in range(7) for y in range(7)]
        adj = [0] * 49
        for i, p in enumerate(pts):
            for j, q in enumerate(pts):
                if i != j and close_vec(p, q):
                    adj[i] |= 1 << j
        best = [0]
        bestset = [None]

        def rec(cand, size, chosen):
            if size + cand.bit_count() <= best[0]:
                return
            if cand == 0:
                if size > best[0]:
                    best[0] = size
                    bestset[0] = tuple(pts[i] for i in chosen)
                return
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            # include v
            rec(cand & ~adj[v], size + 1, chosen + [v])
            # exclude v
            rec(cand, size, chosen)

        rec((1 << 49) - 1, 0, [])
        return best[0], bestset[0]
    raise ValueError
