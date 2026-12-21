"""Shared exact utilities for lq-p1-w04 (C7 strong powers, Z_7^d).

No floating point is used in either zero-conflict verifier.
"""
import hashlib
import itertools
import json

NEIGHBOR_OFFSETS = {}


def offsets_for(d):
    if d not in NEIGHBOR_OFFSETS:
        NEIGHBOR_OFFSETS[d] = list(itertools.product((-1, 0, 1), repeat=d))
    return NEIGHBOR_OFFSETS[d]


def encode(pt, d):
    """Mixed-radix index in itertools.product(range(7), repeat=d) order."""
    idx = 0
    for c in pt:
        idx = idx * 7 + c
    return idx


def decode(idx, d):
    p = [0] * d
    for i in range(d - 1, -1, -1):
        idx, r = divmod(idx, 7)
        p[i] = r
    return tuple(p)


def parse_seed(path, d):
    """Parse seed coordinate file; ignore blank lines and '#' comments."""
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for lineno, line in enumerate(f, 1):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            toks = s.split()
            if len(toks) != d:
                raise ValueError(f"{path}:{lineno}: expected {d} coords, got {len(toks)}")
            vals = []
            for t in toks:
                v = int(t)
                if not 0 <= v <= 6:
                    raise ValueError(f"{path}:{lineno}: coord out of range: {v}")
                vals.append(v)
            pts.append(tuple(vals))
    return pts


def is_int_coord(v):
    return isinstance(v, int) and not isinstance(v, bool)


def canonical_points_sha256(points):
    s = json.dumps([[int(c) for c in p] for p in points], separators=(",", ":"))
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def _normalize_points(points, d):
    """Validate shape/range, return list of tuples; raise ValueError on malformed."""
    if not isinstance(points, (list, tuple)):
        raise ValueError("points must be a list")
    out = []
    for k, p in enumerate(points):
        if not isinstance(p, (list, tuple)) or len(p) != d:
            raise ValueError(f"point {k} does not have length {d}")
        q = []
        for i, c in enumerate(p):
            if not is_int_coord(c) or not 0 <= c <= 6:
                raise ValueError(f"point {k} coord {i} is not an integer in [0,6]: {c!r}")
            q.append(int(c))
        out.append(tuple(q))
    return out


_TRIPLE_MASKS = {}


def _build_triple_masks(d):
    """triple[i][a] = big-int bitmask of all indices q with q_i in {a-1,a,a+1} mod 7."""
    if d in _TRIPLE_MASKS:
        return _TRIPLE_MASKS[d]
    import numpy as np

    n = 7 ** d
    idx = np.arange(n, dtype=np.int64)
    triple = []
    for i in range(d):
        digit = ((idx // (7 ** (d - 1 - i))) % 7).astype(np.int8)
        per = []
        for a in range(7):
            sel = (digit == (a - 1) % 7) | (digit == a) | (digit == (a + 1) % 7)
            packed = np.packbits(sel, bitorder="little").tobytes()
            per.append(int.from_bytes(packed, "little"))
        triple.append(per)
    _TRIPLE_MASKS[d] = triple
    return triple


def verify_method_bitmask(points, d):
    """Method (i): exact big-integer bitmask closed-neighbourhood intersection.

    B has bit encode(p) set for every point p. For each p in S the closed
    conflict-neighbourhood mask is N(p) = AND_i triple[i][p_i], where
    triple[i][a] marks indices q with q_i in {a-1,a,a+1} mod 7. Then
    N(p) = p + {-1,0,1}^d (mod 7), and zero conflicts holds iff
    B & N(p) == {p} for every p in S.
    """
    M = len(points)
    B = 0
    for p in points:
        B |= 1 << encode(p, d)
    distinct_pass = B.bit_count() == M
    triple = _build_triple_masks(d)
    total_directed = 0
    first = None
    ok_all = distinct_pass
    for p in points:
        mask = triple[0][p[0]]
        for i in range(1, d):
            mask = mask & triple[i][p[i]]
        own = 1 << encode(p, d)
        inter = B & mask
        extra = inter.bit_count() - 1
        if extra > 0 or (inter & own) == 0:
            ok_all = False
            if first is None:
                other = inter & ~own
                if other:
                    j = (other & -other).bit_length() - 1
                    first = [list(p), list(decode(j, d))]
                else:
                    first = [list(p), None]
        total_directed += extra
    return {
        "method": "big_integer_bitmask_closed_neighbourhood",
        "pass": bool(ok_all),
        "M": M,
        "distinct_bitcount": int(B.bit_count()),
        "distinct": bool(distinct_pass),
        "undirected_conflicts": int(total_directed // 2),
        "directed_conflicts": int(total_directed),
        "first_conflict": first,
    }


def verify_method_pairs(points, d):
    """Method (ii): independent direct cyclic-coordinate / Chebyshev test."""
    M = len(points)
    distinct = len(set(points)) == M
    ok = distinct
    conflicts = []
    checked = 0
    for i in range(M):
        a = points[i]
        for j in range(i + 1, M):
            b = points[j]
            checked += 1
            separated = False
            for k in range(d):
                diff = (a[k] - b[k]) % 7
                cyc = diff if diff <= 3 else 7 - diff
                if cyc >= 2:
                    separated = True
                    break
            if not separated:
                ok = False
                if len(conflicts) < 10:
                    conflicts.append([list(a), list(b)])
    return {
        "method": "direct_cyclic_coordinate_pairwise",
        "pass": bool(ok),
        "M": M,
        "distinct": bool(distinct),
        "pairs_checked": int(checked),
        "conflict_count": len(conflicts) if ok else None,
        "first_conflicts": conflicts,
        "all_pairs_separated": bool(ok),
    }


def verify_discrete(points, d, claimed_M=None):
    """Two-method exact verification. Raises ValueError on malformed data."""
    pts = _normalize_points(points, d)
    result = {
        "kind": "discrete_z7",
        "d": int(d),
        "M": len(pts),
        "claimed_M": claimed_M,
        "claimed_M_agrees": (claimed_M is None or claimed_M == len(pts)),
        "points_sha256_canonical": canonical_points_sha256(pts),
    }
    result["method_bitmask"] = verify_method_bitmask(pts, d)
    result["method_pairs"] = verify_method_pairs(pts, d)
    result["pass"] = bool(
        result["method_bitmask"]["pass"]
        and result["method_pairs"]["pass"]
        and result["claimed_M_agrees"]
    )
    return result, pts


def points_from_x(x, coords):
    """Recover integer 0/1 points from a MILP x vector; return (points, diagnostics)."""
    import numpy as np

    x = np.asarray(x, dtype=float)
    rounded = np.rint(x)
    max_frac = float(np.max(np.abs(x - rounded))) if x.size else 0.0
    n_nonbinary = int(np.sum((x < -1e-7) | (x > 1 + 1e-7)))
    selected = [int(j) for j in range(len(x)) if x[j] > 0.5]
    points = [tuple(int(c) for c in coords[j]) for j in selected]
    diag = {
        "n_selected": len(points),
        "sum_x_raw": float(np.sum(x)),
        "max_fractionality": max_frac,
        "n_nonbinary_violations": n_nonbinary,
        "binary_tolerance": 0.5,
        "selection_rule": "x_j > 0.5",
    }
    return points, diag


def json_dump_stable(obj, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, sort_keys=True)
        f.write("\n")
