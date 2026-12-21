"""Exact-arithmetic core for the rational torus -> Z7^d floor(2x) lift.

All certification arithmetic is exact:
  * torus coordinates are fractions.Fraction, parsed from JSON strings/integers;
  * integer checks use Python ints and numpy integer arrays (int64) only;
  * no floating point value is ever used in an acceptance decision.

Mathematical objects
--------------------
Torus:  T^d = (R / (7/2) Z)^d, coordinates represented in [0, 7/2).
        d_T(x,y) = max_i min(|x_i-y_i|, 7/2 - |x_i-y_i|).
        A torus packing has d_T(x,y) >= 1 for all distinct x,y.
Z7:     Z_7^d, cyclic distance d_7(a,b) = min(|a-b|, 7-|a-b|).
        A discrete code has max_i d_7(x_i,y_i) >= 2 for all distinct x,y.

Maps:
        floor lift   T(x)_i = floor(2*x_i) mod 7   (values in {0,...,6})
        reverse lift L(a)_i = a_i / 2              (values in {0,1/2,...,3})

Theorem (proved in README.md, checked exhaustively here):
        d_T(x_i,y_i) >= 1  =>  d_7(T(x)_i, T(y)_i) >= 2.
        Hence T is injective on every torus packing and maps it to a
        Z7^d independent set of the same size; L is an exact isometric
        embedding and a section (T o L = id).
"""

from __future__ import annotations

import itertools
import json
import math
import re
from fractions import Fraction
from pathlib import Path

import numpy as np

TORUS_MOD = Fraction(7, 2)
Z7 = 7
# Maximum size of the dense 0/1 bitmap used by the two discrete checks.
# Every materialized witness in this work has d <= 8 (7**8 = 5,764,801).
BITMAP_LIMIT = 40_000_000
RAT_RE = re.compile(r"[+-]?[0-9]+(?:/[1-9][0-9]*)?\Z")


class WitnessError(ValueError):
    """Raised when a witness file violates WITNESS_FORMAT / exactness."""

    def __init__(self, message, details=None):
        super().__init__(message)
        self.details = details or {}


# ---------------------------------------------------------------------------
# small exact helpers
# ---------------------------------------------------------------------------

def is_plain_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def sha256_bytes(data):
    import hashlib

    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    return sha256_bytes(Path(path).read_bytes())


def write_json(path, obj):
    """Deterministic pretty JSON writer (UTF-8, trailing newline)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, ensure_ascii=False) + "\n"
    path.write_text(text, encoding="utf-8")
    return text


def cyclic7(a, b):
    diff = abs(int(a) - int(b)) % 7
    return min(diff, 7 - diff)


def cyclic_N(a, b, N):
    diff = abs(int(a) - int(b)) % N
    return min(diff, N - diff)


def _cyclic_linf_tuple(a, b, N):
    return max(cyclic_N(x, y, N) for x, y in zip(a, b))


# ---------------------------------------------------------------------------
# coordinate maps (exact Fraction arithmetic)
# ---------------------------------------------------------------------------

def floor2_coord(x):
    """floor(2*x) for x in [0,7/2), exact; result in {0,...,6}."""
    t = 2 * x
    return t.numerator // t.denominator


def floor2_points(points):
    """T(x)_i = floor(2*x_i) mod 7; 2*x_i < 7 so the mod is a no-op."""
    return tuple(tuple(floor2_coord(x) for x in p) for p in points)


def half_lift_coord(a):
    return Fraction(int(a), 2)


def half_lift_points(points):
    """L(a)_i = a_i / 2, as exact Fractions in [0, 7/2)."""
    return tuple(tuple(half_lift_coord(a) for a in p) for p in points)


def torus_add_coord(x, t):
    """(x + t) mod (7/2) for x,t in [0,7/2)."""
    y = x + t
    if y >= TORUS_MOD:
        y -= TORUS_MOD
    return y


def torus_translate_point(p, t):
    return tuple(torus_add_coord(x, t) for x in p)


def torus_coord_distance(x, y):
    diff = abs(x - y)
    return min(diff, TORUS_MOD - diff)


def torus_pair_distance(p, q):
    return max(torus_coord_distance(x, y) for x, y in zip(p, q))


# ---------------------------------------------------------------------------
# exact discrete checks: Z_7^d independent set
# ---------------------------------------------------------------------------

def _pow7(d):
    return np.array([7 ** i for i in range(d)], dtype=np.int64)


def _box_check(P, d):
    """Method 1: disjoint 2^d boxes p + {0,1}^d in Z_7^d (bitmap/parity)."""
    M = int(P.shape[0])
    N = 7 ** d
    pow7 = _pow7(d)
    offsets = (0, 1)
    if N <= BITMAP_LIMIT:
        owner = np.full(N, -1, dtype=np.int64)
        for off in itertools.product(offsets, repeat=d):
            cand = (P + np.array(off, dtype=np.int64)) % 7
            codes = cand @ pow7
            existing = owner[codes]
            hit = np.nonzero(existing >= 0)[0]
            if hit.size:
                k = int(hit[0])
                i = int(existing[k])
                dist = _cyclic_linf_tuple(P[i], P[k], 7)
                return {
                    "method": "box_packing_bitmap",
                    "passed": False,
                    "universe": int(N),
                    "boxes_marked": int(M * (2 ** d)),
                    "conflict": {
                        "pair": [i, k],
                        "point_i": [int(x) for x in P[i]],
                        "point_j": [int(x) for x in P[k]],
                        "box_offset": list(off),
                        "box_cell": [int(x) for x in cand[k]],
                        "exact_discrete_cyclic_linf": int(dist),
                    },
                }
            owner[codes] = np.arange(M, dtype=np.int64)
        return {
            "method": "box_packing_bitmap",
            "passed": True,
            "universe": int(N),
            "boxes_marked": int(M * (2 ** d)),
            "boxes_pairwise_disjoint": True,
            "conflict": None,
        }

    # Sparse fallback for very large d (dict of encoded box cells).
    owner = {}
    for off in itertools.product(offsets, repeat=d):
        for k in range(M):
            cand = tuple((int(P[k, j]) + off[j]) % 7 for j in range(d))
            code = sum(cand[j] * (7 ** j) for j in range(d))
            if code in owner:
                i = owner[code]
                dist = _cyclic_linf_tuple(P[i], P[k], 7)
                return {
                    "method": "box_packing_bitmap",
                    "passed": False,
                    "universe": int(N),
                    "boxes_marked": int(M * (2 ** d)),
                    "conflict": {
                        "pair": [i, k],
                        "point_i": [int(x) for x in P[i]],
                        "point_j": [int(x) for x in P[k]],
                        "box_offset": list(off),
                        "box_cell": list(cand),
                        "exact_discrete_cyclic_linf": int(dist),
                    },
                }
            owner[code] = k
    return {
        "method": "box_packing_bitmap_sparse",
        "passed": True,
        "universe": int(N),
        "boxes_marked": int(M * (2 ** d)),
        "boxes_pairwise_disjoint": True,
        "conflict": None,
    }


def _ball_check(P, d):
    """Method 2: enumerate the forbidden Chebyshev ball {-1,0,1}^d \\ {0}."""
    M = int(P.shape[0])
    N = 7 ** d
    pow7 = _pow7(d)
    if N <= BITMAP_LIMIT:
        present = np.zeros(N, dtype=bool)
        codes = P @ pow7
        present[codes] = True
        index_of = np.full(N, -1, dtype=np.int64)
        index_of[codes] = np.arange(M, dtype=np.int64)
        contrib = [[None, None, None] for _ in range(d)]
        for j in range(d):
            for dl in (-1, 0, 1):
                contrib[j][dl + 1] = ((P[:, j] + dl) % 7) * pow7[j]
        offsets_checked = 0
        for off in itertools.product((-1, 0, 1), repeat=d):
            if not any(off):
                continue
            offsets_checked += 1
            cand = np.zeros(M, dtype=np.int64)
            for j, dl in enumerate(off):
                cand += contrib[j][dl + 1]
            hit = np.nonzero(present[cand])[0]
            if hit.size:
                k = int(hit[0])
                qcode = int(cand[k])
                i = int(index_of[qcode])
                qpt = [int(x) for x in P[i]]
                dist = _cyclic_linf_tuple(P[k], P[i], 7)
                return {
                    "method": "forbidden_chebyshev_ball",
                    "passed": False,
                    "offsets_checked": int(offsets_checked),
                    "points": M,
                    "conflict": {
                        "pair": [k, i],
                        "point_i": [int(x) for x in P[k]],
                        "point_j": qpt,
                        "offset": list(off),
                        "exact_discrete_cyclic_linf": int(dist),
                    },
                }
        return {
            "method": "forbidden_chebyshev_ball",
            "passed": True,
            "offsets_checked": int(offsets_checked),
            "points": M,
            "forbidden_ball_empty": True,
            "conflict": None,
        }

    # Sparse fallback.
    code_of = {}
    for i in range(M):
        code_of[sum(int(P[i, j]) * (7 ** j) for j in range(d))] = i
    offsets_checked = 0
    for off in itertools.product((-1, 0, 1), repeat=d):
        if not any(off):
            continue
        offsets_checked += 1
        for k in range(M):
            cand = tuple((int(P[k, j]) + off[j]) % 7 for j in range(d))
            code = sum(cand[j] * (7 ** j) for j in range(d))
            if code in code_of:
                i = code_of[code]
                dist = _cyclic_linf_tuple(P[k], P[i], 7)
                return {
                    "method": "forbidden_chebyshev_ball_sparse",
                    "passed": False,
                    "offsets_checked": int(offsets_checked),
                    "points": M,
                    "conflict": {
                        "pair": [k, i],
                        "point_i": [int(x) for x in P[k]],
                        "point_j": [int(x) for x in P[i]],
                        "offset": list(off),
                        "exact_discrete_cyclic_linf": int(dist),
                    },
                }
    return {
        "method": "forbidden_chebyshev_ball_sparse",
        "passed": True,
        "offsets_checked": int(offsets_checked),
        "points": M,
        "forbidden_ball_empty": True,
        "conflict": None,
    }


def _find_tight_pair(P, d, max_support=3):
    """Find a pair at discrete cyclic L-infinity distance exactly 2.

    Enumerates offset vectors in {-2,-1,0,1,2}^d with support <= max_support
    and at least one coordinate equal to +-2.  Returns None if not found.
    """
    M = int(P.shape[0])
    N = 7 ** d
    if N > BITMAP_LIMIT:
        return None
    pow7 = _pow7(d)
    base = P @ pow7
    present = np.zeros(N, dtype=bool)
    present[base] = True
    index_of = np.full(N, -1, dtype=np.int64)
    index_of[base] = np.arange(M, dtype=np.int64)
    for support in range(1, min(d, max_support) + 1):
        for coords in itertools.combinations(range(d), support):
            for vals in itertools.product((2, -2, 1, -1), repeat=support):
                if not any(abs(v) == 2 for v in vals):
                    continue
                cand = base.copy()
                for j, v in zip(coords, vals):
                    cand += ((P[:, j] + v) % 7) * pow7[j] - P[:, j] * pow7[j]
                hit = np.nonzero(present[cand])[0]
                if hit.size:
                    k = int(hit[0])
                    i = int(index_of[int(cand[k])])
                    dist = _cyclic_linf_tuple(P[i], P[k], 7)
                    off = [0] * d
                    for j, v in zip(coords, vals):
                        off[j] = int(v)
                    return {
                        "pair": [i, k],
                        "point_i": [int(x) for x in P[i]],
                        "point_j": [int(x) for x in P[k]],
                        "offset": off,
                        "exact_discrete_cyclic_linf": int(dist),
                    }
    return None


def min_cyclic_pairwise(m, N, chunk=512):
    """Exact minimum cyclic L-infinity distance between distinct rows of m.

    m: integer array (M,d) with entries in [0,N).  numpy integer arithmetic
    only (no floats).  Returns {"min": int or None, "pair": [i,j] or None}.
    """
    m = np.asarray(m, dtype=np.int64)
    M, d = m.shape
    if M < 2:
        return {"min": None, "pair": None}
    dt = np.int32 if N <= 2 ** 30 else np.int64
    mm = m.astype(dt, copy=False)
    C = max(1, min(M, chunk))
    best_val = None
    best_i = None
    best_j = None
    for a0 in range(0, M, C):
        A = mm[a0:a0 + C]
        sc = A.shape[0]
        best = np.zeros((sc, M), dtype=dt)
        for j in range(d):
            diff = np.abs(A[:, [j]] - mm[None, :, j])
            cyc = np.minimum(diff, N - diff)
            np.maximum(best, cyc, out=best)
        rows = np.arange(sc)
        best[rows, a0 + rows] = N  # sentinel larger than any cyclic distance
        k = int(best.argmin())
        v = int(best.min())
        if best_val is None or v < best_val:
            best_val = v
            best_i = a0 + k // M
            best_j = k % M
    return {"min": int(best_val), "pair": [int(best_i), int(best_j)]}


def discrete_min_info(points, d):
    """Exact minimum discrete cyclic L-infinity distance for an independent set."""
    M = len(points)
    if M < 2:
        return {"min": None, "minimizer": None}
    P = np.array(points, dtype=np.int64)
    tight = _find_tight_pair(P, d)
    if tight is not None:
        return {
            "min": 2,
            "minimizer": {
                "pair": tight["pair"],
                "point_i": tight["point_i"],
                "point_j": tight["point_j"],
                "offset": tight["offset"],
                "coordinate_cyclic_distances": [
                    cyclic7(a, b) for a, b in zip(tight["point_i"], tight["point_j"])
                ],
                "cyclic_linf": 2,
            },
        }
    res = min_cyclic_pairwise(P, 7)
    i, j = res["pair"]
    return {
        "min": int(res["min"]),
        "minimizer": {
            "pair": [i, j],
            "point_i": [int(x) for x in P[i]],
            "point_j": [int(x) for x in P[j]],
            "coordinate_cyclic_distances": [
                cyclic7(a, b) for a, b in zip(P[i], P[j])
            ],
            "cyclic_linf": int(res["min"]),
        },
    }


def discrete_points_report(points, d):
    """Full exact verification report for a list/tuple of integer points."""
    P = np.array(points, dtype=np.int64)
    M = int(P.shape[0])
    box = _box_check(P, d)
    ball = _ball_check(P, d)
    report = {
        "exact": True,
        "d": int(d),
        "M": M,
        "distinct": len(set(tuple(int(x) for x in p) for p in points)) == M,
        "method_1_box_packing_bitmap": box,
        "method_2_forbidden_chebyshev_ball": ball,
    }
    if box["passed"] and ball["passed"]:
        info = discrete_min_info(points, d)
        report["min_cyclic_linf_discrete"] = (
            str(info["min"]) if info["min"] is not None else None
        )
        report["minimizer"] = info["minimizer"]
    else:
        report["min_cyclic_linf_discrete"] = None
        report["minimizer"] = None
    return report


# ---------------------------------------------------------------------------
# exact torus verification
# ---------------------------------------------------------------------------

def torus_points_report(points, d):
    """Exact Fraction / integer certification of a torus packing.

    Returns a JSON-serializable report on success; raises WitnessError with
    exact distance details on failure.
    """
    M = len(points)
    if M == 0:
        return {
            "exact": True,
            "method": "empty packing (vacuously valid)",
            "d": int(d),
            "M": 0,
            "min_cyclic_linf": None,
            "minimizer": None,
            "pairs_checked": 0,
        }

    half_integer = True
    q = 1
    for p in points:
        for x in p:
            q = math.lcm(q, x.denominator)
            if (2 * x).denominator != 1:
                half_integer = False

    if half_integer:
        # Exact reduction to Z_7: x = z/2 with z in {0,...,6}; d_T(x,y)=d_7(z,z')/2.
        Z = np.array([[int(2 * x) for x in p] for p in points], dtype=np.int64)
        box = _box_check(Z, d)
        if not box["passed"]:
            c = box["conflict"]
            i, j = c["pair"]
            coord_d = [
                torus_coord_distance(points[i][k], points[j][k]) for k in range(d)
            ]
            dist = max(coord_d)
            k = int(np.argmax([int(v) for v in coord_d]))
            msg = (
                "torus witness invalid: pair (%d,%d) has exact cyclic L-infinity "
                "distance %s < 1 (coordinate %d: %s vs %s)"
                % (
                    i,
                    j,
                    str(dist),
                    k,
                    str(points[i][k]),
                    str(points[j][k]),
                )
            )
            raise WitnessError(
                msg,
                {
                    "pair": [i, j],
                    "point_i": [str(x) for x in points[i]],
                    "point_j": [str(x) for x in points[j]],
                    "torus_distance": str(dist),
                    "coordinate": k,
                    "coordinate_torus_distance": str(coord_d[k]),
                    "path": "half_integer_exact_reduction_to_Z7",
                },
            )
        ball = _ball_check(Z, d)
        if not ball["passed"]:
            # cannot happen when box passed; keep an explicit internal guard
            raise WitnessError(
                "internal inconsistency: box check passed but ball check failed",
                {"conflict": ball["conflict"]},
            )
        info = discrete_min_info(points=[tuple(int(x) for x in row) for row in Z], d=d)
        if info["min"] is None:
            min_t = None
            minimizer = None
        else:
            min_t = Fraction(int(info["min"]), 2)
            mm = info["minimizer"]
            i, j = mm["pair"]
            ds = [int(v) for v in mm["coordinate_cyclic_distances"]]
            k = int(np.argmax(ds))
            minimizer = {
                "pair": [int(i), int(j)],
                "point_i": [str(x) for x in points[i]],
                "point_j": [str(x) for x in points[j]],
                "coordinate": k,
                "coordinate_torus_distance": str(Fraction(ds[k], 2)),
                "torus_distance": str(min_t),
            }
        return {
            "exact": True,
            "method": (
                "half-integer exact reduction: x=z/2, z in Z_7; "
                "d_T(x,y)=d_7(z,z')/2; two independent exact integer checks on z"
            ),
            "d": int(d),
            "M": M,
            "q_lcm_denominators": int(q),
            "min_cyclic_linf": str(min_t) if min_t is not None else None,
            "min_cyclic_linf_fraction": (
                [min_t.numerator, min_t.denominator] if min_t is not None else None
            ),
            "minimizer": minimizer,
            "pairs_checked": M * (M - 1) // 2 if M >= 2 else 0,
            "discrete_checks_on_z": {
                "method_1_box_packing_bitmap": box,
                "method_2_forbidden_chebyshev_ball": ball,
            },
            "condition": "min pairwise cyclic L-infinity >= 1",
        }

    # General rational case: scale to integers m = 2*q*x in Z_{7q}^d.
    # d_T(x,y) = d_{7q}(m(x), m(y)) / (2q);  >= 1  <=>  d_{7q} >= 2q.
    m = np.empty((M, d), dtype=np.int64)
    for i, p in enumerate(points):
        for j, x in enumerate(p):
            num = 2 * q * x.numerator
            den = x.denominator
            if num % den != 0:
                raise WitnessError("internal error: scaling to integers failed")
            m[i, j] = num // den
    N = 7 * q
    D = 2 * q
    res = min_cyclic_pairwise(m, N)
    min_d = res["min"]
    if min_d is None:
        return {
            "exact": True,
            "method": "scaled-integer pairwise verification (single point)",
            "d": int(d),
            "M": M,
            "q_lcm_denominators": int(q),
            "N": int(N),
            "D_min_required": int(D),
            "min_cyclic_linf": None,
            "minimizer": None,
            "pairs_checked": 0,
        }
    i, j = res["pair"]
    coord_d = [cyclic_N(m[i, k], m[j, k], N) for k in range(d)]
    if min_d < D:
        dist = Fraction(int(min_d), 2 * q)
        k = int(np.argmax([int(v) for v in coord_d]))
        msg = (
            "torus witness invalid: pair (%d,%d) has exact cyclic L-infinity "
            "distance %s < 1 (coordinate %d: %s vs %s)"
            % (
                i,
                j,
                str(dist),
                k,
                str(points[i][k]),
                str(points[j][k]),
            )
        )
        raise WitnessError(
            msg,
            {
                "pair": [i, j],
                "point_i": [str(x) for x in points[i]],
                "point_j": [str(x) for x in points[j]],
                "torus_distance": str(dist),
                "coordinate": k,
                "coordinate_torus_distance": str(Fraction(int(coord_d[k]), 2 * q)),
                "q_lcm_denominators": int(q),
                "N": int(N),
                "required_integer_distance": int(D),
                "observed_integer_distance": int(min_d),
                "pairs_checked": M * (M - 1) // 2,
            },
        )
    min_t = Fraction(int(min_d), 2 * q)
    k = int(np.argmax([int(v) for v in coord_d]))
    return {
        "exact": True,
        "method": (
            "exact integer scaling m=2*q*x in Z_(7q)^d; full pairwise exact "
            "cyclic L-infinity minimum; condition min >= 2q"
        ),
        "d": int(d),
        "M": M,
        "q_lcm_denominators": int(q),
        "N": int(N),
        "D_min_required": int(D),
        "min_cyclic_linf": str(min_t),
        "min_cyclic_linf_fraction": [min_t.numerator, min_t.denominator],
        "minimizer": {
            "pair": [int(i), int(j)],
            "point_i": [str(x) for x in points[i]],
            "point_j": [str(x) for x in points[j]],
            "coordinate": k,
            "coordinate_torus_distance": str(Fraction(int(coord_d[k]), 2 * q)),
            "torus_distance": str(min_t),
        },
        "pairs_checked": M * (M - 1) // 2,
        "condition": "min pairwise cyclic L-infinity >= 1",
    }


# ---------------------------------------------------------------------------
# parsers / validators (WITNESS_FORMAT.md)
# ---------------------------------------------------------------------------

def _parse_header(obj, expected_kind, label):
    if not isinstance(obj, dict):
        raise WitnessError(f"{label}: top-level JSON value must be an object")
    kind = obj.get("kind")
    if kind != expected_kind:
        raise WitnessError(
            f"{label}: kind must be {expected_kind!r}, got {kind!r}"
        )
    wid = obj.get("witness_id")
    if not isinstance(wid, str) or not wid:
        raise WitnessError(f"{label}: witness_id must be a non-empty string")
    d = obj.get("d")
    if not is_plain_int(d) or not (1 <= d <= 16):
        raise WitnessError(
            f"{label}: d must be a JSON integer in 1..16, got {d!r}"
        )
    claimed = obj.get("claimed_M")
    if not is_plain_int(claimed) or claimed < 0:
        raise WitnessError(
            f"{label}: claimed_M must be a non-negative JSON integer, got {claimed!r}"
        )
    pts = obj.get("points")
    if not isinstance(pts, list):
        raise WitnessError(f"{label}: points must be a JSON list")
    if len(pts) != claimed:
        raise WitnessError(
            f"{label}: claimed_M={claimed} does not match len(points)={len(pts)}"
        )
    return wid, d, claimed, pts


def make_torus_witness(witness_id, d, points, source, notes=""):
    return {
        "witness_id": witness_id,
        "kind": "continuous_torus",
        "d": int(d),
        "claimed_M": len(points),
        "points": [[str(x) for x in p] for p in points],
        "source": source,
        "notes": notes,
    }


def make_discrete_witness(witness_id, d, points, source, notes=""):
    return {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": int(d),
        "claimed_M": len(points),
        "points": [[int(x) for x in p] for p in points],
        "source": source,
        "notes": notes,
    }


def parse_torus_witness(obj):
    """Strict WITNESS_FORMAT parser + exact validator for continuous_torus."""
    label = "torus witness"
    wid, d, claimed, pts_raw = _parse_header(obj, "continuous_torus", label)
    pts = []
    for i, pt in enumerate(pts_raw):
        if not isinstance(pt, list):
            raise WitnessError(f"points[{i}]: must be a JSON list")
        if len(pt) != d:
            raise WitnessError(
                f"points[{i}]: length {len(pt)} != d={d}"
            )
        row = []
        for j, v in enumerate(pt):
            where = f"points[{i}][{j}]"
            if isinstance(v, bool):
                raise WitnessError(
                    f"{where}: boolean {v!r} is not a rational coordinate"
                )
            if isinstance(v, float):
                raise WitnessError(
                    f"{where}: floating-point coordinate {v!r} is forbidden; "
                    "floats must be rejected (use an exact rational string 'p' or 'p/q')",
                    {"path": "coordinate_type", "coordinate": v},
                )
            if isinstance(v, int):
                f = Fraction(v)
            elif isinstance(v, str):
                if not RAT_RE.fullmatch(v):
                    raise WitnessError(
                        f"{where}: invalid rational string {v!r}; expected 'p' or 'p/q' "
                        "with no decimal point, exponent, or whitespace"
                    )
                f = Fraction(v)
            else:
                raise WitnessError(
                    f"{where}: coordinate has forbidden type {type(v).__name__}; "
                    "expected exact rational string or integer"
                )
            if not (0 <= f < TORUS_MOD):
                raise WitnessError(
                    f"{where}: coordinate {v!r} = {f} is outside required "
                    "half-open range 0 <= x < 7/2",
                    {"path": "coordinate_range", "coordinate": str(v), "value": str(f)},
                )
            row.append(f)
        pts.append(tuple(row))
    pts = tuple(pts)
    seen = {}
    for i, p in enumerate(pts):
        if p in seen:
            raise WitnessError(
                f"duplicate points at indices {seen[p]} and {i}: "
                f"{[str(x) for x in p]}",
                {"path": "duplicate_point", "pair": [seen[p], i]},
            )
        seen[p] = i
    report = torus_points_report(pts, d)
    return {
        "witness_id": wid,
        "d": d,
        "M": claimed,
        "points": pts,
        "report": report,
    }


def parse_discrete_witness(obj):
    """Strict WITNESS_FORMAT parser + exact validator for discrete_z7."""
    label = "discrete witness"
    wid, d, claimed, pts_raw = _parse_header(obj, "discrete_z7", label)
    pts = []
    for i, pt in enumerate(pts_raw):
        if not isinstance(pt, list):
            raise WitnessError(f"points[{i}]: must be a JSON list")
        if len(pt) != d:
            raise WitnessError(f"points[{i}]: length {len(pt)} != d={d}")
        row = []
        for j, v in enumerate(pt):
            where = f"points[{i}][{j}]"
            if isinstance(v, bool) or not isinstance(v, int):
                raise WitnessError(
                    f"{where}: coordinate {v!r} must be a JSON integer in [0,6] "
                    "(floats, booleans and strings are rejected)",
                    {"path": "coordinate_type", "coordinate": repr(v)},
                )
            if not (0 <= v <= 6):
                raise WitnessError(
                    f"{where}: coordinate {v} is outside [0,6]",
                    {"path": "coordinate_range", "coordinate": v},
                )
            row.append(int(v))
        pts.append(tuple(row))
    pts = tuple(pts)
    seen = {}
    for i, p in enumerate(pts):
        if p in seen:
            raise WitnessError(
                f"duplicate points at indices {seen[p]} and {i}: {list(p)}",
                {"path": "duplicate_point", "pair": [seen[p], i]},
            )
        seen[p] = i
    report = discrete_points_report(pts, d)
    box = report["method_1_box_packing_bitmap"]
    ball = report["method_2_forbidden_chebyshev_ball"]
    if not box["passed"] or not ball["passed"]:
        c = box["conflict"] if not box["passed"] else ball["conflict"]
        i, j = c["pair"]
        a = pts[i]
        b = pts[j]
        coord_d = [cyclic7(x, y) for x, y in zip(a, b)]
        msg = (
            f"discrete witness invalid: conflict pair ({i},{j}) with exact "
            f"coordinate cyclic distances {coord_d} and cyclic L-infinity "
            f"{max(coord_d)} < 2"
        )
        raise WitnessError(
            msg,
            {
                "pair": [int(i), int(j)],
                "point_i": list(a),
                "point_j": list(b),
                "coordinate_cyclic_distances": [int(x) for x in coord_d],
                "cyclic_linf": int(max(coord_d)),
                "conflict_from_box_check": (
                    c if not box["passed"] else None
                ),
                "conflict_from_ball_check": (
                    c if not ball["passed"] else None
                ),
            },
        )
    return {
        "witness_id": wid,
        "d": d,
        "M": claimed,
        "points": pts,
        "report": report,
    }
