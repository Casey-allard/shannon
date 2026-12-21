#!/usr/bin/env python3
"""Exact scalable rational-torus pairwise conflict checker (prototype).

Task w15, Pod 6, campaign 2026-12-21_144agent-lower-and-quantum-breakthrough.

Geometry
--------
Points live on the 1-torus  T = R / (7/2) Z, i.e. coordinates are exact
rationals in the half-open interval [0, 7/2).  The cyclic L_infinity distance
between two points x, y in T^d is

    dist_inf(x, y) = max_i  min(|x_i - y_i|, 7/2 - |x_i - y_i|).

A finite set is a valid torus packing witness iff every pair has
dist_inf(x, y) >= 1.  The strict boundary convention matters:

    * dist_inf == 1 exactly  -> VALID (non-conflicting);
    * dist_inf <  1          -> CONFLICT;
    * duplicate point        -> CONFLICT (distance 0);
    * x_i == 7/2 or x_i < 0  -> malformed witness (out of range).

Certification uses ``fractions.Fraction`` only.  No floating-point value is
ever created, compared or rounded in the certificate path.  Strings must be
integer or rational strings ("p" or "p/q"); JSON floats, booleans, decimal
strings like "0.5" and exponents are rejected.

Three exact algorithms are provided for differential testing/benchmarking:

* ``naive``  -- direct O(M^2 d) all-pairs check (reference).
* ``sweep``  -- exact cyclic sorted sweep: for every coordinate count the
  pairs whose cyclic distance in that coordinate is < 1 with a doubled-sorted
  two-pointer sweep; choose the coordinate with the fewest such candidate
  pairs; stream only those candidate pairs and test all other coordinates
  exactly with early exit.  O(d M log M + c_min * d) exact Fraction work,
  worst case O(M^2 d), memory O(M).
* ``grid``   -- exact rational cell-bucket trie: cells of width 1/2 (7 cyclic
  cells per coordinate); any pair with cyclic distance < 1 in every coordinate
  must have cell indices differing by at most 2 cyclically in every coordinate
  (neighbour offsets {0, +-1, +-2}); candidate points are looked up in a trie
  and then tested exactly.  Also exact; worst case O(M^2 d) with an
  exponential-in-d neighbour fan-out in the worst case, memory O(M d).

Both ``sweep`` and ``grid`` decide the *exact* same predicate as ``naive``;
this is verified by randomised differential tests in ``selftest_and_bench.py``.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

# ---------------------------------------------------------------------------
# Exact constants (never floats)
# ---------------------------------------------------------------------------
TORUS_LENGTH = Fraction(7, 2)          # 7/2
HALF_LENGTH = Fraction(7, 4)           # 7/4
ONE = Fraction(1)
MAX_D = 16                             # campaign witness format allows d=1..16

# Cell geometry for the exact grid-bucket method: 7 cyclic cells of width 1/2.
CELL_WIDTH_INV = 2                     # 1 / cell width
NUM_CELLS = 7
NEIGHBOUR_OFFSETS = (0, 1, 2, 5, 6)    # {0, +1, +2, -2, -1} mod 7

_RATIONAL_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")


class WitnessFormatError(ValueError):
    """Raised when a rational torus witness is structurally malformed."""


# ---------------------------------------------------------------------------
# Strict exact parsing / validation
# ---------------------------------------------------------------------------
def parse_rational(value) -> Fraction:
    """Parse one exact rational coordinate.

    Accepted: ``int`` (not bool), ``Fraction``, or a string matching
    ``[+-]?digits[/digits]``.  Rejected: float, bool, None, decimal strings,
    exponent strings, anything else.
    """
    if isinstance(value, bool):
        raise WitnessFormatError("boolean is not a rational coordinate")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        if not _RATIONAL_RE.match(value):
            raise WitnessFormatError(
                "coordinate string must be an integer 'p' or fraction 'p/q' "
                f"(no float/decimal/exponent), got {value!r}"
            )
        if "/" in value:
            num_s, den_s = value.split("/", 1)
            if int(den_s) == 0:
                raise WitnessFormatError(f"zero denominator in coordinate {value!r}")
            return Fraction(int(num_s), int(den_s))
        return Fraction(int(value))
    raise WitnessFormatError(
        f"unsupported coordinate type {type(value).__name__}: {value!r} "
        "(floats are never accepted)"
    )


def parse_coordinate(value) -> Fraction:
    """Parse a coordinate and enforce the half-open range 0 <= x < 7/2."""
    q = parse_rational(value)
    if q < 0:
        raise WitnessFormatError(f"coordinate {q} is negative (must satisfy 0 <= x < 7/2)")
    if q >= TORUS_LENGTH:
        raise WitnessFormatError(
            f"coordinate {q} is outside the half-open range [0, 7/2); "
            "the boundary 7/2 is NOT included"
        )
    return q


def parse_witness(witness):
    """Validate a ``continuous_torus`` witness dict.

    Returns ``(d, M, points)`` where points is a tuple of tuples of Fraction.
    """
    if not isinstance(witness, dict):
        raise WitnessFormatError("witness must be a JSON object")
    kind = witness.get("kind")
    if kind != "continuous_torus":
        raise WitnessFormatError(
            f"kind must be 'continuous_torus' for the rational torus checker, got {kind!r}"
        )
    d = witness.get("d")
    if isinstance(d, bool) or not isinstance(d, int):
        raise WitnessFormatError("d must be an integer")
    if not (1 <= d <= MAX_D):
        raise WitnessFormatError(f"d must satisfy 1 <= d <= {MAX_D}, got {d}")
    claimed_M = witness.get("claimed_M")
    if isinstance(claimed_M, bool) or not isinstance(claimed_M, int):
        raise WitnessFormatError("claimed_M must be an integer")
    if claimed_M < 1:
        raise WitnessFormatError("claimed_M must be >= 1 (empty packing is not a record witness)")
    raw_points = witness.get("points")
    if not isinstance(raw_points, list):
        raise WitnessFormatError("points must be a list")
    if len(raw_points) != claimed_M:
        raise WitnessFormatError(
            f"claimed_M={claimed_M} does not equal len(points)={len(raw_points)}"
        )
    points = []
    for idx, raw in enumerate(raw_points):
        if not isinstance(raw, (list, tuple)):
            raise WitnessFormatError(f"point {idx} is not a list of coordinates")
        if len(raw) != d:
            raise WitnessFormatError(
                f"point {idx} has length {len(raw)}, expected d={d}"
            )
        try:
            point = tuple(parse_coordinate(v) for v in raw)
        except WitnessFormatError as exc:
            raise WitnessFormatError(f"point {idx}: {exc}") from None
        points.append(point)
    return d, claimed_M, tuple(points)


def parse_torus_witness_file(path):
    """Load JSON from *path* and parse it as a continuous_torus witness."""
    with open(path, "r", encoding="utf-8") as fh:
        witness = json.load(fh)
    return witness, parse_witness(witness)


# ---------------------------------------------------------------------------
# Exact pairwise geometry
# ---------------------------------------------------------------------------
def cyclic_distance(a: Fraction, b: Fraction) -> Fraction:
    """Exact cyclic distance on R / (7/2) Z (a, b are Fractions in [0, 7/2))."""
    diff = a - b
    if diff < 0:
        diff = -diff
    other = TORUS_LENGTH - diff
    return diff if diff <= other else other


def pair_is_conflict(p, q) -> bool:
    """True iff every coordinate has exact cyclic distance < 1."""
    for a, b in zip(p, q):
        if cyclic_distance(a, b) >= ONE:
            return False
    return True


def pair_max_distance(p, q) -> Fraction:
    """Exact cyclic L_infinity distance of two points (small-M diagnostics)."""
    best = Fraction(0)
    for a, b in zip(p, q):
        d = cyclic_distance(a, b)
        if d > best:
            best = d
    return best


def min_pairwise_distance(points):
    """Exact minimum pairwise distance and the attaining pair (O(M^2 d))."""
    m = len(points)
    if m < 2:
        return None, None
    best = None
    best_pair = None
    for i in range(m):
        for j in range(i + 1, m):
            d = pair_max_distance(points[i], points[j])
            if best is None or d < best:
                best = d
                best_pair = (i, j)
    return best, best_pair


def find_duplicate(points):
    """Return (first_index, duplicate_index) of any equal rational point, or None.

    Fractions are canonical, so "1/2" and "3/6" and "2/4" all hash equal.
    """
    seen = {}
    for idx, point in enumerate(points):
        prev = seen.get(point)
        if prev is not None:
            return prev, idx
        seen[point] = idx
    return None


def torus_volume_floor(d: int) -> int:
    """Exact floor of vol(T^d) = (7/2)^d, a necessary packing upper bound.

    For a valid set the open unit cubes centered at the points are pairwise
    disjoint, so M <= (7/2)^d; since (7/2)^d is never an integer for d>=1,
    M <= floor((7/2)^d).
    """
    return (7 ** d) // (2 ** d)


# ---------------------------------------------------------------------------
# Method 1: naive all-pairs (reference)
# ---------------------------------------------------------------------------
def find_conflict_naive(points, d=None):
    """Return the first conflicting pair (i, j), or None.  O(M^2 d)."""
    m = len(points)
    for i in range(m):
        pi = points[i]
        for j in range(i + 1, m):
            if pair_is_conflict(pi, points[j]):
                return i, j
    return None


# ---------------------------------------------------------------------------
# Method 2: exact cyclic sorted sweep with candidate-count pruning
# ---------------------------------------------------------------------------
def _sorted_sweep_counts(values):
    """Exact two-pointer count of unordered pairs with cyclic dist < 1.

    ``values`` is a list of M Fractions in [0, 7/2).  Works on the doubled
    sorted array [v_0..v_{M-1}, v_0+L..v_{M-1}+L]: for each position p < M the
    forward partners strictly inside (ext[p], ext[p]+1) are exactly the pairs
    whose cyclic distance is < 1 (each such unordered pair is counted once,
    since L = 3.5 > 2 makes the <1 forward direction unique).

    Returns ``(total, order, per_sorted_position_counts)``.
    """
    m = len(values)
    order = sorted(range(m), key=values.__getitem__)
    ext = [values[i] for i in order]
    ext = ext + [v + TORUS_LENGTH for v in ext]
    q = 1
    counts = [0] * m
    total = 0
    for p in range(m):
        if q < p + 1:
            q = p + 1
        limit = ext[p] + ONE
        upper = p + m
        while q < upper and ext[q] < limit:
            q += 1
        c = q - (p + 1)
        counts[p] = c
        total += c
    return total, order, counts


def iter_candidate_pairs(values, order):
    """Yield every unordered pair whose cyclic distance in *values* is < 1.

    Exact streaming generator over the doubled sorted array; uses O(M) memory.
    """
    m = len(values)
    ext = [values[i] for i in order]
    ext = ext + [v + TORUS_LENGTH for v in ext]
    q = 1
    for p in range(m):
        if q < p + 1:
            q = p + 1
        limit = ext[p] + ONE
        upper = p + m
        while q < upper and ext[q] < limit:
            q += 1
        i = order[p]
        for k in range(p + 1, q):
            yield i, order[k - m] if k >= m else order[k]


def check_sweep(points, d, collect_stats=True):
    """Exact conflict check via sorted sweep + best-coordinate pruning.

    Returns a result dict with ``ok``, ``reason``, ``conflict_pair`` and
    exact-comparison statistics.  Precondition: every coordinate is a Fraction
    in [0, 7/2).
    """
    m = len(points)
    stats = {
        "method": "sweep",
        "M": m,
        "d": d,
        "candidate_counts_by_coordinate": [],
        "pivot_coordinate": None,
        "candidate_pairs_pivot": 0,
        "coordinate_comparisons": 0,
    }
    if m < 2:
        return {"ok": True, "reason": "valid", "conflict_pair": None, **stats}

    dup = find_duplicate(points)
    if dup is not None:
        return {
            "ok": False,
            "reason": "duplicate_point",
            "conflict_pair": [dup[0], dup[1]],
            "duplicate_pair": [dup[0], dup[1]],
            **stats,
        }

    values_by_coord = [[points[j][c] for j in range(m)] for c in range(d)]
    totals = []
    orders = []
    for c in range(d):
        total, order, _counts = _sorted_sweep_counts(values_by_coord[c])
        totals.append(total)
        orders.append(order)
    stats["candidate_counts_by_coordinate"] = totals

    pivot = min(range(d), key=lambda c: (totals[c], c))
    stats["pivot_coordinate"] = pivot
    stats["candidate_pairs_pivot"] = totals[pivot]
    other_order = sorted((c for c in range(d) if c != pivot), key=lambda c: (totals[c], c))
    stats["parameter_test_order"] = [pivot] + other_order

    tested = 0
    comparisons = 0
    for i, j in iter_candidate_pairs(values_by_coord[pivot], orders[pivot]):
        tested += 1
        pi = points[i]
        pj = points[j]
        separated = False
        for c in other_order:
            comparisons += 1
            if cyclic_distance(pi[c], pj[c]) >= ONE:
                separated = True
                break
        if not separated:
            stats["candidate_pairs_tested"] = tested
            stats["coordinate_comparisons"] = comparisons
            return {
                "ok": False,
                "reason": "conflict",
                "conflict_pair": [i, j],
                **stats,
            }
    stats["candidate_pairs_tested"] = tested
    stats["coordinate_comparisons"] = comparisons
    return {"ok": True, "reason": "valid", "conflict_pair": None, **stats}


# ---------------------------------------------------------------------------
# Method 3: exact cell-bucket trie (cells of width 1/2, 7 cyclic cells)
# ---------------------------------------------------------------------------
def cell_index(x: Fraction) -> int:
    """Exact floor(x / (1/2)) = floor(2x) in {0..6} for x in [0, 7/2)."""
    return (x.numerator * CELL_WIDTH_INV) // x.denominator


def _trie_insert(root, cells, idx):
    """Insert a cell tuple; returns the number of newly created trie nodes."""
    new_nodes = 0
    node = root
    for c in cells:
        nxt = node.get(c)
        if nxt is None:
            nxt = {}
            node[c] = nxt
            new_nodes += 1
        node = nxt
    node.setdefault(None, []).append(idx)
    return new_nodes


def _trie_query(node, dim, d, cells, out):
    if dim == d:
        out.extend(node.get(None, ()))
        return
    base = cells[dim]
    for off in NEIGHBOUR_OFFSETS:
        child = node.get((base + off) % NUM_CELLS)
        if child is not None:
            _trie_query(child, dim + 1, d, cells, out)


def check_grid(points, d, collect_stats=True):
    """Exact conflict check via cell-bucket trie + exact verification.

    Cells have width 1/2.  If two points conflict (cyclic distance < 1 in every
    coordinate), their cell indices differ by at most 2 cyclically in every
    coordinate, so only the 5 neighbour offsets {0, +-1, +-2} are searched.
    """
    m = len(points)
    stats = {
        "method": "grid",
        "M": m,
        "d": d,
        "grid_cells_per_axis": NUM_CELLS,
        "grid_cell_width": "1/2",
        "trie_nodes": 1,
        "cell_candidates": 0,
        "coordinate_comparisons": 0,
    }
    if m < 2:
        return {"ok": True, "reason": "valid", "conflict_pair": None, **stats}

    dup = find_duplicate(points)
    if dup is not None:
        return {
            "ok": False,
            "reason": "duplicate_point",
            "conflict_pair": [dup[0], dup[1]],
            "duplicate_pair": [dup[0], dup[1]],
            **stats,
        }

    root = {}
    candidates = []
    nodes = 1
    cell_candidates = 0
    comparisons = 0
    for idx, point in enumerate(points):
        cells = tuple(cell_index(x) for x in point)
        candidates.clear()
        _trie_query(root, 0, d, cells, candidates)
        for other in candidates:
            cell_candidates += 1
            comparisons += 1
            if pair_is_conflict(points[other], point):
                stats["trie_nodes"] = nodes
                stats["cell_candidates"] = cell_candidates
                stats["coordinate_comparisons"] = comparisons
                return {
                    "ok": False,
                    "reason": "conflict",
                    "conflict_pair": [other, idx],
                    **stats,
                }
        nodes += _trie_insert(root, cells, idx)
    stats["trie_nodes"] = nodes
    stats["cell_candidates"] = cell_candidates
    stats["coordinate_comparisons"] = comparisons
    return {"ok": True, "reason": "valid", "conflict_pair": None, **stats}


# ---------------------------------------------------------------------------
# Unified API
# ---------------------------------------------------------------------------
def check_points(points, d, method="sweep"):
    """Run one exact method on already-parsed Fraction points (no validation)."""
    if method == "naive":
        m = len(points)
        dup = find_duplicate(points)
        if dup is not None:
            return {
                "ok": False,
                "reason": "duplicate_point",
                "conflict_pair": [dup[0], dup[1]],
                "duplicate_pair": [dup[0], dup[1]],
                "method": "naive",
                "M": m,
                "d": d,
            }
        pair = find_conflict_naive(points, d)
        if pair is not None:
            return {
                "ok": False,
                "reason": "conflict",
                "conflict_pair": [pair[0], pair[1]],
                "method": "naive",
                "M": m,
                "d": d,
            }
        return {"ok": True, "reason": "valid", "conflict_pair": None, "method": "naive", "M": m, "d": d}
    if method == "sweep":
        return check_sweep(points, d)
    if method == "grid":
        return check_grid(points, d)
    raise ValueError(f"unknown method {method!r}")


def verify_torus_witness(witness, method="sweep"):
    """Validate + certify a continuous_torus witness dict.

    Never raises for malformed input: returns ``{'ok': False,
    'reason': 'invalid_witness', 'error': ...}`` instead.
    """
    try:
        d, claimed_M, points = parse_witness(witness)
    except WitnessFormatError as exc:
        return {
            "ok": False,
            "reason": "invalid_witness",
            "error": str(exc),
            "exact_arithmetic": "fractions.Fraction",
            "method": method,
        }
    result = check_points(points, d, method=method)
    result["witness_id"] = witness.get("witness_id")
    result["claimed_M"] = claimed_M
    result["parsed_M"] = len(points)
    result["volume_bound_floor"] = torus_volume_floor(d)
    result["exact_arithmetic"] = "fractions.Fraction"
    result["no_float_used"] = True
    if result["ok"] and len(points) > torus_volume_floor(d):
        # Should be unreachable: volume bound is a theorem, kept as a guard.
        result["ok"] = False
        result["reason"] = "internal_volume_bound_contradiction"
    return result


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _build_arg_parser():
    p = argparse.ArgumentParser(
        description="Exact fractions.Fraction torus pairwise conflict checker (prototype)."
    )
    p.add_argument("--witness", required=True, help="path to a continuous_torus JSON witness")
    p.add_argument("--method", choices=("sweep", "grid", "naive"), default="sweep")
    p.add_argument("--json", action="store_true", help="emit machine-readable JSON only")
    return p


def main(argv=None):
    args = _build_arg_parser().parse_args(argv)
    with open(args.witness, "r", encoding="utf-8") as fh:
        witness = json.load(fh)
    result = verify_torus_witness(witness, method=args.method)
    if args.json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        status = "PASS" if result["ok"] else "FAIL"
        print(f"{status}: reason={result['reason']} method={result['method']} "
              f"d={result.get('d')} M={result.get('parsed_M')}")
        if result.get("error"):
            print(f"error: {result['error']}")
        if result.get("conflict_pair") is not None:
            print(f"conflict_pair: {result['conflict_pair']}")
        if result["ok"]:
            print("certified: exact Fractions, all pairs cyclic L_infinity >= 1")
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
