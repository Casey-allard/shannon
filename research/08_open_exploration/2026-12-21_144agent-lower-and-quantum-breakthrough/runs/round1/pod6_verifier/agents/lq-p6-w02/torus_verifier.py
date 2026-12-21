#!/usr/bin/env python3
"""Exact rational reference verifier for continuous-torus packings.

Witness format: ``kind == "continuous_torus"`` as specified in
``WITNESS_FORMAT.md`` of the 2026-12-21 144-agent campaign.

All certification arithmetic uses :class:`fractions.Fraction` only.  No
floating-point value is ever used to accept or reject a witness.  The scalable
pair strategy (a balanced k-d tree with exact Fraction bounding boxes) is
exact: its pruning bound is a proved lower bound on the cyclic L-infinity
distance, and every unpruned candidate pair is checked with exact Fraction
comparisons.

CLI::

    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        torus_verifier.py check witness.json [--require-improvement]
    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        torus_verifier.py selftest
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from dataclasses import asdict, dataclass, field
from fractions import Fraction
from itertools import product
from pathlib import Path
from typing import Any, Iterable, Sequence

# ---------------------------------------------------------------------------
# Exact constants
# ---------------------------------------------------------------------------

PERIOD = Fraction(7, 2)
HALF_PERIOD = Fraction(7, 4)
MIN_SEPARATION = Fraction(1, 1)
ZERO = Fraction(0, 1)

# Exact certified lower-bound baseline from TARGETS.md / WITNESS_FORMAT.md.
BASELINE_STRING = "3.2588407547461085"
BASELINE = Fraction(BASELINE_STRING)

# Accepted rational coordinate literals: "p" or "p/q" with ASCII digits only.
# Numerator may carry a sign; denominator is an unsigned nonzero integer.
# Leading/trailing/internal whitespace, decimal points, exponents, underscores,
# unicode digits, and signed denominators are deliberately rejected.
_COORDINATE_RE = re.compile(r"[+-]?[0-9]+(?:/[0-9]+)?", re.ASCII)

# Exact integer thresholds floor(BASELINE**d) + 1 for d = 1..16, listed here
# only as a test oracle; certification always recomputes Fraction**d directly.
_THRESHOLD_ORACLE_D1_TO_16 = (
    4,
    11,
    35,
    113,
    368,
    1198,
    3904,
    12721,
    41455,
    135093,
    440246,
    1434689,
    4675422,
    15236456,
    49653182,
    161811813,
)

# ---------------------------------------------------------------------------
# Errors
# ---------------------------------------------------------------------------


class TorusVerificationError(ValueError):
    """Base class for strict witness-format errors."""


class CoordinateError(TorusVerificationError):
    """A coordinate is not a strictly formatted rational in range."""


# ---------------------------------------------------------------------------
# Coordinate / point parsers
# ---------------------------------------------------------------------------


def parse_coordinate(value: Any) -> Fraction:
    """Parse one rational coordinate from JSON.

    Accepted inputs are exactly:

    * a JSON integer (Python ``int`` with ``type(value) is int``; booleans are
      rejected even though ``bool`` subclasses ``int``);
    * a string matching ``[+-]?[0-9]+(/[0-9]+)?`` whose denominator (if any)
      is nonzero.

    Floats, booleans, null, lists/objects, strings with whitespace, decimal
    points, exponents, underscores, unicode digits, signed denominators, or
    zero denominators are rejected.
    """
    if type(value) is int:
        return Fraction(value, 1)
    if type(value) is str:
        if _COORDINATE_RE.fullmatch(value) is None:
            raise CoordinateError(
                "invalid coordinate string %r: expected 'p' or 'p/q' with ASCII "
                "digits, no whitespace/decimal/exponent/underscore" % (value,)
            )
        try:
            out = Fraction(value)
        except (ValueError, ZeroDivisionError) as exc:
            raise CoordinateError(
                "invalid rational coordinate %r: %s" % (value, exc)
            ) from exc
        return out
    raise CoordinateError(
        "coordinate must be a rational string or JSON integer, got %s"
        % (type(value).__name__,)
    )


def parse_point(raw: Any, d: int, point_index: int) -> tuple[Fraction, ...]:
    """Parse one torus point and enforce ``0 <= x < 7/2`` on every coordinate."""
    if type(raw) is not list:
        raise CoordinateError(
            "points[%d] must be a JSON array, got %s"
            % (point_index, type(raw).__name__)
        )
    if len(raw) != d:
        raise CoordinateError(
            "points[%d] has length %d, expected d=%d"
            % (point_index, len(raw), d)
        )
    coords: list[Fraction] = []
    for k, value in enumerate(raw):
        try:
            x = parse_coordinate(value)
        except CoordinateError as exc:
            raise CoordinateError("points[%d][%d]: %s" % (point_index, k, exc)) from exc
        if not (ZERO <= x < PERIOD):
            raise CoordinateError(
                "points[%d][%d]=%s is outside the half-open range [0, 7/2)"
                % (point_index, k, x)
            )
        coords.append(x)
    return tuple(coords)


def cyclic_coordinate_distance(a: Fraction, b: Fraction) -> Fraction:
    """Exact cyclic distance on R / (7/2) Z for a, b in [0, 7/2)."""
    diff = a - b
    if diff < 0:
        diff = -diff
    alt = PERIOD - diff
    return diff if diff < alt else alt


def cyclic_linf_distance(
    p: Sequence[Fraction], q: Sequence[Fraction]
) -> Fraction:
    """Exact max_i min(|p_i-q_i|, 7/2-|p_i-q_i|)."""
    worst = ZERO
    for a, b in zip(p, q):
        d = cyclic_coordinate_distance(a, b)
        if d > worst:
            worst = d
    return worst


def pair_conflicts(p: Sequence[Fraction], q: Sequence[Fraction]) -> bool:
    """Exact predicate: cyclic L-infinity distance is strictly below 1.

    Equivalent to ``cyclic_linf_distance(p, q) < 1`` but avoids constructing
    the minimum: for one coordinate with ``diff = |p_i-q_i|``, the cyclic
    distance is ``< 1`` iff ``diff < 1`` or ``diff > 7/2 - 1 = 5/2``.  The
    pair is safe as soon as one coordinate has ``1 <= diff <= 5/2`` (inclusive
    boundaries belong to the passing side).
    """
    for a, b in zip(p, q):
        diff = a - b
        if diff < 0:
            diff = -diff
        if diff >= MIN_SEPARATION and PERIOD - diff >= MIN_SEPARATION:
            return False
    return True


# ---------------------------------------------------------------------------
# Exact scalable pair strategies
# ---------------------------------------------------------------------------


class _KDNode:
    __slots__ = ("lo", "hi", "left", "right", "ids")

    def __init__(
        self,
        lo: tuple[Fraction, ...],
        hi: tuple[Fraction, ...],
        left: "_KDNode | None" = None,
        right: "_KDNode | None" = None,
        ids: tuple[int, ...] | None = None,
    ) -> None:
        self.lo = lo
        self.hi = hi
        self.left = left
        self.right = right
        self.ids = ids


def _build_kdtree(
    pts: Sequence[tuple[Fraction, ...]],
    ids: list[int],
    d: int,
    leaf_size: int,
) -> _KDNode:
    """Build a balanced k-d tree over exact Fraction coordinates."""
    first = pts[ids[0]]
    lo = list(first)
    hi = list(first)
    for idx in ids[1:]:
        p = pts[idx]
        for k in range(d):
            v = p[k]
            if v < lo[k]:
                lo[k] = v
            if v > hi[k]:
                hi[k] = v
    lo_t = tuple(lo)
    hi_t = tuple(hi)
    if len(ids) <= leaf_size:
        return _KDNode(lo_t, hi_t, ids=tuple(ids))

    axis = 0
    best_spread = hi_t[0] - lo_t[0]
    for k in range(1, d):
        spread = hi_t[k] - lo_t[k]
        if spread > best_spread:
            best_spread = spread
            axis = k
    if best_spread == 0:
        # All coordinates equal: only possible if duplicate points slipped in.
        return _KDNode(lo_t, hi_t, ids=tuple(ids))

    ordered = sorted(ids, key=lambda idx: pts[idx][axis])
    mid = len(ordered) // 2
    left = _build_kdtree(pts, ordered[:mid], d, leaf_size)
    right = _build_kdtree(pts, ordered[mid:], d, leaf_size)
    return _KDNode(lo_t, hi_t, left=left, right=right)


def _kdtree_conflict(
    pts: Sequence[tuple[Fraction, ...]], d: int, leaf_size: int
) -> tuple[tuple[int, int, Fraction] | None, dict[str, int]]:
    """Return the first conflicting pair found by exact k-d tree search.

    Soundness of pruning: a node covers points y with lo_k <= y_k <= hi_k.
    For a fixed query q and coordinate k, the function
    y_k -> min(|q_k-y_k|, 7/2-|q_k-y_k|) is a concave tent on [0, 7/2].
    On [lo_k, hi_k] it is therefore bounded below by its value at an endpoint
    (or by 0 if q_k lies in the interval).  Taking the maximum over coordinates
    gives a lower bound on the cyclic L-infinity distance from q to every point
    in the node.  If that lower bound is >= 1 the node cannot contain a
    conflicting point and is safely pruned.  Every other leaf is inspected with
    exact Fraction pair checks, so completeness holds too.
    """
    n = len(pts)
    metrics = {"nodes_visited": 0, "pair_checks": 0, "leaf_size": leaf_size}
    if n < 2:
        return None, metrics
    root = _build_kdtree(pts, list(range(n)), d, leaf_size)
    period = PERIOD
    half = HALF_PERIOD
    one = MIN_SEPARATION
    nodes_visited = 0
    pair_checks = 0
    for qi in range(n - 1):
        q = pts[qi]
        stack = [root]
        while stack:
            node = stack.pop()
            nodes_visited += 1
            lo = node.lo
            hi = node.hi
            pruned = False
            for k in range(d):
                qk = q[k]
                lk = lo[k]
                hk = hi[k]
                if lk <= qk <= hk:
                    continue
                diff = qk - lk
                if diff < 0:
                    diff = -diff
                if diff > half:
                    diff = period - diff
                dl = diff
                diff = qk - hk
                if diff < 0:
                    diff = -diff
                if diff > half:
                    diff = period - diff
                dh = diff
                lb = dl if dl < dh else dh
                if lb >= one:
                    pruned = True
                    break
            if pruned:
                continue
            ids = node.ids
            if ids is not None:
                for j in ids:
                    if j <= qi:
                        continue
                    pair_checks += 1
                    if pair_conflicts(q, pts[j]):
                        dist = cyclic_linf_distance(q, pts[j])
                        metrics["nodes_visited"] = nodes_visited
                        metrics["pair_checks"] = pair_checks
                        return (qi, j, dist), metrics
            else:
                # LIFO: push arbitrary order; correctness is independent of order.
                stack.append(node.left)
                stack.append(node.right)
    metrics["nodes_visited"] = nodes_visited
    metrics["pair_checks"] = pair_checks
    return None, metrics


def _brute_conflict(
    pts: Sequence[tuple[Fraction, ...]]
) -> tuple[tuple[int, int, Fraction] | None, dict[str, int]]:
    """Exact O(M^2 d) independent oracle."""
    n = len(pts)
    checks = 0
    for i in range(n - 1):
        pi = pts[i]
        for j in range(i + 1, n):
            checks += 1
            if pair_conflicts(pi, pts[j]):
                dist = cyclic_linf_distance(pi, pts[j])
                return (i, j, dist), {"pair_checks": checks}
    return None, {"pair_checks": checks}


def _half_cell(point: Sequence[Fraction]) -> tuple[int, ...]:
    """Floor(2 x) in {0,...,6} for x in [0, 7/2): cells have exact width 1/2."""
    return tuple((2 * x.numerator) // x.denominator for x in point)


def _cellhash_conflict(
    pts: Sequence[tuple[Fraction, ...]], d: int
) -> tuple[tuple[int, int, Fraction] | None, dict[str, int]]:
    """Exact cell-hash strategy using cells of width 1/2.

    Lemma: partition [0, 7/2) into the 7 half-open cells
    [j/2, (j+1)/2), j=0..6.  If two coordinates satisfy cyclic distance < 1,
    their cell indices differ modulo 7 by an element of {-2,-1,0,1,2}.
    (An index difference of 3 leaves a direct gap > 1 and a wrap gap > 3/2.)
    Therefore every conflicting pair lies in cyclically neighbouring cells in
    every coordinate.  Iterating all 5^d neighbour offsets is expensive in high
    dimension but is a useful independent exact strategy in low dimension.
    """
    n = len(pts)
    cells: dict[tuple[int, ...], list[int]] = {}
    cell_of: list[tuple[int, ...]] = []
    for i, p in enumerate(pts):
        c = _half_cell(p)
        cell_of.append(c)
        cells.setdefault(c, []).append(i)
    offsets = tuple(product((-2, -1, 0, 1, 2), repeat=d))
    checks = 0
    probes = 0
    for i in range(n - 1):
        ci = cell_of[i]
        pi = pts[i]
        for off in offsets:
            key = tuple((ci[k] + off[k]) % 7 for k in range(d))
            bucket = cells.get(key)
            if bucket is None:
                continue
            probes += len(bucket)
            for j in bucket:
                if j <= i:
                    continue
                checks += 1
                if pair_conflicts(pi, pts[j]):
                    dist = cyclic_linf_distance(pi, pts[j])
                    return (i, j, dist), {
                        "pair_checks": checks,
                        "cell_probes": probes,
                        "neighbour_offsets": len(offsets),
                    }
    return None, {
        "pair_checks": checks,
        "cell_probes": probes,
        "neighbour_offsets": len(offsets),
    }


def _find_conflict(
    pts: Sequence[tuple[Fraction, ...]],
    d: int,
    method: str,
    leaf_size: int,
) -> tuple[tuple[int, int, Fraction] | None, dict[str, Any]]:
    n = len(pts)
    if method == "auto":
        if n <= 64:
            chosen = "brute"
        else:
            chosen = "kdtree"
    else:
        chosen = method
    if chosen == "brute":
        conflict, metrics = _brute_conflict(pts)
    elif chosen == "kdtree":
        conflict, metrics = _kdtree_conflict(pts, d, leaf_size)
    elif chosen == "cellhash":
        conflict, metrics = _cellhash_conflict(pts, d)
    else:
        raise ValueError("unknown pair method %r" % (method,))
    out: dict[str, Any] = {"method": chosen}
    out.update(metrics)
    return conflict, out


# ---------------------------------------------------------------------------
# Improvement arithmetic
# ---------------------------------------------------------------------------


def improvement_threshold(
    d: int, baseline: Fraction | str = BASELINE
) -> Fraction:
    """Exact right-hand side Fraction(baseline) ** d."""
    b = _coerce_baseline(baseline)
    if type(d) is not int or d < 0:
        raise ValueError("d must be a nonnegative integer")
    return b**d


def certifies_improvement(
    M: int, d: int, baseline: Fraction | str = BASELINE
) -> bool:
    """Exact predicate Fraction(M) > Fraction(baseline) ** d."""
    if type(M) is not int or type(d) is not int or M < 0 or d < 0:
        return False
    return Fraction(M, 1) > _coerce_baseline(baseline) ** d


def _coerce_baseline(baseline: Fraction | str) -> Fraction:
    if isinstance(baseline, Fraction):
        return baseline
    if type(baseline) is str:
        return Fraction(baseline)
    if type(baseline) is int:
        return Fraction(baseline, 1)
    raise TypeError("baseline must be an exact Fraction, int, or decimal string")


# ---------------------------------------------------------------------------
# Witness verification
# ---------------------------------------------------------------------------


@dataclass
class VerificationReport:
    witness_id: str | None = None
    kind: str | None = None
    d: int | None = None
    claimed_M: int | None = None
    n_points: int | None = None
    schema_ok: bool = False
    distinct_ok: bool = False
    pairwise_ok: bool = False
    packing_ok: bool = False
    arithmetic_improvement: bool = False
    certifies_improvement: bool = False
    baseline: str = str(BASELINE)
    improvement_rhs: str | None = None
    pair_method: str | None = None
    pair_metrics: dict[str, Any] = field(default_factory=dict)
    duplicate: dict[str, Any] | None = None
    conflict: dict[str, Any] | None = None
    errors: list[str] = field(default_factory=list)
    status: str = "FAIL"

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _strict_json_loads(text: str) -> Any:
    """Parse JSON rejecting floats' non-finite constants and duplicate keys."""

    def reject_constant(token: str) -> Any:
        raise ValueError("non-standard JSON constant %r is not allowed" % (token,))

    def no_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for key, value in pairs:
            if key in out:
                raise ValueError("duplicate JSON object key %r" % (key,))
            out[key] = value
        return out

    return json.loads(
        text,
        parse_constant=reject_constant,
        object_pairs_hook=no_duplicate_keys,
    )


def load_witness_file(path: str | Path) -> Any:
    """Read UTF-8 JSON strictly (no NaN/Infinity, no duplicate keys)."""
    with open(path, "r", encoding="utf-8") as handle:
        text = handle.read()
    return _strict_json_loads(text)


def verify_witness(
    obj: Any,
    *,
    method: str = "auto",
    require_metadata: bool = True,
    baseline: Fraction | str = BASELINE,
    leaf_size: int = 24,
) -> VerificationReport:
    """Verify a parsed continuous-torus witness object exactly.

    ``method`` is one of ``auto``, ``brute``, ``kdtree``, ``cellhash``.
    ``baseline`` exists for synthetic tests; campaign verification should keep
    the default exact baseline ``3.2588407547461085``.

    No exception is raised for an invalid witness; the returned report has
    ``packing_ok == False`` and a non-empty ``errors`` list.
    """
    report = VerificationReport()
    try:
        baseline_fraction = _coerce_baseline(baseline)
    except Exception as exc:  # pragma: no cover - defensive API guard
        report.errors.append("invalid baseline: %s" % (exc,))
        return report
    report.baseline = str(baseline_fraction)

    if type(obj) is not dict:
        report.errors.append(
            "witness JSON must be an object, got %s" % (type(obj).__name__,)
        )
        return report

    # --- metadata / top-level schema -------------------------------------
    wid = obj.get("witness_id")
    if wid is not None:
        if type(wid) is not str or len(wid) == 0:
            report.errors.append("witness_id must be a non-empty string")
        else:
            report.witness_id = wid
    elif require_metadata:
        report.errors.append("missing required witness_id (non-empty string)")

    kind = obj.get("kind")
    report.kind = kind if type(kind) is str else None
    if kind != "continuous_torus":
        report.errors.append(
            "kind must be exactly 'continuous_torus', got %r" % (kind,)
        )

    source = obj.get("source")
    if "source" in obj:
        if type(source) is not dict:
            report.errors.append("source must be a JSON object")
    elif require_metadata:
        report.errors.append("missing required source (JSON object with provenance)")

    if "notes" in obj and type(obj.get("notes")) is not str:
        report.errors.append("notes, when present, must be a string")

    d = obj.get("d")
    if type(d) is not int or isinstance(d, bool) or d < 1:
        report.errors.append("d must be a positive JSON integer")
    else:
        report.d = d

    claimed_M = obj.get("claimed_M")
    if type(claimed_M) is not int or isinstance(claimed_M, bool) or claimed_M < 0:
        report.errors.append("claimed_M must be a nonnegative JSON integer")
    else:
        report.claimed_M = claimed_M

    raw_points = obj.get("points")
    if type(raw_points) is not list:
        report.errors.append("points must be a JSON array")
    else:
        report.n_points = len(raw_points)
        if report.claimed_M is not None and len(raw_points) != report.claimed_M:
            report.errors.append(
                "len(points)=%d does not equal claimed_M=%d"
                % (len(raw_points), report.claimed_M)
            )

    # Arithmetic on claimed M and d is recorded even when other checks fail.
    if report.d is not None and report.claimed_M is not None:
        rhs = baseline_fraction**report.d
        report.improvement_rhs = str(rhs)
        report.arithmetic_improvement = Fraction(report.claimed_M, 1) > rhs

    if report.errors:
        return report

    # At this point d >= 1, claimed_M >= 0, len(points) == claimed_M, kind ok.
    assert report.d is not None and report.claimed_M is not None
    assert type(raw_points) is list

    # --- coordinate parsing / range --------------------------------------
    points: list[tuple[Fraction, ...]] = []
    for idx, raw_point in enumerate(raw_points):
        try:
            points.append(parse_point(raw_point, report.d, idx))
        except CoordinateError as exc:
            report.errors.append(str(exc))
            return report
    report.schema_ok = True

    # --- distinctness (canonical Fraction equality) -----------------------
    seen: dict[tuple[Fraction, ...], int] = {}
    for idx, p in enumerate(points):
        prev = seen.get(p)
        if prev is not None:
            report.duplicate = {
                "indices": [prev, idx],
                "canonical_point": [str(x) for x in p],
            }
            report.errors.append(
                "duplicate rational point at indices %d and %d (canonical %s)"
                % (prev, idx, [str(x) for x in p])
            )
            return report
        seen[p] = idx
    report.distinct_ok = True

    # --- pairwise cyclic L-infinity >= 1 ----------------------------------
    conflict, metrics = _find_conflict(points, report.d, method, leaf_size)
    report.pair_method = metrics.get("method")
    report.pair_metrics = metrics
    if conflict is not None:
        i, j, dist = conflict
        report.conflict = {
            "indices": [i, j],
            "distance": str(dist),
            "distance_numerator": dist.numerator,
            "distance_denominator": dist.denominator,
            "points": [
                [str(x) for x in points[i]],
                [str(x) for x in points[j]],
            ],
        }
        report.errors.append(
            "cyclic L-infinity conflict between points %d and %d: "
            "distance %s < 1" % (i, j, dist)
        )
        return report
    report.pairwise_ok = True
    report.packing_ok = True
    report.certifies_improvement = report.arithmetic_improvement
    report.status = (
        "PASS_CERTIFIED_IMPROVEMENT"
        if report.certifies_improvement
        else "PASS_VALID_NO_IMPROVEMENT"
    )
    return report


def verify_witness_file(
    path: str | Path,
    *,
    method: str = "auto",
    require_metadata: bool = True,
    baseline: Fraction | str = BASELINE,
    leaf_size: int = 24,
) -> VerificationReport:
    """Load strict JSON from ``path`` and verify it exactly."""
    try:
        obj = load_witness_file(path)
    except Exception as exc:
        report = VerificationReport()
        report.errors.append("could not load witness JSON: %s" % (exc,))
        return report
    return verify_witness(
        obj,
        method=method,
        require_metadata=require_metadata,
        baseline=baseline,
        leaf_size=leaf_size,
    )


# ---------------------------------------------------------------------------
# Built-in deterministic self-test
# ---------------------------------------------------------------------------


def _selftest_fixture(
    points: list[Any],
    d: int,
    *,
    claimed_M: int | None = None,
    witness_id: str = "selftest-witness",
) -> dict[str, Any]:
    return {
        "witness_id": witness_id,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        "points": points,
        "source": {
            "pod": "pod6_verifier",
            "agent": "lq-p6-w02",
            "method": "built-in deterministic selftest fixture",
        },
        "notes": "synthetic fixture; not a record candidate",
    }


def _grid_points(d: int, values: Sequence[str]) -> list[list[str]]:
    return [list(t) for t in product(values, repeat=d)]


def run_selftest() -> dict[str, Any]:
    """Run compact deterministic boundary/format/selftest cases.

    Raises AssertionError with the failing case name if any case fails.
    Returns a JSON-serialisable summary on success.
    """
    names: list[str] = []

    def ok(name: str, condition: bool) -> None:
        if not condition:
            raise AssertionError("selftest case failed: %s" % (name,))
        names.append(name)

    # Exact boundary pass: distance exactly 1 direct and through wrap.
    obj = _selftest_fixture(
        [["0", "0"], ["1", "0"], ["5/2", "0"], ["0", "1"]], 2
    )
    rep = verify_witness(obj, method="brute")
    ok("exact_boundary_distance_1_passes", rep.packing_ok and not rep.errors)
    ok("valid_packing_no_improvement", rep.status == "PASS_VALID_NO_IMPROVEMENT")

    # Just below 1 fails on the direct side and on the wrap side.
    eps = "1/1000000000"
    eps_f = Fraction(1, 1000000000)
    rep = verify_witness(
        _selftest_fixture([["0", "0"], ["999999999/1000000000", "0"]], 2),
        method="brute",
    )
    ok(
        "just_below_1_direct_fails",
        (not rep.packing_ok)
        and rep.conflict is not None
        and Fraction(rep.conflict["distance"]) == Fraction(1) - eps_f,
    )
    rep = verify_witness(
        _selftest_fixture([["0", "0"], ["2500000001/1000000000", "0"]], 2),
        method="brute",
    )
    ok(
        "just_below_1_wrap_fails",
        (not rep.packing_ok)
        and rep.conflict is not None
        and Fraction(rep.conflict["distance"]) == Fraction(1) - eps_f,
    )

    # Out-of-range coordinates.
    rep = verify_witness(_selftest_fixture([["7/2", "0"]], 2), method="brute")
    ok("coordinate_7_over_2_rejected", (not rep.schema_ok) and (not rep.packing_ok))
    rep = verify_witness(_selftest_fixture([["-1/1000", "0"]], 2), method="brute")
    ok("negative_coordinate_rejected", (not rep.schema_ok) and (not rep.packing_ok))
    rep = verify_witness(_selftest_fixture([["7/2", "0"], ["0", "0"]], 2))
    ok("coordinate_7_over_2_rejected_even_multi", not rep.schema_ok)

    # Non-canonical duplicate spellings.
    rep = verify_witness(
        _selftest_fixture([["1/2", "0"], ["2/4", "0/7"]], 2), method="brute"
    )
    ok(
        "noncanonical_duplicate_1_2_eq_2_4_detected",
        (not rep.distinct_ok)
        and rep.duplicate is not None
        and rep.duplicate["indices"] == [0, 1],
    )
    rep = verify_witness(
        _selftest_fixture([[0, "0"], ["0", "0/5"]], 2), method="brute"
    )
    ok(
        "json_int_vs_string_zero_duplicate_detected",
        (not rep.distinct_ok) and rep.duplicate is not None,
    )

    # Strict coordinate parsing.
    accepted = {"1/2": Fraction(1, 2), "2/4": Fraction(1, 2), "3": Fraction(3),
                "-1/3": Fraction(-1, 3), "+1/2": Fraction(1, 2), "0": ZERO,
                "0/5": ZERO, "01/02": Fraction(1, 2)}
    for text, value in accepted.items():
        ok("accept_coordinate_%s" % text, parse_coordinate(text) == value)
    bad_values: list[Any] = [
        0.5, 1.0, 0.0, True, False, None, [], {},
        "1/0", "0/0", " 1/2", "1/2 ", "1 / 2", "1/ 2", "1/-2", "1/+2",
        "1.0", "0.5", "1e-1", "", "/", "1/", "/2", "1/2/3", "1//2",
        "NaN", "nan", "inf", "-inf", "1_0", "1_0/2", "١/٢",
    ]
    for bad in bad_values:
        try:
            parse_coordinate(bad)
        except CoordinateError:
            ok("reject_coordinate_%r" % (bad,), True)
        else:
            ok("reject_coordinate_%r" % (bad,), False)

    # claimed_M / length / d / kind / metadata.
    rep = verify_witness(
        _selftest_fixture([["0", "0"]], 2, claimed_M=2), method="brute"
    )
    ok("claimed_M_mismatch_rejected", not rep.packing_ok and not rep.schema_ok)
    rep = verify_witness(_selftest_fixture([["0"], ["1"]], 2), method="brute")
    ok("wrong_vector_length_rejected", (not rep.schema_ok) and not rep.packing_ok)
    rep = verify_witness(_selftest_fixture([["0", "0"]], 2, claimed_M=True))
    ok("bool_claimed_M_rejected", not rep.packing_ok)
    rep = verify_witness(_selftest_fixture([["0", "0"]], 2, claimed_M=1.0))
    ok("float_claimed_M_rejected", not rep.packing_ok)
    bad_d = _selftest_fixture([["0", "0"]], 2)
    bad_d["d"] = True
    ok("bool_d_rejected", not verify_witness(bad_d).packing_ok)
    bad_kind = _selftest_fixture([["0", "0"]], 2)
    bad_kind["kind"] = "discrete_z7"
    ok("wrong_kind_rejected", not verify_witness(bad_kind).packing_ok)
    no_meta = _selftest_fixture([["0", "0"], ["1", "0"]], 2)
    del no_meta["witness_id"]
    del no_meta["source"]
    ok(
        "missing_metadata_rejected_strictly",
        not verify_witness(no_meta).packing_ok,
    )
    ok(
        "missing_metadata_allowed_when_requested",
        verify_witness(no_meta, require_metadata=False).packing_ok,
    )

    # Valid rational grid packing and all three pair strategies.
    grid3 = _grid_points(3, ["0", "7/6", "7/3"])
    for method in ("brute", "kdtree", "cellhash"):
        rep = verify_witness(_selftest_fixture(grid3, 3), method=method)
        ok("grid_3_d3_valid_%s" % method, rep.packing_ok and rep.n_points == 27)

    # Exact-boundary {0,1}^d packing: all distinct pairs have L_inf = 1.
    cube = _grid_points(4, ["0", "1"])
    rep = verify_witness(_selftest_fixture(cube, 4), method="kdtree")
    ok("unit_cube_boundary_packing_valid", rep.packing_ok and rep.n_points == 16)

    # Perturb one cube point just below the conflict threshold.
    bad_cube = [row[:] for row in cube]
    bad_cube[-1] = ["999/1000", "999/1000", "999/1000", "999/1000"]
    rep = verify_witness(_selftest_fixture(bad_cube, 4), method="brute")
    ok("perturbed_cube_conflict_fails", (not rep.packing_ok) and rep.conflict is not None)

    # Exact improvement threshold oracle, all d=1..16.
    expected = _THRESHOLD_ORACLE_D1_TO_16
    for d, min_M in enumerate(expected, start=1):
        ok("threshold_d%d_below_fails" % d, not certifies_improvement(min_M - 1, d))
        ok("threshold_d%d_min_passes" % d, certifies_improvement(min_M, d))

    # Assignment phrase: exact Fraction(M) > Fraction(baseline_string)**d.
    ok("d5_367_does_not_improve", not certifies_improvement(367, 5))
    ok("d5_368_improves", certifies_improvement(368, 5))
    ok("d6_1197_does_not_improve", not certifies_improvement(1197, 6))
    ok("d6_1198_improves", certifies_improvement(1198, 6))
    ok(
        "literal_inequality_matches",
        all(
            certifies_improvement(M, d)
            == (Fraction(M) > Fraction(BASELINE_STRING) ** d)
            for d in range(1, 17)
            for M in (expected[d - 1] - 1, expected[d - 1])
        ),
    )

    # End-to-end certified improvement path using a small synthetic baseline
    # (the real baseline is never changed for campaign witnesses).
    toy = verify_witness(
        _selftest_fixture([["0", "0"], ["1", "0"], ["0", "1"]], 2),
        method="brute",
        baseline=Fraction(1, 1),
    )
    ok(
        "toy_baseline_certified_improvement_path",
        toy.packing_ok
        and toy.certifies_improvement
        and toy.status == "PASS_CERTIFIED_IMPROVEMENT",
    )
    toy2 = verify_witness(
        _selftest_fixture([["0", "0"], ["1", "0"], ["0", "1"]], 2),
        method="brute",
        baseline=Fraction(10, 1),
    )
    ok(
        "toy_baseline_no_improvement_path",
        toy2.packing_ok
        and not toy2.certifies_improvement
        and toy2.status == "PASS_VALID_NO_IMPROVEMENT",
    )

    return {
        "selftest": "PASS",
        "cases_passed": len(names),
        "case_names": names,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _emit_json(payload: dict[str, Any], json_out: str | Path | None) -> None:
    text = json.dumps(payload, indent=2, sort_keys=False)
    if json_out is not None:
        out_path = Path(json_out)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Exact Fraction-only verifier for continuous-torus witnesses"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    check = sub.add_parser("check", help="verify one witness JSON file")
    check.add_argument("witness", help="path to witness JSON")
    check.add_argument(
        "--require-improvement",
        action="store_true",
        help="exit 0 only if exact M > baseline**d holds as well as validity",
    )
    check.add_argument(
        "--allow-missing-metadata",
        action="store_true",
        help="do not require witness_id/source provenance fields",
    )
    check.add_argument(
        "--method",
        choices=("auto", "brute", "kdtree", "cellhash"),
        default="auto",
    )
    check.add_argument("--leaf-size", type=int, default=24)
    check.add_argument("--json-out", default=None)

    selftest = sub.add_parser("selftest", help="run built-in boundary self-tests")
    selftest.add_argument("--json-out", default=None)

    args = parser.parse_args(list(argv) if argv is not None else None)

    if args.command == "selftest":
        try:
            result = run_selftest()
        except AssertionError as exc:
            payload = {"selftest": "FAIL", "error": str(exc)}
            _emit_json(payload, args.json_out)
            return 1
        _emit_json(result, args.json_out)
        return 0

    report = verify_witness_file(
        args.witness,
        method=args.method,
        require_metadata=not args.allow_missing_metadata,
        leaf_size=args.leaf_size,
    )
    payload = report.to_dict()
    _emit_json(payload, args.json_out)
    if args.require_improvement:
        return 0 if report.certifies_improvement else 1
    return 0 if report.packing_ok else 1


if __name__ == "__main__":
    sys.exit(main())
