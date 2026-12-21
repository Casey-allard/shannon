#!/usr/bin/env python3
"""Pod-3 internal exact verifier and red-team harness (agent lq-p3-w22).

Pure-stdlib, deterministic exact checks for:
  * discrete Z_7^d witnesses (two independent zero-conflict methods),
  * continuous-torus exact-rational witnesses (fractions.Fraction only),
  * compact product generators (factor hash/certificate validation + block lemma).

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod3_verify.py ...

Key convention for discrete witnesses (WITNESS_FORMAT.md): a set S subset Z_7^d is
zero-conflict iff every two DISTINCT points x,y in S satisfy
    max_i min(|x_i-y_i|, 7-|x_i-y_i|) >= 2,
i.e. no pair lies in the same closed cyclic Chebyshev radius-1 box.
Closed radius-1 neighborhoods of two valid codewords MAY overlap when their
separation is exactly 2; only codeword centers are forbidden inside each other's
box.  Method A below marks the offset box union on the codeword-center bitset,
NOT disjointness of neighborhoods.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import sys
import time
from datetime import datetime, timezone
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

# ---------------------------------------------------------------------------
# constants / exact baseline
# ---------------------------------------------------------------------------
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16
BASELINE_STR = "3.2588407547461085"
TORUS_HALF = Fraction(7, 2)
AGENT_NAME = "lq-p3-w22"
POD_NAME = "pod3_blowup"

HERE = Path(__file__).resolve().parent
AGENTS_ROOT = HERE.parent
POD3_ROOT_DEFAULT = AGENTS_ROOT.parent
CAMPAIGN_ROOT_DEFAULT = POD3_ROOT_DEFAULT.parents[2]
SEEDS_ROOT_DEFAULT = CAMPAIGN_ROOT_DEFAULT / "seeds"

INT_RE = re.compile(r"^[+-]?[0-9]+$")
RAT_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")
PRODUCT_TYPE_ALLOW = {
    "product", "direct_product", "cartesian_product", "cartesian", "concat",
    "concatenation", "concatenation_product", "product_lift", "lift_product",
    "block_product", "concatenated_product", "tensor_product", "discrete_z7_product",
    "strong_product_lift", "strong_product", "strong_product_product",
    "cartesian_concatenation", "lexicographic_cartesian_concatenation",
    "lexicographic_cartesian_product", "ordered_product", "concatenation_lift",
}
BAD_TYPE_TOKENS = ("twist", "twisted", "glue", "glued", "polak", "schrijver", "bohman")


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_json_bytes(obj) -> bytes:
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)).encode("utf-8")


def exact_baseline_beat(M: int, d: int) -> dict:
    """Return exact integer comparison of M^(1/d) against BASELINE_NUM/10^16."""
    lhs = int(M) * (10 ** (16 * int(d)))
    rhs = int(BASELINE_NUM) ** int(d)
    delta = lhs - rhs
    return {
        "baseline": {"numerator": BASELINE_NUM, "denominator": BASELINE_DEN, "decimal": BASELINE_STR},
        "d": int(d),
        "M": int(M),
        "inequality": "M * 10^(16*d) > 32588407547461085^d",
        "lhs_integer": str(lhs),
        "rhs_integer": str(rhs),
        "delta_lhs_minus_rhs": str(delta),
        "beats_baseline": bool(delta > 0),
        "equal_to_baseline": bool(delta == 0),
    }


def iroot(n: int, k: int) -> int:
    """Exact integer floor of n^(1/k), n>=0, k>=1."""
    if n < 0:
        raise ValueError("negative")
    if n < 2 or k == 1:
        return n
    lo = 1 << ((n.bit_length() - 1) // k)
    hi = 1 << ((n.bit_length() + k - 1) // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def _fmt_scaled(v: int, digits: int) -> str:
    s = str(v).rjust(digits + 1, "0")
    return s[:-digits] + "." + s[-digits:]


def root_decimal_interval(M: int, d: int, digits: int = 30) -> dict:
    """Exact rational enclosure of M^(1/d) at `digits` decimal places."""
    if M < 0 or d < 1:
        raise ValueError("bad root arguments")
    scale = 10 ** digits
    n = int(M) * (scale ** int(d))
    lo = iroot(n, int(d))
    exact = lo ** int(d) == n
    hi = lo if exact else lo + 1
    return {
        "digits": digits,
        "lower": _fmt_scaled(lo, digits),
        "upper": _fmt_scaled(hi, digits),
        "exact_decimal": bool(exact),
        "enclosure_closed_lower_open_upper": True,
        "note": "lower <= M^(1/d) <= upper (upper strict unless exact_decimal)",
    }


def baseline_root_decimal(digits: int = 30) -> str:
    """Decimal display of the baseline 32588407547461085/10^16 to `digits` places."""
    getcontext().prec = digits + 10
    val = Decimal(BASELINE_NUM) / Decimal(BASELINE_DEN)
    q = Decimal(1).scaleb(-digits)
    return str(val.quantize(q))


# ===========================================================================
# 1. DISCRETE Z_7^d
# ===========================================================================

_AMBIENT_MASK_CACHE = {}


def _ambient_masks_for_d(d: int, cache_max_d: int = 9):
    """Return (allmask, [(step, mask0, mask_low, mask_high), ...]) for ambient Z_7^d.

    Bit index of a cell x is sum_i x_i * 7^i.  mask0 = cells with digit_i == 0,
    mask_low = cells with digit_i in 0..5, mask_high = cells with digit_i == 6.
    Masks for d <= cache_max_d are cached across calls (d=9 costs ~140 MB).
    """
    if d in _AMBIENT_MASK_CACHE:
        return _AMBIENT_MASK_CACHE[d]
    size = 7 ** d
    one_big = (1 << size) - 1
    allmask = one_big
    rows = []
    for i in range(d):
        step = 7 ** i
        period = 7 * step
        geom = one_big // ((1 << period) - 1)  # 1 + 2^period + 2^(2 period) + ...
        mask0 = ((1 << step) - 1) * geom
        mask_low = ((1 << (6 * step)) - 1) * geom
        mask_high = allmask ^ mask_low
        rows.append((step, mask0, mask_low, mask_high))
    out = (allmask, rows)
    if d <= cache_max_d:
        _AMBIENT_MASK_CACHE[d] = out
    return out


def _ambient_coordinate_masks(d: int):
    """Yield (step, mask0, mask_low, mask_high) for ambient Z_7^d big-int bitsets."""
    allmask, rows = _ambient_masks_for_d(d)
    for row in rows:
        yield row


def _encode_point(p, d: int) -> int:
    idx = 0
    mul = 1
    for i in range(d):
        idx += p[i] * mul
        mul *= 7
    return idx


def method_a_offsetbox_bigint(coords, d: int) -> dict:
    """Method A (exact): big-integer offset-box marking on the codeword-center bitset.

    Let S be the ambient bitset of codeword centers and B = {-1,0,+1}^d.
    Compute A = union over delta in B minus {0} of (S + delta), with cyclic coordinate shifts
    by maintaining (zero-offset set Z=S, nonzero-offset set A) coordinate by
    coordinate:
        A <- A | sh+(A) | sh-(A) | sh+(S) | sh-(S)
    Then a conflict pair exists iff A & S is nonempty (a center reachable from a
    different center by a nonzero offset in B).  The number of set bits of A & S
    is the number of centers whose closed box contains at least one other center.
    """
    M = len(coords)
    size = 7 ** d
    t0 = time.perf_counter()
    S = 0
    for p in coords:
        S |= 1 << _encode_point(p, d)
    distinct_bits = S.bit_count()
    A = 0
    allmask, rows = _ambient_masks_for_d(d)
    for step, mask0, mask_low, mask_high in rows:
        mask_not0 = allmask ^ mask0

        def plus(X):
            return ((X & mask_low) << step) | ((X & mask_high) >> (6 * step))

        def minus(X):
            return ((X & mask_not0) >> step) | ((X & mask0) << (6 * step))

        A = A | plus(A) | minus(A) | plus(S) | minus(S)
    conflicts_mask = A & S
    n_conflict_centers = conflicts_mask.bit_count()
    elapsed = time.perf_counter() - t0
    return {
        "method": "bigint_offsetbox_marking_ambient",
        "ambient_bits": size,
        "popcount_S": distinct_bits,
        "expected_popcount_S": M,
        "distinct_ok": bool(distinct_bits == M),
        "conflict_center_bits": n_conflict_centers,
        "zero_conflict": bool(distinct_bits == M and conflicts_mask == 0),
        "seconds": round(elapsed, 6),
    }


def method_a_offsetbox_set(coords, d: int) -> dict:
    """Method A fallback for d>10: exact set-based offset-box marking (same recurrence)."""
    M = len(coords)
    t0 = time.perf_counter()
    S = set(map(tuple, coords))
    distinct_ok = len(S) == M
    A = set()

    def shifted(X, i, delta):
        out = set()
        for p in X:
            q = list(p)
            q[i] = (q[i] + delta) % 7
            out.add(tuple(q))
        return out

    for i in range(d):
        A = A | shifted(A, i, 1) | shifted(A, i, -1) | shifted(S, i, 1) | shifted(S, i, -1)
    conflicts = A & S
    elapsed = time.perf_counter() - t0
    return {
        "method": "set_offsetbox_marking_fallback",
        "ambient_bits": None,
        "popcount_S": len(S),
        "expected_popcount_S": M,
        "distinct_ok": bool(distinct_ok),
        "conflict_center_count": len(conflicts),
        "zero_conflict": bool(distinct_ok and not conflicts),
        "seconds": round(elapsed, 6),
    }


def method_b_bitset_pairwise(coords, d: int) -> dict:
    """Method B (exact): all-pairs cyclic Chebyshev check via point-index bitsets.

    For each coordinate i and value v, B[i][v] is a bitset over point indices whose
    coordinate i equals v.  For a point p, the set of points with cyclic Chebyshev
    distance <= t from p is  AND_i (OR_{delta=-t..t} B[i][(p_i+delta) mod 7]).
    Summing its popcount minus self over all p gives 2 * (#pairs at distance <= t).
    The distance histogram follows by differencing cumulative counts (max cyclic
    distance on C7 is 3).  Conflict pairs are exactly those at distance <= 1.
    """
    M = len(coords)
    t0 = time.perf_counter()
    B = [[0] * 7 for _ in range(d)]
    for j, p in enumerate(coords):
        bit = 1 << j
        for i in range(d):
            B[i][p[i]] |= bit
    allmask = (1 << M) - 1
    cum = {}
    conflict_examples = []
    conflict_pairs_total = 0
    for t in range(4):
        # precompute N[i][v] = bitset of points whose coordinate i is within t of v
        N = [[0] * 7 for _ in range(d)]
        for i in range(d):
            row = B[i]
            for v in range(7):
                m = 0
                for delta in range(-t, t + 1):
                    m |= row[(v + delta) % 7]
                N[i][v] = m
        total = 0
        for j, p in enumerate(coords):
            cand = allmask
            for i in range(d):
                cand &= N[i][p[i]]
                if not cand:
                    break
            n = cand.bit_count() - 1  # exclude self
            total += n
            if t == 1 and n > 0:
                others = cand & ~(1 << j)
                if others:
                    k = (others & -others).bit_length() - 1
                    if len(conflict_examples) < 5 and k > j:
                        conflict_examples.append([j, k])
        cum[t] = total // 2
    pairs_at_distance = {}
    prev = 0
    for t in range(4):
        pairs_at_distance[str(t)] = cum[t] - prev
        prev = cum[t]
    conflict_pairs_total = cum[1]
    total_pairs = M * (M - 1) // 2
    min_distance = None
    for t in range(4):
        if pairs_at_distance[str(t)] > 0:
            min_distance = t
            break
    elapsed = time.perf_counter() - t0
    return {
        "method": "point_index_bitset_pairwise_cyclic_chebyshev",
        "pairs_total": total_pairs,
        "pairs_at_distance": pairs_at_distance,
        "cumulative_pairs_le": {str(t): cum[t] for t in range(4)},
        "conflict_pairs_distance_le_1": conflict_pairs_total,
        "min_cyclic_chebyshev_distance": min_distance,
        "conflict_examples_indices": conflict_examples,
        "zero_conflict": bool(conflict_pairs_total == 0),
        "seconds": round(elapsed, 6),
    }


def direct_pairwise_summary(coords, d: int) -> dict:
    """Literal O(M^2 d) pairwise cyclic-distance loop (used only for tiny selftests)."""
    M = len(coords)
    counts = {str(t): 0 for t in range(4)}
    examples = []
    for a in range(M):
        pa = coords[a]
        for b in range(a + 1, M):
            pb = coords[b]
            mx = 0
            for i in range(d):
                delta = abs(pa[i] - pb[i])
                cyc = min(delta, 7 - delta)
                if cyc > mx:
                    mx = cyc
            counts[str(mx)] += 1
            if mx <= 1 and len(examples) < 5:
                examples.append([a, b])
    return {"pairs_at_distance": counts, "conflict_examples_indices": examples,
            "min_distance": next((int(k) for k in "0123" if counts[k] > 0), None)}


def _error(errors, code, message, **ctx):
    item = {"code": code, "message": message}
    item.update(ctx)
    errors.append(item)


def verify_discrete(payload, *, label: str | None = None, source_name: str | None = None) -> dict:
    """Full exact verification of a materialised discrete_z7 witness payload."""
    wall0 = time.perf_counter()
    errors: list[dict] = []
    result: dict = {
        "label": label,
        "source_name": source_name,
        "witness_id": None,
        "kind": None,
        "d": None,
        "claimed_M": None,
        "len_points": None,
        "M": None,
        "valid": False,
        "errors": errors,
    }
    if not isinstance(payload, dict):
        _error(errors, "payload_not_object", "top-level JSON value is not an object")
        result["timing_seconds"] = round(time.perf_counter() - wall0, 6)
        return result

    wid = payload.get("witness_id")
    kind = payload.get("kind")
    d_raw = payload.get("d")
    claimed_M = payload.get("claimed_M")
    points = payload.get("points")
    result["witness_id"] = wid
    result["kind"] = kind
    result["d"] = d_raw
    result["claimed_M"] = claimed_M
    if isinstance(points, list):
        result["len_points"] = len(points)

    if not isinstance(wid, str) or not wid:
        _error(errors, "missing_or_invalid_witness_id", "witness_id must be a nonempty string")
    if kind != "discrete_z7":
        _error(errors, "wrong_kind", f"expected kind 'discrete_z7', got {kind!r}")
    d = d_raw
    d_ok = isinstance(d, int) and not isinstance(d, bool) and 1 <= d <= 16
    if not d_ok:
        _error(errors, "d_out_of_range", f"d must be an integer in 1..16, got {d_raw!r}")
        d = None
    M_ok = isinstance(claimed_M, int) and not isinstance(claimed_M, bool) and claimed_M >= 0
    if not M_ok:
        _error(errors, "invalid_claimed_M", f"claimed_M must be a nonnegative integer, got {claimed_M!r}")
    if not isinstance(points, list):
        _error(errors, "points_not_list", "points must be a JSON list")
        points = None

    coords = None
    if points is not None and d is not None:
        bad_len = []
        bad_type = []
        bad_range = []
        parsed = []
        for idx, p in enumerate(points):
            if not isinstance(p, list):
                _error(errors, "point_not_list", f"point {idx} is not a list", index=idx)
                bad_type.append(idx)
                continue
            if len(p) != d:
                bad_len.append({"index": idx, "length": len(p)})
                continue
            ok = True
            for c, x in enumerate(p):
                if not isinstance(x, int) or isinstance(x, bool):
                    bad_type.append({"index": idx, "coord": c, "value_repr": repr(x)})
                    ok = False
                elif not (0 <= x <= 6):
                    bad_range.append({"index": idx, "coord": c, "value": x})
                    ok = False
            if ok:
                parsed.append(list(p))
        if bad_len:
            _error(errors, "point_wrong_length", f"{len(bad_len)} point(s) have length != d", examples=bad_len[:5])
        if bad_type:
            _error(errors, "coordinate_not_integer", f"{len(bad_type)} coordinate(s) are not integers", examples=bad_type[:5])
        if bad_range:
            _error(errors, "coordinate_out_of_range", f"{len(bad_range)} coordinate(s) outside 0..6", examples=bad_range[:5])
        if not bad_len and not bad_type and not bad_range and len(parsed) == len(points):
            coords = parsed
        else:
            result["schema_ok_for_coordinate_checks"] = False
    else:
        result["schema_ok_for_coordinate_checks"] = False

    if points is not None and M_ok and len(points) != claimed_M:
        _error(errors, "claimed_M_mismatch",
               f"claimed_M={claimed_M} != len(points)={len(points)}",
               claimed_M=claimed_M, len_points=len(points))

    if coords is not None:
        result["schema_ok_for_coordinate_checks"] = True
        M = len(coords)
        result["M"] = M
        distinct = len(set(map(tuple, coords))) == M
        result["distinct"] = distinct
        if not distinct:
            seen = {}
            dups = []
            for idx, p in enumerate(coords):
                t = tuple(p)
                if t in seen:
                    if len(dups) < 5:
                        dups.append({"first_index": seen[t], "duplicate_index": idx, "point": list(t)})
                else:
                    seen[t] = idx
            _error(errors, "duplicate_point", f"{M - len(seen)} duplicate point occurrence(s)", examples=dups)

        tA0 = time.perf_counter()
        A = method_a_offsetbox_bigint(coords, d) if 7 ** d <= 300_000_000 else method_a_offsetbox_set(coords, d)
        result["checks"] = {"method_a": A}
        B = method_b_bitset_pairwise(coords, d)
        result["checks"]["method_b"] = B
        result["timings_seconds"] = {
            "method_a": round(time.perf_counter() - tA0, 6),
            "method_b": B["seconds"],
        }
        if not A["zero_conflict"]:
            _error(errors, "conflict_method_a",
                   "method A (offset-box marking) found a center whose closed box contains another center"
                   if A.get("conflict_center_bits", A.get("conflict_center_count", 0)) > 0
                   else "method A distinctness check failed")
        if not B["zero_conflict"]:
            _error(errors, "conflict_method_b",
                   f"method B found {B['conflict_pairs_distance_le_1']} conflicting pair(s) at cyclic Chebyshev distance <= 1",
                   examples=B["conflict_examples_indices"],
                   pairs_at_distance=B["pairs_at_distance"])
        if A["zero_conflict"] != B["zero_conflict"]:
            _error(errors, "method_disagreement", "method A and method B disagree on zero-conflict status")
        result["checks"]["methods_agree"] = bool(A["zero_conflict"] == B["zero_conflict"])
        result["min_cyclic_chebyshev_distance"] = B["min_cyclic_chebyshev_distance"]
        result["pairs_at_distance"] = B["pairs_at_distance"]
        result["baseline_comparison"] = exact_baseline_beat(M, d)
        result["beats_baseline"] = result["baseline_comparison"]["beats_baseline"]
        result["root_interval"] = root_decimal_interval(M, d, 30)
        result["valid"] = len(errors) == 0 and bool(A["zero_conflict"]) and bool(B["zero_conflict"]) and distinct
    else:
        result["valid"] = False
    result["errors_count"] = len(errors)
    result["timing_seconds"] = round(time.perf_counter() - wall0, 6)
    return result


# ===========================================================================
# 2. CONTINUOUS TORUS
# ===========================================================================

def parse_rational_string(s) -> tuple[Fraction | None, str | None]:
    """Strictly parse 'p' or 'p/q' string into Fraction. Reject non-strings/floats."""
    if not isinstance(s, str):
        return None, "torus_coordinate_not_string"
    if not RAT_RE.match(s):
        return None, "torus_bad_rational_string"
    try:
        f = Fraction(s)
    except (ValueError, ZeroDivisionError, ArithmeticError):
        return None, "torus_bad_rational_string"
    return f, None


def cyc_linf_torus(pa, pb) -> Fraction:
    mx = Fraction(0)
    for a, b in zip(pa, pb):
        delta = abs(a - b)
        if delta > TORUS_HALF:
            delta = TORUS_HALF
        d = delta if delta <= TORUS_HALF - delta else TORUS_HALF - delta
        if d > mx:
            mx = d
    return mx


def verify_torus(payload, *, label: str | None = None, source_name: str | None = None) -> dict:
    """Exact Fraction-only verification of a continuous_torus witness."""
    wall0 = time.perf_counter()
    errors: list[dict] = []
    result: dict = {
        "label": label,
        "source_name": source_name,
        "witness_id": None,
        "kind": None,
        "d": None,
        "claimed_M": None,
        "len_points": None,
        "M": None,
        "valid": False,
        "errors": errors,
    }
    if not isinstance(payload, dict):
        _error(errors, "payload_not_object", "top-level JSON value is not an object")
        result["timing_seconds"] = round(time.perf_counter() - wall0, 6)
        return result

    wid = payload.get("witness_id")
    kind = payload.get("kind")
    d_raw = payload.get("d")
    claimed_M = payload.get("claimed_M")
    points = payload.get("points")
    result["witness_id"] = wid
    result["kind"] = kind
    result["d"] = d_raw
    result["claimed_M"] = claimed_M
    if isinstance(points, list):
        result["len_points"] = len(points)

    if not isinstance(wid, str) or not wid:
        _error(errors, "missing_or_invalid_witness_id", "witness_id must be a nonempty string")
    if kind != "continuous_torus":
        _error(errors, "wrong_kind", f"expected kind 'continuous_torus', got {kind!r}")
    d = d_raw
    d_ok = isinstance(d, int) and not isinstance(d, bool) and 1 <= d <= 16
    if not d_ok:
        _error(errors, "d_out_of_range", f"d must be an integer in 1..16, got {d_raw!r}")
        d = None
    M_ok = isinstance(claimed_M, int) and not isinstance(claimed_M, bool) and claimed_M >= 0
    if not M_ok:
        _error(errors, "invalid_claimed_M", f"claimed_M must be a nonnegative integer, got {claimed_M!r}")
    if not isinstance(points, list):
        _error(errors, "points_not_list", "points must be a JSON list")
        points = None

    coords = None
    if points is not None and d is not None:
        bad_len = []
        bad_type = []
        bad_range = []
        bad_rat = []
        parsed = []
        for idx, p in enumerate(points):
            if not isinstance(p, list):
                _error(errors, "point_not_list", f"point {idx} is not a list", index=idx)
                bad_type.append(idx)
                continue
            if len(p) != d:
                bad_len.append({"index": idx, "length": len(p)})
                continue
            vals = []
            ok = True
            for c, raw in enumerate(p):
                f, code = parse_rational_string(raw)
                if code is not None:
                    bad_type.append({"index": idx, "coord": c, "value_repr": repr(raw), "code": code})
                    ok = False
                    continue
                if not (Fraction(0) <= f < TORUS_HALF):
                    bad_range.append({"index": idx, "coord": c, "value": str(raw)})
                    ok = False
                    continue
                vals.append(f)
            if ok:
                parsed.append(vals)
        if bad_len:
            _error(errors, "point_wrong_length", f"{len(bad_len)} point(s) have length != d", examples=bad_len[:5])
        if bad_type:
            codes = sorted({b["code"] for b in bad_type})
            code = "torus_coordinate_not_string" if "torus_coordinate_not_string" in codes else "torus_bad_rational_string"
            _error(errors, code,
                   f"{len(bad_type)} coordinate(s) failed strict 'p'/'p/q' string parsing (floats/JSON numbers rejected)",
                   examples=bad_type[:5])
        if bad_range:
            _error(errors, "torus_coordinate_out_of_range",
                   f"{len(bad_range)} coordinate(s) outside 0 <= x < 7/2", examples=bad_range[:5])
        if not bad_len and not bad_type and not bad_range and len(parsed) == len(points):
            coords = parsed
        else:
            result["schema_ok_for_coordinate_checks"] = False
    else:
        result["schema_ok_for_coordinate_checks"] = False

    if points is not None and M_ok and len(points) != claimed_M:
        _error(errors, "claimed_M_mismatch",
               f"claimed_M={claimed_M} != len(points)={len(points)}",
               claimed_M=claimed_M, len_points=len(points))

    if coords is not None:
        result["schema_ok_for_coordinate_checks"] = True
        M = len(coords)
        result["M"] = M
        distinct = len({tuple(p) for p in coords}) == M
        result["distinct"] = distinct
        if not distinct:
            seen = {}
            dups = []
            for idx, p in enumerate(coords):
                t = tuple(p)
                if t in seen:
                    if len(dups) < 5:
                        dups.append({"first_index": seen[t], "duplicate_index": idx,
                                     "point": [str(x) for x in t]})
                else:
                    seen[t] = idx
            _error(errors, "torus_duplicate_point", f"{M - len(seen)} duplicate point occurrence(s)", examples=dups)
        t0 = time.perf_counter()
        min_linf = None
        conflict_pairs = []
        n_conflict_pairs = 0
        lt1 = eq1 = gt1 = 0
        for a in range(M):
            pa = coords[a]
            for b in range(a + 1, M):
                pb = coords[b]
                val = cyc_linf_torus(pa, pb)
                if min_linf is None or val < min_linf:
                    min_linf = val
                if val < 1:
                    n_conflict_pairs += 1
                    lt1 += 1
                    if len(conflict_pairs) < 5:
                        conflict_pairs.append({"indices": [a, b], "cyclic_linf": str(val)})
                elif val == 1:
                    eq1 += 1
                else:
                    gt1 += 1
        elapsed = time.perf_counter() - t0
        if n_conflict_pairs:
            _error(errors, "torus_conflict",
                   f"{n_conflict_pairs} pair(s) have exact cyclic L_infinity < 1", examples=conflict_pairs)
        result["checks"] = {
            "method": "exact_fraction_pairwise_cyclic_linf",
            "cyclic_period": "7/2",
            "min_pairwise_cyclic_linf": None if min_linf is None else str(min_linf),
            "min_pairwise_cyclic_linf_float_display_only": None if min_linf is None else float(min_linf),
            "pairs_total": M * (M - 1) // 2,
            "pairs_linf_lt_1": lt1,
            "pairs_linf_eq_1": eq1,
            "pairs_linf_gt_1": gt1,
            "conflict_pairs": conflict_pairs,
            "seconds": round(elapsed, 6),
        }
        result["timings_seconds"] = {"torus_exact_pairwise": round(elapsed, 6)}
        result["baseline_comparison"] = exact_baseline_beat(M, d)
        result["beats_baseline"] = result["baseline_comparison"]["beats_baseline"]
        result["root_interval"] = root_decimal_interval(M, d, 30)
        result["valid"] = len(errors) == 0 and n_conflict_pairs == 0 and distinct
    else:
        result["valid"] = False
    result["errors_count"] = len(errors)
    result["timing_seconds"] = round(time.perf_counter() - wall0, 6)
    return result


# ===========================================================================
# 3. COMPACT GENERATOR
# ===========================================================================

def _is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def _first_key(obj: dict, keys):
    for k in keys:
        if k in obj:
            return obj[k]
    return None


def _resolve_factor_path(path_str: str, base_dir: Path, pod3_root: Path, seeds_root: Path | None = None):
    """Resolve a factor path; require it inside pod3_root/agents or the read-only campaign seeds dir."""
    allowed_roots = [(pod3_root / "agents").resolve()]
    if seeds_root is not None:
        allowed_roots.append(Path(seeds_root).resolve())
    raw = Path(path_str)
    candidates = []
    if raw.is_absolute():
        candidates.append(raw)
    else:
        candidates.append(base_dir / raw)
        candidates.append(pod3_root / raw)
        candidates.append(allowed_roots[0] / raw)
        if seeds_root is not None:
            candidates.append(Path(seeds_root) / raw)
            if raw.parts and raw.parts[0] == "seeds":
                candidates.append(Path(seeds_root) / Path(*raw.parts[1:]))
    for cand in candidates:
        try:
            res = cand.resolve()
        except OSError:
            continue
        if res.exists() and res.is_file():
            allowed = False
            for ar in allowed_roots:
                try:
                    res.relative_to(ar)
                    allowed = True
                    break
                except ValueError:
                    pass
            if not allowed:
                return None, f"factor path escapes allowed pod3 agents / seeds roots: {path_str}"
            return res, None
    return None, f"factor file not found (relative to generator dir / pod3 root / agents / seeds): {path_str}"


def _parse_coordinate_txt(text: str):
    pts = []
    for ln, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if not all(INT_RE.match(x) for x in parts):
            raise ValueError(f"non-integer token on line {ln}: {line!r}")
        pts.append([int(x) for x in parts])
    return pts


def verify_compact_generator(payload, *, base_dir: Path, pod3_root: Path,
                             seeds_root: Path | None = None,
                             label: str | None = None, source_name: str | None = None,
                             stream_threshold: int = 250_000, _stack=None,
                             _factor_cache=None) -> dict:
    """Verify a compact product generator.

    Supported shape (tolerant key aliases):
      representation == "compact_generator"
      d (or dimension), claimed_M (or M/size/cardinality)
      generator.type (or generator_type/lift_type) in PRODUCT_TYPE_ALLOW
      factors: list of factor descriptors, each with path/file/witness_path OR
               inline kind+points; optional sha256/hash, d, M, witness_id.

    Exact content: every factor is fully verified as a materialised witness (or a
    nested compact generator); sha256 of every referenced factor file is checked;
    total dimension = sum of factor dimensions; total size = product of factor sizes;
    and for a product/concat generator the block lemma proves pairwise independence
    of all product words from pairwise independence of factors (exact, no sampling).
    Optional streaming (when total <= stream_threshold) materialises the full
    product in a fixed lexicographic order and hashes/counts it, without storing it.
    """
    wall0 = time.perf_counter()
    errors: list[dict] = []
    result: dict = {
        "label": label, "source_name": source_name,
        "witness_id": None, "kind": None, "representation": None,
        "d": None, "claimed_M": None, "valid": False, "errors": errors,
    }
    if _stack is None:
        _stack = set()
    if _factor_cache is None:
        _factor_cache = {}
    if seeds_root is None:
        seeds_root = SEEDS_ROOT_DEFAULT
    if not isinstance(payload, dict):
        _error(errors, "payload_not_object", "top-level JSON value is not an object")
        result["timing_seconds"] = round(time.perf_counter() - wall0, 6)
        return result

    wid = payload.get("witness_id") or payload.get("generator_id") or payload.get("id")
    result["witness_id"] = wid
    result["kind"] = payload.get("kind")
    result["representation"] = payload.get("representation")
    if not isinstance(wid, str) or not wid:
        _error(errors, "missing_or_invalid_witness_id", "witness_id must be a nonempty string")
    if payload.get("representation") != "compact_generator":
        _error(errors, "not_compact_generator", "representation must be 'compact_generator'")
    gen = payload.get("generator") if isinstance(payload.get("generator"), dict) else {}
    d_decl = _first_key(payload, ("d", "dimension", "total_d"))
    M_decl = _first_key(payload, ("claimed_M", "M", "size", "cardinality", "total_M"))
    d_ok = _is_int(d_decl) and 1 <= d_decl
    M_ok = _is_int(M_decl) and M_decl >= 0
    if not d_ok:
        _error(errors, "d_out_of_range", f"d must be a positive integer, got {d_decl!r}")
    if not M_ok:
        _error(errors, "invalid_claimed_M", f"claimed_M must be a nonnegative integer, got {M_decl!r}")
    result["d"] = d_decl
    result["claimed_M"] = M_decl
    result["schema_d_1_16"] = bool(_is_int(d_decl) and 1 <= d_decl <= 16)

    gtype = _first_key(payload, ("generator_type", "lift_type", "product_type"))
    if gtype is None:
        gtype = _first_key(gen, ("type", "kind", "generator_type"))
    gtype_norm = str(gtype).strip().lower() if gtype is not None else ""
    if not gtype_norm:
        # w18-style: product/concatenation expansion described by an 'expansion' object
        for exp_cand in (payload.get("expansion"), gen.get("expansion")):
            if isinstance(exp_cand, dict) and (
                    "point_formula" in exp_cand or "index_formula" in exp_cand or "total_count" in exp_cand):
                gtype_norm = "lexicographic_cartesian_concatenation"
                result["generator_type_inferred_from"] = "expansion"
                break
    result["generator_type"] = gtype_norm

    factors_raw = None
    for container in (payload, gen):
        if factors_raw is None:
            key = next((k for k in ("factors", "factor_witnesses", "factor_payloads") if isinstance(container.get(k), list)), None)
            if key is not None:
                factors_raw = container[key]
    if factors_raw is None:
        lift = payload.get("lift")
        if isinstance(lift, dict) and isinstance(lift.get("factors"), list):
            factors_raw = lift["factors"]
    if not isinstance(factors_raw, list) or len(factors_raw) == 0:
        _error(errors, "missing_factors", "no nonempty factors list found")
        result["timing_seconds"] = round(time.perf_counter() - wall0, 6)
        return result

    factors_out = []
    total_d = 0
    total_M = 1
    all_factors_valid = True
    factor_point_lists = []
    for fi, fac in enumerate(factors_raw):
        fout = {"index": fi}
        factors_out.append(fout)
        if isinstance(fac, str):
            fac = {"path": fac}
        if not isinstance(fac, dict):
            _error(errors, "bad_factor_descriptor", f"factor {fi} is not an object or path string")
            all_factors_valid = False
            continue
        # locate factor payload
        fpayload = None
        res = None
        fpath = _first_key(fac, ("path", "file", "witness_path", "witness_file", "seed_file"))
        if fpath is None and isinstance(fac.get("points"), list):
            fpayload = fac
            fout["source"] = "inline"
        elif isinstance(fpath, str):
            res, perr = _resolve_factor_path(fpath, base_dir, pod3_root, seeds_root)
            if perr is not None:
                _error(errors, "factor_path_error", perr, factor_index=fi)
                all_factors_valid = False
                fout["error"] = perr
                continue
            fout["path"] = str(res)
            fout["path_declared"] = fpath
            try:
                fbytes = res.read_bytes()
            except OSError as exc:
                _error(errors, "factor_read_error", f"cannot read factor {fi}: {exc}")
                all_factors_valid = False
                continue
            actual_sha = sha256_bytes(fbytes)
            fout["sha256"] = actual_sha
            fout["bytes"] = len(fbytes)
            expected_sha = _first_key(fac, ("sha256", "hash", "file_sha256", "witness_sha256", "seed_sha256"))
            if isinstance(expected_sha, str):
                exp = expected_sha.lower()
                if exp.startswith("sha256:"):
                    exp = exp[len("sha256:"):]
                fout["sha256_declared"] = expected_sha
                if exp != actual_sha:
                    _error(errors, "factor_sha256_mismatch",
                           f"factor {fi} sha256 mismatch", factor_index=fi,
                           declared=expected_sha, actual=actual_sha)
                    all_factors_valid = False
                else:
                    fout["sha256_ok"] = True
            else:
                fout["sha256_ok"] = None
                _error(errors, "factor_sha256_missing", f"factor {fi} does not declare sha256/hash")
                all_factors_valid = False
            if res.suffix.lower() == ".json":
                try:
                    fpayload = json.loads(fbytes.decode("utf-8"))
                except (UnicodeDecodeError, json.JSONDecodeError) as exc:
                    _error(errors, "factor_json_parse_error", f"factor {fi} JSON parse error: {exc}", factor_index=fi)
                    all_factors_valid = False
                    continue
            else:
                try:
                    pts = _parse_coordinate_txt(fbytes.decode("utf-8"))
                except (UnicodeDecodeError, ValueError) as exc:
                    _error(errors, "factor_txt_parse_error", f"factor {fi} coordinate text parse error: {exc}", factor_index=fi)
                    all_factors_valid = False
                    continue
                inferred_d = len(pts[0]) if pts else (fac.get("d") if _is_int(fac.get("d")) else fac.get("seed_d"))
                fpayload = {
                    "witness_id": str(fac.get("witness_id") or res.stem),
                    "kind": "discrete_z7",
                    "d": inferred_d,
                    "claimed_M": len(pts),
                    "points": pts,
                }
        else:
            _error(errors, "bad_factor_descriptor", f"factor {fi} has neither path nor inline points")
            all_factors_valid = False
            continue

        if not isinstance(fpayload, dict):
            _error(errors, "bad_factor_payload", f"factor {fi} payload is not an object")
            all_factors_valid = False
            continue

        cache_key = None
        if res is not None and "actual_sha" in locals():
            cache_key = (str(res), actual_sha)
        fres = _factor_cache.get(cache_key) if cache_key is not None else None
        if fres is not None:
            fout["verification_cached"] = True
            fkind = ("compact_generator" if fpayload.get("representation") == "compact_generator"
                     else fpayload.get("kind"))
        else:
            if fpayload.get("representation") == "compact_generator":
                fp_res_abs = None
                if fpath is not None:
                    res2, _ = _resolve_factor_path(fpath, base_dir, pod3_root, seeds_root)
                    fp_res_abs = str(res2) if res2 else None
                if fp_res_abs is not None and fp_res_abs in _stack:
                    _error(errors, "generator_cycle", f"factor {fi} references generator already in stack")
                    all_factors_valid = False
                    continue
                if fp_res_abs is not None:
                    _stack.add(fp_res_abs)
                fres = verify_compact_generator(
                    fpayload, base_dir=(res2.parent if fpath is not None and res2 is not None else base_dir),
                    pod3_root=pod3_root, seeds_root=seeds_root, label=f"factor[{fi}]", _stack=_stack,
                    stream_threshold=stream_threshold, _factor_cache=_factor_cache)
                if fp_res_abs is not None:
                    _stack.discard(fp_res_abs)
                fkind = "compact_generator"
            else:
                fkind = fpayload.get("kind")
                if fkind == "continuous_torus":
                    fres = verify_torus(fpayload, label=f"factor[{fi}]")
                else:
                    # treat anything else with a points list as discrete (schema will flag wrong kind)
                    fres = verify_discrete(fpayload, label=f"factor[{fi}]")
            if cache_key is not None and isinstance(fres, dict):
                _factor_cache[cache_key] = fres
        fout["verification"] = fres
        if not fres.get("valid"):
            all_factors_valid = False
            _error(errors, "factor_invalid", f"factor {fi} failed verification", factor_index=fi,
                   factor_errors=[e.get("code") for e in fres.get("errors", [])])
            continue
        fd = fres.get("d")
        fM = fres.get("M")
        # declared per-factor consistency
        fd_decl = _first_key(fac, ("d", "dimension", "seed_d"))
        fM_decl = _first_key(fac, ("M", "claimed_M", "size", "cardinality", "seed_M"))
        if _is_int(fd_decl) and fd_decl != fd:
            _error(errors, "factor_d_metadata_mismatch",
                   f"factor {fi} declared d={fd_decl} but certificate has d={fd}", factor_index=fi)
            all_factors_valid = False
        if _is_int(fM_decl) and fM_decl != fM:
            _error(errors, "factor_M_metadata_mismatch",
                   f"factor {fi} declared M={fM_decl} but certificate has M={fM}", factor_index=fi)
            all_factors_valid = False
        fid_decl = fac.get("witness_id")
        if isinstance(fid_decl, str) and isinstance(fres.get("witness_id"), str) and fid_decl != fres.get("witness_id"):
            _error(errors, "factor_witness_id_mismatch",
                   f"factor {fi} declared witness_id={fid_decl!r} but payload has {fres.get('witness_id')!r}",
                   factor_index=fi)
            all_factors_valid = False
        fout["d"] = fd
        fout["M"] = fM
        total_d += int(fd)
        total_M *= int(fM)
        # gather point list for optional streaming (only discrete_z7 factors)
        if fkind == "compact_generator":
            factor_point_lists.append(None)
        else:
            if fkind == "continuous_torus":
                pts = [[str(x) for x in row] for row in [[Fraction(s) for s in p] for p in fpayload.get("points", [])]]
            else:
                pts = fpayload.get("points")
            factor_point_lists.append(pts)

    result["factors"] = factors_out
    result["factor_count"] = len(factors_raw)
    result["computed_d"] = total_d
    result["computed_M"] = total_M
    if d_ok and total_d != d_decl:
        _error(errors, "generator_total_d_mismatch", f"sum of factor d = {total_d} != declared d = {d_decl}",
               computed_d=total_d, declared_d=d_decl)
    if M_ok and total_M != M_decl:
        _error(errors, "generator_total_M_mismatch", f"product of factor M = {total_M} != declared claimed_M = {M_decl}",
               computed_M=total_M, declared_M=M_decl)

    product_like = False
    if gtype_norm:
        if any(tok in gtype_norm for tok in BAD_TYPE_TOKENS):
            product_like = False
        elif gtype_norm in PRODUCT_TYPE_ALLOW or ("product" in gtype_norm and "twist" not in gtype_norm):
            product_like = True
    result["product_like"] = product_like
    if not product_like:
        _error(errors, "unsupported_generator_type",
               f"generator type {gtype_norm!r} is not a block-lemma product/concat type; "
               "independence of the expansion is NOT certified by this verifier")
    independence_verified = bool(product_like and all_factors_valid)
    result["block_lemma"] = {
        "independence_proven": independence_verified,
        "statement": "If every factor witness is pairwise zero-conflict and distinct, then every two distinct "
                     "product words (concatenations in fixed factor order) differ in at least one factor, and "
                     "their coordinates in that factor differ by cyclic Chebyshev distance >= 2; the maximum "
                     "cyclic Chebyshev distance across the concatenation is >= 2.",
        "exact": True,
    }

    # optional full stream (deterministic order, hash + count)
    stream_info = {"streamed": False, "reason": None}
    can_stream = product_like and all_factors_valid and all(pl is not None for pl in factor_point_lists)
    if not can_stream:
        stream_info["reason"] = "not a fully discrete product or factors not all valid"
    elif total_M > stream_threshold:
        stream_info["reason"] = (f"total points {total_M} above streaming_threshold {stream_threshold}; "
                                 "block lemma remains an exact independence certificate")
    else:
        t0 = time.perf_counter()
        h = hashlib.sha256()
        count = 0
        for word in itertools.product(*[range(len(pl)) for pl in factor_point_lists]):
            row = []
            for fi2, idx2 in enumerate(word):
                row.extend(factor_point_lists[fi2][idx2])
            h.update((" ".join(str(x) for x in row) + "\n").encode("utf-8"))
            count += 1
        elapsed = time.perf_counter() - t0
        stream_info = {
            "streamed": True,
            "stream_count": count,
            "declared_count": total_M,
            "count_matches": bool(count == total_M),
            "stream_sha256": h.hexdigest(),
            "encoding": "one product word per line; coordinates space-separated; factor order = factors list order; "
                        "mixed-radix lexicographic order over factor point indices",
            "stream_seconds": round(elapsed, 6),
        }
        if count != total_M:
            _error(errors, "stream_count_mismatch", f"stream count {count} != total_M {total_M}")
    result["stream"] = stream_info

    result["M"] = total_M
    result["d"] = total_d
    result["baseline_comparison"] = exact_baseline_beat(total_M, total_d) if total_d >= 1 else None
    result["beats_baseline"] = bool(total_M and total_d >= 1 and
                                    total_M * 10 ** (16 * total_d) > BASELINE_NUM ** total_d)
    result["root_interval"] = root_decimal_interval(total_M, total_d, 30) if total_d >= 1 else None
    result["valid"] = bool(all_factors_valid and product_like and not errors
                           and total_d == d_decl and total_M == M_decl)
    result["errors_count"] = len(errors)
    result["timing_seconds"] = round(time.perf_counter() - wall0, 6)
    return result


# ===========================================================================
# dispatch / seeds / scanning
# ===========================================================================

def verify_witness_payload(payload, *, base_dir: Path | None = None, pod3_root: Path | None = None,
                           seeds_root: Path | None = None, factor_cache=None,
                           label: str | None = None, source_name: str | None = None,
                           stream_threshold: int = 250_000) -> dict:
    if not isinstance(payload, dict):
        return {"label": label, "source_name": source_name, "valid": False,
                "errors": [{"code": "payload_not_object", "message": "top-level value is not an object"}]}
    if payload.get("representation") == "compact_generator":
        return verify_compact_generator(
            payload, base_dir=base_dir or HERE, pod3_root=pod3_root or POD3_ROOT_DEFAULT,
            seeds_root=seeds_root, label=label, source_name=source_name,
            stream_threshold=stream_threshold, _factor_cache=factor_cache)
    kind = payload.get("kind")
    if kind == "discrete_z7":
        return verify_discrete(payload, label=label, source_name=source_name)
    if kind == "continuous_torus":
        return verify_torus(payload, label=label, source_name=source_name)
    # tolerate kinds containing torus/discrete
    kstr = str(kind).lower()
    if "torus" in kstr:
        res = verify_torus(payload, label=label, source_name=source_name)
        return res
    if "discrete" in kstr or "z7" in kstr:
        res = verify_discrete(payload, label=label, source_name=source_name)
        res["errors"].insert(0, {"code": "unsupported_kind", "message": f"unrecognized kind {kind!r}; treated as discrete"})
        res["errors_count"] = len(res["errors"])
        res["valid"] = False
        return res
    return {"label": label, "source_name": source_name, "witness_id": payload.get("witness_id"),
            "kind": kind, "valid": False,
            "errors": [{"code": "unsupported_kind", "message": f"unsupported witness kind {kind!r}"}],
            "errors_count": 1}


def load_seed_coordinates(path: Path) -> list[list[int]]:
    text = path.read_text(encoding="utf-8")
    pts = _parse_coordinate_txt(text)
    return pts


def seed_witness_payload(seed_path: Path, d: int, M: int) -> dict:
    pts = load_seed_coordinates(seed_path)
    return {
        "witness_id": f"seed-{seed_path.stem}",
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "seeds", "agent": "campaign-seed", "method": "verified starting record coordinates"},
        "notes": f"Read-only seed {seed_path.name}; expected M={M}.",
    }


def cmd_seeds(seeds_root: Path, out_path: Path) -> dict:
    specs = [("d4_M108.txt", 4, 108), ("d5_M367.txt", 5, 367), ("d6_M1118.txt", 6, 1118),
             ("d7_M3686.txt", 7, 3686), ("d8_M12143.txt", 8, 12143)]
    entries = []
    n_pass = 0
    for fname, d_exp, M_exp in specs:
        p = seeds_root / fname
        t0 = time.perf_counter()
        sha = sha256_file(p)
        payload = seed_witness_payload(p, d_exp, M_exp)
        res = verify_witness_payload(payload, base_dir=HERE, pod3_root=POD3_ROOT_DEFAULT,
                                     label=f"seed:{fname}", source_name=str(p))
        res["seed_file"] = str(p)
        res["seed_sha256"] = sha
        res["expected_d"] = d_exp
        res["expected_M"] = M_exp
        res["M_matches_expected"] = bool(res.get("M") == M_exp)
        res["d_matches_expected"] = bool(res.get("d") == d_exp)
        if res["valid"] and res["M"] == M_exp and res["d"] == d_exp:
            n_pass += 1
        entries.append(res)
    report = {
        "generated_at_utc": utc_now(),
        "agent": AGENT_NAME,
        "pod": POD_NAME,
        "verifier": "pod3_verify.py",
        "verifier_sha256": sha256_file(Path(__file__)),
        "baseline": {"decimal": BASELINE_STR, "exact": f"{BASELINE_NUM}/{BASELINE_DEN}"},
        "convention": "discrete zero-conflict = pairwise cyclic Chebyshev distance >= 2; "
                      "closed radius-1 neighborhoods of codewords may overlap",
        "seeds": entries,
        "summary": {"total": len(entries), "valid": n_pass, "invalid": len(entries) - n_pass},
    }
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def iter_agent_json_files(agents_root: Path):
    files = []
    for p in agents_root.rglob("*.json"):
        if p.is_file():
            files.append(p)
    files.sort(key=lambda p: str(p))
    return files


def cmd_scan(agents_root: Path, pod3_root: Path, out_path: Path, stream_threshold: int = 250_000,
             seeds_root: Path | None = None) -> dict:
    t_all = time.perf_counter()
    records = []
    counts = {"total_json_files": 0, "witnesses_total": 0, "witnesses_valid": 0, "witnesses_invalid": 0,
              "non_witness_json": 0, "json_parse_errors": 0}
    other_counts = {"witnesses_total": 0, "witnesses_valid": 0, "witnesses_invalid": 0}
    self_counts = {"witnesses_total": 0, "witnesses_valid": 0, "witnesses_invalid": 0}
    baseline_beating = []
    parse_errors = []
    self_dir = HERE.resolve()
    result_cache = {}
    for p in iter_agent_json_files(agents_root):
        counts["total_json_files"] += 1
        st = p.stat()
        try:
            raw = p.read_bytes()
            sha = sha256_bytes(raw)
        except OSError as exc:
            rec = {"path": str(p), "relative_path": str(p.relative_to(agents_root)),
                   "read_error": str(exc), "classification": "read_error"}
            records.append(rec)
            continue
        rel = str(p.relative_to(agents_root))
        agent = p.relative_to(agents_root).parts[0] if p.relative_to(agents_root).parts else ""
        is_self = False
        try:
            p.resolve().relative_to(self_dir)
            is_self = True
        except ValueError:
            is_self = False
        rec = {
            "path": str(p), "relative_path": rel, "agent": agent, "self_agent": is_self,
            "size_bytes": st.st_size,
            "mtime_utc": datetime.fromtimestamp(st.st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
            "mtime_ns": st.st_mtime_ns,
            "sha256": sha,
        }
        try:
            payload = json.loads(raw.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            counts["json_parse_errors"] += 1
            rec["classification"] = "json_parse_error"
            rec["parse_error"] = f"{type(exc).__name__}: {exc}"
            parse_errors.append({"path": str(p), "relative_path": rel, "sha256": sha, "error": rec["parse_error"]})
            records.append(rec)
            continue
        looks_witness = isinstance(payload, dict) and (
            payload.get("representation") == "compact_generator"
            or payload.get("kind") in ("discrete_z7", "continuous_torus")
            or ("witness_id" in payload and "claimed_M" in payload and ("points" in payload or "factors" in payload or "generator" in payload))
        )
        if not looks_witness:
            counts["non_witness_json"] += 1
            rec["classification"] = "non_witness_json"
            if isinstance(payload, dict):
                rec["top_level_keys"] = sorted(payload.keys())[:30]
            records.append(rec)
            continue
        cache_key = (str(p.resolve()), sha)
        if cache_key in result_cache:
            res = dict(result_cache[cache_key])
            res["label"] = rel
            res["source_name"] = str(p)
            res["cache_reused"] = True
        else:
            res = verify_witness_payload(
                payload, base_dir=p.parent, pod3_root=pod3_root,
                seeds_root=seeds_root if seeds_root is not None else SEEDS_ROOT_DEFAULT,
                factor_cache=result_cache,
                label=rel, source_name=str(p), stream_threshold=stream_threshold)
            if isinstance(res, dict):
                result_cache[cache_key] = res
        rec["classification"] = "witness_valid" if res.get("valid") else "witness_invalid"
        rec["verification"] = res
        counts["witnesses_total"] += 1
        target = self_counts if is_self else other_counts
        target["witnesses_total"] += 1
        if res.get("valid"):
            counts["witnesses_valid"] += 1
            target["witnesses_valid"] += 1
            if res.get("beats_baseline"):
                baseline_beating.append({
                    "relative_path": rel, "sha256": sha, "witness_id": res.get("witness_id"),
                    "d": res.get("d"), "M": res.get("M"), "representation": payload.get("representation") or "materialised",
                    "root_interval": res.get("root_interval"),
                })
        else:
            counts["witnesses_invalid"] += 1
            target["witnesses_invalid"] += 1
        records.append(rec)
    report = {
        "generated_at_utc": utc_now(),
        "agent": AGENT_NAME,
        "pod": POD_NAME,
        "verifier": "pod3_verify.py",
        "verifier_sha256": sha256_file(Path(__file__)),
        "agents_root": str(agents_root),
        "scan_seconds": round(time.perf_counter() - t_all, 6),
        "baseline": {"decimal": BASELINE_STR, "exact": f"{BASELINE_NUM}/{BASELINE_DEN}"},
        "summary": counts,
        "other_agents_summary": other_counts,
        "self_agent_summary": self_counts,
        "baseline_beating_valid_witnesses": baseline_beating,
        "json_parse_errors": parse_errors,
        "records": records,
    }
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


# ===========================================================================
# selftests
# ===========================================================================

def _discrete_payload(wid, d, points, claimed_M=None, kind="discrete_z7"):
    return {"witness_id": wid, "kind": kind, "d": d,
            "claimed_M": len(points) if claimed_M is None else claimed_M,
            "points": points}


def _torus_payload(wid, d, points, claimed_M=None, kind="continuous_torus"):
    return {"witness_id": wid, "kind": kind, "d": d,
            "claimed_M": len(points) if claimed_M is None else claimed_M,
            "points": points}


def cmd_selftest(seeds_root: Path, out_path: Path | None) -> int:
    cases = []

    def check_valid(name, payload, kind="discrete"):
        t0 = time.perf_counter()
        res = verify_witness_payload(payload, base_dir=HERE, pod3_root=POD3_ROOT_DEFAULT, label=name)
        elapsed = time.perf_counter() - t0
        passed = bool(res.get("valid"))
        cases.append({"name": name, "kind": kind, "expect_valid": True,
                      "actual_valid": bool(res.get("valid")), "passed": passed,
                      "errors": [e.get("code") for e in res.get("errors", [])],
                      "seconds": round(elapsed, 6),
                      "detail": {k: res.get(k) for k in ("d", "M", "min_cyclic_chebyshev_distance",
                                                          "pairs_at_distance", "beats_baseline")}})
        return res

    def check_invalid(name, payload, expected_codes, kind="discrete"):
        t0 = time.perf_counter()
        res = verify_witness_payload(payload, base_dir=HERE, pod3_root=POD3_ROOT_DEFAULT, label=name)
        elapsed = time.perf_counter() - t0
        codes = [e.get("code") for e in res.get("errors", [])]
        ok = (not res.get("valid")) and any(c in codes for c in expected_codes)
        cases.append({"name": name, "kind": kind, "expect_valid": False,
                      "expected_error_codes_any": list(expected_codes),
                      "actual_valid": bool(res.get("valid")), "actual_error_codes": codes,
                      "passed": bool(ok), "seconds": round(elapsed, 6)})
        return res

    # ---- passing discrete fixtures: all 5 seeds ----
    seed_specs = [("d4_M108.txt", 4, 108), ("d5_M367.txt", 5, 367), ("d6_M1118.txt", 6, 1118),
                  ("d7_M3686.txt", 7, 3686), ("d8_M12143.txt", 8, 12143)]
    for fname, d_exp, M_exp in seed_specs:
        payload = seed_witness_payload(seeds_root / fname, d_exp, M_exp)
        res = check_valid(f"seed_{fname}", payload)
        if res.get("M") != M_exp or res.get("d") != d_exp:
            cases[-1]["passed"] = False
            cases[-1]["errors"].append(f"metadata_mismatch:M={res.get('M')},d={res.get('d')}")

    # ---- passing tiny discrete fixtures ----
    check_valid("valid_d1_M3_0_2_4", _discrete_payload("st-d1", 1, [[0], [2], [4]]))
    # boundary: separation exactly 2 is ALLOWED (closed neighborhoods overlap, no conflict)
    res_b2 = check_valid("valid_boundary_distance2_one_coord", _discrete_payload("st-b2", 2, [[0, 0], [2, 0]]))
    if res_b2.get("min_cyclic_chebyshev_distance") != 2:
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("expected min distance 2")
    # explicit tiny cross-check method B histogram vs literal pairwise loop
    coords = [[0, 0], [2, 0], [0, 2], [2, 2], [4, 4]]
    B = method_b_bitset_pairwise(coords, 2)
    D = direct_pairwise_summary(coords, 2)
    ok_hist = (B["pairs_at_distance"] == D["pairs_at_distance"]
               and B["min_cyclic_chebyshev_distance"] == D["min_distance"])
    cases.append({"name": "method_b_vs_literal_pairwise_histogram", "kind": "meta",
                  "expect_valid": True, "actual_valid": bool(ok_hist), "passed": bool(ok_hist),
                  "method_b": B["pairs_at_distance"], "literal": D["pairs_at_distance"]})
    res5 = check_valid("valid_d2_M5_hist_crosscheck", _discrete_payload("st-d2m5", 2, coords))
    if res5.get("pairs_at_distance") != D["pairs_at_distance"]:
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("verify_discrete histogram != literal pairwise histogram")

    # ---- passing torus fixtures ----
    check_valid("valid_torus_d2_M4_integer_strings",
                _torus_payload("st-t1", 2, [["0", "0"], ["1", "0"], ["0", "1"], ["1", "1"]]), kind="torus")
    check_valid("valid_torus_d1_M3_fractional_strings",
                _torus_payload("st-t2", 1, [["0"], ["7/6"], ["7/3"]]), kind="torus")
    grid32 = [["0", "0", "0", "0", "0"]]
    grid32 = [[str(b) for b in bits] for bits in itertools.product((0, 1), repeat=5)]
    check_valid("valid_torus_d5_M32_binary_grid", _torus_payload("st-t3", 5, grid32), kind="torus")

    # ---- invalid discrete witnesses ----
    check_invalid("invalid_duplicate_point",
                  _discrete_payload("st-bad-dup", 2, [[0, 0], [2, 2], [0, 0]]),
                  ["duplicate_point"], kind="discrete")
    # near-conflict: difference 6 == -1 mod 7 in one coordinate only -> cyclic distance 1
    r = check_invalid("invalid_near_conflict_6mod7_one_coord",
                      _discrete_payload("st-bad-near", 3, [[0, 0, 0], [6, 0, 0]]),
                      ["conflict_method_b", "conflict_method_a"], kind="discrete")
    if r["checks"]["method_b"]["pairs_at_distance"]["1"] != 1:
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("expected exactly 1 pair at distance 1")
    # difference 5 == -2 mod 7 is NOT a conflict (distance 2)
    r = check_valid("valid_distance5mod7_not_conflict",
                    _discrete_payload("st-b2b", 2, [[0, 0], [5, 0]]))
    if r.get("min_cyclic_chebyshev_distance") != 2:
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("expected min distance 2")
    # multiple conflicts
    check_invalid("invalid_conflict_triple_diamond",
                  _discrete_payload("st-bad-diamond", 2, [[0, 0], [1, 0], [0, 2]]),
                  ["conflict_method_b", "conflict_method_a"], kind="discrete")
    check_invalid("invalid_coordinate_7_out_of_range",
                  _discrete_payload("st-bad-c7", 2, [[0, 0], [7, 0]]),
                  ["coordinate_out_of_range"], kind="discrete")
    check_invalid("invalid_coordinate_8_out_of_range",
                  _discrete_payload("st-bad-c8", 2, [[0, 0], [8, 0]]),
                  ["coordinate_out_of_range"], kind="discrete")
    check_invalid("invalid_coordinate_negative",
                  _discrete_payload("st-bad-cneg", 2, [[0, 0], [0, -1]]),
                  ["coordinate_out_of_range"], kind="discrete")
    check_invalid("invalid_claimed_M_mismatch",
                  _discrete_payload("st-bad-M", 2, [[0, 0], [2, 0], [4, 0]], claimed_M=4),
                  ["claimed_M_mismatch"], kind="discrete")
    check_invalid("invalid_non_integer_coord_float",
                  _discrete_payload("st-bad-float", 2, [[0, 0], [1.5, 0]]),
                  ["coordinate_not_integer"], kind="discrete")
    check_invalid("invalid_non_integer_coord_string",
                  _discrete_payload("st-bad-str", 2, [[0, 0], ["2", 0]]),
                  ["coordinate_not_integer"], kind="discrete")
    check_invalid("invalid_non_integer_coord_bool",
                  _discrete_payload("st-bad-bool", 2, [[0, 0], [True, 0]]),
                  ["coordinate_not_integer"], kind="discrete")
    check_invalid("invalid_point_wrong_length",
                  _discrete_payload("st-bad-len", 2, [[0, 0], [2]]),
                  ["point_wrong_length"], kind="discrete")
    check_invalid("invalid_wrong_kind",
                  _discrete_payload("st-bad-kind", 2, [[0, 0]], kind="bogus"),
                  ["unsupported_kind"], kind="discrete")
    check_invalid("invalid_d_zero",
                  _discrete_payload("st-bad-d0", 0, [[]]),
                  ["d_out_of_range"], kind="discrete")

    # ---- invalid torus witnesses ----
    check_invalid("invalid_torus_float_coordinate",
                  _torus_payload("st-bad-tfloat", 2, [["0", "0"], [0.5, "1"]]),
                  ["torus_coordinate_not_string"], kind="torus")
    check_invalid("invalid_torus_json_int_coordinate",
                  _torus_payload("st-bad-tint", 2, [["0", "0"], [1, "1"]]),
                  ["torus_coordinate_not_string"], kind="torus")
    check_invalid("invalid_torus_bad_rational_string",
                  _torus_payload("st-bad-tstr", 2, [["0", "0"], ["1.5", "1"]]),
                  ["torus_bad_rational_string"], kind="torus")
    check_invalid("invalid_torus_zero_denominator",
                  _torus_payload("st-bad-tden0", 1, [["0"], ["1/0"]]),
                  ["torus_bad_rational_string"], kind="torus")
    check_invalid("invalid_torus_99_over_100_conflict",
                  _torus_payload("st-bad-t99", 2, [["0", "0"], ["99/100", "99/100"]]),
                  ["torus_conflict"], kind="torus")
    r = check_invalid("invalid_torus_conflict_exact_7_over_8",
                      _torus_payload("st-bad-t78", 1, [["0"], ["7/8"]]),
                      ["torus_conflict"], kind="torus")
    if r["checks"]["min_pairwise_cyclic_linf"] != "7/8":
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("expected exact min cyclic Linf 7/8")
    check_invalid("invalid_torus_coordinate_half_period_out_of_range",
                  _torus_payload("st-bad-trange", 1, [["0"], ["7/2"]]),
                  ["torus_coordinate_out_of_range"], kind="torus")
    check_invalid("invalid_torus_negative_coordinate",
                  _torus_payload("st-bad-tneg", 1, [["0"], ["-1/2"]]),
                  ["torus_coordinate_out_of_range"], kind="torus")
    check_invalid("invalid_torus_duplicate_point",
                  _torus_payload("st-bad-tdup", 2, [["0", "0"], ["1", "1"], ["0", "0"]]),
                  ["torus_duplicate_point"], kind="torus")
    check_invalid("invalid_torus_claimed_M_mismatch",
                  _torus_payload("st-bad-tM", 1, [["0"], ["3/2"], ["3"]], claimed_M=4),
                  ["claimed_M_mismatch"], kind="torus")
    # exact boundary: min cyclic Linf exactly 1 must pass
    r = check_valid("valid_torus_exact_distance1_boundary",
                    _torus_payload("st-tbound", 1, [["0"], ["1"]]), kind="torus")
    if r["checks"]["min_pairwise_cyclic_linf"] != "1":
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("expected exact min cyclic Linf 1")

    # ---- compact generator selftest (temp files only in /tmp) ----
    import tempfile
    with tempfile.TemporaryDirectory(prefix="pod3_verify_selftest_") as td:
        tdir = Path(td)
        adir = tdir / "agents"
        adir.mkdir(parents=True, exist_ok=True)
        # factor A: d=1 [0,2,4] M=3 ; factor B: d=2 [[0,0],[2,0],[0,2],[2,2]] M=4
        fa = _discrete_payload("st-factor-a", 1, [[0], [2], [4]])
        fb = _discrete_payload("st-factor-b", 2, [[0, 0], [2, 0], [0, 2], [2, 2]])
        pa = adir / "factor_a.json"
        pb = adir / "factor_b.json"
        pa.write_text(json.dumps(fa), encoding="utf-8")
        pb.write_text(json.dumps(fb), encoding="utf-8")
        gen = {
            "witness_id": "st-gen-valid",
            "kind": "discrete_z7",
            "representation": "compact_generator",
            "d": 3,
            "claimed_M": 12,
            "generator_type": "direct_product",
            "factors": [
                {"path": "factor_a.json", "sha256": sha256_file(pa), "d": 1, "M": 3, "witness_id": "st-factor-a"},
                {"path": "factor_b.json", "sha256": sha256_file(pb), "d": 2, "M": 4, "witness_id": "st-factor-b"},
            ],
        }
        gen_res = verify_compact_generator(gen, base_dir=adir, pod3_root=tdir, label="st-gen-valid")
        ok = (gen_res.get("valid") and gen_res.get("computed_d") == 3 and gen_res.get("computed_M") == 12
              and gen_res.get("stream", {}).get("streamed") is True
              and gen_res.get("stream", {}).get("stream_count") == 12
              and gen_res.get("stream", {}).get("count_matches") is True)
        cases.append({"name": "valid_compact_generator_small_product", "kind": "generator",
                      "expect_valid": True, "actual_valid": bool(gen_res.get("valid")),
                      "passed": bool(ok),
                      "errors": [e.get("code") for e in gen_res.get("errors", [])],
                      "computed_d": gen_res.get("computed_d"), "computed_M": gen_res.get("computed_M"),
                      "stream": gen_res.get("stream")})
        # tampered factor hash
        gen_bad = json.loads(json.dumps(gen))
        gen_bad["witness_id"] = "st-gen-bad-sha"
        gen_bad["factors"][0]["sha256"] = "0" * 64
        r = verify_compact_generator(gen_bad, base_dir=adir, pod3_root=tdir, label="st-gen-bad-sha")
        codes = [e.get("code") for e in r.get("errors", [])]
        cases.append({"name": "invalid_generator_factor_sha256_mismatch", "kind": "generator",
                      "expect_valid": False, "actual_valid": bool(r.get("valid")),
                      "actual_error_codes": codes,
                      "passed": bool((not r.get("valid")) and "factor_sha256_mismatch" in codes)})
        # declared M mismatch
        gen_bad2 = json.loads(json.dumps(gen))
        gen_bad2["witness_id"] = "st-gen-bad-M"
        gen_bad2["claimed_M"] = 13
        r = verify_compact_generator(gen_bad2, base_dir=adir, pod3_root=tdir, label="st-gen-bad-M")
        codes = [e.get("code") for e in r.get("errors", [])]
        cases.append({"name": "invalid_generator_total_M_mismatch", "kind": "generator",
                      "expect_valid": False, "actual_valid": bool(r.get("valid")),
                      "actual_error_codes": codes,
                      "passed": bool((not r.get("valid")) and "generator_total_M_mismatch" in codes)})
        # unsupported twisted type
        gen_bad3 = json.loads(json.dumps(gen))
        gen_bad3["witness_id"] = "st-gen-twist"
        gen_bad3["generator_type"] = "twisted_product"
        r = verify_compact_generator(gen_bad3, base_dir=adir, pod3_root=tdir, label="st-gen-twist")
        codes = [e.get("code") for e in r.get("errors", [])]
        cases.append({"name": "invalid_generator_twisted_type_unsupported", "kind": "generator",
                      "expect_valid": False, "actual_valid": bool(r.get("valid")),
                      "actual_error_codes": codes,
                      "passed": bool((not r.get("valid")) and "unsupported_generator_type" in codes)})

    n_pass = sum(1 for c in cases if c["passed"])
    n_fail = len(cases) - n_pass
    summary = {"generated_at_utc": utc_now(), "agent": AGENT_NAME,
               "verifier_sha256": sha256_file(Path(__file__)),
               "total_cases": len(cases), "passed": n_pass, "failed": n_fail,
               "all_passed": n_fail == 0, "cases": cases}
    lines = []
    for c in cases:
        status = "PASS" if c["passed"] else "FAIL"
        extra = ""
        if c.get("errors"):
            extra = f" codes={c['errors']}"
        elif c.get("actual_error_codes"):
            extra = f" codes={c['actual_error_codes']}"
        lines.append(f"[{status}] {c['name']} ({c['kind']}){extra}")
    lines.append(f"SUMMARY total={len(cases)} passed={n_pass} failed={n_fail} all_passed={n_fail == 0}")
    text = "\n".join(lines) + "\n\n" + json.dumps(summary, indent=2) + "\n"
    if out_path is not None:
        out_path.write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return 0 if n_fail == 0 else 1


# ===========================================================================
# 4. cross-checks
# ===========================================================================

def _write_witness_json(path: Path, payload: dict) -> str:
    text = json.dumps(payload, indent=1)
    if not text.endswith("\n"):
        text += "\n"
    path.write_text(text, encoding="utf-8")
    return sha256_bytes(text.encode("utf-8"))


def cmd_crosscheck(agents_root: Path, seeds_root: Path, pod3_root: Path, out_path: Path,
                   cross_dir: Path) -> dict:
    cross_dir.mkdir(parents=True, exist_ok=True)
    seeds = {
        4: seeds_root / "d4_M108.txt",
        5: seeds_root / "d5_M367.txt",
    }
    pts4 = load_seed_coordinates(seeds[4])
    pts5 = load_seed_coordinates(seeds[5])
    entries = []

    def materialize_and_verify(wid, d, points, filename, method_desc, factor_meta):
        payload = {
            "witness_id": wid,
            "kind": "discrete_z7",
            "d": d,
            "claimed_M": len(points),
            "points": points,
            "source": {"pod": POD_NAME, "agent": AGENT_NAME, "method": method_desc,
                       "factors": factor_meta},
            "notes": "Independent product-lift cross-check built from read-only campaign seeds.",
        }
        path = cross_dir / filename
        sha = _write_witness_json(path, payload)
        t0 = time.perf_counter()
        res = verify_witness_payload(payload, base_dir=path.parent, pod3_root=pod3_root, label=filename)
        wall = time.perf_counter() - t0
        res["file"] = str(path)
        res["file_sha256"] = sha
        res["canonical_payload_sha256"] = sha256_bytes(canonical_json_bytes(payload))
        res["verification_wall_seconds"] = round(wall, 6)
        return res

    # d=8: 108 x 108
    lift8 = [a + b for a in pts4 for b in pts4]
    res8 = materialize_and_verify(
        "lq-p3-w22-product-d4xd4-d8-M11664-v1", 8, lift8,
        "witness-product-d4xd4-d8-M11664.json",
        "exact Cartesian concatenation lift of seed d4_M108 twice (block lemma, product is independent)",
        [{"seed": "d4_M108.txt", "d": 4, "M": 108, "sha256": sha256_file(seeds[4])},
         {"seed": "d4_M108.txt", "d": 4, "M": 108, "sha256": sha256_file(seeds[4])}])
    entries.append(res8)
    # d=9: 108 x 367
    lift9 = [a + b for a in pts4 for b in pts5]
    res9 = materialize_and_verify(
        "lq-p3-w22-product-d4xd5-d9-M39636-v1", 9, lift9,
        "witness-product-d4xd5-d9-M39636.json",
        "exact Cartesian concatenation lift of seed d4_M108 and seed d5_M367 (block lemma)",
        [{"seed": "d4_M108.txt", "d": 4, "M": 108, "sha256": sha256_file(seeds[4])},
         {"seed": "d5_M367.txt", "d": 5, "M": 367, "sha256": sha256_file(seeds[5])}])
    entries.append(res9)

    # torus: own exact rational grid fixture d=5 M=243, plus any torus witness present under agents
    torus_points = [list(bits) for bits in itertools.product((0, 1, 2), repeat=5)]
    torus_points_s = [[str(x) for x in p] for p in torus_points]
    torus_payload = {
        "witness_id": "lq-p3-w22-torus-grid-d5-M243-v1",
        "kind": "continuous_torus",
        "d": 5,
        "claimed_M": len(torus_points_s),
        "points": torus_points_s,
        "source": {"pod": POD_NAME, "agent": AGENT_NAME,
                   "method": "exact rational grid {0,1,2}^5 subset (R/(7/2)Z)^5 cross-check fixture"},
        "notes": "Every pair differs in some coordinate by 1 or 2, so cyclic L_infinity >= 1 exactly.",
    }
    tpath = cross_dir / "witness-torus-grid-d5-M243.json"
    tsha = _write_witness_json(tpath, torus_payload)
    t0 = time.perf_counter()
    tres = verify_witness_payload(torus_payload, base_dir=tpath.parent, pod3_root=pod3_root,
                                  label="witness-torus-grid-d5-M243.json")
    tres["file"] = str(tpath)
    tres["file_sha256"] = tsha
    tres["verification_wall_seconds"] = round(time.perf_counter() - t0, 6)
    entries.append(tres)
    torus_under_agents = []
    for p in iter_agent_json_files(agents_root):
        try:
            obj = json.loads(p.read_text(encoding="utf-8"))
        except Exception:
            continue
        if isinstance(obj, dict) and obj.get("kind") == "continuous_torus" and obj.get("representation") != "compact_generator":
            torus_under_agents.append((p, obj))
    torus_external = []
    for p, obj in torus_under_agents:
        raw_sha = sha256_file(p)
        st = p.stat()
        is_self_t = False
        try:
            p.resolve().relative_to(HERE.resolve())
            is_self_t = True
        except ValueError:
            is_self_t = False
        t0 = time.perf_counter()
        rr = verify_torus(obj, label=str(p.relative_to(agents_root)), source_name=str(p))
        wall = time.perf_counter() - t0
        torus_external.append({
            "path": str(p), "relative_path": str(p.relative_to(agents_root)),
            "self_agent": is_self_t,
            "sha256": raw_sha,
            "mtime_utc": datetime.fromtimestamp(st.st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
            "verification": rr, "verification_wall_seconds": round(wall, 6),
        })

    # compact generator constructed here: product of our materialised d4 factor twice, d=8 M=11664
    factor4 = {
        "witness_id": "lq-p3-w22-factor-d4-M108-v1",
        "kind": "discrete_z7",
        "d": 4,
        "claimed_M": len(pts4),
        "points": pts4,
        "source": {"pod": POD_NAME, "agent": AGENT_NAME,
                   "method": "d4 seed d4_M108.txt copied as standalone JSON factor for generator cross-check"},
    }
    fpath = cross_dir / "factor-d4-M108.json"
    fsha = _write_witness_json(fpath, factor4)
    gen_payload = {
        "witness_id": "lq-p3-w22-compact-product-d4xd4-d8-M11664-v1",
        "kind": "discrete_z7",
        "representation": "compact_generator",
        "d": 8,
        "claimed_M": len(pts4) * len(pts4),
        "generator_type": "direct_product",
        "factors": [
            {"path": "factor-d4-M108.json", "sha256": fsha, "d": 4, "M": len(pts4),
             "witness_id": "lq-p3-w22-factor-d4-M108-v1"},
            {"path": "factor-d4-M108.json", "sha256": fsha, "d": 4, "M": len(pts4),
             "witness_id": "lq-p3-w22-factor-d4-M108-v1"},
        ],
        "source": {"pod": POD_NAME, "agent": AGENT_NAME,
                   "method": "concatenation of two identical verified d4 factors; block-lemma independence"},
        "notes": "Compact generator cross-check; explicit stream hash/count verified because total=11664.",
    }
    gpath = cross_dir / "generator-product-d4xd4-d8-M11664.json"
    gsha = _write_witness_json(gpath, gen_payload)
    t0 = time.perf_counter()
    gres = verify_witness_payload(gen_payload, base_dir=cross_dir, pod3_root=pod3_root,
                                  label="generator-product-d4xd4-d8-M11664.json")
    gres["file"] = str(gpath)
    gres["file_sha256"] = gsha
    gres["verification_wall_seconds"] = round(time.perf_counter() - t0, 6)
    entries.append(gres)

    report = {
        "generated_at_utc": utc_now(),
        "agent": AGENT_NAME, "pod": POD_NAME,
        "verifier": "pod3_verify.py", "verifier_sha256": sha256_file(Path(__file__)),
        "baseline": {"decimal": BASELINE_STR, "exact": f"{BASELINE_NUM}/{BASELINE_DEN}"},
        "entries": entries,
        "summary": {
            "entries_total": len(entries),
            "entries_valid": sum(1 for e in entries if e.get("valid")),
            "entries_invalid": sum(1 for e in entries if not e.get("valid")),
            "beats_baseline": [e.get("witness_id") for e in entries if e.get("beats_baseline")],
        },
        "torus_witnesses_found_under_agents": torus_external,
        "torus_witnesses_under_agents_summary": {
            "total": len(torus_external),
            "other_agents": sum(1 for t in torus_external if not t["self_agent"]),
            "self_agent": sum(1 for t in torus_external if t["self_agent"]),
            "valid": sum(1 for t in torus_external if t["verification"].get("valid")),
        },
    }
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


# ===========================================================================
# CLI
# ===========================================================================

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Pod-3 internal exact verifier (lq-p3-w22)")
    ap.add_argument("--pod3-root", default=str(POD3_ROOT_DEFAULT))
    ap.add_argument("--seeds-root", default=str(SEEDS_ROOT_DEFAULT))
    ap.add_argument("--agents-root", default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--seeds", action="store_true")
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--crosscheck", action="store_true")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--out-dir", default=str(HERE))
    ap.add_argument("--stream-threshold", type=int, default=250_000)
    args = ap.parse_args(argv)

    pod3_root = Path(args.pod3_root).resolve()
    agents_root = Path(args.agents_root).resolve() if args.agents_root else (pod3_root / "agents")
    seeds_root = Path(args.seeds_root).resolve()
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    ran = False
    rc = 0
    if args.selftest or args.all:
        ran = True
        rc = cmd_selftest(seeds_root, out_dir / "selftest_output.txt")
        if rc != 0:
            return rc
    if args.seeds or args.all:
        ran = True
        rep = cmd_seeds(seeds_root, out_dir / "seed_verification.json")
        print(f"[seeds] {rep['summary']}")
    if args.scan or args.all:
        ran = True
        rep = cmd_scan(agents_root, pod3_root, out_dir / "verification_report.json",
                       stream_threshold=args.stream_threshold, seeds_root=seeds_root)
        print(f"[scan] {rep['summary']} other={rep['other_agents_summary']} self={rep['self_agent_summary']}")
    if args.crosscheck or args.all:
        ran = True
        rep = cmd_crosscheck(agents_root, seeds_root, pod3_root, out_dir / "crosscheck.json",
                             out_dir / "crosscheck")
        print(f"[crosscheck] {rep['summary']} torus_under_agents={len(rep['torus_witnesses_found_under_agents'])}")
    if not ran:
        ap.print_help()
        return 2
    return rc


if __name__ == "__main__":
    sys.exit(main())
