#!/usr/bin/env python3
r"""Standalone exact verifier, seed checker, and Pod-1 witness auditor.

Agent: lq-p1-w22  (Pod 1, 2026-12-21 144-agent campaign)
Role: independent audit only -- this script never claims a record.

Discrete Z_7^d witnesses, two independent exact methods:

  (M1) BIG-INTEGER BITMASK.  Encodes I as a Python big integer B with 7^d
       bits, bit index = sum_j x_j * 7^j.  Cyclic shifts of the mixed-radix
       digit j are built from bit masks and integer shifts:
           rot_plus_j(B)  = ((B & ~mask_b6_j) << 7^j) | ((B & mask_b6_j) >> (6*7^j))
           rot_minus_j(B) = ((B & ~mask_b0_j) >> 7^j) | ((B & mask_b0_j) << (6*7^j))
       and the union of all OPEN-neighbourhood offsets delta in {-1,0,1}^d \ {0}
       is accumulated with the two-state Boolean DP (S0 = only all-zero
       offsets so far, S1 = at least one nonzero offset so far):
           S1 <- S1 | rot+S1 | rot-S1 | rot+S0 | rot-S0
       A conflict pair exists iff (S1 & B) != 0.  Distinctness is
       popcount(B) == len(points).

  (M2) DIRECT CYCLIC-COORDINATE / CHEBYSHEV PAIRWISE TEST.  For every pair
       i < j, with diff_j = |x_ij - y_ij|, cyclic distance is
       min(diff_j, 7 - diff_j); a pair conflicts iff every coordinate has
       cyclic distance <= 1 (Chebyshev distance <= 1).  Implemented with
       exact int64 numpy arrays, no floating point.

For d > 10 a 7^d-bit integer is not materialised; M1 is then reported as
skipped and a third exact method (M3, neighbourhood index enumeration) is used
as the second independent method in addition to M2.  Format validation always
covers d in 1..16.

Baseline: certified Theta(C7) >= 3.2588407547461085.  The certified-baseline
improvement flag is the EXACT rational inequality
    Fraction(M) > Fraction("3.2588407547461085") ** d
evaluated on a format-valid, both-methods-verified witness.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True

BASELINE_STR = "3.2588407547461085"
BASELINE = Fraction(BASELINE_STR)
MAX_D = 16
MAX_BITMASK_D = 10

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEEDS = CAMP / "seeds"
AGENTS_ROOT = CAMP / "runs" / "round1" / "pod1_lower_records" / "agents"

SEED_SIZES = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}
# First 16 hex digits listed in seeds/README.md.  Used only as a provenance check.
SEED_SHA16 = {
    4: "fe438f33338f2401",
    5: "d10f43a2b03eb020",
    6: "44dc88356a469f9d",
    7: "a03c223141d149a9",
    8: "79e5decb5fe82755",
}


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def min_integer_beating_baseline(d: int) -> int:
    b = BASELINE ** d
    m = b.numerator // b.denominator
    if Fraction(m) <= b:
        m += 1
    return int(m)


def baseline_inequality(m: int, d: int) -> bool:
    """Exact rational test: Fraction(m) > Fraction(baseline)^d."""
    return bool(Fraction(int(m)) > BASELINE ** int(d))


def _is_json_int(x) -> bool:
    return type(x) is int  # excludes bool and float


# ---------------------------------------------------------------------------
# Format validation (WITNESS_FORMAT.md, discrete_z7)
# ---------------------------------------------------------------------------
def validate_discrete_witness(obj):
    errors = []
    warnings = []
    d_valid = None
    claimed_valid = None
    parsed_points = None

    if not isinstance(obj, dict):
        return {
            "ok": False,
            "errors": ["top-level JSON value is not an object"],
            "warnings": [],
            "error_count": 1,
            "d": None,
            "claimed_M": None,
            "parsed_points": None,
        }

    wid = obj.get("witness_id")
    if not isinstance(wid, str) or not wid.strip():
        errors.append("witness_id missing or not a non-empty string")

    kind = obj.get("kind")
    if kind != "discrete_z7":
        errors.append("kind must be 'discrete_z7' (got %r)" % (kind,))

    d = obj.get("d")
    if not _is_json_int(d) or not (1 <= d <= MAX_D):
        errors.append("d must be an integer in 1..%d (got %r)" % (MAX_D, d))
    else:
        d_valid = int(d)

    claimed = obj.get("claimed_M")
    if not _is_json_int(claimed) or claimed < 0:
        errors.append("claimed_M must be a non-negative integer (got %r)" % (claimed,))
    else:
        claimed_valid = int(claimed)

    pts = obj.get("points")
    if not isinstance(pts, list):
        errors.append("points must be a list")
        pts = None
    else:
        if claimed_valid is not None and len(pts) != claimed_valid:
            errors.append(
                "claimed_M (%d) != len(points) (%d)" % (claimed_valid, len(pts))
            )
        geom_errors = 0
        bad_examples = []
        tuples = []
        for k, p in enumerate(pts):
            if not isinstance(p, list):
                geom_errors += 1
                if len(bad_examples) < 8:
                    bad_examples.append("point[%d] is not a list" % k)
                continue
            if d_valid is not None and len(p) != d_valid:
                geom_errors += 1
                if len(bad_examples) < 8:
                    bad_examples.append(
                        "point[%d] has length %d, expected %d" % (k, len(p), d_valid)
                    )
                continue
            okp = True
            for j, v in enumerate(p):
                if not _is_json_int(v):
                    okp = False
                    if len(bad_examples) < 8:
                        bad_examples.append(
                            "point[%d][%d] is not a JSON integer: %r" % (k, j, v)
                        )
                    break
                if not (0 <= v <= 6):
                    okp = False
                    if len(bad_examples) < 8:
                        bad_examples.append(
                            "point[%d][%d]=%d is outside [0,6]" % (k, j, v)
                        )
                    break
            if not okp:
                geom_errors += 1
                continue
            tuples.append(tuple(int(v) for v in p))
        if geom_errors:
            errors.append(
                "%d malformed point(s); first examples: %s"
                % (geom_errors, "; ".join(bad_examples))
            )
            if geom_errors == len(pts) and len(pts) > 0:
                tuples = []
            elif len(tuples) != len(pts):
                tuples = None  # partially malformed: do not run geometric methods
        if tuples is not None and len(tuples) == len(pts) and len(tuples) >= 0:
            if len(set(tuples)) != len(tuples):
                seen = set()
                first_dup = None
                for k, t in enumerate(tuples):
                    if t in seen:
                        first_dup = (k, t)
                        break
                    seen.add(t)
                errors.append(
                    "points are not distinct: %d distinct of %d; first duplicate index %r"
                    % (len(seen), len(tuples), first_dup)
                )
            parsed_points = tuples

    if "source" not in obj or not isinstance(obj.get("source"), dict):
        warnings.append("source/provenance object missing (recommended by WITNESS_FORMAT.md)")

    return {
        "ok": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "error_count": len(errors),
        "d": d_valid,
        "claimed_M": claimed_valid,
        "parsed_points": parsed_points,
    }


# ---------------------------------------------------------------------------
# Method M1: exact big-integer bitmask (7^d-bit universe)
# ---------------------------------------------------------------------------
def _rot_ops(S: int, axis: int, d: int, masks_cache: dict):
    """Return (rot_plus, rot_minus) of big integer S along mixed-radix axis."""
    if axis not in masks_cache:
        Nbits = 7 ** d
        s = 7 ** axis
        p = 7 * s
        full = (1 << Nbits) - 1
        # repeating pattern with period p: sum_{k=0}^{Nbits/p - 1} 2^{k p}
        rep = ((1 << Nbits) - 1) // ((1 << p) - 1)
        base_not6 = (1 << (6 * s)) - 1  # b in 0..5 inside each period
        m_not6 = base_not6 * rep
        m_b6 = full ^ m_not6
        base_not0 = base_not6 << s  # b in 1..6 inside each period
        m_not0 = base_not0 * rep
        m_b0 = full ^ m_not0
        masks_cache[axis] = (s, m_not6, m_b6, m_not0, m_b0)
    s, m_not6, m_b6, m_not0, m_b0 = masks_cache[axis]
    plus = ((S & m_not6) << s) | ((S & m_b6) >> (6 * s))
    minus = ((S & m_not0) >> s) | ((S & m_b0) << (6 * s))
    return plus, minus


def method_bitmask(points, d: int):
    t0 = time.perf_counter()
    if d > MAX_BITMASK_D:
        return {
            "status": "skipped",
            "zero_conflict": None,
            "distinct": None,
            "reason": "7^d-bit universe too large for d=%d (MAX_BITMASK_D=%d)"
            % (d, MAX_BITMASK_D),
            "elapsed_s": 0.0,
        }
    Nbits = 7 ** d
    B = 0
    for p in points:
        idx = 0
        mul = 1
        for x in p:
            idx += x * mul
            mul *= 7
        B |= 1 << idx
    distinct_count = B.bit_count()
    n = len(points)
    masks_cache = {}
    S0 = B
    S1 = 0
    for axis in range(d):
        p0, m0 = _rot_ops(S0, axis, d, masks_cache)
        if S1:
            p1, m1 = _rot_ops(S1, axis, d, masks_cache)
            S1 = S1 | p1 | m1 | p0 | m0
        else:
            S1 = p0 | m0
    overlap = S1 & B
    overlap_bits = overlap.bit_count()
    elapsed = time.perf_counter() - t0
    return {
        "method": "M1_big_integer_bitmask_7powd_bits",
        "status": "pass" if (overlap_bits == 0 and distinct_count == n) else "fail",
        "universe_bits": Nbits,
        "encoded_points": n,
        "distinct_bit_count": distinct_count,
        "distinct": distinct_count == n,
        "open_neighbourhood_overlap_bits": overlap_bits,
        "zero_conflict": overlap_bits == 0,
        "elapsed_s": round(elapsed, 6),
    }


# ---------------------------------------------------------------------------
# Method M2: direct cyclic-coordinate / Chebyshev pairwise test (exact int64)
# ---------------------------------------------------------------------------
def method_direct_chebyshev(points, d: int, max_examples: int = 5):
    t0 = time.perf_counter()
    M = len(points)
    if M < 2:
        return {
            "method": "M2_direct_cyclic_chebyshev_pairwise",
            "status": "pass",
            "pairs_checked": 0,
            "conflict_pairs": 0,
            "zero_conflict": True,
            "min_chebyshev_distance_over_pairs": None,
            "first_conflicts": [],
            "elapsed_s": round(time.perf_counter() - t0, 6),
        }
    pts = np.asarray(points, dtype=np.int64)
    conflict_pairs = 0
    min_cheb = None
    first_conflicts = []
    for i in range(M - 1):
        diff = np.abs(pts[i + 1:] - pts[i])
        cyc = np.minimum(diff, 7 - diff)
        cheb = cyc.max(axis=1)
        cur_min = int(cheb.min())
        if min_cheb is None or cur_min < min_cheb:
            min_cheb = cur_min
        bad = np.nonzero(cheb <= 1)[0]
        if bad.size:
            conflict_pairs += int(bad.size)
            if len(first_conflicts) < max_examples:
                room = max_examples - len(first_conflicts)
                for b in bad[:room]:
                    j = i + 1 + int(b)
                    first_conflicts.append(
                        {
                            "i": int(i),
                            "j": int(j),
                            "chebyshev": int(cheb[int(b)]),
                            "points": [
                                [int(v) for v in pts[i]],
                                [int(v) for v in pts[j]],
                            ],
                        }
                    )
    elapsed = time.perf_counter() - t0
    return {
        "method": "M2_direct_cyclic_chebyshev_pairwise",
        "status": "pass" if conflict_pairs == 0 else "fail",
        "pairs_checked": M * (M - 1) // 2,
        "conflict_pairs": conflict_pairs,
        "zero_conflict": conflict_pairs == 0,
        "min_chebyshev_distance_over_pairs": min_cheb,
        "first_conflicts": first_conflicts,
        "elapsed_s": round(elapsed, 6),
    }


# ---------------------------------------------------------------------------
# Method M3 (fallback second method for d > MAX_BITMASK_D)
# ---------------------------------------------------------------------------
def method_neighbourhood_index(points, d: int, max_examples: int = 5):
    t0 = time.perf_counter()
    if d > 12 or len(points) * (3 ** d) > 500_000_000:
        return {
            "method": "M3_neighbourhood_index_enumeration",
            "status": "skipped",
            "zero_conflict": None,
            "reason": "3^d * M enumeration too large for d=%d M=%d" % (d, len(points)),
            "elapsed_s": 0.0,
        }
    index = {}
    for k, p in enumerate(points):
        idx = 0
        mul = 1
        for x in p:
            idx += x * mul
            mul *= 7
        index[idx] = k
    ordered_conflicts = 0
    first_conflicts = []
    for k, p in enumerate(points):
        base = 0
        mul = 1
        for x in p:
            base += x * mul
            mul *= 7
        # enumerate all offset index deltas in {-1,0,1}^d \ {0}, with cyclic wrap
        # computed per coordinate through the tuple (small d only).
        from itertools import product

        for delta in product((-1, 0, 1), repeat=d):
            if not any(delta):
                continue
            q = tuple((p[j] + delta[j]) % 7 for j in range(d))
            qi = 0
            mul = 1
            for x in q:
                qi += x * mul
                mul *= 7
            if qi in index:
                ordered_conflicts += 1
                if len(first_conflicts) < max_examples:
                    first_conflicts.append(
                        {"i": int(k), "j": int(index[qi]), "delta": list(delta)}
                    )
    elapsed = time.perf_counter() - t0
    return {
        "method": "M3_neighbourhood_index_enumeration",
        "status": "pass" if ordered_conflicts == 0 else "fail",
        "ordered_conflict_hits": ordered_conflicts,
        "zero_conflict": ordered_conflicts == 0,
        "first_conflicts": first_conflicts,
        "elapsed_s": round(elapsed, 6),
    }


# ---------------------------------------------------------------------------
# Combined verifier
# ---------------------------------------------------------------------------
def verify_discrete_witness(obj, source_path: str | None = None, file_sha256: str | None = None):
    t0 = time.perf_counter()
    val = validate_discrete_witness(obj)
    d = val["d"]
    claimed = val["claimed_M"]
    pts = val["parsed_points"]
    format_ok = val["ok"]

    actual_M = None
    if isinstance(obj, dict) and isinstance(obj.get("points"), list):
        actual_M = len(obj["points"])

    raw_obj = obj if isinstance(obj, dict) else {}
    methods = {}
    geometry_runnable = (d is not None) and (pts is not None) and (len(pts) == (actual_M if actual_M is not None else -1))

    required = []
    if geometry_runnable:
        methods["bitmask"] = method_bitmask(pts, d)
        methods["direct_chebyshev"] = method_direct_chebyshev(pts, d)
        if d <= MAX_BITMASK_D:
            required = ["bitmask", "direct_chebyshev"]
        else:
            methods["neighbourhood_index"] = method_neighbourhood_index(pts, d)
            required = ["direct_chebyshev", "neighbourhood_index"]
    else:
        methods["bitmask"] = {
            "status": "skipped",
            "zero_conflict": None,
            "reason": "format/geometry invalid; methods not run",
        }
        methods["direct_chebyshev"] = {
            "status": "skipped",
            "zero_conflict": None,
            "reason": "format/geometry invalid; methods not run",
        }
        required = ["bitmask", "direct_chebyshev"]

    methods_ok = all(
        methods.get(m, {}).get("status") == "pass" and methods.get(m, {}).get("zero_conflict") is True
        for m in required
    )
    overall_pass = bool(format_ok and geometry_runnable and methods_ok)

    # exact baseline arithmetic (raw inequality on the claimed size when available)
    raw_bool = None
    threshold = None
    if d is not None:
        threshold = min_integer_beating_baseline(d)
        m_for_cmp = claimed if claimed is not None else actual_M
        if m_for_cmp is not None:
            raw_bool = baseline_inequality(m_for_cmp, d)

    beats_seed_record = None
    if d in SEED_SIZES and actual_M is not None:
        beats_seed_record = bool(actual_M > SEED_SIZES[d])

    res = {
        "agent": "lq-p1-w22",
        "role": "independent_audit_only_no_record_claim",
        "source_path": source_path,
        "file_sha256": file_sha256,
        "witness_id": raw_obj.get("witness_id"),
        "d": d if d is not None else raw_obj.get("d"),
        "claimed_M": claimed if claimed is not None else raw_obj.get("claimed_M"),
        "actual_M": actual_M,
        "pass": overall_pass,
        "fail": not overall_pass,
        "format": {
            "ok": format_ok,
            "errors": val["errors"],
            "warnings": val["warnings"],
        },
        "methods": methods,
        "required_methods": required,
        "certified_baseline": BASELINE_STR,
        "threshold_min_M_to_beat_certified_baseline": threshold,
        "exact_inequality_M_gt_baseline_pow_d": raw_bool,
        "certified_baseline_improvement": bool(overall_pass and raw_bool is True),
        "beats_seed_record": beats_seed_record,
        "intermediate_record_only": bool(
            overall_pass and beats_seed_record is True and raw_bool is False
        ),
        "timestamp_utc": utc_now(),
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }
    if overall_pass and raw_bool is True:
        res["audit_note"] = (
            "PASS: explicit zero-conflict witness verified by two independent exact methods; "
            "M > certified baseline^d holds in exact rational arithmetic. "
            "This is an audit verification only, not a record claim by lq-p1-w22."
        )
    elif overall_pass and beats_seed_record is True and raw_bool is False:
        res["audit_note"] = (
            "PASS: zero-conflict explicit witness above the seed integer record, "
            "but M <= baseline^d: INTERMEDIATE RECORD ONLY -- NOT a certified-baseline improvement."
        )
    elif overall_pass:
        res["audit_note"] = "PASS: valid zero-conflict witness; does not exceed seed/baseline."
    else:
        res["audit_note"] = "FAIL: see format errors and method results."
    return res


# ---------------------------------------------------------------------------
# Seed parsing / verification
# ---------------------------------------------------------------------------
def parse_seed_file(path: Path, d: int | None = None):
    text = path.read_text(encoding="utf-8")
    points = []
    bad = []
    for lineno, raw in enumerate(text.splitlines(), 1):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.split()
        try:
            vals = [int(t) for t in toks]
        except ValueError:
            bad.append(lineno)
            continue
        points.append(tuple(vals))
    if d is None:
        d = len(points[0]) if points else None
    raw = path.read_bytes()
    return points, d, bad, raw


def verify_one_seed(path: Path, d: int, expected_M: int | None = None):
    points, d_parsed, bad, raw = parse_seed_file(path, d)
    M = len(points)
    obj = {
        "witness_id": "seed-d%d-M%d" % (d, M),
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": M,
        "points": [list(p) for p in points],
        "source": {
            "pod": "seeds_read_only",
            "agent": "seed",
            "method": "pre-existing verified record coordinates (seeds/README.md)",
        },
        "notes": "Synthetic witness object wrapping the read-only seed .txt file.",
    }
    digest = sha256_bytes(raw)
    res = verify_discrete_witness(obj, source_path=str(path), file_sha256=digest)
    res["seed_file"] = str(path)
    res["sha256"] = digest
    res["sha256_prefix16"] = digest[:16]
    res["matches_seeds_readme_prefix"] = (
        digest[:16] == SEED_SHA16.get(d) if d in SEED_SHA16 else None
    )
    res["parsed_M"] = M
    res["expected_M"] = expected_M
    res["M_matches_expected"] = (M == expected_M) if expected_M is not None else None
    res["malformed_coordinate_lines"] = bad
    res["all_lines_parsed"] = len(bad) == 0
    # make sure the seed-file hash / M fields are first-class for the report
    res["seed_check_pass"] = bool(
        res["pass"] and len(bad) == 0 and (expected_M is None or M == expected_M)
    )
    return res


def run_seeds(write_report: bool = True):
    out = {
        "agent": "lq-p1-w22",
        "pod": "pod1_lower_records",
        "role": "independent exact verifier audit (seeds only; no record claim)",
        "baseline": BASELINE_STR,
        "generated_utc": utc_now(),
        "seeds_directory": str(SEEDS),
        "seeds": [],
    }
    for d, M in sorted(SEED_SIZES.items()):
        path = SEEDS / ("d%d_M%d.txt" % (d, M))
        r = verify_one_seed(path, d, M)
        out["seeds"].append(r)
        print(
            "seed d=%d expected_M=%d parsed_M=%d format_ok=%s bitmask=%s direct=%s "
            "min_cheb=%s conflict_pairs=%s pass=%s M_ok=%s sha256=%s prefix16=%s"
            % (
                d,
                M,
                r["parsed_M"],
                r["format"]["ok"],
                r["methods"]["bitmask"]["status"],
                r["methods"]["direct_chebyshev"]["status"],
                r["methods"]["direct_chebyshev"].get("min_chebyshev_distance_over_pairs"),
                r["methods"]["direct_chebyshev"].get("conflict_pairs"),
                r["pass"],
                r["M_matches_expected"],
                r["sha256"],
                r["sha256_prefix16"],
            )
        )
    all_pass = all(s["seed_check_pass"] for s in out["seeds"])
    out["all_seeds_verified_zero_conflict"] = bool(all_pass)
    if write_report:
        p = HERE / "seed_verification.json"
        p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
        print("wrote", p)
    return out


# ---------------------------------------------------------------------------
# Pod-1 witness scan (read-only on other agents' dirs; report written here)
# ---------------------------------------------------------------------------
def _scan_history_path() -> Path:
    return HERE / "scan_history.json"


def scan_pod1(write_report: bool = True, verbose: bool = True):
    t_scan = utc_now()
    scan_root = AGENTS_ROOT
    files = []
    if scan_root.exists():
        files = sorted(
            (p for p in scan_root.rglob("witness_*.json") if p.is_file()),
            key=lambda p: p.as_posix(),
        )
    else:
        print("WARNING: scan root does not exist:", scan_root)

    witnesses = []
    for f in files:
        rec = None
        try:
            raw = f.read_bytes()
            digest = sha256_bytes(raw)
            try:
                text = raw.decode("utf-8")
                obj = json.loads(text)
            except Exception as exc:  # malformed / in-progress file
                rec = {
                    "agent": "lq-p1-w22",
                    "role": "independent_audit_only_no_record_claim",
                    "source_path": str(f),
                    "file_sha256": digest,
                    "witness_id": None,
                    "d": None,
                    "claimed_M": None,
                    "actual_M": None,
                    "pass": False,
                    "fail": True,
                    "parse_error": "%s: %s" % (type(exc).__name__, str(exc)),
                    "format": {"ok": False, "errors": ["JSON parse error"], "warnings": []},
                    "methods": {},
                    "certified_baseline_improvement": False,
                    "beats_seed_record": None,
                    "intermediate_record_only": False,
                    "timestamp_utc": utc_now(),
                }
            if rec is None:
                rec = verify_discrete_witness(
                    obj, source_path=str(f), file_sha256=digest
                )
            rec["relative_path"] = (
                f.relative_to(CAMP).as_posix() if f.is_relative_to(CAMP) else str(f)
            )
            try:
                st = f.stat()
                rec["file_size_bytes"] = int(st.st_size)
                rec["file_mtime_ns"] = int(st.st_mtime_ns)
            except OSError:
                pass
        except Exception as exc:  # unreadable file
            rec = {
                "agent": "lq-p1-w22",
                "role": "independent_audit_only_no_record_claim",
                "source_path": str(f),
                "file_sha256": None,
                "witness_id": None,
                "d": None,
                "claimed_M": None,
                "actual_M": None,
                "pass": False,
                "fail": True,
                "parse_error": "%s: %s" % (type(exc).__name__, str(exc)),
                "format": {"ok": False, "errors": ["file read error"], "warnings": []},
                "methods": {},
                "certified_baseline_improvement": False,
                "beats_seed_record": None,
                "intermediate_record_only": False,
                "timestamp_utc": utc_now(),
            }
        witnesses.append(rec)
        if verbose:
            print(
                "witness %s | id=%r d=%r claimed_M=%r pass=%s baseline_improvement=%s sha256=%s"
                % (
                    rec.get("relative_path", rec["source_path"]),
                    rec.get("witness_id"),
                    rec.get("d"),
                    rec.get("claimed_M"),
                    rec.get("pass"),
                    rec.get("certified_baseline_improvement"),
                    rec.get("file_sha256"),
                )
            )

    # scan history
    hist_path = _scan_history_path()
    history = []
    if hist_path.exists():
        try:
            history = json.loads(hist_path.read_text(encoding="utf-8"))
            if not isinstance(history, list):
                history = []
        except Exception:
            history = []
    scan_index = len(history) + 1

    # Optional explicit text-coordinate candidate audit (audit_text_candidates.py).
    text_path = HERE / "text_candidates_report.json"
    text_report = None
    if text_path.exists():
        try:
            text_report = json.loads(text_path.read_text(encoding="utf-8"))
        except Exception as exc:
            text_report = {
                "error": "%s: %s" % (type(exc).__name__, exc),
                "candidates": [],
            }

    summary = {
        "scan_index": scan_index,
        "scan_utc": t_scan,
        "scan_root": str(scan_root),
        "n_witness_files": len(files),
        "n_pass": sum(1 for w in witnesses if w.get("pass") is True),
        "n_fail": sum(1 for w in witnesses if w.get("pass") is not True),
        "files": [
            {
                "relative_path": w.get("relative_path", w.get("source_path")),
                "sha256": w.get("file_sha256"),
                "pass": w.get("pass"),
            }
            for w in witnesses
        ],
    }
    if text_report is not None and isinstance(text_report, dict):
        tcs = text_report.get("candidates", [])
        summary["n_text_candidates"] = len(tcs)
        summary["n_text_pass"] = sum(1 for c in tcs if c.get("pass") is True)
        summary["n_text_fail"] = len(tcs) - summary["n_text_pass"]
        summary["text_candidates"] = [
            {
                "path": c.get("path"),
                "d": c.get("d"),
                "parsed_M": c.get("parsed_M"),
                "pass": c.get("pass"),
                "sha256": c.get("file_sha256"),
            }
            for c in tcs
        ]
    history.append(summary)
    if write_report:
        hist_path.write_text(json.dumps(history, indent=2) + "\n", encoding="utf-8")

    report = {
        "agent": "lq-p1-w22",
        "pod": "pod1_lower_records",
        "role": "independent exact witness audit only -- no record claim",
        "generated_utc": t_scan,
        "baseline": BASELINE_STR,
        "scan_root": str(scan_root),
        "scan_index": scan_index,
        "n_witness_files": len(files),
        "n_pass": summary["n_pass"],
        "n_fail": summary["n_fail"],
        "explicit_no_witness_statement": (
            "No witness_*.json files were found under Pod-1 agent directories at this scan."
            if len(files) == 0
            else "Every witness_*.json found under Pod-1 agent directories was independently verified; see witnesses[]."
        ),
        "witnesses": witnesses,
        "n_text_candidates": summary.get("n_text_candidates"),
        "n_text_pass": summary.get("n_text_pass"),
        "n_text_fail": summary.get("n_text_fail"),
        "text_coordinate_candidates": text_report,
        "scan_history": history,
    }
    if write_report:
        p = HERE / "verified_report.json"
        p.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("scan_index=%d found=%d pass=%d fail=%d" % (scan_index, len(files), summary["n_pass"], summary["n_fail"]))
        if text_report is not None:
            print(
                "text_candidates=%d pass=%d fail=%d"
                % (
                    summary.get("n_text_candidates", 0),
                    summary.get("n_text_pass", 0),
                    summary.get("n_text_fail", 0),
                )
            )
        print("wrote", p)
    return report


# ---------------------------------------------------------------------------
# Self-tests (passing fixtures + intentionally bad fixtures)
# ---------------------------------------------------------------------------
def make_fixture(pid, d, points, claimed_M=None, kind="discrete_z7"):
    return {
        "witness_id": pid,
        "kind": kind,
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        "points": points,
        "source": {"pod": "selftest", "agent": "lq-p1-w22", "method": "fixture"},
        "notes": "selftest fixture",
    }


def selftest():
    checks = []
    failures = []

    def expect(name, cond, detail=""):
        checks.append({"name": name, "ok": bool(cond), "detail": detail})
        if not cond:
            failures.append(name)
        print("[%s] %s%s" % ("PASS" if cond else "FAIL", name, (" -- " + detail) if detail else ""))

    # threshold table must match TARGETS.md
    table = {4: 113, 5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093,
             11: 440246, 12: 1434689, 13: 4675422, 14: 15236456,
             15: 49653182, 16: 161811813}
    for d, want in table.items():
        got = min_integer_beating_baseline(d)
        expect("threshold d=%d == %d" % (d, want), got == want, "got %d" % got)
        expect("threshold-1 does not beat baseline d=%d" % d, not baseline_inequality(want - 1, d))
        expect("threshold beats baseline d=%d" % d, baseline_inequality(want, d))

    # valid fixtures (d=1,2, wrap-around-safe)
    good = [
        ("valid-d2-4pts", 2, [[0, 0], [2, 0], [0, 2], [2, 2]]),
        ("valid-d1-3pts", 1, [[0], [2], [4]]),
        ("valid-d2-wrap-safe", 2, [[0, 0], [5, 5], [3, 1]]),
    ]
    for name, d, pts in good:
        r = verify_discrete_witness(make_fixture(name, d, pts))
        expect(name + " overall pass", r["pass"] is True, str(r["format"]["errors"]))
        expect(name + " bitmask pass", r["methods"]["bitmask"]["status"] == "pass")
        expect(name + " direct pass", r["methods"]["direct_chebyshev"]["status"] == "pass")

    # bad fixture: near conflict (Chebyshev 1)
    r = verify_discrete_witness(make_fixture("bad-near-conflict", 2, [[0, 0], [1, 1], [2, 2]]))
    expect("bad-near-conflict fails", r["pass"] is False)
    expect("bad-near-conflict both methods fail",
           r["methods"]["bitmask"]["status"] == "fail" and r["methods"]["direct_chebyshev"]["status"] == "fail")
    expect("bad-near-conflict direct finds >=1 conflict pair", r["methods"]["direct_chebyshev"]["conflict_pairs"] >= 1)

    # bad fixture: cyclic wrap-around conflict only (difference 6 = -1 mod 7)
    r = verify_discrete_witness(make_fixture("bad-wrap-conflict", 2, [[0, 0], [6, 6], [3, 3]]))
    expect("bad-wrap-conflict fails", r["pass"] is False)
    expect("bad-wrap-conflict bitmask fails", r["methods"]["bitmask"]["status"] == "fail")
    expect("bad-wrap-conflict direct fails", r["methods"]["direct_chebyshev"]["status"] == "fail")

    # bad fixture: duplicate
    r = verify_discrete_witness(make_fixture("bad-duplicate", 2, [[0, 0], [0, 0], [2, 2]]))
    expect("bad-duplicate fails", r["pass"] is False)
    expect("bad-duplicate distinct bitcount < M", r["methods"]["bitmask"]["distinct"] is False)
    expect("bad-duplicate direct reports conflict", r["methods"]["direct_chebyshev"]["conflict_pairs"] >= 1)

    # bad fixture: claimed_M mismatch
    r = verify_discrete_witness(make_fixture("bad-claimed", 2, [[0, 0], [2, 2]], claimed_M=3))
    expect("bad-claimed fails", r["pass"] is False)
    expect("bad-claimed format error mentions claimed_M", any("claimed_M" in e for e in r["format"]["errors"]))

    # bad fixture: coord out of range
    r = verify_discrete_witness(make_fixture("bad-range", 2, [[0, 0], [7, 2]]))
    expect("bad-range fails", r["pass"] is False)
    expect("bad-range format error", any("outside [0,6]" in e for e in r["format"]["errors"]))

    # bad fixture: non-integer coordinate (float 1.0) and string "1"
    r = verify_discrete_witness(make_fixture("bad-float", 2, [[0, 0], [1.0, 2]]))
    expect("bad-float fails", r["pass"] is False)
    expect("bad-float format error", any("not a JSON integer" in e for e in r["format"]["errors"]))
    r = verify_discrete_witness(make_fixture("bad-string", 2, [[0, 0], ["1", 2]]))
    expect("bad-string fails", r["pass"] is False)

    # bad fixture: wrong length / bad d / kind
    r = verify_discrete_witness(make_fixture("bad-len", 2, [[0, 0], [2, 0, 1]]))
    expect("bad-len fails", r["pass"] is False)
    r = verify_discrete_witness(make_fixture("bad-d17", 17, [[0] * 17]))
    expect("bad-d17 fails format", r["pass"] is False and r["format"]["ok"] is False)
    r = verify_discrete_witness(make_fixture("bad-kind", 2, [[0, 0]], kind="continuous_torus"))
    expect("bad-kind fails format", r["pass"] is False and r["format"]["ok"] is False)

    # empty witness is a valid (trivial) independent set
    r = verify_discrete_witness(make_fixture("empty-valid", 3, []))
    expect("empty-valid passes trivially", r["pass"] is True)

    # d>10 fallback path (small M, d=11: single point)
    r = verify_discrete_witness(make_fixture("d11-single", 11, [[0] * 11]))
    expect("d11-single bitmask skipped", r["methods"]["bitmask"]["status"] == "skipped")
    expect("d11-single fallback pass", r["pass"] is True and r["methods"]["neighbourhood_index"]["status"] == "pass")

    # baseline flag only on verified zero-conflict witness; raw inequality on M
    # (use a trivially valid d=5 set of 1 point: raw false, pass true)
    r = verify_discrete_witness(make_fixture("valid-d5-tiny", 5, [[0, 0, 0, 0, 0]]))
    expect("valid-d5-tiny passes", r["pass"] is True)
    expect("valid-d5-tiny baseline flag false", r["certified_baseline_improvement"] is False)
    expect("baseline inequality 368^5 side", baseline_inequality(368, 5) is True)
    expect("baseline inequality 367^5 side", baseline_inequality(367, 5) is False)

    # real-seed adversarial mutation: full d4 seed passes; adding one
    # near-conflicting point [1,0,0,5] (cyclic distance 1 from [0,0,0,5]) must fail.
    pts4, _, bad4, _ = parse_seed_file(SEEDS / "d4_M108.txt", 4)
    base = [list(p) for p in pts4]
    r0 = verify_discrete_witness(make_fixture("seed-d4-full", 4, base))
    expect("full d4 seed as witness passes", r0["pass"] is True and len(bad4) == 0)
    conflict_pt = [1, 0, 0, 5]
    expect("mutation point not already in d4 seed", tuple(conflict_pt) not in set(pts4))
    r = verify_discrete_witness(make_fixture("bad-d4-seed-plus-neighbour", 4, base + [conflict_pt]))
    expect("d4 seed + near neighbour fails", r["pass"] is False)
    expect(
        "d4 seed + near neighbour both methods fail",
        r["methods"]["bitmask"]["status"] == "fail"
        and r["methods"]["direct_chebyshev"]["status"] == "fail",
    )
    expect("d4 seed + near neighbour direct conflict_pairs >= 1", r["methods"]["direct_chebyshev"]["conflict_pairs"] >= 1)
    expect(
        "d4 seed + near neighbour conflict involves the added point",
        any(
            c["i"] == len(base) or c["j"] == len(base)
            for c in r["methods"]["direct_chebyshev"]["first_conflicts"]
        ),
    )

    n_fail = len(failures)
    print("SELFTEST SUMMARY: %d checks, %d failures" % (len(checks), n_fail))
    result = {
        "agent": "lq-p1-w22",
        "selftest_utc": utc_now(),
        "n_checks": len(checks),
        "n_failures": n_fail,
        "all_ok": n_fail == 0,
        "failures": failures,
        "checks": checks,
    }
    (HERE / "selftest_result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if n_fail:
        sys.exit(1)
    return result


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description="Standalone exact discrete Z7^d witness verifier / Pod-1 audit")
    ap.add_argument("--selftest", action="store_true", help="run deterministic self-tests")
    ap.add_argument("--seeds", action="store_true", help="verify all five read-only seeds")
    ap.add_argument("--scan-pod1", action="store_true", help="scan Pod-1 agent dirs for witness_*.json and verify")
    ap.add_argument("--witness", type=str, default=None, help="verify a single discrete witness JSON file")
    ap.add_argument("--seed", type=str, default=None, help="verify a single seed .txt file")
    ap.add_argument("--d", type=int, default=None, help="dimension for --seed")
    ap.add_argument("--expect-m", type=int, default=None, help="expected M for --seed")
    args = ap.parse_args(argv)

    did = False
    if args.selftest:
        did = True
        selftest()
    if args.seeds:
        did = True
        run_seeds()
    if args.scan_pod1:
        did = True
        scan_pod1()
    if args.witness:
        did = True
        p = Path(args.witness)
        raw = p.read_bytes()
        digest = sha256_bytes(raw)
        obj = json.loads(raw.decode("utf-8"))
        r = verify_discrete_witness(obj, source_path=str(p), file_sha256=digest)
        r["sha256"] = digest
        print(json.dumps(r, indent=2))
    if args.seed:
        did = True
        p = Path(args.seed)
        d = args.d
        if d is None:
            pts, d, bad, raw = parse_seed_file(p, None)
        r = verify_one_seed(p, d, args.expect_m)
        print(json.dumps(r, indent=2))
    if not did:
        ap.print_help()
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
