#!/usr/bin/env python3
"""Round-2 Pod-3 fast exact d=6 discrete verifier / red-team harness (lq-p3-w22).

Pure-stdlib, deterministic.  Two independent exact zero-conflict methods for
Z_7^6 witnesses:
  Method A: ambient center bitset over all 7^6 = 117649 cells; for every center
            x in S build its closed cyclic box x + {-1,0,1}^6 and assert
            (S & box(x)) == {x}.  Closed boxes of valid centers may overlap;
            only centers are forbidden inside another center's box.
  Method B: literal direct pairwise cyclic-Chebyshev loop over all pairs,
            exact distance histogram for distances 0..3; zero-conflict means
            no pair at distance <= 1.

Also: strict schema checks, sha256 reporting, exact integer baseline compare,
shared verifier `checks/verify_lower_and_quantum.py --witness PATH` invocation,
selftests with valid/invalid fixtures, base M1119/M1120 verification and a scan
of all JSON files under runs/round2/pod3_d6_support/agents/ existing at run time.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from decimal import Decimal, getcontext
from pathlib import Path

AGENT_NAME = "lq-p3-w22"
POD_NAME = "pod3_d6_support"
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16
BASELINE_STR = "3.2588407547461085"
D_FIXED = 6
CELLS = 7 ** D_FIXED  # 117649
PYTHON_BIN = "/opt/homebrew/opt/python@3.15/bin/python3"

HERE = Path(__file__).resolve().parent
AGENTS_ROOT = HERE.parent
POD3_ROOT = AGENTS_ROOT.parent
CAMPAIGN_ROOT = POD3_ROOT.parents[2]
SEEDS_ROOT = CAMPAIGN_ROOT / "seeds"
CHECKS_SCRIPT = CAMPAIGN_ROOT / "checks" / "verify_lower_and_quantum.py"
COMMON_BASE = POD3_ROOT / "common" / "base"
SHARED_DIR = HERE / "shared_verifier"

INT_RE = re.compile(r"^[+-]?[0-9]+$")
OFFSETS_6 = list(itertools.product((-1, 0, 1), repeat=D_FIXED))
DIST7 = [[min(abs(a - b), 7 - abs(a - b)) for b in range(7)] for a in range(7)]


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


def encode_d6(p) -> int:
    idx = 0
    mul = 1
    for i in range(D_FIXED):
        idx += p[i] * mul
        mul *= 7
    return idx


def decode_d6(idx: int) -> list[int]:
    out = []
    for _ in range(D_FIXED):
        out.append(idx % 7)
        idx //= 7
    return out


BASELINE_SIXTH_DEN = 10 ** (16 * D_FIXED)
BASELINE_SIXTH_NUM = BASELINE_NUM ** D_FIXED
BASELINE_THRESHOLD_M = BASELINE_SIXTH_NUM // BASELINE_SIXTH_DEN + 1


def baseline_compare(M: int) -> dict:
    lhs = int(M) * (10 ** (16 * D_FIXED))
    rhs = BASELINE_SIXTH_NUM
    delta = lhs - rhs
    getcontext().prec = 50
    root_disp = str((Decimal(int(M)).ln() / Decimal(D_FIXED)).exp())
    return {
        "baseline": {"numerator": BASELINE_NUM, "denominator": BASELINE_DEN, "decimal": BASELINE_STR},
        "d": D_FIXED,
        "M": int(M),
        "inequality": "M * 10^(16*6) > 32588407547461085^6",
        "lhs_integer": str(lhs),
        "rhs_integer": str(rhs),
        "delta_lhs_minus_rhs": str(delta),
        "beats_baseline": bool(delta > 0),
        "equal_to_baseline": bool(delta == 0),
        "minimal_integer_M_to_beat_baseline": BASELINE_THRESHOLD_M,
        "root_M_decimal_display_only": root_disp,
        "root_M_float_display_only": float(M) ** (1.0 / 6.0),
    }


def _error(errors, code, message, **ctx):
    item = {"code": code, "message": message}
    item.update(ctx)
    errors.append(item)


def method_a_center_bitset(coords) -> dict:
    """Exact center-bitset closed-box test: for every x in S, (S & box(x)) == {x}."""
    t0 = time.perf_counter()
    M = len(coords)
    S = 0
    for p in coords:
        S |= 1 << encode_d6(p)
    distinct_bits = S.bit_count()
    conflict_centers = 0
    total_extra_center_hits = 0
    examples = []
    for j, p in enumerate(coords):
        self_idx = encode_d6(p)
        box = 0
        for delta in OFFSETS_6:
            q = [(p[i] + delta[i]) % 7 for i in range(D_FIXED)]
            box |= 1 << encode_d6(q)
        inter = S & box
        extras = inter.bit_count() - 1
        if inter != (1 << self_idx) or extras != 0:
            conflict_centers += 1
            total_extra_center_hits += max(extras, 0)
            if len(examples) < 5:
                others = inter & ~(1 << self_idx)
                if others:
                    k = (others & -others).bit_length() - 1
                    examples.append({"indices": [j, k], "points": [list(p), decode_d6(k)]})
                else:
                    examples.append({"indices": [j], "points": [list(p)], "note": "center missing/duplicate"})
    elapsed = time.perf_counter() - t0
    return {
        "method": "center_bitset_closed_box_marking_7^6",
        "ambient_cells": CELLS,
        "popcount_S": distinct_bits,
        "expected_popcount_S": M,
        "distinct_ok": bool(distinct_bits == M),
        "conflict_centers": conflict_centers,
        "conflict_pairs_from_centers": total_extra_center_hits // 2,
        "conflict_examples": examples,
        "zero_conflict": bool(distinct_bits == M and conflict_centers == 0 and total_extra_center_hits == 0),
        "seconds": round(elapsed, 6),
    }


def method_b_direct_pairwise(coords) -> dict:
    """Exact literal direct pairwise cyclic-Chebyshev loop with distance histogram."""
    t0 = time.perf_counter()
    M = len(coords)
    counts = [0, 0, 0, 0]
    examples = []
    for a in range(M):
        pa = coords[a]
        p0, p1, p2, p3, p4, p5 = pa
        for b in range(a + 1, M):
            pb = coords[b]
            mx = DIST7[p0][pb[0]]
            if mx < 3:
                v = DIST7[p1][pb[1]]
                if v > mx:
                    mx = v
            if mx < 3:
                v = DIST7[p2][pb[2]]
                if v > mx:
                    mx = v
            if mx < 3:
                v = DIST7[p3][pb[3]]
                if v > mx:
                    mx = v
            if mx < 3:
                v = DIST7[p4][pb[4]]
                if v > mx:
                    mx = v
            if mx < 3:
                v = DIST7[p5][pb[5]]
                if v > mx:
                    mx = v
            counts[mx] += 1
            if mx <= 1 and len(examples) < 5:
                examples.append({"indices": [a, b], "points": [list(pa), list(pb)], "cyclic_chebyshev": mx})
    elapsed = time.perf_counter() - t0
    min_distance = next((t for t in range(4) if counts[t] > 0), None)
    return {
        "method": "literal_direct_pairwise_cyclic_chebyshev",
        "pairs_total": M * (M - 1) // 2,
        "pairs_at_distance": {str(t): counts[t] for t in range(4)},
        "conflict_pairs_distance_le_1": counts[0] + counts[1],
        "min_cyclic_chebyshev_distance": min_distance,
        "conflict_examples_indices_points": examples,
        "zero_conflict": bool(counts[0] + counts[1] == 0),
        "seconds": round(elapsed, 6),
    }


def _extract_coords(points, errors):
    if not isinstance(points, list):
        _error(errors, "points_not_list", "points must be a JSON list")
        return None
    bad_len = []
    bad_type = []
    bad_range = []
    parsed = []
    for idx, p in enumerate(points):
        if not isinstance(p, list):
            _error(errors, "point_not_list", f"point {idx} is not a list", index=idx)
            bad_type.append(idx)
            continue
        if len(p) != D_FIXED:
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
        _error(errors, "point_wrong_length", f"{len(bad_len)} point(s) have length != 6", examples=bad_len[:5])
    if bad_type:
        _error(errors, "coordinate_not_integer", f"{len(bad_type)} coordinate(s) are not integers", examples=bad_type[:5])
    if bad_range:
        _error(errors, "coordinate_out_of_range", f"{len(bad_range)} coordinate(s) outside 0..6", examples=bad_range[:5])
    if bad_len or bad_type or bad_range or len(parsed) != len(points):
        return None
    return parsed


def verify_discrete_d6(payload, *, label=None, source_name=None) -> dict:
    wall0 = time.perf_counter()
    errors = []
    result = {
        "label": label, "source_name": source_name,
        "witness_id": None, "kind": None, "d": None, "claimed_M": None,
        "len_points": None, "M": None, "valid": False, "errors": errors,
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
    result.update({"witness_id": wid, "kind": kind, "d": d_raw, "claimed_M": claimed_M})
    if isinstance(points, list):
        result["len_points"] = len(points)
    if not isinstance(wid, str) or not wid:
        _error(errors, "missing_or_invalid_witness_id", "witness_id must be a nonempty string")
    if kind != "discrete_z7":
        _error(errors, "wrong_kind", f"expected kind 'discrete_z7', got {kind!r}")
    if not isinstance(d_raw, int) or isinstance(d_raw, bool) or d_raw != D_FIXED:
        _error(errors, "wrong_d", f"expected d == 6, got {d_raw!r}")
    M_ok = isinstance(claimed_M, int) and not isinstance(claimed_M, bool) and claimed_M >= 0
    if not M_ok:
        _error(errors, "invalid_claimed_M", f"claimed_M must be a nonnegative integer, got {claimed_M!r}")
    if not isinstance(points, list):
        _error(errors, "points_not_list", "points must be a JSON list")
        points = None
    if points is not None and M_ok and len(points) != claimed_M:
        _error(errors, "claimed_M_mismatch",
               f"claimed_M={claimed_M} != len(points)={len(points)}",
               claimed_M=claimed_M, len_points=len(points))

    coords = _extract_coords(points, errors) if points is not None else None
    result["schema_ok_for_coordinate_checks"] = coords is not None
    if coords is not None:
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
        A = method_a_center_bitset(coords)
        B = method_b_direct_pairwise(coords)
        result["checks"] = {"method_a": A, "method_b": B,
                            "methods_agree": bool(A["zero_conflict"] == B["zero_conflict"])}
        result["timings_seconds"] = {"method_a": A["seconds"], "method_b": B["seconds"]}
        if not A["zero_conflict"]:
            _error(errors, "conflict_method_a",
                   f"method A found {A['conflict_centers']} center(s) whose closed box contains another center or duplicate",
                   examples=A["conflict_examples"])
        if not B["zero_conflict"]:
            _error(errors, "conflict_method_b",
                   f"method B found {B['conflict_pairs_distance_le_1']} conflicting pair(s) at cyclic Chebyshev <= 1",
                   examples=B["conflict_examples_indices_points"],
                   pairs_at_distance=B["pairs_at_distance"])
        if A["zero_conflict"] != B["zero_conflict"]:
            _error(errors, "method_disagreement", "method A and method B disagree")
        result["min_cyclic_chebyshev_distance"] = B["min_cyclic_chebyshev_distance"]
        result["pairs_at_distance"] = B["pairs_at_distance"]
        result["baseline_comparison"] = baseline_compare(M)
        result["beats_baseline"] = result["baseline_comparison"]["beats_baseline"]
        result["valid"] = bool(not errors and A["zero_conflict"] and B["zero_conflict"] and distinct)
    else:
        result["valid"] = False
    result["errors_count"] = len(errors)
    result["timing_seconds"] = round(time.perf_counter() - wall0, 6)
    return result


# ---------------------------------------------------------------------------
# shared verifier invocation
# ---------------------------------------------------------------------------

def run_shared_verifier(witness_path: Path, tag: str) -> dict:
    SHARED_DIR.mkdir(parents=True, exist_ok=True)
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", tag)[:120]
    out_json = SHARED_DIR / f"{safe}.json"
    out_log = SHARED_DIR / f"{safe}.log"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [PYTHON_BIN, "-B", "-W", "error", str(CHECKS_SCRIPT),
           "--witness", str(witness_path), "--json-out", str(out_json)]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, cwd=str(CAMPAIGN_ROOT), env=env,
                              capture_output=True, text=True, timeout=240)
        rc = proc.returncode
        stdout = proc.stdout
        stderr = proc.stderr
    except subprocess.TimeoutExpired as exc:
        rc = -999
        stdout = exc.stdout or ""
        stderr = (exc.stderr or "") + "\nTIMEOUT"
    elapsed = time.perf_counter() - t0
    out_log.write_text(
        f"cmd: {' '.join(cmd)}\nreturncode: {rc}\nseconds: {elapsed:.6f}\n"
        f"--- stdout ---\n{stdout}\n--- stderr ---\n{stderr}\n", encoding="utf-8")
    info = {
        "invoked": True, "command": cmd, "returncode": rc,
        "seconds": round(elapsed, 6), "json_out": str(out_json), "log": str(out_log),
        "shared_ok": None, "shared_accepted": None,
        "failed_checks": [], "summary": None, "error": None,
    }
    if out_json.exists():
        try:
            rep = json.loads(out_json.read_text(encoding="utf-8"))
            info["shared_ok"] = rep.get("ok")
            results = rep.get("results") or []
            if results:
                r0 = results[0]
                info["shared_accepted"] = r0.get("accepted")
                info["failed_checks"] = [c.get("name") for c in r0.get("checks", []) if not c.get("ok")]
                info["witness_id"] = r0.get("witness_id") or (r0.get("details") or {}).get("witness_id")
            info["summary"] = rep.get("summary")
            info["shared_version"] = rep.get("version")
        except Exception as exc:  # report parse issue only
            info["error"] = f"shared report parse error: {type(exc).__name__}: {exc}"
    else:
        info["error"] = "shared verifier did not write --json-out report"
    if rc != 0 and info["error"] is None:
        info["error"] = f"shared verifier exit code {rc}"
    return info


# ---------------------------------------------------------------------------
# base verification
# ---------------------------------------------------------------------------

def parse_seed_coords(path: Path):
    pts = []
    for ln, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if not all(INT_RE.match(x) for x in parts):
            raise ValueError(f"non-integer token line {ln}")
        pts.append([int(x) for x in parts])
    return pts


def cmd_selftest(out_dir: Path) -> int:
    cases = []

    def check_valid(name, payload):
        t0 = time.perf_counter()
        res = verify_discrete_d6(payload, label=name)
        elapsed = time.perf_counter() - t0
        ok = bool(res.get("valid"))
        cases.append({
            "name": name, "expect_valid": True, "actual_valid": bool(res.get("valid")),
            "passed": ok, "errors": [e.get("code") for e in res.get("errors", [])],
            "seconds": round(elapsed, 6),
            "detail": {k: res.get(k) for k in ("witness_id", "d", "M", "min_cyclic_chebyshev_distance",
                                               "pairs_at_distance", "beats_baseline")},
        })
        return res

    def check_invalid(name, payload, expected_codes, expect_exact_codes_any=True):
        t0 = time.perf_counter()
        res = verify_discrete_d6(payload, label=name)
        elapsed = time.perf_counter() - t0
        codes = [e.get("code") for e in res.get("errors", [])]
        ok = (not res.get("valid")) and any(c in codes for c in expected_codes)
        cases.append({
            "name": name, "expect_valid": False, "actual_valid": bool(res.get("valid")),
            "expected_error_codes_any": list(expected_codes), "actual_error_codes": codes,
            "passed": bool(ok), "seconds": round(elapsed, 6),
        })
        return res

    def disc(wid, points, d=6, claimed_M=None, kind="discrete_z7"):
        return {
            "witness_id": wid, "kind": kind, "d": d,
            "claimed_M": len(points) if claimed_M is None else claimed_M,
            "points": points,
            "source": {"pod": POD_NAME, "agent": AGENT_NAME, "method": "selftest fixture"},
            "notes": "selftest fixture; not a record",
        }

    # valid fixtures: base M1120, M1119, seed d6 M1118
    for fname, expM in (("witness_d6_M1120.json", 1120), ("witness_d6_M1119.json", 1119)):
        p = COMMON_BASE / fname
        obj = json.loads(p.read_text(encoding="utf-8"))
        res = check_valid(f"base_{fname}", obj)
        if res.get("M") != expM:
            cases[-1]["passed"] = False
            cases[-1]["errors"].append(f"M mismatch {res.get('M')} != {expM}")
    seed_pts = parse_seed_coords(SEEDS_ROOT / "d6_M1118.txt")
    res_seed = check_valid("seed_d6_M1118", disc("st-seed-d6-M1118", seed_pts))
    if res_seed.get("M") != 1118:
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("seed M != 1118")

    z0 = [0, 0, 0, 0, 0, 0]
    # valid boundary separation exactly 2 in one coordinate
    r = check_valid("valid_boundary_distance2", disc("st-valid-b2", [z0, [2, 0, 0, 0, 0, 0]]))
    if r.get("min_cyclic_chebyshev_distance") != 2:
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("expected min distance 2")
    # difference 5 mod 7 == distance 2 (not a conflict)
    r = check_valid("valid_distance5mod7_not_conflict", disc("st-valid-d5", [z0, [5, 0, 0, 0, 0, 0]]))
    if r.get("min_cyclic_chebyshev_distance") != 2:
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("expected min distance 2")
    # valid small multi-point with distances 2 and 3 mixed
    check_valid("valid_small_mixed_4pts",
                disc("st-valid-4", [z0, [2, 2, 2, 2, 2, 2], [4, 0, 0, 0, 0, 0], [0, 4, 0, 0, 0, 0]]))

    # invalid fixtures
    check_invalid("invalid_duplicate_point",
                  disc("st-bad-dup", [z0, [2, 0, 0, 0, 0, 0], z0]), ["duplicate_point"])
    r = check_invalid("invalid_near_conflict_6mod7_one_coord",
                      disc("st-bad-near", [z0, [6, 0, 0, 0, 0, 0]]),
                      ["conflict_method_a", "conflict_method_b"])
    if r["checks"]["method_b"]["pairs_at_distance"]["1"] != 1:
        cases[-1]["passed"] = False
        cases[-1]["errors"].append("expected exactly 1 pair at distance 1")
    check_invalid("invalid_conflict_all_dims_diagonal",
                  disc("st-bad-diag", [z0, [1, 1, 1, 1, 1, 1]]),
                  ["conflict_method_a", "conflict_method_b"])
    check_invalid("invalid_conflict_one_coord_zero_rest",
                  disc("st-bad-one", [z0, [0, 0, 0, 0, 0, 1]]),
                  ["conflict_method_a", "conflict_method_b"])
    # duplicate plus conflict reported together
    check_invalid("invalid_duplicate_with_conflict",
                  disc("st-bad-dupc", [z0, z0, [1, 0, 0, 0, 0, 0]]),
                  ["duplicate_point", "conflict_method_b"])
    check_invalid("invalid_coordinate_7_out_of_range",
                  disc("st-bad-c7", [z0, [7, 0, 0, 0, 0, 0]]), ["coordinate_out_of_range"])
    check_invalid("invalid_coordinate_8_out_of_range",
                  disc("st-bad-c8", [z0, [0, 8, 0, 0, 0, 0]]), ["coordinate_out_of_range"])
    check_invalid("invalid_coordinate_negative",
                  disc("st-bad-cneg", [z0, [0, 0, 0, 0, 0, -1]]), ["coordinate_out_of_range"])
    check_invalid("invalid_claimed_M_mismatch_too_high",
                  disc("st-bad-M", [[0, 0, 0, 0, 0, 0], [2, 0, 0, 0, 0, 0]], claimed_M=3),
                  ["claimed_M_mismatch"])
    check_invalid("invalid_claimed_M_mismatch_zero",
                  disc("st-bad-M0", [[0, 0, 0, 0, 0, 0]], claimed_M=0), ["claimed_M_mismatch"])
    check_invalid("invalid_non_integer_coord_float",
                  disc("st-bad-float", [z0, [1.5, 0, 0, 0, 0, 0]]), ["coordinate_not_integer"])
    check_invalid("invalid_non_integer_coord_string",
                  disc("st-bad-str", [z0, ["2", 0, 0, 0, 0, 0]]), ["coordinate_not_integer"])
    check_invalid("invalid_non_integer_coord_bool",
                  disc("st-bad-bool", [z0, [True, 0, 0, 0, 0, 0]]), ["coordinate_not_integer"])
    check_invalid("invalid_point_wrong_length_short",
                  disc("st-bad-len5", [z0, [2, 0, 0, 0, 0]]), ["point_wrong_length"])
    check_invalid("invalid_point_wrong_length_long",
                  disc("st-bad-len7", [z0, [2, 0, 0, 0, 0, 0, 0]]), ["point_wrong_length"])
    check_invalid("invalid_wrong_d_d5",
                  disc("st-bad-d5", [[0, 0, 0, 0, 0], [2, 0, 0, 0, 0]], d=5), ["wrong_d"])
    check_invalid("invalid_wrong_d_d7",
                  disc("st-bad-d7", [[0, 0, 0, 0, 0, 0, 0], [2, 0, 0, 0, 0, 0, 0]], d=7), ["wrong_d"])
    check_invalid("invalid_wrong_kind",
                  disc("st-bad-kind", [z0], kind="continuous_torus"), ["wrong_kind"])
    check_invalid("invalid_points_not_list",
                  {"witness_id": "st-bad-pl", "kind": "discrete_z7", "d": 6, "claimed_M": 1, "points": "bad"},
                  ["points_not_list"])
    check_invalid("invalid_missing_witness_id",
                  {"witness_id": "", "kind": "discrete_z7", "d": 6, "claimed_M": 1, "points": [z0]},
                  ["missing_or_invalid_witness_id"])
    check_invalid("invalid_boolean_claimed_M",
                  disc("st-bad-boolM", [z0], claimed_M=True), ["invalid_claimed_M"])

    # baseline/threshold sanity: exact integer comparisons
    ok_base = (baseline_compare(1120)["beats_baseline"] is False
               and baseline_compare(1198)["beats_baseline"] is True
               and baseline_compare(1197)["beats_baseline"] is False
               and BASELINE_THRESHOLD_M == 1198)
    cases.append({"name": "baseline_threshold_exact_1198", "expect_valid": True,
                  "actual_valid": bool(ok_base), "passed": bool(ok_base),
                  "minimal_integer_M_to_beat_baseline": BASELINE_THRESHOLD_M})

    n_pass = sum(1 for c in cases if c["passed"])
    n_fail = len(cases) - n_pass
    summary = {
        "generated_at_utc": utc_now(), "agent": AGENT_NAME, "pod": POD_NAME,
        "verifier": "d6_verify_r2.py",
        "verifier_sha256": sha256_file(Path(__file__)),
        "total_cases": len(cases), "passed": n_pass, "failed": n_fail,
        "all_passed": n_fail == 0, "cases": cases,
    }
    lines = []
    for c in cases:
        status = "PASS" if c["passed"] else "FAIL"
        extra = ""
        if c.get("errors"):
            extra = f" codes={c['errors']}"
        elif c.get("actual_error_codes"):
            extra = f" codes={c['actual_error_codes']}"
        lines.append(f"[{status}] {c['name']}{extra}")
    lines.append(f"SUMMARY total={len(cases)} passed={n_pass} failed={n_fail} all_passed={n_fail == 0}")
    text = "\n".join(lines) + "\n\n" + json.dumps(summary, indent=2) + "\n"
    (out_dir / "selftest_output.txt").write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return 0 if n_fail == 0 else 1


def verify_base_file(path: Path, tag: str, expected_sha: str | None) -> dict:
    raw = path.read_bytes()
    actual_sha = sha256_bytes(raw)
    try:
        obj = json.loads(raw.decode("utf-8"))
        parse_error = None
    except Exception as exc:
        obj = None
        parse_error = f"{type(exc).__name__}: {exc}"
    res = {"path": str(path), "tag": tag, "bytes": len(raw), "sha256": actual_sha,
           "expected_sha256": expected_sha,
           "sha256_matches_expected": (actual_sha == expected_sha) if expected_sha else None,
           "mtime_utc": datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
           "parse_error": parse_error}
    if parse_error is not None:
        res["verification"] = {"valid": False, "errors": [{"code": "payload_not_object", "message": parse_error}]}
        res["shared_verifier"] = None
        return res
    v = verify_discrete_d6(obj, label=tag, source_name=str(path))
    v["file_sha256"] = actual_sha
    res["verification"] = v
    res["witness_id"] = obj.get("witness_id") if isinstance(obj, dict) else None
    res["shared_verifier"] = run_shared_verifier(path, tag)
    res["agreement_own_vs_shared"] = (
        bool(v.get("valid")) == bool(res["shared_verifier"].get("shared_accepted"))
        if res["shared_verifier"].get("shared_accepted") is not None else None)
    return res


def cmd_base(out_dir: Path | None = None) -> dict:
    out_dir = out_dir or HERE
    specs = [("witness_d6_M1119.json", "base_M1119",
              "53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e", 1119),
             ("witness_d6_M1120.json", "base_M1120",
              "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7", 1120)]
    entries = []
    for fname, tag, exp_sha, exp_M in specs:
        p = COMMON_BASE / fname
        if not p.exists():
            entries.append({"path": str(p), "tag": tag, "exists": False,
                            "verification": {"valid": False, "errors": [{"code": "missing_file", "message": str(p)}]}})
            continue
        e = verify_base_file(p, tag, exp_sha)
        e["exists"] = True
        e["expected_M"] = exp_M
        e["M_matches_expected"] = bool((e.get("verification") or {}).get("M") == exp_M)
        entries.append(e)
    report = {
        "generated_at_utc": utc_now(), "agent": AGENT_NAME, "pod": POD_NAME,
        "verifier": "d6_verify_r2.py", "verifier_sha256": sha256_file(Path(__file__)),
        "baseline": {"decimal": BASELINE_STR, "exact": f"{BASELINE_NUM}/{BASELINE_DEN}"},
        "baseline_exact_sixth_root_threshold": {
            "minimal_integer_M": BASELINE_THRESHOLD_M,
            "baseline_sixth_power_numerator": str(BASELINE_SIXTH_NUM),
            "baseline_sixth_power_denominator": str(BASELINE_SIXTH_DEN),
            "note": "least M with M*10^96 > 32588407547461085^6",
        },
        "common_base": entries,
        "summary": {
            "total": len(entries),
            "own_valid": sum(1 for e in entries if (e.get("verification") or {}).get("valid")),
            "shared_accepted": sum(1 for e in entries if (e.get("shared_verifier") or {}).get("shared_accepted")),
            "sha256_matches": sum(1 for e in entries if e.get("sha256_matches_expected")),
            "M_all_match_expected": all(e.get("M_matches_expected") for e in entries),
        },
    }
    (out_dir / "base_verification.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def iter_json_files(root: Path):
    files = [p for p in root.rglob("*.json") if p.is_file()]
    files.sort(key=lambda p: str(p))
    return files


def cmd_scan(out_dir: Path | None = None, agents_root: Path | None = None) -> dict:
    out_dir = out_dir or HERE
    agents_root = agents_root or AGENTS_ROOT
    t_all = time.perf_counter()
    records = []
    verdicts = []
    parse_errors = []
    counts = {"total_json_files": 0, "witness_json_total": 0, "witnesses_valid": 0,
              "witnesses_invalid": 0, "non_witness_json": 0, "json_parse_errors": 0,
              "shared_invoked": 0, "shared_accepted": 0, "disagreements_own_vs_shared": 0}
    baseline_beating = []
    new_intermediate = []
    best_valid_M = None
    best_valid_record = None
    for p in iter_json_files(agents_root):
        counts["total_json_files"] += 1
        rel = str(p.relative_to(agents_root))
        st = p.stat()
        raw = p.read_bytes()
        sha = sha256_bytes(raw)
        rec = {"relative_path": rel, "path": str(p), "size_bytes": st.st_size,
               "mtime_utc": datetime.fromtimestamp(st.st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
               "mtime_ns": st.st_mtime_ns, "sha256": sha}
        try:
            payload = json.loads(raw.decode("utf-8"))
        except Exception as exc:
            counts["json_parse_errors"] += 1
            rec["classification"] = "json_parse_error"
            rec["parse_error"] = f"{type(exc).__name__}: {exc}"
            parse_errors.append({"relative_path": rel, "sha256": sha, "error": rec["parse_error"]})
            records.append(rec)
            continue
        looks_disc = (isinstance(payload, dict) and payload.get("kind") == "discrete_z7"
                      and "points" in payload)
        if not looks_disc:
            counts["non_witness_json"] += 1
            rec["classification"] = "non_witness_json"
            if isinstance(payload, dict):
                rec["top_level_keys"] = sorted(payload.keys())[:30]
                if payload.get("kind") is not None:
                    rec["kind"] = payload.get("kind")
            records.append(rec)
            continue
        counts["witness_json_total"] += 1
        tag = "scan_" + rel.replace("/", "__").replace(".json", "")
        v = verify_discrete_d6(payload, label=rel, source_name=str(p))
        v["file_sha256"] = sha
        shared = run_shared_verifier(p, tag)
        counts["shared_invoked"] += 1
        if shared.get("shared_accepted"):
            counts["shared_accepted"] += 1
        agree = (bool(v.get("valid")) == bool(shared.get("shared_accepted"))
                 if shared.get("shared_accepted") is not None else None)
        if agree is False:
            counts["disagreements_own_vs_shared"] += 1
        M = v.get("M")
        if v.get("valid"):
            counts["witnesses_valid"] += 1
            if M is not None and (best_valid_M is None or M > best_valid_M):
                best_valid_M = M
                best_valid_record = {"relative_path": rel, "sha256": sha, "witness_id": v.get("witness_id"), "M": M}
            if v.get("beats_baseline"):
                verdict = "baseline_beating_candidate_requires_sync_confirmation"
                baseline_beating.append({"relative_path": rel, "sha256": sha, "witness_id": v.get("witness_id"),
                                         "M": M, "baseline_comparison": v.get("baseline_comparison"),
                                         "shared_verifier_accepted": shared.get("shared_accepted")})
            elif isinstance(M, int) and M > 1120:
                verdict = "new_intermediate_record_above_M1120"
                new_intermediate.append({"relative_path": rel, "sha256": sha, "witness_id": v.get("witness_id"),
                                         "M": M, "shared_verifier_accepted": shared.get("shared_accepted"),
                                         "beats_baseline": False})
            elif M == 1120:
                verdict = "valid_matches_common_base_M1120_not_new"
            elif M == 1119:
                verdict = "valid_matches_common_base_M1119_not_new"
            else:
                verdict = "valid_below_M1119"
        else:
            counts["witnesses_invalid"] += 1
            verdict = "rejected_invalid"
        rec["classification"] = "witness_valid" if v.get("valid") else "witness_invalid"
        rec["verification"] = v
        rec["shared_verifier"] = shared
        rec["agreement_own_vs_shared"] = agree
        rec["candidate_verdict"] = verdict
        records.append(rec)
        verdicts.append({"relative_path": rel, "sha256": sha, "witness_id": v.get("witness_id"),
                         "d": v.get("d"), "claimed_M": v.get("claimed_M"), "M": M,
                         "own_valid": bool(v.get("valid")), "shared_accepted": shared.get("shared_accepted"),
                         "agreement": agree, "beats_baseline": v.get("beats_baseline"),
                         "verdict": verdict,
                         "own_error_codes": [e.get("code") for e in v.get("errors", [])],
                         "shared_failed_checks": shared.get("failed_checks", [])})
    report = {
        "generated_at_utc": utc_now(), "agent": AGENT_NAME, "pod": POD_NAME,
        "verifier": "d6_verify_r2.py", "verifier_sha256": sha256_file(Path(__file__)),
        "agents_root": str(agents_root),
        "scan_seconds": round(time.perf_counter() - t_all, 6),
        "baseline": {"decimal": BASELINE_STR, "exact": f"{BASELINE_NUM}/{BASELINE_DEN}"},
        "baseline_exact_sixth_root_threshold": {
            "minimal_integer_M": BASELINE_THRESHOLD_M,
            "baseline_sixth_power_numerator": str(BASELINE_SIXTH_NUM),
            "baseline_sixth_power_denominator": str(BASELINE_SIXTH_DEN),
        },
        "convention": "d=6 zero-conflict = pairwise cyclic Chebyshev >= 2; closed radius-1 boxes may overlap; "
                      "method A tests center bitset closed boxes; method B literal direct pairwise",
        "summary": counts,
        "best_valid_M": best_valid_M,
        "best_valid_record": best_valid_record,
        "new_intermediate_records_M_gt_1120": new_intermediate,
        "baseline_beating_valid_witnesses_M_ge_1198": baseline_beating,
        "json_parse_errors": parse_errors,
        "candidate_verdicts": verdicts,
        "records": records,
    }
    (out_dir / "verification_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    (out_dir / "candidate_verdicts.json").write_text(json.dumps({
        "generated_at_utc": report["generated_at_utc"], "agent": AGENT_NAME, "pod": POD_NAME,
        "verifier_sha256": report["verifier_sha256"],
        "summary": counts, "best_valid_M": best_valid_M,
        "new_intermediate_records_M_gt_1120": new_intermediate,
        "baseline_beating_valid_witnesses_M_ge_1198": baseline_beating,
        "candidate_verdicts": verdicts,
    }, indent=2) + "\n", encoding="utf-8")
    return report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Round-2 fast exact d=6 discrete verifier (lq-p3-w22)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--base", action="store_true")
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--out-dir", default=str(HERE))
    ap.add_argument("--agents-root", default=str(AGENTS_ROOT))
    args = ap.parse_args(argv)
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    ran = False
    rc = 0
    if args.selftest or args.all:
        ran = True
        rc = cmd_selftest(out_dir)
        if rc != 0:
            return rc
    if args.base or args.all:
        ran = True
        rep = cmd_base(out_dir)
        print(f"[base] {rep['summary']}")
    if args.scan or args.all:
        ran = True
        rep = cmd_scan(out_dir, Path(args.agents_root).resolve())
        print(f"[scan] {rep['summary']} best_valid_M={rep['best_valid_M']} "
              f"new_M_gt_1120={len(rep['new_intermediate_records_M_gt_1120'])} "
              f"baseline_beating={len(rep['baseline_beating_valid_witnesses_M_ge_1198'])}")
    if not ran:
        ap.print_help()
        return 2
    return rc


if __name__ == "__main__":
    sys.exit(main())
