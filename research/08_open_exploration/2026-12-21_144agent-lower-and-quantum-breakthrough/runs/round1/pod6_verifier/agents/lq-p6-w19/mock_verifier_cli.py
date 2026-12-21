#!/opt/homebrew/opt/python@3.15/bin/python3
"""MOCK CLI prototype of the w19 verifier contract (Pod-6 worker lq-p6-w19).

THIS IS NOT THE SHARED VERIFIER.  The authoritative script is
``checks/verify_lower_and_quantum.py`` (owned by the Pod-6 lead).  This file is
a tiny, dependency-free mock that pins down the proposed command-line surface,
exit codes, deterministic JSON result document, sync-gated discovery, and the
manifest envelope fields.  Discrete/torus single-file modes perform real exact
checks (intended for small fixtures only); Pod-4/Pod-5 modes perform
*structural contract* checks on the manifest envelope, not the SDP/Lean
mathematics.

See CLI_CONTRACT.md, MANIFEST_SCHEMAS.md, and schema/result.schema.json.
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import itertools
import json
import math
import os
import re
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

# ---------------------------------------------------------------------------
# Contract constants
# ---------------------------------------------------------------------------
RESULT_SCHEMA = "lq-breakthrough.verifier.result.v1"
CONTRACT_VERSION = "lq-breakthrough.verifier.contract.w19-1"
VERIFIER_NAME = "mock_verifier_cli.py"
POD4_SCHEMA = "lq-breakthrough.pod4.manifest.v1"
POD5_SCHEMA = "lq-breakthrough.pod5.manifest.v1"

CERTIFIED_BASELINE_DECIMAL = "3.2588407547461085"
CERTIFIED_BASELINE = Fraction(CERTIFIED_BASELINE_DECIMAL)
CERTIFIED_BASELINE_FRACTION = f"{CERTIFIED_BASELINE.numerator}/{CERTIFIED_BASELINE.denominator}"
HALF7 = Fraction(7, 2)

EXIT_OK = 0
EXIT_VERIFY_FAILED = 1
EXIT_USAGE = 2
EXIT_INPUT_ERROR = 3
EXIT_NOTHING_FOUND = 4
EXIT_INTERNAL_ERROR = 5

STATUS_BY_EXIT = {
    EXIT_OK: "pass",
    EXIT_VERIFY_FAILED: "fail",
    EXIT_USAGE: "usage_error",
    EXIT_INPUT_ERROR: "input_error",
    EXIT_NOTHING_FOUND: "nothing_found",
    EXIT_INTERNAL_ERROR: "internal_error",
}

DEFAULT_MAX_REPORT = 200

# Canonical Round-1 pod directories.  Discovery is restricted to these five
# subtrees and each is admitted only after the root signals the hard sync.
POD_CANONICAL = {
    "pod1": "runs/round1/pod1_lower_records",
    "pod2": "runs/round1/pod2_torus_highd",
    "pod3": "runs/round1/pod3_blowup",
    "pod4": "runs/round1/pod4_quantum_alpha",
    "pod5": "runs/round1/pod5_lean",
}
POD_NAMES = tuple(v.rsplit("/", 1)[-1] for v in POD_CANONICAL.values())
POD_ALIASES = {v: k for k, v in POD_CANONICAL.items()}
POD_ALIASES.update({v.rsplit("/", 1)[-1]: k for k, v in POD_CANONICAL.items()})

KINDS = (
    "discrete_z7",
    "continuous_torus",
    "pod4_upper",
    "pod4_lower",
    "pod4_manifest_unclassified",
    "pod5_lean",
    "unparseable_json",
)

SKIP_DIR_NAMES = frozenset(
    {
        "__pycache__",
        ".git",
        ".mypy_cache",
        ".pytest_cache",
        ".ipynb_checkpoints",
        "scratch",
        "tmp",
    }
)
CANDIDATE_BASENAMES = frozenset({"manifest.json", "lean_manifest.json"})
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
POD4_GOOD_STATUSES = frozenset({"optimal", "solved"})
_RAT_RE = re.compile(r"^-?\d+(?:/\d+)?$")
_SHA_RE = re.compile(r"^[0-9a-f]{64}$")
_SORRY_RE = re.compile(r"\b(sorry|admit)\b")


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
class UsageError(Exception):
    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code
        self.message = message


class _Parser(argparse.ArgumentParser):
    """ArgumentParser that raises instead of printing to stderr + exiting."""

    def error(self, message: str) -> None:  # type: ignore[override]
        raise UsageError("usage", message)


def canonical_text(doc: object) -> str:
    """Canonical deterministic JSON text (ASCII, sorted keys, no spaces)."""
    return (
        json.dumps(
            doc,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=True,
            allow_nan=False,
        )
        + "\n"
    )


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def short_repr(value: object, limit: int = 60) -> str:
    try:
        text = json.dumps(value, sort_keys=True, ensure_ascii=True, allow_nan=False)
    except (TypeError, ValueError):
        text = repr(value)
    if len(text) > limit:
        text = text[: limit - 3] + "..."
    return text


def is_int(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def is_finite_number(value: object) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def beats_certified_baseline(m: object, d: object) -> bool | None:
    """Exact test Fraction(m) > Fraction(baseline_decimal) ** d."""
    if not is_int(m) or not is_int(d) or int(d) < 1:
        return None
    return Fraction(int(m)) > CERTIFIED_BASELINE ** int(d)


def add_check(checks: list[dict], cid: str, passed: bool, detail: str = "") -> None:
    checks.append({"id": cid, "passed": bool(passed), "detail": str(detail)})


def make_item(
    path: str,
    kind: str,
    checks: list[dict],
    *,
    witness_id: str | None = None,
    d: int | None = None,
    claimed_m: int | None = None,
    beats: bool | None = None,
    raw: bytes | None = None,
) -> dict:
    failures = [c["id"] for c in checks if not c["passed"]]
    return {
        "path": path,
        "kind": kind,
        "status": "pass" if not failures else "fail",
        "witness_id": witness_id,
        "d": d,
        "claimed_M": claimed_m,
        "beats_certified_baseline": beats,
        "failures": failures,
        "checks": checks,
        "sha256": sha256_hex(raw) if raw is not None else None,
        "bytes": len(raw) if raw is not None else None,
    }


def _empty_kind_counts() -> dict:
    return {kind: 0 for kind in KINDS}


def base_doc(mode: str, max_report: int) -> dict:
    return {
        "schema": RESULT_SCHEMA,
        "contract_version": CONTRACT_VERSION,
        "verifier": {"name": VERIFIER_NAME, "kind": "mock_contract_prototype"},
        "mode": mode,
        "sync_attested": False,
        "status": "pass",
        "exit_code": EXIT_OK,
        "ok": True,
        "certified_baseline": {
            "decimal": CERTIFIED_BASELINE_DECIMAL,
            "fraction": CERTIFIED_BASELINE_FRACTION,
            "claim_rule": "M > baseline^d, exact Fraction comparison",
        },
        "summary": {
            "total": 0,
            "passed": 0,
            "failed": 0,
            "error_count": 0,
            "truncated": False,
            "max_report": max_report,
        },
        "counts_by_kind": _empty_kind_counts(),
        "items": [],
        "errors": [],
    }


def error_doc(mode: str, code: str, message: str, max_report: int, exit_code: int, path: str | None = None) -> dict:
    doc = base_doc(mode, max_report)
    doc["exit_code"] = exit_code
    doc["ok"] = False
    doc["status"] = STATUS_BY_EXIT[exit_code]
    err = {"code": code, "message": message}
    if path is not None:
        err["path"] = path
    doc["errors"] = [err]
    doc["summary"]["error_count"] = 1
    return doc


def _cap(n_items: int, max_report: int) -> int:
    return n_items if max_report == 0 else min(n_items, max_report)


# ---------------------------------------------------------------------------
# Exact discrete Z7^d checks (mock scale)
# ---------------------------------------------------------------------------
def _z7_index(point: tuple[int, ...]) -> int:
    idx = 0
    for coord in point:
        idx = idx * 7 + coord
    return idx


def _cyc7(delta: int) -> int:
    delta %= 7
    return min(delta, 7 - delta)


def verify_discrete(raw: bytes, display: str) -> dict:
    checks: list[dict] = []
    wid: str | None = None
    dim: int | None = None
    claimed: int | None = None

    obj: object = None
    err = None
    try:
        obj = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        err = f"{type(exc).__name__}"
    is_obj = isinstance(obj, dict)
    add_check(checks, "json_object", is_obj, "ok" if is_obj else (err or f"top-level {type(obj).__name__}"))
    if not is_obj:
        return make_item(display, "unparseable_json" if not is_obj and err else "discrete_z7", checks, raw=raw)

    assert isinstance(obj, dict)
    raw_wid = obj.get("witness_id")
    if isinstance(raw_wid, str) and raw_wid:
        wid = raw_wid
    add_check(checks, "witness_id", wid is not None, "ok" if wid is not None else "missing/non-string witness_id")

    kind_ok = obj.get("kind") == "discrete_z7"
    add_check(checks, "kind", kind_ok, f"kind={short_repr(obj.get('kind'))}")

    raw_d = obj.get("d")
    d_ok = is_int(raw_d) and 1 <= int(raw_d) <= 16
    if d_ok:
        dim = int(raw_d)
    add_check(checks, "dimension", d_ok, "ok" if d_ok else f"d={short_repr(raw_d)}")

    points = obj.get("points")
    raw_claims = obj.get("claimed_M")
    claims_int = is_int(raw_claims) and int(raw_claims) >= 0
    if claims_int:
        claimed = int(raw_claims)
    len_ok = isinstance(points, list) and claims_int and len(points) == int(raw_claims)
    add_check(
        checks,
        "claimed_M_matches_len",
        len_ok,
        "ok" if len_ok else f"claimed_M={short_repr(raw_claims)} len(points)={len(points) if isinstance(points, list) else 'n/a'}",
    )

    tuples: list[tuple[int, ...]] = []
    shape_ok = isinstance(points, list) and d_ok
    shape_detail = "ok"
    if shape_ok:
        assert isinstance(points, list) and dim is not None
        for i, point in enumerate(points):
            if not isinstance(point, list) or len(point) != dim:
                shape_ok = False
                shape_detail = f"point[{i}] is not a list of length {dim}"
                break
            vals: list[int] = []
            bad = False
            for j, x in enumerate(point):
                if not is_int(x):
                    shape_ok = False
                    shape_detail = f"point[{i}][{j}] is not an int"
                    bad = True
                    break
                if not (0 <= int(x) <= 6):
                    shape_ok = False
                    shape_detail = f"point[{i}][{j}]={x} outside [0,6]"
                    bad = True
                    break
                vals.append(int(x))
            if bad:
                break
            tuples.append(tuple(vals))
    else:
        shape_detail = "points not a list or d invalid"
    add_check(checks, "points_shape", shape_ok, shape_detail)

    if shape_ok:
        distinct_ok = len(set(tuples)) == len(tuples)
        distinct_detail = "ok" if distinct_ok else f"duplicate_count={len(tuples) - len(set(tuples))}"
    else:
        distinct_ok = False
        distinct_detail = "not_run: invalid points"
    add_check(checks, "distinct_points", distinct_ok, distinct_detail)

    # Method 1: exact big-integer bitmask.  Point -> base-7 index bit; the
    # closed cyclic Lee ball of every point must contain only that point.
    if shape_ok and dim is not None:
        bits = 0
        for t in tuples:
            bits |= 1 << _z7_index(t)
        offsets = list(itertools.product((-1, 0, 1), repeat=dim))
        bitmask_ok = True
        bitmask_detail = "ok"
        for i, t in enumerate(tuples):
            ball = 0
            for off in offsets:
                nbr = tuple((t[k] + off[k]) % 7 for k in range(dim))
                ball |= 1 << _z7_index(nbr)
            if (bits & ball).bit_count() != 1:
                bitmask_ok = False
                bitmask_detail = f"first_conflict_point={i}"
                break
        if not tuples:
            bitmask_detail = "vacuously_ok_empty"
    else:
        bitmask_ok = False
        bitmask_detail = "not_run: invalid points"
    add_check(checks, "zero_conflict_bitmask", bitmask_ok, bitmask_detail)

    # Method 2: independent direct cyclic-coordinate / Chebyshev conflict scan.
    if shape_ok and dim is not None:
        direct_ok = True
        direct_detail = "ok"
        pairs = 0
        for i in range(len(tuples)):
            for j in range(i + 1, len(tuples)):
                pairs += 1
                confusable = True
                for k in range(dim):
                    if _cyc7(tuples[i][k] - tuples[j][k]) >= 2:
                        confusable = False
                        break
                if confusable:
                    direct_ok = False
                    direct_detail = f"first_conflict_pair=[{i},{j}]"
                    break
            if not direct_ok:
                break
        if direct_ok:
            direct_detail = f"pairs_checked={pairs}"
    else:
        direct_ok = False
        direct_detail = "not_run: invalid points"
    add_check(checks, "zero_conflict_direct", direct_ok, direct_detail)

    beats = beats_certified_baseline(claimed, dim) if claimed is not None and dim is not None else None
    return make_item(display, "discrete_z7", checks, witness_id=wid, d=dim, claimed_m=claimed, beats=beats, raw=raw)


# ---------------------------------------------------------------------------
# Exact rational continuous-torus checks (mock scale)
# ---------------------------------------------------------------------------
def _parse_rational_coord(x: object) -> Fraction | None:
    if isinstance(x, bool):
        return None
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        if not _RAT_RE.match(x):
            return None
        try:
            return Fraction(x)
        except ZeroDivisionError:
            return None
    return None


def verify_torus(raw: bytes, display: str) -> dict:
    checks: list[dict] = []
    wid: str | None = None
    dim: int | None = None
    claimed: int | None = None

    obj: object = None
    err = None
    try:
        obj = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        err = f"{type(exc).__name__}"
    is_obj = isinstance(obj, dict)
    add_check(checks, "json_object", is_obj, "ok" if is_obj else (err or f"top-level {type(obj).__name__}"))
    if not is_obj:
        return make_item(display, "unparseable_json" if err else "continuous_torus", checks, raw=raw)

    assert isinstance(obj, dict)
    raw_wid = obj.get("witness_id")
    if isinstance(raw_wid, str) and raw_wid:
        wid = raw_wid
    add_check(checks, "witness_id", wid is not None, "ok" if wid is not None else "missing/non-string witness_id")

    kind_ok = obj.get("kind") == "continuous_torus"
    add_check(checks, "kind", kind_ok, f"kind={short_repr(obj.get('kind'))}")

    raw_d = obj.get("d")
    d_ok = is_int(raw_d) and 1 <= int(raw_d) <= 16
    if d_ok:
        dim = int(raw_d)
    add_check(checks, "dimension", d_ok, "ok" if d_ok else f"d={short_repr(raw_d)}")

    points = obj.get("points")
    raw_claims = obj.get("claimed_M")
    claims_int = is_int(raw_claims) and int(raw_claims) >= 0
    if claims_int:
        claimed = int(raw_claims)
    len_ok = isinstance(points, list) and claims_int and len(points) == int(raw_claims)
    add_check(
        checks,
        "claimed_M_matches_len",
        len_ok,
        "ok" if len_ok else f"claimed_M={short_repr(raw_claims)} len(points)={len(points) if isinstance(points, list) else 'n/a'}",
    )

    shape_ok = isinstance(points, list) and d_ok
    shape_detail = "ok"
    if shape_ok and dim is not None:
        assert isinstance(points, list)
        for i, point in enumerate(points):
            if not isinstance(point, list) or len(point) != dim:
                shape_ok = False
                shape_detail = f"point[{i}] is not a list of length {dim}"
                break
    else:
        shape_detail = "points not a list or d invalid"
    add_check(checks, "points_shape", shape_ok, shape_detail)

    fractions: list[tuple[Fraction, ...]] = []
    rational_ok = shape_ok
    rational_detail = "ok"
    if shape_ok and dim is not None:
        assert isinstance(points, list)
        for i, point in enumerate(points):
            vals: list[Fraction] = []
            bad = False
            for j, x in enumerate(point):
                fr = _parse_rational_coord(x)
                if fr is None:
                    rational_ok = False
                    kind = "bool" if isinstance(x, bool) else type(x).__name__
                    rational_detail = f"point[{i}][{j}] is not an exact rational ({kind})"
                    bad = True
                    break
                vals.append(fr)
            if bad:
                break
            fractions.append(tuple(vals))
    else:
        rational_ok = False
        rational_detail = "not_run: invalid shape"
    add_check(checks, "coordinates_rational", rational_ok, rational_detail)

    range_ok = rational_ok
    range_detail = "ok" if rational_ok else "not_run: coordinates not rational"
    if rational_ok:
        for i, point in enumerate(fractions):
            for j, val in enumerate(point):
                if not (0 <= val < HALF7):
                    range_ok = False
                    range_detail = f"point[{i}][{j}]={val} outside [0,7/2)"
                    break
            if not range_ok:
                break
    add_check(checks, "coordinate_range", range_ok, range_detail)

    if rational_ok:
        distinct_ok = len(set(fractions)) == len(fractions)
        distinct_detail = "ok" if distinct_ok else f"duplicate_count={len(fractions) - len(set(fractions))}"
    else:
        distinct_ok = False
        distinct_detail = "not_run: coordinates not rational"
    add_check(checks, "distinct_points", distinct_ok, distinct_detail)

    if rational_ok and dim is not None:
        linf_ok = True
        linf_detail = "ok"
        pairs = 0
        for i in range(len(fractions)):
            for j in range(i + 1, len(fractions)):
                pairs += 1
                best = Fraction(0)
                for k in range(dim):
                    diff = abs(fractions[i][k] - fractions[j][k])
                    cyc = min(diff, HALF7 - diff)
                    if cyc > best:
                        best = cyc
                if best < 1:
                    linf_ok = False
                    linf_detail = f"first_conflict_pair=[{i},{j}] max_cyclic_linf={best}"
                    break
            if not linf_ok:
                break
        if linf_ok:
            linf_detail = f"pairs_checked={pairs}"
    else:
        linf_ok = False
        linf_detail = "not_run: coordinates not rational"
    add_check(checks, "cyclic_linf_ge_1", linf_ok, linf_detail)

    beats = beats_certified_baseline(claimed, dim) if claimed is not None and dim is not None else None
    return make_item(display, "continuous_torus", checks, witness_id=wid, d=dim, claimed_m=claimed, beats=beats, raw=raw)


# ---------------------------------------------------------------------------
# Pod-4 manifest envelope checks (MOCK: structural only, no SDP/POVM math)
# ---------------------------------------------------------------------------
def _path_half(display: str) -> str | None:
    parts = [p for p in display.replace("\\", "/").split("/") if p in ("upper", "lower")]
    distinct = sorted(set(parts))
    if len(distinct) == 1:
        return distinct[0]
    return None


def _half_claim_ok(half: str, claim: dict) -> bool:
    value = claim.get("value")
    relation = claim.get("relation")
    if half == "upper":
        return value == 10 and not isinstance(value, bool) and relation in ("<=", "=")
    if half == "lower":
        return value == 11 and not isinstance(value, bool) and relation in (">=", "=")
    return False


def verify_pod4(raw: bytes, display: str, base_dir: Path, requested_half: str = "auto") -> dict:
    checks: list[dict] = []
    wid: str | None = None
    obj: object = None
    err = None
    try:
        obj = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        err = f"{type(exc).__name__}"
    is_obj = isinstance(obj, dict)
    add_check(checks, "json_object", is_obj, "ok" if is_obj else (err or f"top-level {type(obj).__name__}"))
    if not is_obj:
        return make_item(display, "unparseable_json", checks, raw=raw)

    assert isinstance(obj, dict)
    raw_id = obj.get("manifest_id")
    if isinstance(raw_id, str) and raw_id:
        wid = raw_id
    add_check(checks, "manifest_id", wid is not None, "ok" if wid is not None else "missing/non-string manifest_id")

    schema_ok = obj.get("kind") == "pod4_quantum_manifest" or obj.get("schema") == POD4_SCHEMA
    add_check(checks, "manifest_kind", schema_ok, f"kind={short_repr(obj.get('kind'))} schema={short_repr(obj.get('schema'))}")

    declared = obj.get("half") if obj.get("half") in ("upper", "lower") else None
    path_half = _path_half(display)
    effective: str | None
    if requested_half in ("upper", "lower"):
        # The manifest/path classification stays authoritative for reporting;
        # --half is an assertion that all available half declarations agree.
        effective = declared or path_half or requested_half
        signals = [v for v in (declared, path_half, requested_half) if v is not None]
        half_ok = len(set(signals)) == 1
        half_detail = f"requested={requested_half} declared={declared} path={path_half}"
    else:
        if declared is not None and path_half is not None and declared != path_half:
            effective = declared
            half_ok = False
            half_detail = f"manifest half={declared} path half={path_half}"
        else:
            effective = declared or path_half
            half_ok = effective is not None
            half_detail = f"half={effective}" if half_ok else "half not declared in manifest or path"
    add_check(checks, "half_resolved_and_consistent", half_ok, half_detail)

    if effective == "upper":
        kind = "pod4_upper"
    elif effective == "lower":
        kind = "pod4_lower"
    else:
        kind = "pod4_manifest_unclassified"

    claim = obj.get("claim")
    claim_ok = (
        isinstance(claim, dict)
        and claim.get("target") == "alpha_star_C7_sq"
        and claim.get("relation") in ("<=", ">=", "=")
        and is_int(claim.get("value"))
    )
    add_check(
        checks,
        "claim_declared",
        claim_ok,
        "ok" if claim_ok else "claim must be {target:'alpha_star_C7_sq', relation, value}",
    )
    if not half_ok or effective not in ("upper", "lower"):
        # Half cannot be established consistently; do not run half-specific
        # checks whose failures would only echo the unresolved half.
        return make_item(display, kind, checks, witness_id=wid, raw=raw)

    if claim_ok:
        assert isinstance(claim, dict)
        matches = _half_claim_ok(effective, claim)
        add_check(checks, "claim_matches_half", matches, "ok" if matches else f"half={effective} claim={short_repr(claim)}")
    else:
        add_check(checks, "claim_matches_half", False, "not_run: claim not declared")

    if effective == "upper":
        definition = obj.get("definition")
        definition_ok = (
            isinstance(definition, dict)
            and is_int(definition.get("npa_level"))
            and int(definition["npa_level"]) >= 1  # type: ignore[arg-type]
            and isinstance(definition.get("moment_basis"), dict)
            and len(definition["moment_basis"]) > 0
            and isinstance(definition.get("localizers"), list)
            and len(definition["localizers"]) > 0
        )
        add_check(
            checks,
            "definition_present",
            definition_ok,
            "ok" if definition_ok else "needs npa_level>=1, nonempty moment_basis dict, nonempty localizers list",
        )

        receipt = obj.get("solver_receipt")
        receipt_ok = isinstance(receipt, dict)
        add_check(checks, "solver_receipt_present", receipt_ok, "ok" if receipt_ok else "missing solver_receipt")
        if receipt_ok:
            assert isinstance(receipt, dict)
            solver = receipt.get("solver")
            status = receipt.get("status")
            clarabel_ok = solver == "CLARABEL" and isinstance(status, str) and status.lower() in POD4_GOOD_STATUSES
            add_check(
                checks,
                "clarabel_required",
                clarabel_ok,
                f"solver={short_repr(solver)} status={short_repr(status)}",
            )
            numeric_keys = (
                "primal_objective",
                "dual_objective",
                "primal_residual",
                "dual_residual",
                "duality_gap",
                "psd_min_eigenvalue",
                "max_equality_residual",
            )
            nums_ok = all(is_finite_number(receipt.get(k)) for k in numeric_keys) and all(
                float(receipt[k]) >= 0.0
                for k in ("primal_residual", "dual_residual", "duality_gap", "max_equality_residual")
            )
            add_check(checks, "primal_dual_residual_receipt", nums_ok, "ok" if nums_ok else "missing/non-finite/negative receipts")
        else:
            add_check(checks, "clarabel_required", False, "not_run: missing solver_receipt")
            add_check(checks, "primal_dual_residual_receipt", False, "not_run: missing solver_receipt")

        dual = obj.get("dual_eigenvalue_receipt")
        dual_ok = (
            isinstance(dual, dict)
            and is_finite_number(dual.get("margin"))
            and float(dual["margin"]) >= 0.0  # type: ignore[arg-type]
            and is_finite_number(dual.get("dual_objective"))
            and isinstance(dual.get("method"), str)
            and bool(dual.get("method"))
        )
        add_check(
            checks,
            "dual_eigenvalue_receipt_present",
            dual_ok,
            "ok" if dual_ok else "needs finite margin>=0, dual_objective, method",
        )
    elif effective == "lower":
        code = obj.get("code")
        code_ok = isinstance(code, dict)
        add_check(checks, "code_present", code_ok, "ok" if code_ok else "missing code")
        if code_ok:
            assert isinstance(code, dict)
            m_ok = is_int(code.get("m")) and code.get("m") == 11
            add_check(checks, "code_m11", m_ok, f"m={short_repr(code.get('m'))}")
            rank = code.get("rank")
            local_dim = code.get("local_dimension")
            dims_ok = is_int(rank) and int(rank) >= 1 and is_int(local_dim) and int(local_dim) >= 1
            add_check(
                checks,
                "rank_local_dimension",
                dims_ok,
                f"rank={short_repr(rank)} local_dimension={short_repr(local_dim)}",
            )
            sites = code.get("site_list")
            sites_ok = isinstance(sites, list) and len(sites) > 0 and (not m_ok or len(sites) == 11)
            add_check(
                checks,
                "site_list_present",
                sites_ok,
                "ok" if sites_ok else "site_list must be a nonempty list of length 11 when m=11",
            )
            effects = code.get("effects")
            effects_ok = isinstance(effects, dict) and all(
                k in effects for k in ("array_path", "key", "shape", "dtype")
            )
            add_check(
                checks,
                "effects_declared",
                effects_ok,
                "ok" if effects_ok else "effects needs array_path,key,shape,dtype",
            )
            residuals = code.get("residuals")
            residuals_ok = (
                isinstance(residuals, dict)
                and all(
                    is_finite_number(residuals.get(k)) and abs(float(residuals[k])) < 1e-12  # type: ignore[arg-type]
                    for k in ("gram", "orthogonality", "completeness")
                )
            )
            add_check(
                checks,
                "reported_gram_orthogonality_residual_lt_1e-12",
                residuals_ok,
                "ok" if residuals_ok else "reported gram/orthogonality/completeness must be finite and <1e-12 in abs",
            )
            verifier = obj.get("verifier_script")
            verifier_ok = isinstance(verifier, str) and bool(verifier) and (base_dir / verifier).is_file()
            add_check(
                checks,
                "separate_verifier_declared",
                verifier_ok,
                "ok" if verifier_ok else "verifier_script must name an existing file next to the manifest",
            )
            arrays = obj.get("arrays")
            arrays_ok = isinstance(arrays, list) and len(arrays) > 0
            arrays_detail = "ok"
            if not arrays_ok:
                arrays_detail = "arrays must be a nonempty list"
            else:
                assert isinstance(arrays, list)
                for idx, entry in enumerate(arrays):
                    if not isinstance(entry, dict):
                        arrays_ok = False
                        arrays_detail = f"arrays[{idx}] is not an object"
                        break
                    rel = entry.get("path")
                    digest = entry.get("sha256")
                    shape = entry.get("shape")
                    dtype = entry.get("dtype")
                    if not (
                        isinstance(rel, str)
                        and bool(rel)
                        and isinstance(digest, str)
                        and _SHA_RE.match(digest)
                        and isinstance(shape, list)
                        and len(shape) > 0
                        and all(is_int(s) and int(s) >= 1 for s in shape)
                        and isinstance(dtype, str)
                        and bool(dtype)
                    ):
                        arrays_ok = False
                        arrays_detail = f"arrays[{idx}] missing/invalid path|sha256|shape|dtype"
                        break
                    fpath = base_dir / rel
                    try:
                        actual = sha256_hex(fpath.read_bytes())
                    except OSError:
                        arrays_ok = False
                        arrays_detail = f"arrays[{idx}] file unreadable: {rel}"
                        break
                    if actual != digest:
                        arrays_ok = False
                        arrays_detail = f"arrays[{idx}] sha256 mismatch: {rel}"
                        break
                if arrays_ok and effects_ok:
                    assert isinstance(effects, dict) and isinstance(arrays, list)
                    if not any(isinstance(e, dict) and e.get("path") == effects.get("array_path") for e in arrays):
                        arrays_ok = False
                        arrays_detail = "effects.array_path not listed in arrays"
            add_check(checks, "array_hashes_verified", arrays_ok, arrays_detail)

    return make_item(display, kind, checks, witness_id=wid, raw=raw)


# ---------------------------------------------------------------------------
# Pod-5 Lean manifest envelope checks (MOCK: static scan + axiom-list parse)
# ---------------------------------------------------------------------------
def _parse_axioms_log(text: str) -> tuple[list[str], bool]:
    """Parse canonical Lean ``#print axioms`` lines.

    Canonical forms:
      'thm' depends on axioms: [propext, Classical.choice, Quot.sound]
      'thm' does not depend on any axioms
    Returns (sorted_axiom_names, recognized).
    """
    names: set[str] = set()
    recognized = False
    for line in text.splitlines():
        if "does not depend on any axioms" in line:
            recognized = True
            continue
        if "depends on axioms:" not in line:
            continue
        recognized = True
        tail = line.split("depends on axioms:", 1)[1]
        match = re.search(r"\[([^\]]*)\]", tail)
        inner = match.group(1) if match else tail
        quoted = re.findall(r"'([^']+)'", inner)
        if quoted:
            names.update(quoted)
        else:
            names.update(
                tok.strip().strip("'")
                for tok in inner.split(",")
                if tok.strip()
            )
    return sorted(names), recognized


def verify_pod5(raw: bytes, display: str, base_dir: Path) -> dict:
    checks: list[dict] = []
    wid: str | None = None
    obj: object = None
    err = None
    try:
        obj = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        err = f"{type(exc).__name__}"
    is_obj = isinstance(obj, dict)
    add_check(checks, "json_object", is_obj, "ok" if is_obj else (err or f"top-level {type(obj).__name__}"))
    if not is_obj:
        return make_item(display, "unparseable_json", checks, raw=raw)

    assert isinstance(obj, dict)
    raw_id = obj.get("manifest_id")
    if isinstance(raw_id, str) and raw_id:
        wid = raw_id
    add_check(checks, "manifest_id", wid is not None, "ok" if wid is not None else "missing/non-string manifest_id")
    schema_ok = obj.get("kind") == "pod5_lean" or obj.get("schema") == POD5_SCHEMA
    add_check(checks, "manifest_kind", schema_ok, f"kind={short_repr(obj.get('kind'))} schema={short_repr(obj.get('schema'))}")

    modules = obj.get("modules")
    modules_ok = isinstance(modules, list) and len(modules) > 0
    add_check(checks, "modules_present", modules_ok, "ok" if modules_ok else "modules must be a nonempty list")
    if modules_ok:
        assert isinstance(modules, list)
        for i, mod in enumerate(modules):
            prefix = f"module[{i}]"
            if not isinstance(mod, dict):
                add_check(checks, f"{prefix}.valid_entry", False, "not an object")
                continue
            rel = mod.get("path")
            mpath = base_dir / rel if isinstance(rel, str) and rel else None
            exists = mpath is not None and mpath.is_file()
            add_check(checks, f"{prefix}.path_exists", exists, "ok" if exists else f"path={short_repr(rel)}")
            source = b""
            if exists:
                assert mpath is not None
                try:
                    source = mpath.read_bytes()
                except OSError:
                    exists = False
            declared_hash = mod.get("sha256")
            hash_ok = (
                bool(exists)
                and isinstance(declared_hash, str)
                and _SHA_RE.match(declared_hash) is not None
                and sha256_hex(source) == declared_hash
            )
            add_check(checks, f"{prefix}.source_hash_matches", hash_ok, "ok" if hash_ok else "missing/mismatched source sha256")
            scan_ok = bool(exists)
            scan_detail = "ok"
            if exists:
                text = source.decode("utf-8", errors="replace")
                match = _SORRY_RE.search(text)
                if match:
                    scan_ok = False
                    scan_detail = f"forbidden token {match.group(1)!r} in module source"
                else:
                    scan_detail = "no sorry/admit token"
            else:
                scan_detail = "not_run: module source unreadable"
            add_check(checks, f"{prefix}.static_no_sorry_admit", scan_ok, scan_detail)
            sorry_zero = mod.get("sorry_count") == 0 and scan_ok
            add_check(
                checks,
                f"{prefix}.sorry_count_zero",
                sorry_zero,
                f"sorry_count={short_repr(mod.get('sorry_count'))} static_scan_ok={scan_ok}",
            )
            clog = mod.get("compile_log")
            cpath = base_dir / clog if isinstance(clog, str) and clog else None
            clog_ok = False
            if cpath is not None and cpath.is_file():
                try:
                    clog_ok = len(cpath.read_bytes()) > 0
                except OSError:
                    clog_ok = False
            add_check(checks, f"{prefix}.compile_log_present", clog_ok, "ok" if clog_ok else f"compile_log={short_repr(clog)}")
            compile_ok = mod.get("compile_ok") is True
            add_check(checks, f"{prefix}.compile_ok_declared", compile_ok, "ok" if compile_ok else "compile_ok is not true")
            alog = mod.get("axioms_log")
            apath = base_dir / alog if isinstance(alog, str) and alog else None
            axioms_present = False
            atext = ""
            if apath is not None and apath.is_file():
                try:
                    atext = apath.read_text(encoding="utf-8", errors="replace")
                    axioms_present = True
                except OSError:
                    axioms_present = False
            add_check(checks, f"{prefix}.axioms_log_present", axioms_present, "ok" if axioms_present else f"axioms_log={short_repr(alog)}")
            parsed, recognized = _parse_axioms_log(atext) if axioms_present else ([], False)
            allowed_ok = axioms_present and recognized and set(parsed) <= ALLOWED_AXIOMS
            add_check(
                checks,
                f"{prefix}.axioms_subset_allowed",
                allowed_ok,
                ("axioms=" + ",".join(parsed))
                if parsed
                else ("axioms=none" if axioms_present and recognized else "not_run: axioms log missing/unrecognized"),
            )
            declared_ax = mod.get("axioms")
            if isinstance(declared_ax, list):
                consistent = sorted({str(x) for x in declared_ax}) == parsed
            else:
                consistent = True
            add_check(
                checks,
                f"{prefix}.axioms_match_declared",
                consistent,
                "ok" if consistent else f"declared={short_repr(declared_ax)} parsed={short_repr(parsed)}",
            )
    return make_item(display, "pod5_lean", checks, witness_id=wid, raw=raw)


# ---------------------------------------------------------------------------
# Result assembly
# ---------------------------------------------------------------------------
def assemble(
    mode: str,
    exit_code: int,
    items: list[dict],
    errors: list[dict],
    max_report: int,
    *,
    sync_attested: bool = False,
    discovery: dict | None = None,
    selftest_cases: list[dict] | None = None,
) -> dict:
    doc = base_doc(mode, max_report)
    doc["sync_attested"] = sync_attested
    doc["exit_code"] = exit_code
    doc["status"] = STATUS_BY_EXIT[exit_code]
    doc["ok"] = exit_code == EXIT_OK

    kind_counts = _empty_kind_counts()
    for item in items:
        kind_counts[item["kind"]] = kind_counts.get(item["kind"], 0) + 1
    doc["counts_by_kind"] = kind_counts

    shown_items = items[: _cap(len(items), max_report)]
    shown_errors = errors[: _cap(len(errors), max_report)]
    truncated = len(shown_items) < len(items) or len(shown_errors) < len(errors)
    doc["items"] = shown_items
    doc["errors"] = shown_errors

    total = len(items)
    passed = sum(1 for it in items if it["status"] == "pass")
    failed = sum(1 for it in items if it["status"] == "fail")
    if selftest_cases is not None:
        total = len(selftest_cases)
        passed = sum(1 for c in selftest_cases if c["passed"])
        failed = total - passed
        shown_cases = selftest_cases[: _cap(len(selftest_cases), max_report)]
        truncated = truncated or len(shown_cases) < total
        doc["selftest"] = {
            "total": total,
            "passed": passed,
            "failed": failed,
            "cases": shown_cases,
        }
    doc["summary"] = {
        "total": total,
        "passed": passed,
        "failed": failed,
        "error_count": len(errors),
        "truncated": truncated,
        "max_report": max_report,
    }
    if discovery is not None:
        doc["discovery"] = discovery
    return doc


# ---------------------------------------------------------------------------
# Discovery (walk) mode
# ---------------------------------------------------------------------------
def _check_allowed_resolved(path: Path, root: Path) -> str | None:
    """Return display path if resolved path lies inside a canonical pod dir."""
    try:
        rel = path.relative_to(root)
    except ValueError:
        return None
    parts = rel.parts
    if len(parts) < 3 or parts[0] != "runs" or parts[1] != "round1":
        return None
    canonical_name = parts[2]
    if canonical_name not in POD_NAMES:
        return None
    return rel.as_posix()


def resolve_pod_dirs(tokens: list[str], root: Path) -> tuple[list[Path], list[str]]:
    """Resolve --pod-dir tokens; raise UsageError or return explicit-missing.

    Returns (resolved_dirs, display_dirs) or raises UsageError.  A token naming
    a missing directory raises FileNotFoundError (mapped to exit 3).
    """
    round1 = root / "runs" / "round1"
    if not tokens:
        found: list[Path] = []
        for key in sorted(POD_CANONICAL):
            cand = round1 / POD_CANONICAL[key].rsplit("/", 1)[-1]
            if cand.is_dir():
                found.append(cand.resolve())
        return sorted(set(found), key=lambda p: p.as_posix()), sorted(
            {p.relative_to(root).as_posix() for p in found}
        )

    resolved_selected: set[Path] = set()
    for token in tokens:
        key = POD_ALIASES.get(token)
        if key is None and token in POD_CANONICAL:
            key = token
        if key is not None:
            cand = round1 / POD_CANONICAL[key].rsplit("/", 1)[-1]
            if not cand.is_dir():
                raise FileNotFoundError(f"pod dir missing: {POD_CANONICAL[key]}")
            resolved_selected.add(cand.resolve())
            continue
        raw = Path(token)
        cand = raw if raw.is_absolute() else (root / raw)
        token_parts = set(raw.parts)
        if token in ("pod6", "pod6_verifier", "round2") or "pod6_verifier" in token_parts:
            raise UsageError(
                "pod_dir_not_allowed",
                f"--pod-dir is restricted to the five canonical Round-1 pod dirs (pod1..pod5); refused: {token}",
            )
        if not cand.exists():
            raise FileNotFoundError(f"pod dir missing: {token}")
        resolved = cand.resolve()
        # Allowed only inside one of the five canonical Round-1 pod dirs.
        allowed = False
        for name in POD_NAMES:
            base = (round1 / name).resolve()
            if resolved == base or base in resolved.parents:
                allowed = True
                break
        if not allowed:
            raise UsageError(
                "pod_dir_not_allowed",
                f"--pod-dir must be inside one of the five canonical Round-1 pod dirs (pod1..pod5); refused: {token}",
            )
        if not resolved.is_dir():
            raise FileNotFoundError(f"pod dir is not a directory: {token}")
        resolved_selected.add(resolved)

    ordered = sorted(resolved_selected, key=lambda p: p.as_posix())
    displays = sorted({p.relative_to(root).as_posix() for p in ordered})
    return ordered, displays


def _collect_files(base: Path, counters: dict) -> list[Path]:
    """Deterministic os.scandir walk: skip hidden/special dirs and symlinks."""
    out: list[Path] = []
    stack: list[Path] = [base]
    while stack:
        current = stack.pop()
        try:
            entries = sorted(os.scandir(current), key=lambda e: e.name)
        except OSError:
            counters["unreadable_dirs"] += 1
            continue
        subdirs: list[Path] = []
        for entry in entries:
            try:
                is_symlink = entry.is_symlink()
                if is_symlink:
                    counters["skipped_symlinks"] += 1
                    continue
                if entry.is_dir(follow_symlinks=False):
                    if entry.name.startswith(".") or entry.name in SKIP_DIR_NAMES:
                        counters["skipped_dirs"] += 1
                        continue
                    subdirs.append(Path(entry.path))
                elif entry.is_file(follow_symlinks=False):
                    out.append(Path(entry.path))
                else:
                    counters["skipped_other"] += 1
            except OSError:
                counters["unreadable_dirs"] += 1
        # push in reverse sorted order so pop() visits ascending names
        stack.extend(reversed(sorted(subdirs, key=lambda p: p.name)))
    return out


def classify_parsed(obj: dict, display: str) -> tuple[str | None, dict | None]:
    """Return (dispatch_mode, parsed_obj) for a parsed JSON dict."""
    kind = obj.get("kind")
    if kind == "discrete_z7":
        return "discrete", obj
    if kind == "continuous_torus":
        return "torus", obj
    if kind == "pod4_quantum_manifest" or obj.get("schema") == POD4_SCHEMA:
        return "pod4", obj
    if kind == "pod5_lean" or obj.get("schema") == POD5_SCHEMA:
        return "pod5", obj
    return None, obj


def run_walk(root: Path, tokens: list[str], max_report: int) -> tuple[int, dict]:
    try:
        pod_dirs, displays = resolve_pod_dirs(tokens, root)
    except FileNotFoundError as exc:
        return EXIT_INPUT_ERROR, error_doc("walk", "pod_dir_missing", str(exc), max_report, EXIT_INPUT_ERROR)
    except UsageError as exc:
        return EXIT_USAGE, error_doc("walk", exc.code, exc.message, max_report, EXIT_USAGE)

    counters = {
        "skipped_symlinks": 0,
        "skipped_dirs": 0,
        "skipped_other": 0,
        "unreadable_dirs": 0,
    }
    all_files: list[Path] = []
    for base in pod_dirs:
        all_files.extend(_collect_files(base, counters))

    # Sort globally by display path for canonical item order.
    def _display(p: Path) -> str:
        try:
            return p.relative_to(root).as_posix()
        except ValueError:
            return p.as_posix()

    all_files = sorted(set(all_files), key=_display)

    files_scanned = 0
    json_files = 0
    ignored_json = 0
    items: list[dict] = []
    for fpath in all_files:
        files_scanned += 1
        if fpath.suffix != ".json":
            continue
        json_files += 1
        disp = _display(fpath)
        try:
            raw = fpath.read_bytes()
        except OSError:
            if fpath.name in CANDIDATE_BASENAMES or fpath.name.startswith("witness"):
                checks = [{"id": "readable", "passed": False, "detail": "OSError"}]
                items.append(make_item(disp, "unparseable_json", checks))
            else:
                ignored_json += 1
            continue
        try:
            obj = json.loads(raw.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError):
            if fpath.name in CANDIDATE_BASENAMES or fpath.name.startswith("witness"):
                checks = [{"id": "json_object", "passed": False, "detail": "invalid JSON"}]
                items.append(make_item(disp, "unparseable_json", checks, raw=raw))
            else:
                ignored_json += 1
            continue
        if not isinstance(obj, dict):
            if fpath.name in CANDIDATE_BASENAMES or fpath.name.startswith("witness"):
                checks = [{"id": "json_object", "passed": False, "detail": "top-level is not an object"}]
                items.append(make_item(disp, "unparseable_json", checks, raw=raw))
            else:
                ignored_json += 1
            continue
        dispatch, parsed = classify_parsed(obj, disp)
        if dispatch is None:
            ignored_json += 1
            continue
        base_dir = fpath.parent
        if dispatch == "discrete":
            items.append(verify_discrete(raw, disp))
        elif dispatch == "torus":
            items.append(verify_torus(raw, disp))
        elif dispatch == "pod4":
            assert parsed is not None
            declared = parsed.get("half") if parsed.get("half") in ("upper", "lower") else None
            ph = _path_half(disp)
            if declared is not None:
                item_kind_hint = f"pod4_{declared}"
            elif ph is not None:
                item_kind_hint = f"pod4_{ph}"
            else:
                item_kind_hint = "pod4_manifest_unclassified"
            item = verify_pod4(raw, disp, base_dir, requested_half="auto")
            # verify_pod4 resolves effective half identically; use its kind.
            assert item["kind"] in ("pod4_upper", "pod4_lower", "pod4_manifest_unclassified")
            items.append(item)
            _ = item_kind_hint
        elif dispatch == "pod5":
            items.append(verify_pod5(raw, disp, base_dir))

    items.sort(key=lambda it: (it["path"], it["kind"]))
    discovery = {
        "enabled": True,
        "sync_attested": True,
        "pod_dirs": displays,
        "files_scanned": files_scanned,
        "json_files": json_files,
        "ignored_json": ignored_json,
        "skipped_symlinks": counters["skipped_symlinks"],
        "skipped_dirs": counters["skipped_dirs"],
        "skipped_other": counters["skipped_other"],
        "unreadable_dirs": counters["unreadable_dirs"],
    }
    if not items:
        return EXIT_NOTHING_FOUND, assemble(
            "walk",
            EXIT_NOTHING_FOUND,
            [],
            [],
            max_report,
            sync_attested=True,
            discovery=discovery,
        )
    exit_code = EXIT_OK if all(it["status"] == "pass" for it in items) else EXIT_VERIFY_FAILED
    return exit_code, assemble(
        "walk",
        exit_code,
        items,
        [],
        max_report,
        sync_attested=True,
        discovery=discovery,
    )


# ---------------------------------------------------------------------------
# Self-tests (deterministic, temp-dir fixtures only; no repo writes)
# ---------------------------------------------------------------------------
def _wjson(path: Path, obj: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, sort_keys=True, indent=2), encoding="utf-8")


def _wbytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def _disc_obj(points: list, d: int, claimed: int | None = None, wid: str = "fixture-discrete") -> dict:
    return {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(points) if claimed is None else claimed,
        "points": points,
        "source": {"pod": "fixture", "agent": "selftest", "method": "grid"},
    }


def _torus_obj(points: list, d: int, claimed: int | None = None, wid: str = "fixture-torus") -> dict:
    return {
        "witness_id": wid,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points) if claimed is None else claimed,
        "points": points,
        "source": {"pod": "fixture", "agent": "selftest", "method": "grid"},
    }


def _pod4_upper_obj(manifest_id: str = "fixture-pod4-upper") -> dict:
    return {
        "schema": POD4_SCHEMA,
        "kind": "pod4_quantum_manifest",
        "manifest_id": manifest_id,
        "half": "upper",
        "claim": {"target": "alpha_star_C7_sq", "relation": "<=", "value": 10},
        "definition": {
            "npa_level": 4,
            "moment_basis": {"description": "fixture degree-4 monomial basis", "size": 12},
            "localizers": [{"id": "Q0", "clique": [0, 1], "description": "2x2 clique localizer"}],
        },
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal",
            "version": "fixture",
            "tol_gap_abs": 1e-9,
            "tol_gap_rel": 1e-9,
            "tol_feas": 1e-9,
            "primal_objective": 10.0,
            "dual_objective": 10.000000001,
            "primal_residual": 1e-9,
            "dual_residual": 1e-9,
            "duality_gap": 1e-9,
            "max_equality_residual": 1e-10,
            "psd_min_eigenvalue": 1e-8,
            "psd_min_eigenvalue_blocks": {"T0": 1e-8, "E": 2e-8},
        },
        "dual_eigenvalue_receipt": {
            "method": "fixture-numeric-dual-eig",
            "dual_objective": 10.000000001,
            "margin": 1e-6,
            "certificate_file": "dual.npz",
        },
        "scripts": ["run_sdp.py"],
        "outputs": ["sdp_result.json"],
        "arrays": [],
    }


def _pod4_lower_obj(arr_rel: str, arr_sha: str) -> dict:
    return {
        "schema": POD4_SCHEMA,
        "kind": "pod4_quantum_manifest",
        "manifest_id": "fixture-pod4-lower",
        "half": "lower",
        "claim": {"target": "alpha_star_C7_sq", "relation": ">=", "value": 11},
        "code": {
            "m": 11,
            "rank": 4,
            "local_dimension": 8,
            "site_list": [[i % 7, (i // 7) % 7] for i in range(11)],
            "effects": {
                "array_path": arr_rel,
                "key": "E",
                "shape": [11, 8, 8],
                "dtype": "complex128",
            },
            "residuals": {"gram": 1e-13, "orthogonality": 2e-13, "completeness": 3e-13},
        },
        "verifier_script": "verify_povm.py",
        "arrays": [
            {
                "path": arr_rel,
                "key": "E",
                "shape": [11, 8, 8],
                "dtype": "complex128",
                "sha256": arr_sha,
            }
        ],
    }


ALLOWED_AXIOM_LOG = (
    "'fixture_theorem' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
)


def _make_pod4_lower(root: Path, rel_dir: str) -> Path:
    """Create a fully valid Pod-4 lower fixture under root/rel_dir."""
    d = root / rel_dir
    d.mkdir(parents=True, exist_ok=True)
    arr_bytes = b"fixture-effects-array-bytes"
    (d / "arrays").mkdir(exist_ok=True)
    _wbytes(d / "arrays" / "effects.bin", arr_bytes)
    _wbytes(d / "verify_povm.py", b"# fixture separate verifier placeholder\n")
    _wjson(d / "manifest.json", _pod4_lower_obj("arrays/effects.bin", sha256_hex(arr_bytes)))
    return d


def _make_pod4_upper(root: Path, rel_dir: str, obj: dict | None = None) -> Path:
    d = root / rel_dir
    d.mkdir(parents=True, exist_ok=True)
    _wjson(d / "manifest.json", obj if obj is not None else _pod4_upper_obj())
    return d


def _make_pod5(root: Path, rel_dir: str, *, source: str | None = None, axioms: str | None = None) -> Path:
    d = root / rel_dir
    d.mkdir(parents=True, exist_ok=True)
    src = source if source is not None else "theorem fixture_theorem : True := trivial\n"
    src_bytes = src.encode("utf-8")
    _wbytes(d / "Fixture.lean", src_bytes)
    _wbytes(d / "Fixture.compile.log", b"Build completed successfully.\n")
    _wbytes(d / "Fixture.axioms.log", (axioms if axioms is not None else ALLOWED_AXIOM_LOG).encode("utf-8"))
    _wjson(
        d / "manifest.json",
        {
            "schema": POD5_SCHEMA,
            "kind": "pod5_lean",
            "manifest_id": "fixture-pod5",
            "modules": [
                {
                    "module": "Fixture",
                    "path": "Fixture.lean",
                    "sha256": sha256_hex(src_bytes),
                    "compile_log": "Fixture.compile.log",
                    "compile_ok": True,
                    "axioms_log": "Fixture.axioms.log",
                    "axioms": ["propext", "Classical.choice", "Quot.sound"],
                    "sorry_count": 0,
                }
            ],
        },
    )
    return d


def _run(args: list[str]) -> tuple[int, dict]:
    """Run execute() for selftest cases; never writes --json-out."""
    code, doc = execute(args, allow_json_out=False)
    return code, doc


def _expect_failures(doc: dict, required: tuple[str, ...]) -> bool:
    items = doc.get("items", [])
    if not items:
        return False
    failures = set(items[0].get("failures", []))
    return all(name in failures for name in required)


def selftest_baseline_exact() -> tuple[bool, str]:
    ok = (
        beats_certified_baseline(367, 5) is False
        and beats_certified_baseline(368, 5) is True
        and beats_certified_baseline(1197, 6) is False
        and beats_certified_baseline(1198, 6) is True
        and beats_certified_baseline(3903, 7) is False
        and beats_certified_baseline(3904, 7) is True
        and str(CERTIFIED_BASELINE) == "6517681509492217/2000000000000000"
    )
    return ok, "exact Fraction boundaries d5=368 d6=1198 d7=3904"


def selftest_arg_errors() -> tuple[bool, str]:
    code1, doc1 = _run(["--discrete", "x.json", "--torus", "y.json"])
    code2, doc2 = _run(["--walk", "--sync", "--max-report", "-1"])
    code3, doc3 = _run(["--discrete", "x.json", "--sync"])
    code4, doc4 = _run([])
    code5, doc5 = _run(["--discrete"])
    code6, doc6 = _run(["--pod-dir", "pod1"])
    ok = (
        code1 == EXIT_USAGE and doc1["status"] == "usage_error" and bool(doc1["errors"])
        and code2 == EXIT_USAGE and doc2["status"] == "usage_error"
        and code3 == EXIT_USAGE and doc3["errors"][0]["code"] == "sync_only_with_walk"
        and code4 == EXIT_USAGE and doc4["errors"][0]["code"] == "mode_required"
        and code5 == EXIT_USAGE and doc5["status"] == "usage_error"
        and code6 == EXIT_USAGE and doc6["errors"][0]["code"] == "pod_dir_only_with_walk"
    )
    return ok, "mutually exclusive modes and invalid options exit 2"


def selftest_discrete_valid() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        pts = [[a, b, c] for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)]
        p = root / "w" / "disc.json"
        _wjson(p, _disc_obj(pts, 3))
        code, doc = _run(["--discrete", str(p), "--root", str(root)])
        item = doc["items"][0] if doc.get("items") else {}
        ok = (
            code == EXIT_OK
            and doc["status"] == "pass"
            and doc["ok"] is True
            and item.get("kind") == "discrete_z7"
            and item.get("d") == 3
            and item.get("claimed_M") == 27
            and item.get("beats_certified_baseline") is False
            and item.get("status") == "pass"
            and item.get("path") == "w/disc.json"
        )
        return ok, "27-point {0,2,4}^3 grid verifies (both exact methods)"


def selftest_discrete_invalid() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        cases = {
            "dup": (_disc_obj([[0, 0], [0, 0]], 2), ("distinct_points", "zero_conflict_direct")),
            "conflict": (_disc_obj([[0, 0, 0], [1, 6, 0]], 3), ("zero_conflict_bitmask", "zero_conflict_direct")),
            "range": (_disc_obj([[0, 7], [1, 1]], 2), ("points_shape",)),
            "claimed": (_disc_obj([[0, 0], [2, 2]], 2, claimed=3), ("claimed_M_matches_len",)),
            "bool": (_disc_obj([[True, 0], [2, 2]], 2), ("points_shape",)),
            "dim": (_disc_obj([[0, 0], [2, 2]], 17), ("dimension",)),
        }
        for name, (obj, required) in cases.items():
            p = root / f"{name}.json"
            _wjson(p, obj)
            code, doc = _run(["--discrete", str(p), "--root", str(root)])
            if code != EXIT_VERIFY_FAILED or doc["status"] != "fail" or not _expect_failures(doc, required):
                return False, f"case {name} did not fail as required"
    return True, "duplicate, conflict, out-of-range, wrong claimed_M, bool, bad d all rejected"


def selftest_torus_valid() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        pts = [["0", "0"], ["1/2", "1"], ["1", "2"], ["7/3", "3/2"]]
        p = root / "torus.json"
        _wjson(p, _torus_obj(pts, 2))
        code, doc = _run(["--torus", str(p), "--root", str(root)])
        item = doc["items"][0] if doc.get("items") else {}
        grid = [[a, b, c] for a in (0, 1, 2) for b in (0, 1, 2) for c in (0, 1, 2)]
        p2 = root / "grid.json"
        _wjson(p2, _torus_obj(grid, 3))
        code2, doc2 = _run(["--torus", str(p2), "--root", str(root)])
        item2 = doc2["items"][0] if doc2.get("items") else {}
        ok = (
            code == EXIT_OK
            and doc["status"] == "pass"
            and item.get("kind") == "continuous_torus"
            and item.get("d") == 2
            and item.get("claimed_M") == 4
            and item.get("beats_certified_baseline") is False
            and code2 == EXIT_OK
            and item2.get("claimed_M") == 27
        )
        return ok, "rational 4-point d2 and integer 27-point d3 torus fixtures verify"


def selftest_torus_invalid() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        cases = {
            "float": (_torus_obj([[0.0, 0], [2, 2]], 2), ("coordinates_rational",)),
            "near": (_torus_obj([[0, 0], ["1/7", 0]], 2), ("cyclic_linf_ge_1",)),
            "range": (_torus_obj([["7/2", 0], [1, 2]], 2), ("coordinate_range",)),
            "neg": (_torus_obj([["-1/7", 0], [1, 2]], 2), ("coordinate_range",)),
            "dup": (_torus_obj([["1/2", 0], ["1/2", 0]], 2), ("distinct_points",)),
            "badstr": (_torus_obj([["1.5", 0], [1, 2]], 2), ("coordinates_rational",)),
            "divzero": (_torus_obj([["1/0", 0], [1, 2]], 2), ("coordinates_rational",)),
        }
        for name, (obj, required) in cases.items():
            p = root / f"{name}.json"
            _wjson(p, obj)
            code, doc = _run(["--torus", str(p), "--root", str(root)])
            if code != EXIT_VERIFY_FAILED or not _expect_failures(doc, required):
                return False, f"case {name} did not fail as required"
            if name == "near":
                checks = doc["items"][0]["checks"]
                detail = next(c["detail"] for c in checks if c["id"] == "cyclic_linf_ge_1")
                if "first_conflict_pair=[0,1]" not in detail:
                    return False, "near-conflict detail lost"
    return True, "float coords, 1/7 near-conflict, 7/2 / negative range, duplicate, bad strings rejected"


def selftest_pod4_upper_modes() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        rel = "runs/round1/pod4_quantum_alpha/upper/agents/a1"
        d = _make_pod4_upper(root, rel)
        code, doc = _run(["--pod4-manifest", str(d / "manifest.json"), "--root", str(root)])
        ok = (
            code == EXIT_OK
            and doc["mode"] == "pod4_manifest"
            and doc["items"][0]["kind"] == "pod4_upper"
            and doc["items"][0]["status"] == "pass"
        )

        # SCS-only is rejected.
        scs = _pod4_upper_obj()
        scs["solver_receipt"]["solver"] = "SCS"
        d2 = _make_pod4_upper(root, rel + "_scs", scs)
        c2, doc2 = _run(["--pod4-manifest", str(d2 / "manifest.json"), "--half", "upper", "--root", str(root)])
        ok = ok and c2 == EXIT_VERIFY_FAILED and _expect_failures(doc2, ("clarabel_required",))

        # Missing dual-eigenvalue receipt is rejected.
        nodual = _pod4_upper_obj()
        del nodual["dual_eigenvalue_receipt"]
        d3 = _make_pod4_upper(root, rel + "_nodual", nodual)
        c3, doc3 = _run(["--pod4-manifest", str(d3 / "manifest.json"), "--root", str(root)])
        ok = ok and c3 == EXIT_VERIFY_FAILED and _expect_failures(doc3, ("dual_eigenvalue_receipt_present",))

        # Half mismatch is rejected.
        d4 = _make_pod4_upper(root, rel + "_half", {**_pod4_upper_obj(), "half": "lower"})
        c4, doc4 = _run(["--pod4-manifest", str(d4 / "manifest.json"), "--half", "upper", "--root", str(root)])
        ok = ok and c4 == EXIT_VERIFY_FAILED and _expect_failures(doc4, ("half_resolved_and_consistent",))
        return ok, "upper envelope passes; SCS-only, missing dual receipt, half mismatch rejected"


def selftest_pod4_lower_modes() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        rel = "runs/round1/pod4_quantum_alpha/lower/agents/a1"
        d = _make_pod4_lower(root, rel)
        code, doc = _run(["--pod4-manifest", str(d / "manifest.json"), "--root", str(root)])
        ok = (
            code == EXIT_OK
            and doc["mode"] == "pod4_manifest"
            and doc["items"][0]["kind"] == "pod4_lower"
            and doc["items"][0]["status"] == "pass"
        )

        # m=10 is not an m=11 POVM witness.
        bad = _pod4_lower_obj("arrays/effects.bin", sha256_hex(b"fixture-effects-array-bytes"))
        bad["code"]["m"] = 10
        d2 = root / (rel + "_m10")
        d2.mkdir(parents=True)
        _wbytes(d2 / "arrays" / "effects.bin", b"fixture-effects-array-bytes")
        _wbytes(d2 / "verify_povm.py", b"# placeholder\n")
        _wjson(d2 / "manifest.json", bad)
        c2, doc2 = _run(["--pod4-manifest", str(d2 / "manifest.json"), "--root", str(root)])
        ok = ok and c2 == EXIT_VERIFY_FAILED and _expect_failures(doc2, ("code_m11",))

        # Wrong array hash is rejected.
        bad2 = _pod4_lower_obj("arrays/effects.bin", "0" * 64)
        d3 = root / (rel + "_hash")
        d3.mkdir(parents=True)
        _wbytes(d3 / "arrays" / "effects.bin", b"fixture-effects-array-bytes")
        _wbytes(d3 / "verify_povm.py", b"# placeholder\n")
        _wjson(d3 / "manifest.json", bad2)
        c3, doc3 = _run(["--pod4-manifest", str(d3 / "manifest.json"), "--root", str(root)])
        ok = ok and c3 == EXIT_VERIFY_FAILED and _expect_failures(doc3, ("array_hashes_verified",))

        # Half mismatch for lower requested as upper.
        c4, doc4 = _run(["--pod4-manifest", str(d / "manifest.json"), "--half", "upper", "--root", str(root)])
        ok = ok and c4 == EXIT_VERIFY_FAILED and _expect_failures(doc4, ("half_resolved_and_consistent",))
        return ok, "m=11 envelope passes; m=10, bad array hash, half mismatch rejected"


def selftest_pod5_modes() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        rel = "runs/round1/pod5_lean/agents/a1"
        d = _make_pod5(root, rel)
        code, doc = _run(["--pod5-manifest", str(d / "manifest.json"), "--root", str(root)])
        ok = code == EXIT_OK and doc["mode"] == "pod5_lean" and doc["items"][0]["status"] == "pass"

        d2 = _make_pod5(root, rel + "_sorry", source="theorem bad : True := sorry\n")
        c2, doc2 = _run(["--pod5-manifest", str(d2 / "manifest.json"), "--root", str(root)])
        ok = ok and c2 == EXIT_VERIFY_FAILED and _expect_failures(doc2, ("module[0].static_no_sorry_admit", "module[0].sorry_count_zero"))

        d3 = _make_pod5(root, rel + "_axiom", axioms="'bad' depends on axioms: [sorryAx, propext]\n")
        c3, doc3 = _run(["--pod5-manifest", str(d3 / "manifest.json"), "--root", str(root)])
        ok = ok and c3 == EXIT_VERIFY_FAILED and _expect_failures(doc3, ("module[0].axioms_subset_allowed", "module[0].axioms_match_declared"))

        # Hash mismatch.
        d4 = _make_pod5(root, rel + "_hash")
        mpath = d4 / "manifest.json"
        mobj = json.loads(mpath.read_text(encoding="utf-8"))
        mobj["modules"][0]["sha256"] = "f" * 64
        mpath.write_text(json.dumps(mobj, indent=2), encoding="utf-8")
        c4, doc4 = _run(["--pod5-manifest", str(mpath), "--root", str(root)])
        ok = ok and c4 == EXIT_VERIFY_FAILED and _expect_failures(doc4, ("module[0].source_hash_matches",))
        return ok, "Lean envelope passes; sorry, sorryAx axiom, source hash mismatch rejected"


def _build_walk_tree(root: Path) -> None:
    r1 = root / "runs" / "round1"
    (r1 / "pod3_blowup").mkdir(parents=True, exist_ok=True)
    pts = [[a, b, c] for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)]
    _wjson(r1 / "pod1_lower_records" / "agents" / "a1" / "witness_d3.json", _disc_obj(pts, 3, wid="w-d3"))
    _wjson(r1 / "pod2_torus_highd" / "agents" / "a2" / "witness_torus.json", _torus_obj([["0", "0"], ["1/2", "1"], ["1", "2"], ["7/3", "3/2"]], 2, wid="w-t2"))
    _make_pod4_upper(root, "runs/round1/pod4_quantum_alpha/upper/agents/a3")
    _make_pod4_lower(root, "runs/round1/pod4_quantum_alpha/lower/agents/a4")
    _make_pod5(root, "runs/round1/pod5_lean/agents/a5")
    # Out-of-scope material that discovery must never read.
    _wjson(r1 / "pod6_verifier" / "agents" / "x" / "witness_pod6.json", _disc_obj([[0, 0]], 2, wid="pod6-only"))
    _wjson(r1 / "pod1_lower_records" / "scratch" / "witness_scratch.json", _disc_obj([[0, 0]], 2, wid="scratch-only"))
    _wjson(root / "runs" / "round2" / "agents" / "x" / "witness_r2.json", _disc_obj([[0, 0]], 2, wid="r2-only"))
    _wjson(r1 / "pod1_lower_records" / "agents" / "a1" / "notes.json", {"note": "ignored non-artifact"})
    _wbytes(r1 / "pod1_lower_records" / "agents" / "a1" / "script.py", b"print('not json')\n")
    try:
        os.symlink(r1 / "pod6_verifier" / "agents" / "x" / "witness_pod6.json", r1 / "pod1_lower_records" / "agents" / "a1" / "link.json")
    except OSError:
        pass


def selftest_walk_gate() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        _build_walk_tree(root)
        code, doc = _run(["--walk", "--root", str(root)])
        ok = code == EXIT_USAGE and doc["status"] == "usage_error" and doc["errors"][0]["code"] == "sync_required"
        return ok, "--walk without --sync is refused with exit 2 before any discovery"


def selftest_walk_scope() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        _build_walk_tree(root)
        code, doc = _run(["--walk", "--sync", "--root", str(root), "--max-report", "0"])
        paths = [it["path"] for it in doc.get("items", [])]
        expected = [
            "runs/round1/pod1_lower_records/agents/a1/witness_d3.json",
            "runs/round1/pod2_torus_highd/agents/a2/witness_torus.json",
            "runs/round1/pod4_quantum_alpha/lower/agents/a4/manifest.json",
            "runs/round1/pod4_quantum_alpha/upper/agents/a3/manifest.json",
            "runs/round1/pod5_lean/agents/a5/manifest.json",
        ]
        ok = (
            code == EXIT_OK
            and doc["mode"] == "walk"
            and doc["sync_attested"] is True
            and paths == sorted(expected)
            and doc["counts_by_kind"]["discrete_z7"] == 1
            and doc["counts_by_kind"]["continuous_torus"] == 1
            and doc["counts_by_kind"]["pod4_upper"] == 1
            and doc["counts_by_kind"]["pod4_lower"] == 1
            and doc["counts_by_kind"]["pod5_lean"] == 1
            and doc["summary"]["total"] == 5
            and doc["discovery"]["pod_dirs"] == sorted(
                [
                    "runs/round1/pod1_lower_records",
                    "runs/round1/pod2_torus_highd",
                    "runs/round1/pod3_blowup",
                    "runs/round1/pod4_quantum_alpha",
                    "runs/round1/pod5_lean",
                ]
            )
            and not any("pod6" in p or "round2" in p or "scratch" in p for p in paths)
        )

        code2, doc2 = _run(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod1", "--max-report", "0"])
        ok = ok and code2 == EXIT_OK and doc2["summary"]["total"] == 1 and [i["kind"] for i in doc2["items"]] == ["discrete_z7"]

        code3, doc3 = _run(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod6_verifier"])
        ok = ok and code3 == EXIT_USAGE and doc3["errors"][0]["code"] == "pod_dir_not_allowed"

        code4, doc4 = _run(
            ["--walk", "--sync", "--root", str(root), "--pod-dir", "runs/round1/pod4_quantum_alpha/upper", "--max-report", "0"]
        )
        ok = ok and code4 == EXIT_OK and doc4["summary"]["total"] == 1 and doc4["items"][0]["kind"] == "pod4_upper"
        return ok, "walk finds only sorted artifacts in pod1..pod5 (ignores pod6, round2, scratch, symlink, non-artifact JSON)"


def selftest_walk_empty_and_invalid() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "runs" / "round1" / "pod1_lower_records").mkdir(parents=True)
        code, doc = _run(["--walk", "--sync", "--root", str(root)])
        ok = code == EXIT_NOTHING_FOUND and doc["status"] == "nothing_found" and doc["summary"]["total"] == 0

        root2 = Path(td) / "r2"
        p3 = root2 / "runs" / "round1" / "pod4_quantum_alpha" / "upper"
        p3.mkdir(parents=True)
        _wjson(root2 / "runs" / "round1" / "pod2_torus_highd" / "w.json", _torus_obj([["0", "0"], ["1/2", "1"], ["1", "2"], ["7/3", "3/2"]], 2))
        (p3 / "manifest.json").write_text("{not valid json", encoding="utf-8")
        c2, doc2 = _run(["--walk", "--sync", "--root", str(root2), "--max-report", "0"])
        ok = (
            ok
            and c2 == EXIT_VERIFY_FAILED
            and doc2["summary"]["total"] == 2
            and doc2["summary"]["failed"] == 1
            and any(it["kind"] == "unparseable_json" and it["status"] == "fail" for it in doc2["items"])
        )
        return ok, "empty walk exits 4; unparseable candidate manifest is a FAIL item, walk continues"


def selftest_max_report() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        for i in range(5):
            p = root / "w" / f"w{i}.json"
            _wjson(p, _disc_obj([[a, b, c] for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)], 3, wid=f"w{i}"))
        code, doc = _run(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod1", "--max-report", "2"])
        # Everything is under root/w, not a pod dir; no items -> use single-file? Build proper pod tree.
        _ = (code, doc)
        r1 = root / "runs" / "round1" / "pod1_lower_records"
        for i in range(5):
            _wjson(r1 / f"w{i}.json", _disc_obj([[a, b, c] for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)], 3, wid=f"w{i}"))
        code, doc = _run(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod1", "--max-report", "2"])
        ok = (
            code == EXIT_OK
            and doc["summary"]["total"] == 5
            and doc["summary"]["passed"] == 5
            and doc["summary"]["truncated"] is True
            and len(doc["items"]) == 2
            and sum(doc["counts_by_kind"].values()) == 5
        )
        return ok, "max-report caps items while summary/counts stay exact and truncated=true"


def selftest_json_out_and_determinism() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        pts = [[a, b, c] for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)]
        p = root / "w.json"
        _wjson(p, _disc_obj(pts, 3))
        out = root / "out" / "result.json"
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                code = main(["--discrete", str(p), "--root", str(root), "--json-out", str(out)])
        except SystemExit:
            return False, "main raised SystemExit"
        stdout_text = buf.getvalue()
        file_text = out.read_text(encoding="ascii")
        code2, doc2 = _run(["--discrete", str(p), "--root", str(root)])
        ok = (
            code == EXIT_OK
            and stdout_text == file_text
            and stdout_text == canonical_text(doc2)
            and len(stdout_text) > 0
        )
        # Repeated walk docs must be byte-identical.
        _build_walk_tree(root / "walkroot")
        w1 = _run(["--walk", "--sync", "--root", str(root / "walkroot"), "--max-report", "0"])
        w2 = _run(["--walk", "--sync", "--root", str(root / "walkroot"), "--max-report", "0"])
        ok = ok and w1[0] == w2[0] and canonical_text(w1[1]) == canonical_text(w2[1])
        # --json-out bytes equal stdout bytes in walk mode too.
        out2 = root / "out" / "walk.json"
        ok = ok and execute(["--walk", "--sync", "--root", str(root / "walkroot"), "--max-report", "0", "--json-out", str(out2)])[0] == EXIT_OK
        ok = ok and out2.read_bytes() == canonical_text(w1[1]).encode("ascii")
        return ok, "stdout == --json-out bytes; repeated canonical docs byte-identical"


def selftest_missing_inputs() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        c1, d1 = _run(["--discrete", str(root / "nope.json"), "--root", str(root)])
        c2, d2 = _run(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod1"])
        c3, d3 = _run(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod3"])
        ok = (
            c1 == EXIT_INPUT_ERROR
            and d1["status"] == "input_error"
            and d1["errors"][0]["code"] == "input_missing"
            and c2 == EXIT_INPUT_ERROR
            and d2["errors"][0]["code"] == "pod_dir_missing"
            and c3 == EXIT_INPUT_ERROR
        )
        return ok, "missing explicit witness or pod dir exits 3 with JSON error document"


SELFTEST_CASES = (
    ("baseline_boundary_exact", selftest_baseline_exact),
    ("arg_validation", selftest_arg_errors),
    ("discrete_valid_d3_M27", selftest_discrete_valid),
    ("discrete_invalid_cases", selftest_discrete_invalid),
    ("torus_valid_rational_and_grid", selftest_torus_valid),
    ("torus_invalid_cases", selftest_torus_invalid),
    ("pod4_upper_modes", selftest_pod4_upper_modes),
    ("pod4_lower_modes", selftest_pod4_lower_modes),
    ("pod5_lean_modes", selftest_pod5_modes),
    ("walk_requires_sync", selftest_walk_gate),
    ("walk_scope_and_filter", selftest_walk_scope),
    ("walk_empty_and_invalid_json", selftest_walk_empty_and_invalid),
    ("max_report_truncation", selftest_max_report),
    ("json_out_and_determinism", selftest_json_out_and_determinism),
    ("missing_inputs", selftest_missing_inputs),
)


def run_selftest(max_report: int) -> tuple[int, dict]:
    cases: list[dict] = []
    for name, fn in SELFTEST_CASES:
        try:
            ok, detail = fn()
        except Exception as exc:  # detail must stay deterministic: type name only
            ok, detail = False, f"exception {type(exc).__name__}"
        cases.append({"name": name, "passed": bool(ok), "detail": str(detail)})
    exit_code = EXIT_OK if all(c["passed"] for c in cases) else EXIT_VERIFY_FAILED
    doc = assemble("selftest", exit_code, [], [], max_report, selftest_cases=cases)
    return exit_code, doc


# ---------------------------------------------------------------------------
# CLI surface
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    parser = _Parser(
        prog="mock_verifier_cli.py",
        description=(
            "MOCK verifier CLI prototype (w19). Not the shared verifier; see "
            "CLI_CONTRACT.md. Discovery (--walk) is refused until --sync."
        ),
        allow_abbrev=False,
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--selftest", action="store_true", help="run deterministic contract self-tests and exit")
    mode.add_argument("--discrete", metavar="PATH", help="verify one discrete Z7^d witness JSON")
    mode.add_argument("--torus", metavar="PATH", help="verify one exact rational continuous-torus witness JSON")
    mode.add_argument("--pod4-manifest", metavar="PATH", help="verify one Pod-4 upper/lower manifest envelope")
    mode.add_argument("--pod5-manifest", metavar="PATH", help="verify one Pod-5 Lean manifest envelope")
    mode.add_argument("--walk", action="store_true", help="discover and verify artifacts in Pod-1..5 Round-1 dirs (requires --sync)")
    parser.add_argument("--half", choices=("auto", "upper", "lower"), default="auto", help="Pod-4 half for --pod4-manifest (default auto)")
    parser.add_argument("--pod-dir", action="append", default=[], metavar="POD", help="with --walk: pod1..pod5, canonical name, or a path inside one of them (repeatable)")
    parser.add_argument("--sync", action="store_true", help="attest that the root signalled the Round-1 hard sync (required for --walk)")
    parser.add_argument("--root", default=None, metavar="DIR", help="campaign root (default: parent of the checks/ directory containing the verifier)")
    parser.add_argument("--json-out", default=None, metavar="PATH", help="write the identical canonical JSON result to PATH (atomic)")
    parser.add_argument("--max-report", type=int, default=DEFAULT_MAX_REPORT, metavar="N", help=f"cap items/cases/errors lists (default {DEFAULT_MAX_REPORT}; 0 = unlimited); summary counts stay exact")
    return parser


def _default_root() -> Path:
    # The shared verifier lives at <campaign>/checks/verify_lower_and_quantum.py.
    return Path(__file__).resolve().parent.parent


def _display_path(path: Path, root: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except (ValueError, OSError):
        return path.as_posix()


def _write_json_out(path_str: str, data: bytes) -> str | None:
    out = Path(path_str)
    try:
        if out.is_dir():
            return "json-out path is a directory"
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_name(f".{out.name}.tmp.{os.getpid()}")
        try:
            tmp.write_bytes(data)
            os.replace(tmp, out)
        finally:
            if tmp.exists():
                try:
                    tmp.unlink()
                except OSError:
                    pass
    except OSError as exc:
        return f"{type(exc).__name__}"
    return None


def execute(argv: list[str], *, allow_json_out: bool = True) -> tuple[int, dict]:
    try:
        args = build_parser().parse_args(argv)
    except UsageError as exc:
        return EXIT_USAGE, error_doc("unknown", exc.code, exc.message, DEFAULT_MAX_REPORT, EXIT_USAGE)

    max_report = int(args.max_report)
    if max_report < 0:
        return EXIT_USAGE, error_doc("unknown", "max_report_negative", "--max-report must be >= 0 (0 = unlimited)", DEFAULT_MAX_REPORT, EXIT_USAGE)

    json_out = args.json_out if allow_json_out else None
    root = Path(args.root).resolve() if args.root is not None else _default_root()

    def finish(code: int, doc: dict) -> tuple[int, dict]:
        if json_out is not None:
            err = _write_json_out(json_out, canonical_text(doc).encode("ascii"))
            if err is not None:
                return EXIT_INPUT_ERROR, error_doc(doc.get("mode", "unknown"), "json_out_write_failed", err, max_report, EXIT_INPUT_ERROR)
        return code, doc

    # Cross-option validation (stable usage errors).
    if args.pod_dir and not args.walk:
        return EXIT_USAGE, error_doc("unknown", "pod_dir_only_with_walk", "--pod-dir is only valid with --walk", max_report, EXIT_USAGE)
    if args.sync and not args.walk:
        return EXIT_USAGE, error_doc("unknown", "sync_only_with_walk", "--sync is only valid with --walk", max_report, EXIT_USAGE)
    if args.half != "auto" and args.pod4_manifest is None:
        return EXIT_USAGE, error_doc("unknown", "half_only_with_pod4", "--half is only valid with --pod4-manifest", max_report, EXIT_USAGE)

    if args.selftest:
        code, doc = run_selftest(max_report)
        return finish(code, doc)

    if args.discrete is not None or args.torus is not None or args.pod4_manifest is not None or args.pod5_manifest is not None:
        if args.discrete is not None:
            mode, raw_arg, kind = "discrete", args.discrete, "discrete"
        elif args.torus is not None:
            mode, raw_arg, kind = "torus", args.torus, "torus"
        elif args.pod4_manifest is not None:
            mode, raw_arg, kind = "pod4_manifest", args.pod4_manifest, "pod4"
        else:
            mode, raw_arg, kind = "pod5_lean", args.pod5_manifest, "pod5"
        path = Path(raw_arg)
        try:
            raw = path.read_bytes()
        except OSError as exc:
            return EXIT_INPUT_ERROR, error_doc(
                mode,
                "input_missing",
                f"cannot read input: {type(exc).__name__}",
                max_report,
                EXIT_INPUT_ERROR,
                path=raw_arg,
            )
        display = _display_path(path, root)
        if kind == "discrete":
            item = verify_discrete(raw, display)
        elif kind == "torus":
            item = verify_torus(raw, display)
        elif kind == "pod4":
            item = verify_pod4(raw, display, path.resolve().parent, requested_half=args.half)
        else:
            item = verify_pod5(raw, display, path.resolve().parent)
        exit_code = EXIT_OK if item["status"] == "pass" else EXIT_VERIFY_FAILED
        doc = assemble(mode, exit_code, [item], [], max_report)
        return finish(exit_code, doc)

    if args.walk:
        if not args.sync:
            return EXIT_USAGE, error_doc(
                "walk",
                "sync_required",
                "--walk requires --sync (operator attestation that the root signalled the Round-1 hard sync); refusing discovery before sync",
                max_report,
                EXIT_USAGE,
            )
        code, doc = run_walk(root, list(args.pod_dir), max_report)
        return finish(code, doc)

    return EXIT_USAGE, error_doc(
        "unknown",
        "mode_required",
        "choose one of --selftest, --discrete PATH, --torus PATH, --pod4-manifest PATH, --pod5-manifest PATH, or --walk",
        max_report,
        EXIT_USAGE,
    )


def main(argv: list[str] | None = None) -> int:
    if argv is None:
        argv = sys.argv[1:]
    try:
        code, doc = execute(list(argv))
    except SystemExit:
        raise
    except Exception as exc:  # deterministic internal-error document, never a traceback on stdout
        code = EXIT_INTERNAL_ERROR
        doc = error_doc("unknown", "internal_error", type(exc).__name__, DEFAULT_MAX_REPORT, EXIT_INTERNAL_ERROR)
    sys.stdout.write(canonical_text(doc))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
