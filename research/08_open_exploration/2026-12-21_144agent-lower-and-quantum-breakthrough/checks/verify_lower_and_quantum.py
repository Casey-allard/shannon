#!/usr/bin/env python3
"""Standalone deterministic verifier for the 2026-12-21 lower-bound/quantum campaign.

Coverage
--------
1. Discrete Z_7^d independent-set witnesses (WITNESS_FORMAT.md):
   exact integer parsing, duplicate/range checks, and two independent conflict
   methods: a big-integer bitset over point indices, and a direct cyclic
   Chebyshev/L_infinity pairwise check (exact int64 numpy or pure Python).
2. Exact rational continuous-torus witnesses on (R / (7/2) Z)^d:
   fractions.Fraction parsing only for certification (never floats), exact
   cyclic L_infinity >= 1 for every pair, exact count, exact baseline comparison.
3. Pod-4 quantum manifests:
   * npa_degree4: requires CLARABEL-only, level 4, primal/dual objectives,
     residuals, PSD minimum eigenvalues, and a verified dual-eigenvalue
     receipt (matrix files or explicit eigenvalue list) with a positive margin
     against the claimed threshold.  SCS-only manifests are rejected.
   * povm_code: C7 strong-square m=11 POVM code witness verification (PSD
     effects, Hermitian, equal completeness per message, trace normalisation,
     rank-one Gram consistency when vectors are supplied, and orthogonality
     residual < 1e-12 on every confusable pair of distinct messages).
4. Pod-5 Lean manifests: comment/string-aware static scan for
   sorry/admit/axiom/native_decide, exit-code and Lean version checks, and
   parsing of Lean kernel `#print axioms` captures with allowed axioms strictly
   {propext, Classical.choice, Quot.sound}.  Optional --rerun-lean re-executes
   the manifest's recorded command independently.

CLI
---
  verify_lower_and_quantum.py --selftest
  verify_lower_and_quantum.py --witness PATH [--witness PATH ...]
  verify_lower_and_quantum.py --manifest PATH [--manifest PATH ...]
  verify_lower_and_quantum.py --scan-dir POD_DIR [--scan-dir ...]
  verify_lower_and_quantum.py ... [--json-out PATH] [--rerun-lean] [--schema]

All modes print one deterministic JSON report to stdout (sorted keys).  Exit
code 0 iff every verified object passes; 1 if any check fails; 2 on usage/IO
errors from the command line itself.

Environment: run as
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      checks/verify_lower_and_quantum.py --selftest
No network, no GPU, no OR-Tools, no package installation.  numpy is imported
lazily and only for exact integer vectorisation / Hermitian eigen-decomposition
of Pod-4 receipts and self-test fixtures.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

TOOL = "verify_lower_and_quantum.py"
VERSION = "1.1.0"

BASELINE_STR = "3.2588407547461085"
BASELINE = Fraction(BASELINE_STR)
HALF = Fraction(7, 2)
ONE = Fraction(1)
ALLOWED_AXIOMS = ("propext", "Classical.choice", "Quot.sound")
ALLOWED_AXIOMS_SET = frozenset(ALLOWED_AXIOMS)

# Acceptance tolerances for Pod-4 quantum receipts (documented in pod README).
NPA_LEVEL = 4
NPA_GAP_TOL = 1e-6
NPA_RESIDUAL_TOL = 1e-6
NPA_PSD_TOL = 1e-7
NPA_EIG_MATCH_TOL = 1e-6
NPA_MIN_MARGIN = 1e-6

POVM_TRACE_TOL = 1e-9
POVM_HERM_TOL = 1e-9
POVM_PSD_TOL = 1e-9
POVM_COMPLETE_TOL = 1e-9
POVM_GRAM_TOL = 1e-12
POVM_ORTHO_TOL = 1e-12
POVM_RANK_TOL = 1e-9

LEAN_VERSION_REQUIRED = "4.32.2"
LEAN_FORBIDDEN_TOKENS = (
    "sorry", "admit", "sorryAx", "axiom", "unsafe", "partial",
    "implemented_by", "extern", "csimp", "native_decide", "bv_decide",
    "ofReduceBool", "ofReduceNat", "trustCompiler", "skipKernelTC",
    "by_elab", "by_elabq", "run_cmd", "run_elab", "run_meta", "run_tac",
    "run_tacq", "run_io", "initialize", "builtin_initialize", "macro",
    "macro_rules", "syntax", "elab", "elab_rules", "declare_syntax_cat",
    "simproc", "addDecl", "addDeclCore", "addAndCompile", "addAsAxiom",
    "addDeclWithoutChecking", "mkSorry", "evalExpr", "evalConst",
    "dbg_trace", "dbgTrace", "prelude", "leading_parser", "trailing_parser",
)
LEAN_FORBIDDEN_HASH_TOKENS = ("#eval", "#eval!", "#exit", "#guard_msgs", "#guard_panic", "#info_trees")
LEAN_EXPECTED_COMMIT = "f3b06c705e6c85f5314019d5d3baab0fec5b580c"
LEAN_PINNED_SHA256 = "1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554"
LEAN_PINNED_CANDIDATES = (
    Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.32.2" / "bin" / "lean",
    Path("/opt/homebrew/bin/lean"),
)
_LEAN_FORBIDDEN_WORD_RE = re.compile(
    r"(?<![A-Za-z0-9_'])(?P<tok>"
    + "|".join(sorted((re.escape(t) for t in LEAN_FORBIDDEN_TOKENS), key=len, reverse=True))
    + r")(?![A-Za-z0-9_'])"
)
_LEAN_FORBIDDEN_HASH_RE = re.compile(
    r"(?<![A-Za-z0-9_'])(?P<tok>"
    + "|".join(re.escape(t) for t in sorted(LEAN_FORBIDDEN_HASH_TOKENS, key=len, reverse=True))
    + r")(?![A-Za-z0-9_])"
)
_LEAN_FORBIDDEN_OPTION_RE = re.compile(
    r"(?<![A-Za-z0-9_'])set_option[ \t]+"
    r"(?P<opt>(?:debug|compiler|sat|bootstrap|internal|interpreter|aesop)\.[A-Za-z0-9_.]+"
    r"|warn\.sorry|trace\.profiler\.[A-Za-z0-9_.]+)"
)
_LEAN_INIT_IMPORT_RE = re.compile(r"^Init(?:\.[A-Za-z0-9_]+)*$")


class InputError(ValueError):
    """Strict input/parse error."""


# ---------------------------------------------------------------------------
# Strict JSON and small helpers
# ---------------------------------------------------------------------------

def _reject_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise InputError(f"duplicate JSON object key: {key!r}")
        out[key] = value
    return out


def _reject_constant(token):
    raise InputError(f"non-finite JSON constant rejected: {token}")


def _finite_float(token):
    try:
        value = float(token)
    except (ValueError, OverflowError) as exc:
        raise InputError(f"bad JSON float {token!r}: {exc}") from exc
    if not math.isfinite(value):
        raise InputError(f"non-finite JSON number rejected: {token}")
    return value


def loads_strict(raw: bytes):
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise InputError(f"invalid UTF-8: {exc}") from exc
    try:
        return json.loads(
            text,
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
            parse_float=_finite_float,
        )
    except InputError:
        raise
    except (json.JSONDecodeError, ValueError, RecursionError) as exc:
        raise InputError(f"invalid JSON: {exc}") from exc


def load_json_file(path: Path):
    raw = path.read_bytes()
    return loads_strict(raw), raw


def is_int(value) -> bool:
    """JSON integer, explicitly excluding bool (bool is an int subclass)."""
    return type(value) is int


def is_finite_number(value) -> bool:
    if type(value) is int:
        return True
    if type(value) is float:
        return math.isfinite(value)
    return False


def is_nonempty_str(value) -> bool:
    return isinstance(value, str) and bool(value.strip())


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    try:
        with open(path, "rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                h.update(chunk)
    except Exception:
        return ""
    return h.hexdigest()


def safe_read_bytes(path: Path):
    """Read raw bytes, returning (bytes, error_string)."""
    try:
        return path.read_bytes(), None
    except Exception as exc:
        return None, f"{type(exc).__name__}: {exc}"


def json_safe(value):
    """Replace non-finite floats recursively so JSON output never crashes."""
    if isinstance(value, float):
        if math.isnan(value):
            return "NaN"
        if math.isinf(value):
            return "Infinity" if value > 0 else "-Infinity"
        return value
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    try:
        if hasattr(value, "item") and callable(value.item):
            return json_safe(value.item())
    except Exception:
        pass
    return value


def frac_to_str(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}" if value.denominator != 1 else str(value.numerator)


class Checks:
    """Ordered list of named pass/fail checks for one verified object."""

    def __init__(self):
        self.items = []

    def add(self, name: str, ok: bool, detail=None) -> bool:
        entry = {"name": name, "ok": bool(ok)}
        if detail is not None:
            entry["detail"] = detail
        self.items.append(entry)
        return bool(ok)

    def ok(self) -> bool:
        return all(item["ok"] for item in self.items)

    def failures(self):
        return [item["name"] for item in self.items if not item["ok"]]


def _resolve(base: Path, rel_path: str) -> Path:
    p = Path(rel_path)
    if p.is_absolute():
        return p
    return base / p


def _resolve_existing(base: Path, rel_path: str) -> Path:
    """Resolve relative to manifest dir, then to ancestor campaign roots.

    Pod-5 evidence manifests may record paths relative to the campaign root
    rather than the manifest directory (w16 schema).  Prefer the manifest
    directory, then walk up a bounded number of ancestors looking for the
    recorded relative path.
    """
    p = Path(rel_path)
    if p.is_absolute():
        return p
    cand = base / p
    if cand.exists():
        return cand
    cur = base
    for _ in range(8):
        if cur.parent == cur:
            break
        cur = cur.parent
        cand = cur / p
        if cand.exists():
            return cand
    return base / p


# ---------------------------------------------------------------------------
# Bound certificate (exact rational comparison)
# ---------------------------------------------------------------------------

def exact_bound_certificate(M: int, d: int):
    """Exact Fraction(M) > Baseline**d comparison; no float used for the verdict."""
    if not (is_int(M) and is_int(d) and M >= 1 and d >= 1):
        return {"valid_input": False}
    lhs = Fraction(M)
    rhs = BASELINE ** d
    beats = lhs > rhs
    target = rhs.numerator // rhs.denominator + 1  # least integer strictly > rhs
    try:
        root_float = math.exp(math.log(M) / d)
        root_display = f"{root_float:.15g}"
    except (OverflowError, ValueError):
        root_display = None
    return {
        "valid_input": True,
        "M": M,
        "d": d,
        "baseline": BASELINE_STR,
        "exact_inequality": f"Fraction({M}) > Fraction('{BASELINE_STR}') ** {d}",
        "beats_certified_baseline": bool(beats),
        "minimal_integer_M_to_beat_baseline": int(target),
        "meets_or_exceeds_minimal_target": bool(M >= target),
        "root_M": root_display,
    }


# ---------------------------------------------------------------------------
# Discrete Z_7^d witnesses
# ---------------------------------------------------------------------------

def _discrete_structural(obj):
    """Return (d, points, errors) after strict WITNESS_FORMAT validation."""
    errors = []
    d = obj.get("d")
    if not is_int(d) or not (1 <= d <= 16):
        errors.append("d must be an integer in 1..16")
    points = obj.get("points")
    if not isinstance(points, list):
        errors.append("points must be a list")
        return None, None, errors
    good_points = []
    if is_int(d) and 1 <= d <= 16:
        for idx, point in enumerate(points):
            if not isinstance(point, list):
                errors.append(f"point {idx} is not a list")
                return None, None, errors
            if len(point) != d:
                errors.append(f"point {idx} has length {len(point)} != d={d}")
                return None, None, errors
            for coord in point:
                if not is_int(coord):
                    errors.append(f"point {idx} has non-integer coordinate {coord!r}")
                    return None, None, errors
                if not (0 <= coord <= 6):
                    errors.append(f"point {idx} coordinate {coord} outside [0,6]")
                    return None, None, errors
            good_points.append(tuple(point))
    return d, good_points, errors


def _build_coordinate_value_masks(points, d):
    """Big-int bitmask B[i][v]: bit j set iff point j has coordinate i == v."""
    M = len(points)
    nbytes = (M + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, point in enumerate(points):
        byte_index = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            bufs[i][point[i]][byte_index] |= bit
    return [[int.from_bytes(row[v], "little") for v in range(7)] for row in bufs]


def conflict_bigint_bitmask(points, d):
    """Method A: exact big-int coordinate-value bitsets over point indices.

    For every point j compute the intersection over coordinates i of the union
    of bitsets with coordinate value in {p_i-1, p_i, p_i+1} mod 7.  An
    intersection containing any bit besides j is a conflicting pair.  All
    operations are exact Python big-integer bitwise operations.
    """
    M = len(points)
    if M <= 1:
        return False, None
    masks = _build_coordinate_value_masks(points, d)
    for j, point in enumerate(points):
        cand = None
        for i in range(d):
            v = point[i]
            near = masks[i][(v - 1) % 7] | masks[i][v] | masks[i][(v + 1) % 7]
            cand = near if cand is None else (cand & near)
            # cand always contains bit j; single-bit cand is exactly {j}.
            if (cand & (cand - 1)) == 0:
                break
        if cand & (cand - 1):
            others = cand ^ (1 << j)
            low = others & -others
            k = low.bit_length() - 1
            return True, (j, k)
    return False, None


def _repeat_block_bits(base: int, period: int, reps: int) -> int:
    """Repeat low-period bit pattern `base` every `period` bits `reps` times."""
    if reps < 1:
        raise ValueError("reps must be >= 1")
    res = 0
    block = base
    cnt = 1
    used = 0
    n = reps
    while n:
        if n & 1:
            res |= block << (used * period)
            used += cnt
        n >>= 1
        if n:
            block |= block << (cnt * period)
            cnt <<= 1
    return res


def _coord_zero_six_masks(d: int, j: int):
    s = 7 ** j
    period = 7 * s
    reps = 7 ** (d - j - 1)
    low = (1 << s) - 1
    zero = _repeat_block_bits(low, period, reps)
    six = zero << (6 * s)
    return s, zero, six


def conflict_bigint_grid(points, d):
    """Method A (fast path, d <= 10): big-int bitmask over the 7^d cells.

    B has bit idx(x) = sum_j x_j*7^j for every point x.  Cyclic digit shifts
    along each coordinate build the union S of B shifted by every nonzero
    displacement in {-1,0,1}^d.  A conflict exists iff (S & B) != 0.  All
    operations are exact Python big-integer bitwise operations; duplicate
    points are also caught because two identical cells collapse into one bit
    (callers separately require point uniqueness).
    """
    if not points:
        return False, None
    nbits = 7 ** d
    nbytes = (nbits + 7) // 8
    buf = bytearray(nbytes)
    pow7 = [7 ** j for j in range(d)]
    seen = {}
    for i, point in enumerate(points):
        idx = 0
        for j in range(d):
            idx += point[j] * pow7[j]
        b = idx >> 3
        bit = 1 << (idx & 7)
        if buf[b] & bit:
            return True, (seen.get(idx, i), i)
        buf[b] |= bit
        seen[idx] = i
    B = int.from_bytes(buf, "little")
    if len(points) <= 1:
        return False, None
    S = 0
    for j in range(d):
        s, zero, six = _coord_zero_six_masks(d, j)
        T = S | B
        plus = ((T & ~six) << s) | ((T & six) >> (6 * s))
        minus = ((T & ~zero) >> s) | ((T & zero) << (6 * s))
        S = S | plus | minus
        del T, plus, minus, zero, six
    bad = S & B
    if bad == 0:
        return False, None
    # Diagnostic only: locate a conflicting endpoint without enumerating 3^d.
    # Callers also run the independent direct method which reports a pair.
    return True, None


def conflict_direct_bucketed(points, d):
    """Method B: independent exact direct cyclic check accelerated by
    base-7 bucketing of the first k coordinates (numpy int64 arithmetic).

    For each query point all 3^k neighbour keys (+-1 mod 7 coordinate-wise)
    are located in a sorted bucket table; every candidate is then tested by
    the direct cyclic Chebyshev condition on the remaining coordinates
    (|delta| in {0,1,6} iff min(|delta|,7-|delta|) <= 1).  No bitmask is used.
    Falls back to pairwise direct check if numpy is unavailable.
    """
    M = len(points)
    if M <= 1:
        return False, None
    try:
        import numpy as np  # type: ignore
    except Exception:
        return conflict_direct_cyclic(points, d)
    # choose k: approximate cost (3^k log M + M (3/7)^k (d-k))
    max_k = min(d, 6)
    best_k, best_score = 1, float("inf")
    logm = math.log2(max(M, 2)) + 1.0
    for k in range(1, max_k + 1):
        score = (3 ** k) * logm + M * ((3.0 / 7.0) ** k) * (d - k + 1)
        if score < best_score:
            best_score, best_k = score, k
    k = best_k
    arr = np.array(points, dtype=np.int64)
    pow7_k = 7 ** np.arange(k, dtype=np.int64)
    keys = (arr[:, :k] * pow7_k[None, :]).sum(axis=1)
    order = np.argsort(keys, kind="stable").astype(np.int64)
    sorted_keys = keys[order]
    offsets = np.asarray(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int64)
    R = offsets.shape[0]
    batch_size = 256
    for start in range(0, M, batch_size):
        stop = min(start + batch_size, M)
        q_idx = np.arange(start, stop, dtype=np.int64)
        Q = arr[start:stop, :k]
        nkeys = (((Q[:, None, :] + offsets[None, :, :]) % 7) * pow7_k[None, None, :]).sum(axis=2)
        nkeys = nkeys.reshape(-1)
        left = np.searchsorted(sorted_keys, nkeys, side="left")
        right = np.searchsorted(sorted_keys, nkeys, side="right")
        counts = (right - left).reshape(-1)
        sel = np.flatnonzero(counts > 0)
        if sel.size == 0:
            continue
        cnt = counts[sel]
        rows_local = sel // R
        pair_row = np.repeat(q_idx[rows_local], cnt)
        starts = left[sel]
        cum = np.cumsum(cnt)
        prior = cum - cnt
        within = np.arange(int(cnt.sum()), dtype=np.int64) - np.repeat(prior, cnt)
        cand_pos = np.repeat(starts, cnt) + within
        cand_idx = order[cand_pos]
        if k < d:
            qrem = arr[pair_row, k:]
            crem = arr[cand_idx, k:]
            ad = np.abs(qrem - crem)
            conflict = ((ad <= 1) | (ad == 6)).all(axis=1)
        else:
            conflict = np.ones(pair_row.size, dtype=bool)
        conflict &= pair_row != cand_idx
        if bool(conflict.any()):
            pos = int(np.flatnonzero(conflict)[0])
            i = int(pair_row[pos])
            j = int(cand_idx[pos])
            return True, ((i, j) if i < j else (j, i))
    return False, None


def conflict_direct_cyclic(points, d):
    """Method B: independent direct cyclic-coordinate Chebyshev check.

    Uses exact int64 numpy vectorisation where available (coordinates in 0..6,
    all differences are small exact integers), else a pure-Python double loop.
    """
    M = len(points)
    if M <= 1:
        return False, None
    try:
        import numpy as np  # type: ignore
    except Exception:
        np = None
    if np is not None:
        arr = np.array(points, dtype=np.int64)
        for i in range(M - 1):
            diff = arr[i + 1:] - arr[i]
            np.abs(diff, out=diff)
            alt = 7 - diff
            np.minimum(diff, alt, out=diff)
            bad = np.all(diff <= 1, axis=1)
            if bool(bad.any()):
                j = i + 1 + int(np.argmax(bad))
                return True, (i, j)
        return False, None
    for i in range(M - 1):
        a = points[i]
        for j in range(i + 1, M):
            b = points[j]
            near = True
            for k in range(d):
                dx = abs(a[k] - b[k])
                if min(dx, 7 - dx) > 1:
                    near = False
                    break
            if near:
                return True, (i, j)
    return False, None


def verify_discrete(obj, path_str: str, raw: bytes):
    chk = Checks()
    kind_ok = obj.get("kind") == "discrete_z7"
    chk.add("schema.kind", kind_ok, obj.get("kind"))
    wid = obj.get("witness_id")
    chk.add("schema.witness_id", is_nonempty_str(wid), wid if isinstance(wid, str) else None)
    source = obj.get("source")
    source_ok = (
        isinstance(source, dict)
        and is_nonempty_str(source.get("pod"))
        and is_nonempty_str(source.get("agent"))
        and is_nonempty_str(source.get("method"))
    )
    chk.add("schema.source", source_ok, "source.pod, source.agent and source.method must be non-empty strings")
    if "notes" in obj:
        chk.add("schema.notes_type", isinstance(obj.get("notes"), str), type(obj.get("notes")).__name__)

    d, points, errors = _discrete_structural(obj)
    chk.add("schema.d", is_int(obj.get("d")) and 1 <= obj.get("d", 0) <= 16, obj.get("d"))
    chk.add("schema.claimed_M", is_int(obj.get("claimed_M")) and obj.get("claimed_M", 0) >= 1, obj.get("claimed_M"))
    if isinstance(obj.get("points"), list) and is_int(obj.get("claimed_M")):
        chk.add("schema.claimed_M_matches", obj.get("claimed_M") == len(obj.get("points")),
                f"claimed_M={obj.get('claimed_M')} len(points)={len(obj.get('points'))}")
    chk.add("schema.points_integer_range", not errors, errors or "ok")

    details = {
        "d": obj.get("d"),
        "claimed_M": obj.get("claimed_M"),
        "len_points": len(obj.get("points")) if isinstance(obj.get("points"), list) else None,
        "sha256": sha256_bytes(raw),
    }
    accepted = False
    if not errors and points is not None:
        M = len(points)
        unique = set(points)
        dup_ok = len(unique) == M
        chk.add("duplicates_unique", dup_ok, f"unique={len(unique)} len={M}")
        if d <= 10:
            method_a = "bigint_grid_shifted_union"
            conf_a, pair_a = conflict_bigint_grid(points, d)
        else:
            method_a = "bigint_index_coordinate_value_bitsets"
            conf_a, pair_a = conflict_bigint_bitmask(points, d)
        pair_detail_a = None if not conf_a else ({"pair": list(pair_a)} if pair_a is not None else {"pair": None})
        chk.add("conflict_bigint_bitmask", not conf_a, pair_detail_a)
        method_b = "direct_bucketed_cyclic_chebyshev"
        conf_b, pair_b = conflict_direct_bucketed(points, d)
        pair_detail_b = None if not conf_b else ({"pair": list(pair_b)} if pair_b is not None else {"pair": None})
        chk.add("conflict_direct_cyclic", not conf_b, pair_detail_b)
        methods_agree = bool(conf_a) == bool(conf_b)
        chk.add("methods_agree", methods_agree, {"bigint_conflict": bool(conf_a), "direct_conflict": bool(conf_b)})
        details["bigint_point_count"] = M
        details["methods"] = {"bigint": method_a, "direct": method_b}
        cert = exact_bound_certificate(M, d)
        details["bound_certificate"] = cert
        if dup_ok and not conf_a and not conf_b and methods_agree:
            accepted = True
        if cert.get("beats_certified_baseline"):
            details["beats_certified_baseline"] = True
        else:
            details["beats_certified_baseline"] = False
    ok = chk.ok()
    return {
        "kind": "discrete_z7",
        "id": wid if isinstance(wid, str) else None,
        "path": path_str,
        "ok": ok,
        "accepted": bool(ok and accepted),
        "status": "verified" if (ok and accepted) else "rejected",
        "checks": chk.items,
        "details": details,
    }


# ---------------------------------------------------------------------------
# Continuous-torus rational witnesses
# ---------------------------------------------------------------------------

_RAT_COORD_RE = re.compile(r"[+-]?[0-9]+(?:/[0-9]+)?")


def parse_rational_coord(value, where: str) -> Fraction:
    if type(value) is int:
        return Fraction(value)
    if type(value) is bool:
        raise InputError(f"{where}: boolean is not a rational coordinate")
    if isinstance(value, str):
        # fullmatch: Python's `$` would also match before a trailing newline,
        # and Fraction() strips whitespace; the witness format is strict.
        if not _RAT_COORD_RE.fullmatch(value):
            raise InputError(f"{where}: bad rational string {value!r}")
        try:
            return Fraction(value)
        except (ValueError, ZeroDivisionError) as exc:
            raise InputError(f"{where}: bad rational {value!r}: {exc}") from exc
    raise InputError(f"{where}: coordinate must be integer or rational string, got {type(value).__name__}")


def _torus_fraction_pairwise(points, d):
    """Exact Fraction pairwise cyclic L_infinity conflict check."""
    M = len(points)
    half = HALF
    one = ONE
    for i in range(M - 1):
        a = points[i]
        for j in range(i + 1, M):
            b = points[j]
            near = True
            for k in range(d):
                dx = a[k] - b[k]
                if dx < 0:
                    dx = -dx
                alt = half - dx
                cyc = dx if dx <= alt else alt
                if cyc >= one:
                    near = False
                    break
            if near:
                return True, (i, j)
    return False, None


def _torus_integer_pairwise(points, d):
    """Exact integer certificate equivalent to Fraction check (LCM scaling).

    Let D = lcm(2, all coordinate denominators), P = 7D/2.  Each coordinate is
    x = a/D with 0 <= a < P, exactly.  Cyclic L_infinity distance >= 1 iff for
    every pair some coordinate has min(|a-b|, P-|a-b|) >= D.  Only exact
    integers (numpy int64 if safely sized, else Python big ints) are used.
    """
    M = len(points)
    D = 1
    for point in points:
        for x in point:
            D = math.lcm(D, x.denominator)
    if D % 2:
        D *= 2
    P = 7 * D // 2
    A = [[int(x * D) for x in point] for point in points]
    fits_int64 = P < (1 << 62) and D < (1 << 62)
    if fits_int64:
        try:
            import numpy as np  # type: ignore
        except Exception:
            np = None
    else:
        np = None
    if np is not None:
        arr = np.array(A, dtype=np.int64)
        for i in range(M - 1):
            diff = arr[i + 1:] - arr[i]
            np.abs(diff, out=diff)
            alt = P - diff
            np.minimum(diff, alt, out=diff)
            bad = np.all(diff < D, axis=1)
            if bool(bad.any()):
                j = i + 1 + int(np.argmax(bad))
                return True, (i, j)
        return False, None
    for i in range(M - 1):
        a = A[i]
        for j in range(i + 1, M):
            b = A[j]
            near = True
            for k in range(d):
                delta = a[k] - b[k]
                if delta < 0:
                    delta = -delta
                alt = P - delta
                cyc = delta if delta <= alt else alt
                if cyc >= D:
                    near = False
                    break
            if near:
                return True, (i, j)
    return False, None


def verify_torus(obj, path_str: str, raw: bytes):
    chk = Checks()
    chk.add("schema.kind", obj.get("kind") == "continuous_torus", obj.get("kind"))
    wid = obj.get("witness_id")
    chk.add("schema.witness_id", is_nonempty_str(wid), wid if isinstance(wid, str) else None)
    source = obj.get("source")
    source_ok = (
        isinstance(source, dict)
        and is_nonempty_str(source.get("pod"))
        and is_nonempty_str(source.get("agent"))
        and is_nonempty_str(source.get("method"))
    )
    chk.add("schema.source", source_ok, "source.pod, source.agent and source.method must be non-empty strings")
    if "notes" in obj:
        chk.add("schema.notes_type", isinstance(obj.get("notes"), str), type(obj.get("notes")).__name__)
    d = obj.get("d")
    d_ok = is_int(d) and 1 <= d <= 16
    chk.add("schema.d", d_ok, d)
    claimed = obj.get("claimed_M")
    chk.add("schema.claimed_M", is_int(claimed) and claimed >= 1, claimed)
    points_raw = obj.get("points")
    points_ok = isinstance(points_raw, list)
    chk.add("schema.points_list", points_ok, None if points_ok else "points must be a list")
    details = {
        "d": d,
        "claimed_M": claimed,
        "len_points": len(points_raw) if points_ok else None,
        "sha256": sha256_bytes(raw),
    }
    accepted = False
    if d_ok and points_ok and is_int(claimed) and claimed >= 1:
        chk.add("schema.claimed_M_matches", claimed == len(points_raw),
                f"claimed_M={claimed} len(points)={len(points_raw)}")
        errors = []
        parsed = []
        for idx, point in enumerate(points_raw):
            if not isinstance(point, list):
                errors.append(f"point {idx} is not a list")
                continue
            if len(point) != d:
                errors.append(f"point {idx} length {len(point)} != d={d}")
                continue
            row = []
            for k, value in enumerate(point):
                try:
                    x = parse_rational_coord(value, f"point {idx} coord {k}")
                except InputError as exc:
                    errors.append(str(exc))
                    row = None
                    break
                if not (0 <= x < HALF):
                    errors.append(f"point {idx} coord {k} = {frac_to_str(x)} outside [0, 7/2)")
                    row = None
                    break
                row.append(x)
            if row is not None:
                parsed.append(tuple(row))
        chk.add("schema.coords_exact_rational_in_range", not errors, errors or "ok")
        details["rational_parse_errors"] = errors
        if not errors and len(parsed) == len(points_raw):
            unique = set(parsed)
            dup_ok = len(unique) == len(parsed)
            chk.add("duplicates_unique", dup_ok, f"unique={len(unique)} len={len(parsed)}")
            M = len(parsed)
            pairs = M * (M - 1) // 2 * d
            # Exact Fraction pairwise is the certification route for ordinary
            # sizes; for large sets the equivalent exact integer LCM scaling
            # avoids slow Fraction arithmetic while remaining float-free.
            if pairs <= 120_000:
                method = "exact_fraction_pairwise"
                conf, pair = _torus_fraction_pairwise(parsed, d)
            else:
                method = "exact_integer_lcm_pairwise"
                conf, pair = _torus_integer_pairwise(parsed, d)
                # Deterministic cross-check of the scaling equivalence on a
                # spread of pairs using fractions.Fraction directly.
                if M >= 2:
                    step = max(1, M // 17)
                    cross_ok = True
                    for i in range(0, M - 1, step):
                        for j in range(i + 1, M, max(1, M // 13)):
                            a = parsed[i]
                            b = parsed[j]
                            near = True
                            for k in range(d):
                                dx = abs(a[k] - b[k])
                                cyc = min(dx, HALF - dx)
                                if cyc >= ONE:
                                    near = False
                                    break
                            # A single true conflict would have been reported;
                            # for passing sets every sampled pair must be far.
                            if near:
                                cross_ok = False
                    chk.add("fraction_crosscheck_sample", cross_ok, "sampled exact Fraction pairs all non-confusable")
            chk.add("conflict_certificate", not conf, None if not conf else {"pair": list(pair), "method": method})
            details["method"] = method
            details["pairs_checked"] = M * (M - 1) // 2
            details["exact_bound_certificate"] = exact_bound_certificate(M, d)
            if dup_ok and not conf:
                accepted = True
    ok = chk.ok()
    return {
        "kind": "continuous_torus",
        "id": wid if isinstance(wid, str) else None,
        "path": path_str,
        "ok": ok,
        "accepted": bool(ok and accepted),
        "status": "verified" if (ok and accepted) else "rejected",
        "checks": chk.items,
        "details": details,
    }


# ---------------------------------------------------------------------------
# Numpy / matrix helpers for quantum manifests
# ---------------------------------------------------------------------------

def _require_numpy():
    try:
        import numpy as np  # type: ignore
    except Exception as exc:  # pragma: no cover
        raise InputError(f"numpy is required for quantum manifest verification: {exc}") from exc
    return np


def _matrix_dtype_kind_ok(arr) -> bool:
    kind = getattr(arr.dtype, "kind", "")
    return kind in ("f", "i", "u", "c")


def _load_declared_matrix(np, entry, base: Path, chk: Checks, label: str):
    """Load a .npy/.npz matrix entry, verify provenance/shape/Hermiticity/PSD."""
    if not isinstance(entry, dict):
        chk.add(f"{label}.entry", False, "matrix entry must be an object")
        return None
    path_field = entry.get("path")
    if not is_nonempty_str(path_field):
        chk.add(f"{label}.path", False, "missing path")
        return None
    target = _resolve_existing(base, path_field)
    if not target.is_file():
        chk.add(f"{label}.exists", False, str(path_field))
        return None
    raw_sha = sha256_file(target)
    declared_sha = entry.get("sha256")
    chk.add(f"{label}.sha256", declared_sha == raw_sha, {"declared": declared_sha, "actual": raw_sha})
    key = entry.get("key")
    arr = None
    try:
        if target.suffix == ".npy":
            arr = np.load(target, allow_pickle=False)
        elif target.suffix == ".npz":
            with np.load(target, allow_pickle=False) as z:
                keys = list(z.files)
                use_key = key if is_nonempty_str(key) else (keys[0] if len(keys) == 1 else None)
                if use_key is None or use_key not in keys:
                    chk.add(f"{label}.npz_key", False, {"keys": keys, "requested": key})
                    return None
                arr = z[use_key]
        else:
            chk.add(f"{label}.format", False, f"unsupported matrix file suffix {target.suffix!r}")
            return None
    except Exception as exc:
        chk.add(f"{label}.load", False, f"{type(exc).__name__}: {exc}")
        return None
    arr = np.asarray(arr)
    if not isinstance(arr, np.ndarray) or arr.ndim != 2:
        chk.add(f"{label}.ndim", False, "matrix must be 2-D")
        return None
    ok_dtype = _matrix_dtype_kind_ok(arr)
    chk.add(f"{label}.numeric_dtype", ok_dtype, str(arr.dtype))
    shape_decl = entry.get("shape")
    shape_ok = (
        isinstance(shape_decl, list)
        and len(shape_decl) == 2
        and all(is_int(x) and x >= 0 for x in shape_decl)
        and list(shape_decl) == list(arr.shape)
    )
    chk.add(f"{label}.shape", shape_ok, {"declared": shape_decl, "actual": list(arr.shape)})
    if "dtype" in entry:
        chk.add(f"{label}.dtype", str(entry.get("dtype")) == str(arr.dtype),
                {"declared": entry.get("dtype"), "actual": str(arr.dtype)})
    if not ok_dtype or arr.size == 0:
        return None
    work = arr.astype(np.complex128 if arr.dtype.kind == "c" else np.float64, copy=False)
    finite = bool(np.isfinite(work).all())
    chk.add(f"{label}.finite", finite)
    if not finite:
        return None
    herm_err = float(np.max(np.abs(work - work.conj().T)))
    chk.add(f"{label}.hermitian", herm_err <= 1e-9, {"max_abs_deviation": herm_err})
    if herm_err > 1e-9:
        return None
    eig = np.linalg.eigvalsh(work)
    min_eig = float(eig[0])
    chk.add(f"{label}.psd", min_eig >= -NPA_PSD_TOL, {"min_eigenvalue": min_eig, "tol": NPA_PSD_TOL})
    if "min_eigenvalue" in entry:
        claimed = entry.get("min_eigenvalue")
        if is_finite_number(claimed):
            match = abs(float(claimed) - min_eig) <= NPA_EIG_MATCH_TOL * max(1.0, abs(min_eig))
            chk.add(f"{label}.min_eigenvalue_match", match, {"claimed": claimed, "computed": min_eig})
        else:
            chk.add(f"{label}.min_eigenvalue_match", False, "claimed min_eigenvalue is not numeric")
    return {"name": entry.get("name", label), "path": path_field, "sha256": raw_sha,
            "shape": list(arr.shape), "dtype": str(arr.dtype), "min_eigenvalue": min_eig}


def _is_c7_square(graph) -> bool:
    if not isinstance(graph, str):
        return False
    g = graph.replace(" ", "").replace("\\boxtimes", "⊠").lower()
    tokens = ["c7⊠c7", "c7⊠²", "c7⊠2", "c7^2", "c7×c7", "c7xc7", "c7strongc7", "c7strongsquare"]
    return g in tokens


# ---------------------------------------------------------------------------
# Pod-4 NPA degree-4 manifests
# ---------------------------------------------------------------------------

def _collect_numeric(value, prefix=""):
    """Recursively collect (path, numeric) pairs from nested dict/list."""
    out = []
    if isinstance(value, dict):
        for k in sorted(value, key=str):
            out.extend(_collect_numeric(value[k], f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(value, list):
        for i, item in enumerate(value):
            out.extend(_collect_numeric(item, f"{prefix}[{i}]"))
    elif is_finite_number(value):
        out.append((prefix, float(value) if type(value) is float else int(value)))
    return out


def _extract_solver_names(obj):
    names = []

    def add(v):
        if isinstance(v, str):
            names.append(v)
        elif isinstance(v, list):
            for item in v:
                if isinstance(item, str):
                    names.append(item)
                elif isinstance(item, dict):
                    for k in ("name", "solver", "solver_name", "backend", "backend_name"):
                        if isinstance(item.get(k), str):
                            names.append(item[k])
        elif isinstance(v, dict):
            for k in ("name", "solver", "solver_name", "names", "solvers", "used",
                      "backend", "backend_name", "solver_backend"):
                if k in v:
                    add(v[k])

    for key in ("solver", "solver_name", "solvers", "solver_names", "solvers_used", "backend"):
        if key in obj:
            add(obj[key])
    return names


def verify_npa(obj, path_str: str, raw: bytes, base: Path):
    np = _require_numpy()
    chk = Checks()
    kind = obj.get("manifest_kind", obj.get("kind"))
    chk.add("schema.manifest_kind", kind == "npa_degree4", kind)
    cid = obj.get("claim_id", obj.get("witness_id", obj.get("id")))
    chk.add("schema.claim_id", is_nonempty_str(cid), cid if isinstance(cid, str) else None)
    claim_type_raw = obj.get("claim_type")
    if isinstance(claim_type_raw, str):
        claim_type = claim_type_raw.strip().lower()
    else:
        claim = obj.get("claim") if isinstance(obj.get("claim"), str) else ""
        claim_l = claim.lower()
        claim_type = "upper" if ("<=" in claim or "upper" in claim or "exclude" in claim) else "diagnostic"
    chk.add("schema.claim_type", claim_type in ("upper", "lower", "diagnostic"), claim_type_raw)
    solver_names = _extract_solver_names(obj)
    normalized = sorted({s.strip().upper() for s in solver_names if isinstance(s, str) and s.strip()})
    solver_ok = normalized == ["CLARABEL"]
    scs_flag = bool(obj.get("scs_only")) or bool(obj.get("only_scs")) or bool(obj.get("scs_only_claim"))
    if isinstance(obj.get("solver"), dict):
        scs_flag = scs_flag or bool(obj["solver"].get("scs_only")) or bool(obj["solver"].get("only_scs"))
    chk.add("solver.clarabel_only", solver_ok and not scs_flag,
            {"names": normalized, "scs_only_flag": scs_flag})
    status_val = obj.get("solver_status")
    if isinstance(obj.get("solver"), dict) and "status" in obj["solver"]:
        status_val = obj["solver"].get("status")
    status_norm = status_val.strip().lower() if isinstance(status_val, str) else None
    chk.add("solver.status_decisive", status_norm in ("optimal", "optimal_inaccurate", "solved"),
            status_val)
    level = obj.get("level", obj.get("npa_level", obj.get("degree", obj.get("moment_degree"))))
    level_fields = {}
    for key in ("level", "npa_level", "degree", "moment_degree"):
        if key in obj:
            level_fields[key] = obj[key]
    if isinstance(obj.get("definition"), dict):
        for key in ("moment_degree", "degree", "npa_degree", "level"):
            if key in obj["definition"]:
                level_fields[f"definition.{key}"] = obj["definition"][key]
    levels_ok = bool(level_fields) and all(is_int(v) and v == NPA_LEVEL for v in level_fields.values())
    chk.add("degree.level_4", levels_ok, {"resolved_level": level, "fields": level_fields})
    chk.add("degree.all_level_fields_consistent_4", levels_ok, level_fields)
    definition = obj.get("definition")
    has_definition = False
    if isinstance(definition, str):
        has_definition = bool(definition.strip())
    elif isinstance(definition, dict):
        has_definition = len(definition) > 0
    elif isinstance(definition, list):
        has_definition = len(definition) > 0
    else:
        has_definition = all(k in obj for k in ("moment_basis", "localizers"))
    chk.add("schema.definition", has_definition,
            "definition must be a non-empty string/object/list, or moment_basis+localizers present")

    objectives = obj.get("objectives") if isinstance(obj.get("objectives"), dict) else {}
    primal = objectives.get("primal", objectives.get("primal_objective",
             obj.get("primal_objective", obj.get("primal"))))
    dual = objectives.get("dual", objectives.get("dual_objective",
           obj.get("dual_objective", obj.get("dual"))))
    primal_ok = is_finite_number(primal)
    dual_ok = is_finite_number(dual)
    chk.add("objectives.primal", primal_ok, primal if primal_ok else None)
    chk.add("objectives.dual", dual_ok, dual if dual_ok else None)
    details = {
        "claim_id": cid if isinstance(cid, str) else None,
        "claim_type": claim_type,
        "sha256": sha256_bytes(raw),
        "solver_names": normalized,
        "level": level,
    }
    if primal_ok and dual_ok:
        p = float(primal)
        q = float(dual)
        gap_calc = abs(p - q)
        gap_tol = NPA_GAP_TOL * max(1.0, abs(p), abs(q))
        chk.add("objectives.primal_dual_agreement", gap_calc <= gap_tol,
                {"primal": p, "dual": q, "abs_gap": gap_calc, "tol": gap_tol})
        for key in ("primal_dual_gap", "gap"):
            if key in objectives and is_finite_number(objectives[key]):
                claimed_gap = float(objectives[key])
                chk.add(f"objectives.{key}_consistent",
                        abs(claimed_gap - gap_calc) <= 1e-6 * max(1.0, gap_calc),
                        {"claimed": claimed_gap, "computed": gap_calc})
        details["primal"] = p
        details["dual"] = q
        details["abs_gap"] = gap_calc

    # Residuals
    residuals = obj.get("residuals")
    res_pairs = _collect_numeric(residuals, "residuals") if isinstance(residuals, dict) else []
    for key in ("primal_residual", "dual_residual", "max_residual", "residual"):
        if key in obj:
            if is_finite_number(obj[key]):
                res_pairs.append((key, obj[key]))
    res_detail = {}
    res_bad_paths = []

    def _bad_leaf_paths(value, prefix=""):
        out = []
        if isinstance(value, dict):
            for k in sorted(value, key=str):
                out.extend(_bad_leaf_paths(value[k], f"{prefix}.{k}" if prefix else str(k)))
        elif isinstance(value, list):
            for i, item in enumerate(value):
                out.extend(_bad_leaf_paths(item, f"{prefix}[{i}]"))
        elif not is_finite_number(value):
            out.append(prefix)
        return out

    if isinstance(residuals, dict):
        res_bad_paths.extend(_bad_leaf_paths(residuals, "residuals"))
    chk.add("residuals.entries_numeric", not res_bad_paths, res_bad_paths or "none")
    res_ok = bool(res_pairs)
    if res_bad_paths:
        res_ok = False
    residual_key_tokens = [
        [t for t in re.split(r"[^a-z0-9]+", name.lower()) if t] for name, _ in res_pairs
    ]
    has_primal_res = any("primal" in toks for toks in residual_key_tokens)
    has_dual_res = any(("dual" in toks or "duality" in toks) for toks in residual_key_tokens)
    if not (has_primal_res and has_dual_res):
        res_ok = False
    chk.add("residuals.primal_and_dual_present", has_primal_res and has_dual_res,
            {"has_primal": has_primal_res, "has_dual": has_dual_res})
    for name, val in res_pairs:
        if val < 0 or float(val) > NPA_RESIDUAL_TOL:
            res_ok = False
        res_detail[name] = float(val)
    chk.add("residuals.bounded", res_ok, {"tol": NPA_RESIDUAL_TOL, "values": res_detail})

    # PSD minimum eigenvalues declared
    psd_raw = obj.get("psd_min_eigenvalues", obj.get("psd"))
    psd_pairs = []
    if isinstance(psd_raw, dict):
        psd_pairs = _collect_numeric(psd_raw, "psd")
    elif is_finite_number(psd_raw):
        psd_pairs = [("psd", float(psd_raw))]
    if not psd_pairs:
        for key in ("psd_min_eigenvalue", "min_eigenvalue"):
            if key in obj and is_finite_number(obj[key]):
                psd_pairs.append((key, float(obj[key])))
    psd_bad_paths = _bad_leaf_paths(psd_raw, "psd") if isinstance(psd_raw, (dict, list)) else []
    chk.add("psd.entries_numeric", not psd_bad_paths, psd_bad_paths or "none")
    psd_ok = bool(psd_pairs)
    psd_detail = {}
    for name, val in psd_pairs:
        if float(val) < -NPA_PSD_TOL:
            psd_ok = False
        psd_detail[name] = float(val)
    chk.add("psd.min_eigenvalues_bounded", psd_ok, {"tol": NPA_PSD_TOL, "values": psd_detail})

    # Declared matrices (all treated as PSD blocks)
    matrices = obj.get("matrices", [])
    loaded_matrices = []
    if not isinstance(matrices, list):
        chk.add("matrices.list", False, "matrices must be a list")
        matrices = []
    for idx, entry in enumerate(matrices):
        loaded = _load_declared_matrix(np, entry, base, chk, f"matrix[{idx}]")
        if loaded is not None:
            loaded_matrices.append(loaded)
    details["matrices"] = loaded_matrices

    # Dual receipt
    receipt = obj.get("dual_receipt")
    receipt_ok = isinstance(receipt, dict)
    if claim_type == "upper":
        chk.add("dual_receipt.present", receipt_ok, None if receipt_ok else "upper claim requires dual_receipt")
    else:
        chk.add("dual_receipt.present_if_supplied", (receipt is None) or receipt_ok)
    computed_min_eig = None
    if receipt_ok:
        receipt_matrices = receipt.get("matrices", [])
        eig_list = receipt.get("eigenvalues", receipt.get("dual_eigenvalues"))
        if not isinstance(receipt_matrices, list):
            chk.add("dual_receipt.matrices_list", False, "receipt.matrices must be a list")
            receipt_matrices = []
        rec_loaded = []
        for idx, entry in enumerate(receipt_matrices):
            loaded = _load_declared_matrix(np, entry, base, chk, f"dual_receipt.matrix[{idx}]")
            if loaded is not None:
                rec_loaded.append(loaded)
        eig_vals = []
        if isinstance(eig_list, list) and eig_list:
            eig_vals = [float(x) for x in eig_list if is_finite_number(x)]
            eig_list_ok = len(eig_vals) == len(eig_list)
            chk.add("dual_receipt.eigenvalues_numeric", eig_list_ok, len(eig_list))
            if eig_list_ok:
                chk.add("dual_receipt.eigenvalues_psd", min(eig_vals) >= -NPA_PSD_TOL,
                        {"min_eigenvalue": min(eig_vals), "tol": NPA_PSD_TOL})
        elif eig_list is not None:
            chk.add("dual_receipt.eigenvalues_numeric", False, "eigenvalues must be a non-empty list")
        have_receipt_data = bool(rec_loaded) or bool(eig_vals)
        chk.add("dual_receipt.eigenvalue_data_present", have_receipt_data,
                "receipt needs at least one verified matrix or a non-empty eigenvalues list")
        candidates = []
        if rec_loaded:
            candidates.append(min(x["min_eigenvalue"] for x in rec_loaded))
        if eig_vals:
            candidates.append(min(eig_vals))
        if candidates:
            computed_min_eig = min(candidates)
        details["dual_receipt"] = {
            "matrices": rec_loaded,
            "eigenvalues_count": len(eig_vals),
            "computed_min_eigenvalue": computed_min_eig,
        }
        claimed_min = receipt.get("claimed_min_eigenvalue", receipt.get("min_eigenvalue"))
        if claimed_min is not None:
            if is_finite_number(claimed_min) and computed_min_eig is not None:
                chk.add("dual_receipt.claimed_min_eigenvalue_matches",
                        abs(float(claimed_min) - computed_min_eig) <= NPA_EIG_MATCH_TOL * max(1.0, abs(computed_min_eig)),
                        {"claimed": float(claimed_min), "computed": computed_min_eig})
            else:
                chk.add("dual_receipt.claimed_min_eigenvalue_matches", False, "missing/invalid claimed min eigenvalue")
        if "claimed_dual_objective" in receipt or "dual_objective" in receipt:
            claimed_dual = receipt.get("claimed_dual_objective", receipt.get("dual_objective"))
            if is_finite_number(claimed_dual) and dual_ok:
                tol = NPA_GAP_TOL * max(1.0, abs(float(dual)), abs(float(claimed_dual)))
                chk.add("dual_receipt.claimed_dual_objective_matches",
                        abs(float(claimed_dual) - float(dual)) <= tol,
                        {"claimed": claimed_dual, "objectives_dual": dual})
            else:
                chk.add("dual_receipt.claimed_dual_objective_matches", False, "non-numeric or missing dual objective")
        if claim_type == "upper":
            threshold = receipt.get("threshold", obj.get("threshold", 11.0))
            threshold_ok = is_finite_number(threshold)
            chk.add("dual_receipt.threshold_numeric", threshold_ok, threshold if threshold_ok else None)
            if threshold_ok and dual_ok:
                thr = float(threshold)
                margin = thr - float(dual)
                chk.add("dual_receipt.positive_margin_to_threshold", margin >= NPA_MIN_MARGIN,
                        {"threshold": thr, "dual": float(dual), "margin": margin, "min_margin": NPA_MIN_MARGIN})
                claimed_margin = receipt.get("margin")
                if claimed_margin is not None:
                    if is_finite_number(claimed_margin):
                        chk.add("dual_receipt.claimed_margin_matches",
                                abs(float(claimed_margin) - margin) <= NPA_EIG_MATCH_TOL * max(1.0, abs(margin)),
                                {"claimed": float(claimed_margin), "computed": margin})
                    else:
                        chk.add("dual_receipt.claimed_margin_matches", False, "non-numeric margin")
                claimed_bound = obj.get("claimed_bound", obj.get("claimed_upper_bound"))
                if claimed_bound is not None:
                    if is_finite_number(claimed_bound):
                        chk.add("claim.claimed_bound_consistent", float(claimed_bound) >= float(dual) - NPA_EIG_MATCH_TOL * max(1.0, abs(float(dual))),
                                {"claimed_bound": float(claimed_bound), "dual_objective": float(dual)})
                    else:
                        chk.add("claim.claimed_bound_consistent", False, "non-numeric claimed bound")
                details["threshold"] = thr
                details["margin"] = margin
    ok = chk.ok()
    accepted = bool(ok and claim_type == "upper")
    if claim_type == "lower":
        details["note"] = ("NPA feasibility is a relaxation control; it does not by itself certify a "
                           "zero-error m=12 code or any lower bound.")
    elif claim_type == "diagnostic":
        details["note"] = "Diagnostic NPA manifest; not accepted as an exclusion certificate."
    return {
        "kind": "npa_degree4",
        "id": cid if isinstance(cid, str) else None,
        "path": path_str,
        "ok": ok,
        "accepted": accepted,
        "status": "verified_upper_exclusion" if accepted else ("checks_passed_non_certificate" if ok else "rejected"),
        "checks": chk.items,
        "details": details,
    }


# ---------------------------------------------------------------------------
# Pod-4 POVM code manifests
# ---------------------------------------------------------------------------

def _c7_square_sites_ok(sites) -> bool:
    if not isinstance(sites, list) or len(sites) != 49:
        return False
    seen = set()
    for item in sites:
        if not isinstance(item, list) or len(item) != 2:
            return False
        x, y = item
        if not (is_int(x) and is_int(y) and 0 <= x <= 6 and 0 <= y <= 6):
            return False
        seen.add((x, y))
    return len(seen) == 49


def _c7_square_confusable(p, q) -> bool:
    dx = abs(p[0] - q[0])
    dy = abs(p[1] - q[1])
    return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1


def verify_povm(obj, path_str: str, raw: bytes, base: Path):
    np = _require_numpy()
    chk = Checks()
    kind = obj.get("manifest_kind", obj.get("kind"))
    chk.add("schema.manifest_kind", kind == "povm_code", kind)
    cid = obj.get("claim_id", obj.get("witness_id", obj.get("id")))
    chk.add("schema.claim_id", is_nonempty_str(cid), cid if isinstance(cid, str) else None)
    claim_type_raw = obj.get("claim_type")
    claim_type = claim_type_raw.strip().lower() if isinstance(claim_type_raw, str) else None
    chk.add("schema.claim_type", claim_type in ("povm_m11_code", "povm_control"), claim_type_raw)
    graph = obj.get("graph")
    chk.add("schema.graph_c7_square", _is_c7_square(graph), graph)
    m = obj.get("m")
    m_ok = is_int(m) and m >= 1
    chk.add("schema.m", m_ok, m)
    rank = obj.get("rank")
    chk.add("schema.rank", is_int(rank) and rank >= 1, rank)
    local_dim = obj.get("local_dimension", obj.get("D"))
    chk.add("schema.local_dimension", is_int(local_dim) and local_dim >= 1, local_dim)
    sites = obj.get("sites")
    sites_ok = _c7_square_sites_ok(sites)
    chk.add("schema.sites_all_49_vertices", sites_ok, "sites must be a permutation of all 49 vertices of C7 strong C7")
    if claim_type == "povm_m11_code":
        chk.add("claim.m_equals_11", m == 11, m)
    data = obj.get("data")
    details = {
        "claim_id": cid if isinstance(cid, str) else None,
        "claim_type": claim_type,
        "m": m,
        "rank": rank,
        "local_dimension": local_dim,
        "sha256": sha256_bytes(raw),
    }
    accepted = False
    if sites_ok and m_ok and is_int(rank) and rank >= 1 and isinstance(data, dict):
        path_field = data.get("path")
        declared_sha = data.get("sha256")
        if not is_nonempty_str(path_field):
            chk.add("data.path", False, "data.path missing")
        else:
            target = _resolve_existing(base, path_field)
            if not target.is_file():
                chk.add("data.exists", False, path_field)
            else:
                raw_sha = sha256_file(target)
                chk.add("data.sha256", declared_sha == raw_sha, {"declared": declared_sha, "actual": raw_sha})
                arrays = None
                try:
                    with np.load(target, allow_pickle=False) as z:
                        arrays = {k: np.asarray(z[k]) for k in z.files}
                except Exception as exc:
                    chk.add("data.load_npz", False, f"{type(exc).__name__}: {exc}")
                    arrays = None
                if arrays is not None:
                    rho_key = data.get("rho_key", "rho")
                    eff_key = data.get("effects_key", "effects")
                    vec_key = data.get("vectors_key", "vectors")
                    rho = arrays.get(rho_key)
                    effects = arrays.get(eff_key)
                    vectors = arrays.get(vec_key)
                    chk.add("data.rho_present", rho is not None, rho_key)
                    if rho is not None:
                        rho = np.asarray(rho)
                        shape_ok = rho.ndim == 2 and rho.shape[0] == rho.shape[1] and rho.shape[0] >= 1
                        chk.add("rho.square", shape_ok, list(rho.shape))
                        if shape_ok:
                            r = rho.shape[0]
                            details["rho_dim"] = r
                            chk.add("rho.dim_equals_rank", r == rank, {"rho_dim": r, "rank": rank})
                            chk.add("rho.local_dimension_ge_rank", is_int(local_dim) and local_dim >= r,
                                    {"local_dimension": local_dim, "rho_dim": r})
                            chk.add("rho.numeric_dtype", _matrix_dtype_kind_ok(rho), str(rho.dtype))
                            if _matrix_dtype_kind_ok(rho):
                                work = rho.astype(np.complex128 if rho.dtype.kind == "c" else np.float64, copy=False)
                                rho_finite = bool(np.isfinite(work).all())
                                chk.add("rho.finite", rho_finite)
                                if not rho_finite:
                                    work = np.nan_to_num(work, nan=0.0, posinf=0.0, neginf=0.0)
                                herm_err = float(np.max(np.abs(work - work.conj().T)))
                                chk.add("rho.hermitian", herm_err <= POVM_HERM_TOL, {"max_abs_deviation": herm_err})
                                eig = np.linalg.eigvalsh((work + work.conj().T) / 2)
                                min_eig = float(eig[0])
                                chk.add("rho.psd", min_eig >= -POVM_PSD_TOL, {"min_eigenvalue": min_eig, "tol": POVM_PSD_TOL})
                                trace = complex(np.trace(work))
                                trace_err = abs(trace - 1.0)
                                chk.add("rho.trace_one", trace_err <= POVM_TRACE_TOL,
                                        {"trace": [trace.real, trace.imag], "abs_error": trace_err,
                                         "tol": POVM_TRACE_TOL})
                                numeric_rank = int(np.sum(eig > POVM_RANK_TOL))
                                chk.add("rho.numeric_rank_equals_rank", numeric_rank == rank,
                                        {"numeric_rank": numeric_rank, "rank": rank})
                                details["rho_min_eigenvalue"] = min_eig
                                details["rho_numeric_rank"] = numeric_rank

                    # Determine effects from vectors when necessary.
                    if effects is None and vectors is not None and rho is not None:
                        vv = np.asarray(vectors)
                        if vv.ndim == 3 and _matrix_dtype_kind_ok(vv):
                            effects = vv[..., :, None] * vv[..., None, :].conj()
                            chk.add("effects.derived_from_vectors", True)
                        else:
                            chk.add("vectors.numeric_shape_for_derivation", False,
                                    {"shape": list(vv.shape) if hasattr(vv, "shape") else None,
                                     "dtype": str(vv.dtype) if hasattr(vv, "dtype") else None})
                    if effects is None:
                        chk.add("data.effects_present", False, "effects array missing and cannot be derived from vectors")
                    else:
                        effects = np.asarray(effects)
                        e_ok = True
                        r = (
                            rho.shape[0]
                            if rho is not None and rho.ndim == 2
                            and rho.shape[0] == rho.shape[1] and rho.shape[0] >= 1
                            else None
                        )
                        shape_ok = (
                            effects.ndim == 4
                            and r is not None
                            and effects.shape[0] == m
                            and effects.shape[1] == 49
                            and effects.shape[2] == r
                            and effects.shape[3] == r
                        )
                        chk.add("effects.shape_m_49_r_r", shape_ok,
                                {"shape": list(effects.shape), "expected": [m, 49, r, r]})
                        chk.add("effects.numeric_dtype", bool(_matrix_dtype_kind_ok(effects)), str(effects.dtype))
                        if not (shape_ok and _matrix_dtype_kind_ok(effects) and r is not None):
                            e_ok = False
                        if e_ok:
                            work = effects.astype(np.complex128 if effects.dtype.kind == "c" else np.float64, copy=False)
                            eff_finite = bool(np.isfinite(work).all())
                            chk.add("effects.finite", eff_finite)
                            if not eff_finite:
                                work = np.nan_to_num(work, nan=0.0, posinf=0.0, neginf=0.0)
                            herm_dev = float(np.max(np.abs(work - work.conj().transpose(0, 1, 3, 2)))) if work.size else 0.0
                            chk.add("effects.hermitian", herm_dev <= POVM_HERM_TOL, {"max_abs_deviation": herm_dev})
                            # PSD of every effect
                            min_eigs = []
                            for i in range(m):
                                for u in range(49):
                                    mat = (work[i, u] + work[i, u].conj().T) / 2
                                    min_eigs.append(float(np.linalg.eigvalsh(mat)[0]))
                            emin = min(min_eigs) if min_eigs else 0.0
                            chk.add("effects.psd", emin >= -POVM_PSD_TOL, {"min_eigenvalue": emin, "tol": POVM_PSD_TOL})
                            details["effects_min_eigenvalue"] = emin
                            # Gram consistency with rank-one vectors if provided
                            if vectors is not None:
                                vv = np.asarray(vectors)
                                vshape_ok = vv.ndim == 3 and list(vv.shape) == [m, 49, r]
                                chk.add("vectors.shape_m_49_r", vshape_ok, {"shape": list(vv.shape), "expected": [m, 49, r]})
                                if vshape_ok and _matrix_dtype_kind_ok(vv):
                                    vw = vv.astype(np.complex128 if vv.dtype.kind == "c" else np.float64, copy=False)
                                    outer = vw[..., :, None] * vw[..., None, :].conj()
                                    gram_err = float(np.max(np.abs(work - outer)))
                                    chk.add("gram.effects_equal_vectors_outer", gram_err <= POVM_GRAM_TOL,
                                            {"gram_residual_max_abs": gram_err, "tol": POVM_GRAM_TOL})
                                    details["gram_residual_max_abs"] = gram_err
                                else:
                                    chk.add("vectors.shape_m_49_r", False, "vectors invalid")
                            # equal completeness per message
                            sums = work.sum(axis=1)
                            rho_work = None
                            if rho is not None:
                                rho_arr = np.asarray(rho)
                                if _matrix_dtype_kind_ok(rho_arr) and rho_arr.ndim == 2 and rho_arr.shape[0] == r:
                                    rho_work = rho_arr.astype(np.complex128 if rho_arr.dtype.kind == "c" else np.float64, copy=False)
                            if rho_work is not None:
                                comp_res = max(float(np.linalg.norm(sums[i] - rho_work)) for i in range(m))
                                chk.add("completeness.equal_sum_to_rho", comp_res <= POVM_COMPLETE_TOL,
                                        {"residual_frobenius_max": comp_res, "tol": POVM_COMPLETE_TOL})
                                details["completeness_residual_frobenius_max"] = comp_res
                            else:
                                chk.add("completeness.equal_sum_to_rho", False, "rho unusable")
                            # Orthogonality on confusable pairs of distinct messages
                            max_abs = 0.0
                            max_fro = 0.0
                            worst = None
                            site_coords = [(int(a), int(b)) for a, b in sites]
                            conf_pairs = []
                            for u in range(49):
                                for v in range(49):
                                    if _c7_square_confusable(site_coords[u], site_coords[v]):
                                        conf_pairs.append((u, v))
                            for i in range(m):
                                for j in range(i + 1, m):
                                    for (u, v) in conf_pairs:
                                        prod = work[i, u] @ work[j, v]
                                        if prod.size:
                                            ma = float(np.max(np.abs(prod)))
                                            fr = float(np.linalg.norm(prod))
                                            if fr > max_fro:
                                                max_fro = fr
                                                worst = {"messages": [i, j], "u": u, "v": v}
                                            if ma > max_abs:
                                                max_abs = ma
                            chk.add("orthogonality.confusable_pairs_zero", max_fro < POVM_ORTHO_TOL,
                                    {"residual_frobenius_max": max_fro, "residual_max_abs": max_abs,
                                     "tol": POVM_ORTHO_TOL, "worst": worst,
                                     "confusable_ordered_pairs": len(conf_pairs)})
                            details["orthogonality_residual_frobenius_max"] = max_fro
                            details["orthogonality_residual_max_abs"] = max_abs
                            details["confusable_ordered_pairs"] = len(conf_pairs)
    ok = chk.ok()
    if ok and claim_type == "povm_m11_code" and m == 11 and _is_c7_square(graph):
        accepted = True
    details["note"] = (
        "Synthetic/schema-complete m=11 code certificate."
        if accepted else
        "Not an accepted alpha*(C7^2) lower-bound certificate (control, or checks failed)."
    )
    return {
        "kind": "povm_code",
        "id": cid if isinstance(cid, str) else None,
        "path": path_str,
        "ok": ok,
        "accepted": accepted,
        "status": "verified_m11_code" if accepted else ("checked_noncertificate" if ok else "rejected"),
        "checks": chk.items,
        "details": details,
    }


# ---------------------------------------------------------------------------
# Pod-5 Lean modules
# ---------------------------------------------------------------------------

def strip_lean_comments_and_strings(text: str):
    """Blank comments, string/char/raw-string literals; preserve newlines.

    Handles `--` line comments, nested `/- ... -/` block comments, `"..."`,
    `r"..."` / `r#"..."#` raw strings, and simple `'c'` / `'\\n'` char
    literals (so a quote character inside a char literal cannot misframe a
    following string).  This is a lexical defense-in-depth scanner; kernel
    replay remains the authority.
    """
    n = len(text)
    out = list(text)

    def blank(lo, hi):
        for k in range(lo, min(hi, n)):
            if out[k] != "\n":
                out[k] = " "

    n = len(text)
    i = 0
    while i < n:
        if text.startswith("--", i):
            j = text.find("\n", i)
            if j == -1:
                j = n
            blank(i, j)
            i = j
            continue
        if text.startswith("/-", i):
            depth = 1
            j = i + 2
            while j < n and depth > 0:
                if text.startswith("/-", j):
                    depth += 1
                    j += 2
                elif text.startswith("-/", j):
                    depth -= 1
                    j += 2
                else:
                    j += 1
            blank(i, j)
            i = j
            continue
        c = text[i]
        if c in "rR":
            k = i + 1
            hashes = 0
            while k < n and text[k] == "#":
                hashes += 1
                k += 1
            if k < n and text[k] == '"':
                k += 1
                end_marker = '"' + "#" * hashes
                e = text.find(end_marker, k)
                if e == -1:
                    e = n
                else:
                    e += len(end_marker)
                blank(i, e)
                i = e
                continue
        if c == '"':
            j = i + 1
            while j < n:
                if text[j] == "\\":
                    j += 2
                    continue
                if text[j] == '"':
                    j += 1
                    break
                j += 1
            blank(i, j)
            i = j
            continue
        if c == "'":
            if i + 2 < n and text[i + 1] != "\\" and text[i + 2] == "'" and text[i + 1] != "'":
                blank(i, i + 3)
                i += 3
                continue
            if i + 3 < n and text[i + 1] == "\\" and text[i + 3] == "'":
                blank(i, i + 4)
                i += 4
                continue
        i += 1
    return "".join(out)


def _is_lean_ident_char(ch: str) -> bool:
    return ch.isalnum() or ch in "_'!?"


def lean_static_scan(text: str):
    """Find forbidden tokens/options outside Lean comments/strings."""
    sanitized = strip_lean_comments_and_strings(text)
    hits = []
    for m in _LEAN_FORBIDDEN_WORD_RE.finditer(sanitized):
        line = sanitized.count("\n", 0, m.start()) + 1
        col = m.start() - sanitized.rfind("\n", 0, m.start())
        hits.append({"token": m.group("tok"), "line": line, "column": col, "kind": "token"})
    for rx in (_LEAN_FORBIDDEN_HASH_RE, _LEAN_FORBIDDEN_OPTION_RE):
        for m in rx.finditer(sanitized):
            line = sanitized.count("\n", 0, m.start()) + 1
            col = m.start() - sanitized.rfind("\n", 0, m.start())
            tok = m.groupdict().get("opt") or m.groupdict().get("tok")
            hits.append({"token": tok, "line": line, "column": col, "kind": "hash_or_option"})
    return hits


_LEAN_SCOPE_LINE_RE = re.compile(r"^\s*(namespace|section|end)\b\s*([A-Za-z_\u00C0-\uFFFF][\w.'!?]*)?")
_LEAN_IMPORT_LINE_RE = re.compile(r"^\s*(?:public\s+|private\s+)?import\s+([A-Za-z_\u00C0-\uFFFF][\w.'!?]*)")
_LEAN_DECL_RE = re.compile(
    r"\b(theorem|lemma|def|abbrev|instance|structure|inductive|class|opaque|axiom)\s+"
    r"([A-Za-z_\u00C0-\uFFFF][\w.'!?]*)"
)


def lean_declarations_and_imports(text: str):
    """Extract import names and namespace-qualified declaration names.

    Runs on comment/string-blanked text.  Scope tracking handles
    `namespace`/`section`/`end`; `section` names do not contribute to the
    declaration's full name.  This is a conservative static cross-check that
    every declaration listed in a manifest is actually introduced in source.
    """
    sanitized = strip_lean_comments_and_strings(text)
    imports = []
    import_issues = []
    declarations = set()
    scopes = []  # list of (kind, local_name, namespace_components)
    for raw_line in sanitized.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("import") and (len(line) == 6 or line[6].isspace()):
            parts = line.split()
            if len(parts) == 2 and _LEAN_INIT_IMPORT_RE.fullmatch(parts[1]):
                imports.append(parts[1])
            else:
                import_issues.append(line)
            continue
        ms = _LEAN_SCOPE_LINE_RE.match(line)
        if ms:
            keyword = ms.group(1)
            name = ms.group(2) or ""
            if keyword == "namespace":
                comps = [c for c in name.split(".") if c]
                scopes.append(("ns", name, comps))
            elif keyword == "section":
                scopes.append(("sec", name, []))
            elif keyword == "end":
                if name:
                    # close the nearest matching scope name; otherwise last
                    idx = None
                    for j in range(len(scopes) - 1, -1, -1):
                        if scopes[j][1] == name:
                            idx = j
                            break
                    if idx is None:
                        if scopes:
                            scopes.pop()
                    else:
                        del scopes[idx:]
                elif scopes:
                    scopes.pop()
            continue
        prefix_parts = []
        for kind, _name, comps in scopes:
            if kind == "ns":
                prefix_parts.extend(comps)
        prefix = ".".join(prefix_parts)
        for md in _LEAN_DECL_RE.finditer(line):
            name = md.group(2)
            full = f"{prefix}.{name}" if prefix and not name.startswith(prefix + ".") else name
            declarations.add(full)
    return imports, import_issues, declarations


_AXIOM_MSG_NONE_RE = re.compile(r"^'(?P<name>[^\n]+)' does not depend on any axioms[ \t]*$")
_AXIOM_MSG_DEP_RE = re.compile(
    r"^'(?P<name>[^\n]+)' depends on axioms: \[(?P<body>(?:.|\n)*?)\][ \t]*$", re.DOTALL
)
_PLAIN_NONE_RE = re.compile(r"(?m)^'(?P<name>[^\n]+)' does not depend on any axioms[ \t]*$")
_PLAIN_DEP_RE = re.compile(
    r"(?m)^'(?P<name>[^\n]+)' depends on axioms: \[(?P<body>(?:.|\n)*?)\][ \t]*$", re.DOTALL
)
_LEAN_PLAIN_ERROR_RE = re.compile(r"(?m)^.+:\d+:\d+: error(?:\(|:)")


def _parse_axiom_message(data: str):
    """Strictly parse one decoded Lean #print axioms message data string.

    Returns (ok, name, tuple_of_axioms, error).  Greedy quoted-name matching
    handles primed names (`'foo'' ...` means declaration name `foo'`).  Empty
    `depends on axioms: []`, bracket/newline junk, trailing text, and empty
    comma items are malformed (fail closed).
    """
    s = data.strip()
    m = _AXIOM_MSG_NONE_RE.fullmatch(s)
    if m:
        return True, m.group("name"), (), None
    m = _AXIOM_MSG_DEP_RE.fullmatch(s)
    if m:
        body = m.group("body").strip()
        if body == "":
            return False, m.group("name"), None, "empty axiom list cannot be emitted by Lean"
        axioms = []
        for tok in re.split(r",\s*", body):
            tok = tok.strip()
            if not tok or "[" in tok or "]" in tok or "\n" in tok:
                return False, m.group("name"), None, f"malformed axiom token {tok!r}"
            axioms.append(tok)
        return True, m.group("name"), tuple(sorted(set(axioms))), None
    if "depends on axioms" in s:
        return False, None, None, "does not match strict axiom grammar"
    return False, None, None, "not an axiom message"


def parse_print_axioms_report(text: str):
    """Parse Lean #print axioms output with fail-closed diagnostics.

    Accepts plain Lean stdout/stderr and `lean --json` JSONL (severity-aware,
    decoded `data` strings).  Duplicate reports for the same declaration must
    agree; conflicting duplicates and error/sorry diagnostics are recorded as
    problems rather than silently overwritten.  Returns
    {"parsed": {name: sorted tuple}, "problems": [...]}.
    """
    parsed = {}
    problems = []

    def add_result(name, axioms, where):
        tup = tuple(sorted(set(axioms)))
        if name in parsed:
            if parsed[name] != tup:
                problems.append({
                    "code": "conflicting_duplicate_axiom_results", "name": name,
                    "previous": list(parsed[name]), "new": list(tup), "where": where,
                })
            return
        parsed[name] = tup

    plain_lines = []
    for lineno, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if s.startswith("{") and s.endswith("}"):
            try:
                msg = json.loads(s)
            except Exception:
                problems.append({"code": "lean_json_parse", "line": lineno, "data": s[:200]})
                continue
            if not (isinstance(msg, dict) and isinstance(msg.get("data"), str)):
                problems.append({"code": "lean_json_shape", "line": lineno})
                continue
            sev = msg.get("severity")
            if sev == "error":
                problems.append({"code": "lean_error_message", "line": lineno, "data": msg["data"][:300]})
                continue
            if sev == "warning":
                if msg.get("kind") == "hasSorry" or "sorry" in msg["data"].lower():
                    problems.append({"code": "lean_sorry_warning", "line": lineno, "data": msg["data"][:300]})
                continue
            if sev != "information":
                problems.append({"code": "lean_bad_severity", "line": lineno, "severity": sev})
                continue
            ok, name, axioms, err = _parse_axiom_message(msg["data"])
            if ok:
                add_result(name, axioms, f"json-line-{lineno}")
            continue
        plain_lines.append((lineno, line))

    if plain_lines:
        for lineno, line in plain_lines:
            if _LEAN_PLAIN_ERROR_RE.search(line):
                problems.append({"code": "lean_error_message", "line": lineno, "data": line[:300]})
        plain_text = "\n".join(line for _, line in plain_lines)
        for m in _PLAIN_NONE_RE.finditer(plain_text):
            add_result(m.group("name"), (), f"plain-line-{m.start()}")
        for m in _PLAIN_DEP_RE.finditer(plain_text):
            ok, name, axioms, err = _parse_axiom_message(m.group(0))
            if ok:
                add_result(name, axioms, f"plain-line-{m.start()}")
            else:
                problems.append({"code": "malformed_axiom_message", "error": err})
    return {"parsed": parsed, "problems": problems}


def parse_print_axioms(text: str):
    """Backward-compatible dict-only wrapper around the robust parser."""
    return parse_print_axioms_report(text)["parsed"]


def _normalize_pod5_lean(obj):
    """Adapt the `pod5-lean-evidence/1` manifest layout (w16) to our canonical form."""
    modules = obj.get("modules")
    files = []
    logs = []
    ax_claims = {}
    exit_vals = []
    first_module_name = None
    if isinstance(modules, list):
        for mod in modules:
            if not isinstance(mod, dict):
                continue
            if first_module_name is None and is_nonempty_str(mod.get("module")):
                first_module_name = mod.get("module")
            files.append({
                "path": mod.get("source_path", mod.get("path")),
                "sha256": mod.get("sha256"),
                "declarations": mod.get("declarations", []),
            })
            ax = mod.get("axioms")
            if isinstance(ax, dict):
                ax_claims.update(ax)
            exit_vals.append(mod.get("exit_status", mod.get("exit_code")))
            for key in ("stdout", "stderr"):
                cap = mod.get(key)
                if isinstance(cap, dict) and is_nonempty_str(cap.get("path")):
                    logs.append({"path": cap["path"], "sha256": cap.get("sha256")})
                elif isinstance(cap, str):
                    logs.append({"path": cap})
    lean = obj.get("lean") if isinstance(obj.get("lean"), dict) else {}
    all_exit_zero = bool(exit_vals) and all(is_int(x) and x == 0 for x in exit_vals)
    fallback_id = (
        obj.get("claim_id", obj.get("witness_id", obj.get("id", obj.get("artifact_id"))))
        or first_module_name
        or "pod5-lean-evidence"
    )
    norm = {
        "manifest_kind": "lean_module",
        "claim_id": fallback_id,
        "files": files,
        "lean": {
            "version": lean.get("version"),
            "exit_code": 0 if all_exit_zero else 1,
            "exit_codes": exit_vals,
        },
        "logs": logs,
        "axioms": ax_claims if ax_claims else obj.get("axioms", {}),
    }
    return norm, {"style": "pod5-lean-evidence/1", "exit_codes": exit_vals}


_LEAN_DECL_NAME_RE = re.compile(r"^[\w][\w'.]*$", re.UNICODE)
_LEAN_SOURCE_BASENAME_RE = re.compile(r"^[A-Za-z0-9_.-]+\.lean$")


def _lean_env_sanitized(tmpdir: Path):
    return {
        "HOME": os.environ.get("HOME", ""),
        "PATH": "/usr/bin:/bin",
        "TMPDIR": str(tmpdir),
        "LANG": "en_US.UTF-8",
        "LC_ALL": "en_US.UTF-8",
    }


def _find_pinned_lean():
    """Return (path, identity) for a working Lean 4.32.2 binary, else (None, detail)."""
    tried = []
    for cand in LEAN_PINNED_CANDIDATES:
        if not cand.is_file():
            tried.append({"path": str(cand), "reason": "missing"})
            continue
        try:
            vproc = subprocess.run([str(cand), "--short-version"], capture_output=True, text=True)
            gproc = subprocess.run([str(cand), "--githash"], capture_output=True, text=True)
        except Exception as exc:
            tried.append({"path": str(cand), "reason": f"{type(exc).__name__}: {exc}"})
            continue
        version = vproc.stdout.strip() if vproc.returncode == 0 else None
        commit = gproc.stdout.strip() if gproc.returncode == 0 else None
        if version == LEAN_VERSION_REQUIRED:
            return cand, {"version": version, "commit": commit, "sha256": sha256_file(cand),
                          "path": str(cand)}
        tried.append({"path": str(cand), "version": version, "commit": commit,
                      "reason": f"version is {version!r}, need {LEAN_VERSION_REQUIRED}"})
    return None, {"error": "no pinned Lean 4.32.2 binary found", "tried": tried}


def _parse_lean_json_messages(stdout_bytes: bytes):
    text = stdout_bytes.decode("utf-8", errors="replace")
    msgs = []
    problems = []
    for lineno, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        try:
            obj = json.loads(line)
        except Exception as exc:
            problems.append({"code": "replay_json_parse", "line": lineno, "error": str(exc)})
            continue
        if not isinstance(obj, dict) or not isinstance(obj.get("data"), str) or "severity" not in obj:
            problems.append({"code": "replay_json_shape", "line": lineno})
            continue
        msgs.append(obj)
    return msgs, problems


def _augment_source_with_prints(source_text: str, declarations):
    augmented = source_text
    if not augmented.endswith("\n"):
        augmented += "\n"
    augmented += "\n"
    line_map = {}
    for decl in declarations:
        line_map[decl] = augmented.count("\n") + 1
        augmented += f"#print axioms {decl}\n"
    return augmented, line_map


def _replay_lean_module(lean_bin: Path, source_path: str, source_bytes: bytes, declarations):
    """Independent canonical replay with pinned Lean 4.32.2 (--json --trust=0)."""
    problems = []
    basename = Path(source_path).name
    if not _LEAN_SOURCE_BASENAME_RE.fullmatch(basename):
        return {"parsed": {}, "problems": [{"code": "bad_source_basename", "basename": basename}],
                "returncode": None, "stdout": b"", "stderr": b""}
    try:
        source_text = source_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        return {"parsed": {}, "problems": [{"code": "source_not_utf8", "error": str(exc)}],
                "returncode": None, "stdout": b"", "stderr": b""}
    # Check each name is safe to interpolate into a #print command.
    for decl in declarations:
        if not _LEAN_DECL_NAME_RE.fullmatch(decl):
            problems.append({"code": "unsafe_declaration_name", "name": decl})
    if problems:
        return {"parsed": {}, "problems": problems, "returncode": None, "stdout": b"", "stderr": b""}
    augmented, line_map = _augment_source_with_prints(source_text, declarations)
    with tempfile.TemporaryDirectory(prefix="lq_verify_replay_") as td:
        td_path = Path(td)
        (td_path / basename).write_text(augmented, encoding="utf-8")
        try:
            proc = subprocess.run(
                [str(lean_bin), "--json", "--trust=0", basename],
                cwd=str(td_path), env=_lean_env_sanitized(td_path),
                capture_output=True,
            )
        except Exception as exc:
            return {"parsed": {}, "problems": [{"code": "replay_exec_error", "error": f"{type(exc).__name__}: {exc}"}],
                    "returncode": None, "stdout": b"", "stderr": b""}
    if proc.returncode != 0:
        problems.append({"code": "replay_exit_nonzero", "returncode": proc.returncode,
                         "stdout_tail": proc.stdout.decode("utf-8", errors="replace")[-500:]})
    if proc.stderr:
        problems.append({"code": "replay_stderr_nonempty",
                         "stderr_tail": proc.stderr.decode("utf-8", errors="replace")[-500:]})
    msgs, jprobs = _parse_lean_json_messages(proc.stdout)
    problems.extend(jprobs)
    by_line = {}
    for m in msgs:
        pos = m.get("pos") if isinstance(m.get("pos"), dict) else {}
        line = pos.get("line")
        by_line.setdefault(line, []).append(m)
        if m.get("severity") == "error":
            problems.append({"code": "replay_error_message", "line": line,
                             "data": str(m.get("data", ""))[:300]})
        if m.get("kind") == "hasSorry" or (
            m.get("severity") == "warning" and "sorry" in str(m.get("data", "")).lower()
        ):
            problems.append({"code": "replay_sorry_warning", "line": line,
                             "data": str(m.get("data", ""))[:300]})
    replay_parsed = {}
    for decl, line in line_map.items():
        found = by_line.get(line, [])
        infos = []
        for m in found:
            if m.get("severity") != "information":
                continue
            ok, name, axioms, err = _parse_axiom_message(str(m.get("data", "")))
            if ok and name == decl:
                infos.append((name, axioms))
            elif ok:
                problems.append({"code": "replay_wrong_name_at_print_line",
                                 "expected": decl, "got": name, "line": line})
        if len(infos) != 1:
            problems.append({"code": "replay_print_result_count", "declaration": decl,
                             "count": len(infos), "line": line})
            continue
        replay_parsed[decl] = tuple(sorted(set(infos[0][1])))
    # Check every axiom message printed by the replayed file (including source's
    # own #print axioms lines) with the strict parser; conflicts fail closed.
    all_report = parse_print_axioms_report(proc.stdout.decode("utf-8", errors="replace"))
    for p in all_report["problems"]:
        if p.get("code") in ("conflicting_duplicate_axiom_results", "malformed_axiom_message"):
            problems.append(p)
    for name, ax in all_report["parsed"].items():
        if name not in replay_parsed:
            bad = sorted(set(ax) - ALLOWED_AXIOMS_SET)
            if bad:
                problems.append({"code": "replay_extra_disallowed_axiom", "name": name,
                                 "axioms": list(ax), "disallowed": bad})
    return {"parsed": replay_parsed, "problems": problems,
            "returncode": proc.returncode, "stdout": proc.stdout, "stderr": proc.stderr}


def _baseline_init_check(lean_bin: Path, declarations):
    """Reject names that already resolve under `import Init` alone."""
    lines = ["import Init"]
    decl_lines = {}
    for decl in declarations:
        decl_lines[decl] = len(lines) + 1
        lines.append(f"#print axioms {decl}")
    text = "\n".join(lines) + "\n"
    with tempfile.TemporaryDirectory(prefix="lq_verify_baseline_") as td:
        td_path = Path(td)
        (td_path / "Baseline.lean").write_text(text, encoding="utf-8")
        try:
            proc = subprocess.run(
                [str(lean_bin), "--json", "--trust=0", "Baseline.lean"],
                cwd=str(td_path), env=_lean_env_sanitized(td_path), capture_output=True,
            )
        except Exception as exc:
            return {"existing_in_init": [], "unknown": [],
                    "problems": [{"code": "baseline_exec_error", "error": f"{type(exc).__name__}: {exc}"}]}
    problems = []
    if proc.stderr:
        problems.append({"code": "baseline_stderr_nonempty"})
    msgs, jprobs = _parse_lean_json_messages(proc.stdout)
    problems.extend(jprobs)
    by_line = {}
    for m in msgs:
        pos = m.get("pos") if isinstance(m.get("pos"), dict) else {}
        by_line.setdefault(pos.get("line"), []).append(m)
    existing = []
    unknown = []
    for decl, line in decl_lines.items():
        found = by_line.get(line, [])
        info_axiom = [
            m for m in found
            if m.get("severity") == "information" and _parse_axiom_message(str(m.get("data", "")))[0]
        ]
        errors = [m for m in found if m.get("severity") == "error"]
        if info_axiom:
            existing.append(decl)
        elif errors and any(
            "Unknown constant" in str(m.get("data", "")) or "unknownIdentifier" in str(m.get("kind", ""))
            for m in errors
        ):
            unknown.append(decl)
        else:
            problems.append({"code": "baseline_unexpected", "declaration": decl, "line": line})
    return {"existing_in_init": existing, "unknown": unknown, "problems": problems}


def verify_lean(obj, path_str: str, raw: bytes, base: Path, rerun_lean: bool = False):
    chk = Checks()
    original = obj
    kind = obj.get("manifest_kind", obj.get("kind"))
    schema_name = obj.get("schema")
    pod5_style = (kind != "lean_module") and (
        schema_name == "pod5-lean-evidence/1"
        or (isinstance(obj.get("modules"), list) and isinstance(obj.get("lean"), dict))
    )
    norm_info = None
    if pod5_style:
        norm, norm_info = _normalize_pod5_lean(original)
        chk.add("schema.manifest_kind", bool(norm["files"]), "pod5-lean-evidence/1")
        obj = norm
        kind = "lean_module"
    else:
        chk.add("schema.manifest_kind", kind == "lean_module", kind)
    if norm_info is not None:
        chk.add("schema.pod5_modules_nonempty", len(norm["files"]) > 0, norm_info["exit_codes"])
    cid = obj.get("claim_id", obj.get("witness_id", obj.get("id")))
    chk.add("schema.claim_id", is_nonempty_str(cid), cid if isinstance(cid, str) else None)
    files = obj.get("files")
    files_ok = isinstance(files, list) and len(files) > 0
    chk.add("schema.files_nonempty", files_ok, None if files_ok else "files must be a non-empty list")
    details = {"claim_id": cid if isinstance(cid, str) else None, "sha256": sha256_bytes(raw)}
    declared = []
    extracted_names = set()
    file_records = []
    if files_ok:
        for idx, entry in enumerate(files):
            label = f"file[{idx}]"
            if not isinstance(entry, dict) or not is_nonempty_str(entry.get("path")):
                chk.add(f"{label}.path", False, "file entry needs a non-empty path")
                continue
            target = _resolve_existing(base, entry["path"])
            if not target.is_file():
                chk.add(f"{label}.exists", False, entry["path"])
                continue
            raw_file, read_err = safe_read_bytes(target)
            if read_err is not None:
                chk.add(f"{label}.read", False, read_err)
                continue
            actual_sha = sha256_bytes(raw_file)
            chk.add(f"{label}.sha256", entry.get("sha256") == actual_sha,
                    {"declared": entry.get("sha256"), "actual": actual_sha})
            try:
                text = raw_file.decode("utf-8")
            except UnicodeDecodeError as exc:
                chk.add(f"{label}.utf8", False, str(exc))
                continue
            hits = lean_static_scan(text)
            chk.add(f"{label}.static_no_forbidden_tokens", not hits, hits or "none")
            imports, import_issues, src_decls = lean_declarations_and_imports(text)
            chk.add(f"{label}.static_imports_init_only", not import_issues,
                    {"imports": imports, "issues": import_issues})
            extracted_names.update(src_decls)
            entry_decls = entry.get("declarations")
            rec_decls = []
            if isinstance(entry_decls, list) and all(is_nonempty_str(x) for x in entry_decls):
                declared.extend(entry_decls)
                rec_decls = list(entry_decls)
            elif entry_decls is not None:
                chk.add(f"{label}.declarations_list", False, "declarations must be a list of strings")
            file_records.append({
                "label": label, "path": str(target), "source_name": entry["path"],
                "source_bytes": raw_file, "declarations": rec_decls,
            })
    details["source_declarations_extracted"] = sorted(extracted_names)
    ax_claim = obj.get("axioms")
    if isinstance(ax_claim, dict):
        for name in ax_claim:
            if name not in declared:
                declared.append(name)
    declared = sorted(set(declared))
    chk.add("schema.declarations_nonempty", bool(declared), declared)
    chk.add("schema.axioms_mapping", isinstance(ax_claim, dict) and bool(ax_claim),
            type(ax_claim).__name__)
    if isinstance(ax_claim, dict):
        missing_claim = [d for d in declared if d not in ax_claim]
        chk.add("schema.axioms_covers_declarations", not missing_claim, missing_claim or "none")
    details["declarations"] = declared

    for name in declared:
        safe = bool(_LEAN_DECL_NAME_RE.fullmatch(name))
        chk.add(f"schema.declaration_name_safe.{name}", safe,
                None if safe else "declaration names must match ^[\\w][\\w'.]*$")
        provenance = safe and (
            name in extracted_names or any(e.endswith("." + name) for e in extracted_names)
        )
        chk.add(f"declarations.introduced_by_source.{name}", provenance,
                None if provenance else {"available": sorted(extracted_names)})

    lean_info = obj.get("lean") if isinstance(obj.get("lean"), dict) else {}
    exit_code = lean_info.get("exit_code", obj.get("exit_code"))
    chk.add("lean.exit_code_zero", is_int(exit_code) and exit_code == 0, exit_code)
    version = lean_info.get("version", obj.get("lean_version"))
    version_ok = bool(
        isinstance(version, str)
        and re.search(r"(?<![0-9.])4\.32\.2(?![0-9.])", version)
    )
    chk.add("lean.version_4_32_2", version_ok, version)

    capture_parts = []
    capture_sources = []
    for key in ("print_axioms_output", "capture", "stdout", "output"):
        val = lean_info.get(key, obj.get(key))
        if isinstance(val, str):
            capture_parts.append(val)
            capture_sources.append(f"inline:{key}")
    for container_name, container in (("lean", lean_info), ("manifest", obj)):
        for key in ("stdout_path", "stderr_path", "log_path", "capture_path", "print_axioms_path"):
            val = container.get(key)
            if is_nonempty_str(val):
                target = _resolve_existing(base, val)
                if target.is_file():
                    capture_parts.append((safe_read_bytes(target)[0] or b"").decode("utf-8", errors="replace"))
                    capture_sources.append(str(val))
                else:
                    chk.add(f"capture.exists.{container_name}.{key}", False, val)
    for key in ("logs", "capture_files"):
        entries = obj.get(key)
        if isinstance(entries, list):
            for i, entry in enumerate(entries):
                if isinstance(entry, str):
                    entry = {"path": entry}
                if not isinstance(entry, dict) or not is_nonempty_str(entry.get("path")):
                    chk.add(f"capture[{key}][{i}]", False, "bad capture entry")
                    continue
                target = _resolve_existing(base, entry["path"])
                if not target.is_file():
                    chk.add(f"capture.exists.{key}[{i}]", False, entry["path"])
                    continue
                if entry.get("sha256") is not None:
                    chk.add(f"capture.sha256.{key}[{i}]", entry.get("sha256") == sha256_file(target),
                            entry.get("sha256"))
                capture_parts.append((safe_read_bytes(target)[0] or b"").decode("utf-8", errors="replace"))
                capture_sources.append(entry["path"])
    details["capture_sources"] = capture_sources

    capture_text = "\n".join(capture_parts)
    capture_report = parse_print_axioms_report(capture_text)
    parsed = capture_report["parsed"]
    chk.add("capture.print_axioms_parsed", bool(parsed), {"parsed_declarations": sorted(parsed)})
    chk.add("capture.axiom_diagnostics_clean", not capture_report["problems"],
            capture_report["problems"][:20] or "none")
    details["parsed_axioms_capture"] = {k: list(v) for k, v in sorted(parsed.items())}

    effective_parsed = parsed
    if rerun_lean:
        if file_records:
            covered = {d for rec in file_records for d in rec["declarations"]}
            extra = [d for d in declared if d not in covered]
            if extra and not file_records[0]["declarations"]:
                file_records[0]["declarations"] = extra
        lean_bin, lean_id = _find_pinned_lean()
        chk.add("replay.pinned_lean_4_32_2", lean_bin is not None, lean_id)
        replay_parsed = {}
        if lean_bin is not None:
            for rec in file_records:
                decls = list(rec["declarations"])
                if not decls:
                    continue
                res = _replay_lean_module(lean_bin, rec["source_name"], rec["source_bytes"], decls)
                label = rec["label"]
                chk.add(f"replay.{label}.exit_zero", res.get("returncode") == 0,
                        res.get("returncode"))
                chk.add(f"replay.{label}.no_problems", not res["problems"],
                        res["problems"][:20] or "none")
                replay_parsed.update(res.get("parsed", {}))
                base_res = _baseline_init_check(lean_bin, decls)
                chk.add(f"replay.{label}.not_predefined_in_Init",
                        not base_res.get("existing_in_init"),
                        base_res.get("existing_in_init") or "none")
                chk.add(f"replay.{label}.baseline_clean", not base_res.get("problems"),
                        base_res.get("problems", [])[:20] or "none")
            missing = [d for d in declared if d not in replay_parsed]
            chk.add("replay.all_declarations_printed", not missing, missing or "none")
            if parsed:
                mismatched = [d for d in declared if parsed.get(d) != replay_parsed.get(d)]
                chk.add("capture.parsed_matches_replay", not mismatched, mismatched or "none")
            effective_parsed = replay_parsed
            details["replay"] = {
                "lean_binary": str(lean_bin), "identity": lean_id,
                "parsed_axioms": {k: list(v) for k, v in sorted(replay_parsed.items())},
            }

    details["parsed_axioms"] = {k: list(v) for k, v in sorted(effective_parsed.items())}
    for name in declared:
        if name not in effective_parsed:
            chk.add(f"axioms.declaration_printed.{name}", False, "no #print axioms result parsed")
            continue
        axioms = set(effective_parsed[name])
        bad = sorted(axioms - ALLOWED_AXIOMS_SET)
        chk.add(f"axioms.allowed.{name}", not bad, {"axioms": sorted(axioms), "disallowed": bad})
        if isinstance(ax_claim, dict) and name in ax_claim:
            claimed = ax_claim[name]
            claimed_ok = isinstance(claimed, list) and all(is_nonempty_str(x) for x in claimed)
            chk.add(f"axioms.claimed_matches.{name}",
                    claimed_ok and set(claimed) == axioms,
                    {"claimed": claimed if claimed_ok else None, "parsed": sorted(axioms)})
    ok = chk.ok()
    details["note"] = ("Static scan, source provenance and captured kernel #print axioms results pass."
                       if ok else "Lean manifest rejected.")
    return {
        "kind": "lean_module",
        "id": cid if isinstance(cid, str) else None,
        "path": path_str,
        "ok": ok,
        "accepted": bool(ok),
        "status": "verified" if ok else "rejected",
        "checks": chk.items,
        "details": details,
    }


def _verify_lean_legacy(obj, path_str: str, raw: bytes, base: Path, rerun_lean: bool = False):
    chk = Checks()
    original = obj
    kind = obj.get("manifest_kind", obj.get("kind"))
    schema_name = obj.get("schema")
    pod5_style = (kind != "lean_module") and (
        schema_name == "pod5-lean-evidence/1"
        or (isinstance(obj.get("modules"), list) and isinstance(obj.get("lean"), dict))
    )
    norm_info = None
    if pod5_style:
        norm, norm_info = _normalize_pod5_lean(original)
        chk.add("schema.manifest_kind", bool(norm["files"]), "pod5-lean-evidence/1")
        obj = norm
        kind = "lean_module"
    else:
        chk.add("schema.manifest_kind", kind == "lean_module", kind)
    if norm_info is not None:
        chk.add("schema.pod5_modules_nonempty", is_int(len(norm["files"])) and len(norm["files"]) > 0,
                norm_info["exit_codes"])
    cid = obj.get("claim_id", obj.get("witness_id", obj.get("id")))
    chk.add("schema.claim_id", is_nonempty_str(cid), cid if isinstance(cid, str) else None)
    files = obj.get("files")
    files_ok = isinstance(files, list) and len(files) > 0
    chk.add("schema.files_nonempty", files_ok, None if files_ok else "files must be a non-empty list")
    details = {"claim_id": cid if isinstance(cid, str) else None, "sha256": sha256_bytes(raw)}
    declared = []
    if files_ok:
        for idx, entry in enumerate(files):
            label = f"file[{idx}]"
            if not isinstance(entry, dict) or not is_nonempty_str(entry.get("path")):
                chk.add(f"{label}.path", False, "file entry needs a non-empty path")
                continue
            target = _resolve_existing(base, entry["path"])
            if not target.is_file():
                chk.add(f"{label}.exists", False, entry["path"])
                continue
            raw_file, read_err = safe_read_bytes(target)
            if read_err is not None:
                chk.add(f"{label}.read", False, read_err)
                continue
            actual_sha = sha256_bytes(raw_file)
            chk.add(f"{label}.sha256", entry.get("sha256") == actual_sha,
                    {"declared": entry.get("sha256"), "actual": actual_sha})
            try:
                text = raw_file.decode("utf-8")
            except UnicodeDecodeError as exc:
                chk.add(f"{label}.utf8", False, str(exc))
                continue
            hits = lean_static_scan(text)
            chk.add(f"{label}.static_no_forbidden_tokens", not hits, hits or "none")
            entry_decls = entry.get("declarations")
            if isinstance(entry_decls, list) and all(is_nonempty_str(x) for x in entry_decls):
                declared.extend(entry_decls)
            elif entry_decls is not None:
                chk.add(f"{label}.declarations_list", False, "declarations must be a list of strings")
    ax_claim = obj.get("axioms")
    if isinstance(ax_claim, dict):
        for name in ax_claim:
            if name not in declared:
                declared.append(name)
    declared = sorted(set(declared))
    chk.add("schema.declarations_nonempty", bool(declared), declared)
    details["declarations"] = declared

    lean_info = obj.get("lean") if isinstance(obj.get("lean"), dict) else {}
    exit_code = lean_info.get("exit_code", obj.get("exit_code"))
    chk.add("lean.exit_code_zero", is_int(exit_code) and exit_code == 0, exit_code)
    version = lean_info.get("version", obj.get("lean_version"))
    version_ok = isinstance(version, str) and LEAN_VERSION_REQUIRED in version
    chk.add("lean.version_4_32_2", version_ok, version)

    capture_parts = []
    capture_sources = []
    # Inline capture fields
    for key in ("print_axioms_output", "capture", "stdout", "output"):
        val = lean_info.get(key, obj.get(key))
        if isinstance(val, str):
            capture_parts.append(val)
            capture_sources.append(f"inline:{key}")
    # File capture fields
    for container_name, container in (("lean", lean_info), ("manifest", obj)):
        for key in ("stdout_path", "stderr_path", "log_path", "capture_path", "print_axioms_path"):
            val = container.get(key)
            if is_nonempty_str(val):
                target = _resolve_existing(base, val)
                if target.is_file():
                    capture_parts.append((safe_read_bytes(target)[0] or b"").decode("utf-8", errors="replace"))
                    capture_sources.append(str(val))
                else:
                    chk.add(f"capture.exists.{container_name}.{key}", False, val)
    for key in ("logs", "capture_files"):
        entries = obj.get(key)
        if isinstance(entries, list):
            for i, entry in enumerate(entries):
                if isinstance(entry, str):
                    entry = {"path": entry}
                if not isinstance(entry, dict) or not is_nonempty_str(entry.get("path")):
                    chk.add(f"capture[{key}][{i}]", False, "bad capture entry")
                    continue
                target = _resolve_existing(base, entry["path"])
                if not target.is_file():
                    chk.add(f"capture.exists.{key}[{i}]", False, entry["path"])
                    continue
                if entry.get("sha256") is not None:
                    chk.add(f"capture.sha256.{key}[{i}]", entry.get("sha256") == sha256_file(target),
                            entry.get("sha256"))
                capture_parts.append((safe_read_bytes(target)[0] or b"").decode("utf-8", errors="replace"))
                capture_sources.append(entry["path"])
    details["capture_sources"] = capture_sources

    rerun_text = None
    if rerun_lean:
        cmd = lean_info.get("command")
        if not (isinstance(cmd, list) and cmd and all(isinstance(x, str) for x in cmd)):
            chk.add("lean.rerun_command_valid", False, "lean.command must be a non-empty list of strings")
        else:
            env = dict(os.environ)
            env["CUDA_VISIBLE_DEVICES"] = ""
            try:
                proc = subprocess.run(cmd, cwd=str(base), env=env, capture_output=True, text=True)
                chk.add("lean.rerun_exit_zero", proc.returncode == 0,
                        {"returncode": proc.returncode, "stderr_tail": proc.stderr[-1000:]})
                rerun_text = (proc.stdout or "") + "\n" + (proc.stderr or "")
                details["rerun_command"] = cmd
            except Exception as exc:
                chk.add("lean.rerun_exit_zero", False, f"{type(exc).__name__}: {exc}")

    capture_text = "\n".join(capture_parts)
    if rerun_text:
        capture_text = capture_text + "\n" + rerun_text
    parsed = parse_print_axioms(capture_text)
    chk.add("capture.print_axioms_parsed", bool(parsed), {"parsed_declarations": sorted(parsed)})
    details["parsed_axioms"] = {k: list(v) for k, v in sorted(parsed.items())}

    for name in declared:
        if name not in parsed:
            chk.add(f"axioms.declaration_printed.{name}", False, "no #print axioms result parsed")
            continue
        axioms = set(parsed[name])
        bad = sorted(axioms - ALLOWED_AXIOMS_SET)
        chk.add(f"axioms.allowed.{name}", not bad, {"axioms": sorted(axioms), "disallowed": bad})
        if isinstance(ax_claim, dict) and name in ax_claim:
            claimed = ax_claim[name]
            claimed_ok = isinstance(claimed, list) and all(is_nonempty_str(x) for x in claimed)
            chk.add(f"axioms.claimed_matches.{name}",
                    claimed_ok and set(claimed) == axioms,
                    {"claimed": claimed if claimed_ok else None, "parsed": sorted(axioms)})
    ok = chk.ok()
    details["note"] = ("Static scan and captured kernel #print axioms results pass." if ok
                       else "Lean manifest rejected.")
    return {
        "kind": "lean_module",
        "id": cid if isinstance(cid, str) else None,
        "path": path_str,
        "ok": ok,
        "accepted": bool(ok),
        "status": "verified" if ok else "rejected",
        "checks": chk.items,
        "details": details,
    }


# ---------------------------------------------------------------------------
# Dispatch / discovery
# ---------------------------------------------------------------------------

def classify_object(obj):
    if not isinstance(obj, dict):
        return None
    kind = obj.get("manifest_kind", obj.get("kind"))
    if kind in ("discrete_z7", "continuous_torus"):
        return "witness"
    if kind in ("npa_degree4", "povm_code", "lean_module"):
        return "manifest"
    if obj.get("schema") == "pod5-lean-evidence/1" or (
        isinstance(obj.get("modules"), list) and isinstance(obj.get("lean"), dict)
    ):
        return "manifest"
    return None


def verify_loaded_object(obj, path: Path, raw: bytes, display_path: str, rerun_lean: bool = False):
    kind = obj.get("manifest_kind", obj.get("kind")) if isinstance(obj, dict) else None
    base = path.parent
    if kind == "discrete_z7":
        return verify_discrete(obj, display_path, raw)
    if kind == "continuous_torus":
        return verify_torus(obj, display_path, raw)
    if kind == "npa_degree4":
        return verify_npa(obj, display_path, raw, base)
    if kind == "povm_code":
        return verify_povm(obj, display_path, raw, base)
    if kind == "lean_module":
        return verify_lean(obj, display_path, raw, base, rerun_lean=rerun_lean)
    if isinstance(obj, dict) and (
        obj.get("schema") == "pod5-lean-evidence/1"
        or (isinstance(obj.get("modules"), list) and isinstance(obj.get("lean"), dict))
    ):
        return verify_lean(obj, display_path, raw, base, rerun_lean=rerun_lean)
    # Unknown kind from explicit --witness/--manifest: structural failure.
    return {
        "kind": kind if isinstance(kind, str) else "unknown",
        "id": obj.get("witness_id", obj.get("claim_id")) if isinstance(obj, dict) else None,
        "path": display_path,
        "ok": False,
        "accepted": False,
        "status": "rejected",
        "checks": [{"name": "schema.kind", "ok": False, "detail": f"unrecognized kind {kind!r}"}],
        "details": {"sha256": sha256_bytes(raw)},
    }


def _display_path(path: Path):
    try:
        return os.path.relpath(str(path), os.getcwd())
    except Exception:
        return str(path)


_OTHER_POD_PATH_RE = re.compile(r"/runs/round[12]/pod(?!6)[0-9][^/]*")


def _is_other_pod_path(path: Path) -> bool:
    try:
        resolved = str(path.resolve()).replace("\\", "/")
    except Exception:
        resolved = str(path).replace("\\", "/")
    return bool(_OTHER_POD_PATH_RE.search("/" + resolved.lstrip("/")))


def verify_paths(witness_paths, manifest_paths, scan_dirs, rerun_lean=False, authorize_pod_scan=False):
    results = []
    discovery = {"scanned_json": 0, "candidates": 0, "parse_errors": []}
    seen_paths = set()

    def process(path: Path):
        key = str(path.resolve())
        if key in seen_paths:
            return
        seen_paths.add(key)
        disp = _display_path(path)
        if not path.is_file():
            results.append({"kind": "io_error", "id": None, "path": disp, "ok": False,
                            "accepted": False, "status": "rejected",
                            "checks": [{"name": "io.exists", "ok": False, "detail": "file not found"}],
                            "details": {}})
            return
        raw, read_err = safe_read_bytes(path)
        if read_err is not None:
            results.append({"kind": "io_error", "id": None, "path": disp, "ok": False,
                            "accepted": False, "status": "rejected",
                            "checks": [{"name": "io.read", "ok": False, "detail": read_err}],
                            "details": {}})
            return
        try:
            obj = loads_strict(raw)
        except InputError as exc:
            results.append({"kind": "parse_error", "id": None, "path": disp, "ok": False,
                            "accepted": False, "status": "rejected",
                            "checks": [{"name": "json.strict_parse", "ok": False, "detail": str(exc)}],
                            "details": {"sha256": sha256_bytes(raw)}})
            return
        results.append(verify_loaded_object(obj, path, raw, disp, rerun_lean=rerun_lean))

    for p in witness_paths or []:
        process(Path(p))
    for p in manifest_paths or []:
        process(Path(p))
    for d in scan_dirs or []:
        root = Path(d)
        if not root.exists():
            discovery["parse_errors"].append({"path": _display_path(root), "error": "scan dir not found"})
            results.append({
                "kind": "scan_error", "id": None, "path": _display_path(root),
                "ok": False, "accepted": False, "status": "rejected",
                "checks": [{"name": "scan.dir_exists", "ok": False, "detail": "scan dir not found"}],
                "details": {},
            })
            continue
        if _is_other_pod_path(root) and not authorize_pod_scan:
            results.append({
                "kind": "sync_gate", "id": None, "path": _display_path(root),
                "ok": False, "accepted": False, "status": "rejected",
                "checks": [{"name": "sync_gate.pod_scan_authorized", "ok": False,
                            "detail": "scanning Pod-1..5 directories requires --authorize-pod-scan (root hard-sync only)"}],
                "details": {},
            })
            continue
        candidates = []
        for dirpath, dirnames, filenames in os.walk(root, followlinks=False):
            dirnames.sort()
            for fn in sorted(filenames):
                if not fn.endswith(".json"):
                    continue
                candidates.append(Path(dirpath) / fn)
        local_candidates = 0
        for path in sorted(candidates):
            discovery["scanned_json"] += 1
            try:
                raw = path.read_bytes()
                obj = loads_strict(raw)
            except (InputError, OSError) as exc:
                discovery["parse_errors"].append({"path": _display_path(path), "error": str(exc)})
                continue
            if classify_object(obj) is not None:
                discovery["candidates"] += 1
                local_candidates += 1
                process(path)
        if local_candidates == 0:
            results.append({
                "kind": "scan_error", "id": None, "path": _display_path(root),
                "ok": False, "accepted": False, "status": "rejected",
                "checks": [{"name": "scan.candidates_found", "ok": False,
                            "detail": "no recognized witness/manifest JSON candidates found under scan dir"}],
                "details": {"json_files_scanned": len(candidates)},
            })

    # Global uniqueness of witness/claim ids for explicit witness objects.
    ids = {}
    for res in results:
        wid = res.get("id")
        if wid is not None and res.get("ok") is not None:
            ids.setdefault(wid, []).append(res)
    for wid, group in sorted(ids.items()):
        if len(group) > 1:
            for res in group:
                res["checks"].append({"name": "global.unique_id", "ok": False,
                                      "detail": f"id {wid!r} appears in {len(group)} objects"})
                res["ok"] = False
                res["accepted"] = False
                res["status"] = "rejected"
    return results, discovery


# ---------------------------------------------------------------------------
# Self-tests (all fixtures created in an ephemeral temporary directory)
# ---------------------------------------------------------------------------

def run_selftest():
    """Deterministic positive + intentional-failure fixtures for every domain."""
    import numpy as _np  # selftest fixtures need numpy

    tests = []

    def record(name, expected_ok, expected_fail_substring, actual):
        failed = [c["name"] for c in actual["checks"] if not c["ok"]]
        ok_match = (bool(actual["ok"]) == bool(expected_ok))
        reason_match = True
        if not expected_ok and expected_fail_substring:
            reason_match = any(expected_fail_substring in f for f in failed)
        passed = ok_match and reason_match
        tests.append({
            "name": name,
            "expected_ok": bool(expected_ok),
            "actual_ok": bool(actual["ok"]),
            "expected_failure_substring": expected_fail_substring,
            "failed_checks": failed,
            "matched": bool(passed),
        })
        return passed

    with tempfile.TemporaryDirectory(prefix="lq_verify_selftest_") as td:
        root = Path(td)

        def write_json(name, obj):
            p = root / name
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(json.dumps(obj, sort_keys=True, indent=2) + "\n", encoding="utf-8")
            return p

        def verify_file(name, obj, rerun_lean=False):
            p = write_json(name, obj)
            raw = p.read_bytes()
            loaded = loads_strict(raw)
            return verify_loaded_object(loaded, p, raw, name, rerun_lean=rerun_lean)

        def disc_obj(wid, d, points, claimed=None, kind="discrete_z7"):
            return {
                "witness_id": wid, "kind": kind, "d": d,
                "claimed_M": len(points) if claimed is None else claimed,
                "points": points,
                "source": {"pod": "pod6_verifier", "agent": "selftest", "method": "fixture"},
            }

        # ---- discrete positives ----
        r = verify_file("selftest_discrete_d1.json", disc_obj("st-disc-d1", 1, [[0], [2], [4]]))
        record("discrete.positive.d1_M3", True, None, r)
        assert r["details"]["bound_certificate"]["beats_certified_baseline"] is False
        r = verify_file("selftest_discrete_d2.json",
                        disc_obj("st-disc-d2", 2, [[x, y] for x in (0, 2, 4) for y in (0, 2, 4)]))
        record("discrete.positive.d2_M9_product", True, None, r)
        # ---- discrete intentional failures ----
        r = verify_file("selftest_discrete_dup.json", disc_obj("st-disc-dup", 2, [[0, 0], [0, 0]]))
        record("discrete.fail.duplicate_point", False, "duplicates_unique", r)
        r = verify_file("selftest_discrete_near.json", disc_obj("st-disc-near", 2, [[0, 0], [1, 1]]))
        record("discrete.fail.near_conflict", False, "conflict_bigint_bitmask", r)
        record("discrete.fail.near_conflict_direct", False, "conflict_direct_cyclic", r)
        r = verify_file("selftest_discrete_wrap.json", disc_obj("st-disc-wrap", 1, [[0], [6]]))
        record("discrete.fail.cyclic_wrap_conflict", False, "conflict_direct_cyclic", r)
        r = verify_file("selftest_discrete_range.json", disc_obj("st-disc-range", 2, [[0, 7], [2, 0]]))
        record("discrete.fail.out_of_range", False, "schema.points_integer_range", r)
        r = verify_file("selftest_discrete_float.json", disc_obj("st-disc-float", 2, [[0, 0.0], [2, 0]]))
        record("discrete.fail.float_coordinate", False, "schema.points_integer_range", r)
        r = verify_file("selftest_discrete_bool.json", disc_obj("st-disc-bool", 2, [[True, 0], [2, 0]]))
        record("discrete.fail.bool_coordinate", False, "schema.points_integer_range", r)
        r = verify_file("selftest_discrete_claim.json", disc_obj("st-disc-claim", 2, [[0, 0], [2, 0]], claimed=3))
        record("discrete.fail.claimed_M_mismatch", False, "schema.claimed_M_matches", r)
        r = verify_file("selftest_discrete_len.json", disc_obj("st-disc-len", 2, [[0, 0, 0], [2, 0]]))
        record("discrete.fail.coordinate_length", False, "schema.points_integer_range", r)
        r = verify_file("selftest_discrete_d0.json", disc_obj("st-disc-d0", 0, []))
        record("discrete.fail.d_zero", False, "schema.d", r)
        r = verify_file("selftest_discrete_badkind.json", disc_obj("st-disc-kind", 1, [[0]], kind="discrete_z7_bad"))
        record("discrete.fail.bad_kind", False, "schema.kind", r)
        r = verify_file("selftest_discrete_nosource.json", {**disc_obj("st-disc-src", 1, [[0]]), "source": {}})
        record("discrete.fail.missing_source", False, "schema.source", r)

        # boundary thresholds via exact bound certificate
        bc = exact_bound_certificate(368, 5)
        actual = bool(bc["beats_certified_baseline"])
        tests.append({"name": "threshold.d5_M368_beats", "expected_ok": True,
                      "actual_ok": actual, "matched": actual == True})
        bc367 = exact_bound_certificate(367, 5)
        actual = bool(bc367["beats_certified_baseline"])
        tests.append({"name": "threshold.d5_M367_does_not_beat", "expected_ok": False,
                      "actual_ok": actual, "matched": actual == False})
        bc2 = exact_bound_certificate(1198, 6)
        actual = bool(bc2["beats_certified_baseline"])
        tests.append({"name": "threshold.d6_M1198_beats", "expected_ok": True,
                      "actual_ok": actual, "matched": actual == True})
        bc3 = exact_bound_certificate(1186, 6)
        actual = bool(bc3["beats_certified_baseline"])
        tests.append({"name": "threshold.d6_M1186_does_not_beat", "expected_ok": False,
                      "actual_ok": actual, "matched": actual == False})

        # ---- torus ----
        def tor_obj(wid, d, points, claimed=None, kind="continuous_torus"):
            return {
                "witness_id": wid, "kind": kind, "d": d,
                "claimed_M": len(points) if claimed is None else claimed,
                "points": points,
                "source": {"pod": "pod6_verifier", "agent": "selftest", "method": "fixture"},
            }
        r = verify_file("selftest_torus_d1.json", tor_obj("st-tor-d1", 1, [["0"], ["1"], ["2"]]))
        record("torus.positive.d1_M3", True, None, r)
        r = verify_file("selftest_torus_d2.json",
                        tor_obj("st-tor-d2", 2, [[str(x), f"{y}/1"] for x in range(3) for y in range(3)]))
        record("torus.positive.d2_M9_product", True, None, r)
        r = verify_file("selftest_torus_rat.json",
                        tor_obj("st-tor-rat", 1, [["0"], ["7/6"], ["7/3"]]))
        record("torus.positive.rational_integers_equiv", True, None, r)
        r = verify_file("selftest_torus_near.json", tor_obj("st-tor-near", 1, [["0"], ["999999/1000000"]]))
        record("torus.fail.near_conflict_below_1", False, "conflict_certificate", r)
        r = verify_file("selftest_torus_boundary.json", tor_obj("st-tor-boundary", 1, [["0"], ["1"], ["7/2"] ]))
        record("torus.fail.endpoint_7_over_2", False, "schema.coords_exact_rational_in_range", r)
        r = verify_file("selftest_torus_neg.json", tor_obj("st-tor-neg", 1, [["-1/7"], ["1"]]))
        record("torus.fail.negative_coordinate", False, "schema.coords_exact_rational_in_range", r)
        r = verify_file("selftest_torus_float.json", tor_obj("st-tor-float", 1, [[0.5], ["1"]]))
        record("torus.fail.float_coordinate", False, "schema.coords_exact_rational_in_range", r)
        r = verify_file("selftest_torus_zeroden.json", tor_obj("st-tor-zeroden", 1, [["1/0"], ["1"]]))
        record("torus.fail.zero_denominator", False, "schema.coords_exact_rational_in_range", r)
        r = verify_file("selftest_torus_badstr.json", tor_obj("st-tor-badstr", 1, [[" 1/2 "], ["1"]]))
        record("torus.fail.unparsed_rational_string", False, "schema.coords_exact_rational_in_range", r)
        # Python `$` matches before a trailing newline and Fraction strips
        # whitespace; the parser must use fullmatch and reject these.
        r = verify_file("selftest_torus_trailing_lf_fraction.json",
                        tor_obj("st-tor-lf-frac", 1, [["1/2\n"], ["2"]]))
        record("torus.fail.trailing_newline_fraction", False, "schema.coords_exact_rational_in_range", r)
        r = verify_file("selftest_torus_trailing_lf_int.json",
                        tor_obj("st-tor-lf-int", 1, [["1\n"], ["2"]]))
        record("torus.fail.trailing_newline_integer", False, "schema.coords_exact_rational_in_range", r)
        r = verify_file("selftest_torus_dup.json", tor_obj("st-tor-dup", 2, [["1/2", "0"], ["2/4", "0/3"]]))
        record("torus.fail.equivalent_fraction_duplicate", False, "duplicates_unique", r)
        r = verify_file("selftest_torus_mismatch.json", tor_obj("st-tor-mismatch", 1, [["0"], ["1"]], claimed=3))
        record("torus.fail.claimed_M_mismatch", False, "schema.claimed_M_matches", r)
        # exact boundary: distance exactly 1 in one coordinate passes
        r = verify_file("selftest_torus_exact1.json", tor_obj("st-tor-exact1", 2, [["0", "0"], ["1", "0"]]))
        record("torus.positive.exact_distance_1_passes", True, None, r)
        # d=5/368 bound tests through certificate function
        bc_t = exact_bound_certificate(368, 5)
        tests.append({"name": "torus.bound.d5_M368_beats", "expected_ok": True,
                      "actual_ok": bool(bc_t["beats_certified_baseline"]), "matched": bool(bc_t["beats_certified_baseline"])})

        # ---- NPA manifest fixtures ----
        def sha_of(p):
            return sha256_file(p)

        psd_path = root / "npa_dual_psd.npy"
        _np.save(psd_path, _np.array([[2.0, 0.0], [0.0, 1.0]], dtype=_np.float64))
        nonpsd_path = root / "npa_dual_nonpsd.npy"
        _np.save(nonpsd_path, _np.array([[1.0, 0.0], [0.0, -1.0]], dtype=_np.float64))

        def npa_obj(cid, **over):
            obj = {
                "manifest_kind": "npa_degree4",
                "claim_id": cid,
                "claim": "alpha*(C7⊠²) <= 10",
                "claim_type": "upper",
                "graph": "C7⊠²",
                "level": 4,
                "definition": {"moment_basis": "degree-4 NPA", "localizers": ["clique 2x2"]},
                "solver": {"name": "CLARABEL", "version": "0.11.1", "status": "optimal"},
                "objectives": {"primal": 10.0, "dual": 10.0},
                "residuals": {"primal": 1e-9, "dual": 1e-9},
                "psd_min_eigenvalues": {"moment": -1e-9, "localizer": -1e-9},
                "dual_receipt": {
                    "threshold": 11.0,
                    "margin": 1.0,
                    "claimed_dual_objective": 10.0,
                    "claimed_min_eigenvalue": 1.0,
                    "matrices": [{
                        "name": "dual_block_0", "path": psd_path.name,
                        "sha256": sha_of(psd_path), "shape": [2, 2], "dtype": "float64",
                        "min_eigenvalue": 1.0,
                    }],
                },
            }
            obj.update(over)
            return obj

        r = verify_file("selftest_npa_ok.json", npa_obj("st-npa-ok"))
        record("npa.positive.clarabel_upper_receipt", True, None, r)
        assert r["accepted"] is True
        r = verify_file("selftest_npa_scs.json", npa_obj("st-npa-scs", solver={"name": "SCS"}))
        record("npa.fail.scs_only_rejected", False, "solver.clarabel_only", r)
        r = verify_file("selftest_npa_scsflag.json", npa_obj("st-npa-scsflag", scs_only=True))
        record("npa.fail.scs_flag_rejected", False, "solver.clarabel_only", r)
        r = verify_file("selftest_npa_level3.json", npa_obj("st-npa-l3", level=3))
        record("npa.fail.level_not_4", False, "degree.level_4", r)
        r = verify_file("selftest_npa_nonpsd.json", npa_obj("st-npa-nonpsd", dual_receipt={
            "threshold": 11.0, "margin": 1.0, "claimed_dual_objective": 10.0,
            "matrices": [{"name": "bad", "path": nonpsd_path.name, "sha256": sha_of(nonpsd_path),
                          "shape": [2, 2], "dtype": "float64"}]}))
        record("npa.fail.nonpsd_dual_matrix", False, "psd", r)
        r = verify_file("selftest_npa_gap.json", npa_obj("st-npa-gap",
                        objectives={"primal": 10.0, "dual": 12.0}))
        record("npa.fail.primal_dual_inconsistent", False, "objectives.primal_dual_agreement", r)
        r = verify_file("selftest_npa_resid.json", npa_obj("st-npa-resid", residuals={"primal": 1e-3, "dual": 1e-9}))
        record("npa.fail.residual_too_large", False, "residuals.bounded", r)
        r = verify_file("selftest_npa_margin.json", npa_obj("st-npa-margin", dual_receipt={
            "threshold": 11.0, "margin": 1.0, "claimed_dual_objective": 11.0,
            "claimed_min_eigenvalue": 1.0,
            "matrices": [{"name": "d", "path": psd_path.name, "sha256": sha_of(psd_path),
                          "shape": [2, 2], "dtype": "float64"}]},
            objectives={"primal": 11.0, "dual": 11.0}))
        record("npa.fail.zero_margin_threshold", False, "positive_margin", r)
        r = verify_file("selftest_npa_hash.json", npa_obj("st-npa-hash", dual_receipt={
            "threshold": 11.0, "margin": 1.0,
            "matrices": [{"name": "d", "path": psd_path.name, "sha256": "0" * 64,
                          "shape": [2, 2], "dtype": "float64"}]}))
        record("npa.fail.matrix_hash_mismatch", False, "sha256", r)
        r = verify_file("selftest_npa_noreceipt.json", npa_obj("st-npa-noreceipt", dual_receipt=None))
        record("npa.fail.missing_dual_receipt", False, "dual_receipt.present", r)
        r = verify_file("selftest_npa_eigs.json", npa_obj("st-npa-eigs", dual_receipt={
            "threshold": 11.0, "margin": 1.0,
            "eigenvalues": [2.0, 1.0], "claimed_min_eigenvalue": 1.0}))
        record("npa.positive.eigenvalue_list_receipt", True, None, r)

        # ---- POVM fixtures ----
        # Positive control: rank-1 classical independent set of size 10 in C7^2.
        sites = [[x, y] for x in range(7) for y in range(7)]

        def confusable(a, b):
            dx = abs(a[0] - b[0]); dy = abs(a[1] - b[1])
            return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1

        # Known zero-conflict 10-set in C7^2 (alpha(C7^2)=10).
        indep = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
                 (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
        assert len(indep) == 10
        assert all(not confusable(a, b) for i, a in enumerate(indep) for b in indep[i + 1:])
        eff = _np.zeros((10, 49, 1, 1), dtype=_np.complex128)
        for i, (sx, sy) in enumerate(indep):
            u = sx * 7 + sy
            eff[i, u, 0, 0] = 1.0
        rho = _np.array([[1.0]], dtype=_np.complex128)
        povm_path = root / "povm_control.npz"
        _np.savez(povm_path, rho=rho, effects=eff)

        def povm_obj(cid, **over):
            obj = {
                "manifest_kind": "povm_code",
                "claim_id": cid,
                "claim": "control: rank-1 classical 10-code on C7⊠²",
                "claim_type": "povm_control",
                "graph": "C7⊠²",
                "m": 10,
                "rank": 1,
                "local_dimension": 1,
                "sites": sites,
                "data": {"path": povm_path.name, "sha256": sha_of(povm_path)},
            }
            obj.update(over)
            return obj

        r = verify_file("selftest_povm_control.json", povm_obj("st-povm-control"))
        record("povm.positive.classical_m10_control", True, None, r)
        assert r["accepted"] is False

        # Rank-2 positive control (m=2) on two non-confusable sites with orthogonal swaps.
        eff2 = _np.zeros((2, 49, 2, 2), dtype=_np.complex128)
        p0 = 0 * 7 + 0
        p3 = 3 * 7 + 3
        proj0 = _np.array([[1.0, 0.0], [0.0, 0.0]]) / 2
        proj1 = _np.array([[0.0, 0.0], [0.0, 1.0]]) / 2
        eff2[0, p0] = proj0
        eff2[0, p3] = proj1
        eff2[1, p0] = proj1
        eff2[1, p3] = proj0
        rho2 = _np.eye(2, dtype=_np.complex128) / 2
        povm2_path = root / "povm_control_rank2.npz"
        _np.savez(povm2_path, rho=rho2, effects=eff2)
        r = verify_file("selftest_povm_rank2.json", povm_obj(
            "st-povm-rank2", claim="control rank-2", m=2, rank=2, local_dimension=2,
            data={"path": povm2_path.name, "sha256": sha_of(povm2_path)}))
        record("povm.positive.rank2_control", True, None, r)

        # Bad: m=11 rank-1 claimed certificate, cannot be valid (alpha=10).
        eff11 = _np.zeros((11, 49, 1, 1), dtype=_np.complex128)
        for i in range(10):
            eff11[i, indep[i][0] * 7 + indep[i][1], 0, 0] = 1.0
        eff11[10, 0, 0, 0] = 1.0  # duplicate site -> confusable overlap
        bad11_path = root / "povm_bad_m11.npz"
        _np.savez(bad11_path, rho=rho, effects=eff11)
        r = verify_file("selftest_povm_m11_bad.json", povm_obj(
            "st-povm-m11-bad", claim_type="povm_m11_code", m=11,
            data={"path": bad11_path.name, "sha256": sha_of(bad11_path)}))
        record("povm.fail.m11_rank1_invalid", False, "orthogonality", r)

        # Bad: non-PSD effect
        eff_neg = eff.copy()
        eff_neg[0, indep[0][0] * 7 + indep[0][1], 0, 0] = -1.0
        neg_path = root / "povm_neg.npz"
        _np.savez(neg_path, rho=rho, effects=eff_neg)
        r = verify_file("selftest_povm_neg.json", povm_obj(
            "st-povm-neg", data={"path": neg_path.name, "sha256": sha_of(neg_path)}))
        record("povm.fail.nonpsd_effect", False, "effects.psd", r)

        # Bad: unequal completeness
        eff_inc = eff.copy()
        eff_inc[0, indep[0][0] * 7 + indep[0][1], 0, 0] = 0.5
        inc_path = root / "povm_incomplete.npz"
        _np.savez(inc_path, rho=rho, effects=eff_inc)
        r = verify_file("selftest_povm_incomplete.json", povm_obj(
            "st-povm-incomplete", data={"path": inc_path.name, "sha256": sha_of(inc_path)}))
        record("povm.fail.unequal_completeness", False, "completeness", r)

        # Bad: confusable overlap between distinct messages (m=2)
        eff2_bad = eff2.copy()
        eff2_bad[1, p0] = proj0  # same support at same vertex
        bad2_path = root / "povm_overlap.npz"
        _np.savez(bad2_path, rho=rho2, effects=eff2_bad)
        r = verify_file("selftest_povm_overlap.json", povm_obj(
            "st-povm-overlap", m=2, rank=2, local_dimension=2,
            data={"path": bad2_path.name, "sha256": sha_of(bad2_path)}))
        record("povm.fail.confusable_overlap", False, "orthogonality", r)

        # ---- Lean fixtures ----
        lean_good = root / "selftest_lean_good.lean"
        lean_good.write_text("theorem foo : 1 = 1 := rfl\ntheorem bar : True := by trivial\n", encoding="utf-8")
        lean_log = root / "selftest_lean_good.log"
        lean_log.write_text("'foo' does not depend on any axioms\n"
                            "'bar' depends on axioms: [propext, Classical.choice, Quot.sound]\n", encoding="utf-8")

        def lean_obj(cid, **over):
            obj = {
                "manifest_kind": "lean_module",
                "claim_id": cid,
                "files": [{"path": lean_good.name, "sha256": sha256_file(lean_good),
                           "declarations": ["foo", "bar"]}],
                "lean": {"version": "4.32.2", "exit_code": 0,
                         "stdout_path": lean_log.name,
                         "command": ["/opt/homebrew/bin/lean", lean_good.name]},
                "axioms": {"foo": [], "bar": ["propext", "Classical.choice", "Quot.sound"]},
            }
            obj.update(over)
            return obj

        r = verify_file("selftest_lean_good.json", lean_obj("st-lean-good"))
        record("lean.positive.allowed_and_none_axioms", True, None, r)

        # pod5-lean-evidence/1 layout + lean --json JSONL capture compatibility
        p5_log = root / "selftest_pod5_good.stdout.jsonl"
        p5_log.write_text(
            json.dumps({"data": "'foo' does not depend on any axioms", "severity": "information"}) + "\n"
            + json.dumps({"data": "'bar' depends on axioms: [propext, Classical.choice, Quot.sound]",
                          "severity": "information"}) + "\n",
            encoding="utf-8",
        )
        r = verify_file("selftest_pod5_good.json", {
            "schema": "pod5-lean-evidence/1",
            "agent": "selftest",
            "pod": "pod5_lean",
            "lean": {"version": "4.32.2", "toolchain": "leanprover/lean4:v4.32.2"},
            "modules": [{
                "module": "selftest_lean_good",
                "source_path": lean_good.name,
                "sha256": sha256_file(lean_good),
                "declarations": ["foo", "bar"],
                "axioms": {"foo": [], "bar": ["propext", "Classical.choice", "Quot.sound"]},
                "stdout": {"path": p5_log.name, "sha256": sha256_file(p5_log)},
                "exit_status": 0,
            }],
        })
        record("lean.positive.pod5_schema_jsonl_capture", True, None, r)
        p5_bad = root / "selftest_pod5_bad.stdout.jsonl"
        p5_bad.write_text(
            json.dumps({"data": "'foo' depends on axioms: [propext, sorryAx]", "severity": "information"}) + "\n",
            encoding="utf-8",
        )
        r = verify_file("selftest_pod5_bad.json", {
            "schema": "pod5-lean-evidence/1",
            "pod": "pod5_lean",
            "lean": {"version": "4.32.2"},
            "modules": [{
                "module": "selftest_lean_good",
                "source_path": lean_good.name,
                "sha256": sha256_file(lean_good),
                "declarations": ["foo"],
                "axioms": {"foo": ["propext"]},
                "stdout": {"path": p5_bad.name, "sha256": sha256_file(p5_bad)},
                "exit_status": 0,
            }],
        })
        record("lean.fail.pod5_jsonl_bad_axiom", False, "axioms.allowed", r)

        # comment/string mentions must not be flagged
        lean_comm = root / "selftest_lean_comments.lean"
        lean_comm.write_text("-- sorry in a comment\n/- block admit /- nested axiom -/ native_decide -/\n"
                             "def s := \"sorry admit axiom native_decide\"\ntheorem foo : 1 = 1 := rfl\n",
                             encoding="utf-8")
        r = verify_file("selftest_lean_comments.json", {
            "manifest_kind": "lean_module", "claim_id": "st-lean-comments",
            "files": [{"path": lean_comm.name, "sha256": sha256_file(lean_comm), "declarations": ["foo"]}],
            "lean": {"version": "4.32.2", "exit_code": 0, "stdout_path": lean_log.name},
            "axioms": {"foo": []},
        })
        record("lean.positive.comments_strings_ignored", True, None, r)

        for bad_tok in ("sorry", "admit", "axiom", "native_decide"):
            lb = root / f"selftest_lean_bad_{bad_tok}.lean"
            lb.write_text(f"theorem foo : 1 = 1 := by\n  {bad_tok}\n", encoding="utf-8")
            r = verify_file(f"selftest_lean_bad_{bad_tok}.json", {
                "manifest_kind": "lean_module", "claim_id": f"st-lean-bad-{bad_tok}",
                "files": [{"path": lb.name, "sha256": sha256_file(lb), "declarations": ["foo"]}],
                "lean": {"version": "4.32.2", "exit_code": 0, "stdout_path": lean_log.name},
                "axioms": {"foo": []},
            })
            record(f"lean.fail.forbidden_token_{bad_tok}", False, "static_no_forbidden_tokens", r)

        lean_badaxiom = root / "selftest_lean_badaxiom.log"
        lean_badaxiom.write_text("'foo' depends on axioms: [propext, sorryAx]\n", encoding="utf-8")
        r = verify_file("selftest_lean_badaxiom.json", {
            **lean_obj("st-lean-badaxiom"),
            "lean": {"version": "4.32.2", "exit_code": 0, "stdout_path": lean_badaxiom.name},
            "axioms": {"foo": ["propext"]},
        })
        # declarations foo and bar both expected; bar absent -> fails too, but check specific bad axiom
        record("lean.fail.bad_axiom_sorryAx", False, "axioms.allowed", r)

        lean_other = root / "selftest_lean_other.log"
        lean_other.write_text("'foo' does not depend on any axioms\n"
                              "'bar' depends on axioms: [propext, Classical.choice, Quot.sound, Lean.ofReduceBool]\n",
                              encoding="utf-8")
        r = verify_file("selftest_lean_other.json", {
            **lean_obj("st-lean-other"),
            "lean": {"version": "4.32.2", "exit_code": 0, "stdout_path": lean_other.name},
        })
        record("lean.fail.disallowed_axiom_token", False, "axioms.allowed", r)

        r = verify_file("selftest_lean_exit.json", {
            **lean_obj("st-lean-exit"),
            "lean": {"version": "4.32.2", "exit_code": 1, "stdout_path": lean_log.name},
        })
        record("lean.fail.nonzero_exit_code", False, "lean.exit_code_zero", r)

        r = verify_file("selftest_lean_version.json", {
            **lean_obj("st-lean-version"),
            "lean": {"version": "4.32.1", "exit_code": 0, "stdout_path": lean_log.name},
        })
        record("lean.fail.wrong_lean_version", False, "lean.version_4_32_2", r)

        r = verify_file("selftest_lean_mismatch.json", {
            **lean_obj("st-lean-mismatch"),
            "axioms": {"foo": ["propext"], "bar": ["propext", "Classical.choice", "Quot.sound"]},
        })
        record("lean.fail.claimed_axioms_mismatch", False, "axioms.claimed_matches", r)

        # strict JSON parser tests
        strict_ok = True
        try:
            loads_strict(b'{"a": 1, "a": 2}')
            strict_ok = False
        except InputError:
            pass
        try:
            loads_strict(b'{"a": NaN}')
            strict_ok = False
        except InputError:
            pass
        try:
            loads_strict(b'{"a": 1e999}')
            strict_ok = False
        except InputError:
            pass
        tests.append({"name": "json.strict_rejects_duplicate_nan_inf", "expected_ok": True,
                      "actual_ok": strict_ok, "matched": strict_ok})

    passed = sum(1 for t in tests if t["matched"])
    failed = len(tests) - passed
    return {"ok": failed == 0, "total": len(tests), "passed": passed, "failed": failed, "tests": tests}


# ---------------------------------------------------------------------------
# Schema/interface description
# ---------------------------------------------------------------------------

def schema_document():
    return {
        "tool": TOOL,
        "version": VERSION,
        "cli": {
            "--selftest": "run deterministic positive + intentional-failure fixtures",
            "--witness PATH": "verify one discrete_z7 or continuous_torus JSON witness (repeatable)",
            "--manifest PATH": "verify one npa_degree4, povm_code, or lean_module JSON manifest (repeatable)",
            "--scan-dir DIR": "recursively discover kind-tagged witness/manifest JSON files (repeatable)",
            "--json-out PATH": "also write the JSON report to PATH",
            "--authorize-pod-scan": "required with --scan-dir on Pod-1..5 directories (root hard-sync only)",
            "--rerun-lean": "re-execute lean.command from each lean_module manifest and parse fresh #print axioms output",
            "--schema": "print this interface document and exit",
        },
        "witness_format": {
            "discrete_z7": {
                "required": ["witness_id", "kind", "d", "claimed_M", "points", "source"],
                "d": "int 1..16", "claimed_M": "int >=1 == len(points)",
                "points": "list of claimed_M lists of d JSON integers in [0,6] (bool/float/str rejected)",
                "source": "{pod, agent, method} non-empty strings; optional notes must be a string",
                "methods": ["bigint coordinate-value bitmask over point indices",
                            "direct cyclic Chebyshev L_infinity pairwise check"],
            },
            "continuous_torus": {
                "required": ["witness_id", "kind", "d", "claimed_M", "points", "source"],
                "d": "int 1..16", "claimed_M": "int >=1 == len(points)",
                "points": "list of claimed_M lists of d coordinate strings 'p'/'p/q' or JSON ints; each 0 <= x < 7/2; exact Fraction certification; floats/bools rejected",
                "source": "{pod, agent, method} non-empty strings; optional notes must be a string",
            },
        },
        "manifest_formats": {
            "npa_degree4": {
                "manifest_kind": "npa_degree4",
                "required": ["manifest_kind", "claim_id", "claim_type", "level", "definition",
                             "solver", "objectives", "residuals", "psd_min_eigenvalues", "dual_receipt"],
                "claim_type": "upper | lower | diagnostic; only upper can be accepted as exclusion certificate",
                "level": "must be 4",
                "solver": "{'name':'CLARABEL',...} (CLARABEL-only; SCS-only rejected)",
                "objectives": "{'primal': number, 'dual': number}",
                "residuals": "non-empty object of non-negative numeric residuals <= 1e-6",
                "psd_min_eigenvalues": "non-empty object name -> min eigenvalue >= -1e-7",
                "dual_receipt": "{'threshold': 11.0, 'margin': positive, 'claimed_dual_objective': number, 'claimed_min_eigenvalue': number, 'matrices': [{'path','sha256','shape','dtype','key'?,'min_eigenvalue'?}]} or {'eigenvalues':[...]}",
                "acceptance": "all checks pass, claim_type upper, CLARABEL-only, level 4, threshold-dual >= 1e-6, verified PSD eigenvalue receipt",
            },
            "povm_code": {
                "manifest_kind": "povm_code",
                "required": ["manifest_kind", "claim_id", "claim_type", "graph", "m", "rank",
                             "local_dimension", "sites", "data"],
                "claim_type": "povm_m11_code | povm_control; only povm_m11_code with m=11 on C7⊠² is accepted",
                "sites": "all 49 vertices [[x,y],...] of C7 strong C7 in effect-axis order",
                "data": "{'path':'arrays.npz','sha256':...,'rho_key':'rho','effects_key':'effects','vectors_key':'vectors'}",
                "arrays": "rho (r,r) Hermitian PSD trace 1, rank r; effects (m,49,r,r) Hermitian PSD; optional vectors (m,49,r) rank-one, effects = w w^H",
                "tolerances": "hermitian/PSD 1e-9, completeness Frobenius 1e-9, Gram 1e-12, orthogonality Frobenius 1e-12, trace 1e-9",
            },
            "lean_module": {
                "manifest_kind": "lean_module",
                "required": ["manifest_kind", "claim_id", "files", "lean", "axioms"],
                "files": "[{'path':'*.lean','sha256':...,'declarations':['name',...]}]",
                "lean": "{'version':'4.32.2','exit_code':0,'stdout_path'|'log_path'|'print_axioms_output':...,'command':[...] optional for --rerun-lean}",
                "axioms": "{declaration: [axiom names]} matching parsed #print axioms output",
                "allowed_axioms": list(ALLOWED_AXIOMS),
                "forbidden_static_tokens": list(LEAN_FORBIDDEN_TOKENS),
                "acceptance": "sha256 matches, static scan clean, exit 0, version 4.32.2, every declaration parsed with axioms subset of allowed and matching claimed",
            },
        },
        "limits_and_conventions": {
            "no_floats_for_lower_bound_certification": True,
            "discrete_methods_independent": True,
            "torus_large_M_method": "exact integer LCM scaling equivalent to Fraction; Fraction direct for pairs*d <= 2e6",
            "no_arbitrary_resource_limits": True,
        },
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog=TOOL,
        description="Standalone deterministic verifier for lower-bound/quantum campaign artifacts.",
    )
    parser.add_argument("--selftest", action="store_true", help="run deterministic self-tests")
    parser.add_argument("--witness", action="append", default=[], metavar="PATH", help="witness JSON path (repeatable)")
    parser.add_argument("--manifest", action="append", default=[], metavar="PATH", help="quantum/Lean manifest JSON path (repeatable)")
    parser.add_argument("--scan-dir", action="append", default=[], metavar="DIR", help="recursively discover witness/manifest JSON files (repeatable)")
    parser.add_argument("--json-out", default=None, metavar="PATH", help="write JSON report to PATH")
    parser.add_argument("--authorize-pod-scan", action="store_true",
                        help="allow --scan-dir on Pod-1..5 directories (root hard-sync only)")
    parser.add_argument("--rerun-lean", action="store_true", help="re-execute lean.command from lean manifests")
    parser.add_argument("--schema", action="store_true", help="print interface/schema documentation as JSON and exit")
    args = parser.parse_args(argv)

    if args.schema:
        report = schema_document()
        print(json.dumps(report, sort_keys=True, indent=2, allow_nan=False))
        return 0

    verify_requested = bool(args.witness or args.manifest or args.scan_dir)
    if not args.selftest and not verify_requested:
        parser.print_usage(sys.stderr)
        print("error: specify --selftest, --witness/--manifest/--scan-dir, or --schema", file=sys.stderr)
        return 2

    report = {"tool": TOOL, "version": VERSION, "mode": [], "ok": True}
    if args.selftest:
        st = run_selftest()
        report["mode"].append("selftest")
        report["selftest"] = st
        report["ok"] = report["ok"] and st["ok"]
    if verify_requested:
        results, discovery = verify_paths(args.witness, args.manifest, args.scan_dir,
                                          rerun_lean=args.rerun_lean,
                                          authorize_pod_scan=args.authorize_pod_scan)
        passed = sum(1 for r in results if r["ok"])
        accepted = sum(1 for r in results if r.get("accepted"))
        report["mode"].append("verify")
        report["results"] = results
        report["discovery"] = discovery
        report["summary"] = {
            "checked": len(results),
            "passed": passed,
            "failed": len(results) - passed,
            "accepted_as_certificate": accepted,
        }
        report["ok"] = report["ok"] and all(r["ok"] for r in results)

    report = json_safe(report)
    text = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_name(out.name + f".tmp.{os.getpid()}")
        try:
            tmp.write_text(text, encoding="utf-8")
            os.replace(tmp, out)
        finally:
            if tmp.exists():
                tmp.unlink()
    sys.stdout.write(text)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
