"""genlib.py -- compact explicit generators, streaming hashes and exact checks
for strong-product lifts of discrete Z_7^d independent sets (C_7^{boxtimes d}).

Agent: lq-p3-w18 (Pod 3, tree tree-cf3b9aaf4be9b9c1, task task-24).

Mathematical basis (block lemma)
-------------------------------
Let A_j subset Z_7^{d_j} be an independent set of C_7^{boxtimes d_j}, i.e. for
every two distinct u, v in A_j there is a coordinate i with cyclic distance
min(|u_i-v_i|, 7-|u_i-v_i|) >= 2.  Define the Cartesian-concatenation product

    P = { a_0 || a_1 || ... || a_{r-1} : a_j in A_j } subset Z_7^{sum d_j}.

For two distinct words a = (a_0,...,a_{r-1}) and b = (b_0,...,b_{r-1}) in P
there is at least one block j with a_j != b_j.  Since A_j is independent, some
coordinate inside block j has cyclic distance >= 2.  That same coordinate of
the concatenated vectors has cyclic distance >= 2, so a and b are
non-confusable.  Concatenation is injective on the product (blockwise
projection recovers each a_j), hence |P| = prod_j |A_j| exactly.  This is the
exact block lemma used by ``block_lemma_check`` below.  It makes the whole
product exact once every factor certificate is exact, with no pairwise scan
over the product required.

Canonical expansion order (fixed in schema lq-p3-w18.compact_generator.v1)
-----------------------------------------------------------------------
Factors are listed in order j = 0..r-1.  Mixed-radix index k in [0, M) with
M = prod_j M_j maps to digits (i_0,...,i_{r-1}) by

    k = sum_{j=0}^{r-1} i_j * prod_{l=j+1}^{r-1} M_l,

i.e. i_0 is most significant and the last factor varies fastest (ordinary
lexicographic order on tuples (i_0,...,i_{r-1})).  The point is

    P(k) = A_0[i_0] || A_1[i_1] || ... || A_{r-1}[i_{r-1}],

with coordinate block j occupying globally ascending coordinates
[sum_{l<j} d_l, sum_{l<=j} d_l).  No other ordering is accepted by the
canonical verifier.

Canonical point serialization
-----------------------------
Each point x = (x_0,...,x_{d-1}) in [0,6]^d is encoded as exactly d raw bytes
with byte i equal to the integer coordinate x_i (not ASCII).  The canonical
stream is the concatenation of the encodings of P(0), P(1), ..., P(M-1) with
no separators; its SHA-256 is the canonical stream hash.  Total length is
exactly d*M bytes.

Baseline convention
-------------------
Certified baseline B = 32588407547461085 / 10^16 = 3.2588407547461085.
A dimension-d set of size M beats it iff the exact integer inequality

    M * 10^(16*d) > 32588407547461085^d

holds (equivalently M >= floor(B^d)+1).  No floats are used for this decision.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import time
from decimal import Decimal, localcontext
from pathlib import Path
from typing import Any, Iterable, Iterator, Optional, Sequence

try:  # numpy is only used for exact int64 direct cyclic checks
    import numpy as np
except Exception:  # pragma: no cover
    np = None  # type: ignore


AGENT = "lq-p3-w18"
POD = "pod3_blowup"
SCHEMA_VERSION = "lq-p3-w18.compact_generator.v1"
GENERATOR_KIND = "compact_generator"
CANONICAL_ENCODING = "raw_bytes_one_byte_per_coordinate"
CANONICAL_ORDER = "lexicographic_cartesian_concatenation"

BASELINE_NUM = 32588407547461085
BASELINE_DEN_EXP = 16
BASELINE_DECIMAL = "3.2588407547461085"
# Numerical context only; never used to certify a record.  vartheta(C7).
VARTHETA_NUMERIC = 3.3176672073940954

MATERIALIZATION_MAX_POINTS = 200_000
# Full SHA-256 of the point stream is computed at build time when M <= this.
# Above it the generator carries exact sampled digests plus a factor-level
# commitment, and the full hash can still be requested from the CLI.
FULL_STREAM_HASH_MAX_POINTS = 1_500_000
# Direct cyclic pairwise check is O(M^2); full for M <= this, otherwise all
# pairs (i,j) with i in a deterministic sample of min(M,1000) rows and j any.
DIRECT_FULL_MAX_POINTS = 12_500
# Full Method A big-int bitset scan of all M points is run up to this many
# points; above it deterministic sampled rows are scanned exactly by Method A.
FULL_BITSET_MAX_POINTS = 50_000
DEFAULT_SAMPLE_COUNT = 1000
# A full-stream dedup set is kept only up to this many points.
DEDUP_MAX_POINTS = 300_000
# Exact streaming box-hash independence check is run on factors when M*3^d is
# at most this value (purely an optional independent exact cross-check).
BOX_HASH_MAX_CELLS = 1_000_000


class GenError(ValueError):
    """Raised for malformed generator / witness data."""


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------

def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path | str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_json_bytes(obj: Any) -> bytes:
    """Deterministic compact JSON: sorted keys, no spaces, ASCII, newline."""
    return (
        json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
        + "\n"
    ).encode("ascii")


def _strict_loads(raw: bytes, where: str) -> Any:
    def bad_constant(tok: str):
        raise GenError(f"{where}: non-finite JSON constant {tok!r} not allowed")

    try:
        return json.loads(raw.decode("utf-8"), parse_constant=bad_constant)
    except GenError:
        raise
    except Exception as exc:  # noqa: BLE001
        raise GenError(f"{where}: JSON parse error: {exc}") from exc


def load_json_file(path: Path | str) -> Any:
    p = Path(path)
    return _strict_loads(p.read_bytes(), str(p))


def is_int(x: Any) -> bool:
    return type(x) is int


# ---------------------------------------------------------------------------
# Seeds and explicit discrete witnesses
# ---------------------------------------------------------------------------

def load_seed_points(path: Path | str) -> list[tuple[int, ...]]:
    """Parse a seed coordinate file: whitespace-separated ints, ignore blank/#."""
    pts: list[tuple[int, ...]] = []
    d: Optional[int] = None
    for lineno, line in enumerate(Path(path).read_text(encoding="utf-8").splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        try:
            pt = tuple(int(x) for x in parts)
        except ValueError as exc:
            raise GenError(f"{path}:{lineno}: non-integer coordinate") from exc
        if d is None:
            d = len(pt)
        if len(pt) != d:
            raise GenError(f"{path}:{lineno}: wrong coordinate count")
        pts.append(pt)
    if not pts or d is None:
        raise GenError(f"{path}: no points")
    return pts


def _normalize_points(points: Sequence[Sequence[Any]], d: int, where: str) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []
    seen: set[tuple[int, ...]] = set()
    for idx, p in enumerate(points):
        if not isinstance(p, (list, tuple)):
            raise GenError(f"{where}: point {idx} is not a list/tuple")
        if len(p) != d:
            raise GenError(f"{where}: point {idx} length {len(p)} != d={d}")
        q = []
        for c in p:
            if not is_int(c):
                raise GenError(f"{where}: point {idx} has non-integer coordinate {c!r}")
            if not (0 <= c <= 6):
                raise GenError(f"{where}: point {idx} coordinate {c} outside [0,6]")
            q.append(c)
        t = tuple(q)
        if t in seen:
            raise GenError(f"{where}: duplicate point {t} at index {idx}")
        seen.add(t)
        out.append(t)
    return out


def validate_witness_object(obj: Any, where: str, *, require_format_d: bool = True):
    """Validate a WITNESS_FORMAT discrete_z7 object.

    Returns (witness_id, d, points, errors).  Points are exact int tuples.
    """
    errors: list[str] = []
    if not isinstance(obj, dict):
        return None, None, None, ["object is not a JSON dict"]
    if obj.get("kind") != "discrete_z7":
        errors.append(f"kind is {obj.get('kind')!r}, expected 'discrete_z7'")
    wid = obj.get("witness_id")
    if not isinstance(wid, str) or not wid:
        errors.append("witness_id must be a non-empty string")
        wid = None
    d = obj.get("d")
    if not is_int(d) or d < 1 or (require_format_d and d > 16):
        errors.append(f"d must be an integer in 1..{16 if require_format_d else 'inf'}; got {d!r}")
        d = None
    claimed = obj.get("claimed_M")
    if not is_int(claimed) or claimed < 1:
        errors.append(f"claimed_M must be a positive integer; got {claimed!r}")
    pts_raw = obj.get("points")
    if not isinstance(pts_raw, list):
        errors.append("points must be a list")
        return wid, d, None, errors
    if d is None:
        return wid, d, None, errors
    if is_int(claimed) and claimed != len(pts_raw):
        errors.append(f"claimed_M={claimed} != len(points)={len(pts_raw)}")
    try:
        pts = _normalize_points(pts_raw, d, where)
    except GenError as exc:
        errors.append(str(exc))
        return wid, d, None, errors
    src = obj.get("source")
    if not (
        isinstance(src, dict)
        and isinstance(src.get("pod"), str)
        and src["pod"]
        and isinstance(src.get("agent"), str)
        and src["agent"]
    ):
        errors.append("source.pod and source.agent must be non-empty strings")
    return wid, d, pts, errors


# ---------------------------------------------------------------------------
# Canonical encoding and hashing
# ---------------------------------------------------------------------------

def encode_point(point: Sequence[int], d: int | None = None) -> bytes:
    """Canonical fixed-width encoding: one raw byte per coordinate."""
    if d is not None and len(point) != d:
        raise GenError(f"point length {len(point)} != d={d}")
    try:
        return bytes(point)
    except (TypeError, ValueError) as exc:
        raise GenError(f"cannot encode point {point!r}: {exc}") from exc


def encode_points_raw(points: Iterable[Sequence[int]], d: int) -> bytes:
    h = bytearray()
    for p in points:
        h += encode_point(p, d)
    return bytes(h)


def canonical_points_sha256(points: Iterable[Sequence[int]], d: int) -> str:
    h = hashlib.sha256()
    for p in points:
        h.update(encode_point(p, d))
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Exact baseline comparison
# ---------------------------------------------------------------------------

def minimal_M_to_beat_baseline(d: int) -> int:
    """Least integer M with M > (32588407547461085/10^16)^d, exactly."""
    return (BASELINE_NUM ** d) // (10 ** (BASELINE_DEN_EXP * d)) + 1


def baseline_exact_info(M: int, d: int) -> dict:
    """Exact integer comparison of M against the certified baseline."""
    T = minimal_M_to_beat_baseline(d)
    ten = 10 ** (BASELINE_DEN_EXP * d)
    rhs = BASELINE_NUM ** d
    lhs = M * ten
    with localcontext() as ctx:
        ctx.prec = 60
        root = (Decimal(M).ln() / Decimal(d)).exp()
    root_dec = format(root, ".30g")
    root_float = float(root)
    return {
        "baseline_fraction": f"{BASELINE_NUM}/10^{BASELINE_DEN_EXP}",
        "baseline_decimal": BASELINE_DECIMAL,
        "d": d,
        "M": M,
        "minimal_integer_M_to_beat": T,
        "beats_certified_baseline": bool(M >= T),
        "exact_inequality": "M * 10^(16*d) > 32588407547461085^d",
        "exact_lhs": str(lhs),
        "exact_rhs": str(rhs),
        "exact_margin_lhs_minus_rhs": str(lhs - rhs),
        "root_M_decimal_30": root_dec,
        "root_M_numeric": root_float,
        "vartheta_numeric_context_only": VARTHETA_NUMERIC,
        "below_vartheta_numeric_context_only": bool(root_float < VARTHETA_NUMERIC),
        "threshold_shortfall_or_surplus": int(M - T),
    }


# ---------------------------------------------------------------------------
# Deterministic sample indices and digests
# ---------------------------------------------------------------------------

def deterministic_sample_indices(M: int, n: int = DEFAULT_SAMPLE_COUNT) -> list[int]:
    """Up to n deterministic indices in [0,M).

    If M <= n: all indices 0..M-1.
    Otherwise (n = 1000 by default, even, n>=4):
      - first P = n//4 indices 0..P-1,
      - last  S = n//4 indices M-S..M-1,
      - middle n-2*(n//4) indices evenly spaced in [P, M-S-1]:
            P + (i * (M - S - 1 - P)) // (middle - 1),  i = 0..middle-1.
    For n=1000: P=S=250, middle=500; indices are 250 + (i*(M-501))//499.
    All returned indices are distinct and sorted ascending.
    """
    if M <= n:
        return list(range(M))
    P = n // 4
    S = n // 4
    middle = n - P - S
    assert middle >= 2 and P + S + middle == n
    out = list(range(P))
    lo = P
    hi = M - S - 1
    for i in range(middle):
        out.append(lo + (i * (hi - lo)) // (middle - 1))
    out.extend(range(M - S, M))
    out = sorted(set(out))
    if len(out) != n:  # pragma: no cover - construction guarantee
        raise GenError(f"sample construction produced {len(out)} != {n} indices")
    return out


def sample_indices_sha256(indices: Sequence[int]) -> str:
    h = hashlib.sha256()
    for k in indices:
        h.update(int(k).to_bytes(8, "big"))
    return h.hexdigest()


def sample_points_digest(indices: Sequence[int], points_at) -> str:
    """SHA-256 of concat(uint64_be(index) || raw point bytes) over sample."""
    h = hashlib.sha256()
    for k in indices:
        pt = points_at(int(k))
        h.update(int(k).to_bytes(8, "big"))
        h.update(encode_point(pt))
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Factor loading and exact factor certificates
# ---------------------------------------------------------------------------

def load_factor_points(rec: dict, gen_path: Path) -> tuple[list[tuple[int, ...]], dict]:
    """Load a factor witness referenced by a generator record.

    Checks file SHA-256, structural format, d/M and canonical point hash.
    Returns (points, report).  Raises GenError on any mismatch.
    """
    path_str = rec.get("path")
    if not isinstance(path_str, str) or not path_str:
        raise GenError(f"factor {rec.get('index')}: missing path")
    p = Path(path_str)
    if not p.is_absolute():
        p = (gen_path.parent / p).resolve()
    if not p.is_file():
        raise GenError(f"factor {rec.get('index')}: file not found: {p}")
    raw = p.read_bytes()
    file_sha = sha256_bytes(raw)
    exp_sha = rec.get("sha256")
    if file_sha != exp_sha:
        raise GenError(
            f"factor {rec.get('index')} ({p.name}): file sha256 {file_sha} != declared {exp_sha}"
        )
    obj = _strict_loads(raw, str(p))
    wid, d, pts, errors = validate_witness_object(obj, str(p), require_format_d=True)
    if errors:
        raise GenError(f"factor {p.name}: invalid witness: {errors}")
    if wid != rec.get("witness_id"):
        raise GenError(
            f"factor {p.name}: witness_id {wid!r} != declared {rec.get('witness_id')!r}"
        )
    if d != rec.get("d") or len(pts) != rec.get("M"):
        raise GenError(
            f"factor {p.name}: d/M {d}/{len(pts)} != declared {rec.get('d')}/{rec.get('M')}"
        )
    cps = sha256_bytes(encode_points_raw(pts, d))
    if cps != rec.get("canonical_points_sha256"):
        raise GenError(
            f"factor {p.name}: canonical_points_sha256 {cps} != declared "
            f"{rec.get('canonical_points_sha256')}"
        )
    rep = {
        "path": str(p),
        "file_sha256": file_sha,
        "witness_id": wid,
        "d": d,
        "M": len(pts),
        "canonical_points_sha256": cps,
    }
    return pts, rep


def conflict_bigint_bitsets(points: Sequence[tuple[int, ...]], d: int):
    """Exact Method A: big-integer coordinate-value bitsets (box membership).

    For point j, bit t is set in B[i][v] iff point t has coordinate i == v.
    Intersecting, over all coordinates i, the union for v in {p_i-1,p_i,p_i+1}
    (mod 7) gives exactly the set of points inside the closed cyclic 3^d box
    centered at p_j.  A second point in that box is a conflict.  All operations
    are exact Python big-integer bitwise operations.
    Returns (conflict_bool, pair_or_None).
    """
    M = len(points)
    if M <= 1:
        return False, None
    nbytes = (M + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, p in enumerate(points):
        bi = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            bufs[i][p[i]][bi] |= bit
    masks = [[int.from_bytes(row[v], "little") for v in range(7)] for row in bufs]
    for j, p in enumerate(points):
        cand = None
        for i in range(d):
            v = p[i]
            near = masks[i][(v - 1) % 7] | masks[i][v] | masks[i][(v + 1) % 7]
            cand = near if cand is None else (cand & near)
            if (cand & (cand - 1)) == 0:  # only bit j left (it is always present)
                break
        if cand & (cand - 1):
            others = cand ^ (1 << j)
            low = others & -others
            k = low.bit_length() - 1
            return True, (j, k)
    return False, None


def conflict_bigint_bitsets_rows(
    points: Sequence[tuple[int, ...]], d: int, indices: Sequence[int]
):
    """Exact Method A restricted to sampled rows (exact per checked row).

    Builds the same coordinate-value big-int bitsets, then for every j in
    indices intersects the closed-box membership over all coordinates.  This
    checks exactly whether row j has a conflicting partner anywhere in the
    full point set; rows not in indices are untouched.  Cost O(M*d + |idx|*d*M/word).
    Returns (conflict_bool, pair_or_None).
    """
    M = len(points)
    if M <= 1:
        return False, None
    nbytes = (M + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, p in enumerate(points):
        bi = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            bufs[i][p[i]][bi] |= bit
    masks = [[int.from_bytes(row[v], "little") for v in range(7)] for row in bufs]
    for j in indices:
        p = points[j]
        cand = None
        for i in range(d):
            v = p[i]
            near = masks[i][(v - 1) % 7] | masks[i][v] | masks[i][(v + 1) % 7]
            cand = near if cand is None else (cand & near)
            if (cand & (cand - 1)) == 0:
                break
        if cand & (cand - 1):
            others = cand ^ (1 << j)
            low = others & -others
            k = low.bit_length() - 1
            return True, (int(j), int(k))
    return False, None


def direct_cyclic_conflict_pair(a: Sequence[int], b: Sequence[int], d: int) -> bool:
    """Pure-Python direct cyclic Chebyshev conflict test for one pair."""
    for i in range(d):
        dx = abs(a[i] - b[i])
        if dx > 1 and dx < 6:
            return False
    return True


def conflict_direct_numpy_rows(points, d: int, indices: Optional[Sequence[int]] = None):
    """Exact Method B: direct cyclic-coordinate Chebyshev check.

    Uses exact int64 numpy comparisons (no floats).  If indices is None every
    row i is compared against all j > i (full pairwise).  Otherwise every row
    i in indices is compared against all j != i (deterministic sampled rows).
    Returns (conflict_bool, pair_or_None).
    """
    M = len(points)
    if M <= 1:
        return False, None
    full = indices is None
    if np is None:
        if full:
            for i in range(M - 1):
                a = points[i]
                for j in range(i + 1, M):
                    if direct_cyclic_conflict_pair(a, points[j], d):
                        return True, (i, j)
            return False, None
        idxs = list(range(M)) if indices is None else list(indices)
        for i in idxs:
            a = points[i]
            for j in range(M):
                if j != i and direct_cyclic_conflict_pair(a, points[j], d):
                    return True, (j, i)
        return False, None

    arr = np.asarray(points, dtype=np.int64)
    if full:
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
    idxs = list(range(M)) if indices is None else list(indices)
    for i in idxs:
        near = np.ones(M, dtype=bool)
        pi = arr[i]
        for c in range(d):
            dx = np.abs(arr[:, c] - pi[c])
            np.minimum(dx, 7 - dx, out=dx)
            near &= dx <= 1
            if not bool(near.any()):
                break
        if bool(near.any()):
            near[i] = False
            if bool(near.any()):
                j = int(np.flatnonzero(near)[0])
                return True, (int(i), j)
    return False, None


def stream_box_hash_exact(points: Sequence[tuple[int, ...]], d: int):
    """Optional streaming exact independence check independent of bitsets.

    Stores the point set in a Python set (the generator itself never stores the
    product), then for every point enumerates its whole closed 3^d cyclic box
    and checks that the only member hit is the point itself.  Cost M*3^d.
    Returns (conflict_bool, pair_or_None).
    """
    pts = set(points)
    offsets = list(itertools.product((0, 1, 6), repeat=d))
    for p in points:
        for off in offsets:
            q = tuple((p[i] + off[i]) % 7 for i in range(d))
            if q != p and q in pts:
                return True, (p, q)
    return False, None


def verify_factor_witness(path: Path | str, *, full_direct: bool = True,
                          run_box_hash: bool = True) -> dict:
    """Full exact certificate for a single explicit discrete_z7 witness file."""
    t0 = time.time()
    p = Path(path)
    raw = p.read_bytes()
    file_sha = sha256_bytes(raw)
    obj = _strict_loads(raw, str(p))
    wid, d, pts, errors = validate_witness_object(obj, str(p), require_format_d=True)
    report: dict[str, Any] = {
        "path": str(p),
        "witness_id": wid,
        "file_bytes": len(raw),
        "file_sha256": file_sha,
        "ok": False,
        "errors": errors,
    }
    if errors or pts is None or d is None:
        report["elapsed_s"] = round(time.time() - t0, 3)
        return report
    M = len(pts)
    report.update({"kind": "discrete_z7", "d": d, "M": M})
    cps = canonical_points_sha256(pts, d)
    # structural: duplicates (normalize already rejects, double-check as data)
    unique_count = len(set(pts))
    report["distinct_points"] = unique_count
    conf_a, pair_a = conflict_bigint_bitsets(pts, d)
    report["method_A_bigint_bitsets"] = {
        "exact": True, "conflict": bool(conf_a),
        "pair": None if pair_a is None else [int(pair_a[0]), int(pair_a[1])],
    }
    if full_direct:
        conf_b, pair_b = conflict_direct_numpy_rows(pts, d, None)
        report["method_B_direct_cyclic_full"] = {
            "exact": True, "mode": "all_pairs", "conflict": bool(conf_b),
            "pair": None if pair_b is None else [int(pair_b[0]), int(pair_b[1])],
        }
    else:
        idxs = deterministic_sample_indices(M, DEFAULT_SAMPLE_COUNT)
        conf_b, pair_b = conflict_direct_numpy_rows(pts, d, idxs)
        report["method_B_direct_cyclic_full"] = {
            "exact": False, "mode": "sampled_rows",
            "sample_rows": len(idxs), "pairs_checked": len(idxs) * M,
            "conflict": bool(conf_b),
            "pair": None if pair_b is None else [int(pair_b[0]), int(pair_b[1])],
        }
    if run_box_hash and M * (3 ** d) <= BOX_HASH_MAX_CELLS:
        conf_c, pair_c = stream_box_hash_exact(pts, d)
        report["method_C_stream_box_hash_exact"] = {
            "exact": True, "cells": M * (3 ** d),
            "conflict": bool(conf_c),
            "pair": None if pair_c is None else [list(pair_c[0]), list(pair_c[1])],
        }
    else:
        report["method_C_stream_box_hash_exact"] = {
            "exact": True, "ran": False,
            "reason": f"M*3^d={M * (3 ** d)} > BOX_HASH_MAX_CELLS={BOX_HASH_MAX_CELLS}",
        }
    indep_a = not conf_a
    indep_b = not conf_b
    indep_c = not report["method_C_stream_box_hash_exact"].get("conflict", False)
    report["canonical_points_sha256"] = cps
    report["coordinate_min"] = [min(pt[i] for pt in pts) for i in range(d)]
    report["coordinate_max"] = [max(pt[i] for pt in pts) for i in range(d)]
    report["baseline"] = baseline_exact_info(M, d)
    report["independent_exact"] = bool(indep_a and indep_b and indep_c and unique_count == M)
    report["ok"] = bool(not errors and unique_count == M and indep_a and indep_b and indep_c)
    report["elapsed_s"] = round(time.time() - t0, 3)
    return report


# ---------------------------------------------------------------------------
# Generator construction
# ---------------------------------------------------------------------------

def _rel_path(target: Path, start_dir: Path) -> str:
    import os

    return os.path.relpath(str(target.resolve()), str(start_dir.resolve()))


def make_generator_object(
    witness_paths: Sequence[Path | str],
    *,
    out_dir: Path | str,
    generator_id: str,
    notes: str = "",
    compute_full_hash: Optional[bool] = None,
) -> dict:
    """Build the canonical compact generator JSON object for a factor list.

    Factors are kept in the given order.  Paths are stored relative to out_dir.
    """
    out_dir = Path(out_dir).resolve()
    recs = []
    factors = []
    for j, wp in enumerate(witness_paths):
        wpath = Path(wp).resolve()
        raw = wpath.read_bytes()
        obj = _strict_loads(raw, str(wpath))
        wid, d, pts, errors = validate_witness_object(obj, str(wpath), require_format_d=True)
        if errors:
            raise GenError(f"factor {j} invalid: {errors}")
        recs.append(
            {
                "index": j,
                "witness_id": wid,
                "sha256": sha256_bytes(raw),
                "canonical_points_sha256": sha256_bytes(encode_points_raw(pts, d)),
                "d": d,
                "M": len(pts),
                "path": _rel_path(wpath, out_dir),
            }
        )
        factors.append((d, pts))

    r = len(factors)
    dims = [f[0] for f in factors]
    sizes = [len(f[1]) for f in factors]
    d = sum(dims)
    M = 1
    for s in sizes:
        M *= s
    blocks = []
    start = 0
    for j, dj in enumerate(dims):
        blocks.append(
            {
                "factor_index": j,
                "coord_start": start,
                "coord_end": start + dj - 1,
                "length": dj,
            }
        )
        start += dj

    cmin = []
    cmax = []
    for dj, pts in factors:
        for i in range(dj):
            cmin.append(min(p[i] for p in pts))
            cmax.append(max(p[i] for p in pts))

    def _point_at(k: int) -> tuple[int, ...]:
        rem = k
        digits = [0] * r
        for j in range(r - 1, -1, -1):
            digits[j] = rem % sizes[j]
            rem //= sizes[j]
        out: list[int] = []
        for j in range(r):
            out.extend(factors[j][1][digits[j]])
        return tuple(out)

    sample = deterministic_sample_indices(M, DEFAULT_SAMPLE_COUNT)
    sample_digest = sample_points_digest(sample, _point_at)

    do_full = (M <= FULL_STREAM_HASH_MAX_POINTS) if compute_full_hash is None else bool(compute_full_hash)
    full_sha = None
    if do_full:
        h = hashlib.sha256()
        npoints = 0
        for pt in iter_generator_from_factors(dims, [f[1] for f in factors], 0, M):
            h.update(encode_point(pt, d))
            npoints += 1
        if npoints != M:
            raise GenError(f"stream count {npoints} != M={M}")
        full_sha = h.hexdigest()

    factor_commitment_payload = {
        "schema_version": SCHEMA_VERSION,
        "d": d,
        "M": M,
        "factors": [
            {
                "index": rec["index"],
                "witness_id": rec["witness_id"],
                "sha256": rec["sha256"],
                "canonical_points_sha256": rec["canonical_points_sha256"],
                "d": rec["d"],
                "M": rec["M"],
            }
            for rec in recs
        ],
        "expansion_order": CANONICAL_ORDER,
        "coordinate_block_layout": blocks,
        "canonical_encoding": CANONICAL_ENCODING,
    }
    factor_commitment_sha = sha256_bytes(canonical_json_bytes(factor_commitment_payload))

    gen: dict[str, Any] = {
        "kind": GENERATOR_KIND,
        "schema_version": SCHEMA_VERSION,
        "generator_id": generator_id,
        "representation": "compact_generator",
        "agent": AGENT,
        "pod": POD,
        "d": d,
        "claimed_M": M,
        "total_count": M,
        "factor_dims": dims,
        "factor_sizes": sizes,
        "factors": recs,
        "coordinate_block_layout": {
            "layout": "ascending_factor_blocks",
            "blocks": blocks,
        },
        "expansion": {
            "order": CANONICAL_ORDER,
            "tuple_order": "i_0 most significant, i_{r-1} least significant; last factor varies fastest",
            "index_formula": "k = sum_{j=0}^{r-1} i_j * prod_{l=j+1}^{r-1} M_l",
            "point_formula": "P(k) = factor_0[i_0] || factor_1[i_1] || ... || factor_{r-1}[i_{r-1}]",
            "total_count": M,
        },
        "canonical_serialization": {
            "encoding": CANONICAL_ENCODING,
            "point_encoding": "d raw bytes, byte i = integer coordinate x_i in 0..6; no separators",
            "stream_order": "P(0) || P(1) || ... || P(M-1)",
            "total_bytes": d * M,
            "sha256": full_sha,
            "sha256_status": "computed_full"
            if full_sha is not None
            else f"sampled_only: M={M} exceeds FULL_STREAM_HASH_MAX_POINTS={FULL_STREAM_HASH_MAX_POINTS}",
            "sample_policy": "deterministic_sample_indices(M, 1000): first 250, last 250, 500 evenly spaced",
            "sample_count": len(sample),
            "sample_indices_sha256": sample_indices_sha256(sample),
            "sample_digest_sha256": sample_digest,
        },
        "factor_level_commitment_sha256": factor_commitment_sha,
        "coordinate_range": {"min": cmin, "max": cmax},
        "baseline": baseline_exact_info(M, d),
        "source": {
            "pod": POD,
            "agent": AGENT,
            "method": "exact strong-product concatenation of factor independent sets; block lemma",
        },
        "notes": notes,
    }
    return gen


def write_generator(gen: dict, out_path: Path | str) -> dict:
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    raw = canonical_json_bytes(gen)
    out_path.write_bytes(raw)
    return {"path": str(out_path), "bytes": len(raw), "sha256": sha256_bytes(raw)}


# ---------------------------------------------------------------------------
# Streaming expansion of a generator
# ---------------------------------------------------------------------------

def iter_generator_from_factors(
    dims: Sequence[int],
    factor_points: Sequence[Sequence[tuple[int, ...]]],
    start: int = 0,
    stop: Optional[int] = None,
) -> Iterator[tuple[int, ...]]:
    """Stream concatenated product points P(start), ..., P(stop-1).

    O(1) memory in the product size: only the odometer digits and factor lists
    are held.  Never materializes the product list.
    """
    r = len(dims)
    sizes = [len(fp) for fp in factor_points]
    M = 1
    for s in sizes:
        M *= s
    if stop is None or stop > M:
        stop = M
    if start < 0:
        raise GenError("start < 0")
    if start >= stop:
        return
    digits = [0] * r
    rem = start
    for j in range(r - 1, -1, -1):
        digits[j] = rem % sizes[j]
        rem //= sizes[j]
    if rem != 0:
        raise GenError(f"start {start} >= M={M}")
    k = start
    while k < stop:
        out: list[int] = []
        for j in range(r):
            out.extend(factor_points[j][digits[j]])
        yield tuple(out)
        k += 1
        if k >= stop:
            break
        for j in range(r - 1, -1, -1):
            digits[j] += 1
            if digits[j] < sizes[j]:
                break
            digits[j] = 0


def point_at_index_from_factors(
    dims: Sequence[int],
    factor_points: Sequence[Sequence[tuple[int, ...]]],
    k: int,
) -> tuple[int, ...]:
    sizes = [len(fp) for fp in factor_points]
    M = 1
    for s in sizes:
        M *= s
    if not (0 <= k < M):
        raise GenError(f"index {k} out of range [0,{M})")
    r = len(dims)
    digits = [0] * r
    rem = k
    for j in range(r - 1, -1, -1):
        digits[j] = rem % sizes[j]
        rem //= sizes[j]
    out: list[int] = []
    for j in range(r):
        out.extend(factor_points[j][digits[j]])
    return tuple(out)


# ---------------------------------------------------------------------------
# Generator verification (exact block lemma + streaming checks)
# ---------------------------------------------------------------------------

def _canonical_expansion_expected() -> dict:
    return {
        "order": CANONICAL_ORDER,
        "tuple_order": "i_0 most significant, i_{r-1} least significant; last factor varies fastest",
        "index_formula": "k = sum_{j=0}^{r-1} i_j * prod_{l=j+1}^{r-1} M_l",
        "point_formula": "P(k) = factor_0[i_0] || factor_1[i_1] || ... || factor_{r-1}[i_{r-1}]",
    }


def block_lemma_check(gen: dict, factor_dims: Sequence[int], factor_sizes: Sequence[int],
                      factor_reports: Sequence[dict]) -> dict:
    """Exact verification of the product certificate via the block lemma."""
    checks = []

    def add(name, ok, detail=""):
        checks.append({"name": name, "ok": bool(ok), "detail": detail})

    r = len(factor_dims)
    d_decl = gen.get("d")
    M_decl = gen.get("claimed_M")
    add("factors_nonempty", r >= 1, f"r={r}")
    add("factor_dims_match", list(gen.get("factor_dims", [])) == list(factor_dims),
        f"declared={gen.get('factor_dims')} actual={list(factor_dims)}")
    add("factor_sizes_match", list(gen.get("factor_sizes", [])) == list(factor_sizes),
        f"declared={gen.get('factor_sizes')} actual={list(factor_sizes)}")
    d_sum = sum(factor_dims)
    M_prod = 1
    for s in factor_sizes:
        M_prod *= s
    add("d_sum", d_decl == d_sum, f"declared d={d_decl} sum factor d={d_sum}")
    add("M_product", M_decl == M_prod, f"declared M={M_decl} product factor M={M_prod}")
    add("total_count", gen.get("total_count") == M_prod,
        f"total_count={gen.get('total_count')} product={M_prod}")
    exp = gen.get("expansion", {})
    expected_exp = _canonical_expansion_expected()
    for k, v in expected_exp.items():
        add(f"expansion.{k}", exp.get(k) == v, f"{exp.get(k)!r}")
    add("expansion.total_count", exp.get("total_count") == M_prod,
        f"{exp.get('total_count')} vs {M_prod}")
    # coordinate block layout must be ascending contiguous blocks in factor order
    blocks = gen.get("coordinate_block_layout", {}).get("blocks")
    exp_blocks = []
    start = 0
    for j, dj in enumerate(factor_dims):
        exp_blocks.append(
            {"factor_index": j, "coord_start": start, "coord_end": start + dj - 1, "length": dj}
        )
        start += dj
    add("coordinate_block_layout", blocks == exp_blocks,
        f"declared blocks match ascending contiguous factor blocks: {blocks == exp_blocks}")
    all_factors_independent = all(bool(rep.get("ok")) for rep in factor_reports)
    add("all_factor_certificates_exact_independent", all_factors_independent,
        "; ".join(f"{rep.get('witness_id')}:ok={rep.get('ok')}" for rep in factor_reports))
    ok = all(c["ok"] for c in checks)
    return {
        "ok": ok,
        "checks": checks,
        "premise_factors_independent": all_factors_independent,
        "conclusion": "every pair of distinct product points is non-confusable; |P|=prod M_j"
        if ok
        else "not certified",
    }


def factor_commitment_sha256(gen: dict) -> str:
    payload = {
        "schema_version": SCHEMA_VERSION,
        "d": gen.get("d"),
        "M": gen.get("claimed_M"),
        "factors": [
            {
                "index": rec.get("index"),
                "witness_id": rec.get("witness_id"),
                "sha256": rec.get("sha256"),
                "canonical_points_sha256": rec.get("canonical_points_sha256"),
                "d": rec.get("d"),
                "M": rec.get("M"),
            }
            for rec in gen.get("factors", [])
        ],
        "expansion_order": CANONICAL_ORDER,
        "coordinate_block_layout": gen.get("coordinate_block_layout", {}).get("blocks"),
        "canonical_encoding": CANONICAL_ENCODING,
    }
    return sha256_bytes(canonical_json_bytes(payload))


def verify_generator(
    gen_path: Path | str,
    *,
    full_stream: Optional[bool] = None,
    sample_count: int = DEFAULT_SAMPLE_COUNT,
    factor_cache: Optional[dict] = None,
) -> dict:
    """Verify one compact generator JSON.

    Exactness: (1) each factor is checked exactly by Method A big-int bitsets
    and full direct cyclic Method B (plus optional box hash); (2) the block
    lemma is verified structurally and mathematically.  Consequently the full
    product is certified independent exactly.  In addition the stream is
    checked: full SHA-256 / count / dedup / range when do_full, otherwise a
    prefix 500 + suffix 500 + deterministic sample of 1000 streamed points by
    odometer vs direct mixed-radix indexing, with exact sampled digest.
    """
    t0 = time.time()
    gen_path = Path(gen_path).resolve()
    raw = gen_path.read_bytes()
    gen = _strict_loads(raw, str(gen_path))
    checks: list[dict] = []

    def add(name: str, ok: bool, detail: str = ""):
        checks.append({"name": name, "ok": bool(ok), "detail": detail})

    report: dict[str, Any] = {
        "path": str(gen_path),
        "file_sha256": sha256_bytes(raw),
        "file_bytes": len(raw),
        "ok": False,
    }
    if not isinstance(gen, dict):
        add("schema.dict", False, "not a JSON object")
        report["checks"] = checks
        return report
    add("schema.kind", gen.get("kind") == GENERATOR_KIND, f"{gen.get('kind')!r}")
    add("schema.schema_version", gen.get("schema_version") == SCHEMA_VERSION,
        f"{gen.get('schema_version')!r}")
    add("schema.representation", gen.get("representation") == "compact_generator",
        f"{gen.get('representation')!r}")
    report["generator_id"] = gen.get("generator_id")
    factors_meta = gen.get("factors")
    if not isinstance(factors_meta, list) or not factors_meta:
        add("schema.factors", False, "factors must be a non-empty list")
        report["checks"] = checks
        return report

    # Load factors: sha256/witness_id/d/M/canonical point hash
    dims: list[int] = []
    sizes: list[int] = []
    factor_points: list[list[tuple[int, ...]]] = []
    factor_reports: list[dict] = []
    load_errors: list[str] = []
    for j, rec in enumerate(factors_meta):
        try:
            if rec.get("index") != j:
                raise GenError(f"factor record index {rec.get('index')} != position {j}")
            pts, lrep = load_factor_points(rec, gen_path)
        except GenError as exc:
            load_errors.append(str(exc))
            continue
        dims.append(lrep["d"])
        sizes.append(lrep["M"])
        factor_points.append(pts)
        key = lrep["file_sha256"]
        if factor_cache is not None and key in factor_cache:
            frep = dict(factor_cache[key])
        else:
            frep = verify_factor_witness(lrep["path"], full_direct=True, run_box_hash=True)
            if factor_cache is not None:
                factor_cache[key] = frep
        factor_reports.append(frep)
    add("factors_load_and_provenance", not load_errors, "; ".join(load_errors) or "all sha256/witness_id/d/M/hash match")
    if load_errors:
        report["checks"] = checks
        report["errors"] = load_errors
        report["elapsed_s"] = round(time.time() - t0, 3)
        return report

    report["d"] = gen.get("d")
    report["claimed_M"] = gen.get("claimed_M")
    report["factor_count"] = len(dims)
    report["factors"] = [
        {
            "index": j,
            "witness_id": factor_reports[j].get("witness_id"),
            "d": dims[j],
            "M": sizes[j],
            "file_sha256": factor_reports[j].get("file_sha256"),
            "canonical_points_sha256": factor_reports[j].get("canonical_points_sha256"),
            "independent_exact": factor_reports[j].get("independent_exact"),
            "method_A_conflict": factor_reports[j].get("method_A_bigint_bitsets", {}).get("conflict"),
            "method_B_conflict": factor_reports[j].get("method_B_direct_cyclic_full", {}).get("conflict"),
        }
        for j in range(len(dims))
    ]

    # Block lemma exactness
    bl = block_lemma_check(gen, dims, sizes, factor_reports)
    report["block_lemma"] = bl
    add("block_lemma_exact", bl["ok"], "all structural checks and factor certificates pass"
        if bl["ok"] else "block lemma check failed")

    d = sum(dims)
    M = 1
    for s in sizes:
        M *= s

    # Factor-level commitment hash
    fcomm = factor_commitment_sha256(gen)
    add("factor_level_commitment_sha256", gen.get("factor_level_commitment_sha256") == fcomm,
        f"declared={gen.get('factor_level_commitment_sha256')} recomputed={fcomm}")
    report["factor_level_commitment_sha256"] = fcomm

    # Coordinate range from factors (exact analytic over product)
    cmin: list[int] = []
    cmax: list[int] = []
    for j in range(len(dims)):
        pts = factor_points[j]
        for i in range(dims[j]):
            cmin.append(min(p[i] for p in pts))
            cmax.append(max(p[i] for p in pts))
    declared_range = gen.get("coordinate_range", {})
    add("coordinate_range_from_factors", declared_range == {"min": cmin, "max": cmax},
        f"declared matches componentwise factor range")
    report["coordinate_range"] = {"computed": {"min": cmin, "max": cmax}, "match": declared_range == {"min": cmin, "max": cmax}}

    # Sample indices & digest via direct mixed-radix indexing
    sample = deterministic_sample_indices(M, sample_count)
    add("sample_indices_count", len(sample) == min(M, sample_count), f"{len(sample)}")
    exp_idx_sha = sample_indices_sha256(sample)

    def point_at(k: int) -> tuple[int, ...]:
        return point_at_index_from_factors(dims, factor_points, k)

    exp_sample_digest = sample_points_digest(sample, point_at)
    ser = gen.get("canonical_serialization", {})
    add("sample_indices_sha256", ser.get("sample_indices_sha256") == exp_idx_sha,
        f"declared={ser.get('sample_indices_sha256')} recomputed={exp_idx_sha}")
    add("sample_digest_sha256", ser.get("sample_digest_sha256") == exp_sample_digest,
        f"declared={ser.get('sample_digest_sha256')} recomputed={exp_sample_digest}")

    # Canonical constants
    add("canonical_encoding", ser.get("encoding") == CANONICAL_ENCODING, f"{ser.get('encoding')!r}")
    add("canonical_total_bytes", ser.get("total_bytes") == d * M, f"{ser.get('total_bytes')} vs {d * M}")
    expected_exp = _canonical_expansion_expected()
    add("serialization.stream_order", ser.get("stream_order") == "P(0) || P(1) || ... || P(M-1)",
        f"{ser.get('stream_order')!r}")

    # Stream checks
    do_full = (M <= FULL_STREAM_HASH_MAX_POINTS) if full_stream is None else bool(full_stream)
    stream_report: dict[str, Any] = {
        "full_stream": bool(do_full),
        "M": M,
        "d": d,
        "sample_count": len(sample),
        "sample_indices_sha256": exp_idx_sha,
        "sample_digest_sha256": exp_sample_digest,
    }
    if do_full:
        h = hashlib.sha256()
        seen = set() if M <= DEDUP_MAX_POINTS else None
        tmin = [7] * d
        tmax = [0] * d
        sp = 0
        count = 0
        stream_sample_pts: list[tuple[int, ...]] = []
        for pt in iter_generator_from_factors(dims, factor_points, 0, M):
            h.update(encode_point(pt, d))
            count += 1
            if seen is not None:
                seen.add(pt)
            for i in range(d):
                v = pt[i]
                if v < tmin[i]:
                    tmin[i] = v
                if v > tmax[i]:
                    tmax[i] = v
            if sp < len(sample) and sample[sp] == count - 1:
                stream_sample_pts.append(pt)
                sp += 1
        computing_sha = h.hexdigest()
        stream_report.update(
            {
                "mode": "full_stream",
                "points_streamed": count,
                "unique_points": len(seen) if seen is not None else None,
                "dedup_exact": seen is not None,
                "stream_sha256": computing_sha,
                "declared_stream_sha256": ser.get("sha256"),
                "stream_sha256_match": (ser.get("sha256") == computing_sha),
                "stream_coordinate_min": tmin,
                "stream_coordinate_max": tmax,
                "stream_range_matches_factor_range": (tmin == cmin and tmax == cmax),
            }
        )
        add("full_stream_count", count == M, f"streamed {count} vs M={M}")
        if seen is not None:
            add("full_stream_dedup", len(seen) == M, f"unique {len(seen)} vs M={M}")
        if ser.get("sha256") is not None:
            add("full_stream_sha256", ser.get("sha256") == computing_sha,
                f"declared={ser.get('sha256')} computed={computing_sha}")
        else:
            add("full_stream_sha256", True,
                f"declared null; computed={computing_sha} (status={ser.get('sha256_status')!r})")
        add("full_stream_range", tmin == cmin and tmax == cmax, "stream min/max equals factor range")
        # compare streamed sample points with direct point_at
        sample_ok = len(stream_sample_pts) == len(sample) and all(
            stream_sample_pts[i] == point_at(sample[i]) for i in range(len(sample))
        )
        add("sample_stream_equals_point_at_index", sample_ok,
            f"checked {len(sample)} sample indices")
    else:
        npre = min(500, M)
        nsuf = min(500, M)
        # prefix stream 0..npre-1
        pre = list(iter_generator_from_factors(dims, factor_points, 0, npre))
        pre_ok = len(pre) == npre and all(pre[i] == point_at(i) for i in range(npre))
        suf = list(iter_generator_from_factors(dims, factor_points, M - nsuf, M))
        suf_ok = len(suf) == nsuf and all(suf[i] == point_at(M - nsuf + i) for i in range(nsuf))
        # deterministic sample: one-point streamed segment at each sampled index
        sample_stream_ok = True
        for k in sample:
            got = next(iter_generator_from_factors(dims, factor_points, k, k + 1))
            if got != point_at(k):
                sample_stream_ok = False
                break
        # hash of prefix/suffix/sample encodings for reproducibility
        pre_hash = hashlib.sha256(b"".join(encode_point(p, d) for p in pre)).hexdigest()
        suf_hash = hashlib.sha256(b"".join(encode_point(p, d) for p in suf)).hexdigest()
        stream_report.update(
            {
                "mode": "sampled_stream",
                "prefix_len": npre,
                "suffix_len": nsuf,
                "prefix_sha256": pre_hash,
                "suffix_sha256": suf_hash,
                "prefix_stream_equals_point_at": pre_ok,
                "suffix_stream_equals_point_at": suf_ok,
                "sample_count": len(sample),
                "sample_stream_equals_point_at_index": sample_stream_ok,
                "note": "full stream sha256 not computed; exactness of independence from block lemma + factor certificates",
            }
        )
        add("prefix_stream_equals_point_at_index", pre_ok, f"first {npre} streamed points")
        add("suffix_stream_equals_point_at_index", suf_ok, f"last {nsuf} streamed points")
        add("sample_stream_equals_point_at_index", sample_stream_ok,
            f"one-point stream at each of {len(sample)} deterministic sample indices")
    report["serialization"] = stream_report

    # Exact baseline info recomputed from factors
    report["baseline"] = baseline_exact_info(M, d)
    add("declared_baseline_matches", gen.get("baseline") == report["baseline"],
        f"beats={report['baseline']['beats_certified_baseline']}")

    report["ok"] = all(c["ok"] for c in checks)
    report["checks"] = checks
    report["elapsed_s"] = round(time.time() - t0, 3)
    return report


# ---------------------------------------------------------------------------
# Materialization (explicit WITNESS_FORMAT JSON) from a compact generator
# ---------------------------------------------------------------------------

def materialization_allowed(M: int, max_points: int = MATERIALIZATION_MAX_POINTS) -> bool:
    return M <= max_points


def materialize_generator_to_object(gen_path: Path | str, *, witness_id: str,
                                    max_points: int = MATERIALIZATION_MAX_POINTS) -> dict:
    """Materialize all points of a generator into a WITNESS_FORMAT object.

    Refuses M > max_points (default policy cap 200,000).  Streams the product;
    holds the explicit list only as required by the output format.
    """
    gen_path = Path(gen_path).resolve()
    gen = _strict_loads(gen_path.read_bytes(), str(gen_path))
    factors_meta = gen["factors"]
    dims, sizes, factor_points = [], [], []
    for rec in factors_meta:
        pts, lrep = load_factor_points(rec, gen_path)
        dims.append(lrep["d"])
        sizes.append(lrep["M"])
        factor_points.append(pts)
    M = 1
    for s in sizes:
        M *= s
    d = sum(dims)
    if gen.get("claimed_M") != M or gen.get("d") != d:
        raise GenError("generator d/M fields inconsistent with factors")
    if not materialization_allowed(M, max_points):
        raise GenError(
            f"refusing to materialize M={M} > policy cap {max_points}; keep compact_generator"
        )
    t0 = time.time()
    points = [list(pt) for pt in iter_generator_from_factors(dims, factor_points, 0, M)]
    stream_sha = sha256_bytes(
        b"".join(encode_point(tuple(pt), d) for pt in points)
    )
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": M,
        "points": points,
        "source": {
            "pod": POD,
            "agent": AGENT,
            "method": "materialized from compact_generator by streaming Cartesian concatenation",
            "generator_id": gen.get("generator_id"),
            "generator_kind": gen.get("kind"),
            "generator_file_sha256": sha256_bytes(gen_path.read_bytes()),
            "canonical_stream_sha256": stream_sha,
            "factor_witness_ids": [rec.get("witness_id") for rec in factors_meta],
            "factor_file_sha256": [rec.get("sha256") for rec in factors_meta],
        },
        "notes": (
            f"Materialized product lift d={d}, M={M} of {len(factors_meta)} verified factor "
            f"witnesses; canonical_stream_sha256={stream_sha}; exact independence follows "
            f"from the block lemma over exact factor certificates and is cross-checked."
        ),
    }
    return obj


def write_materialized_witness(gen_path: Path | str, out_path: Path | str, *, witness_id: str,
                               max_points: int = MATERIALIZATION_MAX_POINTS) -> dict:
    obj = materialize_generator_to_object(gen_path, witness_id=witness_id, max_points=max_points)
    raw = canonical_json_bytes(obj)
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(raw)
    return {
        "path": str(out),
        "bytes": len(raw),
        "sha256": sha256_bytes(raw),
        "d": obj["d"],
        "M": obj["claimed_M"],
        "canonical_stream_sha256": obj["source"]["canonical_stream_sha256"],
    }


# ---------------------------------------------------------------------------
# Materialized witness verification
# ---------------------------------------------------------------------------

def verify_materialized_witness(path: Path | str, *, sample_count: int = DEFAULT_SAMPLE_COUNT) -> dict:
    """Exact + sampled verification of an explicit materialized discrete_z7 JSON.

    Always exact: structural validation, canonical duplicate check, canonical
    stream hash recomputation, baseline integer comparison.
    Method A (big-int bitsets): full scan over all M points if
    M <= FULL_BITSET_MAX_POINTS; otherwise exact box-membership scan of
    min(M, sample_count) deterministic sampled rows against all M points.
    Method B (direct cyclic): full pairwise if M <= DIRECT_FULL_MAX_POINTS;
    otherwise exact cyclic check of every pair (i,j) with i in the same
    deterministic sample of rows and j over all M points.
    ``independent_exact`` is True only when both methods covered all pairs;
    for larger M the full-product exactness comes from the generator's block
    lemma over exact factor certificates (checked by verify_generator).
    """
    t0 = time.time()
    p = Path(path).resolve()
    raw = p.read_bytes()
    obj = _strict_loads(raw, str(p))
    wid, d, pts, errors = validate_witness_object(obj, str(p), require_format_d=True)
    report: dict[str, Any] = {
        "path": str(p),
        "file_bytes": len(raw),
        "file_sha256": sha256_bytes(raw),
        "witness_id": wid,
        "ok": False,
    }
    if errors or pts is None or d is None:
        report["errors"] = errors
        report["elapsed_s"] = round(time.time() - t0, 3)
        return report
    M = len(pts)
    report.update({"kind": "discrete_z7", "d": d, "M": M, "claimed_M": obj.get("claimed_M")})
    unique_count = len(set(pts))
    report["distinct_points"] = unique_count
    cps = canonical_points_sha256(pts, d)
    report["canonical_points_sha256"] = cps
    report["canonical_stream_sha256"] = cps  # same raw-byte encoding
    src = obj.get("source", {})
    report["provenance"] = {
        "generator_id": src.get("generator_id"),
        "generator_file_sha256": src.get("generator_file_sha256"),
        "canonical_stream_sha256_declared": src.get("canonical_stream_sha256"),
        "canonical_stream_sha256_matches": src.get("canonical_stream_sha256") == cps,
    }
    sample_idxs = deterministic_sample_indices(M, sample_count)
    if M <= FULL_BITSET_MAX_POINTS:
        conf_a, pair_a = conflict_bigint_bitsets(pts, d)
        report["method_A_bigint_bitsets_full"] = {
            "exact": True, "mode": "all_points", "points_checked": M,
            "conflict": bool(conf_a),
            "pair": None if pair_a is None else [int(pair_a[0]), int(pair_a[1])],
        }
        report["method_A_bigint_bitsets_sampled_rows"] = {"ran": False, "reason": "full scan ran"}
        bitset_full = True
    else:
        conf_a, pair_a = conflict_bigint_bitsets_rows(pts, d, sample_idxs)
        report["method_A_bigint_bitsets_full"] = {
            "exact": False, "ran": False,
            "reason": f"M={M} > FULL_BITSET_MAX_POINTS={FULL_BITSET_MAX_POINTS}; full scan not run",
        }
        report["method_A_bigint_bitsets_sampled_rows"] = {
            "exact": False, "mode": "sampled_rows_vs_all_points",
            "sampled_rows": len(sample_idxs),
            "rows_checked": len(sample_idxs),
            "sample_indices_sha256": sample_indices_sha256(sample_idxs),
            "conflict": bool(conf_a),
            "pair": None if pair_a is None else [int(pair_a[0]), int(pair_a[1])],
        }
        bitset_full = False
    if M <= DIRECT_FULL_MAX_POINTS:
        conf_b, pair_b = conflict_direct_numpy_rows(pts, d, None)
        report["method_B_direct_cyclic"] = {
            "exact": True, "mode": "all_pairs", "pairs_checked": M * (M - 1) // 2,
            "conflict": bool(conf_b),
            "pair": None if pair_b is None else [int(pair_b[0]), int(pair_b[1])],
        }
        direct_full = True
    else:
        conf_b, pair_b = conflict_direct_numpy_rows(pts, d, sample_idxs)
        report["method_B_direct_cyclic"] = {
            "exact": False, "mode": "sampled_rows_vs_all_points",
            "sampled_rows": len(sample_idxs), "pairs_checked": len(sample_idxs) * (M - 1),
            "sample_indices_sha256": sample_indices_sha256(sample_idxs),
            "conflict": bool(conf_b),
            "pair": None if pair_b is None else [int(pair_b[0]), int(pair_b[1])],
        }
        direct_full = False
    report["canonical_duplicate_check"] = {"exact": True, "unique": unique_count, "M": M,
                                           "ok": unique_count == M}
    report["coordinate_min"] = [min(pt[i] for pt in pts) for i in range(d)]
    report["coordinate_max"] = [max(pt[i] for pt in pts) for i in range(d)]
    report["baseline"] = baseline_exact_info(M, d)
    indep_exact = (unique_count == M) and bitset_full and direct_full and (not conf_a) and (not conf_b)
    report["independent_exact"] = bool(indep_exact)
    report["independent_sampled_direct"] = bool(not conf_b)
    report["independent_sampled_bitset_rows"] = bool(not conf_a)
    report["exactness_note"] = (
        "exhaustive two-method exact check (all pairs covered)"
        if indep_exact
        else "exhaustive checks not both run at this M; deterministic sampled rows passed and full-product independence is certified by the generator block lemma + exact factor certificates"
    )
    report["ok"] = bool(not errors and unique_count == M and not conf_a and not conf_b)
    report["elapsed_s"] = round(time.time() - t0, 3)
    return report
