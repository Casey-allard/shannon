#!/usr/bin/env python3
"""d6gw.py -- canonical d=6 witness registry / hasher / exact verifier / merger.

Round-2 Pod 3 support tooling (agent lq-p3-w18, tree tree-cf3b9aaf4be9b9c1,
tasks lq-pod3,lq-reallocate, shared task task-31).

What it does
------------
* Streaming canonical point hashes for discrete_z7 witnesses:
    - canonical_stream_sha256: SHA-256 of raw point bytes in file order
      (one raw byte per coordinate, coordinate value in 0..6);
    - canonical_sorted_set_sha256: order-invariant SHA-256 of the sorted set
      of raw point bytes (identity for dedup / registry keys).
  Both are computed point-by-point without building a concatenated byte string.
* Exact two-method independence verification for d=6:
    (A) center bitset / box method: universe = all 7^6 = 117,649 vertices as a
        big-int bitset S of centers; for every center x build its closed cyclic
        3^6 box N[x] as a bitset by intersecting the six coordinate-value
        bitsets; require N[x] & S == {x}.  This is literally N[x] ∩ S = {x}.
    (B) direct cyclic pairwise check: every pair of points, pure Python exact
        integer cyclic Chebyshev distance min(|dx|, 7-|dx|) <= 1 in all
        coordinates means conflict; O(M^2) but M~1120 is fast.
    (C) optional index-bitset cross-check (coordinate-value bitsets over the
        M point indices, as in Round-1 genlib Method A).
* Shared campaign verifier runner: checks/verify_lower_and_quantum.py --witness
  per candidate (one subprocess per file so duplicate witness_id copies in
  different directories cannot poison each other's global-uniqueness check).
* Dedup / merge: groups point sets by canonical_sorted_set_sha256; computes
  pairwise overlaps and unions; every union is checked exactly with the center
  bitset method (and direct cyclic when valid/new); valid new union sets are
  materialized as explicit WITNESS_FORMAT JSON under merged_candidates/.
* Registry and best_candidate_report.json.  Never claims global optimality.
* d=6 materialization policy: max possible M = 7^6 = 117,649 <= 200,000, so
  every d=6 witness is always materialized explicitly; a compact generator is
  never relevant for d=6.

Run from anywhere with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/d6gw.py all
"""

from __future__ import annotations

import argparse
import functools
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Optional, Sequence

SCRIPT_DIR = Path(__file__).resolve().parent
AGENT_DIR = SCRIPT_DIR.parent
AGENTS_DIR = AGENT_DIR.parent                 # .../pod3_d6_support/agents
POD3_DIR = AGENTS_DIR.parent                  # .../pod3_d6_support
ROUND2_DIR = POD3_DIR.parent                  # .../round2
CAMPAIGN_DIR = ROUND2_DIR.parents[1]          # .../campaign
BASE_DIR = POD3_DIR / "common" / "base"
VERIFIER = CAMPAIGN_DIR / "checks" / "verify_lower_and_quantum.py"
MERGED_DIR = AGENT_DIR / "merged_candidates"

AGENT = "lq-p3-w18"
POD = "pod3_d6_support"
TIMELINE_TREE = "tree-cf3b9aaf4be9b9c1"
TASKS = "lq-pod3,lq-reallocate"
SHARED_TASK = "task-31"

D6 = 6
AMBIENT_VERTICES = 7 ** D6                  # 117,649
MAX_POSSIBLE_M = AMBIENT_VERTICES           # any independent set <= universe size
MATERIALIZATION_CAP = 200_000
BASELINE_NUM = 32588407547461085
BASELINE_DEN_EXP = 16
BASELINE_DECIMAL = "3.2588407547461085"
D6_THRESHOLD = 1198                         # M >= 1198 beats certified baseline
BASE_RECORD_M = 1120                        # Round-1/2 intermediate record
CANONICAL_ENCODING = "raw_bytes_one_byte_per_coordinate"
MERGED_WITNESS_PREFIX = "lq-p3-w18-merged"


# ---------------------------------------------------------------------------
# Hashing / encoding
# ---------------------------------------------------------------------------

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def encode_point(point: Sequence[int]) -> bytes:
    return bytes(point)


def canonical_hashes(points: Sequence[tuple[int, ...]], d: int = D6) -> dict:
    """Streaming canonical hashes (no concatenated byte-string allocation).

    stream: file order raw bytes; sorted_set: sorted unique raw bytes.
    """
    h_stream = hashlib.sha256()
    for pt in points:
        h_stream.update(encode_point(pt))
    h_sorted = hashlib.sha256()
    uniq = sorted(set(points))
    for pt in uniq:
        h_sorted.update(encode_point(pt))
    return {
        "encoding": CANONICAL_ENCODING,
        "d": d,
        "M": len(points),
        "distinct_points": len(uniq),
        "canonical_stream_sha256": h_stream.hexdigest(),
        "canonical_sorted_set_sha256": h_sorted.hexdigest(),
        "stream_bytes": len(points) * d,
        "sorted_set_bytes": len(uniq) * d,
    }


# ---------------------------------------------------------------------------
# Witness loading / structural validation
# ---------------------------------------------------------------------------

def load_witness_file(path: Path) -> dict:
    """Load a JSON file; validate discrete_z7 structural format.

    Returns a dict with parse flags, raw metadata and ``points`` if the point
    list could be parsed as integer tuples of length d.
    Never raises for malformed candidate files (records errors instead).
    """
    path = Path(path)
    rec: dict[str, Any] = {
        "path": str(path),
        "file_bytes": None,
        "file_sha256": None,
        "parse_ok": False,
        "is_discrete_z7": False,
        "d": None,
        "claimed_M": None,
        "witness_id": None,
        "source": None,
        "notes": None,
        "points": None,
        "errors": [],
        "kind": None,
    }
    try:
        raw = path.read_bytes()
    except OSError as exc:
        rec["errors"].append(f"read error: {exc}")
        return rec
    rec["file_bytes"] = len(raw)
    rec["file_sha256"] = hashlib.sha256(raw).hexdigest()
    try:
        obj = json.loads(raw.decode("utf-8"))
    except Exception as exc:  # noqa: BLE001
        rec["errors"].append(f"JSON parse error: {exc}")
        return rec
    rec["parse_ok"] = True
    if not isinstance(obj, dict):
        rec["errors"].append("top-level JSON is not a dict")
        return rec
    rec["kind"] = obj.get("kind")
    rec["witness_id"] = obj.get("witness_id")
    rec["source"] = obj.get("source") if isinstance(obj.get("source"), dict) else None
    rec["notes"] = obj.get("notes") if isinstance(obj.get("notes"), str) else None
    if obj.get("kind") != "discrete_z7":
        return rec
    rec["is_discrete_z7"] = True
    d = obj.get("d")
    claimed = obj.get("claimed_M")
    if type(d) is not int or d < 1:
        rec["errors"].append(f"d must be positive integer, got {d!r}")
    else:
        rec["d"] = d
    if type(claimed) is not int or claimed < 1:
        rec["errors"].append(f"claimed_M must be positive integer, got {claimed!r}")
    else:
        rec["claimed_M"] = claimed
    wid = obj.get("witness_id")
    if not isinstance(wid, str) or not wid:
        rec["errors"].append("witness_id must be a non-empty string")
    src = obj.get("source")
    if not (
        isinstance(src, dict)
        and isinstance(src.get("pod"), str)
        and src["pod"]
        and isinstance(src.get("agent"), str)
        and src["agent"]
    ):
        rec["errors"].append("source.pod and source.agent must be non-empty strings")
    points_raw = obj.get("points")
    if not isinstance(points_raw, list):
        rec["errors"].append("points must be a list")
        return rec
    if rec["d"] is not None and rec["claimed_M"] is not None:
        if rec["claimed_M"] != len(points_raw):
            rec["errors"].append(
                f"claimed_M={rec['claimed_M']} != len(points)={len(points_raw)}"
            )
    if rec["d"] is None:
        return rec
    d = rec["d"]
    pts: list[tuple[int, ...]] = []
    pts_ok = True
    for idx, p in enumerate(points_raw):
        if not isinstance(p, (list, tuple)) or len(p) != d:
            rec["errors"].append(f"point {idx}: wrong shape (expected list length {d})")
            pts_ok = False
            break
        q = []
        for c in p:
            if type(c) is not int or not (0 <= c <= 6):
                rec["errors"].append(f"point {idx}: coordinate {c!r} not int in [0,6]")
                pts_ok = False
                break
            q.append(c)
        if not pts_ok:
            break
        pts.append(tuple(q))
    if pts_ok:
        rec["points"] = pts
    return rec


# ---------------------------------------------------------------------------
# Exact verification methods for d=6
# ---------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def _coord_value_masks(d: int = D6):
    """Spatial bitsets: coord_masks[i][v] has bit idx set iff coord i of idx is v.

    Index convention: idx = sum_{i=0}^{d-1} x_i * 7^i.
    """
    n = 7 ** d
    nbytes = (n + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    digits = [0] * d
    for idx in range(n):
        bi = idx >> 3
        bit = 1 << (idx & 7)
        for i in range(d):
            bufs[i][digits[i]][bi] |= bit
        # increment base-7 odometer (little-endian digits)
        i = 0
        while i < d:
            digits[i] += 1
            if digits[i] < 7:
                break
            digits[i] = 0
            i += 1
    masks = tuple(
        tuple(int.from_bytes(row[v], "little") for v in range(7)) for row in bufs
    )
    return masks


def _point_index(pt: Sequence[int], d: int = D6) -> int:
    idx = 0
    mul = 1
    for c in pt:
        idx += c * mul
        mul *= 7
    return idx


def _index_to_point(idx: int, d: int = D6) -> tuple[int, ...]:
    out = []
    for _ in range(d):
        out.append(idx % 7)
        idx //= 7
    return tuple(out)


def verify_center_bitset_box(points: Sequence[tuple[int, ...]], d: int = D6) -> dict:
    """Method (A): exact center bitset / closed-box check N[x] ∩ S == {x}."""
    t0 = time.time()
    M = len(points)
    out: dict[str, Any] = {
        "method": "center_bitset_box",
        "description": "universe 7^d bitset S; for every center x, N[x] = intersection over coords of union of coord-value masks for {x_i-1,x_i,x_i+1}; require N[x]&S == {x}",
        "exact": True,
        "d": d,
        "M": M,
        "universe_bits": 7 ** d,
        "box_size": 3 ** d,
        "conflict": False,
        "pair_indices": None,
        "pair_points": None,
        "duplicate_pair_indices": None,
        "elapsed_s": None,
    }
    if d != D6:
        out["exact"] = False
        out["error"] = f"this checker is for d=6 only (got d={d})"
        out["elapsed_s"] = round(time.time() - t0, 4)
        return out
    if M <= 1:
        out["centers_checked"] = M
        out["ok"] = True
        out["elapsed_s"] = round(time.time() - t0, 4)
        return out
    # duplicate points: N[x] ∩ S would be one bit but two list entries collide
    first_pos: dict[tuple[int, ...], int] = {}
    for j, pt in enumerate(points):
        if pt in first_pos:
            out["conflict"] = True
            out["duplicate_pair_indices"] = [first_pos[pt], j]
            out["pair_indices"] = [first_pos[pt], j]
            out["pair_points"] = [list(pt), list(pt)]
            out["reason"] = "duplicate point"
            out["ok"] = False
            out["centers_checked"] = 0
            out["elapsed_s"] = round(time.time() - t0, 4)
            return out
        first_pos[pt] = j
    n = 7 ** d
    nbytes = (n + 7) // 8
    centers = bytearray(nbytes)
    idx_list = []
    for pt in points:
        idx = _point_index(pt, d)
        idx_list.append(idx)
        centers[idx >> 3] |= 1 << (idx & 7)
    S = int.from_bytes(centers, "little")
    masks = _coord_value_masks(d)
    pos_of = {idx: j for j, idx in enumerate(idx_list)}
    checked = 0
    for j, pt in enumerate(points):
        box = None
        for i in range(d):
            v = pt[i]
            near = masks[i][(v - 1) % 7] | masks[i][v] | masks[i][(v + 1) % 7]
            box = near if box is None else (box & near)
        hit = box & S
        own = 1 << idx_list[j]
        checked += 1
        if hit != own:
            others = hit ^ own
            out["conflict"] = True
            out["pair_indices"] = [j, None]
            out["pair_points"] = [list(pt), None]
            out["hit_count"] = int(hit.bit_count())
            if others:
                low = others & -others
                oi = low.bit_length() - 1
                other_pos = pos_of.get(oi)
                other_pt = _index_to_point(oi, d)
                out["pair_indices"] = [j, other_pos]
                out["pair_points"] = [list(pt), list(other_pt)]
            break
    out["centers_checked"] = checked
    out["ok"] = not out["conflict"]
    out["elapsed_s"] = round(time.time() - t0, 4)
    return out


def verify_direct_cyclic_pairwise(points: Sequence[tuple[int, ...]], d: int = D6) -> dict:
    """Method (B): exact direct cyclic pairwise Chebyshev check (pure Python)."""
    t0 = time.time()
    M = len(points)
    out: dict[str, Any] = {
        "method": "direct_cyclic_pairwise",
        "description": "all pairs: conflict iff every coordinate has cyclic distance min(|dx|,7-|dx|) <= 1",
        "exact": True,
        "d": d,
        "M": M,
        "pairs_checked": M * (M - 1) // 2,
        "conflict": False,
        "pair_indices": None,
        "pair_points": None,
        "elapsed_s": None,
    }
    if M <= 1:
        out["ok"] = True
        out["elapsed_s"] = round(time.time() - t0, 4)
        return out
    for i in range(M - 1):
        a = points[i]
        for j in range(i + 1, M):
            b = points[j]
            near = True
            for k in range(d):
                dx = a[k] - b[k]
                if dx < 0:
                    dx = -dx
                if dx > 1 and dx < 6:  # cyclic distance >= 2
                    near = False
                    break
            if near:
                out["conflict"] = True
                out["pair_indices"] = [i, j]
                out["pair_points"] = [list(a), list(b)]
                out["ok"] = False
                out["elapsed_s"] = round(time.time() - t0, 4)
                return out
    out["ok"] = True
    out["elapsed_s"] = round(time.time() - t0, 4)
    return out


def verify_index_bitsets(points: Sequence[tuple[int, ...]], d: int = D6) -> dict:
    """Method (C): exact coordinate-value big-int bitsets over the M indices."""
    t0 = time.time()
    M = len(points)
    out: dict[str, Any] = {
        "method": "index_bitsets",
        "description": "big-int coordinate-value bitsets over point indices; candidate neighbors = intersection over coords of union for {v-1,v,v+1}; require singleton self",
        "exact": True,
        "d": d,
        "M": M,
        "conflict": False,
        "pair_indices": None,
        "pair_points": None,
        "elapsed_s": None,
    }
    if M <= 1:
        out["ok"] = True
        out["elapsed_s"] = round(time.time() - t0, 4)
        return out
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
            if (cand & (cand - 1)) == 0:
                break
        if cand & (cand - 1):
            others = cand ^ (1 << j)
            low = others & -others
            k = low.bit_length() - 1
            out["conflict"] = True
            out["pair_indices"] = [j, k]
            out["pair_points"] = [list(points[j]), list(points[k])]
            out["ok"] = False
            out["elapsed_s"] = round(time.time() - t0, 4)
            return out
    out["ok"] = True
    out["elapsed_s"] = round(time.time() - t0, 4)
    return out


def baseline_info(M: int, d: int = D6) -> dict:
    T = (BASELINE_NUM ** d) // (10 ** (BASELINE_DEN_EXP * d)) + 1
    ten = 10 ** (BASELINE_DEN_EXP * d)
    rhs = BASELINE_NUM ** d
    lhs = M * ten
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
        "threshold_shortfall_or_surplus": int(M - T),
        "is_new_intermediate_record_over_1120": bool(M > BASE_RECORD_M),
    }


def d6_policy() -> dict:
    return {
        "d": D6,
        "ambient_vertices": AMBIENT_VERTICES,
        "max_possible_M": MAX_POSSIBLE_M,
        "materialization_cap_points": MATERIALIZATION_CAP,
        "materialize_explicitly_always": bool(MAX_POSSIBLE_M <= MATERIALIZATION_CAP),
        "compact_generator_required": False,
        "reason": (
            f"Any d=6 independent set has M <= 7^6 = {AMBIENT_VERTICES} = {AMBIENT_VERTICES:,} "
            f"<= materialization cap {MATERIALIZATION_CAP:,}; explicit WITNESS_FORMAT JSON "
            "always suffices, so the >200k compact_generator branch is never relevant for d=6."
        ),
    }


# ---------------------------------------------------------------------------
# Shared campaign verifier runner
# ---------------------------------------------------------------------------

def run_shared_verifier_one(witness_path: Path) -> dict:
    """Run checks/verify_lower_and_quantum.py --witness PATH, capture result."""
    witness_path = Path(witness_path).resolve()
    res: dict[str, Any] = {
        "path": str(witness_path),
        "verifier": str(VERIFIER),
        "ran": False,
        "exit_code": None,
        "ok": False,
        "accepted": False,
        "status": None,
        "error": None,
        "result": None,
    }
    if not VERIFIER.is_file():
        res["error"] = f"shared verifier not found: {VERIFIER}"
        return res
    with tempfile.TemporaryDirectory(prefix="lq-p3-w18-d6-sv-", dir="/tmp") as td:
        out_path = Path(td) / "report.json"
        cmd = [
            sys.executable, "-B", "-W", "error", str(VERIFIER),
            "--witness", str(witness_path), "--json-out", str(out_path),
        ]
        env = os.environ.copy()
        env["CUDA_VISIBLE_DEVICES"] = ""
        try:
            proc = subprocess.run(
                cmd, capture_output=True, text=True, env=env, cwd=str(CAMPAIGN_DIR)
            )
            res["ran"] = True
            res["exit_code"] = int(proc.returncode)
            res["stdout_tail"] = proc.stdout[-1000:] if proc.stdout else ""
            res["stderr_tail"] = proc.stderr[-1000:] if proc.stderr else ""
            if out_path.is_file():
                report = json.loads(out_path.read_text(encoding="utf-8"))
                results = report.get("results", [])
                if results:
                    r0 = results[0]
                    res["result"] = r0
                    res["ok"] = bool(r0.get("ok"))
                    res["accepted"] = bool(r0.get("accepted"))
                    res["status"] = r0.get("status")
                    failed = [c for c in r0.get("checks", []) if not c.get("ok")]
                    res["failed_checks"] = failed
                    res["details_baseline"] = r0.get("details", {}).get("baseline")
                    res["details_bigint_bits"] = r0.get("details", {}).get("bigint_bits")
                else:
                    res["error"] = "shared verifier report had no results"
            else:
                res["error"] = "shared verifier did not write json report"
        except Exception as exc:  # noqa: BLE001
            res["error"] = f"subprocess error: {exc}"
    return res


# ---------------------------------------------------------------------------
# Candidate inspection / full verification
# ---------------------------------------------------------------------------

def rev_rel(path: Path) -> str:
    try:
        return str(Path(path).resolve().relative_to(CAMPAIGN_DIR))
    except Exception:  # noqa: BLE001
        return str(path)


def inspect_witness(path: Path, *, role: str, run_shared: bool = True,
                    base_points: Optional[set] = None) -> dict:
    """Load + hash + exact two-method verify (+ optional shared verifier)."""
    path = Path(path).resolve()
    rec = load_witness_file(path)
    out: dict[str, Any] = {
        "role": role,
        "path": rev_rel(path),
        "absolute_path": str(path),
        "file_bytes": rec["file_bytes"],
        "file_sha256": rec["file_sha256"],
        "parse_ok": rec["parse_ok"],
        "is_discrete_z7": rec["is_discrete_z7"],
        "kind": rec["kind"],
        "d": rec["d"],
        "claimed_M": rec["claimed_M"],
        "witness_id": rec["witness_id"],
        "source": rec["source"],
        "notes": rec["notes"],
        "schema_errors": list(rec["errors"]),
    }
    pts = rec["points"]
    if not rec["is_discrete_z7"] or rec["d"] != D6 or pts is None:
        out["eligible_d6"] = False
        out["exact_independent"] = False
        out["record_valid_format"] = False
        if run_shared:
            out["shared_verifier"] = run_shared_verifier_one(path)
        return out
    out["eligible_d6"] = True
    M = len(pts)
    out["M"] = M
    out["points"] = pts  # internal only; summary/report builders omit raw points
    hashes = canonical_hashes(pts, D6)
    out["canonical"] = hashes
    out["distinct_points"] = hashes["distinct_points"]
    out["duplicate_free"] = hashes["distinct_points"] == M
    out["coordinate_min"] = [min(p[i] for p in pts) for i in range(D6)]
    out["coordinate_max"] = [max(p[i] for p in pts) for i in range(D6)]
    out["baseline"] = baseline_info(M)
    out["overlap_with_base_M1120"] = None
    if base_points is not None:
        S = set(pts)
        inter = len(S & base_points)
        out["overlap_with_base_M1120"] = {
            "intersection_size": inter,
            "union_size": len(S | base_points),
            "candidate_contains_base_set": bool(base_points <= S),
            "base_contains_candidate_set": bool(S <= base_points),
            "jaccard_num": inter,
            "jaccard_den": len(S | base_points),
        }
    if M > AMBIENT_VERTICES:
        out["schema_errors"].append(f"M={M} > 7^6={AMBIENT_VERTICES} impossible")
    # exact checks (run even if schema has unrelated source/ID issues)
    out["method_A_center_bitset_box"] = verify_center_bitset_box(pts, D6)
    out["method_B_direct_cyclic_pairwise"] = verify_direct_cyclic_pairwise(pts, D6)
    out["method_C_index_bitsets"] = verify_index_bitsets(pts, D6)
    indep = bool(
        out["duplicate_free"]
        and out["method_A_center_bitset_box"]["ok"]
        and out["method_B_direct_cyclic_pairwise"]["ok"]
        and out["method_C_index_bitsets"]["ok"]
    )
    out["exact_independent"] = indep
    out["methods_agree"] = bool(
        (not out["method_A_center_bitset_box"]["conflict"])
        == (not out["method_B_direct_cyclic_pairwise"]["conflict"])
        == (not out["method_C_index_bitsets"]["conflict"])
    )
    out["record_valid_format"] = bool(not out["schema_errors"])
    if run_shared:
        sv = run_shared_verifier_one(path)
        out["shared_verifier"] = {
            k: sv[k] for k in (
                "ran", "exit_code", "ok", "accepted", "status", "error",
                "failed_checks", "details_baseline", "details_bigint_bits",
            )
        }
        out["shared_verifier_full"] = sv
    return out


def discover_json_files(roots: Sequence[Path], skip_dirs: Sequence[Path]) -> tuple[list[Path], list[dict]]:
    files: list[Path] = []
    errors: list[dict] = []
    skip_resolved = [str(p.resolve()) for p in skip_dirs]
    for root in roots:
        root = Path(root)
        if not root.exists():
            errors.append({"root": str(root), "error": "does not exist"})
            continue
        if root.is_file():
            cand = [root]
        else:
            cand = sorted(root.rglob("*.json"))
        for p in cand:
            rp = str(p.resolve())
            if any(rp == sd or rp.startswith(sd + os.sep) for sd in skip_resolved):
                continue
            files.append(p)
    # dedup resolved paths, preserve sorted order
    seen = set()
    out = []
    for p in files:
        rp = str(p.resolve())
        if rp not in seen:
            seen.add(rp)
            out.append(p)
    return out, errors


# ---------------------------------------------------------------------------
# Dedup / merge
# ---------------------------------------------------------------------------

def _union_points(a: Sequence[tuple[int, ...]], b: Sequence[tuple[int, ...]]):
    return sorted(set(a) | set(b))


def _is_subset_or_same(cand: Sequence[tuple[int, ...]], existing: Sequence[tuple[int, ...]]):
    return set(cand) == set(existing)


def write_merged_witness(points: Sequence[tuple[int, ...]], *, witness_id: str,
                         parent_witness_ids: Sequence[str], parent_hashes: Sequence[str],
                         method_extra: str = "") -> dict:
    pts = sorted(points)
    assert len(pts) == len(set(pts))
    assert len(pts[0]) == D6
    assert len(pts) <= MATERIALIZATION_CAP and len(pts) <= AMBIENT_VERTICES
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": D6,
        "claimed_M": len(pts),
        "points": [list(p) for p in pts],
        "source": {
            "pod": POD,
            "agent": AGENT,
            "method": "exact union of registered d6 independent sets, verified by center bitset/box method N[x]∩S={x}, direct cyclic pairwise, index bitsets and shared verifier",
            "parent_witness_ids": list(parent_witness_ids),
            "parent_file_or_set_sha256": list(parent_hashes),
            "merge_note": method_extra,
            "canonical_encoding": CANONICAL_ENCODING,
            "canonical_sorted_set_sha256": canonical_hashes(pts, D6)["canonical_sorted_set_sha256"],
        },
        "notes": (
            f"Merged explicit d=6 witness M={len(pts)} from {len(parent_witness_ids)} registered set(s); "
            "materialized explicitly because every d=6 witness satisfies M <= 7^6 = 117649 <= 200000."
        ),
    }
    raw = (json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True) + "\n").encode("ascii")
    MERGED_DIR.mkdir(parents=True, exist_ok=True)
    path = MERGED_DIR / f"{witness_id}.json"
    path.write_bytes(raw)
    return {
        "path": str(path),
        "relative_path": rev_rel(path),
        "bytes": len(raw),
        "file_sha256": hashlib.sha256(raw).hexdigest(),
        "witness_id": witness_id,
        "M": len(pts),
    }


def merge_unique_sets(unique_sets: list[dict], *, run_shared: bool = True) -> dict:
    """Pairwise union + greedy union over unique valid independent point sets.

    unique_sets: list of {"key": sorted_set_sha, "points": list[tuple], "record": rec}.
    Exact union check: center bitset/box; for valid new sets also direct cyclic.
    Valid new sets are written as explicit witnesses and verified/shared-checked.
    """
    t0 = time.time()
    merge_report: dict[str, Any] = {
        "pairs_checked": 0,
        "valid_unions_total": 0,
        "valid_unions_new_sets": 0,
        "invalid_pair_examples": [],
        "valid_unions": [],
        "greedy_union": {},
        "new_merged_witnesses": [],
        "elapsed_s": None,
    }
    by_key = {u["key"]: u for u in unique_sets}
    new_sets: dict[str, dict] = {}
    existing_keys = set(by_key)

    def check_union(pts, *, confirm_direct: bool):
        box = verify_center_bitset_box(pts, D6)
        if box["conflict"]:
            return False, box, None
        direct = None
        if confirm_direct:
            direct = verify_direct_cyclic_pairwise(pts, D6)
            if direct["conflict"]:
                return False, box, direct
        return True, box, direct

    n = len(unique_sets)
    for i in range(n):
        for j in range(i + 1, n):
            a = unique_sets[i]
            b = unique_sets[j]
            union = sorted(set(a["points"]) | set(b["points"]))
            if len(union) == max(len(a["points"]), len(b["points"])):
                # one set contained in the other; union is an existing set
                merge_report["pairs_checked"] += 1
                continue
            merge_report["pairs_checked"] += 1
            key = canonical_hashes(union, D6)["canonical_sorted_set_sha256"]
            valid, box, direct = check_union(union, confirm_direct=(key not in existing_keys))
            if not valid:
                if len(merge_report["invalid_pair_examples"]) < 25:
                    merge_report["invalid_pair_examples"].append(
                        {
                            "parents": [a["record"].get("witness_id"), b["record"].get("witness_id")],
                            "parent_sorted_set_sha256": [a["key"], b["key"]],
                            "parent_M": [len(a["points"]), len(b["points"])],
                            "intersection_size": len(set(a["points"]) & set(b["points"])),
                            "union_size": len(union),
                            "conflict_pair_points": box.get("pair_points"),
                            "reason": "union not independent",
                        }
                    )
                continue
            merge_report["valid_unions_total"] += 1
            is_new = key not in existing_keys and key not in new_sets
            entry = {
                "parent_sorted_set_sha256": [a["key"], b["key"]],
                "parent_M": [len(a["points"]), len(b["points"])],
                "parent_witness_ids": [a["record"].get("witness_id"), b["record"].get("witness_id")],
                "intersection_size": len(set(a["points"]) & set(b["points"])),
                "union_size": len(union),
                "union_sorted_set_sha256": key,
                "new_unique_set": bool(is_new),
                "direct_cyclic_confirmed": bool(direct is not None and direct["ok"]),
            }
            if len(merge_report["valid_unions"]) < 50:
                merge_report["valid_unions"].append(entry)
            if is_new:
                merge_report["valid_unions_new_sets"] += 1
                new_sets[key] = {
                    "points": union,
                    "parents": [a, b],
                    "entry": entry,
                }

    # Greedy union: start with largest set; try adding each other set in descending M
    order = sorted(unique_sets, key=lambda u: (-len(u["points"]), u["key"]))
    steps = []
    if order:
        cur_pts = list(order[0]["points"])
        cur_keys = [order[0]["key"]]
        cur_ids = [order[0]["record"].get("witness_id")]
        for u in order[1:]:
            if u["key"] in cur_keys:
                continue
            union = sorted(set(cur_pts) | set(u["points"]))
            if len(union) == len(cur_pts):
                steps.append({"add": u["record"].get("witness_id"), "result": "no_change_subset"})
                continue
            valid, box, direct = check_union(union, confirm_direct=False)
            if valid:
                cur_pts = union
                cur_keys.append(u["key"])
                cur_ids.append(u["record"].get("witness_id"))
                steps.append({"add": u["record"].get("witness_id"), "result": "accepted", "M": len(cur_pts)})
            else:
                steps.append({
                    "add": u["record"].get("witness_id"),
                    "result": "rejected_conflict",
                    "conflict_pair_points": box.get("pair_points"),
                })
        gkey = canonical_hashes(cur_pts, D6)["canonical_sorted_set_sha256"]
        merge_report["greedy_union"] = {
            "final_M": len(cur_pts),
            "final_sorted_set_sha256": gkey,
            "parents": cur_ids,
            "steps": steps,
            "new_unique_set": bool(gkey not in existing_keys and gkey not in new_sets),
        }
        if gkey not in existing_keys and gkey not in new_sets:
            gvalid, gbox, gdirect = check_union(cur_pts, confirm_direct=True)
            if gvalid:
                new_sets[gkey] = {
                    "points": cur_pts,
                    "parents": [],
                    "entry": {"greedy_union": True, "union_size": len(cur_pts),
                              "parent_witness_ids": cur_ids, "new_unique_set": True},
                }
            else:  # pragma: no cover - greedy only adopts valid unions
                merge_report["greedy_union"]["post_check_error"] = gbox

    # Write new valid merged witnesses deterministically (largest first)
    for key in sorted(new_sets, key=lambda k: (-len(new_sets[k]["points"]), k)):
        ns = new_sets[key]
        pts = ns["points"]
        M = len(pts)
        short = key[:12]
        witness_id = f"{MERGED_WITNESS_PREFIX}-d6-M{M}-{short}-v1"
        parent_entries = ns.get("parents", [])
        parent_ids = [p["record"].get("witness_id") for p in parent_entries]
        parent_hashes = [p["key"] for p in parent_entries]
        if not parent_ids:
            parent_ids = ns.get("entry", {}).get("parent_witness_ids", [])
            parent_hashes = parent_ids
        winfo = write_merged_witness(
            pts,
            witness_id=witness_id,
            parent_witness_ids=parent_ids,
            parent_hashes=parent_hashes,
            method_extra=("greedy union chain" if ns.get("entry", {}).get("greedy_union") else "pairwise union"),
        )
        # full verification + shared verifier of the new explicit witness
        rec = inspect_witness(Path(winfo["path"]), role="merged_union",
                              run_shared=run_shared,
                              base_points=_base_points_cache)
        rec["merged_from"] = ns.get("entry")
        rec["merged_parents"] = parent_ids
        rec["written"] = winfo
        by_key[key] = {"key": key, "points": pts, "record": rec}
        merge_report["new_merged_witnesses"].append(
            {
                "witness_id": witness_id,
                "path": winfo["relative_path"],
                "file_sha256": winfo["file_sha256"],
                "bytes": winfo["bytes"],
                "M": M,
                "sorted_set_sha256": key,
                "exact_independent": rec.get("exact_independent"),
                "shared_verifier_accepted": rec.get("shared_verifier", {}).get("accepted"),
                "parents": parent_ids,
                "merged_from": ns.get("entry"),
            }
        )
    merge_report["elapsed_s"] = round(time.time() - t0, 3)
    return {"merge_report": merge_report, "all_unique_sets": list(by_key.values())}


_base_points_cache: Optional[set] = None


# ---------------------------------------------------------------------------
# Pipeline: all
# ---------------------------------------------------------------------------

def scan_roots(extra_dirs: Sequence[str] = (), include_pod1: bool = False) -> list[Path]:
    roots = [BASE_DIR, AGENTS_DIR, MERGED_DIR]
    if include_pod1:
        roots.append(ROUND2_DIR / "pod1_d6_push")
    for e in extra_dirs:
        roots.append(Path(e))
    return roots


def build_registry_and_reports(*, extra_dirs: Sequence[str] = (), include_pod1: bool = False,
                               run_shared: bool = True, write_outputs: bool = True,
                               verbose: bool = True) -> dict:
    global _base_points_cache
    t_start = time.time()
    now = datetime.now(timezone.utc).isoformat()
    roots = scan_roots(extra_dirs, include_pod1)
    files, root_errors = discover_json_files(roots, skip_dirs=[AGENT_DIR])
    # Also explicitly include merged candidates under our own dir
    merged_files = sorted(MERGED_DIR.glob("*.json")) if MERGED_DIR.is_dir() else []
    for p in merged_files:
        if p.resolve() not in {f.resolve() for f in files}:
            files.append(p)
    if verbose:
        print(f"[d6gw] scanned {len(files)} json files under {len(roots)} root(s)")
    # Base points for overlap
    base_rec = load_witness_file(BASE_DIR / "witness_d6_M1120.json")
    _base_points_cache = set(base_rec["points"]) if base_rec.get("points") else set()

    records: list[dict] = []
    scan_stats = {
        "roots": [rev_rel(r) for r in roots],
        "self_dir_skipped_in_agent_scan": rev_rel(AGENT_DIR),
        "json_files_seen": len(files),
        "root_errors": root_errors,
        "json_parse_errors": [],
        "non_witness_json_ignored": 0,
        "discrete_z7_other_d_ignored": [],
        "d6_discrete_z7_files": 0,
    }
    for p in files:
        rec = load_witness_file(p)
        if not rec["parse_ok"]:
            scan_stats["json_parse_errors"].append({"path": rev_rel(p), "errors": rec["errors"]})
            continue
        if not rec["is_discrete_z7"]:
            scan_stats["non_witness_json_ignored"] += 1
            continue
        if rec["d"] != D6:
            scan_stats["discrete_z7_other_d_ignored"].append(
                {"path": rev_rel(p), "d": rec["d"], "M": rec["claimed_M"]}
            )
            continue
        scan_stats["d6_discrete_z7_files"] += 1
        # role classification
        rp = p.resolve()
        if str(rp).startswith(str(MERGED_DIR.resolve())):
            role = "merged_union"
        elif str(rp).startswith(str(BASE_DIR.resolve())):
            role = "round2_base_reference"
        elif "pod1_d6_push" in str(rp):
            role = "pod1_round2_scan"
        else:
            role = "pod3_round2_agent_candidate"
        if verbose:
            print(f"[d6gw] verify {role}: {rev_rel(p)} (d={rec['d']} M={rec['claimed_M']})")
        out = inspect_witness(p, role=role, run_shared=run_shared, base_points=_base_points_cache)
        records.append(out)

    # Dedup groups by sorted set hash (only valid point lists)
    by_key: dict[str, list[dict]] = {}
    for r in records:
        key = r.get("canonical", {}).get("canonical_sorted_set_sha256")
        if key:
            by_key.setdefault(key, []).append(r)
    duplicate_groups = []
    unique_sets: list[dict] = []
    for key in sorted(by_key):
        group = by_key[key]
        # prefer a valid/exact record with canonical path for representative
        rep = sorted(
            group,
            key=lambda r: (
                not bool(r.get("exact_independent")),
                not bool(r.get("record_valid_format")),
                0 if r.get("role") == "round2_base_reference" else 1,
                r.get("path", ""),
            ),
        )[0]
        if len(group) > 1:
            duplicate_groups.append(
                {
                    "canonical_sorted_set_sha256": key,
                    "M": rep.get("M"),
                    "count": len(group),
                    "paths": [g.get("path") for g in group],
                    "witness_ids": [g.get("witness_id") for g in group],
                }
            )
        if rep.get("points") is not None and rep.get("exact_independent") and rep.get("duplicate_free"):
            unique_sets.append({"key": key, "points": rep["points"], "record": rep})
    if verbose:
        print(f"[d6gw] d6 records={len(records)} unique_point_sets={len(unique_sets)} duplicate_groups={len(duplicate_groups)}")

    # Merge / union analysis
    merged = merge_unique_sets(unique_sets, run_shared=run_shared)
    merge_report = merged["merge_report"]
    all_unique_sets = merged["all_unique_sets"]
    # merge new merged records into records list
    for u in all_unique_sets:
        r = u["record"]
        if r.get("role") == "merged_union" and r not in records:
            records.append(r)

    # refresh dedup groups including newly written merged witnesses
    by_key2: dict[str, list[dict]] = {}
    for r in records:
        key = r.get("canonical", {}).get("canonical_sorted_set_sha256")
        if key:
            by_key2.setdefault(key, []).append(r)
    duplicate_groups2 = []
    for key in sorted(by_key2):
        group = by_key2[key]
        if len(group) > 1:
            duplicate_groups2.append(
                {
                    "canonical_sorted_set_sha256": key,
                    "M": group[0].get("M"),
                    "count": len(group),
                    "paths": [g.get("path") for g in group],
                    "witness_ids": [g.get("witness_id") for g in group],
                }
            )

    # Shared verifier summary
    sv_records = [r for r in records if "shared_verifier" in r]
    sv_accepted = sum(1 for r in sv_records if r["shared_verifier"].get("accepted"))
    sv_checked = len(sv_records)
    sv_report = {
        "tool": "checks/verify_lower_and_quantum.py",
        "mode": "per-witness subprocess (one --witness per invocation to avoid cross-directory duplicate-id collisions)",
        "checked": sv_checked,
        "accepted": sv_accepted,
        "rejected": sv_checked - sv_accepted,
        "results": [
            {"path": r["path"], "witness_id": r.get("witness_id"), "M": r.get("M"),
             **r["shared_verifier"]}
            for r in sv_records
        ],
    }

    # Build concise summary records
    def summary_rec(r: dict) -> dict:
        ma = r.get("method_A_center_bitset_box", {})
        mb = r.get("method_B_direct_cyclic_pairwise", {})
        mc = r.get("method_C_index_bitsets", {})
        sv = r.get("shared_verifier", {})
        return {
            "role": r.get("role"),
            "path": r.get("path"),
            "witness_id": r.get("witness_id"),
            "d": r.get("d"),
            "M": r.get("M"),
            "claimed_M": r.get("claimed_M"),
            "file_bytes": r.get("file_bytes"),
            "file_sha256": r.get("file_sha256"),
            "canonical_stream_sha256": r.get("canonical", {}).get("canonical_stream_sha256"),
            "canonical_sorted_set_sha256": r.get("canonical", {}).get("canonical_sorted_set_sha256"),
            "distinct_points": r.get("distinct_points"),
            "schema_errors": r.get("schema_errors"),
            "record_valid_format": r.get("record_valid_format"),
            "exact_independent": r.get("exact_independent"),
            "methods": {
                "A_center_bitset_box": {"ok": ma.get("ok"), "exact": ma.get("exact"), "conflict": ma.get("conflict"),
                                        "centers_checked": ma.get("centers_checked"), "elapsed_s": ma.get("elapsed_s")},
                "B_direct_cyclic_pairwise": {"ok": mb.get("ok"), "exact": mb.get("exact"), "conflict": mb.get("conflict"),
                                             "pairs_checked": mb.get("pairs_checked"), "elapsed_s": mb.get("elapsed_s")},
                "C_index_bitsets": {"ok": mc.get("ok"), "exact": mc.get("exact"), "conflict": mc.get("conflict"),
                                    "elapsed_s": mc.get("elapsed_s")},
                "methods_agree": r.get("methods_agree"),
            },
            "conflict_pair_points": (
                ma.get("pair_points") if ma.get("conflict") else
                mb.get("pair_points") if mb.get("conflict") else
                mc.get("pair_points") if mc.get("conflict") else None
            ),
            "shared_verifier": {"ran": sv.get("ran"), "ok": sv.get("ok"), "accepted": sv.get("accepted"),
                                "status": sv.get("status"), "error": sv.get("error")},
            "baseline": r.get("baseline"),
            "overlap_with_base_M1120": r.get("overlap_with_base_M1120"),
            "merged_from": r.get("merged_from"),
            "merged_parents": r.get("merged_parents"),
        }

    # Best candidate logic
    candidates_summary = []
    for r in sorted(records, key=lambda x: (-(x.get("M") or 0), x.get("path", ""))):
        if r.get("is_discrete_z7") and r.get("d") == D6:
            candidates_summary.append(summary_rec(r))
    verified = [r for r in records if r.get("exact_independent")]
    verified_scanned = [r for r in verified if r.get("role") != "merged_union"]
    def best_key(r):
        return (-(r.get("M") or 0), not bool(r.get("record_valid_format")),
                not bool(r.get("shared_verifier", {}).get("accepted")), r.get("path", ""))
    best_verified_scanned = sorted(verified_scanned, key=best_key)[0] if verified_scanned else None
    best_verified_overall = sorted(verified, key=best_key)[0] if verified else None
    best_any = sorted([r for r in records if r.get("d") == D6 and r.get("M")],
                      key=best_key)[0] if any(r.get("d") == D6 and r.get("M") for r in records) else None

    def best_brief(r):
        if r is None:
            return None
        s = summary_rec(r)
        s["baseline_summary"] = {
            "M": r.get("M"),
            "minimal_integer_M_to_beat": r.get("baseline", {}).get("minimal_integer_M_to_beat"),
            "beats_certified_baseline": r.get("baseline", {}).get("beats_certified_baseline"),
            "threshold_shortfall_or_surplus": r.get("baseline", {}).get("threshold_shortfall_or_surplus"),
            "is_new_intermediate_record_over_1120": r.get("baseline", {}).get("is_new_intermediate_record_over_1120"),
        }
        return s

    new_over_1120 = [r for r in verified if (r.get("M") or 0) > BASE_RECORD_M]
    best_verified_M = best_verified_overall.get("M") if best_verified_overall else None
    best_scanned_M = best_verified_scanned.get("M") if best_verified_scanned else None
    beats = bool(best_verified_M is not None and best_verified_M >= D6_THRESHOLD)

    if best_verified_overall is None:
        conclusion = "No verified d=6 witness found at scan time."
    elif best_verified_scanned is not None and (best_verified_scanned.get("M") or 0) > BASE_RECORD_M:
        conclusion = (
            f"Verified d=6 witness with M={best_verified_scanned['M']} (> 1120 base record) found in scan; "
            f"beats certified baseline (M>=1198): {bool(best_verified_scanned['M'] >= D6_THRESHOLD)}."
        )
    else:
        conclusion = (
            f"No scanned Round-2 Pod-3 d6 candidate with M>1120 present at scan time; best verified scanned set "
            f"is M={best_scanned_M} (base reference M=1120); best verified overall including exact merges is "
            f"M={best_verified_M}. Certified-baseline threshold M>=1198: beats={beats}. All {len(verified)} verified "
            f"sets passed exact center-bitset, direct-cyclic and index-bitset methods with zero conflicts."
        )

    policy = d6_policy()
    registry = {
        "agent": AGENT,
        "pod": POD,
        "timeline_tree": TIMELINE_TREE,
        "tasks": TASKS,
        "shared_task": SHARED_TASK,
        "generated_at_utc": now,
        "round": 2,
        "canonical_encoding": CANONICAL_ENCODING,
        "hash_definitions": {
            "file_sha256": "SHA-256 of witness JSON file bytes",
            "canonical_stream_sha256": "SHA-256 over raw point bytes (d bytes/point) in file order, streamed",
            "canonical_sorted_set_sha256": "SHA-256 over raw point bytes of lexicographically sorted distinct point set (order-invariant dedup key)",
        },
        "scan_snapshot": scan_stats,
        "base_reference": {
            "commitment_note": "Round-1 intermediate record from logs, M=1120",
            "M": BASE_RECORD_M,
            "threshold_M": D6_THRESHOLD,
            "files": [rev_rel(BASE_DIR / "witness_d6_M1120.json"), rev_rel(BASE_DIR / "witness_d6_M1119.json")],
            "note": "scan is a runtime snapshot; rerun scripts/d6gw.py all to refresh if agents write later",
        },
        "registry_entries": candidates_summary,
        "dedup": {
            "unique_point_sets": len(by_key2),
            "duplicate_groups": duplicate_groups2,
        },
        "d6_materialization_policy": policy,
        "elapsed_s": round(time.time() - t_start, 3),
    }

    verification_report = {
        "agent": AGENT,
        "pod": POD,
        "generated_at_utc": now,
        "scan_snapshot": scan_stats,
        "methods": {
            "A_center_bitset_box": "exact big-int bitset over all 7^6=117649 vertices: S=centers; for each x, N[x]=closed 3^6 cyclic box via intersection of coordinate-value masks; require N[x]&S == {x}",
            "B_direct_cyclic_pairwise": "exact pure-Python all-pairs cyclic L_infinity <=1 conflict test",
            "C_index_bitsets": "exact big-int coordinate-value bitsets over the M point indices (independent cross-check)",
            "shared_verifier": "checks/verify_lower_and_quantum.py --witness PATH, one subprocess per file",
        },
        "records": [summary_rec(r) for r in records],
        "full_method_outputs": [
            {
                "path": r.get("path"),
                "witness_id": r.get("witness_id"),
                "M": r.get("M"),
                "method_A_center_bitset_box": r.get("method_A_center_bitset_box"),
                "method_B_direct_cyclic_pairwise": r.get("method_B_direct_cyclic_pairwise"),
                "method_C_index_bitsets": r.get("method_C_index_bitsets"),
                "schema_errors": r.get("schema_errors"),
                "canonical": r.get("canonical"),
                "baseline": r.get("baseline"),
                "overlap_with_base_M1120": r.get("overlap_with_base_M1120"),
                "shared_verifier": r.get("shared_verifier"),
            }
            for r in records
        ],
        "shared_verifier_summary": {k: v for k, v in sv_report.items() if k != "results"},
        "merge_report": merge_report,
        "dedup": registry["dedup"],
        "counting": {
            "d6_records": len([r for r in records if r.get("is_discrete_z7") and r.get("d") == D6]),
            "verified_exact_independent": len(verified),
            "verified_new_over_1120": len(new_over_1120),
            "shared_verifier_checked": sv_checked,
            "shared_verifier_accepted": sv_accepted,
        },
        "elapsed_s": round(time.time() - t_start, 3),
    }

    best_report = {
        "agent": AGENT,
        "pod": POD,
        "timeline_tree": TIMELINE_TREE,
        "tasks": TASKS,
        "shared_task": SHARED_TASK,
        "generated_at_utc": now,
        "round": 2,
        "objective": "canonical d6 witness registry/hasher/verifier/merger; best verified d6 candidate at scan time",
        "baseline": {
            "certified_baseline_decimal": BASELINE_DECIMAL,
            "certified_baseline_fraction": f"{BASELINE_NUM}/10^{BASELINE_DEN_EXP}",
            "d": D6,
            "minimal_integer_M_to_beat_threshold": D6_THRESHOLD,
            "round1_base_intermediate_record_M": BASE_RECORD_M,
            "base_witness_sha256": "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7",
            "exact_beat_test": "M * 10^(96) > 32588407547461085^6  (equivalently M >= 1198)",
        },
        "scan_snapshot": {
            **scan_stats,
            "note": "state at generated_at_utc; rerun scripts/d6gw.py all to refresh; no global optimality claim",
        },
        "best_verified_scanned_candidate": best_brief(best_verified_scanned),
        "best_verified_overall_including_merges": best_brief(best_verified_overall),
        "best_reported_any": best_brief(best_any),
        "new_verified_over_1120": [best_brief(r) for r in new_over_1120],
        "best_M_verified_scanned": best_scanned_M,
        "best_M_verified_overall": best_verified_M,
        "is_new_intermediate_record_over_1120": bool(best_scanned_M is not None and best_scanned_M > BASE_RECORD_M and not beats),
        "beats_certified_baseline": beats,
        "candidates": candidates_summary,
        "dedup": registry["dedup"],
        "merge": merge_report,
        "shared_verifier": {
            "tool": "checks/verify_lower_and_quantum.py",
            "checked": sv_checked,
            "accepted": sv_accepted,
            "rejected": sv_checked - sv_accepted,
            "report_path": "shared_verifier_report.json",
        },
        "verification_two_methods": {
            "A_center_bitset_box": "exact for every d6 candidate with parseable points",
            "B_direct_cyclic_pairwise": "exact full all-pairs for every d6 candidate with parseable points",
            "C_index_bitsets": "exact additional cross-check",
            "report_path": "verification_report.json",
        },
        "d6_materialization_policy": policy,
        "conclusion": conclusion,
        "elapsed_s": round(time.time() - t_start, 3),
    }

    if write_outputs:
        def write_json(name: str, obj: Any):
            p = AGENT_DIR / name
            p.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n", encoding="ascii")
        write_json("registry.json", registry)
        write_json("verification_report.json", verification_report)
        write_json("shared_verifier_report.json", sv_report)
        write_json("best_candidate_report.json", best_report)
    return {
        "registry": registry,
        "verification_report": verification_report,
        "best_candidate_report": best_report,
        "shared_verifier_report": sv_report,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def cmd_hash(args) -> int:
    for p in args.witness:
        rec = load_witness_file(Path(p))
        out = {
            "path": str(Path(p).resolve()),
            "witness_id": rec["witness_id"],
            "kind": rec["kind"],
            "d": rec["d"],
            "claimed_M": rec["claimed_M"],
            "file_bytes": rec["file_bytes"],
            "file_sha256": rec["file_sha256"],
            "parse_ok": rec["parse_ok"],
            "schema_errors": rec["errors"],
        }
        if rec["points"] is not None and rec["d"]:
            out.update(canonical_hashes(rec["points"], rec["d"]))
        print(json.dumps(out, indent=1, sort_keys=True))
    return 0


def cmd_verify(args) -> int:
    ok_all = True
    results = []
    for p in args.witness:
        rec = inspect_witness(Path(p), role="cli_verify", run_shared=not args.no_shared)
        results.append(rec)
        ok = bool(rec.get("exact_independent")) and (
            True if args.no_shared else bool(rec.get("shared_verifier", {}).get("accepted"))
        )
        ok_all = ok_all and ok
        print(json.dumps({
            "path": rec["path"], "witness_id": rec.get("witness_id"), "d": rec.get("d"), "M": rec.get("M"),
            "valid_format": rec.get("record_valid_format"),
            "exact_independent": rec.get("exact_independent"),
            "A_center_bitset_box_ok": rec.get("method_A_center_bitset_box", {}).get("ok"),
            "B_direct_cyclic_ok": rec.get("method_B_direct_cyclic_pairwise", {}).get("ok"),
            "C_index_bitsets_ok": rec.get("method_C_index_bitsets", {}).get("ok"),
            "conflict_pair_points": (
                rec.get("method_A_center_bitset_box", {}).get("pair_points")
                or rec.get("method_B_direct_cyclic_pairwise", {}).get("pair_points")
                or rec.get("method_C_index_bitsets", {}).get("pair_points")
            ),
            "shared_verifier": rec.get("shared_verifier") if not args.no_shared else "skipped",
            "beats_certified_baseline": rec.get("baseline", {}).get("beats_certified_baseline"),
            "is_new_intermediate_record_over_1120": rec.get("baseline", {}).get("is_new_intermediate_record_over_1120"),
        }, indent=1, sort_keys=True))
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(results, indent=1, sort_keys=True) + "\n", encoding="ascii")
    return 0 if ok_all else 1


def cmd_scan(args) -> int:
    roots = scan_roots(args.extra_dir, args.include_pod1)
    files, root_errors = discover_json_files(roots, skip_dirs=[AGENT_DIR])
    merged_files = sorted(MERGED_DIR.glob("*.json")) if MERGED_DIR.is_dir() else []
    for p in merged_files:
        if p.resolve() not in {f.resolve() for f in files}:
            files.append(p)
    items = []
    for p in files:
        rec = load_witness_file(p)
        if rec["is_discrete_z7"] and rec["d"] == D6:
            item = {
                "path": rev_rel(p), "witness_id": rec["witness_id"], "M": rec["claimed_M"],
                "file_sha256": rec["file_sha256"], "parse_ok": rec["parse_ok"],
                "schema_errors": rec["errors"][:5],
            }
            if rec["points"] is not None:
                item.update(canonical_hashes(rec["points"], D6))
            items.append(item)
    out = {
        "roots": [rev_rel(r) for r in roots],
        "root_errors": root_errors,
        "json_files_seen": len(files),
        "d6_candidates": sorted(items, key=lambda x: (-(x.get("M") or 0), x.get("path", ""))),
        "d6_candidate_count": len(items),
        "note": "discovery + hashing only; run 'd6gw.py all' for exact verification, shared verifier and merge analysis",
    }
    txt = json.dumps(out, indent=1, sort_keys=True)
    if args.json_out:
        Path(args.json_out).write_text(txt + "\n", encoding="ascii")
    print(txt)
    return 0


def cmd_policy(args) -> int:
    print(json.dumps(d6_policy(), indent=1, sort_keys=True))
    return 0


def cmd_all(args) -> int:
    res = build_registry_and_reports(
        extra_dirs=args.extra_dir, include_pod1=args.include_pod1,
        run_shared=not args.no_shared, write_outputs=True, verbose=not args.quiet,
    )
    b = res["best_candidate_report"]
    print(json.dumps({
        "best_M_verified_scanned": b["best_M_verified_scanned"],
        "best_M_verified_overall": b["best_M_verified_overall"],
        "beats_certified_baseline": b["beats_certified_baseline"],
        "is_new_intermediate_record_over_1120": b["is_new_intermediate_record_over_1120"],
        "shared_verifier": b["shared_verifier"],
        "dedup": b["dedup"],
        "merge_valid_new_sets": b["merge"]["valid_unions_new_sets"],
        "merge_new_witnesses": len(b["merge"]["new_merged_witnesses"]),
        "conclusion": b["conclusion"],
    }, indent=1, sort_keys=True))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="d=6 witness registry/hasher/verifier/merger (lq-p3-w18)")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("hash", help="print file sha256 + streaming canonical hashes")
    s.add_argument("witness", nargs="+")
    s.set_defaults(func=cmd_hash)

    s = sub.add_parser("verify", help="two-method exact verification (+ shared verifier) of witnesses")
    s.add_argument("witness", nargs="+")
    s.add_argument("--no-shared", action="store_true")
    s.add_argument("--json-out", default=None)
    s.set_defaults(func=cmd_verify)

    s = sub.add_parser("scan", help="discover d6 discrete_z7 JSONs under pod3 round2 agents (+ base/merged)")
    s.add_argument("--extra-dir", action="append", default=[])
    s.add_argument("--include-pod1", action="store_true")
    s.add_argument("--json-out", default=None)
    s.set_defaults(func=cmd_scan)

    s = sub.add_parser("all", help="full pipeline: scan, hash, verify, dedup, merge, shared verifier, reports")
    s.add_argument("--extra-dir", action="append", default=[])
    s.add_argument("--include-pod1", action="store_true")
    s.add_argument("--no-shared", action="store_true")
    s.add_argument("--quiet", action="store_true")
    s.set_defaults(func=cmd_all)

    s = sub.add_parser("policy", help="d6 materialization / compact-generator policy")
    s.set_defaults(func=cmd_policy)
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
