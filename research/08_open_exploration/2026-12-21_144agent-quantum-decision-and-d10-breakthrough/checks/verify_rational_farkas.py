#!/usr/bin/env python3
"""Standalone deterministic verifier for exact rational PSD / Farkas certificates.

Campaign: 2026-12-21_144agent-quantum-decision-and-d10-breakthrough (Pod 6).
Tool version 1.0.0.

WHAT IT PROVES
--------------
A manifest with ``manifest_kind == "rational_farkas"`` certifies either

  (A) infeasibility (exclusion) of an exact rational semidefinite feasibility
      problem, or
  (B) exact feasibility of such a problem,

using ONLY exact rational arithmetic (``fractions.Fraction`` and Python big
integers).  No float64 eigenvalue, no SCS residual, no numerical tolerance is
ever consulted for the certificate algebra or for PSD.

Primal system (stored under ``system``, inline or by path+sha256):

    variables  : one symmetric PSD block  X_b  (b = 1..B), each size n_b x n_b
                 plus optional free scalar variables z_v
    equations  : for k = 0..L-1
                     sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k
                 with symmetric rational C_{b,k} and rational rhs_k.
                 <C, X> := sum_{i,j} C[i][j] X[i][j]  (the full Frobenius sum).

Infeasibility Farkas certificate (``certificate.kind == "infeasibility_farkas"``):

    multipliers y in Q^L, obtained as y = map @ reduced_y (``reconstruction``)
    such that, EXACTLY over Q,
        (i)   S_b := sum_k y_k C_{b,k}  is positive semidefinite  for every b,
        (ii)  sum_k y_k F_{v,k} = 0                                for every v,
        (iii) obj := sum_k y_k rhs_k < 0.
    Then for any feasible (X, z): 0 <= sum_b <S_b, X_b> = obj < 0, a
    contradiction.  (Sign check: multiply each equality by y_k and sum.)

Feasibility certificate (``certificate.kind == "feasibility_primal"``):

    rational symmetric PSD blocks X_b and free values z_v satisfying every
    equation exactly and every block PSD exactly.

PSD IS DECIDED EXACTLY, not numerically.  ``symmetric_psd_evidence`` runs exact
symmetric Gaussian elimination (LDL^T / Schur-complement congruence) over Q:
a diagonal entry < 0, or a zero diagonal entry with a non-zero off-diagonal in
its remaining row, is an exact certificate of non-PSD; otherwise the matrix is
PSD.  A manifest may additionally supply ``certificate.psd_factors`` with, per
block, either ``{"weights": [...>=0], "vectors": [[...], ...]}`` proving
S_b = sum_j w_j v_j v_j^T, or ``{"L": [[...]], "D": [...>=0]}`` proving
S_b = L diag(D) L^T.  When supplied, the factorization identity is checked
exactly AND the independent elimination PSD test is still run.

RECONSTRUCTION / HASHES
-----------------------
``reconstruction`` is REQUIRED for every manifest.  It records the explicit
linear map from symmetry-reduced multipliers to the full system multipliers and
the canonical SHA-256 hashes of the full equation and block data:

    "reconstruction": {
        "map": [[rational, ...], ...],   # L rows x R columns, y_full = map @ y_red
        "reduced_y": [rational, ...],    # length R
        "system_sha256": hex64,          # canonical hash of the whole system object
        "blocks_sha256": hex64,          # canonical hash of system.psd_blocks
        "equations_sha256": hex64        # canonical hash of {"rhs":..., "free_variables":...}
    }

For an unreduced system use the identity map (R = L) and reduced_y = y.
Canonical JSON: ``json.dumps(obj, sort_keys=True, separators=(",", ":"),
ensure_ascii=True, allow_nan=False)`` encoded UTF-8, then SHA-256.  Run
``verify_rational_farkas.py --hash-system SYSTEM.json`` to print those hashes.
If ``certificate.y`` (full vector) is also present it must equal map @
reduced_y exactly.  ``certificate.claimed_dual_objective`` and
``certificate.claimed_margin`` are optional but, when present, must equal
``obj`` and ``-obj`` exactly.

EXACT RATIONAL ENCODING
-----------------------
A rational is a JSON integer (not bool) or a JSON string matching
``^[+-]?[0-9]+(/[0-9]+)?$`` with a strictly positive denominator.  Floats,
exponentials, booleans, null, ``"1/0"`` and negative denominators are rejected.

CLI
---
  verify_rational_farkas.py --selftest
  verify_rational_farkas.py --manifest PATH [--manifest PATH ...]
  verify_rational_farkas.py --scan-dir DIR [--scan-dir DIR ...]
  verify_rational_farkas.py --hash-system SYSTEM.json
  verify_rational_farkas.py --schema
  ... [--json-out PATH]

Exit code 0 iff every verified object passes (for --hash-system: 0 on success);
1 if any check fails; 2 on usage/IO errors from the command line itself.
All modes print one deterministic JSON report (sorted keys) to stdout.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

TOOL = "verify_rational_farkas.py"
VERSION = "1.1.0"

CLAIM_TYPES = ("exclusion_certificate", "feasibility_certificate", "diagnostic")
CERT_KINDS = ("infeasibility_farkas", "feasibility_primal")
_RATIONAL_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")
_HEX64_RE = re.compile(r"^[0-9a-f]{64}$")


class InputError(ValueError):
    """A malformed manifest/system; turned into a failed check (fail closed)."""


# ---------------------------------------------------------------------------
# Strict JSON
# ---------------------------------------------------------------------------

def _reject_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise InputError(f"duplicate JSON key: {key!r}")
        out[key] = value
    return out


def _reject_constant(token):
    raise InputError(f"non-finite JSON constant not allowed: {token!r}")


def loads_strict(raw: bytes):
    if isinstance(raw, (bytes, bytearray)):
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise InputError(f"invalid UTF-8: {exc}") from exc
    elif isinstance(raw, str):
        text = raw
    else:
        raise InputError("loads_strict expects bytes or str")
    try:
        return json.loads(text, object_pairs_hook=_reject_duplicate_keys,
                          parse_constant=_reject_constant)
    except InputError:
        raise
    except (ValueError, TypeError, RecursionError) as exc:
        raise InputError(f"invalid JSON: {type(exc).__name__}: {exc}") from exc


def load_json_file(path: Path):
    try:
        raw = Path(path).read_bytes()
    except OSError as exc:
        raise InputError(f"cannot read {path}: {exc}") from exc
    return loads_strict(raw), raw


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(Path(path).read_bytes())


def canonical_json(obj) -> str:
    try:
        return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                          ensure_ascii=True, allow_nan=False)
    except (TypeError, ValueError, RecursionError) as exc:
        raise InputError(f"object is not canonical-JSON serialisable: {exc}") from exc


def canonical_sha256(obj) -> str:
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


# ---------------------------------------------------------------------------
# Exact rationals / matrices
# ---------------------------------------------------------------------------

def parse_rational(value, where: str) -> Fraction:
    if type(value) is int:
        return Fraction(value, 1)
    if type(value) is str:
        if not _RATIONAL_RE.fullmatch(value):
            raise InputError(f"{where}: invalid rational string {value!r}")
        try:
            if "/" in value:
                num_s, den_s = value.split("/", 1)
                den = int(den_s)
                if den <= 0:
                    raise InputError(f"{where}: denominator must be positive, got {value!r}")
                return Fraction(int(num_s), den)
            return Fraction(int(value), 1)
        except ValueError as exc:
            raise InputError(f"{where}: integer conversion failed ({type(exc).__name__}): {exc}") from exc
    raise InputError(f"{where}: expected integer or rational string, got {type(value).__name__}")


def rat_str(value: Fraction) -> str:
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def parse_vector(value, where: str, length=None):
    if not isinstance(value, list):
        raise InputError(f"{where}: expected list")
    if length is not None and len(value) != length:
        raise InputError(f"{where}: expected length {length}, got {len(value)}")
    return [parse_rational(x, f"{where}[{i}]") for i, x in enumerate(value)]


def parse_matrix(value, where: str, n: int, symmetric: bool = True):
    """Parse a rational n x n matrix.

    Dense form: list of n rows of n rationals.
    Sparse form (symmetric matrices only): {"sparse": [[i, j, rational], ...]}
    with 0 <= i <= j < n, no duplicate (i, j), unspecified entries zero; each
    entry sets both M[i][j] and M[j][i] (so symmetry is by construction).
    """
    if isinstance(value, dict) and "sparse" in value:
        if not symmetric:
            raise InputError(f"{where}: sparse encoding is only allowed for symmetric matrices")
        entries = value["sparse"]
        if not isinstance(entries, list):
            raise InputError(f"{where}.sparse: expected list of [i, j, rational] entries")
        parsed = []
        seen = set()
        for t, ent in enumerate(entries):
            if not isinstance(ent, list) or len(ent) != 3:
                raise InputError(f"{where}.sparse[{t}]: expected [i, j, rational]")
            i, j = ent[0], ent[1]
            if type(i) is not int or type(j) is not int:
                raise InputError(f"{where}.sparse[{t}]: indices must be integers")
            if not (0 <= i <= j < n):
                raise InputError(f"{where}.sparse[{t}]: need 0 <= i <= j < {n}, got ({i},{j})")
            if (i, j) in seen:
                raise InputError(f"{where}.sparse[{t}]: duplicate entry for ({i},{j})")
            seen.add((i, j))
            v = parse_rational(ent[2], f"{where}.sparse[{t}][2]")
            if v != 0:
                parsed.append((i, j, v))
        # Kept sparse: densifying millions of sparse coefficient matrices is
        # infeasible for large degree-4 systems.  Entry (i,j) means
        # M[i][j] = M[j][i] = value (i <= j).
        return {"sparse": True, "n": n, "entries": parsed}
    if not isinstance(value, list) or len(value) != n:
        raise InputError(f"{where}: expected {n}x{n} matrix (dense list or {{'sparse': [...]}})")
    rows = []
    for i, row in enumerate(value):
        if not isinstance(row, list) or len(row) != n:
            raise InputError(f"{where}: row {i} must have length {n}")
        rows.append([parse_rational(x, f"{where}[{i}][{j}]") for j, x in enumerate(row)])
    if symmetric:
        for i in range(n):
            for j in range(i + 1, n):
                if rows[i][j] != rows[j][i]:
                    raise InputError(
                        f"{where}: matrix is not symmetric at ({i},{j}): "
                        f"{rat_str(rows[i][j])} != {rat_str(rows[j][i])}")
    return rows


def zero_matrix(n: int):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]


def is_symmetric(rows) -> bool:
    n = len(rows)
    for i in range(n):
        for j in range(i + 1, n):
            if rows[i][j] != rows[j][i]:
                return False
    return True


def symmetric_psd_evidence(matrix):
    """Exact PSD decision over Q by symmetric Gaussian elimination (Schur).

    Returns (is_psd: bool, evidence: dict).  The matrix is assumed symmetric.
    """
    n = len(matrix)
    A = [row[:] for row in matrix]
    pivots = []
    zero_pivots = []
    for i in range(n):
        diag = A[i][i]
        if diag < 0:
            return False, {
                "failure": "negative_diagonal", "index": i,
                "value": rat_str(diag), "pivots": pivots,
            }
        if diag == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False, {
                        "failure": "zero_diagonal_nonzero_offdiag",
                        "index": i, "other_index": j,
                        "value": rat_str(A[i][j]), "pivots": pivots,
                    }
            # A[i][i] == 0 and row/col i are already zero in the remainder.
            zero_pivots.append(i)
            continue
        pivots.append({"index": i, "pivot": rat_str(diag)})
        inv = Fraction(1, 1) / diag
        # Snapshot the pivot row BEFORE mutating anything: all trailing-row
        # Schur updates must use the original pivot row entries.
        pivot_row = A[i][:]
        for r in range(i + 1, n):
            a = A[r][i]
            if a == 0:
                continue
            factor = a * inv
            row_r = A[r]
            for c in range(i + 1, n):
                v = pivot_row[c]
                if v != 0:
                    row_r[c] -= factor * v
            row_r[i] = Fraction(0)
        for r in range(i + 1, n):
            A[i][r] = Fraction(0)
    return True, {"failure": None, "pivots": pivots,
                  "zero_pivots": zero_pivots, "size": n}


def check_psd_factor(matrix, factor, where: str):
    """Verify an explicit rational PSD factorization of ``matrix``.

    Accepted shapes:
      {"weights": [w_j >= 0], "vectors": [[v_{j,0},...,v_{j,n-1}], ...]}
          proving matrix == sum_j w_j v_j v_j^T
      {"L": [[...]], "D": [d_i >= 0]}
          proving matrix == L diag(D) L^T (L any rational n x n matrix)
    Returns (ok: bool, detail: str).
    """
    n = len(matrix)
    if not isinstance(factor, dict):
        return False, f"{where}: factorization must be an object"
    if "weights" in factor and "vectors" in factor:
        weights = parse_vector(factor["weights"], f"{where}.weights")
        vectors_raw = factor["vectors"]
        if not isinstance(vectors_raw, list) or len(vectors_raw) != len(weights):
            return False, f"{where}: weights/vectors length mismatch"
        if any(w < 0 for w in weights):
            return False, f"{where}: negative weight"
        acc = zero_matrix(n)
        for j, vraw in enumerate(vectors_raw):
            v = parse_vector(vraw, f"{where}.vectors[{j}]", length=n)
            w = weights[j]
            if w == 0:
                continue
            for a in range(n):
                va = v[a]
                if va == 0:
                    continue
                wa = w * va
                for b in range(n):
                    vb = v[b]
                    if vb != 0:
                        acc[a][b] += wa * vb
        for a in range(n):
            for b in range(n):
                if acc[a][b] != matrix[a][b]:
                    return False, (f"{where}: factorization mismatch at ({a},{b}): "
                                   f"{rat_str(acc[a][b])} != {rat_str(matrix[a][b])}")
        return True, f"{where}: verified sum of {len(weights)} weighted rank-one terms"
    if "L" in factor and "D" in factor:
        L = parse_matrix(factor["L"], f"{where}.L", n, symmetric=False)
        D = parse_vector(factor["D"], f"{where}.D", length=n)
        if any(d < 0 for d in D):
            return False, f"{where}: negative D entry"
        acc = zero_matrix(n)
        for a in range(n):
            for b in range(n):
                s = Fraction(0)
                for k in range(n):
                    if D[k] != 0 and L[a][k] != 0 and L[b][k] != 0:
                        s += L[a][k] * D[k] * L[b][k]
                acc[a][b] = s
        for a in range(n):
            for b in range(n):
                if acc[a][b] != matrix[a][b]:
                    return False, (f"{where}: L D L^T mismatch at ({a},{b}): "
                                   f"{rat_str(acc[a][b])} != {rat_str(matrix[a][b])}")
        return True, f"{where}: verified L D L^T with {n} nonnegative D entries"
    return False, f"{where}: unrecognised factorization shape (need weights+vectors or L+D)"


# ---------------------------------------------------------------------------
# System parsing / hashing
# ---------------------------------------------------------------------------

def system_hashes(raw_system: dict) -> dict:
    """Canonical hashes of the raw system object (before rational parsing)."""
    if not isinstance(raw_system, dict):
        raise InputError("system: expected object")
    if "rhs" not in raw_system or "psd_blocks" not in raw_system:
        raise InputError("system: missing rhs or psd_blocks")
    free_vars = raw_system.get("free_variables")
    return {
        "system_sha256": canonical_sha256(raw_system),
        "blocks_sha256": canonical_sha256(raw_system["psd_blocks"]),
        "equations_sha256": canonical_sha256({"rhs": raw_system["rhs"],
                                              "free_variables": free_vars}),
    }


def parse_system(raw, where: str = "system"):
    if not isinstance(raw, dict):
        raise InputError(f"{where}: expected object")
    for key in ("psd_blocks", "rhs", "free_variables"):
        if key not in raw:
            raise InputError(f"{where}: missing required key {key!r}")
    rhs_raw = raw["rhs"]
    if not isinstance(rhs_raw, list) or len(rhs_raw) == 0:
        raise InputError(f"{where}.rhs: must be a non-empty list")
    L = len(rhs_raw)
    rhs = parse_vector(rhs_raw, f"{where}.rhs", length=L)

    free_raw = raw["free_variables"]
    if not isinstance(free_raw, list):
        raise InputError(f"{where}.free_variables: expected list")
    free_vars = []
    free_names = set()
    for i, fv in enumerate(free_raw):
        if not isinstance(fv, dict):
            raise InputError(f"{where}.free_variables[{i}]: expected object")
        name = fv.get("name")
        if not isinstance(name, str) or not name:
            raise InputError(f"{where}.free_variables[{i}].name: non-empty string required")
        if name in free_names:
            raise InputError(f"{where}.free_variables: duplicate name {name!r}")
        free_names.add(name)
        if ("sparse" in fv) and ("coeffs" in fv):
            raise InputError(f"{where}.free_variables[{i}]: give either coeffs or sparse, not both")
        if "sparse" in fv:
            entries_raw = fv["sparse"]
            if not isinstance(entries_raw, list):
                raise InputError(f"{where}.free_variables[{i}].sparse: expected list of [k, rational]")
            fentries = []
            fseen = set()
            for t, ent in enumerate(entries_raw):
                if not isinstance(ent, list) or len(ent) != 2:
                    raise InputError(f"{where}.free_variables[{i}].sparse[{t}]: expected [k, rational]")
                k = ent[0]
                if type(k) is not int or not (0 <= k < L):
                    raise InputError(f"{where}.free_variables[{i}].sparse[{t}]: k must be int in [0,{L})")
                if k in fseen:
                    raise InputError(f"{where}.free_variables[{i}].sparse[{t}]: duplicate k={k}")
                fseen.add(k)
                v = parse_rational(ent[1], f"{where}.free_variables[{i}].sparse[{t}][1]")
                if v != 0:
                    fentries.append((k, v))
            free_vars.append({"name": name, "sparse": True, "entries": fentries})
        else:
            coeffs = parse_vector(fv.get("coeffs"), f"{where}.free_variables[{i}].coeffs", length=L)
            free_vars.append({"name": name, "coeffs": coeffs})

    blocks_raw = raw["psd_blocks"]
    if not isinstance(blocks_raw, list) or len(blocks_raw) == 0:
        raise InputError(f"{where}.psd_blocks: must be a non-empty list")
    blocks = []
    names = set()
    for bi, blk in enumerate(blocks_raw):
        if not isinstance(blk, dict):
            raise InputError(f"{where}.psd_blocks[{bi}]: expected object")
        name = blk.get("name")
        if not isinstance(name, str) or not name:
            raise InputError(f"{where}.psd_blocks[{bi}].name: non-empty string required")
        if name in names:
            raise InputError(f"{where}.psd_blocks: duplicate name {name!r}")
        names.add(name)
        size = blk.get("size")
        if type(size) is not int or size < 1:
            raise InputError(f"{where}.psd_blocks[{bi}].size: positive integer required")
        coeffs_raw = blk.get("constraint_coeffs")
        if not isinstance(coeffs_raw, list) or len(coeffs_raw) != L:
            raise InputError(f"{where}.psd_blocks[{bi}].constraint_coeffs: expected list of length {L}")
        coeffs = []
        for k, cm in enumerate(coeffs_raw):
            coeffs.append(parse_matrix(cm, f"{where}.psd_blocks[{bi}].constraint_coeffs[{k}]",
                                       size, symmetric=True))
        blocks.append({"name": name, "size": size, "constraint_coeffs": coeffs})
    return {"L": L, "rhs": rhs, "blocks": blocks, "free_vars": free_vars}


def format_system_summary(sysd) -> dict:
    return {
        "equations": sysd["L"],
        "psd_blocks": len(sysd["blocks"]),
        "block_names": [b["name"] for b in sysd["blocks"]],
        "block_sizes": {b["name"]: b["size"] for b in sysd["blocks"]},
        "max_block_size": max(b["size"] for b in sysd["blocks"]),
        "free_variables": len(sysd["free_vars"]),
        "total_psd_entries": sum(b["size"] * b["size"] for b in sysd["blocks"]),
    }


# ---------------------------------------------------------------------------
# Checks collector
# ---------------------------------------------------------------------------

class Checks:
    def __init__(self):
        self.items = []

    def add(self, name: str, ok: bool, detail: str = ""):
        self.items.append({"name": name, "ok": bool(ok), "detail": detail})
        return bool(ok)

    def failed(self):
        return [it["name"] for it in self.items if not it["ok"]]

    def all_ok(self):
        return all(it["ok"] for it in self.items)


# ---------------------------------------------------------------------------
# Manifest verification
# ---------------------------------------------------------------------------

def _resolve_ref(base: Path, ref: str) -> Path:
    p = Path(ref)
    if not p.is_absolute():
        p = base / p
    return p


def _load_system_section(manifest, base: Path, chk: Checks, key: str):
    """Load manifest[key] (inline dict or {"path","sha256"}). Returns (raw, info) or (None,None)."""
    section = manifest.get(key)
    if not isinstance(section, dict):
        chk.add(f"{key}.present", False, "missing or not an object")
        return None, None
    if "path" in section:
        if not isinstance(section["path"], str) or not section["path"]:
            chk.add(f"{key}.ref", False, "path must be a non-empty string")
            return None, None
        declared = section.get("sha256")
        if not isinstance(declared, str) or not _HEX64_RE.fullmatch(declared):
            chk.add(f"{key}.sha256", False, "referenced data needs lowercase hex64 sha256")
            return None, None
        path = _resolve_ref(base, section["path"])
        try:
            raw_bytes = path.read_bytes()
        except OSError as exc:
            chk.add(f"{key}.load", False, f"cannot read {section['path']}: {exc}")
            return None, None
        actual = sha256_bytes(raw_bytes)
        if actual != declared:
            chk.add(f"{key}.sha256", False, f"file sha256 mismatch: declared {declared}, actual {actual}")
            return None, None
        chk.add(f"{key}.sha256", True, "referenced file sha256 matches")
        try:
            raw = loads_strict(raw_bytes)
        except InputError as exc:
            chk.add(f"{key}.json", False, str(exc))
            return None, None
        info = {"kind": "reference", "path": section["path"], "file_sha256": actual}
        return raw, info
    # inline system object
    if "sha256" in section and "path" not in section:
        # an inline object that happens to carry a sha256 metadata key is allowed,
        # but declared inline bytes do not exist; ignore it and hash canonically.
        pass
    return section, {"kind": "inline"}


def verify_manifest_obj(obj, path_str: str = "<memory>", base: Path | None = None,
                        raw: bytes | None = None):
    """Verify one already-parsed rational_farkas manifest object."""
    if base is None:
        base = Path.cwd()
    chk = Checks()
    result = {
        "tool": TOOL,
        "version": VERSION,
        "path": path_str,
        "manifest_kind": "rational_farkas",
        "ok": False,
        "accepted": False,
        "checks": chk.items,
        "summary": {},
    }
    try:
        if raw is not None:
            result["manifest_sha256"] = sha256_bytes(raw)
        # ---- shape / required fields -------------------------------------
        if not isinstance(obj, dict):
            chk.add("manifest.object", False, "manifest must be a JSON object")
            return result
        if obj.get("manifest_kind") != "rational_farkas":
            chk.add("manifest.kind", False,
                    f"manifest_kind must be 'rational_farkas', got {obj.get('manifest_kind')!r}")
            return result
        chk.add("manifest.kind", True, "rational_farkas")
        claim_id = obj.get("claim_id")
        if not isinstance(claim_id, str) or not claim_id.strip():
            chk.add("claim_id", False, "non-empty string required")
            return result
        result["claim_id"] = claim_id
        chk.add("claim_id", True, claim_id)
        claim_type = obj.get("claim_type")
        if claim_type not in CLAIM_TYPES:
            chk.add("claim_type", False, f"expected one of {list(CLAIM_TYPES)}, got {claim_type!r}")
            return result
        result["claim_type"] = claim_type
        chk.add("claim_type", True, claim_type)
        if "target" in obj:
            if isinstance(obj["target"], dict):
                result["target"] = obj["target"]
        if "source" in obj:
            if isinstance(obj["source"], dict):
                result["source"] = obj["source"]

        # ---- load full system --------------------------------------------
        raw_system, sys_info = _load_system_section(obj, base, chk, "system")
        if raw_system is None:
            return result
        try:
            hashes = system_hashes(raw_system)
        except InputError as exc:
            chk.add("system.hashable", False, str(exc))
            return result
        result["system_hashes"] = hashes
        result["system_info"] = sys_info
        chk.add("system.hashable", True, hashes["system_sha256"])
        try:
            sysd = parse_system(raw_system, "system")
        except InputError as exc:
            chk.add("system.structure", False, str(exc))
            return result
        chk.add("system.structure", True,
                f"{sysd['L']} equations, {len(sysd['blocks'])} PSD blocks, "
                f"{len(sysd['free_vars'])} free variables")
        result["summary"].update(format_system_summary(sysd))

        # optional reduced system (must hash-match if supplied)
        raw_reduced = None
        if "reduced_system" in obj and obj["reduced_system"] is not None:
            raw_reduced, red_info = _load_system_section(obj, base, chk, "reduced_system")
            if raw_reduced is None:
                return result
            try:
                parse_system(raw_reduced, "reduced_system")
                reduced_hashes = system_hashes(raw_reduced)
            except InputError as exc:
                chk.add("reduced_system.structure", False, str(exc))
                return result
            result["reduced_system_hashes"] = reduced_hashes
            result["reduced_system_info"] = red_info
            chk.add("reduced_system.structure", True, "valid system")

        # ---- reconstruction map + hashes ----------------------------------
        rec = obj.get("reconstruction")
        if not isinstance(rec, dict):
            chk.add("reconstruction.present", False, "reconstruction object required")
            return result
        chk.add("reconstruction.present", True, "")
        for hname in ("system_sha256", "blocks_sha256", "equations_sha256"):
            declared = rec.get(hname)
            if not isinstance(declared, str) or not _HEX64_RE.fullmatch(declared):
                chk.add(f"reconstruction.{hname}", False, "lowercase hex64 sha256 required")
            elif declared != hashes[hname]:
                chk.add(f"reconstruction.{hname}", False,
                        f"hash mismatch: declared {declared}, actual {hashes[hname]}")
            else:
                chk.add(f"reconstruction.{hname}", True, declared)
        if not all(c["ok"] for c in chk.items if c["name"].startswith("reconstruction.")):
            return result
        if raw_reduced is not None:
            declared = rec.get("reduced_system_sha256")
            actual = result["reduced_system_hashes"]["system_sha256"]
            if declared != actual:
                chk.add("reconstruction.reduced_system_sha256", False,
                        f"declared {declared!r} != actual {actual}")
                return result
            chk.add("reconstruction.reduced_system_sha256", True, actual)

        reduced_y = parse_vector(rec.get("reduced_y"), "reconstruction.reduced_y")
        rec_map_raw = rec.get("map")
        if not isinstance(rec_map_raw, list) or len(rec_map_raw) != sysd["L"]:
            chk.add("reconstruction.map", False,
                    f"map must have {sysd['L']} rows (number of full equations)")
            return result
        R = len(reduced_y)
        rec_map = []
        for k, row in enumerate(rec_map_raw):
            rec_map.append(parse_vector(row, f"reconstruction.map[{k}]", length=R))
        chk.add("reconstruction.map", True,
                f"{sysd['L']}x{R} rational matrix, reduced_y length {R}")
        # y_full = map @ reduced_y
        y_full = []
        for k in range(sysd["L"]):
            s = Fraction(0)
            for j in range(R):
                if rec_map[k][j] != 0 and reduced_y[j] != 0:
                    s += rec_map[k][j] * reduced_y[j]
            y_full.append(s)
        result["summary"]["y_full_sha256"] = canonical_sha256(
            {"y_full": [rat_str(v) for v in y_full],
             "reduced_y": [rat_str(v) for v in reduced_y],
             "map": [[rat_str(v) for v in row] for row in rec_map]})

        # ---- certificate ---------------------------------------------------
        cert = obj.get("certificate")
        if not isinstance(cert, dict):
            chk.add("certificate.present", False, "certificate object required")
            return result
        kind = cert.get("kind")
        if kind not in CERT_KINDS:
            chk.add("certificate.kind", False, f"expected one of {list(CERT_KINDS)}, got {kind!r}")
            return result
        result["certificate_kind"] = kind
        chk.add("certificate.kind", True, kind)

        # claim type <-> certificate kind consistency
        if claim_type == "exclusion_certificate":
            pt = chk.add("claim_type_matches_certificate",
                         kind == "infeasibility_farkas",
                         "exclusion_certificate requires infeasibility_farkas")
        elif claim_type == "feasibility_certificate":
            pt = chk.add("claim_type_matches_certificate",
                         kind == "feasibility_primal",
                         "feasibility_certificate requires feasibility_primal")
        else:
            pt = chk.add("claim_type_matches_certificate", True,
                         "diagnostic (never accepted as a certificate)")
        if not pt:
            return result

        if kind == "infeasibility_farkas":
            _verify_infeasibility(sysd, cert, y_full, chk, result, base)
        else:
            _verify_feasibility(sysd, cert, chk, result)

        # ---- final verdict -------------------------------------------------
        if claim_type == "exclusion_certificate" and kind == "infeasibility_farkas":
            result["accepted"] = chk.all_ok()
        elif claim_type == "feasibility_certificate" and kind == "feasibility_primal":
            result["accepted"] = chk.all_ok()
        else:
            result["accepted"] = False
        result["ok"] = chk.all_ok()
        return result
    except InputError as exc:
        chk.add("input_error", False, str(exc))
        result["ok"] = False
        result["accepted"] = False
        result["failed_checks"] = chk.failed()
        return result
    except Exception as exc:  # fail closed, deterministic message
        chk.add("internal_error", False, f"{type(exc).__name__}: {exc}")
        result["ok"] = False
        result["accepted"] = False
        result["failed_checks"] = chk.failed()
        return result


def _verify_infeasibility(sysd, cert, y_full, chk: Checks, result: dict, base: Path):
    L = sysd["L"]
    blocks = sysd["blocks"]
    # optional explicit full y must agree with the reconstruction
    if "y" in cert:
        try:
            y_declared = parse_vector(cert["y"], "certificate.y", length=L)
            same = all(y_declared[k] == y_full[k] for k in range(L))
            chk.add("certificate.y_equals_map_reduced_y", same,
                    "" if same else "certificate.y != map @ reduced_y")
        except InputError as exc:
            chk.add("certificate.y_equals_map_reduced_y", False, str(exc))
    # objective / sign
    obj = Fraction(0)
    for k in range(L):
        if y_full[k] != 0 and sysd["rhs"][k] != 0:
            obj += y_full[k] * sysd["rhs"][k]
    result["summary"]["dual_objective"] = rat_str(obj)
    result["summary"]["margin"] = rat_str(-obj)
    chk.add("farkas.dual_objective_negative", obj < 0,
            f"y.rhs = {rat_str(obj)} (must be strictly < 0)")
    if "claimed_dual_objective" in cert:
        try:
            claimed = parse_rational(cert["claimed_dual_objective"], "certificate.claimed_dual_objective")
            chk.add("farkas.claimed_dual_objective", claimed == obj,
                    f"claimed {rat_str(claimed)} vs exact {rat_str(obj)}")
        except InputError as exc:
            chk.add("farkas.claimed_dual_objective", False, str(exc))
    if "claimed_margin" in cert:
        try:
            claimed = parse_rational(cert["claimed_margin"], "certificate.claimed_margin")
            chk.add("farkas.claimed_margin", claimed == -obj and claimed > 0,
                    f"claimed {rat_str(claimed)} vs exact {rat_str(-obj)}")
        except InputError as exc:
            chk.add("farkas.claimed_margin", False, str(exc))
    # free-variable stationarity
    for fv in sysd["free_vars"]:
        s = Fraction(0)
        if fv.get("sparse"):
            for k, v in fv["entries"]:
                if y_full[k] != 0:
                    s += y_full[k] * v
        else:
            coeffs = fv["coeffs"]
            for k in range(L):
                if y_full[k] != 0 and coeffs[k] != 0:
                    s += y_full[k] * coeffs[k]
        chk.add(f"farkas.free_variable_zero:{fv['name']}", s == 0,
                f"sum_k y_k F_({fv['name']}),k = {rat_str(s)}")
    # PSD blocks
    optional_factors = cert.get("psd_factors")
    if optional_factors is not None and not isinstance(optional_factors, dict):
        chk.add("psd_factors.object", False, "psd_factors must be an object keyed by block name")
        optional_factors = None
    if isinstance(optional_factors, dict):
        extra = sorted(set(optional_factors) - {b["name"] for b in blocks})
        chk.add("psd_factors.keys", not extra, f"unknown block names: {extra}" if extra else "")
    for blk in blocks:
        n = blk["size"]
        name = blk["name"]
        S = zero_matrix(n)
        for k in range(L):
            yk = y_full[k]
            if yk == 0:
                continue
            C = blk["constraint_coeffs"][k]
            if isinstance(C, dict) and C.get("sparse"):
                for (i, j, v) in C["entries"]:
                    S[i][j] += yk * v
                    if i != j:
                        S[j][i] += yk * v
            else:
                for i in range(n):
                    Ci = C[i]
                    Si = S[i]
                    for j in range(i, n):
                        v = Ci[j]
                        if v != 0:
                            Si[j] += yk * v
        # symmetrise the lower triangle explicitly from the upper (should already match)
        for i in range(n):
            for j in range(i + 1, n):
                S[j][i] = S[i][j]
        sym = is_symmetric(S)
        if not sym:
            chk.add(f"psd.block:{name}", False, "slack matrix is not symmetric")
            continue
        psd_ok, evidence = symmetric_psd_evidence(S)
        detail = (f"size {n}: exact Gaussian elimination PSD "
                  f"({len(evidence.get('pivots', []))} positive pivots"
                  + (f", {len(evidence.get('zero_pivots', []))} zero pivots"
                     if evidence.get("zero_pivots") else "") + ")")
        if not psd_ok:
            detail = ("exact Gaussian elimination found non-PSD: "
                      + json.dumps(evidence, sort_keys=True))
        chk.add(f"psd.block:{name}", psd_ok, detail)
        if isinstance(optional_factors, dict) and name in optional_factors:
            try:
                f_ok, f_detail = check_psd_factor(S, optional_factors[name],
                                                  f"psd_factors[{name!r}]")
            except InputError as exc:
                f_ok, f_detail = False, str(exc)
            chk.add(f"psd.factor:{name}", f_ok, f_detail)
    if isinstance(optional_factors, dict):
        missing = sorted({b["name"] for b in blocks} - set(optional_factors))
        if missing:
            chk.add("psd_factors.complete", False, f"missing blocks: {missing}")
        else:
            chk.add("psd_factors.complete", True, "all blocks factored")
    result["summary"]["psd_blocks_verified"] = len(blocks)


def _verify_feasibility(sysd, cert, chk: Checks, result: dict):
    L = sysd["L"]
    blocks = sysd["blocks"]
    cert_blocks = cert.get("blocks")
    if not isinstance(cert_blocks, dict):
        chk.add("primal.blocks", False, "certificate.blocks must be an object keyed by block name")
        return
    names = {b["name"] for b in blocks}
    if set(cert_blocks) != names:
        chk.add("primal.block_keys", False,
                f"block names must be exactly {sorted(names)}, got {sorted(cert_blocks)}")
        return
    chk.add("primal.block_keys", True, f"{len(names)} blocks")
    X = {}
    for blk in blocks:
        name = blk["name"]
        n = blk["size"]
        try:
            mat = parse_matrix(cert_blocks[name], f"certificate.blocks[{name!r}]", n, symmetric=True)
        except InputError as exc:
            chk.add(f"primal.psd:{name}", False, str(exc))
            return
        if isinstance(mat, dict) and mat.get("sparse"):
            dense = zero_matrix(n)
            for (i, j, v) in mat["entries"]:
                dense[i][j] = v
                dense[j][i] = v
            mat = dense
        psd_ok, evidence = symmetric_psd_evidence(mat)
        chk.add(f"primal.psd:{name}", psd_ok,
                "exact PSD" if psd_ok else "non-PSD: " + json.dumps(evidence, sort_keys=True))
        X[name] = mat
    # free variables
    nfv = len(sysd["free_vars"])
    fv_vals = cert.get("free_values", [])
    try:
        if not isinstance(fv_vals, list):
            raise InputError("certificate.free_values must be a list")
        z = parse_vector(fv_vals, "certificate.free_values", length=nfv)
    except InputError as exc:
        chk.add("primal.free_values", False, str(exc))
        return
    chk.add("primal.free_values", True, f"{nfv} values")
    # equations: accumulate block contributions per equation (sparse-aware)
    lhs_vec = [Fraction(0) for _ in range(L)]
    for blk in blocks:
        name = blk["name"]
        n = blk["size"]
        Xk = X[name]
        coeffs = blk["constraint_coeffs"]
        for k in range(L):
            C = coeffs[k]
            if isinstance(C, dict) and C.get("sparse"):
                if not C["entries"]:
                    continue
                acc = Fraction(0)
                for (i, j, v) in C["entries"]:
                    xv = Xk[i][j]
                    if xv != 0:
                        acc += (v * xv) if i == j else (2 * v * xv)
                if acc != 0:
                    lhs_vec[k] += acc
            else:
                acc = Fraction(0)
                for i in range(n):
                    Ci = C[i]
                    Xi = Xk[i]
                    for j in range(n):
                        v = Ci[j]
                        if v != 0 and Xi[j] != 0:
                            acc += v * Xi[j]
                if acc != 0:
                    lhs_vec[k] += acc
    for vi, fv in enumerate(sysd["free_vars"]):
        zi = z[vi]
        if zi == 0:
            continue
        if fv.get("sparse"):
            for k, v in fv["entries"]:
                lhs_vec[k] += zi * v
        else:
            coeffs = fv["coeffs"]
            for k in range(L):
                if coeffs[k] != 0:
                    lhs_vec[k] += zi * coeffs[k]
    for k in range(L):
        s = lhs_vec[k]
        ok = s == sysd["rhs"][k]
        chk.add(f"primal.equation:{k}", ok,
                f"lhs {rat_str(s)} vs rhs {rat_str(sysd['rhs'][k])}")
    result["summary"]["primal_blocks_verified"] = len(blocks)


# ---------------------------------------------------------------------------
# Discovery / CLI batch
# ---------------------------------------------------------------------------

def verify_manifest_file(path: Path, display: str | None = None):
    path = Path(path)
    disp = display or str(path)
    try:
        raw = path.read_bytes()
        obj = loads_strict(raw)
    except (OSError, InputError) as exc:
        res = {
            "tool": TOOL, "version": VERSION, "path": disp,
            "manifest_kind": "rational_farkas", "ok": False, "accepted": False,
            "checks": [{"name": "load", "ok": False, "detail": str(exc)}],
            "failed_checks": ["load"], "summary": {},
        }
        return res
    res = verify_manifest_obj(obj, disp, base=path.parent, raw=raw)
    res.setdefault("failed_checks", [c["name"] for c in res["checks"] if not c["ok"]])
    return res


def verify_paths(witness_paths, manifest_paths, scan_dirs, rerun_lean=False,
                 authorize_pod_scan=False):
    results = []
    discovery = {"explicit_manifests": [], "scan_dirs": [], "scanned_json_files": 0,
                 "discovered_manifests": 0, "skipped_json_files": 0}
    for p in manifest_paths or []:
        mp = Path(p)
        res = verify_manifest_file(mp, str(mp))
        results.append(res)
        discovery["explicit_manifests"].append(str(mp))
    for d in scan_dirs or []:
        dp = Path(d)
        info = {"dir": str(dp), "manifest_files": []}
        if not dp.is_dir():
            info["error"] = "not a directory"
            discovery.setdefault("errors", []).append(
                {"dir": str(dp), "error": "not a directory"})
            discovery["scan_dirs"].append(info)
            continue
        for p in sorted(dp.rglob("*.json")):
            discovery["scanned_json_files"] += 1
            try:
                raw = p.read_bytes()
                obj = loads_strict(raw)
            except (OSError, InputError):
                discovery["skipped_json_files"] += 1
                continue
            if isinstance(obj, dict) and obj.get("manifest_kind") == "rational_farkas":
                res = verify_manifest_file(p, str(p))
                results.append(res)
                info["manifest_files"].append(str(p))
                discovery["discovered_manifests"] += 1
            else:
                discovery["skipped_json_files"] += 1
        discovery["scan_dirs"].append(info)
    return results, discovery


# ---------------------------------------------------------------------------
# Schema
# ---------------------------------------------------------------------------

def schema_document():
    return {
        "tool": TOOL,
        "version": VERSION,
        "cli": {
            "--selftest": "run deterministic exact positive + intentional-failure fixtures",
            "--manifest PATH": "verify one rational_farkas manifest (repeatable)",
            "--scan-dir DIR": "recursively discover rational_farkas manifests (repeatable)",
            "--hash-system FILE": "print canonical system/blocks/equations SHA-256 hashes of a system JSON file",
            "--json-out PATH": "also write the JSON report to PATH",
            "--schema": "print this interface document and exit",
        },
        "arithmetic": {
            "rational_encoding": "JSON integer (not bool) or string matching ^[+-]?[0-9]+(/[0-9]+)?$ with positive denominator; floats/exponents/NaN/Inf rejected",
            "psd_decision": "exact rational symmetric Gaussian elimination (Schur complement / LDL^T congruence); optional explicit rational factorization also checked exactly",
            "no_floats_in_certificate": True,
            "no_arbitrary_resource_limits": True,
        },
        "manifest_format": {
            "manifest_kind": "rational_farkas",
            "required_top_level": ["manifest_kind", "claim_id", "claim_type", "system",
                                   "certificate", "reconstruction"],
            "claim_type": {
                "exclusion_certificate": "accepted iff infeasibility_farkas certificate verifies",
                "feasibility_certificate": "accepted iff feasibility_primal certificate verifies",
                "diagnostic": "ok reflects algebra validity, accepted always false",
            },
            "system": {
                "inline_or_reference": "inline object, or {'path': 'system.json', 'sha256': '<raw file sha256 hex64>'}",
                "fields": {
                    "psd_blocks": "[{'name': str, 'size': n, 'constraint_coeffs': [C_0, ..., C_{L-1}]}] with symmetric n x n rational C_k; each C_k may be a dense n x n list OR (symmetric only) {'sparse': [[i, j, rational], ...]} with 0 <= i <= j < n, no duplicate (i,j), unspecified entries zero, entry sets M[i][j]=M[j][i]",
                    "rhs": "[b_0, ..., b_{L-1}] rationals, non-empty",
                    "free_variables": "[{'name': str, 'coeffs': [F_0, ..., F_{L-1}]}] or [{'name': str, 'sparse': [[k, rational], ...]}] (may be [])",
                },
                "equations": "sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k for k=0..L-1; <C,X> = sum_{i,j} C_ij X_ij",
            },
            "reconstruction": {
                "required_fields": ["map", "reduced_y", "system_sha256", "blocks_sha256",
                                    "equations_sha256"],
                "map": "L_full x R rational matrix mapping reduced multipliers to full multipliers: y_full = map @ reduced_y",
                "reduced_y": "length-R rational vector",
                "system_sha256": "sha256(canonical_json(system object))",
                "blocks_sha256": "sha256(canonical_json(system.psd_blocks))",
                "equations_sha256": "sha256(canonical_json({'rhs': system.rhs, 'free_variables': system.free_variables}))",
                "reduced_system_sha256": "optional, required if reduced_system is present",
                "identity_case": "unreduced system: map = identity_L, reduced_y = y",
                "canonical_json": "json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True, allow_nan=False).encode('utf-8')",
            },
            "certificate_infeasibility_farkas": {
                "kind": "infeasibility_farkas",
                "required": ["kind"],
                "optional": ["y (must equal map @ reduced_y)", "claimed_dual_objective (must equal y.rhs)",
                             "claimed_margin (must equal -y.rhs)", "psd_factors"],
                "acceptance": "S_b = sum_k y_k C_{b,k} PSD exactly for every block b; sum_k y_k F_{v,k} = 0 for every free variable; y.rhs < 0 strictly",
                "psd_factors": "{block_name: {'weights': [w_j >= 0], 'vectors': [[...], ...]}} or {block_name: {'L': [[...]], 'D': [d_i >= 0]}} proving S_b = sum_j w_j v_j v_j^T or L diag(D) L^T; if present must cover all blocks and match S_b exactly",
            },
            "certificate_feasibility_primal": {
                "kind": "feasibility_primal",
                "required": ["kind", "blocks"],
                "optional": ["free_values (list of rationals, length = number of free variables; default [])"],
                "blocks": "{block_name: symmetric rational PSD matrix X_b matching system.block_sizes}",
                "acceptance": "every block PSD exactly and every linear equation satisfied exactly",
            },
        },
        "result_fields": {
            "ok": "all checks passed (algebra valid, hashes valid, certificate valid for its kind)",
            "accepted": "ok AND claim_type matches certificate kind (exclusion_certificate / feasibility_certificate)",
            "checks": "list of {'name', 'ok', 'detail'}",
            "summary": "exact dual objective/margin strings and structural counts",
            "system_hashes": "canonical hashes of the system object",
            "manifest_sha256": "raw manifest bytes sha256 when read from file",
        },
    }


# ---------------------------------------------------------------------------
# Self-tests
# ---------------------------------------------------------------------------

def _mk_system(blocks, rhs, free_vars=None):
    return {"psd_blocks": blocks, "rhs": rhs,
            "free_variables": free_vars if free_vars is not None else []}


def _block(name, size, coeffs):
    return {"name": name, "size": size, "constraint_coeffs": coeffs}


def _reconstruction(system, map_rows, reduced_y, **overrides):
    hs = system_hashes(system)
    rec = {
        "map": map_rows,
        "reduced_y": reduced_y,
        "system_sha256": hs["system_sha256"],
        "blocks_sha256": hs["blocks_sha256"],
        "equations_sha256": hs["equations_sha256"],
    }
    rec.update(overrides)
    return rec


def _manifest(claim_id, claim_type, system, cert, rec, **extra):
    obj = {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
        "claim_type": claim_type,
        "system": system,
        "certificate": cert,
        "reconstruction": rec,
    }
    obj.update(extra)
    return obj


def _toy_infeasible():
    """-x = 1 with x a 1x1 PSD block -> infeasible (x >= 0)."""
    system = _mk_system([_block("x", 1, [[[-1]]])], [1])
    cert = {"kind": "infeasibility_farkas", "claimed_dual_objective": "-1", "claimed_margin": "1"}
    rec = _reconstruction(system, [[1]], [-1])
    return system, cert, rec


def _toy_feasible():
    """x + s = 3 with x,s 1x1 PSD -> feasible (x=3,s=0)."""
    system = _mk_system(
        [_block("x", 1, [[[1]]]), _block("s", 1, [[[1]]])], [3])
    cert = {"kind": "feasibility_primal", "blocks": {"x": [[3]], "s": [[0]]}}
    rec = _reconstruction(system, [[1]], [0])
    return system, cert, rec


def _psd_2x2(entries):
    return [[entries[0], entries[1]], [entries[1], entries[2]]]


def run_selftest():
    cases = []

    def add_case(name, expected_ok, expected_accepted, manifest=None, raw_text=None):
        cases.append({"name": name, "expected_ok": expected_ok,
                      "expected_accepted": expected_accepted,
                      "manifest": manifest, "raw_text": raw_text})

    # --- direct rational parser tests ---------------------------------------
    rp = []
    for val, expect in [(3, "3"), ("-7/3", "-7/3"), ("+5", "5"), ("0", "0")]:
        try:
            got = rat_str(parse_rational(val, "t"))
            rp.append({"value": repr(val), "ok": got == expect, "got": got})
        except Exception as exc:
            rp.append({"value": repr(val), "ok": False, "error": str(exc)})
    for val in [1.5, True, None, "1.5", "1/0", "1/-2", "1e3", "", " 1", "1 ", "abc"]:
        try:
            got = parse_rational(val, "t")
            rp.append({"value": repr(val), "ok": False, "got": rat_str(got)})
        except InputError:
            rp.append({"value": repr(val), "ok": True, "rejected": True})
    rational_tests_ok = all(x["ok"] for x in rp)

    # --- direct PSD tests ---------------------------------------------------
    psd_cases = [
        ("pd2", _psd_2x2([2, 1, 2]), True),
        ("psd_singular", _psd_2x2([1, 1, 1]), True),
        ("zero", [[0, 0], [0, 0]], True),
        ("indef", _psd_2x2([1, 2, 1]), False),
        ("negdiag", [[-1, 0], [0, 1]], False),
        ("zero_diag_nonzero_row", _psd_2x2([0, 1, 1]), False),
        ("psd3_rank1", [[1, 2, 3], [2, 4, 6], [3, 6, 9]], True),
        ("indef3", [[2, 0, 0], [0, -1, 0], [0, 0, 1]], False),
        # Regression matrices for the v1.0.0 pivot-row mutation bug.
        ("indef3_pivot_row_bug_a", [[1, 1, 1], [1, 2, 0], [1, 0, 1]], False),
        ("psd3_rank2_regression_a", [[1, 1, 1], [1, 2, 2], [1, 2, 2]], True),
        ("psd3_rank2_regression_b", [[2, 1, 1], [1, 1, 1], [1, 1, 1]], True),
        ("indef3_pivot_row_bug_b", [[2, 1, 2], [1, 2, 0], [2, 0, 2]], False),
        ("indef3_pivot_row_bug_c", [[1, 1, -1], [1, 2, 0], [-1, 0, 1]], False),
        ("psd3_zero_middle_pivot", [[1, 0, 0], [0, 0, 0], [0, 0, 2]], True),
        ("indef3_zero_middle_pivot", [[1, 0, 0], [0, 0, 1], [0, 1, 0]], False),
    ]
    psd_tests = []
    for name, mat, expect in psd_cases:
        ok, ev = symmetric_psd_evidence(mat)
        psd_tests.append({"name": name, "ok": ok == expect,
                          "got": ok, "expected": expect})
    psd_tests_ok = all(x["ok"] for x in psd_tests)

    # Exhaustive exact 3x3 cross-check: elimination vs Sylvester principal-minor
    # criterion (all 1x1, 2x2 and 3x3 principal minors nonnegative).
    def _det3(M):
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))

    def _minors_psd_3x3(M):
        for i in range(3):
            if M[i][i] < 0:
                return False
        for i, j in ((0, 1), (0, 2), (1, 2)):
            if M[i][i] * M[j][j] - M[i][j] * M[j][i] < 0:
                return False
        return _det3(M) >= 0

    exhaustive_mismatch = []
    exhaustive_total = 0
    for vals in itertools.product((-1, 0, 1), repeat=6):
        exhaustive_total += 1
        M = [[vals[0], vals[1], vals[2]],
             [vals[1], vals[3], vals[4]],
             [vals[2], vals[4], vals[5]]]
        expected = _minors_psd_3x3(M)
        got, _ev = symmetric_psd_evidence(M)
        if got != expected:
            exhaustive_mismatch.append({"matrix": [list(r) for r in M],
                                        "expected": expected, "got": got})
    exhaustive_ok = not exhaustive_mismatch

    # --- manifest accept cases ---------------------------------------------
    system, cert, rec = _toy_infeasible()
    add_case("farkas.infeasible.valid", True, True,
             _manifest("t1", "exclusion_certificate", system, cert, rec))

    # reduced map: two identical constraints -x = 1; y_red=-1, map=(1,1)^T
    system2 = _mk_system([_block("x", 1, [[[-1]], [[-1]]])], [1, 1])
    rec2 = _reconstruction(system2, [[1], [1]], [-1])
    add_case("farkas.reduced_map.valid", True, True,
             _manifest("t2", "exclusion_certificate", system2,
                       {"kind": "infeasibility_farkas"}, rec2))

    # with explicit PSD factorization S = 1 = 1 * [1]^2
    system3 = _mk_system([_block("x", 1, [[[-1]]])], [1])
    cert3 = {"kind": "infeasibility_farkas",
             "psd_factors": {"x": {"weights": ["1"], "vectors": [["1"]]}}}
    add_case("farkas.psd_factor_weights.valid", True, True,
             _manifest("t3", "exclusion_certificate", system3, cert3,
                       _reconstruction(system3, [[1]], [-1])))

    # LDL^T factor: S=2 = [1] * [2] * [1]^T
    system3b = _mk_system([_block("x", 1, [[[-2]]])], [1])
    cert3b = {"kind": "infeasibility_farkas",
              "psd_factors": {"x": {"L": [[1]], "D": [2]}}}
    add_case("farkas.psd_factor_ldl.valid", True, True,
             _manifest("t3b", "exclusion_certificate", system3b, cert3b,
                       _reconstruction(system3b, [[1]], [-1])))

    # 2x2 PSD block with positive semidefinite slack
    # constraint: -<[[1,0],[0,1]], X> = 1 -> infeasible; y=-1 -> S=I
    C = [[-1, 0], [0, -1]]
    system4 = _mk_system([_block("X", 2, [C])], [1])
    add_case("farkas.psd_block_2x2.valid", True, True,
             _manifest("t4", "exclusion_certificate", system4,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system4, [[1]], [-1])))

    # feasible primal
    system5, cert5, rec5 = _toy_feasible()
    add_case("feasibility.primal.valid", True, True,
             _manifest("t5", "feasibility_certificate", system5, cert5, rec5))

    # diagnostic valid algebra -> ok true, accepted false
    add_case("diagnostic.valid.not_accepted", True, False,
             _manifest("t6", "diagnostic", system, cert, rec))

    # feasibility with free variable: -x + z = 1, z free -> feasible x=0,z=1
    system7 = _mk_system([_block("x", 1, [[[-1]]])], [1],
                         free_vars=[{"name": "z", "coeffs": [1]}])
    cert7 = {"kind": "feasibility_primal", "blocks": {"x": [[0]]}, "free_values": [1]}
    add_case("feasibility.free_variable.valid", True, True,
             _manifest("t7", "feasibility_certificate", system7, cert7,
                       _reconstruction(system7, [[1]], [0])))

    # --- manifest reject cases ---------------------------------------------
    # zero / positive dual objective: y=+1 gives S=-1 not PSD; y=0 gives obj=0
    add_case("farkas.zero_multiplier.rejected", False, False,
             _manifest("r1", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas"}, _reconstruction(system, [[1]], [0])))
    # wrong sign y=+1 on constraint x = 1 (C=+1): S=1 PSD but obj=+1 >0 -> reject
    system_pos = _mk_system([_block("x", 1, [[[1]]])], [1])
    add_case("farkas.positive_objective.rejected", False, False,
             _manifest("r2", "exclusion_certificate", system_pos,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_pos, [[1]], [1])))
    # S not PSD: y=-1 on C=+1 gives S=-1
    add_case("farkas.non_psd_slack.rejected", False, False,
             _manifest("r3", "exclusion_certificate", system_pos,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_pos, [[1]], [-1])))
    # free variable stationarity violation: -x + z = 1, y=-1 => F coeff = -1 != 0
    system_fv = _mk_system([_block("x", 1, [[[-1]]])], [1],
                           free_vars=[{"name": "z", "coeffs": [1]}])
    add_case("farkas.free_variable_not_stationary.rejected", False, False,
             _manifest("r4", "exclusion_certificate", system_fv,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_fv, [[1]], [-1])))
    # claimed dual objective mismatch
    add_case("farkas.claimed_objective_mismatch.rejected", False, False,
             _manifest("r5", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas", "claimed_dual_objective": "-2"},
                       _reconstruction(system, [[1]], [-1])))
    # claimed margin mismatch
    add_case("farkas.claimed_margin_mismatch.rejected", False, False,
             _manifest("r6", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas", "claimed_margin": "2"},
                       _reconstruction(system, [[1]], [-1])))
    # explicit y that disagrees with map @ reduced_y
    add_case("farkas.full_y_mismatch.rejected", False, False,
             _manifest("r7", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas", "y": [1]},
                       _reconstruction(system, [[1]], [-1])))
    # explicit y agreeing is accepted
    add_case("farkas.full_y_agrees.valid", True, True,
             _manifest("r7b", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas", "y": [-1]},
                       _reconstruction(system, [[1]], [-1])))
    # wrong PSD factor
    add_case("farkas.wrong_psd_factor.rejected", False, False,
             _manifest("r8", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas",
                        "psd_factors": {"x": {"weights": ["1"], "vectors": [["2"]]}}},
                       _reconstruction(system, [[1]], [-1])))
    # negative weight factor
    add_case("farkas.negative_weight_factor.rejected", False, False,
             _manifest("r9", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas",
                        "psd_factors": {"x": {"weights": ["-1"], "vectors": [["1"]]}}},
                       _reconstruction(system, [[1]], [-1])))
    # incomplete psd_factors
    system_multi = _mk_system([_block("x", 1, [[[-1]]]), _block("q", 1, [[[[-1]]]])], [1])
    add_case("farkas.incomplete_psd_factors.rejected", False, False,
             _manifest("r10", "exclusion_certificate", system_multi,
                       {"kind": "infeasibility_farkas",
                        "psd_factors": {"x": {"weights": ["1"], "vectors": [["1"]]}}},
                       _reconstruction(system_multi, [[1]], [-1])))
    # hashes wrong
    rec_bad = _reconstruction(system, [[1]], [-1])
    rec_bad["blocks_sha256"] = "0" * 64
    add_case("reconstruction.blocks_hash_mismatch.rejected", False, False,
             _manifest("r11", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas"}, rec_bad))
    rec_bad2 = _reconstruction(system, [[1]], [-1])
    rec_bad2["system_sha256"] = "f" * 64
    add_case("reconstruction.system_hash_mismatch.rejected", False, False,
             _manifest("r12", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas"}, rec_bad2))
    rec_bad3 = _reconstruction(system, [[1]], [-1])
    rec_bad3["equations_sha256"] = "a" * 64
    add_case("reconstruction.equations_hash_mismatch.rejected", False, False,
             _manifest("r13", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas"}, rec_bad3))
    # map dimension wrong
    add_case("reconstruction.map_row_mismatch.rejected", False, False,
             _manifest("r14", "exclusion_certificate", system,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system, [[1], [0]], [-1])))
    # missing reconstruction
    m = _manifest("r15", "exclusion_certificate", system, cert, rec)
    del m["reconstruction"]
    add_case("reconstruction.missing.rejected", False, False, m)
    # non-symmetric C matrix
    system_ns = _mk_system([_block("x", 2, [[[-1, 1], [0, -1]]])], [1])
    add_case("system.non_symmetric_matrix.rejected", False, False,
             _manifest("r16", "exclusion_certificate", system_ns,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_ns, [[1]], [-1])))
    # float in matrix
    system_float = _mk_system([_block("x", 1, [[[-1.0]]])], [1])
    add_case("system.float_rejected", False, False,
             _manifest("r17", "exclusion_certificate", system_float,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_float, [[1]], [-1])))
    # negative denominator string
    system_negden = _mk_system([_block("x", 1, [[["-1/-2"]]])], [1])
    add_case("system.negative_denominator_rejected", False, False,
             _manifest("r18", "exclusion_certificate", system_negden,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_negden, [[1]], [-1])))
    # claim_type mismatch
    add_case("claim_type.mismatch.rejected", False, False,
             _manifest("r19", "exclusion_certificate", system5, cert5, rec5))
    # feasibility primal wrong (x=4 with x+s=3)
    add_case("feasibility.wrong_value.rejected", False, False,
             _manifest("r20", "feasibility_certificate", system5,
                       {"kind": "feasibility_primal", "blocks": {"x": [[4]], "s": [[0]]}}, rec5))
    # feasibility primal non-PSD block: x=-1,s=4 gives x+s=3 but x indefinite
    add_case("feasibility.non_psd_block.rejected", False, False,
             _manifest("r21", "feasibility_certificate", system5,
                       {"kind": "feasibility_primal", "blocks": {"x": [[-1]], "s": [[4]]}}, rec5))
    # unknown claim_type
    add_case("claim_type.unknown.rejected", False, False,
             _manifest("r22", "theorem", system, cert, rec))
    # empty rhs
    system_empty = _mk_system([_block("x", 1, [])], [])
    add_case("system.empty_equations.rejected", False, False,
             _manifest("r23", "exclusion_certificate", system_empty,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_empty, [], [])))
    # duplicate block names
    system_dup = _mk_system([_block("x", 1, [[[-1]]]), _block("x", 1, [[[-1]]])], [1])
    add_case("system.duplicate_block.rejected", False, False,
             _manifest("r24", "exclusion_certificate", system_dup,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_dup, [[1]], [-1])))
    # bool as integer
    system_bool = _mk_system([_block("x", 1, [[[-1]]])], [True])
    add_case("system.bool_rhs_rejected", False, False,
             _manifest("r25", "exclusion_certificate", system_bool,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(system_bool, [[1]], [-1])))
    # --- v1.0.1 PSD regression cases through the full manifest path -------
    S_indef = [[1, 1, 1], [1, 2, 0], [1, 0, 1]]
    sys_indef = _mk_system([_block("X", 3, [S_indef])], [-1])
    add_case("psd.indefinite_3x3_not_accepted.rejected", False, False,
             _manifest("r26", "exclusion_certificate", sys_indef,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(sys_indef, [[1]], [1])))
    S_rank2_a = [[1, 1, 1], [1, 2, 2], [1, 2, 2]]
    C_rank2_a = [[-v for v in row] for row in S_rank2_a]
    sys_rank2_a = _mk_system([_block("X", 3, [C_rank2_a])], [1])
    add_case("psd.singular_3x3_farkas.valid", True, True,
             _manifest("r27", "exclusion_certificate", sys_rank2_a,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(sys_rank2_a, [[1]], [-1])))
    S_rank2_b = [[2, 1, 1], [1, 1, 1], [1, 1, 1]]
    C_rank2_b = [[-v for v in row] for row in S_rank2_b]
    sys_rank2_b = _mk_system([_block("X", 3, [C_rank2_b])], [1])
    add_case("psd.singular_3x3_farkas_b.valid", True, True,
             _manifest("r28", "exclusion_certificate", sys_rank2_b,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(sys_rank2_b, [[1]], [-1])))
    # sparse symmetric coefficient encoding: C = -diag(1,2), y=-1 -> S=diag(1,2)
    sys_sparse = _mk_system([_block("X", 2, [{"sparse": [[0, 0, -1], [1, 1, -2]]}])], [1])
    add_case("sparse.coeff_encoding.valid", True, True,
             _manifest("r29", "exclusion_certificate", sys_sparse,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(sys_sparse, [[1]], [-1])))
    sys_sparse_dup = _mk_system([_block("X", 2, [{"sparse": [[0, 0, -1], [0, 0, -1]]}])], [1])
    add_case("sparse.duplicate_entry.rejected", False, False,
             _manifest("r30", "exclusion_certificate", sys_sparse_dup,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(sys_sparse_dup, [[1]], [-1])))
    sys_sparse_low = _mk_system([_block("X", 2, [{"sparse": [[1, 0, -1]]}])], [1])
    add_case("sparse.lower_triangle_rejected", False, False,
             _manifest("r31", "exclusion_certificate", sys_sparse_low,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(sys_sparse_low, [[1]], [-1])))
    # sparse free-variable coefficients: -x + z = 1, z free; y=-1 stationary requires z coeff 0
    sys_fv_sparse_ok = _mk_system([_block("x", 1, [[[-1]]])], [1],
                                   free_vars=[{"name": "z", "sparse": []}])
    add_case("farkas.sparse_free_variable_zero_coeff.valid", True, True,
             _manifest("r32", "exclusion_certificate", sys_fv_sparse_ok,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(sys_fv_sparse_ok, [[1]], [-1])))
    sys_fv_sparse_bad = _mk_system([_block("x", 1, [[[-1]]])], [1],
                                    free_vars=[{"name": "z", "sparse": [[0, 1]]}])
    add_case("farkas.sparse_free_variable_nonstationary.rejected", False, False,
             _manifest("r33", "exclusion_certificate", sys_fv_sparse_bad,
                       {"kind": "infeasibility_farkas"},
                       _reconstruction(sys_fv_sparse_bad, [[1]], [-1])))
    sys_fv_sparse_feas = _mk_system([_block("x", 1, [[[-1]]])], [1],
                                     free_vars=[{"name": "z", "sparse": [[0, 1]]}])
    add_case("feasibility.sparse_free_variable.valid", True, True,
             _manifest("r34", "feasibility_certificate", sys_fv_sparse_feas,
                       {"kind": "feasibility_primal", "blocks": {"x": [[0]]},
                        "free_values": [1]},
                       _reconstruction(sys_fv_sparse_feas, [[1]], [0])))
    # raw-text malformed (duplicate key, NaN)
    add_case("raw.duplicate_key.rejected", False, False,
             raw_text='{"manifest_kind":"rational_farkas","manifest_kind":"rational_farkas"}')
    add_case("raw.nan.rejected", False, False,
             raw_text='{"manifest_kind":"rational_farkas","x":NaN}')
    add_case("raw.malformed.rejected", False, False, raw_text='{not json')
    add_case("raw.not_object.rejected", False, False, raw_text='[1,2,3]')

    results = []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for case in cases:
            p = tmp / (case["name"].replace("/", "_") + ".json")
            if case["raw_text"] is not None:
                p.write_text(case["raw_text"], encoding="utf-8")
            else:
                p.write_text(json.dumps(case["manifest"], sort_keys=True), encoding="utf-8")
            res = verify_manifest_file(p, case["name"])
            got_ok = bool(res.get("ok"))
            got_acc = bool(res.get("accepted"))
            matched = (got_ok == case["expected_ok"] and got_acc == case["expected_accepted"])
            results.append({
                "name": case["name"], "expected_ok": case["expected_ok"],
                "actual_ok": got_ok, "expected_accepted": case["expected_accepted"],
                "actual_accepted": got_acc, "matched": matched,
                "failed_checks": res.get("failed_checks", []),
            })

        # external reference system: manifest points at system file with sha256
        sys_file = tmp / "ext_system.json"
        ext_system = _toy_infeasible()[0]
        sys_bytes = json.dumps(ext_system, sort_keys=True).encode("utf-8")
        sys_file.write_bytes(sys_bytes)
        ext_manifest = {
            "manifest_kind": "rational_farkas", "claim_id": "ext1",
            "claim_type": "exclusion_certificate",
            "system": {"path": "ext_system.json", "sha256": sha256_bytes(sys_bytes)},
            "certificate": {"kind": "infeasibility_farkas"},
            "reconstruction": _reconstruction(ext_system, [[1]], [-1]),
        }
        p = tmp / "ext_manifest.json"
        p.write_text(json.dumps(ext_manifest, sort_keys=True), encoding="utf-8")
        res = verify_manifest_file(p, "external.ref.valid")
        results.append({"name": "external.ref.valid", "expected_ok": True,
                        "actual_ok": bool(res.get("ok")), "expected_accepted": True,
                        "actual_accepted": bool(res.get("accepted")),
                        "matched": bool(res.get("ok")) and bool(res.get("accepted")),
                        "failed_checks": res.get("failed_checks", [])})
        # tampered referenced file hash
        ext_bad = json.loads(json.dumps(ext_manifest))
        ext_bad["system"]["sha256"] = "0" * 64
        p2 = tmp / "ext_manifest_bad.json"
        p2.write_text(json.dumps(ext_bad, sort_keys=True), encoding="utf-8")
        res = verify_manifest_file(p2, "external.ref.bad_sha")
        results.append({"name": "external.ref.bad_sha", "expected_ok": False,
                        "actual_ok": bool(res.get("ok")), "expected_accepted": False,
                        "actual_accepted": bool(res.get("accepted")),
                        "matched": (not res.get("ok")) and (not res.get("accepted")),
                        "failed_checks": res.get("failed_checks", [])})
        # missing referenced file
        ext_missing = json.loads(json.dumps(ext_manifest))
        ext_missing["system"]["path"] = "does_not_exist.json"
        p3 = tmp / "ext_manifest_missing.json"
        p3.write_text(json.dumps(ext_missing, sort_keys=True), encoding="utf-8")
        res = verify_manifest_file(p3, "external.ref.missing_file")
        results.append({"name": "external.ref.missing_file", "expected_ok": False,
                        "actual_ok": bool(res.get("ok")), "expected_accepted": False,
                        "actual_accepted": bool(res.get("accepted")),
                        "matched": (not res.get("ok")) and (not res.get("accepted")),
                        "failed_checks": res.get("failed_checks", [])})

    matched_count = sum(1 for r in results if r["matched"])
    total = len(results)
    all_ok = ((matched_count == total) and rational_tests_ok and psd_tests_ok
              and exhaustive_ok)
    return {
        "ok": all_ok,
        "total": total,
        "passed": matched_count,
        "failed": total - matched_count,
        "rational_parser_tests_ok": rational_tests_ok,
        "rational_parser_tests": rp,
        "psd_decision_tests_ok": psd_tests_ok,
        "psd_decision_tests": psd_tests,
        "exhaustive_3x3_tests_ok": exhaustive_ok,
        "exhaustive_3x3_total": exhaustive_total,
        "exhaustive_3x3_mismatches": exhaustive_mismatch,
        "cases": results,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog=TOOL,
        description="Standalone exact rational PSD/Farkas certificate verifier (no floats).",
    )
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--manifest", action="append", default=[], metavar="PATH")
    parser.add_argument("--scan-dir", action="append", default=[], metavar="DIR")
    parser.add_argument("--hash-system", default=None, metavar="FILE")
    parser.add_argument("--json-out", default=None, metavar="PATH")
    parser.add_argument("--schema", action="store_true")
    parser.add_argument("--authorize-pod-scan", action="store_true",
                        help="accepted for parity with verify_lower_and_quantum.py")
    args = parser.parse_args(argv)

    if args.schema:
        print(json.dumps(schema_document(), sort_keys=True, indent=2, allow_nan=False))
        return 0

    if args.hash_system:
        report = {"tool": TOOL, "version": VERSION, "mode": ["hash-system"],
                  "path": args.hash_system, "ok": False}
        try:
            raw, raw_bytes = load_json_file(Path(args.hash_system))
            if not isinstance(raw, dict):
                raise InputError("system JSON must be an object")
            hs = system_hashes(raw)
            sysd = parse_system(raw, "system")
            report.update({
                "ok": True,
                "raw_file_sha256": sha256_bytes(raw_bytes),
                "hashes": hs,
                "system_summary": format_system_summary(sysd),
            })
        except InputError as exc:
            report["error"] = str(exc)
        except Exception as exc:  # fail closed, deterministic message
            report["error"] = f"{type(exc).__name__}: {exc}"
        text = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
        sys.stdout.write(text)
        return 0 if report["ok"] else 1

    verify_requested = bool(args.manifest or args.scan_dir)
    if not args.selftest and not verify_requested:
        parser.print_usage(sys.stderr)
        print("error: specify --selftest, --manifest/--scan-dir, --hash-system, or --schema",
              file=sys.stderr)
        return 2

    report = {"tool": TOOL, "version": VERSION, "mode": [], "ok": True}
    if args.selftest:
        st = run_selftest()
        report["mode"].append("selftest")
        report["selftest"] = st
        report["ok"] = report["ok"] and st["ok"]
    if verify_requested:
        results, discovery = verify_paths([], args.manifest, args.scan_dir,
                                          authorize_pod_scan=args.authorize_pod_scan)
        passed = sum(1 for r in results if r["ok"])
        accepted = sum(1 for r in results if r.get("accepted"))
        report["mode"].append("verify")
        report["results"] = results
        report["discovery"] = discovery
        report["summary"] = {
            "checked": len(results), "passed": passed,
            "failed": len(results) - passed,
            "accepted_as_certificate": accepted,
        }
        report["ok"] = (report["ok"] and all(r["ok"] for r in results)
                        and not discovery.get("errors"))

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
