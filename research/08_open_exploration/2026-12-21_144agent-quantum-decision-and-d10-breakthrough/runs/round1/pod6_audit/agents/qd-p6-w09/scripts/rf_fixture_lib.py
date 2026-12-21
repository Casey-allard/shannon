#!/usr/bin/env python3
"""Shared helpers for the qd-p6-w09 rational-Farkas fixture suite.

Only the Python standard library is used (fractions.Fraction, hashlib, json).
All arithmetic relevant to certificate validity is exact rational arithmetic.
This module deliberately shares NO code with checks/verify_rational_farkas.py.
"""
from __future__ import annotations

import hashlib
import json
import re
from fractions import Fraction

RATIONAL_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")

CLAIM_TYPES = ("exclusion_certificate", "feasibility_certificate", "diagnostic")
CERT_KINDS = ("infeasibility_farkas", "feasibility_primal")


class FixtureError(ValueError):
    """Malformed fixture or failed reference check (fail closed)."""


# ---------------------------------------------------------------------------
# Strict JSON + canonical hashing (documented verifier convention)
# ---------------------------------------------------------------------------

def _no_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise FixtureError(f"duplicate JSON key: {key!r}")
        out[key] = value
    return out


def _no_nonfinite(token):
    raise FixtureError(f"non-finite JSON constant: {token!r}")


def loads_strict(raw):
    if isinstance(raw, (bytes, bytearray)):
        try:
            text = bytes(raw).decode("utf-8")
        except UnicodeDecodeError as exc:
            raise FixtureError(f"invalid UTF-8: {exc}") from exc
    elif isinstance(raw, str):
        text = raw
    else:
        raise FixtureError("loads_strict expects bytes or str")
    try:
        return json.loads(text, object_pairs_hook=_no_duplicate_keys,
                          parse_constant=_no_nonfinite)
    except FixtureError:
        raise
    except (ValueError, TypeError) as exc:
        raise FixtureError(f"invalid JSON: {exc}") from exc


def canonical_json(obj):
    try:
        return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                          ensure_ascii=True, allow_nan=False)
    except (TypeError, ValueError) as exc:
        raise FixtureError(f"object is not canonical-JSON serialisable: {exc}") from exc


def canonical_sha256(obj):
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def system_hashes(raw_system):
    if not isinstance(raw_system, dict):
        raise FixtureError("system must be an object")
    if "rhs" not in raw_system or "psd_blocks" not in raw_system:
        raise FixtureError("system missing rhs or psd_blocks")
    return {
        "system_sha256": canonical_sha256(raw_system),
        "blocks_sha256": canonical_sha256(raw_system["psd_blocks"]),
        "equations_sha256": canonical_sha256(
            {"rhs": raw_system["rhs"],
             "free_variables": raw_system.get("free_variables")}),
    }


# ---------------------------------------------------------------------------
# Exact rational parsing / encoding
# ---------------------------------------------------------------------------

def parse_rational(value, where="value"):
    """Mirror of the documented rational grammar: int (not bool) or string."""
    if type(value) is int:
        return Fraction(value)
    if type(value) is str:
        if not RATIONAL_RE.fullmatch(value):
            raise FixtureError(f"{where}: invalid rational string {value!r}")
        if "/" in value:
            num_s, den_s = value.split("/", 1)
            den = int(den_s)
            if den <= 0:
                raise FixtureError(f"{where}: denominator must be positive, got {value!r}")
            return Fraction(int(num_s), den)
        return Fraction(int(value))
    raise FixtureError(f"{where}: expected int or rational string, got {type(value).__name__}")


def parse_vector(value, where, length=None):
    if not isinstance(value, list):
        raise FixtureError(f"{where}: expected list")
    if length is not None and len(value) != length:
        raise FixtureError(f"{where}: expected length {length}, got {len(value)}")
    return [parse_rational(x, f"{where}[{i}]") for i, x in enumerate(value)]


def parse_matrix(value, where, n, symmetric=True):
    """Dense n x n list, or symmetric-only {"sparse": [[i, j, rational], ...]}."""
    if isinstance(value, dict) and "sparse" in value:
        if not symmetric:
            raise FixtureError(f"{where}: sparse encoding is only allowed for symmetric matrices")
        entries = value["sparse"]
        if not isinstance(entries, list):
            raise FixtureError(f"{where}.sparse: expected list of [i, j, rational] entries")
        rows = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        seen = set()
        for t, ent in enumerate(entries):
            if not isinstance(ent, list) or len(ent) != 3:
                raise FixtureError(f"{where}.sparse[{t}]: expected [i, j, rational]")
            i, j = ent[0], ent[1]
            if type(i) is not int or type(j) is not int:
                raise FixtureError(f"{where}.sparse[{t}]: indices must be integers")
            if not (0 <= i <= j < n):
                raise FixtureError(f"{where}.sparse[{t}]: need 0 <= i <= j < {n}")
            if (i, j) in seen:
                raise FixtureError(f"{where}.sparse[{t}]: duplicate entry for ({i},{j})")
            seen.add((i, j))
            v = parse_rational(ent[2], f"{where}.sparse[{t}][2]")
            rows[i][j] = v
            rows[j][i] = v
        return rows
    if not isinstance(value, list) or len(value) != n:
        raise FixtureError(f"{where}: expected {n}x{n} matrix")
    rows = []
    for i, row in enumerate(value):
        if not isinstance(row, list) or len(row) != n:
            raise FixtureError(f"{where}: row {i} must have length {n}")
        rows.append([parse_rational(x, f"{where}[{i}][{j}]") for j, x in enumerate(row)])
    if symmetric:
        for i in range(n):
            for j in range(i + 1, n):
                if rows[i][j] != rows[j][i]:
                    raise FixtureError(f"{where}: matrix not symmetric at ({i},{j})")
    return rows


# ---------------------------------------------------------------------------
# Encoding helpers used by the fixture generator
# ---------------------------------------------------------------------------

def enc(x):
    """Encode an int/Fraction as the canonical rational string; pass through others."""
    if isinstance(x, bool) or x is None:
        return x
    if isinstance(x, Fraction):
        return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"
    if isinstance(x, int):
        return str(x)
    return x  # str (possibly deliberately malformed) / float / bool / None


def enc_vec(xs):
    return [enc(x) for x in xs]


def enc_mat(rows):
    return [[enc(x) for x in row] for row in rows]


def F(x):
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    return Fraction(str(x))


def mat_mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def mat_T(A):
    return [list(row) for row in zip(*A)]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c, A):
    return [[c * x for x in row] for row in A]


def is_symmetric_int(A):
    n = len(A)
    return all(A[i][j] == A[j][i] for i in range(n) for j in range(i + 1, n))


def det_exact(M):
    n = len(M)
    if n == 0:
        return Fraction(1)
    A = [[Fraction(x) for x in row] for row in M]
    d = Fraction(1)
    for i in range(n):
        p = None
        for r in range(i, n):
            if A[r][i] != 0:
                p = r
                break
        if p is None:
            return Fraction(0)
        if p != i:
            A[i], A[p] = A[p], A[i]
            d = -d
        d *= A[i][i]
        inv = Fraction(1) / A[i][i]
        for r in range(i + 1, n):
            f = A[r][i] * inv
            if f:
                for c in range(i, n):
                    A[r][c] -= f * A[i][c]
    return d


# ---------------------------------------------------------------------------
# Independent exact PSD decision (correct symmetric pivoted elimination)
# ---------------------------------------------------------------------------

def is_psd_exact(A_int):
    """Exact PSD decision for a symmetric rational matrix.

    Correct symmetric Gaussian elimination with diagonal pivoting:
      * any negative diagonal entry in the current Schur complement => not PSD;
      * a positive diagonal entry is used as a pivot and the exact Schur
        complement on the remaining indices is formed;
      * if all remaining diagonal entries are zero, the remainder is PSD iff
        it is identically zero (a nonzero off-diagonal gives the indefinite
        2x2 principal submatrix [[0,a],[a,0]]).
    """
    n = len(A_int)
    for i in range(n):
        for j in range(i + 1, n):
            if A_int[i][j] != A_int[j][i]:
                raise FixtureError("is_psd_exact requires a symmetric matrix")
    M = [[Fraction(x) for x in row] for row in A_int]
    remaining = list(range(n))
    while remaining:
        for i in remaining:
            if M[i][i] < 0:
                return False
        p = None
        for i in remaining:
            if M[i][i] > 0:
                p = i
                break
        if p is None:
            # All remaining diagonal entries are zero.
            for i in remaining:
                for j in remaining:
                    if M[i][j] != 0:
                        return False
            return True
        d = M[p][p]
        rest = [i for i in remaining if i != p]
        for r in rest:
            f = M[r][p] / d
            if f == 0:
                continue
            for c in rest:
                M[r][c] -= f * M[p][c]
        remaining = rest
    return True


def all_principal_minors_nonnegative(A_int):
    """Brute-force PSD definition for tiny matrices (independent cross-check)."""
    import itertools
    n = len(A_int)
    for r in range(1, n + 1):
        for subset in itertools.combinations(range(n), r):
            minor = [[A_int[i][j] for j in subset] for i in subset]
            if det_exact(minor) < 0:
                return False
    return True


# ---------------------------------------------------------------------------
# Exact reference semantics of verify_rational_farkas.py (v1.0.0 schema)
# ---------------------------------------------------------------------------

def _check_psd_factor(matrix, factor, where):
    n = len(matrix)
    if not isinstance(factor, dict):
        raise FixtureError(f"{where}: factorization must be an object")
    if "weights" in factor and "vectors" in factor:
        weights = parse_vector(factor["weights"], f"{where}.weights")
        vectors_raw = factor["vectors"]
        if not isinstance(vectors_raw, list) or len(vectors_raw) != len(weights):
            raise FixtureError(f"{where}: weights/vectors length mismatch")
        if any(w < 0 for w in weights):
            raise FixtureError(f"{where}: negative weight")
        acc = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        for j, vraw in enumerate(vectors_raw):
            v = parse_vector(vraw, f"{where}.vectors[{j}]", length=n)
            w = weights[j]
            if w == 0:
                continue
            for a in range(n):
                for b in range(n):
                    acc[a][b] += w * v[a] * v[b]
        if acc != matrix:
            raise FixtureError(f"{where}: factorization mismatch")
        return
    if "L" in factor and "D" in factor:
        L = parse_matrix(factor["L"], f"{where}.L", n, symmetric=False)
        D = parse_vector(factor["D"], f"{where}.D", length=n)
        if any(d < 0 for d in D):
            raise FixtureError(f"{where}: negative D entry")
        acc = [[sum(L[a][k] * D[k] * L[b][k] for k in range(n)) for b in range(n)] for a in range(n)]
        if acc != matrix:
            raise FixtureError(f"{where}: L D L^T mismatch")
        return
    raise FixtureError(f"{where}: unrecognised factorization shape")


def _parse_system_ref(section, base_dir):
    if not isinstance(section, dict):
        raise FixtureError("system must be an object")
    if "path" in section:
        ref = section["path"]
        if not isinstance(ref, str) or not ref:
            raise FixtureError("system.path must be a non-empty string")
        declared = section.get("sha256")
        if not isinstance(declared, str) or not HEX64_RE.fullmatch(declared):
            raise FixtureError("system.sha256 must be lowercase hex64")
        path = (base_dir / ref) if base_dir is not None else None
        if path is None:
            raise FixtureError("no base directory to resolve referenced system")
        try:
            raw_bytes = path.read_bytes()
        except OSError as exc:
            raise FixtureError(f"cannot read referenced system: {exc}") from exc
        actual = hashlib.sha256(raw_bytes).hexdigest()
        if actual != declared:
            raise FixtureError("referenced system file sha256 mismatch")
        raw = loads_strict(raw_bytes)
        return raw
    return section


def _parse_system(raw):
    if not isinstance(raw, dict):
        raise FixtureError("system must be an object")
    for key in ("psd_blocks", "rhs", "free_variables"):
        if key not in raw:
            raise FixtureError(f"system missing required key {key!r}")
    rhs_raw = raw["rhs"]
    if not isinstance(rhs_raw, list) or len(rhs_raw) == 0:
        raise FixtureError("system.rhs must be a non-empty list")
    L = len(rhs_raw)
    rhs = parse_vector(rhs_raw, "system.rhs", length=L)
    free_raw = raw["free_variables"]
    if not isinstance(free_raw, list):
        raise FixtureError("system.free_variables must be a list")
    free_vars = []
    names = set()
    for i, fv in enumerate(free_raw):
        if not isinstance(fv, dict):
            raise FixtureError(f"free_variables[{i}] must be an object")
        name = fv.get("name")
        if not isinstance(name, str) or not name:
            raise FixtureError("free variable needs a non-empty name")
        if name in names:
            raise FixtureError(f"duplicate free variable name {name!r}")
        names.add(name)
        coeffs = parse_vector(fv.get("coeffs"), f"free_variables[{i}].coeffs", length=L)
        free_vars.append({"name": name, "coeffs": coeffs})
    blocks_raw = raw["psd_blocks"]
    if not isinstance(blocks_raw, list) or len(blocks_raw) == 0:
        raise FixtureError("system.psd_blocks must be a non-empty list")
    blocks = []
    bnames = set()
    for bi, blk in enumerate(blocks_raw):
        if not isinstance(blk, dict):
            raise FixtureError(f"psd_blocks[{bi}] must be an object")
        name = blk.get("name")
        if not isinstance(name, str) or not name:
            raise FixtureError("block needs a non-empty name")
        if name in bnames:
            raise FixtureError(f"duplicate block name {name!r}")
        bnames.add(name)
        size = blk.get("size")
        if type(size) is not int or size < 1:
            raise FixtureError("block size must be a positive integer")
        coeffs_raw = blk.get("constraint_coeffs")
        if not isinstance(coeffs_raw, list) or len(coeffs_raw) != L:
            raise FixtureError("block constraint_coeffs has wrong length")
        coeffs = []
        for k, cm in enumerate(coeffs_raw):
            coeffs.append(parse_matrix(cm, f"psd_blocks[{bi}].constraint_coeffs[{k}]",
                                       size, symmetric=True))
        blocks.append({"name": name, "size": size, "constraint_coeffs": coeffs})
    return {"L": L, "rhs": rhs, "blocks": blocks, "free_vars": free_vars}


def _materialise_y(rec, L):
    reduced_y = parse_vector(rec.get("reduced_y"), "reconstruction.reduced_y")
    rows_raw = rec.get("map")
    if not isinstance(rows_raw, list) or len(rows_raw) != L:
        raise FixtureError(f"reconstruction.map must have {L} rows")
    R = len(reduced_y)
    rows = [parse_vector(row, f"reconstruction.map[{k}]", length=R)
            for k, row in enumerate(rows_raw)]
    return [sum(rows[k][j] * reduced_y[j] for j in range(R)) for k in range(L)]


def verify_manifest_obj_exact(obj, base_dir=None):
    """Reference semantics with mathematically correct exact PSD.

    Returns dict {"ok": bool, "accepted": bool, "failures": [str, ...]}.
    Raises FixtureError internally and converts it to a failed verdict.
    """
    failures = []

    def fail(msg):
        failures.append(str(msg))

    try:
        if not isinstance(obj, dict):
            raise FixtureError("manifest must be an object")
        if obj.get("manifest_kind") != "rational_farkas":
            raise FixtureError("manifest_kind must be rational_farkas")
        claim_id = obj.get("claim_id")
        if not isinstance(claim_id, str) or not claim_id.strip():
            raise FixtureError("claim_id must be a non-empty string")
        claim_type = obj.get("claim_type")
        if claim_type not in CLAIM_TYPES:
            raise FixtureError(f"unknown claim_type {claim_type!r}")
        raw_system = _parse_system_ref(obj.get("system"), base_dir)
        hashes = system_hashes(raw_system)
        sysd = _parse_system(raw_system)
        L = sysd["L"]
        raw_reduced = None
        if obj.get("reduced_system") is not None:
            raw_reduced = _parse_system_ref(obj["reduced_system"], base_dir)
            _parse_system(raw_reduced)
            reduced_hashes = system_hashes(raw_reduced)
        rec = obj.get("reconstruction")
        if not isinstance(rec, dict):
            raise FixtureError("reconstruction object required")
        for hname in ("system_sha256", "blocks_sha256", "equations_sha256"):
            declared = rec.get(hname)
            if not isinstance(declared, str) or not HEX64_RE.fullmatch(declared):
                raise FixtureError(f"reconstruction.{hname} must be lowercase hex64")
            if declared != hashes[hname]:
                raise FixtureError(f"reconstruction.{hname} mismatch")
        if raw_reduced is not None:
            if rec.get("reduced_system_sha256") != reduced_hashes["system_sha256"]:
                raise FixtureError("reconstruction.reduced_system_sha256 mismatch")
        y_full = _materialise_y(rec, L)
        cert = obj.get("certificate")
        if not isinstance(cert, dict):
            raise FixtureError("certificate object required")
        kind = cert.get("kind")
        if kind not in CERT_KINDS:
            raise FixtureError(f"unknown certificate.kind {kind!r}")
        if claim_type == "exclusion_certificate" and kind != "infeasibility_farkas":
            raise FixtureError("claim_type/certificate kind mismatch")
        if claim_type == "feasibility_certificate" and kind != "feasibility_primal":
            raise FixtureError("claim_type/certificate kind mismatch")

        if kind == "infeasibility_farkas":
            if "y" in cert:
                y_declared = parse_vector(cert["y"], "certificate.y", length=L)
                if any(y_declared[k] != y_full[k] for k in range(L)):
                    raise FixtureError("certificate.y != map @ reduced_y")
            obj_val = sum(y_full[k] * sysd["rhs"][k] for k in range(L))
            if not (obj_val < 0):
                raise FixtureError(f"dual objective {obj_val} is not strictly negative")
            if "claimed_dual_objective" in cert:
                claimed = parse_rational(cert["claimed_dual_objective"], "claimed_dual_objective")
                if claimed != obj_val:
                    raise FixtureError("claimed_dual_objective mismatch")
            if "claimed_margin" in cert:
                claimed = parse_rational(cert["claimed_margin"], "claimed_margin")
                if claimed != -obj_val or not (claimed > 0):
                    raise FixtureError("claimed_margin mismatch")
            for fv in sysd["free_vars"]:
                s = sum(y_full[k] * fv["coeffs"][k] for k in range(L))
                if s != 0:
                    raise FixtureError(f"free variable {fv['name']!r} not stationary: {s}")
            optional_factors = cert.get("psd_factors")
            block_names = {b["name"] for b in sysd["blocks"]}
            if optional_factors is not None:
                if not isinstance(optional_factors, dict):
                    raise FixtureError("psd_factors must be an object")
                extra = set(optional_factors) - block_names
                if extra:
                    raise FixtureError(f"unknown block names in psd_factors: {sorted(extra)}")
            for blk in sysd["blocks"]:
                n = blk["size"]
                S = [[Fraction(0) for _ in range(n)] for _ in range(n)]
                for k in range(L):
                    yk = y_full[k]
                    if yk == 0:
                        continue
                    C = blk["constraint_coeffs"][k]
                    for i in range(n):
                        for j in range(n):
                            S[i][j] += yk * C[i][j]
                if not is_psd_exact(S):
                    raise FixtureError(f"slack matrix of block {blk['name']!r} is not PSD")
                if isinstance(optional_factors, dict) and blk["name"] in optional_factors:
                    _check_psd_factor(S, optional_factors[blk["name"]], f"psd_factors[{blk['name']}]")
            if isinstance(optional_factors, dict):
                missing = block_names - set(optional_factors)
                if missing:
                    raise FixtureError(f"psd_factors missing blocks: {sorted(missing)}")
        else:
            cert_blocks = cert.get("blocks")
            if not isinstance(cert_blocks, dict):
                raise FixtureError("certificate.blocks must be an object")
            block_names = {b["name"] for b in sysd["blocks"]}
            if set(cert_blocks) != block_names:
                raise FixtureError("certificate.blocks keys must match system block names")
            X = {}
            for blk in sysd["blocks"]:
                name = blk["name"]
                n = blk["size"]
                mat = parse_matrix(cert_blocks[name], f"certificate.blocks[{name}]", n, symmetric=True)
                if not is_psd_exact(mat):
                    raise FixtureError(f"primal block {name!r} is not PSD")
                X[name] = mat
            z = parse_vector(cert.get("free_values", []), "certificate.free_values",
                             length=len(sysd["free_vars"]))
            for k in range(L):
                s = Fraction(0)
                for blk in sysd["blocks"]:
                    n = blk["size"]
                    C = blk["constraint_coeffs"][k]
                    Xk = X[blk["name"]]
                    for i in range(n):
                        for j in range(n):
                            s += C[i][j] * Xk[i][j]
                for vi, fv in enumerate(sysd["free_vars"]):
                    s += fv["coeffs"][k] * z[vi]
                if s != sysd["rhs"][k]:
                    raise FixtureError(f"primal equation {k} fails: lhs {s} != rhs {sysd['rhs'][k]}")
        ok = True
    except FixtureError as exc:
        fail(str(exc))
        ok = False
    accepted = ok and claim_type in ("exclusion_certificate", "feasibility_certificate")
    return {"ok": ok, "accepted": accepted, "failures": failures}


def verify_manifest_file_exact(path):
    from pathlib import Path
    p = Path(path)
    try:
        raw = p.read_bytes()
        obj = loads_strict(raw)
    except (OSError, FixtureError) as exc:
        return {"ok": False, "accepted": False, "failures": [f"load: {exc}"]}
    return verify_manifest_obj_exact(obj, base_dir=p.parent)
