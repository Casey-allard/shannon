#!/usr/bin/env python3
"""Exact rational PSD / Cholesky / Farkas reference checker (Pod 5, qd-p5-w23).

All arithmetic is done with ``fractions.Fraction`` and Python ``int`` only.
No float, no NumPy, no solver, no randomness, no timestamps: the report is a
deterministic PASS/FAIL string/JSON document.

Certificate schema (canonical, ``pod5-rational-cert/1.0``)
-----------------------------------------------------------
A certificate is a JSON object with one or more of these sections:

``psd`` (single block) or ``psd_blocks`` (list of blocks).  Each block has:

* ``A``           -- square rational matrix (list of rows; entries are integers
                     or strings ``"p"`` / ``"p/q"`` with ``q > 0``);
* optional ``ldl``     -- ``{"L": matrix, "D": ["d0", ...]}`` asserting the
                     exact factorization ``A = L diag(D) L^T`` with unit lower
                     triangular ``L`` and ``D_i >= 0``;
* optional ``cholesky`` -- ``{"G": matrix}`` asserting ``A = G G^T``;
* if neither factorization is supplied, the checker runs the exact
  fraction-only LDL^T algorithm (with symmetric pivoting) and accepts only if
  the matrix is PSD.

``farkas`` -- ``{"A": m x n, "b": [m], "y": [m]}`` certifying infeasibility of
the linear system ``A x <= b`` via ``y >= 0``, ``y^T A = 0``, ``y^T b < 0``.

``sdp_infeasibility`` -- ``{"equations": [{"A": n x n, "b": rat}, ...],
"y": [...], "S": optional n x n, "S_ldl": optional {"L": ..., "D": [...]}}``
certifying infeasibility of ``<A_i, X> = b_i, X >= 0`` via
``S = sum_i y_i A_i >= 0`` (exact LDL certificate or computed PSD check) and
``y^T b < 0``.

Every rational entry must be an integer or a rational string.  JSON floats,
booleans, NaN/Infinity are rejected at every level.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

TOOL = "rational_verifier_ref.py"
VERSION = "1.0.0"
SCHEMA = "pod5-rational-cert/1.0"

_RAT_RE = re.compile(r"^[+-]?[0-9]+(?:/[1-9][0-9]*)?$")


class CertError(ValueError):
    """A malformed or non-rational certificate input."""


# ---------------------------------------------------------------------------
# Exact rational parsing / formatting
# ---------------------------------------------------------------------------

def _reject_float(token: str):
    raise CertError(f"JSON float literal {token!r} is forbidden; use integer or rational string")


def _reject_constant(token: str):
    raise CertError(f"non-finite JSON constant {token!r} is forbidden")


def loads_strict(text: str):
    """json.loads that rejects every JSON floating-point literal."""
    return json.loads(
        text,
        parse_float=_reject_float,
        parse_constant=_reject_constant,
    )


def load_json_strict(path: Path):
    return loads_strict(Path(path).read_text(encoding="utf-8"))


def parse_rat(value, where: str = "value") -> Fraction:
    """Parse one exact rational: int or 'p'/'p/q' string (q > 0).  No floats."""
    if isinstance(value, bool):
        raise CertError(f"{where}: boolean is not a rational")
    if isinstance(value, int):
        return Fraction(value, 1)
    if isinstance(value, str):
        if not _RAT_RE.fullmatch(value):
            raise CertError(f"{where}: invalid rational string {value!r}")
        if "/" in value:
            num_s, den_s = value.split("/", 1)
            den = int(den_s)
            if den <= 0:
                raise CertError(f"{where}: denominator must be positive, got {den}")
            return Fraction(int(num_s), den)
        return Fraction(int(value), 1)
    raise CertError(
        f"{where}: expected int or rational string, got {type(value).__name__}"
    )


def frac_str(value: Fraction) -> str:
    """Canonical string form of an exact Fraction."""
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def parse_vector(seq, where: str):
    if not isinstance(seq, list):
        raise CertError(f"{where}: expected a list")
    return [parse_rat(x, f"{where}[{i}]") for i, x in enumerate(seq)]


def parse_matrix(rows, where: str, square: bool = False):
    if not isinstance(rows, list) or not rows:
        raise CertError(f"{where}: expected a non-empty list of rows")
    out = []
    width = None
    for i, row in enumerate(rows):
        if not isinstance(row, list) or not row:
            raise CertError(f"{where}[{i}]: expected a non-empty row list")
        if width is None:
            width = len(row)
        elif len(row) != width:
            raise CertError(
                f"{where}[{i}]: ragged matrix row of length {len(row)} (expected {width})"
            )
        out.append([parse_rat(x, f"{where}[{i}][{j}]") for j, x in enumerate(row)])
    if square and len(out) != width:
        raise CertError(f"{where}: expected square matrix, got {len(out)}x{width}")
    return out


# ---------------------------------------------------------------------------
# Basic exact linear algebra over Fraction
# ---------------------------------------------------------------------------

def assert_square(mat, where: str) -> int:
    n = len(mat)
    if any(len(row) != n for row in mat):
        raise CertError(f"{where}: expected square matrix")
    return n


def mat_is_symmetric(mat) -> bool:
    n = len(mat)
    return all(mat[i][j] == mat[j][i] for i in range(n) for j in range(n))


def mat_mul(a, b):
    """Exact matrix product for compatible non-empty matrices."""
    n = len(a)
    k = len(b)
    m = len(b[0])
    if any(len(row) != k for row in a):
        raise CertError("mat_mul: incompatible dimensions")
    out = [[Fraction(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            s = Fraction(0)
            for t in range(k):
                s += a[i][t] * b[t][j]
            out[i][j] = s
    return out


def mat_transpose(a):
    return [[a[i][j] for i in range(len(a))] for j in range(len(a[0]))]


def mat_vec(a, y):
    """Row-vector times matrix: result[j] = sum_i y[i] * a[i][j]."""
    k = len(a[0])
    if len(y) != len(a):
        raise CertError("mat_vec: dimension mismatch")
    out = []
    for j in range(k):
        s = Fraction(0)
        for i in range(len(a)):
            s += y[i] * a[i][j]
        out.append(s)
    return out


def dot(x, y) -> Fraction:
    if len(x) != len(y):
        raise CertError("dot: dimension mismatch")
    s = Fraction(0)
    for a, b in zip(x, y):
        s += a * b
    return s


# ---------------------------------------------------------------------------
# Exact LDL^T / Cholesky checks
# ---------------------------------------------------------------------------

def exact_ldl_psd(mat):
    """Exact fraction-only symmetric-pivoted LDL^T PSD decision.

    Returns a dict with ``psd`` (bool), ``pivots`` (diagonal D in permuted
    order), ``permutation``, ``L``, ``D`` and ``positive_definite``.
    The returned factorization satisfies ``A[perm[i]][perm[j]] =
    sum_k L[i][k] * D[k] * L[j][k]`` exactly.
    """
    n = len(mat)
    w = [row[:] for row in mat]
    L = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        L[i][i] = Fraction(1)
    D = [Fraction(0) for _ in range(n)]
    perm = list(range(n))

    for k in range(n):
        pivot = None
        for i in range(k, n):
            if w[i][i] > 0:
                pivot = i
                break
        if pivot is None:
            residual = [
                (i, j)
                for i in range(k, n)
                for j in range(k, n)
                if w[i][j] != 0
            ]
            if residual:
                reason = (
                    "negative diagonal pivot"
                    if any(w[i][i] < 0 for i in range(k, n))
                    else "zero diagonal with nonzero off-diagonal block"
                )
                return {
                    "psd": False,
                    "reason": reason,
                    "pivots": [frac_str(d) for d in D[:k]],
                    "permutation": perm,
                    "positive_definite": False,
                }
            # zero residual block: PSD with zero remaining pivots
            return {
                "psd": True,
                "reason": "zero residual block",
                "pivots": [frac_str(d) for d in D[:k]]
                + ["0"] * (n - k),
                "permutation": perm,
                "L": [[frac_str(x) for x in row] for row in L],
                "D": [frac_str(d) for d in D],
                "positive_definite": False,
            }
        if pivot != k:
            w[k], w[pivot] = w[pivot], w[k]
            for row in w:
                row[k], row[pivot] = row[pivot], row[k]
            perm[k], perm[pivot] = perm[pivot], perm[k]
            for c in range(k):
                L[k][c], L[pivot][c] = L[pivot][c], L[k][c]
        d = w[k][k]
        D[k] = d
        for i in range(k + 1, n):
            L[i][k] = w[i][k] / d
        for i in range(k + 1, n):
            lik = L[i][k]
            for j in range(k + 1, n):
                w[i][j] -= lik * w[k][j]

    # cross-check reconstructed permuted factorization
    ldlt = mat_mul(mat_mul(L, [[D[i] if i == j else Fraction(0) for j in range(n)]
                               for i in range(n)]), mat_transpose(L))
    aperm = [[mat[perm[i]][perm[j]] for j in range(n)] for i in range(n)]
    ok = ldlt == aperm
    pd = all(d > 0 for d in D)
    return {
        "psd": ok,
        "reason": "completed LDL^T factorization" if ok else "internal LDL reconstruction mismatch",
        "pivots": [frac_str(d) for d in D],
        "permutation": perm,
        "L": [[frac_str(x) for x in row] for row in L],
        "D": [frac_str(d) for d in D],
        "positive_definite": pd and ok,
    }


def verify_ldl_certificate(a, l_mat, d_entries):
    """Verify A = L diag(D) L^T, L unit lower triangular, D >= 0 (exact)."""
    n = assert_square(a, "A")
    if len(l_mat) != n or any(len(row) != n for row in l_mat):
        raise CertError("L must have the same square shape as A")
    if len(d_entries) != n:
        raise CertError("D must have one entry per diagonal position")
    failures = []
    if not mat_is_symmetric(a):
        failures.append("A is not symmetric")
    for i in range(n):
        if l_mat[i][i] != 1:
            failures.append(f"L[{i}][{i}] = {frac_str(l_mat[i][i])} (expected 1)")
        for j in range(i + 1, n):
            if l_mat[i][j] != 0:
                failures.append(f"L[{i}][{j}] = {frac_str(l_mat[i][j])} (expected 0 above diagonal)")
    for i in range(n):
        if d_entries[i] < 0:
            failures.append(f"D[{i}] = {frac_str(d_entries[i])} is negative")
    # reconstruct L diag(D) L^T entrywise
    mismatches = []
    for i in range(n):
        for j in range(n):
            s = Fraction(0)
            for k in range(n):
                s += l_mat[i][k] * d_entries[k] * l_mat[j][k]
            if s != a[i][j]:
                if len(mismatches) < 8:
                    mismatches.append(
                        {
                            "row": i,
                            "col": j,
                            "claimed": frac_str(a[i][j]),
                            "reconstructed": frac_str(s),
                        }
                    )
    if mismatches:
        failures.append("factorization identity A = L diag(D) L^T fails")
    return {
        "status": "PASS" if not failures else "FAIL",
        "checks": {
            "symmetric": mat_is_symmetric(a),
            "unit_lower_triangular": not any(
                "L[" in f for f in failures
            ),
            "nonnegative_diagonal": all(d >= 0 for d in d_entries),
            "identity_exact": not mismatches,
        },
        "failures": failures,
        "mismatches": mismatches,
        "diagonal": [frac_str(d) for d in d_entries],
        "positive_definite": all(d > 0 for d in d_entries) and not failures,
    }


def verify_cholesky_certificate(a, g_mat):
    """Verify A = G G^T exactly (implies A symmetric PSD)."""
    n = assert_square(a, "A")
    if len(g_mat) != n or any(len(row) != n for row in g_mat):
        raise CertError("G must have the same square shape as A")
    failures = []
    if not mat_is_symmetric(a):
        failures.append("A is not symmetric")
    reconstructed = mat_mul(g_mat, mat_transpose(g_mat))
    mismatches = []
    for i in range(n):
        for j in range(n):
            if reconstructed[i][j] != a[i][j]:
                if len(mismatches) < 8:
                    mismatches.append(
                        {
                            "row": i,
                            "col": j,
                            "claimed": frac_str(a[i][j]),
                            "reconstructed": frac_str(reconstructed[i][j]),
                        }
                    )
    if mismatches:
        failures.append("Cholesky identity A = G G^T fails")
    return {
        "status": "PASS" if not failures else "FAIL",
        "checks": {
            "symmetric": mat_is_symmetric(a),
            "identity_exact": not mismatches,
        },
        "failures": failures,
        "mismatches": mismatches,
    }


# ---------------------------------------------------------------------------
# Section verifiers
# ---------------------------------------------------------------------------

def _section_fail(reason: str, **details):
    out = {"status": "FAIL", "reason": reason}
    out.update(details)
    return out


def _parse_ldl_payload(payload, where: str):
    if not isinstance(payload, dict):
        raise CertError(f"{where}: expected an object with L and D")
    if "L" not in payload or "D" not in payload:
        raise CertError(f"{where}: ldl object needs 'L' and 'D'")
    l_mat = parse_matrix(payload["L"], f"{where}.L", square=True)
    d_raw = payload["D"]
    if isinstance(d_raw, list) and d_raw and isinstance(d_raw[0], list):
        d_full = parse_matrix(d_raw, f"{where}.D", square=True)
        n = len(d_full)
        for i in range(n):
            for j in range(n):
                if i != j and d_full[i][j] != 0:
                    raise CertError(f"{where}.D: off-diagonal entry must be zero")
        d_entries = [d_full[i][i] for i in range(n)]
    else:
        d_entries = parse_vector(d_raw, f"{where}.D")
    return l_mat, d_entries


def verify_psd_block(block, where: str):
    if not isinstance(block, dict):
        return _section_fail(f"{where}: expected an object")
    if "A" not in block:
        return _section_fail(f"{where}: missing matrix field 'A'")
    try:
        a = parse_matrix(block["A"], f"{where}.A", square=True)
    except CertError as exc:
        return _section_fail(str(exc))
    n = len(a)
    result = {"status": "FAIL", "dimension": n, "mode": "computed", "checks": {}}
    if not mat_is_symmetric(a):
        result["reason"] = "A is not symmetric"
        return result

    computed = exact_ldl_psd(a)
    result["computed_psd"] = computed["psd"]
    result["computed_positive_definite"] = computed["positive_definite"]
    result["computed_pivots"] = computed["pivots"]
    result["computed_permutation"] = computed["permutation"]
    if not computed["psd"]:
        result["reason"] = f"exact LDL^T rejects PSD: {computed['reason']}"
        return result

    have_cert = False
    if "ldl" in block and block["ldl"] is not None:
        have_cert = True
        result["mode"] = "ldl_certificate"
        try:
            l_mat, d_entries = _parse_ldl_payload(block["ldl"], f"{where}.ldl")
        except CertError as exc:
            return _section_fail(str(exc), computed_psd=True)
        cert = verify_ldl_certificate(a, l_mat, d_entries)
        result["checks"]["ldl"] = cert["checks"]
        result["ldl_diagonal"] = cert["diagonal"]
        result["positive_definite"] = cert["positive_definite"]
        if cert["status"] != "PASS":
            result["reason"] = "; ".join(cert["failures"])
            result["mismatches"] = cert["mismatches"]
            return result
    if "cholesky" in block and block["cholesky"] is not None:
        have_cert = True
        if result["mode"] == "computed":
            result["mode"] = "cholesky_certificate"
        else:
            result["mode"] = result["mode"] + "+cholesky_certificate"
        g_payload = block["cholesky"]
        if not isinstance(g_payload, dict) or "G" not in g_payload:
            return _section_fail(f"{where}.cholesky: expected object with 'G'", computed_psd=True)
        try:
            g_mat = parse_matrix(g_payload["G"], f"{where}.cholesky.G", square=True)
        except CertError as exc:
            return _section_fail(str(exc), computed_psd=True)
        if len(g_mat) != n:
            return _section_fail(f"{where}.cholesky.G: dimension mismatch", computed_psd=True)
        cert = verify_cholesky_certificate(a, g_mat)
        result["checks"]["cholesky"] = cert["checks"]
        if cert["status"] != "PASS":
            result["reason"] = "; ".join(cert["failures"])
            result["mismatches"] = cert.get("mismatches", [])
            return result

    if "positive_definite" not in result:
        result["positive_definite"] = computed["positive_definite"]
    result["status"] = "PASS"
    result["mode_reason"] = "exact rational factorization verified"
    return result


def verify_farkas_section(section, where: str = "farkas"):
    if not isinstance(section, dict):
        return _section_fail(f"{where}: expected an object")
    for key in ("A", "b", "y"):
        if key not in section:
            return _section_fail(f"{where}: missing field '{key}'")
    try:
        a = parse_matrix(section["A"], f"{where}.A")
        b = parse_vector(section["b"], f"{where}.b")
        y = parse_vector(section["y"], f"{where}.y")
    except CertError as exc:
        return _section_fail(str(exc))
    m = len(a)
    n = len(a[0])
    if len(b) != m or len(y) != m:
        return _section_fail(
            f"{where}: expected {m} rows for b and y, got {len(b)} and {len(y)}"
        )
    checks = {
        "y_nonnegative": all(v >= 0 for v in y),
        "yA_zero": True,
        "yb_strictly_negative": False,
    }
    yta = mat_vec(a, y)
    checks["yA_zero"] = all(v == 0 for v in yta)
    yb = dot(y, b)
    checks["yb_strictly_negative"] = yb < 0
    failed = [name for name, ok in checks.items() if not ok]
    out = {
        "status": "PASS" if not failed else "FAIL",
        "m": m,
        "n": n,
        "checks": checks,
        "y": [frac_str(v) for v in y],
        "yA": [frac_str(v) for v in yta],
        "yb": frac_str(yb),
        "failures": [f"check failed: {name}" for name in failed],
    }
    if failed:
        out["reason"] = "checks failed: " + ", ".join(failed)
    return out


def verify_sdp_infeasibility_section(section, where: str = "sdp_infeasibility"):
    if not isinstance(section, dict):
        return _section_fail(f"{where}: expected an object")
    if "equations" not in section or "y" not in section:
        return _section_fail(f"{where}: missing 'equations' or 'y'")
    equations = section["equations"]
    if not isinstance(equations, list) or not equations:
        return _section_fail(f"{where}.equations: expected a non-empty list")
    try:
        y = parse_vector(section["y"], f"{where}.y")
        if len(y) != len(equations):
            raise CertError(
                f"{where}.y: length {len(y)} != number of equations {len(equations)}"
            )
        mats = []
        bs = []
        n = None
        for i, eq in enumerate(equations):
            if not isinstance(eq, dict) or "A" not in eq or "b" not in eq:
                raise CertError(f"{where}.equations[{i}]: needs 'A' and 'b'")
            a_i = parse_matrix(eq["A"], f"{where}.equations[{i}].A", square=True)
            b_i = parse_rat(eq["b"], f"{where}.equations[{i}].b")
            if n is None:
                n = len(a_i)
            elif len(a_i) != n:
                raise CertError(f"{where}.equations[{i}].A: dimension mismatch")
            mats.append(a_i)
            bs.append(b_i)
    except CertError as exc:
        return _section_fail(str(exc))

    # S = sum_i y_i A_i
    s_calc = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for coeff, a_i in zip(y, mats):
        for r in range(n):
            for c in range(n):
                s_calc[r][c] += coeff * a_i[r][c]

    result = {
        "status": "FAIL",
        "n": n,
        "num_equations": len(equations),
        "checks": {},
        "y": [frac_str(v) for v in y],
    }
    try:
        if "S" in section and section["S"] is not None:
            s_mat = parse_matrix(section["S"], f"{where}.S", square=True)
            if len(s_mat) != n:
                raise CertError(f"{where}.S: dimension mismatch")
            if s_mat != s_calc:
                result["reason"] = "claimed S does not equal sum_i y_i A_i exactly"
                result["checks"]["S_identity"] = False
                return result
            result["checks"]["S_identity"] = True
        else:
            s_mat = s_calc
            result["checks"]["S_identity"] = True
        result["S"] = [[frac_str(v) for v in row] for row in s_mat]
        result["checks"]["S_symmetric"] = mat_is_symmetric(s_mat)
        if not result["checks"]["S_symmetric"]:
            result["reason"] = "S is not symmetric"
            return result

        computed = exact_ldl_psd(s_mat)
        result["computed_psd"] = computed["psd"]
        result["computed_pivots"] = computed["pivots"]
        if not computed["psd"]:
            result["reason"] = f"S is not PSD: {computed['reason']}"
            result["checks"]["S_psd"] = False
            return result

        if "S_ldl" in section and section["S_ldl"] is not None:
            try:
                l_mat, d_entries = _parse_ldl_payload(section["S_ldl"], f"{where}.S_ldl")
            except CertError as exc:
                return _section_fail(str(exc))
            if len(l_mat) != n:
                return _section_fail(f"{where}.S_ldl: dimension mismatch")
            cert = verify_ldl_certificate(s_mat, l_mat, d_entries)
            result["checks"]["S_ldl"] = cert["checks"]
            if cert["status"] != "PASS":
                result["reason"] = "; ".join(cert["failures"])
                return result
            result["S_ldl_diagonal"] = cert["diagonal"]

        result["checks"]["S_psd"] = True
        yb = dot(y, bs)
        result["yb"] = frac_str(yb)
        result["checks"]["yb_strictly_negative"] = yb < 0
        if yb >= 0:
            result["reason"] = f"y^T b = {frac_str(yb)} is not strictly negative"
            return result
        result["status"] = "PASS"
        result["mode_reason"] = "exact SDP infeasibility certificate verified"
        return result
    except CertError as exc:
        return _section_fail(str(exc))


# ---------------------------------------------------------------------------
# Whole-certificate verification
# ---------------------------------------------------------------------------

def verify_certificate(cert, source: str = "<memory>"):
    """Verify one parsed certificate object; returns a deterministic report."""
    report = {
        "tool": TOOL,
        "version": VERSION,
        "schema": SCHEMA,
        "source": source,
        "status": "FAIL",
        "sections": {},
    }
    if not isinstance(cert, dict):
        report["error"] = "certificate root must be a JSON object"
        return report
    report["certificate_id"] = cert.get("certificate_id", "unnamed")
    recognized = []

    psd_blocks = []
    if "psd" in cert and cert["psd"] is not None:
        if isinstance(cert["psd"], list):
            psd_blocks.extend(("psd", b) for b in cert["psd"])
        else:
            psd_blocks.append(("psd", cert["psd"]))
    if "psd_blocks" in cert and cert["psd_blocks"] is not None:
        if not isinstance(cert["psd_blocks"], list):
            report["error"] = "psd_blocks must be a list"
            return report
        psd_blocks.extend((f"psd_blocks[{i}]", b) for i, b in enumerate(cert["psd_blocks"]))

    for label, block in psd_blocks:
        if isinstance(block, dict) and isinstance(block.get("id"), str):
            out_label = f"{label}({block['id']})"
        else:
            out_label = label
        report["sections"][out_label] = verify_psd_block(block, out_label)
        recognized.append(out_label)

    if "farkas" in cert and cert["farkas"] is not None:
        report["sections"]["farkas"] = verify_farkas_section(cert["farkas"], "farkas")
        recognized.append("farkas")

    if "sdp_infeasibility" in cert and cert["sdp_infeasibility"] is not None:
        report["sections"]["sdp_infeasibility"] = verify_sdp_infeasibility_section(
            cert["sdp_infeasibility"], "sdp_infeasibility"
        )
        recognized.append("sdp_infeasibility")

    if not recognized:
        report["error"] = (
            "no recognized certificate section (need psd, psd_blocks, farkas, "
            "or sdp_infeasibility)"
        )
        return report

    all_ok = all(sec.get("status") == "PASS" for sec in report["sections"].values())
    report["status"] = "PASS" if all_ok else "FAIL"
    report["section_status"] = {
        k: v.get("status", "FAIL") for k, v in sorted(report["sections"].items())
    }
    return report


# ---------------------------------------------------------------------------
# Deterministic self-tests
# ---------------------------------------------------------------------------

def _fixtures():
    """Return (name, cert, expected_overall, expected_reason_substring)."""
    A = [
        ["4", "2", "2"],
        ["2", "5", "-1"],
        ["2", "-1", "4"],
    ]
    L = [
        ["1", "0", "0"],
        ["1/2", "1", "0"],
        ["1/2", "-1/2", "1"],
    ]
    D = ["4", "4", "2"]
    A2 = [
        ["4", "2", "2"],
        ["2", "5", "-1"],
        ["2", "-1", "3"],
    ]
    G = [
        ["2", "0", "0"],
        ["1", "2", "0"],
        ["1", "-1", "1"],
    ]
    FA = [
        ["1", "0", "1/2"],
        ["0", "1", "-1/2"],
        ["-1", "-2", "1/2"],
    ]
    FB = ["3/2", "1", "-5"]
    FY = ["1", "2", "1"]

    sdp_eqs = [
        {"A": [["1", "1"], ["1", "1"]], "b": "1"},
        {"A": [["1", "-1"], ["-1", "1"]], "b": "-1"},
    ]
    sdp_y = ["1", "2"]
    sdp_S = [["3", "-1"], ["-1", "3"]]
    sdp_SL = [["1", "0"], ["-1/3", "1"]]
    sdp_SD = ["3", "8/3"]

    return [
        (
            "psd_true_ldl_certificate",
            {
                "certificate_id": "selftest/psd_true_ldl",
                "psd": {"A": A, "ldl": {"L": L, "D": D}},
            },
            "PASS",
            None,
        ),
        (
            "psd_true_computed_ldl",
            {
                "certificate_id": "selftest/psd_true_computed",
                "psd": {"A": A},
            },
            "PASS",
            None,
        ),
        (
            "psd_true_cholesky_certificate",
            {
                "certificate_id": "selftest/psd_true_cholesky",
                "psd": {"A": A2, "cholesky": {"G": G}},
            },
            "PASS",
            None,
        ),
        (
            "psd_true_rank_deficient",
            {
                "certificate_id": "selftest/psd_true_rank_deficient",
                "psd": {"A": [["1", "1"], ["1", "1"]]},
            },
            "PASS",
            None,
        ),
        (
            "psd_indefinite_rejected",
            {
                "certificate_id": "selftest/psd_indefinite",
                "psd": {"A": [["1", "2"], ["2", "1"]]},
            },
            "FAIL",
            "exact LDL^T rejects PSD",
        ),
        (
            "psd_zero_diag_offdiag_rejected",
            {
                "certificate_id": "selftest/psd_zero_diag",
                "psd": {"A": [["0", "1"], ["1", "0"]]},
            },
            "FAIL",
            "exact LDL^T rejects PSD",
        ),
        (
            "psd_ldl_identity_tampered_rejected",
            {
                "certificate_id": "selftest/ldl_tampered",
                "psd": {
                    "A": A,
                    "ldl": {
                        "L": [
                            ["1", "0", "0"],
                            ["1/2", "1", "0"],
                            ["1/2", "1/2", "1"],
                        ],
                        "D": D,
                    },
                },
            },
            "FAIL",
            "factorization identity",
        ),
        (
            "psd_ldl_negative_diagonal_rejected",
            {
                "certificate_id": "selftest/ldl_negative_diag",
                "psd": {"A": A, "ldl": {"L": L, "D": ["4", "-4", "2"]}},
            },
            "FAIL",
            "negative",
        ),
        (
            "psd_cholesky_identity_tampered_rejected",
            {
                "certificate_id": "selftest/cholesky_tampered",
                "psd": {
                    "A": A2,
                    "cholesky": {
                        "G": [
                            ["3", "0", "0"],
                            ["1", "2", "0"],
                            ["1", "-1", "1"],
                        ]
                    },
                },
            },
            "FAIL",
            "Cholesky identity",
        ),
        (
            "psd_decimal_string_rejected",
            {
                "certificate_id": "selftest/psd_decimal",
                "psd": {"A": [["1", "0.5"], ["0.5", "1"]]},
            },
            "FAIL",
            "invalid rational string",
        ),
        (
            "psd_non_symmetric_certificate_rejected",
            {
                "certificate_id": "selftest/psd_nonsymmetric",
                "psd": {
                    "A": [["1", "0"], ["1", "1"]],
                    "ldl": {"L": [["1", "0"], ["1", "1"]], "D": ["1", "1"]},
                },
            },
            "FAIL",
            "not symmetric",
        ),
        (
            "farkas_contradiction_true",
            {
                "certificate_id": "selftest/farkas_true",
                "farkas": {"A": FA, "b": FB, "y": FY},
            },
            "PASS",
            None,
        ),
        (
            "farkas_contradiction_false_positive_rhs",
            {
                "certificate_id": "selftest/farkas_false_rhs",
                "farkas": {"A": FA, "b": ["3/2", "1", "10"], "y": FY},
            },
            "FAIL",
            "yb_strictly_negative",
        ),
        (
            "farkas_contradiction_false_identity",
            {
                "certificate_id": "selftest/farkas_false_identity",
                "farkas": {"A": FA, "b": FB, "y": ["1", "2", "0"]},
            },
            "FAIL",
            "yA_zero",
        ),
        (
            "farkas_negative_weight_rejected",
            {
                "certificate_id": "selftest/farkas_negative_weight",
                "farkas": {"A": FA, "b": FB, "y": ["-1", "-2", "-1"]},
            },
            "FAIL",
            "y_nonnegative",
        ),
        (
            "sdp_infeasibility_true",
            {
                "certificate_id": "selftest/sdp_true",
                "sdp_infeasibility": {
                    "equations": sdp_eqs,
                    "y": sdp_y,
                    "S": sdp_S,
                    "S_ldl": {"L": sdp_SL, "D": sdp_SD},
                },
            },
            "PASS",
            None,
        ),
        (
            "sdp_infeasibility_false_positive_rhs",
            {
                "certificate_id": "selftest/sdp_false_rhs",
                "sdp_infeasibility": {
                    "equations": [
                        sdp_eqs[0],
                        {"A": sdp_eqs[1]["A"], "b": "1"},
                    ],
                    "y": sdp_y,
                },
            },
            "FAIL",
            "not strictly negative",
        ),
        (
            "sdp_nonpsd_multiplier_rejected",
            {
                "certificate_id": "selftest/sdp_nonpsd",
                "sdp_infeasibility": {
                    "equations": [
                        {"A": sdp_eqs[0]["A"], "b": "-1"},
                        {"A": sdp_eqs[1]["A"], "b": "1"},
                    ],
                    "y": ["1", "-2"],
                },
            },
            "FAIL",
            "not PSD",
        ),
        (
            "sdp_tampered_S_rejected",
            {
                "certificate_id": "selftest/sdp_tampered_S",
                "sdp_infeasibility": {
                    "equations": sdp_eqs,
                    "y": sdp_y,
                    "S": [["3", "-1"], ["-1", "4"]],
                },
            },
            "FAIL",
            "does not equal sum",
        ),
    ]


def selftest() -> int:
    fixtures = _fixtures()
    n_pass = 0
    n_fail = 0
    for name, cert, expected, reason_sub in fixtures:
        report = verify_certificate(cert, source=f"selftest:{name}")
        got = report["status"]
        reasons = " ".join(
            str(sec.get("reason", "")) + " " + str(report.get("error", ""))
            for sec in report.get("sections", {}).values()
        ) + " " + str(report.get("error", ""))
        ok = got == expected
        if expected == "FAIL" and reason_sub is not None:
            ok = ok and (reason_sub in reasons)
        if ok:
            n_pass += 1
            print(f"SELFTEST PASS {name}: expected={expected} got={got}")
        else:
            n_fail += 1
            print(
                f"SELFTEST FAIL {name}: expected={expected} got={got} "
                f"expected_reason={reason_sub!r} reasons={reasons.strip()!r}"
            )
    decoder_ok = False
    try:
        loads_strict('{"x": 0.5}')
    except CertError as exc:
        decoder_ok = "float literal" in str(exc)
    if decoder_ok:
        n_pass += 1
        print("SELFTEST PASS json_float_literal_rejected: expected=FAIL got=FAIL")
    else:
        n_fail += 1
        print("SELFTEST FAIL json_float_literal_rejected: expected=FAIL got=ACCEPT")
    total = len(fixtures) + 1
    print(f"SELFTEST SUMMARY total={total} pass={n_pass} fail={n_fail}")
    return 0 if n_fail == 0 else 1


def print_human(report) -> None:
    print(f"certificate: {report.get('certificate_id')} source={report.get('source')}")
    for label, sec in sorted(report.get("sections", {}).items()):
        st = sec.get("status", "FAIL")
        extra = ""
        if label == "farkas":
            extra = f" m={sec.get('m')} n={sec.get('n')} yb={sec.get('yb')}"
        elif label.startswith("psd"):
            extra = (
                f" n={sec.get('dimension')} mode={sec.get('mode')} "
                f"positive_definite={sec.get('positive_definite')}"
            )
        elif label == "sdp_infeasibility":
            extra = f" n={sec.get('n')} equations={sec.get('num_equations')}"
        reason = sec.get("reason")
        print(f"{st} {label}{extra}" + (f" reason={reason}" if reason and st != "PASS" else ""))
    if report.get("error"):
        print(f"ERROR {report['error']}")
    print(f"OVERALL {report['status']}")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Exact rational PSD/LDL/Cholesky/Farkas reference certifier"
    )
    parser.add_argument("--selftest", action="store_true", help="run deterministic positive/negative fixtures")
    parser.add_argument("--check", metavar="CERT_JSON", help="verify one certificate JSON")
    parser.add_argument("--json-out", metavar="PATH", help="also write the JSON report to PATH")
    args = parser.parse_args(argv)

    if not args.selftest and not args.check:
        parser.print_help(sys.stderr)
        return 2

    if args.selftest:
        return selftest()

    path = Path(args.check)
    try:
        cert = load_json_strict(path)
    except (CertError, OSError, json.JSONDecodeError) as exc:
        report = {
            "tool": TOOL,
            "version": VERSION,
            "schema": SCHEMA,
            "source": str(path),
            "status": "FAIL",
            "error": str(exc),
            "sections": {},
        }
        print_human(report)
        if args.json_out:
            Path(args.json_out).write_text(
                json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
            )
        return 1

    report = verify_certificate(cert, source=str(path))
    print_human(report)
    if args.json_out:
        Path(args.json_out).write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
