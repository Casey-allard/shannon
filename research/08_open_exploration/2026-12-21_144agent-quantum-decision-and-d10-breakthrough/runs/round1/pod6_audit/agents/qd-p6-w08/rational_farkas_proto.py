#!/usr/bin/env python3
"""Exact rational linear algebra prototype for a PSD / Farkas verifier.

Standard library only (``fractions`` / ``int``).  No floats, no numpy, no
sympy.  Every arithmetic operation is exact over Q.

Designed for Pod 6 (independent adversarial audit) of the 2026-12-21 quantum
decision campaign.  See ``README.md`` in this directory for the algorithms,
certificate conventions, and documented failure modes.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import json
import re
import sys
from typing import Any, Iterable, Sequence


class RationalFormatError(ValueError):
    """Raised when an exact-rational input is malformed or inexact."""


# ---------------------------------------------------------------------------
# 1. Exact rational parsing / validation / formatting
# ---------------------------------------------------------------------------

_INT_RE = re.compile(r"^[+-]?[0-9]+$")


def format_fraction(value: Fraction) -> str:
    """Canonical JSON-friendly string for an exact Fraction."""
    if not isinstance(value, Fraction):
        value = Fraction(value)
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def rational_from_parts(numerator: int, denominator: int, *, name: str = "rational") -> Fraction:
    """Construct a Fraction from an integer pair, requiring denominator > 0.

    Booleans are rejected (``bool`` is a subclass of ``int`` in Python).
    """
    if isinstance(numerator, bool) or not isinstance(numerator, int):
        raise RationalFormatError(f"{name}: numerator must be an int, got {type(numerator).__name__}")
    if isinstance(denominator, bool) or not isinstance(denominator, int):
        raise RationalFormatError(f"{name}: denominator must be an int, got {type(denominator).__name__}")
    if denominator <= 0:
        raise RationalFormatError(f"{name}: denominator must be positive, got {denominator}")
    return Fraction(numerator, denominator)


def parse_rational(value: Any, *, name: str = "rational") -> Fraction:
    """Parse a strict exact rational.

    Accepted inputs:
      * ``fractions.Fraction`` (already exact; denominator must be positive),
      * Python ``int`` (not ``bool``),
      * string ``"p"`` or ``"p/q"`` with decimal integer ``p`` and positive
        decimal integer ``q`` (surrounding whitespace is stripped; whitespace
        inside the token is rejected).

    Floats, booleans, Decimal, complex numbers, non-finite values, zero
    denominators, negative denominators, decimals such as ``"0.5"``, and
    scientific notation are all rejected.  A float is never silently turned
    into an exact rational.
    """
    if isinstance(value, bool):
        raise RationalFormatError(f"{name}: bool is not an exact rational")
    if isinstance(value, Fraction):
        if value.denominator <= 0:
            raise RationalFormatError(f"{name}: denominator must be positive")
        return value
    if isinstance(value, int):
        return Fraction(value, 1)
    if isinstance(value, str):
        text = value.strip()
        if not text:
            raise RationalFormatError(f"{name}: empty string is not a rational")
        if "/" in text:
            parts = text.split("/")
            if len(parts) != 2:
                raise RationalFormatError(f"{name}: malformed rational string {value!r}")
            num_s, den_s = parts
            if not _INT_RE.fullmatch(num_s):
                raise RationalFormatError(f"{name}: malformed numerator in {value!r}")
            if re.fullmatch(r"-[0-9]+", den_s):
                raise RationalFormatError(
                    f"{name}: denominator must be positive, got {value!r}"
                )
            if not re.fullmatch(r"[0-9]+", den_s):
                raise RationalFormatError(f"{name}: malformed denominator in {value!r}")
            den = int(den_s)
            if den <= 0:
                raise RationalFormatError(
                    f"{name}: denominator must be positive, got {den} in {value!r}"
                )
            return Fraction(int(num_s), den)
        if not _INT_RE.fullmatch(text):
            raise RationalFormatError(f"{name}: malformed rational string {value!r}")
        return Fraction(int(text), 1)
    if isinstance(value, float):
        raise RationalFormatError(f"{name}: floats are rejected for exact rational input")
    raise RationalFormatError(f"{name}: unsupported rational type {type(value).__name__}")


def parse_rational_vector(obj: Any, *, name: str = "vector") -> list[Fraction]:
    """Parse a flat sequence of exact rationals."""
    if not isinstance(obj, (list, tuple)):
        raise RationalFormatError(f"{name}: expected a list/tuple, got {type(obj).__name__}")
    return [parse_rational(x, name=f"{name}[{i}]") for i, x in enumerate(obj)]


def parse_rational_matrix(
    obj: Any,
    *,
    name: str = "matrix",
    square: bool = False,
    symmetric: bool = False,
) -> list[list[Fraction]]:
    """Parse a rectangular (optionally square / exactly symmetric) matrix."""
    if not isinstance(obj, (list, tuple)):
        raise RationalFormatError(f"{name}: expected a list of rows, got {type(obj).__name__}")
    rows: list[list[Fraction]] = []
    for i, row in enumerate(obj):
        if not isinstance(row, (list, tuple)):
            raise RationalFormatError(f"{name}[{i}]: expected a row list/tuple")
        rows.append(
            [parse_rational(x, name=f"{name}[{i}][{j}]") for j, x in enumerate(row)]
        )
    nrows = len(rows)
    ncols = len(rows[0]) if nrows > 0 else 0
    for i, row in enumerate(rows):
        if len(row) != ncols:
            raise RationalFormatError(
                f"{name}: ragged matrix, row {i} has length {len(row)}, expected {ncols}"
            )
    if square and nrows != ncols:
        raise RationalFormatError(f"{name}: expected square matrix, got {nrows}x{ncols}")
    if symmetric:
        _require_symmetric_parsed(rows, name=name)
    return rows


def parse_rational_object(obj: Any, *, name: str = "object") -> Any:
    """Parse a scalar / vector / matrix scalar tree into Fractions.

    A scalar stays a Fraction; lists/tuples become (possibly nested) lists of
    Fractions.  Ragged nesting is rejected.
    """
    if isinstance(obj, (list, tuple)):
        if len(obj) == 0:
            return []
        children = [parse_rational_object(x, name=f"{name}[{i}]") for i, x in enumerate(obj)]
        first_is_list = isinstance(children[0], list)
        for i, child in enumerate(children[1:], start=1):
            if isinstance(child, list) != first_is_list:
                raise RationalFormatError(f"{name}: ragged nested object at index {i}")
        if first_is_list:
            shape0 = _flatten_parsed_object(children[0])[0]
            for i, child in enumerate(children[1:], start=1):
                if _flatten_parsed_object(child)[0] != shape0:
                    raise RationalFormatError(f"{name}: ragged nested object at index {i}")
        return children
    return parse_rational(obj, name=name)


def _require_symmetric_parsed(rows: list[list[Fraction]], *, name: str = "matrix") -> None:
    n = len(rows)
    for i in range(n):
        for j in range(i + 1, n):
            if rows[i][j] != rows[j][i]:
                raise RationalFormatError(
                    f"{name}: matrix is not symmetric at ({i},{j})={format_fraction(rows[i][j])} "
                    f"vs ({j},{i})={format_fraction(rows[j][i])}"
                )


def _flatten_parsed_object(obj: Any) -> tuple[tuple[int, ...], list[Fraction]]:
    """Return (shape, flat Fraction list) for a parsed scalar tree."""
    if isinstance(obj, list):
        if len(obj) == 0:
            return (0,), []
        shape0, flat0 = _flatten_parsed_object(obj[0])
        shape: tuple[int, ...] = (len(obj),) + shape0
        flat = list(flat0)
        for child in obj[1:]:
            child_shape, child_flat = _flatten_parsed_object(child)
            if child_shape != shape0:
                raise RationalFormatError("ragged nested rational object")
            flat.extend(child_flat)
        return shape, flat
    return (), [obj]


def _negate_parsed_object(obj: Any) -> Any:
    if isinstance(obj, list):
        return [_negate_parsed_object(x) for x in obj]
    return -obj


def _jsonable(obj: Any) -> Any:
    """Recursively convert Fractions to canonical strings for JSON output."""
    if isinstance(obj, Fraction):
        return format_fraction(obj)
    if isinstance(obj, tuple):
        return [_jsonable(x) for x in obj]
    if isinstance(obj, list):
        return [_jsonable(x) for x in obj]
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    return obj


# ---------------------------------------------------------------------------
# 2. Exact symmetric PSD decision / inertia
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class PSDResult:
    is_psd: bool
    is_pd: bool
    rank: int
    positive: int
    zero: int
    negative: int
    reason: str
    method: str
    witness: tuple[Fraction, ...] | None = None
    witness_quadratic_value: Fraction | None = None
    L: tuple[tuple[Fraction, ...], ...] | None = None
    D_diag: tuple[Fraction, ...] | None = None

    def to_dict(self, *, include_factorization: bool = False) -> dict[str, Any]:
        out: dict[str, Any] = {
            "is_psd": self.is_psd,
            "is_pd": self.is_pd,
            "rank": self.rank,
            "inertia": {
                "positive": self.positive,
                "zero": self.zero,
                "negative": self.negative,
            },
            "reason": self.reason,
            "method": self.method,
        }
        if self.witness is not None:
            out["witness"] = _jsonable(self.witness)
            out["witness_quadratic_value"] = _jsonable(self.witness_quadratic_value)
        if include_factorization and self.L is not None and self.D_diag is not None:
            out["L"] = _jsonable(self.L)
            out["D_diag"] = _jsonable(self.D_diag)
        return out


@dataclass(frozen=True)
class InertiaResult:
    positive: int
    zero: int
    negative: int
    method: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "positive": self.positive,
            "zero": self.zero,
            "negative": self.negative,
            "method": self.method,
        }


def quadratic_form(A: Any, x: Any) -> Fraction:
    """Exact x^T A x for a rational symmetric matrix and rational vector."""
    Ap = parse_rational_matrix(A, name="A", square=True, symmetric=True)
    xp = parse_rational_vector(x, name="x")
    n = len(Ap)
    if len(xp) != n:
        raise RationalFormatError(f"quadratic_form: dimension mismatch ({n} vs {len(xp)})")
    total = Fraction(0)
    for i in range(n):
        if xp[i] == 0:
            continue
        row_dot = Fraction(0)
        for j in range(n):
            if xp[j] != 0:
                row_dot += Ap[i][j] * xp[j]
        total += xp[i] * row_dot
    return total


def _symmetric_inertia_parsed(A: list[list[Fraction]]) -> InertiaResult:
    """Exact inertia by congruence with 1x1 and 2x2 pivots.

    * If a remaining diagonal entry is nonzero, eliminate it with a 1x1
      congruence (Schur complement).
    * If all remaining diagonal entries are zero but some off-diagonal entry
      b != 0, eliminate the 2x2 block [[0,b],[b,0]] (inertia (1,1)):
      B^{-1} = [[0,1/b],[1/b,0]].
    * If the remaining block is entirely zero, it contributes only zeros.
    """
    n = len(A)
    S = [row[:] for row in A]
    active = list(range(n))
    positive = zero = negative = 0
    while active:
        k = None
        for idx in active:
            if S[idx][idx] != 0:
                k = idx
                break
        if k is not None:
            d = S[k][k]
            rest = [i for i in active if i != k]
            # Schur complement S_rest <- S_rest - (1/d) v v^T.
            for i in rest:
                factor = S[i][k] / d
                if factor != 0:
                    for j in rest:
                        S[i][j] -= factor * S[k][j]
            if d > 0:
                positive += 1
            else:
                negative += 1
            active = rest
            continue

        # All active diagonal entries are zero.  Look for a nonzero off-diagonal.
        pair = None
        for ai in range(len(active)):
            for aj in range(ai + 1, len(active)):
                i, j = active[ai], active[aj]
                if S[i][j] != 0:
                    pair = (i, j)
                    break
            if pair is not None:
                break
        if pair is None:
            zero += len(active)
            break

        i, j = pair
        b = S[i][j]
        rest = [r for r in active if r != i and r != j]
        # B = [[0,b],[b,0]], B^{-1} = [[0,1/b],[1/b,0]].
        # W^T B^{-1} W has (r,s) entry (S[r,i] S[s,j] + S[r,j] S[s,i]) / b.
        for r in rest:
            for s in rest:
                S[r][s] -= (S[r][i] * S[s][j] + S[r][j] * S[s][i]) / b
        positive += 1
        negative += 1
        active = rest
    return InertiaResult(positive, zero, negative, "exact_congruence_1x1_2x2")


def symmetric_inertia(A: Any) -> InertiaResult:
    """Exact inertia (positive, zero, negative) of a rational symmetric matrix.

    This is the general congruence fallback, including the 2x2 zero-diagonal
    pivot case.  It is also used as an independent cross-check in self-tests.
    """
    Ap = parse_rational_matrix(A, name="A", square=True, symmetric=True)
    return _symmetric_inertia_parsed(Ap)


def _factor_psd_from_pivot_order(
    A: list[list[Fraction]], pivot_order: list[int]
) -> tuple[tuple[tuple[Fraction, ...], ...], tuple[Fraction, ...]]:
    """Build A = L D L^T from the PSD pivot order fixed by congruence.

    The order is folded into the rows of L so the identity holds in original
    coordinates.  D is diagonal with nonnegative rational entries (trailing
    zeros correspond to the null directions).
    """
    n = len(A)
    pivset = set(pivot_order)
    perm = list(pivot_order) + [i for i in range(n) if i not in pivset]
    B = [[A[perm[i]][perm[j]] for j in range(n)] for i in range(n)]
    rank = len(pivot_order)
    Lp = [[Fraction(0)] * n for _ in range(n)]
    D = [Fraction(0)] * n
    for j in range(rank):
        d = B[j][j]
        if d <= 0:
            raise ArithmeticError("internal error: non-positive PSD pivot in factorization")
        D[j] = d
        Lp[j][j] = Fraction(1)
        for i in range(j + 1, n):
            Lp[i][j] = B[i][j] / d
        # Update the trailing Schur complement in place.
        for i in range(j + 1, n):
            factor = Lp[i][j]
            if factor != 0:
                Bj = B[j]
                Bi = B[i]
                for l in range(j + 1, n):
                    Bi[l] -= factor * Bj[l]
    for i in range(rank, n):
        Lp[i][i] = Fraction(1)
    L_orig = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        L_orig[perm[i]] = Lp[i]
    return (
        tuple(tuple(row) for row in L_orig),
        tuple(D),
    )


def psd_decide(A: Any, *, pivot_rule: str = "max_diag") -> PSDResult:
    """Exact PSD decision for a rational symmetric matrix, with certificate data.

    Algorithm (sound and complete over Q, hence over R via exact rational
    witnesses):

    Maintain a congruence-reduced symmetric matrix S with S = R A R^T and:
      1. If some active diagonal S_ii < 0, then x = row_i(R) satisfies
         x^T A x = S_ii < 0; reject.
      2. If some active diagonal S_ii > 0, pivot on it: remove i and replace
         the rest by the exact Schur complement S_rest - v v^T / S_ii.  This is
         a congruence, so PSD-ness is preserved.  Set d = S_ii > 0.
      3. If every active diagonal is zero:
           - if all active entries are zero, the remaining block contributes
             only zero eigenvalues; accept;
           - otherwise some off-diagonal S_ij != 0: for
             x = t * row_i(R) + row_j(R) with t = -sign(S_ij), we get
             x^T A x = 2 t S_ij = -2 |S_ij| < 0; reject.

    For a PSD input every pivot is strictly positive (a PSD matrix with zero
    diagonal has a zero row), so the produced result also carries an exact
    diagonal factorization A = L D L^T with D >= 0.  For non-PSD inputs an
    explicit rational negative-curvature witness x and x^T A x < 0 are
    returned, and the full inertia is computed by the 1x1/2x2 congruence
    fallback for reporting.

    ``pivot_rule`` is ``"max_diag"`` (deterministic: largest positive diagonal,
    smallest index on ties) or ``"first"`` (first positive active diagonal).
    """
    Ap = parse_rational_matrix(A, name="A", square=True, symmetric=True)
    n = len(Ap)
    if n == 0:
        return PSDResult(
            is_psd=True,
            is_pd=True,
            rank=0,
            positive=0,
            zero=0,
            negative=0,
            reason="ok (empty 0x0 matrix)",
            method="exact_congruence",
            L=(),
            D_diag=(),
        )
    if pivot_rule not in ("max_diag", "first"):
        raise ValueError("pivot_rule must be 'max_diag' or 'first'")

    S = [row[:] for row in Ap]
    active = list(range(n))
    # R rows: current reduced coordinate rows expressed in original coordinates,
    # i.e. S_active = R_active A R_active^T where R starts as identity and is
    # updated by R_i <- R_i - (S_ik / d) R_k at each pivot.
    R = [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    pivot_order: list[int] = []
    witness: list[Fraction] | None = None
    witness_reason = ""

    while active:
        neg = next((k for k in active if S[k][k] < 0), None)
        if neg is not None:
            witness = list(R[neg])
            witness_reason = (
                f"negative diagonal {format_fraction(S[neg][neg])} at active index {neg}"
            )
            break

        positives = [k for k in active if S[k][k] > 0]
        if not positives:
            off = None
            for ai in range(len(active)):
                for aj in range(ai + 1, len(active)):
                    i, j = active[ai], active[aj]
                    if S[i][j] != 0:
                        off = (i, j)
                        break
                if off is not None:
                    break
            if off is None:
                # Entire remaining block is zero.
                break
            i, j = off
            b = S[i][j]
            t = Fraction(-1) if b > 0 else Fraction(1)
            witness = [t * R[i][col] + R[j][col] for col in range(n)]
            witness_reason = (
                f"zero diagonal but nonzero off-diagonal ({i},{j})="
                f"{format_fraction(b)}"
            )
            break

        if pivot_rule == "first":
            k = positives[0]
        else:
            k = max(positives, key=lambda idx: (S[idx][idx], -idx))
        d = S[k][k]
        rest = [i for i in active if i != k]
        coeffs = {i: S[i][k] / d for i in rest}
        for i in rest:
            c = coeffs[i]
            if c != 0:
                Ri, Rk = R[i], R[k]
                R[i] = [Ri[col] - c * Rk[col] for col in range(n)]
        for i in rest:
            sik = S[i][k]
            for j in rest:
                S[i][j] -= sik * S[k][j] / d
        pivot_order.append(k)
        active = rest

    if witness is not None:
        qv = quadratic_form(Ap, witness)
        inertia = _symmetric_inertia_parsed(Ap)
        return PSDResult(
            is_psd=False,
            is_pd=False,
            rank=inertia.positive + inertia.negative,
            positive=inertia.positive,
            zero=inertia.zero,
            negative=inertia.negative,
            reason="not PSD: " + witness_reason,
            method="exact_congruence",
            witness=tuple(witness),
            witness_quadratic_value=qv,
        )

    rank = len(pivot_order)
    L, D_diag = _factor_psd_from_pivot_order(Ap, pivot_order)
    return PSDResult(
        is_psd=True,
        is_pd=(rank == n),
        rank=rank,
        positive=rank,
        zero=n - rank,
        negative=0,
        reason="ok (exact rational PSD certificate)",
        method="exact_congruence_ldlt",
        L=L,
        D_diag=D_diag,
    )


# ---------------------------------------------------------------------------
# 2b. Optional exponential principal-minor fallback (small matrices / tests)
# ---------------------------------------------------------------------------


def det_exact(M: Any) -> Fraction:
    """Exact determinant by fraction Gaussian elimination with row pivot."""
    Ap = parse_rational_matrix(M, name="M", square=True)
    n = len(Ap)
    if n == 0:
        return Fraction(1)
    A = [row[:] for row in Ap]
    det = Fraction(1)
    for col in range(n):
        pivot_row = None
        for r in range(col, n):
            if A[r][col] != 0:
                pivot_row = r
                break
        if pivot_row is None:
            return Fraction(0)
        if pivot_row != col:
            A[col], A[pivot_row] = A[pivot_row], A[col]
            det = -det
        pivot = A[col][col]
        det *= pivot
        inv_pivot = Fraction(1) / pivot
        for r in range(col + 1, n):
            if A[r][col] == 0:
                continue
            factor = A[r][col] * inv_pivot
            for c in range(col + 1, n):
                A[r][c] -= factor * A[col][c]
            A[r][col] = Fraction(0)
    return det


def all_principal_minors(A: Any) -> list[tuple[tuple[int, ...], Fraction]]:
    """All nonempty principal minors (index set, exact determinant).

    Exponential in the dimension (2^n - 1 subsets); intended as an independent
    cross-check for small matrices only.  For n > 16 this call still works but
    is intentionally not optimized or silently capped.
    """
    Ap = parse_rational_matrix(A, name="A", square=True, symmetric=True)
    n = len(Ap)
    minors: list[tuple[tuple[int, ...], Fraction]] = []
    for mask in range(1, 1 << n):
        idx = tuple(i for i in range(n) if (mask >> i) & 1)
        sub = [[Ap[i][j] for j in idx] for i in idx]
        minors.append((idx, det_exact(sub)))
    return minors


def psd_via_principal_minors(A: Any) -> bool:
    """Exact PSD decision by the all-principal-minors>=0 theorem.

    A symmetric real matrix is PSD iff every principal minor is >= 0.  This is
    the independent small-dimension fallback used to audit ``psd_decide``.
    """
    Ap = parse_rational_matrix(A, name="A", square=True, symmetric=True)
    n = len(Ap)
    if n == 0:
        return True
    for _, minor in all_principal_minors(Ap):
        if minor < 0:
            return False
    return True


# ---------------------------------------------------------------------------
# 3. Exact verification of a rational PSD factorization Y = L D L^T
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FactorizationResult:
    ok: bool
    reason: str
    n: int | None = None
    r: int | None = None
    d_rank: int | None = None
    symmetric_ok: bool | None = None
    shape_ok: bool | None = None
    d_psd_ok: bool | None = None
    identity_ok: bool | None = None
    max_abs_residual: Fraction | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "ok": self.ok,
            "reason": self.reason,
            "n": self.n,
            "r": self.r,
            "d_rank": self.d_rank,
            "symmetric_ok": self.symmetric_ok,
            "shape_ok": self.shape_ok,
            "d_psd_ok": self.d_psd_ok,
            "identity_ok": self.identity_ok,
            "max_abs_residual": _jsonable(self.max_abs_residual),
        }


def _fail_factorization(reason: str, **kwargs: Any) -> FactorizationResult:
    return FactorizationResult(ok=False, reason=reason, **kwargs)


def verify_factorization(
    Y: Any,
    L: Any,
    *,
    D: Any = None,
    D_diag: Any = None,
    D_blocks: Any = None,
) -> FactorizationResult:
    """Exactly verify ``Y = L D L^T`` with D PSD (diagonal / block diagonal).

    Exactly one of ``D``, ``D_diag``, ``D_blocks`` must be supplied:

    * ``D_diag``: flat list of nonnegative rationals; D = diag(D_diag).
    * ``D_blocks``: list of blocks; each block is either a rational scalar
      (1x1) or a small square symmetric rational matrix (usually 2x2).  The
      blocks are placed on the diagonal in order and each block is checked to
      be PSD by ``psd_decide``.  Thus a 2x2 PSD block such as
      ``[[2, "1/3"], ["1/3", 5]]`` is accepted even if not diagonal.
    * ``D``: dense symmetric rational r x r matrix, checked PSD by
      ``psd_decide`` (a mathematical block-diagonal matrix with one block is
      allowed; use D_blocks to demand explicit small PSD blocks).

    Checks, all exact over Q:
      * Y is square, exactly symmetric;
      * D is symmetric and PSD (each diagonal entry / block);
      * L has shape n x r where r = size(D);
      * recomputed matrix product L D L^T equals Y entrywise (zero residual).
    """
    specs = sum(x is not None for x in (D, D_diag, D_blocks))
    try:
        if specs != 1:
            return _fail_factorization(
                "format error: supply exactly one of D, D_diag, D_blocks"
            )
        # Align with the shared verifier's {"L": ..., "D": [d_i]} shape: a flat
        # list supplied as D is interpreted as the diagonal vector.
        if (
            D is not None
            and isinstance(D, (list, tuple))
            and (len(D) == 0 or not isinstance(D[0], (list, tuple)))
        ):
            D_diag = D
            D = None

        Yp = parse_rational_matrix(Y, name="Y", square=True, symmetric=True)
        n = len(Yp)
        Lp = parse_rational_matrix(L, name="L")
        nL = len(Lp)
        rL = len(Lp[0]) if nL > 0 else 0

        d_psd_ok = True
        d_reason = "ok"
        d_rank: int | None = None
        if D_diag is not None:
            diag = parse_rational_vector(D_diag, name="D_diag")
            r = len(diag)
            Dp = [
                [diag[i] if i == j else Fraction(0) for j in range(r)]
                for i in range(r)
            ]
            negative = [(i, diag[i]) for i in range(r) if diag[i] < 0]
            if negative:
                d_psd_ok = False
                d_reason = (
                    "D_diag has negative entry at index "
                    f"{negative[0][0]}: {format_fraction(negative[0][1])}"
                )
            d_rank = sum(1 for x in diag if x > 0)
        elif D_blocks is not None:
            if not isinstance(D_blocks, (list, tuple)):
                return _fail_factorization(
                    "format error: D_blocks must be a list of scalar or matrix blocks"
                )
            blocks: list[list[list[Fraction]]] = []
            r = 0
            for bi, block in enumerate(D_blocks):
                if isinstance(block, (list, tuple)):
                    Bp = parse_rational_matrix(
                        block, name=f"D_blocks[{bi}]", square=True, symmetric=True
                    )
                else:
                    v = parse_rational(block, name=f"D_blocks[{bi}]")
                    Bp = [[v]]
                if len(Bp) == 0:
                    return _fail_factorization(
                        f"format error: D_blocks[{bi}] is empty"
                    )
                pres = psd_decide(Bp)
                if not pres.is_psd:
                    d_psd_ok = False
                    if d_reason == "ok":
                        d_reason = (
                            f"D_blocks[{bi}] is not PSD: {pres.reason}"
                        )
                blocks.append(Bp)
                r += len(Bp)
            Dp = [[Fraction(0)] * r for _ in range(r)]
            off = 0
            for Bp in blocks:
                bs = len(Bp)
                for i in range(bs):
                    for j in range(bs):
                        Dp[off + i][off + j] = Bp[i][j]
                off += bs
            d_rank = psd_decide(Dp).rank if d_psd_ok else None
        else:
            Dp = parse_rational_matrix(D, name="D", square=True, symmetric=True)
            r = len(Dp)
            pres = psd_decide(Dp)
            d_psd_ok = pres.is_psd
            d_reason = "ok" if pres.is_psd else f"D is not PSD: {pres.reason}"
            d_rank = pres.rank if pres.is_psd else None

        shape_ok = nL == n and rL == r
        if not shape_ok:
            return _fail_factorization(
                f"shape mismatch: Y is {n}x{n}, L is {nL}x{rL}, D is {r}x{r}",
                n=n,
                r=r,
                d_rank=d_rank,
                symmetric_ok=True,
                shape_ok=False,
                d_psd_ok=d_psd_ok,
                identity_ok=False,
            )

        # LD = L * D (n x r), then Y_recomputed = (LD) * L^T (n x n).
        LD = [[Fraction(0)] * r for _ in range(n)]
        for i in range(n):
            Li = Lp[i]
            for k in range(r):
                lik = Li[k]
                if lik == 0:
                    continue
                Dk = Dp[k]
                LDi = LD[i]
                for l in range(r):
                    if Dk[l] != 0:
                        LDi[l] += lik * Dk[l]

        max_abs = Fraction(0)
        identity_ok = True
        for i in range(n):
            LDi = LD[i]
            for j in range(i, n):
                Lj = Lp[j]
                val = Fraction(0)
                for l in range(r):
                    if LDi[l] != 0 and Lj[l] != 0:
                        val += LDi[l] * Lj[l]
                residual = val - Yp[i][j]
                if residual != 0:
                    identity_ok = False
                    if abs(residual) > max_abs:
                        max_abs = abs(residual)
                # Symmetry of Y is already checked, and the recomputed product
                # is symmetric by construction, so check the lower triangle too
                # only via the same residual (identical); no extra work needed.

        ok = bool(identity_ok and d_psd_ok)
        if ok:
            reason = (
                "ok: exact Y = L D L^T verified with PSD D "
                f"(n={n}, r={r}, rank(D)={d_rank})"
            )
        else:
            pieces = []
            if not d_psd_ok:
                pieces.append(d_reason)
            if not identity_ok:
                pieces.append(
                    "identity mismatch: max |(L D L^T - Y)_ij| = "
                    f"{format_fraction(max_abs)}"
                )
            reason = "not verified: " + "; ".join(pieces)
        return FactorizationResult(
            ok=ok,
            reason=reason,
            n=n,
            r=r,
            d_rank=d_rank,
            symmetric_ok=True,
            shape_ok=True,
            d_psd_ok=d_psd_ok,
            identity_ok=identity_ok,
            max_abs_residual=max_abs,
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return _fail_factorization(f"format error: {exc}")


# ---------------------------------------------------------------------------
# 4. Exact Farkas identity / margin / certificate checks
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class LinearCombinationResult:
    ok: bool
    reason: str
    shape: tuple[int, ...] | None
    nonnegative_ok: bool
    identity_ok: bool
    max_abs_residual: Fraction | None
    left: tuple[Fraction, ...] | None
    target: tuple[Fraction, ...] | None
    residual: tuple[Fraction, ...] | None

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(
            {
                "ok": self.ok,
                "reason": self.reason,
                "shape": self.shape,
                "nonnegative_ok": self.nonnegative_ok,
                "identity_ok": self.identity_ok,
                "max_abs_residual": self.max_abs_residual,
                "left": self.left,
                "target": self.target,
                "residual": self.residual,
            }
        )


def check_linear_combination(
    ys: Any,
    objects: Sequence[Any],
    target: Any = None,
    *,
    require_nonnegative: bool = False,
) -> LinearCombinationResult:
    """Exact check of ``sum_k ys[k] * objects[k] == target``.

    Objects may be rational scalars, vectors, or rectangular matrices; all
    must have the same shape as ``target``.  ``target=None`` means the zero
    object of that shape.  A scalar zero target is broadcast to a non-scalar
    object shape.  Every weight and entry is parsed exactly (floats rejected).
    """
    try:
        yp = parse_rational_vector(ys, name="ys")
        objects_list = list(objects)
        if len(objects_list) != len(yp):
            return LinearCombinationResult(
                ok=False,
                reason=f"length mismatch: {len(yp)} weights vs {len(objects_list)} objects",
                shape=None,
                nonnegative_ok=False,
                identity_ok=False,
                max_abs_residual=None,
                left=None,
                target=None,
                residual=None,
            )
        parsed_objs = (
            [parse_rational_object(o, name=f"objects[{k}]") for k, o in enumerate(objects_list)]
            if objects_list
            else []
        )
        nonnegative_ok = all(y >= 0 for y in yp)
        if parsed_objs:
            flat_objs = []
            shape = None
            for o in parsed_objs:
                sh, fl = _flatten_parsed_object(o)
                if shape is None:
                    shape = sh
                elif sh != shape:
                    return LinearCombinationResult(
                        ok=False,
                        reason="shape mismatch among objects",
                        shape=None,
                        nonnegative_ok=nonnegative_ok,
                        identity_ok=False,
                        max_abs_residual=None,
                        left=None,
                        target=None,
                        residual=None,
                    )
                flat_objs.append(fl)
            assert shape is not None
        else:
            shape = ()
            flat_objs = []

        size = len(flat_objs[0]) if flat_objs else 1
        left = [Fraction(0)] * size
        for k, y in enumerate(yp):
            if y == 0:
                continue
            fl = flat_objs[k]
            for idx in range(size):
                left[idx] += y * fl[idx]

        if target is None:
            target_flat = [Fraction(0)] * size
        else:
            tp = parse_rational_object(target, name="target")
            tshape, target_flat = _flatten_parsed_object(tp)
            if tshape != shape:
                # Allow an explicit scalar zero to broadcast.
                if (
                    tshape == ()
                    and len(target_flat) == 1
                    and target_flat[0] == 0
                ):
                    target_flat = [Fraction(0)] * size
                else:
                    return LinearCombinationResult(
                        ok=False,
                        reason=(
                            f"target shape {tshape} does not match object shape {shape}"
                        ),
                        shape=shape,
                        nonnegative_ok=nonnegative_ok,
                        identity_ok=False,
                        max_abs_residual=None,
                        left=tuple(left),
                        target=tuple(target_flat),
                        residual=None,
                    )

        residual = [left[i] - target_flat[i] for i in range(size)]
        max_abs = max((abs(r) for r in residual), default=Fraction(0))
        identity_ok = all(r == 0 for r in residual)
        ok = identity_ok and (nonnegative_ok or not require_nonnegative)
        if ok:
            reason = "ok: exact linear combination identity verified"
        elif not identity_ok and require_nonnegative and not nonnegative_ok:
            reason = (
                "identity mismatch (max residual "
                f"{format_fraction(max_abs)}) and negative weight"
            )
        elif not identity_ok:
            reason = (
                "linear combination mismatch: max |sum - target| = "
                f"{format_fraction(max_abs)}"
            )
        else:
            reason = "negative weight with require_nonnegative=True"
        return LinearCombinationResult(
            ok=ok,
            reason=reason,
            shape=shape,
            nonnegative_ok=nonnegative_ok,
            identity_ok=identity_ok,
            max_abs_residual=max_abs,
            left=tuple(left),
            target=tuple(target_flat),
            residual=tuple(residual),
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return LinearCombinationResult(
            ok=False,
            reason=f"format error: {exc}",
            shape=None,
            nonnegative_ok=False,
            identity_ok=False,
            max_abs_residual=None,
            left=None,
            target=None,
            residual=None,
        )


@dataclass(frozen=True)
class FarkasIdentityResult:
    ok: bool
    reason: str
    relation: str
    identity_ok: bool
    nonnegative_ok: bool
    max_abs_residual: Fraction | None
    left: tuple[Fraction, ...] | None
    target: tuple[Fraction, ...] | None
    shape: tuple[int, ...] | None

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(
            {
                "ok": self.ok,
                "reason": self.reason,
                "relation": self.relation,
                "identity_ok": self.identity_ok,
                "nonnegative_ok": self.nonnegative_ok,
                "max_abs_residual": self.max_abs_residual,
                "left": self.left,
                "target": self.target,
                "shape": self.shape,
            }
        )


def check_farkas_identity(
    ys: Any,
    A_list: Sequence[Any],
    b: Any = None,
    *,
    relation: str = "sum_eq_neg_b",
    require_nonnegative: bool = False,
) -> FarkasIdentityResult:
    """Exact Farkas identity check with explicit sign convention.

    Supported relations:
      * ``"sum_eq_neg_b"`` (default): ``sum_k y_k A_k == -b``;
      * ``"sum_eq_b"``: ``sum_k y_k A_k == b``;
      * ``"sum_eq_zero"``: ``sum_k y_k A_k == 0`` (``b`` is ignored).

    A, b may be rational scalars, vectors, or matrices of matching shape.
    ``require_nonnegative=True`` additionally requires every y_k >= 0
    (the inequality-constraint Farkas convention).  This function checks the
    *matrix/vector identity only*; it does not check a scalar margin, and it
    does not check PSD-ness of the resulting object (use
    ``check_farkas_certificate`` or ``check_farkas_margin`` for those).
    """
    if relation not in ("sum_eq_neg_b", "sum_eq_b", "sum_eq_zero"):
        return FarkasIdentityResult(
            ok=False,
            reason=f"unknown relation {relation!r}",
            relation=relation,
            identity_ok=False,
            nonnegative_ok=False,
            max_abs_residual=None,
            left=None,
            target=None,
            shape=None,
        )
    try:
        target = None
        if relation != "sum_eq_zero":
            if b is None:
                raise RationalFormatError(f"b is required for relation {relation}")
            bp = parse_rational_object(b, name="b")
            target = _negate_parsed_object(bp) if relation == "sum_eq_neg_b" else bp
        comb = check_linear_combination(
            ys,
            A_list,
            target,
            require_nonnegative=require_nonnegative,
        )
        nonnegative_ok = comb.nonnegative_ok
        ok = comb.ok and (nonnegative_ok or not require_nonnegative)
        return FarkasIdentityResult(
            ok=ok,
            reason=comb.reason,
            relation=relation,
            identity_ok=comb.identity_ok,
            nonnegative_ok=nonnegative_ok,
            max_abs_residual=comb.max_abs_residual,
            left=comb.left,
            target=comb.target,
            shape=comb.shape,
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return FarkasIdentityResult(
            ok=False,
            reason=f"format error: {exc}",
            relation=relation,
            identity_ok=False,
            nonnegative_ok=False,
            max_abs_residual=None,
            left=None,
            target=None,
            shape=None,
        )


@dataclass(frozen=True)
class MarginResult:
    ok: bool
    reason: str
    margin: Fraction | None
    b_dot_y: Fraction | None
    nonnegative_ok: bool
    margin_ok: bool

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(
            {
                "ok": self.ok,
                "reason": self.reason,
                "margin": self.margin,
                "b_dot_y": self.b_dot_y,
                "nonnegative_ok": self.nonnegative_ok,
                "margin_ok": self.margin_ok,
            }
        )


def check_farkas_margin(
    ys: Any,
    bs: Any,
    *,
    require_nonnegative: bool = True,
) -> MarginResult:
    """Exact strict Farkas margin check.

    For constraints ``<A_k, X> <= b_k`` (or equalities, where the sign of y is
    free), with ``Y = sum_k y_k A_k >= 0``, a feasible ``X >= 0`` would imply
    ``0 <= <Y, X> = sum_k y_k b_k``.  The certificate refutes feasibility when

        margin := - sum_k y_k b_k  >  0.

    This helper parses exact rationals, checks ``y_k >= 0`` when requested, and
    returns the exact explicit margin.  Zero margin is a failure (not strict).
    """
    try:
        yp = parse_rational_vector(ys, name="ys")
        bp = parse_rational_vector(bs, name="bs")
        if len(yp) != len(bp):
            return MarginResult(
                ok=False,
                reason=f"length mismatch: {len(yp)} weights vs {len(bp)} b values",
                margin=None,
                b_dot_y=None,
                nonnegative_ok=False,
                margin_ok=False,
            )
        nonnegative_ok = all(y >= 0 for y in yp)
        b_dot_y = sum((y * b for y, b in zip(yp, bp)), Fraction(0))
        margin = -b_dot_y
        margin_ok = margin > 0
        ok = margin_ok and (nonnegative_ok or not require_nonnegative)
        if ok:
            reason = (
                "ok: explicit strict Farkas margin = "
                f"{format_fraction(margin)} > 0"
            )
        elif not nonnegative_ok and require_nonnegative:
            reason = "negative Farkas weight with require_nonnegative=True"
        elif margin == 0:
            reason = "margin is exactly 0 (strict positivity required)"
        else:
            reason = f"margin is negative: {format_fraction(margin)}"
        return MarginResult(
            ok=ok,
            reason=reason,
            margin=margin,
            b_dot_y=b_dot_y,
            nonnegative_ok=nonnegative_ok,
            margin_ok=margin_ok,
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return MarginResult(
            ok=False,
            reason=f"format error: {exc}",
            margin=None,
            b_dot_y=None,
            nonnegative_ok=False,
            margin_ok=False,
        )


@dataclass(frozen=True)
class FarkasCertificateResult:
    ok: bool
    reason: str
    identity_ok: bool
    nonnegative_ok: bool
    psd_ok: bool
    margin_ok: bool
    margin: Fraction | None
    factorization_ok: bool | None
    psd_result: PSDResult | None = None
    factorization_result: FactorizationResult | None = None

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "ok": self.ok,
            "reason": self.reason,
            "identity_ok": self.identity_ok,
            "nonnegative_ok": self.nonnegative_ok,
            "psd_ok": self.psd_ok,
            "margin_ok": self.margin_ok,
            "margin": _jsonable(self.margin),
            "factorization_ok": self.factorization_ok,
        }
        if self.psd_result is not None:
            out["psd"] = self.psd_result.to_dict()
        if self.factorization_result is not None:
            out["factorization"] = self.factorization_result.to_dict()
        return out


def _normalize_sym_matrix_obj(obj: Any, *, name: str) -> list[list[Fraction]]:
    """Treat a scalar as a 1x1 symmetric matrix, else parse a square matrix."""
    if isinstance(obj, (list, tuple)):
        return parse_rational_matrix(obj, name=name, square=True, symmetric=True)
    v = parse_rational(obj, name=name)
    return [[v]]


def check_farkas_certificate(
    ys: Any,
    A_list: Sequence[Any],
    b_list: Any,
    *,
    Y: Any = None,
    Y_factorization: dict[str, Any] | None = None,
    require_psd_Y: bool = True,
    require_nonnegative_ys: bool = False,
) -> FarkasCertificateResult:
    """End-to-end exact SDP/LP-style Farkas certificate check over Q.

    Certificate semantics (primal feasibility question):
        find X >= 0 (PSD, or scalar x >= 0 in 1x1) with
        <A_k, X> = b_k  for k=1..K    (equality form), or
        <A_k, X> <= b_k for k=1..K    (inequality form, require y_k >= 0).

    A Farkas refutation is a rational vector y such that

        Y := sum_k y_k A_k  is PSD,
        margin := - sum_k y_k b_k  >  0.

    Then for any feasible X >= 0 one would have
        0 <= <Y, X> = sum_k y_k <A_k, X> = sum_k y_k b_k = -margin < 0,
    a contradiction.  (For inequality constraints with y >= 0, the middle
    equality is replaced by <=, still giving 0 <= ... <= sum y b = -margin.)

    Checks performed exactly:
      1. y and b lengths match A_list length; every scalar rational.
      2. all A_k are symmetric n x n rational matrices (a scalar is 1x1) of
         equal dimension.
      3. Y_sum := sum_k y_k A_k.  If ``Y`` is supplied, it must equal Y_sum
         entrywise exactly; otherwise Y = Y_sum.
      4. If ``Y_factorization`` is supplied it must be a dict with key ``"L"``
         and exactly one of ``"D"``, ``"D_diag"``, ``"D_blocks"`` (see
         ``verify_factorization``); this is checked as Y = L D L^T with PSD D.
         Otherwise ``psd_decide(Y)`` must return PSD (when require_psd_Y).
      5. margin = -sum_k y_k b_k > 0, strictly.
      6. y_k >= 0 for all k when ``require_nonnegative_ys``.

    ``ok`` is True iff every required check passes.
    """
    try:
        yp = parse_rational_vector(ys, name="ys")
        bp = parse_rational_vector(b_list, name="b_list")
        A_raw = list(A_list)
        if not (len(yp) == len(bp) == len(A_raw)):
            return FarkasCertificateResult(
                ok=False,
                reason=(
                    "length mismatch: "
                    f"len(ys)={len(yp)}, len(A_list)={len(A_raw)}, len(b_list)={len(bp)}"
                ),
                identity_ok=False,
                nonnegative_ok=False,
                psd_ok=False,
                margin_ok=False,
                margin=None,
                factorization_ok=None,
            )
        Amats = [
            _normalize_sym_matrix_obj(a, name=f"A_list[{k}]")
            for k, a in enumerate(A_raw)
        ]
        if Amats:
            n = len(Amats[0])
            for k, Am in enumerate(Amats):
                if len(Am) != n:
                    return FarkasCertificateResult(
                        ok=False,
                        reason=f"shape mismatch: A_list[{k}] has dimension {len(Am)}, expected {n}",
                        identity_ok=False,
                        nonnegative_ok=False,
                        psd_ok=False,
                        margin_ok=False,
                        margin=None,
                        factorization_ok=None,
                    )
        else:
            n = 0

        # Exact combination Y_sum = sum y_k A_k.
        Ysum = [[Fraction(0)] * n for _ in range(n)]
        for k, y in enumerate(yp):
            if y == 0:
                continue
            Am = Amats[k]
            for i in range(n):
                for j in range(n):
                    if Am[i][j] != 0:
                        Ysum[i][j] += y * Am[i][j]

        ys_nonnegative = all(y >= 0 for y in yp)
        nonnegative_ok = ys_nonnegative or not require_nonnegative_ys

        identity_ok = True
        Yp = Ysum
        if Y is not None:
            Yp = _normalize_sym_matrix_obj(Y, name="Y")
            if len(Yp) != n:
                return FarkasCertificateResult(
                    ok=False,
                    reason=f"shape mismatch: Y is {len(Yp)}x{len(Yp)}, expected {n}x{n}",
                    identity_ok=False,
                    nonnegative_ok=nonnegative_ok,
                    psd_ok=False,
                    margin_ok=False,
                    margin=None,
                    factorization_ok=None,
                )
            for i in range(n):
                for j in range(n):
                    if Yp[i][j] != Ysum[i][j]:
                        identity_ok = False
                        break
                if not identity_ok:
                    break

        psd_ok = True
        factor_ok: bool | None = None
        psd_res: PSDResult | None = None
        fac_res: FactorizationResult | None = None
        failure_parts: list[str] = []

        if Y_factorization is not None:
            if not isinstance(Y_factorization, dict) or "L" not in Y_factorization:
                psd_ok = False
                factor_ok = False
                failure_parts.append(
                    "Y_factorization must be a dict containing key 'L'"
                )
            else:
                allowed = {"L", "D", "D_diag", "D_blocks"}
                extra = set(Y_factorization) - allowed
                if extra:
                    psd_ok = False
                    factor_ok = False
                    failure_parts.append(
                        f"Y_factorization has unknown keys {sorted(extra)}"
                    )
                else:
                    fac_res = verify_factorization(
                        Yp,
                        Y_factorization["L"],
                        D=Y_factorization.get("D"),
                        D_diag=Y_factorization.get("D_diag"),
                        D_blocks=Y_factorization.get("D_blocks"),
                    )
                    factor_ok = fac_res.ok
                    psd_ok = fac_res.ok
                    if not fac_res.ok:
                        failure_parts.append(
                            "factorization check failed: " + fac_res.reason
                        )
        elif require_psd_Y:
            psd_res = psd_decide(Yp)
            psd_ok = psd_res.is_psd
            if not psd_ok:
                failure_parts.append("Y is not PSD: " + psd_res.reason)

        if not identity_ok:
            failure_parts.append("Y != sum_k y_k A_k (exact matrix mismatch)")
        if not nonnegative_ok:
            failure_parts.append("negative multiplier with require_nonnegative_ys=True")

        b_dot_y = sum((y * b for y, b in zip(yp, bp)), Fraction(0))
        margin = -b_dot_y
        margin_ok = margin > 0
        if not margin_ok:
            if margin == 0:
                failure_parts.append("explicit margin is exactly 0 (must be > 0)")
            else:
                failure_parts.append(
                    f"explicit margin is negative: {format_fraction(margin)}"
                )

        ok = bool(
            identity_ok
            and nonnegative_ok
            and psd_ok
            and margin_ok
        )
        if ok:
            reason = (
                "ok: exact Farkas certificate verified; Y=sum y_k A_k is PSD "
                f"and margin={format_fraction(margin)} > 0"
            )
        else:
            reason = "not verified: " + "; ".join(failure_parts)
        return FarkasCertificateResult(
            ok=ok,
            reason=reason,
            identity_ok=identity_ok,
            nonnegative_ok=nonnegative_ok,
            psd_ok=psd_ok,
            margin_ok=margin_ok,
            margin=margin,
            factorization_ok=factor_ok,
            psd_result=psd_res,
            factorization_result=fac_res,
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return FarkasCertificateResult(
            ok=False,
            reason=f"format error: {exc}",
            identity_ok=False,
            nonnegative_ok=False,
            psd_ok=False,
            margin_ok=False,
            margin=None,
            factorization_ok=None,
        )


# ---------------------------------------------------------------------------
# 5. Exact objective gap computation
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class GapResult:
    ok: bool
    reason: str
    primal: Fraction | None
    dual: Fraction | None
    gap: Fraction | None
    orientation: str
    requirement: str

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(
            {
                "ok": self.ok,
                "reason": self.reason,
                "primal": self.primal,
                "dual": self.dual,
                "gap": self.gap,
                "orientation": self.orientation,
                "requirement": self.requirement,
            }
        )


def exact_objective_gap(
    primal_obj: Any,
    dual_obj: Any,
    *,
    orientation: str = "dual_minus_primal",
) -> Fraction:
    """Exact rational objective gap.

    ``orientation="dual_minus_primal"`` (default) returns dual - primal, the
    standard nonnegative gap for a primal-maximization / dual-minimization
    pair.  ``"primal_minus_dual"`` returns the negative convention.  Inputs are
    parsed strictly (no floats or bools).
    """
    p = parse_rational(primal_obj, name="primal_obj")
    d = parse_rational(dual_obj, name="dual_obj")
    if orientation == "dual_minus_primal":
        return d - p
    if orientation == "primal_minus_dual":
        return p - d
    raise ValueError("orientation must be 'dual_minus_primal' or 'primal_minus_dual'")


def check_objective_gap(
    primal_obj: Any,
    dual_obj: Any,
    *,
    orientation: str = "dual_minus_primal",
    requirement: str = "nonnegative",
) -> GapResult:
    """Check an exact objective gap against a sign requirement.

    requirement: ``"nonnegative"`` (gap >= 0), ``"positive"`` (gap > 0),
    ``"zero"`` (gap == 0), or ``"any"``.
    """
    try:
        p = parse_rational(primal_obj, name="primal_obj")
        d = parse_rational(dual_obj, name="dual_obj")
        gap = exact_objective_gap(p, d, orientation=orientation)
        if requirement == "nonnegative":
            ok = gap >= 0
        elif requirement == "positive":
            ok = gap > 0
        elif requirement == "zero":
            ok = gap == 0
        elif requirement == "any":
            ok = True
        else:
            return GapResult(
                ok=False,
                reason=f"unknown requirement {requirement!r}",
                primal=p,
                dual=d,
                gap=gap,
                orientation=orientation,
                requirement=requirement,
            )
        if ok:
            reason = (
                f"ok: exact gap {format_fraction(gap)} satisfies {requirement}"
            )
        else:
            reason = (
                f"exact gap {format_fraction(gap)} fails requirement {requirement}"
            )
        return GapResult(
            ok=ok,
            reason=reason,
            primal=p,
            dual=d,
            gap=gap,
            orientation=orientation,
            requirement=requirement,
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return GapResult(
            ok=False,
            reason=f"format error: {exc}",
            primal=None,
            dual=None,
            gap=None,
            orientation=orientation,
            requirement=requirement,
        )


@dataclass(frozen=True)
class ThresholdGapResult:
    ok: bool
    reason: str
    value: Fraction | None
    threshold: Fraction | None
    gap: Fraction | None
    orientation: str
    requirement: str

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(
            {
                "ok": self.ok,
                "reason": self.reason,
                "value": self.value,
                "threshold": self.threshold,
                "gap": self.gap,
                "orientation": self.orientation,
                "requirement": self.requirement,
            }
        )


def exact_threshold_gap(
    value: Any,
    threshold: Any,
    *,
    orientation: str = "value_minus_threshold",
) -> Fraction:
    """Exact signed gap between a value (e.g. dual bound) and a threshold."""
    v = parse_rational(value, name="value")
    t = parse_rational(threshold, name="threshold")
    if orientation == "value_minus_threshold":
        return v - t
    if orientation == "threshold_minus_value":
        return t - v
    raise ValueError(
        "orientation must be 'value_minus_threshold' or 'threshold_minus_value'"
    )


def check_threshold_gap(
    value: Any,
    threshold: Any,
    *,
    orientation: str = "value_minus_threshold",
    requirement: str = "positive",
) -> ThresholdGapResult:
    """Check exact value - threshold (or reverse) against a sign requirement."""
    try:
        v = parse_rational(value, name="value")
        t = parse_rational(threshold, name="threshold")
        gap = exact_threshold_gap(v, t, orientation=orientation)
        if requirement == "nonnegative":
            ok = gap >= 0
        elif requirement == "positive":
            ok = gap > 0
        elif requirement == "zero":
            ok = gap == 0
        elif requirement == "any":
            ok = True
        else:
            return ThresholdGapResult(
                ok=False,
                reason=f"unknown requirement {requirement!r}",
                value=v,
                threshold=t,
                gap=gap,
                orientation=orientation,
                requirement=requirement,
            )
        if ok:
            reason = (
                "ok: exact threshold gap "
                f"{format_fraction(gap)} satisfies {requirement}"
            )
        else:
            reason = (
                "exact threshold gap "
                f"{format_fraction(gap)} fails requirement {requirement}"
            )
        return ThresholdGapResult(
            ok=ok,
            reason=reason,
            value=v,
            threshold=t,
            gap=gap,
            orientation=orientation,
            requirement=requirement,
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return ThresholdGapResult(
            ok=False,
            reason=f"format error: {exc}",
            value=None,
            threshold=None,
            gap=None,
            orientation=orientation,
            requirement=requirement,
        )


# ---------------------------------------------------------------------------
# 6. Semantics aligned with checks/verify_rational_farkas.py v1.0.0
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class PSDFactorResult:
    """Result of verifying a PSD factor in the shared verifier's shapes."""

    ok: bool
    reason: str
    kind: str | None = None
    n: int | None = None
    terms: int | None = None
    nonnegative_ok: bool | None = None
    identity_ok: bool | None = None
    max_abs_residual: Fraction | None = None

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(
            {
                "ok": self.ok,
                "reason": self.reason,
                "kind": self.kind,
                "n": self.n,
                "terms": self.terms,
                "nonnegative_ok": self.nonnegative_ok,
                "identity_ok": self.identity_ok,
                "max_abs_residual": self.max_abs_residual,
            }
        )


def verify_psd_factor(matrix: Any, factor: Any) -> PSDFactorResult:
    """Verify the two PSD factor shapes accepted by the shared verifier.

    These are the exact shapes documented for ``certificate.psd_factors`` in
    ``checks/verify_rational_farkas.py`` v1.0.0:

    * ``{"weights": [w_j >= 0], "vectors": [[v_{j,0}, ..., v_{j,n-1}], ...]}``
      proving ``matrix == sum_j w_j v_j v_j^T`` (``len(weights) ==
      len(vectors)``), or
    * ``{"L": [[...]], "D": [d_i >= 0]}`` with ``L`` an exact rational n x n
      matrix and ``D`` a length-n vector, proving
      ``matrix == L diag(D) L^T``.

    The check is exact: every weight/diagonal entry must be >= 0 and the
    recomputed matrix must equal ``matrix`` entrywise with zero residual.
    ``weights``/``vectors`` takes precedence if both pairs are present, matching
    the shared verifier's branch order.
    """
    try:
        Mp = parse_rational_matrix(matrix, name="matrix", square=True, symmetric=True)
        n = len(Mp)
        if not isinstance(factor, dict):
            return PSDFactorResult(
                ok=False,
                reason="factorization must be an object",
                n=n,
            )
        if "weights" in factor and "vectors" in factor:
            weights = parse_rational_vector(factor["weights"], name="weights")
            vectors_raw = factor["vectors"]
            if not isinstance(vectors_raw, (list, tuple)):
                return PSDFactorResult(
                    ok=False,
                    reason="weights/vectors: vectors must be a list",
                    kind="weights_vectors",
                    n=n,
                )
            if len(vectors_raw) != len(weights):
                return PSDFactorResult(
                    ok=False,
                    reason=(
                        "weights/vectors length mismatch: "
                        f"{len(weights)} weights vs {len(vectors_raw)} vectors"
                    ),
                    kind="weights_vectors",
                    n=n,
                )
            nonnegative_ok = all(w >= 0 for w in weights)
            vectors = [
                parse_rational_vector(v, name=f"vectors[{j}]") for j, v in enumerate(vectors_raw)
            ]
            for j, v in enumerate(vectors):
                if len(v) != n:
                    return PSDFactorResult(
                        ok=False,
                        reason=f"vectors[{j}] has length {len(v)}, expected {n}",
                        kind="weights_vectors",
                        n=n,
                    )
            acc = [[Fraction(0)] * n for _ in range(n)]
            for j, w in enumerate(weights):
                if w == 0:
                    continue
                v = vectors[j]
                for a in range(n):
                    va = v[a]
                    if va == 0:
                        continue
                    wa = w * va
                    for b in range(n):
                        vb = v[b]
                        if vb != 0:
                            acc[a][b] += wa * vb
            max_abs = Fraction(0)
            identity_ok = True
            first_mismatch = None
            for a in range(n):
                for b in range(n):
                    res = acc[a][b] - Mp[a][b]
                    if res != 0:
                        identity_ok = False
                        if abs(res) > max_abs:
                            max_abs = abs(res)
                        if first_mismatch is None:
                            first_mismatch = (a, b, acc[a][b], Mp[a][b])
            ok = bool(nonnegative_ok and identity_ok)
            if ok:
                reason = (
                    "ok: verified sum_j w_j v_j v_j^T with "
                    f"{len(weights)} nonnegative rank-one terms"
                )
            elif not nonnegative_ok:
                reason = "negative weight in weights/vectors factor"
            else:
                assert first_mismatch is not None
                a, b, got, want = first_mismatch
                reason = (
                    f"weights/vectors mismatch at ({a},{b}): "
                    f"{format_fraction(got)} != {format_fraction(want)}"
                )
            return PSDFactorResult(
                ok=ok,
                reason=reason,
                kind="weights_vectors",
                n=n,
                terms=len(weights),
                nonnegative_ok=nonnegative_ok,
                identity_ok=identity_ok,
                max_abs_residual=max_abs,
            )

        if "L" in factor and "D" in factor:
            Lp = parse_rational_matrix(factor["L"], name="factor.L", square=True)
            if len(Lp) != n:
                return PSDFactorResult(
                    ok=False,
                    reason=f"factor.L is {len(Lp)}x{len(Lp)}, expected {n}x{n}",
                    kind="L_D",
                    n=n,
                )
            Dp = parse_rational_vector(factor["D"], name="factor.D")
            if len(Dp) != n:
                return PSDFactorResult(
                    ok=False,
                    reason=f"factor.D has length {len(Dp)}, expected {n}",
                    kind="L_D",
                    n=n,
                )
            nonnegative_ok = all(d >= 0 for d in Dp)
            acc = [[Fraction(0)] * n for _ in range(n)]
            for a in range(n):
                for b in range(a, n):
                    s = Fraction(0)
                    for k in range(n):
                        if Dp[k] != 0 and Lp[a][k] != 0 and Lp[b][k] != 0:
                            s += Lp[a][k] * Dp[k] * Lp[b][k]
                    acc[a][b] = s
                    acc[b][a] = s
            max_abs = Fraction(0)
            identity_ok = True
            first_mismatch = None
            for a in range(n):
                for b in range(n):
                    res = acc[a][b] - Mp[a][b]
                    if res != 0:
                        identity_ok = False
                        if abs(res) > max_abs:
                            max_abs = abs(res)
                        if first_mismatch is None:
                            first_mismatch = (a, b, acc[a][b], Mp[a][b])
            ok = bool(nonnegative_ok and identity_ok)
            if ok:
                reason = (
                    "ok: verified L diag(D) L^T with "
                    f"{n} nonnegative D entries"
                )
            elif not nonnegative_ok:
                bad = next(i for i, d in enumerate(Dp) if d < 0)
                reason = (
                    f"negative factor.D entry at index {bad}: "
                    f"{format_fraction(Dp[bad])}"
                )
            else:
                assert first_mismatch is not None
                a, b, got, want = first_mismatch
                reason = (
                    f"L D L^T mismatch at ({a},{b}): "
                    f"{format_fraction(got)} != {format_fraction(want)}"
                )
            return PSDFactorResult(
                ok=ok,
                reason=reason,
                kind="L_D",
                n=n,
                terms=sum(1 for d in Dp if d > 0),
                nonnegative_ok=nonnegative_ok,
                identity_ok=identity_ok,
                max_abs_residual=max_abs,
            )

        return PSDFactorResult(
            ok=False,
            reason="unrecognised factor shape (need weights+vectors or L+D)",
            n=n,
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return PSDFactorResult(ok=False, reason=f"format error: {exc}")


@dataclass(frozen=True)
class BlockFarkasResult:
    """Result for the multi-block system semantics of the shared verifier."""

    ok: bool
    reason: str
    block_psd: dict[str, bool]
    factor_ok: bool | None
    free_checks: dict[str, Fraction]
    free_ok: bool
    margin: Fraction | None
    margin_ok: bool
    nonnegative_ok: bool
    dual_objective: Fraction | None
    block_psd_results: dict[str, PSDResult] | None = None
    factor_results: dict[str, PSDFactorResult] | None = None

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "ok": self.ok,
            "reason": self.reason,
            "block_psd": dict(self.block_psd),
            "factor_ok": self.factor_ok,
            "free_checks": _jsonable(self.free_checks),
            "free_ok": self.free_ok,
            "margin": _jsonable(self.margin),
            "margin_ok": self.margin_ok,
            "nonnegative_ok": self.nonnegative_ok,
            "dual_objective": _jsonable(self.dual_objective),
        }
        if self.block_psd_results is not None:
            out["block_psd_results"] = {
                name: res.to_dict()
                for name, res in self.block_psd_results.items()
            }
        if self.factor_results is not None:
            out["factor_results"] = {
                name: res.to_dict() for name, res in self.factor_results.items()
            }
        return out


def _parse_free_variables(
    free_variables: Any, K: int
) -> list[tuple[str, list[Fraction]]]:
    """Parse free_variables as dict or schema-style list of {name, coeffs}."""
    out: list[tuple[str, list[Fraction]]] = []
    if free_variables is None:
        return out
    if isinstance(free_variables, dict):
        for name, coeffs in free_variables.items():
            if not isinstance(name, str):
                raise RationalFormatError("free_variables keys must be strings")
            vec = parse_rational_vector(coeffs, name=f"free_variables[{name!r}]")
            if len(vec) != K:
                raise RationalFormatError(
                    f"free_variables[{name!r}] has {len(vec)} coeffs, expected {K}"
                )
            out.append((name, vec))
        return out
    if isinstance(free_variables, (list, tuple)):
        seen: set[str] = set()
        for idx, item in enumerate(free_variables):
            if not isinstance(item, dict) or "name" not in item or "coeffs" not in item:
                raise RationalFormatError(
                    f"free_variables[{idx}] must be an object with name and coeffs"
                )
            name = item["name"]
            if not isinstance(name, str):
                raise RationalFormatError(
                    f"free_variables[{idx}].name must be a string"
                )
            if name in seen:
                raise RationalFormatError(f"duplicate free variable name {name!r}")
            seen.add(name)
            vec = parse_rational_vector(
                item["coeffs"], name=f"free_variables[{idx}].coeffs"
            )
            if len(vec) != K:
                raise RationalFormatError(
                    f"free_variables[{idx}].coeffs has {len(vec)} entries, expected {K}"
                )
            out.append((name, vec))
        return out
    raise RationalFormatError("free_variables must be a dict or a list of objects")


def check_farkas_block_system(
    ys: Any,
    C_blocks: Any,
    rhs: Any,
    *,
    free_variables: Any = None,
    psd_factors: Any = None,
    require_nonnegative_ys: bool = False,
) -> BlockFarkasResult:
    """Exact Farkas check in the shared verifier's multi-block convention.

    System semantics (matches ``checks/verify_rational_farkas.py`` v1.0.0):
    for every block ``b``, S_b := sum_k y_k C_{b,k} must be PSD; for every
    free scalar variable v, sum_k y_k F_{v,k} = 0; and
    ``obj := sum_k y_k rhs_k < 0`` strictly, i.e. the explicit margin
    ``-obj > 0``.  This refutes any feasible PSD-block/free-variable solution
    of the system's linear equations.

    Parameters
    ----------
    ys : length-K rational vector
    C_blocks : dict mapping block name -> list of K symmetric rational
        matrices (each block's matrices all have the same dimension).  A list
        of matrices is also accepted and names blocks by integer index.
    rhs : length-K rational vector
    free_variables : optional dict name -> length-K coefficients, or the
        shared verifier's list form ``[{"name": str, "coeffs": [...]}, ...]``
    psd_factors : optional dict block name -> factor dict in either shape
        accepted by ``verify_psd_factor`` (weights+vectors or L+D).  If
        supplied, it must cover exactly the block names, each factor must be
        valid, and the independent exact ``psd_decide`` test still runs on
        every S_b.
    require_nonnegative_ys : if True, require every y_k >= 0 (inequality
        form of the Farkas certificate).
    """
    empty: dict[str, bool] = {}
    try:
        yp = parse_rational_vector(ys, name="ys")
        rhs_p = parse_rational_vector(rhs, name="rhs")
        K = len(yp)
        if len(rhs_p) != K:
            return BlockFarkasResult(
                ok=False,
                reason=f"length mismatch: len(ys)={K}, len(rhs)={len(rhs_p)}",
                block_psd=empty,
                factor_ok=None,
                free_checks={},
                free_ok=False,
                margin=None,
                margin_ok=False,
                nonnegative_ok=False,
                dual_objective=None,
            )
        ys_nonnegative = all(y >= 0 for y in yp)
        nonnegative_ok = ys_nonnegative or not require_nonnegative_ys

        if isinstance(C_blocks, dict):
            blocks_items = list(C_blocks.items())
        elif isinstance(C_blocks, (list, tuple)):
            blocks_items = list(enumerate(C_blocks))
        else:
            raise RationalFormatError(
                "C_blocks must be a dict of block name -> matrix list or a list of blocks"
            )

        block_names: list[str] = []
        S_matrices: dict[str, list[list[Fraction]]] = {}
        for name, coeff_list in blocks_items:
            bname = name if isinstance(name, str) else str(name)
            if bname in S_matrices:
                raise RationalFormatError(f"duplicate block name {bname!r}")
            if not isinstance(coeff_list, (list, tuple)):
                raise RationalFormatError(
                    f"C_blocks[{bname!r}] must be a list of K matrices"
                )
            if len(coeff_list) != K:
                raise RationalFormatError(
                    f"C_blocks[{bname!r}] has {len(coeff_list)} matrices, expected {K}"
                )
            mats = [
                parse_rational_matrix(
                    Ck, name=f"C_blocks[{bname!r}][{k}]", square=True, symmetric=True
                )
                for k, Ck in enumerate(coeff_list)
            ]
            if mats:
                nb = len(mats[0])
                for k, Mk in enumerate(mats):
                    if len(Mk) != nb:
                        raise RationalFormatError(
                            f"C_blocks[{bname!r}][{k}] has dimension {len(Mk)}, expected {nb}"
                        )
            else:
                nb = 0
            Sb = [[Fraction(0)] * nb for _ in range(nb)]
            for k, y in enumerate(yp):
                if y == 0:
                    continue
                Mk = mats[k]
                for i in range(nb):
                    for j in range(nb):
                        if Mk[i][j] != 0:
                            Sb[i][j] += y * Mk[i][j]
            block_names.append(bname)
            S_matrices[bname] = Sb

        psd_results: dict[str, PSDResult] = {}
        block_psd: dict[str, bool] = {}
        for bname in block_names:
            pres = psd_decide(S_matrices[bname])
            psd_results[bname] = pres
            block_psd[bname] = pres.is_psd
        blocks_psd_ok = all(block_psd.values())

        factor_results: dict[str, PSDFactorResult] | None = None
        factor_ok: bool | None = None
        factor_reason = ""
        if psd_factors is not None:
            if not isinstance(psd_factors, dict):
                factor_ok = False
                factor_reason = "psd_factors must be an object keyed by block name"
            else:
                missing = [b for b in block_names if b not in psd_factors]
                extra = [b for b in psd_factors if b not in block_names]
                factor_results = {}
                factor_ok = True
                if missing or extra:
                    factor_ok = False
                    parts = []
                    if missing:
                        parts.append(f"missing blocks: {sorted(missing)}")
                    if extra:
                        parts.append(f"unknown blocks: {sorted(extra)}")
                    factor_reason = "; ".join(parts)
                else:
                    for bname in block_names:
                        fres = verify_psd_factor(
                            S_matrices[bname], psd_factors[bname]
                        )
                        factor_results[bname] = fres
                        if not fres.ok:
                            factor_ok = False
                            if not factor_reason:
                                factor_reason = f"psd_factors[{bname!r}]: {fres.reason}"

        free_checks: dict[str, Fraction] = {}
        try:
            free_items = _parse_free_variables(free_variables, K)
        except RationalFormatError:
            raise
        for name, vec in free_items:
            dot = sum((yp[k] * vec[k] for k in range(K)), Fraction(0))
            free_checks[name] = dot
        free_ok = all(v == 0 for v in free_checks.values())

        dual_objective = sum((yp[k] * rhs_p[k] for k in range(K)), Fraction(0))
        margin = -dual_objective
        margin_ok = dual_objective < 0

        failure_parts: list[str] = []
        if not blocks_psd_ok:
            bad = [b for b in block_names if not block_psd[b]]
            failure_parts.append(f"blocks not PSD: {bad}")
        if factor_ok is False:
            failure_parts.append(factor_reason or "psd_factors invalid")
        if not free_ok:
            bad_free = {k: format_fraction(v) for k, v in free_checks.items() if v != 0}
            failure_parts.append(f"free-variable pairing nonzero: {bad_free}")
        if not nonnegative_ok:
            failure_parts.append("negative multiplier with require_nonnegative_ys=True")
        if not margin_ok:
            failure_parts.append(
                "y.rhs = "
                f"{format_fraction(dual_objective)} is not < 0 "
                f"(margin={format_fraction(margin)})"
            )
        ok = bool(
            blocks_psd_ok
            and free_ok
            and margin_ok
            and nonnegative_ok
            and (factor_ok is not False)
        )
        if ok:
            reason = (
                "ok: exact multi-block Farkas certificate verified; "
                f"{len(block_names)} PSD block(s), y.rhs="
                f"{format_fraction(dual_objective)} < 0, margin="
                f"{format_fraction(margin)} > 0"
            )
        else:
            reason = "not verified: " + "; ".join(failure_parts)
        return BlockFarkasResult(
            ok=ok,
            reason=reason,
            block_psd=block_psd,
            factor_ok=factor_ok,
            free_checks=free_checks,
            free_ok=free_ok,
            margin=margin,
            margin_ok=margin_ok,
            nonnegative_ok=nonnegative_ok,
            dual_objective=dual_objective,
            block_psd_results=psd_results,
            factor_results=factor_results,
        )
    except (RationalFormatError, ValueError, TypeError) as exc:
        return BlockFarkasResult(
            ok=False,
            reason=f"format error: {exc}",
            block_psd={},
            factor_ok=None,
            free_checks={},
            free_ok=False,
            margin=None,
            margin_ok=False,
            nonnegative_ok=False,
            dual_objective=None,
        )


# ---------------------------------------------------------------------------
# CLI demo
# ---------------------------------------------------------------------------


def _demo() -> None:
    """Deterministic human-readable demonstration for captured output."""
    print("== rational_farkas_proto deterministic demo ==")

    psd_inputs = {
        "positive_definite": [[2, 1], [1, 2]],
        "rank1_singular": [[1, 1], [1, 1]],
        "zero_3x3": [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
        "indefinite": [[1, 2], [2, 1]],
        "zero_diag_indefinite": [[0, 1], [1, 0]],
    }
    for name, A in psd_inputs.items():
        res = psd_decide(A)
        print(f"PSD[{name}] =", json.dumps(res.to_dict(include_factorization=False), sort_keys=True))
        if not res.is_psd:
            print(f"  negative witness = {_jsonable(res.witness)}")
            print(f"  x^T A x = {_jsonable(res.witness_quadratic_value)}")

    fac = verify_factorization(
        [[2, 1], [1, 2]], [[1, 0], ["1/2", 1]], D_diag=["2", "3/2"]
    )
    print("verify_factorization_diag =", json.dumps(fac.to_dict(), sort_keys=True))
    fac_block = verify_factorization(
        [[1, 1], [1, 1]], [[1, 0], [0, 1]], D_blocks=[[[1, 1], [1, 1]]]
    )
    print("verify_factorization_block =", json.dumps(fac_block.to_dict(), sort_keys=True))
    wf = verify_psd_factor(
        [[2, 1], [1, 1]], {"weights": ["1", "1"], "vectors": [["1", "0"], ["1", "1"]]}
    )
    print("verify_psd_factor_weights_vectors =", json.dumps(wf.to_dict(), sort_keys=True))
    lf = verify_psd_factor(
        [[2, 1], [1, 2]], {"L": [[1, 0], ["1/2", 1]], "D": ["2", "3/2"]}
    )
    print("verify_psd_factor_L_D =", json.dumps(lf.to_dict(), sort_keys=True))

    # 1x1 SDP toy: X >= 0 cannot satisfy <1, X> <= -1.
    cert = check_farkas_certificate([1], [1], [-1], require_nonnegative_ys=True)
    print("toy_farkas_certificate =", json.dumps(cert.to_dict(), sort_keys=True))

    # Multi-block system: S_x = y1*1 + y2*0, S_z = y1*0 + y2*1 PSD; rhs=(3,-5).
    bf = check_farkas_block_system(
        ["1", "1"],
        {
            "x": [[["1"]], [["0"]]],
            "z": [[["0"]], [["1"]]],
        },
        [3, -5],
        free_variables=[{"name": "t", "coeffs": [1, -1]}],
        psd_factors={
            "x": {"weights": ["1"], "vectors": [["1"]]},
            "z": {"weights": ["1"], "vectors": [["1"]]},
        },
        require_nonnegative_ys=True,
    )
    print("toy_block_farkas =", json.dumps(bf.to_dict(), sort_keys=True))

    # Matrix identity: y=(2,3), A1=diag(1,0), A2=diag(0,1), b=-diag(2,3).
    ident = check_farkas_identity(
        [2, 3],
        [[[1, 0], [0, 0]], [[0, 0], [0, 1]]],
        [[-2, 0], [0, -3]],
        relation="sum_eq_neg_b",
    )
    print("toy_farkas_identity =", json.dumps(ident.to_dict(), sort_keys=True))

    gap = check_objective_gap("21/2", "11", requirement="positive")
    print("objective_gap =", json.dumps(gap.to_dict(), sort_keys=True))


def main(argv: Sequence[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if args == ["--demo"]:
        _demo()
        return 0
    print(
        "usage: rational_farkas_proto.py --demo\n"
        "Run test_rational_farkas_proto.py for the full deterministic self-tests.",
        file=sys.stderr,
    )
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
