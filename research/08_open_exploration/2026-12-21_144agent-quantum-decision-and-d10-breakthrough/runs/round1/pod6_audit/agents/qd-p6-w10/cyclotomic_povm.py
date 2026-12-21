"""Exact Q(zeta_7) arithmetic and exact POVM certificate checks (prototype).

Scope
-----
This module is a dependency-free (stdlib only) exact-arithmetic prototype for a
future exact cyclotomic POVM certificate for C7 strong-square (C7^2), intended
for Pod-2's m=11 construction and for Pod-6's independent audit.  It contains:

  1. ``Z7`` -- an element of K = Q(zeta_7), stored as a canonical 6-tuple of
     ``Fraction`` coefficients of 1, zeta, ..., zeta^5, reduced modulo
     Phi_7(x) = x^6 + x^5 + x^4 + x^3 + x^2 + x + 1.  Exact add, sub, mul,
     inv, div, pow, Galois automorphisms sigma_k: zeta -> zeta^k, complex
     conjugation sigma_{-1}, real-subfield sign decision, field trace and norm.
  2. Exact matrix algebra over K: adjoint, product, trace, Hermitian check,
     quadratic form, and an exact Hermitian LDL^dagger PSD decision with
     exact real-subfield pivots (plus an explicit negative-direction witness
     or negative 2x2 principal minor if the matrix is not PSD).
  3. A rational "Galois trace-form Gram" check: a Hermitian K-matrix M is
     mapped to a rational symmetric matrix H of size 6n x 6n such that
     H >= 0 iff every Galois conjugate sigma_k(M) is PSD.  This is an exact
     rational-only PSD certificate (no algebraic sign oracle needed); it is
     stronger than PSD at the designated embedding and is reported separately.
  4. Exact POVM checks: per-message site sums, sum over messages, exact
     Hermiticity, exact PSD, the aggregate effect E_i = sum_u E_{i,u}, exact
     aggregate Gram G_ij = Tr(rho E_i E_j), exact site-resolved Gram zeros on
     confusable pairs, and exact orthogonality E_{i,u} E_{j,v} = 0 on
     confusable site pairs for distinct messages (with a fast rank-one-vector
     inner-product shortcut).
  5. Strict JSON serialization/deserialization of rationals and Q(zeta_7)
     elements (canonical "p/q" strings only; floats and bools are rejected),
     and a prototype exact POVM manifest verifier
     (``manifest_kind == "povm_code_exact_qzeta7"``).

IMPORTANT audit note on the two normalizations
----------------------------------------------
The pinned verifier ``checks/verify_lower_and_quantum.py`` v1.1.0 defines the
povm_code semantics as

    for every message i:  sum_{u=0}^{48} E_{i,u} = rho,   Tr(rho) = 1,

and orthogonality as E_{i,u} E_{j,v} = 0 for i != j and confusable sites
(u, v).  It does NOT require sum_i E_i = I.  Under this pinned convention the
aggregate effect E_i = sum_u E_{i,u} equals rho for every i, so the aggregate
Gram matrix is

    G_ij = Tr(rho E_i E_j) = Tr(rho^3)   for ALL i, j,

which is a nonzero rank-one matrix when rho is PSD with Tr(rho)=1.  Its
off-diagonal entries are never zero.  Consequently "zero off-diagonal of the
aggregate Gram" is NOT the pinned verifier's orthogonality condition.  The
meaningful Gram zeros live at the site-resolved level:
Tr(rho E_{i,u} E_{j,v}) = 0 for confusable (u,v), i != j.  This module checks
both the pinned semantics and (optionally) the alternative aggregate
normalization sum_i E_i = I, and reports the exact aggregate Gram so the
difference is visible instead of silently conflated.
"""

from __future__ import annotations

from fractions import Fraction
import gzip
import hashlib
import json
import math
import re
from pathlib import Path

__all__ = [
    "DEG", "Z7", "ZERO", "ONE", "ZETA",
    "frac_to_str", "parse_frac_str", "z7_to_json", "z7_from_json",
    "to_jsonable", "mat_to_json", "mat_from_json",
    "zeta_pow", "field_trace", "rational_trace_form",
    "rational_symmetric_ldl", "is_psd_all_galois_conjugates",
    "mat_zero", "mat_eye", "mat_diag", "mat_add", "mat_sub", "mat_scale",
    "mat_mul", "mat_adjoint", "mat_eq", "mat_is_zero", "mat_is_hermitian",
    "mat_trace", "mat_conj", "mat_pow",
    "vec_outer", "vec_inner", "vec_bilinear", "mat_vec", "quad_form",
    "hermitian_ldl", "is_psd_hermitian",
    "default_sites", "c7_square_confusable", "c7_square_sites_ok",
    "aggregate_effects", "aggregate_gram", "site_gram",
    "povm_exact_report", "verify_exact_manifest", "sha256_file",
]

DEG = 6
_P = 7
PHI7_COEFFS = (1, 1, 1, 1, 1, 1, 1)  # x^6 + x^5 + ... + 1

_RATIONAL_STR_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?$")


# ---------------------------------------------------------------------------
# Rationals (canonical, strict; no floats/bools)
# ---------------------------------------------------------------------------

def parse_frac_str(s) -> Fraction:
    """Parse a canonical rational string ``p`` or ``p/q`` (q > 0).

    Rejects floats, bools, decimals ("0.5"), scientific notation, whitespace,
    and non-reduced or non-canonical spellings such as "2/4" or "-0/1".
    """
    if not isinstance(s, str):
        raise TypeError(f"rational must be a string, got {type(s).__name__}")
    if not _RATIONAL_STR_RE.match(s):
        raise ValueError(f"non-canonical rational string: {s!r}")
    if "/" in s:
        p_s, q_s = s.split("/")
        p, q = int(p_s), int(q_s)
        if q <= 0:
            raise ValueError(f"denominator must be positive: {s!r}")
        g = math.gcd(abs(p), q)
        if g != 1:
            raise ValueError(f"rational string not reduced: {s!r}")
        f = Fraction(p, q)
    else:
        f = Fraction(int(s), 1)
    # Reject every non-canonical spelling: "-0", "01", "0/1", "2/1", ...
    if frac_to_str(f) != s:
        raise ValueError(f"non-canonical rational string: {s!r}")
    return f


def frac_to_str(f: Fraction) -> str:
    """Canonical string: ``n`` if denominator 1, else ``n/d`` (d > 0)."""
    f = Fraction(f)
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


def _to_frac(x) -> Fraction:
    if isinstance(x, bool):
        raise TypeError("bool is not a rational")
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return parse_frac_str(x)
    raise TypeError(f"not a rational: {type(x).__name__}")


# ---------------------------------------------------------------------------
# Q(zeta_7)
# ---------------------------------------------------------------------------

def _reduce_poly(coeffs):
    """Reduce a polynomial of arbitrary degree modulo Phi_7(x)."""
    arr = [Fraction(0)] * max(DEG, len(coeffs))
    for i, c in enumerate(coeffs):
        arr[i] = Fraction(c)
    # x^d = x^{d-6} x^6 = -sum_{j=0}^{5} x^{d-6+j}  (descending, exact)
    for d in range(len(arr) - 1, DEG - 1, -1):
        c = arr[d]
        if c:
            for j in range(DEG):
                arr[d - DEG + j] -= c
            arr[d] = Fraction(0)
    return tuple(arr[:DEG])


class Z7:
    """Element of Q(zeta_7) as canonical 6 coefficients of 1, zeta, ..., zeta^5.

    Immutable (the coefficient tuple is never mutated after construction).
    """

    __slots__ = ("c",)

    def __init__(self, coeffs=()):
        if isinstance(coeffs, Z7):
            self.c = coeffs.c
            return
        if isinstance(coeffs, (int, Fraction, str)) and not isinstance(coeffs, bool):
            self.c = _reduce_poly([_to_frac(coeffs)])
            return
        vals = [_to_frac(x) for x in coeffs]
        if len(vals) <= DEG:
            vals = vals + [Fraction(0)] * (DEG - len(vals))
            self.c = tuple(vals)
        else:
            self.c = _reduce_poly(vals)

    # -- constructors ------------------------------------------------------
    @classmethod
    def zero(cls):
        return cls(())

    @classmethod
    def one(cls):
        return cls((1,))

    @classmethod
    def zeta(cls):
        return cls((0, 1, 0, 0, 0, 0))

    # -- predicates / equality --------------------------------------------
    def __bool__(self):
        return any(self.c)

    def is_zero(self) -> bool:
        return not any(self.c)

    def __eq__(self, other):
        if isinstance(other, Z7):
            return self.c == other.c
        return NotImplemented

    def __ne__(self, other):
        r = self.__eq__(other)
        if r is NotImplemented:
            return r
        return not r

    def __hash__(self):
        return hash(self.c)

    # -- additive group ----------------------------------------------------
    def __neg__(self):
        return Z7(tuple(-a for a in self.c))

    def __add__(self, other):
        if not isinstance(other, Z7):
            if isinstance(other, (int, Fraction)):
                other = Z7(other)
            else:
                return NotImplemented
        return Z7(tuple(a + b for a, b in zip(self.c, other.c)))

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if not isinstance(other, Z7):
            if isinstance(other, (int, Fraction)):
                other = Z7(other)
            else:
                return NotImplemented
        return Z7(tuple(a - b for a, b in zip(self.c, other.c)))

    def __rsub__(self, other):
        if isinstance(other, (int, Fraction)):
            return Z7(other).__sub__(self)
        return NotImplemented

    # -- multiplication ----------------------------------------------------
    def __mul__(self, other):
        if not isinstance(other, Z7):
            if isinstance(other, (int, Fraction)):
                other = Z7(other)
            else:
                return NotImplemented
        a, b = self.c, other.c
        if not any(a) or not any(b):
            return ZERO
        conv = [Fraction(0)] * (2 * DEG - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        conv[i + j] += ai * bj
        return Z7(_reduce_poly(conv))

    def __rmul__(self, other):
        return self.__mul__(other)

    def inv(self):
        """Exact multiplicative inverse via a 6x6 rational linear solve."""
        if not any(self.c):
            raise ZeroDivisionError("zero has no inverse in Q(zeta_7)")
        cols = []
        for j in range(DEG):
            cols.append((self * zeta_pow(j)).c)
        A = [[cols[j][i] for j in range(DEG)] for i in range(DEG)]
        rhs = [Fraction(1)] + [Fraction(0)] * (DEG - 1)
        sol = _solve_linear_fraction(A, rhs)
        return Z7(sol)

    def __truediv__(self, other):
        if not isinstance(other, Z7):
            if isinstance(other, (int, Fraction)):
                other = Z7(other)
            else:
                return NotImplemented
        return self * other.inv()

    def __rtruediv__(self, other):
        if isinstance(other, (int, Fraction)):
            return Z7(other) * self.inv()
        return NotImplemented

    def __pow__(self, n):
        if not isinstance(n, int):
            raise TypeError("exponent must be int")
        if n < 0:
            return self.inv() ** (-n)
        result = ONE
        base = self
        e = n
        while e:
            if e & 1:
                result = result * base
            e >>= 1
            if e:
                base = base * base
        return result

    # -- Galois action and conjugation ------------------------------------
    def galois(self, k: int):
        """sigma_k: zeta -> zeta^k, for k in {1,...,6} (k coprime to 7)."""
        k = int(k) % _P
        if k == 0:
            raise ValueError("galois exponent must be coprime to 7")
        out = [Fraction(0)] * DEG
        for j, a in enumerate(self.c):
            if not a:
                continue
            e = (k * j) % _P
            if e <= DEG - 1:
                out[e] += a
            else:  # e == 6: zeta^6 = -(1 + zeta + ... + zeta^5)
                for t in range(DEG):
                    out[t] -= a
        return Z7(out)

    def conj(self):
        """Complex conjugation sigma_{-1} = sigma_6: zeta -> zeta^{-1}."""
        return self.galois(_P - 1)

    def is_real(self) -> bool:
        """True iff fixed by complex conjugation (lies in Q(zeta_7)^+)."""
        return self == self.conj()

    def norm(self) -> Fraction:
        """Field norm N_{K/Q}(x) = prod_{k=1}^{6} sigma_k(x), a rational."""
        prod = ONE
        for k in range(1, _P):
            prod = prod * self.galois(k)
        if not prod.is_real() or any(prod.c[1:]):
            raise ArithmeticError("norm did not land in Q")
        return prod.c[0]

    def real_coords(self):
        """Coordinates (y0, y1, y2) with x = y0 + y1*a + y2*a^2, a = zeta+zeta^-1.

        Requires x real.  Uses a = zeta + zeta^6, a^2 = 2 + zeta^2 + zeta^5,
        and the relation 1 + a + (zeta^2+zeta^5) + (zeta^3+zeta^4) = 0.
        """
        if not self.is_real():
            raise ValueError("element is not real")
        a = self.c
        if a[1] != 0 or a[2] != a[5] or a[3] != a[4]:
            raise ArithmeticError("unexpected real-basis coefficients")
        y0 = a[0] - 2 * a[2] + a[3]
        y1 = -a[3]
        y2 = a[2] - a[3]
        return (y0, y1, y2)

    def sign_real(self) -> int:
        """Exact sign (-1, 0, +1) at the embedding zeta -> exp(2*pi*i/7).

        The maximal real subfield is Q(a) with a = 2*cos(2*pi/7) the unique
        root in (1, 2) of p(t) = t^3 + t^2 - 2t - 1 (p is strictly increasing
        there).  We isolate a by exact rational bisection and evaluate
        y0 + y1 t + y2 t^2 by exact interval arithmetic until the sign is
        determined.  For a nonzero real element this terminates because the
        interval shrinks to a point and r(a) != 0 (a has degree 3).
        """
        if not self.is_real():
            raise ValueError("sign_real requires a real element")
        if not any(self.c):
            return 0
        y0, y1, y2 = self.real_coords()
        if not (y0 or y1 or y2):
            return 0
        while True:
            lo, hi = _ALPHA_BOX["lo"], _ALPHA_BOX["hi"]
            t1a, t1b = y1 * lo, y1 * hi
            t2a, t2b = y2 * lo * lo, y2 * hi * hi
            lower = y0 + min(t1a, t1b) + min(t2a, t2b)
            upper = y0 + max(t1a, t1b) + max(t2a, t2b)
            if lower > 0:
                return 1
            if upper < 0:
                return -1
            _refine_alpha_box()

    # -- diagnostics / serialization --------------------------------------
    def to_complex(self):
        """Float64 diagnostic value (NEVER used in any exact check)."""
        zr = math.cos(2.0 * math.pi / 7.0)
        zi = math.sin(2.0 * math.pi / 7.0)
        pr, pi = 1.0, 0.0
        rr, ri = 0.0, 0.0
        for a in self.c:
            fa = float(a)
            rr += fa * pr
            ri += fa * pi
            pr, pi = pr * zr - pi * zi, pr * zi + pi * zr
        return complex(rr, ri)

    def __repr__(self):
        return "Z7(" + ",".join(frac_to_str(a) for a in self.c) + ")"

    def __str__(self):
        terms = []
        for j, a in enumerate(self.c):
            if not a:
                continue
            if j == 0:
                terms.append(frac_to_str(a))
            elif j == 1:
                terms.append(f"{frac_to_str(a)}*zeta")
            else:
                terms.append(f"{frac_to_str(a)}*zeta^{j}")
        return " + ".join(terms) if terms else "0"


# Isolating box for a = 2*cos(2*pi/7), the unique root of p(t) in (1, 2).
# Refined lazily by exact rational bisection; shared across calls.
_ALPHA_BOX = {"lo": Fraction(1), "hi": Fraction(2)}


def _p_alpha(t: Fraction) -> Fraction:
    return t * t * t + t * t - 2 * t - 1


def _refine_alpha_box():
    lo, hi = _ALPHA_BOX["lo"], _ALPHA_BOX["hi"]
    mid = (lo + hi) / 2
    val = _p_alpha(mid)
    if val == 0:
        # Cannot happen (rational root theorem: only +-1, neither is a root).
        raise ArithmeticError("unexpected rational root of alpha minimal polynomial")
    if val < 0:  # p increasing on [1,2]; root > mid
        lo = mid
    else:
        hi = mid
    _ALPHA_BOX["lo"], _ALPHA_BOX["hi"] = lo, hi


ZERO = Z7(())


def zeta_pow(n: int) -> Z7:
    """zeta^n for any integer n (reduced mod 7 then mod Phi_7)."""
    e = n % _P
    if e <= DEG - 1:
        c = [Fraction(0)] * DEG
        c[e] = Fraction(1)
        return Z7(c)
    # e == 6: -(1 + zeta + ... + zeta^5)
    return Z7([Fraction(-1)] * DEG)


ONE = Z7.one()
ZETA = Z7.zeta()


def field_trace(x: Z7) -> Fraction:
    """Field trace Tr_{K/Q}(x) = 6*c0 - (c1+c2+c3+c4+c5), a rational."""
    c = x.c
    return 6 * c[0] - (c[1] + c[2] + c[3] + c[4] + c[5])


def _solve_linear_fraction(A, b):
    """Exact Gaussian elimination over Q for a square system."""
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("singular rational matrix")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


# ---------------------------------------------------------------------------
# Strict JSON serialization
# ---------------------------------------------------------------------------

def z7_to_json(x: Z7):
    """Encode as a 6-list of canonical rational strings."""
    return [frac_to_str(a) for a in x.c]


def z7_from_json(v) -> Z7:
    """Decode a 6-list of canonical rational strings; floats/bools rejected."""
    if not isinstance(v, list) or len(v) != DEG:
        raise ValueError("a Q(zeta_7) element must be a list of 6 rational strings")
    return Z7([parse_frac_str(s) for s in v])


def to_jsonable(x):
    """Recursively convert exact values to JSON-safe canonical values."""
    if isinstance(x, Z7):
        return {"qzeta7": z7_to_json(x)}
    if isinstance(x, Fraction):
        return frac_to_str(x)
    if isinstance(x, bool) or isinstance(x, int) or isinstance(x, str) or x is None:
        return x
    if isinstance(x, float):
        return x
    if isinstance(x, dict):
        return {str(k): to_jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [to_jsonable(v) for v in x]
    raise TypeError(f"cannot make JSON-safe: {type(x).__name__}")


def mat_to_json(A):
    """Encode a matrix of Z7 as nested lists of 6 rational strings."""
    return [[z7_to_json(x) for x in row] for row in A]


def mat_from_json(rows) -> list:
    """Decode a matrix of Z7 from nested lists of 6 rational strings."""
    if not isinstance(rows, list) or not rows:
        raise ValueError("matrix must be a non-empty list of rows")
    n = len(rows)
    out = []
    for row in rows:
        if not isinstance(row, list) or len(row) != n:
            raise ValueError("matrix must be square")
        out.append([z7_from_json(v) for v in row])
    return out


def vec_to_json(v):
    return [z7_to_json(x) for x in v]


def vec_from_json(v) -> list:
    if not isinstance(v, list) or not v:
        raise ValueError("vector must be a non-empty list")
    return [z7_from_json(x) for x in v]


# ---------------------------------------------------------------------------
# Matrix algebra over Q(zeta_7)
# ---------------------------------------------------------------------------

def _as_z7(x):
    if isinstance(x, Z7):
        return x
    if isinstance(x, bool):
        raise TypeError("bool is not a field element")
    if isinstance(x, (int, Fraction, str)):
        return Z7(x)
    raise TypeError(f"cannot coerce to Z7: {type(x).__name__}")


def as_z7_matrix(A):
    """Coerce a nested square matrix to Z7 entries."""
    if not isinstance(A, (list, tuple)) or not A:
        raise ValueError("matrix must be a non-empty list of rows")
    n = len(A)
    out = []
    for row in A:
        if not isinstance(row, (list, tuple)) or len(row) != n:
            raise ValueError("matrix must be square")
        out.append([_as_z7(x) for x in row])
    return out


def as_z7_vector(v):
    if not isinstance(v, (list, tuple)):
        raise ValueError("vector must be a list")
    return [_as_z7(x) for x in v]


def mat_zero(n, m=None):
    if m is None:
        m = n
    return [[ZERO for _ in range(m)] for _ in range(n)]


def mat_eye(n, scalar=None):
    s = ONE if scalar is None else _as_z7(scalar)
    A = mat_zero(n)
    for i in range(n):
        A[i][i] = s
    return A


def mat_diag(vals):
    vals = [_as_z7(v) for v in vals]
    n = len(vals)
    A = mat_zero(n)
    for i in range(n):
        A[i][i] = vals[i]
    return A


def mat_copy(A):
    return [row[:] for row in A]


def mat_add(A, B):
    n = len(A)
    m = len(A[0])
    return [[A[i][j] + B[i][j] for j in range(m)] for i in range(n)]


def mat_sub(A, B):
    n = len(A)
    m = len(A[0])
    return [[A[i][j] - B[i][j] for j in range(m)] for i in range(n)]


def mat_scale(A, s):
    s = _as_z7(s)
    return [[x * s for x in row] for row in A]


def mat_conj(A):
    return [[x.conj() for x in row] for row in A]


def mat_adjoint(A):
    """A^dagger = conj(A^T)."""
    n = len(A)
    m = len(A[0])
    return [[A[j][i].conj() for j in range(n)] for i in range(m)]


def mat_mul(A, B):
    """Exact matrix product with zero-skipping (valuable for sparse effects)."""
    n = len(A)
    k = len(A[0])
    m = len(B[0])
    C = [[ZERO for _ in range(m)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for t in range(k):
            a = Ai[t]
            if not a:
                continue
            Bt = B[t]
            for j in range(m):
                b = Bt[j]
                if b:
                    Ci[j] = Ci[j] + a * b
    return C


def mat_pow(A, e):
    if e < 0:
        raise ValueError("negative matrix powers not implemented")
    n = len(A)
    R = mat_eye(n)
    B = A
    while e:
        if e & 1:
            R = mat_mul(R, B)
        e >>= 1
        if e:
            B = mat_mul(B, B)
    return R


def mat_eq(A, B):
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        return False
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def mat_is_zero(A):
    return all(not x for row in A for x in row)


def mat_is_hermitian(A):
    n = len(A)
    for i in range(n):
        if len(A[i]) != n:
            return False
        for j in range(n):
            if A[i][j] != A[j][i].conj():
                return False
    return True


def mat_trace(A):
    s = ZERO
    for i in range(len(A)):
        s = s + A[i][i]
    return s


def mat_vec(A, v):
    n = len(A)
    m = len(A[0])
    out = []
    for i in range(n):
        s = ZERO
        for j in range(m):
            if A[i][j] and v[j]:
                s = s + A[i][j] * v[j]
        out.append(s)
    return out


def vec_inner(u, v):
    """Hermitian inner product <u, v> = u^dagger v = sum_i conj(u_i) v_i."""
    s = ZERO
    for a, b in zip(u, v):
        if a and b:
            s = s + a.conj() * b
    return s


def vec_bilinear(u, M, v):
    """u^dagger M v."""
    return vec_inner(u, mat_vec(M, v))


def vec_outer(w):
    """Rank-one Hermitian effect w w^dagger."""
    return [[w[i] * w[j].conj() for j in range(len(w))] for i in range(len(w))]


def quad_form(v, M):
    """v^dagger M v (exact)."""
    return vec_inner(v, mat_vec(M, v))


# ---------------------------------------------------------------------------
# Exact Hermitian PSD decision (embedding zeta -> exp(2*pi*i/7))
# ---------------------------------------------------------------------------

def _ldl_witness(L, k):
    """Vector v (length k+1) with v^dagger M_lead v = D_k for L D L^dagger."""
    v = [ZERO] * (k + 1)
    v[k] = ONE
    for i in range(k - 1, -1, -1):
        s = ZERO
        for j in range(i + 1, k + 1):
            lij = L[j][i]
            if lij and v[j]:
                s = s + lij.conj() * v[j]
        v[i] = -s
    return v


def hermitian_ldl(M, include_L=False):
    """Exact Hermitian LDL^dagger factorisation / PSD decision.

    Returns a dict with:
      hermitian, psd, pd, rank, pivots (diagonal D entries), pivot_signs,
      factorization_verified (M == L D L^dagger, checked exactly),
      and if not PSD one of:
        - negative_pivot_index / negative_pivot / witness / witness_quad
          (witness_quad == negative_pivot < 0), or
        - reason "zero_diagonal_nonzero_offdiagonal" with indices and the
          negative 2x2 principal minor determinant -a*conj(a).

    Positivity pivots are decided by the exact real-subfield sign oracle at
    the designated embedding.  No floating point is used anywhere.
    """
    n = len(M)
    if not mat_is_hermitian(M):
        return {"hermitian": False, "psd": False, "pd": False, "rank": None,
                "reason": "not_hermitian"}
    S = mat_copy(M)
    L = mat_eye(n)
    D = [ZERO] * n
    pivots = []
    for k in range(n):
        d = S[k][k]
        if not d.is_real():
            # Hermitian input guarantees real diagonals; defensive check.
            return {"hermitian": True, "psd": False, "pd": False, "rank": None,
                    "reason": "nonreal_diagonal", "negative_pivot_index": k}
        s = d.sign_real()
        if s < 0:
            lead = [row[:k + 1] for row in M[:k + 1]]
            v = _ldl_witness(L, k)
            q = quad_form(v, lead)
            return {"hermitian": True, "psd": False, "pd": False, "rank": k,
                    "pivots": pivots, "pivot_signs": [p.sign_real() for p in pivots],
                    "negative_pivot_index": k, "negative_pivot": d,
                    "witness": v, "witness_quad": q,
                    "witness_verified": q == d}
        if s == 0:
            jj = None
            for j in range(k + 1, n):
                if S[k][j]:
                    jj = j
                    break
            if jj is not None:
                a = S[k][jj]
                neg_det = -(a * a.conj())
                return {"hermitian": True, "psd": False, "pd": False, "rank": k,
                        "pivots": pivots, "pivot_signs": [p.sign_real() for p in pivots],
                        "reason": "zero_diagonal_nonzero_offdiagonal",
                        "indices": [k, jj], "value": a,
                        "negative_2x2_det": neg_det,
                        "negative_2x2_det_sign": neg_det.sign_real()}
            D[k] = ZERO
            pivots.append(ZERO)
            continue
        # s > 0: eliminate
        D[k] = d
        pivots.append(d)
        for i in range(k + 1, n):
            if S[i][k]:
                L[i][k] = S[i][k] / d
        for i in range(k + 1, n):
            lik = L[i][k]
            if not lik:
                continue
            for j in range(k + 1, n):
                ljk = L[j][k]
                if ljk:
                    S[i][j] = S[i][j] - lik * d * ljk.conj()
    recon = mat_mul(mat_mul(L, mat_diag(D)), mat_adjoint(L))
    fact_ok = mat_eq(recon, M)
    rank = sum(1 for d in D if d)
    out = {"hermitian": True, "psd": True, "pd": rank == n, "rank": rank,
           "pivots": pivots, "pivot_signs": [p.sign_real() for p in pivots],
           "factorization_verified": fact_ok}
    if include_L:
        out["L"] = L
        out["D"] = D
    return out


def is_psd_hermitian(M) -> bool:
    """Exact PSD at zeta -> exp(2*pi*i/7)."""
    return bool(hermitian_ldl(M)["psd"])


# ---------------------------------------------------------------------------
# Rational trace-form Gram: exact PSD for ALL Galois conjugates at once
# ---------------------------------------------------------------------------

def rational_trace_form(M):
    """Map Hermitian M over K (n x n) to rational symmetric H (6n x 6n).

    H[(i,a),(j,b)] = Tr_{K/Q}(zeta^{b-a} * M[i][j]).
    Then for X in Q^{6n} representing x in K^n (basis zeta^0..zeta^5),
    X^T H X = Tr_{K/Q}(x^dagger M x) = sum_{k=1}^{6} sigma_k(x)^dagger
    sigma_k(M) sigma_k(x).  Hence H >= 0 iff sigma_k(M) >= 0 for every
    Galois conjugate k (including the designated complex embedding k=1).
    """
    n = len(M)
    H = [[Fraction(0)] * (6 * n) for _ in range(6 * n)]
    for i in range(n):
        for j in range(n):
            Mij = M[i][j]
            for a in range(DEG):
                for b in range(DEG):
                    e = (b - a) % _P
                    H[6 * i + a][6 * j + b] = field_trace(zeta_pow(e) * Mij)
    return H


def rational_symmetric_ldl(H):
    """Exact rational symmetric LDL^T PSD decision (Fraction pivots only)."""
    n = len(H)
    S = [[Fraction(H[i][j]) for j in range(n)] for i in range(n)]
    pivots = []
    rank = 0
    for k in range(n):
        d = S[k][k]
        if d < 0:
            return {"psd": False, "pd": False, "rank": rank,
                    "negative_pivot_index": k, "negative_pivot": d}
        if d == 0:
            for j in range(k + 1, n):
                if S[k][j] != 0:
                    return {"psd": False, "pd": False, "rank": rank,
                            "reason": "zero_diagonal_nonzero_offdiagonal",
                            "indices": [k, j]}
            pivots.append(Fraction(0))
            continue
        rank += 1
        pivots.append(d)
        for i in range(k + 1, n):
            lik = S[i][k] / d
            if lik:
                for j in range(k + 1, n):
                    S[i][j] -= lik * S[k][j]
    return {"psd": True, "pd": rank == n, "rank": rank, "pivots": pivots}


def is_psd_all_galois_conjugates(M):
    """Exact rational-only sufficient PSD certificate (all conjugates PSD)."""
    if not mat_is_hermitian(M):
        return {"hermitian": False, "psd_all_conjugates": False}
    H = rational_trace_form(M)
    # H must be symmetric for Hermitian M (exact rational check).
    sym = all(H[i][j] == H[j][i] for i in range(len(H)) for j in range(len(H)))
    res = rational_symmetric_ldl(H) if sym else {"psd": False, "reason": "not_symmetric"}
    return {"hermitian": True, "trace_form_size": len(H),
            "trace_form_symmetric": sym,
            "psd_all_conjugates": bool(res.get("psd", False)),
            "rank": res.get("rank"), "pd": res.get("pd", False),
            "pivots": res.get("pivots", [])}


# ---------------------------------------------------------------------------
# C7 strong-square graph helpers
# ---------------------------------------------------------------------------

def default_sites():
    """Effect-axis order used by the pinned verifier: [[x,y] for x then y]."""
    return [[x, y] for x in range(7) for y in range(7)]


def c7_square_confusable(p, q) -> bool:
    """Confusable in C7 strong-square: cyclic distance <= 1 in both coords."""
    dx = abs(int(p[0]) - int(q[0]))
    dy = abs(int(p[1]) - int(q[1]))
    return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1


def c7_square_sites_ok(sites) -> bool:
    if not isinstance(sites, (list, tuple)) or len(sites) != 49:
        return False
    seen = set()
    for item in sites:
        if not isinstance(item, (list, tuple)) or len(item) != 2:
            return False
        x, y = item
        if isinstance(x, bool) or isinstance(y, bool) or not isinstance(x, int) or not isinstance(y, int):
            return False
        if not (0 <= x <= 6 and 0 <= y <= 6):
            return False
        seen.add((x, y))
    return len(seen) == 49


def _confusable_pairs(sites):
    coords = [(int(a), int(b)) for a, b in sites]
    return [(u, v) for u in range(49) for v in range(49)
            if c7_square_confusable(coords[u], coords[v])]


# ---------------------------------------------------------------------------
# POVM helpers
# ---------------------------------------------------------------------------

def aggregate_effects(effects):
    """E_i = sum_u E_{i,u}: list of m matrices."""
    out = []
    for msg in effects:
        acc = mat_zero(len(msg[0]))
        for E in msg:
            acc = mat_add(acc, E)
        out.append(acc)
    return out


def aggregate_gram(rho, effects):
    """G_ij = Tr(rho E_i E_j) for aggregate E_i = sum_u E_{i,u}."""
    E = aggregate_effects(effects)
    m = len(E)
    G = [[ZERO for _ in range(m)] for _ in range(m)]
    for i in range(m):
        rEi = mat_mul(rho, E[i])
        for j in range(m):
            G[i][j] = mat_trace(mat_mul(rEi, E[j]))
    return G


def site_gram(rho, effects):
    """Site-resolved Gram G[(i,u),(j,v)] = Tr(rho E_{i,u} E_{j,v})."""
    m = len(effects)
    nv = len(effects[0])
    r = len(rho)
    G = [[ZERO for _ in range(m * nv)] for _ in range(m * nv)]
    for i in range(m):
        for u in range(nv):
            rE = mat_mul(rho, effects[i][u])
            for j in range(m):
                for v in range(nv):
                    if mat_is_zero(effects[j][v]):
                        continue
                    G[i * nv + u][j * nv + v] = mat_trace(mat_mul(rE, effects[j][v]))
    return G


def _add_check(checks, name, ok, **details):
    entry = {"ok": bool(ok)}
    entry.update(details)
    checks[name] = entry


def _coerce_effect_array(effects):
    """Convert nested list m x 49 x r x r to Z7; return None if malformed."""
    if not isinstance(effects, (list, tuple)) or not effects:
        return None
    m = len(effects)
    try:
        nv = len(effects[0])
        r = len(effects[0][0])
        out = []
        for i in range(m):
            if len(effects[i]) != nv:
                return None
            msg = []
            for u in range(nv):
                mat = effects[i][u]
                if len(mat) != r:
                    return None
                rows = []
                for a in range(r):
                    if len(mat[a]) != r:
                        return None
                    rows.append([_as_z7(x) for x in mat[a]])
                msg.append(rows)
            out.append(msg)
        return out
    except Exception:
        return None


def _coerce_vector_array(vectors):
    if not isinstance(vectors, (list, tuple)) or not vectors:
        return None
    try:
        m = len(vectors)
        nv = len(vectors[0])
        r = len(vectors[0][0])
        out = []
        for i in range(m):
            if len(vectors[i]) != nv:
                return None
            msg = []
            for u in range(nv):
                vec = vectors[i][u]
                if len(vec) != r:
                    return None
                msg.append([_as_z7(x) for x in vec])
            out.append(msg)
        return out
    except Exception:
        return None


def povm_exact_report(rho, effects=None, vectors=None, sites=None, m=None,
                      expected_rank=None,
                      completeness_convention="per_message_rho",
                      require_sum_to_identity=False,
                      effect_psd_mode="auto",
                      require_aggregate_gram_zero=False,
                      check_site_gram_confusable=True,
                      jsonable=True):
    """Run all exact POVM checks; return a deterministic JSON-safe report.

    Parameters
    ----------
    rho : r x r nested list of Z7 / int / Fraction / canonical rational string.
    effects : optional m x 49 x r x r nested list over Q(zeta_7).
    vectors : optional m x 49 x r nested list over Q(zeta_7), rank-one effects
              E_{i,u} = w_{i,u} w_{i,u}^dagger.
    sites : optional permutation of all 49 vertices of C7 strong-square.
    m : expected message count (inferred from effects/vectors if None).
    expected_rank : declared rank; the pinned verifier requires rank == r and
              rho full rank.  Defaults to r.  Gate checks use it.
    completeness_convention : "per_message_rho" (pinned verifier),
              "sum_to_identity" (aggregate wording), or "both".
    effect_psd_mode : "auto" (rank-one outer products are PSD automatically;
              otherwise exact LDL), "ldl" (always exact LDL), "skip".
    require_aggregate_gram_zero : gate the aggregate Gram off-diagonal zeros.
              Default False because under pinned semantics G_ij = Tr(rho^3)
              for all i,j, which is nonzero for valid trace-1 rho.
    """
    checks = {}
    details = {}
    report = {"exact": True, "field": "Q(zeta_7)",
              "embedding": "zeta -> exp(2*pi*i/7), real generator a=2*cos(2*pi/7)",
              "checks": checks, "details": details}

    try:
        rho_m = as_z7_matrix(rho)
    except Exception as exc:
        _add_check(checks, "rho.matrix", False, error=f"{type(exc).__name__}: {exc}")
        report["ok"] = False
        return to_jsonable(report) if jsonable else report
    r = len(rho_m)

    if sites is None:
        sites = default_sites()
    sites_ok = c7_square_sites_ok(sites)
    _add_check(checks, "sites.all_49_vertices", sites_ok)

    eff = None
    vec = None
    if effects is not None:
        eff = _coerce_effect_array(effects)
        _add_check(checks, "effects.coerce_qzeta7", eff is not None,
                   shape="m x 49 x r x r")
    if vectors is not None:
        vec = _coerce_vector_array(vectors)
        _add_check(checks, "vectors.coerce_qzeta7", vec is not None,
                   shape="m x 49 x r")

    inferred_m = None
    if eff is not None:
        inferred_m = len(eff)
    elif vec is not None:
        inferred_m = len(vec)
    if m is None:
        m = inferred_m
    _add_check(checks, "schema.m_positive", isinstance(m, int) and not isinstance(m, bool) and m is not None and m >= 1,
               m=m)
    if not (sites_ok and isinstance(m, int) and m is not None and m >= 1):
        report["ok"] = False
        report["details"].update({"m": m, "r": r})
        return to_jsonable(report) if jsonable else report

    shape_ok = True
    if eff is not None:
        shape_ok = (len(eff) == m and len(eff[0]) == 49 and len(eff[0][0]) == r)
        _add_check(checks, "effects.shape_m_49_r_r", shape_ok,
                   shape=[len(eff), len(eff[0]), len(eff[0][0]), len(eff[0][0][0])])
    if vec is not None:
        vshape_ok = (len(vec) == m and len(vec[0]) == 49 and len(vec[0][0]) == r)
        _add_check(checks, "vectors.shape_m_49_r", vshape_ok,
                   shape=[len(vec), len(vec[0]), len(vec[0][0])])
        shape_ok = shape_ok and vshape_ok
    if eff is None and vec is not None:
        eff = [[vec_outer(vec[i][u]) for u in range(49)] for i in range(m)]
        _add_check(checks, "effects.derived_from_vectors", True)
    elif eff is None and vec is None:
        _add_check(checks, "effects.present_or_vectors_present", False)
        report["ok"] = False
        return to_jsonable(report) if jsonable else report
    if not shape_ok:
        report["ok"] = False
        return to_jsonable(report) if jsonable else report

    # If both effects and vectors are supplied, their exact equality is required.
    vectors_match = None
    if vec is not None:
        vectors_match = True
        mismatch = None
        for i in range(m):
            if not vectors_match:
                break
            for u in range(49):
                if eff[i][u] != vec_outer(vec[i][u]):
                    vectors_match = False
                    mismatch = [i, u]
                    break
        _add_check(checks, "effects.equal_vectors_outer", vectors_match,
                   first_mismatch=mismatch)

    # ---- rho checks ------------------------------------------------------
    _add_check(checks, "rho.hermitian", mat_is_hermitian(rho_m))
    tr = mat_trace(rho_m)
    _add_check(checks, "rho.trace_one", tr == ONE, trace=tr)
    rho_ldl = hermitian_ldl(rho_m)
    _add_check(checks, "rho.psd", rho_ldl["psd"],
               rank=rho_ldl.get("rank"),
               pd=rho_ldl.get("pd"),
               reason=rho_ldl.get("reason"))
    if expected_rank is None:
        expected_rank = r
    _add_check(checks, "rho.dim_equals_rank", expected_rank == r,
               r=r, rank=expected_rank)
    _add_check(checks, "rho.positive_definite_rank_equals_r",
               bool(rho_ldl.get("pd")) and rho_ldl.get("rank") == r,
               rank=rho_ldl.get("rank"), pd=rho_ldl.get("pd"))
    details["rho"] = {"r": r, "trace": tr, "ldl_rank": rho_ldl.get("rank"),
                      "ldl_pd": rho_ldl.get("pd"),
                      "ldl_pivots": rho_ldl.get("pivots")}

    # ---- effect Hermiticity / PSD ---------------------------------------
    herm_all = True
    herm_bad = 0
    herm_first = None
    psd_all = True
    psd_bad = 0
    psd_first = None
    ldl_checked = 0
    auto_psd = (effect_psd_mode == "auto" and vec is not None and vectors_match is True)
    if effect_psd_mode == "skip":
        _add_check(checks, "effects.psd", False, reason="effect_psd_mode=skip")
    else:
        for i in range(m):
            for u in range(49):
                E = eff[i][u]
                if not mat_is_hermitian(E):
                    herm_all = False
                    herm_bad += 1
                    if herm_first is None:
                        herm_first = [i, u]
                if effect_psd_mode == "ldl" or not auto_psd:
                    res = hermitian_ldl(E)
                    ldl_checked += 1
                    if not res["psd"]:
                        psd_all = False
                        psd_bad += 1
                        if psd_first is None:
                            psd_first = {"message": i, "site": u,
                                         "reason": res.get("reason", "negative_pivot"),
                                         "negative_pivot_index": res.get("negative_pivot_index")}
        _add_check(checks, "effects.hermitian", herm_all,
                   violations=herm_bad, first=herm_first)
        _add_check(checks, "effects.psd", psd_all,
                   mode=("rank_one_outer_automatic" if auto_psd and effect_psd_mode == "auto" else "exact_ldl"),
                   ldl_checked=ldl_checked, violations=psd_bad, first=psd_first)
        details["effects_psd_automatic"] = bool(auto_psd and effect_psd_mode == "auto")

    # ---- completeness ----------------------------------------------------
    per_msg_bad = 0
    per_msg_first = None
    sums = []
    for i in range(m):
        s = mat_zero(r)
        for u in range(49):
            s = mat_add(s, eff[i][u])
        sums.append(s)
        if s != rho_m:
            per_msg_bad += 1
            if per_msg_first is None:
                per_msg_first = i
    per_msg_ok = (per_msg_bad == 0)

    total = mat_zero(r)
    for i in range(m):
        total = mat_add(total, sums[i])
    sum_to_identity_ok = mat_eq(total, mat_eye(r))
    _add_check(checks, "completeness.per_message_sum_equals_rho", per_msg_ok,
               violations=per_msg_bad, first_message=per_msg_first)
    _add_check(checks, "completeness.total_sum_equals_identity", sum_to_identity_ok)

    # Gating logic for completeness conventions.
    if completeness_convention not in ("per_message_rho", "sum_to_identity", "both"):
        raise ValueError("unknown completeness_convention")
    gating_comp = []
    if completeness_convention == "per_message_rho":
        gating_comp = ["completeness.per_message_sum_equals_rho"]
    elif completeness_convention == "sum_to_identity":
        gating_comp = ["completeness.total_sum_equals_identity"]
    else:
        gating_comp = ["completeness.per_message_sum_equals_rho",
                       "completeness.total_sum_equals_identity"]
    if require_sum_to_identity and "completeness.total_sum_equals_identity" not in gating_comp:
        gating_comp.append("completeness.total_sum_equals_identity")
    non_gating = {"effects.hermitian", "effects.psd",
                  "completeness.per_message_sum_equals_rho",
                  "completeness.total_sum_equals_identity"}
    # Move completeness checks out of gating when not selected (kept as info).
    for key in ("completeness.per_message_sum_equals_rho",
                "completeness.total_sum_equals_identity"):
        checks[key]["gating"] = key in gating_comp
    details["normalization"] = {
        "convention_used_for_gating": completeness_convention,
        "per_message_ok": per_msg_ok,
        "sum_to_identity_ok": sum_to_identity_ok,
        "rho_is_identity_over_m": mat_eq(rho_m, mat_scale(mat_eye(r), Z7("1") / m)),
    }

    # ---- orthogonality on confusable site pairs -------------------------
    conf_pairs = _confusable_pairs(sites)
    details["confusable_ordered_pairs"] = len(conf_pairs)
    ortho_bad = 0
    ortho_first = []
    pairs_checked = 0
    use_vector_path = (vec is not None and (vectors_match is not False))
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in conf_pairs:
                if use_vector_path:
                    a = vec[i][u]
                    b = vec[j][v]
                    nonzero = bool(vec_inner(a, b))
                else:
                    E1 = eff[i][u]
                    E2 = eff[j][v]
                    if mat_is_zero(E1) or mat_is_zero(E2):
                        nonzero = False
                    else:
                        nonzero = not mat_is_zero(mat_mul(E1, E2))
                pairs_checked += 1
                if nonzero:
                    ortho_bad += 1
                    if len(ortho_first) < 8:
                        ortho_first.append([i, j, u, v])
    _add_check(checks, "orthogonality.confusable_pairs_zero", ortho_bad == 0,
               residual_is_exact=True, nonzero_products=ortho_bad,
               pairs_checked=pairs_checked, first=ortho_first,
               path=("rank_one_inner_products" if use_vector_path else "matrix_products"))
    details["orthogonality"] = {"pairs_checked": pairs_checked,
                               "nonzero_products": ortho_bad}

    # ---- aggregate effects and exact Gram --------------------------------
    agg = aggregate_effects(eff)
    agg_equals_rho = all(E == rho_m for E in agg)
    details["aggregate_effects_equal_rho"] = agg_equals_rho
    G = aggregate_gram(rho_m, eff)
    G_herm = mat_is_hermitian(G)
    G_ldl = hermitian_ldl(G)
    _add_check(checks, "gram.aggregate_hermitian", G_herm)
    _add_check(checks, "gram.aggregate_psd_exact", bool(G_ldl.get("psd")),
               rank=G_ldl.get("rank"))
    offdiag_all_zero = all(G[i][j] == ZERO for i in range(m) for j in range(m) if i != j)
    # Under pinned per-message completeness G must be the constant Tr(rho^3) J.
    trho3 = mat_trace(mat_mul(mat_mul(rho_m, rho_m), rho_m))
    constant_ok = all(G[i][j] == trho3 for i in range(m) for j in range(m))
    _add_check(checks, "gram.aggregate_constant_Tr_rho3", constant_ok,
               expected_value=trho3, aggregate_equals_rho=agg_equals_rho)
    checks["gram.aggregate_constant_Tr_rho3"]["gating"] = False
    _add_check(checks, "gram.aggregate_offdiagonal_all_zero", offdiag_all_zero,
               nonzero_offdiagonal_pairs=sum(1 for i in range(m) for j in range(m)
                                              if i != j and G[i][j] != ZERO))
    checks["gram.aggregate_offdiagonal_all_zero"]["gating"] = bool(require_aggregate_gram_zero)
    details["gram"] = {"matrix": G, "tr_rho3": trho3,
                       "aggregate_equals_rho": agg_equals_rho,
                       "offdiagonal_all_zero": offdiag_all_zero,
                       "constant_Tr_rho3": constant_ok}

    # Site-resolved Gram zeros on confusable pairs (the meaningful zeros).
    if check_site_gram_confusable:
        sgram_bad = 0
        sgram_first = []
        for i in range(m):
            for j in range(i + 1, m):
                for (u, v) in conf_pairs:
                    if mat_is_zero(eff[i][u]) or mat_is_zero(eff[j][v]):
                        val = ZERO
                    else:
                        val = mat_trace(mat_mul(mat_mul(rho_m, eff[i][u]), eff[j][v]))
                    if val != ZERO:
                        sgram_bad += 1
                        if len(sgram_first) < 8:
                            sgram_first.append([i, j, u, v, val])
        _add_check(checks, "gram.site_confusable_offdiagonal_zero", sgram_bad == 0,
                   nonzero_entries=sgram_bad, first=sgram_first)

    # ---- overall verdict -------------------------------------------------
    gating_keys = []
    for key, entry in checks.items():
        gating = entry.get("gating", True)
        if gating:
            gating_keys.append(key)
    report["gating_checks"] = gating_keys
    report["ok"] = all(checks[k]["ok"] for k in gating_keys)
    report["details"].update({"m": m, "r": r, "field_degree": DEG,
                              "checks_total": len(checks),
                              "gating_checks_total": len(gating_keys)})
    return to_jsonable(report) if jsonable else report


# ---------------------------------------------------------------------------
# Exact manifest prototype ("povm_code_exact_qzeta7")
# ---------------------------------------------------------------------------

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


_EXACT_KIND = "povm_code_exact_qzeta7"
_ACCEPTED_GRAPH_TOKENS = ("c7⊠c7", "c7⊠²", "c7⊠2", "c7^2", "c7×c7",
                          "c7xc7", "c7strongc7", "c7strongsquare")


def _graph_c7_square_exact(graph) -> bool:
    if not isinstance(graph, str):
        return False
    g = graph.replace(" ", "").replace("\\boxtimes", "⊠").lower()
    return g in _ACCEPTED_GRAPH_TOKENS


def _load_json_file(path: Path):
    if str(path).endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def verify_exact_manifest(manifest_path):
    """Prototype verifier for an exact cyclotomic POVM manifest.

    Returns a JSON-safe report with keys kind/id/ok/accepted/status/checks/details
    mirroring the style of checks/verify_lower_and_quantum.py.
    """
    manifest_path = Path(manifest_path)
    with open(manifest_path, "rb") as fh:
        raw = fh.read()
    obj = json.loads(raw.decode("utf-8"))
    base = manifest_path.parent
    checks = {}
    details = {}
    kind = obj.get("manifest_kind")
    cid = obj.get("claim_id")
    _add_check(checks, "schema.manifest_kind", kind == _EXACT_KIND, kind=kind)
    _add_check(checks, "schema.claim_id",
               isinstance(cid, str) and len(cid) > 0)
    claim_type = obj.get("claim_type")
    _add_check(checks, "schema.claim_type",
               claim_type in ("povm_m11_code_exact", "povm_control_exact"),
               claim_type=claim_type)
    graph = obj.get("graph")
    _add_check(checks, "schema.graph_c7_square", _graph_c7_square_exact(graph), graph=graph)
    m = obj.get("m")
    _add_check(checks, "schema.m", isinstance(m, int) and not isinstance(m, bool) and m >= 1, m=m)
    rank = obj.get("rank")
    _add_check(checks, "schema.rank", isinstance(rank, int) and not isinstance(rank, bool) and rank >= 1, rank=rank)
    local_dim = obj.get("local_dimension", obj.get("D"))
    _add_check(checks, "schema.local_dimension",
               isinstance(local_dim, int) and not isinstance(local_dim, bool) and local_dim >= 1,
               local_dimension=local_dim)
    sites = obj.get("sites")
    _add_check(checks, "schema.sites_all_49_vertices", c7_square_sites_ok(sites))
    if claim_type == "povm_m11_code_exact":
        _add_check(checks, "claim.m_equals_11", m == 11, m=m)
    details["sha256"] = hashlib.sha256(raw).hexdigest()
    details["claim_id"] = cid
    details["claim_type"] = claim_type

    data = obj.get("data")
    accepted = False
    schema_ok = all(v["ok"] for k, v in checks.items() if k != "claim.m_equals_11")
    if schema_ok and isinstance(data, dict):
        path_field = data.get("path")
        declared_sha = data.get("sha256")
        target = (base / path_field).resolve() if isinstance(path_field, str) else None
        if target is None or not target.is_file():
            _add_check(checks, "data.exists", False, path=path_field)
        else:
            actual_sha = sha256_file(target)
            _add_check(checks, "data.sha256", declared_sha == actual_sha,
                       declared=declared_sha, actual=actual_sha)
            try:
                arr = _load_json_file(target)
                rho = mat_from_json(arr["rho"])
                effects = None
                vectors = None
                if arr.get("effects") is not None:
                    effects = []
                    for i in range(len(arr["effects"])):
                        msg = []
                        for u in range(len(arr["effects"][i])):
                            msg.append(mat_from_json(arr["effects"][i][u]))
                        effects.append(msg)
                if arr.get("vectors") is not None:
                    vectors = []
                    for i in range(len(arr["vectors"])):
                        msg = []
                        for u in range(len(arr["vectors"][i])):
                            msg.append(vec_from_json(arr["vectors"][i][u]))
                        vectors.append(msg)
            except Exception as exc:
                _add_check(checks, "data.decode_qzeta7", False,
                           error=f"{type(exc).__name__}: {exc}")
                rho = effects = vectors = None
            if rho is not None:
                _add_check(checks, "data.decode_qzeta7", True)
                norm = obj.get("normalization", {}) if isinstance(obj.get("normalization"), dict) else {}
                conv = norm.get("convention", "per_message_rho")
                if conv not in ("per_message_rho", "sum_to_identity", "both"):
                    conv = "per_message_rho"
                report = povm_exact_report(
                    rho, effects=effects, vectors=vectors, sites=sites, m=m,
                    expected_rank=rank, completeness_convention=conv,
                    effect_psd_mode="auto", jsonable=True)
                details["povm_exact_report"] = report
                checks["povm.all_exact_checks"] = {"ok": bool(report["ok"])}
    ok = all(v["ok"] for v in checks.values() if v.get("gating", True))
    if ok and claim_type == "povm_m11_code_exact" and m == 11 and _graph_c7_square_exact(graph):
        accepted = True
    status = ("verified_exact_m11_code" if accepted else
              ("checked_exact_noncertificate" if ok else "rejected"))
    return to_jsonable({
        "kind": _EXACT_KIND,
        "id": cid,
        "path": str(manifest_path),
        "ok": bool(ok),
        "accepted": accepted,
        "status": status,
        "checks": checks,
        "details": details,
    })


if __name__ == "__main__":
    # Minimal smoke demo (deterministic).
    print("Q(zeta_7) prototype smoke demo")
    print("  zeta^7 == 1:", zeta_pow(7) == ONE)
    print("  1+zeta+...+zeta^6 == 0:", sum((zeta_pow(k) for k in range(7)), ZERO) == ZERO)
    x = (1 + 2 * ZETA - Z7("1/3") * ZETA ** 2)
    print("  x * x^{-1} == 1:", x * x.inv() == ONE)
    print("  conj(conj(x)) == x:", x.conj().conj() == x)
    print("  field_trace(1), field_trace(zeta):", field_trace(ONE), field_trace(ZETA))
    print("  sign(alpha - 1):", (ZETA + ZETA.conj() - ONE).sign_real())
