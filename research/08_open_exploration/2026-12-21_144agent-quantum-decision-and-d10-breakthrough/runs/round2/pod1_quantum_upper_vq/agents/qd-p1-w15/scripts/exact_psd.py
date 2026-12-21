#!/usr/bin/env python3
"""exact_psd.py -- exact rational PSD witness / factorization toolkit (v1.0.0).

Worker qd-p1-w15 (Pod 1: quantum upper alpha*(C7 x C7) <= 10).
All verdicts are exact statements about the *rational* matrix supplied; no
floating-point quantity is ever consulted to decide PSD.

Methods
=======
Primary (fast, fraction-free integer-preserving LDL^T)
------------------------------------------------------
``ldlt_psd(M, shift=0)`` tests PSD of a symmetric rational matrix M by the
Bareiss (fraction-free) symmetric Gaussian elimination / LDL^T congruence:

  * every diagonal pivot d_i is the exact ratio  p_i / c_i  of integer
    numerators maintained in a lower-triangular integer array;
  * negative pivot  -> exact non-PSD witness vector v (M-square form < 0);
  * zero pivot with a non-zero entry in its remaining row/column -> exact
    non-PSD witness from the 2x2 principal submatrix [[0,a],[a,b]]
    (det = -a^2 < 0; explicit rational vector constructed);
  * zero pivot whose whole remaining row/column is exactly zero -> legal
    singular-PSD boundary pivot (deflated; rank deficient PSD allowed);
  * all pivots >= 0 with zero rows verified -> PSD, optionally returning the
    exact sum-of-squares / LDL^T factorization M = L diag(D) L^T with
    D >= 0 rational, L unit lower triangular rational.

Because the active matrix is maintained as integers with the exact Sylvester /
Bareiss division, no Fraction gcd normalisation is performed inside the O(n^3)
loop.  For dense rational matrices with moderate numerators this is ~5x faster
than a Fraction LDL^T in pure Python; see outputs/exact_psd_selftest.json.

Diagonal shift
--------------
``ldlt_psd(M, shift=s)`` tests the exact rational matrix M + s*I.  A returned
PSD verdict for s > 0 certifies lambda_min(M) >= -s (it is *not* a PSD verdict
for M itself).  ``find_psd_shift(M)`` uses a float eigenvalue only as a hint to
choose a rational grid shift s >= 0, then decides M + s I exactly.

Independent exact cross-checks (no shared elimination code)
-----------------------------------------------------------
``sturm_psd(M)``: exact characteristic polynomial (Faddeev-LeVerrier over
Fraction) + exact Sturm sequence -> number of distinct negative eigenvalues
via V(-inf) - V(0); PSD iff that count is 0 (all eigenvalues of a real
symmetric matrix are real).  Intended for small blocks (n <= ~14).

``gershgorin_psd(M)``: exact rational generalized Gershgorin / Levy-
Desplanques diagonal dominance: find rational weights w_i > 0 with
    w_i * M_ii >= sum_{j != i} w_j * |M_ij|   for all i
Then D^{-1} M D (D = diag(w)) is symmetric with non-negative Gershgorin
centres dominating its radii, so lambda_min(M) >= 0.  This is a sufficient
certificate only (many PSD matrices are not diagonally dominant in any
scaling); result "certified": false never means "not PSD".

``ldlt_psd_fraction(M)``: direct Fraction LDL^T reference implementation (no
Bareiss) used to cross-check the primary path on small/medium blocks.

``verify_factorization(M, D, L_cols | L, perm=None, shift=0)``: independent
O(n^3) exact verification of  M + shift*I == L diag(D) L^T, D >= 0, L unit
lower triangular.  A PSD verdict plus this identity is a proof of PSD
without trusting any elimination code.

``quadratic_form_exact(M, v)``: exact v^T M v for independent checking of
non-PSD witness vectors.

Pod-6 manifest adapters
-----------------------
``factorization_to_pod6(factor)`` returns the dense-L rational encoding
``{"L": [[rat,...],...], "D": [rat,...]}`` accepted as ``certificate.
psd_factors[block]`` by checks/verify_rational_farkas.py.
``factorization_to_weights_vectors(factor)`` returns the equivalent
``{"weights": [...], "vectors": [[...], ...]}`` encoding
M = sum_j w_j v_j v_j^T (columns of L scaled by D).

Rational encoding used in JSON output: integer string "p" or "p/q" (positive
denominator).  Numpy is imported lazily only for float hints / rationalisation
/ benchmarks.

Round-2 additions (VQ-strengthened degree-4 K-lift, task-41)
-------------------------------------------------------------
* Complex Hermitian rational blocks: ``hermitian_realification(Hre, Him)``
  and ``ldlt_psd_hermitian(Hre, Him, ...)`` decide PSD of H = Hre + i Him via
  the exact real symmetric realification [[Hre,-Him],[Him,Hre]] (dim 2n;
  n up to 48 complex = 96 real and beyond).  ``rationalize_complex_hermitian``
  rounds float complex Hermitian input to denominator 2^bits.
* VQ block-set layout ``VQ_BLOCK_LABELS`` / ``VQ_BLOCK_DIMS`` (32 blocks,
  realified dims 42..96, total svec rows 33,048).
* ``load_blocks(path)`` reads candidate dual blocks from .json/.npz/.npy;
  ``certify_block_set(blocks, ...)`` runs exact PSD decision + optional
  factorization + Pod-6 psd_factors encoders on every block and returns an
  aggregate summary.  CLI: ``exact_psd.py blocks INPUT [--bits 40]
  [--auto-shift] [--out OUT] [--pod6-out POD6.json]``.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

try:  # allow very large integer <-> decimal string conversions (Bareiss pivots)
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
except Exception:  # pragma: no cover
    pass

VERSION = "1.0.0"
F = Fraction


# ===========================================================================
# Rational parsing / matrix normalisation / canonical hashing
# ===========================================================================

def to_fraction(x, allow_float=False):
    """Convert int / Fraction / rational string / numpy scalar to Fraction."""
    if isinstance(x, F):
        return x
    if isinstance(x, bool):  # bool is an int subclass; reject accidental booleans
        raise TypeError("boolean is not a rational matrix entry")
    if isinstance(x, int):
        return F(x)
    if isinstance(x, str):
        return F(x)
    if isinstance(x, float):
        if not allow_float:
            raise TypeError(
                "float input refused: rationalise explicitly with "
                "rationalize_float_matrix(M, bits) or pass allow_float=True")
        return F(x)  # exact binary value of the float
    # numpy scalars / objects with .item()
    if hasattr(x, "item") and not isinstance(x, (list, tuple, dict)):
        try:
            return to_fraction(x.item(), allow_float=allow_float)
        except TypeError:
            pass
    raise TypeError(f"cannot interpret {type(x).__name__} as a rational")


def as_fraction_matrix(M, allow_float=False, symmetric=True):
    """Return a list-of-lists of Fraction; require square (and symmetric by default)."""
    if hasattr(M, "tolist"):
        M = M.tolist()
    M = list(M)
    n = len(M)
    if n == 0:
        return []
    rows = [list(r) for r in M]
    if any(len(r) != n for r in rows):
        raise ValueError("matrix is not square")
    Mf = [[to_fraction(rows[i][j], allow_float=allow_float) for j in range(n)]
          for i in range(n)]
    if symmetric:
        for i in range(n):
            for j in range(i + 1, n):
                if Mf[i][j] != Mf[j][i]:
                    raise ValueError(
                        f"matrix is not symmetric at ({i},{j}): "
                        f"{Mf[i][j]} != {Mf[j][i]}")
    return Mf


def rationalize_float_matrix(M, bits=40, denom=None):
    """Round a float symmetric matrix to a rational symmetric matrix.

    Uses the lower triangle (i >= j) and mirrors it.  Entries are rounded to
    the nearest multiple of 1/D with D = 2^bits (or ``denom``).  Returns
    (Mfraction, info) where info records the exact maximum entry-wise rounding
    error |float(M_ij) - exact_rational_ij|.
    """
    import numpy as np
    A = np.asarray(M, dtype=float)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("rationalize_float_matrix expects a square matrix")
    n = A.shape[0]
    D = int(denom) if denom is not None else (1 << int(bits))
    if D <= 0:
        raise ValueError("denominator must be positive")
    Mf = [[F(0)] * n for _ in range(n)]
    max_err = F(0)
    argmax = (0, 0)
    for i in range(n):
        for j in range(i + 1):
            v = float(A[i, j])
            if not math.isfinite(v):
                raise ValueError(f"non-finite entry at ({i},{j})")
            k = int(round(F(v) * D))
            r = F(k, D)
            Mf[i][j] = r
            Mf[j][i] = r
            e = abs(F(v) - r)
            if e > max_err:
                max_err = e
                argmax = (i, j)
    info = {
        "denominator": D,
        "bits": int(bits) if denom is None else None,
        "max_abs_entry_rounding_error_exact": rat_str(max_err),
        "max_abs_entry_rounding_error_float": float(max_err),
        "max_error_entry": list(argmax),
        "note": "verdict applies to the rounded exact rational matrix, not to the float input",
    }
    return Mf, info


def _lcm(a, b):
    return a // math.gcd(a, b) * b


def frac_matrix_common_denominator(Mf):
    """(denom, integer full matrix A) with A[i][j] = denom * Mf[i][j]."""
    n = len(Mf)
    denom = 1
    for i in range(n):
        for j in range(i + 1):
            d = Mf[i][j].denominator
            if d != 1:
                denom = _lcm(denom, d)
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            v = Mf[i][j] * denom
            if v.denominator != 1:
                raise ArithmeticError("common denominator scaling failed")
            A[i][j] = v.numerator
            A[j][i] = v.numerator
    return denom, A


def rat_str(x):
    """Canonical rational string: 'p' if integer else 'p/q' (q > 0)."""
    x = to_fraction(x)
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def _rat_or_str(x):
    return rat_str(x)


def matrix_sha256(M):
    """SHA-256 of the canonical JSON of the exact rational matrix (full rows)."""
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    payload = json.dumps(
        {"n": n, "rows": [[rat_str(Mf[i][j]) for j in range(n)] for i in range(n)]},
        sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def quadratic_form_exact(M, v):
    """Exact v^T M v as a Fraction (M symmetric rational, v rational vector)."""
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    vf = [to_fraction(x) for x in v]
    if len(vf) != n:
        raise ValueError("vector length mismatch")
    s = F(0)
    for i in range(n):
        vi = vf[i]
        if vi == 0:
            continue
        s += vi * vi * Mf[i][i]
        for j in range(i):
            vj = vf[j]
            if vj != 0 and Mf[i][j] != 0:
                s += 2 * vi * vj * Mf[i][j]
    return s


def _qform_fraction(Mf, v):
    """v^T M v for a Fraction matrix Mf (list of lists) and Fraction vector."""
    n = len(Mf)
    s = F(0)
    for i in range(n):
        vi = v[i]
        if vi == 0:
            continue
        s += vi * vi * Mf[i][i]
        for j in range(i):
            vj = v[j]
            if vj != 0 and Mf[i][j] != 0:
                s += 2 * vi * vj * Mf[i][j]
    return s


# ===========================================================================
# Complex Hermitian blocks: exact realification (up to 48 complex = 96 real)
# ===========================================================================

def _as_hermitian_pair(Hre, Him=None):
    """Validate and return (Re, Im) Fraction matrices of a Hermitian matrix.

    Hre must be rational symmetric, Him rational skew-symmetric with zero
    diagonal (the imaginary part of a Hermitian matrix).
    """
    Re = as_fraction_matrix(Hre, symmetric=True)
    n = len(Re)
    if Him is None:
        Im = [[F(0)] * n for _ in range(n)]
    else:
        Im = as_fraction_matrix(Him, symmetric=False)
        if len(Im) != n:
            raise ValueError("Hermitian real/imag dimension mismatch")
        for i in range(n):
            if Im[i][i] != 0:
                raise ValueError(f"Hermitian imaginary part diagonal must be 0 at {i}")
            for j in range(i + 1, n):
                if Im[i][j] != -Im[j][i]:
                    raise ValueError(
                        f"Hermitian imaginary part not skew at ({i},{j}): "
                        f"{Im[i][j]} != -{Im[j][i]}")
    return Re, Im


def hermitian_realification(Hre, Him=None):
    """Exact real symmetric realification [[Re,-Im],[Im,Re]] (dim 2n).

    The eigenvalues of this real symmetric matrix are those of the Hermitian
    matrix H = Re + i*Im each with multiplicity two; hence H >= 0 iff R >= 0.
    """
    Re, Im = _as_hermitian_pair(Hre, Him)
    n = len(Re)
    R = [[F(0)] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            re = Re[i][j]
            im = Im[i][j]
            R[i][j] = re
            R[n + i][n + j] = re
            R[i][n + j] = -im
            R[n + i][j] = im
    return R


def hermitian_matrix_sha256(Hre, Him=None):
    """SHA-256 of the canonical exact Hermitian data (real and imaginary parts)."""
    Re, Im = _as_hermitian_pair(Hre, Him)
    n = len(Re)
    payload = json.dumps(
        {"n": n,
         "re": [[rat_str(Re[i][j]) for j in range(n)] for i in range(n)],
         "im": [[rat_str(Im[i][j]) for j in range(n)] for i in range(n)]},
        sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def ldlt_psd_hermitian(Hre, Him=None, shift=0, want_factor=False,
                       want_witness=True, want_pivots=False):
    """Exact PSD test for a rational complex Hermitian matrix H = Hre + i*Him.

    Uses the exact realification [[Hre,-Him],[Him,Hre]] (dim 2n, symmetric
    rational) whose eigenvalues are the eigenvalues of H each twice; PSD(H)
    iff PSD(realification).  Supports n up to 48 complex (96 real); any n.

    Returns the ldlt_psd result augmented with hermitian_dim / realified_dim
    and, for a non-PSD witness, the complex vector parts z = u + i v.
    """
    Re, Im = _as_hermitian_pair(Hre, Him)
    n = len(Re)
    R = hermitian_realification(Re, Im)
    res = ldlt_psd(R, shift=shift, want_factor=want_factor,
                   want_witness=want_witness, want_pivots=want_pivots)
    res["method"] = "hermitian_realification_to_bareiss_ldlt"
    res["hermitian_dim"] = n
    res["realified_dim"] = 2 * n
    res["hermitian_sha256"] = hermitian_matrix_sha256(Re, Im)
    if res.get("witness") is not None:
        v = [to_fraction(x) for x in res["witness"]["vector"]]
        u = v[:n]
        vv = v[n:]
        res["witness"]["complex_real_part"] = [rat_str(x) for x in u]
        res["witness"]["complex_imag_part"] = [rat_str(x) for x in vv]
        res["witness"]["complex_note"] = (
            "z = u + i v has z^H H z = realified vector quadratic form < 0")
    return res


def hermitian_quadratic_form_exact(Hre, Him, z_re, z_im):
    """Exact z^H H z for rational z = z_re + i z_im and Hermitian H."""
    R = hermitian_realification(Hre, Him)
    n = len(R) // 2
    u = [to_fraction(x) for x in z_re]
    v = [to_fraction(x) for x in z_im]
    if len(u) != n or len(v) != n:
        raise ValueError("z_re/z_im length mismatch")
    return _qform_fraction(R, u + v)


def rationalize_complex_hermitian(H, bits=40, denom=None):
    """Round a float complex Hermitian matrix to exact rational (Hre, Him).

    Symmetrises the Hermitian average of the input: Re_ij=(Re H_ij+Re H_ji)/2,
    Im_ij=(Im H_ij-Im H_ji)/2, then rounds every entry to the nearest multiple
    of 1/D (D=2^bits or denom).  Returns (Hre, Him, info).
    """
    import numpy as np
    A = np.asarray(H, dtype=complex)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("rationalize_complex_hermitian expects a square matrix")
    n = A.shape[0]
    D = int(denom) if denom is not None else (1 << int(bits))
    if D <= 0:
        raise ValueError("denominator must be positive")
    Hre = [[F(0)] * n for _ in range(n)]
    Him = [[F(0)] * n for _ in range(n)]
    max_err = 0.0
    max_err_entry = (0, 0)
    for i in range(n):
        for j in range(i + 1):
            if i == j:
                re_val = float(A[i, i].real)
                im_val = 0.0
            else:
                re_val = 0.5 * (float(A[i, j].real) + float(A[j, i].real))
                im_val = 0.5 * (float(A[i, j].imag) - float(A[j, i].imag))
            if not (math.isfinite(re_val) and math.isfinite(im_val)):
                raise ValueError(f"non-finite entry at ({i},{j})")
            kr = int(round(F(re_val) * D))
            ki = int(round(F(im_val) * D))
            rr = F(kr, D)
            ri = F(ki, D)
            Hre[i][j] = rr
            Hre[j][i] = rr
            Him[i][j] = ri
            Him[j][i] = -ri
            err = abs(complex(float(rr), float(ri)) - complex(re_val, im_val))
            e2 = max(abs(complex(float(rr), float(ri)) - A[i, j]),
                     abs(complex(float(rr), float(-ri)) - A[j, i]))
            if e2 > max_err:
                max_err = float(e2)
                max_err_entry = (i, j)
    info = {
        "denominator": D,
        "bits": int(bits) if denom is None else None,
        "max_abs_entry_rounding_error_float": max_err,
        "max_error_entry": list(max_err_entry),
        "note": "verdict applies to the rounded exact rational Hermitian matrix, not to the float input",
    }
    return Hre, Him, info


# ===========================================================================
# Primary exact PSD test: fraction-free (Bareiss) LDL^T with boundary handling
# ===========================================================================

def _lift_schur_vector(k, y_entries, Lcols, n):
    """Lift a vector supported on Schur-complement coordinates k..n-1 to M.

    Given y (dict index -> Fraction, keys >= k) representing a vector on the
    coordinates >= k of the Schur complement S^(k), return the vector
    v = [ L_{<k}^{-T} ( - L_{<k,>=k} y ) ; y ] in original coordinates such
    that  v^T M v = y^T S^(k) y  (assuming M's leading k columns were pivoted
    positively and Lcols[0..k-1] records L[j][i], j>i).
    """
    # b_i = - sum_{r >= k} L[r][i] * y_r   for i < k
    b = [F(0)] * k
    for i in range(k):
        acc = F(0)
        for (r, val) in Lcols[i]:
            if r >= k:
                yv = y_entries.get(r)
                if yv is not None:
                    acc += val * yv
        b[i] = -acc
    # back substitution on L_{<k}^T x = b  (L lower unit)
    x = [F(0)] * k
    for i in range(k - 1, -1, -1):
        s = b[i]
        for (r, val) in Lcols[i]:
            if r < k:
                s -= val * x[r]
        x[i] = s
    v = [F(0)] * n
    for i in range(k):
        v[i] = x[i]
    for r, yv in y_entries.items():
        v[r] = yv
    return v


def _ldlt_core_fraction_matrix(Mf, want_factor=False, want_witness=True,
                               want_pivots=False):
    """Core Bareiss LDL^T on an already-shifted Fraction symmetric matrix.

    Returns a dict (without matrix hash / shift metadata).
    """
    n = len(Mf)
    t0 = time.perf_counter()
    if n == 0:
        return {"psd": True, "verdict": "psd", "n": 0, "rank": 0,
                "n_positive_pivots": 0, "n_zero_pivots": 0,
                "zero_pivot_indices": [], "min_pivot": "0",
                "min_pivot_float": 0.0, "elapsed_s": 0.0, "witness": None,
                "factorization": None, "method": "bareiss_fraction_free_ldlt"}
    # ---- clear denominators: A = denom * Mf (integer, lower triangle in place)
    denom = 1
    for i in range(n):
        row = Mf[i]
        for j in range(i + 1):
            d = row[j].denominator
            if d != 1:
                denom = _lcm(denom, d)
    A = []
    for i in range(n):
        row = Mf[i]
        Ai = [0] * (i + 1)
        for j in range(i + 1):
            v = row[j] * denom
            if v.denominator != 1:
                raise ArithmeticError("denominator clearing failed")
            Ai[j] = v.numerator
        A.append(Ai)

    c = 1                       # current Bareiss scale (previous nonzero pivot numerator)
    pivots = []                 # list of (index, Fraction pivot value d_i)
    neg_k = None
    breakdown = None            # (k, j, a, b) zero pivot with nonzero off-diagonal
    zero_rows = []
    Lcols = [None] * n          # column k: list of (row j > k, Fraction L[j][k])
    rank = 0

    for k in range(n):
        p = A[k][k]
        if p < 0:
            neg_k = k
            break
        if p == 0:
            # PSD boundary: zero diagonal forces the whole remaining row/col zero.
            bad = -1
            for j in range(k + 1, n):
                if A[j][k] != 0:
                    bad = j
                    break
            if bad >= 0:
                breakdown = (k, bad, A[bad][k], A[bad][bad])
                break
            zero_rows.append(k)
            Lcols[k] = []
            continue
        # positive pivot of M = A / denom:  d_k = p / (c * denom)
        d = F(p, c * denom)
        pivots.append((k, d))
        rank += 1
        # record unit-lower-triangular column k (entries L[j][k] = A[j][k]/p)
        col = []
        for j in range(k + 1, n):
            a = A[j][k]
            if a:
                col.append((j, F(a, p)))
        Lcols[k] = col
        # fraction-free trailing update:
        #   A'[l][j] = ( p*A[l][j] - A[l][k]*A[j][k] ) / c    for l >= j > k
        if k + 1 < n:
            if c == 1:
                for j in range(k + 1, n):
                    aj = A[j]
                    ajk = aj[k]
                    for l in range(j, n):
                        al = A[l]
                        al[j] = p * al[j] - al[k] * ajk
            else:
                for j in range(k + 1, n):
                    aj = A[j]
                    ajk = aj[k]
                    for l in range(j, n):
                        al = A[l]
                        num = p * al[j] - al[k] * ajk
                        q, r = divmod(num, c)
                        if r != 0:
                            raise ArithmeticError(
                                "Bareiss exact division failed at k=%d j=%d l=%d" % (k, j, l))
                        al[j] = q
        c = p

    elapsed_core = time.perf_counter() - t0

    if neg_k is not None or breakdown is not None:
        # ----------------------- NOT PSD: build exact witness ---------------
        if neg_k is not None:
            k = neg_k
            d = F(A[k][k], c * denom)  # < 0
            kind = "negative_pivot"
            reason = f"negative pivot at index {k}: d = {rat_str(d)} < 0"
            y_entries = {k: F(1)}
        else:
            k, j, a, b = breakdown
            if b >= 0:
                t = F(-a, b + abs(a))
            else:
                t = F(-1) if a > 0 else F(1)
            qval = 2 * a * t + b * t * t
            if not qval < 0:
                raise AssertionError("2x2 breakdown witness is not negative")
            kind = "zero_pivot_nonzero_row"
            reason = (f"zero pivot at index {k} with nonzero remaining row entry "
                      f"at index {j} (2x2 principal minor det = -a^2 < 0)")
            y_entries = {k: F(1), j: t}
        v = _lift_schur_vector(k, y_entries, Lcols, n)
        qf = _qform_fraction(Mf, v)
        # independent direct check of the witness on the exact rational matrix
        if not qf < 0:
            raise AssertionError(f"witness quadratic form not negative: {qf}")
        out = {
            "psd": False,
            "verdict": "not_psd",
            "method": "bareiss_fraction_free_ldlt",
            "n": n,
            "rank_at_least": rank,
            "n_positive_pivots": rank,
            "n_zero_pivots": len(zero_rows),
            "zero_pivot_indices": zero_rows,
            "reason": reason,
            "negative_pivot_index": neg_k,
            "breakdown": (list(breakdown) if breakdown is not None else None),
            "denominator": int(denom),
            "elapsed_core_s": elapsed_core,
            "elapsed_s": time.perf_counter() - t0,
            "witness": {
                "type": kind,
                "vector": [rat_str(x) for x in v],
                "quadratic_form_exact": rat_str(qf),
                "quadratic_form_float": float(qf),
                "verified_negative": bool(qf < 0),
            } if want_witness else None,
            "factorization": None,
        }
        if pivots:
            out["min_positive_pivot"] = rat_str(min(p for _, p in pivots))
            out["max_positive_pivot"] = rat_str(max(p for _, p in pivots))
        if want_pivots:
            out["pivots"] = [{"index": i, "value": rat_str(d)} for i, d in pivots]
        return out

    # ----------------------------- PSD ---------------------------------------
    D_list = [F(0)] * n
    for i, d in pivots:
        D_list[i] = d
    min_pivot = min(D_list) if D_list else F(0)
    max_pivot = max(D_list) if D_list else F(0)
    out = {
        "psd": True,
        "verdict": "psd",
        "method": "bareiss_fraction_free_ldlt",
        "n": n,
        "rank": rank,
        "n_positive_pivots": rank,
        "n_zero_pivots": len(zero_rows),
        "zero_pivot_indices": zero_rows,
        "positive_definite": bool(len(zero_rows) == 0),
        "reason": "all pivots >= 0; every zero pivot verified as a zero remaining row/column",
        "denominator": int(denom),
        "min_pivot": rat_str(min_pivot),
        "min_pivot_float": float(min_pivot),
        "max_pivot": rat_str(max_pivot),
        "max_pivot_float": float(max_pivot),
        "elapsed_core_s": elapsed_core,
        "elapsed_s": time.perf_counter() - t0,
        "witness": None,
        "factorization": None,
    }
    if want_pivots:
        out["pivots"] = [{"index": i, "value": rat_str(d)} for i, d in pivots]
    if want_factor:
        # dense lower-unit L + D (natural order of the core matrix)
        L = [[F(0)] * n for _ in range(n)]
        for i in range(n):
            L[i][i] = F(1)
        for k in range(n):
            for (j, val) in Lcols[k]:
                L[j][k] = val
        out["factorization"] = {
            "format": "dense_unit_lower_L_and_D",
            "n": n,
            "L": [[rat_str(L[i][j]) for j in range(n)] for i in range(n)],
            "D": [rat_str(D_list[i]) for i in range(n)],
            "perm": list(range(n)),
            "_L_fraction": L,
            "_D_fraction": D_list,
        }
    return out


def ldlt_psd(M, shift=0, order="natural", want_factor=False,
             want_witness=True, want_pivots=False):
    """Exact rational PSD test by fraction-free Bareiss LDL^T.

    Parameters
    ----------
    M : symmetric rational matrix (nested int/Fraction/str or numpy object/int).
    shift : rational; tests M + shift * I (default 0).
    order : "natural" or "diagonal_desc" (static symmetric permutation putting
            larger diagonal entries first; the permutation is returned).
    want_factor : also return exact M(+shift I) = L diag(D) L^T factor.
    want_witness : build an explicit rational negative witness when not PSD.
    want_pivots : include the full pivot list (verbose; off by default).

    Returns a JSON-friendly dict; `psd` is the exact verdict about M+shift*I.
    """
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    s = to_fraction(shift)
    if s != 0:
        Mf = [row[:] for row in Mf]
        for i in range(n):
            Mf[i][i] += s
    t0 = time.perf_counter()
    if order == "diagonal_desc":
        perm = sorted(range(n), key=lambda i: (-Mf[i][i], i))
    elif order == "natural":
        perm = list(range(n))
    else:
        raise ValueError("order must be 'natural' or 'diagonal_desc'")
    if perm != list(range(n)):
        Mp = [[Mf[perm[i]][perm[j]] for j in range(n)] for i in range(n)]
    else:
        Mp = Mf
    res = _ldlt_core_fraction_matrix(Mp, want_factor=want_factor,
                                     want_witness=want_witness,
                                     want_pivots=want_pivots)
    # ---- map witness back to original coordinates ----
    if res.get("witness") is not None:
        vp = [to_fraction(x) for x in res["witness"]["vector"]]
        vo = [F(0)] * n
        for a in range(n):
            vo[perm[a]] = vp[a]
        qf = _qform_fraction(Mf, vo)  # Mf already includes the shift
        res["witness"]["vector"] = [rat_str(x) for x in vo]
        res["witness"]["quadratic_form_exact"] = rat_str(qf)
        res["witness"]["quadratic_form_float"] = float(qf)
        res["witness"]["verified_negative"] = bool(qf < 0)
    # ---- map factorization back to original coordinates ----
    if res.get("factorization") is not None:
        Lp = res["factorization"].pop("_L_fraction")
        Dp = res["factorization"].pop("_D_fraction")
        if perm != list(range(n)):
            Lo = [[F(0)] * n for _ in range(n)]
            for a in range(n):
                Lo[perm[a]] = Lp[a][:]
            res["factorization"]["L"] = [[rat_str(Lo[i][j]) for j in range(n)] for i in range(n)]
            res["factorization"]["perm"] = [int(x) for x in perm]
            res["factorization"]["_L_fraction_orig"] = Lo
        res["factorization"]["D_fraction"] = Dp
    res["shift"] = rat_str(s)
    res["order"] = order
    res["perm"] = [int(x) for x in perm]
    res["method"] = "bareiss_fraction_free_ldlt"
    res["matrix_sha256"] = matrix_sha256(M)
    res["tested_matrix_sha256"] = matrix_sha256(Mf) if s != 0 else res["matrix_sha256"]
    res["elapsed_total_s"] = time.perf_counter() - t0
    return res


# ===========================================================================
# Direct Fraction LDL^T reference implementation (independent code path)
# ===========================================================================

def ldlt_psd_fraction(M, shift=0, want_factor=False, want_witness=True):
    """Direct exact LDL^T over Fraction (no Bareiss); reference cross-check."""
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    s = to_fraction(shift)
    if s != 0:
        Mf = [row[:] for row in Mf]
        for i in range(n):
            Mf[i][i] += s
    t0 = time.perf_counter()
    A = [row[:] for row in Mf]           # lower triangle is used; keep full for convenience
    L = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        L[i][i] = F(1)
    D = []
    zero_idx = []
    rank = 0
    neg_k = None
    breakdown = None
    pivots = []
    for i in range(n):
        d = A[i][i]
        if d < 0:
            neg_k = i
            pivots.append((i, d))
            break
        if d == 0:
            bad = -1
            for j in range(i + 1, n):
                if A[j][i] != 0:
                    bad = j
                    break
            if bad >= 0:
                breakdown = (i, bad, A[bad][i], A[bad][bad])
                break
            zero_idx.append(i)
            D.append(F(0))
            continue
        pivots.append((i, d))
        D.append(d)
        rank += 1
        for j in range(i + 1, n):
            a = A[j][i]
            if a == 0:
                continue
            f = a / d
            L[j][i] = f
            Aj = A[j]
            Ai = A[i]
            for k in range(j, n):
                A[k][j] -= f * A[k][i]

    elapsed = time.perf_counter() - t0
    if neg_k is not None or breakdown is not None:
        Lcols = [None] * n
        for col in range(n):
            if col < (neg_k if neg_k is not None else breakdown[0]):
                Lcols[col] = [(j, L[j][col]) for j in range(col + 1, n) if L[j][col] != 0]
            else:
                Lcols[col] = []
        if neg_k is not None:
            k = neg_k
            d = A[k][k] if False else None
            # pivot d recorded just above
            d = [v for (i, v) in pivots if i == k][0]
            kind = "negative_pivot"
            reason = f"negative pivot at index {k}: d = {rat_str(d)} < 0"
            y_entries = {k: F(1)}
        else:
            k, j, a, b = breakdown
            if b >= 0:
                t = F(-a, b + abs(a))
            else:
                t = F(-1) if a > 0 else F(1)
            qval = 2 * a * t + b * t * t
            if not qval < 0:
                raise AssertionError("2x2 breakdown witness is not negative")
            kind = "zero_pivot_nonzero_row"
            reason = (f"zero pivot at index {k} with nonzero remaining row entry "
                      f"at index {j}")
            y_entries = {k: F(1), j: t}
        v = _lift_schur_vector(k, y_entries, Lcols, n)
        qf = _qform_fraction(Mf, v)
        if not qf < 0:
            raise AssertionError("fraction LDL witness is not negative")
        return {
            "psd": False, "verdict": "not_psd", "method": "fraction_ldlt_reference",
            "n": n, "rank_at_least": rank, "n_positive_pivots": rank,
            "n_zero_pivots": len(zero_idx), "zero_pivot_indices": zero_idx,
            "reason": reason, "negative_pivot_index": neg_k,
            "elapsed_s": elapsed,
            "witness": {"type": kind, "vector": [rat_str(x) for x in v],
                        "quadratic_form_exact": rat_str(qf),
                        "quadratic_form_float": float(qf),
                        "verified_negative": bool(qf < 0)} if want_witness else None,
            "factorization": None,
        }

    out = {
        "psd": True, "verdict": "psd", "method": "fraction_ldlt_reference",
        "n": n, "rank": rank, "n_positive_pivots": rank,
        "n_zero_pivots": len(zero_idx), "zero_pivot_indices": zero_idx,
        "positive_definite": bool(len(zero_idx) == 0),
        "reason": "all pivots >= 0; every zero pivot verified as a zero remaining row/column",
        "min_pivot": rat_str(min(D) if D else F(0)),
        "min_pivot_float": float(min(D) if D else F(0)),
        "elapsed_s": elapsed, "witness": None, "factorization": None,
    }
    if want_factor:
        out["factorization"] = {
            "format": "dense_unit_lower_L_and_D",
            "n": n,
            "L": [[rat_str(L[i][j]) for j in range(n)] for i in range(n)],
            "D": [rat_str(D[i]) for i in range(n)],
            "perm": list(range(n)),
            "_L_fraction": L,
            "_D_fraction": D,
        }
    return out


# ===========================================================================
# Independent exact verification of a PSD factorization
# ===========================================================================

def _dense_L_from_cols(L_cols, n):
    L = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        L[i][i] = F(1)
    for k in range(n):
        for (j, val) in L_cols[k]:
            L[int(j)][k] = to_fraction(val)
    return L


def verify_factorization(M, D, L_cols=None, L=None, perm=None, shift=0,
                         require_unit_lower=True):
    """Independently check M + shift*I == L diag(D) L^T exactly over Q.

    Provide either ``L_cols`` (sparse columns of a unit lower-triangular L:
    list of n lists of (row, value) for row > col; diagonal implied 1) or
    ``L`` (dense n x n rational, unit lower triangular).  D is length n and
    must be entrywise >= 0.  ``perm`` optionally permutes rows: the checked
    matrix is P M P^T where P maps original -> permuted coordinates
    (Mp[a][b] = M[perm[a]][perm[b]]).

    Returns dict(ok, max_abs_residual, residual_entries, ...).
    """
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    s = to_fraction(shift)
    if perm is not None:
        perm = [int(p) for p in perm]
        if sorted(perm) != list(range(n)):
            raise ValueError("perm is not a permutation")
        Mp = [[Mf[perm[a]][perm[b]] for b in range(n)] for a in range(n)]
    else:
        perm = list(range(n))
        Mp = Mf
    if L_cols is not None:
        if len(L_cols) != n:
            raise ValueError("L_cols length mismatch")
        Ld = _dense_L_from_cols(L_cols, n)
    elif L is not None:
        if hasattr(L, "tolist"):
            L = L.tolist()
        Ld = [[to_fraction(x) for x in row] for row in L]
        if len(Ld) != n or any(len(row) != n for row in Ld):
            raise ValueError("L must be n x n")
    else:
        raise ValueError("provide L_cols or L")
    Dd = [to_fraction(x) for x in D]
    if len(Dd) != n:
        raise ValueError("D length mismatch")
    # structural checks: L unit lower triangular (skipped for factors returned
    # in a symmetric-permuted coordinate ordering, where L is unit lower
    # triangular only in that ordering; Pod-6 accepts any rational L)
    if require_unit_lower:
        for i in range(n):
            if Ld[i][i] != 1:
                return {"ok": False, "reason": f"L[{i}][{i}] != 1", "n": n}
            for j in range(i + 1, n):
                if Ld[i][j] != 0:
                    return {"ok": False, "reason": f"L is not lower triangular at ({i},{j})",
                            "n": n}
    for i, d in enumerate(Dd):
        if d < 0:
            return {"ok": False, "reason": f"D[{i}] = {rat_str(d)} < 0", "n": n}
    # exact reconstruction via rank-one sum:  rec = sum_k D_k * L[:,k] L[:,k]^T
    # accumulate only the lower triangle: rec[i][j] = sum_{k<=j} D_k L[i][k] L[j][k]
    max_abs = F(0)
    bad = []
    for i in range(n):
        for j in range(i + 1):
            acc = F(0)
            for k in range(j + 1):
                Dk = Dd[k]
                if Dk != 0:
                    lik = Ld[i][k]
                    if lik != 0:
                        ljk = Ld[j][k]
                        if ljk != 0:
                            acc += Dk * lik * ljk
            target = Mp[i][j]
            if i == j:
                target = target + s
            res = acc - target
            if res != 0:
                if len(bad) < 16:
                    bad.append({"i": i, "j": j, "residual": rat_str(res)})
                if abs(res) > max_abs:
                    max_abs = abs(res)
    ok = not bad
    return {
        "ok": ok,
        "method": "exact_ldlt_factorization_identity",
        "n": n,
        "D_all_nonnegative": True,
        "L_unit_lower_triangular": bool(require_unit_lower),
        "max_abs_residual": rat_str(max_abs),
        "max_abs_residual_float": float(max_abs),
        "residual_entries": len(bad),
        "first_bad_entries": bad,
    }


# ===========================================================================
# Independent exact method 1: characteristic polynomial + Sturm sequence
# ===========================================================================

def _poly_trim(p):
    i = 0
    while i < len(p) and p[i] == 0:
        i += 1
    return p[i:]


def _poly_add(a, b):
    na, nb = len(a), len(b)
    m = max(na, nb)
    out = [F(0)] * m
    for i in range(na):
        out[m - na + i] += a[i]
    for i in range(nb):
        out[m - nb + i] += b[i]
    return _poly_trim(out)


def _poly_sub(a, b):
    na, nb = len(a), len(b)
    m = max(na, nb)
    out = [F(0)] * m
    for i in range(na):
        out[m - na + i] += a[i]
    for i in range(nb):
        out[m - nb + i] -= b[i]
    return _poly_trim(out)


def _poly_scale(a, c):
    c = to_fraction(c)
    if c == 0:
        return []
    return [x * c for x in a]


def _poly_mul(a, b):
    if not a or not b:
        return []
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                out[i + j] += ai * bj
    return _poly_trim(out)


def _poly_divmod(a, b):
    """High-to-low coefficient lists; returns (quotient, remainder)."""
    a = _poly_trim(list(a))
    b = _poly_trim(list(b))
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    if len(a) < len(b):
        return [], a
    q = [F(0)] * (len(a) - len(b) + 1)
    r = a[:]
    lead_b = b[0]
    while r and len(r) >= len(b):
        shift = len(r) - len(b)
        coef = r[0] / lead_b
        q[len(q) - 1 - shift] = coef
        # r -= coef * x^shift * b
        for i in range(len(b)):
            r[i] -= coef * b[i]
        r = _poly_trim(r)
    return _poly_trim(q), r


def _poly_deriv(p):
    d = len(p) - 1
    if d <= 0:
        return []
    return _poly_trim([p[i] * (d - i) for i in range(d)])


def _poly_gcd(a, b):
    a = _poly_trim(list(a))
    b = _poly_trim(list(b))
    while b:
        _, r = _poly_divmod(a, b)
        a, b = b, r
    if not a:
        return []
    lead = a[0]
    return [x / lead for x in a]


def charpoly_faddeev(M):
    """Exact characteristic polynomial det(t I - M) via Faddeev-LeVerrier.

    Returns high-to-low coefficient list [1, c1, ..., cn] of Fractions.
    """
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    if n == 0:
        return [F(1)]
    B = [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    coeffs = [F(1)]
    for k in range(1, n + 1):
        # MB = M @ B
        MB = [[F(0)] * n for _ in range(n)]
        for i in range(n):
            Mi = Mf[i]
            MBi = MB[i]
            for t in range(n):
                mit = Mi[t]
                if mit == 0:
                    continue
                Bt = B[t]
                for j in range(n):
                    if Bt[j] != 0:
                        MBi[j] += mit * Bt[j]
        tr = F(0)
        for i in range(n):
            tr += MB[i][i]
        ck = -tr / k
        coeffs.append(ck)
        B = [[MB[i][j] + (ck if i == j else F(0)) for j in range(n)] for i in range(n)]
    return coeffs


def _sign_of(x):
    return (x > 0) - (x < 0)


def _variations(values):
    signs = [_sign_of(v) for v in values if v != 0]
    return sum(1 for a, b in zip(signs, signs[1:]) if a != b)


def sturm_psd(M):
    """Independent exact PSD verdict: characteristic polynomial + Sturm sequence.

    For a real symmetric matrix all eigenvalues are real.  The number of
    distinct negative eigenvalues equals V(-inf) - V(0) for the Sturm sequence
    of the square-free part of the characteristic polynomial (after removing
    the zero-root factor).  PSD iff this count is 0.  Small blocks only
    (Faddeev-LeVerrier is O(n^4) Fraction operations).
    """
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    t0 = time.perf_counter()
    if n == 0:
        return {"psd": True, "n": 0, "method": "sturm_exact_charpoly",
                "n_negative_distinct": 0, "zero_multiplicity": 0,
                "elapsed_s": 0.0}
    cp = charpoly_faddeev(Mf)  # high-to-low
    # remove factor t^zero_mult  (constant terms zero at the tail)
    q = cp[:]
    zero_mult = 0
    while len(q) > 1 and q[-1] == 0:
        q = q[:-1]
        zero_mult += 1
    base = {"n": n, "method": "sturm_exact_charpoly",
            "charpoly_sha_hex": hashlib.sha256(
                json.dumps([rat_str(c) for c in cp]).encode()).hexdigest()[:16]}
    if len(q) == 1:
        base.update({"psd": True, "n_negative_distinct": 0,
                     "zero_multiplicity": zero_mult,
                     "elapsed_s": time.perf_counter() - t0})
        return base
    dq = _poly_deriv(q)
    g = _poly_gcd(q, dq)
    s, rem = _poly_divmod(q, g)
    if rem:
        raise AssertionError("gcd did not divide")
    # monic square-free
    s = _poly_scale(s, F(1) / s[0])
    seq = [s, _poly_deriv(s)]
    while seq[-1]:
        _, r = _poly_divmod(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-x for x in r])
    # signs at -inf: leading coefficient sign * (-1)^degree
    vals_minus = []
    vals_zero = []
    vals_plus = []
    for p in seq:
        deg = len(p) - 1
        lead_sign = 1 if p[0] > 0 else -1
        vals_minus.append(F(lead_sign * (-1 if deg % 2 else 1)))
        vals_plus.append(F(lead_sign))
        vals_zero.append(p[-1])  # value at t = 0
    v_minus = _variations(vals_minus)
    v_zero = _variations(vals_zero)
    v_plus = _variations(vals_plus)
    n_neg = v_minus - v_zero
    n_pos = v_zero - v_plus
    base.update({
        "psd": bool(n_neg == 0),
        "n_negative_distinct": int(n_neg),
        "n_positive_distinct": int(n_pos),
        "zero_multiplicity": int(zero_mult),
        "sturm_sequence_length": len(seq),
        "V_minus_inf": int(v_minus),
        "V_zero": int(v_zero),
        "V_plus_inf": int(v_plus),
        "elapsed_s": time.perf_counter() - t0,
    })
    return base


# ===========================================================================
# Independent exact method 2: rational generalized Gershgorin certificate
# ===========================================================================

def _gershgorin_check(Mf, w):
    n = len(Mf)
    margins = []
    for i in range(n):
        if Mf[i][i] < 0:
            return False, []
        s = F(0)
        for j in range(n):
            if j != i and Mf[i][j] != 0:
                s += abs(Mf[i][j]) * w[j]
        margins.append(Mf[i][i] * w[i] - s)
    return all(x >= 0 for x in margins), margins


def gershgorin_psd(M, weights=None, max_iter=80, rational_bits=24):
    """Exact rational generalized-Gershgorin sufficient PSD certificate.

    Finds rational positive weights w with  w_i M_ii >= sum_{j!=i} w_j |M_ij|.
    Then D^{-1} M D (D=diag(w)) is symmetric with Gershgorin discs centred at
    M_ii >= 0 with radius <= M_ii; all eigenvalues are real and >= 0.

    Returns {"certified": bool, ...}.  certified=False does NOT mean non-PSD
    (this is a sufficient condition only).  Float values are used only to
    propose candidate weights; the acceptance test is exact rational.
    """
    import numpy as np
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    if n == 0:
        return {"certified": True, "method": "rational_generalized_gershgorin",
                "n": 0, "weights": [], "reason": "empty matrix"}
    if weights is not None:
        w = [to_fraction(x) for x in weights]
        if len(w) != n or any((not x > 0) for x in w):
            return {"certified": False, "method": "rational_generalized_gershgorin",
                    "n": n, "reason": "weights must be positive rationals of length n"}
        ok, margins = _gershgorin_check(Mf, w)
        return {"certified": bool(ok), "method": "rational_generalized_gershgorin",
                "n": n, "weights": [rat_str(x) for x in w],
                "margins": [rat_str(x) for x in margins],
                "min_margin": rat_str(min(margins)) if margins else "0",
                "min_margin_float": float(min(margins)) if margins else 0.0,
                "reason": "exact rational weighted diagonal dominance accepted" if ok
                          else "weights do not satisfy exact dominance"}
    # 1) all-ones weights
    w1 = [F(1)] * n
    ok, margins = _gershgorin_check(Mf, w1)
    if ok:
        return {"certified": True, "method": "rational_generalized_gershgorin",
                "n": n, "weights": ["1"] * n,
                "margins": [rat_str(x) for x in margins],
                "min_margin": rat_str(min(margins)),
                "min_margin_float": float(min(margins)),
                "reason": "unweighted exact diagonal dominance accepted"}
    # 2) diagonal entries must be strictly positive for any positive weight cert
    if any(Mf[i][i] <= 0 for i in range(n)):
        return {"certified": False, "method": "rational_generalized_gershgorin",
                "n": n,
                "reason": "some diagonal entry <= 0 and unweighted dominance failed; "
                          "no positive-weight certificate possible"}
    # 3) float power iteration on T_ij = |M_ij| / M_ii (i != j), T_ii = 0
    Aabs = np.array([[abs(float(Mf[i][j])) for j in range(n)] for i in range(n)])
    diag = np.array([float(Mf[i][i]) for i in range(n)])
    T = Aabs / diag[:, None]
    np.fill_diagonal(T, 0.0)
    wf = np.ones(n)
    rho_est = 0.0
    converged = False
    for _ in range(int(max_iter)):
        nw = T @ wf
        mx = float(nw.max())
        if mx <= 0:
            converged = True
            break
        rho_est = mx / float(wf.max()) if wf.max() > 0 else mx
        nw = nw / mx
        if np.max(np.abs(nw - wf)) < 1e-15:
            wf = nw
            converged = True
            break
        wf = nw
    # rationalise candidate weights at several bit levels and verify exactly
    best = None
    for bits in (int(rational_bits), 32, 40, 16, 8, 4):
        D = 1 << bits
        wr = [F(max(1, int(round(float(x) * D))), D) for x in wf]
        ok2, margins2 = _gershgorin_check(Mf, wr)
        if ok2:
            return {"certified": True,
                    "method": "rational_generalized_gershgorin",
                    "n": n, "weights": [rat_str(x) for x in wr],
                    "margins": [rat_str(x) for x in margins2],
                    "min_margin": rat_str(min(margins2)),
                    "min_margin_float": float(min(margins2)),
                    "rational_bits": bits,
                    "power_iteration_converged": bool(converged),
                    "reason": "exact rational weighted diagonal dominance accepted"}
        if best is None:
            best = (bits, margins2)
    return {"certified": False, "method": "rational_generalized_gershgorin",
            "n": n,
            "power_iteration_converged": bool(converged),
            "rho_estimate": float(rho_est),
            "reason": "no positive-weight exact diagonal-dominance certificate found "
                      "(sufficient condition only; does not imply non-PSD)"}


# ===========================================================================
# Diagonal shift search (exact verification of M + s I)
# ===========================================================================

def find_psd_shift(M, bits=24, max_tries=20, order="natural",
                   want_factor=False, want_witness=True):
    """Find a rational shift s >= 0 with M + s I exactly PSD.

    A float eigenvalue is used only as a hint to propose the rational grid
    shift s = ceil((-lambda_min_float + eps) * 2^bits)/2^bits; the verdict is
    exact.  Returns {"found": bool, "shift": rational string, "result": ...}.
    Semantics: M + s I PSD certifies lambda_min(M) >= -s.  It is a PSD
    certificate for M itself only when s == 0.
    """
    Mf = as_fraction_matrix(M)
    n = len(Mf)
    r0 = ldlt_psd(Mf, shift=0, order=order, want_factor=want_factor,
                  want_witness=want_witness)
    if r0["psd"]:
        return {"found": True, "shift": "0", "shift_float": 0.0,
                "float_min_eig_hint": None, "result": r0,
                "certifies_psd_of_M": True,
                "note": "M itself is PSD exactly"}
    import numpy as np
    Af = np.array([[float(Mf[i][j]) for j in range(n)] for i in range(n)])
    try:
        lam = float(np.linalg.eigvalsh(Af).min())
    except Exception:
        lam = -1.0
    # proposed shift strictly above -lam on a 2^-bits grid
    need = max(0.0, -lam)
    D = 1 << int(bits)
    k = int(math.ceil((need + 1e-12) * D))
    if k <= 0:
        k = 1
    guess = F(k, D)
    for t in range(int(max_tries)):
        s = guess * (1 << t)
        r = ldlt_psd(Mf, shift=s, order=order, want_factor=want_factor,
                     want_witness=want_witness)
        if r["psd"]:
            return {"found": True, "shift": rat_str(s), "shift_float": float(s),
                    "float_min_eig_hint": lam, "result": r,
                    "certifies_psd_of_M": False,
                    "note": ("M + s*I is PSD exactly; certifies "
                             "lambda_min(M) >= -s, not PSD of M unless s=0")}
    return {"found": False, "shift": None, "shift_float": None,
            "float_min_eig_hint": lam,
            "reason": f"no PSD shift found after {max_tries} doublings",
            "certifies_psd_of_M": False}


# ===========================================================================
# Certificate encodings for Pod-6 verify_rational_farkas.py
# ===========================================================================

def factorization_to_pod6(factor):
    """Convert our factorization dict to Pod-6 ``psd_factors`` dense L, D form.

    Accepts factor dict with keys L (dense n x n rationals) and D (length n),
    or with keys L_cols (sparse columns) / L.  Returns
    {"L": [[rat_str...]], "D": [rat_str...]} proving M = L diag(D) L^T.
    """
    if factor is None:
        raise ValueError("factor is None (matrix is not PSD)")
    n = int(factor["n"])
    if "L" in factor:
        Lraw = factor["L"]
        Ld = [[to_fraction(x) for x in row] for row in Lraw]
    elif "L_cols" in factor:
        Ld = _dense_L_from_cols(factor["L_cols"], n)
    else:
        raise ValueError("factor must contain L or L_cols")
    Dd = [to_fraction(x) for x in factor["D"]]
    return {"L": [[rat_str(Ld[i][j]) for j in range(n)] for i in range(n)],
            "D": [rat_str(x) for x in Dd]}


def factorization_to_weights_vectors(factor):
    """Convert factorization to Pod-6 ``weights``/``vectors`` sum-of-squares form.

    M = sum_j w_j v_j v_j^T with w_j = D_j >= 0 and v_j = column j of L.
    """
    if factor is None:
        raise ValueError("factor is None (matrix is not PSD)")
    n = int(factor["n"])
    if "L" in factor:
        Ld = [[to_fraction(x) for x in row] for row in factor["L"]]
    elif "L_cols" in factor:
        Ld = _dense_L_from_cols(factor["L_cols"], n)
    else:
        raise ValueError("factor must contain L or L_cols")
    Dd = [to_fraction(x) for x in factor["D"]]
    weights = []
    vectors = []
    for j in range(n):
        if Dd[j] != 0:
            weights.append(rat_str(Dd[j]))
            vectors.append([rat_str(Ld[i][j]) for i in range(n)])
    return {"weights": weights, "vectors": vectors}


# ===========================================================================
# Round-2: exact Q(sqrt(2)) dual blocks (svec sqrt2 convention)
# ===========================================================================

class Q2:
    """Exact element a + b*sqrt(2) of the real quadratic field Q(sqrt(2))."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return Q2(-self.a, -self.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a * o.a + 2 * self.b * o.b,
                  self.a * o.b + self.b * o.a)

    def __truediv__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        den = o.a * o.a - 2 * o.b * o.b
        if den == 0:
            raise ZeroDivisionError("Q2 division by zero")
        return Q2((self.a * o.a - 2 * self.b * o.b) / den,
                  (self.b * o.a - self.a * o.b) / den)

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def __eq__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def sign(self):
        """Exact sign in {-1, 0, +1} of a + b*sqrt(2)."""
        a, b = self.a, self.b
        if b == 0:
            return (a > 0) - (a < 0)
        if a == 0:
            return (b > 0) - (b < 0)
        if a > 0 and b > 0:
            return 1
        if a < 0 and b < 0:
            return -1
        if a > 0 and b < 0:
            return 1 if a * a > 2 * b * b else -1
        # a < 0, b > 0
        return 1 if 2 * b * b > a * a else -1

    def to_json(self):
        return [rat_str(self.a), rat_str(self.b)]

    def __repr__(self):
        return "Q2(%s,%s)" % (rat_str(self.a), rat_str(self.b))


def as_q2(x):
    if isinstance(x, Q2):
        return x
    return Q2(x)


def q2_matrix_sha256(M):
    """SHA-256 of the canonical exact Q(sqrt2) matrix (pairs [a,b])."""
    n = len(M)
    payload = json.dumps(
        {"n": n, "rows": [[as_q2(M[i][j]).to_json() for j in range(n)]
                          for i in range(n)]},
        sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def ldlt_psd_q2(M, want_factor=False, include_pivots=False):
    """Exact LDL^T PSD decision for a symmetric matrix with Q(sqrt2) entries.

    Direct exact elimination over Q(sqrt2): negative pivot or a zero pivot with
    a nonzero remaining row/column entry => exact non-PSD certificate; zero
    pivots with zero remaining row/column are legal singular-PSD pivots.
    Optionally returns sparse unit-lower L and diagonal D (Q(sqrt2) pairs).
    """
    n = len(M)
    A = [[as_q2(M[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if not (A[i][j] - A[j][i]).is_zero():
                raise ValueError("Q2 matrix is not symmetric at (%d,%d)" % (i, j))
    t0 = time.perf_counter()
    L_entries = []
    D = []
    zero_idx = []
    pivots = []
    rank = 0
    for i in range(n):
        d = A[i][i]
        sg = d.sign()
        if sg < 0:
            return {
                "psd": False, "verdict": "not_psd", "method": "q2_direct_ldlt",
                "n": n, "rank_at_least": rank, "n_positive_pivots": rank,
                "n_zero_pivots": len(zero_idx), "zero_pivot_indices": zero_idx,
                "reason": "negative pivot at index %d" % i,
                "index": i, "pivot_q2": d.to_json(),
                "pivot_sign": -1,
                "elapsed_s": time.perf_counter() - t0,
                "factorization": None,
            }
        if sg == 0:
            bad = -1
            for j in range(i + 1, n):
                if not A[j][i].is_zero():
                    bad = j
                    break
            if bad >= 0:
                return {
                    "psd": False, "verdict": "not_psd", "method": "q2_direct_ldlt",
                    "n": n, "rank_at_least": rank, "n_positive_pivots": rank,
                    "n_zero_pivots": len(zero_idx), "zero_pivot_indices": zero_idx,
                    "reason": ("zero pivot at index %d with nonzero off-diagonal "
                               "row entry at index %d" % (i, bad)),
                    "index": i, "pivot_q2": ["0", "0"],
                    "offdiag_row": bad, "offdiag_q2": A[bad][i].to_json(),
                    "pivot_sign": 0,
                    "elapsed_s": time.perf_counter() - t0,
                    "factorization": None,
                }
            zero_idx.append(i)
            D.append(Q2(0))
            pivots.append(Q2(0))
            continue
        D.append(d)
        pivots.append(d)
        rank += 1
        for j in range(i + 1, n):
            aji = A[j][i]
            if aji.is_zero():
                continue
            f = aji / d
            if want_factor:
                L_entries.append([j, i, f.to_json()])
            Aj = A[j]
            for k in range(j, n):
                aki = A[k][i]
                if not aki.is_zero():
                    A[k][j] = A[k][j] - f * aki
    out = {
        "psd": True, "verdict": "psd", "method": "q2_direct_ldlt",
        "n": n, "rank": rank, "n_positive_pivots": rank,
        "n_zero_pivots": len(zero_idx), "zero_pivot_indices": zero_idx,
        "positive_definite": bool(len(zero_idx) == 0),
        "reason": "all pivots >= 0; every zero pivot verified as a zero remaining row/column",
        "elapsed_s": time.perf_counter() - t0,
        "factorization": None,
    }
    if include_pivots:
        out["pivots_q2"] = [p.to_json() for p in pivots]
    if want_factor:
        out["factorization"] = {
            "format": "q2_sparse_unit_lower_L_and_D",
            "n": n,
            "D_q2": [d.to_json() for d in D],
            "L_entries_q2": L_entries,
        }
    return out


def svec_q2_blocks_from_numerators(psd_numerators, dims, layout="rowmajor"):
    """Build exact Q(sqrt2) dual blocks W = 2*Dz*Z from integer svec numerators.

    Conic svec convention: off-diagonal entries are scaled by sqrt(2) relative
    to the matrix entries, so for integer numerators v with common positive
    denominator Dz:
        Z_ii = v_ii / Dz,   Z_ij = v_ij / (sqrt(2) * Dz).
    We return W = 2*Dz*Z, which has Q(sqrt2) entries
        W_ii = 2 v_ii,   W_ij = v_ij * sqrt(2)  (i != j),
    and PSD(W) <=> PSD(Z) because 2*Dz > 0.
    layout 'rowmajor': upper triangle rows i outer, j = i..d-1;
    layout 'colmajor': columns j outer, i = 0..j.
    """
    nums = [int(v) for v in psd_numerators]
    blocks = []
    t = 0
    for d in dims:
        d = int(d)
        need = d * (d + 1) // 2
        sl = nums[t:t + need]
        if len(sl) != need:
            raise ValueError("svec numerators too short at block dim %d" % d)
        t += need
        W = [[Q2(0) for _ in range(d)] for _ in range(d)]
        p = 0
        if layout == "colmajor":
            for j in range(d):
                for i in range(j + 1):
                    v = sl[p]
                    p += 1
                    if i == j:
                        W[i][i] = Q2(2 * v, 0)
                    else:
                        q = Q2(0, v)
                        W[i][j] = q
                        W[j][i] = q
        elif layout == "rowmajor":
            for i in range(d):
                for j in range(i, d):
                    v = sl[p]
                    p += 1
                    if i == j:
                        W[i][i] = Q2(2 * v, 0)
                    else:
                        q = Q2(0, v)
                        W[i][j] = q
                        W[j][i] = q
        else:
            raise ValueError("layout must be 'rowmajor' or 'colmajor'")
        blocks.append(W)
    if t != len(nums):
        raise ValueError("leftover svec numerators: used %d of %d" % (t, len(nums)))
    return blocks


def certify_svec_dual_blocks(psd_numerators, dims, labels=None, layout="rowmajor",
                             want_factor=False, include_pivots=False):
    """Exact PSD decision (and optional Q(sqrt2) factorisation) on svec blocks.

    Returns {"summary": {...}, "blocks": [...]} with the same interpretation
    as certify_block_set, but for Q(sqrt2) dual blocks reconstructed from a
    rational svec dual vector's PSD numerator slice.
    """
    blocks = svec_q2_blocks_from_numerators(psd_numerators, dims, layout=layout)
    t0 = time.perf_counter()
    results = []
    n_psd = 0
    n_not_psd = 0
    failed_indices = []
    failed_labels = []
    for bi, (W, d) in enumerate(zip(blocks, dims)):
        name = str(labels[bi]) if labels is not None else "block_%02d" % bi
        r = ldlt_psd_q2(W, want_factor=want_factor,
                        include_pivots=include_pivots)
        is_psd = bool(r["psd"])
        rec = {
            "index": bi, "name": name, "dim": int(d),
            "psd_exact": is_psd,
            "rank": r.get("rank"),
            "n_zero_pivots": r.get("n_zero_pivots"),
            "reason": r.get("reason"),
            "elapsed_s": r.get("elapsed_s"),
            "sha256_q2": q2_matrix_sha256(W),
            "factorization": r.get("factorization"),
        }
        if not is_psd:
            rec["failure_index"] = r.get("index")
            rec["pivot_q2"] = r.get("pivot_q2")
            if "offdiag_row" in r:
                rec["offdiag_row"] = r.get("offdiag_row")
                rec["offdiag_q2"] = r.get("offdiag_q2")
            failed_indices.append(bi)
            failed_labels.append(name)
            n_not_psd += 1
        else:
            n_psd += 1
        if include_pivots and "pivots_q2" in r:
            rec["pivots_q2"] = r["pivots_q2"]
        results.append(rec)
    summary = {
        "n_blocks": len(results),
        "n_psd": n_psd,
        "n_not_psd": n_not_psd,
        "all_psd_exact": bool(n_not_psd == 0 and len(results) > 0),
        "failed_block_indices": failed_indices,
        "failed_block_labels": failed_labels,
        "total_svec_rows": sum(int(d) * (int(d) + 1) // 2 for d in dims),
        "total_elapsed_s": time.perf_counter() - t0,
        "scale_note": "block W = 2*Dz*Z (Q(sqrt2)); positive scaling preserves PSD",
    }
    return {"summary": summary, "blocks": results}


# ===========================================================================
# Round-2: VQ block-set layout, loaders, and batch certification
# ===========================================================================

# The 32 realified PSD blocks of the VQ-strengthened degree-4 K-lift model
# (22 prior old/K blocks + 10 new VQ Gram-localizer blocks).  Realified
# dimensions are 2*complex_dim; max real dim 96 (complex dim 48).
VQ_BLOCK_LABELS = [
    "old:A1_triv", "old:A1_std", "old:A2_triv", "old:A2_std",
    "old:B1_triv", "old:B1_std", "old:B2_triv", "old:B2_std",
    "old:E_triv", "old:E_std", "old:M2_triv", "old:M2_std",
    "clique_K:A1_triv", "clique_K:A1_std", "clique_K:A2_triv", "clique_K:A2_std",
    "clique_K:B1_triv", "clique_K:B1_std", "clique_K:B2_triv", "clique_K:B2_std",
    "clique_K:E_triv", "clique_K:E_std",
    "VQ:A1_triv", "VQ:A1_std", "VQ:A2_triv", "VQ:A2_std",
    "VQ:B1_triv", "VQ:B1_std", "VQ:B2_triv", "VQ:B2_std",
    "VQ:E_triv", "VQ:E_std",
]
VQ_BLOCK_DIMS = [
    42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12,
    48, 24, 48, 24, 96, 48, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48,
]
VQ_BLOCK_LAYOUT = dict(zip(VQ_BLOCK_LABELS, VQ_BLOCK_DIMS))


def load_vq_block_layout(path=None):
    """Return (labels, dims) for the 32-block VQ model.

    If path is given (e.g. ../../model/VQ_psd_labels.json relative to this
    agent dir) loads from it; otherwise returns the embedded constants.
    """
    if path and os.path.exists(path):
        with open(path) as fh:
            d = json.load(fh)
        return list(d["labels"]), [int(x) for x in d["dims"]]
    return list(VQ_BLOCK_LABELS), list(VQ_BLOCK_DIMS)


def _is_2d_list(obj):
    return (isinstance(obj, (list, tuple)) and len(obj) > 0 and
            isinstance(obj[0], (list, tuple)))


def _classify_hermitian_couple(re_raw, im_raw, bits=40):
    """Classify an (Hre, Him) pair as rational or float Hermitian input."""
    import numpy as np

    def _needs_rounding(x):
        if hasattr(x, "dtype") and hasattr(x, "ndim"):
            return bool(np.iscomplexobj(x) or np.issubdtype(x.dtype, np.floating))
        if hasattr(x, "tolist"):
            x = x.tolist()
        for row in x:
            for v in row:
                if isinstance(v, (float, complex)):
                    return True
        return False

    if _needs_rounding(re_raw) or _needs_rounding(im_raw):
        re_a = np.asarray(re_raw, dtype=float)
        im_a = np.asarray(im_raw, dtype=float)
        if re_a.ndim != 2 or re_a.shape[0] != re_a.shape[1]:
            raise ValueError("Hermitian real part must be a square 2D array")
        if im_a.shape != re_a.shape:
            raise ValueError("Hermitian real/imag shapes differ")
        H = re_a + 1j * im_a
        Hre, Him, info = rationalize_complex_hermitian(H, bits=bits)
        return "hermitian", (Hre, Him), info
    Re = as_fraction_matrix(re_raw, symmetric=True)
    Im = as_fraction_matrix(im_raw, symmetric=False)
    Re, Im = _as_hermitian_pair(Re, Im)
    return "hermitian", (Re, Im), None


def _classify_block_entry(val, bits=40):
    """Convert a raw block entry to rational data.

    Returns (kind, data, rationalization_info):
      kind "real":      data is an n x n symmetric Fraction matrix;
      kind "hermitian": data is a pair (Re, Im) of Fraction matrices
                        (complex Hermitian block, handled via realification).
    Float / complex input is rounded to denominator 2^bits with an exact
    rounding-error report; rational input (int / Fraction / "p/q") is exact.
    """
    import numpy as np

    # explicit wrapper dicts
    if isinstance(val, dict):
        low = {str(k).lower(): k for k in val}
        if "hre" in low and "him" in low:
            return _classify_hermitian_couple(val[low["hre"]], val[low["him"]], bits)
        if "re" in low and "im" in low and "matrix" not in low:
            return _classify_hermitian_couple(val[low["re"]], val[low["im"]], bits)
        for k in ("matrix", "m", "x", "block", "data", "value"):
            if k in low:
                return _classify_block_entry(val[low[k]], bits)
        raise ValueError("unrecognised block dict keys: %r" % list(val.keys()))
    # tuple (Hre, Him)
    if (isinstance(val, tuple) and len(val) == 2 and
            _is_2d_list(val[0]) and _is_2d_list(val[1])):
        return _classify_hermitian_couple(val[0], val[1], bits)
    # numpy arrays
    if hasattr(val, "dtype") and hasattr(val, "ndim"):
        a = val
        if a.ndim != 2 or a.shape[0] != a.shape[1]:
            raise ValueError("block array must be square, got shape %r" % (a.shape,))
        if np.iscomplexobj(a):
            Hre, Him, info = rationalize_complex_hermitian(a, bits=bits)
            return "hermitian", (Hre, Him), info
        if a.dtype == object:
            val = a.tolist()
        elif np.issubdtype(a.dtype, np.floating):
            Mf, info = rationalize_float_matrix(a, bits=bits)
            return "real", Mf, info
        else:
            val = a.tolist()
    if _is_2d_list(val):
        has_complex = False
        has_float = False
        for row in val:
            for x in row:
                if isinstance(x, complex):
                    has_complex = True
                    break
                if isinstance(x, float):
                    has_float = True
            if has_complex:
                break
        if has_complex:
            Hre, Him, info = rationalize_complex_hermitian(
                np.asarray(val, dtype=complex), bits=bits)
            return "hermitian", (Hre, Him), info
        if has_float:
            Mf, info = rationalize_float_matrix(
                np.asarray(val, dtype=float), bits=bits)
            return "real", Mf, info
        Mf = as_fraction_matrix(val, symmetric=True)
        return "real", Mf, None
    raise ValueError("cannot interpret block entry of type %s" % type(val).__name__)


def _extract_block_entries(obj):
    """Return an ordered dict name -> raw block entry from a JSON/NPZ object."""
    if isinstance(obj, dict):
        low = {str(k).lower(): k for k in obj}
        for k in ("blocks", "dual_blocks", "y_blocks", "psd_blocks", "y"):
            if k in low:
                return _extract_block_entries(obj[low[k]])
        return {str(k): v for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        blocks = {}
        for i, item in enumerate(obj):
            if isinstance(item, dict) and any(
                    k in item for k in ("matrix", "M", "X", "Hre", "re", "Re")):
                name = str(item.get("name", item.get("label", "block_%02d" % i)))
                blocks[name] = item
            else:
                blocks["block_%02d" % i] = item
        return blocks
    raise ValueError("cannot interpret block container of type %s" % type(obj).__name__)


def load_blocks(path):
    """Load candidate dual blocks from a .json / .npz / .npy file.

    Returns an ordered dict name -> raw entry (matrix nested list / ndarray /
    dict {"matrix": ...} or {"Hre":..., "Him":...}).
    For .npz only square 2D arrays are kept as blocks (metadata arrays ignored).
    """
    import numpy as np
    ext = os.path.splitext(path)[1].lower()
    if ext == ".json":
        with open(path) as fh:
            obj = json.load(fh)
        return _extract_block_entries(obj)
    if ext == ".npz":
        z = np.load(path, allow_pickle=True)
        d = {}
        for k in z.files:
            a = z[k]
            if getattr(a, "ndim", None) == 2 and a.shape[0] == a.shape[1]:
                d[str(k)] = a
        if d:
            return _extract_block_entries(d)
        return _extract_block_entries({str(k): z[k] for k in z.files})
    if ext == ".npy":
        a = np.load(path, allow_pickle=True)
        return _extract_block_entries({os.path.splitext(os.path.basename(path))[0]: a})
    raise ValueError("unsupported block file extension: %s" % ext)


def certify_block_set(blocks, bits=40, shift=0, auto_shift=False,
                      want_factor=True, want_pod6=False,
                      want_weights_vectors=False, want_witness=True,
                      order="natural", include_factorization=False,
                      include_witness=True):
    """Exact PSD decision (+ factorisation) for a set of candidate dual blocks.

    Parameters
    ----------
    blocks : dict name -> raw entry (rational/float/complex matrix, dict with
             "matrix" or "Hre"/"Him", or tuple (Hre, Him)).
    bits : rationalisation denominator bits (D = 2^bits) for float/complex
           input; rational input is used exactly as given.
    shift : rational diagonal shift (default 0) applied to every block.
    auto_shift : if True, for a non-PSD block search a 2^-bits-grid shift s>=0
           (doubling) with M + sI exactly PSD; the shift is recorded per block.
           A shifted PSD verdict certifies lambda_min(M) >= -s, NOT PSD of M.
    want_factor : compute exact L diag(D) L^T factorisation of PSD blocks.
    want_pod6 : include Pod-6 ``psd_factors`` {L,D} encoding for PSD blocks
           (for a Hermitian block this is the realified symmetric block).
    want_weights_vectors : include the weights/vectors encoding as well.

    Returns {"summary": {...}, "blocks": [...]}.
    """
    results = []
    t0 = time.perf_counter()
    total_svec_rows = 0
    n_psd = 0
    n_not_psd = 0
    for name, raw in blocks.items():
        trec = time.perf_counter()
        kind, data, rinfo = _classify_block_entry(raw, bits=bits)
        hdim = None
        if kind == "real":
            M = data
            real_dim = len(M)
            svec_rows = real_dim * (real_dim + 1) // 2
            if auto_shift:
                sr = find_psd_shift(M, bits=bits, order=order,
                                    want_factor=want_factor,
                                    want_witness=want_witness)
                if sr["found"]:
                    shift_used = sr["shift"]
                    res = sr["result"]
                else:
                    shift_used = None
                    res = ldlt_psd(M, shift=0, order=order,
                                   want_factor=want_factor,
                                   want_witness=want_witness)
            else:
                s_frac = to_fraction(shift)
                shift_used = rat_str(s_frac)
                res = ldlt_psd(M, shift=s_frac, order=order,
                               want_factor=want_factor,
                               want_witness=want_witness)
        else:  # hermitian
            Re, Im = data
            hdim = len(Re)
            real_dim = 2 * hdim
            svec_rows = real_dim * (real_dim + 1) // 2
            if auto_shift:
                R = hermitian_realification(Re, Im)
                sr = find_psd_shift(R, bits=bits, order=order,
                                    want_factor=False,
                                    want_witness=want_witness)
                if sr["found"]:
                    shift_used = sr["shift"]
                    res = ldlt_psd_hermitian(Re, Im,
                                             shift=to_fraction(shift_used),
                                             want_factor=want_factor,
                                             want_witness=want_witness)
                else:
                    shift_used = None
                    res = ldlt_psd_hermitian(Re, Im, shift=0,
                                             want_factor=want_factor,
                                             want_witness=want_witness)
            else:
                s_frac = to_fraction(shift)
                shift_used = rat_str(s_frac)
                res = ldlt_psd_hermitian(Re, Im, shift=s_frac,
                                         want_factor=want_factor,
                                         want_witness=want_witness)
        total_svec_rows += svec_rows
        is_psd = bool(res["psd"])
        shift_zero = (shift_used is None) or (to_fraction(shift_used) == 0)
        rec = {
            "name": str(name),
            "kind": kind,
            "dim": int(hdim) if kind == "hermitian" else int(real_dim),
            "real_dim": int(real_dim),
            "svec_rows": int(svec_rows),
            "psd_exact": is_psd,
            "psd_unshifted": bool(is_psd and shift_zero),
            "shift": shift_used,
            "rank": res.get("rank"),
            "n_zero_pivots": res.get("n_zero_pivots"),
            "positive_definite": res.get("positive_definite"),
            "min_pivot_float": res.get("min_pivot_float"),
            "elapsed_ldlt_s": res.get("elapsed_s"),
            "elapsed_s": time.perf_counter() - trec,
            "rationalization": rinfo,
            "method": res.get("method"),
            "witness": None,
            "pod6_factor": None,
            "pod6_weights_vectors": None,
            "factorization": None,
        }
        if not is_psd:
            n_not_psd += 1
            if want_witness and include_witness and res.get("witness") is not None:
                rec["witness"] = res["witness"]
        else:
            n_psd += 1
            if want_factor and res.get("factorization") is not None:
                fac = res["factorization"]
                if include_factorization:
                    rec["factorization"] = strip_fraction_helpers(fac)
                if want_pod6:
                    rec["pod6_factor"] = factorization_to_pod6(fac)
                if want_weights_vectors:
                    rec["pod6_weights_vectors"] = factorization_to_weights_vectors(fac)
        results.append(rec)
    summary = {
        "n_blocks": len(results),
        "n_psd": n_psd,
        "n_not_psd": n_not_psd,
        "all_psd_unshifted": bool(n_psd == len(results) and len(results) > 0),
        "all_psd_with_shift": bool(n_not_psd == 0 and len(results) > 0),
        "total_real_dims": sum(r["real_dim"] for r in results),
        "total_svec_rows": total_svec_rows,
        "max_real_dim": max((r["real_dim"] for r in results), default=0),
        "total_elapsed_s": time.perf_counter() - t0,
        "rationalization_bits": int(bits),
    }
    return {"summary": summary, "blocks": results}


def strip_fraction_helpers(obj):
    """Return a JSON-serialisable copy with internal Fraction helper keys removed."""
    if isinstance(obj, dict):
        return {k: strip_fraction_helpers(v) for k, v in obj.items()
                if not (isinstance(k, str) and k.startswith("_"))}
    if isinstance(obj, (list, tuple)):
        return [strip_fraction_helpers(v) for v in obj]
    return obj


# ===========================================================================
# Self-test / benchmark harness
# ===========================================================================

def _psd_minors_3x3_exact(M):
    """Sylvester principal-minor PSD criterion for symmetric 3x3 (exact)."""
    a = to_fraction(M[0][0]); b = to_fraction(M[0][1]); c = to_fraction(M[0][2])
    d = to_fraction(M[1][1]); e = to_fraction(M[1][2]); f = to_fraction(M[2][2])
    if a < 0 or d < 0 or f < 0:
        return False
    if a * d - b * b < 0 or a * f - c * c < 0 or d * f - e * e < 0:
        return False
    det = a * (d * f - e * e) - b * (b * f - e * c) + c * (b * e - d * c)
    return det >= 0


def _random_int(rng, lo, hi):
    return rng.randint(lo, hi)


def _gen_random_psd_int(rng, n, rank, bbits=6):
    """Dense integer PSD = B B^T with B n x rank integer entries."""
    B = [[rng.randint(-(1 << bbits), 1 << bbits) for _ in range(rank)] for _ in range(n)]
    M = [[sum(B[i][k] * B[j][k] for k in range(rank)) for j in range(n)] for i in range(n)]
    return M


def _gen_random_sym_int(rng, n, bbits=5):
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            v = rng.randint(-(1 << bbits), 1 << bbits)
            M[i][j] = v
            M[j][i] = v
    return M


def run_selftest(out_path=None):
    """Run the deterministic self-test + benchmark suite; returns report dict."""
    import random
    import platform
    rng = random.Random(20261221)
    cases = []
    groups = {}

    def record(group, name, passed, **info):
        rec = {"group": group, "name": name, "passed": bool(passed)}
        rec.update(info)
        cases.append(rec)
        g = groups.setdefault(group, {"total": 0, "passed": 0, "failed": 0})
        g["total"] += 1
        if passed:
            g["passed"] += 1
        else:
            g["failed"] += 1
        return rec

    # ------------------------------------------------------------------
    # G1: hand fixtures
    # ------------------------------------------------------------------
    fixtures = [
        ("1x1_zero", [[0]], True),
        ("1x1_pos", [[5]], True),
        ("1x1_neg", [[-1]], False),
        ("2x2_zero", [[0, 0], [0, 0]], True),
        ("2x2_offdiag_indef", [[0, 1], [1, 0]], False),
        ("2x2_rank1_ones", [[1, 1], [1, 1]], True),
        ("2x2_rank1_2", [[1, 2], [2, 4]], True),
        ("2x2_pd_half", [[1, F(1, 2)], [F(1, 2), 1]], True),
        ("2x2_neg_det", [[1, 2], [2, 1]], False),
        ("3x3_diag_psd", [[2, 0, 0], [0, 0, 0], [0, 0, 3]], True),
        ("3x3_zero_middle_pivot", [[1, 0, 0], [0, 0, 0], [0, 0, 2]], True),
        ("3x3_indef_zero_middle_pivot", [[1, 0, 0], [0, 0, 1], [0, 1, 0]], False),
        ("3x3_rank2_block", [[1, 1, 0], [1, 1, 0], [0, 0, 1]], True),
        ("3x3_singular_after_pivot", [[1, 1, 0], [1, 1, 0], [0, 0, -1]], False),
        ("3x3_indef_breakdown", [[1, 1, 0], [1, 1, 1], [0, 1, 1]], False),
        ("3x3_w04_dual_fixture_psd", None, True),
    ]
    Z20 = [[F(13, 20), F(-1, 2), F(-3, 20)],
           [F(-1, 2), F(3, 5), F(-1, 10)],
           [F(-3, 20), F(-1, 10), F(1, 4)]]
    for name, M, expect in fixtures:
        if M is None:
            M = Z20
        r = ldlt_psd(M, want_witness=True, want_factor=True)
        ok = (r["psd"] == expect)
        detail = {"got": r["psd"], "expected": expect, "n": len(M)}
        if r["psd"]:
            # verify the factorization identity independently
            fac = r["factorization"]
            L = [[to_fraction(x) for x in row] for row in fac["L"]]
            D = [to_fraction(x) for x in fac["D"]]
            vf = verify_factorization(M, D, L=L)
            ok = ok and vf["ok"]
            detail["factorization_verified"] = vf["ok"]
        else:
            w = r["witness"]
            qf = quadratic_form_exact(M, w["vector"])
            ok = ok and (qf < 0) and w["verified_negative"]
            detail["witness_quadratic_form_exact"] = rat_str(qf)
            detail["witness_verified"] = bool(qf < 0)
        # Fraction reference must agree
        rf = ldlt_psd_fraction(M, want_witness=True)
        ok = ok and (rf["psd"] == expect)
        detail["fraction_reference"] = rf["psd"]
        # Sturm must agree for these small blocks
        rs = sturm_psd(M)
        ok = ok and (rs["psd"] == expect)
        detail["sturm"] = rs["psd"]
        record("fixtures", name, ok, **detail)

    # w04 exact fixture properties (pivots zero count / rank / factorization)
    r = ldlt_psd(Z20, want_factor=True)
    ok = (r["psd"] and r["rank"] == 2 and r["n_zero_pivots"] == 1)
    record("fixtures", "w04_dual_fixture_rank_and_zero_pivot", ok,
           rank=r["rank"], n_zero_pivots=r["n_zero_pivots"],
           min_pivot=r.get("min_pivot"))

    # ------------------------------------------------------------------
    # G2: exhaustive small integer matrices: 2x2 (3^3) and 3x3 (3^6)
    # ------------------------------------------------------------------
    import itertools
    mismatches = []
    cnt = 0
    for vals in itertools.product((-1, 0, 1), repeat=3):
        M = [[vals[0], vals[1]], [vals[1], vals[2]]]
        cnt += 1
        a = ldlt_psd(M)["psd"]
        b = ldlt_psd_fraction(M)["psd"]
        c = sturm_psd(M)["psd"]
        # Sylvester 2x2 principal minors: diag >=0 and det >=0
        d = (M[0][0] >= 0 and M[1][1] >= 0 and
             M[0][0] * M[1][1] - M[0][1] * M[1][0] >= 0)
        if not (a == b == c == d):
            mismatches.append({"M": M, "ldlt": a, "frac": b, "sturm": c,
                               "minors": d})
    record("exhaustive", "exhaustive_2x2_entries_-1_0_1", not mismatches,
           count=cnt, mismatches=mismatches[:5])

    mismatches = []
    cnt = 0
    for vals in itertools.product((-1, 0, 1), repeat=6):
        M = [[vals[0], vals[1], vals[2]],
             [vals[1], vals[3], vals[4]],
             [vals[2], vals[4], vals[5]]]
        cnt += 1
        a = ldlt_psd(M)["psd"]
        b = ldlt_psd_fraction(M)["psd"]
        c = sturm_psd(M)["psd"]
        d = _psd_minors_3x3_exact(M)
        if not (a == b == c == d):
            mismatches.append({"M": M, "ldlt": a, "frac": b, "sturm": c,
                               "minors": d})
    record("exhaustive", "exhaustive_3x3_entries_-1_0_1", not mismatches,
           count=cnt, mismatches=mismatches[:5])

    # ------------------------------------------------------------------
    # G3: randomized cross-checks on PSD / singular / indefinite matrices
    # ------------------------------------------------------------------
    rand_mismatch = []
    factor_bad = []
    witness_bad = []
    for trial in range(60):
        n = rng.randint(1, 8)
        kind = trial % 3
        if kind == 0:
            rank = rng.randint(1, n)
            M = _gen_random_psd_int(rng, n, rank, bbits=3)
            expect = True
        elif kind == 1:
            M = _gen_random_sym_int(rng, n, bbits=3)
            expect = None
        else:
            rank = rng.randint(1, n)
            M = _gen_random_psd_int(rng, n, rank, bbits=3)
            # subtract a random rank-1 negative direction sometimes
            v = [rng.randint(-2, 2) for _ in range(n)]
            for i in range(n):
                for j in range(i + 1):
                    coeff = rng.choice([0, 0, 1, 2])
                    M[i][j] -= v[i] * v[j] * coeff
                    M[j][i] = M[i][j]
            expect = None
        rs = ldlt_psd(M, want_factor=True, want_witness=True)
        rf = ldlt_psd_fraction(M, want_witness=True)
        rt = sturm_psd(M)
        if not (rs["psd"] == rf["psd"] == rt["psd"]):
            rand_mismatch.append({"trial": trial, "n": n,
                                  "ldlt": rs["psd"], "frac": rf["psd"],
                                  "sturm": rt["psd"]})
        if expect is not None and rs["psd"] != expect:
            rand_mismatch.append({"trial": trial, "constructed_expect": expect,
                                  "ldlt": rs["psd"]})
        if rs["psd"]:
            fac = rs["factorization"]
            L = [[to_fraction(x) for x in row] for row in fac["L"]]
            D = [to_fraction(x) for x in fac["D"]]
            vf = verify_factorization(M, D, L=L)
            if not vf["ok"]:
                factor_bad.append({"trial": trial, "detail": vf})
        else:
            w = rs["witness"]
            qf = quadratic_form_exact(M, w["vector"])
            if not qf < 0:
                witness_bad.append({"trial": trial, "qform": rat_str(qf)})
    record("randomized", "random_crosscheck_60", not (rand_mismatch or factor_bad or witness_bad),
           n_mismatch=len(rand_mismatch), n_factor_bad=len(factor_bad),
           n_witness_bad=len(witness_bad), mismatch=rand_mismatch[:5])

    # rational denominators cross-check
    rat_mismatch = []
    for trial in range(25):
        n = rng.randint(2, 7)
        rank = rng.randint(1, n)
        B = [[F(rng.randint(-4, 4), rng.choice([1, 2, 3, 5, 7, 9]))
              for _ in range(rank)] for _ in range(n)]
        M = [[sum(B[i][k] * B[j][k] for k in range(rank)) for j in range(n)]
             for i in range(n)]
        rs = ldlt_psd(M)
        rf = ldlt_psd_fraction(M)
        rt = sturm_psd(M)
        if not (rs["psd"] == rf["psd"] == rt["psd"] == True):
            rat_mismatch.append({"trial": trial, "ldlt": rs["psd"],
                                 "frac": rf["psd"], "sturm": rt["psd"]})
    record("randomized", "rational_psd_25", not rat_mismatch,
           mismatches=rat_mismatch[:5])

    # ------------------------------------------------------------------
    # G4: singular PSD boundary handling / zero pivots / permutations
    # ------------------------------------------------------------------
    boundary = []
    # shuffled diagonal with zeros in arbitrary positions
    for trial in range(10):
        n = rng.randint(3, 8)
        diag = [rng.choice([0, 0, 1, 2, 3, 5]) for _ in range(n)]
        perm = list(range(n))
        rng.shuffle(perm)
        M = [[0] * n for _ in range(n)]
        for i in range(n):
            M[i][i] = diag[perm[i]]
        rs = ldlt_psd(M, want_factor=True)
        rf = ldlt_psd_fraction(M)
        rt = sturm_psd(M)
        nz = sum(1 for x in diag if x == 0)
        ok = (rs["psd"] and rf["psd"] and rt["psd"] and
              rs["n_zero_pivots"] == nz and rs["rank"] == n - nz)
        if rs["psd"]:
            fac = rs["factorization"]
            L = [[to_fraction(x) for x in row] for row in fac["L"]]
            D = [to_fraction(x) for x in fac["D"]]
            ok = ok and verify_factorization(M, D, L=L)["ok"]
        if not ok:
            boundary.append({"trial": trial, "diag": diag,
                             "ldlt": rs["psd"], "zero_piv": rs["n_zero_pivots"],
                             "rank": rs["rank"]})
    record("boundary", "zero_diagonal_shuffled_10", not boundary,
           failures=boundary[:5])

    # rank-deficient dense PSD with many zeros manifesting after elimination
    bnd2 = []
    for trial in range(15):
        n = rng.randint(3, 9)
        rank = rng.randint(1, max(1, n - 1))
        M = _gen_random_psd_int(rng, n, rank, bbits=2)
        rs = ldlt_psd(M, want_factor=True)
        rf = ldlt_psd_fraction(M)
        rt = sturm_psd(M)
        ok = rs["psd"] and rf["psd"] and rt["psd"] and rs["rank"] <= rank
        if rs["psd"]:
            fac = rs["factorization"]
            L = [[to_fraction(x) for x in row] for row in fac["L"]]
            D = [to_fraction(x) for x in fac["D"]]
            ok = ok and verify_factorization(M, D, L=L)["ok"]
            # nullspace dimension n - rank must equal n_zero_pivots
            ok = ok and (rs["n_zero_pivots"] == n - rs["rank"])
        if not ok:
            bnd2.append({"trial": trial, "n": n, "rank_gen": rank,
                         "ldlt": rs["psd"], "rank": rs.get("rank")})
    record("boundary", "rank_deficient_dense_15", not bnd2,
           failures=bnd2[:5])

    # diagonal_desc ordering must agree with natural and verify with perm
    order_bad = []
    for trial in range(10):
        n = rng.randint(2, 7)
        if trial % 2 == 0:
            M = _gen_random_psd_int(rng, n, rng.randint(1, n), bbits=2)
        else:
            M = _gen_random_sym_int(rng, n, bbits=2)
        r1 = ldlt_psd(M)
        r2 = ldlt_psd(M, order="diagonal_desc", want_factor=True, want_witness=True)
        ok = (r1["psd"] == r2["psd"])
        if r2["psd"]:
            fac = r2["factorization"]
            L = [[to_fraction(x) for x in row] for row in fac["L"]]
            D = [to_fraction(x) for x in fac["D"]]
            ok = ok and verify_factorization(M, D, L=L,
                                             require_unit_lower=False)["ok"]
        else:
            w = r2["witness"]
            ok = ok and quadratic_form_exact(M, w["vector"]) < 0
        if not ok:
            order_bad.append({"trial": trial, "r1": r1["psd"], "r2": r2["psd"]})
    record("boundary", "diagonal_desc_symmetric_permutation_10", not order_bad,
           failures=order_bad[:5])

    # ------------------------------------------------------------------
    # G5: diagonal shift semantics
    # ------------------------------------------------------------------
    shift_cases = [
        ("shift_diag_neg_tenth", [[1, 0], [0, F(-1, 10)]],
         F(1, 10), F(1, 11), F(1, 9)),
        ("shift_symmetric_3x3", [[2, 1, 0], [1, 1, 1], [0, 1, 2]],
         None, None, None),
    ]
    shift_bad = []
    for name, M, exact_boundary, too_small, safe in shift_cases:
        r0 = ldlt_psd(M)
        rs = find_psd_shift(M, bits=16)
        ok = rs["found"]
        if ok:
            s = to_fraction(rs["shift"])
            r = rs["result"]
            ok = ok and r["psd"] and (r["shift"] == rat_str(s))
            # verify factorization of M + s I independently (need factor)
            rsf = find_psd_shift(M, bits=16, want_factor=True)
            fac = rsf["result"]["factorization"]
            L = [[to_fraction(x) for x in row] for row in fac["L"]]
            D = [to_fraction(x) for x in fac["D"]]
            ok = ok and verify_factorization(M, D, L=L, shift=s)["ok"]
        if exact_boundary is not None:
            ok = ok and (ldlt_psd(M, shift=exact_boundary)["psd"])
            ok = ok and (not ldlt_psd(M, shift=too_small)["psd"])
            ok = ok and ldlt_psd(M, shift=safe)["psd"]
        if not ok:
            shift_bad.append({"name": name, "shift": rs.get("shift")})
    record("shift", "shift_semantics", not shift_bad, failures=shift_bad[:5])

    # find_psd_shift on a boundary PSD matrix should return shift 0
    fz = find_psd_shift(Z20, bits=16)
    record("shift", "find_psd_shift_already_psd_returns_zero",
           fz["found"] and fz["shift"] == "0")

    # ------------------------------------------------------------------
    # G6: Gershgorin positive + known failure (sufficient condition only)
    # ------------------------------------------------------------------
    Mdd = [[4, 1, 0], [1, 4, 1], [0, 1, 4]]
    rg = gershgorin_psd(Mdd)
    ok = rg["certified"] and ldlt_psd(Mdd)["psd"]
    record("gershgorin", "strict_diag_dominant_certified", ok,
           weights=rg.get("weights"), min_margin=rg.get("min_margin"))
    # equicorrelation rho=3/5 is PD (eigs 9/5, 2/5, 2/5) but NOT diagonally
    # dominant in any positive scaling (summing the inequalities gives
    # sum w >= 2*3/5*sum w, contradiction), so Gershgorin must decline.
    Meq = [[1, F(3, 5), F(3, 5)], [F(3, 5), 1, F(3, 5)], [F(3, 5), F(3, 5), 1]]
    rg2 = gershgorin_psd(Meq)
    record("gershgorin", "too_strong_equicorrelation_declines_but_is_psd",
           (not rg2["certified"]) and ldlt_psd(Meq)["psd"],
           certified=rg2["certified"], ldlt=ldlt_psd(Meq)["psd"])
    # a non-PSD matrix must never be certified by Gershgorin
    Mneg = [[1, 2], [2, 1]]
    rg3 = gershgorin_psd(Mneg)
    record("gershgorin", "non_psd_never_certified", not rg3["certified"])

    # ------------------------------------------------------------------
    # G7: float rationalisation
    # ------------------------------------------------------------------
    import numpy as np
    np_rng = np.random.default_rng(20261221)
    Bf = np_rng.standard_normal((8, 8))
    Mf_psd = Bf @ Bf.T + 0.5 * np.eye(8)
    Mfr, info = rationalize_float_matrix(Mf_psd, bits=40)
    r = ldlt_psd(Mfr)
    ok = r["psd"] and info["max_abs_entry_rounding_error_float"] <= 2.0 ** (-(40 + 1)) + 1e-30
    record("float_rationalization", "float_pd_8x8_40bit_rounding_is_psd", ok,
           max_entry_rounding_error=info["max_abs_entry_rounding_error_float"],
           min_pivot=r.get("min_pivot_float"))
    Mf_indef = Mf_psd.copy()
    Mf_indef[0, 0] -= 10.0
    Mfi, info2 = rationalize_float_matrix(Mf_indef, bits=40)
    r2 = ldlt_psd(Mfi)
    record("float_rationalization", "float_indef_8x8_40bit_rounding_not_psd",
           not r2["psd"], witness_qform=r2["witness"]["quadratic_form_float"])

    # ------------------------------------------------------------------
    # G8: performance / scaling benchmarks
    # ------------------------------------------------------------------
    benchmarks = []
    # dense integer PSD B B^T, moderate 20-bit entries (like 40-bit products)
    for n in (8, 16, 24, 32, 48, 64):
        rank = n
        B = [[rng.randint(-(1 << 20), 1 << 20) for _ in range(rank)] for _ in range(n)]
        M = [[sum(B[i][k] * B[j][k] for k in range(rank)) for j in range(n)]
             for i in range(n)]
        t0 = time.perf_counter()
        r = ldlt_psd(M, want_factor=False, want_witness=False)
        dt = time.perf_counter() - t0
        benchmarks.append({
            "name": f"dense_int_psd_n{n}_entrybits~41",
            "n": n, "entry_bits": 41, "method": "bareiss_ldlt",
            "psd": r["psd"], "rank": r.get("rank"),
            "elapsed_s": dt,
            "min_pivot_float": r.get("min_pivot_float"),
        })
        record("benchmark", f"dense_int_psd_n{n}", r["psd"],
               elapsed_s=dt, rank=r.get("rank"))

    # smaller denominators (2^16) benchmark to show bit growth effect
    for n in (16, 32, 48):
        Bi = [[rng.randint(-(1 << 16), 1 << 16) for _ in range(n)]
              for _ in range(n)]
        D2 = 1 << 32
        M = [[F(sum(Bi[i][k] * Bi[j][k] for k in range(n)), D2)
              for j in range(n)] for i in range(n)]
        t0 = time.perf_counter()
        r = ldlt_psd(M, want_factor=False, want_witness=False)
        dt = time.perf_counter() - t0
        benchmarks.append({
            "name": f"dense_rational_pd_n{n}_denom2^32",
            "n": n, "denominator_bits": 32, "method": "bareiss_ldlt",
            "psd": r["psd"], "rank": r.get("rank"),
            "elapsed_s": dt,
        })
        record("benchmark", f"dense_rational_pd_n{n}", r["psd"], elapsed_s=dt)

    # factorization verification performance (n=16,32,48)
    for n in (16, 32, 48):
        B = [[rng.randint(-64, 64) for _ in range(n)] for _ in range(n)]
        M = [[sum(B[i][k] * B[j][k] for k in range(n)) for j in range(n)]
             for i in range(n)]
        r = ldlt_psd(M, want_factor=True, want_witness=False)
        fac = r["factorization"]
        L = [[to_fraction(x) for x in row] for row in fac["L"]]
        D = [to_fraction(x) for x in fac["D"]]
        t0 = time.perf_counter()
        vf = verify_factorization(M, D, L=L)
        dt = time.perf_counter() - t0
        benchmarks.append({
            "name": f"verify_factorization_n{n}", "n": n,
            "method": "exact_ldlt_factorization_identity",
            "ok": vf["ok"], "elapsed_s": dt,
        })
        record("benchmark", f"verify_factorization_n{n}", vf["ok"], elapsed_s=dt)

    # Sturm timing
    for n in (4, 8, 12):
        B = [[rng.randint(-8, 8) for _ in range(n)] for _ in range(n)]
        M = [[sum(B[i][k] * B[j][k] for k in range(n)) for j in range(n)]
             for i in range(n)]
        t0 = time.perf_counter()
        rs = sturm_psd(M)
        dt = time.perf_counter() - t0
        benchmarks.append({
            "name": f"sturm_n{n}", "n": n, "method": "sturm_exact_charpoly",
            "psd": rs["psd"], "elapsed_s": dt,
        })
        record("benchmark", f"sturm_n{n}", rs["psd"], elapsed_s=dt)

    # ------------------------------------------------------------------
    # G9: Pod-6 verifier psd_factors encoding check (optional external check)
    # ------------------------------------------------------------------
    pod6_info = None
    try:
        _d = os.path.dirname(os.path.abspath(__file__))
        checks_dir = None
        for _ in range(10):
            _cand = os.path.join(_d, "checks")
            if os.path.exists(os.path.join(_cand, "verify_rational_farkas.py")):
                checks_dir = _cand
                break
            _nd = os.path.dirname(_d)
            if _nd == _d:
                break
            _d = _nd
        if checks_dir is None:
            checks_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                      "..", "..", "..", "..", "..", "..", "checks")
        checks_dir = os.path.normpath(checks_dir)
        verifier = os.path.join(checks_dir, "verify_rational_farkas.py")
        if os.path.exists(verifier):
            # build the 8x8 PSD matrix above factor and put it as psd_factor
            # for the simple 1-constraint system  <I,X> = -1  (infeasible),
            # Farkas y=1 gives S = I; instead use system <C,X> = -1 with C = M,
            # so S = M must be PSD and obj = -1 < 0.
            n = 5
            B = [[rng.randint(-4, 4) for _ in range(n)] for _ in range(n)]
            M = [[sum(B[i][k] * B[j][k] for k in range(n)) for j in range(n)]
                 for i in range(n)]
            rr = ldlt_psd(M, want_factor=True)
            if rr["psd"]:
                fac = rr["factorization"]
                Lf = [[to_fraction(x) for x in row] for row in fac["L"]]
                Df = [to_fraction(x) for x in fac["D"]]
                p6 = factorization_to_pod6({"n": n, "L": Lf, "D": Df})
                wv = factorization_to_weights_vectors({"n": n, "L": Lf, "D": Df})
                system = {
                    "psd_blocks": [{"name": "X", "size": n,
                                    "constraint_coeffs": [
                                        [[rat_str(M[i][j]) for j in range(n)]
                                         for i in range(n)]]}],
                    "rhs": ["-1"],
                    "free_variables": [],
                }
                canon = json.dumps(system, sort_keys=True, separators=(",", ":"),
                                   ensure_ascii=True, allow_nan=False).encode()

                def _h(obj):
                    return hashlib.sha256(
                        json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                   ensure_ascii=True, allow_nan=False).encode()
                    ).hexdigest()
                rec = {
                    "map": [["1"]],
                    "reduced_y": ["1"],
                    "system_sha256": hashlib.sha256(canon).hexdigest(),
                    "blocks_sha256": _h(system["psd_blocks"]),
                    "equations_sha256": _h({"rhs": system["rhs"],
                                            "free_variables": system["free_variables"]}),
                }
                manifest = {
                    "manifest_kind": "rational_farkas",
                    "claim_id": "qd-p1-w15-selftest-ldl-factor",
                    "claim_type": "exclusion_certificate",
                    "system": system,
                    "certificate": {"kind": "infeasibility_farkas",
                                    "psd_factors": {"X": p6}},
                    "reconstruction": rec,
                }
                manifest_wv = json.loads(json.dumps(manifest))
                manifest_wv["claim_id"] = "qd-p1-w15-selftest-weights-vectors"
                manifest_wv["certificate"]["psd_factors"] = {"X": wv}
                import subprocess
                import tempfile
                with tempfile.TemporaryDirectory() as td:
                    outs = []
                    for fname, man in (("m_ldl.json", manifest),
                                       ("m_wv.json", manifest_wv)):
                        fp = os.path.join(td, fname)
                        with open(fp, "w") as fh:
                            json.dump(man, fh)
                        cp = subprocess.run(
                            [sys.executable, "-B", "-W", "error", verifier,
                             "--manifest", fp],
                            capture_output=True, text=True)
                        try:
                            parsed = json.loads(cp.stdout)
                        except Exception:
                            parsed = {"parse_error": cp.stdout[-500:]}
                        outs.append({"file": fname, "returncode": cp.returncode,
                                     "ok": parsed.get("ok")})
                    pod6_ok = all(o["returncode"] == 0 and o["ok"] for o in outs)
                    pod6_info = {"verifier": verifier, "runs": outs,
                                 "both_factor_encodings_accepted": pod6_ok}
                    record("pod6_integration",
                           "verify_rational_farkas_accepts_psd_factors_ldl_and_weights_vectors",
                           pod6_ok, runs=outs)
        else:
            pod6_info = {"verifier": verifier, "present": False}
    except Exception as exc:  # pragma: no cover
        pod6_info = {"error": repr(exc)}
        record("pod6_integration", "verify_rational_farkas_integration",
               False, error=repr(exc))

    n_total = len(cases)
    n_passed = sum(1 for c in cases if c["passed"])
    report = {
        "tool": "exact_psd.py",
        "version": VERSION,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "command": " ".join(sys.argv),
        "all_passed": bool(n_passed == n_total),
        "summary": {"total_cases": n_total, "passed": n_passed,
                    "failed": n_total - n_passed,
                    "groups": groups},
        "benchmarks": benchmarks,
        "pod6_integration": pod6_info,
        "cases": cases,
    }
    if out_path:
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        with open(out_path, "w") as fh:
            json.dump(report, fh, indent=1, sort_keys=False)
            fh.write("\n")
    return report


# ===========================================================================
# CLI
# ===========================================================================

def _load_matrix_file(path):
    """Load a rational matrix from .json (nested list or {'matrix': ...})."""
    with open(path) as fh:
        obj = json.load(fh)
    if isinstance(obj, dict):
        for key in ("matrix", "M", "A", "block", "Y"):
            if key in obj:
                obj = obj[key]
                break
    return obj


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd")
    p_test = sub.add_parser("test", help="exact PSD test of a rational matrix file")
    p_test.add_argument("matrix_json")
    p_test.add_argument("--shift", default="0")
    p_test.add_argument("--factor", action="store_true")
    p_test.add_argument("--out", default=None)
    p_run = sub.add_parser("selftest", help="run deterministic selftest suite")
    p_run.add_argument("--out", default=None)
    p_blocks = sub.add_parser(
        "blocks", help="exact PSD decision (+factorization/encoders) for a block file")
    p_blocks.add_argument("input")
    p_blocks.add_argument("--bits", type=int, default=40)
    p_blocks.add_argument("--shift", default="0")
    p_blocks.add_argument("--auto-shift", action="store_true")
    p_blocks.add_argument("--out", default=None)
    p_blocks.add_argument("--pod6-out", default=None)
    p_blocks.add_argument("--factors-out", default=None)
    args = ap.parse_args(argv)
    if args.cmd == "selftest":
        out = args.out or os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "..", "outputs",
            "exact_psd_selftest.json")
        rep = run_selftest(out)
        print(json.dumps({"all_passed": rep["all_passed"],
                          "summary": rep["summary"],
                          "out": os.path.abspath(out)}, indent=1))
        return 0 if rep["all_passed"] else 1
    if args.cmd == "test":
        M = _load_matrix_file(args.matrix_json)
        r = ldlt_psd(M, shift=args.shift, want_factor=args.factor,
                     want_witness=True)
        txt = json.dumps(strip_fraction_helpers(r), indent=1)
        if args.out:
            with open(args.out, "w") as fh:
                fh.write(txt + "\n")
        else:
            print(txt)
        return 0 if r["psd"] else 1
    if args.cmd == "blocks":
        blocks = load_blocks(args.input)
        res = certify_block_set(
            blocks, bits=args.bits, shift=args.shift,
            auto_shift=args.auto_shift, want_factor=True,
            want_pod6=bool(args.pod6_out),
            want_weights_vectors=bool(args.pod6_out),
            include_factorization=bool(args.factors_out))
        if args.pod6_out:
            pf = {}
            for r in res["blocks"]:
                if r["pod6_factor"] is not None:
                    pf[r["name"]] = {"L_D": r["pod6_factor"]}
                    if r["pod6_weights_vectors"] is not None:
                        pf[r["name"]]["weights_vectors"] = r["pod6_weights_vectors"]
            with open(args.pod6_out, "w") as fh:
                json.dump(pf, fh, indent=1)
                fh.write("\n")
        if args.factors_out:
            with open(args.factors_out, "w") as fh:
                json.dump(
                    {"blocks": [{"name": r["name"],
                                 "factorization": r["factorization"]}
                                for r in res["blocks"]
                                if r["factorization"] is not None]},
                    fh, indent=1)
                fh.write("\n")
        txt = json.dumps(res, indent=1)
        if args.out:
            with open(args.out, "w") as fh:
                fh.write(txt + "\n")
            print(json.dumps(res["summary"], indent=1))
        else:
            print(txt)
        if args.auto_shift:
            return 0 if res["summary"]["all_psd_with_shift"] else 1
        return 0 if res["summary"]["all_psd_unshifted"] else 1
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
