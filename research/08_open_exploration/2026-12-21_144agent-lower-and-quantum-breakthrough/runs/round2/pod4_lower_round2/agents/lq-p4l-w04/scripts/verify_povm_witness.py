#!/usr/bin/env python3
"""verify_povm_witness.py -- standalone independent verifier for
entanglement-assisted zero-error POVM codes on C7 (strong product) C7.

W04 (lq-p4l-w04).  This file has NO imports from common/c7sq.py or any other
campaign file: the graph, all constraints, the numeric checks and the exact
arithmetic checks are implemented here from scratch.

Problem (Cubitt--Leung--Matthews--Winter / Li--Zuiddam, unrestricted ensemble):

    rho is an r x r Hermitian PSD matrix with Tr(rho) = 1.
    beta_i^u (i = 0..m-1, u = 0..48 = vertex of V = Z_7 x Z_7) are Hermitian PSD.
    sum_u beta_i^u = rho                               for every message i.
    beta_i^u beta_j^v = 0  for all i != j and all confusable u,v,
        where u ~ v iff u == v or {u,v} is an edge of C7 strong-product C7
        (equivalently every coordinate has cyclic distance <= 1 mod 7).

A-form (Schmidt-aligned POVM effects): rho PSD, A_i^u Hermitian PSD,
sum_u A_i^u = I_r, and A_i^u rho A_j^v = 0 for all i != j and confusable u,v.
The two forms are equivalent; beta_i^u = rho^{1/2} A_i^u rho^{1/2} is used for
the numeric cross-check (the transpose convention of the old notes gives the
same constraints because they quantify over all ordered i != j).

Rank-one frame special case: W has shape (m, 49, r), W[i,u,:] = w_i^u,
beta_i^u = w_i^u (w_i^u)^*, rho = sum_u w_i^u (w_i^u)^* (must be message
independent).  Frames are converted exactly/numerically to betas and checked.

Inputs
------
* `.npz`: keys `rho` and one of `betas`, `A`/`effects`, `W`/`frames`
  (numeric float64/complex128; real arrays are promoted to complex128).
* `.json`: numeric (floats, or complex as [re,im] / {"re":..,"im":..}) or
  exact.  Exact JSON has `"exact": true`; entries are integers or strings
  "p/q" (Fractions) or [re,im] pairs of those for Q(i).  An optional
  `"exact_field"` object (or one of the preset strings "Q(i)", "Q(sqrt(2))",
  "Q(rho)", "Q(zeta7)") enables a general number-field exact mode: entries
  are coefficient vectors in the power basis of the field generator.

Usage
-----
    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        scripts/verify_povm_witness.py WITNESS [--json REPORT.json] \
        [--tol 1e-12] [--manifest MANIFEST.json] [--no-psd]

Exit status: 0 if the witness passes (PASS_EXACT or PASS_NUMERIC), 1 if it
fails, 2 on input errors.  A PASS_NUMERIC verdict is *not* an exact
certificate; it only means all float residuals are <= tol.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction

import numpy as np

VERIFIER_VERSION = "1.0.0"

# ---------------------------------------------------------------------------
# Graph: C7 strong product C7
# ---------------------------------------------------------------------------
N7 = 7
NV = 49
VERT = [(i, j) for i in range(N7) for j in range(N7)]
VIDX = {p: u for u, p in enumerate(VERT)}


def _confusable(a, b):
    return all(min((x - y) % N7, (y - x) % N7) <= 1 for x, y in zip(a, b))


CONF_ORDERED = [(u, v) for u in range(NV) for v in range(NV)
                if _confusable(VERT[u], VERT[v])]
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV)
         if _confusable(VERT[u], VERT[v])]
NEIGHBORS = [[v for v in range(NV) if _confusable(VERT[u], VERT[v])]
             for u in range(NV)]
assert len(CONF_ORDERED) == NV * 9 == 441
assert len(EDGES) == 196
assert all(len(nb) == 9 for nb in NEIGHBORS)
assert all(u in NEIGHBORS[u] for u in range(NV))
assert len(VIDX) == NV


# ---------------------------------------------------------------------------
# Basic receipts / hashing
# ---------------------------------------------------------------------------
def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def array_receipt(name, a):
    """shape/dtype/nbytes/sha256 of the C-contiguous bytes of a numpy array."""
    a = np.asarray(a)
    c = np.ascontiguousarray(a)
    return {
        "name": name,
        "shape": list(c.shape),
        "dtype": str(c.dtype),
        "nbytes": int(c.nbytes),
        "sha256": sha256_bytes(c.tobytes()),
        "c_contiguous": True,
    }


def file_receipt(path):
    """File-level sha256 plus per-array receipts for .npy/.npz containers."""
    path = os.path.abspath(path)
    out = {
        "path": path,
        "file": os.path.basename(path),
        "size_bytes": os.path.getsize(path),
        "file_sha256": sha256_file(path),
        "format": "other",
        "arrays": [],
    }
    low = path.lower()
    try:
        if low.endswith(".npz"):
            out["format"] = "npz"
            with np.load(path, allow_pickle=False) as z:
                for k in z.files:
                    out["arrays"].append(array_receipt(k, z[k]))
        elif low.endswith(".npy"):
            out["format"] = "npy"
            a = np.load(path, allow_pickle=False)
            out["arrays"].append(array_receipt("array", a))
        elif low.endswith(".json"):
            out["format"] = "json"
    except Exception as exc:  # receipt must never silently claim success
        out["receipt_error"] = "%s: %s" % (type(exc).__name__, exc)
    return out


# ---------------------------------------------------------------------------
# Exact number fields
# ---------------------------------------------------------------------------
def _frac(x):
    if isinstance(x, Fraction):
        return x
    if isinstance(x, bool):
        raise ValueError("bool is not a rational")
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    if isinstance(x, float):
        raise ValueError("floating-point entry is forbidden in an exact witness")
    raise ValueError("cannot parse exact scalar %r" % (x,))


def _trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def _poly_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return _trim(out)


def _poly_sub(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] -= b[i]
    return _trim(out)


def _poly_mul(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                out[i + j] += ai * bj
    return _trim(out)


def _poly_divmod(a, b):
    a = _trim(a)
    b = _trim(b)
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    if len(a) < len(b):
        return [], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    r = list(a)
    lb = len(b)
    while len(r) >= lb:
        d = len(r) - lb
        c = r[-1] / b[-1]
        q[d] = c
        if c != 0:
            for i in range(lb):
                r[d + i] -= c * b[i]
        while r and r[-1] == 0:
            r.pop()
    return _trim(q), _trim(r)


def _poly_xgcd(a, b):
    r0, r1 = _trim(a), _trim(b)
    s0, s1 = [Fraction(1)], []
    t0, t1 = [], [Fraction(1)]
    while r1:
        q, rem = _poly_divmod(r0, r1)
        r0, r1 = r1, rem
        s0, s1 = s1, _poly_sub(s0, _poly_mul(q, s1))
        t0, t1 = t1, _poly_sub(t0, _poly_mul(q, t1))
    if not r0:
        raise ZeroDivisionError("polynomial gcd is zero")
    lc = r0[-1]
    if lc != 1:
        r0 = [c / lc for c in r0]
        s0 = [c / lc for c in s0]
        t0 = [c / lc for c in t0]
    return r0, s0, t0


def _solve_columns(cols, target):
    """Solve sum_k c_k cols[k] = target over Q. cols[k] are vectors (tuples).
    Returns list of Fractions or None if inconsistent."""
    n = len(target)
    m = len(cols)
    # augmented matrix n x (m+1)
    A = [[Fraction(cols[k][i]) for k in range(m)] + [Fraction(target[i])]
         for i in range(n)]
    row = 0
    pivots = []
    for col in range(m):
        piv = None
        for rr in range(row, n):
            if A[rr][col] != 0:
                piv = rr
                break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        pv = A[row][col]
        A[row] = [x / pv for x in A[row]]
        for rr in range(n):
            if rr != row and A[rr][col] != 0:
                f = A[rr][col]
                A[rr] = [A[rr][j] - f * A[row][j] for j in range(m + 1)]
        pivots.append(col)
        row += 1
    # consistency of remaining rows
    for rr in range(row, n):
        if A[rr][m] != 0:
            return None
    sol = [Fraction(0)] * m
    for r, col in enumerate(pivots):
        sol[col] = A[r][m]
    # verify all columns covered? free variables are zero; check exact equation
    for i in range(n):
        s = sum(sol[k] * Fraction(cols[k][i]) for k in range(m))
        if s != Fraction(target[i]):
            return None
    return sol


def _poly_interval_sign(coeffs, lo, hi):
    """Sign of sum coeffs[k] x^k for x in [lo,hi] (0<lo<=hi), or None."""
    if all(c == 0 for c in coeffs):
        return 0
    lower = Fraction(0)
    upper = Fraction(0)
    lk = Fraction(1)
    hk = Fraction(1)
    for c in coeffs:
        if c > 0:
            lower += c * lk
            upper += c * hk
        elif c < 0:
            lower += c * hk
            upper += c * lk
        lk *= lo
        hk *= hi
    if lower > 0:
        return 1
    if upper < 0:
        return -1
    return None


def _eval_poly_at(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


FIELD_PRESETS = {
    # name: modulus low->high (monic), conj image of generator, sign theta,
    # theta minpoly, initial isolating interval [lo, hi]
    "Q(i)": {
        "modulus": [1, 0, 1],
        "conj": [0, -1],
        "theta": [1, 0],
        "theta_minpoly": [-1, 1],
        "interval": [1, 1],
    },
    "Q(sqrt(2))": {
        "modulus": [-2, 0, 1],
        "conj": [0, 1],
        "theta": [0, 1],
        "theta_minpoly": [-2, 0, 1],
        "interval": [1, 2],
    },
    "Q(rho)": {
        "modulus": [1, -2, -1, 1],
        "conj": [0, 1, 0],
        "theta": [0, 1, 0],
        "theta_minpoly": [1, -2, -1, 1],
        "interval": [1, 2],
    },
    "Q(zeta7)": {
        "modulus": [1, 1, 1, 1, 1, 1, 1],
        "conj": [-1, -1, -1, -1, -1, -1],
        # rho = zeta + zeta^{-1} = -1 - zeta^2 - zeta^3 - zeta^4 - zeta^5
        "theta": [-1, 0, -1, -1, -1, -1],
        "theta_minpoly": [1, -2, -1, 1],
        "interval": [1, 2],
    },
}
# aliases
FIELD_PRESETS["Q(i)"] = FIELD_PRESETS["Q(i)"]
FIELD_PRESETS["Q(sqrt2)"] = FIELD_PRESETS["Q(sqrt(2))"]
FIELD_PRESETS["Q(zeta_7)"] = FIELD_PRESETS["Q(zeta7)"]
FIELD_PRESETS["Q(ζ7)"] = FIELD_PRESETS["Q(zeta7)"]


class ExactField:
    """Exact arithmetic in Q (kind='rational') or a number field Q[x]/(m(x))
    with a conjugation involution and an ordering on the conjugation-fixed
    subfield (sufficient for exact Hermitian PSD via LDL^T)."""

    def __init__(self, name="Q", modulus=None, conj_image=None,
                 sign_theta=None, sign_minpoly=None, sign_interval=None):
        self.name = name
        self._sign_cache = {}
        self._conj_cache = {}
        if modulus is None:
            self.kind = "rational"
            self.d = 1
            return
        self.kind = "nf"
        modulus = [_frac(c) for c in modulus]
        assert modulus and modulus[-1] == 1, "modulus must be monic"
        self.modulus = modulus
        self.d = len(modulus) - 1
        self.conj_image = self._elem(conj_image)
        # precompute powers of conj_image for conjugation
        pows = [self.one()]
        for _ in range(1, self.d):
            pows.append(self._mul_raw(pows[-1], self.conj_image))
        self._conj_pows = pows
        self.sign_minpoly = ([_frac(c) for c in sign_minpoly]
                             if sign_minpoly is not None else None)
        self.sign_theta = self._elem(sign_theta) if sign_theta is not None else None
        if sign_interval is not None:
            self._lo = _frac(sign_interval[0])
            self._hi = _frac(sign_interval[1])
        else:
            self._lo = self._hi = None
        self._fixed_basis = None
        if self.sign_theta is not None:
            m = len(self.sign_minpoly) - 1
            basis = [self.one()]
            for _ in range(1, m):
                basis.append(self._mul_raw(basis[-1], self.sign_theta))
            self._fixed_basis = basis
            self._fixed_dim = m

    # ---- element helpers -------------------------------------------------
    def _elem(self, coeffs):
        if isinstance(coeffs, (int, Fraction, str)):
            coeffs = [coeffs]
        vals = [_frac(c) for c in coeffs]
        if len(vals) > self.d:
            raise ValueError("too many coefficients")
        vals = vals + [Fraction(0)] * (self.d - len(vals))
        return tuple(vals)

    def zero(self):
        if self.kind == "rational":
            return Fraction(0)
        return (Fraction(0),) * self.d

    def one(self):
        if self.kind == "rational":
            return Fraction(1)
        return (Fraction(1),) + (Fraction(0),) * (self.d - 1)

    def rational(self, q):
        q = _frac(q)
        if self.kind == "rational":
            return q
        return (q,) + (Fraction(0),) * (self.d - 1)

    def is_zero(self, a):
        if self.kind == "rational":
            return a == 0
        return all(c == 0 for c in a)

    def eq(self, a, b):
        return a == b

    def add(self, a, b):
        if self.kind == "rational":
            return a + b
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        if self.kind == "rational":
            return a - b
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a):
        if self.kind == "rational":
            return -a
        return tuple(-x for x in a)

    def _mul_raw(self, a, b):
        d = self.d
        tmp = [Fraction(0)] * (2 * d - 1)
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            for j, bj in enumerate(b):
                if bj != 0:
                    tmp[i + j] += ai * bj
        m = self.modulus
        for k in range(len(tmp) - 1, d - 1, -1):
            c = tmp[k]
            if c != 0:
                for j in range(d):
                    tmp[k - d + j] -= c * m[j]
                tmp[k] = Fraction(0)
        return tuple(tmp[:d])

    def mul(self, a, b):
        if self.kind == "rational":
            return a * b
        return self._mul_raw(a, b)

    def inv(self, a):
        if self.kind == "rational":
            if a == 0:
                raise ZeroDivisionError
            return Fraction(1) / a
        if self.is_zero(a):
            raise ZeroDivisionError("inverse of zero in field")
        key = a
        if key in self._conj_cache:
            pass
        r, s, t = _poly_xgcd(list(a), self.modulus)
        if len(r) != 1:
            raise ZeroDivisionError("element not invertible (modulus reducible?)")
        inv = _poly_divmod(s, self.modulus)[1]
        return self._elem(inv)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def conj(self, a):
        if self.kind == "rational":
            return a
        key = a
        hit = self._conj_cache.get(key)
        if hit is not None:
            return hit
        out = [Fraction(0)] * self.d
        for k, ak in enumerate(a):
            if ak == 0:
                continue
            pk = self._conj_pows[k]
            for j in range(self.d):
                out[j] += ak * pk[j]
        res = tuple(out)
        self._conj_cache[key] = res
        return res

    def is_fixed(self, a):
        return self.eq(a, self.conj(a))

    def abs2(self, a):
        """a * conj(a), in the conjugation-fixed subfield."""
        return self.mul(a, self.conj(a))

    # ---- ordering on the fixed subfield --------------------------------
    def _refine_root(self):
        lo, hi = self._lo, self._hi
        if lo == hi:
            return
        mid = (lo + hi) / 2
        flo = _eval_poly_at(self.sign_minpoly, lo)
        fmid = _eval_poly_at(self.sign_minpoly, mid)
        if fmid == 0:
            self._lo = self._hi = mid
            return
        if (flo > 0) == (fmid > 0):
            self._lo = mid
        else:
            self._hi = mid

    def sign_fixed(self, a):
        """Sign (+1/-1/0) under the chosen real embedding of the fixed field.
        Raises ValueError if a is not conjugation-fixed."""
        if self.kind == "rational":
            return (a > 0) - (a < 0)
        if not self.is_fixed(a):
            raise ValueError("sign_fixed called on non-fixed element")
        if self.is_zero(a):
            return 0
        hit = self._sign_cache.get(a)
        if hit is not None:
            return hit
        if self._fixed_basis is None:
            raise ValueError("field has no sign embedding spec")
        coeffs = _solve_columns(self._fixed_basis, a)
        if coeffs is None:
            raise ValueError("fixed element not in fixed-field basis span")
        if all(c == 0 for c in coeffs):
            s = 0
        elif self._fixed_dim == 1:
            s = (coeffs[0] > 0) - (coeffs[0] < 0)
        else:
            if self._lo is None:
                raise ValueError("field has no isolating interval")
            guard = 0
            while True:
                s = _poly_interval_sign(coeffs, self._lo, self._hi)
                if s is not None:
                    break
                self._refine_root()
                guard += 1
                if guard > 10000:
                    raise RuntimeError("sign refinement did not terminate")
        self._sign_cache[a] = s
        return s

    # ---- JSON ------------------------------------------------------------
    def from_json(self, x):
        if self.kind == "rational":
            return _frac(x)
        if isinstance(x, (int, str)) and not isinstance(x, bool):
            return self.rational(x)
        if isinstance(x, float) or isinstance(x, bool):
            raise ValueError("floating-point entry is forbidden in an exact witness")
        if isinstance(x, (list, tuple)):
            if len(x) != self.d:
                raise ValueError("field entry must have %d coefficients, got %d"
                                 % (self.d, len(x)))
            return tuple(_frac(c) for c in x)
        raise ValueError("cannot parse field entry %r" % (x,))

    def to_json(self, a):
        if self.kind == "rational":
            return str(a)
        return [str(c) for c in a]

    def describe(self):
        if self.kind == "rational":
            return {"name": "Q", "kind": "rational", "degree": 1}
        return {
            "name": self.name,
            "kind": "number_field",
            "degree": self.d,
            "generator_modulus_low_to_high": [str(c) for c in self.modulus],
            "conjugation_image_of_generator": [str(c) for c in self.conj_image],
            "fixed_field_sign_theta": ([str(c) for c in self.sign_theta]
                                       if self.sign_theta is not None else None),
            "theta_minpoly_low_to_high": ([str(c) for c in self.sign_minpoly]
                                          if self.sign_minpoly is not None else None),
        }


def field_from_spec(spec):
    """spec is None (rational) or a preset string or a dict."""
    if spec is None:
        return None
    if isinstance(spec, str):
        key = spec
        if key not in FIELD_PRESETS:
            raise ValueError("unknown exact_field preset %r" % (spec,))
        p = FIELD_PRESETS[key]
        return ExactField(key, p["modulus"], p["conj"], p["theta"],
                          p["theta_minpoly"], p["interval"])
    name = spec.get("name", "number_field")
    if "preset" in spec:
        p = FIELD_PRESETS[spec["preset"]]
        return ExactField(name, p["modulus"], p["conj"], p["theta"],
                          p["theta_minpoly"], p["interval"])
    modulus = spec.get("modulus")
    if modulus is None:
        return ExactField("Q")
    sign = spec.get("sign_embedding") or {}
    return ExactField(
        name, modulus,
        spec.get("conjugation_image", [0, 1] + [0] * (len(modulus) - 3)),
        sign.get("theta", [1] + [0] * (len(modulus) - 2)),
        sign.get("theta_minpoly", [-1, 1] + [0] * (len(modulus) - 3)),
        sign.get("interval", [1, 1]))


# ---------------------------------------------------------------------------
# Exact matrix helpers
# ---------------------------------------------------------------------------
def _exact_matrix(obj, name, field, nrows, ncols):
    if not isinstance(obj, (list, tuple)) or len(obj) != nrows:
        raise ValueError("%s: expected %d rows" % (name, nrows))
    out = []
    for i, row in enumerate(obj):
        if not isinstance(row, (list, tuple)) or len(row) != ncols:
            raise ValueError("%s: row %d expected %d columns" % (name, i, ncols))
        out.append([field.from_json(x) for x in row])
    return out


def _exact_tensor3(obj, name, field, m, nv, r):
    if not isinstance(obj, (list, tuple)) or len(obj) != m:
        raise ValueError("%s: expected %d messages" % (name, m))
    out = []
    for i in range(m):
        part = obj[i]
        if not isinstance(part, (list, tuple)) or len(part) != nv:
            raise ValueError("%s[%d]: expected %d sites" % (name, i, nv))
        mats = []
        for u in range(nv):
            mats.append(_exact_matrix(part[u], "%s[%d][%d]" % (name, i, u),
                                      field, r, r))
        out.append(mats)
    return out


def _exact_tensor4(obj, name, field, m, nv, r):
    if not isinstance(obj, (list, tuple)) or len(obj) != m:
        raise ValueError("%s: expected %d messages" % (name, m))
    out = []
    for i in range(m):
        part = obj[i]
        if not isinstance(part, (list, tuple)) or len(part) != nv:
            raise ValueError("%s[%d]: expected %d sites" % (name, i, nv))
        mats = []
        for u in range(nv):
            mats.append(_exact_matrix(part[u], "%s[%d][%d]" % (name, i, u),
                                      field, r, r))
        out.append(mats)
    return out


class SparseMat:
    """Sparse rows of an exact r x r matrix: rows[a] = list of (col, value)."""

    __slots__ = ("rows", "r", "is_zero")

    def __init__(self, rows, r):
        self.rows = rows
        self.r = r
        self.is_zero = all(not row for row in rows)


def _to_sparse(M, F):
    r = len(M)
    rows = []
    for a in range(r):
        row = []
        for c in range(r):
            if not F.is_zero(M[a][c]):
                row.append((c, M[a][c]))
        rows.append(row)
    return SparseMat(rows, r)


def _sparse_mul(X, Y, F):
    r = X.r
    rows = []
    for a in range(r):
        acc = {}
        for c, xv in X.rows[a]:
            for b, yv in Y.rows[c]:
                acc[b] = F.add(acc.get(b, F.zero()), F.mul(xv, yv))
        row = []
        for b in sorted(acc):
            if not F.is_zero(acc[b]):
                row.append((b, acc[b]))
        rows.append(row)
    return SparseMat(rows, r)


def _sparse_mul_zero(X, Y, F):
    """Return True iff X @ Y == 0 exactly (sparse row accumulation)."""
    if X.is_zero or Y.is_zero:
        return True
    r = X.r
    for a in range(r):
        if not X.rows[a]:
            continue
        acc = {}
        for c, xv in X.rows[a]:
            for b, yv in Y.rows[c]:
                acc[b] = F.add(acc.get(b, F.zero()), F.mul(xv, yv))
        for val in acc.values():
            if not F.is_zero(val):
                return False
    return True


def _exact_psd_cert(M, F):
    """Exact PSD test + LDL^T certificate for a Hermitian matrix over F.

    Pivoted Hermitian LDL^T: at each step choose a positive diagonal pivot if
    one exists; if all remaining diagonals are zero, either the remaining
    block is zero (PSD) or a 2x2 principal submatrix [[0,a],[conj(a),0]] has
    determinant -|a|^2 < 0 (not PSD).  Negative diagonal -> not PSD.

    On success the certificate records the permutation, the positive pivots
    D_k, the trailing zero block size and that the exact factorization
    M_perm = L D L^* was rebuilt and verified with zero residual.
    """
    n = len(M)
    # Hermiticity
    for a in range(n):
        for b in range(n):
            if not F.eq(M[a][b], F.conj(M[b][a])):
                return False, {"psd": False, "reason": "not Hermitian",
                               "indices": [a, b]}
    W = [[M[a][b] for b in range(n)] for a in range(n)]
    perm = list(range(n))
    pivots = []
    rank = n
    zero_tail = 0
    for k in range(n):
        jpos = None
        jneg = None
        for j in range(k, n):
            s = F.sign_fixed(W[j][j])
            if s > 0:
                jpos = j
                break
            if s < 0:
                jneg = j
        if jpos is None:
            if jneg is not None:
                return False, {
                    "psd": False,
                    "reason": "negative diagonal pivot at step %d" % k,
                    "pivot_element": F.to_json(W[jneg][jneg]),
                    "pivot_index": perm[jneg],
                }
            # all remaining diagonals are exactly zero
            nz = None
            for i in range(k, n):
                for j in range(i + 1, n):
                    if not F.is_zero(W[i][j]):
                        nz = (i, j)
                        break
                if nz is not None:
                    break
            if nz is not None:
                i, j = nz
                return False, {
                    "psd": False,
                    "reason": ("all remaining diagonals zero but off-diagonal "
                               "non-zero: principal 2x2 block [[0,a],[a*,0]] "
                               "has determinant -|a|^2 < 0"),
                    "offdiag_indices": [perm[i], perm[j]],
                    "offdiag_element": F.to_json(W[i][j]),
                }
            rank = k
            zero_tail = n - k
            break
        if jpos != k:
            W[k], W[jpos] = W[jpos], W[k]
            for row in W:
                row[k], row[jpos] = row[jpos], row[k]
            perm[k], perm[jpos] = perm[jpos], perm[k]
        p = W[k][k]
        pivots.append(p)
        invp = F.inv(p)
        for i in range(k + 1, n):
            wik = W[i][k]
            if F.is_zero(wik):
                continue
            for j in range(k + 1, n):
                if not F.is_zero(W[k][j]):
                    W[i][j] = F.sub(W[i][j], F.mul(F.mul(wik, W[k][j]), invp))
        for i in range(k + 1, n):
            W[i][k] = F.zero()
            W[k][i] = F.zero()
    else:
        rank = n
        zero_tail = 0
    # ---- rebuild L, D on the permuted matrix and verify factorization -----
    Mp = [[M[perm[i]][perm[j]] for j in range(n)] for i in range(n)]
    L = [[F.zero() for _ in range(n)] for _ in range(n)]
    D = [F.zero() for _ in range(n)]
    for i in range(n):
        L[i][i] = F.one()
    for j in range(rank):
        D[j] = pivots[j]
        if F.sign_fixed(D[j]) <= 0:
            return False, {"psd": False, "reason": "internal: non-positive pivot"}
        for i in range(j + 1, n):
            num = Mp[i][j]
            for k in range(j):
                if not F.is_zero(L[i][k]):
                    num = F.sub(num, F.mul(F.mul(L[i][k], D[k]),
                                           F.conj(L[j][k])))
            L[i][j] = F.div(num, D[j])
    # verify L D L^* == M_perm exactly
    for i in range(n):
        for j in range(n):
            acc = F.zero()
            for k in range(min(i, j) + 1):
                if k >= rank:
                    break
                if F.is_zero(L[i][k]) or F.is_zero(L[j][k]):
                    continue
                acc = F.add(acc, F.mul(F.mul(L[i][k], D[k]),
                                       F.conj(L[j][k])))
            if not F.eq(acc, Mp[i][j]):
                return False, {"psd": False,
                               "reason": "internal: LDL factorization mismatch",
                               "indices": [i, j]}
    cert = {
        "psd": True,
        "method": "exact Hermitian LDL^T with symmetric positive pivoting",
        "rank": int(rank),
        "trailing_zero_block": int(zero_tail),
        "permutation": [int(x) for x in perm],
        "pivots": [F.to_json(p) for p in pivots],
        "factorization_verified_exact": True,
    }
    return True, cert


def _exact_matrix_zero_rows(M, F):
    return all(F.is_zero(M[a][b]) for a in range(len(M)) for b in range(len(M)))


# ---------------------------------------------------------------------------
# Loading numeric / exact witnesses
# ---------------------------------------------------------------------------
def _num_scalar(x):
    if isinstance(x, bool):
        raise ValueError("bool is not a numeric entry")
    if isinstance(x, (int, float)):
        return complex(float(x), 0.0)
    if isinstance(x, str):
        return complex(float(Fraction(x)), 0.0)
    if isinstance(x, dict):
        if "re" not in x:
            raise ValueError("complex dict entry needs 're'")
        return complex(float(x["re"]), float(x.get("im", 0.0)))
    if isinstance(x, (list, tuple)):
        if len(x) != 2:
            raise ValueError("complex list entry must be [re, im]")
        re = _num_scalar(x[0])
        im = _num_scalar(x[1])
        if re.imag != 0 or im.imag != 0:
            raise ValueError("nested complex scalars not supported")
        return complex(re.real, im.real)
    raise ValueError("cannot parse numeric scalar %r" % (x,))


def _num_tensor(obj, shape, name):
    if len(shape) == 0:
        return _num_scalar(obj)
    if not isinstance(obj, (list, tuple)) or len(obj) != shape[0]:
        raise ValueError("%s: expected leading dimension %d" % (name, shape[0]))
    return np.array([_num_tensor(o, shape[1:], name) for o in obj],
                    dtype=np.complex128)


def _require_keys(d, keys, what):
    for k in keys:
        if k not in d:
            raise ValueError("%s: missing key %r" % (what, k))


def load_witness(path, data=None):
    """Load a witness file into a canonical model dict (numeric or exact)."""
    if data is None:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
    if not isinstance(data, dict):
        raise ValueError("witness JSON must be an object")
    exact = bool(data.get("exact", False)) or ("exact_field" in data
                                               and data.get("exact_field") is not None)
    rep_raw = data.get("representation")
    if rep_raw is None:
        if "betas" in data or "beta" in data:
            rep_raw = "betas"
        elif "A" in data:
            rep_raw = "A"
        elif "effects" in data:
            rep_raw = "effects"
        elif "frames" in data or "W" in data:
            rep_raw = "frames"
        else:
            rep_raw = "betas"
    if rep_raw in ("A", "effect"):
        rep = "A"
    elif rep_raw == "effects":
        rep = "effects"
    elif rep_raw in ("frame", "frames", "W"):
        rep = "frames"
    elif rep_raw in ("beta", "betas"):
        rep = "betas"
    else:
        raise ValueError("unknown representation %r" % (rep_raw,))
    meta = {k: data.get(k) for k in ("witness_id", "kind", "source", "notes",
                                     "provenance", "claim")
            if k in data}
    if not exact:
        return _load_numeric_json(data, rep, meta)
    return _load_exact_json(data, rep, meta)


def _infer_r_m_beta(data, what):
    rho = data["rho"]
    r = len(rho)
    key = "betas" if "betas" in data else None
    if key is None:
        raise ValueError("%s: missing betas" % what)
    arr = data[key]
    m = len(arr)
    return r, m


def _load_numeric_json(data, rep, meta):
    if rep == "effects":
        # shared Pod-6 convention: `effects` may be the beta ensemble
        # (sum_u effects_i^u = rho); the A-form sums to I.  Auto-detect.
        _require_keys(data, ["rho", "effects"], "numeric JSON witness")
        rho_raw = data["rho"]
        r = len(rho_raw)
        rho = _num_tensor(rho_raw, (r, r), "rho")
        arr = data["effects"]
        m = len(arr)
        T = _num_tensor(arr, (m, NV, r, r), "effects")
        I = np.eye(r, dtype=np.complex128)
        s = T.sum(axis=1)
        err_rho = max(float(np.max(np.abs(s[i] - rho))) for i in range(m))
        err_I = max(float(np.max(np.abs(s[i] - I))) for i in range(m))
        if err_rho <= err_I:
            rep = "betas"
            model = {"exact": False, "representation": rep, "r": r, "rho": rho,
                     "meta": meta, "m": m, "betas": T}
        else:
            rep = "A"
            model = {"exact": False, "representation": rep, "r": r, "rho": rho,
                     "meta": meta, "m": m, "A": T}
        return model
    keys = ["rho"]
    if rep == "betas":
        keys.append("betas")
    elif rep == "A":
        keys += ["A"] if "A" in data else ["effects"]
    else:
        keys += ["frames"] if "frames" in data else ["W"]
    _require_keys(data, keys, "numeric JSON witness")
    rho_raw = data["rho"]
    if not isinstance(rho_raw, list) or not rho_raw or not isinstance(rho_raw[0], list):
        raise ValueError("rho must be a nonempty 2D list")
    r = len(rho_raw)
    rho = _num_tensor(rho_raw, (r, r), "rho")
    model = {"exact": False, "representation": rep, "r": r, "rho": rho,
             "meta": meta}
    if rep == "betas":
        arr = data["betas"]
        if not isinstance(arr, list) or not arr:
            raise ValueError("betas must be nonempty")
        m = len(arr)
        if len(arr[0]) != NV:
            raise ValueError("betas must have %d sites (got %d)" % (NV, len(arr[0])))
        model["m"] = m
        model["betas"] = _num_tensor(arr, (m, NV, r, r), "betas")
    elif rep == "A":
        key = "A" if "A" in data else "effects"
        arr = data[key]
        m = len(arr)
        if len(arr[0]) != NV:
            raise ValueError("%s must have %d sites" % (key, NV))
        model["m"] = m
        model["A"] = _num_tensor(arr, (m, NV, r, r), key)
    else:
        key = "frames" if "frames" in data else "W"
        arr = data[key]
        m = len(arr)
        if len(arr[0]) != NV:
            raise ValueError("%s must have %d sites" % (key, NV))
        model["m"] = m
        model["W"] = _num_tensor(arr, (m, NV, r), key)
    for k in ("m", "r", "NV"):
        if k in data and data[k] is not None:
            exp = model.get(k.lower(), model.get(k))
            if k == "NV":
                if int(data[k]) != NV:
                    raise ValueError("NV must be 49")
            elif int(data[k]) != int(model[k.lower() if k != "NV" else "m"]):
                raise ValueError("declared %s=%s does not match data" % (k, data[k]))
    return model


def _load_exact_json(data, rep, meta):
    spec = data.get("exact_field", None)
    # detect auto-Gaussian: no spec and some scalar is a 2-list
    def scan_scalar(x):
        if isinstance(x, (list, tuple)):
            return True
        return False
    if spec is None:
        # do we have any complex pairs? check rho first entry
        auto_q_i = False
        rho0 = data.get("rho")
        if isinstance(rho0, list) and rho0 and isinstance(rho0[0], list):
            if rho0[0] and isinstance(rho0[0][0], list):
                auto_q_i = True
        if not auto_q_i:
            for key in ("betas", "A", "effects"):
                if key in data:
                    arr = data[key]
                    try:
                        if isinstance(arr[0][0][0][0], list):
                            auto_q_i = True
                    except Exception:
                        pass
            if not auto_q_i and ("frames" in data or "W" in data):
                arr = data.get("frames", data.get("W"))
                try:
                    if isinstance(arr[0][0][0], list):
                        auto_q_i = True
                except Exception:
                    pass
        if auto_q_i:
            spec = "Q(i)"
        else:
            spec = None
    field = field_from_spec(spec)
    if field is None:
        field = ExactField("Q")
    rho_raw = data["rho"]
    if not isinstance(rho_raw, list) or not rho_raw:
        raise ValueError("rho must be a nonempty 2D list")
    r = len(rho_raw)
    rho = _exact_matrix(rho_raw, "rho", field, r, r)
    model = {"exact": True, "representation": rep, "r": r, "rho": rho,
             "field": field, "meta": meta}
    if rep == "effects":
        _require_keys(data, ["effects"], "exact witness")
        arr = data["effects"]
        m = len(arr)
        if not isinstance(arr, list) or not arr or len(arr[0]) != NV:
            raise ValueError("effects must be m x %d x r x r" % NV)
        T = _exact_tensor4(arr, "effects", field, m, NV, r)
        # compare sum_u effects_0^u against rho and against I
        s = [[field.zero() for _ in range(r)] for _ in range(r)]
        for u in range(NV):
            for a in range(r):
                for b in range(r):
                    s[a][b] = field.add(s[a][b], T[0][u][a][b])
        is_rho = all(field.eq(s[a][b], rho[a][b]) for a in range(r) for b in range(r))
        is_I = all(field.eq(s[a][b], field.one() if a == b else field.zero())
                   for a in range(r) for b in range(r))
        if is_rho or not is_I:
            rep = "betas"
            model["representation"] = "betas"
            model["m"] = m
            model["betas"] = T
        else:
            rep = "A"
            model["representation"] = "A"
            model["m"] = m
            model["A"] = T
    elif rep == "betas":
        _require_keys(data, ["betas"], "exact witness")
        arr = data.get("betas", data.get("beta"))
        m = len(arr)
        if not isinstance(arr, list) or not arr or len(arr[0]) != NV:
            raise ValueError("betas must be m x %d x r x r" % NV)
        model["m"] = m
        model["betas"] = _exact_tensor4(arr, "betas", field, m, NV, r)
    elif rep == "A":
        key = "A" if "A" in data else "effects"
        _require_keys(data, [key], "exact witness")
        arr = data[key]
        m = len(arr)
        if not isinstance(arr, list) or not arr or len(arr[0]) != NV:
            raise ValueError("%s must be m x %d x r x r" % (key, NV))
        model["m"] = m
        model["A"] = _exact_tensor4(arr, key, field, m, NV, r)
    else:
        key = "frames" if "frames" in data else "W"
        _require_keys(data, [key], "exact witness")
        arr = data[key]
        m = len(arr)
        if not isinstance(arr, list) or not arr or len(arr[0]) != NV:
            raise ValueError("%s must be m x %d x r" % (key, NV))
        W = []
        for i in range(m):
            rows = []
            for u in range(NV):
                if not isinstance(arr[i][u], (list, tuple)) or len(arr[i][u]) != r:
                    raise ValueError("%s[%d][%d] must have length r" % (key, i, u))
                rows.append([field.from_json(x) for x in arr[i][u]])
            W.append(rows)
        model["m"] = m
        model["W"] = W
    for k in ("m", "r"):
        if k in data and data[k] is not None and int(data[k]) != int(model[k]):
            raise ValueError("declared %s does not match data" % k)
    if "NV" in data and int(data["NV"]) != NV:
        raise ValueError("NV must be 49")
    return model


def load_npz_witness(path):
    with np.load(path, allow_pickle=False) as z:
        keys = set(z.files)
        if "rho" in keys:
            rho = np.asarray(z["rho"], dtype=np.complex128)
        else:
            rho = None
        if "Y" in keys and "rho" in keys:
            # factor form: beta_i^u = Y_i^u (Y_i^u)^H, Y shape (m,49,r,s)
            rep = "Y"
            arr = np.asarray(z["Y"], dtype=np.complex128)
        elif "betas" in keys or "beta" in keys:
            rep = "betas"
            arr = np.asarray(z["betas"] if "betas" in keys else z["beta"],
                             dtype=np.complex128)
        elif "A" in keys:
            rep = "A"
            arr = np.asarray(z["A"], dtype=np.complex128)
        elif "effects" in keys:
            # shared Pod-6 convention: `effects` is the beta ensemble
            # (sum_u effects_i^u = rho).  Auto-detect A-form if it sums to I.
            rep = "effects"
            arr = np.asarray(z["effects"], dtype=np.complex128)
        elif "W" in keys or "frames" in keys:
            rep = "frames"
            k = "W" if "W" in keys else "frames"
            arr = np.asarray(z[k], dtype=np.complex128)
        else:
            raise ValueError("npz must contain betas, A/effects or W/frames")
    if rep == "Y":
        if arr.ndim != 4 or arr.shape[1] != NV:
            raise ValueError("Y must have shape (m, 49, r, s)")
        m, _, r, s = arr.shape
        if rho is None:
            raise ValueError("rho is required with Y")
        if rho.shape != (r, r):
            raise ValueError("rho shape mismatch with Y")
        factor_rank = int(s)
        Y_full = arr
        Mfac = np.einsum("iuak,iubk->iuab", Y_full, Y_full.conj())
        sums = Mfac.sum(axis=1)
        I_r = np.eye(r, dtype=np.complex128)
        err_I = max(float(np.max(np.abs(sums[i] - I_r))) for i in range(m))
        err_rho = max(float(np.max(np.abs(sums[i] - rho))) for i in range(m))
        if err_I <= err_rho:
            # W07 convention: A_i^u = Y_i^u Y_i^{u*}; sum_u A_i^u = I,
            # beta_i^u = rho^{1/2} A_i^u rho^{1/2}
            rep = "A"
            model_extra = {"factor_representation": "Y=A-factor",
                           "factor_rank": factor_rank,
                           "Y_sum_err_I": err_I, "Y_sum_err_rho": err_rho}
        else:
            # beta-factor convention: beta_i^u = Y_i^u Y_i^{u*}
            rep = "betas"
            model_extra = {"factor_representation": "Y=beta-factor",
                           "factor_rank": factor_rank,
                           "Y_sum_err_I": err_I, "Y_sum_err_rho": err_rho}
        arr = Mfac
    if rep == "effects":
        if arr.ndim != 4 or arr.shape[1] != NV or arr.shape[2] != arr.shape[3]:
            raise ValueError("effects must have shape (m, 49, r, r)")
        m, _, r, r2 = arr.shape
        if rho is None:
            raise ValueError("rho is required")
        if rho.shape != (r, r):
            raise ValueError("rho shape mismatch")
        s = arr.sum(axis=1)
        I = np.eye(r, dtype=np.complex128)
        err_rho = max(float(np.max(np.abs(s[i] - rho))) for i in range(m))
        err_I = max(float(np.max(np.abs(s[i] - I))) for i in range(m))
        rep = "betas" if err_rho <= err_I else "A"
    if rep == "frames":
        if arr.ndim != 3 or arr.shape[1] != NV:
            raise ValueError("frames must have shape (m, 49, r)")
        m, _, r = arr.shape
        if rho is None:
            betas0 = np.einsum("ua,ub->uab", arr[0], arr[0].conj())
            rho = betas0.sum(axis=0)
    else:
        if arr.ndim != 4 or arr.shape[1] != NV or arr.shape[2] != arr.shape[3]:
            raise ValueError("%s must have shape (m, 49, r, r)" % rep)
        m, _, r, r2 = arr.shape
        if rho is None:
            raise ValueError("rho is required")
        if rho.shape != (r, r):
            raise ValueError("rho shape mismatch")
    if rho is None or rho.shape != (r, r):
        raise ValueError("invalid rho shape")
    model = {"exact": False, "representation": rep, "r": int(r),
             "m": int(m), "rho": rho, "meta": {}}
    if "model_extra" in locals():
        model["meta"].update(model_extra)
        model["factor_representation"] = model_extra.get("factor_representation")
        model["factor_rank"] = model_extra.get("factor_rank")
    if rep == "betas":
        model["betas"] = arr
    elif rep == "A":
        model["A"] = arr
    else:
        model["W"] = arr
    return model


# ---------------------------------------------------------------------------
# Numeric verification
# ---------------------------------------------------------------------------
def _mat_herm_stats(X):
    if X.size == 0:
        return {"max_abs": 0.0, "fro": 0.0}
    D = X - X.conj().T
    return {"max_abs": float(np.max(np.abs(D))),
            "fro": float(np.linalg.norm(D))}


def _min_eig_herm(X):
    H = 0.5 * (X + X.conj().T)
    return float(np.min(np.linalg.eigvalsh(H)))


def _herm_sqrt(X, inverse=False, rel_tol=1e-12):
    """Hermitian PSD square root (or pseudo-inverse square root) via eigh."""
    H = 0.5 * (X + X.conj().T)
    w, V = np.linalg.eigh(H)
    wmax = float(np.max(np.abs(w))) if w.size else 0.0
    thresh = max(rel_tol * wmax, 1e-300)
    pos = w > thresh
    if inverse:
        vals = np.zeros_like(w)
        vals[pos] = 1.0 / np.sqrt(w[pos])
    else:
        vals = np.sqrt(np.where(pos, w, 0.0))
    return (V * vals) @ V.conj().T, pos


def _numeric_cross_beta(betas, r, rho_norm):
    m = betas.shape[0]
    out = {"max_fro": 0.0, "max_abs": 0.0, "max_trace_abs": 0.0,
           "argmax_fro": None, "argmax_abs": None, "n_products": 0}
    for i in range(m):
        for j in range(i + 1, m):
            Bj = betas[j]
            for u in range(NV):
                nb = NEIGHBORS[u]
                K = betas[i, u] @ Bj[nb]  # (9, r, r)
                fr = np.sqrt(np.sum(np.abs(K) ** 2, axis=(1, 2)))
                k = int(np.argmax(fr))
                if float(fr[k]) > out["max_fro"]:
                    out["max_fro"] = float(fr[k])
                    out["argmax_fro"] = [i, j, u, int(nb[k])]
                ab = float(np.max(np.abs(K)))
                if ab > out["max_abs"]:
                    out["max_abs"] = ab
                    ia = np.unravel_index(int(np.argmax(np.abs(K))), K.shape)
                    out["argmax_abs"] = [i, j, u, int(nb[int(ia[0])]),
                                         int(ia[1]), int(ia[2])]
                tr = np.abs(np.trace(K, axis1=1, axis2=2))
                kt = int(np.argmax(tr))
                if float(tr[kt]) > out["max_trace_abs"]:
                    out["max_trace_abs"] = float(tr[kt])
                out["n_products"] += int(K.shape[0])
    out["max_fro_rel"] = float(out["max_fro"] / max(rho_norm ** 2, 1e-300))
    return out


def _numeric_cross_A(A, rho):
    m = A.shape[0]
    r = rho.shape[0]
    Ar = np.einsum("iuab,bc->iuac", A, rho)
    out = {"max_fro": 0.0, "max_abs": 0.0, "max_trace_abs": 0.0,
           "argmax_fro": None, "argmax_abs": None, "n_products": 0}
    for i in range(m):
        for j in range(i + 1, m):
            Aj = A[j]
            for u in range(NV):
                nb = NEIGHBORS[u]
                K = Ar[i, u] @ Aj[nb]
                fr = np.sqrt(np.sum(np.abs(K) ** 2, axis=(1, 2)))
                k = int(np.argmax(fr))
                if float(fr[k]) > out["max_fro"]:
                    out["max_fro"] = float(fr[k])
                    out["argmax_fro"] = [i, j, u, int(nb[k])]
                ab = float(np.max(np.abs(K)))
                if ab > out["max_abs"]:
                    out["max_abs"] = ab
                    ia = np.unravel_index(int(np.argmax(np.abs(K))), K.shape)
                    out["argmax_abs"] = [i, j, u, int(nb[int(ia[0])]),
                                         int(ia[1]), int(ia[2])]
                tr = np.abs(np.trace(K, axis1=1, axis2=2))
                kt = int(np.argmax(tr))
                if float(tr[kt]) > out["max_trace_abs"]:
                    out["max_trace_abs"] = float(tr[kt])
                out["n_products"] += int(K.shape[0])
    return out


def verify_numeric(model, tol=1e-12):
    rho = np.asarray(model["rho"], dtype=np.complex128)
    r = rho.shape[0]
    rep = model["representation"]
    out = {
        "exact": False,
        "representation": rep,
        "m": int(model["m"]),
        "r": int(r),
        "NV": NV,
        "tol": float(tol),
        "dtype": "complex128 (verification dtype)",
    }
    checks = {}
    details = {}

    # ---- build canonical beta/A views ------------------------------------
    betas_in = None
    A_in = None
    W_in = None
    frame_sum_res = None
    masked_gram = None
    derived = {}
    rho_provided = True
    if rep == "betas":
        betas_in = np.asarray(model["betas"], dtype=np.complex128)
    elif rep == "A":
        A_in = np.asarray(model["A"], dtype=np.complex128)
    else:
        W_in = np.asarray(model["W"], dtype=np.complex128)
        betas_from_W = np.einsum("iua,iub->iuab", W_in, W_in.conj())
        rho_list = betas_from_W.sum(axis=1)  # (m, r, r)
        frame_sum_res = float(np.max(np.abs(rho_list - rho_list[0])))
        rho = rho_list[0]
        rho_provided = "rho" in model and model.get("rho") is not None
        if rho_provided:
            orig = np.asarray(model["rho"], dtype=np.complex128)
            frame_sum_res = max(frame_sum_res,
                                float(np.max(np.abs(rho_list[0] - orig))))
        betas_in = betas_from_W
        # masked Gram inner products of frame vectors
        gm = 0.0
        gma = 0.0
        for i in range(model["m"]):
            for j in range(i + 1, model["m"]):
                G = np.einsum("ua,va->uv", W_in[i].conj(), W_in[j])
                for u in range(NV):
                    vals = G[u, NEIGHBORS[u]]
                    gma = max(gma, float(np.max(np.abs(vals))))
        masked_gram = {"inner_product_abs_max": gma,
                       "frame_sum_residual": frame_sum_res}

    # ---- Hermiticity -----------------------------------------------------
    herm_rho = _mat_herm_stats(rho)
    details["hermiticity"] = {"rho": herm_rho}
    herm_ok = herm_rho["max_abs"] <= tol
    if betas_in is not None:
        hmax = 0.0
        hsite = None
        for i in range(betas_in.shape[0]):
            for u in range(NV):
                h = float(np.max(np.abs(betas_in[i, u] - betas_in[i, u].conj().T)))
                if h > hmax:
                    hmax = h
                    hsite = [i, u]
        details["hermiticity"]["matrices"] = {"max_abs": hmax, "argmax": hsite,
                                              "representation": "betas"}
        herm_ok = herm_ok and hmax <= tol
    if A_in is not None:
        hmax = 0.0
        hsite = None
        for i in range(A_in.shape[0]):
            for u in range(NV):
                h = float(np.max(np.abs(A_in[i, u] - A_in[i, u].conj().T)))
                if h > hmax:
                    hmax = h
                    hsite = [i, u]
        details["hermiticity"]["matrices"] = {"max_abs": hmax, "argmax": hsite,
                                              "representation": "A"}
        herm_ok = herm_ok and hmax <= tol
    checks["hermitian"] = bool(herm_ok)

    # ---- eigenvalues -----------------------------------------------------
    min_eig_rho = _min_eig_herm(rho)
    w_rho = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    wmax = float(np.max(np.abs(w_rho))) if w_rho.size else 0.0
    rank_rho = int(np.sum(w_rho > max(1e-10 * wmax, 0.0)))
    eig_details = {"rho_min_eig": min_eig_rho,
                   "rho_eigs": [float(x) for x in w_rho],
                   "rho_rank_1e-10_rel": rank_rho}
    psd_ok = min_eig_rho >= -tol
    if betas_in is not None:
        mn = float("inf")
        site = None
        for i in range(betas_in.shape[0]):
            for u in range(NV):
                e = _min_eig_herm(betas_in[i, u])
                if e < mn:
                    mn = e
                    site = [i, u]
        eig_details["beta_min_eig"] = mn
        eig_details["beta_argmin"] = site
        psd_ok = psd_ok and mn >= -tol
    if A_in is not None:
        mn = float("inf")
        site = None
        for i in range(A_in.shape[0]):
            for u in range(NV):
                e = _min_eig_herm(A_in[i, u])
                if e < mn:
                    mn = e
                    site = [i, u]
        eig_details["A_min_eig"] = mn
        eig_details["A_argmin"] = site
        psd_ok = psd_ok and mn >= -tol
    checks["psd"] = bool(psd_ok)
    details["eigenvalues"] = eig_details

    # ---- trace normalization --------------------------------------------
    tr = complex(np.trace(rho))
    trace_ok = abs(tr - 1.0) <= tol and abs(tr.imag) <= tol
    details["trace"] = {"trace_rho": [float(tr.real), float(tr.imag)],
                        "abs_trace_minus_one": float(abs(tr - 1.0))}
    checks["trace_one"] = bool(trace_ok)

    I = np.eye(r, dtype=np.complex128)

    # ---- representation-specific checks ---------------------------------
    if betas_in is not None:
        sum_res = 0.0
        sum_site = None
        for i in range(betas_in.shape[0]):
            s = betas_in[i].sum(axis=0)
            e = float(np.max(np.abs(s - rho)))
            if e > sum_res:
                sum_res = e
                sum_site = i
        rho_norm = float(np.linalg.norm(rho))
        cross = _numeric_cross_beta(betas_in, r, rho_norm)
        crossA = None
        # equivalent A form with A = rho^{-1/2} beta rho^{-1/2} on support
        Rinv, pos = _herm_sqrt(rho, inverse=True)
        A_derived = np.einsum("ab,iubc,cd->iuad", Rinv, betas_in, Rinv)
        # A_derived[i,u] = Rinv beta Rinv
        crossA = _numeric_cross_A(A_derived, rho)
        # support projector: use eigen-decomposition
        Hrho = 0.5 * (rho + rho.conj().T)
        wr, Vr = np.linalg.eigh(Hrho)
        wr_max = float(np.max(np.abs(wr))) if wr.size else 0.0
        posmask = wr > max(1e-12 * wr_max, 1e-300)
        Vpos = Vr[:, posmask]
        P_support = Vpos @ Vpos.conj().T
        Asum = A_derived.sum(axis=1)
        a_sum_vs_I = float(np.max(np.abs(Asum - I)))
        a_sum_vs_P = float(np.max(np.abs(Asum - P_support[None, :, :])))
        details["sum_u_beta_minus_rho"] = {
            "max_abs": sum_res, "max_abs_message": sum_site,
            "fro": float(sum_res * math.sqrt(r * r)),
            "rho_fro": rho_norm,
            "rel": float(sum_res / max(rho_norm, 1e-300)),
        }
        details["cross_message_zero_product"] = cross
        details["A_form"] = {
            "residual": crossA,
            "A_sum_vs_identity": a_sum_vs_I,
            "A_sum_vs_support_projector": a_sum_vs_P,
            "rho_rank_at_1e-12_rel": int(np.sum(posmask)),
            "note": "A_i^u = rho^{-1/2} beta_i^u rho^{-1/2} on support",
        }
        sum_ok = sum_res <= tol
        cross_ok = cross["max_fro"] <= tol and cross["max_abs"] <= tol
        crossA_ok = crossA["max_fro"] <= tol
        checks["sum_u_beta_equals_rho"] = bool(sum_ok)
        checks["cross_zero_product"] = bool(cross_ok)
        checks["A_form_zero"] = bool(crossA_ok)
        details["frame"] = masked_gram
        if masked_gram is not None:
            checks["frame_sum_consistency"] = bool(frame_sum_res <= tol)
            checks["masked_gram_zero"] = bool(
                masked_gram["inner_product_abs_max"] <= tol)
    else:
        # A-form input
        sum_res = 0.0
        sum_site = None
        for i in range(A_in.shape[0]):
            s = A_in[i].sum(axis=0)
            e = float(np.max(np.abs(s - I)))
            if e > sum_res:
                sum_res = e
                sum_site = i
        crossA = _numeric_cross_A(A_in, rho)
        R, pos = _herm_sqrt(rho)
        betas_derived = np.einsum("ab,iubc,cd->iuad", R, A_in, R)
        crossB = _numeric_cross_beta(betas_derived, r, float(np.linalg.norm(rho)))
        details["sum_u_A_minus_identity"] = {
            "max_abs": sum_res, "max_abs_message": sum_site}
        details["cross_message_zero_product"] = crossB
        details["A_form"] = {"residual": crossA,
                             "min_eig_A": eig_details["A_min_eig"]}
        # derived beta eigenvalues
        mn = float("inf")
        for i in range(betas_derived.shape[0]):
            for u in range(NV):
                mn = min(mn, _min_eig_herm(betas_derived[i, u]))
        details["beta_derived_min_eig"] = mn
        details["beta_derived_sum_vs_rho"] = float(max(
            np.max(np.abs(betas_derived[i].sum(axis=0) - rho))
            for i in range(betas_derived.shape[0])))
        sum_ok = sum_res <= tol
        crossA_ok = crossA["max_fro"] <= tol and crossA["max_abs"] <= tol
        crossB_ok = crossB["max_fro"] <= tol
        checks["sum_u_A_equals_identity"] = bool(sum_ok)
        checks["A_form_zero"] = bool(crossA_ok)
        checks["beta_form_zero_derived"] = bool(crossB_ok)

    # ---- residual summary ------------------------------------------------
    resid = {
        "hermiticity_max_abs": details["hermiticity"]["rho"]["max_abs"],
        "min_eig_rho": min_eig_rho,
        "trace_abs_error": details["trace"]["abs_trace_minus_one"],
    }
    if "hermiticity" in details and "matrices" in details["hermiticity"]:
        resid["hermiticity_matrices_max_abs"] = details["hermiticity"]["matrices"]["max_abs"]
    if "sum_u_beta_minus_rho" in details:
        resid["sum_residual_max_abs"] = details["sum_u_beta_minus_rho"]["max_abs"]
    if "sum_u_A_minus_identity" in details:
        resid["sum_A_residual_max_abs"] = details["sum_u_A_minus_identity"]["max_abs"]
    if "cross_message_zero_product" in details:
        resid["cross_product_fro_max"] = details["cross_message_zero_product"]["max_fro"]
        resid["cross_product_abs_max"] = details["cross_message_zero_product"]["max_abs"]
        resid["cross_trace_abs_max"] = details["cross_message_zero_product"]["max_trace_abs"]
    if "A_form" in details and isinstance(details["A_form"], dict) and "residual" in details["A_form"]:
        resid["A_form_fro_max"] = details["A_form"]["residual"]["max_fro"]
    if betas_in is not None:
        resid["beta_min_eig"] = eig_details.get("beta_min_eig")
    if A_in is not None:
        resid["A_min_eig"] = eig_details.get("A_min_eig")
    worst = max([abs(v) for k, v in resid.items()
                 if isinstance(v, (int, float)) and not isinstance(v, bool)
                 and k not in ("trace_abs_error",)])
    out["residuals"] = resid
    out["details"] = details
    out["checks"] = checks
    out["all_checks_pass"] = bool(all(checks.values()))
    out["verdict"] = "PASS_NUMERIC" if out["all_checks_pass"] else "FAIL_NUMERIC"
    out["numeric_certificate"] = False
    out["warning"] = ("numeric PASS is not an exact proof; the witness must pass "
                      "the exact Fraction/number-field verifier to be admitted")
    return out


# ---------------------------------------------------------------------------
# Exact verification
# ---------------------------------------------------------------------------
def _exact_herm_ok(M, F):
    n = len(M)
    for a in range(n):
        for b in range(n):
            if not F.eq(M[a][b], F.conj(M[b][a])):
                return False, [a, b]
    return True, None


def _exact_zero_product_report(X_list, Y_list, F, r, label="beta"):
    """Check X_list[i][u] @ Y_list[j][v] == 0 for all i<j, u~v (ordered pairs).

    X_list and Y_list are the same tensor (for beta products) or two tensors
    (e.g. A_i rho pre-multiplied and A_j).  Returns sparse diagnostics.
    """
    m = len(X_list)
    viol = []
    n_checked = 0
    n_nonzero_pairs = 0
    SX = [[_to_sparse(X_list[i][u], F) for u in range(NV)] for i in range(m)]
    SY = [[_to_sparse(Y_list[i][u], F) for u in range(NV)] for i in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(NV):
                xu = SX[i][u]
                if xu.is_zero:
                    continue
                for v in NEIGHBORS[u]:
                    yv = SY[j][v]
                    n_checked += 1
                    if yv.is_zero:
                        continue
                    n_nonzero_pairs += 1
                    if not _sparse_mul_zero(xu, yv, F):
                        if len(viol) < 20:
                            viol.append({"i": i, "j": j, "u": u, "v": v,
                                         "type": label + "_product_nonzero"})
    return {
        "all_zero": len(viol) == 0,
        "n_pairs_checked": n_checked,
        "n_nonzero_factor_pairs_checked": n_nonzero_pairs,
        "n_violations": None if len(viol) == 20 else len(viol),
        "violations_first": viol,
    }


def _exact_sum_report(T, target, F, r, label):
    m = len(T)
    viol = []
    n_checked = 0
    for i in range(m):
        for a in range(r):
            for b in range(r):
                s = F.zero()
                for u in range(NV):
                    s = F.add(s, T[i][u][a][b])
                n_checked += 1
                if not F.eq(s, target[a][b]):
                    if len(viol) < 20:
                        viol.append({"i": i, "a": a, "b": b,
                                     "got": F.to_json(s),
                                     "expected": F.to_json(target[a][b])})
    return {"all_equal": len(viol) == 0, "n_entries_checked": n_checked,
            "n_violations": None if len(viol) == 20 else len(viol),
            "violations_first": viol}


def verify_exact(model):
    F = model["field"]
    rho = model["rho"]
    r = len(rho)
    rep = model["representation"]
    m = int(model["m"])
    out = {
        "exact": True,
        "representation": rep,
        "m": m,
        "r": int(r),
        "NV": NV,
        "field": F.describe(),
    }
    checks = {}
    details = {}

    # ---- convert frames to betas exactly --------------------------------
    W = None
    if rep == "frames":
        W = model["W"]
        # beta_i^u[a][b] = w_a * conj(w_b)
        betas = []
        rholist = []
        for i in range(m):
            mats = []
            for u in range(NV):
                w = W[i][u]
                M = [[F.mul(w[a], F.conj(w[b])) for b in range(r)]
                     for a in range(r)]
                mats.append(M)
            betas.append(mats)
            rhoi = [[F.zero() for _ in range(r)] for _ in range(r)]
            for u in range(NV):
                for a in range(r):
                    for b in range(r):
                        rhoi[a][b] = F.add(rhoi[a][b], mats[u][a][b])
            rholist.append(rhoi)
        consistent = True
        for i in range(1, m):
            for a in range(r):
                for b in range(r):
                    if not F.eq(rholist[i][a][b], rholist[0][a][b]):
                        consistent = False
        # if rho was provided, it must equal the frame sum
        if model.get("rho") is not None:
            for a in range(r):
                for b in range(r):
                    if not F.eq(model["rho"][a][b], rholist[0][a][b]):
                        consistent = False
        rho = rholist[0]
        checks["frame_sum_equality"] = bool(consistent)
        details["frame"] = {"frame_sum_equal": bool(consistent)}
        model = dict(model)
        model["rho"] = rho
        model["betas"] = betas
        rep_eff = "betas"
    else:
        rep_eff = rep

    # ---- Hermiticity -----------------------------------------------------
    herm_rho_ok, herm_rho_bad = _exact_herm_ok(rho, F)
    details["hermiticity"] = {"rho": bool(herm_rho_ok),
                              "rho_bad_index": herm_rho_bad}
    herm_all = herm_rho_ok
    if rep_eff == "betas":
        bad = None
        count = 0
        T = model["betas"]
        for i in range(m):
            for u in range(NV):
                ok, idx = _exact_herm_ok(T[i][u], F)
                if not ok:
                    herm_all = False
                    count += 1
                    if bad is None:
                        bad = {"i": i, "u": u, "entry": idx}
        details["hermiticity"]["betas_all"] = bool(herm_all)
        details["hermiticity"]["n_nonhermitian_beta_matrices"] = count
        details["hermiticity"]["first_bad"] = bad
    else:
        bad = None
        count = 0
        T = model["A"]
        for i in range(m):
            for u in range(NV):
                ok, idx = _exact_herm_ok(T[i][u], F)
                if not ok:
                    herm_all = False
                    count += 1
                    if bad is None:
                        bad = {"i": i, "u": u, "entry": idx}
        details["hermiticity"]["A_all"] = bool(herm_all)
        details["hermiticity"]["n_nonhermitian_A_matrices"] = count
        details["hermiticity"]["first_bad"] = bad
    checks["hermitian_exact"] = bool(herm_all)

    # ---- trace rho == 1 --------------------------------------------------
    tr = F.zero()
    for a in range(r):
        tr = F.add(tr, rho[a][a])
    trace_eq = F.eq(tr, F.one())
    details["trace_rho"] = {"value": F.to_json(tr), "equals_one": bool(trace_eq)}
    checks["trace_rho_equals_one"] = bool(trace_eq)

    # ---- PSD exact -------------------------------------------------------
    psd_ok, rho_cert = _exact_psd_cert(rho, F)
    details["psd"] = {"rho": rho_cert}
    all_psd = psd_ok
    if rep_eff == "betas":
        T = model["betas"]
    else:
        T = model["A"]
    n_fail = 0
    first_fail = None
    ranks = []
    for i in range(m):
        for u in range(NV):
            ok, cert = _exact_psd_cert(T[i][u], F)
            if not ok:
                all_psd = False
                n_fail += 1
                if first_fail is None:
                    first_fail = {"i": i, "u": u, "certificate": cert}
            else:
                ranks.append(cert["rank"])
    details["psd"]["matrices_all_psd"] = bool(all_psd)
    details["psd"]["n_matrices_checked"] = int(m * NV)
    details["psd"]["n_non_psd"] = int(n_fail)
    details["psd"]["first_failure"] = first_fail
    details["psd"]["rank_min_max"] = ([int(min(ranks)), int(max(ranks))]
                                      if ranks else None)
    checks["psd_exact"] = bool(all_psd)

    # ---- sum and zero-product -------------------------------------------
    if rep_eff == "betas":
        T = model["betas"]
        sum_rep = _exact_sum_report(T, rho, F, r, "beta")
        details["sum_u_beta_equals_rho"] = sum_rep
        checks["sum_u_beta_equals_rho_exact"] = bool(sum_rep["all_equal"])
        cross = _exact_zero_product_report(T, T, F, r, label="beta")
        details["cross_message_zero_product"] = cross
        checks["cross_zero_product_exact"] = bool(cross["all_zero"])
        details["A_form_note"] = ("beta-form exact check is the primary "
                                  "condition; A_i^u = rho^{-1/2} beta_i^u "
                                  "rho^{-1/2} exists over R on support and "
                                  "A_i^u rho A_j^v = 0 is equivalent")
    else:
        T = model["A"]
        I = [[F.one() if a == b else F.zero() for b in range(r)]
             for a in range(r)]
        sum_rep = _exact_sum_report(T, I, F, r, "A")
        details["sum_u_A_equals_identity"] = sum_rep
        checks["sum_u_A_equals_identity_exact"] = bool(sum_rep["all_equal"])
        # pre-multiply by rho: Ai_rho[i][u] = A_i^u rho
        Ai_rho = []
        for i in range(m):
            row = []
            for u in range(NV):
                M = [[F.zero() for _ in range(r)] for _ in range(r)]
                for a in range(r):
                    for c in range(r):
                        if F.is_zero(T[i][u][a][c]):
                            continue
                        for b in range(r):
                            if F.is_zero(rho[c][b]):
                                continue
                            M[a][b] = F.add(M[a][b],
                                            F.mul(T[i][u][a][c], rho[c][b]))
                row.append(M)
            Ai_rho.append(row)
        cross = _exact_zero_product_report(Ai_rho, T, F, r,
                                           label="A_i_rho_A_j")
        details["A_form_zero_product"] = cross
        checks["A_form_zero_exact"] = bool(cross["all_zero"])
        details["beta_form_note"] = ("A-form exact check is the primary "
                                     "condition; beta_i^u = rho^{1/2} A_i^u "
                                     "rho^{1/2} exists over R on support and "
                                     "the beta conditions are equivalent")

    out["details"] = details
    out["checks"] = checks
    out["all_checks_pass"] = bool(all(checks.values()))
    out["verdict"] = "PASS_EXACT" if out["all_checks_pass"] else "FAIL_EXACT"
    out["exact_certificate"] = True
    return out


# ---------------------------------------------------------------------------
# Top-level entry
# ---------------------------------------------------------------------------
def verify_file(path, tol=1e-12, do_psd=True):
    t0 = time.time()
    receipt = file_receipt(path)
    low = path.lower()
    model = None
    if low.endswith(".npz"):
        model = load_npz_witness(path)
    elif low.endswith(".json"):
        model = load_witness(path)
    else:
        raise ValueError("unsupported witness extension: %s" % path)
    if model["exact"]:
        result = verify_exact(model)
    else:
        result = verify_numeric(model, tol=tol)
    report = {
        "verifier": "verify_povm_witness.py",
        "verifier_version": VERIFIER_VERSION,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "input": {"path": os.path.abspath(path), "receipt": receipt},
        "model": {
            "exact": bool(model["exact"]),
            "representation": model["representation"],
            "m": int(model["m"]),
            "r": int(model["r"]),
            "NV": NV,
            "rank_rho": (result.get("details", {}).get("psd", {}).get("rho", {}).get("rank")
                         if model["exact"] else
                         result.get("details", {}).get("eigenvalues", {}).get("rho_rank_1e-10_rel")),
        },
        "meta": model.get("meta", {}),
        "result": result,
        "verdict": result["verdict"],
        "runtime_sec": round(time.time() - t0, 4),
    }
    return report


def _compact(report):
    res = report["result"]
    out = {
        "witness": report["input"]["path"],
        "verdict": report["verdict"],
        "exact": res["exact"],
        "m": res["m"],
        "r": res["r"],
        "checks": res["checks"],
        "runtime_sec": report["runtime_sec"],
    }
    if res["exact"]:
        out["exact_field"] = res["field"]["name"]
    else:
        out["residuals"] = res["residuals"]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Independent verifier for C7⊠² entanglement-assisted "
                    "zero-error POVM witnesses (numeric and exact).")
    ap.add_argument("witness", help=".npz or .json witness file")
    ap.add_argument("--json", default=None, help="write full JSON report here")
    ap.add_argument("--tol", type=float, default=1e-12,
                    help="numeric residual tolerance (default 1e-12)")
    ap.add_argument("--no-psd", action="store_true",
                    help="[reserved] skip PSD checks in numeric mode")
    ap.add_argument("--manifest", default=None,
                    help="optional manifest.json: also verify referenced array "
                         "hashes and that its declared verdict matches")
    args = ap.parse_args(argv)
    try:
        report = verify_file(args.witness, tol=args.tol)
    except Exception as exc:
        err = {"verdict": "ERROR", "error": "%s: %s" % (type(exc).__name__, exc),
               "input": args.witness}
        if args.json:
            with open(args.json, "w", encoding="utf-8") as fh:
                json.dump(err, fh, indent=2)
        print(json.dumps(err, indent=2))
        return 2
    # optional manifest hash audit
    if args.manifest:
        with open(args.manifest, "r", encoding="utf-8") as fh:
            man = json.load(fh)
        audit = {"checks": [], "ok": True}
        files = []
        if "data" in man and isinstance(man["data"], dict):
            files = man["data"].get("files", [])
        for f in files:
            p = f.get("path")
            if not p:
                continue
            if not os.path.isabs(p):
                p = os.path.join(os.path.dirname(os.path.abspath(args.manifest)), p)
            ok_exists = os.path.exists(p)
            sha_ok = ok_exists and sha256_file(p) == f.get("sha256")
            audit["checks"].append({"path": p, "exists": ok_exists,
                                    "sha256_ok": bool(sha_ok)})
            if not sha_ok:
                audit["ok"] = False
        if man.get("verdict") not in (None, report["verdict"]):
            audit["ok"] = False
            audit["declared_verdict"] = man.get("verdict")
            audit["actual_verdict"] = report["verdict"]
        report["manifest_audit"] = audit
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2, sort_keys=False)
        print(json.dumps(_compact(report), indent=2))
    else:
        print(json.dumps(report, indent=2))
    return 0 if report["verdict"] in ("PASS_NUMERIC", "PASS_EXACT") else 1


if __name__ == "__main__":
    sys.exit(main())
