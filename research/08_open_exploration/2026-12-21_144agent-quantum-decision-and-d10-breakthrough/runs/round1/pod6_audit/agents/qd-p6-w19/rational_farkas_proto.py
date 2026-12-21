#!/usr/bin/env python3
"""
rational_farkas_proto.py -- prototype for turning a float CLARABEL dual solution
into an exact rational Farkas / PSD certificate.

Scope
-----
This is a *prototype and design demonstration* for Pod 6 worker qd-p6-w19.  It
contains:

  * exact rational linear algebra (fractions.Fraction, no sympy);
  * a complete exact PSD test / LDL^T factor certificate for symmetric rational
    matrices (1x1 diagonal pivoting; detects negative pivots and forbidden
    zero-diagonal/nonzero-off-diagonal pairs);
  * a general rational Farkas / dual-bound certificate format over several
    PSD blocks, with exact objective beta and exact Farkas margin;
  * two small toy SDPs solved with CLARABEL through CVXPY, then rationalized:
      A. max M_12 over a 3x3 correlation matrix (optimal dual value 1);
      B. Farkas infeasibility of a 3x3 correlation matrix with M_12 <= -29/100
         (exact rational Farkas RHS beta = -1/50);
  * a symmetry-reduced version of toy B with blocks R (2x2) and a (1x1),
    exact primal/dual reconstruction maps to the full 3x3 system, and hashes;
  * an interval-arithmetic alternative using exact rational interval endpoints;
  * deterministic exact self-tests, a certificate-file verifier, and a demo
    that writes captured JSON artifacts.

Nothing here is an NPA degree-4 m=11 certificate.  It is the reference design
and executable toy for the rational verifier that Pod 6 / Pod 1 can lift to the
real symmetry-reduced NPA model.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      rational_farkas_proto.py --demo
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from fractions import Fraction


# ---------------------------------------------------------------------------
# Rational helpers
# ---------------------------------------------------------------------------

def Q(x):
    """Exact rational from Fraction/int/string.  Rejects floats and bools."""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, bool):
        raise TypeError("bool is not an exact rational")
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    raise TypeError("unsupported exact-rational input %r" % (type(x),))


def qs(x):
    """Canonical string for a rational: 'p' or 'p/q' with q>0, reduced."""
    x = Q(x)
    if x.denominator == 1:
        return str(x.numerator)
    return "%d/%d" % (x.numerator, x.denominator)


def qshow(x):
    x = Q(x)
    return qs(x)


def is_zero_blocks(blocks):
    return all(v == 0 for B in blocks for row in B for v in row)


# ---------------------------------------------------------------------------
# Dense rational matrices
# ---------------------------------------------------------------------------

def zeros(n):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]


def eye(n):
    M = zeros(n)
    for i in range(n):
        M[i][i] = Fraction(1)
    return M


def E(n, i, j, val=1):
    """Symmetric matrix with val in positions (i,j) and (j,i)."""
    M = zeros(n)
    v = Q(val)
    M[i][j] = v
    if i != j:
        M[j][i] = v
    return M


def copy_mat(A):
    return [[Q(v) for v in row] for row in A]


def is_symmetric(A):
    n = len(A)
    if any(len(row) != n for row in A):
        return False
    for i in range(n):
        for j in range(i + 1, n):
            if Q(A[i][j]) != Q(A[j][i]):
                return False
    return True


def mat_add_into(A, B, coef):
    coef = Q(coef)
    if coef == 0:
        return
    n = len(A)
    for i in range(n):
        Ai = A[i]
        Bi = B[i]
        for j in range(n):
            Ai[j] += coef * Bi[j]


def mat_equal(A, B):
    if len(A) != len(B):
        return False
    for ra, rb in zip(A, B):
        if len(ra) != len(rb):
            return False
        for a, b in zip(ra, rb):
            if Q(a) != Q(b):
                return False
    return True


def ser_mat(A):
    return [[qs(v) for v in row] for row in A]


def deser_mat(rows):
    return [[Q(v) for v in row] for row in rows]


# ---------------------------------------------------------------------------
# Exact PSD test / LDL^T factor certificate
# ---------------------------------------------------------------------------

def ldl_psd_exact(S, verify_factor=True):
    """Exact rational LDL^T PSD decision for a symmetric rational matrix.

    Algorithm (complete, no tolerance): diagonal 1x1 pivoting.

      for k = 0..n-1:
        d_k = current Schur-complement diagonal
        if d_k < 0:                 NOT PSD (negative pivot)
        if d_k == 0:
            if row/col k has any nonzero entry:  NOT PSD
                (the 2x2 principal minor [[0,a],[a,b]] would be -a^2 < 0)
            else: keep d_k=0, no elimination needed
        if d_k > 0:
            L[i,k] = A[i,k]/d_k for i>k, Schur update A[i,j]-=A[i,k]*A[k,j]/d_k

    Returns a factor certificate L D L^T = S with D diagonal and all d_k >= 0
    when PSD; otherwise a concrete obstruction (negative pivot or a nonzero
    off-diagonal in a zero-diagonal row after elimination).
    """
    n = len(S)
    if any(len(row) != n for row in S):
        return {"ok": False, "reason": "not square"}
    if not is_symmetric(S):
        return {"ok": False, "reason": "not symmetric"}
    A = copy_mat(S)
    L = eye(n)
    D = []
    for k in range(n):
        piv = A[k][k]
        if piv < 0:
            return {
                "ok": False, "reason": "negative pivot",
                "negative_pivot_index": k,
                "pivots": [qs(d) for d in D] + [qs(piv)],
            }
        if piv == 0:
            bad_j = None
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    bad_j = j
                    break
            if bad_j is not None:
                return {
                    "ok": False,
                    "reason": "zero diagonal with nonzero off-diagonal "
                              "(non-PSD 2x2 principal minor)",
                    "zero_pivot_index": k,
                    "nonzero_offdiag_column": bad_j,
                    "offdiag_value": qs(A[k][bad_j]),
                    "pivots": [qs(d) for d in D] + [qs(piv)],
                }
            D.append(Fraction(0))
            continue
        D.append(piv)
        for i in range(k + 1, n):
            L[i][k] = A[i][k] / piv
        for i in range(k + 1, n):
            lik = L[i][k]
            if lik == 0:
                continue
            for j in range(k + 1, n):
                A[i][j] -= lik * A[k][j]
        for i in range(k + 1, n):
            A[i][k] = Fraction(0)
            A[k][i] = Fraction(0)
    if verify_factor:
        recon = zeros(n)
        for i in range(n):
            for j in range(n):
                total = Fraction(0)
                for k in range(n):
                    total += L[i][k] * D[k] * L[j][k]
                recon[i][j] = total
        if not mat_equal(recon, S):
            return {"ok": False, "reason": "internal factor reconstruction mismatch"}
    rank = sum(1 for d in D if d > 0)
    return {
        "ok": True,
        "reason": "all LDL^T pivots non-negative and zero-pivot rows vanished",
        "pivots": [qs(d) for d in D],
        "pivots_q": D,
        "rank": rank,
        "nullity": n - rank,
        "L": L,
        "D": D,
    }


# ---------------------------------------------------------------------------
# SDP certificate specification
# ---------------------------------------------------------------------------
# A specification is:
#   spec = {
#     "name": str,
#     "block_names": [str, ...],
#     "C": [matrix_k, ...],                # objective matrix / blocks (max <C,X>)
#     "constraints": [
#        {"name": str, "kind": "eq"|"ineq", "blocks": [matrix_k, ...], "rhs": Q}
#     ]
#   }
# Primal:  max <C,X>  s.t.  <A_i,X> = b_i (eq), <B_j,X> <= c_j (ineq),
#          X_k PSD for each block k.
# Dual certificate (y free on eq, z >= 0 on ineq):
#   S_k = sum_i y_i A_i[k] + sum_j z_j B_j[k] - C[k]  PSD for every k
#   beta = sum_i y_i b_i + sum_j z_j c_j
# Weak duality: <C,X> <= beta.  Hence
#   * threshold given: beta < threshold certifies max <C,X> < threshold;
#   * C == 0, beta < 0 certifies primal infeasibility (Farkas).
# ---------------------------------------------------------------------------

def make_constraint(name, kind, blocks, rhs):
    if kind not in ("eq", "ineq"):
        raise ValueError("kind must be 'eq' or 'ineq'")
    blocks = [copy_mat(B) for B in blocks]
    for B in blocks:
        if not is_symmetric(B):
            raise ValueError("constraint block not symmetric: %s" % name)
    return {"name": name, "kind": kind, "blocks": blocks, "rhs": Q(rhs)}


def make_spec(name, block_names, C, constraints):
    if len(block_names) != len(C):
        raise ValueError("block_names/C length mismatch")
    sizes = [len(B) for B in C]
    for k, B in enumerate(C):
        if not is_symmetric(B):
            raise ValueError("C block not symmetric")
    for c in constraints:
        if len(c["blocks"]) != len(sizes):
            raise ValueError("constraint %s has wrong number of blocks" % c["name"])
        for k, B in enumerate(c["blocks"]):
            if len(B) != sizes[k] or not is_symmetric(B):
                raise ValueError("constraint %s block %d has wrong shape" % (c["name"], k))
    names = [c["name"] for c in constraints]
    if len(set(names)) != len(names):
        raise ValueError("duplicate constraint names")
    return {
        "name": name,
        "block_names": list(block_names),
        "block_sizes": sizes,
        "C": [copy_mat(B) for B in C],
        "constraints": [
            {"name": c["name"], "kind": c["kind"],
             "blocks": [copy_mat(B) for B in c["blocks"]], "rhs": Q(c["rhs"])}
            for c in constraints
        ],
    }


def spec_sha256(spec):
    return sha256_obj(canonical_spec(spec))


def canonical_spec(spec):
    cons = sorted(spec["constraints"], key=lambda c: c["name"])
    return {
        "name": spec["name"],
        "block_names": list(spec["block_names"]),
        "block_sizes": list(spec["block_sizes"]),
        "C": [ser_mat(B) for B in spec["C"]],
        "constraints": [
            {"name": c["name"], "kind": c["kind"],
             "blocks": [ser_mat(B) for B in c["blocks"]], "rhs": qs(c["rhs"])}
            for c in cons
        ],
    }


def deserialize_spec(obj):
    C = [deser_mat(B) for B in obj["C"]]
    cons = []
    for c in obj["constraints"]:
        cons.append({
            "name": c["name"], "kind": c["kind"],
            "blocks": [deser_mat(B) for B in c["blocks"]],
            "rhs": Q(c["rhs"]),
        })
    return {
        "name": obj["name"],
        "block_names": list(obj["block_names"]),
        "block_sizes": list(obj["block_sizes"]),
        "C": C,
        "constraints": cons,
    }


def eq_names(spec):
    return [c["name"] for c in spec["constraints"] if c["kind"] == "eq"]


def ineq_names(spec):
    return [c["name"] for c in spec["constraints"] if c["kind"] == "ineq"]


def build_slack(spec, y, z):
    """Exact S_k = sum_i y_i A_i[k] + sum_j z_j B_j[k] - C[k]."""
    y = {k: Q(v) for k, v in y.items()}
    z = {k: Q(v) for k, v in z.items()}
    if set(y) != set(eq_names(spec)):
        raise ValueError("y keys do not match equality constraint names")
    if set(z) != set(ineq_names(spec)):
        raise ValueError("z keys do not match inequality constraint names")
    S = [[[-Q(v) for v in row] for row in B] for B in spec["C"]]
    for c in spec["constraints"]:
        mult = y[c["name"]] if c["kind"] == "eq" else z[c["name"]]
        if mult == 0:
            continue
        for k, B in enumerate(c["blocks"]):
            mat_add_into(S[k], B, mult)
    return S


def build_slack_interval(spec, y_iv, z_iv):
    """Interval version of build_slack.  y_iv,z_iv map names -> Ival."""
    n_blocks = len(spec["C"])
    S = []
    for B in spec["C"]:
        n = len(B)
        S.append([[Ival(-Q(B[i][j])) for j in range(n)] for i in range(n)])
    for c in spec["constraints"]:
        mult = y_iv[c["name"]] if c["kind"] == "eq" else z_iv[c["name"]]
        for k, B in enumerate(c["blocks"]):
            n = len(B)
            for i in range(n):
                for j in range(n):
                    if B[i][j] != 0:
                        S[k][i][j] = S[k][i][j] + mult * Ival(Q(B[i][j]))
    return S


def certify_spec(spec, y, z, threshold=None, include_factors=False,
                 include_slack=False):
    """Exact rational check of a Farkas or dual-bound certificate."""
    y = {k: Q(v) for k, v in y.items()}
    z = {k: Q(v) for k, v in z.items()}
    problems = []
    if set(y) != set(eq_names(spec)):
        problems.append("y keys do not match equality constraints")
    if set(z) != set(ineq_names(spec)):
        problems.append("z keys do not match inequality constraints")
    z_nonneg = all(v >= 0 for v in z.values())
    if not z_nonneg:
        problems.append("some inequality multiplier z_j is negative")

    if problems:
        return {"ok": False, "problems": problems}

    S = build_slack(spec, y, z)
    blocks_out = []
    all_psd = True
    for k, Sk in enumerate(S):
        res = ldl_psd_exact(Sk)
        entry = {
            "block": spec["block_names"][k],
            "shape": [len(Sk), len(Sk)],
            "psd": bool(res["ok"]),
            "reason": res["reason"],
        }
        if res["ok"]:
            entry["rank"] = res["rank"]
            entry["nullity"] = res["nullity"]
            entry["pivots"] = res["pivots"]
            if include_factors:
                entry["L"] = ser_mat(res["L"])
                entry["D"] = [qs(d) for d in res["D"]]
        else:
            entry["failure"] = {kk: vv for kk, vv in res.items() if kk != "pivots"}
            if "pivots" in res:
                entry["pivots_until_failure"] = res["pivots"]
        if not res["ok"]:
            all_psd = False
        blocks_out.append(entry)

    beta = Fraction(0)
    for c in spec["constraints"]:
        mult = y[c["name"]] if c["kind"] == "eq" else z[c["name"]]
        beta += mult * c["rhs"]

    C_zero = all(all(v == 0 for row in B for v in row) for B in spec["C"])
    semantics = "dual_upper_bound" if threshold is not None else "farkas_infeasibility"
    if threshold is not None:
        threshold = Q(threshold)
        gap = threshold - beta
        objective_ok = beta < threshold
        margin = gap
        margin_name = "threshold_minus_beta"
    else:
        if not C_zero:
            problems.append("threshold is None but objective C is nonzero")
            return {"ok": False, "problems": problems}
        objective_ok = beta < 0
        margin = -beta
        margin_name = "farkas_margin_minus_beta"

    ok = bool(all_psd and z_nonneg and objective_ok and not problems)
    report = {
        "ok": ok,
        "semantics": semantics,
        "spec_name": spec["name"],
        "spec_sha256": spec_sha256(spec),
        "blocks": blocks_out,
        "y": {k: qs(v) for k, v in sorted(y.items())},
        "z": {k: qs(v) for k, v in sorted(z.items())},
        "z_nonnegative": z_nonneg,
        "beta": qs(beta),
        "objective_ok": bool(objective_ok),
        "margin_name": margin_name,
        "margin": qs(margin),
    }
    if threshold is not None:
        report["threshold"] = qs(threshold)
        report["gap"] = qs(gap)
    if include_slack:
        report["S"] = [ser_mat(Sk) for Sk in S]
    return report


# ---------------------------------------------------------------------------
# Interval arithmetic with exact rational endpoints
# ---------------------------------------------------------------------------

class Ival:
    """Closed interval [lo, hi] with exact Fraction endpoints.

    Since endpoint arithmetic is exact, every interval operation returns a
    rigorous enclosure; there is no floating-point rounding.  Overestimation
    comes only from dependency / input uncertainty.
    """
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = Q(lo)
        hi = lo if hi is None else Q(hi)
        if lo > hi:
            raise ValueError("empty interval")
        self.lo = lo
        self.hi = hi

    @classmethod
    def center(cls, c, r):
        c = Q(c)
        r = Q(r)
        if r < 0:
            raise ValueError("negative radius")
        return cls(c - r, c + r)

    def __add__(self, other):
        if not isinstance(other, Ival):
            other = Ival(other)
        return Ival(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Ival(-self.hi, -self.lo)

    def __sub__(self, other):
        if not isinstance(other, Ival):
            other = Ival(other)
        return Ival(self.lo - other.hi, self.hi - other.lo)

    def __rsub__(self, other):
        return Ival(other) - self

    def __mul__(self, other):
        if not isinstance(other, Ival):
            other = Ival(other)
        products = [
            self.lo * other.lo, self.lo * other.hi,
            self.hi * other.lo, self.hi * other.hi,
        ]
        return Ival(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Ival):
            other = Ival(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("interval division by interval containing zero")
        rec = Ival(Fraction(1) / other.hi, Fraction(1) / other.lo)
        return self * rec

    def __repr__(self):
        return "Ival(%s,%s)" % (qs(self.lo), qs(self.hi))


def interval_ldl_pd(Siv):
    """Sufficient rigorous certificate that every symmetric matrix in the
    interval box Siv is positive definite.  If it succeeds, all pivots have
    strictly positive lower endpoints, so every selection of entries in the box
    has a positive diagonal LDL^T with positive pivots and is PD.
    """
    n = len(Siv)
    A = [[Siv[i][j] for j in range(n)] for i in range(n)]
    piv_lo = []
    for k in range(n):
        piv = A[k][k]
        if not (piv.lo > 0):
            return {
                "ok": False,
                "reason": "pivot interval not strictly positive",
                "pivot_index": k,
                "pivot_interval": [qs(piv.lo), qs(piv.hi)],
                "pivots_lo": [qs(x) for x in piv_lo],
            }
        piv_lo.append(piv.lo)
        Lcol = {}
        for i in range(k + 1, n):
            try:
                Lcol[i] = A[i][k] / piv
            except ZeroDivisionError:
                return {"ok": False, "reason": "division by interval containing 0"}
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                if i in Lcol:
                    A[i][j] = A[i][j] - Lcol[i] * A[k][j]
    return {"ok": True, "pivots_lo": [qs(x) for x in piv_lo]}


def interval_certify_spec(spec, y_iv, z_iv, threshold=None):
    """Interval Farkas / dual-bound check.  y_iv,z_iv map names -> Ival."""
    if set(y_iv) != set(eq_names(spec)) or set(z_iv) != set(ineq_names(spec)):
        return {"ok": False, "reason": "name mismatch"}
    z_nonneg = all(z_iv[k].lo >= 0 for k in z_iv)
    if not z_nonneg:
        return {"ok": False, "reason": "z interval not nonnegative"}
    Siv = build_slack_interval(spec, y_iv, z_iv)
    block_results = []
    all_pd = True
    for k, Sk in enumerate(Siv):
        res = interval_ldl_pd(Sk)
        block_results.append({"block": spec["block_names"][k], **res})
        if not res["ok"]:
            all_pd = False
    beta = Ival(Fraction(0))
    for c in spec["constraints"]:
        mult = y_iv[c["name"]] if c["kind"] == "eq" else z_iv[c["name"]]
        beta = beta + mult * Ival(c["rhs"])
    if threshold is not None:
        thr = Ival(Q(threshold))
        objective_ok = beta.hi < thr.lo
        margin = Ival(thr.lo - beta.hi)
    else:
        objective_ok = beta.hi < 0
        margin = Ival(-beta.hi)
    return {
        "ok": bool(all_pd and z_nonneg and objective_ok),
        "all_blocks_interval_PD": bool(all_pd),
        "z_interval_nonnegative": bool(z_nonneg),
        "objective_upper_bound_ok": bool(objective_ok),
        "beta_interval": [qs(beta.lo), qs(beta.hi)],
        "margin_lower": qs(margin.lo),
        "blocks": block_results,
    }


# ---------------------------------------------------------------------------
# Canonical hashing helpers
# ---------------------------------------------------------------------------

def canonical_json(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True)


def sha256_obj(obj):
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Toy SDP specifications
# ---------------------------------------------------------------------------

def toy_full_spec():
    """3x3 correlation toy:
         vars M symmetric 3x3, M PSD
         M00=M11=M22=1, M01=M02=3/5
         feasibility test additionally has M12 <= -29/100.
       PSD spectrum at M12=p is {1+p, 1-p, 1 - 2*(3/5)^2/(1+p)?};
       equivalently 1+p >= (6/5)^2 / 2 = 18/25, so p >= -7/25.
       Hence M12 <= -29/100 < -7/25 is infeasible.
    """
    n = 3
    cons = [
        make_constraint("M00", "eq", [E(n, 0, 0)], 1),
        make_constraint("M01", "eq", [E(n, 0, 1, Fraction(1, 2))], Fraction(3, 5)),
        make_constraint("M02", "eq", [E(n, 0, 2, Fraction(1, 2))], Fraction(3, 5)),
        make_constraint("M11", "eq", [E(n, 1, 1)], 1),
        make_constraint("M22", "eq", [E(n, 2, 2)], 1),
        make_constraint("M12_le", "ineq", [E(n, 1, 2, Fraction(1, 2))],
                        Fraction(-29, 100)),
    ]
    return make_spec("toy_full_3x3_M12_le_minus29_100", ["M"],
                     [zeros(n)], cons)


def toy_full_max_spec():
    """Same without the M12 inequality; objective maximize M12 (max = 1)."""
    n = 3
    cons = [
        make_constraint("M00", "eq", [E(n, 0, 0)], 1),
        make_constraint("M01", "eq", [E(n, 0, 1, Fraction(1, 2))], Fraction(3, 5)),
        make_constraint("M02", "eq", [E(n, 0, 2, Fraction(1, 2))], Fraction(3, 5)),
        make_constraint("M11", "eq", [E(n, 1, 1)], 1),
        make_constraint("M22", "eq", [E(n, 2, 2)], 1),
    ]
    return make_spec("toy_full_3x3_max_M12", ["M"],
                     [E(n, 1, 2, Fraction(1, 2))], cons)


def toy_full_threshold_spec(tau):
    """Feasibility of the max-p toy with M12 >= tau; i.e. -M12 <= -tau."""
    n = 3
    cons = [
        make_constraint("M00", "eq", [E(n, 0, 0)], 1),
        make_constraint("M01", "eq", [E(n, 0, 1, Fraction(1, 2))], Fraction(3, 5)),
        make_constraint("M02", "eq", [E(n, 0, 2, Fraction(1, 2))], Fraction(3, 5)),
        make_constraint("M11", "eq", [E(n, 1, 1)], 1),
        make_constraint("M22", "eq", [E(n, 2, 2)], 1),
        make_constraint("neg_M12_le", "ineq",
                        [E(n, 1, 2, Fraction(-1, 2))], -Q(tau)),
    ]
    return make_spec("toy_full_3x3_M12_ge_%s" % qs(tau).replace("/", "_"),
                     ["M"], [zeros(n)], cons)


def toy_reduced_spec():
    """Rational symmetry reduction of toy_full_spec under swap of indices 1,2.

    For invariant M = [[u, b, b], [b, c, d], [b, d, c]], define
      R = B^T M B = [[u, v], [v, w]],  B = [[1,0],[0,1],[0,1]],
      so v = 2b = M01+M02, w = 2c+2d = M11+M22+2M12,
      and the antisymmetric block a = c - d = (M11+M22)/2 - M12.
    Blocks: R (2x2) PSD, a (1x1) PSD (a >= 0).
    Constraints:
      u = 1, v = 6/5, w + 2a = 4, w - 2a <= -29/25.
    The last inequality is 4*M12 <= -29/25, i.e. M12 <= -29/100.
    """
    cons = [
        make_constraint("u", "eq",
                        [E(2, 0, 0), [[Fraction(0)]]], 1),
        make_constraint("v", "eq",
                        [E(2, 0, 1, Fraction(1, 2)), [[Fraction(0)]]],
                        Fraction(6, 5)),
        make_constraint("w_plus_2a", "eq",
                        [E(2, 1, 1), [[Fraction(2)]]], 4),
        make_constraint("w_minus_2a_le", "ineq",
                        [E(2, 1, 1), [[Fraction(-2)]]], Fraction(-29, 25)),
    ]
    return make_spec("toy_reduced_R2_plus_a1_M12_le_minus29_100",
                     ["R", "a"], [zeros(2), [[Fraction(0)]]], cons)


# Exact rational certificates for the toys (found/verified by hand; see NOTE.md).

def full_face_certificate():
    return (
        {"M00": Fraction(36, 25), "M01": Fraction(-12, 5),
         "M02": Fraction(-12, 5), "M11": Fraction(1),
         "M22": Fraction(1)},
        {"M12_le": Fraction(2)},
    )


def reduced_certificate():
    return (
        {"u": Fraction(36, 25), "v": Fraction(-12, 5),
         "w_plus_2a": Fraction(1, 2)},
        {"w_minus_2a_le": Fraction(1, 2)},
    )


# ---------------------------------------------------------------------------
# Symmetry reduction and reconstruction maps (exact rational)
# ---------------------------------------------------------------------------

def lift_primal_reduced(u, v, w, a):
    """(u,v,w,a) -> full invariant symmetric M.

    M = C_sym R C_sym^T + (a/2) g g^T, with
      C_sym = [[1,0],[0,1/2],[0,1/2]], R = [[u,v],[v,w]], g = (0,1,-1)^T.
    """
    u, v, w, a = Q(u), Q(v), Q(w), Q(a)
    M = zeros(3)
    M[0][0] = u
    M[0][1] = M[1][0] = v / 2
    M[0][2] = M[2][0] = v / 2
    M[1][1] = M[2][2] = w / 4 + a / 2
    M[1][2] = M[2][1] = w / 4 - a / 2
    return M


def project_primal_full(M):
    """Full symmetric M -> reduced coordinates (u,v,w,a) (linear map)."""
    return (
        Q(M[0][0]),
        Q(M[0][1]) + Q(M[0][2]),
        Q(M[1][1]) + Q(M[2][2]) + 2 * Q(M[1][2]),
        (Q(M[1][1]) + Q(M[2][2])) / 2 - Q(M[1][2]),
    )


def lift_dual_reduced(y_red, z_red):
    """Exact map from reduced dual multipliers to full dual multipliers.

    Derived from:
      S_full = B S_R B^T + (S_a/2) g g^T,
      S_R = [[y_u, y_v/2], [y_v/2, y_w+z]],
      S_a = 2*y_w - 2*z.
    It gives:
      y_full = (y_u, y_v, y_v, 2*y_w, 2*y_w), z_full = 4*z,
    and beta_full == beta_reduced identically.
    """
    yu = Q(y_red["u"])
    yv = Q(y_red["v"])
    yw = Q(y_red["w_plus_2a"])
    zr = Q(z_red["w_minus_2a_le"])
    y_full = {"M00": yu, "M01": yv, "M02": yv,
              "M11": 2 * yw, "M22": 2 * yw}
    z_full = {"M12_le": 4 * zr}
    return y_full, z_full


def reconstruction_metadata():
    """Canonical rational maps and their hashes."""
    # Primal lift as a linear map from (u,v,w,a) to the 6 upper-triangle entries
    # [M00, M01, M02, M11, M12, M22].
    entries = ["M00", "M01", "M02", "M11", "M12", "M22"]
    variables = ["u", "v", "w", "a"]
    # M00=u; M01=M02=v/2; M11=M22=w/4+a/2; M12=w/4-a/2.
    coeff = {
        "M00": {"u": "1", "v": "0", "w": "0", "a": "0"},
        "M01": {"u": "0", "v": "1/2", "w": "0", "a": "0"},
        "M02": {"u": "0", "v": "1/2", "w": "0", "a": "0"},
        "M11": {"u": "0", "v": "0", "w": "1/4", "a": "1/2"},
        "M12": {"u": "0", "v": "0", "w": "1/4", "a": "-1/2"},
        "M22": {"u": "0", "v": "0", "w": "1/4", "a": "1/2"},
    }
    dual_map = {
        "y_full": {
            "M00": "y_u", "M01": "y_v", "M02": "y_v",
            "M11": "2*y_w", "M22": "2*y_w",
        },
        "z_full": {"M12_le": "4*z"},
        "beta_identity": "beta_full = y_u + (6/5) y_v + 4 y_w - (29/25) z = beta_reduced",
        "slack_identity": "S_full = B S_R B^T + (S_a/2) g g^T, "
                          "S_R=[[y_u,y_v/2],[y_v/2,y_w+z]], S_a=2 y_w-2 z",
    }
    return {
        "primal_coordinates": variables,
        "primal_full_entries": entries,
        "primal_lift_coefficients": coeff,
        "primal_lift_sha256": sha256_obj(coeff),
        "dual_lift": dual_map,
        "dual_lift_sha256": sha256_obj(dual_map),
    }


def check_toy_symmetry_maps():
    """Exact checks of reduction/relift and dual lift identities."""
    checks = {}
    # 1. project(lift(u,v,w,a)) = (u,v,w,a) for generic rational probes
    probes = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
              (Fraction(7, 3), Fraction(-5, 4), Fraction(11, 6), Fraction(2, 9))]
    checks["primal_project_roundtrip"] = all(
        tuple(Q(t) for t in project_primal_full(lift_primal_reduced(*p))) ==
        tuple(Q(t) for t in p) for p in probes)
    # 2. lift is injective, M invariant under swap 1<->2, and PSD iff R,a PSD
    M = lift_primal_reduced(2, Fraction(3, 7), Fraction(5, 11), Fraction(13, 17))
    checks["M_invariant_swap12"] = (
        M[1][1] == M[2][2] and M[0][1] == M[0][2] and M[1][2] == M[2][1])
    # On the basis of the blocked quadratic form Q = [e0, (0,1/2,1/2), (0,1,-1)]
    # one has M = Q blockdiag(R, a/2) Q^T, so M PSD <=> R PSD and a>=0.
    # Check that identity on the generic probe:
    Qmat = [[Fraction(1), Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(1, 2), Fraction(1)],
            [Fraction(0), Fraction(1, 2), Fraction(-1)]]
    u, v, w, a = (Fraction(2), Fraction(3, 7), Fraction(5, 11), Fraction(13, 17))
    R = [[u, v], [v, w]]
    Bdiag = [[R[0][0], R[0][1], Fraction(0)],
             [R[1][0], R[1][1], Fraction(0)],
             [Fraction(0), Fraction(0), a / 2]]
    recon = zeros(3)
    for i in range(3):
        for j in range(3):
            recon[i][j] = sum(Qmat[i][p] * Bdiag[p][q] * Qmat[j][q]
                              for p in range(3) for q in range(3))
    checks["block_diag_congruence_identity"] = mat_equal(M, recon)
    # 3. constraints equivalence on probes
    full_spec = toy_full_spec()
    red_spec = toy_reduced_spec()
    def full_lhs(M):
        out = {}
        for c in full_spec["constraints"]:
            val = sum(Q(c["blocks"][0][i][j]) * M[i][j]
                      for i in range(3) for j in range(3))
            out[c["name"]] = val
        return out
    def red_lhs(R, aval):
        out = {}
        for c in red_spec["constraints"]:
            val = sum(Q(c["blocks"][0][i][j]) * R[i][j]
                      for i in range(2) for j in range(2))
            val += Q(c["blocks"][1][0][0]) * aval
            out[c["name"]] = val
        return out
    ok = True
    for p in probes:
        u, v, w, a = p
        M = lift_primal_reduced(*p)
        R = [[u, v], [v, w]]
        fl = full_lhs(M)
        rl = red_lhs(R, a)
        # full equalities: M00=u; M01=M02=v/2; M11=M22=w/4+a/2;
        # reduced: u, v, w+2a, w-2a; relation:
        # M00 = rl['u']; M01+M02 = rl['v']; M11=M22=1? use scaled identities:
        # 4*M11 = rl['w_plus_2a']; 4*M12 = rl['w_minus_2a_le'].
        cond = (fl["M00"] == rl["u"] and
                fl["M01"] + fl["M02"] == rl["v"] and
                4 * fl["M11"] == rl["w_plus_2a"] and
                4 * M[1][2] == rl["w_minus_2a_le"] and
                fl["M22"] == fl["M11"])
        ok = ok and cond
    checks["constraint_functional_equivalence"] = ok
    # 4. dual lift identity (generic rational reduced multipliers)
    ydict = {"u": Fraction(7, 3), "v": Fraction(-5, 4),
             "w_plus_2a": Fraction(11, 6)}
    zdict = {"w_minus_2a_le": Fraction(2, 9)}
    yf, zf = lift_dual_reduced(ydict, zdict)
    Sf_full = build_slack(full_spec, yf, zf)[0]
    Sred = build_slack(red_spec, ydict, zdict)
    SR, Sa = Sred[0], Sred[1][0][0]
    # B S_R B^T + (S_a/2) g g^T, B=[[1,0],[0,1],[0,1]]
    B = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)],
         [Fraction(0), Fraction(1)]]
    liftS = zeros(3)
    for i in range(3):
        for j in range(3):
            liftS[i][j] = sum(B[i][p] * SR[p][q] * B[j][q]
                              for p in range(2) for q in range(2))
    g = [Fraction(0), Fraction(1), Fraction(-1)]
    for i in range(3):
        for j in range(3):
            liftS[i][j] += (Sa / 2) * g[i] * g[j]
    checks["dual_lift_slack_identity"] = mat_equal(Sf_full, liftS)
    # beta identity for generic multipliers
    beta_full = sum(yf[c["name"]] * c["rhs"] for c in full_spec["constraints"] if c["kind"] == "eq")
    beta_full += sum(zf[c["name"]] * c["rhs"] for c in full_spec["constraints"] if c["kind"] == "ineq")
    beta_red = sum(ydict[c["name"]] * c["rhs"] for c in red_spec["constraints"] if c["kind"] == "eq")
    beta_red += sum(zdict[c["name"]] * c["rhs"] for c in red_spec["constraints"] if c["kind"] == "ineq")
    checks["dual_lift_beta_identity"] = (beta_full == beta_red)
    checks["dual_lift_beta_value"] = qs(beta_full)
    return checks


# ---------------------------------------------------------------------------
# CLARABEL toy solves
# ---------------------------------------------------------------------------

def _clarabel_solve_raw(problem):
    """Solve a CVXPY problem with CLARABEL; return status/extra info."""
    status = problem.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-12, tol_gap_rel=1e-12,
        tol_feas=1e-12, max_iter=500,
    )
    extra = {}
    try:
        stats = problem.solver_stats
        extra["solver_name"] = stats.solver_name
        extra["solve_time"] = stats.solve_time
        extra["num_iters"] = stats.num_iters
    except Exception:
        pass
    return status, extra


def solve_toy_primal_max():
    """CLARABEL solve of max M12 over the 3x3 correlation toy."""
    import cvxpy as cp
    M = cp.Variable((3, 3), symmetric=True)
    cons = [M[0, 0] == 1, M[0, 1] == 3 / 5, M[0, 2] == 3 / 5,
            M[1, 1] == 1, M[2, 2] == 1, M >> 0]
    prob = cp.Problem(cp.Maximize(M[1, 2]), cons)
    status, extra = _clarabel_solve_raw(prob)
    names = ["M00", "M01", "M02", "M11", "M22"]
    y = {names[i]: float(cons[i].dual_value) for i in range(5)}
    psd_dual = None
    if cons[5].dual_value is not None:
        psd_dual = [[float(v) for v in row]
                    for row in __import__("numpy").asarray(cons[5].dual_value)]
    return {
        "status": str(status),
        "optimal_value": float(prob.value),
        "M": [[float(v) for v in row]
              for row in __import__("numpy").asarray(M.value)],
        "y": y,
        "z": {},
        "cvxpy_psd_dual": psd_dual,
        "solver_info": extra,
    }


def _farkas_expr(cp):
    """CVXPY affine expressions (y00..y22,z,S,beta) for toy_full_spec."""
    import numpy as np
    E00 = np.zeros((3, 3)); E00[0, 0] = 1
    E11 = np.zeros((3, 3)); E11[1, 1] = 1
    E22 = np.zeros((3, 3)); E22[2, 2] = 1
    E01s = np.zeros((3, 3)); E01s[0, 1] = E01s[1, 0] = 0.5
    E02s = np.zeros((3, 3)); E02s[0, 2] = E02s[2, 0] = 0.5
    E12s = np.zeros((3, 3)); E12s[1, 2] = E12s[2, 1] = 0.5
    y00, y01, y02, y11, y22 = cp.Variable(5)
    z = cp.Variable()
    S = y00 * E00 + y01 * E01s + y02 * E02s + y11 * E11 + y22 * E22 + z * E12s
    beta = y00 + (3 / 5) * y01 + (3 / 5) * y02 + y11 + y22 + (-29 / 100) * z
    vars_dict = {"y00": y00, "y01": y01, "y02": y02,
                 "y11": y11, "y22": y22, "z": z}
    return vars_dict, S, beta


def solve_toy_farkas_normalized():
    """CLARABEL solve of min beta s.t. S(y,z) PSD, trace(S)+z=1, z>=0.

    This is the normalized Farkas SDP: its optimum is negative iff toy_full is
    infeasible.  The optimum lies on the boundary (S singular).
    """
    import cvxpy as cp
    v, S, beta = _farkas_expr(cp)
    prob = cp.Problem(cp.Minimize(beta),
                      [S >> 0, cp.trace(S) + v["z"] == 1, v["z"] >= 0])
    status, extra = _clarabel_solve_raw(prob)
    vals = {k: float(var.value) for k, var in v.items()}
    return {
        "status": str(status),
        "beta": float(prob.value),
        "vals": vals,
        "S": [[float(x) for x in row]
              for row in __import__("numpy").asarray(S.value)],
        "solver_info": extra,
    }


def solve_toy_farkas_strictified(eps_obj="1/1000"):
    """CLARABEL solve of max mu subject to S(y,z) - mu I PSD, trace(S)+z=1,
    z>=0, beta <= -eps_obj.  If mu>0, every dual point is an interior
    (strictly feasible) rationalization target."""
    import cvxpy as cp
    import numpy as np
    v, S, beta = _farkas_expr(cp)
    mu = cp.Variable()
    eps = float(Fraction(eps_obj))
    prob = cp.Problem(cp.Maximize(mu),
                      [S - mu * np.eye(3) >> 0,
                       cp.trace(S) + v["z"] == 1,
                       v["z"] >= 0, beta <= -eps])
    status, extra = _clarabel_solve_raw(prob)
    vals = {k: float(var.value) for k, var in v.items()}
    return {
        "status": str(status),
        "mu": float(mu.value),
        "beta": float(beta.value),
        "vals": vals,
        "S": [[float(x) for x in row]
              for row in __import__("numpy").asarray(S.value)],
        "solver_info": extra,
    }


# ---------------------------------------------------------------------------
# Rationalization helpers
# ---------------------------------------------------------------------------

def round_float_to_denominator(vals, D):
    """Round each float to nearest multiple of 1/D, exactly.

    The float is converted to its exact binary rational first, then multiplied
    by D and rounded (Fraction.__round__); no floating-point arithmetic is
    used in the rounding decision.
    """
    D = int(D)
    out = {}
    for k, v in vals.items():
        x = Fraction(float(v))
        out[k] = Fraction(round(x * D), D)
    return out


def limit_denominator_map(vals, qmax):
    return {k: Fraction(float(v)).limit_denominator(int(qmax))
            for k, v in vals.items()}


def split_yz(vals):
    """Turn flat dict with keys y00..,z into (y,z) name dicts."""
    y = {k: v for k, v in vals.items() if k != "z"}
    y = {"M" + k[1:]: v for k, v in y.items()}
    z = {"M12_le": vals["z"]} if "z" in vals else {}
    return y, z


def rationalization_chain(spec, vals, threshold=None, denoms=(10, 100, 1000,
                          10000, 100000, 1000000, 10000000, 100000000)):
    """Try fixed absolute denominators D and record exact pass/fail at each."""
    rows = []
    for D in denoms:
        q = round_float_to_denominator(vals, D)
        y, z = split_yz(q)
        rep = certify_spec(spec, y, z, threshold=threshold)
        rows.append({
            "method": "fixed_denominator", "D": int(D),
            "ok": bool(rep["ok"]),
            "beta": rep.get("beta"),
            "blocks": [
                {"block": b.get("block"), "psd": b["psd"], "reason": b["reason"],
                 "pivots": b.get("pivots")}
                for b in rep.get("blocks", [])
            ],
            "y": rep.get("y"), "z": rep.get("z"),
        })
    return rows


# ---------------------------------------------------------------------------
# Certificate-file construction and verification
# ---------------------------------------------------------------------------

def build_certificate_object(cert_id, spec, y, z, threshold=None,
                             provenance=None, reconstruction=None,
                             include_slack=True, include_factors=False):
    rep = certify_spec(spec, y, z, threshold=threshold,
                       include_factors=include_factors,
                       include_slack=include_slack)
    obj = {
        "certificate_kind": "rational_farkas_proto_v1",
        "claim_id": cert_id,
        "semantics": rep["semantics"],
        "convention": {
            "primal": "max <C,X> s.t. eq <A_i,X>=b_i, ineq <B_j,X><=c_j, X blocks PSD",
            "dual_slack": "S_k = sum_i y_i A_i[k] + sum_j z_j B_j[k] - C[k] PSD",
            "beta": "sum_i y_i b_i + sum_j z_j c_j",
            "farkas": "C=0 and beta<0: 0 <= <S,X> <= beta < 0 is a contradiction",
            "dual_bound": "beta < threshold gives max <C,X> <= beta < threshold",
        },
        "spec": canonical_spec(spec),
        "spec_sha256": spec_sha256(spec),
        "certificate": {
            "y": {k: qs(v) for k, v in sorted((kk, Q(vv)) for kk, vv in y.items())},
            "z": {k: qs(v) for k, v in sorted((kk, Q(vv)) for kk, vv in z.items())},
        },
        "exact_result": rep,
    }
    if threshold is not None:
        obj["threshold"] = qs(threshold)
    if provenance is not None:
        obj["provenance"] = provenance
    if reconstruction is not None:
        obj["reconstruction"] = reconstruction
    obj["artifact_sha256_without_result"] = sha256_obj({
        k: obj[k] for k in ("certificate_kind", "claim_id", "semantics",
                            "convention", "spec", "spec_sha256",
                            "certificate", "threshold", "provenance",
                            "reconstruction")
        if k in obj
    })
    return obj


def verify_certificate_object(obj):
    """Independently re-check a certificate JSON object.

    Recomputes the exact spec hash from the embedded exact spec, then runs
    certify_spec from scratch.  It does not trust the stored exact_result.
    """
    problems = []
    if obj.get("certificate_kind") != "rational_farkas_proto_v1":
        problems.append("unknown certificate_kind")
    try:
        spec = deserialize_spec(obj["spec"])
    except Exception as exc:
        return {"ok": False, "problems": ["cannot deserialize spec: %r" % (exc,)]}
    actual_spec_hash = spec_sha256(spec)
    if actual_spec_hash != obj.get("spec_sha256"):
        problems.append("spec_sha256 mismatch")
    cert = obj.get("certificate", {})
    y = {k: Q(v) for k, v in cert.get("y", {}).items()}
    z = {k: Q(v) for k, v in cert.get("z", {}).items()}
    threshold = Q(obj["threshold"]) if "threshold" in obj else None
    rep = certify_spec(spec, y, z, threshold=threshold)
    if not rep["ok"]:
        problems.append("exact certificate check failed: %s" %
                        rep.get("problems", rep.get("blocks", "see report")))
    # Also verify provenance data hash if present.
    if "artifact_sha256_without_result" in obj:
        sub = {k: obj[k] for k in ("certificate_kind", "claim_id", "semantics",
                                   "convention", "spec", "spec_sha256",
                                   "certificate", "threshold", "provenance",
                                   "reconstruction")
               if k in obj}
        if sha256_obj(sub) != obj["artifact_sha256_without_result"]:
            problems.append("artifact_sha256_without_result mismatch")
    return {
        "ok": not problems,
        "problems": problems,
        "spec_name": spec["name"],
        "spec_sha256": actual_spec_hash,
        "exact_result": rep,
    }


# ---------------------------------------------------------------------------
# Demo / captured output
# ---------------------------------------------------------------------------

def _blocks_summary(rep):
    return [
        {"block": b["block"], "psd": b["psd"], "rank": b.get("rank"),
         "nullity": b.get("nullity"), "pivots": b.get("pivots"),
         "reason": b["reason"]}
        for b in rep.get("blocks", [])
    ]


def run_demo(outdir=None):
    """Run the complete toy demonstration and optionally write artifacts."""
    lines = []

    def emit(s=""):
        lines.append(s)
        print(s)

    out = {"demo": "rational_farkas_proto", "sections": {}}

    # Import solver versions lazily (verifier mode does not need them).
    import cvxpy as cp
    import numpy as np
    import clarabel
    emit("=" * 78)
    emit("RATIONAL FARKAS PROTOTYPE -- TOY CLARABEL -> EXACT RATIONAL CERTIFICATE")
    emit("=" * 78)
    emit("python: %s" % sys.version.split()[0])
    emit("numpy: %s   cvxpy: %s   clarabel: %s" % (
        np.__version__, cp.__version__, getattr(clarabel, "__version__", "?")))
    emit("exact arithmetic: fractions.Fraction only (no sympy, no float in verifier)")
    emit("")

    # ------------------------------------------------------------------
    # Section 1: primal max-M12 toy, singular optimal dual, exact bound
    # ------------------------------------------------------------------
    emit("-" * 78)
    emit("1. TOY A: CLARABEL primal max M12, then exact rational dual bound")
    emit("-" * 78)
    max_spec = toy_full_max_spec()
    spar = solve_toy_primal_max()
    emit("CLARABEL status: %s   primal optimum (float): %.15g" %
         (spar["status"], spar["optimal_value"]))
    emit("solver_info: %s" % spar["solver_info"])
    emit("float equality duals y: %s" % spar["y"])
    emit("float M:\n%s" % np.array2string(np.array(spar["M"]), precision=5))
    yf = limit_denominator_map(spar["y"], 1000)
    yf = {"M" + k[1:]: v for k, v in yf.items()}
    repA = certify_spec(max_spec, yf, {}, threshold=Fraction(101, 100))
    emit("rationalized y (limit_denominator 1000): %s" %
         {k: qs(v) for k, v in yf.items()})
    emit("exact dual bound: ok=%s beta=%s gap_to_threshold_101/100=%s" %
         (repA["ok"], repA["beta"], repA["gap"]))
    emit("exact blocks: %s" % _blocks_summary(repA))
    emit("Interpretation: exact S = (1/2) * v v^T with v=(0,1,-1); rank 1 PSD.")
    emit("max M12 <= 1 exactly; CLARABEL dual values round to 0,0,0,1/2,1/2.")
    emit("")
    out["sections"]["toy_A_primal_max"] = {
        "solver": spar,
        "rational_y": {k: qs(v) for k, v in yf.items()},
        "exact_result": repA,
    }

    # Convert the bound beta=1 < 101/100 into a Farkas certificate:
    tau = Fraction(101, 100)
    thr_spec = toy_full_threshold_spec(tau)
    repA_farkas = certify_spec(thr_spec, yf, {"neg_M12_le": Fraction(1)})
    emit("Farkas form for threshold tau=101/100 (M12 >= tau -> -M12 <= -tau):")
    emit("  same y, z=1 on -M12<=-tau; exact ok=%s beta=%s margin=%s" %
         (repA_farkas["ok"], repA_farkas["beta"], repA_farkas["margin"]))
    emit("  blocks: %s" % _blocks_summary(repA_farkas))
    emit("")
    out["sections"]["toy_A_farkas_threshold_101_100"] = {
        "threshold": qs(tau),
        "rational_y": {k: qs(v) for k, v in yf.items()},
        "rational_z": {"neg_M12_le": "1"},
        "exact_result": repA_farkas,
    }

    # ------------------------------------------------------------------
    # Section 2: normalized Farkas SDP, optimal singular dual
    # ------------------------------------------------------------------
    emit("-" * 78)
    emit("2. TOY B: normalized Farkas SDP min beta with trace(S)+z=1")
    emit("-" * 78)
    full_spec = toy_full_spec()
    fnorm = solve_toy_farkas_normalized()
    emit("CLARABEL status: %s   optimum beta (float): %.15g" %
         (fnorm["status"], fnorm["beta"]))
    emit("solver_info: %s" % fnorm["solver_info"])
    emit("float vals: %s" % fnorm["vals"])
    emit("float S eigen (numpy, diagnostic only): %s" %
         np.linalg.eigvalsh(np.array(fnorm["S"])).tolist())
    rows_fixed = rationalization_chain(full_spec, fnorm["vals"],
                                       denoms=(10, 100, 1000, 10000, 100000, 1000000))
    emit("naive fixed-denominator rounding of the *optimal* singular dual")
    emit("(non-monotonic: some D land on the PSD side, some do not; exact test decides):")
    for row in rows_fixed:
        emit("  D=%-7d ok=%-5s beta=%-12s block0=%s" %
             (row["D"], row["ok"], row["beta"],
              "PSD" if row["blocks"][0]["psd"] else row["blocks"][0]["reason"]))
    lid = limit_denominator_map(fnorm["vals"], 1000)
    y_lid, z_lid = split_yz(lid)
    rep_lid = certify_spec(full_spec, y_lid, z_lid)
    emit("limit_denominator(1000): ok=%s  y=%s z=%s" %
         (rep_lid["ok"], {k: qs(v) for k, v in y_lid.items()},
          {k: qs(v) for k, v in z_lid.items()}))
    emit("  -> %s" % ("accepted" if rep_lid["ok"] else
                      "rejected: " + rep_lid["blocks"][0]["reason"]))
    emit("Reason: the optimal slack is rank-1 with a 2-dimensional nullspace;")
    emit("        independent coordinate rounding breaks the exact nullspace.")
    emit("")
    out["sections"]["toy_B_optimal_singular_rounding"] = {
        "solver": fnorm,
        "fixed_denominator_chain": rows_fixed,
        "limit_denominator_1000": {
            "y": {k: qs(v) for k, v in y_lid.items()},
            "z": {k: qs(v) for k, v in z_lid.items()},
            "exact_result": rep_lid,
        },
    }

    # Exact rational face certificate (rank-1 slack, explicit nullspace)
    y_face, z_face = full_face_certificate()
    rep_face = certify_spec(full_spec, y_face, z_face, include_factors=True)
    emit("Exact rational face certificate (unnormalized):")
    emit("  y=%s z=%s" % ({k: qs(v) for k, v in y_face.items()},
                           {k: qs(v) for k, v in z_face.items()}))
    emit("  ok=%s beta=%s margin=%s" %
         (rep_face["ok"], rep_face["beta"], rep_face["margin"]))
    emit("  blocks: %s" % _blocks_summary(rep_face))
    S_face = build_slack(full_spec, y_face, z_face)[0]
    vv = [Fraction(6, 5), Fraction(-1), Fraction(-1)]
    outer = [[vv[i] * vv[j] for j in range(3)] for i in range(3)]
    emit("  S == v v^T with v=(6/5,-1,-1): %s" % mat_equal(S_face, outer))
    null1 = [Fraction(5), Fraction(6), Fraction(0)]
    null2 = [Fraction(5), Fraction(0), Fraction(6)]
    def matvec(M, v):
        return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]
    emit("  rational nullspace basis (5,6,0),(5,0,6): S v = %s , %s" %
         (matvec(S_face, null1), matvec(S_face, null2)))
    emit("  -> exact face reconstruction: enforce S v=0 on rational nullspace")
    emit("     vectors plus beta normalization; solve linear system over Q.")
    emit("")
    out["sections"]["toy_B_exact_face_certificate"] = {
        "y": {k: qs(v) for k, v in y_face.items()},
        "z": {k: qs(v) for k, v in z_face.items()},
        "exact_result": rep_face,
        "S": ser_mat(S_face),
        "nullspace_basis": [[qs(x) for x in null1], [qs(x) for x in null2]],
    }

    # ------------------------------------------------------------------
    # Section 3: strictification / max-margin dual then rigorous rounding
    # ------------------------------------------------------------------
    emit("-" * 78)
    emit("3. TOY B CURED: strictified dual (max margin, beta <= -1/1000)")
    emit("-" * 78)
    fstrict = solve_toy_farkas_strictified("1/1000")
    emit("CLARABEL status: %s   mu (min eig lower bound-ish): %.12g  beta: %.12g" %
         (fstrict["status"], fstrict["mu"], fstrict["beta"]))
    emit("solver_info: %s" % fstrict["solver_info"])
    emit("float vals: %s" % fstrict["vals"])
    rows_strict = rationalization_chain(full_spec, fstrict["vals"],
                                        denoms=(10, 100, 1000, 10000, 100000, 1000000))
    emit("fixed-denominator rounding of strictified dual:")
    for row in rows_strict:
        emit("  D=%-7d ok=%-5s beta=%-12s block0=%s" %
             (row["D"], row["ok"], row["beta"],
              "PSD" if row["blocks"][0]["psd"] else row["blocks"][0]["reason"]))
    best = next((r for r in rows_strict if r["ok"]), None)
    if best is not None:
        emit("first exact-success denominator: D=%d, beta=%s" %
             (best["D"], best["beta"]))
        emit("all exact pivots at D=%d: %s" % (best["D"],
             best["blocks"][0].get("pivots")))
    emit("")
    out["sections"]["toy_B_strictified_rounding"] = {
        "solver": fstrict,
        "fixed_denominator_chain": rows_strict,
        "first_success": best,
    }

    # ------------------------------------------------------------------
    # Section 4: symmetry-reduced toy, reconstruction, hashes
    # ------------------------------------------------------------------
    emit("-" * 78)
    emit("4. SYMMETRY-REDUCED TOY (swap 1<->2): blocks R(2x2), a(1x1)")
    emit("-" * 78)
    red_spec = toy_reduced_spec()
    y_r, z_r = reduced_certificate()
    rep_red = certify_spec(red_spec, y_r, z_r, include_slack=True)
    emit("reduced spec sha256: %s" % spec_sha256(red_spec))
    emit("full    spec sha256: %s" % spec_sha256(full_spec))
    emit("reduced certificate y=%s z=%s" %
         ({k: qs(v) for k, v in y_r.items()}, {k: qs(v) for k, v in z_r.items()}))
    emit("reduced exact result: ok=%s beta=%s margin=%s" %
         (rep_red["ok"], rep_red["beta"], rep_red["margin"]))
    emit("reduced blocks: %s" % _blocks_summary(rep_red))
    y_lift, z_lift = lift_dual_reduced(y_r, z_r)
    rep_lift = certify_spec(full_spec, y_lift, z_lift)
    emit("lifted full y=%s z=%s" %
         ({k: qs(v) for k, v in y_lift.items()},
          {k: qs(v) for k, v in z_lift.items()}))
    emit("lifted full exact result: ok=%s beta=%s (equals reduced beta: %s)" %
         (rep_lift["ok"], rep_lift["beta"], rep_lift["beta"] == rep_red["beta"]))
    symchecks = check_toy_symmetry_maps()
    emit("symmetry/reconstruction exact checks: %s" %
         json.dumps(symchecks, sort_keys=True))
    recon_meta = reconstruction_metadata()
    emit("primal lift map sha256: %s" % recon_meta["primal_lift_sha256"])
    emit("dual   lift map sha256: %s" % recon_meta["dual_lift_sha256"])
    emit("")
    out["sections"]["toy_symmetry_reduction"] = {
        "full_spec_sha256": spec_sha256(full_spec),
        "reduced_spec_sha256": spec_sha256(red_spec),
        "reduced_y": {k: qs(v) for k, v in y_r.items()},
        "reduced_z": {k: qs(v) for k, v in z_r.items()},
        "reduced_exact_result": rep_red,
        "lifted_y": {k: qs(v) for k, v in y_lift.items()},
        "lifted_z": {k: qs(v) for k, v in z_lift.items()},
        "lifted_exact_result": rep_lift,
        "symmetry_checks": symchecks,
        "reconstruction_metadata": recon_meta,
    }

    # ------------------------------------------------------------------
    # Section 5: interval-arithmetic alternative
    # ------------------------------------------------------------------
    emit("-" * 78)
    emit("5. INTERVAL-ARITHMETIC ALTERNATIVE (exact rational endpoints)")
    emit("-" * 78)
    fvals = fstrict["vals"]
    int_rows = []
    for eps_s in ("1/100", "1/1000", "1/10000", "1/100000", "1/1000000"):
        eps = Fraction(eps_s)
        y_iv = {}
        for k in ("y00", "y01", "y02", "y11", "y22"):
            y_iv["M" + k[1:]] = Ival.center(Fraction(float(fvals[k])), eps)
        z_iv = {"M12_le": Ival.center(Fraction(float(fvals["z"])), eps)}
        res = interval_certify_spec(full_spec, y_iv, z_iv)
        int_rows.append({"entry_radius": eps_s, "ok": res["ok"],
                         "beta_interval": res.get("beta_interval"),
                         "first_block": res.get("blocks", [None])[0]})
        emit("strictified dual, y/z radius %-8s -> interval PD cert: %-5s beta_iv=%s" %
             (eps_s, res["ok"], res.get("beta_interval")))
    # singular face certificate: interval around exact values cannot certify PD
    y_face_iv = {k: Ival.center(v, Fraction(1, 1000000))
                 for k, v in y_face.items()}
    z_face_iv = {k: Ival.center(v, Fraction(1, 1000000))
                 for k, v in z_face.items()}
    res_face_iv = interval_certify_spec(full_spec, y_face_iv, z_face_iv)
    emit("singular face cert, radius 1e-6 -> interval PD cert: %s (%s)" %
         (res_face_iv["ok"],
          res_face_iv.get("blocks", [{}])[0].get("reason")))
    emit("Exact rational interval endpoints have zero rounding error; intervals")
    emit("only certify strict positivity, so singular boundary points need the")
    emit("exact rational LDL^T/factor route instead.")
    emit("")
    out["sections"]["interval_alternative"] = {
        "strictified_boxes": int_rows,
        "singular_face_box": res_face_iv,
    }

    # ------------------------------------------------------------------
    # Build certificate JSON objects and verify them round-trip
    # ------------------------------------------------------------------
    emit("-" * 78)
    emit("6. SELF-CONTAINED CERTIFICATE JSON + TAMPER REJECTION")
    emit("-" * 78)
    provenance = {
        "solver": "CLARABEL via CVXPY",
        "cvxpy_version": cp.__version__,
        "clarabel_version": getattr(clarabel, "__version__", "?"),
        "python": sys.version.split()[0],
        "float_optimal_y": {k: float(v) for k, v in fnorm["vals"].items()},
        "rationalization": "exact face certificate (rank-1 nullspace enforced over Q)",
    }
    cert_full = build_certificate_object(
        "toy_full_farkas_M12_le_minus29_100", full_spec, y_face, z_face,
        provenance=provenance, reconstruction=recon_meta)
    ver_full = verify_certificate_object(cert_full)
    emit("full certificate: verify ok=%s beta=%s margin=%s" %
         (ver_full["ok"], ver_full["exact_result"]["beta"],
          ver_full["exact_result"]["margin"]))
    provenance_r = {
        "solver": "CLARABEL via CVXPY",
        "note": "symmetry-reduced exact certificate",
    }
    cert_red = build_certificate_object(
        "toy_reduced_farkas_M12_le_minus29_100", red_spec, y_r, z_r,
        provenance=provenance_r, reconstruction=recon_meta)
    ver_red = verify_certificate_object(cert_red)
    emit("reduced certificate: verify ok=%s beta=%s margin=%s" %
         (ver_red["ok"], ver_red["exact_result"]["beta"],
          ver_red["exact_result"]["margin"]))
    # strictified rounding certificate at first successful denominator
    if best is not None:
        y_best, z_best = split_yz(round_float_to_denominator(
            fstrict["vals"], best["D"]))
        cert_strict = build_certificate_object(
            "toy_full_farkas_strictified_rounded_D%d" % best["D"],
            full_spec, y_best, z_best,
            provenance={"solver": "CLARABEL via CVXPY",
                        "solver_mu_float": fstrict["mu"],
                        "rationalization": "fixed denominator D=%d" % best["D"],
                        "raw_float_vals": fstrict["vals"]},
            reconstruction=recon_meta)
        ver_strict = verify_certificate_object(cert_strict)
        emit("strictified-rounded certificate D=%d: verify ok=%s beta=%s" %
             (best["D"], ver_strict["ok"], ver_strict["exact_result"]["beta"]))
    else:
        cert_strict = None
        ver_strict = {"ok": False}
    # Tampered certificate: deliberately wrong z (breaks exact PSD)
    bad = json.loads(canonical_json(cert_full))
    bad["claim_id"] = "TAMPERED_toy_full_bad_z"
    bad["certificate"]["z"]["M12_le"] = "1"   # true value is 2
    bad["exact_result"]["ok"] = True          # forged stored result
    ver_bad = verify_certificate_object(bad)
    emit("tampered z:2->1 certificate: verify ok=%s problems=%s" %
         (ver_bad["ok"], ver_bad["problems"]))
    emit("  rejected block detail: %s" %
         (ver_bad["exact_result"]["blocks"][0].get("reason")
          if ver_bad.get("exact_result", {}).get("blocks") else "?"))
    emit("")
    out["sections"]["certificate_roundtrip"] = {
        "full": {"verify_ok": ver_full["ok"],
                 "certificate": cert_full, "verification": ver_full},
        "reduced": {"verify_ok": ver_red["ok"],
                    "certificate": cert_red, "verification": ver_red},
        "strictified_rounded": {
            "verify_ok": ver_strict["ok"],
            "certificate": cert_strict, "verification": ver_strict,
        },
        "tampered_z": {"verify_ok": ver_bad["ok"],
                       "problems": ver_bad["problems"],
                       "exact_result": ver_bad.get("exact_result")},
    }

    # Final summary
    emit("=" * 78)
    emit("SUMMARY (all exact checks are pure Fraction; numpy eigenvalues are")
    emit("shown only as diagnostics and are never used by the verifier):")
    checks_summary = {
        "toy_A_primal_dual_bound_exact": bool(repA["ok"] and repA["beta"] == "1" and repA["gap"] == "1/100"),
        "toy_A_farkas_threshold_exact": bool(repA_farkas["ok"] and
                                             repA_farkas["beta"] == "-1/100"),
        "toy_B_optimal_dual_rounding_is_fragile": bool(
            not rep_lid["ok"] and
            any(not r["ok"] for r in rows_fixed) and
            any(r["ok"] for r in rows_fixed)),
        "toy_B_exact_face_certificate": bool(rep_face["ok"] and
                                             rep_face["beta"] == "-1/50"),
        "toy_B_strictified_rounding_success": bool(best is not None),
        "symmetry_reduction_and_lift": bool(rep_red["ok"] and rep_lift["ok"] and
                                             rep_red["beta"] == rep_lift["beta"] == "-1/50" and
                                             all(v is True for v in symchecks.values()
                                                 if isinstance(v, bool))),
        "certificate_roundtrip_full": bool(ver_full["ok"]),
        "certificate_roundtrip_reduced": bool(ver_red["ok"]),
        "certificate_roundtrip_strictified": bool(ver_strict["ok"]),
        "tampered_certificate_rejected": bool(not ver_bad["ok"]),
    }
    for k, v in checks_summary.items():
        emit("  %-50s %s" % (k, "PASS" if v else "FAIL"))
    out["checks_summary"] = checks_summary
    out["all_pass"] = all(checks_summary.values())
    emit("=" * 78)
    out["captured_stdout"] = "\n".join(lines) + "\n"

    if outdir is not None:
        os.makedirs(outdir, exist_ok=True)
        with open(os.path.join(outdir, "demo_output.txt"), "w") as f:
            f.write(out["captured_stdout"])
        # Write individual certificate artifacts (full verifiable objects).
        with open(os.path.join(outdir, "toy_full_certificate.json"), "w") as f:
            json.dump(cert_full, f, indent=1, sort_keys=True)
            f.write("\n")
        with open(os.path.join(outdir, "toy_reduced_certificate.json"), "w") as f:
            json.dump(cert_red, f, indent=1, sort_keys=True)
            f.write("\n")
        if cert_strict is not None:
            with open(os.path.join(outdir, "toy_strictified_certificate.json"), "w") as f:
                json.dump(cert_strict, f, indent=1, sort_keys=True)
                f.write("\n")
        with open(os.path.join(outdir, "toy_tampered_certificate.json"), "w") as f:
            json.dump(bad, f, indent=1, sort_keys=True)
            f.write("\n")
        with open(os.path.join(outdir, "demo_summary.json"), "w") as f:
            json.dump(out, f, indent=1, sort_keys=True)
            f.write("\n")
        emit("artifacts written under: %s" % outdir)
    return out


# ---------------------------------------------------------------------------
# Deterministic exact self-test suite (no solver, no numpy required)
# ---------------------------------------------------------------------------

def run_selftest():
    results = []

    def check(name, cond, detail=None):
        results.append({"name": name, "ok": bool(cond),
                        "detail": detail})
        print("%-58s %s" % (name, "PASS" if cond else "FAIL"))

    # --- exact LDL tests ---
    I2 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    res = ldl_psd_exact(I2)
    check("ldl.identity_psd", res["ok"] and res["rank"] == 2)
    S = [[Fraction(1), Fraction(2)], [Fraction(2), Fraction(4)]]
    res = ldl_psd_exact(S)
    check("ldl.rank1_psd", res["ok"] and res["rank"] == 1 and res["nullity"] == 1)
    S = [[Fraction(1), Fraction(2)], [Fraction(2), Fraction(1)]]
    res = ldl_psd_exact(S)
    check("ldl.indefinite_rejected", (not res["ok"]) and res["reason"] == "negative pivot")
    S = [[Fraction(0), Fraction(1)], [Fraction(1), Fraction(0)]]
    res = ldl_psd_exact(S)
    check("ldl.zero_diag_offdiag_rejected", not res["ok"] and
          "zero diagonal" in res["reason"])
    S = [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(1)]]
    res = ldl_psd_exact(S)
    check("ldl.psd_with_leading_zero", res["ok"] and res["rank"] == 1)
    S = [[Fraction(1, 3), Fraction(1, 7)], [Fraction(1, 7), Fraction(2, 5)]]
    res = ldl_psd_exact(S)
    check("ldl.rational_pd", res["ok"] and res["rank"] == 2)
    # negative pivot after elimination
    S = [[Fraction(1), Fraction(2), Fraction(0)],
         [Fraction(2), Fraction(1), Fraction(0)],
         [Fraction(0), Fraction(0), Fraction(1)]]
    res = ldl_psd_exact(S)
    check("ldl.negative_schur_pivot", not res["ok"])

    # --- full toy certificate ---
    full_spec = toy_full_spec()
    y_face, z_face = full_face_certificate()
    rep = certify_spec(full_spec, y_face, z_face)
    check("toy.full_face_exact_ok", rep["ok"] and rep["beta"] == "-1/50" and
          rep["margin"] == "1/50")
    check("toy.full_face_rank1_nullity2",
          rep["blocks"][0]["rank"] == 1 and rep["blocks"][0]["nullity"] == 2)
    # tampering z 2 -> 1 breaks PSD
    rep_bad = certify_spec(full_spec, y_face, {"M12_le": Fraction(1)})
    check("toy.full_bad_z_rejected", not rep_bad["ok"])
    # negative inequality multiplier rejected
    rep_bad2 = certify_spec(full_spec, y_face, {"M12_le": Fraction(-1)})
    check("toy.negative_z_rejected", not rep_bad2["ok"] and
          any("negative" in p for p in rep_bad2.get("problems", [])))
    # scaling all multipliers by positive rational keeps validity
    lam = Fraction(7, 3)
    y_s = {k: lam * v for k, v in y_face.items()}
    z_s = {k: lam * v for k, v in z_face.items()}
    rep_s = certify_spec(full_spec, y_s, z_s)
    check("toy.homogeneous_positive_scaling",
          rep_s["ok"] and rep_s["beta"] == qs(lam * Fraction(-1, 50)))
    # zero scaling kills beta -> not a certificate
    rep_zero = certify_spec(full_spec, {k: Fraction(0) for k in y_face},
                            {k: Fraction(0) for k in z_face})
    check("toy.zero_scaling_rejected", not rep_zero["ok"] and
          rep_zero["beta"] == "0")

    # --- threshold / objective-gap toy ---
    max_spec = toy_full_max_spec()
    yA = {"M00": Fraction(0), "M01": Fraction(0), "M02": Fraction(0),
          "M11": Fraction(1, 2), "M22": Fraction(1, 2)}
    repA = certify_spec(max_spec, yA, {}, threshold=Fraction(1))
    check("toyA.exact_bound_equals_1", (not repA["ok"]) and repA["beta"] == "1" and
          repA["gap"] == "0")
    repA2 = certify_spec(max_spec, yA, {}, threshold=Fraction(101, 100))
    check("toyA.bound_gap_1_100", repA2["ok"] and repA2["gap"] == "1/100")
    thr_spec = toy_full_threshold_spec(Fraction(101, 100))
    repThr = certify_spec(thr_spec, yA, {"neg_M12_le": Fraction(1)})
    check("toyA.gap_to_farkas_equivalence",
          repThr["ok"] and repThr["beta"] == "-1/100")
    repThr_bad = certify_spec(thr_spec, yA, {"neg_M12_le": Fraction(100, 101)})
    check("toyA.boundary_z_gives_beta_zero_rejected", (not repThr_bad["ok"]) and
          repThr_bad["beta"] == "0")

    # --- naive rounding vs strict rounding on captured float patterns ---
    # These are the strictified CLARABEL float values captured in demo_output.
    strict_vals = {
        "y00": 0.2634655442239318, "y01": -0.4392362240057645,
        "y02": -0.4392362240057715, "y11": 0.1845786499064529,
        "y22": 0.18457864990645867, "z": 0.36737716,
    }
    q100 = round_float_to_denominator(strict_vals, 100)
    y100, z100 = split_yz(q100)
    r100 = certify_spec(full_spec, y100, z100)
    check("rounding.strict_D100_fails_exact_PSD", not r100["ok"])
    q1e3 = round_float_to_denominator(strict_vals, 1000)
    y1e3, z1e3 = split_yz(q1e3)
    r1e3 = certify_spec(full_spec, y1e3, z1e3)
    check("rounding.strict_D1000_passes_exact_PSD", r1e3["ok"])

    # --- symmetry reduction ---
    red_spec = toy_reduced_spec()
    y_r, z_r = reduced_certificate()
    rep_r = certify_spec(red_spec, y_r, z_r)
    check("sym.reduced_exact_ok", rep_r["ok"] and rep_r["beta"] == "-1/50")
    y_lift, z_lift = lift_dual_reduced(y_r, z_r)
    rep_l = certify_spec(full_spec, y_lift, z_lift)
    check("sym.dual_lift_exact_ok_beta_match",
          rep_l["ok"] and rep_l["beta"] == rep_r["beta"])
    sym = check_toy_symmetry_maps()
    check("sym.reconstruction_identities_exact",
          sym["primal_project_roundtrip"] and sym["M_invariant_swap12"] and
          sym["block_diag_congruence_identity"] and
          sym["constraint_functional_equivalence"] and
          sym["dual_lift_slack_identity"] and sym["dual_lift_beta_identity"])
    # hash stability
    check("hash.spec_sha_stable", spec_sha256(full_spec) == spec_sha256(toy_full_spec()))
    check("hash.spec_distinct_reduced",
          spec_sha256(red_spec) != spec_sha256(full_spec))

    # --- interval arithmetic ---
    # PD rational center [[1,0],[0,1]] with interval radius 1/10 certifies PD.
    Aiv = [[Ival.center(Fraction(1), Fraction(1, 10)),
            Ival.center(Fraction(0), Fraction(1, 10))],
           [Ival.center(Fraction(0), Fraction(1, 10)),
            Ival.center(Fraction(1), Fraction(1, 10))]]
    check("interval.pd_certified", interval_ldl_pd(Aiv)["ok"])
    # singular PSD center [[1,1],[1,1]] cannot have strictly positive pivot
    Biv = [[Ival.center(Fraction(1), Fraction(1, 100)),
            Ival.center(Fraction(1), Fraction(1, 100))],
           [Ival.center(Fraction(1), Fraction(1, 100)),
            Ival.center(Fraction(1), Fraction(1, 100))]]
    check("interval.singular_not_PD_certified", not interval_ldl_pd(Biv)["ok"])
    # interval box around strictified certificate at radius 1e-6 works
    y_iv, z_iv = {}, {}
    for k in ("y00", "y01", "y02", "y11", "y22"):
        y_iv["M" + k[1:]] = Ival.center(Fraction(strict_vals[k]),
                                        Fraction(1, 1000000))
    z_iv["M12_le"] = Ival.center(Fraction(strict_vals["z"]), Fraction(1, 1000000))
    riv = interval_certify_spec(full_spec, y_iv, z_iv)
    check("interval.strictified_box_certifies", riv["ok"])
    # large radius fails
    y_iv2 = {}
    for k in ("y00", "y01", "y02", "y11", "y22"):
        y_iv2["M" + k[1:]] = Ival.center(Fraction(strict_vals[k]), Fraction(1, 10))
    z_iv2 = {"M12_le": Ival.center(Fraction(strict_vals["z"]), Fraction(1, 10))}
    riv2 = interval_certify_spec(full_spec, y_iv2, z_iv2)
    check("interval.large_radius_fails", not riv2["ok"])

    # --- certificate round-trip and tampering ---
    cert = build_certificate_object("selftest_full", full_spec, y_face, z_face)
    ver = verify_certificate_object(cert)
    check("cert.roundtrip_ok", ver["ok"])
    bad = json.loads(canonical_json(cert))
    bad["certificate"]["z"]["M12_le"] = "1"
    ver_bad = verify_certificate_object(bad)
    check("cert.tampered_z_rejected", not ver_bad["ok"])
    bad2 = json.loads(canonical_json(cert))
    bad2["certificate"]["y"]["M11"] = "1/2"
    ver_bad2 = verify_certificate_object(bad2)
    check("cert.tampered_y_rejected", not ver_bad2["ok"])
    bad3 = json.loads(canonical_json(cert))
    bad3["spec"]["constraints"][0]["rhs"] = "2"
    ver_bad3 = verify_certificate_object(bad3)
    check("cert.tampered_spec_rejected_hash", not ver_bad3["ok"])
    bad4 = json.loads(canonical_json(cert))
    bad4["artifact_sha256_without_result"] = "0" * 64
    ver_bad4 = verify_certificate_object(bad4)
    check("cert.tampered_artifact_hash_rejected", not ver_bad4["ok"])

    all_ok = all(r["ok"] for r in results)
    print("=" * 70)
    print("selftest: %d/%d passed  all_ok=%s" %
          (sum(1 for r in results if r["ok"]), len(results), all_ok))
    return {"all_ok": all_ok, "results": results}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--demo", action="store_true", help="run toy demo")
    ap.add_argument("--selftest", action="store_true", help="run exact self-tests")
    ap.add_argument("--verify", metavar="CERT.json",
                    help="verify a certificate JSON object")
    ap.add_argument("--outdir", default=None,
                    help="directory for demo artifacts")
    args = ap.parse_args(argv)

    did = False
    rc = 0
    if args.selftest:
        did = True
        res = run_selftest()
        if not res["all_ok"]:
            rc = 1
    if args.verify:
        did = True
        with open(args.verify, "r") as f:
            obj = json.load(f)
        ver = verify_certificate_object(obj)
        print(json.dumps({
            "ok": ver["ok"], "problems": ver["problems"],
            "spec_name": ver.get("spec_name"),
            "spec_sha256": ver.get("spec_sha256"),
            "beta": ver.get("exact_result", {}).get("beta"),
            "margin": ver.get("exact_result", {}).get("margin"),
            "blocks": ver.get("exact_result", {}).get("blocks"),
        }, indent=1, sort_keys=True))
        if not ver["ok"]:
            rc = 1
    if args.demo:
        did = True
        out = run_demo(args.outdir)
        if not out["all_pass"]:
            rc = 1
    if not did:
        ap.print_help()
        rc = 2
    return rc


if __name__ == "__main__":
    sys.exit(main())
