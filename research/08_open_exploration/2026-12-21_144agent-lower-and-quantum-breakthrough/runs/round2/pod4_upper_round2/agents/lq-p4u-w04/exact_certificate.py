#!/usr/bin/env python3
"""exact_certificate.py -- Round-2 (seat 4) exact/interval dual certificate tools.

STATUS: implemented, NOT EXECUTED before the Round-2 stop order (no solver run
was started in Round 2 by this seat).  The code is provided runnable for the
lead / verification seat to apply to any saved CLARABEL conic dual.

Two entry points
----------------
1. synthetic_exact_fixture()
   Hand-verified EXACT rational dual certificate for the 3x3 correlation SDP
       max  x01 + 0.3 x02 + 0.2 x12
       s.t. M(x) = [[1,x01,x02],[x01,1,x12],[x02,x12,1]] >= 0.
   Dual matrix Z = (1/20)[[13,-10,-3],[-10,12,-2],[-3,-2,5]] (rational, PSD:
   principal minors 13,12,5,56,56,56,0 -> all >= 0), Tr(Z M0) = Tr(Z) = 3/2,
   and stationarity  c_k = -Tr(Z M_k) = 2 * (-Z_ij):
       x01: 2*(10/20)=1, x02: 2*(3/20)=0.3, x12: 2*(2/20)=0.2.
   So D = 3/2 and primal value at x=(1,1,1) is 3/2: exact strong duality.
   This is what a successful exact certificate looks like (no solver trust).

2. check_conic_dual(A, b, q, row_offsets, block_dims, z, ...)
   Exact verification of a CLARABEL dual vector z saved from a conic SDP in the
   form used by the Round-2 w02/w05/w06 direct layer:
       min q^T x  s.t.  A x + s = b,  s in ZeroCone x NonnegativeCone x PSDTriangleCones
   with CLARABEL's svec convention (upper triangle, column-major, off-diagonal
   entries * sqrt(2)).  The PSD dual block reconstructed from a triangle slice z_k
   has  Z_ii = z_ii  and  Z_ij = z_ij / sqrt(2)  (i != j), hence entries live in
   Q(sqrt(2)); exact LDL^T is performed in Q(sqrt(2)) with class Q2.
   Checks performed exactly:
     * lambda = z_ineq >= 0,
     * every dual PSD block Z_k >= 0 via exact Q(sqrt(2)) LDL^T, with optional
       PSD-restoring diagonal shift (Z_k -> Z_k + shift_k * I),
     * exact dual stationarity residual  r = A^T z + q  (must be 0),
     * exact dual objective  D = b^T z  (upper bound on max c^T x for the
       rationalized data; in min form q = -c, dual objective = -b^T z),
     * certificate verdict = (lambda >= 0) and (all blocks PSD exactly) and
       (r == 0 exactly).
   Rational rounding: A, b, q are rounded to integers / 2^Qbits; z to
   integers / 2^Qz.  The exact statement is therefore about the rounded
   SDP data (not the float64 instance); with Qbits=40/ Qz=40 the rounding error
   is reported as a bound and must be added to D for a statement about floats.

Interval / perturbation accounting
----------------------------------
For a PSD-restoring shift s_k >= 0 applied before rounding:
    lambda_min(Z_k + s_k I) >= 0  (exact LDL^T verdict);
    lambda_min(Z_k) = lambda_min(Z_k + s_k I) - s_k >= -s_k,
and the dual objective increases by  sum_k s_k * Tr(M_k0)  (>= 0).  For the
svec-rounded data, ||Delta M_k|| <= (1/2) * 2^{-Qz} * const(d_k) in Frobenius
norm, which is a controlled perturbation bound (rounding error of the triangle
coordinates).  A Weyl-type statement: lambda_min(Z_rounded) >=
lambda_min(Z_exact + shift) - ||rounding||_F; the exact LDL^T verdict gives the
sign of lambda_min(Z_rounded) without any floating point.

Threshold / exclusion semantics (IMPORTANT, stated honestly)
--------------------------------------------------------------
The K/X-lift SDP built by w05/w06/w02 maximizes p = tau(A_a) (tau=Tr/d,
tau(1)=1, tau(H)=1/d).  Its dual objective D = b^T z is an upper bound on p.
The shared npa_degree4 schema checks  margin = threshold(=11) - D >= 1e-6,
which for this objective is trivially satisfied by any p-scale bound
(e.g. D=0.015168 from w02's mode-X m=11 run).  That is a bookkeeping check of
the manifest schema, NOT a mathematical exclusion of m=11:
  * every actual protocol has p = 1/(d*49) > 0, and the SDP always has the
    feasible point x=0 with p=0;
  * therefore a dual certificate excludes protocols only if it proves
    p <= 0 (i.e. D <= 0 exactly).  Any D > 0 leaves a positive-p
    pseudo-moment region and does not exclude m=11.
Both numbers are reported below: manifest_margin(D)=11-D and
exclusion_margin(D)=0-D.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np


# ---------------------------------------------------------------------------
# Q(sqrt(2)) arithmetic
# ---------------------------------------------------------------------------
class Q2:
    """a + b*sqrt(2) with a,b in Q."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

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
        return Q2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        den = o.a * o.a - 2 * o.b * o.b
        if den == 0:
            raise ZeroDivisionError("Q2 division by zero")
        return Q2((self.a * o.a - 2 * self.b * o.b) / den,
                  (self.b * o.a - self.a * o.b) / den)

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def sign(self) -> int:
        """Exact sign in {-1,0,1} of a + b*sqrt(2)."""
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

    def __float__(self):
        return float(self.a) + float(self.b) * float(np.sqrt(2.0))

    def __repr__(self):
        return f"Q2({self.a},{self.b})"


def ldlt_psd_q2(M):
    """Exact LDL^T PSD verdict for a symmetric matrix M with Q2 entries.

    M: list of lists (full or lower triangle; uses lower M[i][j], j<=i).
    Returns dict(psd, reason, pivots (float), pivots_q2 (str), n_zero_pivots).
    """
    n = len(M)
    A = [[M[i][j] if j <= i else M[j][i] for j in range(n)] for i in range(n)]
    piv = []
    zero = 0
    for i in range(n):
        d = A[i][i]
        sg = d.sign()
        if sg < 0:
            return {"psd": False, "reason": f"negative pivot at {i}", "pivots": [float(p) for p in piv],
                    "pivots_q2": [repr(p) for p in piv], "n_zero_pivots": zero,
                    "first_nonpositive_index": i, "pivot_float": float(d)}
        if sg == 0:
            rownz = any(not A[j][i].is_zero() for j in range(i + 1, n))
            if rownz:
                return {"psd": False, "reason": f"zero pivot at {i} with nonzero off-diagonal",
                        "pivots": [float(p) for p in piv], "pivots_q2": [repr(p) for p in piv],
                        "n_zero_pivots": zero, "first_nonpositive_index": i, "pivot_float": 0.0}
            zero += 1
            continue
        piv.append(d)
        for j in range(i + 1, n):
            if A[j][i].is_zero():
                continue
            f = A[j][i] / d
            for k in range(j, n):
                A[k][j] = A[k][j] - A[k][i] * f
    return {"psd": True, "reason": "ok", "pivots": [float(p) for p in piv],
            "pivots_q2": [repr(p) for p in piv], "n_zero_pivots": zero,
            "min_pivot_float": min((float(p) for p in piv), default=0.0)}


# ---------------------------------------------------------------------------
# Exact check of a CLARABEL conic dual (w02/w05/w06 direct-layer layout)
# ---------------------------------------------------------------------------
def _round_int(v, Q):
    return int(round(Fraction(float(v)) * Q))


def check_conic_dual(A, b, q, row_offsets, block_dims, z, Qbits=40, z_bits=40,
                     shift=0.0, clamp_lambda=True):
    """Exact / interval check of a saved CLARABEL dual vector z.

    A : scipy sparse (nrows, n) matrix (float64); b, q float arrays.
    row_offsets : dict with keys 'eq'=[start,count], 'ineq'=[start,count],
                  'psd'=list of [start,nb].
    block_dims : list of realized symmetric block sizes d_k.
    shift : float >= 0, or list per block; PSD-restoring diagonal shift applied
            to the dual blocks before rounding.
    """
    Qb = 1 << Qbits
    Qz = 1 << z_bits
    z = np.asarray(z, dtype=float).ravel()
    n = int(q.shape[0])
    A = A.tocsr()
    z_int = [_round_int(v, Qz) for v in z]
    q_int = [_round_int(v, Qb) for v in q]
    b_int = [_round_int(v, Qb) for v in b]
    me = int(row_offsets["eq"][1])
    mi = int(row_offsets["ineq"][1])
    lam_int = z_int[me:me + mi]
    lam_all_nonneg = all(v >= 0 for v in lam_int)
    if clamp_lambda:
        lam_used = [v if v >= 0 else 0 for v in lam_int]
    else:
        lam_used = list(lam_int)
    out = {"Qbits": Qbits, "z_bits": z_bits,
           "lambda_min_exact": str(Fraction(min(lam_int), Qz)) if mi else None,
           "lambda_all_nonneg": lam_all_nonneg,
           "n_clamped_lambda": int(sum(1 for v in lam_int if v < 0))}
    # ---- PSD dual blocks ----
    shifts = shift if isinstance(shift, (list, tuple)) else [float(shift)] * len(block_dims)
    psd = []
    all_psd = True
    for k, (st, nb) in enumerate(row_offsets["psd"]):
        d = int(block_dims[k])
        assert nb == d * (d + 1) // 2, (k, nb, d)
        zk = z_int[st:st + nb]
        # build Q2 matrix: diag z_ii/Qz, offdiag z_ij/(Qz * sqrt(2)) = sqrt(2)*z_ij/(2 Qz)
        M = [[Q2(0) for _ in range(d)] for _ in range(d)]
        t = 0
        for j in range(d):
            for i in range(j + 1):
                if i == j:
                    diag = Fraction(zk[t], Qz) + Fraction(shifts[k])
                    M[i][j] = Q2(diag)
                else:
                    M[i][j] = Q2(0, Fraction(zk[t], 2 * Qz))
                    M[j][i] = M[i][j]
                t += 1
        res = ldlt_psd_q2(M)
        res["block"] = k
        res["d"] = d
        res["shift"] = float(shifts[k])
        psd.append(res)
        all_psd = all_psd and res["psd"]
    out["dual_blocks"] = psd
    out["all_dual_blocks_psd_exact"] = bool(all_psd)
    # ---- exact stationarity r = A^T z + q (min form) ----
    # r_k = q_k + sum_row A[row,k] z_row = (q_int[k]*Qz + sum A_int z_int) / (Qb*Qz)
    z_used = list(z_int)
    if clamp_lambda:
        z_used[me:me + mi] = lam_used
    rnum = [q_int[k] * Qz for k in range(n)]
    Ac = A.tocsc()
    indptr = Ac.indptr
    indices = Ac.indices
    data = Ac.data
    for k in range(n):
        s = rnum[k]
        for p in range(indptr[k], indptr[k + 1]):
            row = int(indices[p])
            zi = z_used[row]
            if zi == 0:
                continue
            ai = _round_int(data[p], Qb)
            if ai:
                s += ai * zi
        rnum[k] = s
    den = Qb * Qz
    r_exact = [Fraction(v, den) for v in rnum]
    maxr = max((abs(v) for v in r_exact), default=Fraction(0))
    out["stationarity_residual_max_abs_exact_str"] = str(maxr)
    out["stationarity_residual_max_abs_float"] = float(maxr)
    out["stationarity_residual_l2_float"] = float(sum(float(v) ** 2 for v in r_exact) ** 0.5)
    out["stationarity_exact"] = all(v == 0 for v in r_exact)
    # ---- exact dual objective D = b^T z ----
    Dnum = sum(b_int[r] * z_used[r] for r in range(len(b_int)))
    D = Fraction(Dnum, den)
    out["dual_objective_D_exact_float"] = float(D)
    out["dual_objective_D_over_threshold11"] = float(Fraction(11) - D)
    out["exclusion_margin_minusD"] = float(-D)
    out["exact_certificate"] = bool(out["lambda_all_nonneg"] and out["all_dual_blocks_psd_exact"]
                                    and out["stationarity_exact"])
    return out


# ---------------------------------------------------------------------------
# Hand-verified exact rational fixture
# ---------------------------------------------------------------------------
def synthetic_exact_fixture():
    """Exact dual certificate for the 3x3 correlation SDP (pure Fractions).

    Primal: max x01 + 3/10 x02 + 1/5 x12 s.t. M(x) >= 0.
    Dual Z = (1/20)[[13,-10,-3],[-10,12,-2],[-3,-2,5]].
    """
    Z = [[Fraction(13, 20), Fraction(-1, 2), Fraction(-3, 20)],
         [Fraction(-1, 2), Fraction(3, 5), Fraction(-1, 10)],
         [Fraction(-3, 20), Fraction(-1, 10), Fraction(1, 4)]]
    # exact PSD via Q2 LDL (all entries rational -> b=0)
    res = ldlt_psd_q2([[Q2(Z[i][j]) for j in range(3)] for i in range(3)])
    # stationarity c_k = -Tr(Z M_k) = -2 Z_ij
    w = [Fraction(1), Fraction(3, 10), Fraction(1, 5)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    stat = [-2 * Z[i][j] for (i, j) in pairs]
    D = sum(Z[i][i] for i in range(3))  # Tr(Z * I)
    primal = sum(w)
    return {"Z": [[str(v) for v in row] for row in Z], "psd": res["psd"],
            "pivots": res["pivots"], "n_zero_pivots": res["n_zero_pivots"],
            "stationarity_exact": all(stat[k] == w[k] for k in range(3)),
            "dual_objective": str(D), "primal_value": str(primal),
            "strong_duality_exact": bool(res["psd"] and all(stat[k] == w[k] for k in range(3)) and D == primal),
            "manifest_margin_11_minus_D": float(Fraction(11) - D),
            "exclusion_margin_0_minus_D": float(-D),
            "note": "exact hand certificate; no solver trust.  Demonstrates the target output format of "
                    "check_conic_dual when stationarity_exact=True and PSD/diagonal/lambda checks pass."}


if __name__ == "__main__":
    import json
    print(json.dumps({"synthetic_exact_fixture": synthetic_exact_fixture()}, indent=1, default=str))
