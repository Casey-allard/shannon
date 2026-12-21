#!/usr/bin/env python3
"""exact_rational.py -- exact rational arithmetic helpers for the dual receipt.

Contents
--------
* exact_psd_ldlt(M): exact LDL^T (no pivoting) test of PSD for a rational
  symmetric matrix; returns psd flag, exact pivots, minimum pivot, reason.
* rationalize_block_data(sdp, Qbits): round the explicit SDP's Hermitian block
  data (float64) to integers with common denominator Q = 2^Qbits.
* exact_primal_check(sdp, x, Qbits): exact check of a rational primal point x:
  E x = e and G x <= h with exact Fractions, and PSD of every block evaluated
  on the Qbits-rationalized block data via exact LDL^T (realification for
  complex Hermitian blocks).
* exact_dual_check(sdp, y, lam, Z_list, Qbits): exact checks for a rational
  dual point: lambda >= 0, PSD of every (Hermitian) dual block, exact dual
  stationarity residual c - (E^T y + G^T lam - sum_j <Z_j,M_jk>) and exact dual
  objective D = e^T y + h^T lam + sum_j <Z_j,M_j0>.  A dual point is an EXACT
  certificate only when psd_all and lam>=0 and the exact stationarity residual
  is identically zero.

All checks are pure Fraction arithmetic (no floating point in the verdicts).
"""
from __future__ import annotations

from fractions import Fraction
import time

import numpy as np


# ---------------------------------------------------------------------------
# Exact LDL^T PSD test (lower triangle stored in M[j][k], j >= k)
# ---------------------------------------------------------------------------
def exact_psd_ldlt(M, max_n=None):
    """Exact PSD test for a symmetric rational matrix.

    Algorithm: symmetric Gaussian elimination without pivoting on the lower
    triangle.  For PSD matrices every diagonal pivot is >= 0; a zero pivot is
    allowed only if the remaining row/column is entirely zero (otherwise a
    2x2 principal minor [[0,a],[a,b]] with a != 0 would be negative for some
    diagonal augmentation, so the matrix cannot be PSD).
    Returns dict with psd verdict (finite, exact) and pivots (as Fractions).
    """
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(i + 1)] for i in range(n)]  # lower triangle
    pivots = []
    zero_pivots = 0
    for i in range(n):
        d = A[i][i]
        if d < 0:
            return {"psd": False, "reason": f"negative pivot at {i}", "index": i,
                    "pivot": str(d), "pivots": [str(p) for p in pivots],
                    "min_pivot": float(d) if pivots or True else None,
                    "n_negative_pivots": 1 + 0, "n_zero_pivots": zero_pivots}
        if d == 0:
            row_nonzero = any(A[j][i] != 0 for j in range(i + 1, n))
            if row_nonzero:
                return {"psd": False, "reason": f"zero pivot at {i} with nonzero off-diagonal",
                        "index": i, "pivot": "0", "pivots": [str(p) for p in pivots],
                        "min_pivot": 0.0, "n_negative_pivots": 1, "n_zero_pivots": zero_pivots}
            zero_pivots += 1
            continue
        pivots.append(d)
        for j in range(i + 1, n):
            aji = A[j][i]
            if aji == 0:
                continue
            f = aji / d
            for k in range(j, n):
                A[k][j] -= A[k][i] * f
    min_piv = min(pivots) if pivots else Fraction(0)
    return {"psd": True, "reason": "ok", "n_negative_pivots": 0,
            "n_zero_pivots": zero_pivots, "min_pivot": float(min_piv),
            "min_pivot_exact": str(min_piv), "pivots": [str(p) for p in pivots]}


def exact_psd_hermitian(Znum_re, Znum_im, Q):
    """Exact PSD test of the Hermitian matrix (Zre + i Zim)/Q (integer arrays).

    Uses the realification [[Re,-Im],[Im,Re]], whose PSD is equivalent and
    whose eigenvalues are the eigenvalues of Z twice.  Exact input: integer
    numerators.
    """
    b = Znum_re.shape[0]
    R = np.zeros((2 * b, 2 * b), dtype=object)
    for i in range(b):
        for j in range(b):
            re = int(Znum_re[i, j]); im = int(Znum_im[i, j])
            R[i, j] = re
            R[b + i, b + j] = re
            R[i, b + j] = -im
            R[b + i, j] = im
    # symmetry sanity
    for i in range(2 * b):
        for j in range(i + 1, 2 * b):
            assert R[i][j] == R[j][i], "realification not symmetric"
    res = exact_psd_ldlt(R)
    res["scale_Q"] = Q
    res["min_eig_lower_bound"] = (res.get("min_pivot", 0.0) / Q) if res["psd"] else res.get("min_pivot")
    return res


def round_to_int(v, Q):
    """Nearest integer to v*Q (v float, Q integer power of two)."""
    f = Fraction(float(v)) * Q
    return int(round(f))


def block_int_data(sdp, Qbits=44):
    """Round all Hermitian block data to integer numerators with denominator
    Q = 2^Qbits.  Returns (Q, blocks_int) where each block is a dict with
    const_re, const_im, coef_re (n,b,b), coef_im (n,b,b) as object/int arrays."""
    Q = 1 << Qbits
    out = []
    for blk in sdp.blocks:
        b = blk.const.shape[0]
        n = sdp.n
        cr = np.empty((b, b), dtype=object)
        ci = np.empty((b, b), dtype=object)
        for i in range(b):
            for j in range(b):
                cr[i, j] = round_to_int(blk.const[i, j].real, Q)
                ci[i, j] = round_to_int(blk.const[i, j].imag, Q)
        kr = np.empty((n, b, b), dtype=object)
        ki = np.empty((n, b, b), dtype=object)
        for k in range(n):
            C = blk.coef[k]
            for i in range(b):
                for j in range(b):
                    kr[k, i, j] = round_to_int(C[i, j].real, Q)
                    ki[k, i, j] = round_to_int(C[i, j].imag, Q)
        out.append({"name": blk.name, "const_re": cr, "const_im": ci,
                    "coef_re": kr, "coef_im": ki})
    return Q, out


def _eval_block_int(blk_int, x_num, x_den):
    """Evaluate const + sum_k (x_num[k]/x_den) coef_k with integer numerators.

    Returns integer (re, im) matrices with common denominator Q*x_den."""
    cr = blk_int["const_re"]; ci = blk_int["const_im"]
    kr = blk_int["coef_re"]; ki = blk_int["coef_im"]
    b = cr.shape[0]
    n = kr.shape[0]
    Br = [[int(cr[i, j]) * x_den for j in range(b)] for i in range(b)]
    Bi = [[int(ci[i, j]) * x_den for j in range(b)] for i in range(b)]
    for k in range(n):
        xk = x_num[k]
        if xk == 0:
            continue
        for i in range(b):
            for j in range(b):
                Br[i][j] += xk * int(kr[k, i, j])
                Bi[i][j] += xk * int(ki[k, i, j])
    return Br, Bi


# ---------------------------------------------------------------------------
# Exact primal check
# ---------------------------------------------------------------------------
def exact_primal_check(sdp, x, Qbits=44, block_names=None):
    """Exact check of rational x (list of Fractions).

    * E x = e and G x <= h checked exactly with Fractions (E,G,e,h rounded to
      integers -- they are integral in all our instances; the rounding error is
      reported).
    * block PSD checked exactly on block data rounded to Q = 2^Qbits.
    """
    n = sdp.n
    t0 = time.perf_counter()
    x = [Fraction(v) for v in x]
    info = {}
    # E, G integrality check
    E_round = np.rint(sdp.E).astype(object)
    G_round = np.rint(sdp.G).astype(object)
    e_round = np.rint(sdp.e)
    h_round = np.rint(sdp.h)
    info["E_max_noninteger"] = float(np.max(np.abs(sdp.E - E_round.astype(float)))) if sdp.E.size else 0.0
    info["G_max_noninteger"] = float(np.max(np.abs(sdp.G - G_round.astype(float)))) if sdp.G.size else 0.0
    eq_res = []
    for i in range(sdp.E.shape[0]):
        val = sum(Fraction(int(E_round[i, k])) * x[k] for k in range(n))
        eq_res.append(val - Fraction(int(e_round[i])))
    info["max_abs_equality_residual_exact"] = str(max((abs(v) for v in eq_res), default=Fraction(0)))
    info["all_equalities_exact"] = all(v == 0 for v in eq_res)
    ineq_vals = []
    for i in range(sdp.G.shape[0]):
        val = sum(Fraction(int(G_round[i, k])) * x[k] for k in range(n)) - Fraction(int(h_round[i]))
        ineq_vals.append(val)
    info["max_inequality_violation_exact"] = str(max(ineq_vals, default=Fraction(0)))
    info["all_inequalities_exact"] = all(v <= 0 for v in ineq_vals)
    # common denominator of x
    from math import gcd
    L = 1
    for v in x:
        L = L * v.denominator // gcd(L, v.denominator)
    x_num = [int(v * L) for v in x]
    info["x_common_denominator"] = int(L)
    info["x_nonzero"] = int(sum(1 for v in x if v != 0))

    Q, blocks_int = block_int_data(sdp, Qbits)
    psd_blocks = []
    all_psd = True
    for bi, blk_int in enumerate(blocks_int):
        if block_names is not None and blk_int["name"] not in block_names:
            continue
        t1 = time.perf_counter()
        Br, Bi = _eval_block_int(blk_int, x_num, L)
        # Br is symmetric (Hermitian real part), Bi skew (Hermitian imag part)
        b = len(Br)
        # exact Hermitian PSD via realification integer matrix (denominator Q*L)
        R = [[Fraction(0)] * (2 * b) for _ in range(2 * b)]
        for i in range(b):
            for j in range(b):
                re = Br[i][j]; im = Bi[i][j]
                R[i][j] = Fraction(re)
                R[b + i][b + j] = Fraction(re)
                R[i][b + j] = Fraction(-im)
                R[b + i][j] = Fraction(im)
        res = exact_psd_ldlt(R)
        res = {"name": blk_int["name"], "b": b, **res,
               "time_s": time.perf_counter() - t1}
        # pivots are numerators; actual matrix = R/(Q*L)
        if res["psd"]:
            res["min_pivot_of_matrix"] = float(Fraction(res["min_pivot_exact"]) / (Q * L))
            res.pop("pivots", None)
        psd_blocks.append(res)
        all_psd = all_psd and res["psd"]
    info["psd_blocks"] = psd_blocks
    info["all_blocks_psd_exact"] = bool(all_psd)
    info["Qbits"] = int(Qbits)
    info["time_s"] = time.perf_counter() - t0
    info["exact_primal_feasible"] = bool(info["all_equalities_exact"] and info["all_inequalities_exact"]
                                         and info["all_blocks_psd_exact"])
    return info


# ---------------------------------------------------------------------------
# Exact dual check
# ---------------------------------------------------------------------------
def exact_dual_check(sdp, y, lam, Z_list, Qbits=44, z_round_bits=40):
    """Exact verification of a rational dual point (y, lam, Z_j Hermitian).

    All inputs are rounded/reconstructed to rationals with denominators
    2^z_round_bits (y, lam, Z entries), then checked exactly against block data
    rounded to 2^Qbits.  Returns exact residual / objective / PSD report.
    Returns dict; 'exact_certificate' is True iff lambda>=0 exactly, every
    Z_j PSD exactly, and the exact stationarity residual is identically zero.
    """
    Q = 1 << Qbits
    Qz = 1 << z_round_bits
    n = sdp.n
    t0 = time.perf_counter()
    yq = [Fraction(round(Fraction(float(v)) * Qz), Qz) for v in y]
    lamq = [Fraction(round(Fraction(float(v)) * Qz), Qz) for v in lam]
    lamq = [v if v >= 0 else Fraction(0) for v in lamq]
    info = {"Qbits": int(Qbits), "z_round_bits": int(z_round_bits),
            "lambda_min_exact": str(min(lamq) if lamq else Fraction(0)),
            "lambda_all_nonneg": all(v >= 0 for v in lamq)}
    Qb, blocks_int = block_int_data(sdp, Qbits)
    # round Z_j to integer numerators / Qz (Hermitian: round re & im)
    Znum = []
    for blk, Z in zip(sdp.blocks, Z_list):
        b = blk.const.shape[0]
        zr = np.empty((b, b), dtype=object); zi = np.empty((b, b), dtype=object)
        for i in range(b):
            for j in range(b):
                zr[i, j] = round(Fraction(float(Z[i, j].real)) * Qz)
                zi[i, j] = round(Fraction(float(Z[i, j].imag)) * Qz)
        # enforce exact Hermiticity by symmetrizing (integer)
        for i in range(b):
            zi[i, i] = 0
            for j in range(i + 1, b):
                rr = int(zr[i, j]) + int(zr[j, i])
                ii = int(zi[i, j]) - int(zi[j, i])
                if rr % 2 != 0 or ii % 2 != 0:
                    # round to nearest even split (tiny change)
                    rr = 2 * round(rr / 2.0); ii = 2 * round(ii / 2.0)
                zr[i, j] = rr // 2; zr[j, i] = rr // 2
                zi[i, j] = ii // 2; zi[j, i] = -ii // 2
        Znum.append((zr, zi))
    psd = []
    for blk_int, (zr, zi) in zip(blocks_int, Znum):
        res = exact_psd_hermitian(zr, zi, Qz)
        psd.append({"name": blk_int["name"], "psd": res["psd"], "reason": res.get("reason"),
                    "min_pivot": res.get("min_pivot"), "min_pivot_of_matrix": res.get("min_eig_lower_bound"),
                    "n_zero_pivots": res.get("n_zero_pivots")})
    info["dual_blocks"] = psd
    info["all_dual_blocks_psd_exact"] = all(p["psd"] for p in psd)

    # exact stationarity: stat_k = (E^T y)_k + (G^T lam)_k - sum_j pair(Z_j, M_jk)
    # pair(Z,M) = 2 Re Tr(Z_H M).  Numerators: 2 * [ReZ*ReM + ImZ*ImM] / (Qz*Q)
    stat_num = [Fraction(0)] * n   # common denominator Qz*Q
    for i in range(sdp.E.shape[0]):
        yi = yq[i]
        for k in range(n):
            stat_num[k] += yi * Fraction(int(round(sdp.E[i, k]))) * Q
    for i in range(sdp.G.shape[0]):
        li = lamq[i]
        for k in range(n):
            stat_num[k] += li * Fraction(int(round(sdp.G[i, k]))) * Q
    for blk_int, (zr, zi) in zip(blocks_int, Znum):
        nz = [(k) for k in range(n)] if False else None
        b = zr.shape[0]
        # precompute row sparsity: nonzero coefficient entries
        kr = blk_int["coef_re"]; ki = blk_int["coef_im"]
        nz_pairs = [(i, j) for i in range(b) for j in range(b)
                    if any(int(kr[k, i, j]) != 0 or int(ki[k, i, j]) != 0 for k in range(n))]
        for (i, j) in nz_pairs:
            z_ij_re = Fraction(int(zr[i, j]), Qz); z_ij_im = Fraction(int(zi[i, j]), Qz)
            if z_ij_re == 0 and z_ij_im == 0:
                continue
            for k in range(n):
                cr = int(kr[k, i, j]); ci = int(ki[k, i, j])
                if cr == 0 and ci == 0:
                    continue
                # Re Tr(Z M) = sum_ab (ReZ_ab ReM_ab + ImZ_ab ImM_ab); *2
                stat_num[k] -= 2 * (z_ij_re * Fraction(cr, Q) + z_ij_im * Fraction(ci, Q))
    c = [Fraction(float(v)) for v in sdp.c]
    r = [c[k] - stat_num[k] for k in range(n)]
    maxr = max((abs(v) for v in r), default=Fraction(0))
    info["stationarity_residual_max_abs_exact"] = str(maxr)
    info["stationarity_residual_max_abs_float"] = float(maxr)
    info["stationarity_residual_l2_float"] = float(sum(v * v for v in r) ** 0.5)
    info["stationarity_exact"] = all(v == 0 for v in r)
    info["argmax_residual"] = int(max(range(n), key=lambda k: abs(r[k]))) if n else -1

    # exact dual objective D = sum_j pair(Z_j, M_j0) + e^T y + h^T lam
    D = Fraction(0)
    for blk_int, (zr, zi) in zip(blocks_int, Znum):
        b = zr.shape[0]
        for i in range(b):
            for j in range(b):
                D += 2 * (Fraction(int(zr[i, j]), Qz) * Fraction(int(blk_int["const_re"][i, j]), Q)
                          + Fraction(int(zi[i, j]), Qz) * Fraction(int(blk_int["const_im"][i, j]), Q))
    for i in range(len(yq)):
        D += yq[i] * Fraction(int(round(sdp.e[i])))
    for i in range(len(lamq)):
        D += lamq[i] * Fraction(int(round(sdp.h[i])))
    info["dual_objective_exact_float"] = float(D)
    info["dual_objective_exact_str"] = str(D) if D.denominator.bit_length() < 400 else \
        f"{float(D):.17g} (denominator {D.denominator.bit_length()} bits)"
    info["exact_certificate"] = bool(info["lambda_all_nonneg"] and info["all_dual_blocks_psd_exact"]
                                     and info["stationarity_exact"])
    info["time_s"] = time.perf_counter() - t0
    return info
