#!/usr/bin/env python3
"""farkas_formulation.py -- direct m=11 feasibility / homogeneous Farkas SDP.

Agent qd-p1-w06 (Pod 1, quantum upper alpha*(C7^2) <= 10).
Campaign: 2026-12-21_144agent-quantum-decision-and-d10-breakthrough
Tree tree-a7e8c2de89848c9d, shared task task-35.

This module is the reference formulation + small-dimension exact/float test
harness for the direct (objective-free) m=11 conic feasibility problem.

Conventions (fixed everywhere in this file)
-------------------------------------------
A reduced affine SDP in the variables x in R^n is

    E x = f,                    (me equality rows)
    G x >= h,                   (mi inequality rows)
    B_k(x) := B_{k,0} + sum_i x_i B_{k,i} >= 0,   k=1..K
    c^T x = 1                   (only in the direct homogenized problem)

with symmetric real matrices B_{k,i} of order d_k.  The *homogenized cone*
introduces tau = tau(1) and the lifted variables xi = (x, tau) in R^{n+1}:

    E x - f tau = 0,
    G x - h tau >= 0,
    tau B_{k,0} + sum_i x_i B_{k,i} >= 0,
    c^T x = 1.

The homogeneous constraints alone define a convex cone C.  For the C7^2
degree-4 K-lift, every genuine m-message protocol gives a point of C with
p = c^T x = tau(A_i^u) > 0, and conversely a point of C with c^T x > 0 scales
to one with c^T x = 1.  Hence exclusion of m=11 is exactly C ∩ {c^T x = 1}
= empty.

Standard conic form used by CLARABEL
------------------------------------
    A z + s = b,    s in K = {0}^{m0} x R_+^{m1} x S_+^{d_1} x ... x S_+^{d_K}.

For the direct homogenized problem z = (x, tau), b has a single nonzero entry
b_norm = 1 on the normalization row, and the PSD rows use the upper-triangle
row-major svec convention

    svec(M) = (M_ii for i=0..d-1; sqrt(2) M_ij for i<j in row-major order)

so that svec(M)^T svec(N) = Tr(M N).  This is the convention used by the
prior w06 export and by CLARABEL's PSDTriangleConeT(d).

Homogeneous Farkas alternative
-------------------------------
For A z + s = b, s in K, a certificate of infeasibility is

    Y = (y_zero, lambda, Z_1,...,Z_K) in K^*,
    lambda >= 0, Z_k >= 0,
    A^T Y = 0,
    b^T Y < 0.

For the direct problem b^T Y is exactly y_N, the multiplier of the
normalization row c^T x = 1.  Normalizing y_N = -1 gives the exact rational
certificate check (b^TY = -1 < 0).  A non-strict ray y_N = 0 proves nothing.

The original max-p dual (objective c^T x) has variables y^o = (y_E, lambda, Z)
with

    E^T y_E - G^T lambda - sum_k Tr(Z_k B_{k,i}) = c_i   for every i,
    D := f^T y_E - h^T lambda + sum_k Tr(Z_k B_{k,0}) >= 0.

A direct homogeneous Farkas certificate (y_E, y_N, lambda, Z), y_N < 0,
maps to the max-c dual by dividing by nu = -y_N > 0; then D = 0 exactly.
Conversely a max-c dual with D = 0 maps to a direct Farkas certificate with
y_N = -1.  No max-p objective is used in the direct proof.

Exactness
---------
Two parallel representations are supported:
  * AffineSDP / ConicProblem: float/sparse, CLARABEL bridge, fast for large
    reduced matrices (e.g. the 4,957-variable w06 export).
  * ExactReducedSDP: Fraction matrices and exact LDL^T PSD test, used by the
    small-dimension self-tests to verify the Farkas identities symbolically
    (exact rational arithmetic, no floating-point tolerance).

Production certificates must be rational/interval checked: a CLARABEL dual is
only a locator.  See FARKAS_SPEC.md.
"""
from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path
from typing import Any, Iterable, Sequence

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

try:  # optional: exact/rational selftests work without CLARABEL
    import clarabel  # type: ignore
except Exception:  # pragma: no cover
    clarabel = None


# ===========================================================================
# 1. Exact rational arithmetic helpers
# ===========================================================================
def frac(v: Any) -> Fraction:
    """Exact conversion to Fraction (accepts int/Fraction/str; not float)."""
    if isinstance(v, Fraction):
        return v
    if isinstance(v, (int, np.integer)):
        return Fraction(int(v))
    if isinstance(v, str):
        return Fraction(v)
    if isinstance(v, (float, np.floating)):
        # Caller should rationalize explicitly; make that visible.
        if not math.isfinite(float(v)):
            raise ValueError("cannot convert non-finite float to Fraction")
        return Fraction(float(v)).limit_denominator(10**12)
    return Fraction(v)


def exact_matrix(M: Sequence[Sequence[Any]]) -> list[list[Fraction]]:
    return [[frac(v) for v in row] for row in M]


def exact_vec(v: Sequence[Any]) -> list[Fraction]:
    return [frac(x) for x in v]


def exact_zeros(r: int, c: int) -> list[list[Fraction]]:
    return [[Fraction(0) for _ in range(c)] for _ in range(r)]


def exact_trace(A: Sequence[Sequence[Fraction]], B: Sequence[Sequence[Fraction]]) -> Fraction:
    return sum((A[i][j] * B[j][i] for i in range(len(A)) for j in range(len(A[0]))), Fraction(0))


def exact_ldlt_psd(M: Sequence[Sequence[Fraction]]) -> dict[str, Any]:
    """Exact PSD verdict for a symmetric matrix over Q (no square roots).

    Returns {psd, reason, pivots (float), zero_pivots}.  A zero pivot with a
    nonzero remaining column proves indefiniteness for a PSD matrix; if the
    pivot is zero and the row is zero we skip it.
    """
    n = len(M)
    if n == 0:
        return {"psd": True, "reason": "0x0", "pivots": [], "zero_pivots": 0}
    for i in range(n):
        if len(M[i]) != n:
            raise ValueError("matrix not square")
        for j in range(n):
            if M[i][j] != M[j][i]:
                raise ValueError("exact_ldlt_psd requires a symmetric matrix")
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    pivots: list[Fraction] = []
    zero = 0
    for i in range(n):
        d = A[i][i]
        if d < 0:
            return {"psd": False, "reason": f"negative pivot {i}: {d}", "pivots": [float(p) for p in pivots],
                    "zero_pivots": zero}
        if d == 0:
            if any(A[j][i] != 0 for j in range(i + 1, n)):
                return {"psd": False, "reason": f"zero pivot {i} with nonzero off-diagonal",
                        "pivots": [float(p) for p in pivots], "zero_pivots": zero}
            zero += 1
            continue
        pivots.append(d)
        for j in range(i + 1, n):
            if A[j][i] == 0:
                continue
            f = A[j][i] / d
            for k in range(j, n):
                A[k][j] = A[k][j] - A[k][i] * f
    return {"psd": True, "reason": "ok", "pivots": [float(p) for p in pivots],
            "zero_pivots": zero, "min_pivot": float(min(pivots)) if pivots else 0.0}


def rationalize_float(v: float, denom: int = 1 << 20) -> Fraction:
    """Round a float to a rational with denominator denom (for demo rounding)."""
    return Fraction(int(round(float(v) * denom)), denom)


# ===========================================================================
# 2. Exact reduced SDP (Fraction data) + exact Farkas checks
# ===========================================================================
@dataclass
class ExactPSDBlock:
    label: str
    d: int
    B0: list[list[Fraction]]
    B: list[list[list[Fraction]] | None]  # B[i] is d x d coefficient of x_i or None for zero

    def __post_init__(self) -> None:
        if len(self.B0) != self.d or any(len(r) != self.d for r in self.B0):
            raise ValueError(f"block {self.label}: B0 is not {self.d}x{self.d}")

    def coeff(self, i: int, n: int) -> list[list[Fraction]]:
        if i >= len(self.B) or self.B[i] is None:
            return exact_zeros(self.d, self.d)
        return self.B[i]  # type: ignore[return-value]


@dataclass
class ExactReducedSDP:
    """Exact rational version of the reduced affine SDP.

    E x = f, G x >= h, B_k(x) = B_{k,0} + sum_i x_i B_{k,i} >= 0,
    and normalization c^T x = 1 for the direct homogenized problem.
    """

    n: int
    E: list[list[Fraction]] = field(default_factory=list)
    f: list[Fraction] = field(default_factory=list)
    G: list[list[Fraction]] = field(default_factory=list)
    h: list[Fraction] = field(default_factory=list)
    blocks: list[ExactPSDBlock] = field(default_factory=list)
    c: list[Fraction] = field(default_factory=list)
    meta: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        me = len(self.f)
        if self.E and len(self.E) != me:
            raise ValueError("E row count != len(f)")
        for row in self.E:
            if len(row) != self.n:
                raise ValueError("E column count != n")
        mi = len(self.h)
        if self.G and len(self.G) != mi:
            raise ValueError("G row count != len(h)")
        for row in self.G:
            if len(row) != self.n:
                raise ValueError("G column count != n")
        for blk in self.blocks:
            if len(blk.B) != self.n and len(blk.B) != 0:
                # allow shorter list, missing coefficients treated as zero
                if len(blk.B) > self.n:
                    raise ValueError(f"block {blk.label}: too many coefficient matrices")
        if not self.c:
            self.c = [Fraction(0) for _ in range(self.n)]
        if len(self.c) != self.n:
            raise ValueError("c length != n")

    # -- algebra helpers ---------------------------------------------------
    def block_coeff(self, blk: ExactPSDBlock, i: int) -> list[list[Fraction]]:
        if i < len(blk.B) and blk.B[i] is not None:
            return blk.B[i]  # type: ignore[return-value]
        return exact_zeros(blk.d, blk.d)

    def raw_farkas_margin(self, y_E: list[Fraction], lam: list[Fraction],
                          Zs: list[list[list[Fraction]]]) -> Fraction:
        val = sum((self.f[r] * y_E[r] for r in range(len(self.f))), Fraction(0))
        val -= sum((self.h[r] * lam[r] for r in range(len(self.h))), Fraction(0))
        for blk, Z in zip(self.blocks, Zs):
            val += exact_trace(Z, blk.B0)
        return val

    def raw_stationarity(self, y_E: list[Fraction], lam: list[Fraction],
                         Zs: list[list[list[Fraction]]]) -> list[Fraction]:
        out = [Fraction(0) for _ in range(self.n)]
        for i in range(self.n):
            s = Fraction(0)
            for r in range(len(self.f)):
                s += self.E[r][i] * y_E[r]
            for r in range(len(self.h)):
                s -= self.G[r][i] * lam[r]
            for blk, Z in zip(self.blocks, Zs):
                s -= exact_trace(Z, self.block_coeff(blk, i))
            out[i] = s
        return out

    def direct_stationarity_x(self, y_E: list[Fraction], y_N: Fraction,
                              lam: list[Fraction],
                              Zs: list[list[list[Fraction]]]) -> list[Fraction]:
        raw = self.raw_stationarity(y_E, lam, Zs)
        return [raw[i] + y_N * self.c[i] for i in range(self.n)]

    def direct_stationarity_tau(self, y_E: list[Fraction], lam: list[Fraction],
                                Zs: list[list[list[Fraction]]]) -> Fraction:
        val = -sum((self.f[r] * y_E[r] for r in range(len(self.f))), Fraction(0))
        val += sum((self.h[r] * lam[r] for r in range(len(self.h))), Fraction(0))
        for blk, Z in zip(self.blocks, Zs):
            val -= exact_trace(Z, blk.B0)
        return val

    def direct_farkas_margin(self, y_N: Fraction) -> Fraction:
        return y_N  # b has a single 1 on the normalization row

    # -- exact primal checks ----------------------------------------------
    def check_primal_exact(self, x: Sequence[Any], tau: Any = 1, homogenized: bool = False) -> dict[str, Any]:
        xv = exact_vec(x)
        tv = frac(tau)
        if len(xv) != self.n:
            raise ValueError("x length != n")
        if homogenized:
            eq_res = [sum((self.E[r][i] * xv[i] for i in range(self.n)), Fraction(0)) - self.f[r] * tv
                      for r in range(len(self.f))]
            ineq_res = [sum((self.G[r][i] * xv[i] for i in range(self.n)), Fraction(0)) - self.h[r] * tv
                        for r in range(len(self.h))]
            norm_res = sum((self.c[i] * xv[i] for i in range(self.n)), Fraction(0)) - Fraction(1)
        else:
            eq_res = [sum((self.E[r][i] * xv[i] for i in range(self.n)), Fraction(0)) - self.f[r]
                      for r in range(len(self.f))]
            ineq_res = [sum((self.G[r][i] * xv[i] for i in range(self.n)), Fraction(0)) - self.h[r]
                        for r in range(len(self.h))]
            norm_res = None
        psd = []
        for blk in self.blocks:
            M = [[blk.B0[i][j] + sum((self.block_coeff(blk, k)[i][j] * xv[k] for k in range(self.n)), Fraction(0))
                   for j in range(blk.d)] for i in range(blk.d)]
            if homogenized:
                # multiply all coefficient parts by tv?  The homogeneous block is
                # tau B0 + sum x_i B_i, so subtract (tau-1) B0.
                M = [[blk.B0[i][j] * tv + sum((self.block_coeff(blk, k)[i][j] * xv[k] for k in range(self.n)), Fraction(0))
                      for j in range(blk.d)] for i in range(blk.d)]
            res = exact_ldlt_psd(M)
            psd.append({"label": blk.label, "psd": res["psd"], "reason": res["reason"],
                        "min_pivot": res.get("min_pivot")})
        feasible = (all(v == 0 for v in eq_res) and all(v >= 0 for v in ineq_res)
                    and (norm_res is None or norm_res == 0) and all(p["psd"] for p in psd))
        return {"feasible": bool(feasible), "eq_residuals": [str(v) for v in eq_res],
                "ineq_slacks": [str(v) for v in ineq_res],
                "norm_residual": None if norm_res is None else str(norm_res),
                "psd": psd}


def check_exact_raw_farkas(
    prob: ExactReducedSDP,
    y_E: Sequence[Any],
    lam: Sequence[Any],
    Zs: Sequence[Sequence[Sequence[Any]]],
) -> dict[str, Any]:
    """Exact check of the affine Farkas dual for the raw (non-homogenized) system."""
    yv, lv = exact_vec(y_E), exact_vec(lam)
    Zv = [exact_matrix(Z) for Z in Zs]
    if len(yv) != len(prob.f):
        raise ValueError("y_E length != me")
    if len(lv) != len(prob.h):
        raise ValueError("lam length != mi")
    if len(Zv) != len(prob.blocks):
        raise ValueError("number of Z blocks != number of PSD blocks")
    lam_nonneg = all(v >= 0 for v in lv)
    psd = []
    for blk, Z in zip(prob.blocks, Zv):
        if len(Z) != blk.d or any(len(row) != blk.d for row in Z):
            raise ValueError(f"block {blk.label}: Z shape mismatch")
        r = exact_ldlt_psd(Z)
        psd.append({"label": blk.label, "psd": r["psd"], "reason": r["reason"]})
    stat = prob.raw_stationarity(yv, lv, Zv)
    margin = prob.raw_farkas_margin(yv, lv, Zv)
    verdict = bool(lam_nonneg and all(p["psd"] for p in psd) and all(v == 0 for v in stat) and margin < 0)
    return {
        "mode": "raw_affine",
        "lambda_all_nonneg": lam_nonneg,
        "psd_blocks": psd,
        "stationarity_max_abs": str(max((abs(v) for v in stat), default=Fraction(0))),
        "stationarity_residuals": [str(v) for v in stat],
        "margin_bTy": str(margin),
        "margin_bTy_float": float(margin),
        "strict_margin": bool(margin < 0),
        "verdict": verdict,
    }


def check_exact_direct_farkas(
    prob: ExactReducedSDP,
    y_E: Sequence[Any],
    y_N: Any,
    lam: Sequence[Any],
    Zs: Sequence[Sequence[Sequence[Any]]],
) -> dict[str, Any]:
    """Exact check of the homogeneous direct Farkas dual for z=(x,tau)."""
    yv, lv, yn = exact_vec(y_E), exact_vec(lam), frac(y_N)
    Zv = [exact_matrix(Z) for Z in Zs]
    if len(yv) != len(prob.f):
        raise ValueError("y_E length != me")
    if len(lv) != len(prob.h):
        raise ValueError("lam length != mi")
    if len(Zv) != len(prob.blocks):
        raise ValueError("number of Z blocks != number of PSD blocks")
    lam_nonneg = all(v >= 0 for v in lv)
    psd = []
    for blk, Z in zip(prob.blocks, Zv):
        if len(Z) != blk.d or any(len(row) != blk.d for row in Z):
            raise ValueError(f"block {blk.label}: Z shape mismatch")
        r = exact_ldlt_psd(Z)
        psd.append({"label": blk.label, "psd": r["psd"], "reason": r["reason"]})
    stat_x = prob.direct_stationarity_x(yv, yn, lv, Zv)
    stat_t = prob.direct_stationarity_tau(yv, lv, Zv)
    margin = prob.direct_farkas_margin(yn)
    verdict = bool(lam_nonneg and all(p["psd"] for p in psd)
                   and all(v == 0 for v in stat_x) and stat_t == 0 and margin < 0)
    return {
        "mode": "direct_homogenized",
        "lambda_all_nonneg": lam_nonneg,
        "psd_blocks": psd,
        "stationarity_x_max_abs": str(max((abs(v) for v in stat_x), default=Fraction(0))),
        "stationarity_x_residuals": [str(v) for v in stat_x],
        "stationarity_tau": str(stat_t),
        "margin_bTy": str(margin),
        "margin_bTy_float": float(margin),
        "strict_margin": bool(margin < 0),
        "verdict": verdict,
        "normalized_y_N_is_minus_one": bool(yn == -1),
    }


def direct_to_maxp_dual(prob: ExactReducedSDP, y_E: Sequence[Any], y_N: Any,
                        lam: Sequence[Any], Zs: Sequence[Sequence[Sequence[Any]]]) -> dict[str, Any]:
    """Map a direct homogeneous Farkas certificate to the max-c dual with D=0.

    Requires all exact checks to pass with y_N < 0.  Divides by nu=-y_N.
    """
    rec = check_exact_direct_farkas(prob, y_E, y_N, lam, Zs)
    if not rec["verdict"]:
        raise ValueError("not a valid strict direct Farkas certificate")
    nu = -frac(y_N)
    y_o = [frac(v) / nu for v in y_E]
    lam_o = [frac(v) / nu for v in lam]
    Z_o = [[[frac(v) / nu for v in row] for row in Z] for Z in Zs]
    stat_o = prob.raw_stationarity(y_o, lam_o, Z_o)  # must equal c
    D = prob.raw_farkas_margin(y_o, lam_o, Z_o)      # must be 0
    return {
        "nu": str(nu),
        "y_EQ": [str(v) for v in y_o],
        "lambda": [str(v) for v in lam_o],
        "Z": [[[str(v) for v in row] for row in Z] for Z in Z_o],
        "maxp_stationarity_equals_c": bool(all(stat_o[i] == prob.c[i] for i in range(prob.n))),
        "D_exact": str(D),
        "D_zero": bool(D == 0),
        "maxp_stationarity_residuals": [str(stat_o[i] - prob.c[i]) for i in range(prob.n)],
    }


def maxp_to_direct_farkas(prob: ExactReducedSDP, y_E: Sequence[Any], lam: Sequence[Any],
                          Zs: Sequence[Sequence[Sequence[Any]]]) -> dict[str, Any]:
    """Map a max-c dual with D=0 to a direct Farkas certificate with y_N=-1."""
    yv, lv = exact_vec(y_E), exact_vec(lam)
    Zv = [exact_matrix(Z) for Z in Zs]
    stat_o = prob.raw_stationarity(yv, lv, Zv)
    D = prob.raw_farkas_margin(yv, lv, Zv)
    if not all(stat_o[i] == prob.c[i] for i in range(prob.n)):
        raise ValueError("input is not max-c dual feasible")
    if D != 0:
        raise ValueError("max-c dual must have D=0 exactly for a direct exclusion")
    rec = check_exact_direct_farkas(prob, yv, Fraction(-1), lv, Zv)
    return {"y_E": [str(v) for v in yv], "y_N": "-1", "lambda": [str(v) for v in lv],
            "Z": [[[str(v) for v in row] for row in Z] for Z in Zv], "check": rec}


# ===========================================================================
# 3. Float / sparse reduced SDP and standard conic form
# ===========================================================================
def svec_from_matrix(M: np.ndarray) -> np.ndarray:
    """Upper-triangle row-major svec with sqrt(2) off-diagonal scaling."""
    d = M.shape[0]
    out = []
    for i in range(d):
        for j in range(i, d):
            out.append(M[i, j] * math.sqrt(2.0) if i != j else M[i, j])
    return np.asarray(out, dtype=float)


def unvec_svec(v: np.ndarray, d: int) -> np.ndarray:
    """Inverse of svec_from_matrix (reconstructs a full symmetric matrix)."""
    M = np.zeros((d, d), dtype=float)
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / math.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def svec_from_matrix_fraction(M: Sequence[Sequence[Any]]) -> np.ndarray:
    """Float svec for a rational matrix (off-diagonals contain sqrt(2))."""
    d = len(M)
    out = []
    for i in range(d):
        for j in range(i, d):
            out.append(float(M[i][j]) * math.sqrt(2.0) if i != j else float(M[i][j]))
    return np.asarray(out, dtype=float)


@dataclass
class PSDBlockFloat:
    label: str
    d: int
    svec0: np.ndarray                 # length m=d(d+1)/2
    svec_coeff: sp.spmatrix           # shape (m, n); svec(B(x)) = svec0 + svec_coeff @ x

    @property
    def m(self) -> int:
        return self.d * (self.d + 1) // 2

    def matrix_at(self, x: np.ndarray) -> np.ndarray:
        return unvec_svec(self.svec0 + self.svec_coeff @ x, self.d)


def psd_block_from_full(label: str, B0: np.ndarray, B_list: Sequence[np.ndarray]) -> PSDBlockFloat:
    """Build a PSDBlockFloat from full symmetric coefficient matrices B0, B_i."""
    B0 = np.asarray(B0, dtype=float)
    d = B0.shape[0]
    B_list = [np.asarray(B, dtype=float) for B in B_list]
    m = d * (d + 1) // 2
    svec0 = svec_from_matrix(B0)
    # columns are svec(B_i) for each variable, sparse construction
    cols = []
    for B in B_list:
        cols.append(svec_from_matrix(B))
    if cols:
        coeff = np.stack(cols, axis=1)
    else:
        coeff = np.zeros((m, 0))
    return PSDBlockFloat(label=label, d=d, svec0=svec0, svec_coeff=sp.csc_matrix(coeff))


@dataclass
class AffineSDP:
    """Reduced affine SDP in float/sparse form (interface for w07/w08/w17).

    E x = f, G x >= h, svec(B_k(x)) = svec0_k + svec_coeff_k @ x >= 0,
    normalization c^T x = 1 for the direct homogenized problem.
    """

    n: int
    E: sp.spmatrix
    f: np.ndarray
    G: sp.spmatrix
    h: np.ndarray
    psd_blocks: list[PSDBlockFloat]
    c: np.ndarray
    meta: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.E = sp.csr_matrix(self.E, dtype=float).reshape((len(self.f), self.n))
        self.G = sp.csr_matrix(self.G, dtype=float).reshape((len(self.h), self.n))
        self.f = np.asarray(self.f, dtype=float).ravel()
        self.h = np.asarray(self.h, dtype=float).ravel()
        self.c = np.asarray(self.c, dtype=float).ravel()
        if len(self.c) != self.n:
            raise ValueError("c length != n")
        for blk in self.psd_blocks:
            if blk.svec_coeff.shape != (blk.m, self.n):
                raise ValueError(f"block {blk.label}: svec_coeff shape mismatch")

    # -- standard conic form ------------------------------------------------
    def raw_conic(self) -> "ConicProblem":
        """Raw system E x=f, G x>=h, B_k(x)>=0 (no homogenization)."""
        me, mi = self.f.shape[0], self.h.shape[0]
        A_parts = [self.E, -self.G]
        zero_dim = me
        nonneg_dim = mi
        psd_slices = []
        row = me + mi
        blocks_A = [-blk.svec_coeff for blk in self.psd_blocks]
        blocks_b = [blk.svec0 for blk in self.psd_blocks]
        for blk in self.psd_blocks:
            psd_slices.append({"start": row, "count": blk.m, "d": blk.d, "label": blk.label})
            row += blk.m
        A = sp.vstack(A_parts + blocks_A, format="csc")
        b = np.concatenate([self.f, -self.h] + blocks_b)
        return ConicProblem(n=self.n, A=A, b=b, zero_dim=zero_dim, nonneg_dim=nonneg_dim,
                            psd_slices=psd_slices,
                            meta={"kind": "raw", "n_eq": me, "n_orig": self.n,
                                  "source_meta": self.meta})

    def direct_conic(self) -> "ConicProblem":
        """Homogenized direct system in variables z=(x,tau), normalization c^T x=1.

        Zero rows: [E, -f] and the normalization row [c, 0] with RHS 1.
        Nonneg rows: [-G, h], RHS 0 (slack = G x - h tau).
        PSD rows: [-svec_coeff, -svec0], RHS 0
                  (slack = tau svec0 + svec_coeff x).
        """
        me, mi = self.f.shape[0], self.h.shape[0]
        n1 = self.n + 1
        E_ext = sp.hstack([self.E, sp.csr_matrix(-self.f[:, None])], format="csr")
        norm_row = sp.csr_matrix(np.concatenate([self.c, [0.0]])[None, :])
        A_zero = sp.vstack([E_ext, norm_row], format="csc")
        b_zero = np.concatenate([np.zeros(me), np.ones(1)])
        G_ext = sp.hstack([-self.G, sp.csr_matrix(self.h[:, None])], format="csr")
        A_nonneg = G_ext.tocsc()
        b_nonneg = np.zeros(mi)
        A_blocks = []
        psd_slices = []
        row = me + 1 + mi
        for blk in self.psd_blocks:
            coeff = blk.svec_coeff.tocoo()
            data = -coeff.data
            rows = coeff.row
            cols = coeff.col
            # extra column tau: -svec0
            tau_col = sp.csc_matrix(-blk.svec0[:, None])
            Ab = sp.hstack([sp.csc_matrix((data, (rows, cols)), shape=(blk.m, self.n)), tau_col])
            A_blocks.append(Ab)
            psd_slices.append({"start": row, "count": blk.m, "d": blk.d, "label": blk.label})
            row += blk.m
        A = sp.vstack([A_zero, A_nonneg] + A_blocks, format="csc")
        b = np.concatenate([b_zero, b_nonneg] + [np.zeros(blk.m) for blk in self.psd_blocks])
        return ConicProblem(n=n1, A=A, b=b, zero_dim=me + 1, nonneg_dim=mi,
                            psd_slices=psd_slices,
                            meta={"kind": "direct_homogenized", "n_eq": me, "n_orig": self.n,
                                  "source_meta": self.meta})

    # -- primal evaluation --------------------------------------------------
    def raw_residuals(self, x: np.ndarray) -> dict[str, Any]:
        x = np.asarray(x, dtype=float).ravel()
        eq = self.E @ x - self.f
        ineq = self.G @ x - self.h
        psd_min = []
        for blk in self.psd_blocks:
            S = blk.matrix_at(x)
            ev = np.linalg.eigvalsh(0.5 * (S + S.T))
            psd_min.append({"label": blk.label, "min_eig": float(ev[0]), "max_eig": float(ev[-1])})
        return {
            "eq_max_abs": float(np.max(np.abs(eq))) if eq.size else 0.0,
            "ineq_min_slack": float(np.min(ineq)) if ineq.size else float("inf"),
            "ineq_max_violation": float(np.max(np.maximum(-ineq, 0.0))) if ineq.size else 0.0,
            "psd_min_eig": float(min((v["min_eig"] for v in psd_min), default=0.0)),
            "psd_blocks": psd_min,
        }

    def direct_residuals(self, z: np.ndarray) -> dict[str, Any]:
        z = np.asarray(z, dtype=float).ravel()
        x, tau = z[: self.n], float(z[self.n])
        eq = self.E @ x - self.f * tau
        ineq = self.G @ x - self.h * tau
        norm = float(self.c @ x - 1.0)
        psd_min = []
        for blk in self.psd_blocks:
            S = unvec_svec(tau * blk.svec0 + blk.svec_coeff @ x, blk.d)
            ev = np.linalg.eigvalsh(0.5 * (S + S.T))
            psd_min.append({"label": blk.label, "min_eig": float(ev[0]), "max_eig": float(ev[-1])})
        return {
            "eq_max_abs": float(np.max(np.abs(eq))) if eq.size else 0.0,
            "ineq_min_slack": float(np.min(ineq)) if ineq.size else float("inf"),
            "norm_residual": norm,
            "psd_min_eig": float(min((v["min_eig"] for v in psd_min), default=0.0)),
            "psd_blocks": psd_min,
        }


def build_direct_from_affine(
    n: int,
    A_eq: Any,
    b_eq: Any,
    A_ineq: Any,
    b_ineq: Any,
    psd_blocks: Sequence[PSDBlockFloat],
    c: Sequence[float],
    meta: dict[str, Any] | None = None,
) -> tuple[AffineSDP, "ConicProblem"]:
    """Literal assignment-notation interface: A_eq x=b_eq, A_ineq x>=b_ineq, B_k(x)>=0."""
    E = sp.csr_matrix(A_eq, dtype=float).reshape((len(b_eq), n))
    G = sp.csr_matrix(A_ineq, dtype=float).reshape((len(b_ineq), n))
    sdp = AffineSDP(n=n, E=E, f=np.asarray(b_eq, dtype=float), G=G,
                    h=np.asarray(b_ineq, dtype=float), psd_blocks=list(psd_blocks),
                    c=np.asarray(c, dtype=float), meta=meta or {})
    return sdp, sdp.direct_conic()


# ===========================================================================
# 4. Standard conic problem, CLARABEL bridge, Farkas checking
# ===========================================================================
@dataclass
class ConicProblem:
    """Standard conic form A z + s = b, s in Zero x Nonneg x PSD^K."""

    n: int
    A: sp.spmatrix
    b: np.ndarray
    zero_dim: int
    nonneg_dim: int
    psd_slices: list[dict[str, Any]]
    meta: dict[str, Any] = field(default_factory=dict)

    @property
    def nrows(self) -> int:
        return int(self.A.shape[0])

    def total_rows_expected(self) -> int:
        return self.zero_dim + self.nonneg_dim + sum(int(s["count"]) for s in self.psd_slices)

    def split_dual(self, z: np.ndarray) -> dict[str, Any]:
        z = np.asarray(z, dtype=float).ravel()
        if len(z) != self.nrows:
            raise ValueError(f"dual length {len(z)} != nrows {self.nrows}")
        if self.total_rows_expected() != self.nrows:
            raise ValueError("cone row metadata does not sum to nrows")
        zero = z[: self.zero_dim]
        lam = z[self.zero_dim : self.zero_dim + self.nonneg_dim]
        out = {"zero": zero, "lam": lam, "psd": []}
        for s in self.psd_slices:
            st, cnt, d = int(s["start"]), int(s["count"]), int(s["d"])
            zk = z[st : st + cnt]
            Z = unvec_svec(zk, d)
            out["psd"].append({"label": s["label"], "d": d, "zk": zk, "Z": Z,
                               "min_eig": float(np.linalg.eigvalsh(0.5 * (Z + Z.T))[0])})
        if self.meta.get("kind") == "direct_homogenized":
            me = int(self.meta["n_eq"])
            out["y_E"] = zero[:me]
            out["y_N"] = float(zero[me])
        else:
            out["y_E"] = zero
            out["y_N"] = None
        return out

    def check_dual_float(self, z: np.ndarray, tol: float = 1e-7) -> dict[str, Any]:
        z = np.asarray(z, dtype=float).ravel()
        parts = self.split_dual(z)
        res = self.A.T @ z
        stat_max = float(np.max(np.abs(res))) if res.size else 0.0
        margin = float(self.b @ z)
        lam_min = float(np.min(parts["lam"])) if len(parts["lam"]) else float("inf")
        psd_min = float(min((p["min_eig"] for p in parts["psd"]), default=0.0))
        ok = (stat_max <= tol and margin < 0.0 and lam_min >= -tol and psd_min >= -tol)
        return {
            "mode": self.meta.get("kind"),
            "nrows": self.nrows,
            "stationarity_max_abs": stat_max,
            "bTy": margin,
            "strict_margin": bool(margin < 0.0),
            "lambda_min": lam_min,
            "psd_min_eig": psd_min,
            "psd_blocks": [{"label": p["label"], "d": p["d"], "min_eig": p["min_eig"]} for p in parts["psd"]],
            "float_verdict": bool(ok),
            "tolerance": tol,
        }

    def solve_clarabel(self, tol: float = 1e-8, max_iter: int = 200,
                       time_limit: float | None = None, verbose: bool = False) -> dict[str, Any]:
        """Solve the pure feasibility problem (zero objective) with CLARABEL.

        For a primal-infeasible problem CLARABEL returns a dual direction z
        with A^T z ~ 0 and b^T z < 0 (its normalization is typically b^T z=-1).
        """
        if clarabel is None:
            raise RuntimeError("clarabel is not importable in this environment")
        n = int(self.A.shape[1])
        P = sp.csc_matrix((n, n))
        q = np.zeros(n)
        settings = clarabel.DefaultSettings()
        settings.verbose = bool(verbose)
        settings.tol_gap_abs = float(tol)
        settings.tol_gap_rel = float(tol)
        settings.tol_feas = float(tol)
        settings.max_iter = int(max_iter)
        if time_limit is not None:
            settings.time_limit = float(time_limit)
        cones: list[Any] = []
        if self.zero_dim:
            cones.append(clarabel.ZeroConeT(self.zero_dim))
        if self.nonneg_dim:
            cones.append(clarabel.NonnegativeConeT(self.nonneg_dim))
        for s in self.psd_slices:
            cones.append(clarabel.PSDTriangleConeT(int(s["d"])))
        solver = clarabel.DefaultSolver(P, q, self.A.tocsc(), self.b, cones, settings)
        t0 = __import__("time").perf_counter()
        sol = solver.solve()
        wall = __import__("time").perf_counter() - t0
        rec: dict[str, Any] = {
            "solver": "CLARABEL",
            "status": str(sol.status),
            "iterations": int(getattr(sol, "iterations", -1)),
            "solve_time_s": float(getattr(sol, "solve_time", float("nan"))),
            "wall_time_s": wall,
            "n": n,
            "nrows": self.nrows,
            "nnz_A": int(self.A.nnz),
            "tol": tol,
        }
        if sol.x is not None:
            rec["x"] = np.asarray(sol.x, dtype=float)
        if sol.z is not None:
            rec["z"] = np.asarray(sol.z, dtype=float)
            rec["dual_check"] = self.check_dual_float(rec["z"])
        if sol.s is not None:
            rec["s"] = np.asarray(sol.s, dtype=float)
        rec["r_prim"] = float(getattr(sol, "r_prim", float("nan")))
        rec["r_dual"] = float(getattr(sol, "r_dual", float("nan")))
        return rec


# ===========================================================================
# 5. w06 export reader (read-only) + as-built structural checks
# ===========================================================================
def load_w06_export(export_dir: str | Path) -> AffineSDP:
    """Load the prior w06 sdp_export/m11 (or m10) directory into an AffineSDP."""
    d = Path(export_dir)
    with open(d / "block_metadata.json", "r", encoding="utf-8") as fh:
        meta = json.load(fh)
    A = sp.load_npz(d / "A.npz").tocsc()
    b = np.load(d / "b.npy")
    psd_end = int(meta["psd_end_row"])
    neq = int(meta["n_zero_rows"])
    ni = int(meta["n_nonneg_rows"])
    n = int(A.shape[1])
    if A.shape[0] != psd_end + neq + ni:
        raise ValueError("w06 export row counts inconsistent")
    # Equalities: export stores A_row=-c for c x=0, b=0 -> E=-A_row.
    E = (-A[psd_end: psd_end + neq, :]).tocsr()
    f = b[psd_end: psd_end + neq].copy()
    # Inequalities: export lhs = c x + d >= 0 -> G x >= h with G=-A_row, h=-b_row.
    Aineq = A[psd_end + neq: psd_end + neq + ni, :]
    h = -b[psd_end + neq: psd_end + neq + ni].copy()
    G = (-Aineq).tocsr()
    blocks: list[PSDBlockFloat] = []
    for pm in meta["psd_meta"]:
        st = int(pm["row_start"])
        cnt = int(pm["row_count"])
        dd = int(pm["nreal"])
        if cnt != dd * (dd + 1) // 2:
            raise ValueError(f"block {pm['label']} svec count mismatch")
        svec0 = b[st: st + cnt].copy()
        # export svec(B(x)) = b - A_row x = svec0 + (-A_row) x
        svec_coeff = (-A[st: st + cnt, :]).tocsc()
        blocks.append(PSDBlockFloat(label=str(pm["label"]), d=dd, svec0=svec0,
                                    svec_coeff=svec_coeff))
    c = np.zeros(n)
    c[0] = 1.0  # p is variable index 0 (w06 variable ordering: old p first)
    sdp_meta = {
        "source": str(d),
        "m": int(meta.get("m", -1)),
        "mode": meta.get("mode"),
        "shape_A": [int(x) for x in A.shape],
        "stored_nnz_A": int(A.nnz),
        "eq_labels": meta.get("eq_labels", []),
        "ineq_labels": meta.get("ineq_labels", []),
        "p_index": 0,
        "normalization": "c=e_p (p=tau(A_i^u), variable 0)",
    }
    return AffineSDP(n=n, E=E, f=f, G=G, h=h, psd_blocks=blocks, c=c, meta=sdp_meta)


def as_built_trivial_point_check(sdp: AffineSDP, tol: float = 1e-12) -> dict[str, Any]:
    """Check the trivial zero raw point x=0 and report why raw Farkas is absent."""
    x0 = np.zeros(sdp.n)
    res = sdp.raw_residuals(x0)
    # exact b entry structure of the raw conic: b=(f, -h, svec0 blocks)
    feasible0 = (res["eq_max_abs"] <= tol and res["ineq_max_violation"] <= tol
                 and res["psd_min_eig"] >= -tol)
    return {
        "x_zero_feasible": bool(feasible0),
        "raw_residuals_at_zero": {k: v for k, v in res.items() if k != "psd_blocks"},
        "psd_min_eig_at_zero": res["psd_min_eig"],
        "argument": ("x=0 satisfies E 0=f=0, G 0-h=-h>=0, and all B_k(0)=B_k0>=0; "
                     "therefore the raw affine system is feasible and no Y in K* with "
                     "A^T Y=0, b^T Y<0 can exist.  Raw Farkas is necessarily vacuous."),
    }


__all__ = [
    "frac", "exact_matrix", "exact_vec", "exact_ldlt_psd", "exact_trace",
    "rationalize_float", "ExactPSDBlock", "ExactReducedSDP",
    "check_exact_raw_farkas", "check_exact_direct_farkas",
    "direct_to_maxp_dual", "maxp_to_direct_farkas",
    "svec_from_matrix", "unvec_svec", "PSDBlockFloat", "psd_block_from_full",
    "AffineSDP", "build_direct_from_affine", "ConicProblem",
    "load_w06_export", "as_built_trivial_point_check",
]
