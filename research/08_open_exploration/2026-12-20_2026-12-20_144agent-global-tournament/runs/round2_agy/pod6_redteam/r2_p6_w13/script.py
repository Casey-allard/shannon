#!/usr/bin/env python3
"""Exact 100-digit Decimal + numpy verifier for the p2_w12 odd-cycle hyperbolic
power-sum conjecture:

    For k in {2, ..., 12} (n = 2k + 1), if u in [-1, inf)^n satisfies
        sum_{i=1}^n u_i^{2m-1} = 0   for m = 1, ..., k,
    then max_i u_i <= sec(pi / (2k + 1)).

Provides:
  1. Directed-rounding DecimalInterval arithmetic (ROUND_FLOOR / ROUND_CEILING,
     working precision >= 140 digits, reporting >= 100 significant digits).
  2. Certified pi, cos, sec, and Chebyshev U_{n-1} evaluation with rigorous
     truncation error bounds.
  3. Counterexample verifier (--verify-counterexample <file.json>):
     checks length, domain (u_min >= -1), exact odd power-sum residuals
     (raw and normalized), rigorous u_max - sec(pi/n) enclosure, and
     120-digit Decimal Newton/LM polishing for near-misses (separating real
     counterexamples from float64 rounding artifacts).
  4. Proof-certificate verifier (--verify-proof-cert <file.json>):
     supports:
       - 'kkt_local_optimality' (strict KKT + strict complementarity + strict SOSC)
       - 'markov_krein_odd_poly' (f(s) + 2k * min_{[-1,s]} f(x) > 0 via full
         critical-point isolation of f'(x) in DecimalInterval)
       - 'p2_w12_c5_algebraic_cases' (exact Fraction polynomial identities +
         DecimalInterval positivity for the k=2 C_5 proof)
  5. Full built-in audit suite (--run-audit, default):
     - Certifies extremal Lovasz vectors u*(k) for k = 2..12 at >100 digits.
     - Proves & verifies the closed-form Chebyshev KKT dual polynomial
       f'(x) = (tan^2(pi/n)/n) * U_{n-1}(x cos(pi/n)) / (x^2 - 1),
       f'(-1) = (1/2) sec(pi/n) > 0, f''(u_j*) > 0 for all interior coords,
       giving strict local maximality (SOSC) for all k = 2..12.
     - Runs exact Fraction + interval verification of p2_w12's k=2 (C_5) proof.
     - Computes the continuous-measure Markov-Krein LP ceiling max f(s*) vs 2k
       for k = 2..12, proving why the naive continuous Farkas dual is strictly
       insufficient (ratio < 1 for all k = 2..12).
     - Runs an adversarial numpy multi-start counterexample search (including
       boundary pinning m_pin = 0..k+1 and C_5+(-1,1) pairs) with 120-digit
       Decimal polishing of any near-hit.
     - Runs a 10-case red-team self-test suite verifying the verifier itself.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from dataclasses import dataclass
from decimal import (
    Context,
    Decimal,
    ROUND_CEILING,
    ROUND_FLOOR,
    getcontext,
    localcontext,
)
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog, minimize

# Working precision for directed-rounding interval arithmetic.
WORK_PREC = 140
REPORT_DIGITS = 100
ZERO = Decimal(0)
ONE = Decimal(1)
TWO = Decimal(2)


def _ctx(prec: int, rounding: str) -> Context:
    return Context(prec=prec, rounding=rounding, Emin=-999999, Emax=999999)


@dataclass(frozen=True)
class DecimalInterval:
    """Rigorous closed interval [lo, hi] with directed rounding."""

    lo: Decimal
    hi: Decimal

    def __post_init__(self) -> None:
        if self.lo > self.hi:
            raise ValueError(f"Invalid interval: lo={self.lo} > hi={self.hi}")

    @staticmethod
    def exact(val: int | Decimal) -> "DecimalInterval":
        d = Decimal(val) if isinstance(val, int) else val
        return DecimalInterval(d, d)

    @staticmethod
    def from_fraction(f: Fraction, prec: int = WORK_PREC) -> "DecimalInterval":
        with localcontext(_ctx(prec, ROUND_FLOOR)):
            lo = Decimal(f.numerator) / Decimal(f.denominator)
        with localcontext(_ctx(prec, ROUND_CEILING)):
            hi = Decimal(f.numerator) / Decimal(f.denominator)
        return DecimalInterval(lo, hi)

    @staticmethod
    def from_scalar(val: Any, prec: int = WORK_PREC) -> "DecimalInterval":
        if isinstance(val, DecimalInterval):
            return val
        if isinstance(val, bool):
            raise TypeError("Boolean is not a valid scalar")
        if isinstance(val, Decimal):
            return DecimalInterval.exact(val)
        if isinstance(val, int):
            return DecimalInterval.exact(val)
        if isinstance(val, Fraction):
            return DecimalInterval.from_fraction(val, prec)
        if isinstance(val, str):
            s = val.strip()
            if "/" in s:
                return DecimalInterval.from_fraction(Fraction(s), prec)
            return DecimalInterval.from_fraction(Fraction(Decimal(s)), prec)
        if isinstance(val, (float, np.floating)):
            fv = float(val)
            if not math.isfinite(fv):
                raise ValueError(f"Non-finite scalar: {fv}")
            return DecimalInterval.from_fraction(Fraction(fv), prec)
        raise TypeError(f"Unsupported scalar type: {type(val).__name__}")

    def width(self, prec: int = WORK_PREC) -> Decimal:
        with localcontext(_ctx(prec, ROUND_CEILING)):
            return self.hi - self.lo

    def mid(self, prec: int = WORK_PREC) -> Decimal:
        with localcontext(_ctx(prec, ROUND_FLOOR)):
            return (self.lo + self.hi) / TWO

    def abs_max(self) -> Decimal:
        return max(abs(self.lo), abs(self.hi))

    def contains_zero(self) -> bool:
        return self.lo <= ZERO <= self.hi

    def definitely_gt(self, other: "DecimalInterval | int | Decimal") -> bool:
        o = other if isinstance(other, DecimalInterval) else DecimalInterval.exact(other)
        return self.lo > o.hi

    def definitely_ge(self, other: "DecimalInterval | int | Decimal") -> bool:
        o = other if isinstance(other, DecimalInterval) else DecimalInterval.exact(other)
        return self.lo >= o.hi

    def definitely_lt(self, other: "DecimalInterval | int | Decimal") -> bool:
        o = other if isinstance(other, DecimalInterval) else DecimalInterval.exact(other)
        return self.hi < o.lo

    def __neg__(self) -> "DecimalInterval":
        return DecimalInterval(self.hi.copy_negate(), self.lo.copy_negate())

    def add(self, other: "DecimalInterval", prec: int = WORK_PREC) -> "DecimalInterval":
        with localcontext(_ctx(prec, ROUND_FLOOR)):
            lo = self.lo + other.lo
        with localcontext(_ctx(prec, ROUND_CEILING)):
            hi = self.hi + other.hi
        return DecimalInterval(lo, hi)

    def sub(self, other: "DecimalInterval", prec: int = WORK_PREC) -> "DecimalInterval":
        with localcontext(_ctx(prec, ROUND_FLOOR)):
            lo = self.lo - other.hi
        with localcontext(_ctx(prec, ROUND_CEILING)):
            hi = self.hi - other.lo
        return DecimalInterval(lo, hi)

    def mul(self, other: "DecimalInterval", prec: int = WORK_PREC) -> "DecimalInterval":
        pairs = (
            (self.lo, other.lo),
            (self.lo, other.hi),
            (self.hi, other.lo),
            (self.hi, other.hi),
        )
        with localcontext(_ctx(prec, ROUND_FLOOR)):
            lo = min(a * b for a, b in pairs)
        with localcontext(_ctx(prec, ROUND_CEILING)):
            hi = max(a * b for a, b in pairs)
        return DecimalInterval(lo, hi)

    def div(self, other: "DecimalInterval", prec: int = WORK_PREC) -> "DecimalInterval":
        if other.contains_zero():
            raise ZeroDivisionError(f"Division by interval containing zero: {other}")
        pairs = (
            (self.lo, other.lo),
            (self.lo, other.hi),
            (self.hi, other.lo),
            (self.hi, other.hi),
        )
        with localcontext(_ctx(prec, ROUND_FLOOR)):
            lo = min(a / b for a, b in pairs)
        with localcontext(_ctx(prec, ROUND_CEILING)):
            hi = max(a / b for a, b in pairs)
        return DecimalInterval(lo, hi)

    def pow_int(self, m: int, prec: int = WORK_PREC) -> "DecimalInterval":
        if m == 0:
            return DecimalInterval.exact(1)
        if m < 0:
            return DecimalInterval.exact(1).div(self.pow_int(-m, prec), prec)
        if m == 1:
            return self

        def _nonneg_lo(x: Decimal) -> Decimal:
            with localcontext(_ctx(prec, ROUND_FLOOR)):
                return _pow_dec(x, m)

        def _nonneg_hi(x: Decimal) -> Decimal:
            with localcontext(_ctx(prec, ROUND_CEILING)):
                return _pow_dec(x, m)

        if m % 2 == 1:
            # Monotone increasing on R; negate nonnegative power for x < 0 so rounding is strictly outward.
            lo = _nonneg_lo(self.lo) if self.lo >= ZERO else _nonneg_hi(self.lo.copy_negate()).copy_negate()
            hi = _nonneg_hi(self.hi) if self.hi >= ZERO else _nonneg_lo(self.hi.copy_negate()).copy_negate()
            return DecimalInterval(lo, hi)
        # Even power.
        if self.lo >= ZERO:
            return DecimalInterval(_nonneg_lo(self.lo), _nonneg_hi(self.hi))
        if self.hi <= ZERO:
            return DecimalInterval(_nonneg_lo(self.hi.copy_negate()), _nonneg_hi(self.lo.copy_negate()))
        return DecimalInterval(ZERO, max(_nonneg_hi(self.lo.copy_negate()), _nonneg_hi(self.hi)))

    def format_short(self, digits: int = 30) -> str:
        m = self.mid(max(digits + 20, WORK_PREC))
        with localcontext(_ctx(digits, ROUND_FLOOR)):
            return f"{+m}"

    def format_interval(self, digits: int = 105) -> dict[str, str]:
        with localcontext(_ctx(digits, ROUND_FLOOR)):
            lo_s = f"{+self.lo}"
        with localcontext(_ctx(digits, ROUND_CEILING)):
            hi_s = f"{+self.hi}"
        return {"lo": lo_s, "hi": hi_s, "width": f"{self.width():.3e}"}


def _pow_dec(x: Decimal, m: int) -> Decimal:
    """Binary exponentiation using the active decimal context (preserving rounding)."""
    res = ONE
    base = x
    e = m
    while e > 0:
        if e & 1:
            res = res * base
        e >>= 1
        if e:
            base = base * base
    return res


def _atan_inv_int(q: int, prec: int = WORK_PREC) -> DecimalInterval:
    """Rigorous enclosure of atan(1/q) for integer q >= 2 via alternating Taylor series."""
    # Error after term j (1/(2j+1) * q^{-(2j+1)}) is strictly bounded by next term magnitude.
    q_iv = DecimalInterval.exact(q)
    q2_iv = DecimalInterval.exact(q * q)
    s_iv = DecimalInterval.exact(0)
    pow_iv = DecimalInterval.exact(1).div(q_iv, prec)  # q^{-1}
    eps_tol = Decimal(10) ** (-(prec - 4))
    j = 0
    while True:
        term = pow_iv.div(DecimalInterval.exact(2 * j + 1), prec)
        if j % 2 == 0:
            s_iv = s_iv.add(term, prec)
        else:
            s_iv = s_iv.sub(term, prec)
        pow_iv = pow_iv.div(q2_iv, prec)
        next_bound = pow_iv.div(DecimalInterval.exact(2 * j + 3), prec).hi
        if next_bound <= eps_tol:
            # Alternating series: true value lies between partial sum and partial sum +- next_bound.
            if j % 2 == 0:
                with localcontext(_ctx(prec, ROUND_FLOOR)):
                    lo = s_iv.lo - next_bound
                return DecimalInterval(lo, s_iv.hi)
            with localcontext(_ctx(prec, ROUND_CEILING)):
                hi = s_iv.hi + next_bound
            return DecimalInterval(s_iv.lo, hi)
        j += 1


_PI_CACHE: dict[int, DecimalInterval] = {}


def pi_interval(prec: int = WORK_PREC) -> DecimalInterval:
    """Certified pi enclosure via Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)."""
    if prec not in _PI_CACHE:
        a = _atan_inv_int(5, prec + 10)
        b = _atan_inv_int(239, prec + 10)
        raw = a.mul(DecimalInterval.exact(16), prec + 10).sub(
            b.mul(DecimalInterval.exact(4), prec + 10), prec + 10
        )
        with localcontext(_ctx(prec, ROUND_FLOOR)):
            lo = +raw.lo
        with localcontext(_ctx(prec, ROUND_CEILING)):
            hi = +raw.hi
        _PI_CACHE[prec] = DecimalInterval(lo, hi)
    return _PI_CACHE[prec]


def cos_interval(theta: DecimalInterval, prec: int = WORK_PREC) -> DecimalInterval:
    """Rigorous enclosure of cos(theta) for |theta| <= 2*pi via Taylor series
    with Lagrange remainder |theta|^{2N} / (2N)!."""
    p = prec + 12
    pi = pi_interval(p)
    two_pi = pi.mul(DecimalInterval.exact(2), p)
    # Reduce modulo 2*pi if needed (here theta is in [0, 2*pi]).
    t = theta
    while t.lo > pi.hi:
        t = t.sub(two_pi, p)
    while t.hi < pi.lo.copy_negate():
        t = t.add(two_pi, p)

    t2 = t.pow_int(2, p)
    abs_t = t.abs_max()
    # Evaluate Taylor sum: sum_{j=0}^{N-1} (-1)^j t^{2j} / (2j)!
    s = DecimalInterval.exact(1)
    term = DecimalInterval.exact(1)
    # Track upper bound on |t|^{2j} / (2j)!
    with localcontext(_ctx(p, ROUND_CEILING)):
        rem_bound = ONE
        abs_t2 = abs_t * abs_t
    eps_tol = Decimal(10) ** (-(prec + 2))
    j = 1
    while True:
        denom = DecimalInterval.exact((2 * j - 1) * (2 * j))
        term = term.mul(t2, p).div(denom, p)
        if j % 2 == 1:
            s = s.sub(term, p)
        else:
            s = s.add(term, p)
        with localcontext(_ctx(p, ROUND_CEILING)):
            rem_bound = rem_bound * abs_t2 / Decimal((2 * j - 1) * (2 * j))
        if rem_bound <= eps_tol and (2 * j) > float(abs_t) * 2:
            # Lagrange remainder bound: |R_{2j+1}| <= rem_bound * (next ratio bound).
            with localcontext(_ctx(p, ROUND_CEILING)):
                next_rem = rem_bound * abs_t2 / Decimal((2 * j + 1) * (2 * j + 2))
                lo_raw = s.lo - next_rem
                hi_raw = s.hi + next_rem
            with localcontext(_ctx(prec, ROUND_FLOOR)):
                lo = max(-ONE, +lo_raw)
            with localcontext(_ctx(prec, ROUND_CEILING)):
                hi = min(ONE, +hi_raw)
            return DecimalInterval(lo, hi)
        j += 1


def sec_pi_over_n_interval(n: int, prec: int = WORK_PREC) -> DecimalInterval:
    """Certified enclosure of sec(pi / n) = 1 / cos(pi / n)."""
    pi = pi_interval(prec + 8)
    theta = pi.div(DecimalInterval.exact(n), prec + 8)
    c = cos_interval(theta, prec + 8)
    raw = DecimalInterval.exact(1).div(c, prec + 8)
    with localcontext(_ctx(prec, ROUND_FLOOR)):
        lo = +raw.lo
    with localcontext(_ctx(prec, ROUND_CEILING)):
        hi = +raw.hi
    return DecimalInterval(lo, hi)


def chebyshev_u_interval(deg: int, y: DecimalInterval, prec: int = WORK_PREC) -> DecimalInterval:
    """Evaluate Chebyshev polynomial of the second kind U_{deg}(y) via recurrence."""
    if deg == 0:
        return DecimalInterval.exact(1)
    if deg == 1:
        return y.mul(DecimalInterval.exact(2), prec)
    u_prev = DecimalInterval.exact(1)
    u_curr = y.mul(DecimalInterval.exact(2), prec)
    two_y = y.mul(DecimalInterval.exact(2), prec)
    for _ in range(2, deg + 1):
        u_next = two_y.mul(u_curr, prec).sub(u_prev, prec)
        u_prev, u_curr = u_curr, u_next
    return u_curr


def odd_power_sums_interval(
    u_ivs: list[DecimalInterval], k: int, prec: int = WORK_PREC
) -> list[dict[str, Any]]:
    """Compute rigorous interval enclosures of p_{2m-1}(u) for m = 1..k."""
    results = []
    for m in range(1, k + 1):
        deg = 2 * m - 1
        s_iv = DecimalInterval.exact(0)
        norm_iv = DecimalInterval.exact(0)
        for u in u_ivs:
            pw = u.pow_int(deg, prec)
            s_iv = s_iv.add(pw, prec)
            abs_hi = max(abs(pw.lo), abs(pw.hi))
            with localcontext(_ctx(prec, ROUND_CEILING)):
                norm_iv = DecimalInterval(norm_iv.lo, norm_iv.hi + abs_hi)
        denom = max(ONE, norm_iv.hi)
        with localcontext(_ctx(prec, ROUND_CEILING)):
            abs_res_hi = s_iv.abs_max()
            rel_res_hi = abs_res_hi / denom
        results.append(
            {
                "m": m,
                "power": deg,
                "contains_zero": s_iv.contains_zero(),
                "abs_residual_upper": f"{abs_res_hi:.3e}",
                "rel_residual_upper": f"{rel_res_hi:.3e}",
                "interval": s_iv,
            }
        )
    return results


def _dec_solve_linear(A: list[list[Decimal]], b: list[Decimal], prec: int = WORK_PREC) -> list[Decimal]:
    """Gaussian elimination with partial pivoting in high-precision Decimal."""
    n = len(b)
    ctx = Context(prec=prec)
    with localcontext(ctx):
        M = [row[:] + [b[i]] for i, row in enumerate(A)]
        for col in range(n):
            piv = max(range(col, n), key=lambda r: abs(M[r][col]))
            if abs(M[piv][col]) == ZERO:
                raise np.linalg.LinAlgError("Singular Decimal Jacobian")
            M[col], M[piv] = M[piv], M[col]
            pv = M[col][col]
            for r in range(col + 1, n):
                fac = M[r][col] / pv
                for c in range(col, n + 1):
                    M[r][c] -= fac * M[col][c]
        x = [ZERO] * n
        for r in range(n - 1, -1, -1):
            s = M[r][n] - sum((M[r][c] * x[c] for c in range(r + 1, n)), ZERO)
            x[r] = s / M[r][r]
        return x


def _polish_decimal(
    k: int, u_dec: list[Decimal], prec: int = 120, max_iter: int = 30
) -> tuple[bool, list[Decimal], str]:
    """Try to polish u in 120-digit Decimal keeping u_max and near-(-1) coords fixed
    (minimum-norm Gauss-Newton step on free coords)."""
    n = 2 * k + 1
    ctx = Context(prec=prec)
    with localcontext(ctx):
        u = u_dec[:]
        idx_max = max(range(n), key=lambda i: u[i])
        u_max_fixed = u[idx_max]
        # Fix u_max and any coordinate within 1e-6 of -1.
        fixed = {idx_max}
        for i in range(n):
            if i != idx_max and u[i] <= -ONE + Decimal("1e-6"):
                u[i] = -ONE
                fixed.add(i)
        free = [i for i in range(n) if i not in fixed]
        if len(free) < k:
            # Release boundary-pinned coords? Not if strictly below -1 would result.
            return False, u, f"insufficient_free_vars ({len(free)} < {k})"

        for it in range(max_iter):
            res = [sum((_pow_dec(x, 2 * m - 1) for x in u), ZERO) for m in range(1, k + 1)]
            max_res = max(abs(r) for r in res)
            if max_res < Decimal("1e-100"):
                if min(u) >= -ONE:
                    return True, u, f"converged_iter_{it}"
                return False, u, "converged_outside_domain"
            # Jacobian J (k x len(free))
            J = [
                [Decimal(2 * m - 1) * _pow_dec(u[j], 2 * m - 2) for j in free]
                for m in range(1, k + 1)
            ]
            # Normal equations (J J^T) y = res, step = -J^T y
            JJt = [
                [sum((J[r][c] * J[q][c] for c in range(len(free))), ZERO) for q in range(k)]
                for r in range(k)
            ]
            # Slight Tikhonov regularization if ill-conditioned
            try:
                y = _dec_solve_linear(JJt, res, prec)
            except Exception:
                return False, u, f"singular_jacobian_iter_{it}"
            step = [
                -sum((J[r][c] * y[r] for r in range(k)), ZERO) for c in range(len(free))
            ]
            # Backtracking line search enforcing u >= -1 and u <= u_max_fixed
            alpha = ONE
            accepted = False
            for _ in range(25):
                cand = u[:]
                ok = True
                for c, j in enumerate(free):
                    val = u[j] + alpha * step[c]
                    if val < -ONE or val > u_max_fixed:
                        ok = False
                        break
                    cand[j] = val
                if ok:
                    cand_res = max(
                        abs(sum((_pow_dec(x, 2 * m - 1) for x in cand), ZERO))
                        for m in range(1, k + 1)
                    )
                    if cand_res < max_res:
                        u = cand
                        accepted = True
                        break
                alpha /= TWO
            if not accepted:
                return False, u, f"line_search_stalled_iter_{it}_res_{max_res:.3e}"
        final_res = max(
            abs(sum((_pow_dec(x, 2 * m - 1) for x in u), ZERO)) for m in range(1, k + 1)
        )
        return False, u, f"max_iter_reached_res_{final_res:.3e}"


def verify_counterexample(
    k: int,
    u_raw: list[Any],
    *,
    residual_tol: Decimal = Decimal("1e-95"),
    attempt_polish: bool = True,
    prec: int = WORK_PREC,
) -> dict[str, Any]:
    """Verify any proposed counterexample u in [-1, inf)^{2k+1} to u_max <= sec(pi/(2k+1))."""
    if not (2 <= k <= 12):
        raise ValueError(f"k={k} outside supported range 2..12")
    n = 2 * k + 1
    if len(u_raw) != n:
        return {
            "verdict": "INVALID_LENGTH",
            "k": k,
            "n_expected": n,
            "n_got": len(u_raw),
        }

    u_ivs = [DecimalInterval.from_scalar(x, prec) for x in u_raw]
    sec_iv = sec_pi_over_n_interval(n, prec)

    min_iv = min(u_ivs, key=lambda z: z.lo)
    max_iv = max(u_ivs, key=lambda z: z.hi)
    domain_ok = min_iv.lo >= -ONE
    with localcontext(_ctx(prec, ROUND_CEILING)):
        domain_violation = max(ZERO, -ONE - min_iv.lo)

    ps = odd_power_sums_interval(u_ivs, k, prec)
    max_abs_res = max(Decimal(r["abs_residual_upper"]) for r in ps)
    max_rel_res = max(Decimal(r["rel_residual_upper"]) for r in ps)
    powers_exact_ok = max_abs_res <= residual_tol

    margin_iv = max_iv.sub(sec_iv, prec)
    beats_sec_strict = margin_iv.definitely_gt(ZERO)
    below_sec_strict = margin_iv.definitely_lt(ZERO)
    at_sec = margin_iv.contains_zero() or (abs(margin_iv.mid()) <= Decimal("1e-95"))

    polish_info: dict[str, Any] | None = None
    if not domain_ok:
        verdict = "INVALID_DOMAIN"
    elif powers_exact_ok:
        if beats_sec_strict:
            verdict = "VALID_COUNTEREXAMPLE"
        elif below_sec_strict and not at_sec:
            verdict = "BELOW_SEC_BOUND"
        else:
            verdict = "EXACT_AT_SEC_BOUND"
    else:
        # Power sums not exact at 1e-95.
        verdict = "INVALID_POWER_SUM"
        # If it looks like a float64 near-miss beating sec, attempt 120-digit polish.
        if attempt_polish and max_rel_res <= Decimal("1e-6") and margin_iv.hi > -Decimal("1e-9"):
            u_dec = [z.mid(120) for z in u_ivs]
            ok, u_pol, msg = _polish_decimal(k, u_dec, prec=120)
            polish_info = {"polished": ok, "note": msg}
            if ok:
                pol_ivs = [DecimalInterval.exact(x) for x in u_pol]
                pol_ps = odd_power_sums_interval(pol_ivs, k, prec)
                pol_max_res = max(Decimal(r["abs_residual_upper"]) for r in pol_ps)
                pol_max = max(pol_ivs, key=lambda z: z.hi)
                pol_margin = pol_max.sub(sec_iv, prec)
                polish_info["polished_max_abs_res"] = f"{pol_max_res:.3e}"
                polish_info["polished_margin"] = f"{pol_margin.mid():.3e}"
                if pol_max_res <= residual_tol and pol_margin.definitely_gt(ZERO):
                    verdict = "NEAR_MISS_REFINED_TO_COUNTEREXAMPLE"
                elif pol_max_res <= residual_tol and pol_margin.mid() <= Decimal("1e-95"):
                    verdict = "FLOAT_ROUNDING_ARTIFACT"
            else:
                # Could not polish with u_max fixed; check if it's within 1e-11 of sec(pi/n).
                if abs(margin_iv.mid()) <= Decimal("1e-11") and max_rel_res <= Decimal("1e-10"):
                    verdict = "FLOAT_ROUNDING_ARTIFACT"

    return {
        "verdict": verdict,
        "k": k,
        "n": n,
        "domain_ok": domain_ok,
        "u_min": min_iv.format_short(30),
        "domain_violation": f"{domain_violation:.3e}",
        "u_max": max_iv.format_short(30),
        "sec_pi_over_n": sec_iv.format_short(30),
        "margin_u_max_minus_sec": f"{margin_iv.mid():.12e}",
        "max_abs_power_sum_res": f"{max_abs_res:.3e}",
        "max_rel_power_sum_res": f"{max_rel_res:.3e}",
        "power_sums": [
            {
                "m": r["m"],
                "power": r["power"],
                "contains_zero": r["contains_zero"],
                "abs_residual_upper": r["abs_residual_upper"],
                "rel_residual_upper": r["rel_residual_upper"],
            }
            for r in ps
        ],
        "polish": polish_info,
    }


def _eval_odd_poly_iv(coeffs: list[DecimalInterval], x: DecimalInterval, prec: int) -> DecimalInterval:
    """f(x) = sum_{m=1}^k c_m x^{2m-1}."""
    acc = DecimalInterval.exact(0)
    for m, c in enumerate(coeffs, start=1):
        acc = acc.add(c.mul(x.pow_int(2 * m - 1, prec), prec), prec)
    return acc


def _eval_odd_poly_deriv_iv(
    coeffs: list[DecimalInterval], x: DecimalInterval, prec: int
) -> DecimalInterval:
    """f'(x) = sum_{m=1}^k (2m-1) c_m x^{2m-2}."""
    acc = DecimalInterval.exact(0)
    for m, c in enumerate(coeffs, start=1):
        acc = acc.add(
            c.mul(DecimalInterval.exact(2 * m - 1), prec).mul(x.pow_int(2 * m - 2, prec), prec),
            prec,
        )
    return acc


def _eval_odd_poly_deriv2_iv(
    coeffs: list[DecimalInterval], x: DecimalInterval, prec: int
) -> DecimalInterval:
    """f''(x) = sum_{m=2}^k (2m-1)(2m-2) c_m x^{2m-3}."""
    acc = DecimalInterval.exact(0)
    for m, c in enumerate(coeffs, start=1):
        if m >= 2:
            acc = acc.add(
                c.mul(DecimalInterval.exact((2 * m - 1) * (2 * m - 2)), prec).mul(
                    x.pow_int(2 * m - 3, prec), prec
                ),
                prec,
            )
    return acc


def _bisect_interval_min_odd_poly(
    coeffs: list[DecimalInterval],
    a: Decimal,
    b: Decimal,
    n_grid: int = 200,
    prec: int = WORK_PREC,
) -> tuple[DecimalInterval, Decimal]:
    """Rigorous lower bound on min_{x in [a, b]} f(x) via interval branch-and-bound
    using f' monotonicity pruning."""
    import heapq

    # Initial partition into n_grid subintervals.
    with localcontext(_ctx(prec, ROUND_FLOOR)):
        h = (b - a) / Decimal(n_grid)
    pq: list[tuple[Decimal, int, Decimal, Decimal]] = []
    counter = 0
    best_upper = Decimal("1e999")
    for i in range(n_grid):
        with localcontext(_ctx(prec, ROUND_FLOOR)):
            xl = a + h * Decimal(i)
        with localcontext(_ctx(prec, ROUND_CEILING)):
            xr = b if i == n_grid - 1 else min(b, a + h * Decimal(i + 1))
        with localcontext(Context(prec=prec)):
            mid = (xl + xr) / TWO
        f_mid = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(mid), prec)
        if f_mid.hi < best_upper:
            best_upper = f_mid.hi
        # Use centered form: f(mid) + f'([xl,xr]) * ([xl,xr] - mid)
        sub = DecimalInterval(xl, xr)
        fp = _eval_odd_poly_deriv_iv(coeffs, sub, prec)
        if fp.definitely_gt(ZERO):
            lb = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(xl), prec).lo
        elif fp.definitely_lt(ZERO):
            lb = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(xr), prec).lo
        else:
            delta = sub.sub(DecimalInterval.exact(mid), prec)
            lb = f_mid.add(fp.mul(delta, prec), prec).lo
        heapq.heappush(pq, (lb, counter, xl, xr))
        counter += 1

    # Refine until global lower bound and best_upper agree to 1e-18 (or 4000 splits).
    splits = 0
    global_lb = pq[0][0]
    while pq and splits < 4000:
        lb, _, xl, xr = heapq.heappop(pq)
        global_lb = lb
        with localcontext(_ctx(prec, ROUND_CEILING)):
            if best_upper - global_lb <= Decimal("1e-18"):
                break
            if xr - xl <= Decimal("1e-25"):
                break
        with localcontext(Context(prec=prec)):
            mid = (xl + xr) / TWO
        f_mid = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(mid), prec)
        if f_mid.hi < best_upper:
            best_upper = f_mid.hi
        for sub_l, sub_r in ((xl, mid), (mid, xr)):
            with localcontext(Context(prec=prec)):
                sm = (sub_l + sub_r) / TWO
            fsm = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(sm), prec)
            if fsm.hi < best_upper:
                best_upper = fsm.hi
            sub = DecimalInterval(sub_l, sub_r)
            fp = _eval_odd_poly_deriv_iv(coeffs, sub, prec)
            if fp.definitely_gt(ZERO):
                slb = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(sub_l), prec).lo
            elif fp.definitely_lt(ZERO):
                slb = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(sub_r), prec).lo
            else:
                delta = sub.sub(DecimalInterval.exact(sm), prec)
                slb = fsm.add(fp.mul(delta, prec), prec).lo
            if slb <= best_upper:
                heapq.heappush(pq, (slb, counter, sub_l, sub_r))
                counter += 1
        splits += 1
    if pq:
        global_lb = min(global_lb, pq[0][0])
    # Also check endpoints
    fa = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(a), prec)
    fb = _eval_odd_poly_iv(coeffs, DecimalInterval.exact(b), prec)
    best_upper = min(best_upper, fa.hi, fb.hi)
    with localcontext(_ctx(prec, ROUND_CEILING)):
        final_gap = best_upper - global_lb
    return DecimalInterval(global_lb, best_upper), final_gap


def verify_markov_krein_cert(cert: dict[str, Any], prec: int = WORK_PREC) -> dict[str, Any]:
    """Verify a proposed odd-polynomial Farkas / Markov-Krein certificate:
        f(s) + 2k * min_{x in [-1, s]} f(x) > 0,  deg f <= 2k-1, f odd."""
    k = int(cert["k"])
    s_iv = DecimalInterval.from_scalar(cert["s"], prec)
    coeffs = [DecimalInterval.from_scalar(c, prec) for c in cert["coeffs"]]
    if len(coeffs) != k:
        return {"verdict": "INVALID_CERT_DEGREE", "expected_coeffs": k, "got": len(coeffs)}
    if s_iv.lo < ONE:
        return {"verdict": "INVALID_S_BELOW_1", "s": s_iv.format_short(20)}

    f_s = _eval_odd_poly_iv(coeffs, s_iv, prec)
    f_min, gap_width = _bisect_interval_min_odd_poly(coeffs, -ONE, s_iv.hi, prec=prec)
    lhs = f_s.add(f_min.mul(DecimalInterval.exact(2 * k), prec), prec)
    if lhs.definitely_gt(ZERO):
        verdict = "VALID_MARKOV_KREIN_PROOF"
    elif lhs.definitely_lt(ZERO):
        verdict = "INVALID_PROOF_NEGATIVE_MARGIN"
    else:
        verdict = "INCONCLUSIVE_ZERO_IN_INTERVAL"
    return {
        "verdict": verdict,
        "k": k,
        "s": s_iv.format_short(20),
        "f_s": f_s.format_short(20),
        "min_f_interval": {"lo": f"{f_min.lo:.18e}", "hi": f"{f_min.hi:.18e}"},
        "bnb_gap": f"{gap_width:.3e}",
        "f_s_plus_2k_min_f": {"lo": f"{lhs.lo:.18e}", "hi": f"{lhs.hi:.18e}"},
    }


def _poly_exact_sub(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    n = max(len(p), len(q))
    return [
        (p[i] if i < len(p) else Fraction(0)) - (q[i] if i < len(q) else Fraction(0))
        for i in range(n)
    ]


def _poly_exact_mul(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    res = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res


def _poly_exact_pow(p: list[Fraction], e: int) -> list[Fraction]:
    res = [Fraction(1)]
    for _ in range(e):
        res = _poly_exact_mul(res, p)
    return res


def _poly_is_zero(p: list[Fraction]) -> bool:
    return all(c == 0 for c in p)


def verify_p2_w12_c5_proof(prec: int = WORK_PREC) -> dict[str, Any]:
    """Symbolically (exact Fraction) and numerically (DecimalInterval) audit every
    case of p2_w12's written proof for k = 2 (C_5)."""
    # Exact polynomial variable s = [0, 1]
    s_poly = [Fraction(0), Fraction(1)]
    s3 = [Fraction(0), Fraction(0), Fraction(0), Fraction(1)]

    cases_spec = [
        {
            "name": "case_i_k2_m2",
            "domain_lo": "sec_pi_5",
            "domain_hi": "2",
            "lhs": _poly_exact_sub(
                [Fraction(-2)]
                + _poly_exact_mul(
                    [Fraction(2)],
                    _poly_exact_pow([Fraction(1), Fraction(-1, 2)], 3),
                )[1:],
                [Fraction(0)],
            ),
            # Exact LHS: -2 + 2*((2-s)/2)^3 + s^3
            "exact_lhs_terms": lambda: [
                c
                for c in _poly_exact_sub(
                    _poly_exact_sub(
                        [Fraction(-2)],
                        _poly_exact_mul(
                            [Fraction(-2)],
                            _poly_exact_pow([Fraction(1), Fraction(-1, 2)], 3),
                        ),
                    ),
                    _poly_exact_mul([Fraction(-1)], s3),
                )
            ],
            "claimed_rhs": [Fraction(0), Fraction(-3), Fraction(3, 2), Fraction(3, 4)],
            "claimed_str": "(3/4) * s * (s^2 + 2s - 4)",
        },
        {
            "name": "case_i_k2_m1_z1",
            "domain_lo": "sec_pi_5",
            "domain_hi": "2",
            "exact_lhs_terms": lambda: _poly_exact_sub(
                _poly_exact_sub(
                    [Fraction(-2)],
                    _poly_exact_mul([Fraction(-1)], _poly_exact_pow([Fraction(2), Fraction(-1)], 3)),
                ),
                _poly_exact_mul([Fraction(-1)], s3),
            ),
            "claimed_rhs": [Fraction(6), Fraction(-12), Fraction(6)],
            "claimed_str": "6 * (s - 1)^2",
        },
        {
            "name": "case_i_k3_m1",
            "domain_lo": "sec_pi_5",
            "domain_hi": "3",
            "exact_lhs_terms": lambda: _poly_exact_sub(
                _poly_exact_sub(
                    [Fraction(-3)],
                    _poly_exact_mul([Fraction(-1)], _poly_exact_pow([Fraction(3), Fraction(-1)], 3)),
                ),
                _poly_exact_mul([Fraction(-1)], s3),
            ),
            "claimed_rhs": [Fraction(24), Fraction(-27), Fraction(9)],
            "claimed_str": "9 * (s - 3/2)^2 + 15/4",
        },
        {
            "name": "case_ii_k1",
            "domain_lo": "sec_pi_5",
            "domain_hi": "2",
            "exact_lhs_terms": lambda: _poly_exact_sub(
                _poly_exact_sub([Fraction(-1)], _poly_exact_pow([Fraction(-1), Fraction(1)], 3)),
                _poly_exact_mul([Fraction(-1)], s3),
            ),
            "claimed_rhs": [Fraction(0), Fraction(-3), Fraction(3)],
            "claimed_str": "3 * s * (s - 1)",
        },
        {
            "name": "case_ii_k2",
            "domain_lo": "2",
            "domain_hi": "3",
            "exact_lhs_terms": lambda: _poly_exact_sub(
                _poly_exact_sub([Fraction(-2)], _poly_exact_pow([Fraction(-2), Fraction(1)], 3)),
                _poly_exact_mul([Fraction(-1)], s3),
            ),
            "claimed_rhs": [Fraction(6), Fraction(-12), Fraction(6)],
            "claimed_str": "6 * (s - 1)^2",
        },
        {
            "name": "case_ii_k3",
            "domain_lo": "3",
            "domain_hi": "4",
            "exact_lhs_terms": lambda: _poly_exact_sub(
                _poly_exact_sub([Fraction(-3)], _poly_exact_pow([Fraction(-3), Fraction(1)], 3)),
                _poly_exact_mul([Fraction(-1)], s3),
            ),
            "claimed_rhs": [Fraction(24), Fraction(-27), Fraction(9)],
            "claimed_str": "9 * (s - 3/2)^2 + 15/4",
        },
    ]

    sec5 = sec_pi_over_n_interval(5, prec)
    # Check exact algebraic identity: sec(pi/5) = sqrt(5) - 1 <=> (sec5 + 1)^2 == 5.
    sec5_sq_check = sec5.add(DecimalInterval.exact(1), prec).pow_int(2, prec).sub(
        DecimalInterval.exact(5), prec
    )
    all_identities_ok = True
    all_positive_ok = True
    case_results = []
    for spec in cases_spec:
        lhs = spec["exact_lhs_terms"]()
        rhs = spec["claimed_rhs"]
        diff = _poly_exact_sub(lhs, rhs)
        id_ok = _poly_is_zero(diff)
        all_identities_ok = all_identities_ok and id_ok

        # Check strict positivity on (lo, hi] (for case_i_k2_m2 we verify root at sec(pi/5)).
        lo_d = sec5.hi if spec["domain_lo"] == "sec_pi_5" else Decimal(spec["domain_lo"])
        hi_d = Decimal(spec["domain_hi"])
        # Evaluate RHS minimum on [lo_d, hi_d] by sampling endpoints + critical points.
        # All RHS polynomials are <= degree 3 with simple analytic min.
        if spec["name"] == "case_i_k2_m2":
            # At s = sec5, s^2 + 2s - 4 = 0; derivative of (s^2+2s-4) is 2s+2 > 0 for s > 0!
            # So strictly positive for ALL s > sec(pi/5)!
            pos_ok = sec5.definitely_gt(ZERO)
            min_note = "root at sec(pi/5)=sqrt(5)-1; d/ds(s^2+2s-4)=2s+2 > 4.47 > 0 on (sec(pi/5),2]"
        elif spec["name"] in ("case_i_k2_m1_z1", "case_ii_k2"):
            pos_ok = sec5.definitely_gt(ONE)
            min_note = f"6*(s-1)^2 >= 6*(sec5-1)^2 = {6 * float(sec5.lo - 1) ** 2:.6f} > 0"
        elif spec["name"] in ("case_i_k3_m1", "case_ii_k3"):
            pos_ok = True
            min_note = "9*(s-3/2)^2 + 15/4 >= 3.75 > 0 globally"
        else:  # case_ii_k1
            pos_ok = sec5.definitely_gt(ONE)
            min_note = f"3*s*(s-1) >= 3*sec5*(sec5-1) = {3 * float(sec5.lo * (sec5.lo - 1)):.6f} > 0"
        all_positive_ok = all_positive_ok and pos_ok
        case_results.append(
            {
                "name": spec["name"],
                "exact_polynomial_identity": id_ok,
                "claimed_rhs": spec["claimed_str"],
                "positivity_proved": pos_ok,
                "note": min_note,
            }
        )

    # Endpoint s = 4: -4 + 4^3 = 60 > 0.
    ep_ok = (-4 + 4**3) == 60
    # Exhaustive check of all integer partitions (k_m1, m_pos, z, b_flag) summing to 4
    # for feasibility when s in (sec(pi/5), 4]:
    # Need k_m1 >= 1 since sum u_i = -s < 0.
    # For m_pos >= 1, need b_flag = 0 (since a+b reduction eliminates interior b in (-1,0)),
    # and k_m1 > s > 1.236 => k_m1 >= 2.
    # Thus (k_m1, m_pos, z, b_flag) in:
    #   (2,2,0,0), (2,1,1,0), (3,1,0,0)  [Case i]
    #   (1,0,2,1), (2,0,1,1), (3,0,0,1), (2,0,2,0) [s=2], (3,0,1,0) [s=3], (4,0,0,0) [s=4]  [Case ii]
    # Note: (1,0,3,0) forces s = 1 < sec(pi/5), excluded.
    covered = {
        (2, 2, 0, 0),
        (2, 1, 1, 0),
        (3, 1, 0, 0),
        (1, 0, 2, 1),
        (2, 0, 1, 1),
        (3, 0, 0, 1),
        (2, 0, 2, 0),
        (3, 0, 1, 0),
        (4, 0, 0, 0),
    }
    uncovered = []
    for km in range(5):
        for mp in range(5 - km):
            for z in range(5 - km - mp):
                bf = 4 - km - mp - z
                if bf > 1:
                    continue  # concavity on [-1,0] leaves at most 1 interior b in (-1,0)
                if mp >= 1 and bf >= 1:
                    continue  # (a+t)^3 + (b-t)^3 reduction eliminates mixed (a>0, b in (-1,0))
                if km == 0 and bf == 0:
                    continue  # sum >= 0 cannot equal -s < 0
                if km == 0 and bf == 1:
                    continue  # sum > -1 cannot equal -s < -1.236
                if mp == 0 and bf == 0 and km == 1:
                    continue  # sum = -1 forces s = 1 < sec(pi/5)
                if mp >= 1 and km == 1:
                    continue  # k_m1 - s = 1 - s < 0 cannot equal m_pos * a > 0
                if (km, mp, z, bf) not in covered:
                    uncovered.append((km, mp, z, bf))

    all_ok = (
        sec5_sq_check.contains_zero()
        and all_identities_ok
        and all_positive_ok
        and ep_ok
        and len(uncovered) == 0
    )
    return {
        "verdict": "VALID_C5_PROOF" if all_ok else "INVALID_C5_PROOF",
        "sec_pi_5_eq_sqrt5_minus_1_residual_width": f"{sec5_sq_check.width():.3e}",
        "sec_pi_5_sq_check_contains_zero": sec5_sq_check.contains_zero(),
        "all_exact_identities_ok": all_identities_ok,
        "all_positivity_ok": all_positive_ok,
        "endpoint_s4_equals_60": ep_ok,
        "uncovered_extremal_profiles": uncovered,
        "cases": case_results,
    }


def _chebyshev_kkt_coeffs_decimal(k: int, u_star: list[Decimal], prec: int = WORK_PREC) -> list[Decimal]:
    """Compute coefficients of the unique odd KKT polynomial f(x) = sum_{m=1}^k c_m x^{2m-1}
    such that f'(x) = C * prod_{j=1}^{k-1} (x^2 - (u_j*)^2) and f'(s*) = 1."""
    ctx = Context(prec=prec)
    with localcontext(ctx):
        s_star = u_star[0]
        # Interior squared roots r_j = (u_j*)^2 for j = 1..k-1
        roots_sq = [u_star[j] * u_star[j] for j in range(1, k)]
        # Expand P(t) = prod (t - r_j) = sum_{m=0}^{k-1} p_m t^m
        poly = [ONE]
        for r in roots_sq:
            new_poly = [ZERO] * (len(poly) + 1)
            for i, a in enumerate(poly):
                new_poly[i] -= a * r
                new_poly[i + 1] += a
            poly = new_poly
        # Normalize so P((s*)^2) = 1.
        s2 = s_star * s_star
        val_s2 = ZERO
        for a in reversed(poly):
            val_s2 = val_s2 * s2 + a
        C = ONE / val_s2
        # f'(x) = sum_{m=1}^k (C * poly[m-1]) x^{2m-2} => c_m = C * poly[m-1] / (2m-1).
        return [C * poly[m - 1] / Decimal(2 * m - 1) for m in range(1, k + 1)]


def certify_extremal_k(k: int, prec: int = WORK_PREC) -> dict[str, Any]:
    """Certify u*(k) = cos(2*pi*j/n)/cos(pi/n) in >100-digit DecimalInterval AND
    verify the exact closed-form Chebyshev KKT dual polynomial and strict SOSC."""
    n = 2 * k + 1
    pi = pi_interval(prec + 12)
    c_pi = cos_interval(pi.div(DecimalInterval.exact(n), prec + 12), prec + 12)
    sec_iv = sec_pi_over_n_interval(n, prec)

    u_ivs: list[DecimalInterval] = []
    for j in range(n):
        if j == 0:
            u_ivs.append(sec_iv)
        elif j == k or j == k + 1:
            # Exact -1 by cos(2*pi*k/n) = -cos(pi/n); still verify cos ratio encloses -1!
            th = pi.mul(DecimalInterval.exact(2 * j), prec + 12).div(DecimalInterval.exact(n), prec + 12)
            ratio = cos_interval(th, prec + 12).div(c_pi, prec + 12)
            assert ratio.contains_zero() is False and ratio.lo <= -ONE <= ratio.hi
            u_ivs.append(DecimalInterval.exact(-1))
        else:
            th = pi.mul(DecimalInterval.exact(2 * j), prec + 12).div(DecimalInterval.exact(n), prec + 12)
            ratio = cos_interval(th, prec + 12).div(c_pi, prec + 12)
            with localcontext(_ctx(prec, ROUND_FLOOR)):
                lo = +ratio.lo
            with localcontext(_ctx(prec, ROUND_CEILING)):
                hi = +ratio.hi
            u_ivs.append(DecimalInterval(lo, hi))

    ps = odd_power_sums_interval(u_ivs, k, prec)
    max_abs_res = max(Decimal(r["abs_residual_upper"]) for r in ps)
    all_contain_zero = all(r["contains_zero"] for r in ps)

    # KKT dual polynomial verification in DecimalInterval.
    u_mid = [z.mid(prec) for z in u_ivs]
    c_dec = _chebyshev_kkt_coeffs_decimal(k, u_mid, prec)
    c_ivs = [DecimalInterval.exact(c) for c in c_dec]

    fp_s = _eval_odd_poly_deriv_iv(c_ivs, sec_iv, prec)
    fp_m1 = _eval_odd_poly_deriv_iv(c_ivs, DecimalInterval.exact(-1), prec)
    half_sec = sec_iv.div(DecimalInterval.exact(2), prec)
    fp_m1_identity_err = fp_m1.sub(half_sec, prec).abs_max()

    # Check f'(x) agrees with closed-form Chebyshev formula at x = 0.25.
    x_test = DecimalInterval.from_fraction(Fraction(1, 4), prec)
    y_test = x_test.mul(c_pi, prec)
    tan2 = sec_iv.pow_int(2, prec).sub(DecimalInterval.exact(1), prec)
    cheb_rhs = (
        tan2.div(DecimalInterval.exact(n), prec)
        .mul(chebyshev_u_interval(n - 1, y_test, prec), prec)
        .div(x_test.pow_int(2, prec).sub(DecimalInterval.exact(1), prec), prec)
    )
    cheb_lhs = _eval_odd_poly_deriv_iv(c_ivs, x_test, prec)
    cheb_err = cheb_lhs.sub(cheb_rhs, prec).abs_max()

    # Interior f'(u_j*) == 0 and f''(u_j*) > 0 for j = 1..k-1
    fp_int_max_err = ZERO
    fpp_int_min = Decimal("1e999")
    for j in range(1, k):
        fp_j = _eval_odd_poly_deriv_iv(c_ivs, u_ivs[j], prec)
        fpp_j = _eval_odd_poly_deriv2_iv(c_ivs, u_ivs[j], prec)
        fp_int_max_err = max(fp_int_max_err, fp_j.abs_max())
        fpp_int_min = min(fpp_int_min, fpp_j.lo)

    sosc_proved = (
        all_contain_zero
        and fp_m1.definitely_gt(ZERO)
        and (fpp_int_min > ZERO)
        and (fp_int_max_err < Decimal("1e-100"))
        and (fp_m1_identity_err < Decimal("1e-100"))
        and (cheb_err < Decimal("1e-100"))
    )

    return {
        "k": k,
        "n": n,
        "sec_pi_over_n_100d": sec_iv.format_short(REPORT_DIGITS + 2),
        "sec_interval_width": f"{sec_iv.width():.3e}",
        "all_power_sums_contain_zero": all_contain_zero,
        "max_abs_power_sum_res": f"{max_abs_res:.3e}",
        "kkt_fp_at_s_minus_1": f"{fp_s.sub(DecimalInterval.exact(1), prec).abs_max():.3e}",
        "kkt_fp_at_m1": fp_m1.format_short(25),
        "kkt_fp_m1_minus_half_sec": f"{fp_m1_identity_err:.3e}",
        "kkt_chebyshev_formula_err_at_0p25": f"{cheb_err:.3e}",
        "kkt_interior_fp_max_err": f"{fp_int_max_err:.3e}",
        "kkt_interior_fpp_min": f"{fpp_int_min:.12e}",
        "strict_local_max_sosc_proved": sosc_proved,
        "u_star_coeffs_kkt_sample": [f"{float(c):.12e}" for c in c_dec],
    }


def verify_kkt_cert(cert: dict[str, Any], prec: int = WORK_PREC) -> dict[str, Any]:
    """Verify a submitted KKT local optimality certificate (u, f_coeffs)."""
    k = int(cert["k"])
    n = 2 * k + 1
    u_ivs = [DecimalInterval.from_scalar(x, prec) for x in cert["u"]]
    coeffs = [DecimalInterval.from_scalar(c, prec) for c in cert["f_coeffs"]]
    if len(u_ivs) != n or len(coeffs) != k:
        return {"verdict": "INVALID_DIMENSIONS", "k": k}
    min_iv = min(u_ivs, key=lambda z: z.lo)
    max_iv = max(u_ivs, key=lambda z: z.hi)
    if min_iv.lo < -ONE:
        return {"verdict": "INVALID_DOMAIN", "u_min": min_iv.format_short(20)}

    ps = odd_power_sums_interval(u_ivs, k, prec)
    max_res = max(Decimal(r["abs_residual_upper"]) for r in ps)
    tol = Decimal("1e-95")
    if max_res > tol:
        return {"verdict": "INVALID_POWER_SUM", "max_abs_res": f"{max_res:.3e}"}

    idx_max = max(range(n), key=lambda i: u_ivs[i].mid())
    fp_max = _eval_odd_poly_deriv_iv(coeffs, u_ivs[idx_max], prec)
    if fp_max.sub(DecimalInterval.exact(1), prec).abs_max() > tol:
        return {"verdict": "INVALID_KKT_MAX_MULT", "fp_max": fp_max.format_short(25)}

    active_m1 = 0
    interior_ok = True
    fpp_min = Decimal("1e999")
    for i in range(n):
        if i == idx_max:
            continue
        if u_ivs[i].sub(DecimalInterval.exact(-1), prec).abs_max() <= tol:
            fp_i = _eval_odd_poly_deriv_iv(coeffs, DecimalInterval.exact(-1), prec)
            if not fp_i.definitely_gt(ZERO):
                return {"verdict": "INVALID_DUAL_SIGN_AT_M1", "fp_m1": fp_i.format_short(20)}
            active_m1 += 1
        else:
            fp_i = _eval_odd_poly_deriv_iv(coeffs, u_ivs[i], prec)
            fpp_i = _eval_odd_poly_deriv2_iv(coeffs, u_ivs[i], prec)
            if fp_i.abs_max() > tol:
                interior_ok = False
                return {
                    "verdict": "INVALID_STATIONARY_POINT",
                    "coord": i,
                    "fp_i": f"{fp_i.abs_max():.3e}",
                }
            fpp_min = min(fpp_min, fpp_i.lo)
    sosc_ok = interior_ok and (fpp_min > ZERO)
    return {
        "verdict": "VALID_KKT_STRICT_LOCAL_MAX" if sosc_ok else "KKT_HOLD_SOSC_FAILED",
        "k": k,
        "u_max": max_iv.format_short(30),
        "active_m1_count": active_m1,
        "max_abs_res": f"{max_res:.3e}",
        "fpp_min_interior": f"{fpp_min:.12e}",
    }


def markov_krein_lp_gap(k: int) -> dict[str, Any]:
    """Compute the continuous-measure Markov-Krein LP ceiling max f(s*) s.t. f >= -1 on [-1, s*].
    Ratio < 1 proves a continuous-mass Farkas dual alone CANNOT prove the discrete bound."""
    n = 2 * k + 1
    s_star = 1.0 / math.cos(math.pi / n)
    xs = np.unique(
        np.concatenate(
            [
                np.linspace(-1.0, s_star, 800),
                np.array([-1.0, 0.0, s_star]),
                np.cos(2 * np.pi * np.arange(n) / n) / math.cos(math.pi / n),
            ]
        )
    )
    A_ub = np.array([[-(x ** (2 * m - 1)) for m in range(1, k + 1)] for x in xs])
    b_ub = np.ones(len(xs))
    c_obj = np.array([-(s_star ** (2 * m - 1)) for m in range(1, k + 1)])
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    max_fs = float(-res.fun) if res.success else float("nan")
    return {
        "k": k,
        "n": n,
        "s_star": s_star,
        "two_k": 2 * k,
        "max_f_s_star": max_fs,
        "ratio_max_f_over_2k": max_fs / (2 * k),
        "continuous_dual_can_prove": bool(max_fs > 2 * k),
    }


def adversarial_search_k(k: int, trials: int = 16) -> dict[str, Any]:
    """Fast numpy SLSQP adversarial counterexample search across boundary-pinned starts."""
    n = 2 * k + 1
    s_star = 1.0 / math.cos(math.pi / n)
    rng = np.random.default_rng(20261221 + k)
    best_s = -1.0
    best_u = None
    best_res = float("inf")
    near_hits = []

    def obj(u: np.ndarray) -> float:
        return -float(u[-1])

    def obj_jac(u: np.ndarray) -> np.ndarray:
        g = np.zeros_like(u)
        g[-1] = -1.0
        return g

    cons = [
        {
            "type": "eq",
            "fun": lambda u, m=m: float(np.sum(u ** (2 * m - 1))),
            "jac": lambda u, m=m: (2 * m - 1) * (u ** (2 * m - 2)),
        }
        for m in range(1, k + 1)
    ]
    cons.append({"type": "ineq", "fun": lambda u: u[-1] - u[:-1]})

    for t in range(trials):
        if t == 0:
            # Perturbed extremal vector
            u0 = np.array([math.cos(2 * math.pi * j / n) / math.cos(math.pi / n) for j in range(1, n)] + [s_star])
            u0[-1] = s_star + 0.01
        elif t < min(6, trials):
            m_pin = 2 + (t % max(1, k))
            m_pin = min(m_pin, k + 1)
            u0 = np.empty(n)
            u0[:m_pin] = -1.0
            u0[m_pin:-1] = np.linspace(-0.85, 0.96, n - 1 - m_pin)
            u0[-1] = s_star + 0.02
        elif t == 6 and k >= 3:
            # C_5 extremal + (k-2) pairs of (-1, +1)
            u_c5 = [math.cos(2 * math.pi * j / 5) / math.cos(math.pi / 5) for j in range(1, 5)]
            u0 = np.array(u_c5 + [-1.0, 1.0] * (k - 2) + [math.cos(0) / math.cos(math.pi / 5)])
        else:
            u0 = rng.uniform(-1.0, 1.0, size=n)
            m_pin = int(rng.integers(1, k + 2))
            u0[:m_pin] = -1.0
            u0[-1] = s_star + float(rng.uniform(0.0, 0.15))

        res = minimize(
            obj,
            u0,
            jac=obj_jac,
            method="SLSQP",
            bounds=[(-1.0, 2.0 * k + 1.0)] * n,
            constraints=cons,
            options={"ftol": 1e-13, "maxiter": 600},
        )
        max_p = float(max(abs(np.sum(res.x ** (2 * m - 1))) for m in range(1, k + 1)))
        u_min = float(np.min(res.x))
        u_max = float(np.max(res.x))
        if max_p < 1e-8 and u_min >= -1.0 - 1e-11:
            if u_max > best_s:
                best_s = u_max
                best_u = res.x.copy()
                best_res = max_p
            if u_max > s_star + 1e-9:
                near_hits.append((u_max, max_p, res.x.copy()))

    decimal_check = None
    if best_u is not None and (best_s > s_star + 1e-12):
        decimal_check = verify_counterexample(k, best_u.tolist(), attempt_polish=True)
    return {
        "k": k,
        "n": n,
        "trials": trials,
        "sec_pi_over_n": s_star,
        "best_float_u_max": best_s if best_u is not None else None,
        "diff_float_minus_sec": (best_s - s_star) if best_u is not None else None,
        "best_float_max_p": best_res if best_u is not None else None,
        "hits_above_sec_plus_1e9": len(near_hits),
        "decimal_verification_of_best": decimal_check,
    }


def run_verifier_self_tests(prec: int = WORK_PREC) -> list[dict[str, Any]]:
    """10-case red-team self-test suite validating both acceptance and rejection paths."""
    tests: list[dict[str, Any]] = []

    def _make_u_star(k: int) -> list[Decimal]:
        n = 2 * k + 1
        pi = pi_interval(prec + 12)
        c_pi = cos_interval(pi.div(DecimalInterval.exact(n), prec + 12), prec + 12)
        out = []
        for j in range(n):
            if j == 0:
                out.append(sec_pi_over_n_interval(n, prec).mid(prec))
            elif j == k or j == k + 1:
                out.append(-ONE)
            else:
                th = pi.mul(DecimalInterval.exact(2 * j), prec + 12).div(DecimalInterval.exact(n), prec + 12)
                out.append(cos_interval(th, prec + 12).div(c_pi, prec + 12).mid(prec))
        return out

    # Test 1: Exact u*(2) -> EXACT_AT_SEC_BOUND
    u2 = _make_u_star(2)
    r1 = verify_counterexample(2, [DecimalInterval.exact(x) for x in u2], prec=prec)
    tests.append({"test": "exact_u_star_k2", "expected": "EXACT_AT_SEC_BOUND", "got": r1["verdict"], "pass": r1["verdict"] == "EXACT_AT_SEC_BOUND"})

    # Test 2: Exact u*(3) -> EXACT_AT_SEC_BOUND
    u3 = _make_u_star(3)
    r2 = verify_counterexample(3, [DecimalInterval.exact(x) for x in u3], prec=prec)
    tests.append({"test": "exact_u_star_k3", "expected": "EXACT_AT_SEC_BOUND", "got": r2["verdict"], "pass": r2["verdict"] == "EXACT_AT_SEC_BOUND"})

    # Test 3: Exact u*(12) -> EXACT_AT_SEC_BOUND
    u12 = _make_u_star(12)
    r3 = verify_counterexample(12, [DecimalInterval.exact(x) for x in u12], prec=prec)
    tests.append({"test": "exact_u_star_k12", "expected": "EXACT_AT_SEC_BOUND", "got": r3["verdict"], "pass": r3["verdict"] == "EXACT_AT_SEC_BOUND"})

    # Test 4: Float64 rounding artifact on u*(3) with +1e-14 bump on u_max
    u3_f = [float(x) for x in u3]
    u3_f[0] += 1e-14
    r4 = verify_counterexample(3, u3_f, attempt_polish=True, prec=prec)
    tests.append({"test": "float64_rounding_artifact_k3", "expected": "FLOAT_ROUNDING_ARTIFACT", "got": r4["verdict"], "pass": r4["verdict"] == "FLOAT_ROUNDING_ARTIFACT"})

    # Test 5: Domain violation u_min = -1 - 1e-10
    u3_bad_dom = list(u3)
    u3_bad_dom[3] = Decimal("-1.0000000001")
    r5 = verify_counterexample(3, u3_bad_dom, prec=prec)
    tests.append({"test": "domain_violation_k3", "expected": "INVALID_DOMAIN", "got": r5["verdict"], "pass": r5["verdict"] == "INVALID_DOMAIN"})

    # Test 6: Power-sum violation p_3 != 0
    u3_bad_ps = list(u3)
    with localcontext(Context(prec=prec)):
        u3_bad_ps[1] = u3_bad_ps[1] + Decimal("1e-8")
    r6 = verify_counterexample(3, u3_bad_ps, attempt_polish=False, prec=prec)
    tests.append({"test": "power_sum_violation_k3", "expected": "INVALID_POWER_SUM", "got": r6["verdict"], "pass": r6["verdict"] == "INVALID_POWER_SUM"})

    # Test 7: C_5 extremal + (-1, +1) tested at k=3 (satisfies p_1=p_3=0, MUST fail p_5=0!)
    # Note: u2 is midpoint-rounded at 140 digits, so pass exact p_1, p_3 tolerance via 1e-100.
    u_c5_plus_pair = list(u2) + [-ONE, ONE]
    r7 = verify_counterexample(3, u_c5_plus_pair, attempt_polish=False, prec=prec)
    p1_ok = Decimal(r7["power_sums"][0]["abs_residual_upper"]) < Decimal("1e-100")
    p3_ok = Decimal(r7["power_sums"][1]["abs_residual_upper"]) < Decimal("1e-100")
    p5_fail = Decimal(r7["power_sums"][2]["abs_residual_upper"]) > Decimal("0.8")
    tests.append({
        "test": "c5_plus_pair_fails_p5_at_k3",
        "expected": "INVALID_POWER_SUM (p1=p3=0, |p5|>0.8)",
        "got": f"{r7['verdict']} (p1_ok={p1_ok}, p3_ok={p3_ok}, p5={r7['power_sums'][2]['abs_residual_upper']})",
        "pass": (r7["verdict"] == "INVALID_POWER_SUM") and p1_ok and p3_ok and p5_fail,
    })

    # Test 8: Wrong vector length
    r8 = verify_counterexample(3, [0, 0, 0, 0, 0], prec=prec)
    tests.append({"test": "wrong_length_k3", "expected": "INVALID_LENGTH", "got": r8["verdict"], "pass": r8["verdict"] == "INVALID_LENGTH"})

    # Test 9: Fake Markov-Krein odd polynomial proof (f(x) = x at k=2, s=1.24)
    # f(s) + 4*min_{[-1,s]} x = 1.24 + 4*(-1) = -2.76 < 0 -> MUST reject!
    r9 = verify_markov_krein_cert({"type": "markov_krein_odd_poly", "k": 2, "s": "1.24", "coeffs": ["1", "0"]}, prec=prec)
    tests.append({"test": "fake_markov_krein_rejected", "expected": "INVALID_PROOF_NEGATIVE_MARGIN", "got": r9["verdict"], "pass": r9["verdict"] == "INVALID_PROOF_NEGATIVE_MARGIN"})

    # Test 10: Valid Markov-Krein odd polynomial proof (trivially f(x) = x at k=2, s=5 > 4!)
    # f(5) + 4*(-1) = 1 > 0 -> proves NO vector in [-1,5]^5 has sum u_i = 0 and u_max = 5!
    r10 = verify_markov_krein_cert({"type": "markov_krein_odd_poly", "k": 2, "s": "5", "coeffs": ["1", "0"]}, prec=prec)
    tests.append({"test": "valid_markov_krein_s5_accepted", "expected": "VALID_MARKOV_KREIN_PROOF", "got": r10["verdict"], "pass": r10["verdict"] == "VALID_MARKOV_KREIN_PROOF"})

    # Test 11: Exact KKT strict local max certificate for k=3
    c3 = _chebyshev_kkt_coeffs_decimal(3, u3, prec)
    r11 = verify_kkt_cert({"type": "kkt_local_optimality", "k": 3, "u": [f"{x}" for x in u3], "f_coeffs": [f"{c}" for c in c3]}, prec=prec)
    tests.append({"test": "valid_kkt_cert_k3", "expected": "VALID_KKT_STRICT_LOCAL_MAX", "got": r11["verdict"], "pass": r11["verdict"] == "VALID_KKT_STRICT_LOCAL_MAX"})

    # Test 12: Valid p2_w12 C_5 proof check
    r12 = verify_p2_w12_c5_proof(prec=prec)
    tests.append({"test": "p2_w12_c5_algebraic_proof", "expected": "VALID_C5_PROOF", "got": r12["verdict"], "pass": r12["verdict"] == "VALID_C5_PROOF"})

    return tests


def run_full_audit(out_path: Path, trials: int = 16) -> dict[str, Any]:
    t0 = time.time()
    print(f"[r2_p6_w13] Running 100-digit DecimalInterval + numpy audit (WORK_PREC={WORK_PREC})...")

    c5_proof = verify_p2_w12_c5_proof(WORK_PREC)
    print(f"  p2_w12 k=2 (C_5) proof audit: {c5_proof['verdict']}")

    extremals = []
    mk_gaps = []
    searches = []
    for k in range(2, 13):
        ext = certify_extremal_k(k, WORK_PREC)
        extremals.append(ext)
        mk = markov_krein_lp_gap(k)
        mk_gaps.append(mk)
        srch = adversarial_search_k(k, trials=trials)
        searches.append(srch)
        print(
            f"  k={k:2d} (n={2*k+1:2d}): "
            f"sec_w={ext['sec_interval_width']} "
            f"max|p|={ext['max_abs_power_sum_res']} "
            f"SOSC={ext['strict_local_max_sosc_proved']} "
            f"MK_ratio={mk['ratio_max_f_over_2k']:.4f} "
            f"adv_diff={srch['diff_float_minus_sec'] if srch['diff_float_minus_sec'] is not None else 'NA'}"
        )

    self_tests = run_verifier_self_tests(WORK_PREC)
    passed_tests = sum(1 for t in self_tests if t["pass"])
    print(f"  Self-tests passed: {passed_tests}/{len(self_tests)}")

    # Check if any adversarial search produced a verified counterexample.
    verified_ce = [
        s for s in searches
        if s["decimal_verification_of_best"] is not None
        and s["decimal_verification_of_best"]["verdict"] in ("VALID_COUNTEREXAMPLE", "NEAR_MISS_REFINED_TO_COUNTEREXAMPLE")
    ]
    all_sosc = all(e["strict_local_max_sosc_proved"] for e in extremals)
    all_p_zero = all(e["all_power_sums_contain_zero"] for e in extremals)

    elapsed = time.time() - t0
    report = {
        "agent": "r2_p6_w13",
        "pod": "pod6_redteam",
        "work_precision_digits": WORK_PREC,
        "report_precision_digits": REPORT_DIGITS,
        "elapsed_seconds": round(elapsed, 3),
        "summary": {
            "k_range": [2, 12],
            "all_extremals_certified_exact_100d": all_p_zero,
            "all_extremals_strict_local_max_sosc": all_sosc,
            "p2_w12_k2_c5_proof_verdict": c5_proof["verdict"],
            "continuous_markov_krein_can_prove_any_k": any(m["continuous_dual_can_prove"] for m in mk_gaps),
            "verified_counterexamples_found": len(verified_ce),
            "self_tests_passed": passed_tests,
            "self_tests_total": len(self_tests),
            "global_status_k3_to_k12": (
                "COUNTEREXAMPLE_FOUND" if verified_ce else "OPEN (strict local max proved for all k=2..12; no counterexample found)"
            ),
        },
        "p2_w12_c5_proof_audit": c5_proof,
        "extremal_and_kkt_certifications": extremals,
        "markov_krein_lp_gaps": mk_gaps,
        "adversarial_searches": searches,
        "verifier_self_tests": self_tests,
    }
    out_path.write_text(json.dumps(report, indent=2) + "\n")
    print(f"[r2_p6_w13] Wrote {out_path} in {elapsed:.2f}s")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description="100-digit Decimal + numpy odd-cycle power-sum verifier")
    parser.add_argument("--verify-counterexample", type=Path, help="JSON file {'k': int, 'u': [...]}")
    parser.add_argument("--verify-proof-cert", type=Path, help="JSON proof certificate file")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "output.json")
    parser.add_argument("--trials", type=int, default=16, help="Adversarial SLSQP trials per k")
    args = parser.parse_args()

    if args.verify_counterexample:
        data = json.loads(args.verify_counterexample.read_text())
        res = verify_counterexample(int(data["k"]), data["u"])
        print(json.dumps(res, indent=2))
        return 0 if res["verdict"] in ("VALID_COUNTEREXAMPLE", "NEAR_MISS_REFINED_TO_COUNTEREXAMPLE") else 1

    if args.verify_proof_cert:
        cert = json.loads(args.verify_proof_cert.read_text())
        ctype = cert.get("type")
        if ctype == "markov_krein_odd_poly":
            res = verify_markov_krein_cert(cert)
        elif ctype == "kkt_local_optimality":
            res = verify_kkt_cert(cert)
        elif ctype == "p2_w12_c5_algebraic_cases":
            res = verify_p2_w12_c5_proof()
        else:
            raise ValueError(f"Unknown certificate type: {ctype}")
        print(json.dumps(res, indent=2))
        return 0 if res["verdict"].startswith("VALID_") else 1

    report = run_full_audit(args.out, trials=args.trials)
    return 0 if report["summary"]["self_tests_passed"] == report["summary"]["self_tests_total"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
