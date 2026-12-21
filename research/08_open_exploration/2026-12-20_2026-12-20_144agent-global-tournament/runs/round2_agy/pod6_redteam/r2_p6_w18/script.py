#!/usr/bin/env python3
"""Standalone exact Z[rho] verification of Galois conjugates, norm formula,
minimal polynomials, and non-integrality of vartheta(C_7)^d for d = 1..20.

Uses only Python stdlib with exact arbitrary-precision integers (Z[rho] ring
arithmetic) and exact rational intervals (fractions.Fraction), plus an
independent 120-digit Decimal trigonometric cross-check.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any


# Minimal polynomial of rho = 2 cos(pi/7):
#   rho^3 - rho^2 - 2*rho + 1 = 0
# Reduction rules:
#   rho^3 = -1 + 2*rho + 1*rho^2
#   rho^4 = rho * (-1 + 2*rho + rho^2) = -1 + 1*rho + 3*rho^2
@dataclass(frozen=True)
class ZRho:
    """Exact element a + b*rho + c*rho^2 in Z[rho] = O_{Q(2 cos(pi/7))}."""

    a: int
    b: int
    c: int

    def __add__(self, other: ZRho) -> ZRho:
        return ZRho(self.a + other.a, self.b + other.b, self.c + other.c)

    def __sub__(self, other: ZRho) -> ZRho:
        return ZRho(self.a - other.a, self.b - other.b, self.c - other.c)

    def __neg__(self) -> ZRho:
        return ZRho(-self.a, -self.b, -self.c)

    def __mul__(self, other: ZRho | int) -> ZRho:
        if isinstance(other, int):
            return ZRho(self.a * other, self.b * other, self.c * other)
        a0, a1, a2 = self.a, self.b, self.c
        b0, b1, b2 = other.a, other.b, other.c
        p0 = a0 * b0
        p1 = a0 * b1 + a1 * b0
        p2 = a0 * b2 + a1 * b1 + a2 * b0
        p3 = a1 * b2 + a2 * b1
        p4 = a2 * b2
        # Reduce using rho^3 = -1 + 2*rho + rho^2 and rho^4 = -1 + rho + 3*rho^2
        return ZRho(
            p0 - p3 - p4,
            p1 + 2 * p3 + p4,
            p2 + p3 + 3 * p4,
        )

    def __rmul__(self, other: int) -> ZRho:
        return self.__mul__(other)

    def __pow__(self, exp: int) -> ZRho:
        if exp < 0:
            raise ValueError("negative exponent not supported in Z[rho]")
        res = ONE
        base = self
        e = exp
        while e > 0:
            if e & 1:
                res = res * base
            e >>= 1
            if e:
                base = base * base
        return res

    def is_int(self) -> bool:
        return self.b == 0 and self.c == 0

    def as_int(self) -> int:
        if not self.is_int():
            raise ValueError(f"Element {self} is not a rational integer")
        return self.a

    def coeffs(self) -> list[int]:
        return [self.a, self.b, self.c]

    def format_poly(self) -> str:
        terms: list[str] = []
        for idx, coeff in enumerate((self.a, self.b, self.c)):
            if coeff == 0:
                continue
            sign = "-" if coeff < 0 else "+"
            mag = abs(coeff)
            if idx == 0:
                body = f"{mag}"
            elif idx == 1:
                body = "rho" if mag == 1 else f"{mag}*rho"
            else:
                body = "rho^2" if mag == 1 else f"{mag}*rho^2"
            if not terms:
                terms.append(f"-{body}" if coeff < 0 else body)
            else:
                terms.append(f" {sign} {body}")
        return "".join(terms) if terms else "0"


ZERO = ZRho(0, 0, 0)
ONE = ZRho(1, 0, 0)
RHO = ZRho(0, 1, 0)
RHO2 = ZRho(0, 0, 1)

# Galois automorphisms of Q(rho)/Q = C_3:
#   sigma(rho)   = 2 cos(3*pi/7) = rho^3 - 3*rho = -1 - rho + rho^2
#   sigma^2(rho) = 2 cos(5*pi/7) = 2 - rho^2
SIGMA_RHO = ZRho(-1, -1, 1)
SIGMA2_RHO = ZRho(2, 0, -1)


def apply_auto(x: ZRho, img_rho: ZRho) -> ZRho:
    return ZRho(x.a, 0, 0) + img_rho * x.b + (img_rho * img_rho) * x.c


def sigma(x: ZRho) -> ZRho:
    return apply_auto(x, SIGMA_RHO)


def sigma2(x: ZRho) -> ZRho:
    return apply_auto(x, SIGMA2_RHO)


def galois_invariants(x: ZRho) -> tuple[int, int, int]:
    """Return exact integer (trace, e2, norm) of x in Z[rho]."""
    x1 = x
    x2 = sigma(x)
    x3 = sigma2(x)
    tr = (x1 + x2 + x3).as_int()
    e2 = (x1 * x2 + x2 * x3 + x3 * x1).as_int()
    nm = (x1 * x2 * x3).as_int()
    return tr, e2, nm


def eval_int_poly_zrho(coeffs_asc: list[int], x: ZRho) -> ZRho:
    acc = ZERO
    for c in reversed(coeffs_asc):
        acc = acc * x + ZRho(c, 0, 0)
    return acc


def eval_int_poly_int(coeffs_asc: list[int], x: int) -> int:
    acc = 0
    for c in reversed(coeffs_asc):
        acc = acc * x + c
    return acc


def eval_int_poly_frac(coeffs_asc: list[int], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs_asc):
        acc = acc * x + c
    return acc


def cubic_discriminant_from_invariants(tr: int, e2: int, nm: int) -> int:
    """Discriminant of x^3 - tr*x^2 + e2*x - nm."""
    b, c, d = -tr, e2, -nm
    return (
        b * b * c * c
        - 4 * c * c * c
        - 4 * b * b * b * d
        - 27 * d * d
        + 18 * b * c * d
    )


def det3(m: list[list[int]]) -> int:
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def v_p(n: int, p: int) -> int:
    if n == 0:
        raise ValueError("v_p(0) is infinite")
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def exact_div_zrho_by_ramified(x: ZRho, pi: ZRho) -> ZRho:
    """Exact division x / pi in Z[rho] using N(pi) = 7: x * sigma(pi) * sigma2(pi) / 7."""
    cofactor = sigma(pi) * sigma2(pi)
    num = x * cofactor
    nm_pi = galois_invariants(pi)[2]
    assert nm_pi == 7
    assert num.a % 7 == 0 and num.b % 7 == 0 and num.c % 7 == 0, f"{x} not divisible by {pi}"
    q = ZRho(num.a // 7, num.b // 7, num.c // 7)
    assert q * pi == x
    return q


def bisect_root_interval(
    coeffs_asc: list[int],
    lo: Fraction,
    hi: Fraction,
    iters: int = 260,
) -> tuple[Fraction, Fraction]:
    """Bisect a simple root bracketed by (lo, hi) with opposite endpoint signs."""
    flo = eval_int_poly_frac(coeffs_asc, lo)
    fhi = eval_int_poly_frac(coeffs_asc, hi)
    assert flo != 0 and fhi != 0 and (flo < 0) != (fhi < 0), "Invalid sign bracket"
    lo_neg = flo < 0
    for _ in range(iters):
        mid = (lo + hi) / 2
        fmid = eval_int_poly_frac(coeffs_asc, mid)
        assert fmid != 0, "Exact rational root discovered!"
        if (fmid < 0) == lo_neg:
            lo = mid
        else:
            hi = mid
    return lo, hi


def frac_floor(x: Fraction) -> int:
    return x.numerator // x.denominator


def frac_ceil(x: Fraction) -> int:
    return -((-x.numerator) // x.denominator)


def frac_to_decimal_str(x: Fraction, prec: int = 40, digits_after_dot: int = 20) -> str:
    with localcontext() as ctx:
        ctx.prec = prec
        val = Decimal(x.numerator) / Decimal(x.denominator)
        return f"{val:.{digits_after_dot}f}"


def decimal_pi(prec: int) -> Decimal:
    """Machin's formula: pi/4 = 4*atan(1/5) - atan(1/239)."""
    with localcontext() as ctx:
        ctx.prec = prec + 20

        def arctan_inv(q: int) -> Decimal:
            q2 = q * q
            term = Decimal(1) / Decimal(q)
            total = term
            n = 1
            while True:
                term = -term / q2
                add = term / (2 * n + 1)
                if add == 0:
                    break
                total += add
                n += 1
            return total

        pi_val = 4 * (4 * arctan_inv(5) - arctan_inv(239))
    with localcontext() as ctx:
        ctx.prec = prec
        return +pi_val


def decimal_cos(x: Decimal, prec: int) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = prec + 20
        x2 = x * x
        term = Decimal(1)
        total = term
        n = 1
        while True:
            term = -term * x2 / ((2 * n - 1) * (2 * n))
            if term == 0:
                break
            total += term
            n += 1
    with localcontext() as ctx:
        ctx.prec = prec
        return +total


def min_rational_root_check_pow7(coeffs_asc: list[int], d: int) -> tuple[bool, int]:
    """Check all 2*(2d+1) signed divisors of N_d = (-1)^d * 7^(2d)."""
    checked = 0
    for k in range(2 * d + 1):
        val = 7**k
        for cand in (val, -val):
            checked += 1
            if eval_int_poly_int(coeffs_asc, cand) == 0:
                return False, checked
    return True, checked


def verify_ring_and_galois() -> dict[str, Any]:
    f_rho_asc = [1, -2, -1, 1]  # x^3 - x^2 - 2x + 1
    assert eval_int_poly_zrho(f_rho_asc, RHO) == ZERO
    assert eval_int_poly_zrho(f_rho_asc, SIGMA_RHO) == ZERO
    assert eval_int_poly_zrho(f_rho_asc, SIGMA2_RHO) == ZERO

    # Verify sigma is a ring homomorphism and generates C_3
    basis = (ONE, RHO, RHO2)
    for x in basis:
        for y in basis:
            assert sigma(x + y) == sigma(x) + sigma(y)
            assert sigma(x * y) == sigma(x) * sigma(y)
            assert sigma2(x + y) == sigma2(x) + sigma2(y)
            assert sigma2(x * y) == sigma2(x) * sigma2(y)
        assert sigma(sigma(x)) == sigma2(x)
        assert sigma(sigma2(x)) == x
        assert sigma2(sigma(x)) == x
        assert sigma(sigma(sigma(x))) == x

    # Verify rho invariants and discriminant
    tr_r, e2_r, nm_r = galois_invariants(RHO)
    assert (tr_r, e2_r, nm_r) == (1, -2, -1)
    disc_zrho = cubic_discriminant_from_invariants(tr_r, e2_r, nm_r)
    assert disc_zrho == 49

    # Verify rho is a unit: rho * (2 + rho - rho^2) = 1
    rho_inv = ZRho(2, 1, -1)
    assert RHO * rho_inv == ONE
    assert galois_invariants(rho_inv) == (2, -1, -1)

    # Verify total ramification of 7 at pi = 2 + rho
    pi = ZRho(2, 1, 0)
    tr_pi, e2_pi, nm_pi = galois_invariants(pi)
    assert nm_pi == 7
    assert pi * sigma(pi) * sigma2(pi) == ZRho(7, 0, 0)
    u_pi = exact_div_zrho_by_ramified(
        exact_div_zrho_by_ramified(exact_div_zrho_by_ramified(ZRho(7, 0, 0), pi), pi), pi
    )
    assert u_pi * (pi**3) == ZRho(7, 0, 0)
    assert abs(galois_invariants(u_pi)[2]) == 1

    # Verify theta = vartheta(C_7) and thetabar = vartheta(Cbar_7)
    theta = ZRho(-1, 6, -2)
    thetabar = ZRho(5, 2, -2)
    assert (ZRho(2, 1, 0) * theta) == (7 * RHO)
    assert (ONE + 2 * rho_inv) == thetabar
    assert theta * thetabar == ZRho(7, 0, 0)

    # Exact minimal polynomials
    m_theta_asc = [49, -49, 7, 1]  # x^3 + 7x^2 - 49x + 49
    m_thetabar_asc = [7, 7, -7, 1]  # x^3 - 7x^2 + 7x + 7 (Eisenstein at p=7)
    for g in (ONE, SIGMA_RHO, SIGMA2_RHO):
        img = RHO if g == ONE else (SIGMA_RHO if g == SIGMA_RHO else SIGMA2_RHO)
        t_g = apply_auto(theta, img)
        tb_g = apply_auto(thetabar, img)
        assert eval_int_poly_zrho(m_theta_asc, t_g) == ZERO
        assert eval_int_poly_zrho(m_thetabar_asc, tb_g) == ZERO
        assert (ZRho(2, 0, 0) + img) * t_g == 7 * img

    tr_t, e2_t, nm_t = galois_invariants(theta)
    tr_tb, e2_tb, nm_tb = galois_invariants(thetabar)
    assert (tr_t, e2_t, nm_t) == (-7, -49, -49)
    assert (tr_tb, e2_tb, nm_tb) == (7, 7, -7)

    # Eisenstein criterion at p=7 for m_thetabar(x) = x^3 - 7x^2 + 7x + 7
    eisenstein_p7 = (
        m_thetabar_asc[3] == 1
        and all(c % 7 == 0 for c in m_thetabar_asc[:3])
        and (m_thetabar_asc[0] % 49 != 0)
    )
    assert eisenstein_p7

    # Exact p-adic valuation factor: theta = u_theta * pi^2, u_theta in Z[rho]^x
    u_theta = exact_div_zrho_by_ramified(exact_div_zrho_by_ramified(theta, pi), pi)
    assert u_theta * (pi**2) == theta
    assert galois_invariants(u_theta)[2] == -1

    # Exact unit w = theta^3 / 49 (relevant to d divisible by 3)
    t3 = theta**3
    assert t3.a % 49 == 0 and t3.b % 49 == 0 and t3.c % 49 == 0
    w_unit = ZRho(t3.a // 49, t3.b // 49, t3.c // 49)
    assert 49 * w_unit == t3
    assert galois_invariants(w_unit)[2] == -1
    assert not w_unit.is_int()

    # Verify index [Z[rho] : Z[theta]] == 56 from 3x3 basis change matrix
    idx1_det = abs(det3([ONE.coeffs(), theta.coeffs(), (theta * theta).coeffs()]))
    disc_t1 = cubic_discriminant_from_invariants(tr_t, e2_t, nm_t)
    assert disc_t1 == 49 * idx1_det * idx1_det == 153664
    assert idx1_det == 56

    return {
        "rho_minpoly_desc": [1, -1, -2, 1],
        "rho_minpoly_str": "x^3 - x^2 - 2*x + 1",
        "discriminant_Z_rho": disc_zrho,
        "galois_group": "C_3 (cyclic of order 3)",
        "sigma_rho": SIGMA_RHO.coeffs(),
        "sigma_rho_str": SIGMA_RHO.format_poly(),
        "sigma2_rho": SIGMA2_RHO.coeffs(),
        "sigma2_rho_str": SIGMA2_RHO.format_poly(),
        "rho_inverse": rho_inv.coeffs(),
        "rho_inverse_str": rho_inv.format_poly(),
        "ramified_uniformizer_pi": pi.coeffs(),
        "ramified_uniformizer_pi_str": pi.format_poly(),
        "norm_pi": nm_pi,
        "seven_over_pi_cubed_unit": u_pi.coeffs(),
        "theta_C7": theta.coeffs(),
        "theta_C7_str": theta.format_poly(),
        "theta_Cbar7": thetabar.coeffs(),
        "theta_Cbar7_str": thetabar.format_poly(),
        "theta_minpoly_desc": [1, 7, -49, 49],
        "theta_minpoly_str": "x^3 + 7*x^2 - 49*x + 49",
        "thetabar_minpoly_desc": [1, -7, 7, 7],
        "thetabar_minpoly_str": "x^3 - 7*x^2 + 7*x + 7",
        "thetabar_eisenstein_at_7": eisenstein_p7,
        "theta_invariants_tr_e2_norm": [tr_t, e2_t, nm_t],
        "thetabar_invariants_tr_e2_norm": [tr_tb, e2_tb, nm_tb],
        "theta_over_pi_sq_unit": u_theta.coeffs(),
        "theta_over_pi_sq_unit_str": u_theta.format_poly(),
        "theta_over_pi_sq_unit_norm": galois_invariants(u_theta)[2],
        "theta_cubed_over_49_unit": w_unit.coeffs(),
        "theta_cubed_over_49_unit_str": w_unit.format_poly(),
        "theta_cubed_over_49_unit_norm": galois_invariants(w_unit)[2],
        "index_Z_theta_in_Z_rho": idx1_det,
        "disc_theta_minpoly": disc_t1,
    }


def verify_root_intervals_and_trig() -> tuple[
    dict[str, tuple[Fraction, Fraction]],
    dict[str, tuple[Fraction, Fraction]],
    dict[str, Any],
]:
    f_rho_asc = [1, -2, -1, 1]
    m_theta_asc = [49, -49, 7, 1]

    # Exact rational brackets for rho_1, rho_2, rho_3
    r1 = bisect_root_interval(f_rho_asc, Fraction(7, 4), Fraction(2, 1))
    r2 = bisect_root_interval(f_rho_asc, Fraction(0, 1), Fraction(1, 1))
    r3 = bisect_root_interval(f_rho_asc, Fraction(-2, 1), Fraction(-1, 1))
    assert r3[1] < 0 < r2[0] < r2[1] < r1[0] < r1[1] < 2

    # Exact rational brackets for theta_1, theta_2, theta_3
    t1 = bisect_root_interval(m_theta_asc, Fraction(3, 1), Fraction(4, 1))
    t2 = bisect_root_interval(m_theta_asc, Fraction(1, 1), Fraction(2, 1))
    t3 = bisect_root_interval(m_theta_asc, Fraction(-12, 1), Fraction(-11, 1))
    # Strict modulus separation proved by exact rational intervals:
    #   0 < theta_2 < theta_1 < |theta_3|
    assert Fraction(0) < t2[0] < t2[1] < t1[0] < t1[1] < (-t3[1]) < (-t3[0])

    # Confirm f(r_i) mapped by 7r/(2+r) matches t_i
    def map_theta(r_iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        # 7r/(2+r) is strictly increasing on (-2, inf)
        assert r_iv[0] > -2
        return (7 * r_iv[0] / (2 + r_iv[0]), 7 * r_iv[1] / (2 + r_iv[1]))

    for r_iv, t_iv in ((r1, t1), (r2, t2), (r3, t3)):
        m_lo, m_hi = map_theta(r_iv)
        # Non-empty overlap proves they bracket the same unique root
        assert max(m_lo, t_iv[0]) <= min(m_hi, t_iv[1])

    # Independent 120-digit Decimal trigonometric cross-check
    prec = 120
    pi_d = decimal_pi(prec)
    max_dec_err = Decimal(0)
    max_f64_err = 0.0
    trig_checks: dict[str, Any] = {}
    with localcontext() as ctx:
        ctx.prec = prec
        for name, k, r_iv, t_iv in (
            ("theta_1", 1, r1, t1),
            ("theta_2", 3, r2, t2),
            ("theta_3", 5, r3, t3),
        ):
            r_dec = 2 * decimal_cos(Decimal(k) * pi_d / Decimal(7), prec)
            t_dec = (Decimal(7) * r_dec) / (Decimal(2) + r_dec)
            t_lo_d = Decimal(t_iv[0].numerator) / Decimal(t_iv[0].denominator)
            t_hi_d = Decimal(t_iv[1].numerator) / Decimal(t_iv[1].denominator)
            assert t_lo_d < t_dec < t_hi_d, f"Decimal mismatch for {name}"
            width_d = t_hi_d - t_lo_d
            max_dec_err = max(max_dec_err, width_d)

            r_f64 = 2.0 * math.cos(k * math.pi / 7.0)
            t_f64 = 7.0 * r_f64 / (2.0 + r_f64)
            f64_err = abs(t_f64 - float(t_dec))
            max_f64_err = max(max_f64_err, f64_err)

            trig_checks[name] = {
                "formula": f"7 * 2cos({k}*pi/7) / (2 + 2cos({k}*pi/7))",
                "rho_approx_20dp": frac_to_decimal_str(r_iv[0], digits_after_dot=20),
                "theta_approx_20dp": f"{t_dec:.20f}",
                "exact_bracket_width_log2": round(math.log2(float(width_d)), 2),
                "float64_abs_diff": f"{f64_err:.3e}",
            }

    # Verify sum and product in 120-digit Decimal
    with localcontext() as ctx:
        ctx.prec = prec
        ts = []
        for k in (1, 3, 5):
            r_dec = 2 * decimal_cos(Decimal(k) * pi_d / Decimal(7), prec)
            ts.append((Decimal(7) * r_dec) / (Decimal(2) + r_dec))
        dec_sum_err = abs((ts[0] + ts[1] + ts[2]) - Decimal(-7))
        dec_e2_err = abs((ts[0] * ts[1] + ts[1] * ts[2] + ts[2] * ts[0]) - Decimal(-49))
        dec_prod_err = abs((ts[0] * ts[1] * ts[2]) - Decimal(-49))
        assert dec_sum_err < Decimal("1e-110")
        assert dec_e2_err < Decimal("1e-110")
        assert dec_prod_err < Decimal("1e-110")

    return (
        {"rho_1": r1, "rho_2": r2, "rho_3": r3},
        {"theta_1": t1, "theta_2": t2, "theta_3": t3},
        {
            "exact_ordering_proved": "0 < theta_2 < theta_1 < |theta_3| (with theta_3 < 0 < theta_2 < theta_1)",
            "conjugates": trig_checks,
            "decimal_prec": prec,
            "max_bracket_width": f"{max_dec_err:.3e}",
            "max_float64_abs_diff": f"{max_f64_err:.3e}",
            "decimal_sum_err": f"{dec_sum_err:.3e}",
            "decimal_e2_err": f"{dec_e2_err:.3e}",
            "decimal_prod_err": f"{dec_prod_err:.3e}",
        },
    )


def main() -> None:
    ring_info = verify_ring_and_galois()
    _, theta_ivs, trig_info = verify_root_intervals_and_trig()

    theta = ZRho(-1, 6, -2)
    thetabar = ZRho(5, 2, -2)
    pi = ZRho(2, 1, 0)
    u_theta = exact_div_zrho_by_ramified(exact_div_zrho_by_ramified(theta, pi), pi)

    t1_lo, t1_hi = theta_ivs["theta_1"]
    t2_lo, t2_hi = theta_ivs["theta_2"]
    t3_lo, t3_hi = theta_ivs["theta_3"]

    # Reference floors from MASTER_OBSTRUCTION_MAP_2026-12-20.md §6 E3 (d=1..7)
    ref_floors_d1_7 = [3, 11, 36, 121, 401, 1333, 4424]

    # Exact trace recurrences:
    #   T_d    = -7*T_{d-1} + 49*T_{d-2} - 49*T_{d-3}   (T_0=3, T_1=-7, T_2=147)
    #   Tbar_d =  7*Tbar_{d-1} - 7*Tbar_{d-2} - 7*Tbar_{d-3} (Tbar_0=3, Tbar_1=7, Tbar_2=35)
    T_seq = [3, -7, 147]
    Tbar_seq = [3, 7, 35]

    rows: list[dict[str, Any]] = []
    alpha_d = ONE
    alphabar_d = ONE
    sig_t = sigma(theta)
    sig2_t = sigma2(theta)
    sig_d = ONE
    sig2_d = ONE
    u_d = ONE

    max_pow_bits = 0
    total_rrt_checked = 0

    for d in range(1, 21):
        alpha_d = alpha_d * theta
        alphabar_d = alphabar_d * thetabar
        sig_d = sig_d * sig_t
        sig2_d = sig2_d * sig2_t
        u_d = u_d * u_theta

        # Cross-check Galois action commutes with exponentiation
        c1 = alpha_d
        c2 = sigma(alpha_d)
        c3 = sigma2(alpha_d)
        assert c2 == sig_d
        assert c3 == sig2_d

        # Pairwise distinctness of all 3 Galois conjugates
        assert c1 != c2 and c2 != c3 and c1 != c3

        # Direct non-integrality in O_K = Z[rho]
        assert not alpha_d.is_int()

        # Product identity
        assert alpha_d * alphabar_d == ZRho(7**d, 0, 0)

        # Norm formulas
        tr_d, e2_d, nm_d = galois_invariants(alpha_d)
        tr_b, e2_b, nm_b = galois_invariants(alphabar_d)
        expected_nm = (-49) ** d
        expected_nm_b = (-7) ** d
        assert nm_d == expected_nm
        assert nm_d == ((-1) ** d) * (7 ** (2 * d))
        assert nm_b == expected_nm_b

        # Trace recurrence checks
        if d >= 3:
            T_seq.append(-7 * T_seq[d - 1] + 49 * T_seq[d - 2] - 49 * T_seq[d - 3])
            Tbar_seq.append(7 * Tbar_seq[d - 1] - 7 * Tbar_seq[d - 2] - 7 * Tbar_seq[d - 3])
        assert tr_d == T_seq[d]
        assert tr_b == Tbar_seq[d]
        # Complement duality relation: S_d = (-7)^d * Tr(thetabar^d)
        assert e2_d == ((-7) ** d) * tr_b

        # Exact minimal polynomial m_d(x) = x^3 - T_d x^2 + S_d x - N_d
        m_d_asc = [-nm_d, e2_d, -tr_d, 1]
        for conj in (c1, c2, c3):
            assert eval_int_poly_zrho(m_d_asc, conj) == ZERO

        # Exhaustive Rational Root Theorem check on all signed divisors of (-1)^d * 7^(2d)
        no_rat_root, n_checked = min_rational_root_check_pow7(m_d_asc, d)
        assert no_rat_root
        total_rrt_checked += n_checked

        # Exact p-adic valuation unit factorization: theta^d = u_d * pi^(2d)
        assert galois_invariants(u_d)[2] == (-1) ** d
        # Verify 7-adic valuations of symmetric functions
        v7_tr = v_p(tr_d, 7)
        v7_e2 = v_p(e2_d, 7)
        v7_nm = v_p(nm_d, 7)
        assert v7_tr >= math.ceil(2 * d / 3)
        assert v7_e2 >= math.ceil(4 * d / 3)
        assert v7_nm == 2 * d

        # Exact cubic discriminant: Delta(m_d) = 49 * idx_d^2 (since Q(theta^d) = Q(rho) is cyclic cubic)
        disc_d = cubic_discriminant_from_invariants(tr_d, e2_d, nm_d)
        assert disc_d > 0 and disc_d % 49 == 0
        q_disc = disc_d // 49
        idx_d = math.isqrt(q_disc)
        assert idx_d * idx_d == q_disc
        # Independently verify index from 3x3 basis change matrix [1, alpha_d, alpha_d^2]
        det_idx = abs(det3([ONE.coeffs(), alpha_d.coeffs(), (alpha_d * alpha_d).coeffs()]))
        assert det_idx == idx_d

        # Exact rational interval for theta_1^d, theta_2^d, theta_3^d
        p1_lo, p1_hi = t1_lo**d, t1_hi**d
        p2_lo, p2_hi = t2_lo**d, t2_hi**d
        if d % 2 == 0:
            # t3_lo < t3_hi < 0 => t3_hi^d < t3_lo^d
            p3_lo, p3_hi = t3_hi**d, t3_lo**d
            assert Fraction(0) < p2_hi < p1_lo < p1_hi < p3_lo
        else:
            p3_lo, p3_hi = t3_lo**d, t3_hi**d
            assert p3_hi < Fraction(0) < p2_hi < p1_lo < p1_hi

        fl = frac_floor(p1_lo)
        fl_hi = frac_floor(p1_hi)
        cl = frac_ceil(p1_lo)
        cl_hi = frac_ceil(p1_hi)
        assert fl == fl_hi and cl == cl_hi and cl == fl + 1

        # Cross-check sign change of m_d across (fl, cl)
        m_fl = eval_int_poly_int(m_d_asc, fl)
        m_cl = eval_int_poly_int(m_d_asc, cl)
        assert m_fl != 0 and m_cl != 0 and (m_fl < 0) != (m_cl < 0)

        if d <= 7:
            assert fl == ref_floors_d1_7[d - 1], f"Mismatch with MASTER_OBSTRUCTION_MAP at d={d}"

        # Distance to nearest integer from exact interval (guaranteed non-degenerate)
        dist_fl_lo = p1_lo - fl
        dist_fl_hi = p1_hi - fl
        dist_cl_lo = cl - p1_hi
        dist_cl_hi = cl - p1_lo
        if dist_fl_hi < dist_cl_lo:
            nearest_int = fl
            dist_lo, dist_hi = dist_fl_lo, dist_fl_hi
        elif dist_cl_hi < dist_fl_lo:
            nearest_int = cl
            dist_lo, dist_hi = dist_cl_lo, dist_cl_hi
        else:
            raise AssertionError(f"Ambiguous nearest integer at d={d}; increase bisection precision")

        # Liouville lower bound at nearest_int: |n - t1^d| >= |m_d(n)| / (|n - t2^d| * |n - t3^d|)
        abs_md_n = abs(eval_int_poly_int(m_d_asc, nearest_int))
        assert abs_md_n >= 1
        max_n_minus_t2 = max(abs(nearest_int - p2_lo), abs(nearest_int - p2_hi))
        max_n_minus_t3 = max(abs(nearest_int - p3_lo), abs(nearest_int - p3_hi))
        liouville_lb = Fraction(1) / (max_n_minus_t2 * max_n_minus_t3)
        assert dist_lo >= liouville_lb

        # Track maximum bit size
        max_pow_bits = max(max_pow_bits, abs(nm_d).bit_length(), abs(e2_d).bit_length(), abs(tr_d).bit_length())

        # Exact 12-digit display strings for theta_1^d, theta_2^d, theta_3^d
        with localcontext() as ctx:
            ctx.prec = 80
            t1_d_dec = Decimal(p1_lo.numerator) / Decimal(p1_lo.denominator)
            t2_d_dec = Decimal(p2_lo.numerator) / Decimal(p2_lo.denominator)
            t3_d_dec = Decimal(p3_lo.numerator) / Decimal(p3_lo.denominator)
            dist_dec = Decimal(dist_lo.numerator) / Decimal(dist_lo.denominator)
            liou_dec = Decimal(liouville_lb.numerator) / Decimal(liouville_lb.denominator)

        rows.append(
            {
                "d": d,
                "zrho_coeffs": alpha_d.coeffs(),
                "zrho_str": alpha_d.format_poly(),
                "sigma_coeffs": c2.coeffs(),
                "sigma2_coeffs": c3.coeffs(),
                "all_3_conjugates_distinct": True,
                "is_non_integer": True,
                "divisible_by_3": (d % 3 == 0),
                "trace_T_d": str(tr_d),
                "e2_S_d": str(e2_d),
                "norm_N_d": str(nm_d),
                "norm_equals_neg49_pow_d": True,
                "complement_norm_equals_neg7_pow_d": True,
                "v7_trace_e2_norm": [v7_tr, v7_e2, v7_nm],
                "min_poly_desc": [1, str(-tr_d), str(e2_d), str(-nm_d)],
                "rational_roots_checked": n_checked,
                "irreducible_over_Q_deg3": True,
                "index_Z_rho_over_Z_theta_d": str(idx_d),
                "disc_equals_49_times_index_sq": True,
                "floor": str(fl),
                "ceil": str(cl),
                "nearest_int": str(nearest_int),
                "dist_to_nearest_int_approx": f"{dist_dec:.12f}",
                "liouville_lb_approx": f"{liou_dec:.3e}",
                "theta1_pow_d_approx": f"{t1_d_dec:.10f}",
                "theta2_pow_d_approx": f"{t2_d_dec:.10f}",
                "theta3_pow_d_approx": f"{t3_d_dec:.10f}",
                "theta_p_adic_val": 2 * d,
                "theta_p_adic_val_mod_3": (2 * d) % 3,
                "u_theta_pow_d_norm": (-1) ** d,
            }
        )

    all_d_proof = {
        "statement": (
            "For every integer d >= 1, vartheta(C_7)^d lies in Z[rho] = O_{Q(2 cos(pi/7))}, "
            "has exact norm (-49)^d = (-1)^d * 7^(2d), has three pairwise distinct real Galois "
            "conjugates satisfying 0 < theta_2^d < theta_1^d < |theta_3|^d, has exact algebraic "
            "degree 3 over Q (so Q(vartheta(C_7)^d) = Q(rho)), and is therefore never rational "
            "and never an integer."
        ),
        "proof_steps": [
            "1. Minimal polynomial of rho = 2*cos(pi/7) is f(x) = x^3 - x^2 - 2x + 1 (disc = 49 = 7^2), so [Q(rho):Q] = 3 is prime and Gal(Q(rho)/Q) = <sigma> ~= C_3 with sigma(rho) = rho^2 - rho - 1 = 2*cos(3*pi/7) and sigma^2(rho) = 2 - rho^2 = 2*cos(5*pi/7).",
            "2. Lovasz theta gives theta = vartheta(C_7) = 7*rho/(2+rho). Since N(2+rho) = 7 and (2+rho)*(rho^2 - 3*rho + 4) = 7, theta = -1 + 6*rho - 2*rho^2 in Z[rho], and N(theta) = N(7)*N(rho)/N(2+rho) = 7^3*(-1)/7 = -49. Hence N(theta^d) = (-49)^d = (-1)^d * 7^(2d) for all d >= 1.",
            "3. Complement check: thetabar = vartheta(Cbar_7) = 7/theta = 5 + 2*rho - 2*rho^2 satisfies the Eisenstein-at-7 cubic x^3 - 7x^2 + 7x + 7 = 0, with N(thetabar^d) = (-7)^d.",
            "4. Non-integrality for ALL d >= 1: On (-2, inf), t -> 7t/(2+t) is strictly increasing (derivative 14/(2+t)^2 > 0). Since 0 < rho_2 < rho_1 < 2 and rho_3 in (-2, -1), we have 0 < theta_2 < theta_1 < 7 < |theta_3|. Therefore for every integer d >= 1, 0 < theta_2^d < theta_1^d < |theta_3|^d.",
            "5. Because sigma(theta_1^d) = theta_2^d != theta_1^d, theta_1^d is not fixed by Gal(Q(rho)/Q), so theta_1^d not in Q (hence not in Z). Since [Q(rho):Q] = 3 is prime, Q(theta_1^d) = Q(rho) has degree 3 and all three conjugates theta_1^d, theta_2^d, theta_3^d are pairwise distinct for all d >= 1.",
            "6. Ramification cross-check (for 3 nmid d): (7) = p^3 with p = (2+rho), v_p(theta) = v_p(7) + v_p(rho) - v_p(2+rho) = 3 + 0 - 1 = 2, so v_p(theta^d) = 2d. Whenever 3 nmid d, 3 nmid v_p(theta^d), giving a second proof of irrationality. For 3 | d, theta^3/49 is a non-trivial real unit (norm -1, not +-1), so (theta^3/49)^(d/3) != +-1.",
            "7. Consequence and limitation: alpha(C_7^{boxtimes d}) <= floor(vartheta(C_7)^d) < vartheta(C_7)^d strictly for every finite d >= 1. This does NOT imply Theta(C_7) < vartheta(C_7), since floor(vartheta(C_7)^d)^(1/d) -> vartheta(C_7) as d -> inf.",
        ],
    }

    output = {
        "agent": "r2_p6_w18",
        "pod": "pod6_redteam",
        "status": "computer-assisted (exact arithmetic)",
        "python_version": "3.15",
        "all_assertions_passed": True,
        "ring_and_galois": ring_info,
        "root_intervals_and_trig_crosscheck": trig_info,
        "all_d_proof": all_d_proof,
        "verification_summary": {
            "d_range": [1, 20],
            "all_20_pairwise_distinct_conjugates": True,
            "all_20_non_integer_in_Z_rho": True,
            "all_20_norm_eq_neg49_pow_d": True,
            "all_20_complement_norm_eq_neg7_pow_d": True,
            "all_20_irreducible_cubic_over_Q": True,
            "all_20_disc_eq_49_times_index_sq": True,
            "all_20_exact_floor_ceil_bracketed": True,
            "all_20_liouville_lb_verified": True,
            "total_rational_root_candidates_tested": total_rrt_checked,
            "reference_floors_d1_to_d7_matched": ref_floors_d1_7,
            "max_invariant_bit_length": max_pow_bits,
            "min_dist_to_nearest_int_d1_to_d20": min(
                rows, key=lambda r: float(r["dist_to_nearest_int_approx"])
            )["dist_to_nearest_int_approx"],
            "min_dist_at_d": min(
                rows, key=lambda r: float(r["dist_to_nearest_int_approx"])
            )["d"],
        },
        "table_d1_to_d20": rows,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    print("ALL ASSERTIONS PASSED (exact Z[rho] + exact Fraction intervals + 120-digit Decimal trig)")
    print(f"theta(C_7)    = {ring_info['theta_C7_str']}  (norm={ring_info['theta_invariants_tr_e2_norm'][2]})")
    print(f"theta(Cbar_7) = {ring_info['theta_Cbar7_str']}  (norm={ring_info['thetabar_invariants_tr_e2_norm'][2]})")
    print(f"m_theta(x)    = {ring_info['theta_minpoly_str']}  (disc={ring_info['disc_theta_minpoly']} = 49 * {ring_info['index_Z_theta_in_Z_rho']}^2)")
    print(f"m_thetabar(x) = {ring_info['thetabar_minpoly_str']}  (Eisenstein at p=7: {ring_info['thetabar_eisenstein_at_7']})")
    print(f"RRT candidates tested (d=1..20): {total_rrt_checked} (0 rational roots)")
    print(f"Floors d=1..7 match ref {ref_floors_d1_7}")
    print(f"d=20 floor = {rows[-1]['floor']}, norm = {rows[-1]['norm_N_d']}, dist_to_int = {rows[-1]['dist_to_nearest_int_approx']}")
    print(f"Min dist_to_int across d=1..20: {output['verification_summary']['min_dist_to_nearest_int_d1_to_d20']} at d={output['verification_summary']['min_dist_at_d']}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
