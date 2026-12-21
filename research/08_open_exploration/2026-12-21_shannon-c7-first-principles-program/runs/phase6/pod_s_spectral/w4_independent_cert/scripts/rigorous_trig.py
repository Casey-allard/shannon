#!/usr/bin/env python3
"""Certified rational intervals for cos(2*pi*k/7), sin(2*pi*k/7).

Uses rational Machin formula for pi and rational Taylor intervals with explicit
alternating-series remainder bounds; all arithmetic is Fraction.
"""
from __future__ import annotations
from fractions import Fraction


def _atan_inv_bounds(n: int, terms: int = 36):
    x = Fraction(1, n)
    # terms in atan(x)=sum_{j>=0} (-1)^j x^{2j+1}/(2j+1), alternating decreasing
    def partial(J):
        s = Fraction(0); p = x
        for j in range(J):
            term = p / (2 * j + 1)
            s += term if j % 2 == 0 else -term
            p *= x * x
        return s
    s0, s1 = partial(terms), partial(terms + 1)
    return (min(s0, s1), max(s0, s1))


def pi_interval(terms: int = 36):
    a_lo, a_hi = _atan_inv_bounds(5, terms)
    b_lo, b_hi = _atan_inv_bounds(239, terms)
    # pi/4 = 4 atan(1/5) - atan(1/239)
    lo = 4 * (4 * a_lo - b_hi)
    hi = 4 * (4 * a_hi - b_lo)
    return lo, hi


def _mul_interval(A, B):
    a, b = A; c, d = B
    vals = [a * c, a * d, b * c, b * d]
    return min(vals), max(vals)


def _pow_interval(A, n):
    if n == 0:
        return Fraction(1), Fraction(1)
    if n % 2 == 0:
        a, b = A
        if a >= 0:
            return a ** n, b ** n
        if b <= 0:
            return b ** n, a ** n
        return Fraction(0), max(a ** n, b ** n)
    return A[0] ** n, A[1] ** n


def _sin_cos_interval_small(y_interval, terms: int = 26):
    """y in [0, pi/2]; return sin interval and cos interval with Taylor bounds."""
    a, b = y_interval
    # sin = sum (-1)^n y^{2n+1}/(2n+1)!
    slo = Fraction(0); shi = Fraction(0)
    clo = Fraction(0); chi = Fraction(0)
    fact = 1
    for n in range(terms):
        if n > 0:
            fact *= (2 * n - 1) * (2 * n)  # (2n)! from (2n-2)!
        # sin term uses (2n+1)! = fact*(2n+1)
        pow_sin = _pow_interval(y_interval, 2 * n + 1)
        term_lo = pow_sin[0] / (fact * (2 * n + 1))
        term_hi = pow_sin[1] / (fact * (2 * n + 1))
        if n % 2 == 0:
            slo += term_lo; shi += term_hi
        else:
            slo -= term_hi; shi -= term_lo
        # cos term uses (2n)!
        pow_cos = _pow_interval(y_interval, 2 * n)
        term_lo_c = pow_cos[0] / fact
        term_hi_c = pow_cos[1] / fact
        if n % 2 == 0:
            clo += term_lo_c; chi += term_hi_c
        else:
            clo -= term_hi_c; chi -= term_lo_c
    # next term bounds (at max |y|<=b)
    fact_sin_next = 1
    for j in range(1, 2 * (terms + 1) + 1):
        fact_sin_next *= j
    rem_sin = Fraction(b) ** (2 * terms + 1) / fact_sin_next
    fact_cos_next = 1
    for j in range(1, 2 * (terms + 1) + 1):
        fact_cos_next *= j
    rem_cos = Fraction(b) ** (2 * terms) / fact_cos_next
    return (slo - rem_sin, shi + rem_sin), (clo - rem_cos, chi + rem_cos)


def trig_intervals_7(den_round: int = 10 ** 20):
    """Return dict k-> (cos (lo,hi), sin (lo,hi)), k=0..6, outward-rounded to den_round."""
    plo, phi = pi_interval()
    pi_int = (plo, phi)

    def snap(interval):
        lo, hi = interval
        D = den_round
        # outward rounding
        nlo = (lo.numerator * D) // lo.denominator
        if Fraction(nlo, D) > lo:
            nlo -= 1
        nhi = -((-hi.numerator * D) // hi.denominator)
        if Fraction(nhi, D) < hi:
            nhi += 1
        return Fraction(nlo, D), Fraction(nhi, D)

    out = {}
    for k in range(7):
        if k == 0:
            out[k] = ((Fraction(1), Fraction(1)), (Fraction(0), Fraction(0)))
            continue
        m = min(k, 7 - k)
        # x_m = 2*pi*m/7 in (0, pi)
        xint = (2 * pi_int[0] * m / 7, 2 * pi_int[1] * m / 7)
        if m == 1:
            yint = xint
            sign_cos = 1
        elif m == 2:
            # pi - 4pi/7 = 3pi/7
            yint = (pi_int[0] - xint[1], pi_int[1] - xint[0])
            sign_cos = -1
        else:  # m==3: pi - 6pi/7 = pi/7
            yint = (pi_int[0] - xint[1], pi_int[1] - xint[0])
            sign_cos = -1
        sin_y, cos_y = _sin_cos_interval_small(yint)
        # cos(x_m)=sign_cos*cos(y), sin(x_m)=sin(y)
        if sign_cos == -1:
            cos_x = (-cos_y[1], -cos_y[0])
        else:
            cos_x = cos_y
        sin_x = sin_y
        if k > 3:
            # x=2pi - x_m: sin negative, cos same
            sin_x = (-sin_x[1], -sin_x[0])
        out[k] = (snap(cos_x), snap(sin_x))
    return out


if __name__ == "__main__":
    ints = trig_intervals_7()
    for k in range(7):
        print(k, [float(x) for x in ints[k][0]], [float(x) for x in ints[k][1]])
