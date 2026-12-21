#!/usr/bin/env python3
"""Exact arithmetic helpers for qd-p3-w08 (Delsarte/Hoffman/Gao bounds).

Field K = Q(s), s = 2*cos(2*pi/7), minimal polynomial s^3 + s^2 - 2 s - 1 = 0.
Elements are triples (a,b,c) of Fraction/int meaning a + b s + c s^2.

All sign tests are rigorous rational-interval evaluations at the real
embedding s = 2 cos(2 pi / 7) (root in (1, 2) of s^3+s^2-2s-1).
Float conversion is used only to feed the numerical LP solver; every reported
integer upper bound is certified by the rational intervals below.
"""
from __future__ import annotations
from fractions import Fraction as Fr

# ---- exact K arithmetic -----------------------------------------------------
# s^3 = 1 + 2 s - s^2 ; s^4 = -1 - s + 3 s^2
def k_zero():
    return (Fr(0), Fr(0), Fr(0))

def k_int(t):
    return (Fr(t[0]), Fr(t[1]), Fr(t[2]))

def k_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])

def k_sub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])

def k_scale(x, lam):
    lam = Fr(lam)
    return (x[0] * lam, x[1] * lam, x[2] * lam)

def k_mul(x, y):
    a, b, c = x
    d, e, f = y
    ad = a * d
    s1 = a * e + b * d
    s2 = a * f + b * e + c * d
    x3 = b * f + c * e
    y4 = c * f
    return (ad + x3 - y4, s1 + 2 * x3 - y4, s2 - x3 + 3 * y4)

def k_is_zero(x):
    return x[0] == 0 and x[1] == 0 and x[2] == 0

def k_neg(x):
    return (-x[0], -x[1], -x[2])

# ---- rigorous rational enclosure of s = 2cos(2pi/7) --------------------------
def _p_s(x):
    return x * x * x + x * x - 2 * x - 1

def s_bracket(bits=200):
    """Return (lo, hi) Fractions with lo < s < hi, widths ~2^-bits."""
    lo, hi = Fr(1), Fr(2)
    assert _p_s(lo) < 0 < _p_s(hi)
    for _ in range(bits):
        mid = (lo + hi) / 2
        if _p_s(mid) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi

S_LO, S_HI = s_bracket(200)
S_FLOAT = float((S_LO + S_HI) / 2)

def _iv_add(A, B):
    return (A[0] + B[0], A[1] + B[1])

def _iv_mul(A, B):
    vals = [A[0] * B[0], A[0] * B[1], A[1] * B[0], A[1] * B[1]]
    return (min(vals), max(vals))

def _iv_sq(A):
    if A[0] <= 0 <= A[1]:
        return (Fr(0), max(A[0] * A[0], A[1] * A[1]))
    vals = [A[0] * A[0], A[1] * A[1]]
    return (min(vals), max(vals))

def k_sign(x):
    """Rigorous sign of a + b s + c s^2 at the principal embedding.
    Returns -1, 0, +1. Refines the rational bracket of s if needed."""
    a, b, c = x
    if a == 0 and b == 0 and c == 0:
        return 0
    global S_LO, S_HI
    for _ in range(40):
        S = (S_LO, S_HI)
        # term a
        lo = a; hi = a
        # term b*s
        t = (b * S[0], b * S[1]) if b >= 0 else (b * S[1], b * S[0])
        lo += t[0]; hi += t[1]
        # term c*s^2
        sq = _iv_sq(S)
        t2 = (c * sq[0], c * sq[1]) if c >= 0 else (c * sq[1], c * sq[0])
        lo += t2[0]; hi += t2[1]
        if lo > 0:
            return 1
        if hi < 0:
            return -1
        # refine bracket
        mid = (S_LO + S_HI) / 2
        if _p_s(mid) < 0:
            S_LO = mid
        else:
            S_HI = mid
    raise RuntimeError("sign undecided")

def k_float(x):
    a, b, c = x
    s = S_FLOAT
    return float(a) + float(b) * s + float(c) * s * s

def k_nonneg(x):
    return k_sign(x) >= 0

# ---- Lovasz theta(C7) algebraic number -------------------------------------
# theta(C7) is the largest real root of t^3 + 7 t^2 - 49 t + 49 in (3,4).
def _p_theta(x):
    return x * x * x + 7 * x * x - 49 * x + 49

def theta_bracket(bits=260):
    lo, hi = Fr(3), Fr(4)
    assert _p_theta(lo) < 0 < _p_theta(hi)
    for _ in range(bits):
        mid = (lo + hi) / 2
        if _p_theta(mid) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi

THETA_LO, THETA_HI = theta_bracket(260)

def theta_power_bound(d):
    """Return dict with certified rational lower/upper enclosure of theta^d
    and the exact integer floor bound (alpha <= floor(theta^d))."""
    lo, hi = THETA_LO ** d, THETA_HI ** d
    fl = lo.numerator // lo.denominator
    assert hi < fl + 1, (d, float(lo), float(hi), fl)
    return {"d": d, "theta_lower": str(lo), "theta_upper": str(hi),
            "float_lower": float(lo), "float_upper": float(hi),
            "floor": int(fl)}

if __name__ == "__main__":
    # sanity checks
    assert k_sign((0, 0, 0)) == 0
    assert k_sign((0, 1, 0)) == 1          # s > 0
    assert k_sign((2, -1, -1)) == -1         # c = 2-s-s^2 < 0
    # (1+s+s^2)*(...) basic identities
    assert k_mul((0, 1, 0), (0, 1, 0)) == (0, 0, 1)
    assert k_mul((0, 1, 0), (0, 0, 1)) == (1, 2, -1)
    assert k_sub(k_mul((0, 0, 1), (0, 0, 1)), (-1, -1, 3)) == (0, 0, 0)  # s^4 identity
    for d in range(1, 13):
        tb = theta_power_bound(d)
        print(d, tb["floor"], tb["float_lower"])
