#!/usr/bin/env python3
"""Exact root / threshold certificate engine for C7 lower-bound bookkeeping.

Everything in this module is decided with Python arbitrary-precision integers
and `fractions.Fraction` (which is itself pure integer rational arithmetic).
No floating-point number is used in any decision or certificate.

Certified baseline (audited d=700 checkpoint):
    B = 32588407547461085 / 10**16 = 3.2588407547461085  (exact rational)

For integers M >= 1 and d >= 1:

  * root_interval(M, d, k) returns (lo, hi), Fractions with
        lo <= M**(1/d) <= hi,   hi - lo <= 10**(-k),
    obtained from a = floor(M**(1/d) * 10**k), found by integer binary search
    on the exact predicate a**d <= M * 10**(k*d).  If the root is rational with
    denominator dividing 10**k (in particular if it is an integer), lo == hi.

  * compare_to_baseline(M, d) returns the exact boolean
        M**(1/d) > B  <=>  M * 10**(16*d) > 32588407547461085**d.

  * compare_to_vartheta(M, d) returns the exact boolean
        M**(1/d) > vartheta(C7) = 7*cos(pi/7)/(1 + cos(pi/7)).
    vartheta(C7) is the unique root > 7/3 of the integer cubic
        q(t) = t**3 + 7*t**2 - 49*t + 49,
    and is isolated by exact rational bisection (integer arithmetic on
    q(a/10**m) * 10**(3m)).  The comparison is decided by refining that
    isolating interval until M*10**(m*d) lies outside
    [a**d, (a+1)**d]; this terminates because vartheta(C7)**d is irrational
    for every d >= 1.  The vartheta side is AUXILIARY to our task: it is a
    closed-form algebraic reference value, not a claim about Theta(C7).

All comparison sign conventions: sign = +1 means M**(1/d) is > the target,
0 means equal, -1 means below.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10**16
BASELINE_STR = "3.2588407547461085"
BASELINE = Fraction(BASELINE_NUM, BASELINE_DEN)
BASELINE_DIGITS = 16

# vartheta(C7) minimal polynomial  q(t) = t^3 + 7 t^2 - 49 t + 49.
# It has three distinct real roots; vartheta ~ 3.317667 is the unique root > 7/3
# (q is strictly increasing on [7/3, infinity), q(7/3) < 0 < q(4)).
VART_MINPOLY_LOW_TO_HIGH = (49, -49, 7, 1)
VART_BISECT_LO_NUM, VART_BISECT_LO_DEN = 7, 3
VART_BISECT_HI = 4


# ---------------------------------------------------------------------------
# Basic exact helpers
# ---------------------------------------------------------------------------
def _check_int(x, name, minimum=None):
    if isinstance(x, bool) or not isinstance(x, int):
        raise TypeError(f"{name} must be an int, got {type(x).__name__}")
    if minimum is not None and x < minimum:
        raise ValueError(f"{name} must be >= {minimum}, got {x}")


def _floor_nth_root(N, d):
    """floor(N**(1/d)) for integers N >= 1, d >= 1, pure integer binary search."""
    if N < 1:
        raise ValueError("N must be >= 1")
    if d == 1:
        return N
    # Initial upper bound: 2**ceil(bit_length(N)/d) is >= N**(1/d).
    bits = (N.bit_length() + d - 1) // d
    hi = 1 << bits
    while pow(hi, d) <= N:
        hi <<= 1
    lo = 0
    # Invariant: lo**d <= N < hi**d.  For N >= 1 and d >= 1, hi >= 2.
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if pow(mid, d) <= N:
            lo = mid
        else:
            hi = mid
    assert pow(lo, d) <= N < pow(hi, d)
    return lo


def floor_root_scaled(M, d, k):
    """Return a = floor(M**(1/d) * 10**k), exactly.

    Equivalent to: largest integer a with (a / 10**k)**d <= M, i.e.
    a**d <= M * 10**(k*d).
    """
    _check_int(M, "M", 1)
    _check_int(d, "d", 1)
    _check_int(k, "k", 0)
    N = M * (10 ** (k * d))
    a = _floor_nth_root(N, d)
    assert pow(a, d) <= N < pow(a + 1, d)
    return a


def root_interval(M, d, k=30):
    """Certified rational interval (lo, hi) containing M**(1/d).

    Guarantees:
        lo**d <= M <= hi**d,   hi - lo <= Fraction(1, 10**k),
    with equality lo == hi when M**(1/d) is representable with denominator
    10**k.  Both endpoints are exact Fractions.
    """
    _check_int(M, "M", 1)
    _check_int(d, "d", 1)
    _check_int(k, "k", 0)
    scale = 10**k
    N = M * pow(scale, d)
    a = _floor_nth_root(N, d)
    if pow(a, d) == N:
        lo = hi = Fraction(a, scale)
    else:
        lo = Fraction(a, scale)
        hi = Fraction(a + 1, scale)
    # Exact certificate checks.
    assert pow(a, d) <= N
    assert N < pow(a + 1, d)
    assert lo**d <= M
    assert M <= hi**d
    assert hi - lo <= Fraction(1, scale)
    return lo, hi


def verify_root_interval(M, d, k, lo, hi):
    """Independent exact check that (lo, hi) is a valid root interval certificate."""
    try:
        if not isinstance(lo, Fraction) or not isinstance(hi, Fraction):
            return False
        if lo > hi or hi - lo > Fraction(1, 10**k):
            return False
        if lo <= 0 or lo**d > M or hi**d < M:
            return False
        return True
    except Exception:
        return False


def root_decimal_interval(M, d, k=30, digits=36):
    """Human-readable enclosing decimal strings derived from root_interval.

    Lower endpoint is truncated downward, upper endpoint rounded upward, so
    the two decimal strings still enclose M**(1/d).  Pure integer digit work.
    """
    lo, hi = root_interval(M, d, k)
    return fraction_to_decimal(lo, digits, round_up=False), fraction_to_decimal(
        hi, digits, round_up=True
    )


def fraction_to_decimal(frac, digits=36, round_up=False):
    """Exact decimal expansion of a nonnegative Fraction, pure integer ops."""
    if not isinstance(frac, Fraction):
        frac = Fraction(frac)
    if frac < 0:
        raise ValueError("fraction_to_decimal expects a nonnegative value")
    n, den = frac.numerator, frac.denominator
    q, r = divmod(n, den)
    out = []
    for _ in range(digits):
        r *= 10
        digit, r = divmod(r, den)
        out.append(chr(48 + digit))
    if round_up and r != 0:
        # increment the last decimal digit with carry
        ds = out[:]
        i = len(ds) - 1
        while i >= 0:
            if ds[i] == "9":
                ds[i] = "0"
                i -= 1
            else:
                ds[i] = chr(ord(ds[i]) + 1)
                break
        else:
            q += 1
        out = ds
    if digits <= 0:
        return str(q)
    return f"{q}." + "".join(out)


# ---------------------------------------------------------------------------
# Baseline B = 32588407547461085 / 10**16
# ---------------------------------------------------------------------------
def compare_to_baseline_sign(M, d):
    """Exact sign of M**(1/d) - B: +1 / 0 / -1 (pure integer comparison)."""
    _check_int(M, "M", 1)
    _check_int(d, "d", 1)
    lhs = M * pow(10, 16 * d)
    rhs = pow(BASELINE_NUM, d)
    return (lhs > rhs) - (lhs < rhs)


def compare_to_baseline(M, d):
    """Exact boolean: does the d-dimensional size M beat the certified baseline?."""
    return compare_to_baseline_sign(M, d) > 0


def floor_B_power(d):
    """Exact floor(B**d) = floor(C**d / 10**(16*d))."""
    _check_int(d, "d", 1)
    return pow(BASELINE_NUM, d) // pow(10, 16 * d)


def threshold_baseline(d):
    """Smallest integer M with M**(1/d) > B: floor(B**d) + 1."""
    return floor_B_power(d) + 1


def baseline_threshold_certificate(d):
    """Exact verification record for M_min(d) = floor(B**d) + 1."""
    _check_int(d, "d", 1)
    f = floor_B_power(d)
    m = f + 1
    low_ok = (m - 1) * pow(10, 16 * d) <= pow(BASELINE_NUM, d)
    high_ok = m * pow(10, 16 * d) > pow(BASELINE_NUM, d)
    assert low_ok and high_ok
    assert not compare_to_baseline(m - 1, d)
    assert compare_to_baseline(m, d)
    return {
        "d": d,
        "floor_B_pow_d": str(f),
        "floor_B_pow_d_digits": len(str(f)),
        "M_min": str(m),
        "M_min_int": m,
        "M_min_minus_1_times_10_16d_le_C_pow_d": low_ok,
        "M_min_times_10_16d_gt_C_pow_d": high_ok,
    }


# ---------------------------------------------------------------------------
# Algebraic vartheta(C7) = 7 cos(pi/7) / (1 + cos(pi/7))
# vartheta = 6*rho - 2*rho^2 - 1 with rho = 2 cos(pi/7) ~ 1.8019377,
# and its minimal polynomial is q(t) = t^3 + 7 t^2 - 49 t + 49.
# ---------------------------------------------------------------------------
def _q_homogeneous(a, m):
    """10**(3m) * q(a / 10**m) as an exact integer."""
    # q(t) = t^3 + 7 t^2 - 49 t + 49
    s = 10**m
    return a**3 + 7 * a**2 * s - 49 * a * s**2 + 49 * s**3


@lru_cache(maxsize=None)
def _vartheta_scaled(m):
    """floor(vartheta(C7) * 10**m), by exact integer bisection.

    q is strictly increasing on [7/3, infinity) because
    q'(t) = 3t^2 + 14t - 49 = (3t - 7)(t + 7) >= 0 for t >= 7/3.
    vartheta > 7/3 is the largest real root, so on [7/3, 4]:
        a/10**m <= vartheta  <=>  q(a/10**m) <= 0.
    """
    _check_int(m, "m", 1)
    scale = 10**m
    lo = (7 * scale) // 3  # floor(7/3 * 10**m)
    hi = 4 * scale
    assert _q_homogeneous(lo, m) <= 0
    assert _q_homogeneous(hi, m) > 0
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _q_homogeneous(mid, m) <= 0:
            lo = mid
        else:
            hi = mid
    # vartheta is irrational, so both signs are strict at the integer bracket.
    assert _q_homogeneous(lo, m) < 0 < _q_homogeneous(hi, m)
    return lo


def vartheta_interval(m=40):
    """Certified rational interval [lo, hi] with lo <= vartheta(C7) <= hi.

    Width = 10**(-m).  Exact integer polynomial sign isolation; auxiliary.
    """
    _check_int(m, "m", 1)
    a = _vartheta_scaled(m)
    scale = 10**m
    lo = Fraction(a, scale)
    hi = Fraction(a + 1, scale)
    # Exact sign certificate at the rational endpoints.
    assert _q_homogeneous(a, m) < 0
    assert _q_homogeneous(a + 1, m) > 0
    assert hi - lo == Fraction(1, scale)
    return lo, hi


def compare_to_vartheta(M, d):
    """Exact boolean: M**(1/d) > vartheta(C7) (auxiliary algebraic reference).

    Equivalent to M > vartheta**d.  With a = floor(vartheta*10**m):
        vartheta**d >= (a/10**m)**d = a**d/10**(m d),
        vartheta**d < ((a+1)/10**m)**d = (a+1)**d/10**(m d).
    Hence if M*10**(m d) <= a**d the answer is False; if it is >= (a+1)**d
    the answer is True; otherwise refine m.  Termination is guaranteed because
    vartheta**d is irrational for every d >= 1 (the three Galois conjugates of
    vartheta are distinct and not equal in absolute value).
    """
    _check_int(M, "M", 1)
    _check_int(d, "d", 1)
    m = 40
    while True:
        a = _vartheta_scaled(m)
        lhs = M * pow(10, m * d)
        if lhs <= pow(a, d):
            return False
        if lhs >= pow(a + 1, d):
            return True
        m *= 2


def compare_to_vartheta_sign(M, d):
    """Exact sign of M**(1/d) - vartheta(C7): never 0 (irrational target)."""
    return 1 if compare_to_vartheta(M, d) else -1


def floor_vartheta_power(d):
    """Exact floor(vartheta(C7)**d), auxiliary.  Pure integer interval compare."""
    _check_int(d, "d", 1)
    m = 40
    while True:
        a = _vartheta_scaled(m)
        scale = 10 ** (m * d)
        # vartheta > a/10**m  =>  vartheta**d > a**d/10**(m d)
        low = pow(a, d) // scale
        # vartheta < (a+1)/10**m => vartheta**d < (a+1)**d/10**(m d);
        # floor of a strict upper bound is ceil(upper)-1 = (num-1)//den.
        high = (pow(a + 1, d) - 1) // scale
        if low == high:
            # Cross-check: floor(vlo**d) == floor(vhi**d) == result.
            assert Fraction(a, 10**m) ** d <= low + 1
            return low
        m *= 2


def threshold_vartheta(d):
    """Smallest integer M with M**(1/d) > vartheta(C7) (auxiliary)."""
    return floor_vartheta_power(d) + 1


# ---------------------------------------------------------------------------
# Convenience certificate record
# ---------------------------------------------------------------------------
def certificate(M, d, k=30, include_vartheta=True):
    """Full JSON-serialisable root certificate for (M, d)."""
    lo, hi = root_interval(M, d, k)
    a = floor_root_scaled(M, d, k)
    exact = pow(a, d) == M * pow(10, k * d)
    bs = compare_to_baseline_sign(M, d)
    rec = {
        "M": M,
        "d": d,
        "k": k,
        "floor_root_times_10k": str(a),
        "exact_decimal_root": exact,
        "lo_num": str(lo.numerator),
        "lo_den": str(lo.denominator),
        "hi_num": str(hi.numerator),
        "hi_den": str(hi.denominator),
        "decimal_lo": fraction_to_decimal(lo, 36, round_up=False),
        "decimal_hi": fraction_to_decimal(hi, 36, round_up=True),
        "width_le_10_minus_k": bool(hi - lo <= Fraction(1, 10**k)),
        "baseline_sign": bs,
        "beats_baseline_exact": bs > 0,
        "baseline_equality": bs == 0,
    }
    if include_vartheta:
        vs = compare_to_vartheta_sign(M, d)
        rec["vartheta_sign_auxiliary"] = vs
        rec["above_vartheta_exact_auxiliary"] = vs > 0
        rec["floor_vartheta_pow_d_auxiliary"] = str(floor_vartheta_power(d))
    return rec


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------
def selftest():
    # 1. exact roots and interval containment
    lo, hi = root_interval(8, 3, 30)
    assert lo == hi == Fraction(2)
    for M, d in [(1, 1), (2, 2), (7, 2), (367, 5), (1118, 6), (12143, 8)]:
        lo, hi = root_interval(M, d, 30)
        assert verify_root_interval(M, d, 30, lo, hi)
        assert hi - lo <= Fraction(1, 10**30)
        assert lo**d <= M <= hi**d
    # 2. binary-search floor check against direct integer inequalities
    for M in [1, 2, 3, 7, 8, 9, 15, 16, 17, 100, 367]:
        for d in [1, 2, 3, 4, 5]:
            for k in [0, 1, 5, 12]:
                a = floor_root_scaled(M, d, k)
                N = M * (10 ** (k * d))
                assert a**d <= N < (a + 1) ** d
    # 3. baseline threshold certificates
    for d in range(1, 25):
        rec = baseline_threshold_certificate(d)
        m = rec["M_min_int"]
        assert not compare_to_baseline(m - 1, d)
        assert compare_to_baseline(m, d)
        # B < vartheta(C7) implies floor(B**d) <= floor(vartheta**d); the +1
        # threshold may coincide for small d (e.g. d=1: 4 > vartheta).
        assert m <= threshold_vartheta(d)
    # 4. auxiliary vartheta floors, cross-checked against the published exact
    #    floor list [3,11,36,121,401,1333,4424] for d=1..7 (obstruction map E3).
    known = [3, 11, 36, 121, 401, 1333, 4424]
    for d in range(1, 8):
        f = floor_vartheta_power(d)
        assert f == known[d - 1], (d, f, known[d - 1])
    for d in range(1, 13):
        f = floor_vartheta_power(d)
        assert not compare_to_vartheta(f, d)
        assert compare_to_vartheta(f + 1, d)
    # 5. vartheta isolation sign consistency
    for m in [5, 10, 20, 40]:
        lo, hi = vartheta_interval(m)
        assert hi - lo == Fraction(1, 10**m)
        assert _q_homogeneous(_vartheta_scaled(m), m) < 0
        assert _q_homogeneous(_vartheta_scaled(m) + 1, m) > 0
    # 6. exact decimal I/O
    assert fraction_to_decimal(Fraction(1, 8), 5) == "0.12500"
    assert fraction_to_decimal(Fraction(1, 3), 4, round_up=True) == "0.3334"
    return True


if __name__ == "__main__":
    ok = selftest()
    print("rootcert selftest:", "PASS" if ok else "FAIL")
