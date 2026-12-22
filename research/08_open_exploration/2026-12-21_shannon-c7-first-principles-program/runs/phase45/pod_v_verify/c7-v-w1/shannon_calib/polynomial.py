"""Exact univariate polynomials over Q with Sturm root certification.

Coefficient lists are LOW-TO-HIGH internally: p[i] is the coefficient of x^i.
`poly_high([...])` converts a conventional high-to-low list.
"""
from __future__ import annotations

from fractions import Fraction


def F(x) -> Fraction:
    if isinstance(x, Fraction):
        return x
    return Fraction(x)


def trim(p):
    p = [F(c) for c in p]
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    if not p:
        return (F(0),)
    return tuple(p)


def poly_high(coeffs_high) -> tuple:
    """Build from high-to-low coefficient list (e.g. [1, 7, -49, 49])."""
    return trim(list(reversed([F(c) for c in coeffs_high])))


def poly_low(coeffs_low) -> tuple:
    return trim(list(coeffs_low))


ZERO = (F(0),)
ONE = (F(1),)


def is_zero(p) -> bool:
    return len(p) == 1 and p[0] == 0


def degree(p) -> int:
    return len(p) - 1


def leading(p) -> Fraction:
    return p[-1]


def poly_eval(p, x):
    """Evaluate at Fraction or Interval x by Horner's rule."""
    acc = x * 0  # works for Fraction and Interval
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_add(a, b):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0)) for i in range(n)])


def poly_sub(a, b):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else F(0)) - (b[i] if i < len(b) else F(0)) for i in range(n)])


def poly_neg(a):
    return tuple(-c for c in a)


def poly_scale(a, s):
    s = F(s)
    return trim([c * s for c in a])


def poly_mul(a, b):
    if is_zero(a) or is_zero(b):
        return ZERO
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                out[i + j] += ai * bj
    return trim(out)


def poly_pow(a, e: int):
    if e < 0:
        raise ValueError("negative exponent")
    out = ONE
    base = a
    while e:
        if e & 1:
            out = poly_mul(out, base)
        base = poly_mul(base, base)
        e >>= 1
    return out


def poly_add_const(a, c):
    out = list(a)
    out[0] = out[0] + F(c)
    return trim(out)


def poly_monic(a):
    """Divide by leading coefficient (may flip sign; only for algebra, not Sturm)."""
    lc = leading(a)
    if lc == 0:
        raise ZeroDivisionError
    return poly_scale(a, 1 / lc)


def poly_abs_normalize(a):
    """Scale by a POSITIVE rational so |leading coefficient| = 1 (keeps signs)."""
    lc = leading(a)
    return poly_scale(a, 1 / abs(lc))


def poly_deriv(a):
    if len(a) <= 1:
        return ZERO
    return trim([a[i] * i for i in range(1, len(a))])


def poly_divmod(a, b):
    """Exact Euclidean division over Q; returns (quotient, remainder)."""
    if is_zero(b):
        raise ZeroDivisionError("polynomial division by zero")
    a = list(a)
    db = degree(b)
    lb = leading(b)
    if degree(a) < db or is_zero(a):
        return ZERO, trim(a)
    q = [F(0)] * (degree(a) - db + 1)
    for k in range(degree(a) - db, -1, -1):
        coeff = a[db + k] / lb
        q[k] = coeff
        if coeff != 0:
            for j in range(db + 1):
                a[j + k] -= coeff * b[j]
    return trim(q), trim(a[:db])


def poly_gcd(a, b):
    a, b = trim(a), trim(b)
    while not is_zero(b):
        _, r = poly_divmod(a, b)
        a, b = b, r
    return poly_monic(a)


def polynomial_string(p, var: str = "x") -> str:
    """Pretty high-to-low string with integer coefficients when possible."""
    terms = []
    for i in range(len(p) - 1, -1, -1):
        c = p[i]
        if c == 0:
            continue
        if i == 0:
            terms.append(f"{c}")
        elif i == 1:
            terms.append(f"{c}*{var}")
        else:
            terms.append(f"{c}*{var}^{i}")
    return " + ".join(terms).replace("+ -", "- ") if terms else "0"


# ---------------------------------------------------------------------------
# Sturm sequence and root isolation
# ---------------------------------------------------------------------------

def sturm_sequence(p):
    """Sturm chain for the square-free part of p (positive rescalings only)."""
    p = trim(p)
    if degree(p) <= 0:
        return [p]
    g = poly_gcd(p, poly_deriv(p))
    sq, rem = poly_divmod(p, g)
    assert is_zero(rem)
    seq = [sq, poly_deriv(sq)]
    while not is_zero(seq[-1]):
        _, r = poly_divmod(seq[-2], seq[-1])
        r = poly_neg(r)
        if is_zero(r):
            break
        seq.append(poly_abs_normalize(r))
    return seq


def sign_variations(seq, x) -> int:
    """Sign changes of the Sturm chain at rational x (zeros skipped)."""
    signs = []
    for p in seq:
        v = poly_eval(p, x)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
    return sum(1 for a, b in zip(signs, signs[1:]) if a != b)


def is_squarefree(p) -> bool:
    return degree(poly_gcd(p, poly_deriv(p))) == 0


def root_count(p, a, b) -> int:
    """Number of DISTINCT real roots of p in the open interval (a, b)."""
    a, b = F(a), F(b)
    if a >= b:
        raise ValueError("require a < b")
    if poly_eval(p, a) == 0 or poly_eval(p, b) == 0:
        raise ValueError("Sturm count requires endpoints not to be roots")
    seq = sturm_sequence(p)
    return sign_variations(seq, a) - sign_variations(seq, b)


def root_count_closed_interval_no_endpoint_roots(p, a, b) -> int:
    """Root count in (a,b) assuming square-free and no endpoint roots."""
    return root_count(p, a, b)


def bisect_isolated_root(p, lo, hi, bits: int = 200):
    """Certify a UNIQUE root of p in (lo,hi) and return a rational bracket.

    Requires square-free p, p(lo)*p(hi) < 0 (a simple root sign change), and
    Sturm root count exactly 1 in (lo,hi).  Returns (lo, hi, info).
    """
    lo, hi = F(lo), F(hi)
    if not is_squarefree(p):
        raise ValueError("polynomial is not square-free")
    assert poly_eval(p, lo) != 0 and poly_eval(p, hi) != 0
    flo, fhi = poly_eval(p, lo), poly_eval(p, hi)
    if not (flo < 0 < fhi or fhi < 0 < flo):
        raise ValueError("endpoints do not bracket a sign change")
    cnt = root_count(p, lo, hi)
    if cnt != 1:
        raise ValueError(f"expected 1 root in ({lo},{hi}), Sturm count = {cnt}")
    target = Fraction(1, 1 << bits)
    while hi - lo > target:
        mid = (lo + hi) / 2
        fm = poly_eval(p, mid)
        if fm == 0:
            return mid, mid, {"exact_rational_root": True, "bits": bits}
        if (fm < 0) == (flo < 0):
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
    return lo, hi, {"exact_rational_root": False, "bits": bits, "sturm_root_count": cnt}


# ---------------------------------------------------------------------------
# The algebraic identities behind vartheta(C7)
# ---------------------------------------------------------------------------

def chebyshev_P7():
    """P_7(y) = 2 T_7(y/2) = z^7+z^-7 for y=z+z^-1, by exact recurrence."""
    # P_0=2, P_1=y, P_{n+1}= y P_n - P_{n-1}
    P0 = poly_low([2])
    P1 = poly_high([1, 0])
    a, b = P0, P1
    for _ in range(2, 8):
        a, b = b, poly_sub(poly_mul(tuple([F(0), F(1)]), b), a)
    return b


def theta_c7_derivation() -> dict:
    """Exact derivation of the minimal polynomials of y=2cos(pi/7) and vartheta(C7)."""
    p_y = poly_high([1, -1, -2, 1])          # y^3 - y^2 - 2y + 1
    cheb_minus = poly_add(chebyshev_P7(), poly_low([2]))  # P_7(y)+2 = 0 at y=2cos(pi/7)
    expected_cheb = poly_high([1, 0, -7, 0, 14, 0, -7, 2])
    assert cheb_minus == expected_cheb, (cheb_minus, expected_cheb)
    quot, rem = poly_divmod(cheb_minus, p_y)
    assert is_zero(rem)
    # rational root test for the cubic
    rat_roots = [r for r in (F(1), F(-1), F(7), F(-7), F(49), F(-49)) if poly_eval(p_y, r) == 0]
    assert rat_roots == []

    t_poly = poly_high([1, 7, -49, 49])      # t^3 + 7 t^2 - 49 t + 49
    # q(7y/(2+y)) * (2+y)^3 computed exactly
    y = tuple([F(0), F(1)])
    den = poly_add(poly_low([2]), y)         # 2 + y
    accum = ZERO
    for i, qi in enumerate(t_poly):
        # qi * (7y)^i * (2+y)^(3-i)
        term = poly_scale(poly_mul(poly_pow(poly_scale(y, 7), i), poly_pow(den, 3 - i)), qi)
        accum = poly_add(accum, term)
    expected = poly_scale(p_y, 392)
    assert accum == expected, (accum, expected)
    q_roots = [r for r in (F(1), F(-1), F(7), F(-7), F(49), F(-49)) if poly_eval(t_poly, r) == 0]
    assert q_roots == []

    # y = 2cos(pi/7) lies in (1,2); p_y has exactly one root there
    assert root_count(p_y, F(1), F(2)) == 1
    # t = 7y/(2+y) is strictly increasing on y>0 and maps (1,2) into (7/3, 14/4)
    assert root_count(t_poly, F(3), F(4)) == 1

    return {
        "y_polynomial": [str(c) for c in reversed(p_y)],
        "chebyshev_P7_plus_2": [str(c) for c in reversed(cheb_minus)],
        "factorization_P7_plus_2": {
            "quotient_by_y_cubic": [str(c) for c in reversed(quot)],
            "remainder_zero": is_zero(rem),
        },
        "y_cubic_rational_roots": [str(r) for r in rat_roots],
        "y_cubic_irreducible_over_Q": len(rat_roots) == 0,
        "t_polynomial": [str(c) for c in reversed(t_poly)],
        "substitution_identity": "q(7y/(2+y))*(2+y)^3 == 392*(y^3-y^2-2y+1)",
        "substitution_check_exact": accum == expected,
        "t_cubic_rational_roots": [str(r) for r in q_roots],
        "t_cubic_irreducible_over_Q": len(q_roots) == 0,
        "y_root_count_in_(1,2)": root_count(p_y, F(1), F(2)),
        "t_root_count_in_(3,4)": root_count(t_poly, F(3), F(4)),
        "statement": "theta(C7) = 7y/(2+y) with y=2cos(pi/7) the unique root of y^3-y^2-2y+1 in (1,2); t is the unique root of t^3+7t^2-49t+49 in (3,4).",
    }


def sqrt5_bracket(bits: int = 200):
    p = poly_high([1, 0, -5])
    lo, hi, info = bisect_isolated_root(p, 2, 3, bits)
    return lo, hi, info


def y_bracket(bits: int = 200):
    p = poly_high([1, -1, -2, 1])
    return bisect_isolated_root(p, 1, 2, bits)


def theta_c7_bracket(bits: int = 200):
    p = poly_high([1, 7, -49, 49])
    return bisect_isolated_root(p, 3, 4, bits)
