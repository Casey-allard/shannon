"""Rigorous rational-interval entropy / overlap arithmetic (Pod E candidates).

Provides:
  * ln_interval(x, bits): rigorous rational enclosure of ln x for rational x>0
    via atanh series with scaling to [1/2,1].
  * entropy_interval(weights): rigorous enclosure of H(p) = -sum p log p.
  * exact m_n(s) = p^T W_s^{otimes n} p evaluation for rational p, s.
  * KKT stationarity / off-support check for a candidate minimizer p.
  * TRMI(1/8) and EOH(9/20,1/2) margin intervals at a rational p.
All computations are exact Fraction except the explicitly enclosed log/sqrt.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from itertools import product

from .interval import Interval, nth_root_fraction

F = Fraction
C7 = 7


# ---------------------------------------------------------------------------
# Rigorous logarithm
# ---------------------------------------------------------------------------

@lru_cache(maxsize=4096)
def _atanh_bound(t: Fraction, bits: int):
    """Enclose atanh(t) for |t|<=1/3 via its Taylor series (rational bounds)."""
    # terms t^(2n+1)/(2n+1)
    s = F(0)
    power = t  # t^(2n+1)
    t2 = t * t
    n = 0
    target = F(1, 1 << (bits + 6))
    while True:
        term = power / (2 * n + 1)
        s += term
        # remainder bound: first omitted magnitude / (1 - t^2)
        next_power = power * t2
        first_omitted_abs = abs(next_power) / (2 * n + 3)
        rem_bound = first_omitted_abs / (1 - t2)
        if rem_bound <= target / (1 + abs(t)):
            break
        power = next_power
        n += 1
        if n > 100000:
            raise RuntimeError("atanh series did not converge")
    # alternating for t<0: remainder lies between 0 and first omitted term;
    # for t>0 all terms positive: remainder in [0, rem_bound]
    if t < 0:
        first = (t * (t2 ** (n + 1))) / (2 * n + 3)
        # S + remainder, remainder between first (negative) and 0
        return Interval(s + first, s)
    return Interval(s, s + rem_bound)


@lru_cache(maxsize=8)
def _ln2_interval(bits: int) -> Interval:
    """ln 2 = 2 atanh(1/3)."""
    a = _atanh_bound(F(1, 3), bits)
    return Interval(2 * a.lo, 2 * a.hi)


@lru_cache(maxsize=8192)
def _ln_interval_cached(num: int, den: int, bits: int) -> Interval:
    x = F(num, den)
    if x <= 0:
        raise ValueError("ln of nonpositive")
    # scale x = y * 2^k with y in [1/2, 1]
    k = 0
    y = x
    while y > 1:
        y /= 2
        k += 1
    while y < F(1, 2):
        y *= 2
        k -= 1
    if y == 1:
        ln_y = Interval(0)
    else:
        t = (y - 1) / (y + 1)
        # y in [1/2,1] => t in [-1/3,0]
        a = _atanh_bound(t, bits)
        ln_y = Interval(2 * a.lo, 2 * a.hi)
    ln2 = _ln2_interval(bits)
    return ln_y + Interval(k) * ln2


def ln_interval(x, bits: int = 60) -> Interval:
    x = F(x)
    if x <= 0:
        raise ValueError("ln of nonpositive")
    return _ln_interval_cached(x.numerator, x.denominator, bits)


def entropy_interval(weights, bits: int = 60) -> Interval:
    """Rigorous enclosure of Shannon entropy H(p) = -sum p_i ln p_i.

    Each term x ln x is enclosed by ln_interval and then rounded OUTWARD to a
    common dyadic grid 2^-B with B = bits + ceil(log2 n) + 4, so the rational
    sum never accumulates a gigantic lcm denominator.  This keeps the proof
    rigorous while making 800+-term Entropies fast.
    """
    w = [F(x) for x in weights if F(x) != 0]
    if any(x < 0 for x in w):
        raise ValueError("negative weight")
    n = len(w)
    if n == 0:
        return Interval(0)
    B = bits + max(1, n.bit_length()) + 4
    scale = 1 << B
    lo_sum = 0
    hi_sum = 0
    for x in w:
        lx = ln_interval(x, bits)
        # x > 0: x*lx.lo <= x ln x <= x*lx.hi
        tlo = x * lx.lo
        thi = x * lx.hi
        # floor(tlo*scale)
        lo_sum += (tlo.numerator * scale) // tlo.denominator
        # ceil(thi*scale) = -floor(-thi*scale)
        hi_sum += -((-thi.numerator * scale) // thi.denominator)
    # H = -sum x ln x in [-hi_sum/scale, -lo_sum/scale]
    return Interval(F(-hi_sum, scale), F(-lo_sum, scale))


# ---------------------------------------------------------------------------
# C7 strong powers: W_s^{otimes n} entries and exact quadratic form
# ---------------------------------------------------------------------------

def c7_diff(d: int) -> int:
    return min(d % 7, (-d) % 7)


def adjacency_count(x, y) -> int:
    """a(x,y) = # coordinates adjacent in C7; returns -1 if some coord is neither equal nor adjacent."""
    a = 0
    for xi, yi in zip(x, y):
        d = c7_diff(xi - yi)
        if d == 0:
            continue
        if d == 1:
            a += 1
        else:
            return -1
    return a


def W_s_entry(x, y, s) -> Fraction:
    a = adjacency_count(x, y)
    if a < 0:
        return F(0)
    return F(s) ** a


def eval_m_n(p, n: int, s) -> Fraction:
    """Exact m_n(s) at a rational distribution p (dict tuple->Fraction)."""
    s = F(s)
    total = F(0)
    items = list(p.items())
    for x, px in items:
        for y, py in items:
            a = adjacency_count(x, y)
            if a >= 0:
                total += px * py * (s ** a)
    return total


def Wp_vector(p, n: int, s):
    """Exact (W_s^{otimes n} p)_y for every y in Z_7^n."""
    s = F(s)
    out = {}
    items = list(p.items())
    for y in product(range(7), repeat=n):
        val = F(0)
        for x, px in items:
            a = adjacency_count(x, y)
            if a >= 0:
                val += px * (s ** a)
        out[y] = val
    return out


def kkt_audit(p, n: int, s) -> dict:
    """Check sum(p)=1, positivity, stationarity on support, off-support slack."""
    s = F(s)
    p = {tuple(k): F(v) for k, v in p.items()}
    total_mass = sum(p.values())
    assert total_mass == 1, total_mass
    assert all(v > 0 for v in p.values())
    m = eval_m_n(p, n, s)
    Wp = Wp_vector(p, n, s)
    on_support_residuals = [Wp[x] - m for x in p]
    off_support = [Wp[y] - m for y in Wp if y not in p]
    return {
        "n": n, "s": str(s), "support_size": len(p),
        "mass": str(total_mass),
        "m": str(m), "m_float": float(m),
        "all_on_support_equal_m": all(r == 0 for r in on_support_residuals),
        "max_abs_on_support_residual": str(max(abs(r) for r in on_support_residuals)),
        "min_off_support_slack": str(min(off_support)) if off_support else None,
        "min_off_support_slack_float": float(min(off_support)) if off_support else None,
        "n_off_support_negative": sum(1 for r in off_support if r < 0),
        "stationarity_and_feasibility_ok": all(r == 0 for r in on_support_residuals)
                                            and all(r >= 0 for r in off_support),
    }


# ---------------------------------------------------------------------------
# TRMI / EOH margin intervals at a rational distribution
# ---------------------------------------------------------------------------

def q_distribution(p, n: int, s):
    """Enumerate q(x,y) = p_x p_y W(x,y) / m_n(s) as rational dict."""
    s = F(s)
    m = eval_m_n(p, n, s)
    q = {}
    for x, px in p.items():
        for y, py in p.items():
            a = adjacency_count(x, y)
            if a >= 0:
                q[(x, y)] = px * py * (s ** a) / m
    return q, m


def _iv_json(iv: Interval, include_exact_if_bits: int = 900) -> dict:
    """Compact JSON description of an Interval; exact strings only when small."""
    out = {
        "approx": float(iv.midpoint),
        "width_float": float(iv.hi - iv.lo),
        "lo_approx_float": float(iv.lo),
        "hi_approx_float": float(iv.hi),
    }
    bits = max(abs(iv.lo.numerator).bit_length(), iv.lo.denominator.bit_length(),
               abs(iv.hi.numerator).bit_length(), iv.hi.denominator.bit_length())
    if bits <= include_exact_if_bits:
        out["lo"] = str(iv.lo)
        out["hi"] = str(iv.hi)
    else:
        out["exact_strings_omitted"] = True
        out["endpoint_bitlength"] = bits
    return out


def trmi_eoh_margins(p, n: int, s, bits: int = 50) -> dict:
    """Certified intervals for Delta, Lambda, I_q and TRMI/EOH margins."""
    p = {tuple(k): F(v) for k, v in p.items()}
    s = F(s)
    assert sum(p.values()) == 1
    m = eval_m_n(p, n, s)
    log_m = ln_interval(m, bits)
    Hp = entropy_interval(list(p.values()), bits)
    Delta = (Hp + log_m) / n
    q, _ = q_distribution(p, n, s)
    Hq = entropy_interval(list(q.values()), bits)
    Iq = 2 * Hp - Hq
    # E_q[a] exact
    Ea = F(0)
    for (x, y), qv in q.items():
        a = adjacency_count(x, y)
        Ea += qv * a
    Lam = Ea / n
    # TRMI: Delta >= (1/8) Iq/n  => G_trmi = Delta - Iq/(8n)
    G_trmi = Delta - Interval(F(1, 8) / n) * Iq
    # EOH: Delta >= (9/20) sqrt(Lambda)
    sqrt_Lam = nth_root_fraction(Lam, 2, bits)
    G_eoh = Delta - Interval(F(9, 20)) * sqrt_Lam
    return {
        "n": n, "s": str(s),
        "m": str(m), "m_float": float(m),
        "H_p": _iv_json(Hp),
        "H_q": _iv_json(Hq),
        "Delta": _iv_json(Delta),
        "Lambda": str(Lam), "Lambda_float": float(Lam),
        "I_q": _iv_json(Iq),
        "TRMI_margin": {**_iv_json(G_trmi),
                        "certified_positive": G_trmi.lo > 0,
                        "certified_negative": G_trmi.hi < 0},
        "EOH_margin": {**_iv_json(G_eoh),
                       "certified_positive": G_eoh.lo > 0,
                       "certified_negative": G_eoh.hi < 0},
        "note": "margins positive => inequality holds at this rational point; global optimality of p is NOT proved by this certificate.",
    }
