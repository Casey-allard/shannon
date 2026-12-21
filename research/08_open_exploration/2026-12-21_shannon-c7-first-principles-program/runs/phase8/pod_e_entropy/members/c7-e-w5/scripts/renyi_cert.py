#!/usr/bin/env python3
"""Rigorous rational-interval certificates for the Rényi-family candidates.

For alpha>1 and an exact rational distribution p with exact energy m=p^T W_s p:
  E_alpha = p^T W_{s^alpha}^{otimes n} p = sum_a c_a (s^alpha)^a,
  where c_a = sum_{i,j: a(i,j)=a} p_i p_j  (exact rational).
  D_alpha(q||p x p) = (ln E_alpha - alpha ln m)/(alpha-1).
For rational alpha and s in (0,1), s^alpha = exp(alpha ln s) is enclosed by
rigorous rational exponential bounds built from Taylor series with a geometric
tail bound; ln is enclosed by exact_cert.ln_iv (rational atanh series).
  RENYI(alpha): 8 n Delta >= D_alpha,   n Delta = H(p)+ln m.
  RENYI(3/2) at alpha=3/2 is the candidate; alpha=2 equals S8 (ln(1+chi^2)).
All interval endpoints are exact Fractions with outward rounding (ptc_core.Iv).
"""
from __future__ import annotations

from fractions import Fraction as F

import ptc_core as C
import exact_cert as X


def exp_bounds(x: F, terms: int = 80):
    """Rigorous rational (lo,hi) for exp(x), x rational (signed)."""
    x = F(x)
    if x == 0:
        return F(1), F(1)
    if x < 0:
        lo, hi = exp_bounds(-x, terms)
        return F(1) / hi, F(1) / lo
    # x > 0: Taylor through N terms (k=0..N), tail geometric majorant
    term = F(1)
    ssum = F(1)
    for k in range(1, terms + 1):
        term = term * x / k
        ssum += term
    next_term = term * x / (terms + 1)
    ratio = x / (terms + 2)
    if ratio >= 1:
        raise ValueError("exp_bounds: x too large for chosen terms")
    rem = next_term / (1 - ratio)
    return ssum, ssum + rem


def exp_iv(x: C.Iv, terms: int = 80):
    lo, _ = exp_bounds(x.lo, terms)
    _, hi = exp_bounds(x.hi, terms)
    return C.Iv(lo, hi)


def overlap_counts(n: int, p: dict):
    """Exact c_a = sum_{i,j in supp, a(i,j)=a} p_i p_j for a=0..n."""
    c = [F(0)] * (n + 1)
    for i, pi in p.items():
        if pi == 0:
            continue
        for j, a in C.NBR[n][i]:
            pj = p.get(j)
            if pj is not None and pj != 0:
                c[a] += pi * pj
    return c


def p_times_W_times_p(n, s, p, alpha, terms=80):
    """Rigorous interval for E_alpha = sum c_a exp(alpha*a*ln s)."""
    s = F(s)
    alpha = F(alpha)
    c = overlap_counts(n, p)
    lns_lo, lns_hi = C.ln_bounds(s)
    E = C.Iv(F(0))
    for a, ca in enumerate(c):
        if ca == 0:
            continue
        ex_lo = alpha * a * lns_lo
        ex_hi = alpha * a * lns_hi
        # ensure order (lns_lo <= lns_hi, alpha*a >=0)
        if ex_lo > ex_hi:
            ex_lo, ex_hi = ex_hi, ex_lo
        term_iv = exp_iv(C.Iv(ex_lo, ex_hi), terms)
        E = E + C.Iv(ca) * term_iv
    return E, c


def renyi_certificate(n: int, s: F, p: dict, m: F = None, alpha=F(3, 2), terms: int = 80):
    """Rigorous certificate for 8 n Delta >= D_alpha at an exact rational point."""
    s = F(s)
    alpha = F(alpha)
    p = {int(k): F(v) for k, v in p.items() if F(v) != 0}
    assert sum(p.values()) == 1
    if m is None:
        m = sum(p[i] * p[j] * (s ** a) for i in p for j, a in C.NBR[n][i] if j in p)
    m = F(m)
    E, c = p_times_W_times_p(n, s, p, alpha, terms)
    Hp = X.entropy_iv(p)
    lnm = X.ln_iv(m)
    lnE = C.iv_log(E)
    nDelta = Hp + lnm
    D = (lnE - C.Iv(alpha) * lnm) / (C.Iv(alpha) - C.Iv(1))
    GR = C.Iv(F(8)) * nDelta - D
    ratio = C.Iv(F(8)) * nDelta / D
    sign = "positive" if GR.lo > 0 else ("negative" if GR.hi < 0 else "undetermined")
    return {
        "n": n, "s": str(s), "s_float": float(s),
        "alpha": str(alpha), "alpha_float": float(alpha),
        "support_size": len(p), "m": str(m), "m_float": float(m),
        "nDelta": [float(nDelta.lo), float(nDelta.hi)],
        "E_alpha": [float(E.lo), float(E.hi)],
        "D_alpha": [float(D.lo), float(D.hi)],
        "GR_8nDelta_minus_D": [float(GR.lo), float(GR.hi)],
        "GR_sign": sign,
        "RENYI_holds_certified": bool(GR.lo > 0),
        "RENYI_fails_certified": bool(GR.hi < 0),
        "ratio_8nDelta_over_D": [float(ratio.lo), float(ratio.hi)],
        "c_a_exact": [str(x) for x in c],
    }
