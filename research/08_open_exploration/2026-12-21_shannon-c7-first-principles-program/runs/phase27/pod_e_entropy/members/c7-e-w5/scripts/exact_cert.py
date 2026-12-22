#!/usr/bin/env python3
"""Phase-2 c7-e-w5: rigorous exact-rational-point certificates for TRMI(1/8).

For an exact rational distribution p on V_n (n<=3) at rational s and exact
rational m=p^T W_s^{otimes n} p, compute H(p), H(q), ln m, I_q=2H(p)-H(q),
G=H(p)+ln m-(1/8)I_q and the TRMI ratio (H(p)+ln m)/I_q using:
  * exact Fraction weights p, m, q(x,y)=p_x p_y W(x,y)/m, E_q[a];
  * exact Fraction interval arithmetic (ptc_core.Iv) with outward rounding and
    rigorous rational atanh-series log bounds (ptc_core.ln_bounds, cached).
Signs are therefore certified (not merely floating-point estimates).
"""
from __future__ import annotations

from fractions import Fraction as F

import ptc_core as C

LN_CACHE: dict[F, tuple[F, F]] = {}


def ln_iv(x: F):
    x = F(x)
    if x <= 0:
        raise ValueError("log of nonpositive")
    if x not in LN_CACHE:
        LN_CACHE[x] = C.ln_bounds(x)
    lo, hi = LN_CACHE[x]
    return C.Iv(lo, hi)


def neg_ln_iv(x: F):
    iv = ln_iv(x)
    return C.Iv(-iv.hi, -iv.lo)


def entropy_iv(dist: dict):
    """Rigorous interval for -sum_w w log w for a distribution dict Fraction->Fraction."""
    # group equal weights to limit log evaluations
    counts: dict[F, int] = {}
    for w in dist.values():
        if w == 0:
            continue
        counts[w] = counts.get(w, 0) + 1
    H = C.Iv(F(0))
    for w, cnt in counts.items():
        H = H + C.Iv(F(cnt)) * C.Iv(w) * neg_ln_iv(w)
    return H


def build_q(n: int, s: F, p: dict, m: F):
    """Exact rational q(x,y)=p_x p_y s^{a}/m on nonzero pairs; also E_q[a] exact."""
    q: dict[tuple[int, int], F] = {}
    E = F(0)
    for i, pi in p.items():
        if pi == 0:
            continue
        for j, a in C.NBR[n][i]:
            pj = p.get(j)
            if pj is None or pj == 0:
                continue
            val = pi * pj * (s ** a) / m
            if val != 0:
                q[(i, j)] = val
                E += val * a
    return q, E


def cert_dict(d):
    """Compact serializable view of an interval certificate."""
    out = {}
    for k, v in d.items():
        if isinstance(v, C.Iv):
            out[k] = {"lo": float(v.lo), "hi": float(v.hi)}
        else:
            out[k] = v
    return out


def rational_point_certificate(n: int, s: F, p: dict, m: F = None, beta=F(1, 8),
                               include_strong: bool = True):
    """Rigorous TRMI(beta) certificate at an exact rational point."""
    s = F(s)
    p = {int(k): F(v) for k, v in p.items() if F(v) != 0}
    assert sum(p.values()) == 1, "weights must sum to 1 exactly"
    if m is None:
        m = sum(p[i] * p[j] * (s ** a) for i in p for j, a in C.NBR[n][i] if j in p)
    m = F(m)
    assert m > 0
    # exact objective identity
    m_direct = sum(p[i] * p[j] * (s ** a) for i in p for j, a in C.NBR[n][i] if j in p)
    assert m_direct == m
    q, E = build_q(n, s, p, m)
    qsum = sum(q.values())
    assert qsum == 1, f"q sum not 1: {qsum}"
    Hp = entropy_iv(p)
    Hq = entropy_iv(q)
    lnm = ln_iv(m)
    neg_lnm = C.Iv(-lnm.hi, -lnm.lo)
    Delta = (Hp + lnm) / C.Iv(F(n))
    Iq = C.Iv(F(2)) * Hp - Hq
    G = Hp + lnm - C.Iv(beta) * Iq
    ratio = (Hp + lnm) / Iq  # = Delta/(Iq/n)
    G_strong = Hp - C.Iv(F(9, 8)) * neg_lnm  # H - (9/8)(-ln m) >=0 sufficient for beta=1/8
    strong_ratio = Hp / neg_lnm
    HYgivenX = Hq - Hp

    def sign(iv):
        if iv.lo > 0:
            return "positive"
        if iv.hi < 0:
            return "negative"
        return "undetermined"

    out = {
        "n": n,
        "s": str(s),
        "s_float": float(s),
        "support_size": len(p),
        "m": str(m),
        "m_float": float(m),
        "q_support_entries": len(q),
        "q_sum_exact": str(qsum),
        "E_q_a": str(E),
        "Lambda": str(E / n),
        "beta": str(beta),
        "Hp": [float(Hp.lo), float(Hp.hi)],
        "Hq": [float(Hq.lo), float(Hq.hi)],
        "lnm": [float(lnm.lo), float(lnm.hi)],
        "Delta": [float(Delta.lo), float(Delta.hi)],
        "Iq": [float(Iq.lo), float(Iq.hi)],
        "G_beta": [float(G.lo), float(G.hi)],
        "G_sign": sign(G),
        "TRMI_ratio": [float(ratio.lo), float(ratio.hi)],
        "TRMI_holds_certified": bool(G.lo > 0),
        "TRMI_fails_certified": bool(G.hi < 0),
        "HypYX": [float(HYgivenX.lo), float(HYgivenX.hi)],
    }
    if include_strong:
        out["G_strong_9over8"] = [float(G_strong.lo), float(G_strong.hi)]
        out["G_strong_sign"] = sign(G_strong)
        out["H_over_minus_lnm"] = [float(strong_ratio.lo), float(strong_ratio.hi)]
    return out
