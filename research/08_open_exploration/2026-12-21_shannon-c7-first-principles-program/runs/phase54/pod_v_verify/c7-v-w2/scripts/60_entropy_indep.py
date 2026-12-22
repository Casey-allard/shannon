#!/usr/bin/env python3
"""Independent Pod-E phase-5 entropy/TRMI/RENYI verifier (no Pod E code imported).

Definitions (natural logs):
  states x in Z7^n, W_s(x,y)=s^{a(x,y)} if every coordinate equal or C7-adjacent
  (diff 0,+-1 mod7), else 0; a=# adjacent coordinates (diff +-1).
  m = p^T W p; q(x,y)=p_x p_y W_xy / m.
  H=-sum p log p; Delta=(H+log m)/n; Lambda=E_q[a]/n; I_q = n Lambda log s - log m.
  D_{3/2}(q||p x p) = 2 log( sum_{x,y} p_x p_y s^{3a/2} / m^{3/2} ).
  TRMI(1/8): 8 n Delta >= I_q.  RENYI(3/2): 8 n Delta >= D_{3/2}.
  stationarity: Wp = m 1; KKT: (Wp)_x=m on supp(p), (Wp)_x>=m off supp.
Also decimal high-precision versions for certified-looking comparisons.
"""
from __future__ import annotations

import itertools
import math
from decimal import Decimal, getcontext
from fractions import Fraction
from typing import Dict

import numpy as np

getcontext().prec = 60
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def states(n):
    return list(itertools.product(range(7), repeat=n))


def index_of(x):
    v = 0
    for k in x:
        v = 7 * v + k
    return v


def a_count(x, y):
    a = 0
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d != 0:
            return None
    return a


def features_dense(n, s, p):
    """p: numpy vector over all 7^n states in lex(base7) order. Returns dict."""
    S = states(n)
    assert len(S) == len(p)
    p = np.asarray(p, float)
    p = p / p.sum()
    W = np.zeros((len(S), len(S)))
    A = np.zeros((len(S), len(S)))
    for i in range(len(S)):
        for j in range(len(S)):
            a = a_count(S[i], S[j])
            if a is not None:
                W[i, j] = s ** a
                A[i, j] = a
    m = float(p @ W @ p)
    q = np.outer(p, p) * W / m
    Eqa = float((q * A).sum())
    H = float(-(p[p > 0] * np.log(p[p > 0])).sum())
    Delta = (H + math.log(m)) / n
    Lam = Eqa / n
    Iq = Eqa * math.log(s) - math.log(m)
    # D_{3/2}: sum p p s^{3a/2} / m^{3/2}
    Z = float(np.sum(np.outer(p, p) * (W > 0) * (s ** (1.5 * A))))
    D32 = 2.0 * (math.log(Z) - 1.5 * math.log(m))
    wp = W @ p
    supp = p > 1e-14
    stat_res = float(np.max(np.abs(wp - m)))
    kkt_on = float(np.max(np.abs(wp[supp] - m)))
    kkt_off = float(np.min(wp[~supp])) if (~supp).any() else float("inf")
    return {"n": n, "s": s, "m": m, "H": H, "Delta": Delta, "Lambda": Lam, "Iq": Iq,
            "D32": D32, "TRMI_lhs8nDelta": 8 * n * Delta,
            "TRMI_ratio": 8 * n * Delta / Iq if Iq > 0 else float("inf"),
            "RENYI_ratio": 8 * n * Delta / D32 if D32 > 0 else float("inf"),
            "stationarity_res": stat_res, "kkt_on_res": kkt_on, "kkt_off_margin_min": kkt_off - m,
            "support_size": int(supp.sum()),
            "wp": wp, "W": W, "A": A, "q": q}


def W_matrix(n, s):
    S = states(n)
    W = np.zeros((len(S), len(S)))
    A = np.zeros((len(S), len(S)))
    for i in range(len(S)):
        for j in range(len(S)):
            a = a_count(S[i], S[j])
            if a is not None:
                W[i, j] = s ** a
                A[i, j] = a
    return W, A


def sparse_dict_features(n, s, pdict):
    """pdict: {index: Fraction} for sparse exact distributions; returns exact-ish dict."""
    S = states(n)
    keys = list(pdict.keys())
    m = Fraction(0)
    for i in keys:
        for j in keys:
            a = a_count(S[i], S[j])
            if a is not None:
                m += pdict[i] * pdict[j] * Fraction(s) ** a
    H = -sum(float(v) * math.log(float(v)) for v in pdict.values())
    Eqa = Fraction(0)
    for i in keys:
        for j in keys:
            a = a_count(S[i], S[j])
            if a is not None and a > 0:
                Eqa += pdict[i] * pdict[j] * Fraction(s) ** a * a / m
    return {"m_exact": m, "m": float(m), "H": H, "support": keys,
            "Eqa_exact": Eqa, "Eqa": float(Eqa)}


def decimal_compare(n, s_frac, pdict):
    """High-precision Decimal check of TRMI/RENYI for sparse rational p and rational s."""
    D = Decimal
    s = D(s_frac.numerator) / D(s_frac.denominator)
    S = states(n)
    keys = list(pdict.keys())
    p = {i: D(pdict[i].numerator) / D(pdict[i].denominator) for i in keys}
    m = D(0)
    Z = D(0)
    Eqa = D(0)
    Wrow = {}
    for i in keys:
        for j in keys:
            a = a_count(S[i], S[j])
            if a is not None:
                w = s ** a
                m += p[i] * p[j] * w
                Eqa += p[i] * p[j] * w * a
                Z += p[i] * p[j] * (s ** (D(3) * a / D(2)))
    H = -sum(p[i] * p[i].ln() for i in keys)
    Delta = (H + m.ln()) / D(n)
    Iq = Eqa * s.ln() - m.ln()
    D32 = D(2) * (Z.ln() - D(3) / D(2) * m.ln())
    lhs = D(8) * D(n) * Delta
    return {"m": m, "H": H, "Delta": Delta, "Iq": Iq, "D32": D32,
            "TRMI_margin": lhs - Iq, "TRMI_ratio": lhs / Iq,
            "RENYI_margin": lhs - D32, "RENYI_ratio": lhs / D32,
            "TRMI_holds": lhs >= Iq, "RENYI_holds": lhs >= D32}


if __name__ == "__main__":
    # quick calibration: uniform p, n=1,2,3
    for n in [1, 2, 3]:
        p = np.ones(7 ** n) / 7 ** n
        r = features_dense(n, 0.6, p)
        print("uniform n", n, "m", r["m"], "Delta", r["Delta"], "Iq", r["Iq"],
              "D32", r["D32"], "TRMI ratio", r["TRMI_ratio"], "RENYI ratio", r["RENYI_ratio"])
