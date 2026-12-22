#!/usr/bin/env python3
"""c7-e-w5 tiny independent recursive PTC evaluator (separate code path).

Pure-Python recursive partition by prefix; no numpy trie / bincount code shared
with audit_lib.trie_float.  Input D is n x n matrix of int8 rows (zero word
included).  Computes R_phi, R2, R_J, R_full, Ea, target, Z, C_full, H-L.
"""
from __future__ import annotations

import math

U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U)
INV7 = 1.0 / 7.0


def _phi(c):
    if c <= INV7:
        return math.log(7.0)
    if c >= 1.0:
        return 0.0
    best = float("inf")
    # exact two-valued extremer over m=2..7 atoms
    for m in range(2, 8):
        V = c - 1.0 / m
        if V < -1e-15:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            l = m - k
            bb = 1.0 / m + math.sqrt(V * l / (k * m))
            aa = 1.0 / m - math.sqrt(V * k / (l * m))
            if aa < -1e-13 or bb <= 0.0:
                continue
            aa = max(aa, 0.0)
            H = 0.0
            if bb > 0.0:
                H -= k * bb * math.log(bb)
            if aa > 0.0:
                H -= l * aa * math.log(aa)
            if H < best:
                best = H
    if best == float("inf"):
        best = -math.log(c)
    return best


def recursive_eval(D, order=None):
    D = [list(map(int, row)) for row in D]
    if order is not None:
        D = [[row[j] for j in order] for row in D]
    n = len(D[0]) if D else 0
    N = len(D)
    wt = [sum(1 for x in row if x != 0) for row in D]
    w = [U ** k for k in wt]
    Z = sum(w)
    p = [x / Z for x in w]
    Ea = sum(pi * k for pi, k in zip(p, wt))
    target = Ea * LN1U
    H = -sum(pi * math.log(pi) for pi in p if pi > 0)
    Cfull = sum(pi * pi for pi in p)
    sums = {"phi": 0.0, "neglogC": 0.0, "C": 0.0, "Hcond": 0.0}

    def rec(ids, lev, mass):
        if lev == n or mass <= 0.0:
            return
        by = {}
        for i in ids:
            by.setdefault(D[i][lev], []).append(i)
        # child masses as fractions of total Z-normalised p
        cm = {k: sum(p[i] for i in v) for k, v in by.items()}
        C = sum((mc / mass) ** 2 for mc in cm.values())
        C = min(1.0, max(INV7, C))
        sums["phi"] += mass * _phi(C)
        sums["neglogC"] += mass * (-math.log(C))
        sums["C"] += mass * C
        for k, v in by.items():
            mc = cm[k]
            if mc > 0:
                r = mc / mass
                sums["Hcond"] -= mass * r * math.log(r)
            rec(v, lev + 1, mc)

    rec(list(range(N)), 0, sum(p))
    return {
        "D_size": N, "n": n, "Z": Z, "Ea": Ea, "target": target, "H": H,
        "C_full": Cfull, "lnZ": math.log(Z),
        "R_phi": sums["phi"] - target,
        "R2": sums["neglogC"] - target,
        "R_J": -sum(  # recomputed at each level below
            []
        ) if False else None,
        "R_full": -math.log(Cfull) - target,
        "HminusL": H - target,
        "sum_Hcond": sums["Hcond"],
        "sum_C_levels": sums["C"],
    }


def recursive_eval_levels(D, order=None):
    """Recursive evaluator returning per-level EC and R_J as well."""
    D = [list(map(int, row)) for row in D]
    if order is not None:
        D = [[row[j] for j in order] for row in D]
    n = len(D[0]) if D else 0
    wt = [sum(1 for x in row if x != 0) for row in D]
    w = [U ** k for k in wt]
    Z = sum(w)
    p = [x / Z for x in w]
    Ea = sum(pi * k for pi, k in zip(p, wt))
    target = Ea * LN1U
    EP = [0.0] * n
    EL = [0.0] * n
    EC = [0.0] * n
    EH = [0.0] * n

    def rec(ids, lev, mass):
        if lev == n or mass <= 0.0:
            return
        by = {}
        for i in ids:
            by.setdefault(D[i][lev], []).append(i)
        cm = {k: sum(p[i] for i in v) for k, v in by.items()}
        C = sum((mc / mass) ** 2 for mc in cm.values())
        Cc = min(1.0, max(INV7, C))
        EP[lev] += mass * _phi(Cc)
        EL[lev] += mass * (-math.log(Cc))
        EC[lev] += mass * C
        for k, v in by.items():
            mc = cm[k]
            if mc > 0:
                r = mc / mass
                EH[lev] -= mass * r * math.log(r)
            rec(v, lev + 1, mc)

    rec(list(range(len(D))), 0, 1.0)
    H = -sum(pi * math.log(pi) for pi in p if pi > 0)
    Cfull = sum(pi * pi for pi in p)
    return {
        "R_phi": sum(EP) - target, "R2": sum(EL) - target,
        "R_J": -sum(math.log(max(c, 1e-300)) for c in EC) - target,
        "R_full": -math.log(Cfull) - target,
        "HminusL": H - target,
        "EP": EP, "EL": EL, "EC": EC, "EH": EH,
        "sum_EH": sum(EH), "H": H,
    }
