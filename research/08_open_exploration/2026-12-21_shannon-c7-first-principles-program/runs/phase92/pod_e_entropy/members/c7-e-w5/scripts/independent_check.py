#!/usr/bin/env python3
"""Phase 92 c7-e-w5: second, independent Decimal prefix-trie evaluator.

This module deliberately does NOT import audit_lib.  It uses a plain
dictionary keyed by prefix bytes (instead of audit_lib's base-3 integer
codes) and a separate implementation of u, phi(C), the entropy sums and
the two-valued extremer.  It is used only to cross-check the exact Decimal
evaluation of a candidate coordinate order.
"""
from __future__ import annotations

import math
from decimal import Decimal, getcontext


def dec_u(prec):
    """u = 1/(2 cos(pi/7)) as the root in (0,1) of u^3 - 2u^2 - u + 1 = 0."""
    getcontext().prec = prec + 20
    x = Decimal("0.5549581320873711914221948")
    for _ in range(120):
        f = x * x * x - 2 * x * x - x + 1
        fp = 3 * x * x - 4 * x - 1
        nx = x - f / fp
        if nx == x:
            break
        x = nx
    # verify residual and pick root branch
    return +x


def phi_pair(C, ln7_for_zero=None):
    """min over two-valued distributions on <=7 atoms (own implementation)."""
    if C <= Decimal(1) / 7:
        return (ln7_for_zero if ln7_for_zero is not None else Decimal(7).ln())
    if C >= 1:
        return Decimal(0)
    best = None
    for m in range(2, 8):
        V = m * C - 1
        if V < 0:
            # tiny negative due to rounding at C=1/m: treat as 0 if negligible
            if V > Decimal(10) ** (-(getcontext().prec - 6)):
                V = Decimal(0)
            else:
                continue
        for k in range(1, m):
            l = m - k
            d = (V / (k * l)).sqrt()
            a = (Decimal(1) - k * d) / m
            b = a + d
            if a < -Decimal(10) ** (-(getcontext().prec - 8)) or b <= 0:
                continue
            if a < 0:
                a = Decimal(0)
            H = Decimal(0)
            if b > 0:
                H -= k * b * b.ln()
            if a > 0:
                H -= l * a * a.ln()
            if best is None or H < best:
                best = H
    if best is None:
        best = -C.ln()
    return best


def trie_decimal_dict(D, order=None, prec=120):
    """Exact Decimal trie metrics via explicit prefix-bytes dictionaries.

    Returns a dict with Decimal entries EP/EL/EC/EH levels and R_phi, R2,
    R_J, R_full, HminusL, Z, Ea, target, C_full, H, lnZ, u, ln1u.
    """
    old = getcontext().prec
    getcontext().prec = prec + 10
    try:
        u = dec_u(prec + 10)
        ln1u = -(u.ln())
        ln7 = Decimal(7).ln()
        rows = D if order is None else [list(r) for r in zip(*[D[:, j] for j in order])]
        # rows is list-of-lists (or numpy rows)
        N = len(rows)
        n = len(rows[0]) if N else 0
        wts = [sum(1 for x in r if x != 0) for r in rows]
        maxw = max(wts) if N else 0
        upow = [Decimal(1)]
        for _ in range(2 * maxw):
            upow.append(upow[-1] * u)
        Z = sum((upow[w] for w in wts), Decimal(0))
        Ea = sum((Decimal(w) * upow[w] for w in wts), Decimal(0)) / Z
        target = Ea * ln1u
        H = sum((-(upow[w] / Z) * (upow[w] / Z).ln() for w in wts), Decimal(0))
        Cfull = sum((upow[2 * w] for w in wts), Decimal(0)) / (Z * Z)
        keys = [b""] * N
        parent_mass = {b"": Z}
        EP = []
        EL = []
        EC = []
        EH = []
        nodes = []
        level_info = []
        for lev in range(n):
            child = {}
            newkeys = [None] * N
            for i in range(N):
                k = keys[i] + bytes((int(rows[i][lev]) + 1,))
                newkeys[i] = k
                child[k] = child.get(k, Decimal(0)) + upow[wts[i]]
            # group children by parent prefix
            bypar = {}
            for k, m in child.items():
                bypar.setdefault(k[:-1], []).append(m)
            ep = Decimal(0)
            el = Decimal(0)
            ec = Decimal(0)
            eh = Decimal(0)
            clist = []
            for par, ms in bypar.items():
                M = parent_mass[par]
                pi_ = M / Z
                s2 = sum((m * m for m in ms), Decimal(0))
                C = s2 / (M * M)
                if C < Decimal(1) / 7:
                    C = Decimal(1) / 7
                if C > 1:
                    C = 1
                ph = phi_pair(C, ln7)
                ep += pi_ * ph
                el += pi_ * (-C.ln())
                ec += pi_ * C
                for m in ms:
                    rr = m / M
                    eh -= pi_ * rr * rr.ln()
                clist.append(C)
            EP.append(ep)
            EL.append(el)
            EC.append(ec)
            EH.append(eh)
            nodes.append(len(child))
            level_info.append(clist)
            keys = newkeys
            parent_mass = child
        Rphi = sum(EP, Decimal(0)) - target
        R2 = sum(EL, Decimal(0)) - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        Rfull = -Cfull.ln() - target
        return {
            "D_size": N, "n": n, "u": u, "ln1u": ln1u, "Z": Z, "Ea": Ea,
            "target": target, "H": H, "C_full": Cfull, "lnZ": Z.ln(),
            "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "HminusL": H - target,
            "EP": EP, "EL": EL, "EC": EC, "EH": EH, "nodes": nodes,
        }
    finally:
        getcontext().prec = old


def trie_decimal_fast(D, order=None, prec=120):
    """Faster exact Decimal R_phi/R2/R_J evaluator (numpy grouping, no EH).

    Independent of audit_lib: uses audit-free numpy grouping to obtain the
    partition blocks and Decimal arithmetic for masses/probabilities/phi.
    """
    import numpy as np
    old = getcontext().prec
    getcontext().prec = prec + 10
    try:
        D = np.asarray(D, dtype=np.int64)
        m, n = D.shape
        if order is None:
            order = list(range(n))
        order = [int(j) for j in order]
        u = dec_u(prec + 10)
        ln1u = -(u.ln())
        ln7 = Decimal(7).ln()
        wt = np.count_nonzero(D, axis=1).astype(np.int64)
        w = [u ** k for k in range(n + 1)]
        Z = sum((w[int(k)] for k in wt), Decimal(0))
        Ea = sum((Decimal(int(k)) * w[int(k)] for k in wt), Decimal(0)) / Z
        target = Ea * ln1u
        Cfull = sum((w[int(k)] * w[int(k)] for k in wt), Decimal(0)) / (Z * Z)
        Rfull = -Cfull.ln() - target
        p = [w[int(k)] / Z for k in wt]
        dig = (D + 1).astype(np.int64)
        parent = np.zeros(m, dtype=np.int64)
        mass = [Decimal(1)]
        EP = Decimal(0)
        EL = Decimal(0)
        RJ = Decimal(0)
        phi_cache = {}
        for lev in range(n):
            key = parent * 3 + dig[:, order[lev]]
            uk, inv = np.unique(key, return_inverse=True)
            ng = len(uk)
            mc = [Decimal(0)] * ng
            for i in range(m):
                mc[int(inv[i])] += p[i]
            par = (uk // 3).astype(np.int64)
            C = [Decimal(0)] * len(mass)
            for g in range(ng):
                q = mc[g] / mass[int(par[g])]
                C[int(par[g])] += q * q
            EC = Decimal(0)
            for b in range(len(mass)):
                Cb = C[b]
                if Cb < Decimal(1) / 7:
                    Cb = Decimal(1) / 7
                if Cb > 1:
                    Cb = Decimal(1)
                ph = phi_cache.get(Cb)
                if ph is None:
                    ph = phi_pair(Cb, ln7)
                    phi_cache[Cb] = ph
                EP += mass[b] * ph
                EL += mass[b] * (-Cb.ln())
                EC += mass[b] * Cb
            RJ += -EC.ln()
            parent = inv.astype(np.int64)
            mass = mc
        return {
            "D_size": int(m), "n": int(n), "prec": prec,
            "R_phi": EP - target, "R2": EL - target, "R_J": RJ - target,
            "R_full": Rfull, "Z": Z, "Ea": Ea, "target": target,
            "C_full": Cfull, "ln1u": ln1u, "u": u,
            "phi_cache_size": len(phi_cache),
        }
    finally:
        getcontext().prec = old
