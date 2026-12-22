#!/usr/bin/env python3
"""c7-e-w5 Phase81 independent fast exact-Decimal prefix-trie evaluator.

Same mathematical definitions as audit_lib.trie_decimal, but only branching
trie nodes are expanded in Decimal (single-child nodes contribute C=1, phi=0,
-ln C=0 and are accounted analytically), and phi(C) evaluates only the
float-identified optimal two-valued atom support.  Used for exact audit of
many candidate coordinate orders.
"""
from __future__ import annotations

import math
from decimal import Decimal, getcontext

import numpy as np

import ptc83_lib as al

INV7 = 1.0 / 7.0


def _phi_arg_float(c):
    """Return list of (H, m, k) candidate two-valued optima for collision c."""
    out = []
    if c <= INV7:
        return out
    if c >= 1.0:
        return out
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
            out.append((H, m, k))
    return out


_PHI_FAST_CACHE = {}


def _phi_dec_fast(C):
    """Exact phi(C) at current Decimal precision; float picks candidate support."""
    key = (str(C), getcontext().prec)
    hit = _PHI_FAST_CACHE.get(key)
    if hit is not None:
        return hit
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / 7:
        _PHI_FAST_CACHE[key] = ln7
        return ln7
    if C >= 1:
        _PHI_FAST_CACHE[key] = Decimal(0)
        return Decimal(0)
    cands = _phi_arg_float(float(C))
    if not cands:
        out = -C.ln()
        _PHI_FAST_CACHE[key] = out
        return out
    minh = min(h for h, _, _ in cands)
    keep = [(m, k) for h, m, k in cands if h <= minh + 1e-10]
    best = None
    for m, k in keep:
        l = m - k
        V = C - Decimal(1) / m
        if V < 0:
            V = Decimal(0)
        bb = Decimal(1) / m + (V * l / (k * m)).sqrt()
        aa = Decimal(1) / m - (V * k / (l * m)).sqrt()
        if aa < 0:
            aa = Decimal(0)
        H = Decimal(0)
        if bb > 0:
            H -= k * bb * bb.ln()
        if aa > 0:
            H -= l * aa * aa.ln()
        if best is None or H < best:
            best = H
    out = best if best is not None else -C.ln()
    _PHI_FAST_CACHE[key] = out
    return out


def trie_decimal_fast(D, order=None, prec=100, want_levels=False):
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u = al.dec_constants(prec)
        D = np.asarray(D, dtype=np.int8)
        if order is not None:
            D = D[:, order]
        N, n = D.shape
        wt = np.sum(D != 0, axis=1).astype(np.int64)
        maxw = int(wt.max()) if N else 0
        upow = [Decimal(1)]
        for _ in range(2 * maxw):
            upow.append(upow[-1] * u)
        wts_list = wt.tolist()
        cnt_w = np.bincount(wt, minlength=maxw + 1).tolist()
        Z = sum((upow[w] * cnt_w[w] for w in range(maxw + 1)), Decimal(0))
        Ea_num = sum((upow[w] * cnt_w[w] * w for w in range(maxw + 1)), Decimal(0))
        Ea = Ea_num / Z
        target = Ea * ln1u
        # Cfull and H from exact weight histogram
        cnum = sum((upow[2 * w] * cnt_w[w] for w in range(maxw + 1)), Decimal(0))
        Cfull = cnum / (Z * Z)
        H = Decimal(0)
        for w in range(maxw + 1):
            if cnt_w[w]:
                pw = upow[w] / Z
                H -= Decimal(cnt_w[w]) * pw * pw.ln()
        EP, EL, EC, EH, nodes_list = [], [], [], [], []
        codes = np.zeros(N, dtype=np.int64)
        cat_all = D.astype(np.int64) + 1
        for lev in range(n):
            key = codes * 3 + cat_all[:, lev]
            uniq, inv = np.unique(key, return_inverse=True)
            n_nodes = len(uniq)
            nodes_list.append(n_nodes)
            parents = uniq // 3
            starts = np.r_[0, np.flatnonzero(parents[1:] != parents[:-1]) + 1]
            ends = np.r_[starts[1:], n_nodes]
            counts = ends - starts
            branch_g = np.flatnonzero(counts > 1)
            ep = Decimal(0)
            el = Decimal(0)
            ec = Decimal(0)
            eh = Decimal(0)
            mass_sum_branch = Decimal(0)
            if len(branch_g):
                # row slices per node
                ordr = np.argsort(inv, kind="stable")
                inv_sorted = inv[ordr]
                node_counts = np.bincount(inv, minlength=n_nodes)
                offs = np.zeros(n_nodes + 1, dtype=np.int64)
                np.cumsum(node_counts, out=offs[1:])
                wts_ord = wt[ordr]
                rowmass = [upow[w] for w in wts_ord.tolist()]
                for g in branch_g:
                    a = int(starts[g])
                    b = int(ends[g])
                    ms = []
                    for j in range(a, b):
                        lo = int(offs[j])
                        hi = int(offs[j + 1])
                        ms.append(sum(rowmass[lo:hi], Decimal(0)))
                    M = sum(ms, Decimal(0))
                    scale = M / Z
                    mass_sum_branch += scale
                    s2 = sum((m * m for m in ms), Decimal(0))
                    C = s2 / (M * M)
                    if C < Decimal(1) / 7:
                        C = Decimal(1) / 7
                    if C > 1:
                        C = Decimal(1)
                    ph = _phi_dec_fast(C)
                    ep += scale * ph
                    el += scale * (-C.ln())
                    ec += scale * C
                    for m in ms:
                        if m > 0:
                            r_ = m / M
                            eh -= (m / Z) * r_.ln()
            # single-child parents contribute EC=1 and 0 to EP, EL, EH
            ec += (Decimal(1) - mass_sum_branch)
            EP.append(ep)
            EL.append(el)
            EC.append(ec)
            EH.append(eh)
            codes = inv
        EPsum = sum(EP, Decimal(0))
        ELsum = sum(EL, Decimal(0))
        Rphi = EPsum - target
        R2 = ELsum - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        Rfull = -Cfull.ln() - target
        out = {
            "prec": prec,
            "pi": pi, "cos_pi_over_7": cosv, "u": u, "ln1u": ln1u,
            "D_size": int(N), "n": int(n),
            "Z": Z, "Ea": Ea, "target": target, "H": H,
            "C_full": Cfull,
            "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "HminusL": H - target, "lnZ": Z.ln(),
        }
        if want_levels:
            out["levels"] = {"EP": EP, "EL": EL, "EC": EC, "EH": EH,
                             "nodes": nodes_list}
        return out
    finally:
        getcontext().prec = old
