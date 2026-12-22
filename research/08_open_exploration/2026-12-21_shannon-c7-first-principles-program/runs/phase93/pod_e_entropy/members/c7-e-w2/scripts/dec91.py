#!/usr/bin/env python3
"""p91-w2: faster high-precision Decimal trie metrics (w1-style contiguous
lexicographic prefix groups) for generic D / order; used to validate any
candidate to Decimal precision."""
from __future__ import annotations
import time
import numpy as np
from decimal import Decimal, getcontext

import lib91 as L


def trie_decimal_fast(D, wt=None, order=None, prec=180, want_levels=False):
    old = getcontext().prec
    try:
        getcontext().prec = prec + 30
        u1, ln1u = L.decimal_constants(prec + 5)
        getcontext().prec = prec + 30
        D = np.asarray(D, dtype=np.int8)
        m, n = D.shape
        if wt is None:
            wt = np.count_nonzero(D, axis=1).astype(np.int64)
        wt = np.asarray(wt, dtype=np.int64)
        if order is None:
            order = list(range(n))
        else:
            order = [int(x) for x in order]
        maxw = int(wt.max())
        powers = [Decimal(1)]
        for _ in range(maxw):
            powers.append(powers[-1] * u1)
        w_dec = [powers[int(k)] for k in wt.tolist()]
        Z = sum(w_dec, Decimal(0))
        p_dec = [x / Z for x in w_dec]
        Ea = sum((p_dec[i] * int(wt[i]) for i in range(m)), Decimal(0))
        target = Ea * ln1u
        Cfull = sum((x * x for x in p_dec), Decimal(0))
        ln3 = Decimal(3).ln()
        Dp = D[:, order]
        cat = Dp.astype(np.int64) + 1
        pow3 = np.array([3 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
        full = cat @ pow3
        perm = np.argsort(full, kind="stable")
        codes = full[perm]
        p = [p_dec[i] for i in perm.tolist()]
        EP = Decimal(0)
        EL = Decimal(0)
        EC_levels = []
        divs = [3 ** (n - 1 - i) for i in range(n)]
        for lev in range(n):
            c = codes // divs[lev]
            chg = np.flatnonzero(c[1:] != c[:-1]) + 1
            starts = np.concatenate(([0], chg))
            ends = np.concatenate((chg, [m]))
            cm = []
            for st, en in zip(starts.tolist(), ends.tolist()):
                if en - st == 1:
                    cm.append(p[st])
                elif en - st == 2:
                    cm.append(p[st] + p[st + 1])
                else:
                    cm.append(sum(p[st:en], Decimal(0)))
            child_keys = c[starts]
            parents = child_keys // 3
            pchg = np.flatnonzero(parents[1:] != parents[:-1]) + 1
            pstarts = np.concatenate(([0], pchg))
            pends = np.concatenate((pchg, [len(parents)]))
            EC_lev = Decimal(0)
            for st, en in zip(pstarts.tolist(), pends.tolist()):
                if en - st == 1:
                    mp = cm[st]
                    EC_lev += mp
                    continue
                mp = sum(cm[st:en], Decimal(0))
                s2 = sum((x * x for x in cm[st:en]), Decimal(0))
                Cp = s2 / (mp * mp)
                if Cp < Decimal(1) / Decimal(3):
                    Cp = Decimal(1) / Decimal(3)
                if Cp > 1:
                    Cp = Decimal(1)
                EC_lev += mp * Cp
                if Cp < 1:
                    EP += mp * L.phi_decimal(Cp, ln3, prec)
                    EL += mp * (-Cp.ln())
            EC_levels.append(EC_lev)
        R2 = EL - target
        Rphi = EP - target
        RJ = sum((-x.ln() for x in EC_levels), Decimal(0)) - target
        Rfull = -Cfull.ln() - target
        out = {"R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
               "Ea": Ea, "target": target, "Z": Z, "C_full": Cfull,
               "D_size": int(m), "prec": prec}
        if want_levels:
            out["EC_levels"] = EC_levels
        return out
    finally:
        getcontext().prec = old


if __name__ == "__main__":
    import sys
    t0 = time.time()
    D27, wt27 = L.baseline_D27()
    r = trie_decimal_fast(D27, wt27, prec=180)
    print("fast dec n27 sec", round(time.time() - t0, 2), "Rphi", L.dec_str(r["R_phi"], 60))
    print("R2", L.dec_str(r["R2"], 40), "Rfull", L.dec_str(r["R_full"], 40))
