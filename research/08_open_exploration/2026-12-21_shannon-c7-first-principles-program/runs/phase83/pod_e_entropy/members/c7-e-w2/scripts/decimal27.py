#!/usr/bin/env python3
"""decimal_stats.py -- high-precision Decimal prefix-trie statistics.

Computes R_phi, R2, R_J, R_full, E_a, target, C_full, Z for the signed kernel
D of a code in a given coordinate order using Python's Decimal (libmpdec).

u1 is the root of u^3 - 2 u^2 - u + 1 = 0 near 1/(2 cos(pi/7)), refined by
Newton to the working precision.  w_i = u1^{wt_i}; normalization and all
trie masses/collision probabilities/entropies are computed in Decimal.

The exact two-valued extremizer phi(C) on [1/3,1] is evaluated from its closed
form using Decimal sqrt/ln; phi(1)=0, phi(C<=1/3)=ln 3.
"""
from __future__ import annotations
import math

import json
import sys
import time
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

U1_FLOAT = 1.0 / (2.0 * math.cos(math.pi / 7.0))



def u1_decimal(prec):
    """Root of u^3 - 2u^2 - u + 1 near U1_FLOAT at absolute precision prec."""
    with localcontext() as ctx:
        ctx.prec = prec + 20
        u = Decimal(repr(U1_FLOAT))
        for _ in range(12):
            f = ((u - 2) * u - 1) * u + 1
            fp = (3 * u - 4) * u - 1
            u = u - f / fp
        return +u


def _phi_dec(C, ln3, one, two, three, inv2, inv3, D2, D3, D6):
    """Exact phi(C) in Decimal for C in [1/3, 1]."""
    if C >= one:
        return Decimal(0)
    if C <= inv3:
        return ln3
    best = None
    # m=2, k=1 : V = C - 1/2 ; b = 1/2 + sqrt(V/2), a = 1/2 - sqrt(V/2)
    if C >= inv2:
        V = C - inv2
        d = (V / 2).sqrt()
        b = inv2 + d
        a = inv2 - d
        ent = -(b * b.ln())
        if a > 0:
            ent -= a * a.ln()
        best = ent
    # m=3, k=1 : V = C-1/3 ; db=sqrt(2V/3), da=sqrt(V/6)
    V = C - inv3
    if V < 0:
        V = Decimal(0)
    db = (2 * V / 3).sqrt()
    da = (V / 6).sqrt()
    b = inv3 + db
    a = inv3 - da
    ent = -(b * b.ln())
    if a > 0:
        ent -= 2 * (a * a.ln())
    if best is None or ent < best:
        best = ent
    # m=3, k=2 : db=sqrt(V/6), da=sqrt(2V/3)
    b = inv3 + da
    a = inv3 - db
    ent = -2 * (b * b.ln())
    if a > 0:
        ent -= a * a.ln()
    if ent < best:
        best = ent
    return best


def decimal_stats(D, wt, order=None, prec=120, max_levels=None, verbose=False):
    """Exact Decimal stats for D under coordinate order.

    Returns dict with Decimal objects for R_phi, R2, R_J, R_full, E_a,
    target, C_full, Z plus integer n and a levels list of dicts.
    """
    D = np.asarray(D)
    wt = np.asarray(wt).astype(np.int64)
    n = D.shape[1]
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    Dp = D[:, order]
    m = len(Dp)
    t0 = time.time()
    # Extra guard digits so reported digits are stable
    work = prec + 25
    with localcontext() as ctx:
        ctx.prec = work
        u = u1_decimal(work)
        ln1u = -(u.ln())
        ln3 = Decimal(3).ln()
        one = Decimal(1)
        two = Decimal(2)
        three = Decimal(3)
        inv2 = Decimal(1) / two
        inv3 = Decimal(1) / three
        # weight lookup
        wpow = [one]
        for k in range(1, int(wt.max()) + 1):
            wpow.append(wpow[-1] * u)
        w = [wpow[int(k)] for k in wt.tolist()]
        Z = sum(w)
        r = [x / Z for x in w]
        Ea = sum(ri * int(wi) for ri, wi in zip(r, wt.tolist()))
        target = Ea * ln1u
        Cfull = sum(ri * ri for ri in r)
        parent_mass = [one]  # level 0 root
        Ephi_sum = Decimal(0)
        Eneg_sum = Decimal(0)
        ECs = []
        levels = []
        nlev = n if max_levels is None else min(n, max_levels)
        for lev in range(nlev):
            t1 = time.time()
            d = Dp[:, lev].astype(np.int64)
            # child keys: parent id * 7 + digit (digits 0/1/6)
            if lev == 0:
                ck = d
            else:
                ck = gid * 7 + d
            uk, inv = np.unique(ck, return_inverse=True)
            ng_new = len(uk)
            # child masses: sum r_i per child group.  Vectorised grouping with
            # Python Decimal accumulation over rows in group order.
            order_rows = np.argsort(inv, kind="stable")
            inv_sorted = inv[order_rows]
            r_sorted = [r[int(i)] for i in order_rows.tolist()]
            starts = np.flatnonzero(np.r_[True, inv_sorted[1:] != inv_sorted[:-1]])
            cw = []
            # sum Decimal within each group
            ends = np.r_[starts[1:], m]
            for s, e in zip(starts.tolist(), ends.tolist()):
                acc = r_sorted[s]
                for q in range(s + 1, e):
                    acc += r_sorted[q]
                cw.append(acc)
            # parents: uk // 7 gives parent id in compact previous-level order
            par = (uk // 7).tolist()
            # group child masses by parent (contiguous because uk sorted)
            Ephi_lev = Decimal(0)
            Eneg_lev = Decimal(0)
            EC_lev = Decimal(0)
            j = 0
            n_multi = 0
            while j < ng_new:
                g = par[j]
                pm = parent_mass[g]
                # run of children with same parent
                k = j + 1
                while k < ng_new and par[k] == g:
                    k += 1
                if k - j == 1:
                    C = one
                else:
                    ss = cw[j] * cw[j]
                    for q in range(j + 1, k):
                        ss += cw[q] * cw[q]
                    C = ss / (pm * pm)
                EC = pm * C
                EC_lev += EC
                if k - j > 1:
                    n_multi += 1
                    ph = _phi_dec(C, ln3, one, two, three, inv2, inv3, None, None, None)
                    Ephi_lev += pm * ph
                    Eneg_lev += pm * (-(C.ln()))
                j = k
            Ephi_sum += Ephi_lev
            Eneg_sum += Eneg_lev
            ECs.append(EC_lev)
            parent_mass = cw
            gid = inv
            levels.append({"lev": lev, "n_groups": int(ng_new), "n_multi": int(n_multi),
                           "Ephi": Ephi_lev, "Eneg": Eneg_lev, "EC": EC_lev,
                           "sec": time.time() - t1})
            if verbose:
                print(f"  level {lev:2d}: groups {ng_new:6d} multi {n_multi:5d} "
                      f"Ephi {float(Ephi_lev):.9f} ({time.time()-t1:.2f}s)", flush=True)
        Rphi = Ephi_sum - target
        R2 = Eneg_sum - target
        logEC = sum(ec.ln() for ec in ECs)
        RJ = -logEC - target
        Rfull = -(Cfull.ln()) - target
        return {
            "n": int(n), "D": int(m), "prec": int(prec),
            "order": [int(x) for x in order],
            "u1": u, "ln1u": ln1u, "Z": Z, "E_a": Ea, "target": target,
            "C_full": Cfull, "R_phi": Rphi, "R2": R2, "R_J": RJ,
            "R_full": Rfull, "ECs": ECs, "levels": levels,
            "sec": time.time() - t0,
        }


def dec_str(x, digits):
    """Fixed-point decimal string with `digits` fractional digits (rounded)."""
    with localcontext() as ctx:
        ctx.prec = max(len(x.as_tuple().digits) + 30, 400)
        q = Decimal(1).scaleb(-digits)
        return format(x.quantize(q), "f")


if __name__ == "__main__":
    import n27_lib as L
    t0 = time.time()
    D27, wt27 = L.materialize_D27()
    print("materialized D27 in", time.time() - t0, flush=True)
    print("computing Decimal stats for identity order at prec=100 ...", flush=True)
    st = decimal_stats(D27, wt27, list(range(27)), prec=100, verbose=False)
    print("sec", st["sec"])
    for k in ["R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z"]:
        print(k, dec_str(st[k], 80))
