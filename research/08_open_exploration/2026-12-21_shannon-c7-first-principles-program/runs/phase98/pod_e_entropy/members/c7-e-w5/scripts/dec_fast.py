#!/usr/bin/env python3
"""Faster exact Decimal prefix-trie metrics (own implementation).

Same definitions as audit_lib.trie_decimal, but:
  * node masses are accumulated by (node, weight) multiplicities with
    numpy grouping instead of one Decimal addition per row;
  * the per-child entropy EH is not computed (not needed: H is computed
    directly from the weight histogram, HminusL = H - target);
  * only R_phi, R2, R_J, R_full, HminusL, Ea, target, Z, C_full, H and
    optional per-level EP/EL/EC are returned.

Checked against audit_lib.trie_decimal on all audited full-D tries.
"""
from __future__ import annotations

from decimal import Decimal, getcontext

import numpy as np

import audit_lib as L


def trie_decimal_fast(D, prec=80, want_levels=False, want_RJ=True):
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u = L.dec_constants(prec)
        D = np.asarray(D, dtype=np.int8)
        N, n = D.shape
        wt = np.sum(D != 0, axis=1).astype(np.int64)
        maxw = int(wt.max()) if N else 0
        upow = [Decimal(1)]
        for _ in range(2 * maxw):
            upow.append(upow[-1] * u)
        counts_w = np.bincount(wt, minlength=maxw + 1).tolist()
        wts = wt.tolist()
        Z = sum((upow[w] * counts_w[w] for w in range(maxw + 1)), Decimal(0))
        Ea_num = sum((upow[w] * w * counts_w[w] for w in range(maxw + 1)), Decimal(0))
        Ea = Ea_num / Z
        target = Ea * ln1u
        cnum = sum((upow[2 * w] * counts_w[w] for w in range(maxw + 1)), Decimal(0))
        Cfull = cnum / (Z * Z)
        H = Decimal(0)
        for w in range(maxw + 1):
            if counts_w[w]:
                p = upow[w] / Z
                H -= counts_w[w] * p * p.ln()
        rows = np.ascontiguousarray((D.astype(np.int16) + 1).astype(np.int64))
        prev_masses = [Z]
        prev_uniq = np.zeros(1, dtype=np.int64)
        row_code = np.zeros(N, dtype=np.int64)
        EP = []
        EL = []
        EC = []
        ln7 = Decimal(7).ln()
        inv7 = Decimal(1) / Decimal(7)
        for lev in range(n):
            child_row = row_code * 3 + rows[:, lev]
            uniq, inv = np.unique(child_row, return_inverse=True)
            K = len(uniq)
            # accumulate node masses by (node, weight)
            key = inv.astype(np.int64) * (maxw + 1) + wt
            uu, cc = np.unique(key, return_counts=True)
            grp_node = (uu // (maxw + 1)).tolist()
            grp_w = (uu % (maxw + 1)).tolist()
            grp_c = cc.tolist()
            masses = [None] * K
            for node, wv, cnt in zip(grp_node, grp_w, grp_c):
                m = upow[wv]
                if cnt != 1:
                    m = m * cnt
                cur = masses[node]
                if cur is None:
                    masses[node] = m
                else:
                    masses[node] = cur + m
            # parent index of each current node
            par_code = uniq // 3
            parent_idx = np.searchsorted(prev_uniq, par_code)
            # verify mapping is exact
            # (prev_uniq[parent_idx] == par_code)
            # s2 per parent: sum of child masses^2
            s2 = [Decimal(0)] * len(prev_masses)
            for m, pidx in zip(masses, parent_idx.tolist()):
                s2[pidx] += m * m
            ep = Decimal(0)
            el = Decimal(0)
            ec = Decimal(0)
            for M, s2v in zip(prev_masses, s2):
                if not s2v:
                    continue
                C = s2v / (M * M)
                piv = M / Z
                if C >= 1:
                    ec += piv
                    continue
                if C <= inv7:
                    ph = ln7
                else:
                    ph = L.phi_dec(C)
                lnc = C.ln()
                if ph:
                    ep += piv * ph
                el -= piv * lnc
                ec += piv * C
            EP.append(ep)
            EL.append(el)
            EC.append(ec)
            prev_masses = masses
            prev_uniq = uniq
            row_code = uniq[inv]
        Rphi = sum(EP, Decimal(0)) - target
        R2 = sum(EL, Decimal(0)) - target
        out = {
            "prec": prec, "D_size": N, "n": n,
            "pi": pi, "cos_pi_over_7": cosv, "u": u, "ln1u": ln1u,
            "theta": Decimal(7) * cosv / (Decimal(1) + cosv),
            "Z": Z, "Ea": Ea, "target": target, "H": H,
            "C_full": Cfull,
            "R_phi": Rphi, "R2": R2,
            "HminusL": H - target, "lnZ": Z.ln(),
        }
        if want_RJ:
            out["R_J"] = sum((-x.ln() for x in EC), Decimal(0)) - target
            out["R_full"] = -Cfull.ln() - target
        if want_levels:
            out["levels"] = {"EP": EP, "EL": EL, "EC": EC}
        return out
    finally:
        getcontext().prec = old
