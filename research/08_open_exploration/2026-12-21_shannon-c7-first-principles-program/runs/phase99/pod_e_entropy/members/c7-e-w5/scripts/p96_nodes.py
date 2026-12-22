#!/usr/bin/env python3
"""Phase 96 c7-e-w5: exact recursive block-node algebra for F2 mixes.

Supports:
  * base factor nodes (explicit D arrays);
  * mix nodes K_new=[[U,K_A],[K_B,0]] with single-column U[:,j]=-t_A
    (A in {n12,n21}), i.e. exactly the Phase95 records and the w1
    "nested F2" record candidates B_new (+) A;
  * exact Decimal metrics (R_phi,R2,RJ,Rfull,Ea,target,Z,Cfull,H),
    exact D size (product of coordinate counts and A coset sizes),
    exact weighted/2nd-moment coordinate marginals (pm, s2m) and
    unweighted coordinate counts (cnt) of D, recursively, WITHOUT
    materializing huge D sets.

Identity used for a mix node (K_A hitting => Z_A constant over cosets):
  q_v = P_B(y_j = v) = pm_B[j][v],   s(y) = y_j t_A.
  R_phi(new) = R_phi_B + sum_v q_v R_phi_A(v t_A)
  R2(new)    = R2_B    + sum_v q_v R2_A(v t_A)
  RJ(new)    = RJ_B    + sum_v q_v RJ_A(v t_A)
  Ea(new)    = Ea_B    + sum_v q_v Ea_A(v t_A)
  C_full(new) = sum_v s2_B[j][v] C_full_A(v t_A)
  D(new) = sum_v cnt_B[j][v] |C_A(v t_A)|.
"""
from __future__ import annotations

import hashlib
import json
from decimal import Decimal, getcontext

import numpy as np

import p96_lib as M
import audit_lib as L
import dec_fast as F
import p95_lib as P95

P = 7
BASE_NAMES = ("n3", "n6", "n9", "n12", "n15", "n18", "n21",
              "n24", "n27", "n30")


def _ln1u(prec):
    old = getcontext().prec
    getcontext().prec = prec + 30
    try:
        return L.dec_constants(prec + 30)[3]
    finally:
        getcontext().prec = old


def coord_stats_rows(rows, wt, Z, prec):
    """cnt[k][3] int counts, pm[k][3] and s2m[k][3] Decimal, order -1,0,+1."""
    rows = np.asarray(rows, dtype=np.int8)
    wt = np.asarray(wt, dtype=np.int64)
    n = rows.shape[1]
    maxw = int(wt.max()) if len(wt) else 0
    old = getcontext().prec
    getcontext().prec = prec + 35
    try:
        u = L.dec_constants(prec + 30)[2]
        Z = Decimal(Z)
        upow = [Decimal(1)]
        for _ in range(2 * maxw + 2):
            upow.append(upow[-1] * u)
        cnt, pm, s2 = [], [], []
        for k in range(n):
            vals = rows[:, k].astype(np.int64) + 1
            key = wt * 3 + vals
            bc = np.bincount(key, minlength=(maxw + 1) * 3).reshape(maxw + 1, 3)
            cnt_k = [int(x) for x in bc.sum(axis=0)]
            pm_k, s2_k = [], []
            for c in range(3):
                pmv = sum((Decimal(int(bc[w, c])) * upow[w]
                           for w in range(maxw + 1)), Decimal(0)) / Z
                s2v = sum((Decimal(int(bc[w, c])) * upow[2 * w]
                           for w in range(maxw + 1)), Decimal(0)) / (Z * Z)
                pm_k.append(+pmv)
                s2_k.append(+s2v)
            cnt.append(cnt_k)
            pm.append(pm_k)
            s2.append(s2_k)
        return cnt, pm, s2
    finally:
        getcontext().prec = old


class Node:
    pass


def base_node(name, K_rref, rank, pivots, D, metrics, prec):
    old = getcontext().prec
    getcontext().prec = prec + 35
    try:
        nd = Node()
        nd.name = name
        nd.n = int(D.shape[1])
        nd.rank = int(rank)
        nd.K_rref = [[int(v) for v in row] for row in K_rref]
        nd.pivots = list(pivots)
        nd.D = int(len(D))
        nd.metrics = {k: (Decimal(v) if isinstance(v, (int, float, str, Decimal))
                          else v) for k, v in metrics.items()}
        wt = (D != 0).sum(axis=1).astype(np.int64)
        cnt, pm, s2 = coord_stats_rows(D, wt, nd.metrics["Z"], prec)
        nd.cnt, nd.pm, nd.s2m = cnt, pm, s2
        nd.kind = "base"
        nd.construction = {"base": name}
        nd._key16 = hashlib.sha256(json.dumps(nd.K_rref).encode()).hexdigest()[:16]
        return nd
    finally:
        getcontext().prec = old


def get_A_coset_data(A, prec, cache, engines):
    """Exact coset metrics + coordinate stats for C_A(0), C_A(+t), C_A(-t)."""
    eng = engines[A]
    tvec = np.array(P95.TSTAR if A == "n21" else [0, 0, 0, 5], dtype=np.int64) % 7
    out = {}
    old = getcontext().prec
    getcontext().prec = prec + 35
    try:
        for v in (-1, 0, 1):
            vec = (int(v) * tvec) % 7
            code = int(M.encode7(vec.reshape(1, -1))[0])
            m = M.get_coset_metrics(cache, eng, A, code, prec=prec)
            rows, wt = eng.coset_from_code(code)
            cnt, pm, s2 = coord_stats_rows(rows, wt, m["Z"], prec)
            out[v] = {"code": code, "vec": [int(x) for x in vec],
                      "metrics": m, "size": int(len(rows)),
                      "cnt": cnt, "pm": pm, "s2m": s2}
        return out
    finally:
        getcontext().prec = old


def mix_node(name, Bnode, A, j, prec, cache, engines, fac):
    eng = engines[A]
    rA = fac[A]["rank"]
    nA = fac[A]["n"]
    nB = Bnode.n
    assert 0 <= j < nB
    Ares = get_A_coset_data(A, prec, cache, engines)
    tvec = np.array(P95.TSTAR if A == "n21" else [0, 0, 0, 5], dtype=np.int64) % 7
    old = getcontext().prec
    getcontext().prec = prec + 35
    try:
        ln1u = L.dec_constants(prec + 30)[3]
        pmB = Bnode.pm[j]
        s2B = Bnode.s2m[j]
        assert s2B is not None, f"s2 marginals unavailable at coord {j} of {Bnode.name}"
        cntB = Bnode.cnt[j]
        assert cntB is not None, f"cnt marginals unavailable at coord {j} of {Bnode.name}"
        keymap = {-1: 0, 0: 1, 1: 2}
        ZA = Decimal(Ares[0]["metrics"]["Z"])
        for v in (-1, 0, 1):
            assert Ares[v]["metrics"]["Z"] == ZA or \
                abs(Ares[v]["metrics"]["Z"] - ZA) < Decimal(10) ** (-(prec - 15))
        ZB = Decimal(Bnode.metrics["Z"])
        Rphi = Decimal(Bnode.metrics["R_phi"])
        R2 = Decimal(Bnode.metrics["R2"])
        RJ = Decimal(Bnode.metrics["R_J"])
        Ea = Decimal(Bnode.metrics["Ea"])
        Cfull = Decimal(0)
        for v in (-1, 0, 1):
            am = Ares[v]["metrics"]
            q = pmB[keymap[v]]
            Rphi += q * Decimal(am["R_phi"])
            R2 += q * Decimal(am["R2"])
            RJ += q * Decimal(am["R_J"])
            Ea += q * Decimal(am["Ea"])
            Cfull += s2B[keymap[v]] * Decimal(am["C_full"])
        target = Ea * ln1u
        Rfull = -Cfull.ln() - target
        Ztot = ZB * ZA
        H = Ztot.ln() + target
        met = {"R_phi": +Rphi, "R2": +R2, "R_J": +RJ, "R_full": +Rfull,
               "HminusL": +(H - target), "Ea": +Ea, "target": +target,
               "Z": +Ztot, "C_full": +Cfull, "H": +H}
        # counts and coordinate marginals
        Dsize = sum(cntB[keymap[v]] * Ares[v]["size"] for v in (-1, 0, 1))
        cnt_new = [None for _ in range(nB)]
        for jp in range(nB):
            if jp == j:
                cnt_new[jp] = [cntB[iv] * Ares[v]["size"]
                               for iv, v in ((0, -1), (1, 0), (2, 1))]
        pm_new = [list(p) for p in Bnode.pm]
        # second-moment marginals: only the mixing coordinate j of the y-block
        # is derivable from per-coordinate data; other y-coordinates would
        # need joint p_B^2 marginals with y_j, so mark them unavailable.
        s2_new = [None for _ in range(nB)]
        for jp in range(nB):
            if jp == j:
                s2_new[jp] = [+(s2B[iv] * Decimal(Ares[v]["metrics"]["C_full"]))
                              for iv, v in ((0, -1), (1, 0), (2, 1))]
        s2_new_j = s2_new[j]
        for k in range(nA):
            cnt_k = [0, 0, 0]
            pm_k = [Decimal(0)] * 3
            s2_k = [Decimal(0)] * 3
            for v in (-1, 0, 1):
                iv = keymap[v]
                ar = Ares[v]
                for c in range(3):
                    cnt_k[c] += cntB[iv] * ar["cnt"][k][c]
                    pm_k[c] += pmB[iv] * ar["pm"][k][c]
                    s2_k[c] += s2B[iv] * ar["s2m"][k][c]
            cnt_new.append(cnt_k)
            pm_new.append([+x for x in pm_k])
            s2_new.append([+x for x in s2_k])
        # K_new = [[U,K_A],[K_B,0]], U[:,j]=-t_A
        KA = np.array(fac[A]["K_rref"], dtype=np.int64) % P
        KB = np.array(Bnode.K_rref, dtype=np.int64) % P
        U = np.zeros((rA, nB), dtype=np.int64)
        U[:, j] = (-tvec) % P
        Knew = np.vstack([
            np.concatenate([U, KA], axis=1),
            np.concatenate([KB, np.zeros((Bnode.rank, nA), dtype=np.int64)],
                           axis=1),
        ]) % P
        R, piv = L.rref_mod7([[int(x) for x in row] for row in Knew])
        assert len(R) == Bnode.rank + rA, (len(R), Bnode.rank + rA)
        nd = Node()
        nd.name = name
        nd.n = nB + nA
        nd.rank = len(R)
        nd.K_rref = R
        nd.pivots = piv
        nd.D = int(Dsize)
        nd.metrics = met
        nd.cnt, nd.pm, nd.s2m = cnt_new, pm_new, s2_new
        nd.kind = "mix"
        nd.construction = {"mix": {"A": A, "B_name": Bnode.name,
                                   "B_n": nB, "j": int(j),
                                   "U_col": [int(x) for x in ((-tvec) % P)]}}
        nd._key16 = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
        nd.Ares = None  # do not retain heavy structure
        return nd
    finally:
        getcontext().prec = old


def verify_node_invariants(nd, prec):
    """Check sum pm=1, sum s2=Cfull, sum cnt=D for every coordinate."""
    old = getcontext().prec
    getcontext().prec = prec + 35
    try:
        tol = Decimal(10) ** (-(prec - 12))
        for j in range(nd.n):
            if sum(nd.pm[j], Decimal(0)) != 1:
                if abs(sum(nd.pm[j], Decimal(0)) - 1) > tol:
                    return False, f"pm sum j={j}: {sum(nd.pm[j], Decimal(0))}"
            if nd.s2m[j] is not None:
                if abs(sum(nd.s2m[j], Decimal(0)) - Decimal(nd.metrics["C_full"])) > tol:
                    return False, f"s2 sum j={j}"
            if nd.cnt[j] is not None:
                if sum(nd.cnt[j]) != nd.D:
                    return False, f"cnt sum j={j}: {sum(nd.cnt[j])} vs {nd.D}"
        return True, ""
    finally:
        getcontext().prec = old
