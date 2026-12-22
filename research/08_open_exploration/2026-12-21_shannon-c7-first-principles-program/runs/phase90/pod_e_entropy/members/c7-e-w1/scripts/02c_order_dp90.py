#!/usr/bin/env python3
"""Phase 90 w1: exact global R_phi/R2 order optimization over all 9! orders (K_ORDER baseline).

For a fixed signed kernel D (n=9), the trie objective decomposes as
R_phi(pi) = -target + sum_{k=0}^{8} step(S_k, pi_{k+1}), where S_k is the
prefix coordinate *set* and step(S,j) is the conditional phi contribution
when coordinate j is appended to S.  Costs depend only on (S,j), so a Boolean
lattice DP over 2^9 subsets gives the exact global optimum over S_9 = 362,880
orders.  Run in float (fast) and high-precision Decimal (strict comparison).
"""
from __future__ import annotations
import argparse
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L
import fast9 as F

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def order_dp(K, prec=80, verbose=True):
    t0 = time.time()
    key, piv = L.rref_key(K)
    assert key is not None
    D, wt = F.build_D_rref(key, 9)
    m = len(D)
    n = 9
    u1 = F.u
    W = [u1 ** int(w) for w in wt]
    Zf = sum(W)
    Wf = [w / Zf for w in W]
    # Decimal constants / probabilities
    u1d, ln1ud, pi_d = L.dec_consts(prec)
    Wd = [u1d ** int(w) for w in wt]
    Zd = sum(Wd, Decimal(0))
    pr = [w / Zd for w in Wd]
    Ea = sum((p * Decimal(int(w)) for p, w in zip(pr, wt)), Decimal(0))
    target = Ea * ln1ud
    # codes per subset (canonical ascending coordinate order)
    codes = [None] * (1 << n)
    codes[0] = [0] * m
    for S in range(1, 1 << n):
        lsb = S & -S
        c = lsb.bit_length() - 1
        Sp = S ^ lsb
        prev = codes[Sp]
        col = D[:, c]
        codes[S] = [prev[r] * 3 + (int(col[r]) + 1) for r in range(m)]
    # digits of D
    dig = [[int(D[r, c]) for c in range(n)] for r in range(m)]

    def step_float(S, j):
        cs = codes[S]
        groups = {}
        for r in range(m):
            pc = cs[r]
            g = groups.get(pc)
            if g is None:
                g = [0.0, 0.0, 0.0]
                groups[pc] = g
            g[dig[r][j] + 1] += Wf[r]
        tot = 0.0
        for g in groups.values():
            mp = g[0] + g[1] + g[2]
            if mp <= 0.0:
                continue
            C = sum((x / mp) ** 2 for x in g if x > 0.0)
            if C < 1.0 / 7.0:
                C = 1.0 / 7.0
            if C > 1.0:
                C = 1.0
            tot += mp * float(F.phi_fast(C))
        return tot

    phi_cache = {}

    def phi_dec_cached(C):
        s = str(C)
        v = phi_cache.get(s)
        if v is None:
            v = L.phi_dec(C)
            phi_cache[s] = v
        return v

    def step_dec(S, j):
        cs = codes[S]
        groups = {}
        for r in range(m):
            pc = cs[r]
            g = groups.get(pc)
            if g is None:
                g = [Decimal(0), Decimal(0), Decimal(0)]
                groups[pc] = g
            g[dig[r][j] + 1] += pr[r]
        tot = Decimal(0)
        one = Decimal(1)
        lo = one / Decimal(7)
        for g in groups.values():
            mp = g[0] + g[1] + g[2]
            if mp <= 0:
                continue
            C = Decimal(0)
            for x in g:
                if x > 0:
                    q = x / mp
                    C += q * q
            if C < lo:
                C = lo
            if C > one:
                C = one
            tot += mp * phi_dec_cached(C)
        return tot

    # float DP
    FULL = (1 << n) - 1
    INF = float('inf')
    dpf = [INF] * (1 << n)
    dpf[0] = 0.0
    parf = [None] * (1 << n)
    order = sorted(range(1 << n), key=lambda s: s.bit_count())
    for S in order:
        if dpf[S] == INF:
            continue
        for j in range(n):
            if (S >> j) & 1:
                continue
            T = S | (1 << j)
            v = dpf[S] + step_float(S, j)
            if v < dpf[T] - 1e-18:
                dpf[T] = v
                parf[T] = (S, j)
    fopt = dpf[FULL] - float(target)
    # backtrack a float-optimal order
    ord_f = []
    T = FULL
    while T:
        S, j = parf[T]
        ord_f.append(j)
        T = S
    ord_f.reverse()

    # Decimal DP
    dpd = {0: Decimal(0)}
    pard = {0: None}
    steps_dec = {}
    for S in order:
        if S not in dpd:
            continue
        base = dpd[S]
        for j in range(n):
            if (S >> j) & 1:
                continue
            T = S | (1 << j)
            st = step_dec(S, j)
            steps_dec[(S, j)] = st
            v = base + st
            if T not in dpd or v < dpd[T]:
                dpd[T] = v
                pard[T] = (S, j)
    dopt = dpd[FULL] - target
    ord_d = []
    T = FULL
    while T:
        S, j = pard[T]
        ord_d.append(j)
        T = S
    ord_d.reverse()
    # Decimal cost of identity order and of float-optimal order
    def cost_dec(ordr):
        S = 0
        tot = Decimal(0)
        for j in ordr:
            tot += step_dec(S, j)
            S |= (1 << j)
        return tot - target
    id_order = list(range(n))
    did = cost_dec(id_order)
    d_of_f = cost_dec(ord_f)
    # count optimal orders and number of optimal choices at each state
    # compute exact count of paths attaining dpd[T]
    count = {0: 1}
    for S in order:
        if S not in dpd:
            continue
        for j in range(n):
            if (S >> j) & 1:
                continue
            T = S | (1 << j)
            if T in dpd and abs(dpd[T] - (dpd[S] + steps_dec[(S, j)])) <= Decimal("1e-65"):
                count[T] = count.get(T, 0) + count.get(S, 0)
    # cost with signflip? not needed
    # R2 along DP path (compute directly for optimal order)
    return {
        "K": [[int(x) for x in r] for r in key],
        "D": m, "prec": prec,
        "target_decimal": L.dec_to_str(target),
        "float_dp_min_R_phi": round(fopt, 15),
        "float_dp_order": ord_f,
        "decimal_dp_min_R_phi": L.dec_to_str(dopt),
        "decimal_optimal_order": ord_d,
        "identity_order_R_phi_decimal": L.dec_to_str(did),
        "delta_optimal_vs_identity": L.dec_to_str(dopt - did),
        "float_order_cost_decimal": L.dec_to_str(d_of_f),
        "optimal_count_paths": count.get(FULL, 0),
        "dp_states_reached": len(dpd),
        "order_opt_strictly_better_than_identity": bool(dopt < did - Decimal("1e-60")),
        "phi_cache_size": len(phi_cache),
        "seconds": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prec", type=int, default=80)
    args = ap.parse_args()
    res = order_dp(L.K9, prec=args.prec)
    res["phase"] = 89
    res["worker"] = "c7-pod-e/p90-w1"
    res["kind"] = "exact_order_dp_new_best_baseline"
    res["baseline_decimal_R_phi"] = L.BASELINE_RPHI_DECIMAL_STR
    (OUT / "02c_order_dp_KORDER.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in (
        "D", "float_dp_min_R_phi", "decimal_dp_min_R_phi",
        "identity_order_R_phi_decimal", "delta_optimal_vs_identity",
        "optimal_count_paths", "order_opt_strictly_better_than_identity",
        "decimal_optimal_order", "seconds")}, indent=1), flush=True)


if __name__ == '__main__':
    main()
