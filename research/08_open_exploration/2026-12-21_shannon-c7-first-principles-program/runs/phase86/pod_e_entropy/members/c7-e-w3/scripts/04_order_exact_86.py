#!/usr/bin/env python3
"""Phase 86 c7-e-w3: independent exact subset DP over ALL 12! coordinate
orders for n12 D153 (exact global order optimum for R_phi, and R2 / R_J
order optima for comparison).

Key observation (order theory): for fixed signed kernel D with probability
law p, the expected level contribution of reading coordinate j immediately
after the coordinate set S (in any order) depends only on the SET S:
  cost_phi(S,j) = sum_blocks mass(block) * phi( sum_c (mass(block_c)/mass(block))^2 )
  cost_R2(S,j)  = sum_blocks mass(block) * (-ln( sum_c q_c^2 ))
  cost_RJ(S,j)  = -ln( sum_blocks mass(block) * sum_c q_c^2 )
Hence R_phi(order) = sum_i cost_phi(S_i, j_i) - target, and the min over all
n! orders is a shortest path on the Boolean lattice (2^12=4096 states,
12*2^11=24576 transitions).  This is a fresh implementation (own_lib-only)
of the Phase81 c7-e-w3 order-DP claim; it re-derives the global R_phi
optimum and the exact alternative-order tie from the brief.

Writes outputs/04_order_exact.json.  All checks must pass.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_12 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CHECKS = []
ALT_ORDER = [0, 1, 8, 3, 4, 11, 10, 9, 7, 6, 5, 2]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def order_cost(D, p, order, want=("phi", "R2", "RJ")):
    """Sum of per-level costs along an order (independent direct grouping)."""
    D = np.asarray(D, dtype=np.int64)
    dig = (D + 1).astype(np.int64)
    m, n = D.shape
    parent = np.zeros(m, dtype=np.int64)
    mass = np.array([1.0])
    tot = {"phi": 0.0, "R2": 0.0, "RJ": 0.0}
    for lev in range(n):
        key = parent * 3 + dig[:, order[lev]]
        uk, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uk))
        par = (uk // 3).astype(np.int64)
        mp = mass[par]
        ratio = mc / mp
        C = np.bincount(par, weights=ratio * ratio, minlength=len(mass))
        Cc = np.clip(C, 1.0 / 7.0, 1.0)
        tot["phi"] += float(mass @ L.phi_vec(Cc))
        tot["R2"] += float(mass @ (-np.log(Cc)))
        tot["RJ"] += float(-np.log(mass @ Cc))
        parent = inv.astype(np.int64)
        mass = mc
    return tot


def subset_dp(D, p, n):
    m = D.shape[0]
    dig = (D + 1).astype(np.int32)
    nmask = 1 << n
    t0 = time.time()
    keys = np.zeros((nmask, m), dtype=np.int32)
    for mask in range(1, nmask):
        lb = mask & (-mask)
        b = lb.bit_length() - 1
        keys[mask] = keys[mask ^ lb] * 3 + dig[:, b]
    nan = np.nan
    cost_phi = np.full((nmask, n), nan)
    cost_R2 = np.full((nmask, n), nan)
    cost_RJ = np.full((nmask, n), nan)
    for mask in range(nmask):
        if mask == nmask - 1:
            continue
        uq, inv = np.unique(keys[mask], return_inverse=True)
        inv = inv.astype(np.int32)
        ng = len(uq)
        gm = np.bincount(inv, weights=p, minlength=ng).astype(np.float64)
        for j in range(n):
            if (mask >> j) & 1:
                continue
            ck = inv * 3 + dig[:, j]
            cm = np.bincount(ck, weights=p, minlength=ng * 3).reshape(ng, 3)
            ratio = cm / gm[:, None]
            C = np.sum(ratio * ratio, axis=1)
            Cc = np.clip(C, 1.0 / 7.0, 1.0)
            cost_phi[mask, j] = float(np.dot(gm, L.phi_vec(Cc)))
            cost_R2[mask, j] = float(np.dot(gm, -np.log(Cc)))
            cost_RJ[mask, j] = float(-math.log(float(np.dot(gm, Cc))))
    tcost = time.time() - t0
    full = nmask - 1
    res = {"n": n, "D": int(m), "n_states": int(nmask),
           "cost_seconds": round(tcost, 3)}
    costs = {"phi": cost_phi, "R2": cost_R2, "RJ": cost_RJ}
    for name, cost in costs.items():
        dp = np.full(nmask, np.inf)
        dp[0] = 0.0
        for mask in range(nmask):
            base = dp[mask]
            if not np.isfinite(base):
                continue
            row = cost[mask]
            for j in range(n):
                if (mask >> j) & 1:
                    continue
                nv = mask | (1 << j)
                v = base + row[j]
                if v < dp[nv]:
                    dp[nv] = v
        # count optimal paths (tight edges within tol)
        tol = 1e-11
        cnt = np.zeros(nmask, dtype=object)
        cnt[0] = 1
        for mask in range(nmask):
            if cnt[mask] == 0:
                continue
            for j in range(n):
                if (mask >> j) & 1:
                    continue
                nv = mask | (1 << j)
                if dp[mask] + cost[mask, j] <= dp[nv] + tol:
                    cnt[nv] += cnt[mask]
        # Backward DP from full for exact reconstruction on optimal paths.
        bd = np.full(nmask, np.inf)
        bd[full] = 0.0
        for mask in range(full - 1, -1, -1):
            best = np.inf
            for j in range(n):
                if (mask >> j) & 1:
                    continue
                nv = mask | (1 << j)
                v = cost[mask, j] + bd[nv]
                if v < best:
                    best = v
            bd[mask] = best
        order = []
        mask = 0
        while mask != full:
            for j in range(n):
                if (mask >> j) & 1:
                    continue
                nv = mask | (1 << j)
                if abs(dp[mask] + cost[mask, j] + bd[nv] - dp[full]) <= tol:
                    order.append(j)
                    mask = nv
                    break
            else:
                raise RuntimeError("no tight transition")
        res[name] = {
            "opt_cost": float(dp[full]),
            "n_optimal_orders": int(cnt[full]),
            "lex_smallest_saturated_order": order,
        }
    return res, costs


def main():
    t_all = time.time()
    K = np.array(A.K12, dtype=np.int64)
    n = K.shape[1]
    D, wt = M.mitm_D_fast(K, split=(6, 6))
    chk("baseline_D_153", D.shape == (153, 12), list(D.shape))
    w = np.exp(wt.astype(np.float64) * math.log(L.U1))
    Z = float(w.sum())
    p = w / Z
    tf_id = L.trie_float(D, want_levels=True)
    target = float(tf_id["target"])
    base = {k: float(tf_id[k]) for k in ["R_phi", "R2", "R_J", "R_full"]}
    chk("identity_trie_numeric_target",
        abs(target - float(L.trie_float(D, order=np.arange(n))["target"])) < 1e-15)

    # direct order costs for identity and alt order
    c_id = order_cost(D, p, list(range(n)))
    c_alt = order_cost(D, p, ALT_ORDER)
    chk("identity_direct_Rphi_equals_trie",
        abs(c_id["phi"] - target - base["R_phi"]) < 1e-12,
        {"direct": c_id["phi"] - target, "trie": base["R_phi"]})
    chk("identity_direct_R2_equals_trie",
        abs(c_id["R2"] - target - base["R2"]) < 1e-12)
    chk("identity_direct_RJ_equals_trie",
        abs(c_id["RJ"] - target - base["R_J"]) < 1e-12)
    chk("alt_order_direct_Rphi_ties_identity",
        abs(c_alt["phi"] - c_id["phi"]) < 1e-12,
        {"alt_minus_id": c_alt["phi"] - c_id["phi"]})
    chk("alt_order_direct_R2_ties_identity",
        abs(c_alt["R2"] - c_id["R2"]) < 1e-12)
    chk("alt_order_RJ_gain_0.0008256786524",
        abs((c_alt["RJ"] - c_id["RJ"]) - 0.0008256786524) < 1e-9,
        {"alt_RJ_gain": c_alt["RJ"] - c_id["RJ"]})

    print("computing exact subset DP over all 12! orders ...", flush=True)
    dp, costs = subset_dp(D, p, n)
    chk("dp_n_states_4096", dp["n_states"] == 4096)
    # R_phi: identity is a global optimum
    gap_phi = c_id["phi"] - dp["phi"]["opt_cost"]
    chk("R_phi_identity_is_global_optimum_over_all_12factorial_orders",
        abs(gap_phi) < 1e-11, {"identity_minus_dp_opt": gap_phi,
                               "dp_opt_cost": dp["phi"]["opt_cost"]})
    chk("R_phi_optimal_value_equals_baseline_plus_target",
        abs(dp["phi"]["opt_cost"] - (target + base["R_phi"])) < 1e-11,
        {"dp_opt": dp["phi"]["opt_cost"],
         "target_plus_Rphi": target + base["R_phi"]})
    chk("R_phi_has_multiple_optimal_orders",
        dp["phi"]["n_optimal_orders"] >= 2,
        {"n_optimal_orders": dp["phi"]["n_optimal_orders"]})
    # verify alt order is an optimal R_phi order: compare its cost
    chk("alt_order_is_R_phi_optimal",
        abs(c_alt["phi"] - dp["phi"]["opt_cost"]) < 1e-11,
        {"alt_minus_dp_opt": c_alt["phi"] - dp["phi"]["opt_cost"]})
    # evaluate DP-reconstructed orders with trie_float
    recs = {}
    for name in ["phi", "R2", "RJ"]:
        perm = dp[name]["lex_smallest_saturated_order"]
        tf = L.trie_float(D, order=np.array(perm))
        recs[name] = {
            "order": perm,
            "trie_R_phi": float(tf["R_phi"]),
            "trie_R2": float(tf["R2"]),
            "trie_R_J": float(tf["R_J"]),
            "trie_R_full": float(tf["R_full"]),
        }
    chk("dp_R_phi_reconstructed_order_reproduces_optimum",
        abs(recs["phi"]["trie_R_phi"] - base["R_phi"]) < 1e-11,
        {"trie_R_phi": recs["phi"]["trie_R_phi"]})
    chk("dp_R2_opt_order_strictly_beats_identity_R2",
        recs["R2"]["trie_R2"] < base["R2"] - 1e-6,
        {"dp_R2": recs["R2"]["trie_R2"], "identity_R2": base["R2"]})
    chk("dp_RJ_opt_order_strictly_beats_identity_RJ",
        recs["RJ"]["trie_R_J"] < base["R_J"] - 1e-6,
        {"dp_RJ": recs["RJ"]["trie_R_J"], "identity_RJ": base["R_J"]})
    chk("dp_R2_opt_order_has_worse_R_phi",
        recs["R2"]["trie_R_phi"] > base["R_phi"] + 1e-3,
        {"R_phi_of_R2_opt": recs["R2"]["trie_R_phi"]})

    out = {
        "phase": 86, "member": "c7-e-w3", "script": "04_order_exact_86.py",
        "seconds": round(time.time() - t_all, 2),
        "theory": ("cost depends only on prefix coordinate set S; R_phi/R2/RJ "
                   "are shortest paths on the Boolean lattice (2^12 states)."),
        "baseline_trie": base,
        "target": target,
        "identity_direct_cost": c_id,
        "alt_order": ALT_ORDER,
        "alt_order_direct_cost": c_alt,
        "dp": dp,
        "reconstructed_orders_trie": recs,
        "conclusion": ("Exact subset DP over all 12! = 479,001,600 coordinate "
                       "orders confirms the identity order is a global R_phi "
                       "optimum for n12 D153 (dp optimum equals identity cost "
                       "to <1e-11), with %d optimal R_phi orders including the "
                       "brief alt order [0,1,8,3,4,11,10,9,7,6,5,2] (same R_phi "
                       "and R2, RJ +0.0008256786524). Identity is NOT R2/RJ "
                       "optimal: the R2-optimum order gives R2 %.6f vs %.6f, "
                       "at the cost of R_phi %.6f vs %.6f. Order search cannot "
                       "lower n12 R_phi below the baseline value." %
                       (dp["phi"]["n_optimal_orders"],
                        recs["R2"]["trie_R2"], base["R2"],
                        recs["R2"]["trie_R_phi"], base["R_phi"])),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
    }
    with open(os.path.join(OUT, "04_order_exact.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("R_phi global opt orders=%d lex=%s" %
          (dp["phi"]["n_optimal_orders"],
           dp["phi"]["lex_smallest_saturated_order"]), flush=True)
    print("R2 opt order=%s trie R2=%.12f trie Rphi=%.12f" %
          (dp["R2"]["lex_smallest_saturated_order"], recs["R2"]["trie_R2"],
           recs["R2"]["trie_R_phi"]), flush=True)
    print("RJ opt order=%s trie RJ=%.12f trie Rphi=%.12f" %
          (dp["RJ"]["lex_smallest_saturated_order"], recs["RJ"]["trie_R_J"],
           recs["RJ"]["trie_R_phi"]), flush=True)
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
