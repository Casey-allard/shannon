#!/usr/bin/env python3
"""Phase 88 c7-e-w3: exact subset DP over ALL 9! = 362,880 coordinate orders
for the CURRENT n9 new record D41 (exact global order optimum for R_phi,
and R2 / R_J / Rfull order optima for comparison).

Order theory: for fixed signed kernel D with probability law p, the expected
level contribution of reading coordinate j immediately after the coordinate
set S depends only on the SET S:
  cost_phi(S,j) = sum_blocks mass(block) * phi( sum_c (mass(block_c)/mass(block))^2 )
  cost_R2(S,j)  = sum_blocks mass(block) * (-ln( sum_c q_c^2 ))
  cost_RJ(S,j)  = -ln( sum_blocks mass(block) * sum_c q_c^2 )
Hence R_phi(order) = sum_i cost_phi(S_i, j_i) - target; min over all n! orders
is a shortest path on the Boolean lattice (2^9=512 states, 9*2^8=2304
transitions).  We ALSO enumerate all 9! permutations explicitly through the
precomputed cost table as an independent check of the DP optimum/ties.

Writes outputs/03_order_exact.json.  All checks must pass.
"""
import itertools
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
import baseline_data_9 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def order_cost(D, p, order):
    """Independent direct grouping along an order."""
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
    cost_phi = np.full((nmask, n), np.nan)
    cost_R2 = np.full((nmask, n), np.nan)
    cost_RJ = np.full((nmask, n), np.nan)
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
           "n_transitions": int(n * (1 << (n - 1))),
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
    K = np.array(A.K9, dtype=np.int64)
    n = K.shape[1]
    D, wt = M.mitm_D_fast(K, split=(4, 5))
    chk("baseline_D_41", D.shape == (41, 9), list(D.shape))
    w = np.exp(wt.astype(np.float64) * math.log(L.U1))
    Z = float(w.sum())
    p = w / Z
    tf_id = L.trie_float(D, want_levels=True)
    target = float(tf_id["target"])
    base = {k: float(tf_id[k]) for k in ["R_phi", "R2", "R_J", "R_full"]}
    c_id = order_cost(D, p, list(range(n)))
    chk("identity_direct_Rphi_equals_trie",
        abs(c_id["phi"] - target - base["R_phi"]) < 1e-12,
        {"direct": c_id["phi"] - target, "trie": base["R_phi"]})
    chk("identity_direct_R2_equals_trie",
        abs(c_id["R2"] - target - base["R2"]) < 1e-12)
    chk("identity_direct_RJ_equals_trie",
        abs(c_id["RJ"] - target - base["R_J"]) < 1e-12)

    print("computing exact subset DP over all 9! orders ...", flush=True)
    dp, costs = subset_dp(D, p, n)
    chk("dp_n_states_512", dp["n_states"] == 512)
    chk("dp_n_transitions_2304", dp["n_transitions"] == 2304)
    gap_phi = c_id["phi"] - dp["phi"]["opt_cost"]
    chk("R_phi_identity_is_global_optimum_over_all_9factorial_orders",
        abs(gap_phi) < 1e-11,
        {"identity_minus_dp_opt": gap_phi,
         "dp_opt_cost": dp["phi"]["opt_cost"]})
    chk("R_phi_optimal_value_equals_baseline_plus_target",
        abs(dp["phi"]["opt_cost"] - (target + base["R_phi"])) < 1e-11,
        {"dp_opt": dp["phi"]["opt_cost"],
         "target_plus_Rphi": target + base["R_phi"]})
    # explicit enumeration of all 9! permutations through the same cost table
    t0 = time.time()
    full = (1 << n) - 1
    cphi = costs["phi"]
    min_perm = math.inf
    n_opt = 0
    # precompute mask chain per permutation
    for perm in itertools.permutations(range(n)):
        mask = 0
        s = 0.0
        for j in perm:
            s += float(cphi[mask, j])
            mask |= 1 << j
        if s < min_perm:
            min_perm = s
        if s <= dp["phi"]["opt_cost"] + 1e-11:
            n_opt += 1
    t_enum = time.time() - t0
    chk("explicit_all_9factorial_enumeration_min_equals_dp",
        abs(min_perm - dp["phi"]["opt_cost"]) < 1e-11,
        {"min_perm": min_perm, "dp_opt": dp["phi"]["opt_cost"],
         "enum_seconds": round(t_enum, 2)})
    chk("explicit_all_9factorial_optimal_count_equals_dp_count",
        n_opt == dp["phi"]["n_optimal_orders"],
        {"explicit": int(n_opt),
         "dp": int(dp["phi"]["n_optimal_orders"])})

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
    # Also check identity is (one of) the lex-smallest optimal order?
    identity_optimal = abs(c_id["phi"] - dp["phi"]["opt_cost"]) < 1e-11
    chk("identity_order_R_phi_optimal", identity_optimal)

    # full ranges over all 9! orders for Rphi: min already; find max via DP
    # (max is also a shortest/longest path on the Boolean lattice)
    dpmax = np.full(1 << n, -np.inf)
    dpmax[0] = 0.0
    for mask in range(1 << n):
        basev = dpmax[mask]
        if not np.isfinite(basev):
            continue
        for j in range(n):
            if (mask >> j) & 1:
                continue
            nv = mask | (1 << j)
            v = basev + float(cphi[mask, j])
            if v > dpmax[nv]:
                dpmax[nv] = v
    out = {
        "phase": 88, "member": "c7-e-w3", "script": "03_order_exact_9.py",
        "seconds": round(time.time() - t_all, 2),
        "theory": ("cost depends only on prefix coordinate set S; R_phi/R2/RJ "
                   "are shortest paths on the Boolean lattice (2^9=512 states, "
                   "2304 transitions)."),
        "baseline_trie": base,
        "target": target,
        "identity_direct_cost": c_id,
        "dp": dp,
        "explicit_9factorial": {
            "n_permutations": 362880,
            "min_cost": float(min_perm),
            "n_optimal_orders": int(n_opt),
            "enum_seconds": round(t_enum, 2),
            "max_cost_over_all_orders": float(dpmax[(1 << n) - 1]),
            "max_R_phi_minus_target": float(dpmax[(1 << n) - 1] - target),
        },
        "reconstructed_orders_trie": recs,
        "conclusion": (
            "Exact subset DP over the Boolean lattice and explicit evaluation "
            "of all 9! = 362,880 coordinate orders both prove whether the "
            "identity order is a global R_phi optimum for the current n9 new "
            "record D41 (dp optimum equals identity cost to <1e-11; %d "
            "optimal orders). No coordinate order (hence no column permutation "
            "of K) has R_phi below the record natural-order value."
            % dp["phi"]["n_optimal_orders"]),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
    }
    with open(os.path.join(OUT, "03_order_exact.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("R_phi global opt orders=%d/%d explicit; lex=%s" %
          (dp["phi"]["n_optimal_orders"], int(n_opt),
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
