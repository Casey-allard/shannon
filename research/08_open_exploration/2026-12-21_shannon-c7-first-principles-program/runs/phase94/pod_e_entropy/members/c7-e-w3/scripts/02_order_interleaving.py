#!/usr/bin/env python3
"""Phase 94 c7-e-w3: order / interleaving neutral analysis on
n30 = n21 D7721 (+) n9 K_ORDER D47.

Key theorem (prior art Phase81; re-verified numerically here): for a block
diagonal code K = blockdiag(K1,K2), D = D1 x D2 and p = p1 x p2 factorize;
for ANY coordinate permutation pi,
    R_phi(pi) = R_phi1(pi|1) + R_phi2(pi|2)
(and R2, R_J, R_full are additive; R_full is order-independent because it
depends only on C_full = sum p_i^2).  Hence block interleavings are neutral
and the order problem decomposes into the two factors.

Checks:
  A. exact Boolean-lattice DP over all 9! = 362880 orders of the n9 factor
     and explicit enumeration; identity is global Rphi optimum (120 ties).
  B. exact grid DP over ALL C(30,9) = 14,307,150 interleavings of the fixed
     natural internal orders (220 states): every state cost depends only on
     the set of coordinates already read, so the DP is exact; min=max=
     additive baseline.  State costs equal factor level costs.
  C. 12 random full 30! permutation decomposition checks against full trie.
  D. fresh-seed heuristic order search on the n21 factor (21! not
     exhaustively enumerated here; Phase92 exact 2^21 DP is prior art):
     exhaustive insertion/transposition/reversal moves + SA/ILS chains.

Writes outputs/02_order_interleaving.json.  All consistency checks pass.
"""
import itertools
import json
import math
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import baseline_data_94 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
SEEDS = [940031, 940033]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def subset_dp_n9(D, p, n=9):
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
    return {"cost_phi": cost_phi, "cost_R2": cost_R2,
            "cost_RJ": cost_RJ, "seconds": time.time() - t0,
            "n_states": nmask, "n_transitions": n * (1 << (n - 1))}


def solve_dp(cost, n):
    nmask = 1 << n
    full = nmask - 1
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
    return {"opt_cost": float(dp[full]), "n_optimal_orders": int(cnt[full]),
            "lex_smallest_optimal_order": order}


def grid_interleaving_dp(D21, wt21, D9, wt9, tf21, tf9, n1=21, n2=9):
    """Exact DP over all interleavings of fixed natural internal orders."""
    m21 = D21.shape[0]
    m9 = D9.shape[0]
    dig21 = (D21 + 1).astype(np.int64)
    dig9 = (D9 + 1).astype(np.int64)
    p21 = np.exp(wt21.astype(np.float64) * math.log(L.U1))
    p21 /= p21.sum()
    p9 = np.exp(wt9.astype(np.float64) * math.log(L.U1))
    p9 /= p9.sum()
    p30 = np.repeat(p21, m9) * np.tile(p9, m21)
    c21 = [np.zeros(m21, dtype=np.int64)]
    for i in range(n1):
        c21.append(c21[-1] * 3 + dig21[:, i])
    c9 = [np.zeros(m9, dtype=np.int64)]
    for j in range(n2):
        c9.append(c9[-1] * 3 + dig9[:, j])
    pows3 = [3 ** j for j in range(n2 + 1)]
    d21col = [np.repeat(dig21[:, i], m9) for i in range(n1)]
    d9col = [np.tile(dig9[:, j], m21) for j in range(n2)]
    ni, nj = n1 + 1, n2 + 1
    cost_phi = np.full((ni, nj, 2), np.nan)
    cost_R2 = np.full((ni, nj, 2), np.nan)
    cost_RJ = np.full((ni, nj, 2), np.nan)
    t0 = time.time()
    for i in range(ni):
        for j in range(nj):
            if i == n1 and j == n2:
                continue
            key = np.repeat(c21[i], m9) * pows3[j] + np.tile(c9[j], m21)
            uq, inv = np.unique(key, return_inverse=True)
            ng = len(uq)
            gm = np.bincount(inv, weights=p30, minlength=ng).astype(np.float64)
            for side in range(2):
                if side == 0:
                    if i == n1:
                        continue
                    dj = d21col[i]
                else:
                    if j == n2:
                        continue
                    dj = d9col[j]
                ck = inv * 3 + dj
                cm = np.bincount(ck, weights=p30,
                                 minlength=ng * 3).reshape(ng, 3)
                ratio = cm / gm[:, None]
                C = np.sum(ratio * ratio, axis=1)
                Cc = np.clip(C, 1.0 / 7.0, 1.0)
                cost_phi[i, j, side] = float(np.dot(gm, L.phi_vec(Cc)))
                cost_R2[i, j, side] = float(np.dot(gm, -np.log(Cc)))
                cost_RJ[i, j, side] = float(-math.log(float(np.dot(gm, Cc))))
    def run(cost, mode):
        dp = np.full((ni, nj), np.inf if mode == "min" else -np.inf)
        dp[0, 0] = 0.0
        choice = {}
        for i in range(ni):
            for j in range(nj):
                if i == n1 and j == n2:
                    continue
                cur = dp[i, j]
                if not np.isfinite(cur) if mode == "min" else cur == -np.inf:
                    continue
                if i < n1:
                    v = cur + cost[i, j, 0]
                    if (v < dp[i + 1, j]) if mode == "min" else (v > dp[i + 1, j]):
                        dp[i + 1, j] = v
                        choice[(i + 1, j)] = (i, j, 0)
                if j < n2:
                    v = cur + cost[i, j, 1]
                    if (v < dp[i, j + 1]) if mode == "min" else (v > dp[i, j + 1]):
                        dp[i, j + 1] = v
                        choice[(i, j + 1)] = (i, j, 1)
        path = []
        if mode == "min":
            cur = (n1, n2)
            while cur != (0, 0):
                pi, pj, side = choice[cur]
                path.append(side)
                cur = (pi, pj)
            path.reverse()
        return float(dp[n1, n2]), path
    out = {"states": ni * nj, "interleavings": math.comb(n1 + n2, n2),
           "grid_seconds": round(time.time() - t0, 2),
           "n1": n1, "n2": n2}
    for name, cost in [("phi", cost_phi), ("R2", cost_R2), ("RJ", cost_RJ)]:
        mn, path = run(cost, "min")
        mx, _ = run(cost, "max")
        out[name] = {"min_cost": mn, "max_cost": mx,
                     "spread": mx - mn, "optimal_path": path}
    maxdev1 = 0.0
    maxdev2 = 0.0
    for i in range(n1):
        for j in range(nj):
            maxdev1 = max(maxdev1,
                          abs(cost_phi[i, j, 0] - tf21["Ephi_levels"][i]))
    for j in range(n2):
        for i in range(ni):
            maxdev2 = max(maxdev2,
                          abs(cost_phi[i, j, 1] - tf9["Ephi_levels"][j]))
    out["maxdev_block1_statecost_vs_factor_level"] = maxdev1
    out["maxdev_block2_statecost_vs_factor_level"] = maxdev2
    return out, cost_phi


def main():
    t_all = time.time()
    K21 = np.array(A.K21, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    K30 = A.K30.astype(np.int64)
    D21, wt21 = L.mitm_D(K21, split=(10, 11), return_weights=True)
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    D30 = L.cartesian_D(D21, D9)
    wt30 = np.count_nonzero(D30, axis=1).astype(np.int16)
    p9 = np.exp(wt9.astype(np.float64) * math.log(L.U1))
    p9 /= p9.sum()
    tf21 = L.trie_float(D21, want_levels=True)
    tf9 = L.trie_float(D9, want_levels=True)
    tf30 = L.trie_float(D30, want_levels=True)
    base21 = tf21["R_phi"]
    base9 = tf9["R_phi"]
    base30 = tf30["R_phi"]
    print("baselines: n21 %.15f n9 %.15f n30 %.15f" %
          (base21, base9, base30), flush=True)

    # ---------------- A. exact n9 order DP + explicit 9! ----------------
    dp9 = subset_dp_n9(D9, p9, 9)
    res9 = {}
    for name in ["phi", "R2", "RJ"]:
        res9[name] = solve_dp(dp9["cost_" + name], 9)
    t0 = time.time()
    cphi = dp9["cost_phi"]
    min_perm = math.inf
    n_opt = 0
    opt_orders = []
    for perm in itertools.permutations(range(9)):
        mask = 0
        s = 0.0
        for j in perm:
            s += float(cphi[mask, j])
            mask |= 1 << j
        if s < min_perm:
            min_perm = s
        if s <= res9["phi"]["opt_cost"] + 1e-11:
            n_opt += 1
            if len(opt_orders) < 20:
                opt_orders.append(list(perm))
    t_enum = time.time() - t0
    chk("n9_dp_states_512_transitions_2304",
        dp9["n_states"] == 512 and dp9["n_transitions"] == 2304)
    chk("n9_identity_is_global_Rphi_optimum",
        abs(res9["phi"]["opt_cost"] - (tf9["target"] + base9)) < 1e-11)
    chk("n9_explicit_9factorial_min_equals_dp",
        abs(min_perm - res9["phi"]["opt_cost"]) < 1e-11)
    chk("n9_dp_count_equals_explicit_optimal_count",
        res9["phi"]["n_optimal_orders"] == n_opt == 120,
        {"dp": res9["phi"]["n_optimal_orders"], "explicit": n_opt})
    sec9 = {}
    for name in ["R2", "RJ"]:
        perm = res9[name]["lex_smallest_optimal_order"]
        tf = L.trie_float(D9, order=np.array(perm))
        sec9[name] = {"order": perm, "trie_R_phi": float(tf["R_phi"]),
                      "trie_R2": float(tf["R2"]), "trie_R_J": float(tf["R_J"]),
                      "trie_R_full": float(tf["R_full"])}
    mask = 0
    id_cost = 0.0
    for j in range(9):
        id_cost += float(cphi[mask, j])
        mask |= 1 << j
    chk("n9_identity_direct_cost_equals_opt",
        abs(id_cost - res9["phi"]["opt_cost"]) < 1e-11)
    print("n9 exact DP: opt=%.15f orders=%d explicit=%d enum=%.1fs" %
          (res9["phi"]["opt_cost"], res9["phi"]["n_optimal_orders"],
           n_opt, t_enum), flush=True)

    # ---------------- B. exact interleaving grid DP --------------------
    print("grid interleaving DP over 220 states ...", flush=True)
    grid, cphi30 = grid_interleaving_dp(D21, wt21, D9, wt9, tf21, tf9)
    chk("grid_states_220_interleavings_14307150",
        grid["states"] == 220 and grid["interleavings"] == 14307150,
        {"states": grid["states"], "interleavings": grid["interleavings"]})
    chk("grid_min_equals_max_all_interleavings_neutral_phi",
        abs(grid["phi"]["spread"]) < 1e-9 and
        abs(grid["phi"]["min_cost"] - (tf30["target"] + base30)) < 1e-9,
        {"min": grid["phi"]["min_cost"], "max": grid["phi"]["max_cost"],
         "add": tf30["target"] + base30})
    chk("grid_min_equals_max_all_interleavings_neutral_R2_RJ",
        abs(grid["R2"]["spread"]) < 1e-9 and
        abs(grid["RJ"]["spread"]) < 1e-9 and
        abs(grid["R2"]["min_cost"] - (tf30["target"] + tf30["R2"])) < 1e-9
        and abs(grid["RJ"]["min_cost"] - (tf30["target"] + tf30["R_J"])) < 1e-9)
    chk("grid_state_costs_equal_factor_level_costs",
        grid["maxdev_block1_statecost_vs_factor_level"] < 1e-9 and
        grid["maxdev_block2_statecost_vs_factor_level"] < 1e-9,
        {"dev21": grid["maxdev_block1_statecost_vs_factor_level"],
         "dev9": grid["maxdev_block2_statecost_vs_factor_level"]})
    print("grid DP done: phi spread %.3e min %.15f (%.1fs)" %
          (grid["phi"]["spread"], grid["phi"]["min_cost"],
           grid["grid_seconds"]), flush=True)

    # ---------------- C. random full-permutation decomposition -------
    rng = np.random.default_rng(SEEDS[0] + 77)
    decomp = []
    maxdev = 0.0
    for s in range(12):
        perm = rng.permutation(30).astype(int).tolist()
        o21 = [j for j in perm if j < 21]
        o9 = [j - 21 for j in perm if j >= 21]
        tf30p = L.trie_float(D30, order=np.array(perm))
        tf21p = L.trie_float(D21, order=np.array(o21))
        tf9p = L.trie_float(D9, order=np.array(o9))
        dev = {
            "R_phi": abs(tf30p["R_phi"] - tf21p["R_phi"] - tf9p["R_phi"]),
            "R2": abs(tf30p["R2"] - tf21p["R2"] - tf9p["R2"]),
            "R_J": abs(tf30p["R_J"] - tf21p["R_J"] - tf9p["R_J"]),
            "R_full": abs(tf30p["R_full"] - tf21p["R_full"] - tf9p["R_full"]),
        }
        maxdev = max(maxdev, max(dev.values()))
        decomp.append({"perm": perm, "o21": o21, "o9": o9,
                       "R_phi30": float(tf30p["R_phi"]),
                       "R_phi21": float(tf21p["R_phi"]),
                       "R_phi9": float(tf9p["R_phi"]),
                       "dev": dev})
        print("  random full perm %d Rphi30=%.12f dev=%.2e" %
              (s, tf30p["R_phi"], dev["R_phi"]), flush=True)
    chk("random_full_perm_decomposition_12_lt_1e-9", maxdev < 1e-9,
        {"maxdev": maxdev})
    rev_block = list(range(21, 30)) + list(range(21))
    tfr = L.trie_float(D30, order=np.array(rev_block))
    chk("reversed_block_order_neutral_within_1e-9",
        abs(tfr["R_phi"] - base30) < 1e-9)

    # ---------------- D. heuristic n21 order search -------------------
    n = 21
    base = base21
    order_results = {}
    n_eval = 0

    def eval_order(o):
        nonlocal n_eval
        n_eval += 1
        return float(L.trie_float(D21, order=np.array(o))["R_phi"])

    t0 = time.time()
    ins_lower = 0
    ins_ties = 0
    best_ins = (base, list(range(n)))
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            o = list(range(n))
            x = o.pop(i)
            o.insert(j, x)
            v = eval_order(o)
            if v < base - 1e-12:
                ins_lower += 1
                if v < best_ins[0]:
                    best_ins = (v, o)
            elif v < base + 1e-12:
                ins_ties += 1
    sw_lower = 0
    sw_ties = 0
    for i in range(n):
        for j in range(i + 1, n):
            o = list(range(n))
            o[i], o[j] = o[j], o[i]
            v = eval_order(o)
            if v < base - 1e-12:
                sw_lower += 1
            elif v < base + 1e-12:
                sw_ties += 1
    rv_lower = 0
    rv_ties = 0
    for i in range(n):
        for j in range(i + 2, n + 1):
            o = list(range(n))
            o[i:j] = reversed(o[i:j])
            v = eval_order(o)
            if v < base - 1e-12:
                rv_lower += 1
            elif v < base + 1e-12:
                rv_ties += 1
    order_results["exhaustive_insertion_moves"] = {
        "total": n * (n - 1), "strictly_lower": ins_lower,
        "ties_1e-12": ins_ties, "best": best_ins[0],
        "best_order": best_ins[1]}
    order_results["exhaustive_transpositions"] = {
        "total": n * (n - 1) // 2, "strictly_lower": sw_lower,
        "ties_1e-12": sw_ties}
    order_results["exhaustive_segment_reversals_len_ge_2"] = {
        "total": n * (n - 1) // 2, "strictly_lower": rv_lower,
        "ties_1e-12": rv_ties}
    order_results["exhaustive_moves_seconds"] = round(time.time() - t0, 2)
    print("n21 exhaustive moves: insertion lower=%d ties=%d; swaps lower=%d "
          "ties=%d; reversals lower=%d ties=%d (%.1fs)" %
          (ins_lower, ins_ties, sw_lower, sw_ties, rv_lower, rv_ties,
           time.time() - t0), flush=True)

    chains = []
    for ci, seed in enumerate(SEEDS):
        rngl = random.Random(seed)
        if ci % 2 == 0:
            cur = list(range(n))
        else:
            cur = list(range(n))
            rngl.shuffle(cur)
        cur_v = eval_order(cur)
        best_v = cur_v
        best_o = list(cur)
        n_steps = 600
        T0, T1 = 0.015, 0.00005
        n_lower_base = 0
        n_below_best_seen = 0
        t0 = time.time()
        for step in range(n_steps):
            T = T0 * (T1 / T0) ** (step / max(1, n_steps - 1))
            typ = rngl.random()
            o = list(cur)
            if typ < 0.35:
                i, j = rngl.sample(range(n), 2)
                o[i], o[j] = o[j], o[i]
            elif typ < 0.60:
                i = rngl.randrange(n)
                j = rngl.randrange(n)
                x = o.pop(i)
                o.insert(j, x)
            elif typ < 0.80:
                i = rngl.randrange(1, n)
                o[i - 1], o[i] = o[i], o[i - 1]
            elif typ < 0.90:
                i = rngl.randrange(n)
                j = rngl.randrange(i + 1, n + 1)
                o[i:j] = reversed(o[i:j])
            else:
                i = rngl.randrange(n)
                j = min(n, i + rngl.randrange(2, 6))
                seg = o[i:j]
                rngl.shuffle(seg)
                o[i:j] = seg
            v = eval_order(o)
            if v < base - 1e-12:
                n_lower_base += 1
            if v < best_v - 1e-13:
                best_v = v
                best_o = list(o)
                n_below_best_seen += 1
            dv = v - cur_v
            if dv <= 0 or rngl.random() < math.exp(-dv / T):
                cur = o
                cur_v = v
        chains.append({
            "seed": seed, "start_identity": (ci % 2 == 0),
            "steps": n_steps, "best_R_phi": best_v, "best_order": best_o,
            "strictly_below_baseline": bool(best_v < base - 1e-12),
            "proposals_below_baseline": n_lower_base,
            "seconds": round(time.time() - t0, 2)})
        print("  SA chain seed=%d best=%.15f below_base=%s (%.1fs)" %
              (seed, best_v, best_v < base - 1e-12, time.time() - t0),
              flush=True)
    order_results["sa_chains"] = chains
    order_results["n_trie_evaluations"] = n_eval
    all_best = min([base] + [c["best_R_phi"] for c in chains])
    any_lower = (any(c["strictly_below_baseline"] for c in chains) or
                 ins_lower > 0 or sw_lower > 0 or rv_lower > 0)
    order_results["overall"] = {
        "baseline_n21_R_phi_float": base,
        "best_found_R_phi_float": all_best,
        "any_strict_lower_order_found": bool(any_lower),
        "exact_global_21factorial_proved_here": False,
        "prior_exact_2pow21_DP": (
            "Phase92 pod E w2 full 2^21 Boolean-lattice DP: identity is "
            "global R_phi optimum (up to ties), 311,351,040 optimal "
            "permutations; Phase92 w5 independently audited in Decimal100. "
            "Not re-run in Phase94 w3; only cited as prior art."),
        "note": ("21! orders were NOT exhaustively enumerated here; "
                 "exhaustive 1-move neighborhoods + fresh-seed SA only. "
                 "Exact n9 9! DP and exact 30-coordinate interleaving grid "
                 "DP are exhaustive."),
    }

    out = {
        "phase": 94, "member": "c7-e-w3",
        "script": "02_order_interleaving.py",
        "seconds": round(time.time() - t_all, 2),
        "seeds": SEEDS,
        "theorem": ("K=blockdiag(K1,K2), D=D1xD2, p=p1xp2 => for any "
                    "coordinate permutation pi, Rphi(pi)=Rphi1(pi|1)+"
                    "Rphi2(pi|2); R2/RJ/Rfull additive; Rfull order-"
                    "independent.  Interleavings of fixed internal orders "
                    "are neutral."),
        "baselines_float": {"n21": float(base21), "n9": float(base9),
                            "n30": float(base30),
                            "target21": float(tf21["target"]),
                            "target9": float(tf9["target"]),
                            "target30": float(tf30["target"])},
        "n9_exact_order_dp": {
            "dp_seconds": round(dp9["seconds"], 2),
            "phi": res9["phi"], "R2": res9["R2"], "RJ": res9["RJ"],
            "explicit_9factorial": {
                "n_permutations": 362880, "min_cost": float(min_perm),
                "n_optimal_orders": int(n_opt),
                "first_optimal_orders": opt_orders,
                "seconds": round(t_enum, 2)},
            "secondary_optimal_orders_trie": sec9,
        },
        "interleaving_grid_dp": grid,
        "random_full_perm_decomposition": decomp,
        "random_full_perm_maxdev": maxdev,
        "n21_heuristic_order_search": order_results,
        "conclusion": (
            "Exact n9 factor order DP (512 states, all 9! orders) confirms "
            "identity is a global R_phi optimum for the n9 factor with 120 "
            "optimal orders.  Exact grid DP over all C(30,9)=14,307,150 "
            "interleavings of the natural internal orders is constant = "
            "additive (all neutral).  Random full 30! permutations verify "
            "Rphi30(pi)=Rphi21(pi|21)+Rphi9(pi|9).  n21 local exhaustive "
            "moves + fresh-seed SA find no lower order; Phase92 exact 2^21 "
            "DP (prior) already shows identity global optimum.  No order "
            "of the fixed n30 D lowers R_phi below the current record in "
            "the total order space (theorem + n9 exact + n21 Phase92 "
            "exact DP); this w3 run re-verifies the theorem, all "
            "interleavings, and n9 exactly, and n21 heuristically."),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "02_order_interleaving.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
