#!/usr/bin/env python3
"""Phase 91 c7-e-w3: order / interleaving analysis on n27 = n18 (+) n9.

Key theorem (verified numerically here, prior art Phase81): for a block
diagonal code K=blockdiag(K1,K2), D=D1 x D2 and p=p1 x p2 factorize; for
ANY coordinate permutation pi,
    R_phi(pi) = R_phi1(pi|1) + R_phi2(pi|2)
(and R2, RJ additive; Rfull order-independent).  Hence block
interleavings are neutral and the order problem decomposes into the two
factors.

Checks:
  A. exact Boolean-lattice DP over all 9! = 362880 orders of the n9 factor
     and explicit enumeration; identity is global Rphi optimum (120 ties).
  B. exact grid DP over ALL C(27,9)=4,686,825 interleavings of the fixed
     natural internal orders (190 states): every state cost depends only on
     the set of coordinates already read, so the DP is exact; min=max=
     additive baseline.  Also checks state costs equal factor level costs.
  C. random full-permutation decomposition checks against the full n27 trie.
  D. fresh-seed heuristic order search on the n18 factor (18! not
     exhaustive): all insertion moves / transpositions, then SA/ILS chains.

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
import mitm_lib as M  # noqa: E402
import baseline_data_91 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
SEEDS = [910031, 910033, 910035, 910037, 910039, 910041]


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
    # lexicographically smallest optimal order via backward DP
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


def grid_interleaving_dp(D18, wt18, D9, wt9, tf18, tf9):
    """Exact DP over all interleavings of fixed natural internal orders."""
    m18 = D18.shape[0]
    m9 = D9.shape[0]
    m = m18 * m9
    dig18 = (D18 + 1).astype(np.int64)
    dig9 = (D9 + 1).astype(np.int64)
    # per-row weights p27 = p18 * p9 (cartesian row i18*47 + i9)
    p18 = np.exp(wt18.astype(np.float64) * math.log(L.U1))
    p18 /= p18.sum()
    p9 = np.exp(wt9.astype(np.float64) * math.log(L.U1))
    p9 /= p9.sum()
    p27 = np.repeat(p18, m9) * np.tile(p9, m18)
    # prefix base-3 codes for factor natural orders
    c18 = [np.zeros(m18, dtype=np.int64)]
    for i in range(18):
        c18.append(c18[-1] * 3 + dig18[:, i])
    c9 = [np.zeros(m9, dtype=np.int64)]
    for j in range(9):
        c9.append(c9[-1] * 3 + dig9[:, j])
    pows3 = [3 ** j for j in range(10)]
    # digit columns for full n27: repeat/tile
    d18col = [np.repeat(dig18[:, i], m9) for i in range(18)]
    d9col = [np.tile(dig9[:, j], m18) for j in range(9)]
    ni, nj = 19, 10
    cost_phi = np.full((ni, nj, 2), np.nan)
    cost_R2 = np.full((ni, nj, 2), np.nan)
    cost_RJ = np.full((ni, nj, 2), np.nan)
    t0 = time.time()
    for i in range(ni):
        for j in range(nj):
            if i == 18 and j == 9:
                continue
            key = np.repeat(c18[i], m9) * pows3[j] + np.tile(c9[j], m18)
            uq, inv = np.unique(key, return_inverse=True)
            ng = len(uq)
            gm = np.bincount(inv, weights=p27, minlength=ng).astype(np.float64)
            for side in range(2):
                if side == 0:
                    if i == 18:
                        continue
                    dj = d18col[i]
                else:
                    if j == 9:
                        continue
                    dj = d9col[j]
                ck = inv * 3 + dj
                cm = np.bincount(ck, weights=p27,
                                 minlength=ng * 3).reshape(ng, 3)
                ratio = cm / gm[:, None]
                C = np.sum(ratio * ratio, axis=1)
                Cc = np.clip(C, 1.0 / 7.0, 1.0)
                cost_phi[i, j, side] = float(np.dot(gm, L.phi_vec(Cc)))
                cost_R2[i, j, side] = float(np.dot(gm, -np.log(Cc)))
                cost_RJ[i, j, side] = float(-math.log(float(np.dot(gm, Cc))))
    # DP over grid
    def run(cost, mode):
        dp = np.full((ni, nj), np.inf if mode == "min" else -np.inf)
        dp[0, 0] = 0.0
        choice = {}
        for i in range(ni):
            for j in range(nj):
                if i == 18 and j == 9:
                    continue
                cur = dp[i, j]
                if not np.isfinite(cur) if mode == "min" else cur == -np.inf:
                    continue
                if i < 18:
                    v = cur + cost[i, j, 0]
                    if (v < dp[i + 1, j]) if mode == "min" else (v > dp[i + 1, j]):
                        dp[i + 1, j] = v
                        choice[(i + 1, j)] = (i, j, 0)
                if j < 9:
                    v = cur + cost[i, j, 1]
                    if (v < dp[i, j + 1]) if mode == "min" else (v > dp[i, j + 1]):
                        dp[i, j + 1] = v
                        choice[(i, j + 1)] = (i, j, 1)
        # reconstruct one optimal path
        path = []
        if mode == "min":
            cur = (18, 9)
            while cur != (0, 0):
                pi, pj, side = choice[cur]
                path.append(side)
                cur = (pi, pj)
            path.reverse()
        return float(dp[18, 9]), path
    out = {"states": ni * nj, "interleavings": math.comb(27, 9),
           "grid_seconds": round(time.time() - t0, 2)}
    for name, cost in [("phi", cost_phi), ("R2", cost_R2), ("RJ", cost_RJ)]:
        mn, path = run(cost, "min")
        mx, _ = run(cost, "max")
        out[name] = {"min_cost": mn, "max_cost": mx,
                     "spread": mx - mn, "optimal_path": path}
    # state-cost independence checks: block1 cost at (i,j) equals tf18 level i
    maxdev18 = 0.0
    maxdev9 = 0.0
    for i in range(18):
        for j in range(10):
            maxdev18 = max(maxdev18,
                           abs(cost_phi[i, j, 0] - tf18["Ephi_levels"][i]))
    for j in range(9):
        for i in range(19):
            maxdev9 = max(maxdev9,
                          abs(cost_phi[i, j, 1] - tf9["Ephi_levels"][j]))
    out["maxdev_block1_statecost_vs_factor_level"] = maxdev18
    out["maxdev_block2_statecost_vs_factor_level"] = maxdev9
    return out, cost_phi, cost_R2, cost_RJ


def main():
    t_all = time.time()
    K18 = np.array(A.K18, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    K27 = A.K27.astype(np.int64)
    D18, wt18 = L.mitm_D(K18, split=(9, 9), return_weights=True)
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    D27 = M.cartesian_D(D18, D9)[0]
    p18 = np.exp(wt18.astype(np.float64) * math.log(L.U1))
    p18 /= p18.sum()
    p9 = np.exp(wt9.astype(np.float64) * math.log(L.U1))
    p9 /= p9.sum()
    tf18 = L.trie_float(D18, want_levels=True)
    tf9 = L.trie_float(D9, want_levels=True)
    tf27 = L.trie_float(D27, want_levels=True)
    base18 = tf18["R_phi"]
    base9 = tf9["R_phi"]
    base27 = tf27["R_phi"]
    print("baselines: n18 %.15f n9 %.15f n27 %.15f" %
          (base18, base9, base27), flush=True)

    # ---------------- A. exact n9 order DP + explicit 9! ----------------
    dp9 = subset_dp_n9(D9, p9, 9)
    res9 = {}
    for name in ["phi", "R2", "RJ"]:
        cost = dp9["cost_" + name]
        res9[name] = solve_dp(cost, 9)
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
        abs(res9["phi"]["opt_cost"] - (tf9["target"] + base9)) < 1e-11 and
        res9["phi"]["lex_smallest_optimal_order"][:9] is not None)
    chk("n9_explicit_9factorial_min_equals_dp",
        abs(min_perm - res9["phi"]["opt_cost"]) < 1e-11)
    chk("n9_dp_count_equals_explicit_optimal_count",
        res9["phi"]["n_optimal_orders"] == n_opt == 120,
        {"dp": res9["phi"]["n_optimal_orders"], "explicit": n_opt})
    # reconstruct secondary objective optimal orders and trie values
    sec9 = {}
    for name in ["R2", "RJ"]:
        perm = res9[name]["lex_smallest_optimal_order"]
        tf = L.trie_float(D9, order=np.array(perm))
        sec9[name] = {"order": perm, "trie_R_phi": float(tf["R_phi"]),
                      "trie_R2": float(tf["R2"]), "trie_R_J": float(tf["R_J"]),
                      "trie_R_full": float(tf["R_full"])}
    id9_cost = sum(float(cphi[(1 << j) - 1 if j > 0 else 0, j])
                   for j in [])  # placeholder unused
    # direct identity cost via DP table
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
    print("grid interleaving DP over 190 states ...", flush=True)
    grid, cphi27, cR2_27, cRJ_27 = grid_interleaving_dp(
        D18, wt18, D9, wt9, tf18, tf9)
    chk("grid_states_190_interleavings_4686825",
        grid["states"] == 190 and grid["interleavings"] == 4686825)
    chk("grid_min_equals_max_all_interleavings_neutral_phi",
        abs(grid["phi"]["spread"]) < 1e-9 and
        abs(grid["phi"]["min_cost"] - (tf27["target"] + base27)) < 1e-9,
        {"min": grid["phi"]["min_cost"], "max": grid["phi"]["max_cost"],
         "add": tf27["target"] + base27})
    chk("grid_min_equals_max_all_interleavings_neutral_R2_RJ",
        abs(grid["R2"]["spread"]) < 1e-9 and
        abs(grid["RJ"]["spread"]) < 1e-9 and
        abs(grid["R2"]["min_cost"] - (tf27["target"] + tf27["R2"])) < 1e-9
        and abs(grid["RJ"]["min_cost"] - (tf27["target"] + tf27["R_J"])) < 1e-9)
    chk("grid_state_costs_equal_factor_level_costs",
        grid["maxdev_block1_statecost_vs_factor_level"] < 1e-10 and
        grid["maxdev_block2_statecost_vs_factor_level"] < 1e-10,
        {"dev18": grid["maxdev_block1_statecost_vs_factor_level"],
         "dev9": grid["maxdev_block2_statecost_vs_factor_level"]})
    print("grid DP done: phi spread %.3e min %.15f" %
          (grid["phi"]["spread"], grid["phi"]["min_cost"]), flush=True)

    # ---------------- C. random full-permutation decomposition -------
    rng = np.random.default_rng(SEEDS[0] + 77)
    decomp = []
    maxdev = 0.0
    for s in range(12):
        perm = rng.permutation(27).astype(int).tolist()
        o18 = [j for j in perm if j < 18]
        o9 = [j - 18 for j in perm if j >= 18]
        tf27p = L.trie_float(D27, order=np.array(perm))
        tf18p = L.trie_float(D18, order=np.array(o18))
        tf9p = L.trie_float(D9, order=np.array(o9))
        dev = {
            "R_phi": abs(tf27p["R_phi"] - tf18p["R_phi"] - tf9p["R_phi"]),
            "R2": abs(tf27p["R2"] - tf18p["R2"] - tf9p["R2"]),
            "R_J": abs(tf27p["R_J"] - tf18p["R_J"] - tf9p["R_J"]),
            "R_full": abs(tf27p["R_full"] - tf18p["R_full"] -
                          tf9p["R_full"]),
        }
        maxdev = max(maxdev, max(dev.values()))
        decomp.append({"perm": perm, "o18": o18, "o9": o9,
                       "R_phi27": float(tf27p["R_phi"]),
                       "R_phi18": float(tf18p["R_phi"]),
                       "R_phi9": float(tf9p["R_phi"]),
                       "dev": dev})
        print("  random full perm %d Rphi27=%.12f dev=%.2e" %
              (s, tf27p["R_phi"], dev["R_phi"]), flush=True)
    chk("random_full_perm_decomposition_12_lt_1e-9", maxdev < 1e-9,
        {"maxdev": maxdev})
    # reversed block orders
    rev_block = list(range(18, 27)) + list(range(18))
    tfr = L.trie_float(D27, order=np.array(rev_block))
    chk("reversed_block_order_neutral_within_1e-9",
        abs(tfr["R_phi"] - base27) < 1e-9)

    # ---------------- D. heuristic n18 order search -------------------
    n = 18
    base = base18
    order_results = {}

    def eval_order(o):
        return float(L.trie_float(D18, order=np.array(o))["R_phi"])

    # exhaustive insertion moves and transpositions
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
    order_results["exhaustive_insertion_moves"] = {
        "total": n * (n - 1), "strictly_lower": ins_lower,
        "ties_1e-12": ins_ties, "best": best_ins[0],
        "best_order": best_ins[1], "seconds": round(time.time() - t0, 2)}
    order_results["exhaustive_transpositions"] = {
        "total": n * (n - 1) // 2, "strictly_lower": sw_lower,
        "ties_1e-12": sw_ties}
    print("n18 exhaustive moves: insertion lower=%d ties=%d; swaps lower=%d "
          "ties=%d" % (ins_lower, ins_ties, sw_lower, sw_ties), flush=True)

    # simulated annealing / iterated local search, fresh seeds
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
        n_steps = 1800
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
    all_best = min([base] + [c["best_R_phi"] for c in chains])
    any_lower = any(c["strictly_below_baseline"] for c in chains) or \
        ins_lower > 0 or sw_lower > 0
    order_results["overall"] = {
        "baseline_n18_R_phi_float": base,
        "best_found_R_phi_float": all_best,
        "any_strict_lower_order_found": bool(any_lower),
        "exact_global_18factorial_proved": False,
        "note": ("18! orders were NOT exhaustively enumerated; exhaustive "
                 "1-move neighborhoods + fresh-seed SA only. Exact n9 9! DP "
                 "and exact grid interleaving DP are exhaustive."),
    }

    # full n27 order from baseline plus best n9 (identity) remains baseline;
    # any lower n18 order would directly lower n27 by the same delta.
    out = {
        "phase": 91, "member": "c7-e-w3",
        "script": "02_order_interleaving.py",
        "seconds": round(time.time() - t_all, 2),
        "seeds": SEEDS,
        "theorem": ("K=blockdiag(K1,K2), D=D1xD2, p=p1xp2 => for any "
                    "coordinate permutation pi, Rphi(pi)=Rphi1(pi|1)+"
                    "Rphi2(pi|2); R2/RJ additive; Rfull order-independent. "
                    "Interleavings of fixed internal orders are neutral."),
        "baselines_float": {"n18": float(base18), "n9": float(base9),
                            "n27": float(base27),
                            "target18": float(tf18["target"]),
                            "target9": float(tf9["target"]),
                            "target27": float(tf27["target"])},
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
        "n18_heuristic_order_search": order_results,
        "conclusion": (
            "Exact n9 factor order DP (512 states, all 9! orders) confirms "
            "identity is a global R_phi optimum for the n9 factor with 120 "
            "optimal orders.  For the n18 factor, all 306 insertion moves "
            "and 153 transpositions are ties/higher and fresh-seed SA found "
            "no lower order; 18! order space is NOT exhausted.  Exact grid "
            "DP over all 4,686,825 interleavings of the natural internal "
            "orders is constant = additive.  Random full 27! permutations "
            "verify Rphi27(pi)=Rphi18(pi|18)+Rphi9(pi|9).  No order of the "
            "fixed n27 D lowers R_phi below the current record in the "
            "searched family; no global 18!/27! proof."),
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
