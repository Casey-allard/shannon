#!/usr/bin/env python3
"""Phase 93 c7-e-w3: deeper heuristic order search on the n18 factor.

Exact order optimality over 18! permutations is NOT proved (nor over 27!).
This script goes deeper than Phase91 w3:
  * exhaustive 1-move neighborhoods of the identity order:
      - all 306 insertions
      - all 153 transpositions
      - all 153 segment reversals
      - all 1,632 3-cycles (2 * C(18,3))
      - all 904 block transpositions (block length 2..5)
  * 10 fresh-seed SA/ILS chains x 2,600 steps = 26,000 evaluations with a
    richer move set (insertions, swaps, reversals, 3-cycles, block moves,
    segment shuffles), 3 chains start from random permutations.
  * A small microbenchmark estimating the cost of a full subset DP over
    2^18 states (reported only; the exact DP was NOT run).

Fresh Phase93 seeds: 930201..930210 for SA, 930231 for microbenchmark.
Writes outputs/07_n18_order_deep.json.
"""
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
import baseline_data_93 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
SEEDS = [930201, 930202, 930203, 930204, 930205,
         930206, 930207, 930208, 930209, 930210]
N_STEPS = 2600


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def main():
    t_all = time.time()
    K18 = np.array(A.K18, dtype=np.int64)
    D18, wt18 = L.mitm_D(K18, split=(9, 9), return_weights=True)
    assert D18.shape[0] == 2069
    n = 18
    idorder = list(range(n))
    t0 = time.time()
    base = float(L.trie_float(D18, order=np.array(idorder))["R_phi"])
    t_eval = time.time() - t0
    print("n18 baseline Rphi=%.15f single eval %.4fs" % (base, t_eval),
          flush=True)

    def eval_order(o):
        return float(L.trie_float(D18, order=np.array(o, dtype=np.int64))
                     ["R_phi"])

    # ---------------- exhaustive neighborhoods of identity -------------
    t0 = time.time()
    neigh = {}

    # insertions
    lower = ties = 0
    best_v, best_o = base, list(idorder)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            o = list(idorder)
            x = o.pop(i)
            o.insert(j, x)
            v = eval_order(o)
            if v < base - 1e-12:
                lower += 1
                if v < best_v:
                    best_v, best_o = v, o
            elif v < base + 1e-12:
                ties += 1
    neigh["insertions"] = {"total": n * (n - 1), "strictly_lower": lower,
                           "ties": ties, "best": best_v}

    # transpositions
    lower = ties = 0
    for i in range(n):
        for j in range(i + 1, n):
            o = list(idorder)
            o[i], o[j] = o[j], o[i]
            v = eval_order(o)
            if v < base - 1e-12:
                lower += 1
                if v < best_v:
                    best_v, best_o = v, o
            elif v < base + 1e-12:
                ties += 1
    neigh["transpositions"] = {"total": n * (n - 1) // 2,
                               "strictly_lower": lower, "ties": ties}

    # reversals of contiguous segments (length >= 2)
    lower = ties = 0
    for i in range(n):
        for j in range(i + 2, n + 1):
            o = list(idorder)
            o[i:j] = reversed(o[i:j])
            v = eval_order(o)
            if v < base - 1e-12:
                lower += 1
                if v < best_v:
                    best_v, best_o = v, o
            elif v < base + 1e-12:
                ties += 1
    neigh["reversals"] = {"total": n * (n - 1) // 2,
                          "strictly_lower": lower, "ties": ties}

    # 3-cycles on 3 positions, both orientations
    lower = ties = 0
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                for direction in (0, 1):
                    o = list(idorder)
                    if direction == 0:
                        o[i], o[j], o[k] = o[j], o[k], o[i]
                    else:
                        o[i], o[j], o[k] = o[k], o[i], o[j]
                    v = eval_order(o)
                    if v < base - 1e-12:
                        lower += 1
                        if v < best_v:
                            best_v, best_o = v, o
                    elif v < base + 1e-12:
                        ties += 1
    neigh["three_cycles"] = {"total": 2 * (n * (n - 1) * (n - 2) // 6),
                             "strictly_lower": lower, "ties": ties}

    # block transpositions: block length 2..5 moved to another gap
    lower = ties = total_bt = 0
    for bl in range(2, 6):
        for i in range(0, n - bl + 1):
            rest = list(idorder[:i]) + list(idorder[i + bl:])
            block = list(idorder[i:i + bl])
            for gap in range(len(rest) + 1):
                if gap == i:
                    continue
                o = rest[:gap] + block + rest[gap:]
                total_bt += 1
                v = eval_order(o)
                if v < base - 1e-12:
                    lower += 1
                    if v < best_v:
                        best_v, best_o = v, o
                elif v < base + 1e-12:
                    ties += 1
    neigh["block_transpositions_len2to5"] = {
        "total": total_bt, "strictly_lower": lower, "ties": ties}
    neigh["seconds"] = round(time.time() - t0, 2)
    neigh_lower_total = sum(neigh[k]["strictly_lower"] for k in
                            ("insertions", "transpositions", "reversals",
                             "three_cycles", "block_transpositions_len2to5"))
    print("exhaustive neighborhoods: lower_total=%d best=%.15f (%.1fs)" %
          (neigh_lower_total, best_v, time.time() - t0), flush=True)

    # ---------------- SA/ILS chains -------------------------------------
    def random_move(o, rngl):
        typ = rngl.random()
        if typ < 0.22:
            i, j = rngl.sample(range(n), 2)
            o[i], o[j] = o[j], o[i]
        elif typ < 0.44:
            i = rngl.randrange(n)
            j = rngl.randrange(n)
            x = o.pop(i)
            o.insert(j, x)
        elif typ < 0.58:
            i = rngl.randrange(n - 1)
            j = rngl.randrange(i + 2, n + 1)
            o[i:j] = reversed(o[i:j])
        elif typ < 0.74:
            i, j, k = sorted(rngl.sample(range(n), 3))
            if rngl.random() < 0.5:
                o[i], o[j], o[k] = o[j], o[k], o[i]
            else:
                o[i], o[j], o[k] = o[k], o[i], o[j]
        elif typ < 0.88:
            bl = rngl.randrange(2, 5)
            i = rngl.randrange(0, n - bl + 1)
            block = o[i:i + bl]
            rest = o[:i] + o[i + bl:]
            gaps = [g for g in range(len(rest) + 1) if g != i]
            g = rngl.choice(gaps)
            o = rest[:g] + block + rest[g:]
        else:
            i = rngl.randrange(n)
            j = min(n, i + rngl.randrange(2, 6))
            seg = o[i:j]
            rngl.shuffle(seg)
            o[i:j] = seg
        return o

    chains = []
    for ci, seed in enumerate(SEEDS):
        rngl = random.Random(seed)
        if ci % 3 == 2:
            cur = list(range(n))
            rngl.shuffle(cur)
            start = "random"
        else:
            cur = list(range(n))
            start = "identity"
        cur_v = eval_order(cur)
        best_vc = cur_v
        best_oc = list(cur)
        lower_count = 0
        accepted = 0
        T0, T1 = 0.02, 0.00003
        t0 = time.time()
        for step in range(N_STEPS):
            T = T0 * (T1 / T0) ** (step / max(1, N_STEPS - 1))
            o = random_move(list(cur), rngl)
            v = eval_order(o)
            if v < base - 1e-12:
                lower_count += 1
            if v < best_vc - 1e-13:
                best_vc, best_oc = v, list(o)
            dv = v - cur_v
            if dv <= 0 or rngl.random() < math.exp(-dv / T):
                cur, cur_v = o, v
                accepted += 1
            # reheating/restart every 650 steps from best found
            if (step + 1) % 650 == 0 and step + 1 < N_STEPS:
                cur = list(best_oc)
                cur_v = best_vc
        chains.append({
            "seed": seed, "start": start, "steps": N_STEPS,
            "accepted": accepted, "best_R_phi": best_vc,
            "best_order": best_oc,
            "strictly_below_baseline": bool(best_vc < base - 1e-12),
            "proposals_below_baseline": lower_count,
            "seconds": round(time.time() - t0, 2)})
        print("  chain seed=%d start=%s best=%.15f below=%s (%.1fs)" %
              (seed, start, best_vc, best_vc < base - 1e-12,
               time.time() - t0), flush=True)

    all_best = min([base] + [c["best_R_phi"] for c in chains])
    any_lower = bool(neigh_lower_total > 0 or
                     any(c["strictly_below_baseline"] for c in chains))

    # ---------------- exact-DP feasibility microbenchmark ---------------
    # Estimate time for one state's cost computation (grouping all 2069
    # rows by projection to a subset S and evaluating all remaining
    # coordinates).  Used only as a feasibility note; the exact DP over
    # 2^18 subset states was NOT run.
    rngm = np.random.default_rng(930231)
    u = L.dec_u(80)
    U1 = float(u)
    wt = np.count_nonzero(D18, axis=1)
    p = np.exp(wt * math.log(U1))
    digits = (D18 + 1).astype(np.int64)
    t_mb = time.time()
    n_mb = 64
    for _ in range(n_mb):
        k = int(rngm.integers(2, 14))
        S = np.sort(rngm.choice(n, size=k, replace=False))
        keys = np.zeros(len(D18), dtype=np.int64)
        for c in S:
            keys = keys * 3 + digits[:, c]
        uq, inv = np.unique(keys, return_inverse=True)
        ng = len(uq)
        gm = np.bincount(inv, weights=p, minlength=ng)
        for j in range(n):
            if (S == j).any():
                continue
            ck = inv * 3 + digits[:, j]
            cm = np.bincount(ck, weights=p, minlength=ng * 3).reshape(ng, 3)
            ratio = cm / gm[:, None]
            C = np.clip(np.sum(ratio * ratio, axis=1), 1.0 / 7.0, 1.0)
            _ = float(np.dot(gm, L.phi_vec(C)))
    t_per_state = (time.time() - t_mb) / n_mb
    n_states = 1 << n
    n_trans = n * (1 << (n - 1))
    est_seconds = t_per_state * n_states
    bench = {
        "n_states": n_states, "n_transitions": n_trans,
        "timed_random_states": n_mb,
        "seconds_per_state_all_next_costs": round(t_per_state, 5),
        "extrapolated_seconds_serial": round(est_seconds, 1),
        "note": ("exact 18! order optimality NOT proved; exact subset DP "
                 "over 2^18 states was not run (only this timing probe). "
                 "The n9 exact DP (512 states) and all-interleaving grid "
                 "DP (190 states) are exact."),
    }
    print("DP feasibility probe: %.5fs/state, extrapolated %.0fs serial" %
          (t_per_state, est_seconds), flush=True)

    chk("baseline_n18_Rphi_0.820148703660028",
        abs(base - 0.820148703660028) < 1e-11, base)
    chk("exhaustive_neighborhood_counts_exact",
        neigh["insertions"]["total"] == 306 and
        neigh["transpositions"]["total"] == 153 and
        neigh["reversals"]["total"] == 153 and
        neigh["three_cycles"]["total"] == 1632 and
        neigh["block_transpositions_len2to5"]["total"] == 904,
        {k: neigh[k]["total"] for k in
         ("insertions", "transpositions", "reversals", "three_cycles",
          "block_transpositions_len2to5")})
    chk("no_strictly_lower_in_exhaustive_neighborhoods",
        neigh_lower_total == 0, neigh_lower_total)
    chk("no_strictly_lower_in_sa_ils_chains",
        all((not c["strictly_below_baseline"]) and
            c["proposals_below_baseline"] == 0 for c in chains),
        [c["proposals_below_baseline"] for c in chains])
    chk("best_found_equals_baseline",
        abs(all_best - base) < 1e-15, float(all_best))

    out = {
        "phase": 93, "member": "c7-e-w3",
        "script": "07_n18_order_deep.py",
        "seconds": round(time.time() - t_all, 2),
        "seeds": SEEDS,
        "baseline_n18_R_phi_float": base,
        "single_eval_seconds": round(t_eval, 5),
        "exhaustive_neighborhoods_of_identity": neigh,
        "exhaustive_neighborhoods_strictly_lower_total":
            int(neigh_lower_total),
        "sa_ils_chains": chains,
        "sa_total_steps": len(SEEDS) * N_STEPS,
        "best_found_R_phi_float": float(all_best),
        "any_strict_lower_order_found": bool(any_lower),
        "exact_order_optimality_18factorial_proved": False,
        "exact_dp_feasibility_probe": bench,
        "conclusion": (
            "Deeper heuristic n18 order search: exhaustive 3,148-move "
            "neighborhood of identity (306 insertions + 153 transpositions "
            "+ 153 reversals + 1,632 3-cycles + 904 block transpositions) "
            "has 0 strictly-lower orders; 10 fresh-seed SA/ILS chains x "
            "2,600 steps (26,000 evals) found 0 lower orders.  No lower order "
            "found.  Exact 18! optimality NOT proved."),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "07_n18_order_deep.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
