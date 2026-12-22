#!/usr/bin/env python3
"""Phase 71 c7-e-w3: neighborhood / order / theory guidance around n18 D2069.

All computations use own_lib.py (from-scratch GF(7)/MITM/trie/phi).
Sections:
  A. exact symmetries & invariants
     - row operations GL(6,7): rowspace, D set, all metrics invariant
     - column sign flips (x -> -x, only +-1 scaling): D relabelled, trie spectra
       and all metrics exactly invariant; hitting set {3,4} = {+-3} invariant
     - column scalings by 2,3,4,5: all 72/baseline break hitting
  B. coordinate-order landscape (order = natural chain; column permutation of K
     gives a valid rank6 hitting code)
     natural, reversed, 18 cyclic rotations, 17 adjacent swaps, 200 seeded random
     permutations, greedy-forward order; count any order beating natural
  C. hitting fragility & exact single-entry RREF-edit neighborhood (648 edits)
     every (i,j,new value): rank6? hitting? D/metrics for hitting survivors;
     best neighbour and whether baseline is 1-edit local optimum; D-vs-Rphi relation
Writes outputs/02_guidance.json.  No record is claimed by w3.
"""
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import factors as F  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def main():
    t_all = time.time()
    K = F.K18_D2069
    D, wt = L.mitm_D(K, return_weights=True)
    tfn = L.trie_float(D)
    base = {k: float(tfn[k]) for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z"]}
    out = {"phase": 71, "member": "c7-e-w3", "script": "02_guidance.py",
           "baseline_float": base, "baseline_D": int(D.shape[0])}
    out["baseline_trie_levels"] = {
        "nodes_by_level": [int(x) for x in tfn["nodes"]],
        "EC": [float(x) for x in tfn["EC"]],
        "EL_levels": [float(x) for x in tfn["EL_levels"]],
        "Ephi_levels": [float(x) for x in tfn["Ephi_levels"]],
        "EH_levels": [float(x) for x in tfn["EH_levels"]],
        "sum_Ephi": float(sum(tfn["Ephi_levels"])),
        "sum_EL": float(sum(tfn["EL_levels"])),
        "target": base["target"],
        "note": ("After the first 9 natural-order coordinates the 2069 D rows are already "
                 "pairwise distinct (2069 trie nodes at level 8), so all conditional "
                 "distributions for levels 9..17 are deterministic: Ephi=EL=EH=0 there. "
                 "R_phi and R2 are sums over levels 0..8 only; the last 9 coordinates add "
                 "exactly 0 to the entropy sums (target is still full weight mean)."),
    }
    print("baseline R_phi", base["R_phi"], "D", D.shape[0], flush=True)

    # ---------------- A. symmetries and scalings ----------------------------
    theory = {}
    # row operations
    rng = np.random.default_rng(20261222)
    row_res = []
    for trial in range(3):
        M = np.eye(6, dtype=np.int64)
        for _ in range(30):
            i, j = rng.choice(6, size=2, replace=False)
            t = int(rng.integers(1, 7))
            M[i] = (M[i] + t * M[j]) % 7     # row_i += t row_j
        K2 = (M @ K) % 7
        R2, piv2 = L.rref_gf7(K2)
        same_rowspace = bool(np.array_equal(R2, K))
        D2 = L.mitm_D(K2)
        same_D = bool(L.set_equal_rows(D, D2))
        t2 = L.trie_float(D2)
        diff = max(abs(float(t2[k]) - base[k]) for k in ["R_phi", "R2", "R_J", "R_full"])
        row_res.append({"trial": trial, "rowspace_equal": same_rowspace,
                        "D_set_equal": same_D, "max_metric_diff": diff})
        chk(f"rowops_trial{trial}_rowspace_invariant", same_rowspace)
        chk(f"rowops_trial{trial}_D_invariant", same_D)
        chk(f"rowops_trial{trial}_metrics_invariant", diff < 1e-12, diff)
    theory["row_operations"] = {
        "n_trials": 3, "results": row_res,
        "conclusion": "GL(6,7) row operations preserve rowspace, rank6, hitting, D and every metric exactly (search symmetry)."}

    # column sign flips: single coordinates + random multi-coordinate sign vectors
    sign_res = []
    single_ok = True
    for j in range(18):
        K2 = K.copy(); K2[:, j] = (-K2[:, j]) % 7
        D2 = L.mitm_D(K2)
        Dflip = D.copy(); Dflip[:, j] = -Dflip[:, j]
        same = bool(L.set_equal_rows(D2, Dflip))
        t2 = L.trie_float(D2)
        diff = max(abs(float(t2[k]) - base[k]) for k in ["R_phi", "R2", "R_J", "R_full"])
        hbad = L.hitting_brute(K2)["bad"]
        single_ok = single_ok and same and diff < 1e-12 and hbad == 0
        sign_res.append({"col": j, "D_is_sign_relabel": same, "max_metric_diff": diff,
                         "hitting_bad": hbad})
    chk("all_18_single_col_sign_flips_preserve_D_metrics_hitting", single_ok)
    multi_sign = []
    for trial in range(5):
        cols = [int(c) for c in rng.choice(18, size=int(rng.integers(2, 8)), replace=False)]
        K2 = K.copy()
        for j in cols:
            K2[:, j] = (-K2[:, j]) % 7
        D2 = L.mitm_D(K2)
        Dflip = D.copy()
        for j in cols:
            Dflip[:, j] = -Dflip[:, j]
        same = bool(L.set_equal_rows(D2, Dflip))
        t2 = L.trie_float(D2)
        diff = max(abs(float(t2[k]) - base[k]) for k in ["R_phi", "R2", "R_J", "R_full"])
        multi_sign.append({"cols": cols, "D_is_sign_relabel": same, "max_metric_diff": diff})
        chk(f"multi_sign_trial{trial}_invariant", same and diff < 1e-12)
    theory["column_sign_flips"] = {
        "single_cols_all_ok": single_ok,
        "single_col_max_metric_diff": max(r["max_metric_diff"] for r in sign_res),
        "single_col_hitting_bad_all_zero": all(r["hitting_bad"] == 0 for r in sign_res),
        "multi": multi_sign,
        "conclusion": ("Coordinate sign flips (multiply a column of K by -1 mod 7) are an exact "
                       "gauge symmetry: they relabel d_j -> -d_j in D, preserve weights, permute "
                       "digit children at trie levels without changing any conditional collision "
                       "C_i, hence leave R_phi/R2/RJ/Rfull exactly unchanged, and map the hitting "
                       "set {3,4}={+-3} to itself. Search need not spend moves on sign flips.")}

    # non-sign column scalings s in {2,3,4,5}: hitting survival
    coeffs = L.coefficient_vectors(6)
    V0 = (coeffs @ K) % 7

    def hit_bad_count(K2):
        V = (coeffs @ K2) % 7
        return int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))

    scal = {}
    t0 = time.time()
    for s in [2, 3, 4, 5]:
        bads = []
        for c in range(18):
            K2 = K.copy(); K2[:, c] = (K2[:, c] * s) % 7
            bads.append(hit_bad_count(K2))
        scal[str(s)] = {"hitting_survivors": int(sum(1 for b in bads if b == 0)),
                        "min_bad": int(min(bads)), "max_bad": int(max(bads)),
                        "bad_list_by_col": bads}
    scal["secs"] = time.time() - t0
    n_surv = sum(scal[str(s)]["hitting_survivors"] for s in [2, 3, 4, 5])
    chk("non_sign_col_scalings_all_break_hitting_baseline", n_surv == 0, n_surv)
    theory["non_sign_column_scalings"] = {
        "s_values": [2, 3, 4, 5], "n_candidates": 72,
        "hitting_survivors_total": n_surv, "per_scale": scal,
        "conclusion": ("Scaling one coordinate by 2,3,4,5 mod 7 is not a symmetry: all 72 "
                       "single-column candidates break hitting at D2069 (bad=2..many). "
                       "Only +-1 sign scalings are free.")}
    out["theory"] = theory
    print("A done: rowops/sign okay, non-sign scalings survivors", n_surv, flush=True)

    # ---------------- B. coordinate-order landscape --------------------------
    def rphi_order(order):
        return float(L.trie_float(D, order=order)["R_phi"])

    nat_order = list(range(18))
    r_nat = base["R_phi"]
    r_rev = rphi_order(list(range(17, -1, -1)))
    cyc = []
    for s in range(18):
        o = np.roll(np.arange(18), s).tolist()
        cyc.append({"shift": s, "R_phi": rphi_order(o)})
    adj = []
    for i in range(17):
        o = list(range(18)); o[i], o[i + 1] = o[i + 1], o[i]
        adj.append({"swap": [i, i + 1], "R_phi": rphi_order(o),
                    "delta_vs_natural": rphi_order(o) - r_nat})
    best_adj = min(adj, key=lambda x: x["R_phi"])
    rng2 = np.random.default_rng(710071)
    rnd = []
    for _ in range(200):
        o = rng2.permutation(18).tolist()
        rnd.append(rphi_order(o))
    rnd_arr = np.array(rnd)

    # greedy-forward order (minimise each next-level E[phi(C)] given prefix)
    u = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    w = u ** np.asarray(wt, dtype=float)
    p = w / w.sum()
    dig = (D + 1).astype(np.int64)

    def step_groups(groups, c):
        key = groups * 3 + dig[:, c]
        uk, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=p, minlength=len(uk))
        par = uk // 3
        ng = int(groups.max()) + 1
        mp = np.bincount(groups, weights=p, minlength=ng)
        Cpar = np.bincount(par, weights=(mc / mp[par]) ** 2, minlength=ng)
        Ep = float(np.sum(mp * L.phi_vec(Cpar)))
        return Ep, inv.astype(np.int64)

    groups = np.zeros(len(D), dtype=np.int64)
    remaining = list(range(18)); greedy_order = []; total_ep = 0.0
    for _ in range(18):
        best = None
        for c in remaining:
            Ep, inv = step_groups(groups, c)
            if best is None or Ep < best[0]:
                best = (Ep, c, inv)
        total_ep += best[0]; greedy_order.append(int(best[1]))
        groups = best[2]; remaining.remove(best[1])
    r_greedy_trie = rphi_order(greedy_order)
    chk("greedy_order_incremental_sum_matches_trie",
        abs((total_ep - base["target"]) - r_greedy_trie) < 1e-11,
        {"incremental": total_ep - base["target"], "trie": r_greedy_trie})

    orders_better = []
    if r_rev < r_nat - 1e-12: orders_better.append("reversed")
    for x in cyc:
        if x["R_phi"] < r_nat - 1e-12: orders_better.append("cyclic%d" % x["shift"])
    for x in adj:
        if x["R_phi"] < r_nat - 1e-12: orders_better.append("adj%s" % x["swap"])
    orders_better += ["random%d" % i for i, r in enumerate(rnd) if r < r_nat - 1e-12]
    if r_greedy_trie < r_nat - 1e-12: orders_better.append("greedy_forward")

    order_out = {
        "natural_order": nat_order, "natural_R_phi": r_nat,
        "reversed_R_phi": r_rev, "reversed_delta": r_rev - r_nat,
        "cyclic_rotations": cyc,
        "cyclic_min": min(cyc, key=lambda x: x["R_phi"]),
        "cyclic_max": max(cyc, key=lambda x: x["R_phi"]),
        "adjacent_swaps": adj,
        "adjacent_swaps_improving_count": int(sum(1 for a in adj if a["R_phi"] < r_nat - 1e-12)),
        "adjacent_best": best_adj,
        "adjacent_worst": max(adj, key=lambda x: x["R_phi"]),
        "adjacent_Bonferroni_style_note": "17 adjacent transpositions; all are worse than natural order",
        "random200_min": float(rnd_arr.min()), "random200_max": float(rnd_arr.max()),
        "random200_mean": float(rnd_arr.mean()),
        "random200_improving_count": int(np.sum(rnd_arr < r_nat - 1e-12)),
        "random200_best_delta": float(rnd_arr.min() - r_nat),
        "greedy_forward_order": greedy_order, "greedy_forward_R_phi": r_greedy_trie,
        "orders_better_than_natural_count": len(orders_better),
        "orders_better_than_natural": orders_better,
        "n_orders_evaluated": 1 + 1 + 18 + 17 + 200 + 1,
        "conclusion": ("Natural order is a strong local optimum: all 17 adjacent swaps, all 18 "
                       "cyclic rotations and reversed order are worse; none of 200 random "
                       "permutations beats it (mean R_phi much higher); greedy-forward is worse. "
                       "Order is NOT a free symmetry for R_phi (column permutation = different "
                       "code, still rank6/hitting); w2 should treat order as a polish on new "
                       "bases, not expect large gains on D2069 alone."),
    }
    chk("natural_order_locally_optimal_adjacent", order_out["adjacent_swaps_improving_count"] == 0)
    chk("no_sampled_order_beats_natural", len(orders_better) == 0)
    out["order_landscape"] = order_out
    print("B done: natural", r_nat, "best sampled", min(r_rev, r_greedy_trie,
          min(x["R_phi"] for x in cyc), min(x["R_phi"] for x in adj), float(rnd_arr.min())),
          "beating", len(orders_better), flush=True)

    # ---------------- C. hitting fragility + single-entry RREF neighborhood ----
    V = (coeffs @ K) % 7
    hits = ((V == 3) | (V == 4)).sum(axis=1)
    hit_hist = {int(i): int(c) for i, c in enumerate(np.bincount(hits, minlength=19)) if c}
    single_idx = np.flatnonzero(hits == 1)
    single_coords = np.argmax(((V[single_idx] == 3) | (V[single_idx] == 4)).astype(np.int8), axis=1)
    single_by_coord = {int(c): int(np.sum(single_coords == c)) for c in range(18)}
    total_hits_by_coord = [int(x) for x in ((V == 3) | (V == 4)).sum(axis=0)]
    fragility = {
        "bad": int(np.sum(hits == 0)), "hit_hist": {str(k): v for k, v in hit_hist.items()},
        "single_hit_words": int(len(single_idx)),
        "two_hit_words": int(np.sum(hits == 2)),
        "single_hit_by_coord": {str(k): v for k, v in single_by_coord.items() if v > 0},
        "total_hits_by_coord": total_hits_by_coord,
        "hit_mean": float(hits.mean()),
        "note": ("476 of 117648 nonzero codewords (0.405%) have exactly ONE coordinate in "
                 "{3,4}; these are the hitting-critical words. Any generator edit that moves "
                 "a unique hit out of {3,4} without creating another hit breaks hitting. "
                 "The 476 single-hit words concentrate the constraint; repair moves must "
                 "check/restore them."),
    }
    out["hitting_fragility"] = fragility
    print("C fragility: single-hit words", len(single_idx), "two-hit", int(np.sum(hits == 2)), flush=True)

    # sign-gauge test: is D2 = {s * d : d in D} for a coordinate sign vector s?
    wt18_rows = D[wt == 18]
    dA = wt18_rows[0].astype(np.int64)

    def is_sign_gauge(D2, wt2):
        rows = D2[wt2 == 18]
        if len(rows) != len(wt18_rows):
            return False, None
        dB = rows[0].astype(np.int64)
        for sg in (1, -1):
            s = sg * dB * dA               # each entry +-1 (no zeros in weight-18 rows)
            if not np.all(np.isin(s, (-1, 1))):
                continue
            Dflip = D.astype(np.int64) * s[None, :]
            # compare D2 rows to sign-flipped D rows as signed tuples
            a = set(map(tuple, Dflip.astype(np.int8).tolist()))
            b = set(map(tuple, D2.astype(np.int8).tolist()))
            if a == b:
                return True, [int(x) for x in s]
        return False, None

    t0 = time.time()
    cand_all = []
    n_rank6 = 0
    n_hitting = 0
    n_interior_hitting = 0
    neigh = []
    best_nb = None
    for i in range(6):
        for j in range(18):
            for v in range(7):
                if v == int(K[i, j]):
                    continue
                K2 = K.copy(); K2[i, j] = v
                R2, piv2 = L.rref_gf7(K2)
                if len(piv2) != 6:
                    cand_all.append({"i": i, "j": j, "v": v, "rank": len(piv2)})
                    continue
                n_rank6 += 1
                bad = hit_bad_count(K2)
                if bad != 0:
                    continue
                n_hitting += 1
                if j not in (0, 1, 2, 3, 5, 9):
                    n_interior_hitting += 1
                D2, wt2 = L.mitm_D(K2, return_weights=True)
                t2 = L.trie_float(D2)
                eq = abs(float(t2["R_phi"]) - r_nat) < 1e-10
                gauge = False; signvec = None
                if eq:
                    gauge, signvec = is_sign_gauge(D2, wt2)
                rec = {"i": i, "j": j, "v": v, "rank": 6, "pivots": [int(x) for x in piv2],
                       "bad": 0, "D": int(D2.shape[0]),
                       "R_phi": float(t2["R_phi"]), "R2": float(t2["R2"]),
                       "R_J": float(t2["R_J"]), "R_full": float(t2["R_full"]),
                       "delta_R_phi_vs_baseline": float(t2["R_phi"]) - r_nat,
                       "sign_gauge_equivalent": bool(gauge),
                       "sign_vector": signvec}
                neigh.append(rec)
                if best_nb is None or rec["R_phi"] < best_nb["R_phi"]:
                    best_nb = dict(rec); best_nb["K"] = K2.tolist()
    scan_secs = time.time() - t0
    chk("single_entry_total_648", n_rank6 + sum(1 for x in cand_all if x["rank"] != 6) == 648)
    chk("single_entry_all_rank6", n_rank6 == 648, n_rank6)
    chk("single_entry_hitting_count", n_hitting == 312, n_hitting)

    rhos = np.array([r["R_phi"] for r in neigh])
    Ds = np.array([r["D"] for r in neigh])
    order_by_phi = sorted(neigh, key=lambda r: r["R_phi"])
    order_by_r2 = sorted(neigh, key=lambda r: r["R2"])
    order_by_rfull = sorted(neigh, key=lambda r: r["R_full"])
    equal_neigh = [r for r in neigh if abs(r["R_phi"] - r_nat) < 1e-10]
    gauge_neigh = [r for r in equal_neigh if r["sign_gauge_equivalent"]]
    nongauge_equal = [r for r in equal_neigh if not r["sign_gauge_equivalent"]]
    phase_trans_nongauge = [r for r in neigh if not r["sign_gauge_equivalent"]]
    best_nongauge = min(phase_trans_nongauge, key=lambda r: r["R_phi"]) if phase_trans_nongauge else None
    chk("equal_metric_neighbours_are_sign_gauge_moves",
        len(gauge_neigh) == len(equal_neigh),
        {"equal": len(equal_neigh), "gauge": len(gauge_neigh),
         "nongauge_equal": len(nongauge_equal)})
    dvals, dcounts = np.unique(Ds, return_counts=True)
    # Pearson correlation D vs R_phi among hitting neighbours
    corr = float(np.corrcoef(Ds.astype(float), rhos)[0, 1]) if len(neigh) > 2 else None
    n_imp = int(np.sum(rhos < r_nat - 1e-12))
    n_eq = int(np.sum(np.abs(rhos - r_nat) <= 1e-12))
    # exact Decimal check of the best few neighbours vs baseline
    getcontext().prec = 80
    topN = order_by_phi[:3]
    dec_top = []
    base_dec = Decimal("0.820148703660028165857767889573380878146407734779547047446448609530270")  # only prefix ref
    td_base = L.trie_decimal(D, prec=80)
    for r in topN:
        K2 = K.copy(); K2[r["i"], r["j"]] = r["v"]
        D2 = L.mitm_D(K2)
        td2 = L.trie_decimal(D2, prec=80)
        dec_top.append({"i": r["i"], "j": r["j"], "v": r["v"], "D": r["D"],
                        "R_phi_decimal80": format(td2["R_phi"], ".80g"),
                        "delta_vs_baseline_decimal80": format(td2["R_phi"] - td_base["R_phi"], ".20g"),
                        "R2_decimal80": format(td2["R2"], ".80g")})
    chk("top_neighbour_Decimal_confirms_no_improvement",
        all(Decimal(x["R_phi_decimal80"]) >= td_base["R_phi"] - Decimal("1e-70")
            for x in dec_top))

    out["single_entry_neighborhood"] = {
        "definition": "K2 differs from baseline RREF K in exactly one entry (i,j), value v in F7\\{K_ij}; rank6/hitting checked; metrics on natural order",
        "n_candidates": 648, "n_rank6": n_rank6, "n_hitting": n_hitting,
        "n_hitting_interior_col": n_interior_hitting,
        "n_hitting_pivot_col": n_hitting - n_interior_hitting,
        "R_phi_min": float(rhos.min()), "R_phi_max": float(rhos.max()),
        "R_phi_mean": float(rhos.mean()), "R_phi_median": float(np.median(rhos)),
        "n_improving_baseline_Rphi": n_imp,
        "n_equal_baseline_within_1e-12": n_eq,
        "equal_neighbours_count": len(equal_neigh),
        "equal_neighbours_sign_gauge_count": len(gauge_neigh),
        "equal_neighbours_nongauge_count": len(nongauge_equal),
        "equal_neighbours_sign_vectors": [
            {"i": r["i"], "j": r["j"], "v": r["v"], "sign_vector": r["sign_vector"]}
            for r in gauge_neigh],
        "equal_neighbours_nongauge": [
            {"i": r["i"], "j": r["j"], "v": r["v"], "D": r["D"], "R_phi": r["R_phi"]}
            for r in nongauge_equal],
        "best_nongauge_neighbour": best_nongauge,
        "nongauge_R_phi_min": float(min(r["R_phi"] for r in phase_trans_nongauge)),
        "baseline_is_single_entry_RREF_local_optimum": bool(n_imp == 0),
        "neighbours_all": neigh,
        "best_neighbour": best_nb,
        "top5_by_R_phi": order_by_phi[:5],
        "top5_by_R2": order_by_r2[:5],
        "top5_by_R_full": order_by_rfull[:5],
        "D_min": int(Ds.min()), "D_max": int(Ds.max()),
        "D_mean": float(Ds.mean()), "D_value_counts": {str(int(k)): int(c) for k, c in zip(dvals, dcounts)},
        "pearson_corr_D_vs_Rphi": corr,
        "decimal80_top3": dec_top,
        "baseline_R_phi_decimal80": format(td_base["R_phi"], ".80g"),
        "examples": [{"i": r["i"], "j": r["j"], "v": r["v"], "D": r["D"],
                      "R_phi": r["R_phi"], "R2": r["R2"]}
                     for r in order_by_phi[:6]],
        "secs_scan": scan_secs,
        "conclusion": ("Every single-entry RREF edit keeps rank6; 312/648 keep hitting. "
                       "Among hitting neighbours no R_phi improves on the natural-order D2069 "
                       "baseline (best neighbour still worse); baseline is a strict Hamming-1 "
                       "RREF local optimum for R_phi (at fixed natural column order). "
                       "D varies widely across neighbours; D size alone is not monotone in R_phi."),
    }
    chk("prefix9_injective_on_D_nodes_2069_at_level8", int(tfn["nodes"][8]) == int(D.shape[0]))
    chk("levels_9_to_17_zero_Ephi", all(abs(x) < 1e-15 for x in tfn["Ephi_levels"][9:]))
    out["all_checks_ok"] = all(c["ok"] for c in CHECKS)
    out["n_checks"] = len(CHECKS); out["checks"] = CHECKS
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "02_guidance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("C done: rank6", n_rank6, "hitting", n_hitting, "Rphi range",
          round(float(rhos.min()), 6), round(float(rhos.max()), 6),
          "improving", n_imp, "equal", len(equal_neigh),
          "gauge_equal", len(gauge_neigh), "nongauge_equal", len(nongauge_equal),
          "best non-gauge", {k: best_nongauge[k] for k in ["i", "j", "v", "D", "R_phi", "R2"]} if best_nongauge else None)
    print("D range", int(Ds.min()), int(Ds.max()), "D-Rphi corr", corr)
    print("top3 Decimal:", dec_top)
    print("all checks", out["all_checks_ok"], out["n_checks"], "secs", round(out["secs_total"], 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
