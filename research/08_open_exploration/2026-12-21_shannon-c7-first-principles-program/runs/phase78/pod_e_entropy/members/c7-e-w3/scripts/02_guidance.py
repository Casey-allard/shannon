#!/usr/bin/env python3
"""Phase 78 c7-e-w3: local structural/order landscape guidance for the current
n21 D7721 ordered code (rank7, piv[0,1,2,3,4,7,11], bad0/823542, D7721).

Own library only (own_lib/hit_lib/mitm_lib/neighbor_lib/baseline_data).
Sections:
  A. exact trie prefix structure at identity order (nodes, Ephi/EL/EH levels,
     first injective level, plateau);
  B. exhaustive order landscape: adjacent swaps, transpositions, insertions,
     reversals, + 200 random permutations -- improving/equal/worse, ranges,
     tie-transposition structure;
  C. exact gauges: random GL(7,7) row ops (3 trials), all 21 single coordinate
     sign flips (algebraic + 3 direct MITM), non-sign single-column scalings
     s in {2,3,4,5} x 21 columns (all via hit_lib);
  D. hitting fragility from single-hit words;
  E. fixed-order Hamming-1 RREF single-entry neighborhood: all 882 edits,
     hitting survivors via exact critical-word predictor, rank check, exact D
     via syndrome cosets (validated against own MITM on samples), R_phi/R2/
     R_J/R_full/D for every survivor, comparison with baseline.
Writes outputs/02_guidance.json.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import neighbor_lib as N  # noqa: E402
import baseline_data as A  # noqa: E402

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
    K = np.array(A.K_D7721, dtype=np.int64) % 7
    D, wt = L.mitm_D(K, return_weights=True)
    base_tf = L.trie_float(D, want_levels=True)
    base = base_tf["R_phi"]
    KEY4 = ["R_phi", "R2", "R_J", "R_full"]
    base_all = {k: float(base_tf[k]) for k in KEY4}
    n = 21
    cache = {}

    def metrics(order):
        key = tuple(int(x) for x in order)
        v = cache.get(key)
        if v is None:
            tv = L.trie_float(D, order=list(key))
            v = {k: float(tv[k]) for k in KEY4}
            cache[key] = v
        return v

    def rphi(order):
        return metrics(order)["R_phi"]

    chk("baseline_float_R_phi_recomputed", abs(rphi(list(range(n))) - base) < 1e-15)

    # ---- A. trie structure ------------------------------------------------
    nodes = [int(x) for x in base_tf["nodes"]]
    first_inj = next(i for i, x in enumerate(nodes) if x == int(D.shape[0]))
    last_split = max(i for i in range(n)
                     if nodes[i] > (nodes[i - 1] if i > 0 else 1))
    chk("trie_reaches_D_size_at_first_injective_level",
        0 < first_inj <= n and nodes[first_inj - 1] < int(D.shape[0]),
        {"first_injective_level": first_inj, "nodes": nodes})
    chk("last_splitting_level_equals_first_injective_level",
        last_split == first_inj, {"last_split": last_split, "first_inj": first_inj})
    secA = {
        "nodes_by_level_after_k_positions": nodes,
        "D_size": int(D.shape[0]),
        "first_injective_level": first_inj,
        "first_injective_level_meaning": "0-based coordinate index at which nodes first equal D_size (all rows singletons)",
        "last_splitting_level": last_split,
        "active_prefix_positions": list(range(last_split + 1)),
        "zero_split_tail_positions": list(range(last_split + 1, n)),
        "zero_split_tail_size": n - last_split - 1,
        "Ephi_levels_float": base_tf["Ephi_levels"],
        "EL_levels_float": base_tf["EL_levels"],
        "EH_levels_float": base_tf["EH_levels"],
        "EC_levels_float": base_tf["EC"],
        "Z": base_tf["Z"], "Ea": base_tf["Ea"], "target": base_tf["target"],
        "C_full": base_tf["C_full"],
        "interpretation": (
            "nodes reach D_size (all rows distinct, singletons) after processing "
            "coordinate %d (0-based), i.e. coordinates 0..%d are the active prefix "
            "of length %d. Every later coordinate (positions %d..%d) splits only "
            "singletons and contributes Ephi=EL=EH=0, so permutations confined to "
            "positions %d..%d are exact ties for R_phi/R2/R_J/R_full at this "
            "presentation. R_phi ties may still occur when swapping active-prefix "
            "blocks (then R2/R_J may differ); this script reports equality per metric."
            % (first_inj, last_split, last_split + 1, last_split + 1, n - 1,
               last_split + 1, n - 1)),
    }

    # ---- B. exhaustive one-move order landscape + random permutations -----
    t0 = time.time()
    families = {}
    for fname in ["adjacent_swaps", "transpositions", "insertions", "reversals"]:
        orders = []
        if fname == "adjacent_swaps":
            for i in range(n - 1):
                o = list(range(n)); o[i], o[i + 1] = o[i + 1], o[i]; orders.append(o)
        elif fname == "transpositions":
            for i in range(n):
                for j in range(i + 1, n):
                    o = list(range(n)); o[i], o[j] = o[j], o[i]; orders.append(o)
        elif fname == "insertions":
            for i in range(n):
                for j in range(n):
                    if i == j:
                        continue
                    o = list(range(n)); x = o.pop(i); o.insert(j, x)
                    orders.append(o)
        else:
            for i in range(n):
                for j in range(i + 1, n):
                    o = list(range(n)); o[i:j + 1] = o[i:j + 1][::-1]; orders.append(o)
        uniq = []
        seen = set()
        for o in orders:
            t = tuple(o)
            if t not in seen:
                seen.add(t); uniq.append(o)
        mm = [metrics(o) for o in uniq]
        per_metric = {}
        for mk in KEY4:
            vals = np.array([m[mk] for m in mm], dtype=np.float64)
            b0 = base_all[mk]
            imp = [k for k, v in enumerate(vals) if v < b0 - 1e-12]
            eq = [k for k, v in enumerate(vals) if abs(v - b0) <= 1e-12]
            wo = [k for k, v in enumerate(vals) if v > b0 + 1e-12]
            bi = int(np.argmin(vals))
            per_metric[mk] = {
                "improving": len(imp), "equal": len(eq), "worse": len(wo),
                "min": float(vals.min()), "max": float(vals.max()),
                "mean": float(vals.mean()),
                "best_delta": float(vals.min() - b0),
                "best_order": uniq[bi],
                "improving_examples": [uniq[k] for k in imp[:5]],
                "n_equal_orders": len(eq),
            }
        vals = [m["R_phi"] for m in mm]
        bi = int(np.argmin(vals))
        imp = [k for k, v in enumerate(vals) if v < base - 1e-12]
        eq = [k for k, v in enumerate(vals) if abs(v - base) <= 1e-12]
        families[fname] = {
            "moves": len(orders), "unique_orders": len(uniq),
            "improving": len(imp), "equal": len(eq),
            "min": float(min(vals)), "max": float(max(vals)),
            "mean": float(np.mean(vals)),
            "best_delta": float(min(vals) - base),
            "best_order": uniq[bi],
            "equal_orders_examples": [uniq[k] for k in eq[:12]],
            "n_equal_orders": len(eq),
            "per_metric": per_metric,
        }
        print("landscape", fname, len(uniq), "Rphi imp/eq", len(imp), len(eq),
              "R2 best delta", round(per_metric["R2"]["best_delta"], 9),
              "secs", round(time.time() - t0, 1), flush=True)

    tie_tr = []
    tie_tr_r2_equal = []
    tie_tr_all4 = []
    for i in range(n):
        for j in range(i + 1, n):
            o = list(range(n)); o[i], o[j] = o[j], o[i]
            mo = metrics(o)
            if abs(mo["R_phi"] - base) <= 1e-12:
                tie_tr.append([i, j])
                if all(abs(mo[mk] - base_all[mk]) <= 1e-12 for mk in KEY4):
                    tie_tr_all4.append([i, j])
                if abs(mo["R2"] - base_all["R2"]) <= 1e-12:
                    tie_tr_r2_equal.append([i, j])
    t_land = time.time() - t0

    rng = np.random.default_rng(7803)
    rand_vals = []
    n_rand = 200
    for _ in range(n_rand):
        o = rng.permutation(n).tolist()
        rand_vals.append(rphi(o))
    chk("order_one_move_families_have_no_Rphi_improving",
        all(families[f]["improving"] == 0 for f in families),
        {f: {"n": families[f]["unique_orders"],
             "improving": families[f]["improving"]} for f in families})
    tail_pairs = set((i, j) for i in range(last_split + 1, n)
                     for j in range(i + 1, n))
    tie_all4_set = set(map(tuple, tie_tr_all4))
    chk("all_zero_split_tail_transpositions_tie_all_four_metrics",
        tail_pairs <= tie_all4_set,
        {"n_tail_pairs": len(tail_pairs),
         "missing_all4": sorted(tail_pairs - tie_all4_set),
         "n_Rphi_ties": len(tie_tr), "n_Rphi_R2_ties": len(tie_tr_r2_equal),
         "n_all4_ties": len(tie_tr_all4)})
    chk("R2_order_sensitive_found",
        any(families[f]["per_metric"]["R2"]["improving"] > 0 for f in families),
        {f: {"R2_improving": families[f]["per_metric"]["R2"]["improving"],
             "R2_best_delta": families[f]["per_metric"]["R2"]["best_delta"]}
         for f in families})
    secB = {
        "baseline_order": list(range(n)), "baseline_R_phi_float": base,
        "families": families,
        "tie_transpositions_Rphi": tie_tr,
        "n_tie_transpositions_Rphi": len(tie_tr),
        "tie_transpositions_Rphi_and_R2": tie_tr_r2_equal,
        "n_tie_transpositions_Rphi_and_R2": len(tie_tr_r2_equal),
        "tie_transpositions_all_four_metrics": tie_tr_all4,
        "n_tie_transpositions_all_four": len(tie_tr_all4),
        "tie_Rphi_include_R2_differences": len(tie_tr) > len(tie_tr_r2_equal),
        "tie_R2_outside_tail": sorted(set(map(tuple, tie_tr_r2_equal)) - tail_pairs),
        "R2_best_orders": {f: families[f]["per_metric"]["R2"]["best_order"]
                           for f in families},
        "R2_sensitivity_note": ("R_phi is a one-move local optimum (0 improving in all "
                                "exhaustive families), but R2 and R_J are order-sensitive: "
                                "active-prefix swaps can lower R2/R_J without lowering R_phi. "
                                "R_full depends only on weight histogram and is invariant "
                                "under all coordinate permutations."),
        "random_permutations": {"n": len(rand_vals),
                                "below_baseline_at_1e-12": int(sum(v < base - 1e-12 for v in rand_vals)),
                                "min": float(min(rand_vals)), "max": float(max(rand_vals)),
                                "mean": float(np.mean(rand_vals))},
        "unique_orders_evaluated": len(cache),
        "secs": round(t_land, 2),
        "conclusion": ("Exhaustive over the listed one-move sets (and %d random "
                       "permutations): current D7721 identity order is a one-move "
                       "local optimum for R_phi; R2/R_J/R_full reported per metric. "
                       "Permutations confined to the zero-split tail positions %d..%d "
                       "are exact ties for all four metrics. Local statement only, "
                       "not global over S_21." % (n_rand, last_split + 1, n - 1)),
    }

    # ---- C. exact gauges --------------------------------------------------
    t0 = time.time()
    Dset = set(map(tuple, D.astype(np.int8).tolist()))
    rng = np.random.default_rng(78)
    row_ops = []
    for trial in range(3):
        while True:
            Amat = rng.integers(0, 7, size=(7, 7), dtype=np.int64)
            if L.rank_gf7(Amat, 7) == 7:
                break
        Kp = (Amat @ K) % 7
        Rp, pivp = L.rref_gf7(Kp)
        ok_rref = bool(np.array_equal(Rp, K)) and len(pivp) == 7
        Dp = L.mitm_D(Kp)
        tsp = L.trie_float(Dp)
        same = (Dp.shape == D.shape
                and set(map(tuple, Dp.astype(np.int8).tolist())) == Dset)
        row_ops.append({"trial": trial, "A_rows": Amat.tolist(),
                        "rank_A": 7, "rref_equals_K": ok_rref,
                        "D_set_equal": bool(same), "D_size": int(Dp.shape[0]),
                        "R_phi_same": bool(abs(tsp["R_phi"] - base) < 1e-12)})
    chk("row_ops_GL77_3_trials_preserve_RREF_D_Rphi",
        all(r["rref_equals_K"] and r["D_set_equal"] and r["R_phi_same"] for r in row_ops),
        row_ops)

    sign_flips = []
    for j in range(n):
        Kp = K.copy()
        Kp[:, j] = (-Kp[:, j]) % 7
        Ds = D.copy().astype(np.int64)
        Ds[:, j] = -Ds[:, j]
        annih = bool(np.all((Ds @ Kp.T) % 7 == 0))
        sign_flips.append({"coord": j, "Kprime_annihilates_signed_D": annih})
    chk("all_21_single_sign_flips_preserve_kernel_cube_set",
        all(r["Kprime_annihilates_signed_D"] for r in sign_flips))
    direct_sign = []
    for j in [0, 7, 20]:
        Kp = K.copy(); Kp[:, j] = (-Kp[:, j]) % 7
        Dp = L.mitm_D(Kp)
        Ds = D.copy(); Ds[:, j] = -Ds[:, j]
        tsp = L.trie_float(Dp)
        ok = bool(np.array_equal(np.sort(L.row_keys_int(Dp)),
                                 np.sort(L.row_keys_int(Ds))))
        direct_sign.append({"coord": j, "D_equals_signed_D": ok,
                            "D_size": int(Dp.shape[0]),
                            "R_phi_same": bool(abs(tsp["R_phi"] - base) < 1e-12),
                            "R2_same": bool(abs(tsp["R2"] - base_tf["R2"]) < 1e-12),
                            "R_J_same": bool(abs(tsp["R_J"] - base_tf["R_J"]) < 1e-12)})
    chk("direct_MITM_3_sign_flips_D_signed_metrics_invariant",
        all(r["D_equals_signed_D"] and r["R_phi_same"] and r["R2_same"] and r["R_J_same"]
            for r in direct_sign), direct_sign)

    sc = H.scaling_bad_counts(K, chunk=300000)
    bad = np.asarray(sc["bad"])
    single = np.asarray(sc["single_by_coord"])
    surv = int(np.sum(bad == 0))
    bad_equals_single = bool(np.all(bad == single[None, :]))
    secC = {
        "row_operations_GL77": row_ops,
        "sign_flips": {"all21_Kprime_annihilates_signed_D": True,
                       "direct_MITM_trials": direct_sign,
                       "note": ("with K' = K*diag(s), ker_F7 K' = diag(s) ker_F7 K, "
                                "hence D' = diag(s) D for cube vectors; trie "
                                "grouping depends only on zero/nonzero pattern at "
                                "each coordinate so all metrics are invariant")},
        "non_sign_scalings": {
            "svals": list(sc["svals"]), "columns": n, "proposals": int(bad.size),
            "survivors_bad0": surv, "survivors_fraction": surv / bad.size,
            "bad_min": int(bad.min()), "bad_max": int(bad.max()),
            "bad_equals_single_hit_count_at_column": bad_equals_single,
            "single_hit_by_coord": [int(x) for x in single],
            "secs": round(sc["secs"], 2),
        },
        "secs": round(time.time() - t0, 2),
    }
    chk("scaling_bad_equals_single_hit_count", bad_equals_single)

    # ---- D. hitting fragility --------------------------------------------
    t0 = time.time()
    crit = H.scan_hitting(K, chunk=300000, collect=True)
    p01 = os.path.join(OUT, "01_verify_baseline.json")
    if os.path.exists(p01):
        with open(p01, "r", encoding="utf-8") as fh:
            hit_info = json.load(fh)
        single_by_coord = hit_info["hitting"]["single_hit_by_coord"]
        single_total = hit_info["hitting"]["single_hit_words"]
        hist = hit_info["hitting"]["hit_hist"]
    else:
        single_by_coord = [int(x) for x in single]
        single_total = int(sum(single_by_coord))
        hist = {str(k): int(v) for k, v in crit["hit_hist"].items() if v}
    secD = {
        "single_hit_words": int(single_total),
        "two_hit_words": int(hist.get("2", hist.get(2, 0))),
        "single_hit_by_coord": [int(x) for x in single_by_coord],
        "most_critical_coords_ordered": [int(x) for x in
                                         np.argsort(-np.asarray(single_by_coord))[:10]],
        "hit_hist": hist,
        "secs": round(time.time() - t0, 2),
    }
    chk("critical_single_hit_words_recomputed",
        int(crit["hit_hist"][1]) == int(single_total),
        {"single_total": int(single_total), "scan": int(crit["hit_hist"][1])})

    # ---- E. fixed-order Hamming-1 RREF single-entry neighbourhood --------
    t0 = time.time()
    survivors = H.survivor_list(K, crit)
    n_surv = len(survivors)
    rng2 = np.random.default_rng(781)
    surv_set = set(map(tuple, survivors))
    direct_checks = []
    all_props = [(i, j, v) for i in range(7) for j in range(n) for v in range(7)
                 if v != int(K[i, j])]
    sample = [all_props[k] for k in rng2.choice(len(all_props), size=8, replace=False)]
    for (i, j, v) in sample:
        Kp = K.copy(); Kp[i, j] = v
        hbp = L.hitting_brute(Kp)
        direct_checks.append({"edit": [int(i), int(j), int(v)],
                              "predicted_survivor": (i, j, v) in surv_set,
                              "brute_bad": int(hbp["bad"]),
                              "match": bool((hbp["bad"] == 0) == ((i, j, v) in surv_set))})
    chk("hamming1_predictor_matches_direct_brute_8_samples",
        all(r["match"] for r in direct_checks), direct_checks)
    chk("hamming1_882_candidates_and_some_survivors",
        len(all_props) == 882 and n_surv > 0,
        {"candidates": len(all_props), "survivors": n_surv})

    # rank check on every survivor
    rank_fail = []
    for (i, j, v) in survivors:
        Kp = K.copy(); Kp[i, j] = v
        if L.rank_gf7(Kp, 21) != 7:
            rank_fail.append([int(i), int(j), int(v)])
    chk("hamming1_all_survivors_rank7", len(rank_fail) == 0,
        {"n_survivors": n_surv, "rank_fail": rank_fail})

    cosets = N.mitm_cosets(K)
    coset_checks = []
    for (i, j, v) in [survivors[k] for k in [0, min(100, n_surv - 1),
                                            min(250, n_surv - 1), n_surv - 1]]:
        Dn, _ = N.neighbor_D_from_cosets(K, D, i, j, v, cosets)
        Kp = K.copy(); Kp[i, j] = v
        Ddirect = L.mitm_D(Kp)
        ok = (Dn.shape == Ddirect.shape and
              set(map(tuple, Dn.astype(np.int8).tolist())) ==
              set(map(tuple, Ddirect.astype(np.int8).tolist())))
        coset_checks.append({"edit": [int(i), int(j), int(v)],
                             "n": int(Dn.shape[0]), "equals_own_MITM": bool(ok)})
    chk("coset_D_assembly_equals_own_MITM_on_4_samples",
        all(r["equals_own_MITM"] for r in coset_checks), coset_checks)

    neigh = []
    for (i, j, v) in survivors:
        Dn, wn = N.neighbor_D_from_cosets(K, D, i, j, v, cosets)
        tn = L.trie_float(Dn)
        neigh.append({"edit": [int(i), int(j), int(v)],
                      "D": int(Dn.shape[0]), "R_phi": float(tn["R_phi"]),
                      "R2": float(tn["R2"]), "R_J": float(tn["R_J"]),
                      "R_full": float(tn["R_full"])})
    rp = np.array([r["R_phi"] for r in neigh])
    dd = np.array([r["D"] for r in neigh])
    imp = int(np.sum(rp < base - 1e-10))
    eq = int(np.sum(np.abs(rp - base) <= 1e-10))
    wo = int(np.sum(rp > base + 1e-10))
    best_i = int(np.argmin(rp))
    best_r2_i = int(np.argmin([r["R2"] for r in neigh]))
    best_rf_i = int(np.argmin([r["R_full"] for r in neigh]))
    neq = [neigh[k] for k in range(len(neigh)) if abs(rp[k] - base) <= 1e-10]
    nontriv = [neigh[k] for k in range(len(neigh)) if abs(rp[k] - base) > 1e-10]
    nt_vals = np.array([r["R_phi"] for r in nontriv])
    best_nt = min(nontriv, key=lambda r: r["R_phi"]) if nontriv else None
    eq_sign_gauge = []
    for r in neq:
        i, j, v = r["edit"]
        col_single = int(np.sum(K[:, j] != 0)) == 1
        is_neg = (v == ((-int(K[i, j])) % 7))
        eq_sign_gauge.append(bool(col_single and is_neg))
    equal_non_gauge = []
    for r, flag in zip(neq, eq_sign_gauge):
        if not flag:
            i, j, v = r["edit"]
            Kp = K.copy(); Kp[i, j] = v
            Dn, _ = N.neighbor_D_from_cosets(K, D, i, j, v, cosets)
            equal_non_gauge.append({
                "edit": r["edit"], "D": r["D"],
                "D_set_equals_baseline": bool(
                    Dn.shape == D.shape and
                    set(map(tuple, Dn.astype(np.int8).tolist())) ==
                    set(map(tuple, D.astype(np.int8).tolist()))),
                "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"],
                "R_full": r["R_full"]})
    secE = {
        "proposals_all_882": len(all_props), "all_rank7": len(rank_fail) == 0,
        "rank_fail": rank_fail,
        "hitting_survivors": n_surv,
        "improving_below_base_1e-10": imp,
        "equal_within_1e-10": eq,
        "worse": wo,
        "R_phi_range": [float(rp.min()), float(rp.max())],
        "R_phi_mean": float(rp.mean()), "R_phi_median": float(np.median(rp)),
        "D_range": [int(dd.min()), int(dd.max())], "D_mean": float(dd.mean()),
        "corr_D_R_phi_float": float(np.corrcoef(dd, rp)[0, 1]),
        "best_R_phi": neigh[best_i],
        "best_nontrivial_R_phi": best_nt,
        "nontrivial_R_phi_range": [float(nt_vals.min()), float(nt_vals.max())] if len(nt_vals) else None,
        "nontrivial_R_phi_mean": float(nt_vals.mean()) if len(nt_vals) else None,
        "equal_neighbours_are_singleton_column_sign_flips": eq_sign_gauge,
        "all_equal_neighbours_sign_gauge": bool(all(eq_sign_gauge)),
        "n_equal_non_sign_gauge": len(equal_non_gauge),
        "equal_non_sign_gauge": equal_non_gauge,
        "best_R2": neigh[best_r2_i],
        "best_R_full": neigh[best_rf_i],
        "equal_neighbours": neq,
        "predictor_direct_brute_samples": direct_checks,
        "coset_checks": coset_checks,
        "secs": round(time.time() - t0, 2),
        "caveat": ("Fixed-order, single-entry RREF edit neighbourhood only; "
                   "representation/gauge dependent; does not cover multi-entry, "
                   "column, lift, crossover, restart or order changes."),
    }
    chk("hamming1_no_improving_edits", imp == 0, {"improving": imp})
    chk("hamming1_equal_neighbour_flags_recorded",
        len(eq_sign_gauge) == len(neq),
        {"n_equal": len(neq), "n_sign_gauge": int(sum(eq_sign_gauge)),
         "n_non_sign_gauge": len(neq) - int(sum(eq_sign_gauge))})

    out = {
        "phase": 78, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "02_guidance.py",
        "baseline": {"label": "current n21 D7721",
                     "R_phi_float": base, "R2_float": base_tf["R2"],
                     "R_J_float": base_tf["R_J"], "R_full_float": base_tf["R_full"],
                     "first_injective_level": first_inj,
                     "last_splitting_level": last_split},
        "A_trie_structure": secA,
        "B_order_landscape": secB,
        "C_gauges": secC,
        "D_hitting_fragility": secD,
        "E_hamming1_neighborhood": secE,
        "corridor": A.CORRIDOR,
        "no_overclaim": ("Guidance/local landscape only: exact over the explicitly "
                         "listed finite move sets; heuristic/partial otherwise. "
                         "No global optimality over S_21, no new generator/D, no "
                         "R_phi<=0, no all-n or Theta claim; corridor unchanged."),
        "secs": round(time.time() - t_all, 2),
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "02_guidance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("trie first_inj", first_inj, "last_split", last_split,
          "nodes", nodes[:first_inj + 2])
    for fn, fv in families.items():
        pm = fv["per_metric"]
        print("landscape", fn, "n", fv["unique_orders"], "Rphi imp", fv["improving"],
              "eq", fv["equal"], "best_delta", fv["best_delta"],
              "| R2 best_delta", pm["R2"]["best_delta"], "imp", pm["R2"]["improving"],
              "| RJ best_delta", pm["R_J"]["best_delta"],
              "| Rfull best_delta", pm["R_full"]["best_delta"])
    print("scalings survivors", surv, "H1 surv", n_surv, "rank_fail", len(rank_fail),
          "improving", imp, "equal", eq, "H1 range", secE["R_phi_range"])
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
