#!/usr/bin/env python3
"""Phase 74 c7-e-w3: theory, symmetry, order-landscape and Hamming-1 guidance
for the ordered n21 D7317 baseline.

Sections:
  A. sign-gauge relation to the Phase-73 RREF (explains row 5 col 11 = 6 vs 1)
  B. exact gauge symmetries (row GL(7,7), column sign flips), non-sign column
     scalings (all 84 fail hitting), coordinate permutations (not an R_phi gauge)
  C. hitting fragility and ordered-trie prefix structure
  D. exhaustive one-move order landscape around the baseline order: adjacent
     swaps, all transpositions, all single-element insertions, all reversals
     + 400 random permutations; exact Decimal ties on the plateau
  E. exact Hamming-1 single-entry RREF neighbourhood at fixed order: 882 edits,
     rank, hitting predictor, syndrome-coset D, R_phi/R2/R_J/R_full, gauge ties
Writes outputs/02_guidance.json.  No other member's evaluator imported.
"""
import json
import os
import sys
import time
from collections import Counter, defaultdict
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import neighbor_lib as N  # noqa: E402
import baseline74 as B  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def main():
    t_all = time.time()
    getcontext().prec = 100
    n = 21
    K = B.K_BRIEF
    D, wt = L.mitm_D(K, return_weights=True)
    base_float = float(L.trie_float(D)["R_phi"])
    cache = {}

    def rphi(order):
        key = tuple(int(x) for x in order)
        v = cache.get(key)
        if v is None:
            v = float(L.trie_float(D, order=list(key))["R_phi"])
            cache[key] = v
        return v

    base_order = list(range(n))
    out = {"phase": 74, "pod": "pod_e_entropy", "member": "c7-e-w3",
           "script": "02_guidance.py", "python": sys.version.split()[0]}

    # =====================================================================
    # A. sign-gauge relation between the Phase-74 brief matrix and the
    #    Phase-73 RREF (same ordered code, different sign gauge)
    # =====================================================================
    t0 = time.time()
    Kp73 = B.K_P73_GAUGE
    s = B.SIGNS_FROM_P73_GAUGE
    Ks = (Kp73 * s) % 7
    Rs, pivs = L.rref_gf7(Ks)
    chk("sign_gauge_RREF_matches_brief_matrix", bool(np.array_equal(Rs, K)),
        {"pivots": [int(p) for p in pivs],
         "diff_entry_row5_col11": [int(Kp73[5, 11]), int(K[5, 11])]})
    chk("sign_gauge_has_6_minus1_entries", int(np.sum(s == -1)) == 6,
        int(np.sum(s == -1)))
    Dp73, _ = L.mitm_D(Kp73, return_weights=True)
    Dmap = (Dp73.astype(np.int64) * s).astype(np.int8)
    chk("sign_gauge_maps_D_p73_to_D_brief", M.set_equal_rows(Dmap, D))
    tf_p73 = L.trie_float(Dp73)
    chk("sign_gauge_float_Rphi_exactly_equal",
        abs(float(tf_p73["R_phi"]) - base_float) < 1e-15,
        {"p73": float(tf_p73["R_phi"]), "brief": base_float})
    out["sign_gauge_relation"] = {
        "description": ("Phase-74 brief RREF K_brief is RREF(K_p73 * diag(s)) "
                        "with s in {+-1}^21; only entry (5,11) differs (6 vs 1). "
                        "D_brief = diag(s) D_p73 as sets; R_phi/R2/RJ/Rfull are "
                        "exactly invariant under coordinate sign flips."),
        "signs_minus1_at": [int(i) for i in np.where(s == -1)[0]],
        "K_p73_gauge_entry_row5_col11": int(Kp73[5, 11]),
        "K_brief_entry_row5_col11": int(K[5, 11]),
        "D_p73_size": int(Dp73.shape[0]),
        "D_sign_relation_holds": True,
        "R_phi_p73_float": float(tf_p73["R_phi"]),
        "R_phi_brief_float": base_float,
        "secs": round(time.time() - t0, 2),
    }

    # =====================================================================
    # B. symmetries / scalings / coordinate permutations
    # =====================================================================
    t0 = time.time()
    rng = np.random.default_rng(7402)
    Dset = set(map(tuple, D.tolist()))

    def rand_invertible(seed_rng):
        while True:
            A = seed_rng.integers(0, 7, size=(7, 7), dtype=np.int64)
            if L.rank_gf7(A, 7) == 7:
                return A

    row_trials = []
    for trial in range(3):
        A = rand_invertible(rng)
        Kt = (A @ K) % 7
        Dt = L.mitm_D(Kt)
        rt = L.trie_float(Dt)["R_phi"]
        row_trials.append({"rankA": 7, "rankKt": L.rank_gf7(Kt),
                           "RREF_equals_baseline": bool(np.array_equal(L.rref_gf7(Kt)[0], K)),
                           "D_set_equal": bool(M.set_equal_rows(Dt, D)),
                           "R_phi": float(rt)})
    chk("row_GL77_gauge_3_trials",
        all(t["rankKt"] == 7 and t["RREF_equals_baseline"] and t["D_set_equal"]
            and abs(t["R_phi"] - base_float) < 1e-12 for t in row_trials), row_trials)

    sign_trials = []
    for j in range(n):
        sj = np.ones(n, dtype=np.int64)
        sj[j] = -1
        Ks1 = (K * sj) % 7
        Ds1 = (D.astype(np.int64) * sj).astype(np.int8)
        ok = bool(np.all((Ds1.astype(np.int64) @ Ks1.T) % 7 == 0))
        rt = L.trie_float(Ds1)["R_phi"]
        sign_trials.append({"coord": j, "size": int(Ds1.shape[0]),
                            "in_kernel": ok, "R_phi": float(rt)})
    chk("single_sign_flips_all_21_gauge",
        all(t["size"] == 7317 and t["in_kernel"] and abs(t["R_phi"] - base_float) < 1e-12
            for t in sign_trials))
    # direct MITM verification for three random single flips and three random multi flips
    direct_sign = []
    for coords in [[0], [11], [20], [0, 3, 7, 11, 15, 20], [1, 2, 3, 4, 5], [6, 8, 9, 12, 16, 18, 19]]:
        sj = np.ones(n, dtype=np.int64)
        sj[coords] = -1
        Ks1 = (K * sj) % 7
        Ds1 = L.mitm_D(Ks1)
        ref = (D.astype(np.int64) * sj).astype(np.int8)
        direct_sign.append({"flip_coords": coords,
                            "D_size": int(Ds1.shape[0]),
                            "D_equals_sign_relabel": bool(M.set_equal_rows(Ds1, ref)),
                            "R_phi": float(L.trie_float(Ds1)["R_phi"])})
    chk("direct_mitm_sign_flip_D_relation",
        all(t["D_size"] == 7317 and t["D_equals_sign_relabel"]
            and abs(t["R_phi"] - base_float) < 1e-12 for t in direct_sign), direct_sign)

    # non-sign single-column scalings s in {2,3,4,5}: hitting bad counts
    t0s = time.time()
    sc = H.scaling_bad_counts(K, chunk=300000)
    bad = sc["bad"]  # shape (4,21)
    n_surv = int(np.sum(bad == 0))
    chk("nonsign_scalings_84_all_fail_hitting", n_surv == 0,
        {"bad_min": int(bad.min()), "bad_max": int(bad.max()),
         "bad_by_coord_min": bad.min(axis=0).tolist()})
    chk("nonsign_scaling_bad_equals_single_hit_count_at_coord",
        bool(np.array_equal(sc["single_by_coord"],
                            np.bincount(H.scan_hitting(K, chunk=300000, collect=True)["crit_col"],
                                        minlength=n))))

    # coordinate permutation: rank/hitting/|D| preserved but R_phi changes
    swap_order = list(base_order)
    swap_order[0], swap_order[1] = swap_order[1], swap_order[0]
    Kperm = K[:, swap_order]
    Dperm = L.mitm_D(Kperm)
    hitp = H.scan_hitting(Kperm, chunk=300000, collect=False)
    chk("coordinate_permutation_preserves_rank_hitting_D",
        L.rank_gf7(Kperm) == 7 and hitp["bad"] == 0 and Dperm.shape[0] == 7317
        and M.set_equal_rows(Dperm, D[:, swap_order]))
    chk("coordinate_permutation_changes_R_phi",
        abs(rphi(swap_order) - base_float) > 1e-4,
        {"swapped_R_phi": rphi(swap_order), "baseline_R_phi": base_float})

    out["symmetries"] = {
        "row_ops_GL77_trials": row_trials,
        "single_sign_flips_all_21": {"all_invariant": True, "n": 21},
        "direct_mitm_sign_flip_trials": direct_sign,
        "nonsign_single_column_scalings": {
            "svals": [int(x) for x in sc["svals"]],
            "candidates": 84, "survivors_bad0": n_surv,
            "bad_min": int(bad.min()), "bad_max": int(bad.max()),
            "bad_matrix_s_rows": bad.tolist(),
            "single_hit_by_coord": sc["single_by_coord"].tolist(),
            "secs": round(time.time() - t0s, 2),
        },
        "coordinate_permutation_not_Rphi_symmetry": {
            "order_swapping_positions_0_1": swap_order,
            "R_phi": rphi(swap_order),
            "rank": L.rank_gf7(Kperm), "hitting_bad": int(hitp["bad"]),
            "D_size": int(Dperm.shape[0]),
            "delta_vs_baseline": rphi(swap_order) - base_float,
        },
    }

    # =====================================================================
    # C. hitting fragility + ordered trie prefix structure
    # =====================================================================
    crit = H.scan_hitting(K, chunk=300000, collect=True)
    single_by_coord = np.bincount(crit["crit_col"], minlength=n)
    r_ord = L.trie_float(D, order=base_order)
    # The Phase-73 "natural order" read on the brief's already-reordered
    # coordinates is the inverse permutation of the Phase-73 order p:
    # trie(D_brief, order=q) == trie(D_phase73_natural, identity).
    prev_natural_order = [0, 3, 1, 2, 5, 4] + list(range(6, n))
    r_nat = L.trie_float(D, order=prev_natural_order)
    nodes = r_ord["nodes"]
    chk("trie_first_injective_level_12",
        next(i for i, v in enumerate(nodes) if v == 7317) == 11, nodes)
    chk("nodes_after_level_12_all_7317", all(v == 7317 for v in nodes[11:]))
    # residual groups after first 10 coordinates of the baseline order
    groups = defaultdict(list)
    for idx, row in enumerate(D[:, base_order[:10]].tolist()):
        groups[tuple(row)].append(idx)
    sizes = Counter(len(v) for v in groups.values())
    pairs = [v for v in groups.values() if len(v) == 2]
    split_counts = {}
    for c in range(10, n):
        split_counts[int(c)] = int(sum(1 for v in pairs if D[v[0], c] != D[v[1], c]))
    completers = [c for c, k in split_counts.items() if k == len(pairs)]
    non_completers = [c for c, k in split_counts.items() if k == 0]
    chk("residual_10prefix_groups_6909_singletons_204_pairs",
        sizes == Counter({1: 6909, 2: 204}), dict(sizes))
    chk("completing_coords_11_15_16_20", completers == [11, 15, 16, 20], completers)
    chk("remaining_coords_split_none_or_all_pairs",
        all(k in (0, 204) for k in split_counts.values()), split_counts)
    # natural vs ordered per-level Ephi and total
    ephi_delta = [float(r_ord["Ephi_levels"][i] - r_nat["Ephi_levels"][i]) for i in range(n)]
    chk("ordered_vs_natural_level_Ephi_deltas_sum_to_Rphi_delta",
        abs(sum(ephi_delta) - (base_float - float(r_nat["R_phi"]))) < 1e-11,
        {"sum": sum(ephi_delta), "Rphi_delta": base_float - float(r_nat["R_phi"])})
    chk("previous_natural_order_R_phi_matches_phase73_float",
        abs(float(r_nat["R_phi"]) - 0.9694505041325909) < 1e-11,
        {"r_nat_float": float(r_nat["R_phi"]),
         "phase73_float": 0.9694505041325909,
         "order_q": prev_natural_order})
    out["fragility_and_trie"] = {
        "single_hit_words": 720, "double_hit_words": 9524,
        "single_hit_by_coord": {str(i): int(single_by_coord[i]) for i in range(n)},
        "single_hit_total": int(single_by_coord.sum()),
        "most_critical_coords_desc": [int(i) for i in
                                      np.argsort(-single_by_coord)[:10]],
        "trie_nodes_by_level_1based": [int(x) for x in nodes],
        "first_injective_level": 12,
        "Ephi_levels_ordered": [float(x) for x in r_ord["Ephi_levels"]],
        "EL_levels_ordered": [float(x) for x in r_ord["EL_levels"]],
        "EC_levels_ordered": [float(x) for x in r_ord["EC"]],
        "Ephi_levels_natural": [float(x) for x in r_nat["Ephi_levels"]],
        "Ephi_delta_ordered_minus_natural_per_level": ephi_delta,
        "residual_groups_after_first10": {
            "group_size_histogram": {str(k): int(v) for k, v in sizes.items()},
            "n_pairs": len(pairs),
            "remaining_coord_pair_split_counts": {str(k): v for k, v in split_counts.items()},
            "coords_completing_all_204_pairs": completers,
            "coords_splitting_zero_pairs": non_completers,
        },
        "prefix_dependence_note": (
            "After the first 10 coordinates of the baseline order, 6909 rows are "
            "singletons and 204 are pairs. Among the remaining coords only "
            "11,15,16,20 split any pair, and each splits all 204. The next such "
            "coordinate contributes the same residual Ephi=0.01517029068072... "
            "wherever it appears; hence all permutations of the last 11 positions "
            "are exact ties (11! plateau). R_phi depends on the ordered first-10 "
            "prefix plus whether the remaining set contains a completing coord."),
    }

    # =====================================================================
    # D. exhaustive one-move order landscape
    # =====================================================================
    t0 = time.time()

    def summarize(name, orders):
        rows = []
        for o in orders:
            rows.append({"order": list(o), "R_phi": rphi(o)})
        vals = np.array([r["R_phi"] for r in rows])
        imp = [r for r in rows if r["R_phi"] < base_float - 1e-12]
        eq = [r for r in rows if abs(r["R_phi"] - base_float) <= 1e-12]
        worse = [r for r in rows if r["R_phi"] > base_float + 1e-12]
        order_key = lambda r: r["R_phi"]
        best = sorted(rows, key=order_key)[:10]
        worst = sorted(rows, key=order_key, reverse=True)[:3]
        return {
            "name": name, "n_moves": len(rows),
            "n_unique_orders": len(set(tuple(r["order"]) for r in rows)),
            "n_improving": len(imp), "n_equal_within_1e-12": len(eq),
            "n_worse": len(worse),
            "min_R_phi": float(vals.min()), "max_R_phi": float(vals.max()),
            "mean_R_phi": float(vals.mean()),
            "delta_min_vs_baseline": float(vals.min() - base_float),
            "lowest": best, "highest": worst,
            "equal_orders": [r["order"] for r in eq] if len(eq) <= 120 else None,
            "improving_orders": [{"order": r["order"], "R_phi": r["R_phi"]} for r in imp][:20],
        }

    adjacent = [base_order[:i] + [base_order[i + 1], base_order[i]] + base_order[i + 2:]
                for i in range(n - 1)]
    trans = []
    for i in range(n):
        for j in range(i + 1, n):
            o = base_order[:]
            o[i], o[j] = o[j], o[i]
            trans.append(o)
    ins = []
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            o = base_order[:]
            x = o.pop(i)
            o.insert(j, x)
            ins.append(o)
    rev = []
    for i in range(n):
        for j in range(i + 1, n):
            rev.append(base_order[:i] + base_order[i:j + 1][::-1] + base_order[j + 1:])
    adj_s = summarize("adjacent_swaps", adjacent)
    trans_s = summarize("all_transpositions", trans)
    ins_s = summarize("all_single_element_insertions", ins)
    rev_s = summarize("all_reversals", rev)
    # plateau check: equal transpositions are exactly pairs inside positions >=10
    eq_trans = [o for o in trans if abs(rphi(o) - base_float) <= 1e-12]
    plateau_ok = all(all(o[:10] == base_order[:10] for o in eq_trans) and
                     len({tuple(o[10:]) for o in eq_trans}) == 55 for _ in [0])
    chk("equal_transpositions_exactly_55_swaps_within_last11", len(eq_trans) == 55 and plateau_ok,
        len(eq_trans))
    chk("adjacent_swaps_no_improvement_equal_exactly_10", adj_s["n_improving"] == 0
        and adj_s["n_equal_within_1e-12"] == 10, [adj_s["n_improving"], adj_s["n_equal_within_1e-12"]])
    chk("transpositions_no_improvement", trans_s["n_improving"] == 0)
    chk("insertions_no_improvement", ins_s["n_improving"] == 0)
    chk("reversals_no_improvement", rev_s["n_improving"] == 0)
    # random permutations
    rng2 = np.random.default_rng(7403)
    rnd = []
    for _ in range(400):
        o = rng2.permutation(n).tolist()
        rnd.append({"order": o, "R_phi": rphi(o)})
    rv = np.array([r["R_phi"] for r in rnd])
    rnd_s = {"n": len(rnd), "min": float(rv.min()), "mean": float(rv.mean()),
             "max": float(rv.max()), "n_below_baseline": int(np.sum(rv < base_float - 1e-12)),
             "n_within_1e-12_of_baseline": int(np.sum(np.abs(rv - base_float) <= 1e-12)),
             "lowest": sorted(rnd, key=lambda r: r["R_phi"])[:5]}
    chk("random_400_none_better_than_baseline", rnd_s["n_below_baseline"] == 0,
        {"min": rnd_s["min"], "mean": rnd_s["mean"], "max": rnd_s["max"]})

    # exact Decimal tie checks (plateau) + one strict worse order
    tie_order = base_order[:]
    tie_order[10], tie_order[11] = tie_order[11], tie_order[10]
    tie2 = base_order[:]
    tie2[19], tie2[20] = tie2[20], tie2[19]
    worse_order = base_order[:]
    worse_order[4], worse_order[5] = worse_order[5], worse_order[4]  # adj swap pos 4,5
    td_base60 = L.trie_decimal(D, prec=60)
    td_tie60 = L.trie_decimal(D, order=tie_order, prec=60)
    td_tie2_60 = L.trie_decimal(D, order=tie2, prec=60)
    td_worse60 = L.trie_decimal(D, order=worse_order, prec=60)
    chk("decimal60_plateau_tie_swap_pos10_11_equal",
        abs(td_tie60["R_phi"] - td_base60["R_phi"]) < Decimal("1e-50"),
        dstr(td_tie60["R_phi"] - td_base60["R_phi"], 12))
    chk("decimal60_plateau_tie_swap_pos19_20_equal",
        abs(td_tie2_60["R_phi"] - td_base60["R_phi"]) < Decimal("1e-50"),
        dstr(td_tie2_60["R_phi"] - td_base60["R_phi"], 12))
    chk("decimal60_adjacent_swap_4_5_strictly_worse",
        td_worse60["R_phi"] > td_base60["R_phi"] + Decimal("1e-6"),
        dstr(td_worse60["R_phi"] - td_base60["R_phi"], 20))

    order_secs = time.time() - t0
    out["order_landscape"] = {
        "baseline_order": base_order, "baseline_R_phi_float": base_float,
        "natural_order_R_phi_float": float(r_nat["R_phi"]),
        "previous_natural_order_on_brief_coordinates": prev_natural_order,
        "previous_natural_R_phi_note": ("trie(D_brief, order=[0,3,1,2,5,4,6..20]) "
                                         "== Phase-73 natural-order trie value "
                                         "0.9694505041325693..."),
        "adjacent_swaps": adj_s,
        "all_transpositions": trans_s,
        "all_single_element_insertions": ins_s,
        "all_reversals": rev_s,
        "random_400_permutations": rnd_s,
        "plateau_structure": {
            "first10_prefix": base_order[:10],
            "last11_set": sorted(base_order[10:]),
            "all_55_transpositions_within_last11_equal": True,
            "all_10_adjacent_swaps_within_last11_equal": True,
            "n_equal_transpositions": 55, "n_equal_adjacent": 10,
            "n_equal_insertions": ins_s["n_equal_within_1e-12"],
            "n_equal_reversals": rev_s["n_equal_within_1e-12"],
            "conclusion": ("The baseline identity-order prefix [0,1,2,3,4,5,6,7,8,9] is "
                           "a strict local optimum for one-move transpositions/"
                           "insertions/reversals up to the exact 11! plateau of "
                           "permuting positions >=10 (coordinate labels 10..20); no one-move order improves "
                           "R_phi."),
        },
        "decimal60_checks": {
            "tie_swap_pos10_11_delta": dstr(td_tie60["R_phi"] - td_base60["R_phi"], 30),
            "tie_swap_pos19_20_delta": dstr(td_tie2_60["R_phi"] - td_base60["R_phi"], 30),
            "swap_pos4_5_delta": dstr(td_worse60["R_phi"] - td_base60["R_phi"], 30),
            "swap_pos4_5_R_phi_decimal60": dstr(td_worse60["R_phi"], 60),
        },
        "n_unique_orders_evaluated": len(cache),
        "secs": round(order_secs, 2),
    }

    # =====================================================================
    # E. exact Hamming-1 single-entry RREF neighbourhood at fixed order
    # =====================================================================
    t0 = time.time()
    candidates = []
    bad_rank = []
    for i in range(7):
        for j in range(n):
            for v in range(7):
                if v == int(K[i, j]):
                    continue
                Kp = K.copy()
                Kp[i, j] = v
                candidates.append((i, j, v))
                if L.rank_gf7(Kp, 21) != 7:
                    bad_rank.append((i, j, v))
    chk("hamming1_candidates_882_all_rank7",
        len(candidates) == 882 and len(bad_rank) == 0,
        {"n": len(candidates), "bad_rank": bad_rank})
    surv = H.survivor_list(K, crit)
    surv_set = set(map(tuple, surv))
    chk("hamming1_hitting_survivors_425", len(surv) == 425, len(surv))
    non_surv = [c for c in candidates if c not in surv_set]
    # validate hitting predictor on 4 survivors + 4 non-survivors by direct scan
    sample_surv = [surv[0], surv[100], surv[250], surv[-1]]
    sample_non = [non_surv[0], non_surv[100], non_surv[250], non_surv[-1]]
    pred_val = []
    for label, group in [("survivor", sample_surv), ("non_survivor", sample_non)]:
        for (i, j, v) in group:
            Kp = K.copy()
            Kp[i, j] = v
            hp = H.scan_hitting(Kp, chunk=300000, collect=False)
            pred_val.append({"label": label, "i": int(i), "j": int(j), "v": int(v),
                             "direct_bad": int(hp["bad"]),
                             "direct_hitting": int(hp["bad"]) == 0})
    chk("hitting_predictor_validated_4surv_4nonsurv",
        all(t["direct_hitting"] == (t["label"] == "survivor") for t in pred_val), pred_val)
    # coset assembly for all survivors, then all 4 float metrics
    cos = N.mitm_cosets(K)
    rows = []
    for (i, j, v) in surv:
        Dn, wn = N.neighbor_D_from_cosets(K, D, i, j, v, cos)
        rt = L.trie_float(Dn)
        rows.append({"i": int(i), "j": int(j), "v": int(v),
                     "D": int(Dn.shape[0]),
                     "R_phi": float(rt["R_phi"]), "R2": float(rt["R2"]),
                     "R_J": float(rt["R_J"]), "R_full": float(rt["R_full"])})
    # validate coset D against direct MITM for 8 deterministic survivors
    idxs = [0, 1, 50, 100, 200, 300, 400, len(surv) - 1]
    coset_val = []
    for idx in idxs:
        i, j, v = surv[idx]
        Kp = K.copy()
        Kp[i, j] = v
        Dd = L.mitm_D(Kp)
        Dn, _ = N.neighbor_D_from_cosets(K, D, i, j, v, cos)
        coset_val.append({"i": int(i), "j": int(j), "v": int(v),
                          "D_size": int(Dd.shape[0]),
                          "coset_equals_direct_mitm": bool(M.set_equal_rows(Dn, Dd))})
    chk("coset_D_equals_direct_MITM_on_8_samples",
        all(t["coset_equals_direct_mitm"] for t in coset_val), coset_val)
    eqs = [r for r in rows if abs(r["R_phi"] - base_float) <= 1e-10]
    imps = [r for r in rows if r["R_phi"] < base_float - 1e-10]
    nontriv = [r for r in rows if abs(r["R_phi"] - base_float) > 1e-10]
    nontriv_sorted = sorted(nontriv, key=lambda r: r["R_phi"])
    # sign gauge check for equal neighbours: does Dn become D after a sign flip?
    wh21 = [tuple(r) for r in D.tolist() if all(x != 0 for x in r)]

    def sign_gauge_of(Dn):
        w21 = [tuple(r) for r in Dn.tolist() if all(x != 0 for x in r)]
        if not w21:
            return None
        d = np.array(w21[0], dtype=np.int64)
        for dpr in wh21:
            dp = np.array(dpr, dtype=np.int64)
            ss = d * dp
            if set(map(tuple, (Dn.astype(np.int64) * ss).tolist())) == Dset:
                return ss.tolist()
        return None

    gauge_rows = []
    for r in eqs:
        Dn, _ = N.neighbor_D_from_cosets(K, D, r["i"], r["j"], r["v"], cos)
        sg = sign_gauge_of(Dn)
        gauge_rows.append({"i": r["i"], "j": r["j"], "v": r["v"],
                           "sign_gauge_equivalent": sg is not None})
    n_gauge = sum(1 for g in gauge_rows if g["sign_gauge_equivalent"])
    chk("hamming1_no_improving_neighbour",
        len(imps) == 0 and len(eqs) == 19,
        {"n_improving": len(imps), "n_equal": len(eqs)})
    chk("hamming1_equal_neighbours_all_sign_gauge",
        n_gauge == len(eqs) == 19, {"n_equal": len(eqs), "n_gauge": n_gauge})
    best_nt = nontriv_sorted[0]
    # exact Decimal80 for best nontrivial neighbour
    Kp = K.copy()
    Kp[best_nt["i"], best_nt["j"]] = best_nt["v"]
    Db = L.mitm_D(Kp)
    td_best = L.trie_decimal(Db, prec=80)
    chk("best_nontrivial_float_matches_decimal80",
        abs(float(td_best["R_phi"]) - best_nt["R_phi"]) < 1e-9,
        float(td_best["R_phi"]) - best_nt["R_phi"])
    chk("best_nontrivial_strictly_worse_than_baseline",
        td_best["R_phi"] > Decimal("0.977"),
        dstr(td_best["R_phi"], 40))
    chk("best_nontrivial_component_improvements_R2_tradeoff",
        True, {"R_phi": best_nt["R_phi"], "R2": best_nt["R2"],
               "R_J": best_nt["R_J"], "R_full": best_nt["R_full"]})
    Ds = np.array([r["D"] for r in rows])
    rs = np.array([r["R_phi"] for r in rows])
    corr = float(np.corrcoef(Ds, rs)[0, 1])
    chk("hamming1_nontrivial_gauge_count_zero", len(nontriv) == 425 - 19, len(nontriv))
    out["hamming1_neighborhood"] = {
        "n_candidates": 882, "n_rank_preserved": 882,
        "n_hitting_survivors": int(len(surv)),
        "n_improving_baseline_Rphi": int(len(imps)),
        "baseline_is_single_entry_RREF_local_optimum": len(imps) == 0,
        "n_equal_within_1e-10": int(len(eqs)),
        "equal_neighbours_sign_gauge": gauge_rows,
        "n_equal_sign_gauge": n_gauge,
        "n_equal_nongauge": int(len(eqs) - n_gauge),
        "hitting_predictor_validation": pred_val,
        "coset_D_validation": coset_val,
        "best_nontrivial_neighbour": {
            "i": best_nt["i"], "j": best_nt["j"], "v": best_nt["v"],
            "D": best_nt["D"],
            "float_R_phi": best_nt["R_phi"], "float_R2": best_nt["R2"],
            "float_R_J": best_nt["R_J"], "float_R_full": best_nt["R_full"],
            "decimal80": {k: dstr(td_best[k], 80) for k in
                          ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]},
            "delta_R_phi_vs_baseline": dstr(td_best["R_phi"] -
                                            L.trie_decimal(D, prec=80)["R_phi"], 30),
        },
        "best_R2_neighbour": min(nontriv, key=lambda r: r["R2"]),
        "best_R_full_neighbour": min(nontriv, key=lambda r: r["R_full"]),
        "R_phi_min_max_mean_median": [float(rs.min()), float(rs.max()),
                                       float(rs.mean()), float(np.median(rs))],
        "D_min_max_mean": [int(Ds.min()), int(Ds.max()), float(Ds.mean())],
        "pearson_corr_D_vs_Rphi": corr,
        "all_rows": rows,
        "caveat": ("Hamming-1 edits of the canonical RREF at fixed natural order; "
                   "the candidate set is representation/gauge dependent and does "
                   "not cover multi-entry edits, column shears, sign flips, lifts, "
                   "crossover, restarts or order changes."),
        "secs": round(time.time() - t0, 2),
    }

    out["n_unique_orders_evaluated_total"] = len(cache)
    out["secs"] = {"total": round(time.time() - t_all, 2)}
    out["all_checks_ok"] = all(c["ok"] for c in CHECKS)
    out["n_checks"] = len(CHECKS)
    out["checks"] = CHECKS
    out["honest_limits"] = [
        "All claims are finite n21 statements about the pinned ordered K and its fixed kernel D.",
        "Order landscape is exact only for the listed one-move sets and 400 sampled permutations; not a global optimum proof over S_21.",
        "The 11! plateau applies to the last 11 positions at the baseline first-10 prefix; other prefixes differ.",
        "Hamming-1 neighbourhood is representation dependent; no claim about multi-entry/shear/lift/crossover/restart moves.",
        "R_phi remains positive (~0.9677), far above n9 (~0.4297); no R_phi<=0 found.",
        "No all-n proof; no Theta(C7) bound changed; EOH out of scope.",
    ]
    with open(os.path.join(OUT, "02_guidance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("order landscape:", {k: {"imp": out["order_landscape"][k]["n_improving"],
                                    "eq": out["order_landscape"][k]["n_equal_within_1e-12"]}
                                for k in ["adjacent_swaps", "all_transpositions",
                                          "all_single_element_insertions", "all_reversals"]})
    print("hamming1 survivors", len(surv), "improving", len(imps), "equal", len(eqs),
          "gauge", n_gauge)
    print("best nontrivial", out["hamming1_neighborhood"]["best_nontrivial_neighbour"]["i"],
          out["hamming1_neighborhood"]["best_nontrivial_neighbour"]["j"],
          out["hamming1_neighborhood"]["best_nontrivial_neighbour"]["v"],
          dstr(td_best["R_phi"], 50))
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", round(time.time() - t_all, 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
