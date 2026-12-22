#!/usr/bin/env python3
"""Phase 76 c7-e-w3: theory, symmetry, order-landscape and Hamming-1 guidance
for the ordered n21 D7633 baseline (K = Phase-74 final record).

Sections:
  A. exact gauge symmetries (row GL(7,7), column sign flips), non-sign column
     scalings (all 84 fail hitting), coordinate permutations (not an R_phi gauge)
  B. hitting fragility and ordered-trie prefix / plateau structure
  C. exhaustive one-move order landscape around identity order: adjacent
     swaps, all transpositions, all single-element insertions, all reversals
     + 400 random permutations; exact Decimal ties on the plateau
  D. exact Hamming-1 single-entry RREF neighbourhood at fixed order: all 882
     edits, rank, hitting predictor, syndrome-coset D, R_phi/R2/R_J/R_full,
     gauge ties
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
import baseline76 as B  # noqa: E402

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
    m = int(D.shape[0])
    base_order = list(range(n))
    tf_base = L.trie_float(D)
    base_float = float(tf_base["R_phi"])
    tf_base_dec = L.trie_decimal(D, prec=80)
    cache = {}

    def rphi(order):
        key = tuple(int(x) for x in order)
        v = cache.get(key)
        if v is None:
            v = float(L.trie_float(D, order=list(key))["R_phi"])
            cache[key] = v
        return v

    out = {"phase": 76, "pod": "pod_e_entropy", "member": "c7-e-w3",
           "script": "02_guidance.py", "python": sys.version.split()[0],
           "baseline": {"K_RREF": K.tolist(), "D_size": m, "order": base_order,
                        "R_phi_float": base_float,
                        "R_phi_decimal80": dstr(tf_base_dec["R_phi"], 80)}}

    # =====================================================================
    # A. symmetries / scalings / coordinate permutations
    # =====================================================================
    t0 = time.time()
    rng = np.random.default_rng(7602)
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
        all(t["size"] == m and t["in_kernel"] and abs(t["R_phi"] - base_float) < 1e-12
            for t in sign_trials))
    direct_sign = []
    for coords in [[0], [11], [20], [0, 3, 7, 11, 15, 20], [1, 2, 3, 4, 5],
                   [6, 8, 9, 12, 16, 18, 19]]:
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
        all(t["D_size"] == m and t["D_equals_sign_relabel"]
            and abs(t["R_phi"] - base_float) < 1e-12 for t in direct_sign), direct_sign)

    t0s = time.time()
    sc = H.scaling_bad_counts(K, chunk=300000)
    bad = sc["bad"]  # shape (4,21)
    n_surv = int(np.sum(bad == 0))
    chk("nonsign_scalings_84_all_fail_hitting", n_surv == 0,
        {"bad_min": int(bad.min()), "bad_max": int(bad.max()),
         "bad_by_coord_min": bad.min(axis=0).tolist()})
    crit = H.scan_hitting(K, chunk=300000, collect=True)
    chk("nonsign_scaling_bad_equals_single_hit_count_at_coord",
        bool(np.array_equal(sc["single_by_coord"],
                            np.bincount(crit["crit_col"], minlength=n))))

    swap_order = list(base_order)
    swap_order[0], swap_order[1] = swap_order[1], swap_order[0]
    Kperm = K[:, swap_order]
    Dperm = L.mitm_D(Kperm)
    hitp = H.scan_hitting(Kperm, chunk=300000, collect=False)
    chk("coordinate_permutation_preserves_rank_hitting_D",
        L.rank_gf7(Kperm) == 7 and hitp["bad"] == 0 and Dperm.shape[0] == m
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
        "secs": round(time.time() - t0, 2),
    }

    # =====================================================================
    # B. hitting fragility + ordered trie prefix / plateau structure
    # =====================================================================
    t0 = time.time()
    single_by_coord = np.bincount(crit["crit_col"], minlength=n)
    r_ord = tf_base
    nodes = r_ord["nodes"]
    first_inj_idx = next(i for i, v in enumerate(nodes) if v == m)
    first_inj_level = first_inj_idx + 1
    chk("trie_becomes_injective_then_constant",
        all(v == m for v in nodes[first_inj_idx:]) and nodes[first_inj_idx - 1] < m,
        nodes)
    chk("trie_first_injective_level_11", first_inj_level == 11, first_inj_level)
    # groups after the first 10 coordinates (positions 0..9)
    prefix_len = first_inj_level - 1  # 10
    groups = defaultdict(list)
    for idx, row in enumerate(D[:, base_order[:prefix_len]].tolist()):
        groups[tuple(row)].append(idx)
    sizes = Counter(len(v) for v in groups.values())
    multi = [v for v in groups.values() if len(v) > 1]
    split_counts = {}
    for c in range(prefix_len, n):
        split_counts[int(c)] = int(sum(1 for v in multi
                                       if len({int(D[i, c]) for i in v}) > 1))
    largest_groups = sorted(multi, key=len, reverse=True)[:3]
    # exact plateau check in the order landscape is done in section C; here
    # record the structural criterion: permutations of positions >= first_inj_level
    # (the last n - first_inj_idx = 10 positions) never change the level <= 11
    # partition, hence are exact ties.
    t_trie = time.time() - t0
    chk("residual_groups_after_first10_nonempty_and_all_split_by_coord_10",
        sizes.get(1, 0) > 0 and len(multi) > 0 and split_counts[prefix_len] == len(multi),
        {"group_sizes": dict(sizes), "n_multi": len(multi),
         "coord10_splits": split_counts[prefix_len]})
    chk("coords_11_to_20_do_not_split_all_groups",
        all(split_counts[c] < len(multi) for c in range(prefix_len + 1, n)),
        {c: split_counts[c] for c in range(prefix_len + 1, n)})
    out["fragility_and_trie"] = {
        "single_hit_words": int(crit["hit_hist"][1]),
        "double_hit_words": int(crit["hit_hist"][2]),
        "single_hit_by_coord": {str(i): int(single_by_coord[i]) for i in range(n)},
        "single_hit_total": int(single_by_coord.sum()),
        "most_critical_coords_desc": [int(i) for i in
                                      np.argsort(-single_by_coord)[:10]],
        "single_hit_by_coord_most_critical": [int(i) for i in
                                              np.argsort(-single_by_coord)[:10]],
        "trie_nodes_by_level_1based": [int(x) for x in nodes],
        "first_injective_level": int(first_inj_level),
        "Ephi_levels_ordered": [float(x) for x in r_ord["Ephi_levels"]],
        "EL_levels_ordered": [float(x) for x in r_ord["EL_levels"]],
        "EC_levels_ordered": [float(x) for x in r_ord["EC"]],
        "residual_groups_after_first10": {
            "group_size_histogram": {str(k): int(v) for k, v in sizes.items()},
            "n_multi_row_groups": len(multi),
            "remaining_coord_group_split_counts": {str(k): v for k, v in split_counts.items()},
            "largest_groups_examples": [{"size": len(v), "indices": v}
                                        for v in largest_groups],
        },
        "plateau_structure_note": (
            "After the first 10 coordinates (positions 0..9), D splits into "
            "5629 singletons, 954 pairs and 32 triples. Coordinate 10 splits "
            "ALL 986 multi-row groups (level 11 is injective: 7633 nodes). "
            "Coordinates 11..20 split only subsets of groups. Hence any "
            "permutation of the last 10 positions (11..20) leaves the first 11 "
            "trie levels unchanged and is an EXACT tie for R_phi/R2/R_J/R_full; "
            "position 10 is a strict completing slot at the fixed first-10 "
            "prefix. This explains the 10! tie plateau observed in section C."),
        "secs": round(t_trie, 2),
    }

    # =====================================================================
    # C. exhaustive one-move order landscape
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
        best = sorted(rows, key=lambda r: r["R_phi"])[:10]
        worst = sorted(rows, key=lambda r: r["R_phi"], reverse=True)[:3]
        return {
            "name": name, "n_moves": len(rows),
            "n_unique_orders": len(set(tuple(r["order"]) for r in rows)),
            "n_improving": len(imp), "n_equal_within_1e-12": len(eq),
            "n_worse": len(worse),
            "min_R_phi": float(vals.min()), "max_R_phi": float(vals.max()),
            "mean_R_phi": float(vals.mean()),
            "delta_min_vs_baseline": float(vals.min() - base_float),
            "lowest": best, "highest": worst,
            "equal_orders": [r["order"] for r in eq] if len(eq) <= 150 else None,
            "improving_orders": [{"order": r["order"], "R_phi": r["R_phi"]}
                                 for r in imp][:20],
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

    # predicted plateau: moves touching only positions >= plateau_start
    plateau_start = first_inj_level  # index 11 => positions 11..20 can be permuted
    eq_trans_pairs = set()
    for i in range(n):
        for j in range(i + 1, n):
            o = base_order[:]
            o[i], o[j] = o[j], o[i]
            if abs(rphi(o) - base_float) <= 1e-12:
                eq_trans_pairs.add((i, j))
    expected_pairs = {(i, j) for i in range(plateau_start, n)
                      for j in range(i + 1, n)}
    plateau_ok = eq_trans_pairs == expected_pairs
    n_exp_pairs = len(expected_pairs)
    chk("equal_transpositions_exactly_swaps_within_last10",
        plateau_ok and len(eq_trans_pairs) == n_exp_pairs == 45,
        {"n_equal": len(eq_trans_pairs), "n_expected": n_exp_pairs})
    chk("adjacent_swaps_no_improvement_equal_exactly_9",
        adj_s["n_improving"] == 0 and
        adj_s["n_equal_within_1e-12"] == n - plateau_start - 1,
        [adj_s["n_improving"], adj_s["n_equal_within_1e-12"]])
    chk("transpositions_no_improvement", trans_s["n_improving"] == 0)
    chk("insertions_no_improvement", ins_s["n_improving"] == 0)
    chk("reversals_no_improvement", rev_s["n_improving"] == 0)
    n_ins_eq_expected = (n - plateau_start) * (n - plateau_start - 1)
    n_rev_eq_expected = n_exp_pairs
    chk("insertions_equal_count_matches_plateau",
        ins_s["n_equal_within_1e-12"] == n_ins_eq_expected,
        [ins_s["n_equal_within_1e-12"], n_ins_eq_expected])
    chk("reversals_equal_count_matches_plateau",
        rev_s["n_equal_within_1e-12"] == n_rev_eq_expected,
        [rev_s["n_equal_within_1e-12"], n_rev_eq_expected])

    rng2 = np.random.default_rng(7603)
    rnd = []
    for _ in range(400):
        o = rng2.permutation(n).tolist()
        rnd.append({"order": o, "R_phi": rphi(o)})
    rv = np.array([r["R_phi"] for r in rnd])
    rnd_s = {"n": len(rnd), "min": float(rv.min()), "mean": float(rv.mean()),
             "max": float(rv.max()),
             "n_below_baseline": int(np.sum(rv < base_float - 1e-12)),
             "n_within_1e-12_of_baseline": int(np.sum(np.abs(rv - base_float) <= 1e-12)),
             "lowest": sorted(rnd, key=lambda r: r["R_phi"])[:5]}
    chk("random_400_none_better_than_baseline", rnd_s["n_below_baseline"] == 0,
        {"min": rnd_s["min"], "mean": rnd_s["mean"], "max": rnd_s["max"]})

    # exact Decimal60 tie checks: swaps inside the last-10 plateau vs crossing boundary
    tie_order = base_order[:]
    tie_order[11], tie_order[12] = tie_order[12], tie_order[11]
    tie2 = base_order[:]
    tie2[19], tie2[20] = tie2[20], tie2[19]
    worse_order = base_order[:]
    worse_order[10], worse_order[11] = worse_order[11], worse_order[10]
    td_base60 = L.trie_decimal(D, prec=60)
    td_tie60 = L.trie_decimal(D, order=tie_order, prec=60)
    td_tie2_60 = L.trie_decimal(D, order=tie2, prec=60)
    td_worse60 = L.trie_decimal(D, order=worse_order, prec=60)
    chk("decimal60_plateau_tie_swap_pos11_12_equal",
        abs(td_tie60["R_phi"] - td_base60["R_phi"]) < Decimal("1e-50"),
        dstr(td_tie60["R_phi"] - td_base60["R_phi"], 12))
    chk("decimal60_plateau_tie_swap_pos19_20_equal",
        abs(td_tie2_60["R_phi"] - td_base60["R_phi"]) < Decimal("1e-50"),
        dstr(td_tie2_60["R_phi"] - td_base60["R_phi"], 12))
    chk("decimal60_swap_pos10_11_strictly_worse",
        td_worse60["R_phi"] > td_base60["R_phi"] + Decimal("1e-6"),
        dstr(td_worse60["R_phi"] - td_base60["R_phi"], 20))

    order_secs = time.time() - t0
    out["order_landscape"] = {
        "baseline_order": base_order, "baseline_R_phi_float": base_float,
        "plateau_start_position": plateau_start,
        "adjacent_swaps": adj_s,
        "all_transpositions": trans_s,
        "all_single_element_insertions": ins_s,
        "all_reversals": rev_s,
        "random_400_permutations": rnd_s,
        "plateau_structure": {
            "first10_prefix": base_order[:prefix_len],
            "completing_position": prefix_len,
            "last10_positions_set": sorted(base_order[plateau_start:]),
            "n_equal_transpositions": len(eq_trans_pairs),
            "expected_equal_transpositions_last10": n_exp_pairs,
            "n_equal_insertions": ins_s["n_equal_within_1e-12"],
            "n_equal_reversals": rev_s["n_equal_within_1e-12"],
            "conclusion": ("Baseline identity order is a strict one-move local "
                           "optimum for transpositions/insertions/reversals up to "
                           "the exact 10! plateau of permuting positions >=11 "
                           "(coordinates 11..20); any move touching positions "
                           "0..10 strictly worsens R_phi."),
        },
        "decimal60_checks": {
            "tie_swap_pos11_12_delta": dstr(td_tie60["R_phi"] - td_base60["R_phi"], 30),
            "tie_swap_pos19_20_delta": dstr(td_tie2_60["R_phi"] - td_base60["R_phi"], 30),
            "swap_pos10_11_delta": dstr(td_worse60["R_phi"] - td_base60["R_phi"], 30),
            "swap_pos10_11_R_phi_decimal60": dstr(td_worse60["R_phi"], 60),
            "tie_swap_pos11_12_R_phi_decimal60": dstr(td_tie60["R_phi"], 60),
        },
        "n_unique_orders_evaluated": len(cache),
        "secs": round(order_secs, 2),
    }

    # =====================================================================
    # D. exact Hamming-1 single-entry RREF neighbourhood at fixed order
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
    n_surv_h1 = len(surv)
    non_surv = [c for c in candidates if c not in surv_set]
    sample_surv = [surv[0], surv[n_surv_h1 // 4], surv[n_surv_h1 // 2], surv[-1]]
    sample_non = [non_surv[0], non_surv[len(non_surv) // 4],
                  non_surv[len(non_surv) // 2], non_surv[-1]]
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
    idxs = sorted(set([0, 1, 50, 100, 200, 300, 400, len(surv) - 1]))
    idxs = [x for x in idxs if 0 <= x < len(surv)]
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
    chk("coset_D_equals_direct_MITM_on_samples",
        all(t["coset_equals_direct_mitm"] for t in coset_val), coset_val)
    eqs = [r for r in rows if abs(r["R_phi"] - base_float) <= 1e-10]
    imps = [r for r in rows if r["R_phi"] < base_float - 1e-10]
    nontriv = [r for r in rows if abs(r["R_phi"] - base_float) > 1e-10]
    nontriv_sorted = sorted(nontriv, key=lambda r: r["R_phi"])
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
        len(imps) == 0,
        {"n_improving": len(imps), "n_equal": len(eqs), "n_survivors": len(surv)})
    chk("hamming1_equal_neighbours_all_sign_gauge",
        n_gauge == len(eqs), {"n_equal": len(eqs), "n_gauge": n_gauge})
    best_nt = nontriv_sorted[0]
    Kp = K.copy()
    Kp[best_nt["i"], best_nt["j"]] = best_nt["v"]
    Db = L.mitm_D(Kp)
    td_best = L.trie_decimal(Db, prec=80)
    chk("best_nontrivial_float_matches_decimal80",
        abs(float(td_best["R_phi"]) - best_nt["R_phi"]) < 1e-9,
        float(td_best["R_phi"]) - best_nt["R_phi"])
    chk("best_nontrivial_strictly_worse_than_baseline",
        td_best["R_phi"] > tf_base_dec["R_phi"],
        dstr(td_best["R_phi"] - tf_base_dec["R_phi"], 30))
    Ds = np.array([r["D"] for r in rows])
    rs = np.array([r["R_phi"] for r in rows])
    corr = float(np.corrcoef(Ds, rs)[0, 1])
    out["hamming1_neighborhood"] = {
        "n_candidates": 882, "n_rank_preserved": 882 - len(bad_rank),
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
            "decimal80": {k: dstr(td_best[k], 80) for k in METRIC_KEYS},
            "delta_R_phi_vs_baseline": dstr(td_best["R_phi"] - tf_base_dec["R_phi"], 30),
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
        "The 10! plateau applies to the last 10 positions at the baseline first-10 prefix; other prefixes differ.",
        "Hamming-1 neighbourhood is representation dependent; no claim about multi-entry/shear/lift/crossover/restart moves.",
        "R_phi remains positive (~0.96068), far above n9 (~0.4297); no R_phi<=0 found.",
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
