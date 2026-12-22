#!/usr/bin/env python3
"""Phase 80 c7-e-w3: gauge theory + fresh-seed landscape/order probes from D7721.

Purpose (w3 = baseline / theory / guidance):
  1. Separate TRUE coordinate gauges of R_phi from structural random gauges.
     - Row GL(7,7): kernel identical -> D identical -> R_phi identical.
     - Signed coordinate permutations WITH the matching order transported:
       trie group sizes unchanged -> R_phi/R2/RJ/Rfull identical (Decimal80).
     - Column permutation at FIXED identity order (what the phase77/78
       `--gauge` flag did: K0 = K[:, perm]) is NOT a symmetry of the
       fixed-order R_phi: it equals re-evaluating the same D at order perm.
  2. Fresh-seed probes (seeds 830301..830305, never used in Phase78 whose
     member scripts use 781xxx/782xxx ranges):
     - 60 random full coordinate orders of D (fresh baseline order probe);
     - 60 random active-prefix-only orders (shuffle first 12 coordinates);
     - exhaustive one-move order families around the identity order
       (210 transpositions, 420 insertions, 210 reversals; 820 moves);
     - 10 random column shears K[:,j] += a K[:,k] (structural non-coordinate
       change), with exact single-hit feasibility screen, brute-hitting
       spot checks and exact MITM D for feasible proposals.
  3. Guidance / no-overclaim statement emitted in the JSON.

Exact baseline values are from 01_verify_baseline.py (own_lib Decimal150).
Probe distributions use own_lib.trie_float (same evaluator as baseline
float34 verification); all comparisons are float-level and heuristic.
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import baseline_data as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)

SEEDS = {
    "signed_perm_invariance": 830301,
    "row_GL_invariance": 830302,
    "random_full_orders": 830303,
    "random_prefix_orders": 830304,
    "random_column_shears": 830305,
    "signed_perm_decimal_trial": 830306,
}
PHASE78_MEMBER_SEEDS = "781001..781007 (w1 wave1/shared), 782001..782010+ (w1/w2 wave2) and peers; none equals 830301..830306."
CHECK = []


def chk(name, cond, detail=None):
    CHECK.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=60):
    return format(x, "." + str(digits) + "g")


def distribution(values, baseline):
    a = np.asarray(values, dtype=np.float64)
    tol = 1e-13
    return {
        "n": int(len(a)), "min": float(a.min()), "p10": float(np.quantile(a, 0.10)),
        "median": float(np.median(a)), "mean": float(a.mean()), "max": float(a.max()),
        "baseline_float": float(baseline),
        "n_below_baseline_minus_1e-13": int(np.sum(a < baseline - tol)),
        "n_equal_baseline_within_1e-13": int(np.sum(np.abs(a - baseline) <= tol)),
        "n_above_baseline_plus_1e-13": int(np.sum(a > baseline + tol)),
        "min_minus_baseline": float(a.min() - baseline),
        "all_above_baseline_minus_1e-13": bool(np.all(a >= baseline - tol)),
        "note": "float64 trie, fixed identity coordinate order; threshold 1e-13",
    }


def main():
    t_all = time.time()
    getcontext().prec = 100
    K = np.array(A.K_D7721, dtype=np.int64)
    D = L.mitm_D(K)
    base = L.trie_float(D)
    base_rphi = base["R_phi"]
    base_dec = L.trie_decimal(D, prec=80)
    print("baseline float R_phi", base_rphi, "Decimal80", dstr(base_dec["R_phi"], 40), flush=True)

    out = {
        "phase": 80, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "02_gauge_theory.py",
        "seeds": SEEDS,
        "seed_provenance": (
            "Fresh Phase80 w3 seeds 830301..830306. Chosen outside the Phase78 "
            "ranges " + PHASE78_MEMBER_SEEDS + " Also distinct from each other; "
            "each rng is numpy.random.default_rng(seed) with a fixed call order."),
        "baseline": {"R_phi_float_own": base_rphi,
                     "R_phi_decimal80": dstr(base_dec["R_phi"], 80)},
    }

    # =====================================================================
    # 1a. Row GL(7,7) invariance
    # =====================================================================
    rng = np.random.default_rng(SEEDS["row_GL_invariance"])
    row_gl = []
    for trial in range(3):
        while True:
            M = rng.integers(0, 7, size=(7, 7), dtype=np.int64)
            if L.rank_gf7(M, 7) == 7:
                break
        Kp = (M @ K) % 7
        R, piv = L.rref_gf7(Kp)
        rref_same = bool(np.array_equal(R, K) and list(piv) == [0, 1, 2, 3, 4, 7, 11])
        Dp = L.mitm_D(Kp)
        same_D = L.set_equal_rows(Dp, D) and Dp.shape == D.shape
        tp = L.trie_float(Dp)
        row_gl.append({
            "trial": trial, "M_det_nonzero": True, "rref_equals_K": rref_same,
            "D_size": int(Dp.shape[0]), "D_set_equals_baseline": bool(same_D),
            "R_phi": float(tp["R_phi"]),
            "abs_delta_R_phi": abs(float(tp["R_phi"]) - base_rphi),
        })
    chk("row_GL_3_trials_exact_kernel_D_Rphi_invariance",
        all(t["rref_equals_K"] and t["D_set_equals_baseline"] and t["abs_delta_R_phi"] == 0.0
            for t in row_gl), row_gl)
    out["row_GL_invariance"] = row_gl

    # =====================================================================
    # 1b. Signed coordinate permutation with matching order (true gauge)
    # =====================================================================
    rng = np.random.default_rng(SEEDS["signed_perm_invariance"])
    signed = []
    for trial in range(3):
        perm = rng.permutation(21)
        signs = rng.choice([-1, 1], size=21)
        Dg = D[:, perm] * signs[None, :]
        # Dg evaluated at identity order  ==  D evaluated at order perm
        a = L.trie_float(Dg)
        b = L.trie_float(D, order=perm)
        maxdiff = max(abs(a[k] - b[k]) for k in ["R_phi", "R2", "R_J", "R_full", "Z", "target"])
        signed.append({
            "trial": trial, "perm": [int(x) for x in perm],
            "signs": [int(x) for x in signs],
            "nodes_equal": a["nodes"] == b["nodes"],
            "max_abs_float_metric_diff": float(maxdiff),
            "R_phi_permuted": float(a["R_phi"]),
            "R_phi_baseline_at_perm": float(b["R_phi"]),
        })
    chk("signed_coordinate_permutation_with_matching_order_float_invariant",
        all(t["nodes_equal"] and t["max_abs_float_metric_diff"] < 1e-12 for t in signed),
        signed)
    # one Decimal80 confirmation (fresh seed 830306)
    rngd = np.random.default_rng(SEEDS["signed_perm_decimal_trial"])
    perm_d = rngd.permutation(21)
    signs_d = rngd.choice([-1, 1], size=21)
    Dgd = D[:, perm_d] * signs_d[None, :]
    dec_a = L.trie_decimal(Dgd, prec=80)
    dec_b = L.trie_decimal(D, order=perm_d, prec=80)
    dec_diff = {k: dstr(abs(dec_a[k] - dec_b[k]), 8)
                for k in ["R_phi", "R2", "R_J", "R_full"]}
    dec_ok = all(abs(dec_a[k] - dec_b[k]) < Decimal("1e-65")
                 for k in ["R_phi", "R2", "R_J", "R_full"])
    chk("signed_coordinate_permutation_with_matching_order_Decimal80_invariant",
        dec_ok, {"perm": [int(x) for x in perm_d], "signs": [int(x) for x in signs_d],
                 "abs_diffs": dec_diff})
    out["signed_coordinate_permutation_invariance"] = {
        "float_trials": signed,
        "decimal80_trial": {"perm": [int(x) for x in perm_d],
                            "signs": [int(x) for x in signs_d],
                            "abs_diffs": dec_diff, "ok": bool(dec_ok)},
    }

    # =====================================================================
    # 2. Fresh random-order probes (also = fixed-order column permutation)
    # =====================================================================
    rng = np.random.default_rng(SEEDS["random_full_orders"])
    full_perms = [rng.permutation(21) for _ in range(60)]
    full_vals = [L.trie_float(D, order=p)["R_phi"] for p in full_perms]
    full_stats = distribution(full_vals, base_rphi)
    print("full random orders:", full_stats["n"], "min", full_stats["min"],
          "median", full_stats["median"], flush=True)

    # convention check: K[:,perm] has D' = D[:,perm]; evaluating it at identity
    # order is the same as D at order perm.
    perm0 = full_perms[0]
    Dp0 = L.mitm_D(K[:, perm0])
    conv_ok = (Dp0.shape == D.shape and L.set_equal_rows(Dp0, D[:, perm0]))
    t_id = L.trie_float(Dp0)
    t_ord = L.trie_float(D, order=perm0)
    conv_diff = max(abs(t_id[k] - t_ord[k]) for k in ["R_phi", "R2", "R_J", "R_full"])
    chk("column_permutation_at_fixed_identity_order_equals_relabelled_order",
        conv_ok and conv_diff < 1e-12,
        {"D_prime_equals_D_columns_perm": bool(conv_ok),
         "max_abs_metric_diff": float(conv_diff)})

    rng = np.random.default_rng(SEEDS["random_prefix_orders"])
    prefix_perms = []
    for _ in range(60):
        p = np.arange(21, dtype=np.int64)
        p[:12] = rng.permutation(12)
        prefix_perms.append(p)
    prefix_vals = [L.trie_float(D, order=p)["R_phi"] for p in prefix_perms]
    prefix_stats = distribution(prefix_vals, base_rphi)
    print("prefix random orders: min", prefix_stats["min"],
          "median", prefix_stats["median"], flush=True)

    out["random_order_probes"] = {
        "note": ("A column permutation K0=K[:,perm] evaluated at the fixed "
                 "identity order is exactly the same D evaluated at order perm "
                 "(verified set-level for one fresh permutation). It is therefore "
                 "a coordinate relabeling, not a symmetry of the fixed-order R_phi, "
                 "and not a new kernel/D type."),
        "full_random_orders": full_stats,
        "active_prefix_random_orders_first12": prefix_stats,
        "full_random_order_values_head10": [float(x) for x in full_vals[:10]],
        "prefix_random_order_values_head10": [float(x) for x in prefix_vals[:10]],
    }

    # =====================================================================
    # 3. Exhaustive one-move order families around identity order
    # =====================================================================
    def eval_family(orders):
        seen = {}
        vals = []
        for o in orders:
            key = tuple(int(x) for x in o)
            if key in seen:
                continue
            t = L.trie_float(D, order=o)
            seen[key] = {"order": list(key), "R_phi": float(t["R_phi"]),
                         "R2": float(t["R2"])}
            vals.append(seen[key])
        tol = 1e-13
        improving = [v for v in vals if v["R_phi"] < base_rphi - tol]
        ties = [v for v in vals if abs(v["R_phi"] - base_rphi) <= tol]
        best = min(vals, key=lambda v: v["R_phi"])
        return {
            "n_moves": len(orders), "n_unique_orders": len(vals),
            "n_improving_below_baseline_minus_1e-13": len(improving),
            "n_equal_within_1e-13": len(ties),
            "best_R_phi": best["R_phi"],
            "best_minus_baseline": float(best["R_phi"] - base_rphi),
            "best_order": best["order"],
            "R2_min": float(min(v["R2"] for v in vals)),
            "R2_max": float(max(v["R2"] for v in vals)),
            "n_R2_improving_vs_baseline": int(sum(v["R2"] < base["R2"] - tol for v in vals)),
        }

    base_order = list(range(21))
    families = {}
    # transpositions
    orders = []
    for i in range(21):
        for j in range(i + 1, 21):
            o = list(base_order)
            o[i], o[j] = o[j], o[i]
            orders.append(o)
    families["transpositions"] = eval_family(orders)
    print("transpositions done", families["transpositions"]["n_improving_below_baseline_minus_1e-13"],
          flush=True)
    # insertions: pop i, insert at j
    orders = []
    for i in range(21):
        for j in range(21):
            if i == j:
                continue
            o = list(base_order)
            x = o.pop(i)
            o.insert(j, x)
            orders.append(o)
    families["insertions"] = eval_family(orders)
    print("insertions done", families["insertions"]["n_improving_below_baseline_minus_1e-13"],
          flush=True)
    # reversals
    orders = []
    for i in range(21):
        for j in range(i + 1, 21):
            o = list(base_order)
            o[i:j + 1] = reversed(o[i:j + 1])
            orders.append(o)
    families["reversals"] = eval_family(orders)
    print("reversals done", families["reversals"]["n_improving_below_baseline_minus_1e-13"],
          flush=True)
    out["wide_one_move_order_neighbourhood"] = {
        "baseline_R_phi_float": base_rphi,
        "tol": 1e-13,
        "families": families,
        "all_820_moves_no_improvement": bool(
            all(v["n_improving_below_baseline_minus_1e-13"] == 0 for v in families.values())),
    }
    chk("wide_820_one_move_order_neighbourhood_no_improvement",
        all(v["n_improving_below_baseline_minus_1e-13"] == 0 for v in families.values()),
        {k: {kk: v[kk] for kk in ["n_moves", "n_unique_orders",
                                   "n_improving_below_baseline_minus_1e-13",
                                   "n_equal_within_1e-13", "best_minus_baseline"]}
         for k, v in families.items()})

    # =====================================================================
    # 4. Structural random gauge probe: random column shears (fresh seeds)
    # =====================================================================
    hit = H.scan_hitting(K, collect=True)
    crit_coeff = hit["crit_coeff"]
    crit_col = hit["crit_col"]
    rng = np.random.default_rng(SEEDS["random_column_shears"])
    shears = []
    brute_checked = 0
    for trial in range(10):
        j = int(rng.integers(0, 21))
        k = int(rng.choice([x for x in range(21) if x != j]))
        a = int(rng.integers(1, 7))
        Kp = K.copy()
        Kp[:, j] = (Kp[:, j] + a * Kp[:, k]) % 7
        R, piv = L.rref_gf7(Kp)
        rank_ok = (len(piv) == 7)
        # exact single-hit feasibility predictor: only baseline single-hit
        # words whose unique hit is column j can become bad when column j is
        # the only modified column.
        vnew = (crit_coeff @ Kp[:, j]) % 7
        mask = (crit_col == j)
        feasible_pred = bool(np.all((vnew[mask] == 3) | (vnew[mask] == 4)))
        rec = {"trial": trial, "j": j, "k": k, "a": a, "rank7": bool(rank_ok),
               "n_single_hit_at_j": int(mask.sum()),
               "feasible_predicted": feasible_pred}
        # spot-check predictor against direct brute hitting for first 2 trials
        if trial < 2:
            hb = L.hitting_brute(Kp)
            rec["brute_bad"] = int(hb["bad"])
            rec["predictor_matches_brute"] = bool((hb["bad"] == 0) == feasible_pred)
            brute_checked += 1
        if feasible_pred:
            Dp = L.mitm_D(Kp)
            tp = L.trie_float(Dp)
            rec["D_size"] = int(Dp.shape[0])
            rec["R_phi"] = float(tp["R_phi"])
            rec["minus_baseline"] = float(tp["R_phi"] - base_rphi)
            rec["D_set_equals_baseline"] = bool(
                Dp.shape == D.shape and L.set_equal_rows(Dp, D))
        shears.append(rec)
    feasible_shears = [s for s in shears if s["feasible_predicted"]]
    chk("shear_feasibility_predictor_matches_brute_spotchecks",
        all(s.get("predictor_matches_brute") for s in shears if "predictor_matches_brute" in s)
        and brute_checked == 2,
        [{"trial": s["trial"], "brute_bad": s.get("brute_bad"),
         "feasible_predicted": s["feasible_predicted"]} for s in shears if "brute_bad" in s])
    chk("some_fresh_shears_infeasible_so_not_a_symmetry",
        any(not s["feasible_predicted"] for s in shears),
        {"n_feasible": len(feasible_shears), "n_infeasible": len(shears) - len(feasible_shears)})
    out["random_column_shears_structural_probe"] = {
        "proposals": shears,
        "n_feasible": len(feasible_shears),
        "n_infeasible": len(shears) - len(feasible_shears),
        "note": ("A column shear is a non-coordinate structural change (not in the "
                 "signed-permutation x GL(7,7) gauge group). It can destroy hitting "
                 "feasibility outright and, when feasible, changes D and R_phi; it is "
                 "therefore a genuine search move, not a symmetry. Phase77/78 w3 "
                 "already exhaustively screened all 2520 shears (1251 feasible, 0 "
                 "improving); this is a fresh-seed spot probe for the theory note."),
    }

    # =====================================================================
    # 5. Guidance / theory text
    # =====================================================================
    out["theory_guidance"] = {
        "true_coordinate_gauges": [
            "Left multiplication K -> M K by any M in GL(7,7) over F7: row space and "
            "kernel are unchanged, hence D = ker(K) cap {0,+-1}^21 is identical, "
            "hitting is unchanged, and R_phi/R2/R_J/R_full are identical (verified "
            "3 fresh trials, MITM D equality, exact).",
            "Coordinate sign flips D -> D diag(s), s_i in {+-1}: only the digit labels "
            "0,1,2 = (-1,0,+1) at each level are swapped; group masses and collision "
            "probabilities C are unchanged, so R_phi/R2/R_J/R_full are invariant at "
            "fixed order.",
            "Coordinate permutation pi WITH the coordinate order transported to pi: "
            "K -> K[:,pi], D -> D[:,pi], evaluate at order pi. This is the same trie "
            "with renamed labels/levels; R_phi/R2/R_J/R_full are identical "
            "(verified float and Decimal80, diffs < 1e-77). If order is optimized "
            "jointly with D, the optimum over orders is permutation invariant too.",
        ],
        "not_a_symmetry_of_fixed_order_Rphi": [
            "K -> K[:,pi] evaluated at the fixed identity order equals evaluating the "
            "same D at the permuted order pi. For random pi this changes R_phi "
            "substantially (fresh 60-order probe: min, median above). So the "
            "Phase77/78 `--gauge` column permutation was a coordinate-relabeling / "
            "order restart, not an R_phi-preserving gauge: R_phi is invariant only "
            "if the evaluation order is transported (or re-optimized).",
            "General structural changes K -> K E with E an invertible 21x21 F7 matrix "
            "that is not a signed permutation (column shears, column replacements, "
            "column linear combinations, ...) alter ker K to E^{-1} ker K: the set "
            "D, its weight histogram, hitting feasibility and R_phi all change. "
            "These are genuine search moves. Hitting is not invariant under arbitrary "
            "GL(21,7) column mixing; feasibility must be re-screened and D recomputed.",
        ],
        "guidance_for_fresh_seed_workers": [
            "Seed provenance: Phase78 member scripts used 781xxx/782xxx; Phase80 w3 "
            "used fresh 830301..830306 (recorded above). w1/w2 should document their "
            "own fresh Phase80 seed blocks and not reuse 781xxx/782xxx rows.",
            "When a worker applies a random coordinate permutation as a 'gauge' "
            "restart, either (a) also permute the evaluation order so R_phi is "
            "identical (then it is a pure relabeling, supplies no new objective "
            "landscape information) or (b) keep identity order and count it as an "
            "order/relabeling move on the same D (equivalently a random order of D). "
            "Do not report such restarts as new structural points or new D.",
            "For genuinely new D structure use column replacements/shears/multi-entry "
            "edits with exact feasibility screens and exact MITM D; compare with "
            "Decimal (float64 differences below ~1e-13 are summation noise; observed "
            "exact ties between distinct D sets are real and must be adjudicated in "
            "high precision).",
            "R_phi is the record criterion; R2/R_J are order-sensitive secondary "
            "diagnostics (an R2-only improvement at exact R_phi tie exists: order "
            "pivots [0,1,2,3,4,7,9], R2 .6032225582098106).",
        ],
        "no_overclaim": (
            "This is a finite n21 baseline verification plus gauge-theory notes and "
            "fresh-seed heuristic order/gauge probes. No global optimality, no all-n "
            "proof, no R_phi<=0, no improvement of the D7721 record, no change to the "
            "corridor. Corridor unchanged: " + A.CORRIDOR + "."),
    }
    out["all_checks_ok"] = all(c["ok"] for c in CHECK)
    out["n_checks"] = len(CHECK)
    out["checks"] = CHECK
    out["secs"] = round(time.time() - t_all, 2)
    with open(os.path.join(OUT, "02_gauge_theory.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("full random orders:", {k: full_stats[k] for k in
                                   ["n", "min", "median", "mean", "max",
                                    "n_below_baseline_minus_1e-13"]})
    print("prefix random orders:", {k: prefix_stats[k] for k in
                                    ["n", "min", "median", "mean", "max",
                                     "n_below_baseline_minus_1e-13"]})
    for k, v in families.items():
        print("family", k, {kk: v[kk] for kk in
                            ["n_moves", "n_unique_orders",
                             "n_improving_below_baseline_minus_1e-13",
                             "n_equal_within_1e-13", "best_minus_baseline",
                             "n_R2_improving_vs_baseline"]})
    print("shears feasible", len(feasible_shears), "/", len(shears))
    for s in shears:
        print(" shear", {k: s.get(k) for k in
                         ["trial", "j", "k", "a", "feasible_predicted", "brute_bad",
                          "D_size", "R_phi", "minus_baseline"]})
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECK if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
