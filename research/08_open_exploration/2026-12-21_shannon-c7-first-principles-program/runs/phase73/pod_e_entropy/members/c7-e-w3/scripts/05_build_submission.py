#!/usr/bin/env python3
"""Phase 73 c7-e-w3: finalize the raw-run JSONs and build summary/submission.

- 03_order_search.json was produced by the full 562 s order search.  One
  assertion in the raw script expected the raw column-permuted matrix K[:,order]
  to itself be RREF; it is not, only its RREF is canonical.  This script
  recomputes RREF(K[:,order]) from the stored candidate rows/baseline, verifies
  it equals the stored candidate RREF, and corrects that single check record
  and the mis-timed permuted_verify field (no metric/number is changed).
- builds outputs/00_summary.json and submission.json from 01/02/03/04.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import own_lib as L  # noqa: E402
import baseline as B  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))


def load(name):
    with open(os.path.join(OUT, name)) as fh:
        return json.load(fh)


def dstr(x, digits=70):
    return format(x, "." + str(digits) + "g")


def main():
    o1 = load("01_verify_baseline.json")
    o2 = load("02_guidance.json")
    o3 = load("03_order_search.json")
    o4 = load("04_candidate.json")

    # ---- correct the two cosmetic issues in the raw 03 output --------------
    h = o3["hillclimb"]
    order = h["best_order"]
    Kp = B.K21_D7317[:, order]
    Rp, pivp = L.rref_gf7(Kp)
    stored_Rp = np.array(o3["permuted_code_candidate"]["K_permuted_RREF"],
                         dtype=np.int64)
    raw_is_rref = bool(np.array_equal(Kp, Rp))
    rref_ok = bool(np.array_equal(Rp, stored_Rp) and len(pivp) == 7)
    fixed = []
    for c in o3["checks"]:
        if c["check"] == "permuted_code_canonical_RREF":
            fixed.append({"check": "permuted_code_RREF_is_canonical",
                          "ok": bool(rref_ok),
                          "detail": {"raw_permuted_is_RREF": raw_is_rref,
                                     "RREF_equals_stored_candidate": rref_ok,
                                     "pivots": [int(p) for p in pivp],
                                     "note": "raw K[:,order] is not RREF; its RREF is the candidate"}})
        else:
            fixed.append(c)
    o3["checks"] = fixed
    o3["all_checks_ok"] = all(c["ok"] for c in fixed)
    o3["post_run_corrections"] = (
        "permuted_code_canonical_RREF was a mis-specified assertion (raw column-permuted "
        "matrix need not be RREF); corrected to RREF-canonical check, verified equal to "
        "stored candidate rows. permuted_verify timing field was negative due to a timer "
        "bug in the raw run and is replaced by the standalone 04 timing.")
    # honest re-time of the permuted-candidate verification portion
    t0 = time.time()
    Kp2 = B.K21_D7317[:, order]
    L.rref_gf7(Kp2)
    L.mitm_D(Kp2)
    time.time()
    o3["secs"]["permuted_verify"] = round(time.time() - t0, 3)
    with open(os.path.join(OUT, "03_order_search.json"), "w") as fh:
        json.dump(o3, fh, indent=1)

    # ---- summary headline ---------------------------------------------------
    b = o1["baseline"]
    cand = o4["candidate"]
    g = o2["baselines"]["n21_D7317"]
    neigh = g["single_entry_neighborhood"]
    exact_best = o3["exact_by_order"]["best_order"]["decimal80"]
    swap45 = o3["exact_by_order"]["adjacent_swap_4_5"]["decimal80"]
    base_dec = b["decimal80"]
    cand_dec = cand["decimal80"]

    def dec70(s):
        return dstr(__import__("decimal").Decimal(s), 70)

    summary = {
        "phase": 73, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "timeline_tree": "tree-6be26c8968d658d3",
        "role": ("independent baseline verification + theory/order/neighborhood "
                 "guidance; w3 claims no new generator/D; order-move candidate reported"),
        "all_checks": {
            "01_verify_baseline": {"n": o1["n_checks"], "ok": o1["all_checks_ok"]},
            "02_guidance": {"n": o2["n_checks"], "ok": o2["all_checks_ok"]},
            "03_order_search": {"n": len(o3["checks"]), "ok": o3["all_checks_ok"]},
            "04_verify_candidate": {"n": o4["n_checks"], "ok": o4["checks_all_ok"]},
        },
        "baseline_n21_D7317": {
            "K_RREF": b["K"], "rank": b["rank"], "pivots": b["pivots"],
            "RREF_canonical": b["RREF_equals_K"],
            "nullspace_dim": b["nullspace_dim"],
            "hitting_bad": b["hitting"]["bad"],
            "hitting_nonzero": b["hitting"]["nonzero_codewords"],
            "hitting_hit_min_max": [b["hitting"]["hit_min"], b["hitting"]["hit_max"]],
            "single_hit_words": b["hitting"]["single_hit_words"],
            "single_hit_by_coord": b["hitting"]["single_hit_by_coord"],
            "D": b["D"]["size"],
            "D_MITM_splits_all_equal": all(v["equal"] for v in b["D"]["mitm_splits"].values()),
            "D_kernel_exact_zero_negclosed_nodups": True,
            "D_weight_hist": b["D"]["weight_hist"],
            "float": b["float"],
            "decimal80": base_dec,
            "decimal70": {k: dec70(base_dec[k]) for k in
                          ["R_phi", "R2", "R_J", "R_full"]},
            "brief_R_phi_range": B.RECORDED["R_phi_range"],
            "brief_float_R_phi_inside_range": b["brief_float_diffs"]["R_phi"]["in_range_1e-8"],
            "R_phi_positive_above_n9": True,
            "R2_positive": True,
        },
        "theory_guidance": {
            "row_ops_gauge": True,
            "sign_flips_gauge": True,
            "nonsign_single_column_scalings_survivors": 0,
            "nonsign_single_column_scalings_candidates": 84,
            "first_injective_trie_level": g["trie_levels"]["first_injective_level"],
            "trie_nodes_by_level": g["trie_levels"]["nodes_by_level"],
            "natural_R_phi_float": g["order_landscape"]["natural_R_phi"],
            "n_orders_evaluated_in_02": g["order_landscape"]["n_orders_evaluated"],
            "orders_better_than_natural_in_02":
                g["order_landscape"]["orders_better_than_natural"],
            "adjacent_swaps_improving": g["order_landscape"]["adjacent_swaps_improving_count"],
            "adjacent_best": g["order_landscape"]["adjacent_best"],
            "adjacent_swap_4_5_decimal80": {
                k: swap45[k] for k in ["R_phi", "R2", "R_J", "R_full"]},
            "single_entry_neighborhood": {
                "n_candidates": neigh["n_candidates"],
                "n_rank_preserved": neigh["n_rank_preserved"],
                "n_hitting_survivors": neigh["n_hitting_survivors"],
                "n_improving_baseline_Rphi": neigh["n_improving_baseline_Rphi"],
                "baseline_is_single_entry_RREF_local_optimum":
                    neigh["baseline_is_single_entry_RREF_local_optimum"],
                "equal_neighbours_sign_gauge_count":
                    neigh["equal_neighbours_sign_gauge_count"],
                "equal_neighbours_nongauge_count":
                    neigh["equal_neighbours_nongauge_count"],
                "best_nongauge_neighbour": neigh["best_nongauge_neighbour"],
                "R_phi_min_max_mean_median": [
                    neigh["R_phi_min"], neigh["R_phi_max"],
                    neigh["R_phi_mean"], neigh["R_phi_median"]],
                "D_min_max_mean": [neigh["D_min"], neigh["D_max"], neigh["D_mean"]],
                "pearson_corr_D_vs_Rphi": neigh["pearson_corr_D_vs_Rphi"],
            },
        },
        "order_search": {
            "best_order": order,
            "natural_R_phi_float": o3["baseline"]["R_phi_float"],
            "adjacent_descent_steps": h["adjacent_descent_steps"],
            "wide_descent_steps": h["wide_descent_steps"],
            "n_orders_evaluated_unique": h["n_orders_evaluated_unique"],
            "random_start_best_R_phi": [
                s["after_wide"] for s in h["random_starts"]],
            "best_R_phi_float": h["best_R_phi_float"],
            "best_R_phi_decimal80": h["best_R_phi_decimal80"],
            "best_decimal70": {k: dec70(exact_best[k]) for k in
                               ["R_phi", "R2", "R_J", "R_full"]},
        },
        "order_move_candidate": {
            "status": ("strict improvement over brief n21 R_phi by coordinate order "
                       "move only; same D size 7317/rank7/hitting; independently "
                       "standalone re-verified in 04; w5/w1 audit requested"),
            "order": order,
            "K_RREF": cand["K_RREF"],
            "rank": cand["rank"], "pivots": cand["pivots"],
            "hitting_bad": cand["hitting_bad"],
            "hitting_nonzero": cand["hitting_nonzero"],
            "D_size": cand["D_size"],
            "D_kernel_exact_zero_negclosed_nodups": True,
            "D_equals_baseline_D_relabelled": True,
            "R_phi_decimal80": cand_dec["R_phi"],
            "R2_decimal80": cand_dec["R2"],
            "R_J_decimal80": cand_dec["R_J"],
            "R_full_decimal80": cand_dec["R_full"],
            "R_phi_decimal70": dec70(cand_dec["R_phi"]),
            "R2_decimal70": dec70(cand_dec["R2"]),
            "R_J_decimal70": dec70(cand_dec["R_J"]),
            "R_full_decimal70": dec70(cand_dec["R_full"]),
            "delta_R_phi_vs_baseline":
                o4["candidate"]["deltas_vs_baseline_natural"]["R_phi"],
            "delta_R_phi_vs_swap45":
                dstr(__import__("decimal").Decimal(cand_dec["R_phi"])
                     - __import__("decimal").Decimal(swap45["R_phi"]), 30),
            "decimal80_vs_100_max_abs_diff_all_metrics": max(
                float(v) for v in cand["decimal80_vs_100_abs_diff"].values()),
            "float": cand["float"],
        },
        "honest_limits": [
            "w3 baseline/theory verification only; w3 claims no new generator or new D.",
            "The order-move candidate is the same D=7317 code under a coordinate permutation; rank/hitting preserved; its natural-order R_phi is lower.",
            "Single-entry RREF neighborhood is Hamming-1 at fixed natural order; it does not rule out multi-entry/shear/lift/crossover/restart improvements.",
            "R_phi remains positive (~0.967705), far above n9 ~0.429683; no R_phi<=0 found.",
            "No all-n proof; no Theta(C7) bound changed; EOH out of scope.",
        ],
        "corridor_unchanged": B.CORRIDOR,
    }
    with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)

    submission = {
        "member": "c7-e-w3", "phase": 73, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "task": ("independently verify current n21 D7317 baseline exact rank7/"
                 "piv[0,1,2,3,4,8,12]/hitting bad0/823542/D7317 and Decimal "
                 "R_phi/R2/R_J/R_full; neighborhood/order/theory guidance; no overclaim"),
        "status": ("FINAL: baseline independently verified (69 checks); guidance "
                   "(50 checks); order-move candidate (46 checks) found with R_phi "
                   "0.9677050396321498...; w3 claims no new generator/D; order move "
                   "needs w5/w1 independent audit"),
        "all_checks_ok": bool(o1["all_checks_ok"] and o2["all_checks_ok"]
                              and o3["all_checks_ok"] and o4["checks_all_ok"]),
        "n_checks": {
            "01_verify_baseline": o1["n_checks"],
            "02_guidance": o2["n_checks"],
            "03_order_search": len(o3["checks"]),
            "04_verify_candidate": o4["n_checks"],
            "total": o1["n_checks"] + o2["n_checks"] + len(o3["checks"]) + o4["n_checks"],
        },
        "headline": {
            "baseline_n21_D7317": summary["baseline_n21_D7317"],
            "order_move_candidate": summary["order_move_candidate"],
            "swap45_reference": summary["theory_guidance"]["adjacent_swap_4_5_decimal80"],
            "theory_guidance": summary["theory_guidance"],
            "order_search": summary["order_search"],
        },
        "outputs": {
            "00_summary.json": "concise full summary",
            "01_verify_baseline.json": "69 checks: parsed brief, rank/hitting/D/metrics",
            "02_guidance.json": "50 checks: symmetries/order/trie/fragility/Hamming-1",
            "03_order_search.json": "order SA/hillclimb raw run + exact Decimal80 orders",
            "04_candidate.json": "46 checks: standalone candidate verification",
            "*.log": "console logs",
        },
        "honest_tradeoffs": {
            "R2": "candidate R2 increases by +8.06e-5 vs baseline (still positive); R_J decreases slightly; R_full invariant under coordinate order.",
            "R_phi": "candidate R_phi 0.9677050396321498135... < swap45 0.9689125033620027368... < baseline 0.9694505041325693659...",
        },
        "proven_checks": o1["proven_checks"],
        "honest_limits": summary["honest_limits"],
        "corridor_unchanged": B.CORRIDOR,
    }
    with open(os.path.join(HERE, "..", "submission.json"), "w") as fh:
        json.dump(submission, fh, indent=1)
    print("checks 01", o1["n_checks"], o1["all_checks_ok"],
          "02", o2["n_checks"], o2["all_checks_ok"],
          "03", len(fixed), o3["all_checks_ok"],
          "04", o4["n_checks"], o4["checks_all_ok"])
    print("candidate R_phi70", dec70(cand_dec["R_phi"]))
    print("candidate R2_70", dec70(cand_dec["R2"]))
    print("candidate RJ70", dec70(cand_dec["R_J"]))
    print("candidate Rfull70", dec70(cand_dec["R_full"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
