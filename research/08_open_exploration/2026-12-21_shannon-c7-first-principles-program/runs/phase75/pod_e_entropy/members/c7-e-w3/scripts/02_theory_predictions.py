#!/usr/bin/env python3
"""Phase 75 c7-e-w3: tensor-product theory, predicted n24, and old-record comparison.

Inputs: verified n21 D7633 baseline (01_verify_baseline.json / own_lib) and
line L=(1,2,3).  Constructs n24 = n21 D7633 (+) L by block_diag and checks:
  * line factor rank 1, D 3, hitting bad 0/6, Decimal-80/float metrics;
  * rank additivity (8 = 7+1), pivots [0,1,2,3,4,5,13,21], canonical RREF;
  * D product: size 7633*3 = 22899, direct MITM set == Cartesian product of
    factor D sets, weight histogram convolution, kernel-exact, no duplicates,
    zero/negation closed, second MITM split 12/12, DP count convolution;
  * hitting: brute over all 7^8-1 = 5764800 nonzero codewords -> bad 0, mean
    sanity, theory bad_nonzero = (bad1+1)(bad2+1)-1 = 0;
  * full product-D float and Decimal-80 trie metrics; exact additivity
    residuals against Decimal factor sums (Z and C_full multiplicative) and
    block-interleaving invariance;
  * predicted n24 float values (brief/task) and comparison with the old n24
    record D22759, which is independently recomputed from its n18 D2069 and
    K6min factors in this member's own library.
No other member's evaluator is imported.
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
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline75 as B  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
MULT_KEYS = ["Z", "C_full"]
GAP_KEYS = ["R_phi", "R2", "R_J", "R_full"]

# Float predictions from the Phase-75 brief/task message.
PRED_N24_FLOAT = {
    "R_phi": 1.1131703946948,
    "R2": 0.7010905112051853,
    "R_J": 0.5174854656296651,
    "R_full": -0.4128922790457292,
    "HminusL": 2.3522770829636175,
    "Ea": 8.30373394712845,
    "target": 4.88975840965778,
    "C_full": 0.01136835,
    "Z": 10.50947344195660,
}


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def f4(x):
    return {k: float(x[k]) for k in METRIC_KEYS}


def d4(x):
    return {k: dstr(x[k], 80) for k in METRIC_KEYS}


def factor_check(tag, K, recorded=None):
    R, piv = L.rref_gf7(K)
    hb = L.hitting_brute(K)
    D, wt = L.mitm_D(K, return_weights=True)
    tf = L.trie_float(D)
    td = L.trie_decimal(D, prec=80)
    res = {
        "K": K.tolist(), "rank": int(len(piv)), "pivots": [int(p) for p in piv],
        "RREF": R.tolist(), "D": int(D.shape[0]),
        "weight_hist": {str(k): v for k, v in L.weight_hist(wt, K.shape[1]).items()},
        "hitting": {"nonzero": int(hb["n_nonzero_codewords"]), "bad": int(hb["bad"]),
                    "hit_min": int(hb["hit_min"]), "hit_max": int(hb["hit_max"]),
                    "hit_hist": {str(k): v for k, v in hb["hit_hist"].items()}},
        "float": f4(tf), "decimal80": d4(td),
    }
    chk(tag + "_rank", res["rank"] == K.shape[0], res["rank"])
    chk(tag + "_hitting_bad0", hb["bad"] == 0, hb["bad"])
    if recorded:
        diffs = {k: abs(tf[k] - recorded[k]) for k in recorded}
        res["recorded_float_diffs"] = diffs
        for k, d in diffs.items():
            chk(tag + "_recorded_float_" + k, d < 2e-12,
                {"computed": tf[k], "recorded": recorded[k], "absdiff": d})
    return res, D, td, tf


def main():
    t_all = time.time()
    getcontext().prec = 100
    out = {"phase": 75, "pod": "pod_e_entropy", "member": "c7-e-w3",
           "script": "02_theory_predictions.py", "python": sys.version.split()[0]}
    with open(os.path.join(OUT, "01_verify_baseline.json")) as fh:
        v21 = json.load(fh)
    chk("01_baseline_checks_all_ok", v21["all_checks_ok"] and v21["n_checks"] == 54)

    K21 = B.K21_BRIEF % 7
    D21, wt21 = L.mitm_D(K21, return_weights=True)
    tf21 = L.trie_float(D21)
    td21 = L.trie_decimal(D21, prec=80)
    chk("n21_recomputed_D7633", D21.shape == (7633, 21), list(D21.shape))
    chk("n21_recomputed_decimal80_matches_01",
        all(abs(td21[k] - Decimal(v21["decimal80"][k])) < Decimal("1e-70")
            for k in METRIC_KEYS))

    # ======================================================================
    # 1. line factor L=(1,2,3)
    # ======================================================================
    line, Dline, tdline, tfline = factor_check("line", B.KLINE, B.LINE_BRIEF_FLOAT)
    out["line_factor"] = line
    chk("line_rank1_D3", line["rank"] == 1 and line["D"] == 3, [line["rank"], line["D"]])
    chk("line_pivots_0", line["pivots"] == [0], line["pivots"])
    chk("line_hitting_6_bad0", line["hitting"]["nonzero"] == 6 and
        line["hitting"]["bad"] == 0, line["hitting"])
    chk("line_weight_hist_0_3", line["weight_hist"] == {"0": 1, "3": 2},
        line["weight_hist"])
    chk("line_Rphi_positive", tdline["R_phi"] > 0)

    # ======================================================================
    # 2. old n24 record recomputed from its factors (n18 D2069 (+) K6min)
    # ======================================================================
    D18, wt18 = L.mitm_D(B.K18_D2069, return_weights=True)
    D6, wt6 = L.mitm_D(B.K6MIN, return_weights=True)
    chk("old_factor_n18_D2069", D18.shape == (2069, 18), list(D18.shape))
    chk("old_factor_K6min_D11", D6.shape == (11, 6), list(D6.shape))
    Kold = L.block_diag_product(B.K18_D2069, B.K6MIN)
    Rold, pivot_old = L.rref_gf7(Kold)
    chk("old_n24_rank8", len(pivot_old) == 8, len(pivot_old))
    chk("old_n24_pivots_0_1_2_3_5_9_18_19",
        [int(p) for p in pivot_old] == [0, 1, 2, 3, 5, 9, 18, 19],
        [int(p) for p in pivot_old])
    Dold_cart = L.cartesian_D(D18, D6)
    chk("old_n24_D_cartesian_22759", Dold_cart.shape == (22759, 24),
        list(Dold_cart.shape))
    t0 = time.time()
    Dold_mitm, wtold_mitm = L.mitm_D(Kold, return_weights=True)
    t_old_mitm = time.time() - t0
    chk("old_n24_D_mitm_22759", Dold_mitm.shape == (22759, 24), list(Dold_mitm.shape))
    chk("old_n24_D_mitm_equals_cartesian",
        L.set_equal_rows(Dold_mitm, Dold_cart) and
        np.array_equal(np.sort(wtold_mitm), np.sort(np.count_nonzero(Dold_cart, axis=1))))
    hit_old = H.scan_hitting(Kold, chunk=400000, collect=False)
    chk("old_n24_hitting_5764800_bad0",
        hit_old["nonzero"] == 5764800 and hit_old["bad"] == 0,
        {"nonzero": int(hit_old["nonzero"]), "bad": int(hit_old["bad"])})
    tf_old = L.trie_float(Dold_cart)
    td_old = L.trie_decimal(Dold_cart, prec=80)
    old_dec_pin_diffs = {k: abs(td_old[k] - Decimal(B.OLD_N24_DEC80[k])) for k in METRIC_KEYS}
    chk("old_n24_decimal80_matches_phase70_receipt",
        all(v < Decimal("1e-70") for v in old_dec_pin_diffs.values()),
        {k: dstr(v, 12) for k, v in old_dec_pin_diffs.items()})
    old_float_diffs = {k: abs(tf_old[k] - B.OLD_N24_FLOAT[k]) for k in METRIC_KEYS}
    chk("old_n24_float_matches_phase70_receipt",
        all(v < 2e-11 for v in old_float_diffs.values()),
        {k: v for k, v in old_float_diffs.items()})
    chk("old_n24_Rphi_in_brief_range_up_to_float_noise",
        abs(tf_old["R_phi"] - B.OLD_N24_BRIEF_RPHI_RANGE[0]) < 1e-12 and
        abs(tf_old["R_phi"] - B.OLD_N24_BRIEF_RPHI_RANGE[1]) < 1e-12,
        {"float": tf_old["R_phi"], "brief_range": B.OLD_N24_BRIEF_RPHI_RANGE})
    out["old_n24_record"] = {
        "definition": "n18 D2069 (+) K6min, D=22759, rank 8, recomputed from factors",
        "K": Kold.tolist(), "rank": int(len(pivot_old)),
        "pivots": [int(p) for p in pivot_old],
        "D_mitm": int(Dold_mitm.shape[0]),
        "D_equals_cartesian": True,
        "hitting_brute": {"nonzero": int(hit_old["nonzero"]), "bad": int(hit_old["bad"]),
                          "hit_min": int(hit_old["hit_min"]),
                          "hit_max": int(hit_old["hit_max"])},
        "float": f4(tf_old), "decimal80": d4(td_old),
        "decimal80_abs_diff_vs_phase70_receipt": {
            k: dstr(v, 12) for k, v in old_dec_pin_diffs.items()},
        "secs_mitm": round(t_old_mitm, 2),
    }

    # ======================================================================
    # 3. n24 = n21 D7633 (+) line: construction, rank, D, hitting
    # ======================================================================
    K24 = L.block_diag_product(K21, B.KLINE)
    explicit = np.zeros((8, 24), dtype=np.int64)
    explicit[:7, :21] = K21
    explicit[7, 21:] = [1, 2, 3]
    chk("K24_equals_explicit_block_diag_rows", bool(np.array_equal(K24, explicit)))
    R24, piv24 = L.rref_gf7(K24)
    isr24, piv24b = L.is_rref(K24)
    chk("K24_canonical_RREF", isr24 and bool(np.array_equal(R24, K24)))
    chk("n24_rank8_additive_7_plus_1", len(piv24) == 8 and
        len(piv24) == v21["rank"] + line["rank"], len(piv24))
    chk("n24_pivots_0_1_2_3_4_5_13_21",
        [int(p) for p in piv24] == [0, 1, 2, 3, 4, 5, 13, 21], [int(p) for p in piv24])
    out["n24_rank"] = int(len(piv24))
    out["n24_pivots"] = [int(p) for p in piv24]
    out["K24_rows"] = K24.tolist()

    Dcart24 = L.cartesian_D(D21, Dline)
    chk("n24_D_cartesian_22899", Dcart24.shape == (22899, 24), list(Dcart24.shape))
    t0 = time.time()
    D24, wt24 = L.mitm_D(K24, return_weights=True)
    t_d24 = time.time() - t0
    chk("n24_D_own_mitm_22899", D24.shape == (22899, 24), list(D24.shape))
    chk("n24_D_kernel_exact", bool(np.all((D24.astype(np.int64) @ K24.T) % 7 == 0)))
    chk("n24_D_zero_present", bool(np.any(np.all(D24 == 0, axis=1))))
    chk("n24_D_no_duplicates",
        len(set(map(tuple, D24.astype(np.int8).tolist()))) == 22899)
    sD24 = set(map(tuple, D24.astype(np.int8).tolist()))
    chk("n24_D_negation_closed",
        all(tuple((-np.array(r)).tolist()) in sD24 for r in sD24))
    chk("n24_D_equals_cartesian_D21xDline", L.set_equal_rows(D24, Dcart24))
    wh24 = {int(k): int(v) for k, v in zip(*np.unique(wt24, return_counts=True))}
    conv = {}
    hist21 = {int(k): int(v) for k, v in zip(*np.unique(wt21, return_counts=True))}
    for wa, ca in hist21.items():
        for wb, cb in line["weight_hist"].items():
            conv[wa + int(wb)] = conv.get(wa + int(wb), 0) + ca * cb
    chk("n24_weight_hist_equals_convolution", wh24 == conv)
    t0 = time.time()
    D24_fast, wt24_fast = M.mitm_D_fast(K24, split=(12, 12))
    t_fast = time.time() - t0
    chk("n24_D_second_mitm_12_12_equal",
        D24_fast.shape == (22899, 24) and M.set_equal_rows(D24_fast, D24) and
        np.array_equal(np.sort(wt24_fast), np.sort(wt24)))
    t0 = time.time()
    dp21 = L.dp_D_hist(K21)
    dpline = L.dp_D_hist(B.KLINE)
    dpconv = np.convolve(dp21, dpline)
    t_dp = time.time() - t0
    dp_ok = (int(dp21.sum()) == 7633 and int(dpline.sum()) == 3 and
             len(dpconv) == 25 and
             all(int(dpconv[k]) == wh24.get(k, 0) for k in range(len(dpconv))))
    chk("n24_D_DP_count_convolution_matches_mitm_hist", bool(dp_ok))
    out["n24_D"] = {
        "size": 22899, "shape": list(D24.shape),
        "weight_hist": {str(k): v for k, v in wh24.items()},
        "equals_cartesian_D7633_x_D3": True,
        "kernel_exact": True, "zero_present": True,
        "no_duplicates": True, "negation_closed": True,
        "mitm_splits_equal": ["12/12"],
        "second_mitm_secs": round(t_fast, 2),
        "own_mitm_secs": round(t_d24, 2),
        "dp_count_convolution_exact": True, "dp_secs": round(t_dp, 2),
        "dp_note": ("DP is exact on n21 (r=7, 7^7 states) and on the line; the "
                    "n24 histogram is their exact polynomial convolution, matching "
                    "direct n24 MITM.  Direct r=8 DP would need ~1.2 GB int64, so "
                    "was not run."),
    }

    # hitting brute over all 7^8-1 nonzero codewords
    t0 = time.time()
    hit24 = H.scan_hitting(K24, chunk=300000, collect=False)
    t_hit24 = time.time() - t0
    exp_mean = 24.0 * (2.0 / 7.0) * (7 ** 8) / (7 ** 8 - 1)
    pred_bad = (v21["hitting"]["bad"] + 1) * (line["hitting"]["bad"] + 1) - 1
    chk("n24_hitting_nonzero_5764800", hit24["nonzero"] == 5764800, int(hit24["nonzero"]))
    chk("n24_hitting_bad0", hit24["bad"] == 0, int(hit24["bad"]))
    chk("n24_hitting_theory_bad_formula", int(pred_bad) == 0 and hit24["bad"] == int(pred_bad),
        {"brute": int(hit24["bad"]), "formula": int(pred_bad)})
    chk("n24_hitting_hit_min_ge_1", int(hit24["hit_min"]) >= 1, int(hit24["hit_min"]))
    chk("n24_hitting_hit_max_le_24", int(hit24["hit_max"]) <= 24, int(hit24["hit_max"]))
    chk("n24_hitting_mean_sanity", abs(hit24["hit_mean"] - exp_mean) < 1e-9,
        {"mean": float(hit24["hit_mean"]), "expected": exp_mean})
    chk("n24_hitting_per_coordinate_2x7^7",
        bool(np.all(hit24["hits_by_coord"] == 2 * 7 ** 7)),
        [int(x) for x in hit24["hits_by_coord"]])
    chk("n24_hitting_hist_sums_to_total",
        int(sum(hit24["hit_hist"])) == 5764800, int(sum(hit24["hit_hist"])))
    out["n24_hitting"] = {
        "nonzero": int(hit24["nonzero"]), "bad": int(hit24["bad"]),
        "hit_min": int(hit24["hit_min"]), "hit_max": int(hit24["hit_max"]),
        "hit_mean": float(hit24["hit_mean"]),
        "expected_mean": exp_mean,
        "hit_hist": {str(i): int(c) for i, c in enumerate(hit24["hit_hist"]) if c},
        "hits_by_coord_all_1647086": bool(np.all(hit24["hits_by_coord"] == 1647086)),
        "theory_bad_nonzero_formula": "(bad1+1)(bad2+1)-1 = (0+1)(0+1)-1 = 0",
        "secs": round(t_hit24, 2),
    }

    # ======================================================================
    # 4. full product-D metrics, additivity, interleaving invariance
    # ======================================================================
    tf24 = L.trie_float(D24)
    td24 = L.trie_decimal(D24, prec=80)
    pred_dec = {}
    pred_float = {}
    for k in ADD_KEYS:
        pred_dec[k] = td21[k] + tdline[k]
        pred_float[k] = tf21[k] + tfline[k]
    for k in MULT_KEYS:
        pred_dec[k] = td21[k] * tdline[k]
        pred_float[k] = tf21[k] * tfline[k]
    resid_dec = {k: dstr(abs(td24[k] - pred_dec[k]), 12) for k in METRIC_KEYS}
    resid_float = {k: abs(tf24[k] - pred_float[k]) for k in METRIC_KEYS}
    for k in METRIC_KEYS:
        chk("n24_additivity_decimal80_" + k,
            abs(td24[k] - pred_dec[k]) < Decimal("1e-70"), resid_dec[k])
        chk("n24_additivity_float_" + k,
            resid_float[k] < 1e-11, {"direct": tf24[k], "additive": pred_float[k],
                                     "absdiff": resid_float[k]})
    out["n24_metrics"] = {
        "float": f4(tf24),
        "decimal80": d4(td24),
        "additive_predicted_float": pred_float,
        "additive_predicted_decimal80": {k: dstr(pred_dec[k], 80) for k in METRIC_KEYS},
        "additivity_decimal80_residuals": resid_dec,
        "additivity_float_residuals": resid_float,
    }

    # block interleaving invariance (internal factor order kept)
    rng = np.random.default_rng(7503)
    inter = []
    for trial in range(6):
        posA = np.sort(rng.choice(24, 21, replace=False))
        posB = np.array([i for i in range(24) if i not in set(posA.tolist())])
        perm = np.empty(24, dtype=np.int64)
        perm[posA] = np.arange(21)
        perm[posB] = 21 + np.arange(3)
        tfp = L.trie_float(D24[:, perm])
        diffs = {k: abs(tfp[k] - pred_float[k])
                 for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                           "Z", "C_full"]}
        ok = all(v < 1e-11 for v in diffs.values())
        inter.append({"posA": posA.tolist(), "max_abs_diff": max(diffs.values()),
                      "diffs": diffs, "ok": ok})
        chk("n24_interleaving_%d" % trial, ok, max(diffs.values()))
    out["interleaving_invariance"] = {
        "n_trials": len(inter), "all_ok": all(x["ok"] for x in inter),
        "max_abs_diff": max(x["max_abs_diff"] for x in inter),
        "note": ("Any interleaving of the two contiguous blocks that preserves each "
                 "block's internal coordinate order leaves all trie metrics invariant."),
    }

    # predicted float comparisons
    pred_cmp = {}
    for k, expected in PRED_N24_FLOAT.items():
        d = abs(tf24[k] - expected)
        pred_cmp[k] = {"computed_float": tf24[k], "expected_float": expected,
                       "absdiff": d}
        tol = 5e-12 if k != "C_full" else 1e-6
        # Brief prints C_full only as an approximation "~.01136835"; the exact
        # product is .0113689863028999 (difference 6.36e-7).  Keep the looser
        # tolerance for that approximate entry and record the discrepancy.
        chk("predicted_n24_" + k, d < tol, pred_cmp[k])
    # Brief R_phi range is approximate (~1.1131703946948-1.113170394695); the
    # exact sum is 1.113170394695454..., i.e. 4.54e-13 above the printed upper
    # endpoint (consistent with rounding the brief floats to ~12 decimals).
    rphi_lo = Decimal("1.1131703946948")
    rphi_hi = Decimal("1.113170394695")
    within_1e12 = (td24["R_phi"] >= rphi_lo - Decimal("1e-12") and
                   td24["R_phi"] <= rphi_hi + Decimal("1e-12"))
    chk("predicted_n24_Rphi_in_brief_range_up_to_12_decimals", within_1e12,
        {"exact": dstr(td24["R_phi"], 30), "brief_lo": str(rphi_lo),
         "brief_hi": str(rphi_hi),
         "above_upper": dstr(td24["R_phi"] - rphi_hi, 12)})
    out["predicted_n24_comparison"] = pred_cmp
    out["brief_approx_notes"] = {
        "R_phi": {
            "brief_range": [str(rphi_lo), str(rphi_hi)],
            "exact_decimal": dstr(td24["R_phi"], 30),
            "exact_minus_upper": dstr(td24["R_phi"] - rphi_hi, 12),
            "interpretation": ("brief range is approximate/rounded to ~12 decimals; "
                               "exact sum is 1.11317039469545436... (agrees to 12 decimals)."),
        },
        "C_full": {
            "brief_approx_printed": "0.01136835",
            "exact_decimal": dstr(td24["C_full"], 40),
            "absdiff": dstr(abs(td24["C_full"] - Decimal("0.01136835")), 12),
            "interpretation": ("brief's '~.01136835' product approximation is off by "
                               "6.363e-7 from the exact C_full product "
                               ".01934003706397179 * .5878471827791362 = "
                               ".0113689863028999; the exact multiplicative prediction "
                               "and direct product-D trie agree to <1e-70."),
        },
    }

    # ======================================================================
    # 5. comparison with old n24 record D22759
    # ======================================================================
    cmp = {}
    for k in METRIC_KEYS:
        dn = td24[k]
        do = td_old[k]
        delta = dn - do
        entry = {
            "new_decimal80": dstr(dn, 80),
            "old_decimal80": dstr(do, 80),
            "new_float": float(tf24[k]),
            "old_float": float(tf_old[k]),
            "delta_new_minus_old_decimal80": dstr(delta, 40),
            "delta_new_minus_old_float": float(delta),
        }
        if k in GAP_KEYS:
            entry["better"] = "new" if delta < 0 else ("old" if delta > 0 else "tie")
        elif k == "HminusL":
            entry["direction"] = "auxiliary; lower is larger log-Z (R_phi bound)"
        else:
            entry["direction"] = "auxiliary (not an objective)"
        cmp[k] = entry
    improve_phi = td_old["R_phi"] - td24["R_phi"]
    cmp["Rphi_improvement_old_minus_new_decimal80"] = dstr(improve_phi, 50)
    cmp["Rphi_improvement_brief_approx_0.003825713306"] = 0.003825713306
    chk("n24_Rphi_improves_over_old_record", td24["R_phi"] < td_old["R_phi"],
        {"new": dstr(td24["R_phi"], 30), "old": dstr(td_old["R_phi"], 30)})
    chk("n24_Rphi_improvement_matches_brief_approx",
        abs(improve_phi - Decimal("0.003825713306")) < Decimal("1e-11"),
        dstr(improve_phi, 30))
    chk("n24_Rfull_improves_over_old_record", td24["R_full"] < td_old["R_full"],
        dstr(td24["R_full"] - td_old["R_full"], 30))
    chk("n24_R2_worse_than_old_record", td24["R2"] > td_old["R2"],
        dstr(td24["R2"] - td_old["R2"], 30))
    chk("n24_RJ_worse_than_old_record", td24["R_J"] > td_old["R_J"],
        dstr(td24["R_J"] - td_old["R_J"], 30))
    chk("n24_R2_regression_brief_approx_0.00813",
        abs((td24["R2"] - td_old["R2"]) - Decimal("0.00813")) < Decimal("5e-5"),
        dstr(td24["R2"] - td_old["R2"], 20))
    # Z / HminusL identity check
    dz = abs(td24["Z"] - td_old["Z"])
    dhl = abs(td24["HminusL"] - td_old["HminusL"])
    out["Z_HminusL_new_vs_old"] = {
        "abs_diff_Z": dstr(dz, 12), "abs_diff_HminusL": dstr(dhl, 12),
        "Z_new": dstr(td24["Z"], 80), "Z_old": dstr(td_old["Z"], 80),
        "exact_identity_within_Decimal80_roundoff": bool(dz < Decimal("1e-75")),
        "note": ("Z(n21 D7633) * Z(line) equals the old n24 Z to Decimal-80 "
                 "roundoff; hence HminusL = ln Z is identical for both records, "
                 "while C_full (and so R_full) differs."),
    }
    out["comparison_new_minus_old"] = cmp
    out["honest_tradeoffs"] = {
        "improves_vs_old": [k for k in GAP_KEYS if cmp[k]["better"] == "new"],
        "regresses_vs_old": [k for k in GAP_KEYS if cmp[k]["better"] == "old"],
        "conclusion": ("New n24 is an R_phi and R_full record (lower is better) "
                       "but NOT Pareto: R2 and R_J regress.  R_phi is still "
                       "positive (~1.113), far above n9; finite witness only."),
    }

    # ======================================================================
    # 6. theory statements
    # ======================================================================
    out["theory"] = {
        "direct_sum_rank": ("rank(K1 (+) K2) = rank K1 + rank K2; block-diagonal "
                            "RREF pivots are the factor pivots with the second block "
                            "shifted by n1. Verified: n24 rank 7+1=8, pivots "
                            "[0,1,2,3,4,5,13,21] = [0..5,13] union (21+[0])."),
        "D_product": ("For K=K1(+)K2, constraints decouple: D(K) = D(K1) x D(K2) "
                      "exactly as sets. Verified: |D24| = 7633*3 = 22899; direct "
                      "MITM set equals Cartesian product; weight histogram equals "
                      "additive convolution; DP count convolution matches."),
        "hitting_additive": ("A product word (c1,c2) is bad iff both blocks are bad; "
                            "including zero, bad_product = (bad1+1)(bad2+1). With "
                            "bad1=bad2=0 the product is hitting. Verified by brute "
                            "over all 7^8-1 = 5764800 nonzero codewords: bad 0."),
        "metric_additivity": ("For product weights p(d1,d2)=p1(d1)p2(d2) (Z=Z1*Z2), "
                             "in any block-respecting coordinate order every trie "
                             "conditional collision C_i belongs to one factor and "
                             "equals its factor value, so R_phi, R2, R_J, R_full, "
                             "HminusL=ln Z, Ea, target are additive; Z and C_full are "
                             "multiplicative. Verified on the full n24 product-D trie "
                             "to <1e-70 Decimal-80 additivity residual."),
        "proven_chain": ("Only HminusL=ln Z >= R_phi >= R2 >= R_J and box bounds "
                         "(gap metrics >= -target, R_full <= ln|D|-target, "
                         "R_phi <= n ln7-target) are proven; R_full has no universal "
                         "ordering below R2/RJ."),
    }
    chk("n24_Rphi_positive", td24["R_phi"] > 0)
    chk("n24_Rphi_ge_R2_ge_RJ", td24["R_phi"] >= td24["R2"] >= td24["R_J"])
    chk("n24_Rphi_le_HminusL", td24["R_phi"] <= td24["HminusL"])
    chk("n24_HminusL_equals_lnZ", abs(td24["HminusL"] - td24["Z"].ln()) < Decimal("1e-70"))
    chk("n24_Rfull_le_lnD_minus_target",
        td24["R_full"] <= Decimal(22899).ln() - td24["target"])
    chk("n24_Rphi_le_nln7_minus_target",
        td24["R_phi"] <= Decimal(24) * Decimal(7).ln() - td24["target"])

    out["all_checks_ok"] = all(c["ok"] for c in CHECKS)
    out["n_checks"] = len(CHECKS)
    out["checks"] = CHECKS
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "02_theory_predictions.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("checks", out["n_checks"], "all_ok", out["all_checks_ok"],
          "secs", round(out["secs_total"], 2))
    print("line Decimal80:", {k: dstr(tdline[k], 30) for k in METRIC_KEYS})
    print("n24 Decimal80:")
    for k in METRIC_KEYS:
        print("  %-8s %s" % (k, dstr(td24[k], 70)))
    print("old n24 Decimal80:")
    for k in METRIC_KEYS:
        print("  %-8s %s" % (k, dstr(td_old[k], 70)))
    print("delta new-old:")
    for k in METRIC_KEYS:
        print("  %-8s %s" % (k, cmp[k]["delta_new_minus_old_decimal80"]))
    print("Rphi improvement", dstr(improve_phi, 40))
    print("Z new-old diff", dstr(td24["Z"] - td_old["Z"], 12),
          "HminusL diff", dstr(td24["HminusL"] - td_old["HminusL"], 12))
    print("tradeoffs", out["honest_tradeoffs"])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
