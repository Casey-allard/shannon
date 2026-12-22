#!/usr/bin/env python3
"""Phase 70 c7-e-w3: additive-product theory, exact n21/n24 predictions, old-record comparison.

From the verified n18 D2069 baseline (script 01) and factors:
  * line L = (1,2,3)  (rank 1, D 3)
  * K6min           (rank 2, D 11)
construct contiguous block-diagonal products
  n21 = n18(D2069) (+) line        (rank 7, D 2069*3  = 6207)
  n24 = n18(D2069) (+) K6min       (rank 8, D 2069*11 = 22759)
and verify exactly: rank, D by MITM and by Cartesian product, hitting by brute
over every nonzero codeword (823542 / 5764800), all metrics by float trie and
Decimal-80 trie, exact additivity residuals, Z/C_full multiplicativity,
block-interleaving invariance.  Then recompute the old n21/n24 records from
their factors (n15 D563 (+) K6min, n15 D563 (+) n9C1) with the same library and
compare every metric, including regressions.

Only own_lib.py / factors.py of this member are imported.  No evaluator code
from w1/w2/w5 is used.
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

checks = []


def chk(name, cond, detail=None):
    checks.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL:", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def dec_metrics(td):
    return {k: dstr(td[k], 80) for k in METRIC_KEYS}


def flt_metrics(tf):
    return {k: float(tf[k]) for k in METRIC_KEYS}


def hitting_chunked(K, chunk=200000):
    """Brute bad/hit counts over all 7^rank - 1 nonzero codewords, chunked."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    total = 7 ** r - 1
    bad = 0
    hit_min = None
    hit_max = None
    hit_sum = 0
    hist = np.zeros(n + 1, dtype=np.int64)
    start = 1
    while start <= total:
        stop = min(total + 1, start + chunk)
        idx = np.arange(start, stop, dtype=np.int64)
        coeffs = np.empty((len(idx), r), dtype=np.int64)
        z = idx.copy()
        for j in range(r - 1, -1, -1):
            coeffs[:, j] = z % 7
            z //= 7
        V = (coeffs @ K) % 7
        hits = ((V == 3) | (V == 4)).sum(axis=1)
        bad += int(np.sum(hits == 0))
        hmin = int(hits.min())
        hmax = int(hits.max())
        hit_min = hmin if hit_min is None else min(hit_min, hmin)
        hit_max = hmax if hit_max is None else max(hit_max, hmax)
        hit_sum += int(hits.sum())
        hist += np.bincount(hits, minlength=n + 1)[: n + 1]
        start = stop
    return {
        "rank": int(r), "n": int(n), "nonzero_codewords": int(total),
        "bad": int(bad), "hit_min": hit_min, "hit_max": hit_max,
        "hit_mean": hit_sum / total,
        "hit_hist": {str(i): int(c) for i, c in enumerate(hist) if c},
    }


def factor_summary(tag, K, recorded=None, do_decimal=True):
    R, piv = L.rref_gf7(K)
    rk = len(piv)
    hit = L.hitting_brute(K)
    D, wt = L.mitm_D(K, return_weights=True)
    hist = L.weight_hist(wt, K.shape[1])
    tf = L.trie_float(D)
    res = {
        "K": K.tolist(), "rref": R.tolist(), "pivots": [int(p) for p in piv],
        "rank": int(rk), "D": int(D.shape[0]),
        "D_weight_hist": {str(k): v for k, v in hist.items()},
        "hitting": {"nonzero_codewords": hit["n_nonzero_codewords"], "bad": hit["bad"],
                    "hit_min": hit["hit_min"], "hit_max": hit["hit_max"]},
        "float": flt_metrics(tf),
    }
    chk(f"{tag}_rank", rk == K.shape[0], [int(rk), int(K.shape[0])])
    chk(f"{tag}_hitting_bad0", hit["bad"] == 0, hit["bad"])
    if do_decimal:
        td = L.trie_decimal(D, prec=80)
        res["decimal80"] = dec_metrics(td)
        if recorded:
            diffs = {k: abs(res["float"][k] - recorded[k]) for k in recorded
                     if k in res["float"]}
            res["recorded_float_diffs"] = diffs
            for k, d in diffs.items():
                chk(f"{tag}_recorded_{k}", d < 2e-11, {"diff": d, "computed": res["float"][k],
                                                        "recorded": recorded[k]})
    return res


def main():
    t_all = time.time()
    getcontext().prec = 80
    out = {"phase": 70, "member": "c7-e-w3", "script": "02_theory_and_predictions.py",
           "python": sys.version.split()[0]}
    with open(os.path.join(OUT, "01_verify_n18_D2069.json")) as fh:
        v18 = json.load(fh)
    chk("01_baseline_checks_all_ok", v18["all_checks_ok"])

    # ======================================================================
    # 1. factors
    # ======================================================================
    line = factor_summary("line", F.KLINE, F.RECORDED_LINE)
    k6 = factor_summary("k6min", F.K6MIN, F.RECORDED_K6MIN)
    k15 = factor_summary("n15_D563", F.K15_D563)
    k9 = factor_summary("n9_C1", F.K9_C1)
    out["factors"] = {"line": line, "K6min": k6, "n15_D563": k15, "n9_C1": k9}
    # recorded factor facts
    chk("line_rank1_D3", line["rank"] == 1 and line["D"] == 3)
    chk("k6min_rank2_D11", k6["rank"] == 2 and k6["D"] == 11)
    chk("n15_rank5_D563", k15["rank"] == 5 and k15["D"] == 563)
    chk("n9_rank3_D41", k9["rank"] == 3 and k9["D"] == 41)
    # K15 row space equals the Phase-69/67 canonical RREF (pivots [0,1,2,5,9])
    R15, piv15 = L.rref_gf7(F.K15_D563)
    chk("n15_rref_pivots_0_1_2_5_9", [int(p) for p in piv15] == [0, 1, 2, 5, 9],
        [int(p) for p in piv15])
    # K6min brief rows (RREF, pivots [0,1]) vs the Phase-68 published K6min
    # basis rows [[0,0,0,1,2,3],[3,1,2,0,0,1]]: these are DIFFERENT codes (not
    # row-equivalent and not related by any column permutation times sign gauge),
    # yet they have the same weight enumerator and identical trie metrics at
    # Decimal-80.  Phase70 brief pins the RREF rows; we use those.
    K6_p68 = np.array([[0, 0, 0, 1, 2, 3], [3, 1, 2, 0, 0, 1]], dtype=np.int64)
    D_p68 = L.mitm_D(K6_p68)
    td_p68 = L.trie_decimal(D_p68, prec=80)
    k6_variant_equal = (
        L.rref_key(F.K6MIN) != L.rref_key(K6_p68)
        and D_p68.shape[0] == 11
        and L.weight_hist(np.count_nonzero(D_p68, axis=1), 6)
            == {int(k): v for k, v in k6["D_weight_hist"].items()}
        and abs(td_p68["R_phi"] - Decimal(k6["decimal80"]["R_phi"])) < Decimal("1e-77"))
    chk("k6min_phase68_variant_same_metrics_different_code", k6_variant_equal)
    out["k6min_phase68_variant"] = {
        "K": K6_p68.tolist(), "same_code": bool(L.rref_key(F.K6MIN) == L.rref_key(K6_p68)),
        "D": int(D_p68.shape[0]),
        "weight_hist": {str(k): v for k, v in L.weight_hist(
            np.count_nonzero(D_p68, axis=1), 6).items()},
        "Rphi_decimal80": dstr(td_p68["R_phi"], 80),
        "note": "Phase68 published a different rank-2 length-6 code with the same weight "
                "enumerator and identical Decimal-80 trie metrics; Phase70 brief uses the "
                "RREF rows in K6MIN. R_phi is the same either way to 80 digits.",
    }

    # ======================================================================
    # 2. construct contiguous block-diagonal products
    # ======================================================================
    K18 = F.K18_D2069
    K21 = L.block_diag_product(K18, F.KLINE)
    K24 = L.block_diag_product(K18, F.K6MIN)
    # old records rebuilt from their factors
    K21_old = L.block_diag_product(F.K15_D563, F.K6MIN)
    K24_old = L.block_diag_product(F.K15_D563, F.K9_C1)
    out["K21_rows"] = K21.tolist()
    out["K24_rows"] = K24.tolist()

    # ---- helper: evaluate a product end-to-end ---------------------------
    def eval_product(tag, K, factorA, factorB, factor_names, D18=None):
        res = {"n": int(K.shape[1]), "K_rows": K.tolist()}
        R, piv = L.rref_gf7(K)
        res["rank"] = int(len(piv))
        res["pivots"] = [int(p) for p in piv]
        res["rref_rowspace_key"] = [[int(x) for x in row] for row in R]
        chk(f"{tag}_rank", len(piv) == factorA["rank"] + factorB["rank"],
            {"rank": int(len(piv)), "sum_ranks": factorA["rank"] + factorB["rank"]})
        res["rank_additive"] = bool(len(piv) == factorA["rank"] + factorB["rank"])
        # -- D by MITM --
        D, wt = L.mitm_D(K, return_weights=True)
        res["D_mitm"] = int(D.shape[0])
        res["D_expected"] = factorA["D"] * factorB["D"]
        chk(f"{tag}_D_mitm_size", D.shape[0] == res["D_expected"],
            {"D": int(D.shape[0]), "product": res["D_expected"]})
        chk(f"{tag}_D_kernel", not np.any((D.astype(np.int64) @ K.T) % 7))
        Dset = set(map(tuple, D.tolist()))
        chk(f"{tag}_D_no_duplicates", len(Dset) == D.shape[0])
        chk(f"{tag}_D_negation_closed", all(tuple(-x for x in d) in Dset for d in Dset))
        # -- D as Cartesian product of factor D sets --
        DA = L.mitm_D(factorA["K"])
        DB = L.mitm_D(factorB["K"])
        Dcart = L.cartesian_D(DA, DB)
        res["D_cartesian_size"] = int(Dcart.shape[0])
        res["D_equals_cartesian_product"] = bool(L.set_equal_rows(D, Dcart))
        res["D_cartesian_in_kernel"] = bool(
            not np.any((Dcart.astype(np.int64) @ K.T) % 7))
        chk(f"{tag}_D_equals_cartesian_product", res["D_equals_cartesian_product"])
        chk(f"{tag}_D_cartesian_in_kernel", res["D_cartesian_in_kernel"])
        # weight histogram = additive convolution of factor weight histograms
        hist = L.weight_hist(wt, K.shape[1])
        conv = {}
        for wa, ca in factorA["D_weight_hist"].items():
            for wb, cb in factorB["D_weight_hist"].items():
                conv[int(wa) + int(wb)] = conv.get(int(wa) + int(wb), 0) + ca * cb
        res["D_weight_hist_equals_convolution"] = (hist == conv)
        chk(f"{tag}_D_weight_hist_convolution", hist == conv)
        res["D_weight_hist"] = {str(k): v for k, v in hist.items()}
        # -- hitting: brute every nonzero codeword --
        t0 = time.time()
        hit = hitting_chunked(K)
        t_hit = time.time() - t0
        res["hitting_brute"] = hit
        res["secs_hitting"] = t_hit
        chk(f"{tag}_hitting_nonzero_count", hit["nonzero_codewords"] == 7 ** len(piv) - 1,
            hit["nonzero_codewords"])
        chk(f"{tag}_hitting_bad0", hit["bad"] == 0, hit["bad"])
        # sanity: uniform coordinate values => mean hits = n*(2/7)*7^r/(7^r-1)
        exp_mean = K.shape[1] * (2.0 / 7.0) * (7 ** len(piv)) / (7 ** len(piv) - 1)
        res["hitting_expected_mean"] = exp_mean
        chk(f"{tag}_hitting_mean_sanity", abs(hit["hit_mean"] - exp_mean) < 1e-9,
            {"mean": hit["hit_mean"], "expected": exp_mean})
        # theory: bad_nonzero(product) = (badA+1)(badB+1)-1 with factor bad = 0
        pred_bad = (factorA["hitting"]["bad"] + 1) * (factorB["hitting"]["bad"] + 1) - 1
        res["hitting_theory_predicted_bad"] = int(pred_bad)
        chk(f"{tag}_hitting_equals_theory", hit["bad"] == pred_bad,
            {"brute": hit["bad"], "theory": int(pred_bad)})
        # -- float trie on the full product D --
        tf = L.trie_float(D)
        res["float"] = flt_metrics(tf)
        # -- Decimal-80 trie on the full product D --
        t0 = time.time()
        td = L.trie_decimal(D, prec=80)
        t_td = time.time() - t0
        res["decimal80"] = dec_metrics(td)
        res["secs_trie_decimal80"] = t_td
        # -- predicted additive values (factor float / Decimal sums) --
        pred_float = {}
        pred_dec = {}
        for k in METRIC_KEYS:
            if k in ("Z", "C_full"):
                pred_float[k] = factorA["float"][k] * factorB["float"][k]
                pred_dec[k] = Decimal(factorA["decimal80"][k]) * Decimal(factorB["decimal80"][k])
            else:
                pred_float[k] = factorA["float"][k] + factorB["float"][k]
                pred_dec[k] = Decimal(factorA["decimal80"][k]) + Decimal(factorB["decimal80"][k])
        res["additive_predicted_float"] = pred_float
        res["additive_predicted_decimal80"] = {k: dstr(v, 80) for k, v in pred_dec.items()}
        resid = {}
        for k in METRIC_KEYS:
            if k in ("Z", "C_full"):
                rf = abs(td[k] - pred_dec[k]) / abs(pred_dec[k])
                resid[k] = dstr(rf, 12)
                chk(f"{tag}_additivity_{k}", rf < Decimal("1e-70"), dstr(rf, 12))
            else:
                rd = abs(td[k] - pred_dec[k])
                resid[k] = dstr(rd, 12)
                chk(f"{tag}_additivity_{k}", rd < Decimal("1e-70"), dstr(rd, 12))
            chk(f"{tag}_float_vs_additive_pred_{k}",
                abs(tf[k] - pred_float[k]) < 1e-11,
                {"direct": tf[k], "pred": pred_float[k]})
        res["additivity_decimal80_residuals"] = resid
        res["additivity_float_residuals"] = {k: abs(tf[k] - pred_float[k]) for k in METRIC_KEYS}
        # -- interleaving invariance (block coordinate shuffles; internal order kept) --
        rng = np.random.default_rng(7003 + K.shape[1])
        nA = np.asarray(factorA["K"]).shape[1]
        nB = np.asarray(factorB["K"]).shape[1]
        inter = []
        for trial in range(6):
            # choose interleaving positions of A-block within n coordinates
            posA = np.sort(rng.choice(K.shape[1], nA, replace=False))
            posB = np.array([i for i in range(K.shape[1]) if i not in set(posA.tolist())])
            perm = np.empty(K.shape[1], dtype=np.int64)
            perm[posA] = np.arange(nA)
            perm[posB] = nA + np.arange(nB)
            Dp = D[:, perm]
            tfp = L.trie_float(Dp)
            diffs = {k: abs(tfp[k] - pred_float[k])
                     for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]}
            ok = all(v < 1e-11 for v in diffs.values())
            inter.append({"posA": posA.tolist(), "max_abs_diff": max(diffs.values()),
                          "diffs": diffs, "ok": ok})
            chk(f"{tag}_interleaving_{trial}", ok, max(diffs.values()))
        res["interleaving_invariance"] = {
            "n_trials": len(inter), "all_ok": all(x["ok"] for x in inter),
            "max_abs_diff_over_trials": max(x["max_abs_diff"] for x in inter),
            "note": "block-diagonal independent factors; any interleaving of the two "
                    "blocks keeps Z,C_full and all trie metrics invariant (only internal "
                    "factor coordinate order matters).",
        }
        return res

    n21_new = eval_product("n21_new", K21, {
        "rank": v18["rank"], "D": v18["D"]["size"], "K": K18,
        "D_weight_hist": v18["D"]["weight_hist"],
        "hitting": {"bad": v18["hitting"]["bad"]},
        "float": v18["float"], "decimal80": v18["decimal80"],
    }, line, ("n18_D2069", "line"))
    n24_new = eval_product("n24_new", K24, {
        "rank": v18["rank"], "D": v18["D"]["size"], "K": K18,
        "D_weight_hist": v18["D"]["weight_hist"],
        "hitting": {"bad": v18["hitting"]["bad"]},
        "float": v18["float"], "decimal80": v18["decimal80"],
    }, k6, ("n18_D2069", "K6min"))
    out["n21_new"] = n21_new
    out["n24_new"] = n24_new

    # ---- compare with brief predicted float values ------------------------
    pred21_rec = F.RECORDED_PRED_N21
    pred24_rec = F.RECORDED_PRED_N24
    for tag, res, rec in [("n21_new", n21_new, pred21_rec),
                          ("n24_new", n24_new, pred24_rec)]:
        diffs = {}
        for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]:
            diffs[k] = abs(res["float"][k] - rec[k])
            chk(f"{tag}_brief_predicted_{k}", diffs[k] < 2e-11,
                {"computed": res["float"][k], "brief": rec[k], "absdiff": diffs[k]})
        chk(f"{tag}_rank_{rec['rank']}", res["rank"] == rec["rank"], res["rank"])
        chk(f"{tag}_D_{rec['D']}", res["D_mitm"] == rec["D"], res["D_mitm"])
        res["brief_predicted_float_diffs"] = diffs

    # ======================================================================
    # 3. old records recomputed from their factors (same library)
    # ======================================================================
    old21 = eval_product_old = None

    def eval_old(tag, K, factorA, factorB, D_expected, rank_expected=None):
        res = {"n": int(K.shape[1]), "K_rows": K.tolist()}
        R, piv = L.rref_gf7(K)
        res["rank"] = int(len(piv))
        res["pivots"] = [int(p) for p in piv]
        chk(f"{tag}_rank", res["rank"] == factorA["rank"] + factorB["rank"], res["rank"])
        if rank_expected is not None:
            chk(f"{tag}_rank_recorded", res["rank"] == rank_expected, res["rank"])
        D, wt = L.mitm_D(K, return_weights=True)
        res["D"] = int(D.shape[0])
        chk(f"{tag}_D", D.shape[0] == D_expected == factorA["D"] * factorB["D"],
            {"D": int(D.shape[0]), "expected": D_expected})
        hit = hitting_chunked(K)
        res["hitting_brute"] = hit
        chk(f"{tag}_hitting_bad0", hit["bad"] == 0, hit["bad"])
        tf = L.trie_float(D)
        td = L.trie_decimal(D, prec=80)
        res["float"] = flt_metrics(tf)
        res["decimal80"] = dec_metrics(td)
        # additive prediction from factors
        pred_dec = {}
        for k in METRIC_KEYS:
            if k in ("Z", "C_full"):
                pred_dec[k] = Decimal(factorA["decimal80"][k]) * Decimal(factorB["decimal80"][k])
            else:
                pred_dec[k] = Decimal(factorA["decimal80"][k]) + Decimal(factorB["decimal80"][k])
        res["additive_predicted_decimal80"] = {k: dstr(v, 80) for k, v in pred_dec.items()}
        res["additivity_decimal80_residuals"] = {
            k: dstr(abs(td[k] - pred_dec[k]), 12) for k in METRIC_KEYS}
        chk(f"{tag}_additivity", all(abs(td[k] - pred_dec[k]) < Decimal("1e-70")
                                     for k in METRIC_KEYS))
        return res

    old21 = eval_old("n21_old", K21_old, k15, k6, 6193, rank_expected=7)
    old24 = eval_old("n24_old", K24_old, k15, k9, 23083, rank_expected=8)
    out["old_records"] = {"n21_old_n15D563_x_K6min": old21,
                          "n24_old_n15D563_x_n9C1": old24}
    # recorded old Rphi values from brief
    for tag, res, rec in [("n21_old", old21, F.RECORDED_OLD_N21),
                          ("n24_old", old24, F.RECORDED_OLD_N24)]:
        d = abs(res["float"]["R_phi"] - rec)
        res["brief_recorded_R_phi"] = rec
        res["brief_recorded_minus_computed_float"] = rec - res["float"]["R_phi"]
        chk(f"{tag}_brief_recorded_Rphi_within_1e-12", d < 1e-12,
            {"computed": res["float"]["R_phi"], "brief": rec, "absdiff": d})

    # ======================================================================
    # 4. comparison new vs old, per metric
    # ======================================================================
    def compare(new, old, rec_new_phi, rec_old_phi):
        cmp = {}
        better_is_lower = ["R_phi", "R2", "R_J", "R_full"]  # 'rate' quantities: lower better
        for k in METRIC_KEYS:
            dn = Decimal(new["decimal80"][k])
            do = Decimal(old["decimal80"][k])
            delta = dn - do
            cmp[k] = {
                "new_decimal80": new["decimal80"][k],
                "old_decimal80": old["decimal80"][k],
                "new_float": new["float"][k],
                "old_float": old["float"][k],
                "delta_new_minus_old_decimal80": dstr(delta, 40),
                "delta_new_minus_old_float": float(delta),
            }
            if k in better_is_lower:
                cmp[k]["better"] = "new" if delta < 0 else ("old" if delta > 0 else "tie")
            else:
                # Ea,target,Z,C_full are auxiliary quantities, not objective directions
                cmp[k]["direction"] = "auxiliary (not an objective)"
        # float-encoded brief values for reference
        cmp["brief_recorded_new_minus_old_Rphi"] = rec_new_phi - rec_old_phi
        cmp["computed_new_minus_old_Rphi_decimal80"] = dstr(
            Decimal(new["decimal80"]["R_phi"]) - Decimal(old["decimal80"]["R_phi"]), 50)
        cmp["computed_new_minus_old_Rphi_float"] = new["float"]["R_phi"] - old["float"]["R_phi"]
        cmp["new_Rphi_per_symbol"] = new["float"]["R_phi"] / new["n"]
        cmp["old_Rphi_per_symbol"] = old["float"]["R_phi"] / old["n"]
        return cmp

    cmp21 = compare(n21_new, old21, F.RECORDED_NEW_N21, F.RECORDED_OLD_N21)
    cmp24 = compare(n24_new, old24, F.RECORDED_NEW_N24, F.RECORDED_OLD_N24)
    out["comparison"] = {"n21_new_vs_old": cmp21, "n24_new_vs_old": cmp24}

    # record-claim checks (Rphi only; exact Decimal)
    for tag, new, old, oldabs in [
        ("n21", n21_new, old21, F.OLD_ABS_N21_D153_X_C1),
        ("n24", n24_new, old24, F.OLD_N24_D153_SQ),
    ]:
        phi_new = Decimal(new["decimal80"]["R_phi"])
        phi_old = Decimal(old["decimal80"]["R_phi"])
        chk(f"{tag}_new_Rphi_below_old_record", phi_new < phi_old,
            {"new": str(phi_new), "old": str(phi_old)})
        chk(f"{tag}_new_Rphi_below_previous_absolute_record", phi_new < Decimal(str(oldabs)))
        chk(f"{tag}_new_Rphi_positive", phi_new > Decimal("0.429682791149"))
    # Z / HminusL exact identity between new and old same-n records
    out["Z_identity_new_vs_old"] = {}
    for tag, new, old in [("n21", n21_new, old21), ("n24", n24_new, old24)]:
        dz = abs(Decimal(new["decimal80"]["Z"]) - Decimal(old["decimal80"]["Z"]))
        dh = abs(Decimal(new["decimal80"]["HminusL"]) - Decimal(old["decimal80"]["HminusL"]))
        out["Z_identity_new_vs_old"][tag] = {
            "Z_new_decimal80": new["decimal80"]["Z"],
            "Z_old_decimal80": old["decimal80"]["Z"],
            "abs_diff_Z": dstr(dz, 12),
            "HminusL_new_decimal80": new["decimal80"]["HminusL"],
            "HminusL_old_decimal80": old["decimal80"]["HminusL"],
            "abs_diff_HminusL": dstr(dh, 12),
            "C_full_new": new["decimal80"]["C_full"],
            "C_full_old": old["decimal80"]["C_full"],
            "note": "Z and HminusL = ln Z are exactly equal to the old same-n record: "
                    "Z is multiplicative and Z(n18 D2069)=Z(n18 D1689)=Z(n15 D563)*Z(line) "
                    "algebraically (weight-enumerator difference vanishes mod the minimal "
                    "polynomial of u). C_full differs because C_full is multiplicative with "
                    "different factor values.",
        }
        chk(f"{tag}_Z_new_equals_old", dz < Decimal("1e-75"), dstr(dz, 12))
        chk(f"{tag}_HminusL_new_equals_old", dh < Decimal("1e-75"), dstr(dh, 12))

    # honest tradeoffs
    out["honest_tradeoffs"] = {
        "n21": {
            "improves_vs_old": [k for k in ["R_phi", "R2", "R_J", "R_full"]
                               if cmp21[k]["better"] == "new"],
            "regresses_vs_old": [k for k in ["R_phi", "R2", "R_J", "R_full"]
                                if cmp21[k]["better"] == "old"],
        },
        "n24": {
            "improves_vs_old": [k for k in ["R_phi", "R2", "R_J", "R_full"]
                               if cmp24[k]["better"] == "new"],
            "regresses_vs_old": [k for k in ["R_phi", "R2", "R_J", "R_full"]
                                if cmp24[k]["better"] == "old"],
        },
        "convention": "R_phi, R2, R_J, R_full are 'gap' quantities: lower is better "
                      "(R_phi <= 0 would be the target). Ea,target,Z,C_full are "
                      "auxiliary; Z and C_full are multiplicative across factors.",
    }

    # ======================================================================
    # 5. theory statements with the verified numerical witnesses
    # ======================================================================
    out["theory"] = {
        "direct_sum_rank": "rank(K1 (+) K2) = rank(K1)+rank(K2); pivots = block2-shifted "
                           "pivots. Verified: n21 rank 6+1=7, n24 rank 6+2=8; old n21 5+2=7, "
                           "old n24 5+3=8.",
        "D_product": "For block-diagonal K = K1 (+) K2, D(K) = K^perp cap {0,+-1}^(n1+n2) "
                     "= {(d1,d2): d1 in D(K1), d2 in D(K2)} = D1 x D2 exactly. Verified as "
                     "sets for all four products (new n21 2069*3=6207, new n24 2069*11=22759, "
                     "old n21 563*11=6193, old n24 563*41=23083); weight histograms equal "
                     "additive convolutions.",
        "hitting_additive": "A product word (c1,c2) is bad iff c1 has no coordinate in "
                            "{+-3} and c2 has no coordinate in {+-3} (zero vector counts as "
                            "bad). Hence bad_nonzero(K1(+)K2) = (bad1+1)(bad2+1)-1. With "
                            "bad1=bad2=0 the product is hitting automatically. Verified by "
                            "brute over all nonzero codewords: new n21 bad 0/823542, new n24 "
                            "bad 0/5764800 (and old records likewise).",
        "metric_additivity": "For D = D1 x D2 with p(d1,d2)=p1(d1)p2(d2) (Z=Z1*Z2), any "
                             "sequential trie order that keeps the internal order of each "
                             "block (any block interleaving) gives at every level the same "
                             "conditional collision C_i distribution as the factor that owns "
                             "that coordinate. Therefore R_phi=sum E[phi(C_i)]-target, "
                             "R2=sum E[-ln C_i]-target, R_J=-sum ln E[C_i]-target and "
                             "H-L=sum E[H(ratio)]-target=ln Z are exactly additive; "
                             "R_full=-ln C_full-target is additive because "
                             "C_full=sum p^2=C1*C2; E_a and target are additive; Z and C_full "
                             "are multiplicative.",
        "proven_chain": "Only HminusL = ln Z >= R_phi >= R2 >= R_J and box bounds "
                        "(R_phi,R2,R_J,R_full >= -target, R_full <= ln|D|-target, "
                        "R_phi <= n ln7 - target) are proven; R_full is not universally "
                        "ordered below R2/RJ.",
        "Z_exact_identity_old_new_n18": "Weight enumerators of D2069 and D1689 differ, but "
                                        "Z is a polynomial in u=1/(2cos(pi/7)) (minimal "
                                        "relation u^3-2u^2-u+1=0) and the difference "
                                        "polynomial reduces to zero; hence Z and HminusL=ln Z "
                                        "are exactly equal.",
    }
    chk("n21_new_rank7", n21_new["rank"] == 7)
    chk("n24_new_rank8", n24_new["rank"] == 8)
    chk("n21_new_D6207", n21_new["D_mitm"] == 6207)
    chk("n24_new_D22759", n24_new["D_mitm"] == 22759)
    chk("n21_new_hitting_823542_bad0", n21_new["hitting_brute"]["nonzero_codewords"] == 823542
        and n21_new["hitting_brute"]["bad"] == 0)
    chk("n24_new_hitting_5764800_bad0", n24_new["hitting_brute"]["nonzero_codewords"] == 5764800
        and n24_new["hitting_brute"]["bad"] == 0)

    out["all_checks_ok"] = all(c["ok"] for c in checks)
    out["n_checks"] = len(checks)
    out["checks"] = checks
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "02_theory_and_predictions.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("checks", out["n_checks"], "all_ok", out["all_checks_ok"],
          "secs", round(out["secs_total"], 2))
    for tag in ["n21_new", "n24_new"]:
        r = out[tag]
        print(tag, "rank", r["rank"], "D", r["D_mitm"], "hitting",
              r["hitting_brute"]["bad"], "/", r["hitting_brute"]["nonzero_codewords"])
        for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
            print(f"   {k:8s} float={r['float'][k]!r}")
    for tag in ["n21_old_n15D563_x_K6min", "n24_old_n15D563_x_n9C1"]:
        r = out["old_records"][tag]
        print("OLD", tag, "rank", r["rank"], "D", r["D"], "bad", r["hitting_brute"]["bad"])
        print("   R_phi", r["float"]["R_phi"], "R2", r["float"]["R2"], "RJ", r["float"]["R_J"],
              "Rfull", r["float"]["R_full"])
    for tag, c in [("n21", cmp21), ("n24", cmp24)]:
        print("COMPARE", tag)
        for k in ["R_phi", "R2", "R_J", "R_full"]:
            print(f"   {k:6s} new={c[k]['new_float']!r} old={c[k]['old_float']!r} "
                  f"delta={c[k]['delta_new_minus_old_float']!r} better={c[k]['better']}")
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
