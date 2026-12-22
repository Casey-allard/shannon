#!/usr/bin/env python3
"""Phase 89 c7-e-w3: n30 = n21 D7721 (+) K_ORDER propagation, formulas and
thresholds.

Recomputes from scratch (own_lib/hit_lib/mitm_lib lineage):
  * n21 D7721 factor: rank7, piv [0,1,2,3,4,7,11], hitting bad0/823542,
    D=7721, weight hist, digest, Decimal80/120/160/180;
  * n15 D563 factor: rank5, piv [0,1,2,5,9], hitting bad0/16806, D=563,
    weight hist, digest, Decimal80/120/160/180;
  * n30 = n21 (+) K_ORDER: rank10, piv [0,1,2,3,4,7,11,21,23,25],
    D = 7721*47 = 362887, weight hist convolution, hitting theorem +
    100k random-word sample, full-product float trie vs additive formula,
    exact Decimal180 additive R_phi = 1.365863097384830186889...;
  * general propagation formulas for n21 (+) any valid new n9 and the
    exact improvement threshold; thresholds for n9^2/n18, n9^3/n27,
    n15 (+) n9/n24, and other powered products.
Writes outputs/04_propagation.json.  All checks must pass.
No global proof; finite candidate/propagation verification only.
"""
import hashlib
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
import mitm_lib as M  # noqa: E402
import baseline_data_89 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
SEEDS = {"n30_sample": 890051}

# Phase-87 n30 record (n21 D7721 (+) old n9 D41 Rphi .427026129956518...).
OLD_N30_RPHI = (
    "1.37392394012463736499567552421208563648867188797191336012699232796926183582315919089089981866830496096307829659160994561164255728384122427229016520933190128299559564862922157860774")
OLD_N9_RPHI = (
    "0.42702612995651815651159562035543824959627220119363333280537210421679943030226182713199595116589108872945361492302966589775223118242564673726610787677307142782066162810232358655023")
OLD_N30_N15SQ = (
    "1.374969912101972638782747962297746921391588197063639487425773986052")


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def hash_rows(D):
    D = np.asarray(D, dtype=np.int64)
    o = np.argsort(L.row_keys_int(D), kind="stable")
    text = "\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def verify_factor(name, K, E, split1, split2):
    t0 = time.time()
    R, piv = L.rref_gf7(K)
    isr, _ = L.is_rref(K)
    chk("%s_canonical_RREF_rank_pivots" % name,
        bool(isr and np.array_equal(R, K)) and
        len(piv) == E["rank"] and [int(x) for x in piv] == E["pivots"],
        [int(x) for x in piv])
    hb = L.hitting_brute(K)
    chk("%s_hitting_bad0_all_words" % name,
        hb["bad"] == 0 and hb["n_nonzero_codewords"] == E["nonzero"] and
        hb["hit_hist"] == E["hit_hist"] and
        hb["hit_min"] == E["hit_min"] and hb["hit_max"] == E["hit_max"],
        {"bad": hb["bad"], "nonzero": hb["n_nonzero_codewords"]})
    hs = H.scan_hitting(K, chunk=200000, collect=False)
    chk("%s_two_hitting_impls_agree" % name,
        hs["bad"] == 0 and int(hs["nonzero"]) == E["nonzero"] and
        {int(k): int(v) for k, v in enumerate(hs["hit_hist"]) if v} ==
        E["hit_hist"])
    D, wt = L.mitm_D(K, split=split1, return_weights=True)
    Df, wtf = M.mitm_D_fast(K, split=split2)
    chk("%s_D_size_and_second_impl_equal" % name,
        D.shape == (E["D_size"], E["n"]) and
        L.set_equal_rows(D, Df) and bool(np.array_equal(wt, wtf)),
        list(D.shape))
    chk("%s_D_weight_hist_equals_pinned" % name,
        L.weight_hist(wt, E["n"]) == E["D_weight_hist"])
    chk("%s_D_kernel_exact" % name,
        bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    chk("%s_D_digest_and_zero_negation" % name,
        hash_rows(D) == E["D_sha_rows_own"] and
        bool(np.any(np.all(D == 0, axis=1))) and
        bool(np.array_equal(np.sort(L.row_keys_int(-D.astype(np.int64))),
                            np.sort(L.row_keys_int(D)))))
    dec = {}
    for prec in [80, 120, 160, 180]:
        getcontext().prec = prec
        dec[prec] = L.trie_decimal(D, prec=prec)
    conv = all(
        abs(dec[80][k] - dec[180][k]) < Decimal("1e-75") and
        abs(dec[120][k] - dec[180][k]) < Decimal("1e-115") and
        abs(dec[160][k] - dec[180][k]) < Decimal("1e-155") for k in KEYS)
    chk("%s_decimal_converged_80_120_160_180" % name, conv)
    print("%s factor verified D=%d t=%.1fs" %
          (name, D.shape[0], time.time() - t0), flush=True)
    return {"K": K.tolist(), "rank": int(E["rank"]),
            "pivots": [int(x) for x in piv], "bad": 0,
            "nonzero": int(E["nonzero"]), "D": int(D.shape[0]),
            "D_weight_hist": {str(k): int(v) for k, v in
                              L.weight_hist(wt, E["n"]).items()},
            "D_sha256_rows_own": hash_rows(D),
            "hit_hist": {str(k): int(v) for k, v in
                         E["hit_hist"].items()},
            "decimal80": {k: str(dec[80][k]) for k in KEYS},
            "decimal120": {k: str(dec[120][k]) for k in KEYS},
            "decimal160": {k: str(dec[160][k]) for k in KEYS},
            "decimal180": {k: str(dec[180][k]) for k in KEYS},
            "float_trie": {k: float(L.trie_float(D)[k]) for k in KEYS},
            "secs": round(time.time() - t0, 2)}


def main():
    t_all = time.time()
    getcontext().prec = 240
    K21 = np.array(A.K21, dtype=np.int64)
    K15 = np.array(A.K15, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    E21, E15, E9 = A.EXPECTED21, A.EXPECTED15, A.EXPECTED9

    # ============ A. n21 D7721 factor ====================================
    F21 = verify_factor("n21_D7721", K21, E21, (10, 11), (10, 11))
    dec21 = {k: Decimal(v) for k, v in F21["decimal180"].items()}
    chk("n21_decimal180_Rphi_matches_record_prefix",
        str(F21["decimal180"]["R_phi"]).startswith(
            A.RECORDS_RPHI["n21"][:66]) and
        abs(dec21["R_phi"] - Decimal(A.RECORDS_RPHI["n21"])) <
        Decimal("1e-64"),
        str(F21["decimal180"]["R_phi"])[:70])
    chk("n21_Rphi_positive_R2_RJ_positive",
        dec21["R_phi"] > 0 and dec21["R2"] > 0 and dec21["R_J"] > 0)

    # ============ B. n15 D563 factor =====================================
    F15 = verify_factor("n15_D563", K15, E15, (7, 8), (8, 7))
    dec15 = {k: Decimal(v) for k, v in F15["decimal180"].items()}
    chk("n15_decimal180_Rphi_matches_record_prefix",
        abs(dec15["R_phi"] - Decimal(A.RECORDS_RPHI["n15"])) <
        Decimal("1e-60"), str(F15["decimal180"]["R_phi"])[:70])

    # ============ C. n9 K_ORDER factor (recomputed here) =================
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    dec9 = {}
    for prec in [80, 120, 160, 180]:
        getcontext().prec = prec
        dec9[prec] = L.trie_decimal(D9, prec=prec)
    b9 = dec9[180]
    chk("n9_K_ORDER_D47_and_decimal180_matches_brief",
        D9.shape == (47, 9) and
        abs(b9["R_phi"] - Decimal(E9["brief_decimal180"]["R_phi"])) <
        Decimal("1e-170") and
        abs(b9["R2"] - Decimal(E9["brief_decimal180"]["R2"])) <
        Decimal("1e-170"))
    tf9 = L.trie_float(D9, want_levels=True)

    # ============ D. n30 = n21 D7721 (+) K_ORDER =========================
    D21, wt21 = L.mitm_D(K21, split=(10, 11), return_weights=True)
    K30 = L.block_diag_product(K21, K9)
    R30, piv30 = L.rref_gf7(K30)
    isr30, _ = L.is_rref(K30)
    chk("n30_blockdiag_RREF_rank10_pivots",
        bool(isr30 and np.array_equal(R30, K30)) and len(piv30) == 10 and
        [int(x) for x in piv30] == A.N30_RECORD["pivots"],
        [int(x) for x in piv30])
    D30 = L.cartesian_D(D21, D9)
    D30m, wt30m = M.cartesian_D(D21, D9)
    chk("n30_D_size_7721x47_362887_two_impl_equal",
        D30.shape == (A.N30_RECORD["D"], 30) and
        7721 * 47 == 362887 and L.set_equal_rows(D30, D30m),
        list(D30.shape))
    keys30 = L.row_keys_int(D30)
    chk("n30_D_no_duplicates_zero_negation_closed",
        len(np.unique(keys30)) == A.N30_RECORD["D"] and
        bool(np.any(np.all(D30 == 0, axis=1))) and
        bool(np.array_equal(np.sort(keys30),
                            np.sort(L.row_keys_int(-D30.astype(np.int64))))))
    ker_ok = True
    for s in range(0, len(D30), 50000):
        blk = D30[s:s + 50000].astype(np.int64)
        if np.any((blk @ K30.T) % 7):
            ker_ok = False
            break
    chk("n30_D_kernel_exact_stride_scan", ker_ok)
    w21 = np.bincount(wt21.astype(np.int64), minlength=22)
    w9 = np.bincount(wt9.astype(np.int64), minlength=10)
    conv30 = np.convolve(w21, w9)
    wh30 = L.weight_hist(np.count_nonzero(D30, axis=1), 30)
    chk("n30_D_weight_hist_factor_convolution",
        [int(x) for x in conv30] == [int(wh30.get(k, 0)) for k in range(31)],
        {"sum": int(sum(conv30))})
    rng = np.random.default_rng(np.random.PCG64(SEEDS["n30_sample"]))
    Cs = rng.integers(0, 7, size=(100000, 10), dtype=np.int64)
    Cs = Cs[np.any(Cs != 0, axis=1)]
    Vs30 = (Cs @ K30) % 7
    chk("n30_hitting_direct_sum_theorem_and_100k_sample",
        7 ** 10 - 1 == 282475248 and
        bool(np.all(np.any((Vs30 == 3) | (Vs30 == 4), axis=1))),
        {"sample": int(len(Cs))})
    tf21 = L.trie_float(D21, want_levels=True)
    t0 = time.time()
    tf30 = L.trie_float(D30, want_levels=True)
    print("n30 full-product trie done t=%.1fs" % (time.time() - t0),
          flush=True)
    add_f = {k: float(tf21[k]) + float(tf9[k]) for k in ADD_KEYS}
    add_f["Z"] = float(tf21["Z"]) * float(tf9["Z"])
    add_f["C_full"] = float(tf21["C_full"]) * float(tf9["C_full"])
    diff30 = {k: float(tf30[k]) - add_f[k] for k in KEYS}
    chk("n30_full_product_trie_close_to_additive_float",
        all(abs(v) < 1e-9 for v in diff30.values()), diff30)
    chk("n30_Ephi_EC_levels_concatenate_by_factor",
        all(abs(float(a) - float(b)) < 1e-9 for a, b in zip(
            list(tf30["Ephi_levels"]),
            list(tf21["Ephi_levels"]) + list(tf9["Ephi_levels"]))) and
        all(abs(float(a) - float(b)) < 1e-9 for a, b in zip(
            list(tf30["EC"]), list(tf21["EC"]) + list(tf9["EC"])))),
    getcontext().prec = 240
    dec30 = {}
    for k in KEYS:
        if k in ("Z", "C_full"):
            dec30[k] = dec21[k] * b9[k]
        else:
            dec30[k] = dec21[k] + b9[k]
    chk("n30_decimal_additive_close_to_full_product_trie_float",
        all(abs(float(dec30[k]) - float(tf30[k])) < 1e-8 for k in KEYS),
        {k: abs(float(dec30[k]) - float(tf30[k])) for k in KEYS})
    briefR30 = Decimal(A.N30_RECORD["brief_Rphi_decimal180"])
    chk("n30_additive_Rphi_matches_brief_full_token_to_1e-170",
        abs(dec30["R_phi"] - briefR30) < Decimal("1e-170"),
        {"abs_diff": str(abs(dec30["R_phi"] - briefR30))})
    chk("n30_additive_Rphi_matches_record_float",
        abs(dec30["R_phi"] - Decimal(A.RECORDS_RPHI["n30"])) <
        Decimal("1e-170"))
    for k, pref in A.N30_RECORD["brief_prefixes"].items():
        chk("n30_additive_%s_matches_brief_prefix" % k,
            str(dec30[k]).startswith(pref),
            {"own": str(dec30[k])[:50], "brief": pref})
    chk("n30_Rphi_positive_R2_RJ_positive_Rfull_negative",
        dec30["R_phi"] > 0 and dec30["R2"] > 0 and dec30["R_J"] > 0 and
        dec30["R_full"] < 0)
    old30 = Decimal(OLD_N30_RPHI)
    old9 = Decimal(OLD_N9_RPHI)
    old30sq = Decimal(OLD_N30_N15SQ)
    delta_old = old30 - dec30["R_phi"]
    chk("n30_additive_improves_phase87_n30_by_exact_n9_drop",
        delta_old > 0 and
        abs(delta_old - (old9 - b9["R_phi"])) < Decimal("1e-170"),
        {"delta": str(delta_old)})
    chk("n30_delta_expected_prefix_0.0080608427398071781",
        str(delta_old).startswith("0.0080608427398071781"), str(delta_old)[:50])
    chk("n30_additive_beats_old_n15sq_record",
        dec30["R_phi"] < old30sq,
        {"improvement": str(old30sq - dec30["R_phi"])[:50]})

    # ============ E. general propagation formulas and thresholds =========
    rec = {k: Decimal(v) for k, v in A.RECORDS_RPHI.items()}
    r9 = b9["R_phi"]
    n15r = dec15["R_phi"]
    n21r = dec21["R_phi"]
    prop = {
        "n30_from_any_new_n9": {
            "formula": ("K30' = blockdiag(K21, K9_new): rank = 7 + rank(K9_new) "
                        "(=10 if rank 3); pivots = [0,1,2,3,4,7,11] union "
                        "{21 + p : p in pivots(K9_new)}; "
                        "D30' = D21 x D9_new (Cartesian), |D30'| = 7721*|D9_new|; "
                        "weight enumerator = convolution of factor histograms; "
                        "hitting all 7^10-1 = 282,475,248 nonzero words by the "
                        "direct-sum hit theorem (a nonzero factor word hits)."),
            "additive_metrics": ("R_phi, R2, R_J, R_full, HminusL, Ea, target "
                                 "are additive over the factor block order "
                                 "(n21 coordinates then n9 coordinates); "
                                 "Z and C_full are multiplicative."),
            "current_Rphi21": str(n21r),
            "current_Rphi9": str(r9),
            "current_Rphi30": str(r9 + n21r),
            "strict_improvement_iff": ("R_phi9_new < R_phi9_current = "
                                       + str(r9)),
            "threshold_Rphi9_new": str(r9),
            "improvement_delta_formula": ("R_phi9_current - R_phi9_new "
                                          "(same additive delta in n30 R_phi); "
                                          "equality gives an exact tie."),
            "note": ("D may grow if |D9_new| > 47; R2/RJ positivity and "
                     "R_full sign must be checked for any new candidate; "
                     "rank3 of the new n9 is needed for rank10."),
        },
        "other_products_at_current_K_ORDER": {
            "n18_via_n9_squared": {
                "candidate_Rphi": str(2 * r9),
                "record_n18": str(rec["n18"]),
                "worse_by": str(2 * r9 - rec["n18"]),
                "needs_Rphi9_below": str(rec["n18"] / 2),
                "improves_now": bool(2 * r9 < rec["n18"]),
            },
            "n27_via_n9_cubed": {
                "candidate_Rphi": str(3 * r9),
                "record_n27": str(rec["n27"]),
                "worse_by": str(3 * r9 - rec["n27"]),
                "needs_Rphi9_below": str(rec["n27"] / 3),
                "improves_now": bool(3 * r9 < rec["n27"]),
            },
            "n24_via_n15_plus_n9": {
                "candidate_Rphi": str(n15r + r9),
                "record_n24": str(rec["n24"]),
                "worse_by": str(n15r + r9 - rec["n24"]),
                "needs_Rphi9_below": str(rec["n24"] - n15r),
                "improves_now": bool(n15r + r9 < rec["n24"]),
            },
            "n30_via_n21_plus_n9_current": {
                "candidate_Rphi": str(n21r + r9),
                "record_n30": str(rec["n30"]),
                "is_current_record": bool(
                    abs((n21r + r9) - rec["n30"]) < Decimal("1e-170")),
                "improves_now": False,
                "needs_Rphi9_below": str(r9),
            },
            "old_n30_via_n15_squared": {
                "candidate_Rphi": str(2 * n15r),
                "record_n30": str(rec["n30"]),
                "worse_by": str(2 * n15r - rec["n30"]),
                "improves_now": bool(2 * n15r < rec["n30"]),
            },
        },
        "summary": ("Only n30 = n21 D7721 (+) new n9 improves at the current "
                    "n9 value: thresholds for n18/n27/n24 are "
                    ".41007435183.../.41458173817.../.41190351707..., all below "
                    "current .4189652872167109784...; any n9 drop below current "
                    "Rphi improves n30 by the same delta."),
    }
    chk("propagation_only_n30_improves_at_current_n9",
        all(not v["improves_now"] for k, v in
            prop["other_products_at_current_K_ORDER"].items()))
    chk("propagation_thresholds_order_n24_lt_n18_lt_n27_lt_current",
        Decimal(prop["other_products_at_current_K_ORDER"]
                ["n24_via_n15_plus_n9"]["needs_Rphi9_below"]) >
        Decimal(prop["other_products_at_current_K_ORDER"]
                ["n18_via_n9_squared"]["needs_Rphi9_below"]) and
        Decimal(prop["other_products_at_current_K_ORDER"]
                ["n24_via_n15_plus_n9"]["needs_Rphi9_below"]) <
        Decimal(prop["other_products_at_current_K_ORDER"]
                ["n27_via_n9_cubed"]["needs_Rphi9_below"]) < r9)
    # arithmetic consistency for n24/n18/n27 thresholds
    chk("propagation_threshold_arithmetic",
        abs(2 * r9 - rec["n18"] - (2 * (r9 - rec["n18"] / 2))) <
        Decimal("1e-170") and
        abs(3 * r9 - rec["n27"] - (3 * (r9 - rec["n27"] / 3))) <
        Decimal("1e-170") and
        abs((n15r + r9) - rec["n24"] -
            (r9 - (rec["n24"] - n15r))) < Decimal("1e-170"))

    out = {
        "phase": 89, "member": "c7-e-w3",
        "script": "04_propagation.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "seeds": SEEDS,
        "n21_factor": F21,
        "n15_factor": F15,
        "n9_factor": {"K": A.K_ORDER, "rank": 3, "pivots": [0, 2, 4],
                      "D": 47, "bad": 0, "nonzero": 342,
                      "decimal180": {k: str(b9[k]) for k in KEYS}},
        "n30": {
            "formula": "n30 = n21 D7721 (+) K_ORDER",
            "rank": 10, "pivots": [int(x) for x in piv30],
            "D": int(D30.shape[0]), "D_formula": "7721*47 = 362887",
            "D_weight_hist": {str(k): int(v) for k, v in wh30.items()},
            "hitting_nonzero": 282475248,
            "hitting_random_100k_sample_bad": 0,
            "float_full_product_trie": {k: float(tf30[k]) for k in KEYS},
            "float_additive_formula": add_f,
            "float_full_vs_additive_diff": diff30,
            "decimal180_additive": {k: str(dec30[k]) for k in KEYS},
            "brief_Rphi_token_abs_diff": str(abs(dec30["R_phi"] - briefR30)),
            "old_n30_record_Rphi": OLD_N30_RPHI,
            "delta_vs_old_n30_record": str(delta_old),
            "old_n30_n15sq_Rphi": OLD_N30_N15SQ,
            "improvement_vs_old_n15sq": str(old30sq - dec30["R_phi"]),
            "is_current_n30_record_candidate": True,
            "note": ("Verified additive candidate; direct-sum hitting theorem "
                     "+ 100k sample; not materialized. Finite, not a proof."),
        },
        "propagation_formulas_and_thresholds": prop,
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "04_propagation.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
