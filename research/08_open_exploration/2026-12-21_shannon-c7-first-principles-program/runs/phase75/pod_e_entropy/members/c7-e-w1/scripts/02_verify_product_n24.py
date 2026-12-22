#!/usr/bin/env python3
r"""02_verify_product_n24.py -- exact verification of n24 = n21 D7633 (+) line.

Construction (PHASE75_BRIEF lines 7, 10, 12):
  K24 = block_diag(K21_D7633, L=(1,2,3))   (7 n21 rows padded [+0,0,0],
       plus row [0^21, 1, 2, 3]); rank 8, pivots [0,1,2,3,4,5,13,21].

Checks:
  * shape 8x24, canonical RREF, rank 8, pivots [0,1,2,3,4,5,13,21]; three
    RREF implementations agree; pivot identity block.
  * hitting brute over ALL 7^8-1 = 5764800 nonzero coefficient vectors:
    three implementations (own int16 chunked, AL.hitting_brute,
    TL.brute_hitcheck) all bad 0; plus block-diagonal structural argument.
  * D = ker(K24) cap {-1,0,1}^24, |D| = 7633*3 = 22899:
      - exact Cartesian product D21 x D_line (from NL.buildD(D7633) and the
        brute line D), checked in-kernel / box / unique;
      - independent generic MITM (AL.build_D_mitm) at splits [12,11,13,10]:
        all identical lex sets;
      - independent exact full-syndrome DP over F_7^8 (weight histogram),
        plus factorized DP (DP over F_7^7 for K21 convolved with line DP);
        histogram equals MITM histogram, sums to 22899.
  * Full product-D prefix-trie stats (on the materialized 22899x24 D):
    R_phi, R2, R_J, R_full, Ea, target, C_full, Z, H-L=ln Z via TL_np,
    TL_ref, AL.trie_float and pure-Python XCHECK recursive evaluator.
  * Additivity vs independently evaluated factor tries:
      R_phi, R2, R_J, R_full, Ea, target additive; Z, C_full multiplicative;
      H-L = ln Z additive; per-level EP/EL/EC concatenate; verified in
      float64 and at Decimal80 (full product Decimal80 trie computed too).
  * Float claims vs PHASE75_BRIEF expected product values; Decimal80 values.

Writes outputs/02_product_n24_verification.json.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as AL  # noqa: E402
import crosscheck as XCHECK  # noqa: E402
import n21_lib as NL  # noqa: E402
import p75_lib as P  # noqa: E402
import tensor_lib as TL  # noqa: E402

CHECKS = []
T0 = time.time()


def check(cid, ok, detail=""):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)


def main():
    timings = {}
    K21 = np.array(P.K21_ROWS, dtype=np.int64) % 7
    L = np.array(P.LINE_ROWS, dtype=np.int64) % 7
    K24 = np.array(TL.block_diag([K21.tolist(), L.tolist()]), dtype=np.int64) % 7

    # ---------------- construction / RREF ----------------
    check("K24_shape_8x24", K24.shape == (8, 24), str(K24.shape))
    exp_rows = ([P.K21_ROWS[i] + [0, 0, 0] for i in range(7)] +
                [[0] * 21 + [1, 2, 3]])
    check("K24_is_block_diag_K21_padded_plus_line_row",
          K24.tolist() == exp_rows,
          f"row7={K24[7].tolist()}")
    check("K24_top7_padding_zero",
          bool(np.all(K24[:7, 21:] == 0)))

    t = time.time()
    rr = NL.rref_mod7(K24)
    R_al, piv_al = AL.rref_mod7(K24.tolist())
    R_tl, piv_tl = TL.rref(K24.tolist())
    timings["rref"] = time.time() - t
    check("K24_rref_rank8", rr is not None)
    R, piv = rr
    check("K24_is_canonical_RREF", bool(np.array_equal(R, K24)),
          f"pivots={list(map(int, piv))}")
    check("K24_pivots_0_1_2_3_4_5_13_21",
          list(map(int, piv)) == [0, 1, 2, 3, 4, 5, 13, 21],
          str(list(map(int, piv))))
    check("AL_rref_equals_K24", R_al == K24.tolist() and
          list(piv_al) == [0, 1, 2, 3, 4, 5, 13, 21], str(piv_al))
    check("TL_rref_equals_K24", R_tl == K24.tolist() and
          list(piv_tl) == [0, 1, 2, 3, 4, 5, 13, 21], str(piv_tl))
    ok_id = (all(K24[i, int(piv[i])] == 1 for i in range(8)) and
             all(K24[i, int(c)] == 0 for i in range(8)
                 for c in piv if c != piv[i]))
    check("K24_pivot_identity_block", bool(ok_id))

    # ---------------- hitting: brute all 5,764,800 nonzero words -----------
    t = time.time()
    b_p = P.brute_hitting_all(K24)
    timings["hitting_own"] = time.time() - t
    check("own_int16_brute_hitting_all_5764800_nonzero_bad0",
          b_p["total_words"] == 5764801 and
          b_p["nonzero_words"] == 5764800 and
          b_p["bad_nonzero"] == 0 and b_p["bad_including_zero"] == 1 and
          b_p["hit"] == 5764800 and b_p["all_nonzero_hit"], json.dumps(b_p))

    t = time.time()
    b_al = AL.hitting_brute(K24)
    timings["hitting_AL"] = time.time() - t
    check("AL_brute_hitting_all_5764800_nonzero_bad0",
          b_al["total_words"] == 5764801 and
          b_al["nonzero_words"] == 5764800 and
          b_al["bad_nonzero"] == 0 and b_al["bad_including_zero"] == 1 and
          b_al["hitting_ok"] and b_al["exhaustive"], json.dumps(b_al))

    t = time.time()
    b_tl = TL.brute_hitcheck(K24)
    timings["hitting_TL"] = time.time() - t
    check("TL_brute_hitting_all_5764800_nonzero_bad0",
          b_tl["nonzero_total"] == 5764800 and b_tl["bad"] == 0 and
          b_tl["hit"] == 5764800 and b_tl["all_hit"], json.dumps(b_tl))

    # structural block-diagonal argument
    bad21_factor = NL.hitting_bad(K21)
    hl = P.brute_hitting_all(L)
    check("structural_factor_hitting_gives_product_hitting",
          bad21_factor == 0 and hl["bad_nonzero"] == 0,
          f"bad21={bad21_factor} line_bad={hl['bad_nonzero']}")

    # ---------------- factor D sets ----------------
    D21_sym, wt21_nl = NL.buildD(K21)
    D21 = np.where(D21_sym == 6, -1, D21_sym).astype(np.int8)
    wt21 = (D21 != 0).sum(axis=1).astype(np.int64)
    check("D21_size_7633", len(D21) == 7633, f"|D21|={len(D21)}")
    check("D21_weights_match", bool(np.array_equal(wt21_nl.astype(np.int64),
                                                   wt21)))
    check("D21_valid_kernel_box_unique",
          bool(AL.D_valid(K21, D21)["all_valid"]))

    # line D by brute over 3^3
    DL = np.array([d for d in itertools.product((-1, 0, 1), repeat=3)
                   if sum(int(a) * int(b) for a, b in zip(L[0], d)) % 7 == 0],
                  dtype=np.int8)
    check("DL_brute_size3_set",
          DL.shape == (3, 3) and
          set(map(tuple, DL.tolist())) == {(-1, -1, 1), (0, 0, 0), (1, 1, -1)},
          str(DL.tolist()))
    check("DL_mitm_equals_brute",
          AL.D_sets_equal_lex(DL, AL.build_D_mitm(L, split_left=1)))
    wtL = (DL != 0).sum(axis=1).astype(np.int64)
    hist21 = P.weight_hist(D21)
    histL = P.weight_hist(DL)

    # ---------------- exact Cartesian product D ----------------
    Dprod = AL.cartesian_D(D21, DL)
    wt24 = (Dprod != 0).sum(axis=1).astype(np.int64)
    check("D_product_size_7633_times_3_22899",
          Dprod.shape == (22899, 24) and len(Dprod) == 22899,
          str(Dprod.shape))
    check("D_product_kernel_membership",
          bool(not np.any((Dprod.astype(np.int64) @ K24.T) % 7)),
          "K24 D^T == 0 mod 7 for all 22899 rows")
    check("D_product_entries_in_minus1_0_1",
          bool(np.all((Dprod >= -1) & (Dprod <= 1))))
    check("D_product_valid_AL", bool(AL.D_valid(K24, Dprod)["all_valid"]),
          json.dumps(AL.D_valid(K24, Dprod)))
    Ds_sorted = AL.row_sorted(Dprod)
    check("D_product_rows_distinct",
          bool(len(Ds_sorted) == 1 or
               not np.any(np.all(Ds_sorted[1:] == Ds_sorted[:-1], axis=1))))
    check("D_product_contains_zero_vector",
          bool(np.any(np.all(Dprod == 0, axis=1))),
          f"zero_rows={int(np.sum(np.all(Dprod == 0, axis=1)))}")
    check("D_product_weights_equal_factor_weight_sums",
          bool(np.array_equal(wt24, np.repeat(wt21, 3) +
                                     np.tile(wtL, 7633))))
    hist_D = P.weight_hist(Dprod)
    check("D_product_histogram_equals_convolved_factor_histograms",
          hist_D == P.convolve_hist(hist21, histL),
          f"|D|={sum(hist_D.values())}")
    digest_product = AL.D_digest_lex(Dprod)

    # ---------------- independent generic MITM at several splits -----------
    t = time.time()
    split_info = {}
    for sp in [12, 11, 13, 10]:
        Ds_sp = AL.build_D_mitm(K24, split_left=sp)
        info = {"size": int(len(Ds_sp)),
                "digest_lex": AL.D_digest_lex(Ds_sp),
                "equals_product_lex": bool(AL.D_sets_equal_lex(Dprod, Ds_sp))}
        split_info[str(sp)] = info
        check(f"MITM_split{sp}_size22899_equals_product",
              info["size"] == 22899 and info["equals_product_lex"],
              json.dumps(info))
        del Ds_sp
    timings["D_MITM_splits"] = time.time() - t

    # ---------------- independent DP weight histograms ---------------------
    t = time.time()
    hist_dp_full = AL.weight_hist_dp_dense(K24, verbose=False)
    timings["D_DP_full_F7_8_on_K24"] = time.time() - t
    check("DP_full_F7_8_histogram_matches_MITM",
          hist_dp_full == hist_D,
          f"DP_size={sum(hist_dp_full.values())} D={len(Dprod)}")
    check("DP_full_F7_8_size_22899",
          sum(hist_dp_full.values()) == 22899,
          str(sum(hist_dp_full.values())))

    t = time.time()
    hist_dp21 = AL.weight_hist_dp_dense(K21, verbose=False)
    hist_dpL = AL.weight_hist_dp_dense(L, verbose=False)
    hist_dp_factor = P.convolve_hist(hist_dp21, hist_dpL)
    timings["D_DP_factorized"] = time.time() - t
    check("DP_factorized_convolved_histogram_matches_MITM",
          hist_dp_factor == hist_D,
          f"factorDP_size={sum(hist_dp_factor.values())}")

    # ---------------- stats paths ----------------
    # factors (signed int8, weights int64)
    t = time.time()
    raw21_np = TL.trie_stats_np(D21, wt21, 21)
    raw21_ref = TL.trie_stats_ref(D21, wt21, 21)
    raw21_al = AL.trie_float(D21, want_levels=True)
    raw21_xl = XCHECK.recursive_eval_levels(D21)
    raw21_xf = XCHECK.recursive_eval(D21)
    rawL_np = TL.trie_stats_np(DL, wtL, 3)
    rawL_ref = TL.trie_stats_ref(DL, wtL, 3)
    rawL_al = AL.trie_float(DL, want_levels=True)
    rawL_xl = XCHECK.recursive_eval_levels(DL)
    rawL_xf = XCHECK.recursive_eval(DL)
    timings["stats_factors"] = time.time() - t

    t = time.time()
    raw24_np = TL.trie_stats_np(Dprod, wt24, 24)
    timings["stats_product_TL_np"] = time.time() - t
    t = time.time()
    raw24_ref = TL.trie_stats_ref(Dprod, wt24, 24)
    timings["stats_product_TL_ref"] = time.time() - t
    t = time.time()
    raw24_al = AL.trie_float(Dprod, want_levels=True)
    timings["stats_product_AL_float"] = time.time() - t
    t = time.time()
    raw24_xl = XCHECK.recursive_eval_levels(Dprod)
    raw24_xf = XCHECK.recursive_eval(Dprod)
    timings["stats_product_XCHECK"] = time.time() - t

    st21_np = P.stats_from_TL(raw21_np)
    st21_ref = P.stats_from_TL(raw21_ref)
    st21_al = P.stats_from_AL(raw21_al)
    stL_np = P.stats_from_TL(rawL_np)
    stL_ref = P.stats_from_TL(rawL_ref)
    stL_al = P.stats_from_AL(rawL_al)

    st24_np = P.stats_from_TL(raw24_np)
    st24_ref = P.stats_from_TL(raw24_ref)
    st24_al = P.stats_from_AL(raw24_al)
    st24_x = P.stats_from_XCHECK(raw24_xl)
    for k in ["Ea", "target", "C_full", "Z"]:
        st24_x[k] = float(raw24_xf[k])

    named24 = {"TL_np": st24_np, "TL_ref": st24_ref,
               "AL_float": st24_al, "XCHECK": st24_x}
    max_pair, matrix = P.max_abs_diff_stats(named24)
    check("product_stats_four_paths_agree_within_1e-10", max_pair < 1e-10,
          f"maxpairdiff={max_pair:.3e}")

    # H-L = ln Z
    hl_diffs = {n: abs(s["HminusL"] - math.log(s["Z"]))
                for n, s in named24.items()}
    # float64 identity H - target = ln Z; AL_float computes H by a direct
    # 22899-term sum, so allow ~1e-12 summation-order error (exact at
    # Decimal80 below).
    check("product_HminusL_equals_lnZ_identity",
          max(hl_diffs.values()) < 1e-11,
          f"maxdiff={max(hl_diffs.values()):.3e}")

    # ---------------- additivity (float) ----------------
    def additive_pred(st21, stL):
        return {
            "R_phi": st21["R_phi"] + stL["R_phi"],
            "R2": st21["R2"] + stL["R2"],
            "R_J": st21["R_J"] + stL["R_J"],
            "R_full": st21["R_full"] + stL["R_full"],
            "Ea": st21["Ea"] + stL["Ea"],
            "target": st21["target"] + stL["target"],
            "C_full": st21["C_full"] * stL["C_full"],
            "Z": st21["Z"] * stL["Z"],
            "HminusL": st21["HminusL"] + stL["HminusL"],
        }

    pred_tl = additive_pred(st21_np, stL_np)
    pred_al = additive_pred(st21_al, stL_al)
    additivity = {}
    max_add = 0.0
    for pn, ps in named24.items():
        row = {}
        for k in P.STAT_KEYS:
            d = abs(ps[k] - pred_tl[k])
            row[k] = {"product": ps[k], "additive_pred_TL_np": pred_tl[k],
                      "abs_diff": d}
            max_add = max(max_add, d)
        additivity[pn] = row
    check("product_stats_equal_additive_factor_prediction_1e-10",
          max_add < 1e-10, f"maxdiff={max_add:.3e}")

    # factor path differences themselves
    max_f21, _ = P.max_abs_diff_stats({"TL_np": st21_np, "TL_ref": st21_ref,
                                       "AL_float": st21_al})
    max_fL, _ = P.max_abs_diff_stats({"TL_np": stL_np, "TL_ref": stL_ref,
                                      "AL_float": stL_al})
    check("factor_n21_paths_agree_1e-10", max_f21 < 1e-10,
          f"maxdiff={max_f21:.3e}")
    check("factor_line_paths_agree_1e-10", max_fL < 1e-10,
          f"maxdiff={max_fL:.3e}")

    # per-level EP/EL/EC concatenation
    concat = {
        "TL_np": (raw21_np, rawL_np, raw24_np),
        "TL_ref": (raw21_ref, rawL_ref, raw24_ref),
        "AL_float": (raw21_al["levels"], rawL_al["levels"],
                     raw24_al["levels"]),
        "XCHECK": (raw21_xl, rawL_xl, raw24_xl),
    }
    level_concat = {}
    max_concat = 0.0
    for pn, (a21, aL, a24) in concat.items():
        row = {}
        for key in ["EP", "EL", "EC"]:
            pred = list(a21[key]) + list(aL[key])
            got = list(a24[key])
            d = float(np.max(np.abs(np.array(pred, dtype=np.float64) -
                                    np.array(got, dtype=np.float64))))
            row[key] = {"max_abs_diff": d,
                        "product_len": len(got),
                        "concat_len": len(pred)}
            max_concat = max(max_concat, d)
        level_concat[pn] = row
    check("per_level_EP_EL_EC_concatenate_factors", max_concat < 1e-10,
          f"maxdiff={max_concat:.3e}")

    # ---------------- brief float expectations ----------------
    brief_cmp = {}
    ok_brief = True
    for pn, ps in named24.items():
        ok_n, comp = P.compare_to_expected(
            ps, P.BRIEF_PRODUCT["stats"],
            {k: 5e-12 for k in P.STAT_KEYS})
        brief_cmp[pn] = {"pass": ok_n,
                         "abs_diffs": {k: v["abs_diff"]
                                       for k, v in comp.items()}}
        ok_brief = ok_brief and ok_n
    check("product_float_stats_match_brief_expected_5e-12", ok_brief,
          json.dumps({n: v["abs_diffs"] for n, v in brief_cmp.items()}))

    # ---------------- Decimal80 (full product trie + factors) --------------
    t = time.time()
    dec80_21 = AL.trie_decimal(D21, prec=80)
    timings["decimal80_n21"] = time.time() - t
    t = time.time()
    dec80_L = AL.trie_decimal(DL, prec=80)
    timings["decimal80_line"] = time.time() - t
    t = time.time()
    dec80_24 = AL.trie_decimal(Dprod, prec=80)
    timings["decimal80_product"] = time.time() - t

    DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                "Z", "C_full"]
    dec80_product_str = {k: P.dec_to_str(dec80_24[k]) for k in DEC_KEYS}
    dec80_21_str = {k: P.dec_to_str(dec80_21[k]) for k in DEC_KEYS}
    dec80_L_str = {k: P.dec_to_str(dec80_L[k]) for k in DEC_KEYS}

    getcontext().prec = 110
    dec_additive = {}
    dec_identity_diffs = {}
    ok_dec_add = True
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
        s = Decimal(dec80_21_str[k]) + Decimal(dec80_L_str[k])
        d = abs(Decimal(dec80_product_str[k]) - s)
        dec_additive[k] = format(s, "f")
        dec_identity_diffs[k] = format(d, "e")
        ok_dec_add = ok_dec_add and bool(d < Decimal("1e-70"))
    for k in ["Z", "C_full"]:
        s = Decimal(dec80_21_str[k]) * Decimal(dec80_L_str[k])
        d = abs(Decimal(dec80_product_str[k]) - s)
        dec_additive[k] = format(s, "f")
        dec_identity_diffs[k] = format(d, "e")
        ok_dec_add = ok_dec_add and bool(d < Decimal("1e-70"))
    check("decimal80_product_equals_factor_additive_identities_1e-70",
          ok_dec_add, json.dumps(dec_identity_diffs))

    # H-L = ln Z at Decimal80
    getcontext().prec = 110
    hl_dec = {k: format(abs(Decimal(dec80_product_str["HminusL"]) -
                            Decimal(dec80_product_str["Z"]).ln()), "e")
              for k in ["prod"]}
    check("decimal80_HminusL_equals_lnZ",
          Decimal(hl_dec["prod"]) < Decimal("1e-73"), hl_dec["prod"])

    # decimal80 vs float paths
    dec_vs_float = {}
    ok_dvf = True
    for pn, ps in named24.items():
        row = {}
        for k in P.STAT_KEYS:
            d = abs(float(dec80_product_str[k]) - float(ps[k]))
            row[k] = d
            ok_dvf = ok_dvf and bool(d < 1e-11)
        dec_vs_float[pn] = row
    check("decimal80_product_vs_float_paths_1e-11", ok_dvf,
          json.dumps({n: max(v.values()) for n, v in dec_vs_float.items()}))

    # ---------------- results ----------------
    all_pass = all(c["pass"] for c in CHECKS)
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p75-w1",
        "phase": 75,
        "object": "n24 = n21 D7633 (+) line(1,2,3) block_diag",
        "K": K24.tolist(),
        "K21": K21.tolist(),
        "LINE": L.tolist(),
        "rank": 8,
        "pivots": [0, 1, 2, 3, 4, 5, 13, 21],
        "K_is_canonical_RREF": True,
        "hitting": {
            "own_int16_brute": b_p,
            "AL_brute": b_al,
            "TL_brute": b_tl,
            "structural_argument": {
                "n21_factor_staged_bad": int(bad21_factor),
                "line_factor_brute_bad": int(hl["bad_nonzero"]),
                "argument": ("For K24 = block_diag(K21, L) every nonzero "
                             "coefficient (a,b) has aK21 != 0 or bL != 0; "
                             "each nonzero factor word hits a coordinate in "
                             "{3,4} mod 7."),
            },
        },
        "D": {
            "size": int(len(Dprod)),
            "expected_product": 22899,
            "digest_lex": digest_product,
            "D21_size": int(len(D21)),
            "D21_digest_lex": AL.D_digest_lex(D21),
            "DL_size": int(len(DL)),
            "DL": DL.tolist(),
            "weight_histogram": P.hist_to_str(hist_D),
            "hist21": P.hist_to_str(hist21),
            "histL": P.hist_to_str(histL),
            "histogram_equals_convolved": bool(hist_D ==
                                              P.convolve_hist(hist21, histL)),
            "validity_AL": AL.D_valid(K24, Dprod),
            "splits": split_info,
            "DP_full_F7_8": {
                "size": int(sum(hist_dp_full.values())),
                "histogram": P.hist_to_str(hist_dp_full),
                "matches_MITM": bool(hist_dp_full == hist_D),
                "wall_seconds": round(timings["D_DP_full_F7_8_on_K24"], 3),
            },
            "DP_factorized": {
                "size": int(sum(hist_dp_factor.values())),
                "matches_MITM": bool(hist_dp_factor == hist_D),
                "hist21_dp": P.hist_to_str(hist_dp21),
                "histL_dp": P.hist_to_str(hist_dpL),
            },
        },
        "stats_product_float": named24,
        "stats_product_max_pair_diff": max_pair,
        "stats_product_pair_matrix": matrix,
        "stats_factors_float": {
            "n21_TL_np": st21_np, "n21_TL_ref": st21_ref,
            "n21_AL_float": st21_al,
            "line_TL_np": stL_np, "line_TL_ref": stL_ref,
            "line_AL_float": stL_al,
        },
        "factor_n21_max_path_diff": max_f21,
        "factor_line_max_path_diff": max_fL,
        "additivity_float": {
            "additive_pred_TL_np": pred_tl,
            "additive_pred_AL_float": pred_al,
            "max_abs_diff_product_vs_additive": max_add,
            "per_product_path": additivity,
        },
        "additivity_levels_concat": {
            "max_abs_diff": max_concat,
            "per_path": level_concat,
        },
        "HminusL_lnZ_abs_diffs": hl_diffs,
        "brief_expected_floats": P.BRIEF_PRODUCT["stats"],
        "brief_float_comparison": brief_cmp,
        "decimal80": {
            "product": dec80_product_str,
            "n21": dec80_21_str,
            "line": dec80_L_str,
            "additive_sum_or_product": dec_additive,
            "product_vs_additive_abs_diffs": dec_identity_diffs,
            "HminusL_vs_lnZ_abs_diff": hl_dec["prod"],
            "product_vs_float_paths_abs_diffs": dec_vs_float,
        },
        "levels_product_AL_float": {
            "EP": raw24_al["levels"]["EP"],
            "EL": raw24_al["levels"]["EL"],
            "EC": raw24_al["levels"]["EC"],
            "EH": raw24_al["levels"]["EH"],
            "nodes": raw24_al["levels"]["nodes"],
        },
        "levels_factors_AL_float": {
            "n21": {k: raw21_al["levels"][k] for k in
                    ["EP", "EL", "EC", "EH", "nodes"]},
            "line": {k: rawL_al["levels"][k] for k in
                     ["EP", "EL", "EC", "EH", "nodes"]},
        },
        "timings": {k: round(v, 3) for k, v in timings.items()},
        "checks": CHECKS,
        "n_checks": len(CHECKS),
        "n_pass": sum(1 for c in CHECKS if c["pass"]),
        "all_pass": bool(all_pass),
        "elapsed_sec": round(time.time() - T0, 3),
    }
    P.save_json(OUT / "02_product_n24_verification.json", out)
    print(f"DONE all_pass={all_pass} pass={out['n_pass']}/{out['n_checks']} "
          f"TP={len(Dprod)} Rphi={st24_np['R_phi']!r} "
          f"R2={st24_np['R2']!r} elapsed={out['elapsed_sec']}s", flush=True)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
