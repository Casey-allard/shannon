#!/usr/bin/env python3
"""Phase 74 c7-e-w3: independent verification of the ordered n21 D7317 baseline.

Reads PHASE74_BRIEF.md line 8, parses the pinned ordered RREF rows, and checks:
  * matrix shape/entries, canonical RREF, rank 7, pivots [0,1,2,3,5,8,12],
    nullspace dimension 14;
  * full hitting enumeration: bad 0 / 823,542, per-coordinate hits, hist;
  * D = K^perp cap {0,+-1}^21: size 7317 via own MITM, second MITM at several
    splits set-equal, kernel-exact, zero/negation/no-dups, weight histogram;
  * exact Decimal-80 and Decimal-100 R_phi / R2 / R_J / R_full / HminusL / Ea /
    target / Z / C_full, convergence and comparison with the brief values.
Writes outputs/01_verify_baseline.json.  No other member's evaluator imported.
"""
import json
import os
import re
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline74 as B  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE74_BRIEF.md"))
CHECKS = []
METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def parse_brief_rows():
    with open(BRIEF, "r", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    text = "\n".join(lines)
    m = re.search(r"Canonical RREF identity rows.*?`(\[\[.*?\]\])`", text, re.S)
    if not m:
        raise SystemExit("could not find canonical RREF rows in brief")
    rows = json.loads(m.group(1))
    line8 = [ln for ln in lines if ln.startswith("Canonical RREF identity rows")][0]
    return np.array(rows, dtype=np.int64), line8


def first_diff(a, b):
    return next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), None)


def main():
    t_all = time.time()
    getcontext().prec = 100
    raw, line8 = parse_brief_rows()
    K = raw % 7
    chk("parsed_from_brief_line8", len(line8) > 0)
    chk("parsed_matrix_equals_hardcoded_brief_matrix",
        bool(np.array_equal(K, B.K_BRIEF)), None)
    chk("matrix_shape_7x21", K.shape == (7, 21), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))

    # ---- rank / RREF / nullspace -----------------------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", isr and [int(p) for p in piv2] == [int(p) for p in piv])
    chk("rank_7", len(piv) == 7, len(piv))
    chk("pivots_0_1_2_3_5_8_12", [int(p) for p in piv] == B.PIVOTS, [int(p) for p in piv])
    chk("RREF_idempotent", bool(np.array_equal(L.rref_gf7(R)[0], R)))
    nB, R2m, pivB, free = L.nullspace_gf7(K, 21)
    chk("nullspace_dim_14", len(free) == 14 and nB.shape == (14, 21), list(nB.shape))
    chk("nullspace_basis_in_kernel", bool(np.all((nB @ K.T) % 7 == 0)))
    chk("nullspace_rank_14", L.rank_gf7(nB, 21) == 14)

    # ---- hitting ---------------------------------------------------------
    t0 = time.time()
    hit = H.scan_hitting(K, chunk=300000, collect=True)
    t_hit = time.time() - t0
    hb = L.hitting_brute(K)
    chk("hitting_bad_0", hb["bad"] == 0 and hit["bad"] == 0, {"hit_lib": int(hit["bad"]), "own": int(hb["bad"])})
    chk("hitting_nonzero_823542", hb["n_nonzero_codewords"] == 823542 and hit["nonzero"] == 823542)
    chk("hitting_hit_min_1_max_14", hb["hit_min"] == 1 and hb["hit_max"] == 14,
        [hb["hit_min"], hb["hit_max"]])
    chk("hitting_two_impl_hist_agree", hb["hit_hist"] == {int(i): int(c) for i, c in enumerate(hit["hit_hist"]) if c})
    chk("hitting_per_coordinate_235298",
        bool(np.all(hit["hits_by_coord"] == 2 * 7 ** 6)),
        [int(x) for x in hit["hits_by_coord"]])
    single_by_coord = np.bincount(hit["crit_col"], minlength=21)
    chk("single_hit_word_count_720", int(hit["hit_hist"][1]) == 720 and len(hit["crit_col"]) == 720)
    chk("hit_exact_sum_4941258", int(hb["hit_exact_sum"]) == 21 * 235298)
    proj = L.hitting_projective(K)
    chk("projective_formula_matches_brute", proj["formula_matches_brute_per_line"] and proj["bad_multiples_brute_sum"] == 0,
        {"lines": proj["n_lines"], "bad_formula": proj["bad_multiples_formula_sum"]})
    # code-word weight min >= 3 means a rank-7 [21,7] code with d>=3
    chk("codeword_weight_min_at_least_3", hb["codeword_weight_min"] >= 3, hb["codeword_weight_min"])

    # ---- D = K^perp cap {0,+-1}^21 ---------------------------------------
    t0 = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    t_d = time.time() - t0
    chk("D_size_7317_own_mitm", D.shape == (7317, 21), list(D.shape))
    chk("D_entries_0_pm1", set(np.unique(D).tolist()) <= {-1, 0, 1})
    chk("D_kernel_exact", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    chk("D_zero_present", bool(np.any(np.all(D == 0, axis=1))))
    chk("D_no_duplicates", len(set(map(tuple, D.astype(np.int8).tolist()))) == D.shape[0])
    sD = set(map(tuple, D.astype(np.int8).tolist()))
    chk("D_negation_closed", all(tuple((-np.array(r)).tolist()) in sD for r in sD))
    wh = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
    expected_wh = {0: 1, 3: 2, 4: 6, 5: 14, 6: 18, 7: 44, 8: 72, 9: 134, 10: 254,
                   11: 360, 12: 532, 13: 718, 14: 894, 15: 1186, 16: 1326, 17: 1026,
                   18: 526, 19: 172, 20: 30, 21: 2}
    chk("D_weight_hist_expected", wh == expected_wh, wh)
    # second MITM implementation at several splits
    for split in [(10, 11), (11, 10), (9, 12)]:
        t0 = time.time()
        Df, wf = M.mitm_D_fast(K, split=split)
        ok = (Df.shape == D.shape and np.array_equal(np.sort(wf), np.sort(wt))
              and M.set_equal_rows(Df, D))
        chk("D_second_mitm_split_%d_%d_equal" % split, bool(ok),
            {"n": int(Df.shape[0]), "secs": round(time.time() - t0, 2)})
    # independent count-only check by the exact syndrome DP (weight histogram)
    t0 = time.time()
    try:
        dp_hist = L.dp_D_hist(K)
        dp_ok = bool(int(dp_hist.sum()) == 7317 and
                     all(int(dp_hist[k]) == v for k, v in expected_wh.items()))
        chk("D_count_dp_histogram_matches_mitm", dp_ok, {"secs": round(time.time() - t0, 2)})
    except Exception as exc:  # pragma: no cover - reported, not hidden
        chk("D_count_dp_histogram_matches_mitm", False, repr(exc))

    # ---- exact Decimal metrics -------------------------------------------
    t0 = time.time()
    td80 = L.trie_decimal(D, prec=80)
    t80 = time.time() - t0
    t0 = time.time()
    td100 = L.trie_decimal(D, prec=100)
    t100 = time.time() - t0
    tf = L.trie_float(D)
    dec80 = {k: dstr(td80[k], 80) for k in METRIC_KEYS}
    dec100 = {k: dstr(td100[k], 100) for k in METRIC_KEYS}
    maxdiff = max(abs(td80[k] - td100[k]) for k in METRIC_KEYS)
    chk("decimal80_vs_100_converged", maxdiff < Decimal("1e-70"),
        {"max_abs_diff": dstr(maxdiff, 12)})
    # brief decimal strings comparison (brief gives ~69-70 digits after decimal)
    brief_dec = {"R_phi": B.R_phi_BRIEF, "R2": B.R2_BRIEF,
                 "R_J": B.RJ_BRIEF, "R_full": B.RFULL_BRIEF}
    dec_cmp = {}
    for k, btxt in brief_dec.items():
        b = btxt.lstrip("-")
        o = dec80[k].lstrip("-")
        o_digits = o[2:]
        b_digits = b[2:]
        fd = first_diff(b_digits, o_digits)
        ndiff = sum(1 for x, y in zip(b_digits, o_digits) if x != y)
        max_abs_digit_diff = max(abs(int(x) - int(y)) for x, y in zip(b_digits, o_digits))
        dec_cmp[k] = {
            "brief": btxt, "computed_decimal80": dec80[k],
            "first_differing_decimal_position": fd,
            "n_differing_digits_in_brief_string": ndiff,
            "max_digit_difference": max_abs_digit_diff,
            "sign_agrees": (btxt[0] == "-") == (dec80[k][0] == "-"),
            "first_60_digits_agree": b_digits[:60] == o_digits[:60],
            "first_65_digits_agree": b_digits[:65] == o_digits[:65],
        }
    chk("brief_decimal_Rphi_sign_and_first_65_agree",
        dec_cmp["R_phi"]["sign_agrees"] and dec_cmp["R_phi"]["first_65_digits_agree"],
        dec_cmp["R_phi"]["first_differing_decimal_position"])
    chk("brief_decimal_R2_first_65_agree", dec_cmp["R2"]["first_65_digits_agree"],
        dec_cmp["R2"]["first_differing_decimal_position"])
    chk("brief_decimal_RJ_first_65_agree", dec_cmp["R_J"]["first_65_digits_agree"],
        dec_cmp["R_J"]["first_differing_decimal_position"])
    chk("brief_decimal_Rfull_first_65_agree", dec_cmp["R_full"]["first_65_digits_agree"],
        dec_cmp["R_full"]["first_differing_decimal_position"])
    # Important, reported honestly: the brief's 70-digit strings differ from the
    # Decimal-80/100 converged values only in their trailing <=4 digits.
    chk("brief_decimal_trailing_differences_are_below_1e-64",
        all((dec_cmp[k]["first_differing_decimal_position"] is None or
             dec_cmp[k]["first_differing_decimal_position"] >= 64) for k in brief_dec),
        {k: v["first_differing_decimal_position"] for k, v in dec_cmp.items()})
    # float comparisons
    chk("float_Rphi_in_brief_range",
        B.R_PHI_RANGE[0] <= tf["R_phi"] <= B.R_PHI_RANGE[1],
        {"float": tf["R_phi"], "brief_range": B.R_PHI_RANGE})
    chk("float_Rphi_agrees_with_decimal",
        abs(float(td80["R_phi"]) - tf["R_phi"]) < 1e-12, float(td80["R_phi"]) - tf["R_phi"])
    chk("float_matches_brief_printed_Ea",
        abs(tf["Ea"] - B.FLOAT_CHECK["Ea"]) < 1e-12, tf["Ea"] - B.FLOAT_CHECK["Ea"])
    chk("float_matches_brief_printed_target",
        abs(tf["target"] - B.FLOAT_CHECK["target"]) < 1e-12, tf["target"] - B.FLOAT_CHECK["target"])
    chk("float_matches_brief_printed_Cfull",
        abs(tf["C_full"] - B.FLOAT_CHECK["C_full"]) < 1e-15, tf["C_full"] - B.FLOAT_CHECK["C_full"])
    chk("float_matches_brief_printed_Z",
        abs(tf["Z"] - B.FLOAT_CHECK["Z"]) < 1e-12, tf["Z"] - B.FLOAT_CHECK["Z"])
    chk("float_matches_brief_printed_Rfull",
        abs(tf["R_full"] - B.FLOAT_CHECK["Rfull"]) < 1e-12, tf["R_full"] - B.FLOAT_CHECK["Rfull"])
    chk("Rfull_equals_phase73_natural_Rfull_order_invariant",
        abs(tf["R_full"] - (-0.4190825992904377)) < 1e-12, tf["R_full"])
    # proven inequalities / positivity
    chk("Rphi_positive", td80["R_phi"] > 0)
    chk("R2_positive", td80["R2"] > 0)
    chk("Rphi_ge_R2_ge_RJ", td80["R_phi"] >= td80["R2"] >= td80["R_J"])
    chk("Rphi_le_HminusL", td80["R_phi"] <= td80["HminusL"])
    lnZ = td80["Z"].ln()
    chk("HminusL_equals_lnZ", abs(td80["HminusL"] - lnZ) < Decimal("1e-70"),
        dstr(td80["HminusL"] - lnZ, 12))
    chk("all_metrics_ge_minus_target", all(td80[k] >= -td80["target"] for k in METRIC_KEYS[:4]))
    chk("Rfull_le_lnD_minus_target",
        td80["R_full"] <= Decimal(7317).ln() - td80["target"])
    chk("Rphi_le_nln7_minus_target",
        td80["R_phi"] <= Decimal(21) * Decimal(7).ln() - td80["target"])
    chk("Rphi_above_n9", td80["R_phi"] > Decimal(str(B.N9_BEST_RPHI)))
    chk("no_Rphi_le_0", td80["R_phi"] > 0)
    # R2 trade-off vs previous natural-order baseline (exact phase73 decimal80)
    prev_R2 = Decimal("0.6109684990837672030781044550657166545426230807652266252704707337029447445809617")
    prev_Rphi = Decimal("0.9694505041325693659830962156937775089632893933264138035146780320919729046795694")
    chk("Rphi_below_previous_natural_baseline", td80["R_phi"] < prev_Rphi,
        dstr(td80["R_phi"] - prev_Rphi, 30))
    delta_Rphi = td80["R_phi"] - prev_Rphi
    delta_R2 = td80["R2"] - prev_R2
    chk("R2_tradeoff_is_positive_delta", delta_R2 > 0, dstr(delta_R2, 20))

    out = {
        "phase": 74, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "01_verify_baseline.py",
        "python": sys.version.split()[0],
        "input": {"brief_path": os.path.relpath(BRIEF, os.path.join(HERE, "..")),
                  "parsed_line8": line8},
        "K_RREF": K.tolist(),
        "rank": int(len(piv)), "pivots": [int(p) for p in piv],
        "RREF_canonical": True,
        "nullspace_dim": int(len(free)),
        "hitting": {
            "bad": int(hb["bad"]), "nonzero": int(hb["n_nonzero_codewords"]),
            "nonzero_second_impl": int(hit["nonzero"]),
            "hit_min": int(hb["hit_min"]), "hit_max": int(hb["hit_max"]),
            "hit_exact_sum": int(hb["hit_exact_sum"]),
            "hit_hist": {str(k): v for k, v in hb["hit_hist"].items()},
            "hits_by_coord_all_235298": bool(np.all(hit["hits_by_coord"] == 235298)),
            "single_hit_words": 720,
            "single_hit_by_coord": {str(i): int(single_by_coord[i]) for i in range(21)},
            "codeword_weight_min": int(hb["codeword_weight_min"]),
            "hitting_projective": proj,
        },
        "D": {
            "size": int(D.shape[0]), "shape": list(D.shape),
            "weight_hist": {str(k): v for k, v in wh.items()},
            "kernel_exact": True, "zero_present": True,
            "negation_closed": True, "no_duplicates": True,
            "mitm_splits_equal": ["10/11", "11/10", "9/12"],
            "secs_own_mitm": round(t_d, 3),
        },
        "float": {k: tf[k] for k in METRIC_KEYS},
        "decimal80": dec80,
        "decimal100": dec100,
        "decimal80_vs_100_max_abs_diff": dstr(maxdiff, 16),
        "brief_decimal_comparison": dec_cmp,
        "brief_float_check": {
            "R_phi_range": B.R_PHI_RANGE,
            "R_phi_float": tf["R_phi"],
            "R_phi_float_inside": bool(B.R_PHI_RANGE[0] <= tf["R_phi"] <= B.R_PHI_RANGE[1]),
        },
        "delta_R_phi_vs_previous_natural_baseline": dstr(delta_Rphi, 40),
        "delta_R2_vs_previous_natural_baseline": dstr(delta_R2, 40),
        "previous_natural_baseline_decimal80": {
            "R_phi": str(prev_Rphi), "R2": str(prev_R2)},
        "proven_checks": {
            "R_phi_gt_0": True, "R2_gt_0": True,
            "R_phi_ge_R2_ge_R_J": True,
            "R_phi_le_HminusL_eq_lnZ": True,
            "Rfull_le_lnD_minus_target": True,
            "Rphi_le_nln7_minus_target": True,
            "Rphi_above_n9": True,
        },
        "secs": {"hitting": round(t_hit, 3), "decimal80": round(t80, 2),
                 "decimal100": round(t100, 2), "total": round(time.time() - t_all, 2)},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
        "no_overclaim": ("Finite n21 witness verification only; no new generator/D; "
                         "no all-n proof, no Theta claim; corridor unchanged."),
        "corridor_unchanged": B.CORRIDOR,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("R_phi", dec80["R_phi"])
    print("R2", dec80["R2"])
    print("R_J", dec80["R_J"])
    print("R_full", dec80["R_full"])
    for k, v in dec_cmp.items():
        print("brief dec diff", k, "first at", v["first_differing_decimal_position"],
              "ndiff", v["n_differing_digits_in_brief_string"])
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", round(time.time() - t_all, 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
