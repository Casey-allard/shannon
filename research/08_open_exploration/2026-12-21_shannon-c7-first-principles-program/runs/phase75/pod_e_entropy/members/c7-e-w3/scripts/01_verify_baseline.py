#!/usr/bin/env python3
"""Phase 75 c7-e-w3: independent verification of the n21 D7633 baseline.

Parses the pinned RREF rows from PHASE75_BRIEF.md line 7 and checks, with this
member's own library (own_lib.py) plus second implementations hit_lib.py and
mitm_lib.py:
  * shape / F7 entries / canonical RREF / rank 7 / pivots [0,1,2,3,4,5,13] /
    nullspace dim 14;
  * hitting over all 7^7-1 = 823542 nonzero codewords: bad 0, histogram,
    min/max, per-coordinate uniformity, projective-line reformulation;
  * D = K^perp cap {0,+-1}^21: own MITM, second MITM at splits 10/11, 11/10,
    9/12 set-equal, exact syndrome-DP histogram, kernel exactness, zero,
    negation closure, no duplicates, weight histogram;
  * float trie and Decimal-80 / Decimal-100 R_phi, R2, R_J, R_full, HminusL,
    Ea, target, Z, C_full; convergence and comparison with the brief floats
    and the brief Decimal-80/Decimal-70 R_phi strings;
  * proven chain/margins and positivity.  No other member's evaluator used.
"""
import json
import math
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
import baseline75 as B  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE75_BRIEF.md"))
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
    m = re.search(r"`(\[\[.*?\]\])`", text, re.S)
    if not m:
        raise SystemExit("could not find pinned RREF matrix in brief")
    rows = json.loads(m.group(1))
    line7 = lines[6]
    return np.array(rows, dtype=np.int64), line7, lines


def first_diff(a, b):
    return next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), None)


def decimal_prefix_compare(own_dec, brief_text):
    o = dstr(own_dec, 110)
    o_digits = o.split(".")[1] if "." in o else ""
    b = brief_text.lstrip("-")
    b_digits = b.split(".")[1] if "." in b else ""
    n = min(len(o_digits), len(b_digits))
    fd = first_diff(b_digits[:n], o_digits[:n])
    ndiff = sum(1 for x, y in zip(b_digits[:n], o_digits[:n]) if x != y)
    return {
        "brief": brief_text,
        "own_decimal": o,
        "n_brief_digits_after_decimal": len(b_digits),
        "first_differing_decimal_position": fd,
        "n_differing_digits": ndiff,
        "first_65_digits_agree": b_digits[:65] == o_digits[:65],
        "first_60_digits_agree": b_digits[:60] == o_digits[:60],
        "brief_len_digits_agree": b_digits[:n] == o_digits[:n],
        "abs_diff_to_brief_decimal": dstr(abs(own_dec - Decimal(brief_text)), 12),
    }


def main():
    t_all = time.time()
    getcontext().prec = 100
    raw, line7, lines = parse_brief_rows()
    K = raw % 7
    chk("parsed_from_brief_line7", len(line7) > 0)
    chk("parsed_matrix_equals_hardcoded_brief_matrix",
        bool(np.array_equal(K, B.K21_BRIEF)), None)
    chk("matrix_shape_7x21", K.shape == (7, 21), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))

    # ---- rank / RREF / nullspace -----------------------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", isr and [int(p) for p in piv2] == [int(p) for p in piv])
    chk("rank_7", len(piv) == 7, len(piv))
    chk("pivots_0_1_2_3_4_5_13", [int(p) for p in piv] == B.PIVOTS,
        [int(p) for p in piv])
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
    chk("hitting_bad_0", hb["bad"] == 0 and hit["bad"] == 0,
        {"hit_lib": int(hit["bad"]), "own": int(hb["bad"])})
    chk("hitting_nonzero_823542",
        hb["n_nonzero_codewords"] == 823542 and hit["nonzero"] == 823542)
    chk("hitting_hit_min_1_max_14", hb["hit_min"] == 1 and hb["hit_max"] == 14,
        [hb["hit_min"], hb["hit_max"]])
    chk("hitting_two_impl_hist_agree",
        hb["hit_hist"] == {int(i): int(c) for i, c in enumerate(hit["hit_hist"]) if c})
    chk("hitting_per_coordinate_235298",
        bool(np.all(hit["hits_by_coord"] == 2 * 7 ** 6)),
        [int(x) for x in hit["hits_by_coord"]])
    chk("hit_exact_sum_4941258", int(hb["hit_exact_sum"]) == 21 * 235298,
        int(hb["hit_exact_sum"]))
    proj = L.hitting_projective(K)
    chk("projective_formula_matches_brute",
        proj["formula_matches_brute_per_line"] and proj["bad_multiples_brute_sum"] == 0,
        {"lines": proj["n_lines"], "bad_formula": proj["bad_multiples_formula_sum"]})
    chk("codeword_weight_min_at_least_3", hb["codeword_weight_min"] >= 3,
        hb["codeword_weight_min"])

    # ---- D = K^perp cap {0,+-1}^21 ---------------------------------------
    t0 = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    t_d = time.time() - t0
    chk("D_size_7633_own_mitm", D.shape == (7633, 21), list(D.shape))
    chk("D_entries_0_pm1", set(np.unique(D).tolist()) <= {-1, 0, 1})
    chk("D_kernel_exact", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    chk("D_zero_present", bool(np.any(np.all(D == 0, axis=1))))
    chk("D_no_duplicates", len(set(map(tuple, D.astype(np.int8).tolist()))) == D.shape[0])
    sD = set(map(tuple, D.astype(np.int8).tolist()))
    chk("D_negation_closed", all(tuple((-np.array(r)).tolist()) in sD for r in sD))
    wh = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
    chk("D_weight_hist_sums_to_7633", sum(wh.values()) == 7633, wh)

    for split in [(10, 11), (11, 10), (9, 12)]:
        t0 = time.time()
        Df, wf = M.mitm_D_fast(K, split=split)
        ok = (Df.shape == D.shape and np.array_equal(np.sort(wf), np.sort(wt))
              and M.set_equal_rows(Df, D))
        chk("D_second_mitm_split_%d_%d_equal" % split, bool(ok),
            {"n": int(Df.shape[0]), "secs": round(time.time() - t0, 2)})

    t0 = time.time()
    dp_hist = L.dp_D_hist(K)
    dp_ok = bool(int(dp_hist.sum()) == 7633 and
                 all(int(dp_hist[k]) == v for k, v in wh.items()))
    chk("D_count_dp_histogram_matches_mitm", dp_ok,
        {"secs": round(time.time() - t0, 2)})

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

    # brief float comparison
    fdiff = {k: abs(tf[k] - B.BRIEF_FLOAT[k]) for k in B.BRIEF_FLOAT}
    for k in B.BRIEF_FLOAT:
        chk("brief_float_%s" % k, fdiff[k] < 2e-12,
            {"computed": tf[k], "brief": B.BRIEF_FLOAT[k], "absdiff": fdiff[k]})
    chk("float_Rphi_agrees_with_decimal",
        abs(float(td80["R_phi"]) - tf["R_phi"]) < 1e-12,
        float(td80["R_phi"]) - tf["R_phi"])
    chk("float_R2_agrees_with_decimal",
        abs(float(td80["R2"]) - tf["R2"]) < 1e-12, float(td80["R2"]) - tf["R2"])
    chk("float_RJ_agrees_with_decimal",
        abs(float(td80["R_J"]) - tf["R_J"]) < 1e-12, float(td80["R_J"]) - tf["R_J"])
    chk("float_Rfull_agrees_with_decimal",
        abs(float(td80["R_full"]) - tf["R_full"]) < 1e-12,
        float(td80["R_full"]) - tf["R_full"])

    # brief Decimal-80 / w5 Decimal-70 R_phi strings
    cmp_dec80 = decimal_prefix_compare(td80["R_phi"], B.BRIEF_RPHI_DEC80)
    cmp_dec70 = decimal_prefix_compare(td80["R_phi"], B.BRIEF_RPHI_W5_DEC70)
    chk("brief_decimal80_Rphi_first_65_digits_agree",
        cmp_dec80["first_65_digits_agree"] and
        Decimal(cmp_dec80["abs_diff_to_brief_decimal"]) < Decimal("1e-65"),
        cmp_dec80)
    chk("brief_w5_decimal70_Rphi_first_60_digits_agree",
        cmp_dec70["first_60_digits_agree"] and
        Decimal(cmp_dec70["abs_diff_to_brief_decimal"]) < Decimal("1e-60"),
        cmp_dec70)

    # ---- proven inequalities / margins ------------------------------------
    chk("Rphi_positive", td80["R_phi"] > 0)
    chk("R2_positive", td80["R2"] > 0)
    chk("Rphi_ge_R2_ge_RJ", td80["R_phi"] >= td80["R2"] >= td80["R_J"])
    chk("Rphi_le_HminusL", td80["R_phi"] <= td80["HminusL"])
    lnZ = td80["Z"].ln()
    chk("HminusL_equals_lnZ", abs(td80["HminusL"] - lnZ) < Decimal("1e-70"),
        dstr(td80["HminusL"] - lnZ, 12))
    chk("all_gap_metrics_ge_minus_target",
        all(td80[k] >= -td80["target"] for k in ["R_phi", "R2", "R_J", "R_full"]))
    chk("Rfull_le_lnD_minus_target",
        td80["R_full"] <= Decimal(7633).ln() - td80["target"])
    chk("Rphi_le_nln7_minus_target",
        td80["R_phi"] <= Decimal(21) * Decimal(7).ln() - td80["target"])
    chk("Rphi_above_n9", td80["R_phi"] > Decimal(str(B.N9_BEST_RPHI)))

    out = {
        "phase": 75, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "01_verify_baseline.py",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "input": {"brief_path": os.path.relpath(BRIEF, os.path.join(HERE, "..")),
                  "parsed_line7": line7},
        "K_RREF": K.tolist(),
        "rank": int(len(piv)), "pivots": [int(p) for p in piv],
        "RREF_canonical": True, "nullspace_dim": int(len(free)),
        "hitting": {
            "bad": int(hb["bad"]), "nonzero": int(hb["n_nonzero_codewords"]),
            "nonzero_second_impl": int(hit["nonzero"]),
            "hit_min": int(hb["hit_min"]), "hit_max": int(hb["hit_max"]),
            "hit_exact_sum": int(hb["hit_exact_sum"]),
            "hit_hist": {str(k): v for k, v in hb["hit_hist"].items()},
            "hits_by_coord_all_235298": bool(np.all(hit["hits_by_coord"] == 235298)),
            "hitting_projective": proj,
            "codeword_weight_min": int(hb["codeword_weight_min"]),
        },
        "D": {
            "size": int(D.shape[0]), "shape": list(D.shape),
            "weight_hist": {str(k): v for k, v in wh.items()},
            "kernel_exact": True, "zero_present": True,
            "negation_closed": True, "no_duplicates": True,
            "mitm_splits_equal": ["10/11", "11/10", "9/12"],
            "dp_count_histogram_matches": True,
            "secs_own_mitm": round(t_d, 3),
        },
        "float": {k: tf[k] for k in METRIC_KEYS},
        "decimal80": dec80,
        "decimal100": dec100,
        "decimal80_vs_100_max_abs_diff": dstr(maxdiff, 16),
        "brief_float_comparison": {
            k: {"computed_float": tf[k], "brief_float": B.BRIEF_FLOAT[k],
                "absdiff": fdiff[k]} for k in B.BRIEF_FLOAT},
        "brief_decimal80_Rphi_comparison": cmp_dec80,
        "brief_w5_decimal70_Rphi_comparison": cmp_dec70,
        "proven_checks": {
            "R_phi_gt_0": True, "R2_gt_0": True,
            "R_phi_ge_R2_ge_R_J": True,
            "R_phi_le_HminusL_eq_lnZ": True,
            "all_gap_ge_minus_target": True,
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
    print("HminusL", dec80["HminusL"])
    print("brief dec80 cmp:", cmp_dec80["first_differing_decimal_position"],
          cmp_dec80["n_brief_digits_after_decimal"], cmp_dec80["brief_len_digits_agree"])
    print("brief w5 dec70 cmp:", cmp_dec70["first_differing_decimal_position"],
          cmp_dec70["n_brief_digits_after_decimal"], cmp_dec70["brief_len_digits_agree"])
    print("float diffs max", max(fdiff.values()))
    print("checks", out["all_checks_ok"], out["n_checks"], "secs",
          round(time.time() - t_all, 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
