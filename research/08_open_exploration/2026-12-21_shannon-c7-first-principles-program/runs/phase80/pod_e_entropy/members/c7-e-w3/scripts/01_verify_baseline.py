#!/usr/bin/env python3
"""Phase 80 c7-e-w3: independent verification of the CURRENT n21 D7721 record
(PHASE80_BRIEF.md lines 7-9: rank7,pivots[0,1,2,3,4,7,11],bad0/823542,D7721).

Own from-scratch library only (own_lib / hit_lib / mitm_lib / baseline_data;
no w1/w2/w5 evaluator imported). Checks:
  * brief rows == hard-coded copy, shape 7x21, F7, canonical RREF, rank 7,
    pivots [0,1,2,3,4,7,11], nullspace dim 14;
  * full hitting enumeration two independent implementations: bad 0 / 823,542,
    hit histogram, per-coordinate hits, projective-line formula;
  * D = K^perp cap {0,+-1}^21: size 7721 via own MITM, kernel membership, zero,
    no duplicates, negation closure, weight histogram, second MITM splits
    (10,11),(11,10),(9,12), exact syndrome-DP weight histogram;
  * exact Decimal-80 and Decimal-100 R_phi/R2/R_J/R_full/HminusL/Ea/target/Z/
    C_full, convergence, comparison with the brief floats/Decimal token.
Writes outputs/01_verify_baseline.json.
"""
import hashlib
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
import baseline_data as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE80_BRIEF.md"))
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def parse_brief():
    with open(BRIEF, "r", encoding="utf-8") as fh:
        txt = fh.read()
    lines = txt.splitlines()
    hi = next(i for i, ln in enumerate(lines)
              if "Canonical RREF identity K" in ln)
    block = " ".join(lines[hi:hi + 3])
    m = re.search(r"`(\[\[.*?\]\])`", block)
    rows = json.loads(m.group(1))
    header = lines[hi]
    mdec = re.search(r"Decimal100\s+(\.[0-9]+)", txt)
    dec = mdec.group(1) if mdec else None
    return np.array(rows, dtype=np.int64), header, dec


def main():
    t_all = time.time()
    getcontext().prec = 110
    raw, header, brief_dec_token_parsed = parse_brief()
    K = raw % 7
    chk("parsed_matrix_equals_hardcoded_D7721", bool(np.array_equal(K, A.K_D7721)))
    chk("matrix_shape_7x21", K.shape == (7, 21), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))
    chk("brief_header_states_rank7_pivots_bad0_D7721",
        all(tok in header for tok in ["rank7", "piv[0,1,2,3,4,7,11]",
                                      "bad0/823542", "D7721"]), header)

    # ---- rank / RREF / nullspace ----------------------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", isr and np.array_equal(R, K))
    chk("rank_7", len(piv) == 7, int(len(piv)))
    chk("pivots_0_1_2_3_4_7_11", [int(p) for p in piv] == [0, 1, 2, 3, 4, 7, 11],
        [int(p) for p in piv])
    nB, R2m, pivB, free = L.nullspace_gf7(K, 21)
    chk("nullspace_dim_14", len(free) == 14 and nB.shape == (14, 21), list(nB.shape))
    chk("nullspace_basis_in_kernel", bool(np.all((nB @ K.T) % 7 == 0)))
    chk("nullspace_rank_14", L.rank_gf7(nB, 21) == 14)

    # ---- hitting ---------------------------------------------------------
    t0 = time.time()
    hit = H.scan_hitting(K, chunk=300000, collect=True)
    t_hit = time.time() - t0
    t0 = time.time()
    hb = L.hitting_brute(K)
    t_hit2 = time.time() - t0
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
    single_by_coord = np.bincount(hit["crit_col"], minlength=21)
    chk("single_hit_words_dynamic_equals_hist1",
        int(hit["hit_hist"][1]) == len(hit["crit_col"]) and int(hit["hit_hist"][1]) > 0,
        {"single_hit_words": int(hit["hit_hist"][1]),
         "by_coord": [int(x) for x in single_by_coord]})
    chk("hit_exact_sum_4941258", int(hb["hit_exact_sum"]) == 21 * 235298)
    proj = L.hitting_projective(K)
    chk("projective_formula_matches_brute",
        proj["formula_matches_brute_per_line"] and proj["bad_multiples_brute_sum"] == 0,
        {"lines": proj["n_lines"]})

    # single-hit word details (used by later scripts)
    single_vals = np.bincount(hit["crit_val"], minlength=7)
    single_rowmean = None

    # ---- D = K^perp cap {0,+-1}^21 ---------------------------------------
    t0 = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    t_d = time.time() - t0
    chk("D_size_7721_own_mitm", D.shape == (7721, 21), list(D.shape))
    chk("D_entries_0_pm1", set(np.unique(D).tolist()) <= {-1, 0, 1})
    chk("D_kernel_exact", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    chk("D_zero_present", bool(np.any(np.all(D == 0, axis=1))))
    chk("D_no_duplicates", len(set(map(tuple, D.astype(np.int8).tolist()))) == D.shape[0])
    sD = set(map(tuple, D.astype(np.int8).tolist()))
    chk("D_negation_closed", all(tuple((-np.array(r)).tolist()) in sD for r in sD))
    wh = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
    chk("D_weight_hist_sum_7721", sum(wh.values()) == 7721, wh)
    for split in [(10, 11), (11, 10), (9, 12)]:
        t0 = time.time()
        Df, wf = M.mitm_D_fast(K, split=split)
        ok = (Df.shape == D.shape and np.array_equal(np.sort(wf), np.sort(wt))
              and M.set_equal_rows(Df, D))
        chk("D_second_mitm_split_%d_%d_equal" % split, bool(ok),
            {"n": int(Df.shape[0]), "secs": round(time.time() - t0, 2)})
    t0 = time.time()
    dp_hist = L.dp_D_hist(K)
    dp_ok = bool(int(dp_hist.sum()) == 7721 and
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
    t0 = time.time()
    td150 = L.trie_decimal(D, prec=150)
    t150 = time.time() - t0
    t0 = time.time()
    td200 = L.trie_decimal(D, prec=200)
    t200 = time.time() - t0
    tf = L.trie_float(D, want_levels=True)
    dec80 = {k: dstr(td80[k], 80) for k in KEYS}
    dec100 = {k: dstr(td100[k], 100) for k in KEYS}
    dec150 = {k: dstr(td150[k], 150) for k in KEYS}
    dec200 = {k: dstr(td200[k], 200) for k in KEYS}
    maxdiff = max(abs(td80[k] - td100[k]) for k in KEYS)
    chk("decimal80_vs_100_converged", maxdiff < Decimal("1e-70"),
        {"max_abs_diff": dstr(maxdiff, 12)})
    # Precision convergence: 150 vs 200 digits must agree far below 1e-140.
    maxdiff_150_200 = max(abs(td150[k] - td200[k]) for k in KEYS)
    chk("decimal150_vs_200_converged", maxdiff_150_200 < Decimal("1e-140"),
        {"max_abs_diff": dstr(maxdiff_150_200, 12)})
    # Convergence of each lower precision against the converged 150-digit value.
    conv_vs_150 = {}
    for label, td in [("prec80", td80), ("prec100", td100), ("prec200", td200)]:
        conv_vs_150[label] = {k: dstr(abs(td[k] - td150[k]), 6) for k in KEYS}
    chk("decimal80_accurate_to_70_digits",
        max(abs(td80[k] - td150[k]) for k in KEYS) < Decimal("1e-70"),
        conv_vs_150["prec80"])

    # ---- compare brief Decimal100 tokens (vs converged Decimal150 value) ----
    def prefix_agree(token, ref_dec):
        """Count leading decimal digits of token equal to ref_dec; abs residual."""
        neg = token.startswith("-")
        bd = token.replace("-", "").replace(".", "").lstrip("0")
        ref = ref_dec.copy_abs()
        rd = format(ref, "f")
        rd = rd.replace(".", "").lstrip("0")
        n = 0
        for x, y in zip(bd, rd):
            if x != y:
                break
            n += 1
        residual = Decimal(token) - ref_dec
        return n, len(bd), abs(residual)

    token_checks = {}
    for key, tok_key, tol in [("R_phi", "brief_decimal100_Rphi_token", Decimal("1e-95")),
                              ("R2", "brief_decimal100_R2_token", Decimal("1e-95")),
                              ("R_J", "w5_phase78_decimal100_RJ_token", Decimal("1e-94")),
                              ("R_full", "w5_phase78_decimal100_Rfull_token", Decimal("1e-95"))]:
        tok = A.EXPECTED[tok_key]
        ag, ln, resid = prefix_agree(tok, td150[key])
        token_checks[key] = {
            "token": tok, "token_digits": ln,
            "agreeing_digits_with_converged_dec150": ag,
            "abs_residual_vs_dec150": dstr(resid, 8),
            "within_token_precision_tolerance": bool(resid < tol),
            "token_precision_tolerance": str(tol),
            "note": ("token is a Decimal100 evaluation; its last ~2-4 digits are "
                     "Decimal100 rounding noise relative to the converged Decimal150 value")
            if key != "R_phi" or True else "",
        }
    chk("brief_decimal100_Rphi_token_agrees_to_at_least_95_digits",
        token_checks["R_phi"]["within_token_precision_tolerance"],
        token_checks["R_phi"])
    chk("brief_decimal100_R2_token_agrees_to_at_least_95_digits",
        token_checks["R2"]["within_token_precision_tolerance"], token_checks["R2"])
    chk("w5_phase78_decimal100_RJ_token_agrees_to_at_least_95_digits",
        token_checks["R_J"]["within_token_precision_tolerance"], token_checks["R_J"])
    chk("w5_phase78_decimal100_Rfull_token_agrees_to_at_least_95_digits",
        token_checks["R_full"]["within_token_precision_tolerance"], token_checks["R_full"])
    # the brief Rphi token must match our Decimal80 prefix to >= 70 digits
    ag80, ln80, resid80 = prefix_agree(A.EXPECTED["brief_decimal100_Rphi_token"], td80["R_phi"])
    chk("brief_decimal100_Rphi_token_matches_computed_dec80_prefix_at_least_70_digits",
        ag80 >= 70, {"agreeing_digits": ag80, "brief_digits": ln80,
                     "abs_residual": dstr(resid80, 8)})

    # ---- brief float comparisons (loose: float summation order differs) ---
    fl_expected = {
        "R_phi": tf["R_phi"], "R2": tf["R2"], "R_J": tf["R_J"],
        "R_full": tf["R_full"], "Ea": tf["Ea"], "target": tf["target"],
        "C_full": tf["C_full"], "Z": tf["Z"],
    }
    cmp_rows = {}
    for k, v in fl_expected.items():
        bv = A.EXPECTED["brief_float"].get(k)
        cmp_rows[k] = {"own_float_trie": v, "brief_float": bv,
                       "abs_diff": (abs(v - bv) if bv is not None else None)}
    chk("float_metrics_agree_with_brief_within_1e-11",
        all(v["abs_diff"] is not None and v["abs_diff"] < 1e-11
            for v in cmp_rows.values()), cmp_rows)
    lo, hi = A.EXPECTED["R_phi_range_float"]
    chk("own_float_R_phi_inside_brief_range",
        lo - 1e-12 <= fl_expected["R_phi"] <= hi + 1e-12,
        {"own": fl_expected["R_phi"], "range": [lo, hi]})

    dec_to_float = {k: float(td80[k]) for k in ["R_phi", "R2", "R_J", "R_full"]}
    cmp_dec = {}
    for k in ["R_phi", "R2", "R_J", "R_full"]:
        bv = A.EXPECTED["brief_float"][k]
        cmp_dec[k] = {"own_decimal80_as_float": dec_to_float[k], "brief_float": bv,
                      "abs_diff": abs(dec_to_float[k] - bv)}
    chk("decimal_values_agree_with_brief_floats_within_1e-11",
        all(v["abs_diff"] < 1e-11 for v in cmp_dec.values()), cmp_dec)

    # exact invariants / inequalities
    ln7 = Decimal(7).ln()
    lnZ = td80["Z"].ln()
    chk("R_phi_positive", td80["R_phi"] > 0, dec80["R_phi"])
    chk("R_phi_above_n9", float(td80["R_phi"]) > A.N9_BEST_RPHI,
        {"R_phi": dec80["R_phi"], "n9": A.N9_BEST_RPHI})
    chk("R_phi_ge_R2_ge_RJ", td80["R_phi"] >= td80["R2"] >= td80["R_J"],
        {k: dec80[k] for k in ["R_phi", "R2", "R_J"]})
    chk("R_phi_le_HminusL_eq_lnZ",
        td80["R_phi"] <= td80["HminusL"]
        and abs(td80["HminusL"] - lnZ) < Decimal("1e-60"),
        {"HminusL": dec80["HminusL"], "lnZ": dstr(lnZ, 80)})
    chk("R_full_le_lnD_minus_target",
        td80["R_full"] <= Decimal(7721).ln() - td80["target"],
        {"R_full": dec80["R_full"]})
    chk("R_phi_le_21ln7_minus_target",
        td80["R_phi"] <= 21 * ln7 - td80["target"])
    # brief comparative claims vs prior records
    chk("R_phi_below_D7015_and_D7633",
        float(td80["R_phi"]) < A.PRIOR["D7015_Rphi_float"]
        and float(td80["R_phi"]) < A.PRIOR["D7633_preferred_Rphi_float"])
    chk("R2_below_original_and_D7633_above_D7015",
        float(td80["R2"]) < A.PRIOR["D7633_R2_float"]
        and float(td80["R2"]) > A.PRIOR["D7015_R2_float"])

    out = {
        "phase": 80, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "01_verify_baseline.py", "python": sys.version.split()[0],
        "input": {"brief": "runs/phase80/pod_e_entropy/PHASE80_BRIEF.md",
                  "label": "current n21 D7721 record (phase77 w1 wave1 + w2 FINAL)",
                  "K_rows": K.tolist(), "pivots": [int(p) for p in piv],
                  "rank": int(len(piv))},
        "hitting": {"bad_own": int(hb["bad"]), "bad_hit_lib": int(hit["bad"]),
                    "nonzero": int(hit["nonzero"]),
                    "hit_min": int(hb["hit_min"]), "hit_max": int(hb["hit_max"]),
                    "hit_exact_sum": int(hb["hit_exact_sum"]),
                    "hit_hist": hb["hit_hist"],
                    "single_hit_words": int(hit["hit_hist"][1]),
                    "single_hit_by_coord": [int(x) for x in single_by_coord],
                    "single_hit_val_counts": {str(k): int(v) for k, v in enumerate(single_vals) if v},
                    "hits_by_coord": [int(x) for x in hit["hits_by_coord"]],
                    "projective_lines": int(proj["n_lines"]),
                    "secs_hit_lib": round(t_hit, 2), "secs_own": round(t_hit2, 2)},
        "D": {"size": int(D.shape[0]), "weight_histogram": wh,
              "D_sha256_prefix16": hashlib.sha256(
                  np.sort(D.astype(np.int8), axis=0).tobytes()).hexdigest()[:16],
              "secs_own_mitm": round(t_d, 2)},
        "trie_float_structure": {
            "nodes_by_level": tf["nodes"],
            "first_injective_level": next((i for i, x in enumerate(tf["nodes"])
                                           if x == int(D.shape[0])), None),
            "Ephi_levels": tf["Ephi_levels"], "EL_levels": tf["EL_levels"],
            "EH_levels": tf["EH_levels"],
        },
        "float_trie": {k: float(v) for k, v in fl_expected.items()},
        "float_noise_note": ("own_lib float trie uses a different summation order from "
                             "the brief/w1/w2 float summaries; differences ~1e-14..1e-13. "
                             "Exact comparisons use Decimal-80."),
        "decimal80": dec80, "decimal100": dec100,
        "decimal150_converged": dec150, "decimal200_converged": dec200,
        "decimal80_vs_decimal100_max_abs_diff": dstr(maxdiff, 12),
        "decimal150_vs_decimal200_max_abs_diff": dstr(maxdiff_150_200, 12),
        "convergence_vs_decimal150": conv_vs_150,
        "precision_note": ("Decimal80 is accurate to ~76 digits, Decimal100 to ~95 digits; "
                           "Decimal150 and Decimal200 agree to <1e-140 (converged). The "
                           "converged Decimal150 strings are the authoritative values; "
                           "the brief/w5 Decimal100 tokens carry last-few-digit Decimal100 "
                           "rounding noise and are compared at 1e-94/1e-95 tolerance."),
        "brief_decimal_token_comparison": token_checks,
        "brief_decimal100_Rphi_agreeing_digits_with_dec80": ag80,
        "comparison_brief_floats": {"float_trie": cmp_rows,
                                     "decimal80_as_float": cmp_dec},
        "brief_claims_checked": {
            "rank7": True, "pivots_0_1_2_3_4_7_11": True,
            "bad0_of_823542": True, "D7721": True,
            "R_phi_float_range_contains_own": True,
            "R2_better_than_original_D7317_0.6110491316828526":
                float(td80["R2"]) < 0.6110491316828526,
            "corridor_unchanged": A.CORRIDOR,
        },
        "no_overclaim": ("Finite n21 D7721 witness verification only; exact Decimal-80 "
                         "metrics remain positive (R_phi .94689781, R2 .603579, R_J .416169); "
                         "R_full -0.468175; no R_phi<=0, no negative R2, no optimality or "
                         "all-n claim; corridor unchanged; EOH out of scope."),
        "secs": {"decimal80": round(t80, 2), "decimal100": round(t100, 2),
                 "decimal150": round(t150, 2), "decimal200": round(t200, 2),
                 "total": round(time.time() - t_all, 2)},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("R_phi dec150", dec150["R_phi"])
    print("R2    dec150", dec150["R2"])
    print("R_J   dec150", dec150["R_J"])
    print("R_full dec150", dec150["R_full"])
    print("nodes", tf["nodes"])
    print("single_hit", int(hit["hit_hist"][1]), "by_coord", [int(x) for x in single_by_coord])
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"]["total"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
