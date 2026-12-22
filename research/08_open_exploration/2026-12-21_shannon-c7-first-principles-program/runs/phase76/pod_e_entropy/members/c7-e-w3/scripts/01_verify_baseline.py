#!/usr/bin/env python3
"""Phase 76 c7-e-w3: independent verification of the ordered n21 D7633 record.

Reads PHASE76_BRIEF.md, parses the pinned ordered RREF rows, and checks:
  * matrix shape/entries, canonical RREF, rank 7, pivots [0,1,2,3,4,5,13],
    nullspace dimension 14;
  * full hitting enumeration: bad 0 / 823,542, per-coordinate hits, hist;
  * D = K^perp cap {0,+-1}^21: size 7633 via own MITM, second MITM at several
    splits set-equal, kernel-exact, zero/negation/no-dups, weight histogram,
    exact syndrome-DP weight histogram agreement;
  * exact Decimal-80 and Decimal-100 R_phi / R2 / R_J / R_full / HminusL / Ea /
    target / Z / C_full, convergence, comparison with the brief values and the
    Phase-74 w5/w2 Decimal audit strings.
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
import baseline76 as B  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE76_BRIEF.md"))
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
    header_idx = next(i for i, ln in enumerate(lines)
                      if "CURRENT n21 record D7633" in ln)
    header = lines[header_idx]
    row_line = ""
    rows = None
    for ln in lines[header_idx:header_idx + 4]:
        m = re.search(r"`(\[\[.*?\]\])`", ln)
        if m:
            row_line = ln
            rows = json.loads(m.group(1))
            break
    if rows is None:
        raise SystemExit("could not find canonical RREF rows after D7633 header")
    return np.array(rows, dtype=np.int64), header, row_line


def main():
    t_all = time.time()
    getcontext().prec = 100
    raw, header, row_line = parse_brief_rows()
    K = raw % 7
    chk("parsed_from_brief_D7633_block", len(header) > 0 and len(row_line) > 0)
    chk("parsed_matrix_equals_hardcoded_brief_matrix",
        bool(np.array_equal(K, B.K_BRIEF)), None)
    chk("matrix_shape_7x21", K.shape == (7, 21), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))
    chk("brief_header_states_D7633_pivots",
        "pivots[0,1,2,3,4,5,13]" in header and "bad0/823542" in header and "D7633" in header)

    # ---- rank / RREF / nullspace -----------------------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", isr and [int(p) for p in piv2] == [int(p) for p in piv])
    chk("rank_7", len(piv) == 7, len(piv))
    chk("pivots_0_1_2_3_4_5_13", [int(p) for p in piv] == B.PIVOTS, [int(p) for p in piv])
    chk("RREF_idempotent", bool(np.array_equal(L.rref_gf7(R)[0], R)))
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
        {"single_hit_words": int(hit["hit_hist"][1])})
    chk("hit_exact_sum_4941258", int(hb["hit_exact_sum"]) == 21 * 235298)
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
    chk("D_weight_hist_sum_7633", sum(wh.values()) == 7633, wh)
    # second MITM implementation at several splits
    splits_ok = {}
    for split in [(10, 11), (11, 10), (9, 12)]:
        t0 = time.time()
        Df, wf = M.mitm_D_fast(K, split=split)
        ok = (Df.shape == D.shape and np.array_equal(np.sort(wf), np.sort(wt))
              and M.set_equal_rows(Df, D))
        splits_ok["%d_%d" % split] = bool(ok)
        chk("D_second_mitm_split_%d_%d_equal" % split, bool(ok),
            {"n": int(Df.shape[0]), "secs": round(time.time() - t0, 2)})
    # independent count-only check by the exact syndrome DP (weight histogram)
    t0 = time.time()
    try:
        dp_hist = L.dp_D_hist(K)
        dp_ok = bool(int(dp_hist.sum()) == 7633 and
                     all(int(dp_hist[k]) == v for k, v in wh.items()))
        chk("D_count_dp_histogram_matches_mitm", dp_ok,
            {"secs": round(time.time() - t0, 2)})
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

    # brief Decimal70 R_phi string comparison
    btxt = B.R_phi_DEC70_BRIEF
    o80 = dec80["R_phi"]
    agree_digits = B.decimal_places_agreeing(btxt, o80)
    bd = btxt.lstrip("-").replace(".", "")
    od = o80.lstrip("-").replace(".", "")
    first_diff = next((i for i, (x, y) in enumerate(zip(bd, od)) if x != y), None)
    chk("brief_decimal70_Rphi_sign_and_first_64_agree",
        agree_digits >= 64, {"agreeing_digits": agree_digits,
                             "first_differing_digit_index": first_diff})
    brief_dec_cmp = {
        "R_phi": {
            "brief": btxt, "computed_decimal80": o80,
            "agreeing_digits_including_integer": agree_digits,
            "first_differing_digit_index": first_diff,
            "brief_len_after_point": len(btxt.split(".")[1]),
        }
    }
    # w5 Decimal70 audit strings
    w5_cmp = {}
    for k, txt in B.W5_DEC70.items():
        ag = B.decimal_places_agreeing(txt, dec80[k])
        w5_cmp[k] = {"w5_decimal70": txt, "computed_decimal80": dec80[k],
                     "agreeing_digits": ag}
    chk("w5_decimal70_Rphi_R2_RJ_Rfull_first_64_agree",
        all(v["agreeing_digits"] >= 64 for v in w5_cmp.values()),
        {k: v["agreeing_digits"] for k, v in w5_cmp.items()})
    # w2 Decimal80 R_phi prefix
    w2_agree = B.decimal_places_agreeing(B.W2_DEC80_RPHI, dec80["R_phi"])
    w2_is_prefix = dec80["R_phi"].startswith(B.W2_DEC80_RPHI)
    chk("w2_decimal70_string_is_prefix_of_computed_decimal80",
        w2_is_prefix and w2_agree == len(B.W2_DEC80_RPHI.replace(".", "")),
        {"agreeing_digits": w2_agree, "w2_decimals": len(B.W2_DEC80_RPHI.split(".")[1])})
    # float values vs brief printed floats
    brief_floats = {
        "R_phi": B.R_phi_FLOAT_BRIEF, "R2": B.R2_FLOAT_BRIEF,
        "R_J": B.RJ_FLOAT_BRIEF, "R_full": B.RFULL_FLOAT_BRIEF,
        "HminusL": B.HMINUSL_FLOAT_BRIEF, "Ea": B.EA_FLOAT_BRIEF,
        "target": B.TARGET_FLOAT_BRIEF, "C_full": B.CFULL_FLOAT_BRIEF,
        "Z": B.Z_FLOAT_BRIEF,
    }
    float_cmp = {k: {"brief": brief_floats[k], "computed_float": float(tf[k]),
                     "abs_diff": abs(float(tf[k]) - brief_floats[k])}
                 for k in brief_floats}
    chk("float_metrics_match_brief_printed_within_1e-11",
        all(v["abs_diff"] < 1e-11 for v in float_cmp.values()),
        {k: v["abs_diff"] for k, v in float_cmp.items()})
    chk("float_Rphi_agrees_with_decimal80_within_1e-12",
        abs(float(td80["R_phi"]) - tf["R_phi"]) < 1e-12,
        float(td80["R_phi"]) - tf["R_phi"])
    # note: our float trie R_phi differs from brief printed float by ~2e-14
    chk("float_Rphi_close_to_brief_float", abs(tf["R_phi"] - B.R_phi_FLOAT_BRIEF) < 1e-12,
        tf["R_phi"] - B.R_phi_FLOAT_BRIEF)
    # converged exact comparison against the brief's float threshold string:
    # the threshold is only 16 significant digits, compare at that precision.
    thr = Decimal(B.R_PHI_BRIEF_THRESHOLD_EXACT)
    # The brief/task float threshold ".9606797317418048" is ~7.6e-16 ABOVE the
    # converged value; the authoritative comparison is against Decimal70.
    chk("brief_float_threshold_above_converged_and_within_2e-15",
        Decimal(0) < thr - td80["R_phi"] < Decimal("2e-15"),
        dstr(td80["R_phi"] - thr, 20))
    # positivity / inequalities
    chk("Rphi_positive", td80["R_phi"] > 0)
    chk("R2_positive", td80["R2"] > 0)
    chk("Rphi_ge_R2_ge_RJ", td80["R_phi"] >= td80["R2"] >= td80["R_J"])
    chk("Rphi_le_HminusL", td80["R_phi"] <= td80["HminusL"])
    lnZ = td80["Z"].ln()
    chk("HminusL_equals_lnZ", abs(td80["HminusL"] - lnZ) < Decimal("1e-70"),
        dstr(td80["HminusL"] - lnZ, 12))
    chk("all_metrics_ge_minus_target",
        all(td80[k] >= -td80["target"] for k in METRIC_KEYS[:4]))
    chk("Rfull_le_lnD_minus_target",
        td80["R_full"] <= Decimal(7633).ln() - td80["target"])
    chk("Rphi_le_nln7_minus_target",
        td80["R_phi"] <= Decimal(21) * Decimal(7).ln() - td80["target"])
    chk("Rphi_above_n9", td80["R_phi"] > Decimal(str(B.N9_BEST_RPHI)))
    chk("no_Rphi_le_0", td80["R_phi"] > 0)

    out = {
        "phase": 76, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "01_verify_baseline.py",
        "python": sys.version.split()[0],
        "input": {"brief_path": os.path.relpath(BRIEF, os.path.join(HERE, "..")),
                  "parsed_header": header, "parsed_rows_line_chars": len(row_line)},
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
            "single_hit_words": int(hit["hit_hist"][1]),
            "single_hit_by_coord": {str(i): int(single_by_coord[i]) for i in range(21)},
            "codeword_weight_min": int(hb["codeword_weight_min"]),
            "hitting_projective": proj,
        },
        "D": {
            "size": int(D.shape[0]), "shape": list(D.shape),
            "weight_hist": {str(k): v for k, v in wh.items()},
            "kernel_exact": True, "zero_present": True,
            "negation_closed": True, "no_duplicates": True,
            "mitm_splits_equal": splits_ok,
            "secs_own_mitm": round(t_d, 3),
        },
        "float": {k: tf[k] for k in METRIC_KEYS},
        "decimal80": dec80,
        "decimal100": dec100,
        "decimal80_vs_100_max_abs_diff": dstr(maxdiff, 16),
        "brief_decimal_comparison": brief_dec_cmp,
        "w5_decimal70_comparison": w5_cmp,
        "w2_decimal80_Rphi_prefix_agreeing_digits": w2_agree,
        "brief_float_comparison": float_cmp,
        "brief_float_Rphi": B.R_phi_FLOAT_BRIEF,
        "float_Rphi": tf["R_phi"],
        "converged_vs_brief_threshold_16digit": dstr(td80["R_phi"] - thr, 20),
        "proven_checks": {
            "R_phi_gt_0": True, "R2_gt_0": True,
            "R_phi_ge_R2_ge_R_J": True,
            "R_phi_le_HminusL_eq_lnZ": True,
            "Rfull_le_lnD_minus_target": True,
            "Rphi_le_nln7_minus_target": True,
            "Rphi_above_n9": True,
        },
        "secs": {"hitting_hit_lib": round(t_hit, 3),
                 "hitting_own": round(t_hit2, 3),
                 "decimal80": round(t80, 2), "decimal100": round(t100, 2),
                 "total": round(time.time() - t_all, 2)},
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
    print("Ea", dec80["Ea"], "target", dec80["target"],
          "Z", dec80["Z"], "C_full", dec80["C_full"])
    print("float R_phi", tf["R_phi"], "brief", B.R_phi_FLOAT_BRIEF,
          "diff", tf["R_phi"] - B.R_phi_FLOAT_BRIEF)
    print("brief dec70 R_phi agreeing digits", agree_digits,
          "first diff", first_diff)
    print("w5 agreeing digits", {k: v["agreeing_digits"] for k, v in w5_cmp.items()})
    print("checks", out["all_checks_ok"], out["n_checks"],
          "secs", round(time.time() - t_all, 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
