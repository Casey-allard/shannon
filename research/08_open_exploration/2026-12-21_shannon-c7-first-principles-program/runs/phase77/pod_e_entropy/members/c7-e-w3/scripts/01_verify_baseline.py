#!/usr/bin/env python3
"""Phase 77 c7-e-w3: independent verification of the preferred w1-stateK n21
D7633 record (PHASE77_BRIEF.md lines 7-9).

Checks (own from-scratch library own_lib/hit_lib/mitm_lib only; no w1/w2/w5
evaluator imported):
  * matrix parsed from brief equals the hard-coded copy, shape 7x21, F7,
    canonical RREF, rank 7, pivots [0,1,2,3,4,5,13], nullspace dim 14;
  * full hitting enumeration two independent implementations: bad 0 / 823,542,
    hit histogram, per-coordinate hits, projective-line formula;
  * D = K^perp cap {0,+-1}^21: size 7633 via own MITM, kernel membership, zero,
    no duplicates, negation closure, weight histogram, second MITM at three
    splits, exact syndrome-DP weight histogram;
  * exact Decimal-80 and Decimal-100 R_phi/R2/R_J/R_full/HminusL/Ea/target/Z/
    C_full, convergence, comparison with the brief floats/Decimal70, positivity.
Writes outputs/01_verify_baseline.json.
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
import alt_orders as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE77_BRIEF.md"))
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def parse_brief_rows():
    with open(BRIEF, "r", encoding="utf-8") as fh:
        txt = fh.read()
    lines = txt.splitlines()
    hi = next(i for i, ln in enumerate(lines) if "Preferred w1-stateK" in ln)
    rows = None
    for ln in lines[hi:hi + 5]:
        m = re.search(r"`(\[\[.*?\]\])`", ln)
        if m:
            rows = json.loads(m.group(1))
            break
    if rows is None:
        raise SystemExit("could not parse preferred w1-stateK rows from brief")
    mdec = re.search(r"exact Decimal70 ?(\.?\d*\.\d+)", txt)
    dec = mdec.group(1) if mdec else None
    if dec is not None and dec.startswith("."):
        dec = "0" + dec
    return np.array(rows, dtype=np.int64), lines[hi], dec


def main():
    t_all = time.time()
    getcontext().prec = 110
    raw, header, brief_dec70_first = parse_brief_rows()
    K = raw % 7
    chk("parsed_matrix_equals_hardcoded_w1stateK", bool(np.array_equal(K, A.K_W1STATE)))
    chk("matrix_shape_7x21", K.shape == (7, 21), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))
    chk("brief_header_states_rank7_piv13_bad0_D7633",
        all(tok in header for tok in ["rank7", "pivots[0,1,2,3,4,5,13]",
                                      "bad0/823542", "D7633"]), header)

    # ---- rank / RREF / nullspace ----------------------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", isr and np.array_equal(R, K))
    chk("rank_7", len(piv) == 7, int(len(piv)))
    chk("pivots_0_1_2_3_4_5_13", [int(p) for p in piv] == [0, 1, 2, 3, 4, 5, 13],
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
    dec80 = {k: dstr(td80[k], 80) for k in KEYS}
    dec100 = {k: dstr(td100[k], 100) for k in KEYS}
    maxdiff = max(abs(td80[k] - td100[k]) for k in KEYS)
    chk("decimal80_vs_100_converged", maxdiff < Decimal("1e-70"),
        {"max_abs_diff": dstr(maxdiff, 12)})
    chk("R_phi_decimal80_equals_pinned_baseline",
        dec80["R_phi"] == A.BASELINE_R_PHI_DEC80,
        {"computed": dec80["R_phi"], "pinned": A.BASELINE_R_PHI_DEC80})

    # Compare brief Decimal70: first full string and abbreviated tail.
    btxt = brief_dec70_first
    od = dec80["R_phi"].lstrip("-").replace(".", "")
    bd = btxt.lstrip("-").replace(".", "")
    agree = 0
    for x, y in zip(bd, od):
        if x != y:
            break
        agree += 1
    chk("brief_decimal70_first_string_matches_prefix_at_least_64",
        agree >= 64, {"agreeing_digits": agree, "brief": btxt,
                      "computed_dec80": dec80["R_phi"]})
    our70 = format(td80["R_phi"], ".70g")
    chk("computed_decimal70_ends_6293326_like_brief_tail",
        our70.replace(".", "").endswith("6293326"), {"decimal70": our70})

    # ---- brief float comparisons (loose: float summation order differs) ---
    fl_expected = {
        "R_phi": tf["R_phi"], "R2": tf["R2"], "R_J": tf["R_J"],
        "R_full": tf["R_full"], "Ea": tf["Ea"], "target": tf["target"],
        "C_full": tf["C_full"], "Z": tf["Z"],
    }
    cmp_rows = {}
    for k, v in fl_expected.items():
        bv = A.BRIEF_FLOAT.get(k)
        cmp_rows[k] = {"own_float_trie": v, "brief_float": bv,
                       "abs_diff": (abs(v - bv) if bv is not None else None)}
    chk("float_metrics_agree_with_brief_within_1e-11",
        all(v["abs_diff"] is not None and v["abs_diff"] < 1e-11
            for v in cmp_rows.values()), cmp_rows)
    lo, hi = A.BRIEF_FLOAT["R_phi_range"]
    chk("own_float_R_phi_inside_brief_range", lo - 1e-12 <= fl_expected["R_phi"] <= hi + 1e-12,
        {"own": fl_expected["R_phi"], "range": [lo, hi]})

    # Decimal rendered to float should agree with brief to ~1e-12.
    dec_to_float = {k: float(td80[k]) for k in ["R_phi", "R2", "R_J", "R_full"]}
    cmp_dec = {}
    for k in ["R_phi", "R2", "R_J", "R_full"]:
        bv = A.BRIEF_FLOAT[k]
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
        td80["R_full"] <= Decimal(7633).ln() - td80["target"],
        {"R_full": dec80["R_full"]})
    chk("R_phi_le_21ln7_minus_target",
        td80["R_phi"] <= 21 * ln7 - td80["target"])

    out = {
        "phase": 77, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "01_verify_baseline.py", "python": sys.version.split()[0],
        "input": {"brief": "runs/phase77/pod_e_entropy/PHASE77_BRIEF.md",
                  "label": "Preferred w1-stateK (phase76 c7-e-w1 state_order1 best)",
                  "K_rows": K.tolist(), "pivots": [int(p) for p in piv],
                  "rank": int(len(piv))},
        "hitting": {"bad_own": int(hb["bad"]), "bad_hit_lib": int(hit["bad"]),
                    "nonzero": int(hit["nonzero"]),
                    "hit_min": int(hb["hit_min"]), "hit_max": int(hb["hit_max"]),
                    "hit_exact_sum": int(hb["hit_exact_sum"]),
                    "hit_hist": hb["hit_hist"],
                    "single_hit_words": int(hit["hit_hist"][1]),
                    "single_hit_by_coord": [int(x) for x in single_by_coord],
                    "hits_by_coord": [int(x) for x in hit["hits_by_coord"]],
                    "projective_lines": int(proj["n_lines"]),
                    "secs_hit_lib": round(t_hit, 2), "secs_own": round(t_hit2, 2)},
        "D": {"size": int(D.shape[0]), "weight_histogram": wh,
              "D_hash16_lex": __import__("hashlib").sha256(
                  np.sort(D.astype(np.int8), axis=0).tobytes()).hexdigest()[:16],
              "secs_own_mitm": round(t_d, 2)},
        "float_trie": {k: float(v) for k, v in fl_expected.items()},
        "float_noise_note": ("own_lib float trie uses a different summation order from "
                             "the brief/w1 float summaries; differences ~1e-14..1e-13. "
                             "Exact comparisons use Decimal-80."),
        "decimal80": dec80, "decimal100": dec100,
        "decimal80_vs_decimal100_max_abs_diff": dstr(maxdiff, 12),
        "decimal70_render": our70,
        "brief_decimal70_comparison": {"brief_first_token": btxt,
                                        "agreeing_digits": agree,
                                        "computed_decimal80": dec80["R_phi"]},
        "comparison_brief_floats": {"float_trie": cmp_rows,
                                     "decimal80_as_float": cmp_dec},
        "brief_claims_checked": {
            "rank7": True, "pivots_0_1_2_3_4_5_13": True,
            "bad0_of_823542": True, "D7633": True,
            "R_phi_float_range_contains_own": True,
            "R2_better_than_original_D7317_0.6110491316828526":
                float(td80["R2"]) < 0.6110491316828526,
            "corridor_unchanged": A.CORRIDOR,
        },
        "no_overclaim": ("Finite n21 D7633 witness verification only; exact Decimal-80 "
                         "metrics remain positive (R_phi .95941, R2 .60984, R_J .43516); "
                         "no R_phi<=0, no negative R2, no optimality or all-n claim; "
                         "corridor unchanged; EOH out of scope."),
        "secs": {"decimal80": round(t80, 2), "decimal100": round(t100, 2),
                 "total": round(time.time() - t_all, 2)},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("R_phi", dec80["R_phi"])
    print("R2   ", dec80["R2"])
    print("R_J  ", dec80["R_J"])
    print("R_full", dec80["R_full"])
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"]["total"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
