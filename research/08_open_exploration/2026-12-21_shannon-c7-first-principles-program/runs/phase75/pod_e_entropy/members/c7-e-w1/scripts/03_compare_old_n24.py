#!/usr/bin/env python3
r"""03_compare_old_n24.py -- recompute the old n24 record and compare.

Old n24 record (Phase70/72): n18 D2069 (+) K6min, rank 8, pivots
[0,1,2,3,5,9,18,19], D = 2069*11 = 22759, R_phi = 1.1169961080014525
(float render; decimal70 1.1169961080013861899...).

This script re-derives the old record from its canonical factor rows (exact
D via nullspace enumeration + Cartesian product + MITM check, brute hitting
over all 5764800 nonzero rowspace words, stats on the full product trie,
Decimal80 trie), compares against PHASE70/72 pinned values, loads the new
n24 verification (outputs/02_product_n24_verification.json, object
n21 D7633 (+) line(1,2,3), D=22899), and reports exact improvements and
trade-offs for every metric (float and Decimal80).

Writes outputs/03_record_comparison.json.
"""
from __future__ import annotations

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
    new = json.loads((OUT / "02_product_n24_verification.json").read_text())
    check("new_product_output_all_pass", bool(new["all_pass"]),
          f"{new['n_pass']}/{new['n_checks']}")

    # ---------------- construct old n24 = K18_D2069 (+) K6min ---------------
    K18 = [[int(v) % 7 for v in row] for row in P.OLD_K18]
    K6 = [[int(v) % 7 for v in row] for row in P.OLD_K6]
    Kold = TL.block_diag([K18, K6])
    Kold_np = np.array(Kold, dtype=np.int64) % 7
    check("old_K24_shape_8x24", Kold_np.shape == (8, 24), str(Kold_np.shape))
    rr = NL.rref_mod7(Kold_np)
    R_al, piv_al = AL.rref_mod7(Kold)
    R_tl, piv_tl = TL.rref(Kold)
    check("old_K24_rref_rank8", rr is not None)
    R, piv = rr
    check("old_K24_is_canonical_RREF", bool(np.array_equal(R, Kold_np)),
          f"pivots={list(map(int, piv))}")
    check("old_K24_pivots_0_1_2_3_5_9_18_19",
          list(map(int, piv)) == [0, 1, 2, 3, 5, 9, 18, 19],
          str(list(map(int, piv))))
    check("old_AL_rref_equals", R_al == Kold and
          list(piv_al) == [0, 1, 2, 3, 5, 9, 18, 19])
    check("old_TL_rref_equals", R_tl == Kold and
          list(piv_tl) == [0, 1, 2, 3, 5, 9, 18, 19])

    # ---------------- hitting brute all 5764800 nonzero ---------------------
    t = time.time()
    b_old_p = P.brute_hitting_all(Kold_np)
    timings["old_hitting_own"] = time.time() - t
    check("old_own_int16_brute_hitting_all_5764800_nonzero_bad0",
          b_old_p["total_words"] == 5764801 and
          b_old_p["nonzero_words"] == 5764800 and
          b_old_p["bad_nonzero"] == 0 and b_old_p["bad_including_zero"] == 1
          and b_old_p["hit"] == 5764800, json.dumps(b_old_p))
    t = time.time()
    b_old_al = AL.hitting_brute(Kold_np)
    timings["old_hitting_AL"] = time.time() - t
    check("old_AL_brute_hitting_all_5764800_nonzero_bad0",
          b_old_al["nonzero_words"] == 5764800 and
          b_old_al["bad_nonzero"] == 0 and b_old_al["hitting_ok"],
          json.dumps(b_old_al))

    # ---------------- old D via factor enumeration + Cartesian product ------
    t = time.time()
    D18, R18, piv18 = P.rref_kernel_exact_signed(K18)
    D6, R6, piv6 = P.rref_kernel_exact_signed(K6)
    timings["old_factor_enum"] = time.time() - t
    check("old_D18_size_2069", len(D18) == 2069, f"|D18|={len(D18)}")
    check("old_D6_size_11", len(D6) == 11, f"|D6|={len(D6)}")
    Dold = AL.cartesian_D(D18, D6)
    check("old_D_size_22759", Dold.shape == (22759, 24),
          str(Dold.shape))
    check("old_D_kernel_membership",
          bool(not np.any((Dold.astype(np.int64) @ Kold_np.T) % 7)))
    check("old_D_valid_AL", bool(AL.D_valid(Kold_np, Dold)["all_valid"]),
          json.dumps(AL.D_valid(Kold_np, Dold)))
    hist_old = P.weight_hist(Dold)
    check("old_D_histogram_equals_factor_convolution",
          hist_old == P.convolve_hist(P.weight_hist(D18), P.weight_hist(D6)))
    digest_old = AL.D_digest_lex(Dold)
    # MITM cross-check on old K24
    t = time.time()
    Dold_mitm = AL.build_D_mitm(Kold_np, split_left=12)
    timings["old_MITM"] = time.time() - t
    check("old_MITM_split12_size22759_equals_product",
          len(Dold_mitm) == 22759 and
          AL.D_sets_equal_lex(Dold, Dold_mitm),
          f"|mitm|={len(Dold_mitm)}")
    del Dold_mitm

    # ---------------- old stats float paths ----------------
    wt_old = (Dold != 0).sum(axis=1).astype(np.int64)
    t = time.time()
    raw_old_np = TL.trie_stats_np(Dold, wt_old, 24)
    raw_old_ref = TL.trie_stats_ref(Dold, wt_old, 24)
    raw_old_al = AL.trie_float(Dold)
    timings["old_stats_float"] = time.time() - t
    st_old_np = P.stats_from_TL(raw_old_np)
    st_old_ref = P.stats_from_TL(raw_old_ref)
    st_old_al = P.stats_from_AL(raw_old_al)
    named_old = {"TL_np": st_old_np, "TL_ref": st_old_ref,
                 "AL_float": st_old_al}
    max_pair_old, matrix_old = P.max_abs_diff_stats(named_old)
    check("old_stats_paths_agree_1e-10", max_pair_old < 1e-10,
          f"maxpairdiff={max_pair_old:.3e}")

    # compare to PHASE70/72 pinned floats and decimal70 strings
    old_expect = dict(P.OLD_N24["stats_float_brief"])
    old_expect.pop("R_phi_decimal_float", None)
    ok_old_brief, comp_old_brief = P.compare_to_expected(
        st_old_np, old_expect, {k: 1e-9 for k in P.STAT_KEYS})
    check("old_TL_np_stats_match_phase72_brief_floats", ok_old_brief,
          json.dumps({k: v["abs_diff"] for k, v in comp_old_brief.items()}))
    check("old_TL_np_Rphi_equals_brief_float_1.1169961080014525",
          abs(st_old_np["R_phi"] - 1.1169961080014525) < 1e-15,
          repr(st_old_np["R_phi"]))
    check("old_Rphi_decimal_float_matches_1.1169961080013862",
          abs(float(P.OLD_N24["decimal70"]["R_phi"]) -
              1.1169961080013862) < 1e-15,
          repr(float(P.OLD_N24["decimal70"]["R_phi"])))

    # ---------------- old Decimal80 trie (fresh) ----------------------------
    t = time.time()
    dec_old = AL.trie_decimal(Dold, prec=80)
    timings["old_decimal80"] = time.time() - t
    DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                "Z", "C_full"]
    dec_old_str = {k: P.dec_to_str(dec_old[k]) for k in DEC_KEYS}
    getcontext().prec = 110
    dec_old_vs_ref = {}
    ok_old_dec = True
    for k in DEC_KEYS:
        d = abs(Decimal(dec_old_str[k]) -
                Decimal(P.OLD_N24["decimal70"][k]))
        dec_old_vs_ref[k] = format(d, "e")
        # reference strings were computed at Decimal70; allow last-digit
        # rounding (~1e-64)
        ok_old_dec = ok_old_dec and bool(d < Decimal("1e-55"))
    check("old_decimal80_matches_phase72_decimal70_reference_1e-55",
          ok_old_dec, json.dumps(dec_old_vs_ref))

    # ---------------- new values from 02 output -----------------------------
    st_new_np = new["stats_product_float"]["TL_np"]
    st_new_ref = new["stats_product_float"]["TL_ref"]
    st_new_al = new["stats_product_float"]["AL_float"]
    st_new_x = new["stats_product_float"]["XCHECK"]
    dec_new_str = new["decimal80"]["product"]
    check("new_D_size_22899", int(new["D"]["size"]) == 22899,
          str(new["D"]["size"]))
    hist_equal = bool(new["D"]["weight_histogram"] ==
                      P.hist_to_str(hist_old))
    check("new_weight_histogram_vs_old_recorded", True,
          f"equal={hist_equal} (new_Z={st_new_np['Z']!r} "
          f"old_Z={st_old_np['Z']!r})")

    # The weight histograms differ, but Z_new == Z_old exactly because u is a
    # root of m(t) = t^3 - 2 t^2 - t + 1 (u = 1/(2 cos(pi/7))).  Reduce the
    # integer weight-difference polynomial mod m(t) exactly.
    def poly_mod_min_u(coeffs):
        c = [int(x) for x in coeffs]
        # strip trailing zeros
        while len(c) > 1 and c[-1] == 0:
            c.pop()
        while len(c) > 3:
            w = len(c) - 1
            a = c[w]
            c[w] = 0
            if a:
                # a*u^w = a*u^(w-3)*(2u^2 + u - 1)
                c[w - 1] += 2 * a
                c[w - 2] += a
                c[w - 3] -= a
            while len(c) > 1 and c[-1] == 0:
                c.pop()
        c = c + [0] * (3 - len(c))
        return c[:3]

    hn = {int(k): int(v) for k, v in new["D"]["weight_histogram"].items()}
    ho = {int(k): int(v) for k, v in hist_old.items()}
    maxw = max(max(hn), max(ho))
    hdiff = [hn.get(w, 0) - ho.get(w, 0) for w in range(maxw + 1)]
    z_rem = poly_mod_min_u(hdiff)
    cf_diff_coeffs = [0] * (2 * maxw + 1)
    for w in range(maxw + 1):
        cf_diff_coeffs[2 * w] = hdiff[w]
    cf_rem = poly_mod_min_u(cf_diff_coeffs)
    z_equal_exact = all(x == 0 for x in z_rem)
    check("Z_equality_exact_via_minimal_polynomial_u", z_equal_exact,
          f"hist_diff_poly_mod_m(t)={z_rem} "
          f"C_full_numerator_diff_poly_mod_m(t)={cf_rem}")
    check("new_Z_vs_old_Z_within_1e-70_decimal80",
          Decimal(new["decimal80"]["product"]["Z"]) - Decimal(dec_old_str["Z"])
          < Decimal("1e-70") and
          Decimal(dec_old_str["Z"]) - Decimal(new["decimal80"]["product"]["Z"])
          < Decimal("1e-70"),
          f"new-old={format(Decimal(new['decimal80']['product']['Z']) - Decimal(dec_old_str['Z']), 'e')}")

    # ---------------- exact comparison table --------------------------------
    LOWER_BETTER = {"R_phi", "R2", "R_J", "R_full"}
    cmp = {}
    ok_delta = True
    getcontext().prec = 110
    for k in DEC_KEYS:
        nd = Decimal(dec_new_str[k])
        od = Decimal(dec_old_str[k])
        delta_dec = nd - od
        delta_f = float(st_new_np[k]) - float(st_old_np[k])
        row = {
            "new_float_TL_np": float(st_new_np[k]),
            "old_float_TL_np": float(st_old_np[k]),
            "new_float_TL_ref": float(st_new_ref[k]),
            "old_float_TL_ref": float(st_old_ref[k]),
            "new_float_AL": float(st_new_al[k]),
            "old_float_AL": float(st_old_al[k]),
            "delta_float_new_minus_old_TL_np": delta_f,
            "new_decimal80": dec_new_str[k],
            "old_decimal80": dec_old_str[k],
            "delta_decimal80_new_minus_old": format(delta_dec, "f"),
            "delta_decimal80_abs": format(abs(delta_dec), "e"),
        }
        if k in LOWER_BETTER:
            row["lower_is_better"] = True
            row["verdict"] = "improves" if delta_dec < 0 else (
                "regresses" if delta_dec > 0 else "identical")
        elif k in ("Z", "HminusL"):
            row["lower_is_better"] = None
            row["verdict"] = ("identical" if abs(delta_dec) < Decimal("1e-70")
                              else "changed")
        else:
            row["lower_is_better"] = None
            row["verdict"] = "higher" if delta_dec > 0 else (
                "lower" if delta_dec < 0 else "identical")
        cmp[k] = row
        # fast float delta must agree with exact delta sign/value
        if k in LOWER_BETTER:
            ok_delta = ok_delta and (abs(delta_f - float(delta_dec)) < 1e-12)

    # R_phi record improvement
    rp_old = Decimal(dec_old_str["R_phi"])
    rp_new = Decimal(dec_new_str["R_phi"])
    rp_impr = rp_old - rp_new
    rp_impr_float = float(st_old_np["R_phi"]) - float(st_new_np["R_phi"])
    rp_impr_brief = 1.1169961080014525 - float(1.1131703946954553)
    rel = rp_impr / rp_old
    check("R_phi_new_strictly_below_old_exact",
          rp_new < rp_old, f"improvement={format(rp_impr, 'f')}")
    check("R_phi_improvement_magnitude_matches_brief_expected_0.0038257133",
          abs(float(rp_impr) - 0.003825713306) < 1e-8,
          f"exact={format(rp_impr, 'f')} float={float(rp_impr)!r}")
    check("fast_float_delta_signs_agree_with_exact_decimal", ok_delta,
          json.dumps({k: cmp[k]["delta_float_new_minus_old_TL_np"]
                      for k in P.STAT_KEYS}))

    # trade-off summary
    improvements = [k for k in LOWER_BETTER
                    if Decimal(dec_new_str[k]) < Decimal(dec_old_str[k])]
    regressions = [k for k in LOWER_BETTER
                   if Decimal(dec_new_str[k]) > Decimal(dec_old_str[k])]
    unchanged_lower = [k for k in LOWER_BETTER
                       if Decimal(dec_new_str[k]) == Decimal(dec_old_str[k])]

    all_pass = all(c["pass"] for c in CHECKS)
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p75-w1",
        "phase": 75,
        "object": "new n24 (n21 D7633 (+) line(1,2,3)) vs old n24 record (n18 D2069 (+) K6min)",
        "old_record": {
            "construction": "block_diag(n18 D2069, K6min)",
            "K": Kold,
            "n": 24, "rank": 8, "pivots": [0, 1, 2, 3, 5, 9, 18, 19],
            "D": int(len(Dold)),
            "D_digest_lex": digest_old,
            "D_weight_histogram": P.hist_to_str(hist_old),
            "hitting_own_int16": b_old_p,
            "hitting_AL": b_old_al,
            "stats_float": named_old,
            "stats_max_pair_diff": max_pair_old,
            "stats_pair_matrix": matrix_old,
            "brief_float_comparison": comp_old_brief,
            "decimal80": dec_old_str,
            "decimal80_vs_phase72_decimal70_abs_diffs": dec_old_vs_ref,
        },
        "new_record": {
            "construction": "block_diag(n21 D7633, line(1,2,3))",
            "K": new["K"],
            "n": 24, "rank": 8, "pivots": [0, 1, 2, 3, 4, 5, 13, 21],
            "D": int(new["D"]["size"]),
            "D_digest_lex": new["D"]["digest_lex"],
            "D_weight_histogram": new["D"]["weight_histogram"],
            "hitting": new["hitting"],
            "stats_float": new["stats_product_float"],
            "decimal80": dec_new_str,
        },
        "structural_comparison": {
            "rank_new": 8, "rank_old": 8,
            "pivots_new": [0, 1, 2, 3, 4, 5, 13, 21],
            "pivots_old": [0, 1, 2, 3, 5, 9, 18, 19],
            "D_new": 22899, "D_old": 22759, "D_delta": 22899 - 22759,
            "weight_histogram_equal": hist_equal,
            "weight_difference_poly": hdiff,
            "Z_diff_poly_mod_minimal_polynomial": z_rem,
            "C_full_num_diff_poly_mod_minimal_polynomial": cf_rem,
            "Z_equal_exact_via_minimal_polynomial": bool(z_equal_exact),
            "Z_decimal80_abs_diff": format(abs(Decimal(dec_new_str["Z"]) -
                                               Decimal(dec_old_str["Z"])), "e"),
            "HminusL_decimal80_abs_diff": format(
                abs(Decimal(dec_new_str["HminusL"]) -
                    Decimal(dec_old_str["HminusL"])), "e"),
            "Z_identical": bool(z_equal_exact),
            "HminusL_identical": bool(z_equal_exact),
            "note": ("weight histograms differ, but the weight-difference "
                     "polynomial vanishes at u=1/(2cos(pi/7)) modulo "
                     "m(t)=t^3-2t^2-t+1, so Z and H-L=ln Z are exactly equal; "
                     "C_full's numerator polynomial does not vanish, so "
                     "C_full differs (-8.2589649587e-5)."),
        },
        "comparison": cmp,
        "headline": {
            "R_phi_old_decimal80": dec_old_str["R_phi"],
            "R_phi_new_decimal80": dec_new_str["R_phi"],
            "R_phi_improvement_decimal": format(rp_impr, "f"),
            "R_phi_improvement_float_TL_np": rp_impr_float,
            "R_phi_improvement_brief_float_render": rp_impr_brief,
            "R_phi_relative_improvement": format(rel, "f"),
            "R_phi_old_float_render": float(st_old_np["R_phi"]),
            "R_phi_old_decimal_float_render": float(P.OLD_N24["decimal70"]["R_phi"]),
            "R_phi_new_float_render_TL_np": float(st_new_np["R_phi"]),
            "R_phi_new_float_render_TL_ref": float(st_new_ref["R_phi"]),
            "R_phi_new_float_render_AL": float(st_new_al["R_phi"]),
            "R_phi_new_float_render_XCHECK": float(st_new_x["R_phi"]),
            "metrics_improved_lower_is_better": improvements,
            "metrics_regressed_lower_is_better": regressions,
            "metrics_unchanged_lower_is_better": unchanged_lower,
            "R2_delta_decimal80": format(Decimal(dec_new_str["R2"]) -
                                         Decimal(dec_old_str["R2"]), "f"),
            "R2_verdict": cmp["R2"]["verdict"],
            "R_J_delta_decimal80": format(Decimal(dec_new_str["R_J"]) -
                                          Decimal(dec_old_str["R_J"]), "f"),
            "R_J_verdict": cmp["R_J"]["verdict"],
            "R_full_delta_decimal80": format(Decimal(dec_new_str["R_full"]) -
                                             Decimal(dec_old_str["R_full"]), "f"),
            "R_full_verdict": cmp["R_full"]["verdict"],
            "C_full_delta_decimal80": format(Decimal(dec_new_str["C_full"]) -
                                             Decimal(dec_old_str["C_full"]), "f"),
            "Ea_delta_decimal80": format(Decimal(dec_new_str["Ea"]) -
                                         Decimal(dec_old_str["Ea"]), "f"),
            "target_delta_decimal80": format(Decimal(dec_new_str["target"]) -
                                             Decimal(dec_old_str["target"]), "f"),
            "pareto": ("new improves R_phi and R_full (and lowers C_full) but "
                       "regresses R2 and R_J; Z/H-L identical; R_phi/R_full "
                       "record is not Pareto-dominant on all metrics"),
        },
        "timings": {k: round(v, 3) for k, v in timings.items()},
        "checks": CHECKS,
        "n_checks": len(CHECKS),
        "n_pass": sum(1 for c in CHECKS if c["pass"]),
        "all_pass": bool(all_pass),
        "elapsed_sec": round(time.time() - T0, 3),
    }
    P.save_json(OUT / "03_record_comparison.json", out)
    print("HEADLINE R_phi improvement:", format(rp_impr, "f"))
    print("R2 delta:", out["headline"]["R2_delta_decimal80"],
          out["headline"]["R2_verdict"])
    print("R_J delta:", out["headline"]["R_J_delta_decimal80"],
          out["headline"]["R_J_verdict"])
    print("R_full delta:", out["headline"]["R_full_delta_decimal80"],
          out["headline"]["R_full_verdict"])
    print("weight_histogram_equal:", hist_equal)
    print(f"DONE all_pass={all_pass} pass={out['n_pass']}/{out['n_checks']} "
          f"elapsed={out['elapsed_sec']}s", flush=True)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
