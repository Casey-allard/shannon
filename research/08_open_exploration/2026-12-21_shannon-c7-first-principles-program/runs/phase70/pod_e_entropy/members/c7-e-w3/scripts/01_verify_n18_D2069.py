#!/usr/bin/env python3
"""Phase 70 c7-e-w3: independent exact verification of the n18 D2069 baseline.

Uses only own_lib.py (this member's from-scratch Phase-67 library; no imports
from w1/w2/w5 evaluators).  Verifies, from the brief rows:
  * canonical RREF, rank 6, pivots [0,1,2,3,5,9]
  * hitting: brute over all 7^6-1 = 117648 nonzero codewords, bad 0;
    independent projective-line reformulation
  * D = K^perp cap {0,+-1}^18: MITM (3 splits), syndrome DP histogram,
    D = 2069, kernel, negation closure, no duplicates, weights
  * float trie and Decimal-80 trie metrics; compare with brief values
  * proven bounds/margins; comparison with the old n18 D1689 baseline,
    including the exact Z/H-L equality (weight enumerators differ).
"""
import json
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


def dstr(x, digits=60):
    return format(x, "." + str(digits) + "g")


def metrics_dict(td, digits=80):
    return {k: dstr(td[k], digits) for k in
            ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]}


def float_metrics(tf):
    return {k: float(tf[k]) for k in
            ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full",
             "D_size", "n"]}


def reduce_poly_mod_min_u(poly):
    """Reduce sum poly[k] u^k modulo u^3 - 2u^2 - u + 1 (minimal poly of
    u = 1/(2 cos(pi/7))).  Returns (r0, r1, r2, remainder_is_zero)."""
    c = [int(x) for x in poly]
    for k in range(len(c) - 1, 2, -1):
        v = c[k]
        if v:
            c[k] -= v          # u^k
            c[k - 1] += 2 * v  # 2 u^(k-1)
            c[k - 2] += v      # u^(k-2)
            c[k - 3] -= v      # -u^(k-3)
    return c[0], c[1], c[2], all(x == 0 for x in c[:3])


def main():
    t_all = time.time()
    out = {"phase": 70, "member": "c7-e-w3", "script": "01_verify_n18_D2069.py",
           "python": sys.version.split()[0]}
    K = F.K18_D2069
    rec = F.RECORDED_N18_D2069
    getcontext().prec = 80

    # ---- input identity: brief rows equal Phase-69 w2 best_known.json K -----
    bk_path = os.path.normpath(os.path.join(
        HERE, "..", "..", "..", "..", "..",
        "phase69", "pod_e_entropy", "members", "c7-e-w2", "outputs", "best_known.json"))
    with open(bk_path) as fh:
        bk = json.load(fh)
    match_best_known = bool(np.array_equal(np.asarray(bk["K"], dtype=np.int64), K))
    chk("n18_rows_equal_phase69_w2_best_known_K", match_best_known)
    out["best_known_path"] = os.path.relpath(bk_path, os.path.dirname(OUT))
    out["n18_rows_equal_phase69_w2_best_known_K"] = match_best_known
    out["K"] = K.tolist()

    # ---- RREF / rank / pivots ----------------------------------------------
    R, piv = L.rref_gf7(K)
    is_rref = bool(np.array_equal(R, K))
    chk("n18_is_canonical_rref", is_rref)
    chk("n18_rank_6", len(piv) == rec["rank"], int(len(piv)))
    chk("n18_pivots_rec", [int(p) for p in piv] == rec["pivots"], [int(p) for p in piv])
    unit_ok = all(int(K[i, p]) == 1 and int(np.count_nonzero(K[:, p])) == 1
                  for i, p in enumerate(piv))
    chk("n18_rref_unit_pivots", unit_ok)
    # independent rank via nullspace dimension (18-6=12) and random row combos
    B, Rk, piv2, free = L.nullspace_gf7(K, 18)
    chk("n18_nullspace_dim_12", B.shape[0] == 12, int(B.shape[0]))
    chk("n18_K_times_nullspace_zero", not np.any((K @ B.T) % 7))
    out["rank"] = int(len(piv))
    out["pivots"] = [int(p) for p in piv]
    out["is_rref"] = is_rref
    out["nullspace_dim"] = int(B.shape[0])

    # ---- hitting: brute all nonzero codewords + projective lines ------------
    t0 = time.time()
    hit = L.hitting_brute(K)
    t_hit = time.time() - t0
    chk("n18_hit_nonzero_count_117648", hit["n_nonzero_codewords"] == 117648,
        hit["n_nonzero_codewords"])
    chk("n18_hit_bad_0", hit["bad"] == 0, hit["bad"])
    chk("n18_hit_min_ge_1", hit["hit_min"] >= 1, hit["hit_min"])
    t0 = time.time()
    proj = L.hitting_projective(K)
    t_proj = time.time() - t0
    chk("n18_projective_equiv", proj["equivalence_hitting_iff_all_lines_cover_3_classes"])
    chk("n18_projective_matches_brute", proj["formula_matches_brute_per_line"]
        and proj["bad_multiples_formula_sum"] == 0)
    chk("n18_projective_line_count_19608", proj["n_lines"] == 19608, proj["n_lines"])
    out["hitting"] = {
        "nonzero_codewords": hit["n_nonzero_codewords"],
        "bad": hit["bad"],
        "hit_min": hit["hit_min"], "hit_max": hit["hit_max"],
        "hit_mean": hit["hit_mean"],
        "hit_hist": {str(k): v for k, v in hit["hit_hist"].items()},
        "projective": proj,
        "secs_brute": t_hit, "secs_projective": t_proj,
    }

    # ---- D: MITM with three splits, DP histogram ----------------------------
    t0 = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    t_mitm = time.time() - t0
    chk("n18_D_size_2069", D.shape[0] == rec["D"], int(D.shape[0]))
    chk("n18_D_kernel", not np.any((D.astype(np.int64) @ K.T) % 7))
    chk("n18_D_weights_match", np.array_equal(np.count_nonzero(D, axis=1), wt))
    Dset = set(map(tuple, D.tolist()))
    chk("n18_D_has_zero", tuple([0] * 18) in Dset)
    chk("n18_D_negation_closed", all(tuple(-x for x in d) in Dset for d in Dset))
    chk("n18_D_no_duplicates", len(Dset) == D.shape[0], len(Dset))
    split_ok = {}
    for sp in [(8, 10), (10, 8), (7, 11), (11, 7)]:
        Ds = L.mitm_D(K, split=sp)
        split_ok[str(sp)] = bool(L.set_equal_rows(D, Ds))
        chk(f"n18_MITM_split_{sp[0]}_{sp[1]}_equal", split_ok[str(sp)])
    hist_mitm = L.weight_hist(wt, 18)
    t0 = time.time()
    hist_dp = L.dp_D_hist(K)
    t_dp = time.time() - t0
    hist_dp_d = {int(i): int(c) for i, c in enumerate(hist_dp) if c}
    chk("n18_DP_hist_equals_MITM_hist", hist_dp_d == hist_mitm)
    chk("n18_DP_total_2069", int(hist_dp.sum()) == rec["D"], int(hist_dp.sum()))
    out["D"] = {
        "size": int(D.shape[0]),
        "weight_hist": {str(k): v for k, v in hist_mitm.items()},
        "mitm_splits_equal": split_ok,
        "dp_hist_equal_mitm": hist_dp_d == hist_mitm,
        "secs_mitm": t_mitm, "secs_dp": t_dp,
    }

    # ---- float trie and Decimal-80 trie -------------------------------------
    t0 = time.time()
    tf = L.trie_float(D)
    t_tf = time.time() - t0
    t0 = time.time()
    td = L.trie_decimal(D, prec=80)
    t_td = time.time() - t0
    fm = float_metrics(tf)
    dm = metrics_dict(td)
    out["float"] = fm
    out["decimal80"] = dm
    out["secs_trie_float"] = t_tf
    out["secs_trie_decimal80"] = t_td

    # float vs Decimal-80 agreement
    fdec = {}
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
        fd = abs(Decimal(repr(float(tf[k]))) - td[k])
        fdec[k] = dstr(fd)
        chk(f"n18_float_vs_decimal80_{k}", fd < Decimal("1e-11"), dstr(fd))
    out["float_minus_decimal80"] = fdec

    # recorded brief values (floats)
    recdiff = {}
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
        d = abs(float(tf[k]) - rec[k])
        recdiff[k] = d
        chk(f"n18_recorded_match_{k}", d < 2e-11, {"computed": float(tf[k]),
                                                    "recorded": rec[k], "absdiff": d})
    out["recorded_float_diffs"] = recdiff
    # Rphi Decimal vs brief "Decimal70" string.  The brief string agrees with
    # our Decimal-80 value through the first 66 decimals; its final ~3 digits
    # differ by 8.97e-68 (the brief's 70-digit rounding).  We record this
    # honestly rather than demanding 69-digit agreement, and separately verify
    # our own value is converged by recomputing at prec=100.
    brief_dec = Decimal(rec["R_phi_decimal70"])
    dd = abs(td["R_phi"] - brief_dec)
    chk("n18_Rphi_decimal_matches_brief70_to_66_decimals", dd < Decimal("1e-66"),
        {"absdiff": dstr(dd), "computed": dm["R_phi"]})
    out["Rphi_decimal_minus_brief_decimal70"] = dstr(dd)
    out["brief_decimal70_last_digit_note"] = (
        "Brief Decimal70 agrees through ...446448609530; final digits differ by ~8.97e-68 "
        "(70-digit rounding of the brief); our Decimal-80 value is converged at prec=100.")
    t0 = time.time()
    td100 = L.trie_decimal(D, prec=100)
    t_td100 = time.time() - t0
    d100 = abs(td100["R_phi"] - td["R_phi"])
    chk("n18_Rphi_converged_80_vs_100", d100 < Decimal("1e-77"), dstr(d100))
    out["precision_convergence"] = {
        "Rphi80": dstr(td["R_phi"], 100), "Rphi100": dstr(td100["R_phi"], 100),
        "absdiff": dstr(d100), "secs_prec100": t_td100}
    # brief's Rphi .8201487036600299 vs our Decimal
    out["Rphi_decimal_float_diff_to_brief_float"] = float(abs(float(td["R_phi"]) - rec["R_phi"]))

    # ---- proven bounds at the record ---------------------------------------
    Dn = Decimal(18) * Decimal(7).ln()
    bounds = {
        "R_phi_ge_R2": td["R_phi"] >= td["R2"],
        "R2_ge_RJ": td["R2"] >= td["R_J"],
        "R_phi_le_HminusL": td["R_phi"] <= td["HminusL"],
        "R2_le_HminusL": td["R2"] <= td["HminusL"],
        "R_phi_le_n_ln7_minus_target": td["R_phi"] <= Dn - td["target"],
        "R_phi_ge_minus_target": td["R_phi"] >= -td["target"],
        "R2_ge_minus_target": td["R2"] >= -td["target"],
        "RJ_ge_minus_target": td["R_J"] >= -td["target"],
        "Rfull_ge_minus_target": td["R_full"] >= -td["target"],
        "Rfull_le_lnD_minus_target": td["R_full"] <= Decimal(rec["D"]).ln() - td["target"],
        "R_phi_positive": td["R_phi"] > 0,
        "R2_positive": td["R2"] > 0,
        "HminusL_le_lnD": td["HminusL"] <= Decimal(rec["D"]).ln(),
        "HminusL_eq_lnZ": abs(td["HminusL"] - td["Z"].ln()) < Decimal("1e-77"),
    }
    for k, v in bounds.items():
        chk("n18_bound_" + k, v)
    out["bounds"] = {k: bool(v) for k, v in bounds.items()}
    out["margins_decimal80"] = {
        "R_phi_minus_R2": dstr(td["R_phi"] - td["R2"]),
        "R2_minus_RJ": dstr(td["R2"] - td["R_J"]),
        "R_phi_minus_Rfull": dstr(td["R_phi"] - td["R_full"]),
        "RJ_minus_Rfull": dstr(td["R_J"] - td["R_full"]),
        "HminusL_minus_Rphi": dstr(td["HminusL"] - td["R_phi"]),
        "lnD_minus_HminusL": dstr(Decimal(rec["D"]).ln() - td["HminusL"]),
        "R_phi_plus_target": dstr(td["R_phi"] + td["target"]),
        "R_phi_minus_n9_reference": dstr(td["R_phi"] - Decimal("0.429682791149")),
    }

    # ---- old pinned n18 D1689: comparison and exact Z equality --------------
    Kold = F.K18_D1689
    Dold, wtold = L.mitm_D(Kold, return_weights=True)
    chk("old_n18_D_size_1689", Dold.shape[0] == 1689, int(Dold.shape[0]))
    tdold = L.trie_decimal(Dold, prec=80)
    tfold = L.trie_float(Dold)
    hold = L.hitting_brute(Kold)
    chk("old_n18_hitting_bad0", hold["bad"] == 0, hold["bad"])
    hist_old = L.weight_hist(wtold, 18)
    out["old_n18_D1689"] = {
        "D": int(Dold.shape[0]),
        "hitting_bad": hold["bad"],
        "hitting_nonzero": hold["n_nonzero_codewords"],
        "weight_hist": {str(k): v for k, v in hist_old.items()},
        "float": float_metrics(tfold),
        "decimal80": metrics_dict(tdold),
    }
    delta_phi = tdold["R_phi"] - td["R_phi"]
    out["improvement_vs_old_n18_D1689"] = {
        "delta_R_phi_decimal80": dstr(delta_phi, 50),
        "delta_R_phi_float": float(delta_phi),
        "relative_pct": float(100 * delta_phi / tdold["R_phi"]),
        "old_R_phi_decimal80": metrics_dict(tdold)["R_phi"],
        "new_R_phi_decimal80": dm["R_phi"],
        "delta_R2": dstr(td["R2"] - tdold["R2"], 40),
        "delta_RJ": dstr(td["R_J"] - tdold["R_J"], 40),
        "delta_Rfull": dstr(td["R_full"] - tdold["R_full"], 40),
        "delta_Ea": dstr(td["Ea"] - tdold["Ea"], 40),
        "delta_target": dstr(td["target"] - tdold["target"], 40),
        "delta_HminusL": dstr(td["HminusL"] - tdold["HminusL"], 40),
    }
    chk("new_n18_improves_R_phi_vs_old", delta_phi > 0)
    chk("new_n18_beats_n9_reference", td["R_phi"] > Decimal("0.429682791149"))

    # Z equality: weights differ, yet polynomials agree modulo minimal poly of u
    poly = [0] * 19
    for w in range(19):
        poly[w] = hist_mitm.get(w, 0) - hist_old.get(w, 0)
    r0, r1, r2, rem_zero = reduce_poly_mod_min_u(poly)
    z_equal = abs(td["Z"] - tdold["Z"])
    out["Z_identity_old_new"] = {
        "weight_histograms_differ": hist_mitm != hist_old,
        "Z_decimal_diff": dstr(z_equal),
        "HminusL_decimal_diff": dstr(abs(td["HminusL"] - tdold["HminusL"])),
        "weight_hist_difference_poly_coeffs_w0_to_w18": poly,
        "reduced_mod_u3_minus_2u2_minus_u_plus_1": [r0, r1, r2],
        "remainder_is_zero": rem_zero,
        "minimal_poly_relation": "u = 1/(2 cos(pi/7)); u^3 - 2u^2 - u + 1 = 0",
        "note": ("Z (hence HminusL = ln Z) is a polynomial in u=1/(2 cos(pi/7)) with "
                 "integer coefficients determined by the weight enumerator; the two "
                 "weight enumerators differ but their difference reduces to 0 modulo "
                 "the minimal polynomial of u, so Z is exactly equal."),
    }
    chk("Z_decimal_equal_old_new", z_equal < Decimal("1e-75"), dstr(z_equal))
    chk("HminusL_equal_old_new", abs(td["HminusL"] - tdold["HminusL"]) < Decimal("1e-75"))
    chk("weight_hist_new_differs_from_old", hist_mitm != hist_old)

    out["all_checks_ok"] = all(c["ok"] for c in checks)
    out["n_checks"] = len(checks)
    out["checks"] = checks
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "01_verify_n18_D2069.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("n18 D2069 rank", out["rank"], "pivots", out["pivots"],
          "hit_bad", out["hitting"]["bad"], "/", out["hitting"]["nonzero_codewords"],
          "D", out["D"]["size"])
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
        print(f"  {k:8s} float={out['float'][k]!r:24s} decimal80={out['decimal80'][k]}")
    print("checks", out["n_checks"], "all_ok", out["all_checks_ok"],
          "secs", round(out["secs_total"], 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
