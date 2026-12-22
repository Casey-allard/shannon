#!/usr/bin/env python3
"""Phase 68 c7-e-w3 — exact verification of the three input factors.

Factors (canonical RREF rows, identity coordinate order, from PHASE68_BRIEF):
  n15 D563 final record (Phase 67 w1 final)
  n6  K6_Rphimin  (rank 2, D 11)
  n9  C1          (rank 3, D 41)

For each factor we verify from scratch (own_lib, no imports of other members):
  * RREF / rank / pivots
  * hitting by brute force over all 7^rank - 1 nonzero codewords,
    plus the equivalent projective-line value-class check
  * D = ker K cap {0,+-1}^n by MITM; weight histogram by MITM and by
    exact syndrome DP; n15 additionally by a full 3^15 scan
  * float sequential-trie metrics and 80-digit Decimal sequential-trie
    metrics (authoritative)
  * comparison against the values recorded in PHASE68_BRIEF (float rounding
    tolerance only; Decimal values are authoritative).

Outputs: outputs/01_factors.json and outputs/01_factors.log
"""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import own_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

K15 = np.array([
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
], dtype=np.int64)
K6 = np.array([
    [1, 0, 3, 4, 6, 2],
    [0, 1, 0, 3, 2, 0],
], dtype=np.int64)
K9 = np.array([
    [1, 0, 4, 3, 5, 1, 0, 6, 0],
    [0, 1, 2, 0, 0, 4, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
], dtype=np.int64)

# Values as quoted in PHASE68_BRIEF (float displays; used only as a
# cross-check with a loose tolerance -- exact Decimal values come from here).
BRIEF = {
    "n15_D563": {
        "rank": 5, "pivots": [0, 1, 2, 5, 9], "bad": 0,
        "nonzero_codewords": 16806, "D_size": 563,
        "R_phi": 0.6874849560509868,
        "R_phi_decimal_prefix": "0.68748495605098631939",
        "R2": 0.42503544806341464,
        "R_J": 0.30796384157479,
        "R_full": -0.2749749750577495,
        "HminusL": 1.4701731768522612,
        "Ea": 5.228641366336081,
        "target": 3.0789513795739736,
        "C_full": 0.0605687373390242,
        "Z": 4.349988393135243,
    },
    "n6_K6_Rphimin": {
        "rank": 2, "D_size": 11,
        "R_phi": 0.29684740434135826,
        "R2": 0.17195478994956326,
        "R_J": 0.14589101945006488,
        "R_full": 0.04817111107854677,
        "HminusL": 0.5880692707409045,
        "Z": 1.8005087623960396,
    },
    "n9_C1": {
        "rank": 3, "D_size": 41,
        "R_phi_min": 0.42968279114913055,
        "R_phi_max": 0.429682791149131,
        "R2_min": 0.2614514876514813,
        "R2_max": 0.2614514876514815,
        "R_J_min": 0.20262957313767127,
        "R_J_max": 0.2026295731376715,
        "R_full": -0.047144442520557384,
        "HminusL": 0.8821039061113567,
        "Z": 2.4159773526158603,
    },
}

checks = []


def chk(name, cond, detail=None):
    checks.append({"name": name, "ok": bool(cond), "detail": detail})
    if not cond:
        raise AssertionError("%s failed: %r" % (name, detail))


def dstr(x, digits=60):
    return format(x, ".%dg" % digits)


def hist_from_weights(w, n):
    return {int(i): int(c) for i, c in enumerate(
        np.bincount(np.asarray(w, dtype=np.int64), minlength=n + 1)) if c}


def verify_factor(name, K, extra_full_scan=False):
    t0 = time.time()
    r = K.shape[0]
    n = K.shape[1]
    out = {"name": name, "rows": K.tolist(), "n": int(n), "rows_given": int(r)}
    # --- RREF / rank / pivots
    is_r, piv = L.is_rref(K)
    out["is_rref"] = bool(is_r)
    out["rank"] = int(len(piv))
    out["pivots"] = [int(x) for x in piv]
    chk(name + "_is_rref_given_rows", is_r, K.tolist())
    chk(name + "_rank_equals_rowcount", len(piv) == r, [len(piv), r])
    # --- hitting brute force over all nonzero codewords
    hb = L.hitting_brute(K)
    out["hitting_brute"] = hb
    chk(name + "_hitting_bad_zero", hb["bad"] == 0, hb["bad"])
    chk(name + "_nonzero_codewords_7^r-1",
        hb["n_nonzero_codewords"] == 7 ** r - 1, hb["n_nonzero_codewords"])
    hp = L.hitting_projective(K)
    out["hitting_projective"] = hp
    chk(name + "_projective_formula_matches_brute",
        hp["formula_matches_brute_per_line"], hp)
    chk(name + "_projective_hitting_iff_all_lines_cover_three_classes",
        hp["equivalence_hitting_iff_all_lines_cover_3_classes"], hp)
    # --- D by MITM
    t = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    out["D_size_mitm"] = int(D.shape[0])
    out["D_mitm_wall_s"] = time.time() - t
    chk(name + "_D_mitm_size", D.shape[0] == (11 if name.startswith("n6") else
                                             41 if name.startswith("n9") else 563),
        int(D.shape[0]))
    # --- exact DP weight histogram vs MITM histogram
    hist_dp = L.dp_D_hist(K)
    hist_mitm = np.bincount(np.asarray(wt, dtype=np.int64), minlength=n + 1)
    out["D_weight_histogram"] = hist_from_weights(wt, n)
    out["DP_hist_matches_MITM_hist"] = bool(np.array_equal(hist_dp, hist_mitm))
    out["DP_total"] = int(hist_dp.sum())
    chk(name + "_DP_histogram_matches_MITM", np.array_equal(hist_dp, hist_mitm),
        {"dp": hist_dp.tolist(), "mitm": hist_mitm.tolist()})
    # --- full 3^n scan for n15 only
    if extra_full_scan:
        t = time.time()
        Dfull = L.full_scan_D(K)
        wall = time.time() - t
        out["D_full_scan_3^n_size"] = int(Dfull.shape[0])
        out["D_full_scan_3^n_wall_s"] = wall
        same = L.set_equal_rows(Dfull, D)
        out["D_full_scan_equals_MITM"] = bool(same)
        # Dfull must also equal MITM row-by-row (both sorted by base-3 code)
        chk(name + "_full_3^n_scan_size", Dfull.shape[0] == D.shape[0],
            [Dfull.shape, D.shape])
        chk(name + "_full_3^n_scan_set_equals_MITM", same)
        chk(name + "_full_3^n_scan_rows_equal_MITM",
            bool(Dfull.shape == D.shape and np.array_equal(Dfull, D)))
    # --- float metrics (identity order)
    tf = L.trie_float(D)
    out["float"] = {k: tf[k] for k in
                    ("D_size", "n", "Z", "Ea", "target", "C_full",
                     "R2", "R_phi", "R_J", "R_full", "HminusL")}
    out["float_levels"] = {"EC": tf["EC"], "EL": tf["EL_levels"],
                           "Ephi": tf["Ephi_levels"], "EH": tf["EH_levels"],
                           "nodes": tf["nodes"]}
    # --- Decimal-80 metrics (identity order) — authoritative
    td = L.trie_decimal(D, prec=80)
    dec = {}
    for k in ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J",
              "R_full", "HminusL"):
        dec[k] = dstr(td[k], 60)
        dec[k + "_float_mirror"] = float(td[k])
    out["decimal80_60sig"] = dec
    # internal high-precision identities
    out["decimal_identities"] = {
        "R_phi_minus_R2_gap": dstr(td["R_phi"] - td["R2"], 40),
        "R_phi_gt_R2": bool(td["R_phi"] > td["R2"]),
        "R_phi_positive": bool(td["R_phi"] > 0),
        "R2_positive": bool(td["R2"] > 0),
        "HminusL_minus_lnZ": dstr(td["HminusL"] - td["Z"].ln(), 30),
        "R_J_ge_R2": bool(td["R_J"] >= td["R2"]),
        "C_full_in_(0,1)": bool(0 < td["C_full"] < 1),
    }
    chk(name + "_Rphi_positive", td["R_phi"] > 0)
    chk(name + "_R2_positive", td["R2"] > 0)
    chk(name + "_Rphi_gt_R2", td["R_phi"] > td["R2"])
    chk(name + "_HminusL_equals_lnZ", abs(td["HminusL"] - td["Z"].ln()) < L.Decimal(10) ** -60,
        dstr(td["HminusL"] - td["Z"].ln(), 20))
    # float vs Decimal agreement
    diffs = {}
    for k_brief, k_here in (("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"),
                            ("R_full", "R_full"), ("HminusL", "HminusL"),
                            ("Ea", "Ea"), ("target", "target"),
                            ("C_full", "C_full"), ("Z", "Z")):
        diffs[k_brief] = abs(tf[k_here] - float(td[k_here]))
    out["float_vs_decimal_abs_diff"] = diffs
    out["max_float_vs_decimal_abs_diff"] = max(diffs.values())
    chk(name + "_float_vs_decimal_le_1e-12", max(diffs.values()) <= 1e-12,
        max(diffs.values()))
    # --- comparison with brief float displays
    b = BRIEF[name]
    cmp = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
              "C_full", "Z"):
        if k in b:
            cmp[k] = {"brief_float": b[k],
                      "our_decimal_float_mirror": float(td[k]),
                      "abs_diff_brief_vs_our_float": abs(tf[k] - b[k]),
                      "abs_diff_brief_vs_our_decimal": abs(float(td[k]) - b[k])}
    out["brief_comparison"] = cmp
    out["max_abs_diff_brief_vs_float"] = max(
        v["abs_diff_brief_vs_our_float"] for v in cmp.values())
    chk(name + "_brief_float_within_1e-12", out["max_abs_diff_brief_vs_float"] <= 1e-12,
        {k: v["abs_diff_brief_vs_our_float"] for k, v in cmp.items()})
    # n9 brief gives a range; check containment / small tolerance
    if name == "n9_C1":
        for base in ("R_phi", "R2", "R_J"):
            lo, hi = b[base + "_min"], b[base + "_max"]
            v = float(td[base])
            out.setdefault("brief_range_checks", {})[base] = {
                "our_float": tf[base], "our_decimal_mirror": v,
                "brief_range": [lo, hi],
                "within_1e-12_of_range": bool(lo - 1e-12 <= v <= hi + 1e-12),
            }
            chk(name + "_" + base + "_brief_range_within_1e-12",
                lo - 1e-12 <= v <= hi + 1e-12, [v, lo, hi])
    if name == "n15_D563":
        pref = b["R_phi_decimal_prefix"]
        s = dec["R_phi"]
        chk(name + "_Rphi_decimal_prefix_matches_brief_exact",
            s.startswith(pref), {"ours": s, "brief_prefix": pref})
        chk(name + "_bad_0_of_16806", hb["bad"] == 0 and hb["n_nonzero_codewords"] == 16806,
            [hb["bad"], hb["n_nonzero_codewords"]])
        chk(name + "_pivots", [int(x) for x in piv] == b["pivots"], out["pivots"])
        chk(name + "_rank", len(piv) == 5, len(piv))
    out["wall_s"] = time.time() - t0
    return out, td


def main():
    t0 = time.time()
    results = {}
    tdmap = {}
    for name, K, full in (("n15_D563", K15, True), ("n6_K6_Rphimin", K6, False),
                          ("n9_C1", K9, False)):
        print("verifying", name, flush=True)
        out, td = verify_factor(name, K, extra_full_scan=full)
        results[name] = out
        tdmap[name] = td
        print("  rank", out["rank"], "pivots", out["pivots"],
              "bad", out["hitting_brute"]["bad"], "/", out["hitting_brute"]["n_nonzero_codewords"],
              "D", out["D_size_mitm"], flush=True)
        print("  Decimal R_phi", out["decimal80_60sig"]["R_phi"], flush=True)
        print("  Decimal R2   ", out["decimal80_60sig"]["R2"], flush=True)
        print("  Decimal R_J  ", out["decimal80_60sig"]["R_J"], flush=True)
        print("  Decimal Rfull", out["decimal80_60sig"]["R_full"], flush=True)
        print("  float R_phi", out["float"]["R_phi"], "float R2", out["float"]["R2"],
              "brief diff", out["max_abs_diff_brief_vs_float"], flush=True)
    # cross-factor structural sanity
    for a, b in (("n15_D563", "n6_K6_Rphimin"), ("n15_D563", "n9_C1")):
        va, vb = results[a], results[b]
        chk("%s_%s_D_coprime_ratio" % (a, b),
            va["D_size_mitm"] * vb["D_size_mitm"] in (6193, 23083),
            [va["D_size_mitm"], vb["D_size_mitm"]])
    out = {
        "phase": 68, "member": "c7-pod-e/p68-w3", "script": "01_verify_factors.py",
        "python": sys.version.split()[0], "numpy": np.__version__,
        "precision": "Decimal prec=80, 60 significant digits printed",
        "factors": results,
        "checks_total": len(checks),
        "checks_passed": sum(1 for c in checks if c["ok"]),
        "all_checks_ok": all(c["ok"] for c in checks),
        "checks": checks,
        "wall_s": time.time() - t0,
    }
    with open(os.path.join(OUT, "01_factors.json"), "w") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(OUT, "01_factors.log"), "w") as f:
        f.write("Phase68 c7-e-w3 01_verify_factors CHECK=%d/%d wall=%.3fs\n" % (
            out["checks_passed"], out["checks_total"], out["wall_s"]))
        for name, r in results.items():
            f.write("[%s]\n" % name)
            f.write("  rows=%s\n" % r["rows"])
            f.write("  is_rref=%s rank=%s pivots=%s\n" % (r["is_rref"], r["rank"], r["pivots"]))
            f.write("  hitting brute bad=%s / %s hit_min=%s hit_max=%s\n" % (
                r["hitting_brute"]["bad"], r["hitting_brute"]["n_nonzero_codewords"],
                r["hitting_brute"]["hit_min"], r["hitting_brute"]["hit_max"]))
            f.write("  D_size_mitm=%s weight_hist=%s\n" % (
                r["D_size_mitm"], r["D_weight_histogram"]))
            if "D_full_scan_3^n_size" in r:
                f.write("  full_3^n_scan size=%s equals_MITM=%s wall=%.3fs\n" % (
                    r["D_full_scan_3^n_size"], r["D_full_scan_equals_MITM"],
                    r["D_full_scan_3^n_wall_s"]))
            d = r["decimal80_60sig"]
            for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"):
                f.write("  %-8s %s\n" % (k, d[k]))
            f.write("  float: R_phi=%r R2=%r R_J=%r R_full=%r HminusL=%r\n" % (
                r["float"]["R_phi"], r["float"]["R2"], r["float"]["R_J"],
                r["float"]["R_full"], r["float"]["HminusL"]))
            f.write("  max |float-Decimal| = %.3g ; max |brief-float| = %.3g\n" % (
                r["max_float_vs_decimal_abs_diff"], r["max_abs_diff_brief_vs_float"]))
        f.write("ALL_CHECKS_OK=%s\n" % out["all_checks_ok"])
    print("ALL_CHECKS_OK", out["all_checks_ok"], "checks", out["checks_passed"],
          "/", out["checks_total"], "wall %.2fs" % out["wall_s"])


if __name__ == "__main__":
    main()
