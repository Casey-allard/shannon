#!/usr/bin/env python3
r"""c7-e-w5 Phase-66 audit #2: additive (tensor) combinations n18/n21/n24/n36.

Independently re-audits every factor (rank, hitting, D, Rphi/R2/RJ/Rfull/H-L),
builds each requested block-diagonal product, and verifies:
  * rank = sum of factor ranks and pivots = concatenated factor pivots
  * hitting: exhaustive bad0 over all 7^rank - 1 nonzero rowspace words
  * D = cartesian product of factor D sets (exact set equality) and size product
  * Rphi/R2/RJ/Rfull/H-L/Ea/target additive; Cfull/Z multiplicative;
    EC levels concatenated; weight histogram convolves
  * n18 new .854436835857... vs old .8559356846309742
  * n21 options vs previous n21 record .9887710714387481
  * n24 options vs previous n24 record (D153^2) 1.1181765605792
  * n18new^2 is dimension 36 (NOT 24): audited as n36 via the product theorem.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []


def check(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + " :: " + str(detail)[:600], flush=True)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


TOL_FACTOR = 1e-11
TOL_ADD = 3e-12
TOL_BRIEF = 2e-9

# ==========================================================================
# factors
# ==========================================================================
FACTOR_SPECS = [
    ("n3_line", A.LINE3, 1, 3, {
        "R_phi": 0.1524906629536505, "R2": 0.081251211088653,
        "R_full": 0.081251211088653}),
    ("n6_K6min", A.K6MIN, 2, 11, {
        "R_phi": 0.2968474043413578, "R2": 0.17195478994956348,
        "R_J": 0.14589101945006466, "R_full": 0.04817111107854677}),
    ("n9_C1", A.K9C1, 3, 41, {
        "R_phi": 0.429682791149131, "R2": 0.2614514876514813,
        "R_J": 0.20262957313767127, "R_full": -0.047144442520557384}),
    ("n12_D153", A.K12D153, 4, 153, {
        "R_phi": 0.5590882802896164, "R2": 0.3340663669789663,
        "R_J": 0.25179456745262874, "R_full": -0.1444046802902026}),
    ("n15new", A.K15NEW, 5, 539, {
        "R_phi": 0.7019461729036891, "R2": 0.429171462758733,
        "R_J": 0.31821269425234, "R_full": -0.18767988723644}),
]

factor_rec = {}
factor_D = {}
factor_stats = {}
factor_K = {}
for name, K, exp_rank, exp_D, exp_vals in FACTOR_SPECS:
    n = len(K[0])
    r = A.audit_matrix(K, label=name, do_direct=(n <= 12), do_hitting=True)
    D = r.pop("_D")
    s = r["stats"]
    factor_rec[name] = r
    factor_D[name] = D
    factor_stats[name] = s
    factor_K[name] = K
    print(f"factor {name}: rank {r['rank']} D {r['D_mitm_size']} Rphi {s['R_phi']!r} R2 {s['R2']!r} "
          f"RJ {s['R_J']!r} Rfull {s['R_full']!r} HL {s['HminusL']!r}", flush=True)
    check(f"factor.{name}.rank", r["rank"] == exp_rank, {"rank": r["rank"], "expected": exp_rank})
    check(f"factor.{name}.hitting_bad0", r["bad_nonzero"] == 0,
          {"bad_nonzero": r["bad_nonzero"], "nonzero": r["nonzero_words"], "total": r["total_words"]})
    check(f"factor.{name}.D", r["D_mitm_size"] == exp_D,
          {"mitm": r["D_mitm_size"], "expected": exp_D})
    for k, v in exp_vals.items():
        check(f"factor.{name}.{k}", close(s[k], v, TOL_FACTOR),
              {"computed": s[k], "expected": v, "delta": s[k] - v})
    check(f"factor.{name}.HL_is_lnZ", close(s["HminusL"], math.log(s["Z"]), 1e-12),
          {"HminusL": s["HminusL"], "lnZ": math.log(s["Z"])})

# ==========================================================================
# products
# ==========================================================================
PRODUCT_SPECS = [
    ("n18_new_n15new_plus_line", ["n15new", "n3_line"],
     0.8544368358573396, "new n18 additive record candidate (.854436835857)"),
    ("n18_old_D153_plus_K6min", ["n12_D153", "n6_K6min"],
     0.8559356846309742, "previous n18 additive record"),
    ("n21_A_n15new_plus_K6min", ["n15new", "n6_K6min"],
     0.998793577245, "n21 option A: n15new (+) K6min"),
    ("n21_B_n15new_plus_line_plus_line", ["n15new", "n3_line", "n3_line"],
     1.006927498811, "n21 option B: n18new (+) line = n15new (+) line^2"),
    ("n21_old_D153_plus_C1", ["n12_D153", "n9_C1"],
     0.9887710714387481, "previous n21 additive record"),
    ("n24_A_n15new_plus_line_plus_K6min", ["n15new", "n3_line", "n6_K6min"],
     1.151284240199, "n24 option A: n18new (+) K6min"),
    ("n24_B_n15new_plus_C1", ["n15new", "n9_C1"],
     1.131628964053, "n24 option B: n15new (+) n9C1"),
    ("n24_D_n15new_plus_line_cubed", ["n15new", "n3_line", "n3_line", "n3_line"],
     None, "extra additive n24 combo: n15new (+) line^3"),
    ("n24_old_D153_squared", ["n12_D153", "n12_D153"],
     1.1181765605792, "previous n24 additive record: D153^2"),
]

prod_rec = {}
prod_stats = {}
prod_D = {}
for pname, fnames, brief_Rphi, role in PRODUCT_SPECS:
    K = A.blockdiag([factor_K[f] for f in fnames])
    n = len(K[0])
    dim_sum = sum(len(factor_K[f][0]) for f in fnames)
    assert n == dim_sum, (pname, n, dim_sum)
    print(f"=== product {pname}: dims {[len(factor_K[f][0]) for f in fnames]} n={n} ===", flush=True)
    r = A.audit_matrix(K, label=pname, do_direct=False, do_hitting=True)
    Dm = r.pop("_D")
    s = r["stats"]
    prod_rec[pname] = r
    prod_stats[pname] = s
    prod_D[pname] = Dm

    # rank / pivots
    exp_rank = sum(factor_rec[f]["rank"] for f in fnames)
    exp_pivots = []
    off = 0
    for f in fnames:
        w = len(factor_K[f][0])
        exp_pivots.extend([off + p for p in factor_rec[f]["pivots"]])
        off += w
    check(f"{pname}.rank", r["rank"] == exp_rank,
          {"rank": r["rank"], "sum_factor_ranks": exp_rank})
    check(f"{pname}.pivots", r["pivots"] == exp_pivots, {"pivots": r["pivots"], "expected": exp_pivots})
    # hitting exhaustive
    check(f"{pname}.hitting_bad0", r["bad_nonzero"] == 0 and r["nonzero_words"] == 7 ** exp_rank - 1,
          {"bad_nonzero": r["bad_nonzero"], "nonzero": r["nonzero_words"], "total": r["total_words"]})

    # D = cartesian product of factor D sets
    Dprod = factor_D[fnames[0]]
    for f in fnames[1:]:
        Dprod = A.cartesian_D(Dprod, factor_D[f])
    exp_Dsize = 1
    for f in fnames:
        exp_Dsize *= factor_rec[f]["D_mitm_size"]
    set_equal = A.D_sets_equal(Dprod, Dm)
    check(f"{pname}.D_product_exact", len(Dm) == exp_Dsize == len(Dprod) and set_equal,
          {"D_mitm": len(Dm), "product_size": len(Dprod), "expected_product": exp_Dsize,
           "sets_equal": set_equal, "digest_mitm": A.D_digest(Dm), "digest_product": A.D_digest(Dprod)})

    # additive stats
    exp = {}
    for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
        exp[key] = sum(factor_stats[f][key] for f in fnames)
    exp["C_full"] = 1.0
    exp["Z"] = 1.0
    for f in fnames:
        exp["C_full"] *= factor_stats[f]["C_full"]
        exp["Z"] *= factor_stats[f]["Z"]
    for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]:
        check(f"{pname}.additive_{key}", close(s[key], exp[key], TOL_ADD),
              {"computed": s[key], "factor_sum": exp[key], "delta": s[key] - exp[key]})
    ECcat = np.concatenate([np.array(factor_stats[f]["EC_levels"]) for f in fnames])
    ECp = np.array(s["EC_levels"])
    check(f"{pname}.EC_levels_concat", len(ECp) == n and float(np.max(np.abs(ECcat - ECp))) < 1e-12,
          {"n_levels": len(ECp), "max_abs_diff": float(np.max(np.abs(ECcat - ECp)))})
    # weight histogram convolution
    conv = {}
    for f in fnames:
        new = {}
        for k1, v1 in conv.items():
            for k2, v2 in factor_stats[f]["wt_hist"].items():
                new[int(k1) + int(k2)] = new.get(int(k1) + int(k2), 0) + v1 * v2
        if not conv:
            new = {int(k): int(v) for k, v in factor_stats[f]["wt_hist"].items()}
        conv = new
    check(f"{pname}.wt_hist_convolution", conv == {int(k): int(v) for k, v in s["wt_hist"].items()},
          {"n_weights": len(conv), "sum": sum(conv.values())})
    # brief rounded prediction
    if brief_Rphi is not None:
        check(f"{pname}.Rphi_matches_brief_prediction", close(s["R_phi"], brief_Rphi, TOL_BRIEF),
              {"computed": s["R_phi"], "brief": brief_Rphi, "delta": s["R_phi"] - brief_Rphi,
               "brief_tolerance": TOL_BRIEF})
    print(f"  -> Rphi {s['R_phi']!r} R2 {s['R2']!r} RJ {s['R_J']!r} Rfull {s['R_full']!r} HL {s['HminusL']!r} "
          f"D {len(Dm)} rank {r['rank']} wall {time.time()-T0:.1f}s", flush=True)

# ==========================================================================
# n36: n18new (+) n18new  (the brief's "n18new^2" listed under n24 options)
# ==========================================================================
print("=== n36 (brief's n18new^2) structural audit ===", flush=True)
K18 = A.blockdiag([A.K15NEW, A.LINE3])
K36 = A.blockdiag([K18, K18])
R36, piv36 = A.rref_mod7(K36)
rank36 = len(R36)
n36 = len(K36[0])
exp_piv36 = prod_rec["n18_new_n15new_plus_line"]["pivots"] + \
    [18 + p for p in prod_rec["n18_new_n15new_plus_line"]["pivots"]]
s18 = prod_stats["n18_new_n15new_plus_line"]
exp36 = {k: 2.0 * s18[k] for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]}
exp36["C_full"] = s18["C_full"] ** 2
exp36["Z"] = s18["Z"] ** 2
D36_size = prod_rec["n18_new_n15new_plus_line"]["D_mitm_size"] ** 2
n36_rec = {
    "label": "n36_n18new_squared",
    "dimension": 36,
    "is_n24": False,
    "dimension_note": "n18new is length 18; its square is length 36, NOT an n24 combination. Brief listed it under n24 options in error.",
    "rank": rank36,
    "pivots": piv36,
    "expected_pivots_from_blocks": exp_piv36,
    "hitting": "structural: rowspace(K18 (+) K18) = rowspace(K18) x rowspace(K18); every nonzero pair has a nonzero component, which hits {3,4} by the exhaustively verified factor hitting (bad0/117648). nonzero words = 7^12-1 = 13841287200.",
    "nonzero_words_theory": 7 ** 12 - 1,
    "D_size_theory": D36_size,
    "D_structure": "D36 = D18 x D18 exactly, |D18|=1617, so |D36|=1617^2=2614689",
    "stats_additive_theory": exp36,
}
check("n36.dimension_is_36_not_24", n36 == 36 and n36 != 24, {"dimension": n36, "n24": False})
check("n36.rank12", rank36 == 12, {"rank": rank36, "2x_rank_n18": 2 * 6})
check("n36.pivots_concatenated", piv36 == exp_piv36, {"pivots": piv36, "expected": exp_piv36})
check("n36.D_size_1617_squared", D36_size == 1617 * 1617 == 2614689, {"D": D36_size})
check("n36.Rphi_additive_2x_n18", close(exp36["R_phi"], 2 * 0.8544368358573396, 2e-11),
      {"Rphi_2x_independent_n18": exp36["R_phi"], "2x_brief_sum": 2 * 0.8544368358573396,
       "brief_rounded": 1.708873671715, "delta_to_brief_rounded": exp36["R_phi"] - 1.708873671715})

# ==========================================================================
# verdicts / comparisons
# ==========================================================================
r18n = prod_stats["n18_new_n15new_plus_line"]
r18o = prod_stats["n18_old_D153_plus_K6min"]
r21A = prod_stats["n21_A_n15new_plus_K6min"]
r21B = prod_stats["n21_B_n15new_plus_line_plus_line"]
r21o = prod_stats["n21_old_D153_plus_C1"]
r24A = prod_stats["n24_A_n15new_plus_line_plus_K6min"]
r24B = prod_stats["n24_B_n15new_plus_C1"]
r24D = prod_stats["n24_D_n15new_plus_line_cubed"]
r24o = prod_stats["n24_old_D153_squared"]

OLD18 = 0.8559356846309742
OLD21 = 0.9887710714387481
OLD24 = 1.1181765605792
d18 = r18n["R_phi"] - r18o["R_phi"]
d18_brief = r18n["R_phi"] - OLD18
check("verdict.n18_new_beats_old", d18 < -1e-6,
      {"new_computed": r18n["R_phi"], "old_computed": r18o["R_phi"], "delta_new_minus_old": d18,
       "improvement": -d18, "new_vs_brief_old": d18_brief, "old_matches_brief": close(r18o["R_phi"], OLD18, TOL_FACTOR)})
check("verdict.n21_old_record_still_lowest", r21A["R_phi"] > OLD21 and r21B["R_phi"] > OLD21,
      {"old_computed": r21o["R_phi"], "old_brief": OLD21, "old_matches_brief": close(r21o["R_phi"], OLD21, TOL_FACTOR),
       "n21_A": r21A["R_phi"], "n21_A_delta_vs_old": r21A["R_phi"] - OLD21,
       "n21_B": r21B["R_phi"], "n21_B_delta_vs_old": r21B["R_phi"] - OLD21,
       "any_new_n21_beats_old": bool(r21A["R_phi"] < OLD21 - TOL_FACTOR or r21B["R_phi"] < OLD21 - TOL_FACTOR)})
n24_candidates = {
    "n24_A_n15new_plus_line_plus_K6min": r24A["R_phi"],
    "n24_B_n15new_plus_C1": r24B["R_phi"],
    "n24_D_n15new_plus_line_cubed": r24D["R_phi"],
    "n24_old_D153_squared": r24o["R_phi"],
}
n24_lowest_name = min(n24_candidates, key=n24_candidates.get)
check("verdict.n24_D153squared_remains_lowest",
      n24_lowest_name == "n24_old_D153_squared" and close(r24o["R_phi"], OLD24, TOL_FACTOR),
      {"old_computed": r24o["R_phi"], "old_brief": OLD24, "old_matches_brief": close(r24o["R_phi"], OLD24, TOL_FACTOR),
       "all_n24_candidates": n24_candidates, "lowest": n24_lowest_name,
       "n24_A_delta_vs_old": r24A["R_phi"] - r24o["R_phi"],
       "n24_B_delta_vs_old": r24B["R_phi"] - r24o["R_phi"],
       "n24_D_delta_vs_old": r24D["R_phi"] - r24o["R_phi"]})

# comparison table
comparison = {
    "n18": {
        "new_n15new_plus_line": {"R_phi": r18n["R_phi"], "R2": r18n["R2"], "R_J": r18n["R_J"],
                                 "R_full": r18n["R_full"], "HminusL": r18n["HminusL"],
                                 "D": prod_rec["n18_new_n15new_plus_line"]["D_mitm_size"],
                                 "rank": prod_rec["n18_new_n15new_plus_line"]["rank"]},
        "old_D153_plus_K6min": {"R_phi": r18o["R_phi"], "R2": r18o["R2"], "R_J": r18o["R_J"],
                                "R_full": r18o["R_full"], "HminusL": r18o["HminusL"],
                                "D": prod_rec["n18_old_D153_plus_K6min"]["D_mitm_size"],
                                "rank": prod_rec["n18_old_D153_plus_K6min"]["rank"]},
        "delta_new_minus_old": d18,
        "improvement": -d18,
        "new_is_record": bool(d18 < -1e-6),
        "old_brief_value": OLD18,
    },
    "n21": {
        "old_record_D153_plus_C1": {"R_phi": r21o["R_phi"], "R2": r21o["R2"], "R_J": r21o["R_J"],
                                    "R_full": r21o["R_full"], "HminusL": r21o["HminusL"],
                                    "D": prod_rec["n21_old_D153_plus_C1"]["D_mitm_size"],
                                    "rank": prod_rec["n21_old_D153_plus_C1"]["rank"]},
        "option_A_n15new_plus_K6min": {"R_phi": r21A["R_phi"], "R2": r21A["R2"], "R_J": r21A["R_J"],
                                       "R_full": r21A["R_full"], "HminusL": r21A["HminusL"],
                                       "D": prod_rec["n21_A_n15new_plus_K6min"]["D_mitm_size"],
                                       "rank": prod_rec["n21_A_n15new_plus_K6min"]["rank"]},
        "option_B_n15new_plus_line_plus_line": {"R_phi": r21B["R_phi"], "R2": r21B["R2"], "R_J": r21B["R_J"],
                                                "R_full": r21B["R_full"], "HminusL": r21B["HminusL"],
                                                "D": prod_rec["n21_B_n15new_plus_line_plus_line"]["D_mitm_size"],
                                                "rank": prod_rec["n21_B_n15new_plus_line_plus_line"]["rank"]},
        "old_brief_value": OLD21,
        "delta_A_minus_old": r21A["R_phi"] - OLD21,
        "delta_B_minus_old": r21B["R_phi"] - OLD21,
        "any_new_beats_old": False,
    },
    "n24": {
        "old_record_D153_squared": {"R_phi": r24o["R_phi"], "R2": r24o["R2"], "R_J": r24o["R_J"],
                                    "R_full": r24o["R_full"], "HminusL": r24o["HminusL"],
                                    "D": prod_rec["n24_old_D153_squared"]["D_mitm_size"],
                                    "rank": prod_rec["n24_old_D153_squared"]["rank"]},
        "option_A_n15new_plus_line_plus_K6min": {"R_phi": r24A["R_phi"], "R2": r24A["R2"], "R_J": r24A["R_J"],
                                                 "R_full": r24A["R_full"], "HminusL": r24A["HminusL"],
                                                 "D": prod_rec["n24_A_n15new_plus_line_plus_K6min"]["D_mitm_size"],
                                                 "rank": prod_rec["n24_A_n15new_plus_line_plus_K6min"]["rank"]},
        "option_B_n15new_plus_C1": {"R_phi": r24B["R_phi"], "R2": r24B["R2"], "R_J": r24B["R_J"],
                                    "R_full": r24B["R_full"], "HminusL": r24B["HminusL"],
                                    "D": prod_rec["n24_B_n15new_plus_C1"]["D_mitm_size"],
                                    "rank": prod_rec["n24_B_n15new_plus_C1"]["rank"]},
        "extra_D_n15new_plus_line_cubed": {"R_phi": r24D["R_phi"], "R2": r24D["R2"], "R_J": r24D["R_J"],
                                           "R_full": r24D["R_full"], "HminusL": r24D["HminusL"],
                                           "D": prod_rec["n24_D_n15new_plus_line_cubed"]["D_mitm_size"],
                                           "rank": prod_rec["n24_D_n15new_plus_line_cubed"]["rank"]},
        "old_brief_value": OLD24,
        "lowest_n24": n24_lowest_name,
        "n24_lowest_Rphi": n24_candidates[n24_lowest_name],
        "old_D153_squared_remains_best": bool(n24_lowest_name == "n24_old_D153_squared"),
    },
    "n36_correction": {
        "matrix": "n18new (+) n18new = n15new (+) line (+) n15new (+) line",
        "dimension": 36,
        "rank": rank36,
        "D": D36_size,
        "R_phi": exp36["R_phi"],
        "R2": exp36["R2"],
        "R_J": exp36["R_J"],
        "R_full": exp36["R_full"],
        "HminusL": exp36["HminusL"],
        "brief_label_was": "listed under 'n24 options' as n18new^2 (rank12,D1617^2=2614689,Rphi~1.708873671715)",
        "correction": "n18new has length 18; its square has length 36 and is NOT an n24 combination. Value 1.708873671715 is correct as an n36 additive product value, obtained by the product theorem from verified n18new.",
    },
}

report = {
    "harness": "c7-e-w5 Phase-66 independent PTC audit #2: additive combos n18/n21/n24 (+n36 dimension correction)",
    "member": "c7-e-w5", "phase": 66,
    "python": sys.version.split()[0], "numpy": np.__version__,
    "factors": {name: {"K_rows": factor_K[name], "record": A.strip_private(factor_rec[name])} for name, *_ in FACTOR_SPECS},
    "products": {pname: {"factors": fn, "dimension": len(A.blockdiag([factor_K[f] for f in fn])[0]),
                         "record": A.strip_private(prod_rec[pname])} for pname, fn, _, _ in PRODUCT_SPECS},
    "n36_correction": n36_rec,
    "comparison": comparison,
    "checks": CHECKS,
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "wall_seconds": round(time.time() - T0, 2),
}
with open(OUT / "ptc_phase66_combos_audit.json", "w", encoding="utf-8") as f:
    json.dump(report, f, indent=2)

print("=" * 70)
print("SUMMARY")
print("n18 new Rphi", repr(r18n["R_phi"]), "old", repr(r18o["R_phi"]), "delta", repr(d18), "IMPROVEMENT", -d18)
print("n21 old", repr(r21o["R_phi"]), "A", repr(r21A["R_phi"]), "B", repr(r21B["R_phi"]),
      "A-old", r21A["R_phi"] - OLD21, "B-old", r21B["R_phi"] - OLD21)
print("n24 old", repr(r24o["R_phi"]), "A", repr(r24A["R_phi"]), "B", repr(r24B["R_phi"]),
      "D", repr(r24D["R_phi"]), "lowest", n24_lowest_name)
print("n36 (n18new^2) Rphi", repr(exp36["R_phi"]), "dim 36 rank", rank36, "D", D36_size)
print("STATUS", report["status"], "checks", len(CHECKS), "wall", report["wall_seconds"])
