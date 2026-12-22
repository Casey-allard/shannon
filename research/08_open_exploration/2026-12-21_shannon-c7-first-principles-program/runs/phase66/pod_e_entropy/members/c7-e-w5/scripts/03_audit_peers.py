#!/usr/bin/env python3
r"""c7-e-w5 Phase-66 audit #3: cross-check sibling worker (w1/w2/w3) claims
against our independent values, and verify factor/record definitions.

Outputs: outputs/ptc_phase66_peers_audit.json
"""
from __future__ import annotations

import itertools
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
POD = MEMBER.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import ptc_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []
NOTES = []


def check(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        print(("PASS " if ok else "FAIL ") + cid + " :: " + str(detail)[:400], flush=True)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


def load(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


# ---------------------------------------------------------------- my values
mine15 = load(OUT / "ptc_phase66_n15_n18_audit.json")
minecomb = load(OUT / "ptc_phase66_combos_audit.json")

my_factors = {}
for name, item in minecomb["factors"].items():
    rec = item["record"]
    my_factors[name] = {
        "K": item["K_rows"], "rank": rec["rank"], "pivots": rec["pivots"],
        "D": rec["D_mitm_size"], **rec["stats"],
    }
my_products = {}
for name, item in minecomb["products"].items():
    rec = item["record"]
    my_products[name] = {
        "K": rec["K_input"], "rank": rec["rank"], "pivots": rec["pivots"],
        "D": rec["D_mitm_size"], **rec["stats"],
    }
n36rec = minecomb["n36_correction"]
my_n36 = {
    "rank": n36rec["rank"], "pivots": n36rec["pivots"], "D": n36rec["D_size_theory"],
    "label": "n36_n18new_squared", **n36rec["stats_additive_theory"],
}
MY_K18 = mine15["K18new_rows"]

TOL = 1e-9  # cross-implementation float64 tolerance (observed deltas <= ~2e-13; n36 array-sum 1.7e-11)
TOL_TIGHT = 5e-12
max_delta = {"value": 0.0, "where": None}


def compare_values(prefix, claimed, indep, keys, tol=TOL):
    """Compare scalar metrics. keys: list of (claim_key, indep_key)."""
    for ck, ik in keys:
        if ck not in claimed or claimed[ck] is None or ik not in indep or indep[ik] is None:
            continue
        cv = float(claimed[ck])
        iv = float(indep[ik])
        d = cv - iv
        ok = abs(d) <= tol
        if abs(d) > max_delta["value"]:
            max_delta["value"] = abs(d)
            max_delta["where"] = f"{prefix}.{ck}"
        check(f"{prefix}.{ck}", ok,
              {"claimed": cv, "independent": iv, "delta": d, "tol": tol,
               "tight_5e-12": bool(abs(d) <= TOL_TIGHT)})


STD_KEYS = [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full"),
            ("HminusL", "HminusL"), ("Z", "Z"), ("Ea", "Ea"), ("target", "target"),
            ("C_full", "C_full")]
STD_KEYS_W2 = [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full"),
               ("HminusL", "HminusL"), ("Z", "Z"), ("E_a", "Ea"), ("target", "target"),
               ("C_full", "C_full")]

# ==========================================================================
# w1
# ==========================================================================
w1dir = POD / "c7-e-w1" / "outputs"
w1_files = sorted(p.name for p in w1dir.glob("*") if p.is_file()) if w1dir.exists() else []
w1 = load(w1dir / "01_phase66_w1_products.json")
w1_factor_map = {"n15new": "n15new", "line": "n3_line", "n6min": "n6_K6min",
                 "n9C1": "n9_C1", "n12D153": "n12_D153"}
for wname, mname in w1_factor_map.items():
    cf = w1["factors"][wname]
    indep = my_factors[mname]
    check(f"w1.factor.{wname}.rank", int(cf["rank"]) == indep["rank"], {"claimed": cf["rank"], "independent": indep["rank"]})
    check(f"w1.factor.{wname}.D", int(cf["D_size"]) == indep["D"], {"claimed": cf["D_size"], "independent": indep["D"]})
    compare_values(f"w1.factor.{wname}", cf, indep, STD_KEYS)

w1_prod_map = [
    ("n15new", "factor", "n15new"),
    ("n18new", "product", "n18_new_n15new_plus_line"),
    ("n18old_D153xorK6min", "product", "n18_old_D153_plus_K6min"),
    ("n21old_D153xorC1", "product", "n21_old_D153_plus_C1"),
    ("n24old_D153sq", "product", "n24_old_D153_squared"),
    ("n21_n15new_xor_n6min", "product", "n21_A_n15new_plus_K6min"),
    ("n21_n18new_xor_line", "product", "n21_B_n15new_plus_line_plus_line"),
    ("n24_n18new_xor_n6min", "product", "n24_A_n15new_plus_line_plus_K6min"),
    ("n24_n15new_xor_n9C1", "product", "n24_B_n15new_plus_C1"),
]
for wname, kind, mname in w1_prod_map:
    cp = w1["products"][wname]
    indep = my_factors[mname] if kind == "factor" else my_products[mname]
    check(f"w1.product.{wname}.rank", int(cp["rank"]) == indep["rank"], {"claimed": cp["rank"], "independent": indep["rank"]})
    check(f"w1.product.{wname}.D", int(cp["D_size"]) == indep["D"], {"claimed": cp["D_size"], "independent": indep["D"]})
    compare_values(f"w1.product.{wname}", cp, indep, STD_KEYS)
    hit = cp.get("hitting", {})
    check(f"w1.product.{wname}.hitting_bad0", cp.get("hitting_bad") == 0,
          {"claimed_hitting_bad": cp.get("hitting_bad"), "method": hit.get("method")})

# w1 n36 (n18new^2): top-level product values AND additive_prediction
cp36 = w1["products"]["n36_n18new_sq"]
compare_values("w1.n36_product_values", cp36, my_n36, STD_KEYS)
compare_values("w1.n36_additive_prediction", cp36["additive_prediction"], my_n36, STD_KEYS)
check("w1.n36.rank12_D2614689", int(cp36["rank"]) == 12 and int(cp36["D_size"]) == 2614689 and cp36["length"] == 36,
      {"rank": cp36["rank"], "D": cp36["D_size"], "length": cp36["length"],
       "additive_diff_Rphi_product_minus_pred": cp36["R_phi"] - cp36["additive_prediction"]["R_phi"]})

# w1 n18 new matrix equality
check("w1.n18new.K_equals_brief_block_matrix", w1["factors"]["n18new"]["K"] == MY_K18,
      {"equals": w1["factors"]["n18new"]["K"] == MY_K18})
# w1 factor matrix equality / n6min representative
w1_K = {k: v["K"] for k, v in w1["factor_definitions"].items()}
check("w1.factor.n15new.K_brief", w1_K["n15new"] == A.K15NEW, {})
check("w1.factor.line.K_brief", w1_K["line"] == A.LINE3, {})
check("w1.factor.n12D153.K_brief", w1_K["n12D153"] == A.K12D153, {})
check("w1.factor.n9C1.K_rowspace_equals_brief", w1_K["n9C1"] == A.rref_mod7(A.K9C1)[0],
      {"w1_n9C1_equals_brief_RREF": w1_K["n9C1"] == A.rref_mod7(A.K9C1)[0]})
w1_n6min_matrix_info = {"equal_to_brief_matrix": w1_K["n6min"] == A.K6MIN,
                         "w1_n6min": w1_K["n6min"], "brief_K6min": A.K6MIN}
NOTES.append({"w1_n6min_representative": {
    "w1_matrix": w1_K["n6min"],
    "brief_phase63_matrix": A.K6MIN,
    "note": "w1/w2/w3 use signed-column-permutation representative of brief K6_Rphimin; same monomial class and identical metrics (see monomial check below).",
}})

# w1 verdict flags
check("w1.verdict.n18_new_beats_old", w1["comparisons"]["n18"]["new_beats_old"] is True,
      w1["comparisons"]["n18"])
check("w1.verdict.n21_no_new_beats_old", w1["comparisons"]["n21"]["any_new_beats_old"] is False,
      {"any_new_beats_old": w1["comparisons"]["n21"]["any_new_beats_old"]})
check("w1.verdict.n24_no_new_beats_old", w1["comparisons"]["n24"]["any_new_beats_old"] is False,
      {"any_new_beats_old": w1["comparisons"]["n24"]["any_new_beats_old"]})
check("w1.status_PASS", w1["status"] == "PASS" and all(c["pass"] for c in w1["checks"]),
      {"status": w1["status"], "n_checks": len(w1["checks"])})

# w1 independent direct 3^18 enumeration output
w1_direct = None
pdir = w1dir / "02_n18new_direct_D.json"
if pdir.exists():
    dd = load(pdir)
    w1_direct = {"vectors_scanned": dd.get("vectors_scanned"), "D_size": dd.get("D_size"),
                 "rank": dd.get("rank"), "weight_hist_matches": dd.get("D_weight_histogram") is not None,
                 "D_rows_matches_our_D": None}
    myD18_stats = my_products["n18_new_n15new_plus_line"]
    check("w1.direct_3p18.D1617", dd.get("vectors_scanned") == 3 ** 18 and dd.get("D_size") == 1617,
          {"vectors_scanned": dd.get("vectors_scanned"), "D_size": dd.get("D_size")})
    hist = {int(k): int(v) for k, v in dd["D_weight_histogram"].items() if int(v) > 0}
    check("w1.direct_3p18.wt_hist_matches", hist == {int(k): int(v) for k, v in myD18_stats["wt_hist"].items()},
          {"matches": hist == {int(k): int(v) for k, v in myD18_stats["wt_hist"].items()}})
    if "D_rows" in dd:
        Dp = np.array(dd["D_rows"], dtype=np.int8)
        myD = A.build_D_mitm(MY_K18)
        eq = A.D_sets_equal(Dp, myD)
        w1_direct["D_rows_matches_our_D"] = eq
        check("w1.direct_3p18.D_rows_set_equals_our_D", eq, {"sets_equal": eq, "rows": len(Dp)})

# ==========================================================================
# w2
# ==========================================================================
w2dir = POD / "c7-e-w2"
w2out = w2dir / "outputs"
w2_files = sorted(p.name for p in w2out.glob("*") if p.is_file()) if w2out.exists() else []
w2f = load(w2out / "01_verify_factors.json")
w2n18 = load(w2out / "02_n18new.json")
w2c = load(w2out / "03_combos.json")
w2sum = load(w2out / "04_final_summary.json")
w2_factor_map = {"line123": "n3_line", "k6min": "n6_K6min", "n9C1": "n9_C1",
                 "D153": "n12_D153", "n15new": "n15new"}
for wname, mname in w2_factor_map.items():
    cf = w2f["factors"][wname]
    indep = my_factors[mname]
    check(f"w2.factor.{wname}.rank", int(cf["rank"]) == indep["rank"], {"claimed": cf["rank"], "independent": indep["rank"]})
    check(f"w2.factor.{wname}.D", int(cf["D_size"]) == indep["D"], {"claimed": cf["D_size"], "independent": indep["D"]})
    compare_values(f"w2.factor.{wname}", cf, indep, STD_KEYS_W2)
    check(f"w2.factor.{wname}.hitting_bad0", cf.get("hitting_bad") == 0 and cf.get("hitting_ok") is True,
          {"hitting_bad": cf.get("hitting_bad"), "nonzero": cf.get("nonzero_codewords")})
    if "K" in cf:
        K = cf["K"]
        eq = (K == A.K15NEW) if wname == "n15new" else \
             (K == A.LINE3) if wname == "line123" else \
             (K == A.K12D153) if wname == "D153" else \
             (K == A.rref_mod7(A.K9C1)[0]) if wname == "n9C1" else None
        if eq is not None:
            check(f"w2.factor.{wname}.K_brief", eq, {"equals": eq})
        else:
            check(f"w2.factor.{wname}.K_equals_w1_representative", K == w1_K["n6min"],
                  {"equals_w1_k6min": K == w1_K["n6min"]})

# w2 n18new
check("w2.n18new.K_equals_brief_block_matrix", w2n18["K18new"] == MY_K18, {"equals": w2n18["K18new"] == MY_K18})
check("w2.n18new.rank6_pivots", w2n18["rank"] == 6 and w2n18["pivots"] == [0, 1, 2, 4, 5, 15],
      {"rank": w2n18["rank"], "pivots": w2n18["pivots"]})
check("w2.n18new.hitting_bad0_117648", w2n18["hitting_bad_brute_all_nonzero"] == 0 and w2n18["nonzero_codewords"] == 117648,
      {"bad": w2n18["hitting_bad_brute_all_nonzero"], "nonzero": w2n18["nonzero_codewords"]})
indep18 = my_products["n18_new_n15new_plus_line"]
for tag, cf in [("full_product_D_trie", w2n18["full_product_D_trie"]), ("full_direct_D_trie", w2n18["full_direct_D_trie"]),
                ("additive_factor_stats", w2n18["additive_factor_stats"])]:
    compare_values(f"w2.n18new.{tag}", cf, indep18, STD_KEYS_W2, tol=TOL)
check("w2.n18new.D1617_product_exact", w2n18["D_size_direct_mitm_9_9"] == 1617 and
      w2n18["D_size_product"] == 1617 and w2n18["D_direct_equals_product_signed_set"] is True,
      {"mitm": w2n18["D_size_direct_mitm_9_9"], "product": w2n18["D_size_product"]})

# w2 combos
w2_combo_map = {
    "n18_old_D153_k6min": "n18_old_D153_plus_K6min",
    "n21_A_n15new_k6min": "n21_A_n15new_plus_K6min",
    "n21_B_n18new_line": "n21_B_n15new_plus_line_plus_line",
    "n21_old_D153_C1": "n21_old_D153_plus_C1",
    "n24_A_n18new_k6min": "n24_A_n15new_plus_line_plus_K6min",
    "n24_B_n15new_C1": "n24_B_n15new_plus_C1",
    "n24_old_D153_sq": "n24_old_D153_squared",
    "n24_C_n18new_sq": None,  # n=36 special
}
for wname, mname in w2_combo_map.items():
    cb = w2c["combos"][wname]
    indep = my_n36 if mname is None else my_products[mname]
    check(f"w2.combo.{wname}.dimension_rank", cb["n"] == (36 if mname is None else indep["K"] and len(indep["K"][0])) and cb["rank"] == indep["rank"],
          {"n": cb["n"], "rank": cb["rank"], "independent_rank": indep["rank"]})
    trie = cb.get("full_product_D_trie")
    scal = cb.get("scalar_metrics")
    if trie:
        compare_values(f"w2.combo.{wname}.full_product_D_trie", trie, indep, STD_KEYS_W2)
        check(f"w2.combo.{wname}.D", int(trie["D_size"]) == indep["D"],
              {"claimed": trie["D_size"], "independent": indep["D"]})
    if scal:
        compare_values(f"w2.combo.{wname}.scalar_metrics", scal, indep, STD_KEYS_W2)
    if cb.get("hitting_bad_brute_all_nonzero") is not None:
        check(f"w2.combo.{wname}.hitting_bad0", cb["hitting_bad_brute_all_nonzero"] == 0 and cb["hitting_ok"] is True,
              {"bad": cb["hitting_bad_brute_all_nonzero"], "nonzero": cb["nonzero_codewords_if_brute"]})
    if mname is not None and cb.get("D_size_direct_mitm") is not None:
        check(f"w2.combo.{wname}.D_mitm", cb["D_size_direct_mitm"] == indep["D"] and cb["D_direct_equals_product_signed_set"] is True,
              {"claimed_D_mitm": cb["D_size_direct_mitm"], "independent_D": indep["D"]})
check("w2.combo.n24_C_n18new_sq.is_length36_flagged", w2c["combos"]["n24_C_n18new_sq"]["n"] == 36,
      {"n": w2c["combos"]["n24_C_n18new_sq"]["n"],
       "note": "w2 combo record correctly carries n=36; its README n24 row lists C without the flag but the numeric / verdict content is unaffected."})

# w2 comparison flags
cmp2 = w2c["comparisons"]
check("w2.verdict.n18_new_better", cmp2["n18new_beats_previous_n18"]["new_better"] is True, {})
check("w2.verdict.n21_no_new_beats_old", cmp2["n21_new_options_vs_old_record"]["any_new_beats_old"] is False,
      {"any_new_beats_old": cmp2["n21_new_options_vs_old_record"]["any_new_beats_old"]})
check("w2.verdict.n24_no_new_beats_old", cmp2["n24_options_vs_old_best"]["any_new_beats_old"] is False,
      {"any_new_beats_old": cmp2["n24_options_vs_old_best"]["any_new_beats_old"]})
check("w2.verdict.lowest_n24_is_old_D153sq", cmp2["n24_options_vs_old_best"]["lowest_n24_combo"] == "n24_old_D153_sq",
      {"lowest": cmp2["n24_options_vs_old_best"]["lowest_n24_combo"]})
check("w2.all_combos_ok", w2c["all_combos_ok"] is True and w2f["all_factor_checks_ok"] is True, {})

# ==========================================================================
# monomial equivalence of peer k6min representative vs brief K6MIN
# ==========================================================================
peer_k6 = w1_K["n6min"]
Db = A.build_D_mitm(A.K6MIN)
Dw = A.build_D_mitm(peer_k6)
Db_set = sorted(map(tuple, Db.astype(int).tolist()))
witness = None
for signs in itertools.product((1, -1), repeat=6):
    for perm in itertools.permutations(range(6)):
        rows = sorted(tuple(int(Db[i, perm[j]]) * signs[j] for j in range(6)) for i in range(len(Db)))
        if rows == sorted(map(tuple, Dw.astype(int).tolist())):
            witness = {"signs": list(signs), "column_perm_of_brief_D": list(perm),
                       "meaning": "D(peer_k6min)[i,j] = signs[j] * D(brief_K6MIN)[i, perm[j]]"}
            break
    if witness:
        break
rb = A.audit_matrix(A.K6MIN, label="brief_K6MIN", do_direct=True, do_hitting=True, do_stats=True)
rb.pop("_D")
rw = A.audit_matrix(peer_k6, label="peer_k6min", do_direct=True, do_hitting=True, do_stats=True)
rw.pop("_D")
k6_metric_deltas = {k: rw["stats"][k] - rb["stats"][k]
                    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]}
k6_ec_maxdiff = max(abs(a - b) for a, b in zip(rw["stats"]["EC_levels"], rb["stats"]["EC_levels"]))
mono = {
    "brief_matrix": A.K6MIN, "peer_matrix": peer_k6,
    "rowspaces_equal": sorted(map(tuple, A.rref_mod7(A.K6MIN)[0])) == sorted(map(tuple, A.rref_mod7(peer_k6)[0])),
    "signed_permutation_witness": witness,
    "D_sizes": [len(Db), len(Dw)],
}
check("monomial.k6min_D_sets_related_by_signed_column_permutation", witness is not None,
      {"witness": witness, "D_brief": len(Db), "D_peer": len(Dw)})
check("monomial.k6min_metrics_identical", all(abs(v) <= 1e-15 for v in k6_metric_deltas.values()) and k6_ec_maxdiff <= 1e-15,
      {"metric_deltas_peer_minus_brief": k6_metric_deltas, "EC_max_abs_diff": k6_ec_maxdiff,
       "rank_brief": rb["rank"], "rank_peer": rw["rank"], "pivots_brief": rb["pivots"], "pivots_peer": rw["pivots"]})
mono["metric_deltas_peer_minus_brief"] = k6_metric_deltas
mono["EC_max_abs_diff"] = k6_ec_maxdiff
mono["pivots_brief"] = rb["pivots"]
mono["pivots_peer"] = rw["pivots"]
NOTES.append({"k6min_monomial": mono})

# also compare explicit w3 k6min if its source defines a matrix: read w3 lib via regex
w3dir = POD / "c7-e-w3"
w3txt = ""
for sp in [w3dir / "scripts" / "01_verify_phase66.py", w3dir / "scripts" / "w3_phase66_lib.py"]:
    if sp.exists():
        w3txt += sp.read_text(encoding="utf-8", errors="ignore")

# ==========================================================================
# w3 (may be in progress at snapshot): parse log lines + list final files
# ==========================================================================
w3out = w3dir / "outputs"
w3_files = sorted(p.name for p in w3out.glob("*") if p.is_file()) if w3out.exists() else []
logp = w3out / "01_run.log"
w3_parsed = []
if logp.exists():
    logtxt = logp.read_text(encoding="utf-8", errors="ignore")
    pat = re.compile(r"^\s*(\w+):\s+n=(\d+)\s+rank=(\d+)\s+piv=\[[^\]]*\]\s+hitbad=(\d+)/(\d+)\s+D=(\d+)\s+Rphi=([-\d.eE]+)\s+R2=([-\d.eE]+)(?:\s+RJ=([-\d.eE]+)\s+Rfull=([-\d.eE]+))?")
    name_map = {
        "n15new": "factor:n15new", "n3_line": "factor:n3_line", "n6min": "factor:n6_K6min",
        "n9C1": "factor:n9_C1", "n12D153": "factor:n12_D153",
        "n18new": "product:n18_new_n15new_plus_line",
        "n18_old_D153_K6min": "product:n18_old_D153_plus_K6min",
        "n21_old_D153_C1": "product:n21_old_D153_plus_C1",
        "n24_old_D153_sq": "product:n24_old_D153_squared",
        "n21a_n15new_K6min": "product:n21_A_n15new_plus_K6min",
        "n21b_n18new_line": "product:n21_B_n15new_plus_line_plus_line",
        "n24a_n18new_K6min": "product:n24_A_n15new_plus_line_plus_K6min",
        "n24b_n15new_n9C1": "product:n24_B_n15new_plus_C1",
    }
    for line in logtxt.splitlines():
        m = pat.match(line)
        if not m:
            continue
        wname = m.group(1)
        if wname not in name_map:
            continue
        kind, mname = name_map[wname].split(":")
        indep = my_factors[mname] if kind == "factor" else my_products[mname]
        rec = {"w3_name": wname, "mapped": mname, "n": int(m.group(2)), "rank": int(m.group(3)),
               "hitbad": int(m.group(4)), "nonzero": int(m.group(5)), "D": int(m.group(6)),
               "Rphi": float(m.group(7)), "R2": float(m.group(8)),
               "RJ": float(m.group(9)) if m.group(9) else None,
               "Rfull": float(m.group(10)) if m.group(10) else None}
        w3_parsed.append(rec)
        check(f"w3.log.{wname}.rank_D_hitbad",
              rec["rank"] == indep["rank"] and rec["D"] == indep["D"] and rec["hitbad"] == 0,
              {"claimed_rank": rec["rank"], "claimed_D": rec["D"], "claimed_hitbad": rec["hitbad"],
               "independent_rank": indep["rank"], "independent_D": indep["D"]})
        for ck, ik in [("Rphi", "R_phi"), ("R2", "R2"), ("RJ", "R_J"), ("Rfull", "R_full")]:
            if rec[ck] is None:
                continue
            d = rec[ck] - indep[ik]
            ok = abs(d) <= 5e-10
            if abs(d) > max_delta["value"] and not ck.startswith("X"):
                pass
            check(f"w3.log.{wname}.{ck}", ok,
                  {"claimed": rec[ck], "independent": indep[ik], "delta": d, "tol": 5e-10})

# w3 final verification JSON (present after w3 finished)
w3_ver = None
pver = w3out / "01_phase66_verification.json"
if pver.exists():
    dv = load(pver)
    w3_ver = {
        "file": pver.name,
        "all_assertions_pass": bool(all(dv["assertions"].values())),
        "n_assertions": len(dv["assertions"]),
        "verdict_head": str(dv.get("verdict", ""))[:300],
        "has_decimal_metrics": "metrics_decimal" in dv["factors"]["n15new"],
    }
    check("w3.final.all_assertions_pass", w3_ver["all_assertions_pass"],
          {"n_assertions": len(dv["assertions"]), "n_false": [k for k, v in dv["assertions"].items() if not v]})
    wk = [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full"), ("HminusL", "HminusL")]
    # factors
    for wname, mname in [("n15new", "n15new"), ("n3_line", "n3_line"), ("n6min", "n6_K6min"),
                         ("n9C1", "n9_C1"), ("n12D153", "n12_D153")]:
        cf = dv["factors"][wname]["metrics_double"]
        indep = my_factors[mname]
        for ck, ik in [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full"), ("HminusL", "HminusL")]:
            if ck not in cf:
                continue
            d = float(cf[ck]) - indep[ik]
            check(f"w3.final.factor.{wname}.{ck}", abs(d) <= 5e-10,
                  {"claimed": float(cf[ck]), "independent": indep[ik], "delta": d})
    # n18new
    cf = dv["n18new"]["metrics_double"]
    indep = my_products["n18_new_n15new_plus_line"]
    for ck, ik in wk:
        d = float(cf[ck]) - indep[ik]
        check(f"w3.final.n18new.{ck}", abs(d) <= 5e-10, {"claimed": float(cf[ck]), "independent": indep[ik], "delta": d})
    # products
    w3pmap = [("n18_old_D153_K6min", "n18_old_D153_plus_K6min"),
              ("n21_old_D153_C1", "n21_old_D153_plus_C1"),
              ("n24_old_D153_sq", "n24_old_D153_squared"),
              ("n21a_n15new_K6min", "n21_A_n15new_plus_K6min"),
              ("n21b_n18new_line", "n21_B_n15new_plus_line_plus_line"),
              ("n24a_n18new_K6min", "n24_A_n15new_plus_line_plus_K6min"),
              ("n24b_n15new_C1", "n24_B_n15new_plus_C1"),
              ("n36_n18new_sq", None)]
    for wname, mname in w3pmap:
        pb = dv["products"][wname]
        cf = pb.get("metrics_double_direct") or pb.get("metrics_additive_double")
        indep = my_n36 if mname is None else my_products[mname]
        if not cf:
            continue
        for ck, ik in wk + [("Ea", "Ea"), ("target", "target"), ("C_full", "C_full"), ("Z", "Z")]:
            if ck not in cf or cf[ck] is None:
                continue
            d = float(cf[ck]) - indep[ik]
            check(f"w3.final.product.{wname}.{ck}", abs(d) <= 5e-10,
                  {"claimed": float(cf[ck]), "independent": indep[ik], "delta": d})
    # Decimal cross-check vs our float64 for n15new / n18new
    for label, w3block, indep in [
        ("n15new", dv["factors"]["n15new"]["metrics_decimal"], my_factors["n15new"]),
        ("n18new", dv["n18new"]["metrics_decimal"], my_products["n18_new_n15new_plus_line"]),
    ]:
        for ck, ik in [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full"), ("HminusL", "HminusL")]:
            d = float(w3block[ck]) - indep[ik]
            check(f"w3.decimal_vs_our_float.{label}.{ck}", abs(d) <= 1e-12,
                  {"w3_decimal": str(w3block[ck])[:40], "our_float": indep[ik], "delta": d})

# w3 final JSON claims if any exist beyond the log
w3_final_json = []
for fp in sorted(w3out.glob("*.json")):
    try:
        d = load(fp)
        w3_final_json.append({"file": fp.name, "keys": list(d.keys())[:20]})
    except Exception as e:  # noqa: BLE001
        w3_final_json.append({"file": fp.name, "error": str(e)[:120]})

notes_w3 = {
    "snapshot_files": w3_files,
    "log_parsed_records": len(w3_parsed),
    "final_json_files": w3_final_json,
    "final_verification_json_present": w3_ver is not None,
    "status_note": "w3 log parsed for rank/D/hitbad/Rphi/R2/RJ/Rfull lines present at snapshot; final w3 JSON deliverables "
                   + ("present: " + str([x['file'] for x in w3_final_json]) if w3_final_json else "NOT present at snapshot (w3 search still running)."),
}
NOTES.append({"w3": notes_w3})

report = {
    "harness": "c7-e-w5 Phase-66 audit #3: cross-check w1/w2(/w3) claims vs independent values + factor definitions",
    "member": "c7-e-w5", "phase": 66,
    "snapshot_time_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "w1_output_files": w1_files, "w2_output_files": w2_files, "w3_output_files": w3_files,
    "w1_direct_3p18": w1_direct,
    "w1_verdicts": w1["comparisons"],
    "w2_verdicts": cmp2,
    "w3_log_records": w3_parsed,
    "w3_final_verification_json": w3_ver,
    "k6min_representative": mono,
    "w1_n6min_matrix_info": w1_n6min_matrix_info,
    "max_abs_scalar_delta_peer_vs_independent": max_delta,
    "notes": NOTES,
    "checks": CHECKS,
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "wall_seconds": round(time.time() - T0, 2),
}
with open(OUT / "ptc_phase66_peers_audit.json", "w", encoding="utf-8") as f:
    json.dump(report, f, indent=2)
n_fail = sum(1 for c in CHECKS if not c["pass"])
print(f"w3 parsed log records: {len(w3_parsed)}; w1 direct 3^18 files: {w1_direct is not None}")
print(f"max abs scalar delta peer vs independent: {max_delta}")
print(f"STATUS {report['status']} checks {len(CHECKS)} fails {n_fail} wall {report['wall_seconds']}s")
for c in CHECKS:
    if not c["pass"]:
        print("FAIL", c["id"], c["detail"])
