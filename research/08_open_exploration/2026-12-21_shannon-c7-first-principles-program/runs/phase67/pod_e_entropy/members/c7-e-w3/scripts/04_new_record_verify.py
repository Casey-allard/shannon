#!/usr/bin/env python3
"""Phase 67 c7-e-w3, script 04: exact verification of the improving
column-shear candidate found by the script-03 neighborhood survey.

Candidate (n15): RREF K15 with the generator column operation
    col_0 <- col_0 + 5 col_7   (mod 7)
(equivalently col_0 <- col_0 + col_13, because col_13 = 5 col_7 in K15),
followed by RREF.  n18 candidate = new n15 (+) line (1,2,3).

Everything below is verified from scratch: rank/pivots, brute hitting,
projective-line equivalence, codeword weight enumerator, D by MITM, DP and
full 3^15 scan (n15) / product theorem (n18), Decimal-80 metrics, float
cross-check, additivity, all improving shears enumerated and distinct row
spaces counted, optional external evaluator cross-check, and a quick order
search on the new code.  Finite candidate only: no global/Theta claim.
"""
import itertools
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import own_lib as L  # noqa: E402

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
LOGLINES = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGLINES.append(s)


K15 = np.array([
    [1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0],
], dtype=np.int64)
LINE = np.array([[1, 2, 3]], dtype=np.int64)
OLD_RPHI_N15 = Decimal("0.70194617290368315341440171601832602847061828089471")
OLD_RPHI_N18 = Decimal("0.85443683585733347744852189701104919037086477468902")
OLD_R2_N15 = Decimal("0.42917146275873177020786249482052280942084061052943")
OLD_R2_N18 = Decimal("0.51042267384738475244697408638591282701900070802470")


def dec_json(x, digits=60):
    return format(x, "." + str(digits) + "g") if isinstance(x, Decimal) else x


def metrics_block(dec, flt):
    keys = ["Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]
    return {k: {"decimal": dec_json(dec[k]), "float": float(flt[k]),
                "decimal_minus_float": float(dec[k]) - float(flt[k])} for k in keys}


def verify_code(K, label, n, r, full_scan=False, coeffs=None):
    """Full independent verification of one code; returns dict."""
    out = {"label": label}
    R, piv = L.rref_gf7(K)
    isr, _ = L.is_rref(K)
    out["rank"] = len(piv)
    out["pivots"] = piv
    out["input_is_rref"] = bool(isr)
    out["rows"] = [list(map(int, row)) for row in K]
    out["rref_rows"] = [list(map(int, row)) for row in R]
    assert len(piv) == r
    if coeffs is None:
        coeffs = L.coefficient_vectors(r)
    t = time.time()
    hb = L.hitting_brute(K, coeffs)
    hp = L.hitting_projective(K, coeffs)
    out["hitting_brute"] = hb
    out["hitting_projective"] = hp
    out["hitting_wall"] = round(time.time() - t, 3)
    t = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    t_mitm = time.time() - t
    t = time.time()
    hist = L.dp_D_hist(K)
    t_dp = time.time() - t
    out["D_mitm"] = {"size": int(len(D)), "weight_hist": L.weight_hist(wt, n),
                     "wall": round(t_mitm, 4),
                     "all_rows_in_kernel": bool(not np.any((D.astype(np.int64) @ K.T) % 7)),
                     "negation_closed": bool(L.set_equal_rows(D, -D))}
    out["D_dp"] = {"size": int(hist.sum()), "weight_hist": [int(x) for x in hist],
                   "matches_mitm": bool(np.array_equal(hist, np.bincount(wt, minlength=n + 1))),
                   "wall": round(t_dp, 4)}
    if full_scan:
        t = time.time()
        Df = L.full_scan_D(K, chunk=500000)
        out["D_full_scan"] = {"size": int(len(Df)),
                              "equals_mitm": bool(np.array_equal(L.row_keys_int(Df), L.row_keys_int(D))),
                              "wall": round(time.time() - t, 3)}
    dec = L.trie_decimal(D, prec=80)
    flt = L.trie_float(D)
    out["metrics"] = metrics_block(dec, flt)
    out["EC_levels"] = [format(x, ".20g") for x in dec["EC"]]
    out["EC_exactly_one_levels"] = [i for i, x in enumerate(dec["EC"]) if x == Decimal(1)]
    out["D_span_rank"] = L.rank_gf7(D.astype(np.int64), n)
    out["dual_dim"] = n - r
    out["_dec"] = dec
    out["_flt"] = flt
    out["_D"] = D
    out["_wt"] = wt
    return out


def main():
    t_all = time.time()
    out = {"member": "c7-e-w3", "phase": 67, "script": "04_new_record_verify.py"}
    assertions = {}

    shear_j, shear_k, shear_lam = 0, 7, 5
    K15_raw = K15.copy()
    K15_raw[:, shear_j] = (K15_raw[:, shear_j] + shear_lam * K15_raw[:, shear_k]) % 7
    K15_new, piv_new = L.rref_gf7(K15_raw)
    K18_new = L.block_diag_product(K15_new, LINE)
    out["candidate_definition"] = {
        "old_n15_rref_rows": K15.tolist(),
        "shear": {"column_target": shear_j, "column_source": shear_k, "lambda": shear_lam,
                  "formula": "col_target <- col_target + lambda*col_source (mod 7)"},
        "raw_n15_after_shear": K15_raw.tolist(),
        "new_n15_rref_rows": K15_new.tolist(),
        "new_n18_rows": K18_new.tolist(),
        "equivalent_representation":
            "col_13 = 5*col_7 in old K15, so the same result is obtained by "
            "col_0 <- col_0 + col_13",
    }
    log("candidate new n15 RREF rows:", K15_new.tolist())

    # ---- verify new n15 ----------------------------------------------------
    v15 = verify_code(K15_new, "n15_new", 15, 5, full_scan=True)
    assertions["n15new_rank5_pivots_01245"] = bool(
        v15["rank"] == 5 and v15["pivots"] == [0, 1, 2, 4, 5] and v15["input_is_rref"])
    assertions["n15new_hitting_bad0_of_16806"] = bool(
        v15["hitting_brute"]["bad"] == 0
        and v15["hitting_brute"]["n_nonzero_codewords"] == 16806)
    assertions["n15new_projective_equiv"] = bool(
        v15["hitting_projective"]["lines_missing_a_class"] == 0
        and v15["hitting_projective"]["formula_matches_brute_per_line"])
    assertions["n15new_D547_mitm_dp_fullscan"] = bool(
        v15["D_mitm"]["size"] == 547 and v15["D_dp"]["size"] == 547
        and v15["D_dp"]["matches_mitm"] and v15.get("D_full_scan", {}).get("equals_mitm", False))
    assertions["n15new_hierarchy"] = bool(
        v15["_dec"]["R_phi"] > v15["_dec"]["R2"] > v15["_dec"]["R_J"] > v15["_dec"]["R_full"]
        and v15["_dec"]["HminusL"] > v15["_dec"]["R_phi"] > 0)
    assertions["n15new_HminusL_equals_lnZ"] = bool(
        abs(v15["_dec"]["HminusL"] - v15["_dec"]["Z"].ln()) < Decimal("1e-70"))
    assertions["n15new_below_old_record_exact"] = bool(v15["_dec"]["R_phi"] < OLD_RPHI_N15)

    # ---- verify new n18 = new n15 (+) line --------------------------------
    v18 = verify_code(K18_new, "n18_new", 18, 6, full_scan=False)
    D3, wt3 = L.mitm_D(LINE, return_weights=True)
    cart = L.cartesian_D(v15["_D"], D3)
    conv = np.convolve(np.bincount(v15["_wt"], minlength=16), np.bincount(wt3, minlength=4))
    assertions["n18new_rank6_pivots_01245_15"] = bool(
        v18["rank"] == 6 and v18["pivots"] == [0, 1, 2, 4, 5, 15] and v18["input_is_rref"])
    assertions["n18new_hitting_bad0_of_117648"] = bool(
        v18["hitting_brute"]["bad"] == 0
        and v18["hitting_brute"]["n_nonzero_codewords"] == 117648)
    assertions["n18new_projective_equiv"] = bool(
        v18["hitting_projective"]["lines_missing_a_class"] == 0
        and v18["hitting_projective"]["formula_matches_brute_per_line"])
    assertions["n18new_D1641_product_exact"] = bool(
        v18["D_mitm"]["size"] == 1641 and v18["D_dp"]["size"] == 1641
        and v18["D_dp"]["matches_mitm"]
        and np.array_equal(L.row_keys_int(cart), L.row_keys_int(v18["_D"]))
        and np.array_equal(conv, np.bincount(v18["_wt"], minlength=19)))
    assertions["n18new_hierarchy"] = bool(
        v18["_dec"]["R_phi"] > v18["_dec"]["R2"] > v18["_dec"]["R_J"] > v18["_dec"]["R_full"]
        and v18["_dec"]["HminusL"] > v18["_dec"]["R_phi"] > 0)

    # product additivity decimal
    dec3 = L.trie_decimal(D3, prec=80)
    add = {}
    for k in ["Z", "C_full"]:
        add[k] = format(v18["_dec"][k] - v15["_dec"][k] * dec3[k], ".8e")
    for k in ["Ea", "target", "R2", "R_phi", "R_J", "R_full", "HminusL"]:
        add[k] = format(v18["_dec"][k] - (v15["_dec"][k] + dec3[k]), ".8e")
    assertions["n18new_additivity_decimal_1e-70"] = bool(all(
        abs(v18["_dec"][k] - (v15["_dec"][k] + dec3[k])) < Decimal("1e-70")
        for k in ["Ea", "target", "R2", "R_phi", "R_J", "R_full", "HminusL"]
    ) and abs(v18["_dec"]["Z"] - v15["_dec"]["Z"] * dec3["Z"]) < Decimal("1e-70"))

    # comparisons
    out["comparison_to_old_records"] = {
        "n15": {
            "old_exact_Rphi": str(OLD_RPHI_N15),
            "new_exact_Rphi": dec_json(v15["_dec"]["R_phi"], 60),
            "delta_Rphi_decimal": format(v15["_dec"]["R_phi"] - OLD_RPHI_N15, ".25e"),
            "delta_Rphi_float": float(v15["_dec"]["R_phi"] - OLD_RPHI_N15),
            "relative_improvement_percent": float((OLD_RPHI_N15 - v15["_dec"]["R_phi"])
                                                  / OLD_RPHI_N15 * 100),
            "old_exact_R2": str(OLD_R2_N15),
            "new_exact_R2": dec_json(v15["_dec"]["R2"], 60),
            "delta_R2": format(v15["_dec"]["R2"] - OLD_R2_N15, ".20e"),
            "old_D": 539, "new_D": v15["D_mitm"]["size"],
        },
        "n18": {
            "old_exact_Rphi": str(OLD_RPHI_N18),
            "new_exact_Rphi": dec_json(v18["_dec"]["R_phi"], 60),
            "delta_Rphi_decimal": format(v18["_dec"]["R_phi"] - OLD_RPHI_N18, ".25e"),
            "delta_Rphi_float": float(v18["_dec"]["R_phi"] - OLD_RPHI_N18),
            "relative_improvement_percent": float((OLD_RPHI_N18 - v18["_dec"]["R_phi"])
                                                  / OLD_RPHI_N18 * 100),
            "old_exact_R2": str(OLD_R2_N18),
            "new_exact_R2": dec_json(v18["_dec"]["R2"], 60),
            "delta_R2": format(v18["_dec"]["R2"] - OLD_R2_N18, ".20e"),
            "old_D": 1617, "new_D": v18["D_mitm"]["size"],
        },
        "note": "new Rphi is lower for both n15 and n18; new R2 is slightly higher (worse) "
                "than the old record; finite tested candidates only, no new n15/n18 optimum claim.",
    }

    # ---- enumerate all improving shears around old n15 and unique row spaces ----
    t = time.time()
    base_key, _ = L.rref_key(K15)
    coeffs5 = L.coefficient_vectors(5)
    rng = np.random.default_rng(67304)
    row_cache = {}
    below = []
    seen_keys = {}
    total = 0
    for j in range(15):
        for k in range(15):
            if j == k:
                continue
            for lam in range(1, 7):
                total += 1
                K2 = K15.copy()
                K2[:, j] = (K2[:, j] + lam * K2[:, k]) % 7
                key, piv = L.rref_key(K2)
                if len(piv) != 5 or key == base_key:
                    continue
                Kr = np.array(key, dtype=np.int64)
                if key not in row_cache:
                    hit = L.hitting_brute(Kr, coeffs5)["bad"] == 0
                    if not hit:
                        row_cache[key] = None
                    else:
                        D, wt = L.mitm_D(Kr, return_weights=True)
                        f = L.trie_float(D)
                        row_cache[key] = f
                f = row_cache[key]
                if f is None:
                    continue
                seen_keys[key] = f
                if f["R_phi"] < 0.7019461729036824 - 1e-12:
                    below.append({"j": j, "k": k, "lam": lam, "R_phi": f["R_phi"],
                                  "R2": f["R2"], "R_J": f["R_J"], "R_full": f["R_full"],
                                  "D_size": int(f["D_size"])})
    below_sorted = sorted(below, key=lambda x: x["R_phi"])
    # distinct row spaces among below-baseline shears
    distinct = {}
    for entry in below_sorted:
        j, k, lam = entry["j"], entry["k"], entry["lam"]
        K2 = K15.copy()
        K2[:, j] = (K2[:, j] + lam * K2[:, k]) % 7
        key, piv = L.rref_key(K2)
        distinct.setdefault(key, {"R_phi": entry["R_phi"], "R2": entry["R2"],
                                  "R_J": entry["R_J"], "R_full": entry["R_full"],
                                  "D_size": entry["D_size"],
                                  "moves": []})
        distinct[key]["moves"].append([j, k, lam])
    # list all distinct below-baseline row spaces sorted by R_phi
    dist_list = []
    for key, info in sorted(distinct.items(), key=lambda kv: kv[1]["R_phi"]):
        dist_list.append({
            "R_phi_float": info["R_phi"], "R2": info["R2"], "R_J": info["R_J"],
            "R_full": info["R_full"], "D_size": info["D_size"],
            "moves": info["moves"],
            "rref_rows": [list(map(int, row)) for row in key],
        })
    out["shear_neighborhood_old_n15"] = {
        "total_shears": total,
        "below_old_baseline": len(below),
        "distinct_row_spaces_below_old_baseline": len(dist_list),
        "distinct_row_spaces_all_shears": len(seen_keys),
        "distinct_below_sorted": dist_list,
        "wall": round(time.time() - t, 2),
    }
    assertions["n15_shear_below_count_24_distinct"] = bool(len(below) == 24 and len(dist_list) >= 1)
    assertions["n15_candidate_is_best_shear"] = bool(
        abs(v15["_flt"]["R_phi"] - dist_list[0]["R_phi_float"]) < 1e-12)

    # ---- optional external evaluator cross-check (phase65 w1 n15eval.py) -----
    ext = {}
    try:
        ext_dir = HERE.parents[4] / "phase65" / "pod_e_entropy" / "members" / "c7-e-w1" / "scripts"
        if ext_dir.exists():
            sys.path.insert(0, str(ext_dir))
            import n15eval as E  # noqa: E402
            key = E.rref_key(K15_new.tolist(), 15, 5)
            ev = E.Evaluator()
            r_ext = ev.eval_key(key, want_levels=False)
            ext = {
                "evaluator": "phase65/pod_e_entropy/members/c7-e-w1/scripts/n15eval.py",
                "D_size": int(r_ext["D_size"]),
                "R_phi": r_ext["R_phi"], "R2": r_ext["R2"], "R_J": r_ext["R_J"],
                "R_full": r_ext["R_full"], "HminusL": r_ext["HminusL"],
                "Z": r_ext["Z"], "Ea": r_ext["Ea"], "target": r_ext["target"],
                "C_full": r_ext["C_full"],
                "bad_count_n15": int(E.bad_count(K15_new.tolist())),
                "matches_own_D_size": bool(r_ext["D_size"] == 547),
                "R_phi_float_diff_vs_own": r_ext["R_phi"] - v15["_flt"]["R_phi"],
            }
            assertions["external_phase65_w1_evaluator_agrees"] = bool(
                r_ext["D_size"] == 547 and abs(r_ext["R_phi"] - v15["_flt"]["R_phi"]) < 1e-12
                and E.bad_count(K15_new.tolist()) == 0)
    except Exception as e:  # keep self-contained
        ext = {"skipped_or_failed": repr(e)}
    out["external_cross_check"] = ext

    # ---- quick order search on the new n15 code ---------------------------
    t = time.time()
    Dn = v15["_D"]
    base_rphi_new = v15["_flt"]["R_phi"]
    base_order = list(range(15))
    adj = []
    for i in range(14):
        o = list(range(15))
        o[i], o[i + 1] = o[i + 1], o[i]
        r = L.trie_float(Dn, order=o)
        adj.append({"swap": [i, i + 1], "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"]})
    trans = []
    for i in range(15):
        for j in range(i + 1, 15):
            o = list(range(15))
            o[i], o[j] = o[j], o[i]
            r = L.trie_float(Dn, order=o)
            trans.append({"swap": [i, j], "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"]})
    best_order = base_order
    best_val = base_rphi_new
    rand_vals = []
    for _ in range(500):
        o = rng.permutation(15).tolist()
        r = L.trie_float(Dn, order=o)
        rand_vals.append(r["R_phi"])
        if r["R_phi"] < best_val:
            best_val = r["R_phi"]
            best_order = o
    # greedy adjacent-swap hill climb from identity
    order = list(base_order)
    cur = base_rphi_new
    steps = 0
    while steps < 30:
        best_local = cur
        best_move = None
        for i in range(14):
            o2 = list(order)
            o2[i], o2[i + 1] = o2[i + 1], o2[i]
            v = L.trie_float(Dn, order=o2)["R_phi"]
            if v < best_local - 1e-15:
                best_local = v
                best_move = i
        if best_move is None:
            break
        order[best_move], order[best_move + 1] = order[best_move + 1], order[best_move]
        cur = best_local
        steps += 1
    if cur < best_val:
        best_val = cur
        best_order = order
    order_res = {
        "baseline_R_phi_float": base_rphi_new,
        "adjacent_min": min(x["R_phi"] for x in adj),
        "adjacent_max": max(x["R_phi"] for x in adj),
        "adjacent_below_baseline": int(sum(1 for x in adj if x["R_phi"] < base_rphi_new - 1e-12)),
        "transposition_min": min(x["R_phi"] for x in trans),
        "transposition_max": max(x["R_phi"] for x in trans),
        "transposition_below_baseline": int(sum(1 for x in trans
                                                  if x["R_phi"] < base_rphi_new - 1e-12)),
        "random_500_min": min(rand_vals), "random_500_median": sorted(rand_vals)[250],
        "greedy_adjacent_order": order, "greedy_adjacent_R_phi": cur,
        "greedy_adjacent_steps": steps,
        "best_order": best_order, "best_R_phi_float": best_val,
        "wall": round(time.time() - t, 2),
    }
    dec_best = L.trie_decimal(Dn, order=best_order, prec=80)
    order_res["best_R_phi_decimal"] = dec_json(dec_best["R_phi"], 60)
    order_res["best_genuinely_below_candidate_decimal"] = bool(
        dec_best["R_phi"] < v15["_dec"]["R_phi"] - Decimal("1e-45"))
    if order_res["best_genuinely_below_candidate_decimal"]:
        order_res["best_R2_decimal"] = dec_json(dec_best["R2"], 60)
        order_res["best_R_J_decimal"] = dec_json(dec_best["R_J"], 60)
    out["order_search_new_n15"] = order_res
    log("new n15 order: adj min", order_res["adjacent_min"], "below", order_res["adjacent_below_baseline"],
        "trans min", order_res["transposition_min"], "below", order_res["transposition_below_baseline"],
        "greedy", cur, "best", best_val, "best_order", best_order,
        "genuine below candidate", order_res["best_genuinely_below_candidate_decimal"])

    # n18 derived best order (if any) = best_order + line block; verify direct
    derived18_order = list(best_order) + [15, 16, 17]
    d18_ord = L.trie_float(v18["_D"], order=derived18_order)
    out["order_search_new_n18_derived"] = {
        "order": derived18_order,
        "R_phi_float": d18_ord["R_phi"],
        "sum_prediction_float": best_val + float(L.trie_float(D3)["R_phi"]),
        "prediction_error": d18_ord["R_phi"] - (best_val + float(L.trie_float(D3)["R_phi"])),
    }

    # clean internal Decimal/arrays for JSON
    for v in (v15, v18):
        for k in ("_dec", "_flt", "_D", "_wt"):
            v.pop(k, None)
    out["n15_new"] = v15
    out["n18_new"] = v18

    out["assertions"] = assertions
    out["all_assertions_true"] = bool(all(assertions.values()))
    out["n_assertions"] = len(assertions)
    out["wall_seconds"] = round(time.time() - t_all, 2)
    out["log"] = LOGLINES
    log("NEW n15 exact R_phi", dec_json(L.trie_decimal(L.mitm_D(K15_new, return_weights=True)[0],
                                                         prec=80)["R_phi"], 50))
    log("assertions", sum(assertions.values()), "/", len(assertions),
        "all_true", out["all_assertions_true"], "wall", out["wall_seconds"], "s")

    with open(OUT / "04_new_record.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    with open(OUT / "04_new_record.log", "w") as f:
        f.write("\n".join(LOGLINES) + "\n")
    if not out["all_assertions_true"]:
        failed = [k for k, v in assertions.items() if not v]
        raise SystemExit("FAILED assertions: %s" % failed)


if __name__ == "__main__":
    main()
