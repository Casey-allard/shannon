#!/usr/bin/env python3
"""Phase 69 c7-e-w3: independent exact verification of the two Pod-E baseline records.

Records (Phase 67 final):
  n15 D563 rank5 pivots [0,1,2,5,9]  RREF K15 (brief rows)
  n18 D1689 rank6 pivots [0,1,2,5,9,15] K18 = K15 (+) line(1,2,3) (brief/w2 best_known)

Everything is computed from scratch with own_lib.py (own GF(7), brute hitting,
MITM/DP/full-scan D, float trie, Decimal-80 trie).  No other member's evaluator
is imported.  The n18 rows are also cross-checked against the read-only Phase-67
w2 best_known.json.
"""
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)

K15_ROWS = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
K18_ROWS = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3],
]
K15 = np.array(K15_ROWS, dtype=np.int64)
K18 = np.array(K18_ROWS, dtype=np.int64)
KLINE = np.array([[1, 2, 3]], dtype=np.int64)

# Brief-recorded values to compare against (Phase-69 brief, lines 7-8).
RECORDED = {
    "n15": {
        "rank": 5, "pivots": [0, 1, 2, 5, 9], "D": 563,
        "R_phi_float": 0.6874849560509868,
        "R_phi_decimal_prefix": "0.68748495605098631939",
        "R2": 0.42503544806341464,
        "RJ": 0.30796384157479,
        "Rfull": -0.2749749750577495,
        "HminusL": 1.4701731768522612,
        "Ea": 5.228641366336081,
        "target": 3.0789513795739736,
    },
    "n18": {
        "rank": 6, "pivots": [0, 1, 2, 5, 9, 15], "D": 1689,
        "R_phi_float": 0.8399756190046381,
        "R_phi_decimal_prefix": "0.83997561900463664342",
        "R2": 0.5062866591520687,
        "RJ": 0.3892150526634497,
        "Rfull": -0.19372376396909718,
        "HminusL": 1.764207812222712,
        "Ea": 5.992889329447282,
        "target": 3.528988426579691,
    },
}

checks = []


def chk(name, cond, detail=None):
    checks.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL:", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=50):
    return format(x, "." + str(digits) + "g")


def verify_one(tag, K, rec, full_scan=False, do_dp=True):
    te = time.time()
    res = {"n": int(K.shape[1]), "r": int(K.shape[0])}
    R, piv = L.rref_gf7(K)
    res["is_rref"] = bool(np.array_equal(np.asarray(K, dtype=np.int64) % 7, R))
    res["pivots"] = [int(p) for p in piv]
    res["rank"] = len(piv)
    chk(tag + "_rref_canonical", res["is_rref"])
    chk(tag + "_rank", len(piv) == rec["rank"], len(piv))
    chk(tag + "_pivots", res["pivots"] == rec["pivots"], res["pivots"])
    # independent rank via nonzero rows of RREF and via random coefficient kernel? RREF suffices
    # plus: every pivot column is a unit vector
    unit_ok = all(R[i, p] == 1 and int(np.count_nonzero(R[:, p])) == 1 for i, p in enumerate(piv))
    chk(tag + "_rref_unit_pivots", unit_ok)

    # ---- hitting: brute force over all nonzero codewords ----
    t0 = time.time()
    hit = L.hitting_brute(K)
    t_hit = time.time() - t0
    res["hitting_brute"] = {k: v for k, v in hit.items() if k not in ("hit_hist", "codeword_weight_hist")}
    res["hitting_brute"]["hit_hist"] = hit["hit_hist"]
    res["hitting_brute"]["codeword_weight_hist"] = hit["codeword_weight_hist"]
    chk(tag + "_hitting_nonzero_count", hit["n_nonzero_codewords"] == 7 ** rec["rank"] - 1,
        hit["n_nonzero_codewords"])
    chk(tag + "_hitting_bad0", hit["bad"] == 0, hit["bad"])
    chk(tag + "_hitting_min_hits_ge_1", hit["hit_min"] >= 1, hit["hit_min"])
    t0 = time.time()
    proj = L.hitting_projective(K)
    t_proj = time.time() - t0
    res["hitting_projective"] = proj
    res["hitting_projective_secs"] = t_proj
    chk(tag + "_projective_equiv", proj["equivalence_hitting_iff_all_lines_cover_3_classes"])
    chk(tag + "_projective_matches_brute", proj["formula_matches_brute_per_line"]
        and proj["bad_multiples_formula_sum"] == 0)
    chk(tag + "_projective_line_count", proj["n_lines"] == (7 ** rec["rank"] - 1) // 6)
    res["hitting_secs"] = t_hit

    # ---- D via MITM ----
    t0 = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    t_mitm = time.time() - t0
    res["D_mitm_size"] = int(D.shape[0])
    res["mitm_secs"] = t_mitm
    res["D_weight_hist"] = L.weight_hist(wt, K.shape[1])
    chk(tag + "_D_size", D.shape[0] == rec["D"], int(D.shape[0]))
    chk(tag + "_D_kernel", not np.any((D.astype(np.int64) @ K.T) % 7))
    # weights agree with row support
    chk(tag + "_D_weights", np.array_equal(np.count_nonzero(D, axis=1), wt))
    # D closed under negation and contains 0
    DD = set(map(tuple, D.tolist()))
    chk(tag + "_D_has_zero", tuple([0] * K.shape[1]) in DD)
    chk(tag + "_D_negation_closed", all(tuple(-x for x in d) in DD for d in DD))
    chk(tag + "_D_no_duplicates", len(DD) == D.shape[0])
    res["D_negation_closed"] = True
    # parity: each d weight in {0,3,...}? not needed.

    # ---- D via syndrome DP ----
    if do_dp:
        t0 = time.time()
        hist = L.dp_D_hist(K)
        t_dp = time.time() - t0
        res["dp_secs"] = t_dp
        res["D_dp_total"] = int(hist.sum())
        res["D_dp_weight_hist"] = {int(i): int(c) for i, c in enumerate(hist) if c}
        chk(tag + "_D_dp_total", int(hist.sum()) == rec["D"], int(hist.sum()))
        chk(tag + "_D_dp_hist_equals_mitm", res["D_dp_weight_hist"] == res["D_weight_hist"])

    # ---- D via full 3^n scan (n15) ----
    if full_scan:
        t0 = time.time()
        Dfull = L.full_scan_D(K, chunk=400000)
        t_fs = time.time() - t0
        res["full_scan_secs"] = t_fs
        res["D_full_scan_size"] = int(Dfull.shape[0])
        chk(tag + "_D_full_scan_size", Dfull.shape[0] == rec["D"], int(Dfull.shape[0]))
        same = L.set_equal_rows(D, Dfull)
        res["D_full_scan_set_equals_mitm"] = bool(same)
        chk(tag + "_D_full_scan_set_equals_mitm", same)
        res["full_scan_weight_hist"] = L.weight_hist(np.count_nonzero(Dfull, axis=1), K.shape[1])
        chk(tag + "_D_full_scan_hist_equals_mitm",
            res["full_scan_weight_hist"] == res["D_weight_hist"])

    # ---- float trie ----
    t0 = time.time()
    tf = L.trie_float(D)
    t_tf = time.time() - t0
    res["trie_float_secs"] = t_tf
    res["trie_float"] = {k: tf[k] for k in ("D_size", "n", "Z", "Ea", "target", "C_full",
                                           "R2", "R_phi", "R_J", "R_full", "HminusL")}
    res["trie_float_levels"] = {k: tf[k] for k in ("EC", "EL_levels", "Ephi_levels",
                                                  "EH_levels", "nodes")}

    # ---- Decimal-80 trie ----
    t0 = time.time()
    td = L.trie_decimal(D, prec=80)
    t_td = time.time() - t0
    res["trie_decimal_secs"] = t_td
    res["trie_decimal"] = {
        "Z": dstr(td["Z"]), "Ea": dstr(td["Ea"]), "target": dstr(td["target"]),
        "C_full": dstr(td["C_full"]), "R2": dstr(td["R2"]),
        "R_phi": dstr(td["R_phi"]), "R_J": dstr(td["R_J"]),
        "R_full": dstr(td["R_full"]), "HminusL": dstr(td["HminusL"]),
        "D_size": td["D_size"], "n": td["n"],
    }
    res["trie_decimal_levels"] = {
        "EC": [dstr(x) for x in td["EC"]],
        "Ephi_levels": [dstr(x) for x in td["Ephi_levels"]],
        "EL_levels": [dstr(x) for x in td["EL_levels"]],
        "EH_levels": [dstr(x) for x in td["EH_levels"]],
    }

    # ---- compare to brief recorded ----
    comp = {}
    for key, dec_key in [("R_phi", "R_phi"), ("R2", "R2"), ("RJ", "R_J"),
                         ("Rfull", "R_full"), ("HminusL", "HminusL"),
                         ("Ea", "Ea"), ("target", "target")]:
        rec_float = rec["R_phi_float"] if key == "R_phi" else rec[key]
        f = td[dec_key]
        diff = abs(float(f) - rec_float)
        comp[key] = {"computed_float": float(f), "recorded_float": rec_float,
                     "abs_diff": diff}
        chk(tag + "_match_" + key, diff < 1e-13, diff)
    # Decimal prefix match for R_phi
    pref = Decimal(rec["R_phi_decimal_prefix"])
    dphi = abs(td["R_phi"] - pref)
    comp["R_phi_decimal_prefix_abs_diff"] = dstr(dphi)
    chk(tag + "_Rphi_decimal_prefix", dphi < Decimal("1e-19"), dstr(dphi))
    res["comparison_to_brief"] = comp

    # ---- internal cross checks ----
    # Gibbs: H - L = ln Z exactly
    lnZ = td["Z"].ln()
    gibbs = abs(td["HminusL"] - lnZ)
    res["gibbs_residual"] = dstr(gibbs)
    chk(tag + "_gibbs_HminusL_eq_lnZ", gibbs < Decimal("1e-70"), dstr(gibbs))
    # float vs decimal
    fd = {}
    for key in ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"):
        fd[key] = abs(float(td[key]) - tf[key])
    res["decimal_vs_float_absdiff"] = fd
    chk(tag + "_decimal_float_agree", max(fd.values()) < 1e-12, max(fd.values()))
    # proven inequality chain Rphi >= R2 >= RJ and R2 <= HminusL etc
    rphi, r2, rj, rf, hl, tg = (td["R_phi"], td["R2"], td["R_J"], td["R_full"],
                               td["HminusL"], td["target"])
    Z = td["Z"]
    mD = Decimal(td["D_size"])
    ineq = {
        "Rphi>=R2": rphi >= r2, "R2>=RJ": r2 >= rj,
        "R2<=HminusL": r2 <= hl, "Rphi<=HminusL": rphi <= hl,
        "Rphi<=n*ln7-target": rphi <= Decimal(td["n"]) * Decimal(7).ln() - tg,
        "Rphi>=-target": rphi >= -tg, "R2>=-target": r2 >= -tg,
        "RJ>=-target": rj >= -tg, "Rfull>=-target": rf >= -tg,
        "Rfull<=lnD-target": rf <= mD.ln() - tg,
        "Rphi>0": rphi > 0, "R2>0": r2 > 0,
        "HminusL<=lnD": hl <= mD.ln(),
    }
    res["proven_inequalities"] = {k: bool(v) for k, v in ineq.items()}
    chk(tag + "_proven_inequalities", all(ineq.values()), [k for k, v in ineq.items() if not v])
    res["margins"] = {
        "Rphi_minus_R2": dstr(rphi - r2),
        "R2_minus_RJ": dstr(r2 - rj),
        "Rphi_minus_Rfull": dstr(rphi - rf),
        "RJ_minus_Rfull": dstr(rj - rf),
        "HminusL_minus_Rphi": dstr(hl - rphi),
        "lnD_minus_HminusL": dstr(mD.ln() - hl),
        "Rphi_plus_target": dstr(rphi + tg),
    }
    res["secs"] = time.time() - te
    return res, D, wt, td


def main():
    t_all = time.time()
    out = {"phase": 69, "member": "c7-e-w3", "python": sys.version.split()[0],
           "note": "independent exact verification of Phase-67 final n15/n18 records; no new record claimed"}
    r15, D15, wt15, td15 = verify_one("n15", K15, RECORDED["n15"], full_scan=True)
    r18, D18, wt18, td18 = verify_one("n18", K18, RECORDED["n18"], full_scan=False)
    out["n15"] = r15
    out["n18"] = r18

    # ---- cross-file identity of n18 rows with Phase-67 w2 best_known.json ----
    best_path = os.path.normpath(os.path.join(
        HERE, "..", "..", "..", "..", "..", "phase67", "pod_e_entropy", "members",
        "c7-e-w2", "outputs", "best_known.json"))
    best_equal = None
    if os.path.exists(best_path):
        with open(best_path) as f:
            bk = json.load(f)
        best_equal = ({tuple(x) for x in bk["K"]} == {tuple(x) for x in K18_ROWS})
    out["n18_rows_match_phase67_w2_best_known"] = best_equal
    if best_equal is not None:
        chk("n18_rows_match_phase67_w2_best_known", best_equal)

    # ---- n18 = n15 (+) line(1,2,3) structural + additive law ----
    prod_block = L.block_diag_product(K15, KLINE)
    out["n18_equals_block_diag_K15_line"] = bool(np.array_equal(prod_block, K18))
    chk("n18_equals_block_diag_K15_line", np.array_equal(prod_block, K18))

    t0 = time.time()
    D3, wt3 = L.mitm_D(KLINE, return_weights=True)
    Dprod = L.cartesian_D(D15, D3)
    out["line3"] = {"D": int(D3.shape[0]), "D_rows": D3.tolist(),
                    "weights": wt3.tolist(), "trie_float": None, "trie_decimal": None}
    out["line3_D_expected"] = [[-1, -1, 1], [0, 0, 0], [1, 1, -1]]
    chk("line3_D_size3", D3.shape[0] == 3, int(D3.shape[0]))
    chk("line3_D_set", {tuple(x) for x in D3.tolist()} == {(-1, -1, 1), (0, 0, 0), (1, 1, -1)})
    out["n18_D_equals_D15_x_D3"] = bool(L.set_equal_rows(D18, Dprod))
    chk("n18_D_equals_D15_x_D3", out["n18_D_equals_D15_x_D3"])
    cw = np.add.outer(wt15, wt3).reshape(-1)
    # cartesian_D orders (d1 repeated, d2 tiled): weights add outer
    chk("n18_weights_equal_convolution", np.array_equal(np.count_nonzero(Dprod, axis=1), cw),
        int(len(cw)))
    out["n18_D_product_secs"] = time.time() - t0

    tf3 = L.trie_float(D3)
    td3 = L.trie_decimal(D3, prec=80)
    out["line3"]["trie_float"] = {k: tf3[k] for k in ("Z", "Ea", "target", "C_full",
                                                     "R2", "R_phi", "R_J", "R_full", "HminusL")}
    out["line3"]["trie_decimal"] = {
        "Z": dstr(td3["Z"]), "Ea": dstr(td3["Ea"]), "target": dstr(td3["target"]),
        "C_full": dstr(td3["C_full"]), "R2": dstr(td3["R2"]),
        "R_phi": dstr(td3["R_phi"]), "R_J": dstr(td3["R_J"]),
        "R_full": dstr(td3["R_full"]), "HminusL": dstr(td3["HminusL"]),
    }
    # additive decomposition
    add = {}
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"):
        diff = td18[key] - (td15[key] + td3[key])
        add[key] = {"n18": dstr(td18[key]), "n15_plus_line": dstr(td15[key] + td3[key]),
                    "diff": dstr(diff)}
        chk("additivity_" + key, abs(diff) < Decimal("1e-70"), dstr(diff))
    add["Z_product"] = {"n18": dstr(td18["Z"]),
                        "n15_times_line": dstr(td15["Z"] * td3["Z"]),
                        "diff": dstr(td18["Z"] - td15["Z"] * td3["Z"])}
    chk("additivity_Z_product", abs(td18["Z"] - td15["Z"] * td3["Z"]) < Decimal("1e-70"))
    add["Cfull_product"] = {"n18": dstr(td18["C_full"]),
                            "n15_times_line": dstr(td15["C_full"] * td3["C_full"]),
                            "diff": dstr(td18["C_full"] - td15["C_full"] * td3["C_full"])}
    chk("additivity_Cfull_product", abs(td18["C_full"] - td15["C_full"] * td3["C_full"]) < Decimal("1e-70"))
    out["additivity_decimal80"] = add

    # hitting additivity: bad(K18) = (bad15+1)(bad3+1)-1 = 0
    h3 = L.hitting_brute(KLINE)
    out["line3"]["hitting_bad"] = h3["bad"]
    out["line3"]["hitting_nonzero"] = h3["n_nonzero_codewords"]
    chk("line3_hitting_bad0", h3["bad"] == 0)

    # summary
    out["all_checks_ok"] = all(c["ok"] for c in checks)
    out["n_checks"] = len(checks)
    out["checks"] = checks
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "01_verify_records.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({
        "all_checks_ok": out["all_checks_ok"], "n_checks": out["n_checks"],
        "n15": {k: out["n15"]["trie_decimal"][k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")},
        "n18": {k: out["n18"]["trie_decimal"][k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")},
        "line3": out["line3"]["trie_decimal"],
        "n18_equals_block_diag": out["n18_equals_block_diag_K15_line"],
        "secs_total": round(out["secs_total"], 2),
    }, indent=1))
    if not out["all_checks_ok"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
