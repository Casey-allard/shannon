#!/usr/bin/env python3
"""c7-e-w5 Phase 75 independent PTC audit (own audit_lib.py + crosscheck.py).

Independent checks (no w1/w2/w3 search code imported):
  A. n21 D7633 record (Phase74 w2 FINAL): canonical RREF rank 7, pivots
     [0,1,2,3,4,5,13], exhaustive hitting over 7^7 words bad 0/823542,
     exact D by MITM at six splits, by nullspace enumeration over 3^14 free
     assignments, and by full-syndrome DP weight histogram over F7^7.
     float64 + Decimal70/80 trie + pure-Python recursive evaluator.
  B. n24 = n21 D7633 (+) line(1,2,3) product: rank 8, pivots
     [0,1,2,3,4,5,13,21], exhaustive hitting over all 7^8-1 = 5764800
     nonzero words, exact D by full 24-column MITM at splits 12/11/13,
     equals Cartesian product D21 x D3 as sets, independent nullspace
     enumeration over 3^16 = 43046721 free assignments, full-syndrome DP
     weight histogram over F7^8, D_valid.  float64 + Decimal70/80 trie +
     pure-Python recursive evaluator.  Exact additivity of R_phi,R2,R_J,
     R_full,H-L,Ea,target,Z,C_full across the two factors.
  C. Old n24 record (K18_D2069 (+) K6MIN, D22759) independently recomputed
     (MITM D + product check + trie metrics) and compared in Decimal70.

Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import crosscheck as xcheck  # noqa: E402

# ---------------------------------------------------------------------------
# Phase75 brief witness: current n21 record D7633 (Phase74 w2 FINAL)
# ---------------------------------------------------------------------------
K21_D7633 = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 4, 0, 2, 0, 1, 5, 0, 0, 0, 3, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 3, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 5, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 4, 3, 0, 4, 0, 0, 6, 0, 2, 0, 6, 0, 1],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 3, 0, 0],
]
LINE3 = [[1, 2, 3]]
K24_PRODUCT = al.blockdiag([K21_D7633, LINE3])
K18_OLD = al.K18_D2069
K6MIN_OLD = al.K6MIN
K24_OLD = al.blockdiag([K18_OLD, K6MIN_OLD])

NUM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
DEC_KEYS = NUM_KEYS + ["H", "lnZ"]

# Brief-stated float claims (PHASE75_BRIEF.md).
BRIEF = {
    "n21": {
        "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 4, 5, 13], "D": 7633,
        "bad": 0, "nonzero_words": 823542,
        "R_phi_lo": 0.9606797317418048, "R_phi_hi": 0.9606797317418057,
        "R_phi_decimal80": "0.9606797317418040396411121408238187008414296847184380401800204474696411",
        "R_phi_decimal70_w5": "0.960679731741804039641112140823818700841429684718438040180020447470052",
        "R2": 0.6198393001165323, "R_J": 0.43623425454101294,
        "R_full": -0.4941434901343822, "Ea": 7.539485984017253,
        "target": 4.43972136265206, "C_full": 0.01934003706397179,
        "Z": 7.832192218161073, "HminusL": 2.0582424475931653,
    },
    "line": {
        "n": 3, "rank": 1, "pivots": [0], "D": 3, "bad": 0, "nonzero_words": 6,
        "R_phi": 0.1524906629536505, "R2": 0.08125121108865302,
        "R_J": 0.08125121108865302, "R_full": 0.08125121108865302,
        "HminusL": 0.2940346353704522, "Z": 1.341830377654359,
    },
    "n24": {
        "n": 24, "rank": 8, "pivots": [0, 1, 2, 3, 4, 5, 13, 21],
        "D": 22899, "bad": 0, "nonzero_words": 5764800,
        "R_phi_lo": 1.1131703946948, "R_phi_hi": 1.113170394695,
        "R2": 0.7010905112051853, "R_J": 0.5174854656296651,
        "R_full": -0.4128922790457292, "HminusL": 2.3522770829636175,
        "Ea": 8.30373394712845, "target": 4.88975840965778,
        "C_full_brief_printed_estimate": 0.01136835,
        "C_full_brief_factor_C21": "0.01934003706397179",
        "C_full_brief_factor_C3": "0.5878471827791362",
        "Z": 10.50947344195660,
    },
    "old_n24": {
        "n": 24, "rank": 8, "pivots": [0, 1, 2, 3, 5, 9, 18, 19],
        "D": 22759, "bad": 0, "nonzero_words": 5764800,
        "R_phi_brief": 1.116996108001,
        "R_phi_decimal70": "1.116996108001386189917092215440440510720954257263294736839726795025941",
        "R2_decimal70": "0.692963146454534953992042759910214126804420939015882541122186682819878",
        "R_J_decimal70": "0.517441245521640401207222608616413869179175172938725870595268896249546",
        "R_full_decimal70": "-0.317963436156398116525530176110721667281780109611305434229560551326566",
        "HminusL_decimal70": "2.352277082963617528530513754971127902667771756353232859059556110235010",
        "Z_decimal70": "10.50947344195660018305304136868768907535843460067737604376126445834566",
        "Ea_decimal70": "8.130234981800392962332145696782028998844391649559822415054904669476732",
        "target_decimal70": "4.787591356837742190506420941124331591773515611406215307036299420190044",
        "C_full_decimal70": "0.01145157595248657615037154499143929385431844443729577865280608006805613",
    },
}


def dec_abs_diff(a, b) -> Decimal:
    getcontext().prec = 110
    da = a if isinstance(a, Decimal) else Decimal(str(a))
    db = b if isinstance(b, Decimal) else Decimal(str(b))
    return abs(da - db)


def chk_float(cc, name, claimed, computed, tol):
    d = abs(float(computed) - float(claimed))
    ok = bool(d <= tol)
    cc[name] = {"claimed": claimed, "computed": float(computed), "abs_diff": d,
                "tol": tol, "agree": ok}
    return ok


def factor_audit(name, K, claim, splits, do_nullspace, do_dp, do_hitting,
                 precs=(70, 80)):
    t0 = time.time()
    K = [[int(v) % al.P for v in row] for row in K]
    n = len(K[0])
    R, piv = al.rref_mod7(K)
    rec = {"name": name, "n": n, "K_input": K, "K_rref": R, "rank": len(R),
           "pivots": piv, "K_is_RREF": R == K}
    cc = {}
    ok = True
    print(f"\n[{name}] n={n} rank={len(R)} pivots={piv} K_is_RREF={rec['K_is_RREF']}", flush=True)

    # structural claims
    for key, got in (("n", n), ("rank", len(R)), ("pivots", piv),
                     ("K_is_RREF", rec["K_is_RREF"])):
        if key in claim:
            good = bool(got == claim[key])
            cc["struct_" + key] = {"claimed": claim[key], "got": got, "agree": good}
            ok = ok and good
    if do_hitting:
        th = time.time()
        hit = al.hitting_brute(R)
        rec["hitting"] = hit
        good = (hit["bad_nonzero"] == claim.get("bad", hit["bad_nonzero"])
                and hit["nonzero_words"] == claim.get("nonzero_words", hit["nonzero_words"]))
        cc["hitting"] = {"bad_nonzero": hit["bad_nonzero"],
                         "nonzero_words": hit["nonzero_words"],
                         "total_words": hit["total_words"],
                         "expected_bad": claim.get("bad"),
                         "expected_nonzero": claim.get("nonzero_words"),
                         "agree": bool(good)}
        ok = ok and good
        print(f"  hitting: bad={hit['bad_nonzero']}/{hit['nonzero_words']} "
              f"(total {hit['total_words']}) in {time.time()-th:.2f}s agree={good}", flush=True)

    # ---- exact D via MITM at several splits ----
    tD = time.time()
    Ds = {}
    for sp in splits:
        Ds[sp] = al.build_D_mitm(R, split_left=sp)
        print(f"  MITM split={sp}: |D|={len(Ds[sp])} ({time.time()-tD:.1f}s)", flush=True)
    base = Ds[splits[0]]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D_digest_lex_by_split"] = {str(sp): al.D_digest_lex(D) for sp, D in Ds.items()}
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(R, base)
    rec["D_weight_histogram"] = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    good = (rec["D"] == claim["D"] and rec["D_splits_all_equal_lex"]
            and rec["D_validity"]["all_valid"])
    cc["D"] = {"claimed": claim["D"], "computed": rec["D"],
               "splits_equal": rec["D_splits_all_equal_lex"],
               "D_valid": rec["D_validity"], "agree": bool(good)}
    ok = ok and good
    print(f"  D={rec['D']} splits={rec['D_splits']} all_equal={rec['D_splits_all_equal_lex']} "
          f"valid={rec['D_validity']['all_valid']}", flush=True)

    # ---- independent exact D by nullspace enumeration ----
    if do_nullspace:
        te = time.time()
        Dn = al.build_D_nullspace_enum(R)
        good = (len(Dn) == rec["D"] and al.D_sets_equal_lex(base, Dn)
                and al.D_valid(R, Dn)["all_valid"])
        rec["D_nullspace_enum_size"] = int(len(Dn))
        rec["D_nullspace_enum_equals_mitm_lex"] = al.D_sets_equal_lex(base, Dn)
        rec["D_nullspace_enum_digest_lex"] = al.D_digest_lex(Dn)
        rec["D_nullspace_enum_valid"] = al.D_valid(R, Dn)
        rec["nullspace_enum_wall_seconds"] = round(time.time() - te, 3)
        cc["D_nullspace_enum"] = {"size": rec["D_nullspace_enum_size"],
                                  "equals_mitm": rec["D_nullspace_enum_equals_mitm_lex"],
                                  "valid": rec["D_nullspace_enum_valid"]["all_valid"],
                                  "agree": bool(good),
                                  "wall_seconds": rec["nullspace_enum_wall_seconds"]}
        ok = ok and good
        print(f"  nullspace enum: size={len(Dn)} equals_mitm={rec['D_nullspace_enum_equals_mitm_lex']} "
              f"valid={rec['D_nullspace_enum_valid']['all_valid']} wall={rec['nullspace_enum_wall_seconds']}s",
              flush=True)

    # ---- independent full-syndrome DP weight histogram ----
    if do_dp:
        tdp = time.time()
        dph = al.weight_hist_dp_dense(R, verbose=True)
        mh = (dph == al.weight_hist(base))
        rec["D_weight_histogram_dp"] = {str(k): v for k, v in dph.items()}
        rec["D_dp_size"] = int(sum(dph.values()))
        rec["D_dp_histogram_matches_mitm"] = mh
        rec["D_dp_size_matches_mitm"] = rec["D_dp_size"] == rec["D"]
        rec["dp_wall_seconds"] = round(time.time() - tdp, 3)
        good = mh and rec["D_dp_size_matches_mitm"]
        cc["D_dp_histogram"] = {"size": rec["D_dp_size"], "histogram_matches": mh,
                                "agree": bool(good), "wall_seconds": rec["dp_wall_seconds"]}
        ok = ok and good
        print(f"  DP: size={rec['D_dp_size']} hist_match={mh} wall={rec['dp_wall_seconds']}s", flush=True)

    # ---- float64 trie ----
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels

    # ---- Decimal trie at precs ----
    rec["stats_decimal"] = {}
    decs = {}
    for prec in precs:
        td = al.trie_decimal(base, prec=prec)
        decs[prec] = td
        rec["stats_decimal"][str(prec)] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}
        print(f"  Decimal{prec} computed", flush=True)

    # ---- independent pure-Python recursive evaluator ----
    tr = time.time()
    xl = xcheck.recursive_eval_levels(base)
    xd = {
        "R_phi": abs(xl["R_phi"] - st["R_phi"]),
        "R2": abs(xl["R2"] - st["R2"]),
        "R_J": abs(xl["R_J"] - st["R_J"]),
        "R_full": abs(xl["R_full"] - st["R_full"]),
        "sum_EH_vs_H": abs(xl["sum_EH"] - xl["H"]),
        "max_level_EC_diff_vs_trie": float(np.max(np.abs(
            np.array(xl["EC"]) - np.array(levels["EC"])))),
        "max_level_EH_diff_vs_trie": float(np.max(np.abs(
            np.array(xl["EH"]) - np.array(levels["EH"])))),
        "max_level_EP_diff_vs_trie": float(np.max(np.abs(
            np.array(xl["EP"]) - np.array(levels["EP"])))),
        "max_level_EL_diff_vs_trie": float(np.max(np.abs(
            np.array(xl["EL"]) - np.array(levels["EL"])))),
    }
    rec["crosscheck_recursive"] = {
        "R_phi": xl["R_phi"], "R2": xl["R2"], "R_J": xl["R_J"],
        "R_full": xl["R_full"], "abs_diffs_vs_trie_float": xd,
        "all_agree_1e-11": bool(all(v <= 1e-11 for v in xd.values())),
        "wall_seconds": round(time.time() - tr, 3),
    }
    good = rec["crosscheck_recursive"]["all_agree_1e-11"]
    cc["recursive_eval_agrees"] = {"agree": bool(good),
                                   "abs_diffs": xd}
    ok = ok and good
    print(f"  recursive evaluator: max R_phi diff {xd['R_phi']:.3e} "
          f"all_agree_1e-11={good} ({time.time()-tr:.1f}s)", flush=True)

    # ---- compare brief claims ----
    dec70 = decs.get(70)
    dec80 = decs.get(80)
    if "R_phi_decimal70_w5" in claim and dec70 is not None:
        s = claim["R_phi_decimal70_w5"]
        d = dec_abs_diff(s, dec70["R_phi"])
        good = bool(d <= Decimal("1e-67"))
        cc["R_phi_equals_brief_decimal70_w5"] = {"claimed": s,
                                                 "computed": al.dec_to_str(dec70["R_phi"]),
                                                 "abs_diff": al.dec_to_str(d),
                                                 "agree": good}
        ok = ok and good
    if "R_phi_decimal80" in claim and dec80 is not None:
        s = claim["R_phi_decimal80"]
        d = dec_abs_diff(s, dec80["R_phi"])
        good = bool(d <= Decimal("1e-68"))
        cc["R_phi_equals_brief_decimal80"] = {"claimed": s,
                                              "computed": al.dec_to_str(dec80["R_phi"]),
                                              "abs_diff": al.dec_to_str(d),
                                              "agree": good}
        ok = ok and good
    if "R_phi_decimal70" in claim and dec70 is not None:
        for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Z", "Ea", "target", "C_full"):
            ck = key + "_decimal70"
            if ck in claim:
                s = claim[ck]
                d = dec_abs_diff(s, dec70[key])
                good = bool(d <= Decimal("1e-64"))
                cc["dec70_" + key] = {"claimed": s,
                                      "computed": al.dec_to_str(dec70[key]),
                                      "abs_diff": al.dec_to_str(d), "agree": good}
                ok = ok and good

    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
        if key in claim:
            tol = 1e-13 if key == "C_full" else 1e-11
            ok = chk_float(cc, "float_" + key, claim[key], st[key], tol) and ok
    if "R_phi_lo" in claim:
        cf = st["R_phi"]
        lo_ok = cf >= claim["R_phi_lo"] - 1e-11
        hi_ok = cf <= claim["R_phi_hi"] + 1e-11
        good = bool(lo_ok and hi_ok)
        cc["float_R_phi_brief_range"] = {"range": [claim["R_phi_lo"], claim["R_phi_hi"]],
                                         "computed": cf, "agree": good}
        ok = ok and good

    rec["claims"] = cc
    rec["claims_all_agree"] = bool(ok)
    rec["verdict"] = "PASS" if ok else "FAIL"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    rec["_D"] = base
    rec["_dec"] = decs
    print(f"  [{name}] verdict={'PASS' if ok else 'FAIL'} wall={rec['wall_seconds']}s", flush=True)
    if not ok:
        print("  FAILED checks:", {k: v for k, v in cc.items()
                                   if isinstance(v, dict) and v.get("agree") is False}, flush=True)
    return rec


def main():
    t0 = time.time()
    report = {
        "auditor": "c7-e-w5 (p75-w5)",
        "phase": 75,
        "pod": "pod_e_entropy",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "independence": ("own F7 RREF, exhaustive hitting, box/MITM D, "
                         "nullspace-enumeration D, full-syndrome DP weight "
                         "histogram, float64 trie, Decimal70/80 trie, "
                         "pure-Python recursive evaluator; no w1/w2/w3 code"),
        "timeline": "tree-6be26c8968d658d3",
    }
    print("== Phase 75 c7-e-w5 independent PTC audit: n21 D7633 + n24 product ==",
          flush=True)

    # ---------------- A. n21 D7633 record ----------------
    r21 = factor_audit("n21_D7633", K21_D7633, BRIEF["n21"],
                       splits=[10, 11, 9, 12, 8, 13],
                       do_nullspace=True, do_dp=True, do_hitting=True,
                       precs=(70, 80))
    D21 = r21["_D"]
    dec21 = r21["_dec"]

    # ---------------- line(1,2,3) factor ----------------
    rln = factor_audit("line_123", LINE3, BRIEF["line"],
                       splits=[1, 2], do_nullspace=False, do_dp=False,
                       do_hitting=True, precs=(70, 80))
    D3 = rln["_D"]
    dec3 = rln["_dec"]

    # ---------------- B. n24 product ----------------
    r24 = factor_audit("n24_D7633_x_line", K24_PRODUCT, BRIEF["n24"],
                       splits=[12, 11, 13], do_nullspace=True, do_dp=True,
                       do_hitting=True, precs=(70, 80, 100))
    D24 = r24["_D"]
    dec24 = r24["_dec"]

    # ---- product D exact Cartesian set equality ----
    tcart = time.time()
    Dprod = al.cartesian_D(D21, D3)
    cart_eq = bool(len(Dprod) == len(D24) and al.D_sets_equal_lex(Dprod, D24))
    cart_rec = {
        "len_D21": int(len(D21)), "len_D3": int(len(D3)),
        "len_product": int(len(Dprod)), "len_D24_mitm": int(len(D24)),
        "cartesian_equals_mitm_lex": cart_eq,
        "cartesian_D_valid_for_K24": al.D_valid(K24_PRODUCT, Dprod),
        "cartesian_digest_lex": al.D_digest_lex(Dprod),
        "wall_seconds": round(time.time() - tcart, 3),
    }
    print(f"\n[product D] |D21|x|D3|={len(Dprod)} equals MITM D24: {cart_eq}", flush=True)
    r24["product_D_equals_cartesian"] = cart_rec

    # ---- additivity across factors (float64 and Decimal70/80) ----
    add = {}
    f21 = r21["stats_float"]
    fln = rln["stats_float"]
    f24 = r24["stats_float"]
    ADDITIVE_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
    MULT_KEYS = ["Z", "C_full"]
    add["additive_keys"] = ADDITIVE_KEYS
    add["multiplicative_keys"] = MULT_KEYS
    add["float"] = {}
    for key in ADDITIVE_KEYS:
        add["float"][key] = {
            "n24": f24[key], "sum_of_factors": f21[key] + fln[key],
            "diff": f24[key] - (f21[key] + fln[key]),
            "abs_diff": abs(f24[key] - (f21[key] + fln[key])),
            "identity": "product = factor1 + factor2",
        }
    for key in MULT_KEYS:
        prodv = f21[key] * fln[key]
        add["float"][key] = {
            "n24": f24[key], "product_of_factors": prodv,
            "diff": f24[key] - prodv,
            "rel_diff": abs(f24[key] - prodv) / f24[key],
            "identity": "product = factor1 * factor2",
        }
    # Decimal additivity at prec 80 (all factors computed at prec 80)
    getcontext().prec = 110
    dd = {}
    for key in ADDITIVE_KEYS + ["lnZ"]:
        p24 = dec24[80][key]
        s = dec21[80][key] + dec3[80][key]
        diff = p24 - s
        dd[key] = {"identity": "product = factor1 + factor2",
                   "n24_prec80": al.dec_to_str(p24),
                   "sum_of_factors_prec80": al.dec_to_str(s),
                   "diff": al.dec_to_str(diff),
                   "abs_diff": al.dec_to_str(abs(diff)),
                   "equals_within_1e-70": bool(abs(diff) <= Decimal("1e-70"))}
    for key in MULT_KEYS:
        p24 = dec24[80][key]
        s = dec21[80][key] * dec3[80][key]
        diff = p24 - s
        dd[key] = {"identity": "product = factor1 * factor2",
                   "n24_prec80": al.dec_to_str(p24),
                   "product_of_factors_prec80": al.dec_to_str(s),
                   "diff": al.dec_to_str(diff),
                   "abs_diff": al.dec_to_str(abs(diff)),
                   "equals_within_1e-70": bool(abs(diff) <= Decimal("1e-70"))}
    add["decimal80"] = dd
    add["all_float_additive_1e-11"] = all(
        add["float"][k]["abs_diff"] <= 1e-11 for k in ADDITIVE_KEYS)
    add["all_float_multiplicative_rel_1e-12"] = all(
        add["float"][k]["rel_diff"] <= 1e-12 for k in MULT_KEYS)
    add["all_decimal80_additive_1e-70"] = all(
        dd[k]["equals_within_1e-70"] for k in ADDITIVE_KEYS + ["lnZ"])
    add["all_decimal80_multiplicative_1e-70"] = all(
        dd[k]["equals_within_1e-70"] for k in MULT_KEYS)
    r24["additivity"] = add
    print("[additivity] float additive abs diffs:",
          {k: add["float"][k]["abs_diff"] for k in ADDITIVE_KEYS}, flush=True)
    print("[additivity] float multiplicative rel diffs:",
          {k: add["float"][k]["rel_diff"] for k in MULT_KEYS}, flush=True)
    print("[additivity] decimal80 additive within 1e-70:",
          add["all_decimal80_additive_1e-70"], flush=True)
    print("[additivity] decimal80 multiplicative within 1e-70:",
          add["all_decimal80_multiplicative_1e-70"], flush=True)

    # R_phi brief-range note
    rphi24 = Decimal(r24["stats_decimal"]["80"]["R_phi"])
    rphi24_float = float(rphi24)
    note = {
        "computed_R_phi_float": rphi24_float,
        "brief_range": [BRIEF["n24"]["R_phi_lo"], BRIEF["n24"]["R_phi_hi"]],
        "computed_minus_brief_hi": rphi24_float - BRIEF["n24"]["R_phi_hi"],
        "printed_addends_sum": 0.9606797317418048 + 0.1524906629536505,
        "computed_equals_factor_sum": bool(add["decimal80"]["R_phi"]["equals_within_1e-70"]),
        "finding": ("the true product R_phi = R_phi(n21 D7633) + R_phi(line) = "
                    "1.113170394695454363675...; the brief's approximate range "
                    "[1.1131703946948,1.113170394695] is loose/internally "
                    "inconsistent: its own printed addends .9606797317418048 + "
                    ".1524906629536505 sum to 1.1131703946954553. The actual "
                    "value is above the printed upper bound by 4.54e-13, which "
                    "is rounding of the brief's 13-digit summary, not a code "
                    "discrepancy; exact additivity holds to 1e-70."),
        "is_discrepancy": True,
        "severity": "brief approximate rounding only; product structural/additivity claims PASS",
    }
    r24["brief_R_phi_range_note"] = note
    print("[note] computed R_phi24 =", format(rphi24, "f"),
          "brief range", note["brief_range"], "diff to hi", note["computed_minus_brief_hi"],
          flush=True)

    # C_full brief arithmetic note: brief prints "Cfull
    # .01934003706397179*.5878471827791362~.01136835".
    getcontext().prec = 110
    cfull24 = Decimal(r24["stats_decimal"]["80"]["C_full"])
    c21_printed = Decimal(BRIEF["n24"]["C_full_brief_factor_C21"])
    c3_printed = Decimal(BRIEF["n24"]["C_full_brief_factor_C3"])
    cfull_from_printed_factors = c21_printed * c3_printed
    cnote = {
        "computed_C_full_decimal80": format(cfull24, "f"),
        "C21_printed": str(c21_printed), "C3_printed": str(c3_printed),
        "product_of_printed_factors": format(cfull_from_printed_factors, "f"),
        "computed_minus_printed_factor_product": format(
            cfull24 - cfull_from_printed_factors, "f"),
        "computed_equals_printed_factor_product_1e-15": bool(
            abs(cfull24 - cfull_from_printed_factors) <= Decimal("1e-15")),
        "brief_printed_estimate": BRIEF["n24"]["C_full_brief_printed_estimate"],
        "brief_estimate_minus_true": format(
            Decimal(str(BRIEF["n24"]["C_full_brief_printed_estimate"])) - cfull24, "f"),
        "multiplicative_identity_holds": bool(
            add["all_decimal80_multiplicative_1e-70"]
            and add["all_float_multiplicative_rel_1e-12"]),
        "finding": ("C_full of the product = C_full(n21 D7633) * C_full(line) = "
                    "0.01136898630289990... and equals the product of the two "
                    "printed factors to 1e-15; the brief's rounded estimate "
                    "'~.01136835' is an arithmetic slip (off by 6.36e-7). "
                    "No structural or additivity failure."),
        "is_discrepancy": True,
        "severity": "brief approximate arithmetic only; product multiplicative identity PASS",
    }
    r24["brief_C_full_note"] = cnote
    # remove the (now non-claimed) brief estimate from failure logic; record it
    r24["claims"]["C_full_brief_printed_estimate_check"] = {
        "brief_estimate": BRIEF["n24"]["C_full_brief_printed_estimate"],
        "computed_C_full": float(cfull24),
        "abs_diff": str(abs(Decimal(str(BRIEF["n24"]["C_full_brief_printed_estimate"]))
                            - cfull24)),
        "agree": False,
        "classification": "brief printed-estimate arithmetic slip; not a code/structure claim",
    }
    print("[note] C_full computed", format(cfull24, "f"),
          "brief estimate .01136835; product of printed factors",
          format(cfull_from_printed_factors, "f"), flush=True)

    # ---------------- C. old n24 record recomputation ----------------
    rold = factor_audit("old_n24_K18_x_K6min", K24_OLD, BRIEF["old_n24"],
                        splits=[12], do_nullspace=False, do_dp=False,
                        do_hitting=True, precs=(70,))
    Dold = rold["_D"]
    D18 = al.build_D_mitm(al.rref_mod7(K18_OLD)[0], split_left=9)
    D6 = al.build_D_mitm(al.rref_mod7(K6MIN_OLD)[0], split_left=3)
    Doldprod = al.cartesian_D(D18, D6)
    rold["product_D_equals_cartesian"] = {
        "len_D18": int(len(D18)), "len_D6": int(len(D6)),
        "len_product": int(len(Doldprod)),
        "cartesian_equals_mitm_lex": bool(len(Doldprod) == len(Dold) and
                                         al.D_sets_equal_lex(Doldprod, Dold)),
    }
    print(f"[old n24] |D18|={len(D18)} |D6|={len(D6)} product={len(Doldprod)} "
          f"equals={rold['product_D_equals_cartesian']['cartesian_equals_mitm_lex']}", flush=True)

    # ---------------- record comparison (Decimal70) ----------------
    getcontext().prec = 100
    o = rold["_dec"][70]
    nw = r24["_dec"][70]
    cmp = {}
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
        d_new_minus_old = nw[key] - o[key]
        cmp[key] = {
            "old_n24": al.dec_to_str(o[key]),
            "new_n24": al.dec_to_str(nw[key]),
            "new_minus_old": al.dec_to_str(d_new_minus_old),
            "lower_is_better": key in ("R_phi", "R2", "R_J", "R_full"),
            "new_better": bool(d_new_minus_old < 0),
            "new_worse": bool(d_new_minus_old > 0),
        }
    old_rphi = Decimal(BRIEF["old_n24"]["R_phi_decimal70"])
    imp = old_rphi - nw["R_phi"]
    cmp["R_phi_record"] = {
        "old_R_phi_decimal70_brief": BRIEF["old_n24"]["R_phi_decimal70"],
        "old_R_phi_recomputed_decimal70": al.dec_to_str(o["R_phi"]),
        "new_R_phi_decimal70": al.dec_to_str(nw["R_phi"]),
        "improvement_old_minus_new": al.dec_to_str(imp),
        "improvement_float": float(imp),
        "new_strictly_better_than_old": bool(imp > Decimal("1e-40")),
        "brief_expected_improvement_approx": 0.003825713306,
    }
    # old n24 factor-sum sanity: Rphi18 + Rphi6? not needed.
    report["n21_D7633"] = r21
    report["line_123"] = rln
    report["n24_product"] = r24
    report["old_n24"] = rold
    report["record_comparison_decimal70"] = cmp

    # overall pass
    checks = {
        "n21_D7633_PASS": r21["verdict"] == "PASS",
        "line_123_PASS": rln["verdict"] == "PASS",
        "n24_product_PASS": r24["verdict"] == "PASS",
        "old_n24_PASS": rold["verdict"] == "PASS",
        "product_D_equals_cartesian": cart_eq,
        "additivity_float_1e-11": add["all_float_additive_1e-11"],
        "multiplicative_float_rel_1e-12": add["all_float_multiplicative_rel_1e-12"],
        "additivity_decimal80_1e-70": add["all_decimal80_additive_1e-70"],
        "multiplicative_decimal80_1e-70": add["all_decimal80_multiplicative_1e-70"],
        "record_improvement_strict": cmp["R_phi_record"]["new_strictly_better_than_old"],
    }
    report["checks"] = checks
    report["overall_pass"] = bool(all(checks.values()))
    report["verdict"] = "PASS" if report["overall_pass"] else "FAIL"
    report["wall_seconds"] = round(time.time() - t0, 3)

    # strip private keys (D numpy arrays, Decimal dicts) before JSON
    def strip(x):
        if isinstance(x, dict):
            return {k: strip(v) for k, v in x.items() if not k.startswith("_")}
        if isinstance(x, list):
            return [strip(v) for v in x]
        if isinstance(x, Decimal):
            return al.dec_to_str(x)
        if isinstance(x, (np.integer,)):
            return int(x)
        if isinstance(x, (np.floating,)):
            return float(x)
        if isinstance(x, np.bool_):
            return bool(x)
        return x

    clean = strip(report)
    outp = OUT / "ptc_phase75_audit.json"
    outp.write_text(json.dumps(clean, indent=1))
    print("\n== summary ==", flush=True)
    for k, v in checks.items():
        print(f"  {k}: {v}", flush=True)
    print("  R_phi24 dec70:", nw["R_phi"] if False else r24["stats_decimal"]["70"]["R_phi"], flush=True)
    print("  Rphi improvement:", cmp["R_phi_record"]["improvement_old_minus_new"], flush=True)
    print("  R2/R_J/R_full new-vs-old:",
          {k: cmp[k]["new_minus_old"] for k in ("R2", "R_J", "R_full")}, flush=True)
    print("OVERALL:", report["verdict"], "wall", report["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if report["overall_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
