#!/usr/bin/env python3
"""c7-e-w5 Phase 72 independent PTC audit: n21 D6207 / n24 D22759 baselines.

Independent implementation (own audit_lib.py; no w1/w2 code):
  * F7 RREF / rank / pivots
  * exhaustive hitting over all 7^rank coefficient tuples
  * exact D = ker(K) cap {-1,0,1}^n by MITM with several splits, all lex-equal
  * independent exact weight-histogram DP over the full syndrome group
  * Cartesian-product reconciliation against n18, line, K6min factors
  * float64 and Decimal70 sequential prefix-trie metrics
  * separate pure-Python recursive PTC evaluator cross-check
  * claim comparison against PHASE72_BRIEF-pinned baseline values.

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

NUM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
DEC_KEYS = NUM_KEYS + ["H", "lnZ", "pi", "u", "theta"]
DEC_CLAIM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def pct(x):
    return round(float(x) * 100.0 / max(float(x), 1e-300), 3) if False else None


def audit_one(name, K, claim, splits, Dprod=None, factors=None, do_dp=True):
    t0 = time.time()
    Kmod = [[int(v) % al.P for v in row] for row in K]
    rref, piv = al.rref_mod7(Kmod)
    n = len(Kmod[0])
    rec = {
        "name": name, "n": n, "K_input": Kmod, "K_rref": rref,
        "rank": len(rref), "pivots": piv, "K_is_RREF": rref == Kmod,
    }
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    Ds = {}
    for sp in splits:
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    base = Ds[splits[0]]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D_d"] = {}
    rec["D_digest_lex_by_split"] = {str(sp): al.D_digest_lex(D) for sp, D in Ds.items()}
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(rref, base)
    wh = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    rec["D_weight_histogram"] = wh
    if factors is not None:
        Dcart = al.cartesian_D(factors[0], factors[1])
        rec["D_cartesian_size"] = int(len(Dcart))
        rec["D_equals_cartesian_lex"] = al.D_sets_equal_lex(base, Dcart)
        rec["D_cartesian_validity"] = al.D_valid(rref, Dcart)
    # independent exact weight histogram DP over full syndrome group
    if do_dp:
        tdp = time.time()
        dp_hist = al.weight_hist_dp_dense(rref, verbose=True)
        rec["D_weight_histogram_dp"] = {str(k): v for k, v in dp_hist.items()}
        rec["D_weight_histogram_dp_matches_mitm"] = (dp_hist == al.weight_hist(base))
        rec["D_size_dp"] = int(sum(dp_hist.values()))
        rec["D_size_dp_matches_mitm"] = rec["D_size_dp"] == rec["D"]
        rec["dp_wall_seconds"] = round(time.time() - tdp, 3)
    # float trie
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels
    # Decimal70 trie
    td = al.trie_decimal(base, prec=70)
    rec["stats_decimal70"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}
    # independent pure-Python recursive evaluator (separate code path)
    xl = xcheck.recursive_eval_levels(base)
    xd = {
        "R_phi": abs(xl["R_phi"] - st["R_phi"]),
        "R2": abs(xl["R2"] - st["R2"]),
        "R_J": abs(xl["R_J"] - st["R_J"]),
        "R_full": abs(xl["R_full"] - st["R_full"]),
        "sum_EH_vs_H": abs(xl["sum_EH"] - xl["H"]),
        "max_level_EC_diff_vs_trie": float(np.max(np.abs(np.array(xl["EC"]) - np.array(levels["EC"])))),
        "max_level_EH_diff_vs_trie": float(np.max(np.abs(np.array(xl["EH"]) - np.array(levels["EH"])))),
    }
    rec["crosscheck_recursive"] = {
        "R_phi": xl["R_phi"], "R2": xl["R2"], "R_J": xl["R_J"],
        "abs_diffs_vs_trie_float": xd,
        "all_agree_1e-11": bool(all(v <= 1e-11 for v in xd.values())),
    }
    # claim comparisons
    cc = {}
    okc = True
    for k in NUM_KEYS:
        if k not in claim:
            continue
        v = float(st[k]); c = float(claim[k]); diff = abs(v - c)
        passed = bool(diff <= 1e-10)
        cc[k] = {"claimed": c, "computed": v, "abs_diff": diff, "agree": passed}
        okc = okc and passed
    rec["claims_float"] = cc
    dcmp = {}
    for k in DEC_CLAIM_KEYS:
        ck = k + "_decimal70"
        if ck in claim:
            c = Decimal(claim[ck]); d = td[k]
            passed = bool(abs(d - c) < Decimal("1e-66"))
            dcmp[k] = {"claimed_str": claim[ck], "computed_str": al.dec_to_str(d),
                       "abs_diff": al.dec_to_str(abs(d - c)), "agree": passed}
            okc = okc and passed
    rec["claims_decimal70"] = dcmp
    structural = {
        "n": n == claim["n"],
        "rank": len(rref) == claim["rank"],
        "pivots": piv == claim["pivots"],
        "D": rec["D"] == claim["D"],
        "bad": hit["bad_nonzero"] == claim["bad"],
        "nonzero_words": hit["nonzero_words"] == claim["nonzero_words"],
        "K_is_RREF": rec["K_is_RREF"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_splits_equal": rec["D_splits_all_equal_lex"],
        "recursive_eval_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
    }
    if do_dp:
        structural["D_dp_histogram_matches"] = rec["D_weight_histogram_dp_matches_mitm"]
        structural["D_dp_size_matches"] = rec["D_size_dp_matches_mitm"]
    if factors is not None:
        structural["D_equals_cartesian"] = rec["D_equals_cartesian_lex"]
    rec["claims_structural"] = structural
    okc = okc and all(structural.values())
    rec["all_claims_agree"] = bool(okc)
    rec["verdict"] = "PASS" if okc else "FAIL"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    return rec, base, td, levels


def main():
    t_start = time.time()
    report = {
        "auditor": "c7-e-w5 (p72-w5)",
        "phase": 72,
        "pod": "pod_e_entropy",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "independence": "own F7 RREF, exhaustive hitting, box/MITM D enumeration with multiple splits, full-syndrome DP weight histogram, float trie, Decimal70 trie, pure-Python recursive evaluator; no w1/w2 code",
    }
    print("== Phase 72 c7-e-w5 independent PTC baseline audit ==", flush=True)
    print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)

    # factors (small; n18 MITM splits 9,8,10; line/K6 direct D)
    fac = {}
    fac_ctx = {}
    print("\n-- factors --", flush=True)
    # n18, line, K6 claims come from Phase 71 / Phase 70 verified references
    c18 = dict(al.FACTOR_CLAIMS["n18_D2069"])
    cl = dict(al.FACTOR_CLAIMS["line_123"]); cl.setdefault("bad", 0)
    ck6 = dict(al.FACTOR_CLAIMS["K6min"]); ck6.setdefault("bad", 0)
    for name, K, claim, splits, direct in [
        ("n18_D2069", al.K18_D2069, c18, [9, 8, 10], False),
        ("line_123", al.LINE3, cl, [1, 2], True),
        ("K6min", al.K6MIN, ck6, [3, 2], True),
    ]:
        rec, D, td, lv = audit_one(name, K, claim, splits, do_dp=False)
        # direct brute D for small factors
        if direct:
            Dbr = al.build_D_direct(rec["K_rref"])
            rec["D_direct_bruteforce_size"] = int(len(Dbr))
            rec["D_direct_equals_mitm_lex"] = al.D_sets_equal_lex(D, Dbr)
        fac[name] = rec
        fac_ctx[name] = (D, td, lv)
        print(f"  {name}: n={rec['n']} rank={rec['rank']} piv={rec['pivots']} D={rec['D']} "
              f"split={rec['D_splits']} hit_bad={rec['hitting']['bad_nonzero']}/{rec['hitting']['nonzero_words']} "
              f"claims={rec['all_claims_agree']} wall={rec['wall_seconds']}s", flush=True)
    report["factors"] = fac

    # products / baselines
    print("\n-- baseline records --", flush=True)
    D18, td18, lv18 = fac_ctx["n18_D2069"]
    Dl, tdl, lvl = fac_ctx["line_123"]
    Dk6, tdk6, lvk6 = fac_ctx["K6min"]
    products = {}
    for name, K, splits, pair in [
        ("n21", al.K21_BASELINE, [10, 11, 9, 12], ((D18, td18, lv18), (Dl, tdl, lvl), 18)),
        ("n24", al.K24_BASELINE, [12, 11, 13, 10], ((D18, td18, lv18), (Dk6, tdk6, lvk6), 18)),
    ]:
        (D1, dec1, lv1), (D2, dec2, lv2), n1 = pair
        rec, D, td, lv = audit_one(name, K, al.PHASE72_BASELINE_CLAIMS[name], splits,
                                   factors=(D1, D2), do_dp=True)
        # exact additivity Decimal70
        getcontext().prec = 70
        add = {}
        okadd = True
        for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
            resid = td[k] - (dec1[k] + dec2[k])
            passed = bool(abs(resid) < Decimal("1e-55"))
            add[k] = {"product": al.dec_to_str(td[k]), "factor_sum": al.dec_to_str(dec1[k] + dec2[k]),
                      "residual": al.dec_to_str(resid), "agree": passed}
            okadd = okadd and passed
        for k in ["Z"]:
            resid = td[k] - dec1[k] * dec2[k]
            add[k] = {"product": al.dec_to_str(td[k]), "factor_product": al.dec_to_str(dec1[k] * dec2[k]),
                      "residual": al.dec_to_str(resid), "agree": bool(abs(resid) < Decimal("1e-55"))}
            okadd = okadd and add[k]["agree"]
        cfull_prod = td["C_full"] - dec1["C_full"] * dec2["C_full"]
        add["C_full"] = {"product": al.dec_to_str(td["C_full"]),
                         "factor_product": al.dec_to_str(dec1["C_full"] * dec2["C_full"]),
                         "residual": al.dec_to_str(cfull_prod),
                         "agree": bool(abs(cfull_prod) < Decimal("1e-55"))}
        okadd = okadd and add["C_full"]["agree"]
        rec["additivity_decimal70"] = add
        rec["additivity_all_agree"] = bool(okadd)
        # float level-wise additivity
        lkeys = ["EP", "EL", "EC", "EH"]
        lvres = {}
        for k in lkeys:
            a = np.array(lv[k][:n1]); b = np.array(lv1[k])
            c = np.array(lv[k][n1 + 1:]); d = np.array(lv2[k][1:])
            lvres["block1_" + k] = float(np.max(np.abs(a - b)))
            lvres["block2_after_junction_" + k] = float(np.max(np.abs(c - d))) if len(c) else 0.0
        rec["levelwise_float_additivity_max_abs"] = lvres
        rec["levelwise_all_agree"] = bool(all(v <= 1e-12 for v in lvres.values()))
        rec["all_claims_agree"] = bool(rec["all_claims_agree"] and okadd and rec["levelwise_all_agree"])
        rec["verdict"] = "PASS" if rec["all_claims_agree"] else "FAIL"
        products[name] = rec
        print(f"  {name}: n={rec['n']} rank={rec['rank']} piv={rec['pivots']} RREF={rec['K_is_RREF']} "
              f"D={rec['D']} splits={rec['D_splits']} cart_eq={rec['D_equals_cartesian_lex']} "
              f"hit_bad={rec['hitting']['bad_nonzero']}/{rec['hitting']['nonzero_words']}", flush=True)
        print(f"     DP hist matches: {rec['D_weight_histogram_dp_matches_mitm']} size_dp={rec['D_size_dp']} dp_wall={rec['dp_wall_seconds']}s", flush=True)
        print(f"     dec70 R_phi={rec['stats_decimal70']['R_phi']}", flush=True)
        print(f"     dec70 R2={rec['stats_decimal70']['R2']}", flush=True)
        print(f"     dec70 R_J={rec['stats_decimal70']['R_J']}", flush=True)
        print(f"     dec70 R_full={rec['stats_decimal70']['R_full']}", flush=True)
        print(f"     dec70 Ea={rec['stats_decimal70']['Ea']} target={rec['stats_decimal70']['target']} Z={rec['stats_decimal70']['Z']} C_full={rec['stats_decimal70']['C_full']}", flush=True)
        print(f"     claims_structural={rec['claims_structural']}", flush=True)
        print(f"     additivity={okadd} levelwise={rec['levelwise_all_agree']} verdict={rec['verdict']} wall={rec['wall_seconds']}s", flush=True)
        for k, v in rec["claims_float"].items():
            if not v["agree"]:
                print(f"     FLOAT MISMATCH {k}: {v}", flush=True)
        for k, v in rec["claims_decimal70"].items():
            if not v["agree"]:
                print(f"     DEC70 MISMATCH {k}: {v}", flush=True)
    report["baselines"] = products
    report["overall_pass"] = bool(all(r["all_claims_agree"] for r in fac.values()) and
                                  all(r["all_claims_agree"] for r in products.values()))
    report["wall_seconds"] = round(time.time() - t_start, 3)
    outp = OUT / "ptc_phase72_baseline_audit.json"
    outp.write_text(json.dumps(report, indent=1, default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print("\nOVERALL_BASELINE:", "PASS" if report["overall_pass"] else "FAIL", "wall", report["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if report["overall_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
