#!/usr/bin/env python3
"""Phase70 w2: independent construction + verification of

  n21 = n18(D2069) (+) line(1,2,3)     rank 7, D 6207
  n24 = n18(D2069) (+) K6min           rank 8, D 22759

and comparison against the old n21/n24 records.

Every quantity is computed by the from-scratch evaluator in own_lib.py:
  * rank / canonical RREF / pivots over F_7
  * D(K) by signed MITM (sorted-key join), cross-checked against the
    product factor kernel (signed sets + weights + residual + u^wt)
  * brute-force hitting over all nonzero coefficient vectors
  * full float D-trie statistics (sequential), additive factor statistics,
    and 70-digit Decimal additive sums / full Decimal trie
  * all five R-metrics, Z, E_a, target, C_full, HminusL
"""
import argparse
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
sys.path.insert(0, str(HERE))
import own_lib as own  # noqa: E402

OUT = MEMBER / "outputs"
OUT.mkdir(exist_ok=True)

# ---------------------------------------------------------------------------
# exact inputs (transcribed from PHASE70_BRIEF.md)
# ---------------------------------------------------------------------------
N18 = [[1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
       [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
       [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
       [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
       [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
       [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0]]
LINE = [[1, 2, 3]]
K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]

# old-record factors (Phase68 brief; used only for the historical comparison)
N15_D563 = [[1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
            [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
            [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
            [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3]]
N9C1 = [[1, 0, 4, 3, 5, 1, 0, 6, 0],
        [0, 1, 2, 0, 0, 4, 0, 5, 3],
        [0, 0, 0, 0, 0, 0, 1, 2, 3]]
D153 = [[1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
        [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
        [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
        [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]]

FACTORS = {"n18_D2069": N18, "line": LINE, "K6min": K6,
           "n15_D563": N15_D563, "n9C1": N9C1, "D153": D153}

# brief predictions
BRIEF_FACTORS = {
    "n18_D2069": {"rank": 6, "pivots": [0, 1, 2, 3, 5, 9], "D": 2069,
                  "R_phi": 0.8201487036600299, "R2": 0.5210083565049737,
                  "R_J": 0.3715502260715797, "R_full": -0.3661345472349429,
                  "HminusL": 1.764207812222712, "E_a": 6.359843424194515,
                  "target": 3.7450739710074648, "Z": 5.836946568352741,
                  "C_full": 0.03408358381113028},
    "line": {"rank": 1, "D": 3, "R_phi": 0.1524906629536505,
             "R2": 0.08125121108865302, "R_J": 0.08125121108865302,
             "R_full": 0.08125121108865302, "HminusL": 0.2940346353704522,
             "Z": 1.341830377654359},
    "K6min": {"rank": 2, "D": 11, "R_phi": 0.29684740434135826,
              "R2": 0.17195478994956326, "R_J": 0.14589101945006488,
              "R_full": 0.04817111107854677, "HminusL": 0.5880692707409045,
              "Z": 1.8005087623960396},
}
BRIEF_PRODUCTS = {
    "n21": {"factors": ["n18_D2069", "line"], "rank": 7,
            "pivots": [0, 1, 2, 3, 5, 9, 18], "D": 6207,
            "R_phi": 0.9726393666136804, "R2": 0.6022595675936267,
            "R_J": 0.4528014371602317, "R_full": -0.2848833361462899,
            "HminusL": 2.058242447593164,
            "split": 10},
    "n24": {"factors": ["n18_D2069", "K6min"], "rank": 8,
            "pivots": [0, 1, 2, 3, 5, 9, 18, 19], "D": 22759,
            "R_phi": 1.1169961080013882, "R2": 0.692963146454537,
            "R_J": 0.5174412455216446, "R_full": -0.3179634361563961,
            "HminusL": 2.3522770829636165,
            "split": 12},
}
# old records (Phase68 brief; old n21/n24 record values as cited in Phase70 brief)
OLD_RECORDS = {
    "old_n21_D563_K6min": {"factors": ["n15_D563", "K6min"], "split": 10,
                           "brief_R_phi": 0.9843323603923544,
                           "brief_R2": 0.596990238012978,
                           "brief_R_J": 0.453854861024855,
                           "brief_R_full": -0.226803863979203,
                           "brief_HminusL": 2.058242447593166},
    "old_n24_D563_n9C1": {"factors": ["n15_D563", "n9C1"], "split": 12,
                          "brief_R_phi": 1.1171677472001766,
                          "brief_R2": 0.686486935714896,
                          "brief_R_J": 0.510593414712461,
                          "brief_R_full": -0.322119417578307,
                          "brief_HminusL": 2.352277082963618},
    "old_n21_D153_n9C1": {"factors": ["D153", "n9C1"], "split": 10,
                          "brief_R_phi": 0.9887710714387481},
    "old_n24_D153_D153": {"factors": ["D153", "D153"], "split": 12,
                          "brief_R_phi": 1.1181765605792},
}

SCALARS = ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J",
           "R_full", "HminusL")
DECKEYS = ("R_phi_dec", "R2_dec", "R_J_dec", "R_full_dec", "HminusL_dec")
SCALAR_DIFF_TOL = 1e-10


def scalar_dict(st):
    return {k: st[k] for k in SCALARS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-decimal-full-n24", action="store_true")
    ap.add_argument("--no-brute-old", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    res = {"phase": 70, "worker": "c7-e-w2",
           "task": "independent n21=n18(+)line and n24=n18(+)K6min verification",
           "evaluator": "scripts/own_lib.py (from scratch: sorted-key MITM, "
                        "lexicographic range-partition trie, Decimal70 trie)"}

    # ------------------------------------------------------------------
    # 1. factors
    # ------------------------------------------------------------------
    print("=== factors ===", flush=True)
    D = {}
    fst = {}
    fdec = {}
    fac_out = {}
    for name, K in FACTORS.items():
        t = time.time()
        n = len(K[0])
        rr = own.rref_mod7(K)
        assert rr is not None, name
        R, piv = rr
        rec = {"n": n, "K": K, "rank": len(R), "pivots": list(piv),
               "input_equals_canonical_rref": [list(r) for r in R] ==
               [[int(x) % 7 for x in r] for r in K]}
        Dk = own.signed_kernel_mitm(K)
        D[name] = Dk
        rec["D_size"] = len(Dk)
        hist = {}
        for d, _ in Dk:
            w = sum(1 for x in d if x != 0)
            hist[str(w)] = hist.get(str(w), 0) + 1
        rec["D_weight_histogram"] = hist
        # every leaf in {-1,0,1}^n, residual 0 mod 7, weight = u^wt
        maxres = 0
        maxwdiff = 0.0
        for d, w in Dk:
            assert all(int(x) in (-1, 0, 1) for x in d)
            wt = sum(1 for x in d if x != 0)
            maxwdiff = max(maxwdiff, abs(w - own.U ** wt))
            for row in K:
                s = sum(int(di) * int(ri) for di, ri in zip(d, row)) % 7
                maxres = max(maxres, min(s, 7 - s))
        rec["max_abs_mod7_residual_over_D"] = maxres
        rec["max_abs_weight_minus_u_pow_wt"] = maxwdiff
        th = time.time()
        rec["hitting_bad_brute_all_nonzero"] = own.hitting_bad_brute(K)
        rec["hitting_nonzero_total"] = 7 ** len(R) - 1
        rec["hitting_brute_wall_s"] = time.time() - th
        st = own.sequential_stats(Dk, n=n)
        fst[name] = st
        rec["float"] = scalar_dict(st)
        td = time.time()
        ds = own.decimal_stats(Dk, n=n, prec=70)
        fdec[name] = ds
        rec["decimal70_wall_s"] = time.time() - td
        rec["decimal70"] = {k: ds[k] for k in DECKEYS}
        # brief checks
        chk = {}
        br = BRIEF_FACTORS.get(name, {})
        if br:
            chk["rank"] = {"ours": len(R), "brief": br["rank"],
                           "ok": len(R) == br["rank"]}
            if "pivots" in br:
                chk["pivots"] = {"ours": list(piv), "brief": br["pivots"],
                                 "ok": list(piv) == br["pivots"]}
            chk["D"] = {"ours": len(Dk), "brief": br["D"],
                        "ok": len(Dk) == br["D"]}
            for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a",
                      "target", "Z", "C_full"):
                if k in br:
                    chk[k] = {"ours": st[k], "brief": br[k],
                              "diff": st[k] - br[k],
                              "ok": abs(st[k] - br[k]) < 5e-12}
        if name in ("n18_D2069", "line", "K6min"):
            chk["hitting_bad"] = {
                "ours": rec["hitting_bad_brute_all_nonzero"], "brief": 0,
                "ok": rec["hitting_bad_brute_all_nonzero"] == 0}
        rec["checks_vs_brief"] = chk
        rec["all_checks_ok"] = (
            rec["input_equals_canonical_rref"] and maxres == 0
            and maxwdiff < 1e-15 and all(c["ok"] for c in chk.values()))
        rec["wall_s"] = time.time() - t
        fac_out[name] = rec
        print(f"{name}: n={n} rank={len(R)} pivots={list(piv)} D={len(Dk)} "
              f"bad={rec['hitting_bad_brute_all_nonzero']}/{rec['hitting_nonzero_total']} "
              f"Rphi={st['R_phi']!r} R2={st['R2']!r} RJ={st['R_J']!r} "
              f"Rfull={st['R_full']!r} H-L={st['HminusL']!r} "
              f"ok={rec['all_checks_ok']} wall={rec['wall_s']:.2f}s", flush=True)
        print(f"   dec70 Rphi={ds['R_phi_dec']} R2={ds['R2_dec']} "
              f"RJ={ds['R_J_dec']} Rfull={ds['R_full_dec']} "
              f"wall={rec['decimal70_wall_s']:.2f}s", flush=True)
    res["factors"] = fac_out
    res["all_factors_ok"] = all(v["all_checks_ok"] for v in fac_out.values())

    # ------------------------------------------------------------------
    # 2. new products
    # ------------------------------------------------------------------
    print("=== new products ===", flush=True)
    res["products"] = {}
    for pname, spec in BRIEF_PRODUCTS.items():
        t = time.time()
        parts = spec["factors"]
        Kp = own.build_block_diag([FACTORS[p] for p in parts])
        n = len(Kp[0])
        rr = own.rref_mod7(Kp)
        assert rr is not None
        R, piv = rr
        rec = {"name": pname, "factors": parts, "n": n, "K": Kp,
               "rank": len(R), "pivots": list(piv),
               "input_is_canonical_rref": [list(r) for r in R] == Kp}
        print(f"{pname}: n={n} rank={len(R)} pivots={list(piv)} "
              f"is_rref={rec['input_is_canonical_rref']}", flush=True)
        # brute hitting all nonzero
        th = time.time()
        rec["hitting_bad_brute_all_nonzero"] = own.hitting_bad_brute(R)
        rec["hitting_nonzero_total"] = 7 ** len(R) - 1
        rec["hitting_brute_wall_s"] = time.time() - th
        print(f"{pname}: hitting bad={rec['hitting_bad_brute_all_nonzero']}"
              f"/{rec['hitting_nonzero_total']} in {rec['hitting_brute_wall_s']:.2f}s",
              flush=True)
        # product D from factor signed kernels
        Dprod = D[parts[0]]
        for p in parts[1:]:
            Dprod = own.product_D(Dprod, D[p])
        rec["D_size_product"] = len(Dprod)
        rec["D_size_expected_product"] = math.prod(len(D[p]) for p in parts)
        # residual and weights over product D
        maxres = 0
        maxwdiff = 0.0
        for d, w in Dprod:
            wt = sum(1 for x in d if x != 0)
            maxwdiff = max(maxwdiff, abs(w - own.U ** wt))
            for row in R:
                s = sum(int(di) * int(ri) for di, ri in zip(d, row)) % 7
                maxres = max(maxres, min(s, 7 - s))
        rec["max_abs_mod7_residual_over_product_D"] = maxres
        rec["max_abs_weight_minus_u_pow_wt_product_D"] = maxwdiff
        # direct signed MITM on the block diagonal rows
        tm = time.time()
        Ddir = own.signed_kernel_mitm(R, split=spec["split"])
        rec["D_direct_mitm_split"] = [spec["split"], n - spec["split"]]
        rec["D_size_direct_mitm"] = len(Ddir)
        rec["D_direct_mitm_wall_s"] = time.time() - tm
        sp = sorted(Dprod)
        sd = sorted(Ddir)
        rec["D_signed_set_equals_product"] = [d for d, _ in sd] == [d for d, _ in sp]
        wdir = {d: w for d, w in Ddir}
        rec["D_weight_max_abs_diff_direct_vs_product"] = (
            max(abs(wdir[d] - w) for d, w in Dprod)
            if rec["D_signed_set_equals_product"] else None)
        # full float tries: product D and direct MITM D
        tp = time.time()
        stp = own.sequential_stats(Dprod, n=n)
        rec["full_product_trie_wall_s"] = time.time() - tp
        rec["full_product_D_trie"] = scalar_dict(stp)
        ts = time.time()
        std = own.sequential_stats(Ddir, n=n)
        rec["full_direct_mitm_trie_wall_s"] = time.time() - ts
        rec["full_direct_mitm_trie"] = scalar_dict(std)
        rec["max_abs_diff_direct_vs_product_trie"] = {
            k: abs(std[k] - stp[k]) for k in SCALARS}
        # additive factor stats
        addm = own.additive_metrics([fst[p] for p in parts])
        rec["additive_metrics"] = scalar_dict(addm)
        rec["max_abs_diff_additive_vs_full_trie"] = {
            k: abs(addm[k] - stp[k]) for k in SCALARS}
        rec["level_array_max_abs_diffs_additive_vs_full_trie"] = {
            key: max(abs(a - b) for a, b in zip(stp[key], addm[key]))
            for key in ("EC", "Elog", "Ephi", "EH")}
        # Decimal additive (exact by the concatenation identity)
        getcontext_prec = 70
        import decimal
        decimal.getcontext().prec = getcontext_prec + 5
        add_dec = {}
        for key, dkey in (("R_phi", "R_phi_dec"), ("R2", "R2_dec"),
                          ("R_J", "R_J_dec"), ("R_full", "R_full_dec"),
                          ("HminusL", "HminusL_dec")):
            add_dec[key] = str(sum((Decimal(fdec[p][dkey]) for p in parts),
                                   Decimal(0)))[:85]
        rec["additive_decimal70"] = add_dec
        rec["additive_decimal70_float"] = {k: float(v) for k, v in add_dec.items()}
        # full Decimal trie
        do_dec_full = not (args.no_decimal_full_n24 and pname == "n24")
        if do_dec_full:
            td = time.time()
            dfull = own.decimal_stats(Dprod, n=n, prec=70)
            rec["decimal70_full_trie_wall_s"] = time.time() - td
            rec["decimal70_full_trie"] = {k: dfull[k] for k in DECKEYS}
            rec["decimal70_full_trie_float"] = {
                k: dfull[k] for k in ("R_phi_float", "R2_float", "R_J_float",
                                      "R_full_float", "HminusL_float")}
            rec["decimal70_abs_diff_full_trie_vs_additive"] = {
                key: str(abs(Decimal(dfull[dkey]) - Decimal(add_dec[key])))[:30]
                for key, dkey in (("R_phi", "R_phi_dec"), ("R2", "R2_dec"),
                                  ("R_J", "R_J_dec"), ("R_full", "R_full_dec"),
                                  ("HminusL", "HminusL_dec"))}
            rec["decimal70_full_trie_equals_additive_within_1e-60"] = all(
                abs(Decimal(dfull[dkey]) - Decimal(add_dec[key]))
                < Decimal("1e-60")
                for key, dkey in (("R_phi", "R_phi_dec"), ("R2", "R2_dec"),
                                  ("R_J", "R_J_dec"), ("R_full", "R_full_dec"),
                                  ("HminusL", "HminusL_dec")))
            print(f"{pname}: decimal full trie Rphi={dfull['R_phi_dec']} "
                  f"wall={rec['decimal70_full_trie_wall_s']:.2f}s "
                  f"eq_add={rec['decimal70_full_trie_equals_additive_within_1e-60']}",
                  flush=True)
        else:
            rec["decimal70_full_trie_equals_additive_within_1e-60"] = None
        # brief checks
        chk = {}
        chk["rank"] = {"ours": len(R), "brief": spec["rank"],
                       "ok": len(R) == spec["rank"]}
        chk["pivots"] = {"ours": list(piv), "brief": spec["pivots"],
                         "ok": list(piv) == spec["pivots"]}
        chk["D"] = {"ours": len(Dprod), "brief": spec["D"],
                    "ok": len(Dprod) == spec["D"] and len(Ddir) == spec["D"]}
        chk["hitting_bad"] = {
            "ours": rec["hitting_bad_brute_all_nonzero"], "brief": 0,
            "ok": rec["hitting_bad_brute_all_nonzero"] == 0}
        for k in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
            chk[k] = {"ours_full_trie": stp[k], "ours_additive": addm[k],
                      "ours_decimal70_additive": add_dec[k],
                      "brief": spec[k], "diff_float_minus_brief": stp[k] - spec[k],
                      "ok": abs(stp[k] - spec[k]) < 5e-12}
        rec["checks_vs_brief"] = chk
        rec["all_checks_ok"] = (
            rec["input_is_canonical_rref"] and len(R) == spec["rank"]
            and list(piv) == spec["pivots"]
            and len(Dprod) == spec["D"] and len(Ddir) == spec["D"]
            and rec["D_signed_set_equals_product"]
            and rec["D_weight_max_abs_diff_direct_vs_product"] < 1e-15
            and rec["hitting_bad_brute_all_nonzero"] == 0
            and maxres == 0 and maxwdiff < 1e-15
            and all(v < SCALAR_DIFF_TOL
                    for v in rec["max_abs_diff_additive_vs_full_trie"].values())
            and all(v < SCALAR_DIFF_TOL for v in
                    rec["level_array_max_abs_diffs_additive_vs_full_trie"].values())
            and all(v < SCALAR_DIFF_TOL
                    for v in rec["max_abs_diff_direct_vs_product_trie"].values())
            and all(c["ok"] for c in chk.values())
            and rec.get("decimal70_full_trie_equals_additive_within_1e-60", True)
            is not False)
        rec["wall_s"] = time.time() - t
        res["products"][pname] = rec
        print(f"{pname}: D product={len(Dprod)} direct={len(Ddir)} "
              f"set_equal={rec['D_signed_set_equals_product']} "
              f"dir_wall={rec['D_direct_mitm_wall_s']:.2f}s", flush=True)
        print(f"{pname}: full float Rphi={stp['R_phi']!r} R2={stp['R2']!r} "
              f"RJ={stp['R_J']!r} Rfull={stp['R_full']!r} "
              f"H-L={stp['HminusL']!r}", flush=True)
        print(f"{pname}: additive   Rphi={addm['R_phi']!r} R2={addm['R2']!r} "
              f"RJ={addm['R_J']!r} Rfull={addm['R_full']!r} "
              f"H-L={addm['HminusL']!r}", flush=True)
        print(f"{pname}: dec additive {add_dec}", flush=True)
        print(f"{pname}: all_checks_ok={rec['all_checks_ok']} "
              f"wall={rec['wall_s']:.2f}s", flush=True)
        (OUT / "01_verification.json").write_text(json.dumps(res, indent=2))
    res["all_products_ok"] = all(v["all_checks_ok"]
                                 for v in res["products"].values())

    # ------------------------------------------------------------------
    # 3. old records (historical comparison) from own evaluator
    # ------------------------------------------------------------------
    print("=== old records ===", flush=True)
    res["old_records"] = {}
    old_D = dict(D)
    old_fst = dict(fst)
    old_fdec = dict(fdec)
    for oname, spec in OLD_RECORDS.items():
        t = time.time()
        parts = spec["factors"]
        # compute factor objects if missing (all four factors are in FACTORS)
        Kp = own.build_block_diag([FACTORS[p] for p in parts])
        n = len(Kp[0])
        rr = own.rref_mod7(Kp)
        assert rr is not None
        R, piv = rr
        rec = {"name": oname, "factors": parts, "n": n, "rank": len(R),
               "pivots": list(piv),
               "input_is_canonical_rref": [list(r) for r in R] ==
               [[int(x) % 7 for x in r] for r in Kp]}
        Kp_rref = [list(r) for r in R]
        if not args.no_brute_old:
            th = time.time()
            rec["hitting_bad_brute_all_nonzero"] = own.hitting_bad_brute(Kp_rref)
            rec["hitting_nonzero_total"] = 7 ** len(R) - 1
            rec["hitting_brute_wall_s"] = time.time() - th
        # additive metrics from factor float stats
        addm = own.additive_metrics([old_fst[p] for p in parts])
        rec["additive_metrics"] = scalar_dict(addm)
        import decimal
        decimal.getcontext().prec = 75
        add_dec = {}
        for key, dkey in (("R_phi", "R_phi_dec"), ("R2", "R2_dec"),
                          ("R_J", "R_J_dec"), ("R_full", "R_full_dec"),
                          ("HminusL", "HminusL_dec")):
            add_dec[key] = str(sum((Decimal(old_fdec[p][dkey]) for p in parts),
                                   Decimal(0)))[:85]
        rec["additive_decimal70"] = add_dec
        rec["additive_decimal70_float"] = {k: float(v) for k, v in add_dec.items()}
        # full float product-D trie (independent of additive identity)
        Dprod = old_D[parts[0]]
        for p in parts[1:]:
            Dprod = own.product_D(Dprod, old_D[p])
        rec["D_size_product"] = len(Dprod)
        stp = own.sequential_stats(Dprod, n=n)
        rec["full_product_D_trie"] = scalar_dict(stp)
        rec["max_abs_diff_additive_vs_full_trie"] = {
            k: abs(addm[k] - stp[k]) for k in SCALARS}
        rec["checks_vs_brief"] = {}
        for k in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
            if "brief_" + k in spec:
                rec["checks_vs_brief"][k] = {
                    "ours_full_trie": stp[k],
                    "ours_decimal70_additive": add_dec[k],
                    "brief": spec["brief_" + k],
                    "diff_float_minus_brief": stp[k] - spec["brief_" + k],
                    "ok": abs(stp[k] - spec["brief_" + k]) < 5e-11}
        rec["all_checks_ok"] = (
            rec["input_is_canonical_rref"]
            and all(v < SCALAR_DIFF_TOL
                    for v in rec["max_abs_diff_additive_vs_full_trie"].values())
            and all(c["ok"] for c in rec["checks_vs_brief"].values())
            and rec.get("hitting_bad_brute_all_nonzero", 0) == 0)
        rec["wall_s"] = time.time() - t
        res["old_records"][oname] = rec
        print(f"{oname}: rank={len(R)} D={len(Dprod)} "
              f"Rphi={stp['R_phi']!r} R2={stp['R2']!r} RJ={stp['R_J']!r} "
              f"Rfull={stp['R_full']!r} H-L={stp['HminusL']!r} "
              f"ok={rec['all_checks_ok']} wall={rec['wall_s']:.2f}s", flush=True)
        print(f"   dec additive Rphi={add_dec['R_phi']}", flush=True)

    # ------------------------------------------------------------------
    # 4. comparisons new vs old
    # ------------------------------------------------------------------
    res["comparisons"] = {}
    pairs = [("n21", "old_n21_D563_K6min"),
             ("n24", "old_n24_D563_n9C1")]
    for pname, oname in pairs:
        new = res["products"][pname]
        old = res["old_records"][oname]
        cmp = {"new": pname, "old": oname,
               "new_D": new["D_size_product"], "old_D": old["D_size_product"],
               "new_rank": new["rank"], "old_rank": old["rank"]}
        for k in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
            nv = new["full_product_D_trie"][k]
            ov = old["full_product_D_trie"][k]
            nd = Decimal(new["additive_decimal70"][k])
            od = Decimal(old["additive_decimal70"][k])
            cmp[k] = {
                "new_float": nv, "old_float": ov,
                "new_minus_old_float": nv - ov,
                "new_decimal70_additive": str(nd)[:85],
                "old_decimal70_additive": str(od)[:85],
                "new_minus_old_decimal70": str(nd - od)[:50],
                "improves_lower_is_better": bool(nv < ov),
            }
        res["comparisons"][pname] = cmp
        print(f"compare {pname} vs {oname}:", flush=True)
        for k in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
            print(f"   {k}: new={cmp[k]['new_float']!r} "
                  f"old={cmp[k]['old_float']!r} "
                  f"diff={cmp[k]['new_minus_old_float']!r} "
                  f"improves={cmp[k]['improves_lower_is_better']}", flush=True)

    res["all_old_ok"] = all(v["all_checks_ok"]
                            for v in res["old_records"].values())
    res["all_ok"] = bool(res["all_factors_ok"] and res["all_products_ok"]
                         and res["all_old_ok"])
    res["wall_s"] = time.time() - t0
    (OUT / "01_verification.json").write_text(json.dumps(res, indent=2))
    print(f"ALL_OK={res['all_ok']} wall={res['wall_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
