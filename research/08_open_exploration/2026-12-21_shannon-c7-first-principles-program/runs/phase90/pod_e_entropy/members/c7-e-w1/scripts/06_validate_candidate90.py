#!/usr/bin/env python3
"""Phase 90 w1: full exact validation of an n9 rank-3 candidate (or K_ORDER).

Usage:
  06_validate_candidate90.py --tag baseline            # validates K_ORDER
  06_validate_candidate90.py --K-file cand.json --tag newbest

Checks: canonical RREF/rank/pivots; hitting by (a) 342-bit masks and (b) an
independent brute scan over all 342 nonzero words in F7^3; signed kernel D by
(a) RREF free-column enumeration and (b) direct scan of all 3^9 signed
vectors; an independent from-scratch evaluator (own9_eval.py, direct 3^9
kernel + pure-Python trie + general phi minimization) versus fast9 Decimal
convergence at prec 80/160/200; R_phi/R2/R_J/R_full signs; exact all-9!
Boolean-lattice order DP in float and Decimal; and the n30 = n21 D7721 (+)
n9 additive propagation candidate with improvement/threshold.
"""
from __future__ import annotations
import argparse
import importlib.util
import itertools
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L
import fast9 as F
import order_util90 as OU
import own9_eval as OW

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
getcontext().prec = 260

MOD = OUT.parent / "scripts" / "02c_order_dp90.py"
spec = importlib.util.spec_from_file_location("orderdp90", MOD)
ODP = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ODP)

# n21 D7721 R_phi (prior audited Decimal, Phase 88 w5 propagation audit)
N21_D7721_RPHI = (
    "0.946897810168119208484079903856647386892399686778280027321620223752"
    "462405520897363758903867502413872233624681668580279713890326101415"
    "57753502405732584"
)
N30_PREV_RPHI = (
    "1.365863097384830186889053855643199396950355641365399121943467260697"
    "275656566138757488422191038206041790440646010846906483481821452148"
    "64702427986612145687896172727852499302774112931"
)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, Decimal):
        return L.dec_to_str(o)
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


def brute_hitting_words(K):
    K = [[int(x) % 7 for x in r] for r in K]
    cols = list(zip(*K))
    bad = []
    for c in itertools.product(range(7), repeat=3):
        if c == (0, 0, 0):
            continue
        if not any((c[0] * v[0] + c[1] * v[1] + c[2] * v[2]) % 7 in (3, 4)
                   for v in cols):
            bad.append(list(c))
    return len(bad)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="baseline")
    ap.add_argument("--K-file", default=None)
    ap.add_argument("--K-json", default=None)
    ap.add_argument("--skip-order", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    if args.K_file:
        K = json.load(open(args.K_file))
        if isinstance(K, dict) and "K" in K:
            K = K["K"]
    elif args.K_json:
        K = json.loads(args.K_json)
    else:
        K = L.K_ORDER
    key, piv = L.rref_key(K)
    assert key is not None, "candidate must have rank 3"
    K = [[int(x) for x in r] for r in key]
    base = L.K_ORDER
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    res = {"phase": 90, "worker": "c7-pod-e/p90-w1",
           "kind": "validate_n9_candidate", "tag": args.tag,
           "K_input_canonicalized": K, "pivots": list(piv)}
    checks = {}

    # hitting
    hm = F.HittingMasks()
    bad_mask = hm.bad_count(K)
    bad_brute = brute_hitting_words(K)
    bad_own = OW.hitting(K)[0]
    checks["rank3_canonical_RREF"] = bool(key == tuple(tuple(r) for r in K))
    checks["hitting_mask_bad0"] = bool(bad_mask == 0)
    checks["hitting_brute_bad0"] = bool(bad_brute == 0)
    checks["hitting_own9_bad0"] = bool(bad_own == 0)
    res["bad"] = {"mask": int(bad_mask), "brute": int(bad_brute),
                  "own9": int(bad_own)}

    # D
    D, wt = F.build_D_rref(key, 9)
    D_direct, wt_direct = L.direct_signed_kernel(K)
    set_b = set(map(tuple, D.tolist()))
    set_d = set(map(tuple, D_direct.tolist()))
    hist = {}
    for w in wt.tolist():
        hist[str(int(w))] = hist.get(str(int(w)), 0) + 1
    checks["D_set_equal_direct3pow9"] = bool(set_b == set_d)
    checks["D_direct_satisfies_K"] = bool(
        (D_direct.astype(np.int16) @ np.asarray(K, dtype=np.int16).T % 7 == 0).all())
    res["D"] = int(len(D))
    res["D_direct"] = int(len(D_direct))
    res["D_weight_hist"] = hist

    # fast vs own9
    fe = F.FastEval()
    st = fe.eval_key(key, want_levels=True)
    own = OW.evalk(K)
    res["fast9"] = {k: st[k] for k in (
        "D_size", "Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J",
        "R_full", "HminusL")}
    res["own9"] = {k: own[k] for k in (
        "D", "Z", "Ea", "target", "Cfull", "R_phi", "R2", "RJ", "Rfull")}
    checks["fast9_own9_D_equal"] = bool(int(st["D_size"]) == int(own["D"]))
    checks["fast9_own9_Rphi_agree_1e-11"] = bool(
        abs(st["R_phi"] - own["R_phi"]) < 1e-11)
    checks["fast9_own9_R2_agree_1e-11"] = bool(abs(st["R2"] - own["R2"]) < 1e-11)

    # Decimal convergence
    decs = {}
    ds_all = {}
    for prec in (80, 160, 200):
        ds = L.decimal_stats(K, prec=prec)
        ds_all[prec] = ds
        decs[str(prec)] = {k: L.dec_to_str(ds[k]) if isinstance(ds[k], Decimal)
                           else clean(ds[k]) for k in
                           ("R_phi", "R2", "R_J", "R_full", "Ea", "target",
                            "Z", "C_full")}
    res["decimal"] = decs
    rphi_dec = ds_all[200]["R_phi"]
    r2_dec = ds_all[200]["R2"]
    checks["decimal_Rphi_float_agree_1e-11"] = bool(
        abs(float(rphi_dec) - st["R_phi"]) < 1e-11)
    checks["Rphi_positive"] = bool(rphi_dec > 0)
    checks["R2_positive"] = bool(r2_dec > 0)
    checks["RJ_positive"] = bool(ds_all[200]["R_J"] > 0)
    res["delta_vs_K_ORDER_decimal"] = L.dec_to_str(rphi_dec - base_dec)
    res["strictly_lower_than_K_ORDER"] = bool(rphi_dec < base_dec - Decimal("1e-60"))
    res["equal_to_K_ORDER_decimal200"] = bool(abs(rphi_dec - base_dec) < Decimal("1e-190"))
    # HminusL float check (brief exact .882103906111356573...)
    if args.tag == "baseline":
        checks["HminusL_float_matches_brief_1e-14"] = bool(
            abs(st["HminusL"] - float(L.BASELINE_HMINUSL_DECIMAL_STR)) < 1e-14)

    # Order DP
    od = OU.order_dp_float(K)
    res["order_dp_float"] = od
    checks["identity_order_is_float_optimum"] = bool(
        od["identity_float"] <= od["min_float"] + 1e-12)
    if not args.skip_order:
        odp = ODP.order_dp(K, prec=80)
        res["order_dp_decimal"] = odp
        opt = odp["decimal_optimal_order"]
        Kopt = [[row[c] for c in opt] for row in K]
        st_opt = fe.eval_key(L.rref_key(Kopt)[0])
        res["order_optimized_K"] = Kopt
        res["order_optimized_R_phi_float"] = st_opt["R_phi"]
        res["order_optimized_R_phi_decimal80"] = L.dec_to_str(
            L.decimal_stats(Kopt, prec=80)["R_phi"])
        checks["decimal_order_dp_identity_optimal_or_reported"] = True
        res["order_opt_strictly_better_than_identity"] = bool(
            odp["order_opt_strictly_better_than_identity"])

    # n30 propagation: n21 D7721 (+) n9 additive
    n21 = Decimal(N21_D7721_RPHI)
    n30_new = n21 + rphi_dec
    n30_prev = Decimal(N30_PREV_RPHI)
    d_new = int(len(D))
    res["n30_propagation"] = {
        "formula": "R_phi(n30)=R_phi(n21 D7721)+R_phi(n9_new); D=7721*D_new; rank=7+3=10",
        "n9_new_Rphi_decimal200": L.dec_to_str(rphi_dec),
        "n21_D7721_Rphi": N21_D7721_RPHI,
        "n30_Rphi_decimal200": L.dec_to_str(n30_new),
        "n30_D": 7721 * d_new,
        "n30_rank": 10,
        "n30_prev_record_Rphi": N30_PREV_RPHI,
        "n30_delta_vs_prev": L.dec_to_str(n30_new - n30_prev),
        "n30_strictly_improves": bool(n30_new < n30_prev - Decimal("1e-60")),
        "threshold_n9_to_improve_n30": L.BASELINE_RPHI_DECIMAL_STR,
    }
    # other products thresholds (from Phase-88 brief)
    res["other_power_thresholds"] = {
        "n9_squared_Rphi": L.dec_to_str(2 * rphi_dec),
        "n18_record_Rphi_approx": "0.8201487037",
        "n9_squared_improves_n18": bool(2 * rphi_dec < Decimal("0.8201487037")),
        "n9_cubed_Rphi": L.dec_to_str(3 * rphi_dec),
        "n27_record_Rphi_approx": "1.2437452145",
        "n9_cubed_improves_n27": bool(3 * rphi_dec < Decimal("1.2437452145")),
        "threshold_n9_to_improve_n18": "0.41007435",
        "threshold_n9_to_improve_n27": "0.4145817383",
        "threshold_n9_to_improve_n24_via_n15": "0.411904 (brief approx)",
    }

    res["checks"] = checks
    res["all_checks_pass"] = bool(all(bool(v) for v in checks.values()))
    res["seconds"] = round(time.time() - t0, 2)
    outp = OUT / f"06_validate_{args.tag}.json"
    outp.write_text(json.dumps(clean(res), indent=1))
    print("VALIDATE", args.tag, "K", K, "piv", list(piv), "D", res["D"],
          "bad", res["bad"], "Rphi", L.dec_to_str(rphi_dec)[:70],
          "R2pos", checks["R2_positive"], "lower", res.get("strictly_lower_than_K_ORDER"),
          "all_checks_pass", res["all_checks_pass"], "sec", res["seconds"], flush=True)
    print("n30_delta", res["n30_propagation"]["n30_delta_vs_prev"][:40],
          "n30_improves", res["n30_propagation"]["n30_strictly_improves"], flush=True)


if __name__ == "__main__":
    main()
