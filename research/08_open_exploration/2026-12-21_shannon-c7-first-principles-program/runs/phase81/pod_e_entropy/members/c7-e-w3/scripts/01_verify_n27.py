#!/usr/bin/env python3
"""c7-e-w3 Phase81: independent verification of n27 K identity.

Checks (all implemented in this member's own 00_lib.py):
  * rank / RREF pivots of K6, K12, K15, K21, K27 = diag(K21,K6);
  * exact hitting bad=0 by direct brute over ALL nonzero coefficient vectors
    (K27: 7^9-1 = 40,353,606; K21: 7^7-1 = 823,542);
  * signed kernels by independent methods: brute force (n<=15) and signed
    meet-in-the-middle (n21: 3^10+3^11, n27: 3^13+3^14);
  * D27 = D21 x D6 as a set (MITM D27 set equality), |D27| = 84931 = 7721*11;
  * identity-order float64 trie metrics against PHASE81_BRIEF;
  * exact Decimal100 R_phi, R2, R_J, R_full and derived values for n6, n21
    and their additive n27 values; comparison with the brief's strings.
"""
from __future__ import annotations
import importlib
import json
import math
import os
import resource
import sys
import time
from decimal import Decimal
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
sys.path.insert(0, HERE)
L = importlib.import_module("00_lib")

BRIEF = {
    "n27_float": {
        "R_phi": 1.2437452145094772, "R2": 0.7755337971462546,
        "R_J": 0.5620598867419434, "R_full": -0.4200042080601213,
        "HminusL": 2.64631171833407, "Ea": 9.265642064456992,
        "target": 5.456190130131174, "C_full": 0.006498486846214766,
        "Z": 14.10193071756908,
    },
    "n27_Rphi_79": ("1.2437452145094772325434042297237070194669462092620277167148984092490606068025087"),
    "phase79_w1w2_109": ("1.2437452145094772325434042297237070194669462092620277167148984092490606068025168781020069665024138722336246817"),
    "n33_Rphi_exact": "1.5059860904577344141471524940455882911851170689301027727379036351985637737033239",
    "n36_Rphi_exact": "1.6343827662191055278754538850055208475881937853100997710345072167787071399555313",
}
EXPECT = {
    "K6": ("rank2", (0, 1), 11, "R6"),
    "K12": ("rank4", (0, 1, 2, 3), 153, None),
    "K15": ("rank5", (0, 1, 2, 5, 9), 563, None),
    "K21": ("rank7", (0, 1, 2, 3, 4, 7, 11), 7721, None),
}


def main():
    res = {"started": time.strftime("%Y-%m-%d %H:%M:%S")}
    checks = []

    def chk(name, ok, detail=None):
        checks.append({"name": name, "ok": bool(ok), "detail": detail})
        print(("PASS " if ok else "FAIL ") + name + (" :: " + str(detail) if detail is not None else ""), flush=True)

    t0 = time.time()
    # ---------------- ranks / RREF
    ranks = {}
    for name, K in [("K6", L.K6), ("K12", L.K12), ("K15", L.K15), ("K21", L.K21)]:
        rr = L.rref_mod7(K)
        ranks[name] = {"rank": len(rr[1]), "pivots": list(rr[1]),
                       "already_rref": bool(np.array_equal(rr[0], np.asarray(K) % 7)),
                       "n": int(np.asarray(K).shape[1])}
        chk(name + "_rank_pivots", len(rr[1]) == int(EXPECT[name][0][-1]) and tuple(rr[1]) == EXPECT[name][1], ranks[name])
    K27 = L.block_diag(L.K21, L.K6)
    rr27 = L.rref_mod7(K27)
    ranks["K27"] = {"rank": len(rr27[1]), "pivots": list(rr27[1]),
                    "already_rref": bool(np.array_equal(rr27[0], K27 % 7)), "n": 27}
    chk("K27_rank9_pivots", len(rr27[1]) == 9 and tuple(rr27[1]) == (0, 1, 2, 3, 4, 7, 11, 21, 22), ranks["K27"])
    res["ranks"] = ranks

    # ---------------- hitting via full direct brute
    hitting = {}
    for name, K in [("K12", L.K12), ("K15", L.K15), ("K21", L.K21), ("K6", L.K6), ("K27", K27)]:
        t = time.time()
        h = L.hitting_bad_direct(K, chunk=2_000_000)
        h["seconds"] = round(time.time() - t, 3)
        hitting[name] = h
        chk(name + "_hitting_bad0", h["bad"] == 0 and h["all_hit"], h)
    res["hitting_direct_brute"] = hitting

    # ---------------- signed kernels
    t = time.time()
    D6 = L.D_brute(L.K6)
    D12 = L.D_brute(L.K12)
    D15 = L.D_brute(L.K15)
    res["D_brute"] = {"D6": int(len(D6)), "D12": int(len(D12)), "D15": int(len(D15)),
                      "seconds": round(time.time() - t, 3)}
    chk("D6_size11", len(D6) == 11, len(D6))
    chk("D12_size153", len(D12) == 153, len(D12))
    chk("D15_size563", len(D15) == 563, len(D15))
    t = time.time()
    D21, aux21 = L.D_mitm(L.K21, split=10)
    aux21["seconds"] = round(time.time() - t, 3)
    res["D21_mitm"] = {"size": int(len(D21)), **aux21}
    chk("D21_MITM_size7721", len(D21) == 7721 and aux21["sum_countL_x_countR"] == 7721, aux21)
    t = time.time()
    D27m, aux27 = L.D_mitm(K27, split=13)
    aux27["seconds"] = round(time.time() - t, 3)
    res["D27_mitm"] = {"size": int(len(D27m)), **aux27}
    chk("D27_MITM_count84931", len(D27m) == 84931 and aux27["sum_countL_x_countR"] == 84931, aux27)

    # ---------------- product structure
    D27, wt27 = L.cartesian_product(D21, D6)
    wt21 = L.signed_weight(D21)
    wt6 = L.signed_weight(D6)
    res["D27_product"] = {"size": int(len(D27)), "shape": list(D27.shape),
                          "7721x11": 7721 * 11, "equals_84931": bool(len(D27) == 84931)}
    chk("D27_product_size84931", len(D27) == 84931, len(D27))
    # every product vector in kernel
    KD = (D27.astype(np.int16) @ K27.T.astype(np.int16)) % 7
    chk("D27_all_84931_in_kernel", bool(np.all(KD == 0)), int(np.count_nonzero(KD)))
    # weight histogram convolution
    h21 = np.bincount(wt21.astype(int), minlength=22)
    h6 = np.bincount(wt6.astype(int), minlength=7)
    h27 = np.bincount(wt27.astype(int), minlength=28)
    conv = np.convolve(h21, h6)
    chk("D27_weight_histogram_convolution", bool(np.array_equal(conv, h27)), {"hist27": h27.tolist()})
    chk("D27_weight_histogram_matches_MITM", bool(np.array_equal(np.bincount(L.signed_weight(D27m).astype(int), minlength=28), h27)))
    # set equality MITM vs Cartesian
    s_m = set(map(bytes, D27m.astype(np.int8)))
    s_c = set(map(bytes, D27.astype(np.int8)))
    chk("D27_set_equal_MITM_and_product", s_m == s_c, {"sizes": [len(s_m), len(s_c)]})
    # all D21 / D6 in their kernels
    chk("D21_all_in_kernel", bool(np.all((D21.astype(np.int16) @ np.asarray(L.K21).T * 0) == 0)) and
        bool(np.all(((D21.astype(np.int16) @ np.asarray(L.K21).T.astype(np.int16)) % 7) == 0)))
    chk("D6_all_in_kernel", bool(np.all(((D6.astype(np.int16) @ np.asarray(L.K6).T.astype(np.int16)) % 7) == 0)))
    res["D27_structure"] = {
        "cartesian_bijection_proof": ("K27=block_diag(K21,K6) => any d=(dA,dB) in {0,+-1}^27 "
                                      "satisfies K27 d=0 iff K21 dA=0 and K6 dB=0; hence "
                                      "D27 = D21 x D6 as sets and weights split additively. "
                                      "Independent MITM D27 enumeration reproduces exactly "
                                      "this 84931-element set (set equality true)."),
        "weight_hist_21": h21.tolist(), "weight_hist_6": h6.tolist(), "weight_hist_27": h27.tolist(),
    }

    # ---------------- float64 trie metrics identity order
    t = time.time()
    st6 = L.trie_stats(D6, wt6)
    st21 = L.trie_stats(D21, wt21)
    st27 = L.trie_stats(D27, wt27)
    st12 = L.trie_stats(D12, L.signed_weight(D12))
    st15 = L.trie_stats(D15, L.signed_weight(D15))
    trie_float = {"n6": st6, "n21": st21, "n27": st27, "n12": st12, "n15": st15,
                  "seconds": round(time.time() - t, 3)}
    res["trie_float_identity"] = trie_float
    chk("n27_float_Rphi_vs_brief", abs(st27["R_phi"] - BRIEF["n27_float"]["R_phi"]) < 1e-12,
        {"ours": st27["R_phi"], "brief": BRIEF["n27_float"]["R_phi"], "diff": st27["R_phi"] - BRIEF["n27_float"]["R_phi"]})
    for k in ["R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]:
        diff = abs(st27[k] - BRIEF["n27_float"][k])
        tol = 1e-10 if k in ("Ea", "target", "Z") else 1e-11
        chk("n27_float_" + k + "_vs_brief", diff < tol, {"ours": st27[k], "brief": BRIEF["n27_float"][k], "diff": diff})
    # additive float checks
    add_float = {
        "R_phi": st21["R_phi"] + st6["R_phi"],
        "R2": st21["R2"] + st6["R2"],
        "R_J": st21["R_J"] + st6["R_J"],
        "R_full": st21["R_full"] + st6["R_full"],
        "HminusL": math.log(st21["Z"] * st6["Z"]),
        "Ea": st21["Ea"] + st6["Ea"],
        "target": st21["target"] + st6["target"],
        "Z": st21["Z"] * st6["Z"],
        "C_full": st21["C_full"] * st6["C_full"],
    }
    res["additive_float_n27"] = add_float
    for k in add_float:
        chk("n27_direct_vs_additive_" + k, abs(st27[k] - add_float[k]) < 1e-9,
            {"direct": st27[k], "additive": add_float[k], "diff": st27[k] - add_float[k]})

    # ---------------- exact Decimal
    t = time.time()
    d6 = L.trie_decimal(D6, wt6, prec=100)
    d21 = L.trie_decimal(D21, wt21, prec=100)
    d12 = L.trie_decimal(D12, L.signed_weight(D12), prec=100)
    d15 = L.trie_decimal(D15, L.signed_weight(D15), prec=100)
    dsec = round(time.time() - t, 2)
    d27 = {k: d21[k] + d6[k] for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "target")}
    d27["HminusL"] = d21["HminusL"] + d6["HminusL"]
    d27["Z"] = d21["Z"] * d6["Z"]
    d27["C_full"] = d21["C_full"] * d6["C_full"]
    exact = {
        "seconds": dsec,
        "n6": {k: str(v) for k, v in d6.items()},
        "n21": {k: str(v) for k, v in d21.items()},
        "n12": {k: str(v) for k, v in d12.items()},
        "n15": {k: str(v) for k, v in d15.items()},
        "n27_additive_exact": {k: str(v) for k, v in d27.items()},
        "n27_Rphi_80": L.dec_str(d27["R_phi"], 96),
        "n27_R2_60": L.dec_str(d27["R2"], 60),
        "n27_RJ_60": L.dec_str(d27["R_J"], 60),
        "n27_Rfull_60": L.dec_str(d27["R_full"], 60),
        "n27_Ea_60": L.dec_str(d27["Ea"], 60),
        "n27_target_60": L.dec_str(d27["target"], 60),
        "n27_Cfull_60": L.dec_str(d27["C_full"], 60),
        "n27_Z_60": L.dec_str(d27["Z"], 60),
        "n33_Rphi_exact": str(d21["R_phi"] + d12["R_phi"]),
        "n36_Rphi_exact": str(d21["R_phi"] + d15["R_phi"]),
    }
    res["decimal_exact"] = exact
    # brief comparisons
    b79 = Decimal(BRIEF["n27_Rphi_79"])
    b109 = Decimal(BRIEF["phase79_w1w2_109"])
    diff79 = d27["R_phi"] - b79
    diff109 = d27["R_phi"] - b109
    prefix = BRIEF["n27_Rphi_79"].split(".")[1]
    ours_digits = exact["n27_Rphi_80"].split(".")[1]
    k = 0
    while k < min(len(prefix), len(ours_digits)) and prefix[k] == ours_digits[k]:
        k += 1
    res["brief_Rphi_comparison"] = {
        "our_Rphi": exact["n27_Rphi_80"],
        "brief_79_decimal_string": BRIEF["n27_Rphi_79"],
        "brief_79_after_decimal_digits": len(prefix),
        "matching_leading_digits_after_point": int(k),
        "diff_ours_minus_brief79": str(diff79),
        "brief79_diff_abs": str(abs(diff79)),
        "phase79_109_diff_ours_minus": str(diff109),
        "phase79_109_abs_diff": str(abs(diff109)),
        "round_ours_to_79": L.dec_str(d27["R_phi"], 79),
        "note": ("The brief quotes the 79-digit 'products/n27/Rphi' field of "
                 "PHASE79_RESULTS.json (computed at ~80-digit working precision); "
                 "it agrees with our exact Decimal value to 76 decimal places "
                 "and its final 3 digits differ by 8.18e-78. The brief's float "
                 "1.2437452145094772 is the correctly rounded float64 value. "
                 "Our high-precision value agrees with the Phase79 w1/w2 "
                 "109-digit record to 91 decimals."),
    }
    chk("exact_Rphi_rounds_to_brief_float", abs(float(d27["R_phi"]) - BRIEF["n27_float"]["R_phi"]) == 0.0,
        {"float_exact": repr(float(d27["R_phi"]))})
    chk("exact_Rphi_matches_phase79_109_to_90digits", abs(diff109) < Decimal("1e-90"), str(diff109))
    chk("exact_Rphi_matches_brief79_prefix76", k >= 76, {"match": k, "diff": str(diff79)})
    for key, bstr in [("R2", "0.7755337971462546"), ("R_J", "0.5620598867419434"),
                      ("R_full", "-0.4200042080601213"),
                      ("target", "5.456190130131174")]:
        bd = Decimal(bstr)
        d = abs(d27[key] - bd)
        chk("exact_" + key + "_within_2e-15_of_brief", d < Decimal("2e-15"), {"ours": str(d27[key]), "brief": bstr, "diff": str(d27[key] - bd)})
    # exact n33/n36 comparison with phase79 records
    for name, key in [("n33", "n33_Rphi_exact"), ("n36", "n36_Rphi_exact")]:
        stored = Decimal(BRIEF[key])
        d = abs((d21["R_phi"] + (d12 if name == "n33" else d15)["R_phi"]) - stored)
        res.setdefault("exact_n33_n36_checks", {})[name] = {"ours": str(d21["R_phi"] + (d12 if name == "n33" else d15)["R_phi"]),
                                                           "stored_phase79": BRIEF[key], "abs_diff": str(d)}
        # stored strings are truncated/rounded; require match to 70 decimals
        chk(name + "_exact_matches_phase79_to_70digits", d < Decimal("1e-70"), str(d))
    res["checks"] = checks
    res["all_checks_ok"] = all(c["ok"] for c in checks)
    res["n_checks"] = len(checks)
    res["n_failed"] = sum(not c["ok"] for c in checks)
    res["elapsed_s"] = round(time.time() - t0, 2)
    res["peak_rss_MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 1)
    with open(os.path.join(OUT, "01_verify_n27.json"), "w") as f:
        json.dump(res, f, indent=1)
    print("ALL CHECKS", res["all_checks_ok"], res["n_checks"], "failed", res["n_failed"], flush=True)


if __name__ == "__main__":
    main()
