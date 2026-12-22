#!/usr/bin/env python3
"""Phase 78 c7-e-w3: exact Decimal-80 check of float-level R_phi ties found in
02_guidance (non-sign-gauge equal Hamming-1 edits) and 03_shear (equal shears).

For each candidate: build K' (single-entry edit or column shear), compute exact
D' via own_lib.mitm_D, compare weight histogram and trie node counts with
baseline, compute Decimal-80 R_phi/R2/R_J/R_full, and compare against the
verified baseline Decimal-80. Writes outputs/06_exact_tie_check.json.
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import baseline_data as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
KEYS = ["R_phi", "R2", "R_J", "R_full"]
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def main():
    t_all = time.time()
    getcontext().prec = 110
    K = np.array(A.K_D7721, dtype=np.int64) % 7
    D = L.mitm_D(K)
    base_tf = L.trie_float(D, want_levels=True)
    wh0 = np.sort(np.count_nonzero(D, axis=1))
    with open(os.path.join(OUT, "01_verify_baseline.json")) as fh:
        o1 = json.load(fh)
    base_dec = {k: Decimal(o1["decimal80"][k]) for k in KEYS}
    base_dec80 = {k: o1["decimal80"][k] for k in KEYS}

    cands = []
    for (i, j, v) in [(2, 20, 2), (0, 20, 5), (2, 7, 1), (4, 15, 2)]:
        cands.append(("hamming1", {"edit": [i, j, v]}, "hamming1_edit"))
    for (j, k, a) in [(3, 5, 6), (9, 4, 4), (20, 0, 3), (0, 18, 3)]:
        cands.append(("shear", {"shear": [j, k, a]}, "shear"))

    results = []
    for kind, param, label in cands:
        t0 = time.time()
        if kind == "hamming1":
            i, j, v = param["edit"]
            Kp = K.copy()
            Kp[i, j] = v
        else:
            j, k, a = param["shear"]
            Kp = K.copy()
            Kp[:, j] = (K[:, j] + a * K[:, k]) % 7
        Dp = L.mitm_D(Kp)
        tf = L.trie_float(Dp, want_levels=True)
        w = np.sort(np.count_nonzero(Dp, axis=1))
        td = L.trie_decimal(Dp, prec=80)
        dec = {k: dstr(td[k], 80) for k in KEYS}
        tol = Decimal("1e-65")
        diffs = {k: str(td[k] - base_dec[k]) for k in KEYS}
        below = {k: bool(td[k] < base_dec[k] - tol) for k in KEYS}
        within_tol = {k: bool(abs(td[k] - base_dec[k]) <= tol) for k in KEYS}
        results.append({
            "kind": kind, "param": param, "label": label,
            "D_size": int(Dp.shape[0]),
            "weight_hist_equal": bool(np.array_equal(w, wh0)),
            "trie_nodes_equal": bool(list(tf["nodes"]) == list(base_tf["nodes"])),
            "R_phi_float": float(tf["R_phi"]),
            "decimal80": dec,
            "delta_vs_baseline_decimal": diffs,
            "within_1e-65_of_baseline_decimal": within_tol,
            "strictly_below_baseline": below,
            "secs": round(time.time() - t0, 2),
        })
        print(kind, param, "D", Dp.shape[0], "nodesEq", results[-1]["trie_nodes_equal"],
              "Rphi", dec["R_phi"], "dRphi", diffs["R_phi"], flush=True)

    chk("all_candidate_tie_checks_have_D_size_7721_and_same_nodes",
        all(r["D_size"] == 7721 and r["trie_nodes_equal"] and r["weight_hist_equal"]
            for r in results),
        [{ "kind": r["kind"], "param": r["param"], "D": r["D_size"],
           "nodesEq": r["trie_nodes_equal"], "wEq": r["weight_hist_equal"]}
         for r in results])
    chk("no_candidate_strictly_below_baseline_decimal_R_phi",
        all(not r["strictly_below_baseline"]["R_phi"] for r in results),
        [{ "kind": r["kind"], "param": r["param"],
           "dRphi": r["delta_vs_baseline_decimal"]["R_phi"]} for r in results])
    chk("no_candidate_strictly_below_baseline_decimal_R2_J_full",
        all(not r["strictly_below_baseline"][k] for r in results for k in KEYS),
        {str(r["param"]): r["strictly_below_baseline"] for r in results})

    out = {
        "phase": 78, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "06_exact_tie_check.py",
        "baseline_decimal80": base_dec80,
        "candidates": results,
        "exact_R_phi_equal_to_baseline": [str(r["param"]) for r in results
                                          if r["delta_vs_baseline_decimal"]["R_phi"] == "0"],
        "R_phi_within_1e-65_of_baseline": [str(r["param"]) for r in results
                                           if r["within_1e-65_of_baseline_decimal"]["R_phi"]],
        "no_candidate_strictly_below_baseline_decimal": all(
            not r["strictly_below_baseline"][k] for r in results for k in KEYS),
        "no_overclaim": ("Exact Decimal-80 check of representative float-level ties only; "
                         "confirms no new best among these representatives; not a proof "
                         "about every float tie or the full neighbourhood."),
        "secs": round(time.time() - t_all, 2),
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "06_exact_tie_check.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
