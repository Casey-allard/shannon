#!/usr/bin/env python3
"""p91-w2 independent exact validation of an n27 rank9 or n18 rank6 candidate.

Checks: rank/RREF/pivots, exact full hitting scan (40,353,606 words for n27,
117,648 for n18), exact D via MITM, D digest, float64 trie metrics, fast
Decimal180 trie metrics, delta vs baseline factor/record.
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
from decimal import getcontext
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import dec91 as DC

OUT = HERE.parent / "outputs"
BASE27_DEC = L.BASE_RPHI_DEC180


def metrics_validate(K, label, which, out_path=None):
    t0 = time.time()
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    res = {"label": label, "which": which, "shape": [int(r), int(n)], "K": K.tolist()}
    R, piv = L.rref_mod7(K)
    res["rank"] = len(piv)
    res["pivots"] = [int(x) for x in piv]
    res["rref"] = R.tolist()
    if which == "n27":
        exp_rank = 9
        exp_total = 40353606
        base_R = 1.2391139908767391
        base_dec = BASE27_DEC
    else:
        exp_rank = 6
        exp_total = 117648
        Dref, wref, _ = L.D_rref(L.K18 if which == "n18" else L.K9)
        br = L.trie_stats(Dref, wref)["R_phi"]
        base_R = float(br)
        base_dec = None
    res["expected_rank"] = exp_rank
    res["rank_ok"] = bool(len(piv) == exp_rank)
    # hit
    h = L.hitting_scan(K)
    res["hitting"] = {"bad": h["bad"], "total": h["total"], "ok": (h["bad"] == 0 and h["total"] == exp_total)}
    # D exact MITM
    t1 = time.time()
    D, wt = L.D_mitm(K)
    res["D"] = int(len(D))
    res["D_digest_lex_plus1"] = L.D_sha256(D)
    res["D_seconds"] = round(time.time() - t1, 3)
    st = L.trie_stats(D, wt)
    res["float"] = {k: float(st[k]) for k in ("D_size", "Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full", "HminusL")}
    res["float_delta_vs_baseline"] = float(st["R_phi"] - base_R)
    res["strictly_lower_float"] = bool(st["R_phi"] < base_R - 1e-11)
    dec = DC.trie_decimal_fast(D, wt, prec=180)
    res["decimal"] = {k: L.dec_str(dec[k], 80) for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z")}
    if base_dec is not None:
        frac = len(base_dec) - 2
        s = format(dec["R_phi"], "f")[:2 + frac]
        res["decimal_matches_baseline_prefix"] = bool(s == base_dec)
    res["R2_positive"] = bool(dec["R2"] > 0)
    res["Rphi_positive"] = bool(dec["R_phi"] > 0)
    res["Rphi_le_zero"] = bool(dec["R_phi"] <= 0)
    res["seconds"] = round(time.time() - t0, 2)
    if out_path:
        with open(out_path, "w") as f:
            json.dump(res, f, indent=1)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", required=True)
    ap.add_argument("--which", default="n27", choices=["n27", "n18"])
    ap.add_argument("--label", default="candidate")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    with open(args.json) as f:
        d = json.load(f)
    if "K" in d:
        K = d["K"]
    elif "best_K" in d:
        K = d["best_K"]
    else:
        K = d
    r = metrics_validate(K, args.label, args.which, args.out)
    print("VALIDATE", args.label, "rank", r["rank"], "hitbadtotal", r["hitting"]["bad"], r["hitting"]["total"],
          "D", r["D"], "Rphi", r["float"]["R_phi"], "delta", r["float_delta_vs_baseline"],
          "dec", r["decimal"]["R_phi"][:70])


if __name__ == "__main__":
    main()
