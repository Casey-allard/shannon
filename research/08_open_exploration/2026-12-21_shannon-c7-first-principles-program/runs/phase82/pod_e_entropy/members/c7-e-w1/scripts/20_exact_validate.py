#!/usr/bin/env python3
"""Exact validation of a candidate n24 K (rank8, hitting, D, Decimal stats)."""
from __future__ import annotations
import argparse, json, sys, time, itertools
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n24lib as L

BASE_R = "1.09938847312176953251820008484937054879264618057259351325549083436736793535198965194763266199834649084803807224798836814"


def load_K(path):
    with open(path) as f:
        obj = json.load(f)
    if isinstance(obj, list):
        return np.array(obj, dtype=np.int64) % 7
    for key in ("K", "K_rows", "best_K", "rows"):
        if key in obj:
            v = obj[key]
            if isinstance(v, dict):
                v = v.get("K", v.get("K_rows"))
            return np.array(v, dtype=np.int64) % 7
    if "best" in obj:
        b = obj["best"]
        for key in ("K", "K_rows"):
            if key in b:
                return np.array(b[key], dtype=np.int64) % 7
    raise SystemExit("no K in %s" % path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--label", default="candidate")
    ap.add_argument("--allow-baseline", action="store_true")
    ap.add_argument("--decimal-prec", type=int, default=120)
    args = ap.parse_args()
    t0 = time.time()
    K = load_K(args.candidate) if args.candidate else L.K24.copy()
    res = {"member": "c7-pod-e/p82-w1", "phase": 82, "label": args.label, "candidate": args.candidate}
    res["K_rows"] = K.tolist()
    rr = L.rref_mod7(K)
    assert rr is not None, "rank<8"
    R, piv = rr
    res["RREF_rows"] = R.tolist()
    res["rank"] = 8
    res["pivots"] = list(piv)
    res["is_RREF"] = bool(np.array_equal(R, K % 7))
    res["hitting_nonzero_total"] = 7 ** 8 - 1
    t = time.time(); badp = L.hit_bad_pivots(R, piv); res["hit_bad_pivots"] = int(badp); res["hit_seconds"] = round(time.time()-t, 3)
    t = time.time(); badd = L.hit_bad_direct(R); res["hit_bad_direct_7pow8"] = int(badd); res["hit_direct_seconds"] = round(time.time()-t, 3)
    res["hitting_pass"] = bool(badp == 0 and badd == 0)
    t = time.time(); D, wt = L.buildD(R); res["D_MITM_12_12"] = int(len(D)); res["D_seconds"] = round(time.time()-t, 3)
    res["wt_consistent"] = bool(np.array_equal(wt, (D != 0).sum(axis=1)))
    t = time.time(); D2, wt2 = L.buildD_13_11(R); res["D_MITM_13_11"] = int(len(D2)); res["D_13_11_seconds"] = round(time.time()-t, 3)
    d1 = sorted(map(lambda row: bytes((row % 7).astype(np.uint8)), D))
    d2 = sorted(map(lambda row: bytes((row % 7).astype(np.uint8)), D2))
    res["D_splits_equal_set"] = bool(d1 == d2)
    import hashlib
    res["D_digest"] = hashlib.sha256(b"".join(d1)).hexdigest()
    res["D_hist"] = {str(i): int(x) for i, x in enumerate(np.bincount(wt))}
    st = L.stats_fast(D, wt, 24)
    res["float_stats"] = {k: st[k] for k in ["D", "R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z"]}
    t = time.time()
    td = L.trie_decimal_fast(D, wt, prec=args.decimal_prec)
    res["decimal_seconds"] = round(time.time()-t, 2)
    res["decimal"] = {k: str(td[k]) for k in ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z", "HminusL"]}
    from decimal import Decimal, getcontext
    getcontext().prec = args.decimal_prec + 20
    res["decimal_R_phi_minus_baseline"] = str(td["R_phi"] - Decimal(BASE_R))
    res["decimal_R2_minus_baseline"] = str(td["R2"] - Decimal("0.68483021828534448484506662190415019896631418498289312067176975284710353845487789544009207612800227700873643183341023297"))
    res["R_phi_float_minus_baseline_float"] = st["R_phi"] - 1.0993884731214152
    res["strictly_below_baseline_decimal"] = bool(td["R_phi"] < Decimal(BASE_R))
    res["R_phi_le_zero"] = bool(td["R_phi"] <= 0)
    res["R2_negative"] = bool(td["R2"] < 0)
    res["seconds_total"] = round(time.time()-t0, 2)
    L.save_json(args.out, res)
    print(json.dumps({k: res[k] for k in ["label", "rank", "pivots", "hit_bad_pivots",
          "hit_bad_direct_7pow8", "D_MITM_12_12", "D_MITM_13_11", "D_splits_equal_set",
          "D_digest", "float_stats", "decimal_R_phi_minus_baseline",
          "strictly_below_baseline_decimal", "R_phi_le_zero", "R2_negative"]}, indent=1)[:3000])
    print("decimal R_phi:", res["decimal"]["R_phi"])
    print("SAVED", args.out)


if __name__ == "__main__":
    main()
