#!/usr/bin/env python3
"""40_exact_validate.py -- independent exact validation of an n27 candidate.

Checks rank9, exact hitting (C++ pivot-restricted + Python numpy pivot-restricted;
optional full direct 7^9 enumeration), D materialization (C++ MITM + Python MITM
cross-check), float stats, and high-precision Decimal Rphi/R2/RJ/Rfull.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n27lib as L
import n27fast as F

OUT = HERE.parent / "outputs"


def digest_rows(D):
    a = np.ascontiguousarray(D, dtype=np.int8)
    order = np.lexsort(a.T[::-1])
    return hashlib.sha256(a[order].tobytes()).hexdigest()


def load_K(path):
    with open(path) as f:
        obj = json.load(f)
    if isinstance(obj, list):
        return np.array(obj, dtype=np.int64) % 7
    if isinstance(obj, dict):
        for key in ("K_rows", "K", "rows", "best_K"):
            if key in obj:
                v = obj[key]
                if isinstance(v, dict):
                    v = v.get("K_rows", v.get("K"))
                return np.array(v, dtype=np.int64) % 7
        if "best" in obj:
            return load_K_obj(obj["best"])
        if "K_rows" in obj.get("best", {}):
            return np.array(obj["best"]["K_rows"], dtype=np.int64) % 7
    raise SystemExit("cannot load K from " + path)


def load_K_obj(obj):
    if isinstance(obj, list):
        return np.array(obj, dtype=np.int64) % 7
    for key in ("K_rows", "K", "rows"):
        if key in obj:
            return np.array(obj[key], dtype=np.int64) % 7
    raise SystemExit("no K")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--label", default="candidate")
    ap.add_argument("--prec", type=int, default=100)
    ap.add_argument("--direct", action="store_true")
    ap.add_argument("--no-python-D", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    K = load_K(args.candidate)
    res = {"label": args.label, "candidate": str(args.candidate),
           "decimal_prec": args.prec}
    rr = L.rref_mod7(K)
    assert rr is not None, "rank < 9"
    R, piv = rr
    res["K_is_RREF"] = bool(np.array_equal(R, K % 7))
    res["rank"] = len(piv)
    res["pivots"] = list(piv)
    res["K_rows"] = R.tolist()
    t = time.time(); bc = F.hit_bad(R, piv); tc = time.time() - t
    t = time.time(); bp = L.hit_bad_pivots(R, piv); tp = time.time() - t
    res["hit_bad_cpp"] = bc
    res["hit_bad_python_pivot"] = bp
    res["hit_seconds"] = {"cpp": round(tc, 2), "python": round(tp, 2)}
    assert bc == 0 and bp == 0, "not hitting"
    if args.direct:
        t = time.time(); bd = L.hit_bad_direct(R); td = time.time() - t
        res["hit_bad_direct_full"] = int(bd)
        res["hit_direct_total"] = 7 ** 9 - 1
        res["hit_direct_seconds"] = round(td, 1)
        assert bd == 0, "direct hit failed"
    # D C++ + Python cross-check
    t = time.time(); sc = F.buildD_stats(R, want_D=True); tc = time.time() - t
    D, wt = sc["D"], sc["wt"]
    res["D_cpp"] = int(len(D))
    res["D_digest_cpp"] = digest_rows(D)
    res["D_cpp_seconds"] = round(tc, 2)
    res["all_rows_in_signed_kernel"] = bool(np.all((D.astype(np.int64) @ R.T) % 7 == 0))
    res["unique_rows"] = int(len(np.unique(D, axis=0)))
    if not args.no_python_D:
        t = time.time(); Dp, wtp = L.buildD(R); tpy = time.time() - t
        res["D_python"] = int(len(Dp))
        res["D_python_seconds"] = round(tpy, 2)
        res["D_digests_equal"] = bool(digest_rows(Dp) == res["D_digest_cpp"])
        assert res["D_digests_equal"]
    res["stats_float_cpp"] = {k: float(sc[k]) for k in
                              ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")}
    stp = L.stats_fast(D, wt)
    res["stats_float_python"] = {k: float(stp[k]) for k in
                                 ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")}
    # Decimal
    t = time.time()
    dec = L.trie_decimal_fast(D, wt, None, prec=args.prec)
    res["decimal_seconds"] = round(time.time() - t, 1)
    res["R_phi_decimal"] = L.dec_to_str(dec["R_phi"])
    res["R2_decimal"] = L.dec_to_str(dec["R2"])
    res["R_J_decimal"] = L.dec_to_str(dec["R_J"])
    res["R_full_decimal"] = L.dec_to_str(dec["R_full"])
    res["E_a_decimal"] = L.dec_to_str(dec["Ea"])
    res["target_decimal"] = L.dec_to_str(dec["target"])
    res["C_full_decimal"] = L.dec_to_str(dec["C_full"])
    res["Z_decimal"] = L.dec_to_str(dec["Z"])
    # compare against baseline Decimal (from outputs/00_baseline_verification.json)
    bl_path = OUT / "00_baseline_verification.json"
    if bl_path.exists() and args.prec <= 170:
        with open(bl_path) as _f:
            bl = json.load(_f)
        if "R_phi_decimal" in bl and "E" not in bl["R_phi_decimal"]:
            old = getcontext().prec
            getcontext().prec = args.prec + 40
            bstr = bl["R_phi_decimal"]
            if len(bstr) > args.prec + 20:
                bstr = bstr[:args.prec + 20]
            base_dec = Decimal(bstr)
            delta = dec["R_phi"] - base_dec
            getcontext().prec = old
            tol = Decimal(10) ** (-(args.prec - 10))
            res["baseline_R_phi_decimal"] = bl["R_phi_decimal"]
            res["delta_vs_baseline_decimal"] = L.dec_to_str(delta)
            res["precision_tolerance"] = L.dec_to_str(tol)
            res["strictly_below_baseline_meaningful"] = bool(delta < -tol)
            res["exact_tie_within_tol"] = bool(abs(delta) < tol)
    res["elapsed_seconds"] = round(time.time() - t0, 1)
    outp = OUT / f"validate_{args.label}.json"
    L.save_json(outp, res)
    print(json.dumps({k: res[k] for k in res if k not in ("K_rows",)}, indent=1, default=str))


if __name__ == "__main__":
    main()
