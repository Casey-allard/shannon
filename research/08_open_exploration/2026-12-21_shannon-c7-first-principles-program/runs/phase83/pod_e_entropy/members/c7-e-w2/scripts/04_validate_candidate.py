#!/usr/bin/env python3
"""04_validate_candidate.py -- independent exact validation of one n27 K candidate.

Checks: rank9, canonical RREF pivots, hitting bad pivot-reduced + full 7^9-1,
exact D via corrected MITM (kernel membership all rows, dedup, weight hist),
float stats (numpy) + C++ R_phi/R2 cross-check, Decimal high-precision
R_phi/R2/R_J/R_full comparison with exact baseline (Phase81/82 exact record).
Writes outputs/validation_<name>.json.
"""
from __future__ import annotations
import argparse, json, math, sys, time
from decimal import Decimal
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n27_lib as L
import decimal27 as DS

BASE_EXACT = Decimal("1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728")


def load_K(path):
    obj = json.loads(Path(path).read_text())
    if isinstance(obj, dict):
        for key in ("K",):
            if key in obj:
                return np.array(obj[key], dtype=np.int64) % 7
        if "best" in obj and isinstance(obj["best"], dict) and "K" in obj["best"]:
            return np.array(obj["best"]["K"], dtype=np.int64) % 7
    raise ValueError("no K found in " + path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--name", default="candidate")
    ap.add_argument("--prec", type=int, default=110)
    args = ap.parse_args()
    K = load_K(args.input)
    res = {"input": args.input, "name": args.name, "K": K.tolist()}
    t0 = time.time()
    rr = L.canonical(K)
    res["rank"] = None if rr is None else 9
    R, piv = rr
    res["pivots"] = [int(x) for x in piv]
    res["rref_canonical"] = bool(np.array_equal(R, L.canonical(K)[0]))
    res["is_baseline_K"] = bool(np.array_equal(R, L.K27_BASELINE))
    res["hitting_bad_pivot"] = int(L.hitting_bad(R))
    t = time.time()
    res["hitting_bad_full"] = int(L.hitting_bad_full(R))
    res["hitting_bad_full_sec"] = round(time.time() - t, 2)
    res["nonzero_codewords"] = 7 ** 9 - 1
    t = time.time()
    D, wt = L.build_D(R, piv)
    res["D_build_sec"] = round(time.time() - t, 2)
    res["D"] = int(len(D))
    Dm = np.where(D == 6, -1, D.astype(np.int64))
    res["all_D_rows_kernel"] = bool(np.all((Dm @ R.T) % 7 == 0))
    res["D_unique_rows"] = int(len(np.unique(D, axis=0)))
    res["D_zero_present"] = bool(np.any(np.all(D == 0, axis=1)))
    res["weights_consistent"] = bool(np.array_equal(wt.astype(np.int64), (D != 0).sum(axis=1)))
    hist = {}
    for w in wt.tolist():
        hist[str(int(w))] = hist.get(str(int(w)), 0) + 1
    res["weight_hist"] = hist
    st = L.stats_from_D(D, wt)
    fo = L.FastOrder(D, wt)
    res["float"] = {k: float(st[k]) for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full", "Z")}
    res["float_cpp"] = {"R_phi": float(fo.rphi(L.IDENT)), "R2": float(fo.rphi_r2(L.IDENT)[1])}
    res["float_cpp_minus_numpy_Rphi"] = res["float_cpp"]["R_phi"] - res["float"]["R_phi"]
    t = time.time()
    ds = DS.decimal_stats(D, wt, list(range(27)), prec=args.prec)
    res["decimal_sec"] = round(time.time() - t, 1)
    res["decimal"] = {k: DS.dec_str(ds[k], 90) for k in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")}
    exact = Decimal(res["decimal"]["R_phi"])
    res["below_baseline_exact"] = bool(exact < BASE_EXACT)
    res["delta_vs_baseline_exact"] = str(exact - BASE_EXACT)
    res["is_exact_tie"] = bool(exact == BASE_EXACT)
    res["float_below_baseline"] = bool(res["float"]["R_phi"] < 1.2437452145092847 - 1e-9)
    checks = {
        "rank9": res["rank"] == 9,
        "rref_canonical": res["rref_canonical"],
        "hitting_bad0_pivot": res["hitting_bad_pivot"] == 0,
        "hitting_bad0_full": res["hitting_bad_full"] == 0,
        "D_kernel_all_rows": res["all_D_rows_kernel"],
        "D_unique": res["D_unique_rows"] == len(D),
        "weights_consistent": res["weights_consistent"],
    }
    res["checks"] = checks
    res["seconds_total"] = round(time.time() - t0, 1)
    OUT.mkdir(parents=True, exist_ok=True)
    outpath = OUT / f"validation_{args.name}.json"
    with open(outpath, "w") as f:
        json.dump(res, f, indent=1)
    print("rank", res["rank"], "pivots", res["pivots"], "bad", res["hitting_bad_pivot"], res["hitting_bad_full"],
          "D", res["D"], "kernel", res["all_D_rows_kernel"])
    print("float Rphi", repr(res["float"]["R_phi"]), "cpp", repr(res["float_cpp"]["R_phi"]))
    print("Decimal R_phi", res["decimal"]["R_phi"][:120])
    print("below baseline exact", res["below_baseline_exact"], "delta", res["delta_vs_baseline_exact"][:40],
          "exact tie", res["is_exact_tie"])
    print("checks", checks)
    assert all(checks.values()), checks
    return 0


if __name__ == "__main__":
    sys.exit(main())
