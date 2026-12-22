#!/usr/bin/env python3
"""05_validate_candidate.py -- exact independent validation of best candidate
from outputs/best_overall.json (rank, pivots, hitting bad pivot+full+scalar,
MITM D count, float stats, Decimal120 R_phi/R2/RJ/Rfull).  Writes
outputs/05_validation.json and reports whether strictly below baseline exact."""
from __future__ import annotations
import argparse, json, math, sys, time
from decimal import Decimal
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n24_lib as L
import importlib.util
spec = importlib.util.spec_from_file_location("bv", HERE / "01_verify_baseline.py")
bv = importlib.util.module_from_spec(spec); spec.loader.exec_module(bv)
BASE_EXACT = Decimal("1.09938847312176953251820008484937054879264618057259351325549083436736793535198965194763266199834649088285299829078319846165701630")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=str(OUT / "best_overall.json"))
    ap.add_argument("--out", default=str(OUT / "05_validation.json"))
    ap.add_argument("--skip-scalar", action="store_true")
    args = ap.parse_args()
    with open(args.input) as f:
        obj = json.load(f)
    best = obj.get("best", obj)
    K = np.array(best["K"], dtype=np.int64) % 7
    res = {"input": args.input, "candidate_R_phi_recorded": best.get("R_phi"),
           "candidate_R_phi_cpp_recorded": best.get("R_phi_cpp"), "K": K.tolist(),
           "is_baseline_K": bool(np.array_equal(K, bv.K24))}
    t0 = time.time()
    rr = L.rref_mod7(K)
    res["rank"] = None if rr is None else int(len(rr[1]))
    res["pivots"] = None if rr is None else [int(x) for x in rr[1]]
    res["rref_canonical"] = bool(rr is not None and np.array_equal(rr[0], K))
    bad = L.hitting_bad(K); res["hitting_bad_pivot"] = int(bad)
    res["hitting_bad_full_enum"] = int(L.hitting_bad_full(K))
    res["nonzero_codewords"] = 7 ** 8 - 1
    if not args.skip_scalar:
        res["hitting_bad_scalar_pure_python"] = int(bv.hitting_bad_scalar(K))
    D, wt = L.buildD(K)
    res["D"] = int(len(D))
    res["D_mitm_seconds"] = round(time.time(), 3)
    hw = {}
    for w in wt.tolist():
        hw[str(int(w))] = hw.get(str(int(w)), 0) + 1
    res["weight_hist"] = hw
    st = L.stats_from_D(D, wt)
    res["float"] = {k: float(st[k]) for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full", "Z")}
    active = [i for i, c in enumerate(st["EC"]) if c < 1.0 - 1e-15]
    res["active_cols"] = active
    ds = bv.decimal_stats(D, wt, prec=120, active=active)
    res["decimal120"] = ds
    exact = Decimal(ds["R_phi"])
    res["below_baseline_exact"] = bool(exact < BASE_EXACT)
    res["delta_vs_baseline_exact"] = str(exact - BASE_EXACT)
    res["is_float_tie"] = bool(abs(float(exact) - float(BASE_EXACT)) < 1e-9)
    checks = {"rank8": res["rank"] == 8, "rref_canonical": res["rref_canonical"],
              "hitting_bad0_pivot": bad == 0, "hitting_bad0_full": res["hitting_bad_full_enum"] == 0}
    if not args.skip_scalar:
        checks["hitting_bad0_scalar"] = res["hitting_bad_scalar_pure_python"] == 0
    res["checks"] = checks
    res["seconds_total"] = round(time.time() - t0, 2)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=1)
    print("rank", res["rank"], "pivots", res["pivots"], "bad", bad, res["hitting_bad_full_enum"],
          "D", res["D"], "checks", checks)
    print("Decimal120 R_phi", ds["R_phi"][:130])
    print("below baseline exact", res["below_baseline_exact"], "delta", res["delta_vs_baseline_exact"][:30])
    assert all(checks.values()), checks
    return 0

if __name__ == "__main__":
    sys.exit(main())
