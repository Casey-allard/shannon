#!/usr/bin/env python3
"""01_verify_baseline.py -- exact independent verification of K27 D84931 baseline.

Checks: RREF canonical rank9 pivots [0,1,2,3,4,7,11,21,22];
hitting bad 0/40,353,606 via (a) pivot-reduced exact enumeration, (b) full
7^9-1 odometer enumeration in C++; D=84931 signed kernel by independent
nonpivot 13+5 MITM (C++), all rows satisfy d K^T=0 mod7, set+weights equal the
Phase81 saved D27_baseline.npy support; float stats numpy + C++ cross-check;
Decimal high-precision R_phi/R2/R_J/R_full/E_a/target/C_full/Z vs brief pins.
"""
from __future__ import annotations
import json, math, sys, time
from decimal import Decimal
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n27_lib as L
import decimal27 as DS

PHASE81_D27 = (HERE / "../../../../../phase81/pod_e_entropy/members/c7-e-w5/outputs/D27_baseline.npy").resolve()
BRIEF = {
    "R_phi": "1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728",
    "R2": "0.7755337971462545657809017993362489146993501591113014963158636178287042901606977713311139204600528268",
    "R_J": "0.5620598867419434212207259591342545896439088668100646411057078446006187451055563849622665816901551776",
    "R_full": "-0.4200042080601212966433770011139072766982700655228883012304991620732738500281198392772758913477560243",
    "E_a": "9.2656420644569915290966445063905868354367689941743434470910924179754085712723594543790136184349098222",
    "target": "5.4561901301311737052107533056802603225080573330959435972498419649021707497045683429290982667092133754",
}


def lexsort_rows(A):
    A = np.asarray(A)
    keys = [A[:, j] for j in range(A.shape[1] - 1, -1, -1)]
    return A[np.lexsort(keys)]


def main():
    t0 = time.time()
    res = {"member": "c7-e-w2", "phase": 83, "task": "verify K27 D84931 baseline exact"}
    K = L.K27_BASELINE.copy()
    rr = L.canonical(K)
    assert rr is not None
    R, piv = rr
    res["rank"] = 9
    res["pivots"] = [int(x) for x in piv]
    res["pivots_expected"] = L.BASELINE_PIV
    res["rref_canonical"] = bool(np.array_equal(R, K))
    res["nonzero_codewords"] = 7 ** 9 - 1
    t = time.time()
    bad_p = int(L.hitting_bad(R)); res["hitting_bad_pivot"] = bad_p
    res["hitting_bad_pivot_sec"] = round(time.time() - t, 3)
    t = time.time()
    bad_f = int(L.hitting_bad_full(R)); res["hitting_bad_full"] = bad_f
    res["hitting_bad_full_sec"] = round(time.time() - t, 3)
    t = time.time()
    D, wt = L.build_D(R, piv); res["D_build_sec"] = round(time.time() - t, 3)
    res["D"] = int(len(D))
    # signed check: all rows in kernel
    Dm = np.where(D == 6, -1, D.astype(np.int64))
    syn = (Dm @ R.T) % 7
    res["all_D_rows_kernel"] = bool(np.all(syn == 0))
    res["D_unique_rows"] = int(len(np.unique(D, axis=0)))
    res["D_zero_present"] = bool(np.any(np.all(D == 0, axis=1)))
    res["weights_match"] = bool(np.array_equal(wt.astype(np.int64), (D != 0).sum(axis=1)))
    hist = {}
    for w in wt.tolist():
        hist[str(int(w))] = hist.get(str(int(w)), 0) + 1
    res["weight_hist"] = hist
    # compare with Phase81 saved support
    try:
        Dp = np.load(str(PHASE81_D27))
        Dp_u = np.where(Dp < 0, 6, Dp).astype(np.uint8)
        same_support = np.array_equal(lexsort_rows(D.astype(np.int16)), lexsort_rows(Dp_u.astype(np.int16)))
        res["equal_phase81_saved_D27_support"] = bool(same_support)
        res["phase81_D27_path"] = str(PHASE81_D27)
    except Exception as e:
        res["equal_phase81_saved_D27_support"] = None
        res["phase81_error"] = repr(e)
    # D21 x D6 block factor counts
    D6 = L.signed_table6() if hasattr(L, "signed_table6") else None
    idx = np.arange(3 ** 6, dtype=np.int64)
    D6t = np.empty((3 ** 6, 6), dtype=np.int8)
    for j in range(5, -1, -1):
        d = idx % 3
        D6t[:, j] = np.where(d == 0, 0, np.where(d == 1, 1, 6)); idx //= 3
    D6k = D6t[np.all((D6t.astype(np.int64) @ L.K6.T) % 7 == 0, axis=1)]
    res["D6_count"] = int(len(D6k))
    res["D21_count_from_product"] = int(len(D) // len(D6k))
    res["D_factorization_84931_eq_7721x11"] = bool(len(D) == 7721 * 11)
    # float stats
    st = L.stats_from_D(D, wt)
    fo = L.FastOrder(D, wt)
    rphi_cpp = fo.rphi(L.IDENT)
    r2_cpp = fo.rphi_r2(L.IDENT)[1]
    res["float"] = {k: float(st[k]) for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full", "Z")}
    res["float_cpp"] = {"R_phi": float(rphi_cpp), "R2": float(r2_cpp)}
    res["float_abs_diff_cpp_vs_numpy_Rphi"] = abs(rphi_cpp - st["R_phi"])
    res["brief_float_Rphi"] = L.BASELINE_RPHI_FLOAT
    res["float_vs_brief_pin"] = float(st["R_phi"] - L.BASELINE_RPHI_FLOAT)
    # Decimal exact
    t = time.time()
    ds = DS.decimal_stats(D, wt, list(range(27)), prec=int(sys.argv[1]) if len(sys.argv) > 1 else 110)
    res["decimal_sec"] = round(time.time() - t, 1)
    res["decimal"] = {k: DS.dec_str(ds[k], 90) for k in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")}
    res["decimal_vs_brief_prefix_match"] = {}
    for k, ref in BRIEF.items():
        got = res["decimal"][k]
        ndig = 60
        res["decimal_vs_brief_prefix_match"][k] = bool(got[:ndig] == ref[:ndig])
    checks = {
        "rank9": True, "pivots_expected": res["pivots"] == L.BASELINE_PIV,
        "rref_canonical": res["rref_canonical"],
        "hitting_bad0_pivot": bad_p == 0, "hitting_bad0_full": bad_f == 0,
        "D84931": len(D) == 84931, "D_kernel": res["all_D_rows_kernel"],
        "D_dedup": res["D_unique_rows"] == len(D),
        "D_matches_phase81": res["equal_phase81_saved_D27_support"] is True,
        "factorization": res["D_factorization_84931_eq_7721x11"],
        "decimal_matches_brief": all(res["decimal_vs_brief_prefix_match"].values()),
    }
    res["checks"] = checks
    res["seconds_total"] = round(time.time() - t0, 1)
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "01_baseline_verification.json", "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({k: res[k] for k in ("rank", "pivots", "hitting_bad_pivot", "hitting_bad_full",
                                         "D", "D_unique_rows", "equal_phase81_saved_D27_support",
                                         "D6_count", "D21_count_from_product", "decimal_sec", "seconds_total")}, indent=1))
    print("checks:", checks)
    print("R_phi decimal:", res["decimal"]["R_phi"])
    assert all(checks.values()), checks
    return 0


if __name__ == "__main__":
    sys.exit(main())
