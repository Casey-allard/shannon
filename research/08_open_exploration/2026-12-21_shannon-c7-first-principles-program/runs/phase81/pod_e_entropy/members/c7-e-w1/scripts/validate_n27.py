#!/usr/bin/env python3
"""validate_n27.py -- exact validation of the n27 baseline K27 / D27 / order.

Checks:
  * K27 block diag(K21, K6) is canonical RREF over F7, rank 9, pivots
    [0,1,2,3,4,7,11,21,22].
  * Hitting: K21 brute 0 / 823542, K6 brute 0 / 48, and full brute over all
    7^9 - 1 = 40,353,606 nonzero coefficients of K27 -> bad 0.
  * D27 = D21 x D6 materialized exactly: |D21|=7721, |D6|=11, |D27|=84931,
    all rows unique, all in {0,1,6}, all in ker K27, weight histogram.
  * C++ trie evaluator vs pure-Python exact trie stats on identity order.
  * Decimal (prec=100, guard 125) exact baseline n27 and n21+n6 additivity.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n27_lib as L  # noqa: E402
import decimal_stats as DS  # noqa: E402


def ds(x, digits):
    with localcontext() as ctx:
        ctx.prec = 500
        return format(x.quantize(Decimal(1).scaleb(-digits)), "f")


def full_brute_hitting_n27(K, chunk=250000):
    Kf = np.asarray(K, dtype=np.float32) % 7
    total = 7 ** 9 - 1
    bad = 0
    hit = 0
    t0 = time.time()
    for st in range(1, total + 1, chunk):
        en = min(st + chunk, total + 1)
        idx = np.arange(st, en, dtype=np.int64)
        A = np.empty((len(idx), 9), dtype=np.int16)
        t = idx.copy()
        for j in range(8, -1, -1):
            A[:, j] = (t % 7).astype(np.int16)
            t //= 7
        V = np.rint(A.astype(np.float32) @ Kf).astype(np.int16) % 7
        ok = np.any((V == 3) | (V == 4), axis=1)
        hit += int(ok.sum())
        bad += int((~ok).sum())
    return {"nonzero_total": int(total), "bad": int(bad), "hit": int(hit),
            "all_hit": bad == 0, "sec": time.time() - t0}


def main():
    t0 = time.time()
    checks = []

    def check(cid, ok, detail=""):
        checks.append({"id": cid, "pass": bool(ok), "detail": str(detail)})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)

    K27 = L.K27
    rr = L.rref_mod7(K27)
    check("rref_rank9", rr is not None)
    R, piv = rr
    check("K27_is_canonical_rref", bool(np.array_equal(R, K27)))
    check("pivots", list(piv) == L.BRIEF_PIVOTS, list(piv))
    check("rank9", R.shape == (9, 27))
    check("block_diag",
          bool(np.all(K27[:7, 21:] == 0) and np.all(K27[7:, :21] == 0)
               and np.array_equal(K27[:7, :21], L.K21)
               and np.array_equal(K27[7:, 21:], L.K6)))

    bad21, tot21 = L.hit_bad_small(L.K21)
    bad6, tot6 = L.hit_bad_small(L.K6)
    check("K21_hitting_brute_bad0_of_823542", bad21 == 0 and tot21 == 823542,
          f"bad={bad21}/{tot21}")
    check("K6_hitting_brute_bad0_of_48", bad6 == 0 and tot6 == 48,
          f"bad={bad6}/{tot6}")
    print("running full brute over 7^9-1=40,353,606 coefficients of K27 ...",
          flush=True)
    fb = full_brute_hitting_n27(K27)
    check("K27_full_brute_hitting_bad0_of_40353606",
          fb["bad"] == 0 and fb["nonzero_total"] == 40353606,
          json.dumps(fb))
    # structural proof of bad0: product code, both blocks hitting

    t1 = time.time()
    D21, w21 = L.build_D21()
    D6, w6 = L.build_D6()
    D27, w27 = L.materialize_D27()
    check("D21_size_7721", len(D21) == 7721, len(D21))
    check("D6_size_11", len(D6) == 11, len(D6))
    check("D27_size_84931", len(D27) == 84931 and len(w27) == 84931, len(D27))
    check("D27_rows_unique", len(np.unique(D27, axis=0)) == 84931)
    check("D27_weights_equal_nonzero_count",
          bool(np.array_equal(w27.astype(int), (D27 != 0).sum(axis=1).astype(int))))
    check("D27_in_kernel_K27",
          bool(np.all((D27.astype(np.int64) @ K27.T) % 7 == 0)))
    check("D21_in_kernel_K21",
          bool(np.all((D21.astype(np.int64) @ L.K21.T) % 7 == 0)))
    check("D6_in_kernel_K6",
          bool(np.all((D6.astype(np.int64) @ L.K6.T) % 7 == 0)))
    check("D27_symbols_0_1_6", bool(np.all(np.isin(D27, [0, 1, 6]))))
    check("D27_product_exact",
          bool(np.array_equal(
              D27,
              np.hstack([np.repeat(D21, len(D6), axis=0),
                         np.tile(D6, (len(D21), 1))]))))
    digest = hashlib.sha256(D27.tobytes()).hexdigest()
    hist = np.bincount(w27.astype(int)).tolist()
    print("D27 sha256", digest, "hist", hist, flush=True)

    # float evaluators
    fo = L.FastOrderEvalN(D27, w27)
    rphi_cpp = fo.rphi(list(range(27)))
    r2_cpp = fo.r2(list(range(27)))
    st_py = L.stats_py(D27, w27, list(range(27)))
    check("cpp_identity_Rphi_matches_brief_float",
          abs(rphi_cpp - L.BRIEF_RPHI) < 1e-9,
          f"cpp={rphi_cpp!r} brief={L.BRIEF_RPHI!r}")
    check("python_vs_cpp_Rphi_within_1e-9",
          abs(st_py["R_phi"] - rphi_cpp) < 1e-9,
          f"py={st_py['R_phi']!r} cpp={rphi_cpp!r}")
    check("python_vs_cpp_R2_within_1e-9",
          abs(st_py["R2"] - r2_cpp) < 1e-9,
          f"py={st_py['R2']!r} cpp={r2_cpp!r}")

    # Decimal exact: direct n27 and decomposition
    print("Decimal n27 identity (prec=100) ...", flush=True)
    s27 = DS.decimal_stats(D27, w27, list(range(27)), prec=100)
    print("Decimal n21 + n6 ...", flush=True)
    s21 = DS.decimal_stats(D21, w21, list(range(21)), prec=100)
    s6 = DS.decimal_stats(D6, w6, list(range(6)), prec=100)
    with localcontext() as ctx:
        ctx.prec = 300
        diffs = {k: s27[k] - s21[k] - s6[k]
                 for k in ["R_phi", "R2", "R_J", "R_full", "E_a", "target"]}
        diffs["C_full_ratio"] = s27["C_full"] - s21["C_full"] * s6["C_full"]
        diffs["Z_ratio"] = s27["Z"] - s21["Z"] * s6["Z"]
    for k, v in diffs.items():
        check("decimal_additive_" + k, abs(v) < Decimal("1e-80"), str(v))
    dec = {k: ds(s27[k], 80) for k in
           ["R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z"]}
    check("decimal_Rphi_prefix_matches_brief",
          dec["R_phi"].startswith("1.2437452145094772325434042297237070194669462092620277167148984092490606068025"),
          dec["R_phi"])
    res = {
        "member": "c7-pod-e/p81-w1", "n": 27, "K27": L.K27.tolist(),
        "pivots": list(piv), "rank": 9, "hitting_brute": fb,
        "D_sizes": {"D21": len(D21), "D6": len(D6), "D27": len(D27)},
        "D27_weight_histogram": hist,
        "D27_sha256": digest,
        "cpp_float": {"R_phi": rphi_cpp, "R2": r2_cpp},
        "python_float": L.compact_stats(st_py),
        "decimal_prec100": dec,
        "decimal_additivity_diff": {k: str(v) for k, v in diffs.items()},
        "checks": checks, "all_pass": all(c["pass"] for c in checks),
        "n_pass": sum(c["pass"] for c in checks), "n_checks": len(checks),
        "seconds": time.time() - t0,
    }
    with open(OUT / "final_validation.json", "w") as f:
        json.dump(res, f, indent=1)
    with open(OUT / "baseline_n27_candidate.json", "w") as f:
        json.dump({"K": L.K27.tolist(), "pivots": list(piv), "D": 84931,
                   "order": list(range(27)), "member": "c7-pod-e/p81-w1",
                   "note": "n27 = blockdiag(n21 D7721 RREF, n6best K2); identity block order"},
                  f, indent=1)
    print(f"all_pass={res['all_pass']} {res['n_pass']}/{res['n_checks']} seconds={time.time()-t0:.1f}",
          flush=True)


if __name__ == "__main__":
    main()
