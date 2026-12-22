#!/usr/bin/env python3
"""p86-w2: independent exact verification of the K12 D153 n12 baseline.

Checks (all exact arithmetic over F7 where applicable):
  * K12 is canonical RREF, rank 4, pivots [0,1,2,3]
  * hitting: bad 0 / 2400 by 2400-bit column masks AND by direct enumeration
    of all 2400 nonzero codewords
  * D = signed kernel: size 153, weight histogram, exact set equality between
    RREF free-column enumeration and a brute scan of all 3^12 signed vectors
  * float trie metrics; Decimal80 and Decimal120 R_phi/R2/R_J/R_full
  * exact subset-DP over all 12! orders on the fixed D
"""
from __future__ import annotations
import hashlib
import itertools
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n12_lib as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

BRIEF_RPHI_DEC = "0.5590882802896152056630725901889"


def brute_D(K):
    """Direct exact scan of all 3^12 signed vectors d in {-1,0,1}^12."""
    K = np.asarray(K, dtype=np.int64)
    t = np.arange(3 ** 12, dtype=np.int64)
    D = np.empty((3 ** 12, 12), dtype=np.int8)
    for j in range(11, -1, -1):
        r = t % 3
        t = t // 3
        D[:, j] = np.where(r == 0, -1, np.where(r == 1, 0, 1)).astype(np.int8)
    keep = np.zeros(len(D), dtype=bool)
    chunk = 60000
    for s in range(0, len(D), chunk):
        e = min(len(D), s + chunk)
        V = (D[s:e].astype(np.int64) @ K.T) % 7
        keep[s:e] = np.all(V == 0, axis=1)
    return D[keep], np.count_nonzero(D[keep], axis=1).astype(np.int16)


def main():
    t0 = time.time()
    res = {}
    K = L.K12
    key, piv = L.rref_key_from_cols(L.mat_to_cols(K))
    A, piv2 = L.rref_mod7(K)
    res["K12"] = K
    res["rref_equals_K12"] = bool(A == [[x % 7 for x in row] for row in K])
    res["rank"] = len(piv2)
    res["pivots"] = list(piv2)
    res["rank4"] = bool(len(piv2) == 4)
    # hitting
    cols = L.baseline_cols()
    bad_mask = L.cols_hit_count(cols)
    res["hitting_bad_masks"] = int(bad_mask)
    res["hitting_bad_expected"] = 0
    V = (L.COEFFS.astype(np.int64) @ np.asarray(K, dtype=np.int64)) % 7
    hit = (V == 3) | (V == 4)
    hits = hit.sum(axis=1)
    res["hitting_direct_bad"] = int(np.sum(hits == 0))
    res["hitting_nonzero_words"] = int(len(V))
    res["hit_hist"] = np.bincount(hits, minlength=13).tolist()
    res["has_zero_codeword"] = bool(np.sum(np.all(V == 0, axis=1)) > 0)
    # D
    D, wt = L.D_from_rref(key)
    res["D_size_rref"] = int(len(D))
    res["D_weight_hist_rref"] = np.bincount(wt, minlength=13).tolist()
    Db, wtb = brute_D(K)
    res["D_size_brute"] = int(len(Db))
    res["D_weight_hist_brute"] = np.bincount(wtb, minlength=13).tolist()
    s1 = set(map(tuple, D.tolist()))
    s2 = set(map(tuple, Db.tolist()))
    res["D_sets_equal_rref_vs_brute"] = bool(s1 == s2)
    res["D_brute_scanned"] = int(3 ** 12)
    res["D_sha256_sorted"] = hashlib.sha256(
        repr(sorted(s1)).encode()).hexdigest()
    # float metrics
    fr = L.trie_stats(D, wt)
    res["float"] = {k: float(fr[k]) for k in
                    ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                     "C_full", "Z", "D_size")}
    # Decimal
    dec = {}
    for prec in (80, 120):
        d = L.trie_decimal(D, wt, prec=prec)
        dec[prec] = {k: L.dec_str(d[k], 100) for k in
                     ("R_phi", "R2", "R_J", "R_full", "HminusL")}
    res["decimal"] = dec
    res["brief_Rphi_prefix"] = BRIEF_RPHI_DEC
    res["decimal_Rphi_matches_brief_prefix"] = bool(
        dec[80]["R_phi"].startswith(BRIEF_RPHI_DEC))
    res["decimal80_120_Rphi_agree_90digits"] = bool(
        dec[80]["R_phi"][:92] == dec[120]["R_phi"][:92])
    # order DP
    dp = L.best_order_phi(D, wt)
    res["order_dp"] = {
        "opt_order": [int(x) for x in dp["order"]],
        "opt_R_phi_float": float(dp["R_phi_opt"]),
        "identity_R_phi_float": float(fr["R_phi"]),
        "float_delta_opt_minus_identity": float(dp["R_phi_opt"] - fr["R_phi"]),
    }
    # alt order exact Decimal tie check
    alt = [0, 1, 8, 3, 4, 11, 10, 9, 7, 6, 5, 2]
    da = L.trie_decimal(D, wt, order=alt, prec=80)
    res["alt_order_identity_tie_decimal_delta"] = str(
        da["R_phi"] - L.trie_decimal(D, wt, prec=80)["R_phi"])
    res["seconds"] = round(time.time() - t0, 3)
    res["checks"] = {
        "rank4_pivots": bool(res["rank4"] and res["pivots"] == [0, 1, 2, 3]),
        "rref_canonical": bool(res["rref_equals_K12"]),
        "hitting_bad0_masks": bool(res["hitting_bad_masks"] == 0),
        "hitting_bad0_direct": bool(res["hitting_direct_bad"] == 0),
        "D163_equals_153": bool(res["D_size_rref"] == 153 and
                                res["D_size_brute"] == 153),
        "D_sets_equal": bool(res["D_sets_equal_rref_vs_brute"]),
        "weight_hist_equal": bool(res["D_weight_hist_rref"] ==
                                  res["D_weight_hist_brute"]),
        "decimal_prefix": bool(res["decimal_Rphi_matches_brief_prefix"]),
        "decimal_converged": bool(res["decimal80_120_Rphi_agree_90digits"]),
        "order_identity_optimal_float_1e-12": bool(
            abs(res["order_dp"]["float_delta_opt_minus_identity"]) < 1e-12),
    }
    (OUT / "01_baseline.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ("checks", "float", "decimal")},
                     indent=1))
    print("seconds", res["seconds"])


if __name__ == "__main__":
    main()
