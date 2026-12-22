#!/usr/bin/env python3
"""p87-w2: independent exact verification of the K9 D41 n9 baseline record.

Checks (exact arithmetic over F7 where applicable):
  * K9 canonical RREF, rank 3, pivots [0,1,6]
  * hitting bad 0/342 by 342-bit column masks AND direct enumeration all 342
    nonzero codewords
  * D = signed kernel {d in {-1,0,1}^9 : sum_j d_j v_j = 0 mod 7}:
    RREF free-column enumeration (3^6=729) vs brute scan (3^9=19683) exact set
    equality, size 41, weight histogram
  * float trie metrics; Decimal80/120 R_phi/R2/R_J/R_full
  * exact subset DP over all 9! orders on the fixed D (R_phi only)
"""
from __future__ import annotations
import hashlib, json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib as L
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
BRIEF_RPHI_PREFIX = "0.42968279114913"

def brute_D(K):
    K = np.asarray(K, dtype=np.int64)
    t = np.arange(3 ** L.N, dtype=np.int64)
    D = np.empty((3 ** L.N, L.N), dtype=np.int8)
    for j in range(L.N - 1, -1, -1):
        r = t % 3; t = t // 3
        D[:, j] = np.where(r == 0, -1, np.where(r == 1, 0, 1)).astype(np.int8)
    keep = np.zeros(len(D), dtype=bool)
    for s in range(0, len(D), 60000):
        e = min(len(D), s + 60000)
        V = (D[s:e].astype(np.int64) @ K.T) % 7
        keep[s:e] = np.all(V == 0, axis=1)
    return D[keep], np.count_nonzero(D[keep], axis=1).astype(np.int16)

def main():
    t0 = time.time(); res = {}
    K = L.K9
    key, piv = L.rref_key_from_cols(L.mat_to_cols(K))
    A, piv2 = L.rref_mod7(K)
    res["K9"] = K
    res["rref_equals_K9"] = bool(A == [[x % 7 for x in row] for row in K])
    res["rank"] = len(piv2); res["pivots"] = list(piv2); res["rank3"] = bool(len(piv2) == 3)
    cols = L.baseline_cols()
    res["cols"] = [int(c) for c in cols]
    res["hitting_bad_masks"] = int(L.cols_hit_count(cols))
    V = (L.COEFFS.astype(np.int64) @ np.asarray(K, dtype=np.int64)) % 7
    hit = (V == 3) | (V == 4)
    hits = hit.sum(axis=1)
    res["hitting_direct_bad"] = int(np.sum(hits == 0))
    res["hitting_nonzero_words"] = int(len(V))
    res["hit_hist"] = np.bincount(hits, minlength=L.N + 1).tolist()
    res["has_zero_codeword_in_nonzero_words"] = bool(np.sum(np.all(V == 0, axis=1)) > 0)
    D, wt = L.D_from_rref(key)
    res["D_size_rref"] = int(len(D))
    res["D_weight_hist_rref"] = np.bincount(wt, minlength=L.N + 1).tolist()
    Db, wtb = brute_D(K)
    res["D_size_brute"] = int(len(Db))
    res["D_weight_hist_brute"] = np.bincount(wtb, minlength=L.N + 1).tolist()
    s1 = set(map(tuple, D.tolist())); s2 = set(map(tuple, Db.tolist()))
    res["D_sets_equal_rref_vs_brute"] = bool(s1 == s2)
    res["D_brute_scanned"] = int(3 ** L.N)
    res["D_sha256_sorted"] = hashlib.sha256(repr(sorted(s1)).encode()).hexdigest()
    fr = L.trie_stats(D, wt)
    res["float"] = {k: float(fr[k]) for k in
                    ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                     "C_full", "Z", "D_size")}
    dec = {}
    for prec in (80, 120):
        d = L.trie_decimal(D, wt, prec=prec)
        dec[prec] = {k: L.dec_str(d[k], 100) for k in
                     ("R_phi", "R2", "R_J", "R_full", "HminusL")}
        if prec == 80:
            res["decimal80_raw_120"] = L.dec_str(d["R_phi"], 120)
            res["decimal80_Rphi_90"] = L.dec_str(d["R_phi"], 90)
    res["decimal"] = dec
    res["brief_Rphi_prefix"] = BRIEF_RPHI_PREFIX
    res["decimal_Rphi_matches_brief_prefix"] = bool(
        dec[80]["R_phi"].startswith(BRIEF_RPHI_PREFIX))
    res["decimal80_120_Rphi_agree_90digits"] = bool(
        dec[80]["R_phi"][:92] == dec[120]["R_phi"][:92])
    dp = L.best_order_phi(D, wt)
    res["order_dp"] = {
        "opt_order": [int(x) for x in dp["order"]],
        "opt_R_phi_float": float(dp["R_phi_opt"]),
        "identity_R_phi_float": float(fr["R_phi"]),
        "float_delta_opt_minus_identity": float(dp["R_phi_opt"] - fr["R_phi"]),
        "opt_sum_cost": float(dp["sum_cost"]),
    }
    res["seconds"] = round(time.time() - t0, 3)
    checks = {
        "rank3_pivots": bool(res["rank3"] and res["pivots"] == [0, 1, 6]),
        "rref_canonical": bool(res["rref_equals_K9"]),
        "hitting_masks_0": res["hitting_bad_masks"] == 0,
        "hitting_direct_0": res["hitting_direct_bad"] == 0,
        "hitting_words_342": res["hitting_nonzero_words"] == 342,
        "D_size_41": bool(res["D_size_rref"] == 41 and res["D_size_brute"] == 41),
        "D_sets_equal": bool(res["D_sets_equal_rref_vs_brute"]),
        "D_hist_equal": bool(res["D_weight_hist_rref"] == res["D_weight_hist_brute"]),
        "Rphi_prefix": res["decimal_Rphi_matches_brief_prefix"],
        "decimal_agree": res["decimal80_120_Rphi_agree_90digits"],
        "R2_positive": bool(fr["R2"] > 0),
        "Rphi_positive": bool(fr["R_phi"] > 0),
    }
    res["checks"] = checks
    res["all_checks_pass"] = bool(all(checks.values()))
    (OUT / "01_verify_baseline.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({"all_checks_pass": res["all_checks_pass"],
                      "checks": checks, "pivots": res["pivots"],
                      "D_size": res["D_size_rref"],
                      "weight_hist": res["D_weight_hist_rref"],
                      "float": res["float"], "decimal80": dec[80],
                      "order_dp": res["order_dp"], "seconds": res["seconds"]},
                     indent=1))
    assert res["all_checks_pass"]

if __name__ == "__main__":
    main()
