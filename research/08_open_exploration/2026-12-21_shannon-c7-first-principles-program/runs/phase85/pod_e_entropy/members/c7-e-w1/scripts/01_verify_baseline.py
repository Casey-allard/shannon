#!/usr/bin/env python3
"""Phase 85 w1: independent baseline verification for n15 D563 record.

Checks: canonical RREF rank5 pivots [0,1,2,5,9]; hitting bad 0 / 16806 by
vectorized brute plus independent pure-Python scalar scan; D=563 by three MITM
constructions and a direct 3^15 signed-vector scan; exact float metrics by
fast15 and phase67 n15eval; high-precision Decimal R_phi compared to the brief
decimal 0.687484956050986319391373981148873460695794098531819743712886993026...
"""
from __future__ import annotations
import itertools
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15_lib85 as L
import fast15 as F
import n15eval as E

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def scalar_bad(K):
    """Independent pure-Python scan over all 16806 nonzero c in F7^5."""
    bad = 0
    for c in itertools.product(range(7), repeat=5):
        if c == (0, 0, 0, 0, 0):
            continue
        hit = False
        for j in range(15):
            v = 0
            for i in range(5):
                v += c[i] * K[i][j]
            if (v % 7) in (3, 4):
                hit = True
                break
        if not hit:
            bad += 1
    return bad


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, Decimal):
        return L.dec_to_str(o)
    return o


def main():
    t0 = time.time()
    K = L.K15
    res = {"phase": 85, "worker": "c7-pod-e/p85-w1", "K15": K}
    # RREF/rank/pivots
    key, piv = L.rref_key(K)
    res["is_rref"] = (key == tuple(tuple(r) for r in K))
    res["rank"] = L.rank_of(K)
    res["pivots"] = list(piv)
    res["pivots_match_[0,1,2,5,9]"] = (list(piv) == [0, 1, 2, 5, 9])
    res["nonzero_codewords"] = 7 ** 5 - 1
    # hitting
    res["bad_n15eval_vectorized"] = int(E.bad_count(K))
    res["bad_mask"] = int(L.hm_bad(F.HittingMasks(), key))
    res["bad_scalar_independent"] = scalar_bad(K)
    res["hitting_bad0_16806"] = (
        res["bad_n15eval_vectorized"] == 0
        and res["bad_mask"] == 0
        and res["bad_scalar_independent"] == 0
    )
    # D by multiple methods
    D78, wt78 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (7, 8))
    D87, wt87 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (8, 7))
    Dr, wtr = F.build_D_rref(key, 15)
    s78 = set(map(tuple, D78.tolist()))
    s87 = set(map(tuple, D87.tolist()))
    sr = set(map(tuple, Dr.tolist()))
    res["D_size_mitm_7_8"] = len(D78)
    res["D_size_mitm_8_7"] = len(D87)
    res["D_size_rref_mitm"] = len(Dr)
    res["D_sets_equal_mitm_variants"] = (s78 == s87 == sr)
    res["D_weight_histogram"] = {
        str(i): int(c) for i, c in enumerate(np.bincount(wt78.astype(int))) if c
    }
    # direct 3^15 scan
    t = time.time()
    Dd, wtd = L.direct_signed_kernel(key)
    res["D_size_direct_3^15"] = int(len(Dd))
    res["D_direct_equals_mitm"] = (set(map(tuple, Dd.tolist())) == s78)
    res["D_direct_wall_s"] = time.time() - t
    res["D"] = len(D78)
    res["D_matches_563"] = (len(D78) == 563)
    # float stats
    fe = F.FastEval()
    rf = fe.eval_key(key)
    r0 = E.Evaluator().eval_key(key)
    keys = ["D_size", "Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J",
            "R_full", "HminusL"]
    res["fast15"] = {k: float(rf[k]) for k in keys}
    res["n15eval"] = {k: float(r0[k]) for k in keys}
    res["fast_vs_ref_max_abs"] = max(abs(rf[k] - r0[k]) for k in keys)
    # Decimal
    t = time.time()
    ds = L.decimal_stats(key)
    res["decimal_seconds"] = time.time() - t
    res["decimal"] = {
        k: L.dec_to_str(ds[k]) for k in
        ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z", "C_full"]
    }
    res["decimal_D"] = int(ds["D_size"])
    brief = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    res["decimal_Rphi"] = L.dec_to_str(ds["R_phi"])
    res["brief_decimal_Rphi"] = L.BASELINE_RPHI_DECIMAL_STR
    res["decimal_vs_brief_abs"] = L.dec_to_str(abs(ds["R_phi"] - brief))
    res["brief_exact_match_1e-40"] = (abs(ds["R_phi"] - brief) < Decimal("1e-40"))
    res["float_Rphi"] = float(rf["R_phi"])
    res["float_R2"] = float(rf["R2"])
    res["float_RJ"] = float(rf["R_J"])
    res["float_Rfull"] = float(rf["R_full"])
    res["wall_s"] = time.time() - t0
    res["all_checks_ok"] = bool(
        res["is_rref"] and res["rank"] == 5 and res["pivots_match_[0,1,2,5,9]"]
        and res["hitting_bad0_16806"] and res["D_matches_563"]
        and res["D_sets_equal_mitm_variants"] and res["D_direct_equals_mitm"]
        and res["brief_exact_match_1e-40"]
        and res["fast_vs_ref_max_abs"] < 1e-12
    )
    (OUT / "01_baseline.json").write_text(json.dumps(clean(res), indent=1))
    print(json.dumps(clean(res), indent=1))
    print("ALL_CHECKS_OK", res["all_checks_ok"], flush=True)


if __name__ == "__main__":
    main()
