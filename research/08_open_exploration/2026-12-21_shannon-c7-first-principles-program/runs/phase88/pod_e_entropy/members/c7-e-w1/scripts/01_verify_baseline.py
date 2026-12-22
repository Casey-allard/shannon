#!/usr/bin/env python3
"""Phase 88 w1: independent verification of NEW n9 record baseline (K4d73, D41).

Checks: canonical RREF rank 3 pivots [0,1,2]; hitting bad 0 / 342 by
vectorized brute, 342-bit masks and independent pure-Python scalar scan;
D = 41 by direct RREF free-column enumeration and independent direct 3^9
signed-vector scan; exact float metrics by fast9 and own9_eval; high-precision
Decimal R_phi/R2/RJ/Rfull at prec 50/80/120/160/200, converged prefix vs brief.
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
import n9_lib88 as L
import fast9 as F
import own9_eval as O

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def scalar_bad(K):
    """Independent pure-Python scan over all 342 nonzero c in F7^3."""
    bad = 0
    for c in itertools.product(range(7), repeat=3):
        if c == (0, 0, 0):
            continue
        hit = False
        for j in range(9):
            v = 0
            for i in range(3):
                v += c[i] * K[i][j]
            if (v % 7) in (3, 4):
                hit = True
                break
        if not hit:
            bad += 1
    return bad


def vectorized_bad(K):
    A = np.asarray(K, dtype=np.int64) % 7
    V = (F.COEFF3.astype(np.int64) @ A) % 7
    return int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))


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
    K = L.K9
    key, piv = L.rref_key(K)
    assert key == tuple(tuple(r) for r in K), "baseline is not canonical RREF"
    assert list(piv) == [0, 1, 2]
    print("RREF rank3 pivots", list(piv), flush=True)

    hm = F.HittingMasks()
    bad_mask = hm.bad_count(K)
    bad_vec = vectorized_bad(K)
    bad_scalar = scalar_bad(K)
    bad_own, total_own, wit = O.hitting(K)
    assert bad_mask == bad_vec == bad_scalar == bad_own == 0
    assert total_own == 342
    print("hitting bad", bad_mask, bad_vec, bad_scalar, bad_own, "/342", flush=True)

    Dfast, wtfast = F.build_D_rref(key, 9)
    Ddirect, wtdirect = L.direct_signed_kernel(K)
    # compare as multisets and check both solve K d^T = 0
    def rowset(D, wt):
        return sorted((tuple(int(x) for x in r), int(w)) for r, w in zip(D, wt))
    rs_fast = rowset(Dfast, wtfast)
    rs_direct = rowset(Ddirect, wtdirect)
    assert rs_fast == rs_direct, (len(rs_fast), len(rs_direct))
    A = np.asarray(K, dtype=np.int16) % 7
    assert np.all((Ddirect.astype(np.int16) @ A.T) % 7 == 0)
    hist = {}
    for w in wtdirect:
        hist[str(int(w))] = hist.get(str(int(w)), 0) + 1
    print("D", len(Dfast), "hist", hist, flush=True)
    assert len(Dfast) == 41

    fe = F.FastEval()
    r_fast = fe.eval_key(key, want_levels=True)
    r_own = O.evalk(K)
    for k, kf in (("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "RJ"), ("R_full", "Rfull")):
        assert abs(r_fast[k] - r_own[kf]) < 1e-13, (k, r_fast[k], r_own[kf])
    print("fast float", {k: r_fast[k] for k in
                         ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")},
          flush=True)
    print("own  float", {k: r_own[k] for k in
                         ("R_phi", "R2", "RJ", "Rfull", "Ea", "target", "Z", "Cfull")}, flush=True)

    decs = {}
    for prec in (50, 80, 120, 160, 200):
        ds = L.decimal_stats(K, prec=prec)
        decs[prec] = {k: L.dec_to_str(ds[k]) for k in
                      ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z", "C_full")}
        print("Decimal", prec, "Rphi", decs[prec]["R_phi"][:72], flush=True)
    # convergence: prec 80 string must be prefix of prec 160 string
    for k in ("R_phi", "R2", "R_J", "R_full"):
        a = decs[80][k]; b = decs[160][k]
        common = 0
        for x, y in zip(a, b):
            if x != y:
                break
            common += 1
        assert common >= 75, (k, common)
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    BASE_R2 = Decimal(L.BASELINE_R2_DECIMAL_STR)
    BASE_RJ = Decimal(L.BASELINE_RJ_DECIMAL_STR)
    BASE_RFULL = Decimal(L.BASELINE_RFULL_DECIMAL_STR)
    d200 = Decimal(decs[200]["R_phi"])
    # our stored constant was generated at prec200; equality to prec160 prefix
    assert abs(d200 - base_dec) < Decimal("1e-195")
    assert abs(Decimal(decs[160]["R_phi"]) - base_dec) < Decimal("1e-155")
    assert abs(Decimal(decs[200]["R2"]) - BASE_R2) < Decimal("1e-195")
    assert abs(Decimal(decs[200]["R_J"]) - BASE_RJ) < Decimal("1e-195")
    assert abs(Decimal(decs[200]["R_full"]) - BASE_RFULL) < Decimal("1e-195")
    # brief Decimal180 prefix of R_phi must match
    brief180 = ("0.42702612995651815651159562035543824959627220119363333280537210421679943030226182713199595116589108872945361492302966589775223118242564673726610787677307142782066162810232358655020")
    # brief value agrees to its printed precision (~178 decimals)
    assert abs(Decimal(decs[200]["R_phi"]) - Decimal(brief180)) < Decimal("1e-177")
    print("brief180_delta", L.dec_to_str(Decimal(decs[200]["R_phi"]) - Decimal(brief180)), flush=True)
    # brief float .4270261299565181565... is the rounding of the exact value
    brief = 0.4270261299565181565
    assert abs(r_fast["R_phi"] - brief) < 1e-14
    # compare R2/RJ/Rfull against exact decimals rounded to float
    assert abs(r_fast["R2"] - float(BASE_R2)) < 1e-14
    assert abs(r_fast["R_J"] - float(BASE_RJ)) < 1e-14
    assert abs(r_fast["R_full"] - float(BASE_RFULL)) < 1e-14

    res = {
        "phase": 88, "worker": "c7-pod-e/p88-w1", "baseline_kind": "new_n9_record_K4d73",
        "K": K, "rank": 3, "pivots": [0, 1, 2], "n": 9,
        "hitting": {"bad_mask": bad_mask, "bad_vectorized": bad_vec,
                    "bad_scalar_pure_python": bad_scalar,
                    "bad_own_rowspace_scan": bad_own, "total_nonzero_words": 342},
        "D": 41,
        "D_weight_histogram": hist,
        "D_fast_vs_direct_equal": True,
        "float_fast": {k: r_fast[k] for k in
                       ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                        "target", "Z", "C_full")},
        "float_own": {k: r_own[k] for k in
                      ("R_phi", "R2", "RJ", "Rfull", "Ea", "target", "Z", "Cfull")},
        "trie_nodes": r_fast["nodes"],
        "trie_EP": r_fast["EP"],
        "decimal_by_prec": decs,
        "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        "baseline_decimal_R2": L.BASELINE_R2_DECIMAL_STR,
        "baseline_decimal_RJ": L.BASELINE_RJ_DECIMAL_STR,
        "baseline_decimal_Rfull": L.BASELINE_RFULL_DECIMAL_STR,
        "brief_float_R_phi": brief,
        "seconds": round(time.time() - t0, 2),
        "checks_passed": True,
    }
    (OUT / "01_baseline.json").write_text(json.dumps(clean(res), indent=1))
    print("DONE", round(time.time() - t0, 2), "s", flush=True)


if __name__ == '__main__':
    main()
