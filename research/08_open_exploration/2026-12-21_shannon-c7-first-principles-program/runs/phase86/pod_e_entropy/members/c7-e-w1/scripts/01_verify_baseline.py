#!/usr/bin/env python3
"""Phase 86 w1: independent baseline verification for n12 D153 record.

Checks: canonical RREF rank4 pivots [0,1,2,3]; hitting bad 0 / 2400 by
vectorized brute, 2400-bit masks, and independent pure-Python scalar scan;
D=153 by fast MITM, three independent dict MITMs (splits 4+4, 3+5, 5+3), and
a direct 3^12 signed-vector scan; exact float metrics by fast12 and the
independent pure-Python own12_eval; high-precision Decimal R_phi at
prec 70/80/100/130 compared to the brief converged prefix and the Phase81 w3
Decimal120 record.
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
import n12_lib86 as L
import fast12 as F
import own12_eval as O

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def scalar_bad(K):
    """Independent pure-Python scan over all 2400 nonzero c in F7^4."""
    bad = 0
    for c in itertools.product(range(7), repeat=4):
        if c == (0, 0, 0, 0):
            continue
        hit = False
        for j in range(12):
            v = 0
            for i in range(4):
                v += c[i] * K[i][j]
            if (v % 7) in (3, 4):
                hit = True
                break
        if not hit:
            bad += 1
    return bad


def vectorized_bad(K):
    A = np.asarray(K, dtype=np.int64) % 7
    V = (F.COEFF4.astype(np.int64) @ A) % 7
    return int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))


def signed_kernel_mitm_simple(key, split=(4, 4)):
    """Independent dict-based MITM: d in {-1,0,1}^12, d K^T = 0 mod 7."""
    K = [list(map(int, r)) for r in key]
    pivots = []
    for r in range(4):
        for c in range(12):
            if K[r][c] != 0:
                pivots.append(c)
                break
    free = [c for c in range(12) if c not in pivots]
    a = split[0]
    fL, fR = free[:a], free[a:]
    ternL = list(itertools.product((-1, 0, 1), repeat=len(fL)))
    ternR = list(itertools.product((-1, 0, 1), repeat=len(fR)))
    # syndrome of each half on the 4 pivot rows
    def synd(d, cols):
        out = []
        for r in range(4):
            out.append(sum(d[k] * K[r][cols[k]] for k in range(len(cols))) % 7)
        return tuple(out)
    sL = [synd(d, fL) for d in ternL]
    sR = [synd(d, fR) for d in ternR]
    right_by_s = {}
    for j, s in enumerate(sR):
        right_by_s.setdefault(s, []).append(j)
    tlist = list(itertools.product((0, 1, 6), repeat=4))
    out = []
    for li, s in enumerate(sL):
        for t in tlist:
            target = tuple((t[r] - s[r]) % 7 for r in range(4))
            js = right_by_s.get(target)
            if not js:
                continue
            for rj in js:
                d = [0] * 12
                for k, col in enumerate(fL):
                    d[col] = ternL[li][k]
                for k, col in enumerate(fR):
                    d[col] = ternR[rj][k]
                for r, p in enumerate(pivots):
                    # d_p = -(t - 7?) : t = -d_p mod 7 with d_p in {-1,0,1}
                    if t[r] == 6:
                        d[p] = 1
                    elif t[r] == 1:
                        d[p] = -1
                    else:
                        d[p] = 0
                out.append(tuple(d))
    return out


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
    K = L.K12
    res = {"phase": 86, "worker": "c7-pod-e/p86-w1", "K12": K}
    key, piv = L.rref_key(K)
    res["is_rref"] = (key == tuple(tuple(r) for r in K))
    res["rank"] = L.rank_of(K)
    res["pivots"] = list(piv)
    res["pivots_match_0123"] = (list(piv) == [0, 1, 2, 3])
    res["nonzero_codewords"] = 7 ** 4 - 1
    # hitting
    hm = F.HittingMasks()
    res["bad_fast_vectorized"] = vectorized_bad(K)
    res["bad_mask"] = int(L.hm_bad(hm, key))
    res["bad_scalar_independent"] = scalar_bad(K)
    res["bad_own12_eval"] = int(O.hitting(K)[0])
    res["hitting_bad0_2400"] = (
        res["bad_fast_vectorized"] == 0 and res["bad_mask"] == 0
        and res["bad_scalar_independent"] == 0 and res["bad_own12_eval"] == 0
    )
    # D by methods
    Dr, wtr = F.build_D_rref(key, 12)
    sr = set(map(tuple, Dr.tolist()))
    res["D_size_fast_mitm"] = len(Dr)
    for split in ((4, 4), (3, 5), (5, 3)):
        Dm = signed_kernel_mitm_simple(key, split)
        sm = set(Dm)
        res[f"D_size_mitm_split_{split[0]}_{split[1]}"] = len(Dm)
        res[f"D_set_equal_split_{split[0]}_{split[1]}"] = (sm == sr)
    t = time.time()
    Dd, wtd = L.direct_signed_kernel(key)
    res["D_size_direct_3^12"] = int(len(Dd))
    res["D_direct_equals_mitm"] = (set(map(tuple, Dd.tolist())) == sr)
    res["D_direct_weight_equal"] = (wtd.tolist() == wtr.tolist() if len(wtd) == len(wtr) else False)
    res["D_direct_wall_s"] = time.time() - t
    res["D"] = len(Dr)
    res["D_matches_153"] = (len(Dr) == 153)
    res["weight_histogram"] = {
        str(i): int(c) for i, c in enumerate(np.bincount(wtr.astype(int))) if c
    }
    # float stats
    fe = F.FastEval()
    rf = fe.eval_key(key)
    r0 = O.evalk(K)
    keys = ["Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full", "HminusL"]
    res["fast12"] = {k: float(rf[k]) for k in keys if k in rf}
    res["fast12"]["D_size"] = int(rf["D_size"])
    res["own12_eval"] = {k: float(r0[k]) for k in
                         ["R_phi", "R2", "RJ", "Rfull", "Z", "Ea", "target", "Cfull"]}
    res["own12_eval"]["D"] = int(r0["D"])
    res["fast_vs_own_max_abs"] = max(
        abs(res["fast12"][k] - res["own12_eval"][k2]) for k, k2 in [
            ("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "RJ"), ("R_full", "Rfull"),
            ("Z", "Z"), ("Ea", "Ea"), ("target", "target"), ("C_full", "Cfull")])
    # Decimal at multiple precisions
    dec_res = {}
    for prec in (70, 80, 100, 130):
        t = time.time()
        ds = L.decimal_stats(key, prec=prec)
        dec_res[str(prec)] = {
            "R_phi": L.dec_to_str(ds["R_phi"]),
            "R2": L.dec_to_str(ds["R2"]),
            "R_J": L.dec_to_str(ds["R_J"]),
            "R_full": L.dec_to_str(ds["R_full"]),
            "Ea": L.dec_to_str(ds["Ea"]),
            "target": L.dec_to_str(ds["target"]),
            "Z": L.dec_to_str(ds["Z"]),
            "C_full": L.dec_to_str(ds["C_full"]),
            "seconds": round(time.time() - t, 3),
        }
    res["decimal"] = dec_res
    d130 = Decimal(dec_res["130"]["R_phi"])
    pinned = Decimal(L.BASELINE_RPHI_DECIMAL130)
    res["pinned_baseline_decimal130"] = L.BASELINE_RPHI_DECIMAL130
    res["decimal130_equals_pinned"] = (dec_res["130"]["R_phi"] == L.BASELINE_RPHI_DECIMAL130)
    res["w3_decimal120_string"] = L.W3_DECIMAL120_STR
    res["decimal130_vs_w3_abs"] = L.dec_to_str(abs(d130 - Decimal(L.W3_DECIMAL120_STR)))
    res["decimal130_agrees_w3_first_100_decimals"] = (
        abs(d130 - Decimal(L.W3_DECIMAL120_STR)) < Decimal("1e-100"))
    res["brief_converged_prefix"] = L.BRIEF_CONVERGED_PREFIX
    res["decimal130_starts_with_brief_prefix"] = L.dec_to_str(d130).startswith(L.BRIEF_CONVERGED_PREFIX)
    # cross-precision agreement
    res["decimal_precisions_agree_first_60"] = all(
        dec_res[p]["R_phi"][:62] == dec_res["130"]["R_phi"][:62] for p in ("70", "80", "100"))
    res["wall_s"] = time.time() - t0
    res["all_checks_ok"] = bool(
        res["is_rref"] and res["rank"] == 4 and res["pivots_match_0123"]
        and res["hitting_bad0_2400"] and res["D_matches_153"]
        and all(res[f"D_set_equal_split_{s[0]}_{s[1]}"] for s in ((4, 4), (3, 5), (5, 3)))
        and res["D_direct_equals_mitm"]
        and res["decimal130_equals_pinned"]
        and res["decimal130_agrees_w3_first_100_decimals"]
        and res["decimal130_starts_with_brief_prefix"]
        and res["fast_vs_own_max_abs"] < 1e-12
    )
    (OUT / "01_baseline.json").write_text(json.dumps(clean(res), indent=1))
    print(json.dumps(clean(res), indent=1))
    print("ALL_CHECKS_OK", res["all_checks_ok"], flush=True)


if __name__ == "__main__":
    main()
