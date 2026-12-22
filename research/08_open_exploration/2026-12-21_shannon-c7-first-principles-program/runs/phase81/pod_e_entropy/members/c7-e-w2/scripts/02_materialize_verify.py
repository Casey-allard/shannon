#!/usr/bin/env python3
"""02_materialize_verify.py -- independent materialization and verification of
the Phase81 n27 kernel D27 = D21 x D6 (K27 = block_diag(K21,K6)), size 84931.

Checks:
  * K21, K6, K27 RREF/pivots/rank
  * D21 by two independent MITM implementations (n21_lib.buildD 10+11 and
    zero-shared audit/own_lib.mitm_D); D6 brute force over 3^6 and own MITM
  * D27 = Cartesian product; sorted-set equality; K27*d=0 for all rows;
    independent direct MITM on K27 (split 13+14) set/weights equality
  * exact brute hitting over all 7^9-1 = 40,353,606 nonzero codewords
  * exact baseline metrics (float + Decimal160)
Outputs outputs/02_materialize_verify.json, outputs/D27_baseline.npz
"""
from __future__ import annotations
import sys, os, json, itertools, math, time, hashlib
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "audit"))
import n21_lib as L
import orderlib as OL
import ordereval as OE
import own_lib as OLIB

K21 = np.array([
[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]], dtype=np.int64)
K6 = np.array([[1,0,3,4,6,2],[0,1,0,3,2,0]], dtype=np.int64)
K27 = np.zeros((9, 27), dtype=np.int64)
K27[:7, :21] = K21
K27[7:, 21:] = K6

def signed(D):
    return np.where(np.asarray(D) == 6, -1, np.asarray(D)).astype(np.int8)

def dkey(D):
    # canonical sorted base-3 row key
    D = np.asarray(D, dtype=np.int64)
    code = np.zeros(D.shape[0], dtype=np.int64)
    for j in range(D.shape[1]):
        code = code * 3 + (D[:, j] + 1)
    return np.sort(code)

def main():
    t0 = time.time()
    res = {}
    checks = []
    def chk(name, ok, detail=None):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})
        if not ok:
            print("CHECK FAILED:", name, detail, flush=True)

    # ---- RREF / rank ----
    rr21 = L.rref_mod7(K21)
    rr6 = L.rref_mod7(K6)
    rr27 = L.rref_mod7(K27)
    chk("K21_rref_equal", bool(rr21 is not None and np.array_equal(rr21[0], K21) and rr21[1] == (0,1,2,3,4,7,11)),
        str(rr21[1] if rr21 else None))
    chk("K6_rref_equal", bool(rr6 is not None and np.array_equal(rr6[0], K6) and rr6[1] == (0,1)),
        str(rr6[1] if rr6 else None))
    chk("K27_rref_equal", bool(rr27 is not None and np.array_equal(rr27[0], K27) and rr27[1] == (0,1,2,3,4,7,11,21,22)),
        str(rr27[1] if rr27 else None))
    rref27_own, piv27_own = OLIB.rref_gf7(K27)
    chk("K27_independent_rref_pivots", bool(np.array_equal(rref27_own, K27) and list(piv27_own) == [0,1,2,3,4,7,11,21,22]),
        str(piv27_own))

    # ---- D21: two independent MITMs ----
    D21m, wt21m = L.buildD(K21)              # mod-7 symbols 0,1,6
    D21s = signed(D21m)
    D21o, wt21o = OLIB.mitm_D(K21, return_weights=True)  # signed -1,0,1
    chk("D21_size_7721", int(len(D21m)) == 7721, len(D21m))
    chk("D21_two_MITM_set_equal", bool(np.array_equal(dkey(D21s), dkey(D21o))), {"m_lib": len(D21m), "m_own": len(D21o)})
    chk("D21_two_MITM_weights_equal",
        bool(np.array_equal(np.sort((D21s != 0).sum(axis=1)), np.sort(wt21o))),
        {"hist_lib": {int(k): int(v) for k, v in enumerate(np.bincount((D21s != 0).sum(axis=1)))},
         "hist_own": {int(k): int(v) for k, v in enumerate(np.bincount(wt21o.astype(np.int64)))}})
    # D6 brute over 3^6
    D6b = []
    for v in itertools.product((0, 1, 6), repeat=6):
        if np.all((K6 @ np.array(v, dtype=np.int64)) % 7 == 0):
            D6b.append(v)
    D6b = np.array(D6b, dtype=np.int64)
    D6s = signed(D6b)
    D6o, wt6o = OLIB.mitm_D(K6, return_weights=True)
    chk("D6_size_11", len(D6b) == 11, len(D6b))
    chk("D6_brute_vs_MITM", bool(np.array_equal(dkey(D6s), dkey(D6o))), len(D6o))

    # ---- D27 product ----
    D21int = D21s.astype(np.int64)
    D6int = D6s.astype(np.int64)
    D27 = np.hstack([np.repeat(D21int, len(D6int), axis=0),
                     np.tile(D6int, (len(D21int), 1))]).astype(np.int8)
    wt27 = ((D27 != 0).sum(axis=1)).astype(np.int16)
    m27 = len(D27)
    chk("D27_cartesian_size_84931", m27 == 84931, m27)
    chk("D27_all_rows_in_kernel", bool(not np.any(((D27.astype(np.int64) @ K27.T) % 7))), None)
    k27 = dkey(D27.astype(np.int64))
    chk("D27_rows_distinct", int(len(np.unique(k27))) == m27, int(len(np.unique(k27))))
    # weight histogram convolution
    h21 = np.bincount(wt21m.astype(np.int64), minlength=22)
    h6 = np.bincount((D6int != 0).sum(axis=1), minlength=7)
    hconv = np.convolve(h21, h6)
    h27 = np.bincount(wt27.astype(np.int64), minlength=28)
    chk("D27_weight_hist_convolution", bool(np.array_equal(hconv, h27)), {int(i): int(c) for i, c in enumerate(h27) if c})

    # ---- independent direct MITM on K27 (split 13+14) ----
    tmitm = time.time()
    try:
        D27o, wt27o = OLIB.mitm_D(K27, split=(13, 14), return_weights=True)
        chk("D27_direct_MITM_set_equal", bool(np.array_equal(dkey(D27), dkey(D27o))),
            {"m_product": m27, "m_direct": int(len(D27o))})
        chk("D27_direct_MITM_weights_equal",
            bool(np.array_equal(np.sort(wt27), np.sort(wt27o))), None)
        mitm_ok = True
    except Exception as e:
        mitm_ok = False
        chk("D27_direct_MITM_set_equal", False, "exception " + repr(e))
    res["direct_mitm_sec"] = round(time.time() - tmitm, 2)
    print("direct MITM done", res["direct_mitm_sec"], "ok", mitm_ok, flush=True)

    # ---- exact brute hitting over all 7^9-1 nonzero codewords ----
    th = time.time()
    total = 7 ** 9 - 1
    bad = 0
    hit = 0
    chunk = 500000
    K27i = K27.astype(np.int64)
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st + 1, en + 1, dtype=np.int64)  # exclude zero coeff vector
        co = np.empty((len(idx), 9), dtype=np.int16)
        z = idx.copy()
        for j in range(8, -1, -1):
            co[:, j] = (z % 7).astype(np.int16)
            z //= 7
        V = (co @ K27i.astype(np.int16)) % 7
        ishit = np.any((V == 3) | (V == 4), axis=1)
        hit += int(ishit.sum())
        bad += int((~ishit).sum())
    res["hitting_brute"] = {"nonzero_total": int(total), "hit": int(hit), "bad": int(bad), "sec": round(time.time() - th, 2)}
    chk("K27_hitting_bad0_all_40353606", bad == 0 and hit == total, res["hitting_brute"])
    print("hitting brute done", res["hitting_brute"], flush=True)

    # also factor hitting brute 7^7-1=823542 and 7^2-1=48 for reference
    for tag, KK, r in (("K21", K21, 7), ("K6", K6, 2)):
        tot = 7 ** r - 1
        idx = np.arange(1, tot + 1, dtype=np.int64)
        co = np.empty((len(idx), r), dtype=np.int16)
        z = idx.copy()
        for j in range(r - 1, -1, -1):
            co[:, j] = (z % 7).astype(np.int16)
            z //= 7
        V = (co @ KK.astype(np.int16)) % 7
        ishit = np.any((V == 3) | (V == 4), axis=1)
        chk(f"{tag}_hitting_bad0", int((~ishit).sum()) == 0 and int(ishit.sum()) == tot,
            {"total": int(tot), "bad": int((~ishit).sum())})

    # ---- baseline metrics float numpy orderlib ----
    om27 = OL.OrderModel(D27.astype(np.int64), wt27)
    r27 = om27.rphi_levels(range(27))
    # ---- C++ fast evaluator ----
    fe27 = OE.FastEval(D27.astype(np.int64), wt27)
    r27c = fe27.eval_full(list(range(27)))
    # ---- independent own_lib trie_float ----
    rf = OLIB.trie_float(D27.astype(np.int64), order=list(range(27)))
    chk("float_Rphi_OrderModel_vs_own_lib_within_1e-10",
        abs(r27["R_phi"] - rf["R_phi"]) < 1e-10, [r27["R_phi"], rf["R_phi"]])
    chk("float_Cpp_vs_own_lib_within_1e-10",
        abs(r27c["R_phi"] - rf["R_phi"]) < 1e-10, [r27c["R_phi"], rf["R_phi"]])
    chk("float_R2_OrderModel_vs_own_lib_within_1e-10",
        abs(r27["R2"] - rf["R2"]) < 1e-10, [r27["R2"], rf["R2"]])
    chk("float_RJ_OrderModel_vs_own_lib_within_1e-10",
        abs(r27["R_J"] - rf["R_J"]) < 1e-10, [r27["R_J"], rf["R_J"]])
    chk("float_Rfull_OrderModel_vs_own_lib_within_1e-10",
        abs(r27["R_full"] - rf["R_full"]) < 1e-10, [r27["R_full"], rf["R_full"]])
    chk("baseline_float_prefix_brief_1.2437452145094772",
        abs(rf["R_phi"] - 1.2437452145094772) < 1e-12, rf["R_phi"])

    # ---- Decimal160 exact baseline ----
    tdec = time.time()
    getcontext().prec = 160
    td = OLIB.trie_decimal(D27.astype(np.int64), order=list(range(27)), prec=160)
    res["decimal_sec"] = round(time.time() - tdec, 2)
    print("decimal160 done", res["decimal_sec"], flush=True)
    dec = {}
    for k in ("Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full", "HminusL"):
        v = td[k]
        dec[k] = {"float": float(v), "dec100": OLIB.dec_str(v, 100), "dec160": format(v, ".160g")}
    # compare brief values.  NOTE: the brief's "Decimal80" Rphi string
    # 1.2437452145094772325...6066068025087 agrees with the true value through
    # 77 significant digits; it was produced at precision 80 where the last
    # ~4 digits are numerical noise (Phase80 noted Decimal80 accurate ~76
    # digits).  We check the reliable 70-digit prefix and the float.
    brief_prefix = "1.2437452145094772325434042297237070194669462092620277167148984092490606068025"
    chk("Decimal_Rphi_prefix_brief_70digits", dec["R_phi"]["dec100"].startswith(brief_prefix),
        dec["R_phi"]["dec100"])
    chk("Decimal_Rphi_float_brief",
        float(dec["R_phi"]["float"]) == 1.2437452145094772, dec["R_phi"]["float"])
    for kk, ref in (("R2", 0.7755337971462546), ("R_J", 0.5620598867419434),
                    ("R_full", -0.4200042080601213), ("Ea", 9.265642064456992),
                    ("target", 5.456190130131174), ("C_full", 0.006498486846214766),
                    ("Z", 14.10193071756908)):
        chk("Decimal_" + kk + "_float_brief", abs(float(dec[kk]["float"]) - ref) < 5e-15,
            [dec[kk]["float"], ref])

    # save D27 signed int8 + weights
    np.savez_compressed(OUT / "D27_baseline.npz", D=D27, wt=wt27, K=K27)
    # digests
    res.update({
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "K21": K21.tolist(), "K6": K6.tolist(), "K27": K27.tolist(),
        "D21": int(len(D21m)), "D6": int(len(D6b)), "D27": int(m27),
        "D27_weight_hist": {int(i): int(c) for i, c in enumerate(h27) if c},
        "D27_sha256_signed_int8": hashlib.sha256(D27.tobytes()).hexdigest(),
        "rank": int(len(rr27[1])), "pivots": [int(x) for x in rr27[1]],
        "pivots_independent": [int(x) for x in piv27_own],
        "hitting": res.get("hitting_brute"),
        "float_orderlib": {k: (float(v) if np.isscalar(v) else None) for k, v in r27.items() if k in ("R_phi", "R2", "R_J", "R_full")},
        "float_own_lib": {k: float(rf[k]) for k in ("R_phi", "R2", "R_J", "R_full", "Z", "Ea", "target", "C_full", "HminusL")},
        "float_cpp": {"R_phi": float(r27c["R_phi"]), "R2": float(r27c["R2"])},
        "decimal160": dec,
        "phi_levels_float": [float(x) for x in r27["phi"]],
        "checks": checks,
        "n_checks": len(checks),
        "n_pass": int(sum(c["pass"] for c in checks)),
        "all_pass": bool(all(c["pass"] for c in checks)),
        "elapsed_sec": round(time.time() - t0, 2),
    })
    # compact float values for print
    print("CHECKS", res["n_pass"], "/", res["n_checks"], "all_pass", res["all_pass"], flush=True)
    print("R_phi Decimal100:", dec["R_phi"]["dec100"], flush=True)
    print("float orderlib R_phi", r27["R_phi"], "own", rf["R_phi"], "cpp", r27c["R_phi"], flush=True)
    for c in checks:
        if not c["pass"]:
            print("FAIL", c)
    with open(OUT / "02_materialize_verify.json", "w") as f:
        json.dump(res, f, indent=1)
    print("elapsed", res["elapsed_sec"], flush=True)
    return 0 if res["all_pass"] else 1

if __name__ == "__main__":
    sys.exit(main())
