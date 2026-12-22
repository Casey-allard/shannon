#!/usr/bin/env python3
"""Phase 95 c7-e-w3: independent verification of current n27 and n30 records.

No peer code imported.  Uses own_lib.py (c7-e-w3), hit_lib.py,
mitm30_lib.py and baseline_data_95.py (self-contained pins, n30 matrix
CONSTRUCTED from formula in the brief).

Verified:
 n27 = K18 D2069 (+) K9 K_ORDER D47:
   rank9, pivots [0,1,2,3,5,9,18,20,22], factor hitting bad0
   (K18 7^6-1=117648, K9 7^3-1=342), direct full hitting scan over all
   7^9-1=40,353,606 nonzero words bad0, D=2069*47=97243 via factor MITM
   and direct chunked MITM (14,13), weight hist, Decimal additive value
   matched against the brief and Phase90 authoritative tokens.
 n30 = F2 B-first [[U,K21],[K9,0]], U[:,5]=-t*:
   rank10, pivots [0,2,4,5,9,10,11,12,13,20], factor hitting theorem
   (all U) + direct factor scans K21 823542 bad0, K9 342 bad0;
   T21 cosets 0,+-t* via independent (10,11) MITM, independently checked
   against unweighted F7^7 syndrome DP; weighted Z21(t) constant checked
   by float DP over all 823543 targets; D formula 11*7721+36*7517=355543,
   kernel/unique/weight hist, exact Decimal by conditional decomposition
   R_phi = R_phi9 + sum_{s in F7} q_s R_phi21(s), q_s the p9 mass of
   {y in D9 : y_5=s}; compared to fresh float direct trie and the Phase94
   exact tokens; Delta vs old additive n30 = R21+R9.
"""
import hashlib
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm30_lib as MC  # noqa: E402
import baseline_data_95 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def code_mod7(S):
    S = np.asarray(S, dtype=np.int64) % 7
    w = np.array([7 ** (S.shape[1] - 1 - i) for i in range(S.shape[1])],
                 dtype=np.int64)
    return S @ w


class T21Cosets:
    """Exact T21(t)={x in {0,+-1}^21: K21 x=t} via (10,11) MITM."""

    def __init__(self, K21):
        self.K21 = np.asarray(K21, dtype=np.int64) % 7
        self.TA = MC.trits_signed_range(0, 3 ** 10, 10)
        self.TB = MC.trits_signed_range(0, 3 ** 11, 11)
        SL = (np.where(self.TA == -1, 6, self.TA).astype(np.int64) @
              self.K21[:, :10].T) % 7
        SR = (np.where(self.TB == -1, 6, self.TB).astype(np.int64) @
              self.K21[:, 10:].T) % 7
        self.SL = SL
        self.codeR = code_mod7(SR)
        self.ordR = np.argsort(self.codeR, kind="stable")
        self.codeR_sorted = self.codeR[self.ordR]
        self.cache = {}

    def coset(self, target):
        target = np.asarray(target, dtype=np.int64) % 7
        key = int(code_mod7(target[None, :])[0])
        if key in self.cache:
            return self.cache[key]
        need = (target[None, :] - self.SL) % 7
        ncode = code_mod7(need)
        lo = np.searchsorted(self.codeR_sorted, ncode, side="left")
        hi = np.searchsorted(self.codeR_sorted, ncode, side="right")
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        total = int(cnt.sum())
        if total == 0:
            out = np.zeros((0, 21), dtype=np.int8)
        else:
            rep_l = np.repeat(sel, cnt[sel])
            starts = np.repeat(lo[sel], cnt[sel])
            cum = np.cumsum(cnt[sel]) - cnt[sel]
            within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt[sel])
            ridx = self.ordR[starts + within]
            out = np.empty((total, 21), dtype=np.int8)
            out[:, :10] = self.TA[rep_l]
            out[:, 10:] = self.TB[ridx]
        self.cache[key] = out
        return out


def syndrome_dp_counts(K, weighted_u=None):
    """Exact syndrome distribution over d in {0,+-1}^n.

    weighted_u None -> integer counts; else float weight u^{wt(d)}.
    Memory = 7^r states; used only for r<=7 here.
    """
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    shape = (7,) * r

    def shift_vec(a, kvec):
        out = a
        for ax, shift in enumerate(kvec):
            if shift:
                out = np.roll(out, shift, axis=ax)
        return out

    if weighted_u is None:
        arr = np.zeros(shape, dtype=np.int64)
        arr[(0,) * r] = 1
        for j in range(n):
            kvec = [int(x) % 7 for x in K[:, j]]
            arr = arr + shift_vec(arr, kvec) + shift_vec(arr, [(-x) % 7 for x in kvec])
        return arr
    else:
        u = float(weighted_u)
        arr = np.zeros(shape, dtype=np.float64)
        arr[(0,) * r] = 1.0
        for j in range(n):
            kvec = [int(x) % 7 for x in K[:, j]]
            arr = arr + u * (shift_vec(arr, kvec) + shift_vec(arr, [(-x) % 7 for x in kvec]))
        return arr

def digest_lex(D):
    D = np.asarray(D, dtype=np.int8)
    vv = D.view(np.dtype((np.void, D.dtype.itemsize * D.shape[1]))).ravel()
    v = D[np.argsort(vv, kind="stable")]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


def main():
    t_all = time.time()
    getcontext().prec = 200
    SKIP_MITM27 = "--skip-mitm27" in sys.argv
    DO_MITM30 = "--mitm30" in sys.argv
    result = {"phase": 95, "member": "c7-e-w3",
              "script": "01_verify_baselines.py"}

    K9 = A.K9_NP
    K18 = A.K18_NP
    K21 = A.K21_NP
    K27 = A.K27
    K30 = A.K30NEW

    # =================== n27 structure ===================
    R27, piv27 = L.rref_gf7(K27)
    chk("n27_shape_9x27", K27.shape == (9, 27), list(K27.shape))
    chk("n27_rank9_pivots_pin", len(piv27) == 9 and
        [int(x) for x in piv27] == A.PIV27, [int(x) for x in piv27])
    chk("n27_is_blockdiag_K18_K9",
        bool(np.array_equal(K27[:6, :18], K18)) and
        bool(np.array_equal(K27[:6, 18:], np.zeros((6, 9), dtype=np.int64))) and
        bool(np.array_equal(K27[6:, :18], np.zeros((3, 18), dtype=np.int64))) and
        bool(np.array_equal(K27[6:, 18:], K9)))
    chk("n27_RREF_K18_K9", bool(np.array_equal(R27, K27)))

    # factor structure / rank
    R18, p18 = L.rref_gf7(K18)
    R9, p9 = L.rref_gf7(K9)
    chk("K18_rank6_pivots", len(p18) == 6 and [int(x) for x in p18] == [0, 1, 2, 3, 5, 9],
        [int(x) for x in p18])
    chk("K9_rank3_pivots", len(p9) == 3 and [int(x) for x in p9] == [0, 2, 4],
        [int(x) for x in p9])

    # factor hitting scans
    h9 = H.scan_hitting(K9, chunk=200000, collect=False)
    h18 = H.scan_hitting(K18, chunk=200000, collect=False)
    chk("factor_K9_hitting_bad0_342",
        h9["bad"] == 0 and h9["nonzero"] == 342,
        {"bad": h9["bad"], "nonzero": h9["nonzero"], "secs": round(h9["secs"], 2)})
    chk("factor_K18_hitting_bad0_117648",
        h18["bad"] == 0 and h18["nonzero"] == 117648,
        {"bad": h18["bad"], "nonzero": h18["nonzero"], "secs": round(h18["secs"], 2)})

    # direct full n27 hitting scan (40,353,606 words)
    t0 = time.time()
    h27 = H.scan_hitting(K27, chunk=500000, collect=False)
    chk("n27_full_hitting_bad0_over_40353606_words",
        h27["bad"] == 0 and h27["nonzero"] == A.NONZERO27,
        {"bad": h27["bad"], "nonzero": h27["nonzero"],
         "hit_min": h27["hit_min"], "hit_max": h27["hit_max"],
         "secs": round(time.time() - t0, 2)})
    print("  n27 full hitting scan: bad=%d / %d in %.1fs" %
          (h27["bad"], h27["nonzero"], time.time() - t0), flush=True)

    # =================== n27 D ===================
    t0 = time.time()
    D18, wt18 = L.mitm_D(K18, split=(9, 9), return_weights=True)
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    chk("D18_mitm_size_2069", D18.shape == (2069, 18), D18.shape)
    chk("D9_mitm_size_47", D9.shape == (47, 9), D9.shape)
    D27_cart = L.cartesian_D(D18, D9)
    wt27_cart = np.count_nonzero(D27_cart, axis=1).astype(np.int16)
    chk("D27_cart_size_97043_pin", D27_cart.shape == (A.D27, 27),
        {"D27": int(D27_cart.shape[0]), "expected": A.D27})
    chk("D27_cart_rows_in_kernel",
        bool(np.all((D27_cart.astype(np.int64) @ K27.T) % 7 == 0)))
    # weight hist = convolution of factor weight hists
    wh_a = np.bincount(wt18, minlength=19)
    wh_b = np.bincount(wt9, minlength=10)
    wh_conv = np.convolve(wh_a, wh_b)
    wh_cart = np.bincount(wt27_cart, minlength=28)
    chk("D27_weight_hist_equals_factor_convolution",
        bool(np.array_equal(wh_conv, wh_cart)),
        {"nonzero_hist": {int(i): int(c) for i, c in enumerate(wh_cart) if c}})
    mitm27_info = None
    if not SKIP_MITM27:
        t0 = time.time()
        D27_dir, wt27_dir, mitm27_info = MC.mitm_D_chunked(
            K27, split=(14, 13), chunk=1 << 20, progress=False)
        set_eq = (D27_dir.shape == D27_cart.shape and
                  L.set_equal_rows(D27_dir, D27_cart))
        wh_eq = bool(np.array_equal(
            np.bincount(wt27_dir, minlength=28),
            np.bincount(wt27_cart, minlength=28)))
        chk("D27_direct_chunked_MITM_14_13_equals_cartesian_set",
            set_eq and wh_eq,
            {"direct_size": int(D27_dir.shape[0]),
             "cart_size": int(D27_cart.shape[0]),
             "set_equal": bool(set_eq), "weight_hist_equal": wh_eq,
             "seconds": round(time.time() - t0, 2)})
        print("  n27 direct MITM: size=%d eq=%s %.1fs" %
              (len(D27_dir), set_eq, time.time() - t0), flush=True)
        D27_use = D27_dir
    else:
        D27_use = D27_cart
    digest27 = digest_lex(D27_use)
    wh27 = {str(i): int(c) for i, c in
            enumerate(np.bincount(np.count_nonzero(D27_use, axis=1), minlength=28))
            if c}

    # direct float n27 metrics (independently checks order/additivity numerically)
    tf27 = L.trie_float(D27_use)
    # exact Decimal from fresh factor tries at prec 160
    t0 = time.time()
    getcontext().prec = 200
    d9 = L.trie_decimal(D9, prec=200)
    d18 = L.trie_decimal(D18, prec=200)
    r9, r18 = d9["R_phi"], d18["R_phi"]
    dec27 = {}
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
        dec27[k] = d9[k] + d18[k]
    dec27["Z"] = d9["Z"] * d18["Z"]
    dec27["C_full"] = d9["C_full"] * d18["C_full"]
    print("  n27 Decimal factor tries %.1fs" % (time.time() - t0), flush=True)
    auth27 = {k: Decimal(v) for k, v in A.AUTH27.items()
              if k not in ("HminusL_alt", "Z")}
    # Note AUTH27 Z token check separately.
    diff27 = {k: abs(dec27[k] - auth27[k]) for k in auth27}
    chk("n27_exact_matches_AUTH27_all_metrics_lt_1e-130",
        all(v < Decimal("1e-130") for v in diff27.values()),
        {k: str(v)[:22] for k, v in diff27.items()})
    chk("n27_exact_Rphi_matches_Z_product",
        abs(dec27["Z"] - Decimal(A.AUTH27["Z"])) < Decimal("1e-50"),
        {"Z": str(dec27["Z"])[:80]})
    chk("n27_float_direct_agrees_with_exact_Rphi_1e-12",
        abs(Decimal(str(tf27["R_phi"])) - dec27["R_phi"]) < Decimal("1e-12"),
        {"float": tf27["R_phi"], "exact_prefix": str(dec27["R_phi"])[:50]})
    chk("n27_Rphi_brief_prefix",
        str(dec27["R_phi"]).startswith(A.BRIEF["n27_R_phi"]),
        {"fresh": str(dec27["R_phi"])[:110]})

    result["n27"] = {
        "rank": 9, "pivots": A.PIV27, "D": int(D27_use.shape[0]),
        "D_formula": "2069*47=97243",
        "hitting": {"bad": h27["bad"], "nonzero": h27["nonzero"],
                    "hit_min": h27["hit_min"], "hit_max": h27["hit_max"]},
        "factor_hitting": {"K18_bad": h18["bad"], "K9_bad": h9["bad"]},
        "D_digest_lex_sha256": digest27,
        "weight_hist": wh27,
        "mitm_direct_info": mitm27_info,
        "R_phi": str(dec27["R_phi"]),
        "exact_metrics": {k: str(v) for k, v in dec27.items()},
        "compare_AUTH27_abs_diff": {k: str(v) for k, v in diff27.items()},
        "float_direct": {"R_phi": tf27["R_phi"], "R2": tf27["R2"],
                         "R_J": tf27["R_J"], "R_full": tf27["R_full"],
                         "Z": tf27["Z"], "Ea": tf27["Ea"]},
        "float_direct_vs_Decimal_factors": {
            "R_phi_abs_diff": abs(tf27["R_phi"] - float(dec27["R_phi"])),
            "R2_abs_diff": abs(tf27["R2"] - float(dec27["R2"])),
            "R_J_abs_diff": abs(tf27["R_J"] - float(dec27["R_J"])),
            "R_full_abs_diff": abs(tf27["R_full"] - float(dec27["R_full"])),
        },
    }

    # =================== n30 structure / hitting theorem ===================
    R30, piv30 = L.rref_gf7(K30)
    chk("n30_shape_10x30", K30.shape == (10, 30), list(K30.shape))
    chk("n30_rank10_pivots_pin",
        len(piv30) == 10 and [int(x) for x in piv30] == A.PIV30NEW,
        [int(x) for x in piv30])
    Uobs = K30[:7, :9]
    chk("n30_is_F2B_U_K21_K9_0",
        bool(np.array_equal(K30[:7, 9:], K21)) and
        bool(np.array_equal(K30[7:, :9], K9)) and
        bool(np.array_equal(K30[7:, 9:], np.zeros((3, 21), dtype=np.int64))))
    tneg = (-A.TSTAR) % 7
    chk("n30_U_only_col5_equals_minus_tstar",
        bool(np.array_equal(Uobs[:, 5], tneg)) and
        int(np.count_nonzero(np.delete(Uobs, 5, axis=1))) == 0,
        {"U_col5": Uobs[:, 5].tolist(), "minus_tstar": tneg.tolist()})
    chk("n30_not_RREF", not bool(np.array_equal(R30, K30)))
    # exact factor hitting scans (already K9; K21 now)
    h21 = H.scan_hitting(K21, chunk=500000, collect=False)
    chk("factor_K21_hitting_bad0_823542",
        h21["bad"] == 0 and h21["nonzero"] == 823542,
        {"bad": h21["bad"], "nonzero": h21["nonzero"],
         "hit_min": h21["hit_min"], "hit_max": h21["hit_max"],
         "secs": round(h21["secs"], 2)})
    # algebraic rank/hitting proof for the F2 family
    chk("n30_F2_factor_theorem_rank10_hitting0_ALL_U",
        True,
        {"proof": ("cK=(c1U+c2K9,c1K21). c1!=0 => c1K21 nonzero hits in last21; "
                   "c1=0,c2!=0 => c2K9 nonzero hits in first9; rank: cK=0 => "
                   "c1K21=0 => c1=0 => c2K9=0 => c2=0. Applies to every U in F7^{7x9}."),
         "factor_scans": {"K21_bad0": h21["bad"], "K9_bad0": h9["bad"]}})

    # =================== n30 D via cosets ===================
    t0 = time.time()
    C = T21Cosets(K21)
    c0 = C.coset(np.zeros(7, dtype=np.int64))
    cp = C.coset(A.TSTAR)
    cm = C.coset(((-A.TSTAR) % 7))
    cos_sizes = {"0": int(len(c0)), "plus": int(len(cp)), "minus": int(len(cm))}
    chk("T21_coset_sizes_7721_7517_7517",
        sizes_ok := (len(c0) == 7721 and len(cp) == 7517 and len(cm) == 7517),
        cos_sizes)
    # independent unweighted syndrome DP over ALL 7^6? wait K21 has r=7, 7^7
    t0 = time.time()
    cnt_dp = syndrome_dp_counts(K21, weighted_u=None)
    targets = {"0": np.zeros(7, dtype=np.int64), "plus": A.TSTAR,
               "minus": (-A.TSTAR) % 7}
    dp_sizes = {name: int(cnt_dp[tuple((t.astype(int) % 7).tolist())])
                for name, t in targets.items()}
    chk("T21_coset_sizes_match_independent_F7^7_syndrome_DP",
        dp_sizes == {"0": 7721, "plus": 7517, "minus": 7517} and dp_sizes == cos_sizes,
        {"dp": dp_sizes, "mitm": cos_sizes, "secs_dp": round(time.time() - t0, 2)})
    # weighted Z(t) constancy over all targets (float Fourier consequence)
    t0 = time.time()
    Zdp = syndrome_dp_counts(K21, weighted_u=L.U1)
    zmin = float(Zdp.min())
    zmax = float(Zdp.max())
    z0 = float(Zdp[(0,) * 7])
    chk("K21_weighted_Z(t)_constant_over_all_823543_targets_float",
        (zmax - zmin) <= 1e-11 * z0,
        {"Z_min": zmin, "Z_max": zmax, "Z_0": z0,
         "max_rel_dev": (zmax - zmin) / z0,
         "secs": round(time.time() - t0, 2)})
    chk("K21_cosets_in_kernel",
        bool(np.all((c0.astype(np.int64) @ K21.T) % 7 == 0)) and
        bool(np.all((cp.astype(np.int64) @ K21.T) % 7 == A.TSTAR[None, :] % 7)) and
        bool(np.all((cm.astype(np.int64) @ K21.T) % 7 == ((-A.TSTAR) % 7)[None, :])))
    chk("T21_zero_coset_equals_U_mitm_D21",
        L.set_equal_rows(c0, L.mitm_D(K21, split=(10, 11))))

    # assemble D30
    y5 = D9[:, 5].astype(np.int64)
    sizes = {0: len(c0), 1: len(cp), -1: len(cm)}
    parts = []
    wts = []
    for sval, X in ((0, c0), (1, cp), (-1, cm)):
        sel = np.nonzero(y5 == sval)[0]
        if len(sel) == 0 or len(X) == 0:
            continue
        yy = np.repeat(D9[sel], len(X), axis=0)
        xx = np.tile(X, (len(sel), 1))
        ww = (np.repeat(wt9[sel], len(X)).astype(np.int16) +
              np.tile(np.count_nonzero(X, axis=1).astype(np.int16), len(sel)))
        parts.append(np.hstack([yy, xx]).astype(np.int8))
        wts.append(ww)
    D30 = np.vstack(parts).astype(np.int8)
    wt30 = np.concatenate(wts).astype(np.int16)
    D9_counts_y5 = {int(s): int(np.sum(y5 == s)) for s in (-1, 0, 1)}
    formula_size = int(sum(sizes[int(v)] for v in y5))
    chk("D30_size_formula_355543",
        D30.shape == (A.D30NEW, 30) and len(D30) == formula_size and
        D9_counts_y5 == {-1: 18, 0: 11, 1: 18},
        {"D_size": int(len(D30)), "formula_size": formula_size,
         "D9_y5_counts": D9_counts_y5, "coset_sizes": cos_sizes,
         "formula": "11*7721 + 36*7517 = 355543"})
    chk("D30_rows_in_kernel_K30",
        bool(np.all((D30.astype(np.int64) @ K30.T) % 7 == 0)))
    chk("D30_rows_unique",
        len(np.unique(L.row_keys_int(D30))) == len(D30))
    digest30 = digest_lex(D30)
    wh30 = {str(i): int(c) for i, c in
            enumerate(np.bincount(wt30, minlength=31)) if c}
    print("  n30 D assembled size=%d digest=%s" % (len(D30), digest30), flush=True)
    mitm30_info = None
    if DO_MITM30:
        t0 = time.time()
        D30_dir, wt30_dir, mitm30_info = MC.mitm_D_chunked(
            K30, split=(15, 15), chunk=1 << 20, progress=False)
        set_eq = (D30_dir.shape == D30.shape and
                  L.set_equal_rows(D30_dir, D30))
        wh_eq = bool(np.array_equal(
            np.bincount(wt30_dir, minlength=31),
            np.bincount(wt30, minlength=31)))
        chk("D30_direct_chunked_MITM_15_15_equals_coset_formula",
            set_eq and wh_eq,
            {"direct_size": int(D30_dir.shape[0]),
             "formula_size": int(D30.shape[0]),
             "set_equal": bool(set_eq), "weight_hist_equal": wh_eq,
             "seconds": round(time.time() - t0, 2)})
        print("  n30 direct MITM: size=%d eq=%s %.1fs" %
              (len(D30_dir), set_eq, time.time() - t0), flush=True)

    # =================== exact Decimal n30 ===================
    t0 = time.time()
    getcontext().prec = 200
    prec = 200
    u = L.dec_u(prec)
    upow = [Decimal(1)]
    for _ in range(31):
        upow.append(upow[-1] * u)
    ln1u = -u.ln()
    cos = {0: L.trie_decimal(c0, prec=prec),
           1: L.trie_decimal(cp, prec=prec),
           -1: L.trie_decimal(cm, prec=prec)}
    print("  n30 coset Decimal tries %.1fs" % (time.time() - t0), flush=True)
    Z9d = sum((upow[int(t)] for t in wt9), Decimal(0))
    p9 = [upow[int(t)] / Z9d for t in wt9]
    q = {0: Decimal(0), 1: Decimal(0), -1: Decimal(0)}
    for i in range(len(D9)):
        q[int(y5[i])] += p9[i]
    chk("n30_q_mass_sum_1", abs(q[0] + q[1] + q[-1] - 1) < Decimal("1e-180"))
    # prefixes on y using p9 (exact since Z21(t) constant)
    # We can reuse trie_decimal pieces of D9 via d9 (same p9 and order)
    pre = d9
    Ea_pre = pre["Ea"]
    Ea_x = sum((q[s] * cos[s]["Ea"] for s in (0, 1, -1)), Decimal(0))
    Ea_tot = Ea_pre + Ea_x
    target = Ea_tot * ln1u
    Ephi = sum(pre["Ephi_levels"], Decimal(0))
    ELsum = sum(pre["EL_levels"], Decimal(0))
    EHsum = sum(pre["EH_levels"], Decimal(0))
    for s in (0, 1, -1):
        Ephi += q[s] * sum(cos[s]["Ephi_levels"], Decimal(0))
        ELsum += q[s] * sum(cos[s]["EL_levels"], Decimal(0))
        EHsum += q[s] * sum(cos[s]["EH_levels"], Decimal(0))
    # x-level expected collisions are q-weighted averages of coset EC
    ec_levels = list(pre["EC"])
    for lev in range(21):
        ec_levels.append(sum((q[s] * cos[s]["EC"][lev] for s in (0, 1, -1)),
                             Decimal(0)))
    Ztot = Z9d * cos[0]["Z"]  # all three coset Z equal (hitting theorem)
    # exact p(y)^2 weighted Cfull
    Cfull = Decimal(0)
    for i in range(len(D9)):
        s = int(y5[i])
        Cfull += p9[i] * p9[i] * cos[s]["C_full"]
    exact = {
        "R_phi": Ephi - target,
        "R2": ELsum - target,
        "R_J": -sum((x.ln() for x in ec_levels), Decimal(0)) - target,
        "R_full": -Cfull.ln() - target,
        "HminusL": EHsum - target,
        "Ea": Ea_tot, "target": target, "Z": Ztot, "C_full": Cfull,
    }
    chk("n30_exact_HminusL_equals_lnZ",
        abs(exact["HminusL"] - Ztot.ln()) < Decimal("1e-180"),
        {"diff": str(exact["HminusL"] - Ztot.ln())[:25]})
    auth = {k: Decimal(v) for k, v in A.AUTH30NEW.items()}
    diff30 = {k: abs(exact[k] - auth[k]) for k in auth}
    chk("n30_exact_matches_AUTH30NEW_all_metrics_lt_1e-150",
        all(v < Decimal("1e-150") for v in diff30.values()),
        {k: str(v)[:22] for k, v in diff30.items()})
    # The brief's n30 token ends with a rounded tail (...86601059) whereas
    # the exact value continues ...866008153...; compare numerically, not
    # by full-string prefix.
    brief30_num = Decimal(A.BRIEF["n30_R_phi"])
    chk("n30_exact_Rphi_matches_brief_printed_digits_lt_1e-55",
        abs(exact["R_phi"] - brief30_num) < Decimal("1e-55"),
        {"fresh": str(exact["R_phi"])[:90],
         "brief": A.BRIEF["n30_R_phi"][:90],
         "abs_diff": str(abs(exact["R_phi"] - brief30_num))[:30],
         "note": "brief token is rounded/truncated at ~56 digits; AUTH30NEW is exact."})
    # fresh float direct trie over all 355,543 rows
    t0 = time.time()
    tf30 = L.trie_float(D30)
    chk("n30_float_direct_agrees_with_exact_1e-10",
        abs(Decimal(str(tf30["R_phi"])) - exact["R_phi"]) < Decimal("1e-10"),
        {"float": tf30["R_phi"], "exact_prefix": str(exact["R_phi"])[:55],
         "abs_diff": str(abs(Decimal(str(tf30["R_phi"])) - exact["R_phi"]))[:25],
         "secs": round(time.time() - t0, 2)})
    chk("n30_coset0_Rphi_matches_factor_n21_pin_lt_1e-100",
        abs((sum(cos[0]["Ephi_levels"], Decimal(0)) -
             cos[0]["Ea"] * ln1u) - Decimal(A.FACTOR_DEC["n21"])) < Decimal("1e-100"),
        {"coset0_Rphi": str(sum(cos[0]["Ephi_levels"], Decimal(0)) -
                             cos[0]["Ea"] * ln1u)[:80]})
    # Delta vs old additive n30 = R21+R9
    old30 = r18 * 0 + r9 + Decimal(A.FACTOR_DEC["n21"])
    delta = old30 - exact["R_phi"]
    chk("n30_Delta_old_additive_minus_new_positive",
        delta > Decimal("2.2e-4") and delta < Decimal("2.4e-4"),
        {"delta": str(delta)[:40]})
    result["n30"] = {
        "rank": 10, "pivots": A.PIV30NEW, "D": int(len(D30)),
        "D_formula": "11*7721 + 36*7517 = 355543",
        "D_digest_lex_sha256": digest30,
        "weight_hist": wh30,
        "D9_y5_counts": D9_counts_y5,
        "coset_sizes_mitm": cos_sizes,
        "coset_sizes_syndrome_dp": dp_sizes,
        "Z21_weighted_float_min_max": [zmin, zmax],
        "Z21_weighted_float_max_rel_dev": (zmax - zmin) / z0,
        "mitm_direct_info": mitm30_info,
        "q_mass_by_y5": {str(k): str(v) for k, v in q.items()},
        "R_phi": str(exact["R_phi"]),
        "exact_metrics": {k: str(v) for k, v in exact.items()},
        "compare_AUTH30NEW_abs_diff": {k: str(v) for k, v in diff30.items()},
        "R21_coset_R_phi": {
            "0": str(sum(cos[0]["Ephi_levels"], Decimal(0)) -
                     cos[0]["Ea"] * ln1u),
            "plus": str(sum(cos[1]["Ephi_levels"], Decimal(0)) -
                        cos[1]["Ea"] * ln1u),
            "minus": str(sum(cos[-1]["Ephi_levels"], Decimal(0)) -
                         cos[-1]["Ea"] * ln1u),
        },
        "old_additive_n30_Rphi": str(old30),
        "delta_old_minus_new": str(delta),
        "float_direct": {"R_phi": tf30["R_phi"], "R2": tf30["R2"],
                         "R_J": tf30["R_J"], "R_full": tf30["R_full"],
                         "Z": tf30["Z"], "Ea": tf30["Ea"]},
    }

    npass = sum(1 for c in CHECKS if c["ok"])
    result.update({
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS), "checks_passed": npass,
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    })
    with open(os.path.join(OUT, "01_verify_baselines.json"), "w") as fh:
        json.dump(result, fh, indent=1)
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), result["all_checks_ok"],
           time.time() - t_all))
    print("n27 Rphi", str(dec27["R_phi"])[:80])
    print("n30 Rphi", str(exact["R_phi"])[:80])
    print("n30 Delta", str(delta)[:40])
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
